//! `gps batch`: lote por tabla.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

use common::{SEED, gps, read_gz, tree, vcf_records, workdir};

/// Plantilla con tres huecos y todo lo que escribe un escenario: lecturas
/// con tartamudeo, PCR, salto de índice y contaminación (que componen los
/// ficheros en un paso final, dentro del directorio de cada intento), y
/// haplotipos.
const TEMPLATE: &str = r#"# lote de prueba
[reference]
sequences = [{ id = "chr1", length = {{length}} }]
[snvs]
snps = {{snps}}
indels = 10
[[populations]]
id = "P1"
size = 3
frequencies = { model = "uniform", min = 0.1, max = 0.5 }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "AC"
per_mb = 2000
mean_extra_copies = 3.0
[reads]
coverage = {{ coverage }}
[reads.stutter]
step_weights = [0.05, 0.15, 0.6, 0.2]
rates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]
[reads.pcr]
duplicate_fraction = 0.3
cycles = 10
efficiency = 0.9
gc_curve = [[0.0, 0.6], [0.5, 1.0], [1.0, 0.6]]
[reads.index_hopping]
rate = 0.05
[reads.contamination]
min = 0.02
max = 0.1
[output]
haplotypes = true
"#;

const HEADER: &str = "scenario_id\tlength\tsnps\tcoverage\n";

fn row(id: &str, snps: u32) -> String {
    format!("{id}\t5000\t{snps}\t3.0\n")
}

fn table(rows: &[(&str, u32)]) -> String {
    let mut text = HEADER.to_owned();
    for (id, snps) in rows {
        text.push_str(&row(id, snps.to_owned()));
    }
    text
}

/// Plantilla y tabla escritas en `dir`.
fn inputs(dir: &Path, rows: &[(&str, u32)]) -> (PathBuf, PathBuf) {
    let template = dir.join("template.toml");
    let table_path = dir.join("table.tsv");
    fs::write(&template, TEMPLATE).unwrap();
    fs::write(&table_path, table(rows)).unwrap();
    (template, table_path)
}

fn s(path: &Path) -> &str {
    path.to_str().unwrap()
}

fn batch_args<'a>(template: &'a Path, table: &'a Path, out: &'a Path) -> Vec<&'a str> {
    vec![
        "batch",
        s(template),
        s(table),
        "--output",
        s(out),
        "--seed",
        SEED,
    ]
}

fn batch_ok(template: &Path, table: &Path, out: &Path, extra: &[&str]) {
    let mut args = batch_args(template, table, out);
    args.extend_from_slice(extra);
    let result = gps(&args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

/// Las filas de `batch.tsv` como mapa de columna a valor, por escenario.
fn summary(out: &Path) -> BTreeMap<String, BTreeMap<String, String>> {
    let text = fs::read_to_string(out.join("batch.tsv")).unwrap();
    let mut lines = text.lines();
    let columns: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|line| {
            let row: BTreeMap<String, String> = columns
                .iter()
                .zip(line.split('\t'))
                .map(|(c, v)| ((*c).to_owned(), v.to_owned()))
                .collect();
            (row["scenario_id"].clone(), row)
        })
        .collect()
}

/// El contenido de un lote, sin los tiempos de `batch.tsv`.
fn batch_tree(out: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
    let mut files = tree(out);
    let key = PathBuf::from("batch.tsv");
    let text = String::from_utf8(files[&key].clone()).unwrap();
    let blanked: Vec<String> = text
        .lines()
        .map(|line| {
            let mut fields: Vec<&str> = line.split('\t').collect();
            fields[3] = "";
            fields.join("\t")
        })
        .collect();
    files.insert(key, blanked.join("\n").into_bytes());
    files
}

fn fill(snps: u32) -> String {
    TEMPLATE
        .replace("{{length}}", "5000")
        .replace("{{snps}}", &snps.to_string())
        .replace("{{ coverage }}", "3.0")
}

/// Mismo lote dos veces, con 1 y con 4 procesos a la vez: bytes idénticos
/// salvo los tiempos. Un escenario del lote coincide con `gps run` sobre la
/// plantilla rellenada y la semilla anotada. Las columnas de `batch.tsv`
/// dicen la verdad: bytes, huella del VCF, semilla distinta por escenario.
#[test]
fn a_batch_is_reproducible_and_matches_gps_run() {
    let dir = workdir("batch_repro");
    let (template, table) = inputs(&dir, &[("a", 30), ("b", 40), ("c", 50)]);
    let one = dir.join("jobs1");
    let four = dir.join("jobs4");
    batch_ok(&template, &table, &one, &["--jobs", "1"]);
    batch_ok(&template, &table, &four, &["--jobs", "4", "--threads", "2"]);
    assert_eq!(batch_tree(&one), batch_tree(&four));

    let rows = summary(&one);
    assert_eq!(rows.len(), 3);
    let seeds: Vec<&String> = rows.values().map(|r| &r["seed"]).collect();
    assert!(seeds[0] != seeds[1] && seeds[1] != seeds[2] && seeds[0] != seeds[2]);
    for (id, record) in &rows {
        assert_eq!(record["status"], "complete");
        assert_eq!(record["error"], "");
        let files = tree(&one.join(id));
        let bytes: usize = files.values().map(Vec::len).sum();
        assert_eq!(record["bytes"], bytes.to_string(), "{id}");
        let vcf = &files[&PathBuf::from("truth.vcf.gz")];
        assert_eq!(record["vcf_blake3"], blake3::hash(vcf).to_hex().to_string());
    }

    // `gps run` sobre la plantilla rellenada a mano y la semilla anotada.
    let config = dir.join("b.toml");
    fs::write(&config, fill(40)).unwrap();
    let alone = dir.join("alone");
    let result = gps(&[
        "run",
        s(&config),
        "--output",
        s(&alone),
        "--seed",
        &rows["b"]["seed"],
        "--threads",
        "1",
    ]);
    assert!(result.status.success());
    let alone_tree = tree(&alone);
    assert!(alone_tree.len() > 5, "{:?}", alone_tree.keys());
    assert_eq!(tree(&one.join("b")), alone_tree);
    // La comparación cubre de verdad los duplicados de PCR y el tartamudeo
    // de los microsatélites, no solo que haya ficheros.
    let scenario: serde_json::Value =
        serde_json::from_slice(&alone_tree[&PathBuf::from("scenario.json")]).unwrap();
    assert!(scenario["counts"]["pcr_duplicates"].as_u64().unwrap() > 0);
    // Y el salto de índice y la contaminación (caso límite 94).
    assert!(
        scenario["counts"]["index_hopping"]["hopped_pairs"]
            .as_u64()
            .unwrap()
            > 0
    );
    assert!(
        scenario["counts"]["contamination"]["contaminant_pairs"]
            .as_u64()
            .unwrap()
            > 0
    );
    let records = vcf_records(&read_gz(&alone.join("truth.vcf.gz")));
    assert!(records.iter().any(|r| r.contains("RUS=")), "{records:?}");
    // Y el texto rellenado queda guardado, tal cual.
    assert_eq!(
        fs::read_to_string(one.join(".configs").join("b.toml")).unwrap(),
        fill(40)
    );
}

/// La semilla sale del identificador, no del número de fila: meter una fila
/// al principio no cambia los escenarios que ya había.
#[test]
fn adding_a_row_does_not_change_the_earlier_scenarios() {
    let dir = workdir("batch_add_row");
    let (template, table_a) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let first = dir.join("first");
    batch_ok(&template, &table_a, &first, &[]);
    let table_b = dir.join("table_b.tsv");
    fs::write(&table_b, table(&[("new", 35), ("a", 30), ("b", 40)])).unwrap();
    let second = dir.join("second");
    batch_ok(&template, &table_b, &second, &[]);
    let (before, after) = (summary(&first), summary(&second));
    for id in ["a", "b"] {
        assert_eq!(before[id]["seed"], after[id]["seed"], "{id}");
        assert_eq!(tree(&first.join(id)), tree(&second.join(id)), "{id}");
    }
    assert_ne!(after["new"]["seed"], after["a"]["seed"]);
}

fn mtime(path: &Path) -> std::time::SystemTime {
    fs::metadata(path).unwrap().modified().unwrap()
}

fn mkfifo(path: &Path) {
    assert!(Command::new("mkfifo").arg(path).status().unwrap().success());
}

/// Ejecuta `work` en otro hilo y espera su resultado. El plazo no
/// sincroniza nada (la espera es la de una tubería con nombre): solo evita
/// que una regresión que no llegue nunca al punto esperado cuelgue la prueba.
fn in_time<T: Send + 'static>(what: &str, work: impl FnOnce() -> T + Send + 'static) -> T {
    let (sender, receiver) = std::sync::mpsc::channel();
    std::thread::spawn(move || sender.send(work()));
    receiver
        .recv_timeout(std::time::Duration::from_secs(120))
        .unwrap_or_else(|_| panic!("no llegó: {what}"))
}

/// Abre una tubería con nombre para escribir: vuelve cuando alguien la ha
/// abierto para leer.
fn open_writer(fifo: &Path) -> fs::File {
    let fifo = fifo.to_path_buf();
    in_time("un lector en la tubería", move || {
        fs::OpenOptions::new().write(true).open(fifo).unwrap()
    })
}

/// Lee una tubería con nombre hasta que se cierran todos sus escritores.
fn read_fifo(fifo: &Path) -> String {
    let fifo = fifo.to_path_buf();
    in_time("el cierre de la tubería", move || {
        fs::read_to_string(fifo).unwrap()
    })
}

/// `gps` con otro directorio de trabajo.
fn gps_in(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gps"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

/// Los nombres de un directorio, ordenados; ninguno si no existe.
fn entries(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .into_iter()
        .flatten()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

/// Un lote interrumpido de verdad (se mata `gps batch` mientras el `--after`
/// del segundo escenario sigue en marcha) se reanuda: el terminado no se
/// toca, el que quedó sin anotar se rehace desde cero y el resultado es el
/// de un lote que nunca se interrumpió. El `--after` huérfano, que sigue
/// vivo y escribe en su `GPS_SCENARIO_DIR` cuando el lote ya se ha
/// reanudado, no ensucia el escenario rehecho: escribía en un directorio de
/// trabajo propio de su intento, que la reanudación ya ha borrado. Después,
/// cambiar la tabla rehace solo el escenario cambiado.
#[test]
fn an_interrupted_batch_resumes_and_only_redoes_what_is_not_complete() {
    let dir = workdir("batch_resume");
    let rows = [("s1", 30), ("s2", 40), ("s3", 50)];
    let (template, table_path) = inputs(&dir, &rows);
    let out = dir.join("lote");
    let (ready, release, done) = (dir.join("ready"), dir.join("release"), dir.join("done"));
    for fifo in [&ready, &release, &done] {
        mkfifo(fifo);
    }
    let after = format!(
        "[ \"$GPS_SCENARIO_ID\" != s2 ] || {{ echo go > {}; cat {} > /dev/null; \
         touch \"$GPS_SCENARIO_DIR/late.txt\"; echo done > {}; }}",
        s(&ready),
        s(&release),
        s(&done)
    );
    let mut args = batch_args(&template, &table_path, &out);
    args.extend_from_slice(&["--jobs", "1", "--after", &after]);
    let mut child = Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(&args)
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    // Se espera, sin sondeo, a que s2 esté en `--after`.
    let (sender, receiver) = std::sync::mpsc::channel();
    let reader = ready.clone();
    std::thread::spawn(move || sender.send(fs::read_to_string(reader)));
    let said = receiver.recv_timeout(std::time::Duration::from_secs(120));
    if said.is_err() {
        child.kill().unwrap();
    }
    child.kill().unwrap();
    child.wait().unwrap();
    assert_eq!(said.expect("s2 no llegó a --after").unwrap(), "go\n");
    // Hasta soltar el `--after` huérfano solo se recoge lo que hay: una
    // aserción que fallara antes lo dejaría colgado.
    let work = entries(&out.join(".work"));
    let work_vcf = work
        .first()
        .is_some_and(|w| out.join(".work").join(w).join("truth.vcf.gz").exists());
    let s2_in_place = out.join("s2").exists();
    let s3_in_place = out.join("s3").exists();
    let interrupted = fs::read_to_string(out.join("batch.tsv")).unwrap_or_default();
    let s1_vcf = out.join("s1").join("truth.vcf.gz");
    let s1_time = fs::metadata(&s1_vcf).and_then(|m| m.modified()).ok();
    let mut args = batch_args(&template, &table_path, &out);
    args.extend_from_slice(&["--jobs", "1"]);
    let resumed_run = gps(&args);
    let work_after = entries(&out.join(".work"));
    // Ahora el `--after` huérfano termina y escribe en su directorio.
    drop(open_writer(&release));
    assert_eq!(read_fifo(&done), "done\n");

    // s2 estaba terminado en su directorio de trabajo, todavía sin anotar
    // ni en su sitio.
    assert_eq!(work.len(), 1, "{work:?}");
    assert!(work[0].starts_with("s2."), "{work:?}");
    assert!(work_vcf);
    assert!(!s2_in_place && !s3_in_place);
    let interrupted_ids: Vec<&str> = interrupted
        .lines()
        .skip(1)
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(interrupted_ids, ["s1"]);
    let s1_row = interrupted.lines().nth(1).unwrap().to_owned();
    assert!(
        resumed_run.status.success(),
        "{}",
        String::from_utf8_lossy(&resumed_run.stderr)
    );
    assert!(work_after.is_empty(), "{work_after:?}");
    assert!(
        !out.join("s2").join("late.txt").exists(),
        "el huérfano escribió en s2"
    );
    assert_eq!(Some(mtime(&s1_vcf)), s1_time, "s1 se tocó");
    let resumed = summary(&out);
    assert!(
        fs::read_to_string(out.join("batch.tsv"))
            .unwrap()
            .lines()
            .any(|l| l == s1_row),
        "la fila de s1 cambió"
    );
    assert_eq!(resumed.len(), 3);
    assert!(resumed.values().all(|r| r["status"] == "complete"));
    let clean = dir.join("clean");
    batch_ok(&template, &table_path, &clean, &["--jobs", "1"]);
    assert_eq!(batch_tree(&out).len(), batch_tree(&clean).len());
    for id in ["s2", "s3"] {
        assert_eq!(tree(&out.join(id)), tree(&clean.join(id)), "{id}");
    }

    // Cambia la tabla en s1: se rehace s1 y solo s1.
    fs::write(out.join("s1").join("stale.txt"), "x").unwrap();
    fs::write(out.join("s3").join("stale.txt"), "x").unwrap();
    let s3_time = mtime(&out.join("s3").join("truth.vcf.gz"));
    fs::write(&table_path, table(&[("s1", 31), ("s2", 40), ("s3", 50)])).unwrap();
    batch_ok(&template, &table_path, &out, &["--jobs", "1"]);
    assert!(!out.join("s1").join("stale.txt").exists());
    assert!(out.join("s3").join("stale.txt").exists());
    assert_eq!(mtime(&out.join("s3").join("truth.vcf.gz")), s3_time);
    assert_ne!(
        summary(&out)["s1"]["vcf_blake3"],
        resumed["s1"]["vcf_blake3"]
    );
    assert_eq!(summary(&out)["s1"]["config_hash"].len(), 16);
}

/// Plantilla con la referencia suministrada: `{{fasta}}` es la ruta, con sus
/// comillas.
const FASTA_TEMPLATE: &str = r#"[reference]
fasta = {{fasta}}
[snvs]
snps = 20
[[populations]]
id = "P1"
size = 2
frequencies = { model = "uniform", min = 0.1, max = 0.5 }
[reads]
coverage = {{coverage}}
"#;

/// Un FASTA de 3000 bases, distinto para cada `seed`.
fn fasta(seed: u64) -> String {
    let mut state = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
    let mut text = String::from(">chr1\n");
    for i in 0..3000 {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        text.push(char::from(b"ACGT"[usize::try_from(state >> 62).unwrap()]));
        if i % 60 == 59 {
            text.push('\n');
        }
    }
    text
}

fn fasta_table(rows: &[(&str, &str, &str)]) -> String {
    let mut text = "scenario_id\tfasta\tcoverage\n".to_owned();
    for (id, fasta, coverage) in rows {
        text.push_str(&format!("{id}\t\"{fasta}\"\t{coverage}\n"));
    }
    text
}

/// Un proceso de trabajo huérfano no escribe en el escenario que se rehace.
/// Se mata solo el padre (`gps batch`) mientras su `gps run` está parado
/// leyendo la referencia de una tubería; la reanudación, con otra
/// configuración, lanza otro `gps run`, que se para igual. Entonces el
/// huérfano sigue y termina, y después el nuevo. El escenario debe ser el
/// de un lote limpio con la configuración nueva. El descriptor 3, heredado
/// por el padre y su trabajador, dice cuándo ha terminado el huérfano.
#[test]
fn an_orphan_worker_does_not_write_into_the_redone_scenario() {
    let dir = workdir("batch_orphan");
    let template = dir.join("template.toml");
    let table_path = dir.join("table.tsv");
    fs::write(&template, FASTA_TEMPLATE).unwrap();
    let (ref1, ref2, done) = (
        dir.join("ref1.fifo"),
        dir.join("ref2.fifo"),
        dir.join("done"),
    );
    for fifo in [&ref1, &ref2, &done] {
        mkfifo(fifo);
    }
    let out = dir.join("lote");

    // Primer lote: x a 20×, con el descriptor 3 en `done`.
    fs::write(&table_path, fasta_table(&[("x", "ref1.fifo", "20.0")])).unwrap();
    let reader = done.clone();
    let (sender, finished) = std::sync::mpsc::channel();
    std::thread::spawn(move || sender.send(fs::read_to_string(reader)));
    let mut first = Command::new("sh")
        .arg("-c")
        .arg("exec \"$@\" 3>\"$DONE\"")
        .arg("sh")
        .arg(env!("CARGO_BIN_EXE_gps"))
        .args(batch_args(&template, &table_path, &out))
        .args(["--jobs", "1"])
        .env("DONE", &done)
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    // El trabajador ha abierto la referencia: está dentro de `gps run`.
    let mut orphan_reference = open_writer(&ref1);
    first.kill().unwrap();
    first.wait().unwrap();

    // Reanudación: x a 2×, con otra referencia.
    fs::write(&table_path, fasta_table(&[("x", "ref2.fifo", "2.0")])).unwrap();
    let second = Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(batch_args(&template, &table_path, &out))
        .args(["--jobs", "1"])
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut new_reference = open_writer(&ref2);
    // El huérfano sigue, con su referencia, y termina.
    orphan_reference.write_all(fasta(1).as_bytes()).unwrap();
    drop(orphan_reference);
    finished
        .recv_timeout(std::time::Duration::from_secs(120))
        .expect("el huérfano no terminó")
        .unwrap();
    // Y el nuevo, con la suya.
    new_reference.write_all(fasta(2).as_bytes()).unwrap();
    drop(new_reference);
    let result = second.wait_with_output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(summary(&out)["x"]["status"], "complete");

    // Un lote limpio con la configuración nueva, con la referencia en un
    // fichero corriente del mismo nombre.
    let clean_dir = dir.join("clean");
    fs::create_dir(&clean_dir).unwrap();
    fs::write(clean_dir.join("template.toml"), FASTA_TEMPLATE).unwrap();
    fs::write(clean_dir.join("ref2.fifo"), fasta(2)).unwrap();
    fs::write(
        clean_dir.join("table.tsv"),
        fasta_table(&[("x", "ref2.fifo", "2.0")]),
    )
    .unwrap();
    let clean = dir.join("clean_out");
    batch_ok(
        &clean_dir.join("template.toml"),
        &clean_dir.join("table.tsv"),
        &clean,
        &[],
    );
    assert_eq!(tree(&out.join("x")), tree(&clean.join("x")));
}

/// Un escenario que falla no aborta el lote: queda `failed` con su error,
/// los demás terminan, no queda directorio a medias y el código de salida es
/// distinto de cero. Al corregir la tabla y reanudar, solo se rehace el
/// fallido.
#[test]
fn a_failing_scenario_does_not_abort_the_batch() {
    let dir = workdir("batch_failure");
    // Más SNP que posiciones: pasa la validación y falla al ejecutar.
    let (template, table_path) = inputs(&dir, &[("ok1", 30), ("bad", 5001), ("ok2", 40)]);
    let out = dir.join("lote");
    let mut args = batch_args(&template, &table_path, &out);
    args.extend_from_slice(&["--jobs", "2"]);
    let result = gps(&args);
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("bad") && stderr.contains("1 de 3"),
        "{stderr}"
    );
    let rows = summary(&out);
    assert_eq!(rows["ok1"]["status"], "complete");
    assert_eq!(rows["ok2"]["status"], "complete");
    assert_eq!(rows["bad"]["status"], "failed");
    assert!(
        rows["bad"]["error"].contains("5001 SNP"),
        "{:?}",
        rows["bad"]
    );
    assert!(!out.join("bad").exists());
    assert!(!out.join("bad.gps-partial").exists());

    let ok1_time = mtime(&out.join("ok1").join("truth.vcf.gz"));
    fs::write(&table_path, table(&[("ok1", 30), ("bad", 20), ("ok2", 40)])).unwrap();
    batch_ok(&template, &table_path, &out, &[]);
    let rows = summary(&out);
    assert!(rows.values().all(|r| r["status"] == "complete"));
    assert_eq!(mtime(&out.join("ok1").join("truth.vcf.gz")), ok1_time);
}

/// `--no-reads`: solo verdad y VCF, sin lecturas; la verdad es la misma que
/// con lecturas, y coincide con `gps run --no-reads`.
#[test]
fn no_reads_leaves_only_the_truth() {
    let dir = workdir("batch_no_reads");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let with = dir.join("with");
    let without = dir.join("without");
    batch_ok(&template, &table_path, &with, &[]);
    batch_ok(&template, &table_path, &without, &["--no-reads"]);
    for id in ["a", "b"] {
        assert!(with.join(id).join("reads").exists());
        assert!(!without.join(id).join("reads").exists(), "{id}");
        assert_eq!(
            tree(&with.join(id)).get(&PathBuf::from("truth.vcf.gz")),
            tree(&without.join(id)).get(&PathBuf::from("truth.vcf.gz")),
            "{id}"
        );
        let bytes = |out: &Path| summary(out)[id]["bytes"].parse::<u64>().unwrap();
        assert!(bytes(&without) < bytes(&with), "{id}");
    }
    // Reanudar con otra opción rehace los escenarios.
    batch_ok(&template, &table_path, &with, &["--no-reads"]);
    assert!(!with.join("a").join("reads").exists());
    let config = dir.join("a.toml");
    fs::write(&config, fill(30)).unwrap();
    let alone = dir.join("alone");
    let result = gps(&[
        "run",
        s(&config),
        "--output",
        s(&alone),
        "--seed",
        &summary(&without)["a"]["seed"],
        "--no-reads",
        "--threads",
        "1",
    ]);
    assert!(result.status.success());
    assert_eq!(tree(&alone), tree(&without.join("a")));
}

/// `--after`: se ejecuta al terminar cada escenario, desde el directorio
/// desde el que se lanzó el lote, con su identificador, su directorio (ruta
/// absoluta, aunque `--output` sea relativa) y su semilla en el entorno;
/// `bytes` cuenta lo que queda después y la huella es la del VCF de antes:
/// la de un lote sin `--after`, aunque `--after` cambie el VCF. Si falla, el
/// escenario queda `failed`.
#[test]
fn after_runs_on_each_finished_scenario() {
    let dir = workdir("batch_after");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let plain = dir.join("plain");
    batch_ok(&template, &table_path, &plain, &[]);
    let mut args = vec![
        "batch",
        s(&template),
        s(&table_path),
        "--output",
        "lote",
        "--seed",
        SEED,
    ];
    args.extend_from_slice(&[
        "--after",
        "case \"$GPS_SCENARIO_DIR\" in /*) ;; *) exit 9;; esac; \
         echo \"$GPS_SCENARIO_ID $GPS_SEED $(pwd -P)\" > \"$GPS_SCENARIO_DIR/after.txt\"; \
         rm -rf \"$GPS_SCENARIO_DIR/reads\"; printf x >> \"$GPS_SCENARIO_DIR/truth.vcf.gz\"",
    ]);
    let result = gps_in(&dir, &args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let out = dir.join("lote");
    let rows = summary(&out);
    let plain_rows = summary(&plain);
    let here = dir.canonicalize().unwrap();
    for id in ["a", "b"] {
        let files = tree(&out.join(id));
        assert_eq!(
            String::from_utf8_lossy(&files[&PathBuf::from("after.txt")]),
            format!("{id} {} {}\n", rows[id]["seed"], here.display())
        );
        assert!(!out.join(id).join("reads").exists());
        let bytes: usize = files.values().map(Vec::len).sum();
        assert_eq!(rows[id]["bytes"], bytes.to_string());
        let vcf = &files[&PathBuf::from("truth.vcf.gz")];
        assert_ne!(
            rows[id]["vcf_blake3"],
            blake3::hash(vcf).to_hex().to_string()
        );
        assert_eq!(rows[id]["vcf_blake3"], plain_rows[id]["vcf_blake3"]);
    }

    let failing = dir.join("failing");
    let mut args = batch_args(&template, &table_path, &failing);
    args.extend_from_slice(&["--after", "[ \"$GPS_SCENARIO_ID\" != b ] || exit 3"]);
    let result = gps(&args);
    assert_eq!(result.status.code(), Some(1));
    let rows = summary(&failing);
    assert_eq!(rows["a"]["status"], "complete");
    assert_eq!(rows["b"]["status"], "failed");
    assert!(rows["b"]["error"].contains("--after"), "{:?}", rows["b"]);
    // El directorio del fallido se conserva.
    assert!(failing.join("b").join("truth.vcf.gz").exists());
    // Reanudar con una orden que ya no falla rehace el fallido (su
    // configuración no ha cambiado) y deja intacto el terminado.
    let a_time = mtime(&failing.join("a").join("truth.vcf.gz"));
    batch_ok(&template, &table_path, &failing, &["--after", "true"]);
    let rows = summary(&failing);
    assert!(rows.values().all(|r| r["status"] == "complete"), "{rows:?}");
    assert_eq!(mtime(&failing.join("a").join("truth.vcf.gz")), a_time);
}

/// Errores de la plantilla y de la tabla: salen antes de lanzar nada, con el
/// fichero y la línea.
#[test]
fn template_and_table_errors_name_the_file_and_the_line() {
    let dir = workdir("batch_errors");
    let out = dir.join("lote");
    let (template, table_path) = inputs(&dir, &[("a", 30)]);
    let template_name = s(&template).to_owned();
    let table_name = s(&table_path).to_owned();
    let check = |table_text: &str, template_text: &str, needles: &[&str]| {
        fs::write(&table_path, table_text).unwrap();
        fs::write(&template, template_text).unwrap();
        let mut args = batch_args(&template, &table_path, &out);
        args.extend_from_slice(&["--jobs", "1"]);
        let result = gps(&args);
        assert_eq!(result.status.code(), Some(1), "{needles:?}");
        let stderr = String::from_utf8(result.stderr).unwrap();
        for needle in needles {
            assert!(stderr.contains(needle), "{needle} no está en: {stderr}");
        }
        assert!(!out.exists(), "no debió lanzarse nada: {needles:?}");
    };
    let good_table = table(&[("a", 30), ("b", 40)]);
    // Hueco sin columna.
    check(
        &good_table,
        &format!("{TEMPLATE}# {{{{extra}}}}\n"),
        &[&template_name, "extra", "no tiene columna"],
    );
    // Columna sin hueco.
    check(
        &good_table,
        &TEMPLATE.replace("{{ coverage }}", "3.0"),
        &[&table_name, "coverage", "no aparece como hueco"],
    );
    // Hueco sin cerrar, con su línea.
    check(
        &good_table,
        "a = 1\nb = {{x\n",
        &[&template_name, "línea 2"],
    );
    // Campos de menos en la línea 3.
    check(
        &format!("{good_table}c\t5000\t30\n"),
        TEMPLATE,
        &[&table_name, "línea 4", "3 campos"],
    );
    // Identificador repetido, en la línea 3, y no válido, en la 2.
    check(
        &format!("{good_table}a\t5000\t30\t3.0\n"),
        TEMPLATE,
        &[&table_name, "línea 4", "repetido", "línea 2"],
    );
    check(
        &format!("{HEADER}../x\t5000\t30\t3.0\n"),
        TEMPLATE,
        &[&table_name, "línea 2", "../x"],
    );
    // Falta la columna del identificador.
    check("length\n5000\n", TEMPLATE, &[&table_name, "scenario_id"]);
    // Un valor que rompe el escenario, con su fila y su escenario.
    check(
        &format!("{HEADER}a\t5000\t30\t3.0\nb\t5000\tmuchos\t3.0\n"),
        TEMPLATE,
        &[&table_name, "línea 3", "escenario b"],
    );
    // Tabla vacía.
    check(HEADER, TEMPLATE, &[&table_name, "ninguna fila"]);
}

/// Sin `--seed` o con argumentos de más, `gps batch` sale con el texto de uso
/// y código 2, con un mensaje que dice qué falla. Las opciones de una orden
/// no valen en la otra: `--after` y `--jobs` en `gps run`, `--config-base`
/// en `gps batch` (las dos últimas, añadidas tras la revisión de la versión
/// 0.5.0, hallazgo C-4: ninguna prueba las vigilaba). Muere si desaparece
/// cualquiera de esas comprobaciones: sin ellas, `gps run` falla con
/// código 1 (la plantilla no es TOML) y `gps batch` termina y crea el lote.
#[test]
fn batch_arguments_are_checked() {
    let dir = workdir("batch_usage");
    let (template, table_path) = inputs(&dir, &[("a", 30)]);
    let out = dir.join("lote");
    let full = |extra: &[&'static str]| {
        let mut args = vec![
            "batch",
            s(&template),
            s(&table_path),
            "--output",
            s(&out),
            "--seed",
            SEED,
        ];
        args.extend_from_slice(extra);
        args
    };
    for (args, message) in [
        (
            vec!["batch", s(&template), s(&table_path), "--output", s(&out)],
            "falta --seed",
        ),
        (
            vec!["batch", s(&template), "--output", s(&out), "--seed", SEED],
            "lleva una plantilla y una tabla",
        ),
        (full(&["--jobs", "0"]), "--jobs necesita un entero"),
        (
            full(&["--config-base", "."]),
            "--config-base es de `gps run`",
        ),
        (
            vec!["run", s(&template), "--output", s(&out), "--after", "true"],
            "--jobs y --after son de `gps batch`",
        ),
        (
            vec!["run", s(&template), "--output", s(&out), "--jobs", "2"],
            "--jobs y --after son de `gps batch`",
        ),
    ] {
        let result = gps(&args);
        assert_eq!(result.status.code(), Some(2), "{args:?}");
        let stderr = String::from_utf8(result.stderr).unwrap();
        assert!(
            stderr.contains("--help") && stderr.contains(message),
            "{args:?}: {stderr}"
        );
    }
    assert!(!out.exists());
}

/// **Un `batch.tsv` con otra cabecera** no es de un lote de `gps`: el lote
/// sale con un error que lo dice, sin tocar nada. Añadido tras la revisión
/// de la versión 0.5.0 (hallazgo C-4): muere si desaparece la comprobación
/// de la cabecera (el lote lo trataría como vacío, lo reescribiría y
/// simularía).
#[test]
fn a_summary_with_another_header_is_refused() {
    let dir = workdir("batch_foreign_summary");
    let (template, table_path) = inputs(&dir, &[("a", 30)]);
    let out = dir.join("lote");
    fs::create_dir(&out).unwrap();
    fs::write(out.join("batch.tsv"), "id\tvalue\n").unwrap();
    let result = gps(&batch_args(&template, &table_path, &out));
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("la cabecera no es la de un lote de gps"),
        "{stderr}"
    );
    assert_eq!(
        fs::read_to_string(out.join("batch.tsv")).unwrap(),
        "id\tvalue\n"
    );
    assert!(!out.join("a").exists());
}

/// **Un directorio de escenario que aparece durante el lote no se toca**: el
/// `--after` del escenario `a` crea `lote/a` (vacío, como un `mkdir` del
/// usuario) antes de que el lote lleve allí su trabajo. El escenario queda
/// `failed` con un error que lo dice, `lote/a` sigue vacío y el lote sale con
/// código 1. Añadido tras la revisión de la versión 0.5.0 (hallazgo C-4):
/// muere si desaparece la comprobación, porque en Linux renombrar sobre un
/// directorio vacío lo sustituye sin error.
#[test]
fn a_scenario_directory_that_appears_during_the_batch_is_left_alone() {
    let dir = workdir("batch_appears");
    let (template, table_path) = inputs(&dir, &[("a", 30)]);
    let out = dir.join("lote");
    let mut args = batch_args(&template, &table_path, &out);
    let after = format!("mkdir {}/\"$GPS_SCENARIO_ID\"", s(&out));
    args.extend_from_slice(&["--after", &after]);
    let result = gps(&args);
    assert_eq!(
        result.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let rows = summary(&out);
    assert_eq!(rows["a"]["status"], "failed");
    assert!(
        rows["a"]["error"].contains("apareció durante el lote y no es de este lote"),
        "{:?}",
        rows["a"]
    );
    assert_eq!(fs::read_dir(out.join("a")).unwrap().count(), 0);
}

/// Dos lotes sobre la misma salida: el segundo sale con un error claro,
/// sin tocar nada, mientras el primero sigue (está parado en el `--after`
/// del escenario `a`); el primero termina bien.
#[test]
fn a_second_batch_on_the_same_output_is_refused() {
    let dir = workdir("batch_lock");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let out = dir.join("lote");
    let (ready, release) = (dir.join("ready"), dir.join("release"));
    mkfifo(&ready);
    mkfifo(&release);
    let after = format!(
        "[ \"$GPS_SCENARIO_ID\" != a ] || {{ echo go > {}; cat {} > /dev/null; }}",
        s(&ready),
        s(&release)
    );
    let mut args = batch_args(&template, &table_path, &out);
    args.extend_from_slice(&["--jobs", "1", "--after", &after]);
    let first = Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(&args)
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    assert_eq!(read_fifo(&ready), "go\n");
    let work_before = entries(&out.join(".work"));
    let second = gps(&batch_args(&template, &table_path, &out));
    let work_after = entries(&out.join(".work"));
    // Se suelta el primero antes de comprobar nada, para no dejarlo colgado.
    drop(open_writer(&release));
    let first = first.wait_with_output().unwrap();
    assert_eq!(second.status.code(), Some(1));
    let stderr = String::from_utf8(second.stderr).unwrap();
    assert!(stderr.contains("otro gps batch"), "{stderr}");
    assert_eq!(work_before.len(), 1);
    assert_eq!(work_before, work_after, "el segundo lote tocó el primero");
    assert!(
        first.status.success(),
        "{}",
        String::from_utf8_lossy(&first.stderr)
    );
    assert!(summary(&out).values().all(|r| r["status"] == "complete"));
}

/// Con la salida estándar cerrada (`gps batch … | head -1`), el lote no se
/// aborta: termina y lo anota todo en `batch.tsv`.
#[test]
fn a_closed_stdout_does_not_abort_the_batch() {
    let dir = workdir("batch_closed_stdout");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let out = dir.join("lote");
    let (reader, writer) = std::io::pipe().unwrap();
    drop(reader);
    let result = Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(batch_args(&template, &table_path, &out))
        .stdout(writer)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let rows = summary(&out);
    assert_eq!(rows.len(), 2);
    assert!(rows.values().all(|r| r["status"] == "complete"));
}

/// Lanza un ejecutable que se acaba de escribir; si otro hilo de las
/// pruebas tenía el fichero abierto al crear un proceso, el sistema lo da
/// por ocupado un instante.
fn run_executable(executable: &Path, args: &[&str]) -> Output {
    for _ in 0..20 {
        match Command::new(executable).args(args).output() {
            Err(e) if e.kind() == std::io::ErrorKind::ExecutableFileBusy => {
                std::thread::sleep(std::time::Duration::from_millis(50));
            }
            result => return result.unwrap(),
        }
    }
    panic!("{} sigue ocupado", executable.display());
}

/// Recompilar el programa rehace el lote: la huella de cada escenario lleva
/// la del ejecutable, aunque los dos digan la misma versión. Con el mismo
/// ejecutable, no se rehace nada.
#[test]
fn a_different_executable_redoes_the_batch() {
    let dir = workdir("batch_executable");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let out = dir.join("lote");
    let executable = dir.join("gps-copy");
    fs::copy(env!("CARGO_BIN_EXE_gps"), &executable).unwrap();
    let args = batch_args(&template, &table_path, &out);
    let run = |what: &str| {
        let result = run_executable(&executable, &args);
        assert!(
            result.status.success(),
            "{what}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
    };
    run("primero");
    let before = summary(&out);
    for id in ["a", "b"] {
        fs::write(out.join(id).join("stale.txt"), "x").unwrap();
    }
    run("mismo ejecutable");
    assert_eq!(summary(&out), before);
    assert!(out.join("a").join("stale.txt").exists());
    // Otro ejecutable, con la misma versión: un byte más al final.
    let mut file = fs::OpenOptions::new()
        .append(true)
        .open(&executable)
        .unwrap();
    file.write_all(b"\0").unwrap();
    drop(file);
    run("otro ejecutable");
    let after = summary(&out);
    for id in ["a", "b"] {
        assert!(!out.join(id).join("stale.txt").exists(), "{id}");
        assert_ne!(after[id]["config_hash"], before[id]["config_hash"]);
        assert_eq!(after[id]["vcf_blake3"], before[id]["vcf_blake3"]);
    }
}

/// Plantilla con las cinco clases de fichero de entrada: referencia,
/// sitios con frecuencia (TSV o VCF, según la fila), genotipos, cambios y
/// lista de estructurales.
const INPUTS_TEMPLATE: &str = r#"[reference]
fasta = "ref.fa"
[snvs]
{{frequencies}}
genotypes = "gt.vcf"
changes = "changes.tsv"
[[populations]]
id = "P1"
size = 2
[structural]
list = "sv.tsv"
"#;

/// Escribe en `dir` el fichero de entrada `name` en su versión `version`:
/// las dos versiones son válidas y solo cambian un valor (la referencia,
/// una secuencia más, para que los demás ficheros sigan cuadrando).
fn write_input(dir: &Path, name: &str, version: u32) {
    let reference = fasta(1);
    let bases: Vec<u8> = reference
        .lines()
        .skip(1)
        .flat_map(|line| line.bytes())
        .collect();
    let at = |pos: usize| char::from(bases[pos - 1]);
    let other = |pos: usize| match bases[pos - 1] {
        b'A' => 'C',
        _ => 'A',
    };
    let v = version;
    let text = match name {
        "ref.fa" if v == 0 => reference,
        "ref.fa" => format!("{reference}>chr2\nACGTACGTAC\n"),
        "f.tsv" => format!(
            "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
             chr1\t100\t{}\t{}\tP1\t0.{}\n",
            at(100),
            other(100),
            5 + v
        ),
        "f.vcf" => format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t200\t.\t{}\t{}\t.\t.\tAF=0.{}\n",
            at(200),
            other(200),
            5 + v
        ),
        "gt.vcf" => format!(
            "##fileformat=VCFv4.2\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1_1\tP1_2\n\
             chr1\t300\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}\t1|1\n",
            at(300),
            other(300),
            ["0|1", "1|0"][v as usize]
        ),
        "changes.tsv" => format!(
            "individual\tcopy\tcontig\tposition\tref\talt\n\
             P1_2\t{}\tchr1\t400\t{}\t{}\n",
            1 + v,
            at(400),
            other(400)
        ),
        "sv.tsv" => {
            // Alineada a la izquierda: el ancla y la última base borrada,
            // distintas.
            let length = 100 + 20 * v as usize;
            let pos = (1500..).find(|p| at(*p) != at(p + length)).unwrap();
            format!(
                "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
                 P1_1\t1\tchr1\t{pos}\tDEL\t{length}\t.\n"
            )
        }
        _ => unreachable!("{name}"),
    };
    fs::write(dir.join(name), text).unwrap();
}

/// **Cambiar un fichero de entrada rehace los escenarios que lo usan**, y
/// solo esos, aunque la plantilla y la tabla no cambien (F1-LOT-03, D1). Las
/// cinco clases de entrada, una tras otra: la referencia, los sitios con
/// frecuencia en TSV (solo la fila `t`) y en VCF (solo la `v`), los
/// genotipos, los cambios y la lista de estructurales. Rehacer se ve en la
/// huella de reanudación y en la fecha de `truth.vcf.gz`; el que no la usa
/// conserva las dos. Muere si una de ellas no entra en la huella (C-13 de la
/// revisión de cierre: solo se probaba la referencia).
#[test]
fn a_changed_input_file_redoes_its_scenarios() {
    let dir = workdir("batch_input");
    let template = dir.join("template.toml");
    let table_path = dir.join("table.tsv");
    fs::write(&template, INPUTS_TEMPLATE).unwrap();
    fs::write(
        &table_path,
        "scenario_id\tfrequencies\nt\ttsv = \"f.tsv\"\nv\tvcf = \"f.vcf\"\n",
    )
    .unwrap();
    let names = [
        "ref.fa",
        "f.tsv",
        "f.vcf",
        "gt.vcf",
        "changes.tsv",
        "sv.tsv",
    ];
    for name in names {
        write_input(&dir, name, 0);
    }
    let out = dir.join("lote");
    batch_ok(&template, &table_path, &out, &[]);
    let truth = |id: &str| mtime(&out.join(id).join("truth.vcf.gz"));
    for (name, users) in [
        ("ref.fa", ["t", "v"].as_slice()),
        ("f.tsv", &["t"]),
        ("f.vcf", &["v"]),
        ("gt.vcf", &["t", "v"]),
        ("changes.tsv", &["t", "v"]),
        ("sv.tsv", &["t", "v"]),
    ] {
        let before = summary(&out);
        let times = [truth("t"), truth("v")];
        write_input(&dir, name, 1);
        batch_ok(&template, &table_path, &out, &[]);
        let after = summary(&out);
        for (id, time) in ["t", "v"].into_iter().zip(times) {
            assert_eq!(after[id]["status"], "complete", "{name} {id}");
            let redone = users.contains(&id);
            assert_eq!(
                after[id]["config_hash"] != before[id]["config_hash"],
                redone,
                "{name} {id}"
            );
            assert_eq!(truth(id) != time, redone, "{name} {id}");
        }
    }
    let reference = fs::read_to_string(out.join("t").join("reference.fa")).unwrap();
    assert!(reference.contains(">chr2"));
}

/// Las rutas relativas de la plantilla se resuelven contra el directorio de
/// la plantilla, también lanzando el lote desde otro directorio y con rutas
/// relativas; el escenario coincide con `gps run` sobre la plantilla
/// rellenada, junto a la plantilla. `gps run --config-base` hace lo mismo
/// con una configuración que está en otro sitio; sin él, no encuentra la
/// referencia.
#[test]
fn relative_template_paths_resolve_against_the_template() {
    let dir = workdir("batch_relative");
    let inputs_dir = dir.join("inputs");
    let elsewhere = dir.join("elsewhere");
    let configs = dir.join("configs");
    for d in [&inputs_dir, &elsewhere, &configs] {
        fs::create_dir(d).unwrap();
    }
    fs::write(inputs_dir.join("template.toml"), FASTA_TEMPLATE).unwrap();
    fs::write(inputs_dir.join("ref.fa"), fasta(3)).unwrap();
    fs::write(
        inputs_dir.join("table.tsv"),
        fasta_table(&[("x", "ref.fa", "2.0")]),
    )
    .unwrap();
    let result = gps_in(
        &elsewhere,
        &[
            "batch",
            "../inputs/template.toml",
            "../inputs/table.tsv",
            "--output",
            "lote",
            "--seed",
            SEED,
        ],
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let batched = tree(&elsewhere.join("lote").join("x"));
    let seed = &summary(&elsewhere.join("lote"))["x"]["seed"];
    let filled = FASTA_TEMPLATE
        .replace("{{fasta}}", "\"ref.fa\"")
        .replace("{{coverage}}", "2.0");
    fs::write(inputs_dir.join("x.toml"), &filled).unwrap();
    fs::write(configs.join("x.toml"), &filled).unwrap();
    let run = |config: &str, output: &str, extra: &[&str]| {
        let mut args = vec!["run", config, "--output", output, "--seed", seed];
        args.extend_from_slice(extra);
        gps_in(&elsewhere, &args)
    };
    assert!(run("../inputs/x.toml", "alone", &[]).status.success());
    assert_eq!(tree(&elsewhere.join("alone")), batched);
    let based = run(
        "../configs/x.toml",
        "based",
        &["--config-base", "../inputs"],
    );
    assert!(
        based.status.success(),
        "{}",
        String::from_utf8_lossy(&based.stderr)
    );
    assert_eq!(tree(&elsewhere.join("based")), batched);
    let unbased = run("../configs/x.toml", "unbased", &[]);
    assert_eq!(unbased.status.code(), Some(1));
    assert!(
        String::from_utf8_lossy(&unbased.stderr).contains("ref.fa"),
        "{}",
        String::from_utf8_lossy(&unbased.stderr)
    );
}

/// Reanudar con otra raíz (`--seed`) rehace todos los escenarios.
#[test]
fn resuming_with_another_seed_redoes_everything() {
    let dir = workdir("batch_other_seed");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let out = dir.join("lote");
    batch_ok(&template, &table_path, &out, &[]);
    let before = summary(&out);
    for id in ["a", "b"] {
        fs::write(out.join(id).join("stale.txt"), "x").unwrap();
    }
    let other = "00000000000000000000000000000000000000000000000000000000000000aa";
    let result = gps(&[
        "batch",
        s(&template),
        s(&table_path),
        "--output",
        s(&out),
        "--seed",
        other,
    ]);
    assert!(result.status.success());
    let after = summary(&out);
    for id in ["a", "b"] {
        assert!(!out.join(id).join("stale.txt").exists(), "{id}");
        assert_ne!(after[id]["seed"], before[id]["seed"]);
        assert_eq!(after[id]["config_hash"], before[id]["config_hash"]);
        assert_ne!(after[id]["vcf_blake3"], before[id]["vcf_blake3"]);
    }
}

/// Una salida que existe, no está vacía y no es un lote de gps no se usa:
/// sale con error y no se crea ni se borra nada en ella. Un directorio
/// vacío sí vale.
#[test]
fn a_foreign_output_directory_is_refused() {
    let dir = workdir("batch_foreign");
    let (template, _) = inputs(&dir, &[]);
    let table_path = dir.join("table.tsv");
    fs::write(&table_path, table(&[("datos", 30)])).unwrap();
    let project = dir.join("proyecto");
    fs::create_dir_all(project.join("datos")).unwrap();
    fs::write(project.join("datos").join("importante.txt"), "mío").unwrap();
    let result = gps(&batch_args(&template, &table_path, &project));
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(stderr.contains("no es un lote de gps"), "{stderr}");
    assert_eq!(entries(&project), ["datos"]);
    assert_eq!(
        fs::read_to_string(project.join("datos").join("importante.txt")).unwrap(),
        "mío"
    );

    let empty = dir.join("vacío");
    fs::create_dir(&empty).unwrap();
    batch_ok(&template, &table_path, &empty, &[]);
    assert_eq!(summary(&empty)["datos"]["status"], "complete");
}

/// En un lote de gps, un `<lote>/<scenario_id>` que `batch.tsv` no anota es
/// del usuario: no se borra, y el lote sale con error antes de lanzar nada.
#[test]
fn a_scenario_directory_not_in_the_summary_is_never_deleted() {
    let dir = workdir("batch_not_ours");
    let (template, table_path) = inputs(&dir, &[("a", 30)]);
    let out = dir.join("lote");
    batch_ok(&template, &table_path, &out, &[]);
    fs::create_dir(out.join("datos")).unwrap();
    fs::write(out.join("datos").join("importante.txt"), "mío").unwrap();
    fs::write(&table_path, table(&[("a", 30), ("b", 40), ("datos", 30)])).unwrap();
    let result = gps(&batch_args(&template, &table_path, &out));
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(stderr.contains("no es de este lote"), "{stderr}");
    assert_eq!(
        fs::read_to_string(out.join("datos").join("importante.txt")).unwrap(),
        "mío"
    );
    assert!(!out.join("b").exists(), "no debió lanzarse nada");
    assert_eq!(summary(&out).keys().collect::<Vec<_>>(), ["a"]);
}

/// Los escenarios anotados que ya no están en la tabla conservan su fila,
/// sin tocarla, al final de `batch.tsv`, y su directorio; al volver a la
/// tabla completa no se rehacen.
#[test]
fn scenarios_left_out_of_the_table_keep_their_rows() {
    let dir = workdir("batch_left_out");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let out = dir.join("lote");
    batch_ok(&template, &table_path, &out, &[]);
    let full = summary(&out);
    fs::write(out.join("b").join("stale.txt"), "x").unwrap();
    let b_line = fs::read_to_string(out.join("batch.tsv"))
        .unwrap()
        .lines()
        .find(|l| l.starts_with("b\t"))
        .unwrap()
        .to_owned();
    // Solo `c`: `a` y `b` se conservan, detrás de `c`.
    fs::write(&table_path, table(&[("c", 35)])).unwrap();
    batch_ok(&template, &table_path, &out, &[]);
    let text = fs::read_to_string(out.join("batch.tsv")).unwrap();
    let ids: Vec<&str> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(ids, ["c", "a", "b"]);
    assert!(text.lines().any(|l| l == b_line));
    assert!(out.join("b").join("stale.txt").exists());
    // La tabla completa otra vez: `a` y `b` no se rehacen.
    fs::write(&table_path, table(&[("a", 30), ("b", 40)])).unwrap();
    batch_ok(&template, &table_path, &out, &[]);
    assert!(out.join("b").join("stale.txt").exists());
    let again = summary(&out);
    assert_eq!(again["a"], full["a"]);
    assert_eq!(again["b"], full["b"]);
}

/// Un escenario `complete` cuyo directorio ha desaparecido se rehace. Una
/// `seed` en la plantilla no cuenta, y el lote lo avisa.
#[test]
fn a_complete_scenario_without_its_directory_is_redone() {
    let dir = workdir("batch_missing_dir");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    fs::write(
        &template,
        format!("seed = \"{}\"\n{TEMPLATE}", "ab".repeat(32)),
    )
    .unwrap();
    let out = dir.join("lote");
    let result = gps(&batch_args(&template, &table_path, &out));
    assert!(result.status.success());
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("aviso") && stderr.contains("seed"),
        "{stderr}"
    );
    let reference = tree(&out.join("a"));
    fs::remove_dir_all(out.join("a")).unwrap();
    batch_ok(&template, &table_path, &out, &[]);
    assert_eq!(tree(&out.join("a")), reference);
    assert_eq!(summary(&out)["a"]["status"], "complete");
}

/// Devuelve el permiso de escritura a los directorios `locked` que deja
/// [`a_stale_scenario_that_cannot_be_fully_deleted_is_moved_aside_and_redone`],
/// aunque la prueba falle, para que se puedan borrar después.
struct Unlock(PathBuf);

impl Drop for Unlock {
    fn drop(&mut self) {
        use std::os::unix::fs::PermissionsExt;
        let mut pending = vec![self.0.clone()];
        while let Some(dir) = pending.pop() {
            for entry in fs::read_dir(&dir).into_iter().flatten().flatten() {
                let path = entry.path();
                if path.is_dir() && !path.is_symlink() {
                    if entry.file_name() == "locked" {
                        let _ = fs::set_permissions(&path, fs::Permissions::from_mode(0o755));
                    }
                    pending.push(path);
                }
            }
        }
    }
}

/// **Un escenario obsoleto sale de su sitio antes de borrarse** (revisión
/// de cierre de la 1.0, hallazgo M1 del área C; F1-LOT-03). Hasta la 0.9.0
/// el lote borraba en su sitio los directorios de los escenarios que había
/// que rehacer, antes de reescribir `batch.tsv`: un corte (o un borrado que
/// falla a medias) dejaba `lote/<id>` con ficheros de menos y `batch.tsv`
/// dándolo por `complete`; al deshacer el cambio y relanzar, el lote lo
/// saltaba para siempre. Ahora cada obsoleto se renombra a `lote/.work`
/// (un solo paso) y se borra allí.
///
/// Un corte no se puede provocar a tiempo sin sondeo; aquí el borrado falla
/// a medias de forma determinista: `a` lleva un subdirectorio sin permiso
/// de escritura con un fichero dentro. Se cambia la fila de `a`: el lote
/// termina bien y rehace `a`; se deshace el cambio: `a` se rehace otra vez,
/// idéntico al de la primera ejecución. Muere si el obsoleto se borra en su
/// sitio (el segundo lote sale con «no se puede borrar» y deja `a` a
/// medias). Con privilegios de administrador el permiso no impide borrar y
/// la prueba no puede fallar por esto: lo avisa por `stderr`.
#[test]
fn a_stale_scenario_that_cannot_be_fully_deleted_is_moved_aside_and_redone() {
    use std::os::unix::fs::PermissionsExt;
    let dir = workdir("batch_stale_moved_aside");
    let (template, table_path) = inputs(&dir, &[("a", 30), ("b", 40)]);
    let out = dir.join("lote");
    batch_ok(&template, &table_path, &out, &[]);
    let reference = tree(&out.join("a"));
    let first = summary(&out);
    let _unlock = Unlock(out.clone());
    let locked = out.join("a").join("locked");
    fs::create_dir(&locked).unwrap();
    fs::write(locked.join("file"), "x").unwrap();
    fs::set_permissions(&locked, fs::Permissions::from_mode(0o555)).unwrap();
    if fs::write(locked.join("probe"), "").is_ok() {
        eprintln!("privileged user: the locked directory does not stop the deletion");
    }

    fs::write(&table_path, table(&[("a", 31), ("b", 40)])).unwrap();
    batch_ok(&template, &table_path, &out, &[]);
    let changed = summary(&out);
    assert_eq!(changed["a"]["status"], "complete");
    assert_ne!(changed["a"]["config_hash"], first["a"]["config_hash"]);
    assert!(!locked.exists());
    assert!(out.join("a").join("scenario.json").is_file());
    assert_eq!(changed["b"], first["b"]);

    fs::write(&table_path, table(&[("a", 30), ("b", 40)])).unwrap();
    batch_ok(&template, &table_path, &out, &[]);
    assert_eq!(tree(&out.join("a")), reference);
    let undone = summary(&out);
    assert_eq!(undone["a"]["status"], "complete");
    assert_eq!(undone["a"]["config_hash"], first["a"]["config_hash"]);
}
