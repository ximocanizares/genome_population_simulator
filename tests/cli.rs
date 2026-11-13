use std::process::Command;

fn gps(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(args)
        .output()
        .expect("the gps binary runs")
}

#[test]
fn version_prints_the_crate_version() {
    for flag in ["--version", "-V"] {
        let output = gps(&[flag]);
        assert!(output.status.success(), "flag: {flag}");
        assert_eq!(
            String::from_utf8(output.stdout).unwrap(),
            format!("gps {}\n", env!("CARGO_PKG_VERSION")),
            "flag: {flag}"
        );
        assert!(output.stderr.is_empty(), "flag: {flag}");
    }
}

#[test]
fn help_prints_the_usage_on_stdout() {
    for flag in ["--help", "-h"] {
        let output = gps(&[flag]);
        assert!(output.status.success(), "flag: {flag}");
        let stdout = String::from_utf8(output.stdout).unwrap();
        assert!(stdout.starts_with("gps: "), "flag: {flag}");
        assert!(stdout.contains("--version"), "flag: {flag}");
        assert!(output.stderr.is_empty(), "flag: {flag}");
    }
}

/// `gps run --help`, `gps batch -h` y sus combinaciones dan la misma ayuda
/// que `gps --help`, con código 0, también detrás de otros argumentos, sin
/// ejecutar nada (no crean la salida).
#[test]
fn run_and_batch_print_the_usage_with_help() {
    let general = gps(&["--help"]);
    assert!(general.status.success());
    let dir = workdir("cli_help");
    let out = dir.join("out");
    let config = dir.join("config.toml");
    for command in ["run", "batch"] {
        for flag in ["--help", "-h"] {
            let config_path = config.to_str().unwrap();
            let out_path = out.to_str().unwrap();
            for args in [
                vec![command, flag],
                vec![command, config_path, "--output", out_path, flag],
            ] {
                let output = gps(&args);
                assert_eq!(output.status.code(), Some(0), "args: {args:?}");
                assert_eq!(output.stdout, general.stdout, "args: {args:?}");
                assert!(output.stderr.is_empty(), "args: {args:?}");
                assert!(!out.exists(), "args: {args:?}");
            }
        }
    }
}

/// La ayuda describe el campo de quimera del nombre de lectura, que es el
/// último, y el de la familia de PCR, y remite a la guía de uso.
#[test]
fn help_describes_every_read_name_field_and_points_to_the_guide() {
    let stdout = String::from_utf8(gps(&["--help"]).stdout).unwrap();
    for expected in [
        "individuo:copia:secuencia:inicio_R1:hebra_R1:inicio_R2:hebra_R2:pareja",
        "con [reads.pcr], la familia de duplicados",
        "con [reads.chimeras], el último campo",
        "«copia,secuencia,inicio,unión»",
        "con una de las dos, 9; con las dos, 10",
        "uso/GUIA.md",
    ] {
        assert!(stdout.contains(expected), "missing: {expected}");
    }
}

#[test]
fn an_unknown_argument_fails_with_the_usage_on_stderr() {
    for args in [&[][..], &["run"], &["--version", "--help"]] {
        let output = gps(args);
        assert_eq!(output.status.code(), Some(2), "args: {args:?}");
        assert!(output.stdout.is_empty(), "args: {args:?}");
        assert!(
            String::from_utf8(output.stderr).unwrap().contains("--help"),
            "args: {args:?}"
        );
    }
}

mod common;

use std::fs;

use common::{SEED, read_gz, run_ok, vcf_records, workdir};

const SMALL: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 5000 }]
[snvs]
snps = 40
indels = 10
[[populations]]
id = "P1"
size = 3
frequencies = { model = "uniform", min = 0.1, max = 0.5 }
"#;

/// Un error sale en `stderr` con un mensaje claro y código distinto de cero,
/// y no deja nada con el nombre de la salida (ni el directorio temporal).
#[test]
fn a_failing_run_reports_on_stderr_and_leaves_no_output() {
    let dir = workdir("cli_failure");
    // Sin semilla.
    fs::write(dir.join("config.toml"), SMALL).unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    assert!(
        String::from_utf8(result.stderr)
            .unwrap()
            .contains("falta la semilla")
    );
    // Pide más SNP que posiciones: falla tras crear el directorio temporal.
    fs::write(
        dir.join("config.toml"),
        format!(
            "seed = \"{SEED}\"\n{}",
            SMALL.replace("snps = 40", "snps = 5001")
        ),
    )
    .unwrap();
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("5001 SNP") && stderr.contains("5000 posiciones"),
        "{stderr}"
    );
    assert!(!out.exists());
    assert_eq!(
        fs::read_dir(&dir).unwrap().count(),
        1,
        "only the config remains"
    );
    // Una configuración mal escrita nombra el campo.
    fs::write(
        dir.join("config.toml"),
        SMALL.replace("size = 3", "sise = 3"),
    )
    .unwrap();
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    assert!(String::from_utf8(result.stderr).unwrap().contains("sise"));
}

#[test]
fn an_existing_output_is_never_overwritten() {
    let dir = workdir("cli_existing");
    fs::write(
        dir.join("config.toml"),
        format!("seed = \"{SEED}\"\n{SMALL}"),
    )
    .unwrap();
    let out = dir.join("out");
    fs::create_dir(&out).unwrap();
    fs::write(out.join("keep"), "x").unwrap();
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    assert!(
        String::from_utf8(result.stderr)
            .unwrap()
            .contains("ya existe")
    );
    assert_eq!(fs::read_to_string(out.join("keep")).unwrap(), "x");
}

/// La referencia se publica siempre como `reference.fa`, en mayúsculas, con
/// la N conservada y líneas de 60, aunque el FASTA suministrado venga en
/// minúsculas, con CRLF y líneas desiguales.
#[test]
fn the_reference_is_always_published_clean() {
    let dir = workdir("cli_reference");
    fs::write(
        dir.join("ref.fa"),
        ">chr1 something\r\nacgtn\r\nACGTACGTAC\r\nNNNN\r\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[[populations]]\nid = \"P\"\nsize = 1\n"
        ),
    )
    .unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("out"), 1);
    assert_eq!(
        fs::read_to_string(dir.join("out").join("reference.fa")).unwrap(),
        ">chr1\nACGTNACGTACGTACNNNN\n"
    );
    assert!(vcf_records(&read_gz(&dir.join("out").join("truth.vcf.gz"))).is_empty());
}

/// `scenario.json` lleva los parámetros efectivos, la semilla, la versión y
/// los recuentos realizados.
#[test]
fn scenario_json_records_parameters_seed_version_and_counts() {
    let dir = workdir("cli_scenario_json");
    fs::write(
        dir.join("config.toml"),
        format!("seed = \"{SEED}\"\n{SMALL}"),
    )
    .unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("out"), 1);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(dir.join("out").join("scenario.json")).unwrap())
            .unwrap();
    assert_eq!(scenario["seed"], SEED);
    assert_eq!(scenario["version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(scenario["parameters"]["ploidy"], 2);
    assert_eq!(
        scenario["parameters"]["snvs"]["generated"]["snps"]["exact"],
        40
    );
    assert_eq!(
        scenario["parameters"]["populations"][0]["individual_ids"][2],
        "P1_3"
    );
    let counts = &scenario["counts"];
    assert_eq!(counts["sites"], 50);
    assert_eq!(counts["snps"], 40);
    let records = vcf_records(&read_gz(&dir.join("out").join("truth.vcf.gz"))).len();
    assert_eq!(counts["vcf_records"], records);
    assert_eq!(scenario["individuals"].as_array().unwrap().len(), 3);
    let per_copy = &scenario["individuals"][0]["alternate_alleles_per_copy"];
    assert_eq!(per_copy.as_array().unwrap().len(), 2);
}

/// Configuración con la referencia en `ref` (un FASTA o una tubería con
/// nombre), lecturas, PCR y haplotipos: muchos ficheros que mezclar.
fn fifo_config(reference: &str) -> String {
    format!(
        r#"[reference]
fasta = "{reference}"
[snvs]
snps = 40
indels = 5
[[populations]]
id = "P1"
size = 4
frequencies = {{ model = "uniform", min = 0.1, max = 0.5 }}
[reads]
coverage = 6
[reads.pcr]
duplicate_fraction = 0.2
cycles = 10
efficiency = 0.9
[output]
haplotypes = true
"#
    )
}

/// Un FASTA de 6000 bases fijo.
fn fasta_text() -> String {
    let bases = common::lcg_bases(6000, 7);
    let mut text = String::from(">chr1\n");
    for line in bases.chunks(60) {
        text.push_str(std::str::from_utf8(line).unwrap());
        text.push('\n');
    }
    text
}

fn mkfifo(path: &std::path::Path) {
    assert!(Command::new("mkfifo").arg(path).status().unwrap().success());
}

/// Abre una tubería para escribir, lo que espera a que `gps` la abra para
/// leer: entonces ya ha creado su directorio temporal. El plazo solo evita
/// colgar la prueba si una regresión no llega nunca a abrirla.
fn open_writer(fifo: &std::path::Path) -> fs::File {
    let fifo = fifo.to_path_buf();
    let (sender, receiver) = std::sync::mpsc::channel();
    std::thread::spawn(move || sender.send(fs::OpenOptions::new().write(true).open(fifo).unwrap()));
    receiver
        .recv_timeout(std::time::Duration::from_secs(120))
        .expect("gps no abrió la referencia")
}

fn spawn_run(config: &std::path::Path, out: &std::path::Path, seed: &str) -> std::process::Child {
    Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(["run", config.to_str().unwrap(), "--output"])
        .arg(out)
        .args(["--seed", seed, "--threads", "1"])
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap()
}

/// Los temporales de `gps run` que quedan en `dir`.
fn partials(dir: &std::path::Path) -> Vec<String> {
    fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.ends_with(".gps-partial"))
        .collect()
}

const OTHER_SEED: &str = "ffff00000000000000000000000000000000000000000000000000000000f001";

/// **Una salida que aparece mientras `gps run` trabaja no se toca nunca**
/// (F1-LOT-01, C-1 de la revisión de cierre): el caso determinista de dos
/// `gps run` sobre la misma `--output`. El primero se para leyendo la
/// referencia de una tubería, ya con su temporal creado. Mientras:
///
/// 1. aparece `out` vacío (un `mkdir` del usuario): al terminar, el primero
///    falla con mensaje y `out` sigue vacío. Sin la comprobación previa al
///    renombrado, el renombrado sustituiría el directorio vacío y daría el
///    escenario por bueno;
/// 2. otro `gps run`, con otra semilla, escribe en `out` y termina: su
///    temporal es otro, así que no borra el del primero; el primero termina
///    después, falla con mensaje, y `out` es byte a byte el del segundo. Con
///    el temporal de nombre fijo, el segundo borraba el del primero.
///
/// En los dos, no queda ningún temporal ni padre vacío.
#[test]
fn an_output_that_appears_while_running_is_never_replaced() {
    let dir = workdir("cli_output_appears");
    let fifo = dir.join("ref.fifo");
    mkfifo(&fifo);
    fs::write(dir.join("ref.fa"), fasta_text()).unwrap();
    fs::write(dir.join("slow.toml"), fifo_config("ref.fifo")).unwrap();
    fs::write(dir.join("fast.toml"), fifo_config("ref.fa")).unwrap();

    // 1. Un directorio vacío.
    let out = dir.join("a").join("b").join("out");
    let first = spawn_run(&dir.join("slow.toml"), &out, SEED);
    let mut writer = open_writer(&fifo);
    assert_eq!(partials(&dir.join("a").join("b")).len(), 1);
    fs::create_dir(&out).unwrap();
    std::io::Write::write_all(&mut writer, fasta_text().as_bytes()).unwrap();
    drop(writer);
    let result = first.wait_with_output().unwrap();
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("apareció mientras se trabajaba"),
        "{stderr}"
    );
    assert_eq!(fs::read_dir(&out).unwrap().count(), 0, "out sigue vacío");
    assert!(partials(&dir.join("a").join("b")).is_empty());

    // 2. Otro `gps run` sobre la misma salida, de padres que no existen.
    let out = dir.join("c").join("out");
    let first = spawn_run(&dir.join("slow.toml"), &out, SEED);
    let mut writer = open_writer(&fifo);
    let second = gps(&[
        "run",
        dir.join("fast.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        OTHER_SEED,
        "--threads",
        "1",
    ]);
    assert!(
        second.status.success(),
        "{}",
        String::from_utf8_lossy(&second.stderr)
    );
    let second_tree = common::tree(&out);
    std::io::Write::write_all(&mut writer, fasta_text().as_bytes()).unwrap();
    drop(writer);
    let result = first.wait_with_output().unwrap();
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("apareció mientras se trabajaba"),
        "{stderr}"
    );
    assert!(partials(&dir.join("c")).is_empty());
    let clean = dir.join("clean");
    let alone = gps(&[
        "run",
        dir.join("fast.toml").to_str().unwrap(),
        "--output",
        clean.to_str().unwrap(),
        "--seed",
        OTHER_SEED,
    ]);
    assert!(alone.status.success());
    assert!(common::tree(&out) == second_tree);
    assert!(common::tree(&out) == common::tree(&clean));

    // Un fallo con padres que no existían no los deja: falta la semilla
    // después de crear nada no vale, así que se pide más de lo que cabe.
    let deep = dir.join("d").join("e").join("out");
    let bad = fifo_config("ref.fa").replace("snps = 40", "snps = 7000");
    fs::write(dir.join("bad.toml"), bad).unwrap();
    let result = gps(&[
        "run",
        dir.join("bad.toml").to_str().unwrap(),
        "--output",
        deep.to_str().unwrap(),
        "--seed",
        SEED,
    ]);
    assert_eq!(result.status.code(), Some(1));
    assert!(!dir.join("d").exists(), "los padres creados se borran");
}

/// **Dos `gps run` a la vez sobre la misma salida, con semillas distintas**
/// (C-1 de la revisión de cierre): o uno falla con mensaje y la salida es
/// byte a byte la del otro, o los dos fallan y no hay salida; nunca una
/// salida con ficheros de los dos. Los dos se paran leyendo la referencia de
/// su tubería, con su temporal creado, y se sueltan a la vez.
///
/// **No discrimina el defecto:** con el temporal de nombre fijo, esta prueba
/// casi nunca falla (medido el 13/11/2026: 1 de 15). Lo habitual entonces es
/// que uno de los dos falle al crear su primer fichero y el otro termine
/// solo; la mezcla que halló la revisión necesita que el segundo arranque
/// mientras el primero ya escribe, y eso no se puede forzar sin sondear. Se
/// queda como prueba de la propiedad con la corrección; la que discrimina es
/// [`an_output_that_appears_while_running_is_never_replaced`].
#[test]
fn two_runs_on_the_same_output_never_leave_a_mixed_scenario() {
    let dir = workdir("cli_two_runs");
    let (fifo_a, fifo_b) = (dir.join("a.fifo"), dir.join("b.fifo"));
    mkfifo(&fifo_a);
    mkfifo(&fifo_b);
    fs::write(dir.join("a.toml"), fifo_config("a.fifo")).unwrap();
    fs::write(dir.join("b.toml"), fifo_config("b.fifo")).unwrap();
    let out = dir.join("out");
    let a = spawn_run(&dir.join("a.toml"), &out, SEED);
    let writer_a = open_writer(&fifo_a);
    let b = spawn_run(&dir.join("b.toml"), &out, OTHER_SEED);
    let writer_b = open_writer(&fifo_b);
    let feeders: Vec<_> = [writer_a, writer_b]
        .into_iter()
        .map(|mut writer| {
            std::thread::spawn(move || {
                std::io::Write::write_all(&mut writer, fasta_text().as_bytes()).unwrap();
            })
        })
        .collect();
    for feeder in feeders {
        feeder.join().unwrap();
    }
    let (a, b) = (a.wait_with_output().unwrap(), b.wait_with_output().unwrap());
    assert!(partials(&dir).is_empty());
    let winner = match (a.status.success(), b.status.success()) {
        (true, false) => Some(("a", SEED, b)),
        (false, true) => Some(("b", OTHER_SEED, a)),
        (false, false) => None,
        (true, true) => panic!("los dos dicen haber terminado en la misma salida"),
    };
    let Some((name, seed, loser)) = winner else {
        assert!(!out.exists());
        return;
    };
    let stderr = String::from_utf8(loser.stderr).unwrap();
    assert!(
        stderr.contains("apareció mientras se trabajaba") || stderr.contains("ya existe"),
        "{stderr}"
    );
    // El escenario del ganador solo, con su referencia (la misma) en un
    // fichero corriente del mismo nombre.
    let reference = dir.join(format!("{name}.fifo"));
    fs::remove_file(&reference).unwrap();
    fs::write(&reference, fasta_text()).unwrap();
    let clean = dir.join("clean");
    let alone = gps(&[
        "run",
        dir.join(format!("{name}.toml")).to_str().unwrap(),
        "--output",
        clean.to_str().unwrap(),
        "--seed",
        seed,
    ]);
    assert!(alone.status.success());
    assert!(
        common::tree(&out) == common::tree(&clean),
        "salida mezclada"
    );
}

/// Ejecuta `gps run --no-reads` y exige que termine bien; devuelve `stderr`
/// y comprueba que `stdout` es solo la línea de escenario terminado.
fn run_no_reads(config: &std::path::Path, out: &std::path::Path) -> String {
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
        "--threads",
        "2",
        "--no-reads",
    ]);
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(result.status.success(), "{stderr}");
    let stdout = String::from_utf8(result.stdout).unwrap();
    assert!(
        stdout.starts_with("gps: escenario terminado") && stdout.lines().count() == 1,
        "{stdout}"
    );
    stderr
}

/// Ningún fichero de la salida (los comprimidos, descomprimidos) lleva el
/// texto del aviso: el aviso solo va a `stderr` y no cambia ningún byte.
fn assert_no_warning_in(out: &std::path::Path) {
    let files = common::tree(out);
    assert!(files.contains_key(std::path::Path::new("scenario.json")));
    for (path, bytes) in files {
        let text = if path.extension().is_some_and(|e| e == "gz") {
            read_gz(&out.join(&path)).into_bytes()
        } else {
            bytes
        };
        for needle in ["aviso", "umbral"] {
            assert!(
                !text.windows(needle.len()).any(|w| w == needle.as_bytes()),
                "{needle} in {}",
                path.display()
            );
        }
    }
}

/// Una referencia de más de 10 Mb (sumadas sus secuencias: 6 Mb y 4 Mb más
/// una base) avisa en `stderr` con el valor y el umbral, y se simula igual
/// (decisión del responsable, 13/11/2026). El aviso no llega a ningún
/// fichero. Muere si desaparece el aviso, si el umbral pasa a 10^8 o si solo
/// se cuenta la primera secuencia.
#[test]
fn a_reference_over_ten_megabases_warns_and_runs_anyway() {
    let dir = workdir("cli_warn_reference");
    let config = dir.join("config.toml");
    fs::write(
        &config,
        "[reference]\nsequences = [{ id = \"chr1\", length = 6000000 }, \
         { id = \"chr2\", length = 4000001 }]\n[[populations]]\nid = \"P\"\nsize = 1\n",
    )
    .unwrap();
    let out = dir.join("out");
    let stderr = run_no_reads(&config, &out);
    assert_eq!(stderr.lines().count(), 1, "{stderr}");
    assert!(
        stderr.starts_with(
            "gps: aviso: la referencia suma 10000001 bases, más que el umbral de 10000000 (10 Mb); \
             se simula igual"
        ),
        "{stderr}"
    );
    assert!(stderr.contains("el tiempo y el disco crecen"), "{stderr}");
    assert_eq!(
        fs::metadata(out.join("reference.fa")).unwrap().len(),
        // 10000001 bases en líneas de 60 y dos cabeceras.
        10_000_001 + 100_000 + 66_667 + 6 + 6
    );
    assert_no_warning_in(&out);
}

/// Más de 1000 individuos, sumadas las poblaciones (600 y 401), avisan en
/// `stderr` con el valor y el umbral, y el escenario se simula igual. Muere
/// si desaparece el aviso o si solo se cuenta una población.
#[test]
fn more_than_a_thousand_individuals_warn_and_run_anyway() {
    let dir = workdir("cli_warn_individuals");
    let config = dir.join("config.toml");
    fs::write(
        &config,
        "[reference]\nsequences = [{ id = \"chr1\", length = 200 }]\n\
         [[populations]]\nid = \"P\"\nsize = 600\n\
         [[populations]]\nid = \"Q\"\nsize = 401\n",
    )
    .unwrap();
    let out = dir.join("out");
    let stderr = run_no_reads(&config, &out);
    assert_eq!(stderr.lines().count(), 1, "{stderr}");
    assert!(
        stderr.starts_with(
            "gps: aviso: el escenario tiene 1001 individuos, más que el umbral de 1000; \
             se simula igual"
        ),
        "{stderr}"
    );
    assert!(stderr.contains("el tiempo y el disco crecen"), "{stderr}");
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert_eq!(scenario["individuals"].as_array().unwrap().len(), 1001);
    assert_no_warning_in(&out);
}

/// Exactamente en los dos umbrales (10 Mb en dos secuencias y 1000
/// individuos en dos poblaciones, como R2) no hay aviso: `stderr` queda
/// vacío. Muere si un umbral se compara con ≥ o si el de la referencia se
/// escribe más bajo (10^6).
#[test]
fn exactly_at_both_thresholds_there_is_no_warning() {
    let dir = workdir("cli_warn_thresholds");
    let config = dir.join("config.toml");
    fs::write(
        &config,
        "[reference]\nsequences = [{ id = \"chr1\", length = 6000000 }, \
         { id = \"chr2\", length = 4000000 }]\n\
         [[populations]]\nid = \"P\"\nsize = 600\n\
         [[populations]]\nid = \"Q\"\nsize = 400\n",
    )
    .unwrap();
    let out = dir.join("out");
    let stderr = run_no_reads(&config, &out);
    assert!(stderr.is_empty(), "{stderr}");
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert_eq!(scenario["individuals"].as_array().unwrap().len(), 1000);
}

/// En `gps batch`, el aviso de un escenario no hace fallar su fila: las dos
/// filas, una con 1001 individuos y otra con 3, terminan. El aviso de la
/// grande sale una vez por el `stderr` del lote con su id, la pequeña no
/// avisa, y al reanudar (las dos ya terminadas, que se saltan) no se repite.
/// Muere si el lote no reenvía los avisos de sus escenarios.
#[test]
fn a_size_warning_does_not_fail_a_batch_row() {
    let dir = workdir("cli_warn_batch");
    let template = dir.join("template.toml");
    let table = dir.join("table.tsv");
    fs::write(
        &template,
        "[reference]\nsequences = [{ id = \"chr1\", length = 200 }]\n\
         [[populations]]\nid = \"P\"\nsize = {{size}}\n",
    )
    .unwrap();
    fs::write(&table, "scenario_id\tsize\nbig\t1001\nsmall\t3\n").unwrap();
    let out = dir.join("out");
    let run_batch = || {
        let result = gps(&[
            "batch",
            template.to_str().unwrap(),
            table.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--seed",
            SEED,
            "--jobs",
            "2",
            "--no-reads",
        ]);
        let stderr = String::from_utf8(result.stderr).unwrap();
        assert!(result.status.success(), "{stderr}");
        stderr
    };
    let stderr = run_batch();
    let warnings: Vec<&str> = stderr.lines().filter(|l| l.contains("aviso")).collect();
    assert_eq!(warnings.len(), 1, "{stderr}");
    assert!(
        warnings[0].starts_with(
            "gps: aviso en el escenario big: el escenario tiene 1001 individuos, más que el \
             umbral de 1000; se simula igual"
        ),
        "{stderr}"
    );
    assert!(!stderr.contains("small"), "{stderr}");
    let summary = fs::read_to_string(out.join("batch.tsv")).unwrap();
    let statuses: Vec<(&str, &str)> = summary
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (fields[0], fields[2])
        })
        .collect();
    assert_eq!(
        statuses,
        [("big", "complete"), ("small", "complete")],
        "{summary}"
    );
    let resumed = run_batch();
    assert!(!resumed.contains("aviso"), "{resumed}");
    assert_eq!(fs::read_to_string(out.join("batch.tsv")).unwrap(), summary);
}
