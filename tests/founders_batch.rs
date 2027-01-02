//! `gps batch` con `[founders]` (entrega 20, V2-LOT-03 y V2-FUN-06).
//!
//! Cada fila de la tabla rellena los huecos de la plantilla TOML, y los
//! valores de `[founders.parameters]` pueden ser huecos de la tabla: cada
//! fila da otra historia demográfica. Las llaves del fichero demes son huecos
//! de `[founders.parameters]`, no del lote. El lote no valida el modelo: un
//! modelo inválido deja su escenario `failed` y los demás siguen. La huella
//! de reanudación incluye el fichero demes, el mapa de recombinación y, con
//! la clave `python`, las versiones del entorno de ese intérprete, que se
//! preguntan antes de lanzar nada.
//!
//! Las pruebas ejecutan el ayudante con uv (o con el intérprete del entorno
//! fijado, [`locked_python`]); si falta uv, fallan: no se saltan.

mod common;

use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use common::founders::locked_python;
use common::{SEED, gps, read_gz, vcf_records, workdir};
use serde_json::Value;

/// El modelo demes: una población `P` de tamaño constante, con el tamaño
/// como hueco `{{N}}` de `[founders.parameters]`.
const MODEL: &str = "\
time_units: generations
demes:
  - name: P
    epochs:
      - start_size: {{N}}
";

/// La plantilla del lote: el valor del hueco `N` del modelo es a su vez el
/// hueco `{{size}}` de la tabla. Diploide, 4 individuos, una secuencia de
/// 2 kb. `PYTHON` se sustituye por la clave `python` (o por nada) y
/// `TREES` por el valor de `[output] trees`.
const TEMPLATE: &str = "\
ploidy = 2
[reference]
sequences = [{ id = \"chr1\", length = 2000 }]
[[populations]]
id = \"P\"
size = 4
[founders]
model = \"model.yaml\"
snp_rate = 1e-5
recombination_rate = 1e-6
PYTHON
[founders.parameters]
N = {{size}}
[output]
trees = TREES
";

/// Escribe en `dir` el modelo, la plantilla (con la clave `python` dada, si
/// la hay, y `trees`) y la tabla con las filas (`scenario_id`, tamaño).
fn inputs(
    dir: &Path,
    python: Option<&str>,
    trees: bool,
    rows: &[(&str, &str)],
) -> (PathBuf, PathBuf) {
    fs::write(dir.join("model.yaml"), MODEL).unwrap();
    let python = python.map_or_else(String::new, |p| format!("python = \"{p}\""));
    let template = dir.join("template.toml");
    fs::write(
        &template,
        TEMPLATE
            .replace("PYTHON", &python)
            .replace("TREES", &trees.to_string()),
    )
    .unwrap();
    let table = dir.join("table.tsv");
    let mut text = "scenario_id\tsize\n".to_owned();
    for (id, size) in rows {
        text.push_str(&format!("{id}\t{size}\n"));
    }
    fs::write(&table, text).unwrap();
    (template, table)
}

/// `gps batch --no-reads` con `jobs` escenarios a la vez y `threads` hilos
/// por escenario.
fn batch(template: &Path, table: &Path, out: &Path, jobs: usize, threads: usize) -> Output {
    gps(&[
        "batch",
        template.to_str().unwrap(),
        table.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
        "--no-reads",
        "--jobs",
        &jobs.to_string(),
        "--threads",
        &threads.to_string(),
    ])
}

fn batch_ok(template: &Path, table: &Path, out: &Path) -> Output {
    let output = batch(template, table, out, 2, 1);
    assert!(
        output.status.success(),
        "gps batch failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// Las filas de `batch.tsv`, campo a campo, sin la cabecera.
fn summary(out: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(out.join("batch.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

/// La fila de `batch.tsv` de un escenario.
fn row(out: &Path, id: &str) -> Vec<String> {
    summary(out)
        .into_iter()
        .find(|fields| fields[0] == id)
        .unwrap_or_else(|| panic!("{id} no está en batch.tsv"))
}

fn scenario(dir: &Path) -> Value {
    serde_json::from_str(&fs::read_to_string(dir.join("scenario.json")).unwrap()).unwrap()
}

fn stdout(output: &Output) -> String {
    String::from_utf8_lossy(&output.stdout).into_owned()
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// Escribe un guion ejecutable.
fn script(path: &Path, text: &str) {
    fs::write(path, text).unwrap();
    fs::set_permissions(path, fs::Permissions::from_mode(0o755)).unwrap();
}

/// **Cada fila, otra historia** (V2-FUN-06): el hueco `{{size}}` de la
/// tabla rellena el valor de `N` en `[founders.parameters]`, y cada
/// escenario lleva su modelo rellenado en el bloque `founders` de
/// `scenario.json`. Con N = 100 y N = 2000 (θ por base de 4·10⁻³ y
/// 8·10⁻², unos 20 y unos 400 sitios esperados en 2 kb), la población
/// grande tiene más sitios. Muere si el lote rechaza `[founders]` o si las
/// filas no dan modelos distintos.
#[test]
fn each_row_fills_the_founders_parameters_with_its_own_values() {
    let dir = workdir("founders_batch_rows");
    let (template, table) = inputs(&dir, None, false, &[("small", "100"), ("large", "2000")]);
    let out = dir.join("out");
    batch_ok(&template, &table, &out);
    let mut sites = Vec::new();
    for (id, size) in [("small", "100"), ("large", "2000")] {
        assert_eq!(row(&out, id)[2], "complete");
        let founders = &scenario(&out.join(id))["founders"];
        assert_eq!(founders["model"]["parameters"]["N"], size);
        assert_eq!(founders["model"]["filled"], MODEL.replace("{{N}}", size));
        assert_eq!(founders["model"]["file"], "model.yaml");
        let records = vcf_records(&read_gz(&out.join(id).join("truth.vcf.gz"))).len();
        assert_eq!(founders["counts"]["sites"], records as u64);
        sites.push(records);
    }
    assert!(sites[0] > 0, "{sites:?}");
    assert!(sites[1] > 4 * sites[0], "{sites:?}");
}

/// **Las llaves del fichero demes no son huecos del lote** (V2-FUN-06,
/// F1-LOT-03): solo la plantilla TOML tiene huecos del lote. La tabla no
/// necesita una columna `N` para el `{{N}}` del modelo (la prueba anterior
/// ya lo ejercita) y, si la trae, es una columna sin hueco: un error del
/// lote antes de crear nada. Muere si el lote buscara huecos también en el
/// fichero demes.
#[test]
fn braces_in_the_demes_file_are_not_batch_holes() {
    let dir = workdir("founders_batch_model_braces");
    let (template, table) = inputs(&dir, None, false, &[("a", "100")]);
    fs::write(&table, "scenario_id\tsize\tN\na\t100\t100\n").unwrap();
    let out = dir.join("out");
    let output = batch(&template, &table, &out, 1, 1);
    assert!(!output.status.success());
    assert!(
        stderr(&output).contains("la columna «N» no aparece como hueco"),
        "{}",
        stderr(&output)
    );
    assert!(!out.exists());
}

/// **Un modelo inválido falla su escenario, no el lote** (V2-LOT-03): el
/// lote no valida el modelo; el ayudante lo rechaza en ese escenario, que
/// queda `failed` con el mensaje del ayudante en la columna `error` (que
/// sigue en la línea siguiente a la de `gps: error`), y los demás terminan.
/// El lote sale con código 1. Muere si el lote abortara entero o si la
/// columna `error` perdiera el mensaje del ayudante.
#[test]
fn an_invalid_model_in_one_row_fails_that_scenario_only() {
    let dir = workdir("founders_batch_invalid");
    let (template, table) = inputs(
        &dir,
        None,
        false,
        &[("before", "100"), ("negative", "-5"), ("after", "200")],
    );
    let out = dir.join("out");
    let output = batch(&template, &table, &out, 1, 1);
    assert_eq!(output.status.code(), Some(1), "{}", stderr(&output));
    assert_eq!(row(&out, "before")[2], "complete");
    assert_eq!(row(&out, "after")[2], "complete");
    let failed = row(&out, "negative");
    assert_eq!(failed[2], "failed");
    let error = &failed[7];
    assert!(
        error.contains("ayudante de Python") && error.contains("el modelo demes no es válido"),
        "{error}"
    );
    assert!(out.join("before/truth.vcf.gz").is_file());
    assert!(out.join("after/truth.vcf.gz").is_file());
}

/// **Reanudar con el mismo fichero demes salta; cambiarlo rehace**
/// (V2-LOT-03, F1-LOT-03 D1): el fichero demes entra en la huella de
/// reanudación. Un cambio que no toca la plantilla (un comentario al final
/// del modelo) cambia `config_hash` de todos los escenarios, que se rehacen.
/// Muere si el fichero demes no entra en la huella.
#[test]
fn changing_the_demes_file_redoes_the_scenarios_and_keeping_it_skips_them() {
    let dir = workdir("founders_batch_resume");
    let (template, table) = inputs(&dir, None, false, &[("a", "100"), ("b", "200")]);
    let out = dir.join("out");
    batch_ok(&template, &table, &out);
    let first = summary(&out);
    let again = batch_ok(&template, &table, &out);
    assert!(
        stdout(&again).contains("2 escenarios, 2 ya terminados, 0 por ejecutar"),
        "{}",
        stdout(&again)
    );
    assert_eq!(summary(&out), first);

    fs::write(dir.join("model.yaml"), format!("{MODEL}# otra versión\n")).unwrap();
    let changed = batch_ok(&template, &table, &out);
    assert!(
        stdout(&changed).contains("2 escenarios, 0 ya terminados, 2 por ejecutar"),
        "{}",
        stdout(&changed)
    );
    let second = summary(&out);
    for (before, after) in first.iter().zip(&second) {
        assert_eq!(before[0], after[0]);
        assert_eq!(after[2], "complete");
        assert_ne!(before[6], after[6], "config_hash de {}", before[0]);
        // El modelo rellenado es el mismo salvo el comentario: la misma
        // historia y la misma semilla dan la misma verdad.
        assert_eq!(before[5], after[5], "vcf_blake3 de {}", before[0]);
    }
}

/// **Cambiar el mapa de recombinación rehace los escenarios** (V2-LOT-03):
/// el mapa entra en la huella de reanudación, como el fichero demes. Con la
/// plantilla con `recombination_map` en vez de la tasa uniforme, reanudar
/// con el mismo mapa salta; una línea en blanco al final (que no es una
/// fila: el mapa leído es el mismo) cambia `config_hash` de todos los
/// escenarios, que se rehacen con la misma verdad. Cada escenario anota el
/// mapa en `scenario.json`. Muere si el mapa no entra en la huella.
#[test]
fn changing_the_recombination_map_redoes_the_scenarios() {
    let dir = workdir("founders_batch_map");
    let (template, table) = inputs(&dir, None, false, &[("a", "100"), ("b", "200")]);
    let text = fs::read_to_string(&template).unwrap();
    assert!(text.contains("recombination_rate = 1e-6\n"), "{text}");
    fs::write(
        &template,
        text.replace(
            "recombination_rate = 1e-6",
            "recombination_map = \"mapa.txt\"",
        ),
    )
    .unwrap();
    let map = "Chromosome Position(bp) Rate(cM/Mb)\nchr1 0 100\nchr1 1000 0\n";
    fs::write(dir.join("mapa.txt"), map).unwrap();
    let out = dir.join("out");
    batch_ok(&template, &table, &out);
    let first = summary(&out);
    for id in ["a", "b"] {
        assert_eq!(row(&out, id)[2], "complete");
        let founders = &scenario(&out.join(id))["founders"];
        assert_eq!(founders["recombination_map"]["file"], "mapa.txt");
        assert_eq!(
            founders["recombination_map"]["blake3"],
            blake3::hash(map.as_bytes()).to_hex().as_str()
        );
    }
    let again = batch_ok(&template, &table, &out);
    assert!(
        stdout(&again).contains("2 escenarios, 2 ya terminados, 0 por ejecutar"),
        "{}",
        stdout(&again)
    );
    fs::write(dir.join("mapa.txt"), format!("{map}\n")).unwrap();
    let changed = batch_ok(&template, &table, &out);
    assert!(
        stdout(&changed).contains("2 escenarios, 0 ya terminados, 2 por ejecutar"),
        "{}",
        stdout(&changed)
    );
    let second = summary(&out);
    for (before, after) in first.iter().zip(&second) {
        assert_eq!(after[2], "complete");
        assert_ne!(before[6], after[6], "config_hash de {}", before[0]);
        assert_eq!(before[5], after[5], "vcf_blake3 de {}", before[0]);
    }
}

/// **`selfing_recombination_rate` puede ser un hueco de la tabla**
/// (V3-AUT-09), como las demás tasas: cada escenario anota la de su fila.
#[test]
fn the_selfing_recombination_rate_can_be_a_placeholder_of_the_table() {
    let dir = workdir("founders_batch_selfing_recombination");
    let (template, table) = inputs(&dir, None, false, &[("a", "1e-5"), ("b", "0")]);
    let text = fs::read_to_string(&template).unwrap();
    let text = text.replace("N = {{size}}", "N = 100").replace(
        "recombination_rate = 1e-6",
        "recombination_rate = 1e-6\nselfing = 0.5\nselfing_recombination_rate = {{size}}",
    );
    fs::write(&template, text).unwrap();
    let out = dir.join("out");
    batch_ok(&template, &table, &out);
    for (id, rate) in [("a", 1e-5), ("b", 0.0)] {
        assert_eq!(row(&out, id)[2], "complete");
        let founders = &scenario(&out.join(id))["founders"];
        assert_eq!(founders["selfing"]["recombination_rate"], rate, "{id}");
    }
}

/// **Los avisos de los fundadores llegan al `stderr` del lote** (F1-LOT-03,
/// V2-REC-03; medio 1 de la revisión de la entrega 20): con un mapa que
/// empieza en la posición 500, cada escenario avisa de sus 500 bases
/// rellenadas, y el lote reenvía el aviso con el id del escenario. Muere si
/// el aviso no lleva la forma de los avisos de gps (`gps: aviso: `), que es
/// la única que el lote reenvía.
#[test]
fn the_filled_bases_warning_of_each_scenario_reaches_the_batch() {
    let dir = workdir("founders_batch_map_warning");
    let (template, table) = inputs(&dir, None, false, &[("a", "100"), ("b", "200")]);
    let text = fs::read_to_string(&template).unwrap();
    fs::write(
        &template,
        text.replace(
            "recombination_rate = 1e-6",
            "recombination_map = \"mapa.txt\"",
        ),
    )
    .unwrap();
    fs::write(
        dir.join("mapa.txt"),
        "Chromosome Position(bp) Rate(cM/Mb)\nchr1 500 100\nchr1 1000 0\n",
    )
    .unwrap();
    let output = batch_ok(&template, &table, &dir.join("out"));
    let message = stderr(&output);
    for id in ["a", "b"] {
        assert!(
            message.contains(&format!(
                "gps: aviso en el escenario {id}: [founders] recombination_map mapa.txt: la \
                 secuencia «chr1» empieza en la posición 500 del mapa; sus primeras 500 bases \
                 no tenían tasa y se rellenaron con la de su primera fila, 1e-6 por base y \
                 generación"
            )),
            "{id}: {message}"
        );
    }
}

/// **Un solo hilo de cálculo numérico** (entrega 28): los dos sitios que
/// importan numpy, la pregunta por las versiones de la clave `python`
/// (`-I -c …`) y el ayudante, reciben `OPENBLAS_NUM_THREADS=1` y
/// `OMP_NUM_THREADS=1`, aunque quien lanza gps las tenga a otro valor. El
/// intérprete es un envoltorio que las anota. Muere si falta alguna en
/// alguno de los dos. El guion con que uv prepara el entorno también es
/// Python, pero solo importa `sys` y no las necesita.
#[test]
fn python_runs_with_a_single_numeric_thread() {
    let dir = workdir("founders_batch_python_threads");
    let log = dir.join("threads.log");
    script(
        &dir.join("python-threads.sh"),
        &format!(
            "#!/bin/sh\necho \"$2 $OPENBLAS_NUM_THREADS $OMP_NUM_THREADS\" >> '{}'\nexec '{}' \
             \"$@\"\n",
            log.display(),
            locked_python().display()
        ),
    );
    let (template, table) = inputs(&dir, Some("./python-threads.sh"), false, &[("a", "100")]);
    let output = Command::new(env!("CARGO_BIN_EXE_gps"))
        .arg("batch")
        .args([&template, &table])
        .arg("--output")
        .arg(dir.join("out"))
        .args(["--seed", SEED, "--no-reads"])
        .env("OPENBLAS_NUM_THREADS", "7")
        .env("OMP_NUM_THREADS", "7")
        .output()
        .unwrap();
    assert!(output.status.success(), "{}", stderr(&output));
    let log = fs::read_to_string(&log).unwrap();
    let mut launches: Vec<&str> = log.lines().collect();
    launches.sort_unstable();
    launches.dedup();
    assert_eq!(launches, ["-c 1 1", "founders_helper.py 1 1"]);
}

/// Un intérprete envoltorio del entorno fijado que, al ejecutar el ayudante,
/// le hace ver msprime, tskit, demes y numpy 9.9.9 (unos `dist-info` falsos
/// delante en la búsqueda: `importlib.metadata` lee esa versión, pero se
/// importa el paquete de verdad), así que el ayudante avisa de las cuatro.
/// Las versiones que pregunta el lote (`-I -c …`) son las de verdad.
fn wrapper_with_other_versions(path: &Path, fake: &Path) {
    for name in ["msprime", "tskit", "demes", "numpy"] {
        let info = fake.join(format!("{name}-9.9.9.dist-info"));
        fs::create_dir_all(&info).unwrap();
        fs::write(
            info.join("METADATA"),
            format!("Metadata-Version: 2.1\nName: {name}\nVersion: 9.9.9\n"),
        )
        .unwrap();
    }
    let python = locked_python().display().to_string();
    let launcher = format!(
        "import runpy, sys; sys.path.insert(0, '{}'); sys.argv = sys.argv[1:]; \
         runpy.run_path(sys.argv[0], run_name='__main__')",
        fake.display()
    );
    script(
        path,
        &format!(
            "#!/bin/sh\n\
             if [ \"$2\" = \"-c\" ]; then\n\
             \texec '{python}' \"$@\"\n\
             fi\n\
             shift\n\
             exec '{python}' -I -c \"{launcher}\" \"$@\"\n"
        ),
    );
}

/// **Los avisos del ayudante llegan al lote, y no tapan el error** (medio 1
/// y menor 3 de la revisión de la entrega 20). Con la clave `python` y un
/// intérprete cuyo ayudante ve otras versiones de los cuatro paquetes:
///
/// - en los escenarios que terminan, el lote reenvía cada aviso del
///   ayudante con el id del escenario, con la forma de los avisos de gps y
///   sin repetir el «aviso: » del ayudante;
/// - en el que falla (N = −5, un modelo demes inválido), la columna `error`
///   de `batch.tsv` lleva el error del ayudante y ninguno de sus avisos, que
///   antes llenaban sus 500 caracteres y lo tapaban.
///
/// Muere si los avisos del ayudante salen sin el prefijo de gps o si la
/// columna `error` los recoge.
#[test]
fn the_helper_warnings_reach_the_batch_and_stay_out_of_the_error_column() {
    let dir = workdir("founders_batch_helper_warnings");
    let interpreter = dir.join("python-versions.sh");
    wrapper_with_other_versions(&interpreter, &dir.join("fake-site"));
    let (template, table) = inputs(
        &dir,
        Some("./python-versions.sh"),
        false,
        &[("a", "100"), ("bad", "-5")],
    );
    let out = dir.join("out");
    let output = batch(&template, &table, &out, 1, 1);
    assert_eq!(output.status.code(), Some(1), "{}", stderr(&output));
    let message = stderr(&output);
    for name in ["msprime", "tskit", "demes", "numpy"] {
        assert!(
            message.contains(&format!(
                "gps: aviso en el escenario a: {name} 9.9.9 en vez de la versión fijada"
            )),
            "{name}: {message}"
        );
    }
    assert!(!message.contains("aviso: aviso"), "{message}");
    assert_eq!(row(&out, "a")[2], "complete");
    let failed = row(&out, "bad");
    assert_eq!(failed[2], "failed");
    let error = &failed[7];
    assert!(
        error.contains("ayudante de Python") && error.contains("el modelo demes no es válido"),
        "{error}"
    );
    assert!(!error.contains("aviso"), "{error}");
}

/// Un intérprete envoltorio del entorno fijado: anota en `log` cada vez que
/// se le preguntan las versiones (`-I -c …`) y, si `numpy` es `Some`, informa
/// esa versión de numpy en vez de la suya. El ayudante se ejecuta con el
/// intérprete de verdad.
fn wrapper(path: &Path, log: &Path, numpy: Option<&str>) {
    let python = locked_python().display().to_string();
    let filter = numpy.map_or_else(String::new, |version| {
        format!(" | sed 's/\"numpy\":\"[^\"]*\"/\"numpy\":\"{version}\"/'")
    });
    script(
        path,
        &format!(
            "#!/bin/sh\n\
             if [ \"$2\" = \"-c\" ]; then\n\
             \techo query >> '{}'\n\
             \t'{python}' \"$@\"{filter}\n\
             \texit $?\n\
             fi\n\
             exec '{python}' \"$@\"\n",
            log.display()
        ),
    );
}

/// **Con la clave `python`, las versiones del entorno entran en la huella**
/// (V2-LOT-03): se preguntan una sola vez por intérprete (dos filas, una
/// pregunta), y si el mismo intérprete, en la misma ruta y con la misma
/// plantilla, informa otra versión de numpy, `config_hash` cambia y los
/// escenarios se rehacen. Muere si las versiones no entran en la huella o se
/// preguntan una vez por escenario.
#[test]
fn the_python_key_puts_the_environment_versions_in_the_resume_fingerprint() {
    let dir = workdir("founders_batch_python_versions");
    let interpreter = dir.join("python-wrapper.sh");
    let log = dir.join("queries.log");
    wrapper(&interpreter, &log, None);
    let (template, table) = inputs(
        &dir,
        Some("./python-wrapper.sh"),
        false,
        &[("a", "100"), ("b", "200")],
    );
    let out = dir.join("out");
    batch_ok(&template, &table, &out);
    assert_eq!(fs::read_to_string(&log).unwrap(), "query\n");
    let first = summary(&out);
    assert!(first.iter().all(|fields| fields[2] == "complete"));
    for id in ["a", "b"] {
        assert_eq!(
            scenario(&out.join(id))["founders"]["helper"]["runner"],
            "python"
        );
    }

    // Lo mismo otra vez: se salta.
    let again = batch_ok(&template, &table, &out);
    assert!(
        stdout(&again).contains("2 ya terminados, 0 por ejecutar"),
        "{}",
        stdout(&again)
    );

    // El mismo intérprete informa otra versión de numpy.
    wrapper(&interpreter, &log, Some("9.9.9"));
    let changed = batch_ok(&template, &table, &out);
    assert!(
        stdout(&changed).contains("0 ya terminados, 2 por ejecutar"),
        "{}",
        stdout(&changed)
    );
    let second = summary(&out);
    for (before, after) in first.iter().zip(&second) {
        assert_ne!(before[6], after[6], "config_hash de {}", before[0]);
    }
}

/// **Un intérprete de la clave `python` que no da sus versiones es un error
/// del lote antes de lanzar nada** (V2-LOT-03): si no existe, o si le falta
/// un paquete (el intérprete del entorno fijado sin `site`, `-S`, no ve sus
/// paquetes), el lote sale con un error que nombra el intérprete y no crea
/// la salida. Muere si el lote lanzara los escenarios y los dejara
/// `failed`.
#[test]
fn an_interpreter_that_cannot_give_its_versions_stops_the_batch_before_launching() {
    let dir = workdir("founders_batch_python_missing");
    let (template, table) = inputs(&dir, Some("./no-such-python"), false, &[("a", "100")]);
    let out = dir.join("out");
    let output = batch(&template, &table, &out, 1, 1);
    assert_eq!(output.status.code(), Some(1));
    let message = stderr(&output);
    assert!(
        message.contains(&dir.join("no-such-python").display().to_string()),
        "{message}"
    );
    assert!(message.contains("[founders] python"), "{message}");
    assert!(!out.exists(), "{message}");

    let bare = dir.join("bare-python.sh");
    script(
        &bare,
        &format!(
            "#!/bin/sh\nexec '{}' -S \"$@\"\n",
            locked_python().display()
        ),
    );
    let (template, table) = inputs(&dir, Some("./bare-python.sh"), false, &[("a", "100")]);
    let output = batch(&template, &table, &out, 1, 1);
    assert_eq!(output.status.code(), Some(1));
    let message = stderr(&output);
    assert!(
        message.contains("bare-python.sh") && message.contains("falta el paquete msprime"),
        "{message}"
    );
    assert!(!out.exists(), "{message}");
}

/// **Reproducibilidad con genealogías** (V2-LOT-01, F1-LOT-05): el mismo
/// lote con `[output] trees = true`, una vez con un escenario y un hilo a la
/// vez y otra con dos y tres, da el mismo `batch.tsv` salvo la columna de
/// los segundos. Los `.trees` (que tskit nunca escribe igual dos veces) se
/// escriben pero no entran en la huella (`vcf_blake3` es la del VCF); su
/// tamaño sí entra en `bytes`, y es el mismo.
#[test]
fn the_same_batch_with_trees_gives_the_same_summary_with_any_threads() {
    let dir = workdir("founders_batch_reproducible");
    let (template, table) = inputs(&dir, None, true, &[("a", "100"), ("b", "300"), ("c", "50")]);
    let one = dir.join("one");
    let many = dir.join("many");
    for (out, jobs, threads) in [(&one, 1, 1), (&many, 2, 3)] {
        let output = batch(&template, &table, out, jobs, threads);
        assert!(output.status.success(), "{}", stderr(&output));
    }
    let without_seconds = |out: &Path| {
        let mut rows = summary(out);
        for fields in &mut rows {
            fields[3] = String::new();
        }
        rows
    };
    let first = without_seconds(&one);
    assert_eq!(first.len(), 3);
    assert!(first.iter().all(|fields| fields[2] == "complete"));
    assert_eq!(first, without_seconds(&many));
    // Las genealogías están y no son iguales byte a byte entre las dos
    // ejecuciones: si entraran en la huella, `batch.tsv` cambiaría.
    for id in ["a", "b", "c"] {
        let trees = |out: &Path| fs::read(out.join(id).join("trees/chr1.trees")).unwrap();
        assert_ne!(trees(&one), trees(&many), "{id}");
    }
}
