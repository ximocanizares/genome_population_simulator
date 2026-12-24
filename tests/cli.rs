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

/// **Sin nada que generar no hace falta espectro** (menor m4 de la revisión
/// de la versión 0.5.0): con `snps = 0` y una sección `[snvs]` vacía o solo
/// con `insertion_fraction`, sin `frequencies`, el escenario termina sin
/// registros; con `snps = 1` sigue haciendo falta. Hasta la versión 0.5.0
/// las tres primeras se rechazaban («necesita `frequencies` porque la
/// matriz se genera»).
#[test]
fn nothing_to_generate_needs_no_frequency_spectrum() {
    let dir = workdir("cli_nothing_to_generate");
    for (index, snvs) in ["snps = 0", "", "insertion_fraction = 0.3", "snps = 1"]
        .into_iter()
        .enumerate()
    {
        let config = dir.join(format!("config{index}.toml"));
        fs::write(
            &config,
            format!(
                "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 500 }}]\n\
                 [snvs]\n{snvs}\n[[populations]]\nid = \"P1\"\nsize = 2\n"
            ),
        )
        .unwrap();
        let out = dir.join(format!("out{index}"));
        if snvs == "snps = 1" {
            let result = gps(&[
                "run",
                config.to_str().unwrap(),
                "--output",
                out.to_str().unwrap(),
            ]);
            assert_eq!(result.status.code(), Some(1));
            let stderr = String::from_utf8(result.stderr).unwrap();
            assert!(stderr.contains("necesita `frequencies`"), "{stderr}");
        } else {
            run_ok(&config, &out, 2);
            assert!(vcf_records(&read_gz(&out.join("truth.vcf.gz"))).is_empty());
        }
    }
}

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

/// **Una región de `[[snvs.regions]]` que pasa del final de su secuencia** se
/// rechaza con la región y la longitud, sin salida. Se comprueba al cargar
/// la referencia (con un FASTA, la longitud no se sabe antes). Añadido tras
/// la revisión de la versión 0.5.0 (hallazgo C-4): muere si desaparece la
/// comprobación.
#[test]
fn a_region_past_the_end_of_its_sequence_is_refused() {
    let dir = workdir("cli_region_past_end");
    let config = dir.join("config.toml");
    fs::write(
        &config,
        format!(
            "seed = \"{SEED}\"\n{SMALL}[[snvs.regions]]\nsequence = \"chr1\"\nstart = 1\n\
             end = 5001\nweight = 1\n"
        ),
    )
    .unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("chr1:1-5001 pasa del final de la secuencia (5000)"),
        "{stderr}"
    );
    assert!(!out.exists());
}

/// **Caso límite 135: un enlace simbólico colgante como `--output`** (hallazgo
/// C-2 de la revisión de la versión 0.5.0). Es una salida que existe: el
/// error sale **antes de simular**, dice que es un enlace y no toca ni el
/// enlace ni su destino. Antes, la comprobación inicial seguía el enlace
/// (no veía nada), se simulaba el escenario entero y fallaba al renombrar
/// diciendo «¿otro gps run con la misma --output?». Para saber que no se
/// simuló, la configuración pide más SNP que posiciones: si se llegara a
/// simular, el error sería ese. Muere si la comprobación inicial vuelve a
/// seguir los enlaces.
#[test]
fn a_dangling_symlink_as_output_is_refused_before_simulating() {
    let dir = workdir("cli_dangling_output");
    let config = dir.join("config.toml");
    fs::write(
        &config,
        format!(
            "seed = \"{SEED}\"\n{}",
            SMALL.replace("snps = 40", "snps = 5001")
        ),
    )
    .unwrap();
    let out = dir.join("out");
    let target = dir.join("missing");
    std::os::unix::fs::symlink(&target, &out).unwrap();
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("ya existe (es un enlace simbólico"),
        "{stderr}"
    );
    assert!(!stderr.contains("5001"), "it simulated: {stderr}");
    assert_eq!(fs::read_link(&out).unwrap(), target);
    assert!(!target.exists());
    assert!(partials(&dir).is_empty());
}

/// **Caso límite 134: `gps run` con la salida estándar o la de errores
/// cerradas** (hallazgo C-1 de la revisión de la versión 0.5.0). Cada una
/// va a una tubería cuyo lector ya se cerró, como en `gps run … | head -1`.
/// El escenario (1001 individuos sobre 200 pb, sin lecturas) escribe un
/// aviso de tamaño en `stderr` durante la simulación y la línea de
/// «escenario terminado» en `stdout`. Con cualquiera de las dos cerradas, o
/// las dos, termina con código 0, deja el escenario completo y ningún
/// temporal; y un escenario que falla (sin semilla) sale con código 1, no
/// con un pánico. Antes, `println!` y `eprintln!` daban un pánico (código
/// 101) y, con `stderr` cerrada, el pánico del aviso dejaba el temporal.
/// Muere si cualquiera de las escrituras de `gps run` vuelve a usar
/// `println!` o `eprintln!`.
#[test]
fn a_closed_stdout_or_stderr_does_not_abort_a_run() {
    let dir = workdir("cli_closed_streams");
    let config = dir.join("config.toml");
    let text = "[reference]\nsequences = [{ id = \"chr1\", length = 200 }]\n\
                [[populations]]\nid = \"P\"\nsize = 1001\n";
    fs::write(&config, format!("seed = \"{SEED}\"\n{text}")).unwrap();
    let unseeded = dir.join("unseeded.toml");
    fs::write(&unseeded, text).unwrap();
    let closed = || {
        let (reader, writer) = std::io::pipe().unwrap();
        drop(reader);
        writer
    };
    for (case, close_stdout, close_stderr) in [
        ("stdout", true, false),
        ("stderr", false, true),
        ("both", true, true),
    ] {
        let run = |config: &std::path::Path, out: &std::path::Path| {
            let mut command = Command::new(env!("CARGO_BIN_EXE_gps"));
            command.args([
                "run",
                config.to_str().unwrap(),
                "--output",
                out.to_str().unwrap(),
                "--threads",
                "2",
            ]);
            if close_stdout {
                command.stdout(closed());
            }
            if close_stderr {
                command.stderr(closed());
            }
            command.output().unwrap()
        };
        let out = dir.join(case);
        let result = run(&config, &out);
        assert_eq!(
            result.status.code(),
            Some(0),
            "{case}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
        if !close_stderr {
            assert!(
                String::from_utf8_lossy(&result.stderr).contains("gps: aviso:"),
                "{case}: the warning must be written"
            );
        }
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        assert_eq!(scenario["individuals"].as_array().unwrap().len(), 1001);
        assert!(partials(&dir).is_empty(), "{case}: {:?}", partials(&dir));
        let failed = dir.join(format!("{case}-failed"));
        let result = run(&unseeded, &failed);
        assert_eq!(result.status.code(), Some(1), "{case}");
        assert!(!failed.exists());
    }
    assert!(partials(&dir).is_empty());
}

/// **`--output` repetida es un error de argumentos** (hallazgo C-5 de la
/// revisión de la versión 0.5.0): código 2, con el texto de uso y un
/// mensaje que lo dice, sin crear ninguna de las dos salidas. Antes valía
/// la última sin avisar. En `gps run` y en `gps batch`.
#[test]
fn a_repeated_output_is_refused() {
    let dir = workdir("cli_repeated_output");
    let config = dir.join("config.toml");
    fs::write(&config, format!("seed = \"{SEED}\"\n{SMALL}")).unwrap();
    let (a, b) = (dir.join("a"), dir.join("b"));
    for command in ["run", "batch"] {
        let result = gps(&[
            command,
            config.to_str().unwrap(),
            "--output",
            a.to_str().unwrap(),
            "--output",
            b.to_str().unwrap(),
        ]);
        assert_eq!(result.status.code(), Some(2), "{command}");
        let stderr = String::from_utf8(result.stderr).unwrap();
        assert!(
            stderr.contains("--output aparece más de una vez"),
            "{command}: {stderr}"
        );
        assert!(!a.exists() && !b.exists(), "{command}");
    }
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

/// Ejecuta un individuo de identificador de `individual` caracteres sobre
/// una secuencia de 9999 bases de identificador de `sequence` caracteres,
/// con PCR y, si `chimeras`, quimeras a tasa 1; 45× dan 1500 parejas.
/// `reads` son claves más de `[reads]`. Devuelve la salida de `gps run` y la
/// longitud del nombre más largo escrito (sin la `@`), si terminó.
fn run_with_long_names(
    name: &str,
    individual: usize,
    sequence: usize,
    chimeras: bool,
    reads: &str,
) -> (std::process::Output, Option<usize>) {
    let dir = workdir(name);
    let (individual, sequence) = ("I".repeat(individual), "S".repeat(sequence));
    let chimeras = if chimeras {
        "[reads.chimeras]\nrate = 1\n"
    } else {
        ""
    };
    let config = dir.join("config.toml");
    fs::write(
        &config,
        format!(
            "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"{sequence}\", length = 9999 }}]\n\
             [[populations]]\nid = \"P\"\nindividual_ids = [\"{individual}\"]\n\
             [reads]\ncoverage = 45\n{reads}\
             [reads.pcr]\nduplicate_fraction = 0.2\ncycles = 10\nefficiency = 0.9\n{chimeras}"
        ),
    )
    .unwrap();
    let out = dir.join("out");
    let output = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--threads",
        "1",
    ]);
    let longest = output.status.success().then(|| {
        read_gz(&out.join("reads").join(format!("{individual}_R1.fastq.gz")))
            .lines()
            .step_by(4)
            .map(|header| header.len() - 1)
            .max()
            .unwrap()
    });
    if !output.status.success() {
        assert!(!out.exists(), "a failed run leaves no output");
    }
    (output, longest)
}

/// **Caso límite 103** (F1-LEC-03, decidido por el responsable el
/// 14/11/2026): el nombre de lectura no pasa de 254 caracteres, el máximo de
/// SAM y BAM. Con PCR y quimeras a tasa 1 (el nombre más largo: 10 campos),
/// el nombre más largo posible mide `I + 2·S + 39` con 4 cifras de posición
/// (9999 bases), 4 de pareja y de familia (1500 parejas) y 3 de unión
/// (inserto máximo 450): con `I = 95` y `S = 60` son 254 y se escribe; con
/// `I = 96`, 255, y `gps run` falla con un error que nombra al individuo,
/// la longitud y el límite, sin salida.
///
/// **Fixture saturado**: se exige además que el nombre más largo escrito
/// mida exactamente 254, es decir, que alguna lectura llegue a la vez a una
/// posición, una pareja, una familia y una unión con todas sus cifras. Así
/// la prueba de 255 falla si la cota se queda corta en un solo carácter (por
/// ejemplo, sin el término de la quimera, o con `>=`): no hay holgura entre
/// la cota y lo escrito que tape un error de uno.
#[test]
fn a_read_name_of_254_characters_is_written_and_one_of_255_is_refused() {
    let (output, longest) = run_with_long_names("cli_name_254_chimeras", 95, 60, true, "");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(longest, Some(254));
    let (output, longest) = run_with_long_names("cli_name_255_chimeras", 96, 60, true, "");
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(longest, None);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains(&format!(
            "el nombre de lectura de «{}» puede medir hasta 255 caracteres, más que los 254 \
             que admiten SAM y BAM",
            "I".repeat(96)
        )),
        "{stderr}"
    );
}

/// **Caso límite 103, con el inserto máximo en su tope** (1000 pb) y
/// quimeras: la unión más larga es el inserto máximo menos uno, 999, de tres
/// cifras como con 450, así que la cota es la misma, `I + 2·S + 39`: con
/// `I = 95` y `S = 60` son 254 y se escribe (el más largo escrito mide 254).
/// Añadido tras la revisión de la versión 0.5.0 (hallazgo B-6): muere si la
/// unión se cuenta con las cifras del inserto máximo (1000, cuatro) y no
/// con las del máximo menos uno, que con 450 dan lo mismo.
#[test]
fn with_the_maximum_insert_of_1000_the_junction_has_three_digits() {
    let (output, longest) = run_with_long_names(
        "cli_name_254_insert_1000",
        95,
        60,
        true,
        "insert_max = 1000\n",
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(longest, Some(254));
}

/// **Caso límite 103, sin quimeras** (con PCR, 9 campos): el nombre más
/// largo posible mide `I + S + 27`; con `I = 167` y `S = 60` son 254 y se
/// escribe, también saturado (el más largo escrito mide 254); con `I = 168`,
/// 255 y error. Muere si la cota cuenta las quimeras sin haberlas o si
/// olvida la familia de la PCR.
#[test]
fn without_chimeras_the_read_name_limit_is_exact_too() {
    let (output, longest) = run_with_long_names("cli_name_254_plain", 167, 60, false, "");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(longest, Some(254));
    let (output, longest) = run_with_long_names("cli_name_255_plain", 168, 60, false, "");
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(longest, None);
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("puede medir hasta 255 caracteres"),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

/// **Caso límite 104, el tope de hilos y trabajos** (F1-LOT-06, decidido por
/// el responsable el 14/11/2026): `--threads` y `--jobs` admiten hasta 1024,
/// en `gps run` y en `gps batch`; 1025 es un error de argumentos (código 2,
/// con el texto de uso) que no crea nada, ni la salida ni su temporal. Muere
/// si el tope se mueve una unidad en cualquier sentido o si falta en alguna
/// de las tres opciones.
#[test]
fn threads_and_jobs_go_up_to_1024() {
    let dir = workdir("cli_parallelism_cap");
    let config = dir.join("config.toml");
    fs::write(&config, SMALL).unwrap();
    fs::write(dir.join("table.tsv"), "scenario_id\none\n").unwrap();
    let s = |path: &std::path::Path| path.to_str().unwrap().to_owned();
    let table = s(&dir.join("table.tsv"));
    for (name, value, accepted) in [("ok", "1024", true), ("over", "1025", false)] {
        let run_out = dir.join(format!("run_{name}"));
        let batch_threads = dir.join(format!("batch_threads_{name}"));
        let batch_jobs = dir.join(format!("batch_jobs_{name}"));
        let cases: [Vec<String>; 3] = [
            vec![
                "run".into(),
                s(&config),
                "--output".into(),
                s(&run_out),
                "--seed".into(),
                SEED.into(),
                "--threads".into(),
                value.into(),
            ],
            vec![
                "batch".into(),
                s(&config),
                table.clone(),
                "--output".into(),
                s(&batch_threads),
                "--seed".into(),
                SEED.into(),
                "--threads".into(),
                value.into(),
            ],
            vec![
                "batch".into(),
                s(&config),
                table.clone(),
                "--output".into(),
                s(&batch_jobs),
                "--seed".into(),
                SEED.into(),
                "--jobs".into(),
                value.into(),
            ],
        ];
        for (args, out) in cases.iter().zip([&run_out, &batch_threads, &batch_jobs]) {
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            let result = gps(&args);
            let stderr = String::from_utf8_lossy(&result.stderr);
            if accepted {
                assert!(result.status.success(), "{args:?}: {stderr}");
            } else {
                assert_eq!(result.status.code(), Some(2), "{args:?}: {stderr}");
                assert!(
                    stderr.contains("necesita un entero de 1 a 1024: 1025"),
                    "{stderr}"
                );
                assert!(stderr.contains("--help"), "{stderr}");
                assert!(!out.exists(), "{args:?}");
            }
        }
    }
    let leftovers: Vec<String> = fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.contains("over") || name.ends_with(".gps-partial"))
        .collect();
    assert!(leftovers.is_empty(), "{leftovers:?}");
}

/// Ejecuta `gps run` con lecturas sobre una secuencia de 200 bases (más
/// corta que el inserto mínimo: no sale ninguna pareja, así que la prueba es
/// rápida) y 10 individuos a la cobertura `coverage`; devuelve `stderr` sin
/// el aviso de cero parejas (caso límite 148), que desde la versión 0.8.0
/// sale siempre con lecturas, porque ninguna longitud del inserto cabe en
/// 200 bases: se exige que salga una vez con lecturas y ninguna sin ellas.
fn run_read_volume(name: &str, coverage: &str, no_reads: bool) -> String {
    let dir = workdir(name);
    let config = dir.join("config.toml");
    fs::write(
        &config,
        format!(
            "[reference]\nsequences = [{{ id = \"chr1\", length = 200 }}]\n\
             [[populations]]\nid = \"P\"\nsize = 10\n[reads]\ncoverage = {coverage}\n"
        ),
    )
    .unwrap();
    let out = dir.join("out");
    let mut args = vec![
        "run",
        config.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
        "--threads",
        "2",
    ];
    if no_reads {
        args.push("--no-reads");
    }
    let result = gps(&args);
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(result.status.success(), "{stderr}");
    assert_no_warning_in(&out);
    let zero_pairs = "gps: aviso: ninguna longitud del inserto cabe";
    assert_eq!(
        stderr.lines().filter(|l| l.starts_with(zero_pairs)).count(),
        usize::from(!no_reads),
        "{stderr}"
    );
    stderr
        .lines()
        .filter(|l| !l.starts_with(zero_pairs))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// **Caso límite 104, el aviso por volumen** (F1-LEC-01, decidido por el
/// responsable el 14/11/2026): con 200 bases y 10 individuos, una cobertura
/// de 15 000 000 da justo 3·10^10 bases estimadas y no avisa; 15 000 001,
/// sí, una vez, con la estimación y el umbral, y se simula igual sin que el
/// aviso llegue a ningún fichero; con `--no-reads`, no. La función del
/// umbral se prueba en su borde exacto en `run::tests`.
#[test]
fn a_read_volume_over_the_threshold_warns_and_runs_anyway() {
    let at = run_read_volume("cli_volume_at", "15000000", false);
    assert!(at.is_empty(), "{at}");
    let over = run_read_volume("cli_volume_over", "15000001", false);
    assert_eq!(over.lines().count(), 1, "{over}");
    assert!(
        over.starts_with(
            "gps: aviso: las lecturas sumarán unas 30000002000 bases (cobertura × longitud de \
             la referencia × individuos), más que el umbral de 30000000000 (diez veces R1); \
             se simula igual"
        ),
        "{over}"
    );
    let no_reads = run_read_volume("cli_volume_no_reads", "15000001", true);
    assert!(no_reads.is_empty(), "{no_reads}");
}

/// **Caso límite 148, el aviso de cero parejas, de punta a punta** (PC-4 del
/// responsable, 21/12/2026; F1-LEC-01). Una secuencia de 260 pb con
/// `insert_mean = 450` e `insert_sd = 1`: no sale ninguna pareja, `gps run`
/// avisa una vez en `stderr` con la causa y las cifras, se simula igual y el
/// aviso no llega a ningún fichero. Con cobertura 0, con `--no-reads` o con
/// una secuencia de 500 pb (donde cabe), no avisa. En `gps batch`, el aviso
/// sale por el `stderr` del lote con el id del escenario, solo el de la
/// fila corta. Muere si desaparece el aviso o si salta con cobertura 0.
#[test]
fn the_zero_pairs_warning_goes_to_stderr_with_its_figures() {
    let dir = workdir("cli_zero_pairs");
    let template = "seed = \"{{seed}}\"\n[reference]\nsequences = [{ id = \"s1\", length = {{length}} }]\n\
                    [[populations]]\nid = \"P1\"\nsize = 2\n[reads]\ncoverage = {{coverage}}\n\
                    insert_mean = 450.0\ninsert_sd = 1.0\n";
    let warning = "ninguna longitud del inserto cabe en ninguna secuencia de la referencia: la \
                   más corta con peso mide 412 pb (insert_mean 450, insert_sd 1, truncado a \
                   [250, 450]) y la secuencia más larga, 260 pb; no saldrá ninguna pareja, \
                   salvo de las copias que los indels o los estructurales alarguen hasta esa \
                   longitud en una secuencia de 250 pb o más; se simula igual";
    let run = |name: &str, length: usize, coverage: &str, no_reads: bool| {
        let config = dir.join(format!("{name}.toml"));
        fs::write(
            &config,
            template
                .replace("{{seed}}", SEED)
                .replace("{{length}}", &length.to_string())
                .replace("{{coverage}}", coverage),
        )
        .unwrap();
        let out = dir.join(name);
        let mut args = vec![
            "run",
            config.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--threads",
            "2",
        ];
        if no_reads {
            args.push("--no-reads");
        }
        let result = gps(&args);
        let stderr = String::from_utf8(result.stderr).unwrap();
        assert!(result.status.success(), "{name}: {stderr}");
        (out, stderr)
    };
    let (out, stderr) = run("short", 260, "30", false);
    assert_eq!(stderr, format!("gps: aviso: {warning}\n"));
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert_eq!(scenario["counts"]["read_pairs"], 0, "{scenario}");
    assert_no_warning_in(&out);
    for (name, length, coverage, no_reads) in [
        ("zero_coverage", 260, "0", false),
        ("no_reads", 260, "30", true),
        ("fits", 500, "30", false),
    ] {
        let (_, stderr) = run(name, length, coverage, no_reads);
        assert!(stderr.is_empty(), "{name}: {stderr}");
    }

    let table = dir.join("table.tsv");
    let batch_template = dir.join("template.toml");
    fs::write(
        &batch_template,
        template.replace("seed = \"{{seed}}\"\n", ""),
    )
    .unwrap();
    fs::write(
        &table,
        "scenario_id\tlength\tcoverage\nshort\t260\t30\nlong\t500\t30\n",
    )
    .unwrap();
    let batch = dir.join("batch");
    let result = gps(&[
        "batch",
        batch_template.to_str().unwrap(),
        table.to_str().unwrap(),
        "--output",
        batch.to_str().unwrap(),
        "--seed",
        SEED,
        "--jobs",
        "2",
    ]);
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(result.status.success(), "{stderr}");
    let warnings: Vec<&str> = stderr.lines().filter(|l| l.contains("aviso")).collect();
    assert_eq!(
        warnings,
        [format!("gps: aviso en el escenario short: {warning}")],
        "{stderr}"
    );
}

/// **Caso límite 139, el aviso del inserto, de punta a punta** (F1-LEC-01;
/// peticiones 4 y 5 del estudio de evaluación, PE-4 (a) del 04/12/2026).
/// Seis escenarios sin errores, cada uno con la verdad independiente de los
/// insertos que dan los nombres de lectura (`|inicio_R1 − inicio_R2| + 150`):
///
/// - el de la petición 4 (`insert_mean = 570`, `insert_sd = 100`, 100 kb):
///   avisa, una vez, con la media esperada y la pedida;
/// - el de la petición 5 (40 secuencias de 500 pb y el inserto por omisión):
///   no avisa (la esperada, 347,35, queda a un 0,76 %), aunque la media de
///   los nombres sí se aleja de 350 (más de diez errores típicos): es el
///   acortamiento que describe la guía, por debajo del umbral;
/// - 40 secuencias de 450 pb con el inserto por omisión: la esperada baja a
///   346,0 (un 1,1 %) y avisa. Es el caso que exige que el aviso pese cada
///   secuencia con su propia longitud: con las longitudes sumadas en una
///   sola secuencia de 18 000 pb saldría 349,98 y no avisaría (hallazgo M-1
///   de la revisión de la entrega 12);
/// - 350 en 100 kb, lejos de los bordes: no avisa;
/// - 430 ± 20 en 100 kb, dentro de los límites pero recortada (un 1,3 %):
///   avisa; 420 ± 20 (un 0,6 %): no.
///
/// En los seis, la media esperada (la que escribe el aviso cuando lo hay, y
/// si no la de `reads::expected_insert_mean`) coincide con la de los nombres
/// a menos de cuatro errores típicos. Mueren: comparar la pedida con los
/// límites (no avisaría en 430), el umbral más alto que el 1,3 % o más bajo
/// que el 0,76 %, y una media esperada sin el peso de las posiciones (el
/// caso corto la daría en 350, a más de diez errores típicos de los
/// nombres) o calculada sobre la suma de las longitudes (no avisaría con
/// 450 pb).
#[test]
fn the_insert_warning_follows_the_expected_mean_of_the_read_names() {
    use genome_population_simulator::reads::{InsertModel, expected_insert_mean};
    let shorts = |length: usize| {
        let sequences: Vec<String> = (0..40)
            .map(|i| format!("{{ id = \"s{i}\", length = {length} }}"))
            .collect();
        format!("[{}]", sequences.join(", "))
    };
    let short = shorts(500);
    let shorter = shorts(450);
    let long = "[{ id = \"chr1\", length = 100000 }]".to_owned();
    let cases = [
        ("cli_insert_570", &long, 2, 10, 570.0, 100.0, true),
        ("cli_insert_short", &short, 10, 30, 350.0, 20.0, false),
        ("cli_insert_shorter", &shorter, 10, 30, 350.0, 20.0, true),
        ("cli_insert_350", &long, 10, 6, 350.0, 20.0, false),
        ("cli_insert_430", &long, 2, 10, 430.0, 20.0, true),
        ("cli_insert_420", &long, 2, 10, 420.0, 20.0, false),
    ];
    for (name, sequences, size, coverage, mean, sd, warns) in cases {
        let dir = workdir(name);
        let config = dir.join("config.toml");
        fs::write(
            &config,
            format!(
                "seed = \"{SEED}\"\nploidy = 2\n[reference]\nsequences = {sequences}\n\
                 [[populations]]\nid = \"P1\"\nsize = {size}\n[reads]\ncoverage = {coverage}\n\
                 errors = false\ninsert_mean = {mean:?}\ninsert_sd = {sd:?}\n"
            ),
        )
        .unwrap();
        let out = dir.join("out");
        let result = gps(&[
            "run",
            config.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--threads",
            "4",
        ]);
        let stderr = String::from_utf8(result.stderr).unwrap();
        assert!(result.status.success(), "{name}: {stderr}");
        let mut inserts = Vec::new();
        for entry in fs::read_dir(out.join("reads")).unwrap() {
            let path = entry.unwrap().path();
            if !path.to_str().unwrap().ends_with("_R1.fastq.gz") {
                continue;
            }
            for header in read_gz(&path).lines().step_by(4) {
                let fields: Vec<&str> = header[1..].split(':').collect();
                let first: f64 = fields[3].parse().unwrap();
                let second: f64 = fields[5].parse().unwrap();
                inserts.push((first - second).abs() + 150.0);
            }
        }
        let n = inserts.len() as f64;
        let realized = inserts.iter().sum::<f64>() / n;
        let variance = inserts.iter().map(|i| (i - realized).powi(2)).sum::<f64>() / (n - 1.0);
        let error = (variance / n).sqrt();
        let lengths: Vec<usize> = match name {
            "cli_insert_short" => vec![500; 40],
            "cli_insert_shorter" => vec![450; 40],
            _ => vec![100_000],
        };
        let insert = InsertModel {
            mean,
            sd,
            min: 250,
            max: 450,
        };
        let expected = expected_insert_mean(insert, &lengths).unwrap();
        if warns {
            assert_eq!(stderr.lines().count(), 1, "{name}: {stderr}");
            let prefix = "gps: aviso: la media esperada del inserto es ";
            let written: f64 = stderr
                .strip_prefix(prefix)
                .and_then(|rest| rest.split(' ').next())
                .unwrap_or_else(|| panic!("{name}: {stderr}"))
                .parse()
                .unwrap();
            assert!((written - expected).abs() <= 0.05, "{name}: {stderr}");
            assert!(
                stderr.contains(&format!(
                    "pb (calculada sobre las secuencias de la referencia, no sobre cada \
                     copia) y la pedida, {mean} (insert_mean)"
                )),
                "{name}: {stderr}"
            );
        } else {
            assert!(stderr.is_empty(), "{name}: {stderr}");
        }
        assert!(
            (realized - expected).abs() < 4.0 * error,
            "{name}: realized {realized} ± {error}, expected {expected}"
        );
        if name == "cli_insert_short" {
            assert!(
                (mean - realized) > 10.0 * error,
                "{name}: realized {realized} ± {error}"
            );
        }
    }
}

/// **Caso límite 103, la cota por plantilla** (hallazgo medio de la revisión
/// de la entrega 9). Una secuencia de identificador largo y pocas bases
/// (100 caracteres, 600 bases) junto a otra de identificador corto y muchas
/// (`c`, 99 999 bases), con PCR y 3353 parejas: el nombre más largo posible
/// sale de la primera, `I + 1 + 100 + 2·3 + 4 + 9 + 5 = I + 125`. Con
/// `I = 129` son 254 y se escribe; con 130, 255 y error. Sumar por separado
/// el identificador más largo (100) y las cifras de la secuencia más larga
/// (5) daba `I + 129` y rechazaba ya con `I = 126`, cuyo nombre más largo
/// escrito mide 251. Muere si la cota vuelve a la suma por separado. Una
/// tercera secuencia de identificador aún más largo (140) y 200 bases, más
/// corta que el inserto mínimo, no da ninguna pareja y no cuenta: muere si
/// la cota la incluye.
///
/// **Fixture saturado**, como los de arriba: con cobertura 10 (3353
/// parejas) cuatro parejas de la secuencia corta llevan número y familia de
/// cuatro cifras y las dos posiciones de tres, y el nombre más largo
/// escrito mide exactamente 254. Con cobertura 3 (1006 parejas) casi
/// ninguna pareja llevaba número de cuatro cifras y se quedaba en 252.
#[test]
fn the_read_name_bound_takes_each_sequence_with_its_own_length() {
    let run = |name: &str, individual: usize| {
        let dir = workdir(name);
        let config = dir.join("config.toml");
        fs::write(
            &config,
            format!(
                "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"{}\", length = 600 }}, \
                 {{ id = \"c\", length = 99999 }}, {{ id = \"{}\", length = 200 }}]\n\
                 [[populations]]\nid = \"P\"\nindividual_ids = [\"{}\"]\n\
                 [reads]\ncoverage = 10\n\
                 [reads.pcr]\nduplicate_fraction = 0.2\ncycles = 10\nefficiency = 0.9\n",
                "S".repeat(100),
                "L".repeat(140),
                "I".repeat(individual)
            ),
        )
        .unwrap();
        let out = dir.join("out");
        let output = gps(&[
            "run",
            config.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--threads",
            "1",
        ]);
        let longest = output.status.success().then(|| {
            read_gz(
                &out.join("reads")
                    .join(format!("{}_R1.fastq.gz", "I".repeat(individual))),
            )
            .lines()
            .step_by(4)
            .map(|header| header.len() - 1)
            .max()
            .unwrap()
        });
        (output, longest)
    };
    let (output, longest) = run("cli_name_per_template_129", 129);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(longest, Some(254));
    let (output, _) = run("cli_name_per_template_130", 130);
    assert_eq!(output.status.code(), Some(1));
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("puede medir hasta 255 caracteres"),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

/// **`gps batch` con `[founders]` en la plantilla** es, en la entrega 19,
/// un error claro antes de crear nada: los fundadores en un lote llegan con
/// la huella de reanudación que incluye el modelo y el entorno de Python
/// (V2-LOT-03). La plantilla lleva además un hueco del lote, para que el
/// rechazo no dependa de que la plantilla no tenga huecos.
#[test]
fn a_batch_template_with_founders_is_refused_before_creating_anything() {
    let dir = workdir("cli_batch_founders");
    fs::write(
        dir.join("modelo.yaml"),
        "time_units: generations\ndemes:\n  - name: P\n    epochs:\n      - start_size: 100\n",
    )
    .unwrap();
    let template = dir.join("template.toml");
    let table = dir.join("table.tsv");
    fs::write(
        &template,
        "[reference]\nsequences = [{ id = \"chr1\", length = 200 }]\n\
         [[populations]]\nid = \"P\"\nsize = {{size}}\n\
         [founders]\nmodel = \"modelo.yaml\"\nsnp_rate = 1e-8\nrecombination_rate = 1e-8\n",
    )
    .unwrap();
    fs::write(&table, "scenario_id\tsize\na\t2\n").unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "batch",
        template.to_str().unwrap(),
        table.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
        "--no-reads",
    ]);
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(!result.status.success(), "{stderr}");
    assert!(
        stderr.contains("[founders] aún no está disponible en gps batch en esta versión de gps"),
        "{stderr}"
    );
    assert!(!out.exists(), "{stderr}");
    // La misma plantilla sin `[founders]` es un lote válido: el rechazo es
    // por los fundadores.
    let plain = fs::read_to_string(&template).unwrap();
    let plain = &plain[..plain.find("[founders]").unwrap()];
    fs::write(&template, plain).unwrap();
    let result = gps(&[
        "batch",
        template.to_str().unwrap(),
        table.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
        "--no-reads",
    ]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

/// **`[output] trees = true` sin `[founders]`** es un error de
/// configuración de `gps run`, sin salida.
#[test]
fn trees_without_founders_fail_the_run_without_output() {
    let dir = workdir("cli_trees_without_founders");
    let config = dir.join("c.toml");
    fs::write(
        &config,
        "[reference]\nsequences = [{ id = \"chr1\", length = 200 }]\n\
         [[populations]]\nid = \"P\"\nsize = 1\n[output]\ntrees = true\n",
    )
    .unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
    ]);
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(!result.status.success(), "{stderr}");
    assert!(
        stderr.contains("[output] trees = true necesita la sección [founders]"),
        "{stderr}"
    );
    assert!(!out.exists(), "{stderr}");
}
