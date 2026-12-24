//! `gps run` con `[founders]` de punta a punta (entrega 19 de la versión 2):
//! el bloque `founders` de `scenario.json` (V2-SAL-01), lo suministrado que
//! manda (V2-MUT-05), los sitios sobre bases que no son A, C, G ni T
//! (V2-MUT-03), los fallos del ayudante (V2-AYU-05), la clave `python`
//! (V2-AYU-02) y que añadir una secuencia no cambia las demás (V2-LOT-02,
//! V2-VAL-03).
//!
//! Necesitan uv (0.9.30 o posterior) y, la primera vez, red: si falta,
//! **fallan**, no se saltan (sección 12 de la especificación de la versión 2).

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::founders::{CONSTANT_MODEL, FoundersCase, founders_config, locked_python, python};
use common::{gps, read_gz, vcf_records, workdir};
use genome_population_simulator::helper::msprime_seeds;
use genome_population_simulator::rng::RootSeed;
use serde_json::Value;

/// Un caso pequeño: diploide, 6 individuos, N = 1000, θ = 4·10⁻³ por base y
/// dos secuencias de 5 kb (unos 60 sitios por secuencia).
fn small_case() -> FoundersCase {
    FoundersCase {
        ploidy: 2,
        individuals: 6,
        population_size: 1000.0,
        snp_rate: 1e-6,
        recombination_rate: 1e-6,
        sequences: 2,
        length: 5000,
        seed: 190_301,
    }
}

/// Escribe en `dir` el modelo constante y la configuración `config`, ejecuta
/// `gps run --no-reads` hacia `dir/<name>` y devuelve la salida del proceso
/// y el directorio de salida.
fn run(dir: &Path, name: &str, config: &str) -> (std::process::Output, PathBuf) {
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, config).unwrap();
    let out = dir.join(name);
    let output = gps(&[
        "run",
        path.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--no-reads",
    ]);
    (output, out)
}

/// Como [`run`], y exige que termine bien.
fn run_ok(dir: &Path, name: &str, config: &str) -> PathBuf {
    let (output, out) = run(dir, name, config);
    assert!(
        output.status.success(),
        "gps run failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    out
}

fn scenario(out: &Path) -> Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

fn records(out: &Path) -> Vec<String> {
    vcf_records(&read_gz(&out.join("truth.vcf.gz")))
}

/// La posición (base 1) de un registro de la verdad.
fn position(record: &str) -> usize {
    record.split('\t').nth(1).unwrap().parse().unwrap()
}

/// **El bloque `founders` de `scenario.json`** (V2-SAL-01): el nombre y la
/// huella BLAKE3 del fichero demes tal como está (con sus huecos), el modelo
/// rellenado y los valores de los huecos; los tamaños efectivos; las tasas;
/// cómo se ejecutó el ayudante y las versiones del bloqueo; las semillas de
/// msprime de cada secuencia, que son las de [`msprime_seeds`] con la semilla
/// raíz; y los recuentos, cuyas sumas por secuencia son los totales y cuyos
/// sitios son los registros de la verdad. El directorio de trabajo del
/// ayudante no queda en la salida. Muere si la huella se toma del modelo
/// rellenado, si las semillas anotadas no son las que se usaron o si un
/// recuento por secuencia no se suma.
#[test]
fn the_founders_block_records_the_model_the_helper_the_seeds_and_the_counts() {
    let case = small_case();
    let dir = workdir("founders_run_block");
    let out = run_ok(&dir, "out", &founders_config(&case, ""));
    let document = scenario(&out);
    let founders = &document["founders"];
    let filled = CONSTANT_MODEL.replace("{{N}}", "1000");
    assert_eq!(founders["model"]["file"], "model.yaml");
    assert_eq!(
        founders["model"]["blake3"],
        blake3::hash(CONSTANT_MODEL.as_bytes()).to_hex().as_str()
    );
    assert_eq!(founders["model"]["filled"], filled.as_str());
    assert_eq!(
        founders["model"]["parameters"],
        serde_json::json!({"N": "1000"})
    );
    assert_eq!(founders["sizes"], "effective");
    assert_eq!(founders["snp_rate"], 1e-6);
    assert_eq!(founders["recombination_rate"], 1e-6);
    assert_eq!(founders["trees"], true);
    assert_eq!(founders["helper"]["runner"], "uv");
    // Las versiones de `helper/environment.py.lock`.
    assert_eq!(
        founders["helper"]["versions"],
        serde_json::json!({
            "python": "3.13.12",
            "msprime": "1.4.5",
            "tskit": "1.0.4",
            "demes": "0.2.3",
            "numpy": "2.5.5",
        })
    );
    let root = RootSeed::parse(&format!("{:064x}", case.seed)).unwrap();
    let sequences = founders["sequences"].as_array().unwrap();
    assert_eq!(sequences.len(), case.sequences);
    let mut sums: BTreeMap<&str, u64> = BTreeMap::new();
    for (sequence, id) in sequences.iter().zip(case.sequence_ids()) {
        assert_eq!(sequence["id"], id.as_str());
        let seeds = msprime_seeds(root, &id);
        assert_eq!(sequence["ancestry_seed"], seeds.ancestry, "{id}");
        assert_eq!(sequence["mutation_seed"], seeds.mutations, "{id}");
        for key in ["msprime_sites", "uncarried_alleles", "sites"] {
            *sums.entry(key).or_default() += sequence[key].as_u64().unwrap();
        }
        let discarded: u64 = sequence["discarded_sites"]
            .as_object()
            .unwrap()
            .values()
            .map(|v| v.as_u64().unwrap())
            .sum();
        // Con alelos infinitos, todo sitio de msprime lleva algún alelo:
        // cada uno se queda o se descarta por un motivo.
        assert_eq!(
            sequence["msprime_sites"].as_u64().unwrap(),
            sequence["sites"].as_u64().unwrap() + discarded,
            "{id}"
        );
        assert!(sequence["sites"].as_u64().unwrap() > 30, "{sequence}");
    }
    let counts = &founders["counts"];
    for (key, sum) in sums {
        assert_eq!(counts[key], sum, "{key}");
    }
    let truth = records(&out);
    assert_eq!(counts["sites"], truth.len());
    assert_eq!(counts["loci"], truth.len());
    assert_eq!(document["counts"]["sites"], truth.len());
    // Los recuentos de lo generado sin ligamiento no existen.
    assert!(document["counts"]["generated"].is_null());
    assert!(!out.join(".founders").exists());
    let mut names: Vec<String> = fs::read_dir(&out)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort_unstable();
    assert_eq!(
        names,
        [
            "reference.fa",
            "scenario.json",
            "trees",
            "truth.vcf.gz",
            "truth.vcf.gz.tbi"
        ]
    );
}

/// **Lo suministrado manda** (V2-MUT-05): con cambios por copia de la forma
/// 3 sobre dos sitios de los fundadores (un SNP en uno y una inserción
/// anclada en otro) y un SNP donde no hay ninguno, los dos sitios se
/// descartan enteros, en todas las copias, y se cuentan; lo suministrado se
/// escribe tal cual; y **todos los demás registros salen idénticos** a los
/// de la misma semilla sin lo suministrado (las bases se sortean antes de
/// mirar lo suministrado). Muere si los sitios no se descartan (la matriz
/// rechazaría el choque), si se descarta de más o de menos, o si las bases
/// se sortean después de descartar.
#[test]
fn the_supplied_changes_win_and_leave_the_other_founder_sites_as_they_were() {
    let case = small_case();
    let dir = workdir("founders_run_supplied");
    let alone = records(&run_ok(&dir, "alone", &founders_config(&case, "")));
    let reference = fs::read_to_string(dir.join("alone/reference.fa")).unwrap();
    let chr1: Vec<u8> = reference
        .lines()
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes())
        .collect();
    let in_chr1: Vec<&String> = alone.iter().filter(|r| r.starts_with("chr1\t")).collect();
    assert!(in_chr1.len() > 20, "{}", in_chr1.len());
    // Dos sitios del principio de chr1, el primero no pegado a otro.
    let snp_at = position(in_chr1[2]);
    let insertion_at = position(in_chr1[in_chr1.len() / 2]);
    let other = |base: u8| if base == b'A' { "C" } else { "A" };
    // Una base sin sitio de los fundadores ni al lado.
    let free = (100..chr1.len())
        .find(|pos| {
            alone
                .iter()
                .filter(|r| r.starts_with("chr1\t"))
                .all(|r| position(r).abs_diff(*pos) > 1)
        })
        .unwrap();
    let base = |pos: usize| char::from(chr1[pos - 1]);
    let changes = format!(
        "individual\tcopy\tcontig\tposition\tref\talt\n\
         P_1\t1\tchr1\t{snp_at}\t{}\t{}\n\
         P_2\t2\tchr1\t{insertion_at}\t{}\t{}{}\n\
         P_3\t1\tchr1\t{free}\t{}\t{}\n",
        base(snp_at),
        other(chr1[snp_at - 1]),
        base(insertion_at),
        base(insertion_at),
        other(chr1[insertion_at - 1]),
        base(free),
        other(chr1[free - 1]),
    );
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    let out = run_ok(
        &dir,
        "supplied",
        &founders_config(&case, "[snvs]\nchanges = \"changes.tsv\"\n"),
    );
    let with = records(&out);
    let touched = [snp_at, insertion_at];
    let kept: Vec<&String> = alone
        .iter()
        .filter(|r| !(r.starts_with("chr1\t") && touched.contains(&position(r))))
        .collect();
    let founders_in_with: Vec<&String> = with
        .iter()
        .filter(|r| {
            !(r.starts_with("chr1\t") && [snp_at, insertion_at, free].contains(&position(r)))
        })
        .collect();
    assert_eq!(founders_in_with, kept, "the other founder sites changed");
    let supplied: Vec<&String> = with
        .iter()
        .filter(|r| r.starts_with("chr1\t") && [snp_at, insertion_at, free].contains(&position(r)))
        .collect();
    assert_eq!(supplied.len(), 3, "{supplied:?}");
    // Cada registro suministrado lleva solo su copia: ningún alelo de los
    // fundadores queda en ese sitio.
    for record in &supplied {
        let alternates = record
            .split('\t')
            .skip(9)
            .filter(|g| g.contains('1'))
            .count();
        assert_eq!(alternates, 1, "{record}");
        assert_eq!(
            record.split('\t').nth(4).unwrap().split(',').count(),
            1,
            "{record}"
        );
    }
    let document = scenario(&out);
    let counts = &document["founders"]["counts"];
    assert_eq!(counts["discarded_sites"]["supplied"], 2, "{counts}");
    assert_eq!(counts["sites"], kept.len(), "{counts}");
    assert_eq!(document["counts"]["supplied"]["changes"], 3);
}

/// **Sitios sobre una base que no es A, C, G ni T** (V2-MUT-03): con una
/// referencia suministrada con un tramo de N, los sitios de msprime que caen
/// en él se descartan y se cuentan; son exactamente los del `.trees` en ese
/// tramo, y ningún registro de la verdad cae en él. La diversidad es alta
/// para que caigan varios.
#[test]
fn founder_sites_on_a_reference_n_are_discarded_and_counted() {
    let dir = workdir("founders_run_n");
    let mut bases: Vec<u8> = common::lcg_bases(4000, 19);
    let n_run = 1500..1900; // base 0
    for base in &mut bases[n_run.clone()] {
        *base = b'N';
    }
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8(bases).unwrap()),
    )
    .unwrap();
    let case = FoundersCase {
        snp_rate: 1e-5,
        sequences: 1,
        length: 4000,
        ..small_case()
    };
    let config = founders_config(&case, "").replace(
        "sequences = [{ id = \"chr1\", length = 4000 }]",
        "fasta = \"ref.fa\"",
    );
    assert!(config.contains("fasta = \"ref.fa\""), "{config}");
    let out = run_ok(&dir, "out", &config);
    let partitions = python("partitions.py", &[out.join("trees").display().to_string()]);
    let in_run = partitions
        .lines()
        .filter(|line| !line.starts_with('#'))
        .filter(|line| {
            let position: usize = line.split('\t').nth(1).unwrap().parse().unwrap();
            n_run.contains(&position)
        })
        .count();
    assert!(in_run >= 5, "{in_run}");
    let counts = &scenario(&out)["founders"]["counts"];
    assert_eq!(
        counts["discarded_sites"]["reference_not_acgt"], in_run,
        "{counts}"
    );
    for record in records(&out) {
        let pos = position(&record) - 1;
        assert!(!n_run.contains(&pos), "{record}");
    }
}

/// **Un fallo del ayudante** (V2-AYU-05): un deme muestreado que no está en
/// el modelo hace que `gps run` falle sin dejar salida ni temporales, con el
/// mensaje del ayudante.
#[test]
fn a_failing_helper_fails_the_run_without_output() {
    let case = small_case();
    let dir = workdir("founders_run_failure");
    let config = founders_config(&case, "").replace("id = \"P\"", "id = \"Q\"");
    let (output, out) = run(&dir, "out", &config);
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(!output.status.success(), "{stderr}");
    assert!(
        stderr.contains("el ayudante de Python (msprime)"),
        "{stderr}"
    );
    assert!(stderr.contains("Q"), "{stderr}");
    assert!(!out.exists());
    let left: Vec<String> = fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.ends_with(".gps-partial"))
        .collect();
    assert!(left.is_empty(), "{left:?}");
}

/// **La clave `python`** (V2-AYU-02): con el intérprete del entorno fijado,
/// la verdad es la misma byte a byte que con uv, y `scenario.json` solo
/// cambia en cómo se ejecutó el ayudante. El intérprete se da a través de un
/// envoltorio que deja constancia de que se usó: muere si gps sigue con uv
/// aunque la configuración dé la clave.
#[test]
fn the_python_key_gives_the_same_founders_as_uv() {
    use std::os::unix::fs::PermissionsExt;
    let case = small_case();
    let dir = workdir("founders_run_python");
    let uv = run_ok(&dir, "uv", &founders_config(&case, ""));
    let used = dir.join("used.log");
    let wrapper = dir.join("python-wrapper.sh");
    fs::write(
        &wrapper,
        format!(
            "#!/bin/sh\necho \"$@\" >> '{}'\nexec '{}' \"$@\"\n",
            used.display(),
            locked_python().display()
        ),
    )
    .unwrap();
    fs::set_permissions(&wrapper, fs::Permissions::from_mode(0o755)).unwrap();
    // Relativa al TOML, como todas las rutas de la configuración.
    let config = founders_config(&case, "").replace(
        "[founders.parameters]",
        "python = \"./python-wrapper.sh\"\n[founders.parameters]",
    );
    let key = run_ok(&dir, "key", &config);
    let log = fs::read_to_string(&used).expect("the python key was not used");
    assert!(log.contains("founders_helper.py request.json"), "{log}");
    assert_eq!(
        fs::read(uv.join("truth.vcf.gz")).unwrap(),
        fs::read(key.join("truth.vcf.gz")).unwrap()
    );
    let mut with_key = scenario(&key);
    assert_eq!(with_key["founders"]["helper"]["runner"], "python");
    with_key["founders"]["helper"]["runner"] = "uv".into();
    assert_eq!(with_key, scenario(&uv));
}

/// **Añadir una secuencia no cambia las demás** (V2-LOT-02, V2-VAL-03): las
/// semillas de msprime y el sorteo de las bases llevan **la identidad** de
/// la secuencia como componente, no su orden. Con una referencia
/// suministrada (sus bases no dependen de las demás secuencias) y una
/// secuencia nueva **delante**, los registros de las otras dos son los
/// mismos. Muere si el sorteo de las bases o las semillas dependen del
/// índice de la secuencia o de un flujo común a todas.
#[test]
fn adding_a_sequence_does_not_change_the_others() {
    let case = small_case();
    let dir = workdir("founders_run_add_sequence");
    let sequence = |id: &str, state: u64| {
        format!(
            ">{id}\n{}\n",
            String::from_utf8(common::lcg_bases(case.length, state)).unwrap()
        )
    };
    let two = format!("{}{}", sequence("chr1", 1), sequence("chr2", 2));
    let three = format!("{}{two}", sequence("chr0", 3));
    fs::write(dir.join("two.fa"), two).unwrap();
    fs::write(dir.join("three.fa"), three).unwrap();
    let config = |fasta: &str| {
        founders_config(&case, "").replace(
            &format!(
                "sequences = [{{ id = \"chr1\", length = {length} }}, {{ id = \"chr2\", length = \
                 {length} }}]",
                length = case.length
            ),
            &format!("fasta = \"{fasta}\""),
        )
    };
    assert!(config("two.fa").contains("fasta = \"two.fa\""));
    let two = records(&run_ok(&dir, "two", &config("two.fa")));
    let three = records(&run_ok(&dir, "three", &config("three.fa")));
    let others: Vec<&String> = three.iter().filter(|r| !r.starts_with("chr0\t")).collect();
    assert_eq!(others, two.iter().collect::<Vec<_>>());
    assert!(three.iter().any(|r| r.starts_with("chr0\t")));
}

/// La fracción de transiciones (A↔G, C↔T) entre los alelos de un nucleótido
/// de la verdad, y las posiciones de sus registros.
fn transitions_and_positions(out: &Path) -> (f64, Vec<(String, usize)>) {
    let mut transitions = 0_usize;
    let mut alleles = 0_usize;
    let mut positions = Vec::new();
    for record in records(out) {
        let fields: Vec<&str> = record.split('\t').collect();
        positions.push((fields[0].to_owned(), position(&record)));
        let reference = fields[3];
        for alternate in fields[4].split(',') {
            if reference.len() == 1 && alternate.len() == 1 {
                alleles += 1;
                if matches!(
                    (reference, alternate),
                    ("A", "G") | ("G", "A") | ("C", "T") | ("T", "C")
                ) {
                    transitions += 1;
                }
            }
        }
    }
    assert!(alleles > 1000, "{alleles}");
    (transitions as f64 / alleles as f64, positions)
}

/// **El perfil de sustituciones de `[snvs]` llega a las bases de los
/// fundadores** (V2-MUT-02, V2-SUM-01; menor 1 de la revisión de la entrega
/// 19). El mismo escenario con el perfil uniforme y con el humano da los
/// mismos sitios, y con el humano suben las transiciones: con el uniforme
/// son un tercio de los alelos; con el humano, cerca de dos tercios (más de
/// 1000 alelos por escenario, error típico de la fracción ≈ 0,015).
#[test]
fn the_configured_substitution_profile_reaches_the_founder_bases() {
    let case = FoundersCase {
        individuals: 20,
        length: 50_000,
        ..small_case()
    };
    let dir = workdir("founders_run_profile");
    let uniform = run_ok(
        &dir,
        "uniform",
        &founders_config(&case, "[snvs]\nsubstitution_profile = \"uniform\"\n"),
    );
    let human = run_ok(
        &dir,
        "human",
        &founders_config(
            &case,
            "[snvs]\nsubstitution_profile = \"human_harris2017_approx\"\n",
        ),
    );
    let (uniform_ts, uniform_positions) = transitions_and_positions(&uniform);
    let (human_ts, human_positions) = transitions_and_positions(&human);
    assert_eq!(uniform_positions, human_positions);
    assert!((uniform_ts - 1.0 / 3.0).abs() < 0.06, "{uniform_ts}");
    assert!(human_ts > uniform_ts + 0.15, "{uniform_ts} {human_ts}");
}

/// **El `PYTHONPATH` del usuario no estorba al preparar el entorno**
/// (V2-AYU-03; menor 2 de la revisión de la entrega 19). Un
/// `sitecustomize.py` que escribe en la salida al arrancar Python se colaba
/// en la ruta del intérprete que devuelve uv. Con el entorno limpio, los
/// fundadores salen iguales que sin él.
#[test]
fn a_user_pythonpath_does_not_reach_the_environment_lookup() {
    let case = small_case();
    let dir = workdir("founders_run_pythonpath");
    let plain = records(&run_ok(&dir, "plain", &founders_config(&case, "")));
    let site = dir.join("site");
    fs::create_dir_all(&site).unwrap();
    fs::write(
        site.join("sitecustomize.py"),
        "print('hola desde sitecustomize')\n",
    )
    .unwrap();
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let config = dir.join("polluted.toml");
    fs::write(&config, founders_config(&case, "")).unwrap();
    let out = dir.join("polluted");
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_gps"))
        .args([
            "run",
            config.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--no-reads",
        ])
        .env("PYTHONPATH", &site)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(records(&out), plain);
}
