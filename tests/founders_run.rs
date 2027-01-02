//! `gps run` con `[founders]` de punta a punta (entrega 19 de la versión 2):
//! el bloque `founders` de `scenario.json` (V2-SAL-01), lo suministrado que
//! manda (V2-MUT-05), los sitios sobre bases que no son A, C, G ni T
//! (V2-MUT-03), los fallos del ayudante (V2-AYU-05), la clave `python`
//! (V2-AYU-02), que añadir una secuencia no cambia las demás (V2-LOT-02,
//! V2-VAL-03) y, con varias poblaciones (entrega 20, V2-FUN-03), los demes
//! que no se pueden muestrear. Del mapa de recombinación (entrega 20,
//! V2-REC-02, V2-REC-03, V2-VAL-04): una fila en la posición 0 es la tasa
//! uniforme, hay variantes y recombinación antes de la primera fila y
//! después de la última, el aviso y la anotación de las bases rellenadas, y
//! la comprobación contra un FASTA al cargarlo. De la autofecundación
//! (V3-AUT-04, V2-SAL-01, V3-AUT-07): el bloque `selfing` de
//! `scenario.json`, que `selfing = 0` da los mismos fundadores que sin la
//! clave, y que añadir una secuencia no cambia la T de nadie ni los tramos
//! de las demás.
//!
//! Necesitan uv (0.9.30 o posterior) y, la primera vez, red: si falta,
//! **fallan**, no se saltan (sección 12 de la especificación de la versión 2).

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::founders::{
    CONSTANT_MODEL, FoundersCase, SelfedIndividual, breakpoints, founders_config, generate_with,
    locked_python, populations_config, python, read_truth, selfed_copies_of, selfed_individuals,
    with_conversion, with_map, with_selfing, with_selfing_recombination,
};
use common::{gps, read_gz, vcf_records, workdir};
use genome_population_simulator::config::{Recombination, Scenario};
use genome_population_simulator::founders::selfing_generations;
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
    run_with_model(dir, name, CONSTANT_MODEL, config)
}

/// Como [`run`], con el modelo demes `model`.
fn run_with_model(
    dir: &Path,
    name: &str,
    model: &str,
    config: &str,
) -> (std::process::Output, PathBuf) {
    fs::write(dir.join("model.yaml"), model).unwrap();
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

/// Los ficheros de una salida, por ruta relativa, con sus bytes, sin los
/// `.trees` (no son idénticos byte a byte, V2-LOT-01).
fn output_files(out: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
    let mut files = BTreeMap::new();
    let mut pending = vec![out.to_path_buf()];
    while let Some(dir) = pending.pop() {
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                pending.push(path);
            } else if path.extension().is_none_or(|e| e != "trees") {
                let relative = path.strip_prefix(out).unwrap().to_path_buf();
                files.insert(relative, fs::read(&path).unwrap());
            }
        }
    }
    files
}

/// **`selfing = 0` es no autofecundar** (V2-FUN-01, entrega 21): con la
/// misma semilla, todas las salidas salvo `scenario.json` (y los `.trees`,
/// que no son idénticos byte a byte) son las mismas que sin la clave: F = 0,
/// factor 1 y T = 0 para todos. `scenario.json` solo cambia en el bloque
/// `selfing`: `null` sin la clave y, con ella, s = 0, F = 0, factor 1 y cada
/// individuo con T = 0 y ningún tramo homocigoto.
#[test]
fn selfing_zero_gives_the_same_founders_as_no_selfing() {
    let case = small_case();
    let dir = workdir("founders_run_selfing_zero");
    let config = founders_config(&case, "haplotypes = true\n");
    let without = run_ok(&dir, "without", &config);
    let zero = run_ok(&dir, "zero", &with_selfing(&config, 0.0));
    assert!(with_selfing(&config, 0.0).contains("\nselfing = 0.0\n"));
    let (mut a, mut b) = (output_files(&without), output_files(&zero));
    assert!(a.contains_key(Path::new("truth.vcf.gz")));
    assert!(
        a.keys().any(|path| path.starts_with("haplotypes")),
        "{:?}",
        a.keys()
    );
    a.remove(Path::new("scenario.json"));
    b.remove(Path::new("scenario.json"));
    assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>());
    for (path, bytes) in &a {
        assert!(
            bytes == &b[path],
            "{} differs with selfing = 0",
            path.display()
        );
    }
    let (mut without, zero) = (scenario(&without), scenario(&zero));
    assert!(
        without["founders"]["selfing"].is_null(),
        "{}",
        without["founders"]
    );
    let selfing = &zero["founders"]["selfing"];
    assert_eq!(selfing["rate"], 0.0);
    assert_eq!(selfing["inbreeding"], 0.0);
    assert_eq!(selfing["recombination_factor"], 1.0);
    let individuals = selfed_individuals(&zero, &case.lengths());
    assert_eq!(individuals.len(), case.individuals);
    for individual in individuals {
        assert_eq!(individual.generations, 0, "{individual:?}");
        assert!(individual.runs.is_empty(), "{individual:?}");
    }
    // Lo demás de `scenario.json`, igual salvo la configuración leída.
    let mut zero = zero;
    without["founders"]["selfing"] = Value::Null;
    zero["founders"]["selfing"] = Value::Null;
    zero["founders"]["counts"]
        .as_object_mut()
        .unwrap()
        .remove("selfing_lost");
    for entry in zero["founders"]["sequences"].as_array_mut().unwrap() {
        entry.as_object_mut().unwrap().remove("selfing_lost");
    }
    assert_eq!(without["founders"], zero["founders"]);
}

/// **El bloque `selfing` de `scenario.json`** (V2-SAL-01, entrega 21): s,
/// F = s / (2 − s), el factor 1 − F, y por individuo, en su orden, su T y
/// sus tramos homocigotos (V3-AUT-04), con la forma que comprueba
/// [`selfed_individuals`]. Las tasas anotadas son las configuradas, sin el
/// factor. Lo que la autofecundación deja sin copias se cuenta por secuencia
/// y en total.
#[test]
fn the_selfing_block_records_the_rate_f_the_factor_and_each_individual() {
    let case = FoundersCase {
        individuals: 12,
        recombination_rate: 1e-4,
        ..small_case()
    };
    let dir = workdir("founders_run_selfing_block");
    let out = run_ok(&dir, "out", &with_selfing(&founders_config(&case, ""), 0.5));
    let document = scenario(&out);
    let founders = &document["founders"];
    assert_eq!(founders["recombination_rate"], case.recombination_rate);
    let selfing = &founders["selfing"];
    assert_eq!(selfing["rate"], 0.5);
    // F = 1/3, factor 2/3, escritos aparte.
    assert!((selfing["inbreeding"].as_f64().unwrap() - 1.0 / 3.0).abs() < 1e-15);
    assert!((selfing["recombination_factor"].as_f64().unwrap() - 2.0 / 3.0).abs() < 1e-15);
    let header = read_gz(&out.join("truth.vcf.gz"))
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .unwrap()
        .to_owned();
    let columns: Vec<&str> = header.split('\t').skip(9).collect();
    let individuals = selfed_individuals(&document, &case.lengths());
    let ids: Vec<&str> = individuals.iter().map(|i| i.id.as_str()).collect();
    assert_eq!(ids, columns);
    // Lo anotado es lo sorteado, con los ámbitos de V2-LOT-02 y V3-AUT-07: T
    // sale del **id** de cada individuo (no de su posición), y los tramos,
    // del id, la T y la secuencia, con la recombinación **configurada**, sin
    // el factor (V3-AUT-02). Las funciones son las de gps y tienen sus propias
    // pruebas; aquí se comprueba con qué se las llama (los tramos, en
    // `selfed_copies_of`). Muere si T sale de la posición del individuo, de
    // la secuencia o de otra semilla, o si la meiosis usa otra componente u
    // otra tasa.
    let seed = RootSeed::parse(&format!("{:064x}", case.seed)).unwrap();
    for individual in &individuals {
        assert_eq!(
            individual.generations,
            selfing_generations(seed, 0.5, &individual.id),
            "{individual:?}"
        );
    }
    assert_eq!(selfed_copies_of(&case, &document).len(), case.individuals);
    // No es un caso degenerado: hay secuencias a medias.
    let partial: usize = individuals
        .iter()
        .map(|i| i.partial_sequences(&case.lengths()))
        .sum();
    assert!(partial > 2, "{selfing}");
    let lost = &founders["counts"]["selfing_lost"];
    for key in ["alleles", "sites"] {
        let per_sequence: u64 = founders["sequences"]
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s["selfing_lost"][key].as_u64().unwrap())
            .sum();
        assert_eq!(lost[key], per_sequence, "{key}: {founders}");
    }
}

/// **La autofecundación no toca lo suministrado** (V3-AUT-03, V2-MUT-05): un
/// cambio suministrado (`changes`) en la **copia 2** de un individuo, en una
/// base de un tramo homocigoto suyo sin sitios de los fundadores al lado,
/// queda como 0|1: la autofecundación se aplica a los alelos de msprime antes
/// de juntarlos con lo suministrado. Los demás registros de la verdad son los
/// mismos que sin el cambio (con la misma semilla, T y los tramos no
/// cambian). Protege de un cambio de diseño que la aplicara después de juntar
/// lo suministrado.
#[test]
fn selfing_does_not_touch_the_supplied_changes() {
    let case = FoundersCase {
        individuals: 12,
        ..small_case()
    };
    let dir = workdir("founders_run_selfing_supplied");
    let config = with_selfing(&founders_config(&case, ""), 0.9);
    let alone_out = run_ok(&dir, "alone", &config);
    let alone = records(&alone_out);
    let individuals = selfed_individuals(&scenario(&alone_out), &case.lengths());
    let (column, id, start, end) = individuals
        .iter()
        .enumerate()
        .find_map(|(column, i)| {
            i.runs
                .iter()
                .find(|(name, start, end)| name == "chr1" && end - start > 500)
                .map(|(_, start, end)| (column, i.id.as_str(), *start, *end))
        })
        .expect("someone has a homozygous run in chr1");
    let reference = fs::read_to_string(alone_out.join("reference.fa")).unwrap();
    let chr1: Vec<u8> = reference
        .lines()
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes())
        .collect();
    let free = (start + 100..end)
        .find(|pos| {
            alone
                .iter()
                .filter(|r| r.starts_with("chr1\t"))
                .all(|r| position(r).abs_diff(*pos) > 1)
        })
        .unwrap();
    let base = chr1[free - 1];
    let other = if base == b'A' { 'C' } else { 'A' };
    fs::write(
        dir.join("changes.tsv"),
        format!(
            "individual\tcopy\tcontig\tposition\tref\talt\n{id}\t2\tchr1\t{free}\t{}\t{other}\n",
            char::from(base)
        ),
    )
    .unwrap();
    let with = records(&run_ok(
        &dir,
        "supplied",
        &format!("{config}[snvs]\nchanges = \"changes.tsv\"\n"),
    ));
    let record = with
        .iter()
        .find(|r| r.starts_with("chr1\t") && position(r) == free)
        .expect("the supplied change is written");
    let genotypes: Vec<&str> = record.split('\t').skip(9).collect();
    for (i, genotype) in genotypes.iter().enumerate() {
        let expected = if i == column { "0|1" } else { "0|0" };
        assert_eq!(*genotype, expected, "column {i}: {record}");
    }
    let others: Vec<&String> = with.iter().filter(|r| *r != record).collect();
    assert_eq!(others, alone.iter().collect::<Vec<_>>());
}

/// **Añadir una secuencia no cambia la autofecundación de las demás**
/// (V3-AUT-07, V3-VAL-23): T lleva la identidad del individuo, y cada meiosis,
/// además, la de la secuencia, no su orden ni el número de secuencias. Con
/// una referencia suministrada y una secuencia nueva **delante**, cada
/// individuo tiene la misma T y los mismos tramos en las otras dos, y sus
/// registros son los mismos. Las secuencias miden lo mismo, y los tramos de
/// un individuo en una no son los de la otra. Muere si los tramos salen de un
/// flujo común a todas las secuencias, sin la secuencia como componente (las
/// dos tendrían los mismos) o si T depende de ellas.
#[test]
fn adding_a_sequence_does_not_change_the_selfing_of_the_others() {
    let case = FoundersCase {
        individuals: 30,
        recombination_rate: 1e-4,
        ..small_case()
    };
    let dir = workdir("founders_run_selfing_add_sequence");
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
        with_selfing(&founders_config(&case, ""), 0.5).replace(
            &format!(
                "sequences = [{{ id = \"chr1\", length = {length} }}, {{ id = \"chr2\", length = \
                 {length} }}]",
                length = case.length
            ),
            &format!("fasta = \"{fasta}\""),
        )
    };
    assert!(config("two.fa").contains("fasta = \"two.fa\""));
    let two_out = run_ok(&dir, "two", &config("two.fa"));
    let three_out = run_ok(&dir, "three", &config("three.fa"));
    let two = records(&two_out);
    let three = records(&three_out);
    let others: Vec<&String> = three.iter().filter(|r| !r.starts_with("chr0\t")).collect();
    assert_eq!(others, two.iter().collect::<Vec<_>>());
    let lengths = |ids: &[&str]| -> Vec<(String, usize)> {
        ids.iter()
            .map(|id| ((*id).to_owned(), case.length))
            .collect()
    };
    let two = selfed_individuals(&scenario(&two_out), &lengths(&["chr1", "chr2"]));
    let mut three = selfed_individuals(&scenario(&three_out), &lengths(&["chr0", "chr1", "chr2"]));
    let mut with_chr0 = 0;
    for individual in &mut three {
        let before = individual.runs.len();
        individual.runs.retain(|(name, ..)| name != "chr0");
        with_chr0 += before - individual.runs.len();
    }
    assert_eq!(two, three);
    assert!(with_chr0 > 0, "nobody has a run in chr0");
    // Los tramos a medias de un individuo no se repiten en la otra secuencia.
    let runs_in = |individual: &SelfedIndividual, id: &str| -> Vec<(usize, usize)> {
        individual
            .runs
            .iter()
            .filter(|(name, ..)| name == id)
            .map(|(_, start, end)| (*start, *end))
            .collect()
    };
    let partial: Vec<&SelfedIndividual> = two
        .iter()
        .filter(|i| i.partial_sequences(&lengths(&["chr1"])) > 0)
        .collect();
    assert!(partial.len() > 3, "{two:?}");
    for individual in partial {
        assert_ne!(
            runs_in(individual, "chr1"),
            runs_in(individual, "chr2"),
            "{individual:?}"
        );
    }
}

/// **Añadir un individuo o una población no cambia los tramos de los demás**
/// (V3-AUT-07, V3-VAL-23): T y cada meiosis llevan el identificador del
/// individuo, no su columna ni su población. Con tres individuos más en `P` y
/// una población `Q` **delante**, los de siempre tienen la misma T y los
/// mismos tramos (mientras no cambie el ancho de los nombres: de 9 a 10
/// individuos, `P_1` pasa a `P_01` y cambia todo); y dos individuos con la misma T no tienen los mismos.
/// Muere si el flujo lleva la columna en vez del identificador o si no lleva
/// el individuo (los de la misma T tendrían los mismos tramos).
#[test]
fn adding_an_individual_or_a_population_does_not_change_the_runs_of_the_others() {
    let dir = workdir("founders_run_selfing_add_individual");
    let model = "time_units: generations\ndemes:\n  - name: A\n    epochs:\n      - {end_time: \
                 100, start_size: 100}\n  - {name: P, ancestors: [A], epochs: [{start_size: \
                 100}]}\n  - {name: Q, ancestors: [A], epochs: [{start_size: 100}]}\n";
    let run = |name: &str, populations: &[(&str, usize)]| {
        let case = FoundersCase {
            individuals: populations.iter().map(|(_, n)| n).sum(),
            recombination_rate: 1e-4,
            ..small_case()
        };
        let generated = generate_with(
            model,
            &with_selfing(&populations_config(&case, populations, "", ""), 0.7),
            &dir.join(name),
        );
        let document =
            serde_json::from_str(&fs::read_to_string(&generated.scenario).unwrap()).unwrap();
        selfed_individuals(&document, &case.lengths())
    };
    let base = run("base", &[("P", 20)]);
    let more = run("more", &[("Q", 15), ("P", 23)]);
    assert_eq!(more.len(), 38);
    for individual in &base {
        let same = more.iter().find(|other| other.id == individual.id).unwrap();
        assert_eq!(individual, same);
    }
    let lengths = small_case().lengths();
    let partial: Vec<&SelfedIndividual> = more
        .iter()
        .filter(|i| i.partial_sequences(&lengths) > 0)
        .collect();
    let mut pairs = 0;
    for (i, a) in partial.iter().enumerate() {
        for b in &partial[i + 1..] {
            if a.generations == b.generations {
                pairs += 1;
                assert_ne!(a.runs, b.runs, "{} {}", a.id, b.id);
            }
        }
    }
    assert!(pairs > 5, "{pairs}");
}

/// La base de cada copia en cada sitio de la verdad `truth`, por secuencia y
/// posición.
fn copy_bases(truth: &Path) -> BTreeMap<(String, usize), Vec<String>> {
    read_gz(truth)
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let alleles: Vec<&str> = std::iter::once(fields[3])
                .chain(fields[4].split(','))
                .collect();
            let copies = fields[9..]
                .iter()
                .flat_map(|genotype| genotype.split('|'))
                .map(|allele| alleles[allele.parse::<usize>().unwrap()].to_owned())
                .collect();
            ((fields[0].to_owned(), fields[1].parse().unwrap()), copies)
        })
        .collect()
}

/// **Lo que no cambia con la autofecundación** (V3-AUT-05, V3-VAL-23). Sin
/// recombinación, msprime recibe lo mismo con `selfing = 0.7` que con
/// `selfing = 0` (el factor 1 − F multiplica un cero), así que las
/// genealogías son las mismas; gps las autofecunda y deben quedar:
///
/// - los mismos sitios con las mismas bases, salvo lo que se queda sin
///   portadoras, que es lo que cuenta `selfing_lost`;
/// - los mismos genotipos, copia a copia, en los individuos con T = 0;
/// - otros en alguno de los demás.
///
/// Muere si las bases se sortean después de la autofecundación, mirando qué
/// alelos quedan, o si esta toca a un individuo con T = 0.
#[test]
fn selfing_keeps_the_sites_their_bases_and_the_individuals_with_no_generations() {
    let case = FoundersCase {
        individuals: 20,
        recombination_rate: 0.0,
        sequences: 6,
        ..small_case()
    };
    let dir = workdir("founders_run_selfing_invariants");
    let run = |name: &str, rate: f64| {
        generate_with(
            CONSTANT_MODEL,
            &with_selfing(&founders_config(&case, ""), rate),
            &dir.join(name),
        )
    };
    let (zero, selfed) = (run("zero", 0.0), run("selfed", 0.7));
    let side = |trees: &Path| python("partitions.py", &[trees.display().to_string()]);
    assert_eq!(side(&zero.trees), side(&selfed.trees));
    let (before, after) = (copy_bases(&zero.truth), copy_bases(&selfed.truth));
    let document: Value =
        serde_json::from_str(&fs::read_to_string(&selfed.scenario).unwrap()).unwrap();
    let individuals = selfed_individuals(&document, &case.lengths());
    assert!(individuals.iter().any(|i| i.generations == 0));
    assert!(after.keys().all(|key| before.contains_key(key)));
    assert_eq!(
        document["founders"]["counts"]["selfing_lost"]["sites"],
        before.len() - after.len()
    );
    let mut changed = 0;
    for (key, copies) in &after {
        let original = &before[key];
        for (i, individual) in individuals.iter().enumerate() {
            let (own, nodes) = (&copies[2 * i..2 * i + 2], &original[2 * i..2 * i + 2]);
            if individual.generations == 0 {
                assert_eq!(own, nodes, "{key:?} {}", individual.id);
            }
            // Sin recombinación, cada copia es un nodo entero: su base es una
            // de las del individuo en el sitio.
            assert!(own.iter().all(|base| nodes.contains(base)), "{key:?}");
            changed += usize::from(own != nodes);
        }
    }
    assert!(changed > 100, "{changed}");
}

/// **La tasa propia de la autofecundación solo cambia las meiosis**
/// (V3-VAL-25, V3-AUT-09), con la tasa uniforme y con un mapa. Con
/// `selfing_recombination_rate` y sin ella:
///
/// - la petición al ayudante es la misma (la copia un envoltorio del
///   intérprete), salvo la ruta del `.trees`, que lleva el directorio de
///   salida, y las genealogías, también;
/// - cada individuo tiene la misma T, y los de T = 0, las mismas bases en
///   cada copia (en los sitios que están en las dos verdades: los demás
///   perdieron sus portadoras en una);
/// - los tramos cambian, y son los de la meiosis con la tasa de la clave, sin
///   el factor 1 − F.
///
/// `scenario.json` anota la tasa, o `null`. Muere si la clave se ignora,
/// siempre o solo con mapa, si llega también a msprime o si se multiplica por
/// 1 − F.
#[test]
fn the_selfing_recombination_rate_changes_only_the_meioses() {
    use std::os::unix::fs::PermissionsExt;
    let case = FoundersCase {
        individuals: 20,
        ..small_case()
    };
    let dir = workdir("founders_run_selfing_own_rate");
    let wrapper = dir.join("python-wrapper.sh");
    let asked = dir.join("request.json");
    fs::write(
        &wrapper,
        format!(
            "#!/bin/sh\n[ -f request.json ] && cp request.json '{}'\nexec '{}' \"$@\"\n",
            asked.display(),
            locked_python().display()
        ),
    )
    .unwrap();
    fs::set_permissions(&wrapper, fs::Permissions::from_mode(0o755)).unwrap();
    let uniform = with_selfing(&founders_config(&case, ""), 0.7).replace(
        "[founders.parameters]",
        &format!("python = \"{}\"\n[founders.parameters]", wrapper.display()),
    );
    fs::write(
        dir.join("mapa.txt"),
        "Chromosome Position(bp) Rate(cM/Mb)\nchr1 0 100\nchr1 2000 50\nchr2 0 100\n",
    )
    .unwrap();
    for (name, config) in [("uniform", uniform.clone()), ("map", with_map(&uniform))] {
        let run = |suffix: &str, config: &str| {
            let out = run_ok(&dir, &format!("{name}-{suffix}"), config);
            let text = fs::read_to_string(&asked).expect("the wrapper saw no request");
            fs::remove_file(&asked).unwrap();
            let mut request: Value = serde_json::from_str(&text).unwrap();
            for sequence in request["sequences"].as_array_mut().unwrap() {
                assert!(sequence["trees"].take().is_string(), "{text}");
            }
            (out, request)
        };
        let (without, plain) = run("without", &config);
        let (with, own) = run("with", &with_selfing_recombination(&config, 1e-4));
        assert_eq!(plain, own, "{name}: the request to the helper");
        let side = |out: &Path| {
            let trees = out.join("trees").display().to_string();
            python("partitions.py", &[trees])
        };
        assert_eq!(side(&without), side(&with), "{name}");
        let documents = [scenario(&without), scenario(&with)];
        let noted = |i: usize| &documents[i]["founders"]["selfing"]["recombination_rate"];
        assert!(noted(0).is_null(), "{name}: {}", noted(0));
        assert_eq!(*noted(1), 1e-4, "{name}");
        // Los tramos publicados, con la tasa de la clave.
        let meioses = FoundersCase {
            recombination_rate: 1e-4,
            ..case
        };
        assert_eq!(
            selfed_copies_of(&meioses, &documents[1]).len(),
            case.individuals
        );
        let [before, after] = documents
            .each_ref()
            .map(|document| selfed_individuals(document, &case.lengths()));
        assert_ne!(before, after, "{name}: the runs did not change");
        let (old, new) = (
            copy_bases(&without.join("truth.vcf.gz")),
            copy_bases(&with.join("truth.vcf.gz")),
        );
        let (mut compared, mut outbred) = (0, 0);
        for (i, (a, b)) in before.iter().zip(&after).enumerate() {
            assert_eq!((&a.id, a.generations), (&b.id, b.generations), "{name}");
            if a.generations > 0 {
                continue;
            }
            outbred += 1;
            for (key, copies) in &new {
                if let Some(original) = old.get(key) {
                    assert_eq!(copies[2 * i..2 * i + 2], original[2 * i..2 * i + 2]);
                    compared += 1;
                }
            }
        }
        assert!(outbred > 1 && compared > 100, "{outbred} {compared}");
    }
}

/// **La tasa propia igual a la de `[founders]` no cambia nada** (V3-VAL-25):
/// todas las salidas, idénticas salvo la anotación de `scenario.json` (y los
/// `.trees`, que no lo son byte a byte); y con `selfing = 0`, ninguna tasa
/// actúa.
#[test]
fn a_selfing_recombination_rate_that_cannot_act_gives_the_same_output() {
    let case = FoundersCase {
        recombination_rate: 1e-4,
        ..small_case()
    };
    let dir = workdir("founders_run_selfing_same_rate");
    for (name, selfing, own) in [("same", 0.7, 1e-4), ("zero", 0.0, 1e-5)] {
        let config = with_selfing(&founders_config(&case, "haplotypes = true\n"), selfing);
        let without = run_ok(&dir, &format!("{name}-without"), &config);
        let with = run_ok(
            &dir,
            &format!("{name}-with"),
            &with_selfing_recombination(&config, own),
        );
        let (mut a, mut b) = (output_files(&without), output_files(&with));
        a.remove(Path::new("scenario.json"));
        b.remove(Path::new("scenario.json"));
        assert!(a.contains_key(Path::new("truth.vcf.gz")));
        assert_eq!(a, b, "{name}");
        let (without, mut with) = (scenario(&without), scenario(&with));
        let noted = with["founders"]["selfing"]["recombination_rate"].take();
        assert_eq!(noted, own, "{name}");
        assert_eq!(without["founders"], with["founders"], "{name}");
    }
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

/// `gps run --no-reads` de la configuración `config` hacia `dir/<name>`,
/// con las variables `env` añadidas a las del proceso de pruebas.
fn run_with_env(dir: &Path, name: &str, config: &str, env: &[(&str, &Path)]) -> PathBuf {
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, config).unwrap();
    let out = dir.join(name);
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_gps"))
        .args([
            "run",
            path.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--no-reads",
        ])
        .envs(env.iter().copied())
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{name}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    out
}

/// **El `PYTHONPATH` y el `PYTHONHOME` del usuario no estorban al preparar
/// el entorno** (V2-AYU-03; menor 2 de la revisión de la entrega 19). Un
/// `sitecustomize.py` que escribe en la salida al arrancar Python se colaba
/// en la ruta del intérprete que devuelve uv; un `PYTHONHOME` que no existe
/// impide arrancar al Python con que uv prepara el entorno. Con el entorno
/// limpio, los fundadores salen iguales que sin ellos.
///
/// El caso de `PYTHONPATH` lo salvan dos defensas (la limpieza de las
/// variables `PYTHON*` y quedarse con la última línea de la salida), así que
/// no muere si falta solo una; el de `PYTHONHOME` solo lo salva la limpieza
/// (el ayudante se lanza después con `-I`, que ya lo ignora) y muere sin
/// ella (revisión de cierre de la 2.0.0).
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
    let config = founders_config(&case, "");
    let polluted = run_with_env(&dir, "polluted", &config, &[("PYTHONPATH", &site)]);
    assert_eq!(records(&polluted), plain);
    let home = run_with_env(
        &dir,
        "home",
        &config,
        &[("PYTHONHOME", Path::new("/nonexistent"))],
    );
    assert_eq!(records(&home), plain);
}

/// **Las variables `UV_*` del usuario no cambian el entorno del ayudante**
/// (medio 1 de la revisión de cierre de la 2.0.0). `--no-config` no las
/// quita: con `UV_EXCLUDE_NEWER` en una fecha anterior al bloqueo, uv decía
/// que el bloqueo «necesita actualizarse»; con `UV_NO_CACHE`, el entorno se
/// borraba al salir uv, antes de lanzar el ayudante; `UV_RESOLUTION` y
/// `UV_PRERELEASE` cambiarían la resolución. Con todas puestas, la verdad
/// es la misma que sin ellas.
#[test]
fn user_uv_variables_do_not_reach_the_environment() {
    let case = small_case();
    let dir = workdir("founders_run_uv_variables");
    let plain = records(&run_ok(&dir, "plain", &founders_config(&case, "")));
    let polluted = run_with_env(
        &dir,
        "polluted",
        &founders_config(&case, ""),
        &[
            ("UV_EXCLUDE_NEWER", Path::new("2020-01-01T00:00:00Z")),
            ("UV_NO_CACHE", Path::new("1")),
            ("UV_RESOLUTION", Path::new("lowest")),
            ("UV_PRERELEASE", Path::new("allow")),
        ],
    );
    assert_eq!(records(&polluted), plain);
}

/// **Sin caché donde escribir, el error dice qué hacer** (revisión de cierre
/// de la 2.0.0): con `HOME=/nonexistent` y sin `XDG_CACHE_HOME`, gps no
/// puede crear el directorio del entorno, y el mensaje remite a
/// `XDG_CACHE_HOME` y a la clave `python`.
#[test]
fn an_unwritable_cache_suggests_xdg_cache_home_or_the_python_key() {
    let case = small_case();
    let dir = workdir("founders_run_unwritable_cache");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let config = dir.join("cache.toml");
    fs::write(&config, founders_config(&case, "")).unwrap();
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(["run", config.to_str().unwrap(), "--output"])
        .arg(dir.join("out"))
        .arg("--no-reads")
        .env("HOME", "/nonexistent")
        .env_remove("XDG_CACHE_HOME")
        .output()
        .unwrap();
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("/nonexistent/.cache/gps"), "{stderr}");
    assert!(
        stderr.contains("da en XDG_CACHE_HOME un directorio donde se pueda escribir")
            && stderr.contains("o la clave python de [founders]"),
        "{stderr}"
    );
    assert!(!dir.join("out").exists());
}

/// **Una clave `python` relativa se resuelve desde el TOML y no depende del
/// directorio del ayudante** (V2-AYU-02; revisión de cierre de la 2.0.0).
/// `gps` se lanza desde `dir`, con la configuración por la ruta relativa
/// `sub/key.toml` y `python = "./python-wrapper.sh"`, que queda como
/// `sub/./python-wrapper.sh`: relativa al directorio de `gps`, no al del
/// ayudante, que es otro. La verdad es la de uv, y el envoltorio deja
/// constancia de que se usó. Muere si `resolve_python` no hace absoluta la
/// ruta.
#[test]
fn a_relative_python_key_is_resolved_before_the_helper_runs() {
    use std::os::unix::fs::PermissionsExt;
    let case = small_case();
    let dir = workdir("founders_run_relative_python");
    let uv = run_ok(&dir, "uv", &founders_config(&case, ""));
    let sub = dir.join("sub");
    fs::create_dir_all(&sub).unwrap();
    fs::write(sub.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let used = dir.join("used.log");
    let wrapper = sub.join("python-wrapper.sh");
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
    let config = founders_config(&case, "").replace(
        "[founders.parameters]",
        "python = \"./python-wrapper.sh\"\n[founders.parameters]",
    );
    fs::write(sub.join("key.toml"), config).unwrap();
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_gps"))
        .current_dir(&dir)
        .args(["run", "sub/key.toml", "--output", "key", "--no-reads"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let log = fs::read_to_string(&used).expect("the python key was not used");
    assert!(log.contains("founders_helper.py request.json"), "{log}");
    assert_eq!(
        fs::read(uv.join("truth.vcf.gz")).unwrap(),
        fs::read(dir.join("key/truth.vcf.gz")).unwrap()
    );
}

/// Un deme `P` del presente y su ancestro `ANC`, que termina hace 100
/// generaciones.
const ANCESTOR_MODEL: &str = "\
time_units: generations
demes:
  - name: ANC
    epochs:
      - start_size: 1000
        end_time: 100
  - name: P
    ancestors: [ANC]
    epochs:
      - start_size: 1000
";

/// **Con varias poblaciones, cada una debe ser un deme del presente**
/// (entrega 20, V2-FUN-03). La segunda de dos `[[populations]]` nombra un
/// deme que no está en el modelo, o uno que no existe en el presente: `gps
/// run` falla sin salida, con el mensaje del ayudante, que nombra ese deme
/// (y no el de la primera población, que es válido). El error de la entrega
/// 19, «una sola población», ya no aparece: la configuración deja pasar las
/// dos y es el ayudante quien rechaza el deme. Con la segunda población
/// quitada, la misma configuración funciona.
#[test]
fn every_sampled_population_must_be_a_deme_of_the_present() {
    let case = FoundersCase {
        individuals: 6,
        ..small_case()
    };
    let dir = workdir("founders_run_populations");
    for (deme, message) in [
        (
            "Q",
            "la población «Q» no es un deme del modelo (sus demes: ANC, P)",
        ),
        ("ANC", "el deme «ANC» no existe en el presente"),
    ] {
        let config = populations_config(&case, &[("P", 4), (deme, 2)], "", "");
        let (output, out) = run_with_model(&dir, deme, ANCESTOR_MODEL, &config);
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(!output.status.success(), "{deme}: {stderr}");
        assert!(
            stderr.contains("el ayudante de Python (msprime)"),
            "{deme}: {stderr}"
        );
        assert!(stderr.contains(message), "{deme}: {stderr}");
        assert!(!stderr.contains("una sola"), "{deme}: {stderr}");
        assert!(!out.exists(), "{deme}");
    }
    let alone = FoundersCase {
        individuals: 4,
        ..case
    };
    let config = populations_config(&alone, &[("P", 4)], "", "");
    let (output, out) = run_with_model(&dir, "alone", ANCESTOR_MODEL, &config);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(out.join("truth.vcf.gz").exists());
}

/// La cabecera de los mapas de estas pruebas.
const MAP_HEADER: &str = "Chromosome\tPosition(bp)\tRate(cM/Mb)\tMap(cM)\n";

/// **Una fila en la posición 0 es la tasa uniforme** (V2-REC-02): con el
/// mapa de una sola fila por secuencia, en la posición 0 y a 116 cM/Mb, la
/// verdad, su índice y la referencia son **los mismos bytes** que con
/// `recombination_rate = 116e-8` y la misma semilla (msprime da las mismas
/// tablas con un `RateMap` de un tramo que con su tasa). La tasa del tramo
/// es además **el mismo número** que el de `116e-8`: 116 es uno de los
/// valores en que `116 * 1e-8` da otro (lo comprueba la prueba), y un
/// número distinto en el último bit no tiene por qué cambiar la salida.
/// Solo cambia el bloque `founders` de `scenario.json`: la tasa uniforme
/// queda en `null`, el mapa se anota con su nombre y su huella, y cada
/// secuencia con 0 bases rellenadas, sin aviso. Muere si la conversión no
/// es una división por 10⁸ o si la tasa de la fila no llega al final de la
/// secuencia.
#[test]
fn a_single_map_row_at_zero_gives_the_same_founders_as_the_uniform_rate() {
    let case = FoundersCase {
        recombination_rate: "116e-8".parse().unwrap(),
        ..small_case()
    };
    assert_ne!(
        116.0 * 1e-8,
        case.recombination_rate,
        "a value that discriminates"
    );
    let dir = workdir("founders_run_map_uniform");
    let uniform = run_ok(&dir, "uniform", &founders_config(&case, ""));
    let map = format!("{MAP_HEADER}chr1\t0\t116\t0\nchr2\t0\t116\t0\n");
    fs::write(dir.join("mapa.txt"), &map).unwrap();
    let config = with_map(&founders_config(&case, ""));
    let Recombination::Map(read) = Scenario::parse(&config, &dir)
        .unwrap()
        .founders
        .unwrap()
        .recombination
    else {
        panic!("map");
    };
    for sequence in &read.sequences {
        assert_eq!(sequence.rates, [case.recombination_rate], "{}", sequence.id);
    }
    assert!(
        config.contains("recombination_map = \"mapa.txt\"")
            && !config.contains("recombination_rate"),
        "{config}"
    );
    let (output, mapped) = run(&dir, "map", &config);
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{stderr}");
    assert!(!stderr.contains("recombination_map"), "{stderr}");
    for file in ["truth.vcf.gz", "truth.vcf.gz.tbi", "reference.fa"] {
        assert_eq!(
            fs::read(uniform.join(file)).unwrap(),
            fs::read(mapped.join(file)).unwrap(),
            "{file}"
        );
    }
    assert!(records(&mapped).len() > 60);
    let before = &scenario(&uniform)["founders"];
    let after = &scenario(&mapped)["founders"];
    assert_eq!(before["recombination_rate"], case.recombination_rate);
    assert!(before.get("recombination_map").is_none(), "{before}");
    assert!(after["recombination_rate"].is_null(), "{after}");
    assert_eq!(
        after["recombination_map"],
        serde_json::json!({
            "file": "mapa.txt",
            "blake3": blake3::hash(map.as_bytes()).to_hex().as_str(),
        })
    );
    for (b, a) in before["sequences"]
        .as_array()
        .unwrap()
        .iter()
        .zip(after["sequences"].as_array().unwrap())
    {
        assert!(b.get("map_filled_bases").is_none(), "{b}");
        assert_eq!(a["map_filled_bases"], 0, "{a}");
        let mut a = a.clone();
        a.as_object_mut().unwrap().remove("map_filled_bases");
        assert_eq!(&a, b);
    }
    assert_eq!(before["counts"], after["counts"]);
}

/// Los tramos del mapa de [`variants_and_recombination_reach_both_ends_of_the_map`]:
/// inicio (base 0), final y tasa por base.
const FLANK_SEGMENTS: [(u64, u64, f64); 4] = [
    (0, 12_000, 1e-7),
    (12_000, 20_000, 1e-7),
    (20_000, 28_000, 2e-7),
    (28_000, 40_000, 5e-8),
];

/// **Variantes y recombinación antes de la primera fila del mapa y después
/// de la última** (V2-VAL-04, V2-REC-02, V2-REC-03). Veinte secuencias de 40
/// kb cuyo mapa empieza en la posición 12 000 (10 cM/Mb) y acaba en la 28 000
/// (5 cM/Mb), con otra fila en la 20 000 (20 cM/Mb), y una más, `chr21`,
/// con una sola fila en la posición 0. Diploide, 10 individuos, N = 1000, θ
/// = 4Nμ = 10⁻³ por base.
///
/// - **Variantes.** Los sitios de la verdad en las primeras 12 000 bases y
///   en las 12 000 últimas de las veinte secuencias, entre su esperanza de
///   Watterson θ · 12 000 · a₂₀ · 20 (que no depende de la recombinación),
///   están en 1 ± 0,3.
/// - **Recombinación.** Los cortes de las genealogías
///   (`tests/founders/breakpoints.py`) por unidad de tasa y de longitud en
///   el tramo rellenado y en el último, entre los del conjunto de los
///   cuatro tramos, están en 1 ± 0,3: el tramo rellenado lleva la tasa de
///   la primera fila y el último la suya hasta el final.
/// - **El aviso y la anotación**: `stderr` dice, por cada una de las veinte
///   secuencias y no por `chr21`, que se rellenaron sus primeras 12 000
///   bases, y `scenario.json` anota 12 000 (y 0 en `chr21`) con el nombre y
///   la huella del mapa.
///
/// Calibración (27/12/2026), 200 réplicas del escenario simuladas
/// directamente con msprime (sin gps), con el mismo `RateMap`: sitios al
/// principio / esperados, 1,000 ± 0,075 (0,82 a 1,23); al final, 1,006 ±
/// 0,076 (0,80 a 1,23); densidad de cortes del tramo rellenado / la del
/// conjunto, 0,992 ± 0,059 (0,85 a 1,14); del último, 1,009 ± 0,077 (0,82 a
/// 1,17) (media ± desviación típica, mínimo y máximo). Tolerancias de 3,9 a
/// 5 desviaciones: falsa alarma del orden de 4·10⁻⁴ entre las cuatro, con la
/// aproximación normal. Con tasa 0 tras la última fila no hay ningún corte
/// en el último tramo (0 en 50 réplicas); con el tramo inicial sin tasa,
/// msprime no simula nada en él (no hay sitios) y el ayudante rechaza unas
/// posiciones que no empiezan en 0.
#[test]
fn variants_and_recombination_reach_both_ends_of_the_map() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 10,
        population_size: 1000.0,
        snp_rate: 2.5e-7,
        recombination_rate: f64::NAN,
        sequences: 21,
        length: 40_000,
        seed: 200_401,
    };
    let dir = workdir("founders_run_map_flanks");
    let mut map = MAP_HEADER.to_owned();
    for id in &case.sequence_ids()[..20] {
        map.push_str(&format!(
            "{id}\t12000\t10\t0\n{id}\t20000\t20\t0.08\n{id}\t28000\t5\t0.24\n"
        ));
    }
    map.push_str("chr21\t0\t10\t0\n");
    fs::write(dir.join("mapa.txt"), &map).unwrap();
    let config = with_map(&founders_config(&case, ""));
    let (output, out) = run(&dir, "out", &config);
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{stderr}");

    // El aviso, por secuencia, y la anotación.
    let warnings: Vec<&str> = stderr
        .lines()
        .filter(|line| line.starts_with("gps: aviso: [founders] recombination_map mapa.txt"))
        .collect();
    assert_eq!(warnings.len(), 20, "{stderr}");
    for id in &case.sequence_ids()[..20] {
        assert!(
            warnings
                .iter()
                .any(|w| w.contains(&format!("«{id}»")) && w.contains("sus primeras 12000 bases")),
            "{id}: {stderr}"
        );
    }
    assert!(!stderr.contains("«chr21»"), "{stderr}");
    let founders = &scenario(&out)["founders"];
    assert_eq!(
        founders["recombination_map"]["blake3"],
        blake3::hash(map.as_bytes()).to_hex().as_str()
    );
    for sequence in founders["sequences"].as_array().unwrap() {
        let expected = if sequence["id"] == "chr21" { 0 } else { 12_000 };
        assert_eq!(sequence["map_filled_bases"], expected, "{sequence}");
    }

    // Las variantes en los dos extremos.
    let truth = read_truth(&out.join("truth.vcf.gz"), case.ploidy);
    let flanked: Vec<_> = truth.iter().filter(|s| s.name != "chr21").collect();
    assert_eq!(flanked.len(), 20);
    let count = |range: std::ops::Range<usize>| {
        flanked
            .iter()
            .flat_map(|s| &s.sites)
            .filter(|site| range.contains(&(site.position - 1)))
            .count() as f64
    };
    let harmonic: f64 = (1..case.copies()).map(|i| 1.0 / i as f64).sum();
    let expected = case.theta() * 12_000.0 * harmonic * 20.0;
    let head = count(0..12_000) / expected;
    let tail = count(28_000..40_000) / expected;
    eprintln!("sitios / esperados: al principio {head:.3}, al final {tail:.3}");
    assert!((head - 1.0).abs() <= 0.3, "al principio: {head:.3}");
    assert!((tail - 1.0).abs() <= 0.3, "al final: {tail:.3}");

    // La recombinación en los dos extremos.
    let cuts = breakpoints(&out.join("trees"));
    let mut per_segment = [0.0_f64; 4];
    for id in &case.sequence_ids()[..20] {
        for cut in &cuts[id] {
            let segment = FLANK_SEGMENTS
                .iter()
                .position(|(start, end, _)| (start..end).contains(&cut))
                .unwrap();
            per_segment[segment] += 1.0;
        }
    }
    let weights: Vec<f64> = FLANK_SEGMENTS
        .iter()
        .map(|(start, end, rate)| (end - start) as f64 * rate)
        .collect();
    let pooled = per_segment.iter().sum::<f64>() / weights.iter().sum::<f64>();
    let head = per_segment[0] / weights[0] / pooled;
    let tail = per_segment[3] / weights[3] / pooled;
    eprintln!(
        "cortes por tramo {per_segment:?}; densidad relativa: principio {head:.3}, final {tail:.3}"
    );
    assert!((head - 1.0).abs() <= 0.3, "cortes al principio: {head:.3}");
    assert!((tail - 1.0).abs() <= 0.3, "cortes al final: {tail:.3}");
}

/// **Con un FASTA, el mapa se comprueba al cargar la referencia**
/// (V2-REC-02): una secuencia del mapa que no está en el FASTA, una posición
/// igual a la longitud de su secuencia o una secuencia del FASTA sin filas
/// hacen fallar `gps run` sin salida, antes de lanzar el ayudante, con el
/// fichero y la línea (o la secuencia). El mapa válido de ese FASTA
/// funciona, y avisa de las bases rellenadas.
#[test]
fn with_a_fasta_the_map_is_checked_when_the_reference_is_loaded() {
    let dir = workdir("founders_run_map_fasta");
    let fasta = format!(
        ">chr1\n{}\n>chr2\n{}\n",
        String::from_utf8(common::lcg_bases(4000, 5)).unwrap(),
        String::from_utf8(common::lcg_bases(3000, 6)).unwrap()
    );
    fs::write(dir.join("ref.fa"), fasta).unwrap();
    let case = FoundersCase {
        length: 4000,
        ..small_case()
    };
    let config = with_map(&founders_config(&case, "")).replace(
        "sequences = [{ id = \"chr1\", length = 4000 }, { id = \"chr2\", length = 4000 }]",
        "fasta = \"ref.fa\"",
    );
    assert!(config.contains("fasta = \"ref.fa\""), "{config}");
    for (name, map, expected) in [
        (
            "unknown",
            "chr1 0 1 0\nchr2 0 1 0\nchrX 0 1 0\n",
            "[founders] recombination_map mapa.txt, línea 4: la secuencia «chrX» no está en la \
             referencia",
        ),
        (
            "length",
            "chr1 0 1 0\nchr2 0 1 0\nchr2 3000 1 0\n",
            "[founders] recombination_map mapa.txt, línea 4: la posición 3000 no es menor que la \
             longitud de la secuencia «chr2» (3000)",
        ),
        (
            "missing",
            "chr1 0 1 0\n",
            "[founders] recombination_map mapa.txt: la secuencia «chr2» de la referencia no \
             tiene filas en el mapa",
        ),
    ] {
        fs::write(dir.join("mapa.txt"), format!("{MAP_HEADER}{map}")).unwrap();
        let (output, out) = run(&dir, name, &config);
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(!output.status.success(), "{name}: {stderr}");
        assert!(stderr.contains(expected), "{name}: {stderr}");
        assert!(!stderr.contains("ayudante"), "{name}: {stderr}");
        assert!(!out.exists(), "{name}");
    }
    let left: Vec<String> = fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.ends_with(".gps-partial"))
        .collect();
    assert!(left.is_empty(), "{left:?}");
    fs::write(
        dir.join("mapa.txt"),
        format!("{MAP_HEADER}chr1 0 1 0\nchr2 2999 100 0\n"),
    )
    .unwrap();
    let (output, out) = run(&dir, "valid", &config);
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{stderr}");
    assert!(
        stderr.contains("«chr2» empieza en la posición 2999 del mapa; sus primeras 2999 bases")
            && !stderr.contains("«chr1»"),
        "{stderr}"
    );
    let sequences = &scenario(&out)["founders"]["sequences"];
    assert_eq!(sequences[0]["map_filled_bases"], 0);
    assert_eq!(sequences[1]["map_filled_bases"], 2999);
}

/// Los alelos derivados **llevados** de cada sitio del `.trees` de cada
/// secuencia (las copias de cada uno, en el orden de msprime), por
/// `(secuencia, base 1)`, del lado de msprime y sin gps (`partitions.py`).
fn carried_alleles(trees: &Path) -> BTreeMap<(String, usize), Vec<Vec<u32>>> {
    let text = python("partitions.py", &[trees.display().to_string()]);
    let mut sites = BTreeMap::new();
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let carried: Vec<Vec<u32>> = fields[2]
            .split(';')
            .filter(|set| !set.is_empty())
            .map(|set| set.split(',').map(|copy| copy.parse().unwrap()).collect())
            .collect();
        let position: usize = fields[1].parse().unwrap();
        sites.insert((fields[0].to_owned(), position + 1), carried);
    }
    sites
}

/// Lo que se quedó como SNP en cada secuencia, por motivo, de
/// `scenario.json`: `(indel_no_anchor, structural_rules,
/// too_many_alternatives)`. Exige que las secuencias sumen los totales.
fn kept_as_snp(out: &Path) -> BTreeMap<String, [u64; 3]> {
    let document = scenario(out);
    let founders = &document["founders"];
    let reasons = [
        "indel_no_anchor",
        "structural_rules",
        "too_many_alternatives",
    ];
    let mut per_sequence = BTreeMap::new();
    let mut sums = [0; 3];
    for sequence in founders["sequences"].as_array().unwrap() {
        let kept = &sequence["kept_as_snp"];
        let values = reasons.map(|reason| kept[reason].as_u64().unwrap());
        for (sum, value) in sums.iter_mut().zip(values) {
            *sum += value;
        }
        per_sequence.insert(sequence["id"].as_str().unwrap().to_owned(), values);
    }
    let totals = reasons.map(|reason| founders["counts"]["kept_as_snp"][reason].as_u64().unwrap());
    assert_eq!(sums, totals, "{}", founders["counts"]);
    per_sequence
}

/// Un sitio cuyos alelos se quedaron como SNP: si son más de tres, el
/// sitio se descarta entero (V2-MUT-03) y no cuentan como `kept_as_snp`.
fn counted_if_kept(reverted: u64) -> u64 {
    if reverted > 3 { 0 } else { reverted }
}

/// **Un *indel* en la última base se queda como SNP y se cuenta**
/// (V2-CON-03, V2-CON-07, V2-MUT-06): con muchas secuencias cortas y casi
/// todos los alelos convertidos en *indel* (`snp_rate` es 5·10⁻⁵ del
/// total), los alelos llevados de los sitios de msprime en la última base de
/// cada secuencia, que no tienen ancla posible, son **exactamente**
/// `kept_as_snp.indel_no_anchor` de esa secuencia, y no hay otro motivo;
/// `gps run` termina bien. Muere si el *indel* sin ancla aborta, si no se
/// cuenta o se cuenta con otro motivo, o si se cuenta también un alelo que
/// cabe. Los recuentos exactos de un SNP de origen en la última base (que
/// no se cuenta) no se separan: con esa proporción, no aparece ninguno en
/// esta semilla (si apareciera, la prueba fallaría, no lo escondería).
#[test]
fn an_indel_on_the_last_base_stays_a_snp_and_is_counted() {
    let case = FoundersCase {
        individuals: 10,
        snp_rate: 1e-9,
        sequences: 30,
        length: 300,
        seed: 220_501,
        ..small_case()
    };
    let dir = workdir("founders_run_indel_no_anchor");
    let config = with_conversion(&founders_config(&case, ""), 2e-5, 0.0, "");
    let out = run_ok(&dir, "out", &config);
    let sites = carried_alleles(&out.join("trees"));
    let kept = kept_as_snp(&out);
    let mut total = 0;
    for id in case.sequence_ids() {
        let expected = sites
            .get(&(id.clone(), case.length))
            .map_or(0, |alleles| counted_if_kept(alleles.len() as u64));
        total += expected;
        assert_eq!(kept[&id], [expected, 0, 0], "{id}");
    }
    assert!(total >= 4, "{total}");
}

/// **Un estructural que toca a uno de la lista, o en la última base, se
/// queda como SNP y se cuenta** (V2-CON-05, V2-CON-07, V2-MUT-06): con casi
/// todos los alelos convertidos en inserciones estructurales
/// (`insertion_fraction = 1`, 50 a 60 pb) y tres deleciones de la lista de
/// `[structural]` en tres copias, se quedan como SNP **exactamente** las
/// inserciones llevadas por una de esas copias cuyo ancla cae en la huella
/// de su deleción (de su ancla a su última base borrada, F1-EST-02) y las
/// de la última base (sin base detrás); se calculan desde el `.trees` y la
/// lista, por secuencia, y son `kept_as_snp.structural_rules`. Dos
/// inserciones de los fundadores nunca se tocan entre sí (en un sitio, sus
/// copias son distintas; en sitios distintos, sus huellas también), así que
/// no hay otro caso. Muere si el estructural que no cabe aborta, si la lista
/// no manda, si no se cuenta o se cuenta con otro motivo, o si se revierte
/// la inserción entera por una copia que no la lleva.
#[test]
fn a_founders_structural_touching_a_listed_one_or_the_end_stays_a_snp_and_is_counted() {
    let case = FoundersCase {
        individuals: 10,
        snp_rate: 1e-9,
        sequences: 20,
        length: 400,
        seed: 220_502,
        ..small_case()
    };
    let dir = workdir("founders_run_structural_rules");
    let shape = "insertion_fraction = 1\nmin_length = 50\nmax_length = 60";
    let config = |extra: &str| with_conversion(&founders_config(&case, extra), 0.0, 1e-5, shape);
    // La referencia simulada de la semilla, para alinear las deleciones de
    // la lista a la izquierda (su ancla y su última base, distintas).
    let plain = run_ok(&dir, "plain", &config(""));
    let fasta = fs::read_to_string(plain.join("reference.fa")).unwrap();
    let mut bases: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    let mut current = String::new();
    for line in fasta.lines() {
        match line.strip_prefix('>') {
            Some(name) => current = name.split_whitespace().next().unwrap().to_owned(),
            None => bases
                .entry(current.clone())
                .or_default()
                .extend(line.bytes()),
        }
    }
    // (contig, individuo, copia en él, ancla base 1, longitud deseada): la
    // longitud baja hasta la primera alineada.
    let wanted = [
        ("chr1", "P_01", 1_u32, 100_usize, 200_usize),
        ("chr2", "P_02", 2, 50, 300),
        ("chr3", "P_03", 1, 10, 380),
    ];
    let mut listed = Vec::new();
    let mut list = String::from("individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n");
    for (index, (contig, individual, copy, anchor, length)) in wanted.into_iter().enumerate() {
        let sequence = &bases[contig];
        let length = (50..=length)
            .rev()
            .find(|l| sequence[anchor - 1] != sequence[anchor + l - 1])
            .unwrap();
        list.push_str(&format!(
            "{individual}\t{copy}\t{contig}\t{anchor}\tDEL\t{length}\t.\n"
        ));
        // La copia de gps: la del individuo (0, 1, 2) por la ploidía.
        listed.push((contig, index as u32 * 2 + copy - 1, anchor, length));
    }
    fs::write(dir.join("sv.tsv"), list).unwrap();
    let config = config("[structural]\nlist = \"sv.tsv\"\n");
    let out = run_ok(&dir, "out", &config);
    let sites = carried_alleles(&out.join("trees"));
    let kept = kept_as_snp(&out);
    let (mut at_end, mut by_list) = (0, 0);
    for id in case.sequence_ids() {
        let mut expected = 0;
        for ((seq, position), alleles) in sites.range((id.clone(), 0)..=(id.clone(), usize::MAX)) {
            let mut reverted = 0;
            for carriers in alleles {
                let touched = listed.iter().any(|(contig, copy, anchor, length)| {
                    contig == seq
                        && (*anchor..=anchor + length).contains(position)
                        && carriers.contains(copy)
                });
                if *position == case.length {
                    at_end += 1;
                    reverted += 1;
                } else if touched {
                    by_list += 1;
                    reverted += 1;
                }
            }
            expected += counted_if_kept(reverted);
        }
        assert_eq!(kept[&id], [0, expected, 0], "{id}");
    }
    assert!(at_end >= 2 && by_list >= 3, "{at_end} {by_list}");
    let counts = &scenario(&out)["founders"]["counts"];
    assert!(
        counts["converted"]["structurals"].as_u64().unwrap() > 300,
        "{counts}"
    );
}

/// **Un locus de más de 255 alternativos deja sus *indels* como SNP sin
/// abortar** (V2-CON-07, V2-MUT-06): con 400 copias, casi todos los alelos
/// convertidos en *indel* y mucha recombinación (para que las copias sean
/// distintas), varios tramos de alelos pequeños que se tocan pasarían de
/// 255 alternativos; `gps run` termina bien, los cuenta en
/// `kept_as_snp.too_many_alternatives` y ningún registro de la verdad pasa
/// de 255 alternativos. El recuento exacto de este motivo no puede
/// calcularse aquí desde fuera (habría que rehacer la reunión de los loci):
/// lo fija la prueba unitaria
/// `a_locus_with_more_than_255_alternatives_reverts_its_indels_to_snps` de
/// `src/founders/conversion.rs`, con 255 y 256. Muere si el locus aborta o
/// si no se cuenta.
#[test]
fn a_locus_with_too_many_alternatives_keeps_its_indels_as_snps_without_aborting() {
    let case = FoundersCase {
        individuals: 200,
        snp_rate: 1e-9,
        // Hasta la 2.0.0, tamaño 1000, recombinación 1e-3 e indels 5e-5.
        // Desde la 2.0.1 la recombinación no pasa de 1e-4: se multiplica el
        // tamaño por 10 y se dividen por 10 las dos tasas, con lo que la
        // diversidad (4·N·tasa) y la recombinación escalada (N·r) son las
        // de antes.
        population_size: 10_000.0,
        recombination_rate: 1e-4,
        sequences: 1,
        length: 2000,
        seed: 220_503,
        ..small_case()
    };
    let dir = workdir("founders_run_too_many_alternatives");
    let config = with_conversion(&founders_config(&case, ""), 5e-6, 0.0, "");
    let out = run_ok(&dir, "out", &config);
    let kept = kept_as_snp(&out);
    assert!(kept["chr1"][2] > 50, "{:?}", kept["chr1"]);
    let counts = &scenario(&out)["founders"]["counts"];
    assert!(
        counts["converted"]["indels"].as_u64().unwrap() > 100,
        "{counts}"
    );
    for record in records(&out) {
        let alternates = record.split('\t').nth(4).unwrap().split(',').count();
        assert!(alternates <= 255, "{alternates}");
    }
}

/// Las bases `[primera, última]` (base 1) que ocupa un registro de la
/// verdad: su `REF` y, en una deleción simbólica, hasta su `END`.
fn record_span(record: &str) -> (usize, usize) {
    let fields: Vec<&str> = record.split('\t').collect();
    let start = position(record);
    let mut last = start + fields[3].len() - 1;
    for entry in fields[7].split(';') {
        if let Some(end) = entry.strip_prefix("END=") {
            last = last.max(end.parse().unwrap());
        }
    }
    (start, last)
}

/// **Lo suministrado manda también sobre los *indels* y estructurales de los
/// fundadores** (V2-MUT-05, con la extensión de V2-CON-05): con SNP
/// suministrados por copia (forma 3) cada 150 bases y fundadores con
/// *indels* y estructurales, ningún registro de la verdad que no sea uno
/// suministrado ocupa una base suministrada (ni con su ancla, ni con lo que
/// borra); cada base suministrada tiene su registro, de un alternativo y una
/// copia; y se descartan **más** sitios que los que tienen el ancla en una
/// base suministrada: los que solo la tocan con su extensión. Muere si se
/// mira solo el ancla (un registro de los fundadores cubriría una base
/// suministrada y la reunión de loci abortaría, o el recuento no pasaría de
/// las anclas) o si no se descarta nada.
#[test]
fn the_supplied_changes_win_over_founders_indels_and_structurals() {
    let case = FoundersCase {
        snp_rate: 2e-6,
        seed: 220_504,
        ..small_case()
    };
    let dir = workdir("founders_run_supplied_conversion");
    let converted = |extra: &str| {
        with_conversion(
            &founders_config(&case, extra),
            1e-6,
            5e-7,
            "min_length = 50\nmax_length = 300",
        )
    };
    let alone = run_ok(&dir, "alone", &converted(""));
    let reference = fs::read_to_string(alone.join("reference.fa")).unwrap();
    let mut sequences: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    let mut current = String::new();
    for line in reference.lines() {
        if let Some(name) = line.strip_prefix('>') {
            current = name.split_whitespace().next().unwrap().to_owned();
        } else {
            sequences
                .entry(current.clone())
                .or_default()
                .extend(line.bytes());
        }
    }
    let mut supplied: Vec<(String, usize)> = Vec::new();
    let mut changes = String::from("individual\tcopy\tcontig\tposition\tref\talt\n");
    for (contig, bases) in &sequences {
        for (k, position) in (100..case.length - 50).step_by(150).enumerate() {
            let base = bases[position - 1];
            let other = if base == b'A' { 'C' } else { 'A' };
            changes.push_str(&format!(
                "P_{}\t{}\t{contig}\t{position}\t{}\t{other}\n",
                k % case.individuals + 1,
                k % 2 + 1,
                char::from(base),
            ));
            supplied.push((contig.clone(), position));
        }
    }
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    let out = run_ok(
        &dir,
        "supplied",
        &converted("[snvs]\nchanges = \"changes.tsv\"\n"),
    );
    let with = records(&out);
    let mut found = 0;
    for record in &with {
        let contig = record.split('\t').next().unwrap();
        let (first, last) = record_span(record);
        let inside: Vec<usize> = supplied
            .iter()
            .filter(|(c, p)| c == contig && (first..=last).contains(p))
            .map(|(_, p)| *p)
            .collect();
        if inside.is_empty() {
            continue;
        }
        assert_eq!(
            (inside.len(), first, last),
            (1, inside[0], inside[0]),
            "{record}"
        );
        let fields: Vec<&str> = record.split('\t').collect();
        assert_eq!(fields[4].split(',').count(), 1, "{record}");
        assert_eq!(
            fields[9..].iter().filter(|g| g.contains('1')).count(),
            1,
            "{record}"
        );
        found += 1;
    }
    assert_eq!(found, supplied.len());
    let anchors = carried_alleles(&alone.join("trees"))
        .keys()
        .filter(|site| supplied.contains(site))
        .count();
    let document = scenario(&out);
    let counts = &document["founders"]["counts"];
    let discarded = counts["discarded_sites"]["supplied"].as_u64().unwrap() as usize;
    assert!(discarded > anchors + 3, "{discarded} {anchors}");
    assert!(
        counts["converted"]["structurals"].as_u64().unwrap() > 5,
        "{counts}"
    );
    assert!(
        counts["converted"]["indels"].as_u64().unwrap() > 20,
        "{counts}"
    );
    assert_eq!(document["counts"]["supplied"]["changes"], supplied.len());
}

/// Dónde empezaría, normalizado como lo escribe la verdad (recortado por la
/// derecha y por la izquierda, y un *indel* alineado a la izquierda con su
/// ancla), el cambio de `REF` `reference` por `alternate` en la base `pos`
/// (base 0) de `bases`. Cálculo propio de la prueba, sin el de gps.
fn normalized_start(bases: &[u8], pos: usize, reference: &[u8], alternate: &[u8]) -> usize {
    let (mut r, mut a) = (reference.to_vec(), alternate.to_vec());
    while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
        r.pop();
        a.pop();
    }
    let mut start = pos;
    while r.len() > 1 && a.len() > 1 && r[0] == a[0] {
        r.remove(0);
        a.remove(0);
        start += 1;
    }
    if r.len() == a.len() {
        return start;
    }
    // Un *indel* con su ancla: mientras la última base de los dos sea la
    // misma, se desplaza una base a la izquierda.
    while start > 0 && r.last() == a.last() {
        r.pop();
        a.pop();
        r.insert(0, bases[start - 1]);
        a.insert(0, bases[start - 1]);
        start -= 1;
    }
    start
}

/// **La retención de la verdad con los fundadores es local** (V2-ESC-04,
/// hallazgo medio de la revisión de la entrega 22): un locus cuyo registro
/// empieza antes que él retiene solo los registros de las bases que se
/// desplaza, no la secuencia hasta él. Se cargan los fundadores
/// directamente (con el ayudante), con muchos sitios por base y un 30 % de
/// *indels*, en 20 y en 40 kb, y se escribe la verdad con su retención
/// (`held`), mirando cuántos registros llegó a retener el escritor a la vez
/// ([`TruthWriter::max_pending`]). En las dos longitudes hay loci que se
/// desplazan (la prueba los ve con su propia normalización, alelo a alelo
/// de cada copia) y el máximo es pequeño y no crece con la longitud. Muere
/// con la retención hasta el último locus desplazado (la de la primera
/// corrección) y con la de antes, hasta el último *indel*: las dos retienen
/// cientos de registros, más en la secuencia más larga.
#[test]
fn the_founders_hold_of_the_truth_writer_does_not_grow_with_the_length() {
    let mut most = Vec::new();
    for length in [20_000, 40_000] {
        let (indels, shifting, held, max_pending) = founders_hold(
            &FoundersCase {
                individuals: 10,
                snp_rate: 4e-6,
                sequences: 1,
                length,
                seed: 220_505,
                ..small_case()
            },
            2e-6,
        );
        assert!(indels > 100, "{indels}");
        assert!(shifting >= 2, "{shifting}");
        assert_eq!(held, vec![None]);
        most.push(max_pending);
    }
    assert!(most.iter().all(|&m| m <= 20), "{most:?}");
}

/// Carga los fundadores de `case` con `indel_rate` (con el ayudante),
/// escribe su verdad con su retención y devuelve los alelos de la matriz que
/// alteran la longitud, los loci que la prueba ve desplazarse
/// ([`normalized_start`]), la retención y los más registros que el escritor
/// retuvo a la vez.
fn founders_hold(
    case: &FoundersCase,
    indel_rate: f64,
) -> (usize, usize, Vec<Option<usize>>, usize) {
    use genome_population_simulator::founders::load;
    use genome_population_simulator::matrix::{Draw, Matrix};
    use genome_population_simulator::reference::Reference;
    use genome_population_simulator::vcf::TruthWriter;
    let dir = workdir(&format!("founders_run_hold_{}_{}", case.seed, case.length));
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let config = with_conversion(&founders_config(case, ""), indel_rate, 0.0, "");
    let scenario = Scenario::parse(&config, &dir).unwrap();
    let seed = scenario.seed.unwrap();
    let reference = Reference::simulate(seed, &[("chr1".to_owned(), case.length)], [0.25; 4]);
    let empty = Matrix {
        sites: Vec::new(),
        loci: Vec::new(),
        dropped_all_zero: 0,
    };
    let loaded = load(
        &scenario,
        scenario.founders.as_ref().unwrap(),
        &reference,
        &empty,
        &[],
        &[],
        &[],
        seed,
        &dir,
    )
    .unwrap();
    let bases = &reference.sequences[0].bases;
    let matrix = &loaded.matrix;
    let mut indels = 0;
    let mut shifting = 0;
    for locus in &matrix.loci {
        let sites = &matrix.sites[locus.first..locus.last];
        let start = sites[0].pos;
        indels += sites
            .iter()
            .filter(|site| site.reference.len() != site.alternate.len())
            .count();
        if sites
            .iter()
            .any(|site| normalized_start(bases, site.pos, &site.reference, &site.alternate) < start)
        {
            shifting += 1;
        }
    }
    let samples: Vec<String> = scenario
        .individuals()
        .into_iter()
        .map(|(id, _)| id)
        .collect();
    let mut writer =
        TruthWriter::new(Vec::new(), matrix, &[], &reference, &samples, case.ploidy).unwrap();
    writer.hold_unnormalized(&loaded.held);
    for (index, locus) in matrix.loci.iter().enumerate() {
        let Draw::Fixed(row) = &locus.draw else {
            panic!("founders loci are fixed");
        };
        writer.push_locus(index, &row.to_vec()).unwrap();
    }
    let max_pending = writer.max_pending();
    writer.finish().unwrap();
    (indels, shifting, loaded.held, max_pending)
}

/// Los estructurales de la verdad por copia y clase: por registro con
/// `SVTYPE`, las copias cuyo alelo es uno de sus alternativos que no es `*`.
fn structurals_per_copy(out: &Path) -> BTreeMap<String, u64> {
    let mut per_class = BTreeMap::new();
    for record in records(out) {
        let fields: Vec<&str> = record.split('\t').collect();
        let Some(svtype) = fields[7]
            .split(';')
            .find_map(|entry| entry.strip_prefix("SVTYPE="))
        else {
            continue;
        };
        let alternates: Vec<&str> = fields[4].split(',').collect();
        let carried = fields[9..]
            .iter()
            .flat_map(|genotype| genotype.split('|'))
            .filter_map(|allele| allele.parse::<usize>().ok())
            .filter(|&allele| allele > 0 && alternates[allele - 1] != "*")
            .count() as u64;
        *per_class.entry(svtype.to_owned()).or_insert(0) += carried;
    }
    per_class
}

/// **Los estructurales de los fundadores cuentan por clase** (V2-SAL-01,
/// hallazgo de la revisión de la entrega 22): `counts.structural.deletions`
/// e `insertions` son los estructurales por copia de cada clase, los de
/// `[structural]` y los heredados de los fundadores, y `founders` cuenta
/// estos aparte. Solo con fundadores, `founders` es la suma de las dos
/// clases; con deleciones sorteadas por copia además, cada clase es la de
/// la verdad (copias que llevan un alternativo que no es `*` en los
/// registros de ese `SVTYPE`). Muere si los heredados no se suman por clase
/// o si `founders` no los cuenta.
#[test]
fn the_founders_structurals_are_counted_by_class() {
    let case = FoundersCase {
        individuals: 10,
        snp_rate: 4e-6,
        seed: 220_507,
        ..small_case()
    };
    let dir = workdir("founders_run_structural_classes");
    let shape = "insertion_fraction = 0.5\nmin_length = 50\nmax_length = 300";
    let config = |extra: &str| with_conversion(&founders_config(&case, extra), 0.0, 1e-6, shape);
    let alone = run_ok(&dir, "alone", &config(""));
    let counts = &scenario(&alone)["counts"]["structural"];
    let truth = structurals_per_copy(&alone);
    let (deletions, insertions) = (truth["DEL"], truth["INS"]);
    assert!(deletions > 5 && insertions > 5, "{truth:?}");
    assert_eq!(counts["deletions"], deletions, "{counts}");
    assert_eq!(counts["insertions"], insertions, "{counts}");
    assert_eq!(counts["founders"], deletions + insertions, "{counts}");
    assert_eq!(counts["listed"], 0, "{counts}");
    let mixed = run_ok(
        &dir,
        "mixed",
        &config("[structural.deletions]\nmean = 0.5\nmin_length = 50\nmax_length = 200\n"),
    );
    let counts = &scenario(&mixed)["counts"]["structural"];
    let truth = structurals_per_copy(&mixed);
    assert_eq!(counts["deletions"], truth["DEL"], "{counts}");
    assert_eq!(counts["insertions"], truth["INS"], "{counts}");
    let founders = counts["founders"].as_u64().unwrap();
    assert!(truth["DEL"] + truth["INS"] > founders + 3, "{counts}");
}

/// **Más de tres alelos con conversión** (V2-MUT-03, menor de la revisión
/// de la entrega 22): el límite de tres cuenta los alelos de tipo SNP, no
/// todos los derivados. Con casi todos los alelos convertidos en *indel*
/// (`snp_rate` de 5·10⁻⁵ del total) y mucha diversidad, hay sitios de
/// msprime con más de tres alelos llevados; ninguno se descarta
/// (`more_than_three_alleles` = 0) y al menos la mitad cae en algún
/// registro de la verdad (los demás los borran del todo las deleciones de
/// otros sitios, que a esta densidad son muchas, y cuentan en
/// `deletion_lost`). Muere si el límite vuelve a contar todos los
/// derivados.
#[test]
fn with_conversion_a_site_with_more_than_three_alleles_is_written() {
    let case = FoundersCase {
        individuals: 10,
        snp_rate: 1e-9,
        sequences: 1,
        length: 3000,
        seed: 220_508,
        ..small_case()
    };
    let dir = workdir("founders_run_more_than_three");
    let out = run_ok(
        &dir,
        "out",
        &with_conversion(&founders_config(&case, ""), 5e-5, 0.0, ""),
    );
    let counts = &scenario(&out)["founders"]["counts"];
    assert_eq!(
        counts["discarded_sites"]["more_than_three_alleles"], 0,
        "{counts}"
    );
    let spans: Vec<(usize, usize)> = records(&out).iter().map(|r| record_span(r)).collect();
    let many: Vec<usize> = carried_alleles(&out.join("trees"))
        .into_iter()
        .filter(|(_, alleles)| alleles.len() > 3)
        .map(|((_, position), _)| position)
        .collect();
    let written = many
        .iter()
        .filter(|position| {
            spans
                .iter()
                .any(|(first, last)| (*first..=*last).contains(*position))
        })
        .count();
    assert!(
        written >= 3 && 2 * written >= many.len(),
        "{written} de {}",
        many.len()
    );
}

/// **Una tasa propia de 0 actúa** (V3-AUT-09): las generaciones de
/// autofecundación no recombinan, y cada secuencia queda homocigota entera o
/// nada, aunque `[founders]` lleve una tasa con la que quedan a medias. Muere
/// si el 0 se toma por «sin la clave».
#[test]
fn a_zero_selfing_recombination_rate_leaves_no_partial_sequences() {
    let case = FoundersCase {
        individuals: 20,
        recombination_rate: 1e-4,
        ..small_case()
    };
    let dir = workdir("founders_run_selfing_zero_rate");
    let config = with_selfing(&founders_config(&case, ""), 0.7);
    let lengths = case.lengths();
    let individuals = |name: &str, config: &str| {
        selfed_individuals(&scenario(&run_ok(&dir, name, config)), &lengths)
    };
    let partial = |individuals: &[SelfedIndividual]| -> usize {
        individuals
            .iter()
            .map(|i| i.partial_sequences(&lengths))
            .sum()
    };
    assert!(partial(&individuals("without", &config)) > 0);
    let zero = individuals("zero", &with_selfing_recombination(&config, 0.0));
    assert_eq!(partial(&zero), 0);
    assert!(zero.iter().any(|i| !i.runs.is_empty()));
}
