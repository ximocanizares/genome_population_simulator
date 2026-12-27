//! El ayudante de Python, lanzado de verdad (V2-AYU-01 a V2-AYU-05,
//! V2-FUN-02 a V2-FUN-05, V2-MUT-01, V2-LOT-01, V2-LOT-02, V2-SAL-02).
//!
//! Estas pruebas necesitan uv (versión 0.9.30 o posterior) en el camino de
//! búsqueda y, la primera vez, red para que descargue el entorno fijado. Si
//! falta, **fallan**: no se saltan (sección 12 de la especificación de la
//! versión 2). El juez que lee los `.trees` es un guion mínimo propio, no el
//! ayudante.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use genome_population_simulator::helper::{
    DemeSample, FounderSequence, FoundersReader, HELPER_SOURCE, HelperRequest, Interpreter,
    RateSegments, SequenceRequest, msprime_seeds, resolve_python, run_helper,
};
use genome_population_simulator::rng::RootSeed;

const SEED: &str = "5eed00000000000000000000000000000000000000000000000000000000f001";

const MODEL: &str = "\
time_units: generations
demes:
  - name: pop
    epochs:
      - start_size: 1000
";

/// Directorio vacío y propio de una prueba.
fn workdir(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("founders_helper")
        .join(name);
    if dir.exists() {
        fs::remove_dir_all(&dir).unwrap();
    }
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// uv del camino de búsqueda, con el directorio estable de las pruebas.
fn uv() -> Interpreter {
    Interpreter::Uv {
        executable: PathBuf::from("uv"),
        cache_dir: Path::new(env!("CARGO_TARGET_TMPDIR")).join("gps-python-cache"),
    }
}

fn root() -> RootSeed {
    RootSeed::parse(SEED).unwrap()
}

fn sequence(id: &str, length: u64, trees: Option<PathBuf>) -> SequenceRequest {
    SequenceRequest {
        id: id.to_string(),
        length,
        seeds: msprime_seeds(root(), id),
        trees,
        recombination_map: None,
    }
}

fn request(ploidy: u8, individuals: u64, sequences: Vec<SequenceRequest>) -> HelperRequest {
    HelperRequest {
        model: MODEL.to_string(),
        ploidy,
        samples: vec![DemeSample {
            deme: "pop".to_string(),
            individuals,
        }],
        mutation_rate: 1e-5,
        recombination_rate: Some(1e-6),
        sequences,
    }
}

/// Ejecuta el ayudante y lee todas las secuencias de su binario.
fn run_and_read(request: &HelperRequest, dir: &Path) -> (Vec<FounderSequence>, Vec<u8>) {
    let run = run_helper(request, &uv(), dir).unwrap_or_else(|error| panic!("{error}"));
    let mut reader = FoundersReader::open(&run.output, request).unwrap();
    let versions = reader.versions().clone();
    assert_eq!(
        (
            versions.python.as_str(),
            versions.msprime.as_str(),
            versions.tskit.as_str(),
            versions.demes.as_str(),
            versions.numpy.as_str()
        ),
        ("3.13.12", "1.4.5", "1.0.4", "0.2.3", "2.5.5")
    );
    let mut sequences = Vec::new();
    while let Some(sequence) = reader.next_sequence().unwrap() {
        sequences.push(sequence);
    }
    (sequences, fs::read(&run.output).unwrap())
}

const JUDGE: &str = r#"
import json, sys
import tskit
ts = tskit.load(sys.argv[1])
column = {int(node): index for index, node in enumerate(ts.samples())}
order = [column[int(node)] for individual in ts.individuals() for node in individual.nodes]
sites = []
for variant in ts.variants():
    genotypes = variant.genotypes
    sites.append([int(variant.site.position), [int(genotypes[c]) for c in order]])
print(json.dumps({
    "ploidies": sorted({len(individual.nodes) for individual in ts.individuals()}),
    "sites": sites,
}))
"#;

/// Lo que el juez lee de un `.trees`: las ploidías de sus individuos y, por
/// sitio, la posición de tskit y el índice de alelo de tskit de cada copia,
/// en el orden individuo a individuo.
fn judge(trees: &Path, dir: &Path) -> (Vec<u64>, Vec<(u64, Vec<u32>)>) {
    let python = resolve_python(&uv()).unwrap();
    let script = dir.join("judge.py");
    fs::write(&script, JUDGE).unwrap();
    let output = Command::new(python)
        .arg("-I")
        .arg(&script)
        .arg(trees)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let json: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    let ploidies = json["ploidies"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_u64().unwrap())
        .collect();
    let sites = json["sites"]
        .as_array()
        .unwrap()
        .iter()
        .map(|site| {
            let alleles = site[1]
                .as_array()
                .unwrap()
                .iter()
                .map(|value| u32::try_from(value.as_u64().unwrap()).unwrap())
                .collect();
            (site[0].as_u64().unwrap(), alleles)
        })
        .collect();
    (ploidies, sites)
}

/// Compara una secuencia del binario con su `.trees`: los mismos sitios con
/// algún derivado llevado, la base de gps es la posición de tskit más uno, y
/// cada copia lleva el alelo que dice tskit, numerado de nuevo por orden de
/// tskit entre los llevados.
fn assert_matches_trees(sequence: &FounderSequence, trees: &[(u64, Vec<u32>)], copies: usize) {
    let mut expected = Vec::new();
    for (position, alleles) in trees {
        let mut carried: Vec<u32> = alleles.iter().copied().filter(|a| *a != 0).collect();
        carried.sort_unstable();
        carried.dedup();
        if carried.is_empty() {
            continue;
        }
        let renumbered: Vec<u32> = alleles
            .iter()
            .map(|allele| match carried.binary_search(allele) {
                Ok(rank) => u32::try_from(rank).unwrap() + 1,
                Err(_) => 0,
            })
            .collect();
        expected.push((position + 1, carried.len(), renumbered));
    }
    assert_eq!(sequence.msprime_sites, trees.len() as u64);
    assert_eq!(sequence.sites.len(), expected.len());
    assert!(!expected.is_empty(), "the fixture must have sites");
    for (site, (position, derived, alleles)) in sequence.sites.iter().zip(&expected) {
        assert_eq!(site.position, *position, "gps base = tskit position + 1");
        assert_eq!(site.derived as usize, *derived, "at {position}");
        let found: Vec<u32> = (0..copies).map(|copy| site.allele(copy)).collect();
        assert_eq!(&found, alleles, "alleles at {position}");
    }
}

fn round_trip(ploidy: u8, name: &str) -> Vec<FounderSequence> {
    round_trip_at(ploidy, 1e-5, 3000, name)
}

fn round_trip_at(ploidy: u8, rate: f64, length: u64, name: &str) -> Vec<FounderSequence> {
    let dir = workdir(name);
    let trees = dir.join("chr1.trees");
    let mut request = request(
        ploidy,
        6,
        vec![
            sequence("chr1", length, Some(trees.clone())),
            sequence("chr2", 800, None),
        ],
    );
    request.mutation_rate = rate;
    let (sequences, _) = run_and_read(&request, &dir);
    assert_eq!(sequences.len(), 2);
    assert_eq!((sequences[0].length, sequences[1].length), (length, 800));
    assert!(!dir.join("chr2.trees").exists());
    let (ploidies, sites) = judge(&trees, &dir);
    assert_eq!(ploidies, [u64::from(ploidy)]);
    let copies = 6 * usize::from(ploidy);
    assert_matches_trees(&sequences[0], &sites, copies);
    sequences
}

/// Ida y vuelta con ploidía 2: el binario dice lo mismo que el `.trees`, con
/// la posición `p` de msprime en la base `p + 1` (V2-FUN-04) y la copia `k`
/// de cada individuo en su sitio (V2-FUN-05).
#[test]
fn a_diploid_round_trip_matches_the_trees() {
    round_trip(2, "diploid");
}

/// Lo mismo con ploidía 1: cada individuo, una copia.
#[test]
fn a_haploid_round_trip_matches_the_trees() {
    round_trip(1, "haploid");
}

/// Fixture saturado: con una tasa de mutación altísima casi todos los sitios
/// tienen varias mutaciones, así que hay sitios de varios derivados (un
/// byte por copia) y derivados que no lleva ninguna copia (V2-MUT-04), que
/// el ayudante no escribe y numera de nuevo. Con la tasa normal no aparecen.
#[test]
fn a_saturated_round_trip_renumbers_the_carried_alleles() {
    let sequences = round_trip_at(2, 1e-3, 300, "saturated");
    let first = &sequences[0];
    assert!(
        first.uncarried_alleles > 0,
        "the fixture must have uncarried alleles"
    );
    assert!(
        first.sites.iter().any(|site| site.derived >= 2),
        "the fixture must have multiallelic sites"
    );
}

/// Misma petición, mismos bytes; otra semilla raíz, otros fundadores
/// (V2-LOT-01).
#[test]
fn the_same_seeds_give_the_same_bytes() {
    let make = |root: RootSeed| {
        request(
            2,
            5,
            vec![SequenceRequest {
                id: "chr1".to_string(),
                length: 2000,
                seeds: msprime_seeds(root, "chr1"),
                trees: None,
                recombination_map: None,
            }],
        )
    };
    let (_, first) = run_and_read(&make(root()), &workdir("same_a"));
    let (_, second) = run_and_read(&make(root()), &workdir("same_b"));
    assert_eq!(first, second);
    let other = RootSeed::parse(&"ab".repeat(32)).unwrap();
    let (_, third) = run_and_read(&make(other), &workdir("same_c"));
    assert_ne!(first, third);
}

/// Añadir una secuencia entre otras dos no cambia lo que sale en ellas
/// (V2-LOT-02).
#[test]
fn adding_a_sequence_does_not_change_the_others() {
    let two = request(
        2,
        5,
        vec![sequence("chr1", 2000, None), sequence("chr2", 1500, None)],
    );
    let three = request(
        2,
        5,
        vec![
            sequence("chr1", 2000, None),
            sequence("chr1b", 1000, None),
            sequence("chr2", 1500, None),
        ],
    );
    let (before, _) = run_and_read(&two, &workdir("add_two"));
    let (after, _) = run_and_read(&three, &workdir("add_three"));
    assert!(!before[0].sites.is_empty() && !before[1].sites.is_empty());
    assert_eq!(before[0].sites, after[0].sites);
    assert_eq!(before[1].sites, after[2].sites);
    assert_eq!(before[1].msprime_sites, after[2].msprime_sites);
}

fn failure(model: &str, deme: &str, name: &str) -> String {
    let mut request = request(2, 3, vec![sequence("chr1", 500, None)]);
    request.model = model.to_string();
    request.samples[0].deme = deme.to_string();
    let dir = workdir(name);
    run_helper(&request, &uv(), &dir).unwrap_err()
}

/// Un modelo demes inválido: el error de gps repite lo que demes escribió
/// en `stderr` (V2-FUN-02, V2-AYU-05).
#[test]
fn an_invalid_demes_model_reports_the_message_of_demes() {
    let model = MODEL.replace("start_size: 1000", "start_size: -5");
    let error = failure(&model, "pop", "invalid_model");
    assert!(error.contains("el modelo demes no es válido"), "{error}");
    assert!(error.contains("deme pop: epoch[0]"), "{error}");
}

/// `selfing_rate` en el modelo es un error que remite a `[founders] selfing`.
#[test]
fn selfing_rate_in_the_model_is_an_error() {
    let model = format!("{MODEL}        selfing_rate: 0.5\n");
    let error = failure(&model, "pop", "selfing_rate");
    assert!(error.contains("selfing_rate"), "{error}");
    assert!(error.contains("clave selfing de [founders]"), "{error}");
}

/// Un deme que no está en el modelo, o que no llega al presente, no se
/// muestrea (V2-FUN-03).
#[test]
fn a_deme_missing_or_not_present_is_an_error() {
    let error = failure(MODEL, "other", "missing_deme");
    assert!(
        error.contains("«other» no es un deme del modelo"),
        "{error}"
    );
    let model = "\
time_units: generations
demes:
  - name: anc
    epochs:
      - start_size: 100
        end_time: 50
  - name: pop
    ancestors: [anc]
    epochs:
      - start_size: 100
";
    let error = failure(model, "anc", "past_deme");
    assert!(error.contains("«anc» no existe en el presente"), "{error}");
}

/// Un binario real truncado en cualquier punto es un error del lector.
#[test]
fn a_truncated_binary_is_an_error() {
    let dir = workdir("truncated");
    let request = request(
        2,
        4,
        vec![sequence("chr1", 2000, None), sequence("chr2", 500, None)],
    );
    let run = run_helper(&request, &uv(), &dir).unwrap();
    let bytes = fs::read(&run.output).unwrap();
    let cut_path = dir.join("cut.bin");
    for cut in [
        0,
        20,
        bytes.len() / 3,
        bytes.len() / 2,
        bytes.len() - 9,
        bytes.len() - 1,
    ] {
        fs::write(&cut_path, &bytes[..cut]).unwrap();
        let result = FoundersReader::open(&cut_path, &request).and_then(|mut reader| {
            while reader.next_sequence()?.is_some() {}
            Ok(())
        });
        let error = result.unwrap_err();
        assert!(error.contains("truncado"), "cut {cut}: {error}");
    }
}

/// Un intérprete falso: un guion de `sh` ejecutable.
///
/// Lo escribe otro proceso (`install`), no este: si el descriptor de
/// escritura fuera de este proceso, un hijo que otra prueba lanza a la vez
/// lo heredaría hasta su `exec`, y ejecutar el guion en ese intervalo falla
/// con `ETXTBSY` («Text file busy»). Pasaba en una de cada dos o tres
/// ejecuciones de este fichero.
fn fake_interpreter(dir: &Path, name: &str, body: &str) -> Interpreter {
    let path = dir.join(name);
    let source = dir.join(format!("{name}.source"));
    fs::write(&source, format!("#!/bin/sh\n{body}\n")).unwrap();
    let status = Command::new("install")
        .arg("-m")
        .arg("755")
        .arg(&source)
        .arg(&path)
        .status()
        .unwrap();
    assert!(status.success(), "install {}", path.display());
    Interpreter::Python(path)
}

/// V2-AYU-05: el error lleva el `stderr` del ayudante; si sale o muere sin
/// mensaje, el error lo dice.
#[test]
fn a_failing_helper_reports_its_stderr_or_its_silence() {
    let dir = workdir("failing");
    let request = request(2, 3, vec![sequence("chr1", 500, None)]);
    let loud = fake_interpreter(&dir, "loud", "echo 'algo se rompió' >&2; exit 3");
    let error = run_helper(&request, &loud, &dir).unwrap_err();
    assert!(
        error.contains("código 3") && error.contains("algo se rompió"),
        "{error}"
    );
    let quiet = fake_interpreter(&dir, "quiet", "exit 4");
    let error = run_helper(&request, &quiet, &dir).unwrap_err();
    assert!(error.contains("código 4 sin mensaje"), "{error}");
    let killed = fake_interpreter(&dir, "killed", "kill -9 $$");
    let error = run_helper(&request, &killed, &dir).unwrap_err();
    assert!(error.contains("señal 9 sin mensaje"), "{error}");
    assert!(error.contains("falta de memoria"), "{error}");
}

/// V2-AYU-03: el ayudante se lanza con `-I`, su guion y su petición, desde
/// el directorio de trabajo.
#[test]
fn the_helper_runs_isolated_from_the_work_dir() {
    let dir = workdir("isolated");
    let request = request(2, 3, vec![sequence("chr1", 500, None)]);
    let echo = fake_interpreter(&dir, "echo", "echo \"args: $*\" >&2; pwd >&2; exit 1");
    let error = run_helper(&request, &echo, &dir).unwrap_err();
    assert!(
        error.contains("args: -I founders_helper.py request.json"),
        "{error}"
    );
    let here = fs::canonicalize(&dir).unwrap();
    assert!(error.contains(&here.display().to_string()), "{error}");
    assert!(dir.join("founders_helper.py").is_file() && dir.join("request.json").is_file());
}

/// Sin uv, o con uno anterior al mínimo, el error dice cómo seguir
/// (V2-AYU-01).
#[test]
fn a_missing_or_old_uv_is_an_error_that_says_what_to_do() {
    let dir = workdir("old_uv");
    let request = request(2, 3, vec![sequence("chr1", 500, None)]);
    let missing = Interpreter::Uv {
        executable: dir.join("no-such-uv"),
        cache_dir: dir.join("cache"),
    };
    let error = run_helper(&request, &missing, &dir).unwrap_err();
    assert!(
        error.contains("no se encontró uv") && error.contains("clave python"),
        "{error}"
    );
    let Interpreter::Python(old) = fake_interpreter(&dir, "uv", "echo 'uv 0.9.29'") else {
        unreachable!()
    };
    let old = Interpreter::Uv {
        executable: old,
        cache_dir: dir.join("cache"),
    };
    let error = run_helper(&request, &old, &dir).unwrap_err();
    assert!(
        error.contains("uv 0.9.29 es anterior a la versión mínima"),
        "{error}"
    );
    assert!(error.contains("0.9.30"), "{error}");
}

/// Con la clave `python` (V2-AYU-02): un paquete ausente es un error, y
/// uno con otra versión se avisa en `stderr`, que gps recibe, y se sigue.
/// El intérprete es el del entorno de uv, envuelto: sin `site` (`-S`) no
/// ve sus paquetes; con un `numpy-9.9.9.dist-info` falso delante en la
/// búsqueda, `importlib.metadata` lee esa versión pero se importa el numpy
/// de verdad.
#[test]
fn with_the_python_key_a_missing_package_fails_and_another_version_warns() {
    let dir = workdir("python_key");
    let request = request(2, 3, vec![sequence("chr1", 500, None)]);
    let python = resolve_python(&uv()).unwrap();
    let python = python.display();
    let bare = fake_interpreter(&dir, "bare", &format!("shift\nexec {python} -I -S \"$@\""));
    let error = run_helper(&request, &bare, &dir).unwrap_err();
    assert!(error.contains("falta el paquete msprime"), "{error}");

    let fake = dir.join("fake-site");
    fs::create_dir_all(fake.join("numpy-9.9.9.dist-info")).unwrap();
    fs::write(
        fake.join("numpy-9.9.9.dist-info/METADATA"),
        "Metadata-Version: 2.1\nName: numpy\nVersion: 9.9.9\n",
    )
    .unwrap();
    let launcher = format!(
        "import runpy, sys; sys.path.insert(0, '{}'); sys.argv = sys.argv[1:]; \
         runpy.run_path(sys.argv[0], run_name='__main__')",
        fake.display()
    );
    let shifted = fake_interpreter(
        &dir,
        "shifted",
        &format!("shift\nexec {python} -I -c \"{launcher}\" \"$@\""),
    );
    let run = run_helper(&request, &shifted, &dir).unwrap_or_else(|error| panic!("{error}"));
    assert!(
        run.stderr
            .contains("aviso: numpy 9.9.9 en vez de la versión fijada 2.5.5"),
        "{}",
        run.stderr
    );
    let mut reader = FoundersReader::open(&run.output, &request).unwrap();
    assert_eq!(reader.versions().numpy, "9.9.9");
    assert!(reader.next_sequence().unwrap().is_some());
}

/// Los puntos de corte de un `.trees` (los cambios de árbol, sin 0 ni el
/// final), leídos con tskit por un guion mínimo propio.
fn breakpoints(trees: &Path, dir: &Path) -> Vec<u64> {
    let python = resolve_python(&uv()).unwrap();
    let script = dir.join("breakpoints.py");
    fs::write(
        &script,
        "import sys, tskit\n\
         ts = tskit.load(sys.argv[1])\n\
         print(' '.join(str(int(b)) for b in ts.breakpoints() if 0 < b < ts.sequence_length))\n",
    )
    .unwrap();
    let output = Command::new(python)
        .arg("-I")
        .arg(&script)
        .arg(trees)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout)
        .unwrap()
        .split_whitespace()
        .map(|b| b.parse().unwrap())
        .collect()
}

/// **El mapa llega a msprime en su sitio** (V2-REC-02, V2-AYU-04): con los
/// tramos [0, 1000) a 10⁻⁵, [1000, 2000) a 0 y [2000, 3000) a 10⁻⁵ en una
/// secuencia de 3000 bases, ningún árbol cambia dentro del tramo de tasa 0
/// y sí en los otros dos (unos 160 cortes esperados en cada uno con N =
/// 1000 y 12 copias). El último tramo vale hasta el final de la secuencia:
/// muere si el ayudante no lo prolonga (por ejemplo, con tasa 0 tras la
/// última posición) o si las posiciones se desplazan. msprime admite los
/// tramos de tasa 0.
#[test]
fn a_map_puts_its_segments_on_the_genome() {
    let dir = workdir("map_segments");
    let trees = dir.join("chr1.trees");
    let mut request = request(2, 6, vec![sequence("chr1", 3000, Some(trees.clone()))]);
    request.recombination_rate = None;
    request.sequences[0].recombination_map = Some(RateSegments {
        positions: vec![0, 1000, 2000],
        rates: vec![1e-5, 0.0, 1e-5],
    });
    let (sequences, _) = run_and_read(&request, &dir);
    assert!(!sequences[0].sites.is_empty());
    let cuts = breakpoints(&trees, &dir);
    let inside = cuts.iter().filter(|&&b| 1000 < b && b < 2000).count();
    let first = cuts.iter().filter(|&&b| b < 1000).count();
    let last = cuts.iter().filter(|&&b| b > 2000).count();
    assert_eq!(inside, 0, "{cuts:?}");
    assert!(first >= 30 && last >= 30, "{first} {last}: {cuts:?}");
}

/// Una petición escrita a mano con la recombinación de dos formas, o con un
/// mapa mal formado, es un error del ayudante (código 2) que lo dice, antes
/// de simular (sección 2 del formato). gps no las escribe nunca: esta prueba
/// es la del contrato del ayudante.
#[test]
fn a_malformed_recombination_in_the_request_is_refused_by_the_helper() {
    let dir = workdir("malformed_map");
    fs::write(dir.join("founders_helper.py"), HELPER_SOURCE).unwrap();
    let python = resolve_python(&uv()).unwrap();
    let base = serde_json::json!({
        "format": 2,
        "model": MODEL,
        "ploidy": 2,
        "samples": [{"deme": "pop", "individuals": 2}],
        "mutation_rate": 1e-5,
        "recombination_rate": null,
        "sequences": [{
            "id": "chr1",
            "length": 100,
            "ancestry_seed": 1,
            "mutation_seed": 2,
            "trees": null,
            "recombination_map": {"positions": [0, 50], "rates": [1e-8, 0.0]},
        }],
        "output": "out.bin",
    });
    let map = |value: serde_json::Value| {
        let mut request = base.clone();
        request["sequences"][0]["recombination_map"] = value;
        request
    };
    let mut both = base.clone();
    both["recombination_rate"] = serde_json::json!(1e-8);
    let mut missing = base.clone();
    missing["sequences"][0]
        .as_object_mut()
        .unwrap()
        .remove("recombination_map");
    let mut old = base.clone();
    old["format"] = serde_json::json!(1);
    let cases = [
        (
            both,
            "recombination_map debe ser null con recombination_rate",
        ),
        (
            map(serde_json::Value::Null),
            "no puede ser null sin recombination_rate",
        ),
        (missing, "falta sequences.recombination_map"),
        (old, "formato 1, se esperaba 2"),
        (
            map(serde_json::json!({"positions": [0], "rates": [0.0], "end": 9})),
            "clave desconocida sequences.recombination_map.end",
        ),
        (
            map(serde_json::json!({"positions": [0]})),
            "falta sequences.recombination_map.rates",
        ),
        (
            map(serde_json::json!({"positions": [], "rates": []})),
            "positions está vacía",
        ),
        (
            map(serde_json::json!({"positions": [0, 50], "rates": [0.0]})),
            "rates tiene 1 tasas y positions 2 posiciones",
        ),
        (
            map(serde_json::json!({"positions": [10, 50], "rates": [0.0, 0.0]})),
            "positions debe empezar en 0",
        ),
        (
            map(serde_json::json!({"positions": [0, 50, 50], "rates": [0.0, 0.0, 0.0]})),
            "positions debe crecer estrictamente",
        ),
        (
            map(serde_json::json!({"positions": [0, 100], "rates": [0.0, 0.0]})),
            "positions llega a 100, no menor que la longitud 100",
        ),
        (
            map(serde_json::json!({"positions": [0, true], "rates": [0.0, 0.0]})),
            "positions debe tener enteros",
        ),
        (
            map(serde_json::json!({"positions": [0, 1.5], "rates": [0.0, 0.0]})),
            "positions debe tener enteros",
        ),
        (
            map(serde_json::json!({"positions": [0], "rates": ["1e-8"]})),
            "rates debe tener números",
        ),
        (
            map(serde_json::json!({"positions": [0], "rates": [-1e-8]})),
            "rates tiene la tasa -1e-08",
        ),
        (
            // Se cambia por `Infinity`, que JSON no tiene y Python lee.
            map(serde_json::json!({"positions": [0], "rates": [12345.5]})),
            "rates tiene la tasa inf",
        ),
    ];
    for (request, expected) in cases {
        let text = request.to_string().replace("12345.5", "Infinity");
        fs::write(dir.join("request.json"), text).unwrap();
        let output = Command::new(&python)
            .arg("-I")
            .arg("founders_helper.py")
            .arg("request.json")
            .current_dir(&dir)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(2), "{expected}: {stderr}");
        assert!(
            stderr.contains("petición inválida") && stderr.contains(expected),
            "{expected}: {stderr}"
        );
        assert!(!dir.join("out.bin").exists(), "{expected}");
    }
    // La petición de partida es válida: el ayudante la simula.
    fs::write(dir.join("request.json"), base.to_string()).unwrap();
    let output = Command::new(&python)
        .arg("-I")
        .arg("founders_helper.py")
        .arg("request.json")
        .current_dir(&dir)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(dir.join("out.bin").is_file());
}
