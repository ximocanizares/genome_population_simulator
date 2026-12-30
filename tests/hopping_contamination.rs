//! Salto de índice y contaminación entre individuos (entrega 7c,
//! F1-LEC-09), de punta a punta: identidad sin ellos, bytes idénticos con 1
//! y 8 hilos, conservación de las parejas, reglas (nunca al propio
//! individuo, solo de la misma población, sin cadenas), recuentos de
//! `scenario.json` frente a los ficheros y ficheros BGZF válidos.
//!
//! El juez de cada prueba es la salida **sin** los fenómenos, con la misma
//! semilla: las parejas no cambian al activarlos (salen de sus propios
//! flujos de azar), solo de fichero.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use common::{SEED, frozen_tree, gps, read_gz, run_ok, tree, workdir};
use genome_population_simulator::exchange::Exchange;
use genome_population_simulator::rng::RootSeed;

/// FNV-1a de 64 bits: una huella sin dependencias para congelar salidas.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
        (hash ^ u64::from(*byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

fn scenario_json(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

/// Escribe `config` en `dir/<name>.toml`, lo ejecuta en `dir/<name>` y
/// devuelve la salida.
fn run_named(dir: &Path, name: &str, config: &str, threads: usize) -> PathBuf {
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, format!("seed = \"{SEED}\"\n{config}")).unwrap();
    let out = dir.join(name);
    run_ok(&path, &out, threads);
    out
}

/// Dos poblaciones (4 y 3 individuos), microsatélites con tartamudeo a tasa
/// alta, PCR (con tartamudeo clonal) y quimeras: 300 parejas por individuo.
const SCENARIO: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 12000 }, { id = "chr2", length = 3000 }]
[snvs]
snps = 120
indels = 20
[[populations]]
id = "A"
size = 4
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[[populations]]
id = "B"
size = 3
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "AG"
per_mb = 1000
mean_extra_copies = 4.0
[[microsatellites.planted]]
motif = "A"
per_mb = 1000
mean_extra_copies = 3.0
[reads]
coverage = 6
[reads.stutter]
step_weights = [0.05, 0.15, 0.6, 0.2]
rates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]
[reads.pcr]
duplicate_fraction = 0.3
cycles = 12
efficiency = 0.8
[reads.chimeras]
rate = 0.05
[output]
haplotypes = true
"#;

/// Los individuos de [`SCENARIO`], en el orden de las columnas, con su
/// población.
const INDIVIDUALS: &[(&str, &str)] = &[
    ("A_1", "A"),
    ("A_2", "A"),
    ("A_3", "A"),
    ("A_4", "A"),
    ("B_1", "B"),
    ("B_2", "B"),
    ("B_3", "B"),
];

fn with(extra: &str) -> String {
    SCENARIO.replace("[output]", &format!("{extra}[output]"))
}

const HOP: &str = "[reads.index_hopping]\nrate = 0.2\n";
const CONTAMINATION: &str = "[reads.contamination]\nmin = 0.1\nmax = 0.3\n";

/// Las huellas FNV-1a de **todas** las salidas de [`SCENARIO`], tomadas con
/// el programa de la entrega 7b (commit `a3e26ca`, binario de publicación)
/// el 12/11/2026.
const ENTREGA_7B_DIGESTS: &[(&str, u64)] = &[
    ("haplotypes/A_1.fa", 0x47f9_89f0_a126_9854),
    ("haplotypes/A_2.fa", 0x8dd3_ff23_f87c_2c8a),
    ("haplotypes/A_3.fa", 0xac77_1c95_2570_de98),
    ("haplotypes/A_4.fa", 0xd415_2538_9aaa_e3c5),
    ("haplotypes/B_1.fa", 0x3c7d_3f3e_77a9_0a50),
    ("haplotypes/B_2.fa", 0x9f48_3b1e_b1ee_aba0),
    ("haplotypes/B_3.fa", 0x6c77_b888_c6e6_a952),
    ("reads/A_1_R1.fastq.gz", 0xddac_db6f_b1a6_8cd3),
    ("reads/A_1_R2.fastq.gz", 0x795f_5543_5009_518f),
    ("reads/A_2_R1.fastq.gz", 0x99bd_bc07_133c_55d2),
    ("reads/A_2_R2.fastq.gz", 0x342b_7c26_34b8_3566),
    ("reads/A_3_R1.fastq.gz", 0x8462_4808_4174_f2d2),
    ("reads/A_3_R2.fastq.gz", 0x9d90_71e7_b46c_d70f),
    ("reads/A_4_R1.fastq.gz", 0x62df_e49b_c083_6c75),
    ("reads/A_4_R2.fastq.gz", 0x40d6_630e_828b_79a5),
    ("reads/B_1_R1.fastq.gz", 0xd977_d2ea_5a83_c644),
    ("reads/B_1_R2.fastq.gz", 0x5859_66dd_625e_d28f),
    ("reads/B_2_R1.fastq.gz", 0x2365_9086_83aa_446d),
    ("reads/B_2_R2.fastq.gz", 0x7542_5a2d_0581_6183),
    ("reads/B_3_R1.fastq.gz", 0xdba9_6191_b352_6761),
    ("reads/B_3_R2.fastq.gz", 0x0ef4_c918_c2c6_c12c),
    ("reference.fa", 0x8628_a8f6_5db5_7941),
    // Rehecha el 05/12/2026 con la versión 0.7.0 (entrega 14, petición 13):
    // solo cambia el primer texto de
    // `parameters.microsatellites.slippage_limitations`; con el texto de
    // antes y la versión 0.7.0, la huella de antes pasa.
    ("scenario.json", 0x9374_82ee_de13_8d1f),
    ("truth.vcf.gz", 0xc907_11d0_9003_cd40),
    // Rehecha el 24/12/2026 con la versión 2.0.0-alfa.1 (entrega 19): solo
    // cambia el índice, por la longitud de la versión en la cabecera; el
    // mismo árbol con la versión 1.0.0 da la huella de antes.
    // Rehecha el 28/12/2026 con la 2.0.0-alfa.5 (entrega 23): solo cambia el
    // índice, por la versión de la cabecera; con la versión aún en alfa.4,
    // la huella de antes pasa.
    // Rehecha el 28/12/2026 con la 2.0.0 (entrega 24), por la misma causa:
    // solo cambia el índice.
    // Rehecha el 30/12/2026 con la 3.0.0-alfa.1 (entrega 26), por la misma
    // causa: solo cambia el índice. Con el código de la entrega 26 y la
    // versión aún en 2.0.2, la huella de antes pasa.
    ("truth.vcf.gz.tbi", 0x2051_1da0_43d6_d16d),
];

/// Una pareja tal como sale en los ficheros: los cuatro renglones de R1 y
/// los de R2.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Pair {
    r1: String,
    r2: String,
}

impl Pair {
    fn name(&self) -> &str {
        self.r1.lines().next().unwrap().strip_prefix('@').unwrap()
    }

    fn field(&self, index: usize) -> &str {
        self.name().split(':').nth(index).unwrap()
    }

    /// El individuo de su nombre: su donante.
    fn individual(&self) -> &str {
        self.field(0)
    }

    fn number(&self) -> u64 {
        self.field(7).parse().unwrap()
    }
}

fn records(text: &str) -> Vec<String> {
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len() % 4, 0);
    lines.chunks(4).map(|chunk| chunk.join("\n")).collect()
}

/// Las parejas del fichero de `id`, en orden.
fn pairs(out: &Path, id: &str) -> Vec<Pair> {
    let reads = out.join("reads");
    let r1 = records(&read_gz(&reads.join(format!("{id}_R1.fastq.gz"))));
    let r2 = records(&read_gz(&reads.join(format!("{id}_R2.fastq.gz"))));
    assert_eq!(r1.len(), r2.len(), "{id}");
    r1.into_iter()
        .zip(r2)
        .map(|(r1, r2)| {
            assert_eq!(r1.lines().next(), r2.lines().next(), "compañeras");
            Pair { r1, r2 }
        })
        .collect()
}

/// Las parejas de cada individuo, por individuo.
fn all_pairs(out: &Path) -> BTreeMap<&'static str, Vec<Pair>> {
    INDIVIDUALS
        .iter()
        .map(|(id, _)| (*id, pairs(out, id)))
        .collect()
}

fn column(id: &str) -> usize {
    INDIVIDUALS.iter().position(|(i, _)| *i == id).unwrap()
}

fn population(id: &str) -> &'static str {
    INDIVIDUALS[column(id)].1
}

/// Comprueba que `sub` es una subsecuencia de `all`, en orden.
fn is_subsequence(sub: &[Pair], all: &[Pair]) -> bool {
    let mut rest = all.iter();
    sub.iter().all(|pair| rest.any(|other| other == pair))
}

/// **El fichero de un individuo con salto o contaminación**: primero sus
/// parejas que se quedan, una subsecuencia en orden de las que escribe sin
/// los fenómenos, y después las recibidas, que nunca son suyas, en orden de
/// donante y, dentro de cada donante, de pareja. Devuelve cuántas se quedan.
fn check_layout(id: &str, file: &[Pair], plain: &[Pair]) -> usize {
    let kept = file.iter().take_while(|p| p.individual() == id).count();
    assert!(is_subsequence(&file[..kept], plain), "{id}: propias");
    let received = &file[kept..];
    assert!(
        received.iter().all(|p| p.individual() != id),
        "{id}: una propia entre las recibidas"
    );
    let order: Vec<(usize, u64)> = received
        .iter()
        .map(|p| (column(p.individual()), p.number()))
        .collect();
    assert!(
        order.windows(2).all(|w| w[0] <= w[1]),
        "{id}: recibidas fuera de orden: {order:?}"
    );
    kept
}

/// Las claves que devuelven la curva fija de calidad de antes de E8b.
const FIXED_QUALITY: &str = "quality_read_sd = 0\nquality_base_sd = 0\n";

/// Una configuración con la curva fija de calidad.
fn fixed_quality(config: &str) -> String {
    let fixed = config.replace("[reads]\n", &format!("[reads]\n{FIXED_QUALITY}"));
    assert_ne!(fixed, config);
    fixed
}

/// Las huellas de una salida, con la versión de `scenario.json`
/// neutralizada ([`common::with_frozen_version`]).
fn digests(out: &Path) -> Vec<(String, u64)> {
    frozen_tree(out)
        .into_iter()
        .map(|(path, bytes)| (path.to_string_lossy().into_owned(), fnv1a(&bytes)))
        .collect()
}

/// **Requisito de identidad.** Sin las dos secciones, con tasa de salto 0 y
/// con `max = 0` en la contaminación, la salida es la de la entrega 7b byte
/// a byte, `scenario.json` incluido (sin claves nuevas ni azar gastado),
/// con PCR, tartamudeo y quimeras. Muere si la tasa 0 o la fracción 0
/// activan algo, o si cambia cualquier cosa de lo anterior (por ejemplo, el
/// orden de escritura de las compañeras).
///
/// **Renovada en E8b** (calidades variables): las huellas congeladas de la
/// entrega 7b se comparan ahora con la curva fija de calidad (las dos
/// desviaciones en 0), que reproduce la salida de antes byte a byte; con
/// las calidades por omisión, que cambian los FASTQ a propósito, las tasas 0
/// deben dar los mismos bytes que sin las secciones, y todo lo que no son
/// lecturas ni `scenario.json` sigue teniendo la huella de la entrega 7b.
///
/// **Renovada al cerrar la función 1** (13/11/2026): con PCR,
/// `scenario.json` gana `individuals[i].clonal_net_steps_written` (decisión
/// del responsable); su huella es la nueva, comprobado que solo cambia esa
/// clave frente al binario de `534c9e8`. Lo demás sigue siendo la huella de
/// antes.
///
/// **Desde la entrega 9** (política de versión, F1-VER-07): la versión se
/// neutraliza a [`common::FROZEN_VERSION`] en `scenario.json` y en la línea
/// `##source` de la verdad ([`common::frozen_tree`]), así que subirla no
/// cambia las huellas; cualquier otra clave, línea o registro, sí. La huella
/// de `truth.vcf.gz` es ahora la de su texto descomprimido, rehecha el
/// 14/11/2026: con el binario de 0.3.0 (commit `ddf7b18`), la verdad
/// comprimida daba la huella congelada de antes y su texto, la de ahora.
///
/// **`scenario.json` renovado en la entrega 9** por el campo nuevo
/// `counts.microsatellites.net_null_copies` (copias nulas con un
/// microsatélite, caso límite 117; decidido por el responsable el
/// 14/11/2026), que sale con 0: comparado con la salida del binario de 0.3.0,
/// es la única clave que cambia (además de `version`, que se neutraliza).
#[test]
fn without_hopping_or_contamination_or_at_zero_the_output_is_that_of_entrega_7b() {
    let dir = workdir("exchange_identity");
    let expected: Vec<(String, u64)> = ENTREGA_7B_DIGESTS
        .iter()
        .map(|(path, digest)| ((*path).to_owned(), *digest))
        .collect();
    let zero_hop = with("[reads.index_hopping]\nrate = 0\n");
    let zero_contamination = with("[reads.contamination]\nmin = 0\nmax = 0\n");
    let both = with("[reads.index_hopping]\nrate = 0\n[reads.contamination]\nmin = 0\nmax = 0\n");
    let configs = [
        ("absent", SCENARIO),
        ("zero_hop", zero_hop.as_str()),
        ("zero_contamination", zero_contamination.as_str()),
        ("zero_both", both.as_str()),
    ];
    for (name, config) in configs {
        let out = run_named(&dir, name, &fixed_quality(config), 2);
        assert_eq!(digests(&out), expected, "{name}");
    }
    let absent = digests(&run_named(&dir, "absent_varying", SCENARIO, 2));
    for (name, config) in &configs[1..] {
        let out = run_named(&dir, &format!("{name}_varying"), config, 2);
        assert_eq!(digests(&out), absent, "{name}");
    }
    let unchanged: Vec<&(String, u64)> = absent
        .iter()
        .filter(|(path, _)| !path.starts_with("reads/") && path != "scenario.json")
        .collect();
    assert_eq!(unchanged.len(), 10);
    for entry in unchanged {
        assert!(expected.contains(entry), "{entry:?}");
    }
    assert!(
        absent
            .iter()
            .filter(|(path, _)| path.starts_with("reads/"))
            .all(|entry| !expected.contains(entry))
    );
}

/// **Caso límite 94: bytes idénticos con 1 y con 8 hilos** con salto,
/// contaminación, PCR y quimeras a la vez; y los dos fenómenos ocurren de
/// verdad. (Entre `gps run` y `gps batch`, `tests/batch.rs`, cuya plantilla
/// los lleva.) **Requisito 6**: cada FASTQ compuesto se lee entero con
/// `gzip -dc` y con el lector de las pruebas, que dan lo mismo, y es un BGZF
/// con un solo bloque de final, el último.
#[test]
fn hopping_and_contamination_give_identical_bytes_with_one_and_eight_threads() {
    let dir = workdir("exchange_threads");
    let config = with(&format!("{HOP}{CONTAMINATION}"));
    let one = run_named(&dir, "one", &config, 1);
    let eight = run_named(&dir, "eight", &config, 8);
    let files = tree(&one);
    assert_eq!(files, tree(&eight));
    assert!(!files.keys().any(|path| path.starts_with(".exchange")));
    let counts = &scenario_json(&one)["counts"];
    assert!(counts["index_hopping"]["hopped_pairs"].as_u64().unwrap() > 100);
    assert!(
        counts["contamination"]["contaminant_pairs"]
            .as_u64()
            .unwrap()
            > 100
    );
    assert!(counts["pcr"]["duplicates"].as_u64().unwrap() > 100);
    assert!(counts["chimeras"]["chimeric_pairs"].as_u64().unwrap() > 50);

    const EOF: [u8; 28] = [
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03,
        0, 0, 0, 0, 0, 0, 0, 0, 0,
    ];
    for (id, _) in INDIVIDUALS {
        for mate in ["R1", "R2"] {
            let path = one.join("reads").join(format!("{id}_{mate}.fastq.gz"));
            let bytes = &files[&PathBuf::from("reads").join(format!("{id}_{mate}.fastq.gz"))];
            let at: Vec<usize> = bytes
                .windows(EOF.len())
                .enumerate()
                .filter(|(_, window)| *window == EOF)
                .map(|(at, _)| at)
                .collect();
            assert_eq!(at, [bytes.len() - EOF.len()], "{id} {mate}");
            let gzip = Command::new("gzip").arg("-dc").arg(&path).output().unwrap();
            assert!(gzip.status.success(), "{id} {mate}");
            let text = read_gz(&path);
            assert_eq!(String::from_utf8(gzip.stdout).unwrap(), text, "{id} {mate}");
            assert!(text.lines().count() > 1000, "{id} {mate}");
        }
    }
}

/// **Conservación con salto** (casos límite 91, 92 y 95), contra la salida
/// sin salto con la misma semilla: la suma de parejas de todos los ficheros
/// es la de sin salto; cada pareja está exactamente una vez en algún
/// fichero, con el mismo nombre, las mismas bases y las mismas calidades
/// (el multiconjunto de todas las parejas no cambia); las que se quedan son
/// las de siempre, en su orden, y las que llegan, en orden de donante; el
/// salto nunca va al propio individuo. Con PCR, hay familias repartidas
/// entre ficheros (el campo de familia es el del donante), y hay quimeras
/// que saltan con sus dos orígenes en el nombre. Los recuentos de
/// `scenario.json` son los de los ficheros, y la fracción realizada queda a
/// menos de cuatro desviaciones de la tasa.
#[test]
fn hopping_conserves_every_pair_and_moves_it_unchanged() {
    let dir = workdir("exchange_hop");
    let plain = all_pairs(&run_named(&dir, "plain", SCENARIO, 2));
    let out = run_named(&dir, "hop", &with(HOP), 2);
    let hopped = all_pairs(&out);
    let document = scenario_json(&out);

    let everything = |files: &BTreeMap<&str, Vec<Pair>>| -> Vec<Pair> {
        let mut all: Vec<Pair> = files.values().flatten().cloned().collect();
        all.sort();
        all
    };
    let before = everything(&plain);
    assert_eq!(before.len(), 7 * 300);
    assert_eq!(everything(&hopped), before);
    let names: BTreeSet<&str> = before.iter().map(Pair::name).collect();
    assert_eq!(names.len(), before.len(), "nombres repetidos sin salto");

    let (mut sent_total, mut candidates) = (0, 0);
    for (column, (id, _)) in INDIVIDUALS.iter().enumerate() {
        let file = &hopped[id];
        let kept = check_layout(id, file, &plain[id]);
        let sent = plain[id].len() - kept;
        let received = file.len() - kept;
        let entry = &document["individuals"][column];
        assert_eq!(entry["id"], *id);
        assert_eq!(entry["read_pairs"], 300);
        assert_eq!(entry["read_pairs_in_file"], file.len() as u64, "{id}");
        assert_eq!(entry["index_hopping"]["sent"], sent as u64, "{id}");
        assert_eq!(entry["index_hopping"]["received"], received as u64, "{id}");
        assert!(entry.get("contamination").is_none());
        sent_total += sent as u64;
        candidates += plain[id].len() as u64;
    }
    let counts = &document["counts"];
    assert_eq!(counts["read_pairs_in_files"], 2100);
    assert_eq!(counts["index_hopping"]["hopped_pairs"], sent_total);
    assert_eq!(counts["index_hopping"]["candidate_pairs"], candidates);
    let (rate, n) = (0.2, candidates as f64);
    assert!((sent_total as f64 - rate * n).abs() < 4.0 * (n * rate * (1.0 - rate)).sqrt());
    assert!(counts.get("contamination").is_none());

    // Familias de PCR repartidas: el campo de familia (el noveno) dice la
    // misma familia del mismo donante en ficheros distintos.
    let mut families: BTreeMap<(String, String), BTreeSet<&str>> = BTreeMap::new();
    for (id, file) in &hopped {
        for pair in file {
            families
                .entry((pair.individual().to_owned(), pair.field(8).to_owned()))
                .or_default()
                .insert(id);
        }
    }
    assert!(families.values().any(|files| files.len() > 1));
    // Una quimera que saltó lleva su campo de segundo trozo.
    assert!(
        hopped
            .iter()
            .flat_map(|(id, file)| file.iter().filter(move |p| p.individual() != *id))
            .any(|p| p.field(9) != "-")
    );
}

/// **Caso límite 90**, con tasa 1: ninguna pareja se queda en su fichero ni
/// vuelve a él (ni salta al propio individuo ni hace cadenas que la
/// devuelvan), cada una está una sola vez y la suma se conserva. Con un
/// solo individuo, el salto es un error de configuración y no deja salida.
#[test]
fn with_rate_one_no_pair_stays_and_none_hops_twice() {
    let dir = workdir("exchange_hop_one");
    let plain = all_pairs(&run_named(&dir, "plain", SCENARIO, 2));
    let out = run_named(&dir, "one", &with("[reads.index_hopping]\nrate = 1\n"), 2);
    let hopped = all_pairs(&out);
    let mut seen = BTreeSet::new();
    for (id, file) in &hopped {
        assert_eq!(check_layout(id, file, &plain[id]), 0, "{id}");
        for pair in file {
            assert!(plain[pair.individual()].contains(pair));
            assert!(
                seen.insert(pair.name().to_owned()),
                "dos veces: {}",
                pair.name()
            );
        }
    }
    assert_eq!(seen.len(), 2100);

    let alone = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 2000 }}]\n\
         [snvs]\nsnps = 5\n[[populations]]\nid = \"A\"\nsize = 1\n\
         frequencies = {{ model = \"uniform\", min = 0.05, max = 0.5 }}\n\
         [reads]\ncoverage = 1\n[reads.index_hopping]\nrate = 0.1\n"
    );
    let config = dir.join("alone.toml");
    fs::write(&config, alone).unwrap();
    let target = dir.join("alone");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        target.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        stderr.contains("[reads.index_hopping]") && stderr.contains("dos individuos"),
        "{stderr}"
    );
    assert!(!target.exists());
}

/// **Contaminación** (requisitos 3 a 5 y caso límite 93), contra la salida
/// sin ella con la misma semilla: cada fichero lleva sus parejas que se
/// quedan, en su orden, y después las contaminantes, todas de **otro
/// individuo de su población**, en orden de donante, y cada una idéntica
/// (nombre, bases y calidades) a una que el donante escribe sin
/// contaminación: llega terminada. Los recuentos de `scenario.json` son los
/// de los ficheros, y la fracción realizada del total queda a menos de
/// cuatro desviaciones de la media de las sorteadas.
#[test]
fn contamination_comes_only_from_the_same_population_and_arrives_finished() {
    let dir = workdir("exchange_contamination");
    let plain = all_pairs(&run_named(&dir, "plain", SCENARIO, 2));
    let out = run_named(&dir, "contaminated", &with(CONTAMINATION), 2);
    let contaminated = all_pairs(&out);
    let document = scenario_json(&out);
    let (mut received_total, mut library_total, mut expected) = (0, 0, 0.0);
    for (column, (id, _)) in INDIVIDUALS.iter().enumerate() {
        let file = &contaminated[id];
        let kept = check_layout(id, file, &plain[id]);
        let received = &file[kept..];
        for pair in received {
            assert_eq!(population(pair.individual()), population(id), "{id}");
            assert!(
                plain[pair.individual()].contains(pair),
                "{id}: {}",
                pair.name()
            );
        }
        // Lo que este individuo mandó a los demás.
        let sent = contaminated
            .iter()
            .filter(|(other, _)| *other != id)
            .flat_map(|(_, other)| other.iter())
            .filter(|p| p.individual() == *id)
            .count();
        let entry = &document["individuals"][column];
        let fraction = entry["contamination"]["fraction"].as_f64().unwrap();
        assert!((0.1..0.3).contains(&fraction), "{id}: {fraction}");
        assert_eq!(entry["read_pairs_in_file"], file.len() as u64, "{id}");
        assert_eq!(
            entry["contamination"]["replaced"],
            (300 - kept) as u64,
            "{id}"
        );
        assert_eq!(
            entry["contamination"]["received"],
            received.len() as u64,
            "{id}"
        );
        assert_eq!(entry["contamination"]["sent"], sent as u64, "{id}");
        assert!(entry.get("index_hopping").is_none());
        received_total += received.len() as u64;
        library_total += file.len() as u64;
        expected += fraction * file.len() as f64;
    }
    let counts = &document["counts"]["contamination"];
    assert_eq!(counts["contaminant_pairs"], received_total);
    let realized = counts["contaminant_fraction_realized"].as_f64().unwrap();
    assert!((realized - received_total as f64 / library_total as f64).abs() < 1e-12);
    let p = expected / library_total as f64;
    let sd = (p * (1.0 - p) / library_total as f64).sqrt();
    assert!((realized - p).abs() < 4.0 * sd, "{realized} frente a {p}");
    assert!(received_total > 100);
}

/// **Caso límite 93**: con fracción 1, todas las parejas de cada fichero son
/// de otros individuos de su población (y hay); con una población de un
/// solo individuo, error de configuración claro, sin salida.
#[test]
fn with_fraction_one_every_pair_comes_from_others_of_the_population() {
    let dir = workdir("exchange_contamination_one");
    let out = run_named(
        &dir,
        "one",
        &with("[reads.contamination]\nmin = 1\nmax = 1\n"),
        2,
    );
    for (id, file) in all_pairs(&out) {
        assert!(file.len() > 100, "{id}");
        for pair in &file {
            assert_ne!(pair.individual(), id);
            assert_eq!(population(pair.individual()), population(id));
        }
    }

    let alone = SCENARIO.replace("size = 3", "size = 1");
    let config = dir.join("alone.toml");
    fs::write(
        &config,
        format!(
            "seed = \"{SEED}\"\n{}",
            alone.replace("[output]", &format!("{CONTAMINATION}[output]"))
        ),
    )
    .unwrap();
    let target = dir.join("alone");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        target.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        stderr.contains("[reads.contamination]") && stderr.contains("«B»"),
        "{stderr}"
    );
    assert!(!target.exists());
}

/// Un número de `scenario.json` igual a `expected` salvo el redondeo de la
/// lectura del JSON (`serde_json` puede leer un decimal a un ULP).
fn close(value: &serde_json::Value, expected: f64) -> bool {
    (value.as_f64().unwrap() - expected).abs() <= 1e-12 * expected.abs()
}

/// **Salto y contaminación juntos**: cada pareja de un fichero es propia o
/// idéntica a una que su donante escribe sin ninguno de los dos; las
/// contaminantes (de la misma población) y las saltadas cuadran con
/// `scenario.json`, cuyas cuentas cierran: lo que hay en los ficheros es lo
/// que se queda más lo recibido. **Ningún nombre se repite dentro de un
/// fichero** (grave de la revisión: el salto y la copia contaminante de una
/// pareja podían ir al mismo receptor, y `gatk MarkDuplicates` se detiene
/// ante un nombre repetido). Las fracciones y medias de `scenario.json` se
/// recalculan aquí desde sus recuentos y desde los ficheros (menor de la
/// revisión: cuatro de ellas no tenían prueba).
#[test]
fn hopping_and_contamination_together_add_up() {
    let dir = workdir("exchange_both");
    let plain = all_pairs(&run_named(&dir, "plain", SCENARIO, 2));
    let out = run_named(&dir, "both", &with(&format!("{HOP}{CONTAMINATION}")), 2);
    let both = all_pairs(&out);
    let document = scenario_json(&out);
    let (mut in_files, mut hop_sent, mut hop_received) = (0, 0, 0);
    let (mut contaminant_sent, mut contaminant_received) = (0, 0);
    let (mut candidates, mut fractions) = (0, Vec::new());
    for (column, (id, _)) in INDIVIDUALS.iter().enumerate() {
        let file = &both[id];
        let mut names = BTreeSet::new();
        for pair in file {
            assert!(names.insert(pair.name()), "{id}: {} repetida", pair.name());
        }
        let kept = check_layout(id, file, &plain[id]);
        for pair in &file[kept..] {
            assert!(plain[pair.individual()].contains(pair));
        }
        let entry = &document["individuals"][column];
        let hop = &entry["index_hopping"];
        let contamination = &entry["contamination"];
        let get = |value: &serde_json::Value| value.as_u64().unwrap();
        assert_eq!(
            get(&entry["read_pairs_in_file"]),
            kept as u64 + get(&hop["received"]) + get(&contamination["received"])
        );
        assert_eq!(get(&entry["read_pairs_in_file"]), file.len() as u64);
        assert_eq!(
            300,
            kept as u64 + get(&hop["sent"]) + get(&contamination["replaced"])
        );
        // Lo recibido de otra población solo puede ser un salto.
        let foreign = file[kept..]
            .iter()
            .filter(|p| population(p.individual()) != population(id))
            .count() as u64;
        assert!(foreign <= get(&hop["received"]), "{id}");
        // La fracción realizada: contaminantes entre la biblioteca (las
        // propias no sustituidas más las contaminantes).
        let library = get(&entry["read_pairs"]) - get(&contamination["replaced"])
            + get(&contamination["received"]);
        assert!(
            close(
                &contamination["fraction_realized"],
                get(&contamination["received"]) as f64 / library as f64
            ),
            "{id}"
        );
        candidates += get(&entry["read_pairs"]) - get(&contamination["replaced"]);
        fractions.push(contamination["fraction"].as_f64().unwrap());
        in_files += file.len() as u64;
        hop_sent += get(&hop["sent"]);
        hop_received += get(&hop["received"]);
        contaminant_sent += get(&contamination["sent"]);
        contaminant_received += get(&contamination["received"]);
    }
    assert_eq!(hop_sent, hop_received);
    assert_eq!(contaminant_sent, contaminant_received);
    let counts = &document["counts"];
    assert_eq!(counts["read_pairs_in_files"], in_files);
    assert_eq!(counts["index_hopping"]["hopped_pairs"], hop_sent);
    assert_eq!(counts["index_hopping"]["candidate_pairs"], candidates);
    assert!(close(
        &counts["index_hopping"]["hopped_fraction_realized"],
        hop_sent as f64 / candidates as f64
    ));
    assert_eq!(
        counts["contamination"]["contaminant_pairs"],
        contaminant_received
    );
    let mean = fractions.iter().sum::<f64>() / fractions.len() as f64;
    assert!(fractions.iter().any(|f| (f - mean).abs() > 0.01));
    assert!(close(&counts["contamination"]["fraction_drawn_mean"], mean));
    assert!(hop_sent > 50 && contaminant_received > 50);

    // **Una pareja sustituida no salta** (F1-LEC-09; menor m3 de la
    // revisión de cierre de la 1.0: las cuentas de arriba cierran igual si
    // salta, porque cuenta como un salto más). Las sustituidas son las que
    // faltan de su fichero con contaminación sola (el reparto de la
    // contaminación no depende del salto); con los dos, cada una está en los
    // mismos ficheros que con contaminación sola: solo en el de su copia
    // contaminante, si la tiene, y en ningún fichero de un salto. Muere si
    // la sustituida salta (`src/exchange.rs`, `let hop = if replaced …`).
    let alone = all_pairs(&run_named(&dir, "contamination", &with(CONTAMINATION), 2));
    let sets = |files: &BTreeMap<&'static str, Vec<Pair>>| -> Vec<(&'static str, BTreeSet<Pair>)> {
        files
            .iter()
            .map(|(id, file)| (*id, file.iter().cloned().collect()))
            .collect()
    };
    let (alone_sets, both_sets) = (sets(&alone), sets(&both));
    let holders = |files: &[(&'static str, BTreeSet<Pair>)], pair: &Pair| -> Vec<&'static str> {
        files
            .iter()
            .filter(|(_, file)| file.contains(pair))
            .map(|(id, _)| *id)
            .collect()
    };
    let mut replaced = 0;
    for (id, _) in INDIVIDUALS {
        let own: BTreeSet<&Pair> = alone[id].iter().filter(|p| p.individual() == *id).collect();
        for pair in plain[id].iter().filter(|pair| !own.contains(pair)) {
            replaced += 1;
            assert_eq!(
                holders(&both_sets, pair),
                holders(&alone_sets, pair),
                "{id}: la sustituida {} salta",
                pair.name()
            );
        }
    }
    assert!(replaced > 50, "{replaced}");
}

/// **Cada pareja está donde su donante decidió**: la suerte de la pareja
/// `p` del donante `D` es una función pura de la semilla, de `D` y de `p`,
/// así que un reparto rehecho aparte (la misma configuración, sin generar
/// ninguna lectura) dice en qué ficheros debe estar cada pareja: en el de
/// `D` si se queda, en el de su receptor si salta, en el del receptor
/// también si se copia como contaminante, y en ninguno si se sustituye y no
/// se copia. Las demás pruebas no ven a qué receptor va cada pareja (el
/// receptor es aleatorio): esta caza un reparto que entrega cada pareja una
/// vez, pero a otro individuo (lo encontró la verificación de mutaciones:
/// sin ordenar las salidas por receptor, todas las demás pasaban). El
/// oráculo usa el mismo código de reparto; el reparto en sí lo juzgan las
/// pruebas de `src/exchange.rs`.
#[test]
fn every_pair_lands_where_its_donor_decides() {
    let dir = workdir("exchange_routes");
    let out = run_named(&dir, "both", &with(&format!("{HOP}{CONTAMINATION}")), 2);
    let files = all_pairs(&out);
    let mut found: BTreeMap<(String, u64), Vec<&str>> = BTreeMap::new();
    for (id, file) in &files {
        for pair in file {
            found
                .entry((pair.individual().to_owned(), pair.number()))
                .or_default()
                .push(id);
        }
    }
    let individuals: Vec<(String, usize)> = INDIVIDUALS
        .iter()
        .map(|(id, population)| ((*id).to_owned(), usize::from(*population == "B")))
        .collect();
    let seed = RootSeed::parse(SEED).unwrap();
    let exchange = Exchange::new(seed, Some(0.2), Some((0.1, 0.3)), &[], &individuals).unwrap();
    let (mut hops, mut copies, mut replaced) = (0, 0, 0);
    for (column, (donor, _)) in INDIVIDUALS.iter().enumerate() {
        let mut router = exchange.router(seed, column, donor);
        for number in 1..=300_u64 {
            let route = router.route();
            let mut expected: Vec<&str> = Vec::new();
            if route.keep {
                expected.push(donor);
            }
            if let Some(receptor) = route.hop {
                expected.push(INDIVIDUALS[receptor].0);
                hops += 1;
            }
            if let Some(receptor) = route.copy {
                expected.push(INDIVIDUALS[receptor].0);
                copies += 1;
            }
            replaced += u64::from(!route.keep && route.hop.is_none());
            expected.sort_unstable();
            let mut actual = found
                .remove(&((*donor).to_owned(), number))
                .unwrap_or_default();
            actual.sort_unstable();
            assert_eq!(actual, expected, "{donor}:{number}");
        }
    }
    assert!(found.is_empty(), "{found:?}");
    assert!(hops > 100 && copies > 100 && replaced > 100);
}

/// Una entrada de `[[reads.contamination.donors]]` (F1-LEC-10).
fn donor(receptor: &str, donor: &str, fraction: &str) -> String {
    format!(
        "[[reads.contamination.donors]]\nreceptor = \"{receptor}\"\ndonor = \"{donor}\"\nfraction = {fraction}\n"
    )
}

/// Contaminación al azar en las dos poblaciones y tres donantes indicados:
/// `A_2` recibe solo de `B_1`, de la otra población, con fracción 1, y
/// `B_2` y `B_3` tienen donante indicado con fracción 0 (así `B_1` no tiene
/// receptores al azar y su suma no pasa de 1).
fn designated_config() -> String {
    with(&format!(
        "{CONTAMINATION}{}{}{}",
        donor("A_2", "B_1", "1"),
        donor("B_2", "A_1", "0"),
        donor("B_3", "A_1", "0")
    ))
}

/// **Caso límite 106, con fracción 1**: el fichero del receptor con
/// donante indicado es exactamente el del donante sin contaminación (sus
/// 300 parejas, en orden, con el nombre del donante y llegadas terminadas):
/// ni una propia, ni una de los otros tres individuos de su población, que
/// tienen contaminación al azar. Los receptores indicados con fracción 0 no
/// pierden ni reciben nada (su fichero es el de sin contaminación), aunque
/// su población tenga contaminación al azar. Los demás siguen recibiendo
/// solo de su población. `scenario.json` publica la lista, el donante y la
/// fracción en el receptor (no en los demás) y la media de las fracciones
/// sorteadas, sin las indicadas. Muere si el receptor indicado sigue entre
/// los receptores al azar de su población (llegan parejas de `A_1`, `A_3` y
/// `A_4`), si su fracción se sortea, si el donante le copia con `c / k` o
/// si la media cuenta las indicadas.
#[test]
fn a_designated_donor_with_fraction_one_fills_the_whole_receptor_file() {
    let dir = workdir("exchange_designated_one");
    let plain = all_pairs(&run_named(&dir, "plain", SCENARIO, 2));
    let out = run_named(&dir, "designated", &designated_config(), 2);
    let files = all_pairs(&out);
    let document = scenario_json(&out);
    assert_eq!(files["A_2"], plain["B_1"]);
    assert_eq!(files["A_2"].len(), 300);
    for id in ["B_2", "B_3"] {
        assert_eq!(files[id], plain[id], "{id}");
    }
    let mut from_mates = 0;
    for id in ["A_1", "A_3", "A_4", "B_1"] {
        let file = &files[id];
        let kept = check_layout(id, file, &plain[id]);
        for pair in &file[kept..] {
            assert_eq!(population(pair.individual()), population(id), "{id}");
            assert!(plain[pair.individual()].contains(pair));
        }
        from_mates += file.len() - kept;
    }
    assert!(from_mates > 100, "{from_mates}");

    let parameters = &document["parameters"]["reads"]["contamination"];
    assert_eq!(parameters["model"], "uniform");
    let donors = parameters["donors"].as_array().unwrap();
    assert_eq!(donors.len(), 3);
    assert_eq!(
        (
            &donors[0]["receptor"],
            &donors[0]["donor"],
            &donors[0]["fraction"]
        ),
        (&"A_2".into(), &"B_1".into(), &1.0.into())
    );
    let entry = |id: &str| &document["individuals"][column(id)]["contamination"];
    assert_eq!(entry("A_2")["donor"], "B_1");
    assert_eq!(entry("A_2")["fraction"], 1.0);
    assert_eq!(entry("A_2")["replaced"], 300);
    assert_eq!(entry("A_2")["received"], 300);
    assert_eq!(entry("A_2")["fraction_realized"], 1.0);
    assert_eq!(entry("B_2")["donor"], "A_1");
    assert_eq!(entry("B_2")["fraction"], 0.0);
    assert_eq!(entry("B_2")["received"], 0);
    assert_eq!(entry("B_1")["sent"], 300);
    let drawn: Vec<f64> = ["A_1", "A_3", "A_4", "B_1"]
        .iter()
        .map(|id| {
            assert!(entry(id).get("donor").is_none(), "{id}");
            let fraction = entry(id)["fraction"].as_f64().unwrap();
            assert!((0.1..0.3).contains(&fraction), "{id}: {fraction}");
            fraction
        })
        .collect();
    let counts = &document["counts"]["contamination"];
    assert!(close(
        &counts["fraction_drawn_mean"],
        drawn.iter().sum::<f64>() / drawn.len() as f64
    ));
    assert_eq!(counts["fraction_min"], 0.1);
}

/// **Caso límite 106, la fracción realizada, y el multiconjunto**: sin
/// contaminación al azar, `A_1` es donante indicado de `B_2` y de `B_3`, cada
/// uno con 0,5 (suma exactamente 1, que se acepta). Cada pareja de `A_1` se
/// copia exactamente a uno de los dos (las de los dos receptores, juntas,
/// son las 300 de `A_1`, sin repetir), y la fracción realizada de cada uno
/// queda a menos de cuatro desviaciones de 0,5. `A_1` conserva su fichero
/// y los que no son receptores no cambian. Sin contaminación al azar,
/// `parameters` y `counts` publican el rango y la media a `null`, y un
/// individuo sin donante indicado tiene fracción 0. Muere si el donante
/// indicado copia con `c / k` (`k` = 3 en la población de `A_1`: la
/// realizada bajaría a 1/6) y si una pareja puede ir a los dos.
#[test]
fn a_designated_donor_gives_each_receptor_its_whole_fraction() {
    let dir = workdir("exchange_designated_half");
    let plain = all_pairs(&run_named(&dir, "plain", SCENARIO, 2));
    let config = with(&format!(
        "[reads.contamination]\n{}{}",
        donor("B_2", "A_1", "0.5"),
        donor("B_3", "A_1", "0.5")
    ));
    let out = run_named(&dir, "half", &config, 2);
    let files = all_pairs(&out);
    let document = scenario_json(&out);
    let mut copies: Vec<Pair> = Vec::new();
    for id in ["B_2", "B_3"] {
        let file = &files[id];
        let kept = check_layout(id, file, &plain[id]);
        let received = &file[kept..];
        assert!(received.iter().all(|p| p.individual() == "A_1"), "{id}");
        copies.extend(received.iter().cloned());
        let realized = received.len() as f64 / file.len() as f64;
        let sd = (0.25 / file.len() as f64).sqrt();
        assert!((realized - 0.5).abs() < 4.0 * sd, "{id}: {realized}");
        let entry = &document["individuals"][column(id)]["contamination"];
        assert_eq!(entry["donor"], "A_1");
        assert_eq!(entry["fraction"], 0.5);
        assert!(close(&entry["fraction_realized"], realized));
    }
    copies.sort();
    let mut expected = plain["A_1"].clone();
    expected.sort();
    assert_eq!(copies, expected);
    for id in ["A_1", "A_2", "A_3", "A_4", "B_1"] {
        assert_eq!(files[id], plain[id], "{id}");
        let entry = &document["individuals"][column(id)]["contamination"];
        assert_eq!(entry["fraction"], 0.0, "{id}");
        assert!(entry.get("donor").is_none(), "{id}");
    }
    let parameters = &document["parameters"]["reads"]["contamination"];
    for key in ["model", "min", "max"] {
        assert!(parameters[key].is_null(), "{key}");
    }
    assert!(parameters["limitations"][0].is_string());
    let counts = &document["counts"]["contamination"];
    for key in ["fraction_min", "fraction_max", "fraction_drawn_mean"] {
        assert!(counts[key].is_null(), "{key}");
    }
    assert_eq!(counts["contaminant_pairs"], 300);
}

/// **Caso límite 107**: si lo que da un donante a sus receptores indicados
/// suma más de 1, error de configuración que nombra al donante, sin salida.
#[test]
fn a_donor_giving_more_than_one_is_a_configuration_error() {
    let dir = workdir("exchange_designated_excess");
    let config = dir.join("excess.toml");
    fs::write(
        &config,
        format!(
            "seed = \"{SEED}\"\n{}",
            with(&format!(
                "[reads.contamination]\n{}{}",
                donor("B_2", "A_1", "0.6"),
                donor("B_3", "A_1", "0.5")
            ))
        ),
    )
    .unwrap();
    let target = dir.join("excess");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        target.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        stderr.contains("«A_1»") && stderr.contains("como mucho 1"),
        "{stderr}"
    );
    assert!(!target.exists());
}

/// **Caso límite 138**: con contaminación al azar, una población de un solo
/// individuo, `C_1`, cuyo individuo tiene donante indicado (`A_1`, de otra
/// población, con 0,5) se acepta y se simula: `C_1` recibe solo de `A_1`, y
/// como donante no tiene a nadie en su población a quien copiar al azar, así
/// que ningún fichero recibe parejas suyas. Muere si la configuración vuelve
/// a exigir dos individuos en cada población (no hay salida).
#[test]
fn a_lone_individual_with_a_designated_donor_is_accepted_with_random_contamination() {
    let dir = workdir("exchange_designated_lone");
    let config = with(&format!("{CONTAMINATION}{}", donor("C_1", "A_1", "0.5"))).replace(
        "[microsatellites]\n",
        "[[populations]]\nid = \"C\"\nsize = 1\n\
         frequencies = { model = \"uniform\", min = 0.05, max = 0.5 }\n[microsatellites]\n",
    );
    let out = run_named(&dir, "lone", &config, 2);
    let lone = pairs(&out, "C_1");
    let own = lone.iter().take_while(|p| p.individual() == "C_1").count();
    assert!(own > 0 && own < lone.len(), "{own} of {}", lone.len());
    assert!(lone[own..].iter().all(|p| p.individual() == "A_1"));
    for (id, _) in INDIVIDUALS {
        assert!(
            pairs(&out, id).iter().all(|p| p.individual() != "C_1"),
            "{id}"
        );
    }
    let document = scenario_json(&out);
    assert_eq!(document["individuals"][7]["id"], "C_1");
    let entry = &document["individuals"][7]["contamination"];
    assert_eq!(entry["donor"], "A_1");
    assert_eq!(entry["fraction"], 0.5);
    assert_eq!(entry["sent"], 0);
}

/// **Caso límite 108**: con donantes indicados, salto y contaminación al
/// azar, 1 y 8 hilos dan los mismos bytes; y una lista vacía da los mismos
/// bytes que no ponerla, sin la clave `donors`. (Sin la lista, las pruebas
/// de identidad pasan sin tocar sus huellas; pero en ninguna hay
/// contaminación activa, así que publicar siempre `donors` solo lo cazan
/// esta prueba y la unitaria de la configuración.)
#[test]
fn designated_donors_give_identical_bytes_with_one_and_eight_threads() {
    let dir = workdir("exchange_designated_threads");
    let config = designated_config().replace(
        "[reads.contamination]",
        &format!("{HOP}[reads.contamination]"),
    );
    let one = run_named(&dir, "one", &config, 1);
    let eight = run_named(&dir, "eight", &config, 8);
    assert_eq!(tree(&one), tree(&eight));
    let counts = &scenario_json(&one)["counts"];
    assert!(counts["index_hopping"]["hopped_pairs"].as_u64().unwrap() > 100);

    let random = run_named(&dir, "random", &with(CONTAMINATION), 2);
    let empty = run_named(
        &dir,
        "empty",
        &with(&format!("{CONTAMINATION}donors = []\n")),
        2,
    );
    assert_eq!(tree(&random), tree(&empty));
    // Las dos sin la clave de la lista: si se publicara siempre, la
    // comparación anterior no lo vería (las dos llevarían `[]`).
    let document = scenario_json(&random);
    assert!(
        document["parameters"]["reads"]["contamination"]
            .get("donors")
            .is_none()
    );
    assert!(
        document["individuals"][0]["contamination"]
            .get("donor")
            .is_none()
    );
}
