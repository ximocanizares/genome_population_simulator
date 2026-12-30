//! Quimeras (entrega 7b, F1-LEC-08), de punta a punta: identidad sin ellas,
//! reconstrucción de cada quimera desde el FASTA de haplotipos y el nombre,
//! referencia sin sitio (caso límite 48b), parejas no quiméricas intactas y
//! reproducibilidad con 1 y 8 hilos.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use common::{
    SEED, fasta_records, frozen_tree, read_gz, reverse_complement, run_ok, tree, workdir,
};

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

/// Un escenario con todo lo de las entregas anteriores que toca las
/// lecturas o los haplotipos: microsatélites plantados, tartamudeo a tasa
/// alta, PCR con tartamudeo clonal, errores, deleciones estructurales,
/// privadas, F por individuo y tramos de homocigosis.
const SCENARIO: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 20000 }, { id = "chr2", length = 4000 }]
[snvs]
snps = 200
indels = 40
[[populations]]
id = "A"
size = 4
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
individual_inbreeding = { model = "uniform", min = 0.0, max = 0.3 }
[[populations]]
id = "B"
size = 3
inbreeding = 0.1
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "A"
per_mb = 1000
mean_extra_copies = 3.0
[[microsatellites.planted]]
motif = "AG"
per_mb = 1000
mean_extra_copies = 4.0
[[microsatellites.planted]]
motif = "AAG"
per_mb = 600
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
homopolymer_pcr_fold = 10.0
[structural.deletions]
mean = 0.5
max_length = 1500
[private]
snp_mean = 3
indel_mean = 1
[roh]
mean = 1
min_length = 2000
max_length = 6000
[output]
haplotypes = true
"#;

/// Las huellas FNV-1a de **todas** las salidas de [`SCENARIO`], tomadas con
/// el programa de la entrega 7 (commit `b0e44e0`, binario de publicación) el
/// 12/11/2026.
const ENTREGA_7_DIGESTS: &[(&str, u64)] = &[
    ("haplotypes/A_1.fa", 0xc4c1_81d8_dd01_6124),
    ("haplotypes/A_2.fa", 0xc972_bb1e_2780_664c),
    ("haplotypes/A_3.fa", 0xa859_07de_f315_073f),
    ("haplotypes/A_4.fa", 0x6d16_46a6_a91b_7b78),
    ("haplotypes/B_1.fa", 0x65a9_2c6b_a978_2442),
    ("haplotypes/B_2.fa", 0xfb54_812c_1397_c552),
    ("haplotypes/B_3.fa", 0x0844_7950_9168_98c7),
    ("reads/A_1_R1.fastq.gz", 0x10f6_0b06_6182_b477),
    ("reads/A_1_R2.fastq.gz", 0x6a70_6fcd_ad51_9236),
    ("reads/A_2_R1.fastq.gz", 0x20ff_9101_04b1_2723),
    ("reads/A_2_R2.fastq.gz", 0x8322_00ad_9c1c_25cf),
    ("reads/A_3_R1.fastq.gz", 0x517c_6aa6_28f8_9ca2),
    ("reads/A_3_R2.fastq.gz", 0x1e5a_dbef_e943_7773),
    ("reads/A_4_R1.fastq.gz", 0xb4e0_0b33_3c25_924a),
    ("reads/A_4_R2.fastq.gz", 0xae3d_ab97_73c6_1f9a),
    ("reads/B_1_R1.fastq.gz", 0x62cb_b2b5_124c_1fa6),
    ("reads/B_1_R2.fastq.gz", 0xca8a_4ffa_4afb_0b5f),
    ("reads/B_2_R1.fastq.gz", 0xba26_96a3_887d_df5c),
    ("reads/B_2_R2.fastq.gz", 0x07e3_fd9a_0bfa_890f),
    ("reads/B_3_R1.fastq.gz", 0xb749_1271_fa02_df72),
    ("reads/B_3_R2.fastq.gz", 0x4763_39c1_10fd_1ee0),
    ("reference.fa", 0x8336_4202_ce1b_f36d),
    // Rehecha el 05/12/2026 con la versión 0.7.0 (entrega 14, petición 13):
    // solo cambia el primer texto de
    // `parameters.microsatellites.slippage_limitations`; con el texto de
    // antes y la versión 0.7.0, la huella de antes pasa.
    ("scenario.json", 0xfed5_561c_2375_05bf),
    ("truth.vcf.gz", 0xdf14_a510_a2a0_d04a),
    // Rehecha el 05/12/2026 con la versión 0.6.0: solo cambia el índice
    // (desplazamientos del fichero comprimido); el texto de la verdad tiene
    // la huella de siempre.
    // Rehecha el 24/12/2026 con la versión 2.0.0-alfa.1 (entrega 19): solo
    // cambia el índice, por la longitud de la versión en la cabecera; el
    // mismo árbol con la versión 1.0.0 da la huella de antes.
    // Rehecha el 28/12/2026 con la 2.0.0-alfa.5 (entrega 23): solo cambia el
    // índice, por la versión de la cabecera; con la versión aún en alfa.4,
    // la huella de antes pasa.
    // Rehecha el 28/12/2026 con la 2.0.0 (entrega 24), por la misma causa:
    // solo cambia el índice.
    // Rehecha el 29/12/2026 con la 2.0.1, por la misma causa: aunque la
    // versión mide lo mismo, cambia el tamaño comprimido del bloque de la
    // cabecera. Con noodles-bgzf 0.48, noodles-tabix 0.63 y la versión aún en
    // 2.0.0, la huella de antes pasa.
    // Rehecha el 29/12/2026 con la 2.0.2, por la misma causa: solo cambia el
    // índice. La 2.0.2 no toca `src/`; con la 2.0.1 (una copia extraída de
    // la etiqueta v2.0.1), la huella de antes pasa.
    // Rehecha el 30/12/2026 con la 3.0.0-alfa.1 (entrega 26), por la misma
    // causa: solo cambia el índice. Con el código de la entrega 26 y la
    // versión aún en 2.0.2, la huella de antes pasa.
    ("truth.vcf.gz.tbi", 0x07fe_c773_6929_c95a),
];

/// Las claves que devuelven la curva fija de calidad de antes de E8b.
const FIXED_QUALITY: &str = "quality_read_sd = 0\nquality_base_sd = 0\n";

/// [`SCENARIO`] con la curva fija de calidad.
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

/// **Requisito de identidad y caso límite 87 (tasa 0)**: sin
/// `[reads.chimeras]`, y con `rate = 0`, la salida es la de la entrega 7
/// byte a byte, `scenario.json` incluido (con tasa 0 no hay campo nuevo en
/// el nombre, ni claves nuevas, ni azar gastado). Muere si la tasa 0 activa
/// algo (el campo `-` en el nombre, la clave en los parámetros) o si
/// cualquier cosa de lo anterior cambia.
///
/// **Renovada en E8b** (calidades variables): las huellas congeladas de la
/// entrega 7 se comparan ahora con la curva fija de calidad (las dos
/// desviaciones en 0), que reproduce la salida de antes byte a byte; con
/// las calidades por omisión, que cambian los FASTQ a propósito, la tasa 0
/// debe dar los mismos bytes que sin la sección, y todo lo que no son
/// lecturas ni `scenario.json` sigue teniendo la huella de la entrega 7.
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
fn without_chimeras_or_with_rate_zero_the_output_is_that_of_entrega_7() {
    let dir = workdir("chimeras_identity");
    let expected: Vec<(String, u64)> = ENTREGA_7_DIGESTS
        .iter()
        .map(|(path, digest)| ((*path).to_owned(), *digest))
        .collect();
    let zero = SCENARIO.replace("[output]", "[reads.chimeras]\nrate = 0\n[output]");
    assert_ne!(zero, SCENARIO);
    for (name, config) in [("absent", SCENARIO), ("zero", zero.as_str())] {
        let out = run_named(&dir, name, &fixed_quality(config), 2);
        assert_eq!(digests(&out), expected, "{name}");
    }
    let absent = digests(&run_named(&dir, "absent_varying", SCENARIO, 2));
    assert_eq!(absent, digests(&run_named(&dir, "zero_varying", &zero, 2)));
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

/// Un registro FASTQ: nombre, bases y calidades.
type Record = (String, String, String);

/// Los registros de R1 y R2 de un individuo, emparejados.
fn pairs(out: &Path, individual: &str) -> Vec<(Record, Record)> {
    let read = |mate: &str| -> Vec<Record> {
        let text = read_gz(
            &out.join("reads")
                .join(format!("{individual}_{mate}.fastq.gz")),
        );
        let lines: Vec<&str> = text.lines().collect();
        lines
            .chunks(4)
            .map(|r| (r[0].to_owned(), r[1].to_owned(), r[3].to_owned()))
            .collect()
    };
    read("R1").into_iter().zip(read("R2")).collect()
}

fn individuals(out: &Path) -> Vec<String> {
    scenario_json(out)["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i["id"].as_str().unwrap().to_owned())
        .collect()
}

/// **Requisito: activar las quimeras no cambia las parejas no quiméricas ni
/// sus errores**, ni nada fuera de las lecturas. Con PCR, tartamudeo a tasa
/// alta y errores, y quimeras a tasa 0,3: cada pareja cuyo último campo es
/// `-` es, nombre (sin ese campo), bases y calidades, la misma pareja, en el
/// mismo orden, que sin quimeras; las quiméricas conservan el nombre de su
/// molécula (inicios, hebra, pareja y familia); los haplotipos, la verdad y
/// la referencia son idénticos byte a byte. Muere si una pareja quimérica gasta azar de
/// los flujos compartidos (lecturas, tartamudeo, PCR) de otra manera que su
/// molécula sin quimera: lo que viene detrás se desplaza.
#[test]
fn activating_chimeras_changes_no_plain_pair() {
    let dir = workdir("chimeras_plain_pairs");
    let plain = run_named(&dir, "plain", SCENARIO, 2);
    let with = SCENARIO.replace("[output]", "[reads.chimeras]\nrate = 0.3\n[output]");
    let chimeric = run_named(&dir, "chimeric", &with, 2);
    let (plain_files, chimeric_files) = (tree(&plain), tree(&chimeric));
    for (path, bytes) in &plain_files {
        let path = path.to_string_lossy();
        if !path.starts_with("reads/") && path != "scenario.json" {
            assert!(chimeric_files[Path::new(&*path)] == *bytes, "{path}");
        }
    }
    let (mut same, mut chimeras) = (0, 0);
    // Por individuo, contado en los nombres: familias (moléculas), familias
    // quiméricas y parejas quiméricas.
    let mut by_individual = Vec::new();
    for individual in individuals(&plain) {
        let before = pairs(&plain, &individual);
        let after = pairs(&chimeric, &individual);
        assert_eq!(before.len(), after.len());
        let (mut families, mut chimeric_families) = (BTreeSet::new(), BTreeSet::new());
        let mut chimeric_pairs = 0u64;
        for ((b1, b2), (a1, a2)) in before.iter().zip(&after) {
            let (name, field) = a1.0.rsplit_once(':').unwrap();
            assert_eq!(a1.0, a2.0);
            // Quimera o no, la molécula (plantilla, inicios), la hebra, el
            // número de pareja y la familia son los de sin quimeras.
            assert_eq!(name, b1.0);
            let family = name.rsplit_once(':').unwrap().1.to_owned();
            families.insert(family.clone());
            if field == "-" {
                assert_eq!((&a1.1, &a1.2), (&b1.1, &b1.2), "{}", a1.0);
                assert_eq!((&a2.1, &a2.2), (&b2.1, &b2.2), "{}", a2.0);
                same += 1;
            } else {
                chimeras += 1;
                chimeric_pairs += 1;
                chimeric_families.insert(family);
            }
        }
        by_individual.push((
            families.len() as u64,
            chimeric_families.len() as u64,
            chimeric_pairs,
        ));
    }
    let document = scenario_json(&chimeric);
    let counts = &document["counts"];
    assert_eq!(counts["chimeras"]["chimeric_pairs"], chimeras);
    assert!(chimeras > 500 && same > 1500, "{chimeras} {same}");
    // Las cifras publicadas, frente a lo contado en los nombres (hallazgo
    // menor de la revisión de la entrega 7b: ninguna prueba las vigilaba). Con
    // PCR, moléculas y parejas difieren, así que una fracción calculada con
    // el denominador del otro no pasa.
    let (molecules, chimeric_molecules, chimeric_pairs) = by_individual
        .iter()
        .fold((0, 0, 0), |(m, c, p), (a, b, d)| (m + a, c + b, p + d));
    assert!(molecules < same + chimeras && chimeric_molecules < chimeric_pairs);
    let published = &counts["chimeras"];
    assert_eq!(published["rate_requested"], 0.3);
    assert_eq!(published["molecules"], molecules);
    assert_eq!(published["chimeric_molecules"], chimeric_molecules);
    let close = |key: &str, value: f64| {
        let got = published[key].as_f64().unwrap();
        assert!((got - value).abs() < 1e-12, "{key}: {got} != {value}");
    };
    close(
        "chimeric_molecule_fraction_realized",
        chimeric_molecules as f64 / molecules as f64,
    );
    close(
        "chimeric_pair_fraction_realized",
        chimeric_pairs as f64 / (same + chimeras) as f64,
    );
    let entries = document["individuals"].as_array().unwrap();
    assert_eq!(entries.len(), by_individual.len());
    for (entry, (m, c, p)) in entries.iter().zip(&by_individual) {
        let own = &entry["chimeras"];
        assert_eq!(own["molecules"], *m, "{entry}");
        assert_eq!(own["chimeric_molecules"], *c, "{entry}");
        assert_eq!(own["chimeric_pairs"], *p, "{entry}");
    }
    assert!(counts["stutter_events"].as_u64().unwrap() > 300);
    assert!(counts["pcr_duplicates"].as_u64().unwrap() > 300);
}

/// **Requisito de reproducibilidad**: con quimeras, PCR y tartamudeo, la
/// misma semilla da bytes idénticos con 1 y con 8 hilos en todas las
/// salidas. Los recuentos de quimeras de esta semilla quedan congelados.
///
/// **Renovada en E8b**: los bytes se comparan con las calidades por omisión
/// (variables), y los recuentos congelados, los de la entrega 7b, con la
/// curva fija de calidad (las dos desviaciones en 0): las calidades
/// variables gastan azar del flujo de las lecturas, del que salen las
/// moléculas de las familias de PCR, y con él cambian el número de
/// moléculas y de parejas quiméricas.
#[test]
fn chimeras_give_identical_bytes_with_one_and_eight_threads() {
    let dir = workdir("chimeras_threads");
    let config = SCENARIO.replace("[output]", "[reads.chimeras]\nrate = 0.2\n[output]");
    let one = tree(&run_named(&dir, "one", &config, 1));
    let eight = tree(&run_named(&dir, "eight", &config, 8));
    assert_eq!(
        one.keys().collect::<Vec<_>>(),
        eight.keys().collect::<Vec<_>>()
    );
    for (path, bytes) in &one {
        assert!(eight[path] == *bytes, "{} differs", path.display());
    }
    // Regresión congelada con esta semilla: cambia si cambia el modelo, su
    // consumo de azar o el flujo del que sale (el ámbito `chimera`).
    let fixed = run_named(&dir, "fixed", &fixed_quality(&config), 2);
    let counts = &scenario_json(&fixed)["counts"]["chimeras"];
    let value = |key: &str| counts[key].as_u64().unwrap();
    assert_eq!(
        (
            value("molecules"),
            value("chimeric_molecules"),
            value("chimeric_pairs")
        ),
        (2274, 427, 648),
        "{counts}"
    );
}

/// Lo que dice el nombre de una pareja quimérica, leído aparte del programa.
struct Name {
    copy: String,
    sequence: String,
    /// Inicio (base 0) de la molécula en el haplotipo del primer trozo.
    left: usize,
    insert: usize,
    second_copy: String,
    second_sequence: String,
    /// Inicio (base 0) del segundo trozo en su haplotipo.
    second_start: usize,
    junction: usize,
}

/// Lee el nombre: campos 2 y 3, copia y secuencia; 4 y 6, los inicios en
/// base 1 (el menor es el de la lectura izquierda; el inserto es la
/// distancia entre los dos más una lectura); el último, el segundo trozo.
fn parse(name: &str, read_length: usize) -> Option<Name> {
    let fields: Vec<&str> = name.trim_start_matches('@').split(':').collect();
    let last = *fields.last().unwrap();
    if last == "-" {
        return None;
    }
    let second: Vec<&str> = last.split(',').collect();
    assert_eq!(second.len(), 4, "{name}");
    let (one, two): (usize, usize) = (fields[3].parse().unwrap(), fields[5].parse().unwrap());
    Some(Name {
        copy: fields[1].to_owned(),
        sequence: fields[2].to_owned(),
        left: one.min(two) - 1,
        insert: one.max(two) - one.min(two) + read_length,
        second_copy: second[0].to_owned(),
        second_sequence: second[1].to_owned(),
        second_start: second[2].parse::<usize>().unwrap() - 1,
        junction: second[3].parse().unwrap(),
    })
}

/// **Requisito de reconstrucción y casos límite 86, 88 y 89**: sin errores
/// ni tartamudeo, cada pareja quimérica es el prefijo de `unión` bases de su
/// molécula en el haplotipo del primer trozo seguido del segundo trozo,
/// leído en el haplotipo y la posición que dice el nombre, **desde el FASTA
/// de haplotipos**: R1 y R2 son los extremos de esa molécula, en la hebra
/// que dice cada una. Dos copias y dos secuencias: aparecen segundos trozos
/// de la misma plantilla (sin solapar ni tocar el primero), de otra copia y
/// de otra secuencia. La copia 1 de `P_1` pierde 2500 pb de `chr1`: el
/// segundo trozo, leído en su haplotipo, nunca se sale de él (caso 89). Las
/// no quiméricas son trozos exactos del haplotipo. El recuento publicado es
/// el de los nombres.
#[test]
fn chimeric_pairs_are_rebuilt_from_the_haplotypes_and_the_name() {
    let dir = workdir("chimeras_rebuilt");
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
         P_1\t1\tchr1\t1000\tDEL\t2500\t.\n",
    )
    .unwrap();
    let out = run_named(
        &dir,
        "run",
        r#"
        [reference]
        sequences = [{ id = "chr1", length = 6000 }, { id = "chr2", length = 3000 }]
        [[populations]]
        id = "P"
        size = 2
        [structural]
        list = "sv.tsv"
        [reads]
        coverage = 30
        errors = false
        [reads.chimeras]
        rate = 0.5
        [output]
        haplotypes = true
        "#,
        2,
    );
    let mut seen = BTreeMap::new();
    let (mut total, mut chimeric) = (0, 0);
    for individual in ["P_1", "P_2"] {
        let haplotypes: BTreeMap<String, Vec<u8>> = fasta_records(
            &fs::read_to_string(out.join("haplotypes").join(format!("{individual}.fa"))).unwrap(),
        )
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect();
        let haplotype =
            |copy: &str, sequence: &str| &haplotypes[&format!("{individual}#{copy}#{sequence}")];
        if individual == "P_1" {
            assert_eq!(
                haplotype("1", "chr1").len() + 2500,
                haplotype("2", "chr1").len()
            );
        }
        for ((name, read1, _), (name2, read2, _)) in pairs(&out, individual) {
            assert_eq!(name, name2);
            total += 1;
            let fields: Vec<&str> = name.trim_start_matches('@').split(':').collect();
            assert_eq!(fields.len(), 9, "{name}");
            let molecule = match parse(&name, 150) {
                None => {
                    let left: usize = fields[3]
                        .parse::<usize>()
                        .unwrap()
                        .min(fields[5].parse().unwrap())
                        - 1;
                    let insert = fields[3]
                        .parse::<usize>()
                        .unwrap()
                        .abs_diff(fields[5].parse().unwrap())
                        + 150;
                    haplotype(fields[1], fields[2])[left..left + insert].to_vec()
                }
                Some(chimera) => {
                    chimeric += 1;
                    assert!((1..chimera.insert).contains(&chimera.junction), "{name}");
                    let suffix = chimera.insert - chimera.junction;
                    let first = haplotype(&chimera.copy, &chimera.sequence);
                    let second = haplotype(&chimera.second_copy, &chimera.second_sequence);
                    assert!(chimera.second_start + suffix <= second.len(), "{name}");
                    let class = if (&chimera.second_copy, &chimera.second_sequence)
                        == (&chimera.copy, &chimera.sequence)
                    {
                        // Caso 88: sin solapar ni tocar el primer trozo.
                        let first_end = chimera.left + chimera.junction;
                        assert!(
                            chimera.second_start + suffix < chimera.left
                                || chimera.second_start > first_end,
                            "{name}"
                        );
                        "same template"
                    } else if chimera.second_sequence != chimera.sequence {
                        "other sequence"
                    } else {
                        "other copy"
                    };
                    *seen.entry(class).or_insert(0) += 1;
                    if individual == "P_1"
                        && chimera.second_copy == "1"
                        && chimera.second_sequence == "chr1"
                    {
                        *seen.entry("deleted copy").or_insert(0) += 1;
                    }
                    let mut molecule =
                        first[chimera.left..chimera.left + chimera.junction].to_vec();
                    molecule.extend_from_slice(
                        &second[chimera.second_start..chimera.second_start + suffix],
                    );
                    molecule
                }
            };
            let left = &molecule[..150];
            let right = reverse_complement(&molecule[molecule.len() - 150..]);
            let (expected1, expected2) = if fields[4] == "+" {
                (left.to_vec(), right)
            } else {
                (right, left.to_vec())
            };
            assert_eq!(read1.as_bytes(), expected1, "{name}");
            assert_eq!(read2.as_bytes(), expected2, "{name}");
        }
    }
    for class in [
        "same template",
        "other sequence",
        "other copy",
        "deleted copy",
    ] {
        assert!(
            seen.get(class).is_some_and(|n| *n > 20),
            "{class}: {seen:?}"
        );
    }
    let counts = &scenario_json(&out)["counts"]["chimeras"];
    assert_eq!(counts["chimeric_pairs"], chimeric);
    assert_eq!(counts["chimeric_molecules"], chimeric);
    assert_eq!(counts["molecules"], total);
    assert_eq!(counts["not_formed"], 0);
    // Binomial de 0,5 con 1800 moléculas: cuatro desviaciones son 0,047.
    let fraction = f64::from(chimeric) / f64::from(total);
    assert!((fraction - 0.5).abs() < 0.047, "{fraction} of {total}");
}

/// **Caso límite 48b**: una referencia de 600 pb, una copia y tasa 1, con
/// insertos de 590 a 600 pb. Una molécula que llega hasta la última base de
/// la secuencia no deja sitio para su segundo trozo a la derecha del
/// primero, y a la izquierda solo si el segundo trozo es más corto que lo
/// que queda delante: el escenario termina, esas moléculas salen sin quimera
/// (campo `-`) y se cuentan; las demás son quimeras. Con el inserto por
/// omisión (350 pb) casi todas encuentran sitio y el caso no se ejercita. El
/// programa viejo abortaba con un defecto interno.
#[test]
fn a_short_reference_with_rate_one_finishes_and_counts_the_unformed() {
    let dir = workdir("chimeras_short_reference");
    let out = run_named(
        &dir,
        "run",
        r#"
        ploidy = 1
        [reference]
        sequences = [{ id = "s", length = 600 }]
        [[populations]]
        id = "P"
        size = 1
        [reads]
        coverage = 50
        insert_mean = 595
        insert_sd = 3
        insert_min = 590
        insert_max = 600
        [reads.chimeras]
        rate = 1
        "#,
        1,
    );
    let counts = &scenario_json(&out)["counts"]["chimeras"];
    let value = |key: &str| counts[key].as_u64().unwrap();
    assert!(value("not_formed") > 10, "{counts}");
    assert!(value("chimeric_molecules") > 10, "{counts}");
    assert_eq!(
        value("chimeric_molecules") + value("not_formed"),
        value("molecules")
    );
    let plain = pairs(&out, "P_1")
        .iter()
        .filter(|((name, _, _), _)| name.ends_with(":-"))
        .count();
    assert_eq!(plain as u64, value("not_formed"));
    assert_eq!(
        scenario_json(&out)["individuals"][0]["chimeras"]["not_formed"],
        value("not_formed")
    );
}
