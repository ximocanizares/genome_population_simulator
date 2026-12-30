//! Variantes privadas, endogamia por individuo y tramos de homocigosis
//! (entrega 7, F1-PRIV-01/02 y F1-IND-04 a 06), de punta a punta; desde la
//! entrega 16, también la F por individuo de una beta (F1-IND-07).

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use common::{
    SEED, frozen_tree, gps, read_gz, run_ok, tree, vcf_records, with_divergence, workdir,
    write_duplication_cases, write_structural_cases,
};

fn scenario_json(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

fn records(out: &Path) -> Vec<String> {
    vcf_records(&read_gz(&out.join("truth.vcf.gz")))
}

/// Escribe `config` en `dir/<name>.toml`, lo ejecuta en `dir/<name>` y
/// devuelve la salida.
fn run_named(dir: &Path, name: &str, config: &str, threads: usize) -> PathBuf {
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, config).unwrap();
    let out = dir.join(name);
    run_ok(&path, &out, threads);
    out
}

/// Los alelos de la copia `copy` (base 0) de cada muestra en un registro.
fn alleles(record: &str) -> Vec<Vec<String>> {
    record
        .split('\t')
        .skip(9)
        .map(|gt| gt.split('|').map(str::to_owned).collect())
        .collect()
}

/// FNV-1a de 64 bits: una huella sin dependencias para congelar salidas.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
        (hash ^ u64::from(*byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// El escenario sorteado de `tests/reproducibility.rs` tal como era en la
/// entrega 6b: las cinco clases de estructurales, explícitas y simbólicas,
/// con divergencia e invertidas, microsatélites plantados, F por población,
/// lecturas con tartamudeo y PCR.
const ENTREGA_6B_SCENARIO: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 30000 }, { id = "chr2", length = 4000 }]
[snvs]
snps = 300
indels = 60
[[populations]]
id = "A"
size = 7
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[[populations]]
id = "B"
size = 4
inbreeding = 0.2
frequencies = { model = "human_1000g_approx" }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "A"
per_mb = 1000
mean_extra_copies = 3.0
[[microsatellites.planted]]
motif = "AG"
per_mb = 600
mean_extra_copies = 4.0
[reads]
coverage = 4
[reads.stutter]
step_weights = [0.05, 0.15, 0.6, 0.2]
rates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]
[reads.pcr]
duplicate_fraction = 0.3
cycles = 12
efficiency = 0.8
gc_curve = [[0.0, 0.6], [0.5, 1.0], [1.0, 0.6]]
homopolymer_pcr_fold = 10.0
[structural.deletions]
mean = 1.0
max_length = 1500
[structural.insertions]
mean = 0.5
[structural.tandem_duplications]
mean = 0.5
max_length = 400
copies = 3
divergence = 0.03
inverted_fraction = 0.5
[structural.inversions]
mean = 0.5
[structural.dispersed_duplications]
mean = 0.5
max_length = 1500
divergence = 0.03
divergence_indel_fraction = 0.3
inverted_fraction = 0.5
[output]
haplotypes = true
"#;

/// Las huellas FNV-1a de **todas** las salidas, `scenario.json` incluido,
/// de los dos escenarios de
/// [`without_the_new_options_the_output_is_that_of_entrega_6b`], tomadas con
/// el programa de la entrega 6b (commit `247dc48`) el 12/11/2026.
const ENTREGA_6B_DIGESTS: &[(&str, &str, u64)] = &[
    ("drawn", "haplotypes/A_1.fa", 0x22cdf5d9f20f12f0),
    ("drawn", "haplotypes/A_2.fa", 0xaa8961305a5c6722),
    ("drawn", "haplotypes/A_3.fa", 0x21b865711965d1ee),
    ("drawn", "haplotypes/A_4.fa", 0x2ba9ef06048e8c1b),
    ("drawn", "haplotypes/A_5.fa", 0x834b0cc1c723c6ac),
    ("drawn", "haplotypes/A_6.fa", 0x6d66f05f4a391ff3),
    ("drawn", "haplotypes/A_7.fa", 0xe563c6c7d7308518),
    ("drawn", "haplotypes/B_1.fa", 0x8f3746c2d1970dd3),
    ("drawn", "haplotypes/B_2.fa", 0x01c59f3ca1f1a98d),
    ("drawn", "haplotypes/B_3.fa", 0x2c0d1876d283288f),
    ("drawn", "haplotypes/B_4.fa", 0x63cdf2f91507c0e0),
    ("drawn", "reads/A_1_R1.fastq.gz", 0xb0e408eb05dcb13f),
    ("drawn", "reads/A_1_R2.fastq.gz", 0xe4dd827b00785230),
    ("drawn", "reads/A_2_R1.fastq.gz", 0xf04d99c4bdb09785),
    ("drawn", "reads/A_2_R2.fastq.gz", 0x569de004f1e2279d),
    ("drawn", "reads/A_3_R1.fastq.gz", 0x13c8923407329a82),
    ("drawn", "reads/A_3_R2.fastq.gz", 0x50b8f697eec05b87),
    ("drawn", "reads/A_4_R1.fastq.gz", 0x9b5a0ac850306faf),
    ("drawn", "reads/A_4_R2.fastq.gz", 0xaa939deff421dced),
    ("drawn", "reads/A_5_R1.fastq.gz", 0xf865eafd8bd75db6),
    ("drawn", "reads/A_5_R2.fastq.gz", 0x3e2ea0a7fb33fa8f),
    ("drawn", "reads/A_6_R1.fastq.gz", 0x488749eba4c46c6b),
    ("drawn", "reads/A_6_R2.fastq.gz", 0x6002ba13e16bd3c2),
    ("drawn", "reads/A_7_R1.fastq.gz", 0x4591cfbe26a71e29),
    ("drawn", "reads/A_7_R2.fastq.gz", 0xf08174088e13bb10),
    ("drawn", "reads/B_1_R1.fastq.gz", 0x80c5f2449cd8db1f),
    ("drawn", "reads/B_1_R2.fastq.gz", 0x14632d740f6cd1f3),
    ("drawn", "reads/B_2_R1.fastq.gz", 0x6a113bbe256c1421),
    ("drawn", "reads/B_2_R2.fastq.gz", 0x42af8a0ca907b34a),
    ("drawn", "reads/B_3_R1.fastq.gz", 0x571f71796ad30c5a),
    ("drawn", "reads/B_3_R2.fastq.gz", 0xc06c3fffa02bf05d),
    ("drawn", "reads/B_4_R1.fastq.gz", 0xf58f4dd42a944fd2),
    ("drawn", "reads/B_4_R2.fastq.gz", 0x2404de637ae2bfe4),
    ("drawn", "reference.fa", 0x4fb5ccffcd0ea6e7),
    // Rehecha el 05/12/2026 con la versión 0.7.0 (entrega 14, petición 13):
    // solo cambia el primer texto de
    // `parameters.microsatellites.slippage_limitations`; con el texto de
    // antes y la versión 0.7.0, la huella de antes pasa.
    ("drawn", "scenario.json", 0xd5bc0d5439d09ebe),
    ("drawn", "truth.vcf.gz", 0x9a09afc42a7dbeca),
    // Rehecha el 24/12/2026 con la versión 2.0.0-alfa.1 (entrega 19): solo
    // cambia el índice, por la longitud de la versión en la cabecera; el
    // mismo árbol con la versión 1.0.0 da la huella de antes. Rehecha el
    // 28/12/2026 con la 2.0.0-alfa.5 (entrega 23), por la misma causa: con
    // el código de la entrega 23 y la versión aún en alfa.4, la de antes pasa.
    // Rehecha el 28/12/2026 con la 2.0.0 (entrega 24), por la misma causa:
    // solo cambia el índice.
    // Rehecha el 30/12/2026 con la 3.0.0-alfa.1 (entrega 26), por la misma
    // causa: solo cambia el índice. Con el código de la entrega 26 y la
    // versión aún en 2.0.2, la huella de antes pasa.
    ("drawn", "truth.vcf.gz.tbi", 0x36e303301fd91dcd),
    ("duplications", "haplotypes/I1.fa", 0xf465586bb42650f2),
    ("duplications", "haplotypes/I2.fa", 0x3179b780b4092087),
    ("duplications", "reference.fa", 0x58f307ecabe83208),
    ("duplications", "scenario.json", 0xd4ebd462d5fc8a70),
    ("duplications", "truth.vcf.gz", 0xdf6c193857cb7035),
    // Rehecha el 05/12/2026 con la versión 0.6.0: solo cambia el índice
    // (desplazamientos del fichero comprimido); el texto de la verdad tiene
    // la huella de siempre. Rehecha el 21/12/2026 con la versión 0.8.0
    // (entrega 15), por la misma causa: con el código de la entrega 15 y la
    // versión aún en 0.7.0, la huella de antes pasa. Rehecha el 21/12/2026
    // con la versión 0.9.0 (entrega 16), por la misma causa: con el código
    // de la entrega 16 y la versión aún en 0.8.0, la huella de antes pasa.
    // Rehecha el 22/12/2026 con la versión 1.0.0 (entrega 17), por la misma
    // causa: con el código de la entrega 17 y la versión aún en 0.9.0, la
    // huella de antes pasa.
    // Rehecha el 24/12/2026 con la versión 2.0.0-alfa.1 (entrega 19) y el
    // 27/12/2026 con la 2.0.0-alfa.3 (entrega 21): solo cambia el índice,
    // porque la versión de la cabecera cambia el tamaño comprimido de su
    // bloque y desplaza las posiciones que guarda; el VCF, sin la versión,
    // es el mismo. Rehecha el 28/12/2026 con la 2.0.0-alfa.5 (entrega 23),
    // por la misma causa.
    // Rehecha el 28/12/2026 con la 2.0.0 (entrega 24), por la misma causa:
    // solo cambia el índice.
    // Rehecha el 30/12/2026 con la 3.0.0-alfa.1 (entrega 26), por la misma
    // causa: solo cambia el índice. Con el código de la entrega 26 y la
    // versión aún en 2.0.2, la huella de antes pasa.
    ("duplications", "truth.vcf.gz.tbi", 0x3529b5b68844b599),
];

/// **Sin `[private]`, sin F por individuo y sin `[roh]`, la salida es la de
/// la entrega 6b byte a byte**, `scenario.json` incluido (las claves nuevas
/// solo aparecen con lo nuevo activado). Dos escenarios: el sorteado de la
/// entrega 6b con todo (estructurales de las cinco clases, divergencia,
/// invertidas, microsatélites, F por población, lecturas con tartamudeo y
/// PCR) y las duplicaciones escritas a mano con divergencia y cambios
/// suministrados por copia. Muere ante cualquier cambio de esas salidas.
///
/// **Renovada en E8b** (calidades variables, que cambian los FASTQ a
/// propósito): el escenario sorteado se ejecuta con la curva fija de calidad
/// (las dos desviaciones en 0), que reproduce la salida de antes byte a
/// byte, `scenario.json` incluido; las huellas congeladas siguen siendo las
/// de la entrega 6b.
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
///
/// **Renovada en la entrega 9 por la marca `INVDUP`** (F1-EST-08, caso
/// límite 111): el escenario sorteado tiene dos dispersas simbólicas
/// invertidas. Su verdad y su índice tienen huella nueva, comprobado con
/// `bcftools view` 1.24 frente a la del binario de 0.3.0: solo cambian la
/// línea `##source`, la declaración de `INVDUP` en la cabecera y la marca en
/// esos dos registros (`chr1:10997` y `chr1:26906`); los 438 registros son
/// los mismos y ninguno se separa.
#[test]
fn without_the_new_options_the_output_is_that_of_entrega_6b() {
    let dir = workdir("entrega_6b_identity");
    let drawn = dir.join("drawn");
    fs::create_dir(&drawn).unwrap();
    fs::write(
        drawn.join("config.toml"),
        format!("seed = \"{SEED}\"\n{ENTREGA_6B_SCENARIO}").replace(
            "[reads]\n",
            "[reads]\nquality_read_sd = 0\nquality_base_sd = 0\n",
        ),
    )
    .unwrap();
    let duplications = dir.join("duplications");
    fs::create_dir(&duplications).unwrap();
    write_duplication_cases(&duplications);
    with_divergence(&duplications);
    let mut digests = Vec::new();
    for (name, input) in [("drawn", &drawn), ("duplications", &duplications)] {
        let out = input.join("out");
        run_ok(&input.join("config.toml"), &out, 2);
        for (path, bytes) in frozen_tree(&out) {
            digests.push((name, path.to_string_lossy().into_owned(), fnv1a(&bytes)));
        }
    }
    digests.sort();
    let expected: Vec<(&str, String, u64)> = ENTREGA_6B_DIGESTS
        .iter()
        .map(|(name, path, digest)| (*name, (*path).to_owned(), *digest))
        .collect();
    assert_eq!(digests, expected);
}

/// **Caso límite 66**: sin portadores extra, cada privada la lleva
/// exactamente una copia. Sin matriz ni microsatélites, cada registro de la
/// verdad es una privada (a esta semilla ninguna comparte bases con otra) y
/// lleva un solo alelo alternativo en una sola copia; cuántas lleva cada
/// copia en la verdad es lo que publica `scenario.json`. Muere si el
/// alelo se reparte entre copias o si el recuento publicado no es el de la
/// verdad.
#[test]
fn a_private_variant_is_carried_by_exactly_one_copy() {
    let dir = workdir("private_one_copy");
    let out = run_named(
        &dir,
        "run",
        &format!(
            r#"
            seed = "{SEED}"
            [reference]
            sequences = [{{ id = "c", length = 100000 }}]
            [[populations]]
            id = "P"
            size = 10
            [private]
            snp_mean = 4
            indel_mean = 2
            "#
        ),
        2,
    );
    let scenario = scenario_json(&out);
    let written = records(&out);
    let placed = scenario["counts"]["private"]["placed"].as_u64().unwrap();
    assert!(placed > 80, "{placed}");
    assert_eq!(written.len() as u64, placed);
    let mut per_copy = vec![0_u64; 20];
    for record in &written {
        let mut carried = 0;
        for (column, copies) in alleles(record).iter().enumerate() {
            for (copy, allele) in copies.iter().enumerate() {
                if allele != "0" {
                    assert_eq!(allele, "1", "{record}");
                    carried += 1;
                    per_copy[column * 2 + copy] += 1;
                }
            }
        }
        assert_eq!(carried, 1, "{record}");
    }
    let published: Vec<u64> = scenario["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|i| i["private"]["placed_per_copy"].as_array().unwrap().clone())
        .map(|v| v.as_u64().unwrap())
        .collect();
    assert_eq!(published, per_copy);
}

/// Un escenario con matriz solo de SNP (así una privada que también es un
/// SNP nunca se funde con un registro compartido, y cada registro es un
/// locus) y microsatélites que deslizan; `extra` va antes de `[output]`.
fn shared_scenario(extra: &str) -> String {
    format!(
        r#"
        seed = "{SEED}"
        [reference]
        sequences = [{{ id = "c1", length = 40000 }}, {{ id = "c2", length = 5000 }}]
        [snvs]
        snp_density = 0.02
        [[populations]]
        id = "A"
        size = 6
        frequencies = {{ model = "uniform", min = 0.1, max = 0.6 }}
        [[populations]]
        id = "B"
        size = 4
        inbreeding = 0.3
        frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
        [microsatellites]
        mean_steps = 3.0
        [[microsatellites.planted]]
        motif = "AC"
        per_mb = 800
        mean_extra_copies = 4.0
        {extra}
        [output]
        haplotypes = true
        "#
    )
}

/// **Caso límite 74, primera mitad**: activar las privadas (con y sin
/// portadores extra) no cambia ningún genotipo compartido, de los
/// microsatélites ni de las deleciones estructurales: cada registro sin
/// privadas sale igual con ellas, y los demás son los loci de privadas.
/// Privadas solo de SNP, para que ninguna se funda con un registro
/// compartido. Muere si un locus de portadores gasta azar del flujo de
/// genotipos, si las privadas cambian la matriz o el sorteo de los
/// estructurales, o si se cuentan como sitios de la matriz.
#[test]
fn activating_private_variants_changes_no_shared_genotype() {
    let dir = workdir("private_shared_untouched");
    let deletions = "[structural.deletions]\nmean = 1\nmax_length = 300\n";
    let base_out = run_named(&dir, "base", &shared_scenario(deletions), 2);
    let base = records(&base_out);
    let base_scenario = scenario_json(&base_out);
    assert!(base.iter().filter(|r| r.contains("SVTYPE=DEL")).count() > 5);
    for (name, extra) in [
        ("single", "[private]\nsnp_mean = 15\n"),
        (
            "extra",
            "[private]\nsnp_mean = 15\nmax_extra_carriers = 3\n",
        ),
    ] {
        let out = run_named(
            &dir,
            name,
            &shared_scenario(&format!("{deletions}{extra}")),
            2,
        );
        let written: BTreeSet<String> = records(&out).into_iter().collect();
        for record in &base {
            assert!(written.contains(record), "{name}: {record}");
        }
        let scenario = scenario_json(&out);
        let loci = scenario["counts"]["private"]["loci"].as_u64().unwrap() as usize;
        assert!(loci > 100, "{loci}");
        // Un locus de privadas desaparece si la deleción de su copia anula
        // a su único portador; cada uno que falta es al menos un alelo
        // anulado más que sin privadas.
        let cancelled = |scenario: &serde_json::Value| {
            scenario["counts"]["structural"]["small_alleles_cancelled"]
                .as_u64()
                .unwrap() as usize
        };
        let extra_cancelled = cancelled(&scenario) - cancelled(&base_scenario);
        let missing = base.len() + loci - written.len();
        assert!(
            missing <= extra_cancelled,
            "{name}: {missing} {extra_cancelled}"
        );
        // Los recuentos de la matriz siguen siendo de lo compartido.
        for key in ["sites", "snps", "composite_loci"] {
            assert_eq!(
                scenario["counts"][key], base_scenario["counts"][key],
                "{name}: {key}"
            );
        }
    }
}

/// **Caso límite 74, segunda mitad, y requisito de independencia**: añadir
/// un individuo no cambia nada de los demás, ni sus privadas, ni sus
/// genotipos compartidos, ni sus estructurales, ni su F ni sus tramos: sus
/// haplotipos salen idénticos byte a byte. Sin microsatélites, cuyo abanico
/// depende del número de copias del escenario. Muere si el azar de las
/// privadas, de la F o de los tramos depende del orden o del número de
/// individuos.
///
/// **Con la beta** (caso límite 154, entrega 16), lo mismo: la F de los tres
/// primeros no cambia al añadir un cuarto. Muere si el sorteo de la beta
/// sale de otro flujo que el del individuo.
#[test]
fn adding_an_individual_changes_nothing_of_the_others() {
    for (name, model) in [
        ("uniform", r#"model = "uniform", min = 0.0, max = 0.8"#),
        ("beta", r#"model = "beta", mean = 0.3, sd = 0.2"#),
    ] {
        adding_an_individual_changes_nothing_with(name, model);
    }
}

fn adding_an_individual_changes_nothing_with(name: &str, model: &str) {
    let dir = workdir(&format!("private_add_individual_{name}"));
    let config = |size: usize| {
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            sequences = [{{ id = "c", length = 30000 }}]
            [snvs]
            snps = 200
            indels = 40
            [[populations]]
            id = "A"
            size = {size}
            individual_inbreeding = {{ {model} }}
            frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
            [private]
            snp_mean = 10
            indel_mean = 4
            [roh]
            mean = 2
            min_length = 1000
            max_length = 5000
            [structural.deletions]
            mean = 1
            max_length = 300
            [output]
            haplotypes = true
            "#
        )
    };
    let three = run_named(&dir, "three", &config(3), 2);
    let four = run_named(&dir, "four", &config(4), 2);
    let (small, large) = (scenario_json(&three), scenario_json(&four));
    for index in 0..3 {
        let path = format!("haplotypes/A_{}.fa", index + 1);
        assert_eq!(
            fs::read(three.join(&path)).unwrap(),
            fs::read(four.join(&path)).unwrap(),
            "{path}"
        );
        for key in ["private", "roh", "inbreeding"] {
            assert_eq!(
                small["individuals"][index][key], large["individuals"][index][key],
                "{name}: {key}"
            );
        }
    }
    // Las F sorteadas son de verdad distintas: si todas fueran iguales, la
    // comparación no diría nada.
    let inbreeding: BTreeSet<String> = (0..4)
        .map(|index| large["individuals"][index]["inbreeding"].to_string())
        .collect();
    assert_eq!(inbreeding.len(), 4, "{name}: {inbreeding:?}");
}

/// **Caso límite 73**: un locus de privadas con más de 255 alelos
/// alternativos se rechaza con un mensaje, antes de escribir nada. Con una
/// referencia de 2 pb y 400 haploides, cada *indel* privado solo cabe como
/// inserción anclada en la primera base, con su contenido al azar y una
/// longitud larga (`length_geometric_p = 0,05` en `[snvs]`, que las
/// privadas toman de la matriz).
#[test]
fn a_locus_of_privates_with_more_than_255_alternates_is_rejected() {
    let dir = workdir("private_too_many_alleles");
    let config = dir.join("config.toml");
    fs::write(
        &config,
        format!(
            r#"
            seed = "{SEED}"
            ploidy = 1
            [reference]
            sequences = [{{ id = "c", length = 2 }}]
            [snvs]
            length_geometric_p = 0.05
            [[populations]]
            id = "P"
            size = 400
            frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
            [private]
            indel_mean = 3
            "#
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
    assert!(!result.status.success());
    let error = String::from_utf8_lossy(&result.stderr);
    assert!(
        error.contains("alelos alternativos") && error.contains("[private]"),
        "{error}"
    );
    assert!(!out.exists());
}

/// **Caso límite 76**: con una referencia sin ninguna base A, C, G o T no
/// cabe ninguna privada; el escenario termina, en haploides, con 0
/// colocadas y las pedidas contadas como no colocadas.
#[test]
fn a_reference_without_room_places_no_private_variant() {
    let dir = workdir("private_no_room");
    fs::write(dir.join("ref.fa"), ">c\nNNNNNNNNNNNN\n").unwrap();
    let out = run_named(
        &dir,
        "run",
        &format!(
            r#"
            seed = "{SEED}"
            ploidy = 1
            [reference]
            fasta = "ref.fa"
            [[populations]]
            id = "P"
            size = 5
            [private]
            snp_mean = 3
            indel_mean = 3
            "#
        ),
        1,
    );
    let private = &scenario_json(&out)["counts"]["private"];
    assert_eq!(private["placed"], 0, "{private}");
    assert!(private["not_placed"].as_u64().unwrap() > 10, "{private}");
    assert!(records(&out).is_empty());
}

/// Los registros por `(secuencia, posición)`, con su `REF`, su `INFO` y el
/// alelo (la secuencia, no el índice) de cada copia de cada muestra.
type ByPosition = BTreeMap<(String, usize), (String, String, Vec<Vec<String>>)>;

fn by_position(records: &[String]) -> ByPosition {
    records
        .iter()
        .map(|record| {
            let f: Vec<&str> = record.split('\t').collect();
            let mut sequences = vec![f[3].to_owned()];
            sequences.extend(f[4].split(',').map(str::to_owned));
            let alleles = alleles(record)
                .into_iter()
                .map(|copies| {
                    copies
                        .iter()
                        .map(|a| sequences[a.parse::<usize>().unwrap()].clone())
                        .collect()
                })
                .collect();
            (
                (f[0].to_owned(), f[1].parse().unwrap()),
                (f[3].to_owned(), f[7].to_owned(), alleles),
            )
        })
        .collect()
}

/// Los tramos de cada individuo que publica `scenario.json`, `(secuencia,
/// inicio base 1, fin)`.
fn published_runs(scenario: &serde_json::Value) -> Vec<Vec<(String, usize, usize)>> {
    scenario["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|individual| {
            individual["roh"]["runs"]
                .as_array()
                .unwrap()
                .iter()
                .map(|run| {
                    (
                        run["sequence"].as_str().unwrap().to_owned(),
                        run["start"].as_u64().unwrap() as usize,
                        run["end"].as_u64().unwrap() as usize,
                    )
                })
                .collect()
        })
        .collect()
}

/// **Casos límite 80 y 84**: dentro de un tramo, la copia 2 copia a la 1 en
/// lo sorteado que cae entero dentro; fuera, y en lo que cruza un borde,
/// todo sale como sin tramos (se sortea y luego se sobrescribe). El juez son
/// los tramos que publica `scenario.json` y la salida sin `[roh]`: en cada
/// registro (SNP de la matriz o microsatélite, cuyo registro es su locus) y
/// cada individuo, si el registro cae entero en un tramo suyo, la copia 1 es
/// la de sin tramos y la 2 igual a ella; si no, las dos son las de sin
/// tramos. La semilla da heterocigotos sobrescritos y microsatélites a
/// medias de un borde. Muere si el tramo cambia el flujo de genotipos, si no
/// copia, si copia lo que cruza el borde o si los tramos publicados no son
/// los usados.
#[test]
fn runs_copy_inherited_alleles_and_change_nothing_outside() {
    let dir = workdir("roh_oracle");
    let base = records(&run_named(&dir, "base", &shared_scenario(""), 2));
    let out = run_named(
        &dir,
        "roh",
        &shared_scenario("[roh]\nmean = 6\nmin_length = 1500\nmax_length = 6000\n"),
        2,
    );
    let with_runs = by_position(&records(&out));
    let runs = published_runs(&scenario_json(&out));
    let base = by_position(&base);
    // Un registro puede desaparecer (lo llevaba solo una copia 2 igualada a
    // su copia 1 de referencia), pero no aparecer.
    assert!(with_runs.keys().all(|key| base.contains_key(key)));
    let (mut overwritten, mut crossing, mut inside) = (0, 0, 0);
    for ((contig, start), (reference, info, old_alleles)) in &base {
        let new_alleles = with_runs.get(&(contig.clone(), *start)).map_or_else(
            || vec![vec![reference.clone(); 2]; old_alleles.len()],
            |(new_reference, _, alleles)| {
                assert_eq!(new_reference, reference);
                alleles.clone()
            },
        );
        let end = start + reference.len() - 1;
        for (column, (old, new)) in old_alleles.iter().zip(new_alleles).enumerate() {
            let within = runs[column]
                .iter()
                .any(|(seq, s, e)| seq == contig && s <= start && end <= *e);
            let touching = runs[column]
                .iter()
                .any(|(seq, s, e)| seq == contig && *s <= end && start <= e);
            if within {
                inside += 1;
                assert_eq!(new[0], old[0], "{contig}:{start}");
                assert_eq!(new[1], new[0], "{contig}:{start}");
                overwritten += usize::from(old[1] != old[0]);
            } else {
                assert_eq!(&new, old, "{contig}:{start}");
                crossing += usize::from(touching && info.contains("RUS="));
            }
        }
    }
    assert!(inside > 200, "{inside}");
    assert!(overwritten > 20, "{overwritten}");
    assert!(crossing > 0, "{crossing}");
}

/// **Caso límite 81 y lo que no se toca dentro de un tramo**: con un tramo
/// que cubre la secuencia entera, lo suministrado (cambios por copia), las
/// privadas, los estructurales y los microsatélites sin deslizamiento salen
/// como sin tramo: la verdad y los haplotipos, idénticos byte a byte. Muere
/// si el tramo copia lo fijado o lo de portadores.
#[test]
fn inside_a_run_supplied_private_and_structural_variants_are_untouched() {
    let dir = workdir("roh_untouched");
    write_structural_cases(&dir);
    let config = fs::read_to_string(dir.join("config.toml"))
        .unwrap()
        .replace(
            "[output]",
            "[private]\nsnp_mean = 20\nindel_mean = 5\n[output]",
        );
    let without = run_named(&dir, "without", &config, 1);
    let with = run_named(
        &dir,
        "with",
        &config.replace(
            "[output]",
            "[roh]\nmean = 2\nmin_length = 4000\nmax_length = 4000\n[output]",
        ),
        1,
    );
    let runs = published_runs(&scenario_json(&with));
    assert!(
        runs.iter().all(|r| r == &[("chr1".to_owned(), 1, 4000)]),
        "{runs:?}"
    );
    for path in ["truth.vcf.gz", "haplotypes/I1.fa", "haplotypes/I2.fa"] {
        assert!(
            fs::read(without.join(path)).unwrap() == fs::read(with.join(path)).unwrap(),
            "{path}"
        );
    }
    // Hay heterocigotos de lo suministrado y de las privadas que el tramo
    // habría igualado.
    let heterozygous = records(&with)
        .iter()
        .filter(|r| alleles(r).iter().any(|copies| copies[0] != copies[1]))
        .count();
    assert!(heterozygous > 20, "{heterozygous}");
}

/// **Caso límite 77**: una F por individuo de 0 (`min = max = 0`) da los
/// mismos bytes que sin ella en todo salvo `scenario.json`, que la anota.
/// Muere si la F fija se sortea como uniforme (que nunca devuelve 0 y
/// gastaría una palabra por locus).
#[test]
fn an_individual_inbreeding_of_zero_changes_nothing() {
    let dir = workdir("inbreeding_zero");
    let base = run_named(&dir, "base", &shared_scenario(""), 2);
    let zero = run_named(
        &dir,
        "zero",
        &shared_scenario("").replace(
            "size = 6\n",
            "size = 6\n        individual_inbreeding = { model = \"uniform\", min = 0.0, max = 0.0 }\n",
        ),
        2,
    );
    let (before, after) = (tree(&base), tree(&zero));
    assert_eq!(before.len(), after.len());
    for (path, bytes) in &before {
        if path != Path::new("scenario.json") {
            assert!(bytes == &after[path], "{}", path.display());
        }
    }
    let scenario = scenario_json(&zero);
    assert_eq!(scenario["individuals"][0]["inbreeding"], 0.0);
    // La población B, sin F propia, anota la suya.
    assert_eq!(scenario["individuals"][6]["inbreeding"], 0.3);
}

/// **Caso límite 77, F = 1**: todos los loci sorteados de los individuos de
/// la población con F propia 1 son homocigotos, también los
/// microsatélites; la otra población, sin ella, tiene heterocigotos. Muere
/// si los microsatélites (o la matriz) siguen usando la F de la población.
#[test]
fn an_individual_inbreeding_of_one_makes_every_locus_homozygous() {
    let dir = workdir("inbreeding_one");
    let out = run_named(
        &dir,
        "one",
        &shared_scenario("").replace(
            "size = 6\n",
            "size = 6\n        individual_inbreeding = { model = \"uniform\", min = 1.0, max = 1.0 }\n",
        ),
        2,
    );
    let written = records(&out);
    let repeats = written.iter().filter(|r| r.contains("RUS=")).count();
    assert!(repeats > 10, "{repeats}");
    let mut heterozygous_b = 0;
    for record in &written {
        for (column, copies) in alleles(record).iter().enumerate() {
            if column < 6 {
                assert_eq!(copies[0], copies[1], "{record}");
            } else {
                heterozygous_b += usize::from(copies[0] != copies[1]);
            }
        }
    }
    assert!(heterozygous_b > 50, "{heterozygous_b}");
}

/// **Caso límite 78 y F realizada frente a la pedida**: con todos los sitios
/// a frecuencia 0,5, la heterocigosis esperada de un individuo con F es
/// `0,5 (1 − F)`; la F estimada de cada uno, `1 − het / (0,5 × sitios)`,
/// cae a menos de cuatro desviaciones de la que publica `scenario.json` (con
/// 6000 sitios, la desviación es como mucho 0,013), y las F sorteadas
/// difieren entre individuos. Muere si la verdad usa otra F que la
/// publicada o la de la población.
///
/// **Con la beta** (caso límite 154, entrega 16: la F de
/// `individuals[].inbreeding` es la que usa el sorteo de genotipos), lo
/// mismo con `mean = 0,4` y `sd = 0,25`. Muere si `scenario.json` anota otra
/// F que la usada (por ejemplo, `mean`).
#[test]
fn each_individual_follows_its_published_inbreeding() {
    for (name, model) in [
        ("uniform", r#"model = "uniform", min = 0.0, max = 0.8"#),
        ("beta", r#"model = "beta", mean = 0.4, sd = 0.25"#),
    ] {
        each_individual_follows_its_published_inbreeding_with(name, model);
    }
}

fn each_individual_follows_its_published_inbreeding_with(name: &str, model: &str) {
    let dir = workdir(&format!("inbreeding_realized_{name}"));
    let out = run_named(
        &dir,
        "run",
        &format!(
            r#"
            seed = "{SEED}"
            [reference]
            sequences = [{{ id = "c", length = 300000 }}]
            [snvs]
            snps = 6000
            [[populations]]
            id = "P"
            size = 24
            inbreeding = 0.5
            individual_inbreeding = {{ {model} }}
            frequencies = {{ model = "spectrum", components = [{{ fixed = 0.5, weight = 1 }}] }}
            "#
        ),
        3,
    );
    let scenario = scenario_json(&out);
    let sites = scenario["counts"]["sites"].as_u64().unwrap() as f64;
    assert_eq!(sites, 6000.0);
    let mut heterozygous = [0_u64; 24];
    for record in records(&out) {
        for (column, copies) in alleles(&record).iter().enumerate() {
            heterozygous[column] += u64::from(copies[0] != copies[1]);
        }
    }
    let published: Vec<f64> = scenario["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i["inbreeding"].as_f64().unwrap())
        .collect();
    for (column, f) in published.iter().enumerate() {
        let estimate = 1.0 - heterozygous[column] as f64 / (0.5 * sites);
        assert!(
            (estimate - f).abs() < 4.0 / sites.sqrt(),
            "{name} {column}: {estimate} vs {f}"
        );
    }
    let spread = published.iter().fold(0.0_f64, |m, f| m.max(*f))
        - published.iter().fold(1.0_f64, |m, f| m.min(*f));
    assert!(spread > 0.4, "{name}: {published:?}");
}

/// **Reproducibilidad con lo nuevo**: con privadas, portadores extra, F por
/// individuo y tramos sobre el escenario sorteado de la entrega 6b, 1 y 8
/// hilos dan los mismos bytes en todas las salidas. Desde la entrega 16
/// (caso límite 154), la población A lleva la F uniforme y la B, la beta.
#[test]
fn the_new_options_give_identical_bytes_with_one_and_eight_threads() {
    let dir = workdir("private_reproducibility");
    let config = format!("seed = \"{SEED}\"\n{ENTREGA_6B_SCENARIO}")
        .replace(
            "size = 7\n",
            "size = 7\nindividual_inbreeding = { model = \"uniform\", min = 0.0, max = 0.6 }\n",
        )
        .replace(
            "size = 4\n",
            "size = 4\nindividual_inbreeding = { model = \"beta\", mean = 0.3, sd = 0.2 }\n",
        )
        .replace(
            "[output]",
            "[private]\nsnp_mean = 20\nindel_per_mb = 400\nmax_extra_carriers = 3\n\
             [roh]\nmean = 2\nmin_length = 1000\nmax_length = 6000\n[output]",
        );
    let one = tree(&run_named(&dir, "one", &config, 1));
    let eight = tree(&run_named(&dir, "eight", &config, 8));
    assert_eq!(one.len(), 4 + 11 + 22);
    assert_eq!(
        one.keys().collect::<Vec<_>>(),
        eight.keys().collect::<Vec<_>>()
    );
    for (path, bytes) in &one {
        assert!(bytes == &eight[path], "{}", path.display());
    }
    let scenario: serde_json::Value =
        serde_json::from_slice(&one[Path::new("scenario.json")]).unwrap();
    assert_eq!(
        scenario["parameters"]["populations"][1]["individual_inbreeding"]["model"],
        "beta"
    );
    assert!(
        scenario["counts"]["private"]["extra_carriers"]
            .as_u64()
            .unwrap()
            > 100
    );
    assert!(
        scenario["counts"]["roh"]["runs_after_merging"]
            .as_u64()
            .unwrap()
            > 5
    );
}

/// **Los portadores extra son de la población del de origen y nunca el
/// propio de origen** (F1-PRIV-02; hallazgos medios de la revisión de la
/// entrega 7). Tres poblaciones (6, 3 y 1 individuos), 2 Mb y hasta 4
/// portadores extra, en diploides y triploides: en cada registro, todas las
/// copias que llevan un mismo alelo son de individuos de una sola población
/// y de individuos distintos (ninguna privada queda homocigota), y las de la
/// población de un solo individuo no tienen portadores extra. A estas
/// semillas, ninguna privada de origen coincide por azar con otra. Muere si
/// los candidatos se toman de todos los individuos o si el de origen puede
/// ser candidato.
#[test]
fn extra_carriers_are_other_individuals_of_the_origin_population() {
    let dir = workdir("private_extra_population");
    for ploidy in [2_usize, 3] {
        let out = run_named(
            &dir,
            &format!("p{ploidy}"),
            &format!(
                r#"
                seed = "{SEED}"
                ploidy = {ploidy}
                [reference]
                sequences = [{{ id = "c1", length = 2000000 }}, {{ id = "c2", length = 500 }}]
                [[populations]]
                id = "A"
                size = 6
                [[populations]]
                id = "B"
                size = 3
                [[populations]]
                id = "C"
                size = 1
                [private]
                snp_mean = 30
                indel_mean = 30
                max_extra_carriers = 4
                "#
            ),
            4,
        );
        let scenario = scenario_json(&out);
        let population: Vec<String> = scenario["individuals"]
            .as_array()
            .unwrap()
            .iter()
            .map(|i| i["population"].as_str().unwrap().to_owned())
            .collect();
        let extra = scenario["counts"]["private"]["extra_carriers"]
            .as_u64()
            .unwrap();
        assert!(extra > 500, "{extra}");
        let mut shared_with_c = 0;
        for record in records(&out) {
            let mut carriers: BTreeMap<String, Vec<usize>> = BTreeMap::new();
            for (column, copies) in alleles(&record).iter().enumerate() {
                assert_eq!(copies.len(), ploidy);
                for allele in copies {
                    if allele != "0" {
                        carriers.entry(allele.clone()).or_default().push(column);
                    }
                }
            }
            for (allele, columns) in carriers {
                let populations: BTreeSet<&String> =
                    columns.iter().map(|c| &population[*c]).collect();
                assert_eq!(populations.len(), 1, "{allele}: {record}");
                let individuals: BTreeSet<&usize> = columns.iter().collect();
                assert_eq!(individuals.len(), columns.len(), "homocigota: {record}");
                if populations.contains(&"C".to_owned()) {
                    shared_with_c += usize::from(columns.len() > 1);
                }
            }
        }
        assert_eq!(shared_with_c, 0);
    }
}

/// Tramos `(secuencia, inicio, fin)` en base 1 y cerrados, fundidos los que
/// se solapan o se tocan: el juez independiente de la fusión.
fn merge_closed(mut runs: Vec<(String, usize, usize)>) -> Vec<(String, usize, usize)> {
    runs.sort();
    let mut merged: Vec<(String, usize, usize)> = Vec::new();
    for (seq, start, end) in runs {
        match merged.last_mut() {
            Some(last) if last.0 == seq && start <= last.2 + 1 => last.2 = last.2.max(end),
            _ => merged.push((seq, start, end)),
        }
    }
    merged
}

/// Escribe la lista de tramos `dir/tramos.tsv`: `(individuo, secuencia,
/// inicio, fin)`.
fn write_roh_list(dir: &Path, rows: &[(String, String, usize, usize)]) {
    let mut text = String::from("individual\tsequence\tstart\tend\n");
    for (id, seq, start, end) in rows {
        text.push_str(&format!("{id}\t{seq}\t{start}\t{end}\n"));
    }
    fs::write(dir.join("tramos.tsv"), text).unwrap();
}

/// **Caso límite 110, los bordes, y lo que copia un tramo de la lista**
/// (F1-IND-07): sin sorteo, cuatro tramos de la lista del primer individuo
/// tienen en su borde un SNP en el que es heterocigoto sin tramos: uno acaba
/// justo en él y otro empieza justo en él (los dos lo cubren y lo copian), y
/// otro acaba justo antes y otro empieza justo después (no lo cubren y sigue
/// heterocigoto); y un tramo de otro individuo acaba en la última base de su
/// secuencia. El juez son los tramos **escritos en la lista**, no los
/// publicados: en cada registro y cada individuo, dentro de un tramo la
/// copia 2 es la 1 de sin tramos, y fuera todo es como sin tramos. Los
/// publicados son los de la lista, y `scenario.json` cuenta las filas en
/// `listed` (todas, también las repetidas o contiguas, que se publican
/// fundidas), sin sorteo y con los parámetros a `null`. Muere si el fin pierde
/// o gana una base al pasar a base 0 (el fin en base 1 cerrado es el
/// semiabierto, sin restar uno), si el inicio no baja una base o baja dos.
#[test]
fn listed_runs_copy_inherited_alleles_exactly_within_their_borders() {
    let dir = workdir("roh_list_borders");
    let base_out = run_named(&dir, "base", &shared_scenario(""), 2);
    let base = by_position(&records(&base_out));
    let ids: Vec<String> = scenario_json(&base_out)["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i["id"].as_str().unwrap().to_owned())
        .collect();
    // SNP de c1 (REF de una base, fuera de los microsatélites) en los que el
    // primer individuo es heterocigoto, separados por 3000 bases o más.
    let mut snps: Vec<usize> = Vec::new();
    for ((contig, position), (reference, info, alleles)) in &base {
        if contig == "c1"
            && reference.len() == 1
            && !info.contains("RUS=")
            && alleles[0][0] != alleles[0][1]
            && *position > 500
            && snps.last().is_none_or(|last| position - last >= 3000)
        {
            snps.push(*position);
        }
    }
    assert!(snps.len() >= 4, "{snps:?}");
    let (p1, p2, q1, q2) = (snps[0], snps[1], snps[2], snps[3]);
    let first = ids[0].clone();
    let last = ids[ids.len() - 1].clone();
    let row =
        |id: &str, seq: &str, start: usize, end: usize| (id.to_owned(), seq.to_owned(), start, end);
    let rows = vec![
        row(&first, "c1", p1 - 300, p1),
        row(&first, "c1", p2 - 300, p2 - 1),
        row(&first, "c1", q1, q1 + 300),
        row(&first, "c1", q2 + 1, q2 + 300),
        row(&last, "c2", 4001, 5000),
        // Filas de la lista que se repiten o se tocan entre sí: se cuentan
        // todas en `listed` y se publican fundidas en un tramo (hallazgo
        // medio de la revisión de la entrega 11).
        row(&last, "c2", 4001, 5000),
        row(&last, "c2", 3901, 4000),
    ];
    write_roh_list(&dir, &rows);
    let out = run_named(
        &dir,
        "listed",
        &shared_scenario("[roh]\nlist = \"tramos.tsv\"\n"),
        2,
    );
    let document = scenario_json(&out);
    let with_runs = by_position(&records(&out));
    let listed: Vec<Vec<(String, usize, usize)>> = ids
        .iter()
        .map(|id| {
            merge_closed(
                rows.iter()
                    .filter(|r| &r.0 == id)
                    .map(|r| (r.1.clone(), r.2, r.3))
                    .collect(),
            )
        })
        .collect();
    assert_eq!(published_runs(&document), listed);
    let counts = &document["counts"]["roh"];
    assert_eq!(
        (&counts["listed"], &counts["drawn"]),
        (&7.into(), &0.into())
    );
    assert_eq!(
        published_runs(&document)[ids.len() - 1],
        [("c2".to_owned(), 3901, 5000)]
    );
    let parameters = &document["parameters"]["roh"];
    assert_eq!(parameters["list"], "tramos.tsv");
    assert!(parameters["poisson_mean_per_individual"].is_null());

    let (mut inside, mut overwritten) = (0, 0);
    for ((contig, start), (reference, _, old_alleles)) in &base {
        let new_alleles = with_runs.get(&(contig.clone(), *start)).map_or_else(
            || vec![vec![reference.clone(); 2]; old_alleles.len()],
            |(_, _, alleles)| alleles.clone(),
        );
        let end = start + reference.len() - 1;
        for (column, (old, new)) in old_alleles.iter().zip(new_alleles).enumerate() {
            let within = listed[column]
                .iter()
                .any(|(seq, s, e)| seq == contig && s <= start && end <= *e);
            if within {
                inside += 1;
                assert_eq!(new[0], old[0], "{contig}:{start}");
                assert_eq!(new[1], new[0], "{contig}:{start} {column}");
                overwritten += usize::from(old[1] != old[0]);
            } else {
                assert_eq!(&new, old, "{contig}:{start} {column}");
            }
        }
    }
    assert!(inside > 15 && overwritten >= 2, "{inside} {overwritten}");
    // Los cuatro SNP de los bordes, explícitamente.
    let first_copies = |position: usize| {
        with_runs
            .get(&("c1".to_owned(), position))
            .map(|(_, _, alleles)| alleles[0].clone())
    };
    for position in [p1, q1] {
        if let Some(copies) = first_copies(position) {
            assert_eq!(copies[0], copies[1], "{position} debe estar cubierto");
        }
    }
    for position in [p2, q2] {
        let copies = first_copies(position).unwrap();
        assert_ne!(copies[0], copies[1], "{position} no debe estar cubierto");
    }
}

/// **Caso límite 109**: con sorteo y lista, los tramos sorteados son los de
/// sin lista (el flujo `roh` no se toca) y los de la lista se funden con
/// ellos: uno pisa un tramo sorteado de un individuo y otro toca por delante
/// (acaba justo en la base anterior) uno de otro individuo. Los publicados
/// son la unión fundida, calculada aquí aparte; `drawn` y `not_placed` no
/// cambian y `listed` cuenta las filas. Muere si la lista sustituye a lo
/// sorteado, si no se funde (o solo se funde lo que se solapa) y si leer la
/// lista gasta azar del flujo de los tramos.
#[test]
fn listed_runs_merge_with_the_drawn_ones_and_leave_the_draw_alone() {
    let dir = workdir("roh_list_merge");
    let draw = "[roh]\nmean = 3\nmin_length = 1500\nmax_length = 3000\n";
    let drawn_out = run_named(&dir, "drawn", &shared_scenario(draw), 2);
    let drawn_document = scenario_json(&drawn_out);
    let drawn = published_runs(&drawn_document);
    let ids: Vec<String> = drawn_document["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i["id"].as_str().unwrap().to_owned())
        .collect();
    let length = |seq: &str| if seq == "c1" { 40_000 } else { 5000 };
    // Un tramo que pisa el primer sorteado del primer individuo con
    // alguno, y otro que toca por delante el primero que empiece después de
    // la base 300 de otro individuo.
    let (overlapped, (seq, start, end)) = drawn
        .iter()
        .enumerate()
        .find_map(|(column, runs)| runs.first().map(|run| (column, run.clone())))
        .unwrap();
    let mut rows = vec![(
        ids[overlapped].clone(),
        seq.clone(),
        start + 100,
        (end + 500).min(length(&seq)),
    )];
    let (touched, (seq, start, _)) = drawn
        .iter()
        .enumerate()
        .filter(|(column, _)| *column != overlapped)
        .find_map(|(column, runs)| {
            runs.iter()
                .find(|run| run.1 > 300)
                .map(|run| (column, run.clone()))
        })
        .unwrap();
    rows.push((ids[touched].clone(), seq, start - 200, start - 1));
    write_roh_list(&dir, &rows);
    let out = run_named(
        &dir,
        "both",
        &shared_scenario(&format!("{draw}list = \"tramos.tsv\"\n")),
        2,
    );
    let document = scenario_json(&out);
    let expected: Vec<Vec<(String, usize, usize)>> = ids
        .iter()
        .zip(&drawn)
        .map(|(id, runs)| {
            let mut all = runs.clone();
            all.extend(
                rows.iter()
                    .filter(|r| &r.0 == id)
                    .map(|r| (r.1.clone(), r.2, r.3)),
            );
            merge_closed(all)
        })
        .collect();
    let published = published_runs(&document);
    assert_eq!(published, expected);
    // Los dos tramos de la lista se fundieron: ninguno queda suelto.
    assert_eq!(published[overlapped].len(), drawn[overlapped].len());
    assert_eq!(published[touched].len(), drawn[touched].len());
    let (before, after) = (&drawn_document["counts"]["roh"], &document["counts"]["roh"]);
    assert_eq!(before["drawn"], after["drawn"]);
    assert_eq!(before["not_placed"], after["not_placed"]);
    assert!(before.get("listed").is_none());
    assert_eq!(after["listed"], 2);
    assert!(drawn_document["parameters"]["roh"].get("list").is_none());
    assert_eq!(
        document["parameters"]["roh"]["poisson_mean_per_individual"],
        3.0
    );
}

/// **Caso límite 110, de punta a punta**: un individuo que no existe en la
/// lista es un error con la ruta del fichero y la línea, sin salida.
#[test]
fn a_wrong_listed_run_stops_the_run_with_file_and_line() {
    let dir = workdir("roh_list_error");
    write_roh_list(
        &dir,
        &[
            ("A_1".to_owned(), "c1".to_owned(), 1, 100),
            ("Z_9".to_owned(), "c1".to_owned(), 1, 100),
        ],
    );
    let config = dir.join("bad.toml");
    fs::write(&config, shared_scenario("[roh]\nlist = \"tramos.tsv\"\n")).unwrap();
    let target = dir.join("bad");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        target.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        stderr.contains("tramos.tsv") && stderr.contains("línea 3") && stderr.contains("«Z_9»"),
        "{stderr}"
    );
    assert!(!target.exists());
}

/// **Caso límite 151: desviación nula.** Una beta con `mean = 0,3` y
/// `sd = 0` da a la población A la F 0,3 exacta, sin sorteo: haplotipos,
/// verdad y lecturas salen idénticos byte a byte a los de la uniforme con
/// `min = max = 0,3`, y en `scenario.json` solo cambian los parámetros de
/// `individual_inbreeding` de A (cada individuo anota 0,3). Muere si
/// `sd = 0` sortea (saldría otra F o `NaN`) o si la F es otra que `mean`.
/// Que no se gaste azar no se ve aquí, porque el flujo `inbreeding` solo
/// sirve para la F: lo comprueba la prueba unitaria
/// `a_zero_sd_gives_the_mean_without_drawing`.
#[test]
fn a_beta_with_zero_sd_is_the_fixed_uniform() {
    let dir = workdir("inbreeding_beta_zero_sd");
    let with = |model: &str| {
        shared_scenario("[reads]\ncoverage = 2\n").replace(
            "size = 6\n",
            &format!("size = 6\n        individual_inbreeding = {{ {model} }}\n"),
        )
    };
    let uniform = run_named(
        &dir,
        "uniform",
        &with(r#"model = "uniform", min = 0.3, max = 0.3"#),
        2,
    );
    let beta = run_named(
        &dir,
        "beta",
        &with(r#"model = "beta", mean = 0.3, sd = 0.0"#),
        2,
    );
    let (before, after) = (tree(&uniform), tree(&beta));
    assert_eq!(
        before.keys().collect::<Vec<_>>(),
        after.keys().collect::<Vec<_>>()
    );
    assert!(before.keys().any(|path| path.starts_with("reads")));
    for (path, bytes) in &before {
        if path != Path::new("scenario.json") {
            assert!(bytes == &after[path], "{}", path.display());
        }
    }
    let (mut first, mut second) = (scenario_json(&uniform), scenario_json(&beta));
    assert_eq!(
        second["parameters"]["populations"][0]["individual_inbreeding"],
        serde_json::json!({"model": "beta", "mean": 0.3, "sd": 0.0})
    );
    for index in 0..6 {
        assert_eq!(second["individuals"][index]["inbreeding"], 0.3);
    }
    for document in [&mut first, &mut second] {
        document["parameters"]["populations"][0]["individual_inbreeding"] = serde_json::Value::Null;
    }
    assert_eq!(first, second);
}

/// **Caso límite 153: desviación cerca de su máximo.** Con `mean = 0,5` y
/// `sd = 0,4999` (`α = β ≈ 0,0002`), `gps run` termina y cada individuo
/// anota una F numérica en `[0, 1]` (un `NaN` saldría como `null`); casi
/// todas son 0 o 1 exactos, y hay de las dos. Con 40 individuos, que todos
/// caigan del mismo lado tiene probabilidad 2⁻³⁹. Muere si el sorteo da
/// `NaN` o se sale de `[0, 1]`.
#[test]
fn a_beta_with_sd_near_its_maximum_runs_and_gives_valid_inbreeding() {
    let dir = workdir("inbreeding_beta_extreme");
    let out = run_named(
        &dir,
        "run",
        &shared_scenario("").replace(
            "size = 6\n",
            "size = 40\n        individual_inbreeding = { model = \"beta\", mean = 0.5, sd = 0.4999 }\n",
        ),
        2,
    );
    let scenario = scenario_json(&out);
    let values: Vec<f64> = scenario["individuals"].as_array().unwrap()[..40]
        .iter()
        .map(|i| i["inbreeding"].as_f64().expect("a number, not NaN"))
        .collect();
    assert!(values.iter().all(|f| (0.0..=1.0).contains(f)), "{values:?}");
    let low = values.iter().filter(|f| **f < 1e-6).count();
    let high = values.iter().filter(|f| **f > 1.0 - 1e-6).count();
    assert!(low + high >= 38 && low > 0 && high > 0, "{values:?}");
}

/// **Caso límite 152, de punta a punta**: una beta fuera de sus límites
/// para `gps run` con un error de configuración que nombra la población y
/// la condición, sin salida.
#[test]
fn a_beta_out_of_its_limits_stops_the_run() {
    let dir = workdir("inbreeding_beta_error");
    let config = dir.join("bad.toml");
    fs::write(
        &config,
        shared_scenario("").replace(
            "size = 6\n",
            "size = 6\n        individual_inbreeding = { model = \"beta\", mean = 0.5, sd = 0.5 }\n",
        ),
    )
    .unwrap();
    let target = dir.join("bad");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        target.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        stderr.contains("la población «A»") && stderr.contains("sd² < mean × (1 − mean)"),
        "{stderr}"
    );
    assert!(!target.exists());
}
