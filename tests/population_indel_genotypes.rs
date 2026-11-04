//! **Entrega 2 del plan de *indels* poblacionales**: las filas *indel* de la
//! matriz se sortean, se aplican a las copias y se publican en las
//! estadísticas, la verdad y el VCF (pasos F2.2.20 a F2.2.23 de
//! `design/plan-implementacion-indels-poblacionales-0.1.md`).
//!
//! # Qué se comprueba, y contra qué
//!
//! Ninguna comprobación compara el programa consigo mismo. Las referencias se
//! escriben aquí, base a base donde importa, y lo esperado se calcula en la
//! prueba:
//!
//! - **Un alelo por copia** (F2.2.20 (a)). Un locus compuesto saturado —una
//!   deleción de tres bases y un SNV en su ancla, con 0,5 cada uno, de modo que
//!   la referencia tiene frecuencia cero— en ploidía 10 y 30 individuos. Cada
//!   copia, reconstruida aquí desde las piezas de la verdad, tiene que ser
//!   **exactamente** la de la deleción o la del SNV: un sorteo por fila daría
//!   copias con los dos y copias con ninguno (una de cada cuatro, cada una).
//! - **El orden de aplicación** (F2.2.20 (b)). Seis filas fijadas
//!   (`alt_af = 1`) en una secuencia, con inserciones a la izquierda de
//!   deleciones y una pegada a la deleción siguiente; cada copia se compara con
//!   la referencia editada **aquí** de derecha a izquierda en coordenadas de la
//!   referencia. En orden creciente, cada inserción desplazaría las deleciones
//!   de su derecha.
//! - **Los cuatro esquemas** (F2.2.21): el validador externo acepta las
//!   estadísticas por locus compuesto con un documento general v2 y con uno
//!   v4, y rechaza una `N`.
//! - **Las probabilidades genotípicas publicadas** (F2.2.20 (c)) son las de
//!   REQ-EVO-47/48 calculadas aquí, con `F` en un diploide y Hardy-Weinberg en
//!   un tetraploide, sobre frecuencias de fracciones binarias exactas.
//! - **Los ámbitos del sorteo llevan el tramo** (DTC-105): cada copia se
//!   reproduce aquí desde las primitivas públicas de azar con el `REF` del
//!   tramo y los alelos expresados sobre él.
//! - **Con detección** (F2.2.20 (d)), un *indel* fijado a la izquierda de un
//!   microsatélite no impide colocar sus alelos, y la copia es la referencia
//!   con el *indel* y el alelo de repetición en su sitio.
//! - **Las estadísticas por locus compuesto** (F2.2.21): el `REF` del tramo, los
//!   alelos sobre el tramo y los recuentos, que se cuentan aquí en las copias.
//! - **La verdad** (F2.2.22): el caso SNP de una posición compartida con una
//!   fila *indel* lleva solo los alternativos de las filas SNV, y cada *indel*
//!   es un evento por copia con procedencia `matrix`.
//! - **El VCF** (F2.2.23): un *indel* aislado publica exactamente su fila; el
//!   locus compuesto sale en un registro fundido; cada copia reconstruida aquí
//!   desde el `GT` es la de la verdad; `bcftools norm` 1.24 no cambia nada; y
//!   el juez semántico rechaza un `GT` alterado.
//! - **La retirada por *indel* en el juez de los recursos publicados** (nota
//!   del 03/11/2026 de la entrega 2): una deleción anclada antes de un
//!   microsatélite detectado lo retira en una ejecución con individuos, y el
//!   juez completo del paquete reconstruye esa retirada.
//!
//! La tabla de mutaciones que estas pruebas matan está al final del fichero.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use genome_population_simulator::application::load_and_validate_config;
use genome_population_simulator::diagnostics::Diagnostic;
use genome_population_simulator::execution::execute_validated_config;
use genome_population_simulator::identity::ReferenceId;
use genome_population_simulator::randomness::{
    RuntimeSubseedScope, derive_subseed, hwe_composition, phase_permutation,
};
use genome_population_simulator::results::resolve_manifest_reference;
use genome_population_simulator::vcf_semantic_validation::validate_published_vcf_semantics;
use serde_json::Value;

static NONCE: AtomicU64 = AtomicU64::new(0);
const SEED: &str = "1111111111111111111111111111111111111111111111111111111111111111";
const SLIPPAGE: &str = "[reference.repeat_detection]\n\n\
     [reference.repeat_detection.slippage]\nmodel = \"stepwise\"\nmean_events = 1.0\n\n";
const VCF: &str = "[vcf_output]\nmode = \"text\"\n";

// ---------------------------------------------------------------------------
// Escenarios: referencia, matriz y documento, escritos aquí.
// ---------------------------------------------------------------------------

/// Fondo sin tiradas: ninguna base repite la anterior ni la de dos atrás, de
/// modo que la detección no encuentra nada que no se plante.
fn background(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    let mut bases: Vec<u8> = Vec::with_capacity(length);
    while bases.len() < length {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let candidate = b"ACGT"[usize::try_from(state % 4).expect("two bits")];
        let n = bases.len();
        if (n >= 1 && bases[n - 1] == candidate) || (n >= 2 && bases[n - 2] == candidate) {
            continue;
        }
        bases.push(candidate);
    }
    bases
}

/// Escribe `text` desde la base `position` (base uno).
fn set(bases: &mut [u8], position: usize, text: &str) {
    bases[position - 1..position - 1 + text.len()].copy_from_slice(text.as_bytes());
}

struct Root(PathBuf);

impl Root {
    fn new(label: &str) -> Self {
        let path = std::env::temp_dir().join(format!(
            "gps-indel-genotypes-{label}-{}-{}",
            std::process::id(),
            NONCE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&path).expect("temporary root");
        Self(path)
    }

    fn published(&self) -> PathBuf {
        self.0.join("published")
    }
}

impl Drop for Root {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Una población inicial con sus individuos `<prefijo>1..=count`.
fn population(id: &str, ploidy: u8, count: usize, model: &str) -> String {
    let ids = (1..=count)
        .map(|index| format!("\"{id}-{index}\""))
        .collect::<Vec<_>>()
        .join(", ");
    format!(
        "[[initial_populations]]\npopulation_id = \"{id}\"\nindividual_count = {count}\n\
         ploidy = {ploidy}\n{model}\nindividual_ids = [{ids}]\n\n"
    )
}

const HWE: &str = "genotype_model = \"hwe\"";

/// Escribe la referencia, la matriz (`contig pos ref alt pop af`) y un
/// documento general v4, y ejecuta la simulación.
fn run_scenario(
    root: &Root,
    sequence: &[u8],
    rows: &[&str],
    reference_tail: &str,
    tail: &str,
) -> Result<(), Diagnostic> {
    run_scenario_with_version(root, "4", sequence, rows, reference_tail, tail)
}

/// Lo mismo, con la versión del documento general que se pida.
fn run_scenario_with_version(
    root: &Root,
    version: &str,
    sequence: &[u8],
    rows: &[&str],
    reference_tail: &str,
    tail: &str,
) -> Result<(), Diagnostic> {
    let mut fasta = String::from(">chr1\n");
    for chunk in sequence.chunks(60) {
        fasta.push_str(std::str::from_utf8(chunk).expect("ASCII"));
        fasta.push('\n');
    }
    fs::write(root.0.join("reference.fa"), fasta).expect("FASTA");
    let mut matrix = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
    for row in rows {
        matrix.push_str(&row.replace(' ', "\t"));
        matrix.push('\n');
    }
    fs::write(root.0.join("snvs.tsv"), matrix).expect("matrix");
    let config = root.0.join("general.toml");
    fs::write(
        &config,
        format!(
            "config_kind = \"general\"\nschema_version = \"{version}\"\nseed = \"{SEED}\"\n\n\
             [population_snvs]\nmode = \"supplied\"\ninput_path = \"snvs.tsv\"\n\n\
             [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
             [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = {}\n\n\
             {reference_tail}{tail}",
            sequence.len()
        ),
    )
    .expect("configuration");
    let effective = load_and_validate_config(&config)?;
    execute_validated_config(&effective, &root.published()).map(|_| ())
}

fn published_json(root: &Root, name: &str) -> Value {
    serde_json::from_slice(&fs::read(root.published().join(name)).expect(name)).expect("JSON")
}

fn truth_lines(root: &Root) -> Vec<Value> {
    fs::read_to_string(root.published().join("outputs/truth.jsonl"))
        .expect("truth")
        .lines()
        .map(|line| serde_json::from_str(line).expect("JSON line"))
        .collect()
}

/// Cada copia según las piezas de `truth.jsonl`, por (individuo, índice de
/// copia): la referencia con sus SNV, sin lo borrado, con lo insertado y con
/// los alelos de repetición.
fn copies_from_truth(root: &Root, reference: &[u8]) -> BTreeMap<(String, u64), Vec<u8>> {
    let mut copies = BTreeMap::new();
    for record in truth_lines(root) {
        if record["record_type"] != "haplotype_copy" {
            continue;
        }
        let mut sequence = Vec::new();
        for piece in record["current_pieces"].as_array().expect("pieces") {
            match piece["kind"].as_str().expect("kind") {
                "source" => {
                    let start = piece["source"]["start"].as_u64().expect("start") as usize;
                    let end = piece["source"]["end"].as_u64().expect("end") as usize;
                    let mut bases = reference[start..end].to_vec();
                    for snp in piece["snps"].as_array().expect("snps") {
                        let position = snp["position"].as_u64().expect("position") as usize;
                        bases[position - start] =
                            snp["alternate"].as_str().expect("alternate").as_bytes()[0];
                    }
                    sequence.extend(bases);
                }
                "inserted" | "repeat_allele" => {
                    sequence.extend(piece["bases"].as_str().expect("bases").bytes());
                }
                other => panic!("pieza desconocida {other}"),
            }
        }
        copies.insert(
            (
                record["identity"]["individual_id"]
                    .as_str()
                    .expect("individual")
                    .to_owned(),
                record["identity"]["copy_index"].as_u64().expect("copy"),
            ),
            sequence,
        );
    }
    copies
}

/// Una edición de la referencia en forma VCF anclada (base uno), aplicada
/// **aquí**: el oráculo de lo que una copia debe llevar.
#[derive(Clone, Copy)]
struct Edit<'a> {
    position: usize,
    reference: &'a str,
    alternate: &'a str,
}

/// La referencia con `edits` aplicadas **de derecha a izquierda**, de modo que
/// cada una se aplica en coordenadas de la referencia sin aritmética: lo que
/// cambia de longitud queda siempre a la derecha de lo que falta por aplicar.
fn edited(reference: &[u8], edits: &[Edit<'_>]) -> Vec<u8> {
    let mut ordered = edits.to_vec();
    ordered.sort_by_key(|edit| std::cmp::Reverse(edit.position));
    let mut sequence = reference.to_vec();
    for edit in ordered {
        let start = edit.position - 1;
        let end = start + edit.reference.len();
        assert_eq!(
            &sequence[start..end],
            edit.reference.as_bytes(),
            "la edición de la prueba en {} no casa con la referencia",
            edit.position
        );
        sequence.splice(start..end, edit.alternate.bytes());
    }
    sequence
}

fn edit<'a>(position: usize, reference: &'a str, alternate: &'a str) -> Edit<'a> {
    Edit {
        position,
        reference,
        alternate,
    }
}

// ---------------------------------------------------------------------------
// F2.2.20 (a): un alelo por copia.
// ---------------------------------------------------------------------------

/// `chr1` de 600 bases con `TCGA` en 200-203: la deleción `200 TCGA>T` borra
/// `CGA` tras el ancla `T` (A ≠ T: alineada) y el SNV `200 T>G` cae en su
/// ancla. Las dos filas comparten la base 200 y forman un locus compuesto.
fn saturated_reference() -> Vec<u8> {
    let mut chr1 = background(0x9E37_79B9_7F4A_7C15, 600);
    set(&mut chr1, 200, "TCGA");
    chr1
}

/// **Cada copia lleva uno solo de los alelos del locus compuesto.** Con 0,5 y
/// 0,5 la referencia tiene frecuencia cero, así que cada una de las 300 copias
/// es la de la deleción o la del SNV, y nunca las dos ni ninguna. Un sorteo
/// por fila daría las dos en una copia de cada cuatro y ninguna en otra de
/// cada cuatro: con 300 copias, la probabilidad de no ver ninguna de las dos es
/// `(1/2)^300`. Las dos clases permitidas tienen que verse, para que el
/// fixture no sea degenerado.
#[test]
fn each_copy_carries_exactly_one_allele_of_a_composite_locus() {
    let reference = saturated_reference();
    let root = Root::new("exclusive");
    run_scenario(
        &root,
        &reference,
        &["chr1 200 TCGA T P1 0.5", "chr1 200 T G P1 0.5"],
        "",
        &population("P1", 10, 30, HWE),
    )
    .unwrap_or_else(|error| panic!("{}", error.render_human()));
    let deletion = edited(&reference, &[edit(200, "TCGA", "T")]);
    let snv = edited(&reference, &[edit(200, "T", "G")]);
    let both = edited(&reference, &[edit(200, "TCGA", "G")]);
    let copies = copies_from_truth(&root, &reference);
    assert_eq!(copies.len(), 300, "30 individuos de ploidía 10");
    let (mut deletions, mut snvs) = (0, 0);
    for (copy, sequence) in &copies {
        assert_ne!(sequence, &both, "{copy:?} lleva los dos alelos");
        assert_ne!(sequence, &reference, "{copy:?} no lleva ningún alelo");
        if *sequence == deletion {
            deletions += 1;
        } else if *sequence == snv {
            snvs += 1;
        } else {
            panic!("{copy:?} no es ninguna de las copias esperadas");
        }
    }
    assert!(deletions > 0 && snvs > 0, "{deletions} y {snvs}");
    // Y en la verdad, cada copia tiene **un** evento de la matriz en el
    // locus: el SNV como cambio de base, la deleción en el historial.
    for record in truth_lines(&root)
        .iter()
        .filter(|record| record["record_type"] == "haplotype_copy")
    {
        let matrix_events = record["history"]
            .as_array()
            .expect("history")
            .iter()
            .filter(|event| event["provenance"]["kind"] == "matrix")
            .count();
        assert_eq!(matrix_events, 1, "{}", record["identity"]);
    }
}

// ---------------------------------------------------------------------------
// F2.2.20 (b): el orden de aplicación.
// ---------------------------------------------------------------------------

/// `chr1` de 700 bases con seis filas fijadas, todas en loci distintos:
///
/// - `100 C>CTTAG`, inserción de `TTAG` (G ≠ C: alineada);
/// - `200 GATC>G`, deleción de `ATC` (C ≠ G);
/// - `300 A>T`, un SNV;
/// - `399 G>GCCA`, inserción de `CCA` (A ≠ G) **pegada** a la deleción
///   siguiente: su `REF` es la base 399 y el de la deleción empieza en la 400,
///   así que son loci distintos, y lo insertado tras la 399 no es del tramo de
///   la deleción;
/// - `400 TACGGA>T`, deleción de cinco bases, `ACGGA` (A ≠ T);
/// - `500 G>GCATTC`, inserción de `CATTC` (C ≠ G).
///
/// Ninguna es una repetición de una o dos bases: girarlas o desplazarlas una
/// base da otra secuencia.
fn ordered_rows() -> (Vec<u8>, [&'static str; 6], [Edit<'static>; 6]) {
    let mut chr1 = background(0x2545_F491_4F6C_DD1D, 700);
    set(&mut chr1, 100, "C");
    set(&mut chr1, 200, "GATC");
    set(&mut chr1, 300, "A");
    set(&mut chr1, 399, "GTACGGA");
    set(&mut chr1, 500, "G");
    (
        chr1,
        [
            "chr1 100 C CTTAG P1 1",
            "chr1 200 GATC G P1 1",
            "chr1 300 A T P1 1",
            "chr1 399 G GCCA P1 1",
            "chr1 400 TACGGA T P1 1",
            "chr1 500 G GCATTC P1 1",
        ],
        [
            edit(100, "C", "CTTAG"),
            edit(200, "GATC", "G"),
            edit(300, "A", "T"),
            edit(399, "G", "GCCA"),
            edit(400, "TACGGA", "T"),
            edit(500, "G", "GCATTC"),
        ],
    )
}

/// **Los *indels* de la matriz se aplican después de los SNV y en orden
/// decreciente de posición**, de modo que cada copia es la referencia editada
/// en coordenadas de la referencia. Si se aplicaran en orden creciente, la
/// inserción de la base 100 correría cuatro bases la deleción de la 200, y la
/// copia sería otra.
///
/// Y las estadísticas: con todas las filas fijadas, cada locus publica las
/// cuatro copias con su alelo alternativo, expresado sobre su tramo, y
/// ninguna con la referencia. Lo que se observa de una inserción es lo que la
/// copia lleva tras su ancla, que es la última base de su tramo; la inserción
/// de la 399 no cuenta en el tramo de la deleción de la 400.
#[test]
fn matrix_indels_are_applied_from_right_to_left_on_reference_coordinates() {
    let (reference, rows, edits) = ordered_rows();
    let root = Root::new("order");
    run_scenario(&root, &reference, &rows, "", &population("P1", 2, 2, HWE))
        .unwrap_or_else(|error| panic!("{}", error.render_human()));
    let expected = edited(&reference, &edits);
    assert_eq!(
        expected.len(),
        700 + 4 - 3 + 3 - 5 + 5,
        "control de la prueba"
    );
    let copies = copies_from_truth(&root, &reference);
    assert_eq!(copies.len(), 4);
    for (copy, sequence) in &copies {
        assert!(
            sequence == &expected,
            "{copy:?} no es la referencia editada de derecha a izquierda"
        );
    }
    let statistics = &published_json(&root, "effective-config.json")["population_snvs"]["initial_population_statistics"]
        ["populations"][0]["loci"];
    let published = statistics
        .as_array()
        .expect("loci")
        .iter()
        .map(|locus| {
            (
                locus["position_1based"].as_u64().expect("position"),
                locus["ref"].as_str().expect("ref").to_owned(),
                locus["alleles"][1]["allele"]
                    .as_str()
                    .expect("allele")
                    .to_owned(),
                locus["alleles"][0]["realized_count"].as_u64(),
                locus["alleles"][1]["realized_count"].as_u64(),
            )
        })
        .collect::<Vec<_>>();
    let wanted = edits
        .iter()
        .map(|edit| {
            (
                edit.position as u64,
                edit.reference.to_owned(),
                edit.alternate.to_owned(),
                Some(0),
                Some(4),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(published, wanted);
}

// ---------------------------------------------------------------------------
// F2.2.20 (c) y F2.2.21: probabilidades y estadísticas por locus compuesto.
// ---------------------------------------------------------------------------

/// El locus compuesto de `TCGA` en 200-203: el SNV `200 T>G` en el ancla, la
/// deleción `200 TCGA>T` y el SNV `202 G>C` dentro de lo que borra. Orden
/// canónico (posición, `ref`, `alt`): `(200, T, G)` < `(200, TCGA, T)` <
/// `(202, G, C)`, porque `T` es prefijo de `TCGA`. Sobre el tramo `TCGA`, los
/// alelos son `GCGA`, `T` y `TCCA`.
const COMPOSITE_ALLELES: [&str; 4] = ["TCGA", "GCGA", "T", "TCCA"];

/// `P1` diploide con `F = 0,3`: frecuencias 0,125 / 0,25 / 0,5, referencia
/// 0,125. `P2` tetraploide con Hardy-Weinberg: 0,0625 / 0,1875 / 0,25,
/// referencia 0,5. Fracciones binarias exactas: la referencia `1 − Σ` es
/// exacta también.
const P1_FREQUENCIES: [f64; 4] = [0.125, 0.125, 0.25, 0.5];
const P2_FREQUENCIES: [f64; 4] = [0.5, 0.0625, 0.1875, 0.25];
const INBREEDING: f64 = 0.3;

fn composite_scenario(root: &Root, tail: &str) -> Vec<u8> {
    let reference = saturated_reference();
    run_scenario(
        root,
        &reference,
        &[
            "chr1 200 T G P1 0.125",
            "chr1 200 TCGA T P1 0.25",
            "chr1 202 G C P1 0.5",
            "chr1 200 T G P2 0.0625",
            "chr1 200 TCGA T P2 0.1875",
            "chr1 202 G C P2 0.25",
        ],
        "",
        &format!(
            "{}{}{tail}",
            population(
                "P1",
                2,
                12,
                &format!("genotype_model = \"f_diploid\"\ninbreeding_coefficient = {INBREEDING}")
            ),
            population("P2", 4, 8, HWE)
        ),
    )
    .unwrap_or_else(|error| panic!("{}", error.render_human()));
    reference
}

/// `P(ii) = p_i² + F p_i (1 − p_i)` y `P(ij) = 2 (1 − F) p_i p_j` (REQ-EVO-48).
fn f_diploid_probability(dosages: &[u64], frequencies: &[f64], f: f64) -> f64 {
    let carried = dosages
        .iter()
        .enumerate()
        .flat_map(|(index, dosage)| std::iter::repeat_n(index, *dosage as usize))
        .collect::<Vec<_>>();
    let (i, j) = (carried[0], carried[1]);
    if i == j {
        frequencies[i] * frequencies[i] + f * frequencies[i] * (1.0 - frequencies[i])
    } else {
        2.0 * (1.0 - f) * frequencies[i] * frequencies[j]
    }
}

/// La multinomial de Hardy-Weinberg: `P! / Π d_i! · Π p_i^{d_i}`.
fn hwe_probability(dosages: &[u64], frequencies: &[f64]) -> f64 {
    let factorial = |n: u64| (1..=n).map(|k| k as f64).product::<f64>();
    let copies = dosages.iter().sum::<u64>();
    dosages
        .iter()
        .zip(frequencies)
        .fold(factorial(copies), |product, (dosage, frequency)| {
            product / factorial(*dosage) * frequency.powi(i32::try_from(*dosage).expect("dosage"))
        })
}

/// **Las probabilidades genotípicas esperadas que se publican son las de las
/// fórmulas** de REQ-EVO-47/48, calculadas aquí sobre las frecuencias de la
/// matriz en el orden canónico del locus compuesto: `F` en el diploide `P1` y
/// la multinomial en el tetraploide `P2`. Las estadísticas llevan además el
/// `REF` del tramo, cada alelo sobre el tramo, su frecuencia pedida y los
/// recuentos que se cuentan aquí en las copias de la verdad.
#[test]
fn composite_locus_statistics_follow_the_formulas_and_the_copies() {
    let root = Root::new("statistics");
    let reference = composite_scenario(&root, "");
    let statistics = &published_json(&root, "effective-config.json")["population_snvs"]["initial_population_statistics"];
    // Las copias, clasificadas aquí por el alelo que llevan.
    let alleles = [
        reference.clone(),
        edited(&reference, &[edit(200, "T", "G")]),
        edited(&reference, &[edit(200, "TCGA", "T")]),
        edited(&reference, &[edit(202, "G", "C")]),
    ];
    let copies = copies_from_truth(&root, &reference);
    for (population_id, ploidy, frequencies, model) in [
        ("P1", 2_u64, P1_FREQUENCIES, Some(INBREEDING)),
        ("P2", 4, P2_FREQUENCIES, None),
    ] {
        let population = statistics["populations"]
            .as_array()
            .expect("populations")
            .iter()
            .find(|population| population["population_id"] == population_id)
            .expect("population");
        let loci = population["loci"].as_array().expect("loci");
        assert_eq!(loci.len(), 1, "{population_id}: un locus compuesto");
        let locus = &loci[0];
        assert_eq!(locus["position_1based"], 200);
        assert_eq!(locus["ref"], "TCGA");
        assert_eq!(locus["missing_by_deletion"], 0);
        // Recuentos de las copias de la verdad.
        let mut counts = [0_u64; 4];
        for ((individual, _), sequence) in &copies {
            if individual.starts_with(&format!("{population_id}-")) {
                let index = alleles
                    .iter()
                    .position(|allele| allele == sequence)
                    .unwrap_or_else(|| panic!("{individual}: copia inesperada"));
                counts[index] += 1;
            }
        }
        let published = locus["alleles"].as_array().expect("alleles");
        assert_eq!(published.len(), 4);
        for (index, allele) in published.iter().enumerate() {
            assert_eq!(
                allele["allele"], COMPOSITE_ALLELES[index],
                "{population_id}"
            );
            assert_eq!(
                allele["requested_frequency"].as_f64(),
                Some(frequencies[index]),
                "{population_id}: {}",
                COMPOSITE_ALLELES[index]
            );
            assert_eq!(
                allele["realized_count"].as_u64(),
                Some(counts[index]),
                "{population_id}: {}",
                COMPOSITE_ALLELES[index]
            );
        }
        assert!(
            counts.iter().filter(|count| **count > 0).count() >= 3,
            "{population_id}: el fixture tiene que mostrar varios alelos: {counts:?}"
        );
        let genotypes = locus["genotypes"].as_array().expect("genotypes");
        // Diploide con cuatro alelos: 10 genotipos; tetraploide: C(7, 4) = 35.
        assert_eq!(genotypes.len(), if ploidy == 2 { 10 } else { 35 });
        for genotype in genotypes {
            let dosages = genotype["allele_dosages"]
                .as_array()
                .expect("dosages")
                .iter()
                .map(|dosage| dosage.as_u64().expect("dosage"))
                .collect::<Vec<_>>();
            let expected = match model {
                Some(f) => f_diploid_probability(&dosages, &frequencies, f),
                None => hwe_probability(&dosages, &frequencies),
            };
            let published = genotype["expected_probability"]
                .as_f64()
                .expect("probability");
            assert!(
                (published - expected).abs() <= 1e-15,
                "{population_id} {dosages:?}: publicada {published}, fórmula {expected}"
            );
        }
    }
}

/// **El sorteo de un locus compuesto usa su tramo en los ámbitos** (DTC-105):
/// cada copia de `P2` se reproduce aquí con las primitivas públicas de azar
/// —el ámbito `initial_genotype` con el `REF` del tramo y los alelos sobre el
/// tramo unidos por comas, la composición de Hardy-Weinberg, y el ámbito
/// `initial_phase_locus` con los mismos componentes para la permutación de
/// fases—, y tiene que ser la copia que publica la verdad.
#[test]
fn the_sampling_scopes_of_a_composite_locus_carry_its_span() {
    let root = Root::new("scopes");
    let reference = composite_scenario(&root, "");
    let effective = load_and_validate_config(&root.0.join("general.toml")).expect("config");
    let seed = effective.reproducibility().root_seed();
    let alleles = [
        reference.clone(),
        edited(&reference, &[edit(200, "T", "G")]),
        edited(&reference, &[edit(200, "TCGA", "T")]),
        edited(&reference, &[edit(202, "G", "C")]),
    ];
    let alternates = COMPOSITE_ALLELES[1..].join(",");
    assert_eq!(alternates, "GCGA,T,TCCA");
    let copies = copies_from_truth(&root, &reference);
    let mut differing = BTreeSet::new();
    for index in 1..=8 {
        let individual = format!("P2-{index}");
        let scope = |phase: bool| {
            if phase {
                RuntimeSubseedScope::InitialPhaseLocus {
                    scenario_id: "direct",
                    reference_id: "ref-main",
                    population_id: "P2",
                    individual_id: &individual,
                    sequence_id: "chr1",
                    position_1based: 200,
                    reference_base: "TCGA",
                    alternate_alleles: &alternates,
                }
            } else {
                RuntimeSubseedScope::InitialGenotype {
                    scenario_id: "direct",
                    reference_id: "ref-main",
                    population_id: "P2",
                    individual_id: &individual,
                    sequence_id: "chr1",
                    position_1based: 200,
                    reference_base: "TCGA",
                    alternate_alleles: &alternates,
                }
            }
        };
        let mut rng = derive_subseed(seed, scope(false))
            .expect("scope")
            .local_rng();
        let dosages = hwe_composition(&mut rng, &P2_FREQUENCIES, 4).expect("composition");
        let mut rng = derive_subseed(seed, scope(true))
            .expect("scope")
            .local_rng();
        let phases = phase_permutation(&mut rng, &dosages).expect("phases");
        for (copy, allele) in phases.iter().enumerate() {
            let published = &copies[&(individual.clone(), copy as u64)];
            assert!(
                published == &alleles[usize::from(*allele)],
                "{individual} copia {copy}: el sorteo con el tramo da el alelo {allele}"
            );
            differing.insert(*allele);
        }
    }
    assert!(
        differing.len() >= 3,
        "el fixture muestra varios alelos: {differing:?}"
    );
}

// ---------------------------------------------------------------------------
// F2.2.22: la verdad.
// ---------------------------------------------------------------------------

/// **El caso SNP de la base 200 lleva solo los alternativos de las filas
/// SNV** —la referencia y `G`—, aunque la fila de la deleción empiece en la
/// misma base; el de la 202, la referencia y `C`. Y cada deleción es un caso
/// *indel* por copia, con un evento de procedencia `matrix` que nombra su
/// fila: un homocigoto para la deleción publica dos.
#[test]
fn truth_snp_cases_take_only_the_snv_rows_and_each_indel_copy_has_its_case() {
    let root = Root::new("truth");
    let reference = composite_scenario(&root, "");
    let lines = truth_lines(&root);
    let deletion_variant = fs::read_to_string(root.published().join("population_snvs.tsv"))
        .expect("TSV")
        .lines()
        .find(|line| line.contains("\tchr1\t200\tTCGA\tT\tP1\t"))
        .and_then(|line| line.split('\t').next().map(str::to_owned))
        .expect("deletion variant id");
    let mut snp_cases = 0;
    let mut deletion_cases = BTreeMap::<String, u64>::new();
    for genotype in lines
        .iter()
        .filter(|line| line["record_type"] == "genotype")
    {
        let alleles = genotype["alleles"].as_array().expect("alleles");
        match genotype["case_kind"].as_str() {
            Some("snp") => {
                let start = genotype["locus"]["start"].as_u64().expect("start");
                let expected = match start {
                    199 => "G",
                    201 => "C",
                    other => panic!("caso SNP inesperado en {other}"),
                };
                assert_eq!(alleles.len(), 2, "{genotype}");
                assert_eq!(alleles[0]["kind"], "reference");
                assert_eq!(alleles[1]["base"], expected, "{genotype}");
                snp_cases += 1;
            }
            Some("indel") => {
                assert_eq!(alleles[1]["kind"], "deletion", "{genotype}");
                assert_eq!(alleles[1]["start"], 200);
                assert_eq!(alleles[1]["end"], 203);
                *deletion_cases
                    .entry(genotype["individual_id"].as_str().expect("id").to_owned())
                    .or_default() += 1;
            }
            other => panic!("caso inesperado {other:?}"),
        }
    }
    // Dos casos SNP por individuo (20 individuos).
    assert_eq!(snp_cases, 40);
    // Cada caso *indel* es una copia que lleva la deleción, contada aquí.
    let deleted = edited(&reference, &[edit(200, "TCGA", "T")]);
    let mut carriers = BTreeMap::<String, u64>::new();
    for ((individual, _), sequence) in copies_from_truth(&root, &reference) {
        if sequence == deleted {
            *carriers.entry(individual).or_default() += 1;
        }
    }
    assert_eq!(deletion_cases, carriers);
    assert!(carriers.values().any(|count| *count >= 2), "un homocigoto");
    // El evento de la deleción, con su procedencia de la matriz: la
    // población del bloque `matrix` es la del individuo que lo lleva, que la
    // prueba sabe por su identificador (`P1-…` o `P2-…`).
    let events = lines
        .iter()
        .filter(|line| line["record_type"] == "haplotype_copy")
        .flat_map(|line| {
            let individual = line["identity"]["individual_id"]
                .as_str()
                .expect("individual")
                .to_owned();
            line["history"]
                .as_array()
                .expect("history")
                .iter()
                .filter(|event| event["kind"] == "deletion")
                .map(move |event| (individual.clone(), event.clone()))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assert_eq!(events.len() as u64, carriers.values().sum::<u64>());
    let mut populations = BTreeSet::new();
    for (individual, event) in &events {
        assert_eq!(
            (event["start"].as_u64(), event["end"].as_u64()),
            (Some(200), Some(203))
        );
        assert_eq!(event["provenance"]["kind"], "matrix");
        assert_eq!(event["provenance"]["source"]["kind"], "matrix");
        // El identificador de variante no depende de la población.
        assert_eq!(
            event["provenance"]["matrix"]["variant_id"],
            deletion_variant.as_str(),
            "{event}"
        );
        let population = individual.split('-').next().expect("population prefix");
        assert_eq!(
            event["provenance"]["matrix"]["population_id"], population,
            "{individual}: {event}"
        );
        populations.insert(population.to_owned());
    }
    assert_eq!(
        populations,
        BTreeSet::from(["P1".to_owned(), "P2".to_owned()]),
        "las dos poblaciones llevan la deleción"
    );
}

/// **El orden canónico de las filas es posición, `ref` y `alt`**, también
/// cuando `ref` y `alt` ordenan distinto. En la base 200 (`TCGA`), la
/// inserción `200 T>TGG` y la deleción `200 TCGA>T` comparten ancla: por
/// `ref`, `T` < `TCGA` y va primero la inserción; por `alt`, `T` < `TGG` e
/// iría primero la deleción. Las estadísticas publican los alelos en el orden
/// canónico, escrito aquí —la referencia `TCGA`, la inserción sobre el tramo
/// `TGGCGA`, la deleción `T`—, cada uno con su frecuencia pedida, que son
/// distintas para que un alelo no pueda pasar por otro; y cada copia se
/// reproduce desde las primitivas de azar con los alelos del ámbito en ese
/// orden.
#[test]
fn the_canonical_order_compares_ref_before_alt() {
    let reference = saturated_reference();
    let root = Root::new("canonical-order");
    run_scenario(
        &root,
        &reference,
        &["chr1 200 TCGA T P1 0.25", "chr1 200 T TGG P1 0.5"],
        "",
        &population("P1", 2, 8, HWE),
    )
    .unwrap_or_else(|error| panic!("{}", error.render_human()));
    let locus = &published_json(&root, "effective-config.json")["population_snvs"]["initial_population_statistics"]
        ["populations"][0]["loci"][0];
    let published = locus["alleles"]
        .as_array()
        .expect("alleles")
        .iter()
        .map(|allele| {
            (
                allele["allele"].as_str().expect("allele").to_owned(),
                allele["requested_frequency"].as_f64().expect("frequency"),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        published,
        [
            ("TCGA".to_owned(), 0.25),
            ("TGGCGA".to_owned(), 0.5),
            ("T".to_owned(), 0.25),
        ]
    );
    let alleles = [
        reference.clone(),
        edited(&reference, &[edit(200, "T", "TGG")]),
        edited(&reference, &[edit(200, "TCGA", "T")]),
    ];
    let effective = load_and_validate_config(&root.0.join("general.toml")).expect("config");
    let seed = effective.reproducibility().root_seed();
    let copies = copies_from_truth(&root, &reference);
    for index in 1..=8 {
        let individual = format!("P1-{index}");
        let scope = |phase: bool| {
            let (scenario_id, reference_id, population_id, sequence_id) =
                ("direct", "ref-main", "P1", "chr1");
            if phase {
                RuntimeSubseedScope::InitialPhaseLocus {
                    scenario_id,
                    reference_id,
                    population_id,
                    individual_id: &individual,
                    sequence_id,
                    position_1based: 200,
                    reference_base: "TCGA",
                    alternate_alleles: "TGGCGA,T",
                }
            } else {
                RuntimeSubseedScope::InitialGenotype {
                    scenario_id,
                    reference_id,
                    population_id,
                    individual_id: &individual,
                    sequence_id,
                    position_1based: 200,
                    reference_base: "TCGA",
                    alternate_alleles: "TGGCGA,T",
                }
            }
        };
        let mut rng = derive_subseed(seed, scope(false))
            .expect("scope")
            .local_rng();
        let dosages = hwe_composition(&mut rng, &[0.25, 0.5, 0.25], 2).expect("composition");
        let mut rng = derive_subseed(seed, scope(true))
            .expect("scope")
            .local_rng();
        for (copy, allele) in phase_permutation(&mut rng, &dosages)
            .expect("phases")
            .iter()
            .enumerate()
        {
            assert!(
                copies[&(individual.clone(), copy as u64)] == alleles[usize::from(*allele)],
                "{individual} copia {copy}"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// F2.2.20 (d): con detección.
// ---------------------------------------------------------------------------

/// `chr1` de 2000 bases con un `(CA)10` en 801-820 entre dos `G`, una `C` en
/// la base 300 y `GATC` en 500-503.
fn planted_reference() -> Vec<u8> {
    let mut chr1 = background(0x5DEE_CE66_D1CE_4E5B, 2000);
    set(&mut chr1, 800, &format!("G{}G", "CA".repeat(10)));
    set(&mut chr1, 300, "C");
    set(&mut chr1, 500, "GATC");
    chr1
}

/// **Un *indel* fijado a la izquierda de un microsatélite detectado no impide
/// colocar sus alelos**: los alelos de repetición se colocan por coordenadas
/// de la referencia sobre el estado ya compuesto. Cada copia es la referencia
/// con la inserción y la deleción de la matriz y, si la verdad le publica un
/// alelo de repetición, ese alelo en `[800, 820)`; una copia con el alelo de
/// la referencia no lleva pieza de repetición. Alguna copia lleva un alelo
/// distinto del de la referencia, para que el fixture no sea degenerado.
#[test]
fn a_fixed_indel_left_of_a_detected_tract_does_not_stop_its_alleles() {
    let reference = planted_reference();
    let root = Root::new("detection");
    run_scenario(
        &root,
        &reference,
        &["chr1 300 C CTTAG P1 1", "chr1 500 GATC G P1 1"],
        SLIPPAGE,
        &population("P1", 2, 6, HWE),
    )
    .unwrap_or_else(|error| panic!("{}", error.render_human()));
    let tract = "CA".repeat(10);
    let copies = copies_from_truth(&root, &reference);
    let mut changed = 0;
    for record in truth_lines(&root)
        .iter()
        .filter(|record| record["record_type"] == "haplotype_copy")
    {
        let allele = match record["current_pieces"]
            .as_array()
            .expect("pieces")
            .iter()
            .find(|piece| piece["kind"] == "repeat_allele")
        {
            Some(repeat) => {
                assert_eq!(
                    (
                        repeat["source"]["start"].as_u64(),
                        repeat["source"]["end"].as_u64()
                    ),
                    (Some(800), Some(820)),
                    "el alelo sustituye el tracto en coordenadas de la referencia"
                );
                changed += 1;
                repeat["bases"].as_str().expect("bases").to_owned()
            }
            None => tract.clone(),
        };
        let expected = edited(
            &reference,
            &[
                edit(300, "C", "CTTAG"),
                edit(500, "GATC", "G"),
                edit(801, &tract, &allele),
            ],
        );
        let key = (
            record["identity"]["individual_id"]
                .as_str()
                .expect("id")
                .to_owned(),
            record["identity"]["copy_index"].as_u64().expect("copy"),
        );
        assert!(copies[&key] == expected, "{key:?}");
    }
    assert!(changed > 0, "ninguna copia cambió de alelo de repetición");
}

// ---------------------------------------------------------------------------
// La retirada por *indel* frente al juez de los recursos publicados.
// ---------------------------------------------------------------------------

/// **Una deleción que cruza el borde derecho del `(CA)10` detectado lo retira
/// en una ejecución con individuos, y el juez completo del paquete lo
/// reconstruye.** La deleción `819 CAG>C` borra la 820, dentro del tracto, y
/// la 821, fuera: toca y no cabe (REQ-IND-70). Se publica la retirada con su
/// causa, ninguna copia lleva alelos de repetición, y el juez de los recursos
/// publicados acepta el paquete: rehace la retirada desde la matriz publicada
/// con la regla de tocar y la de caber. Si la rehiciera absorbiendo lo que no
/// cabe, la configuración efectiva publicada no sería la reconstruida. *Hasta
/// la entrega 3 (03/11/2026) usaba `800 GCA>G`, que desde entonces cabe y se
/// absorbe.*
#[test]
fn a_retirement_by_a_matrix_indel_is_rebuilt_by_the_published_resources_judge() {
    let reference = planted_reference();
    let root = Root::new("retirement");
    run_scenario(
        &root,
        &reference,
        &["chr1 819 CAG C P1 0.5", "chr1 300 C A P1 0.5"],
        SLIPPAGE,
        &population("P1", 2, 4, HWE),
    )
    .unwrap_or_else(|error| panic!("{}", error.render_human()));
    let catalog = published_json(&root, "repeat_catalog.metadata.json");
    let retired = catalog["retired_tracts"]
        .as_array()
        .expect("retired tracts");
    assert_eq!(retired.len(), 1, "{retired:?}");
    assert_eq!(retired[0]["locus_id"], "SSR-1-801-820-CA");
    let cause = retired[0]["cause"].as_str().expect("cause");
    assert!(
        cause.starts_with("la deleción")
            && cause.contains("anclada en chr1:819")
            && cause.ends_with("no cabe en él"),
        "{cause}"
    );
    assert!(catalog.get("absorbed_variants").is_none(), "{catalog}");
    assert!(
        truth_lines(&root).iter().all(|record| {
            record["current_pieces"]
                .as_array()
                .is_none_or(|pieces| pieces.iter().all(|piece| piece["kind"] != "repeat_allele"))
        }),
        "un tracto retirado no lleva alelos"
    );
    // Algún individuo lleva la deleción: la retirada no se publica en vano.
    let deleted = edited(&reference, &[edit(819, "CAG", "C")]);
    assert!(
        copies_from_truth(&root, &reference)
            .values()
            .any(|sequence| *sequence == deleted
                || *sequence == edited(&reference, &[edit(819, "CAG", "C"), edit(300, "C", "A")])),
        "ninguna copia lleva la deleción"
    );
    resolve_manifest_reference(
        &root.published().join("manifest.json"),
        &ReferenceId::parse("ref-main", "test").expect("id"),
        None,
    )
    .unwrap_or_else(|error| panic!("{}", error.render_human()));
}

// ---------------------------------------------------------------------------
// F2.2.23: el VCF y su juez externo.
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct Record {
    line: String,
    position: usize,
    reference: String,
    alternates: Vec<String>,
    genotypes: Vec<Vec<usize>>,
}

fn records(text: &str) -> Vec<Record> {
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields = line.split('\t').collect::<Vec<_>>();
            Record {
                line: line.to_owned(),
                position: fields[1].parse().expect("POS"),
                reference: fields[3].to_owned(),
                alternates: fields[4].split(',').map(str::to_owned).collect(),
                genotypes: fields[9..]
                    .iter()
                    .map(|gt| {
                        gt.split('|')
                            .map(|allele| allele.parse().expect("GT index"))
                            .collect()
                    })
                    .collect(),
            }
        })
        .collect()
}

/// Cada copia según el VCF: la referencia con el alelo que el `GT` de cada
/// registro le da, por (muestra, fase). Exige que ningún registro pise a otro.
fn copies_from_vcf(text: &str, reference: &[u8]) -> BTreeMap<(String, u64), Vec<u8>> {
    let records = records(text);
    let samples = text
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .expect("cabecera de columnas")
        .split('\t')
        .skip(9)
        .map(str::to_owned)
        .collect::<Vec<_>>();
    let mut copies = BTreeMap::new();
    for (sample_index, sample) in samples.iter().enumerate() {
        let ploidy = records[0].genotypes[sample_index].len();
        for phase in 0..ploidy {
            let mut sequence = Vec::new();
            let mut cursor = 0;
            for record in &records {
                let start = record.position - 1;
                let end = start + record.reference.len();
                assert!(start >= cursor, "dos registros se pisan: {}", record.line);
                assert_eq!(&reference[start..end], record.reference.as_bytes());
                sequence.extend_from_slice(&reference[cursor..start]);
                match record.genotypes[sample_index][phase] {
                    0 => sequence.extend_from_slice(record.reference.as_bytes()),
                    allele => sequence.extend_from_slice(record.alternates[allele - 1].as_bytes()),
                }
                cursor = end;
            }
            sequence.extend_from_slice(&reference[cursor..]);
            copies.insert((sample.clone(), phase as u64), sequence);
        }
    }
    copies
}

/// `bcftools norm` 1.24 (DTC-066) con la referencia publicada: devuelve los
/// registros normalizados.
fn bcftools_norm(root: &Root) -> String {
    let version = Command::new("bcftools")
        .arg("--version")
        .output()
        .expect("bcftools instalado");
    assert_eq!(
        String::from_utf8_lossy(&version.stdout).lines().next(),
        Some("bcftools 1.24"),
        "DTC-066 exige exactamente esta versión"
    );
    let normalized = Command::new("bcftools")
        .args(["norm", "--no-version", "--check-ref", "e", "--fasta-ref"])
        .arg(root.published().join("resources/references/ref-main.fa"))
        .arg(root.published().join("outputs/truth.vcf"))
        .output()
        .expect("bcftools norm");
    assert!(
        normalized.status.success(),
        "bcftools norm falló: {}",
        String::from_utf8_lossy(&normalized.stderr)
    );
    String::from_utf8(normalized.stdout).expect("UTF-8")
}

fn vcf_text(root: &Root) -> String {
    fs::read_to_string(root.published().join("outputs/truth.vcf")).expect("VCF")
}

/// **Cada *indel* aislado de la matriz publica en el VCF exactamente su fila**
/// —`POS`, `REF` y `ALT` escritos en la matriz de la prueba—, y el SNV la
/// suya. Cinco de las filas fijadas del escenario del orden, en cinco registros,
/// con `1|1` en todas las muestras. `bcftools norm` no cambia ningún registro,
/// y cada copia reconstruida desde el `GT` es la de la verdad.
#[test]
fn an_isolated_matrix_indel_is_published_as_its_own_row_and_bcftools_keeps_it() {
    let (reference, rows, _) = ordered_rows();
    // Sin la inserción de la 399, que en la misma copia queda pegada a la
    // deleción de la 400: las dos saldrían en un solo registro complejo, y
    // aquí se quiere cada fila aislada.
    let rows = rows
        .into_iter()
        .filter(|row| !row.starts_with("chr1 399 "))
        .collect::<Vec<_>>();
    let root = Root::new("vcf-isolated");
    run_scenario(
        &root,
        &reference,
        &rows,
        "",
        &format!("{}{VCF}", population("P1", 2, 2, HWE)),
    )
    .unwrap_or_else(|error| panic!("{}", error.render_human()));
    let text = vcf_text(&root);
    let published = records(&text);
    let expected = [
        (100, "C", "CTTAG"),
        (200, "GATC", "G"),
        (300, "A", "T"),
        (400, "TACGGA", "T"),
        (500, "G", "GCATTC"),
    ];
    assert_eq!(published.len(), expected.len(), "{text}");
    for (record, (position, reference, alternate)) in published.iter().zip(expected) {
        assert_eq!(record.position, position, "{}", record.line);
        assert_eq!(record.reference, reference, "{}", record.line);
        assert_eq!(record.alternates, [alternate], "{}", record.line);
        assert!(
            record.genotypes.iter().all(|gt| gt == &[1, 1]),
            "{}",
            record.line
        );
    }
    let normalized = bcftools_norm(&root);
    let lines = |text: &str| {
        text.lines()
            .filter(|line| !line.starts_with('#'))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        lines(&normalized),
        lines(&text),
        "bcftools norm cambió algo"
    );
    assert_eq!(
        copies_from_vcf(&text, &reference),
        copies_from_truth(&root, &reference)
    );
}

/// **El locus compuesto sale en un solo registro fundido**, en `200` con el
/// `REF` del tramo, `TCGA`, y los alternativos que llevan las copias; cada copia
/// reconstruida aquí desde el `GT` es la de la verdad; `bcftools norm` deja el
/// registro igual. El juez semántico del VCF, que reconstruye cada copia desde
/// el `GT`, acepta el publicado y **rechaza** el mismo VCF con el `GT` de una
/// muestra cambiado a otro alelo del registro.
#[test]
fn a_composite_locus_is_one_fused_record_whose_genotypes_rebuild_every_copy() {
    let root = Root::new("vcf-composite");
    let reference = composite_scenario(&root, VCF);
    let text = vcf_text(&root);
    let published = records(&text);
    assert_eq!(published.len(), 1, "{text}");
    let record = &published[0];
    assert_eq!(record.position, 200);
    assert_eq!(record.reference, "TCGA");
    for alternate in &record.alternates {
        assert!(
            COMPOSITE_ALLELES[1..].contains(&alternate.as_str()),
            "{}",
            record.line
        );
    }
    assert!(record.alternates.len() >= 2, "{}", record.line);
    let truth = copies_from_truth(&root, &reference);
    assert_eq!(copies_from_vcf(&text, &reference), truth);
    let normalized = bcftools_norm(&root);
    assert!(
        normalized.lines().any(|line| line == record.line),
        "bcftools norm cambió el registro fundido"
    );
    // El juez semántico, con el publicado y con un `GT` cambiado.
    let fasta = root.published().join("resources/references/ref-main.fa");
    let truth_path = root.published().join("outputs/truth.jsonl");
    let vcf_path = root.published().join("outputs/truth.vcf");
    validate_published_vcf_semantics(&fasta, &truth_path, &vcf_path).expect("el publicado");
    let fields = record.line.split('\t').collect::<Vec<_>>();
    let first = &record.genotypes[0];
    let changed = (first[0] + 1) % (record.alternates.len() + 1);
    let mut tampered_fields = fields.clone();
    let tampered_gt = format!("{changed}|{}", first[1]);
    tampered_fields[9] = &tampered_gt;
    let tampered = text.replace(&record.line, &tampered_fields.join("\t"));
    assert_ne!(tampered, text);
    let candidate = root.0.join("tampered.vcf");
    fs::write(&candidate, tampered).expect("candidate");
    assert!(
        validate_published_vcf_semantics(&fasta, &truth_path, &candidate).is_err(),
        "el juez acepta un GT que no es el de la copia"
    );
}

// ---------------------------------------------------------------------------
// F2.2.21: los cuatro esquemas, con el validador externo.
// ---------------------------------------------------------------------------

/// El validador de esquemas **externo** (Python, `jsonschema`) sobre un
/// documento publicado.
fn external_schema_accepts(schema: &str, document: &Value, root: &Root, name: &str) -> bool {
    let instance = root.0.join(format!("{name}.json"));
    fs::write(&instance, serde_json::to_vec(document).expect("JSON")).expect("instance");
    let repository = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let output = Command::new("python3")
        .arg(repository.join("tests/external_jsonschema_validator.py"))
        .arg(repository.join("schemas").join(schema))
        .arg(&instance)
        .output()
        .expect("independent Python validator");
    output.status.success()
}

/// **El validador externo acepta las estadísticas por locus compuesto en los
/// cuatro esquemas** —un documento general v2 publica la configuración
/// efectiva y el manifiesto v4; uno v4 con microsatélites, los dos v6— y
/// **rechaza** una `N`, en el `ref` del tramo y en un alelo alternativo, en
/// los cuatro. La ejecución v4 lleva el `(CA)10` detectado lejos del locus
/// compuesto, porque sin loci de repetición el manifiesto sigue siendo v4.
#[test]
fn the_four_schemas_accept_composite_statistics_and_reject_an_n() {
    let mut covered = BTreeSet::new();
    for (version, reference_tail) in [("2", ""), ("4", SLIPPAGE)] {
        let mut reference = planted_reference();
        set(&mut reference, 200, "TCGA");
        let root = Root::new(&format!("schemas-v{version}"));
        run_scenario_with_version(
            &root,
            version,
            &reference,
            &[
                "chr1 200 T G P1 0.125",
                "chr1 200 TCGA T P1 0.25",
                "chr1 202 G C P1 0.5",
            ],
            reference_tail,
            &population("P1", 2, 4, HWE),
        )
        .unwrap_or_else(|error| panic!("v{version}: {}", error.render_human()));
        for (name, schema) in [
            ("effective-config.json", "effective-config"),
            ("manifest.json", "manifest-general"),
        ] {
            let document = published_json(&root, name);
            let published = document["schema_version"]
                .as_str()
                .expect("schema_version")
                .to_owned();
            let schema = format!("{schema}-v{published}.schema.json");
            covered.insert(schema.clone());
            let locus = &document["population_snvs"]["initial_population_statistics"]["populations"]
                [0]["loci"][0];
            assert_eq!(locus["ref"], "TCGA", "v{version}: {name}");
            assert_eq!(locus["alleles"][2]["allele"], "T", "v{version}: {name}");
            assert!(
                external_schema_accepts(&schema, &document, &root, "published"),
                "v{version}: {schema} rechaza el {name} publicado"
            );
            for (field, value) in [("/ref", "TNGA"), ("/alleles/2/allele", "TN")] {
                let mut tampered = document.clone();
                *tampered
                    .pointer_mut(&format!(
                        "/population_snvs/initial_population_statistics/populations/0/loci/0{field}"
                    ))
                    .expect("field") = Value::from(value);
                assert!(
                    !external_schema_accepts(&schema, &tampered, &root, "tampered"),
                    "v{version}: {schema} acepta {value} en {field}"
                );
            }
        }
    }
    assert_eq!(
        covered,
        BTreeSet::from([
            "effective-config-v4.schema.json".to_owned(),
            "effective-config-v6.schema.json".to_owned(),
            "manifest-general-v4.schema.json".to_owned(),
            "manifest-general-v6.schema.json".to_owned(),
        ]),
        "las cuatro combinaciones"
    );
}

// ---------------------------------------------------------------------------
// Un locus anclado en la última base de un microsatélite (revisión de la
// entrega 2, 03/11/2026).
// ---------------------------------------------------------------------------

/// Deslizamiento más fuerte que el de `SLIPPAGE`, para que muchas copias
/// cambien de alelo de repetición.
const STRONG_SLIPPAGE: &str = "[reference.repeat_detection]\n\n\
     [reference.repeat_detection.slippage]\nmodel = \"stepwise\"\nmean_events = 3.0\n\n";

/// **Una deleción anclada en la última base de un microsatélite no lo toca y
/// la ejecución publica.** `planted_reference` con `TC` en 822-823: el
/// `(CA)10` ocupa 801-820 y detrás va `GTC`. La deleción `820 AGTC>A` borra
/// 821-823 y su ancla es la 820, la última del tracto: por la regla de tocar
/// (REQ-IND-70) no lo toca, así que el microsatélite sigue con sus alelos;
/// el SNV `822 T>G`, dentro de lo que borra, forma locus compuesto con ella.
///
/// En una copia con un alelo de repetición, la base 820 es la última de ese
/// alelo y no procede de la referencia. El alelo del locus de la matriz es lo
/// que la copia lleva **tras el ancla** (forma VCF anclada, REQ-IND-60: el
/// ancla no es parte del cambio), y eso es lo que se cuenta; los alelos se
/// publican sobre el tramo, `AGTC`, `A` y `AGGC`, como en cualquier locus.
/// Hasta la revisión, la observación del tramo veía el alelo de repetición
/// pisando su primera base y rechazaba la ejecución entera
/// (`AmbiguousLocusInCopy`).
///
/// Se comprueba con el tracto **detectado** y con el mismo tracto
/// **declarado** que hereda el deslizamiento común. Cada copia se reconstruye
/// aquí con su alelo de repetición —el que publica la verdad— y el alelo de
/// la matriz que lleva; los recuentos de las estadísticas son los de esas
/// copias, y el juez de los recursos publicados acepta el paquete. El
/// fixture exige copias con un alelo de repetición distinto y la deleción a
/// la vez, que son las que fallaban.
#[test]
fn a_deletion_anchored_on_the_last_base_of_a_microsatellite_is_counted_after_its_anchor() {
    let mut reference = planted_reference();
    set(&mut reference, 822, "TC");
    assert_eq!(&reference[819..823], b"AGTC");
    let tract = "CA".repeat(10);
    for (label, declared) in [
        ("detected", ""),
        (
            "declared",
            "[[reference.repeat_loci]]\nid = \"STR-CA\"\nsequence = \"chr1\"\n\
             start = 801\nend = 820\nmotif = \"CA\"\n\n",
        ),
    ] {
        let root = Root::new(&format!("last-base-{label}"));
        run_scenario(
            &root,
            &reference,
            &["chr1 820 AGTC A P1 0.5", "chr1 822 T G P1 0.25"],
            &format!("{STRONG_SLIPPAGE}{declared}"),
            &format!("{}{VCF}", population("P1", 2, 10, HWE)),
        )
        .unwrap_or_else(|error| panic!("{label}: {}", error.render_human()));
        let catalog = published_json(&root, "repeat_catalog.metadata.json");
        assert_eq!(
            catalog["retired_tracts"].as_array().map(Vec::len),
            Some(0),
            "{label}: la deleción no toca el tracto"
        );
        // Cada copia: su alelo de repetición y uno de los tres del locus.
        let copies = copies_from_truth(&root, &reference);
        let mut counts = [0_u64; 3];
        let mut both = 0;
        for record in truth_lines(&root)
            .iter()
            .filter(|record| record["record_type"] == "haplotype_copy")
        {
            let repeat = record["current_pieces"]
                .as_array()
                .expect("pieces")
                .iter()
                .find(|piece| piece["kind"] == "repeat_allele")
                .map(|piece| {
                    assert_eq!(piece["source"]["start"], 800, "{label}");
                    assert_eq!(piece["source"]["end"], 820, "{label}");
                    piece["bases"].as_str().expect("bases").to_owned()
                });
            let allele = repeat.clone().unwrap_or_else(|| tract.clone());
            let key = (
                record["identity"]["individual_id"]
                    .as_str()
                    .expect("id")
                    .to_owned(),
                record["identity"]["copy_index"].as_u64().expect("copy"),
            );
            let candidates = [
                edited(&reference, &[edit(801, &tract, &allele)]),
                edited(
                    &reference,
                    &[edit(801, &tract, &allele), edit(820, "AGTC", "A")],
                ),
                edited(
                    &reference,
                    &[edit(801, &tract, &allele), edit(822, "T", "G")],
                ),
            ];
            let index = candidates
                .iter()
                .position(|candidate| *candidate == copies[&key])
                .unwrap_or_else(|| panic!("{label} {key:?}: copia inesperada"));
            counts[index] += 1;
            if repeat.is_some() && index == 1 {
                both += 1;
            }
        }
        assert!(
            both > 0,
            "{label}: ninguna copia con alelo de repetición y deleción"
        );
        let locus = &published_json(&root, "effective-config.json")["population_snvs"]["initial_population_statistics"]
            ["populations"][0]["loci"][0];
        assert_eq!(locus["position_1based"], 820, "{label}");
        assert_eq!(locus["ref"], "AGTC", "{label}");
        let published = locus["alleles"]
            .as_array()
            .expect("alleles")
            .iter()
            .map(|allele| {
                (
                    allele["allele"].as_str().expect("allele").to_owned(),
                    allele["realized_count"].as_u64().expect("count"),
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(
            published,
            [
                ("AGTC".to_owned(), counts[0]),
                ("A".to_owned(), counts[1]),
                ("AGGC".to_owned(), counts[2]),
            ],
            "{label}"
        );
        resolve_manifest_reference(
            &root.published().join("manifest.json"),
            &ReferenceId::parse("ref-main", "test").expect("id"),
            None,
        )
        .unwrap_or_else(|error| panic!("{label}: {}", error.render_human()));
    }
}

// ---------------------------------------------------------------------------
// Qué discrimina, comprobado el 3 de noviembre de 2026
// ---------------------------------------------------------------------------
//
// Mutando una copia del árbol fuera de git, con su propio directorio de
// compilación y la copia de seguridad fuera de la copia; cada fichero vuelve a
// su SHA-256 de antes al restaurarlo, y las pruebas de este fichero y de
// `tests/population_indel_matrix.rs` pasan en la copia sin mutar antes y
// después. Antes → mutado; entre paréntesis, lo que muere:
//
// - **Sortear cada fila por su cuenta**, con su frecuencia y sin el locus
//   compuesto (`src/population_snvs.rs`, `874c5fc4…f1e1` → `c284bc7e…6525`):
//   la ejecución ya no puede observar el alelo de las copias con dos alelos y
//   se rechaza sola; con la observación relajada para que publique (mutación
//   auxiliar en `src/initial_individual_materialization.rs`, `a313c5c9…7103`
//   → `c5418112…1bf8`, que sola no mata nada), muere
//   `each_copy_carries_exactly_one_allele_of_a_composite_locus` por su propia
//   aserción («no lleva ningún alelo»), y con ella las estadísticas, los
//   ámbitos y el VCF fundido. (Una primera versión de esta mutación,
//   `→ d5533f75…9ac4`, moría por una razón ajena —la auditoría no casaba—, y
//   se rehízo.)
// - **Aplicar los *indels* en orden creciente** (`src/initial_individual_integration.rs`,
//   `5c43231f…b3fb` → `df76ebad…69d0`): mueren el orden, el VCF aislado y la
//   detección; con la observación relajada, el orden muere por su
//   reconstrucción («no es la referencia editada»).
// - **Tomar las bases insertadas sin quitar el ancla por el final**
//   (`→ 5eb04136…f6ce`) y **correr la deleción una base a la izquierda**
//   (`→ 866cef5e…ed1a`): lo mismo; la segunda, también la exclusividad, las
//   estadísticas, la retirada y el VCF.
// - **Las frecuencias en el orden de antes, solo por `alt`**
//   (`src/population_snvs.rs`, `→ 1b5d42e0…aa5b`): mueren las probabilidades
//   genotípicas (P1 `[0, 2, 0, 0]`: publicada 0,325, fórmula 0,0484375) y los
//   ámbitos.
// - **El ámbito con el `alt` de cada fila en vez del alelo sobre el tramo**
//   (`src/initial_genotypes.rs`, `7e5a3bdb…d5e1` → `89322a3e…60b3`) y **con
//   el `ref` de la primera fila en vez del del tramo** (`→ 934a59f1…5e79`):
//   muere `the_sampling_scopes_of_a_composite_locus_carry_its_span`.
// - **Reconstruir como SNV las filas de la retirada en el juez de los recursos
//   publicados** (`src/results.rs`, `77e9cd33…a3ec` → `5cc38a98…d675`, la nota
//   del 03/11/2026 de la entrega 2): muere
//   `a_retirement_by_a_matrix_indel_is_rebuilt_by_the_published_resources_judge`;
//   el juez no retira el tracto y no puede rehacer las estadísticas.
// - **Proyectar las filas *indel* en los casos SNP de la verdad**
//   (`src/truth_projection.rs`, `27660d3c…f7d9` → `c047606e…083d`, la otra
//   nota): muere toda ejecución con filas *indel* e individuos (doce pruebas).
// - **Pedir caso SNP a las filas *indel* en el juez de la verdad**
//   (`src/truth_validation.rs`, `6cd6523f…e0f7` → `71691013…5e4d`): lo mismo,
//   y `the_case_loci_of_a_prepared_matrix_skip_its_indel_rows`.
// - **Dejar entrar el `alt` de la fila *indel* en el caso SNP de la misma
//   posición** (`→ 104c665b…d715`): mueren solo las pruebas cuyo fixture tiene
//   un SNV en el ancla de un *indel* (seis), entre ellas
//   `truth_snp_cases_take_only_the_snv_rows_and_each_indel_copy_has_its_case`.
// - **No contar en el tramo la inserción tras su última base**
//   (`src/materialization.rs`, `bdcfa049…233d` → `1418523b…9c3d`) y **contar
//   la inserción tras la base anterior al tramo** (`→ 082e9711…0cac`): muere
//   el orden, la primera por las estadísticas (la inserción contada como
//   referencia) y la segunda por la inserción de la 399 pegada a la deleción.
// - **Publicar el `alt` de la fila en vez del alelo sobre el tramo**
//   (`src/initial_individual_materialization.rs`, `a313c5c9…7103` →
//   `bedfa66e…64cd`): mueren las estadísticas del locus compuesto.
//
// Segunda ronda, tras la revisión adversarial (03/11/2026), en la misma
// copia y con el mismo procedimiento:
//
// - **El código de antes del arreglo** (`src/materialization.rs` `8439f758…4f7c`
//   → `bdcfa049…233d` e `src/initial_individual_materialization.rs`
//   `100bb660…2c04` → `a313c5c9…7103`), **rechazar de nuevo todo alelo de
//   repetición que pise el tramo** (`materialization.rs` → `1f1ae35b…636e`) y
//   **comparar sin quitar el ancla** (`initial_individual_materialization.rs`
//   → `f1ec3385…173a`): muere
//   `a_deletion_anchored_on_the_last_base_of_a_microsatellite_is_counted_after_its_anchor`,
//   las dos primeras con `AmbiguousLocusInCopy` y la tercera porque la copia
//   no casa con ningún alelo.
// - **El orden canónico «posición, `alt`, `ref`»** (`src/population_snvs.rs`
//   `874c5fc4…f1e1` → `ef1a5187…198a`): muere
//   `the_canonical_order_compares_ref_before_alt` (publica `TCGA`, `T`,
//   `TGGCGA`).
// - **Publicar siempre `P1` como población del bloque `matrix` de un *indel***
//   (`src/truth_projection.rs` `27660d3c…f7d9` → `e5cf3dea…300f`): muere
//   `truth_snp_cases_take_only_the_snv_rows_and_each_indel_copy_has_its_case`
//   (`P2-1` lleva `P1`).
//
// **Sin mutación que lo verifique:** que los alelos de repetición se coloquen
// por coordenadas de la referencia (F2.2.20 (d)) lo cubre
// `a_fixed_indel_left_of_a_detected_tract_does_not_stop_its_alleles`, pero no
// se mutó; las mutaciones del orden y de las bases insertadas la matan, por la
// copia entera, no por el alelo de repetición.
