//! **Entrega 3 del plan de *indels* poblacionales: los microsatélites absorben
//! las variantes de la matriz** (pasos F2.2.25 a F2.2.28; REQ-IND-66,
//! REQ-IND-69, REQ-IND-70, REQ-MAN-95, REQ-MAN-98, REQ-VAL-60, REQ-VAL-64;
//! DTC-105).
//!
//! Cada prueba ejecuta la simulación entera por la biblioteca —con el juez de
//! los recursos publicados, que corre al publicar— y lee lo publicado. Lo
//! esperado se calcula **aquí**, desde la referencia escrita en la prueba y
//! las fórmulas de la norma: la regla de frecuencias de DP-IND-17 se escribe
//! en esta prueba, no se pide al productor.
//!
//! # Qué ve cada prueba
//!
//! - `a_saturated_absorbing_locus_follows_the_per_population_formula`
//!   (F2.2.25 (a)): un detectado con un SNV de frecuencia 0,5 en una población
//!   y 0 en otra, y una deleción de una unidad que el abanico también genera.
//! - `a_border_deletion_and_a_two_tract_locus_retire_with_two_seeds`
//!   (F2.2.25 (b)).
//! - `an_empty_fan_is_completed_by_the_reference_allele` (DP-IND-18, decisión
//!   del 03/11/2026).
//! - `a_declared_locus_with_its_own_slippage_absorbs_and_the_schemas_accept_it`
//!   y `absorbed_rows_of_a_declared_locus_above_one_are_rejected` (declarados).
//! - `the_microsatellite_record_carries_the_absorbed_allele_and_bcftools_keeps_it`
//!   (F2.2.27).
//! - `a_written_snp_inside_a_microsatellite_takes_the_reference_allele_with_it`
//!   y `a_written_snp_inside_a_microsatellite_with_an_absorbed_indel_is_rejected`
//!   (F2.2.28).

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use genome_population_simulator::application::load_and_validate_config;
use genome_population_simulator::diagnostics::Diagnostic;
use genome_population_simulator::execution::execute_validated_config;
use genome_population_simulator::vcf_semantic_validation::validate_published_vcf_semantics;
use serde_json::Value;

static NONCE: AtomicU64 = AtomicU64::new(0);

const SEED_A: &str = "1111111111111111111111111111111111111111111111111111111111111111";
const SEED_B: &str = "2222222222222222222222222222222222222222222222222222222222222222";
const SLIPPAGE: &str = "[reference.repeat_detection]\n\n\
     [reference.repeat_detection.slippage]\nmodel = \"stepwise\"\nmean_events = 1.0\n\n";
const VCF: &str = "[vcf_output]\nmode = \"text\"\n";
/// El `(CA)10` detectado de todas las pruebas.
const CA_LOCUS: &str = "SSR-1-801-820-CA";

// ---------------------------------------------------------------------------
// Referencia, documento y lectura de lo publicado, escritos aquí.
// ---------------------------------------------------------------------------

/// Fondo sin tiradas: ninguna base repite la anterior ni la de dos atrás.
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

fn set(bases: &mut [u8], position: usize, text: &str) {
    bases[position - 1..position - 1 + text.len()].copy_from_slice(text.as_bytes());
}

/// `chr1` de 3000 bases: `G (CA)×10 G` en 800..821 —el tracto en 801..820,
/// con un motivo de **dos** bases distintas, de modo que «primera» y «última»
/// base de una unidad no se confunden—, `G (CA)×8 A×11 G` en 2600..2628 —dos
/// tractos que se tocan, 2601..2616 y 2617..2627— y una `C` en la 2000 para
/// un SNV fuera de todo tracto.
fn reference() -> Vec<u8> {
    let mut chr1 = background(0x5DEE_CE66_D1CE_4E5B, 3000);
    set(&mut chr1, 800, &format!("G{}G", "CA".repeat(10)));
    set(
        &mut chr1,
        2600,
        &format!("G{}{}G", "CA".repeat(8), "A".repeat(11)),
    );
    set(&mut chr1, 2000, "C");
    chr1
}

struct Root(PathBuf);

impl Root {
    fn new(label: &str) -> Self {
        let path = std::env::temp_dir().join(format!(
            "gps-indel-absorption-{label}-{}-{}",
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

/// Una población inicial diploide con sus individuos `<id>-1..=count`.
fn population(id: &str, ploidy: u8, count: usize) -> String {
    let ids = (1..=count)
        .map(|index| format!("\"{id}-{index}\""))
        .collect::<Vec<_>>()
        .join(", ");
    format!(
        "[[initial_populations]]\npopulation_id = \"{id}\"\nindividual_count = {count}\n\
         ploidy = {ploidy}\ngenotype_model = \"hwe\"\nindividual_ids = [{ids}]\n\n"
    )
}

/// Escribe la referencia, la matriz (`contig pos ref alt pop af`) y un
/// documento general v4, y ejecuta la simulación (con el juez de los recursos
/// publicados, que corre al publicar).
fn run(
    root: &Root,
    seed: &str,
    sequence: &[u8],
    rows: &[&str],
    reference_tail: &str,
    tail: &str,
) -> Result<(), Diagnostic> {
    run_with_head(root, seed, "", sequence, rows, reference_tail, tail)
}

/// Lo mismo que [`run`], con `head` escrito tras la semilla (por ejemplo, la
/// tolerancia de la normalización).
fn run_with_head(
    root: &Root,
    seed: &str,
    head: &str,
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
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{seed}\"\n{head}\n\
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

/// Las filas de `repeat_alleles.tsv` de un locus, partidas en columnas.
fn allele_rows(root: &Root, locus: &str) -> Vec<Vec<String>> {
    fs::read_to_string(root.published().join("repeat_alleles.tsv"))
        .expect("alleles table")
        .lines()
        .skip(1)
        .map(|line| line.split('\t').map(str::to_owned).collect::<Vec<_>>())
        .filter(|fields| fields[0] == locus)
        .collect()
}

/// El tracto `start..=end` (base uno) de cada copia según la verdad, por
/// (individuo, copia): las bases del alelo de repetición del locus si la copia
/// lleva una pieza suya, y si no las de la referencia con los SNV de sus
/// piezas. Así una copia que llevara además un SNV de la matriz dentro del
/// tracto se vería.
fn tracts_from_truth(
    root: &Root,
    reference: &[u8],
    locus: &str,
    start: usize,
    end: usize,
) -> BTreeMap<(String, u64), Vec<u8>> {
    let mut tracts = BTreeMap::new();
    for line in fs::read_to_string(root.published().join("outputs/truth.jsonl"))
        .expect("truth")
        .lines()
    {
        let record: Value = serde_json::from_str(line).expect("JSON line");
        if record["record_type"] != "haplotype_copy" {
            continue;
        }
        let mut tract = reference[start - 1..end].to_vec();
        for piece in record["current_pieces"].as_array().expect("pieces") {
            match piece["kind"].as_str().expect("kind") {
                "repeat_allele" if piece["locus_id"] == locus => {
                    tract = piece["bases"].as_str().expect("bases").as_bytes().to_vec();
                }
                "source" => {
                    for snp in piece["snps"].as_array().expect("snps") {
                        let position = snp["position"].as_u64().expect("position") as usize;
                        if (start - 1..end).contains(&position) {
                            tract[position + 1 - start] =
                                snp["alternate"].as_str().expect("alternate").as_bytes()[0];
                        }
                    }
                }
                _ => {}
            }
        }
        tracts.insert(
            (
                record["identity"]["individual_id"]
                    .as_str()
                    .expect("individual")
                    .to_owned(),
                record["identity"]["copy_index"].as_u64().expect("copy"),
            ),
            tract,
        );
    }
    tracts
}

/// El tracto de la referencia `start..=end` con una fila VCF anclada aplicada,
/// calculado aquí: lo que el alelo absorbido tiene que ser.
fn tract_with(
    reference: &[u8],
    start: usize,
    end: usize,
    position: usize,
    from: &str,
    to: &str,
) -> Vec<u8> {
    let low = position.min(start);
    let high = (position + from.len() - 1).max(end);
    let mut span = reference[low - 1..high].to_vec();
    let offset = position - low;
    assert_eq!(&span[offset..offset + from.len()], from.as_bytes());
    span.splice(offset..offset + from.len(), to.bytes());
    span[start - low..span.len() - (high - end)].to_vec()
}

fn detail(error: &Diagnostic) -> String {
    error.render_human()
}

// ---------------------------------------------------------------------------
// F2.2.25 (a): el locus absorbente, saturado.
// ---------------------------------------------------------------------------

/// Copias por población del escenario saturado.
const SATURATED_INDIVIDUALS: usize = 500;

/// **Un detectado absorbe un SNV y una deleción de una unidad, y la frecuencia
/// realizada de cada alelo en cada población sigue la fórmula de DP-IND-17,
/// calculada en la prueba** (REQ-IND-66, REQ-IND-70).
///
/// El fixture está **saturado** para que cada defecto se vea:
///
/// - el SNV `810 A>C` tiene 0,5 en `P1` y **0** en `P2`: repartir con un
///   vector común a las dos poblaciones le daría copias en `P2`;
/// - la deleción `800 GCA>G` borra una `CA` entera dentro del tracto y su
///   alelo, `(CA)9`, **es uno que el abanico también genera** —se comprueba
///   con la misma ejecución sin la deleción—, de modo que la regla «manda la
///   matriz» (DP-IND-18 (b)) se ejerce: sumar en ese alelo su parte del
///   abanico le daría de más;
/// - el SNV y la deleción no se solapan: son dos loci compuestos distintos
///   absorbidos en el mismo tracto, y ninguna copia puede llevar los dos.
///
/// La fórmula: en la población `P`, cada absorbido conserva su frecuencia de
/// la matriz `f_i,P`; cada alelo `j` del abanico que queda recibe
/// `p_j / Σ p × (1 − Σ f_P)`, con `p_j` la frecuencia efectiva que publica la
/// tabla de alelos y `Σ p` sobre los que quedan. Se compara cada alelo y cada
/// población con una tolerancia de cuatro errores típicos de la binomial;
/// donde lo esperado es 0, lo realizado tiene que ser 0 exacto.
///
/// Comprueba además que las filas absorbidas **no se sortean como loci de la
/// matriz**: ni las estadísticas de la efectiva ni la verdad tienen un locus
/// de la matriz en la 800 o la 810, y cada copia lleva en el tracto una de
/// las secuencias publicadas del locus, sin un SNV suelto encima.
///
/// **Debe fallar contra** (mutaciones sobre una copia del árbol, tabla en el
/// informe de la entrega): sumar frecuencias en el alelo duplicado; repartir
/// con el vector común; sortear la fila absorbida además como locus de la
/// matriz.
#[test]
fn a_saturated_absorbing_locus_follows_the_per_population_formula() {
    let reference = reference();
    let rows = [
        "chr1 810 A C P1 0.5",
        "chr1 810 A C P2 0",
        "chr1 800 GCA G P1 0.2",
        "chr1 800 GCA G P2 0.3",
        "chr1 2000 C T P1 0.5",
        "chr1 2000 C T P2 0.5",
    ];
    let populations = format!(
        "{}{}",
        population("P1", 2, SATURATED_INDIVIDUALS),
        population("P2", 2, SATURATED_INDIVIDUALS)
    );
    let root = Root::new("saturated");
    run(&root, SEED_A, &reference, &rows, SLIPPAGE, &populations)
        .unwrap_or_else(|error| panic!("{}", detail(&error)));

    let snv_allele = tract_with(&reference, 801, 820, 810, "A", "C");
    let deletion_allele = tract_with(&reference, 801, 820, 800, "GCA", "G");
    assert_eq!(deletion_allele, "CA".repeat(9).as_bytes());

    // El fixture no es degenerado: sin la deleción, el abanico del mismo
    // locus (misma semilla, mismos linajes) contiene `(CA)9`.
    let control = Root::new("saturated-control");
    run(
        &control,
        SEED_A,
        &reference,
        &[
            "chr1 810 A C P1 0.5",
            "chr1 810 A C P2 0",
            "chr1 2000 C T P1 0.5",
            "chr1 2000 C T P2 0.5",
        ],
        SLIPPAGE,
        &populations,
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    assert!(
        allele_rows(&control, CA_LOCUS)
            .iter()
            .any(|fields| fields[3] == "generated" && fields[2].as_bytes() == deletion_allele),
        "el abanico tiene que generar (CA)9 para que el duplicado se ejerza"
    );

    // Lo publicado: el abanico sin `(CA)9`, y los dos absorbidos detrás.
    let table = allele_rows(&root, CA_LOCUS);
    let fan: Vec<(Vec<u8>, f64)> = table
        .iter()
        .filter(|fields| fields[3] == "generated")
        .map(|fields| {
            (
                fields[2].as_bytes().to_vec(),
                fields[5].parse().expect("frecuencia efectiva"),
            )
        })
        .collect();
    assert!(
        fan.iter().all(|(bases, _)| *bases != deletion_allele),
        "el alelo del abanico con la secuencia de un absorbido se quita: {table:?}"
    );
    let absorbed: Vec<&Vec<String>> = table
        .iter()
        .filter(|fields| fields[3] == "population_snvs")
        .collect();
    assert_eq!(absorbed.len(), 2, "{table:?}");
    assert!(
        absorbed
            .iter()
            .any(|fields| fields[2].as_bytes() == deletion_allele)
            && absorbed
                .iter()
                .any(|fields| fields[2].as_bytes() == snv_allele),
        "{table:?}"
    );

    // La fórmula de DP-IND-17, aquí.
    let absorbed_frequency = [
        (
            "P1",
            [(snv_allele.clone(), 0.5), (deletion_allele.clone(), 0.2)],
        ),
        (
            "P2",
            [(snv_allele.clone(), 0.0), (deletion_allele.clone(), 0.3)],
        ),
    ];
    let fan_total: f64 = fan.iter().map(|(_, p)| p).sum();
    let tracts = tracts_from_truth(&root, &reference, CA_LOCUS, 801, 820);
    let published: BTreeSet<Vec<u8>> = table
        .iter()
        .map(|fields| fields[2].as_bytes().to_vec())
        .collect();
    for (population, absorbed) in &absorbed_frequency {
        let copies: Vec<&Vec<u8>> = tracts
            .iter()
            .filter(|((individual, _), _)| individual.starts_with(&format!("{population}-")))
            .map(|(_, tract)| tract)
            .collect();
        let n = copies.len() as f64;
        assert_eq!(copies.len(), 2 * SATURATED_INDIVIDUALS, "{population}");
        for tract in &copies {
            assert!(
                published.contains(*tract),
                "{population}: una copia lleva en el tracto algo que no es un alelo del locus \
                 (¿dos alelos a la vez?): {}",
                String::from_utf8_lossy(tract)
            );
        }
        let rest = 1.0 - absorbed.iter().map(|(_, f)| f).sum::<f64>();
        let mut expected: Vec<(Vec<u8>, f64)> = fan
            .iter()
            .map(|(bases, p)| (bases.clone(), p / fan_total * rest))
            .collect();
        expected.extend(absorbed.iter().cloned());
        for (bases, probability) in expected {
            let observed = copies.iter().filter(|tract| ***tract == bases).count() as f64 / n;
            let label = String::from_utf8_lossy(&bases).into_owned();
            if probability == 0.0 {
                assert_eq!(observed, 0.0, "{population} {label}");
                continue;
            }
            let tolerance = 4.0 * (probability * (1.0 - probability) / n).sqrt();
            assert!(
                (observed - probability).abs() <= tolerance,
                "{population} {label}: realizada {observed}, fórmula {probability} ± {tolerance}"
            );
        }
    }

    // Las filas absorbidas no son loci de la matriz.
    let effective = published_json(&root, "effective-config.json");
    let statistics = &effective["population_snvs"]["initial_population_statistics"];
    for population in statistics["populations"].as_array().expect("populations") {
        let positions: Vec<u64> = population["loci"]
            .as_array()
            .expect("loci")
            .iter()
            .map(|locus| locus["position_1based"].as_u64().expect("position"))
            .collect();
        assert_eq!(positions, vec![2000], "{population}");
    }
    let truth = fs::read_to_string(root.published().join("outputs/truth.jsonl")).expect("truth");
    for line in truth.lines() {
        let record: Value = serde_json::from_str(line).expect("JSON line");
        if record.get("case_kind").is_some() && record["case_kind"] != "repeat" {
            assert!(
                record["locus"]["start"] == 1999,
                "solo la fila de la 2000 tiene caso propio: {record}"
            );
        }
    }
    let metadata = published_json(&root, "repeat_catalog.metadata.json");
    assert_eq!(
        metadata["absorbed_variants"]
            .as_array()
            .map(|entries| entries
                .iter()
                .map(|entry| entry["variant"]["position"].as_u64().expect("position"))
                .collect::<Vec<_>>()),
        Some(vec![800, 810]),
        "{metadata}"
    );
}

// ---------------------------------------------------------------------------
// F2.2.25 (b): lo que no cabe se retira.
// ---------------------------------------------------------------------------

/// **Una deleción que borra a los dos lados del borde y un locus compuesto que
/// toca dos tractos retiran, con dos semillas** (REQ-IND-70, DP-IND-16 (a)).
///
/// - `819 CAG>C` borra la 820 (dentro del `(CA)10`) y la 821 (fuera): toca y
///   no cabe, y retira `SSR-1-801-820-CA`.
/// - `2616 A>AT` inserta una `T` entre la 2616, última base del `(CA)8`, y la
///   2617, primera del `A×11`: **cabe en cada uno por separado** (va en el
///   borde derecho del primero y en el izquierdo del segundo) y no cabe porque
///   toca los dos, y los retira a los dos. *Hasta la revisión de la entrega 3
///   usaba `2615 CAA>C`, que también cruza un borde y no podía fallar por la
///   regla de «toca exactamente uno».*
///
/// Con las dos semillas se retira lo mismo, con la misma causa, y nada se
/// absorbe: la clasificación no depende del sorteo.
#[test]
fn a_border_deletion_and_a_two_tract_locus_retire_with_two_seeds() {
    let reference = reference();
    let mut published = Vec::new();
    for seed in [SEED_A, SEED_B] {
        let root = Root::new("retire");
        run(
            &root,
            seed,
            &reference,
            &[
                "chr1 819 CAG C P1 0.5",
                "chr1 2616 A AT P1 0.5",
                "chr1 2000 C T P1 0.5",
            ],
            SLIPPAGE,
            &population("P1", 2, 3),
        )
        .unwrap_or_else(|error| panic!("{}", detail(&error)));
        let metadata = published_json(&root, "repeat_catalog.metadata.json");
        assert!(metadata.get("absorbed_variants").is_none(), "{metadata}");
        let retired: Vec<(String, u64, String)> = metadata["retired_tracts"]
            .as_array()
            .expect("retired")
            .iter()
            .map(|entry| {
                (
                    entry["locus_id"].as_str().expect("locus").to_owned(),
                    entry["variant"]["position"].as_u64().expect("position"),
                    entry["cause"].as_str().expect("cause").to_owned(),
                )
            })
            .collect();
        let loci: Vec<&str> = retired.iter().map(|(locus, ..)| locus.as_str()).collect();
        assert_eq!(
            loci,
            vec![CA_LOCUS, "SSR-1-2601-2616-CA", "SSR-1-2617-2627-A"],
            "{retired:?}"
        );
        assert_eq!(
            retired
                .iter()
                .map(|(_, position, _)| *position)
                .collect::<Vec<_>>(),
            vec![819, 2616, 2616]
        );
        assert!(
            retired
                .iter()
                .all(|(.., cause)| cause.ends_with("no cabe en él")),
            "{retired:?}"
        );
        published.push(retired);
    }
    assert_eq!(published[0], published[1]);
}

// ---------------------------------------------------------------------------
// DP-IND-18: el abanico vacío lo completa la referencia.
// ---------------------------------------------------------------------------

/// **Si todos los alelos del abanico coinciden con absorbidos, lo completa el
/// alelo de la referencia**, publicado con origen `generated` y frecuencias
/// declarada y efectiva 0 (decisión del responsable del 03/11/2026).
///
/// Un haploide, una copia, un linaje: el abanico tiene **un** alelo. La
/// matriz trae las cuatro longitudes vecinas, ±1 y ±2 unidades, en un solo
/// locus compuesto anclado en la 800 (comparten la base de anclaje), con 0,1
/// cada una. Con la semilla de la prueba el único linaje termina en una de
/// ellas —el control lo exige—, de modo que el abanico se queda vacío y la
/// tabla publica la referencia con 0, y los cuatro absorbidos. El juez de los
/// recursos publicados, que rehace el abanico y quita él mismo el duplicado,
/// acepta el paquete.
///
/// **Debe fallar contra** no completar con la referencia: el juez del abanico
/// espera la fila de la referencia y la ejecución se rechaza.
#[test]
fn an_empty_fan_is_completed_by_the_reference_allele() {
    let reference = reference();
    let tract = "CA".repeat(10);
    let root = Root::new("empty-fan");
    run(
        &root,
        EMPTY_FAN_SEED,
        &reference,
        &[
            "chr1 800 GCACA G P1 0.1",
            "chr1 800 GCA G P1 0.1",
            "chr1 800 G GCA P1 0.1",
            "chr1 800 G GCACA P1 0.1",
        ],
        SLIPPAGE,
        &population("P1", 1, 1),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    let table = allele_rows(&root, CA_LOCUS);
    let generated: Vec<&Vec<String>> = table
        .iter()
        .filter(|fields| fields[3] == "generated")
        .collect();
    assert_eq!(generated.len(), 1, "{table:?}");
    assert_eq!(
        (
            generated[0][2].as_str(),
            generated[0][4].as_str(),
            generated[0][5].as_str()
        ),
        (tract.as_str(), "0", "0"),
        "el abanico se vació y lo completa la referencia: {table:?}"
    );
    assert_eq!(
        table
            .iter()
            .filter(|fields| fields[3] == "population_snvs")
            .count(),
        4,
        "{table:?}"
    );
}

/// La semilla con la que el único linaje termina fuera de la referencia y
/// dentro de ±2 unidades. Elegida el 03/11/2026 probando las semillas 1 a 59 (vacían el abanico unas dos de cada tres; la 1 y la 3 no); el control
/// de la prueba exige que el abanico se haya vaciado, de modo que un cambio
/// del generador que la invalide se ve.
const EMPTY_FAN_SEED: &str = "0000000000000000000000000000000000000000000000000000000000000002";

// ---------------------------------------------------------------------------
// Declarados.
// ---------------------------------------------------------------------------

const DECLARED_CA: &str = "[[reference.repeat_loci]]\nid = \"STR-CA\"\nsequence = \"chr1\"\n\
     start = 801\nend = 820\nmotif = \"CA\"\n\n[reference.repeat_loci.slippage]\n\
     model = \"stepwise\"\nmean_events = 1.0\n\n";

/// El validador de esquemas **externo** (Python, `jsonschema`).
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

/// **Un declarado con deslizamiento propio absorbe** (REQ-IND-70) como un
/// detectado (con la sección de microsatélites, que todo locus declarado
/// exige; el declarado sustituye al tramo detectado y ajusta su
/// deslizamiento): su alelo absorbido va en `repeat_loci` de la
/// efectiva y del manifiesto, con origen `population_snvs`, su
/// `variant_id` y `null` en las frecuencias declarada y efectiva (decisión del
/// 03/11/2026). El validador externo acepta los dos documentos y rechaza la
/// efectiva si al alelo absorbido le falta el `variant_id` o lleva un número
/// en la frecuencia declarada.
#[test]
fn a_declared_locus_with_its_own_slippage_absorbs_and_the_schemas_accept_it() {
    let reference = reference();
    let root = Root::new("declared");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 810 A C P1 0.5", "chr1 2000 C T P1 0.5"],
        &format!("{SLIPPAGE}{DECLARED_CA}"),
        &population("P1", 2, 3),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    let effective = published_json(&root, "effective-config.json");
    let matrix = fs::read_to_string(root.published().join("population_snvs.tsv")).expect("TSV");
    let variant_id = matrix
        .lines()
        .find(|line| line.split('\t').nth(2) == Some("810"))
        .and_then(|line| line.split('\t').next())
        .expect("la fila de la 810")
        .to_owned();
    let locus = effective["repeat_loci"]
        .as_array()
        .expect("loci")
        .iter()
        .find(|locus| locus["id"] == "STR-CA")
        .expect("STR-CA");
    let absorbed: Vec<&Value> = locus["alleles"]
        .as_array()
        .expect("alleles")
        .iter()
        .filter(|allele| allele["origin"] == "population_snvs")
        .collect();
    assert_eq!(absorbed.len(), 1, "{locus}");
    assert_eq!(absorbed[0]["variant_id"], variant_id.as_str());
    assert!(absorbed[0]["declared_frequency"].is_null());
    assert!(absorbed[0]["effective_frequency"].is_null());
    assert_eq!(
        absorbed[0]["sequence"]
            .as_str()
            .expect("sequence")
            .as_bytes(),
        tract_with(&reference, 801, 820, 810, "A", "C").as_slice()
    );
    let manifest = published_json(&root, "manifest.json");
    assert!(external_schema_accepts(
        "effective-config-v6.schema.json",
        &effective,
        &root,
        "effective"
    ));
    assert!(external_schema_accepts(
        "manifest-general-v6.schema.json",
        &manifest,
        &root,
        "manifest"
    ));
    let index = locus["alleles"]
        .as_array()
        .expect("alleles")
        .iter()
        .position(|allele| allele["origin"] == "population_snvs")
        .expect("index");
    let mut without_id = effective.clone();
    let locus_index = effective["repeat_loci"]
        .as_array()
        .expect("loci")
        .iter()
        .position(|locus| locus["id"] == "STR-CA")
        .expect("index");
    without_id["repeat_loci"][locus_index]["alleles"][index]
        .as_object_mut()
        .expect("allele")
        .remove("variant_id");
    assert!(!external_schema_accepts(
        "effective-config-v6.schema.json",
        &without_id,
        &root,
        "without-id"
    ));
    let mut with_number = effective.clone();
    with_number["repeat_loci"][locus_index]["alleles"][index]["declared_frequency"] =
        serde_json::json!(0.5);
    assert!(!external_schema_accepts(
        "effective-config-v6.schema.json",
        &with_number,
        &root,
        "with-number"
    ));
}

/// **Dos SNV que caben en un declarado y suman más de 1 en una población
/// rechazan el escenario** con un mensaje que nombra el locus y las filas
/// (decisión del responsable del 03/11/2026), igual con dos semillas. Dentro
/// de la tolerancia (0,6 + 0,4 escrito como 0,4000000001) la ejecución
/// publica. **Lo que esta prueba no ve, dicho sin adornos:** que se
/// normalicen. Quitar la normalización cambia cada frecuencia como mucho en
/// 1e-9, que no mueve ningún sorteo de esta prueba ni nada que publique; el
/// borde inclusivo de la tolerancia lo fija
/// `the_tolerance_edge_is_inclusive_and_one_step_beyond_does_not_fit`.
#[test]
fn absorbed_rows_of_a_declared_locus_above_one_are_rejected() {
    let reference = reference();
    let mut diagnostics = Vec::new();
    for seed in [SEED_A, SEED_B] {
        let root = Root::new("declared-excess");
        let error = run(
            &root,
            seed,
            &reference,
            &["chr1 810 A C P1 0.6", "chr1 815 C G P1 0.6"],
            &format!("{SLIPPAGE}{DECLARED_CA}"),
            &population("P1", 2, 3),
        )
        .expect_err("dos absorbidos que suman 1,2 no caben");
        let text = detail(&error);
        assert!(
            text.contains("locus STR-CA")
                && text.contains("suman 1.2")
                && text.contains("en la población P1"),
            "{text}"
        );
        diagnostics.push(text.split(" path=").next().unwrap_or_default().to_owned());
    }
    assert_eq!(diagnostics[0], diagnostics[1]);
    let root = Root::new("declared-tolerance");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 810 A C P1 0.6", "chr1 815 C G P1 0.4000000001"],
        &format!("{SLIPPAGE}{DECLARED_CA}"),
        &population("P1", 2, 3),
    )
    .unwrap_or_else(|error| panic!("dentro de la tolerancia: {}", detail(&error)));
}

// ---------------------------------------------------------------------------
// F2.2.27: el VCF.
// ---------------------------------------------------------------------------

/// `bcftools norm` 1.24 (DTC-066) con la referencia publicada.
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

/// **El registro del microsatélite lleva el alelo absorbido como un alelo más
/// y `bcftools` 1.24 lo da por bueno** (F2.2.27, DTC-064 a 066).
///
/// El VCF de texto tiene un registro en la 800 con `REF` la base de anclaje
/// (la `G` de la 800, anclaje siempre desde la entrega 3 bis) y el `(CA)10`,
/// y, entre sus `ALT`, el ancla y el tracto con el SNV de la 810 aplicado;
/// ningún registro propio en la 810. Cada copia reconstruida desde el `GT` del registro lleva en el
/// tracto lo que dice la verdad. `bcftools norm --check-ref e` acepta el
/// fichero, y lo normalizado sigue diciendo el cambio absorbido (el registro
/// tal cual o, recortado lo común con la referencia, el cambio de la 810).
#[test]
fn the_microsatellite_record_carries_the_absorbed_allele_and_bcftools_keeps_it() {
    let reference = reference();
    let root = Root::new("vcf");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 810 A C P1 0.6", "chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!("{}{VCF}", population("P1", 2, 4)),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    let absorbed = tract_with(&reference, 801, 820, 810, "A", "C");
    let vcf = fs::read_to_string(root.published().join("outputs/truth.vcf")).expect("VCF");
    let body: Vec<Vec<&str>> = vcf
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect())
        .collect();
    assert!(
        body.iter().all(|fields| fields[1] != "810"),
        "la variante absorbida no tiene registro propio: {vcf}"
    );
    let record = body
        .iter()
        .find(|fields| fields[1] == "800")
        .expect("el registro del microsatélite, en su base de anclaje");
    assert_eq!(record[3], format!("G{}", "CA".repeat(10)));
    let alternates: Vec<&str> = record[4].split(',').collect();
    assert!(
        alternates
            .iter()
            .all(|alternate| alternate.starts_with('G')),
        "cada ALT lleva la base de anclaje: {alternates:?}"
    );
    let index = alternates
        .iter()
        .position(|alternate| alternate.as_bytes()[1..] == *absorbed.as_slice())
        .expect("el alelo absorbido es un ALT del registro")
        + 1;
    let samples: Vec<&str> = vcf
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .expect("cabecera")
        .split('\t')
        .skip(9)
        .collect();
    let tracts = tracts_from_truth(&root, &reference, CA_LOCUS, 801, 820);
    let mut carriers = 0;
    for (sample, genotype) in samples.iter().zip(&record[9..]) {
        for (phase, allele) in genotype.split('|').enumerate() {
            let allele: usize = allele.parse().expect("GT");
            let expected = &tracts[&((*sample).to_owned(), phase as u64)];
            let from_vcf = if allele == 0 {
                record[3].as_bytes()
            } else {
                alternates[allele - 1].as_bytes()
            };
            assert_eq!(&from_vcf[1..], expected.as_slice(), "{sample} {phase}");
            carriers += usize::from(allele == index);
        }
    }
    assert!(carriers > 0, "ninguna copia lleva el alelo absorbido");
    // `bcftools norm` lo acepta con la comprobación de la referencia
    // (`--check-ref e`), y lo que publica sigue diciendo el cambio absorbido:
    // o el registro del microsatélite tal cual o, recortado lo común, el
    // cambio de base de la 810.
    let normalized = bcftools_norm(&root);
    // DTC-064: recortar no cambia ninguna secuencia de alelo. Los alelos de
    // los registros que caen en el tramo del microsatélite, reconstruidos
    // contra la referencia sobre el mismo tramo, son el mismo multiconjunto
    // antes y después de `bcftools norm`.
    assert_eq!(
        alleles_over_window(&vcf, &reference, 800, 821),
        alleles_over_window(&normalized, &reference, 800, 821),
        "bcftools cambió alguna secuencia de alelo: {normalized}"
    );
    let kept = normalized
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .any(|fields| {
            (fields[1] == "801" && fields[4] == record[4])
                || (fields[1] == "810"
                    && fields[3] == "A"
                    && fields[4].split(',').any(|alternate| alternate == "C"))
        });
    assert!(kept, "bcftools conserva el cambio absorbido: {normalized}");
}

/// **Un registro de microsatélite fundido con un SNV en la base anterior al
/// tracto ya tiene ancla y no gana otra** (anclaje siempre, entrega 3 bis;
/// DTC-064, nota del 04/11/2026). El SNV `800 G>T` de la matriz no toca el
/// `(CA)10` de 801..820 —un SNV en la base anterior no toca— y queda como
/// locus de la matriz; el registro del microsatélite, anclado en la 800, pisa
/// el suyo y los dos se funden. El registro empieza en la 800, con `REF` de
/// 21 bases: la base de la 800, **que cuenta como ancla aunque unas copias
/// lleven en ella la `T`**, y el tracto. No se antepone la 799. `bcftools`
/// 1.24 lo acepta y normalizarlo no cambia ninguna secuencia de alelo.
///
/// El oráculo semántico del VCF, que **no** corre al publicar, se llama aquí.
///
/// **Debe fallar contra** anteponer la base de anclaje al registro ya
/// construido en vez de al intervalo de cada alelo con tracto —el registro
/// fundido empezaría en la 799—, en el productor (lo ve la posición) y en el
/// oráculo (rechaza el VCF del productor); y contra no anclar, en los dos.
/// Comprobado el 04/11/2026 mutando una copia aparte.
#[test]
fn a_record_fused_with_a_snv_on_the_anchor_base_takes_no_second_anchor() {
    let reference = reference();
    let root = Root::new("fused-anchor");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 800 G T P1 0.3", "chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!("{}{VCF}", population("P1", 2, 12)),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    let vcf = fs::read_to_string(root.published().join("outputs/truth.vcf")).expect("VCF");
    let body: Vec<Vec<&str>> = vcf
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect())
        .collect();
    assert!(
        body.iter().all(|fields| fields[1] != "799"),
        "no se antepone una segunda base: {vcf}"
    );
    let record = body
        .iter()
        .find(|fields| fields[1] == "800")
        .expect("el registro fundido");
    assert_eq!(record[3], format!("G{}", "CA".repeat(10)), "{vcf}");
    let alternates: Vec<&str> = record[4].split(',').collect();
    // Control: el registro funde de verdad las dos cosas. Hay copias con el
    // SNV en la base de anclaje y copias sin él y con otro tracto; si no, no
    // habría registro fundido que juzgar.
    assert!(
        alternates
            .iter()
            .any(|alternate| alternate.starts_with('T')),
        "alguna copia lleva el SNV en la base de anclaje: {alternates:?}"
    );
    assert!(
        alternates
            .iter()
            .any(|alternate| alternate.starts_with('G') && alternate[1..] != "CA".repeat(10)),
        "alguna copia sin el SNV lleva otro tracto: {alternates:?}"
    );
    assert!(record[7].contains("RN="), "{}", record[7]);
    validate_published_vcf_semantics(
        &root.published().join("resources/references/ref-main.fa"),
        &root.published().join("outputs/truth.jsonl"),
        &root.published().join("outputs/truth.vcf"),
    )
    .unwrap_or_else(|error| panic!("el oráculo semántico rechaza el VCF: {error:?}"));
    let normalized = bcftools_norm(&root);
    assert_eq!(
        alleles_over_window(&vcf, &reference, 800, 821),
        alleles_over_window(&normalized, &reference, 800, 821),
    );
}

/// **El alelo absorbido de una inserción en el borde se anota entero:
/// `T(CA)10` lleva `RUC=10.5;RB=21`** (DTC-105, nota del 05/11/2026, que
/// revocó el `RUC=10;RB=20` del día anterior). La inserción `800 G>GT` de la
/// matriz cabe en el `(CA)10` de 801..820 y su alelo es el tracto con la `T`
/// delante; un alelo absorbido es un alelo del tracto y su bloque cubre todas
/// sus bases. En el VCF, su `ALT` es la base de anclaje y ese alelo,
/// `GT(CA)10`, y su secuencia repetida es un `CA` de 21 bases. El oráculo
/// semántico, que no corre al publicar, se llama aquí.
///
/// **Debe fallar contra** derivar de las bases la anotación de cada `ALT`
/// del registro —la regla de las copias con las mismas bases y anotaciones
/// distintas, aplicada a todos—, que daría 20 bases y 10 unidades
/// (comprobado el 05/11/2026 mutando una copia aparte).
#[test]
fn an_absorbed_border_insertion_is_annotated_with_all_its_bases() {
    let reference = reference();
    let root = Root::new("border-insertion");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 800 G GT P1 0.5", "chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!("{}{VCF}", population("P1", 2, 4)),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    assert_eq!(
        classification(&root),
        (vec![(CA_LOCUS.to_owned(), 800)], vec![]),
        "control: la inserción se absorbe"
    );
    let vcf = fs::read_to_string(root.published().join("outputs/truth.vcf")).expect("VCF");
    let record: Vec<&str> = vcf
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .find(|fields| fields[1] == "800")
        .unwrap_or_else(|| panic!("el registro del microsatélite: {vcf}"));
    let alternates: Vec<&str> = record[4].split(',').collect();
    let absorbed = format!("GT{}", "CA".repeat(10));
    let index = alternates
        .iter()
        .position(|alternate| *alternate == absorbed)
        .unwrap_or_else(|| panic!("el alelo absorbido es un ALT: {record:?}"));
    let list = |key: &str| -> Vec<&str> {
        record[7]
            .split(';')
            .find_map(|field| field.strip_prefix(&format!("{key}=")))
            .unwrap_or_else(|| panic!("{key}: {}", record[7]))
            .split(',')
            .collect()
    };
    let counts: Vec<usize> = list("RN")
        .iter()
        .map(|value| value.parse().expect("RN"))
        .collect();
    assert_eq!(counts[index], 1, "{}", record[7]);
    let offset: usize = counts[..index].iter().sum();
    assert_eq!(list("RUS")[offset], "CA", "{}", record[7]);
    assert_eq!(list("RB")[offset], "21", "{}", record[7]);
    assert_eq!(list("RUC")[offset], "10.5", "{}", record[7]);
    validate_published_vcf_semantics(
        &root.published().join("resources/references/ref-main.fa"),
        &root.published().join("outputs/truth.jsonl"),
        &root.published().join("outputs/truth.vcf"),
    )
    .unwrap_or_else(|error| panic!("el oráculo semántico rechaza el VCF: {error:?}"));
}

/// El multiconjunto de alelos de los registros de `vcf` contenidos en
/// `first..=last` (base uno), cada uno reconstruido contra la referencia sobre
/// ese tramo entero: lo que DTC-064 exige que `bcftools norm` no cambie.
fn alleles_over_window(vcf: &str, reference: &[u8], first: usize, last: usize) -> Vec<Vec<u8>> {
    let mut alleles = Vec::new();
    for line in vcf.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let position: usize = fields[1].parse().expect("POS");
        let end = position + fields[3].len() - 1;
        if position < first || end > last {
            continue;
        }
        for allele in std::iter::once(fields[3]).chain(fields[4].split(',')) {
            let mut sequence = reference[first - 1..position - 1].to_vec();
            sequence.extend_from_slice(allele.as_bytes());
            sequence.extend_from_slice(&reference[end..last]);
            alleles.push(sequence);
        }
    }
    alleles.sort();
    alleles
}

// ---------------------------------------------------------------------------
// F2.2.28: el SNP escrito a mano dentro de un microsatélite.
// ---------------------------------------------------------------------------

fn written_snp(
    event_id: &str,
    individual: &str,
    phase: u8,
    position: usize,
    from: char,
    to: char,
) -> String {
    format!(
        "[[direct_events]]\nevent_id = \"{event_id}\"\nindividual_id = \"{individual}\"\n\
         phase = {phase}\nkind = \"snp\"\ncontig = \"chr1\"\nposition_1based = {position}\n\
         ref = \"{from}\"\nalt = \"{to}\"\n\n"
    )
}

/// **Un SNP escrito a mano dentro de un detectado y otro dentro de un
/// declarado con deslizamiento dan a su copia el alelo de la referencia con
/// el SNP aplicado**, con dos semillas, sin rechazo (REQ-IND-70, DP-IND-19 (b),
/// paso F2.2.28):
///
/// - en la verdad, la copia 0 de `P1-1` lleva en el `(CA)10` detectado el
///   tracto de la referencia con la 812 cambiada, y la copia 1 de `P1-2` lleva
///   en el `(CA)8` declarado el suyo con la 2604 cambiada; el resto de las
///   copias lleva lo que sorteó;
/// - en la tabla de alelos y en `repeat_loci` de la efectiva, cada uno es un
///   alelo `direct_event` con el identificador del evento y `.`/`null` en las
///   frecuencias, con una copia realizada;
/// - en el VCF, el `GT` de esas copias es ese alelo.
///
/// Las lecturas sobre un tracto con un alelo `direct_event` las juzga el
/// escenario de la batería de parejas finales
/// (`tests/final_pairs_against_truth.rs`). En un **declarado con alelos
/// escritos** el mismo SNP se rechaza como hoy (S-32).
#[test]
fn a_written_snp_inside_a_microsatellite_takes_the_reference_allele_with_it() {
    let reference = reference();
    assert_eq!(reference[811], b'A');
    assert_eq!(reference[2603], b'A');
    let declared = "[[reference.repeat_loci]]\nid = \"STR-CA8\"\nsequence = \"chr1\"\n\
         start = 2601\nend = 2616\nmotif = \"CA\"\n\n[reference.repeat_loci.slippage]\n\
         model = \"stepwise\"\nmean_events = 1.0\n\n";
    for seed in [SEED_A, SEED_B] {
        let root = Root::new("written");
        run(
            &root,
            seed,
            &reference,
            &["chr1 2000 C T P1 0.5"],
            &format!("{SLIPPAGE}{declared}"),
            &format!(
                "{}{VCF}{}{}",
                population("P1", 2, 3),
                written_snp("snp-detected", "P1-1", 0, 812, 'A', 'G'),
                written_snp("snp-declared", "P1-2", 1, 2604, 'A', 'T'),
            ),
        )
        .unwrap_or_else(|error| panic!("{}", detail(&error)));
        let detected = tract_with(&reference, 801, 820, 812, "A", "G");
        let declared_allele = tract_with(&reference, 2601, 2616, 2604, "A", "T");
        let tracts = tracts_from_truth(&root, &reference, CA_LOCUS, 801, 820);
        assert_eq!(tracts[&("P1-1".to_owned(), 0)], detected);
        assert!(
            tracts
                .iter()
                .filter(|(key, _)| **key != ("P1-1".to_owned(), 0))
                .all(|(_, tract)| *tract != detected)
        );
        let declared_tracts = tracts_from_truth(&root, &reference, "STR-CA8", 2601, 2616);
        assert_eq!(declared_tracts[&("P1-2".to_owned(), 1)], declared_allele);
        // Procedencia `explicit` con el evento escrito (04/11/2026).
        for (individual, copy, locus, event) in [
            ("P1-1", 0, CA_LOCUS, "snp-detected"),
            ("P1-2", 1, "STR-CA8", "snp-declared"),
        ] {
            let (piece, history) = repeat_provenance(&root, individual, copy, locus);
            assert_eq!(piece, ("explicit".to_owned(), event.to_owned()));
            assert_eq!(
                history,
                ("explicit".to_owned(), event.to_owned(), event.to_owned())
            );
        }
        let rows = allele_rows(&root, CA_LOCUS);
        let direct: Vec<&Vec<String>> = rows
            .iter()
            .filter(|fields| fields[3] == "direct_event")
            .collect();
        assert_eq!(direct.len(), 1, "{rows:?}");
        assert_eq!(direct[0][2].as_bytes(), detected.as_slice());
        assert_eq!((direct[0][4].as_str(), direct[0][5].as_str()), (".", "."));
        assert_eq!(direct[0][6], "1");
        assert_eq!(direct[0][13], "snp-detected");
        let effective = published_json(&root, "effective-config.json");
        let locus = effective["repeat_loci"]
            .as_array()
            .expect("loci")
            .iter()
            .find(|locus| locus["id"] == "STR-CA8")
            .expect("STR-CA8");
        let declared_direct: Vec<&Value> = locus["alleles"]
            .as_array()
            .expect("alleles")
            .iter()
            .filter(|allele| allele["origin"] == "direct_event")
            .collect();
        assert_eq!(declared_direct.len(), 1, "{locus}");
        assert_eq!(declared_direct[0]["variant_id"], "snp-declared");
        assert!(declared_direct[0]["declared_frequency"].is_null());
        assert_eq!(
            declared_direct[0]["sequence"]
                .as_str()
                .expect("sequence")
                .as_bytes(),
            declared_allele.as_slice()
        );
        // El VCF: el `GT` de cada una de esas copias es el alelo con el SNP.
        let vcf = fs::read_to_string(root.published().join("outputs/truth.vcf")).expect("VCF");
        let samples: Vec<&str> = vcf
            .lines()
            .find(|line| line.starts_with("#CHROM"))
            .expect("cabecera")
            .split('\t')
            .skip(9)
            .collect();
        // Los registros empiezan en la base de anclaje, la anterior al tracto
        // (anclaje siempre, entrega 3 bis), y cada `ALT` la lleva delante. El
        // de la 2600 abarca además el `A×11` pegado de 2617..2627: su base de
        // anclaje es la última del `(CA)8`, que alguna copia cambia, y los dos
        // se funden. Se comparan `REF` y el `ALT` **enteros**: el ancla, el
        // tracto con el SNP y, en la 2600, el `A×11` de esa copia según la
        // verdad. Si el registro no abarcara el `A×11`, el `ALT` sería más
        // corto.
        let a_tract = tracts_from_truth(&root, &reference, "SSR-1-2617-2627-A", 2617, 2627);
        for (position, end, sample, phase, expected, following) in [
            ("800", 820_usize, "P1-1", 0_usize, &detected, Vec::new()),
            (
                "2600",
                2627,
                "P1-2",
                1,
                &declared_allele,
                a_tract[&("P1-2".to_owned(), 1)].clone(),
            ),
        ] {
            let record: Vec<&str> = vcf
                .lines()
                .filter(|line| !line.starts_with('#'))
                .map(|line| line.split('\t').collect::<Vec<_>>())
                .find(|fields| fields[1] == position)
                .unwrap_or_else(|| panic!("registro en {position}: {vcf}"));
            let start: usize = position.parse().expect("POS");
            assert_eq!(
                record[3].as_bytes(),
                &reference[start - 1..end],
                "{position}: {record:?}"
            );
            let column = samples
                .iter()
                .position(|name| *name == sample)
                .expect("muestra");
            let allele: usize = record[9 + column]
                .split('|')
                .nth(phase)
                .expect("fase")
                .parse()
                .expect("GT");
            let alternates: Vec<&str> = record[4].split(',').collect();
            assert!(allele > 0, "{position}: {record:?}");
            let mut whole = vec![reference[start - 1]];
            whole.extend_from_slice(expected);
            whole.extend_from_slice(&following);
            assert_eq!(
                alternates[allele - 1].as_bytes(),
                whole.as_slice(),
                "{position}: {record:?}"
            );
        }
    }
    // En un declarado con alelos escritos, el rechazo de hoy.
    let root = Root::new("written-declared-alleles");
    let error = run(
        &root,
        SEED_A,
        &reference,
        &["chr1 2000 C T P1 0.5"],
        &format!(
            "{SLIPPAGE}[[reference.repeat_loci]]\nid = \"STR-WRITTEN\"\nsequence = \"chr1\"\n\
             start = 801\nend = 820\nmotif = \"CA\"\n\n[[reference.repeat_loci.alleles]]\n\
             sequence = \"CACACACACACACACACACA\"\nfrequency = 1.0\n\n"
        ),
        &format!(
            "{}{}",
            population("P1", 2, 3),
            written_snp("snp-written", "P1-1", 0, 812, 'A', 'G')
        ),
    )
    .expect_err("un declarado con alelos escritos rechaza el SNP");
    let text = detail(&error);
    assert!(
        text.contains("STR-WRITTEN") && text.contains("snp-written"),
        "{text}"
    );
}

/// **Un SNP escrito a mano dentro de un microsatélite que ha absorbido un
/// *indel* de la matriz se rechaza** (REQ-IND-69, decisión del responsable del
/// 03/11/2026), con el mismo diagnóstico con dos semillas, nombrando el evento,
/// el locus y el *indel*.
#[test]
fn a_written_snp_inside_a_microsatellite_with_an_absorbed_indel_is_rejected() {
    let reference = reference();
    let mut diagnostics = Vec::new();
    for seed in [SEED_A, SEED_B] {
        let root = Root::new("written-indel");
        let error = run(
            &root,
            seed,
            &reference,
            &["chr1 800 GCA G P1 0.3", "chr1 2000 C T P1 0.5"],
            SLIPPAGE,
            &format!(
                "{}{}",
                population("P1", 2, 3),
                written_snp("snp-inside", "P1-1", 0, 812, 'A', 'G')
            ),
        )
        .expect_err("REQ-IND-69 manda");
        let text = detail(&error);
        assert!(
            text.contains("snp-inside") && text.contains(CA_LOCUS) && text.contains("REQ-IND-69"),
            "{text}"
        );
        diagnostics.push(text.split(" path=").next().unwrap_or_default().to_owned());
    }
    assert_eq!(diagnostics[0], diagnostics[1]);
}

// ---------------------------------------------------------------------------
// Tras la revisión adversarial de la entrega 3 (04/11/2026).
// ---------------------------------------------------------------------------

/// Entradas `(locus, posición de la fila)` de una lista del metadato.
type CatalogEntries = Vec<(String, u64)>;

/// (absorbidos, retirados) del metadato del catálogo.
fn classification(root: &Root) -> (CatalogEntries, CatalogEntries) {
    let metadata = published_json(root, "repeat_catalog.metadata.json");
    let read = |key: &str| {
        metadata
            .get(key)
            .and_then(Value::as_array)
            .map(|entries| {
                entries
                    .iter()
                    .map(|entry| {
                        (
                            entry["locus_id"].as_str().expect("locus").to_owned(),
                            entry["variant"]["position"].as_u64().expect("position"),
                        )
                    })
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default()
    };
    (read("absorbed_variants"), read("retired_tracts"))
}

/// **Una deleción que borra el tracto entero no cabe**, como estado intermedio
/// decidido por el responsable el 04/11/2026: su alelo de cero repeticiones
/// llegará con la entrega 3 bis del plan, cuya base de anclaje en los
/// registros de microsatélite del VCF ya está, pero cuyo alelo de cero
/// repeticiones espera una decisión (nota del 04/11/2026 del paso F2.2.28 bis).
/// La deleción
/// `800 G(CA)10>G` retira el detectado, con una causa que lo dice, y rechaza
/// el declarado con un mensaje en castellano que nombra el locus y la fila.
/// Una deleción que deja una base del tracto —`800 G(CA)9C>G`, que deja la
/// `A` de la 820— se sigue absorbiendo.
///
/// **Debe fallar contra** el código de la primera ronda, donde la deleción
/// entera «cabía» y la ejecución abortaba con un tracto vacío.
#[test]
fn a_deletion_of_the_whole_tract_does_not_fit_yet() {
    let reference = reference();
    let whole = format!("chr1 800 G{} G P1 0.2", "CA".repeat(10));
    let root = Root::new("whole-detected");
    run(
        &root,
        SEED_A,
        &reference,
        &[whole.as_str(), "chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!("{}{VCF}", population("P1", 2, 4)),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    assert_eq!(
        classification(&root),
        (vec![], vec![(CA_LOCUS.to_owned(), 800)])
    );
    let metadata = published_json(&root, "repeat_catalog.metadata.json");
    let cause = metadata["retired_tracts"][0]["cause"]
        .as_str()
        .expect("cause");
    assert!(
        cause.starts_with("la deleción")
            && cause.contains("borra el tracto entero y no cabe en él")
            && cause.contains("cero repeticiones")
            && cause.contains("entrega 3 bis"),
        "{cause}"
    );

    let root = Root::new("whole-declared");
    let error = run(
        &root,
        SEED_A,
        &reference,
        &[whole.as_str(), "chr1 2000 C T P1 0.5"],
        &format!("{SLIPPAGE}{DECLARED_CA}"),
        &population("P1", 2, 4),
    )
    .expect_err("un declarado no se retira");
    let text = detail(&error);
    let matrix = fs::read_to_string(root.0.join("snvs.tsv")).expect("matrix");
    assert!(matrix.contains("CACA"), "{matrix}");
    assert!(
        text.contains("locus STR-CA")
            && text.contains("la deleción")
            && text.contains("anclada en chr1:800 borra el tracto entero")
            && text.contains("cero repeticiones"),
        "{text}"
    );

    let almost = format!("chr1 800 G{}C G P1 0.2", "CA".repeat(9));
    let root = Root::new("almost-whole");
    run(
        &root,
        SEED_A,
        &reference,
        &[almost.as_str(), "chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!("{}{VCF}", population("P1", 2, 4)),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    assert_eq!(
        classification(&root),
        (vec![(CA_LOCUS.to_owned(), 800)], vec![])
    );
    assert!(
        allele_rows(&root, CA_LOCUS)
            .iter()
            .any(|fields| fields[3] == "population_snvs" && fields[2] == "A"),
        "el alelo absorbido es la A que queda"
    );
}

/// **Un SNP escrito a mano igual a un alelo absorbido tiene su propia fila
/// `direct_event`** (decisión del responsable del 04/11/2026). El SNV
/// `810 A>C` (0,2) se absorbe; el SNP escrito `e-same` pone esa misma base en
/// la copia 0 de `P1-1`. La tabla de alelos lleva las dos filas, con la misma
/// secuencia y distinto origen; la fila `direct_event` cuenta exactamente una
/// copia, y la absorbida, las demás copias que llevan esa secuencia, contadas
/// aquí en la verdad. El VCF trabaja por secuencia: el registro del
/// microsatélite tiene **un solo** `ALT` con esa secuencia, sin repetirlo, y la
/// copia lo lleva en su `GT`; el oráculo semántico del VCF, que no corre al
/// publicar y se llama aquí, lo acepta.
///
/// **Debe fallar contra** el código de la primera ronda, donde la copia tomaba
/// el alelo absorbido y no había fila `direct_event`.
#[test]
fn a_written_snp_equal_to_an_absorbed_allele_has_its_own_row() {
    let reference = reference();
    let root = Root::new("direct-absorbed");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 810 A C P1 0.2", "chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!(
            "{}{VCF}{}",
            population("P1", 2, 4),
            written_snp("e-same", "P1-1", 0, 810, 'A', 'C'),
        ),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    let allele = tract_with(&reference, 801, 820, 810, "A", "C");
    let rows = allele_rows(&root, CA_LOCUS);
    let same: Vec<&Vec<String>> = rows
        .iter()
        .filter(|fields| fields[2].as_bytes() == allele.as_slice())
        .collect();
    assert_eq!(
        same.iter()
            .map(|fields| fields[3].as_str())
            .collect::<Vec<_>>(),
        vec!["population_snvs", "direct_event"],
        "{rows:?}"
    );
    assert_eq!(same[1][13], "e-same");
    assert_eq!(same[1][6], "1");
    let tracts = tracts_from_truth(&root, &reference, CA_LOCUS, 801, 820);
    assert_eq!(tracts[&("P1-1".to_owned(), 0)], allele);
    let carriers = tracts.values().filter(|tract| **tract == allele).count();
    assert_eq!(
        same[0][6],
        (carriers - 1).to_string(),
        "la fila absorbida cuenta las demás copias con esa secuencia"
    );
    let vcf = fs::read_to_string(root.published().join("outputs/truth.vcf")).expect("VCF");
    let record: Vec<&str> = vcf
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .find(|fields| fields[1] == "800")
        .expect("registro del microsatélite, en su base de anclaje");
    let alternates: Vec<&str> = record[4].split(',').collect();
    assert_eq!(
        alternates
            .iter()
            .filter(|alternate| alternate.as_bytes()[1..] == *allele.as_slice())
            .count(),
        1,
        "{record:?}"
    );
    let unique: BTreeSet<&&str> = alternates.iter().collect();
    assert_eq!(unique.len(), alternates.len(), "ALT repetido: {record:?}");
    validate_published_vcf_semantics(
        &root.published().join("resources/references/ref-main.fa"),
        &root.published().join("outputs/truth.jsonl"),
        &root.published().join("outputs/truth.vcf"),
    )
    .unwrap_or_else(|error| panic!("el oráculo semántico rechaza el VCF: {error:?}"));
    // La verdad atribuye el alelo de esa copia al evento escrito, no al azar
    // del locus (decidido por el responsable el 04/11/2026); las demás copias
    // con la misma secuencia lo sortearon.
    let (piece, history) = repeat_provenance(&root, "P1-1", 0, CA_LOCUS);
    assert_eq!(piece, ("explicit".to_owned(), "e-same".to_owned()));
    assert_eq!(
        history,
        (
            "explicit".to_owned(),
            "e-same".to_owned(),
            "e-same".to_owned()
        )
    );
    for (key, tract) in &tracts {
        if *tract == allele && *key != ("P1-1".to_owned(), 0) {
            let (piece, _) = repeat_provenance(&root, &key.0, key.1, CA_LOCUS);
            assert_eq!(piece, ("random".to_owned(), CA_LOCUS.to_owned()));
        }
    }
}

/// **Dos copias con el mismo SNP escrito comparten una fila `direct_event`**,
/// que nombra los dos eventos, y cada una lleva el tracto con el cambio y lo
/// atribuye en la verdad a **su** evento (procedencia `explicit`). Un solo SNP
/// por copia y microsatélite (decisión del responsable del 04/11/2026; hasta
/// entonces esta prueba ponía dos en cada copia). **Debe fallar contra** no
/// reutilizar la fila `direct_event` de otra copia (dos filas iguales, que
/// además rechaza el juez del catálogo).
#[test]
fn copies_with_the_same_written_snp_share_one_direct_event_row() {
    let reference = reference();
    let root = Root::new("direct-shared");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!(
            "{}{VCF}{}{}",
            population("P1", 2, 4),
            written_snp("e1", "P1-1", 0, 812, 'A', 'G'),
            written_snp("e3", "P1-2", 1, 812, 'A', 'G'),
        ),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    let rows = allele_rows(&root, CA_LOCUS);
    let direct: Vec<&Vec<String>> = rows
        .iter()
        .filter(|fields| fields[3] == "direct_event")
        .collect();
    assert_eq!(direct.len(), 1, "{rows:?}");
    assert_eq!(direct[0][13], "e1,e3");
    assert_eq!(direct[0][6], "2");
    let expected = tract_with(&reference, 801, 820, 812, "A", "G");
    let tracts = tracts_from_truth(&root, &reference, CA_LOCUS, 801, 820);
    assert_eq!(tracts[&("P1-1".to_owned(), 0)], expected);
    assert_eq!(tracts[&("P1-2".to_owned(), 1)], expected);
    for (individual, copy, event) in [("P1-1", 0, "e1"), ("P1-2", 1, "e3")] {
        let (piece, history) = repeat_provenance(&root, individual, copy, CA_LOCUS);
        assert_eq!(piece, ("explicit".to_owned(), event.to_owned()));
        assert_eq!(
            history,
            ("explicit".to_owned(), event.to_owned(), event.to_owned())
        );
    }
}

/// **Dos SNP escritos a mano en la misma copia y el mismo microsatélite se
/// rechazan antes de simular** (decisión del responsable del 04/11/2026), con
/// un mensaje que nombra el locus, la copia y los eventos; igual con dos
/// semillas. En copias distintas, o en microsatélites distintos, se admiten.
/// **Debe fallar contra** admitirlos (el código anterior los fundía en un
/// alelo `e1,e2`).
#[test]
fn two_written_snps_in_one_copy_and_microsatellite_are_rejected() {
    let reference = reference();
    let mut diagnostics = Vec::new();
    for seed in [SEED_A, SEED_B] {
        let root = Root::new("two-written");
        let error = run(
            &root,
            seed,
            &reference,
            &["chr1 2000 C T P1 0.5"],
            SLIPPAGE,
            &format!(
                "{}{}{}",
                population("P1", 2, 4),
                written_snp("e1", "P1-1", 0, 812, 'A', 'G'),
                written_snp("e2", "P1-1", 0, 814, 'A', 'T'),
            ),
        )
        .expect_err("dos cambios escritos en una copia y un microsatélite");
        let text = detail(&error);
        assert!(
            text.contains("la copia 0 de P1-1")
                && text.contains(CA_LOCUS)
                && text.contains("e1, e2"),
            "{text}"
        );
        diagnostics.push(text.split(" path=").next().unwrap_or_default().to_owned());
    }
    assert_eq!(diagnostics[0], diagnostics[1]);
    let root = Root::new("two-written-apart");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!(
            "{}{}{}",
            population("P1", 2, 4),
            written_snp("e1", "P1-1", 0, 812, 'A', 'G'),
            written_snp("e2", "P1-1", 1, 814, 'A', 'T'),
        ),
    )
    .unwrap_or_else(|error| panic!("en copias distintas: {}", detail(&error)));
}

/// La procedencia del alelo de repetición de un locus en una copia, según la
/// verdad: `(clase, fuente)` de la pieza vigente y `(clase, fuente, evento)`
/// del evento de historial que lo coloca.
fn repeat_provenance(
    root: &Root,
    individual: &str,
    copy: u64,
    locus: &str,
) -> ((String, String), (String, String, String)) {
    let truth = fs::read_to_string(root.published().join("outputs/truth.jsonl")).expect("truth");
    for line in truth.lines() {
        let record: Value = serde_json::from_str(line).expect("JSON line");
        if record["record_type"] != "haplotype_copy"
            || record["identity"]["individual_id"] != individual
            || record["identity"]["copy_index"] != copy
        {
            continue;
        }
        let piece = record["current_pieces"]
            .as_array()
            .expect("pieces")
            .iter()
            .find(|piece| piece["kind"] == "repeat_allele" && piece["locus_id"] == locus)
            .expect("pieza del locus");
        let event = record["history"]
            .as_array()
            .expect("history")
            .iter()
            .find(|event| event["kind"] == "repeat_allele" && event["locus_id"] == locus)
            .expect("evento del locus");
        let text = |value: &Value| value.as_str().expect("texto").to_owned();
        return (
            (
                text(&piece["provenance"]["kind"]),
                text(&piece["provenance"]["source"]["source_id"]),
            ),
            (
                text(&event["provenance"]["kind"]),
                text(&event["provenance"]["source"]["source_id"]),
                text(&event["event_id"]),
            ),
        );
    }
    panic!("no hay copia {copy} de {individual}");
}

/// Una población diploide con `F`.
fn f_population(id: &str, count: usize, f: &str) -> String {
    let ids = (1..=count)
        .map(|index| format!("\"{id}-{index}\""))
        .collect::<Vec<_>>()
        .join(", ");
    format!(
        "[[initial_populations]]\npopulation_id = \"{id}\"\nindividual_count = {count}\n\
         ploidy = 2\ngenotype_model = \"f_diploid\"\ninbreeding_coefficient = {f}\n\
         individual_ids = [{ids}]\n\n"
    )
}

/// **Con `F` diploide, la copia 1 se sortea con el vector de su población**
/// (DP-IND-17 con DTC-100): la marginal de cada copia es la frecuencia de la
/// población, 0,9 en `P1` y 0 en `P2`, comparada con cuatro errores típicos
/// (0 exacto donde lo esperado es 0). **Debe fallar contra** que la copia 1
/// use la frecuencia común del alelo.
#[test]
fn the_second_copy_with_f_uses_the_vector_of_its_population() {
    let reference = reference();
    let root = Root::new("f-diploid");
    let count = 500;
    run(
        &root,
        SEED_A,
        &reference,
        &[
            "chr1 810 A C P1 0.9",
            "chr1 810 A C P2 0",
            "chr1 2000 C T P1 0.5",
            "chr1 2000 C T P2 0.5",
        ],
        SLIPPAGE,
        &format!(
            "{}{}",
            f_population("P1", count, "0.3"),
            f_population("P2", count, "0.3")
        ),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    let snv = tract_with(&reference, 801, 820, 810, "A", "C");
    let tracts = tracts_from_truth(&root, &reference, CA_LOCUS, 801, 820);
    for (population, probability) in [("P1", 0.9_f64), ("P2", 0.0)] {
        for copy in [0_u64, 1] {
            let copies: Vec<&Vec<u8>> = tracts
                .iter()
                .filter(|((individual, index), _)| {
                    individual.starts_with(&format!("{population}-")) && *index == copy
                })
                .map(|(_, tract)| tract)
                .collect();
            assert_eq!(copies.len(), count);
            let observed =
                copies.iter().filter(|tract| ***tract == snv).count() as f64 / count as f64;
            let tolerance = 4.0 * (probability * (1.0 - probability) / count as f64).sqrt();
            assert!(
                (observed - probability).abs() <= tolerance,
                "{population} copia {copy}: {observed} frente a {probability}"
            );
        }
    }
}

/// **El borde de la tolerancia es inclusivo** (DTC-049): con la tolerancia
/// `2^-20`, exacta en binario, dos SNV que suman `1 + 2^-20` caben y se
/// absorben (en un detectado; en un declarado la ejecución publica), y con
/// `1 + 2^-19` no caben: el detectado se retira y el declarado se rechaza.
/// **Debe fallar contra** un borde exclusivo.
#[test]
fn the_tolerance_edge_is_inclusive_and_one_step_beyond_does_not_fit() {
    let reference = reference();
    let head = "normalization_tolerance = 0.00000095367431640625\n";
    for (value, fits) in [
        ("0.50000095367431640625", true),
        ("0.5000019073486328125", false),
    ] {
        let row = format!("chr1 812 A G P1 {value}");
        let rows = ["chr1 810 A C P1 0.5", row.as_str(), "chr1 2000 C T P1 0.5"];
        let root = Root::new("tolerance");
        run_with_head(
            &root,
            SEED_A,
            head,
            &reference,
            &rows,
            SLIPPAGE,
            &population("P1", 2, 4),
        )
        .unwrap_or_else(|error| panic!("{value}: {}", detail(&error)));
        let expected = if fits {
            (
                vec![(CA_LOCUS.to_owned(), 810), (CA_LOCUS.to_owned(), 812)],
                vec![],
            )
        } else {
            (vec![], vec![(CA_LOCUS.to_owned(), 810)])
        };
        assert_eq!(classification(&root), expected, "{value}");
        let root = Root::new("tolerance-declared");
        let result = run_with_head(
            &root,
            SEED_A,
            head,
            &reference,
            &rows,
            &format!("{SLIPPAGE}{DECLARED_CA}"),
            &population("P1", 2, 4),
        );
        assert_eq!(result.is_ok(), fits, "{value}: {result:?}");
    }
}

/// **La cota de genotipos no cuenta los loci absorbidos** (REQ-IND-71): siete
/// alternativos de un locus compuesto con ploidía 10 enumerarían
/// `C(17, 10) = 19 448` genotipos, por encima de 10 000, pero el locus se
/// absorbe y la ejecución publica. **Debe fallar contra** mirar la cota
/// también en los loci absorbidos.
#[test]
fn the_genotype_bound_skips_absorbed_loci() {
    let reference = reference();
    let root = Root::new("bound");
    run(
        &root,
        SEED_A,
        &reference,
        &[
            "chr1 800 GCA G P1 0.05",
            "chr1 800 GCACA G P1 0.05",
            "chr1 800 GCACACA G P1 0.05",
            "chr1 800 G GCA P1 0.05",
            "chr1 800 G GCACA P1 0.05",
            "chr1 800 G GCACACA P1 0.05",
            "chr1 800 G GCACACACA P1 0.05",
            "chr1 2000 C T P1 0.5",
        ],
        SLIPPAGE,
        &population("P1", 10, 3),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    assert_eq!(classification(&root).0.len(), 7);
}

/// **El juez de la verdad exige que quien coloca un alelo de repetición sea
/// coherente con su procedencia** (decidido por el responsable el
/// 04/11/2026): `random` con el locus como evento y como fuente, o `explicit`
/// con el evento escrito a mano como evento y como fuente. Control: la verdad
/// publicada del caso de `e-same` se reconstruye. Después se reescribe el
/// evento de historial de esa copia en dos combinaciones que atribuyen el
/// alelo a quien no lo puso —`explicit` con fuente `e-same` y evento el locus,
/// y `random` con fuente el locus y evento `e-same`—, que el juez rechaza.
///
/// **Lo que este juez no puede ver, dicho sin adornos:** una copia que debía
/// llevar procedencia `explicit` y lleva la `random` del locus, coherente en
/// sí misma. Eso solo se sabe leyendo la tabla de alelos, y lo exige el juez
/// de los recursos publicados
/// (`a_copy_counted_in_a_direct_event_row_must_carry_explicit_provenance`).
#[test]
fn the_truth_judge_ties_a_repeat_allele_to_whoever_placed_it() {
    use genome_population_simulator::reference::SequenceClass;
    use genome_population_simulator::reference_fasta::{
        SequenceExpectation, validate_supplied_fasta,
    };
    use genome_population_simulator::truth_validation::validate_and_reconstruct_truth_jsonl;
    let reference = reference();
    let root = Root::new("truth-provenance");
    run(
        &root,
        SEED_A,
        &reference,
        &["chr1 2000 C T P1 0.5"],
        SLIPPAGE,
        &format!(
            "{}{}",
            population("P1", 2, 4),
            written_snp("e-same", "P1-1", 0, 810, 'A', 'C'),
        ),
    )
    .unwrap_or_else(|error| panic!("{}", detail(&error)));
    let published = validate_supplied_fasta(
        &root.published().join("resources/references/ref-main.fa"),
        "ref-main",
        &[SequenceExpectation {
            id: "chr1",
            class: SequenceClass::Chromosome,
            length: 3000,
        }],
    )
    .expect("referencia publicada");
    let truth = fs::read_to_string(root.published().join("outputs/truth.jsonl")).expect("truth");
    let judge = |text: &str| {
        validate_and_reconstruct_truth_jsonl(&mut text.as_bytes(), published.reference())
            .map(|_| ())
            .map_err(|error| format!("{error:?}"))
    };
    judge(&truth).expect("la verdad publicada se reconstruye");
    let rewrite = |kind: &str, source: &str, event: &str| -> String {
        truth
            .lines()
            .map(|line| {
                let mut record: Value = serde_json::from_str(line).expect("JSON line");
                if record["record_type"] == "haplotype_copy"
                    && record["identity"]["individual_id"] == "P1-1"
                    && record["identity"]["copy_index"] == 0
                {
                    // La pieza vigente con la misma procedencia que el evento,
                    // para que lo único incoherente sea el evento frente a su
                    // fuente.
                    for piece in record["current_pieces"].as_array_mut().expect("pieces") {
                        if piece["kind"] == "repeat_allele" && piece["locus_id"] == CA_LOCUS {
                            piece["provenance"]["kind"] = Value::from(kind);
                            piece["provenance"]["source"]["kind"] = Value::from(kind);
                            piece["provenance"]["source"]["source_id"] = Value::from(source);
                        }
                    }
                    for event_value in record["history"].as_array_mut().expect("history") {
                        if event_value["kind"] == "repeat_allele"
                            && event_value["locus_id"] == CA_LOCUS
                        {
                            event_value["event_id"] = Value::from(event);
                            event_value["provenance"]["kind"] = Value::from(kind);
                            event_value["provenance"]["source"]["kind"] = Value::from(kind);
                            event_value["provenance"]["source"]["source_id"] = Value::from(source);
                        }
                    }
                }
                format!("{record}\n")
            })
            .collect()
    };
    for (kind, source, event) in [
        ("explicit", "e-same", CA_LOCUS),
        ("random", CA_LOCUS, "e-same"),
    ] {
        let rewritten = rewrite(kind, source, event);
        assert_ne!(rewritten, truth);
        let verdict = judge(&rewritten).expect_err("procedencia incoherente");
        assert!(
            verdict.contains("HistoryDoesNotReplay"),
            "{kind}: {verdict}"
        );
    }
}
