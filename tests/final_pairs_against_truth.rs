//! REQ-VAL-03: cada pareja final del FASTQ es la que se espera de su clave
//! técnica, de la verdad biológica publicada y de las transformaciones
//! autorizadas.
//!
//! Decisión del responsable del 27 de octubre de 2026 (DTC-101): la comparación
//! pareja a pareja **no se repite en cada ejecución**; se garantiza con esta
//! batería obligatoria, que recorre escenarios que combinan las
//! transformaciones autorizadas y juzga cada uno con un oráculo escrito aparte
//! del productor (`final_pairs_oracle`). Lo que se acepta perder: una
//! combinación de configuración que la batería no contemple y falle no se
//! detectaría en la ejecución del usuario.
//!
//! Cada escenario ejecuta el **binario** —el mismo recorrido que usa el
//! usuario— sobre una configuración escrita aquí, y exige además que el
//! oráculo haya visto de verdad la transformación que el escenario dice
//! cubrir: un escenario que no la ejercitara no podría fallar por ella.

mod final_pairs_oracle;

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use final_pairs_oracle::{OracleTally, check_final_pairs_against_truth};

#[path = "support/detection_section.rs"]
mod detection_section;

static NONCE: AtomicU64 = AtomicU64::new(0);

const SEED: &str = "6a1f0c3e9b2d47586e7f8091a2b3c4d5e6f708192a3b4c5d6e7f8091a2b3c4d5";

/// Una secuencia de referencia del escenario.
struct Sequence {
    id: &'static str,
    bases: Vec<u8>,
}

/// Escribe la referencia, la matriz de SNV y la configuración, ejecuta el
/// binario y juzga lo publicado con el oráculo.
struct Scenario {
    name: &'static str,
    sequences: Vec<Sequence>,
    /// `(secuencia, posición en base 1, población)`; la alternativa es la
    /// primera base de `ACGT` distinta de la de referencia.
    snvs: Vec<(&'static str, usize, &'static str)>,
    /// Tablas TOML adicionales del documento general: poblaciones, loci y
    /// cambios directos.
    body: String,
    /// Tabla `[technical_event]` completa.
    event: String,
}

impl Scenario {
    fn run(self) -> OracleTally {
        let root = std::env::temp_dir().join(format!(
            "gps-final-pairs-{}-{}-{}",
            std::process::id(),
            NONCE.fetch_add(1, Ordering::Relaxed),
            self.name
        ));
        fs::create_dir_all(&root).expect("raíz del escenario");
        // Se borra al soltarse, también si una aserción falla a mitad.
        let _cleanup = TemporaryRoot(root.clone());
        let mut fasta = String::new();
        let mut declared = String::new();
        for sequence in &self.sequences {
            fasta.push('>');
            fasta.push_str(sequence.id);
            fasta.push('\n');
            for chunk in sequence.bases.chunks(70) {
                fasta.push_str(std::str::from_utf8(chunk).expect("ASCII"));
                fasta.push('\n');
            }
            declared.push_str(&format!(
                "[[reference.sequences]]\nid = \"{}\"\nclass = \"chromosome\"\nlength = {}\n\n",
                sequence.id,
                sequence.bases.len()
            ));
        }
        fs::write(root.join("reference.fa"), fasta).expect("FASTA");
        let mut matrix = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
        for (contig, position, population) in &self.snvs {
            let bases = &self
                .sequences
                .iter()
                .find(|sequence| sequence.id == *contig)
                .expect("secuencia del SNV")
                .bases;
            let reference = bases[position - 1];
            let alternate = *b"ACGT"
                .iter()
                .find(|base| **base != reference)
                .expect("alternativa");
            matrix.push_str(&format!(
                "{contig}\t{position}\t{}\t{}\t{population}\t0.5\n",
                char::from(reference),
                char::from(alternate)
            ));
        }
        fs::write(root.join("population-snvs.tsv"), matrix).expect("matriz de SNV");
        let document = detection_section::with_detection_section(&format!(
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
             [population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n\
             [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
             {declared}{}\n{}",
            self.body, self.event
        ));
        run_and_judge(self.name, &root, &document, |_| {})
    }
}

/// Escribe `document` como `general.toml` en `root` (donde la prueba ya dejó
/// sus otros ficheros), ejecuta el **binario** y juzga lo publicado con el
/// oráculo. `inspect` ve el directorio publicado antes del juicio.
fn run_and_judge(
    name: &str,
    root: &Path,
    document: &str,
    inspect: impl FnOnce(&Path),
) -> OracleTally {
    let config = root.join("general.toml");
    fs::write(&config, document).expect("configuración");
    let destination = root.join("published");
    let output = Command::new(env!("CARGO_BIN_EXE_genome-population-simulator"))
        .arg("run")
        .arg(&config)
        .arg("--output")
        .arg(&destination)
        .output()
        .expect("binario del simulador");
    assert!(
        output.status.success(),
        "{name}: la ejecución falló\n{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    inspect(&destination);
    check_final_pairs_against_truth(&destination, Path::new(env!("CARGO_MANIFEST_DIR")))
}

/// Raíz temporal de un escenario, que se borra al soltarse.
fn scenario_root(name: &str) -> (PathBuf, TemporaryRoot) {
    let root = std::env::temp_dir().join(format!(
        "gps-final-pairs-{}-{}-{name}",
        std::process::id(),
        NONCE.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&root).expect("raíz del escenario");
    (root.clone(), TemporaryRoot(root))
}

/// Directorio temporal de un escenario: se borra al soltarse, de modo que un
/// escenario que falla no deja restos.
struct TemporaryRoot(PathBuf);

impl Drop for TemporaryRoot {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Bases pseudoaleatorias reproducibles (xorshift64), sin depender del
/// programa.
fn bases(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[usize::try_from(state >> 62).expect("dos bits")]
        })
        .collect()
}

/// Sustituye `bases[start..]` (base 0) por `content`.
fn plant(bases: &mut [u8], start: usize, content: &[u8]) {
    bases[start..start + content.len()].copy_from_slice(content);
}

fn library(individual: &str, i7: &str, i5: &str) -> String {
    format!(
        "[[technical_event.libraries]]\nindividual_id = \"{individual}\"\ni7 = \"{i7}\"\ni5 = \"{i5}\"\n"
    )
}

const UDIS: [(&str, &str); 6] = [
    ("ACGTACGT", "TGCATGCA"),
    ("CGTACGTA", "GCATGCAT"),
    ("GTACGTAC", "CATGCATG"),
    ("TACGTACG", "ATGCATGC"),
    ("AACCGGTT", "TTGGCCAA"),
    ("CCAAGGTT", "GGTTCCAA"),
];

fn libraries(individuals: &[&str]) -> String {
    individuals
        .iter()
        .zip(UDIS)
        .map(|(individual, (i7, i5))| library(individual, i7, i5))
        .collect()
}

fn quoted(individuals: &[&str]) -> String {
    individuals
        .iter()
        .map(|individual| format!("\"{individual}\""))
        .collect::<Vec<_>>()
        .join(", ")
}

/// **Haploide, sin errores ni artefactos, sin PCR, con una tanda de `N`.**
///
/// Aísla el muestreo del fragmento (inserto, copia, comienzo), la orientación
/// FR y la curva de calidad, que con los errores apagados es la del perfil
/// literal. La tanda de `N` en la referencia ejercita su calidad cero.
#[test]
fn haploid_reads_without_errors_match_the_truth() {
    let mut chr1 = bases(0x9E37_79B9_7F4A_7C15, 4000);
    plant(&mut chr1, 2000, &[b'N'; 30]);
    let individuals = ["H1", "H2", "H3"];
    let tally = Scenario {
        name: "haploid",
        sequences: vec![Sequence {
            id: "chr1",
            bases: chr1,
        }],
        snvs: vec![
            ("chr1", 300, "P1"),
            ("chr1", 1500, "P1"),
            ("chr1", 3100, "P1"),
        ],
        body: format!(
            "[[initial_populations]]\npopulation_id = \"P1\"\ngenotype_model = \"hwe\"\n\
             individual_count = 3\nploidy = 1\nindividual_ids = [{}]\n",
            quoted(&individuals)
        ),
        event: format!(
            "[technical_event]\nevent_id = \"reads-main\"\nindividual_ids = [{}]\n\
             target_coverage_wgs = 8\nsequencing_errors = \"disabled\"\n{}",
            quoted(&individuals),
            libraries(&individuals)
        ),
    }
    .run();
    assert!(tally.final_pairs > 200, "{tally:?}");
    assert!(tally.n_bases > 0, "la tanda de N no se muestreó: {tally:?}");
    assert!(tally.snv_bases_sampled > 0, "{tally:?}");
}

/// Microsatélite `(CA)n` plantado en la referencia en `start` (base 0) y su
/// declaración con alelos generados por deslizamiento.
fn generated_locus(id: &str, sequence: &str, start: usize, units: usize) -> String {
    format!(
        "[[reference.repeat_loci]]\nid = \"{id}\"\nsequence = \"{sequence}\"\nstart = {}\nend = {}\n\
         motif = \"CA\"\nmax_units = {}\n\n[reference.repeat_loci.slippage]\nmodel = \"stepwise\"\n\
         mean_events = 3.0\nexpansion_bias = 0.5\n\n",
        start + 1,
        start + 2 * units,
        units + 15
    )
}

const STUTTER_STEPS: &str = "[[technical_event.stutter.steps]]\nunits = -3\nweight = 0.05\n\
     [[technical_event.stutter.steps]]\nunits = -2\nweight = 0.15\n\
     [[technical_event.stutter.steps]]\nunits = -1\nweight = 0.6\n\
     [[technical_event.stutter.steps]]\nunits = 1\nweight = 0.2\n";

/// **Escenario saturado: todo encendido a la vez.**
///
/// Diploide con SNV, una inserción y una deleción explícitas, dos
/// microsatélites con alelos generados, errores de secuenciación, quimeras,
/// contaminación biológica entre tres individuas, salto de índice entre tres
/// bibliotecas, preparación con PCR con curva de composición no neutra y dos
/// clases de eficiencia, tartamudeo de base y tartamudeo clonal por linaje.
#[test]
fn saturated_scenario_matches_the_truth() {
    let mut chr1 = bases(0xD1B5_4A32_D192_ED03, 5000);
    plant(&mut chr1, 1000, &b"CA".repeat(25));
    plant(&mut chr1, 3500, &b"CA".repeat(18));
    let individuals = ["S1", "S2", "S3"];
    let tally = Scenario {
        name: "saturated",
        sequences: vec![Sequence { id: "chr1", bases: chr1 }],
        snvs: vec![
            ("chr1", 200, "P1"),
            ("chr1", 900, "P1"),
            ("chr1", 1700, "P1"),
            ("chr1", 2500, "P1"),
            ("chr1", 4300, "P1"),
        ],
        body: format!(
            "{}{}[[initial_populations]]\npopulation_id = \"P1\"\ngenotype_model = \"hwe\"\n\
             individual_count = 3\nploidy = 2\nindividual_ids = [{}]\n\n\
             [[direct_events]]\nevent_id = \"ins-1\"\nindividual_id = \"S1\"\nphase = 0\n\
             kind = \"insertion\"\ncontig = \"chr1\"\npoint = 2200\nbases = \"TTGTACG\"\n\n\
             [[direct_events]]\nevent_id = \"del-1\"\nindividual_id = \"S2\"\nphase = 1\n\
             kind = \"deletion\"\ncontig = \"chr1\"\nstart = 2800\nend = 2812\n",
            generated_locus("STR-A", "chr1", 1000, 25),
            generated_locus("STR-B", "chr1", 3500, 18),
            quoted(&individuals)
        ),
        event: format!(
            "[technical_event]\nevent_id = \"reads-main\"\nindividual_ids = [{}]\n\
             target_coverage_wgs = 10\nchimera_rate = 0.3\nindex_hopping_rate = 0.2\n\
             contamination_min_percent = 10\ncontamination_max_percent = 30\n\
             library_preparation = \"pcr\"\n\n\
             [technical_event.pcr]\nduplicate_fraction = 0.4\ncycles = 10\nefficiency = 0.9\n\
             [[technical_event.pcr.efficiency_classes]]\nefficiency = 0.95\nweight = 0.6\n\
             [[technical_event.pcr.efficiency_classes]]\nefficiency = 0.7\nweight = 0.4\n\
             [[technical_event.pcr.gc_relative_efficiency]]\ngc_fraction = 0.0\nrelative_efficiency = 0.6\n\
             [[technical_event.pcr.gc_relative_efficiency]]\ngc_fraction = 0.5\nrelative_efficiency = 1.0\n\
             [[technical_event.pcr.gc_relative_efficiency]]\ngc_fraction = 1.0\nrelative_efficiency = 0.6\n\
             [technical_event.pcr.stutter]\n[[technical_event.pcr.stutter.per_cycle_slip]]\n\
             motif_length_bases = 2\nprobability = 0.05\n\n\
             [technical_event.stutter]\nenabled = true\n\
             [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 2\nrate = 0.5\n\
             [[technical_event.stutter.locus_rates]]\nlocus_id = \"STR-B\"\nrate = 0.6\n{STUTTER_STEPS}\n{}",
            quoted(&individuals),
            libraries(&individuals)
        ),
    }
    .run();
    assert!(tally.chimeric_pairs > 0, "{tally:?}");
    assert!(tally.base_stutter_steps > 0, "{tally:?}");
    assert!(tally.lineage_steps > 0, "{tally:?}");
    assert!(tally.sequencing_errors > 0, "{tally:?}");
    assert!(tally.contaminant_pairs > 0, "{tally:?}");
    assert!(tally.hopped_pairs > 0, "{tally:?}");
    assert!(tally.duplicate_pairs > 0, "{tally:?}");
    assert!(tally.gc_retries > 0, "{tally:?}");
    assert!(tally.inserted_bases_sampled > 0, "{tally:?}");
    assert!(tally.repeat_bases_sampled > 0, "{tally:?}");
}

/// **Reproducción mínima de DT-060: el tartamudeo de una molécula quimérica
/// solo cae en sus tractos declarados.**
///
/// Haploide, una individua, un solo microsatélite `(CA)20` con su alelo de
/// referencia, todas las parejas quiméricas (`chimera_rate = 1`) y el locus
/// resbalando siempre (`locus_rates = 1`), sin errores ni PCR. El contrato
/// (REQ-DAT-74 a 76) dice que el tartamudeo se aplica a la molécula quimérica
/// ya formada, a **cada tracto declarado contenido en ella**, y que una región
/// que no sea un tracto declarado **no tartamudea**.
///
/// Hasta el 27 de octubre de 2026 el programa buscaba el tracto en la copia
/// del prefijo y aplicaba su ventana a toda la molécula: más allá del punto de
/// corte expandía `CA` sueltos del segundo origen y no evaluaba nunca un tracto
/// que entrara con él. Esta prueba fallaba entonces con 10 parejas distintas;
/// vuelve a fallar si el defecto se reintroduce.
#[test]
fn chimeric_molecules_stutter_only_their_declared_tracts() {
    let mut chr1 = bases(0x2545_F491_4F6C_DD1D, 3000);
    plant(&mut chr1, 1500, &b"CA".repeat(20));
    let tally = Scenario {
        name: "chimera-stutter",
        sequences: vec![Sequence { id: "chr1", bases: chr1 }],
        snvs: vec![("chr1", 400, "P1")],
        body: "[[reference.repeat_loci]]\nid = \"STR-1\"\nsequence = \"chr1\"\nstart = 1501\nend = 1540\n\
               motif = \"CA\"\n\n[[reference.repeat_loci.alleles]]\nunits = 20\nfrequency = 1.0\n\n\
               [[initial_populations]]\npopulation_id = \"P1\"\ngenotype_model = \"hwe\"\n\
               individual_count = 1\nploidy = 1\nindividual_ids = [\"C1\"]\n"
            .to_owned(),
        event: format!(
            "[technical_event]\nevent_id = \"reads-main\"\nindividual_ids = [\"C1\"]\n\
             target_coverage_wgs = 10\nsequencing_errors = \"disabled\"\nchimera_rate = 1.0\n\n\
             [technical_event.stutter]\nenabled = true\n\
             [[technical_event.stutter.locus_rates]]\nlocus_id = \"STR-1\"\nrate = 1.0\n{STUTTER_STEPS}\n{}",
            libraries(&["C1"])
        ),
    }
    .run();
    assert!(
        tally.chimeric_pairs > 0 && tally.base_stutter_steps > 0,
        "{tally:?}"
    );
}

fn population(id: &str, ploidy: u8, individuals: &[&str]) -> String {
    format!(
        "[[initial_populations]]\npopulation_id = \"{id}\"\ngenotype_model = \"hwe\"\n\
         individual_count = {}\nploidy = {ploidy}\nindividual_ids = [{}]\n\n",
        individuals.len(),
        quoted(individuals)
    )
}

fn event_header(individuals: &[&str], coverage: u32, extra: &str) -> String {
    format!(
        "[technical_event]\nevent_id = \"reads-main\"\nindividual_ids = [{}]\n\
         target_coverage_wgs = {coverage}\n{extra}",
        quoted(individuals)
    )
}

/// **Diploide con SNV, una inserción y una deleción explícitas y errores de
/// secuenciación activos; sin artefactos ni PCR.**
///
/// Aísla la sustitución de errores (Bernoulli por ciclo y base alternativa) y
/// su calidad, sobre copias cuya longitud cambia con los *indels*. Una tanda
/// de `N` comprueba que, con los errores activos, una `N` sigue sin error y
/// con calidad cero.
#[test]
fn diploid_reads_with_indels_and_sequencing_errors_match_the_truth() {
    fn diploid_reference() -> Vec<u8> {
        let mut chr1 = bases(0xA076_1D64_78BD_642F, 4000);
        plant(&mut chr1, 3600, &[b'N'; 25]);
        chr1
    }
    let individuals = ["D1", "D2"];
    let tally = Scenario {
        name: "diploid-errors",
        sequences: vec![Sequence {
            id: "chr1",
            bases: diploid_reference(),
        }],
        snvs: vec![
            ("chr1", 250, "P1"),
            ("chr1", 1900, "P1"),
            ("chr1", 3300, "P1"),
        ],
        body: format!(
            "{}[[direct_events]]\nevent_id = \"ins-1\"\nindividual_id = \"D1\"\nphase = 1\n\
             kind = \"insertion\"\ncontig = \"chr1\"\npoint = 1200\nbases = \"GATTACAGATTACA\"\n\n\
             [[direct_events]]\nevent_id = \"del-1\"\nindividual_id = \"D2\"\nphase = 0\n\
             kind = \"deletion\"\ncontig = \"chr1\"\nstart = 2600\nend = 2640\n",
            population("P1", 2, &individuals)
        ),
        event: event_header(&individuals, 10, &libraries(&individuals)),
    }
    .run();
    assert!(tally.sequencing_errors > 20, "{tally:?}");
    assert!(tally.n_bases > 0, "la tanda de N no se muestreó: {tally:?}");
    assert!(tally.inserted_bases_sampled > 0, "{tally:?}");
    assert_eq!(tally.copy_indices_sampled.len(), 2, "{tally:?}");
}

/// **Tetraploide con un microsatélite de alelos generados, sin tartamudeo.**
///
/// Las cuatro copias llevan alelos de longitud distinta (la verdad cambia de
/// longitud), de modo que un error en la elección de copia o en el reparto de
/// comienzos entre copias de longitud desigual se ve en las bases.
#[test]
fn tetraploid_reads_over_generated_microsatellite_alleles_match_the_truth() {
    let mut chr1 = bases(0xE703_7ED1_A0B4_28DB, 3500);
    plant(&mut chr1, 1600, &b"CA".repeat(20));
    let individuals = ["T1", "T2"];
    let tally = Scenario {
        name: "tetraploid",
        sequences: vec![Sequence {
            id: "chr1",
            bases: chr1,
        }],
        snvs: vec![("chr1", 500, "P1"), ("chr1", 2900, "P1")],
        body: format!(
            "{}{}",
            generated_locus("STR-T", "chr1", 1600, 20),
            population("P1", 4, &individuals)
        ),
        event: event_header(
            &individuals,
            8,
            &format!(
                "sequencing_errors = \"disabled\"\n{}",
                libraries(&individuals)
            ),
        ),
    }
    .run();
    assert_eq!(tally.copy_indices_sampled.len(), 4, "{tally:?}");
    assert!(tally.repeat_bases_sampled > 0, "{tally:?}");
}

/// **Dos secuencias declaradas en orden distinto del alfabético, con quimeras.**
///
/// `chrB` se declara antes que `chrA`. El fragmento recorre las copias en el
/// orden de la referencia, y el segundo origen de la quimera ordena sus
/// candidatas como fija DTC-084 —corregida el 27 de octubre de 2026—: por
/// identificador de secuencia en orden de bytes de su nombre, después por
/// índice de copia y después por inicio. Aquí ese orden no coincide con el de
/// la referencia, y con dos copias por secuencia tampoco con uno que pusiera
/// el índice de copia primero: el escenario distingue los tres (comprobado
/// cambiando el orden en el oráculo: 120 parejas distintas con el índice de
/// copia primero, 239 con el orden de la referencia). Es la regresión de ese
/// orden.
#[test]
fn chimeras_across_two_sequences_match_the_truth() {
    let individuals = ["Q1", "Q2"];
    let tally = Scenario {
        name: "two-sequences",
        sequences: vec![
            Sequence {
                id: "chrB",
                bases: bases(0x8EBC_6AF0_9C88_C6E3, 2600),
            },
            Sequence {
                id: "chrA",
                bases: bases(0x5899_65CC_7537_4CC3, 1800),
            },
        ],
        snvs: vec![("chrB", 700, "P1"), ("chrA", 900, "P1")],
        body: population("P1", 2, &individuals),
        event: event_header(
            &individuals,
            10,
            &format!(
                "sequencing_errors = \"disabled\"\nchimera_rate = 0.6\n{}",
                libraries(&individuals)
            ),
        ),
    }
    .run();
    assert_eq!(tally.sequences_sampled.len(), 2, "{tally:?}");
    assert!(tally.chimeras_across_sequences > 20, "{tally:?}");
}

/// **Contaminación biológica con salto de índice, en dos poblaciones.**
///
/// Cuatro individuas en dos poblaciones: una receptora solo puede recibir de
/// su propia población. Receptoras declaradas explícitamente (no todas), salto
/// de índice entre las cuatro bibliotecas y errores activos, de modo que una
/// contaminante lleva los errores de su biblioteca de origen.
#[test]
fn contamination_with_index_hopping_matches_the_truth() {
    let individuals = ["K1", "K2", "K3", "K4"];
    let tally = Scenario {
        name: "contamination",
        sequences: vec![Sequence {
            id: "chr1",
            bases: bases(0x1D8E_4E27_C47D_124F, 3000),
        }],
        snvs: vec![
            ("chr1", 600, "PA"),
            ("chr1", 600, "PB"),
            ("chr1", 2100, "PA"),
            ("chr1", 2100, "PB"),
        ],
        body: format!(
            "{}{}",
            population("PA", 2, &["K1", "K2"]),
            population("PB", 2, &["K3", "K4"])
        ),
        event: event_header(
            &individuals,
            10,
            &format!(
                "contamination_min_percent = 20\ncontamination_max_percent = 40\n\
                 contamination_recipient_ids = [\"K1\", \"K3\", \"K4\"]\nindex_hopping_rate = 0.3\n{}",
                libraries(&individuals)
            ),
        ),
    }
    .run();
    assert!(tally.contaminant_pairs > 30, "{tally:?}");
    assert!(tally.hopped_pairs > 30, "{tally:?}");
    assert!(tally.sequencing_errors > 0, "{tally:?}");
}

/// **Preparación con PCR sola: familias, duplicados y aceptación por
/// composición, sin microsatélites ni artefactos.**
///
/// Dos clases de eficiencia y una curva de composición que penaliza los
/// extremos, de modo que hay reintentos del fragmento con sus claves propias.
#[test]
fn pcr_families_without_microsatellites_match_the_truth() {
    let mut chr1 = bases(0x2F2E_1A36_B5C9_AA4B, 4000);
    // Una región rica en AT y otra rica en GC, para que la curva rechace.
    plant(&mut chr1, 500, &b"AATTATATTAAT".repeat(40));
    plant(&mut chr1, 2600, &b"GCGGCCGCGCGG".repeat(40));
    let individuals = ["R1", "R2"];
    let tally = Scenario {
        name: "pcr",
        sequences: vec![Sequence { id: "chr1", bases: chr1 }],
        snvs: vec![("chr1", 1500, "P1")],
        body: population("P1", 2, &individuals),
        event: event_header(
            &individuals,
            10,
            &format!(
                "sequencing_errors = \"disabled\"\nlibrary_preparation = \"pcr\"\n\n\
                 [technical_event.pcr]\nduplicate_fraction = 0.5\ncycles = 12\nefficiency = 0.9\n\
                 early_cycles = 2\nmax_family_size = 6\ngc_max_attempts = 4\n\
                 [[technical_event.pcr.efficiency_classes]]\nefficiency = 0.95\nweight = 0.5\n\
                 [[technical_event.pcr.efficiency_classes]]\nefficiency = 0.6\nweight = 0.5\n\
                 [[technical_event.pcr.gc_relative_efficiency]]\ngc_fraction = 0.0\nrelative_efficiency = 0.4\n\
                 [[technical_event.pcr.gc_relative_efficiency]]\ngc_fraction = 0.5\nrelative_efficiency = 1.0\n\
                 [[technical_event.pcr.gc_relative_efficiency]]\ngc_fraction = 1.0\nrelative_efficiency = 0.4\n\n{}",
                libraries(&individuals)
            ),
        ),
    }
    .run();
    assert!(tally.duplicate_pairs > 50, "{tally:?}");
    assert!(tally.gc_retries > 0, "{tally:?}");
}

/// Tracto impuro con dos tiradas de seis `CA` separadas por `GG`: la tirada
/// más larga está empatada y el contrato elige la de la izquierda
/// (REQ-DAT-77).
const IMPURE_TRACT: &[u8] = b"CACACACACACAGGCACACACACACA";

/// **Tartamudeo de base solo, sin PCR ni quimeras.**
///
/// Un dinucleótido con alelos generados, un trinucleótido con dos alelos
/// declarados, un mononucleótido y un tracto impuro con dos tiradas
/// empatadas, con tasas por longitud de motivo, sustituciones por locus y
/// coeficiente de tirada positivo. El tracto impuro ejercita el desempate por
/// la izquierda: contraer la tirada de la derecha da otras bases.
#[test]
fn base_stutter_without_pcr_matches_the_truth() {
    let mut chr1 = bases(0x7A5D_3C1B_9E4F_2A61, 4000);
    plant(&mut chr1, 800, &b"CA".repeat(22));
    plant(&mut chr1, 2000, &b"GAT".repeat(14));
    plant(&mut chr1, 3000, &[b'A'; 16]);
    plant(&mut chr1, 3500, IMPURE_TRACT);
    let individuals = ["U1", "U2"];
    let tally = Scenario {
        name: "stutter",
        sequences: vec![Sequence { id: "chr1", bases: chr1 }],
        snvs: vec![("chr1", 400, "P1")],
        body: format!(
            "{}[[reference.repeat_loci]]\nid = \"STR-TRI\"\nsequence = \"chr1\"\nstart = 2001\nend = 2042\n\
             motif = \"GAT\"\n\n[[reference.repeat_loci.alleles]]\nunits = 14\nfrequency = 0.5\n\n\
             [[reference.repeat_loci.alleles]]\nunits = 12\nfrequency = 0.5\n\n\
             [[reference.repeat_loci]]\nid = \"STR-MONO\"\nsequence = \"chr1\"\nstart = 3001\nend = 3016\n\
             motif = \"A\"\n\n[[reference.repeat_loci.alleles]]\nunits = 16\nfrequency = 1.0\n\n\
             [[reference.repeat_loci]]\nid = \"STR-IMPURE\"\nsequence = \"chr1\"\nstart = 3501\nend = {}\n\
             motif = \"CA\"\n\n[[reference.repeat_loci.alleles]]\nsequence = \"{}\"\nfrequency = 1.0\n\n{}",
            generated_locus("STR-DI", "chr1", 800, 22),
            3500 + IMPURE_TRACT.len(),
            std::str::from_utf8(IMPURE_TRACT).expect("ASCII"),
            population("P1", 2, &individuals)
        ),
        event: event_header(
            &individuals,
            12,
            &format!(
                "sequencing_errors = \"disabled\"\n\n[technical_event.stutter]\nenabled = true\n\
                 run_length_coefficient = 0.01\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 1\nrate = 0.4\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 2\nrate = 0.3\n\
                 [[technical_event.stutter.locus_rates]]\nlocus_id = \"STR-TRI\"\nrate = 0.5\n\
                 [[technical_event.stutter.locus_rates]]\nlocus_id = \"STR-IMPURE\"\nrate = 1.0\n{STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        ),
    }
    .run();
    assert!(tally.base_stutter_steps > 30, "{tally:?}");
    assert!(tally.stutter_steps_on_tied_runs > 0, "{tally:?}");
}

/// **Tartamudeo clonal por linaje de PCR, sin tartamudeo de base efectivo y
/// sin quimeras.**
///
/// Las tasas de base son cero (la decisión de base se evalúa y nunca resbala),
/// y la probabilidad por ciclo del dinucleótido se declara alta, de modo que
/// lo que cambia las bases es solo la genealogía de cada familia: progenitor,
/// ciclo de divergencia, resbalón por ciclo y paso.
///
/// Anotado el 02/11/2026, sin perseguirlo: con la semilla `3…3` cae una de
/// sus aserciones de recuento (no el oráculo); con la de este fichero pasa.
#[test]
fn clonal_stutter_lineage_matches_the_truth() {
    let mut chr1 = bases(0x3C6E_F372_FE94_F82B, 3500);
    plant(&mut chr1, 1500, &b"CA".repeat(20));
    let individuals = ["L1", "L2"];
    let tally = Scenario {
        name: "clonal",
        sequences: vec![Sequence { id: "chr1", bases: chr1 }],
        snvs: vec![("chr1", 700, "P1")],
        body: format!(
            "{}{}",
            generated_locus("STR-L", "chr1", 1500, 20),
            population("P1", 2, &individuals)
        ),
        event: event_header(
            &individuals,
            20,
            &format!(
                "sequencing_errors = \"disabled\"\nlibrary_preparation = \"pcr\"\n\n\
                 [technical_event.pcr]\nduplicate_fraction = 0.6\ncycles = 10\nefficiency = 0.9\n\
                 [technical_event.pcr.stutter]\n[[technical_event.pcr.stutter.per_cycle_slip]]\n\
                 motif_length_bases = 2\nprobability = 0.2\n\n\
                 [technical_event.stutter]\nenabled = true\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 2\nrate = 0.0\n{STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        ),
    }
    .run();
    assert!(tally.lineage_steps > 30, "{tally:?}");
    assert!(tally.duplicate_pairs > 50, "{tally:?}");
}

/// **Tartamudeo clonal con quimeras: el paso del linaje solo cae en el
/// primer tramo.**
///
/// Diploide con el mismo locus en las dos copias y casi todas las parejas
/// quiméricas, de modo que hay moléculas cuyo sufijo trae el locus desde la
/// otra copia. El paso heredado pertenece a la molécula original de la familia
/// y no se aplica al tracto del sufijo (DT-060); el escenario exige que ese
/// caso haya ocurrido.
#[test]
fn clonal_stutter_with_chimeras_matches_the_truth() {
    let mut chr1 = bases(0x4B4D_5F3A_8C1E_6D27, 2400);
    plant(&mut chr1, 1100, &b"CA".repeat(20));
    let individuals = ["M1"];
    let tally = Scenario {
        name: "clonal-chimera",
        sequences: vec![Sequence { id: "chr1", bases: chr1 }],
        snvs: vec![("chr1", 300, "P1")],
        body: format!(
            "{}{}",
            generated_locus("STR-M", "chr1", 1100, 20),
            population("P1", 2, &individuals)
        ),
        event: event_header(
            &individuals,
            40,
            &format!(
                "sequencing_errors = \"disabled\"\nchimera_rate = 0.9\nlibrary_preparation = \"pcr\"\n\n\
                 [technical_event.pcr]\nduplicate_fraction = 0.6\ncycles = 10\nefficiency = 0.9\n\
                 [technical_event.pcr.stutter]\n[[technical_event.pcr.stutter.per_cycle_slip]]\n\
                 motif_length_bases = 2\nprobability = 0.1\n\n\
                 [technical_event.stutter]\nenabled = true\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 2\nrate = 0.2\n{STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        ),
    }
    .run();
    assert!(tally.lineage_steps_withheld_in_suffix > 0, "{tally:?}");
    assert!(
        tally.lineage_steps > 0 && tally.base_stutter_steps > 0,
        "{tally:?}"
    );
}

/// **Quimeras entre dos secuencias con un microsatélite en cada una.**
///
/// `chrB` lleva `(CA)20` y `chrA` lleva `(GAT)12`; todas las parejas son
/// quiméricas y los dos loci resbalan siempre. Una molécula cuyo prefijo sale
/// de una secuencia y su sufijo de la otra lleva en el sufijo un tracto que
/// solo existe en la segunda: el tartamudeo tiene que buscarlo con la copia
/// del sufijo, no con la del prefijo (DT-060). El escenario exige que hayan
/// tartamudeado tractos así. Lo pidió la revisión del 27/10/2026: filtrar los
/// loci por la secuencia del primer tramo pasaba toda la batería anterior.
#[test]
fn chimeric_stutter_across_two_sequences_matches_the_truth() {
    let mut chr_b = bases(0x8EBC_6AF0_9C88_C6E3, 1400);
    plant(&mut chr_b, 600, &b"CA".repeat(20));
    let mut chr_a = bases(0x5899_65CC_7537_4CC3, 1200);
    plant(&mut chr_a, 500, &b"GAT".repeat(12));
    let tally = Scenario {
        name: "chimera-stutter-two-sequences",
        sequences: vec![
            Sequence {
                id: "chrB",
                bases: chr_b,
            },
            Sequence {
                id: "chrA",
                bases: chr_a,
            },
        ],
        snvs: vec![("chrB", 100, "P1")],
        body: format!(
            "[[reference.repeat_loci]]\nid = \"STR-B\"\nsequence = \"chrB\"\nstart = 601\nend = 640\n\
             motif = \"CA\"\n\n[[reference.repeat_loci.alleles]]\nunits = 20\nfrequency = 0.5\n\n\
             [[reference.repeat_loci.alleles]]\nunits = 17\nfrequency = 0.5\n\n\
             [[reference.repeat_loci]]\nid = \"STR-A\"\nsequence = \"chrA\"\nstart = 501\nend = 536\n\
             motif = \"GAT\"\n\n[[reference.repeat_loci.alleles]]\nunits = 12\nfrequency = 1.0\n\n{}",
            population("P1", 2, &["X1"])
        ),
        event: event_header(
            &["X1"],
            60,
            &format!(
                "sequencing_errors = \"disabled\"\nchimera_rate = 1.0\n\n[technical_event.stutter]\nenabled = true\n\
                 [[technical_event.stutter.locus_rates]]\nlocus_id = \"STR-B\"\nrate = 1.0\n\
                 [[technical_event.stutter.locus_rates]]\nlocus_id = \"STR-A\"\nrate = 1.0\n{STUTTER_STEPS}\n{}",
                libraries(&["X1"])
            ),
        ),
    }
    .run();
    assert!(tally.chimeras_across_sequences > 0, "{tally:?}");
    assert!(
        tally.suffix_stutter_steps_from_other_sequence > 0,
        "ningún tracto del sufijo de otra secuencia tartamudeó: {tally:?}"
    );
}

// ---------------------------------------------------------------------------
// Escenarios con detección de microsatélites (plan de detección, F6.4.a.17).
//
// El oráculo lee los loci de la **verdad publicada** (`truth.jsonl`), no del
// catálogo ni del detector; los declarados que no varían los completa con la
// efectiva (ver `with_declared_loci` en el oráculo). Cada escenario exige que
// un locus **detectado** —con el identificador escrito aquí a mano desde las
// posiciones plantadas, o comprobado contra el FASTA publicado por fuerza
// bruta cuando la referencia es al azar— esté en la verdad y tenga bases
// muestreadas (riesgo R-8): un escenario que solo ejercitara el locus
// declarado no puede pasar.
// ---------------------------------------------------------------------------

/// Fondo en el que el detector no acepta nada con los suelos por omisión:
/// cada base es distinta de las dos anteriores (xorshift64 reproducible), de
/// modo que no hay tiras de una base ni repeticiones de periodo 2, y una de
/// periodo 3 a 6 con el suelo por omisión (seis, cinco o cuatro copias
/// exactas) es inalcanzable en la práctica. La misma construcción que
/// `tests/repeat_detection_run.rs`.
fn quiet_bases(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    let mut bases: Vec<u8> = Vec::with_capacity(length);
    while bases.len() < length {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let candidate = b"ACGT"[usize::try_from(state % 4).expect("dos bits")];
        let n = bases.len();
        if (n >= 1 && bases[n - 1] == candidate) || (n >= 2 && bases[n - 2] == candidate) {
            continue;
        }
        bases.push(candidate);
    }
    bases
}

/// Planta `motif × units` desde la base `start` (base uno) y pone en cada
/// flanco una base que no prolonga el tracto (distinta de la primera y de la
/// última del motivo). Devuelve el identificador que el detector tiene que
/// darle en la secuencia `sequence_index` (base uno): `SSR-<i>-<inicio>-<fin>-<motivo>`
/// (DTC-096), escrito aquí desde las posiciones y no leído del programa.
fn plant_tract(
    bases: &mut [u8],
    sequence_index: usize,
    start: usize,
    motif: &str,
    units: usize,
) -> String {
    let tract = motif.repeat(units);
    let begin = start - 1;
    let end = begin + tract.len();
    bases[begin..end].copy_from_slice(tract.as_bytes());
    let motif_bytes = motif.as_bytes();
    let flank = *b"ACGT"
        .iter()
        .find(|base| **base != motif_bytes[0] && **base != motif_bytes[motif_bytes.len() - 1])
        .expect("una base libre");
    bases[begin - 1] = flank;
    bases[end] = flank;
    format!("SSR-{sequence_index}-{start}-{end}-{motif}")
}

fn fasta_text(sequences: &[(&str, &[u8])]) -> String {
    let mut fasta = String::new();
    for (id, bases) in sequences {
        fasta.push('>');
        fasta.push_str(id);
        fasta.push('\n');
        for chunk in bases.chunks(70) {
            fasta.push_str(std::str::from_utf8(chunk).expect("ASCII"));
            fasta.push('\n');
        }
    }
    fasta
}

/// Matriz suministrada de una población con la base de referencia leída de
/// la secuencia; la alternativa es la primera de `ACGT` distinta.
fn matrix_text(bases: &[u8], contig: &str, positions: &[usize]) -> String {
    let mut matrix = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
    for position in positions {
        let reference = bases[position - 1];
        let alternate = *b"ACGT"
            .iter()
            .find(|base| **base != reference)
            .expect("alternativa");
        matrix.push_str(&format!(
            "{contig}\t{position}\t{}\t{}\tP1\t0.5\n",
            char::from(reference),
            char::from(alternate)
        ));
    }
    matrix
}

/// Sección de detección con el deslizamiento común (obligatorio) y, si se
/// pasa, la tabla de suelos.
fn detection(mean_events: f64, min_copies: Option<&str>) -> String {
    let floors = min_copies.map_or(String::new(), |floors| format!("min_copies = {floors}\n"));
    format!(
        "[reference.repeat_detection]\n{floors}\n[reference.repeat_detection.slippage]\n\
         model = \"stepwise\"\nmean_events = {mean_events}\nexpansion_bias = 0.5\n\n"
    )
}

/// Matriz generada de tres SNV para la población `P1`.
const GENERATED_MATRIX: &str = "[population_snvs]\nmode = \"generate\"\n\n\
     [population_snvs.generate]\ncount_mode = \"exact\"\nlocus_count = 3\n\
     spatial_mode = \"uniform\"\nsubstitution_profile = \"uniform_snv12_v1\"\n\n\
     [[population_snvs.generate.populations]]\npopulation_id = \"P1\"\n\
     frequency_model = \"uniform\"\nmin_alt_af = 0.2\nmax_alt_af = 0.8\n\n";

/// Cada locus de `ids` es uno de los que el oráculo juzgó —de la verdad o,
/// si no varía en ninguna copia, completado desde el catálogo publicado— y
/// tiene bases de su tracto muestreadas. Que esté en la verdad depende de la
/// semilla (un detectado puede no variar); que el oráculo lo juzgue, no.
fn assert_detected_sampled(tally: &OracleTally, ids: &[&str]) {
    for id in ids {
        assert!(
            tally.truth_loci.contains(*id) || tally.catalog_only_loci.contains(*id),
            "el locus {id} no está ni en la verdad ni completado desde el catálogo: {:?} {:?}",
            tally.truth_loci,
            tally.catalog_only_loci
        );
        assert!(
            tally.tract_bases_by_locus.get(*id).copied().unwrap_or(0) > 0,
            "el locus {id} no tiene bases muestreadas: {:?}",
            tally.tract_bases_by_locus
        );
    }
}

/// Bases de cada secuencia de un FASTA publicado.
fn published_fasta(path: &Path) -> std::collections::BTreeMap<String, Vec<u8>> {
    let mut sequences = std::collections::BTreeMap::new();
    let mut current: Option<(String, Vec<u8>)> = None;
    for line in fs::read_to_string(path).expect("FASTA publicado").lines() {
        if let Some(id) = line.strip_prefix('>') {
            if let Some((id, bases)) = current.take() {
                sequences.insert(id, bases);
            }
            current = Some((id.trim().to_owned(), Vec::new()));
        } else if let Some((_, bases)) = current.as_mut() {
            bases.extend_from_slice(line.trim().as_bytes());
        }
    }
    if let Some((id, bases)) = current {
        sequences.insert(id, bases);
    }
    sequences
}

/// **Comprobación por fuerza bruta, sin el detector**, de que un
/// identificador `SSR-<i>-<inicio>-<fin>-<motivo>` (DTC-096) describe un tracto
/// real del FASTA publicado: las bases de `[inicio, fin]` repiten el motivo
/// desde su primera base (con una copia parcial al final como mucho), hay al
/// menos `min_units` copias completas, y cada flanco es una base `A`, `C`,
/// `G` o `T` (DP-SSR-08). Sirve para la referencia al azar, donde los
/// detectados no se pueden escribir de antemano.
///
/// **Lo que no comprueba, dicho sin adornos:** que el tracto sea maximal (que
/// el detector no lo haya cortado antes de tiempo) ni la pureza, y aplica el
/// mismo suelo de copias a todos los periodos (el escenario solo baja el de
/// los homopolímeros, de modo que para los demás es más laxo que el real).
/// Dice que el identificador describe una repetición real del FASTA
/// publicado, no que el catálogo sea el que daría el detector.
fn assert_real_tract(sequences: &[(String, Vec<u8>)], id: &str, min_units: usize) {
    let fields: Vec<&str> = id.split('-').collect();
    assert_eq!(fields.len(), 5, "{id}");
    assert_eq!(fields[0], "SSR", "{id}");
    let index: usize = fields[1].parse().expect("índice de secuencia");
    let start: usize = fields[2].parse().expect("inicio");
    let end: usize = fields[3].parse().expect("fin");
    let motif = fields[4].as_bytes();
    let bases = &sequences[index - 1].1;
    let tract = &bases[start - 1..end];
    for (offset, base) in tract.iter().enumerate() {
        assert_eq!(*base, motif[offset % motif.len()], "{id}: base {offset}");
    }
    assert!(tract.len() / motif.len() >= min_units, "{id}");
    for flank in [bases[start - 2], bases[end]] {
        assert!(b"ACGT".contains(&flank), "{id}: flanco {flank}");
    }
}

/// **(1) Referencia suministrada con tractos plantados de periodos 1, 2 y 4,
/// detección, alelos generados para todos y tartamudeo de base encendido con
/// las tasas calibradas.**
///
/// Sin ningún locus declarado: los tres loci del catálogo son detectados y
/// reciben alelos del deslizamiento común. El tartamudeo declara tasas por
/// longitud de motivo (1, 2 y 4 pb) altas, para que los tres tartamudeen con
/// la cobertura de una prueba; con las calibradas (2,7 %, 1,1 % y 0,16 %) el
/// tetranucleótido no resbalaría ni una vez. Las calibradas las usa el
/// escenario (4). El escenario exige que los tres detectados, con su
/// identificador escrito aquí, sean exactamente los loci de la verdad, tengan
/// bases muestreadas y hayan tartamudeado.
#[test]
fn supplied_reference_with_planted_periods_one_two_and_four_matches_the_truth() {
    let (root, _cleanup) = scenario_root("detected-supplied");
    let mut chr1 = quiet_bases(0x6C8E_9CF5_7093_2A1D, 5000);
    let mono = plant_tract(&mut chr1, 1, 1001, "A", 14);
    let di = plant_tract(&mut chr1, 1, 2001, "CA", 12);
    let tetra = plant_tract(&mut chr1, 1, 3001, "AAAG", 8);
    assert_eq!(
        [mono.as_str(), di.as_str(), tetra.as_str()],
        [
            "SSR-1-1001-1014-A",
            "SSR-1-2001-2024-CA",
            "SSR-1-3001-3032-AAAG"
        ]
    );
    fs::write(root.join("reference.fa"), fasta_text(&[("chr1", &chr1)])).expect("FASTA");
    fs::write(
        root.join("population-snvs.tsv"),
        matrix_text(&chr1, "chr1", &[500, 2600, 4200]),
    )
    .expect("matriz");
    let individuals = ["V1", "V2", "V3"];
    let document = format!(
        "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
         [population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n\
         [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
         [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 5000\n\n{}{}{}",
        detection(3.0, None),
        population("P1", 2, &individuals),
        event_header(
            &individuals,
            20,
            &format!(
                "sequencing_errors = \"disabled\"\n\n[technical_event.stutter]\nenabled = true\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 1\nrate = 0.3\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 2\nrate = 0.3\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 4\nrate = 0.3\n\
                 {STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        )
    );
    let tally = run_and_judge("detected-supplied", &root, &document, |_| {});
    let detected = [mono.as_str(), di.as_str(), tetra.as_str()];
    assert_eq!(
        tally.truth_loci,
        detected.iter().map(|id| (*id).to_owned()).collect(),
        "la verdad publica exactamente los tres plantados"
    );
    assert_detected_sampled(&tally, &detected);
    for id in detected {
        assert!(
            tally
                .base_stutter_steps_by_locus
                .get(id)
                .copied()
                .unwrap_or(0)
                > 0,
            "el detectado {id} no tartamudeó: {tally:?}"
        );
    }
}

/// **(2) Tracto insertado y detectado, con matriz generada.**
///
/// Un `(CAG)10` insertado tras la base 1500 de la referencia suministrada, con
/// la matriz generada (la suministrada no se admite con inserción), y un
/// `(CA)12` plantado **después** del punto de inserción (riesgo R-6): en la
/// referencia final está 30 bases más allá, en 3031..3054, y así se llama.
/// Si la detección corriera sobre la referencia de partida, el detectado se
/// llamaría `SSR-1-3001-3024-CA` y la aserción no lo encontraría en la verdad.
/// El tartamudeo de base está encendido con tasas altas para los motivos de 2
/// y 3 pb, de modo que el oráculo tiene que situar los dos tractos en
/// coordenadas finales al rehacer las lecturas, y el escenario exige que los
/// dos hayan tartamudeado.
#[test]
fn inserted_and_detected_tracts_with_a_generated_matrix_match_the_truth() {
    let (root, _cleanup) = scenario_root("detected-insertion");
    let mut chr1 = quiet_bases(0x1F3D_5B79_A2C4_E6F8, 5000);
    let planted = plant_tract(&mut chr1, 1, 3001, "CA", 12);
    assert_eq!(planted, "SSR-1-3001-3024-CA");
    // Bases que no prolongan el tracto insertado a ningún lado.
    chr1[1499] = b'T';
    chr1[1500] = b'T';
    fs::write(root.join("reference.fa"), fasta_text(&[("chr1", &chr1)])).expect("FASTA");
    let individuals = ["W1", "W2", "W3"];
    let document = format!(
        "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
         {GENERATED_MATRIX}\
         [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\
         inserted_reference_id = \"ref-final\"\n\n\
         [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 5000\n\n{}\
         [[reference.repeat_loci]]\nid = \"STR-INS\"\nsequence = \"chr1\"\ninsert_after = 1500\n\
         motif = \"CAG\"\nreference_units = [10]\n\n{}{}",
        detection(3.0, None),
        population("P1", 2, &individuals),
        event_header(
            &individuals,
            20,
            &format!(
                "sequencing_errors = \"disabled\"\n\n[technical_event.stutter]\nenabled = true\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 2\nrate = 0.3\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 3\nrate = 0.3\n\
                 {STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        )
    );
    let tally = run_and_judge("detected-insertion", &root, &document, |_| {});
    let shifted = "SSR-1-3031-3054-CA";
    assert_detected_sampled(&tally, &[shifted, "STR-INS"]);
    assert!(
        !tally.truth_loci.contains(&planted) && !tally.catalog_only_loci.contains(&planted),
        "el detectado está en coordenadas de partida: {:?} {:?}",
        tally.truth_loci,
        tally.catalog_only_loci
    );
    for id in [shifted, "STR-INS"] {
        assert!(
            tally
                .base_stutter_steps_by_locus
                .get(id)
                .copied()
                .unwrap_or(0)
                > 0,
            "{id} no tartamudeó: {tally:?}"
        );
    }
}

/// **(3) Referencia simulada con un tracto plantado y PCR con tartamudeo
/// clonal.**
///
/// La secuencia es al azar (la genera el programa), con un `(CA)12` plantado
/// por un locus declarado. Los detectados salen del relleno al azar: con el
/// suelo de las tiras de una base bajado a cinco, una secuencia de 6000 bases
/// trae varias. Como no se pueden escribir de antemano, cada detectado de la
/// verdad se comprueba **por fuerza bruta** contra el FASTA publicado
/// (`assert_real_tract`, sin el detector). La PCR declara resbalón por ciclo
/// para los motivos de 1 y 2 pb, de modo que los linajes cambian también los
/// detectados; el escenario exige pasos de linaje en un detectado.
#[test]
fn simulated_reference_with_a_planted_tract_and_clonal_stutter_matches_the_truth() {
    let (root, _cleanup) = scenario_root("detected-simulated");
    let individuals = ["Y1", "Y2"];
    let document = format!(
        "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
         {GENERATED_MATRIX}\
         [reference]\nkind = \"simulated\"\nid = \"ref-sim\"\n\n\
         [reference.composition]\nA = 0.25\nC = 0.25\nG = 0.25\nT = 0.25\n\n\
         [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 6000\n\n{}\
         [[reference.repeat_loci]]\nid = \"STR-SIM\"\nsequence = \"chr1\"\nstart = 3001\n\
         end = 3024\nmotif = \"CA\"\n\n{}{}",
        detection(3.0, Some("[5, 6, 6, 6, 5, 4]")),
        population("P1", 2, &individuals),
        event_header(
            &individuals,
            25,
            &format!(
                "sequencing_errors = \"disabled\"\nlibrary_preparation = \"pcr\"\n\n\
                 [technical_event.pcr]\nduplicate_fraction = 0.6\ncycles = 10\nefficiency = 0.9\n\
                 [technical_event.pcr.stutter]\n[[technical_event.pcr.stutter.per_cycle_slip]]\n\
                 motif_length_bases = 1\nprobability = 0.2\n\
                 [[technical_event.pcr.stutter.per_cycle_slip]]\n\
                 motif_length_bases = 2\nprobability = 0.2\n\n\
                 [technical_event.stutter]\nenabled = true\n{STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        )
    );
    let mut sequences = Vec::new();
    let tally = run_and_judge("detected-simulated", &root, &document, |published| {
        sequences = published_fasta(&published.join("resources/references/ref-sim.fa"))
            .into_iter()
            .collect();
    });
    let detected: Vec<&String> = tally
        .truth_loci
        .iter()
        .chain(&tally.catalog_only_loci)
        .filter(|id| id.starts_with("SSR-"))
        .collect();
    assert!(
        !detected.is_empty(),
        "ningún detectado en la verdad: {tally:?}"
    );
    for id in &detected {
        assert_real_tract(&sequences, id, 5);
    }
    assert!(
        detected.iter().any(
            |id| tally.repeat_bases_by_locus.get(*id).copied().unwrap_or(0) > 0
                && tally.lineage_steps_by_locus.get(*id).copied().unwrap_or(0) > 0
        ),
        "ningún detectado con bases muestreadas y pasos de linaje: {tally:?}"
    );
    assert_detected_sampled(&tally, &["STR-SIM"]);
}

/// **(4) Un declarado que ajusta su deslizamiento y su tasa de tartamudeo,
/// junto a detectados.**
///
/// Tres tractos plantados; el `(CA)14` lo declara un locus con su propio
/// deslizamiento y su propia tasa de tartamudeo (REQ-REF-40: declarar sirve
/// para ajustar parámetros), y los otros dos quedan detectados, con el
/// deslizamiento común y las tasas calibradas por longitud de motivo. El
/// escenario exige que el declarado tartamudee y que los dos detectados tengan
/// bases muestreadas, y que al menos uno de ellos haya tartamudeado con las
/// tasas calibradas (2,7 % y 0,29 % por pareja, bajas): con cobertura 30 esa
/// aserción caía con la semilla `4…4`; con 60 aguanta las semillas `1…1` a
/// `5…5` (comprobado el 02/11/2026), sin garantía para cualquier otra.
#[test]
fn a_declared_locus_with_its_own_slippage_and_stutter_rate_beside_detected_ones_matches_the_truth()
{
    let (root, _cleanup) = scenario_root("detected-declared");
    let mut chr1 = quiet_bases(0x0F1E_2D3C_4B5A_6978, 5000);
    let declared = plant_tract(&mut chr1, 1, 1001, "CA", 14);
    assert_eq!(declared, "SSR-1-1001-1028-CA");
    let tri = plant_tract(&mut chr1, 1, 2501, "GAT", 12);
    let mono = plant_tract(&mut chr1, 1, 4001, "A", 16);
    assert_eq!(
        [tri.as_str(), mono.as_str()],
        ["SSR-1-2501-2536-GAT", "SSR-1-4001-4016-A"]
    );
    fs::write(root.join("reference.fa"), fasta_text(&[("chr1", &chr1)])).expect("FASTA");
    fs::write(
        root.join("population-snvs.tsv"),
        matrix_text(&chr1, "chr1", &[600, 3300]),
    )
    .expect("matriz");
    let individuals = ["Z1", "Z2", "Z3"];
    let document = format!(
        "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
         [population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n\
         [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
         [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 5000\n\n{}\
         [[reference.repeat_loci]]\nid = \"STR-ADJ\"\nsequence = \"chr1\"\nstart = 1001\n\
         end = 1028\nmotif = \"CA\"\n\n[reference.repeat_loci.slippage]\nmodel = \"stepwise\"\n\
         mean_events = 5.0\nexpansion_bias = 0.7\n\n{}{}",
        detection(3.0, None),
        population("P1", 2, &individuals),
        event_header(
            &individuals,
            60,
            &format!(
                "sequencing_errors = \"disabled\"\n\n[technical_event.stutter]\nenabled = true\n\
                 [[technical_event.stutter.locus_rates]]\nlocus_id = \"STR-ADJ\"\nrate = 0.8\n\
                 {STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        )
    );
    let tally = run_and_judge("detected-declared", &root, &document, |_| {});
    assert_detected_sampled(&tally, &[tri.as_str(), mono.as_str()]);
    let steps = |id: &str| {
        tally
            .base_stutter_steps_by_locus
            .get(id)
            .copied()
            .unwrap_or(0)
    };
    assert!(
        steps("STR-ADJ") > 0,
        "el declarado no tartamudeó: {tally:?}"
    );
    assert!(
        steps(&tri) + steps(&mono) > 0,
        "ningún detectado tartamudeó con las tasas calibradas: {tally:?}"
    );
}

/// **(5) Detectados que no varían en ninguna copia y tartamudean igual**
/// (revisión de cierre de la entrega 6, 02/11/2026).
///
/// La verdad no deja fragmento para un alelo igual al de la referencia, de
/// modo que un detectado que no varía no está en `truth.jsonl`; el oráculo lo
/// completa con el catálogo publicado (excepción a DTC-101 del 02/11/2026).
/// Aquí el deslizamiento común es casi nulo (`mean_events = 0.001`), así que
/// el `(GAT)×12` y el `A×16` detectados no varían, y un declarado con su
/// propio deslizamiento sobre el `(CA)×14` sí. Con tasas altas para los
/// motivos de 1 y 3 pb, los dos detectados tienen que tartamudear.
///
/// El escenario exige que los dos detectados **no** estén en la verdad,
/// **sí** en el catálogo (el oráculo los completó desde él), tengan bases de
/// tracto muestreadas y pasos de tartamudeo. **Debe fallar contra** un
/// oráculo que no los completara (las lecturas tartamudeadas no coincidirían)
/// y contra un programa que no tartamudeara los detectados con un solo alelo
/// (las esperadas no coincidirían).
#[test]
fn detected_loci_without_variation_still_stutter_and_match_the_truth() {
    let (root, _cleanup) = scenario_root("detected-invariant");
    let mut chr1 = quiet_bases(0x0F1E_2D3C_4B5A_6978, 5000);
    let declared = plant_tract(&mut chr1, 1, 1001, "CA", 14);
    assert_eq!(declared, "SSR-1-1001-1028-CA");
    let tri = plant_tract(&mut chr1, 1, 2501, "GAT", 12);
    let mono = plant_tract(&mut chr1, 1, 4001, "A", 16);
    fs::write(root.join("reference.fa"), fasta_text(&[("chr1", &chr1)])).expect("FASTA");
    fs::write(
        root.join("population-snvs.tsv"),
        matrix_text(&chr1, "chr1", &[600, 3300]),
    )
    .expect("matriz");
    let individuals = ["N1", "N2", "N3"];
    let document = format!(
        "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
         [population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n\
         [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
         [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 5000\n\n{}\
         [[reference.repeat_loci]]\nid = \"STR-KEEP\"\nsequence = \"chr1\"\nstart = 1001\n\
         end = 1028\nmotif = \"CA\"\n\n[reference.repeat_loci.slippage]\nmodel = \"stepwise\"\n\
         mean_events = 3.0\nexpansion_bias = 0.5\n\n{}{}",
        detection(0.001, None),
        population("P1", 2, &individuals),
        event_header(
            &individuals,
            25,
            &format!(
                "sequencing_errors = \"disabled\"\n\n[technical_event.stutter]\nenabled = true\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 1\nrate = 0.4\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 2\nrate = 0.3\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 3\nrate = 0.4\n\
                 {STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        )
    );
    let tally = run_and_judge("detected-invariant", &root, &document, |_| {});
    assert!(
        tally.truth_loci.contains("STR-KEEP"),
        "el declarado varía: {tally:?}"
    );
    for id in [tri.as_str(), mono.as_str()] {
        assert!(
            !tally.truth_loci.contains(id),
            "{id} no debería variar: {tally:?}"
        );
        assert!(
            tally.catalog_only_loci.contains(id),
            "{id} no se completó desde el catálogo: {tally:?}"
        );
        assert!(
            tally.tract_bases_by_locus.get(id).copied().unwrap_or(0) > 0,
            "{id} sin bases muestreadas: {tally:?}"
        );
        assert!(
            tally
                .base_stutter_steps_by_locus
                .get(id)
                .copied()
                .unwrap_or(0)
                > 0,
            "{id} no tartamudeó: {tally:?}"
        );
    }
}

// ---------------------------------------------------------------------------
// Indels de la matriz poblacional (entrega 2 del plan de indels poblacionales,
// paso F2.2.24).
// ---------------------------------------------------------------------------

/// Escribe la referencia de una sola secuencia, la matriz con las filas
/// `contig pos ref alt pop af` tal cual y el documento, y ejecuta y juzga.
fn matrix_indel_scenario(
    name: &str,
    chr1: &[u8],
    rows: &[&str],
    body: &str,
    event: &str,
) -> OracleTally {
    let (root, _cleanup) = scenario_root(name);
    fs::write(root.join("reference.fa"), fasta_text(&[("chr1", chr1)])).expect("FASTA");
    let mut matrix = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
    for row in rows {
        matrix.push_str(&row.replace(' ', "\t"));
        matrix.push('\n');
    }
    fs::write(root.join("population-snvs.tsv"), matrix).expect("matriz");
    let document = format!(
        "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
         [population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n\
         [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
         [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = {}\n\n{body}{event}",
        chr1.len()
    );
    run_and_judge(name, &root, &document, |_| {})
}

/// **Diploide con *indels* de la matriz suministrada y errores de
/// secuenciación.**
///
/// Las copias cambian de longitud por los *indels* de la matriz —no por
/// eventos escritos a mano— y los errores de secuenciación están activos. Las
/// filas, en forma VCF anclada y plantadas aquí base a base, sin repeticiones
/// de una o dos bases: `1000 TACGGA>T` (deleción de cinco), `2000 C>CGATTACAG`
/// (inserción de ocho), `3000 GTCAAGTCCATC>G` (deleción de once) y dos SNV. El
/// escenario exige que el oráculo **haya visto** parejas que leen bases
/// insertadas por la matriz y parejas que cruzan la junta de una deleción de
/// la matriz: si ninguna lectura las tocara, el escenario no podría fallar por
/// ellas.
#[test]
fn diploid_reads_over_matrix_indels_with_sequencing_errors_match_the_truth() {
    let mut chr1 = bases(0x3C6E_F372_FE94_F82B, 4000);
    plant(&mut chr1, 999, b"TACGGA");
    plant(&mut chr1, 1999, b"C");
    plant(&mut chr1, 2999, b"GTCAAGTCCATC");
    plant(&mut chr1, 499, b"A");
    plant(&mut chr1, 3499, b"T");
    let individuals = ["M1", "M2"];
    let tally = matrix_indel_scenario(
        "diploid-matrix-indels",
        &chr1,
        &[
            "chr1 500 A G P1 0.5",
            "chr1 1000 TACGGA T P1 0.5",
            "chr1 2000 C CGATTACAG P1 1",
            "chr1 3000 GTCAAGTCCATC G P1 1",
            "chr1 3500 T C P1 0.5",
        ],
        &population("P1", 2, &individuals),
        &event_header(&individuals, 10, &libraries(&individuals)),
    );
    assert!(tally.sequencing_errors > 20, "{tally:?}");
    assert!(tally.matrix_insertion_pairs > 0, "{tally:?}");
    assert!(tally.matrix_deletion_pairs > 0, "{tally:?}");
    assert_eq!(tally.copy_indices_sampled.len(), 2, "{tally:?}");
}

/// **Tetraploide con un locus compuesto saturado: un SNV dentro de una
/// deleción, en copias distintas.**
///
/// La deleción `1500 ATGCCAGTTAC>A` (diez bases) y el SNV `1504 C>G`, que cae
/// dentro de lo que borra, forman un locus compuesto con 0,5 cada uno: la
/// referencia tiene frecuencia cero y cada copia lleva **uno solo** de los dos
/// alelos, de modo que unas copias llevan el hueco y otras el cambio de base
/// en una base que en las primeras no existe. No hay más SNV en la matriz: el
/// escenario exige que el oráculo haya leído el SNV del locus y la junta de la
/// deleción.
#[test]
fn tetraploid_reads_over_a_saturated_composite_locus_match_the_truth() {
    let mut chr1 = bases(0xBB67_AE85_84CA_A73B, 3000);
    plant(&mut chr1, 1499, b"ATGCCAGTTAC");
    let individuals = ["K1", "K2"];
    let tally = matrix_indel_scenario(
        "tetraploid-composite",
        &chr1,
        &["chr1 1500 ATGCCAGTTAC A P1 0.5", "chr1 1504 C G P1 0.5"],
        &population("P1", 4, &individuals),
        &event_header(
            &individuals,
            12,
            &format!(
                "sequencing_errors = \"disabled\"\n{}",
                libraries(&individuals)
            ),
        ),
    );
    assert_eq!(tally.copy_indices_sampled.len(), 4, "{tally:?}");
    assert!(tally.snv_bases_sampled > 0, "{tally:?}");
    assert!(tally.matrix_deletion_pairs > 0, "{tally:?}");
}

// ---------------------------------------------------------------------------
// Microsatélites que absorben variantes de la matriz y el SNP escrito a mano
// dentro de un microsatélite (entrega 3 del plan de indels poblacionales,
// pasos F2.2.27 y F2.2.28).
// ---------------------------------------------------------------------------

/// **Diploide con un `(CA)12` detectado que absorbe un SNV y una deleción de
/// una unidad de la matriz, y un `(AAAG)8` detectado con un SNP escrito a mano
/// dentro.**
///
/// Las filas de la matriz `2010 A>T` (0,4) y `2000 GCA>G` (0,3) caben en el
/// `(CA)12` de 2001..2024 y son alelos del microsatélite: las copias los
/// llevan como su alelo de repetición, no como un SNV o una deleción sueltos.
/// El SNP `snp-tetra` de `V1`, copia 0, en la 3003 (`A>C`) cae en el
/// `(AAAG)8`, que no tiene ningún *indel* absorbido, y esa copia lleva el
/// tracto de la referencia con la base cambiada (alelo `direct_event`). Con
/// tartamudeo de base, sin errores de secuenciación.
///
/// El escenario exige que el oráculo **haya leído** bases de un alelo
/// absorbido y del alelo `direct_event`, con las secuencias leídas de la
/// tabla de alelos publicada: si ninguna lectura los tocara, el escenario no
/// podría fallar por ellos.
#[test]
fn absorbed_and_direct_event_microsatellite_alleles_match_the_truth() {
    let (root, _cleanup) = scenario_root("absorbed-alleles");
    let mut chr1 = quiet_bases(0x1F83_D9AB_FB41_BD6B, 5000);
    let di = plant_tract(&mut chr1, 1, 2001, "CA", 12);
    let tetra = plant_tract(&mut chr1, 1, 3001, "AAAG", 8);
    assert_eq!(
        [di.as_str(), tetra.as_str()],
        ["SSR-1-2001-2024-CA", "SSR-1-3001-3032-AAAG"]
    );
    assert_eq!(chr1[2009], b'A');
    assert_eq!(&chr1[1999..2002], b"GCA");
    assert_eq!(chr1[3002], b'A');
    fs::write(root.join("reference.fa"), fasta_text(&[("chr1", &chr1)])).expect("FASTA");
    let mut matrix = matrix_text(&chr1, "chr1", &[500, 4200]);
    matrix.push_str("chr1\t2010\tA\tT\tP1\t0.4\nchr1\t2000\tGCA\tG\tP1\t0.3\n");
    fs::write(root.join("population-snvs.tsv"), matrix).expect("matriz");
    let individuals = ["V1", "V2", "V3"];
    let document = format!(
        "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
         [population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n\
         [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
         [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 5000\n\n{}{}\
         [[direct_events]]\nevent_id = \"snp-tetra\"\nindividual_id = \"V1\"\nphase = 0\n\
         kind = \"snp\"\ncontig = \"chr1\"\nposition_1based = 3003\nref = \"A\"\nalt = \"C\"\n\n{}",
        detection(1.0, None),
        population("P1", 2, &individuals),
        event_header(
            &individuals,
            20,
            &format!(
                "sequencing_errors = \"disabled\"\n\n[technical_event.stutter]\nenabled = true\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 2\nrate = 0.2\n\
                 [[technical_event.stutter.motif_length_rates]]\nmotif_length_bases = 4\nrate = 0.2\n\
                 {STUTTER_STEPS}\n{}",
                libraries(&individuals)
            ),
        )
    );
    let mut special = Vec::new();
    let tally = run_and_judge("absorbed-alleles", &root, &document, |published| {
        let table = fs::read_to_string(published.join("repeat_alleles.tsv")).expect("alelos");
        for line in table.lines().skip(1) {
            let fields: Vec<&str> = line.split('\t').collect();
            if matches!(fields[3], "population_snvs" | "direct_event") {
                special.push((fields[3].to_owned(), fields[2].as_bytes().to_vec()));
            }
        }
    });
    assert_eq!(
        special
            .iter()
            .filter(|(origin, _)| origin == "population_snvs")
            .count(),
        2,
        "{special:?}"
    );
    for origin in ["population_snvs", "direct_event"] {
        let read: u64 = special
            .iter()
            .filter(|(kind, _)| kind == origin)
            .map(|(_, bases)| {
                tally
                    .repeat_bases_by_allele
                    .get(bases)
                    .copied()
                    .unwrap_or(0)
            })
            .sum();
        assert!(
            read > 0,
            "ninguna lectura tocó un alelo {origin}: {tally:?}"
        );
    }
    assert_detected_sampled(&tally, &[di.as_str(), tetra.as_str()]);
}
