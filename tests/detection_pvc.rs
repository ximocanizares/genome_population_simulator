//! **El detector frente a `pvc`** (F1-SSR-01 desde la entrega 2b): sobre dos
//! referencias pequeñas, los tractos que detecta el simulador son, uno a
//! uno y con las mismas coordenadas y el mismo motivo, los loci que llama
//! `pvc dev type-regions` con sus valores por omisión salvo
//! `--flank-bp 1 --max-str-len 1200 --max-str-bundle-len 1200` (sin
//! agrupar vecinos ni tope de 100 pb, como fija la especificación), más los
//! miembros de sus agrupamientos de tramos pegados. Las listas esperadas se
//! copiaron de la salida de `pvc` 0.1.0 el 9/11/2026.
//!
//! - `data/pvc_casos.fa`: diez casos sintéticos de interrupciones (puro,
//!   sustitución, inserción de 1, 3 y 6 bases, tramos cortos, homopolímero
//!   con una base cambiada, tetranucleótido).
//! - `data/pvc_tomate_67386_68530.fa`: 1145 bases de tomate (posiciones
//!   67386 a 68530 de la muestra de 960 kb). Contiene un tramo unido
//!   `(TAA)n` con interrupciones de puntuación negativa (−26) que `pvc` no
//!   llama aunque su pureza (0,86) pase: la prueba muere si se quita el
//!   filtro de puntuación no negativa.

use std::fs;

use genome_population_simulator::detection::{Criteria, detect};
use genome_population_simulator::reference::Reference;

fn detected(name: &str) -> Vec<(String, usize, usize, String)> {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    let reference = Reference::parse_fasta(&fs::read(path).unwrap()).unwrap();
    detect(&reference, &Criteria::default())
        .into_iter()
        .map(|tract| {
            (
                reference.sequences[tract.seq].id.clone(),
                tract.start,
                tract.end,
                String::from_utf8(tract.motif).unwrap(),
            )
        })
        .collect()
}

fn expected(rows: &[(&str, usize, usize, &str)]) -> Vec<(String, usize, usize, String)> {
    rows.iter()
        .map(|(seq, start, end, motif)| ((*seq).to_owned(), *start, *end, (*motif).to_owned()))
        .collect()
}

/// Los diez casos de interrupciones: la inserción de una base en un
/// `(CA)n` o en un `(GATA)n`, y la de tres, desplazan la fase y el tramo no
/// es microsatélite; las sustituciones quedan dentro; los seis pares de
/// bases insertados separan dos tractos.
#[test]
fn interruption_cases_match_the_loci_pvc_calls() {
    assert_eq!(
        detected("pvc_casos.fa"),
        expected(&[
            ("puro_CA15", 119, 149, "AC"),
            ("CA7_sust_TA_CA7", 117, 149, "AC"),
            ("CA8_6pb_CA8", 120, 136, "CA"),
            ("CA8_6pb_CA8", 142, 160, "CA"),
            ("CA4_sust_TA_CA4", 119, 137, "AC"),
            ("A10_C_A10", 120, 142, "A"),
            ("GATA4_GACA_GATA4", 120, 156, "GATA"),
        ])
    );
}

/// Un trozo de tomate con un tramo unido de puntuación negativa (ver la
/// cabecera): `pvc` no lo llama y el simulador tampoco. Los dos últimos
/// tractos, pegados, son en `pvc` un agrupamiento.
#[test]
fn a_tomato_stretch_matches_the_loci_pvc_calls() {
    let id = "tomate_67386_68530";
    assert_eq!(
        detected("pvc_tomate_67386_68530.fa"),
        expected(&[
            (id, 46, 178, "TAA"),
            (id, 192, 216, "ATA"),
            (id, 275, 293, "AAC"),
            (id, 503, 530, "ATA"),
            (id, 539, 590, "AAT"),
            (id, 985, 1078, "AAT"),
            (id, 1078, 1123, "AAC"),
        ])
    );
}
