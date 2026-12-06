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
use std::path::Path;
use std::process::Command;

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

/// Los loci que llama `pvc` en los diez casos de interrupciones (base 0,
/// semiabiertos).
const CASES_PVC: &[(&str, usize, usize, &str)] = &[
    ("puro_CA15", 119, 149, "AC"),
    ("CA7_sust_TA_CA7", 117, 149, "AC"),
    ("CA8_6pb_CA8", 120, 136, "CA"),
    ("CA8_6pb_CA8", 142, 160, "CA"),
    ("CA4_sust_TA_CA4", 119, 137, "AC"),
    ("A10_C_A10", 120, 142, "A"),
    ("GATA4_GACA_GATA4", 120, 156, "GATA"),
];

/// Los loci que llama `pvc` en el trozo de tomate (base 0, semiabiertos).
const TOMATO_PVC: &[(&str, usize, usize, &str)] = &[
    ("tomate_67386_68530", 46, 178, "TAA"),
    ("tomate_67386_68530", 192, 216, "ATA"),
    ("tomate_67386_68530", 275, 293, "AAC"),
    ("tomate_67386_68530", 503, 530, "ATA"),
    ("tomate_67386_68530", 539, 590, "AAT"),
    ("tomate_67386_68530", 985, 1078, "AAT"),
    ("tomate_67386_68530", 1078, 1123, "AAC"),
];

/// Los diez casos de interrupciones: la inserción de una base en un
/// `(CA)n` o en un `(GATA)n`, y la de tres, desplazan la fase y el tramo no
/// es microsatélite; las sustituciones quedan dentro; los seis pares de
/// bases insertados separan dos tractos.
#[test]
fn interruption_cases_match_the_loci_pvc_calls() {
    assert_eq!(detected("pvc_casos.fa"), expected(CASES_PVC));
}

/// Un trozo de tomate con un tramo unido de puntuación negativa (ver la
/// cabecera): `pvc` no lo llama y el simulador tampoco. Los dos últimos
/// tractos, pegados, son en `pvc` un agrupamiento.
#[test]
fn a_tomato_stretch_matches_the_loci_pvc_calls() {
    assert_eq!(detected("pvc_tomate_67386_68530.fa"), expected(TOMATO_PVC));
}

/// **La lista de microsatélites frente a `pvc`** (F1-VER-10, entrega 14):
/// `gps run` con cada una de las dos referencias y `write_tracts = true`
/// escribe en `microsatellites.tsv` una fila por locus de `pvc`, con su
/// secuencia, el tracto en base 1 y cerrado (`start` es el inicio de `pvc`
/// más 1 y `end` su fin), el ancla en la base anterior, el motivo de `pvc`,
/// sus unidades, `locus` y 0 sitios absorbidos. Es el juez externo de la
/// lista: las listas de `pvc` se copiaron de su salida, no de la del
/// simulador. Muere si la lista pierde o inventa un tracto, corre sus
/// coordenadas o escribe otro motivo.
#[test]
fn the_tract_list_gives_the_loci_pvc_calls() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("tract_list_pvc");
    if dir.exists() {
        fs::remove_dir_all(&dir).unwrap();
    }
    fs::create_dir_all(&dir).unwrap();
    for (name, loci) in [
        ("pvc_casos.fa", CASES_PVC),
        ("pvc_tomate_67386_68530.fa", TOMATO_PVC),
    ] {
        let fasta = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
        let config = dir.join(format!("{name}.toml"));
        fs::write(
            &config,
            format!(
                "seed = \"{}\"\nploidy = 2\n[reference]\nfasta = \"{fasta}\"\n\
                 [[populations]]\nid = \"P\"\nsize = 1\n\
                 [microsatellites]\nmean_steps = 0.0\nwrite_tracts = true\n",
                "0".repeat(64)
            ),
        )
        .unwrap();
        let out = dir.join(name.replace(".fa", ""));
        let result = Command::new(env!("CARGO_BIN_EXE_gps"))
            .args([
                "run",
                config.to_str().unwrap(),
                "--output",
                out.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let text = fs::read_to_string(out.join("microsatellites.tsv")).unwrap();
        let expected: Vec<String> = std::iter::once(
            "sequence\tanchor\tstart\tend\tmotif\treference_units\tfate\tabsorbed_sites".to_owned(),
        )
        .chain(loci.iter().map(|(sequence, start, end, motif)| {
            let units = (end - start) as f64 / motif.len() as f64;
            format!(
                "{sequence}\t{start}\t{}\t{end}\t{motif}\t{units}\tlocus\t0",
                start + 1
            )
        }))
        .collect();
        assert_eq!(text.lines().collect::<Vec<_>>(), expected, "{name}");
    }
}
