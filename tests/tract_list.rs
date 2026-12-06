//! **La lista de microsatélites** (F1-VER-10, entrega 14): el fichero
//! `microsatellites.tsv` que `gps run` escribe con `write_tracts = true` en
//! `[microsatellites]`. Los casos de las peticiones 9 y 10 del estudio de
//! evaluación y los casos límite 142 a 145; los recuentos frente a
//! `scenario.json`; un juez propio de la regla de detección de F1-SSR-01 y
//! F1-SSR-02, escrito aquí sin usar el detector del programa; la identidad
//! sin la clave y con distinto número de hilos; y los linajes por locus de
//! `scenario.json` con tractos fijados por lo suministrado.
//!
//! El juez que compara el fichero con la detección de `pvc` (el oráculo
//! externo de F1-SSR-01) está en `tests/detection_pvc.rs`, con sus listas.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::{SEED, read_gz, run_ok, tree, vcf_records, workdir};

/// Una fila del fichero, tal como se lee.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Row {
    sequence: String,
    anchor: usize,
    start: usize,
    end: usize,
    motif: String,
    reference_units: String,
    fate: String,
    absorbed_sites: u64,
}

const HEADER: &str = "sequence\tanchor\tstart\tend\tmotif\treference_units\tfate\tabsorbed_sites";

/// Las filas de `microsatellites.tsv`; exige la cabecera y ocho columnas.
fn rows(out: &Path) -> Vec<Row> {
    let text = fs::read_to_string(out.join("microsatellites.tsv")).unwrap();
    assert!(text.ends_with('\n') || text.is_empty(), "{text}");
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(HEADER));
    lines
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            assert_eq!(fields.len(), 8, "{line}");
            Row {
                sequence: fields[0].to_owned(),
                anchor: fields[1].parse().unwrap(),
                start: fields[2].parse().unwrap(),
                end: fields[3].parse().unwrap(),
                motif: fields[4].to_owned(),
                reference_units: fields[5].to_owned(),
                fate: fields[6].to_owned(),
                absorbed_sites: fields[7].parse().unwrap(),
            }
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn row(
    sequence: &str,
    anchor: usize,
    start: usize,
    end: usize,
    motif: &str,
    units: &str,
    fate: &str,
    absorbed: u64,
) -> Row {
    Row {
        sequence: sequence.to_owned(),
        anchor,
        start,
        end,
        motif: motif.to_owned(),
        reference_units: units.to_owned(),
        fate: fate.to_owned(),
        absorbed_sites: absorbed,
    }
}

fn scenario(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

/// Exige que las filas cuadren con `counts.microsatellites` (F1-VER-10):
/// todas son `detected`; las de `locus`, `loci`; las de `retired`,
/// `retired`; la suma de `absorbed_sites`, `absorbed_sites`. Devuelve
/// `(retirados, absorbidos)`.
fn assert_counts(out: &Path, rows: &[Row]) -> (u64, u64) {
    let counts = &scenario(out)["counts"]["microsatellites"];
    let count = |fate: &str| rows.iter().filter(|row| row.fate == fate).count() as u64;
    assert_eq!(rows.len() as u64, counts["detected"].as_u64().unwrap());
    assert_eq!(count("locus"), counts["loci"].as_u64().unwrap());
    assert_eq!(count("retired"), counts["retired"].as_u64().unwrap());
    assert_eq!(count("locus") + count("retired"), rows.len() as u64);
    let absorbed: u64 = rows.iter().map(|row| row.absorbed_sites).sum();
    assert_eq!(absorbed, counts["absorbed_sites"].as_u64().unwrap());
    assert!(
        rows.iter()
            .all(|row| row.fate == "locus" || row.absorbed_sites == 0),
        "a retired tract absorbs nothing"
    );
    (count("retired"), absorbed)
}

/// Flanco sin dos bases iguales seguidas (no forma microsatélites), que
/// empieza por `G`, de un generador congruencial.
fn flank(length: usize, mut state: u64) -> String {
    let mut out = vec![b'G'];
    while out.len() < length {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let base = b"ACGT"[(state >> 62) as usize];
        if base != *out.last().unwrap() {
            out.push(base);
        }
    }
    String::from_utf8(out).unwrap()
}

/// Un flanco de `length` bases cuya última no es ninguna de `avoid`.
fn flank_ending(length: usize, state: u64, avoid: &str) -> String {
    let mut left = flank(length - 1, state);
    let last = left.as_bytes()[left.len() - 1];
    let end = b"ACGT"
        .iter()
        .find(|base| **base != last && !avoid.as_bytes().contains(base))
        .unwrap();
    left.push(char::from(*end));
    left
}

/// Escribe la referencia y la configuración y ejecuta `gps run`.
fn run_case(dir: &Path, name: &str, fasta: &str, snvs: &str, rest: &str) -> PathBuf {
    let case = dir.join(name);
    fs::create_dir_all(&case).unwrap();
    fs::write(case.join("ref.fa"), fasta).unwrap();
    fs::write(
        case.join("config.toml"),
        format!("seed = \"{SEED}\"\nploidy = 2\n[reference]\nfasta = \"ref.fa\"\n{snvs}{rest}"),
    )
    .unwrap();
    let out = case.join("out");
    run_ok(&case.join("config.toml"), &out, 2);
    out
}

const SITES_HEADER: &str = "contig\tposition\tref\talt\tpopulation_id\talt_af\n";

/// **Caso límite 142 y petición 9: el tracto retirado.** Un `(AC)×25` en
/// 703-752 y la deleción `701 GTA>G` al 30 %, que cruza su borde: su fila
/// sale `retired`, con 0 sitios absorbidos, y la verdad solo con la
/// deleción. Sin la deleción, la misma fila con `locus`; con el SNP
/// `713 A>G` en su lugar, que cabe en el tracto, `locus` con 1 sitio
/// absorbido. Un segundo tracto, un `A×12` en 1454-1465, queda siempre
/// intacto (`locus` con 0): es el que hace morir un destino o unos
/// absorbidos escritos en la fila de otro tracto (hallazgo medio de la
/// revisión de la entrega 14; con un solo tracto, cambiarlos de fila no se
/// veía). Muere también si las coordenadas no van en base 1 y cerradas, o
/// si `reference_units` no es el `RUC` de la referencia.
#[test]
fn the_list_names_the_retired_tract_of_request_9() {
    let dir = workdir("tract_list_request_9");
    let reference = format!(
        "{}GT{}T{}{}C{}",
        flank(700, 11),
        "AC".repeat(25),
        flank_ending(700, 12, "A"),
        "A".repeat(12),
        flank(200, 13)
    );
    assert_eq!(&reference[700..703], "GTA");
    assert_eq!(&reference[712..713], "A");
    assert_eq!(&reference[1453..1465], "A".repeat(12));
    let intact = row("chr1", 1453, 1454, 1465, "A", "12", "locus", 0);
    let fasta = format!(">chr1\n{reference}\n");
    let population = "[[populations]]\nid = \"P1\"\nsize = 6\n[microsatellites]\n\
                      mean_steps = 0.0\nwrite_tracts = true\n";
    let mut expected = row("chr1", 702, 703, 752, "AC", "25", "locus", 0);
    let out = run_case(&dir, "intact", &fasta, "", population);
    assert_eq!(rows(&out), vec![expected.clone(), intact.clone()]);
    assert_counts(&out, &rows(&out));

    let snvs = "[snvs]\ntsv = \"sites.tsv\"\n";
    for (name, site, fate, absorbed) in [
        ("deletion", "chr1\t701\tGTA\tG\tP1\t0.3\n", "retired", 0),
        ("snp", "chr1\t713\tA\tG\tP1\t0.3\n", "locus", 1),
    ] {
        let case = dir.join(name);
        fs::create_dir_all(&case).unwrap();
        fs::write(case.join("sites.tsv"), format!("{SITES_HEADER}{site}")).unwrap();
        let out = run_case(&dir, name, &fasta, snvs, population);
        expected.fate = fate.to_owned();
        expected.absorbed_sites = absorbed;
        let rows = rows(&out);
        assert_eq!(rows, vec![expected.clone(), intact.clone()], "{name}");
        assert_eq!(
            assert_counts(&out, &rows),
            (u64::from(fate == "retired"), absorbed)
        );
        if name == "snp" {
            // Un registro con un sitio absorbido no es un fundido.
            let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
            assert_eq!(records.len(), 1);
            assert!(!is_fused(&records[0], &rows), "{}", records[0]);
            assert_eq!(fused_records(&out), 0);
        }
        if name == "deletion" {
            let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
            assert_eq!(records.len(), 1);
            assert!(
                records[0].starts_with("chr1\t701\t.\tGTA\tG\t"),
                "{records:?}"
            );
        }
    }
}

/// Unidades de cada `ALT` y el campo `INFO` de un registro, por clave.
fn info(record: &str) -> BTreeMap<String, Vec<String>> {
    record
        .split('\t')
        .nth(7)
        .unwrap()
        .split(';')
        .filter_map(|item| item.split_once('='))
        .map(|(key, value)| {
            (
                key.to_owned(),
                value.split(',').map(str::to_owned).collect(),
            )
        })
        .collect()
}

/// **La regla del registro fundido** (F1-VER-10, guía 5.6): un registro con
/// `RUS` lleva algo más que el tracto de un microsatélite (y cuenta en
/// `counts.vcf_fused_records`) si su `POS` no es el `anchor` de su primer
/// tracto, si su `REF` acaba después del `end` del último, si `RN` pasa de
/// 1 o si algún `ALT` no empieza por la primera base de `REF` (un cambio en
/// el ancla). Corregida tras la revisión de la entrega 14: las dos últimas
/// condiciones faltaban.
fn is_fused(record: &str, rows: &[Row]) -> bool {
    let fields: Vec<&str> = record.split('\t').collect();
    let (pos, reference) = (fields[1].parse::<usize>().unwrap(), fields[3]);
    let last = pos + reference.len() - 1;
    let inside: Vec<&Row> = rows
        .iter()
        .filter(|row| {
            row.fate == "locus" && row.sequence == fields[0] && row.start >= pos && row.end <= last
        })
        .collect();
    let info = info(record);
    let rn: usize = info["RN"].iter().map(|n| n.parse().unwrap()).max().unwrap();
    pos != inside[0].anchor
        || last > inside[inside.len() - 1].end
        || rn > 1
        || fields[4]
            .split(',')
            .any(|alt| alt != "*" && alt.as_bytes()[0] != reference.as_bytes()[0])
}

fn fused_records(out: &Path) -> u64 {
    scenario(out)["counts"]["vcf_fused_records"]
        .as_u64()
        .unwrap()
}

/// **Caso límite 143 y petición 10: un microsatélite fundido con una
/// deleción que acaba en su ancla.** Un `A×12` en 505-516 tras `TCCG` y la
/// deleción `501 TCCG>T` en todas las copias: la fila `504 505 516 A 12
/// locus 0`, y el registro de la 501, con `RUS`, en cuyo `REF` el tracto de
/// la fila ocupa las bases 5 a 16 (`start − POS + 1` a `end − POS + 1`),
/// todas `A`: la `POS` no es el `anchor`, así que es un fundido (F1-VER-10).
/// La regla de la guía para un registro que solo lleva el microsatélite,
/// `(longitud de REF − 1) / RUL`, daría 15; `reference_units` dice 12. Muere
/// si `anchor` o `start` se corren una base, o si las unidades se cuentan
/// sobre otra cosa que el tracto. Con el SNP `504 G>T` al 50 % en el ancla
/// en lugar de la deleción, el registro empieza en el `anchor` y acaba en el
/// `end`, pero es un fundido (`vcf_fused_records` 1): lo delata un `ALT`
/// que no empieza por la primera base de `REF` ([`is_fused`]).
#[test]
fn the_list_locates_the_tract_of_a_record_fused_with_a_deletion_ending_at_its_anchor() {
    let dir = workdir("tract_list_request_10");
    let reference = format!(
        "{}TCCG{}C{}",
        flank_ending(500, 3, "TC"),
        "A".repeat(12),
        flank(500, 4)
    );
    let fasta = format!(">chr1\n{reference}\n");
    let case = dir.join("fused");
    fs::create_dir_all(&case).unwrap();
    fs::write(
        case.join("sites.tsv"),
        format!("{SITES_HEADER}chr1\t501\tTCCG\tT\tP1\t1.0\n"),
    )
    .unwrap();
    let out = run_case(
        &dir,
        "fused",
        &fasta,
        "[snvs]\ntsv = \"sites.tsv\"\n",
        "[[populations]]\nid = \"P1\"\nsize = 4\n[microsatellites]\n\
         mean_steps = 2.0\nwrite_tracts = true\n",
    );
    let rows = rows(&out);
    assert_eq!(
        rows,
        vec![row("chr1", 504, 505, 516, "A", "12", "locus", 0)]
    );
    assert_counts(&out, &rows);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert_eq!(records.len(), 1, "{records:?}");
    let fields: Vec<&str> = records[0].split('\t').collect();
    let (pos, reference_allele) = (fields[1].parse::<usize>().unwrap(), fields[3]);
    assert_eq!(pos, 501);
    let info = info(&records[0]);
    assert!(info["RUS"].iter().all(|motif| motif == "A"), "{info:?}");
    let tract = &rows[0];
    assert_ne!(pos, tract.anchor, "the record is fused");
    let inside = &reference_allele[tract.start - pos..tract.end - pos + 1];
    assert_eq!(inside, "A".repeat(12));
    assert_eq!((tract.start - pos + 1, tract.end - pos + 1), (5, 16));
    assert_eq!(&reference[tract.start - 1..tract.end], inside);
    let rul: usize = info["RUL"][0].parse().unwrap();
    assert_eq!((reference_allele.len() - 1) / rul, 15);
    assert!(is_fused(&records[0], &rows));
    assert_eq!(fused_records(&out), 1);

    let case = dir.join("anchor_snp");
    fs::create_dir_all(&case).unwrap();
    fs::write(
        case.join("sites.tsv"),
        format!("{SITES_HEADER}chr1\t504\tG\tT\tP1\t0.5\n"),
    )
    .unwrap();
    let out = run_case(
        &dir,
        "anchor_snp",
        &fasta,
        "[snvs]\ntsv = \"sites.tsv\"\n",
        "[[populations]]\nid = \"P1\"\nsize = 4\n[microsatellites]\n\
         mean_steps = 2.0\nwrite_tracts = true\n",
    );
    let rows = self::rows(&out);
    assert_eq!(
        rows,
        vec![row("chr1", 504, 505, 516, "A", "12", "locus", 0)]
    );
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert_eq!(records.len(), 1, "{records:?}");
    let fields: Vec<&str> = records[0].split('\t').collect();
    assert_eq!(fields[1], "504");
    assert_eq!(
        fields[3].len(),
        13,
        "the record starts at the anchor and ends at the end"
    );
    assert!(is_fused(&records[0], &rows), "{}", records[0]);
    assert_eq!(fused_records(&out), 1);
}

/// **Caso límite 144: dos tractos pegados.** Un `(CA)×10` en 300-319 y un
/// `A×12` en 320-331: dos filas, y el `anchor` del segundo es la última base
/// del primero. Con deslizamiento, los dos salen en un registro en la 299
/// con `RN=2`, con `RUS` en el orden de las filas y el segundo tracto en las
/// bases 22 a 33 de su `REF`; es un fundido (`RN=2`, `vcf_fused_records`
/// 1). Con la inserción `319 A>AG` al 30 %, justo entre los dos, que cabe
/// en los dos, se retiran ambos (la quinta causa de retirada de la guía,
/// 5.4). Muere si una fila se pierde, si el ancla del segundo no es la base
/// anterior a su tracto o si las filas salen en otro orden.
#[test]
fn two_glued_tracts_have_a_row_each_and_share_a_record() {
    let dir = workdir("tract_list_glued");
    let reference = format!(
        "{}{}{}{}",
        flank_ending(299, 5, "AC"),
        "CA".repeat(10),
        "A".repeat(12),
        flank(300, 6)
    );
    let out = run_case(
        &dir,
        "glued",
        &format!(">chr1\n{reference}\n"),
        "",
        "[[populations]]\nid = \"P1\"\nsize = 4\n[microsatellites]\n\
         mean_steps = 2.0\nwrite_tracts = true\n",
    );
    let rows = rows(&out);
    assert_eq!(
        rows,
        vec![
            row("chr1", 299, 300, 319, "CA", "10", "locus", 0),
            row("chr1", 319, 320, 331, "A", "12", "locus", 0),
        ]
    );
    assert_counts(&out, &rows);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert_eq!(records.len(), 1, "{records:?}");
    let fields: Vec<&str> = records[0].split('\t').collect();
    let pos: usize = fields[1].parse().unwrap();
    assert_eq!(pos, rows[0].anchor);
    let info = info(&records[0]);
    assert!(info["RN"].iter().all(|n| n == "2"), "{info:?}");
    assert_eq!(&info["RUS"][..2], ["CA", "A"]);
    let second = &rows[1];
    assert_eq!((second.start - pos + 1, second.end - pos + 1), (22, 33));
    assert_eq!(
        &fields[3][second.start - pos..second.end - pos + 1],
        "A".repeat(12)
    );
    assert!(is_fused(&records[0], &rows));
    assert_eq!(fused_records(&out), 1);

    // La quinta causa de retirada (revisión de la entrega 14): una inserción
    // justo entre los dos, anclada en la última base del primero, cabe en
    // los dos tractos y los retira a ambos.
    let case = dir.join("between");
    fs::create_dir_all(&case).unwrap();
    fs::write(
        case.join("sites.tsv"),
        format!("{SITES_HEADER}chr1\t319\tA\tAG\tP1\t0.3\n"),
    )
    .unwrap();
    let out = run_case(
        &dir,
        "between",
        &format!(">chr1\n{reference}\n"),
        "[snvs]\ntsv = \"sites.tsv\"\n",
        "[[populations]]\nid = \"P1\"\nsize = 4\n[microsatellites]\n\
         mean_steps = 2.0\nwrite_tracts = true\n",
    );
    let rows = self::rows(&out);
    assert_eq!(
        rows,
        vec![
            row("chr1", 299, 300, 319, "CA", "10", "retired", 0),
            row("chr1", 319, 320, 331, "A", "12", "retired", 0),
        ]
    );
    assert_counts(&out, &rows);
}

/// **Caso límite 145: secuencia sin tractos.** Con tres secuencias y
/// tractos en la primera y la tercera, ninguna fila de la segunda (la
/// tercera lleva un `(AC)×40 T (AC)×8`, de 48,5 unidades: `reference_units`
/// con decimales, como `RUC`); sin ningún tracto
/// detectado, el fichero existe y solo tiene la cabecera. Sin la clave (o
/// con `false`) no hay fichero ni `write_tracts` en `scenario.json`; con
/// ella, `parameters.microsatellites.write_tracts = true`.
#[test]
fn a_sequence_without_tracts_gives_no_rows_and_no_tract_only_the_header() {
    let dir = workdir("tract_list_empty");
    let with_tract = format!("{}GT{}T{}", flank(300, 21), "AC".repeat(10), flank(300, 22));
    // La tercera lleva un tracto interrumpido cuya longitud no es múltiplo
    // del motivo: sus unidades se escriben con decimales, como `RUC`.
    let impure = format!(
        "{}GT{}T{}T{}",
        flank(300, 24),
        "AC".repeat(40),
        "AC".repeat(8),
        flank(300, 25)
    );
    let fasta = format!(
        ">chr1\n{with_tract}\n>chr2\n{}\n>chr3\n{impure}\n",
        flank(800, 23)
    );
    let population =
        "[[populations]]\nid = \"P1\"\nsize = 2\n[microsatellites]\nmean_steps = 1.0\n";
    let out = run_case(
        &dir,
        "two_sequences",
        &fasta,
        "",
        &format!("{population}write_tracts = true\n"),
    );
    let rows = rows(&out);
    assert_eq!(
        rows,
        vec![
            row("chr1", 302, 303, 322, "AC", "10", "locus", 0),
            row("chr3", 302, 303, 399, "AC", "48.5", "locus", 0),
        ]
    );
    assert_counts(&out, &rows);
    assert_eq!(
        scenario(&out)["parameters"]["microsatellites"]["write_tracts"],
        true
    );

    let empty = format!(">chr2\n{}\n", flank(800, 23));
    let out = run_case(
        &dir,
        "no_tract",
        &empty,
        "",
        &format!("{population}write_tracts = true\n"),
    );
    assert_eq!(
        fs::read_to_string(out.join("microsatellites.tsv")).unwrap(),
        format!("{HEADER}\n")
    );
    assert_eq!(scenario(&out)["counts"]["microsatellites"]["detected"], 0);

    for (name, key) in [("without_key", ""), ("key_false", "write_tracts = false\n")] {
        let out = run_case(&dir, name, &fasta, "", &format!("{population}{key}"));
        assert!(!out.join("microsatellites.tsv").exists(), "{name}");
        assert!(
            scenario(&out)["parameters"]["microsatellites"]
                .get("write_tracts")
                .is_none(),
            "{name}"
        );
    }
}

/// Mínimo de copias completas por longitud de motivo y tope de unidades
/// (F1-SSR-01, valores por omisión).
const MIN_COPIES: [usize; 6] = [8, 6, 6, 6, 5, 4];
const MAX_UNITS: usize = 200;

fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// Un motivo que no es la repetición de otro más corto.
fn is_primitive(motif: &[u8]) -> bool {
    (1..motif.len())
        .filter(|d| motif.len().is_multiple_of(*d))
        .all(|d| !motif.chunks(d).all(|chunk| chunk == &motif[..d]))
}

/// **El juez de la regla de detección** (F1-SSR-01 y F1-SSR-02), escrito
/// aparte del detector del programa, sobre `reference.fa` y la lista:
///
/// - **Cada fila es un microsatélite según la regla**: `anchor = start − 1`;
///   una base A/C/G/T a cada lado y ninguna N dentro; motivo primitivo de 1
///   a 6 bases; el tracto empieza y acaba en dos copias seguidas del motivo
///   (el recorte a fronteras limpias); al menos el mínimo de copias
///   completas de su longitud y no más del tope de unidades; pureza de al
///   menos 0,8 en fase fija (bases iguales al motivo repetido desde el
///   inicio); `reference_units` es la longitud entre la del motivo, con el
///   formato de `RUC`.
/// - **Orden y solapes**: las filas van en el orden de la referencia y no se
///   pisan.
/// - **No falta ninguna repetición clara**: toda tirada pura (cada base
///   igual a la de un periodo atrás) de un motivo primitivo, con flanco a
///   cada lado y al menos una copia completa más que el mínimo, toca alguna
///   fila. La copia de margen deja sitio al recorte de los solapes, que
///   puede quitar una copia (F1-SSR-01, «tractos que se pisan»), y «toca»
///   en vez de «coincide» porque un tramo más largo e impuro que la
///   contiene, o un vecino que la pisa, puede ganarle (pasos 3 a 5).
///
/// Devuelve cuántas tiradas puras comprobó.
fn judge(reference: &BTreeMap<String, Vec<u8>>, order: &[String], rows: &[Row]) -> usize {
    let mut previous: Option<(usize, usize)> = None;
    for row in rows {
        let bases = &reference[&row.sequence];
        let (start, end) = (row.start - 1, row.end);
        let motif = row.motif.as_bytes();
        let period = motif.len();
        let tract = &bases[start..end];
        let what = format!("{row:?}");
        assert_eq!(row.anchor, row.start - 1, "{what}");
        assert!(start >= 1 && end < bases.len(), "{what}");
        assert!(is_acgt(bases[start - 1]) && is_acgt(bases[end]), "{what}");
        assert!(tract.iter().all(|base| is_acgt(*base)), "{what}");
        assert!((1..=6).contains(&period) && is_primitive(motif), "{what}");
        assert!(tract.len() >= 2 * period, "{what}");
        assert_eq!(&tract[..period], motif, "{what}");
        assert_eq!(&tract[period..2 * period], motif, "{what}");
        assert_eq!(
            &tract[tract.len() - 2 * period..tract.len() - period],
            motif,
            "{what}"
        );
        assert_eq!(&tract[tract.len() - period..], motif, "{what}");
        assert!(tract.len() / period >= MIN_COPIES[period - 1], "{what}");
        assert!(tract.len() <= MAX_UNITS * period, "{what}");
        let in_phase = tract
            .iter()
            .enumerate()
            .filter(|(index, base)| **base == motif[index % period])
            .count();
        assert!(in_phase * 5 >= tract.len() * 4, "{what}");
        assert_eq!(
            row.reference_units,
            (tract.len() as f64 / period as f64).to_string(),
            "{what}"
        );
        let index = order.iter().position(|id| *id == row.sequence).unwrap();
        if let Some(previous) = previous {
            assert!(previous <= (index, start), "rows out of order at {what}");
        }
        previous = Some((index, end));
    }
    let mut runs = 0;
    for (id, bases) in reference {
        for period in 1..=6 {
            let mut first = 0;
            while first + period < bases.len() {
                let mut last = first + period;
                while last < bases.len() && bases[last] == bases[last - period] {
                    last += 1;
                }
                // `[first, last)` es una tirada pura de periodo `period`.
                let motif = &bases[first..first + period];
                if (last - first) / period > MIN_COPIES[period - 1]
                    && is_primitive(motif)
                    && motif.iter().all(|base| is_acgt(*base))
                    && first >= 1
                    && last < bases.len()
                {
                    runs += 1;
                    assert!(
                        rows.iter().any(|row| row.sequence == *id
                            && row.start - 1 < last
                            && first < row.end),
                        "{id}:{first}-{last} (period {period}) is a clear repeat without a row"
                    );
                }
                first = if last > first + period {
                    last - period
                } else {
                    first + 1
                };
            }
        }
    }
    runs
}

/// La referencia publicada, por secuencia, y el orden de sus secuencias.
fn published_reference(out: &Path) -> (BTreeMap<String, Vec<u8>>, Vec<String>) {
    let text = fs::read_to_string(out.join("reference.fa")).unwrap();
    let mut order = Vec::new();
    let mut sequences: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    for line in text.lines() {
        if let Some(name) = line.strip_prefix('>') {
            order.push(name.to_owned());
            sequences.insert(name.to_owned(), Vec::new());
        } else {
            sequences
                .get_mut(order.last().unwrap())
                .unwrap()
                .extend_from_slice(line.as_bytes());
        }
    }
    (sequences, order)
}

/// Escenario con tractos plantados de cinco motivos, SNP e *indels*
/// generados (que retiran y absorben tractos) y dos secuencias.
const PLANTED: &str = "ploidy = 2\n[reference]\n\
     sequences = [{ id = \"chr1\", length = 60000 }, { id = \"chr2\", length = 20000 }]\n\
     [snvs]\nsnps = 1500\nindels = 300\n\
     [[populations]]\nid = \"P1\"\nsize = 5\n\
     frequencies = { model = \"uniform\", min = 0.01, max = 0.5 }\n\
     [microsatellites]\nmean_steps = 1.0\nwrite_tracts = true\n\
     [[microsatellites.planted]]\nmotif = \"AC\"\nper_mb = 1500\nmean_extra_copies = 5.0\n\
     [[microsatellites.planted]]\nmotif = \"A\"\nper_mb = 500\nmean_extra_copies = 3.0\n\
     [[microsatellites.planted]]\nmotif = \"AAT\"\nper_mb = 300\nmean_extra_copies = 3.0\n\
     [[microsatellites.planted]]\nmotif = \"AGAT\"\nper_mb = 200\nmean_extra_copies = 2.0\n\
     [[microsatellites.planted]]\nmotif = \"AACCG\"\nper_mb = 100\nmean_extra_copies = 2.0\n";

fn run_planted(dir: &Path, name: &str, config: &str, seed: u64, threads: usize) -> PathBuf {
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, config).unwrap();
    let out = dir.join(name);
    let result = common::gps(&[
        "run",
        path.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        &format!("{seed:064x}"),
        "--threads",
        &threads.to_string(),
        "--no-reads",
    ]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    out
}

/// **El fichero frente a la regla de detección y frente a los recuentos.**
/// Tres semillas del escenario plantado (1, 5 y 6; medido: las dos
/// últimas retiran un tracto cada una, por frecuencias absorbidas que suman
/// más de 1, y las tres absorben de 68 a 79 sitios): el juez propio (ver [`judge`])
/// acepta cada fila y no echa en falta ninguna repetición clara, y las
/// filas por destino cuadran con `counts.microsatellites`. La prueba
/// **exige**, contados dentro, que alguna semilla retire un tracto, que se
/// absorban sitios, que salgan tractos de los cinco periodos plantados y
/// que el juez compruebe al menos 300 tiradas puras. Además, el destino de
/// cada fila se contrasta con la verdad ([`judge_fates`]), y la prueba
/// exige que haya registros de microsatélite que contrastar y tractos
/// retirados tocados por registros sin `RUS`. Muere si el fichero pierde o
/// inventa un tracto, lo corre una base, cambia el motivo de fase o da a
/// una fila el destino de otra.
#[test]
fn the_list_follows_the_detection_rule_and_the_counts() {
    let dir = workdir("tract_list_judge");
    let (mut retired, mut absorbed, mut runs) = (0, 0, 0);
    let (mut repeat_records, mut touched) = (0, 0);
    let mut periods = [0_usize; 7];
    for seed in [1, 5, 6_u64] {
        let out = run_planted(&dir, &format!("seed{seed}"), PLANTED, seed, 2);
        let rows = rows(&out);
        let (this_retired, this_absorbed) = assert_counts(&out, &rows);
        retired += this_retired;
        absorbed += this_absorbed;
        let (reference, order) = published_reference(&out);
        runs += judge(&reference, &order, &rows);
        let (records, retired_touched) = judge_fates(&out, &rows);
        repeat_records += records;
        touched += retired_touched;
        for row in &rows {
            periods[row.motif.len()] += 1;
        }
    }
    assert!(retired > 0, "no seed retired a tract");
    assert!(absorbed > 0, "no site was absorbed");
    assert!(periods[1..=5].iter().all(|count| *count > 0), "{periods:?}");
    assert!(runs >= 300, "only {runs} pure runs judged");
    assert!(
        repeat_records >= 100,
        "only {repeat_records} repeat records"
    );
    assert!(touched > 0, "no retired tract is touched by a plain record");
}

/// **El destino de cada fila frente a la verdad** (hallazgo medio de la
/// revisión de la entrega 14), con solo lo generado (sin nada
/// suministrado, un *indel* generado no cae en un tracto ni en su base
/// anterior, así que ningún registro corriente toca un tracto que quede
/// como microsatélite):
///
/// - cada registro con `RUS` contiene enteros, en su `REF`, tantos tractos
///   `locus` como dice su `RN` (el mayor de sus `ALT`); los `retired` no
///   cuentan;
/// - ningún registro sin `RUS` ni `SVTYPE` toca con su `REF` las bases de
///   un tracto `locus`;
/// - el número de registros con `RUS` es `counts.microsatellites.vcf_records`.
///
/// Devuelve cuántos registros con `RUS` contrastó y cuántos tractos
/// `retired` toca algún registro sin `RUS` (los retirados por frecuencias
/// absorbidas que suman más de 1 conservan sus SNP en la matriz).
fn judge_fates(out: &Path, rows: &[Row]) -> (usize, usize) {
    let mut repeat_records = 0;
    let mut fused_repeat_records = 0;
    let mut touched_retired = std::collections::BTreeSet::new();
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    for record in &records {
        let fields: Vec<&str> = record.split('\t').collect();
        let (sequence, pos, reference) =
            (fields[0], fields[1].parse::<usize>().unwrap(), fields[3]);
        let last = pos + reference.len() - 1;
        let info = info(record);
        if info.contains_key("SVTYPE") {
            continue;
        }
        if info.contains_key("RUS") {
            repeat_records += 1;
            let rn: usize = info["RN"].iter().map(|n| n.parse().unwrap()).max().unwrap();
            let inside = rows
                .iter()
                .filter(|row| {
                    row.fate == "locus"
                        && row.sequence == sequence
                        && row.start >= pos
                        && row.end <= last
                })
                .count();
            assert_eq!(inside, rn, "{record}");
            fused_repeat_records += u64::from(is_fused(record, rows));
        } else {
            for (index, row) in rows.iter().enumerate() {
                let overlaps = row.sequence == sequence && row.start <= last && pos <= row.end;
                if overlaps {
                    assert_eq!(
                        row.fate, "retired",
                        "a plain record touches {row:?}: {record}"
                    );
                    touched_retired.insert(index);
                }
            }
        }
    }
    assert_eq!(
        repeat_records as u64,
        scenario(out)["counts"]["microsatellites"]["vcf_records"]
            .as_u64()
            .unwrap()
    );
    // Cota: `vcf_fused_records` cuenta también los fundidos sin `RUS`, así
    // que solo puede ser mayor o igual que los fundidos con `RUS`.
    assert!(
        fused_repeat_records <= fused_records(out),
        "{fused_repeat_records}"
    );
    (repeat_records, touched_retired.len())
}

/// **Identidad** (F1-VER-10): sin la clave, todos los ficheros son los de
/// con la clave salvo `microsatellites.tsv` y, en `scenario.json`, la clave
/// `parameters.microsatellites.write_tracts`; con ella, la salida es la
/// misma byte a byte con 1 y con 8 hilos. Con lecturas y haplotipos, para
/// que se vea que la lista no gasta azar. Muere si la lista gasta azar o
/// cambia el orden de algo, o si depende del número de hilos.
#[test]
fn the_list_changes_nothing_else_and_does_not_depend_on_the_threads() {
    let dir = workdir("tract_list_identity");
    let with = PLANTED.replace("size = 5", "size = 3")
        + "[reads]\ncoverage = 2\n[output]\nhaplotypes = true\n";
    let without = with.replace("write_tracts = true\n", "");
    assert_ne!(with, without);
    let run = |name: &str, config: &str, threads: usize| {
        let path = dir.join(format!("{name}.toml"));
        fs::write(&path, format!("seed = \"{SEED}\"\n{config}")).unwrap();
        let out = dir.join(name);
        run_ok(&path, &out, threads);
        tree(&out)
    };
    let mut one = run("with_1", &with, 1);
    assert_eq!(one, run("with_8", &with, 8));
    let mut without = run("without", &without, 2);
    assert!(one.remove(Path::new("microsatellites.tsv")).is_some());
    assert!(one.keys().any(|path| path.starts_with("reads")));
    assert!(one.keys().any(|path| path.starts_with("haplotypes")));
    let mut with_json = take_json(&mut one);
    let without_json = take_json(&mut without);
    assert_eq!(
        with_json["parameters"]["microsatellites"]
            .as_object_mut()
            .unwrap()
            .remove("write_tracts"),
        Some(serde_json::Value::Bool(true))
    );
    assert_eq!(with_json, without_json);
    assert_eq!(one, without);
}

/// Saca `scenario.json` de los ficheros de una salida, ya leído.
fn take_json(files: &mut BTreeMap<PathBuf, Vec<u8>>) -> serde_json::Value {
    serde_json::from_slice(&files.remove(Path::new("scenario.json")).unwrap()).unwrap()
}

/// **Linajes por locus con tractos fijados por lo suministrado** (caso
/// límite 146; decidido por el responsable el 05/12/2026).
/// `counts.microsatellites.slippage_lineages_per_locus` son los linajes del
/// abanico de cada microsatélite que desliza: las copias del escenario. Un
/// tracto que toma sus alelos de genotipos suministrados por copia no tiene
/// abanico y no cuenta. Dos individuos diploides (4 copias) y dos tractos:
/// sin nada suministrado, 4; con un SNP de la forma 2 dentro del primero
/// (que lo fija), sigue siendo 4 (hasta la versión 0.6.0 salía 2: los
/// linajes del único abanico entre los dos loci); con los dos fijados, 0.
/// Muere si el divisor vuelve a ser el número de loci.
#[test]
fn slippage_lineages_per_locus_counts_only_the_loci_that_slip() {
    let dir = workdir("tract_list_lineages");
    let first = flank_ending(300, 31, "AC");
    let between = flank_ending(300, 32, "A");
    let reference = format!(
        "{first}{}{between}{}C{}",
        "AC".repeat(10),
        "A".repeat(12),
        flank(300, 33)
    );
    let inside_first = first.len() + 5; // base 1: una A del (AC)×10
    let inside_second = first.len() + 20 + between.len() + 4;
    assert_eq!(&reference[inside_first - 1..inside_first], "A");
    assert_eq!(&reference[inside_second - 1..inside_second], "A");
    let fasta = format!(">chr1\n{reference}\n");
    let genotypes = |positions: &[usize]| {
        let mut text = format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length={}>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1_1\tP1_2\n",
            reference.len()
        );
        for position in positions {
            text.push_str(&format!(
                "chr1\t{position}\t.\tA\tG\t.\t.\t.\tGT\t0|1\t1|0\n"
            ));
        }
        text
    };
    let population = "[[populations]]\nid = \"P1\"\nsize = 2\n[microsatellites]\n\
                      mean_steps = 1.0\nwrite_tracts = true\n";
    for (name, positions, expected) in [
        ("none_fixed", vec![], 4),
        ("one_fixed", vec![inside_first], 4),
        ("both_fixed", vec![inside_first, inside_second], 0),
    ] {
        let snvs = if positions.is_empty() {
            String::new()
        } else {
            let case = dir.join(name);
            fs::create_dir_all(&case).unwrap();
            fs::write(case.join("phases.vcf"), genotypes(&positions)).unwrap();
            "[snvs]\ngenotypes = \"phases.vcf\"\n".to_owned()
        };
        let out = run_case(&dir, name, &fasta, &snvs, population);
        let rows = rows(&out);
        assert_eq!(rows.len(), 2, "{name}: {rows:?}");
        assert!(rows.iter().all(|row| row.fate == "locus"), "{name}");
        // Cada tracto fijado absorbe su SNP: los absorbidos van en su fila,
        // no en la del otro tracto.
        let per_row: Vec<u64> = rows.iter().map(|row| row.absorbed_sites).collect();
        let expected_rows = match positions.len() {
            0 => vec![0, 0],
            1 => vec![1, 0],
            _ => vec![1, 1],
        };
        assert_eq!(per_row, expected_rows, "{name}");
        assert_counts(&out, &rows);
        let counts = &scenario(&out)["counts"]["microsatellites"];
        assert_eq!(counts["loci"], 2, "{name}");
        assert_eq!(counts["slippage_lineages_per_locus"], expected, "{name}");
    }
}

/// **Retirada por más de 256 alelos dados por copia** (menor de la revisión
/// de la entrega 14). Un `(AC)×60` en 201-320 y 150 diploides cuyas 300
/// copias llevan, en `k` SNP de la forma 2 dentro del tracto, las cifras
/// binarias de su número de copia (módulo `2^k`). Con `k = 9`, las 300
/// copias dan 300 alelos distintos, que no caben en un byte: el tracto se
/// retira (`retired 0`) y los SNP siguen en la matriz. Con `k = 7`, 128
/// alelos: `locus` con los 7 sitios absorbidos. Muere si la retirada de esa
/// rama de `classify` no llega a la lista.
#[test]
fn a_tract_with_more_than_256_supplied_alleles_is_retired_in_the_list() {
    let dir = workdir("tract_list_256");
    let reference = format!(
        "{}{}{}",
        flank_ending(200, 41, "AC"),
        "AC".repeat(60),
        flank(300, 42)
    );
    let fasta = format!(">chr1\n{reference}\n");
    let individuals = 150;
    for (sites, fate, absorbed) in [(9_usize, "retired", 0), (7, "locus", 7)] {
        let name = format!("snps_{sites}");
        let mut vcf = format!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length={}>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
            reference.len()
        );
        for individual in 1..=individuals {
            vcf.push_str(&format!("\tP1_{individual:03}"));
        }
        vcf.push('\n');
        for bit in 0..sites {
            let position = 205 + 10 * bit;
            assert_eq!(&reference[position - 1..position], "A");
            vcf.push_str(&format!("chr1\t{position}\t.\tA\tG\t.\t.\t.\tGT"));
            for individual in 0..individuals {
                let allele = |copy: usize| ((copy % (1 << sites)) >> bit) & 1;
                vcf.push_str(&format!(
                    "\t{}|{}",
                    allele(2 * individual),
                    allele(2 * individual + 1)
                ));
            }
            vcf.push('\n');
        }
        let case = dir.join(&name);
        fs::create_dir_all(&case).unwrap();
        fs::write(case.join("phases.vcf"), vcf).unwrap();
        let out = run_case(
            &dir,
            &name,
            &fasta,
            "[snvs]\ngenotypes = \"phases.vcf\"\n",
            &format!(
                "[[populations]]\nid = \"P1\"\nsize = {individuals}\n[microsatellites]\n\
                 mean_steps = 1.0\nwrite_tracts = true\n"
            ),
        );
        let rows = rows(&out);
        assert_eq!(
            rows,
            vec![row("chr1", 200, 201, 320, "AC", "60", fate, absorbed)],
            "{name}"
        );
        assert_counts(&out, &rows);
    }
}

/// **Un locus compuesto cuenta sus sitios** (menor de la revisión de la
/// entrega 14; F1-VER-10, columna `absorbed_sites`). Un `(AC)×25` en
/// 301-350 y tres SNP con frecuencias que caben en él: dos en la misma base
/// (`311 A>G` y `311 A>T`, un locus compuesto de dos sitios) y otro en la
/// 321. La fila dice 3 sitios absorbidos, no 2 loci. Muere si la rama de
/// los sorteados de `classify` cuenta loci en vez de sitios.
#[test]
fn a_compound_locus_counts_its_sites_in_the_list() {
    let dir = workdir("tract_list_compound");
    let reference = format!(
        "{}{}{}",
        flank_ending(300, 51, "AC"),
        "AC".repeat(25),
        flank(300, 52)
    );
    assert_eq!(&reference[310..311], "A");
    assert_eq!(&reference[320..321], "A");
    let case = dir.join("compound");
    fs::create_dir_all(&case).unwrap();
    fs::write(
        case.join("sites.tsv"),
        format!(
            "{SITES_HEADER}chr1\t311\tA\tG\tP1\t0.3\nchr1\t311\tA\tT\tP1\t0.2\n\
             chr1\t321\tA\tG\tP1\t0.2\n"
        ),
    )
    .unwrap();
    let out = run_case(
        &dir,
        "compound",
        &format!(">chr1\n{reference}\n"),
        "[snvs]\ntsv = \"sites.tsv\"\n",
        "[[populations]]\nid = \"P1\"\nsize = 30\n[microsatellites]\n\
         mean_steps = 0.5\nwrite_tracts = true\n",
    );
    let rows = rows(&out);
    assert_eq!(
        rows,
        vec![row("chr1", 300, 301, 350, "AC", "25", "locus", 3)]
    );
    assert_counts(&out, &rows);
}
