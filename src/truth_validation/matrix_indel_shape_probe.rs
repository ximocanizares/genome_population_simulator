//! **Comprobación previa del paso F2.2.14** del plan de *indels* poblacionales:
//! la verdad v4 representa los *indels* de la matriz **sin cambiar de forma**.
//!
//! # Qué se pregunta
//!
//! DP-IND-02 decidió que un alelo *indel* de la matriz se aplica a cada copia
//! portadora como un **evento por copia**, con un identificador derivado como
//! el de los SNV de la matriz, y que un homocigoto publica **dos** casos
//! *indel*, uno por copia. Antes de escribir la entrega 2 hay que saber si el
//! contrato `truth.jsonl` v4 admite esos eventos tal como está, o si necesita
//! un retoque de forma. Si no los admitiera, el plan manda **parar**.
//!
//! # Cómo se pregunta
//!
//! Se escribe **a mano** —sin pasar por el productor, que todavía no sabe
//! producirlo— la verdad de un individuo diploide de la población `POP_01`
//! con tres filas de la matriz: un SNV en la base 2, una deleción de `GA`
//! anclada en la base 5, que lleva **en las dos copias**, y una inserción de
//! `GG` anclada en la base 11, que lleva solo la copia 0. Cada *indel* es un
//! evento del historial con procedencia `matrix` y su bloque `matrix`
//! (fuente, población y variante), con un identificador de evento derivado
//! como el de los SNV de la matriz. Los *indels* se aplican tras el SNV y en
//! orden decreciente de posición, de modo que sus coordenadas vigentes son
//! las de la referencia. Los cuatro casos (el SNP y tres *indels*) llevan el
//! identificador que el productor calcularía.
//!
//! Ese documento pasa por el **esquema externo** (Python), por los dos
//! lectores de la verdad (completo y por flujo), por el reconstructor
//! semántico —cuyas copias se comparan con las bases calculadas a mano— y por
//! el **juez del conjunto de casos** con las filas de la matriz.
//!
//! # Lo que dice el resultado
//!
//! Todo pasa **con el esquema actual**: la forma de la verdad no cambia. Lo
//! único que cambia en la entrega 2 es lo que DP-IND-02 ya anunciaba: el juez
//! del conjunto de casos **no debe pedir un caso SNP a una fila *indel***. La
//! segunda prueba lo demuestra: si las filas *indel* entraran en los loci SNP
//! de la matriz —que es lo que haría hoy `MatrixCaseLoci::from_matrix` sin
//! distinguirlas—, el juez rechaza el documento por ese motivo exacto.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Cursor;
use std::path::Path;
use std::process::{Command, Stdio};

use serde_json::{Value, json};

use super::{
    MatrixCaseLoci, read_truth_jsonl, reference_content_sha256, validate_and_reconstruct_truth,
    validate_published_truth, validate_truth_jsonl_streaming,
};
use crate::identity::{
    AutomaticIdRequest, IdClass, IdentityRegistry, ReferenceId, SequenceId,
    derive_matrix_variant_id_from_alleles,
};
use crate::randomness::RootSeed;
use crate::reference::{
    DnaSequence, FastaHeader, Reference, ReferenceOrigin, ReferenceSequence, SequenceClass,
};
use crate::truth_projection::case_id;
use crate::truth_schema::{CopyIdentity, TruthAllele};

/// `G A C C T G A A T T C A G G`, índices de base cero.
const BASES: &[u8] = b"GACCTGAATTCAGG";
const POPULATION: &str = "POP_01";
const INDIVIDUAL: &str = "IND_01";
const MATRIX_SOURCE: &str = "MATRIX_DEFAULT";

fn reference() -> Reference {
    let sequence = ReferenceSequence::new(
        SequenceId::parse("chr1", "probe").expect("sequence"),
        FastaHeader::parse(b"chr1").expect("header"),
        SequenceClass::Chromosome,
        &DnaSequence::try_from_bytes(BASES).expect("bases"),
    )
    .expect("reference sequence");
    Reference::new(
        ReferenceId::parse("REF_main", "probe").expect("reference id"),
        ReferenceOrigin::Generated,
        vec![sequence],
    )
    .expect("reference")
}

/// El identificador de variante que la matriz daría a la fila.
fn variant_id(position_1based: u64, reference: &str, alternate: &str) -> String {
    derive_matrix_variant_id_from_alleles(
        &ReferenceId::parse("REF_main", "probe").expect("reference id"),
        &SequenceId::parse("chr1", "probe").expect("sequence"),
        position_1based,
        reference,
        alternate,
    )
    .expect("variant id")
    .as_str()
    .to_owned()
}

/// Un identificador de evento derivado con la misma receta que el de un SNV
/// de la matriz: referencia, individuo, población, variante y fase.
fn matrix_event_id(variant: &str, phase: u8) -> String {
    let key = format!(
        "reference=REF_main;individual={INDIVIDUAL};population={POPULATION};variant={variant};phase={phase}"
    );
    let request = AutomaticIdRequest::new(
        IdClass::Event,
        "f2.3.4-matrix-snp",
        &[("event_key", key.as_str())],
    )
    .expect("request");
    IdentityRegistry::default()
        .derive_event(RootSeed::from_bytes([7; 32]), &request)
        .expect("event id")
        .as_str()
        .to_owned()
}

fn provenance(variant: &str) -> Value {
    json!({
        "kind": "matrix",
        "version": "1",
        "source": {"kind": "matrix", "source_id": MATRIX_SOURCE},
        "matrix": {
            "matrix_source_id": MATRIX_SOURCE,
            "population_id": POPULATION,
            "variant_id": variant,
        },
    })
}

fn copy_identity(copy_index: u8) -> Value {
    json!({"reference_id": "REF_main", "individual_id": INDIVIDUAL, "sequence_id": "chr1", "copy_index": copy_index})
}

fn segment_source(start: u64, end: u64) -> Value {
    json!({
        "source": {"kind": "reference", "source_id": "REF_main"},
        "reference_id": "REF_main",
        "sequence_id": "chr1",
        "start": start,
        "end": end,
        "sequence_length": BASES.len(),
    })
}

fn source_piece(start: u64, end: u64, snps: Value) -> Value {
    json!({"kind": "source", "source": segment_source(start, end), "snps": snps})
}

struct Probe {
    lines: Vec<Value>,
    snv: String,
    deletion: String,
    insertion: String,
}

/// La verdad escrita a mano. Ver el comentario del módulo.
fn probe() -> Probe {
    let reference = reference();
    // Filas de la matriz en forma VCF anclada (base uno).
    let snv = variant_id(2, "A", "T");
    let deletion = variant_id(5, "TGA", "T");
    let insertion = variant_id(11, "C", "CGG");
    let snp_event = matrix_event_id(&snv, 0);
    let deletion_0 = matrix_event_id(&deletion, 0);
    let deletion_1 = matrix_event_id(&deletion, 1);
    let insertion_0 = matrix_event_id(&insertion, 0);
    assert_ne!(
        deletion_0, deletion_1,
        "un evento por copia: cada fase da su identificador"
    );

    let snp = json!({
        "event_id": snp_event, "position": 1, "reference": "A", "alternate": "T",
        "provenance": provenance(&snv),
    });
    let header = json!({
        "record_type": "header", "document_kind": "gps_truth", "schema_version": "4",
        "execution_id": "RUN_01", "reference_id": "REF_main",
        "reference_content_sha256": reference_content_sha256(&reference).expect("digest"),
        "coordinate_convention": "zero_based_half_open_v1",
        "counts": {"copies": 2, "genotypes": 4},
        "source_digests": [
            {"source": {"kind": "reference", "source_id": "REF_main"}, "sha256": "a".repeat(64)},
            {"source": {"kind": "matrix", "source_id": MATRIX_SOURCE}, "sha256": "c".repeat(64)},
        ],
        "group_digests": [
            {"source": {"kind": "matrix", "source_id": POPULATION}, "sha256": "e".repeat(64)},
        ],
    });
    let origin = format!("initial_population:{POPULATION}");
    let sources = json!([
        {"kind": "reference", "source_id": "REF_main"},
        {"kind": "matrix", "source_id": MATRIX_SOURCE},
    ]);
    // Copia 0: SNV, inserción en 11 y deleción de [5, 7), en ese orden.
    let copy_0 = json!({
        "record_type": "haplotype_copy", "identity": copy_identity(0), "phase": 0,
        "provenance": {"origin": origin, "sources": sources},
        "segments": [{"source": segment_source(0, 14), "modifications": [
            {"kind": "snp", "event_id": snp_event, "position": 1, "reference": "A", "alternate": "T",
             "provenance": provenance(&snv)},
        ]}],
        "current_pieces": [
            source_piece(0, 5, json!([snp])),
            source_piece(7, 11, json!([])),
            {"kind": "inserted", "bases": "GG", "provenance": provenance(&insertion)},
            source_piece(11, 14, json!([])),
        ],
        "history": [
            {"kind": "snp", "event_id": snp_event, "position": 1, "provenance": provenance(&snv)},
            {"kind": "insertion", "event_id": insertion_0, "point": 11, "bases": "GG",
             "provenance": provenance(&insertion)},
            {"kind": "deletion", "event_id": deletion_0, "start": 5, "end": 7,
             "provenance": provenance(&deletion)},
        ],
    });
    // Copia 1: solo la deleción, que la hace homocigota.
    let copy_1 = json!({
        "record_type": "haplotype_copy", "identity": copy_identity(1), "phase": 1,
        "provenance": {"origin": origin, "sources": sources},
        "segments": [{"source": segment_source(0, 14), "modifications": []}],
        "current_pieces": [source_piece(0, 5, json!([])), source_piece(7, 14, json!([]))],
        "history": [
            {"kind": "deletion", "event_id": deletion_1, "start": 5, "end": 7,
             "provenance": provenance(&deletion)},
        ],
    });
    let genotype = |locus: (u64, u64),
                    alleles: Value,
                    typed: [TruthAllele; 2],
                    carriers: [usize; 2]| {
        let mut dosages = [0_u8; 2];
        for carrier in carriers {
            dosages[carrier] += 1;
        }
        json!({
            "record_type": "genotype",
            "case_id": case_id(POPULATION, INDIVIDUAL, "chr1", locus.0 + 1, &typed),
            "reference_id": "REF_main", "individual_id": INDIVIDUAL, "case_kind": if matches!(typed[1], TruthAllele::Snp { .. }) { "snp" } else { "indel" },
            "locus": {"sequence_id": "chr1", "start": locus.0, "end": locus.1},
            "alleles": alleles,
            "allele_dosages": dosages,
            "carriers": [
                {"allele_index": carriers[0], "copy": copy_identity(0)},
                {"allele_index": carriers[1], "copy": copy_identity(1)},
            ],
        })
    };
    let deletion_allele = |event: &str| {
        (
            json!({"kind": "deletion", "event_id": event, "start": 5, "end": 7,
                   "source_event": {"kind": "deletion", "event_id": event, "start": 5, "end": 7},
                   "piece_links": []}),
            TruthAllele::Deletion {
                event_id: event.to_owned(),
                start: 5,
                end: 7,
                source_event: crate::truth_schema::TruthStructuralEvent::Deletion {
                    event_id: event.to_owned(),
                    start: 5,
                    end: 7,
                },
                piece_links: Vec::new(),
            },
        )
    };
    let snp_case = genotype(
        (1, 2),
        json!([{"kind": "reference"}, {"kind": "snp", "base": "T"}]),
        [
            TruthAllele::Reference,
            TruthAllele::Snp {
                base: "T".to_owned(),
            },
        ],
        [1, 0],
    );
    let (wire_0, typed_0) = deletion_allele(&deletion_0);
    let deletion_case_0 = genotype(
        (5, 7),
        json!([{"kind": "reference"}, wire_0]),
        [TruthAllele::Reference, typed_0],
        [1, 0],
    );
    let (wire_1, typed_1) = deletion_allele(&deletion_1);
    let deletion_case_1 = genotype(
        (5, 7),
        json!([{"kind": "reference"}, wire_1]),
        [TruthAllele::Reference, typed_1],
        [0, 1],
    );
    // El trozo insertado ocupa las vigentes [9, 11) de la copia 0: 5 bases de
    // [0, 5) y 4 de [7, 11) delante.
    let insertion_case = genotype(
        (11, 11),
        json!([{"kind": "reference"}, {
            "kind": "insertion", "event_id": insertion_0, "bases": "GG",
            "source_event": {"kind": "insertion", "event_id": insertion_0, "point": 11, "bases": "GG"},
            "piece_links": [{"piece_index": 2, "start": 9, "end": 11}],
        }]),
        [
            TruthAllele::Reference,
            TruthAllele::Insertion {
                event_id: insertion_0.clone(),
                bases: "GG".to_owned(),
                source_event: crate::truth_schema::TruthStructuralEvent::Insertion {
                    event_id: insertion_0.clone(),
                    point: 11,
                    bases: "GG".to_owned(),
                },
                piece_links: Vec::new(),
            },
        ],
        [1, 0],
    );
    let mut genotypes = vec![snp_case, deletion_case_0, deletion_case_1, insertion_case];
    genotypes.sort_by_key(|line| {
        (
            line["locus"]["start"].as_u64(),
            line["locus"]["end"].as_u64(),
            line["case_id"].as_str().map(str::to_owned),
        )
    });
    let mut lines = vec![header, copy_0, copy_1];
    lines.extend(genotypes);
    Probe {
        lines,
        snv,
        deletion,
        insertion,
    }
}

fn jsonl(lines: &[Value]) -> String {
    lines
        .iter()
        .map(|line| serde_json::to_string(line).expect("JSON"))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n"
}

/// Los loci SNP de la matriz por población, como los construye
/// `MatrixCaseLoci::from_matrix`: posición de base cero y alternativos.
fn case_loci(rows: &[(u64, &str)]) -> MatrixCaseLoci {
    let mut loci = BTreeMap::<(String, u64), BTreeSet<String>>::new();
    for (position_1based, alternate) in rows {
        loci.entry(("chr1".to_owned(), position_1based - 1))
            .or_default()
            .insert((*alternate).to_owned());
    }
    let mut case_loci = MatrixCaseLoci::default();
    case_loci
        .loci_by_population
        .insert(POPULATION.to_owned(), loci);
    case_loci.add_populations([(INDIVIDUAL, POPULATION)]);
    case_loci
}

fn external_schema_accepts(line: &Value) -> bool {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let instance = std::env::temp_dir().join(format!(
        "gps-matrix-indel-probe-{}-{}.json",
        std::process::id(),
        line["record_type"].as_str().unwrap_or("record")
    ));
    std::fs::write(&instance, serde_json::to_string(line).expect("JSON")).expect("instance");
    let status = Command::new("python3")
        .arg(root.join("tests/external_jsonschema_validator.py"))
        .arg(root.join("schemas/truth-v4.schema.json"))
        .arg(&instance)
        .stderr(Stdio::null())
        .status()
        .expect("external JSON Schema validator starts");
    std::fs::remove_file(&instance).ok();
    status.success()
}

/// La verdad v4, **sin cambiar de forma**, admite los *indels* de la matriz
/// como eventos por copia con procedencia de matriz, y un homocigoto con dos
/// casos. La pasan el esquema externo, los dos lectores, el reconstructor y
/// el juez del conjunto de casos con la matriz (sin pedir caso SNP a las
/// filas *indel*). Las bases reconstruidas se comparan con las calculadas a
/// mano: no se acepta solo porque los jueces callen.
#[test]
fn truth_v4_represents_matrix_indels_without_changing_its_shape() {
    let probe = probe();
    for line in &probe.lines {
        assert!(
            external_schema_accepts(line),
            "the external truth-v4 schema rejects: {line}"
        );
    }
    let text = jsonl(&probe.lines);
    let reference = reference();
    let document = read_truth_jsonl(&mut Cursor::new(text.clone())).expect("reader accepts");
    validate_published_truth(&document, &reference, &case_loci(&[(2, "T")]))
        .expect("the case-set judge accepts with the SNV row only");
    let reconstructed =
        validate_and_reconstruct_truth(document, &reference).expect("reconstructor accepts");
    validate_truth_jsonl_streaming(&mut Cursor::new(text), &reference, |_, _| {})
        .expect("streaming reader accepts");
    // Copia 0: T en la base 1, sin `GA` (5 y 6), `GG` tras la base 10.
    // Copia 1: sin `GA`.
    let copy = |index: u8| {
        reconstructed
            .copies
            .iter()
            .find(|(identity, _)| identity_index(identity) == index)
            .map(|(_, bases)| String::from_utf8(bases.clone()).expect("ASCII"))
            .expect("copy")
    };
    assert_eq!(copy(0), "GTCCTATTCGGAGG");
    assert_eq!(copy(1), "GACCTATTCAGG");
    // Los tres identificadores de variante son distintos y el del SNV es el
    // que daba la derivación de una base.
    assert_eq!(
        probe.snv,
        crate::identity::derive_matrix_variant_id(
            &ReferenceId::parse("REF_main", "probe").expect("id"),
            &SequenceId::parse("chr1", "probe").expect("id"),
            2,
            b'A',
            b'T',
        )
        .expect("id")
        .as_str()
    );
    assert_ne!(probe.deletion, probe.insertion);
}

/// Control: si las filas *indel* entraran como loci SNP de la matriz, el
/// juez del conjunto de casos pediría para ellas un caso SNP que no existe.
/// Es el único juez que DP-IND-02 anunciaba que cambia, y la prueba anterior
/// pasa porque los loci de la matriz llevan solo la fila SNV.
#[test]
fn the_case_set_judge_would_demand_a_snp_case_for_an_indel_row() {
    let probe = probe();
    let reference = reference();
    let document = read_truth_jsonl(&mut Cursor::new(jsonl(&probe.lines))).expect("reader accepts");
    let error = validate_published_truth(
        &document,
        &reference,
        &case_loci(&[(2, "T"), (5, "T"), (11, "CGG")]),
    )
    .expect_err("an indel row treated as an SNP row demands an SNP case");
    assert!(
        format!("{error:?}").contains("una fila de la matriz no tiene el caso del individuo"),
        "{error:?}"
    );
}

fn identity_index(identity: &CopyIdentity) -> u8 {
    identity.copy_index
}

/// Y con los loci que construye el propio `MatrixCaseLoci::from_matrix` desde
/// la matriz **preparada** con esas tres filas: salta las filas *indel* y el
/// juez del conjunto de casos acepta el documento. Sin ese salto, el juez
/// pediría un caso SNP en las bases 5 y 11, como en la prueba anterior.
#[test]
fn the_case_loci_of_a_prepared_matrix_skip_its_indel_rows() {
    let probe = probe();
    let reference = reference();
    let table = crate::population_snvs::parse_supplied_tsv(
        b"contig\tposition\tref\talt\tpopulation_id\talt_af\n\
          chr1\t2\tA\tT\tPOP_01\t0.5\n\
          chr1\t5\tTGA\tT\tPOP_01\t0.5\n\
          chr1\t11\tC\tCGG\tPOP_01\t0.5\n",
    )
    .expect("table");
    let matrix = crate::population_snvs::prepare_population_snvs_from_reference(
        &table, &reference, 1e-9, false,
    )
    .expect("the three rows are valid");
    let variants = matrix
        .rows()
        .iter()
        .map(|row| row.variant_id().as_str().to_owned())
        .collect::<BTreeSet<_>>();
    assert_eq!(
        variants,
        BTreeSet::from([
            probe.snv.clone(),
            probe.deletion.clone(),
            probe.insertion.clone()
        ]),
        "the matrix rows are the variants the truth names"
    );
    let document = read_truth_jsonl(&mut Cursor::new(jsonl(&probe.lines))).expect("reader accepts");
    validate_published_truth(
        &document,
        &reference,
        &MatrixCaseLoci::from_matrix(&matrix, [(INDIVIDUAL, POPULATION)]),
    )
    .expect("the case loci of the matrix ask no SNP case of its indel rows");
}
