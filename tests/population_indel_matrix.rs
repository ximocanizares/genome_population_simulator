//! **Entrega 1 del plan de *indels* poblacionales**: la matriz admite filas
//! *indel* (pasos F2.2.15 a F2.2.19 de
//! `design/plan-implementacion-indels-poblacionales-0.1.md`).
//!
//! # Qué se comprueba, por pasos
//!
//! - **F2.2.15, el analizador.** Una fila *indel* en forma VCF anclada y
//!   normalizada se prepara; cada forma que la norma rechaza (alelo complejo,
//!   ancla que no coincide, `N`, `ref` distinto de la referencia, longitud en
//!   el umbral, bordes, sin normalizar) se rechaza con **su** error, y el de la
//!   fila sin normalizar **muestra su forma normalizada**, calculada aquí a
//!   mano.
//! - **F2.2.16, el locus compuesto.** Un fixture **saturado** tiene a la vez un
//!   SNV dentro de una deleción, una inserción en el ancla de la deleción, una
//!   cadena de tres filas que solo se unen por transitividad, dos filas
//!   **adyacentes sin base común** —cada una con 0,6, de modo que si se
//!   unieran su suma pasaría de 1— y una fila nula en todas las poblaciones
//!   que **no une** dos SNV activos (también con 0,6 cada uno). Las cotas de
//!   10 000 genotipos y 255 alternativos, en sus dos lados.
//! - **F2.2.17, el JSON y la reutilización.** Una matriz con *indels* preparada
//!   en una ejecución sin individuos se reutiliza en otra con los mismos
//!   bytes; un par con una fila *indel* sin normalizar, o con la auditoría de
//!   un locus compuesto partida en dos grupos, se rechaza al reutilizar.
//! - **F2.2.18, la regla única de tocar.** La deleción de una unidad de un
//!   `(CA)10` detectado, anclada en la base anterior al tracto, lo retira; la
//!   misma fila frente a un **declarado** se rechaza con el mismo diagnóstico
//!   con dos semillas; la inserción de una unidad anclada en esa base también
//!   toca; un SNV en esa base no toca y no retira nada.
//! - **F2.2.19, los eventos directos.** Una inserción o una deleción escrita a
//!   mano en una secuencia con una fila *indel* se rechaza con dos semillas; en
//!   otra secuencia se admite. Un cambio de base escrito a mano dentro del
//!   `REF` de un locus compuesto con *indel* se rechaza; fuera, se admite.
//! - **El estado intermedio** (hasta la entrega 2). Una ejecución con filas
//!   *indel* y con individuos se rechazaba antes de sortear. *La entrega 2
//!   (03/11/2026) retiró ese rechazo y su prueba; la aplicación de los indels a
//!   las copias la prueba `tests/population_indel_genotypes.rs`.*
//!
//! Las referencias se escriben aquí, base a base donde importa, y los valores
//! esperados (formas normalizadas, tramos, grupos, recuentos de genotipos)
//! están **calculados a mano** en los comentarios: no se leen del programa.
//!
//! # Qué discrimina, comprobado el 3 de noviembre de 2026
//!
//! Mutando una copia del árbol fuera de git, con su propio directorio de
//! compilación y la copia de seguridad fuera de la copia; cada fichero vuelve
//! a su SHA-256 de antes al restaurarlo. `population_snvs.rs` era
//! `c5eb7d49…4c8a`, `execution.rs` `a9fbed86…842e`,
//! `repeat_catalog_validation.rs` `e7e4e2b4…a6f2` y `results.rs`
//! `d6159e9e…5ff0`:
//!
//! - **Agrupar sin transitividad** (el tramo no crece al unir;
//!   `e960f1dc…face`) y **unir filas adyacentes** (`834cbe5f…5784`): mueren el
//!   fixture saturado y los grupos de su auditoría.
//! - **Dejar que una fila nula una loci** (`08bb7bf0…c08d`): mueren los mismos
//!   dos.
//! - **Clasificar por la posición de la fila** (`c9d7dd7f…6502`): mueren la
//!   regla en sus bordes, la retirada del detectado, el rechazo del declarado y
//!   el cruce con el juez del catálogo.
//! - **Contar como tocar la base anterior para un SNV** (`232aa91c…7bfb`):
//!   mueren la regla en sus bordes y la retirada (el SNV en 800 retiraba).
//! - **Mirar solo las anclas desde el inicio del tracto**, sin el alcance de
//!   las deleciones (`81fd9e95…feb5`): muere la regla en sus bordes (la
//!   deleción de 10 anclada en 91).
//! - **Admitir `N`** (`d4352f30…fbfc`), **el umbral desplazado una base**
//!   (`98ff03da…a4a4`), **el borde desplazado una base** (`1b297bc7…0b4e`) y
//!   **no exigir la forma normalizada** (`67d06623…3c35`): mueren, cada una, la
//!   prueba de su rechazo (la última, también el diagnóstico y el TSV
//!   reutilizado con una fila sin normalizar).
//! - **Contar los genotipos sin la referencia** (`15b24090…ff65`) y **la cota de
//!   255 inclusiva** (`77702078…7e1e`): mueren las cotas en sus dos lados (la
//!   primera, también la de la ejecución).
//! - **Quitar la comprobación de que cada grupo es su locus compuesto**
//!   (`55146696…70d6`): muere el par reutilizado con el locus partido.
//! - **Quitar el rechazo de la inserción o deleción escrita a mano**
//!   (`d8239a14…d5dc`) y **desplazar una base el tramo del cambio de base
//!   escrito a mano** (`229e2349…226d`): mueren sus dos pruebas.
//! - **Quitar el rechazo del estado intermedio** (`40a45072…5e81`): mueren el
//!   rechazo con individuos y la cota de la ejecución.
//! - **Correr una base la inserción en la transcripción del juez del
//!   catálogo** (`ad13514f…b955`): muere el cruce con la regla del productor.
//! - **Dejar pasar en el juez de la auditoría publicada un alelo sin forma de
//!   fila** (`25301eea…b871`): mueren las dos pruebas de esa auditoría en
//!   `tests/results_population_snvs_guards.rs`.
//! - **Ignorar la posición propia de un valor al restaurar la auditoría**
//!   (`a86ed826…d99b`) y **no escribirla nunca** (`b8b58c25…74c6`): mueren la
//!   reutilización y el par con el locus partido (la segunda, también los
//!   grupos de la auditoría).
//! - **Mostrar la forma escrita en vez de la normalizada en el diagnóstico**
//!   (`d33734fb…1679`): mueren el diagnóstico y el TSV reutilizado.
//! - **Juzgar la cota con ploidía 1** (`ef68cd65…8153`): muere la cota de la
//!   ejecución.
//! - **Nombrar la retirada por un *indel* con el verbo de un SNV**
//!   (`src/application.rs`, `a1e4fdb3…7e25` → `14d3748c…4368`): muere la
//!   retirada; la huella del escenario 8 (`tests/indel_baseline_frozen_identity.rs`,
//!   un SNV dentro de un tracto) **sobrevive**, que es lo que tiene que pasar.
//! - **Dejar entrar las filas *indel* en los loci SNP de la verdad**
//!   (`src/truth_validation.rs`, `6cd6523f…e0f7` → `a30d0013…5c92`): muere
//!   `the_case_loci_of_a_prepared_matrix_skip_its_indel_rows`.
//!
//! **Lo que no discrimina ninguna prueba de esta entrega, y por qué:**
//! proyectar las filas *indel* en los casos SNP de la verdad
//! (`src/truth_projection.rs`, `3e81c7dd…5782` → `ae0786ed…5131`) y la
//! reconstrucción de una retirada por *indel* en el juez de los recursos
//! publicados (`src/results.rs`) **no los alcanza nada**: ninguna ejecución de
//! esta entrega sortea individuos con *indels* ni publica una retirada por un
//! *indel* (los detectados sin copias se descartan, y con individuos la matriz
//! con *indels* se rechaza antes). El juez del catálogo frente a una retirada
//! por *indel* sí se juzga, con el paquete alterado a mano, en
//! `tests/repeat_catalog_validation.rs`.
//!
//! # Segunda ronda, tras la revisión adversarial (3 de noviembre de 2026)
//!
//! Seis mutaciones que la batería dejaba vivas, ahora muertas (huellas en el
//! informe de la ronda): comparar el ancla con la **primera** base borrada o
//! insertada en vez de con la última (mueren
//! `multi_base_indels_are_judged_by_their_last_changed_base` y otras),
//! rechazar el cambio de base escrito a mano en cualquier locus de una
//! secuencia con *indels* (muere el caso de la base 300), tratar como activas
//! las filas nulas en el juez de la reutilización (muere
//! `the_saturated_fixture_is_published_and_reused`), juzgar por posición la
//! retirada por *indel* en el juez del catálogo y quitar el filtro de A/C/G/T
//! del `ref` propio en el juez de la auditoría publicada.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use genome_population_simulator::application::load_and_validate_config;
use genome_population_simulator::diagnostics::Diagnostic;
use genome_population_simulator::execution::{
    ExecutionAuthorizations, execute_validated_config,
    preflight_validated_config_with_authorizations,
};
use genome_population_simulator::identity::{
    ReferenceId, SequenceId, derive_matrix_variant_id, derive_matrix_variant_id_from_alleles,
};
use genome_population_simulator::population_snvs::{
    CatalogVariant, MatrixVariantKind, PopulationSnvsPreparationError, PreparedPopulationSnvs,
    canonical_tsv_bytes, enumerated_genotypes, parse_supplied_tsv,
    prepare_population_snvs_from_reference, validate_reusable_population_snvs_bytes,
    variants_touching_tracts,
};
use genome_population_simulator::reference::{
    DnaSequence, FastaHeader, Reference, ReferenceOrigin, ReferenceSequence, SequenceClass,
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

static NONCE: AtomicU64 = AtomicU64::new(0);
const SEED_A: &str = "1111111111111111111111111111111111111111111111111111111111111111";
const SEED_B: &str = "2222222222222222222222222222222222222222222222222222222222222222";
const TOLERANCE: f64 = 1e-9;
const SLIPPAGE: &str = "[reference.repeat_detection]\n\n\
     [reference.repeat_detection.slippage]\nmodel = \"stepwise\"\nmean_events = 1.0\n\n";

// ---------------------------------------------------------------------------
// Referencias y preparación en memoria.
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

/// Escribe `text` desde la base `position` (base uno).
fn set(bases: &mut [u8], position: usize, text: &str) {
    bases[position - 1..position - 1 + text.len()].copy_from_slice(text.as_bytes());
}

fn reference(sequences: &[(&str, Vec<u8>)]) -> Reference {
    Reference::new(
        ReferenceId::parse("ref-main", "indel matrix test").expect("reference id"),
        ReferenceOrigin::Generated,
        sequences
            .iter()
            .map(|(id, bases)| {
                ReferenceSequence::new(
                    SequenceId::parse(*id, "indel matrix test").expect("sequence id"),
                    FastaHeader::parse(id.as_bytes()).expect("header"),
                    SequenceClass::Chromosome,
                    &DnaSequence::try_from_bytes(bases).expect("bases"),
                )
                .expect("sequence")
            })
            .collect(),
    )
    .expect("reference")
}

/// Prepara una matriz suministrada: cada fila es `contig pos ref alt pop af`.
fn prepare(
    reference: &Reference,
    rows: &[&str],
) -> Result<PreparedPopulationSnvs, PopulationSnvsPreparationError> {
    let mut text = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
    for row in rows {
        text.push_str(&row.replace(' ', "\t"));
        text.push('\n');
    }
    let table = parse_supplied_tsv(text.as_bytes()).expect("supplied TSV");
    prepare_population_snvs_from_reference(&table, reference, TOLERANCE, false)
}

/// `chr1`, de 80 bases, con los contextos de las pruebas del analizador.
fn grammar_reference() -> Reference {
    let mut chr1 = background(0x1357_9BDF_2468_ACE0, 80);
    // 1-4: AAAC. Una deleción de una A anclada en la base 2 se alinearía a la
    // izquierda hasta empezar en la base 1, sin ancla delante.
    set(&mut chr1, 1, "AAAC");
    // 5-8: TGAC. `5 TGA>T` borra GA tras el ancla T: T ≠ A, alineada.
    set(&mut chr1, 5, "TGAC");
    // 9-14: TCAAAG. `12 AA>A` (ancla A = última borrada A) se desplaza a
    // `11` y después a `10 CA>C`; `12 A>AA` se desplaza igual a `10 C>CA`.
    set(&mut chr1, 9, "TCAAAG");
    // 20-21: GC. `20 G>GTT`: la última insertada T ≠ G, alineada.
    set(&mut chr1, 20, "GC");
    // 77-80: AGTC. `77 AGT>A` deja la C detrás; `78 GTC>G` borraría la
    // última base; `80 C>CA` insertaría tras la última; `79 T>TG` cabe.
    set(&mut chr1, 77, "AGTC");
    reference(&[("chr1", chr1)])
}

fn kind_of(prepared: &PreparedPopulationSnvs, position: u64, alternate: &str) -> MatrixVariantKind {
    prepared
        .rows()
        .iter()
        .find(|row| row.position_1based() == position && row.alternate() == alternate)
        .expect("row")
        .kind()
}

// ---------------------------------------------------------------------------
// F2.2.15. Analizador y preparación de filas *indel*.
// ---------------------------------------------------------------------------

/// Una deleción y una inserción ancladas y normalizadas se preparan, con su
/// clase, su identificador de variante derivado de las cadenas y el orden
/// canónico por bytes; el SNV conserva el identificador de siempre.
#[test]
fn anchored_normalized_indel_rows_are_prepared_with_their_kind_and_identity() {
    let reference = grammar_reference();
    let prepared = prepare(
        &reference,
        &[
            "chr1 20 G GTT P1 0.2",
            "chr1 5 TGA T P1 0.1",
            "chr1 5 T C P1 0.3",
            "chr1 77 AGT A P1 0.1",
            "chr1 79 T TG P1 0.1",
        ],
    )
    .expect("valid indel rows");
    assert_eq!(kind_of(&prepared, 5, "T"), MatrixVariantKind::Deletion);
    assert_eq!(kind_of(&prepared, 5, "C"), MatrixVariantKind::Snv);
    assert_eq!(kind_of(&prepared, 20, "GTT"), MatrixVariantKind::Insertion);
    let id = |position, reference: &str, alternate: &str| {
        derive_matrix_variant_id_from_alleles(
            &ReferenceId::parse("ref-main", "test").expect("id"),
            &SequenceId::parse("chr1", "test").expect("id"),
            position,
            reference,
            alternate,
        )
        .expect("variant id")
    };
    for row in prepared.rows() {
        assert_eq!(
            row.variant_id(),
            &id(row.position_1based(), row.reference(), row.alternate())
        );
    }
    // Un SNV escrito como dos cadenas de una base conserva su identificador.
    assert_eq!(
        id(5, "T", "C"),
        derive_matrix_variant_id(
            &ReferenceId::parse("ref-main", "test").expect("id"),
            &SequenceId::parse("chr1", "test").expect("id"),
            5,
            b'T',
            b'C',
        )
        .expect("variant id")
    );
    // Orden canónico: posición, y `ref` y `alt` como cadenas byte a byte. En
    // la 5, `T` va antes que `TGA`.
    let tsv = String::from_utf8(canonical_tsv_bytes(&prepared)).expect("UTF-8");
    let order = tsv
        .lines()
        .skip(1)
        .map(|line| {
            let fields = line.split('\t').collect::<Vec<_>>();
            format!("{} {}>{}", fields[2], fields[3], fields[4])
        })
        .collect::<Vec<_>>();
    assert_eq!(
        order,
        ["5 T>C", "5 TGA>T", "20 G>GTT", "77 AGT>A", "79 T>TG"]
    );
}

/// Cada forma que REQ-IND-60 rechaza, con **su** error y no otro.
#[test]
fn each_unsupported_or_invalid_indel_row_is_rejected_for_its_own_reason() {
    let reference = grammar_reference();
    let invalid =
        |field: &'static str, value: &str| PopulationSnvsPreparationError::InvalidAllele {
            row_index: 0,
            field,
            value: value.to_owned(),
        };
    let unsupported =
        |reference: &str, alternate: &str| PopulationSnvsPreparationError::UnsupportedAlleleShape {
            row_index: 0,
            reference: reference.to_owned(),
            alternate: alternate.to_owned(),
        };
    let cases: Vec<(&str, &str, PopulationSnvsPreparationError)> = vec![
        // Sustitución de dos bases (MNP): ni SNV ni indel puro.
        ("an MNP", "chr1 5 TG CA P1 0.1", unsupported("TG", "CA")),
        // Complejo: dos bases por tres.
        (
            "a complex allele",
            "chr1 5 TG CAT P1 0.1",
            unsupported("TG", "CAT"),
        ),
        // Inserción cuyo `alt` no empieza por el ancla.
        (
            "an insertion without its anchor",
            "chr1 5 T GT P1 0.1",
            unsupported("T", "GT"),
        ),
        // Deleción cuyo `alt` no es el ancla.
        (
            "a deletion without its anchor",
            "chr1 5 TGA G P1 0.1",
            unsupported("TGA", "G"),
        ),
        // `N` dentro de una deleción: REQ-IND-58 lo tolera, la matriz no.
        ("N in ref", "chr1 5 TN T P1 0.1", invalid("ref", "TN")),
        ("N in alt", "chr1 5 T TN P1 0.1", invalid("alt", "TN")),
        ("lowercase", "chr1 5 tga t P1 0.1", invalid("ref", "tga")),
        (
            "ref is not the reference",
            "chr1 5 TGG T P1 0.1",
            PopulationSnvsPreparationError::ReferenceMismatch {
                row_index: 0,
                contig: "chr1".to_owned(),
                position: 5,
                expected: "TGA".to_owned(),
                found: "TGG".to_owned(),
            },
        ),
        (
            "ref runs past the sequence",
            "chr1 79 TCA T P1 0.1",
            PopulationSnvsPreparationError::ReferenceMismatch {
                row_index: 0,
                contig: "chr1".to_owned(),
                position: 79,
                expected: "?".to_owned(),
                found: "TCA".to_owned(),
            },
        ),
        (
            "a deletion that removes the last base",
            "chr1 78 GTC G P1 0.1",
            PopulationSnvsPreparationError::IndelAtSequenceEdge {
                row_index: 0,
                contig: "chr1".to_owned(),
                position: 78,
                sequence_length: 80,
            },
        ),
        (
            "an insertion after the last base",
            "chr1 80 C CA P1 0.1",
            PopulationSnvsPreparationError::IndelAtSequenceEdge {
                row_index: 0,
                contig: "chr1".to_owned(),
                position: 80,
                sequence_length: 80,
            },
        ),
        // Ancla A = última borrada A: se desplaza dos veces hasta `10 CA>C`.
        (
            "a deletion not left-aligned",
            "chr1 12 AA A P1 0.1",
            PopulationSnvsPreparationError::NotNormalized {
                row_index: 0,
                contig: "chr1".to_owned(),
                position: 12,
                reference: "AA".to_owned(),
                alternate: "A".to_owned(),
                normalized: Some(Box::new((10, "CA".to_owned(), "C".to_owned()))),
            },
        ),
        // Última insertada A = ancla A: se desplaza hasta `10 C>CA`.
        (
            "an insertion not left-aligned",
            "chr1 12 A AA P1 0.1",
            PopulationSnvsPreparationError::NotNormalized {
                row_index: 0,
                contig: "chr1".to_owned(),
                position: 12,
                reference: "A".to_owned(),
                alternate: "AA".to_owned(),
                normalized: Some(Box::new((10, "C".to_owned(), "CA".to_owned()))),
            },
        ),
        // `2 AA>A` se alinearía hasta borrar la base 1, sin ancla delante.
        (
            "a deletion whose aligned form has no anchor",
            "chr1 2 AA A P1 0.1",
            PopulationSnvsPreparationError::NotNormalized {
                row_index: 0,
                contig: "chr1".to_owned(),
                position: 2,
                reference: "AA".to_owned(),
                alternate: "A".to_owned(),
                normalized: None,
            },
        ),
    ];
    for (name, row, expected) in cases {
        assert_eq!(prepare(&reference, &[row]), Err(expected), "{name}");
    }
}

/// El diagnóstico de una fila sin normalizar **muestra su forma normalizada**
/// y la línea del TSV, para que el usuario la corrija.
#[test]
fn the_diagnostic_of_a_row_not_normalized_shows_its_normalized_form() {
    let reference = grammar_reference();
    let error = prepare(&reference, &["chr1 5 T C P1 0.1", "chr1 12 AA A P1 0.1"])
        .expect_err("not normalized");
    let text = error.to_string();
    assert!(text.contains("la línea 3 de la matriz"), "{text}");
    assert!(text.contains("chr1:12 AA>A"), "{text}");
    assert!(
        text.contains("su forma normalizada es chr1:10 CA>C"),
        "{text}"
    );
    let error = prepare(&reference, &["chr1 2 AA A P1 0.1"]).expect_err("no anchor");
    assert!(
        error
            .to_string()
            .contains("empezaría en la primera base de chr1"),
        "{error}"
    );
}

/// **Deleciones e inserciones de varias bases**, que es donde la primera y la
/// última base borrada o insertada dejan de coincidir. Dentro del `(CA)10` de
/// 801-820 (con G en 800 y en 821), quitar o poner una `CA` entera escrita en
/// cualquier punto del tracto se alinea hasta la base 800, fuera de él: es el
/// caso que motiva DTC-105. Y dos filas ya normalizadas cuya **primera** base
/// borrada o insertada es igual al ancla, aunque la última no lo sea: si el
/// criterio mirara la primera en vez de la última, las rechazaría.
#[test]
fn multi_base_indels_are_judged_by_their_last_changed_base() {
    let sequences = planted_sequences();
    let reference = reference(&sequences);
    let normalized = |row: &str| match prepare(&reference, &[row]) {
        Err(PopulationSnvsPreparationError::NotNormalized {
            normalized: Some(form),
            ..
        }) => Some(*form),
        other => panic!("{row}: {other:?}"),
    };
    // Ancla A y última borrada A; la primera borrada, C, es distinta.
    for row in [
        "chr1 802 ACA A P1 0.1",
        "chr1 810 ACA A P1 0.1",
        "chr1 801 CAC C P1 0.1",
    ] {
        assert_eq!(
            normalized(row),
            Some((800, "GCA".to_owned(), "G".to_owned())),
            "{row}"
        );
    }
    // Ancla A y última insertada A; la primera insertada, C, es distinta.
    for row in ["chr1 802 A ACA P1 0.1", "chr1 819 C CAC P1 0.1"] {
        assert_eq!(
            normalized(row),
            Some((800, "G".to_owned(), "GCA".to_owned())),
            "{row}"
        );
    }
    // Con tres bases insertadas, el giro de la secuencia al desplazar el ancla
    // se distingue: `802 A>ACAA` sube a `801 C>CACA` (G C A [CAA] C A = G C
    // [ACA] A C A); girada al revés llegaría a la 800.
    assert_eq!(
        normalized("chr1 802 A ACAA P1 0.1"),
        Some((801, "C".to_owned(), "CACA".to_owned()))
    );
    // `chr1` de la gramática: 9-14 = TCAAAG y 20-21 = GC. `12 AAG>A` borra AG
    // tras el ancla A (primera borrada A, última G); `20 G>GGT` inserta GT
    // tras el ancla G (primera insertada G, última T). Las dos están alineadas.
    let grammar = grammar_reference();
    prepare(&grammar, &["chr1 12 AAG A P1 0.1"]).expect("AAG>A is left-aligned");
    prepare(&grammar, &["chr1 20 G GGT P1 0.1"]).expect("G>GGT is left-aligned");
}

/// La secuencia nueva de una fila mide de 1 a umbral − 1 (49): la de 49 se
/// admite y la de 50 se rechaza, para inserciones y para deleciones.
#[test]
fn an_indel_row_is_admitted_up_to_the_threshold_minus_one() {
    let mut chr2 = background(0x0F0F_1E1E_2D2D_3C3C, 300);
    // Ancla en la base 10 y una deleción de 49 que deja el ancla distinta de
    // la última borrada, la base 59.
    set(&mut chr2, 10, "A");
    set(&mut chr2, 59, "C");
    let reference = reference(&[("chr2", chr2.clone())]);
    let insertion = |length: usize| {
        // Bases que no repiten el ancla A al final.
        let inserted = "CG".repeat(length).chars().take(length).collect::<String>();
        let inserted = if inserted.ends_with('A') {
            format!("{}C", &inserted[..length - 1])
        } else {
            inserted
        };
        format!("chr2 10 A A{inserted} P1 0.1")
    };
    let deletion = |length: usize| {
        let reference = std::str::from_utf8(&chr2[9..10 + length]).expect("ASCII");
        format!("chr2 10 {reference} A P1 0.1")
    };
    prepare(&reference, &[&insertion(49)]).expect("49 inserted bases");
    prepare(&reference, &[&deletion(49)]).expect("49 deleted bases");
    for row in [insertion(50), deletion(50)] {
        assert_eq!(
            prepare(&reference, &[&row]),
            Err(PopulationSnvsPreparationError::IndelTooLong {
                row_index: 0,
                contig: "chr2".to_owned(),
                position: 10,
                length: 50,
                threshold: 50,
            }),
            "{row}"
        );
    }
}

// ---------------------------------------------------------------------------
// F2.2.16. Locus compuesto, suma y cotas.
// ---------------------------------------------------------------------------

/// `chr3`, de 60 bases, con el fixture saturado del locus compuesto.
fn composite_reference() -> Reference {
    let mut chr3 = background(0x0123_4567_89AB_CDEF, 60);
    set(&mut chr3, 9, "A");
    set(&mut chr3, 10, "TCGA"); // 10-12: TCG; la 13, A.
    set(&mut chr3, 19, "T");
    set(&mut chr3, 20, "GACTAG"); // 20-24: GACTA; la 25, G.
    set(&mut chr3, 29, "A");
    set(&mut chr3, 30, "TGCA"); // 30-31: TG; 32: C; la 33, A.
    set(&mut chr3, 39, "T");
    set(&mut chr3, 40, "AGCT"); // 40-42: AGC; la 43, T.
    reference(&[("chr3", chr3)])
}

/// Las filas del fixture saturado, cada una con su papel.
const SATURATED: [&str; 11] = [
    // L1 = 10-12: la deleción 10-12, el SNV en 11 (dentro de ella) y la
    // inserción en 10 (el ancla de la deleción).
    "chr3 10 TCG T P1 0.1",
    "chr3 11 C A P1 0.1",
    "chr3 10 T TA P1 0.1",
    // L2 = 20-24: 20-22 y 22-24 comparten la 22; 22-24 y el SNV en 24, la 24;
    // la primera y el SNV no comparten nada: solo por transitividad.
    "chr3 20 GAC G P1 0.1",
    "chr3 22 CTA C P1 0.1",
    "chr3 24 A G P1 0.1",
    // L3 = 30-31 y L4 = 32: adyacentes, sin base común. Si se unieran,
    // 0,6 + 0,6 pasaría de 1.
    "chr3 30 TG T P1 0.6",
    "chr3 32 C A P1 0.6",
    // Una deleción nula en todas las poblaciones que solaparía los SNV de 40
    // y 42. No une: 0,6 + 0,6 en un solo locus pasaría de 1.
    "chr3 40 AGC A P1 0",
    "chr3 40 A T P1 0.6",
    "chr3 42 C T P1 0.6",
];

#[test]
fn the_saturated_fixture_forms_exactly_the_composite_loci_of_the_rule() {
    let prepared = prepare(&composite_reference(), &SATURATED).expect("saturated fixture");
    let loci = prepared
        .composite_loci()
        .iter()
        .map(|locus| {
            (
                locus.start_1based(),
                locus.end_1based(),
                locus.reference().to_owned(),
                locus.variants().len(),
                locus.has_indel(),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        loci,
        vec![
            (10, 12, "TCG".to_owned(), 3, true),
            (20, 24, "GACTA".to_owned(), 3, true),
            (30, 31, "TG".to_owned(), 1, true),
            (32, 32, "C".to_owned(), 1, false),
            (40, 40, "A".to_owned(), 1, false),
            (42, 42, "C".to_owned(), 1, false),
        ]
    );
    // La deleción nula se descarta de la vista activa y se audita en el
    // primer locus activo con el que se solapa, el de 40.
    assert_eq!(prepared.discarded_globally_absent().len(), 1);
}

/// La auditoría de normalización tiene un grupo por locus compuesto, con el
/// tramo entero, y la fila que no empieza en la primera base del tramo con su
/// `ref` entero lleva los suyos.
#[test]
fn the_normalization_audit_groups_rows_by_composite_locus() {
    let prepared = prepare(&composite_reference(), &SATURATED).expect("saturated fixture");
    let audit =
        genome_population_simulator::population_snvs::normalization_audit_document(&prepared);
    let groups = audit
        .as_array()
        .expect("list")
        .iter()
        .map(|group| {
            let values = group["values"]
                .as_array()
                .expect("values")
                .iter()
                .map(|value| {
                    format!(
                        "{}:{}>{}",
                        value["position"].as_str().unwrap_or("·"),
                        value["ref"].as_str().unwrap_or("·"),
                        value["alt"].as_str().expect("alt")
                    )
                })
                .collect::<Vec<_>>();
            (
                group["position"].as_str().expect("position").to_owned(),
                group["ref"].as_str().expect("ref").to_owned(),
                values,
            )
        })
        .collect::<Vec<_>>();
    let group = |position: &str, reference: &str, values: &[&str]| {
        (
            position.to_owned(),
            reference.to_owned(),
            values.iter().map(|value| (*value).to_owned()).collect(),
        )
    };
    assert_eq!(
        groups,
        vec![
            // `·` es un valor que hereda la posición y el `ref` del grupo.
            group("10", "TCG", &["10:T>TA", "·:·>T", "11:C>A"]),
            group("20", "GACTA", &["20:GAC>G", "22:CTA>C", "24:A>G"]),
            group("30", "TG", &["·:·>T"]),
            group("32", "C", &["·:·>A"]),
            group("40", "A", &["·:·>T", "40:AGC>A"]),
            group("42", "C", &["·:·>T"]),
        ]
    );
}

/// **El fixture saturado, publicado sin individuos y reutilizado.** Su fila
/// nula, la deleción de 40, se solapa con los SNV activos de 40 y 42, y solo
/// está en la auditoría: al reutilizar, el juez tiene que tratarla como nula
/// —no une 40 y 42— para que cada grupo publicado sea el locus de sus filas.
#[test]
fn the_saturated_fixture_is_published_and_reused() {
    let root = Root::new("saturated");
    let mut chr3 = background(0x0123_4567_89AB_CDEF, 60);
    for (position, text) in [
        (9, "A"),
        (10, "TCGA"),
        (19, "T"),
        (20, "GACTAG"),
        (29, "A"),
        (30, "TGCA"),
        (39, "T"),
        (40, "AGCT"),
    ] {
        set(&mut chr3, position, text);
    }
    let sequences = vec![("chr3", chr3)];
    let first = root.0.join("first");
    let config = document(&root.0, SEED_A, &sequences, &SATURATED, "", "");
    run(&config, &first).expect("the saturated fixture is published");
    let reused = root.0.join("reused");
    fs::create_dir_all(&reused).expect("reused");
    for name in ["population_snvs.tsv", "population_snvs.metadata.json"] {
        fs::copy(first.join(name), reused.join(name)).expect("copy");
    }
    let reuse = root.0.join("reuse.toml");
    let general = fs::read_to_string(&config).expect("configuration").replace(
        "mode = \"supplied\"\ninput_path = \"snvs.tsv\"",
        "mode = \"reuse\"\nmetadata_path = \"reused/population_snvs.metadata.json\"",
    );
    fs::write(&reuse, general).expect("reuse configuration");
    let second = root.0.join("second");
    run(&reuse, &second).unwrap_or_else(|error| panic!("{}", error.render_human()));
    let link = |destination: &Path| {
        published_json(destination, "effective-config.json")["population_snvs"].clone()
    };
    let audit = &link(&first)["normalization_audit"];
    assert!(
        audit
            .as_array()
            .expect("audit")
            .iter()
            .any(|group| group["position"] == "40"
                && group["values"].as_array().map(Vec::len) == Some(2)),
        "the null deletion is audited with the SNV of 40: {audit}"
    );
    assert_eq!(
        link(&first)["normalization_audit"],
        link(&second)["normalization_audit"]
    );
}

/// La suma se valida sobre el locus compuesto: un SNV dentro de una deleción
/// comparte con ella el 1 de su población.
#[test]
fn the_alt_sum_is_judged_over_the_composite_locus() {
    let error = prepare(
        &composite_reference(),
        &["chr3 10 TCG T P1 0.6", "chr3 11 C A P1 0.6"],
    )
    .expect_err("0.6 + 0.6 in one composite locus");
    assert!(
        matches!(
            &error,
            PopulationSnvsPreparationError::Frequencies(
                genome_population_simulator::population_snvs::AltFrequencyNormalizationError::ExcessAltSum {
                    position, reference, ..
                }
            ) if position == "10" && reference == "TCG"
        ),
        "{error:?}"
    );
}

/// `C(n + P − 1, P)` contado a mano: 4 alelos y P = 10 dan `C(13, 10)` = 286;
/// 141 alelos diploides, `141 · 142 / 2` = 10 011; 140, 9 870; un haploide,
/// tantos genotipos como alelos.
#[test]
fn genotype_counts_are_the_multisets_of_the_ploidy() {
    assert_eq!(enumerated_genotypes(4, 10), 286);
    assert_eq!(enumerated_genotypes(141, 2), 10_011);
    assert_eq!(enumerated_genotypes(140, 2), 9_870);
    assert_eq!(enumerated_genotypes(256, 1), 256);
    assert_eq!(enumerated_genotypes(2, 4), 5);
}

/// `count` inserciones distintas de cinco bases ancladas en la base 10 de
/// `chr4`, todas en un solo locus compuesto, con 1e-4 cada una.
fn many_insertions(count: usize) -> (Reference, Vec<String>) {
    let mut chr4 = background(0x5555_AAAA_3333_CCCC, 40);
    set(&mut chr4, 10, "A");
    let reference = reference(&[("chr4", chr4)]);
    let rows = (0..count)
        .map(|index| {
            // Cuatro bases libres y una última distinta del ancla A.
            let mut inserted = String::new();
            let mut rest = index;
            for _ in 0..4 {
                inserted.push(char::from(b"ACGT"[rest % 4]));
                rest /= 4;
            }
            inserted.push(char::from(b"CGT"[rest % 3]));
            format!("chr4 10 A A{inserted} P1 0.0001")
        })
        .collect();
    (reference, rows)
}

/// Las dos cotas de REQ-IND-71, en sus dos lados: 140 alternativos diploides
/// (10 011 genotipos) se rechazan y 139 (9 870) se admiten; 256 alternativos
/// haploides se rechazan **aunque** sus 257 genotipos pasen la cota, y 255 se
/// admiten.
#[test]
fn the_composite_locus_bounds_reject_on_their_exact_side() {
    let check = |count: usize, ploidy: u8| {
        let (reference, rows) = many_insertions(count);
        let rows = rows.iter().map(String::as_str).collect::<Vec<_>>();
        prepare(&reference, &rows)
            .expect("rows")
            .check_composite_locus_bounds(ploidy)
    };
    assert_eq!(
        check(140, 2),
        Err(
            PopulationSnvsPreparationError::CompositeLocusTooManyGenotypes {
                contig: "chr4".to_owned(),
                start: 10,
                end: 10,
                alleles: 141,
                ploidy: 2,
                genotypes: 10_011,
            }
        )
    );
    assert_eq!(check(139, 2), Ok(()));
    assert_eq!(
        check(256, 1),
        Err(
            PopulationSnvsPreparationError::CompositeLocusTooManyAlleles {
                contig: "chr4".to_owned(),
                start: 10,
                end: 10,
                alternates: 256,
            }
        )
    );
    assert_eq!(check(255, 1), Ok(()));
}

// ---------------------------------------------------------------------------
// F2.2.18. La regla única de tocar, en sus bordes.
// ---------------------------------------------------------------------------

/// Tracto `[100, 120)` en base cero (bases 101-120 en base uno). Cada caso da
/// el ancla en base uno, la clase y la longitud, y si toca.
#[test]
fn the_touch_rule_is_exact_at_every_border() {
    let cases = [
        // SNV: dentro de [101, 120] en base uno.
        (100, MatrixVariantKind::Snv, 0, false),
        (101, MatrixVariantKind::Snv, 0, true),
        (120, MatrixVariantKind::Snv, 0, true),
        (121, MatrixVariantKind::Snv, 0, false),
        // Deleción: borra de p + 1 a p + k.
        (99, MatrixVariantKind::Deletion, 1, false), // borra la 100
        (100, MatrixVariantKind::Deletion, 1, true), // borra la 101
        (91, MatrixVariantKind::Deletion, 10, true), // borra 92-101
        (90, MatrixVariantKind::Deletion, 10, false), // borra 91-100
        (119, MatrixVariantKind::Deletion, 3, true), // borra la 120
        (120, MatrixVariantKind::Deletion, 3, false), // borra 121-123
        // Inserción: entre p y p + 1, dentro o en un borde.
        (99, MatrixVariantKind::Insertion, 2, false),
        (100, MatrixVariantKind::Insertion, 2, true),
        (120, MatrixVariantKind::Insertion, 2, true),
        (121, MatrixVariantKind::Insertion, 2, false),
    ];
    let variants = cases
        .iter()
        .map(|(position, kind, length, _)| CatalogVariant {
            sequence_id: "chr1",
            position_1based: *position,
            kind: *kind,
            length: *length,
        })
        .collect::<Vec<_>>();
    for (variant, (.., expected)) in variants.iter().zip(&cases) {
        assert_eq!(variant.touches(100, 120), *expected, "{variant:?}");
    }
    // El clasificador, con una ventana de anclas, da lo mismo que la regla
    // aplicada a cada una, y nada en otra secuencia.
    let touching = variants_touching_tracts(&variants, &[("chr1", 100, 120), ("chr2", 100, 120)]);
    let expected = cases
        .iter()
        .enumerate()
        .filter(|(_, case)| case.3)
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    assert_eq!(touching, vec![expected, Vec::new()]);
}

// ---------------------------------------------------------------------------
// Ejecuciones.
// ---------------------------------------------------------------------------

struct Root(PathBuf);

impl Root {
    fn new(label: &str) -> Self {
        let path = std::env::temp_dir().join(format!(
            "gps-indel-matrix-{label}-{}-{}",
            std::process::id(),
            NONCE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&path).expect("temporary root");
        Self(path)
    }
}

impl Drop for Root {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn write_fasta(path: &Path, sequences: &[(&str, Vec<u8>)]) {
    let mut text = String::new();
    for (id, bases) in sequences {
        text.push('>');
        text.push_str(id);
        text.push('\n');
        for chunk in bases.chunks(60) {
            text.push_str(std::str::from_utf8(chunk).expect("ASCII"));
            text.push('\n');
        }
    }
    fs::write(path, text).expect("FASTA");
}

/// Un documento general v4 con referencia suministrada, la matriz de `rows`
/// (`contig pos ref alt pop af`) y lo que se añada: secciones de la
/// referencia, individuos y eventos directos.
fn document(
    root: &Path,
    seed: &str,
    sequences: &[(&str, Vec<u8>)],
    rows: &[&str],
    reference_tail: &str,
    tail: &str,
) -> PathBuf {
    write_fasta(&root.join("reference.fa"), sequences);
    let mut matrix = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
    for row in rows {
        matrix.push_str(&row.replace(' ', "\t"));
        matrix.push('\n');
    }
    fs::write(root.join("snvs.tsv"), matrix).expect("matrix");
    let declared: String = sequences
        .iter()
        .map(|(id, bases)| {
            format!(
                "[[reference.sequences]]\nid = \"{id}\"\nclass = \"chromosome\"\nlength = {}\n\n",
                bases.len()
            )
        })
        .collect();
    let config = root.join("general.toml");
    fs::write(
        &config,
        format!(
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{seed}\"\n\n\
             [population_snvs]\nmode = \"supplied\"\ninput_path = \"snvs.tsv\"\n\n\
             [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
             {declared}{reference_tail}{tail}"
        ),
    )
    .expect("configuration");
    config
}

const INDIVIDUALS: &str = "[[initial_populations]]\npopulation_id = \"P1\"\n\
     individual_count = 2\nploidy = 2\ngenotype_model = \"hwe\"\n\
     individual_ids = [\"I1\", \"I2\"]\n\n";

fn run(config: &Path, destination: &Path) -> Result<(), Diagnostic> {
    let effective = load_and_validate_config(config)?;
    execute_validated_config(&effective, destination).map(|_| ())
}

fn validate(config: &Path) -> Result<(), Diagnostic> {
    let effective = load_and_validate_config(config)?;
    preflight_validated_config_with_authorizations(&effective, ExecutionAuthorizations::default())
}

/// El diagnóstico de `run` y el de `validate`, que tienen que ser el mismo.
fn rejection(config: &Path, destination: &Path) -> String {
    let validated = validate(config).expect_err("validate rejects");
    let ran = run(config, destination).expect_err("run rejects");
    assert_eq!(validated.render_human(), ran.render_human());
    assert!(
        !destination.exists(),
        "a rejection before sampling publishes nothing"
    );
    ran.render_human()
}

/// Dos referencias para las ejecuciones: `chr1` con un `(CA)10` plantado en
/// 801-820 y una G en cada flanco, y `chr2` sin tractos.
fn planted_sequences() -> Vec<(&'static str, Vec<u8>)> {
    let mut chr1 = background(0x5DEE_CE66_D1CE_4E5B, 2000);
    set(&mut chr1, 800, &format!("G{}G", "CA".repeat(10)));
    // Un contexto para un locus compuesto con deleción, lejos del tracto:
    // 1500-1503 = TCGA (`1500 TCG>T` y el SNV `1501 C>A`).
    set(&mut chr1, 1499, "ATCGA");
    // Una A en la 300 de cada secuencia, para un SNV `300 A>C`.
    set(&mut chr1, 300, "A");
    let mut chr2 = background(0x2545_F491_4F6C_DD1D, 1000);
    set(&mut chr2, 300, "A");
    // 500-503 = TCGA, y la 503 es A.
    set(&mut chr2, 499, "ATCGA");
    vec![("chr1", chr1), ("chr2", chr2)]
}

fn published_json(destination: &Path, name: &str) -> Value {
    serde_json::from_slice(&fs::read(destination.join(name)).expect(name)).expect("JSON")
}

// --- La cota con individuos ------------------------------------------------
//
// *Hasta la entrega 2 (03/11/2026) aquí estaba también
// `a_matrix_with_indels_and_individuals_is_rejected_before_sampling`, que
// fijaba el rechazo del estado intermedio: una matriz con indels y con
// individuos se rechazaba antes de sortear. La entrega 2 retiró ese rechazo y
// la prueba con él; lo que lo sustituye está en
// `tests/population_indel_genotypes.rs`.*

/// La cota de genotipos se juzga con la ploidía de los individuos, antes de
/// sortear: 140 inserciones en un locus diploide.
#[test]
fn the_genotype_bound_is_judged_with_the_ploidy_of_the_individuals() {
    let (_, rows) = many_insertions(140);
    let mut chr4 = background(0x5555_AAAA_3333_CCCC, 40);
    set(&mut chr4, 10, "A");
    let sequences = vec![("chr4", chr4)];
    let rows = rows.iter().map(String::as_str).collect::<Vec<_>>();
    let mut diagnostics = Vec::new();
    for seed in [SEED_A, SEED_B] {
        let root = Root::new("bound");
        let config = document(&root.0, seed, &sequences, &rows, "", INDIVIDUALS);
        let diagnostic = rejection(&config, &root.0.join("published"));
        assert!(
            diagnostic.contains("chr4:10-10")
                && diagnostic.contains("141 alelos")
                && diagnostic.contains("ploidía 2")
                && diagnostic.contains("10011 genotipos"),
            "{diagnostic}"
        );
        diagnostics.push(diagnostic);
    }
    assert_eq!(diagnostics[0], diagnostics[1]);
}

// --- F2.2.17: publicación y reutilización -----------------------------------

const INDEL_MATRIX: [&str; 4] = [
    "chr1 1500 TCG T P1 0.2",
    "chr1 1501 C A P1 0.3",
    "chr2 500 T TGG P1 0.1",
    "chr2 300 A C P1 0.4",
];

/// Una matriz con *indels* preparada en una ejecución sin individuos se
/// publica y **se reutiliza en otra con los mismos bytes**: el par se lee, se
/// juzga y su vista canónica vuelve a dar exactamente el TSV publicado, y la
/// ejecución que lo reutiliza publica la misma huella y la misma auditoría.
#[test]
fn a_matrix_with_indels_is_published_and_reused_with_the_same_bytes() {
    let sequences = planted_sequences();
    let root = Root::new("reuse");
    let first = root.0.join("first");
    let config = document(&root.0, SEED_A, &sequences, &INDEL_MATRIX, "", "");
    run(&config, &first).expect("a matrix with indels and no individuals is published");
    let tsv = fs::read(first.join("population_snvs.tsv")).expect("TSV");
    let metadata = fs::read(first.join("population_snvs.metadata.json")).expect("JSON");
    let text = String::from_utf8(tsv.clone()).expect("UTF-8");
    assert!(text.contains("\tchr1\t1500\tTCG\tT\tP1\t"), "{text}");
    assert!(text.contains("\tchr2\t500\tT\tTGG\tP1\t"), "{text}");
    // El grupo del locus compuesto 1500-1502 lleva el SNV con sus propios
    // posición y `ref`.
    let audit = &serde_json::from_slice::<Value>(&metadata).expect("JSON")["normalization_audit"];
    let composite = audit
        .as_array()
        .expect("audit")
        .iter()
        .find(|group| group["position"] == "1500")
        .expect("composite group");
    assert_eq!(composite["ref"], "TCG");
    assert_eq!(composite["values"].as_array().map(Vec::len), Some(2));
    assert_eq!(composite["values"][1]["position"], "1501");
    assert_eq!(composite["values"][1]["ref"], "C");

    // La vista canónica del par reutilizado es el TSV publicado, byte a byte.
    let reference = reference(&sequences);
    let fasta_sha = format!(
        "{:x}",
        Sha256::digest(fs::read(first.join("resources/references/ref-main.fa")).expect("FASTA"))
    );
    let (prepared, ..) = validate_reusable_population_snvs_bytes(
        &metadata, &tsv, &reference, &fasta_sha, TOLERANCE, false,
    )
    .expect("the published pair is reusable");
    assert_eq!(canonical_tsv_bytes(&prepared), tsv);

    // Y una ejecución que lo reutiliza.
    let reused = root.0.join("reused");
    fs::create_dir_all(&reused).expect("reused");
    for name in ["population_snvs.tsv", "population_snvs.metadata.json"] {
        fs::copy(first.join(name), reused.join(name)).expect("copy");
    }
    let reuse = root.0.join("reuse.toml");
    let general = fs::read_to_string(&config).expect("configuration").replace(
        "mode = \"supplied\"\ninput_path = \"snvs.tsv\"",
        "mode = \"reuse\"\nmetadata_path = \"reused/population_snvs.metadata.json\"",
    );
    fs::write(&reuse, general).expect("reuse configuration");
    let second = root.0.join("second");
    run(&reuse, &second).expect("the pair is reused");
    let link = |destination: &Path| {
        published_json(destination, "effective-config.json")["population_snvs"].clone()
    };
    assert_eq!(link(&second)["mode"], "reuse");
    for field in ["matrix_sha256", "normalization_audit"] {
        assert_eq!(link(&first)[field], link(&second)[field], "{field}");
    }
}

/// Un par reutilizable se juzga al leerlo: una fila *indel* sin normalizar en
/// el TSV —con su huella al día en el JSON—, una fila nula sin normalizar en
/// la auditoría, o un locus compuesto auditado en dos grupos se rechazan.
#[test]
fn a_reused_pair_with_a_misaligned_or_split_indel_is_rejected() {
    let mut chr5 = background(0x7777_1111_3333_9999, 60);
    set(&mut chr5, 9, "TCAAAGTCGA"); // 10-14: CAAAG; 15-18: TCGA.
    let sequences = vec![("chr5", chr5)];
    let reference = reference(&sequences);
    let prepared = prepare(
        &reference,
        &[
            "chr5 15 TCG T P1 0.2",
            "chr5 16 C A P1 0.3",
            "chr5 10 C CA P1 0",
        ],
    )
    .expect("pair");
    let tsv = canonical_tsv_bytes(&prepared);
    let fasta_sha = "f".repeat(64);
    let metadata_for = |tsv: &[u8], audit: Value| {
        let mut document =
            genome_population_simulator::population_snvs::canonical_metadata_document(
                &prepared,
                &fasta_sha,
                &format!("{:x}", Sha256::digest(tsv)),
                genome_population_simulator::population_snvs::PopulationSnvsProvenance::Supplied,
            );
        document["normalization_audit"] = audit;
        serde_json::to_vec(&document).expect("JSON")
    };
    let audit =
        genome_population_simulator::population_snvs::normalization_audit_document(&prepared);
    let reuse = |metadata: &[u8], tsv: &[u8]| {
        validate_reusable_population_snvs_bytes(
            metadata, tsv, &reference, &fasta_sha, TOLERANCE, false,
        )
        .map(|_| ())
        .map_err(|error| error.to_string())
    };
    reuse(&metadata_for(&tsv, audit.clone()), &tsv).expect("the untouched pair is reused");

    // La inserción nula `10 C>CA` escrita en la auditoría sin normalizar,
    // `12 A>AA` (con su identificador al día).
    let mut misaligned = audit.clone();
    let value = misaligned
        .as_array_mut()
        .expect("audit")
        .iter_mut()
        .flat_map(|group| group["values"].as_array_mut().expect("values").iter_mut())
        .find(|value| value["alt"] == "CA")
        .expect("the null insertion");
    value["position"] = json!("12");
    value["ref"] = json!("A");
    value["alt"] = json!("AA");
    value["variant_id"] = json!(
        derive_matrix_variant_id_from_alleles(
            &ReferenceId::parse("ref-main", "t").expect("id"),
            &SequenceId::parse("chr5", "t").expect("id"),
            12,
            "A",
            "AA",
        )
        .expect("id")
        .as_str()
    );
    let error = reuse(&metadata_for(&tsv, misaligned), &tsv).expect_err("misaligned null row");
    assert!(
        error.contains("fila no válida") && error.contains("normalizada"),
        "{error}"
    );

    // El SNV de 16 sacado a un grupo propio: el locus 15-17 queda partido.
    let mut split = audit.clone();
    let groups = split.as_array_mut().expect("audit");
    let composite = groups
        .iter()
        .position(|group| group["position"] == "15")
        .expect("composite");
    let snv = groups[composite]["values"]
        .as_array_mut()
        .expect("values")
        .remove(1);
    assert_eq!(snv["alt"], "A");
    let mut own = groups[composite].clone();
    own["position"] = json!("16");
    own["ref"] = json!("C");
    own["values"] = json!([{
        "alt": "A", "variant_id": snv["variant_id"], "source_id": "",
        "original": snv["original"], "effective": snv["effective"],
    }]);
    for group in [&mut groups[composite], &mut own] {
        let sum = group["values"]
            .as_array()
            .expect("values")
            .iter()
            .map(|value| value["original"].as_f64().expect("number"))
            .sum::<f64>();
        group["original_sum"] = json!(sum);
        group["original_delta"] = json!((sum - 1.0).abs());
        group["effective_sum"] = json!(sum);
        group["effective_delta"] = json!((sum - 1.0).abs());
        group["reference_frequency"] = json!(1.0 - sum);
    }
    groups.insert(composite + 1, own);
    let error = reuse(&metadata_for(&tsv, split), &tsv).expect_err("split composite locus");
    assert!(error.contains("no es el locus compuesto"), "{error}");

    // En el TSV, la deleción `15 TCG>T` sustituida por una sin normalizar del
    // homopolímero, `12 AA>A`, con su identificador y la huella al día.
    let text = String::from_utf8(tsv.clone()).expect("UTF-8");
    let deletion_id = prepared
        .rows()
        .iter()
        .find(|row| row.alternate() == "T")
        .expect("deletion")
        .variant_id()
        .as_str()
        .to_owned();
    let misaligned_id = derive_matrix_variant_id_from_alleles(
        &ReferenceId::parse("ref-main", "t").expect("id"),
        &SequenceId::parse("chr5", "t").expect("id"),
        12,
        "AA",
        "A",
    )
    .expect("id");
    let forged = text.replace(
        &format!("{deletion_id}\tchr5\t15\tTCG\tT"),
        &format!("{}\tchr5\t12\tAA\tA", misaligned_id.as_str()),
    );
    assert_ne!(forged, text);
    let error = reuse(&metadata_for(forged.as_bytes(), audit), forged.as_bytes())
        .expect_err("misaligned TSV row");
    assert!(
        error.contains("su forma normalizada es chr5:10 CA>C"),
        "{error}"
    );
}

// --- F2.2.18: tocar un microsatélite ----------------------------------------

/// **La deleción de una unidad del `(CA)10`, alineada a la izquierda y por
/// eso anclada en la base 800, fuera del tracto, lo toca**; la inserción de
/// una unidad anclada en la misma base, también; un SNV en esa base no toca.
/// *Hasta la entrega 3 (03/11/2026) las dos primeras lo retiraban; desde
/// entonces caben en él y se absorben (REQ-IND-70), que es lo que se
/// comprueba.*
///
/// # Por qué por la biblioteca y no por una ejecución
///
/// En la entrega 1 no había ninguna ejecución que publicara una retirada por
/// un *indel*: sin individuos, los detectados se descartan por no tener
/// copias (`without_haplotype_copies`), y con individuos la matriz con
/// *indels* se rechazaba antes de sortear (el estado intermedio). Por eso la
/// prueba recorre las mismas dos etapas que `run` —detectar sobre la
/// referencia y retirar con las filas de la matriz preparada— llamando a las
/// mismas funciones. *Desde la entrega 2 (03/11/2026) sí la hay:
/// `a_retirement_by_a_matrix_indel_is_rebuilt_by_the_published_resources_judge`
/// (`tests/population_indel_genotypes.rs`) la publica y la juzga entera.*
///
/// El juez del catálogo frente a una retirada por *indel* sí se ejercita, con
/// el paquete publicado alterado a mano, en
/// `the_catalog_judge_applies_the_touch_rule_to_an_indel_retirement`
/// (`tests/repeat_catalog_validation.rs`). La reconstrucción de la retirada
/// en el juez de los recursos publicados (`src/results.rs`), que la entrega 1
/// no alcanzaba, la ejercita desde la entrega 2 la prueba citada arriba.
#[test]
fn an_indel_anchored_before_a_detected_tract_is_absorbed_and_an_snv_there_does_not_touch() {
    let sequences = planted_sequences();
    let reference = reference(&sequences);
    let cases = [
        ("deletion", "chr1 800 GCA G P1 0.2", true, "la deleción"),
        ("insertion", "chr1 800 G GCA P1 0.2", true, "la inserción"),
        ("snv", "chr1 800 G T P1 0.2", false, ""),
    ];
    for (label, row, retires, what) in cases {
        let root = Root::new(label);
        let rows = [row, "chr2 300 A C P1 0.4"];
        let config = document(&root.0, SEED_A, &sequences, &rows, SLIPPAGE, INDIVIDUALS);
        let effective = load_and_validate_config(&config).expect("configuration");
        let detected = effective
            .with_detected_repeat_loci(&reference)
            .expect("detection")
            .expect("the section detects");
        assert!(
            detected
                .repeat_loci()
                .iter()
                .any(|locus| locus.id() == "SSR-1-801-820-CA"),
            "{label}: the planted tract is detected"
        );
        let matrix = prepare(&reference, &rows).expect("matrix");
        // **Desde la entrega 3** (REQ-IND-70) la deleción y la inserción
        // caben en el tracto y se absorben: no retiran nada.
        let resolved = detected
            .with_retired_repeat_loci(Some(&matrix))
            .expect("classification");
        let retired = resolved
            .as_ref()
            .and_then(|resolved| resolved.repeat_detection())
            .map(|section| section.retired().len())
            .unwrap_or_default();
        assert_eq!(retired, 0, "{label}");
        let absorbed = resolved
            .as_ref()
            .map(|resolved| {
                resolved
                    .repeat_loci()
                    .iter()
                    .flat_map(|locus| {
                        locus
                            .absorbed()
                            .iter()
                            .map(move |variant| (locus.id().to_owned(), variant.position_1based()))
                    })
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        if retires {
            assert_eq!(
                absorbed,
                vec![("SSR-1-801-820-CA".to_owned(), 800)],
                "{label}: {what}"
            );
        } else {
            assert!(absorbed.is_empty(), "{label}: {absorbed:?}");
        }
    }
}

/// **Una deleción que cruza el borde derecho de un declarado** —`819 CAG>C`
/// borra la última `A` del tracto y la `G` de después— lo toca y no cabe en
/// él, y rechaza el escenario con el mismo diagnóstico con dos semillas,
/// nombrando el locus y la fila (REQ-IND-70, decisión del 03/11/2026). *Hasta
/// la entrega 3 esta prueba usaba `800 GCA>G`, que borra una unidad entera
/// dentro del tracto: desde entonces cabe y se absorbe.*
#[test]
fn a_deletion_across_the_border_of_a_declared_tract_is_rejected_with_two_seeds() {
    let sequences = planted_sequences();
    let mut diagnostics = Vec::new();
    for seed in [SEED_A, SEED_B] {
        let root = Root::new("declared");
        let config = document(
            &root.0,
            seed,
            &sequences,
            &["chr1 819 CAG C P1 0.2"],
            &format!(
                "{SLIPPAGE}[[reference.repeat_loci]]\nid = \"STR-CA\"\nsequence = \"chr1\"\n\
                 start = 801\nend = 820\nmotif = \"CA\"\n\n"
            ),
            INDIVIDUALS,
        );
        let diagnostic = rejection(&config, &root.0.join("published"));
        assert!(
            diagnostic.contains("locus STR-CA")
                && diagnostic.contains("la deleción")
                && diagnostic.contains("anclada en chr1:819 toca el tracto y no cabe en él"),
            "{diagnostic}"
        );
        // La ruta del documento cambia con el directorio de cada semilla.
        diagnostics.push(
            diagnostic
                .split(" path=")
                .next()
                .unwrap_or_default()
                .to_owned(),
        );
    }
    assert_eq!(diagnostics[0], diagnostics[1]);
}

// --- F2.2.19: eventos directos ----------------------------------------------

fn direct_event(kind: &str, sequence: &str, fields: &str) -> String {
    format!(
        "[[direct_events]]\nevent_id = \"e-{kind}\"\ncontig = \"{sequence}\"\n\
         individual_id = \"I1\"\nphase = 0\nkind = \"{kind}\"\n{fields}\n"
    )
}

/// Una inserción o una deleción escrita a mano en una secuencia con una fila
/// *indel* se rechaza con dos semillas (REQ-IND-69); en otra secuencia se
/// admite y la ejecución termina. *Hasta la entrega 2 (03/11/2026), «se
/// admite» se comprobaba como que el rechazo que llegaba después era el del
/// estado intermedio; desde que ese rechazo no existe, la ejecución publica.*
#[test]
fn a_direct_indel_is_rejected_on_a_sequence_with_matrix_indels_only() {
    let sequences = planted_sequences();
    for (kind, fields) in [
        ("insertion", "point = 100\nbases = \"GG\""),
        ("deletion", "start = 100\nend = 102"),
    ] {
        let mut diagnostics = Vec::new();
        for seed in [SEED_A, SEED_B] {
            let root = Root::new(kind);
            let config = document(
                &root.0,
                seed,
                &sequences,
                &["chr2 500 TCG T P1 0.3", "chr1 300 A C P1 0.2"],
                "",
                &format!("{INDIVIDUALS}{}", direct_event(kind, "chr2", fields)),
            );
            let diagnostic = rejection(&config, &root.0.join("published"));
            assert!(
                diagnostic.contains(&format!("e-{kind}"))
                    && diagnostic.contains("chr2:500 TCG>T")
                    && !diagnostic.contains("entrega 2"),
                "{diagnostic}"
            );
            diagnostics.push(diagnostic);
        }
        assert_eq!(diagnostics[0], diagnostics[1], "{kind}");
        // En chr1, sin filas indel, pasa la admisión de REQ-IND-69.
        let root = Root::new(kind);
        let config = document(
            &root.0,
            SEED_A,
            &sequences,
            &["chr2 500 TCG T P1 0.3", "chr1 300 A C P1 0.2"],
            "",
            &format!("{INDIVIDUALS}{}", direct_event(kind, "chr1", fields)),
        );
        admitted(&config, &root.0.join("published"), kind);
    }
}

/// `validate` y `run` admiten el documento, y la ejecución publica.
fn admitted(config: &Path, destination: &Path, label: &str) {
    validate(config).unwrap_or_else(|error| panic!("{label}: {}", error.render_human()));
    run(config, destination).unwrap_or_else(|error| panic!("{label}: {}", error.render_human()));
    assert!(destination.join("manifest.json").exists(), "{label}");
}

/// Un cambio de base escrito a mano dentro del `REF` del locus compuesto
/// 500-502 (que tiene una deleción) se rechaza; en la base 503, fuera de todo
/// locus, se admite; y en la 300, **sobre el SNV de la matriz** —un locus de
/// la misma secuencia, pero sin *indel*—, también: REQ-IND-69 solo rechaza
/// dentro de los loci con *indel*. En la 300 el cambio escrito es el alelo
/// `C` de la matriz, para que la restricción sea compatible con el genotipo
/// (REQ-IND-62) y la ejecución publique.
#[test]
fn a_direct_snp_inside_a_composite_locus_with_an_indel_is_rejected() {
    let sequences = planted_sequences();
    let base = |position: usize| char::from(sequences[1].1[position - 1]);
    let alternate = |position: usize| match (position, base(position)) {
        (300, _) => 'C',
        (_, 'A') => 'G',
        _ => 'A',
    };
    for (position, rejected) in [(500, true), (502, true), (503, false), (300, false)] {
        let mut diagnostics = Vec::new();
        for seed in [SEED_A, SEED_B] {
            let root = Root::new("snp");
            let config = document(
                &root.0,
                seed,
                &sequences,
                &[
                    "chr2 500 TCG T P1 0.3",
                    "chr2 501 C A P1 0.2",
                    "chr2 300 A C P1 0.2",
                ],
                "",
                &format!(
                    "{INDIVIDUALS}{}",
                    direct_event(
                        "snp",
                        "chr2",
                        &format!(
                            "position_1based = {position}\nref = \"{}\"\nalt = \"{}\"",
                            base(position),
                            alternate(position)
                        )
                    )
                ),
            );
            if !rejected {
                admitted(&config, &root.0.join("published"), &position.to_string());
                continue;
            }
            let diagnostic = rejection(&config, &root.0.join("published"));
            assert!(
                diagnostic.contains(&format!("e-snp en chr2:{position}"))
                    && diagnostic.contains("locus compuesto chr2:500-502"),
                "{position}: {diagnostic}"
            );
            diagnostics.push(diagnostic);
        }
        if rejected {
            assert_eq!(diagnostics[0], diagnostics[1], "{position}");
        }
    }
}
