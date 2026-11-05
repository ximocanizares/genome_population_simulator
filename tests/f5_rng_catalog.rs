use std::collections::BTreeMap;

use genome_population_simulator::identity::{
    F5BlockId, F5SiteId, IndividualId, PopulationId, ScenarioId,
};
use genome_population_simulator::randomness::{
    F5_RNG_CATALOG, F5_RNG_CATALOG_V1, F5_RNG_CATALOG_V2, F5_UNIFORM_INDEX_ALGORITHM,
    F5RandomDecision, RandomWordSource, RootSeed, derive_f5_subseed, f5_bernoulli, f5_bits_53,
    f5_categorical_with_source, f5_fisher_yates, f5_matrix_bytes, f5_placed_layout_bytes,
    f5_uniform_53, f5_uniform_index,
};

const F5_RNG_CATALOG_V1_TSV: &str = include_str!("../catalogs/f5-rng-catalog-v1.tsv");
const F5_RNG_CATALOG_TSV: &str = include_str!("../catalogs/f5-rng-catalog-v2.tsv");

fn root() -> RootSeed {
    RootSeed::from_bytes([
        0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0a, 0x0b, 0x0c, 0x0d, 0x0e,
        0x0f, 0x10, 0x11, 0x12, 0x13, 0x14, 0x15, 0x16, 0x17, 0x18, 0x19, 0x1a, 0x1b, 0x1c, 0x1d,
        0x1e, 0x1f,
    ])
}

fn expected_rows() -> BTreeMap<&'static str, (&'static str, [u64; 4])> {
    let mut rows = BTreeMap::new();
    for line in F5_RNG_CATALOG_TSV
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
    {
        let fields = line.split('|').collect::<Vec<_>>();
        assert_eq!(fields.len(), 9);
        let words = std::array::from_fn(|index| {
            let encoded = fields[index + 5];
            assert_eq!(encoded.len(), 16);
            assert!(
                encoded
                    .bytes()
                    .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
            );
            u64::from_str_radix(encoded, 16).expect("u64 vector must be lowercase hex")
        });
        rows.insert(fields[0], (fields[4], words));
    }
    rows
}

#[test]
fn f5_rng_catalog_constants_name_the_frozen_contract() {
    assert_eq!(F5_RNG_CATALOG_V1, "f5-rng-catalog-v1");
    assert_eq!(F5_RNG_CATALOG_V2, "f5-rng-catalog-v2");
    assert_eq!(F5_RNG_CATALOG, F5_RNG_CATALOG_V2);
    assert_eq!(F5_UNIFORM_INDEX_ALGORITHM, "uniform-index-v1");
    assert!(F5_RNG_CATALOG_V1_TSV.starts_with("# catalog_id=f5-rng-catalog-v1\n"));
    assert!(F5_RNG_CATALOG_TSV.starts_with("# catalog_id=f5-rng-catalog-v2\n"));
}

/// v2 conserva v1 **literal**: misma cabecera salvo el identificador y las
/// mismas filas —doce hasta el 05/11/2026 y catorce desde que las dos de los
/// sitios indel entraron en los dos catálogos (DP-IND-10 (a))—, seguidas de
/// `block_haplotype_count`.
///
/// Sin esto, una reescritura del material o de una palabra de una decisión
/// heredada pasaría desapercibida al subir de catálogo, y con ella cambiarían
/// en silencio los bytes de cualquier paquete anterior.
#[test]
fn f5_rng_catalog_v2_extends_v1_without_rewriting_a_single_frozen_row() {
    let v1 = F5_RNG_CATALOG_V1_TSV.lines().collect::<Vec<_>>();
    let v2 = F5_RNG_CATALOG_TSV.lines().collect::<Vec<_>>();
    assert_eq!(v2.len(), v1.len() + 1, "v2 añade exactamente una fila");
    assert_eq!(v1[0], "# catalog_id=f5-rng-catalog-v1");
    assert_eq!(v2[0], "# catalog_id=f5-rng-catalog-v2");
    assert_eq!(
        &v2[1..v1.len()],
        &v1[1..],
        "v2 reescribe una línea heredada"
    );
    assert!(
        v2[v1.len()].starts_with("block_haplotype_count|"),
        "la fila añadida no es la del recuento haplotípico: {}",
        v2[v1.len()]
    );
}

#[test]
fn f5_rng_catalog_v1_has_literal_subseed_and_chacha12_vectors() {
    let scenario_id = ScenarioId::parse("scenario-f5", "test").expect("scenario");
    let population_id = PopulationId::parse("population-A", "test").expect("population");
    let block_id = F5BlockId::parse("BLK_blockA", "test").expect("block");
    let site_id = F5SiteId::parse("SITE_siteA", "test").expect("site");
    let individual_id = IndividualId::parse("individual-A", "test").expect("individual");
    let decisions = [
        (
            "layout_length",
            F5RandomDecision::layout_length(&scenario_id, 2, 7),
        ),
        (
            "layout_position",
            F5RandomDecision::layout_position(&scenario_id, 2, 7),
        ),
        (
            "layout_gap",
            F5RandomDecision::layout_gap(&scenario_id, 2, 7),
        ),
        (
            "site_alt",
            F5RandomDecision::site_alt(&scenario_id, &block_id, &site_id),
        ),
        (
            "site_class",
            F5RandomDecision::site_class(&scenario_id, &block_id, &site_id),
        ),
        (
            "site_indel_shape",
            F5RandomDecision::site_indel_shape(&scenario_id, &block_id, &site_id),
        ),
        (
            "marginal_spectrum",
            F5RandomDecision::marginal_spectrum(&scenario_id, &population_id, &block_id, &site_id),
        ),
        (
            "initial_column",
            F5RandomDecision::initial_column(&scenario_id, &population_id, &block_id, 3, 5),
        ),
        (
            "polarity",
            F5RandomDecision::polarity(&scenario_id, &population_id, &block_id, 3, 5),
        ),
        (
            "swap_proposal",
            F5RandomDecision::swap_proposal(&scenario_id, &population_id, &block_id, 3),
        ),
        (
            "founder_sample",
            F5RandomDecision::founder_sample(
                &scenario_id,
                &population_id,
                &block_id,
                &individual_id,
                1,
            ),
        ),
        (
            "founder_f",
            F5RandomDecision::founder_f(&scenario_id, &population_id, &block_id, &individual_id),
        ),
        (
            "controlled_quota_tie",
            F5RandomDecision::controlled_quota_tie(&scenario_id, &population_id, &block_id),
        ),
        (
            "founder_controlled_permutation",
            F5RandomDecision::founder_controlled_permutation(
                &scenario_id,
                &population_id,
                &block_id,
            ),
        ),
        (
            "block_haplotype_count",
            F5RandomDecision::block_haplotype_count(&scenario_id, &population_id, &block_id),
        ),
    ];
    let expected = expected_rows();
    assert_eq!(expected.len(), decisions.len());

    for (decision_name, decision) in decisions {
        let (expected_subseed, expected_words) =
            expected.get(decision_name).expect("decision row exists");
        let subseed = derive_f5_subseed(root(), decision).expect("subseed");
        assert_eq!(subseed.to_hex(), *expected_subseed, "{decision_name}");
        let mut rng = subseed.local_rng();
        let observed_words = std::array::from_fn(|_| rng.next_u64());
        assert_eq!(observed_words, *expected_words, "{decision_name}");
    }
}

#[test]
fn f5_runtime_primitives_preserve_extreme_consumption_contracts() {
    let scenario_id = ScenarioId::parse("scenario-f5", "test").expect("scenario");
    let subseed = derive_f5_subseed(root(), F5RandomDecision::layout_length(&scenario_id, 2, 7))
        .expect("subseed");
    let mut singleton = subseed.local_rng();
    assert_eq!(f5_uniform_index(&mut singleton, 1), Ok(0));
    assert_eq!(
        singleton.next_u64(),
        subseed.local_rng().next_u64(),
        "n=1 must not consume the F5 stream"
    );

    let mut endpoints = subseed.local_rng();
    assert_eq!(f5_bernoulli(&mut endpoints, 0.0), Ok(false));
    assert_eq!(f5_bernoulli(&mut endpoints, 1.0), Ok(true));
    assert_eq!(
        endpoints.next_u64(),
        subseed.local_rng().next_u64(),
        "Bernoulli endpoints must not consume the F5 stream"
    );

    let mut shuffle = subseed.local_rng();
    let mut values = [0, 1, 2, 3];
    f5_fisher_yates(&mut shuffle, &mut values).expect("shuffle");
    assert_eq!(values, [0, 2, 3, 1]);
}

#[test]
fn f5_layout_and_matrix_bytes_are_canonical_independent_of_later_writers() {
    assert_eq!(
        f5_placed_layout_bytes(&[(1, 2, 5, 4)]),
        [1_u64, 2, 5, 4]
            .into_iter()
            .flat_map(u64::to_be_bytes)
            .collect::<Vec<u8>>()
    );
    assert_eq!(
        f5_matrix_bytes(&[
            vec![true, false, true, false, false, false, false, true, true],
            vec![false, true, false, true, false, true, false, true, false],
        ]),
        Ok(vec![
            0, 0, 0, 0, 0, 0, 0, 2, //
            0, 0, 0, 0, 0, 0, 0, 9, //
            0xa1, 0x80, 0x55, 0x00,
        ])
    );
}

/// Fuente de palabras literales para acreditar el U53 sin depender de ChaCha.
struct ScriptedWords {
    words: Vec<u64>,
    consumed: usize,
}

impl RandomWordSource for ScriptedWords {
    fn next_word(&mut self) -> u64 {
        let word = self.words[self.consumed];
        self.consumed += 1;
        word
    }
}

#[test]
fn f5_uniform_53_is_the_normative_high_bit_quotient_closed_in_zero_and_open_in_one() {
    const TWO_POW_53: u64 = 1_u64 << 53;
    // Los once bits bajos se descartan: dos palabras que solo difieran en
    // ellos comparten U53.
    let mut source = ScriptedWords {
        words: vec![0, 0x7ff, u64::MAX, u64::MAX - 0x7ff, 1 << 11, 3 << 11],
        consumed: 0,
    };
    assert_eq!(
        f5_uniform_53(&mut source),
        0.0,
        "bits53=0 devuelve cero exacto"
    );
    assert_eq!(
        f5_uniform_53(&mut source),
        0.0,
        "los once bits bajos no cuentan"
    );
    let maximum = f5_uniform_53(&mut source);
    assert_eq!(maximum, (TWO_POW_53 - 1) as f64 / TWO_POW_53 as f64);
    assert!(maximum < 1.0, "el U53 es abierto en uno");
    assert_eq!(f5_uniform_53(&mut source), maximum);
    assert_eq!(f5_uniform_53(&mut source), 1.0 / TWO_POW_53 as f64);
    assert_eq!(f5_uniform_53(&mut source), 3.0 / TWO_POW_53 as f64);
    assert_eq!(
        source.consumed, 6,
        "cada U53 consume exactamente una palabra"
    );

    // `f5_bits_53` es el mismo desplazamiento, sin pasar por binary64.
    let mut bits = ScriptedWords {
        words: vec![u64::MAX, 0x8000_0000_0000_07ff],
        consumed: 0,
    };
    assert_eq!(f5_bits_53(&mut bits), TWO_POW_53 - 1);
    assert_eq!(f5_bits_53(&mut bits), 1 << 52);

    // El mismo flujo derivado da el mismo U53 que su palabra publicada.
    let scenario_id = ScenarioId::parse("scenario-f5", "test").expect("scenario");
    let population_id = PopulationId::parse("population-A", "test").expect("population");
    let block_id = F5BlockId::parse("BLK_blockA", "test").expect("block");
    let site_id = F5SiteId::parse("SITE_siteA", "test").expect("site");
    let subseed = derive_f5_subseed(
        root(),
        F5RandomDecision::marginal_spectrum(&scenario_id, &population_id, &block_id, &site_id),
    )
    .expect("subseed");
    let published = subseed.local_rng().next_u64();
    let mut stream = subseed.local_rng();
    assert_eq!(
        f5_uniform_53(&mut stream),
        (published >> 11) as f64 / TWO_POW_53 as f64
    );
}

/// La categórica F5 de la longitud de un sitio indel (DTC-107), con palabras
/// literales: los pesos nulos no son alternativas; una sola alternativa
/// positiva no consume ninguna palabra; con más, consume **una** y elige el
/// primer prefijo que supera `U53·total`, de modo que los pesos no necesitan
/// sumar uno. Sin pesos positivos es un error, no un índice.
#[test]
fn the_f5_categorical_skips_zero_weights_and_rescales_by_the_total() {
    let mut untouched = ScriptedWords {
        words: vec![],
        consumed: 0,
    };
    assert_eq!(
        f5_categorical_with_source(&mut untouched, &[0.0, 0.7, 0.0]),
        Ok(1)
    );
    assert_eq!(untouched.consumed, 0, "una sola alternativa no consume");

    // Pesos 0,2 y 0,2 (total 0,4): U = 0,25 da umbral 0,1 → índice 0; U = 0,75
    // da 0,3 → índice 2. Sin reescalar por el total, U = 0,75 caería fuera de
    // todo prefijo y saldría siempre el último.
    let quarter = (1_u64 << 51) << 11;
    let three_quarters = (3_u64 << 51) << 11;
    let mut source = ScriptedWords {
        words: vec![quarter, three_quarters],
        consumed: 0,
    };
    assert_eq!(
        f5_categorical_with_source(&mut source, &[0.2, 0.0, 0.2]),
        Ok(0)
    );
    assert_eq!(
        f5_categorical_with_source(&mut source, &[0.2, 0.0, 0.2]),
        Ok(2)
    );
    assert_eq!(source.consumed, 2, "cada sorteo consume una palabra");

    let mut empty = ScriptedWords {
        words: vec![0],
        consumed: 0,
    };
    assert!(f5_categorical_with_source(&mut empty, &[0.0, 0.0]).is_err());
    assert!(f5_categorical_with_source(&mut empty, &[0.5, -0.1]).is_err());
}
