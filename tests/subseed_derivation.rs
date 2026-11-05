use genome_population_simulator::identity::{EventId, LibraryId, RepeatLocusId};
use genome_population_simulator::randomness::{
    DERIVATION_CONTEXT, DERIVATION_VERSION, F1_ACTIVE_SUBSEED_SCOPES, F2_DERIVATION_VERSION,
    F4TechnicalDecision, RootSeed, RuntimeSubseedScope, SUBSEED_CATALOG_VERSION,
    derive_f4_technical_subseed, derive_subseed,
};
use genome_population_simulator::repeat_slippage::slippage_subseed;
use sha2::{Digest, Sha256};

const ROOT: &str = "000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f";

fn decode_hex(value: &str) -> Vec<u8> {
    assert_eq!(value.len() % 2, 0, "hex literal with complete bytes");
    value
        .as_bytes()
        .chunks_exact(2)
        .map(|pair| {
            let text = std::str::from_utf8(pair).expect("hexadecimal ASCII");
            u8::from_str_radix(text, 16).expect("hexadecimal literal")
        })
        .collect()
}

fn encode_hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

fn independent_material(
    root: &[u8],
    derivation_version: u32,
    scope_name: Option<&str>,
    components: &[(&str, &str)],
) -> Vec<u8> {
    let mut result = root.to_vec();
    result.extend_from_slice(&derivation_version.to_be_bytes());
    if let Some(scope_name) = scope_name {
        result.extend_from_slice(
            &u32::try_from(scope_name.len())
                .expect("small literal scope name")
                .to_be_bytes(),
        );
        result.extend_from_slice(scope_name.as_bytes());
    }
    result.extend_from_slice(
        &u32::try_from(components.len())
            .expect("small literal component count")
            .to_be_bytes(),
    );
    for (name, value) in components {
        for bytes in [name.as_bytes(), value.as_bytes()] {
            result.extend_from_slice(
                &u32::try_from(bytes.len())
                    .expect("small literal component")
                    .to_be_bytes(),
            );
            result.extend_from_slice(bytes);
        }
    }
    result
}

fn catalog_scope_derivation_version(catalog: &str, scope_name: &str) -> u32 {
    let mapping = catalog
        .lines()
        .find_map(|line| line.strip_prefix("# scope_derivation_versions="))
        .expect("v4 declares each row derivation version");
    mapping
        .split(';')
        .find_map(|entry| {
            let (scope, version) = entry.split_once(':').expect("scope:version");
            (scope == scope_name).then(|| version.parse::<u32>().expect("u32 version"))
        })
        .expect("every catalog row has a declared derivation version")
}

fn verify_catalog_with_independent_oracle(catalog: &str, derivation_version: u32) {
    for row in catalog
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
    {
        let columns = row.split('|').collect::<Vec<_>>();
        let [
            scope_name,
            component_text,
            root_hex,
            material_hex,
            subseed_hex,
        ] = columns.as_slice()
        else {
            panic!("malformed frozen catalog row: {row}");
        };
        let components = component_text
            .split(';')
            .map(|component| component.split_once('=').expect("name=value"))
            .collect::<Vec<_>>();
        let root = decode_hex(root_hex);
        let row_derivation_version = if derivation_version == F2_DERIVATION_VERSION {
            catalog_scope_derivation_version(catalog, scope_name)
        } else {
            derivation_version
        };
        assert!(
            [DERIVATION_VERSION, F2_DERIVATION_VERSION].contains(&row_derivation_version),
            "unsupported row derivation version"
        );
        let is_v2 = row_derivation_version == F2_DERIVATION_VERSION;
        let material = independent_material(
            &root,
            row_derivation_version,
            is_v2.then_some(*scope_name),
            &components,
        );
        assert_eq!(encode_hex(&material), *material_hex);
        assert_eq!(
            encode_hex(&blake3::derive_key(DERIVATION_CONTEXT, &material)),
            *subseed_hex
        );
        for (mutated_index, (name, value)) in components.iter().enumerate() {
            let mut mutated = components.clone();
            let mutated_value = format!("{value}-mutated");
            mutated[mutated_index] = (name, &mutated_value);
            let mutated_material = independent_material(
                &root,
                row_derivation_version,
                is_v2.then_some(*scope_name),
                &mutated,
            );
            assert_ne!(
                encode_hex(&blake3::derive_key(DERIVATION_CONTEXT, &mutated_material)),
                *subseed_hex,
                "mutating {scope_name}.{name} must isolate its subseed"
            );
        }
    }
}

#[test]
fn published_catalogs_are_immutable_and_v8_has_an_independent_oracle() {
    let catalogs = [
        (
            include_bytes!("../catalogs/subseed-scopes-v1.tsv").as_slice(),
            "b6c56848b1ae48d5646dcdc515709259ea65fc5c8b6a407bf403e4da8477675d",
        ),
        (
            include_bytes!("../catalogs/subseed-scopes-v2.tsv").as_slice(),
            "c40f812d1645bb11a2e2641cc76a5b6db583f0505e246cb41a24bc0aa554ceff",
        ),
        (
            include_bytes!("../catalogs/subseed-scopes-v3.tsv").as_slice(),
            "415ead5f7083220953f3795f51da1cc464c41783174d11359d3e0e5759460066",
        ),
    ];
    for (bytes, expected_sha256) in catalogs {
        assert_eq!(encode_hex(&Sha256::digest(bytes)), expected_sha256);
        verify_catalog_with_independent_oracle(
            std::str::from_utf8(bytes).expect("published catalogs are UTF-8"),
            DERIVATION_VERSION,
        );
    }
    let v4 = include_str!("../catalogs/subseed-scopes-v4.tsv");
    assert_eq!(
        encode_hex(&Sha256::digest(v4.as_bytes())),
        "c14c582af00d309580846264184baeafc0194891c3795e3af05bc62a925fb74e"
    );
    assert!(v4.starts_with(
        "# derivation_versions=1,2\n# catalog_version=4\n# context=genome_population_simulator/v1/subseed\n"
    ));
    verify_catalog_with_independent_oracle(v4, F2_DERIVATION_VERSION);
    let v5 = include_str!("../catalogs/subseed-scopes-v5.tsv");
    assert!(v5.starts_with(
        "# derivation_versions=1,2\n# catalog_version=5\n# context=genome_population_simulator/v1/subseed\n"
    ));
    let v4_rows = v4
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect::<Vec<_>>();
    let v5_rows = v5
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(&v5_rows[..v4_rows.len()], v4_rows);
    assert_eq!(v5_rows.len(), v4_rows.len() + 1);
    verify_catalog_with_independent_oracle(v5, F2_DERIVATION_VERSION);

    let v6 = include_str!("../catalogs/subseed-scopes-v6.tsv");
    assert!(v6.starts_with(
        "# derivation_versions=1,2\n# catalog_version=6\n# context=genome_population_simulator/v1/subseed\n"
    ));
    let v6_rows = v6
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(v6_rows.len(), v5_rows.len());
    for (v5_row, v6_row) in v5_rows.iter().zip(&v6_rows) {
        if v5_row.starts_with("reference_reduction|") {
            assert!(v6_row.starts_with(
                "reference_reduction|source_reference_id=reference-main;derived_reference_id=reference-small;selector=direct_proportional_selection|"
            ));
        } else {
            assert_eq!(v6_row, v5_row);
        }
    }
    verify_catalog_with_independent_oracle(v6, F2_DERIVATION_VERSION);

    let v7 = include_str!("../catalogs/subseed-scopes-v7.tsv");
    assert_eq!(
        encode_hex(&Sha256::digest(v7.as_bytes())),
        "bddd45fdb968e312676028585333b39a05c331cdcddae6d8bffda6edad05dbf8"
    );
    assert!(v7.starts_with(
        "# derivation_versions=1,2\n# catalog_version=7\n# context=genome_population_simulator/v1/subseed\n"
    ));
    let v7_rows = v7
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(&v7_rows[..v6_rows.len()], v6_rows);
    assert_eq!(v7_rows.len(), v6_rows.len() + 1);
    assert!(
        v7_rows
            .last()
            .is_some_and(|row| row.starts_with("technical_template|"))
    );
    verify_catalog_with_independent_oracle(v7, F2_DERIVATION_VERSION);

    let v8 = include_str!("../catalogs/subseed-scopes-v8.tsv");
    assert_eq!(
        encode_hex(&Sha256::digest(v8.as_bytes())),
        "cdf431dd9cc63858788d9377cc914506013f134052b45171cba827c69d2ddbbd"
    );
    assert!(v8.starts_with(
        "# derivation_versions=1,2\n# catalog_version=8\n# context=genome_population_simulator/v1/subseed\n"
    ));
    let v8_rows = v8
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(&v8_rows[..v7_rows.len()], v7_rows);
    assert_eq!(v8_rows.len(), v7_rows.len() + 1);
    assert!(
        v8_rows
            .last()
            .is_some_and(|row| row.starts_with("technical_library_count|"))
    );
    verify_catalog_with_independent_oracle(v8, F2_DERIVATION_VERSION);

    let v9 = include_str!("../catalogs/subseed-scopes-v9.tsv");
    assert_eq!(
        encode_hex(&Sha256::digest(v9.as_bytes())),
        "f91db3043b16949ebcaa9a2db9d698006c1b26e5b8dda23c34a691d813251888"
    );
    assert!(v9.starts_with(
        "# derivation_versions=1,2\n# catalog_version=9\n# context=genome_population_simulator/v1/subseed\n"
    ));
    let v9_rows = v9
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(&v9_rows[..v8_rows.len()], v8_rows);
    assert_eq!(v9_rows.len(), v8_rows.len() + 1);
    assert!(
        v9_rows
            .last()
            .is_some_and(|row| row.starts_with("initial_repeat_allele|"))
    );
    verify_catalog_with_independent_oracle(v9, F2_DERIVATION_VERSION);

    // Huella del fichero reescrita el 05/11/2026, con decisión escrita (DTC-071,
    // nota del 03/11/2026; DTC-106; paso F2.2.29 del plan de *indels*
    // poblacionales): la regla de la etapa alfa amplía el catálogo vigente **en
    // su versión** con los cuatro ámbitos del generador de *indels* de la
    // matriz. Ninguna fila anterior cambia —lo exigen el prefijo y el oráculo de
    // abajo— y cambia también la línea `scope_derivation_versions`, que nombra
    // los ámbitos nuevos. Hasta ese día la huella era
    // `9509f6930124f09c27ba78498b79c68b8e6bcb4308c6bf163d1b346101057ee0`.
    let v10 = include_str!("../catalogs/subseed-scopes-v10.tsv");
    assert_eq!(
        encode_hex(&Sha256::digest(v10.as_bytes())),
        "dcb5ef6389e941cf2fb37c0f102ef37bcba834278c6726ca0a8776204129700f"
    );
    assert!(v10.starts_with(
        "# derivation_versions=1,2\n# catalog_version=10\n# context=genome_population_simulator/v1/subseed\n"
    ));
    let v10_rows = v10
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect::<Vec<_>>();
    assert_eq!(&v10_rows[..v9_rows.len()], v9_rows);
    // El deslizamiento biológico nació con la v10; los cuatro ámbitos del
    // generador de *indels* de la matriz se añadieron en su versión, por la
    // regla alfa (DTC-106), detrás de todas las filas anteriores.
    let appended = v10_rows[v9_rows.len()..]
        .iter()
        .map(|row| row.split('|').next().expect("scope name"))
        .collect::<Vec<_>>();
    assert_eq!(
        appended,
        [
            "initial_repeat_slippage",
            "matrix_indel_count",
            "matrix_indel_anchor_selection",
            "matrix_indel_shape",
            "matrix_insertion_content",
        ]
    );
    verify_catalog_with_independent_oracle(v10, F2_DERIVATION_VERSION);
}

/// **Los cuatro ámbitos del generador de *indels* de la matriz derivan lo que
/// dicen sus filas congeladas** (paso F2.2.29, DTC-106).
///
/// Las filas las verifica arriba el oráculo independiente —material escrito a
/// mano y BLAKE3 directo—; aquí se pide cada subsemilla por
/// [`derive_subseed`], que es la que usa el generador, para que un nombre de
/// ámbito o un componente cambiado en el código no deje la fila describiendo
/// algo que el programa ya no hace. Y cada componente aísla: cambiarlo cambia
/// la subsemilla de producción.
#[test]
fn the_matrix_indel_scopes_derive_exactly_what_their_frozen_rows_say() {
    let root = RootSeed::parse("root", ROOT).expect("frozen 256-bit root");
    let frozen = |scope_name: &str| {
        include_str!("../catalogs/subseed-scopes-v10.tsv")
            .lines()
            .find_map(|row| {
                let fields = row.split('|').collect::<Vec<_>>();
                (fields.len() == 5 && fields[0] == scope_name).then(|| fields[4].to_owned())
            })
            .expect("fila congelada del ámbito")
    };
    let pair = |scope_name: &str, scenario_id, reference_id| match scope_name {
        "matrix_indel_count" => RuntimeSubseedScope::MatrixIndelCount {
            scenario_id,
            reference_id,
        },
        _ => RuntimeSubseedScope::MatrixIndelAnchorSelection {
            scenario_id,
            reference_id,
        },
    };
    let anchor = |scope_name: &str, reference_id, sequence_id, position_1based, reference_base| {
        match scope_name {
            "matrix_indel_shape" => RuntimeSubseedScope::MatrixIndelShape {
                scenario_id: "direct",
                reference_id,
                sequence_id,
                position_1based,
                reference_base,
            },
            _ => RuntimeSubseedScope::MatrixInsertionContent {
                scenario_id: "direct",
                reference_id,
                sequence_id,
                position_1based,
                reference_base,
            },
        }
    };
    let derived = |scope| derive_subseed(root, scope).expect("subsemilla").to_hex();
    for scope_name in ["matrix_indel_count", "matrix_indel_anchor_selection"] {
        let base = derived(pair(scope_name, "direct", "reference-main"));
        assert_eq!(base, frozen(scope_name), "{scope_name}");
        assert_ne!(derived(pair(scope_name, "other", "reference-main")), base);
        assert_ne!(derived(pair(scope_name, "direct", "reference-other")), base);
    }
    for scope_name in ["matrix_indel_shape", "matrix_insertion_content"] {
        let base = derived(anchor(
            scope_name,
            "reference-main",
            "sequence-main",
            42,
            "A",
        ));
        assert_eq!(base, frozen(scope_name), "{scope_name}");
        for mutated in [
            anchor(scope_name, "reference-other", "sequence-main", 42, "A"),
            anchor(scope_name, "reference-main", "sequence-other", 42, "A"),
            anchor(scope_name, "reference-main", "sequence-main", 43, "A"),
            anchor(scope_name, "reference-main", "sequence-main", 42, "C"),
        ] {
            assert_ne!(derived(mutated), base, "{scope_name}");
        }
    }
    // Los cuatro, y los del generador de SNV, son flujos distintos aunque
    // compartan componentes.
    let all = [
        derived(pair("matrix_indel_count", "direct", "reference-main")),
        derived(pair(
            "matrix_indel_anchor_selection",
            "direct",
            "reference-main",
        )),
        derived(anchor(
            "matrix_indel_shape",
            "reference-main",
            "sequence-main",
            42,
            "A",
        )),
        derived(anchor(
            "matrix_insertion_content",
            "reference-main",
            "sequence-main",
            42,
            "A",
        )),
        derived(RuntimeSubseedScope::MatrixCandidateCount {
            scenario_id: "direct",
            reference_id: "reference-main",
        }),
        derived(RuntimeSubseedScope::MatrixLocusSelection {
            scenario_id: "direct",
            reference_id: "reference-main",
        }),
        derived(RuntimeSubseedScope::MatrixAlternateAllele {
            scenario_id: "direct",
            reference_id: "reference-main",
            sequence_id: "sequence-main",
            position_1based: 42,
            reference_base: "A",
        }),
    ];
    let distinct = all.iter().collect::<std::collections::BTreeSet<_>>();
    assert_eq!(distinct.len(), all.len());
}

/// **El ámbito del deslizamiento biológico deriva lo que su fila congelada
/// dice, y no otra cosa.**
///
/// Sin esta prueba el catálogo se comprobaría **consigo mismo**: la fila diría
/// qué componentes tiene el ámbito y nadie contrastaría que el generador los
/// usa. Renombrar uno —lo que cambia todos los abanicos y deja la fila
/// describiendo algo que el programa ya no hace— pasaría la batería entera.
///
/// La subsemilla se pide por [`slippage_subseed`], que es **la que el generador
/// usa de verdad**, no por una derivación escrita a mano junto a la aserción:
/// esa segunda forma comprobaría el catálogo contra sí mismo otra vez.
#[test]
fn the_biological_slippage_scope_derives_exactly_what_its_frozen_row_says() {
    let root = RootSeed::parse("root", ROOT).expect("frozen 256-bit root");
    let row = include_str!("../catalogs/subseed-scopes-v10.tsv")
        .lines()
        .find(|row| row.starts_with("initial_repeat_slippage|"))
        .expect("fila congelada del ámbito");
    let fields = row.split('|').collect::<Vec<_>>();
    assert_eq!(fields.len(), 5, "la fila tiene sus cinco columnas");
    assert_eq!(
        fields[1],
        "scenario_id=direct;reference_id=reference-main;locus_id=locus-main"
    );
    let derived = slippage_subseed(root, "reference-main", "locus-main")
        .expect("subsemilla del generador")
        .to_hex();
    assert_eq!(derived, fields[4], "el código y su fila congelada divergen");

    // **Y cada componente aísla de verdad.** Si alguno no entrara en el
    // material, la fila mentiría sobre qué separa un abanico de otro.
    for (name, reference_id, locus_id) in [
        ("reference_id", "reference-other", "locus-main"),
        ("locus_id", "reference-main", "locus-other"),
    ] {
        let mutated = slippage_subseed(root, reference_id, locus_id)
            .expect("subsemilla")
            .to_hex();
        assert_ne!(
            mutated, derived,
            "cambiar {name} tiene que aislar la subsemilla"
        );
    }
}

/// **El deslizamiento biológico y el tartamudeo no comparten ámbito de azar**,
/// y esta es la prueba que lo demuestra.
///
/// # Por qué esta comparación y no otra
///
/// La comprobación que parece natural —«cambiar los ciclos de PCR no cambia ni
/// un alelo de la verdad»— **no caza un ámbito compartido**: se cumple sola,
/// porque DTC-081 exige que cada decisión arranque su propio generador desde su
/// clave, de modo que un consumidor no desplaza al otro, y porque la verdad se
/// genera **antes** que las lecturas. Lo que sí caza el ámbito compartido es
/// comparar **las dos subsemillas**, que es lo que se hace aquí.
///
/// El fixture está **saturado a propósito**: la misma semilla raíz, el mismo
/// identificador para el evento y para la referencia, y el mismo locus. Con
/// todo lo demás indistinguible, lo único que puede separar las dos
/// subsemillas es el ámbito, que es justo lo que se quiere medir. Si el
/// generador pasara a derivar por el ámbito del tartamudeo, las dos coincidirían
/// y esta aserción moriría.
#[test]
fn biological_slippage_and_stutter_never_share_a_subseed() {
    let root = RootSeed::parse("root", ROOT).expect("frozen 256-bit root");
    let shared = "shared-identity";
    let event = EventId::parse(shared, "technical_event").expect("identificador de evento");
    let library =
        LibraryId::parse("LIB_EB6VHCIWUACHDO7B5IVJ5RXTCQ", "library").expect("biblioteca");
    let locus = RepeatLocusId::parse(shared, "repeat_locus").expect("locus");

    let biological = slippage_subseed(root, shared, shared).expect("subsemilla del generador");
    let stutter_bernoulli = derive_f4_technical_subseed(
        root,
        F4TechnicalDecision::stutter_bernoulli(&event, &library, 0, &locus),
    )
    .expect("subsemilla del ensayo de tartamudeo");
    let stutter_step = derive_f4_technical_subseed(
        root,
        F4TechnicalDecision::stutter_step(&event, &library, 0, &locus),
    )
    .expect("subsemilla del paso de tartamudeo");

    assert_ne!(
        biological.to_hex(),
        stutter_bernoulli.to_hex(),
        "la verdad y el ensayo de tartamudeo comparten subsemilla"
    );
    assert_ne!(
        biological.to_hex(),
        stutter_step.to_hex(),
        "la verdad y el paso de tartamudeo comparten subsemilla"
    );
    // **Control positivo**: las dos del tartamudeo sí se derivan por el mismo
    // camino y difieren solo en su decisión. Sin él, una comparación que
    // devolviera siempre «distintas» pasaría igual.
    assert_ne!(stutter_bernoulli.to_hex(), stutter_step.to_hex());
    assert_eq!(
        derive_f4_technical_subseed(
            root,
            F4TechnicalDecision::stutter_step(&event, &library, 0, &locus),
        )
        .expect("subsemilla")
        .to_hex(),
        stutter_step.to_hex(),
        "la derivación del tartamudeo tiene que ser estable"
    );
}

/// **El ámbito del sorteo de alelos de repetición deriva lo que su fila
/// congelada dice, y no otra cosa.**
///
/// Sin esta prueba, el catálogo se comprobaba **consigo mismo**: la fila decía
/// qué componentes tiene el ámbito y nadie contrastaba que el código los usara.
/// Renombrar uno —lo que cambia todos los sorteos y deja la fila describiendo
/// algo que el programa ya no hace— pasaba la batería entera sin un solo fallo.
#[test]
fn the_repeat_allele_scope_derives_exactly_what_its_frozen_row_says() {
    let root = RootSeed::parse("root", ROOT).expect("frozen 256-bit root");
    let row = include_str!("../catalogs/subseed-scopes-v9.tsv")
        .lines()
        .find(|row| row.starts_with("initial_repeat_allele|"))
        .expect("fila congelada del ámbito");
    let fields = row.split('|').collect::<Vec<_>>();
    assert_eq!(fields.len(), 5, "la fila tiene sus cinco columnas");
    assert_eq!(
        fields[1],
        "scenario_id=direct;reference_id=reference-main;population_id=population-main;\
individual_id=individual-main;copy_index=1;locus_id=locus-main"
    );
    let derived = derive_subseed(
        root,
        RuntimeSubseedScope::InitialRepeatAllele {
            scenario_id: "direct",
            reference_id: "reference-main",
            population_id: "population-main",
            individual_id: "individual-main",
            copy_index: 1,
            locus_id: "locus-main",
        },
    )
    .expect("subsemilla del sorteo")
    .to_hex();
    assert_eq!(derived, fields[4], "el código y su fila congelada divergen");

    // **Y cada componente aísla de verdad.** Cambiar uno solo tiene que mover la
    // subsemilla; si alguno no entrara en el material, la fila mentiría sobre
    // qué separa un sorteo de otro.
    let variants = [
        ("individual_id", "individual-other"),
        ("locus_id", "locus-other"),
        ("population_id", "population-other"),
        ("reference_id", "reference-other"),
    ];
    for (name, value) in variants {
        let mutated = derive_subseed(
            root,
            RuntimeSubseedScope::InitialRepeatAllele {
                scenario_id: "direct",
                reference_id: if name == "reference_id" {
                    value
                } else {
                    "reference-main"
                },
                population_id: if name == "population_id" {
                    value
                } else {
                    "population-main"
                },
                individual_id: if name == "individual_id" {
                    value
                } else {
                    "individual-main"
                },
                copy_index: 1,
                locus_id: if name == "locus_id" {
                    value
                } else {
                    "locus-main"
                },
            },
        )
        .expect("subsemilla")
        .to_hex();
        assert_ne!(
            mutated, derived,
            "cambiar {name} tiene que aislar la subsemilla"
        );
    }
    let other_copy = derive_subseed(
        root,
        RuntimeSubseedScope::InitialRepeatAllele {
            scenario_id: "direct",
            reference_id: "reference-main",
            population_id: "population-main",
            individual_id: "individual-main",
            copy_index: 0,
            locus_id: "locus-main",
        },
    )
    .expect("subsemilla")
    .to_hex();
    assert_ne!(
        other_copy, derived,
        "las dos copias de un diploide sortean aparte"
    );
}

#[test]
fn f1_runtime_scopes_remain_on_derivation_v1_and_match_active_catalog_v10() {
    let root = RootSeed::parse("root", ROOT).expect("frozen 256-bit root");
    assert_eq!(DERIVATION_VERSION, 1);
    assert_eq!(SUBSEED_CATALOG_VERSION, "10");
    assert_eq!(
        derive_subseed(
            root,
            RuntimeSubseedScope::ReferenceGeneration {
                reference_id: "reference-main",
            },
        )
        .expect("generation subseed")
        .to_hex(),
        "8a933c0e70340b518294b23a825ae36c75b3160ca824fa739ca19adcb47fd5a4"
    );
    assert_eq!(
        derive_subseed(
            root,
            RuntimeSubseedScope::ReferenceReduction {
                source_reference_id: "reference-main",
                derived_reference_id: "reference-small",
            },
        )
        .expect("reduction subseed")
        .to_hex(),
        "20c4a19ada8e8cdfce862db5b3423fd8250be2a61cf83321b4a6fb9210963169"
    );
    let active_row = include_str!("../catalogs/subseed-scopes-v10.tsv")
        .lines()
        .find(|row| row.starts_with("reference_reduction|"))
        .expect("active reduction catalog row");
    assert!(active_row.contains("selector=direct_proportional_selection"));
    assert!(
        active_row.ends_with("20c4a19ada8e8cdfce862db5b3423fd8250be2a61cf83321b4a6fb9210963169")
    );
}

fn v4_catalog_subseed(scope_name: &str) -> &str {
    include_str!("../catalogs/subseed-scopes-v4.tsv")
        .lines()
        .find_map(|row| {
            let fields = row.split('|').collect::<Vec<_>>();
            if fields.len() == 5 && fields[0] == scope_name {
                Some(fields[4])
            } else {
                None
            }
        })
        .expect("frozen v4 vector")
}

fn v5_catalog_subseed(scope_name: &str) -> &str {
    include_str!("../catalogs/subseed-scopes-v5.tsv")
        .lines()
        .find_map(|row| {
            let fields = row.split('|').collect::<Vec<_>>();
            if fields.len() == 5 && fields[0] == scope_name {
                Some(fields[4])
            } else {
                None
            }
        })
        .expect("frozen v5 vector")
}

#[test]
fn every_f2_runtime_scope_matches_its_frozen_v4_or_v5_vector() {
    let root = RootSeed::parse("root", ROOT).expect("frozen 256-bit root");
    let vectors = [
        (
            "matrix_candidate_count",
            RuntimeSubseedScope::MatrixCandidateCount {
                scenario_id: "direct",
                reference_id: "reference-main",
            },
        ),
        (
            "matrix_locus_selection",
            RuntimeSubseedScope::MatrixLocusSelection {
                scenario_id: "direct",
                reference_id: "reference-main",
            },
        ),
        (
            "matrix_alternate_allele",
            RuntimeSubseedScope::MatrixAlternateAllele {
                scenario_id: "direct",
                reference_id: "reference-main",
                sequence_id: "sequence-main",
                position_1based: 42,
                reference_base: "A",
            },
        ),
        (
            "matrix_exact_assignment",
            RuntimeSubseedScope::MatrixExactAssignment {
                scenario_id: "direct",
                reference_id: "reference-main",
                population_id: "population-main",
            },
        ),
        (
            "matrix_frequency_component",
            RuntimeSubseedScope::MatrixFrequencyComponent {
                scenario_id: "direct",
                reference_id: "reference-main",
                population_id: "population-main",
                variant_id: "variant-main",
            },
        ),
        (
            "matrix_frequency_value",
            RuntimeSubseedScope::MatrixFrequencyValue {
                scenario_id: "direct",
                reference_id: "reference-main",
                population_id: "population-main",
                variant_id: "variant-main",
            },
        ),
        (
            "indel_count",
            RuntimeSubseedScope::IndelCount {
                scenario_id: "direct",
                reference_id: "reference-main",
                individual_id: "individual-main",
                sequence_id: "sequence-main",
                variant_class: "insertion",
                spatial_scope_id: "global",
            },
        ),
        (
            "indel_position",
            RuntimeSubseedScope::IndelPosition {
                scenario_id: "direct",
                reference_id: "reference-main",
                individual_id: "individual-main",
                sequence_id: "sequence-main",
                variant_class: "insertion",
                spatial_scope_id: "global",
            },
        ),
        (
            "insertion_content",
            RuntimeSubseedScope::InsertionContent {
                scenario_id: "direct",
                reference_id: "reference-main",
                individual_id: "individual-main",
                sequence_id: "sequence-main",
                spatial_scope_id: "global",
                event_index: 0,
            },
        ),
        (
            "initial_genotype",
            RuntimeSubseedScope::InitialGenotype {
                scenario_id: "direct",
                reference_id: "reference-main",
                population_id: "population-main",
                individual_id: "individual-main",
                sequence_id: "sequence-main",
                position_1based: 42,
                reference_base: "A",
                alternate_alleles: "C,G",
            },
        ),
        (
            "initial_phase",
            RuntimeSubseedScope::InitialPhase {
                scenario_id: "direct",
                reference_id: "reference-main",
                population_id: "population-main",
                individual_id: "individual-main",
                variant_id: "variant-main",
            },
        ),
    ];
    for (scope_name, scope) in vectors {
        assert_eq!(
            derive_subseed(root, scope).expect("F2 subseed").to_hex(),
            v4_catalog_subseed(scope_name),
            "{scope_name}"
        );
    }
    assert_eq!(
        derive_subseed(
            root,
            RuntimeSubseedScope::InitialPhaseLocus {
                scenario_id: "direct",
                reference_id: "reference-main",
                population_id: "population-main",
                individual_id: "individual-main",
                sequence_id: "sequence-main",
                position_1based: 42,
                reference_base: "C",
                alternate_alleles: "A,G",
            },
        )
        .expect("F2.3 phase subseed")
        .to_hex(),
        v5_catalog_subseed("initial_phase_locus")
    );
}

#[test]
fn derivation_is_repeatable_and_generation_and_reduction_are_isolated() {
    let root = RootSeed::from_bytes([11; 32]);
    let generation = |reference_id| {
        derive_subseed(
            root,
            RuntimeSubseedScope::ReferenceGeneration { reference_id },
        )
        .expect("generation subseed")
    };
    let reduction = |derived_reference_id| {
        derive_subseed(
            root,
            RuntimeSubseedScope::ReferenceReduction {
                source_reference_id: "reference-main",
                derived_reference_id,
            },
        )
        .expect("reduction subseed")
    };

    assert_eq!(generation("reference-main"), generation("reference-main"));
    assert_eq!(reduction("reference-small"), reduction("reference-small"));

    let unchanged_reduction = reduction("reference-small");
    assert_ne!(generation("reference-main"), generation("reference-other"));
    assert_eq!(reduction("reference-small"), unchanged_reduction);

    let unchanged_generation = generation("reference-main");
    assert_ne!(reduction("reference-small"), reduction("reference-other"));
    assert_eq!(generation("reference-main"), unchanged_generation);
}

#[test]
fn every_active_scope_owns_a_fresh_local_chacha12_stream() {
    let root = RootSeed::from_bytes([7; 32]);
    let generation = derive_subseed(
        root,
        RuntimeSubseedScope::ReferenceGeneration {
            reference_id: "reference-main",
        },
    )
    .expect("generation subseed");
    let reduction = derive_subseed(
        root,
        RuntimeSubseedScope::ReferenceReduction {
            source_reference_id: "reference-main",
            derived_reference_id: "reference-small",
        },
    )
    .expect("reduction subseed");

    let mut first = generation.local_rng();
    let mut repeated = generation.local_rng();
    let generation_values = [first.next_u64(), first.next_u64(), first.next_u64()];
    assert_eq!(
        generation_values,
        [
            repeated.next_u64(),
            repeated.next_u64(),
            repeated.next_u64(),
        ]
    );
    let mut reduction_rng = reduction.local_rng();
    assert_ne!(generation_values[0], reduction_rng.next_u64());
}

#[test]
fn the_f1_runtime_catalog_is_closed_to_exactly_two_consumers() {
    assert_eq!(
        F1_ACTIVE_SUBSEED_SCOPES,
        ["reference_generation", "reference_reduction"]
    );
}
