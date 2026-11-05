use std::path::Path;

use genome_population_simulator::adapters::{
    admit_toml_header, parse_declared_f5_general, parse_declared_f5_scenario,
    validate_declared_f5_pair,
};
use genome_population_simulator::configuration::ExpectedConfigKind;
use sha2::Digest;

const HASH: &str = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";

fn general(seed: &str) -> String {
    format!(
        "config_kind = \"general\"\nschema_version = \"3\"\nseed = \"{seed}\"\nploidy = 2\nreference_id = \"ref\"\nreference_path = \"references/ref.fa\"\nreference_sha256 = \"{HASH}\"\n\n[f5_scenario]\nscenario_id = \"scenario\"\nscenario_path = \"scenarios/scenario.toml\"\n"
    )
}

fn scenario(extra: &str) -> String {
    format!(
        "config_kind = \"f5_scenario\"\nschema_version = \"1\"\nscenario_id = \"scenario\"\nfounder_count = 2\n\n[f5]\nprofile_metadata_path = \"profiles/profile.metadata.json\"\nprofile_metadata_sha256 = \"{HASH}\"\nblock_count = 1\n{extra}\n[[subpopulations]]\npopulation_id = \"P1\"\nindividual_count = 2\nfounder_ids = [\"I1\", \"I2\"]\n"
    )
}

fn parse_pair(general_source: &str, scenario_source: &str) -> Result<(), String> {
    let general = parse_declared_f5_general(
        admit_toml_header(
            Path::new("authoring/general.toml"),
            general_source.as_bytes().to_vec(),
            ExpectedConfigKind::F5General,
        )
        .map_err(|error| error.render_human())?,
    )
    .map_err(|error| error.render_human())?;
    let scenario = parse_declared_f5_scenario(
        admit_toml_header(
            Path::new("authoring/scenarios/scenario.toml"),
            scenario_source.as_bytes().to_vec(),
            ExpectedConfigKind::F5Scenario,
        )
        .map_err(|error| error.render_human())?,
    )
    .map_err(|error| error.render_human())?;
    validate_declared_f5_pair(&general, &scenario).map_err(|error| error.render_human())
}

fn parse_scenario(scenario_source: &str) -> Result<(), String> {
    parse_declared_f5_scenario(
        admit_toml_header(
            Path::new("authoring/scenarios/scenario.toml"),
            scenario_source.as_bytes().to_vec(),
            ExpectedConfigKind::F5Scenario,
        )
        .map_err(|error| error.render_human())?,
    )
    .map(|_| ())
    .map_err(|error| error.render_human())
}

#[test]
fn admits_minimal_closed_f5_pair() {
    assert!(parse_pair(&general(&"a".repeat(64)), &scenario("")).is_ok());
}

#[test]
fn rejects_legacy_general_and_noncanonical_paths() {
    let legacy =
        general(&"a".repeat(64)).replace("schema_version = \"3\"", "schema_version = \"2\"");
    assert!(
        admit_toml_header(
            Path::new("general.toml"),
            legacy.into_bytes(),
            ExpectedConfigKind::F5General
        )
        .is_err()
    );
    let escaped = general(&"a".repeat(64)).replace("scenarios/scenario.toml", "../scenario.toml");
    assert!(parse_pair(&escaped, &scenario("")).is_err());
}

#[test]
fn all_f5_links_reject_noncanonical_path_spellings_in_toml() {
    let invalid_paths = [
        "scenarios//scenario.toml",
        "scenarios/./scenario.toml",
        "scenarios/.",
        "scenarios/",
        "scenarios/../scenario.toml",
        "/scenarios/scenario.toml",
        "scenarios\\scenario.toml",
        "scenarios/scenario file.toml",
    ];

    for invalid in invalid_paths {
        let invalid_general = general(&"a".repeat(64)).replace("scenarios/scenario.toml", invalid);
        assert!(
            parse_pair(&invalid_general, &scenario("")).is_err(),
            "general→scenario must reject {invalid:?}"
        );

        let invalid_reference = general(&"a".repeat(64)).replace("references/ref.fa", invalid);
        assert!(
            parse_pair(&invalid_reference, &scenario("")).is_err(),
            "general→reference must reject {invalid:?}"
        );

        let invalid_profile = scenario("").replace("profiles/profile.metadata.json", invalid);
        assert!(
            parse_pair(&general(&"a".repeat(64)), &invalid_profile).is_err(),
            "scenario→profile must reject {invalid:?}"
        );

        let invalid_mask = scenario(&format!(
            "excluded_regions_path = \"{invalid}\"\nexcluded_regions_sha256 = \"{HASH}\"\n"
        ));
        assert!(
            parse_pair(&general(&"a".repeat(64)), &invalid_mask).is_err(),
            "scenario→optional mask must reject {invalid:?}"
        );
    }
}

#[test]
fn scenario_u64_fields_accept_max_and_reject_max_plus_one_in_toml() {
    const MAX: &str = "18446744073709551615";
    const MAX_PLUS_ONE: &str = "18446744073709551616";

    for (field, original) in [
        ("founder_count", "founder_count = 2"),
        ("covered_bases", "block_count = 1"),
        ("individual_count", "individual_count = 2"),
    ] {
        let max_assignment = format!("{field} = {MAX}");
        let admitted = scenario("").replace(original, &max_assignment);
        assert!(
            parse_scenario(&admitted).is_ok(),
            "{field} must accept u64::MAX"
        );

        let overflow_assignment = format!("{field} = {MAX_PLUS_ONE}");
        let rejected = scenario("").replace(original, &overflow_assignment);
        assert!(
            parse_scenario(&rejected).is_err(),
            "{field} must reject u64::MAX + 1"
        );
    }
}

#[test]
fn rejects_target_mask_founder_and_f_inconsistencies() {
    assert!(parse_pair(&general(&"a".repeat(64)), &scenario("covered_bases = 2\n")).is_err());
    assert!(
        parse_pair(
            &general(&"a".repeat(64)),
            &scenario("excluded_regions_path = \"mask.bed\"\n")
        )
        .is_err()
    );
    assert!(parse_pair(&general(&"a".repeat(64)), &scenario("founder_count = 3\n")).is_err());
    let haploid = general(&"a".repeat(64)).replace("ploidy = 2", "ploidy = 1");
    assert!(parse_pair(&haploid, &scenario("inbreeding_f = 0.2\n")).is_err());
}

#[test]
fn coverage_fraction_uses_the_exact_decimal_literal_and_override_is_u32() {
    for literal in ["0.1", "0.000000000000000001", "1.0", "1.000000000000000000"] {
        let candidate = scenario(&format!("block_count = 1\ncoverage_fraction = {literal}\n"))
            .replace("block_count = 1\nblock_count = 1\n", "");
        assert!(
            parse_pair(&general(&"a".repeat(64)), &candidate).is_ok(),
            "must admit {literal}"
        );
    }

    for literal in ["0.0", "1.000000000000000001", "1.1", "+0.5", "-0.5", "1e-1"] {
        let candidate = scenario(&format!("block_count = 1\ncoverage_fraction = {literal}\n"))
            .replace("block_count = 1\nblock_count = 1\n", "");
        assert!(
            parse_pair(&general(&"a".repeat(64)), &candidate).is_err(),
            "must reject {literal}"
        );
    }

    let oversized = scenario("").replace(
        "founder_ids = [\"I1\", \"I2\"]\n",
        "founder_ids = [\"I1\", \"I2\"]\n\n[[sampling_overrides]]\npopulation_id = \"P1\"\nblock_index = 4294967296\nmode = \"probabilistic\"\n",
    );
    assert!(parse_pair(&general(&"a".repeat(64)), &oversized).is_err());
}

#[test]
fn rejects_unknown_fields_duplicate_founders_and_noncanonical_seed() {
    assert!(parse_pair(&general(&"A".repeat(64)), &scenario("")).is_err());
    assert!(parse_pair(&general(&"a".repeat(64)), &scenario("mystery = true\n")).is_err());
    let duplicated = scenario("").replace("[\"I1\", \"I2\"]", "[\"I1\", \"I1\"]");
    assert!(parse_pair(&general(&"a".repeat(64)), &duplicated).is_err());
}

#[test]
fn approved_versioned_contract_artifacts_remain_byte_for_byte_pinned() {
    let schemas = [
        (
            &include_bytes!("../schemas/config-general-v2.schema.json")[..],
            // Retocada a propósito el 05/11/2026 (DTC-106, regla de la etapa
            // alfa; entrega 4 del plan de indels poblacionales): admite la
            // tabla `[population_snvs.generate.indels]`, con el mismo campo de
            // cantidad que el padre. Era
            // 29bd4aeec6663f7a7f08095a075e4a71ffca216a803d8aa4f35c0d5130c84740.
            "09c671b2a0cd1a7876997d9717386355a94f03e15a1b8c612606c70f417c7d30",
        ),
        // Retocada a propósito el 03/11/2026 (DTC-105 y la nota de esa fecha
        // de la arquitectura, regla de la etapa alfa): la auditoría de
        // normalización admite alelos de varias bases y la posición y el `ref`
        // propios de una fila de un locus compuesto. Era
        // 1647da1cda5c512182dd7d9565c36d7dd6497e208c08acf6760efc0a2c3b5d3a.
        (
            &include_bytes!("../schemas/effective-config-v4.schema.json")[..],
            // Y otra vez el 03/11/2026, en la entrega 2 del plan de indels
            // poblacionales (DTC-105, regla de la etapa alfa): las
            // estadísticas por locus llevan el `ref` del tramo del locus
            // compuesto y cada alelo expresado sobre él, cadenas de A/C/G/T
            // en lugar del enumerado de una base. Era
            // fdc9f9af28bee02adf2e0ecaa9230f9db736de6228c03b68e699c8336c7a9553.
            // Y el 05/11/2026, en la entrega 4 del plan de indels poblacionales
            // (DTC-106, REQ-MAN-91, regla de la etapa alfa): el enlace de la
            // matriz admite el bloque `generated_indels` de una matriz
            // generada con indels. Era
            // 735ff7bd613c75b7cd58549bb4aa1680de6a788a5527750fbd887d693c51bff8.
            // Y otra vez el 05/11/2026, en la segunda ronda de la entrega 4: el
            // bloque `generated_indels` se cierra (recuento exacto entero,
            // cuatro limitaciones, longitud máxima 49). Era
            // a8ebcc632998e4a47122a8bc1980981cf3dfde5f1656cb08993db36d2434ce20.
            // Y otra vez el 05/11/2026, en la verificación de la entrega 4: el
            // bloque `generated_indels` publica cinco limitaciones (la quinta, la
            // cota del locus compuesto, decidida por el responsable). Era
            // 21185e7718964ca2305150b9dc8374b0be9221dd8a11bf97a7c2e34df6d43ba5.
            "84fb721736b977377ba4bd4c66318ea1c96843aa66b3253ecc19d695157609e3",
        ),
        // Cambiada a propósito el 12/10/2026 (DT-041), como excepción expresa a
        // su inmutabilidad (DTC-089): admite el perfil con PCR con el catálogo
        // v5, que es lo que publica toda ejecución amplificada sin loci. Era
        // ada06880f5766c835a8f29609e3af1a969b40ff4423e0723f4829efb148f7b41.
        // Y otra vez el 03/11/2026, por la misma razón que la configuración
        // efectiva v4 (DTC-105): era
        // d493bd74ff0c11cfe5ebaa1bfd430e6dddc125e8ca0a3741f4f37f2fdc0c0370.
        (
            &include_bytes!("../schemas/manifest-general-v4.schema.json")[..],
            // Y una tercera vez el 03/11/2026, por la misma razón que la
            // efectiva v4 en la entrega 2 (estadísticas por locus compuesto,
            // DTC-105): era
            // 57893469f161aeacccaa35d273dcdac0a140097c18bb98452ca59a0d21857c9f.
            // Y una cuarta vez el 05/11/2026, por la misma razón que la
            // efectiva v4 en la entrega 4 (bloque `generated_indels`,
            // DTC-106): era
            // 8c7941beb1b089c79d2ce6d6d649282cbf8ef70c01f22c8cb2caa8785cc67e44.
            // Y una quinta vez el 05/11/2026, por la misma razón que la
            // efectiva v4 en la segunda ronda de la entrega 4: era
            // a6bc64667bc2afa45bd791ff926e259099ad3602300d5a1771b5a39268263da0.
            // Y otra vez el 05/11/2026, en la verificación de la entrega 4: el
            // bloque `generated_indels` publica cinco limitaciones (la quinta, la
            // cota del locus compuesto, decidida por el responsable). Era
            // 52caa32f9ff329cb6889d6ca3dbcb28feb6b94892cc7c7581c8ac826ee176823.
            "1354112ae370bb59e435ca2ddadb194d09e8eef9e4405ad0d2954b4d5b470f2b",
        ),
        (
            &include_bytes!("../schemas/truth-v1.schema.json")[..],
            "e3d49abd11447370d34e4acf29b755a288fb310641474218086ed60099233fd7",
        ),
        (
            &include_bytes!("../catalogs/diagnostics-v3.tsv")[..],
            "6e8a8fa3c8c1306ed360bad6de402649020d109a10fc0c5b4072d47df66f64f9",
        ),
    ];
    for (bytes, expected) in schemas {
        assert_eq!(format!("{:x}", sha2::Sha256::digest(bytes)), expected);
    }
}

/// Los tres presupuestos admiten su techo exacto, rechazan el siguiente y
/// siguen dejándose reducir.
///
/// DTC-089 permite reducir y prohíbe ampliar. Tras subir los dos primeros
/// techos —2^28→2^32 unidades y 2^30→2^33 bytes de trabajo el 2026-09-13— no
/// bastaba con que el preflight aceptase más: el lector del TOML llevaba su
/// propia copia decimal del máximo y habría seguido rechazando en la
/// admisión un escenario que el preflight ya admite.
///
/// La prueba discrimina en las dos direcciones: con el techo viejo el caso
/// «techo exacto» falla, y sin la guarda de `require_limit` falla el caso
/// «techo+1». El diagnóstico se contrasta contra el rango citado, no contra
/// su mera existencia.
#[test]
fn the_three_budget_ceilings_admit_their_value_and_reject_the_next_one() {
    use genome_population_simulator::f5_preflight::{
        F5_HARD_OPERATION_LIMIT, F5_HARD_OUTPUT_LIMIT, F5_HARD_WORKING_MEMORY_LIMIT,
    };

    let ceilings = [
        (
            "max_operation_units",
            F5_HARD_OPERATION_LIMIT,
            4_294_967_296_u64,
        ),
        (
            "max_working_memory_bytes",
            F5_HARD_WORKING_MEMORY_LIMIT,
            8_589_934_592,
        ),
        ("max_output_bytes", F5_HARD_OUTPUT_LIMIT, 2_147_483_648),
    ];
    for (field, ceiling, literal) in ceilings {
        // El techo vigente es el que el contrato publica: si la constante se
        // moviese sin mover DTC-089 y los esquemas, esta igualdad lo delata.
        assert_eq!(ceiling, literal, "{field}: techo distinto del contratado");

        assert!(
            parse_scenario(&scenario(&format!("{field} = 1\n"))).is_ok(),
            "{field}: reducir el presupuesto sigue siendo legítimo"
        );
        assert!(
            parse_scenario(&scenario(&format!("{field} = {ceiling}\n"))).is_ok(),
            "{field}: el techo exacto debe admitirse"
        );
        let error = parse_scenario(&scenario(&format!("{field} = {}\n", ceiling + 1)))
            .expect_err("declarar por encima del techo es configuración inválida");
        assert!(
            error.contains(&format!("1..={ceiling}")),
            "{field}: el diagnóstico debe citar el rango, y dijo: {error}"
        );
        assert!(
            parse_scenario(&scenario(&format!("{field} = 0\n"))).is_err(),
            "{field}: cero no es un presupuesto"
        );
    }
}
