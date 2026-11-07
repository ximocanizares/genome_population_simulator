//! Adaptador TOML cerrado para la configuración general mínima de F1.

use std::path::Path;
use std::sync::Arc;

use toml::de::{DeTable, DeValue};

use crate::configuration::{
    AdmittedToml, ConfigKind, DeclaredCompositionValue, DeclaredDetectionRegion,
    DeclaredDirectEvent, DeclaredEfficiencyClass, DeclaredF5GeneralConfig,
    DeclaredF5SamplingOverride, DeclaredF5Scenario, DeclaredF5Subpopulation, DeclaredF5Target,
    DeclaredGcCurveKnot, DeclaredGeneralConfig, DeclaredGeneratedIndels, DeclaredInitialPopulation,
    DeclaredNumber, DeclaredPcr, DeclaredPcrStutter, DeclaredPerCycleSlip, DeclaredPopulationSnvs,
    DeclaredPopulationSnvsGeneration, DeclaredPopulationSnvsPopulation,
    DeclaredPopulationSnvsRegion, DeclaredRandomRepeatMotif, DeclaredRandomRepeats,
    DeclaredReducedReference, DeclaredReductionTarget, DeclaredReference, DeclaredReferenceSource,
    DeclaredRepeatAdmission, DeclaredRepeatAllele, DeclaredRepeatDetection,
    DeclaredRepeatInterruption, DeclaredRepeatLocus, DeclaredRepeatSlippage, DeclaredSequence,
    DeclaredStutter, DeclaredStutterLocusRate, DeclaredStutterMotifRate, DeclaredStutterStep,
    DeclaredTechnicalEvent, DeclaredTechnicalEventTarget, DeclaredTechnicalLibrary,
    DeclaredVcfOutput, ExpectedConfigKind, Located, SequenceClass, SourceLocation, semantic_error,
};
use crate::diagnostics::Diagnostic;
use crate::f5_preflight::{
    F5_HARD_OPERATION_LIMIT, F5_HARD_OUTPUT_LIMIT, F5_HARD_WORKING_MEMORY_LIMIT,
};

pub fn admit_toml_header(
    path: &Path,
    bytes: Vec<u8>,
    expected: ExpectedConfigKind,
) -> Result<AdmittedToml, Diagnostic> {
    let source = std::str::from_utf8(&bytes).map_err(|error| {
        Diagnostic::configuration(
            "GPS-CONF-001",
            "El documento de configuración no tiene sintaxis TOML válida.",
        )
        .with("path", path.display().to_string())
        .with(
            "location",
            SourceLocation::from_offset(&bytes, error.valid_up_to()).to_string(),
        )
        .with("detail", error.to_string())
    })?;
    let parsed = DeTable::parse(source).map_err(|error| {
        let span = error.span().unwrap_or(0..0);
        let (code, message) = if error.message().contains("duplicate key") {
            (
                "GPS-CONF-007",
                "La configuración repite una clave o un campo.",
            )
        } else {
            (
                "GPS-CONF-001",
                "El documento de configuración no tiene sintaxis TOML válida.",
            )
        };
        let mut diagnostic = Diagnostic::configuration(code, message)
            .with("path", path.display().to_string())
            .with(
                "location",
                SourceLocation::from_span(&bytes, span.clone()).to_string(),
            )
            .with("detail", error.to_string());
        if code == "GPS-CONF-007" {
            let field = source.get(span.clone()).unwrap_or("<unknown>").trim();
            diagnostic = diagnostic.with("field", field).with(
                "locations",
                format!(
                    "{}; {}",
                    SourceLocation::from_offset(&bytes, source.find(field).unwrap_or(span.start)),
                    SourceLocation::from_span(&bytes, span)
                ),
            );
        }
        diagnostic
    })?;
    let table = parsed.get_ref();
    let kind_value = table.get("config_kind").ok_or_else(|| {
        Diagnostic::configuration(
            "GPS-CONF-002",
            "Falta el discriminador de clase del documento.",
        )
        .with("path", path.display().to_string())
        .with("field", "config_kind")
    })?;
    let kind_text = kind_value.get_ref().as_str().ok_or_else(|| {
        invalid_kind(
            path,
            kind_value.get_ref(),
            expected,
            &bytes,
            kind_value.span(),
        )
    })?;
    let kind = ConfigKind::parse(kind_text)
        .filter(|kind| expected.accepts(*kind))
        .ok_or_else(|| {
            invalid_kind(
                path,
                kind_value.get_ref(),
                expected,
                &bytes,
                kind_value.span(),
            )
        })?;
    let version_value = table.get("schema_version").ok_or_else(|| {
        Diagnostic::configuration("GPS-CONF-004", "Falta la versión de esquema del documento.")
            .with("path", path.display().to_string())
            .with("field", "schema_version")
    })?;
    // DTC-082 activa atómicamente la frontera de autoría F4: el runtime no
    // conserva lectores de TOML general v1 cuando ya puede producir PE real.
    let accepted_version = match expected {
        ExpectedConfigKind::General => "2,4",
        ExpectedConfigKind::GeneralDispatch => "2,3,4",
        ExpectedConfigKind::F5General => "3",
        ExpectedConfigKind::F5Scenario => "1",
    };
    let accepted = match expected {
        ExpectedConfigKind::GeneralDispatch => {
            matches!(version_value.get_ref().as_str(), Some("2" | "3" | "4"))
        }
        // La ruta general admite el v2 histórico y el v4 que abre este trabajo.
        // El v4 es una **extensión** del v2: todo documento v2 válido lo sigue
        // siendo sin cambiar un byte, y solo el v4 puede declarar repeticiones.
        ExpectedConfigKind::General => {
            matches!(version_value.get_ref().as_str(), Some("2" | "4"))
        }
        _ => version_value.get_ref().as_str() == Some(accepted_version),
    };
    if !accepted {
        return Err(Diagnostic::configuration(
            "GPS-CONF-005",
            "La versión de esquema declarada no está admitida.",
        )
        .with("path", path.display().to_string())
        .with("found", render_toml_value(version_value.get_ref()))
        .with("accepted", accepted_version)
        .with(
            "location",
            SourceLocation::from_span(&bytes, version_value.span()).to_string(),
        ));
    }
    Ok(AdmittedToml::new(
        path.to_path_buf(),
        Arc::from(bytes),
        kind,
    ))
}

/// La cabecera ya fue admitida por la frontera de CLI; por ello este lector
/// pequeño no vuelve a decidir errores de sintaxis ni de discriminador.
pub fn admitted_is_f5_general_v3(admitted: &AdmittedToml) -> bool {
    let source = std::str::from_utf8(admitted.bytes()).expect("admitted TOML is UTF-8");
    let parsed = DeTable::parse(source).expect("admitted TOML remains parseable");
    parsed
        .get_ref()
        .get("schema_version")
        .and_then(|value| value.get_ref().as_str())
        .is_some_and(|version| version == "3")
}

fn invalid_kind(
    path: &Path,
    found: &DeValue<'_>,
    expected: ExpectedConfigKind,
    bytes: &[u8],
    span: std::ops::Range<usize>,
) -> Diagnostic {
    Diagnostic::configuration(
        "GPS-CONF-003",
        "La clase declarada del documento no está admitida en esta frontera.",
    )
    .with("path", path.display().to_string())
    .with("field", "config_kind")
    .with("found", render_toml_value(found))
    .with("accepted", expected.as_str())
    .with(
        "location",
        SourceLocation::from_span(bytes, span).to_string(),
    )
}

fn render_toml_value(value: &DeValue<'_>) -> String {
    value
        .as_str()
        .map_or_else(|| value.type_str().to_owned(), ToOwned::to_owned)
}

pub fn parse_declared_config(admitted: AdmittedToml) -> Result<DeclaredGeneralConfig, Diagnostic> {
    let source = std::str::from_utf8(admitted.bytes()).map_err(|error| {
        semantic_error(&admitted, "document", format!("UTF-8 inválido: {error}"))
    })?;
    let parsed = DeTable::parse(source)
        .map_err(|error| semantic_error(&admitted, "document", error.to_string()))?;
    let table = parsed.get_ref();
    check_unknown(
        &admitted,
        table,
        &[
            "config_kind",
            "schema_version",
            "seed",
            "ploidy",
            "normalization_tolerance",
            "reference",
            "reduced_references",
            "population_snvs",
            "initial_populations",
            "direct_events",
            "vcf_output",
            "technical_event",
        ],
    )?;
    let seed = optional_located_string(&admitted, table, "seed")?;
    let ploidy = optional_located_u64(&admitted, table, "ploidy")?;
    let normalization_tolerance = optional_number(&admitted, table, "normalization_tolerance")?;
    let document_version = table
        .get("schema_version")
        .and_then(|value| value.get_ref().as_str())
        .unwrap_or("2")
        .to_owned();
    let declares_repeats = document_version == "4";
    let reference = parse_reference(
        &admitted,
        required_table(&admitted, table, "reference")?,
        declares_repeats,
    )?;
    let reduced = parse_reduced_references(&admitted, table)?;
    let population_snvs = parse_population_snvs(&admitted, table)?;
    let initial_populations = parse_initial_populations(&admitted, table)?;
    let direct_events = parse_direct_events(&admitted, table)?;
    let vcf_output = parse_vcf_output(&admitted, table)?;
    let technical_event = parse_technical_event(&admitted, table, declares_repeats)?;
    Ok(DeclaredGeneralConfig::new(
        admitted,
        seed,
        ploidy,
        normalization_tolerance,
        reference,
        reduced,
        population_snvs,
    )
    .with_document_version(document_version)
    .with_initial_populations(initial_populations)
    .with_direct_events(direct_events)
    .with_vcf_output(vcf_output)
    .with_technical_event(technical_event))
}

/// Lee el general v3 cerrado de F5. No comparte el lector v2: admitir v3 por
/// la ruta F1--F4 permitiría mezclar contratos de autoría incompatibles.
pub fn parse_declared_f5_general(
    admitted: AdmittedToml,
) -> Result<DeclaredF5GeneralConfig, Diagnostic> {
    if admitted.kind() != ConfigKind::General {
        return Err(semantic_error(
            &admitted,
            "config_kind",
            "F5 exige un documento general",
        ));
    }
    let source = std::str::from_utf8(admitted.bytes())
        .map_err(|error| semantic_error(&admitted, "document", error.to_string()))?;
    let parsed = DeTable::parse(source)
        .map_err(|error| semantic_error(&admitted, "document", error.to_string()))?;
    let table = parsed.get_ref();
    check_unknown(
        &admitted,
        table,
        &[
            "config_kind",
            "schema_version",
            "seed",
            "ploidy",
            "reference_id",
            "reference_path",
            "reference_sha256",
            "f5_scenario",
        ],
    )?;
    let seed = optional_located_string(&admitted, table, "seed")?;
    if let Some(seed) = &seed {
        require_sha256(&admitted, "seed", seed)?;
    }
    let ploidy = required_u64(&admitted, table, "ploidy")?;
    if !(1..=10).contains(ploidy.value()) {
        return Err(semantic_error(
            &admitted,
            "ploidy",
            "debe pertenecer a 1..=10",
        ));
    }
    let reference_id = required_string(&admitted, table, "reference_id")?;
    require_id(&admitted, "reference_id", &reference_id)?;
    let reference_path = required_string(&admitted, table, "reference_path")?;
    require_relative_path(&admitted, "reference_path", &reference_path)?;
    let reference_sha256 = required_string(&admitted, table, "reference_sha256")?;
    require_sha256(&admitted, "reference_sha256", &reference_sha256)?;
    let link = required_table(&admitted, table, "f5_scenario")?;
    check_unknown(&admitted, link, &["scenario_id", "scenario_path"])?;
    let scenario_id = required_string(&admitted, link, "scenario_id")?;
    require_id(&admitted, "f5_scenario.scenario_id", &scenario_id)?;
    let scenario_path = required_string(&admitted, link, "scenario_path")?;
    require_relative_path(&admitted, "f5_scenario.scenario_path", &scenario_path)?;
    Ok(DeclaredF5GeneralConfig {
        source: admitted,
        seed,
        ploidy,
        reference_id,
        reference_path,
        reference_sha256,
        scenario_id,
        scenario_path,
    })
}

/// Lee el documento de política F5 v1, sin abrir perfiles ni máscaras. Esos
/// recursos pertenecen al lector de perfiles de F5.0.2.
pub fn parse_declared_f5_scenario(
    admitted: AdmittedToml,
) -> Result<DeclaredF5Scenario, Diagnostic> {
    if admitted.kind() != ConfigKind::F5Scenario {
        return Err(semantic_error(
            &admitted,
            "config_kind",
            "se esperaba f5_scenario",
        ));
    }
    let source = std::str::from_utf8(admitted.bytes())
        .map_err(|error| semantic_error(&admitted, "document", error.to_string()))?;
    let parsed = DeTable::parse(source)
        .map_err(|error| semantic_error(&admitted, "document", error.to_string()))?;
    let table = parsed.get_ref();
    check_unknown(
        &admitted,
        table,
        &[
            "config_kind",
            "schema_version",
            "scenario_id",
            "founder_count",
            "f5",
            "subpopulations",
            "sampling_overrides",
        ],
    )?;
    let scenario_id = required_string(&admitted, table, "scenario_id")?;
    require_id(&admitted, "scenario_id", &scenario_id)?;
    let founder_count = required_u64(&admitted, table, "founder_count")?;
    if *founder_count.value() == 0 {
        return Err(semantic_error(
            &admitted,
            "founder_count",
            "debe ser positivo",
        ));
    }
    let f5 = required_table(&admitted, table, "f5")?;
    check_unknown(
        &admitted,
        f5,
        &[
            "profile_metadata_path",
            "profile_metadata_sha256",
            "excluded_regions_path",
            "excluded_regions_sha256",
            "inbreeding_f",
            "max_layout_attempts",
            "max_haplotype_attempts",
            "max_swap_proposals",
            "max_haplotype_cells",
            "max_operation_units",
            "max_working_memory_bytes",
            "max_output_bytes",
            "block_count",
            "covered_bases",
            "coverage_fraction",
        ],
    )?;
    let profile_metadata_path = required_string(&admitted, f5, "profile_metadata_path")?;
    require_relative_path(
        &admitted,
        "f5.profile_metadata_path",
        &profile_metadata_path,
    )?;
    let profile_metadata_sha256 = required_string(&admitted, f5, "profile_metadata_sha256")?;
    require_sha256(
        &admitted,
        "f5.profile_metadata_sha256",
        &profile_metadata_sha256,
    )?;
    let excluded_regions_path = optional_located_string(&admitted, f5, "excluded_regions_path")?;
    let excluded_regions_sha256 =
        optional_located_string(&admitted, f5, "excluded_regions_sha256")?;
    if excluded_regions_path.is_some() != excluded_regions_sha256.is_some() {
        return Err(semantic_error(
            &admitted,
            "f5.excluded_regions_path,f5.excluded_regions_sha256",
            "máscara y hash deben aparecer juntos",
        ));
    }
    if let Some(path) = &excluded_regions_path {
        require_relative_path(&admitted, "f5.excluded_regions_path", path)?;
    }
    if let Some(hash) = &excluded_regions_sha256 {
        require_sha256(&admitted, "f5.excluded_regions_sha256", hash)?;
    }
    let inbreeding_f = optional_number(&admitted, f5, "inbreeding_f")?;
    if let Some(value) = &inbreeding_f {
        require_probability(&admitted, "f5.inbreeding_f", value)?;
    }
    let max_layout_attempts = optional_located_u64(&admitted, f5, "max_layout_attempts")?;
    let max_haplotype_attempts = optional_located_u64(&admitted, f5, "max_haplotype_attempts")?;
    let max_swap_proposals = optional_located_u64(&admitted, f5, "max_swap_proposals")?;
    let max_haplotype_cells = optional_located_u64(&admitted, f5, "max_haplotype_cells")?;
    let max_operation_units = optional_located_u64(&admitted, f5, "max_operation_units")?;
    let max_working_memory_bytes = optional_located_u64(&admitted, f5, "max_working_memory_bytes")?;
    let max_output_bytes = optional_located_u64(&admitted, f5, "max_output_bytes")?;
    require_limit(
        &admitted,
        "f5.max_layout_attempts",
        max_layout_attempts.as_ref(),
        100_000,
    )?;
    require_limit(
        &admitted,
        "f5.max_haplotype_attempts",
        max_haplotype_attempts.as_ref(),
        10_000,
    )?;
    require_limit(
        &admitted,
        "f5.max_swap_proposals",
        max_swap_proposals.as_ref(),
        10_000_000,
    )?;
    require_limit(
        &admitted,
        "f5.max_haplotype_cells",
        max_haplotype_cells.as_ref(),
        67_108_864,
    )?;
    // Los tres presupuestos citan el tope duro, no una copia decimal: es la
    // misma cifra que el preflight aplica por omisión y que los tres esquemas
    // declaran como `maximum`. Reducir es legítimo; ampliar por encima del
    // techo es configuración inválida (DTC-089).
    require_limit(
        &admitted,
        "f5.max_operation_units",
        max_operation_units.as_ref(),
        F5_HARD_OPERATION_LIMIT,
    )?;
    require_limit(
        &admitted,
        "f5.max_working_memory_bytes",
        max_working_memory_bytes.as_ref(),
        F5_HARD_WORKING_MEMORY_LIMIT,
    )?;
    require_limit(
        &admitted,
        "f5.max_output_bytes",
        max_output_bytes.as_ref(),
        F5_HARD_OUTPUT_LIMIT,
    )?;
    let block_count = optional_located_u64(&admitted, f5, "block_count")?;
    let covered_bases = optional_located_u64(&admitted, f5, "covered_bases")?;
    let coverage_fraction = optional_number(&admitted, f5, "coverage_fraction")?;
    if usize::from(block_count.is_some())
        + usize::from(covered_bases.is_some())
        + usize::from(coverage_fraction.is_some())
        != 1
    {
        return Err(semantic_error(
            &admitted,
            "f5.block_count,f5.covered_bases,f5.coverage_fraction",
            "se exige exactamente un objetivo",
        ));
    }
    let target = if let Some(value) = block_count {
        if *value.value() == 0 || *value.value() > u64::from(u32::MAX) {
            return Err(semantic_error(
                &admitted,
                "f5.block_count",
                "debe ser u32 positivo",
            ));
        }
        DeclaredF5Target::BlockCount(value)
    } else if let Some(value) = covered_bases {
        if *value.value() == 0 {
            return Err(semantic_error(
                &admitted,
                "f5.covered_bases",
                "debe ser positivo",
            ));
        }
        DeclaredF5Target::CoveredBases(value)
    } else {
        let value = coverage_fraction.expect("one-of checked");
        require_coverage_fraction(&admitted, &value)?;
        DeclaredF5Target::CoverageFraction(value)
    };
    let subpopulations = required_array(&admitted, table, "subpopulations")?
        .iter()
        .map(|entry| parse_f5_subpopulation(&admitted, entry))
        .collect::<Result<Vec<_>, _>>()?;
    let sampling_overrides = optional_array(&admitted, table, "sampling_overrides")?
        .unwrap_or_default()
        .iter()
        .map(|entry| parse_f5_override(&admitted, entry))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(DeclaredF5Scenario {
        source: admitted,
        scenario_id,
        founder_count,
        profile_metadata_path,
        profile_metadata_sha256,
        excluded_regions_path,
        excluded_regions_sha256,
        inbreeding_f,
        max_layout_attempts,
        max_haplotype_attempts,
        max_swap_proposals,
        max_haplotype_cells,
        max_operation_units,
        max_working_memory_bytes,
        max_output_bytes,
        target,
        subpopulations,
        sampling_overrides,
    })
}

/// Comprueba las invariantes que requieren ambos documentos. Las rutas ya se
/// han validado sintácticamente; su resolución física queda para el cargador.
pub fn validate_declared_f5_pair(
    general: &DeclaredF5GeneralConfig,
    scenario: &DeclaredF5Scenario,
) -> Result<(), Diagnostic> {
    if general.scenario_id.value() != scenario.scenario_id.value() {
        return Err(semantic_error(
            &general.source,
            "f5_scenario.scenario_id,scenario_id",
            "los IDs de escenario no coinciden",
        ));
    }
    let mut populations = std::collections::BTreeSet::new();
    let mut ids = std::collections::BTreeSet::new();
    let mut total = 0_u64;
    for population in &scenario.subpopulations {
        require_id(
            &scenario.source,
            "subpopulations.population_id",
            &population.population_id,
        )?;
        if !populations.insert(population.population_id.value()) {
            return Err(semantic_error(
                &scenario.source,
                "subpopulations.population_id",
                "población repetida",
            ));
        }
        if *population.individual_count.value() == 0 {
            return Err(semantic_error(
                &scenario.source,
                "subpopulations.individual_count",
                "debe ser positivo",
            ));
        }
        total = total
            .checked_add(*population.individual_count.value())
            .ok_or_else(|| {
                semantic_error(
                    &scenario.source,
                    "subpopulations.individual_count",
                    "la suma desborda u64",
                )
            })?;
        if population.founder_ids.is_some() == population.founder_keys.is_some() {
            return Err(semantic_error(
                &scenario.source,
                "subpopulations.founder_ids,subpopulations.founder_keys",
                "se exige exactamente uno",
            ));
        }
        let founders = population
            .founder_ids
            .as_ref()
            .or(population.founder_keys.as_ref())
            .expect("one-of checked");
        if founders.len()
            != usize::try_from(*population.individual_count.value()).unwrap_or(usize::MAX)
        {
            return Err(semantic_error(
                &scenario.source,
                "subpopulations.founder_ids,subpopulations.founder_keys",
                "la cardinalidad no coincide con individual_count",
            ));
        }
        let mut local = std::collections::BTreeSet::new();
        for founder in founders {
            require_id(&scenario.source, "subpopulations.founders", founder)?;
            if !local.insert(founder.value()) {
                return Err(semantic_error(
                    &scenario.source,
                    "subpopulations.founders",
                    "fundador repetido",
                ));
            }
        }
        if let Some(founder_ids) = &population.founder_ids {
            for founder in founder_ids {
                if !ids.insert(founder.value()) {
                    return Err(semantic_error(
                        &scenario.source,
                        "subpopulations.founder_ids",
                        "individual_id repetido globalmente",
                    ));
                }
            }
        }
        if let Some(value) = &population.inbreeding_f {
            require_probability(&scenario.source, "subpopulations.inbreeding_f", value)?;
        }
        let effective_f = population
            .inbreeding_f
            .as_ref()
            .or(scenario.inbreeding_f.as_ref())
            .map_or(0.0, |value| {
                value.literal().parse::<f64>().unwrap_or(f64::NAN)
            });
        if population
            .sampling
            .as_ref()
            .is_some_and(|mode| mode.value() == "controlled")
            && effective_f != 0.0
        {
            return Err(semantic_error(
                &scenario.source,
                "subpopulations.sampling,inbreeding_f",
                "controlled exige F efectivo igual a cero",
            ));
        }
    }
    if total != *scenario.founder_count.value() {
        return Err(semantic_error(
            &scenario.source,
            "founder_count,subpopulations.individual_count",
            "founder_count no coincide con la suma",
        ));
    }
    if *general.ploidy.value() != 2
        && (scenario.inbreeding_f.is_some()
            || scenario
                .subpopulations
                .iter()
                .any(|p| p.inbreeding_f.is_some()))
    {
        return Err(semantic_error(
            &scenario.source,
            "inbreeding_f,ploidy",
            "F solo se admite con ploidía 2",
        ));
    }
    let mut override_keys = std::collections::BTreeSet::new();
    for override_ in &scenario.sampling_overrides {
        if !populations.contains(override_.population_id.value()) {
            return Err(semantic_error(
                &scenario.source,
                "sampling_overrides.population_id",
                "población desconocida",
            ));
        }
        if !override_keys.insert((
            override_.population_id.value(),
            *override_.block_index.value(),
        )) {
            return Err(semantic_error(
                &scenario.source,
                "sampling_overrides",
                "sustitución duplicada",
            ));
        }
        if override_.mode.value() == "probabilistic" && override_.controlled_max_abs_error.is_some()
        {
            return Err(semantic_error(
                &scenario.source,
                "sampling_overrides.controlled_max_abs_error",
                "solo se admite en controlled",
            ));
        }
        if override_.mode.value() == "controlled" {
            if let Some(value) = &override_.controlled_max_abs_error {
                require_probability(
                    &scenario.source,
                    "sampling_overrides.controlled_max_abs_error",
                    value,
                )?;
            }
            let population = scenario
                .subpopulations
                .iter()
                .find(|population| {
                    population.population_id.value() == override_.population_id.value()
                })
                .expect("membership was checked");
            let effective_f = population
                .inbreeding_f
                .as_ref()
                .or(scenario.inbreeding_f.as_ref())
                .map_or(0.0, |value| {
                    value.literal().parse::<f64>().unwrap_or(f64::NAN)
                });
            if effective_f != 0.0 {
                return Err(semantic_error(
                    &scenario.source,
                    "sampling_overrides.mode,inbreeding_f",
                    "controlled exige F efectivo igual a cero",
                ));
            }
            if let Some(value) = &override_.controlled_max_abs_error {
                let copies = population
                    .individual_count
                    .value()
                    .checked_mul(*general.ploidy.value())
                    .ok_or_else(|| {
                        semantic_error(
                            &scenario.source,
                            "individual_count,ploidy",
                            "el número de copias desborda u64",
                        )
                    })?;
                let tolerance = value.literal().parse::<f64>().unwrap_or(f64::NAN);
                if tolerance > 0.5 / copies as f64 {
                    return Err(semantic_error(
                        &scenario.source,
                        "sampling_overrides.controlled_max_abs_error",
                        "excede 0.5/C",
                    ));
                }
            }
        }
    }
    Ok(())
}

fn parse_f5_subpopulation(
    admitted: &AdmittedToml,
    value: &toml::Spanned<DeValue<'_>>,
) -> Result<DeclaredF5Subpopulation, Diagnostic> {
    let table = value
        .get_ref()
        .as_table()
        .ok_or_else(|| wrong_type(admitted, "subpopulations", value, "table"))?;
    check_unknown(
        admitted,
        table,
        &[
            "population_id",
            "individual_count",
            "sampling",
            "inbreeding_f",
            "founder_ids",
            "founder_keys",
        ],
    )?;
    let sampling = optional_located_string(admitted, table, "sampling")?;
    if let Some(mode) = &sampling
        && !matches!(mode.value().as_str(), "probabilistic" | "controlled")
    {
        return Err(semantic_error(
            admitted,
            "subpopulations.sampling",
            "debe ser probabilistic o controlled",
        ));
    }
    Ok(DeclaredF5Subpopulation {
        population_id: required_string(admitted, table, "population_id")?,
        individual_count: required_u64(admitted, table, "individual_count")?,
        sampling,
        inbreeding_f: optional_number(admitted, table, "inbreeding_f")?,
        founder_ids: optional_f5_string_array(admitted, table, "founder_ids")?,
        founder_keys: optional_f5_string_array(admitted, table, "founder_keys")?,
    })
}

fn parse_f5_override(
    admitted: &AdmittedToml,
    value: &toml::Spanned<DeValue<'_>>,
) -> Result<DeclaredF5SamplingOverride, Diagnostic> {
    let table = value
        .get_ref()
        .as_table()
        .ok_or_else(|| wrong_type(admitted, "sampling_overrides", value, "table"))?;
    check_unknown(
        admitted,
        table,
        &[
            "population_id",
            "block_index",
            "mode",
            "controlled_max_abs_error",
        ],
    )?;
    let mode = required_string(admitted, table, "mode")?;
    if !matches!(mode.value().as_str(), "probabilistic" | "controlled") {
        return Err(semantic_error(
            admitted,
            "sampling_overrides.mode",
            "debe ser probabilistic o controlled",
        ));
    }
    let block_index = required_u64(admitted, table, "block_index")?;
    if *block_index.value() > u64::from(u32::MAX) {
        return Err(semantic_error(
            admitted,
            "sampling_overrides.block_index",
            "debe pertenecer a u32",
        ));
    }
    Ok(DeclaredF5SamplingOverride {
        population_id: required_string(admitted, table, "population_id")?,
        block_index,
        mode,
        controlled_max_abs_error: optional_number(admitted, table, "controlled_max_abs_error")?,
    })
}

fn optional_f5_string_array(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<Option<Vec<Located<String>>>, Diagnostic> {
    optional_array(admitted, table, field)?
        .map(|values| {
            values
                .iter()
                .map(|value| {
                    value
                        .get_ref()
                        .as_str()
                        .map(|text| Located::new(text.to_owned(), location(admitted, value.span())))
                        .ok_or_else(|| wrong_type(admitted, field, value, "string"))
                })
                .collect()
        })
        .transpose()
}

fn require_id(
    admitted: &AdmittedToml,
    field: &str,
    value: &Located<String>,
) -> Result<(), Diagnostic> {
    let text = value.value();
    let valid = !text.is_empty()
        && text.len() <= 64
        && text.as_bytes()[0].is_ascii_alphanumeric()
        && text
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'.' | b'_' | b'-'));
    valid
        .then_some(())
        .ok_or_else(|| semantic_error(admitted, field, "ID inválido conforme a DTC-039"))
}

fn require_sha256(
    admitted: &AdmittedToml,
    field: &str,
    value: &Located<String>,
) -> Result<(), Diagnostic> {
    let valid = value.value().len() == 64
        && value
            .value()
            .bytes()
            .all(|byte| byte.is_ascii_digit() || matches!(byte, b'a'..=b'f'));
    valid.then_some(()).ok_or_else(|| {
        semantic_error(
            admitted,
            field,
            "debe ser SHA-256 hexadecimal en minúsculas",
        )
    })
}

fn require_relative_path(
    admitted: &AdmittedToml,
    field: &str,
    value: &Located<String>,
) -> Result<(), Diagnostic> {
    // `Path::components` no sirve como frontera léxica: normaliza `//` y los
    // segmentos `.` antes de que podamos distinguir una grafía no canónica.
    // Esta comprobación replica el alfabeto y la segmentación de los esquemas
    // F5 de autoría antes de construir cualquier `Path`.
    let valid = !value.value().is_empty()
        && !value.value().starts_with('/')
        && !value.value().ends_with('/')
        && value.value().split('/').all(|segment| {
            !segment.is_empty()
                && !matches!(segment, "." | "..")
                && segment
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'.' | b'_' | b'-'))
        });
    valid.then_some(()).ok_or_else(|| {
        semantic_error(
            admitted,
            field,
            "debe ser una ruta relativa léxicamente normalizada",
        )
    })
}

fn require_probability(
    admitted: &AdmittedToml,
    field: &str,
    value: &DeclaredNumber,
) -> Result<(), Diagnostic> {
    value
        .literal()
        .parse::<f64>()
        .ok()
        .filter(|number| number.is_finite() && (0.0..=1.0).contains(number))
        .map(|_| ())
        .ok_or_else(|| semantic_error(admitted, field, "debe ser finito y pertenecer a [0,1]"))
}

fn require_coverage_fraction(
    admitted: &AdmittedToml,
    value: &DeclaredNumber,
) -> Result<(), Diagnostic> {
    let literal = value.literal();
    let valid_decimal = literal.split_once('.').is_some_and(|(whole, fraction)| {
        (1..=18).contains(&fraction.len())
            && fraction.bytes().all(|byte| byte.is_ascii_digit())
            && match whole {
                "0" => fraction.bytes().any(|byte| byte != b'0'),
                "1" => fraction.bytes().all(|byte| byte == b'0'),
                _ => false,
            }
    });
    valid_decimal.then_some(()).ok_or_else(|| {
        semantic_error(
            admitted,
            "f5.coverage_fraction",
            "debe ser decimal literal en (0,1] con 1..=18 decimales",
        )
    })
}

fn require_limit(
    admitted: &AdmittedToml,
    field: &str,
    value: Option<&Located<u64>>,
    maximum: u64,
) -> Result<(), Diagnostic> {
    value.map_or(Ok(()), |value| {
        (*value.value() > 0 && *value.value() <= maximum)
            .then_some(())
            .ok_or_else(|| semantic_error(admitted, field, format!("debe estar en 1..={maximum}")))
    })
}

fn parse_technical_event(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    declares_repeats: bool,
) -> Result<Option<DeclaredTechnicalEvent>, Diagnostic> {
    let Some(event) = optional_table(admitted, table, "technical_event")? else {
        return Ok(None);
    };
    // La tabla del tartamudeo solo existe en el documento que puede declarar
    // microsatélites. En uno anterior la clave es desconocida, exactamente
    // igual que para el esquema publicado de esa versión: si el lector la
    // admitiera y el esquema no, los dos jueces dirían cosas distintas del
    // mismo fichero.
    // La preparación amplificada y el tartamudeo nacen en el mismo documento
    // que puede declarar microsatélites. En uno anterior sus claves son
    // desconocidas, exactamente igual que para el esquema publicado de esa
    // versión: si el lector las admitiera y el esquema no, los dos jueces
    // dirían cosas distintas del mismo fichero.
    let known: &[&str] = if declares_repeats {
        &[
            "event_id",
            "individual_ids",
            "target_coverage_wgs",
            "sequencing_errors",
            "read_length_bases",
            "chimera_rate",
            "index_hopping_rate",
            "contamination_min_percent",
            "contamination_max_percent",
            "contamination_recipient_ids",
            "stutter",
            "library_preparation",
            "pcr",
            "libraries",
        ]
    } else {
        &[
            "event_id",
            "individual_ids",
            "target_coverage_wgs",
            "sequencing_errors",
            "read_length_bases",
            "chimera_rate",
            "index_hopping_rate",
            "contamination_min_percent",
            "contamination_max_percent",
            "contamination_recipient_ids",
            "libraries",
        ]
    };
    check_unknown(admitted, event, known)?;
    let target = optional_number(admitted, event, "target_coverage_wgs")?
        .map(DeclaredTechnicalEventTarget::CoverageWgs)
        .ok_or_else(|| {
            semantic_error(
                admitted,
                "technical_event.target_coverage_wgs",
                "F4 exige una cobertura objetivo; read_count y pair_count no están admitidos",
            )
        })?;
    let individuals = required_array(admitted, event, "individual_ids")?;
    if individuals.is_empty() {
        return Err(semantic_error(
            admitted,
            "technical_event.individual_ids",
            "debe contener al menos un individuo",
        ));
    }
    let individual_ids = individuals
        .iter()
        .map(|value| {
            value
                .get_ref()
                .as_str()
                .map(|text| Located::new(text.to_owned(), location(admitted, value.span())))
                .ok_or_else(|| {
                    wrong_type(admitted, "technical_event.individual_ids", value, "string")
                })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let libraries = required_array(admitted, event, "libraries")?
        .iter()
        .map(|value| {
            let library = value
                .get_ref()
                .as_table()
                .ok_or_else(|| wrong_type(admitted, "technical_event.libraries", value, "table"))?;
            check_unknown(admitted, library, &["individual_id", "i7", "i5"])?;
            Ok(DeclaredTechnicalLibrary {
                individual_id: required_string(admitted, library, "individual_id")?,
                i7: required_string(admitted, library, "i7")?,
                i5: required_string(admitted, library, "i5")?,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    if libraries.is_empty() {
        return Err(semantic_error(
            admitted,
            "technical_event.libraries",
            "debe declarar exactamente una biblioteca por individuo",
        ));
    }
    let contamination_recipient_ids =
        optional_array(admitted, event, "contamination_recipient_ids")?
            .map(|values| {
                values
                    .iter()
                    .map(|value| {
                        value
                            .get_ref()
                            .as_str()
                            .map(|text| {
                                Located::new(text.to_owned(), location(admitted, value.span()))
                            })
                            .ok_or_else(|| {
                                wrong_type(
                                    admitted,
                                    "technical_event.contamination_recipient_ids",
                                    value,
                                    "string",
                                )
                            })
                    })
                    .collect::<Result<Vec<_>, Diagnostic>>()
            })
            .transpose()?;
    Ok(Some(DeclaredTechnicalEvent {
        event_id: required_string(admitted, event, "event_id")?,
        individual_ids,
        target,
        sequencing_errors: optional_located_string(admitted, event, "sequencing_errors")?,
        read_length_bases: optional_located_u64(admitted, event, "read_length_bases")?,
        chimera_rate: optional_number(admitted, event, "chimera_rate")?,
        index_hopping_rate: optional_number(admitted, event, "index_hopping_rate")?,
        contamination_min_percent: optional_number(admitted, event, "contamination_min_percent")?,
        contamination_max_percent: optional_number(admitted, event, "contamination_max_percent")?,
        contamination_recipient_ids,
        stutter: parse_stutter(admitted, event)?,
        library_preparation: optional_located_string(admitted, event, "library_preparation")?,
        pcr: parse_pcr(admitted, event)?,
        libraries,
    }))
}

/// Lee `[technical_event.pcr]`.
///
/// La tabla **no** admite claves desconocidas. Los tres parámetros
/// obligatorios se exigen aquí, sin valor por omisión, porque un valor por
/// omisión para la fracción de duplicados afirmaría una calibración que nadie
/// ha hecho.
fn parse_pcr(
    admitted: &AdmittedToml,
    event: &DeTable<'_>,
) -> Result<Option<DeclaredPcr>, Diagnostic> {
    let Some(table) = optional_table(admitted, event, "pcr")? else {
        return Ok(None);
    };
    check_unknown(
        admitted,
        table,
        &[
            "duplicate_fraction",
            "cycles",
            "efficiency",
            "early_cycles",
            "max_family_size",
            "gc_max_attempts",
            "gc_relative_efficiency",
            "efficiency_classes",
            "stutter",
        ],
    )?;
    let gc_relative_efficiency = optional_array(admitted, table, "gc_relative_efficiency")?
        .unwrap_or_default()
        .iter()
        .map(|value| {
            let entry = value.get_ref().as_table().ok_or_else(|| {
                wrong_type(
                    admitted,
                    "technical_event.pcr.gc_relative_efficiency",
                    value,
                    "table",
                )
            })?;
            check_unknown(admitted, entry, &["gc_fraction", "relative_efficiency"])?;
            Ok(DeclaredGcCurveKnot {
                gc_fraction: required_number(admitted, entry, "gc_fraction")?,
                relative_efficiency: required_number(admitted, entry, "relative_efficiency")?,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    let efficiency_classes = optional_array(admitted, table, "efficiency_classes")?
        .unwrap_or_default()
        .iter()
        .map(|value| {
            let entry = value.get_ref().as_table().ok_or_else(|| {
                wrong_type(
                    admitted,
                    "technical_event.pcr.efficiency_classes",
                    value,
                    "table",
                )
            })?;
            check_unknown(admitted, entry, &["efficiency", "weight"])?;
            Ok(DeclaredEfficiencyClass {
                efficiency: required_number(admitted, entry, "efficiency")?,
                weight: required_number(admitted, entry, "weight")?,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    Ok(Some(DeclaredPcr {
        duplicate_fraction: required_number(admitted, table, "duplicate_fraction")?,
        cycles: required_u64(admitted, table, "cycles")?,
        efficiency: required_number(admitted, table, "efficiency")?,
        early_cycles: optional_located_u64(admitted, table, "early_cycles")?,
        max_family_size: optional_located_u64(admitted, table, "max_family_size")?,
        gc_max_attempts: optional_located_u64(admitted, table, "gc_max_attempts")?,
        gc_relative_efficiency,
        efficiency_classes,
        stutter: parse_pcr_stutter(admitted, table)?,
    }))
}

/// Lee `[technical_event.pcr.stutter]`.
///
/// La tabla **no** admite claves desconocidas, y eso es lo que rechaza una
/// sustitución escrita como fracción de extremo a extremo: `motif_length_rates`
/// no es una clave de este contrato, porque aquí lo que se declara es la
/// probabilidad de **un ciclo**.
fn parse_pcr_stutter(
    admitted: &AdmittedToml,
    pcr: &DeTable<'_>,
) -> Result<Option<DeclaredPcrStutter>, Diagnostic> {
    let Some(table) = optional_table(admitted, pcr, "stutter")? else {
        return Ok(None);
    };
    check_unknown(admitted, table, &["per_cycle_slip", "homopolymer_pcr_fold"])?;
    let per_cycle_slip = optional_array(admitted, table, "per_cycle_slip")?
        .unwrap_or_default()
        .iter()
        .map(|value| {
            let entry = value.get_ref().as_table().ok_or_else(|| {
                wrong_type(
                    admitted,
                    "technical_event.pcr.stutter.per_cycle_slip",
                    value,
                    "table",
                )
            })?;
            check_unknown(admitted, entry, &["motif_length_bases", "probability"])?;
            Ok(DeclaredPerCycleSlip {
                motif_length_bases: required_u64(admitted, entry, "motif_length_bases")?,
                probability: required_number(admitted, entry, "probability")?,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    Ok(Some(DeclaredPcrStutter {
        per_cycle_slip,
        homopolymer_pcr_fold: optional_number(admitted, table, "homopolymer_pcr_fold")?,
    }))
}

/// Lee `[technical_event.stutter]`.
///
/// La tabla **no** admite claves desconocidas, y eso es lo que rechaza un paso
/// expresado en bases: `bases` no es una clave del contrato.
fn parse_stutter(
    admitted: &AdmittedToml,
    event: &DeTable<'_>,
) -> Result<Option<DeclaredStutter>, Diagnostic> {
    let Some(table) = optional_table(admitted, event, "stutter")? else {
        return Ok(None);
    };
    check_unknown(
        admitted,
        table,
        &[
            "enabled",
            "motif_length_rates",
            "run_length_coefficient",
            "steps",
            "locus_rates",
        ],
    )?;
    let enabled = optional_located_bool(admitted, table, "enabled")?;
    let motif_length_rates = optional_array(admitted, table, "motif_length_rates")?
        .unwrap_or_default()
        .iter()
        .map(|value| {
            let entry = value.get_ref().as_table().ok_or_else(|| {
                wrong_type(
                    admitted,
                    "technical_event.stutter.motif_length_rates",
                    value,
                    "table",
                )
            })?;
            check_unknown(admitted, entry, &["motif_length_bases", "rate"])?;
            Ok(DeclaredStutterMotifRate {
                motif_length_bases: required_u64(admitted, entry, "motif_length_bases")?,
                rate: required_number(admitted, entry, "rate")?,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    let steps = optional_array(admitted, table, "steps")?
        .unwrap_or_default()
        .iter()
        .map(|value| {
            let entry = value.get_ref().as_table().ok_or_else(|| {
                wrong_type(admitted, "technical_event.stutter.steps", value, "table")
            })?;
            check_unknown(admitted, entry, &["units", "weight"])?;
            Ok(DeclaredStutterStep {
                units: required_i64(admitted, entry, "units")?,
                weight: required_number(admitted, entry, "weight")?,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    let locus_rates = optional_array(admitted, table, "locus_rates")?
        .unwrap_or_default()
        .iter()
        .map(|value| {
            let entry = value.get_ref().as_table().ok_or_else(|| {
                wrong_type(
                    admitted,
                    "technical_event.stutter.locus_rates",
                    value,
                    "table",
                )
            })?;
            check_unknown(admitted, entry, &["locus_id", "rate"])?;
            Ok(DeclaredStutterLocusRate {
                locus_id: required_string(admitted, entry, "locus_id")?,
                rate: required_number(admitted, entry, "rate")?,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    Ok(Some(DeclaredStutter {
        enabled,
        motif_length_rates,
        run_length_coefficient: optional_number(admitted, table, "run_length_coefficient")?,
        steps,
        locus_rates,
    }))
}

fn parse_vcf_output(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<Option<DeclaredVcfOutput>, Diagnostic> {
    let Some(output) = optional_table(admitted, table, "vcf_output")? else {
        return Ok(None);
    };
    check_unknown(admitted, output, &["mode"])?;
    let mode = required_string(admitted, output, "mode")?;
    if !matches!(mode.value().as_str(), "text" | "bgzf") {
        return Err(
            semantic_error(admitted, "vcf_output.mode", "debe ser text o bgzf")
                .with("location", mode.location().to_string()),
        );
    }
    Ok(Some(DeclaredVcfOutput { mode }))
}

fn parse_direct_events(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<Vec<DeclaredDirectEvent>, Diagnostic> {
    let Some(values) = optional_array(admitted, table, "direct_events")? else {
        return Ok(Vec::new());
    };
    values
        .iter()
        .map(|value| {
            let entry = value
                .get_ref()
                .as_table()
                .ok_or_else(|| wrong_type(admitted, "direct_events", value, "table"))?;
            check_unknown(
                admitted,
                entry,
                &[
                    "event_id",
                    "individual_id",
                    "phase",
                    "kind",
                    "contig",
                    "position_1based",
                    "ref",
                    "alt",
                    "point",
                    "bases",
                    "start",
                    "end",
                ],
            )?;
            let kind = required_string(admitted, entry, "kind")?;
            if !matches!(kind.value().as_str(), "snp" | "insertion" | "deletion") {
                return Err(semantic_error(
                    admitted,
                    "direct_events.kind",
                    "debe ser snp, insertion o deletion",
                ));
            }
            let position_1based = optional_located_u64(admitted, entry, "position_1based")?;
            let reference = optional_located_string(admitted, entry, "ref")?;
            let alternate = optional_located_string(admitted, entry, "alt")?;
            let point = optional_located_u64(admitted, entry, "point")?;
            let bases = optional_located_string(admitted, entry, "bases")?;
            let start = optional_located_u64(admitted, entry, "start")?;
            let end = optional_located_u64(admitted, entry, "end")?;
            let valid = match kind.value().as_str() {
                "snp" => {
                    position_1based.is_some()
                        && reference.is_some()
                        && alternate.is_some()
                        && point.is_none()
                        && bases.is_none()
                        && start.is_none()
                        && end.is_none()
                }
                "insertion" => {
                    point.is_some()
                        && bases.is_some()
                        && position_1based.is_none()
                        && reference.is_none()
                        && alternate.is_none()
                        && start.is_none()
                        && end.is_none()
                }
                "deletion" => {
                    start.is_some()
                        && end.is_some()
                        && position_1based.is_none()
                        && reference.is_none()
                        && alternate.is_none()
                        && point.is_none()
                        && bases.is_none()
                }
                _ => false,
            };
            if !valid {
                return Err(semantic_error(
                    admitted,
                    "direct_events",
                    "los campos no corresponden a kind",
                ));
            }
            Ok(DeclaredDirectEvent {
                event_id: required_string(admitted, entry, "event_id")?,
                individual_id: required_string(admitted, entry, "individual_id")?,
                phase: required_u64(admitted, entry, "phase")?,
                kind,
                contig: required_string(admitted, entry, "contig")?,
                position_1based,
                reference,
                alternate,
                point,
                bases,
                start,
                end,
            })
        })
        .collect()
}

fn parse_initial_populations(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<Vec<DeclaredInitialPopulation>, Diagnostic> {
    let Some(values) = optional_array(admitted, table, "initial_populations")? else {
        return Ok(Vec::new());
    };
    let mut populations = Vec::with_capacity(values.len());
    for value in values {
        let entry = value
            .get_ref()
            .as_table()
            .ok_or_else(|| wrong_type(admitted, "initial_populations", value, "table"))?;
        check_unknown(
            admitted,
            entry,
            &[
                "population_id",
                "individual_count",
                "ploidy",
                "genotype_model",
                "inbreeding_coefficient",
                "individual_ids",
                "founder_keys",
            ],
        )?;
        let genotype_model = required_string(admitted, entry, "genotype_model")?;
        if !matches!(genotype_model.value().as_str(), "hwe" | "f_diploid") {
            return Err(semantic_error(
                admitted,
                "initial_populations.genotype_model",
                "debe ser hwe o f_diploid",
            ));
        }
        let inbreeding_coefficient = optional_number(admitted, entry, "inbreeding_coefficient")?;
        match (
            genotype_model.value().as_str(),
            inbreeding_coefficient.is_some(),
        ) {
            ("hwe", true) => {
                return Err(semantic_error(
                    admitted,
                    "initial_populations.inbreeding_coefficient",
                    "hwe no admite inbreeding_coefficient",
                ));
            }
            ("f_diploid", false) => {
                return Err(semantic_error(
                    admitted,
                    "initial_populations.inbreeding_coefficient",
                    "f_diploid exige inbreeding_coefficient",
                ));
            }
            _ => {}
        }
        let individual_ids = optional_array(admitted, entry, "individual_ids")?
            .map(|values| {
                values
                    .iter()
                    .map(|value| {
                        value
                            .get_ref()
                            .as_str()
                            .map(|text| {
                                Located::new(text.to_owned(), location(admitted, value.span()))
                            })
                            .ok_or_else(|| {
                                wrong_type(
                                    admitted,
                                    "initial_populations.individual_ids",
                                    value,
                                    "string",
                                )
                            })
                    })
                    .collect::<Result<Vec<_>, _>>()
            })
            .transpose()?;
        let founder_keys = optional_array(admitted, entry, "founder_keys")?
            .map(|values| {
                values
                    .iter()
                    .map(|value| {
                        value
                            .get_ref()
                            .as_str()
                            .map(|text| {
                                Located::new(text.to_owned(), location(admitted, value.span()))
                            })
                            .ok_or_else(|| {
                                wrong_type(
                                    admitted,
                                    "initial_populations.founder_keys",
                                    value,
                                    "string",
                                )
                            })
                    })
                    .collect::<Result<Vec<_>, _>>()
            })
            .transpose()?;
        populations.push(DeclaredInitialPopulation {
            population_id: required_string(admitted, entry, "population_id")?,
            individual_count: required_u64(admitted, entry, "individual_count")?,
            ploidy: required_u64(admitted, entry, "ploidy")?,
            genotype_model,
            inbreeding_coefficient,
            individual_ids,
            founder_keys,
        });
    }
    Ok(populations)
}

fn parse_population_snvs(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<Option<DeclaredPopulationSnvs>, Diagnostic> {
    let Some(value) = table.get("population_snvs") else {
        return Ok(None);
    };
    let entry = value
        .get_ref()
        .as_table()
        .ok_or_else(|| wrong_type(admitted, "population_snvs", value, "table"))?;
    check_unknown(
        admitted,
        entry,
        &["mode", "input_path", "metadata_path", "generate"],
    )?;
    let mode = required_string(admitted, entry, "mode")?;
    match mode.value().as_str() {
        "supplied" => {
            if entry.contains_key("metadata_path") || entry.contains_key("generate") {
                return Err(semantic_error(
                    admitted,
                    "population_snvs.mode,population_snvs.metadata_path",
                    "el modo supplied no admite metadata_path ni generate",
                ));
            }
            Ok(Some(DeclaredPopulationSnvs::Supplied {
                input_path: required_non_empty_string(
                    admitted,
                    entry,
                    "input_path",
                    "population_snvs.input_path",
                )?,
            }))
        }
        "reuse" => {
            if entry.contains_key("input_path") || entry.contains_key("generate") {
                return Err(semantic_error(
                    admitted,
                    "population_snvs.mode,population_snvs.input_path",
                    "el modo reuse no admite input_path ni generate",
                ));
            }
            Ok(Some(DeclaredPopulationSnvs::Reuse {
                metadata_path: required_non_empty_string(
                    admitted,
                    entry,
                    "metadata_path",
                    "population_snvs.metadata_path",
                )?,
            }))
        }
        "generate" => {
            if entry.contains_key("input_path") || entry.contains_key("metadata_path") {
                return Err(semantic_error(
                    admitted,
                    "population_snvs",
                    "el modo generate no admite rutas en F2.2.1",
                ));
            }
            Ok(Some(DeclaredPopulationSnvs::Generate {
                parameters: Box::new(parse_population_snvs_generation(
                    admitted,
                    required_table(admitted, entry, "generate")?,
                )?),
            }))
        }
        other => Err(semantic_error(
            admitted,
            "population_snvs.mode",
            format!("modo de matriz SNV desconocido: {other}"),
        )),
    }
}

fn parse_population_snvs_generation(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<DeclaredPopulationSnvsGeneration, Diagnostic> {
    check_unknown(
        admitted,
        table,
        &[
            "count_mode",
            "locus_count",
            "mean_loci",
            "mean_density_per_base",
            "spatial_mode",
            "substitution_profile",
            "outside_weight",
            "regions",
            "populations",
            "indels",
        ],
    )?;
    let count_mode = required_string(admitted, table, "count_mode")?;
    let locus_count = optional_located_u64(admitted, table, "locus_count")?;
    let mean_loci = optional_number(admitted, table, "mean_loci")?;
    let mean_density_per_base = optional_number(admitted, table, "mean_density_per_base")?;
    let count_fields = usize::from(locus_count.is_some())
        + usize::from(mean_loci.is_some())
        + usize::from(mean_density_per_base.is_some());
    if count_fields != 1
        || !matches!(
            (
                count_mode.value().as_str(),
                locus_count.is_some(),
                mean_loci.is_some(),
                mean_density_per_base.is_some()
            ),
            ("exact", true, false, false)
                | ("poisson", false, true, false)
                | ("poisson", false, false, true)
        )
    {
        return Err(semantic_error(
            admitted,
            "population_snvs.generate",
            "count_mode exige exactamente el parámetro de recuento compatible",
        ));
    }
    let spatial_mode = required_string(admitted, table, "spatial_mode")?;
    let substitution_profile = required_string(admitted, table, "substitution_profile")?;
    if !matches!(
        substitution_profile.value().as_str(),
        "uniform_snv12_v1" | "human_harris2017_snv12_approx_v1"
    ) {
        return Err(semantic_error(
            admitted,
            "population_snvs.generate.substitution_profile",
            "substitution_profile debe ser uniform_snv12_v1 o human_harris2017_snv12_approx_v1",
        ));
    }
    let outside_weight = optional_number(admitted, table, "outside_weight")?;
    let regions = optional_array(admitted, table, "regions")?
        .unwrap_or_default()
        .iter()
        .map(|value| {
            let region = value.get_ref().as_table().ok_or_else(|| {
                wrong_type(admitted, "population_snvs.generate.regions", value, "table")
            })?;
            check_unknown(admitted, region, &["contig", "start", "end", "weight"])?;
            Ok(DeclaredPopulationSnvsRegion {
                contig: required_string(admitted, region, "contig")?,
                start: required_u64(admitted, region, "start")?,
                end: required_u64(admitted, region, "end")?,
                weight: required_number(admitted, region, "weight")?,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    if (spatial_mode.value() == "weighted_regions") != outside_weight.is_some()
        || !matches!(
            spatial_mode.value().as_str(),
            "uniform" | "weighted_regions"
        )
    {
        return Err(semantic_error(
            admitted,
            "population_snvs.generate.spatial_mode",
            "weighted_regions exige outside_weight; uniform no lo admite",
        ));
    }
    if spatial_mode.value() == "uniform" && !regions.is_empty() {
        return Err(semantic_error(
            admitted,
            "population_snvs.generate.regions",
            "uniform no admite regiones",
        ));
    }
    let populations = required_array(admitted, table, "populations")?
        .iter()
        .map(|value| {
            let population = value.get_ref().as_table().ok_or_else(|| {
                wrong_type(
                    admitted,
                    "population_snvs.generate.populations",
                    value,
                    "table",
                )
            })?;
            check_unknown(
                admitted,
                population,
                &[
                    "population_id",
                    "frequency_model",
                    "frequency_mode",
                    "min_alt_af",
                    "max_alt_af",
                    "spectrum",
                ],
            )?;
            let frequency_model = required_string(admitted, population, "frequency_model")?;
            let frequency_mode = optional_located_string(admitted, population, "frequency_mode")?;
            let min_alt_af = optional_number(admitted, population, "min_alt_af")?;
            let max_alt_af = optional_number(admitted, population, "max_alt_af")?;
            let spectrum = optional_array(admitted, population, "spectrum")?
                .unwrap_or_default()
                .iter()
                .map(|value| {
                    let component = value.get_ref().as_table().ok_or_else(|| {
                        wrong_type(admitted, "population_snvs.generate.populations.spectrum", value, "table")
                    })?;
                    check_unknown(
                        admitted,
                        component,
                        &["kind", "fixed_alt_af", "min_alt_af", "max_alt_af", "weight", "sampling"],
                    )?;
                    let kind = required_string(admitted, component, "kind")?;
                    let fixed_alt_af = optional_number(admitted, component, "fixed_alt_af")?;
                    let min_alt_af = optional_number(admitted, component, "min_alt_af")?;
                    let max_alt_af = optional_number(admitted, component, "max_alt_af")?;
                    let sampling = optional_located_string(admitted, component, "sampling")?;
                    let valid = match kind.value().as_str() {
                        "fixed" => fixed_alt_af.is_some()
                            && min_alt_af.is_none()
                            && max_alt_af.is_none()
                            && sampling.is_none(),
                        "interval" => fixed_alt_af.is_none()
                            && min_alt_af.is_some()
                            && max_alt_af.is_some()
                            && sampling.is_some(),
                        _ => false,
                    };
                    if !valid {
                        return Err(semantic_error(
                            admitted,
                            "population_snvs.generate.populations.spectrum",
                            "fixed exige solo fixed_alt_af; interval exige min_alt_af, max_alt_af y sampling",
                        ));
                    }
                    Ok(crate::configuration::DeclaredFrequencySpectrumComponent {
                        kind,
                        fixed_alt_af,
                        min_alt_af,
                        max_alt_af,
                        weight: required_number(admitted, component, "weight")?,
                        sampling,
                    })
                })
                .collect::<Result<Vec<_>, Diagnostic>>()?;
            let simple_uniform = frequency_model.value() == "uniform"
                && frequency_mode.is_none()
                && min_alt_af.is_some()
                && max_alt_af.is_some()
                && spectrum.is_empty();
            let supplied_spectrum = frequency_model.value() == "spectrum"
                && min_alt_af.is_none()
                && max_alt_af.is_none()
                && !spectrum.is_empty();
            let builtin = matches!(
                frequency_model.value().as_str(),
                "human_1000g_global_sfs_approx_v1"
            ) && min_alt_af.is_none()
                && max_alt_af.is_none()
                && spectrum.is_empty();
            if !(simple_uniform || supplied_spectrum || builtin) {
                return Err(semantic_error(
                    admitted,
                    "population_snvs.generate.populations",
                    "uniform exige límites y omite frequency_mode; spectrum exige componentes y human_1000g_global_sfs_approx_v1 no admite límites",
                ));
            }
            Ok(DeclaredPopulationSnvsPopulation {
                population_id: required_string(admitted, population, "population_id")?,
                frequency_model,
                frequency_mode,
                min_alt_af,
                max_alt_af,
                spectrum,
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    if populations.is_empty() {
        return Err(semantic_error(
            admitted,
            "population_snvs.generate.populations",
            "se exige al menos una población",
        ));
    }
    for population in &populations {
        if let Some(mode) = &population.frequency_mode
            && !matches!(mode.value().as_str(), "stochastic" | "exact")
        {
            return Err(semantic_error(
                admitted,
                "population_snvs.generate.populations",
                "frequency_mode debe ser stochastic o exact",
            ));
        }
    }
    let indels = optional_table(admitted, table, "indels")?
        .map(|indels| {
            parse_generated_indels(
                admitted,
                indels,
                (
                    locus_count.is_some(),
                    mean_loci.is_some(),
                    mean_density_per_base.is_some(),
                ),
            )
        })
        .transpose()?;
    Ok(DeclaredPopulationSnvsGeneration {
        count_mode,
        locus_count,
        mean_loci,
        mean_density_per_base,
        spatial_mode,
        substitution_profile,
        outside_weight,
        regions,
        populations,
        indels,
    })
}

/// La tabla `[population_snvs.generate.indels]` (REQ-CONF-129): un campo
/// desconocido se rechaza, y el recuento tiene que ser **el mismo campo** que
/// declara el padre (`parent` dice cuál: exacto, media o densidad). Los
/// dominios de los valores los juzga después la validación del generador.
fn parse_generated_indels(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    parent: (bool, bool, bool),
) -> Result<DeclaredGeneratedIndels, Diagnostic> {
    check_unknown(
        admitted,
        table,
        &[
            "locus_count",
            "mean_loci",
            "mean_density_per_base",
            "insertion_fraction",
            "length_geometric_p",
            "max_length",
        ],
    )?;
    let locus_count = optional_located_u64(admitted, table, "locus_count")?;
    let mean_loci = optional_number(admitted, table, "mean_loci")?;
    let mean_density_per_base = optional_number(admitted, table, "mean_density_per_base")?;
    if (
        locus_count.is_some(),
        mean_loci.is_some(),
        mean_density_per_base.is_some(),
    ) != parent
    {
        return Err(semantic_error(
            admitted,
            "population_snvs.generate.indels",
            "la tabla de indels declara su cantidad con el mismo campo que population_snvs.generate \
             (locus_count, mean_loci o mean_density_per_base) y solo con él",
        ));
    }
    Ok(DeclaredGeneratedIndels {
        locus_count,
        mean_loci,
        mean_density_per_base,
        insertion_fraction: optional_number(admitted, table, "insertion_fraction")?,
        length_geometric_p: optional_number(admitted, table, "length_geometric_p")?,
        max_length: optional_located_u64(admitted, table, "max_length")?,
    })
}

fn required_non_empty_string(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
    diagnostic_field: &str,
) -> Result<Located<String>, Diagnostic> {
    let value = required_string(admitted, table, field)?;
    if value.value().is_empty() {
        return Err(
            semantic_error(admitted, diagnostic_field, "la ruta no puede estar vacía")
                .with("location", value.location().to_string()),
        );
    }
    Ok(value)
}

fn parse_reference(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    declares_repeats: bool,
) -> Result<DeclaredReference, Diagnostic> {
    // Un documento v2 no conoce las repeticiones: sus claves son campos
    // desconocidos, igual que cualquier otra que no esté en el contrato.
    let known: &[&str] = if declares_repeats {
        &[
            "kind",
            "id",
            "fasta",
            "sequences",
            "composition",
            "repeat_loci",
            "repeat_admission",
            "max_tract_output_bases",
            "inserted_reference_id",
            "repeat_detection",
            "random_repeats",
        ]
    } else {
        &["kind", "id", "fasta", "sequences", "composition"]
    };
    check_unknown(admitted, table, known)?;
    let id = required_string(admitted, table, "id")?;
    let kind = required_string(admitted, table, "kind")?;
    let source = match kind.value().as_str() {
        "simulated" => {
            if table.contains_key("fasta") {
                return Err(semantic_error(
                    admitted,
                    "reference.kind,reference.fasta",
                    "una referencia simulada no admite fasta",
                ));
            }
            // Solo se inserta un tracto en una referencia suministrada: en la
            // simulada el tracto se coloca en su tramo (DTC-098).
            if table.contains_key("inserted_reference_id") {
                return Err(semantic_error(
                    admitted,
                    "reference.kind,reference.inserted_reference_id",
                    "una referencia simulada no admite inserted_reference_id: el tracto de cada locus se coloca en su tramo y no hay nada que insertar",
                ));
            }
            let composition_table = required_table(admitted, table, "composition")?;
            check_unknown(admitted, composition_table, &["A", "C", "G", "T", "N"])?;
            let composition = ["A", "C", "G", "T"]
                .into_iter()
                .map(|base| {
                    let value = required_number(admitted, composition_table, base)?;
                    Ok(DeclaredCompositionValue {
                        base: Located::new(base.to_owned(), value.location().clone()),
                        value,
                    })
                })
                .collect::<Result<Vec<_>, Diagnostic>>()?;
            DeclaredReferenceSource::Simulated {
                composition,
                unknown_base_fraction: optional_number(admitted, composition_table, "N")?,
            }
        }
        "supplied" => {
            if table.contains_key("composition") {
                return Err(semantic_error(
                    admitted,
                    "reference.kind,reference.composition",
                    "una referencia suministrada no admite composition",
                ));
            }
            // **Con una suministrada la tabla de plantados no existe**
            // (REQ-CONF-144): se rechaza como cualquier campo desconocido,
            // igual que hace el esquema, que no la declara en la suministrada.
            let supplied_known = known
                .iter()
                .copied()
                .filter(|key| *key != "random_repeats")
                .collect::<Vec<_>>();
            check_unknown(admitted, table, &supplied_known)?;
            DeclaredReferenceSource::Supplied {
                fasta: required_string(admitted, table, "fasta")?,
            }
        }
        other => {
            return Err(semantic_error(
                admitted,
                "reference.kind",
                format!("origen de referencia desconocido: {other}"),
            ));
        }
    };
    let values = required_array(admitted, table, "sequences")?;
    if values.is_empty() {
        return Err(semantic_error(
            admitted,
            "reference.sequences",
            "se exige al menos una secuencia",
        ));
    }
    let mut sequences = Vec::with_capacity(values.len());
    let mut ids = std::collections::BTreeSet::new();
    for value in values {
        let sequence = value
            .get_ref()
            .as_table()
            .ok_or_else(|| wrong_type(admitted, "reference.sequences", value, "table"))?;
        check_unknown(admitted, sequence, &["id", "class", "length"])?;
        let sequence_id = required_string(admitted, sequence, "id")?;
        if !ids.insert(sequence_id.value().clone()) {
            return Err(semantic_error(
                admitted,
                "reference.sequences.id",
                format!("identificador repetido: {}", sequence_id.value()),
            ));
        }
        let class_text = required_string(admitted, sequence, "class")?;
        let class = match class_text.value().as_str() {
            "chromosome" => SequenceClass::Chromosome,
            "scaffold" => SequenceClass::Scaffold,
            other => {
                return Err(semantic_error(
                    admitted,
                    "reference.sequences.class",
                    format!("clase de secuencia desconocida: {other}"),
                ));
            }
        };
        sequences.push(DeclaredSequence {
            id: sequence_id,
            class: Located::new(class, class_text.location().clone()),
            length: required_u64(admitted, sequence, "length")?,
        });
    }
    let repeat_detection = if declares_repeats {
        parse_repeat_detection(admitted, table)?
    } else {
        None
    };
    // **Sin la sección de microsatélites no hay microsatélites** (REQ-CONF-142,
    // decisión del responsable del 28/10/2026): el régimen de loci declarados
    // sin detección se retiró. Se rechaza antes de leer los loci, para que el
    // diagnóstico sea este y no el de un campo del locus.
    // La tabla de plantados al azar recibe el mismo diagnóstico (REQ-CONF-144),
    // nombrando su propia clave.
    let orphan = ["repeat_loci", "random_repeats"]
        .into_iter()
        .find(|key| repeat_detection.is_none() && table.contains_key(*key));
    if let Some(key) = orphan {
        return Err(semantic_error(
            admitted,
            format!("reference.{key},reference.repeat_detection"),
            "los loci de repetición, los tractos insertados y los plantados solo existen con la \
             sección de microsatélites: declare [reference.repeat_detection] con su deslizamiento \
             común ([reference.repeat_detection.slippage], por ejemplo model = \"stepwise\" y \
             mean_events = 1.0); con ella la referencia final se barre y cada locus declarado \
             ajusta uno detectado",
        ));
    }
    let repeat_loci = if declares_repeats {
        parse_repeat_loci(admitted, table, repeat_detection.is_some())?
    } else {
        Vec::new()
    };
    let repeat_admission = if declares_repeats {
        parse_repeat_admission(admitted, table)?
    } else {
        None
    };
    let max_tract_output_bases = if declares_repeats {
        optional_located_u64(admitted, table, "max_tract_output_bases")?
    } else {
        None
    };
    let inserted_reference_id = if declares_repeats {
        optional_located_string(admitted, table, "inserted_reference_id")?
    } else {
        None
    };
    let random_repeats = if declares_repeats {
        parse_random_repeats(admitted, table)?
    } else {
        None
    };
    Ok(DeclaredReference {
        id,
        source,
        sequences,
        repeat_loci,
        repeat_admission,
        max_tract_output_bases,
        inserted_reference_id,
        repeat_detection,
        random_repeats,
    })
}

/// Lee la tabla de microsatélites plantados al azar (REQ-CONF-144).
///
/// Los tres campos de cada fila son obligatorios y sin valor por omisión.
/// Aquí solo se lee: una tabla sin filas, un motivo inválido, una densidad o
/// una media fuera de rango y la viabilidad los rechaza la resolución de la
/// configuración efectiva, nombrando el campo y el valor.
fn parse_random_repeats(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<Option<DeclaredRandomRepeats>, Diagnostic> {
    let Some(section) = optional_table(admitted, table, "random_repeats")? else {
        return Ok(None);
    };
    check_unknown(admitted, section, &["motifs"])?;
    let mut motifs = Vec::new();
    for value in optional_array(admitted, section, "motifs")?.unwrap_or_default() {
        let row = value.get_ref().as_table().ok_or_else(|| {
            wrong_type(admitted, "reference.random_repeats.motifs", value, "table")
        })?;
        check_unknown(admitted, row, &["motif", "per_mb", "mean_extra_copies"])?;
        for field in ["motif", "per_mb", "mean_extra_copies"] {
            if !row.contains_key(field) {
                return Err(semantic_error(
                    admitted,
                    format!("reference.random_repeats.motifs.{field}"),
                    format!(
                        "cada fila de la tabla de plantados exige motif, per_mb y \
                         mean_extra_copies, sin valor por omisión; falta {field} en {}",
                        location(admitted, value.span())
                    ),
                ));
            }
        }
        motifs.push(DeclaredRandomRepeatMotif {
            motif: required_string(admitted, row, "motif")?,
            per_mb: required_number(admitted, row, "per_mb")?,
            mean_extra_copies: required_number(admitted, row, "mean_extra_copies")?,
        });
    }
    Ok(Some(DeclaredRandomRepeats { motifs }))
}

/// Lee la sección de microsatélites (REQ-CONF-142).
///
/// El deslizamiento común es **obligatorio y sin valores ocultos**: el modelo
/// y la media de pasos se exigen aquí, con un ejemplo en el mensaje, igual que
/// los pesos del tartamudeo. El sesgo y el paso siguen la regla de un locus
/// (REQ-CONF-139): simétrico y una unidad si faltan.
fn parse_repeat_detection(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<Option<DeclaredRepeatDetection>, Diagnostic> {
    let Some(section) = optional_table(admitted, table, "repeat_detection")? else {
        return Ok(None);
    };
    check_unknown(
        admitted,
        section,
        &["min_copies", "max_units", "slippage", "regions"],
    )?;
    const SLIPPAGE_EXAMPLE: &str = "por ejemplo:\n[reference.repeat_detection.slippage]\n\
         model = \"stepwise\"\nmean_events = 1.0";
    let Some(slippage) = optional_table(admitted, section, "slippage")? else {
        return Err(semantic_error(
            admitted,
            "reference.repeat_detection.slippage",
            format!(
                "la sección de microsatélites exige su deslizamiento común, sin valor por omisión: \
                 lo reciben todos los loci detectados; {SLIPPAGE_EXAMPLE}"
            ),
        ));
    };
    check_unknown(
        admitted,
        slippage,
        &["model", "mean_events", "expansion_bias", "step_units"],
    )?;
    for field in ["model", "mean_events"] {
        if !slippage.contains_key(field) {
            return Err(semantic_error(
                admitted,
                format!("reference.repeat_detection.slippage.{field}"),
                format!(
                    "el deslizamiento común exige {field}, sin valor por omisión; \
                     {SLIPPAGE_EXAMPLE}"
                ),
            ));
        }
    }
    let slippage = DeclaredRepeatSlippage {
        model: required_string(admitted, slippage, "model")?,
        mean_events: required_number(admitted, slippage, "mean_events")?,
        expansion_bias: optional_number(admitted, slippage, "expansion_bias")?,
        step_units: optional_located_u64(admitted, slippage, "step_units")?,
    };
    let min_copies = match section.get("min_copies") {
        None => None,
        Some(value) => {
            let items = value.get_ref().as_array().ok_or_else(|| {
                wrong_type(
                    admitted,
                    "reference.repeat_detection.min_copies",
                    value,
                    "array",
                )
            })?;
            let mut parsed = Vec::with_capacity(items.len());
            for item in items {
                parsed.push(
                    item.get_ref()
                        .as_integer()
                        .and_then(|integer| {
                            u64::from_str_radix(integer.as_str(), integer.radix()).ok()
                        })
                        .ok_or_else(|| {
                            wrong_type(
                                admitted,
                                "reference.repeat_detection.min_copies",
                                item,
                                "non-negative integer",
                            )
                        })?,
                );
            }
            Some(Located::new(parsed, location(admitted, value.span())))
        }
    };
    let regions = match optional_array(admitted, section, "regions")? {
        None => None,
        Some(values) => {
            let mut parsed = Vec::with_capacity(values.len());
            for value in values {
                let region = value.get_ref().as_table().ok_or_else(|| {
                    wrong_type(
                        admitted,
                        "reference.repeat_detection.regions",
                        value,
                        "table",
                    )
                })?;
                check_unknown(admitted, region, &["sequence", "start", "end"])?;
                parsed.push(DeclaredDetectionRegion {
                    sequence: required_string(admitted, region, "sequence")?,
                    start: required_u64(admitted, region, "start")?,
                    end: required_u64(admitted, region, "end")?,
                });
            }
            Some(parsed)
        }
    };
    Ok(Some(DeclaredRepeatDetection {
        min_copies,
        max_units: optional_located_u64(admitted, section, "max_units")?,
        slippage,
        regions,
    }))
}

/// Mínimos de admisión declarados **dentro** de la tabla del locus.
fn parse_locus_admission(
    admitted: &AdmittedToml,
    locus: &DeTable<'_>,
) -> Result<Option<DeclaredRepeatAdmission>, Diagnostic> {
    let min_purity = optional_number(admitted, locus, "min_purity")?;
    let min_longest_run_units = optional_located_u64(admitted, locus, "min_longest_run_units")?;
    if min_purity.is_none() && min_longest_run_units.is_none() {
        return Ok(None);
    }
    Ok(Some(DeclaredRepeatAdmission {
        min_purity,
        min_longest_run_units,
    }))
}

/// Lee el bloque del generador de alelos por deslizamiento, si lo hay.
///
/// Aquí no se juzga nada: el modelo, el tamaño de paso, la media y el sesgo los
/// valida `repeat_slippage::SlippageSettings::new`, que es quien nombra el
/// parámetro y el valor rechazados. Lo único que esta función exige es que el
/// bloque traiga sus dos campos obligatorios.
fn parse_locus_slippage(
    admitted: &AdmittedToml,
    locus: &DeTable<'_>,
) -> Result<Option<DeclaredRepeatSlippage>, Diagnostic> {
    let Some(table) = optional_table(admitted, locus, "slippage")? else {
        return Ok(None);
    };
    check_unknown(
        admitted,
        table,
        &["model", "mean_events", "expansion_bias", "step_units"],
    )?;
    Ok(Some(DeclaredRepeatSlippage {
        model: required_string(admitted, table, "model")?,
        mean_events: required_number(admitted, table, "mean_events")?,
        expansion_bias: optional_number(admitted, table, "expansion_bias")?,
        step_units: optional_located_u64(admitted, table, "step_units")?,
    }))
}

/// Lee el número de unidades del alelo, escalar o por bloque.
fn parse_allele_units(
    admitted: &AdmittedToml,
    allele: &DeTable<'_>,
    locus_id: &str,
    block_count: usize,
) -> Result<Vec<Located<u64>>, Diagnostic> {
    let Some(value) = allele.get("units") else {
        return Ok(Vec::new());
    };
    if let Some(values) = value.get_ref().as_array() {
        let mut units = Vec::with_capacity(values.len());
        for item in values {
            let parsed = item
                .get_ref()
                .as_integer()
                .and_then(|integer| u64::from_str_radix(integer.as_str(), integer.radix()).ok())
                .ok_or_else(|| {
                    wrong_type(
                        admitted,
                        "reference.repeat_loci.alleles.units",
                        item,
                        "non-negative integer",
                    )
                })?;
            units.push(Located::new(parsed, location(admitted, item.span())));
        }
        if units.len() != block_count {
            return Err(semantic_error(
                admitted,
                "reference.repeat_loci.alleles.units",
                format!(
                    "el locus {locus_id} tiene {block_count} motivos y un alelo declara {} números de unidades: hace falta uno por bloque",
                    units.len()
                ),
            ));
        }
        return Ok(units);
    }
    let scalar = optional_located_u64(admitted, allele, "units")?;
    match scalar {
        None => Ok(Vec::new()),
        Some(scalar) => {
            if block_count != 1 {
                return Err(semantic_error(
                    admitted,
                    "reference.repeat_loci.alleles.units",
                    format!(
                        "el locus {locus_id} tiene {block_count} motivos: su alelo necesita un número de unidades por bloque, no uno solo"
                    ),
                ));
            }
            Ok(vec![scalar])
        }
    }
}

/// Lee las unidades por bloque del tracto de referencia, si el locus las trae.
///
/// Solo se lee la forma: una lista de enteros no negativos. Si el campo tiene
/// sentido en este locus, si hay uno por bloque y si cuadra con el tramo lo
/// decide la resolución de la configuración efectiva, que conoce el tipo de
/// referencia y nombra el locus.
fn parse_reference_units(
    admitted: &AdmittedToml,
    locus: &DeTable<'_>,
) -> Result<Option<Vec<Located<u64>>>, Diagnostic> {
    let Some(values) = optional_array(admitted, locus, "reference_units")? else {
        return Ok(None);
    };
    let mut units = Vec::with_capacity(values.len());
    for item in values {
        let parsed = item
            .get_ref()
            .as_integer()
            .and_then(|integer| u64::from_str_radix(integer.as_str(), integer.radix()).ok())
            .ok_or_else(|| {
                wrong_type(
                    admitted,
                    "reference.repeat_loci.reference_units",
                    item,
                    "non-negative integer",
                )
            })?;
        units.push(Located::new(parsed, location(admitted, item.span())));
    }
    Ok(Some(units))
}

fn parse_repeat_admission(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<Option<DeclaredRepeatAdmission>, Diagnostic> {
    let Some(admission) = optional_table(admitted, table, "repeat_admission")? else {
        return Ok(None);
    };
    check_unknown(
        admitted,
        admission,
        &["min_purity", "min_longest_run_units"],
    )?;
    Ok(Some(DeclaredRepeatAdmission {
        min_purity: optional_number(admitted, admission, "min_purity")?,
        min_longest_run_units: optional_located_u64(admitted, admission, "min_longest_run_units")?,
    }))
}

/// Rechaza cualquier intento de **declarar** la pureza de un locus o de un
/// alelo, nombrando el locus y el parámetro.
fn reject_declared_purity(admitted: &AdmittedToml, locus: &DeTable<'_>) -> Result<(), Diagnostic> {
    const DECLARED_PURITY_KEYS: &[&str] = &["purity", "target_purity", "purity_target"];
    let locus_id = locus
        .get("id")
        .and_then(|value| value.get_ref().as_str())
        .unwrap_or("<sin id>")
        .to_owned();
    let mut tables: Vec<&DeTable<'_>> = vec![locus];
    let alleles = locus
        .get("alleles")
        .and_then(|value| value.get_ref().as_array());
    if let Some(alleles) = alleles {
        tables.extend(alleles.iter().filter_map(|item| item.get_ref().as_table()));
    }
    for table in tables {
        for key in table.keys() {
            let field = key.get_ref().as_ref();
            if DECLARED_PURITY_KEYS.contains(&field) {
                return Err(semantic_error(
                    admitted,
                    "reference.repeat_loci",
                    format!(
                        "locus {locus_id}: la pureza no se declara, se calcula desde la secuencia; \
                         retire el parámetro {field}"
                    ),
                ));
            }
        }
    }
    Ok(())
}

fn parse_repeat_loci(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    detection: bool,
) -> Result<Vec<DeclaredRepeatLocus>, Diagnostic> {
    let Some(values) = optional_array(admitted, table, "repeat_loci")? else {
        return Ok(Vec::new());
    };
    let mut loci = Vec::with_capacity(values.len());
    let mut ids = std::collections::BTreeSet::new();
    for value in values {
        let locus = value
            .get_ref()
            .as_table()
            .ok_or_else(|| wrong_type(admitted, "reference.repeat_loci", value, "table"))?;
        // La pureza es siempre una **salida** calculada, nunca una entrada
        // (decisión S-06). El esquema cerrado ya la rechazaría como campo
        // desconocido, pero entonces el diagnóstico solo nombraría el campo;
        // aquí se nombran además el locus y el parámetro, que es lo que la
        // decisión exige y lo que permite entender el rechazo.
        reject_declared_purity(admitted, locus)?;
        check_unknown(
            admitted,
            locus,
            &[
                "id",
                "sequence",
                "start",
                "end",
                "insert_after",
                "motif",
                "motifs",
                "reference_units",
                "max_units",
                "min_purity",
                "min_longest_run_units",
                "slippage",
                "alleles",
            ],
        )?;
        let id = required_string(admitted, locus, "id")?;
        if !ids.insert(id.value().clone()) {
            return Err(semantic_error(
                admitted,
                "reference.repeat_loci.id",
                format!("identificador de locus repetido: {}", id.value()),
            ));
        }
        // `motif` y `motifs` son excluyentes: el singular es el atajo de un solo
        // bloque y es lo que escribe todo documento que no sea compuesto.
        let singular = optional_located_string(admitted, locus, "motif")?;
        let plural = optional_array(admitted, locus, "motifs")?;
        let motifs = match (singular, plural) {
            (Some(_), Some(_)) => {
                return Err(semantic_error(
                    admitted,
                    "reference.repeat_loci.motif,reference.repeat_loci.motifs",
                    format!(
                        "el locus {} declara motif y motifs; son excluyentes",
                        id.value()
                    ),
                ));
            }
            (None, None) => {
                return Err(semantic_error(
                    admitted,
                    "reference.repeat_loci.motif",
                    format!("el locus {} no declara ningún motivo", id.value()),
                ));
            }
            (Some(single), None) => vec![single],
            (None, Some(values)) => {
                if values.is_empty() {
                    return Err(semantic_error(
                        admitted,
                        "reference.repeat_loci.motifs",
                        format!("el locus {} declara una lista de motivos vacía", id.value()),
                    ));
                }
                // Una lista de un solo motivo **no** es un locus compuesto, y
                // admitirla como simple dejaba al lector y al esquema en
                // contradicción: el esquema exige `reference_units` en cuanto
                // aparece `motifs` con referencia simulada, y el lector lo
                // rechaza en un locus de un motivo. Hay una sola forma de
                // escribir un locus simple, y es `motif`.
                if values.len() == 1 {
                    return Err(semantic_error(
                        admitted,
                        "reference.repeat_loci.motifs",
                        format!(
                            "el locus {} declara motifs con un solo motivo; un locus de un solo motivo se declara con motif",
                            id.value()
                        ),
                    ));
                }
                let mut parsed = Vec::with_capacity(values.len());
                for value in values {
                    let text = value.get_ref().as_str().ok_or_else(|| {
                        wrong_type(admitted, "reference.repeat_loci.motifs", value, "string")
                    })?;
                    parsed.push(Located::new(
                        text.to_string(),
                        location(admitted, value.span()),
                    ));
                }
                parsed
            }
        };
        let admission = parse_locus_admission(admitted, locus)?;
        let slippage = parse_locus_slippage(admitted, locus)?;
        // **O se declaran los alelos, o se generan.** Las dos cosas a la vez
        // dejarían sin respuesta la pregunta que el manifiesto tiene que
        // contestar por cada alelo: de dónde salió.
        let declared_alleles = optional_array(admitted, locus, "alleles")?;
        if slippage.is_some() && declared_alleles.is_some() {
            return Err(semantic_error(
                admitted,
                "reference.repeat_loci.alleles,reference.repeat_loci.slippage",
                format!(
                    "el locus {} declara alelos y además pide generarlos por deslizamiento; son excluyentes",
                    id.value()
                ),
            ));
        }
        // **Con la sección de microsatélites, un locus sin alelos ni generador
        // hereda el deslizamiento común** (REQ-CONF-139): declararlo sirve
        // entonces solo para ajustar su tope o sus mínimos. Una lista de
        // alelos vacía, en cambio, sigue sin decir de dónde salen.
        let alleles_values = match declared_alleles {
            Some(values) => values,
            None if slippage.is_some() || detection => &[],
            None => required_array(admitted, locus, "alleles")?,
        };
        if alleles_values.is_empty() && slippage.is_none() && declared_alleles.is_some() {
            return Err(semantic_error(
                admitted,
                "reference.repeat_loci.alleles",
                format!("el locus {} no declara ningún alelo", id.value()),
            ));
        }
        let mut alleles = Vec::with_capacity(alleles_values.len());
        for allele_value in alleles_values {
            let allele = allele_value.get_ref().as_table().ok_or_else(|| {
                wrong_type(
                    admitted,
                    "reference.repeat_loci.alleles",
                    allele_value,
                    "table",
                )
            })?;
            check_unknown(
                admitted,
                allele,
                &["units", "sequence", "frequency", "interruptions"],
            )?;
            let interruptions = match optional_array(admitted, allele, "interruptions")? {
                None => Vec::new(),
                Some(items) => {
                    let mut parsed = Vec::with_capacity(items.len());
                    for item in items {
                        let interruption = item.get_ref().as_table().ok_or_else(|| {
                            wrong_type(
                                admitted,
                                "reference.repeat_loci.alleles.interruptions",
                                item,
                                "table",
                            )
                        })?;
                        check_unknown(admitted, interruption, &["offset", "bases"])?;
                        parsed.push(DeclaredRepeatInterruption {
                            offset: required_u64(admitted, interruption, "offset")?,
                            bases: required_string(admitted, interruption, "bases")?,
                        });
                    }
                    parsed
                }
            };
            // `units` admite un entero cuando el locus tiene un solo motivo, y
            // una lista con un valor por bloque cuando tiene varios. Es un solo
            // concepto con un atajo, no dos claves distintas.
            let units = parse_allele_units(admitted, allele, id.value(), motifs.len())?;
            alleles.push(DeclaredRepeatAllele {
                units,
                sequence: optional_located_string(admitted, allele, "sequence")?,
                frequency: required_number(admitted, allele, "frequency")?,
                interruptions,
            });
        }
        // **O el locus señala un tracto que ya está, o inserta el suyo**
        // (DTC-098). Con `insert_after` el tracto no existe en el genoma de
        // partida y un tramo no tendría dónde estar; sin él, el tramo es
        // obligatorio como siempre.
        let insert_after = optional_located_u64(admitted, locus, "insert_after")?;
        let (start, end) = if insert_after.is_some() {
            if locus.contains_key("start") || locus.contains_key("end") {
                return Err(semantic_error(
                    admitted,
                    "reference.repeat_loci.insert_after,reference.repeat_loci.start,reference.repeat_loci.end",
                    format!(
                        "el locus {} declara insert_after y además start o end; son excluyentes: un tracto que se inserta no existe en el genoma de partida",
                        id.value()
                    ),
                ));
            }
            (None, None)
        } else {
            (
                Some(required_u64(admitted, locus, "start")?),
                Some(required_u64(admitted, locus, "end")?),
            )
        };
        loci.push(DeclaredRepeatLocus {
            id,
            sequence: required_string(admitted, locus, "sequence")?,
            start,
            end,
            insert_after,
            motifs,
            reference_units: parse_reference_units(admitted, locus)?,
            max_units: optional_located_u64(admitted, locus, "max_units")?,
            admission,
            slippage,
            alleles,
        });
    }
    Ok(loci)
}

fn parse_reduced_references(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
) -> Result<Vec<DeclaredReducedReference>, Diagnostic> {
    let Some(values) = optional_array(admitted, table, "reduced_references")? else {
        return Ok(Vec::new());
    };
    let mut reductions = Vec::with_capacity(values.len());
    let mut ids = std::collections::BTreeSet::new();
    for value in values {
        let entry = value
            .get_ref()
            .as_table()
            .ok_or_else(|| wrong_type(admitted, "reduced_references", value, "table"))?;
        check_unknown(
            admitted,
            entry,
            &[
                "id",
                "source_reference_id",
                "region_size_bases",
                "target_bases",
                "reduction_percent",
            ],
        )?;
        let id = required_string(admitted, entry, "id")?;
        if !ids.insert(id.value().clone()) {
            return Err(semantic_error(
                admitted,
                "reduced_references.id",
                format!("identificador repetido: {}", id.value()),
            ));
        }
        let target = match (
            entry.contains_key("target_bases"),
            entry.contains_key("reduction_percent"),
        ) {
            (true, false) => {
                DeclaredReductionTarget::Bases(required_u64(admitted, entry, "target_bases")?)
            }
            (false, true) => DeclaredReductionTarget::ReductionPercent(required_number(
                admitted,
                entry,
                "reduction_percent",
            )?),
            _ => {
                return Err(semantic_error(
                    admitted,
                    "reduced_references.target_bases,reduced_references.reduction_percent",
                    "cada referencia reducida exige exactamente un objetivo",
                ));
            }
        };
        reductions.push(DeclaredReducedReference {
            id,
            source_reference_id: required_string(admitted, entry, "source_reference_id")?,
            region_size_bases: required_u64(admitted, entry, "region_size_bases")?,
            target,
        });
    }
    Ok(reductions)
}

fn check_unknown(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    accepted: &[&str],
) -> Result<(), Diagnostic> {
    if let Some(key) = table
        .keys()
        .find(|key| !accepted.contains(&key.get_ref().as_ref()))
    {
        let field = key.get_ref().as_ref();
        if let Some(deferred_to) = deferred_f4_alignment_destination(field) {
            return Err(Diagnostic::configuration(
                "GPS-CONF-023",
                "La configuración solicita una categoría PE observable o un alineamiento directo aplazado.",
            )
            .with("path", admitted.path().display().to_string())
            .with("field", field)
            .with("location", location(admitted, key.span()).to_string())
            .with("deferred_to", deferred_to));
        }
        return Err(Diagnostic::configuration(
            "GPS-CONF-006",
            "La configuración contiene un campo desconocido.",
        )
        .with("path", admitted.path().display().to_string())
        .with("field", field)
        .with("location", location(admitted, key.span()).to_string()));
    }
    Ok(())
}

/// Clasifica nombres reservados que F4 rechaza antes de crear cualquier
/// configuración efectiva, estadística o salida de alineamiento. No introduce
/// una representación de estas categorías: solo reserva sus solicitudes para
/// los destinos de diseño aprobados.
fn deferred_f4_alignment_destination(field: &str) -> Option<&'static str> {
    let family = match field {
        "paired_end_observable"
        | "paired_end_observables"
        | "orientation_anomaly"
        | "orientation_anomalies"
        | "orientation_anomaly_rate"
        | "orientation_anomaly_rates"
        | "observed_insert_size"
        | "observed_insert_sizes"
        | "observed_insert_size_distribution"
        | "observed_insert_size_distributions"
        | "observed_insert_length"
        | "observed_insert_lengths"
        | "observed_insert_length_distribution"
        | "observed_insert_length_distributions"
        | "unaligned_mate"
        | "unaligned_mates"
        | "unaligned_mate_rate"
        | "unaligned_mate_rates" => DeferredF4AlignmentFamily::ObservablePairedEnd,
        "direct_alignment"
        | "direct_alignments"
        | "direct_alignment_mode"
        | "direct_alignment_modes"
        | "direct_alignment_category"
        | "direct_alignment_categories"
        | "synthetic_alignment"
        | "synthetic_alignments"
        | "synthetic_alignment_category"
        | "synthetic_alignment_categories"
        | "alignment_category"
        | "alignment_categories" => DeferredF4AlignmentFamily::DirectAlignment,
        _ => return None,
    };
    Some(family.destination())
}

#[derive(Clone, Copy)]
enum DeferredF4AlignmentFamily {
    ObservablePairedEnd,
    DirectAlignment,
}

impl DeferredF4AlignmentFamily {
    const fn destination(self) -> &'static str {
        match self {
            Self::ObservablePairedEnd => "DTF-055",
            Self::DirectAlignment => "DTF-051",
        }
    }
}

fn required_value<'a>(
    admitted: &AdmittedToml,
    table: &'a DeTable<'a>,
    field: &str,
) -> Result<&'a toml::Spanned<DeValue<'a>>, Diagnostic> {
    table
        .get(field)
        .ok_or_else(|| semantic_error(admitted, field, "falta un campo obligatorio"))
}

fn required_table<'a>(
    admitted: &AdmittedToml,
    table: &'a DeTable<'a>,
    field: &str,
) -> Result<&'a DeTable<'a>, Diagnostic> {
    let value = required_value(admitted, table, field)?;
    value
        .get_ref()
        .as_table()
        .ok_or_else(|| wrong_type(admitted, field, value, "table"))
}

fn optional_table<'a>(
    admitted: &AdmittedToml,
    table: &'a DeTable<'a>,
    field: &str,
) -> Result<Option<&'a DeTable<'a>>, Diagnostic> {
    let Some(value) = table.get(field) else {
        return Ok(None);
    };
    value
        .get_ref()
        .as_table()
        .map(Some)
        .ok_or_else(|| wrong_type(admitted, field, value, "table"))
}

fn required_array<'a>(
    admitted: &AdmittedToml,
    table: &'a DeTable<'a>,
    field: &str,
) -> Result<&'a [toml::Spanned<DeValue<'a>>], Diagnostic> {
    let value = required_value(admitted, table, field)?;
    value
        .get_ref()
        .as_array()
        .map(AsRef::as_ref)
        .ok_or_else(|| wrong_type(admitted, field, value, "array"))
}

fn optional_array<'a>(
    admitted: &AdmittedToml,
    table: &'a DeTable<'a>,
    field: &str,
) -> Result<Option<&'a [toml::Spanned<DeValue<'a>>]>, Diagnostic> {
    let Some(value) = table.get(field) else {
        return Ok(None);
    };
    value
        .get_ref()
        .as_array()
        .map(AsRef::as_ref)
        .map(Some)
        .ok_or_else(|| wrong_type(admitted, field, value, "array"))
}

fn required_string(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<Located<String>, Diagnostic> {
    let value = required_value(admitted, table, field)?;
    value
        .get_ref()
        .as_str()
        .map(|text| Located::new(text.to_owned(), location(admitted, value.span())))
        .ok_or_else(|| wrong_type(admitted, field, value, "string"))
}

fn optional_located_string(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<Option<Located<String>>, Diagnostic> {
    table
        .contains_key(field)
        .then(|| required_string(admitted, table, field))
        .transpose()
}

fn optional_located_u64(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<Option<Located<u64>>, Diagnostic> {
    table
        .contains_key(field)
        .then(|| required_u64(admitted, table, field))
        .transpose()
}

fn optional_located_bool(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<Option<Located<bool>>, Diagnostic> {
    let Some(value) = table.get(field) else {
        return Ok(None);
    };
    match value.get_ref() {
        DeValue::Boolean(flag) => Ok(Some(Located::new(*flag, location(admitted, value.span())))),
        _ => Err(wrong_type(admitted, field, value, "boolean")),
    }
}

/// Un paso en unidades enteras admite signo, de modo que no puede leerse con
/// el lector de enteros no negativos.
fn required_i64(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<Located<i64>, Diagnostic> {
    let value = required_value(admitted, table, field)?;
    let number = value
        .get_ref()
        .as_integer()
        .filter(|integer| integer.radix() == 10)
        .and_then(|integer| integer.as_str().parse::<i64>().ok());
    number
        .map(|number| Located::new(number, location(admitted, value.span())))
        .ok_or_else(|| wrong_type(admitted, field, value, "integer"))
}

fn optional_number(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<Option<DeclaredNumber>, Diagnostic> {
    table
        .contains_key(field)
        .then(|| required_number(admitted, table, field))
        .transpose()
}

fn required_u64(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<Located<u64>, Diagnostic> {
    let value = required_value(admitted, table, field)?;
    let integer = value.get_ref().as_integer();
    let number =
        integer.and_then(|integer| u64::from_str_radix(integer.as_str(), integer.radix()).ok());
    number
        .map(|number| Located::new(number, location(admitted, value.span())))
        .ok_or_else(|| wrong_type(admitted, field, value, "non-negative integer"))
}

fn required_number(
    admitted: &AdmittedToml,
    table: &DeTable<'_>,
    field: &str,
) -> Result<DeclaredNumber, Diagnostic> {
    let value = required_value(admitted, table, field)?;
    let literal = if let Some(float) = value.get_ref().as_float() {
        float.as_str()
    } else if let Some(integer) = value.get_ref().as_integer()
        && integer.radix() == 10
    {
        integer.as_str()
    } else {
        return Err(wrong_type(admitted, field, value, "decimal number"));
    };
    Ok(DeclaredNumber::new(
        literal.to_owned(),
        location(admitted, value.span()),
    ))
}

fn wrong_type(
    admitted: &AdmittedToml,
    field: &str,
    value: &toml::Spanned<DeValue<'_>>,
    expected: &str,
) -> Diagnostic {
    semantic_error(
        admitted,
        field,
        format!(
            "se esperaba {expected}, se encontró {} en {}",
            value.get_ref().type_str(),
            location(admitted, value.span())
        ),
    )
}

fn location(admitted: &AdmittedToml, span: std::ops::Range<usize>) -> SourceLocation {
    admitted.location(span)
}
