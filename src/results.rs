//! Documentos JSON mínimos producidos por F1.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::Write;
use std::path::{Component, Path, PathBuf};

use serde_json::{Value, json};

use crate::adapters::{admit_toml_header, parse_declared_config};
use crate::application::{
    DeclaredDocumentVersion, EffectiveConfig, EffectiveDirectEvent, EffectiveInitialGenotypeModel,
    EffectiveReducedReference, EffectiveReferenceSource, EffectiveRepeatAllele,
    EffectiveRepeatSlippage, EffectiveTechnicalEvent, EffectiveTechnicalEventTarget,
    build_effective_config_with_entropy,
};
use crate::biological_contamination::contamination_target_pair_count;
use crate::configuration::ExpectedConfigKind;
use crate::diagnostics::{Diagnostic, diagnostic_matches_catalog_version};
use crate::event_manifest::{event_manifest_relative_path, validate_event_manifest_bytes};
use crate::execution::declared_small_event;
use crate::identity::{
    EventId, FounderKey, IndividualId, LibraryId, PopulationId, ReferenceId, SequenceId,
    derive_execution_id,
};
use crate::initial_individual_integration::IncompatibleGenotypeAuthorization;
use crate::initial_individual_materialization::{
    InitialIndividualsMaterializationError, materialize_initial_individuals,
};
use crate::integrity::{ArtifactIdentity, configuration_digest, identify_file};
use crate::population_snvs::{
    PreparedPopulationSnvs, validate_reusable_population_snvs,
    validate_reusable_population_snvs_bytes,
};
use crate::randomness::{
    EntropySource, F4TechnicalDecision, RootSeed, RuntimeSubseedScope, derive_f4_technical_subseed,
    derive_subseed, f4_uniform_closed,
};
use crate::reference::{
    AlphabetValidation, DnaSequence, FastaHeader, Reference, ReferenceOrigin, ReferenceSequence,
    ReversibleText, SequenceClass,
};
use crate::reference_fasta::{
    CANONICAL_FASTA_VERSION, CANONICAL_LINE_BASE_COUNT, SequenceExpectation,
    reference_from_summary, validate_supplied_fasta, validate_supplied_fasta_summary,
};
use crate::reference_generation::COMPOSITION_TOLERANCE;
use crate::reference_generation::{BaseFrequency, GeneratedSequenceSpec};
use crate::reference_reduction::{
    EligibleSequence, MaterializedPlan, materialize_selection, select_reduced_reference,
};
use crate::reference_reduction_io::{
    REDUCTION_MAP_DOCUMENT_KIND, REDUCTION_MAP_SCHEMA_VERSION, ReductionMapParameters,
    build_reduced_reference, reduction_map_document, source_for, validate_reduction_map_document,
};
use crate::repeat_genotypes::RepeatAlleleDraw;
use crate::tandem_repeat::{BlockAnnotation, RepeatMotif, TandemRepeatTract};
use crate::technical_identity::derive_technical_identity_plan;
use crate::vcf_contract::{TBI_MAXIMUM_POSITION_EXCLUSIVE, VcfIndexKind, VcfOutputMode};
use crate::vcf_projection::VCF_NORMALIZATION_VERSION;
use crate::vcf_publication::{
    VCF_ARTIFACT_ID, VCF_ARTIFACT_KIND, VCF_BGZF_ARTIFACT_PATH, VCF_CSI_ARTIFACT_PATH,
    VCF_INDEX_ARTIFACT_ID, VCF_TBI_ARTIFACT_PATH, VCF_TEXT_ARTIFACT_PATH,
};

/// Versión vigente del manifiesto general. DTC-082 la activa junto con el
/// primer productor PE y no mantiene lectores F3.
pub const GENERAL_MANIFEST_SCHEMA_VERSION: &str = "4";

/// Versión del manifiesto general que abre este trabajo, para las ejecuciones
/// que publican repeticiones en tándem.
///
/// Es la **seis** y no la cinco porque la cinco ya la ocupa el manifiesto de
/// la fase de población fundadora, que es otro documento con la misma clase.
/// Una ejecución sin loci declarados sigue publicando la versión 4, byte a
/// byte como antes.
pub const GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS: &str = "6";

/// Versión vigente de la configuración efectiva para el productor PE F4.
pub const EFFECTIVE_CONFIG_SCHEMA_VERSION: &str = "4";

/// Versión de configuración efectiva que abre este trabajo, para los
/// documentos generales v4 que pueden declarar repeticiones en tándem. Un
/// documento general v2 sigue publicando la versión 4, byte a byte como antes.
pub const EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS: &str = "6";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum UnitState {
    Incomplete,
    Complete,
    Failed,
}

impl UnitState {
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Incomplete => "incomplete",
            Self::Complete => "complete",
            Self::Failed => "failed",
        }
    }
}

/// Única descripción física de un fichero publicado por una ejecución.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ArtifactRecord {
    pub id: String,
    pub kind: String,
    pub path: String,
    pub size_bytes: u64,
    pub digest: String,
}

impl ArtifactRecord {
    pub fn from_identity(
        id: impl Into<String>,
        kind: impl Into<String>,
        identity: &ArtifactIdentity,
    ) -> Result<Self, Diagnostic> {
        let path = identity
            .relative_path()
            .to_string_lossy()
            .replace('\\', "/");
        validate_relative_link(&path)?;
        Ok(Self {
            id: id.into(),
            kind: kind.into(),
            path,
            size_bytes: identity.size_bytes(),
            digest: identity.digest().to_owned(),
        })
    }

    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({
            "id": self.id,
            "kind": self.kind,
            "path": self.path,
            "size_bytes": self.size_bytes,
            "checksum": {"algorithm": "sha256", "digest": self.digest},
        })
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ConfigurationInputRecord {
    pub kind: String,
    pub original_path: String,
    pub copy: ArtifactRecord,
}

#[derive(Clone, Copy)]
pub struct ReferenceOutput<'a> {
    pub reference: &'a Reference,
    pub fasta: &'a ArtifactRecord,
}

#[derive(Clone, Copy)]
pub struct ReducedReferenceOutput<'a> {
    pub effective: &'a EffectiveReducedReference,
    pub reference: &'a Reference,
    pub fasta: &'a ArtifactRecord,
    pub map: &'a ArtifactRecord,
    pub plan: &'a MaterializedPlan,
    pub source_fasta: &'a ArtifactRecord,
    pub state: UnitState,
}

/// Enlace semántico de una referencia al catálogo físico único.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ManifestReferenceLink {
    pub id: String,
    pub fasta_artifact_id: String,
}

/// Referencia F1 resuelta desde un manifiesto general ya validado.
///
/// Esta frontera conserva juntos el ID solicitado, el enlace semántico del
/// manifiesto y la identidad física comprobada del FASTA. Los consumidores F2
/// no deben aceptar un ID ni un FASTA alternativos fuera de esta resolución.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ResolvedManifestReference {
    reference_id: ReferenceId,
    fasta_path: PathBuf,
    fasta: ArtifactRecord,
}

impl ResolvedManifestReference {
    #[must_use]
    pub const fn reference_id(&self) -> &ReferenceId {
        &self.reference_id
    }

    #[must_use]
    pub fn fasta_path(&self) -> &Path {
        &self.fasta_path
    }

    #[must_use]
    pub const fn fasta(&self) -> &ArtifactRecord {
        &self.fasta
    }
}

/// Estado alcanzado por una reducción solicitada, incluso si la ejecución falla.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ManifestReductionLink {
    pub id: String,
    pub source_reference_id: String,
    pub eligible_bases: u64,
    pub region_size_bases: u64,
    pub target_mode: String,
    pub target_declared: String,
    pub target_bases: u64,
    pub root_seed: String,
    pub selection_subseed: String,
    pub selection_order: Vec<u64>,
    pub state: UnitState,
    pub fasta_artifact_id: Option<String>,
    pub map_artifact_id: Option<String>,
    pub source_fasta_artifact_id: Option<String>,
    pub map_document_kind: String,
    pub map_schema_version: String,
}

/// Enlace verificable al metadato de la matriz SNV canónica. En `reuse` el
/// recurso permanece externo e inmutable, por eso no hay identificador de
/// artefacto publicado.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PopulationSnvsManifestLink {
    pub mode: String,
    pub metadata_sha256: String,
    pub metadata_artifact_id: Option<String>,
    pub normalization_audit: Value,
    pub initial_population_statistics: Option<Value>,
    /// El bloque de la tabla de *indels* de una matriz generada con ella
    /// (REQ-MAN-91, DTC-106); `None` en cualquier otro caso.
    pub generated_indels: Option<Value>,
}

/// Enlace de un VCF opcional a su única referencia, muestras e inventario
/// físico. Las identidades SHA-256 y tamaños viven en el catálogo compartido.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VcfManifestLink {
    pub state: UnitState,
    pub reference_id: String,
    pub samples: Vec<String>,
    pub mode: VcfOutputMode,
    pub vcf_artifact_id: String,
    pub index_kind: Option<VcfIndexKind>,
    pub index_artifact_id: Option<String>,
}

/// Enlace del manifiesto general al único manifiesto de un evento real. El
/// detalle técnico continúa en el documento de evento; la raíz solo enlaza su
/// identidad, estado y artefacto físico validado.
#[derive(Clone, Debug, PartialEq)]
pub struct ManifestEventLink {
    pub event_id: String,
    pub state: UnitState,
    pub manifest_artifact_id: String,
    /// Resumen agregado duplicado en la raíz para inspección sin abrir el
    /// documento de evento. No transporta procedencia por pareja.
    pub chimera_rate: f64,
    pub realized_chimera_pairs: u64,
    /// Perfil incorporado que usó el evento, con su huella. El inventario del
    /// manifiesto general repite lo que el manifiesto del evento ya publicó,
    /// en vez de deducirlo otra vez.
    pub profile_id: &'static str,
    pub profile_sha256: &'static str,
    /// Catálogo del que salieron **las decisiones de este evento**. El
    /// inventario del manifiesto general repite el mismo nombre que el
    /// manifiesto del evento, en vez de deducirlo otra vez.
    pub rng_catalog: &'static str,
}

pub struct GeneralManifest<'a> {
    pub execution_id: &'a str,
    pub state: UnitState,
    pub configuration_input: Option<&'a ConfigurationInputRecord>,
    pub effective_config: Option<&'a ArtifactRecord>,
    pub references: &'a [ManifestReferenceLink],
    pub reduced_references: &'a [ManifestReductionLink],
    pub population_snvs: Option<&'a PopulationSnvsManifestLink>,
    pub vcf_outputs: &'a [VcfManifestLink],
    pub events: Option<&'a [ManifestEventLink]>,
    pub authorizations: crate::execution::ExecutionAuthorizations,
    pub artifacts: &'a [ArtifactRecord],
    pub diagnostics: &'a [Diagnostic],
    /// Sección de repeticiones en tándem, tal y como la construye
    /// [`repeat_loci_manifest_json`].
    ///
    /// Su presencia —y solo su presencia— promueve el documento a la versión
    /// 6. Una ejecución sin loci declarados la deja en `None` y publica
    /// exactamente el documento de antes.
    pub repeat_loci: Option<&'a Value>,
}

pub fn effective_config_document_with_reference(
    config: &EffectiveConfig,
    output: ReferenceOutput<'_>,
) -> Result<Value, Diagnostic> {
    effective_config_document_with_reductions(config, output, &[])
}

pub fn effective_config_document_with_reductions(
    config: &EffectiveConfig,
    output: ReferenceOutput<'_>,
    reductions: &[ReducedReferenceOutput<'_>],
) -> Result<Value, Diagnostic> {
    validate_reference_output(config, output)?;
    let composition = config.composition().map(|composition| {
        let values = composition.values();
        json!({"A": values[0], "C": values[1], "G": values[2], "T": values[3], "N": composition.unknown_base_fraction()})
    });
    let mut document = json!({
        "effective_config_kind": "gps_effective_config",
        "schema_version": config.document_version().effective_config_schema_version(),
        "source_path": config.source_path(),
        "ploidy": config.ploidy().copy_count(),
        "normalization": {
            "tolerance": config.normalization().tolerance(),
            "canonical_order": "population_id,contig,position,ref,alt,variant_id,source_id",
            "sum_algorithm": "neumaier_sum_v1",
        },
        "seed": {
            "root": config.reproducibility().root_seed().to_hex(),
            "origin": config.reproducibility().seed_origin().as_str(),
        },
        "reference": reference_json(config, output, composition),
        "reduced_references": reductions.iter().map(reduction_json).collect::<Vec<_>>(),
        "initial_populations": effective_initial_populations_json(config),
        "direct_events": config.direct_events().iter().map(direct_event_json).collect::<Vec<_>>(),
        "vcf_output": effective_vcf_output_json(config),
    });
    if let Some(event) = config.technical_event() {
        document["technical_event"] = technical_event_json(config, event);
    }
    if config.document_version() == DeclaredDocumentVersion::V4 {
        // Los mínimos de la guarda se publican siempre que el documento pueda
        // declarar repeticiones, se hayan declarado o no: quien lea el
        // documento tiene que ver contra qué umbral se admitió el tracto.
        document["repeat_loci"] = repeat_loci_json(config)?;
        document["repeat_admission"] = json!({
            "min_purity": config.repeat_admission().min_purity(),
            "min_longest_run_units": config.repeat_admission().min_longest_run_units(),
        });
        document["repeat_output_budget"] = repeat_output_budget_json(config);
        // **La sección de microsatélites**, solo cuando el documento la declara
        // (REQ-CONF-142): sin ella no hay loci y el documento es el de antes.
        if let Some(detection) = config.repeat_detection() {
            document["repeat_detection"] = repeat_detection_json(config, detection)?;
        }
    }
    Ok(document)
}

/// Lo que la efectiva publica de la detección: la versión del algoritmo, los
/// criterios propios de la sección, el deslizamiento común, las constantes de
/// la normalización y las regiones. Los mínimos de pureza y de tirada son los
/// de `repeat_admission`, que ya se publica al lado.
///
/// **Lo común a todos los detectados va aquí una sola vez** (REQ-MAN-96,
/// DTC-104; entrega 4 bis): los parámetros del deslizamiento común, sus
/// versiones, su ámbito de azar y la versión de su catálogo, las tres
/// limitaciones palabra por palabra y los linajes, que son las copias
/// haplotípicas de las poblaciones iniciales. Lo propio de cada detectado
/// —sus alelos y la contabilidad de su generación— va en la tabla de alelos
/// (`repeat_alleles.tsv`), y ninguno de los dos documentos JSON lo repite.
///
/// Los tramos retirados por una variante, los recuentos del barrido y la tabla
/// de loci van en el catálogo aparte (REQ-MAN-98). La ejecución enlaza el
/// catálogo y la tabla de alelos con su huella (`catalog` y `alleles_table`)
/// al escribir la efectiva ([`repeat_catalog_link_json`],
/// [`repeat_alleles_link_json`]); esta función no los incluye porque las
/// huellas solo existen cuando los ficheros ya están escritos.
fn repeat_detection_json(
    config: &EffectiveConfig,
    detection: &crate::application::EffectiveRepeatDetection,
) -> Result<Value, Diagnostic> {
    let slippage = detection.slippage();
    Ok(json!({
        "algorithm_version": crate::application::REPEAT_DETECTION_ALGORITHM_VERSION,
        "min_copies": detection.min_copies(),
        "max_units": detection.max_units(),
        "slippage": {
            "model": crate::repeat_slippage::SLIPPAGE_MODEL_STEPWISE,
            "step_units": crate::repeat_slippage::SLIPPAGE_STEP_UNITS,
            "mean_events": slippage.mean_events(),
            "expansion_bias": slippage.expansion_bias(),
            "algorithm": crate::repeat_slippage::SLIPPAGE_ALGORITHM,
            "count_algorithm": crate::repeat_slippage::SLIPPAGE_COUNT_ALGORITHM,
            "bias_algorithm": crate::repeat_slippage::SLIPPAGE_BIAS_ALGORITHM,
            "rng_scope": crate::repeat_slippage::SLIPPAGE_SCOPE,
            "rng_scope_catalog_version": crate::repeat_slippage::SLIPPAGE_SCOPE_CATALOG_VERSION,
            "limitations": crate::repeat_slippage::SLIPPAGE_LIMITATIONS,
            "lineages": config.haplotype_copy_count()?,
        },
        "frequency_normalization": {
            "tolerance": config.normalization().tolerance(),
            "sum_algorithm": "neumaier_sum_v1",
            "canonical_order": "locus_id,allele_index",
        },
        "regions": detection_regions_json(detection),
    }))
}

/// Los loci del catálogo que **no** son detectados: los que la efectiva y el
/// manifiesto siguen publicando enteros (REQ-MAN-95, DTC-104).
fn declared_repeat_loci(
    config: &EffectiveConfig,
) -> impl Iterator<Item = &crate::application::EffectiveRepeatLocus> {
    config
        .repeat_loci()
        .iter()
        .filter(|locus| locus.origin() != crate::application::RepeatLocusOrigin::Detected)
}

/// Los loci **detectados** del catálogo, en su orden: los que publica la tabla
/// de alelos y no los documentos JSON.
fn detected_repeat_loci(
    config: &EffectiveConfig,
) -> impl Iterator<Item = &crate::application::EffectiveRepeatLocus> {
    config
        .repeat_loci()
        .iter()
        .filter(|locus| locus.origin() == crate::application::RepeatLocusOrigin::Detected)
}

fn detection_regions_json(detection: &crate::application::EffectiveRepeatDetection) -> Value {
    detection.regions().map_or(Value::Null, |regions| {
        regions
            .iter()
            .map(|region| {
                json!({
                    "sequence_id": region.sequence_id(),
                    "start": region.start(),
                    "end": region.end(),
                })
            })
            .collect::<Vec<_>>()
            .into()
    })
}

/// Ruta publicada de la tabla del catálogo de microsatélites (REQ-MAN-98).
pub const REPEAT_CATALOG_TSV_PATH: &str = "repeat_catalog.tsv";
/// Ruta publicada del metadato del catálogo de microsatélites.
pub const REPEAT_CATALOG_METADATA_PATH: &str = "repeat_catalog.metadata.json";
/// Cabecera de la tabla del catálogo, en su orden.
pub const REPEAT_CATALOG_TSV_HEADER: [&str; 7] = [
    "locus_id",
    "sequence_id",
    "start",
    "end",
    "motif",
    "score",
    "origin",
];

/// **La tabla del catálogo de microsatélites** (REQ-MAN-98): una fila por
/// locus del catálogo final, en su orden (por secuencia en el orden de la
/// referencia y por inicio), en base uno y cerrada. Un declarado compuesto
/// lleva sus motivos separados por coma y `.` como puntuación: sus fronteras
/// son las del usuario y el detector no le dio ninguna.
pub fn repeat_catalog_tsv_bytes(config: &EffectiveConfig) -> Result<Vec<u8>, Diagnostic> {
    use std::fmt::Write as _;
    let mut text = REPEAT_CATALOG_TSV_HEADER.join("\t");
    text.push('\n');
    for locus in config.repeat_loci() {
        let score = locus
            .detector_score()
            .map_or_else(|| ".".to_owned(), |score| score.to_string());
        let _ = writeln!(
            text,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            locus.id(),
            locus.sequence_id(),
            locus.start()?,
            locus.end()?,
            locus
                .motifs()
                .iter()
                .map(RepeatMotif::as_text)
                .collect::<Vec<_>>()
                .join(","),
            score,
            locus.origin().as_str(),
        );
    }
    Ok(text.into_bytes())
}

/// **El metadato del catálogo** (REQ-MAN-98): la referencia final y su huella,
/// la tabla y su huella, la versión del algoritmo, los criterios completos,
/// los recuentos del barrido por longitud de motivo y adónde fue a parar cada
/// tramo aceptado, los tramos que sustituye un declarado y los retirados por
/// una variante con su causa y la posición de esa variante.
///
/// Por longitud de motivo se cumple, y el juez lo exige: intervalos del
/// detector = descartes de las ocho etapas + aceptados, y aceptados =
/// sustituidos + retirados + sin copias haplotípicas + publicados.
pub fn repeat_catalog_metadata_document(
    config: &EffectiveConfig,
    reference_fasta_sha256: &str,
    table_sha256: &str,
) -> Result<Value, Diagnostic> {
    use crate::repeat_detection::{DETECTION_MOTIF_LENGTHS, DetectionStage};
    let detection = config.repeat_detection().ok_or_else(|| {
        Diagnostic::internal_invariant("results", "repeat_catalog_metadata").with(
            "detail",
            "el catálogo solo se publica con la sección de microsatélites",
        )
    })?;
    let scan = detection.scan();
    let admission = config.repeat_admission();
    let counts = (1..=DETECTION_MOTIF_LENGTHS)
        .map(|length| {
            let discarded = DetectionStage::ALL
                .iter()
                .map(|stage| {
                    (
                        stage.name().to_owned(),
                        json!(scan.counts().discarded(*stage, length)),
                    )
                })
                .collect::<serde_json::Map<_, _>>();
            let replaced = scan
                .replaced()
                .iter()
                .filter(|tract| tract.motif().len() == length)
                .count();
            let retired = detection
                .retired()
                .iter()
                .filter(|locus| locus.motif().len() == length)
                .count();
            let published = config
                .repeat_loci()
                .iter()
                .filter(|locus| {
                    locus.origin() == crate::application::RepeatLocusOrigin::Detected
                        && locus.motifs().iter().map(RepeatMotif::length).sum::<u64>()
                            == length as u64
                })
                .count();
            json!({
                "motif_length": length,
                "detector_intervals": scan.counts().detected(length),
                "discarded": discarded,
                "accepted": scan.counts().accepted(length),
                "replaced_by_declared": replaced,
                "retired_by_variant": retired,
                "without_haplotype_copies": scan.without_haplotype_copies()[length - 1],
                "published": published,
            })
        })
        .collect::<Vec<_>>();
    let mut document = json!({
        "document_kind": "repeat_catalog_metadata",
        "schema_version": "1",
        "coordinate_system": "base1_closed",
        "algorithm_version": crate::application::REPEAT_DETECTION_ALGORITHM_VERSION,
        "reference": {
            "reference_id": config.simulation_reference_id(),
            "fasta_sha256": reference_fasta_sha256,
        },
        "table": {"path": REPEAT_CATALOG_TSV_PATH, "sha256": table_sha256},
        "criteria": {
            "min_copies": detection.min_copies(),
            "min_purity": admission.min_purity(),
            "min_longest_run_units": admission.min_longest_run_units(),
            "max_units": detection.max_units(),
            "regions": detection_regions_json(detection),
        },
        "counts_by_motif_length": counts,
        "replaced_tracts": scan.replaced().iter().map(|tract| json!({
            "sequence_id": tract.sequence_id(),
            "start": tract.start(),
            "end": tract.end(),
            "motif": tract.motif(),
            "score": tract.score(),
        })).collect::<Vec<_>>(),
        "retired_tracts": detection.retired().iter().map(|retired| json!({
            "locus_id": retired.locus_id(),
            "sequence_id": retired.sequence_id(),
            "start": retired.start(),
            "end": retired.end(),
            "motif": retired.motif(),
            "score": retired.score(),
            "cause": retired.cause(),
            "variant": {
                "source": retired.variant().source().as_str(),
                "id": retired.variant().id(),
                "position": retired.variant().position(),
            },
        })).collect::<Vec<_>>(),
    });
    // **Las absorciones** (REQ-MAN-98, DTC-104), solo si las hay: sin ellas
    // el metadato conserva sus bytes (decidido el 03/11/2026).
    let absorbed = config
        .repeat_loci()
        .iter()
        .flat_map(|locus| {
            locus.absorbed().iter().map(move |variant| {
                Ok(json!({
                    "locus_id": locus.id(),
                    "sequence_id": locus.sequence_id(),
                    "start": locus.start()?,
                    "end": locus.end()?,
                    "cause": variant.cause(locus.sequence_id()),
                    "variant": {
                        "source": "population_snvs",
                        "id": variant.variant_id(),
                        "position": variant.position_1based(),
                    },
                }))
            })
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    if !absorbed.is_empty()
        && let Some(object) = document.as_object_mut()
    {
        object.insert("absorbed_variants".to_owned(), Value::Array(absorbed));
        object.insert(
            "absorption_limitations".to_owned(),
            json!(crate::application::ABSORPTION_LIMITATIONS),
        );
    }
    Ok(document)
}

/// El enlace con huella que la efectiva publica en `repeat_detection.catalog`.
#[must_use]
pub fn repeat_catalog_link_json(metadata_sha256: &str) -> Value {
    json!({
        "metadata_path": REPEAT_CATALOG_METADATA_PATH,
        "metadata_sha256": metadata_sha256,
    })
}

/// Ruta publicada de la tabla de alelos de los loci detectados (REQ-MAN-98,
/// DTC-104; entrega 4 bis).
pub const REPEAT_ALLELES_TSV_PATH: &str = crate::repeat_catalog_validation::ALLELES_PATH;
/// Lo que un rechazo de la tabla de alelos cita como contrato: la tabla no
/// tiene esquema JSON, y sus columnas las fija DTC-104.
const REPEAT_ALLELES_SCHEMA: &str = "repeat_alleles.tsv (columnas de DTC-104)";
/// Cabecera de la tabla de alelos, en su orden (DTC-104). Las cinco últimas
/// columnas son del locus y se repiten en cada fila suya.
pub const REPEAT_ALLELES_TSV_HEADER: [&str; 13] = [
    "locus_id",
    "allele_index",
    "sequence",
    "origin",
    "declared_frequency",
    "effective_frequency",
    "realized_copies",
    "realized_frequency",
    "drawn_events",
    "applied_events",
    "unapplied_events",
    "truth_tract_bases_bound",
    "vcf_tract_bases_bound",
];

/// La columna que la tabla de alelos gana solo cuando algún alelo es absorbido
/// de la matriz o `direct_event` (decidido por el responsable el 03/11/2026).
pub const REPEAT_ALLELES_VARIANT_ID_COLUMN: &str = "variant_id";

/// **La tabla de alelos de los loci detectados** (REQ-MAN-98, DTC-104): una
/// fila por alelo de cada detectado, en el orden del catálogo y, dentro de
/// cada locus, en el orden canónico del abanico. Solo la cabecera si no queda
/// ningún detectado.
///
/// Las copias realizadas salen de los sorteos y las bases de tracto del VCF de
/// lo medido al publicarlo, como en el manifiesto (DTC-097). La anotación de
/// cada alelo no se publica: se deriva de su secuencia y del motivo del
/// catálogo (decisión A2 del 01/11/2026).
pub fn repeat_alleles_tsv_bytes(
    config: &EffectiveConfig,
    draws: &[RepeatAlleleDraw],
    realized: &RealizedTractOutput,
) -> Result<Vec<u8>, Diagnostic> {
    let mut copies = BTreeMap::<(&str, usize), u64>::new();
    for draw in draws {
        *copies
            .entry((draw.locus_id(), draw.allele_index()))
            .or_insert(0) += 1;
    }
    repeat_alleles_tsv_bytes_with(
        config,
        |locus, index| copies.get(&(locus, index)).copied().unwrap_or(0),
        realized,
    )
}

/// El cuerpo de [`repeat_alleles_tsv_bytes`], con las copias realizadas de
/// cada alelo dadas por `copies_of(locus, índice)`. El juez de los recursos
/// publicados la llama con las copias que la tabla publicada dice, después de
/// atarlas a la verdad, para rehacer el resto de la tabla desde el TOML.
fn repeat_alleles_tsv_bytes_with(
    config: &EffectiveConfig,
    copies_of: impl Fn(&str, usize) -> u64,
    realized: &RealizedTractOutput,
) -> Result<Vec<u8>, Diagnostic> {
    use std::fmt::Write as _;
    let truth_bound = config
        .repeat_output_budget()
        .per_locus()
        .iter()
        .map(|locus| (locus.locus_id(), locus.truth_bases()))
        .collect::<BTreeMap<_, _>>();
    // Se queda la **primera** entrada de cada locus, como
    // `publish_measured_vcf_tract_bases`.
    let mut vcf_bound = BTreeMap::<&str, u64>::new();
    for (locus, bases) in &realized.vcf_by_locus {
        vcf_bound.entry(locus.as_str()).or_insert(*bases);
    }
    // **La columna `variant_id` existe solo si algún alelo la necesita**
    // (decidido por el responsable el 03/11/2026): sin absorciones ni alelos
    // `direct_event`, la tabla conserva sus trece columnas y sus bytes.
    let with_variant_ids = detected_repeat_loci(config).any(|locus| {
        locus
            .alleles()
            .iter()
            .any(|allele| allele.variant_id().is_some())
    });
    let mut text = REPEAT_ALLELES_TSV_HEADER.join("\t");
    if with_variant_ids {
        text.push('\t');
        text.push_str(REPEAT_ALLELES_VARIANT_ID_COLUMN);
    }
    text.push('\n');
    for locus in detected_repeat_loci(config) {
        let generation = locus
            .slippage()
            .and_then(crate::application::EffectiveRepeatSlippage::generation)
            .ok_or_else(|| {
                Diagnostic::internal_invariant("results", "repeat_alleles_tsv").with(
                    "detail",
                    format!("el detectado {} no tiene su abanico generado", locus.id()),
                )
            })?;
        let id = locus.id();
        let drawn = (0..locus.alleles().len())
            .map(|index| copies_of(id, index))
            .try_fold(0_u64, u64::checked_add)
            .ok_or_else(|| {
                Diagnostic::internal_invariant("results", "repeat_alleles_tsv")
                    .with("detail", "las copias realizadas desbordan")
            })?;
        for (index, allele) in locus.alleles().iter().enumerate() {
            let copies = copies_of(id, index);
            // Sin copias sorteadas no hay proporción: `.`, como el `null` del
            // manifiesto.
            let frequency = if drawn == 0 {
                ".".to_owned()
            } else {
                (copies as f64 / drawn as f64).to_string()
            };
            // Un absorbido o un `direct_event` no tiene frecuencia común: `.`.
            let (declared, effective) = if allele.has_population_frequencies() {
                (".".to_owned(), ".".to_owned())
            } else {
                (
                    allele.declared_frequency().to_string(),
                    allele.frequency().to_string(),
                )
            };
            let _ = write!(
                text,
                "{id}\t{index}\t{}\t{}\t{declared}\t{effective}\t{copies}\t{frequency}\t{}\t{}\t{}\t{}\t{}",
                allele.tract().as_text(),
                allele.origin().as_str(),
                generation.drawn_events(),
                generation.applied_events(),
                generation.unapplied_events(),
                truth_bound.get(id).copied().unwrap_or(0),
                vcf_bound.get(id).copied().unwrap_or(0),
            );
            if with_variant_ids {
                let _ = write!(text, "\t{}", allele.variant_id().unwrap_or("."));
            }
            text.push('\n');
        }
    }
    Ok(text.into_bytes())
}

/// El enlace con huella que la efectiva publica en
/// `repeat_detection.alleles_table`.
#[must_use]
pub fn repeat_alleles_link_json(table_sha256: &str) -> Value {
    json!({
        "path": REPEAT_ALLELES_TSV_PATH,
        "sha256": table_sha256,
    })
}

/// Publica cada locus con su motivo, su intervalo, su tope, sus alelos y la
/// **auditoría** de la normalización de sus frecuencias.
///
/// De cada alelo se publican la secuencia, la frecuencia **declarada tal y como
/// se escribió**, la frecuencia **efectiva** ya normalizada, y los valores
/// realizados que se derivan de la secuencia: unidades, pureza, interrupciones y
/// tirada más larga. La pureza no se puede declarar, solo leer.
///
/// Se publican las dos frecuencias porque, si la suma declarada no era
/// exactamente uno, la normalizada **no es la que el usuario escribió**, y
/// publicar solo una de las dos bajo un nombre que sugiere la otra es
/// exactamente el error que DTC-049 obliga a evitar.
fn repeat_loci_json(config: &EffectiveConfig) -> Result<Value, Diagnostic> {
    let mut loci = Vec::new();
    // **Solo los declarados** (REQ-MAN-95, DTC-104): los detectados van en el
    // catálogo y en la tabla de alelos, y la efectiva no crece con ellos.
    for locus in declared_repeat_loci(config) {
        let normalization = locus.normalization();
        loci.push(json!({
            "id": locus.id(),
            "origin": locus.origin().as_str(),
            "sequence_id": locus.sequence_id(),
            "start": locus.start()?,
            "end": locus.end()?,
            "motifs": locus.motifs().iter().map(RepeatMotif::as_text).collect::<Vec<_>>(),
            "motif_lengths": locus.motifs().iter().map(RepeatMotif::length).collect::<Vec<_>>(),
            "max_units": locus.max_units(),
            "admission": {
                "min_purity": locus.admission().min_purity(),
                "min_longest_run_units": locus.admission().min_longest_run_units(),
            },
            "frequency_normalization": {
                "tolerance": normalization.tolerance(),
                "sum_algorithm": "neumaier_sum_v1",
                "canonical_order": "locus_id,allele_index",
                "original_sum": normalization.original_sum(),
                "original_delta": normalization.original_delta(),
                "effective_sum": normalization.effective_sum(),
                "effective_delta": normalization.effective_delta(),
            },
            "alleles": locus.alleles().iter()
                .map(|allele| Value::Object(repeat_allele_json(allele)))
                .collect::<Vec<_>>(),
        }));
        // **Con inserción, `start`/`end` son del genoma final** (DTC-098), y
        // lo que el usuario escribió en el de partida se publica aparte.
        if let Some(declared) = locus.declared_position() {
            loci.last_mut()
                .and_then(Value::as_object_mut)
                .ok_or_else(|| {
                    Diagnostic::internal_invariant("results", "repeat_locus_declared")
                        .with("detail", "el locus recién insertado no es un objeto")
                })?
                .insert(
                    "declared".to_owned(),
                    match declared {
                        crate::application::DeclaredLocusPosition::Interval { start, end } => {
                            json!({"start": start, "end": end})
                        }
                        crate::application::DeclaredLocusPosition::InsertAfter(point) => {
                            json!({"insert_after": point})
                        }
                    },
                );
        }
        if let Some(units) = locus.reference_units() {
            loci.last_mut()
                .and_then(Value::as_object_mut)
                .ok_or_else(|| {
                    Diagnostic::internal_invariant("results", "repeat_locus_reference_units")
                        .with("detail", "el locus recién insertado no es un objeto")
                })?
                .insert("reference_units".to_owned(), json!(units));
        }
        if let Some(slippage) = locus.slippage() {
            loci.last_mut()
                .ok_or_else(|| {
                    Diagnostic::internal_invariant("results", "repeat_locus_slippage")
                        .with("detail", "el locus recién insertado desapareció")
                })?
                .as_object_mut()
                .ok_or_else(|| {
                    Diagnostic::internal_invariant("results", "repeat_locus_slippage")
                        .with("detail", "el locus publicado no es un objeto")
                })?
                .insert("slippage".to_owned(), slippage_json(slippage));
        }
    }
    Ok(Value::Array(loci))
}

/// Juez independiente de la contabilidad de bases de tracto.
///
/// # Qué comprueba, y por qué no es un espejo
///
/// Vuelve a contar las bases de tracto **releyendo los bytes publicados**: el
/// `truth.jsonl` como JSON línea a línea y el VCF como texto, sin tocar ni una
/// estructura del productor. Con esas dos cifras exige tres cosas:
///
/// 1. que coincidan con las que el manifiesto publica —si el productor contó
///    mal o mintió, aquí se ve—;
/// 2. que la cota del manifiesto sea la de la configuración efectiva;
/// 3. que lo realizado **no supere** la cota.
///
/// Las tres comparaciones enfrentan caminos distintos: la cota sale de lo
/// declarado, la cifra del manifiesto del recorrido de las estructuras en
/// memoria, y la de aquí de los bytes de los ficheros. Si los tres fueran la
/// misma función, ninguna de las tres podría fallar.
pub fn validate_published_tract_output_accounting(
    effective_path: &Path,
    effective_bytes: &[u8],
    manifest_path: &Path,
    manifest_bytes: &[u8],
    truth_path: &Path,
    vcf_path: Option<&Path>,
) -> Result<(), Diagnostic> {
    // Con la sección de microsatélites, el catálogo y la tabla de alelos se
    // leen junto a la configuración efectiva, en la raíz del paquete.
    judge_tract_output_accounting(
        effective_path.parent().unwrap_or_else(|| Path::new(".")),
        effective_path,
        effective_bytes,
        manifest_path,
        manifest_bytes,
        truth_path,
        vcf_path,
    )
    .map(drop)
}

/// El cuerpo de [`validate_published_tract_output_accounting`], que devuelve
/// además **lo recontado** sobre los bytes: el juez completo lo necesita para
/// rehacer, desde el TOML copiado, las cifras de tracto que los dos documentos
/// tienen que publicar (DT-052). Sin sección de loci no recuenta nada y
/// devuelve ceros: sin loci no hay registros ni piezas de repetición.
///
/// Con la sección de microsatélites (entrega 4 bis), cada registro de
/// repetición se atribuye al primer locus **del catálogo** que lo contiene
/// (`repeat_catalog.tsv`, no `repeat_loci` del manifiesto, que ya no lleva los
/// detectados), y la parte VCF de cada locus se lee de la efectiva para los
/// declarados y de la tabla de alelos para los detectados (REQ-VAL-62).
#[allow(clippy::too_many_arguments)]
fn judge_tract_output_accounting(
    root: &Path,
    effective_path: &Path,
    effective_bytes: &[u8],
    manifest_path: &Path,
    manifest_bytes: &[u8],
    truth_path: &Path,
    vcf_path: Option<&Path>,
) -> Result<RealizedTractOutput, Diagnostic> {
    let manifest: Value = serde_json::from_slice(manifest_bytes)
        .map_err(|error| manifest_error(manifest_path, format!("JSON no legible: {error}")))?;
    let Some(section) = manifest.get("repeat_loci") else {
        // Sin loci no hay contabilidad de tracto que juzgar, y exigirla sería
        // inventar una obligación donde el manifiesto no promete nada.
        return Ok(RealizedTractOutput::default());
    };
    let accounting = section
        .get("tract_output")
        .and_then(Value::as_object)
        .ok_or_else(|| repeat_section_error(manifest_path, "falta la contabilidad de tracto"))?;
    let read = |key: &str| -> Result<u64, Diagnostic> {
        accounting.get(key).and_then(Value::as_u64).ok_or_else(|| {
            repeat_section_error(manifest_path, "una cifra de tracto no es un entero")
        })
    };

    let effective: Value = serde_json::from_slice(effective_bytes)
        .map_err(|error| effective_error(effective_path, format!("JSON no legible: {error}")))?;
    let declared_bound = effective
        .get("repeat_output_budget")
        .and_then(|budget| budget.get("total_tract_bases_bound"))
        .and_then(Value::as_u64)
        .ok_or_else(|| {
            effective_error(
                effective_path,
                "la configuración efectiva no publica la cota de bases de tracto",
            )
        })?;
    if read("total_tract_bases_bound")? != declared_bound {
        return Err(repeat_section_error(
            manifest_path,
            "la cota del manifiesto no es la de la configuración efectiva",
        ));
    }

    let recomputed_truth = recount_truth_tract_bases(truth_path)?;
    // Con la sección de microsatélites, el catálogo y la tabla de alelos
    // publicados: el primero lleva todos los loci, y la segunda la parte VCF
    // de cada detectado.
    let detection_tables = if effective.get("repeat_detection").is_some() {
        let read = |path: &str| {
            fs::read(root.join(path)).map_err(|_| {
                repeat_section_error(
                    manifest_path,
                    "no se puede leer el catálogo de microsatélites o la tabla de alelos publicados",
                )
            })
        };
        Some((
            read(REPEAT_CATALOG_TSV_PATH)?,
            read(REPEAT_ALLELES_TSV_PATH)?,
        ))
    } else {
        None
    };
    let detected_alleles = detection_tables
        .as_ref()
        .map(|(_, alleles)| crate::repeat_catalog_validation::parse_alleles_table(alleles))
        .transpose()?
        .unwrap_or_default();
    // Los loci, en base uno e inclusivos: a cada registro de repetición se le
    // atribuye el primero, por posición, cuyo intervalo contiene. Con la
    // sección, los del catálogo; sin ella, los del manifiesto, que son todos.
    let loci = match &detection_tables {
        Some((catalog, _)) => crate::repeat_catalog_validation::published_catalog_loci(catalog)?
            .into_iter()
            .map(|locus| {
                (
                    locus.sequence_id.to_owned(),
                    locus.start,
                    locus.end,
                    locus.id.to_owned(),
                )
            })
            .collect::<BTreeSet<_>>(),
        None => section
            .get("loci")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
            .filter_map(|locus| {
                Some((
                    locus.get("sequence_id")?.as_str()?.to_owned(),
                    locus.get("start")?.as_u64()?,
                    locus.get("end")?.as_u64()?,
                    locus.get("id")?.as_str()?.to_owned(),
                ))
            })
            .collect::<BTreeSet<_>>(),
    };
    let (recomputed_vcf, recomputed_by_locus) = match vcf_path {
        None => (0, BTreeMap::new()),
        Some(path) => recount_vcf_tract_bases(path, &loci, manifest_path)?,
    };
    if recomputed_truth != read("realized_truth_tract_bases")?
        || recomputed_vcf != read("realized_vcf_tract_bases")?
    {
        return Err(repeat_section_error(
            manifest_path,
            "las bases de tracto realizadas no son las que los documentos publicados llevan",
        ));
    }
    // **La parte VCF de la cota es lo que el VCF lleva** (DTC-097): se mide al
    // publicar, de modo que tiene que coincidir con lo que este juez recuenta
    // sobre los bytes, y la configuración efectiva tiene que decir lo mismo,
    // en total y sumando por locus.
    if read("vcf_tract_bases_bound")? != recomputed_vcf {
        return Err(repeat_section_error(
            manifest_path,
            "la parte VCF de la cota no es lo que el VCF publicado lleva",
        ));
    }
    let effective_budget = effective.get("repeat_output_budget");
    if effective_budget
        .and_then(|budget| budget.get("vcf_tract_bases_bound"))
        .and_then(Value::as_u64)
        != Some(recomputed_vcf)
    {
        return Err(effective_error(
            effective_path,
            "la configuración efectiva no publica las bases de tracto que el VCF lleva",
        ));
    }
    // La parte VCF de cada detectado, una vez por locus (la tabla la repite
    // en cada fila suya; que todas digan lo mismo lo exige el bucle de abajo).
    let mut detected_seen = BTreeSet::new();
    let detected_vcf = detected_alleles
        .iter()
        .filter(|row| detected_seen.insert(row.locus_id))
        .fold(0_u64, |total, row| {
            total.saturating_add(row.vcf_tract_bases_bound)
        });
    let per_locus = effective_budget
        .and_then(|budget| budget.get("per_locus"))
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .map(|locus| locus.get("vcf_tract_bases_bound").and_then(Value::as_u64))
        .try_fold(0_u64, |total, bases| {
            bases.map(|bases| total.saturating_add(bases))
        })
        .map(|declared| declared.saturating_add(detected_vcf));
    if per_locus != Some(recomputed_vcf) {
        return Err(effective_error(
            effective_path,
            "las bases de tracto del VCF por locus no suman las del VCF publicado",
        ));
    }
    // Y cada locus, lo que llevan **sus** registros: sin esto, atribuir todo
    // al primer locus de la secuencia conservaría la suma.
    for locus in effective_budget
        .and_then(|budget| budget.get("per_locus"))
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
    {
        let id = locus.get("id").and_then(Value::as_str).unwrap_or_default();
        let published = locus.get("vcf_tract_bases_bound").and_then(Value::as_u64);
        if published != Some(recomputed_by_locus.get(id).copied().unwrap_or(0)) {
            return Err(effective_error(
                effective_path,
                format!(
                    "las bases de tracto del VCF del locus {id} no son las que llevan sus registros"
                ),
            ));
        }
    }
    // Y cada fila de cada detectado, lo que llevan los registros de su locus.
    for row in &detected_alleles {
        let expected = recomputed_by_locus.get(row.locus_id).copied().unwrap_or(0);
        if row.vcf_tract_bases_bound != expected {
            return Err(effective_error_for_schema(
                &root.join(REPEAT_ALLELES_TSV_PATH),
                REPEAT_ALLELES_SCHEMA,
                format!(
                    "las bases de tracto del VCF del detectado {} no son las que llevan sus registros",
                    row.locus_id
                ),
            ));
        }
    }
    let realized = recomputed_truth.saturating_add(recomputed_vcf);
    if realized != read("realized_total_tract_bases")? {
        return Err(repeat_section_error(
            manifest_path,
            "el total realizado no es la suma de sus dos términos",
        ));
    }
    if realized > declared_bound {
        return Err(repeat_section_error(
            manifest_path,
            "las bases de tracto realizadas superan la cota declarada",
        ));
    }
    Ok(RealizedTractOutput {
        truth_bases: recomputed_truth,
        vcf_bases: recomputed_vcf,
        vcf_by_locus: recomputed_by_locus.into_iter().collect(),
    })
}

/// Recuenta las bases de tracto releyendo el `truth.jsonl` como JSON, **línea
/// a línea**: la verdad puede medir cientos de megas, y leerla entera en una
/// cadena subía el pico de memoria del juez en más de un tercio (DT-052).
fn recount_truth_tract_bases(path: &Path) -> Result<u64, Diagnostic> {
    use std::io::BufRead;
    let unreadable =
        |error: std::io::Error| manifest_error(path, format!("verdad no legible: {error}"));
    let mut total = 0_u64;
    for line in std::io::BufReader::new(File::open(path).map_err(unreadable)?).lines() {
        let line = line.map_err(unreadable)?;
        if line.trim().is_empty() {
            continue;
        }
        let record: Value = serde_json::from_str(&line)
            .map_err(|error| manifest_error(path, format!("línea de verdad ilegible: {error}")))?;
        let mut add = |value: Option<&Value>| {
            if let Some(bases) = value.and_then(Value::as_str) {
                total = total.saturating_add(bases.len() as u64);
            }
        };
        for piece in record
            .get("current_pieces")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
            .chain(
                record
                    .get("history")
                    .and_then(Value::as_array)
                    .into_iter()
                    .flatten(),
            )
        {
            if piece.get("kind").and_then(Value::as_str) == Some("repeat_allele") {
                add(piece.get("bases"));
            }
        }
        for allele in record
            .get("alleles")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
        {
            if allele.get("kind").and_then(Value::as_str) == Some("repeat") {
                add(allele.get("bases"));
            }
        }
    }
    Ok(total)
}

/// Recuenta las bases de tracto releyendo el VCF como texto.
///
/// Un registro es de repetición si publica el recuento de secuencias
/// repetidas; sus bases son las de `REF` más las de cada `ALT`, que desde la
/// decisión S-09 llevan la secuencia completa del alelo.
fn recount_vcf_tract_bases(
    path: &Path,
    loci: &BTreeSet<(String, u64, u64, String)>,
    manifest_path: &Path,
) -> Result<(u64, BTreeMap<String, u64>), Diagnostic> {
    let mut total = 0_u64;
    let mut by_locus = BTreeMap::<String, u64>::new();
    for line in published_vcf_lines(path)? {
        let line = line?;
        if line.starts_with('#') {
            continue;
        }
        let fields = line.split('\t').collect::<Vec<_>>();
        let Some(info) = fields.get(7) else { continue };
        if !info.split(';').any(|field| field.starts_with("RN=")) {
            continue;
        }
        let mut bases = fields[3].len() as u64;
        for alternate in fields[4].split(',') {
            bases = bases.saturating_add(alternate.len() as u64);
        }
        total = total.saturating_add(bases);
        let position = fields[1].parse::<u64>().unwrap_or(0);
        let last = position
            .saturating_add(fields[3].len() as u64)
            .saturating_sub(1);
        // Un registro de repetición contiene siempre el intervalo de su
        // locus; si no contiene ninguno, el fichero no es el que se publicó.
        // Se toma el **primero** en el orden del conjunto, como al recorrerlo
        // entero, pero solo entre los loci de su secuencia que empiezan dentro
        // del registro: un locus contenido empieza en `[position, last]`
        // (F6.4.a.8d; antes, registros × loci).
        let Some((_, _, _, id)) = loci
            .range((fields[0].to_owned(), position, 0, String::new())..)
            .take_while(|(sequence, start, _, _)| sequence == fields[0] && *start <= last)
            .find(|(sequence, start, end, _)| {
                sequence == fields[0] && position <= *start && *end <= last
            })
        else {
            return Err(repeat_section_error(
                manifest_path,
                "un registro de repetición del VCF no contiene el intervalo de ningún locus",
            ));
        };
        let entry = by_locus.entry(id.clone()).or_insert(0);
        *entry = entry.saturating_add(bases);
    }
    Ok((total, by_locus))
}

/// Las líneas de un VCF publicado, de texto o BGZF, leídas **por flujo**: ni
/// los bytes ni el texto descomprimido se cargan enteros (DT-052). Un BGZF se
/// recorre antes bloque a bloque para rechazar el que declare más de 64 KiB
/// descomprimidos, que haría abortar al lector (DT-030).
fn published_vcf_lines(
    path: &Path,
) -> Result<impl Iterator<Item = Result<String, Diagnostic>>, Diagnostic> {
    use std::io::BufRead;
    let mut file = std::io::BufReader::new(
        File::open(path)
            .map_err(|error| manifest_error(path, format!("VCF no legible: {error}")))?,
    );
    let compressed = path.extension().is_some_and(|extension| extension == "gz");
    let reader: Box<dyn BufRead> = if compressed {
        crate::bgzf_blocks::reject_oversized_bgzf_blocks(&mut file)
            .map_err(|fault| manifest_error(path, format!("VCF BGZF no legible: {fault}")))?;
        Box::new(noodles_bgzf::io::Reader::new(file))
    } else {
        Box::new(file)
    };
    let path = path.to_path_buf();
    // Los mismos motivos que la lectura entera de antes: en un BGZF, cualquier
    // fallo es de descompresión; en texto, `InvalidData` es UTF-8 inválido.
    Ok(reader.lines().map(move |line| {
        line.map_err(|error| {
            let detail = if compressed {
                format!("VCF BGZF no legible: {error}")
            } else if error.kind() == std::io::ErrorKind::InvalidData {
                "VCF no es UTF-8".to_owned()
            } else {
                format!("VCF no legible: {error}")
            };
            manifest_error(&path, detail)
        })
    }))
}

/// Bases de tracto que los documentos publicados llevan de verdad.
///
/// Las dos cifras se cuentan **sobre lo publicado**, cada una donde se produce:
/// la de la verdad recorriendo el documento ya construido, la del VCF
/// recorriendo los registros ya agrupados. Ninguna de las dos sabe nada de la
/// cota.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct RealizedTractOutput {
    pub truth_bases: u64,
    pub vcf_bases: u64,
    /// Las bases del VCF por locus. Desde el 2 de octubre de 2026 son también
    /// la parte VCF de la cota publicada: se miden, no se estiman (DTC-097).
    pub vcf_by_locus: Vec<(String, u64)>,
}

impl RealizedTractOutput {
    #[must_use]
    pub const fn total_bases(&self) -> u64 {
        self.truth_bases.saturating_add(self.vcf_bases)
    }
}

/// Escribe en la configuración efectiva ya construida la parte VCF de la cota
/// de bases de tracto, **medida** al publicar el VCF (DTC-097).
///
/// La configuración la deja a cero, porque antes de construir las copias no
/// se conoce; esta función la completa con lo que el VCF lleva, por locus y en
/// total, y rehace el total de la cota. Sin sección de repeticiones no hace
/// nada.
pub fn publish_measured_vcf_tract_bases(document: &mut Value, realized: &RealizedTractOutput) {
    let Some(budget) = document
        .get_mut("repeat_output_budget")
        .and_then(Value::as_object_mut)
    else {
        return;
    };
    let truth = budget
        .get("truth_tract_bases_bound")
        .and_then(Value::as_u64)
        .unwrap_or(0);
    budget.insert(
        "vcf_tract_bases_bound".to_owned(),
        json!(realized.vcf_bases),
    );
    budget.insert(
        "total_tract_bases_bound".to_owned(),
        json!(truth.saturating_add(realized.vcf_bases)),
    );
    if let Some(loci) = budget.get_mut("per_locus").and_then(Value::as_array_mut) {
        // Las bases medidas por locus, en un mapa construido una vez y no
        // buscadas en la lista por cada locus, que crecía con el cuadrado de
        // los loci (paso F6.4.a.8i del plan de detección de microsatélites).
        // Se queda la **primera** entrada de cada locus, como la búsqueda de
        // antes.
        let mut measured_by_locus = BTreeMap::<&str, u64>::new();
        for (locus, bases) in &realized.vcf_by_locus {
            measured_by_locus.entry(locus.as_str()).or_insert(*bases);
        }
        for locus in loci {
            let measured = locus
                .get("id")
                .and_then(Value::as_str)
                .and_then(|id| measured_by_locus.get(id).copied())
                .unwrap_or(0);
            locus["vcf_tract_bases_bound"] = json!(measured);
        }
    }
}

/// Cota superior de bases de tracto publicadas, tal y como la calculó la
/// frontera de configuración.
///
/// Se publica **siempre** que el documento pueda declarar repeticiones, aunque
/// no declare ninguna: quien lea el documento tiene que poder ver contra qué
/// techo se admitió el escenario, y un techo ausente no se distingue de un
/// techo infinito.
fn repeat_output_budget_json(config: &EffectiveConfig) -> Value {
    let budget = config.repeat_output_budget();
    // La cota de cada locus **detectado** va en la tabla de alelos
    // (`truth_tract_bases_bound`), no aquí (DTC-104); los totales siguen
    // cubriendo todos los loci.
    let detected = detected_repeat_loci(config)
        .map(crate::application::EffectiveRepeatLocus::id)
        .collect::<BTreeSet<_>>();
    json!({
        "truth_tract_bases_bound": budget.truth_bases(),
        // Se mide al publicar el VCF y lo completa
        // `publish_measured_vcf_tract_bases`; antes no se conoce.
        "vcf_tract_bases_bound": 0,
        "total_tract_bases_bound": budget.truth_bases(),
        "declared_max_tract_output_bases": budget.declared_cap(),
        "truth_copies_per_haplotype_copy":
            crate::application::EffectiveRepeatOutputBudget::TRUTH_COPIES_PER_HAPLOTYPE_COPY,
        "per_locus": budget.per_locus().iter()
            .filter(|locus| !detected.contains(locus.locus_id()))
            .map(|locus| json!({
            "id": locus.locus_id(),
            "truth_tract_bases_bound": locus.truth_bases(),
            "vcf_tract_bases_bound": 0,
        })).collect::<Vec<_>>(),
    })
}

/// Bases de secuencia de tracto que un documento de verdad **lleva de verdad**.
///
/// # Por qué se cuenta aquí y no se deriva de la cota
///
/// Esta función recorre el documento ya construido y suma las bases de cada
/// tracto que publica: la vista vigente de cada copia, su historial y los
/// alelos de cada caso genotípico. No sabe nada de alelos declarados, de
/// individuos ni de ploidía, que es de lo único que se alimenta la cota. Son
/// dos caminos que no se tocan, y por eso compararlos dice algo.
#[must_use]
pub fn realized_truth_tract_bases(truth: &crate::truth_schema::TruthDocument) -> u64 {
    use crate::truth_schema::{TruthAllele, TruthCurrentPiece, TruthHistoryEvent, TruthRecord};

    let mut total = 0_u64;
    for record in &truth.records {
        match record {
            TruthRecord::HaplotypeCopy(copy) => {
                for piece in &copy.current_pieces {
                    if let TruthCurrentPiece::RepeatAllele { bases, .. } = piece {
                        total = total.saturating_add(bases.len() as u64);
                    }
                }
                for event in &copy.history {
                    if let TruthHistoryEvent::RepeatAllele { bases, .. } = event {
                        total = total.saturating_add(bases.len() as u64);
                    }
                }
            }
            TruthRecord::Genotype(genotype) => {
                for allele in &genotype.alleles {
                    if let TruthAllele::Repeat { bases, .. } = allele {
                        total = total.saturating_add(bases.len() as u64);
                    }
                }
            }
        }
    }
    total
}

/// Un alelo de repetición: su secuencia, sus frecuencias declarada y efectiva
/// y los **valores realizados** que se leen de su secuencia.
///
/// Los bloques se publican como **listas paralelas**, que es la forma que el
/// estándar VCF 4.5 define para una repetición compuesta: cuántas secuencias
/// repetidas tiene el alelo, y por cada una su motivo, la longitud del motivo,
/// el número de copias —decimal, porque puede acabar en unidad parcial— y las
/// bases totales. Publicarlas aquí con la misma forma hace que la proyección al
/// VCF sea un volcado y no una traducción.
///
/// La pureza, las interrupciones y la tirada más larga **no se pueden
/// declarar**: se calculan sobre la secuencia cada vez (decisión S-02). Por eso
/// el manifiesto y la configuración efectiva comparten esta función en vez de
/// escribirlas dos veces: dos copias podrían decir cosas distintas del mismo
/// alelo.
fn repeat_allele_json(allele: &EffectiveRepeatAllele) -> serde_json::Map<String, Value> {
    let annotation = allele.tract().annotation();
    let Value::Object(object) = json!({
        "sequence": allele.tract().as_text(),
        // **El origen va por alelo, no por locus.** Un documento con loci
        // declarados y loci generados tiene que poder distinguirlos alelo a
        // alelo sin volver a la configuración.
        "origin": allele.origin().as_str(),
        "declared_frequency": allele.declared_frequency(),
        "effective_frequency": allele.frequency(),
        "units": annotation.units_as_f64(),
        "purity": annotation.purity_as_f64(),
        "longest_run_units": annotation.longest_run_units(),
        "repeat_sequence_count": annotation.blocks().len(),
        "block_motifs": annotation.blocks().iter()
            .map(|block| block.motif().as_text()).collect::<Vec<_>>(),
        "block_motif_lengths": annotation.blocks().iter()
            .map(|block| block.motif().length()).collect::<Vec<_>>(),
        "block_unit_counts": annotation.blocks().iter()
            .map(BlockAnnotation::units_as_f64).collect::<Vec<_>>(),
        "block_bases": annotation.blocks().iter()
            .map(BlockAnnotation::length).collect::<Vec<_>>(),
        "interruptions": annotation.interruptions().iter().map(|interruption| {
            json!({"offset": interruption.start(), "length": interruption.length()})
        }).collect::<Vec<_>>(),
    }) else {
        unreachable!("json! de un objeto literal es un objeto");
    };
    let mut object = object;
    // **Un alelo absorbido o `direct_event`** (REQ-MAN-95, decidido el
    // 03/11/2026): sus frecuencias son por población o no se sortean, y van
    // como `null`; y lleva el identificador de su fila o de sus eventos.
    if allele.has_population_frequencies() {
        object.insert("declared_frequency".to_owned(), Value::Null);
        object.insert("effective_frequency".to_owned(), Value::Null);
    }
    if let Some(variant_id) = allele.variant_id() {
        object.insert("variant_id".to_owned(), json!(variant_id));
    }
    object
}

/// El generador de alelos por deslizamiento de un locus, tal y como se publica.
///
/// # Qué lleva y por qué cada cosa
///
/// - **Los parámetros** del generador, que dicen qué se pidió.
/// - **La versión del algoritmo** y **la del catálogo de ámbitos de azar**, sin
///   las cuales dos ejecuciones con la misma semilla y resultados distintos
///   serían indistinguibles de un defecto.
/// - **La contabilidad de la generación**: linajes, pasos sorteados, pasos
///   aplicados y, sobre todo, **eventos no aplicados al agotar el tracto**. Sin
///   esa última cifra, un servicio que ignorase en silencio los eventos
///   sobrantes y otro que los contase producirían el mismo tracto final y nadie
///   notaría la diferencia.
/// - **Las tres limitaciones declaradas del modelo**, palabra por palabra.
///   Son decisiones biológicas, no detalles: quien encadene un análisis sobre
///   estos datos tiene que leerlas sin abrir el código.
fn slippage_json(slippage: &EffectiveRepeatSlippage) -> Value {
    let settings = slippage.settings();
    let mut document = json!({
        "model": crate::repeat_slippage::SLIPPAGE_MODEL_STEPWISE,
        "step_units": crate::repeat_slippage::SLIPPAGE_STEP_UNITS,
        "mean_events": settings.mean_events(),
        "expansion_bias": settings.expansion_bias(),
        "algorithm": crate::repeat_slippage::SLIPPAGE_ALGORITHM,
        "count_algorithm": crate::repeat_slippage::SLIPPAGE_COUNT_ALGORITHM,
        "bias_algorithm": crate::repeat_slippage::SLIPPAGE_BIAS_ALGORITHM,
        "rng_scope": crate::repeat_slippage::SLIPPAGE_SCOPE,
        "rng_scope_catalog_version": crate::repeat_slippage::SLIPPAGE_SCOPE_CATALOG_VERSION,
        "limitations": crate::repeat_slippage::SLIPPAGE_LIMITATIONS,
    });
    if let Some(generation) = slippage.generation() {
        document["lineages"] = json!(generation.lineages());
        document["drawn_events"] = json!(generation.drawn_events());
        document["applied_events"] = json!(generation.applied_events());
        document["unapplied_events"] = json!(generation.unapplied_events());
    }
    document
}

/// Sección de repeticiones en tándem del manifiesto general.
///
/// # Qué añade respecto de la configuración efectiva, y por qué no basta con
/// aquella
///
/// La configuración efectiva describe **lo que se pidió**: los loci, sus
/// parámetros, sus alelos y las frecuencias declarada y normalizada. Lo que
/// solo el manifiesto puede decir es **lo que salió**: cuántas copias recibió
/// cada alelo en el sorteo y qué proporción representa. Copiar ahí la
/// frecuencia declarada sería publicar una afirmación falsa con nombre de
/// medida, y en un corpus pequeño la diferencia entre las dos es grande.
///
/// # Por qué la procedencia de la referencia va aquí
///
/// De ella depende el significado de todo lo demás: con una referencia real el
/// tracto **ya estaba ahí** con las interrupciones que tuviera, y la pureza es
/// un valor observado; con una simulada, el tracto lo puso el propio simulador
/// (decisión S-06). Quien lea el manifiesto sin la configuración tiene que
/// poder distinguir los dos casos.
///
/// Devuelve `None` cuando la configuración no declara ningún locus: sin loci no
/// hay sección, el manifiesto conserva su versión anterior y sus bytes son los
/// de siempre.
pub fn repeat_loci_manifest_json(
    config: &EffectiveConfig,
    draws: &[RepeatAlleleDraw],
    realized: &RealizedTractOutput,
) -> Result<Option<Value>, Diagnostic> {
    if config.repeat_loci().is_empty() {
        return Ok(None);
    }
    // Los sorteos de cada locus, agrupados una sola vez: recorrerlos todos por
    // cada locus era loci × sorteos, cuadrático con miles de loci (12 s con
    // 8 000, medido el 29/10/2026; F6.4.a.8e).
    let mut draws_by_locus = BTreeMap::<_, Vec<&RepeatAlleleDraw>>::new();
    for draw in draws {
        draws_by_locus
            .entry(draw.locus_id())
            .or_default()
            .push(draw);
    }
    let mut loci = Vec::new();
    // **Solo los declarados** (REQ-MAN-95, DTC-104). La sección existe
    // mientras el catálogo tenga algún locus, porque lleva la referencia, los
    // mínimos y la contabilidad de tracto de todos; su lista de loci puede
    // quedar vacía con solo detectados, cuyos alelos y copias van en la tabla
    // de alelos.
    for locus in declared_repeat_loci(config) {
        let drawn = draws_by_locus
            .get(locus.id())
            .map_or(&[][..], Vec::as_slice);
        let drawn_copies = drawn.len() as u64;
        let alleles = locus
            .alleles()
            .iter()
            .enumerate()
            .map(|(index, allele)| {
                let realized_copies = drawn
                    .iter()
                    .filter(|draw| draw.allele_index() == index)
                    .count() as u64;
                let mut object = repeat_allele_json(allele);
                object.insert("realized_copies".to_owned(), json!(realized_copies));
                // Sin copias sorteadas no hay proporción que publicar, y un
                // cero sería tan falso como cualquier otra cifra inventada.
                object.insert(
                    "realized_frequency".to_owned(),
                    if drawn_copies == 0 {
                        Value::Null
                    } else {
                        json!(realized_copies as f64 / drawn_copies as f64)
                    },
                );
                Value::Object(object)
            })
            .collect::<Vec<_>>();
        loci.push(json!({
            "id": locus.id(),
            "origin": locus.origin().as_str(),
            "sequence_id": locus.sequence_id(),
            "start": locus.start()?,
            "end": locus.end()?,
            "motifs": locus.motifs().iter().map(RepeatMotif::as_text).collect::<Vec<_>>(),
            "motif_lengths": locus.motifs().iter().map(RepeatMotif::length).collect::<Vec<_>>(),
            "max_units": locus.max_units(),
            "admission": {
                "min_purity": locus.admission().min_purity(),
                "min_longest_run_units": locus.admission().min_longest_run_units(),
            },
            "drawn_copies": drawn_copies,
            "alleles": alleles,
        }));
        if let Some(slippage) = locus.slippage() {
            loci.last_mut()
                .ok_or_else(|| {
                    Diagnostic::internal_invariant("results", "manifest_locus_slippage")
                        .with("detail", "el locus recién insertado desapareció")
                })?
                .as_object_mut()
                .ok_or_else(|| {
                    Diagnostic::internal_invariant("results", "manifest_locus_slippage")
                        .with("detail", "el locus publicado no es un objeto")
                })?
                .insert("slippage".to_owned(), slippage_json(slippage));
        }
    }
    Ok(Some(json!({
        "reference_id": config.simulation_reference_id(),
        "reference_source": match config.reference_source() {
            crate::application::EffectiveReferenceSource::Simulated => "simulated",
            crate::application::EffectiveReferenceSource::Supplied { .. } => "supplied",
        },
        "admission_defaults": {
            "min_purity": config.repeat_admission().min_purity(),
            "min_longest_run_units": config.repeat_admission().min_longest_run_units(),
        },
        // La cota se repite aquí **desde la configuración efectiva**, no se
        // recalcula: quien lea solo el manifiesto tiene que poder comparar las
        // dos cifras sin abrir el otro documento, y el juez independiente
        // comprueba que las dos coinciden.
        "tract_output": {
            "truth_tract_bases_bound": config.repeat_output_budget().truth_bases(),
            // La parte del VCF no se estima: es lo que el VCF lleva, medido al
            // publicarlo (DTC-097). Sin VCF, o si la ejecución falla antes de
            // escribirlo, es cero.
            "vcf_tract_bases_bound": realized.vcf_bases,
            "total_tract_bases_bound": config
                .repeat_output_budget()
                .truth_bases()
                .saturating_add(realized.vcf_bases),
            "realized_truth_tract_bases": realized.truth_bases,
            "realized_vcf_tract_bases": realized.vcf_bases,
            "realized_total_tract_bases": realized.total_bases(),
        },
        "loci": loci,
    })))
}

fn effective_initial_populations_json(config: &EffectiveConfig) -> Value {
    Value::Array(
        config
            .initial_populations()
            .iter()
            .map(|population| {
                let genotype_model = match population.genotype_model() {
                    EffectiveInitialGenotypeModel::HardyWeinberg => json!({"kind": "hwe"}),
                    EffectiveInitialGenotypeModel::FDiploid {
                        inbreeding_coefficient,
                    } => json!({"kind": "f_diploid", "inbreeding_coefficient": inbreeding_coefficient}),
                };
                let mut result = json!({
                    "population_id": population.population_id().as_str(),
                    "individual_count": population.individual_count(),
                    "individual_ids": population.individual_ids().iter().map(|id| id.as_str()).collect::<Vec<_>>(),
                    "ploidy": population.ploidy().copy_count(),
                    "genotype_model": genotype_model,
                });
                if let Some(founder_keys) = population.founder_keys() {
                    result["founder_keys"] =
                        json!(founder_keys.iter().map(|key| key.as_str()).collect::<Vec<_>>());
                }
                result
            })
            .collect(),
    )
}

fn direct_event_json(event: &EffectiveDirectEvent) -> Value {
    let common = |kind: &str| {
        json!({
            "event_id": event.event_id().as_str(),
            "individual_id": event.individual_id().as_str(),
            "phase": event.phase().copy_index(),
            "kind": kind,
            "contig": event.sequence_id().as_str(),
        })
    };
    match event {
        EffectiveDirectEvent::Snp {
            position_1based,
            reference,
            alternate,
            ..
        } => {
            let mut value = common("snp");
            let object = value.as_object_mut().expect("JSON object");
            object.insert("position_1based".to_owned(), json!(position_1based));
            object.insert("ref".to_owned(), json!(char::from(*reference)));
            object.insert("alt".to_owned(), json!(char::from(*alternate)));
            value
        }
        EffectiveDirectEvent::Insertion { point, bases, .. } => {
            let mut value = common("insertion");
            let object = value.as_object_mut().expect("JSON object");
            object.insert("point".to_owned(), json!(point));
            object.insert(
                "bases".to_owned(),
                json!(std::str::from_utf8(bases).expect("effective bases are canonical ASCII")),
            );
            value
        }
        EffectiveDirectEvent::Deletion { start, end, .. } => {
            let mut value = common("deletion");
            let object = value.as_object_mut().expect("JSON object");
            object.insert("start".to_owned(), json!(start));
            object.insert("end".to_owned(), json!(end));
            value
        }
    }
}

fn technical_event_json(config: &EffectiveConfig, event: &EffectiveTechnicalEvent) -> Value {
    let target = match event.target() {
        EffectiveTechnicalEventTarget::CoverageWgs(value) => json!({"coverage_wgs": value}),
        EffectiveTechnicalEventTarget::ReadCount(value) => json!({"read_count": value}),
    };
    let stutter_active = config.stutter_plan().is_active();
    // **Sin `expect` y sin recalcular la huella.** La escritura del documento
    // no puede entrar en pánico porque el recurso esté alterado —eso lo caza la
    // admisión, que sí lo comprueba—, y volver a digerir el recurso en cada
    // llamada era trabajo gratis: los hechos salen de las constantes.
    let profile = crate::technical_profile::f4_profile_facts(event.preparation());
    let mut document = json!({
        "event_id": event.event_id().as_str(),
        "individual_ids": event.individual_ids().iter().map(|id| id.as_str()).collect::<Vec<_>>(),
        "profile": {
            "id": profile.id(),
            "resource_path": profile.resource_path(),
            "sha256": profile.sha256(),
            "preparation": profile.preparation().as_str(),
            "insert_length": {
                "minimum_bases": profile.insert_length().minimum_bases(),
                "maximum_bases": profile.insert_length().maximum_bases(),
            },
        },
        "read_length": event.read_length(),
        "quality": {"acgt_phred": event.acgt_phred(), "n_phred": event.n_phred()},
        "sequencing_errors": {
            "requested_mode": event.sequencing_errors().as_str(),
            "effective_mode": event.sequencing_errors().as_str(),
            "qualities_represent_realized_error_probability": event.sequencing_errors().qualities_represent_realized_error_probability(),
        },
        "artifacts": {
            "chimera": {
                "rate": event.chimera_rate(),
            },
            "index_hopping": {
                "rate": event.index_hopping_rate(),
            },
            "pcr": event.pcr().map_or_else(
                || json!({"applicable": event.pcr_duplicates_applicable()}),
                crate::pcr_amplification::effective_settings_document,
            ),
            "optical_duplicates": {
                "realized_pairs": event.realized_optical_duplicate_pairs(),
            },
            "gc": {
                "mode": event
                    .pcr()
                    .map_or("neutral", crate::pcr_amplification::PcrSettings::gc_mode),
            },
            "adapters": {"enabled": false},
        },
        "biological_contamination": {
            "percent_range": {
                "minimum": event.biological_contamination().minimum_percent(),
                "maximum": event.biological_contamination().maximum_percent(),
            },
            "recipient_ids": resolved_contamination_recipients(event),
        },
        // El catálogo es el **más alto** cuya etapa abre este evento. La
        // amplificación estrena el v5 y no desplaza ninguna decisión: las
        // trece heredadas siguen en el v3 y las dos del tartamudeo en el v4.
        // Con tartamudeo clonal la amplificación abre además las decisiones de
        // linaje y publica el v6 (DTC-092); hasta el 12/10/2026 aquí se
        // publicaba el v5 aunque el bloque de la amplificación dijera v6, y el
        // esquema de la efectiva rechazaba el documento (DT-040). El catálogo
        // sale de la misma función que el del bloque, de modo que los dos no
        // pueden volver a separarse.
        "rng_catalog": if let Some(pcr) = event.pcr() {
            pcr.rng_catalog()
        } else if stutter_active {
            crate::randomness::F4_TECHNICAL_RNG_CATALOG_V4
        } else {
            crate::randomness::F4_TECHNICAL_RNG_CATALOG_V3
        },
        "id_catalog": f4_id_catalog_value(),
        "libraries": resolved_technical_libraries(config, event),
        "target": target,
    });
    // La clave se **añade** solo cuando el evento abre de verdad la etapa
    // `stutter`. Escribirla siempre, aunque fuera con el interruptor apagado,
    // cambiaría los bytes de toda configuración efectiva ya publicada.
    if stutter_active && let Some(object) = document.as_object_mut() {
        object.insert(
            "stutter".to_owned(),
            crate::stutter::effective_settings_document(event.stutter()),
        );
    }
    document
}

fn resolved_technical_libraries(
    config: &EffectiveConfig,
    event: &EffectiveTechnicalEvent,
) -> Vec<Value> {
    let reference_id = ReferenceId::parse(config.simulation_reference_id(), "effective_config")
        .expect("effective configuration preserves a valid reference ID");
    let identities = derive_technical_identity_plan(
        config.reproducibility().root_seed(),
        &reference_id,
        event.event_id().clone(),
        event.individual_ids(),
    )
    .expect("effective technical event preserves derivable identities");
    let recipients = resolved_contamination_recipients(event)
        .into_iter()
        .filter_map(|value| value.as_str().map(str::to_owned))
        .collect::<std::collections::BTreeSet<_>>();
    identities
        .libraries()
        .map(|identity| {
            let configured = event
                .libraries()
                .iter()
                .find(|library| library.individual_id() == identity.individual_id())
                .expect("effective event has one configured library per individual");
            json!({
                "individual_id": identity.individual_id().as_str(),
                "library_id": identity.library_id().as_str(),
                "i7": configured.i7(),
                "i5": configured.i5(),
                "is_contamination_recipient": recipients.contains(identity.individual_id().as_str()),
            })
        })
        .collect()
}

fn resolved_contamination_recipients(event: &EffectiveTechnicalEvent) -> Vec<Value> {
    event
        .biological_contamination()
        .configured_recipients()
        .map(|recipients| recipients.to_vec())
        .unwrap_or_else(|| event.individual_ids().to_vec())
        .into_iter()
        .map(|id| json!(id.as_str()))
        .collect()
}

fn f4_id_catalog_value() -> Value {
    json!({
        "version": crate::identity::ID_CATALOG_VERSION,
        "derivations": {
            "v1": ["execution", "reference", "individual", "event", "batch", "library", "read_group", "template"],
            "v2": ["PreHopInstanceId", "TechnicalPairId"],
        }
    })
}

/// Bloque `profile` que corresponde a un perfil incorporado.
///
/// Se construye **desde el perfil resuelto**, no desde literales repetidos:
/// así la ruta, la huella y la preparación que el documento publica son las
/// mismas que el validador del recurso ya comprobó, y no pueden separarse.
fn f4_technical_profile_object(profile_id: &str) -> Option<Value> {
    let profile = crate::technical_profile::f4_profile_facts_by_id(profile_id)?;
    Some(json!({
        "id": profile.id(),
        "resource_path": profile.resource_path(),
        "sha256": profile.sha256(),
        "preparation": profile.preparation().as_str(),
        "insert_length": {
            "minimum_bases": profile.insert_length().minimum_bases(),
            "maximum_bases": profile.insert_length().maximum_bases(),
        },
    }))
}

pub fn effective_config_document_with_population_snvs(
    config: &EffectiveConfig,
    authorizations: crate::execution::ExecutionAuthorizations,
    output: ReferenceOutput<'_>,
    reductions: &[ReducedReferenceOutput<'_>],
    population_snvs: Option<&PopulationSnvsManifestLink>,
) -> Result<Value, Diagnostic> {
    let mut document = effective_config_document_with_reductions(config, output, reductions)?;
    let object = document.as_object_mut().ok_or_else(|| {
        Diagnostic::internal_invariant(
            "effective-config",
            "effective_config_document_is_not_object",
        )
    })?;
    object.insert(
        "authorizations".to_owned(),
        json!({
            "allow_empty_snv_matrix": authorizations.allow_empty_snv_matrix,
            "allow_incompatible_genotypes": authorizations.allow_incompatible_genotypes,
        }),
    );
    object.insert(
        "population_snvs".to_owned(),
        population_snvs.map_or(Value::Null, population_snvs_link_json),
    );
    Ok(document)
}

#[must_use]
pub fn general_manifest_document(manifest: &GeneralManifest<'_>) -> Value {
    let mut document = json!({
        "manifest_kind": "gps_execution_manifest",
        "schema_version": if manifest.repeat_loci.is_some() {
            GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS
        } else {
            GENERAL_MANIFEST_SCHEMA_VERSION
        },
        "execution_id": manifest.execution_id,
        "state": manifest.state.as_str(),
        "configuration_input": manifest.configuration_input.map(|input| json!({
            "kind": input.kind,
            "original_path": input.original_path,
            "artifact_id": input.copy.id,
        })),
        "effective_config_artifact_id": manifest.effective_config.map(|artifact| artifact.id.as_str()),
        "references": manifest.references.iter().map(manifest_reference_json).collect::<Vec<_>>(),
        "reference_reductions": manifest.reduced_references.iter().map(manifest_reduction_json).collect::<Vec<_>>(),
        "population_snvs": manifest.population_snvs.map(population_snvs_link_json),
        "vcf_outputs": manifest
            .vcf_outputs
            .iter()
            .map(|link| vcf_output_json(link, manifest.repeat_loci.is_some()))
            .collect::<Vec<_>>(),
        "authorizations": {
            "allow_empty_snv_matrix": manifest.authorizations.allow_empty_snv_matrix,
            "allow_incompatible_genotypes": manifest.authorizations.allow_incompatible_genotypes,
        },
        "output_categories": output_categories(manifest),
        "artifacts": manifest.artifacts.iter().map(ArtifactRecord::to_json).collect::<Vec<_>>(),
        "diagnostics": manifest.diagnostics.iter().map(|diagnostic| json!({
            "code": diagnostic.code(),
            "message": diagnostic.message(),
        })).collect::<Vec<_>>(),
        "technical_events": manifest.events.map_or_else(Vec::new, |events| {
            events.iter().map(|link| technical_event_manifest_json(link, manifest)).collect()
        }),
    });
    if let Some(events) = manifest.events {
        document["events"] = Value::Array(events.iter().map(manifest_event_json).collect());
    }
    if let Some(repeat_loci) = manifest.repeat_loci {
        document["repeat_loci"] = repeat_loci.clone();
    }
    document
}

fn technical_event_manifest_json(
    link: &ManifestEventLink,
    manifest: &GeneralManifest<'_>,
) -> Value {
    let event_manifest = manifest
        .artifacts
        .iter()
        .find(|artifact| artifact.id == link.manifest_artifact_id);
    json!({
        "event_id": link.event_id,
        "effective_config": manifest.effective_config.map(ArtifactRecord::to_json),
        "profile": {
            "id": link.profile_id,
            "sha256": link.profile_sha256,
        },
        "rng_catalog": link.rng_catalog,
        "id_catalog": f4_id_catalog_value(),
        "artifacts": {
            "chimera": {
                "rate": link.chimera_rate,
                "realized_pairs": link.realized_chimera_pairs,
            }
        },
        "event_manifest": event_manifest.map(ArtifactRecord::to_json),
    })
}

fn manifest_event_json(link: &ManifestEventLink) -> Value {
    json!({
        "event_id": link.event_id,
        "state": link.state.as_str(),
        "manifest_artifact_id": link.manifest_artifact_id,
    })
}

/// La activación VCF de la configuración efectiva.
///
/// La versión 6 publica además la del algoritmo de normalización, que DTC-064
/// exige registrar; la 4, ya cerrada, no la lleva. Es la única forma de esta
/// sección, y la usan tanto quien escribe el documento como quien lo
/// reconstruye desde el TOML para compararlo.
fn effective_vcf_output_json(config: &EffectiveConfig) -> Value {
    config.vcf_output().map_or(Value::Null, |mode| {
        let mode = match mode {
            VcfOutputMode::Text => "text",
            VcfOutputMode::Bgzf => "bgzf",
        };
        if config.document_version() == DeclaredDocumentVersion::V4 {
            json!({"mode": mode, "normalization_version": VCF_NORMALIZATION_VERSION})
        } else {
            json!({"mode": mode})
        }
    })
}

/// Enlace VCF del manifiesto general. La versión 6 registra la versión del
/// algoritmo de normalización (DTC-064); la 4, ya cerrada, no.
fn vcf_output_json(link: &VcfManifestLink, with_normalization_version: bool) -> Value {
    let mut value = json!({
        "state": link.state.as_str(),
        "reference_id": link.reference_id,
        "samples": link.samples,
        "mode": match link.mode { VcfOutputMode::Text => "text", VcfOutputMode::Bgzf => "bgzf" },
        "vcf_artifact_id": link.vcf_artifact_id,
        "index_kind": link.index_kind.map(|kind| match kind { VcfIndexKind::Tbi => "tbi", VcfIndexKind::Csi => "csi" }),
        "index_artifact_id": link.index_artifact_id,
    });
    if with_normalization_version {
        value["normalization_version"] = json!(VCF_NORMALIZATION_VERSION);
    }
    value
}

fn population_snvs_link_json(link: &PopulationSnvsManifestLink) -> Value {
    let mut object = serde_json::Map::from_iter([
        ("mode".to_owned(), json!(link.mode)),
        ("metadata_sha256".to_owned(), json!(link.metadata_sha256)),
        (
            "metadata_artifact_id".to_owned(),
            json!(link.metadata_artifact_id),
        ),
        (
            "normalization_audit".to_owned(),
            link.normalization_audit.clone(),
        ),
    ]);
    if let Some(statistics) = &link.initial_population_statistics {
        object.insert(
            "initial_population_statistics".to_owned(),
            statistics.clone(),
        );
    }
    if let Some(indels) = &link.generated_indels {
        object.insert("generated_indels".to_owned(), indels.clone());
    }
    Value::Object(object)
}

pub fn write_json_document(
    path: &Path,
    relative_path: &Path,
    document: &Value,
) -> Result<ArtifactIdentity, Diagnostic> {
    let bytes = json_document_bytes(document)?;
    let mut file = File::create(path).map_err(|error| io_error(path, "create", error))?;
    file.write_all(&bytes)
        .map_err(|error| io_error(path, "write", error))?;
    file.flush()
        .map_err(|error| io_error(path, "flush", error))?;
    drop(file);
    identify_file(path, relative_path)
}

pub fn json_document_bytes(document: &Value) -> Result<Vec<u8>, Diagnostic> {
    let mut bytes = serde_json::to_vec_pretty(document).map_err(json_error)?;
    bytes.push(b'\n');
    Ok(bytes)
}

/// Analiza y valida el contrato propio y la resolución de todos los enlaces.
pub fn validate_general_manifest_bytes(path: &Path, bytes: &[u8]) -> Result<(), Diagnostic> {
    parse_general_manifest_bytes(path, bytes).map(|_| ())
}

/// Relee cada manifiesto de evento enlazado por la raíz y comprueba que sus
/// hechos físicos siguen siendo exactamente los del catálogo general. Esta
/// puerta es deliberadamente independiente de la configuración efectiva para
/// que también proteja un fallo controlado que ya no la publica.
pub fn validate_published_event_manifests(
    root: &Path,
    manifest_path: &Path,
    manifest_bytes: &[u8],
) -> Result<(), Diagnostic> {
    let records = parse_general_manifest_bytes(manifest_path, manifest_bytes)?;
    // Inalcanzables, esta lectura y la comprobación de la raíz de debajo: `parse_general_manifest_bytes`, justo
    // arriba, ya leyó estos mismos bytes como JSON y exigió que la raíz fuera un objeto.
    let document: Value = serde_json::from_slice(manifest_bytes)
        .map_err(|error| manifest_error(manifest_path, format!("JSON no legible: {error}")))?;
    let object = document
        .as_object()
        .ok_or_else(|| manifest_error(manifest_path, "la raíz no es un objeto"))?;
    let catalog = records
        .iter()
        .map(|record| (record.id.as_str(), record))
        .collect::<BTreeMap<_, _>>();
    let Some(events) = object.get("events") else {
        return Ok(());
    };
    let mut linked_event_artifacts = BTreeSet::new();
    let mut linked_fastq_artifacts = BTreeSet::new();
    // Inalcanzables, la lista y la forma de cada enlace: `validate_manifest_events`, que corre dentro de
    // `parse_general_manifest_bytes`, ya exigió una lista de objetos.
    for event in events
        .as_array()
        .ok_or_else(|| manifest_error(manifest_path, "events no es una lista"))?
    {
        let link = event
            .as_object()
            .ok_or_else(|| manifest_error(manifest_path, "un enlace de evento no es objeto"))?;
        let event_id = required_non_empty_text(link, "event_id", manifest_path)?;
        let state = required_non_empty_text(link, "state", manifest_path)?;
        let manifest_id = required_non_empty_text(link, "manifest_artifact_id", manifest_path)?;
        linked_event_artifacts.insert(manifest_id.to_owned());
        // Inalcanzable: `validate_manifest_events` ya exigió, con `require_artifact_kind`, que el enlace esté en
        // el catálogo con la clase `event_manifest`.
        let artifact = catalog.get(manifest_id).ok_or_else(|| {
            manifest_error(manifest_path, "el artefacto del manifiesto de evento falta")
        })?;
        let event_path = root.join(&artifact.path);
        let observed = identify_file(&event_path, Path::new(&artifact.path))?;
        if observed.size_bytes() != artifact.size_bytes || observed.digest() != artifact.digest {
            return Err(manifest_error(
                manifest_path,
                "el manifiesto de evento no coincide con su identidad publicada",
            ));
        }
        let bytes = fs::read(&event_path)
            .map_err(|error| io_error(&event_path, "read_event_manifest", error))?;
        validate_event_manifest_bytes(Path::new(&artifact.path), &bytes)?;
        // Inalcanzable: `validate_event_manifest_bytes`, justo arriba, ya leyó estos mismos bytes como JSON.
        // Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks` (un evento que no es JSON).
        let event_document: Value = serde_json::from_slice(&bytes).map_err(|error| {
            manifest_error(
                manifest_path,
                format!("el manifiesto de evento no es JSON legible: {error}"),
            )
        })?;
        if event_document.get("event_id").and_then(Value::as_str) != Some(event_id)
            || event_document.get("state").and_then(Value::as_str) != Some(state)
        {
            return Err(manifest_error(
                manifest_path,
                "el enlace general no coincide con el manifiesto de evento",
            ));
        }
        // Inalcanzables, `reference.fasta` y `outputs` de abajo, y el `artifact` y el `id` de cada salida
        // completa: el juez del manifiesto de evento, que corre justo arriba, exige estos campos con su forma.
        // Intento ejecutado: `unreachable_event_catalog_guards_are_shadowed_by_the_event_judge`.
        let reference = event_document
            .get("reference")
            .and_then(Value::as_object)
            .and_then(|reference| reference.get("fasta"))
            .ok_or_else(|| manifest_error(manifest_path, "falta FASTA de evento"))?;
        validate_event_artifact_against_catalog(reference, &catalog, manifest_path)?;
        for artifact in event_document
            .get("outputs")
            .and_then(Value::as_array)
            .ok_or_else(|| manifest_error(manifest_path, "faltan salidas de evento"))?
        {
            if artifact.get("state").and_then(Value::as_str) == Some("complete") {
                let physical = artifact.get("artifact").ok_or_else(|| {
                    manifest_error(manifest_path, "artefacto completo de evento ausente")
                })?;
                validate_event_artifact_against_catalog(physical, &catalog, manifest_path)?;
                let id = physical.get("id").and_then(Value::as_str).ok_or_else(|| {
                    manifest_error(manifest_path, "artefacto completo de evento sin ID")
                })?;
                linked_fastq_artifacts.insert(id.to_owned());
            }
        }
    }
    let cataloged_event_artifacts = records
        .iter()
        .filter(|artifact| artifact.kind == "event_manifest")
        .map(|artifact| artifact.id.clone())
        .collect::<BTreeSet<_>>();
    let cataloged_fastq_artifacts = records
        .iter()
        .filter(|artifact| artifact.kind == "fastq")
        .map(|artifact| artifact.id.clone())
        .collect::<BTreeSet<_>>();
    if cataloged_event_artifacts != linked_event_artifacts
        || cataloged_fastq_artifacts != linked_fastq_artifacts
    {
        return Err(manifest_error(
            manifest_path,
            "el catálogo contiene o omite artefactos de evento respecto de sus manifiestos enlazados",
        ));
    }
    Ok(())
}

fn validate_event_artifact_against_catalog(
    value: &Value,
    catalog: &BTreeMap<&str, &ArtifactRecord>,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    // Inalcanzables, la forma de este artefacto y su identificador: el juez del manifiesto de evento ya exige un
    // objeto con `id` en `reference.fasta` y en cada salida completa. Intento ejecutado: `unreachable_event_catalog_guards_are_shadowed_by_the_event_judge`.
    let object = value
        .as_object()
        .ok_or_else(|| manifest_error(manifest_path, "artefacto de evento inválido"))?;
    let id = object
        .get("id")
        .and_then(Value::as_str)
        .ok_or_else(|| manifest_error(manifest_path, "artefacto de evento sin ID"))?;
    let record = catalog
        .get(id)
        .ok_or_else(|| manifest_error(manifest_path, "artefacto de evento no catalogado"))?;
    if value != &record.to_json() {
        return Err(manifest_error(
            manifest_path,
            "artefacto de evento no coincide con el catálogo físico general",
        ));
    }
    Ok(())
}

/// Resuelve una referencia exclusivamente desde su manifiesto general F1 y
/// comprueba que el FASTA enlazado sigue teniendo los bytes declarados.
///
/// Es la frontera reutilizable de DTC-060: el llamador aporta conjuntamente el
/// manifiesto y el `reference_id`; ni una ruta FASTA libre ni un ID aislado
/// pueden llegar al consumidor posterior.
///
/// `reused_snv_metadata` es la ruta de los metadatos de la matriz de SNV si el
/// paquete la reutilizó (`mode = "reuse"`); conviene una ruta absoluta, porque
/// una relativa se resuelve contra el directorio de trabajo. Ver
/// [`validate_published_resources`].
///
/// Esta función juzga además la verdad entera del paquete (DT-023, cerrada por
/// aceptación): su coste es el de ese juicio, y debe reconsiderarse si una orden
/// de la CLI la usa con paquetes grandes.
pub fn resolve_manifest_reference(
    manifest_path: &Path,
    reference_id: &ReferenceId,
    reused_snv_metadata: Option<&Path>,
) -> Result<ResolvedManifestReference, Diagnostic> {
    let bytes = fs::read(manifest_path).map_err(|error| {
        Diagnostic::io("GPS-IO-001", "Una operación de lectura o escritura falló.")
            .with("path", manifest_path.display().to_string())
            .with("operation", "read_reference_manifest")
            .with("detail", error.to_string())
    })?;
    let artifacts = parse_general_manifest_bytes(manifest_path, &bytes)?;
    // Inalcanzable: solo falta el directorio padre en la raíz del sistema de ficheros o en la ruta vacía, y la
    // lectura de arriba falla antes con un directorio o con nada.
    let parent = manifest_path.parent().ok_or_else(|| {
        manifest_error(
            manifest_path,
            "el manifiesto no tiene un directorio padre para resolver recursos",
        )
    })?;
    // Inalcanzables, esta lectura y la lista `references` de debajo: `parse_general_manifest_bytes`, justo arriba,
    // ya leyó estos bytes y exigió la lista (`validate_references`).
    let document: Value = serde_json::from_slice(&bytes).map_err(|error| {
        manifest_error(
            manifest_path,
            format!("JSON no legible tras validación: {error}"),
        )
    })?;
    let references = document
        .get("references")
        .and_then(Value::as_array)
        .ok_or_else(|| manifest_error(manifest_path, "falta references tras validación"))?;
    let fasta_artifact_id = references
        .iter()
        .filter_map(Value::as_object)
        .find(|reference| {
            reference.get("id").and_then(Value::as_str) == Some(reference_id.as_str())
        })
        .and_then(|reference| reference.get("fasta_artifact_id").and_then(Value::as_str))
        .ok_or_else(|| {
            manifest_error(
                manifest_path,
                format!(
                    "la referencia solicitada no existe: {}",
                    reference_id.as_str()
                ),
            )
        })?;
    // Inalcanzable: `validate_references` ya exigió que el FASTA de cada referencia esté en el catálogo con la
    // clase `reference_fasta`.
    let fasta = artifacts
        .iter()
        .find(|artifact| artifact.id == fasta_artifact_id && artifact.kind == "reference_fasta")
        .cloned()
        .ok_or_else(|| {
            manifest_error(
                manifest_path,
                format!("el FASTA de referencia no existe: {fasta_artifact_id}"),
            )
        })?;
    let fasta_path = parent.join(&fasta.path);
    let observed = identify_file(&fasta_path, &fasta.path)?;
    if observed.size_bytes() != fasta.size_bytes || observed.digest() != fasta.digest {
        return Err(artifact_identity_error()
            .with("path", fasta_path.display().to_string())
            .with("expected_size", fasta.size_bytes.to_string())
            .with("observed_size", observed.size_bytes().to_string())
            .with("expected_digest", &fasta.digest)
            .with("observed_digest", observed.digest()));
    }

    // El digest del FASTA seleccionado no autentica por sí solo una referencia
    // reducida: su mapa puede haber sido sustituido conservando intactos el
    // FASTA y sus metadatos. Reutilizamos la puerta física F1 para reconstruir
    // todas las relaciones de la publicación antes de entregar cualquier
    // enlace al consumidor F2.
    let effective_id = document
        .get("effective_config_artifact_id")
        .and_then(Value::as_str)
        .ok_or_else(|| manifest_error(manifest_path, "falta effective_config_artifact_id"))?;
    // Inalcanzable: el lector del manifiesto ya exigió que `effective_config_artifact_id`, si no es nulo, esté en
    // el catálogo con la clase `effective_config`.
    let effective = artifacts
        .iter()
        .find(|artifact| artifact.id == effective_id && artifact.kind == "effective_config")
        .ok_or_else(|| {
            manifest_error(
                manifest_path,
                format!("la configuración efectiva no existe: {effective_id}"),
            )
        })?;
    let effective_path = parent.join(&effective.path);
    let effective_bytes = fs::read(&effective_path)
        .map_err(|error| io_error(&effective_path, "read_effective_config", error))?;
    validate_published_resources(
        parent,
        &effective_path,
        &effective_bytes,
        manifest_path,
        &bytes,
        reused_snv_metadata,
    )?;
    Ok(ResolvedManifestReference {
        reference_id: reference_id.clone(),
        fasta_path,
        fasta,
    })
}

/// Valida la configuración efectiva releyéndola y cruza todos sus enlaces con
/// el catálogo y los enlaces semánticos del manifiesto ya validado.
pub fn validate_effective_config_against_manifest_bytes(
    effective_path: &Path,
    effective_bytes: &[u8],
    manifest_path: &Path,
    manifest_bytes: &[u8],
) -> Result<(), Diagnostic> {
    // El esquema que el diagnóstico cita sale de la versión que el documento
    // **declara**, no de una constante. Denunciar siempre el de la versión 4
    // mandaba a mirar un fichero que no era el suyo en cuanto el escenario
    // declaraba repeticiones.
    let version = effective_schema_version(effective_path, effective_bytes)?;
    match version {
        EFFECTIVE_CONFIG_SCHEMA_VERSION | EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS => {
            validate_effective_config_v3_against_manifest_bytes(
                effective_path,
                effective_bytes,
                manifest_path,
                manifest_bytes,
            )
            .map_err(|error| {
                retag_effective_config_schema(
                    error,
                    effective_config_schema_file_for(version),
                    effective_path,
                )
            })
        }
        _ => unreachable!("effective_schema_version only returns supported versions"),
    }
}

/// El esquema que hay que citar en un diagnóstico de la configuración
/// efectiva, según la versión que el documento declara.
fn effective_config_schema_file_for(version: &str) -> &'static str {
    if version == EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS {
        "effective-config-v6.schema.json"
    } else {
        "effective-config-v4.schema.json"
    }
}

/// Reescribe el esquema citado, **solo** si el diagnóstico habla de la
/// configuración efectiva.
///
/// # Por qué las dos condiciones y no solo una
///
/// Esta validación mira **dos** documentos, y sus dos familias de diagnóstico
/// viajan por el mismo `Result`. Retiquetar por el código solo convertiría un
/// rechazo del manifiesto general en uno que cita el esquema de la
/// configuración efectiva: cambiaría un destino equivocado por otro. Se exige
/// que coincidan la **ruta** y la **familia** del esquema ya citado.
fn retag_effective_config_schema(
    error: Diagnostic,
    schema: &'static str,
    effective_path: &Path,
) -> Diagnostic {
    if error.code() != "GPS-FMT-006" {
        return error;
    }
    let context = error.context();
    let habla_de_la_efectiva = context.get("path").map(String::as_str)
        == Some(effective_path.display().to_string().as_str())
        && context
            .get("schema")
            .is_some_and(|nombre| nombre.starts_with("effective-config-"));
    if habla_de_la_efectiva {
        retag_format_schema(error, schema)
    } else {
        error
    }
}

fn validate_effective_config_v3_against_manifest_bytes(
    effective_path: &Path,
    effective_bytes: &[u8],
    manifest_path: &Path,
    manifest_bytes: &[u8],
) -> Result<(), Diagnostic> {
    let artifacts = parse_general_manifest_bytes(manifest_path, manifest_bytes)?;
    // Inalcanzables, las dos del manifiesto (JSON no legible y raíz que no es objeto): la primera línea de esta
    // función, `parse_general_manifest_bytes`, ya leyó los mismos bytes como JSON y exigió un objeto raíz,
    // de modo que este segundo parseo no puede fallar.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    let manifest: Value = serde_json::from_slice(manifest_bytes)
        .map_err(|error| manifest_error(manifest_path, format!("JSON no legible: {error}")))?;
    let manifest = manifest
        .as_object()
        .ok_or_else(|| manifest_error(manifest_path, "la raíz no es un objeto"))?;
    // Inalcanzable: `parse_general_manifest_bytes` (primera línea de esta función) rechaza antes cualquier
    // versión que `is_supported_general_manifest_version` no admite; es la misma función.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    if !is_supported_general_manifest_version(
        manifest.get("schema_version").and_then(Value::as_str),
    ) {
        return Err(effective_error(
            effective_path,
            "el manifiesto no usa la versión general vigente",
        ));
    }
    let catalog = artifacts
        .iter()
        .map(|record| (record.id.as_str(), record.kind.as_str()))
        .collect::<BTreeMap<_, _>>();
    let effective_id = optional_text(manifest, "effective_config_artifact_id", manifest_path)?
        .ok_or_else(|| {
            effective_error(
                effective_path,
                "el manifiesto no enlaza la configuración efectiva",
            )
        })?;
    require_artifact_kind(&catalog, effective_id, "effective_config", manifest_path)?;
    let manifest_references = validate_references(
        required_array(manifest, "references", manifest_path)?,
        &catalog,
        manifest_path,
    )?;

    // Inalcanzables, las dos de la efectiva (JSON no legible y raíz que no es objeto): esta función solo la
    // llama `validate_effective_config_against_manifest_bytes`, que antes lee la versión con
    // `effective_schema_version`, y esta ya parsea los mismos bytes y exige un objeto raíz.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    let document: Value = serde_json::from_slice(effective_bytes)
        .map_err(|error| effective_error(effective_path, format!("JSON no legible: {error}")))?;
    let object = document
        .as_object()
        .ok_or_else(|| effective_error(effective_path, "la raíz no es un objeto"))?;
    const LEGACY_FIELDS: [&str; 11] = [
        "effective_config_kind",
        "schema_version",
        "source_path",
        "ploidy",
        "normalization",
        "seed",
        "reference",
        "population_snvs",
        "authorizations",
        "reduced_references",
        "initial_populations",
    ];
    let mut fields = LEGACY_FIELDS.to_vec();
    for field in ["direct_events", "vcf_output", "technical_event"] {
        if object.contains_key(field) {
            fields.push(field);
        }
    }
    // La sección de repeticiones **pertenece a la versión 6 y solo a ella**: su
    // presencia en un documento v4 y su ausencia en uno v6 son errores de
    // forma, no campos opcionales. Por eso se añaden a la lista cerrada según
    // la versión declarada y no según si aparecen.
    let declared_version = object.get("schema_version").and_then(Value::as_str);
    if declared_version == Some(EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS) {
        fields.push("repeat_loci");
        fields.push("repeat_admission");
        fields.push("repeat_output_budget");
        // Opcional dentro de la versión 6: solo cuando un locus inserta su
        // tracto (DTC-098). Esta lista es exacta, así que entra solo si está.
        if object.contains_key("inserted_reference") {
            fields.push("inserted_reference");
        }
        // Opcional también: solo con la sección de microsatélites
        // (REQ-CONF-142).
        if object.contains_key("repeat_detection") {
            fields.push("repeat_detection");
        }
    }
    // El nombre del esquema que se denuncia es el de la versión que el documento
    // declara. Antes se denunciaba siempre el de la versión 4, de modo que una
    // configuración efectiva v6 defectuosa mandaba a mirar un esquema que no era
    // el suyo.
    validate_effective_closed_object(object, &fields, "effective-config.json", effective_path)
        .map_err(|error| retag_format_schema(error, effective_schema_file_for(declared_version)))?;
    // **Los dos documentos tienen que decir lo mismo sobre las repeticiones.**
    //
    // La condición no es «configuración efectiva v6 exige manifiesto v6»: un
    // documento general que **puede** declarar loci publica configuración
    // efectiva v6 aunque no declare ninguno, y ese escenario no estrena
    // sección en el manifiesto ni debe hacerlo. Lo que no puede existir es una
    // configuración efectiva **con loci** frente a un manifiesto que no los
    // registra, ni al revés, y eso es exactamente lo que se comprueba.
    //
    // **Con la sección de microsatélites, una efectiva sin loci puede ir con
    // un manifiesto que sí los registra** (entrega 4 bis): los detectados no
    // viajan en la efectiva, y el manifiesto lleva su sección mientras el
    // catálogo tenga algún locus. Que el manifiesto tenga la sección si y solo
    // si el catálogo no está vacío lo ata la comparación con lo que resuelve
    // el TOML (`validate_published_repeat_loci`).
    let effective_declares_loci = object
        .get("repeat_loci")
        .and_then(Value::as_array)
        .is_some_and(|loci| !loci.is_empty());
    let manifest_declares_loci = manifest.get("schema_version").and_then(Value::as_str)
        == Some(GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS);
    let may_detect = object.contains_key("repeat_detection");
    if effective_declares_loci != manifest_declares_loci && !(may_detect && manifest_declares_loci)
    {
        return Err(effective_error(
            effective_path,
            if effective_declares_loci {
                "la configuración efectiva declara loci de repetición y el manifiesto no los registra"
            } else {
                "el manifiesto registra loci de repetición que la configuración efectiva no declara"
            },
        ));
    }
    if object.get("effective_config_kind").and_then(Value::as_str) != Some("gps_effective_config")
        || !matches!(
            declared_version,
            Some(EFFECTIVE_CONFIG_SCHEMA_VERSION)
                | Some(EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS)
        )
    {
        return Err(effective_error(
            effective_path,
            "clase o versión incompatible",
        ));
    }
    let source_path = effective_non_empty_text(object, "source_path", effective_path)?;
    let effective_ploidy = effective_positive_u64(object, "ploidy", effective_path)?;
    if effective_ploidy > 10 {
        return Err(effective_error(effective_path, "ploidy fuera de rango"));
    }
    validate_effective_normalization(
        effective_object(object, "normalization", effective_path)?,
        effective_path,
    )?;
    let configuration_input = required_object(manifest, "configuration_input", manifest_path)?;
    if required_non_empty_text(configuration_input, "original_path", manifest_path)? != source_path
    {
        return Err(effective_error(
            effective_path,
            "source_path no coincide con la procedencia de la copia TOML",
        ));
    }
    let seed = effective_object(object, "seed", effective_path)?;
    validate_effective_seed(seed, effective_path)?;
    let effective_root_seed = effective_non_empty_text(seed, "root", effective_path)?;
    let effective_reference = effective_object(object, "reference", effective_path)?;
    let reference = validate_effective_reference(effective_reference, &catalog, effective_path)?;
    let eligible_bases =
        effective_positive_u64(effective_reference, "total_genome_size", effective_path)?;
    if manifest_references.get(&reference.0).map(String::as_str) != Some(reference.1.as_str()) {
        return Err(effective_error(
            effective_path,
            "la referencia efectiva no coincide con el enlace del manifiesto",
        ));
    }
    let mut effective_references = BTreeMap::from([(reference.0.clone(), reference.1.clone())]);
    let inserted = validate_effective_inserted_reference(
        object,
        manifest,
        effective_reference,
        &reference.1,
        effective_path,
    )?;
    if let Some((id, fasta)) = &inserted {
        effective_references.insert(id.clone(), fasta.clone());
    }
    // El VCF habla de la referencia sobre la que se simula: la final si hay
    // inserción.
    let simulation_reference = object
        .get("inserted_reference")
        .and_then(Value::as_object)
        .unwrap_or(effective_reference);
    validate_effective_population_snvs(object, manifest, &catalog, effective_path, manifest_path)?;
    validate_effective_authorizations(object, manifest, effective_path, manifest_path)?;
    let initial_individual_ids = validate_effective_initial_populations(object, effective_path)?;
    validate_effective_vcf_against_manifest(
        object,
        manifest,
        &catalog,
        simulation_reference,
        effective_path,
        manifest_path,
    )?;
    let direct_event_ids = if object.contains_key("direct_events") {
        validate_effective_direct_events(object, effective_path)?
    } else {
        BTreeSet::new()
    };
    if object.contains_key("technical_event") {
        validate_effective_technical_event(
            object,
            &initial_individual_ids,
            &direct_event_ids,
            object.get("schema_version").and_then(Value::as_str)
                == Some(EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS),
            effective_path,
        )?;
    }
    validate_effective_technical_event_link(object, manifest, effective_path, manifest_path)?;

    let manifest_reductions = required_array(manifest, "reference_reductions", manifest_path)?
        .iter()
        .map(|value| {
            // Inalcanzable: el lector del manifiesto (`validate_reference_reductions`, dentro de
            // `parse_general_manifest_bytes`) exige que cada reducción sea un objeto antes de llegar aquí.
            // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
            let reduction = value
                .as_object()
                .ok_or_else(|| manifest_error(manifest_path, "una reducción no es objeto"))?;
            let id = required_non_empty_text(reduction, "id", manifest_path)?;
            Ok((id.to_owned(), reduction))
        })
        .collect::<Result<BTreeMap<_, _>, Diagnostic>>()?;
    let effective_reductions = effective_array(object, "reduced_references", effective_path)?;
    if effective_reductions.len() != manifest_reductions.len() {
        return Err(effective_error(
            effective_path,
            "las reducciones efectivas no coinciden con el manifiesto",
        ));
    }
    let mut effective_reduction_ids = BTreeSet::new();
    for value in effective_reductions {
        let reduction = validate_effective_reduction(value, &catalog, effective_path)?;
        if !effective_reduction_ids.insert(reduction.id.clone()) {
            return Err(effective_error(
                effective_path,
                "ID de reducción efectiva repetido",
            ));
        }
        let manifest_reduction = manifest_reductions.get(&reduction.id).ok_or_else(|| {
            effective_error(
                effective_path,
                format!("la reducción {} no existe en el manifiesto", reduction.id),
            )
        })?;
        // Inalcanzable: `validate_effective_reduction`, que se acaba de llamar con este mismo valor, ya exige que
        // sea un objeto.
        // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
        let effective_reduction = value
            .as_object()
            .ok_or_else(|| effective_error(effective_path, "una reducción no es objeto"))?;
        if manifest_reduction.get("state").and_then(Value::as_str) != Some("complete")
            || manifest_reduction
                .get("eligible_bases")
                .and_then(Value::as_u64)
                != Some(eligible_bases)
            || manifest_reduction.get("root_seed").and_then(Value::as_str)
                != Some(effective_root_seed)
            || manifest_reduction
                .get("map_document_kind")
                .and_then(Value::as_str)
                != Some(REDUCTION_MAP_DOCUMENT_KIND)
            || manifest_reduction
                .get("map_schema_version")
                .and_then(Value::as_str)
                != Some(REDUCTION_MAP_SCHEMA_VERSION)
            || manifest_reduction
                .get("source_reference_id")
                .and_then(Value::as_str)
                != Some(reduction.source_reference_id.as_str())
            || manifest_reduction
                .get("fasta_artifact_id")
                .and_then(Value::as_str)
                != Some(reduction.fasta_artifact_id.as_str())
            || manifest_reduction
                .get("map_artifact_id")
                .and_then(Value::as_str)
                != Some(reduction.map_artifact_id.as_str())
            || manifest_reduction
                .get("source_fasta_artifact_id")
                .and_then(Value::as_str)
                != Some(reduction.source_fasta_artifact_id.as_str())
            || [
                "region_size_bases",
                "target",
                "selection_subseed",
                "selection_order",
            ]
            .iter()
            .any(|field| manifest_reduction.get(*field) != effective_reduction.get(*field))
        {
            return Err(effective_error(
                effective_path,
                format!(
                    "la reducción efectiva {} no coincide con el manifiesto",
                    reduction.id
                ),
            ));
        }
        if effective_references
            .insert(reduction.id.clone(), reduction.fasta_artifact_id.clone())
            .is_some()
        {
            return Err(effective_error(
                effective_path,
                "una reducción reutiliza un ID de referencia",
            ));
        }
    }
    if effective_references != manifest_references {
        return Err(effective_error(
            effective_path,
            "el conjunto de referencias del manifiesto no coincide exactamente con la configuración efectiva",
        ));
    }
    Ok(())
}

/// **La sección `inserted_reference` de la configuración efectiva** frente a
/// la `reference_insertion` del manifiesto (DTC-098).
///
/// Las dos secciones existen a la vez o no existe ninguna; dicen lo mismo de
/// la referencia final, de su origen, de sus artefactos y de los cambios; el
/// origen es la referencia declarada con su FASTA; y el catálogo final suma
/// exactamente las bases de la suministrada más las insertadas. Devuelve el
/// identificador de la final y su FASTA, que entran en el conjunto de
/// referencias que el manifiesto tiene que registrar.
fn validate_effective_inserted_reference(
    effective: &serde_json::Map<String, Value>,
    manifest: &serde_json::Map<String, Value>,
    reference: &serde_json::Map<String, Value>,
    reference_fasta: &str,
    effective_path: &Path,
) -> Result<Option<(String, String)>, Diagnostic> {
    const FIELDS: [&str; 7] = [
        "id",
        "source_reference_id",
        "sequences",
        "insertions",
        "fasta_artifact_id",
        "map_artifact_id",
        "source_fasta_artifact_id",
    ];
    let (value, section) = match (
        effective.get("inserted_reference"),
        manifest
            .get("reference_insertion")
            .and_then(Value::as_object),
    ) {
        (None, None) => return Ok(None),
        (Some(value), Some(section)) => (value, section),
        _ => {
            return Err(effective_error(
                effective_path,
                "la configuración efectiva y el manifiesto no coinciden en si hay referencia final por inserción",
            ));
        }
    };
    let inserted = value
        .as_object()
        .ok_or_else(|| effective_error(effective_path, "inserted_reference no es objeto"))?;
    validate_effective_closed_object(inserted, &FIELDS, "inserted_reference", effective_path)?;
    let id = effective_non_empty_text(inserted, "id", effective_path)?;
    let fasta = effective_non_empty_text(inserted, "fasta_artifact_id", effective_path)?;
    if inserted.get("source_reference_id") != reference.get("id")
        || inserted
            .get("source_fasta_artifact_id")
            .and_then(Value::as_str)
            != Some(reference_fasta)
        || [
            ("id", "id"),
            ("source_reference_id", "source_reference_id"),
            ("fasta_artifact_id", "fasta_artifact_id"),
            ("map_artifact_id", "map_artifact_id"),
            ("source_fasta_artifact_id", "source_fasta_artifact_id"),
            ("insertions", "insertions"),
        ]
        .iter()
        .any(|(mine, theirs)| inserted.get(*mine) != section.get(*theirs))
    {
        return Err(effective_error(
            effective_path,
            "inserted_reference no coincide con la referencia declarada o con reference_insertion del manifiesto",
        ));
    }
    let inserted_bases = section
        .get("insertions")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|change| change.get("inserted_bases").and_then(Value::as_u64))
        .try_fold(0_u64, u64::checked_add);
    let expected_total = inserted_bases
        .zip(reference.get("total_genome_size").and_then(Value::as_u64))
        .and_then(|(added, total)| total.checked_add(added))
        // Un tamaño que no se puede calcular no lo alcanza ningún catálogo, y
        // lo rechaza la comprobación del catálogo de abajo.
        .unwrap_or(u64::MAX);
    validate_effective_derived_sequences(inserted, expected_total, effective_path)?;
    Ok(Some((id.to_owned(), fasta.to_owned())))
}

fn validate_effective_technical_event_link(
    effective: &serde_json::Map<String, Value>,
    manifest: &serde_json::Map<String, Value>,
    effective_path: &Path,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    if !effective.contains_key("technical_event") {
        return match manifest.get("events") {
            None => Ok(()),
            Some(Value::Array(events)) if events.is_empty() => Ok(()),
            _ => Err(effective_error(
                effective_path,
                "un manifiesto con eventos exige technical_event en la configuración efectiva",
            )),
        };
    }
    let event = effective_object(effective, "technical_event", effective_path)?;
    let event_id = effective_non_empty_text(event, "event_id", effective_path)?;
    let events = manifest
        .get("events")
        .and_then(Value::as_array)
        .ok_or_else(|| {
            effective_error(
                effective_path,
                "technical_event no tiene enlace en el manifiesto general",
            )
        })?;
    if events.len() != 1 {
        return Err(effective_error(
            effective_path,
            "F3 exige exactamente un enlace de evento técnico",
        ));
    }
    // Inalcanzables, esta y las dos siguientes (enlace sin `manifest_artifact_id` y manifiesto de evento no
    // catalogado): el lector del manifiesto (`validate_manifest_events`, dentro de
    // `parse_general_manifest_bytes`) exige que cada enlace sea un objeto cerrado, que su
    // `manifest_artifact_id` sea texto y que ese artefacto exista con la clase `event_manifest`.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    let link = events[0]
        .as_object()
        .ok_or_else(|| effective_error(effective_path, "enlace de evento inválido"))?;
    if link.get("event_id").and_then(Value::as_str) != Some(event_id)
        || link.get("state").and_then(Value::as_str) != Some("complete")
    {
        return Err(effective_error(
            effective_path,
            "el enlace del evento no coincide con technical_event efectivo",
        ));
    }
    let manifest_id = link
        .get("manifest_artifact_id")
        .and_then(Value::as_str)
        .ok_or_else(|| effective_error(effective_path, "enlace de evento sin manifiesto"))?;
    let artifacts = required_array(manifest, "artifacts", manifest_path)?;
    if !artifacts.iter().any(|artifact| {
        artifact.get("id").and_then(Value::as_str) == Some(manifest_id)
            && artifact.get("kind").and_then(Value::as_str) == Some("event_manifest")
    }) {
        return Err(effective_error(
            effective_path,
            "el manifiesto de evento enlazado no está catalogado",
        ));
    }
    Ok(())
}

/// Relee los artefactos físicos enlazados y reconstruye sus relaciones sin
/// aceptar effective/manifest como prueba de sus propias declaraciones.
///
/// `reused_snv_metadata` es la ubicación de la matriz de SNV reutilizada: la
/// ruta de su `population_snvs.metadata.json`, con el TSV al lado. **Es
/// obligatorio si y solo si el paquete es de `mode = "reuse"`**, porque la
/// matriz reutilizada no viaja en el paquete y su ruta, escrita en el TOML
/// copiado, es relativa al directorio de trabajo de la ejecución original; el
/// resultado del juez no puede depender de dónde se lance. Sin reutilización el
/// parámetro se ignora. El juez acepta la matriz indicada solo si coinciden
/// las huellas: `metadata_sha256` del manifiesto y `matrix.sha256` de los
/// metadatos. **Conviene una ruta absoluta**: una relativa se resuelve contra
/// el directorio de trabajo del proceso que llama.
pub fn validate_published_resources(
    root: &Path,
    effective_path: &Path,
    effective_bytes: &[u8],
    manifest_path: &Path,
    manifest_bytes: &[u8],
    reused_snv_metadata: Option<&Path>,
) -> Result<(), Diagnostic> {
    match effective_schema_version(effective_path, effective_bytes)? {
        EFFECTIVE_CONFIG_SCHEMA_VERSION | EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS => {
            validate_published_resources_v3(
                root,
                effective_path,
                effective_bytes,
                manifest_path,
                manifest_bytes,
                reused_snv_metadata,
            )
        }
        _ => unreachable!("effective_schema_version only returns supported versions"),
    }
}

fn validate_published_resources_v3(
    root: &Path,
    effective_path: &Path,
    effective_bytes: &[u8],
    manifest_path: &Path,
    manifest_bytes: &[u8],
    reused_snv_metadata: Option<&Path>,
) -> Result<(), Diagnostic> {
    validate_published_event_manifests(root, manifest_path, manifest_bytes)?;
    validate_effective_config_against_manifest_bytes(
        effective_path,
        effective_bytes,
        manifest_path,
        manifest_bytes,
    )?;
    let artifacts = parse_general_manifest_bytes(manifest_path, manifest_bytes)?;
    let artifact_paths = artifacts
        .iter()
        .map(|artifact| (artifact.id.as_str(), artifact.path.as_str()))
        .collect::<BTreeMap<_, _>>();
    // Inalcanzables, esta lectura y la comprobación de la raíz: `effective_schema_version` (en
    // `validate_published_resources`) y `validate_effective_config_against_manifest_bytes` ya leyeron estos bytes
    // y exigieron un objeto. Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let effective: Value = serde_json::from_slice(effective_bytes)
        .map_err(|error| effective_error(effective_path, format!("JSON no legible: {error}")))?;
    let effective = effective
        .as_object()
        .ok_or_else(|| effective_error(effective_path, "la raíz no es objeto"))?;
    let physical_config = validate_effective_targets_against_configuration(
        root,
        effective,
        &artifact_paths,
        manifest_path,
        manifest_bytes,
        effective_path,
    )?;
    // Inalcanzables, el texto de la semilla y su análisis: `validate_effective_seed` ya exigió 64 hexadecimales
    // en minúscula, que es lo que `RootSeed::parse` admite. Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let root_seed = RootSeed::parse(
        "effective-config.seed.root",
        effective["seed"]["root"]
            .as_str()
            .ok_or_else(|| effective_error(effective_path, "seed.root inválida"))?,
    )
    .map_err(|error| physical_error(effective_path, "root_seed", &error))?;
    let reference_value = effective_object(effective, "reference", effective_path)?;
    let declared_reference = read_physical_reference(
        root,
        reference_value,
        &artifact_paths,
        effective_path,
        // La sección de microsatélites del TOML copiado también pide las
        // bases, aunque la efectiva no la publique: la reconstrucción detecta
        // según el TOML, y sin bases se rompería con un defecto interno en vez
        // de rechazar la efectiva por su sección.
        if effective_needs_reference_bases(effective)
            || physical_config.repeat_detection().is_some()
            || effective.contains_key("inserted_reference")
        {
            CatalogBases::Materialized
        } else {
            CatalogBases::SummaryOnly
        },
    )?;
    // **Con inserción, todo lo demás se juzga contra la referencia final**, y
    // solo después de haberla rehecho por cuenta propia (DTC-098).
    let inserted_reference = judge_inserted_reference(
        root,
        effective,
        manifest_bytes,
        &declared_reference,
        &artifact_paths,
        effective_path,
    )?;
    let source_reference = inserted_reference.as_ref().unwrap_or(&declared_reference);
    validate_published_reference_names(
        root,
        effective,
        manifest_bytes,
        &artifacts,
        source_reference,
        effective_path,
    )?;
    // **El generador de alelos por deslizamiento corre también aquí.** Este
    // juez reconstruye la configuración desde el TOML copiado, donde un locus
    // generado **no trae alelos**: son el resultado de aplicar el modelo a las
    // bases de la referencia. Sin regenerarlos, el juez compararía las
    // estadísticas publicadas contra una configuración sin un solo alelo y no
    // contrastaría nada.
    //
    // Y es la comparación correcta por sí misma: el abanico se rehace desde la
    // **referencia publicada** y la semilla publicada, de modo que un productor
    // que hubiera escrito otros alelos **con los mismos parámetros** muere aquí.
    // Si cambian también los parámetros, el abanico rehecho cuadra con ellos:
    // lo que ata los parámetros publicados al TOML es
    // `validate_published_repeat_loci`, más abajo (DT-051).
    // **Primero el juez, y después la reconstrucción.** El orden importa: la
    // reconstrucción llama al productor, de modo que si fuera lo único que hay
    // el abanico se estaría comparando consigo mismo. El juez de abajo rehace
    // el abanico **por su cuenta**, desde los bytes publicados, y contrasta lo
    // escrito con lo rehecho.
    validate_published_slippage_fans(effective, source_reference, root_seed, effective_path)?;
    // Y el de cada **detectado**, desde su fila del catálogo y la tabla de
    // alelos publicados (REQ-VAL-60, entrega 4 bis), también antes de atar
    // nada al TOML: así los parámetros del deslizamiento común los juzga
    // primero el juez que rehace el abanico, como en los declarados.
    validate_published_detected_fans(root, effective, source_reference, root_seed)?;
    // **La reconstrucción sigue las tres etapas del productor** (REQ-REF-38):
    // detectar sobre la referencia publicada, leer la matriz publicada,
    // retirar los detectados que una variante invade y generar los abanicos.
    // Llama al productor, como siempre ha hecho para el abanico: lo que ata
    // el catálogo a la referencia **sin** el detector es el juez de la
    // entrega 4 (REQ-VAL-64).
    let physical_config = physical_config
        .with_detected_repeat_loci(source_reference)?
        .unwrap_or(physical_config);
    // Inalcanzable: `validate_effective_authorizations` ya exigió dos booleanos en la efectiva. Intento ejecutado:
    // `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let allow_empty_snv_matrix = effective
        .get("authorizations")
        .and_then(|value| value.get("allow_empty_snv_matrix"))
        .and_then(Value::as_bool)
        .ok_or_else(|| effective_error(effective_path, "authorizations inválido"))?;
    let matrix = validate_physical_population_snvs(
        root,
        effective,
        &physical_config,
        &artifacts,
        source_reference,
        effective_path,
        allow_empty_snv_matrix,
        reused_snv_metadata,
    )?;
    let physical_config = physical_config
        .with_retired_repeat_loci(matrix.as_ref())?
        .unwrap_or(physical_config);
    let absorbed = physical_config.absorbed_variant_ids();
    let matrix = matrix.map(|matrix| matrix.with_absorbed(&absorbed));
    let physical_config = physical_config
        .with_generated_repeat_alleles(source_reference)?
        .unwrap_or(physical_config);
    let physical_config = physical_config
        .with_absorbed_repeat_alleles(source_reference)?
        .unwrap_or(physical_config);
    let physical_config = physical_config
        .with_direct_event_repeat_alleles(source_reference)?
        .unwrap_or(physical_config);
    // Y el último paso del productor sobre el catálogo final: la PCR y el
    // tartamudeo clonal, que se desconecta si no queda ningún locus.
    let physical_config = physical_config
        .with_final_repeat_catalog()?
        .unwrap_or(physical_config);
    validate_published_technical_event_block(effective, &physical_config, effective_path)?;
    validate_physical_technical_event(
        root,
        effective,
        manifest_path,
        manifest_bytes,
        &artifacts,
        &root_seed,
        source_reference,
        effective_path,
    )?;
    validate_physical_vcf_output(
        root,
        &physical_config,
        manifest_bytes,
        &artifacts,
        source_reference,
        effective_path,
        manifest_path,
    )?;
    validate_physical_initial_population_statistics(
        effective,
        &physical_config,
        source_reference,
        matrix.as_ref(),
        effective_path,
    )?;
    let (truth_tally, truth_execution_id) = validate_physical_truth(
        root,
        &artifacts,
        &physical_config,
        source_reference,
        matrix.as_ref(),
        effective_path,
    )?;
    if reference_value.get("source").and_then(Value::as_str) == Some("simulated") {
        validate_generated_reference(
            reference_value,
            root_seed,
            source_reference,
            effective_path,
            effective.get("repeat_loci"),
        )
        // DT-017: el rechazo cita el esquema de la versión que el documento
        // declara, no el v4 que la constructora escribe fijo.
        .map_err(|error| {
            retag_format_schema(
                error,
                effective_schema_file_for(effective.get("schema_version").and_then(Value::as_str)),
            )
        })?;
    }
    // **Los loci publicados son los del TOML** (DT-051). Va después de todo lo
    // que lee los loci publicados —el juez del abanico, el de la referencia
    // final y el de la referencia simulada— para que cada uno conserve su
    // motivo y su independencia: el abanico se rehace desde lo publicado, y
    // solo después se ata lo publicado al TOML.
    validate_published_repeat_loci(
        effective,
        manifest_bytes,
        &physical_config,
        source_reference,
        &truth_tally,
        effective_path,
        manifest_path,
    )?;
    // **El catálogo de microsatélites, primero contra el FASTA final y sin el
    // productor** (REQ-VAL-64), y solo después contra la reconstrucción, que
    // sí llama al productor y ata lo que el juez independiente no puede ver:
    // los descartes por etapa y la exhaustividad. Va detrás de atar los loci
    // de la efectiva al TOML para que cada comparación conserve su motivo: el
    // juez del catálogo compara la tabla con esos loci ya atados.
    {
        let published_artifacts = artifacts
            .iter()
            .map(
                |artifact| crate::repeat_catalog_validation::PublishedArtifact {
                    id: &artifact.id,
                    kind: &artifact.kind,
                    path: &artifact.path,
                    size_bytes: artifact.size_bytes,
                    digest: &artifact.digest,
                },
            )
            .collect::<Vec<_>>();
        let sequences = source_reference
            .sequences()
            .iter()
            .filter_map(|sequence| {
                Some(crate::repeat_catalog_validation::PublishedSequence {
                    id: sequence.id().as_str(),
                    bases: sequence.sequence().as_bytes().ok()?,
                })
            })
            .collect::<Vec<_>>();
        let matrix_variants: Vec<crate::repeat_catalog_validation::PublishedMatrixVariant<'_>> =
            matrix
                .as_ref()
                .map(|matrix| {
                    matrix
                        .rows()
                        .iter()
                        .map(
                            |row| crate::repeat_catalog_validation::PublishedMatrixVariant {
                                sequence_id: row.contig().as_str(),
                                position_1based: row.position_1based(),
                                variant_id: row.variant_id().as_str(),
                                reference: row.reference(),
                                alternate: row.alternate(),
                                population_id: row.population_id().as_str(),
                                alt_af: row.alt_af(),
                            },
                        )
                        .collect()
                })
                .unwrap_or_default();
        crate::repeat_catalog_validation::validate_published_repeat_catalog(
            &crate::repeat_catalog_validation::PublishedCatalogInputs {
                root,
                effective,
                artifacts: &published_artifacts,
                reference_id: source_reference.id().as_str(),
                sequences: &sequences,
                matrix_variants: &matrix_variants,
            },
        )?;
    }
    validate_reconstructed_repeat_catalog(root, &physical_config, effective_path)?;
    // **La contabilidad de bases de tracto** (DT-052). Primero el juez que la
    // recuenta releyendo la verdad y el VCF publicados, que ata los dos
    // documentos entre sí y con lo recontado; después, con lo recontado, la
    // comparación con lo que resuelve el TOML copiado, que es lo único que ata
    // la cota declarada. Releer la verdad y el VCF aquí es deliberado: el
    // recuento va sobre los bytes, por un camino que no comparte nada con el
    // lector tipado de la verdad que acaba de juzgarla.
    let measured_tract_output = match artifacts
        .iter()
        .find(|artifact| artifact.id == "truth-jsonl")
    {
        // Sin verdad no hay nada publicado que recontar: las cifras medidas
        // tienen que ser cero, y la comparación de abajo lo exige.
        None => RealizedTractOutput::default(),
        Some(truth) => judge_tract_output_accounting(
            root,
            effective_path,
            effective_bytes,
            manifest_path,
            manifest_bytes,
            &root.join(&truth.path),
            artifacts
                .iter()
                .find(|artifact| artifact.id == crate::vcf_publication::VCF_ARTIFACT_ID)
                .map(|vcf| root.join(&vcf.path))
                .as_deref(),
        )?,
    };
    validate_published_tract_bounds(
        effective,
        manifest_bytes,
        &physical_config,
        &measured_tract_output,
        effective_path,
        manifest_path,
    )?;
    // **La tabla de alelos es la que el TOML produce**, con lo medido
    // (REQ-VAL-62): va detrás de rehacer el abanico desde lo publicado y de
    // recontar la verdad y el VCF.
    validate_published_repeat_alleles(
        root,
        &physical_config,
        source_reference,
        &truth_tally,
        &measured_tract_output,
    )?;
    validate_direct_event_provenance(root, effective, effective_path)?;
    validate_published_execution_ids(
        root,
        &artifacts,
        manifest_bytes,
        truth_execution_id.as_deref(),
        manifest_path,
    )?;
    drop(inserted_reference);
    let mut references = BTreeMap::from([(
        declared_reference.id().as_str().to_owned(),
        declared_reference,
    )]);

    // **Las guardas de este bucle que no tienen caso son inalcanzables**, cada una por su motivo (junto a ella);
    // lo que sí alcanza un paquete publicado y alterado son el orden de selección, el mapa que no es JSON y el
    // catálogo derivado con otras secuencias que las del plan. Intento ejecutado de las demás:
    // `unreachable_physical_guards_are_shadowed_by_other_checks`.
    for reduction_value in effective_array(effective, "reduced_references", effective_path)? {
        // Inalcanzable: `validate_effective_reduction` ya exigió que cada reducción sea un objeto.
        let reduction = reduction_value
            .as_object()
            .ok_or_else(|| effective_error(effective_path, "una reducción no es objeto"))?;
        let id = effective_non_empty_text(reduction, "id", effective_path)?;
        let source_id = effective_non_empty_text(reduction, "source_reference_id", effective_path)?;
        // Inalcanzable: F1 solo permite reducir la referencia inicial declarada (la admisión del TOML rechaza una
        // reducción de otra reducción) y `validate_effective_targets_against_configuration` ya ató
        // `source_reference_id` al TOML copiado, así que la fuente siempre es la referencia declarada, que está
        // en `references`.
        let source = references.get(source_id).ok_or_else(|| {
            effective_error(
                effective_path,
                format!("la referencia fuente física {source_id} no existe"),
            )
        })?;
        // Inalcanzable: `derive_subseed` no puede fallar con identificadores ya válidos (solo lo haría un
        // componente de más de 4 GiB, como en `derive_execution_id`).
        let derived_subseed = derive_subseed(
            root_seed,
            RuntimeSubseedScope::ReferenceReduction {
                source_reference_id: source_id,
                derived_reference_id: id,
            },
        )
        .map_err(|error| physical_error(effective_path, "derive_reduction_subseed", &error))?;
        // Inalcanzable: la efectiva ya está atada al TOML copiado, que resuelve esta misma subsemilla con esta
        // misma derivación (`selection_subseed` es una de las claves que compara
        // `validate_effective_targets_against_configuration`).
        if effective_non_empty_text(reduction, "selection_subseed", effective_path)?
            != derived_subseed.to_hex()
        {
            return Err(effective_error(
                effective_path,
                format!("selection_subseed de {id} no reproduce el ámbito canónico"),
            ));
        }
        // Inalcanzable: `EligibleSequence::new` solo rechaza una longitud nula, y la referencia declarada ya pasó
        // el juez de su FASTA con longitudes positivas.
        let eligible = source
            .sequences()
            .iter()
            .map(|sequence| {
                EligibleSequence::new(sequence.id().clone(), sequence.class(), sequence.length())
            })
            .collect::<Result<Vec<_>, _>>()
            .map_err(|error| {
                effective_error(
                    effective_path,
                    format!("catálogo elegible inválido: {error:?}"),
                )
            })?;
        let target_bases = effective_positive_u64(
            effective_object(reduction, "target", effective_path)?,
            "bases",
            effective_path,
        )?;
        let region_size_bases =
            effective_positive_u64(reduction, "region_size_bases", effective_path)?;
        // Inalcanzables, esta selección, el identificador derivado y el plan: la admisión del TOML y la efectiva
        // (suma del catálogo derivado igual a `target.bases`) rechazan antes todo lo que haría fallar la
        // selección o el plan.
        let mut rng = derived_subseed.local_rng();
        let selection = select_reduced_reference(
            source.id(),
            &eligible,
            target_bases,
            region_size_bases,
            &mut rng,
        )
        .map_err(|error| {
            effective_error(
                effective_path,
                format!("selección física no reproducible: {error:?}"),
            )
        })?;
        let derived_id = ReferenceId::parse(id, "published-resource-validation")
            .map_err(|error| physical_error(effective_path, "derived_reference_id", &error))?;
        let plan = materialize_selection(&selection, &derived_id, &eligible).map_err(|error| {
            effective_error(
                effective_path,
                format!("plan físico no materializable: {error:?}"),
            )
        })?;
        let declared_order = effective_array(reduction, "selection_order", effective_path)?
            .iter()
            .map(Value::as_u64)
            .collect::<Option<Vec<_>>>()
            // Inalcanzable: `validate_effective_reduction` exige enteros positivos en `selection_order`.
            .ok_or_else(|| effective_error(effective_path, "selection_order inválido"))?;
        let expected_order = plan
            .segments()
            .iter()
            .map(|segment| segment.selection_order())
            .collect::<Vec<_>>();
        if declared_order != expected_order {
            return Err(effective_error(
                effective_path,
                format!("selection_order de {id} no coincide con la subsemilla"),
            ));
        }
        // Inalcanzables, esta fuente, la construcción y la fuente del mapa de más abajo: la referencia declarada se
        // leyó con sus bases (`CatalogBases::Materialized`, porque la efectiva tiene reducciones y se compara base
        // a base) y el plan sale de esa misma referencia.
        let expected_derived = build_reduced_reference(
            source_for(source, None)
                .map_err(|error| physical_error(effective_path, "reduction_source", &error))?
                .as_ref(),
            &plan,
        )
        .map_err(|error| physical_error(effective_path, "build_reduced_reference", &error))?;
        let fasta_id = effective_non_empty_text(reduction, "fasta_artifact_id", effective_path)?;
        let derived = read_reference_with_expected(
            root,
            id,
            fasta_id,
            effective_array(reduction, "sequences", effective_path)?,
            expected_derived.sequences(),
            &artifact_paths,
            effective_path,
        )?;
        compare_reference_bases(&expected_derived, &derived, effective_path, id)?;
        let map_id = effective_non_empty_text(reduction, "map_artifact_id", effective_path)?;
        // Inalcanzable: `validate_effective_reduction` ya exigió que el mapa esté en el catálogo del manifiesto.
        let map_relative = artifact_paths.get(map_id).ok_or_else(|| {
            effective_error(effective_path, format!("mapa físico ausente: {map_id}"))
        })?;
        let map_path = root.join(map_relative);
        let map_bytes = std::fs::read(&map_path)
            .map_err(|error| io_error(&map_path, "read_reduction_map", error))?;
        let map: Value = serde_json::from_slice(&map_bytes).map_err(|error| {
            effective_error(
                effective_path,
                format!("mapa {map_id} no es JSON legible: {error}"),
            )
        })?;
        if map != reduction_map_document(&plan) {
            return Err(effective_error(
                effective_path,
                format!("mapa físico {map_id} no coincide con subsemilla y selección"),
            ));
        }
        // Inalcanzable: el mapa acaba de compararse con `reduction_map_document(&plan)`, que es el que este mismo
        // plan produce, y la derivada se comparó base a base con la que el plan construye; un mapa igual al que
        // el plan describe cumple su contrato.
        validate_reduction_map_document(
            source_for(source, None)
                .map_err(|error| physical_error(effective_path, "reduction_source", &error))?
                .as_ref(),
            &derived,
            &map,
            ReductionMapParameters {
                region_size_bases,
                target_bases,
            },
        )
        .map_err(|error| physical_error(effective_path, "validate_reduction_map", &error))?;
        references.insert(id.to_owned(), derived);
    }
    Ok(())
}

/// **Todo lo publicado nombra la referencia de la simulación** (DTC-098): la
/// final si hay inserción y la suministrada si no.
///
/// Es una comprobación barata, de nombres y longitudes, no una relectura de
/// la verdad ni del VCF: la cabecera de la verdad —identificador, huella del
/// contenido y huella del FASTA—, el identificador y la longitud de cada
/// fragmento de la verdad que los lleva, las líneas `##reference` y
/// `##contig` del VCF, y el identificador de la sección de loci del
/// manifiesto. Con dos referencias en la misma ejecución, que una salida
/// nombre la otra es justo el error que nadie más vería.
///
/// La huella del contenido solo se compara si la referencia se leyó con sus
/// bases; sin ellas no puede calcularse, y entonces la ejecución no publica
/// nada que dependa de las bases.
fn validate_published_reference_names(
    root: &Path,
    effective: &serde_json::Map<String, Value>,
    manifest_bytes: &[u8],
    artifacts: &[ArtifactRecord],
    reference: &Reference,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    let id = reference.id().as_str();
    let lengths = reference
        .sequences()
        .iter()
        .map(|sequence| (sequence.id().as_str(), sequence.length()))
        .collect::<Vec<_>>();
    let fasta_digest = simulation_reference_object(effective, effective_path)?
        .get("fasta_artifact_id")
        .and_then(Value::as_str)
        .and_then(|fasta| artifacts.iter().find(|artifact| artifact.id == fasta))
        .map(|artifact| artifact.digest.as_str());
    let read = |artifact_id: &str| {
        artifacts
            .iter()
            .find(|artifact| artifact.id == artifact_id)
            .and_then(|artifact| std::fs::read(root.join(&artifact.path)).ok())
    };
    if let Some(truth) = read("truth-jsonl") {
        let text = String::from_utf8_lossy(&truth);
        let mut lines = text.lines();
        let header: Value = lines
            .next()
            .and_then(|line| serde_json::from_str(line).ok())
            .unwrap_or(Value::Null);
        if header.get("reference_id").and_then(Value::as_str) != Some(id) {
            return Err(effective_error(
                effective_path,
                format!("la cabecera de la verdad no nombra la referencia de la simulación, {id}"),
            ));
        }
        // La huella viaja con la referencia cuando esta se leyó sin bases (se
        // calculó recorriendo el FASTA publicado, en la misma pasada que lo
        // valida); con bases, se calcula. Si no hay ninguna de las dos, o la
        // cabecera no la trae igual, se rechaza: un digest discordante falla
        // (DTC-061).
        let content = reference
            .content_sha256()
            .map(str::to_owned)
            .or_else(|| crate::truth_validation::reference_content_sha256(reference).ok());
        if header
            .get("reference_content_sha256")
            .and_then(Value::as_str)
            != content.as_deref()
        {
            return Err(effective_error(
                effective_path,
                format!("la huella del contenido en la cabecera de la verdad no es la de {id}"),
            ));
        }
        let digests = header
            .get("source_digests")
            .and_then(Value::as_array)
            .map_or(&[][..], Vec::as_slice)
            .iter()
            .filter(|digest| digest["source"]["kind"] == "reference")
            .collect::<Vec<_>>();
        if digests.len() != 1
            || digests[0]["source"]["source_id"].as_str() != Some(id)
            || digests[0]["sha256"].as_str() != fasta_digest
        {
            return Err(effective_error(
                effective_path,
                format!("la huella de referencia de la verdad no es la del FASTA de {id}"),
            ));
        }
        fn foreign_fragment(value: &Value, id: &str, lengths: &[(&str, u64)]) -> bool {
            match value {
                Value::Object(object) => {
                    (object.contains_key("sequence_length")
                        && (object.get("reference_id").and_then(Value::as_str) != Some(id)
                            || object
                                .get("sequence_id")
                                .and_then(Value::as_str)
                                .and_then(|sequence| {
                                    lengths.iter().find(|(known, _)| *known == sequence)
                                })
                                .map(|(_, length)| *length)
                                != object.get("sequence_length").and_then(Value::as_u64)))
                        || object
                            .values()
                            .any(|child| foreign_fragment(child, id, lengths))
                }
                Value::Array(items) => items.iter().any(|item| foreign_fragment(item, id, lengths)),
                _ => false,
            }
        }
        if lines.any(|line| {
            serde_json::from_str::<Value>(line)
                .map_or(true, |record| foreign_fragment(&record, id, &lengths))
        }) {
            return Err(effective_error(
                effective_path,
                format!(
                    "un fragmento de la verdad no está en {id} o no tiene la longitud de su secuencia"
                ),
            ));
        }
    }
    let vcf = match read(VCF_ARTIFACT_ID) {
        None => None,
        Some(bytes) if bytes.starts_with(&[0x1f, 0x8b]) => {
            // Un bloque que declara más de 64 KiB haría entrar en pánico al
            // lector (DT-030): se rechaza antes de dárselo.
            let mut cursor = std::io::Cursor::new(bytes);
            crate::bgzf_blocks::reject_oversized_bgzf_blocks(&mut cursor).map_err(|fault| {
                effective_error(effective_path, format!("VCF BGZF no legible: {fault}"))
            })?;
            let mut text = String::new();
            let _ = std::io::Read::read_to_string(
                &mut noodles_bgzf::io::Reader::new(cursor),
                &mut text,
            );
            Some(text)
        }
        Some(bytes) => Some(String::from_utf8_lossy(&bytes).into_owned()),
    };
    if let Some(vcf) = vcf {
        let header = vcf
            .lines()
            .take_while(|line| line.starts_with("##"))
            .collect::<Vec<_>>();
        if !header.contains(&format!("##reference={id}").as_str()) {
            return Err(effective_error(
                effective_path,
                format!("la cabecera del VCF no declara ##reference={id}"),
            ));
        }
        let contigs = header
            .iter()
            .filter(|line| line.starts_with("##contig="))
            .map(|line| (*line).to_owned())
            .collect::<Vec<_>>();
        let expected = lengths
            .iter()
            .map(|(sequence, length)| format!("##contig=<ID={sequence},length={length}>"))
            .collect::<Vec<_>>();
        if contigs != expected {
            return Err(effective_error(
                effective_path,
                format!("los ##contig del VCF no son el catálogo de {id}"),
            ));
        }
    }
    let manifest: Value = serde_json::from_slice(manifest_bytes).unwrap_or(Value::Null);
    if let Some(section) = manifest.get("repeat_loci")
        && section.get("reference_id").and_then(Value::as_str) != Some(id)
    {
        return Err(effective_error(
            effective_path,
            format!(
                "la sección de loci del manifiesto no nombra la referencia de la simulación, {id}"
            ),
        ));
    }
    Ok(())
}

/// **Juez independiente de la referencia final por inserción** (DTC-098).
///
/// No llama a `insert_tracts` ni a `coordinate_map_document`: todo lo que
/// compara lo rehace aquí, desde la copia suministrada publicada y lo que la
/// configuración efectiva declara de cada locus.
///
/// 1. Los cambios publicados en `inserted_reference` son los que salen de los
///    loci con `declared.insert_after`, con el tracto de cada uno construido
///    desde sus motivos y sus `reference_units`.
/// 2. El FASTA final es la suministrada con esos tractos empalmados, base a
///    base.
/// 3. El mapa es exactamente el que describe ese empalme: segmentos
///    contiguos, conservados con su intervalo de origen e insertados en su
///    punto. El esquema del mapa admite huecos, intervalos invertidos e
///    identificadores iguales, así que no basta con él.
/// 4. El intervalo publicado de cada locus, en la configuración efectiva y en
///    el manifiesto, es la traducción de lo declarado.
///
/// Devuelve la referencia final leída del FASTA publicado, que es contra la
/// que se juzga todo lo demás, o `None` si la ejecución no inserta nada.
fn judge_inserted_reference(
    root: &Path,
    effective: &serde_json::Map<String, Value>,
    manifest_bytes: &[u8],
    supplied: &Reference,
    artifact_paths: &BTreeMap<&str, &str>,
    effective_path: &Path,
) -> Result<Option<Reference>, Diagnostic> {
    // Que la sección sea un objeto cerrado y concuerde con el manifiesto ya lo
    // exigió `validate_effective_inserted_reference`, antes que este juez.
    let Some(inserted) = effective
        .get("inserted_reference")
        .and_then(Value::as_object)
    else {
        return Ok(None);
    };
    let derived_id = effective_non_empty_text(inserted, "id", effective_path)?;
    let loci = effective
        .get("repeat_loci")
        .and_then(Value::as_array)
        .map_or(&[][..], Vec::as_slice);
    // (1) Los tractos, desde los motivos y las unidades declarados.
    let catalog_index = |sequence: &str| {
        supplied
            .sequences()
            .iter()
            .position(|candidate| candidate.id().as_str() == sequence)
    };
    let mut points: Vec<(usize, u64, String, String, Vec<u8>)> = Vec::new();
    // **Cota física de lo que el juez reserva** (DT-025): los tractos insertados
    // caben en el FASTA final publicado, que los contiene. El tope `max_units`
    // se lee del mismo documento que las unidades y no acota nada por sí solo.
    // Sin el fichero, la cota es cero y el locus se rechaza.
    let fasta_size = effective_non_empty_text(inserted, "fasta_artifact_id", effective_path)
        .ok()
        .and_then(|artifact| artifact_paths.get(artifact))
        .and_then(|relative| std::fs::metadata(root.join(relative)).ok())
        .map_or(0, |metadata| metadata.len());
    let mut reserved_bases = 0_u64;
    for locus in loci {
        let Some(insert_after) = locus
            .get("declared")
            .and_then(|declared| declared.get("insert_after"))
            .and_then(Value::as_u64)
        else {
            continue;
        };
        let id = locus.get("id").and_then(Value::as_str).unwrap_or_default();
        let sequence = locus
            .get("sequence_id")
            .and_then(Value::as_str)
            .unwrap_or_default();
        let motifs = locus
            .get("motifs")
            .and_then(Value::as_array)
            .map_or(&[][..], Vec::as_slice);
        let units = locus
            .get("reference_units")
            .and_then(Value::as_array)
            .map_or(&[][..], Vec::as_slice);
        let index = catalog_index(sequence);
        // El punto tiene que dejar una base a cada lado (REQ-IND-40): si no,
        // el empalme de abajo no tendría dónde cortar.
        let anchored = index
            .and_then(|index| supplied.sequences().get(index))
            .is_some_and(|host| insert_after >= 1 && insert_after < host.length());
        // Las unidades no pueden pasar del tope publicado del locus: un
        // documento corrupto con una cifra enorme no puede hacer reservar al
        // juez gigabytes antes de rechazarlo.
        let total_units = units
            .iter()
            .try_fold(0_u64, |total, count| total.checked_add(count.as_u64()?));
        let within_cap = total_units
            .zip(locus.get("max_units").and_then(Value::as_u64))
            .is_some_and(|(total, cap)| total <= cap);
        // Σ unidades × longitud del motivo, comprobada, y acumulada entre loci:
        // todo lo que el juez va a reservar tiene que caber en el FASTA final.
        let locus_bases = motifs
            .iter()
            .zip(units)
            .try_fold(0_u64, |total, (motif, count)| {
                total.checked_add((motif.as_str()?.len() as u64).checked_mul(count.as_u64()?)?)
            });
        let fits_in_fasta = locus_bases
            .and_then(|bases| reserved_bases.checked_add(bases))
            .filter(|total| *total <= fasta_size);
        if let Some(total) = fits_in_fasta {
            reserved_bases = total;
        }
        let mut bases = Vec::new();
        let mut well_formed = anchored
            && within_cap
            && fits_in_fasta.is_some()
            && !motifs.is_empty()
            && motifs.len() == units.len();
        let checked = if well_formed { motifs.len() } else { 0 };
        for (motif, count) in motifs.iter().zip(units).take(checked) {
            match (motif.as_str(), count.as_u64()) {
                (Some(motif), Some(count)) if !motif.is_empty() && count > 0 => {
                    for _ in 0..count {
                        bases.extend_from_slice(motif.as_bytes());
                    }
                }
                _ => well_formed = false,
            }
        }
        let (Some(index), true) = (index, well_formed) else {
            return Err(effective_error(
                effective_path,
                format!(
                    "referencia final: el locus {id} inserta un tracto sin secuencia conocida, sin una base a cada lado, sin motivos y unidades por bloque, o con más unidades que su tope o más bases que el FASTA final"
                ),
            ));
        };
        points.push((
            index,
            insert_after,
            id.to_owned(),
            sequence.to_owned(),
            bases,
        ));
    }
    points.sort_by_key(|(index, point, ..)| (*index, *point));
    let expected_changes = points
        .iter()
        .map(|(_, insert_after, locus, sequence, bases)| {
            json!({
                "locus_id": locus,
                "sequence_id": sequence,
                "insert_after": insert_after,
                "inserted_bases": bases.len(),
            })
        })
        .collect::<Vec<_>>();
    if points.is_empty() || inserted.get("insertions") != Some(&Value::Array(expected_changes)) {
        return Err(effective_error(
            effective_path,
            "referencia final: los cambios publicados no son los que declaran los loci",
        ));
    }
    // (2) y (3): el empalme, y el mapa que lo describe, rehechos aquí.
    let mut sequences = Vec::with_capacity(supplied.sequences().len());
    let mut segments = Vec::new();
    for (index, sequence) in supplied.sequences().iter().enumerate() {
        // La copia suministrada se lee con sus bases siempre que la efectiva
        // declara `inserted_reference` (ver la lectura en el llamador), así que
        // un fallo aquí es una invariante rota y no un documento rechazable.
        let source_bases = sequence.sequence().as_bytes().map_err(|_| {
            Diagnostic::internal_invariant("results", "judge_inserted_reference")
                .with("detail", "la copia suministrada se leyó sin sus bases")
        })?;
        let length = sequence.length();
        let class = sequence_class(sequence.class());
        let mut spliced = Vec::with_capacity(source_bases.len());
        let (mut source_next, mut derived_next) = (1_u64, 1_u64);
        let retained = |from: u64, to: u64, derived_next: &mut u64, segments: &mut Vec<Value>| {
            if from > to {
                return;
            }
            let span = to - from;
            segments.push(json!({
                "materialization_order": segments.len() + 1,
                "segment_class": "retained",
                "sequence_id": sequence.id().as_str(),
                "sequence_class": class,
                "source_interval": {"start": from, "end": to},
                "derived_interval": {"start": *derived_next, "end": *derived_next + span},
                "orientation": "forward",
            }));
            *derived_next += span + 1;
        };
        for (_, insert_after, _, _, bases) in points.iter().filter(|point| point.0 == index) {
            let anchor = *insert_after;
            spliced.extend_from_slice(&source_bases[(source_next - 1) as usize..anchor as usize]);
            retained(source_next, anchor, &mut derived_next, &mut segments);
            source_next = anchor + 1;
            spliced.extend_from_slice(bases);
            let span = bases.len() as u64;
            segments.push(json!({
                "materialization_order": segments.len() + 1,
                "segment_class": "inserted",
                "sequence_id": sequence.id().as_str(),
                "sequence_class": class,
                "derived_interval": {"start": derived_next, "end": derived_next + span - 1},
                "orientation": "forward",
            }));
            derived_next += span;
        }
        spliced.extend_from_slice(&source_bases[(source_next - 1) as usize..]);
        retained(source_next, length, &mut derived_next, &mut segments);
        // Todo lo que se construye aquí sale de bases ya validadas: un fallo
        // sería una invariante rota, no un documento rechazable.
        let invariant = |what: &str, error: &dyn std::fmt::Debug| {
            Diagnostic::internal_invariant("results", "judge_inserted_reference")
                .with("detail", format!("{what}: {error:?}"))
        };
        let sequence_id = SequenceId::parse(sequence.id().as_str(), derived_id)
            .map_err(|error| invariant("identificador", &error))?;
        let header = FastaHeader::parse(sequence.id().as_str().as_bytes())
            .map_err(|error| invariant("cabecera", &error))?;
        let dna =
            DnaSequence::try_from_bytes(&spliced).map_err(|error| invariant("bases", &error))?;
        sequences.push(
            ReferenceSequence::new(sequence_id, header, sequence.class(), &dna)
                .map_err(|error| invariant("secuencia", &error))?,
        );
    }
    let expected = Reference::new(
        ReferenceId::parse(derived_id, "published-resource-validation")
            // Inalcanzable: `derived_id` es el `id` de `inserted_reference`, que `validate_effective_targets_against_configuration`
            // ya ató al identificador derivado que resuelve el TOML copiado, y la admisión del TOML valida su sintaxis.
            .map_err(|error| physical_error(effective_path, "inserted_reference_id", &error))?,
        ReferenceOrigin::TractInsertion {
            source_reference_id: supplied.id().clone(),
        },
        sequences,
    )
    .map_err(|error| {
        Diagnostic::internal_invariant("results", "judge_inserted_reference")
            .with("detail", format!("{error:?}"))
    })?;
    let physical = read_physical_sequence_catalog(
        root,
        derived_id,
        effective_non_empty_text(inserted, "fasta_artifact_id", effective_path)?,
        effective_array(inserted, "sequences", effective_path)?,
        "n_count",
        artifact_paths,
        effective_path,
        CatalogBases::Materialized,
    )?;
    compare_reference_bases(&expected, &physical, effective_path, derived_id)?;
    let map_id = effective_non_empty_text(inserted, "map_artifact_id", effective_path)?;
    // Un mapa ausente o ilegible no es el esperado: lo rechaza la misma
    // comparación de abajo. Que el artefacto exista con su clase ya lo exige
    // el manifiesto.
    let map = artifact_paths
        .get(map_id)
        .and_then(|relative| std::fs::read(root.join(relative)).ok())
        .and_then(|bytes| serde_json::from_slice::<Value>(&bytes).ok())
        .unwrap_or(Value::Null);
    let expected_map = json!({
        "document_kind": "reference_coordinate_map",
        "schema_version": "2",
        "operation": "tract_insertion",
        "source_reference_id": supplied.id().as_str(),
        "derived_reference_id": derived_id,
        "segments": segments,
    });
    if map != expected_map {
        return Err(effective_error(
            effective_path,
            format!(
                "referencia final: el mapa {map_id} no describe el empalme de los tractos declarados"
            ),
        ));
    }
    // (4) El intervalo publicado de cada locus es la traducción de lo declarado.
    let shift = |sequence: &str, before: u64| -> u64 {
        points
            .iter()
            .filter(|point| point.3 == sequence && point.1 < before)
            .map(|point| point.4.len() as u64)
            .sum()
    };
    let manifest: Value = serde_json::from_slice(manifest_bytes).unwrap_or(Value::Null);
    let manifest_loci = manifest
        .get("repeat_loci")
        .and_then(|section| section.get("loci"))
        .and_then(Value::as_array)
        .map_or(&[][..], Vec::as_slice);
    for locus in loci {
        // Un detectado no se declaró: no hay nada que traducir. Que su tramo
        // es el de la referencia final lo ata la reconstrucción, que detecta
        // sobre la referencia final publicada.
        if locus.get("origin").and_then(Value::as_str) == Some("detected") {
            continue;
        }
        let id = locus.get("id").and_then(Value::as_str).unwrap_or_default();
        let sequence = locus
            .get("sequence_id")
            .and_then(Value::as_str)
            .unwrap_or_default();
        let declared = locus.get("declared");
        let expected_interval = match (
            declared
                .and_then(|value| value.get("insert_after"))
                .and_then(Value::as_u64),
            declared
                .and_then(|value| value.get("start"))
                .and_then(Value::as_u64),
            declared
                .and_then(|value| value.get("end"))
                .and_then(Value::as_u64),
        ) {
            (Some(anchor), None, None) => points.iter().find(|point| point.2 == id).map(|point| {
                let start = anchor + shift(sequence, anchor) + 1;
                (start, start + point.4.len() as u64 - 1)
            }),
            (None, Some(start), Some(end))
                if !points
                    .iter()
                    .any(|point| point.3 == sequence && start <= point.1 && point.1 < end) =>
            {
                Some((start + shift(sequence, start), end + shift(sequence, end)))
            }
            _ => None,
        };
        let published = |object: &Value| {
            (
                object.get("start").and_then(Value::as_u64),
                object.get("end").and_then(Value::as_u64),
            )
        };
        let in_manifest = manifest_loci
            .iter()
            .find(|candidate| candidate.get("id").and_then(Value::as_str) == Some(id))
            .map(published);
        // Lo declarado frente al TOML ya lo comprobó la resolución, antes de
        // este juez, así que aquí basta una rama: o el intervalo publicado es
        // la traducción de lo declarado, o no lo es.
        let translated = expected_interval.map(|(start, end)| (Some(start), Some(end)));
        if translated.is_none() || Some(published(locus)) != translated || in_manifest != translated
        {
            return Err(effective_error(
                effective_path,
                format!(
                    "referencia final: el intervalo publicado del locus {id} no es la traducción al genoma final de lo declarado"
                ),
            ));
        }
    }
    Ok(Some(physical))
}

#[allow(clippy::too_many_arguments)]
fn validate_physical_technical_event(
    root: &Path,
    effective: &serde_json::Map<String, Value>,
    manifest_path: &Path,
    manifest_bytes: &[u8],
    artifacts: &[ArtifactRecord],
    root_seed: &RootSeed,
    reference: &Reference,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    let Some(technical_event) = effective.get("technical_event") else {
        return Ok(());
    };
    // **Inalcanzables todas las guardas de esta función que leen la configuración efectiva** (la forma del
    // evento técnico, su identificador, los de los individuos, sus bibliotecas y la derivación de su plan de
    // identidades) **y las que leen el manifiesto general o el de evento** (el enlace, su artefacto, su
    // lectura): la efectiva ya las pasó en `validate_effective_technical_event`, el manifiesto general en
    // `parse_general_manifest_bytes` y el de evento en `validate_event_manifest_bytes`, que corren antes. Lo
    // que sí alcanza un paquete alterado son las comparaciones del final de la función. Intento ejecutado de
    // cada una: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let technical_event = technical_event
        .as_object()
        .ok_or_else(|| effective_error(effective_path, "technical_event inválido"))?;
    let event_id = EventId::parse(
        effective_non_empty_text(technical_event, "event_id", effective_path)?,
        "effective_config",
    )
    .map_err(|_| effective_error(effective_path, "event_id técnico inválido"))?;
    let individuals = effective_array(technical_event, "individual_ids", effective_path)?
        .iter()
        .map(|value| {
            let value = value
                .as_str()
                .ok_or_else(|| effective_error(effective_path, "individual_id técnico inválido"))?;
            IndividualId::parse(value, "effective_config")
                .map_err(|_| effective_error(effective_path, "individual_id técnico inválido"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let identities =
        derive_technical_identity_plan(*root_seed, reference.id(), event_id.clone(), &individuals)
            .map_err(|error| {
                physical_error(effective_path, "technical_event_identities", &error)
            })?;
    let general: Value = serde_json::from_slice(manifest_bytes)
        .map_err(|error| manifest_error(manifest_path, format!("JSON no legible: {error}")))?;
    let event_link = general
        .get("events")
        .and_then(Value::as_array)
        .and_then(|events| events.first())
        .and_then(Value::as_object)
        .ok_or_else(|| effective_error(effective_path, "falta enlace físico de technical_event"))?;
    let manifest_id = required_non_empty_text(event_link, "manifest_artifact_id", manifest_path)?;
    let artifact = artifacts
        .iter()
        .find(|artifact| artifact.id == manifest_id)
        .ok_or_else(|| effective_error(effective_path, "manifiesto técnico no catalogado"))?;
    let event_path = root.join(&artifact.path);
    let event: Value = serde_json::from_slice(
        &fs::read(&event_path)
            .map_err(|error| io_error(&event_path, "read_event_manifest", error))?,
    )
    .map_err(|error| {
        effective_error(
            effective_path,
            format!("manifiesto técnico ilegible: {error}"),
        )
    })?;
    let configured_libraries = effective_array(technical_event, "libraries", effective_path)?;
    let selected = identities
        .libraries()
        .map(|library| {
            let configured = configured_libraries
                .iter()
                .filter_map(Value::as_object)
                .find(|configured| {
                    configured.get("individual_id").and_then(Value::as_str)
                        == Some(library.individual_id().as_str())
                })
                .ok_or_else(|| {
                    effective_error(
                        effective_path,
                        "falta la UDI de una biblioteca técnica en la configuración efectiva",
                    )
                })?;
            Ok(json!({
                "individual_id": library.individual_id().as_str(),
                "library_id": library.library_id().as_str(),
                "read_group_id": library.read_group_id().as_str(),
                "i7": effective_non_empty_text(configured, "i7", effective_path)?,
                "i5": effective_non_empty_text(configured, "i5", effective_path)?,
            }))
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?;
    let expected_event_subseed = identities.event_subseed().to_hex();
    let profile_matches = event
        .get("profile")
        .and_then(Value::as_object)
        .is_some_and(|profile| {
            technical_event
                .get("profile")
                .and_then(Value::as_object)
                .is_some_and(|technical_profile| {
                    profile.get("id") == technical_profile.get("id")
                        && profile.get("read_length") == technical_event.get("read_length")
                        && profile.get("quality") == technical_event.get("quality")
                })
        });
    let effective_chimera_rate = technical_event
        .get("artifacts")
        .and_then(Value::as_object)
        .and_then(|artifacts| artifacts.get("chimera"))
        .and_then(Value::as_object)
        .and_then(|chimera| chimera.get("rate"));
    let effective_index_hopping_rate = technical_event
        .get("artifacts")
        .and_then(Value::as_object)
        .and_then(|artifacts| artifacts.get("index_hopping"))
        .and_then(Value::as_object)
        .and_then(|index_hopping| index_hopping.get("rate"));
    let effective_sequencing_errors = technical_event.get("sequencing_errors");
    let event_sequencing_errors = event.get("error_quality").and_then(Value::as_object);
    let sequencing_errors_match = event_sequencing_errors.is_some_and(|error_quality| {
        effective_sequencing_errors.is_some_and(|effective_errors| {
            error_quality.get("requested_mode") == effective_errors.get("requested_mode")
                && error_quality.get("effective_mode") == effective_errors.get("effective_mode")
                && error_quality.get("qualities_represent_realized_error_probability")
                    == effective_errors.get("qualities_represent_realized_error_probability")
        })
    });
    let event_chimera = event
        .get("artifacts")
        .and_then(Value::as_object)
        .and_then(|artifacts| artifacts.get("chimera"));
    let event_index_hopping_rate = event
        .get("demultiplexing")
        .and_then(Value::as_object)
        .and_then(|demultiplexing| demultiplexing.get("index_hopping_rate"));
    let general_chimera = general
        .get("technical_events")
        .and_then(Value::as_array)
        .and_then(|events| events.first())
        .and_then(Value::as_object)
        .and_then(|technical| technical.get("artifacts"))
        .and_then(Value::as_object)
        .and_then(|artifacts| artifacts.get("chimera"));
    validate_f4_coverage_against_effective(&event, technical_event, reference, effective_path)?;
    // **El perfil técnico y el catálogo de azar que el manifiesto general anota del evento son los de la
    // configuración efectiva** (DT-056). La efectiva ya está atada al TOML copiado, y el manifiesto de evento ya
    // se compara con ella más abajo; pero estos dos campos del manifiesto general solo los juzgaba el lector (que
    // admite las dos listas cerradas) y el esquema externo v4: un manifiesto general que dijera otro perfil u
    // otro catálogo de azar que los de la ejecución se aceptaba.
    let general_technical = general
        .get("technical_events")
        .and_then(Value::as_array)
        .and_then(|events| events.first())
        .and_then(Value::as_object);
    let general_profile = general_technical.and_then(|technical| technical.get("profile"));
    let effective_profile = technical_event.get("profile");
    // Las dos mitades (identificador y huella) se implican: el lector del manifiesto exige el par entero de
    // uno de los dos perfiles, de modo que ninguna prueba puede cambiar solo una y llegar hasta aquí.
    if general_profile.and_then(|profile| profile.get("id"))
        != effective_profile.and_then(|profile| profile.get("id"))
        || general_profile.and_then(|profile| profile.get("sha256"))
            != effective_profile.and_then(|profile| profile.get("sha256"))
    {
        return Err(effective_error(
            effective_path,
            "el perfil técnico del manifiesto general no es el de la configuración efectiva",
        ));
    }
    if general_technical.and_then(|technical| technical.get("rng_catalog"))
        != technical_event.get("rng_catalog")
    {
        return Err(effective_error(
            effective_path,
            "el catálogo de azar del manifiesto general no es el de la configuración efectiva",
        ));
    }
    // **El bloque del tartamudeo clonal del manifiesto de evento es el de la
    // configuración efectiva, byte a byte** (REQ-VAL-61). Los dos salen de la
    // misma función del productor. La efectiva ya está atada a lo que el TOML
    // copiado resuelve —calibración, multiplicador de los homopolímeros y
    // sustituciones—; sin esta igualdad, el bloque del manifiesto de evento
    // solo lo juzgaba su esquema, y unas fracciones cambiadas junto con su
    // probabilidad pasaban. Se reprodujo el 08/10/2026 antes de escribirla.
    // Cubre el bloque entero; el resto de los parámetros de la amplificación
    // lo ata la comparación del final de esta función (DT-043).
    fn pcr_stutter(artifacts: Option<&Value>) -> Option<&Value> {
        artifacts
            .and_then(|artifacts| artifacts.get("pcr"))
            .and_then(|pcr| pcr.get("stutter"))
    }
    if pcr_stutter(event.get("artifacts")) != pcr_stutter(technical_event.get("artifacts")) {
        return Err(effective_error(
            effective_path,
            "el tartamudeo clonal del manifiesto técnico no es el de la configuración efectiva",
        ));
    }
    validate_physical_biological_contamination_summary(
        &event,
        technical_event,
        effective,
        root_seed,
        &event_id,
        effective_path,
    )?;
    if event.get("event_id").and_then(Value::as_str) != Some(event_id.as_str())
        || event.get("event_subseed").and_then(Value::as_str)
            != Some(expected_event_subseed.as_str())
        || event.get("technical_batch_id").and_then(Value::as_str)
            != Some(identities.batch_id().as_str())
        || event
            .get("reference")
            .and_then(Value::as_object)
            .and_then(|reference| reference.get("reference_id"))
            .and_then(Value::as_str)
            != Some(reference.id().as_str())
        || event.get("selected_individuals").and_then(Value::as_array) != Some(&selected)
        || !profile_matches
        || event_chimera
            .and_then(Value::as_object)
            .and_then(|chimera| chimera.get("rate"))
            != effective_chimera_rate
        || event_index_hopping_rate != effective_index_hopping_rate
        || event_chimera != general_chimera
        || !sequencing_errors_match
    {
        return Err(effective_error(
            effective_path,
            "el manifiesto técnico físico no coincide con la configuración efectiva, semilla o referencia",
        ));
    }
    // **Los parámetros de la amplificación del manifiesto de evento son los de
    // la configuración efectiva** (DT-043). El bloque de la efectiva ya está
    // atado exactamente a lo que resuelve el TOML copiado con el catálogo final
    // (`validate_published_technical_event_block`),
    // y el manifiesto de evento publica el mismo bloque —sale de la misma
    // función del productor— más los recuentos realizados. Se exige que cada
    // clave de la efectiva aparezca **idéntica** en el manifiesto de evento:
    // así un `cycles` cambiado a 12 con las huellas rehechas ya no pasa. Los
    // recuentos realizados (familias, parejas, histograma, linaje) no están en
    // la efectiva y quedan fuera: no hay nada en el paquete contra lo que
    // compararlos sin rehacer la amplificación. El catálogo de azar de este
    // bloque (`artifacts.pcr.rng_catalog`) entra en la comparación: los dos
    // documentos publican el mismo, que desde el 12/10/2026 (DT-040) es
    // también el de la raíz del evento. Sin amplificación el bloque es solo
    // `applicable`.
    let event_pcr = event
        .get("artifacts")
        .and_then(|artifacts| artifacts.get("pcr"));
    for (key, value) in technical_event
        .get("artifacts")
        .and_then(|artifacts| artifacts.get("pcr"))
        .and_then(Value::as_object)
        .into_iter()
        .flatten()
    {
        if event_pcr.and_then(|pcr| pcr.get(key)) != Some(value) {
            return Err(effective_error(
                effective_path,
                format!(
                    "el campo {key} de la amplificación del manifiesto técnico no es el de la configuración efectiva"
                ),
            ));
        }
    }
    Ok(())
}

/// Contrasta el resumen agregado F4.4 con la configuración efectiva sin
/// retener ni reconstruir parejas. La materialización solo entrega los hechos
/// auditables del plan; aquí no se reintroduce procedencia individual.
fn validate_physical_biological_contamination_summary(
    event: &Value,
    technical_event: &serde_json::Map<String, Value>,
    effective: &serde_json::Map<String, Value>,
    root_seed: &RootSeed,
    event_id: &EventId,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    // **Inalcanzables todas las guardas que leen la configuración efectiva** (el objeto de contaminación, el
    // rango, las receptoras, las bibliotecas y las cohortes): Lo ha validado ya `validate_effective_technical_event`, que corre dentro de `validate_effective_config_against_manifest_bytes`. **Y las que releen el resumen
    // publicado como número, entero o identificador** (`sampled_percent` y los siete recuentos, la forma de cada
    // registro, la receptora y su biblioteca, el aporte de cada donante), **y las cuentas que repiten las del
    // juez del manifiesto de evento** (el redondeo del objetivo, la conservación de las parejas, la suma de los
    // aportes y su desbordamiento): `validate_event_manifest_bytes` corre antes y las exige con el mismo
    // criterio. Tampoco pueden fallar las derivaciones de subsemillas ni el remuestreo del porcentaje, que solo
    // dependen de identificadores y de un rango ya válidos. Lo que sí alcanza un paquete alterado: el resumen
    // vacío con un rango positivo, el rango del resumen, la subsemilla, el porcentaje muestreado, que el
    // donante esté en la población (secuenciado y de la receptora) y que el resumen cubra las receptoras. De la
    // guarda del donante, la mitad `donor == recipient` es inalcanzable: el juez del evento la rechaza antes.
    // Intento ejecutado de las inalcanzables: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let contamination =
        effective_object(technical_event, "biological_contamination", effective_path)?;
    let range = effective_object(contamination, "percent_range", effective_path)?;
    let minimum = range
        .get("minimum")
        .and_then(Value::as_f64)
        .ok_or_else(|| {
            effective_error(effective_path, "mínimo efectivo de contaminación inválido")
        })?;
    let maximum = range
        .get("maximum")
        .and_then(Value::as_f64)
        .ok_or_else(|| {
            effective_error(effective_path, "máximo efectivo de contaminación inválido")
        })?;
    let configured_recipients = effective_array(contamination, "recipient_ids", effective_path)?
        .iter()
        .map(|value| {
            value.as_str().map(str::to_owned).ok_or_else(|| {
                effective_error(
                    effective_path,
                    "receptora efectiva de contaminación inválida",
                )
            })
        })
        .collect::<Result<BTreeSet<_>, _>>()?;
    let selected_libraries = effective_array(technical_event, "libraries", effective_path)?
        .iter()
        .map(|value| {
            let library = value.as_object().ok_or_else(|| {
                effective_error(effective_path, "biblioteca técnica efectiva inválida")
            })?;
            Ok((
                effective_non_empty_text(library, "individual_id", effective_path)?.to_owned(),
                effective_non_empty_text(library, "library_id", effective_path)?.to_owned(),
            ))
        })
        .collect::<Result<BTreeMap<_, _>, Diagnostic>>()?;
    let populations = effective_array(effective, "initial_populations", effective_path)?
        .iter()
        .map(|value| {
            let population = value.as_object().ok_or_else(|| {
                effective_error(effective_path, "población inicial efectiva inválida")
            })?;
            let population_id =
                effective_non_empty_text(population, "population_id", effective_path)?;
            let individuals = effective_array(population, "individual_ids", effective_path)?;
            individuals
                .iter()
                .map(|value| {
                    value
                        .as_str()
                        .map(|individual| (individual.to_owned(), population_id.to_owned()))
                        .ok_or_else(|| {
                            effective_error(effective_path, "individual inicial efectivo inválido")
                        })
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, Diagnostic>>()?
        .into_iter()
        .flatten()
        .collect::<BTreeMap<_, _>>();
    let records = event
        .get("artifacts")
        .and_then(Value::as_object)
        .and_then(|artifacts| artifacts.get("biological_contamination"))
        .and_then(Value::as_array)
        .ok_or_else(|| effective_error(effective_path, "falta resumen físico de contaminación"))?;
    // Un resumen neutro puede omitirse. Cualquier intervalo positivo exige el
    // plan entero antes de que la publicación PE (F4.5) pueda abrir una ruta.
    if records.is_empty() {
        if maximum == 0.0 {
            return Ok(());
        }
        return Err(effective_error(
            effective_path,
            "un rango positivo de contaminación exige resumen por receptora",
        ));
    }
    let mut observed_recipients = BTreeSet::new();
    for value in records {
        let record = value.as_object().ok_or_else(|| {
            effective_error(effective_path, "resumen físico de contaminación inválido")
        })?;
        let recipient = effective_non_empty_text(record, "recipient_id", effective_path)?;
        let recipient_library =
            effective_non_empty_text(record, "recipient_library_id", effective_path)?;
        if !configured_recipients.contains(recipient)
            || selected_libraries.get(recipient).map(String::as_str) != Some(recipient_library)
            || !observed_recipients.insert(recipient.to_owned())
        {
            return Err(effective_error(
                effective_path,
                "receptora o biblioteca del resumen de contaminación no coincide con la configuración efectiva",
            ));
        }
        let record_range = effective_object(record, "percent_range", effective_path)?;
        if record_range.get("minimum").and_then(Value::as_f64) != Some(minimum)
            || record_range.get("maximum").and_then(Value::as_f64) != Some(maximum)
        {
            return Err(effective_error(
                effective_path,
                "rango del resumen de contaminación no coincide con la configuración efectiva",
            ));
        }
        let sampled = record
            .get("sampled_percent")
            .and_then(Value::as_f64)
            .ok_or_else(|| effective_error(effective_path, "porcentaje contaminante inválido"))?;
        let clean = record
            .get("clean_pair_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| {
                effective_error(effective_path, "recuento limpio contaminante inválido")
            })?;
        let target = record
            .get("target_pair_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| effective_error(effective_path, "objetivo contaminante inválido"))?;
        let removed = record
            .get("removed_own_pair_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| {
                effective_error(effective_path, "recuento retirado contaminante inválido")
            })?;
        let inserted = record
            .get("inserted_contaminant_pair_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| {
                effective_error(effective_path, "recuento insertado contaminante inválido")
            })?;
        let retained = record
            .get("retained_own_pair_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| {
                effective_error(effective_path, "recuento retenido contaminante inválido")
            })?;
        let final_pairs = record
            .get("final_pair_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| {
                effective_error(effective_path, "recuento final contaminante inválido")
            })?;
        let recipient_id = IndividualId::parse(recipient, "effective_config")
            .map_err(|_| effective_error(effective_path, "receptora contaminante inválida"))?;
        let library_id = LibraryId::parse(recipient_library, "effective_config").map_err(|_| {
            effective_error(effective_path, "biblioteca receptora contaminante inválida")
        })?;
        let percent_subseed = derive_f4_technical_subseed(
            *root_seed,
            F4TechnicalDecision::contamination_percent(event_id, &library_id, &recipient_id),
        )
        .map_err(|_| {
            effective_error(
                effective_path,
                "no se pudo rederivar una subsemilla contaminante",
            )
        })?;
        let expected_subseeds = [
            ("percent", Ok(percent_subseed)),
            (
                "donors",
                derive_f4_technical_subseed(
                    *root_seed,
                    F4TechnicalDecision::contamination_donors(event_id, &library_id, &recipient_id),
                ),
            ),
            (
                "removal",
                derive_f4_technical_subseed(
                    *root_seed,
                    F4TechnicalDecision::contamination_recipients(
                        event_id,
                        &library_id,
                        &recipient_id,
                    ),
                ),
            ),
        ];
        let subseeds = effective_object(record, "subseeds", effective_path)?;
        for (name, expected) in expected_subseeds {
            let expected = expected.map_err(|_| {
                effective_error(
                    effective_path,
                    "no se pudo rederivar una subsemilla contaminante",
                )
            })?;
            if subseeds.get(name).and_then(Value::as_str) != Some(expected.to_hex().as_str()) {
                return Err(effective_error(
                    effective_path,
                    "subsemilla de contaminación no coincide con el catálogo F4",
                ));
            }
        }
        let expected_sampled =
            f4_uniform_closed(&mut percent_subseed.local_rng(), minimum, maximum).map_err(
                |_| {
                    effective_error(
                        effective_path,
                        "no se pudo remuestrear el porcentaje contaminante",
                    )
                },
            )?;
        if sampled.to_bits() != expected_sampled.to_bits() {
            return Err(effective_error(
                effective_path,
                "porcentaje contaminante no coincide con la subsemilla F4",
            ));
        }
        if contamination_target_pair_count(clean, sampled).ok() != Some(target) {
            return Err(effective_error(
                effective_path,
                "objetivo contaminante no coincide con el redondeo normativo",
            ));
        }
        if removed != target
            || inserted != target
            || retained.checked_add(removed) != Some(clean)
            || retained.checked_add(inserted) != Some(final_pairs)
            || final_pairs != clean
        {
            return Err(effective_error(
                effective_path,
                "los contadores físicos de contaminación no conservan las parejas",
            ));
        }
        let recipient_population = populations.get(recipient).ok_or_else(|| {
            effective_error(
                effective_path,
                "receptora contaminante fuera de población seleccionada",
            )
        })?;
        let contributions = effective_array(record, "donor_contributions", effective_path)?;
        let contribution_total = contributions.iter().try_fold(0_u64, |total, value| {
            let contribution = value
                .as_object()
                .ok_or_else(|| effective_error(effective_path, "aporte contaminante inválido"))?;
            let donor = effective_non_empty_text(contribution, "individual_id", effective_path)?;
            let pairs = contribution
                .get("pairs")
                .and_then(Value::as_u64)
                .ok_or_else(|| {
                    effective_error(effective_path, "pares de aporte contaminante inválidos")
                })?;
            if donor == recipient
                || !selected_libraries.contains_key(donor)
                || populations.get(donor) != Some(recipient_population)
            {
                return Err(effective_error(
                    effective_path,
                    "donante contaminante fuera de la población seleccionada",
                ));
            }
            total.checked_add(pairs).ok_or_else(|| {
                effective_error(effective_path, "desbordamiento de aportes contaminantes")
            })
        })?;
        if contribution_total != target {
            return Err(effective_error(
                effective_path,
                "los aportes físicos de contaminación no suman el objetivo",
            ));
        }
    }
    if observed_recipients != configured_recipients {
        return Err(effective_error(
            effective_path,
            "el resumen de contaminación no cubre exactamente las receptoras efectivas",
        ));
    }
    Ok(())
}

/// Comprueba los hechos que el manifiesto F4 puede contrastar sin convertir la
/// observación FASTQ final en una nueva configuración u objetivo.
fn validate_f4_coverage_against_effective(
    event: &Value,
    technical_event: &serde_json::Map<String, Value>,
    reference: &Reference,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    // Inalcanzables, el objetivo de cobertura efectivo y la lista y la forma de cada entrada de cobertura del
    // evento: el primero lo ha validado ya la efectiva (`validate_effective_technical_event`) y las segundas el
    // juez del manifiesto de evento (`validate_event_manifest_bytes`). Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let target = effective_object(technical_event, "target", effective_path)?;
    let target_x = target
        .get("coverage_wgs")
        .and_then(Value::as_f64)
        .filter(|value| value.is_finite() && *value >= 0.0)
        .ok_or_else(|| effective_error(effective_path, "objetivo WGS técnico inválido"))?;
    let expected_denominator = reference.total_length();
    let coverage = event
        .get("coverage")
        .and_then(Value::as_array)
        .ok_or_else(|| effective_error(effective_path, "falta cobertura F4 de evento"))?;
    for entry in coverage {
        let entry = entry
            .as_object()
            .ok_or_else(|| effective_error(effective_path, "cobertura F4 de evento inválida"))?;
        if entry.get("target_x").and_then(Value::as_f64) != Some(target_x)
            || entry.get("denominator_bases").and_then(Value::as_u64) != Some(expected_denominator)
        {
            return Err(effective_error(
                effective_path,
                "la cobertura F4 no coincide con el objetivo o denominador estructural efectivo",
            ));
        }
    }
    Ok(())
}

/// El objeto de la configuración efectiva que describe la referencia **de la
/// simulación**: `inserted_reference` si la ejecución inserta tractos
/// (DTC-098) y `reference` en los demás casos.
fn simulation_reference_object<'a>(
    effective: &'a serde_json::Map<String, Value>,
    effective_path: &Path,
) -> Result<&'a serde_json::Map<String, Value>, Diagnostic> {
    match effective
        .get("inserted_reference")
        .and_then(Value::as_object)
    {
        Some(inserted) => Ok(inserted),
        None => effective_object(effective, "reference", effective_path),
    }
}

#[allow(clippy::too_many_arguments)]
fn validate_physical_population_snvs(
    root: &Path,
    effective: &serde_json::Map<String, Value>,
    physical_config: &EffectiveConfig,
    artifacts: &[ArtifactRecord],
    reference: &Reference,
    effective_path: &Path,
    allow_empty_snv_matrix: bool,
    reused_snv_metadata: Option<&Path>,
) -> Result<Option<PreparedPopulationSnvs>, Diagnostic> {
    let Some(link) = effective.get("population_snvs").and_then(Value::as_object) else {
        return Ok(None);
    };
    if link.get("mode").and_then(Value::as_str) == Some("reuse") {
        let crate::application::EffectivePopulationSnvs::Reuse { .. } =
            physical_config.population_snvs().ok_or_else(|| {
                effective_error(effective_path, "reutilización SNV sin fuente física")
            })?
        else {
            return Err(effective_error(
                effective_path,
                "modo SNV efectivo no coincide con reutilización",
            ));
        };
        // La matriz reutilizada no viaja en el paquete: se lee de la ubicación
        // que indica quien juzga, nunca de la ruta del TOML copiado, que es
        // relativa al directorio de trabajo de la ejecución original.
        //
        // Falta de un argumento del llamador, no un defecto del documento: el
        // catálogo no tiene un código de «argumento ausente», y el más cercano
        // es el de entrada declarada que no se puede leer.
        let metadata_path = reused_snv_metadata.ok_or_else(|| {
            Diagnostic::input(
                "GPS-INPUT-001",
                "No se puede abrir o leer una entrada declarada.",
            )
            .with("path", effective_path.display().to_string())
            .with(
                "detail",
                "el paquete reutiliza la matriz SNV (mode = \"reuse\") y esta no viaja en él: \
                 falta indicar la ruta de population_snvs.metadata.json",
            )
        })?;
        // Inalcanzable, esta guarda y la siguiente: `validate_published_resources_v3` ya leyó la
        // referencia (`read_physical_reference`, y `judge_inserted_reference` si hay inserción) por el
        // `fasta_artifact_id` del mismo objeto y contra el mismo catálogo, y la validación de la
        // referencia efectiva exige que el campo exista; un identificador ausente o ajeno al catálogo
        // lo rechazan esas comprobaciones antes de llegar aquí.
        // Intento ejecutado: `unreachable_physical_snv_guards_are_shadowed_by_other_checks`.
        let reference_id = simulation_reference_object(effective, effective_path)?
            .get("fasta_artifact_id")
            .and_then(Value::as_str)
            .ok_or_else(|| effective_error(effective_path, "referencia sin artefacto FASTA"))?;
        let reference_artifact = artifacts
            .iter()
            .find(|artifact| artifact.id == reference_id)
            .ok_or_else(|| effective_error(effective_path, "FASTA SNV ausente del catálogo"))?;
        let (prepared, _, metadata_sha256, normalization_audit) =
            validate_reusable_population_snvs(
                metadata_path,
                reference,
                &reference_artifact.digest,
                physical_config.normalization().tolerance(),
                allow_empty_snv_matrix,
            )
            .map_err(|error| {
                effective_error(
                    effective_path,
                    format!("reuso SNV físico inválido: {error}"),
                )
            })?;
        if link.get("metadata_sha256").and_then(Value::as_str) != Some(metadata_sha256.as_str())
            || link.get("normalization_audit") != Some(&normalization_audit)
        {
            return Err(effective_error(
                effective_path,
                "enlace SNV reutilizado no coincide con el recurso físico",
            ));
        }
        return Ok(Some(prepared));
    }
    // Inalcanzables, las dos primeras (metadatos sin identificador y ausentes del catálogo): el
    // lector del manifiesto (`validate_manifest_population_snvs`, que `validate_effective_population_snvs`
    // aplica también a la efectiva ya igualada al manifiesto) exige para un modo que no es `reuse` un
    // `metadata_artifact_id` de texto no vacío que el catálogo tenga con la clase de metadatos de la matriz.
    // Intento ejecutado: `unreachable_physical_snv_guards_are_shadowed_by_other_checks`.
    let metadata_id = link
        .get("metadata_artifact_id")
        .and_then(Value::as_str)
        .ok_or_else(|| effective_error(effective_path, "population_snvs publicado sin metadata"))?;
    let metadata = artifacts
        .iter()
        .find(|artifact| artifact.id == metadata_id)
        .ok_or_else(|| effective_error(effective_path, "metadata SNV ausente del catálogo"))?;
    // Inalcanzable: el lector del manifiesto exige, en cuanto hay metadatos publicados, el TSV
    // `population-snvs-tsv` en el catálogo con su clase (`require_artifact_kind`).
    // Intento ejecutado: `unreachable_physical_snv_guards_are_shadowed_by_other_checks`.
    let matrix = artifacts
        .iter()
        .find(|artifact| artifact.id == "population-snvs-tsv")
        .ok_or_else(|| effective_error(effective_path, "TSV SNV ausente del catálogo"))?;
    // Inalcanzable, esta guarda y la siguiente: ver la rama de reutilización de arriba; la referencia
    // ya se leyó por el mismo `fasta_artifact_id` y el mismo catálogo.
    // Intento ejecutado: `unreachable_physical_snv_guards_are_shadowed_by_other_checks`.
    let reference_id = simulation_reference_object(effective, effective_path)?
        .get("fasta_artifact_id")
        .and_then(Value::as_str)
        .ok_or_else(|| effective_error(effective_path, "referencia sin artefacto FASTA"))?;
    let reference_artifact = artifacts
        .iter()
        .find(|artifact| artifact.id == reference_id)
        .ok_or_else(|| effective_error(effective_path, "FASTA SNV ausente del catálogo"))?;
    let metadata_path = root.join(&metadata.path);
    let matrix_path = root.join(&matrix.path);
    let metadata_bytes = read_verified_artifact_bytes(&metadata_path, metadata, effective_path)?;
    let matrix_bytes = read_verified_artifact_bytes(&matrix_path, matrix, effective_path)?;
    let (prepared, provenance, metadata_sha256, normalization_audit) =
        validate_reusable_population_snvs_bytes(
            &metadata_bytes,
            &matrix_bytes,
            reference,
            &reference_artifact.digest,
            // Inalcanzable: la efectiva ya se ató al TOML copiado
            // (`validate_effective_targets_against_configuration` compara `normalization.tolerance`, como
            // f64 y bit a bit, con la que el TOML resuelve), y la validación de la efectiva exige el campo.
            // Intento ejecutado: `unreachable_physical_snv_guards_are_shadowed_by_other_checks`.
            effective
                .get("normalization")
                .and_then(|value| value.get("tolerance"))
                .and_then(Value::as_f64)
                .ok_or_else(|| {
                    effective_error(effective_path, "normalization.tolerance inválida")
                })?,
            allow_empty_snv_matrix,
        )
        .map_err(|error| {
            effective_error(effective_path, format!("par SNV físico inválido: {error}"))
        })?;
    // Equivalente, la primera mitad (`metadata_sha256`): el lector del manifiesto exige que sea el del
    // artefacto de metadatos del catálogo, `read_verified_artifact_bytes` acaba de comprobar que esos bytes
    // tienen ese resumen, y la efectiva es idéntica al manifiesto; el resumen que se calcula aquí es el
    // mismo. Las otras dos mitades (origen y auditoría) sí las ejercita
    // `the_physical_judge_ties_the_documents_to_the_published_pair`.
    if link.get("metadata_sha256").and_then(Value::as_str) != Some(metadata_sha256.as_str())
        || link.get("mode").and_then(Value::as_str) != Some(provenance.as_str())
        || link.get("normalization_audit") != Some(&normalization_audit)
    {
        return Err(effective_error(
            effective_path,
            "enlace population_snvs no coincide con el par físico",
        ));
    }
    validate_generated_indels_link(link, physical_config, &matrix_bytes, effective_path)?;
    Ok(Some(prepared))
}

/// **El bloque `generated_indels` frente a la configuración y al TSV
/// publicado** (REQ-MAN-91, DTC-106, DP-IND-08).
///
/// Aparece si y solo si el TOML declara la tabla de *indels*. Sus parámetros,
/// la fuente de los valores por omisión y las limitaciones son, palabra por
/// palabra, los que da la configuración; `drawn_count` es el número de
/// variantes *indel* del TSV; y en cada grupo del reparto por el resto la
/// frecuencia efectiva es la del TSV para esa variante y esa población, y
/// vale `sorteada × (1 − Σ efectivas anteriores)`, la primera sin cambiar.
///
/// **Lo que no puede comprobar:** la frecuencia **sorteada**, que no viaja en
/// ningún otro fichero (rehacerla exigiría volver a generar la matriz), ni que
/// estén todos los loci compuestos repartidos.
fn validate_generated_indels_link(
    link: &serde_json::Map<String, Value>,
    physical_config: &EffectiveConfig,
    matrix_bytes: &[u8],
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    let declared = match physical_config.population_snvs() {
        Some(crate::application::EffectivePopulationSnvs::Generate { parameters }) => {
            parameters.indels.as_ref()
        }
        _ => None,
    };
    let (Some(indels), Some(published)) = (declared, link.get("generated_indels")) else {
        if declared.is_some() != link.contains_key("generated_indels") {
            return Err(effective_error(
                effective_path,
                "population_snvs.generated_indels aparece si y solo si el TOML declara \
                 population_snvs.generate.indels",
            ));
        }
        return Ok(());
    };
    let expected = crate::population_snvs::generated_indels_parameters_document(indels);
    let expected = expected.as_object().into_iter().flatten();
    let published_fields = published.as_object().map_or(0, serde_json::Map::len);
    if published_fields != expected.clone().count() + 2
        || expected
            .clone()
            .any(|(field, value)| published.get(field) != Some(value))
    {
        return Err(effective_error(
            effective_path,
            "population_snvs.generated_indels no publica los parámetros, la fuente y las \
             limitaciones que da la configuración",
        ));
    }
    // El TSV ya se juzgó canónico (`validate_reusable_population_snvs_bytes`).
    let table = crate::population_snvs::parse_canonical_tsv(matrix_bytes).unwrap_or_else(|_| {
        unreachable!("validate_reusable_population_snvs_bytes ya leyó este TSV como canónico")
    });
    let mut indel_variants = BTreeSet::new();
    // Cada fila del TSV por población y variante: secuencia, posición, `ref`,
    // `alt` y frecuencia.
    let mut rows = BTreeMap::new();
    for row in table.rows() {
        if row.field(3).len() != row.field(4).len() {
            indel_variants.insert(row.field(0));
        }
        rows.insert(
            (row.field(5), row.field(0)),
            (
                row.field(1),
                row.field(2),
                row.field(3),
                row.field(4),
                row.field(6).parse::<f64>().ok(),
            ),
        );
    }
    if published.get("drawn_count").and_then(Value::as_u64) != Some(indel_variants.len() as u64) {
        return Err(effective_error(
            effective_path,
            "population_snvs.generated_indels.drawn_count no es el número de indels del TSV",
        ));
    }
    let split_message = "population_snvs.generated_indels.remainder_split no es el reparto por el \
                         resto de las frecuencias del TSV";
    let Some(groups) = published.get("remainder_split").and_then(Value::as_array) else {
        return Err(effective_error(effective_path, split_message));
    };
    let text =
        |value: &Value, field: &str| value.get(field).and_then(Value::as_str).map(str::to_owned);
    let mut audited = BTreeSet::new();
    for group in groups {
        let population = text(group, "population_id").unwrap_or_default();
        let values = group
            .get("values")
            .and_then(Value::as_array)
            .map_or(&[][..], Vec::as_slice);
        // Cada valor es una fila del TSV de esa población: misma variante,
        // posición, `ref` y `alt`.
        let mut members = Vec::with_capacity(values.len());
        for value in values {
            let variant = text(value, "variant_id").unwrap_or_default();
            let row = rows.get(&(population.as_str(), variant.as_str()));
            if row.is_none_or(|(_, position, reference, alternate, _)| {
                text(value, "position").as_deref() != Some(*position)
                    || text(value, "ref").as_deref() != Some(*reference)
                    || text(value, "alt").as_deref() != Some(*alternate)
            }) {
                return Err(effective_error(
                    effective_path,
                    "un valor de population_snvs.generated_indels.remainder_split no es una fila \
                     del TSV de esa población",
                ));
            }
            members.push(row.copied());
        }
        // Ninguna fila se reparte dos veces: ni repetida dentro de un grupo ni
        // en dos grupos.
        for value in values {
            if !audited.insert((
                population.clone(),
                text(value, "variant_id").unwrap_or_default(),
            )) {
                return Err(effective_error(
                    effective_path,
                    "una fila aparece dos veces en population_snvs.generated_indels.remainder_split",
                ));
            }
        }
        // El grupo es el tramo de sus filas —secuencia, primera base y `ref`
        // de la primera a la última base— y las lleva en orden canónico.
        let members = members.into_iter().flatten().collect::<Vec<_>>();
        let span = members.iter().try_fold(
            (u64::MAX, BTreeMap::<u64, u8>::new()),
            |(start, mut bases), (_, position, reference, _, _)| {
                let position = position.parse::<u64>().ok()?;
                for (offset, base) in reference.bytes().enumerate() {
                    if *bases.entry(position + offset as u64).or_insert(base) != base {
                        return None;
                    }
                }
                Some((start.min(position), bases))
            },
        );
        let coherent = span.is_some_and(|(start, bases)| {
            let contiguous = bases.keys().copied().eq(start..start + bases.len() as u64);
            contiguous
                && text(group, "position") == Some(start.to_string())
                && text(group, "ref").map(String::into_bytes)
                    == Some(bases.into_values().collect::<Vec<_>>())
        }) && members
            .iter()
            .all(|(contig, ..)| text(group, "contig").as_deref() == Some(*contig))
            && members.windows(2).all(|pair| {
                let (_, left_position, left_ref, left_alt, _) = pair[0];
                let (_, right_position, right_ref, right_alt, _) = pair[1];
                (
                    left_position.parse::<u64>().unwrap_or(u64::MAX),
                    left_ref,
                    left_alt,
                ) < (
                    right_position.parse::<u64>().unwrap_or(u64::MAX),
                    right_ref,
                    right_alt,
                )
            });
        if !coherent {
            return Err(effective_error(
                effective_path,
                "un grupo de population_snvs.generated_indels.remainder_split no es el tramo de \
                 sus filas, en su orden",
            ));
        }
        // La fórmula, con la frecuencia del TSV como efectiva.
        let mut previous = Vec::new();
        for (value, (.., in_matrix)) in values.iter().zip(&members) {
            let sampled = value.get("sampled").and_then(Value::as_f64);
            let effective = value.get("effective").and_then(Value::as_f64);
            let (Some(sampled), Some(effective), Some(in_matrix)) =
                (sampled, effective, *in_matrix)
            else {
                return Err(effective_error(effective_path, split_message));
            };
            let expected = if previous.is_empty() {
                sampled
            } else {
                sampled * (1.0 - crate::randomness::neumaier_sum(previous.iter().copied())).max(0.0)
            };
            if expected.to_bits() != effective.to_bits()
                || in_matrix.to_bits() != effective.to_bits()
            {
                return Err(effective_error(effective_path, split_message));
            }
            previous.push(effective);
        }
        if previous.len() < 2 {
            return Err(effective_error(effective_path, split_message));
        }
    }
    // **Están todos los loci repartidos**: cada locus compuesto del TSV de más
    // de una fila, rehecho con la misma agrupación que la normalización, tiene
    // todas sus filas en el reparto de esa población. Basta con que estén: un
    // alelo que el reparto dejó a cero en todas las poblaciones deja de unir
    // loci, de modo que un grupo auditado puede cubrir varios del TSV.
    let positions = table
        .rows()
        .iter()
        .map(|row| crate::population_snvs::parse_canonical_position(row.field(2)))
        .collect::<Vec<_>>();
    let active = table
        .rows()
        .iter()
        .filter(|row| row.field(6).parse::<f64>().is_ok_and(|value| value != 0.0))
        .map(|row| (row.field(1), row.field(2), row.field(3), row.field(4)))
        .collect::<BTreeSet<_>>();
    let items = table
        .rows()
        .iter()
        .zip(&positions)
        .map(|(row, position)| crate::population_snvs::LocusItem {
            contig: row.field(1),
            position_text: row.field(2),
            reference: row.field(3),
            position: *position,
            active: active.contains(&(row.field(1), row.field(2), row.field(3), row.field(4))),
        })
        .collect::<Vec<_>>();
    let mut loci = BTreeMap::<_, Vec<_>>::new();
    for (row, key) in table
        .rows()
        .iter()
        .zip(crate::population_snvs::composite_locus_keys(&items))
    {
        loci.entry((row.field(5), row.field(1), key))
            .or_default()
            .push(row.field(0));
    }
    if loci.iter().any(|((population, ..), variants)| {
        variants.len() > 1
            && variants.iter().any(|variant| {
                !audited.contains(&((*population).to_owned(), (*variant).to_owned()))
            })
    }) {
        return Err(effective_error(
            effective_path,
            "un locus compuesto del TSV con más de una fila no está en \
             population_snvs.generated_indels.remainder_split",
        ));
    }
    Ok(())
}

fn validate_physical_initial_population_statistics(
    effective: &serde_json::Map<String, Value>,
    physical_config: &EffectiveConfig,
    reference: &Reference,
    matrix: Option<&PreparedPopulationSnvs>,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    let declared = effective
        .get("population_snvs")
        .and_then(Value::as_object)
        .and_then(|link| link.get("initial_population_statistics"));
    if physical_config.initial_populations().is_empty() {
        if declared.is_some() {
            return Err(effective_error(
                effective_path,
                "hay estadísticas iniciales sin poblaciones iniciales",
            ));
        }
        return Ok(());
    }
    // **Inalcanzables** (DT-001, tanda 9), cada una por su motivo: la falta de matriz con poblaciones iniciales
    // (la efectiva ya exigió estadísticas para las cohortes), las autorizaciones que no son objeto o con un
    // booleano que no lo es (`validate_effective_authorizations` y el lector del manifiesto ya los exigieron) y la
    // reconstrucción de las estadísticas (la matriz que llega aquí ya pasó el par físico de ficheros, por huella
    // y por metadatos, y se rehace con el mismo TOML y la misma semilla que la publicaron). Intento ejecutado:
    // `unreachable_physical_guards_are_shadowed_by_other_checks`. La de las estadísticas declaradas sin
    // poblaciones, en cambio, sí se alcanza (`statistics_without_initial_populations_are_rejected`).
    let matrix = matrix.ok_or_else(|| {
        effective_error(
            effective_path,
            "faltan matriz y estadísticas para poblaciones iniciales",
        )
    })?;
    let authorizations = effective
        .get("authorizations")
        .and_then(Value::as_object)
        .ok_or_else(|| effective_error(effective_path, "authorizations inválido"))?;
    let authorization = if authorizations
        .get("allow_incompatible_genotypes")
        .and_then(Value::as_bool)
        .ok_or_else(|| effective_error(effective_path, "allow_incompatible_genotypes inválido"))?
    {
        IncompatibleGenotypeAuthorization::allowed()
    } else {
        IncompatibleGenotypeAuthorization::denied()
    };
    let in_repeat_alleles = physical_config.direct_events_in_repeat_alleles();
    let rebuilt = materialize_initial_individuals(
        physical_config,
        reference,
        matrix,
        authorization,
        |individual_id| {
            physical_config
                .direct_events()
                .iter()
                .filter(|event| event.individual_id() == individual_id)
                .filter(|event| !in_repeat_alleles.contains(event.event_id().as_str()))
                .map(|event| {
                    declared_small_event(event, reference).map_err(|error| {
                        InitialIndividualsMaterializationError::Sampling(error.render_human())
                    })
                })
                .collect()
        },
    )
    .map_err(|error| {
        effective_error(
            effective_path,
            format!("estadísticas iniciales no reconstruibles: {error}"),
        )
    })?;
    if declared != Some(rebuilt.statistics()) {
        return Err(effective_error(
            effective_path,
            "estadísticas iniciales no coinciden con matriz, semilla y eventos físicos",
        ));
    }
    Ok(())
}

/// **El catálogo de microsatélites es el que rehace el productor** desde el
/// TOML copiado y la referencia y la matriz publicadas: la tabla, byte a byte,
/// y el metadato con las huellas que ya ató el juez independiente. Es lo único
/// que ata los descartes por etapa (que el juez independiente solo puede
/// sumar) y lo que no falta (la exhaustividad, que el juez no puede ver).
/// Llama al productor a propósito, y por eso va **después** del juez
/// independiente del catálogo, que no lo hace.
fn validate_reconstructed_repeat_catalog(
    root: &Path,
    physical_config: &EffectiveConfig,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    if physical_config.repeat_detection().is_none() {
        return Ok(());
    }
    let table = repeat_catalog_tsv_bytes(physical_config)?;
    let published_table = fs::read(root.join(REPEAT_CATALOG_TSV_PATH)).ok();
    // Las huellas del metadato son las que el juez independiente acaba de
    // comprobar contra los ficheros y el manifiesto: se toman de él.
    let published_metadata: Option<Value> = fs::read(root.join(REPEAT_CATALOG_METADATA_PATH))
        .ok()
        .and_then(|bytes| serde_json::from_slice(&bytes).ok());
    let fasta_sha256 = published_metadata
        .as_ref()
        .and_then(|metadata| metadata["reference"]["fasta_sha256"].as_str())
        .unwrap_or_default();
    let expected_metadata = repeat_catalog_metadata_document(
        physical_config,
        fasta_sha256,
        &format!("{:x}", <sha2::Sha256 as sha2::Digest>::digest(&table)),
    )?;
    if published_table.as_deref() != Some(table.as_slice())
        || published_metadata.as_ref() != Some(&expected_metadata)
    {
        return Err(effective_error(
            effective_path,
            "el catálogo de microsatélites publicado no es el que el TOML, la referencia y la matriz producen",
        ));
    }
    Ok(())
}

/// **Ata los loci de repetición publicados al TOML copiado y a la verdad**
/// (DT-051).
///
/// Hasta el 10/10/2026 el juez completo solo comprobaba la coherencia interna
/// de los loci publicados —forma, aritmética, identificador— y el abanico
/// generado, que rehace **desde los parámetros publicados**. Nada ataba esos
/// parámetros, ni los loci declarados, ni los mínimos de admisión, al TOML: los
/// documentos podían describir otros microsatélites que los simulados, y el
/// trasplante de un abanico entero con sus parámetros se aceptaba.
///
/// Con la configuración ya reconstruida desde el TOML y con los alelos
/// generados desde la referencia publicada, exige, igual que REQ-VAL-61 con el
/// bloque del tartamudeo clonal:
///
/// 1. que los loci y los mínimos de admisión de la configuración efectiva sean
///    **exactamente** los que esa configuración publica;
/// 2. que la sección de loci del manifiesto general sea **exactamente** la que
///    esa configuración publica, salvo lo que solo sale del sorteo —las copias
///    sorteadas y realizadas y la frecuencia realizada— y la contabilidad de
///    bases de tracto, que se mide al publicar;
/// 3. que las copias realizadas de cada alelo sean las que **la verdad**
///    lleva, sumando los alelos que la verdad no distingue (mismas bases y
///    mismos bloques; ver [`truth_repeat_tally`]). La frecuencia realizada y
///    las copias sorteadas quedan atadas con eso: el lector del manifiesto ya
///    exige que la frecuencia sea copias entre sorteadas, bit a bit, y que las
///    copias realizadas sumen las sorteadas.
///
/// Las comparaciones 1 y 2 usan las funciones del productor: lo que se juzga
/// aquí es que los documentos digan lo que la configuración dice, no cómo se
/// construyó; el abanico, que sí es una afirmación del modelo, lo rehace por su
/// cuenta [`validate_published_slippage_fans`] antes de llegar aquí.
fn validate_published_repeat_loci(
    effective: &serde_json::Map<String, Value>,
    manifest_bytes: &[u8],
    physical_config: &EffectiveConfig,
    reference: &Reference,
    truth_tally: &TruthRepeatTally,
    effective_path: &Path,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    if physical_config.document_version() == DeclaredDocumentVersion::V4 {
        if effective.get("repeat_loci") != Some(&repeat_loci_json(physical_config)?) {
            return Err(effective_error(
                effective_path,
                "los loci de repetición efectivos no son los que el TOML y la referencia producen",
            ));
        }
        let admission = physical_config.repeat_admission();
        if effective.get("repeat_admission")
            != Some(&json!({
                "min_purity": admission.min_purity(),
                "min_longest_run_units": admission.min_longest_run_units(),
            }))
        {
            return Err(effective_error(
                effective_path,
                "los mínimos de admisión efectivos no son los del TOML",
            ));
        }
        // La sección de microsatélites —criterios, deslizamiento común y
        // regiones— es la que resuelve el TOML. El enlace con el catálogo lo
        // juzga el juez del catálogo, y el catálogo, la reconstrucción de
        // `validate_reconstructed_repeat_catalog`; el de la tabla de alelos,
        // el mismo juez del catálogo, y la tabla,
        // `validate_published_repeat_alleles`.
        let mut published_detection = effective.get("repeat_detection").cloned();
        if let Some(Value::Object(detection)) = published_detection.as_mut() {
            detection.remove("catalog");
            detection.remove("alleles_table");
        }
        if published_detection
            != physical_config
                .repeat_detection()
                .map(|detection| repeat_detection_json(physical_config, detection))
                .transpose()?
        {
            return Err(effective_error(
                effective_path,
                "la sección de microsatélites efectiva no es la que el TOML, la referencia y la matriz producen",
            ));
        }
    }
    // El manifiesto ya lo leyeron, como JSON, los jueces de antes; si no se
    // pudiera leer, la sección ausente no coincidiría con la esperada.
    let manifest: Value = serde_json::from_slice(manifest_bytes).unwrap_or(Value::Null);
    // Lo que solo sale del sorteo y de la medición se pone a cero en los dos
    // lados; las copias se juzgan abajo contra la verdad.
    let without_draws = |section: Option<Value>| {
        section.map(|mut section| {
            section["tract_output"] = Value::Null;
            for locus in section["loci"].as_array_mut().into_iter().flatten() {
                locus["drawn_copies"] = json!(0);
                for allele in locus["alleles"].as_array_mut().into_iter().flatten() {
                    allele["realized_copies"] = json!(0);
                    allele["realized_frequency"] = Value::Null;
                }
            }
            section
        })
    };
    let published = manifest.get("repeat_loci");
    if without_draws(published.cloned())
        != without_draws(repeat_loci_manifest_json(
            physical_config,
            &[],
            &RealizedTractOutput::default(),
        )?)
    {
        return Err(repeat_section_error(
            manifest_path,
            "la sección de loci del manifiesto no es la que el TOML y la referencia producen",
        ));
    }
    let published_loci = published
        .and_then(|section| section.get("loci"))
        .and_then(Value::as_array)
        .map_or(&[][..], Vec::as_slice);
    // Solo los declarados: son los que la sección publica, en su orden. Los
    // detectados se atan a la verdad en `validate_published_repeat_alleles`.
    for (locus, published_locus) in declared_repeat_loci(physical_config).zip(published_loci) {
        let published_alleles = published_locus
            .get("alleles")
            .and_then(Value::as_array)
            .map_or(&[][..], Vec::as_slice);
        if !realized_copies_match_truth(
            locus,
            reference,
            |index| {
                published_alleles
                    .get(index)
                    .and_then(|allele| allele.get("realized_copies"))
                    .and_then(Value::as_u64)
            },
            truth_tally,
        ) {
            return Err(repeat_section_error(
                manifest_path,
                &format!(
                    "las copias realizadas de los alelos de {} no son las que la verdad lleva",
                    locus.id()
                ),
            ));
        }
    }
    Ok(())
}

/// **La copia que lleva un alelo `direct_event` lo atribuye en la verdad al
/// evento escrito a mano** (decidido por el responsable el 04/11/2026): en su
/// pieza vigente `repeat_allele` del locus y en el evento de historial que la
/// coloca, procedencia `explicit` con el identificador del evento como
/// fuente, y el evento de historial con ese mismo identificador. Lo juzga
/// desde lo publicado, sin el productor: las filas `direct_event` de la tabla
/// de alelos y de `repeat_loci` de la efectiva, los cambios de base de
/// `direct_events` de la efectiva (individuo y copia de cada uno) y las copias
/// de `outputs/truth.jsonl`. Una copia contada en una fila `direct_event` con
/// procedencia `random` —la del azar del locus— se rechaza.
fn validate_direct_event_provenance(
    root: &Path,
    effective: &serde_json::Map<String, Value>,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    // (locus, identificadores de la fila).
    let mut rows: Vec<(String, String)> = Vec::new();
    if let Ok(table) = fs::read_to_string(root.join(REPEAT_ALLELES_TSV_PATH)) {
        for line in table.lines().skip(1) {
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.get(3) == Some(&"direct_event")
                && let Some(ids) = fields.get(13)
            {
                rows.push((fields[0].to_owned(), (*ids).to_owned()));
            }
        }
    }
    for locus in effective
        .get("repeat_loci")
        .and_then(Value::as_array)
        .map_or(&[][..], Vec::as_slice)
    {
        let id = locus.get("id").and_then(Value::as_str).unwrap_or_default();
        for allele in locus
            .get("alleles")
            .and_then(Value::as_array)
            .map_or(&[][..], Vec::as_slice)
        {
            if allele.get("origin").and_then(Value::as_str) == Some("direct_event") {
                let ids = allele
                    .get("variant_id")
                    .and_then(Value::as_str)
                    .unwrap_or_default();
                rows.push((id.to_owned(), ids.to_owned()));
            }
        }
    }
    if rows.is_empty() {
        return Ok(());
    }
    let events = effective
        .get("direct_events")
        .and_then(Value::as_array)
        .map_or(&[][..], Vec::as_slice);
    let truth_path = root.join("outputs/truth.jsonl");
    let truth = fs::read_to_string(&truth_path)
        .map_err(|error| io_error(&truth_path, "read_truth", error))?;
    let mut copies = BTreeMap::<(String, String, u64), Value>::new();
    for line in truth.lines() {
        let record: Value = serde_json::from_str(line)
            .map_err(|error| effective_error(&truth_path, format!("verdad no legible: {error}")))?;
        if record.get("record_type").and_then(Value::as_str) != Some("haplotype_copy") {
            continue;
        }
        let identity = &record["identity"];
        if let (Some(individual), Some(sequence), Some(copy)) = (
            identity.get("individual_id").and_then(Value::as_str),
            identity.get("sequence_id").and_then(Value::as_str),
            identity.get("copy_index").and_then(Value::as_u64),
        ) {
            copies.insert((individual.to_owned(), sequence.to_owned(), copy), record);
        }
    }
    let explicit = |provenance: &Value, event_id: &str| {
        provenance.get("kind").and_then(Value::as_str) == Some("explicit")
            && provenance
                .get("source")
                .and_then(|source| source.get("source_id"))
                .and_then(Value::as_str)
                == Some(event_id)
    };
    for (locus_id, ids) in rows {
        for event_id in ids.split(',') {
            let event = events.iter().find(|event| {
                event.get("kind").and_then(Value::as_str) == Some("snp")
                    && event.get("event_id").and_then(Value::as_str) == Some(event_id)
            });
            let Some((individual, sequence, phase)) = event.and_then(|event| {
                Some((
                    event.get("individual_id")?.as_str()?,
                    event.get("contig")?.as_str()?,
                    event.get("phase")?.as_u64()?,
                ))
            }) else {
                return Err(effective_error(
                    effective_path,
                    format!(
                        "{locus_id}: el alelo direct_event nombra {event_id}, que no es un cambio \
                         de base escrito a mano de la efectiva"
                    ),
                ));
            };
            let record = copies.get(&(individual.to_owned(), sequence.to_owned(), phase));
            let piece = record.and_then(|record| {
                record["current_pieces"].as_array()?.iter().find(|piece| {
                    piece.get("kind").and_then(Value::as_str) == Some("repeat_allele")
                        && piece.get("locus_id").and_then(Value::as_str) == Some(locus_id.as_str())
                })
            });
            let history = record.and_then(|record| {
                record["history"].as_array()?.iter().find(|event| {
                    event.get("kind").and_then(Value::as_str) == Some("repeat_allele")
                        && event.get("locus_id").and_then(Value::as_str) == Some(locus_id.as_str())
                })
            });
            let attributed = piece.is_some_and(|piece| explicit(&piece["provenance"], event_id))
                && history.is_some_and(|event| {
                    explicit(&event["provenance"], event_id)
                        && event.get("event_id").and_then(Value::as_str) == Some(event_id)
                });
            if !attributed {
                return Err(effective_error(
                    &truth_path,
                    format!(
                        "{locus_id}: la copia {phase} de {individual}, contada en la fila \
                         direct_event de {event_id}, no atribuye en la verdad su alelo al evento \
                         escrito a mano (procedencia explicit con ese evento como fuente)"
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// **La tabla de alelos de los detectados es la que resuelve el TOML copiado,
/// completada con lo medido** (REQ-VAL-62, entrega 4 bis).
///
/// Lo mismo que [`validate_published_repeat_loci`] hace con los declarados,
/// sobre la tabla: las copias realizadas de cada alelo tienen que ser las que
/// la verdad lleva (sumando los alelos que la verdad no distingue), y con esas
/// copias y las bases de tracto del VCF **recontadas** —no las publicadas— el
/// productor rehace la tabla desde la configuración reconstruida del TOML, que
/// tiene que coincidir byte a byte. Así quedan atadas las columnas que salen
/// del TOML (secuencias, frecuencias declaradas y efectivas, pasos, cota de la
/// verdad), las que se derivan de las copias (la frecuencia realizada) y las
/// medidas (las bases del VCF).
///
/// Llama al productor a propósito, como la reconstrucción del catálogo: la
/// independencia la pone [`validate_published_detected_fans`], que va antes.
fn validate_published_repeat_alleles(
    root: &Path,
    physical_config: &EffectiveConfig,
    reference: &Reference,
    truth_tally: &TruthRepeatTally,
    measured: &RealizedTractOutput,
) -> Result<(), Diagnostic> {
    if physical_config.repeat_detection().is_none() {
        return Ok(());
    }
    let path = root.join(REPEAT_ALLELES_TSV_PATH);
    // El juez del catálogo ya leyó la tabla y comprobó su huella y su forma.
    let published =
        fs::read(&path).map_err(|error| io_error(&path, "read_repeat_alleles", error))?;
    let rows = crate::repeat_catalog_validation::parse_alleles_table(&published)?;
    let copies = rows
        .iter()
        .map(|row| ((row.locus_id, row.allele_index), row.realized_copies))
        .collect::<BTreeMap<_, _>>();
    let copies_of = |locus: &str, index: usize| copies.get(&(locus, index as u64)).copied();
    for locus in detected_repeat_loci(physical_config) {
        if !realized_copies_match_truth(
            locus,
            reference,
            |index| copies_of(locus.id(), index),
            truth_tally,
        ) {
            return Err(effective_error_for_schema(
                &path,
                REPEAT_ALLELES_SCHEMA,
                format!(
                    "las copias realizadas de los alelos de {} no son las que la verdad lleva",
                    locus.id()
                ),
            ));
        }
    }
    let expected = repeat_alleles_tsv_bytes_with(
        physical_config,
        |locus, index| copies_of(locus, index).unwrap_or(0),
        measured,
    )?;
    if expected != published {
        return Err(effective_error_for_schema(
            &path,
            REPEAT_ALLELES_SCHEMA,
            "la tabla de alelos publicada no es la que el TOML, la referencia, la matriz y lo \
             medido producen",
        ));
    }
    Ok(())
}

/// Si las copias realizadas que se publican de los alelos de `locus`
/// —`copies(índice)`— son las que **la verdad** lleva, sumando los alelos que
/// la verdad no distingue (mismas bases y mismos bloques; ver
/// [`truth_repeat_tally`]).
fn realized_copies_match_truth(
    locus: &crate::application::EffectiveRepeatLocus,
    reference: &Reference,
    copies: impl Fn(usize) -> Option<u64>,
    truth_tally: &TruthRepeatTally,
) -> bool {
    // Sin copias no hay bases que leer: una referencia leída sin bases solo
    // ocurre sin poblaciones, y entonces la verdad no lleva copias y el
    // recuento esperado es vacío sea cual sea la clave de cada alelo.
    let reference_tract = crate::repeat_genotypes::reference_tract(reference, locus).ok();
    let mut claimed = BTreeMap::<TruthTractKey, Option<u64>>::new();
    for (index, allele) in locus.alleles().iter().enumerate() {
        let tract = allele.tract();
        let key = (reference_tract.as_deref() != Some(tract.bases())).then(|| {
            (
                String::from_utf8_lossy(tract.bases()).into_owned(),
                tract
                    .blocks()
                    .iter()
                    .map(|block| crate::truth_schema::TruthRepeatBlock {
                        motif: block.motif().as_text(),
                        bases: block.length(),
                    })
                    .collect(),
            )
        });
        let total = claimed.entry(key).or_insert(Some(0));
        *total = total
            .zip(copies(index))
            .and_then(|(sum, copies)| sum.checked_add(copies));
    }
    claimed.retain(|_, copies| *copies != Some(0));
    let observed = truth_tally
        .get(locus.id())
        .into_iter()
        .flatten()
        .map(|(key, copies)| (key.clone(), Some(*copies)))
        .collect::<BTreeMap<_, _>>();
    claimed == observed
}

/// **Las cifras de tracto publicadas son las que resuelve el TOML copiado,
/// completadas con lo medido** (DT-052).
///
/// [`judge_tract_output_accounting`] ata el manifiesto y la configuración
/// efectiva entre sí y con lo que recuenta sobre los bytes, pero **no al
/// TOML**: una cota de la verdad inflada a la vez en los dos documentos, una
/// cota por locus o el tope declarado cambiados pasaban. Aquí se rehacen las
/// dos secciones con las funciones del productor, desde la configuración
/// reconstruida del TOML y las cifras **recontadas** (no las publicadas), y se
/// exige que coincidan exactamente:
///
/// 1. en el manifiesto general, la contabilidad de tracto entera: la cota de la
///    verdad sale del TOML; la parte VCF de la cota y las bases realizadas, de
///    lo recontado; los totales, de sumarlas;
/// 2. en la configuración efectiva, `repeat_output_budget` entero: la cota de
///    la verdad, la de cada locus, el tope declarado y las copias por copia de
///    haplotipo salen del TOML, y la parte VCF —en total y por locus— es lo que
///    el VCF publicado lleva, porque se mide al publicar (DTC-097).
///
/// El manifiesto va primero: si solo él está alterado, la comparación entre
/// los dos documentos de [`judge_tract_output_accounting`] ya lo rechazó, de
/// modo que aquí solo llega una alteración **coherente** en los dos, y el
/// motivo nombra el documento que se lee primero.
fn validate_published_tract_bounds(
    effective: &serde_json::Map<String, Value>,
    manifest_bytes: &[u8],
    physical_config: &EffectiveConfig,
    measured: &RealizedTractOutput,
    effective_path: &Path,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    // El manifiesto ya lo leyeron, como JSON, los jueces de antes; si no se
    // pudiera leer, la sección ausente no coincidiría con la esperada.
    let manifest: Value = serde_json::from_slice(manifest_bytes).unwrap_or(Value::Null);
    let tract_output =
        |section: Option<&Value>| section.and_then(|section| section.get("tract_output").cloned());
    let expected = repeat_loci_manifest_json(physical_config, &[], measured)?;
    if tract_output(manifest.get("repeat_loci")) != tract_output(expected.as_ref()) {
        return Err(repeat_section_error(
            manifest_path,
            "la contabilidad de tracto del manifiesto no es la que resuelven el TOML y lo medido",
        ));
    }
    if physical_config.document_version() == DeclaredDocumentVersion::V4 {
        let mut expected =
            json!({"repeat_output_budget": repeat_output_budget_json(physical_config)});
        publish_measured_vcf_tract_bases(&mut expected, measured);
        if effective.get("repeat_output_budget") != expected.get("repeat_output_budget") {
            return Err(effective_error(
                effective_path,
                "la cota de bases de tracto efectiva no es la que resuelven el TOML y lo que el VCF lleva",
            ));
        }
    }
    Ok(())
}

/// **La verdad y el VCF son de esta ejecución** (DT-054).
///
/// Los dos llevan en su cabecera el `execution_id` de la ejecución que los
/// produjo: la verdad en `execution_id`, el VCF en la línea
/// `##gps_execution_id=`. El juez ata el del manifiesto general a la semilla y
/// a los bytes del TOML copiado, pero hasta el 11/10/2026 nadie comparaba con él
/// los de esas cabeceras: un TOML copiado cambiado de forma coherente —su
/// huella, el tope de la efectiva y el `execution_id` del manifiesto rehechos—
/// pasaba con una verdad cuya cabecera seguía siendo la de la ejecución
/// original. El manifiesto de evento no publica `execution_id`.
fn validate_published_execution_ids(
    root: &Path,
    artifacts: &[ArtifactRecord],
    manifest_bytes: &[u8],
    truth_execution_id: Option<&str>,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    // El manifiesto ya lo leyeron, como JSON, los jueces de antes, y el
    // `execution_id` que se compara es el que ya se ató al TOML.
    let manifest: Value = serde_json::from_slice(manifest_bytes).unwrap_or(Value::Null);
    let expected = manifest.get("execution_id").and_then(Value::as_str);
    if truth_execution_id.is_some() && truth_execution_id != expected {
        return Err(manifest_error(
            manifest_path,
            "la cabecera de la verdad publicada no lleva el execution_id del manifiesto general",
        ));
    }
    let Some(vcf) = artifacts
        .iter()
        .find(|artifact| artifact.id == crate::vcf_publication::VCF_ARTIFACT_ID)
    else {
        return Ok(());
    };
    // Solo la cabecera: se deja de leer en la primera línea que no es de
    // metadatos.
    let prefix = format!("##{}=", crate::vcf_contract::VCF_EXECUTION_META_KEY);
    let mut published = None;
    for line in published_vcf_lines(&root.join(&vcf.path))? {
        let line = line?;
        if !line.starts_with("##") {
            break;
        }
        if let Some(value) = line.strip_prefix(&prefix) {
            published = Some(value.to_owned());
            break;
        }
    }
    if published.as_deref() != expected {
        return Err(manifest_error(
            manifest_path,
            "la cabecera del VCF publicado no lleva el execution_id del manifiesto general",
        ));
    }
    Ok(())
}

/// **El juez completo de la verdad sobre los bytes publicados** (DT-020 y
/// DT-021), con la matriz publicada y la población de cada individuo según la
/// configuración efectiva: cada caso contra las copias que reconstruye por su
/// cuenta, y el conjunto de casos, todo-REF incluidos.
///
/// La publicación de la verdad ya juzgó el documento en memoria; esto juzga
/// lo que quedó escrito en el paquete, que es lo que leerá quien lo use. Hasta
/// el 3 de octubre de 2026 este juez solo miraba la cabecera de la verdad.
fn validate_physical_truth(
    root: &Path,
    artifacts: &[ArtifactRecord],
    physical_config: &EffectiveConfig,
    reference: &Reference,
    matrix: Option<&PreparedPopulationSnvs>,
    effective_path: &Path,
) -> Result<(TruthRepeatTally, Option<String>), Diagnostic> {
    // **Sin poblaciones iniciales** la verdad no lleva copias ni casos, pero su
    // cabecera sigue siendo contrato (DT-027): el lector de la verdad la
    // juzga siempre. El juez semántico completo, que solo añade algo con
    // copias y casos, corre cuando hay poblaciones. La huella del contenido de
    // la referencia la compara `validate_published_reference_names`, también
    // sin bases.
    let Some(truth) = artifacts
        .iter()
        .find(|artifact| artifact.id == "truth-jsonl")
    else {
        return Ok((TruthRepeatTally::new(), None));
    };
    let judge_semantics = !physical_config.initial_populations().is_empty();
    let populations = physical_config
        .initial_populations()
        .iter()
        .flat_map(|population| {
            population
                .individual_ids()
                .iter()
                .map(move |individual| (individual.as_str(), population.population_id().as_str()))
        });
    let case_loci = match matrix {
        Some(matrix) => crate::truth_validation::MatrixCaseLoci::from_matrix(matrix, populations),
        None => crate::truth_validation::MatrixCaseLoci::from_populations(populations),
    };
    let path = root.join(&truth.path);
    let document = std::fs::File::open(&path)
        .map_err(|error| format!("{error}"))
        .and_then(|file| {
            crate::truth_validation::read_truth_jsonl(&mut std::io::BufReader::new(file))
                .and_then(|document| {
                    if judge_semantics {
                        crate::truth_validation::validate_published_truth(
                            &document, reference, &case_loci,
                        )?;
                    }
                    Ok(document)
                })
                .map_err(|error| format!("{error:?}"))
        })
        .map_err(|detail| {
            effective_error(
                effective_path,
                format!("la verdad publicada no supera el juez de la verdad: {detail}"),
            )
        })?;
    // **Qué copias hay.** El juez de la verdad recorre los individuos y las
    // copias que el documento trae; al proyectar, el contraste con lo simulado
    // exige además que estén todas, pero aquí no hay estado simulado. Las
    // copias tienen que ser exactamente cada individuo de la configuración
    // efectiva, por cada secuencia de la referencia, por cada copia de la
    // ploidía de su población.
    let expected = physical_config
        .initial_populations()
        .iter()
        .flat_map(|population| {
            population
                .individual_ids()
                .iter()
                .flat_map(move |individual| {
                    reference.sequences().iter().flat_map(move |sequence| {
                        (0..population.ploidy().copy_count()).map(move |copy_index| {
                            crate::truth_schema::CopyIdentity {
                                reference_id: reference.id().as_str().to_owned(),
                                individual_id: individual.as_str().to_owned(),
                                sequence_id: sequence.id().as_str().to_owned(),
                                copy_index,
                            }
                        })
                    })
                })
        })
        .collect::<std::collections::BTreeSet<_>>();
    let published = document
        .records
        .iter()
        .filter_map(|record| match record {
            crate::truth_schema::TruthRecord::HaplotypeCopy(copy) => Some(&copy.identity),
            crate::truth_schema::TruthRecord::Genotype(_) => None,
        })
        .collect::<std::collections::BTreeSet<_>>();
    if let Some(missing) = expected
        .iter()
        .find(|identity| !published.contains(identity))
    {
        return Err(effective_error(
            effective_path,
            format!("a la verdad publicada le falta una copia de la simulación: {missing:?}"),
        ));
    }
    if let Some(extra) = published
        .iter()
        .find(|identity| !expected.contains(**identity))
    {
        return Err(effective_error(
            effective_path,
            format!("la verdad publicada trae una copia que la simulación no tiene: {extra:?}"),
        ));
    }
    // Con el recuento, el `execution_id` de la cabecera, que el juez completo
    // compara con el del manifiesto general (DT-054).
    Ok((
        truth_repeat_tally(&document, physical_config),
        Some(document.header.execution_id.clone()),
    ))
}

/// El tracto que una copia lleva en un locus, tal como la verdad lo publica:
/// sus bases y sus bloques, o `None` para el alelo de referencia, que la verdad
/// publica sin estructura en bloques ([`crate::truth_schema::TruthAllele`]).
type TruthTractKey = Option<(String, Vec<crate::truth_schema::TruthRepeatBlock>)>;

/// Por locus, cuántas copias de la verdad llevan cada tracto.
type TruthRepeatTally = BTreeMap<String, BTreeMap<TruthTractKey, u64>>;

/// Cuenta, **desde la verdad ya juzgada**, cuántas copias llevan cada tracto en
/// cada locus (DT-051).
///
/// Lee los casos genotípicos de repetición: cada uno nombra el locus por su
/// intervalo y, por portadora, el alelo del caso que lleva. Una copia que no
/// aparece en ningún caso del locus lleva el tracto de la referencia: el
/// productor no aplica nada cuando el alelo sorteado es byte a byte ese tracto
/// (`apply_repeat_alleles`), y entonces no hay variante ni caso. Las copias son
/// las de la verdad, que `validate_physical_truth` acaba de exigir que sean
/// exactamente las de la simulación.
///
/// Lo que la verdad no lleva es **qué índice** de la lista de alelos le tocó a
/// cada copia: dos alelos con las mismas bases y los mismos bloques son, en la
/// verdad, el mismo. Por eso el recuento es por tracto y no por índice, y la
/// comparación con el manifiesto suma los alelos indistinguibles.
fn truth_repeat_tally(
    document: &crate::truth_schema::TruthDocument,
    config: &EffectiveConfig,
) -> TruthRepeatTally {
    use crate::truth_schema::{TruthAllele, TruthRecord};
    // Cada locus por su intervalo entero, el **primero** en el orden de la
    // configuración si dos compartieran intervalo, como al buscarlo recorriendo
    // la lista; y las copias de la verdad por secuencia. Antes, casos × loci y
    // loci × registros (F6.4.a.8d).
    let mut by_interval = BTreeMap::<(&str, u64, u64), _>::new();
    for locus in config.repeat_loci() {
        let interval = locus.declaration().interval();
        by_interval
            .entry((
                interval.sequence_id().as_str(),
                interval.start(),
                interval.end(),
            ))
            .or_insert(locus);
    }
    let mut copies_by_sequence = BTreeMap::<&str, Vec<_>>::new();
    for record in &document.records {
        if let TruthRecord::HaplotypeCopy(copy) = record {
            copies_by_sequence
                .entry(copy.identity.sequence_id.as_str())
                .or_default()
                .push(&copy.identity);
        }
    }
    let mut carried = BTreeMap::new();
    for record in &document.records {
        let TruthRecord::Genotype(genotype) = record else {
            continue;
        };
        // El caso se reconoce por el intervalo **entero** del locus. No hace
        // falta mirar además su clase: un SNV o un indel no pueden invadir un
        // locus (S-32), así que solo un caso de repetición tiene exactamente
        // ese intervalo. Pero **sí pueden compartir un extremo**: una inserción
        // directa en el borde publica un caso de intervalo vacío. Si es en el
        // borde derecho, `[final, final)` comparte el final con el locus y va
        // después del caso de repetición: sin el inicio se tomaría por el del
        // locus y sobrescribiría sus portadoras (lo cazan varias pruebas de
        // `tests/vcf_overlap_fusion.rs`). En el borde izquierdo, `[inicio,
        // inicio)` comparte el inicio; quitar el final hoy no se nota solo
        // porque la verdad ordena esa inserción **antes** del caso del locus y
        // este la sobrescribe. Es frágil: si cambiara ese orden, el final haría
        // falta igual que el inicio.
        let Some(locus) = by_interval.get(&(
            genotype.locus.sequence_id.as_str(),
            genotype.locus.start,
            genotype.locus.end,
        )) else {
            continue;
        };
        for carrier in &genotype.carriers {
            // El contrato de la verdad ya exige que el índice exista y que un
            // caso de repetición solo lleve la referencia y alelos de
            // repetición; lo que no es un alelo de repetición es la referencia.
            let key: TruthTractKey = match genotype.alleles.get(carrier.allele_index) {
                Some(TruthAllele::Repeat { bases, blocks, .. }) => {
                    Some((bases.clone(), blocks.clone()))
                }
                _ => None,
            };
            carried.insert((locus.id(), &carrier.copy), key);
        }
    }
    config
        .repeat_loci()
        .iter()
        .map(|locus| {
            let sequence = locus.declaration().interval().sequence_id().as_str();
            let mut tally = BTreeMap::<TruthTractKey, u64>::new();
            for identity in copies_by_sequence.get(sequence).into_iter().flatten() {
                let key = carried.get(&(locus.id(), *identity)).cloned().flatten();
                *tally.entry(key).or_default() += 1;
            }
            (locus.id().to_owned(), tally)
        })
        .collect()
}

fn read_verified_artifact_bytes(
    path: &Path,
    artifact: &ArtifactRecord,
    effective_path: &Path,
) -> Result<Vec<u8>, Diagnostic> {
    let bytes = fs::read(path).map_err(|error| io_error(path, "read_population_snvs", error))?;
    let observed = identify_file(path, Path::new(&artifact.path))?;
    if observed.size_bytes() != artifact.size_bytes || observed.digest() != artifact.digest {
        return Err(effective_error(
            effective_path,
            format!(
                "artefacto SNV físico {} no coincide con su SHA-256",
                artifact.id
            ),
        ));
    }
    Ok(bytes)
}

fn validate_physical_vcf_output(
    root: &Path,
    effective: &EffectiveConfig,
    manifest_bytes: &[u8],
    artifacts: &[ArtifactRecord],
    reference: &Reference,
    effective_path: &Path,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    // **Inalcanzables todas las guardas de esta función que miran el manifiesto**: su lectura, su raíz, su versión,
    // que `vcf_outputs` coincida con la activación efectiva, que el catálogo lleve exactamente los artefactos
    // esperados y que el artefacto esperado exista. `parse_general_manifest_bytes` (versión, forma y catálogo) y
    // `validate_effective_vcf_against_manifest` (la activación, el modo y el índice) corren antes y las exigen con
    // el mismo criterio. Lo que sí alcanza un paquete alterado es la identidad de cada artefacto VCF **y la ruta
    // canónica del catálogo**: el lector del manifiesto no la exige y la identidad se comprueba sobre la ruta
    // canónica, no sobre la del catálogo, de modo que un catálogo que enlace el VCF (o su índice) a otro fichero
    // solo lo rechaza esa mitad (`the_physical_resources_are_rebuilt_and_their_identity_is_kept`). La mitad de
    // la clase, en cambio, sí es inalcanzable: el lector exige la clase de cada enlace.
    // Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let manifest: Value = serde_json::from_slice(manifest_bytes)
        .map_err(|error| manifest_error(manifest_path, format!("JSON no legible: {error}")))?;
    let manifest = manifest
        .as_object()
        .ok_or_else(|| manifest_error(manifest_path, "la raíz no es un objeto"))?;
    if !is_supported_general_manifest_version(
        manifest.get("schema_version").and_then(Value::as_str),
    ) {
        return Err(effective_error(
            effective_path,
            "el manifiesto no usa la versión general vigente",
        ));
    }
    let outputs = required_array(manifest, "vcf_outputs", manifest_path)?;
    let expected = match effective.vcf_output() {
        None => Vec::new(),
        Some(VcfOutputMode::Text) => {
            vec![(VCF_ARTIFACT_ID, VCF_ARTIFACT_KIND, VCF_TEXT_ARTIFACT_PATH)]
        }
        Some(VcfOutputMode::Bgzf) => {
            let index = if reference
                .sequences()
                .iter()
                .all(|sequence| sequence.length() < TBI_MAXIMUM_POSITION_EXCLUSIVE)
            {
                ("vcf_tbi_index", VCF_TBI_ARTIFACT_PATH)
            } else {
                ("vcf_csi_index", VCF_CSI_ARTIFACT_PATH)
            };
            vec![
                (VCF_ARTIFACT_ID, VCF_ARTIFACT_KIND, VCF_BGZF_ARTIFACT_PATH),
                (VCF_INDEX_ARTIFACT_ID, index.0, index.1),
            ]
        }
    };
    if (effective.vcf_output().is_none() && !outputs.is_empty())
        || (effective.vcf_output().is_some() && outputs.len() != 1)
    {
        return Err(effective_error(
            effective_path,
            "vcf_outputs no coincide con la activación efectiva",
        ));
    }
    let actual = artifacts
        .iter()
        .filter(|artifact| {
            matches!(
                artifact.kind.as_str(),
                "truth_vcf" | "vcf_tbi_index" | "vcf_csi_index"
            )
        })
        .collect::<Vec<_>>();
    if actual.len() != expected.len() {
        return Err(effective_error(
            effective_path,
            "el catálogo físico VCF no contiene exactamente los artefactos esperados",
        ));
    }
    for (id, kind, relative_path) in expected {
        let artifact = artifacts
            .iter()
            .find(|artifact| artifact.id == id)
            .ok_or_else(|| {
                effective_error(
                    effective_path,
                    format!("falta el artefacto VCF esperado {id}"),
                )
            })?;
        if artifact.kind != kind || artifact.path != relative_path {
            return Err(effective_error(
                effective_path,
                format!("el artefacto {id} no tiene clase o ruta VCF canónica"),
            ));
        }
        let physical_path = root.join(relative_path);
        let identity = identify_file(&physical_path, Path::new(relative_path))?;
        if identity.size_bytes() != artifact.size_bytes || identity.digest() != artifact.digest {
            return Err(artifact_identity_error()
                .with("path", physical_path.display().to_string())
                .with("artifact_id", id));
        }
    }
    Ok(())
}

fn validate_effective_targets_against_configuration(
    root: &Path,
    effective: &serde_json::Map<String, Value>,
    artifact_paths: &BTreeMap<&str, &str>,
    manifest_path: &Path,
    manifest_bytes: &[u8],
    effective_path: &Path,
) -> Result<EffectiveConfig, Diagnostic> {
    // Inalcanzable: el juez completo ya leyó este manifiesto en `validate_effective_config_against_manifest_bytes`
    // y en `parse_general_manifest_bytes`.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    let manifest: Value = serde_json::from_slice(manifest_bytes)
        .map_err(|error| manifest_error(manifest_path, format!("JSON no legible: {error}")))?;
    // Inalcanzables, esta y la del TOML físico ausente: `validate_configuration_input` (en el lector del
    // manifiesto) exige un `artifact_id` de texto que el catálogo tenga con la clase `config_general_toml`, y
    // `validate_effective_config_v3_against_manifest_bytes` exige que `configuration_input` sea un objeto.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    let configuration_id = manifest["configuration_input"]["artifact_id"]
        .as_str()
        .ok_or_else(|| effective_error(effective_path, "configuration_input no enlaza TOML"))?;
    let relative = artifact_paths.get(configuration_id).ok_or_else(|| {
        effective_error(
            effective_path,
            format!("TOML físico ausente: {configuration_id}"),
        )
    })?;
    let configuration_path = root.join(relative);
    let bytes = std::fs::read(&configuration_path)
        .map_err(|error| io_error(&configuration_path, "read_configuration", error))?;
    // Inalcanzable: `configuration_digest` solo falla si el tamaño de los bytes no cabe en un u64 (más de 2^64
    // bytes), cosa que un fichero leído en memoria no puede cumplir.
    let digest = configuration_digest(&bytes)
        .map_err(|error| physical_error(effective_path, "configuration_digest", &error))?;
    // Inalcanzable: `validate_configuration_input` exige un `original_path` de texto no vacío.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    let original_configuration_path = manifest["configuration_input"]["original_path"]
        .as_str()
        .ok_or_else(|| effective_error(effective_path, "configuration_input sin procedencia"))?;
    let admitted = admit_toml_header(
        Path::new(original_configuration_path),
        bytes,
        ExpectedConfigKind::General,
    )
    .map_err(|error| physical_error(effective_path, "admit_configuration", &error))?;
    let declared = parse_declared_config(admitted)
        .map_err(|error| physical_error(effective_path, "parse_configuration", &error))?;
    let seed = effective_object(effective, "seed", effective_path)?;
    // Inalcanzable: `validate_effective_seed` (config v3) exige ya una raíz de 64 hexadecimales en minúscula,
    // que es lo que `RootSeed::parse` admite.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    let root_seed = RootSeed::parse(
        "effective-config.seed.root",
        effective_non_empty_text(seed, "root", effective_path)?,
    )
    .map_err(|error| physical_error(effective_path, "root_seed", &error))?;
    let mut entropy = ReplayEntropy(root_seed);
    let expected = build_effective_config_with_entropy(&declared, &mut entropy)
        .map_err(|error| physical_error(effective_path, "rebuild_effective_config", &error))?;
    // Inalcanzable: `derive_execution_id` usa un registro de identidades recién creado, un solo identificador
    // y un resumen de longitud fija; solo fallaría por un componente de más de 4 GiB o por una colisión en un
    // registro vacío.
    let expected_execution = derive_execution_id(root_seed, &digest)
        .map_err(|error| physical_error(effective_path, "derive_execution_id", &error))?;
    if manifest.get("execution_id").and_then(Value::as_str) != Some(expected_execution.as_str()) {
        return Err(effective_error(
            effective_path,
            "execution_id no coincide con la semilla y los bytes TOML",
        ));
    }

    // Esta comparación de la raíz es la única defensa frente a una raíz falsificada con el
    // `execution_id` rehecho (la derivación es pública): si el TOML declara la semilla, la
    // reconstrucción usa la del TOML. Probada con motivo exacto.
    if seed.get("root").and_then(Value::as_str)
        != Some(expected.reproducibility().root_seed().to_hex().as_str())
        || seed.get("origin").and_then(Value::as_str)
            != Some(expected.reproducibility().seed_origin().as_str())
    {
        return Err(effective_error(
            effective_path,
            "la semilla efectiva no coincide con la declaración TOML",
        ));
    }

    if effective.get("ploidy").and_then(Value::as_u64)
        != Some(u64::from(expected.ploidy().copy_count()))
    {
        return Err(effective_error(
            effective_path,
            "la ploidía efectiva no coincide con la declaración TOML",
        ));
    }
    if effective.get("initial_populations") != Some(&effective_initial_populations_json(&expected))
    {
        return Err(effective_error(
            effective_path,
            "las cohortes iniciales efectivas no coinciden exactamente con el TOML",
        ));
    }
    let normalization = effective_object(effective, "normalization", effective_path)?;
    if normalization
        .get("tolerance")
        .and_then(Value::as_f64)
        .map(f64::to_bits)
        != Some(expected.normalization().tolerance().to_bits())
    {
        return Err(effective_error(
            effective_path,
            "la tolerancia efectiva no coincide con la declaración TOML",
        ));
    }

    let reference = effective_object(effective, "reference", effective_path)?;
    let expected_source = match expected.reference_source() {
        EffectiveReferenceSource::Simulated => "simulated",
        EffectiveReferenceSource::Supplied { .. } => "supplied",
    };
    if effective_non_empty_text(reference, "id", effective_path)? != expected.reference_id()
        || reference.get("source").and_then(Value::as_str) != Some(expected_source)
        || reference.get("total_genome_size").and_then(Value::as_u64)
            != Some(expected.total_genome_size())
    {
        return Err(effective_error(
            effective_path,
            "la referencia efectiva no coincide con la declaración TOML",
        ));
    }
    let expected_original_path = match expected.reference_source() {
        EffectiveReferenceSource::Simulated => Value::Null,
        EffectiveReferenceSource::Supplied { original_path } => {
            Value::String(original_path.to_string_lossy().into_owned())
        }
    };
    if reference.get("original_fasta_path") != Some(&expected_original_path) {
        return Err(effective_error(
            effective_path,
            "la procedencia FASTA efectiva no coincide con la declaración TOML",
        ));
    }
    let expected_canonical_format = match expected.reference_source() {
        EffectiveReferenceSource::Simulated => canonical_fasta_json(),
        EffectiveReferenceSource::Supplied { .. } => Value::Null,
    };
    // Inalcanzable: la comparación del origen de arriba ya rechazó cualquier efectiva cuyo origen no sea el del
    // TOML; con el mismo origen, `validate_effective_reference` (config v3) exige el formato canónico exacto
    // en una simulada y `null` en una suministrada, que es lo que se espera aquí.
    // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
    if reference.get("canonical_format") != Some(&expected_canonical_format) {
        return Err(effective_error(
            effective_path,
            "el formato FASTA efectivo no corresponde al origen declarado",
        ));
    }

    let expected_composition = expected.composition().map(|composition| {
        let values = composition.values();
        json!({"A": values[0], "C": values[1], "G": values[2], "T": values[3], "N": composition.unknown_base_fraction()})
    });
    if reference.get("composition") != Some(&expected_composition.unwrap_or(Value::Null)) {
        return Err(effective_error(
            effective_path,
            "la composición efectiva no coincide con la declaración TOML",
        ));
    }

    let effective_sequences = effective_array(reference, "sequences", effective_path)?;
    if effective_sequences.len() != expected.sequences().len() {
        return Err(effective_error(
            effective_path,
            "el número de secuencias efectivo no coincide con el TOML",
        ));
    }
    for (observed, expected) in effective_sequences.iter().zip(expected.sequences()) {
        // Inalcanzable: `validate_effective_reference` (config v3) exige que cada secuencia sea un objeto.
        // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
        let observed = observed
            .as_object()
            .ok_or_else(|| effective_error(effective_path, "una secuencia no es objeto"))?;
        if effective_non_empty_text(observed, "id", effective_path)? != expected.id()
            || observed.get("class").and_then(Value::as_str)
                != Some(sequence_class(expected.class()))
            || observed.get("length").and_then(Value::as_u64) != Some(expected.length())
        {
            return Err(effective_error(
                effective_path,
                "orden, ID, clase o longitud de secuencia no coincide con el TOML",
            ));
        }
    }

    let effective_reductions = effective_array(effective, "reduced_references", effective_path)?;
    if effective_reductions.len() != expected.reduced_references().len() {
        return Err(effective_error(
            effective_path,
            "las reducciones efectivas no coinciden con las declaradas en TOML",
        ));
    }
    for (expected, effective) in expected
        .reduced_references()
        .iter()
        .zip(effective_reductions)
    {
        // Inalcanzable: `validate_effective_reduction` (config v3) exige que cada reducción sea un objeto.
        // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
        let effective = effective
            .as_object()
            .ok_or_else(|| effective_error(effective_path, "una reducción no es objeto"))?;
        let target = effective_object(effective, "target", effective_path)?;
        let expected_declared = expected.target().declared_value();
        if effective_non_empty_text(effective, "id", effective_path)? != expected.id()
            || effective_non_empty_text(effective, "source_reference_id", effective_path)?
                != expected.source_reference_id()
            || effective.get("region_size_bases").and_then(Value::as_u64)
                != Some(expected.region_size_bases())
            || target.get("mode").and_then(Value::as_str) != Some(expected.target().mode())
            || target.get("declared").and_then(Value::as_str) != Some(expected_declared.as_str())
            || target.get("bases").and_then(Value::as_u64) != Some(expected.target_bases())
            || effective.get("selection_subseed").and_then(Value::as_str)
                != Some(expected.selection_subseed().to_hex().as_str())
        {
            return Err(effective_error(
                effective_path,
                format!(
                    "la reducción efectiva {} no coincide completamente con el TOML",
                    expected.id()
                ),
            ));
        }
    }
    // **Las regiones del generador de la matriz, traducidas aquí por cuenta
    // propia** (DTC-098). La resolución que se acaba de rehacer es la del
    // productor; si su traducción estuviera mal, compararla consigo misma no lo
    // vería. Por eso cada región del TOML se traduce con una suma escrita aquí,
    // desde los cambios que la configuración efectiva publica —que el juez de
    // la referencia final ata a los loci—, y se exige la misma región que la
    // resolución entregó al generador. Una región que un tracto partiría tiene
    // que haberse rechazado antes de publicar.
    if let (
        Some(changes),
        Some(crate::configuration::DeclaredPopulationSnvs::Generate { parameters }),
    ) = (
        effective
            .get("inserted_reference")
            .and_then(|inserted| inserted.get("insertions"))
            .and_then(Value::as_array),
        declared.population_snvs(),
    ) {
        let points = changes
            .iter()
            .filter_map(|change| {
                Some((
                    change.get("sequence_id")?.as_str()?,
                    change.get("insert_after")?.as_u64()?,
                    change.get("inserted_bases")?.as_u64()?,
                ))
            })
            .collect::<Vec<_>>();
        let translate = |contig: &str, position: u64| {
            position
                + points
                    .iter()
                    .filter(|(sequence, anchor, _)| *sequence == contig && *anchor < position)
                    .map(|(_, _, bases)| bases)
                    .sum::<u64>()
        };
        let translated = parameters
            .regions
            .iter()
            .map(|region| {
                let (contig, start, end) = (
                    region.contig.value().as_str(),
                    *region.start.value(),
                    *region.end.value(),
                );
                let split = points.iter().any(|(sequence, anchor, _)| {
                    *sequence == contig && start <= *anchor && *anchor < end
                });
                (!split).then(|| {
                    (
                        contig.to_owned(),
                        translate(contig, start),
                        translate(contig, end),
                    )
                })
            })
            .collect::<Option<Vec<_>>>();
        let resolved = match expected
            .population_snvs_generation()
            .map(|generation| &generation.spatial)
        {
            Some(crate::population_snvs::GeneratedSpatialMode::WeightedRegions {
                regions, ..
            }) => regions
                .iter()
                .map(|region| {
                    (
                        region.contig.clone(),
                        region.start_1based,
                        region.end_1based,
                    )
                })
                .collect::<Vec<_>>(),
            _ => Vec::new(),
        };
        if translated.as_ref() != Some(&resolved) {
            return Err(effective_error(
                effective_path,
                "las regiones del generador de la matriz no son la traducción al genoma final de las del TOML",
            ));
        }
    }
    // **La inserción publicada es la que el TOML declara** (DTC-098): la misma
    // referencia final, los mismos cambios y, en cada locus, lo mismo
    // declarado. La traducción de lo declarado al genoma final la juzga por su
    // cuenta `judge_inserted_reference`, sin pasar por esta resolución.
    // Inalcanzable la conversión de error de `insertion_changes_json`: el cierre solo corre cuando
    // `expected.tract_insertion()` existe, y esa función solo falla si no existe.
    let expected_inserted = expected
        .tract_insertion()
        .map(|plan| {
            Ok::<_, Diagnostic>((
                plan.derived_reference_id().to_owned(),
                insertion_changes_json(&expected)?,
            ))
        })
        .transpose()
        .map_err(|error| physical_error(effective_path, "insertion_changes", &error))?;
    let published_inserted = effective
        .get("inserted_reference")
        .and_then(Value::as_object)
        .map(|inserted| {
            (
                inserted
                    .get("id")
                    .and_then(Value::as_str)
                    .map(str::to_owned),
                inserted.get("insertions").cloned(),
            )
        });
    // **Lo declarado de cada locus**, que solo existe con inserción, como lista
    // ordenada y sin identificadores: con la detección el catálogo publicado
    // va ordenado por secuencia y por inicio, no en el orden del TOML
    // (DTC-103), y lleva además los detectados, que no declaran nada. Antes se
    // comparaba la lista en el orden del TOML, también sin identificadores;
    // qué locus lleva qué declaración, y cuántos loci hay, lo ata la
    // comparación exacta de los loci con lo que el TOML produce
    // (`validate_published_repeat_loci`). Así, quitarle el identificador o
    // cambiarle el origen a un locus se sigue rechazando en el juez que lo
    // lee, no aquí.
    let canonical = |declarations: Vec<Value>| {
        let mut texts = declarations
            .iter()
            .map(Value::to_string)
            .collect::<Vec<_>>();
        texts.sort_unstable();
        texts
    };
    let expected_declared = canonical(
        expected
            .repeat_loci()
            .iter()
            .filter_map(|locus| {
                locus.declared_position().map(|declared| match declared {
                    crate::application::DeclaredLocusPosition::Interval { start, end } => {
                        json!({"start": start, "end": end})
                    }
                    crate::application::DeclaredLocusPosition::InsertAfter(point) => {
                        json!({"insert_after": point})
                    }
                })
            })
            .collect(),
    );
    let published_declared = canonical(
        effective
            .get("repeat_loci")
            .and_then(Value::as_array)
            .map_or_else(Vec::new, |loci| {
                loci.iter()
                    .filter_map(|locus| locus.get("declared").cloned())
                    .collect()
            }),
    );
    if published_inserted != expected_inserted.map(|(id, changes)| (Some(id), Some(changes)))
        || (expected.document_version() == DeclaredDocumentVersion::V4
            && published_declared != expected_declared)
    {
        return Err(effective_error(
            effective_path,
            "la referencia final, sus cambios o lo declarado de cada locus no coinciden con el TOML",
        ));
    }
    let expected_direct_events = Value::Array(
        expected
            .direct_events()
            .iter()
            .map(direct_event_json)
            .collect(),
    );
    if effective.get("direct_events") != Some(&expected_direct_events) {
        return Err(effective_error(
            effective_path,
            "direct_events efectivo no coincide exactamente con el TOML resuelto",
        ));
    }
    // `technical_event` se compara más abajo, en el juez completo, contra la
    // configuración del **catálogo final** (`validate_published_technical_event_block`):
    // el tartamudeo depende de que el catálogo tenga algún locus, y eso solo
    // se sabe después de detectar y de retirar.
    let expected_vcf = effective_vcf_output_json(&expected);
    if effective.get("vcf_output") != Some(&expected_vcf) {
        return Err(effective_error(
            effective_path,
            "vcf_output efectivo no coincide exactamente con el TOML resuelto",
        ));
    }
    Ok(expected)
}

/// **El evento técnico de la efectiva es el que resuelve el TOML copiado
/// sobre el catálogo final**: con la sección de microsatélites, el
/// tartamudeo solo está activo si el catálogo final tiene algún locus, y el
/// clonal se desconecta si se queda vacío (`with_final_repeat_catalog`).
///
/// Hasta la entrega 4 bis esta comparación vivía en
/// `validate_effective_targets_against_configuration`, contra la
/// configuración recién leída del TOML, que todavía no ha detectado nada:
/// con solo loci detectados el plan del tartamudeo salía apagado en lo
/// esperado y la ejecución, que lo aplicó, moría en su propio juez (con
/// tartamudeo y sin ningún declarado; comprobado sobre `afda48b`). Y el
/// catálogo vacío se decidía mirando `repeat_loci` de la efectiva, que con
/// solo detectados está vacía desde la entrega 4 bis.
fn validate_published_technical_event_block(
    effective: &serde_json::Map<String, Value>,
    final_config: &EffectiveConfig,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    let expected = final_config
        .technical_event()
        .map(|event| technical_event_json(final_config, event));
    if effective.get("technical_event") != expected.as_ref() {
        return Err(effective_error(
            effective_path,
            "technical_event efectivo no coincide exactamente con el TOML resuelto",
        ));
    }
    Ok(())
}

struct ReplayEntropy(RootSeed);

impl EntropySource for ReplayEntropy {
    fn fill_root_seed(&mut self, destination: &mut [u8; 32]) -> Result<(), String> {
        destination.copy_from_slice(self.0.as_bytes());
        Ok(())
    }
}

struct EffectiveReductionLinks {
    id: String,
    source_reference_id: String,
    fasta_artifact_id: String,
    map_artifact_id: String,
    source_fasta_artifact_id: String,
}

/// Indica si el documento efectivo declara alguna salida que trabaje sobre las
/// bases de la referencia principal.
///
/// Una ejecución que solo deriva referencias reducidas no las necesita: el
/// catálogo basta para comprobar ficha y alfabeto, y los tramos se piden por
/// índice. Cualquier otra salida sí las recorre.
fn effective_needs_reference_bases(effective: &serde_json::Map<String, Value>) -> bool {
    // Las claves ausentes aparecen como `null` en el documento efectivo, así que
    // no basta con comprobar que existan.
    let declared = |key: &str| effective.get(key).is_some_and(|value| !value.is_null());
    let non_empty = |key: &str| {
        effective
            .get(key)
            .and_then(Value::as_array)
            .is_some_and(|values| !values.is_empty())
    };
    // Una referencia simulada se comprueba regenerándola desde la semilla y
    // comparándola base a base: sin bases, esa comparación no podría hacerse.
    let simulated = effective
        .get("reference")
        .and_then(Value::as_object)
        .and_then(|reference| reference.get("source"))
        .and_then(Value::as_str)
        == Some("simulated");
    // Con la sección de microsatélites, la reconstrucción detecta sobre la
    // referencia publicada: necesita sus bases.
    simulated
        || declared("repeat_detection")
        || declared("population_snvs")
        || declared("technical_event")
        || declared("vcf_output")
        || non_empty("initial_populations")
        || non_empty("direct_events")
        || non_empty("vcf_outputs")
}

fn read_physical_reference(
    root: &Path,
    reference: &serde_json::Map<String, Value>,
    artifact_paths: &BTreeMap<&str, &str>,
    effective_path: &Path,
    bases: CatalogBases,
) -> Result<Reference, Diagnostic> {
    let id = effective_non_empty_text(reference, "id", effective_path)?;
    let sequences = effective_array(reference, "sequences", effective_path)?;
    let artifact_id = effective_non_empty_text(reference, "fasta_artifact_id", effective_path)?;
    read_physical_sequence_catalog(
        root,
        id,
        artifact_id,
        sequences,
        "unknown_base_count",
        artifact_paths,
        effective_path,
        bases,
    )
}

/// Modo de lectura del catálogo físico.
///
/// La referencia de partida puede ser un genoma completo del que solo se
/// comprueban ficha y alfabeto; una referencia derivada, en cambio, se compara
/// base a base contra su reconstrucción y necesita cargarse.
#[derive(Clone, Copy, Eq, PartialEq)]
enum CatalogBases {
    Materialized,
    SummaryOnly,
}

#[allow(clippy::too_many_arguments)] // cada argumento es un hecho distinto del catálogo publicado.
fn read_physical_sequence_catalog(
    root: &Path,
    reference_id: &str,
    artifact_id: &str,
    sequences: &[Value],
    n_count_field: &str,
    artifact_paths: &BTreeMap<&str, &str>,
    effective_path: &Path,
    bases: CatalogBases,
) -> Result<Reference, Diagnostic> {
    // Inalcanzables, la forma de cada secuencia, el FASTA ausente del catálogo, la reconstrucción de la ficha
    // (`reference_from_summary`) y el recuento de bases desconocidas de abajo: `validate_effective_reference` y
    // `validate_effective_reduction` ya exigieron objetos y enteros, el manifiesto ya exigió que el FASTA esté en
    // el catálogo, y la ficha acaba de validarse contra estas mismas expectativas. Intento ejecutado:
    // `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let mut expectations = Vec::with_capacity(sequences.len());
    for sequence in sequences {
        let sequence = sequence
            .as_object()
            .ok_or_else(|| effective_error(effective_path, "una secuencia no es objeto"))?;
        expectations.push(SequenceExpectation {
            id: effective_non_empty_text(sequence, "id", effective_path)?,
            class: effective_sequence_class(sequence, effective_path)?,
            length: effective_positive_u64(sequence, "length", effective_path)?,
        });
    }
    let relative = artifact_paths.get(artifact_id).ok_or_else(|| {
        effective_error(
            effective_path,
            format!("FASTA físico ausente: {artifact_id}"),
        )
    })?;
    let path = root.join(relative);
    // Cuando solo se comprueban ficha y alfabeto basta validar sin conservar las
    // bases; quien las necesite las pide por índice. Una referencia que se
    // compara base a base sí se carga: es pequeña por construcción.
    let observed = match bases {
        CatalogBases::SummaryOnly => {
            let summary = validate_supplied_fasta_summary(&path, reference_id, &expectations)
                .map_err(|error| {
                    physical_error(effective_path, "validate_reference_fasta", &error)
                })?;
            reference_from_summary(
                &summary,
                reference_id,
                crate::reference::ReferenceOrigin::Supplied {
                    original_path: path.clone(),
                },
            )
            .map_err(|error| physical_error(effective_path, "validate_reference_fasta", &error))?
        }
        CatalogBases::Materialized => validate_supplied_fasta(&path, reference_id, &expectations)
            .map_err(|error| physical_error(effective_path, "validate_reference_fasta", &error))?
            .into_reference(),
    };
    for (declared, physical) in sequences.iter().zip(observed.sequences()) {
        let declared = declared
            .as_object()
            .ok_or_else(|| effective_error(effective_path, "una secuencia no es objeto"))?;
        let unknown = declared
            .get(n_count_field)
            .and_then(Value::as_u64)
            .ok_or_else(|| effective_error(effective_path, format!("{n_count_field} inválido")))?;
        if unknown != physical.unknown_base_count() {
            return Err(effective_error(
                effective_path,
                format!(
                    "{n_count_field} físico de {} no coincide",
                    physical.id().as_str()
                ),
            ));
        }
        if declared.get("header") != Some(&reversible_bytes_json(physical.header().raw_bytes()))
            || declared.get("description")
                != Some(&reversible_description_json(
                    physical.header().description(),
                ))
            || declared.get("alphabet_validation").and_then(Value::as_str)
                != Some(alphabet_validation(physical.alphabet_validation()))
        {
            return Err(effective_error(
                effective_path,
                format!(
                    "cabecera, descripción o validación de alfabeto física de {} no coincide",
                    physical.id().as_str()
                ),
            ));
        }
    }
    Ok(observed)
}

fn read_reference_with_expected(
    root: &Path,
    reference_id: &str,
    artifact_id: &str,
    declared_sequences: &[Value],
    expected: &[ReferenceSequence],
    artifact_paths: &BTreeMap<&str, &str>,
    effective_path: &Path,
) -> Result<Reference, Diagnostic> {
    let observed = read_physical_sequence_catalog(
        root,
        reference_id,
        artifact_id,
        declared_sequences,
        "n_count",
        artifact_paths,
        effective_path,
        CatalogBases::Materialized,
    )?;
    if observed.sequences().len() != expected.len() {
        return Err(effective_error(
            effective_path,
            "el catálogo físico derivado no coincide con el plan",
        ));
    }
    Ok(observed)
}

/// Un tracto de la referencia simulada tal y como lo publica la configuración
/// efectiva: secuencia, inicio en base cero y bases.
type PublishedTract<'a> = (&'a str, u64, Vec<u8>);

/// Los tractos de una referencia simulada tal y como los publica la
/// configuración efectiva: secuencia, inicio en base cero y bases.
///
/// Un locus de un motivo repite el motivo sobre el tramo, con la última copia
/// parcial si no es múltiplo; uno compuesto concatena cada bloque con su motivo
/// repetido tantas veces como diga `reference_units`, y la suma tiene que
/// cubrir el tramo exactamente.
///
/// **Cada rechazo llama a la constructora en su propia rama**, para que la
/// puerta de cobertura de los jueces los cuente uno a uno: con una sola
/// llamada compartida contaba nueve rechazos como uno y dos mutantes de esta
/// función sobrevivían a la batería entera. Las ramas que este juez puede
/// alcanzar desde un documento publicado las ejercita
/// `every_corruption_of_a_published_tract_is_rejected_by_its_own_branch`.
fn published_simulated_tracts<'a>(
    repeat_loci: Option<&'a Value>,
    physical: &Reference,
    effective_path: &Path,
) -> Result<Vec<PublishedTract<'a>>, Diagnostic> {
    let Some(loci) = repeat_loci else {
        return Ok(Vec::new());
    };
    // Un `repeat_loci` que no es una lista lo rechaza antes la comprobación de
    // que la configuración efectiva y el manifiesto registran los mismos loci
    // si el manifiesto los registra y la efectiva no tiene la sección de
    // microsatélites; sin loci en el manifiesto, o con la sección (entrega 4
    // bis: la efectiva puede no llevar ninguno), llega aquí, y lo ejercitan
    // `tests/results_manifest_guards.rs` y
    // `tests/simulated_reference_repeat_tract.rs`.
    let loci = loci.as_array().ok_or_else(|| {
        effective_error(
            effective_path,
            "tractos de la referencia simulada: repeat_loci no es una lista",
        )
    })?;
    let mut tracts = Vec::with_capacity(loci.len());
    for locus in loci {
        // Un locus **detectado** no se planta: es lo que el relleno al azar
        // dejó en la referencia, y la detección lo encontró después.
        if locus.get("origin").and_then(Value::as_str) == Some("detected") {
            continue;
        }
        let id = locus.get("id").and_then(Value::as_str).unwrap_or("sin id");
        let detail =
            |what: &str| format!("tracto del locus {id} en la referencia simulada: {what}");
        let sequence_id = locus
            .get("sequence_id")
            .and_then(Value::as_str)
            .ok_or_else(|| effective_error(effective_path, detail("sin secuencia")))?;
        let start = locus
            .get("start")
            .and_then(Value::as_u64)
            .filter(|start| *start >= 1)
            .ok_or_else(|| {
                effective_error(
                    effective_path,
                    detail("el inicio no es una coordenada de base uno"),
                )
            })?;
        let end = locus
            .get("end")
            .and_then(Value::as_u64)
            .filter(|end| *end >= start)
            .ok_or_else(|| {
                effective_error(effective_path, detail("el final no es posterior al inicio"))
            })?;
        let motifs = locus
            .get("motifs")
            .and_then(Value::as_array)
            .and_then(|motifs| {
                motifs
                    .iter()
                    .map(|motif| motif.as_str().filter(|motif| !motif.is_empty()))
                    .collect::<Option<Vec<_>>>()
            })
            .filter(|motifs| !motifs.is_empty())
            .ok_or_else(|| {
                effective_error(
                    effective_path,
                    detail("los motivos no son una lista de textos no vacíos"),
                )
            })?;
        let units = match locus.get("reference_units") {
            None => None,
            Some(value) => Some(
                value
                    .as_array()
                    .and_then(|units| units.iter().map(Value::as_u64).collect::<Option<Vec<_>>>())
                    .ok_or_else(|| {
                        effective_error(
                            effective_path,
                            detail("reference_units no es una lista de enteros"),
                        )
                    })?,
            ),
        };
        // **El tramo cabe en la secuencia publicada, antes de reservar nada con
        // él** (DT-025): `repeat_motif_over` reserva `length` bytes, y un `end`
        // leído del documento sin acotar abortaba el juez con `capacity
        // overflow` en vez de rechazarlo.
        if !physical
            .sequences()
            .iter()
            .any(|sequence| sequence.id().as_str() == sequence_id && end <= sequence.length())
        {
            return Err(effective_error(
                effective_path,
                detail("el tramo no cabe en la secuencia de la referencia publicada"),
            ));
        }
        let length = end - start + 1;
        let bases = match (motifs.as_slice(), units) {
            ([motif], None) => repeat_motif_over(motif.as_bytes(), length),
            ([_], Some(_)) => {
                return Err(effective_error(
                    effective_path,
                    detail("un locus de un solo motivo publica reference_units"),
                ));
            }
            (_, None) => {
                return Err(effective_error(
                    effective_path,
                    detail(
                        "un locus compuesto sobre referencia simulada no publica reference_units",
                    ),
                ));
            }
            (motifs, Some(units)) => {
                if units.len() != motifs.len() {
                    return Err(effective_error(
                        effective_path,
                        detail("reference_units no tiene un valor por motivo"),
                    ));
                }
                let mut bases = Vec::new();
                for (motif, units) in motifs.iter().zip(units) {
                    // Aritmética comprobada y **antes de reservar** (DT-025): un
                    // `reference_units` de `u64::MAX` desbordaba la suma y llegaba a
                    // `repeat_motif_over` con un tamaño imposible. `bases.len()` no
                    // pasa nunca de `length`, de modo que la resta no desborda.
                    let room = length - bases.len() as u64;
                    let Some(block) = units
                        .checked_mul(motif.len() as u64)
                        .filter(|block| *block != 0 && *block <= room)
                    else {
                        return Err(effective_error(
                            effective_path,
                            detail("un bloque de reference_units está vacío o se sale del tramo"),
                        ));
                    };
                    bases.extend(repeat_motif_over(motif.as_bytes(), block));
                }
                if bases.len() as u64 != length {
                    return Err(effective_error(
                        effective_path,
                        detail("los bloques de reference_units no cubren el tramo entero"),
                    ));
                }
                bases
            }
        };
        tracts.push((sequence_id, start - 1, bases));
    }
    Ok(tracts)
}

/// `length` bases del motivo repetido desde su primera base: cada una es la
/// del motivo en la posición que le toca por módulo.
fn repeat_motif_over(motif: &[u8], length: u64) -> Vec<u8> {
    (0..length)
        .map(|offset| motif[(offset % motif.len() as u64) as usize])
        .collect()
}

/// Regenera la referencia simulada desde lo publicado y la compara, base a
/// base, con el FASTA publicado.
///
/// # Los tractos se colocan aquí por cuenta propia
///
/// Desde el 01/10/2026 la referencia simulada lleva colocado el tracto de cada
/// microsatélite antes del relleno al azar (DT-013 y DT-016). Este juez lee la
/// geometría de cada tracto **de la configuración efectiva publicada** —la
/// secuencia, el tramo, los motivos y, en un compuesto, `reference_units`— y lo
/// construye **con su propio cálculo**, sin llamar a la función del productor.
/// Así muere aquí un productor que deje de colocar los tractos, que los
/// desplace, que coloque mal un bloque, que ignore `reference_units` o que lo
/// publique distinto de como lo usó.
///
/// **Lo que sí comparte, dicho:** el relleno lo hace el mismo generador de
/// referencia. Lo que este juez juzga es la colocación de los tractos, no el
/// relleno, que tiene sus propias pruebas y su huella congelada.
fn validate_generated_reference(
    reference: &serde_json::Map<String, Value>,
    root_seed: RootSeed,
    physical: &Reference,
    effective_path: &Path,
    repeat_loci: Option<&Value>,
) -> Result<(), Diagnostic> {
    let tracts = published_simulated_tracts(repeat_loci, physical, effective_path)?;
    let regions = tracts
        .iter()
        .map(
            |(sequence_id, start, bases)| crate::reference_generation::DeclaredRegion {
                sequence_id,
                start: *start,
                bases,
            },
        )
        .collect::<Vec<_>>();
    // **Inalcanzables todas las guardas de lectura de esta función** (cada secuencia, su clase, la composición y
    // la fracción de bases desconocidas) **y el error de la regeneración**: `validate_effective_reference` ya
    // exigió objetos, una clase conocida y una composición con sus cuatro frecuencias y una `N` en [0, 1], y
    // `generate_reference_with_regions` solo falla con una especificación que ese mismo juez ya rechazó.
    // Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let sequences = effective_array(reference, "sequences", effective_path)?;
    let mut specs = Vec::with_capacity(sequences.len());
    for sequence in sequences {
        let sequence = sequence
            .as_object()
            .ok_or_else(|| effective_error(effective_path, "una secuencia no es objeto"))?;
        specs.push(GeneratedSequenceSpec {
            id: effective_non_empty_text(sequence, "id", effective_path)?,
            class: effective_sequence_class(sequence, effective_path)?,
            length: effective_positive_u64(sequence, "length", effective_path)?,
        });
    }
    let composition = effective_object(reference, "composition", effective_path)?;
    let frequencies = (*b"ACGT")
        .into_iter()
        .zip(["A", "C", "G", "T"])
        .map(|(base, label)| {
            composition
                .get(label)
                .and_then(Value::as_f64)
                .map(|probability| BaseFrequency { base, probability })
                .ok_or_else(|| effective_error(effective_path, "composición efectiva inválida"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let unknown_base_fraction = composition.get("N").map_or(Ok(0.0), |value| {
        value
            .as_f64()
            .filter(|value| value.is_finite() && (0.0..=1.0).contains(value))
            .ok_or_else(|| effective_error(effective_path, "fracción N efectiva inválida"))
    })?;
    let expected = crate::reference_generation::generate_reference_with_regions(
        effective_non_empty_text(reference, "id", effective_path)?,
        root_seed,
        &specs,
        &frequencies,
        unknown_base_fraction,
        &regions,
    )
    .map_err(|error| physical_error(effective_path, "regenerate_reference", &error))?;
    compare_reference_bases(&expected, physical, effective_path, expected.id().as_str())
}

fn compare_reference_bases(
    expected: &Reference,
    physical: &Reference,
    effective_path: &Path,
    reference_id: &str,
) -> Result<(), Diagnostic> {
    if expected.id() != physical.id()
        || expected.sequences().len() != physical.sequences().len()
        || expected
            .sequences()
            .iter()
            .zip(physical.sequences())
            .any(|(expected, physical)| {
                expected.id() != physical.id()
                    || expected.class() != physical.class()
                    || expected.length() != physical.length()
                    || expected.unknown_base_count() != physical.unknown_base_count()
                    // Las bases solo se comparan cuando ambas partes las
                    // conservan. Si alguna se validó sin ellas, la
                    // correspondencia con el fichero ya la garantizan su
                    // SHA-256 y el recuento de bases desconocidas, que sí se
                    // comprueban aquí arriba.
                    || match (
                        expected.sequence().as_bytes(),
                        physical.sequence().as_bytes(),
                    ) {
                        (Ok(expected_bases), Ok(physical_bases)) => {
                            expected_bases != physical_bases
                        }
                        _ => false,
                    }
            })
    {
        return Err(effective_error(
            effective_path,
            format!("FASTA físico de {reference_id} no coincide base a base"),
        ));
    }
    Ok(())
}

fn effective_sequence_class(
    sequence: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<SequenceClass, Diagnostic> {
    match sequence.get("class").and_then(Value::as_str) {
        Some("chromosome") => Ok(SequenceClass::Chromosome),
        Some("scaffold") => Ok(SequenceClass::Scaffold),
        // Inalcanzable: `validate_effective_reference` y `read_physical_sequence_catalog` (el único otro llamante,
        // con el mismo documento) ya exigieron una clase conocida. Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks`.
        _ => Err(effective_error(path, "clase de secuencia inválida")),
    }
}

/// Rechazo de la autoridad física F1. Lleva `#[track_caller]`: sin ella, sus
/// treinta y cuatro llamadores contaban como un solo punto de rechazo para la
/// puerta de cobertura de guardas.
#[track_caller]
fn physical_error(path: &Path, operation: &str, error: &Diagnostic) -> Diagnostic {
    effective_error(
        path,
        format!(
            "autoridad física rechazada en {operation}: {} {}",
            error.code(),
            error.message()
        ),
    )
}

#[track_caller]
fn repeat_section_error(path: &Path, detail: &str) -> Diagnostic {
    manifest_error_for_schema(path, "manifest-general-v6.schema.json", detail.to_owned())
}

/// Lo mismo que [`repeat_section_error`] para un motivo que ya anotó
/// [`reason`]: no anota la línea del envoltorio.
fn repeat_section_error_from_reason(path: &Path, detail: &str) -> Diagnostic {
    manifest_diagnostic(path, "manifest-general-v6.schema.json", detail)
}

/// Comprueba la sección de repeticiones con la misma severidad que el resto
/// del documento.
///
/// # Por qué no basta con que exista
///
/// La primera versión de esta guarda solo exigía que la sección fuera un
/// objeto, y con eso el lector de Rust admitía documentos que su propio
/// esquema publicado rechaza —una sección vacía, por ejemplo— y no cazaba una
/// frecuencia realizada que contradijera a su recuento de copias. El documento
/// vecino, el de las estadísticas de la población inicial, sí comprueba ese
/// par desde hace tiempo; esta sección tiene que ser igual de estricta y no
/// más débil que la que tiene al lado.
///
/// # Lo que el esquema no puede comprobar y aquí sí
///
/// Las cuatro listas de bloque son **paralelas** y miden lo que el recuento de
/// secuencias repetidas declara. Comparar la longitud de varias propiedades
/// hermanas entre sí y contra un entero no es expresable en JSON Schema, de
/// modo que esa correspondencia la sostiene esta función, y la frecuencia
/// realizada se compara **bit a bit** contra copias realizadas entre copias
/// sorteadas, igual que en el documento vecino.
///
/// La lista de loci solo puede estar vacía si el manifiesto lista el catálogo
/// de microsatélites o es el de un paquete fallido (`may_be_empty`): entonces
/// lleva solo los declarados, y los detectados van en la tabla de alelos
/// (entrega 4 bis), conservada o no.
fn validate_repeat_loci_section(value: &Value, may_be_empty: bool) -> Result<(), &'static str> {
    let section = value
        .as_object()
        .ok_or_else(|| reason("la sección repeat_loci no es un objeto"))?;
    const FIELDS: [&str; 5] = [
        "reference_id",
        "reference_source",
        "admission_defaults",
        "tract_output",
        "loci",
    ];
    if section.len() != FIELDS.len() || section.keys().any(|key| !FIELDS.contains(&key.as_str())) {
        return Err(reason(
            "la sección repeat_loci no tiene exactamente sus campos",
        ));
    }
    if !section
        .get("reference_id")
        .and_then(Value::as_str)
        .is_some_and(|value| !value.is_empty())
    {
        return Err(reason("la sección repeat_loci no nombra su referencia"));
    }
    if !matches!(
        section.get("reference_source").and_then(Value::as_str),
        Some("simulated" | "supplied")
    ) {
        return Err(reason(
            "la procedencia de la referencia no es simulada ni suministrada",
        ));
    }
    // **Inalcanzables** (DT-001, tanda 6): los dos `ok_or_else` de abajo (mínimos de omisión y
    // contabilidad de tracto). El cierre de campos de arriba exige que la
    // sección tenga **exactamente** cinco claves de esa lista, de modo que
    // ninguna puede faltar sin que ese cierre rechace antes. Intento ejecutado:
    // `unreachable_guards_are_shadowed_by_other_checks` en
    // `tests/results_repeat_guards.rs` (no discrimina estas guardas).
    validate_repeat_admission(
        section
            .get("admission_defaults")
            .ok_or_else(|| reason("faltan los mínimos de omisión"))?,
    )?;
    validate_repeat_tract_output(
        section
            .get("tract_output")
            .ok_or_else(|| reason("falta la contabilidad de bases de tracto"))?,
    )?;
    let loci = section
        .get("loci")
        .and_then(Value::as_array)
        .filter(|loci| may_be_empty || !loci.is_empty())
        .ok_or_else(|| reason("la sección repeat_loci no publica ningún locus"))?;
    let mut identifiers = BTreeSet::new();
    for locus in loci {
        let locus = locus
            .as_object()
            .ok_or_else(|| reason("un locus publicado no es un objeto"))?;
        const LOCUS_FIELDS: [&str; 11] = [
            "id",
            "origin",
            "sequence_id",
            "start",
            "end",
            "motifs",
            "motif_lengths",
            "max_units",
            "admission",
            "drawn_copies",
            "alleles",
        ];
        // `slippage` es el único campo **opcional** del locus: está cuando el
        // abanico lo generó el deslizamiento biológico y no está cuando los
        // alelos los escribió el usuario. Por eso el recuento se comprueba
        // contra los obligatorios más ese, y no contra un número fijo.
        if LOCUS_FIELDS.iter().any(|field| !locus.contains_key(*field))
            || locus
                .keys()
                .any(|key| !LOCUS_FIELDS.contains(&key.as_str()) && key != "slippage")
        {
            return Err(reason("un locus publicado no tiene exactamente sus campos"));
        }
        if let Some(slippage) = locus.get("slippage") {
            validate_repeat_slippage(slippage)?;
        }
        let identifier = locus
            .get("id")
            .and_then(Value::as_str)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| reason("un locus publicado no tiene identificador"))?;
        if !identifiers.insert(identifier) {
            return Err(reason("dos loci publicados comparten identificador"));
        }
        if !locus
            .get("sequence_id")
            .and_then(Value::as_str)
            .is_some_and(|value| !value.is_empty())
        {
            return Err(reason("un locus publicado no nombra su secuencia"));
        }
        let start = locus
            .get("start")
            .and_then(Value::as_u64)
            .filter(|start| *start >= 1)
            .ok_or_else(|| reason("el inicio del locus no es una coordenada de base uno"))?;
        let end = locus
            .get("end")
            .and_then(Value::as_u64)
            .filter(|end| *end >= start)
            .ok_or_else(|| reason("el final del locus no llega a su inicio"))?;
        let _ = end;
        if locus.get("max_units").and_then(Value::as_u64).unwrap_or(0) == 0 {
            return Err(reason("el tope del locus no es un entero positivo"));
        }
        // **Inalcanzable** (DT-001, tanda 6): `admission` figura en `LOCUS_FIELDS`, y el
        // cierre de campos de más arriba exige las once claves obligatorias,
        // de modo que no puede faltar sin que ese cierre rechace antes.
        validate_repeat_admission(
            locus
                .get("admission")
                .ok_or_else(|| reason("faltan los mínimos del locus"))?,
        )?;
        let motifs = repeat_motif_list(locus.get("motifs"))?;
        let motif_lengths = repeat_u64_list(locus.get("motif_lengths"))?;
        if motif_lengths.len() != motifs.len()
            || motifs
                .iter()
                .zip(&motif_lengths)
                .any(|(motif, length)| motif.len() as u64 != *length)
        {
            return Err(reason(
                "las longitudes de motivo del locus no son las de sus motivos",
            ));
        }
        let drawn = locus
            .get("drawn_copies")
            .and_then(Value::as_u64)
            .ok_or_else(|| reason("las copias sorteadas del locus no son un entero"))?;
        let alleles = locus
            .get("alleles")
            .and_then(Value::as_array)
            .filter(|alleles| !alleles.is_empty())
            .ok_or_else(|| reason("el locus publicado no tiene alelos"))?;
        let generated = locus.contains_key("slippage");
        // **Cada linaje termina en exactamente un alelo**, de modo que no puede
        // haber más alelos que linajes. Es la única relación aritmética que ata
        // la cifra de linajes con la lista de alelos, y sin ella esa cifra se
        // publicaba sin que nada la usara.
        if let Some(lineages) = locus
            .get("slippage")
            .and_then(|slippage| slippage.get("lineages"))
            .and_then(Value::as_u64)
            && alleles.len() as u64 > lineages
        {
            return Err(reason(
                "el abanico publica más alelos que linajes simulados",
            ));
        }
        let mut realized_total = 0_u64;
        for allele in alleles {
            // El alelo se juzga **primero** por sí mismo —que su origen sea uno
            // de los dos que existen, entre lo demás— y solo después se compara
            // con el del locus. Al revés, la comparación cazaba antes cualquier
            // texto inventado y la guarda del dominio no llegaba a dispararse
            // nunca.
            let copies = validate_repeat_allele(allele, drawn)?;
            // **El origen del alelo y el del locus tienen que concordar.** Un
            // locus con generador no puede publicar alelos «declarados», ni al
            // revés: sería una procedencia inventada sobre datos reales.
            // **Inalcanzable** (DT-001, tanda 6): `validate_repeat_allele`, que corre justo
            // antes sobre este mismo alelo, ya exige que `origin` sea una de las
            // dos palabras `declared` o `generated`; con eso, `as_str` no falla.
            let origin = allele
                .get("origin")
                .and_then(Value::as_str)
                .ok_or_else(|| reason("un alelo publicado no declara su origen"))?;
            // Un locus con generador puede llevar además alelos absorbidos de
            // la matriz y alelos `direct_event` (REQ-MAN-95, nota del
            // 03/11/2026); uno con alelos escritos, solo declarados.
            let concordant = if generated {
                matches!(origin, "generated" | "population_snvs" | "direct_event")
            } else {
                origin == "declared"
            };
            if !concordant {
                return Err(reason("el origen del alelo contradice al del locus"));
            }
            realized_total = realized_total
                .checked_add(copies)
                .ok_or_else(|| reason("las copias realizadas del locus desbordan"))?;
        }
        if realized_total != drawn {
            return Err(reason(
                "las copias realizadas no suman las copias sorteadas del locus",
            ));
        }
    }
    Ok(())
}

/// **Juez independiente del abanico de alelos generado por deslizamiento.**
///
/// # Por qué existe, dicho sin rodeos
///
/// La afirmación central del generador es que **la frecuencia de cada alelo es
/// la proporción de linajes que terminan en él**. Antes de que esto existiera,
/// lo único que miraba el abanico publicado era la reconstrucción de la
/// configuración, que **llama al productor**: era el espejo que este proyecto
/// prohíbe por escrito. Se midió con una mutación que emparejaba cada alelo con
/// la frecuencia del simétrico de la lista —el conjunto de alelos no cambia, las
/// frecuencias siguen sumando uno, la contabilidad sigue cuadrando, solo cambia
/// a qué alelo le toca qué— y la batería entera seguía en verde con el espectro
/// publicado del revés.
///
/// # Qué rehace por su cuenta, y qué comparte
///
/// Rehace **el recorrido entero**: su filtro de viabilidad, su regla del borde,
/// su regla de peso, su recuento por alelo y su orden canónico están escritos
/// aquí, aparte del productor. Lee el tramo ancestral de la **referencia
/// publicada**, los parámetros del **documento publicado** y la semilla
/// **publicada**, y después compara.
///
/// **Lo que comparte se dice, en vez de fingir que no lo comparte**: las
/// primitivas de azar —la derivación de la subsemilla, el recuento de Poisson y
/// el ensayo binario— y la operación de paso del dominio con su anotación. Las
/// primitivas tienen sus propios vectores congelados y su propio oráculo
/// independiente; la operación de paso tiene su fichero de pruebas del dominio.
/// Lo que este juez cubre y aquello no es **qué alelo recibe qué linaje**, que
/// es justo lo que la mutación del espectro invertido atacaba.
fn validate_published_slippage_fans(
    effective: &serde_json::Map<String, Value>,
    reference: &Reference,
    root_seed: RootSeed,
    effective_path: &Path,
) -> Result<(), Diagnostic> {
    let Some(loci) = effective.get("repeat_loci").and_then(Value::as_array) else {
        return Ok(());
    };
    // Con inserción, el ámbito de azar es el de la referencia final
    // (DTC-098): la que el productor siembra y la que se juzga.
    let reference_id = effective
        .get("inserted_reference")
        .or_else(|| effective.get("reference"))
        .and_then(Value::as_object)
        .and_then(|reference| reference.get("id"))
        .and_then(Value::as_str)
        // **Inalcanzable** (DT-001, tanda 6): antes de este juez, `read_physical_reference`
        // exige que `reference.id` sea texto no vacío y, con inserción,
        // `judge_inserted_reference` lo exige de `inserted_reference.id`; el
        // objeto que se lee aquí es uno de los dos. Intento ejecutado:
        // `unreachable_fan_guards_are_shadowed_by_other_checks` (no discrimina).
        .ok_or_else(|| effective_error(effective_path, "la referencia publicada no tiene id"))?;
    for locus in loci {
        let Some(slippage) = locus.get("slippage") else {
            continue;
        };
        // Cada `reject(reason(..))` anota su propia línea; el cierre no.
        let reject = |detail: &str| {
            effective_diagnostic(
                effective_path,
                "effective-config-v4.schema.json",
                format!(
                    "abanico generado de {}: {detail}",
                    locus
                        .get("id")
                        .and_then(Value::as_str)
                        .unwrap_or("locus sin id")
                ),
            )
        };
        let locus_id = locus
            .get("id")
            .and_then(Value::as_str)
            .ok_or_else(|| reject(reason("el locus no tiene identificador")))?;
        let ancestral = published_ancestral_tract(locus, reference, &reject)?;
        let max_units = locus
            .get("max_units")
            .and_then(Value::as_u64)
            .ok_or_else(|| reject(reason("el tope del locus no es un entero")))?;
        let mean_events = slippage
            .get("mean_events")
            .and_then(Value::as_f64)
            .ok_or_else(|| reject(reason("la media de pasos no es un decimal")))?;
        let expansion_bias = slippage
            .get("expansion_bias")
            .and_then(Value::as_f64)
            .ok_or_else(|| reject(reason("el sesgo de expansión no es un decimal")))?;
        let lineages = slippage
            .get("lineages")
            .and_then(Value::as_u64)
            .ok_or_else(|| reject(reason("los linajes no son un entero")))?;
        // **Las dos cotas, antes de rehacer el abanico** (DT-024). El
        // recorrido cuesta un paso por linaje y por evento, y ambos números
        // salen del documento: con `lineages` de `u64::MAX` el juez no
        // terminaba. Los linajes son las copias haplotípicas de las
        // poblaciones iniciales, que es lo que el productor usa
        // (`haplotype_copy_count`) y que el documento publica con la lista de
        // sus individuos, de modo que el valor está acotado por lo publicado.
        // La media de pasos tiene el tope que el productor admite.
        if Some(lineages) != published_haplotype_copies(effective) {
            return Err(reject(reason(
                "los linajes no son las copias haplotípicas de las poblaciones iniciales",
            )));
        }
        if !(0.0..=crate::repeat_slippage::SLIPPAGE_MAX_MEAN_EVENTS).contains(&mean_events) {
            return Err(reject(reason(
                "la media de pasos rebasa el tope que el generador admite",
            )));
        }
        // **Inalcanzable en la práctica** (DT-001, tanda 6): `slippage_subseed` solo falla si
        // algún componente del material de derivación no cabe en un prefijo de
        // longitud `u32` (4 GiB). Aquí los componentes son el ámbito, el
        // identificador de la referencia (texto de identificador, ya validado)
        // y el del locus: provocarlo exigiría un identificador de locus de más
        // de 4 GiB en un documento publicado. No es imposible en lógica; no hay
        // forma de ejercitarlo en una prueba.
        let mut rng = crate::repeat_slippage::slippage_subseed(root_seed, reference_id, locus_id)
            .map_err(|error| reject(&reason(error.detail())))?
            .local_rng();
        let recomputed = recompute_slippage_fan(
            &mut rng,
            &ancestral,
            max_units,
            mean_events,
            expansion_bias,
            lineages,
        )
        .map_err(|detail| reject(&detail))?;
        compare_published_fan_against_oracle(
            locus,
            ancestral.bases(),
            slippage,
            &recomputed,
            lineages,
            &reject,
        )?;
    }
    Ok(())
}

/// **El abanico de cada locus detectado, rehecho desde lo publicado**
/// (REQ-VAL-60, entrega 4 bis).
///
/// Lo mismo que [`validate_published_slippage_fans`] para los declarados, con
/// lo que un detectado publica: su fila del catálogo (secuencia, inicio, fin y
/// motivo), el deslizamiento común y los linajes de
/// `repeat_detection.slippage`, el tope de `repeat_detection.max_units`, la
/// referencia publicada y la semilla publicada. Rehace el abanico con el
/// mismo recorrido escrito aparte del productor ([`recompute_slippage_fan`]) y
/// lo contrasta **fila a fila** con la tabla de alelos: cuántas filas tiene el
/// locus, la secuencia y la frecuencia declarada de cada una, bit a bit, y los
/// tres recuentos de pasos **de cada fila**, lo que además obliga a que sean
/// iguales en todas las filas del locus.
///
/// Va justo después del juez del abanico de los declarados y antes de atar
/// nada al TOML; lee las dos tablas con el lector estricto que comparte con el
/// juez del catálogo, que llega después y exige además sus huellas y que los
/// loci detectados de las dos sean los mismos y en el mismo orden. Comparte lo
/// que comparte el de los declarados (las primitivas de azar y la operación de
/// paso del dominio), y nada más del productor.
fn validate_published_detected_fans(
    root: &Path,
    effective: &serde_json::Map<String, Value>,
    reference: &Reference,
    root_seed: RootSeed,
) -> Result<(), Diagnostic> {
    let Some(detection) = effective.get("repeat_detection") else {
        return Ok(());
    };
    let table_path = root.join(REPEAT_ALLELES_TSV_PATH);
    // Cada `reject(reason(..))` anota su propia línea; el cierre no.
    let reject = |detail: &str| effective_diagnostic(&table_path, REPEAT_ALLELES_SCHEMA, detail);
    // Un fichero que falta se rechaza aquí como fallo de lectura; sus huellas
    // y su lista en el manifiesto las exige después el juez del catálogo.
    let catalog = fs::read(root.join(REPEAT_CATALOG_TSV_PATH)).map_err(|error| {
        io_error(
            &root.join(REPEAT_CATALOG_TSV_PATH),
            "read_repeat_catalog",
            error,
        )
    })?;
    let alleles = fs::read(&table_path)
        .map_err(|error| io_error(&table_path, "read_repeat_alleles", error))?;
    let alleles = crate::repeat_catalog_validation::parse_alleles_table(&alleles)?;
    let mut by_locus =
        BTreeMap::<&str, Vec<&crate::repeat_catalog_validation::AlleleRow<'_>>>::new();
    for row in &alleles {
        by_locus.entry(row.locus_id).or_default().push(row);
    }
    let slippage = detection.get("slippage");
    let read_f64 = |key: &str| {
        slippage
            .and_then(|value| value.get(key))
            .and_then(Value::as_f64)
    };
    let (Some(mean_events), Some(expansion_bias)) =
        (read_f64("mean_events"), read_f64("expansion_bias"))
    else {
        return Err(reject(reason(
            "el deslizamiento común publicado no tiene media y sesgo decimales",
        )));
    };
    let lineages = slippage
        .and_then(|value| value.get("lineages"))
        .and_then(Value::as_u64);
    // Las mismas cotas que en los declarados, antes de rehacer nada (DT-024).
    if lineages != published_haplotype_copies(effective) {
        return Err(reject(reason(
            "los linajes del deslizamiento común no son las copias haplotípicas de las \
             poblaciones iniciales",
        )));
    }
    let lineages = lineages.unwrap_or(0);
    if !(0.0..=crate::repeat_slippage::SLIPPAGE_MAX_MEAN_EVENTS).contains(&mean_events) {
        return Err(reject(reason(
            "la media de pasos del deslizamiento común rebasa el tope que el generador admite",
        )));
    }
    let max_units = detection
        .get("max_units")
        .and_then(Value::as_u64)
        .ok_or_else(|| reject(reason("el tope de unidades de la sección no es un entero")))?;
    let reference_id = effective
        .get("inserted_reference")
        .or_else(|| effective.get("reference"))
        .and_then(|reference| reference.get("id"))
        .and_then(Value::as_str)
        .unwrap_or_default();
    for catalog_locus in crate::repeat_catalog_validation::published_catalog_loci(&catalog)? {
        if !catalog_locus.detected {
            continue;
        }
        let locus_id = catalog_locus.id;
        let locus_reject =
            |detail: &str| reject(&format!("abanico del detectado {locus_id}: {detail}"));
        let motifs = catalog_locus
            .motifs
            .iter()
            .map(|motif| String::from_utf8_lossy(motif).into_owned())
            .collect::<Vec<_>>();
        let locus = json!({
            "sequence_id": catalog_locus.sequence_id,
            "start": catalog_locus.start,
            "end": catalog_locus.end,
            "motifs": motifs,
        });
        let ancestral =
            published_ancestral_tract(&locus, reference, &|detail| locus_reject(detail))?;
        // **Inalcanzable en la práctica**, como en los declarados: solo falla
        // con un componente de más de 4 GiB.
        let mut rng = crate::repeat_slippage::slippage_subseed(root_seed, reference_id, locus_id)
            .map_err(|error| locus_reject(&reason(error.detail())))?
            .local_rng();
        let recomputed = recompute_slippage_fan(
            &mut rng,
            &ancestral,
            max_units,
            mean_events,
            expansion_bias,
            lineages,
        )
        .map_err(|detail| locus_reject(&detail))?;
        let published = by_locus.get(locus_id).map_or(&[][..], Vec::as_slice);
        // **Un locus que absorbe filas de la matriz** (REQ-VAL-60, nota del
        // 03/11/2026): detrás del abanico van los absorbidos y, al final, los
        // `direct_event`. El juez quita **él mismo** del abanico rehecho el
        // alelo de igual secuencia que un absorbido y, si el abanico queda
        // vacío, pone el de la referencia con frecuencia 0, como decidió el
        // responsable el 03/11/2026. El reparto por población no se publica
        // como número (DP-IND-20), de modo que aquí no hay nada con qué
        // contrastarlo; que la suma de los absorbidos de cada población no
        // pase de 1 lo exige el juez del catálogo con la matriz publicada.
        let origins = published.iter().map(|row| row.origin).collect::<Vec<_>>();
        let sequences = published
            .iter()
            .map(|row| row.sequence.as_bytes())
            .collect::<Vec<_>>();
        let (generated_rows, expected) =
            fan_after_absorption(&origins, &sequences, &recomputed.alleles, ancestral.bases())
                .map_err(|detail| locus_reject(reason(detail)))?;
        let rows = &published[..generated_rows];
        if rows.len() != expected.len() {
            return Err(locus_reject(reason(
                "el número de alelos publicados no es el que el modelo produce",
            )));
        }
        // Los recuentos del generador, también en las filas que no son del
        // abanico (absorbidos y `direct_event`): son del locus y van repetidos
        // en todas. Los de las filas del abanico los mira el recorrido de
        // abajo, alelo a alelo.
        if published[generated_rows..].iter().any(|row| {
            (row.drawn_events, row.applied_events, row.unapplied_events)
                != (recomputed.drawn, recomputed.applied, recomputed.unapplied)
        }) {
            return Err(locus_reject(reason(
                "la contabilidad publicada del generador en una fila del locus no es la que el \
                 modelo produce",
            )));
        }
        for (index, (row, (expected_bases, expected_lineages))) in
            rows.iter().zip(&expected).enumerate()
        {
            if row.sequence.as_bytes() != expected_bases.as_slice() {
                return Err(locus_reject(reason(
                    "la secuencia de un alelo publicado no es la que el modelo produce, o el \
                     orden canónico no es el suyo",
                )));
            }
            let expected_frequency = *expected_lineages as f64 / lineages as f64;
            if row.declared_frequency.map(f64::to_bits) != Some(expected_frequency.to_bits()) {
                return Err(locus_reject(&reason(format!(
                    "la frecuencia de un alelo no es la proporción de linajes que terminan en él \
                     (alelo {index}: publicada {}, rehecha {expected_frequency} = \
                     {expected_lineages}/{lineages})",
                    row.declared_frequency
                        .map_or_else(|| ".".to_owned(), |value| value.to_string())
                ))));
            }
            if (row.drawn_events, row.applied_events, row.unapplied_events)
                != (recomputed.drawn, recomputed.applied, recomputed.unapplied)
            {
                return Err(locus_reject(&reason(format!(
                    "la contabilidad publicada del generador en el alelo {index} no es la que el \
                     modelo produce"
                ))));
            }
        }
    }
    Ok(())
}

/// Las copias haplotípicas de las poblaciones iniciales **publicadas**:
/// individuos por ploidía, sumadas con aritmética comprobada. `None` si algo
/// falta o desborda. Es el mismo recuento que usa el productor
/// (`haplotype_copy_count`), leído del documento.
fn published_haplotype_copies(effective: &serde_json::Map<String, Value>) -> Option<u64> {
    effective
        .get("initial_populations")?
        .as_array()?
        .iter()
        .try_fold(0_u64, |total, population| {
            let individuals = population.get("individual_count")?.as_u64()?;
            let ploidy = population.get("ploidy")?.as_u64()?;
            total.checked_add(individuals.checked_mul(ploidy)?)
        })
}

/// El tramo que la **referencia publicada** lleva en el intervalo del locus, ya
/// estructurado como tracto de su motivo.
fn published_ancestral_tract(
    locus: &Value,
    reference: &Reference,
    reject: &dyn Fn(&str) -> Diagnostic,
) -> Result<TandemRepeatTract, Diagnostic> {
    let sequence_id = locus
        .get("sequence_id")
        .and_then(Value::as_str)
        .ok_or_else(|| reject(reason("el locus no nombra su secuencia")))?;
    let start = locus
        .get("start")
        .and_then(Value::as_u64)
        .filter(|start| *start >= 1)
        .ok_or_else(|| reject(reason("el inicio no es una coordenada de base uno")))?;
    let end = locus
        .get("end")
        .and_then(Value::as_u64)
        .ok_or_else(|| reject(reason("el final no es una coordenada")))?;
    let motifs = locus
        .get("motifs")
        .and_then(Value::as_array)
        .ok_or_else(|| reject(reason("el locus no publica sus motivos")))?;
    let [motif] = motifs.as_slice() else {
        return Err(reject(reason(
            "un locus generado tiene que tener un solo motivo",
        )));
    };
    let motif = motif
        .as_str()
        .ok_or_else(|| reject(reason("el motivo publicado no es texto")))?;
    let motif =
        RepeatMotif::new(motif.as_bytes()).map_err(|error| reject(&reason(error.detail())))?;
    let sequence = reference
        .sequences()
        .iter()
        .find(|sequence| sequence.id().as_str() == sequence_id)
        .ok_or_else(|| reject(reason("la referencia publicada no contiene esa secuencia")))?;
    let bases = sequence.sequence().as_bytes().map_err(|_| {
        reject(reason(
            "las bases de la referencia publicada no están materializadas",
        ))
    })?;
    // El intervalo publicado es de base uno cerrada; el corte, de base cero
    // semiabierta. La conversión se escribe aquí una sola vez y a la vista.
    // **Inalcanzables** (DT-001, tanda 6): las dos conversiones son de `u64` a `usize`, que
    // tienen el mismo ancho en x86_64 y no fallan. En un objetivo de 32 bits
    // serían alcanzables (inicio o final por encima de 2^32).
    let from = usize::try_from(start - 1).map_err(|_| reject(reason("el inicio desborda")))?;
    let to = usize::try_from(end).map_err(|_| reject(reason("el final desborda")))?;
    let slice = bases
        .get(from..to)
        .ok_or_else(|| reject(reason("el intervalo rebasa la secuencia publicada")))?;
    TandemRepeatTract::new(motif, slice).map_err(|error| reject(&reason(error.detail())))
}

/// El recorrido **escrito aparte del productor**: cada linaje parte del
/// ancestro, recibe su número de pasos y camina hasta detenerse en un borde.
///
/// Devuelve los alelos en orden canónico —por longitud del tracto y, a igual
/// longitud, por sus bases— con los linajes que terminaron en cada uno, y la
/// contabilidad de los eventos.
fn recompute_slippage_fan(
    rng: &mut crate::randomness::LocalRng,
    ancestral: &TandemRepeatTract,
    max_units: u64,
    mean_events: f64,
    expansion_bias: f64,
    lineages: u64,
) -> Result<RecomputedFan, String> {
    let mut counts: BTreeMap<(usize, Vec<u8>), u64> = BTreeMap::new();
    let mut drawn = 0_u64;
    let mut applied = 0_u64;
    let mut unapplied = 0_u64;
    for _ in 0..lineages {
        // **Inalcanzables** (DT-001, tanda 6): los dos rechazos de abajo.
        // - `poisson_count` solo falla con una media fuera de
        //   `[0, POISSON_COUNT_MAX_LAMBDA]` (el único llamante ya acotó la media
        //   a `[0, 1000]`), con un desborde del contador, que exige 2^64
        //   iteraciones, o con un candidato no numérico o por encima de 2^53 que
        //   exigiría un sorteo uniforme a menos de 2^-52 del extremo, sobre una
        //   semilla que está atada al TOML copiado.
        // - La suma de pasos sorteados desborda solo con más de 2^64 pasos, y con
        //   media a lo sumo 1000 haría falta del orden de 2^54 linajes, que están
        //   atados a las copias haplotípicas del TOML.
        let events = crate::randomness::poisson_count(rng, mean_events)
            .map_err(|error| reason(format!("el recuento de pasos falló: {error:?}")))?;
        drawn = drawn
            .checked_add(events)
            .ok_or_else(|| reason("el recuento de pasos desborda".to_owned()))?;
        let mut current = ancestral.clone();
        let mut stopped = false;
        for _ in 0..events {
            if stopped {
                unapplied += 1;
                continue;
            }
            // Viabilidad, escrita aquí: la contracción exige dos unidades en la
            // tirada más larga y la expansión tiene que caber bajo el tope.
            let annotation = current.annotation();
            let can_contract = annotation.longest_run_units() >= 2;
            let can_expand = annotation.units_as_f64() + 1.0 <= max_units as f64;
            if !(can_contract && can_expand) {
                stopped = true;
                unapplied += 1;
                continue;
            }
            // **Los dos atajos de abajo (sesgo 1 y sesgo 0) son equivalentes**
            // (DT-001, tanda 6): `f4_bernoulli` ya devuelve `true` o `false` sin
            // consumir azar con probabilidad 1 o 0, de modo que quitarlos da el
            // mismo recorrido y los mismos alelos. Se conservan por claridad.
            let step = if expansion_bias == 1.0 {
                1
            } else if expansion_bias == 0.0 {
                -1
            } else if crate::randomness::f4_bernoulli(rng, expansion_bias)
                .map_err(|error| reason(format!("el ensayo del sesgo falló: {error:?}")))?
            {
                1
            } else {
                -1
            };
            // **Inalcanzable** (DT-001, tanda 6): `apply_unit_step` con un paso de ±1 solo falla
            // si el tracto no tiene ninguna copia completa o si la contracción
            // vaciaría su tirada más larga, y el filtro de viabilidad de arriba
            // ya exigió una tirada de al menos dos unidades; la expansión cabe
            // bajo el tope por ese mismo filtro. Los otros rechazos
            // (`TractTooLong`, `ZeroStep`) exigen longitudes de 2^64 bases o un
            // paso cero.
            current = current
                .apply_unit_step(step)
                .map_err(|error| reason(format!("el paso falló: {}", error.detail())))?;
            applied += 1;
        }
        *counts
            .entry((current.bases().len(), current.bases().to_vec()))
            .or_insert(0) += 1;
    }
    Ok(RecomputedFan {
        alleles: counts
            .into_iter()
            .map(|((_, bases), count)| (bases, count))
            .collect(),
        drawn,
        applied,
        unapplied,
    })
}

struct RecomputedFan {
    alleles: Vec<(Vec<u8>, u64)>,
    drawn: u64,
    applied: u64,
    unapplied: u64,
}

/// Un abanico rehecho: las bases de cada alelo y sus linajes.
type FanAlleles = Vec<(Vec<u8>, u64)>;

/// **El abanico que tiene que publicar un locus que absorbe filas de la
/// matriz** (REQ-VAL-60, nota del 03/11/2026), rehecho aquí: los alelos de un
/// locus van en el orden abanico (`generated`), absorbidos
/// (`population_snvs`) y `direct_event`; del abanico rehecho se quita el alelo
/// de igual secuencia que un absorbido publicado y, si se queda vacío y hay
/// absorbidos, lo completa el de la referencia con cero linajes (decidido por
/// el responsable el 03/11/2026). Devuelve cuántas filas publicadas son del
/// abanico y el abanico esperado, con sus linajes. Sin absorbidos es el
/// abanico rehecho tal cual.
///
/// El reparto por población no se publica como número (DP-IND-20), de modo
/// que no hay nada con qué contrastarlo aquí; que los absorbidos de cada
/// población no pasen de 1 lo exige el juez del catálogo con la matriz
/// publicada.
fn fan_after_absorption(
    origins: &[&str],
    sequences: &[&[u8]],
    recomputed: &[(Vec<u8>, u64)],
    ancestral: &[u8],
) -> Result<(usize, FanAlleles), &'static str> {
    let generated = origins
        .iter()
        .take_while(|origin| **origin == "generated")
        .count();
    let absorbed = origins[generated..]
        .iter()
        .take_while(|origin| **origin == "population_snvs")
        .count();
    if origins[generated + absorbed..]
        .iter()
        .any(|origin| *origin != "direct_event")
    {
        return Err(reason(
            "los alelos del locus no van en el orden abanico, absorbidos y direct_event",
        ));
    }
    let absorbed_sequences = &sequences[generated..generated + absorbed];
    let mut expected = recomputed
        .iter()
        .filter(|(bases, _)| !absorbed_sequences.contains(&bases.as_slice()))
        .cloned()
        .collect::<Vec<_>>();
    if expected.is_empty() && absorbed > 0 {
        expected.push((ancestral.to_vec(), 0));
    }
    Ok((generated, expected))
}

/// Contrasta el abanico **escrito** contra el **rehecho**, alelo a alelo.
fn compare_published_fan_against_oracle(
    locus: &Value,
    ancestral: &[u8],
    slippage: &Value,
    recomputed: &RecomputedFan,
    lineages: u64,
    reject: &dyn Fn(&str) -> Diagnostic,
) -> Result<(), Diagnostic> {
    let all = locus
        .get("alleles")
        .and_then(Value::as_array)
        .ok_or_else(|| reject(reason("el locus no publica alelos")))?;
    let origins = all
        .iter()
        .map(|allele| allele.get("origin").and_then(Value::as_str).unwrap_or(""))
        .collect::<Vec<_>>();
    let sequences = all
        .iter()
        .map(|allele| {
            allele
                .get("sequence")
                .and_then(Value::as_str)
                .unwrap_or("")
                .as_bytes()
        })
        .collect::<Vec<_>>();
    let (generated, expected) =
        fan_after_absorption(&origins, &sequences, &recomputed.alleles, ancestral)
            .map_err(|detail| reject(reason(detail)))?;
    let published = &all[..generated];
    if published.len() != expected.len() {
        return Err(reject(reason(
            "el número de alelos publicados no es el que el modelo produce",
        )));
    }
    for (index, (expected_bases, expected_lineages)) in expected.iter().enumerate() {
        let allele = &published[index];
        let sequence = allele
            .get("sequence")
            .and_then(Value::as_str)
            .ok_or_else(|| reject(reason("un alelo publicado no tiene secuencia")))?;
        if sequence.as_bytes() != expected_bases.as_slice() {
            return Err(reject(reason(
                "la secuencia de un alelo publicado no es la que el modelo produce, o el orden \
canónico no es el suyo",
            )));
        }
        // **Aquí muere el espectro emparejado al revés.** La frecuencia se
        // compara bit a bit contra los linajes que este juez contó terminando
        // en ESTE alelo, no contra el conjunto de frecuencias.
        let expected_frequency = *expected_lineages as f64 / lineages as f64;
        let published_frequency = allele.get("declared_frequency").and_then(Value::as_f64);
        if published_frequency != Some(expected_frequency) {
            // El diagnóstico lleva las dos cifras: sin ellas, quien lo lea sabe
            // que algo no cuadra y no **qué**.
            return Err(reject(&reason(format!(
                "la frecuencia de un alelo no es la proporción de linajes que terminan en él \
(alelo {index}: publicada {published_frequency:?}, rehecha {expected_frequency} = \
{expected_lineages}/{lineages})"
            ))));
        }
    }
    for (field, expected) in [
        ("drawn_events", recomputed.drawn),
        ("applied_events", recomputed.applied),
        ("unapplied_events", recomputed.unapplied),
    ] {
        if slippage.get(field).and_then(Value::as_u64) != Some(expected) {
            return Err(reject(reason(
                "la contabilidad publicada del generador no es la que el modelo produce",
            )));
        }
    }
    Ok(())
}

/// Comprueba el bloque del generador de alelos por deslizamiento.
///
/// # Qué exige, y por qué cada cosa
///
/// El modelo y el tamaño de paso son **literales fijos**: cualquier otro valor
/// describiría un modelo que el simulador no tiene. La media y el sesgo son
/// decimales en su dominio. Las dos versiones —la del algoritmo y la del
/// catálogo de ámbitos— y el nombre del ámbito tienen que estar, porque sin
/// ellas dos ejecuciones con la misma semilla y resultados distintos serían
/// indistinguibles de un defecto.
///
/// La contabilidad se comprueba **entre sí**: los pasos aplicados más los no
/// aplicados tienen que sumar exactamente los sorteados. Un servicio que
/// perdiera eventos por el camino, o que contase dos veces, muere aquí y no en
/// una cifra suelta que nadie puede contrastar.
///
/// Las tres limitaciones se exigen **una a una y con su texto**: son decisiones
/// biológicas del modelo, y un documento que las recortara dejaría a quien lo
/// lea creyendo que el conjunto sirve para lo que no sirve.
fn validate_repeat_slippage(value: &Value) -> Result<(), &'static str> {
    let slippage = value
        .as_object()
        .ok_or_else(|| reason("el bloque del generador no es un objeto"))?;
    const FIELDS: [&str; 14] = [
        "model",
        "step_units",
        "mean_events",
        "expansion_bias",
        "algorithm",
        "count_algorithm",
        "bias_algorithm",
        "rng_scope",
        "rng_scope_catalog_version",
        "limitations",
        "lineages",
        "drawn_events",
        "applied_events",
        "unapplied_events",
    ];
    if slippage.len() != FIELDS.len() || slippage.keys().any(|key| !FIELDS.contains(&key.as_str()))
    {
        return Err(reason(
            "el bloque del generador no tiene exactamente sus campos",
        ));
    }
    if slippage.get("model").and_then(Value::as_str)
        != Some(crate::repeat_slippage::SLIPPAGE_MODEL_STEPWISE)
    {
        return Err(reason("el modelo del generador no es el escalonado"));
    }
    if slippage.get("step_units").and_then(Value::as_u64)
        != Some(crate::repeat_slippage::SLIPPAGE_STEP_UNITS)
    {
        return Err(reason("el paso del generador no es de una unidad completa"));
    }
    let mean = slippage
        .get("mean_events")
        .and_then(Value::as_f64)
        .ok_or_else(|| reason("la media de pasos no es un decimal"))?;
    // **Mitad equivalente** (DT-001, tanda 6): `!mean.is_finite()` no decide nunca. Con
    // `serde_json` y `arbitrary_precision`, `as_f64` devuelve `None` para un número
    // que no cabe en un `f64` finito (`1e999`), así que un decimal no finito no
    // llega aquí: lo rechaza antes la lectura del decimal (caso «no cabe en un
    // decimal finito» de `tests/results_repeat_guards.rs`).
    if !mean.is_finite() || mean < 0.0 {
        return Err(reason("la media de pasos no es un decimal no negativo"));
    }
    let bias = slippage
        .get("expansion_bias")
        .and_then(Value::as_f64)
        .ok_or_else(|| reason("el sesgo de expansión no es un decimal"))?;
    // **Mitad equivalente** (DT-001, tanda 6): `!bias.is_finite()` no decide nunca. Con
    // `serde_json` y `arbitrary_precision`, `as_f64` devuelve `None` para un número
    // que no cabe en un `f64` finito (`1e999`), así que un decimal no finito no
    // llega aquí: lo rechaza antes la lectura del decimal (caso «no cabe en un
    // decimal finito» de `tests/results_repeat_guards.rs`).
    if !bias.is_finite() || !(0.0..=1.0).contains(&bias) {
        return Err(reason("el sesgo de expansión no pertenece a [0,1]"));
    }
    for (field, expected) in [
        ("algorithm", crate::repeat_slippage::SLIPPAGE_ALGORITHM),
        (
            "count_algorithm",
            crate::repeat_slippage::SLIPPAGE_COUNT_ALGORITHM,
        ),
        (
            "bias_algorithm",
            crate::repeat_slippage::SLIPPAGE_BIAS_ALGORITHM,
        ),
        ("rng_scope", crate::repeat_slippage::SLIPPAGE_SCOPE),
        (
            "rng_scope_catalog_version",
            crate::repeat_slippage::SLIPPAGE_SCOPE_CATALOG_VERSION,
        ),
    ] {
        if slippage.get(field).and_then(Value::as_str) != Some(expected) {
            return Err(reason(
                "una versión o un ámbito del generador no es el normativo",
            ));
        }
    }
    let limitations = slippage
        .get("limitations")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("las limitaciones del generador no son una lista"))?;
    if limitations.len() != crate::repeat_slippage::SLIPPAGE_LIMITATIONS.len()
        || limitations
            .iter()
            .zip(crate::repeat_slippage::SLIPPAGE_LIMITATIONS)
            .any(|(published, expected)| published.as_str() != Some(expected))
    {
        return Err(reason(
            "las limitaciones del generador no son las tres declaradas",
        ));
    }
    if slippage
        .get("lineages")
        .and_then(Value::as_u64)
        .is_none_or(|lineages| lineages == 0)
    {
        return Err(reason(
            "los linajes del generador no son un entero positivo",
        ));
    }
    let drawn = slippage
        .get("drawn_events")
        .and_then(Value::as_u64)
        .ok_or_else(|| reason("los pasos sorteados no son un entero"))?;
    let applied = slippage
        .get("applied_events")
        .and_then(Value::as_u64)
        .ok_or_else(|| reason("los pasos aplicados no son un entero"))?;
    let unapplied = slippage
        .get("unapplied_events")
        .and_then(Value::as_u64)
        .ok_or_else(|| reason("los pasos no aplicados no son un entero"))?;
    if applied.checked_add(unapplied) != Some(drawn) {
        return Err(reason(
            "los pasos aplicados y los no aplicados no suman los sorteados",
        ));
    }
    Ok(())
}

/// Comprueba la forma de la contabilidad de tracto.
///
/// Aquí solo se juzga lo que el documento puede decir de sí mismo: que las seis
/// cifras existan, que cada total sea la suma de sus dos términos y que lo
/// realizado no pase de la cota. **Que lo realizado sea lo que los ficheros
/// llevan no se puede comprobar desde el manifiesto**, y no se finge que sí:
/// eso lo hace el juez que relee el `truth.jsonl` y el VCF.
fn validate_repeat_tract_output(value: &Value) -> Result<(), &'static str> {
    let accounting = value
        .as_object()
        .ok_or_else(|| reason("la contabilidad de tracto no es un objeto"))?;
    const FIELDS: [&str; 6] = [
        "truth_tract_bases_bound",
        "vcf_tract_bases_bound",
        "total_tract_bases_bound",
        "realized_truth_tract_bases",
        "realized_vcf_tract_bases",
        "realized_total_tract_bases",
    ];
    if accounting.len() != FIELDS.len()
        || accounting.keys().any(|key| !FIELDS.contains(&key.as_str()))
    {
        return Err(reason(
            "la contabilidad de tracto no tiene exactamente sus campos",
        ));
    }
    let read = |key: &str| {
        accounting
            .get(key)
            .and_then(Value::as_u64)
            .ok_or_else(|| reason("una cifra de la contabilidad de tracto no es un entero"))
    };
    let truth_bound = read("truth_tract_bases_bound")?;
    let vcf_bound = read("vcf_tract_bases_bound")?;
    let total_bound = read("total_tract_bases_bound")?;
    let truth = read("realized_truth_tract_bases")?;
    let vcf = read("realized_vcf_tract_bases")?;
    let total = read("realized_total_tract_bases")?;
    if truth_bound.checked_add(vcf_bound) != Some(total_bound) {
        return Err(reason("la cota total no es la suma de sus dos términos"));
    }
    if truth.checked_add(vcf) != Some(total) {
        return Err(reason(
            "el total realizado no es la suma de sus dos términos",
        ));
    }
    if truth > truth_bound || vcf > vcf_bound {
        return Err(reason("las bases de tracto realizadas superan su cota"));
    }
    Ok(())
}

fn validate_repeat_admission(value: &Value) -> Result<(), &'static str> {
    let admission = value
        .as_object()
        .ok_or_else(|| reason("unos mínimos de admisión no son un objeto"))?;
    const FIELDS: [&str; 2] = ["min_purity", "min_longest_run_units"];
    if admission.len() != FIELDS.len()
        || admission.keys().any(|key| !FIELDS.contains(&key.as_str()))
    {
        return Err(reason(
            "unos mínimos de admisión no tienen exactamente sus campos",
        ));
    }
    let purity = admission
        .get("min_purity")
        .and_then(Value::as_f64)
        .ok_or_else(|| reason("la pureza mínima no es un decimal"))?;
    // **Mitad equivalente** (DT-001, tanda 6): `!purity.is_finite()` no decide nunca. Con
    // `serde_json` y `arbitrary_precision`, `as_f64` devuelve `None` para un número
    // que no cabe en un `f64` finito (`1e999`), así que un decimal no finito no
    // llega aquí: lo rechaza antes la lectura del decimal (caso «no cabe en un
    // decimal finito» de `tests/results_repeat_guards.rs`).
    if !purity.is_finite() || !(0.0..=1.0).contains(&purity) {
        return Err(reason("la pureza mínima no es finita ni pertenece a [0,1]"));
    }
    if admission
        .get("min_longest_run_units")
        .and_then(Value::as_u64)
        .unwrap_or(0)
        == 0
    {
        return Err(reason("la tirada mínima no es un entero positivo"));
    }
    Ok(())
}

/// Valida un alelo publicado y devuelve sus copias realizadas.
fn validate_repeat_allele(value: &Value, drawn: u64) -> Result<u64, &'static str> {
    let allele = value
        .as_object()
        .ok_or_else(|| reason("un alelo publicado no es un objeto"))?;
    const FIELDS: [&str; 15] = [
        "sequence",
        "origin",
        "declared_frequency",
        "effective_frequency",
        "realized_frequency",
        "realized_copies",
        "units",
        "purity",
        "longest_run_units",
        "repeat_sequence_count",
        "block_motifs",
        "block_motif_lengths",
        "block_unit_counts",
        "block_bases",
        "interruptions",
    ];
    // Un alelo absorbido o `direct_event` lleva además su `variant_id` y
    // `null` en las frecuencias declarada y efectiva (decidido el 03/11/2026).
    let by_population = matches!(
        allele.get("origin").and_then(Value::as_str),
        Some("population_snvs" | "direct_event")
    );
    let expected_fields = FIELDS.len() + usize::from(by_population);
    if allele.len() != expected_fields
        || allele
            .keys()
            .any(|key| !FIELDS.contains(&key.as_str()) && !(by_population && key == "variant_id"))
    {
        return Err(reason("un alelo publicado no tiene exactamente sus campos"));
    }
    if by_population
        && (!allele
            .get("variant_id")
            .and_then(Value::as_str)
            .is_some_and(|id| !id.is_empty())
            || !allele.get("declared_frequency").is_some_and(Value::is_null)
            || !allele
                .get("effective_frequency")
                .is_some_and(Value::is_null))
    {
        return Err(reason(
            "un alelo absorbido o direct_event no lleva su variant_id o no lleva null en sus \
             frecuencias",
        ));
    }
    if !allele
        .get("sequence")
        .and_then(Value::as_str)
        .is_some_and(|sequence| !sequence.is_empty() && sequence.bytes().all(is_repeat_allele_base))
    {
        return Err(reason("la secuencia del alelo no son bases"));
    }
    if !matches!(
        allele.get("origin").and_then(Value::as_str),
        Some("declared" | "generated" | "population_snvs" | "direct_event")
    ) {
        return Err(reason(
            "el origen del alelo no es declarado, generado, population_snvs ni direct_event",
        ));
    }
    let proportions: &[&str] = if by_population {
        &["purity"]
    } else {
        &["declared_frequency", "effective_frequency", "purity"]
    };
    for field in proportions {
        let value = allele
            .get(*field)
            .and_then(Value::as_f64)
            .ok_or_else(|| reason("una proporción del alelo no es un decimal"))?;
        // **Mitad equivalente** (DT-001, tanda 6): `!value.is_finite()` no decide nunca. Con
        // `serde_json` y `arbitrary_precision`, `as_f64` devuelve `None` para un número
        // que no cabe en un `f64` finito (`1e999`), así que un decimal no finito no
        // llega aquí: lo rechaza antes la lectura del decimal (caso «no cabe en un
        // decimal finito» de `tests/results_repeat_guards.rs`).
        if !value.is_finite() || !(0.0..=1.0).contains(&value) {
            return Err(reason(
                "una proporción del alelo no es finita ni pertenece a [0,1]",
            ));
        }
    }
    let units = allele
        .get("units")
        .and_then(Value::as_f64)
        .ok_or_else(|| reason("las unidades del alelo no son un decimal"))?;
    // **Mitad equivalente** (DT-001, tanda 6): `!units.is_finite()` no decide nunca. Con
    // `serde_json` y `arbitrary_precision`, `as_f64` devuelve `None` para un número
    // que no cabe en un `f64` finito (`1e999`), así que un decimal no finito no
    // llega aquí: lo rechaza antes la lectura del decimal (caso «no cabe en un
    // decimal finito» de `tests/results_repeat_guards.rs`).
    if !units.is_finite() || units <= 0.0 {
        return Err(reason("las unidades del alelo no son un decimal positivo"));
    }
    if allele
        .get("longest_run_units")
        .and_then(Value::as_u64)
        .is_none()
    {
        return Err(reason("la tirada más larga del alelo no es un entero"));
    }
    let copies = allele
        .get("realized_copies")
        .and_then(Value::as_u64)
        .ok_or_else(|| reason("las copias realizadas del alelo no son un entero"))?;
    if copies > drawn {
        return Err(reason(
            "un alelo recibió más copias que las sorteadas del locus",
        ));
    }
    // **La misma comparación que el documento vecino**: bit a bit contra
    // copias realizadas entre copias sorteadas. Sin sorteo no hay proporción, y
    // publicar un cero afirmaría una medida que no se hizo.
    // **Inalcanzable** (DT-001, tanda 6): `realized_frequency` figura en `FIELDS`, y el cierre
    // de campos del principio de esta función exige las quince claves, de modo
    // que no puede faltar sin que ese cierre rechace antes.
    let realized = allele
        .get("realized_frequency")
        .ok_or_else(|| reason("falta la frecuencia realizada del alelo"))?;
    if drawn == 0 {
        if !realized.is_null() {
            return Err(reason(
                "sin copias sorteadas la frecuencia realizada tiene que ser nula",
            ));
        }
    } else {
        let realized = realized
            .as_f64()
            .ok_or_else(|| reason("la frecuencia realizada del alelo no es un decimal"))?;
        let expected = copies as f64 / drawn as f64;
        if realized.to_bits() != expected.to_bits() {
            return Err(reason(
                "la frecuencia realizada no es las copias realizadas entre las sorteadas",
            ));
        }
    }
    let count = allele
        .get("repeat_sequence_count")
        .and_then(Value::as_u64)
        .filter(|count| *count >= 1)
        .and_then(|count| usize::try_from(count).ok())
        .ok_or_else(|| reason("el recuento de secuencias repetidas no es un entero positivo"))?;
    let motifs = repeat_motif_list(allele.get("block_motifs"))?;
    let motif_lengths = repeat_u64_list(allele.get("block_motif_lengths"))?;
    let bases = repeat_u64_list(allele.get("block_bases"))?;
    let unit_counts = allele
        .get("block_unit_counts")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("las copias por bloque no son una lista"))?
        .iter()
        .map(|value| value.as_f64())
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| reason("una cifra de copias por bloque no es un decimal"))?;
    if motifs.len() != count
        || motif_lengths.len() != count
        || bases.len() != count
        || unit_counts.len() != count
    {
        return Err(reason(
            "las listas de bloque no miden lo que el recuento declara",
        ));
    }
    let mut total = 0_u64;
    for index in 0..count {
        if motifs[index].len() as u64 != motif_lengths[index] {
            return Err(reason(
                "la longitud de un motivo de bloque no es la de su secuencia",
            ));
        }
        if bases[index] == 0 {
            return Err(reason("un bloque sin bases no es un bloque"));
        }
        let derived = bases[index] as f64 / motif_lengths[index] as f64;
        // **Mitad equivalente** (DT-001, tanda 6): `!unit_counts[index].is_finite()` no decide nunca. Con
        // `serde_json` y `arbitrary_precision`, `as_f64` devuelve `None` para un número
        // que no cabe en un `f64` finito (`1e999`), así que un decimal no finito no
        // llega aquí: lo rechaza antes la lectura del decimal (caso «no cabe en un
        // decimal finito» de `tests/results_repeat_guards.rs`).
        if !unit_counts[index].is_finite()
            // `>` frente a `>=` es **equivalente en la práctica** (DT-001, tanda 6): no
            // hay un decimal de entrada cuya diferencia con lo derivado sea
            // exactamente la tolerancia. El suelo `max(1.0)` sí decide y tiene caso.
            || (unit_counts[index] - derived).abs() > 1e-9 * derived.max(1.0)
        {
            return Err(reason(
                "las copias de un bloque no son sus bases entre la longitud del motivo",
            ));
        }
        total = total
            .checked_add(bases[index])
            .ok_or_else(|| reason("las bases de los bloques desbordan"))?;
    }
    if total
        != allele
            .get("sequence")
            .and_then(Value::as_str)
            .unwrap_or_default()
            .len() as u64
    {
        return Err(reason(
            "las bases de los bloques no suman las de la secuencia del alelo",
        ));
    }
    for interruption in allele
        .get("interruptions")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("las interrupciones del alelo no son una lista"))?
    {
        let interruption = interruption
            .as_object()
            .ok_or_else(|| reason("una interrupción publicada no es un objeto"))?;
        const INTERRUPTION_FIELDS: [&str; 2] = ["offset", "length"];
        if interruption.len() != INTERRUPTION_FIELDS.len()
            || interruption
                .keys()
                .any(|key| !INTERRUPTION_FIELDS.contains(&key.as_str()))
        {
            return Err(reason(
                "una interrupción publicada no tiene exactamente sus campos",
            ));
        }
        if interruption.get("offset").and_then(Value::as_u64).is_none()
            || interruption
                .get("length")
                .and_then(Value::as_u64)
                .unwrap_or(0)
                == 0
        {
            return Err(reason(
                "una interrupción publicada no tiene desplazamiento y longitud válidos",
            ));
        }
    }
    Ok(copies)
}

fn repeat_motif_list(value: Option<&Value>) -> Result<Vec<&str>, &'static str> {
    let motifs = value
        .and_then(Value::as_array)
        .filter(|motifs| !motifs.is_empty())
        .ok_or_else(|| reason("una lista de motivos está ausente o vacía"))?
        .iter()
        .map(Value::as_str)
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| reason("un motivo publicado no es texto"))?;
    if motifs
        .iter()
        .any(|motif| motif.is_empty() || !motif.bytes().all(is_repeat_motif_base))
    {
        return Err(reason("un motivo publicado no son bases A, C, G o T"));
    }
    Ok(motifs)
}

fn repeat_u64_list(value: Option<&Value>) -> Result<Vec<u64>, &'static str> {
    value
        .and_then(Value::as_array)
        .filter(|values| !values.is_empty())
        .ok_or_else(|| reason("una lista de enteros está ausente o vacía"))?
        .iter()
        .map(Value::as_u64)
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| reason("un entero publicado no lo es"))
}

const fn is_repeat_motif_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

const fn is_repeat_allele_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T' | b'N')
}

pub(crate) fn parse_general_manifest_bytes(
    path: &Path,
    bytes: &[u8],
) -> Result<Vec<ArtifactRecord>, Diagnostic> {
    let schema_version = serde_json::from_slice::<Value>(bytes)
        .ok()
        .and_then(|document| {
            document
                .get("schema_version")
                .and_then(Value::as_str)
                .map(str::to_owned)
        });
    parse_general_manifest_bytes_unretagged(path, bytes).map_err(|error| {
        if is_supported_general_manifest_version(schema_version.as_deref()) {
            retag_format_schema(
                error,
                general_manifest_schema_file_for(schema_version.as_deref()),
            )
        } else {
            error
        }
    })
}

fn parse_general_manifest_bytes_unretagged(
    path: &Path,
    bytes: &[u8],
) -> Result<Vec<ArtifactRecord>, Diagnostic> {
    let document: Value = serde_json::from_slice(bytes)
        .map_err(|error| manifest_error(path, format!("JSON no legible: {error}")))?;
    let object = document
        .as_object()
        .ok_or_else(|| manifest_error(path, "la raíz no es un objeto"))?;
    let schema_version = object.get("schema_version").and_then(Value::as_str);
    if !is_supported_general_manifest_version(schema_version) {
        return Err(manifest_error_for_schema(
            path,
            general_manifest_schema_file_for(schema_version),
            format!(
                "versión de manifiesto no admitida: {schema_version:?}; se admiten exclusivamente \"{GENERAL_MANIFEST_SCHEMA_VERSION}\" ({}) y \"{GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS}\" ({})",
                general_manifest_schema_file_for(Some(GENERAL_MANIFEST_SCHEMA_VERSION)),
                general_manifest_schema_file_for(Some(
                    GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS
                )),
            ),
        ));
    }
    const FIELDS: [&str; 16] = [
        "manifest_kind",
        "schema_version",
        "execution_id",
        "state",
        "configuration_input",
        "effective_config_artifact_id",
        "references",
        "reference_reductions",
        "population_snvs",
        "vcf_outputs",
        "authorizations",
        "output_categories",
        "artifacts",
        "diagnostics",
        "events",
        "technical_events",
    ];
    // La sección de repeticiones **pertenece a la versión 6 y solo a ella**: su
    // presencia en un documento v4 y su ausencia en uno v6 son errores de
    // forma, no un campo opcional. Se añade a la lista cerrada según la versión
    // que el documento declara, no según si aparece.
    let mut fields = FIELDS.to_vec();
    if schema_version == Some(GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS) {
        fields.push("repeat_loci");
        // La inserción de tractos exige loci, de modo que su sección solo
        // puede vivir en la versión 6; es opcional dentro de ella (DTC-098).
        fields.push("reference_insertion");
    }
    validate_closed_object(object, &fields, "manifest.json", path).map_err(|error| {
        retag_format_schema(error, general_manifest_schema_file_for(schema_version))
    })?;
    if object.get("manifest_kind").and_then(Value::as_str) != Some("gps_execution_manifest") {
        return Err(manifest_error(path, "clase o versión incompatible"));
    }
    if schema_version == Some(GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS) {
        let section = object.get("repeat_loci").ok_or_else(|| {
            repeat_section_error(path, "la versión 6 exige la sección repeat_loci")
        })?;
        // Con la sección de microsatélites, que se ve en el manifiesto porque
        // lista el catálogo, la lista de loci lleva solo los declarados y
        // puede quedar vacía (entrega 4 bis). En un paquete fallido que no
        // conserva la unidad genotípica, el catálogo no se conserva y la
        // lista registra los declarados, que pueden no ser ninguno (DTC-045).
        let lists_catalog = object
            .get("artifacts")
            .and_then(Value::as_array)
            .is_some_and(|artifacts| {
                artifacts.iter().any(|artifact| {
                    artifact.get("kind").and_then(Value::as_str) == Some("repeat_catalog_tsv")
                })
            });
        let failed = object.get("state").and_then(Value::as_str) == Some("failed");
        validate_repeat_loci_section(section, lists_catalog || failed)
            .map_err(|detail| repeat_section_error_from_reason(path, detail))?;
    }
    required_non_empty_text(object, "execution_id", path)?;
    let state = match object.get("state").and_then(Value::as_str) {
        Some("complete") => UnitState::Complete,
        Some("failed") => UnitState::Failed,
        _ => return Err(manifest_error(path, "estado de ejecución inválido")),
    };

    let values = required_array(object, "artifacts", path)?;
    let mut ids = BTreeSet::new();
    let mut paths = BTreeSet::new();
    let mut records = Vec::with_capacity(values.len());
    for value in values {
        let record = validate_artifact(value, path)?;
        if !ids.insert(record.id.clone()) || !paths.insert(record.path.clone()) {
            return Err(manifest_error(path, "ID o ruta de artefacto repetidos"));
        }
        records.push(record);
    }
    let catalog = records
        .iter()
        .map(|record| (record.id.as_str(), record.kind.as_str()))
        .collect::<BTreeMap<_, _>>();
    // Una ejecución completa publica siempre la verdad. Una fallida puede
    // conservarla con el resto de su unidad genotípica (DT-038), y entonces
    // rige el mismo contrato de clase, ruta y categoría `minimum`.
    let truth_expected = state == UnitState::Complete || catalog.contains_key("truth-jsonl");
    if truth_expected {
        require_truth_artifact(&records, path)?;
    }

    let configuration_input = object
        .get("configuration_input")
        .ok_or_else(|| manifest_error(path, "falta configuration_input"))?;
    let configuration_artifact_id = match configuration_input {
        Value::Null => None,
        Value::Object(value) => Some(validate_configuration_input(value, &catalog, path)?),
        _ => return Err(manifest_error(path, "configuration_input inválido")),
    };
    let effective_id = optional_text(object, "effective_config_artifact_id", path)?;
    if let Some(id) = effective_id {
        require_artifact_kind(&catalog, id, "effective_config", path)?;
    }
    let references =
        validate_references(required_array(object, "references", path)?, &catalog, path)?;
    let vcf_requested = validate_vcf_outputs(
        required_array(object, "vcf_outputs", path)?,
        &catalog,
        &references,
        schema_version == Some(GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS),
        path,
    )?;
    let reductions = validate_reference_reductions(
        required_array(object, "reference_reductions", path)?,
        &catalog,
        &references,
        path,
    )?;
    let insertion = object
        .get("reference_insertion")
        .map(|value| validate_manifest_reference_insertion(value, &catalog, &references, path))
        .transpose()?;
    let population_snvs =
        validate_manifest_population_snvs(object.get("population_snvs"), &catalog, path)?;
    let events = validate_manifest_events(object.get("events"), &records, &catalog, path)?;
    validate_manifest_technical_events(
        required_array(object, "technical_events", path)?,
        &events,
        effective_id,
        &records,
        schema_version == Some(GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS),
        path,
    )?;
    validate_manifest_authorizations(object.get("authorizations"), path)?;
    if let Some(id) = population_snvs.as_deref() {
        let declared = object
            .get("population_snvs")
            .and_then(Value::as_object)
            .and_then(|link| link.get("metadata_sha256"))
            .and_then(Value::as_str);
        let observed = records
            .iter()
            .find(|artifact| artifact.id == id)
            .map(|artifact| artifact.digest.as_str());
        if declared != observed {
            return Err(manifest_error(
                path,
                "population_snvs.metadata_sha256 no coincide con el artefacto",
            ));
        }
    }
    let mut expected_minimum = BTreeSet::new();
    if let Some(id) = configuration_artifact_id.as_deref() {
        expected_minimum.insert(id);
    }
    if let Some(id) = effective_id {
        expected_minimum.insert(id);
    }
    if let Some(id) = population_snvs.as_deref() {
        expected_minimum.insert(id);
        require_artifact_kind(&catalog, "population-snvs-tsv", "population_snvs_tsv", path)?;
        expected_minimum.insert("population-snvs-tsv");
    }
    // El catálogo de microsatélites (REQ-MAN-98) viaja en pareja, con la
    // tabla de alelos de los detectados (entrega 4 bis), y los tres son parte
    // del mínimo; su presencia la ata a la sección el juez del catálogo.
    if catalog.contains_key("repeat-catalog-metadata")
        || catalog.contains_key("repeat-catalog-tsv")
        || catalog.contains_key("repeat-alleles-tsv")
    {
        require_artifact_kind(
            &catalog,
            "repeat-catalog-metadata",
            "repeat_catalog_metadata",
            path,
        )?;
        require_artifact_kind(&catalog, "repeat-catalog-tsv", "repeat_catalog_tsv", path)?;
        require_artifact_kind(&catalog, "repeat-alleles-tsv", "repeat_alleles_tsv", path)?;
        expected_minimum.insert("repeat-catalog-metadata");
        expected_minimum.insert("repeat-catalog-tsv");
        expected_minimum.insert("repeat-alleles-tsv");
    }
    if truth_expected {
        expected_minimum.insert("truth-jsonl");
    }
    if !events.is_empty() {
        expected_minimum.extend(
            records
                .iter()
                .filter(|artifact| artifact.kind == "fastq" || artifact.kind == "event_manifest")
                .map(|artifact| artifact.id.as_str()),
        );
    }
    for (reference_id, artifact_id) in &references {
        if !reductions.derived_reference_ids.contains(reference_id) {
            expected_minimum.insert(artifact_id.as_str());
        }
    }
    // El mapa de la referencia final es parte del mínimo, como su FASTA: sin
    // él la simulación no puede relacionarse con el genoma suministrado.
    if let Some(insertion) = &insertion {
        expected_minimum.insert(insertion.map_artifact_id.as_str());
    }
    validate_output_categories(
        required_object(object, "output_categories", path)?,
        &catalog,
        &expected_minimum,
        &reductions
            .requested_artifact_ids
            .union(&vcf_requested)
            .cloned()
            .collect(),
        path,
    )?;
    let diagnostics = required_array(object, "diagnostics", path)?;
    validate_diagnostics(diagnostics, "3", path)?;

    match state {
        UnitState::Complete => {
            // Rama propia, y no una condición más de la de abajo: así la
            // puerta de cobertura la cuenta por separado.
            if insertion
                .as_ref()
                .is_some_and(|insertion| insertion.state != UnitState::Complete)
            {
                return Err(manifest_error(
                    path,
                    "una ejecución complete exige que su referencia final por inserción esté complete",
                ));
            }
            if configuration_input.is_null()
                || effective_id.is_none()
                || required_array(object, "references", path)?.is_empty()
                || reductions
                    .states
                    .iter()
                    .any(|state| *state != UnitState::Complete)
                || !diagnostics.is_empty()
                || events
                    .iter()
                    .any(|(_, state, _)| *state != UnitState::Complete)
            {
                return Err(manifest_error(
                    path,
                    "una ejecución complete exige entrada, configuración efectiva, referencia y ningún diagnóstico",
                ));
            }
        }
        UnitState::Failed => {
            if diagnostics.is_empty() {
                return Err(manifest_error(
                    path,
                    "una ejecución failed exige al menos un diagnóstico",
                ));
            }
        }
        UnitState::Incomplete => unreachable!("manifest parser never constructs incomplete"),
    }
    Ok(records)
}

fn require_truth_artifact(records: &[ArtifactRecord], path: &Path) -> Result<(), Diagnostic> {
    let Some(truth) = records.iter().find(|artifact| artifact.id == "truth-jsonl") else {
        return Err(manifest_error(
            path,
            "falta el artefacto obligatorio truth-jsonl",
        ));
    };
    if truth.kind != "truth_jsonl" || truth.path != "outputs/truth.jsonl" {
        return Err(manifest_error(
            path,
            "truth-jsonl debe tener clase truth_jsonl y ruta outputs/truth.jsonl",
        ));
    }
    Ok(())
}

fn validate_output_categories(
    object: &serde_json::Map<String, Value>,
    catalog: &BTreeMap<&str, &str>,
    expected_minimum: &BTreeSet<&str>,
    expected_requested: &BTreeSet<String>,
    path: &Path,
) -> Result<(), Diagnostic> {
    const FIELDS: [&str; 4] = ["minimum", "defaulted", "requested", "disabled"];
    validate_closed_object(object, &FIELDS, "output_categories", path)?;
    let mut categories = BTreeMap::new();
    let mut globally_classified = BTreeSet::new();
    for field in FIELDS {
        let mut ids = BTreeSet::new();
        for value in required_array(object, field, path)? {
            let id = value
                .as_str()
                .filter(|id| !id.is_empty())
                .ok_or_else(|| manifest_error(path, format!("{field} contiene un ID inválido")))?;
            if !catalog.contains_key(id) {
                return Err(manifest_error(
                    path,
                    format!("la categoría {field} enlaza un artefacto ausente: {id}"),
                ));
            }
            if !ids.insert(id) {
                return Err(manifest_error(
                    path,
                    format!("el artefacto {id} se repite en {field}"),
                ));
            }
            if !globally_classified.insert(id) {
                return Err(manifest_error(
                    path,
                    format!("el artefacto {id} aparece en más de una categoría"),
                ));
            }
        }
        categories.insert(field, ids);
    }
    if !categories["defaulted"].is_empty() || !categories["disabled"].is_empty() {
        return Err(manifest_error(
            path,
            "defaulted y disabled deben estar vacías en F1",
        ));
    }
    let expected_requested = expected_requested
        .iter()
        .map(String::as_str)
        .collect::<BTreeSet<_>>();
    if !expected_minimum.is_disjoint(&expected_requested) {
        return Err(manifest_error(
            path,
            "un mismo artefacto no puede tener simultáneamente rol minimum y requested",
        ));
    }
    if categories["minimum"] != *expected_minimum || categories["requested"] != expected_requested {
        return Err(manifest_error(
            path,
            "minimum/requested no coinciden con los roles normativos de F1",
        ));
    }
    let expected_catalog = expected_minimum
        .iter()
        .copied()
        .chain(expected_requested.iter().copied())
        .collect::<BTreeSet<_>>();
    if expected_catalog != catalog.keys().copied().collect::<BTreeSet<_>>() {
        return Err(manifest_error(
            path,
            "el catálogo contiene un artefacto sin rol de salida permitido en F1",
        ));
    }
    Ok(())
}

fn validate_manifest_events(
    value: Option<&Value>,
    records: &[ArtifactRecord],
    catalog: &BTreeMap<&str, &str>,
    path: &Path,
) -> Result<Vec<(String, UnitState, String)>, Diagnostic> {
    let Some(value) = value else {
        return Ok(Vec::new());
    };
    let values = value
        .as_array()
        .ok_or_else(|| manifest_error(path, "events no es una lista"))?;
    let mut previous = None;
    let mut links = Vec::with_capacity(values.len());
    for value in values {
        let object = value
            .as_object()
            .ok_or_else(|| manifest_error(path, "un enlace de evento no es objeto"))?;
        const FIELDS: [&str; 3] = ["event_id", "state", "manifest_artifact_id"];
        validate_closed_object(object, &FIELDS, "events[]", path)?;
        let event_id = required_non_empty_text(object, "event_id", path)?;
        // **Casi redundante con la segunda lectura del identificador, unas líneas más abajo** (DT-001, tanda 9):
        // dan el mismo rechazo con el mismo texto, pero lo que hay entre ellas (el orden y el estado) puede
        // rechazar antes con otro motivo; esta lectura es la que manda cuando el identificador y el estado son
        // inválidos a la vez (caso en `the_event_links_are_judged`). La segunda, en cambio, es inalcanzable.
        EventId::parse(event_id.to_owned(), "manifest.events")
            .map_err(|error| manifest_error(path, error.render_human()))?;
        if previous.is_some_and(|previous: &str| previous >= event_id) {
            return Err(manifest_error(path, "events no está ordenado por event_id"));
        }
        previous = Some(event_id);
        let state = match required_non_empty_text(object, "state", path)? {
            "complete" => UnitState::Complete,
            "failed" => UnitState::Failed,
            _ => return Err(manifest_error(path, "estado de evento inválido")),
        };
        let artifact_id = required_non_empty_text(object, "manifest_artifact_id", path)?;
        require_artifact_kind(catalog, artifact_id, "event_manifest", path)?;
        // Inalcanzable, esta búsqueda: `require_artifact_kind`, justo arriba, ya exigió que el enlace esté en el
        // catálogo (que se construyó de estos mismos registros). Y, de la misma manera, la segunda lectura del
        // identificador del evento, que ya se leyó con éxito unas líneas más arriba.
        let artifact = records
            .iter()
            .find(|artifact| artifact.id == artifact_id)
            .ok_or_else(|| manifest_error(path, "manifiesto de evento ausente"))?;
        let expected_path = event_manifest_relative_path(
            &EventId::parse(event_id.to_owned(), "manifest.events")
                .map_err(|error| manifest_error(path, error.render_human()))?,
        );
        if artifact.path != expected_path.to_string_lossy() {
            return Err(manifest_error(
                path,
                "la ruta del manifiesto de evento no es canónica",
            ));
        }
        links.push((event_id.to_owned(), state, artifact_id.to_owned()));
    }
    Ok(links)
}

fn validate_manifest_technical_events(
    values: &[Value],
    events: &[(String, UnitState, String)],
    effective_id: Option<&str>,
    records: &[ArtifactRecord],
    with_repeats: bool,
    path: &Path,
) -> Result<(), Diagnostic> {
    if values.len() != events.len() {
        return Err(manifest_error(
            path,
            "technical_events no coincide con events",
        ));
    }
    for (value, (event_id, _, manifest_id)) in values.iter().zip(events) {
        let object = value
            .as_object()
            .ok_or_else(|| manifest_error(path, "technical_event inválido"))?;
        const FIELDS: [&str; 7] = [
            "event_id",
            "effective_config",
            "profile",
            "rng_catalog",
            "id_catalog",
            "artifacts",
            "event_manifest",
        ];
        validate_closed_object(object, &FIELDS, "technical_events[]", path)?;
        let amplified = object.get("profile")
            == Some(&json!({
                "id": crate::technical_profile::GPS_HISEQX_PCR_PE150_V1,
                "sha256": crate::technical_profile::GPS_HISEQX_PCR_PE150_SHA256,
            }));
        if required_non_empty_text(object, "event_id", path)? != event_id
            || !(amplified
                || object.get("profile")
                    == Some(&json!({
                        "id": crate::technical_profile::GPS_HISEQX_PCRFREE_PE150_V1,
                        "sha256": crate::technical_profile::GPS_HISEQX_PCRFREE_PE150_SHA256,
                    })))
            || !matches!(
                object.get("rng_catalog").and_then(Value::as_str),
                Some(
                    crate::randomness::F4_TECHNICAL_RNG_CATALOG_V3
                        | crate::randomness::F4_TECHNICAL_RNG_CATALOG_V4
                        | crate::randomness::F4_TECHNICAL_RNG_CATALOG_V5
                        | crate::randomness::F4_TECHNICAL_RNG_CATALOG_V6
                )
            )
            || object.get("id_catalog") != Some(&f4_id_catalog_value())
        {
            return Err(manifest_error(path, "inventario técnico F4 incompatible"));
        }
        // El catálogo va atado al perfil y a la versión, como en la
        // configuración efectiva (DT-041, 12/10/2026): sin PCR, el v3 o el v4
        // del tartamudeo de base; con PCR, el v5 de la amplificación o el v6
        // del tartamudeo clonal. El v4 y el v6 solo existen con loci de
        // repetición en el catálogo final, que son los que publican la versión
        // 6 del manifiesto. Y con PCR y loci **siempre** hay tartamudeo clonal
        // (la configuración exige el tartamudeo de base con loci y PCR, y con
        // la sección de microsatélites el clonal se desconecta si el catálogo
        // se queda vacío), de modo que en la versión 6 con PCR solo cabe el v6
        // y el v5 es exclusivo de la 4 (DTC-092). Es lo mismo que fijan los
        // esquemas de las dos versiones.
        let catalog_matches = match object.get("rng_catalog").and_then(Value::as_str) {
            Some(crate::randomness::F4_TECHNICAL_RNG_CATALOG_V3) => !amplified,
            Some(crate::randomness::F4_TECHNICAL_RNG_CATALOG_V4) => !amplified && with_repeats,
            Some(crate::randomness::F4_TECHNICAL_RNG_CATALOG_V5) => amplified && !with_repeats,
            _ => amplified && with_repeats,
        };
        if !catalog_matches {
            return Err(manifest_error(
                path,
                "el catálogo de azar del inventario técnico no corresponde a su perfil o a la versión del manifiesto",
            ));
        }
        validate_embedded_artifact(object.get("effective_config"), effective_id, records, path)?;
        validate_embedded_artifact(
            object.get("event_manifest"),
            Some(manifest_id),
            records,
            path,
        )?;
        let artifacts = object
            .get("artifacts")
            .and_then(Value::as_object)
            .ok_or_else(|| manifest_error(path, "artefactos técnicos agregados inválidos"))?;
        validate_closed_object(
            artifacts,
            &["chimera"],
            "technical_events[].artifacts",
            path,
        )?;
        // Redundante con la comprobación de abajo (DT-001, tanda 9): un resumen que no es objeto, tratado como
        // objeto vacío, no tiene `rate` y lo rechaza la condición siguiente con **el mismo texto**.
        let chimera = artifacts
            .get("chimera")
            .and_then(Value::as_object)
            .ok_or_else(|| manifest_error(path, "resumen de quimera inválido"))?;
        validate_closed_object(
            chimera,
            &["rate", "realized_pairs"],
            "technical_events[].artifacts.chimera",
            path,
        )?;
        let rate = chimera.get("rate").and_then(Value::as_f64);
        let realized_pairs = chimera.get("realized_pairs").and_then(Value::as_u64);
        if !matches!(rate, Some(rate) if rate.is_finite() && (0.0..=1.0).contains(&rate))
            || realized_pairs.is_none()
            || (rate == Some(0.0) && realized_pairs != Some(0))
        {
            return Err(manifest_error(path, "resumen de quimera inválido"));
        }
    }
    Ok(())
}

fn validate_embedded_artifact(
    value: Option<&Value>,
    expected_id: Option<&str>,
    records: &[ArtifactRecord],
    path: &Path,
) -> Result<(), Diagnostic> {
    match (value, expected_id) {
        (Some(Value::Null), None) => Ok(()),
        (Some(value), Some(expected_id))
            if value
                == &records
                    .iter()
                    .find(|record| record.id == expected_id)
                    .map_or(Value::Null, ArtifactRecord::to_json) =>
        {
            Ok(())
        }
        _ => Err(manifest_error(
            path,
            "artefacto técnico embebido no coincide con el catálogo",
        )),
    }
}

fn validate_manifest_population_snvs(
    value: Option<&Value>,
    catalog: &BTreeMap<&str, &str>,
    path: &Path,
) -> Result<Option<String>, Diagnostic> {
    let Some(value) = value else { return Ok(None) };
    if value.is_null() {
        return Ok(None);
    }
    let object = value
        .as_object()
        .ok_or_else(|| manifest_error(path, "population_snvs inválido"))?;
    // Los dos últimos solo aparecen cuando hay algo que publicar.
    const FIELDS: [&str; 6] = [
        "mode",
        "metadata_sha256",
        "metadata_artifact_id",
        "normalization_audit",
        "initial_population_statistics",
        "generated_indels",
    ];
    validate_closed_object(object, &FIELDS, "population_snvs", path)?;
    let mode = match object.get("mode").and_then(Value::as_str) {
        Some(mode @ ("supplied" | "generated" | "reuse")) => mode,
        _ => return Err(manifest_error(path, "population_snvs.mode inválido")),
    };
    // El bloque de la tabla de *indels* es de una matriz **generada** y es un
    // objeto; lo que dice lo juzga el juez físico contra la configuración y
    // el TSV (`validate_generated_indels_link`).
    if let Some(indels) = object.get("generated_indels")
        && (mode != "generated" || !indels.is_object())
    {
        return Err(manifest_error(
            path,
            "population_snvs.generated_indels solo cabe, como objeto, en una matriz generada",
        ));
    }
    let digest = required_non_empty_text(object, "metadata_sha256", path)?;
    if digest.len() != 64
        || !digest
            .bytes()
            .all(|byte| byte.is_ascii_hexdigit() && !byte.is_ascii_uppercase())
    {
        return Err(manifest_error(
            path,
            "population_snvs.metadata_sha256 inválido",
        ));
    }
    validate_serialized_normalization_audit(
        object.get("normalization_audit"),
        "population_snvs.normalization_audit inválida",
    )
    .map_err(|detail| manifest_error_from_reason(path, detail))?;
    if let Some(statistics) = object.get("initial_population_statistics") {
        validate_initial_population_statistics(statistics)
            .map_err(|detail| manifest_error_from_reason(path, detail))?;
    }
    match (mode, object.get("metadata_artifact_id")) {
        ("reuse", None | Some(Value::Null)) => Ok(None),
        ("supplied" | "generated", Some(Value::String(id))) if !id.is_empty() => {
            require_artifact_kind(catalog, id, "population_snvs_metadata", path)?;
            Ok(Some(id.clone()))
        }
        _ => Err(manifest_error(
            path,
            "population_snvs.metadata_artifact_id inválido",
        )),
    }
}

fn validate_initial_population_statistics(value: &Value) -> Result<(), &'static str> {
    let object = value
        .as_object()
        .ok_or_else(|| reason("estadísticas iniciales inválidas"))?;
    const FIELDS: [&str; 4] = ["kind", "version", "provenance", "populations"];
    if object.len() != FIELDS.len() || object.keys().any(|field| !FIELDS.contains(&field.as_str()))
    {
        return Err(reason("estadísticas iniciales inválidas"));
    }
    if object.get("kind").and_then(Value::as_str) != Some("initial_population_statistics")
        || object.get("version").and_then(Value::as_str) != Some("1")
    {
        return Err(reason("estadísticas iniciales inválidas"));
    }
    let provenance = object
        .get("provenance")
        .and_then(Value::as_object)
        .ok_or_else(|| reason("procedencia de estadísticas iniciales inválida"))?;
    validate_initial_population_statistics_provenance(provenance)?;
    let populations = object
        .get("populations")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("estadísticas iniciales inválidas"))?;
    if populations.is_empty() {
        return Err(reason("estadísticas iniciales sin poblaciones"));
    }
    let mut population_ids = BTreeSet::new();
    for population in populations {
        validate_initial_population_statistics_population(population)?;
        // Inalcanzable: `validate_initial_population_statistics_population` (la línea de arriba) ya
        // rechazó una población cuyo `population_id` no sea un texto no vacío.
        // Intento ejecutado: `unreachable_physical_snv_guards_are_shadowed_by_other_checks`.
        let population_id = population
            .get("population_id")
            .and_then(Value::as_str)
            .ok_or_else(|| reason("población estadística inválida"))?;
        if !population_ids.insert(population_id) {
            return Err(reason("población estadística repetida"));
        }
    }
    Ok(())
}

fn validate_initial_population_statistics_provenance(
    provenance: &serde_json::Map<String, Value>,
) -> Result<(), &'static str> {
    const FIELDS: [&str; 6] = [
        "matrix_reference_id",
        "matrix_reference_fingerprint",
        "matrix_canonical_tsv_sha256",
        "genotype_algorithms",
        "missing_locus_policy",
        "explicit_snp_constraints",
    ];
    if provenance.len() != FIELDS.len()
        || provenance
            .keys()
            .any(|field| !FIELDS.contains(&field.as_str()))
    {
        return Err(reason("procedencia de estadísticas iniciales inválida"));
    }
    let reference_id = provenance
        .get("matrix_reference_id")
        .and_then(Value::as_str)
        .filter(|value| !value.is_empty());
    if reference_id.is_none()
        || !valid_lower_sha256(provenance.get("matrix_reference_fingerprint"))
        || !valid_lower_sha256(provenance.get("matrix_canonical_tsv_sha256"))
        || provenance
            .get("missing_locus_policy")
            .and_then(Value::as_str)
            != Some("missing_by_deletion_excluded_from_allele_frequency_denominator_v1")
    {
        return Err(reason("procedencia de estadísticas iniciales inválida"));
    }
    let algorithms = provenance
        .get("genotype_algorithms")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("algoritmos de genotipo inválidos"))?;
    if algorithms.len() != 3
        || algorithms[0].as_str() != Some("hwe-composition-v1")
        || algorithms[1].as_str() != Some("f-diploid-genotype-v1")
        || algorithms[2].as_str() != Some("phase-permutation-v1")
    {
        return Err(reason("algoritmos de genotipo inválidos"));
    }
    let constraints = provenance
        .get("explicit_snp_constraints")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("restricciones SNV explícitas inválidas"))?;
    let mut constraint_ids = BTreeSet::new();
    for constraint in constraints {
        let constraint = constraint
            .as_object()
            .ok_or_else(|| reason("restricción SNV explícita inválida"))?;
        const CONSTRAINT_FIELDS: [&str; 8] = [
            "population_id",
            "individual_id",
            "event_id",
            "phase",
            "matrix_variant_id",
            "sampled_alternate",
            "explicit_alternate",
            "incompatible",
        ];
        // Equivalentes, cada una por separado, las dos mitades de la lista cerrada de claves (la longitud y la
        // clave desconocida): todas las claves son obligatorias y la propia condición las exige con este mismo
        // texto, de modo que una clave que falta o que se renombró la rechaza otra mitad con el mismo motivo,
        // y una de más la rechazan la longitud y la clave desconocida a la vez.
        if constraint.len() != CONSTRAINT_FIELDS.len()
            || constraint
                .keys()
                .any(|field| !CONSTRAINT_FIELDS.contains(&field.as_str()))
            || ![
                "population_id",
                "individual_id",
                "event_id",
                "matrix_variant_id",
            ]
            .iter()
            .all(|field| {
                constraint
                    .get(*field)
                    .and_then(Value::as_str)
                    .is_some_and(|value| !value.is_empty())
            })
            || !matches!(constraint.get("phase").and_then(Value::as_u64), Some(0..=9))
            || !constraint.get("sampled_alternate").is_some_and(|value| {
                value.is_null() || value.as_str().is_some_and(is_canonical_base_text)
            })
            || !constraint
                .get("explicit_alternate")
                .and_then(Value::as_str)
                .is_some_and(is_canonical_base_text)
            || !constraint
                .get("incompatible")
                .is_some_and(Value::is_boolean)
        {
            return Err(reason("restricción SNV explícita inválida"));
        }
        let key = (
            constraint["population_id"].as_str().unwrap_or_default(),
            constraint["individual_id"].as_str().unwrap_or_default(),
            constraint["event_id"].as_str().unwrap_or_default(),
        );
        if !constraint_ids.insert(key) {
            return Err(reason("restricción SNV explícita repetida"));
        }
    }
    Ok(())
}

fn validate_initial_population_statistics_population(value: &Value) -> Result<(), &'static str> {
    let population = value
        .as_object()
        .ok_or_else(|| reason("población estadística inválida"))?;
    const FIELDS: [&str; 5] = [
        "population_id",
        "genotype_model",
        "individual_count",
        "ploidy",
        "loci",
    ];
    if population.len() != FIELDS.len()
        || population.keys().any(|key| !FIELDS.contains(&key.as_str()))
    {
        return Err(reason("población estadística inválida"));
    }
    let population_id = population
        .get("population_id")
        .and_then(Value::as_str)
        .filter(|value| !value.is_empty());
    let individual_count = population.get("individual_count").and_then(Value::as_u64);
    let ploidy = population.get("ploidy").and_then(Value::as_u64);
    if population_id.is_none()
        || individual_count == Some(0)
        || individual_count.is_none()
        || !matches!(ploidy, Some(1..=10))
    {
        return Err(reason("población estadística inválida"));
    }
    validate_initial_population_statistics_model(
        population
            .get("genotype_model")
            .and_then(Value::as_object)
            .ok_or_else(|| reason("modelo genotípico estadístico inválido"))?,
        ploidy.unwrap_or_default(),
    )?;
    let loci = population
        .get("loci")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("loci estadísticos inválidos"))?;
    let mut locus_keys = BTreeSet::new();
    for locus in loci {
        validate_initial_population_statistics_locus(
            locus,
            individual_count.unwrap_or_default(),
            ploidy.unwrap_or_default(),
        )?;
        let key = (
            locus
                .get("contig")
                .and_then(Value::as_str)
                .unwrap_or_default(),
            locus
                .get("position_1based")
                .and_then(Value::as_u64)
                .unwrap_or_default(),
            locus.get("ref").and_then(Value::as_str).unwrap_or_default(),
        );
        if !locus_keys.insert(key) {
            return Err(reason("locus estadístico repetido"));
        }
    }
    Ok(())
}

fn validate_initial_population_statistics_model(
    model: &serde_json::Map<String, Value>,
    ploidy: u64,
) -> Result<(), &'static str> {
    let kind = model.get("kind").and_then(Value::as_str);
    match kind {
        Some("hwe") if model.len() == 1 => Ok(()),
        // Equivalente, la mitad `is_finite` del coeficiente (ver `validate_initial_population_statistics_locus`).
        Some("f_diploid")
            if ploidy == 2
                && model.len() == 2
                && model
                    .get("inbreeding_coefficient")
                    .and_then(Value::as_f64)
                    .is_some_and(|value| value.is_finite() && (0.0..=1.0).contains(&value)) =>
        {
            Ok(())
        }
        _ => Err(reason("modelo genotípico estadístico inválido")),
    }
}

fn validate_initial_population_statistics_locus(
    value: &Value,
    individual_count: u64,
    ploidy: u64,
) -> Result<(), &'static str> {
    let locus = value
        .as_object()
        .ok_or_else(|| reason("locus estadístico inválido"))?;
    const FIELDS: [&str; 9] = [
        "contig",
        "position_1based",
        "ref",
        "total_copies",
        "observed_copies",
        "missing_by_deletion",
        "alleles",
        "complete_genotype_observations",
        "genotypes",
    ];
    if locus.len() != FIELDS.len() || locus.keys().any(|key| !FIELDS.contains(&key.as_str())) {
        return Err(reason("locus estadístico inválido"));
    }
    if !locus
        .get("contig")
        .and_then(Value::as_str)
        .is_some_and(|value| !value.is_empty())
        || !matches!(
            locus.get("position_1based").and_then(Value::as_u64),
            Some(1..)
        )
        // El `ref` es el del tramo entero del locus compuesto (REQ-IND-65,
        // DTC-105): una base en un locus de SNV.
        || !locus
            .get("ref")
            .and_then(Value::as_str)
            .is_some_and(canonical_bases)
    {
        return Err(reason("locus estadístico inválido"));
    }
    let total = locus
        .get("total_copies")
        .and_then(Value::as_u64)
        .ok_or_else(|| reason("total de copias inválido"))?;
    let observed = locus
        .get("observed_copies")
        .and_then(Value::as_u64)
        .ok_or_else(|| reason("copias observadas inválidas"))?;
    let missing = locus
        .get("missing_by_deletion")
        .and_then(Value::as_u64)
        .ok_or_else(|| reason("copias ausentes inválidas"))?;
    if total
        != individual_count
            .checked_mul(ploidy)
            .ok_or_else(|| reason("total de copias inválido"))?
        || observed.checked_add(missing) != Some(total)
    {
        return Err(reason("las copias observadas y ausentes no suman el total"));
    }
    let alleles = locus
        .get("alleles")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("alelos estadísticos inválidos"))?;
    if alleles.len() < 2 {
        return Err(reason("alelos estadísticos inválidos"));
    }
    let reference = locus.get("ref").and_then(Value::as_str).unwrap_or_default();
    let mut allele_texts = BTreeSet::new();
    let mut count_sum = 0_u64;
    let mut requested_sum = 0.0;
    for (index, allele) in alleles.iter().enumerate() {
        let allele = allele
            .as_object()
            .ok_or_else(|| reason("alelo estadístico inválido"))?;
        const REF_FIELDS: [&str; 5] = [
            "allele",
            "kind",
            "requested_frequency",
            "realized_count",
            "realized_frequency",
        ];
        const ALT_FIELDS: [&str; 7] = [
            "allele",
            "kind",
            "variant_id",
            "source_id",
            "requested_frequency",
            "realized_count",
            "realized_frequency",
        ];
        let kind = allele.get("kind").and_then(Value::as_str);
        let fields = match kind {
            Some("ref") if index == 0 => &REF_FIELDS[..],
            Some("alt") if index > 0 => &ALT_FIELDS[..],
            _ => return Err(reason("clase u orden de alelo estadístico inválido")),
        };
        if allele.len() != fields.len()
            || allele.keys().any(|field| !fields.contains(&field.as_str()))
        {
            return Err(reason("alelo estadístico inválido"));
        }
        // Cada alelo, expresado sobre el tramo del locus (DTC-105).
        let allele_text = allele
            .get("allele")
            .and_then(Value::as_str)
            .filter(|value| canonical_bases(value))
            .ok_or_else(|| reason("alelo estadístico inválido"))?;
        if !allele_texts.insert(allele_text) || (index == 0 && allele_text != reference) {
            return Err(reason(
                "alelo estadístico duplicado o referencia incoherente",
            ));
        }
        if index > 0
            && (!allele
                .get("variant_id")
                .and_then(Value::as_str)
                .is_some_and(|value| !value.is_empty())
                || allele.get("source_id").and_then(Value::as_str).is_none())
        {
            return Err(reason("procedencia de alelo alternativo inválida"));
        }
        let count = allele
            .get("realized_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| reason("recuento alélico inválido"))?;
        let requested = allele
            .get("requested_frequency")
            .and_then(Value::as_f64)
            .ok_or_else(|| reason("frecuencia objetivo inválida"))?;
        let realized = allele
            .get("realized_frequency")
            .and_then(Value::as_f64)
            .ok_or_else(|| reason("frecuencia realizada inválida"))?;
        // Equivalentes, las mitades `is_finite` de esta condición, de la de las sumas (`requested_sum`,
        // `expected_probability_sum`) y de los filtros de la probabilidad y del recuento esperado.
        // Las de esta condición y la del filtro de la probabilidad: NaN y los infinitos no pertenecen nunca
        // a `0.0..=1.0`, así que el propio rango ya los rechaza con el mismo motivo. Las sumas lo son de
        // valores ya acotados a [0, 1], y por tanto finitas. En el filtro del recuento esperado (`>= 0.0`,
        // que sí aceptaría `+inf`) y para todas, además, la premisa de la lectura: un decimal no finito
        // (`1e999`) lo lee `as_f64` como `None` y lo rechaza antes, con su propio motivo (fijada por
        // `non_finite_decimals_never_reach_the_finite_halves`). Y `>` frente a `>=` en las tolerancias de
        // 1e-12 de las dos sumas: la diferencia de dos `f64` con 1.0 es múltiplo de 2^-52 (o 2^-53 por
        // debajo de 1), y 1e-12 no lo es, de modo que nunca vale exactamente 1e-12.
        if !requested.is_finite()
            || !realized.is_finite()
            || !(0.0..=1.0).contains(&requested)
            || !(0.0..=1.0).contains(&realized)
        {
            return Err(reason("frecuencia estadística no finita o fuera de rango"));
        }
        let expected_realized = if observed == 0 {
            0.0
        } else {
            count as f64 / observed as f64
        };
        if realized.to_bits() != expected_realized.to_bits() {
            return Err(reason(
                "frecuencia realizada no coincide con recuento y denominador",
            ));
        }
        requested_sum += requested;
        count_sum = count_sum
            .checked_add(count)
            .ok_or_else(|| reason("recuento alélico desbordado"))?;
    }
    if count_sum != observed {
        return Err(reason(
            "los recuentos alélicos no suman las copias observadas",
        ));
    }
    if !requested_sum.is_finite() || (requested_sum - 1.0).abs() > 1e-12 {
        return Err(reason("las frecuencias objetivo no suman uno"));
    }
    let complete = locus
        .get("complete_genotype_observations")
        .and_then(Value::as_u64)
        .ok_or_else(|| reason("observaciones genotípicas inválidas"))?;
    if complete > individual_count {
        return Err(reason("observaciones genotípicas fuera de rango"));
    }
    let genotypes = locus
        .get("genotypes")
        .and_then(Value::as_array)
        .ok_or_else(|| reason("genotipos estadísticos inválidos"))?;
    if genotypes.is_empty() {
        return Err(reason("genotipos estadísticos inválidos"));
    }
    let mut genotype_keys = BTreeSet::new();
    let mut expected_probability_sum = 0.0;
    let mut realized_genotype_sum = 0_u64;
    for genotype in genotypes {
        let genotype = genotype
            .as_object()
            .ok_or_else(|| reason("genotipo estadístico inválido"))?;
        const GENOTYPE_FIELDS: [&str; 4] = [
            "allele_dosages",
            "expected_probability",
            "expected_count",
            "realized_count",
        ];
        if genotype.len() != GENOTYPE_FIELDS.len()
            || genotype
                .keys()
                .any(|field| !GENOTYPE_FIELDS.contains(&field.as_str()))
        {
            return Err(reason("genotipo estadístico inválido"));
        }
        let dosages = genotype
            .get("allele_dosages")
            .and_then(Value::as_array)
            .ok_or_else(|| reason("dosis genotípicas inválidas"))?;
        let dosages = dosages
            .iter()
            .map(Value::as_u64)
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| reason("dosis genotípicas inválidas"))?;
        let dosage_sum = dosages.iter().try_fold(0_u64, |sum, dosage| {
            sum.checked_add(*dosage)
                .ok_or_else(|| reason("dosis genotípicas desbordadas"))
        })?;
        if dosages.len() != alleles.len() || dosage_sum != ploidy || !genotype_keys.insert(dosages)
        {
            return Err(reason("dosis genotípicas inválidas o repetidas"));
        }
        let probability = genotype
            .get("expected_probability")
            .and_then(Value::as_f64)
            .filter(|value| value.is_finite() && (0.0..=1.0).contains(value))
            .ok_or_else(|| reason("probabilidad genotípica inválida"))?;
        genotype
            .get("expected_count")
            .and_then(Value::as_f64)
            .filter(|value| value.is_finite() && *value >= 0.0)
            .ok_or_else(|| reason("recuento genotípico esperado inválido"))?;
        // El recuento esperado se conserva como una magnitud de salida. Su
        // correspondencia exacta con la probabilidad y la población se vuelve
        // a calcular desde TOML, semilla y matriz en la puerta física; aquí se
        // valida sólo su representación cerrada y finita para no confundir el
        // contrato de esquema con ese oráculo independiente.
        let realized = genotype
            .get("realized_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| reason("recuento genotípico realizado inválido"))?;
        expected_probability_sum += probability;
        realized_genotype_sum = realized_genotype_sum
            .checked_add(realized)
            .ok_or_else(|| reason("recuento genotípico realizado desbordado"))?;
    }
    if !expected_probability_sum.is_finite() || (expected_probability_sum - 1.0).abs() > 1e-12 {
        return Err(reason("probabilidades genotípicas no suman uno"));
    }
    if realized_genotype_sum != complete {
        return Err(reason("recuentos genotípicos realizados incoherentes"));
    }
    Ok(())
}

fn valid_lower_sha256(value: Option<&Value>) -> bool {
    value.and_then(Value::as_str).is_some_and(|digest| {
        digest.len() == 64
            && digest
                .bytes()
                .all(|byte| byte.is_ascii_hexdigit() && !byte.is_ascii_uppercase())
    })
}

fn is_canonical_base_text(value: &str) -> bool {
    matches!(value, "A" | "C" | "G" | "T")
}

fn validate_serialized_normalization_audit(
    value: Option<&Value>,
    detail: &'static str,
) -> Result<(), &'static str> {
    let groups = value
        .and_then(Value::as_array)
        .ok_or_else(|| reason(detail))?;
    let mut previous_group = None;
    for group in groups {
        let group = group.as_object().ok_or_else(|| reason(detail))?;
        const GROUP_FIELDS: [&str; 14] = [
            "population_id",
            "contig",
            "position",
            "ref",
            "tolerance",
            "canonical_order",
            "sum_algorithm",
            "original_sum",
            "original_delta",
            "effective_sum",
            "effective_delta",
            "reference_frequency",
            "decision",
            "values",
        ];
        // Equivalentes, cada una por separado, las dos mitades de la lista cerrada de claves del grupo (y las del
        // valor, más abajo), y las mitades `is_finite` de los números (ver `validate_initial_population_statistics_locus`):
        // todas las claves se exigen después con el mismo motivo (`detail`), así que una que falta o se renombró
        // la rechaza otra comprobación, y una de más la rechazan la longitud y la clave desconocida a la vez.
        if group.len() != GROUP_FIELDS.len()
            || group
                .keys()
                .any(|field| !GROUP_FIELDS.contains(&field.as_str()))
        {
            return Err(reason(detail));
        }
        let population = group
            .get("population_id")
            .and_then(Value::as_str)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| reason(detail))?;
        let contig = group
            .get("contig")
            .and_then(Value::as_str)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| reason(detail))?;
        let position = group
            .get("position")
            .and_then(Value::as_str)
            .and_then(crate::population_snvs::parse_canonical_position)
            .ok_or_else(|| reason(detail))?;
        // El `ref` del grupo es el del tramo entero del locus compuesto
        // (DTC-105): una base en un locus de SNV.
        let reference = group
            .get("ref")
            .and_then(Value::as_str)
            .filter(|value| canonical_bases(value))
            .ok_or_else(|| reason(detail))?;
        if group
            .get("tolerance")
            .and_then(Value::as_f64)
            .filter(|value| value.is_finite() && (0.0..=1e-6).contains(value))
            .is_none()
            || group.get("canonical_order").and_then(Value::as_str)
                != Some("population_id,contig,position,ref,alt,variant_id,source_id")
            || group.get("sum_algorithm").and_then(Value::as_str) != Some("neumaier_sum_v1")
            || [
                "original_sum",
                "original_delta",
                "effective_sum",
                "effective_delta",
            ]
            .iter()
            .any(|field| {
                group
                    .get(*field)
                    .and_then(Value::as_f64)
                    .filter(|value| value.is_finite() && *value >= 0.0)
                    .is_none()
            })
            || group
                .get("reference_frequency")
                .and_then(Value::as_f64)
                .filter(|value| value.is_finite() && (0.0..=1.0).contains(value))
                .is_none()
            || !matches!(
                group.get("decision").and_then(Value::as_str),
                Some("reference_remainder" | "normalized")
            )
        {
            return Err(reason(detail));
        }
        let group_key = (population, contig, position, reference);
        let position_text = group.get("position").and_then(Value::as_str);
        if previous_group
            .as_ref()
            .is_some_and(|last| last >= &group_key)
        {
            return Err(reason(detail));
        }
        previous_group = Some(group_key);
        let values = group
            .get("values")
            .and_then(Value::as_array)
            .filter(|values| !values.is_empty())
            .ok_or_else(|| reason(detail))?;
        let mut previous_value = None;
        for value in values {
            let value = value.as_object().ok_or_else(|| reason(detail))?;
            // `position` y `ref` van juntos y solo en la fila de un locus
            // compuesto que no es la del grupo (DTC-105).
            const VALUE_FIELDS: [&str; 7] = [
                "alt",
                "variant_id",
                "source_id",
                "original",
                "effective",
                "position",
                "ref",
            ];
            let own_fields = value.contains_key("position") || value.contains_key("ref");
            if value.len() != if own_fields { 7 } else { 5 }
                || value
                    .keys()
                    .any(|field| !VALUE_FIELDS.contains(&field.as_str()))
            {
                return Err(reason(detail));
            }
            let (value_position, value_reference) = if own_fields {
                let own_position = value
                    .get("position")
                    .and_then(Value::as_str)
                    .ok_or_else(|| reason(detail))?;
                let own_reference = value
                    .get("ref")
                    .and_then(Value::as_str)
                    .filter(|value| canonical_bases(value))
                    .ok_or_else(|| reason(detail))?;
                if (Some(own_position), own_reference) == (position_text, reference) {
                    return Err(reason(detail));
                }
                (
                    crate::population_snvs::parse_canonical_position(own_position)
                        .ok_or_else(|| reason(detail))?,
                    own_reference,
                )
            } else {
                (position, reference)
            };
            let alternate = value
                .get("alt")
                .and_then(Value::as_str)
                .filter(|value| canonical_bases(value))
                .filter(|alternate| matrix_allele_shape(value_reference, alternate))
                .ok_or_else(|| reason(detail))?;
            let variant_id = value
                .get("variant_id")
                .and_then(Value::as_str)
                .filter(|value| !value.is_empty())
                .ok_or_else(|| reason(detail))?;
            let source_id = value
                .get("source_id")
                .and_then(Value::as_str)
                .ok_or_else(|| reason(detail))?;
            if ["original", "effective"].iter().any(|field| {
                value
                    .get(*field)
                    .and_then(Value::as_f64)
                    .filter(|value| value.is_finite() && (0.0..=1.0).contains(value))
                    .is_none()
            }) {
                return Err(reason(detail));
            }
            let value_key = (
                value_position,
                value_reference,
                alternate,
                variant_id,
                source_id,
            );
            if previous_value
                .as_ref()
                .is_some_and(|last| last >= &value_key)
            {
                return Err(reason(detail));
            }
            previous_value = Some(value_key);
        }
    }
    Ok(())
}

/// Si `ref` y `alt`, ya de A/C/G/T, tienen una forma de fila de la matriz
/// (REQ-IND-60): un SNV de dos bases distintas, una inserción pura anclada
/// (`ref` es el ancla y `alt` empieza por ella) o una deleción pura anclada.
fn matrix_allele_shape(reference: &str, alternate: &str) -> bool {
    match (reference.len(), alternate.len()) {
        (1, 1) => reference != alternate,
        (1, _) | (_, 1) => reference.as_bytes()[0] == alternate.as_bytes()[0],
        _ => false,
    }
}

/// Una cadena no vacía de A/C/G/T: un alelo de la matriz (DTC-105).
fn canonical_bases(value: &str) -> bool {
    !value.is_empty()
        && value
            .bytes()
            .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
}

fn validate_effective_population_snvs(
    effective: &serde_json::Map<String, Value>,
    manifest: &serde_json::Map<String, Value>,
    catalog: &BTreeMap<&str, &str>,
    effective_path: &Path,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    let effective_value = effective.get("population_snvs").unwrap_or(&Value::Null);
    let manifest_value = manifest.get("population_snvs").unwrap_or(&Value::Null);
    if effective_value != manifest_value {
        return Err(effective_error(
            effective_path,
            "population_snvs no coincide con el manifiesto",
        ));
    }
    if effective_value.is_null() {
        return Ok(());
    }
    // Inalcanzables, que no sea un objeto y que falte el identificador de los metadatos: la efectiva es igual al
    // manifiesto (comprobación de arriba), y el lector del manifiesto ya exigió un objeto y un identificador de
    // artefacto en los modos `supplied` y `generated`. Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let object = effective_value
        .as_object()
        .ok_or_else(|| effective_error(effective_path, "population_snvs inválido"))?;
    let id = validate_manifest_population_snvs(Some(effective_value), catalog, manifest_path)?;
    if object.get("mode").and_then(Value::as_str) != Some("reuse") && id.is_none() {
        return Err(effective_error(
            effective_path,
            "population_snvs publicado requiere metadata_artifact_id",
        ));
    }
    Ok(())
}

fn validate_effective_authorizations(
    effective: &serde_json::Map<String, Value>,
    manifest: &serde_json::Map<String, Value>,
    effective_path: &Path,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    let effective_value = effective
        .get("authorizations")
        .ok_or_else(|| effective_error(effective_path, "falta authorizations"))?;
    // Inalcanzable, la falta de `authorizations` en el manifiesto: `validate_manifest_authorizations`, dentro de
    // `parse_general_manifest_bytes`, ya la exigió. Y la de la efectiva la rechaza antes la lista cerrada de
    // campos de la efectiva (`campos ausentes o desconocidos`). Intento ejecutado: `unreachable_physical_guards_are_shadowed_by_other_checks`.
    let manifest_value = manifest
        .get("authorizations")
        .ok_or_else(|| manifest_error(manifest_path, "falta authorizations"))?;
    if effective_value != manifest_value {
        return Err(effective_error(
            effective_path,
            "authorizations no coincide con el manifiesto",
        ));
    }
    validate_authorizations_value(effective_value)
        .map_err(|detail| effective_error_from_reason(effective_path, detail))
}

fn validate_effective_vcf_output(
    effective: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<Option<VcfOutputMode>, Diagnostic> {
    let Some(value) = effective.get("vcf_output") else {
        // Los documentos F1/F2 previos a F2.5.5 no incluyen la clave. La
        // reconstrucción física contra el TOML actual sí exige `null` explícito.
        return Ok(None);
    };
    if value.is_null() {
        return Ok(None);
    }
    let output = value
        .as_object()
        .ok_or_else(|| effective_error(path, "vcf_output inválido"))?;
    // La versión 6 registra la del algoritmo de normalización (DTC-064), y
    // solo admite la que este programa aplica: un documento que declare otra
    // describe un VCF que no es el que se publicó.
    if effective.get("schema_version").and_then(Value::as_str)
        == Some(EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS)
    {
        const FIELDS: [&str; 2] = ["mode", "normalization_version"];
        validate_effective_closed_object(output, &FIELDS, "vcf_output", path)?;
        if output.get("normalization_version").and_then(Value::as_str)
            != Some(VCF_NORMALIZATION_VERSION)
        {
            return Err(effective_error(
                path,
                "vcf_output.normalization_version no es la versión del algoritmo de normalización VCF",
            ));
        }
    } else {
        const FIELDS: [&str; 1] = ["mode"];
        validate_effective_closed_object(output, &FIELDS, "vcf_output", path)?;
    }
    match output.get("mode").and_then(Value::as_str) {
        Some("text") => Ok(Some(VcfOutputMode::Text)),
        Some("bgzf") => Ok(Some(VcfOutputMode::Bgzf)),
        _ => Err(effective_error(path, "vcf_output.mode inválido")),
    }
}

fn validate_effective_vcf_against_manifest(
    effective: &serde_json::Map<String, Value>,
    manifest: &serde_json::Map<String, Value>,
    catalog: &BTreeMap<&str, &str>,
    reference: &serde_json::Map<String, Value>,
    effective_path: &Path,
    manifest_path: &Path,
) -> Result<(), Diagnostic> {
    let mode = validate_effective_vcf_output(effective, effective_path)?;
    let outputs = required_array(manifest, "vcf_outputs", manifest_path)?;
    let Some(mode) = mode else {
        if !outputs.is_empty() {
            return Err(effective_error(
                effective_path,
                "el manifiesto declara VCF aunque la configuración efectiva lo desactiva",
            ));
        }
        return Ok(());
    };
    if outputs.len() != 1 {
        return Err(effective_error(
            effective_path,
            "la configuración efectiva VCF exige exactamente un enlace en el manifiesto",
        ));
    }
    // Inalcanzable: `validate_vcf_outputs` ya exigió que cada enlace sea un objeto.
    let output = outputs[0]
        .as_object()
        .ok_or_else(|| effective_error(effective_path, "enlace VCF no es objeto"))?;
    let effective_reference_id = effective_non_empty_text(reference, "id", effective_path)?;
    let expected_mode = match mode {
        VcfOutputMode::Text => "text",
        VcfOutputMode::Bgzf => "bgzf",
    };
    if output.get("reference_id").and_then(Value::as_str) != Some(effective_reference_id)
        || output.get("mode").and_then(Value::as_str) != Some(expected_mode)
        || output.get("vcf_artifact_id").and_then(Value::as_str) != Some(VCF_ARTIFACT_ID)
        || catalog.get(VCF_ARTIFACT_ID) != Some(&VCF_ARTIFACT_KIND)
    {
        return Err(effective_error(
            effective_path,
            "referencia, modo o artefacto VCF del manifiesto no coincide con la configuración efectiva",
        ));
    }
    match mode {
        VcfOutputMode::Text => {
            // Inalcanzable: `validate_vcf_outputs` ya rechazó un VCF de texto con índice
            // (`VCF de texto no admite índice`), con la misma condición.
            if !output.get("index_kind").is_some_and(Value::is_null)
                || !output.get("index_artifact_id").is_some_and(Value::is_null)
            {
                return Err(effective_error(
                    effective_path,
                    "VCF de texto efectivo no admite índice en el manifiesto",
                ));
            }
        }
        VcfOutputMode::Bgzf => {
            let expected_index = expected_vcf_index_kind(reference, effective_path)?;
            let (index_kind, artifact_kind) = match expected_index {
                VcfIndexKind::Tbi => ("tbi", "vcf_tbi_index"),
                VcfIndexKind::Csi => ("csi", "vcf_csi_index"),
            };
            // **Las tres mitades son redundantes entre sí** (DT-001, tanda 9). El lector del manifiesto ya ata la
            // clase del artefacto de índice al `index_kind` del enlace (la primera y la tercera dicen lo mismo) y
            // ya exige que el catálogo no lleve artefactos sin rol (si el enlace nombra otro identificador, el
            // canónico sobra o falta, y la tercera lo ve). Por eso quitar **una** cualquiera no hace morir ninguna
            // prueba, y quitar la primera y la segunda juntas tampoco (la tercera basta sola). Mueren las otras
            // tres combinaciones: la primera y la tercera, la segunda y la tercera, y las tres. Las ejercita
            // `the_effective_vcf_link_and_the_authorizations_are_judged_against_the_manifest` (un índice `csi`
            // para una referencia que cabe en `tbi`, y el índice con otro identificador).
            if output.get("index_kind").and_then(Value::as_str) != Some(index_kind)
                || output.get("index_artifact_id").and_then(Value::as_str)
                    != Some(VCF_INDEX_ARTIFACT_ID)
                || catalog.get(VCF_INDEX_ARTIFACT_ID) != Some(&artifact_kind)
            {
                return Err(effective_error(
                    effective_path,
                    "índice VCF del manifiesto no coincide con referencia y configuración efectiva",
                ));
            }
        }
    }
    Ok(())
}

fn expected_vcf_index_kind(
    reference: &serde_json::Map<String, Value>,
    effective_path: &Path,
) -> Result<VcfIndexKind, Diagnostic> {
    let sequences = effective_array(reference, "sequences", effective_path)?;
    // Inalcanzable: `validate_effective_reference` ya exigió al menos una secuencia.
    if sequences.is_empty() {
        return Err(effective_error(
            effective_path,
            "la referencia efectiva no tiene secuencias para seleccionar índice VCF",
        ));
    }
    if sequences.iter().any(|sequence| {
        sequence
            .as_object()
            .and_then(|sequence| sequence.get("length"))
            .and_then(Value::as_u64)
            .is_none_or(|length| length >= TBI_MAXIMUM_POSITION_EXCLUSIVE)
    }) {
        Ok(VcfIndexKind::Csi)
    } else {
        Ok(VcfIndexKind::Tbi)
    }
}

fn validate_effective_initial_populations(
    effective: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<BTreeSet<IndividualId>, Diagnostic> {
    let populations = effective_array(effective, "initial_populations", path)?;
    let mut population_ids = BTreeSet::new();
    let mut individual_ids = BTreeSet::new();
    for value in populations {
        let population = value
            .as_object()
            .ok_or_else(|| effective_error(path, "initial_populations[] inválida"))?;
        const FIELDS: [&str; 5] = [
            "population_id",
            "individual_count",
            "individual_ids",
            "ploidy",
            "genotype_model",
        ];
        const DERIVED_FIELDS: [&str; 6] = [
            "population_id",
            "individual_count",
            "individual_ids",
            "ploidy",
            "genotype_model",
            "founder_keys",
        ];
        let fields = if population.contains_key("founder_keys") {
            &DERIVED_FIELDS[..]
        } else {
            &FIELDS[..]
        };
        validate_effective_closed_object(population, fields, "initial_populations[]", path)?;
        let population_id = effective_non_empty_text(population, "population_id", path)?;
        PopulationId::parse(population_id, "effective_config")
            .map_err(|_| effective_error(path, "population_id inicial inválido"))?;
        if !population_ids.insert(population_id) {
            return Err(effective_error(path, "population_id inicial repetido"));
        }
        let count = effective_positive_u64(population, "individual_count", path)?;
        let ploidy = effective_positive_u64(population, "ploidy", path)?;
        if ploidy > 10 {
            return Err(effective_error(path, "ploidy inicial fuera de rango"));
        }
        let ids = effective_array(population, "individual_ids", path)?;
        if usize::try_from(count).ok() != Some(ids.len()) {
            return Err(effective_error(
                path,
                "individual_count inicial no coincide con individual_ids",
            ));
        }
        for id in ids {
            let id = id
                .as_str()
                .filter(|id| !id.is_empty())
                .ok_or_else(|| effective_error(path, "individual_id inicial inválido"))?;
            let individual_id = IndividualId::parse(id, "effective_config")
                .map_err(|_| effective_error(path, "individual_id inicial inválido"))?;
            if !individual_ids.insert(individual_id) {
                return Err(effective_error(path, "individual_id inicial repetido"));
            }
        }
        if let Some(founder_keys_value) = population.get("founder_keys") {
            let mut founder_keys = BTreeSet::new();
            let founder_key_values = founder_keys_value
                .as_array()
                .ok_or_else(|| effective_error(path, "founder_keys inicial inválida"))?;
            if founder_key_values.len() != ids.len() {
                return Err(effective_error(
                    path,
                    "founder_keys inicial no coincide con individual_ids",
                ));
            }
            for key in founder_key_values {
                let key = key
                    .as_str()
                    .ok_or_else(|| effective_error(path, "founder_key inicial inválida"))?;
                FounderKey::parse(key, "effective_config")
                    .map_err(|_| effective_error(path, "founder_key inicial inválida"))?;
                if !founder_keys.insert(key) {
                    return Err(effective_error(path, "founder_key inicial repetida"));
                }
            }
        }
        let model = effective_object(population, "genotype_model", path)?;
        match model.get("kind").and_then(Value::as_str) {
            Some("hwe") if model.len() == 1 => {}
            Some("f_diploid") if model.len() == 2 && ploidy == 2 => {
                let coefficient = model
                    .get("inbreeding_coefficient")
                    .and_then(Value::as_f64)
                    .filter(|value| value.is_finite() && (0.0..=1.0).contains(value))
                    .ok_or_else(|| {
                        effective_error(path, "inbreeding_coefficient inicial inválido")
                    })?;
                let _ = coefficient;
            }
            _ => return Err(effective_error(path, "genotype_model inicial inválido")),
        }
    }
    if !populations.is_empty()
        && !effective
            .get("population_snvs")
            .and_then(Value::as_object)
            .is_some_and(|link| link.contains_key("initial_population_statistics"))
    {
        return Err(effective_error(
            path,
            "faltan estadísticas iniciales para cohortes iniciales",
        ));
    }
    Ok(individual_ids)
}

fn validate_effective_direct_events(
    effective: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<BTreeSet<EventId>, Diagnostic> {
    let events = effective_array(effective, "direct_events", path)?;
    let mut event_ids = BTreeSet::new();
    for value in events {
        let event = value
            .as_object()
            .ok_or_else(|| effective_error(path, "direct_events[] inválido"))?;
        let kind = effective_non_empty_text(event, "kind", path)?;
        let fields: &[&str] = match kind {
            "snp" => &[
                "event_id",
                "individual_id",
                "phase",
                "kind",
                "contig",
                "position_1based",
                "ref",
                "alt",
            ],
            "insertion" => &[
                "event_id",
                "individual_id",
                "phase",
                "kind",
                "contig",
                "point",
                "bases",
            ],
            "deletion" => &[
                "event_id",
                "individual_id",
                "phase",
                "kind",
                "contig",
                "start",
                "end",
            ],
            _ => return Err(effective_error(path, "direct_events[].kind inválido")),
        };
        validate_effective_closed_object(event, fields, "direct_events[]", path)?;
        let event_id = effective_non_empty_text(event, "event_id", path)?;
        let event_id = EventId::parse(event_id, "effective_config")
            .map_err(|_| effective_error(path, "event_id directo inválido"))?;
        if !event_ids.insert(event_id) {
            return Err(effective_error(path, "event_id directo repetido"));
        }
        IndividualId::parse(
            effective_non_empty_text(event, "individual_id", path)?,
            "effective_config",
        )
        .map_err(|_| effective_error(path, "individual_id directo inválido"))?;
        SequenceId::parse(
            effective_non_empty_text(event, "contig", path)?,
            "effective_config",
        )
        .map_err(|_| effective_error(path, "contig directo inválido"))?;
        if effective_nonnegative_u64(event, "phase", path)? > 9 {
            return Err(effective_error(path, "fase directa fuera de rango"));
        }
        match kind {
            "snp" => {
                let _ = effective_positive_u64(event, "position_1based", path)?;
                for field in ["ref", "alt"] {
                    let base = effective_non_empty_text(event, field, path)?;
                    if base.len() != 1 || !matches!(base.as_bytes()[0], b'A' | b'C' | b'G' | b'T') {
                        return Err(effective_error(path, "alelo directo inválido"));
                    }
                }
            }
            "insertion" => {
                let _ = effective_nonnegative_u64(event, "point", path)?;
                if effective_non_empty_text(event, "bases", path)?
                    .bytes()
                    .any(|base| !matches!(base, b'A' | b'C' | b'G' | b'T'))
                {
                    return Err(effective_error(path, "bases de inserción inválidas"));
                }
            }
            "deletion" => {
                let _ = effective_nonnegative_u64(event, "start", path)?;
                let _ = effective_nonnegative_u64(event, "end", path)?;
            }
            _ => unreachable!("kind was checked"),
        }
    }
    Ok(event_ids)
}

/// Comprueba la sección del tartamudeo de la configuración efectiva.
///
/// Lo que de verdad discrimina aquí es que la **procedencia** viaje con los
/// valores: unas cifras embebidas sin fuente, sin especie y sin tecnología no
/// se distinguen de unas inventadas, y un coeficiente sin la marca de no
/// calibrado pasaría por medido.
fn validate_effective_stutter(
    stutter: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<(), Diagnostic> {
    validate_effective_closed_object(
        stutter,
        &[
            "enabled",
            "algorithm",
            "rng_catalog",
            "calibration",
            "motif_length_rates",
            "tract_length_dependence",
            "run_length_coefficient",
            "step_weights",
            "locus_rates",
        ],
        "technical_event.stutter",
        path,
    )?;
    if effective_non_empty_text(stutter, "algorithm", path)? != crate::stutter::STUTTER_ALGORITHM
        || effective_non_empty_text(stutter, "rng_catalog", path)?
            != crate::randomness::F4_TECHNICAL_RNG_CATALOG_V4
    {
        return Err(effective_error(path, "algoritmo de tartamudeo inválido"));
    }
    let calibration = effective_object(stutter, "calibration", path)?;
    validate_effective_closed_object(
        calibration,
        &[
            "source",
            "species",
            "technology",
            "column",
            "known_mismatch",
        ],
        "technical_event.stutter.calibration",
        path,
    )?;
    if effective_non_empty_text(calibration, "source", path)?
        != crate::stutter::STUTTER_CALIBRATION_SOURCE
        || effective_non_empty_text(calibration, "species", path)?
            != crate::stutter::STUTTER_CALIBRATION_SPECIES
        || effective_non_empty_text(calibration, "technology", path)?
            != crate::stutter::STUTTER_CALIBRATION_TECHNOLOGY
        || effective_non_empty_text(calibration, "column", path)?
            != crate::stutter::STUTTER_CALIBRATION_COLUMN
    {
        return Err(effective_error(
            path,
            "la procedencia de la calibración del tartamudeo no es la publicada",
        ));
    }
    validate_effective_tract_length_dependence(
        effective_object(stutter, "tract_length_dependence", path)?,
        path,
    )?;
    let coefficient = effective_object(stutter, "run_length_coefficient", path)?;
    validate_effective_closed_object(
        coefficient,
        &["value", "calibrated"],
        "technical_event.stutter.run_length_coefficient",
        path,
    )?;
    if coefficient.get("calibrated").and_then(Value::as_bool)
        != Some(crate::stutter::STUTTER_RUN_LENGTH_COEFFICIENT_CALIBRATED)
    {
        return Err(effective_error(
            path,
            "el coeficiente de la tirada tiene que publicarse como no calibrado",
        ));
    }
    let rates = stutter
        .get("motif_length_rates")
        .and_then(Value::as_array)
        .ok_or_else(|| effective_error(path, "faltan las tasas por longitud de motivo"))?;
    if rates.len() != crate::stutter::STUTTER_MOTIF_LENGTH_MAX {
        return Err(effective_error(
            path,
            "la calibración publica exactamente seis tasas por longitud de motivo",
        ));
    }
    let steps = stutter
        .get("step_weights")
        .and_then(Value::as_array)
        .ok_or_else(|| effective_error(path, "faltan los pesos de los pasos"))?;
    let declared = steps
        .iter()
        .map(|entry| entry.get("units").and_then(Value::as_i64))
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| effective_error(path, "un peso publicado no declara sus unidades"))?;
    if declared != crate::stutter::STUTTER_ADMITTED_STEPS {
        return Err(effective_error(
            path,
            "los pesos publicados no cubren exactamente la estructura del algoritmo",
        ));
    }
    Ok(())
}

/// Comprueba la dependencia con la longitud del tracto.
///
/// # Lo que de verdad discrimina aquí
///
/// Tres cosas, y ninguna es decorativa. Que la **marca de tosquedad** esté y
/// sea cierta: una curva leída a ojo de una figura, presentada sin ella, se
/// leería como una medida. Que se declare que **no se extrapola**, porque un
/// lector que no lo sepa creerá que un tracto de 30 unidades tartamudea más
/// que uno de 15, y no es así. Y que cada longitud de motivo diga **si tiene
/// curva medida o no**, con su longitud de referencia cuando la tiene, porque
/// los motivos de tres a seis pares de base no tienen dependencia ninguna y
/// callarlo invitaría a suponer que sí.
fn validate_effective_tract_length_dependence(
    dependence: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<(), Diagnostic> {
    validate_effective_closed_object(
        dependence,
        &[
            "source",
            "coarse",
            "coarse_reason",
            "extrapolated",
            "by_motif_length",
        ],
        "technical_event.stutter.tract_length_dependence",
        path,
    )?;
    if effective_non_empty_text(dependence, "source", path)?
        != crate::stutter::STUTTER_TRACT_LENGTH_SOURCE
    {
        return Err(effective_error(
            path,
            "la procedencia de la curva de longitud de tracto no es la publicada",
        ));
    }
    if dependence.get("coarse") != Some(&Value::Bool(crate::stutter::STUTTER_TRACT_LENGTH_COARSE)) {
        return Err(effective_error(
            path,
            "la dependencia con la longitud del tracto se publica marcada como tosca",
        ));
    }
    if effective_non_empty_text(dependence, "coarse_reason", path)?
        != crate::stutter::STUTTER_TRACT_LENGTH_COARSE_REASON
    {
        return Err(effective_error(
            path,
            "el motivo de la tosquedad de la curva no es el publicado",
        ));
    }
    if dependence.get("extrapolated") != Some(&Value::Bool(false)) {
        return Err(effective_error(
            path,
            "fuera del tramo medido se mantiene el extremo y no se extrapola",
        ));
    }
    let entries = dependence
        .get("by_motif_length")
        .and_then(Value::as_array)
        .ok_or_else(|| {
            effective_error(path, "falta la tabla de longitudes de tracto de referencia")
        })?;
    if entries.len() != crate::stutter::STUTTER_MOTIF_LENGTH_MAX {
        return Err(effective_error(
            path,
            "la tabla de longitudes de referencia no cubre el tramo calibrado",
        ));
    }
    for (index, entry) in entries.iter().enumerate() {
        let entry = entry.as_object().ok_or_else(|| {
            effective_error(path, "una fila de la tabla de longitudes no es objeto")
        })?;
        validate_effective_closed_object(
            entry,
            &[
                "motif_length_bases",
                "measured",
                "reference_tract_bases",
                "measured_units_min",
                "measured_units_max",
                "factors",
            ],
            "technical_event.stutter.tract_length_dependence.by_motif_length",
            path,
        )?;
        let motif_length = (index as u64) + 1;
        if effective_nonnegative_u64(entry, "motif_length_bases", path)? != motif_length {
            return Err(effective_error(
                path,
                "la tabla de longitudes no va en orden de longitud de motivo",
            ));
        }
        let measured = entry
            .get("measured")
            .and_then(Value::as_bool)
            .ok_or_else(|| effective_error(path, "una fila no declara si tiene curva medida"))?;
        let expected = crate::stutter::STUTTER_TRACT_LENGTH_REFERENCE_BASES[index];
        if measured != expected.is_some() {
            return Err(effective_error(
                path,
                "una fila dice tener curva medida y no la tiene, o al revés",
            ));
        }
        // La rama nula es **equivalente** a `as_u64()` (DT-001, tanda 6): un `null`
        // da `None` de las dos formas; mutada, sobrevive y no hay entrada que la
        // distinga.
        let published = entry.get("reference_tract_bases").and_then(|value| {
            if value.is_null() {
                None
            } else {
                value.as_u64()
            }
        });
        if published != expected {
            return Err(effective_error(
                path,
                "una longitud de tracto de referencia no es la del algoritmo",
            ));
        }
        let range = crate::stutter::tract_length_measured_units(motif_length);
        let published_min = entry.get("measured_units_min").and_then(Value::as_u64);
        let published_max = entry.get("measured_units_max").and_then(Value::as_u64);
        if (published_min, published_max) != (range.map(|(min, _)| min), range.map(|(_, max)| max))
        {
            return Err(effective_error(
                path,
                "el tramo medido publicado no es el del algoritmo",
            ));
        }
        // **Cada factor, uno a uno.** Publicar la tabla y no comprobarla
        // dejaría que un documento llevara una curva distinta de la que la
        // ejecución usó, y nadie podría distinguirlo de uno correcto.
        let factors = entry
            .get("factors")
            .and_then(Value::as_array)
            .ok_or_else(|| effective_error(path, "falta la tabla de factores"))?;
        let expected_len = range.map_or(0, |(min, max)| (max - min + 1) as usize);
        if factors.len() != expected_len {
            return Err(effective_error(
                path,
                "la tabla de factores no cubre el tramo medido",
            ));
        }
        for (offset, factor) in factors.iter().enumerate() {
            let factor = factor.as_object().ok_or_else(|| {
                effective_error(path, "una fila de la tabla de factores no es objeto")
            })?;
            validate_effective_closed_object(
                factor,
                &["units", "factor"],
                "technical_event.stutter.tract_length_dependence.by_motif_length.factors",
                path,
            )?;
            let units = effective_nonnegative_u64(factor, "units", path)?;
            let expected_units = range.map_or(0, |(min, _)| min) + offset as u64;
            let published = factor
                .get("factor")
                .and_then(Value::as_f64)
                .ok_or_else(|| effective_error(path, "falta un factor de la tabla"))?;
            if units != expected_units
                || published != crate::stutter::tract_length_factor(motif_length, units)
            {
                return Err(effective_error(
                    path,
                    "un factor de la curva no es el del algoritmo",
                ));
            }
        }
    }
    Ok(())
}

/// Comprueba la sección del tartamudeo clonal de la configuración efectiva.
///
/// # Lo que de verdad discrimina aquí
///
/// Que **la probabilidad publicada salga de las dos fracciones publicadas y
/// del número de ciclos publicado**. Sin esta comprobación, el documento
/// podría llevar tres números que no tienen nada que ver entre sí y nadie
/// podría distinguirlo de uno correcto. Y que la marca de tosquedad esté: una
/// tasa que arrastra efectos de individuo y de lote presentada sin ella se
/// leería como una medida.
fn validate_effective_clonal_stutter(
    stutter: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<(), Diagnostic> {
    // El multiplicador de los homopolímeros (DTC-099) solo aparece si el
    // escenario lo declaró. Qué valor tiene y qué fracción con PCR resulta de
    // él no se juzga aquí, sino donde se juzga todo el evento técnico: contra
    // lo que el TOML copiado resuelve, que lo ata a la calibración y a lo
    // declarado (REQ-VAL-61).
    let mut fields = vec![
        "algorithm",
        "cycles",
        "formula",
        "coarse",
        "coarse_reason",
        "calibration",
        "per_cycle_slip",
    ];
    if stutter.contains_key("homopolymer_pcr_fold") {
        fields.push("homopolymer_pcr_fold");
    }
    validate_effective_closed_object(
        stutter,
        &fields,
        "technical_event.artifacts.pcr.stutter",
        path,
    )?;
    if effective_non_empty_text(stutter, "algorithm", path)?
        != crate::clonal_stutter::CLONAL_STUTTER_ALGORITHM
        || effective_non_empty_text(stutter, "formula", path)?
            != crate::clonal_stutter::CLONAL_STUTTER_FORMULA
    {
        return Err(effective_error(
            path,
            "algoritmo o fórmula del tartamudeo clonal inválidos",
        ));
    }
    if stutter.get("coarse") != Some(&Value::Bool(true)) {
        return Err(effective_error(
            path,
            "las tasas por ciclo se publican marcadas como toscas",
        ));
    }
    let cycles = effective_nonnegative_u64(stutter, "cycles", path)?;
    let cycles =
        u32::try_from(cycles).map_err(|_| effective_error(path, "ciclos fuera de dominio"))?;
    let entries = stutter
        .get("per_cycle_slip")
        .and_then(Value::as_array)
        .ok_or_else(|| effective_error(path, "falta la tabla de probabilidades por ciclo"))?;
    if entries.len() != crate::stutter::STUTTER_MOTIF_LENGTH_MAX {
        return Err(effective_error(
            path,
            "la tabla de probabilidades por ciclo no cubre el tramo calibrado",
        ));
    }
    for (index, entry) in entries.iter().enumerate() {
        let entry = entry
            .as_object()
            .ok_or_else(|| effective_error(path, "una fila de la tabla por ciclo no es objeto"))?;
        validate_effective_closed_object(
            entry,
            &[
                "motif_length_bases",
                "with_pcr_fraction",
                "without_pcr_fraction",
                "probability",
                "source",
            ],
            "technical_event.artifacts.pcr.stutter.per_cycle_slip",
            path,
        )?;
        if effective_nonnegative_u64(entry, "motif_length_bases", path)? != (index as u64) + 1 {
            return Err(effective_error(
                path,
                "la tabla por ciclo no va en orden de longitud de motivo",
            ));
        }
        let source = effective_non_empty_text(entry, "source", path)?;
        let with_pcr = entry
            .get("with_pcr_fraction")
            .and_then(Value::as_f64)
            .ok_or_else(|| effective_error(path, "falta la fracción con PCR"))?;
        let without_pcr = entry
            .get("without_pcr_fraction")
            .and_then(Value::as_f64)
            .ok_or_else(|| effective_error(path, "falta la fracción sin PCR"))?;
        let probability = entry
            .get("probability")
            .and_then(Value::as_f64)
            .ok_or_else(|| effective_error(path, "falta la probabilidad por ciclo"))?;
        match source {
            "declared" => {}
            "derived" => {
                let expected = crate::clonal_stutter::per_cycle_slip_probability(
                    with_pcr,
                    without_pcr,
                    cycles,
                );
                if probability != expected {
                    return Err(effective_error(
                        path,
                        "una probabilidad por ciclo no sale de las fracciones publicadas",
                    ));
                }
            }
            _ => {
                return Err(effective_error(
                    path,
                    "la procedencia de una probabilidad por ciclo no es ni derivada ni declarada",
                ));
            }
        }
    }
    Ok(())
}

/// Comprueba la sección de amplificación de la configuración efectiva.
///
/// Lo que de verdad discrimina aquí es que la **derivación** viaje con los
/// valores: una `m` publicada sin el método ni las iteraciones que la
/// produjeron no se distingue de una inventada, y quien quiera repetir la
/// ejecución en otra máquina no tendría con qué comprobarla. Se comprueba
/// además que la `m` publicada reproduzca de verdad la fracción declarada, que
/// es lo que convierte la ida y vuelta en una afirmación verificable.
fn validate_effective_pcr(
    pcr: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<(), Diagnostic> {
    // El catálogo que se publica es el de las decisiones que esta
    // amplificación abre: el v6 en cuanto lleva tartamudeo clonal, el v5
    // mientras no lo lleve. Un v6 sin la sección, o un v5 con ella, sería un
    // documento en el que el catálogo y el contenido se contradicen. Y sin
    // loci de repetición la sección **no aparece**, de modo que una
    // biblioteca amplificada sin microsatélites publica exactamente el
    // documento de antes de F4.10.
    let opens_lineage = pcr.contains_key("stutter");
    let mut fields = vec![
        "applicable",
        "algorithm",
        "rng_catalog",
        "cycles",
        "efficiency",
        "early_cycles",
        "declared_duplicate_fraction",
        "expected_duplicate_fraction",
        "mean_pairs_per_molecule",
        "duplicate_fraction_inversion",
        "max_family_size",
        "gc_max_attempts",
        "gc_relative_efficiency",
        "efficiency_classes",
    ];
    if opens_lineage {
        fields.push("stutter");
    }
    validate_effective_closed_object(pcr, &fields, "technical_event.artifacts.pcr", path)?;
    let expected_catalog = if opens_lineage {
        crate::randomness::F4_TECHNICAL_RNG_CATALOG_V6
    } else {
        crate::randomness::F4_TECHNICAL_RNG_CATALOG_V5
    };
    if effective_non_empty_text(pcr, "algorithm", path)?
        != crate::pcr_amplification::PCR_AMPLIFICATION_ALGORITHM
        || effective_non_empty_text(pcr, "rng_catalog", path)? != expected_catalog
    {
        return Err(effective_error(path, "algoritmo de amplificación inválido"));
    }
    if opens_lineage {
        validate_effective_clonal_stutter(effective_object(pcr, "stutter", path)?, path)?;
    }
    let inversion = effective_object(pcr, "duplicate_fraction_inversion", path)?;
    validate_effective_closed_object(
        inversion,
        &["method", "iterations"],
        "technical_event.artifacts.pcr.duplicate_fraction_inversion",
        path,
    )?;
    if effective_non_empty_text(inversion, "method", path)?
        != crate::pcr_amplification::PCR_DUPLICATE_FRACTION_INVERSION_METHOD
    {
        return Err(effective_error(
            path,
            "método de inversión de la fracción de duplicados inválido",
        ));
    }
    let declared = pcr
        .get("declared_duplicate_fraction")
        .and_then(Value::as_f64)
        .ok_or_else(|| effective_error(path, "falta la fracción de duplicados declarada"))?;
    let mean_pairs = pcr
        .get("mean_pairs_per_molecule")
        .and_then(Value::as_f64)
        .ok_or_else(|| effective_error(path, "falta la m derivada"))?;
    let iterations = effective_nonnegative_u64(inversion, "iterations", path)?;
    // Con fracción cero la inversión **no itera**: devuelve cero exacto por
    // retorno anticipado, y un residuo minúsculo cambiaría todos los FASTQ.
    let expected_iterations = if declared == 0.0 {
        0
    } else {
        u64::from(crate::pcr_amplification::PCR_DUPLICATE_FRACTION_INVERSION_ITERATIONS)
    };
    if iterations != expected_iterations || (declared == 0.0 && mean_pairs != 0.0) {
        return Err(effective_error(
            path,
            "la inversión publicada no corresponde a la fracción declarada",
        ));
    }
    let expected = pcr
        .get("expected_duplicate_fraction")
        .and_then(Value::as_f64)
        .ok_or_else(|| effective_error(path, "falta la fracción esperada"))?;
    if expected != crate::pcr_amplification::expected_duplicate_fraction(mean_pairs) {
        return Err(effective_error(
            path,
            "la fracción esperada publicada no sale de la m publicada",
        ));
    }
    let classes = pcr
        .get("efficiency_classes")
        .and_then(Value::as_array)
        .ok_or_else(|| effective_error(path, "faltan las clases de eficiencia"))?;
    if classes.is_empty()
        || classes.len() > crate::technical_profile::PCR_MAXIMUM_EFFICIENCY_CLASSES as usize
    {
        return Err(effective_error(
            path,
            "las clases de eficiencia publicadas están fuera del contrato",
        ));
    }
    let knots = pcr
        .get("gc_relative_efficiency")
        .and_then(Value::as_array)
        .ok_or_else(|| effective_error(path, "falta la curva de composición"))?;
    if knots.len() < 2 {
        return Err(effective_error(
            path,
            "la curva de composición publicada necesita al menos dos nudos",
        ));
    }
    Ok(())
}

fn validate_effective_technical_event(
    effective: &serde_json::Map<String, Value>,
    initial_individual_ids: &BTreeSet<IndividualId>,
    direct_event_ids: &BTreeSet<EventId>,
    may_declare_repeats: bool,
    path: &Path,
) -> Result<(), Diagnostic> {
    let event = effective_object(effective, "technical_event", path)?;
    const FIELDS: [&str; 12] = [
        "event_id",
        "individual_ids",
        "profile",
        "read_length",
        "quality",
        "sequencing_errors",
        "artifacts",
        "biological_contamination",
        "libraries",
        "rng_catalog",
        "id_catalog",
        "target",
    ];
    const FIELDS_WITH_STUTTER: [&str; 13] = [
        "event_id",
        "individual_ids",
        "profile",
        "read_length",
        "quality",
        "sequencing_errors",
        "artifacts",
        "biological_contamination",
        "libraries",
        "rng_catalog",
        "id_catalog",
        "target",
        "stutter",
    ];
    // La sección del tartamudeo y el catálogo v4 **van juntos**, igual que en
    // el manifiesto del evento: uno sin el otro sería un documento que dice
    // haber tartamudeado bajo un catálogo que no tiene esa etapa, o al revés.
    let declares_stutter = event.contains_key("stutter");
    // La sección del tartamudeo **solo cabe en la versión que admite
    // repeticiones**: sin loci declarados no hay nada que tartamudear, y sin
    // repeticiones no hay loci. Admitirla en una versión anterior dejaría al
    // lector de Rust diciendo algo distinto del esquema publicado, que la
    // rechaza como campo desconocido.
    if declares_stutter && !may_declare_repeats {
        return Err(effective_error(
            path,
            "la sección de tartamudeo no pertenece a esta versión de configuración efectiva",
        ));
    }
    validate_effective_closed_object(
        event,
        if declares_stutter {
            &FIELDS_WITH_STUTTER
        } else {
            &FIELDS
        },
        "technical_event",
        path,
    )?;
    let event_id = EventId::parse(
        effective_non_empty_text(event, "event_id", path)?,
        "effective_config",
    )
    .map_err(|_| effective_error(path, "event_id técnico inválido"))?;
    if direct_event_ids.contains(&event_id) {
        return Err(effective_error(
            path,
            "event_id técnico colisiona con un evento directo",
        ));
    }
    let read_length = effective_nonnegative_u64(event, "read_length", path)?;
    let profile = effective_object(event, "profile", path)?;
    let expected_profile = profile
        .get("id")
        .and_then(Value::as_str)
        .and_then(f4_technical_profile_object);
    if expected_profile.as_ref() != Some(&Value::Object(profile.clone()))
        || !(1..=150).contains(&read_length)
    {
        return Err(effective_error(path, "perfil técnico mínimo inválido"));
    }
    // La amplificación estrena el v5, y **manda sobre el v4**: un evento que
    // amplifica y además tartamudea abre las dos etapas y publica el más alto.
    let declared_pcr = effective_object(event, "artifacts", path)
        .ok()
        .and_then(|artifacts| artifacts.get("pcr"))
        .and_then(Value::as_object);
    let declares_pcr =
        declared_pcr.and_then(|pcr| pcr.get("applicable")) == Some(&Value::Bool(true));
    // Y el tartamudeo clonal, que es el bloque `stutter` de la amplificación,
    // estrena el v6 (DTC-092, DT-040): el catálogo de la raíz del evento es el
    // mismo que el del bloque, que `validate_effective_pcr` ata a ese bloque.
    // `declares_pcr &&` es equivalente (no discrimina): un bloque de PCR con
    // `stutter` y `applicable = false` lo rechaza antes el objeto cerrado del
    // bloque sin amplificación, que solo admite `applicable`. Se deja porque
    // dice la condición tal como la fija DTC-092.
    let declares_lineage =
        declares_pcr && declared_pcr.is_some_and(|pcr| pcr.contains_key("stutter"));
    let expected_catalog = if declares_lineage {
        crate::randomness::F4_TECHNICAL_RNG_CATALOG_V6
    } else if declares_pcr {
        crate::randomness::F4_TECHNICAL_RNG_CATALOG_V5
    } else if declares_stutter {
        crate::randomness::F4_TECHNICAL_RNG_CATALOG_V4
    } else {
        crate::randomness::F4_TECHNICAL_RNG_CATALOG_V3
    };
    if effective_non_empty_text(event, "rng_catalog", path)? != expected_catalog
        || event.get("id_catalog") != Some(&f4_id_catalog_value())
    {
        return Err(effective_error(path, "catálogo técnico F4 inválido"));
    }
    if declares_stutter {
        validate_effective_stutter(effective_object(event, "stutter", path)?, path)?;
    }
    let contamination = effective_object(event, "biological_contamination", path)?;
    validate_effective_closed_object(
        contamination,
        &["percent_range", "recipient_ids"],
        "technical_event.biological_contamination",
        path,
    )?;
    let percent_range = effective_object(contamination, "percent_range", path)?;
    validate_effective_closed_object(
        percent_range,
        &["minimum", "maximum"],
        "technical_event.biological_contamination.percent_range",
        path,
    )?;
    let minimum_percent = percent_range.get("minimum").and_then(Value::as_f64);
    let maximum_percent = percent_range.get("maximum").and_then(Value::as_f64);
    if !matches!((minimum_percent, maximum_percent), (Some(minimum), Some(maximum)) if minimum.is_finite() && maximum.is_finite() && (0.0..=100.0).contains(&minimum) && (0.0..=100.0).contains(&maximum) && minimum <= maximum)
    {
        return Err(effective_error(
            path,
            "rango de contaminación biológica inválido",
        ));
    }
    let quality = effective_object(event, "quality", path)?;
    validate_effective_closed_object(
        quality,
        &["acgt_phred", "n_phred"],
        "technical_event.quality",
        path,
    )?;
    if effective_nonnegative_u64(quality, "acgt_phred", path)? != 40
        || effective_nonnegative_u64(quality, "n_phred", path)? != 0
    {
        return Err(effective_error(path, "calidad técnica mínima inválida"));
    }
    let sequencing_errors = effective_object(event, "sequencing_errors", path)?;
    validate_effective_closed_object(
        sequencing_errors,
        &[
            "requested_mode",
            "effective_mode",
            "qualities_represent_realized_error_probability",
        ],
        "technical_event.sequencing_errors",
        path,
    )?;
    let requested_mode = effective_non_empty_text(sequencing_errors, "requested_mode", path)?;
    let effective_mode = effective_non_empty_text(sequencing_errors, "effective_mode", path)?;
    let quality_mark = sequencing_errors
        .get("qualities_represent_realized_error_probability")
        .and_then(Value::as_bool);
    if requested_mode != effective_mode
        || !matches!(requested_mode, "enabled" | "disabled")
        || quality_mark != Some(requested_mode == "enabled")
    {
        return Err(effective_error(
            path,
            "modo de errores de secuenciación efectivo inválido",
        ));
    }
    let artifacts = effective_object(event, "artifacts", path)?;
    validate_effective_closed_object(
        artifacts,
        &[
            "chimera",
            "index_hopping",
            "pcr",
            "optical_duplicates",
            "gc",
            "adapters",
        ],
        "technical_event.artifacts",
        path,
    )?;
    let chimera = effective_object(artifacts, "chimera", path)?;
    validate_effective_closed_object(
        chimera,
        &["rate"],
        "technical_event.artifacts.chimera",
        path,
    )?;
    if !matches!(chimera.get("rate").and_then(Value::as_f64), Some(value) if value.is_finite() && (0.0..=1.0).contains(&value))
    {
        return Err(effective_error(
            path,
            "artefacto de quimera efectivo inválido",
        ));
    }
    let index_hopping = effective_object(artifacts, "index_hopping", path)?;
    validate_effective_closed_object(
        index_hopping,
        &["rate"],
        "technical_event.artifacts.index_hopping",
        path,
    )?;
    if !matches!(index_hopping.get("rate").and_then(Value::as_f64), Some(value) if value.is_finite() && (0.0..=1.0).contains(&value))
    {
        return Err(effective_error(
            path,
            "artefacto de index hopping efectivo inválido",
        ));
    }
    let pcr = effective_object(artifacts, "pcr", path)?;
    if declares_pcr {
        validate_effective_pcr(pcr, path)?;
    } else {
        validate_effective_closed_object(
            pcr,
            &["applicable"],
            "technical_event.artifacts.pcr",
            path,
        )?;
        if pcr.get("applicable") != Some(&Value::Bool(false)) {
            return Err(effective_error(
                path,
                "artefactos de duplicación del perfil PCR-free inválidos",
            ));
        }
    }
    let optical_duplicates = effective_object(artifacts, "optical_duplicates", path)?;
    validate_effective_closed_object(
        optical_duplicates,
        &["realized_pairs"],
        "technical_event.artifacts.optical_duplicates",
        path,
    )?;
    if effective_nonnegative_u64(optical_duplicates, "realized_pairs", path)? != 0 {
        return Err(effective_error(
            path,
            "artefactos de duplicación del perfil PCR-free inválidos",
        ));
    }
    let gc = effective_object(artifacts, "gc", path)?;
    validate_effective_closed_object(gc, &["mode"], "technical_event.artifacts.gc", path)?;
    let adapters = effective_object(artifacts, "adapters", path)?;
    validate_effective_closed_object(
        adapters,
        &["enabled"],
        "technical_event.artifacts.adapters",
        path,
    )?;
    let gc_mode = gc.get("mode").and_then(Value::as_str);
    // El modo `curve` solo existe con amplificación: sin ella nadie declara
    // una curva y publicarlo sería afirmar un sesgo que no se aplicó.
    let gc_mode_valid = match gc_mode {
        Some("neutral") => true,
        Some("curve") => declares_pcr,
        _ => false,
    };
    if !gc_mode_valid || adapters.get("enabled") != Some(&Value::Bool(false)) {
        return Err(effective_error(
            path,
            "artefactos GC o adaptadores del perfil inicial inválidos",
        ));
    }
    let mut individuals = BTreeSet::new();
    let individual_ids = effective_array(event, "individual_ids", path)?;
    if individual_ids.is_empty() {
        return Err(effective_error(path, "technical_event sin individuos"));
    }
    for individual_id in individual_ids {
        let individual_id = individual_id
            .as_str()
            .ok_or_else(|| effective_error(path, "individual_id técnico inválido"))?;
        let individual_id = IndividualId::parse(individual_id, "effective_config")
            .map_err(|_| effective_error(path, "individual_id técnico inválido"))?;
        if !individuals.insert(individual_id.clone()) {
            return Err(effective_error(path, "individual_id técnico repetido"));
        }
        if !initial_individual_ids.contains(&individual_id) {
            return Err(effective_error(
                path,
                "individual_id técnico fuera de las poblaciones iniciales",
            ));
        }
    }
    let recipient_ids = effective_array(contamination, "recipient_ids", path)?;
    if recipient_ids.is_empty() {
        return Err(effective_error(
            path,
            "contaminación biológica sin receptoras",
        ));
    }
    let mut recipients = BTreeSet::new();
    for recipient_id in recipient_ids {
        let recipient_id = recipient_id.as_str().ok_or_else(|| {
            effective_error(path, "receptora de contaminación biológica inválida")
        })?;
        let recipient_id = IndividualId::parse(recipient_id, "effective_config")
            .map_err(|_| effective_error(path, "receptora de contaminación biológica inválida"))?;
        if !individuals.contains(&recipient_id) || !recipients.insert(recipient_id) {
            return Err(effective_error(
                path,
                "receptoras de contaminación inválidas o repetidas",
            ));
        }
    }
    let libraries = effective_array(event, "libraries", path)?;
    if libraries.len() != individuals.len() {
        return Err(effective_error(
            path,
            "libraries no coincide con individual_ids",
        ));
    }
    let mut library_individuals = BTreeSet::new();
    let mut i7 = BTreeSet::new();
    let mut i5 = BTreeSet::new();
    for library in libraries {
        let library = library
            .as_object()
            .ok_or_else(|| effective_error(path, "library inválida"))?;
        validate_effective_closed_object(
            library,
            &[
                "individual_id",
                "library_id",
                "i7",
                "i5",
                "is_contamination_recipient",
            ],
            "technical_event.libraries",
            path,
        )?;
        let individual_id = IndividualId::parse(
            effective_non_empty_text(library, "individual_id", path)?,
            "effective_config",
        )
        .map_err(|_| effective_error(path, "library individual_id inválido"))?;
        // La conversión de error del plan ("biblioteca técnica no derivable") es inalcanzable: los individuos son
        // identificadores ya analizados, distintos y de longitud acotada; el plan solo falla por una colisión de
        // identificadores derivados dentro de un registro recién creado.
        let expected_library = derive_technical_identity_plan(
            RootSeed::parse(
                "root",
                effective_non_empty_text(effective_object(effective, "seed", path)?, "root", path)?,
            )?,
            &ReferenceId::parse(
                effective_non_empty_text(
                    effective_object(effective, "reference", path)?,
                    "id",
                    path,
                )?,
                "effective_config",
            )?,
            event_id.clone(),
            &individuals.iter().cloned().collect::<Vec<_>>(),
        )
        .map_err(|_| effective_error(path, "biblioteca técnica no derivable"))?
        .library(&individual_id)
        .ok_or_else(|| effective_error(path, "library técnica no derivable"))?
        .library_id()
        .as_str()
        .to_owned();
        let valid_udi = |field: &str| {
            effective_non_empty_text(library, field, path).map(|value| {
                value.len() == 8
                    && value
                        .bytes()
                        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
            })
        };
        // La primera mitad es equivalente a `false`: el plan de identidades solo trae las
        // bibliotecas de `individuals`, así que un individuo ajeno ya se rechazó arriba con
        // `library técnica no derivable`. Se conserva como defensa.
        if !individuals.contains(&individual_id)
            || !library_individuals.insert(individual_id.clone())
            || effective_non_empty_text(library, "library_id", path)? != expected_library
            || library.get("is_contamination_recipient")
                != Some(&Value::Bool(recipients.contains(&individual_id)))
            || !valid_udi("i7")?
            || !valid_udi("i5")?
            || !i7.insert(effective_non_empty_text(library, "i7", path)?.to_owned())
            || !i5.insert(effective_non_empty_text(library, "i5", path)?.to_owned())
        {
            return Err(effective_error(path, "biblioteca UDI inválida o repetida"));
        }
    }
    let target = effective_object(event, "target", path)?;
    validate_effective_closed_object(target, &["coverage_wgs"], "technical_event.target", path)?;
    if !matches!(target.get("coverage_wgs").and_then(Value::as_f64), Some(value) if value.is_finite() && value >= 0.0)
    {
        return Err(effective_error(path, "cobertura WGS técnica inválida"));
    }
    Ok(())
}

fn validate_manifest_authorizations(value: Option<&Value>, path: &Path) -> Result<(), Diagnostic> {
    let value = value.ok_or_else(|| manifest_error(path, "falta authorizations"))?;
    validate_authorizations_value(value).map_err(|detail| manifest_error_from_reason(path, detail))
}

fn validate_authorizations_value(value: &Value) -> Result<(), &'static str> {
    // Redundante con la condición de abajo (DT-001, tanda 9): un valor que no es objeto, tratado como objeto
    // vacío, no tiene dos claves y lo rechaza la condición siguiente con **el mismo texto**.
    let object = value
        .as_object()
        .ok_or_else(|| reason("authorizations inválido"))?;
    if object.len() != 2
        || !matches!(object.get("allow_empty_snv_matrix"), Some(Value::Bool(_)))
        || !matches!(
            object.get("allow_incompatible_genotypes"),
            Some(Value::Bool(_))
        )
    {
        return Err(reason("authorizations inválido"));
    }
    Ok(())
}

fn validate_configuration_input(
    object: &serde_json::Map<String, Value>,
    catalog: &BTreeMap<&str, &str>,
    path: &Path,
) -> Result<String, Diagnostic> {
    const FIELDS: [&str; 3] = ["kind", "original_path", "artifact_id"];
    validate_closed_object(object, &FIELDS, "configuration_input", path)?;
    if object.get("kind").and_then(Value::as_str) != Some("general") {
        return Err(manifest_error(path, "configuration_input.kind inválido"));
    }
    required_non_empty_text(object, "original_path", path)?;
    let id = required_non_empty_text(object, "artifact_id", path)?;
    require_artifact_kind(catalog, id, "config_general_toml", path)?;
    Ok(id.to_owned())
}

fn validate_references(
    values: &[Value],
    catalog: &BTreeMap<&str, &str>,
    path: &Path,
) -> Result<BTreeMap<String, String>, Diagnostic> {
    const FIELDS: [&str; 2] = ["id", "fasta_artifact_id"];
    let mut references = BTreeMap::new();
    for value in values {
        let object = value
            .as_object()
            .ok_or_else(|| manifest_error(path, "una referencia no es objeto"))?;
        validate_closed_object(object, &FIELDS, "references[]", path)?;
        let id = required_non_empty_text(object, "id", path)?;
        let fasta_id = required_non_empty_text(object, "fasta_artifact_id", path)?;
        if references
            .insert(id.to_owned(), fasta_id.to_owned())
            .is_some()
        {
            return Err(manifest_error(path, "ID de referencia repetido"));
        }
        require_artifact_kind(catalog, fasta_id, "reference_fasta", path)?;
    }
    Ok(references)
}

/// Lo que el manifiesto publica de la referencia final (DTC-098), ya validado.
struct ValidatedManifestInsertion {
    state: UnitState,
    map_artifact_id: String,
}

/// **La sección `reference_insertion` del manifiesto general** (DTC-098,
/// REQ-MAN-07).
///
/// Comprueba la forma cerrada, que la referencia final y la de origen están
/// entre las referencias del manifiesto con los FASTA que dicen, que el mapa
/// es un artefacto de su clase y versión, y que la lista de cambios no está
/// vacía y cada cambio tiene sus cuatro campos. Que los cambios sean **los
/// declarados** y que el FASTA final sea el suministrado con esos cambios lo
/// juzga la validación física, que tiene la configuración y las bases.
fn validate_manifest_reference_insertion(
    value: &Value,
    catalog: &BTreeMap<&str, &str>,
    references: &BTreeMap<String, String>,
    path: &Path,
) -> Result<ValidatedManifestInsertion, Diagnostic> {
    const FIELDS: [&str; 9] = [
        "id",
        "source_reference_id",
        "state",
        "fasta_artifact_id",
        "map_artifact_id",
        "source_fasta_artifact_id",
        "map_document_kind",
        "map_schema_version",
        "insertions",
    ];
    const CHANGE_FIELDS: [&str; 4] = ["locus_id", "sequence_id", "insert_after", "inserted_bases"];
    let object = value
        .as_object()
        .ok_or_else(|| manifest_error(path, "reference_insertion no es objeto"))?;
    validate_closed_object(object, &FIELDS, "reference_insertion", path)?;
    let id = required_non_empty_text(object, "id", path)?;
    let source = required_non_empty_text(object, "source_reference_id", path)?;
    let fasta = required_non_empty_text(object, "fasta_artifact_id", path)?;
    let source_fasta = required_non_empty_text(object, "source_fasta_artifact_id", path)?;
    if id == source
        || references.get(id).map(String::as_str) != Some(fasta)
        || references.get(source).map(String::as_str) != Some(source_fasta)
    {
        return Err(manifest_error(
            path,
            "reference_insertion no enlaza una referencia final distinta de su origen, con los FASTA que el manifiesto registra",
        ));
    }
    let map = required_non_empty_text(object, "map_artifact_id", path)?;
    require_artifact_kind(
        catalog,
        map,
        crate::reference_tract_insertion::COORDINATE_MAP_DOCUMENT_KIND,
        path,
    )?;
    if object.get("map_document_kind").and_then(Value::as_str)
        != Some(crate::reference_tract_insertion::COORDINATE_MAP_DOCUMENT_KIND)
        || object.get("map_schema_version").and_then(Value::as_str)
            != Some(crate::reference_tract_insertion::COORDINATE_MAP_SCHEMA_VERSION)
    {
        return Err(manifest_error(
            path,
            "reference_insertion no declara la clase y la versión del mapa de coordenadas",
        ));
    }
    let state = match object.get("state").and_then(Value::as_str) {
        Some("complete") => UnitState::Complete,
        Some("failed") => UnitState::Failed,
        _ => {
            return Err(manifest_error(
                path,
                "reference_insertion no tiene un estado válido",
            ));
        }
    };
    let changes = object
        .get("insertions")
        .and_then(Value::as_array)
        .filter(|changes| !changes.is_empty())
        .ok_or_else(|| manifest_error(path, "reference_insertion no publica ningún cambio"))?;
    for change in changes {
        let well_formed = change.as_object().is_some_and(|change| {
            change.len() == CHANGE_FIELDS.len()
                && CHANGE_FIELDS
                    .iter()
                    .all(|field| change.contains_key(*field))
                && change
                    .get("locus_id")
                    .and_then(Value::as_str)
                    .is_some_and(|text| !text.is_empty())
                && change
                    .get("sequence_id")
                    .and_then(Value::as_str)
                    .is_some_and(|text| !text.is_empty())
                && change
                    .get("insert_after")
                    .and_then(Value::as_u64)
                    .is_some_and(|value| value >= 1)
                && change
                    .get("inserted_bases")
                    .and_then(Value::as_u64)
                    .is_some_and(|value| value >= 1)
        });
        if !well_formed {
            return Err(manifest_error(
                path,
                "un cambio de reference_insertion no tiene exactamente locus, secuencia, punto y bases",
            ));
        }
    }
    Ok(ValidatedManifestInsertion {
        state,
        map_artifact_id: map.to_owned(),
    })
}

struct ValidatedManifestReductions {
    states: Vec<UnitState>,
    derived_reference_ids: BTreeSet<String>,
    requested_artifact_ids: BTreeSet<String>,
}

fn validate_reference_reductions(
    values: &[Value],
    catalog: &BTreeMap<&str, &str>,
    references: &BTreeMap<String, String>,
    path: &Path,
) -> Result<ValidatedManifestReductions, Diagnostic> {
    const FIELDS: [&str; 14] = [
        "id",
        "source_reference_id",
        "eligible_bases",
        "region_size_bases",
        "target",
        "root_seed",
        "selection_subseed",
        "selection_order",
        "state",
        "fasta_artifact_id",
        "map_artifact_id",
        "source_fasta_artifact_id",
        "map_document_kind",
        "map_schema_version",
    ];
    const TARGET_FIELDS: [&str; 3] = ["mode", "declared", "bases"];
    let mut reduction_ids = BTreeSet::new();
    let mut states = Vec::with_capacity(values.len());
    let mut derived_reference_ids = BTreeSet::new();
    let mut requested_artifact_ids = BTreeSet::new();
    for value in values {
        let object = value
            .as_object()
            .ok_or_else(|| manifest_error(path, "una reducción no es objeto"))?;
        validate_closed_object(object, &FIELDS, "reference_reductions[]", path)?;
        let id = required_non_empty_text(object, "id", path)?;
        let source_id = required_non_empty_text(object, "source_reference_id", path)?;
        if !reduction_ids.insert(id) {
            return Err(manifest_error(path, "ID de reducción repetido"));
        }
        derived_reference_ids.insert(id.to_owned());
        required_positive_u64(object, "eligible_bases", path)?;
        required_positive_u64(object, "region_size_bases", path)?;
        let target = required_object(object, "target", path)?;
        validate_closed_object(
            target,
            &TARGET_FIELDS,
            "reference_reductions[].target",
            path,
        )?;
        match target.get("mode").and_then(Value::as_str) {
            Some("target_bases" | "reduction_percent") => {}
            _ => return Err(manifest_error(path, "modo de reducción inválido")),
        }
        required_non_empty_text(target, "declared", path)?;
        required_positive_u64(target, "bases", path)?;
        validate_lower_hex_64(
            required_non_empty_text(object, "root_seed", path)?,
            "root_seed",
            path,
        )?;
        if required_non_empty_text(object, "map_document_kind", path)?
            != REDUCTION_MAP_DOCUMENT_KIND
            || required_non_empty_text(object, "map_schema_version", path)?
                != REDUCTION_MAP_SCHEMA_VERSION
        {
            return Err(manifest_error(
                path,
                "algoritmo o contrato de mapa de reducción incompatible",
            ));
        }
        validate_lower_hex_64(
            required_non_empty_text(object, "selection_subseed", path)?,
            "selection_subseed",
            path,
        )?;
        let selection_order = required_array(object, "selection_order", path)?;
        if selection_order.is_empty() {
            return Err(manifest_error(path, "selection_order está vacío"));
        }
        for order in selection_order {
            if order.as_u64().is_none_or(|value| value == 0) {
                return Err(manifest_error(path, "selection_order inválido"));
            }
        }
        let state = match object.get("state").and_then(Value::as_str) {
            Some("incomplete") => UnitState::Incomplete,
            Some("complete") => UnitState::Complete,
            Some("failed") => UnitState::Failed,
            _ => return Err(manifest_error(path, "estado de reducción inválido")),
        };
        states.push(state);
        let mut linked = BTreeMap::new();
        for (field, kind) in [
            ("fasta_artifact_id", "reference_fasta"),
            ("map_artifact_id", "reference_reduction_map"),
            ("source_fasta_artifact_id", "reference_fasta"),
        ] {
            let id = optional_text(object, field, path)?;
            if let Some(id) = id {
                require_artifact_kind(catalog, id, kind, path)?;
                if field != "source_fasta_artifact_id" {
                    requested_artifact_ids.insert(id.to_owned());
                }
            }
            linked.insert(field, id);
        }
        if state == UnitState::Complete && linked.values().any(Option::is_none) {
            return Err(manifest_error(
                path,
                "una reducción complete exige sus tres enlaces de artefacto",
            ));
        }
        if linked["fasta_artifact_id"].is_some()
            && linked["fasta_artifact_id"] == linked["source_fasta_artifact_id"]
        {
            return Err(manifest_error(
                path,
                "una reducción no puede reutilizar el mismo FASTA como fuente y derivado",
            ));
        }
        if let Some(fasta_id) = linked["fasta_artifact_id"]
            && references.get(id).map(String::as_str) != Some(fasta_id)
        {
            return Err(manifest_error(
                path,
                "la reducción no coincide con el enlace de su referencia derivada",
            ));
        }
        if let Some(source_fasta_id) = linked["source_fasta_artifact_id"]
            && references.get(source_id).map(String::as_str) != Some(source_fasta_id)
        {
            return Err(manifest_error(
                path,
                "la reducción no coincide con el enlace de su referencia fuente",
            ));
        }
    }
    Ok(ValidatedManifestReductions {
        states,
        derived_reference_ids,
        requested_artifact_ids,
    })
}

fn validate_vcf_outputs(
    values: &[Value],
    catalog: &BTreeMap<&str, &str>,
    references: &BTreeMap<String, String>,
    with_normalization_version: bool,
    path: &Path,
) -> Result<BTreeSet<String>, Diagnostic> {
    if values.len() > 1 {
        return Err(manifest_error(
            path,
            "solo se admite un VCF final por ejecución",
        ));
    }
    let mut requested = BTreeSet::new();
    let mut reference_ids = BTreeSet::new();
    for value in values {
        let object = value
            .as_object()
            .ok_or_else(|| manifest_error(path, "vcf_outputs contiene un valor no objeto"))?;
        const FIELDS: [&str; 7] = [
            "state",
            "reference_id",
            "samples",
            "mode",
            "vcf_artifact_id",
            "index_kind",
            "index_artifact_id",
        ];
        if with_normalization_version {
            // La versión 6 registra la del algoritmo de normalización
            // (DTC-064), obligatoria y solo la que este programa aplica.
            let mut fields = FIELDS.to_vec();
            fields.push("normalization_version");
            validate_closed_object(object, &fields, "vcf_outputs[]", path)?;
            if object.get("normalization_version").and_then(Value::as_str)
                != Some(VCF_NORMALIZATION_VERSION)
            {
                return Err(manifest_error_for_schema(
                    path,
                    "manifest-general-v6.schema.json",
                    "vcf_outputs[].normalization_version no es la versión del algoritmo de normalización VCF",
                ));
            }
        } else {
            validate_closed_object(object, &FIELDS, "vcf_outputs[]", path)?;
        }
        if object.get("state").and_then(Value::as_str) != Some("complete") {
            return Err(manifest_error(path, "un VCF publicado debe estar complete"));
        }
        let reference_id = required_non_empty_text(object, "reference_id", path)?;
        if !references.contains_key(reference_id) || !reference_ids.insert(reference_id.to_owned())
        {
            return Err(manifest_error(
                path,
                "VCF con referencia ausente o duplicada",
            ));
        }
        let samples = required_array(object, "samples", path)?;
        let mut sample_ids = BTreeSet::new();
        for sample in samples {
            let sample = sample
                .as_str()
                .filter(|sample| !sample.is_empty())
                .ok_or_else(|| manifest_error(path, "muestra VCF inválida"))?;
            if !sample_ids.insert(sample) {
                return Err(manifest_error(path, "muestra VCF duplicada"));
            }
        }
        let vcf_id = required_non_empty_text(object, "vcf_artifact_id", path)?;
        require_artifact_kind(catalog, vcf_id, "truth_vcf", path)?;
        match object.get("mode").and_then(Value::as_str) {
            Some("text") => {
                if !object.get("index_kind").is_some_and(Value::is_null)
                    || !object.get("index_artifact_id").is_some_and(Value::is_null)
                {
                    return Err(manifest_error(path, "VCF de texto no admite índice"));
                }
            }
            Some("bgzf") => {
                let expected_kind = match object.get("index_kind").and_then(Value::as_str) {
                    Some("tbi") => "vcf_tbi_index",
                    Some("csi") => "vcf_csi_index",
                    _ => return Err(manifest_error(path, "VCF BGZF exige índice TBI o CSI")),
                };
                let index_id = optional_text(object, "index_artifact_id", path)?
                    .ok_or_else(|| manifest_error(path, "VCF BGZF exige artefacto de índice"))?;
                require_artifact_kind(catalog, index_id, expected_kind, path)?;
                requested.insert(index_id.to_owned());
            }
            _ => return Err(manifest_error(path, "modo VCF inválido")),
        }
        requested.insert(vcf_id.to_owned());
    }
    Ok(requested)
}

fn validate_artifact(value: &Value, path: &Path) -> Result<ArtifactRecord, Diagnostic> {
    const FIELDS: [&str; 5] = ["id", "kind", "path", "size_bytes", "checksum"];
    const CHECKSUM_FIELDS: [&str; 2] = ["algorithm", "digest"];
    let artifact = value
        .as_object()
        .ok_or_else(|| manifest_error(path, "un artefacto no es objeto"))?;
    validate_closed_object(artifact, &FIELDS, "artifact", path)?;
    let id = required_non_empty_text(artifact, "id", path)?;
    let kind = required_non_empty_text(artifact, "kind", path)?;
    let relative = required_non_empty_text(artifact, "path", path)?;
    validate_relative_link(relative)?;
    let checksum = required_object(artifact, "checksum", path)?;
    validate_closed_object(checksum, &CHECKSUM_FIELDS, "artifact.checksum", path)?;
    if checksum.get("algorithm").and_then(Value::as_str) != Some("sha256") {
        return Err(manifest_error(path, "checksum no usa sha256"));
    }
    let digest = required_non_empty_text(checksum, "digest", path)?;
    validate_lower_hex_64(digest, "digest", path)?;
    Ok(ArtifactRecord {
        id: id.to_owned(),
        kind: kind.to_owned(),
        path: relative.to_owned(),
        size_bytes: artifact
            .get("size_bytes")
            .and_then(Value::as_u64)
            .ok_or_else(|| manifest_error(path, "size_bytes inválido"))?,
        digest: digest.to_owned(),
    })
}

fn validate_diagnostics(
    values: &[Value],
    catalog_version: &str,
    path: &Path,
) -> Result<(), Diagnostic> {
    const FIELDS: [&str; 2] = ["code", "message"];
    for value in values {
        let object = value
            .as_object()
            .ok_or_else(|| manifest_error(path, "un diagnóstico no es objeto"))?;
        validate_closed_object(object, &FIELDS, "diagnostics[]", path)?;
        let code = required_non_empty_text(object, "code", path)?;
        validate_diagnostic_code(code, path)?;
        let message = required_non_empty_text(object, "message", path)?;
        if !diagnostic_matches_catalog_version(catalog_version, code, message) {
            return Err(manifest_error(
                path,
                format!("el diagnóstico {code} no coincide con diagnostics-v{catalog_version}.tsv"),
            ));
        }
    }
    Ok(())
}

fn require_artifact_kind(
    catalog: &BTreeMap<&str, &str>,
    id: &str,
    kind: &str,
    path: &Path,
) -> Result<(), Diagnostic> {
    match catalog.get(id) {
        Some(observed) if *observed == kind => Ok(()),
        Some(observed) => Err(manifest_error(
            path,
            format!("el enlace {id} exige {kind}, pero el catálogo declara {observed}"),
        )),
        None => Err(manifest_error(path, format!("el enlace {id} no existe"))),
    }
}

fn require_effective_artifact_kind(
    catalog: &BTreeMap<&str, &str>,
    id: &str,
    kind: &str,
    path: &Path,
) -> Result<(), Diagnostic> {
    match catalog.get(id) {
        Some(observed) if *observed == kind => Ok(()),
        Some(observed) => Err(effective_error(
            path,
            format!("el enlace {id} exige {kind}, pero el catálogo declara {observed}"),
        )),
        None => Err(effective_error(path, format!("el enlace {id} no existe"))),
    }
}

fn validate_closed_object(
    object: &serde_json::Map<String, Value>,
    fields: &[&str],
    context: &str,
    path: &Path,
) -> Result<(), Diagnostic> {
    if object.keys().any(|key| !fields.contains(&key.as_str())) {
        return Err(manifest_error(
            path,
            format!("campo desconocido en {context}"),
        ));
    }
    Ok(())
}

fn required_object<'a>(
    object: &'a serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<&'a serde_json::Map<String, Value>, Diagnostic> {
    object
        .get(field)
        .and_then(Value::as_object)
        .ok_or_else(|| manifest_error(path, format!("{field} no es objeto")))
}

fn required_array<'a>(
    object: &'a serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<&'a [Value], Diagnostic> {
    object
        .get(field)
        .and_then(Value::as_array)
        .map(Vec::as_slice)
        .ok_or_else(|| manifest_error(path, format!("{field} no es lista")))
}

fn required_non_empty_text<'a>(
    object: &'a serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<&'a str, Diagnostic> {
    let value = object
        .get(field)
        .and_then(Value::as_str)
        .ok_or_else(|| manifest_error(path, format!("falta {field}")))?;
    if value.is_empty() {
        return Err(manifest_error(path, format!("{field} está vacío")));
    }
    Ok(value)
}

fn optional_text<'a>(
    object: &'a serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<Option<&'a str>, Diagnostic> {
    match object.get(field) {
        Some(Value::Null) => Ok(None),
        Some(Value::String(value)) if !value.is_empty() => Ok(Some(value)),
        _ => Err(manifest_error(path, format!("{field} inválido"))),
    }
}

fn required_positive_u64(
    object: &serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<u64, Diagnostic> {
    match object.get(field).and_then(Value::as_u64) {
        Some(value) if value > 0 => Ok(value),
        _ => Err(manifest_error(path, format!("{field} inválido"))),
    }
}

fn validate_lower_hex_64(value: &str, field: &str, path: &Path) -> Result<(), Diagnostic> {
    if value.len() == 64
        && value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        return Ok(());
    }
    Err(manifest_error(path, format!("{field} SHA-256 inválido")))
}

fn validate_diagnostic_code(code: &str, path: &Path) -> Result<(), Diagnostic> {
    let mut parts = code.split('-');
    let valid_category = matches!(parts.next(), Some("GPS"))
        && matches!(
            parts.next(),
            Some("CONF" | "INPUT" | "FMT" | "DOMAIN" | "RES" | "TOOL" | "IO" | "INTERNAL")
        );
    let valid_number = parts.next().is_some_and(|number| {
        number.len() == 3 && number.bytes().all(|byte| byte.is_ascii_digit())
    });
    if valid_category && valid_number && parts.next().is_none() {
        return Ok(());
    }
    Err(manifest_error(path, "código de diagnóstico inválido"))
}

fn validate_effective_seed(
    object: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<(), Diagnostic> {
    const FIELDS: [&str; 2] = ["root", "origin"];
    validate_effective_closed_object(object, &FIELDS, "seed", path)?;
    validate_lower_hex_64(
        effective_non_empty_text(object, "root", path)?,
        "seed.root",
        path,
    )?;
    match object.get("origin").and_then(Value::as_str) {
        Some("declared" | "system_csprng") => Ok(()),
        _ => Err(effective_error(path, "seed.origin inválido")),
    }
}

fn validate_effective_normalization(
    object: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<(), Diagnostic> {
    const FIELDS: [&str; 3] = ["tolerance", "canonical_order", "sum_algorithm"];
    validate_effective_closed_object(object, &FIELDS, "normalization", path)?;
    let tolerance = object
        .get("tolerance")
        .and_then(Value::as_f64)
        .filter(|value| value.is_finite() && (0.0..=1e-6).contains(value))
        .ok_or_else(|| effective_error(path, "normalization.tolerance inválida"))?;
    let _ = tolerance;
    if object.get("canonical_order").and_then(Value::as_str)
        != Some("population_id,contig,position,ref,alt,variant_id,source_id")
        || object.get("sum_algorithm").and_then(Value::as_str) != Some("neumaier_sum_v1")
    {
        return Err(effective_error(
            path,
            "metadatos de normalización incompatibles",
        ));
    }
    Ok(())
}

fn validate_effective_reference(
    object: &serde_json::Map<String, Value>,
    catalog: &BTreeMap<&str, &str>,
    path: &Path,
) -> Result<(String, String), Diagnostic> {
    const FIELDS: [&str; 8] = [
        "id",
        "source",
        "original_fasta_path",
        "canonical_format",
        "total_genome_size",
        "composition",
        "sequences",
        "fasta_artifact_id",
    ];
    validate_effective_closed_object(object, &FIELDS, "reference", path)?;
    let id = effective_non_empty_text(object, "id", path)?.to_owned();
    let source = match object.get("source").and_then(Value::as_str) {
        Some(source @ ("simulated" | "supplied")) => source,
        _ => return Err(effective_error(path, "reference.source inválido")),
    };
    let declared_total = effective_positive_u64(object, "total_genome_size", path)?;
    let composition_is_object = match object.get("composition") {
        Some(Value::Null) => false,
        Some(Value::Object(composition)) => {
            const BASES: [&str; 4] = ["A", "C", "G", "T"];
            const BASES_WITH_N: [&str; 5] = ["A", "C", "G", "T", "N"];
            if composition
                .keys()
                .any(|key| !BASES_WITH_N.contains(&key.as_str()))
            {
                return Err(effective_error(
                    path,
                    "campos desconocidos en reference.composition",
                ));
            }
            for base in BASES {
                let frequency = composition
                    .get(base)
                    .and_then(Value::as_f64)
                    .ok_or_else(|| {
                        effective_error(path, format!("reference.composition.{base} inválida"))
                    })?;
                if !(0.0..=1.0).contains(&frequency) {
                    return Err(effective_error(
                        path,
                        format!("reference.composition.{base} fuera de rango"),
                    ));
                }
            }
            let sum = BASES
                .iter()
                .map(|base| composition[*base].as_f64().expect("validated frequency"))
                .sum::<f64>();
            // `!sum.is_finite()` es equivalente a `false`: las cuatro frecuencias ya están en [0, 1].
            if !sum.is_finite() || (sum - 1.0).abs() > COMPOSITION_TOLERANCE {
                return Err(effective_error(
                    path,
                    "reference.composition no suma 1 dentro de la tolerancia",
                ));
            }
            if let Some(value) = composition.get("N") {
                let value = value
                    .as_f64()
                    .ok_or_else(|| effective_error(path, "reference.composition.N inválida"))?;
                if !value.is_finite() || !(0.0..=1.0).contains(&value) {
                    return Err(effective_error(
                        path,
                        "reference.composition.N fuera de rango",
                    ));
                }
            }
            true
        }
        _ => return Err(effective_error(path, "reference.composition inválida")),
    };
    if (source == "simulated") != composition_is_object {
        return Err(effective_error(
            path,
            "reference.composition no corresponde al origen declarado",
        ));
    }
    match (source, object.get("original_fasta_path")) {
        ("simulated", Some(Value::Null)) => {}
        ("supplied", Some(Value::String(value))) if !value.is_empty() => {}
        _ => {
            return Err(effective_error(
                path,
                "reference.original_fasta_path no corresponde al origen declarado",
            ));
        }
    }
    match (source, object.get("canonical_format")) {
        ("simulated", Some(Value::Object(format))) => {
            validate_canonical_fasta(format, path)?;
        }
        ("supplied", Some(Value::Null)) => {}
        _ => {
            return Err(effective_error(
                path,
                "reference.canonical_format no corresponde al origen declarado",
            ));
        }
    }
    let sequences = effective_array(object, "sequences", path)?;
    if sequences.is_empty() {
        return Err(effective_error(path, "reference.sequences está vacío"));
    }
    let mut sequence_ids = BTreeSet::new();
    let mut summed_length = 0_u64;
    for value in sequences {
        let sequence = value
            .as_object()
            .ok_or_else(|| effective_error(path, "una secuencia no es objeto"))?;
        const SEQUENCE_FIELDS: [&str; 7] = [
            "id",
            "class",
            "length",
            "header",
            "description",
            "alphabet_validation",
            "unknown_base_count",
        ];
        validate_effective_closed_object(
            sequence,
            &SEQUENCE_FIELDS,
            "reference.sequences[]",
            path,
        )?;
        let sequence_id = effective_non_empty_text(sequence, "id", path)?;
        if !sequence_ids.insert(sequence_id) {
            return Err(effective_error(path, "ID de secuencia repetido"));
        }
        match sequence.get("class").and_then(Value::as_str) {
            Some("chromosome" | "scaffold") => {}
            _ => return Err(effective_error(path, "clase de secuencia inválida")),
        }
        let length = effective_positive_u64(sequence, "length", path)?;
        summed_length = summed_length
            .checked_add(length)
            .ok_or_else(|| effective_error(path, "la suma de longitudes desborda u64"))?;
        let unknown = sequence
            .get("unknown_base_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| effective_error(path, "unknown_base_count inválido"))?;
        if unknown > length {
            return Err(effective_error(path, "unknown_base_count excede length"));
        }
        // Inalcanzable (`header` ausente): la lista cerrada de `validate_effective_closed_object`, unas líneas más
        // arriba, exige exactamente estos siete campos por número y por nombre, así que la clave existe siempre.
        // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
        validate_reversible_text(
            sequence
                .get("header")
                .ok_or_else(|| effective_error(path, "header ausente"))?,
            "reference.sequences[].header",
            path,
        )?;
        match sequence.get("description") {
            Some(Value::Null) => {}
            Some(value) => {
                validate_reversible_text(value, "reference.sequences[].description", path)?
            }
            // Inalcanzable (`description` ausente): lo mismo que `header`: la lista cerrada de campos la exige.
            // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
            None => return Err(effective_error(path, "description ausente")),
        }
        if sequence.get("alphabet_validation").and_then(Value::as_str)
            != Some("ACGTN-case-insensitive")
        {
            return Err(effective_error(path, "alphabet_validation inválida"));
        }
    }
    if summed_length != declared_total {
        return Err(effective_error(
            path,
            "reference.total_genome_size no coincide con la suma de secuencias",
        ));
    }
    let fasta_id = effective_non_empty_text(object, "fasta_artifact_id", path)?.to_owned();
    require_effective_artifact_kind(catalog, &fasta_id, "reference_fasta", path)?;
    Ok((id, fasta_id))
}

fn validate_effective_reduction(
    value: &Value,
    catalog: &BTreeMap<&str, &str>,
    path: &Path,
) -> Result<EffectiveReductionLinks, Diagnostic> {
    let object = value
        .as_object()
        .ok_or_else(|| effective_error(path, "una reducción no es objeto"))?;
    const FIELDS: [&str; 11] = [
        "id",
        "source_reference_id",
        "region_size_bases",
        "target",
        "selection_subseed",
        "selection_order",
        "sequences",
        "state",
        "fasta_artifact_id",
        "map_artifact_id",
        "source_fasta_artifact_id",
    ];
    validate_effective_closed_object(object, &FIELDS, "reduced_references[]", path)?;
    let id = effective_non_empty_text(object, "id", path)?.to_owned();
    let source_reference_id =
        effective_non_empty_text(object, "source_reference_id", path)?.to_owned();
    effective_positive_u64(object, "region_size_bases", path)?;
    let target = effective_object(object, "target", path)?;
    const TARGET_FIELDS: [&str; 3] = ["mode", "declared", "bases"];
    validate_effective_closed_object(target, &TARGET_FIELDS, "reduced_references[].target", path)?;
    match target.get("mode").and_then(Value::as_str) {
        Some("target_bases" | "reduction_percent") => {}
        _ => return Err(effective_error(path, "target.mode inválido")),
    }
    effective_non_empty_text(target, "declared", path)?;
    let target_bases = effective_positive_u64(target, "bases", path)?;
    validate_lower_hex_64(
        effective_non_empty_text(object, "selection_subseed", path)?,
        "selection_subseed",
        path,
    )?;
    let selection_order = effective_array(object, "selection_order", path)?;
    if selection_order.is_empty()
        || selection_order
            .iter()
            .any(|value| value.as_u64().is_none_or(|value| value == 0))
    {
        return Err(effective_error(path, "selection_order inválido"));
    }
    validate_effective_derived_sequences(object, target_bases, path)?;
    if object.get("state").and_then(Value::as_str) != Some("complete") {
        return Err(effective_error(
            path,
            "estado de reducción efectiva inválido",
        ));
    }
    let fasta_artifact_id = effective_non_empty_text(object, "fasta_artifact_id", path)?.to_owned();
    let map_artifact_id = effective_non_empty_text(object, "map_artifact_id", path)?.to_owned();
    let source_fasta_artifact_id =
        effective_non_empty_text(object, "source_fasta_artifact_id", path)?.to_owned();
    require_effective_artifact_kind(catalog, &fasta_artifact_id, "reference_fasta", path)?;
    require_effective_artifact_kind(catalog, &map_artifact_id, "reference_reduction_map", path)?;
    require_effective_artifact_kind(catalog, &source_fasta_artifact_id, "reference_fasta", path)?;
    Ok(EffectiveReductionLinks {
        id,
        source_reference_id,
        fasta_artifact_id,
        map_artifact_id,
        source_fasta_artifact_id,
    })
}

fn validate_effective_derived_sequences(
    reduction: &serde_json::Map<String, Value>,
    target_bases: u64,
    path: &Path,
) -> Result<(), Diagnostic> {
    const FIELDS: [&str; 7] = [
        "id",
        "class",
        "length",
        "header",
        "description",
        "alphabet_validation",
        "n_count",
    ];
    let sequences = effective_array(reduction, "sequences", path)?;
    if sequences.is_empty() {
        return Err(effective_error(path, "catálogo derivado vacío"));
    }
    let mut ids = BTreeSet::new();
    let mut total = 0_u64;
    for value in sequences {
        let sequence = value
            .as_object()
            .ok_or_else(|| effective_error(path, "una secuencia derivada no es objeto"))?;
        validate_effective_closed_object(
            sequence,
            &FIELDS,
            "reduced_references[].sequences[]",
            path,
        )?;
        let id = effective_non_empty_text(sequence, "id", path)?;
        if !ids.insert(id) {
            return Err(effective_error(path, "ID de secuencia derivada repetido"));
        }
        match sequence.get("class").and_then(Value::as_str) {
            Some("chromosome" | "scaffold") => {}
            _ => {
                return Err(effective_error(
                    path,
                    "clase de secuencia derivada inválida",
                ));
            }
        }
        let length = effective_positive_u64(sequence, "length", path)?;
        total = total
            .checked_add(length)
            .ok_or_else(|| effective_error(path, "la longitud derivada desborda u64"))?;
        let n_count = sequence
            .get("n_count")
            .and_then(Value::as_u64)
            .ok_or_else(|| effective_error(path, "n_count derivado inválido"))?;
        if n_count > length {
            return Err(effective_error(path, "n_count derivado excede length"));
        }
        // Inalcanzable (`header` derivado ausente): la lista cerrada de `validate_effective_closed_object` exige
        // exactamente estos siete campos.
        // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
        validate_reversible_text(
            sequence
                .get("header")
                .ok_or_else(|| effective_error(path, "header derivado ausente"))?,
            "reduced_references[].sequences[].header",
            path,
        )?;
        match sequence.get("description") {
            Some(Value::Null) => {}
            Some(value) => validate_reversible_text(
                value,
                "reduced_references[].sequences[].description",
                path,
            )?,
            // Inalcanzable (`description` derivada ausente): lo mismo que `header`.
            // Intento ejecutado: `unreachable_effective_guards_are_shadowed_by_other_checks`.
            None => return Err(effective_error(path, "description derivada ausente")),
        }
        if sequence.get("alphabet_validation").and_then(Value::as_str)
            != Some("ACGTN-case-insensitive")
        {
            return Err(effective_error(
                path,
                "alphabet_validation derivada inválida",
            ));
        }
    }
    if total != target_bases {
        return Err(effective_error(
            path,
            "la suma del catálogo derivado no coincide con target.bases",
        ));
    }
    Ok(())
}

fn validate_effective_closed_object(
    object: &serde_json::Map<String, Value>,
    fields: &[&str],
    context: &str,
    path: &Path,
) -> Result<(), Diagnostic> {
    if object.len() != fields.len() || object.keys().any(|key| !fields.contains(&key.as_str())) {
        return Err(effective_error(
            path,
            format!("campos ausentes o desconocidos en {context}"),
        ));
    }
    Ok(())
}

fn effective_object<'a>(
    object: &'a serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<&'a serde_json::Map<String, Value>, Diagnostic> {
    object
        .get(field)
        .and_then(Value::as_object)
        .ok_or_else(|| effective_error(path, format!("{field} no es objeto")))
}

fn effective_array<'a>(
    object: &'a serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<&'a [Value], Diagnostic> {
    object
        .get(field)
        .and_then(Value::as_array)
        .map(Vec::as_slice)
        .ok_or_else(|| effective_error(path, format!("{field} no es lista")))
}

fn effective_non_empty_text<'a>(
    object: &'a serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<&'a str, Diagnostic> {
    object
        .get(field)
        .and_then(Value::as_str)
        .filter(|value| !value.is_empty())
        .ok_or_else(|| effective_error(path, format!("{field} falta o está vacío")))
}

fn effective_positive_u64(
    object: &serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<u64, Diagnostic> {
    object
        .get(field)
        .and_then(Value::as_u64)
        .filter(|value| *value > 0)
        .ok_or_else(|| effective_error(path, format!("{field} inválido")))
}

fn effective_nonnegative_u64(
    object: &serde_json::Map<String, Value>,
    field: &str,
    path: &Path,
) -> Result<u64, Diagnostic> {
    object
        .get(field)
        .and_then(Value::as_u64)
        .ok_or_else(|| effective_error(path, format!("{field} inválido")))
}

fn reference_json(
    config: &EffectiveConfig,
    output: ReferenceOutput<'_>,
    composition: Option<Value>,
) -> Value {
    json!({
        "id": config.reference_id(),
        "source": match config.reference_source() {
            crate::application::EffectiveReferenceSource::Simulated => "simulated",
            crate::application::EffectiveReferenceSource::Supplied { .. } => "supplied",
        },
        "original_fasta_path": match config.reference_source() {
            crate::application::EffectiveReferenceSource::Simulated => Value::Null,
            crate::application::EffectiveReferenceSource::Supplied { original_path } => {
                Value::String(original_path.to_string_lossy().into_owned())
            },
        },
        "canonical_format": match config.reference_source() {
            crate::application::EffectiveReferenceSource::Simulated => canonical_fasta_json(),
            crate::application::EffectiveReferenceSource::Supplied { .. } => Value::Null,
        },
        "total_genome_size": config.total_genome_size(),
        "composition": composition,
        "sequences": output.reference.sequences().iter().map(|sequence| json!({
            "id": sequence.id().as_str(),
            "class": sequence_class(sequence.class()),
            "length": sequence.length(),
            "header": reversible_bytes_json(sequence.header().raw_bytes()),
            "description": reversible_description_json(sequence.header().description()),
            "alphabet_validation": alphabet_validation(sequence.alphabet_validation()),
            "unknown_base_count": sequence.unknown_base_count(),
        })).collect::<Vec<_>>(),
        "fasta_artifact_id": output.fasta.id,
    })
}

/// Lista de los cambios que la inserción aplicó, en el orden del plan.
fn insertion_changes_json(config: &EffectiveConfig) -> Result<Value, Diagnostic> {
    let plan = config.tract_insertion().ok_or_else(|| {
        Diagnostic::internal_invariant("results", "inserted_reference")
            .with("detail", "se publica una inserción sin plan de inserción")
    })?;
    Ok(Value::Array(
        plan.points()
            .iter()
            .map(|point| {
                json!({
                    "locus_id": point.locus_id(),
                    "sequence_id": point.sequence_id(),
                    "insert_after": point.insert_after(),
                    "inserted_bases": point.bases().len(),
                })
            })
            .collect(),
    ))
}

/// Sección `inserted_reference` de la configuración efectiva v6 (DTC-098): la
/// referencia **final**, sobre la que se simula, con su catálogo, los cambios
/// que la distinguen de la suministrada y sus artefactos.
pub fn inserted_reference_json(
    config: &EffectiveConfig,
    reference: &Reference,
    fasta: &ArtifactRecord,
    map: &ArtifactRecord,
    source_fasta: &ArtifactRecord,
) -> Result<Value, Diagnostic> {
    Ok(json!({
        "id": config.simulation_reference_id(),
        "source_reference_id": config.reference_id(),
        "sequences": reference.sequences().iter().map(|sequence| json!({
            "id": sequence.id().as_str(),
            "class": sequence_class(sequence.class()),
            "length": sequence.length(),
            "header": reversible_bytes_json(sequence.header().raw_bytes()),
            "description": reversible_description_json(sequence.header().description()),
            "alphabet_validation": alphabet_validation(sequence.alphabet_validation()),
            "n_count": sequence.unknown_base_count(),
        })).collect::<Vec<_>>(),
        "insertions": insertion_changes_json(config)?,
        "fasta_artifact_id": fasta.id,
        "map_artifact_id": map.id,
        "source_fasta_artifact_id": source_fasta.id,
    }))
}

/// Sección `reference_insertion` del manifiesto general v6 (DTC-098, REQ-MAN-07):
/// la referencia final, la de origen, los artefactos y los cambios aplicados.
pub fn manifest_insertion_json(
    config: &EffectiveConfig,
    state: UnitState,
    fasta: &ArtifactRecord,
    map: &ArtifactRecord,
    source_fasta: &ArtifactRecord,
) -> Result<Value, Diagnostic> {
    Ok(json!({
        "id": config.simulation_reference_id(),
        "source_reference_id": config.reference_id(),
        "state": state.as_str(),
        "fasta_artifact_id": fasta.id,
        "map_artifact_id": map.id,
        "source_fasta_artifact_id": source_fasta.id,
        "map_document_kind": crate::reference_tract_insertion::COORDINATE_MAP_DOCUMENT_KIND,
        "map_schema_version": crate::reference_tract_insertion::COORDINATE_MAP_SCHEMA_VERSION,
        "insertions": insertion_changes_json(config)?,
    }))
}

fn canonical_fasta_json() -> Value {
    json!({
        "version": CANONICAL_FASTA_VERSION,
        "line_base_count": CANONICAL_LINE_BASE_COUNT,
        "line_ending": "LF",
        "base_case": "uppercase",
    })
}

fn validate_canonical_fasta(
    object: &serde_json::Map<String, Value>,
    path: &Path,
) -> Result<(), Diagnostic> {
    const FIELDS: [&str; 4] = ["version", "line_base_count", "line_ending", "base_case"];
    validate_effective_closed_object(object, &FIELDS, "reference.canonical_format", path)?;
    if object.get("version").and_then(Value::as_str) != Some(CANONICAL_FASTA_VERSION)
        || object.get("line_base_count").and_then(Value::as_u64)
            != Some(CANONICAL_LINE_BASE_COUNT as u64)
        || object.get("line_ending").and_then(Value::as_str) != Some("LF")
        || object.get("base_case").and_then(Value::as_str) != Some("uppercase")
    {
        return Err(effective_error(path, "reference.canonical_format inválido"));
    }
    Ok(())
}

fn reversible_bytes_json(bytes: &[u8]) -> Value {
    match std::str::from_utf8(bytes) {
        Ok(text) => json!({"encoding": "utf-8", "value": text}),
        Err(_) => json!({"encoding": "bytes-hex", "value": encode_hex(bytes)}),
    }
}

fn reversible_description_json(description: Option<&ReversibleText>) -> Value {
    description.map_or(
        Value::Null,
        |text| json!({"encoding": text.encoding(), "value": text.encoded()}),
    )
}

fn validate_reversible_text(value: &Value, field: &str, path: &Path) -> Result<(), Diagnostic> {
    let object = value
        .as_object()
        .ok_or_else(|| effective_error(path, format!("{field} no es objeto")))?;
    const FIELDS: [&str; 2] = ["encoding", "value"];
    validate_effective_closed_object(object, &FIELDS, field, path)?;
    let encoded = object
        .get("value")
        .and_then(Value::as_str)
        .ok_or_else(|| effective_error(path, format!("{field}.value inválido")))?;
    if encoded.is_empty() {
        return Err(effective_error(path, format!("{field}.value está vacío")));
    }
    match object.get("encoding").and_then(Value::as_str) {
        Some("utf-8") => Ok(()),
        Some("bytes-hex")
            if encoded.len() % 2 == 0
                && encoded
                    .bytes()
                    .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte)) =>
        {
            Ok(())
        }
        _ => Err(effective_error(path, format!("{field}.encoding inválido"))),
    }
}

fn alphabet_validation(validation: AlphabetValidation) -> &'static str {
    match validation {
        AlphabetValidation::AcgtnCaseInsensitive => "ACGTN-case-insensitive",
    }
}

fn encode_hex(bytes: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut output = String::with_capacity(bytes.len() * 2);
    for byte in bytes {
        output.push(char::from(HEX[usize::from(byte >> 4)]));
        output.push(char::from(HEX[usize::from(byte & 0x0f)]));
    }
    output
}

fn manifest_reference_json(output: &ManifestReferenceLink) -> Value {
    json!({
        "id": output.id,
        "fasta_artifact_id": output.fasta_artifact_id,
    })
}

fn manifest_reduction_json(output: &ManifestReductionLink) -> Value {
    json!({
        "id": output.id,
        "source_reference_id": output.source_reference_id,
        "eligible_bases": output.eligible_bases,
        "region_size_bases": output.region_size_bases,
        "target": {
            "mode": output.target_mode,
            "declared": output.target_declared,
            "bases": output.target_bases,
        },
        "root_seed": output.root_seed,
        "selection_subseed": output.selection_subseed,
        "selection_order": output.selection_order,
        "state": output.state.as_str(),
        "fasta_artifact_id": output.fasta_artifact_id,
        "map_artifact_id": output.map_artifact_id,
        "source_fasta_artifact_id": output.source_fasta_artifact_id,
        "map_document_kind": output.map_document_kind,
        "map_schema_version": output.map_schema_version,
    })
}

fn reduction_json(output: &ReducedReferenceOutput<'_>) -> Value {
    json!({
        "id": output.effective.id(),
        "source_reference_id": output.effective.source_reference_id(),
        "region_size_bases": output.effective.region_size_bases(),
        "target": {
            "mode": output.effective.target().mode(),
            "declared": output.effective.target().declared_value(),
            "bases": output.effective.target_bases(),
        },
        "selection_subseed": output.effective.selection_subseed().to_hex(),
        "selection_order": output.plan.segments().iter().map(|segment| segment.selection_order()).collect::<Vec<_>>(),
        "sequences": output.reference.sequences().iter().map(|sequence| json!({
            "id": sequence.id().as_str(),
            "class": sequence_class(sequence.class()),
            "length": sequence.length(),
            "header": reversible_bytes_json(sequence.header().raw_bytes()),
            "description": reversible_description_json(sequence.header().description()),
            "alphabet_validation": alphabet_validation(sequence.alphabet_validation()),
            "n_count": sequence.unknown_base_count(),
        })).collect::<Vec<_>>(),
        "state": output.state.as_str(),
        "fasta_artifact_id": output.fasta.id,
        "map_artifact_id": output.map.id,
        "source_fasta_artifact_id": output.source_fasta.id,
    })
}

fn output_categories(manifest: &GeneralManifest<'_>) -> Value {
    let requested = manifest
        .reduced_references
        .iter()
        .flat_map(|reduction| {
            [
                reduction.fasta_artifact_id.as_deref(),
                reduction.map_artifact_id.as_deref(),
            ]
        })
        .flatten()
        .chain(manifest.vcf_outputs.iter().flat_map(|output| {
            std::iter::once(output.vcf_artifact_id.as_str())
                .chain(output.index_artifact_id.as_deref())
        }))
        .collect::<BTreeSet<_>>();
    let minimum = manifest
        .artifacts
        .iter()
        .filter(|artifact| !requested.contains(artifact.id.as_str()))
        .map(|artifact| artifact.id.as_str())
        .collect::<Vec<_>>();
    json!({
        "minimum": minimum,
        "defaulted": [],
        "requested": requested,
        "disabled": [],
    })
}

fn validate_reference_output(
    config: &EffectiveConfig,
    output: ReferenceOutput<'_>,
) -> Result<(), Diagnostic> {
    if output.reference.authoritative_resource().is_none()
        || output
            .reference
            .authoritative_resource()
            .and_then(Path::to_str)
            != Some(&output.fasta.path)
    {
        return Err(Diagnostic::internal_invariant(
            "results",
            "reference artifact is not the authoritative resource",
        ));
    }
    let origin_matches = match (config.reference_source(), output.reference.origin()) {
        (EffectiveReferenceSource::Simulated, ReferenceOrigin::Generated) => true,
        (
            EffectiveReferenceSource::Supplied { original_path },
            ReferenceOrigin::Supplied {
                original_path: observed,
            },
        ) => original_path == observed,
        // **Aviso para el paso que conecte la inserción de tractos.** El origen
        // `ReferenceOrigin::TractInsertion` caerá aquí y la comparación dirá que
        // no coincide, porque la fuente efectiva sigue siendo la suministrada
        // mientras la referencia publicada ya es la derivada. Hoy no hay error
        // porque ningún camino produce todavía esa referencia; en cuanto lo
        // haya, esta rama necesita su propio caso y la fuente efectiva necesita
        // saber que la referencia se derivó.
        _ => false,
    };
    if !origin_matches
        || output.reference.id().as_str() != config.reference_id()
        || output.reference.total_length() != config.total_genome_size()
        || output.reference.sequences().len() != config.sequences().len()
        || output
            .reference
            .sequences()
            .iter()
            .zip(config.sequences())
            .any(|(observed, expected)| {
                observed.id().as_str() != expected.id()
                    || observed.class() != expected.class()
                    || observed.length() != expected.length()
            })
    {
        return Err(Diagnostic::internal_invariant(
            "results",
            "reference domain does not match effective configuration",
        ));
    }
    Ok(())
}

fn sequence_class(class: SequenceClass) -> &'static str {
    match class {
        SequenceClass::Chromosome => "chromosome",
        SequenceClass::Scaffold => "scaffold",
    }
}

pub(crate) fn validate_relative_link(path: &str) -> Result<(), Diagnostic> {
    let candidate = Path::new(path);
    if path.is_empty()
        || path == "INCOMPLETE"
        || candidate.is_absolute()
        || path.contains("//")
        || path.contains('\\')
        || path.ends_with('/')
        || path.bytes().any(|byte| byte <= b'\x1f' || byte == b'\x7f')
        || path
            .split('/')
            .any(|component| matches!(component, "." | ".."))
        || candidate
            .components()
            .any(|component| !matches!(component, Component::Normal(_)))
    {
        return Err(manifest_error(
            Path::new("manifest.json"),
            format!("la ruta de artefacto no es canónica: {path:?}"),
        ));
    }
    Ok(())
}

fn effective_schema_version(path: &Path, bytes: &[u8]) -> Result<&'static str, Diagnostic> {
    let document: Value = serde_json::from_slice(bytes)
        .map_err(|error| effective_error(path, format!("JSON no legible: {error}")))?;
    let object = document
        .as_object()
        .ok_or_else(|| effective_error(path, "la raíz no es un objeto"))?;
    match object.get("schema_version").and_then(Value::as_str) {
        Some(EFFECTIVE_CONFIG_SCHEMA_VERSION) => Ok(EFFECTIVE_CONFIG_SCHEMA_VERSION),
        Some(EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS) => {
            Ok(EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS)
        }
        observed => Err(effective_error_for_schema(
            path,
            "effective-config-v4.schema.json",
            format!(
                "versión de configuración efectiva no admitida: {:?}; se admiten \"{}\" y \"{}\"",
                observed,
                EFFECTIVE_CONFIG_SCHEMA_VERSION,
                EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS
            ),
        )),
    }
}

/// Nombre del esquema que le corresponde a una versión declarada.
///
/// Sale del propio tipo que decide qué versión se publica, de modo que el nombre
/// no pueda desviarse de la versión emitida.
fn effective_schema_file_for(version: Option<&str>) -> &'static str {
    if version == Some(EFFECTIVE_CONFIG_SCHEMA_VERSION_WITH_REPEATS) {
        DeclaredDocumentVersion::V4.effective_config_schema_file()
    } else {
        DeclaredDocumentVersion::V2.effective_config_schema_file()
    }
}

fn retag_format_schema(error: Diagnostic, schema: &'static str) -> Diagnostic {
    if error.code() != "GPS-FMT-006" {
        return error;
    }
    let context = error.context();
    Diagnostic::format(
        "GPS-FMT-006",
        "Un documento JSON producido no satisface su esquema publicado.",
    )
    .with(
        "path",
        context
            .get("path")
            .cloned()
            .unwrap_or_else(|| "documento JSON".to_owned()),
    )
    .with("schema", schema)
    .with(
        "detail",
        context
            .get("detail")
            .cloned()
            .unwrap_or_else(|| "documento inválido".to_owned()),
    )
}

/// Envoltorio puro sobre [`manifest_error_for_schema`]. Lleva
/// `#[track_caller]` para que el barrido de guardas ([`crate::guard_trace`])
/// anote el punto de rechazo real y no esta línea.
#[track_caller]
fn manifest_error(path: &Path, detail: impl Into<String>) -> Diagnostic {
    manifest_error_for_schema(path, "manifest-general-v4.schema.json", detail)
}

/// Las dos versiones que un manifiesto general de este recorrido puede
/// declarar: la de siempre y la que añade las repeticiones en tándem.
#[must_use]
pub fn is_supported_general_manifest_version(version: Option<&str>) -> bool {
    matches!(
        version,
        Some(GENERAL_MANIFEST_SCHEMA_VERSION) | Some(GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS)
    )
}

/// El esquema que hay que citar en un diagnóstico, según lo que el documento
/// declare. Denunciar siempre el de la versión 4 mandaba a mirar un fichero
/// que no era el suyo.
fn general_manifest_schema_file_for(version: Option<&str>) -> &'static str {
    if version == Some(GENERAL_MANIFEST_SCHEMA_VERSION_WITH_REPEATS) {
        "manifest-general-v6.schema.json"
    } else {
        "manifest-general-v4.schema.json"
    }
}

/// Constructora de los rechazos del **manifiesto general**, el documento que
/// resume la ejecución entera.
///
/// La anotación `#[track_caller]` y la llamada a `record` son el barrido de
/// guardas descrito en [`crate::guard_trace`]: apagado no cuesta nada, y
/// encendido anota **desde qué línea** se rechazó, no esta.
#[track_caller]
fn manifest_error_for_schema(
    path: &Path,
    schema: &'static str,
    detail: impl Into<String>,
) -> Diagnostic {
    crate::guard_trace::record();
    manifest_diagnostic(path, schema, detail)
}

/// El diagnóstico de un rechazo del manifiesto general, **sin anotar nada**.
///
/// Lo construyen [`manifest_error_for_schema`], que sí anota el punto de
/// rechazo, y los envoltorios que reciben un motivo ya anotado por
/// [`reason`]: ahí el rechazo nació en otra línea, y anotar también la del
/// envoltorio contaría como punto de rechazo una línea que no decide nada.
fn manifest_diagnostic(path: &Path, schema: &'static str, detail: impl Into<String>) -> Diagnostic {
    Diagnostic::format(
        "GPS-FMT-006",
        "Un documento JSON producido no satisface su esquema publicado.",
    )
    .with("path", path.display().to_string())
    .with("schema", schema)
    .with("detail", detail.into())
}

/// Envoltorio puro sobre [`effective_error_for_schema`]. Lleva
/// `#[track_caller]` para que el barrido de guardas ([`crate::guard_trace`])
/// anote el punto de rechazo real y no esta línea.
#[track_caller]
fn effective_error(path: &Path, detail: impl Into<String>) -> Diagnostic {
    effective_error_for_schema(path, "effective-config-v4.schema.json", detail)
}

/// La anotación `#[track_caller]` y la llamada a `record` son el barrido de
/// guardas descrito en [`crate::guard_trace`]: apagado no cuesta nada, y
/// encendido anota **desde qué línea** se rechazó, no esta.
#[track_caller]
fn effective_error_for_schema(
    path: &Path,
    schema: &'static str,
    detail: impl Into<String>,
) -> Diagnostic {
    crate::guard_trace::record();
    effective_diagnostic(path, schema, detail)
}

/// El diagnóstico de un rechazo de la configuración efectiva, **sin anotar nada**.
///
/// Lo construyen [`effective_error_for_schema`], que sí anota el punto de
/// rechazo, y los envoltorios que reciben un motivo ya anotado por
/// [`reason`]: ahí el rechazo nació en otra línea, y anotar también la del
/// envoltorio contaría como punto de rechazo una línea que no decide nada.
fn effective_diagnostic(
    path: &Path,
    schema: &'static str,
    detail: impl Into<String>,
) -> Diagnostic {
    Diagnostic::format(
        "GPS-FMT-006",
        "Un documento JSON producido no satisface su esquema publicado.",
    )
    .with("path", path.display().to_string())
    .with("schema", schema)
    .with("detail", detail.into())
}

/// El motivo de un rechazo que viaja como **texto** hasta que un envoltorio lo
/// convierte en diagnóstico.
///
/// Los validadores de este módulo que devuelven `Result<_, &'static str>` o
/// `Result<_, String>` no construyen un [`Diagnostic`]: lo hace quien los llama,
/// con **una sola** llamada a [`manifest_error`] o [`effective_error`] que
/// recoge todos sus rechazos. Para la puerta de cobertura de guardas
/// ([`crate::guard_trace`]) eran entonces un único punto de rechazo, y bastaba
/// con que se disparase uno para dar por ejercitados los demás.
///
/// Cada rechazo de texto se escribe ahora `Err(reason("..."))`. `#[track_caller]`
/// hace que se anote **la línea del rechazo**, no esta; el texto no cambia ni
/// un byte. Hay que llamarla **solo en la rama que rechaza**: por eso se usa
/// `ok_or_else(|| reason(..))` y no `ok_or(reason(..))`, que anotaría siempre.
#[track_caller]
fn reason<T>(detail: T) -> T {
    crate::guard_trace::record();
    detail
}

/// [`manifest_error`] para un motivo que ya anotó [`reason`].
fn manifest_error_from_reason(path: &Path, detail: &str) -> Diagnostic {
    manifest_diagnostic(path, "manifest-general-v4.schema.json", detail)
}

/// [`effective_error`] para un motivo que ya anotó [`reason`].
fn effective_error_from_reason(path: &Path, detail: &str) -> Diagnostic {
    effective_diagnostic(path, "effective-config-v4.schema.json", detail)
}

fn json_error(error: serde_json::Error) -> Diagnostic {
    Diagnostic::internal_invariant("results", format!("JSON serialization failed: {error}"))
}

/// Constructora del rechazo `GPS-IO-002`: un artefacto publicado no tiene el
/// tamaño o el SHA-256 que su registro declara. Devuelve el diagnóstico base y
/// el llamante le añade el contexto que le toca. Lleva `#[track_caller]` para
/// que la puerta de guardas anote el rechazo real y no esta línea.
#[track_caller]
fn artifact_identity_error() -> Diagnostic {
    crate::guard_trace::record();
    Diagnostic::io(
        "GPS-IO-002",
        "El tamaño o SHA-256 de un artefacto no coincide con el valor esperado.",
    )
}

fn io_error(path: &Path, operation: &str, error: std::io::Error) -> Diagnostic {
    Diagnostic::io("GPS-IO-001", "Una operación de lectura o escritura falló.")
        .with("path", path.display().to_string())
        .with("operation", operation)
        .with("detail", error.to_string())
}

#[cfg(test)]
mod direct_event_provenance_tests {
    //! El juez de la procedencia de los alelos `direct_event`
    //! ([`super::validate_direct_event_provenance`]) sobre un paquete mínimo
    //! escrito aquí: una fila `direct_event` en la tabla de alelos, el cambio
    //! de base de la efectiva y la copia de la verdad. Cada caso altera una
    //! sola cosa y exige el motivo.

    use std::path::{Path, PathBuf};

    use serde_json::{Value, json};

    const LOCUS: &str = "SSR-1-801-820-CA";

    fn package(label: &str, provenance: &str, source: &str, truth_line: Option<&str>) -> PathBuf {
        let root = std::env::temp_dir().join(format!(
            "gps-direct-provenance-{label}-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(root.join("outputs")).expect("directorio");
        std::fs::write(
            root.join(super::REPEAT_ALLELES_TSV_PATH),
            format!(
                "cabecera\n{LOCUS}\t1\tCACACACACCCACACACACA\tdirect_event\t.\t.\t1\t0.25\t0\t0\t0\t0\t0\te-same\n"
            ),
        )
        .expect("tabla");
        let record = json!({
            "record_type": "haplotype_copy",
            "identity": {"individual_id": "P1-1", "sequence_id": "chr1", "copy_index": 0},
            "current_pieces": [{
                "kind": "repeat_allele",
                "locus_id": LOCUS,
                "provenance": {"kind": provenance, "source": {"kind": provenance, "source_id": source}},
            }],
            "history": [{
                "kind": "repeat_allele",
                "event_id": source,
                "locus_id": LOCUS,
                "provenance": {"kind": provenance, "source": {"kind": provenance, "source_id": source}},
            }],
        });
        std::fs::write(
            root.join("outputs/truth.jsonl"),
            truth_line.map_or_else(|| format!("{record}\n"), |line| format!("{line}\n")),
        )
        .expect("verdad");
        root
    }

    fn effective(event_id: &str) -> serde_json::Map<String, Value> {
        let Value::Object(map) = json!({"direct_events": [{
            "kind": "snp", "event_id": event_id, "individual_id": "P1-1",
            "contig": "chr1", "phase": 0, "position_1based": 810,
        }]}) else {
            unreachable!("objeto literal");
        };
        map
    }

    fn verdict(root: &Path, event_id: &str) -> String {
        super::validate_direct_event_provenance(root, &effective(event_id), Path::new("efectiva"))
            .map_or_else(
                |error| {
                    error
                        .render_human()
                        .split("detail=\"")
                        .nth(1)
                        .and_then(|rest| rest.split('"').next())
                        .unwrap_or_default()
                        .to_owned()
                },
                |()| "aceptado".to_owned(),
            )
    }

    /// Control: `explicit` con el evento como fuente se acepta. Con la
    /// procedencia del azar del locus, la copia contada en la fila
    /// `direct_event` se rechaza; también si la fila nombra un evento que la
    /// efectiva no tiene, y si la verdad no se puede leer.
    #[test]
    fn a_copy_counted_in_a_direct_event_row_must_carry_explicit_provenance() {
        let good = package("good", "explicit", "e-same", None);
        assert_eq!(verdict(&good, "e-same"), "aceptado");
        let random = package("random", "random", LOCUS, None);
        assert_eq!(
            verdict(&random, "e-same"),
            format!(
                "{LOCUS}: la copia 0 de P1-1, contada en la fila direct_event de e-same, no \
                 atribuye en la verdad su alelo al evento escrito a mano (procedencia explicit \
                 con ese evento como fuente)"
            )
        );
        assert_eq!(
            verdict(&good, "otro"),
            format!(
                "{LOCUS}: el alelo direct_event nombra e-same, que no es un cambio de base \
                 escrito a mano de la efectiva"
            )
        );
        let broken = package("broken", "explicit", "e-same", Some("no es JSON"));
        assert!(
            verdict(&broken, "e-same").starts_with("verdad no legible"),
            "{}",
            verdict(&broken, "e-same")
        );
        for root in [good, random, broken] {
            let _ = std::fs::remove_dir_all(root);
        }
    }
}
