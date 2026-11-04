//! Materialización final y resumen de frecuencias de fundadores F2.3.5.
//!
//! El estado canónico continúa siendo la cadena de segmentos de cada copia. La
//! materialización de bases se usa aquí únicamente como comprobación temporal
//! solicitada por F2.3.5 y se libera inmediatamente; nunca sustituye a
//! segmentos, matriz o fase como fuente de verdad. Las frecuencias realizadas
//! se calculan después de integrar los cambios directos, sin modificar las
//! copias sorteadas.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use serde_json::{Value, json};

use crate::application::{EffectiveConfig, EffectiveInitialGenotypeModel};
use crate::coordinates::BasePosition;
use crate::haplotype::Individual;
use crate::identity::{IndividualId, PopulationId, SequenceId};
use crate::initial_genotypes::{assign_initial_phases, sample_initial_genotypes};
use crate::initial_individual_integration::{
    ExplicitSnpConstraint, IncompatibleGenotypeAuthorization, InitialIndividualIntegrationError,
    InitialIndividualIntegrationRequest, integrate_initial_individual,
};
use crate::materialization::{
    GenotypeQueryError, MaterializationError, materialize_copy, observed_reference_span,
    observed_snp_allele,
};
use crate::population_snvs::{
    PreparedPopulationSnv, PreparedPopulationSnvs, allele_over_span, canonical_row_order,
};
use crate::reference::Reference;
use crate::repeat_genotypes::{RepeatAlleleDraw, apply_repeat_alleles};
use crate::segments::{CanonicalBase, CurrentIndelPiece};
use crate::small_event_composition::DeclaredSmallEvent;

/// Fundador final. Sus copias se conservan únicamente como segmentos compactos
/// en el individuo; F2.3.5 comprueba la materialización antes de publicar este
/// estado, sin retener los bytes reconstruidos.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MaterializedInitialIndividual {
    population_id: PopulationId,
    individual: Individual,
    explicit_snp_constraints: Vec<ExplicitSnpConstraint>,
}

impl MaterializedInitialIndividual {
    #[must_use]
    pub const fn population_id(&self) -> &PopulationId {
        &self.population_id
    }

    #[must_use]
    pub const fn individual(&self) -> &Individual {
        &self.individual
    }

    #[must_use]
    pub fn explicit_snp_constraints(&self) -> &[ExplicitSnpConstraint] {
        &self.explicit_snp_constraints
    }
}

/// Resultado completo de F2.3.5. El resumen conserva matriz, modelo, objetivos
/// y realizaciones; las frecuencias nunca retroalimentan el muestreo.
#[derive(Clone, Debug, PartialEq)]
pub struct InitialIndividualsMaterialization {
    individuals: Vec<MaterializedInitialIndividual>,
    statistics: Value,
    repeat_draws: Vec<RepeatAlleleDraw>,
}

impl InitialIndividualsMaterialization {
    #[must_use]
    pub fn individuals(&self) -> &[MaterializedInitialIndividual] {
        &self.individuals
    }

    /// Documento estable que entra en configuración efectiva y manifiesto.
    #[must_use]
    pub const fn statistics(&self) -> &Value {
        &self.statistics
    }

    /// Identificadores de los loci que **han llegado a alguna copia**.
    ///
    /// No es lo mismo que los loci declarados: un locus cuyo único alelo es el
    /// de la referencia no aplica nada, y por eso no aparece aquí. Es lo que
    /// permite que la verdad de ese escenario siga siendo byte a byte la de
    /// antes, cabecera incluida.
    #[must_use]
    pub fn applied_repeat_locus_ids(&self) -> BTreeSet<&str> {
        self.individuals
            .iter()
            .flat_map(|individual| individual.individual.sequences())
            .flat_map(crate::haplotype::SequenceGenotype::copies)
            .flat_map(|copy| copy.segments().current_modifications())
            .filter_map(|piece| match piece {
                CurrentIndelPiece::RepeatAllele(allele) => Some(allele.locus_id().as_str()),
                CurrentIndelPiece::Source(_) | CurrentIndelPiece::Inserted(_) => None,
            })
            .collect()
    }

    /// Lo que le tocó a cada copia en cada locus de repetición.
    ///
    /// Se conserva porque la **frecuencia realizada** que el manifiesto publica
    /// es el recuento de esta lista, no la frecuencia declarada: si se copiara
    /// la declarada, un corpus pequeño no lo delataría nunca.
    #[must_use]
    pub fn repeat_draws(&self) -> &[RepeatAlleleDraw] {
        &self.repeat_draws
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum InitialIndividualsMaterializationError {
    Integration(InitialIndividualIntegrationError),
    Materialization(MaterializationError),
    Genotype(GenotypeQueryError),
    MissingSequence {
        individual_id: IndividualId,
        sequence_id: SequenceId,
    },
    MissingReferenceSequence {
        sequence_id: SequenceId,
    },
    InvalidBase {
        contig: SequenceId,
        position_1based: u64,
    },
    InvalidStatistics,
    Sampling(String),
    /// Rechazo de un locus de repetición, **con su diagnóstico entero**.
    ///
    /// No se aplana a texto: aplanarlo metía un diagnóstico renderizado dentro
    /// del campo de detalle de otro, y lo que el usuario acababa leyendo eran
    /// comillas escapadas tres veces alrededor de un nombre de variante de
    /// Rust. Es además el mensaje más probable de esta funcionalidad.
    Repeat(crate::diagnostics::Diagnostic),
}

impl fmt::Display for InitialIndividualsMaterializationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{self:?}")
    }
}

impl std::error::Error for InitialIndividualsMaterializationError {}

/// Integra todos los fundadores, comprueba temporalmente la materialización de
/// cada copia y calcula sus estadísticas desde el estado final. El orden es
/// población e individuo por identidad, por lo que añadir o reordenar entidades
/// no cambia las existentes.
pub fn materialize_initial_individuals(
    config: &EffectiveConfig,
    reference: &Reference,
    matrix: &PreparedPopulationSnvs,
    authorization: IncompatibleGenotypeAuthorization,
    direct_events: impl Fn(
        &IndividualId,
    )
        -> Result<Vec<DeclaredSmallEvent>, InitialIndividualsMaterializationError>,
) -> Result<InitialIndividualsMaterialization, InitialIndividualsMaterializationError> {
    let compositions = sample_initial_genotypes(config, reference, matrix)
        .map_err(|error| InitialIndividualsMaterializationError::Sampling(error.to_string()))?;
    let phased = assign_initial_phases(config.reproducibility().root_seed(), &compositions)
        .map_err(|error| InitialIndividualsMaterializationError::Sampling(error.to_string()))?;

    let mut populations = config.initial_populations().iter().collect::<Vec<_>>();
    populations.sort_by(|left, right| left.population_id().cmp(right.population_id()));
    let mut individuals = Vec::new();
    let mut repeat_draws = Vec::new();
    for population in populations {
        let mut ids = population.individual_ids().iter().collect::<Vec<_>>();
        ids.sort();
        for individual_id in ids {
            let declared_events = direct_events(individual_id)?;
            let original =
                Individual::from_reference(individual_id.clone(), reference, population.ploidy());
            let integrated = integrate_initial_individual(
                &original,
                reference,
                InitialIndividualIntegrationRequest::new(
                    matrix,
                    &phased.for_individual(individual_id),
                    config.reproducibility().root_seed(),
                    &declared_events,
                    &[],
                    authorization,
                    population.genotype_model(),
                ),
            )
            .map_err(InitialIndividualsMaterializationError::Integration)?;
            // **Los alelos de repetición se aplican los últimos.** Su anotación
            // describe el tracto de la referencia, de modo que el intervalo
            // tiene que llegar intacto; comprobarlo antes de la matriz y de los
            // cambios directos no valdría, porque todavía podrían tocarlo.
            let applied = apply_repeat_alleles(
                integrated.individual(),
                reference,
                config,
                population.population_id(),
                population.genotype_model(),
            )
            .map_err(InitialIndividualsMaterializationError::Repeat)?;
            let (individual, draws) = applied.into_parts();
            repeat_draws.extend(draws);
            validate_individual_materialization(&individual, reference)?;
            individuals.push(MaterializedInitialIndividual {
                population_id: population.population_id().clone(),
                individual,
                explicit_snp_constraints: integrated.explicit_snp_constraints().to_vec(),
            });
        }
    }
    let statistics = statistics_document(config, reference, matrix, &individuals)?;
    Ok(InitialIndividualsMaterialization {
        individuals,
        statistics,
        repeat_draws,
    })
}

fn validate_individual_materialization(
    individual: &Individual,
    reference: &Reference,
) -> Result<(), InitialIndividualsMaterializationError> {
    for sequence in individual.sequences() {
        for copy in sequence.copies() {
            // F2.3.5 exige validar las bases finales. La copia reconstruida no
            // forma parte del estado canónico ni de ninguna salida: se libera
            // antes de continuar con la siguiente copia.
            drop(
                materialize_copy(copy, reference)
                    .map_err(InitialIndividualsMaterializationError::Materialization)?,
            );
        }
    }
    Ok(())
}

/// Un locus compuesto de la matriz (REQ-IND-60) en una población: la primera
/// base y la referencia de su tramo. En un locus de SNV, la posición y la
/// base de siempre, con el mismo orden.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct LocusKey {
    population_id: PopulationId,
    contig: SequenceId,
    position_1based: u64,
    reference: String,
}

fn statistics_document(
    config: &EffectiveConfig,
    reference: &Reference,
    matrix: &PreparedPopulationSnvs,
    individuals: &[MaterializedInitialIndividual],
) -> Result<Value, InitialIndividualsMaterializationError> {
    // **Por locus compuesto** (REQ-IND-65): las filas de cada locus y
    // población, en el orden canónico, con su tramo como clave.
    // Las filas absorbidas por un microsatélite salen de las estadísticas de
    // la matriz (DTC-105): sus copias las cuenta el microsatélite.
    let loci = matrix.sampled_composite_loci();
    let mut locus_of_variant = BTreeMap::new();
    for (index, locus) in loci.iter().enumerate() {
        for row in locus.variants() {
            locus_of_variant.insert(row.variant_id(), index);
        }
    }
    let mut rows_by_locus = BTreeMap::<LocusKey, Vec<&PreparedPopulationSnv>>::new();
    for row in matrix.sampled_rows() {
        let locus = locus_of_variant
            .get(row.variant_id())
            .map(|index| &loci[*index])
            .ok_or(InitialIndividualsMaterializationError::InvalidStatistics)?;
        rows_by_locus
            .entry(LocusKey {
                population_id: row.population_id().clone(),
                contig: row.contig().clone(),
                position_1based: locus.start_1based(),
                reference: locus.reference().to_owned(),
            })
            .or_default()
            .push(row);
    }
    for rows in rows_by_locus.values_mut() {
        rows.sort_by(|left, right| canonical_row_order(left, right));
    }
    let populations = config
        .initial_populations()
        .iter()
        .map(|population| {
            let loci = rows_by_locus
                .iter()
                .filter(|(key, _)| key.population_id == *population.population_id())
                .map(|(key, rows)| {
                    locus_statistics(
                        reference,
                        matrix,
                        population.genotype_model(),
                        population.ploidy().copy_count(),
                        key,
                        rows,
                        individuals,
                    )
                })
                .collect::<Result<Vec<_>, _>>()?;
            Ok(json!({
                "population_id": population.population_id().as_str(),
                "genotype_model": genotype_model_json(population.genotype_model()),
                "individual_count": population.individual_count(),
                "ploidy": population.ploidy().copy_count(),
                "loci": loci,
            }))
        })
        .collect::<Result<Vec<_>, InitialIndividualsMaterializationError>>()?;
    let explicit_snp_constraints = individuals
        .iter()
        .flat_map(|individual| {
            individual.explicit_snp_constraints.iter().map(move |constraint| {
                json!({
                    "population_id": individual.population_id.as_str(),
                    "individual_id": individual.individual.id().as_str(),
                    "event_id": constraint.event_id().as_str(),
                    "phase": constraint.phase().copy_index(),
                    "matrix_variant_id": constraint.matrix_variant_id().as_str(),
                    "sampled_alternate": constraint.sampled_alternate().map(|base| char::from(base).to_string()),
                    "explicit_alternate": char::from(constraint.explicit_alternate()).to_string(),
                    "incompatible": constraint.is_incompatible(),
                })
            })
        })
        .collect::<Vec<_>>();
    Ok(json!({
        "kind": "initial_population_statistics",
        "version": "1",
        "provenance": {
            "matrix_reference_id": matrix.reference_id().as_str(),
            "matrix_reference_fingerprint": matrix.reference_fingerprint(),
            "matrix_canonical_tsv_sha256": matrix.canonical_fingerprint(),
            "genotype_algorithms": [
                crate::initial_genotypes::INITIAL_GENOTYPE_HWE_ALGORITHM,
                crate::initial_genotypes::INITIAL_GENOTYPE_F_DIPLOID_ALGORITHM,
                crate::initial_genotypes::INITIAL_PHASE_ALGORITHM,
            ],
            "missing_locus_policy": "missing_by_deletion_excluded_from_allele_frequency_denominator_v1",
            "explicit_snp_constraints": explicit_snp_constraints,
        },
        "populations": populations,
    }))
}

fn locus_statistics(
    reference: &Reference,
    matrix: &PreparedPopulationSnvs,
    model: EffectiveInitialGenotypeModel,
    ploidy: u8,
    key: &LocusKey,
    rows: &[&PreparedPopulationSnv],
    individuals: &[MaterializedInitialIndividual],
) -> Result<Value, InitialIndividualsMaterializationError> {
    let position = BasePosition::from_base_1(
        reference.id().clone(),
        key.contig.clone(),
        key.position_1based,
        reference
            .sequences()
            .iter()
            .find(|sequence| sequence.id() == &key.contig)
            .ok_or_else(
                || InitialIndividualsMaterializationError::MissingReferenceSequence {
                    sequence_id: key.contig.clone(),
                },
            )?
            .length(),
    )
    .map_err(|_| InitialIndividualsMaterializationError::InvalidBase {
        contig: key.contig.clone(),
        position_1based: key.position_1based,
    })?;
    let frequencies = matrix
        .allele_frequencies_for_rows(rows)
        .ok_or(InitialIndividualsMaterializationError::InvalidStatistics)?;
    let observation = LocusObservation::new(key, rows)?;
    let reference_frequency = frequencies[0];
    if frequencies
        .iter()
        .any(|frequency| !frequency.is_finite() || *frequency < 0.0)
    {
        return Err(InitialIndividualsMaterializationError::InvalidStatistics);
    }
    let mut counts = vec![0_u64; frequencies.len()];
    let mut observed_copies = 0_u64;
    let mut missing_by_deletion = 0_u64;
    let mut realized_genotypes = BTreeMap::<Vec<u8>, u64>::new();
    for individual in individuals
        .iter()
        .filter(|individual| individual.population_id == key.population_id)
    {
        let copies = individual
            .individual
            .copies_for(&key.contig)
            .ok_or_else(|| InitialIndividualsMaterializationError::MissingSequence {
                individual_id: individual.individual.id().clone(),
                sequence_id: key.contig.clone(),
            })?;
        let mut genotype = Vec::with_capacity(copies.len());
        let mut complete = true;
        for copy in copies {
            match observe_allele(copy, reference, &position, &observation) {
                Ok(index) => {
                    counts[index] += 1;
                    observed_copies += 1;
                    genotype.push(
                        u8::try_from(index).map_err(|_| {
                            InitialIndividualsMaterializationError::InvalidStatistics
                        })?,
                    );
                }
                Err(GenotypeQueryError::LocusDeletedFromCopy { .. }) => {
                    missing_by_deletion += 1;
                    complete = false;
                }
                Err(error) => return Err(InitialIndividualsMaterializationError::Genotype(error)),
            }
        }
        if complete {
            genotype.sort_unstable();
            *realized_genotypes.entry(genotype).or_default() += 1;
        }
    }
    let total_copies = u64::try_from(
        individuals
            .iter()
            .filter(|individual| individual.population_id == key.population_id)
            .count(),
    )
    .map_err(|_| InitialIndividualsMaterializationError::InvalidStatistics)?
    .checked_mul(u64::from(ploidy))
    .ok_or(InitialIndividualsMaterializationError::InvalidStatistics)?;
    let population_individual_count = individuals
        .iter()
        .filter(|individual| individual.population_id == key.population_id)
        .count();
    let population_individual_count = u64::try_from(population_individual_count)
        .map_err(|_| InitialIndividualsMaterializationError::InvalidStatistics)?;
    let allele_rows = std::iter::once(json!({
        "allele": key.reference,
        "kind": "ref",
        "requested_frequency": reference_frequency,
        "realized_count": counts[0],
        "realized_frequency": frequency(counts[0], observed_copies)?,
    }))
    .chain(rows.iter().enumerate().map(|(index, row)| {
        json!({
            "allele": observation.allele_texts[index + 1],
            "kind": "alt",
            "variant_id": row.variant_id().as_str(),
            "source_id": row.source_id(),
            "requested_frequency": row.alt_af(),
            "realized_count": counts[index + 1],
            "realized_frequency": frequency(counts[index + 1], observed_copies).unwrap_or(0.0),
        })
    }))
    .collect::<Vec<_>>();
    let expected = expected_genotypes(&frequencies, ploidy, model)?;
    let genotypes = expected
        .into_iter()
        .map(|(dosages, probability)| {
            let key = expanded_genotype(&dosages)?;
            Ok(json!({
                "allele_dosages": dosages,
                "expected_probability": probability,
                "expected_count": probability * population_individual_count as f64,
                "realized_count": realized_genotypes.get(&key).copied().unwrap_or(0),
            }))
        })
        .collect::<Result<Vec<_>, InitialIndividualsMaterializationError>>()?;
    Ok(json!({
        "contig": key.contig.as_str(),
        "position_1based": key.position_1based,
        "ref": key.reference,
        "total_copies": total_copies,
        "observed_copies": observed_copies,
        "missing_by_deletion": missing_by_deletion,
        "alleles": allele_rows,
        "complete_genotype_observations": realized_genotypes.values().sum::<u64>(),
        "genotypes": genotypes,
    }))
}

/// Cómo se observa en una copia el alelo de un locus de la matriz, y el
/// texto de cada alelo —la referencia y después cada fila, expresadas sobre el
/// tramo—.
struct LocusObservation {
    allele_texts: Vec<String>,
    kind: ObservationKind,
}

enum ObservationKind {
    /// Un locus de SNV: la base de la copia en la posición, como siempre, y
    /// una copia que perdió la base por una deleción directa cuenta como
    /// ausente (REQ-IND-65).
    Base { reference: CanonicalBase },
    /// Un locus compuesto con algún *indel*: lo que la copia lleva en el
    /// tramo de la referencia, comparado con el alelo de cada fila sobre el
    /// tramo. En su secuencia no hay deleciones directas (REQ-IND-69), así
    /// que ninguna copia queda ausente.
    Span { start: u64, end: u64 },
}

impl LocusObservation {
    fn new(
        key: &LocusKey,
        rows: &[&PreparedPopulationSnv],
    ) -> Result<Self, InitialIndividualsMaterializationError> {
        let invalid = || InitialIndividualsMaterializationError::InvalidBase {
            contig: key.contig.clone(),
            position_1based: key.position_1based,
        };
        let mut allele_texts = vec![key.reference.clone()];
        for row in rows {
            allele_texts.push(
                allele_over_span(key.position_1based, &key.reference, row).ok_or_else(invalid)?,
            );
        }
        let kind = if rows.iter().all(|row| row.snv_bases().is_some()) {
            let [base] = key.reference.as_bytes() else {
                return Err(invalid());
            };
            ObservationKind::Base {
                reference: CanonicalBase::from_byte(*base).map_err(|_| invalid())?,
            }
        } else {
            let start = key.position_1based - 1;
            ObservationKind::Span {
                start,
                end: start + key.reference.len() as u64,
            }
        };
        Ok(Self { allele_texts, kind })
    }
}

/// El índice del alelo que lleva la copia: 0 la referencia, `i` la fila
/// `i − 1`.
fn observe_allele(
    copy: &crate::haplotype::HaplotypeCopy,
    reference: &Reference,
    position: &BasePosition,
    observation: &LocusObservation,
) -> Result<usize, GenotypeQueryError> {
    let incompatible = || GenotypeQueryError::IncompatibleSnpInCopy {
        phase: copy.phase(),
    };
    let (observed, skipped) = match observation.kind {
        ObservationKind::Base { reference: base } => (
            vec![observed_snp_allele(copy, position, base)?.as_byte()],
            0,
        ),
        ObservationKind::Span { start, end } => {
            let span = observed_reference_span(copy, reference, start, end)?;
            (span.bases, usize::from(span.anchor_in_repeat_allele))
        }
    };
    // Con el ancla dentro de un alelo de repetición, el alelo del locus es lo
    // que la copia lleva tras el ancla (`observed_reference_span`). Ningún
    // alelo del locus cambia entonces su primera base —un cambio ahí tocaría
    // el microsatélite—, y se exige: si alguno la cambiara, quitarla podría
    // confundir dos alelos. Ninguna ejecución llega hoy a ese rechazo: un
    // alelo que cambie el ancla toca el tracto y lo retira o rechaza el
    // escenario antes de sortear; quitar la comprobación no mata ninguna
    // prueba.
    let reference_anchor = observation.allele_texts[0].as_bytes().first();
    if skipped == 1
        && observation
            .allele_texts
            .iter()
            .any(|text| text.as_bytes().first() != reference_anchor)
    {
        return Err(incompatible());
    }
    observation
        .allele_texts
        .iter()
        .position(|text| text.as_bytes().get(skipped..) == Some(observed.as_slice()))
        .ok_or_else(incompatible)
}

fn frequency(count: u64, denominator: u64) -> Result<f64, InitialIndividualsMaterializationError> {
    if denominator == 0 {
        return Ok(0.0);
    }
    let value = count as f64 / denominator as f64;
    if value.is_finite() {
        Ok(value)
    } else {
        Err(InitialIndividualsMaterializationError::InvalidStatistics)
    }
}

fn genotype_model_json(model: EffectiveInitialGenotypeModel) -> Value {
    match model {
        EffectiveInitialGenotypeModel::HardyWeinberg => json!({"kind": "hwe"}),
        EffectiveInitialGenotypeModel::FDiploid {
            inbreeding_coefficient,
        } => json!({"kind": "f_diploid", "inbreeding_coefficient": inbreeding_coefficient}),
    }
}

fn expected_genotypes(
    frequencies: &[f64],
    ploidy: u8,
    model: EffectiveInitialGenotypeModel,
) -> Result<Vec<(Vec<u8>, f64)>, InitialIndividualsMaterializationError> {
    match model {
        EffectiveInitialGenotypeModel::HardyWeinberg => {
            let mut values = Vec::new();
            let mut current = vec![0_u8; frequencies.len()];
            enumerate_hwe(frequencies, ploidy, 0, &mut current, &mut values)?;
            Ok(values)
        }
        EffectiveInitialGenotypeModel::FDiploid {
            inbreeding_coefficient,
        } => {
            let mut values = Vec::new();
            for (index, frequency) in frequencies.iter().copied().enumerate() {
                let mut dosage = vec![0_u8; frequencies.len()];
                dosage[index] = 2;
                values.push((
                    dosage,
                    frequency * frequency + inbreeding_coefficient * frequency * (1.0 - frequency),
                ));
            }
            for left in 0..frequencies.len() {
                for right in (left + 1)..frequencies.len() {
                    let mut dosage = vec![0_u8; frequencies.len()];
                    dosage[left] = 1;
                    dosage[right] = 1;
                    values.push((
                        dosage,
                        2.0 * (1.0 - inbreeding_coefficient)
                            * frequencies[left]
                            * frequencies[right],
                    ));
                }
            }
            Ok(values)
        }
    }
}

fn enumerate_hwe(
    frequencies: &[f64],
    remaining: u8,
    index: usize,
    current: &mut [u8],
    values: &mut Vec<(Vec<u8>, f64)>,
) -> Result<(), InitialIndividualsMaterializationError> {
    if index + 1 == frequencies.len() {
        current[index] = remaining;
        let mut probability = factorial(
            u8::try_from(current.iter().map(|value| u16::from(*value)).sum::<u16>())
                .map_err(|_| InitialIndividualsMaterializationError::InvalidStatistics)?,
        );
        for (dosage, frequency) in current.iter().zip(frequencies) {
            probability /= factorial(*dosage);
            probability *= frequency.powi(i32::from(*dosage));
        }
        if !probability.is_finite() {
            return Err(InitialIndividualsMaterializationError::InvalidStatistics);
        }
        values.push((current.to_vec(), probability));
        return Ok(());
    }
    for dosage in 0..=remaining {
        current[index] = dosage;
        enumerate_hwe(frequencies, remaining - dosage, index + 1, current, values)?;
    }
    Ok(())
}

fn factorial(value: u8) -> f64 {
    (1..=u64::from(value)).fold(1.0, |result, item| result * item as f64)
}

fn expanded_genotype(dosages: &[u8]) -> Result<Vec<u8>, InitialIndividualsMaterializationError> {
    let mut result = Vec::new();
    for (index, dosage) in dosages.iter().copied().enumerate() {
        let allele = u8::try_from(index)
            .map_err(|_| InitialIndividualsMaterializationError::InvalidStatistics)?;
        result.extend(std::iter::repeat_n(allele, usize::from(dosage)));
    }
    Ok(result)
}
