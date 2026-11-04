//! Reconstrucción determinista bajo demanda y consultas SNP desde el estado canónico.

use crate::coordinates::BasePosition;
use crate::haplotype::{HaplotypeCopy, HaplotypePhase, Individual};
use crate::identity::SequenceId;
use crate::reference::{Reference, ReferenceSequence};
use crate::segments::{CanonicalBase, CurrentIndelPiece, CurrentSourcePiece};

/// Error al reconstruir una copia desde sus segmentos y una referencia concreta.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MaterializationError {
    /// Se pidieron bases de una referencia validada sin conservarlas.
    BasesNotMaterialized,
    CopyReferenceMismatch,
    SourceReferenceMismatch,
    SourceSequenceMismatch,
    SourceLengthMismatch {
        expected: u64,
        found: u64,
    },
    MissingReferenceSequence,
    IndexOverflow,
    SnpReferenceMismatch {
        position: u64,
        expected: CanonicalBase,
        found: u8,
    },
    ModificationOrderMismatch,
}

/// SNP cuyo alelo se consulta sobre las coordenadas de su fuente canónica.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SnpLocus {
    position: BasePosition,
    reference: CanonicalBase,
    alternate: CanonicalBase,
}

impl SnpLocus {
    pub fn new(
        position: BasePosition,
        reference: CanonicalBase,
        alternate: CanonicalBase,
    ) -> Result<Self, SnpLocusError> {
        if reference == alternate {
            return Err(SnpLocusError::AllelesEqual);
        }
        Ok(Self {
            position,
            reference,
            alternate,
        })
    }

    #[must_use]
    pub const fn position(&self) -> &BasePosition {
        &self.position
    }

    #[must_use]
    pub const fn reference(&self) -> CanonicalBase {
        self.reference
    }

    #[must_use]
    pub const fn alternate(&self) -> CanonicalBase {
        self.alternate
    }
}

/// Rechazo de un locus que no representa una sustitución SNP real.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SnpLocusError {
    AllelesEqual,
}

/// Alelo observado en una copia y su fase real.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PhasedAllele {
    phase: HaplotypePhase,
    allele: CanonicalBase,
}

impl PhasedAllele {
    #[must_use]
    pub const fn phase(self) -> HaplotypePhase {
        self.phase
    }

    #[must_use]
    pub const fn allele(self) -> CanonicalBase {
        self.allele
    }
}

/// Genotipo SNP derivado de las copias, sin consultar ninguna salida serializada.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PhasedSnpGenotype {
    alleles: Vec<PhasedAllele>,
    alternate_dosage: u8,
}

impl PhasedSnpGenotype {
    #[must_use]
    pub fn alleles(&self) -> &[PhasedAllele] {
        &self.alleles
    }

    #[must_use]
    pub const fn alternate_dosage(&self) -> u8 {
        self.alternate_dosage
    }
}

/// Error al derivar un genotipo desde copias canónicas.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum GenotypeQueryError {
    IndividualReferenceMismatch,
    LocusReferenceMismatch,
    MissingSequence,
    LocusLengthMismatch { expected: u64, found: u64 },
    ReferenceBaseMismatch { expected: CanonicalBase, found: u8 },
    Materialization(MaterializationError),
    LocusAbsentFromCopy { phase: HaplotypePhase },
    AmbiguousLocusInCopy { phase: HaplotypePhase },
    LocusDeletedFromCopy { phase: HaplotypePhase },
    IncompatibleSnpInCopy { phase: HaplotypePhase },
}

/// Materializa una copia concreta, sin almacenar el resultado en el estado haplotípico.
pub fn materialize_copy(
    copy: &HaplotypeCopy,
    reference: &Reference,
) -> Result<Vec<u8>, MaterializationError> {
    if copy.id().reference_id() != reference.id() {
        return Err(MaterializationError::CopyReferenceMismatch);
    }

    materialize_current_indel_pieces(copy, reference, copy.segments().current_modifications())
}

/// Reconstruye únicamente un intervalo de coordenadas vigentes de una copia.
///
/// El intervalo pertenece al espacio de la secuencia haplotípica posterior a
/// indels, no a las coordenadas de la referencia. Así el consumidor técnico
/// puede obtener una lectura sin materializar la copia completa.
pub fn materialize_copy_interval(
    copy: &HaplotypeCopy,
    reference: &Reference,
    start: u64,
    end: u64,
) -> Result<Vec<u8>, MaterializationError> {
    if copy.id().reference_id() != reference.id() {
        return Err(MaterializationError::CopyReferenceMismatch);
    }
    if start >= end {
        return Err(MaterializationError::IndexOverflow);
    }
    let mut result = Vec::new();
    let mut current_start = 0_u64;
    for piece in copy.segments().current_modifications() {
        let piece_length = current_piece_length(piece)?;
        let current_end = current_start
            .checked_add(piece_length)
            .ok_or(MaterializationError::IndexOverflow)?;
        let overlap_start = start.max(current_start);
        let overlap_end = end.min(current_end);
        if overlap_start < overlap_end {
            match piece {
                CurrentIndelPiece::Source(source) => append_source_interval(
                    &mut result,
                    copy,
                    reference,
                    source,
                    overlap_start - current_start,
                    overlap_end - current_start,
                )?,
                CurrentIndelPiece::Inserted(inserted) => {
                    let slice_start = usize::try_from(overlap_start - current_start)
                        .map_err(|_| MaterializationError::IndexOverflow)?;
                    let slice_end = usize::try_from(overlap_end - current_start)
                        .map_err(|_| MaterializationError::IndexOverflow)?;
                    result.extend_from_slice(
                        inserted
                            .bases()
                            .get(slice_start..slice_end)
                            .ok_or(MaterializationError::IndexOverflow)?,
                    );
                }
                // El tracto realizado es la única autoridad de sus bases: se
                // copia tal cual, sin volver a la referencia.
                CurrentIndelPiece::RepeatAllele(allele) => {
                    let slice_start = usize::try_from(overlap_start - current_start)
                        .map_err(|_| MaterializationError::IndexOverflow)?;
                    let slice_end = usize::try_from(overlap_end - current_start)
                        .map_err(|_| MaterializationError::IndexOverflow)?;
                    result.extend_from_slice(
                        allele
                            .tract()
                            .bases()
                            .get(slice_start..slice_end)
                            .ok_or(MaterializationError::IndexOverflow)?,
                    );
                }
            }
        }
        current_start = current_end;
    }
    if current_start < end || result.len() != usize::try_from(end - start).unwrap_or(usize::MAX) {
        return Err(MaterializationError::IndexOverflow);
    }
    Ok(result)
}

fn current_piece_length(piece: &CurrentIndelPiece) -> Result<u64, MaterializationError> {
    match piece {
        CurrentIndelPiece::Source(source) => Ok(source.source().len()),
        CurrentIndelPiece::Inserted(inserted) => {
            u64::try_from(inserted.bases().len()).map_err(|_| MaterializationError::IndexOverflow)
        }
        CurrentIndelPiece::RepeatAllele(allele) => Ok(allele.tract().length()),
    }
}

fn append_source_interval(
    destination: &mut Vec<u8>,
    copy: &HaplotypeCopy,
    reference: &Reference,
    source: &CurrentSourcePiece,
    local_start: u64,
    local_end: u64,
) -> Result<(), MaterializationError> {
    if source.source().reference_id() != reference.id() {
        return Err(MaterializationError::SourceReferenceMismatch);
    }
    if source.source().sequence_id() != copy.id().sequence_id() {
        return Err(MaterializationError::SourceSequenceMismatch);
    }
    let sequence = reference_sequence(reference, source.source().sequence_id())?;
    if source.source().sequence_length() != sequence.length() {
        return Err(MaterializationError::SourceLengthMismatch {
            expected: source.source().sequence_length(),
            found: sequence.length(),
        });
    }
    let source_start = source
        .source()
        .start()
        .checked_add(local_start)
        .ok_or(MaterializationError::IndexOverflow)?;
    let source_end = source
        .source()
        .start()
        .checked_add(local_end)
        .ok_or(MaterializationError::IndexOverflow)?;
    let start_index =
        usize::try_from(source_start).map_err(|_| MaterializationError::IndexOverflow)?;
    let end_index = usize::try_from(source_end).map_err(|_| MaterializationError::IndexOverflow)?;
    let output_start = destination.len();
    destination.extend_from_slice(
        sequence
            .sequence()
            .as_bytes()
            .map_err(|_| MaterializationError::BasesNotMaterialized)?
            .get(start_index..end_index)
            .ok_or(MaterializationError::IndexOverflow)?,
    );
    for snp in source.snps() {
        let position = snp.position().offset();
        if (source_start..source_end).contains(&position) {
            let offset = usize::try_from(position - source_start)
                .map_err(|_| MaterializationError::IndexOverflow)?;
            let index = output_start
                .checked_add(offset)
                .ok_or(MaterializationError::IndexOverflow)?;
            let found = *destination
                .get(index)
                .ok_or(MaterializationError::IndexOverflow)?;
            if found != snp.reference().as_byte() {
                return Err(MaterializationError::SnpReferenceMismatch {
                    position,
                    expected: snp.reference(),
                    found,
                });
            }
            destination[index] = snp.alternate().as_byte();
        }
    }
    Ok(())
}

fn materialize_current_indel_pieces(
    copy: &HaplotypeCopy,
    reference: &Reference,
    pieces: &[CurrentIndelPiece],
) -> Result<Vec<u8>, MaterializationError> {
    let mut materialized = Vec::new();
    for piece in pieces {
        match piece {
            CurrentIndelPiece::Source(source) => {
                if source.source().reference_id() != reference.id() {
                    return Err(MaterializationError::SourceReferenceMismatch);
                }
                if source.source().sequence_id() != copy.id().sequence_id() {
                    return Err(MaterializationError::SourceSequenceMismatch);
                }
                let sequence = reference_sequence(reference, source.source().sequence_id())?;
                if source.source().sequence_length() != sequence.length() {
                    return Err(MaterializationError::SourceLengthMismatch {
                        expected: source.source().sequence_length(),
                        found: sequence.length(),
                    });
                }
                materialize_current_source(&mut materialized, sequence, source)?;
            }
            CurrentIndelPiece::Inserted(inserted) => {
                materialized.extend_from_slice(inserted.bases());
            }
            CurrentIndelPiece::RepeatAllele(allele) => {
                materialized.extend_from_slice(allele.tract().bases());
            }
        }
    }
    Ok(materialized)
}

fn materialize_current_source(
    destination: &mut Vec<u8>,
    sequence: &ReferenceSequence,
    source: &CurrentSourcePiece,
) -> Result<(), MaterializationError> {
    let mut cursor = source.source().start();
    for snp in source.snps() {
        append_source(
            destination,
            sequence
                .sequence()
                .as_bytes()
                .map_err(|_| MaterializationError::BasesNotMaterialized)?,
            cursor,
            snp.position().offset(),
        )?;
        let found = byte_at(
            sequence
                .sequence()
                .as_bytes()
                .map_err(|_| MaterializationError::BasesNotMaterialized)?,
            snp.position().offset(),
        )?;
        if found != snp.reference().as_byte() {
            return Err(MaterializationError::SnpReferenceMismatch {
                position: snp.position().offset(),
                expected: snp.reference(),
                found,
            });
        }
        destination.push(snp.alternate().as_byte());
        cursor = snp
            .position()
            .offset()
            .checked_add(1)
            .ok_or(MaterializationError::IndexOverflow)?;
    }
    append_source(
        destination,
        sequence
            .sequence()
            .as_bytes()
            .map_err(|_| MaterializationError::BasesNotMaterialized)?,
        cursor,
        source.source().end(),
    )
}

/// Deriva los alelos faseados y la dosis ALT de un SNP desde las copias del individuo.
pub fn derive_snp_genotype(
    individual: &Individual,
    reference: &Reference,
    locus: &SnpLocus,
) -> Result<PhasedSnpGenotype, GenotypeQueryError> {
    if individual.reference_id() != reference.id() {
        return Err(GenotypeQueryError::IndividualReferenceMismatch);
    }
    if locus.position.reference_id() != reference.id() {
        return Err(GenotypeQueryError::LocusReferenceMismatch);
    }
    let sequence = reference_sequence(reference, locus.position.sequence_id())
        .map_err(GenotypeQueryError::Materialization)?;
    if locus.position.sequence_length() != sequence.length() {
        return Err(GenotypeQueryError::LocusLengthMismatch {
            expected: sequence.length(),
            found: locus.position.sequence_length(),
        });
    }
    let reference_base = byte_at(
        sequence.sequence().as_bytes().map_err(|_| {
            GenotypeQueryError::Materialization(MaterializationError::BasesNotMaterialized)
        })?,
        locus.position.offset(),
    )
    .map_err(GenotypeQueryError::Materialization)?;
    if reference_base != locus.reference.as_byte() {
        return Err(GenotypeQueryError::ReferenceBaseMismatch {
            expected: locus.reference,
            found: reference_base,
        });
    }
    let copies = individual
        .copies_for(locus.position.sequence_id())
        .ok_or(GenotypeQueryError::MissingSequence)?;
    let mut alleles = Vec::with_capacity(copies.len());
    for copy in copies {
        let allele = allele_in_copy(copy, locus)?;
        alleles.push(PhasedAllele {
            phase: copy.phase(),
            allele,
        });
    }
    alleles.sort_by_key(|allele| allele.phase);
    let alternate_dosage = u8::try_from(
        alleles
            .iter()
            .filter(|allele| allele.allele == locus.alternate)
            .count(),
    )
    .map_err(|_| GenotypeQueryError::Materialization(MaterializationError::IndexOverflow))?;
    Ok(PhasedSnpGenotype {
        alleles,
        alternate_dosage,
    })
}

fn allele_in_copy(
    copy: &HaplotypeCopy,
    locus: &SnpLocus,
) -> Result<CanonicalBase, GenotypeQueryError> {
    let allele = observed_snp_allele(copy, locus.position(), locus.reference())?;
    if allele != locus.reference && allele != locus.alternate {
        return Err(GenotypeQueryError::IncompatibleSnpInCopy {
            phase: copy.phase(),
        });
    }
    Ok(allele)
}

/// Lo que una copia lleva en un tramo de la referencia (ver
/// [`observed_reference_span`]).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ObservedReferenceSpan {
    /// Las bases observadas; sin la primera del tramo si
    /// `anchor_in_repeat_allele`.
    pub bases: Vec<u8>,
    /// La primera base del tramo está dentro de un alelo de repetición de la
    /// copia —es la última base de su tracto— y no se observa.
    pub anchor_in_repeat_allele: bool,
}

/// **Lo que una copia lleva en un tramo de la referencia**: las bases de la
/// copia que proceden de `[start, end)` (base cero, semiabierto, en la
/// secuencia de la copia), con sus SNP aplicados, más las bases insertadas
/// **dentro** del tramo —detrás de una de sus bases, incluida la última—. Una
/// inserción detrás de la base anterior al tramo no es del tramo, aunque
/// quede pegada a su primera base.
///
/// Es la observación del alelo de un locus compuesto de la matriz
/// (REQ-IND-65): una deleción del tramo deja sus bases fuera y una inserción
/// las suyas dentro, de modo que la copia devuelve el alelo que lleva escrito
/// sobre el tramo.
///
/// **Un alelo de repetición que acaba en la primera base del tramo.** Una
/// deleción anclada en la última base de un microsatélite no lo toca
/// (REQ-IND-70: borra lo que va detrás del tracto), así que el microsatélite
/// conserva sus alelos y en una copia con un alelo de repetición el ancla del
/// locus es la última base de ese alelo, que no procede de la referencia. El
/// ancla no es parte del cambio (forma VCF anclada, REQ-IND-60), de modo que
/// esa base no se observa: se devuelven las de detrás y se marca
/// `anchor_in_repeat_allele`. Es la única forma de que un locus de la matriz
/// que no toca un microsatélite comparta una base con él: un SNV o una
/// inserción en la última base, o una deleción que borre una base del
/// tracto, lo tocan: se absorben si caben (y entonces no son loci de la
/// matriz, de modo que esta función no los observa) o, si no, retiran el
/// detectado o rechazan el escenario (declarado) antes de sortear.
///
/// Un alelo de repetición que solape el tramo **más allá** de su primera base
/// lo hace ambiguo, porque sus bases no proceden de coordenadas de la
/// referencia, y se rechaza. Por lo dicho arriba, ninguna ejecución llega hoy
/// a ese rechazo (REQ-IND-70; desde la entrega 3, lo que toca y cabe se
/// absorbe y lo que no cabe retira o rechaza).
pub fn observed_reference_span(
    copy: &HaplotypeCopy,
    reference: &Reference,
    start: u64,
    end: u64,
) -> Result<ObservedReferenceSpan, GenotypeQueryError> {
    let mut observed = Vec::new();
    let mut anchor_in_repeat_allele = false;
    // La coordenada de la referencia que sigue a la última base vista: el
    // punto donde va una inserción que aparezca a continuación.
    let mut point = None::<u64>;
    for piece in copy.segments().current_modifications() {
        match piece {
            CurrentIndelPiece::Source(source) => {
                let from = source.source().start().max(start);
                let to = source.source().end().min(end);
                if from < to {
                    append_source_interval(
                        &mut observed,
                        copy,
                        reference,
                        source,
                        from - source.source().start(),
                        to - source.source().start(),
                    )
                    .map_err(GenotypeQueryError::Materialization)?;
                }
                point = Some(source.source().end());
            }
            CurrentIndelPiece::Inserted(inserted) => {
                if point.is_some_and(|point| start < point && point <= end) {
                    observed.extend_from_slice(inserted.bases());
                }
            }
            CurrentIndelPiece::RepeatAllele(allele) => {
                let interval = allele.interval();
                if interval.start() < end && start < interval.end() {
                    if interval.end() != start + 1 {
                        return Err(GenotypeQueryError::AmbiguousLocusInCopy {
                            phase: copy.phase(),
                        });
                    }
                    anchor_in_repeat_allele = true;
                }
                point = Some(interval.end());
            }
        }
    }
    Ok(ObservedReferenceSpan {
        bases: observed,
        anchor_in_repeat_allele,
    })
}

/// Consulta el alelo presente en una coordenada de referencia sin imponer cuál
/// de los ALT multialélicos se espera. Una copia que perdió la coordenada se
/// informa explícitamente como `LocusDeletedFromCopy`.
pub fn observed_snp_allele(
    copy: &HaplotypeCopy,
    position: &BasePosition,
    reference: CanonicalBase,
) -> Result<CanonicalBase, GenotypeQueryError> {
    let matching = copy
        .segments()
        .current_modifications()
        .iter()
        .filter_map(|piece| match piece {
            CurrentIndelPiece::Source(source)
                if source.source().reference_id() == position.reference_id()
                    && source.source().sequence_id() == position.sequence_id()
                    && source.source().sequence_length() == position.sequence_length()
                    && (source.source().start()..source.source().end())
                        .contains(&position.offset()) =>
            {
                Some(source)
            }
            CurrentIndelPiece::Source(_)
            | CurrentIndelPiece::Inserted(_)
            | CurrentIndelPiece::RepeatAllele(_) => None,
        })
        .collect::<Vec<_>>();
    match matching.as_slice() {
        [] => Err(GenotypeQueryError::LocusDeletedFromCopy {
            phase: copy.phase(),
        }),
        [source] => match source.snps().iter().find(|snp| snp.position() == position) {
            None => Ok(reference),
            Some(snp) if snp.reference() == reference => Ok(snp.alternate()),
            Some(_) => Err(GenotypeQueryError::IncompatibleSnpInCopy {
                phase: copy.phase(),
            }),
        },
        _ => Err(GenotypeQueryError::AmbiguousLocusInCopy {
            phase: copy.phase(),
        }),
    }
}

fn reference_sequence<'a>(
    reference: &'a Reference,
    sequence_id: &SequenceId,
) -> Result<&'a ReferenceSequence, MaterializationError> {
    reference
        .sequences()
        .iter()
        .find(|sequence| sequence.id() == sequence_id)
        .ok_or(MaterializationError::MissingReferenceSequence)
}

fn append_source(
    destination: &mut Vec<u8>,
    source: &[u8],
    start: u64,
    end: u64,
) -> Result<(), MaterializationError> {
    if start > end {
        return Err(MaterializationError::ModificationOrderMismatch);
    }
    let start = usize::try_from(start).map_err(|_| MaterializationError::IndexOverflow)?;
    let end = usize::try_from(end).map_err(|_| MaterializationError::IndexOverflow)?;
    let bases = source
        .get(start..end)
        .ok_or(MaterializationError::IndexOverflow)?;
    destination.extend_from_slice(bases);
    Ok(())
}

fn byte_at(source: &[u8], offset: u64) -> Result<u8, MaterializationError> {
    let offset = usize::try_from(offset).map_err(|_| MaterializationError::IndexOverflow)?;
    source
        .get(offset)
        .copied()
        .ok_or(MaterializationError::IndexOverflow)
}
