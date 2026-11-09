//! **Detección de microsatélites** sobre la referencia final (F1-SSR-01 y
//! F1-SSR-02): tractos puros de un motivo de 1 a 6 pb con un mínimo de
//! copias completas por longitud de motivo (`[8, 6, 6, 6, 5, 4]` por omisión)
//! y un tope de unidades (200), con una base A, C, G o T a cada lado.
//!
//! **Es un detector de tractos puros**, no el de puntuación del programa viejo
//! (Ruzzo y Tompa sobre comparaciones con una copia desplazada, con
//! interrupciones y umbral de pureza). La especificación de la función 1 solo
//! pide motivo, mínimo de copias, tope y flancos; los tractos plantados son
//! puros y la referencia simulada es azar, así que un tracto con
//! interrupciones sale como sus trozos puros, o no sale si los trozos no
//! llegan al mínimo (límite conocido, caso límite 31).
//!
//! **El algoritmo.** Para cada periodo `p` de 1 a 6, cada tirada máxima de
//! posiciones `i` con `b[i] = b[i − p]` (bases A/C/G/T) da un tramo
//! `[primera − p, última + 1)`. **La fase** (la regla del programa viejo para
//! los tramos recortados, decisión del 29/10/2026): si el tramo pisa la
//! tirada anterior de su mismo periodo (de al menos dos periodos), su inicio
//! avanza hasta la primera base distinta de la anterior y con motivo
//! primitivo, siempre que siga pasando los criterios; si no, se queda entero.
//! Así `A×6 (GA)×10` da el `(GA)×10` y no un `AG` que empieza en la última
//! `A` (el `AAAAAA` es una tirada de periodo 2; caso límite 32), y un
//! `(CA)×10` precedido de una `C` sale entero, en su fase. Se descarta el
//! tramo cuyo motivo (sus `p` primeras bases) no es primitivo —`AAAA` es el
//! homopolímero visto con periodo 4—, el que no llega al mínimo de copias
//! completas, el que pasa del tope y el que no tiene una base A/C/G/T a cada
//! lado. Después, los **solapes** entre periodos: por
//! prioridad (bases concordantes, periodo menor, posición), lo que no pisa a
//! un aceptado se acepta; lo que lo pisa por cada lado como mucho una copia de
//! su propio motivo se recorta y se vuelve a juzgar (caso límite 30: `(CA)×10
//! A×12` comparten la última `A`); lo demás se descarta.

use std::collections::BTreeMap;

use crate::reference::Reference;

/// Longitudes de motivo que se buscan: de 1 a 6 pb.
pub const MOTIF_LENGTHS: usize = 6;
/// Mínimo de copias completas por longitud de motivo (DTC-103).
pub const DEFAULT_MIN_COPIES: [usize; MOTIF_LENGTHS] = [8, 6, 6, 6, 5, 4];
/// Tope de unidades de un tracto; por encima es un satélite y se descarta.
pub const DEFAULT_MAX_UNITS: usize = 200;

/// Los criterios de la detección.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Criteria {
    pub min_copies: [usize; MOTIF_LENGTHS],
    pub max_units: usize,
}

impl Default for Criteria {
    fn default() -> Self {
        Self {
            min_copies: DEFAULT_MIN_COPIES,
            max_units: DEFAULT_MAX_UNITS,
        }
    }
}

/// Un tracto detectado, en base 0 y semiabierto, con el motivo en la fase de
/// su primera base.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tract {
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    pub motif: Vec<u8>,
}

impl Tract {
    #[must_use]
    pub fn len(&self) -> usize {
        self.end - self.start
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }

    /// Unidades, con la copia parcial final como fracción.
    #[must_use]
    pub fn units(&self) -> f64 {
        self.len() as f64 / self.motif.len() as f64
    }
}

pub(crate) fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// Si `motif` no es la repetición de un motivo más corto.
#[must_use]
pub fn is_primitive(motif: &[u8]) -> bool {
    !motif.is_empty()
        && (1..motif.len()).all(|period| {
            !motif.len().is_multiple_of(period)
                || motif
                    .iter()
                    .enumerate()
                    .any(|(index, base)| *base != motif[index % period])
        })
}

/// Si `candidate` es una rotación de `motif`.
#[must_use]
pub fn is_rotation(candidate: &[u8], motif: &[u8]) -> bool {
    candidate.len() == motif.len()
        && (0..motif.len()).any(|shift| {
            candidate
                .iter()
                .enumerate()
                .all(|(index, base)| *base == motif[(index + shift) % motif.len()])
        })
}

/// Detecta los tractos de todas las secuencias, en orden de secuencia e
/// inicio.
#[must_use]
pub fn detect(reference: &Reference, criteria: &Criteria) -> Vec<Tract> {
    reference
        .sequences
        .iter()
        .enumerate()
        .flat_map(|(seq, sequence)| {
            detect_sequence(&sequence.bases, criteria).into_iter().map(
                move |(start, end, period)| Tract {
                    seq,
                    start,
                    end,
                    motif: sequence.bases[start..start + period].to_vec(),
                },
            )
        })
        .collect()
}

/// Un tramo pasa los criterios propios (motivo primitivo, copias, tope).
fn passes(bases: &[u8], start: usize, end: usize, period: usize, criteria: &Criteria) -> bool {
    let length = end.saturating_sub(start);
    length >= period
        && is_primitive(&bases[start..start + period])
        && length / period >= criteria.min_copies[period - 1]
        && length as f64 / period as f64 <= criteria.max_units as f64
}

fn flanked(bases: &[u8], start: usize, end: usize) -> bool {
    start > 0 && is_acgt(bases[start - 1]) && end < bases.len() && is_acgt(bases[end])
}

/// Los tractos de una secuencia: `(inicio, fin, periodo)`, ordenados.
fn detect_sequence(bases: &[u8], criteria: &Criteria) -> Vec<(usize, usize, usize)> {
    let mut candidates: Vec<(usize, usize, usize)> = Vec::new();
    for period in 1..=MOTIF_LENGTHS {
        let mut index = period;
        // Fin de la última tirada de este periodo de al menos dos periodos.
        let mut previous_end = 0;
        while index < bases.len() {
            if !(is_acgt(bases[index]) && bases[index] == bases[index - period]) {
                index += 1;
                continue;
            }
            let first = index;
            while index < bases.len()
                && is_acgt(bases[index])
                && bases[index] == bases[index - period]
            {
                index += 1;
            }
            let end = index;
            let untrimmed = first - period;
            let mut start = untrimmed;
            // La fase, solo si el tramo pisa la tirada anterior de su periodo:
            // la primera base distinta de la anterior y con motivo primitivo,
            // si el tramo sigue pasando; si no, el tramo entero.
            if untrimmed < previous_end {
                let mut phased = untrimmed;
                while phased + period <= end
                    && ((phased > 0 && bases[phased] == bases[phased - 1])
                        || !is_primitive(&bases[phased..phased + period]))
                {
                    phased += 1;
                }
                if passes(bases, phased, end, period, criteria) {
                    start = phased;
                }
            }
            if end - untrimmed >= 2 * period {
                previous_end = end;
            }
            if passes(bases, start, end, period, criteria) && flanked(bases, start, end) {
                candidates.push((start, end, period));
            }
        }
    }
    // Prioridad: más bases concordantes, periodo menor, antes en la secuencia.
    candidates.sort_by_key(|&(start, end, period)| {
        (std::cmp::Reverse(end - start - period), period, start)
    });
    let mut accepted: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    for (start, end, period) in candidates {
        let mut new_start = start;
        let mut new_end = end;
        let mut rejected = false;
        // Los aceptados que tocan [start, end): el último que empieza antes
        // de `end` y los que le preceden mientras acaben después de `start`.
        for (&other_start, &(other_end, _)) in accepted.range(..end).rev() {
            if other_end <= start {
                break;
            }
            if other_start <= start && other_end >= end || other_start >= start && other_end <= end
            {
                rejected = true;
                break;
            }
            if other_start < start {
                // Pisa por la izquierda.
                if other_end - start > period {
                    rejected = true;
                    break;
                }
                new_start = new_start.max(other_end);
            } else {
                // Pisa por la derecha.
                if end - other_start > period {
                    rejected = true;
                    break;
                }
                new_end = new_end.min(other_start);
            }
        }
        if rejected || !passes(bases, new_start, new_end, period, criteria) {
            continue;
        }
        accepted.insert(new_start, (new_end, period));
    }
    accepted
        .into_iter()
        .map(|(start, (end, period))| (start, end, period))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::tests::reference_of;

    fn found(bases: &[u8]) -> Vec<(usize, usize, String)> {
        detect(&reference_of(bases), &Criteria::default())
            .into_iter()
            .map(|tract| {
                (
                    tract.start,
                    tract.end,
                    String::from_utf8(tract.motif).unwrap(),
                )
            })
            .collect()
    }

    fn with_flanks(core: &str) -> Vec<u8> {
        format!("G{core}G").into_bytes()
    }

    #[test]
    fn a_pure_tract_is_found_with_its_partial_last_copy() {
        let bases = with_flanks(&format!("{}C", "CA".repeat(10)));
        assert_eq!(found(&bases), [(1, 22, "CA".to_owned())]);
        let homopolymer = format!("TT{}TT", "A".repeat(8));
        assert_eq!(found(homopolymer.as_bytes()), [(2, 10, "A".to_owned())]);
    }

    /// F1-SSR-01: el mínimo de copias completas por longitud de motivo. Un
    /// homopolímero de 7 y un dinucleótido de 5 copias no salen; 8 y 6, sí.
    #[test]
    fn the_minimum_of_complete_copies_depends_on_the_motif_length() {
        assert!(found(&with_flanks(&"A".repeat(7))).is_empty());
        assert_eq!(found(&with_flanks(&"A".repeat(8))).len(), 1);
        assert!(found(&with_flanks(&"CA".repeat(5))).is_empty());
        // 5 copias y media no son 6 completas.
        assert!(found(&with_flanks(&format!("{}C", "CA".repeat(5)))).is_empty());
        assert_eq!(found(&with_flanks(&"CA".repeat(6))).len(), 1);
        assert_eq!(found(&with_flanks(&"ACGTAC".repeat(4))).len(), 1);
        assert!(found(&with_flanks(&"ACGTAC".repeat(3))).is_empty());
    }

    /// F1-SSR-01: el tope de unidades descarta lo que pasa de él.
    #[test]
    fn a_tract_above_the_unit_cap_is_discarded() {
        let criteria = Criteria {
            max_units: 20,
            ..Criteria::default()
        };
        let reference = reference_of(&with_flanks(&"CA".repeat(20)));
        assert_eq!(detect(&reference, &criteria).len(), 1);
        let reference = reference_of(&with_flanks(&"CA".repeat(21)));
        assert!(detect(&reference, &criteria).is_empty());
    }

    /// F1-SSR-02 y caso límite 22: un tracto pegado a una N o al borde de la
    /// secuencia no se detecta (no tendría base de anclaje); con una base
    /// A/C/G/T a cada lado, sí.
    #[test]
    fn a_tract_without_an_acgt_base_on_each_side_is_not_detected() {
        let core = "CA".repeat(8);
        assert_eq!(found(format!("G{core}G").as_bytes()).len(), 1);
        assert!(found(format!("N{core}G").as_bytes()).is_empty());
        assert!(found(format!("G{core}N").as_bytes()).is_empty());
        assert!(found(format!("{core}G").as_bytes()).is_empty());
        assert!(found(format!("G{core}").as_bytes()).is_empty());
        // Una N dentro rompe el tracto: las N nunca concuerdan.
        assert!(found(format!("G{}G", "N".repeat(20)).as_bytes()).is_empty());
    }

    /// Solo el periodo primitivo: `(CA)×10` no sale también como `CACA`, ni
    /// un homopolímero como `AA`.
    #[test]
    fn only_the_primitive_period_is_reported() {
        assert_eq!(
            found(&with_flanks(&"CA".repeat(10))),
            [(1, 21, "CA".to_owned())]
        );
        assert_eq!(
            found(&with_flanks(&"T".repeat(30))),
            [(1, 31, "T".to_owned())]
        );
    }

    /// Caso límite 30: `(CA)×10 A×12` comparten la última `A` del `(CA)×10`.
    /// El programa viejo perdía uno; aquí el homopolímero se recorta a la
    /// parte que no pisa y se vuelve a juzgar: salen los dos.
    #[test]
    fn microsatellites_sharing_a_boundary_base_are_both_kept() {
        let bases = with_flanks(&format!("{}{}", "CA".repeat(10), "A".repeat(12)));
        assert_eq!(
            found(&bases),
            [(1, 21, "CA".to_owned()), (21, 33, "A".to_owned())]
        );
        // Si al recortar no llega al mínimo, se descarta: con A×7 detrás, el
        // homopolímero de 8 que incluye la A compartida se queda en 7.
        let bases = with_flanks(&format!("{}{}", "CA".repeat(10), "A".repeat(7)));
        assert_eq!(found(&bases), [(1, 21, "CA".to_owned())]);
    }

    /// Caso límite 32: `A×6 (GA)×10 C` salía con motivo `AG` empezando en la
    /// última A. El tramo de periodo 2 empieza donde acaba el anterior de su
    /// periodo (el `AAAAAA`, alias del homopolímero), con su motivo en fase.
    #[test]
    fn the_motif_phase_starts_after_a_preceding_homopolymer() {
        let bases = format!("T{}{}C", "A".repeat(6), "GA".repeat(10));
        assert_eq!(found(bases.as_bytes()), [(7, 27, "GA".to_owned())]);
        let bases = format!("C{}{}C", "A".repeat(8), "GA".repeat(10));
        assert_eq!(
            found(bases.as_bytes()),
            [(1, 9, "A".to_owned()), (9, 29, "GA".to_owned())]
        );
    }

    /// La fase solo se avanza tras una tirada del mismo periodo, y solo si el
    /// tramo sigue pasando. Un `(CA)×6` o `(CA)×7` precedido de una `C` (sin
    /// tirada de periodo 2 delante) sale entero y en su fase; tras `A×6`, un
    /// tramo `(AG)×6` que al avanzar a la `G` se quedaría en 5 copias y media
    /// sale entero. Muere contra la variante que avanza siempre (los dos
    /// primeros saldrían `AC` desde la `A`, o se perderían) y contra la que
    /// avanza aunque el tramo deje de pasar (el tercero se perdería).
    #[test]
    fn the_phase_advances_only_after_a_run_of_its_period_and_while_it_passes() {
        let bases = format!("TAC{}TT", "CA".repeat(6));
        assert_eq!(found(bases.as_bytes()), [(3, 15, "CA".to_owned())]);
        let bases = format!("TAC{}TT", "CA".repeat(7));
        assert_eq!(found(bases.as_bytes()), [(3, 17, "CA".to_owned())]);
        let bases = format!("T{}{}GC", "A".repeat(6), "GA".repeat(5));
        assert_eq!(found(bases.as_bytes()), [(6, 18, "AG".to_owned())]);
    }

    /// Caso límite 31, límite conocido: el detector solo ve tractos puros.
    /// Un tracto con una interrupción que desplaza la fase sale como sus dos
    /// trozos puros, nunca como un locus; un tramo corto entre dos tiras
    /// largas no llega al mínimo y no sale.
    #[test]
    fn interrupted_tracts_are_reported_as_their_pure_pieces_only() {
        let bases = with_flanks(&format!("{}T{}", "CA".repeat(8), "CA".repeat(8)));
        assert_eq!(
            found(&bases),
            [(1, 17, "CA".to_owned()), (18, 34, "CA".to_owned())]
        );
        let bases = with_flanks(&format!(
            "{}{}{}",
            "T".repeat(10),
            "CA".repeat(3),
            "T".repeat(10)
        ));
        let tracts = found(&bases);
        assert!(
            tracts.iter().all(|(_, _, motif)| motif == "T"),
            "{tracts:?}"
        );
    }

    #[test]
    fn primitive_and_rotation_helpers() {
        assert!(is_primitive(b"CA"));
        assert!(!is_primitive(b"CACA"));
        assert!(!is_primitive(b"AA"));
        assert!(is_primitive(b"AAT"));
        assert!(is_rotation(b"AC", b"CA"));
        assert!(is_rotation(b"TAA", b"AAT"));
        assert!(!is_rotation(b"TG", b"CA"));
    }
}
