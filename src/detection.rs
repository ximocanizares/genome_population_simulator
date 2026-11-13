//! **Detección de microsatélites** sobre la referencia final (F1-SSR-01 y
//! F1-SSR-02), con el algoritmo del catálogo de repeticiones de `pvc`, el
//! llamador de variantes del mismo equipo (licencia MIT; trasplante de
//! `src/tandem_repeat.rs`, `src/region_typing/segment_criteria.rs` y
//! `src/repeat_catalog/segments.rs` de ese proyecto). Es microsatélite lo que
//! llamaría `pvc` con sus valores por omisión (decisión del responsable del
//! 9/11/2026), salvo en tres puntos que fija la especificación: sin
//! agrupamiento de vecinos a menos de 15 pb, el tope de 200 unidades del
//! simulador en vez del de 100 pb y los flancos de F1-SSR-02.
//!
//! **Corte en la N** (decisión del responsable del 13/11/2026): la secuencia
//! se parte en sus tramos sin N y cada uno se busca por su cuenta, así que
//! un tracto nunca lleva una N dentro (`pvc` la puntúa como un fallo y
//! puede dejarla dentro si lo que la rodea la compensa).
//!
//! **El algoritmo**, en cada tramo y por periodo `p` de 1 a 6:
//!
//! 1. **Puntuación**: cada posición `j ≥ p` suma +2 si `b[j]` y `b[j − p]` son
//!    la misma base A/C/G/T y resta 7 si no (una N no concuerda con nada).
//! 2. **Segmentos de puntuación máxima** (Ruzzo y Tompa, 1999): cada uno da el
//!    tramo `[k0, k1 + p + 1)`. Una sustitución queda dentro del tramo si lo
//!    que la rodea la compensa.
//! 3. **Corte donde cambia el motivo**: un segmento que cruza la junta de dos
//!    repeticiones distintas (`A×12 T×12`, `(CA)×10 (GT)×10`) se parte por
//!    sus bloques sólidos (al menos `p` aciertos seguidos) cuyo motivo no es
//!    rotación del anterior; un tramo corto de otro motivo **dentro** de una
//!    repetición se reabsorbe si el conjunto, comparado base a base con el
//!    motivo en fase, llega a la tolerancia de la puntuación (7/9). El tramo
//!    unido se publica **con** sus trozos: las dos lecturas, y el paso 5
//!    elige.
//! 4. **Un solo periodo por tracto**: se descarta el tramo cuyo motivo (sus
//!    `p` primeras bases) no es primitivo y el de periodo múltiplo cubierto en
//!    al menos la mitad por uno de periodo divisor (la misma repetición vista
//!    peor).
//! 5. **Lecturas**: de un tramo unido con trozos dentro sobrevive el unido si
//!    pasa la pureza (paso 7) y, si no, los trozos.
//! 6. **Copias detectadas**: el tramo tiene al menos el mínimo de copias de su
//!    periodo (`[8, 6, 6, 6, 5, 4]`) y puntuación no negativa.
//! 7. **Recorte, copias, pureza, tope y flancos**: con el motivo en la fase
//!    de la primera base del tramo, se recorta a la primera y la última
//!    aparición de dos copias seguidas (`minimal_trim` de GangSTR); el tramo
//!    recortado necesita el mínimo de copias completas, una **pureza** de al
//!    menos 0,8 medida en **fase fija** (fracción de bases iguales a la del
//!    motivo repetido desde el inicio), no más de 200 unidades y una base
//!    A/C/G/T a cada lado. Una interrupción por inserción desplaza la fase y
//!    baja la pureza: el tramo deja de ser microsatélite.
//!
//! **Solapes** entre periodos (en `pvc` serían un agrupamiento, que la
//! especificación no hace): por prioridad (bases en fase con el motivo,
//! periodo menor, posición), lo que no pisa a un aceptado se acepta; lo que lo
//! pisa por cada lado como mucho una copia de su propio motivo se recorta y se
//! vuelve a juzgar con el paso 7 (caso límite 30: `(CA)×10 A×12` comparten la
//! última `A`). Si así deja de pasar, se recorta en como mucho una copia el
//! aceptado al que pisa y se juzgan los dos: si pasan, se quedan ambos (`A×8`
//! y `(AT)×7` que comparten una `A`; decisión del responsable del 9/11/2026).
//! Lo demás se descarta.
//!
//! **Lo que no se trasplanta**: el catálogo en parquet, las ventanas, el
//! mosaico de regiones, los satélites y los agrupamientos.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use crate::reference::Reference;

/// Longitudes de motivo que se buscan: de 1 a 6 pb.
pub const MOTIF_LENGTHS: usize = 6;
/// Mínimo de copias completas por longitud de motivo (DTC-103).
pub const DEFAULT_MIN_COPIES: [usize; MOTIF_LENGTHS] = [8, 6, 6, 6, 5, 4];
/// Tope de unidades de un tracto; por encima es un satélite y se descarta.
pub const DEFAULT_MAX_UNITS: usize = 200;
/// Lo que suma un acierto (una base igual a la de un motivo atrás).
pub const MATCH_REWARD: i64 = 2;
/// Lo que resta un fallo (otra base, o una N).
pub const MISMATCH_PENALTY: i64 = 7;
/// Pureza mínima, 0,8, como fracción exacta: `aciertos × 5 ≥ longitud × 4`.
pub const MIN_PURITY: (usize, usize) = (4, 5);
/// Copias mínimas para que el buscador emita un tramo (las de cada periodo
/// se aplican después): dos, las que hacen falta para que haya repetición.
const SCAN_MIN_COPIES: usize = 2;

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

    /// Unidades: longitud entre la del motivo, con la parte que no llega a
    /// una copia como fracción.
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
            detect_split_at_n(&sequence.bases, criteria)
                .into_iter()
                .map(move |(start, end, period)| Tract {
                    seq,
                    start,
                    end,
                    motif: sequence.bases[start..start + period].to_vec(),
                })
        })
        .collect()
}

/// **Una N corta la repetición** (decisión del responsable del 13/11/2026,
/// hallazgo M1 de la revisión de cierre): cada tramo de la secuencia sin
/// bases que no sean A/C/G/T se busca por su cuenta, con las reglas de
/// siempre, así que un tracto nunca lleva una N dentro. Lo que queda a cada
/// lado de la N puede ser microsatélite o no; si llega hasta la N, le falta
/// el flanco A/C/G/T de F1-SSR-02 y no lo es. Sin N, es la secuencia
/// entera.
fn detect_split_at_n(bases: &[u8], criteria: &Criteria) -> Vec<(usize, usize, usize)> {
    let mut tracts = Vec::new();
    let mut offset = 0;
    for stretch in bases.split(|base| !is_acgt(*base)) {
        tracts.extend(
            detect_sequence(stretch, criteria)
                .into_iter()
                .map(|(start, end, period)| (offset + start, offset + end, period)),
        );
        offset += stretch.len() + 1;
    }
    tracts
}

/// Un tramo del buscador: `[start, end)`, periodo y puntuación del segmento.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Interval {
    start: usize,
    end: usize,
    period: usize,
    score: i64,
}

/// Un tracto que pasa el paso 7: `[start, end)`, periodo y bases en fase.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Judged {
    start: usize,
    end: usize,
    period: usize,
    in_phase: usize,
}

/// Los tractos de una secuencia: `(inicio, fin, periodo)`, ordenados.
fn detect_sequence(bases: &[u8], criteria: &Criteria) -> Vec<(usize, usize, usize)> {
    let intervals = find_intervals(bases, &criteria.min_copies);
    let keep = choose_readings(&intervals, |interval| {
        trimmed_purity(bases, interval.start, interval.end, interval.period)
            .is_some_and(|(_, _, in_phase, length)| is_pure_enough(in_phase, length))
    });
    let mut candidates: Vec<Judged> = intervals
        .iter()
        .zip(keep)
        .filter(|(interval, kept)| {
            *kept
                && interval.score >= 0
                && (interval.end - interval.start) / interval.period
                    >= criteria.min_copies[interval.period - 1]
        })
        .filter_map(|(interval, _)| {
            judge(
                bases,
                interval.start,
                interval.end,
                interval.period,
                criteria,
            )
        })
        .collect();
    resolve_overlaps(bases, &mut candidates, criteria)
}

fn is_pure_enough(in_phase: usize, length: usize) -> bool {
    in_phase * MIN_PURITY.1 >= length * MIN_PURITY.0
}

/// Bases de `bases[from..to)` iguales a las de `motif` repetido desde
/// `from` (la pureza en fase fija, sin dividir).
fn in_phase(bases: &[u8], from: usize, to: usize, motif: &[u8]) -> usize {
    bases[from..to]
        .iter()
        .enumerate()
        .filter(|(index, base)| **base == motif[index % motif.len()])
        .count()
}

/// El recorte de `minimal_trim` con el motivo de la primera base y la pureza
/// del tramo recortado: `(inicio, fin, bases en fase, longitud)`, o `None` si
/// el tramo no tiene un corte limpio.
fn trimmed_purity(
    bases: &[u8],
    start: usize,
    end: usize,
    period: usize,
) -> Option<(usize, usize, usize, usize)> {
    let tract = &bases[start..end];
    let motif = tract.get(..period)?;
    let (cut_start, cut_end) = minimal_trim(tract, motif)?;
    let (from, to) = (start + cut_start, start + cut_end);
    Some((from, to, in_phase(bases, from, to, motif), to - from))
}

/// El paso 7: recorte, copias completas, pureza, tope y flancos. Devuelve el
/// tracto recortado, o `None` si no es microsatélite. Las dos exigencias
/// sobre el motivo son **defensivas y ninguna prueba las ejercita**: que sea
/// primitivo ya lo exige el buscador para los tramos que salen de él, y en
/// un tramo recortado en los solapes no se ha encontrado ningún caso
/// alcanzable (el revisor lo dio por inalcanzable); que sea A/C/G/T no puede
/// fallar, porque la búsqueda va por tramos sin N ([`detect_split_at_n`]).
/// Se conservan para que un motivo así nunca llegue al VCF.
fn judge(
    bases: &[u8],
    start: usize,
    end: usize,
    period: usize,
    criteria: &Criteria,
) -> Option<Judged> {
    let motif = bases.get(start..start + period)?;
    if start + period > end || !motif.iter().all(|base| is_acgt(*base)) || !is_primitive(motif) {
        return None;
    }
    let (from, to, matching, length) = trimmed_purity(bases, start, end, period)?;
    let accepted = length / period >= criteria.min_copies[period - 1]
        && is_pure_enough(matching, length)
        && length <= criteria.max_units * period
        && flanked(bases, from, to);
    accepted.then_some(Judged {
        start: from,
        end: to,
        period,
        in_phase: matching,
    })
}

/// F1-SSR-02: una base a cada lado. Que sea A/C/G/T ya lo implica la
/// búsqueda por tramos sin N ([`detect_split_at_n`]): lo pegado a una N
/// queda en el borde de su tramo. Las dos comprobaciones de la base son
/// defensivas y ninguna prueba puede hacerlas fallar.
fn flanked(bases: &[u8], start: usize, end: usize) -> bool {
    start > 0 && is_acgt(bases[start - 1]) && end < bases.len() && is_acgt(bases[end])
}

/// Recorta un tramo a fronteras limpias de motivo (`minimal_trim` de
/// GangSTR, como en `pvc`): el menor desplazamiento inicial seguido de dos
/// copias del motivo y el mayor final precedido de dos, cada uno a no más de
/// `min(3 × |motivo|, longitud / 2)` de su extremo. `None` si no los hay.
fn minimal_trim(tract: &[u8], motif: &[u8]) -> Option<(usize, usize)> {
    let m = motif.len();
    let two = 2 * m;
    let max_trim = (3 * m).min(tract.len() / 2);
    let two_motifs = |slice: &[u8]| slice[..m] == *motif && slice[m..] == *motif;
    let mut start = None;
    for offset in 0..=max_trim {
        if offset + two >= tract.len() {
            return None;
        }
        if two_motifs(&tract[offset..offset + two]) {
            start = Some(offset);
            break;
        }
    }
    let start = start?;
    let mut end = None;
    for offset in (tract.len().saturating_sub(max_trim)..=tract.len()).rev() {
        if offset < two {
            return None;
        }
        if two_motifs(&tract[offset - two..offset]) {
            end = Some(offset);
            break;
        }
    }
    let end = end?;
    (start < end).then_some((start, end))
}

/// Las bases canónicas: A/C/G/T se quedan y lo demás (la N) pasa a 0, que
/// no concuerda con nada.
fn canonical(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .map(|base| if is_acgt(*base) { *base } else { 0 })
        .collect()
}

/// **El buscador de intervalos** (`find_tandem_repeats_for_copy_floor` de
/// `pvc`): pasos 1 a 4 para los periodos 1 a 6. `floor` son las copias de
/// cada periodo; solo se omiten los tramos demasiado cortos para pasarlo y
/// para eliminar, por ser de periodo divisor, uno que lo pase.
fn find_intervals(bases: &[u8], floor: &[usize; MOTIF_LENGTHS]) -> Vec<Interval> {
    let canon = canonical(bases);
    let n = canon.len();
    // `needed[p]`: el tramo más corto de periodo `p` que puede importar.
    let mut needed = [0_usize; MOTIF_LENGTHS + 1];
    for p in (1..=MOTIF_LENGTHS).rev() {
        needed[p] = (2 * p..=MOTIF_LENGTHS)
            .step_by(p)
            .map(|multiple| needed[multiple].div_ceil(2))
            .fold(floor[p - 1] * p, usize::min);
    }
    let mut out: Vec<Interval> = Vec::new();
    for p in 1..=MOTIF_LENGTHS {
        if p >= n {
            continue;
        }
        // El índice `k` de la puntuación es la posición `j = k + p`.
        let scores = canon[..n - p].iter().zip(&canon[p..]).map(|(back, here)| {
            if *here != 0 && here == back {
                MATCH_REWARD
            } else {
                -MISMATCH_PENALTY
            }
        });
        let mut emit = |k0: usize, k1: usize, score: i64| {
            // El segmento `[k0, k1]` certifica el tramo `[k0, k1 + p + 1)`.
            let (start, end) = (k0, k1 + p + 1);
            if (end - start) / p >= SCAN_MIN_COPIES
                && end - start >= needed[p]
                && is_primitive(&canon[start..start + p])
            {
                out.push(Interval {
                    start,
                    end,
                    period: p,
                    score,
                });
            }
        };
        let shortest = (SCAN_MIN_COPIES * p).max(needed[p]);
        maximal_scoring_segments(scores, |k0, k1, score| {
            if k1 + p + 1 - k0 < shortest {
                return;
            }
            // Sin ningún fallo no hay cambio de motivo.
            if score == MATCH_REWARD * (k1 - k0 + 1) as i64 {
                emit(k0, k1, score);
            } else {
                split_at_motif_changes(&canon, p, k0, k1, score, &mut emit);
            }
        });
    }
    drop_period_multiples(&mut out);
    out
}

/// Una entrada de la pila de Ruzzo y Tompa: puntuación acumulada antes del
/// segmento (`l`) y al final (`r`), sus índices inclusivos y el enlace al
/// anterior con `l` menor (más 1; 0 si no hay).
struct Segment {
    l: i64,
    r: i64,
    start: usize,
    end: usize,
    prev_smaller: usize,
}

/// **Todos los segmentos de puntuación máxima** de una sucesión (Ruzzo y
/// Tompa, 1999), en el orden de `pvc`: `emit(inicio, fin, puntuación)` con
/// índices inclusivos.
fn maximal_scoring_segments(
    scores: impl Iterator<Item = i64>,
    mut emit: impl FnMut(usize, usize, i64),
) {
    let mut stack: Vec<Segment> = Vec::new();
    let mut total = 0_i64;
    for (index, score) in scores.enumerate() {
        let l = total;
        total += score;
        if score <= 0 {
            continue;
        }
        let mut current = Segment {
            l,
            r: total,
            start: index,
            end: index,
            prev_smaller: 0,
        };
        loop {
            // El segmento más a la derecha con `l` menor, saltando por la
            // cadena de anteriores menores.
            let mut at = stack.len();
            let mut found = None;
            while at > 0 {
                let candidate = at - 1;
                if stack[candidate].l < current.l {
                    found = Some(candidate);
                    break;
                }
                at = stack[candidate].prev_smaller;
            }
            match found {
                None => {
                    // Regla 2: nada por debajo puede ya cambiar.
                    for segment in &stack {
                        emit(segment.start, segment.end, segment.r - segment.l);
                    }
                    stack.clear();
                    current.prev_smaller = 0;
                    break;
                }
                Some(j) => {
                    if stack[j].r >= current.r {
                        // Regla 3: un segmento aparte a la derecha.
                        current.prev_smaller = j + 1;
                        break;
                    }
                    // Regla 4: absorbe `stack[j..]` y vuelve a buscar.
                    current.l = stack[j].l;
                    current.start = stack[j].start;
                    stack.truncate(j);
                }
            }
        }
        stack.push(current);
    }
    for segment in stack.drain(..) {
        emit(segment.start, segment.end, segment.r - segment.l);
    }
}

/// Un trozo tras la absorción: primer y último índice de puntuación, dónde
/// se lee su motivo, bases de su tramo en fase con ese motivo y el primero
/// de los trozos cortados que contiene.
type Piece = (usize, usize, usize, i64, usize);

/// **Corte donde cambia el motivo** (`split_at_motif_changes` de `pvc`, paso
/// 3): emite cada trozo como `(k0, k1, puntuación)`, y un trozo unido con los
/// trozos de los que sale.
fn split_at_motif_changes(
    canon: &[u8],
    p: usize,
    k0: usize,
    k1: usize,
    score: i64,
    emit: &mut impl FnMut(usize, usize, i64),
) {
    let is_match = |k: usize| {
        let here = canon[k + p];
        here != 0 && here == canon[k]
    };
    // Un bloque de `len` aciertos seguidos cubre `len + p` bases: dos copias
    // enteras con al menos `p` aciertos.
    let solid_len = p * (SCAN_MIN_COPIES - 1);
    let same_motif = |a: usize, b: usize| {
        let (x, y) = (&canon[a..a + p], &canon[b..b + p]);
        (0..p).any(|r| (0..p).all(|i| x[i] == y[(i + r) % p]))
    };
    // Bases de `from..to` iguales al motivo leído en `motif_at`, repetido en
    // la fase de ese bloque.
    let matching = |motif_at: usize, from: usize, to: usize| {
        (from..to)
            .filter(|&x| canon[x] == canon[motif_at + (x % p + p - motif_at % p) % p])
            .count() as i64
    };
    let mut split: Vec<(usize, usize)> = Vec::new();
    let mut pieces: Vec<Piece> = Vec::new();
    // Añade un trozo y absorbe las interrupciones que cierra: el trozo
    // anterior más cercano del mismo motivo y todo lo que hay entre los dos,
    // si el conjunto concuerda en fase con ese motivo a la tolerancia de la
    // puntuación, `aciertos / bases ≥ fallo / (acierto + fallo)`.
    let push = |pieces: &mut Vec<Piece>,
                split: &mut Vec<(usize, usize)>,
                (a, b, m): (usize, usize, usize)| {
        pieces.push((a, b, m, matching(m, a, b + p + 1), split.len()));
        split.push((a, b));
        loop {
            let right = pieces[pieces.len() - 1];
            let Some(j) = (0..pieces.len() - 1)
                .rev()
                .find(|&j| same_motif(pieces[j].2, right.2))
            else {
                return;
            };
            let left = pieces[j];
            let (left_end, right_end) = (left.1 + p + 1, right.1 + p + 1);
            let joined = left.3 + matching(left.2, left_end, right_end.max(left_end));
            if joined * (MATCH_REWARD + MISMATCH_PENALTY)
                < MISMATCH_PENALTY * (right_end - left.0) as i64
            {
                return;
            }
            pieces.truncate(j);
            pieces.push((left.0, right.1, left.2, joined, left.4));
        }
    };
    let mut piece_start = k0;
    let mut motif_at: Option<usize> = None;
    let mut last_solid_end = k0;
    let mut k = k0;
    while k <= k1 {
        if !is_match(k) {
            k += 1;
            continue;
        }
        let block_start = k;
        while k <= k1 && is_match(k) {
            k += 1;
        }
        let block_end = k - 1;
        if block_end + 1 - block_start < solid_len {
            continue;
        }
        if let Some(m) = motif_at
            && !same_motif(m, block_start)
        {
            push(&mut pieces, &mut split, (piece_start, last_solid_end, m));
            piece_start = block_start;
        }
        motif_at = Some(block_start);
        last_solid_end = block_end;
    }
    let (Some(last_motif), false) = (motif_at, pieces.is_empty()) else {
        emit(k0, k1, score);
        return;
    };
    push(&mut pieces, &mut split, (piece_start, k1, last_motif));
    let score_of = |a: usize, b: usize| {
        if (a, b) == (k0, k1) {
            score
        } else {
            (a..=b)
                .map(|k| {
                    if is_match(k) {
                        MATCH_REWARD
                    } else {
                        -MISMATCH_PENALTY
                    }
                })
                .sum()
        }
    };
    for (index, &(a, b, _, _, first_split)) in pieces.iter().enumerate() {
        emit(a, b, score_of(a, b));
        let end_split = pieces.get(index + 1).map_or(split.len(), |next| next.4);
        if end_split - first_split > 1 {
            for &(sa, sb) in &split[first_split..end_split] {
                emit(sa, sb, score_of(sa, sb));
            }
        }
    }
}

/// Paso 4, segunda mitad: quita el tramo de periodo múltiplo cubierto en al
/// menos la mitad por uno de periodo divisor. Deja `out` ordenado por
/// periodo, inicio y fin descendente. Los trozos de un tramo unido (anidados
/// en él, mismo periodo) no entran en las listas de búsqueda.
fn drop_period_multiples(out: &mut Vec<Interval>) {
    out.sort_by_key(|interval| (interval.period, interval.start, Reverse(interval.end)));
    let max_period = out
        .iter()
        .map(|interval| interval.period)
        .max()
        .unwrap_or(0);
    let mut by_period: Vec<Vec<(usize, usize)>> = vec![Vec::new(); max_period / 2 + 1];
    let mut reach = (0_usize, 0_usize);
    out.retain(|interval| {
        let nested = reach.0 == interval.period && interval.end <= reach.1;
        let length = interval.end - interval.start;
        let redundant = (1..interval.period)
            .filter(|shorter| interval.period.is_multiple_of(*shorter))
            .any(|shorter| {
                let candidates = &by_period[shorter];
                let first = candidates.partition_point(|&(_, end)| end <= interval.start);
                candidates[first..]
                    .iter()
                    .take_while(|&&(start, _)| start < interval.end)
                    .any(|&(start, end)| {
                        let overlap = end
                            .min(interval.end)
                            .saturating_sub(start.max(interval.start));
                        (end - start) * 2 >= length && overlap * 2 >= length
                    })
            });
        if !redundant && !nested {
            reach = (interval.period, interval.end);
            if let Some(list) = by_period.get_mut(interval.period) {
                list.push((interval.start, interval.end));
            }
        }
        !redundant
    });
}

/// Paso 5 (`choose_readings` de `pvc`): de cada tramo unido con trozos
/// anidados (mismo periodo) sobrevive el unido si `joined_passes` lo da por
/// bueno, y si no, sus trozos. `true` para cada tramo que se queda.
fn choose_readings(intervals: &[Interval], joined_passes: impl Fn(&Interval) -> bool) -> Vec<bool> {
    let mut keep = vec![true; intervals.len()];
    let mut order: Vec<usize> = (0..intervals.len()).collect();
    order.sort_by_key(|&index| {
        let interval = &intervals[index];
        (interval.period, interval.start, Reverse(interval.end))
    });
    let mut enclosing: Option<usize> = None;
    let mut inside: Vec<usize> = Vec::new();
    let mut settle = |enclosing: Option<usize>, inside: &mut Vec<usize>| {
        if let (Some(joined), false) = (enclosing, inside.is_empty()) {
            if joined_passes(&intervals[joined]) {
                inside.iter().for_each(|&index| keep[index] = false);
            } else {
                keep[joined] = false;
            }
        }
        inside.clear();
    };
    for index in order {
        let interval = intervals[index];
        let nested = enclosing.is_some_and(|outer| {
            let outer = intervals[outer];
            outer.period == interval.period
                && interval.start >= outer.start
                && interval.end <= outer.end
        });
        if nested {
            inside.push(index);
        } else {
            settle(enclosing, &mut inside);
            enclosing = Some(index);
        }
    }
    settle(enclosing, &mut inside);
    keep
}

/// **Solapes** entre tractos que pasan el paso 7: por prioridad (bases en
/// fase menos un motivo, periodo menor, posición), lo que no pisa a un
/// aceptado se acepta; lo que lo pisa por cada lado como mucho una copia de
/// su motivo se recorta y se vuelve a juzgar. Si no se puede recortar así
/// sin que deje de pasar, y pisa a un solo aceptado sin contenerlo ni estar
/// contenido en él, se recorta **el aceptado** en como mucho una copia de su
/// propio motivo y se juzgan los dos: si pasan ambos, se quedan ambos, sin
/// solaparse (decisión del responsable del 9/11/2026). Lo demás se descarta.
fn resolve_overlaps(
    bases: &[u8],
    candidates: &mut [Judged],
    criteria: &Criteria,
) -> Vec<(usize, usize, usize)> {
    candidates.sort_by_key(|candidate| {
        (
            Reverse(candidate.in_phase.saturating_sub(candidate.period)),
            candidate.period,
            candidate.start,
        )
    });
    let mut accepted: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    for candidate in candidates.iter() {
        let (start, end, period) = (candidate.start, candidate.end, candidate.period);
        // Los aceptados que tocan [start, end): el último que empieza antes
        // de `end` y los que le preceden mientras acaben después de `start`
        // (son disjuntos, así que sus fines crecen con sus inicios).
        let touching: Vec<(usize, usize, usize)> = accepted
            .range(..end)
            .rev()
            .take_while(|(_, (other_end, _))| *other_end > start)
            .map(|(&other_start, &(other_end, other_period))| {
                (other_start, other_end, other_period)
            })
            .collect();
        if touching.is_empty() {
            accepted.insert(start, (end, period));
            continue;
        }
        if let Some(own) = trim_candidate(bases, (start, end, period), &touching, criteria) {
            accepted.insert(own.start, (own.end, period));
            continue;
        }
        if let [other] = touching.as_slice()
            && let Some((kept, trimmed)) =
                trim_accepted(bases, (start, end, period), *other, criteria)
        {
            accepted.remove(&other.0);
            accepted.insert(trimmed.start, (trimmed.end, other.2));
            accepted.insert(kept.start, (kept.end, period));
        }
    }
    accepted
        .into_iter()
        .map(|(start, (end, period))| (start, end, period))
        .collect()
}

/// Recorta el candidato `(inicio, fin, periodo)` por cada lado que pisa a
/// un aceptado de `touching`, como mucho una copia de su motivo, y lo vuelve
/// a juzgar. `None` si contiene a un aceptado o está contenido en él, si
/// pisa más de una copia o si recortado deja de pasar.
fn trim_candidate(
    bases: &[u8],
    (start, end, period): (usize, usize, usize),
    touching: &[(usize, usize, usize)],
    criteria: &Criteria,
) -> Option<Judged> {
    let mut new_start = start;
    let mut new_end = end;
    for &(other_start, other_end, _) in touching {
        if other_start <= start && other_end >= end || other_start >= start && other_end <= end {
            return None;
        }
        if other_start < start {
            // Pisa por la izquierda.
            if other_end - start > period {
                return None;
            }
            new_start = new_start.max(other_end);
        } else {
            // Pisa por la derecha.
            if end - other_start > period {
                return None;
            }
            new_end = new_end.min(other_start);
        }
    }
    judge(bases, new_start, new_end, period, criteria)
}

/// La alternativa del 9/11/2026: recorta el aceptado `other` (inicio, fin,
/// periodo) por el lado que pisa al candidato, como mucho una copia de su
/// propio motivo, y juzga los dos. Devuelve `(candidato, aceptado
/// recortado)` si pasan ambos; `None` si no, y el aceptado se queda como
/// estaba.
fn trim_accepted(
    bases: &[u8],
    (start, end, period): (usize, usize, usize),
    (other_start, other_end, other_period): (usize, usize, usize),
    criteria: &Criteria,
) -> Option<(Judged, Judged)> {
    // Defensiva: ninguna prueba la ejercita (quitarla no hace fallar la
    // batería). Un tracto contenido en otro de distinto periodo llegaría
    // aquí, y sin ella la resta de `lost` se desbordaría.
    if other_start <= start && other_end >= end || other_start >= start && other_end <= end {
        return None;
    }
    let (trimmed_start, trimmed_end) = if other_start < start {
        // El aceptado está a la izquierda: pierde su final.
        (other_start, start)
    } else {
        // El aceptado está a la derecha: pierde su principio.
        (end, other_end)
    };
    let lost = (other_end - other_start) - (trimmed_end - trimmed_start);
    if lost > other_period {
        return None;
    }
    let trimmed = judge(bases, trimmed_start, trimmed_end, other_period, criteria)?;
    let kept = judge(bases, start, end, period, criteria)?;
    // Implicada por la construcción: `judge` solo estrecha su tramo, y los
    // dos tramos ya son disjuntos. Se conserva por si eso cambia.
    (kept.end <= trimmed.start || trimmed.end <= kept.start).then_some((kept, trimmed))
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

    /// Un tracto puro se recorta a copias completas, como en `pvc`
    /// (`minimal_trim`): la `C` final de `(CA)×10 C` no es tracto.
    #[test]
    fn a_pure_tract_is_found_trimmed_to_whole_copies() {
        let bases = with_flanks(&format!("{}C", "CA".repeat(10)));
        assert_eq!(found(&bases), [(1, 21, "CA".to_owned())]);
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
        // Una N nunca concuerda: una tira de N no es homopolímero.
        assert!(found(format!("G{}G", "N".repeat(20)).as_bytes()).is_empty());
    }

    /// **Una N corta la repetición** (decisión del responsable del
    /// 13/11/2026, hallazgo M1 de la revisión de cierre). El `(CA)×n` con una
    /// N en medio de la reproducción del revisor salía como un solo tracto
    /// con la N dentro (`pvc` la puntúa como un fallo que lo de alrededor
    /// compensa), y la verdad no se podía releer. Ahora ningún tracto lleva
    /// una N, y cada lado se juzga por su cuenta: lo que se detecta es
    /// exactamente lo que se detecta en el tramo de cada lado solo, con sus
    /// coordenadas desplazadas.
    #[test]
    fn an_n_inside_a_repeat_cuts_it_and_each_side_is_judged_alone() {
        let bases = b"GATTACAGATCGTCACACACACACACACACACNCACACACACACACACACATGGATCCATGCAGT";
        let n = bases.iter().position(|base| *base == b'N').unwrap();
        let tracts = found(bases);
        assert!(
            tracts.iter().all(|(start, end, _)| *end <= n || *start > n),
            "{tracts:?}"
        );
        let mut expected = found(&bases[..n]);
        expected.extend(
            found(&bases[n + 1..])
                .into_iter()
                .map(|(start, end, motif)| (start + n + 1, end + n + 1, motif)),
        );
        assert_eq!(tracts, expected);
        // A la izquierda queda un `(CA)×9` con la `C` final de flanco; a la
        // derecha, lo pegado a la N no tiene flanco.
        assert_eq!(tracts, [(13, 31, "CA".to_owned())]);
    }

    /// Los tractos que quedan **después** de una N salen en su posición de la
    /// secuencia, no en la de su tramo: tras una N sola, tras dos N seguidas
    /// (que dejan un tramo vacío entre ellas) y con una N en la primera y
    /// en la última base. Las posiciones van escritas a mano (base 0,
    /// semiabiertas), así que un desplazamiento mal llevado de un tramo al
    /// siguiente, por una base de menos o de más por cada N, cambia los tres
    /// tractos (y su motivo, que se lee de la secuencia).
    #[test]
    fn tracts_after_an_n_keep_their_position_in_the_sequence() {
        let mut bases = b"NT".to_vec(); // 0-1
        bases.extend_from_slice(&b"CA".repeat(8)); // 2-17
        bases.extend_from_slice(b"GNG"); // 18-20
        bases.extend_from_slice(&b"AT".repeat(7)); // 21-34
        bases.extend_from_slice(b"CNNC"); // 35-38
        bases.extend_from_slice(&b"A".repeat(10)); // 39-48
        bases.extend_from_slice(b"GN"); // 49-50
        assert_eq!(
            found(&bases),
            [
                (2, 18, "CA".to_owned()),
                (21, 35, "AT".to_owned()),
                (39, 49, "A".to_owned()),
            ]
        );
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

    /// Caso límite 30: `(CA)×10 A×12` comparten la última `A` del `(CA)×10`
    /// (en `pvc`, un agrupamiento). El homopolímero se recorta a la parte que
    /// no pisa y se vuelve a juzgar: salen los dos.
    #[test]
    fn microsatellites_sharing_a_boundary_base_are_both_kept() {
        let bases = with_flanks(&format!("{}{}", "CA".repeat(10), "A".repeat(12)));
        assert_eq!(
            found(&bases),
            [(1, 21, "CA".to_owned()), (21, 33, "A".to_owned())]
        );
        // Con A×7 detrás, el homopolímero de 8 que incluye la A compartida
        // se quedaría en 7: se recorta en su lugar una copia del `(CA)×10`
        // (regla del 9/11/2026) y salen `(CA)×9` y `A×8`.
        let bases = with_flanks(&format!("{}{}", "CA".repeat(10), "A".repeat(7)));
        assert_eq!(
            found(&bases),
            [(1, 19, "CA".to_owned()), (20, 28, "A".to_owned())]
        );
        // Con `(CA)×6` delante, recortarlo lo dejaría en 5 copias: sale como
        // antes de esa regla, solo el `(CA)×6`.
        let bases = with_flanks(&format!("{}{}", "CA".repeat(6), "A".repeat(7)));
        assert_eq!(found(&bases), [(1, 13, "CA".to_owned())]);
    }

    /// Regla de solapes del 9/11/2026: `A×8` seguido de `(AT)×7` que
    /// empieza en su última `A`. El `(AT)×7` tiene prioridad y el `A×8`
    /// recortado se quedaría en 7; antes se perdía. Ahora se recorta una
    /// copia del `(AT)×7` y salen los dos, sin solaparse: `A×8` y `(TA)×6`.
    /// Con `(AT)×6` recortarlo lo deja en 5 copias y sale como antes, solo
    /// el dinucleótido. Muere contra la regla anterior (el primer caso daría
    /// solo el dinucleótido).
    #[test]
    fn an_overlap_trims_the_stronger_tract_when_the_weaker_would_fall() {
        let bases = format!("GC{}{}GC", "A".repeat(7), "AT".repeat(7));
        assert_eq!(
            found(bases.as_bytes()),
            [(2, 10, "A".to_owned()), (10, 22, "TA".to_owned())]
        );
        let bases = format!("GC{}{}GC", "A".repeat(7), "AT".repeat(6));
        assert_eq!(found(bases.as_bytes()), [(9, 21, "AT".to_owned())]);
    }

    /// La regla del 9/11/2026 recorta al de mayor prioridad **como mucho una
    /// copia**. En este trozo de tomate (posiciones 221860 a 221928 de la
    /// muestra de 960 kb), un `(AATA)×6` pisa en 3 bases a un `(AT)×22`:
    /// recortado se queda en 5 copias, y quitar 3 bases al `(AT)×22` serían
    /// más de una copia suya, así que sale solo el dinucleótido (en `pvc`,
    /// un agrupamiento). Muere si se permite recortar más de una copia (salen
    /// `(AATA)×6` y `(TA)×20`).
    #[test]
    fn the_stronger_tract_loses_at_most_one_copy() {
        let bases = b"ACAATAAATAAATAAATAAATAAATATATATATATATATATATATATATATAAATATATATATATATGC";
        assert_eq!(found(bases), [(23, 67, "AT".to_owned())]);
    }

    /// Caso límite 32, con el detector de `pvc` (fase ratificada por el
    /// responsable el 9/11/2026): el motivo se lee en la primera base del
    /// segmento. Tras `A×6`, el `(GA)×10` sale como `(AG)×10` desde la última
    /// `A` (como en `pvc`). Tras `A×8`, los dos tramos se pisan en esa `A` (en
    /// `pvc`, un agrupamiento); recortar el homopolímero lo dejaría en 7, así
    /// que se recorta una copia del dinucleótido (regla de solapes del
    /// 9/11/2026) y salen `A×8` y `(GA)×9`.
    #[test]
    fn the_motif_phase_is_the_one_pvc_reads() {
        let bases = format!("T{}{}C", "A".repeat(6), "GA".repeat(10));
        assert_eq!(found(bases.as_bytes()), [(6, 26, "AG".to_owned())]);
        let bases = format!("C{}{}C", "A".repeat(8), "GA".repeat(10));
        assert_eq!(
            found(bases.as_bytes()),
            [(1, 9, "A".to_owned()), (9, 27, "GA".to_owned())]
        );
        // Un `(CA)×6` precedido de `AC` sale en su fase, sin la `A` suelta.
        let bases = format!("TAC{}TT", "CA".repeat(6));
        assert_eq!(found(bases.as_bytes()), [(3, 15, "CA".to_owned())]);
    }

    /// Caso límite 31, ya no es un límite (F1-SSR-01 desde la entrega 2b):
    /// una interrupción por **sustitución** queda dentro del tracto (un locus
    /// de pureza 25/26); una por **inserción** desplaza la fase, la pureza en
    /// fase fija baja a 0,52 y el tramo deja de ser microsatélite, sin
    /// trozos. Muere contra una pureza que no sea en fase fija (la fracción
    /// de bases iguales a la de un motivo atrás pasa de 0,9 y aceptaría el
    /// tramo con la inserción). Un tramo corto entre dos tiras largas de otro
    /// motivo no se une a ellas: `T×10 (CA)×3 T×10` da las dos tiras.
    #[test]
    fn a_substitution_stays_inside_and_an_insertion_ends_the_tract() {
        let bases = with_flanks(&format!("{}TA{}", "CA".repeat(6), "CA".repeat(6)));
        assert_eq!(found(&bases), [(1, 27, "CA".to_owned())]);
        let bases = with_flanks(&format!("{}T{}", "CA".repeat(8), "CA".repeat(8)));
        assert_eq!(found(&bases), []);
        // Un homopolímero con una base cambiada: un locus de pureza 20/21.
        let bases = with_flanks(&format!("{}C{}", "A".repeat(10), "A".repeat(10)));
        assert_eq!(found(&bases), [(1, 22, "A".to_owned())]);
        let bases = with_flanks(&format!(
            "{}{}{}",
            "T".repeat(10),
            "CA".repeat(3),
            "T".repeat(10)
        ));
        assert_eq!(
            found(&bases),
            [(1, 11, "T".to_owned()), (17, 27, "T".to_owned())]
        );
    }

    /// Corte donde cambia el motivo: dos repeticiones pegadas de motivos
    /// distintos salen como dos tractos. Sin el corte, el segmento de
    /// puntuación máxima las une, la pureza (0,5) lo rechaza y no sale
    /// ninguna.
    #[test]
    fn abutting_repeats_of_different_motifs_are_split() {
        let bases = with_flanks(&format!("{}{}", "A".repeat(12), "T".repeat(12)));
        assert_eq!(
            found(&bases),
            [(1, 13, "A".to_owned()), (13, 25, "T".to_owned())]
        );
        let bases = format!("T{}{}C", "CA".repeat(10), "GT".repeat(10));
        assert_eq!(
            found(bases.as_bytes()),
            [(1, 21, "CA".to_owned()), (21, 41, "GT".to_owned())]
        );
    }

    /// Un tramo corto de otro motivo **dentro** de una repetición se
    /// absorbe: `(AT)×4 A (CA)×2 (TA)×4 T` es un `AT` de pureza 0,9. Sin la
    /// absorción salen tres trozos por debajo del mínimo y ningún tracto.
    #[test]
    fn a_short_run_of_another_motif_inside_a_repeat_is_absorbed() {
        let bases = with_flanks("ATATATATACACATATATAT");
        assert_eq!(found(&bases), [(1, 21, "AT".to_owned())]);
    }

    /// Las dos lecturas de un tramo unido: `(AT)×6 (AC)×9 (AT)×6` se absorbe
    /// a la tolerancia de la puntuación (pureza 33/42 ≥ 7/9), pero no llega
    /// a la pureza 0,8: sobreviven los trozos, que pasan cada uno. Muere si
    /// el unido se queda siempre (se rechaza por pureza y no sale nada).
    #[test]
    fn a_joined_tract_below_the_purity_floor_leaves_its_pieces() {
        let bases = with_flanks(&format!(
            "{}{}{}",
            "AT".repeat(6),
            "AC".repeat(9),
            "AT".repeat(6)
        ));
        assert_eq!(
            found(&bases),
            [
                (1, 13, "AT".to_owned()),
                (13, 31, "AC".to_owned()),
                (31, 43, "AT".to_owned())
            ]
        );
    }

    /// Un solo periodo por tracto: un `(TG)n` descuidado (secuencia al azar
    /// con interrupciones `TTTG`, como la da `pvc`: `TG` de 10 copias y
    /// pureza 0,95) también se lee con periodo 6 (`GTTTGT`), más largo y con
    /// más bases en fase. El tramo de periodo múltiplo cubierto en al menos
    /// la mitad por el de periodo divisor se descarta antes de los solapes;
    /// sin ese paso ganaría el de periodo 6.
    #[test]
    fn a_period_multiple_reading_of_the_same_tract_is_dropped() {
        let bases =
            b"AACTATAGACACACGGCCCAGTTTGTGTTTGTGTGTGTGTTTGTGTGTGTTTGTGTTTGTGTGTTGGTTCCTCCCGTCGGTGAG";
        assert_eq!(found(bases), [(29, 49, "TG".to_owned())]);
    }

    /// El recorte de `minimal_trim`: dos copias seguidas del motivo en cada
    /// extremo, a no más de tres motivos (o media longitud) del borde.
    #[test]
    fn minimal_trim_cuts_to_two_clean_copies_at_each_end() {
        assert_eq!(minimal_trim(b"CACACACAC", b"CA"), Some((0, 8)));
        assert_eq!(minimal_trim(b"CTCACACACA", b"CT"), None);
        assert_eq!(minimal_trim(b"CACTCACACACA", b"CA"), Some((4, 12)));
        // Exactamente dos copias no tienen corte (`pvc` exige algo más).
        assert_eq!(minimal_trim(b"CACA", b"CA"), None);
    }

    /// Ruzzo y Tompa: los segmentos de puntuación máxima coinciden con la
    /// definición por fuerza bruta en sucesiones pequeñas de +2 y −7.
    #[test]
    fn maximal_scoring_segments_match_brute_force() {
        fn brute(scores: &[i64]) -> Vec<(usize, usize, i64)> {
            let sum = |i: usize, j: usize| scores[i..=j].iter().sum::<i64>();
            let n = scores.len();
            let good: Vec<(usize, usize)> = (0..n)
                .flat_map(|i| (i..n).map(move |j| (i, j)))
                .filter(|&(i, j)| {
                    sum(i, j) > 0
                        && (i..=j)
                            .all(|a| (a..=j).all(|b| (a, b) == (i, j) || sum(a, b) < sum(i, j)))
                })
                .collect();
            good.iter()
                .filter(|&&(i, j)| {
                    !good
                        .iter()
                        .any(|&(a, b)| (a, b) != (i, j) && a <= i && j <= b)
                })
                .map(|&(i, j)| (i, j, sum(i, j)))
                .collect()
        }
        let mut state = 12345_u64;
        for _ in 0..300 {
            let length = (state % 18) as usize + 1;
            let scores: Vec<i64> = (0..length)
                .map(|_| {
                    state = state
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    if state >> 62 == 0 { -7 } else { 2 }
                })
                .collect();
            let mut got = Vec::new();
            maximal_scoring_segments(scores.iter().copied(), |a, b, s| got.push((a, b, s)));
            got.sort_unstable();
            assert_eq!(got, brute(&scores), "{scores:?}");
        }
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
