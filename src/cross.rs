//! Cruces de la versión 3: meiosis, grupos de herencia y tramos de
//! procedencia (`design/especificaciones-version-3-0.1.md`, secciones 3 a 8).
//!
//! **Un descendiente son solo tramos.** Cada copia de cada individuo de un
//! cruce es, por secuencia, una lista de tramos seguidos que cubren la
//! secuencia entera; cada tramo dice de qué copia de qué parental del cruce
//! viene (su índice global de copia, `columna × 2 + copia`, el mismo de las
//! columnas del VCF). Las generaciones intermedias no se guardan: un gameto
//! de la planta F1 recorta los tramos de la F1, que ya apuntan a los
//! parentales (V3-MEI-06). Los alelos se toman después, locus a locus, de
//! la copia parental del tramo que contiene el locus ([`source_at`]).
//!
//! **La meiosis** (V3-MEI-01 a V3-MEI-03): para cada gameto y secuencia, de
//! su propio flujo, un número de entrecruzamientos de Poisson con media la
//! longitud en Morgan (la tasa por los `L − 1` huecos), sus posiciones
//! uniformes entre los huecos, con repetición, y la copia con que empieza,
//! cada una con probabilidad ½. Sin interferencia; cada secuencia es un
//! cromosoma.
//!
//! **Los grupos de herencia** (V3-HER-01 a V3-HER-03, para los loci): los
//! tramos de registro de todos los loci del escenario
//! ([`crate::structural::locus_spans`]) unidos cuando se pisan o se tocan.
//! Un entrecruzamiento que cae dentro de un grupo se desplaza a su final; si
//! ese final es el de la secuencia, desaparece y se cuenta como descartado.
//! Dos entrecruzamientos en el mismo hueco se anulan. Así ningún grupo queda
//! partido y ningún registro de un descendiente mezcla dos copias.
//!
//! **Las semillas** (V3-SEM-01): cada gameto y secuencia sortea del flujo
//! `("meiosis", [cruce, número, generación, posición, secuencia])`. El
//! número es el del descendiente dentro del cruce (`"1"`, `"2"`…), nunca su
//! nombre, y `"F1"` para la planta F1; la generación es la filial del
//! individuo que forman los dos gametos (1 para la F1, 2 para la F2); la
//! posición, `"1"` o `"2"`, la del gameto en el individuo, nunca el nombre
//! del parental.

use crate::config::{Cross, Design};
use crate::rng::{RootSeed, WordSource, poisson, uniform_below};

/// Un tramo de una copia sobre una secuencia: las bases `[start, end)` (base
/// 0) vienen de la copia global `source` (`columna × ploidía + copia`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Segment {
    pub start: usize,
    pub end: usize,
    pub source: u32,
}

/// Los tramos de una copia: por secuencia, en orden, seguidos y sin huecos,
/// cubriendo la secuencia entera; dos seguidos nunca tienen el mismo origen.
pub type Segments = Vec<Vec<Segment>>;

/// La copia global de la que viene la base `pos` de la secuencia `seq`.
#[must_use]
pub fn source_at(segments: &Segments, seq: usize, pos: usize) -> u32 {
    let tracts = &segments[seq];
    let index = tracts.partition_point(|segment| segment.end <= pos);
    tracts[index].source
}

/// Los grupos de herencia de cada secuencia, `[inicio, fin)` en base 0, en
/// orden y separados (ni se pisan ni se tocan). Solo se guardan los de dos
/// bases o más: dentro de uno de una base no cabe ningún hueco.
#[derive(Clone, Debug, Default)]
pub struct Groups {
    by_sequence: Vec<Vec<(usize, usize)>>,
}

impl Groups {
    /// Une los tramos de registro `(secuencia, inicio, fin)` de los loci
    /// cuando se pisan o se tocan, de forma transitiva (V3-HER-01).
    #[must_use]
    pub fn from_spans(spans: &[(usize, usize, usize)], sequences: usize) -> Self {
        let mut sorted = spans.to_vec();
        sorted.sort_unstable();
        let mut by_sequence: Vec<Vec<(usize, usize)>> = vec![Vec::new(); sequences];
        let mut open: Option<(usize, usize, usize)> = None;
        let close = |group: (usize, usize, usize), out: &mut Vec<Vec<(usize, usize)>>| {
            if group.2 - group.1 >= 2 {
                out[group.0].push((group.1, group.2));
            }
        };
        for (seq, start, end) in sorted {
            open = match open {
                Some((open_seq, open_start, open_end)) if open_seq == seq && start <= open_end => {
                    Some((seq, open_start, open_end.max(end)))
                }
                Some(group) => {
                    close(group, &mut by_sequence);
                    Some((seq, start, end))
                }
                None => Some((seq, start, end)),
            };
        }
        if let Some(group) = open {
            close(group, &mut by_sequence);
        }
        Self { by_sequence }
    }

    /// Los grupos de la secuencia `seq`.
    #[must_use]
    pub fn of(&self, seq: usize) -> &[(usize, usize)] {
        self.by_sequence.get(seq).map_or(&[], Vec::as_slice)
    }
}

/// Recuentos de entrecruzamientos de un conjunto de meiosis
/// (V3-HER-02 y V3-VER-04): los sorteados, los desplazados al final de un
/// grupo que siguen dentro de la secuencia y los que, desplazados, pasan de
/// su última base y desaparecen. Dos que se anulan en el mismo hueco cuentan
/// como sorteados y nada más.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub drawn: u64,
    pub shifted: u64,
    pub discarded: u64,
}

/// **Los entrecruzamientos de un gameto en una secuencia** de `length`
/// bases (V3-MEI-01 y V3-HER-02), de `rng`, en este orden: el número, de
/// Poisson con media `rate × (length − 1)`; la posición de cada uno, un
/// hueco uniforme entre `1` y `length − 1` (el hueco `g` va entre las bases
/// `g − 1` y `g`, base 0: la base `g` ya es de la otra copia); y la copia
/// con que empieza el gameto, 0 o 1. Cada posición que cae dentro de un
/// grupo de `groups` (`inicio < g < fin`) se desplaza a su final, y si ese
/// final es el de la secuencia, se descarta. Devuelve la copia inicial y los
/// huecos que quedan, en orden, sin los que se anulan por parejas.
pub fn crossovers(
    rng: &mut impl WordSource,
    length: usize,
    rate: f64,
    groups: &[(usize, usize)],
    counts: &mut Counts,
) -> Result<(usize, Vec<usize>), String> {
    let gaps = length.saturating_sub(1);
    let drawn = poisson(rng, rate * gaps as f64)?;
    let mut cuts = Vec::with_capacity(usize::try_from(drawn).unwrap_or(0));
    for _ in 0..drawn {
        cuts.push(1 + uniform_below(rng, gaps as u64) as usize);
    }
    let first = uniform_below(rng, 2) as usize;
    counts.drawn += drawn;
    let mut kept = Vec::with_capacity(cuts.len());
    for cut in cuts {
        let index = groups.partition_point(|(start, _)| *start < cut);
        match index.checked_sub(1).map(|i| groups[i]) {
            Some((_, end)) if cut < end => {
                if end >= length {
                    counts.discarded += 1;
                } else {
                    counts.shifted += 1;
                    kept.push(end);
                }
            }
            _ => kept.push(cut),
        }
    }
    kept.sort_unstable();
    // Dos en el mismo hueco se anulan: queda uno si hay un número impar. El
    // gameto saldría igual sin anularlos (dos cambios de copia en el mismo
    // hueco se deshacen); así la lista es la de los bordes reales, y solo lo
    // vigila la prueba unitaria.
    let mut cuts: Vec<usize> = Vec::with_capacity(kept.len());
    for cut in kept {
        if cuts.last() == Some(&cut) {
            cuts.pop();
        } else {
            cuts.push(cut);
        }
    }
    Ok((first, cuts))
}

/// El gameto de una secuencia de `length` bases: desde la copia `first` del
/// individuo `parent`, cambiando de copia en cada hueco de `cuts`.
#[must_use]
pub fn gamete(
    parent: [&[Segment]; 2],
    length: usize,
    first: usize,
    cuts: &[usize],
) -> Vec<Segment> {
    let mut out: Vec<Segment> = Vec::new();
    let mut copy = first;
    let mut from = 0;
    // Un cursor por copia: los intervalos avanzan, así que cada tramo del
    // parental se visita una vez por intervalo que lo pisa, y no todos los
    // tramos en cada intervalo.
    let mut next = [0_usize; 2];
    for &to in cuts.iter().chain(std::iter::once(&length)) {
        let tracts = parent[copy];
        let mut index = next[copy];
        while index < tracts.len() && tracts[index].end <= from {
            index += 1;
        }
        while index < tracts.len() && tracts[index].start < to {
            let segment = tracts[index];
            let start = segment.start.max(from);
            let end = segment.end.min(to);
            if start < end {
                match out.last_mut() {
                    Some(last) if last.source == segment.source && last.end == start => {
                        last.end = end;
                    }
                    _ => out.push(Segment {
                        start,
                        end,
                        source: segment.source,
                    }),
                }
            }
            if segment.end > to {
                break;
            }
            index += 1;
        }
        next[copy] = index;
        from = to;
        copy = 1 - copy;
    }
    out
}

/// Un individuo de un cruce: su nombre, el cruce y sus dos copias.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Member {
    pub id: String,
    pub cross: usize,
    pub copies: [Segments; 2],
}

/// Lo realizado en un cruce, para `scenario.json` (V3-VER-04): los
/// entrecruzamientos de la meiosis de la planta F1 (sin planta, `None`) y
/// los de cada generación, `(generación, recuentos)`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Report {
    pub plant: Option<Counts>,
    pub generations: Vec<(u32, Counts)>,
}

/// Lo que comparten las meiosis de un escenario.
pub struct Meiosis<'a> {
    pub seed: RootSeed,
    /// Identificador y longitud de cada secuencia de la referencia.
    pub sequences: &'a [(String, usize)],
    pub groups: &'a Groups,
    pub ploidy: usize,
}

impl Meiosis<'_> {
    /// Los tramos de la copia `copy` de un individuo de `[[populations]]`
    /// en la columna `column`: un solo tramo por secuencia.
    fn founder(&self, column: usize, copy: usize) -> Segments {
        let source = u32::try_from(column * self.ploidy + copy).expect("copy index fits u32");
        self.sequences
            .iter()
            .map(|(_, length)| {
                vec![Segment {
                    start: 0,
                    end: *length,
                    source,
                }]
            })
            .collect()
    }

    /// El gameto de posición `position` (1 o 2) del individuo número
    /// `number` de la generación `generation` del cruce `cross`, formado por
    /// el individuo `parent` (V3-SEM-01).
    fn gamete(
        &self,
        cross: &Cross,
        number: &str,
        generation: u32,
        position: &str,
        parent: &[Segments; 2],
        counts: &mut Counts,
    ) -> Result<Segments, String> {
        let generation = generation.to_string();
        let mut out = Vec::with_capacity(self.sequences.len());
        for (seq, (id, length)) in self.sequences.iter().enumerate() {
            let mut rng = self
                .seed
                .stream("meiosis", &[&cross.id, number, &generation, position, id]);
            let (first, cuts) = crossovers(
                &mut rng,
                *length,
                cross.recombination_rate,
                self.groups.of(seq),
                counts,
            )?;
            out.push(gamete(
                [&parent[0][seq], &parent[1][seq]],
                *length,
                first,
                &cuts,
            ));
        }
        Ok(out)
    }

    /// **Los individuos de un cruce** en el orden de V3-NOM-03 y lo
    /// realizado. `parents` son las columnas de A y B. En `f1`, el
    /// descendiente `n` es un gameto de A (copia 1) y uno de B (copia 2), de
    /// la generación 1. En `f2`, la planta F1 se forma así con el número
    /// `"F1"`, y el descendiente `n` son dos gametos suyos de la generación 2
    /// (V3-CRU-03).
    pub fn cross(
        &self,
        index: usize,
        cross: &Cross,
        parents: [usize; 2],
    ) -> Result<(Vec<Member>, Report), String> {
        let a = [self.founder(parents[0], 0), self.founder(parents[0], 1)];
        let b = [self.founder(parents[1], 0), self.founder(parents[1], 1)];
        let mut members = Vec::with_capacity(cross.individuals.len());
        let mut report = Report::default();
        let mut names = cross.individuals.iter();
        let member = |copies: [Segments; 2], names: &mut std::slice::Iter<'_, String>| Member {
            id: names.next().expect("one name per individual").clone(),
            cross: index,
            copies,
        };
        match cross.design {
            Design::F1 => {
                let mut counts = Counts::default();
                for n in 1..=cross.size {
                    let number = n.to_string();
                    let copies = [
                        self.gamete(cross, &number, 1, "1", &a, &mut counts)?,
                        self.gamete(cross, &number, 1, "2", &b, &mut counts)?,
                    ];
                    members.push(member(copies, &mut names));
                }
                report.generations.push((1, counts));
            }
            Design::F2 => {
                let mut plant_counts = Counts::default();
                let plant = [
                    self.gamete(cross, "F1", 1, "1", &a, &mut plant_counts)?,
                    self.gamete(cross, "F1", 1, "2", &b, &mut plant_counts)?,
                ];
                report.plant = Some(plant_counts);
                let mut counts = Counts::default();
                let mut descendants = Vec::with_capacity(cross.size);
                for n in 1..=cross.size {
                    let number = n.to_string();
                    descendants.push([
                        self.gamete(cross, &number, 2, "1", &plant, &mut counts)?,
                        self.gamete(cross, &number, 2, "2", &plant, &mut counts)?,
                    ]);
                }
                members.push(member(plant, &mut names));
                for copies in descendants {
                    members.push(member(copies, &mut names));
                }
                report.generations.push((2, counts));
            }
        }
        Ok((members, report))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Una fuente de palabras fija, para comprobar los sorteos uno a uno.
    struct Words(Vec<u64>, usize);

    impl WordSource for Words {
        fn next_word(&mut self) -> u64 {
            let word = self.0[self.1];
            self.1 += 1;
            word
        }
    }

    fn segment(start: usize, end: usize, source: u32) -> Segment {
        Segment { start, end, source }
    }

    /// La palabra que da el hueco `gap` en `uniform_below(rng, 9)`, el
    /// sorteo de una posición en una secuencia de 10 bases: grande, para no
    /// caer en la zona de rechazo.
    fn gap_word(gap: u64) -> u64 {
        9 * (1 << 40) + gap - 1
    }

    /// Los tramos que se pisan o se tocan forman un solo grupo, de forma
    /// transitiva; los de una base no se guardan; los que dejan una base
    /// entre medias no se unen. Muere si «se tocan» se cambia por «se
    /// pisan» (`start < open_end`): `[2, 4)` y `[4, 6)` saldrían separados.
    #[test]
    fn spans_that_overlap_or_touch_form_one_group() {
        let spans = [
            (0, 4, 6),
            (0, 2, 4),
            (0, 5, 9),
            (0, 10, 11),
            (0, 12, 14),
            (1, 0, 1),
            (1, 1, 2),
            (1, 7, 8),
        ];
        let groups = Groups::from_spans(&spans, 2);
        assert_eq!(groups.of(0), [(2, 9), (12, 14)]);
        assert_eq!(groups.of(1), [(0, 2)]);
        assert!(groups.of(5).is_empty());
    }

    /// El desplazamiento y el descarte (V3-HER-02): con un grupo `[3, 7)`
    /// en una secuencia de 10 bases y otro `[8, 10)` que llega al final, los
    /// huecos 4, 5 y 6 se desplazan al 7, el 9 se descarta y el 3, el 7 y el
    /// 8 (en los bordes) se quedan. Los sorteos, uno a uno: el número de
    /// Poisson (media 9 × 1, con productos de uniformes), las posiciones y la
    /// copia inicial.
    #[test]
    fn crossovers_inside_a_group_move_to_its_end_or_vanish_at_the_last_base() {
        let groups = [(3, 7), (8, 10)];
        let cases: [(usize, Option<usize>, u64, u64); 7] = [
            (3, Some(3), 0, 0),
            (4, Some(7), 1, 0),
            (6, Some(7), 1, 0),
            (7, Some(7), 0, 0),
            (8, Some(8), 0, 0),
            (9, None, 0, 1),
            (1, Some(1), 0, 0),
        ];
        for (gap, expected, shifted, discarded) in cases {
            // Un entrecruzamiento: el primer producto de uniformes (cerca
            // de 1) no baja de e^(−9); el segundo (cerca de 0), sí.
            let words = vec![u64::MAX, 0, gap_word(gap as u64), u64::MAX];
            let mut counts = Counts::default();
            let (first, cuts) =
                crossovers(&mut Words(words, 0), 10, 1.0, &groups, &mut counts).unwrap();
            assert_eq!(first, 1, "{gap}");
            assert_eq!(cuts, expected.into_iter().collect::<Vec<_>>(), "{gap}");
            assert_eq!(
                counts,
                Counts {
                    drawn: 1,
                    shifted,
                    discarded
                },
                "{gap}"
            );
        }
    }

    /// Dos entrecruzamientos en el mismo hueco, o desplazados al mismo
    /// borde, se anulan; tres dejan uno. Muere si no se anulan.
    #[test]
    fn crossovers_in_the_same_gap_cancel_in_pairs() {
        let groups = [(3, 7)];
        let draw = |gaps: &[u64]| {
            // `gaps.len()` productos por encima de e^(−λ) y uno por debajo.
            let mut words = vec![u64::MAX; gaps.len()];
            words.push(0);
            words.extend(gaps.iter().map(|g| gap_word(*g)));
            words.push(0);
            let mut counts = Counts::default();
            let (first, cuts) =
                crossovers(&mut Words(words, 0), 10, 0.5, &groups, &mut counts).unwrap();
            assert_eq!(first, 0);
            (cuts, counts)
        };
        let (cuts, counts) = draw(&[2, 2]);
        assert!(cuts.is_empty());
        assert_eq!(counts.drawn, 2);
        let (cuts, counts) = draw(&[4, 6]);
        assert!(cuts.is_empty(), "{cuts:?}");
        assert_eq!(counts.shifted, 2);
        let (cuts, _) = draw(&[5, 2, 7]);
        assert_eq!(cuts, [2]);
        let (cuts, _) = draw(&[2, 8, 2]);
        assert_eq!(cuts, [8]);
    }

    /// Un gameto recorta los tramos de cada copia del individuo y funde los
    /// seguidos del mismo origen; sin entrecruzamientos es la copia inicial
    /// entera.
    #[test]
    fn a_gamete_cuts_and_fuses_the_parent_segments() {
        let first = vec![segment(0, 4, 0), segment(4, 10, 3)];
        let second = vec![segment(0, 6, 1), segment(6, 10, 3)];
        let parent = [first.as_slice(), second.as_slice()];
        assert_eq!(gamete(parent, 10, 1, &[]), second);
        assert_eq!(
            gamete(parent, 10, 0, &[2, 5, 8]),
            [segment(0, 2, 0), segment(2, 5, 1), segment(5, 10, 3)]
        );
    }

    #[test]
    fn source_at_finds_the_segment_of_a_base() {
        let segments: Segments = vec![vec![segment(0, 3, 5), segment(3, 9, 2)]];
        assert_eq!(source_at(&segments, 0, 0), 5);
        assert_eq!(source_at(&segments, 0, 2), 5);
        assert_eq!(source_at(&segments, 0, 3), 2);
        assert_eq!(source_at(&segments, 0, 8), 2);
    }
}
