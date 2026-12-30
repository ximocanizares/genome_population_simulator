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
//! **El mapa** (V3-MEI-05): con `recombination_map`, la longitud en Morgan
//! es la suma de la tasa en los `L − 1` huecos, y cada posición se sortea
//! según la distribución acumulada del mapa ([`MapRates`]). El hueco `g`
//! (entre las bases `g − 1` y `g`, base 0) toma la tasa del tramo del mapa
//! que contiene la base `g`, la de la fila que cubre la base `g + 1` en base
//! 1, como msprime con un corte en `g` (cuestión 2); la tasa de la primera
//! base no se usa nunca.
//!
//! **Los diseños** (V3-CRU-03): F2, retrocruce, RIL y DH salen de una sola
//! planta F1, `<id>_F1`. Cada descendiente tiene su propio linaje: cada BC*n*
//! su cadena de plantas BC1, …, BC*n*, y cada RIL su planta F2 y sus
//! autofecundaciones, ninguna publicada. Con purificación (V3-PAR-04), los
//! dobles haploides `<id>_A` y `<id>_B` sustituyen a A y B en el cruce.
//!
//! **Las semillas** (V3-SEM-01 y V3-SEM-02): cada gameto y secuencia sortea
//! del flujo `("meiosis", [cruce, número, generación, posición,
//! secuencia])`, con el identificador del cruce y el de la secuencia, y sin
//! el nombre de ningún individuo:
//!
//! - el **número** es el del descendiente dentro del cruce (`"1"`, `"2"`…,
//!   sin los ceros del nombre), y para todo su linaje (sus plantas BC o
//!   RIL); `"F1"` para la planta F1, y `"A"` y `"B"` para los parentales
//!   purificados, de A y de B (con el mismo parental dos veces, dos flujos y
//!   dos dobles haploides distintos, cuestión 6);
//! - la **generación** es la filial del individuo que forman los gametos:
//!   0 para la purificación (anterior al cruce), 1 para la planta F1 y los
//!   descendientes de `f1`, 2 para los de `f2` y `dh` y para la planta F2 de
//!   una RIL, `g` para la generación F*g* de una RIL (de 3 a `generation`) y
//!   `k + 1` para la planta BC*k* de un retrocruce (de 2 a `backcrosses` +
//!   1);
//! - la **posición**, `"1"` o `"2"`, la del gameto en el individuo que
//!   forma, que es su copia; nunca el nombre del parental. En el retrocruce,
//!   la 1 es el gameto de A; en el DH y en la purificación, el único gameto
//!   es el `"1"`, y la copia 2 es la misma.
//!
//! Ningún número, generación y posición se repite en un cruce, así que
//! cada gameto tiene su flujo. Los de la entrega 26 (F1 y F2) no cambian.

use crate::config::{Cross, Design, MapSequence, Recombination};
use crate::rng::{RootSeed, WordSource, open_unit, poisson, uniform_below};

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

/// La recombinación de una secuencia en una meiosis (V3-MEI-04).
#[derive(Clone, Debug, PartialEq)]
pub enum SequenceRates {
    /// La misma tasa en cada hueco.
    Uniform(f64),
    /// Un mapa.
    Map(MapRates),
}

/// **El mapa de una secuencia**, listo para sortear (V3-MEI-05): los tramos
/// de huecos de tasa positiva y su peso acumulado. Un tramo del mapa que
/// empieza en la base `s` (base 0) y acaba antes de la `e` da los huecos
/// `max(s, 1)..e`: el hueco `g` toma la tasa de la base `g`, y el 0 no es
/// un hueco (cuestión 2).
#[derive(Clone, Debug, PartialEq)]
pub struct MapRates {
    /// Los huecos `[desde, hasta)` de cada tramo de tasa positiva, en orden.
    tracts: Vec<(usize, usize)>,
    /// La suma de los pesos (tasa × huecos) de los tramos hasta cada uno,
    /// incluido.
    cumulative: Vec<f64>,
}

impl MapRates {
    /// Los tramos de un mapa en una secuencia de `length` bases: el que
    /// empieza en la base `starts[i]` (base 0) tiene la tasa `rates[i]` y
    /// llega hasta el siguiente o hasta el final ([`MapSequence`]).
    #[must_use]
    pub fn new(starts: &[u64], rates: &[f64], length: usize) -> Self {
        let mut tracts = Vec::new();
        let mut cumulative = Vec::new();
        let mut total = 0.0;
        for (index, (start, rate)) in starts.iter().zip(rates).enumerate() {
            let from = usize::try_from(*start).unwrap_or(usize::MAX).max(1);
            let to = starts
                .get(index + 1)
                .map_or(length, |next| usize::try_from(*next).unwrap_or(usize::MAX))
                .min(length);
            if to > from && *rate > 0.0 {
                total += rate * (to - from) as f64;
                tracts.push((from, to));
                cumulative.push(total);
            }
        }
        Self { tracts, cumulative }
    }

    /// La longitud genética de la secuencia, en Morgan: la suma de la tasa
    /// en sus huecos.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.cumulative.last().copied().unwrap_or(0.0)
    }

    /// Un hueco sorteado según la distribución acumulada del mapa: el tramo,
    /// con probabilidad proporcional a su peso, y un hueco uniforme dentro
    /// de él. Solo se llama con longitud positiva.
    fn position(&self, rng: &mut impl WordSource) -> usize {
        let target = open_unit(rng) * self.length();
        let index = self
            .cumulative
            .partition_point(|end| *end <= target)
            .min(self.tracts.len() - 1);
        let (from, to) = self.tracts[index];
        from + uniform_below(rng, (to - from) as u64) as usize
    }
}

/// Las tasas de cada secuencia de `sequences` (identificador y longitud)
/// con la recombinación de un cruce. Con mapa, cada secuencia tiene filas:
/// lo comprueba [`crate::config::RecombinationMap::check_reference`].
#[must_use]
pub fn sequence_rates(
    recombination: &Recombination,
    sequences: &[(String, usize)],
) -> Vec<SequenceRates> {
    sequences
        .iter()
        .map(|(id, length)| match recombination {
            Recombination::Uniform(rate) => SequenceRates::Uniform(*rate),
            Recombination::Map(map) => {
                let sequence: &MapSequence =
                    map.sequence(id).expect("checked against the reference");
                SequenceRates::Map(MapRates::new(&sequence.starts, &sequence.rates, *length))
            }
        })
        .collect()
}

/// **Los entrecruzamientos de un gameto en una secuencia** de `length`
/// bases (V3-MEI-01 y V3-HER-02), de `rng`, en este orden: el número, de
/// Poisson con media la longitud en Morgan (`rate × (length − 1)` con la
/// tasa uniforme); la posición de cada uno, un hueco entre `1` y
/// `length − 1`, uniforme o según el mapa (el hueco `g` va entre las bases
/// `g − 1` y `g`, base 0: la base `g` ya es de la otra copia); y la copia
/// con que empieza el gameto, 0 o 1. Cada posición que cae dentro de un
/// grupo de `groups` (`inicio < g < fin`) se desplaza a su final, y si ese
/// final es el de la secuencia, se descarta. Devuelve la copia inicial y los
/// huecos que quedan, en orden, sin los que se anulan por parejas.
pub fn crossovers(
    rng: &mut impl WordSource,
    length: usize,
    rates: &SequenceRates,
    groups: &[(usize, usize)],
    counts: &mut Counts,
) -> Result<(usize, Vec<usize>), String> {
    let gaps = length.saturating_sub(1);
    let (drawn, cuts) = match rates {
        SequenceRates::Uniform(rate) => {
            let drawn = poisson(rng, rate * gaps as f64)?;
            let mut cuts = Vec::with_capacity(usize::try_from(drawn).unwrap_or(0));
            for _ in 0..drawn {
                cuts.push(1 + uniform_below(rng, gaps as u64) as usize);
            }
            (drawn, cuts)
        }
        SequenceRates::Map(map) => {
            let drawn = poisson(rng, map.length())?;
            let mut cuts = Vec::with_capacity(usize::try_from(drawn).unwrap_or(0));
            for _ in 0..drawn {
                cuts.push(map.position(rng));
            }
            (drawn, cuts)
        }
    };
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
    /// De dónde salen los alelos: tramos con la copia global de un
    /// individuo de `[[populations]]`.
    pub copies: [Segments; 2],
    /// Con purificación, la procedencia de un individuo que desciende de
    /// los purificados (V3-VER-03 y cuestión 7): tramos cuyo origen es `0`
    /// para `<id>_A` y `1` para `<id>_B`, siempre su copia 1, fundidos
    /// cuando siguen al mismo. `None` sin purificación y en los propios
    /// purificados, cuya procedencia son sus `copies`: las copias del
    /// parental original.
    pub ancestry: Option<[Segments; 2]>,
}

/// Lo realizado en un cruce, para `scenario.json` (V3-VER-04): los
/// entrecruzamientos de las meiosis de la purificación (sin purificación,
/// `None`), los de la meiosis de la planta F1 (sin planta, `None`) y los de
/// cada generación, `(generación, recuentos)`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Report {
    pub purification: Option<Counts>,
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

/// Una copia que es la secuencia entera de un solo origen.
fn whole(sequences: &[(String, usize)], source: u32) -> Segments {
    sequences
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

/// **Los alelos de una copia que desciende de los purificados**: cada
/// tramo de `labels` (origen 0 para `<id>_A` y 1 para `<id>_B`) toma, en
/// sus bases, los tramos de la copia 1 de ese purificado (`purified`), que
/// apuntan a las copias del parental original. Los seguidos del mismo
/// origen se funden.
fn compose(labels: &Segments, purified: &[Segments; 2]) -> Segments {
    labels
        .iter()
        .enumerate()
        .map(|(seq, tracts)| {
            let mut out: Vec<Segment> = Vec::new();
            for label in tracts {
                for segment in &purified[label.source as usize][seq] {
                    let start = segment.start.max(label.start);
                    let end = segment.end.min(label.end);
                    if start >= end {
                        continue;
                    }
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
            }
            out
        })
        .collect()
}

/// Las meiosis de un cruce: el escenario, el cruce y sus tasas por
/// secuencia.
struct Lineages<'a> {
    meiosis: &'a Meiosis<'a>,
    cross: &'a Cross,
    rates: Vec<SequenceRates>,
}

impl Lineages<'_> {
    /// El gameto de posición `position` (1 o 2) del individuo número
    /// `number` de la generación `generation` del cruce, formado por el
    /// individuo `parent` (V3-SEM-01).
    fn gamete(
        &self,
        number: &str,
        generation: u32,
        position: &str,
        parent: &[Segments; 2],
        counts: &mut Counts,
    ) -> Result<Segments, String> {
        let generation = generation.to_string();
        let meiosis = self.meiosis;
        let mut out = Vec::with_capacity(meiosis.sequences.len());
        for (seq, (id, length)) in meiosis.sequences.iter().enumerate() {
            let mut rng = meiosis.seed.stream(
                "meiosis",
                &[&self.cross.id, number, &generation, position, id],
            );
            let (first, cuts) = crossovers(
                &mut rng,
                *length,
                &self.rates[seq],
                meiosis.groups.of(seq),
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

    /// Un individuo formado por dos gametos de `parent`, los de las
    /// posiciones 1 y 2: un descendiente de `f2`, una planta F2 o una
    /// autofecundación de una RIL.
    fn selfed(
        &self,
        number: &str,
        generation: u32,
        parent: &[Segments; 2],
        counts: &mut Counts,
    ) -> Result<[Segments; 2], String> {
        Ok([
            self.gamete(number, generation, "1", parent, counts)?,
            self.gamete(number, generation, "2", parent, counts)?,
        ])
    }

    /// Un doble haploide: el gameto `"1"` de `parent`, duplicado.
    fn doubled(
        &self,
        number: &str,
        generation: u32,
        parent: &[Segments; 2],
        counts: &mut Counts,
    ) -> Result<[Segments; 2], String> {
        let gamete = self.gamete(number, generation, "1", parent, counts)?;
        Ok([gamete.clone(), gamete])
    }
}

impl Meiosis<'_> {
    /// Los tramos de las copias del individuo de `[[populations]]` en la
    /// columna `column`: un solo tramo por secuencia y copia.
    fn founder(&self, column: usize) -> [Segments; 2] {
        let source = |copy: usize| u32::try_from(column * self.ploidy + copy).expect("fits u32");
        [
            whole(self.sequences, source(0)),
            whole(self.sequences, source(1)),
        ]
    }

    /// **Los individuos de un cruce** en el orden de V3-NOM-03 y lo
    /// realizado (V3-CRU-03). `parents` son las columnas de A y B. Con
    /// purificación, primero sus dobles haploides, que sustituyen a A y B.
    /// En `f1`, el descendiente `n` es un gameto de A (copia 1) y uno de B
    /// (copia 2), de la generación 1. En los demás, la planta F1 se forma así
    /// con el número `"F1"`, y de ella salen los descendientes (el esquema
    /// de flujos, en la cabecera del módulo).
    pub fn cross(
        &self,
        index: usize,
        cross: &Cross,
        parents: [usize; 2],
    ) -> Result<(Vec<Member>, Report), String> {
        let lineages = Lineages {
            meiosis: self,
            cross,
            rates: sequence_rates(&cross.recombination, self.sequences),
        };
        let mut members = Vec::with_capacity(cross.individuals.len());
        let mut report = Report::default();
        let originals = [self.founder(parents[0]), self.founder(parents[1])];
        // Los parentales del cruce: los originales o, con purificación, dos
        // orígenes nuevos, 0 (`<id>_A`) y 1 (`<id>_B`), cuyos alelos son los
        // de sus dobles haploides (`purified`).
        let (a, b, purified) = if cross.inbred_parents {
            let mut counts = Counts::default();
            // Un doble haploide es el gameto `"1"` de su parental, y su copia 2
            // es la misma.
            let purified = [
                lineages.gamete("A", 0, "1", &originals[0], &mut counts)?,
                lineages.gamete("B", 0, "1", &originals[1], &mut counts)?,
            ];
            report.purification = Some(counts);
            let label =
                |source: u32| [whole(self.sequences, source), whole(self.sequences, source)];
            (label(0), label(1), Some(purified))
        } else {
            let [a, b] = originals;
            (a, b, None)
        };
        let mut push = |copies: [Segments; 2], own: bool| {
            let (copies, ancestry) = match &purified {
                Some(purified) if !own => (
                    [compose(&copies[0], purified), compose(&copies[1], purified)],
                    Some(copies),
                ),
                _ => (copies, None),
            };
            members.push(Member {
                id: cross.individuals[members.len()].clone(),
                cross: index,
                copies,
                ancestry,
            });
        };
        if let Some(purified) = &purified {
            for copy in purified {
                push([copy.clone(), copy.clone()], true);
            }
        }
        let size = cross.size;
        let mut descendants = Vec::with_capacity(size);
        if cross.design == Design::F1 {
            let mut counts = Counts::default();
            for n in 1..=size {
                let number = n.to_string();
                descendants.push([
                    lineages.gamete(&number, 1, "1", &a, &mut counts)?,
                    lineages.gamete(&number, 1, "2", &b, &mut counts)?,
                ]);
            }
            report.generations.push((1, counts));
        } else {
            let mut plant_counts = Counts::default();
            let plant = [
                lineages.gamete("F1", 1, "1", &a, &mut plant_counts)?,
                lineages.gamete("F1", 1, "2", &b, &mut plant_counts)?,
            ];
            report.plant = Some(plant_counts);
            match cross.design {
                Design::F1 => unreachable!("handled above"),
                Design::F2 | Design::Dh => {
                    let mut counts = Counts::default();
                    for n in 1..=size {
                        let number = n.to_string();
                        descendants.push(if cross.design == Design::Dh {
                            lineages.doubled(&number, 2, &plant, &mut counts)?
                        } else {
                            lineages.selfed(&number, 2, &plant, &mut counts)?
                        });
                    }
                    report.generations.push((2, counts));
                }
                Design::Backcross(backcrosses) => {
                    // La planta BC*k* es de la generación `k + 1`: un gameto
                    // de A (copia 1) y uno de la planta anterior (copia 2).
                    let mut counts = vec![Counts::default(); backcrosses as usize];
                    for n in 1..=size {
                        let number = n.to_string();
                        let mut current = plant.clone();
                        for (step, counts) in (1..=backcrosses).zip(&mut counts) {
                            current = [
                                lineages.gamete(&number, step + 1, "1", &a, counts)?,
                                lineages.gamete(&number, step + 1, "2", &current, counts)?,
                            ];
                        }
                        descendants.push(current);
                    }
                    report.generations.extend((2..).zip(counts));
                }
                Design::Ril(generation) => {
                    // La planta F2 de la línea y sus autofecundaciones, de la
                    // generación 2 a la `generation`.
                    let mut counts = vec![Counts::default(); generation as usize - 1];
                    for n in 1..=size {
                        let number = n.to_string();
                        let mut current = plant.clone();
                        for (filial, counts) in (2..=generation).zip(&mut counts) {
                            current = lineages.selfed(&number, filial, &current, counts)?;
                        }
                        descendants.push(current);
                    }
                    report.generations.extend((2..).zip(counts));
                }
            }
            push(plant, false);
        }
        for copies in descendants {
            push(copies, false);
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
            let (first, cuts) = crossovers(
                &mut Words(words, 0),
                10,
                &SequenceRates::Uniform(1.0),
                &groups,
                &mut counts,
            )
            .unwrap();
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
            let (first, cuts) = crossovers(
                &mut Words(words, 0),
                10,
                &SequenceRates::Uniform(0.5),
                &groups,
                &mut counts,
            )
            .unwrap();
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

    /// **Cada hueco toma la tasa de la base de su derecha** (V3-MEI-05,
    /// cuestión 2): con tramos que empiezan en las bases 0, 3, 6 y 8 (base
    /// 0) y tasas 5, 1, 0 y 2 en 10 bases, los huecos 1 y 2 son del primero
    /// (el 0 no es un hueco: la tasa de la primera base no se usa), del 3
    /// al 5 del segundo, el 6 y el 7 no recombinan y el 8 y el 9 son del
    /// cuarto: longitud 2 × 5 + 3 × 1 + 2 × 2 = 17. Las posiciones caen en
    /// el tramo que da la distribución acumulada, y dentro de él, uniformes.
    /// Muere con el mapa desplazado una base (los huecos de cada tramo,
    /// `start + 1..`), con la primera base contada y con los tramos de tasa
    /// 0 sorteables.
    #[test]
    fn each_gap_takes_the_map_rate_of_the_base_on_its_right() {
        let map = MapRates::new(&[0, 3, 6, 8], &[5.0, 1.0, 0.0, 2.0], 10);
        assert_eq!(map.tracts, [(1, 3), (3, 6), (8, 10)]);
        assert_eq!(map.length(), 17.0);
        // La palabra cuyo uniforme abierto queda en `u`.
        let word = |u: f64| ((u * 4_503_599_627_370_496.0) as u64) << 12;
        let cases = [
            (0.0, 0, 1),
            (0.0, 1, 2),
            (9.9 / 17.0, 1, 2),
            // 0 cae en la zona de rechazo de `uniform_below(3)`; 3 da 0.
            (10.1 / 17.0, 3, 3),
            (12.9 / 17.0, 2, 5),
            (13.1 / 17.0, 0, 8),
            (0.999_999, 1, 9),
        ];
        for (u, within, expected) in cases {
            let mut words = Words(vec![word(u), within], 0);
            assert_eq!(map.position(&mut words), expected, "{u}");
        }
        // El último tramo acaba en la longitud de la secuencia, aunque el
        // mapa diga más (no puede: lo comprueba el lector), y uno que empieza
        // en la base 0 sin más filas da todos los huecos.
        assert_eq!(MapRates::new(&[0], &[1.0], 10).tracts, [(1, 10)]);
        assert_eq!(MapRates::new(&[0], &[1.0], 10).length(), 9.0);
        assert_eq!(MapRates::new(&[0, 9], &[0.0, 1.0], 10).tracts, [(9, 10)]);
        assert_eq!(MapRates::new(&[0], &[0.0], 10).length(), 0.0);
    }

    /// Con mapa, el número de entrecruzamientos es de Poisson con media su
    /// longitud: un mapa sin recombinación no sortea ninguna posición, y la
    /// copia inicial sale de la primera palabra.
    #[test]
    fn a_map_without_recombination_draws_no_crossover() {
        let rates = SequenceRates::Map(MapRates::new(&[0], &[0.0], 10));
        let mut counts = Counts::default();
        let (first, cuts) =
            crossovers(&mut Words(vec![u64::MAX], 0), 10, &rates, &[], &mut counts).unwrap();
        assert_eq!((first, cuts.len(), counts.drawn), (1, 0, 0));
    }

    /// **Los alelos de una copia que viene de los purificados**: cada tramo
    /// de la procedencia toma, en sus bases, los tramos de su purificado, y
    /// los seguidos del mismo origen se funden.
    #[test]
    fn a_copy_from_the_purified_parents_takes_their_segments() {
        let purified = [
            vec![vec![segment(0, 2, 7), segment(2, 10, 8)]],
            vec![vec![segment(0, 6, 9), segment(6, 10, 8)]],
        ];
        let labels = vec![vec![segment(0, 4, 0), segment(4, 10, 1)]];
        assert_eq!(
            compose(&labels, &purified),
            [[
                segment(0, 2, 7),
                segment(2, 4, 8),
                segment(4, 6, 9),
                segment(6, 10, 8)
            ]]
        );
        let same = [vec![vec![segment(0, 10, 8)]], vec![vec![segment(0, 10, 8)]]];
        assert_eq!(compose(&labels, &same), [[segment(0, 10, 8)]]);
    }

    /// Un cruce de dos secuencias entre las columnas 0 (A, copias 0 y 1) y
    /// 1 (B, copias 2 y 3), sin grupos.
    fn build(design: Design, inbred_parents: bool, parents: [usize; 2]) -> (Vec<Member>, Report) {
        let sequences = [("s1".to_owned(), 20_000), ("s2".to_owned(), 15_000)];
        let groups = Groups::default();
        let meiosis = Meiosis {
            seed: RootSeed::parse(
                "5eed00000000000000000000000000000000000000000000000000000000f001",
            )
            .unwrap(),
            sequences: &sequences,
            groups: &groups,
            ploidy: 2,
        };
        let size = 6;
        let mut individuals = Vec::new();
        if inbred_parents {
            individuals.extend(["X_A".to_owned(), "X_B".to_owned()]);
        }
        if design != Design::F1 {
            individuals.push("X_F1".to_owned());
        }
        individuals.extend((1..=size).map(|n| format!("X_{n}")));
        let cross = Cross {
            id: "X".to_owned(),
            design,
            parents: ["A".to_owned(), "B".to_owned()],
            size,
            recombination: Recombination::Uniform(1e-4),
            inbred_parents,
            individuals,
        };
        meiosis.cross(0, &cross, parents).unwrap()
    }

    /// Los orígenes de una copia.
    fn sources(copy: &Segments) -> Vec<u32> {
        let mut sources: Vec<u32> = copy.iter().flatten().map(|s| s.source).collect();
        sources.sort_unstable();
        sources.dedup();
        sources
    }

    /// **La forma de cada diseño** (V3-CRU-03): el DH, dos copias iguales;
    /// el retrocruce, la copia 1 siempre de A (copias globales 0 y 1),
    /// también tras tres retrocruces, y la 2 con tramos de B; la RIL y el
    /// retrocruce cuentan una generación por meiosis de su linaje (de la 2
    /// a la `g` y a la `n + 1`); la planta F1, aparte. Mueren el retrocruce
    /// a B y una generación de más o de menos.
    #[test]
    fn each_design_builds_its_lineages() {
        let (members, report) = build(Design::Dh, false, [0, 1]);
        assert_eq!(members[0].id, "X_F1");
        assert_eq!(members.len(), 7);
        for member in &members[1..] {
            assert_eq!(member.copies[0], member.copies[1], "{}", member.id);
            assert!(member.ancestry.is_none());
        }
        assert!(report.plant.is_some() && report.purification.is_none());
        assert_eq!(report.generations.len(), 1);
        assert_eq!(report.generations[0].0, 2);
        let (members, report) = build(Design::Backcross(3), false, [0, 1]);
        let mut from_b = false;
        for member in &members[1..] {
            assert!(
                sources(&member.copies[0]).iter().all(|s| *s < 2),
                "{}",
                member.id
            );
            from_b |= sources(&member.copies[1]).iter().any(|s| *s >= 2);
        }
        assert!(from_b);
        let generations: Vec<u32> = report.generations.iter().map(|g| g.0).collect();
        assert_eq!(generations, [2, 3, 4]);
        assert!(report.generations.iter().all(|g| g.1.drawn > 0));
        let (_, report) = build(Design::Ril(5), false, [0, 1]);
        let generations: Vec<u32> = report.generations.iter().map(|g| g.0).collect();
        assert_eq!(generations, [2, 3, 4, 5]);
        let (members, report) = build(Design::F1, false, [0, 1]);
        assert_eq!(members.len(), 6);
        assert!(report.plant.is_none());
        assert_eq!(report.generations[0].0, 1);
    }

    /// **La purificación** (V3-PAR-04 y cuestiones 6 y 7): `<id>_A` y
    /// `<id>_B` van primero, cada uno con dos copias iguales que vienen de
    /// su parental original; los demás llevan su procedencia aparte (origen
    /// 0 o 1, de `<id>_A` o `<id>_B`) y sus alelos son los de los
    /// purificados en esos tramos; la copia 1 de la planta F1 es entera de
    /// `<id>_A`. Con el mismo parental dos veces, los dos purificados
    /// difieren (dos secuencias a 2 y 1,5 Morgan: salen iguales con
    /// probabilidad de unos 10⁻³). Los recuentos de la purificación van
    /// aparte.
    #[test]
    fn purified_parents_replace_the_parents_of_the_cross() {
        let (members, report) = build(Design::F2, true, [0, 1]);
        assert_eq!(members[0].id, "X_A");
        assert_eq!(members[1].id, "X_B");
        assert_eq!(members[2].id, "X_F1");
        for (index, member) in members[..2].iter().enumerate() {
            assert_eq!(member.copies[0], member.copies[1]);
            assert!(member.ancestry.is_none());
            let own = [index as u32 * 2, index as u32 * 2 + 1];
            assert!(sources(&member.copies[0]).iter().all(|s| own.contains(s)));
        }
        let purified = [members[0].copies[0].clone(), members[1].copies[0].clone()];
        for member in &members[2..] {
            let ancestry = member
                .ancestry
                .as_ref()
                .expect("a descendant of the purified");
            for (copy, labels) in ancestry.iter().enumerate() {
                assert!(sources(labels).iter().all(|s| *s < 2));
                assert_eq!(compose(labels, &purified), member.copies[copy]);
            }
        }
        let plant = members[2].ancestry.as_ref().unwrap();
        assert_eq!(sources(&plant[0]), [0]);
        assert_eq!(sources(&plant[1]), [1]);
        assert!(report.purification.is_some_and(|c| c.drawn > 0));
        let (members, _) = build(Design::Dh, true, [0, 0]);
        assert_ne!(members[0].copies, members[1].copies);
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
