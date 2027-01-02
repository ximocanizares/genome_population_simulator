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
//! **Los grupos de herencia** (V3-HER-01 a V3-HER-03) unen, cuando se pisan
//! o se tocan, y de forma transitiva:
//!
//! - lo que es igual en todas las meiosis ([`Groups`]): los tramos de
//!   registro de todos los loci del escenario
//!   ([`crate::structural::locus_spans`]) y el ancla y el tracto de cada
//!   microsatélite;
//! - lo que depende de las dos copias que se emparejan
//!   ([`Lineages::zones`]): las zonas de sus estructurales, la huella y, en
//!   una duplicación dispersa, el origen. Desde la F1, una copia es un
//!   mosaico de tramos de los parentales; como una huella nunca queda
//!   partida, un mosaico lleva los estructurales de cada copia parental cuya
//!   ancla cae en un tramo que viene de ella ([`Carried::of_copy`]).
//!
//! Un entrecruzamiento que cae dentro de un grupo con la huella de un
//! estructural en que las dos copias difieren **se descarta**: ahí no hay
//! secuencia homóloga con que recombinar. En cualquier otro grupo se
//! desplaza a su final; si ese final es el de la secuencia, desaparece y
//! también se cuenta como descartado. Dos entrecruzamientos en el mismo
//! hueco se anulan. Así ningún grupo queda partido y ningún registro de un
//! descendiente mezcla dos copias.
//!
//! **Lo heredado no se recalcula** (V3-HER-04 a V3-HER-06): el descendiente
//! toma los alelos de la copia parental ya anulados por los estructurales de
//! esta, los microsatélites con sus repeticiones y lo que inserta cada
//! duplicación tal como estaba en ella. Lo hace `src/run.rs`; aquí solo se
//! dice de qué copia viene cada tramo.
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
//!
//! **La autofecundación de los fundadores** (sección 18 de la
//! especificación, entrega 28b) usa la misma meiosis ([`crossovers`] y
//! [`gamete`]), sin grupos de herencia y con su propio ámbito de semilla:
//! [`crate::founders::selfed_copies`]. El origen de sus tramos es la copia,
//! 0 o 1, del antepasado del individuo.

use std::collections::BTreeMap;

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

/// Los grupos de herencia de cada secuencia que no dependen de las copias
/// que se emparejan, `[inicio, fin)` en base 0, en orden y separados (ni se
/// pisan ni se tocan). Los de una base van aparte: dentro de uno no cabe
/// ningún hueco, pero pueden tocar la zona de un estructural.
#[derive(Clone, Debug, Default)]
pub struct Groups {
    by_sequence: Vec<Vec<(usize, usize)>>,
    /// Las bases de los grupos de una sola, en orden.
    single: Vec<Vec<usize>>,
}

impl Groups {
    /// Une los tramos de registro `(secuencia, inicio, fin)` de los loci
    /// cuando se pisan o se tocan, de forma transitiva (V3-HER-01).
    #[must_use]
    pub fn from_spans(spans: &[(usize, usize, usize)], sequences: usize) -> Self {
        let mut sorted = spans.to_vec();
        sorted.sort_unstable();
        let mut groups = Self {
            by_sequence: vec![Vec::new(); sequences],
            single: vec![Vec::new(); sequences],
        };
        let mut open: Option<(usize, usize, usize)> = None;
        let close = |(seq, start, end): (usize, usize, usize), out: &mut Self| {
            if end - start >= 2 {
                out.by_sequence[seq].push((start, end));
            } else {
                out.single[seq].push(start);
            }
        };
        for (seq, start, end) in sorted {
            open = match open {
                Some((open_seq, open_start, open_end)) if open_seq == seq && start <= open_end => {
                    Some((seq, open_start, open_end.max(end)))
                }
                Some(group) => {
                    close(group, &mut groups);
                    Some((seq, start, end))
                }
                None => Some((seq, start, end)),
            };
        }
        if let Some(group) = open {
            close(group, &mut groups);
        }
        groups
    }

    /// Los grupos de dos bases o más de la secuencia `seq`.
    #[must_use]
    pub fn of(&self, seq: usize) -> &[(usize, usize)] {
        self.by_sequence.get(seq).map_or(&[], Vec::as_slice)
    }

    /// **Los grupos con estructurales** de la secuencia `seq` en una
    /// meiosis: las zonas `zones` de las dos copias que se emparejan y los
    /// grupos de siempre que las pisan o las tocan, unidos de forma
    /// transitiva; en orden y separados. Los grupos de siempre no se tocan
    /// entre sí, así que basta con añadir los que asoman por cada borde de
    /// cada zona: los que caen dentro no la alargan. Los que no tocan ninguna
    /// zona siguen como estaban, en [`Groups::of`].
    fn around(&self, seq: usize, zones: &[Zone]) -> Vec<Zone> {
        let groups = self.of(seq);
        let single = self.single.get(seq).map_or(&[][..], Vec::as_slice);
        let mut items: Vec<Zone> = Vec::new();
        for zone in zones.iter().filter(|zone| zone.seq == seq) {
            items.push(*zone);
            let mut add = |start: usize, end: usize| {
                items.push(Zone {
                    seq,
                    start,
                    end,
                    differs: false,
                });
            };
            let before = groups.partition_point(|group| group.0 < zone.start);
            if let Some(&(start, end)) = before.checked_sub(1).map(|i| &groups[i])
                && end >= zone.start
            {
                add(start, end);
            }
            let after = groups.partition_point(|group| group.0 <= zone.end);
            if let Some(&(start, end)) = after.checked_sub(1).map(|i| &groups[i])
                && end > zone.end
            {
                add(start, end);
            }
            for base in zone.start.checked_sub(1).into_iter().chain([zone.end]) {
                if single.binary_search(&base).is_ok() {
                    add(base, base + 1);
                }
            }
        }
        items.sort_unstable_by_key(|item| (item.start, item.end));
        let mut out: Vec<Zone> = Vec::with_capacity(items.len());
        for item in items {
            match out.last_mut() {
                Some(last) if item.start <= last.end => {
                    last.end = last.end.max(item.end);
                    last.differs |= item.differs;
                }
                _ => out.push(item),
            }
        }
        out
    }
}

/// Una zona `[start, end)` (base 0) de la secuencia `seq` que ocupa un
/// estructural de alguna de las dos copias que se emparejan, o el grupo de
/// herencia que forma con lo que toca. `differs`: si es, o contiene, la
/// huella de un estructural en que las dos copias difieren.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Zone {
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    pub differs: bool,
}

/// Lo que la meiosis necesita saber de un estructural: su huella,
/// `[start, end)` de `seq` desde su base de anclaje; el origen de una
/// duplicación dispersa, `(secuencia, inicio, fin)`; y su **registro**: dos
/// estructurales son el mismo (V3-HER-02) si y solo si llevan el mismo
/// número.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Footprint {
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    pub origin: Option<(usize, usize, usize)>,
    pub record: u32,
}

/// **Los estructurales que lleva cada origen** de los tramos de una copia:
/// por origen ([`Segment::source`]), sus índices en `footprints`, en orden de
/// secuencia y ancla.
#[derive(Clone, Debug, Default)]
pub struct Carried<'a> {
    footprints: &'a [Footprint],
    by_source: BTreeMap<u32, Vec<u32>>,
}

impl<'a> Carried<'a> {
    /// `by_source` da los índices de cada origen, en cualquier orden; un
    /// origen que no está no lleva ninguno.
    #[must_use]
    pub fn new(footprints: &'a [Footprint], mut by_source: BTreeMap<u32, Vec<u32>>) -> Self {
        for list in by_source.values_mut() {
            list.sort_unstable_by_key(|&index| {
                let footprint = &footprints[index as usize];
                (footprint.seq, footprint.start, index)
            });
        }
        Self {
            footprints,
            by_source,
        }
    }

    /// Los estructurales que lleva una copia hecha de tramos: los de cada
    /// origen con el ancla en uno de sus tramos (V3-HER-03). Van en orden de
    /// secuencia y ancla.
    #[must_use]
    pub fn of_copy(&self, copy: &Segments) -> Vec<u32> {
        let mut out = Vec::new();
        if self.by_source.is_empty() {
            return out;
        }
        let key = |index: &u32| {
            let footprint = &self.footprints[*index as usize];
            (footprint.seq, footprint.start)
        };
        for (seq, segments) in copy.iter().enumerate() {
            for segment in segments {
                if let Some(list) = self.by_source.get(&segment.source) {
                    let from = list.partition_point(|index| key(index) < (seq, segment.start));
                    let to = list.partition_point(|index| key(index) < (seq, segment.end));
                    out.extend_from_slice(&list[from..to]);
                }
            }
        }
        out
    }
}

/// Recuentos de entrecruzamientos de un conjunto de meiosis
/// (V3-HER-02 y V3-VER-04): los sorteados, los desplazados al final de un
/// grupo que siguen dentro de la secuencia y los descartados: los que caen en
/// un grupo con la huella de un estructural en que las dos copias difieren y
/// los que, desplazados, pasan de la última base de la secuencia. Dos que se
/// anulan en el mismo hueco cuentan como sorteados y nada más.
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
/// grupo (`inicio < g < fin`), de los que llevan estructurales
/// (`structural`, [`Groups::around`]) o de los demás (`groups`), se desplaza
/// a su final, y si ese final es el de la secuencia, se descarta; en un
/// grupo de `structural` con `differs`, se descarta siempre. Devuelve la
/// copia inicial y los huecos que quedan, en orden, sin los que se anulan
/// por parejas.
pub fn crossovers(
    rng: &mut impl WordSource,
    length: usize,
    rates: &SequenceRates,
    groups: &[(usize, usize)],
    structural: &[Zone],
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
        // El fin del grupo que contiene el corte y si es de descartar. Un
        // grupo de `groups` que toca una zona está dentro de uno de
        // `structural`, así que estos van primero.
        let zone = structural.partition_point(|zone| zone.start < cut);
        let group = groups.partition_point(|(start, _)| *start < cut);
        let inside = zone
            .checked_sub(1)
            .map(|i| (structural[i].end, structural[i].differs))
            .filter(|(end, _)| cut < *end)
            .or_else(|| {
                group
                    .checked_sub(1)
                    .map(|i| (groups[i].1, false))
                    .filter(|(end, _)| cut < *end)
            });
        match inside {
            Some((end, differs)) if differs || end >= length => counts.discarded += 1,
            Some((end, _)) => {
                counts.shifted += 1;
                kept.push(end);
            }
            None => kept.push(cut),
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
    /// Los estructurales de las copias globales de los parentales.
    pub carried: &'a Carried<'a>,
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
    /// Con purificación, los estructurales de los dos purificados, que son
    /// los orígenes 0 y 1 de los tramos de sus descendientes.
    purified: Option<Carried<'a>>,
}

impl Lineages<'_> {
    /// **Las zonas de los estructurales de las dos copias que se emparejan**
    /// (V3-HER-01): la huella y, en una duplicación dispersa, el origen de
    /// cada estructural que lleva `parent` en alguna. La huella lleva
    /// `differs` si la otra copia no tiene el mismo (V3-HER-02); el origen,
    /// nunca.
    fn zones(&self, parent: &[Segments; 2]) -> Vec<Zone> {
        let carried = self.purified.as_ref().unwrap_or(self.meiosis.carried);
        let copies = [carried.of_copy(&parent[0]), carried.of_copy(&parent[1])];
        let records = copies.each_ref().map(|copy| {
            let mut records: Vec<u32> = copy
                .iter()
                .map(|index| carried.footprints[*index as usize].record)
                .collect();
            records.sort_unstable();
            records
        });
        let mut zones = Vec::new();
        for (copy, other) in copies.iter().zip([&records[1], &records[0]]) {
            for index in copy {
                let footprint = &carried.footprints[*index as usize];
                zones.push(Zone {
                    seq: footprint.seq,
                    start: footprint.start,
                    end: footprint.end,
                    differs: other.binary_search(&footprint.record).is_err(),
                });
                if let Some((seq, start, end)) = footprint.origin {
                    zones.push(Zone {
                        seq,
                        start,
                        end,
                        differs: false,
                    });
                }
            }
        }
        zones
    }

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
        let zones = self.zones(parent);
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
                &meiosis.groups.around(seq, &zones),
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
        let mut lineages = Lineages {
            meiosis: self,
            cross,
            rates: sequence_rates(&cross.recombination, self.sequences),
            purified: None,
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
            lineages.purified = Some(Carried::new(
                self.carried.footprints,
                (0..)
                    .zip(&purified)
                    .map(|(label, copy)| (label, self.carried.of_copy(copy)))
                    .collect(),
            ));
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
                &[],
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

    fn zone(start: usize, end: usize, differs: bool) -> Zone {
        Zone {
            seq: 0,
            start,
            end,
            differs,
        }
    }

    /// **Los grupos de los estructurales de una meiosis** (V3-HER-01): cada
    /// zona se une con los grupos de siempre que la pisan o la tocan por
    /// cualquiera de sus bordes, también con los de una sola base, y con las
    /// otras zonas a que llega por ellos; `differs` pasa al grupo entero. Un
    /// grupo que deja una base entre medias no se une.
    ///
    /// Cada fila discrimina un borde: muere si «se tocan» se cambia por «se
    /// pisan» en alguno, si se olvidan los de una base, si solo se mira un
    /// lado o si la unión no arrastra `differs`.
    #[test]
    fn structural_zones_join_the_groups_they_overlap_or_touch() {
        let spans = [
            (0, 10, 20),
            (0, 30, 40),
            (0, 50, 51),
            (0, 60, 61),
            (0, 70, 80),
            (1, 24, 28),
        ];
        let groups = Groups::from_spans(&spans, 2);
        let cases: [(&[Zone], &[Zone]); 11] = [
            (&[], &[]),
            // Suelta: a una base de los grupos de los dos lados.
            (&[zone(21, 29, true)], &[zone(21, 29, true)]),
            // Toca el de la izquierda, el de la derecha y los dos.
            (&[zone(20, 29, true)], &[zone(10, 29, true)]),
            (&[zone(21, 30, true)], &[zone(21, 40, true)]),
            (&[zone(20, 30, false)], &[zone(10, 40, false)]),
            // Pisa el borde de uno, y cae dentro de otro.
            (&[zone(15, 25, true)], &[zone(10, 25, true)]),
            (&[zone(32, 35, true)], &[zone(30, 40, true)]),
            // Los de una base, por la izquierda y por la derecha.
            (&[zone(51, 60, true)], &[zone(50, 61, true)]),
            (&[zone(52, 59, true)], &[zone(52, 59, true)]),
            // Contiene grupos: no la alargan.
            (&[zone(45, 65, true)], &[zone(45, 65, true)]),
            // Dos zonas unidas por el grupo `[10, 20)`: el origen que no
            // difiere y la huella que sí son un solo grupo que descarta. La
            // tercera, aparte.
            (
                &[zone(90, 95, false), zone(20, 25, true), zone(5, 10, false)],
                &[zone(5, 25, true), zone(90, 95, false)],
            ),
        ];
        for (zones, expected) in cases {
            assert_eq!(groups.around(0, zones), expected, "{zones:?}");
        }
        // Los de otra secuencia no cuentan.
        assert!(groups.around(1, &[zone(20, 30, true)]).is_empty());
    }

    /// **Descartar o desplazar** (V3-HER-02): en una secuencia de 10 bases
    /// con el grupo de siempre `[1, 3)`, un grupo con estructurales en que
    /// las copias difieren (`[4, 6)`) y otro en que no (`[7, 9)`): el 5 se
    /// descarta, el 8 se desplaza al 9, el 2, al 3, y los bordes se quedan.
    /// Muere si el que difiere se desplaza o no se descarta, si se descartan los
    /// demás, y si los grupos de siempre se miran antes que los de los
    /// estructurales.
    #[test]
    fn crossovers_are_discarded_where_the_copies_differ_and_moved_elsewhere() {
        // El de siempre `[4, 6)` está dentro del que difiere: mirado antes,
        // desplazaría.
        let groups = [(1, 3), (4, 6), (7, 9)];
        let structural = [zone(4, 6, true), zone(7, 9, false)];
        let cases = [
            (1, Some(1), 0, 0),
            (2, Some(3), 1, 0),
            (4, Some(4), 0, 0),
            (5, None, 0, 1),
            (6, Some(6), 0, 0),
            (8, Some(9), 1, 0),
            (9, Some(9), 0, 0),
        ];
        for (gap, expected, shifted, discarded) in cases {
            let words = vec![u64::MAX, 0, gap_word(gap), 0];
            let mut counts = Counts::default();
            let (_, cuts) = crossovers(
                &mut Words(words, 0),
                10,
                &SequenceRates::Uniform(1.0),
                &groups,
                &structural,
                &mut counts,
            )
            .unwrap();
            assert_eq!(cuts, expected.into_iter().collect::<Vec<_>>(), "{gap}");
            assert_eq!((counts.shifted, counts.discarded), (shifted, discarded));
        }
    }

    fn footprint(start: usize, end: usize, record: u32) -> Footprint {
        Footprint {
            seq: 0,
            start,
            end,
            origin: None,
            record,
        }
    }

    /// **Los estructurales de un mosaico** (V3-HER-03): una copia lleva los
    /// de cada origen cuya ancla cae en un tramo que viene de él, y ninguno
    /// más; también los del mismo origen en dos tramos separados, y con la
    /// ancla en la primera y en la última base de un tramo. **Y en qué
    /// difieren dos copias** (V3-HER-01 y 02): un mismo registro en las dos
    /// no difiere aunque sean dos estructurales del plan (los de cada
    /// parental); uno que solo lleva una, sí; y el origen de una dispersa
    /// entra siempre como zona que no difiere, también en otra secuencia.
    /// Muere si se da a un mosaico lo de todos sus orígenes, si se comparan
    /// los índices y no los registros, y si el origen falta o difiere.
    #[test]
    fn a_mosaic_carries_the_structurals_anchored_in_its_tracts() {
        let mut footprints = vec![
            footprint(10, 20, 0), // copia 0
            footprint(60, 70, 1), // copia 0, dispersa
            footprint(10, 20, 0), // copia 1, el mismo registro
            footprint(40, 50, 2), // copia 1
            footprint(80, 90, 3), // copia 1
        ];
        footprints[1].origin = Some((1, 5, 9));
        let carried = Carried::new(
            &footprints,
            BTreeMap::from([(0, vec![1, 0]), (1, vec![4, 2, 3])]),
        );
        let copy = |tracts: Vec<Segment>| vec![tracts, vec![segment(0, 100, 0)]];
        let whole = |source| copy(vec![segment(0, 100, source)]);
        assert_eq!(carried.of_copy(&whole(0)), [0, 1]);
        assert_eq!(carried.of_copy(&whole(1)), [2, 3, 4]);
        assert!(carried.of_copy(&whole(7)).is_empty());
        let mosaic = copy(vec![
            segment(0, 30, 1),
            segment(30, 60, 0),
            segment(60, 80, 0),
            segment(80, 100, 1),
        ]);
        assert_eq!(carried.of_copy(&mosaic), [2, 1, 4]);
        // La ancla en la última base de un tramo (el 10, base 0) es suya; en
        // la primera del siguiente, del otro.
        let edges = copy(vec![segment(0, 11, 0), segment(11, 100, 7)]);
        assert_eq!(carried.of_copy(&edges), [0]);

        let sequences = [("s1".to_owned(), 100), ("s2".to_owned(), 100)];
        let groups = Groups::default();
        let meiosis = Meiosis {
            seed: RootSeed::parse(
                "5eed00000000000000000000000000000000000000000000000000000000f001",
            )
            .unwrap(),
            sequences: &sequences,
            groups: &groups,
            carried: &carried,
            ploidy: 2,
        };
        let cross = Cross {
            id: "X".to_owned(),
            design: Design::F1,
            parents: ["A".to_owned(), "B".to_owned()],
            size: 1,
            recombination: Recombination::Uniform(0.0),
            inbred_parents: false,
            individuals: Vec::new(),
        };
        let mut lineages = Lineages {
            meiosis: &meiosis,
            cross: &cross,
            rates: Vec::new(),
            purified: None,
        };
        let origin = Zone {
            seq: 1,
            start: 5,
            end: 9,
            differs: false,
        };
        assert_eq!(
            lineages.zones(&[whole(0), whole(1)]),
            [
                zone(10, 20, false),
                zone(60, 70, true),
                origin,
                zone(10, 20, false),
                zone(40, 50, true),
                zone(80, 90, true),
            ]
        );
        assert_eq!(
            lineages.zones(&[whole(0), whole(0)]),
            [
                zone(10, 20, false),
                zone(60, 70, false),
                origin,
                zone(10, 20, false),
                zone(60, 70, false),
                origin,
            ]
        );
        // Con purificación, los orígenes 0 y 1 son los purificados, no las
        // copias globales.
        lineages.purified = Some(Carried::new(&footprints, BTreeMap::from([(1, vec![3])])));
        assert_eq!(lineages.zones(&[whole(0), whole(1)]), [zone(40, 50, true)]);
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
                &[],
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
        let mut words = Words(vec![u64::MAX], 0);
        let (first, cuts) = crossovers(&mut words, 10, &rates, &[], &[], &mut counts).unwrap();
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
            carried: &Carried::default(),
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
