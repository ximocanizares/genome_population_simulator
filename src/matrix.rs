//! La matriz de SNV compartidos: sitios (SNP e *indels* de 1 a 49 pb) con la
//! frecuencia del alelo alternativo en cada población.
//!
//! Se **genera** (trasplante del generador de `src/population_snvs.rs` de la
//! etiqueta `v0.2.0-alfa-f5`: selección ponderada sin reemplazo por
//! Gumbel-top-k, perfiles de sustitución, espectros de frecuencias y la regla
//! de anclas de los *indels*, que salen ya normalizados) o se **suministra**
//! en un TSV de sitios con frecuencia, cuyas filas se juzgan contra la
//! referencia y se rechazan si no están normalizadas, mostrando su forma
//! normal.
//!
//! Los sitios cuyos alelos de referencia (con su ancla) comparten alguna base
//! forman un **locus compuesto**: una copia lleva como mucho uno de sus
//! alelos y las frecuencias del locus no suman más de 1 (en la matriz
//! generada se reparten «por el resto»).

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

use crate::reference::Reference;
use crate::rng::{
    LocalRng, RootSeed, WordSource, categorical, linear_uniform, log_uniform, neumaier_sum,
    open_unit, poisson, shuffle, uniform_below,
};

/// Longitud máxima de un *indel* pequeño; desde 50 pb es estructural.
pub const MAX_INDEL_LENGTH: usize = 49;
/// Alelos alternativos que caben en un locus compuesto (índice de un byte).
pub const LOCUS_ALTERNATE_LIMIT: usize = 255;
/// Proporción de inserciones por omisión (Montgomery y col., 2013, tabla 3).
pub const DEFAULT_INSERTION_FRACTION: f64 = 0.34;
/// Parámetro por omisión de la geométrica de la longitud (misma fuente).
pub const DEFAULT_LENGTH_GEOMETRIC_P: f64 = 0.30;
/// Tolerancia de la suma de frecuencias de un locus suministrado.
pub const FREQUENCY_SUM_TOLERANCE: f64 = 1e-9;

const HARRIS_PROFILE: &str =
    include_str!("../resources/f2_2_6/human_harris2017_snv12_approx_v1.tsv");
const HUMAN_SFS_PROFILE: &str =
    include_str!("../resources/f2_2_6/human_1000g_global_sfs_approx_v1.tsv");

/// Un sitio de la matriz. `pos` es base 0: la primera base de `reference`,
/// que en un *indel* es el ancla.
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    pub seq: usize,
    pub pos: usize,
    pub reference: Vec<u8>,
    pub alternate: Vec<u8>,
    /// Frecuencia del alternativo en cada población, en el orden de la
    /// configuración.
    pub frequencies: Vec<f64>,
}

/// La clase de un sitio, según su cambio sin las bases comunes
/// ([`Site::edit`]). `Complex` solo sale de lo suministrado con genotipos
/// por copia (formas 2 y 3): el alelo de una copia sobre un tramo en que
/// varios cambios suyos o de otras copias comparten bases.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SiteKind {
    Snp,
    Insertion,
    Deletion,
    Complex,
}

impl Site {
    /// Primera base de referencia después del sitio (base 0, exclusiva).
    #[must_use]
    pub fn end(&self) -> usize {
        self.pos + self.reference.len()
    }

    #[must_use]
    pub fn kind(&self) -> SiteKind {
        let (start, end, bases) = self.edit();
        match (end - start, bases.len()) {
            (1, 1) => SiteKind::Snp,
            (0, _) => SiteKind::Insertion,
            (_, 0) => SiteKind::Deletion,
            _ => SiteKind::Complex,
        }
    }

    /// El cambio sin las bases que `ref` y `alt` comparten, como `(inicio,
    /// fin, bases nuevas)` en base 0: se quita primero el prefijo común y
    /// después el sufijo común de lo que queda. En un sitio normalizado, un
    /// SNP cambia su base, una deleción quita las que siguen al ancla y una
    /// inserción pone las suyas detrás del ancla (un tramo vacío). Sin el
    /// ancla, el cambio de un sitio no pisa la base anterior a un
    /// microsatélite ni su última base, que pueden llevar otros cambios en la
    /// misma copia.
    #[must_use]
    pub fn edit(&self) -> (usize, usize, &[u8]) {
        let (reference, alternate) = (&self.reference, &self.alternate);
        let prefix = reference
            .iter()
            .zip(alternate)
            .take_while(|(r, a)| r == a)
            .count();
        let suffix = reference[prefix..]
            .iter()
            .rev()
            .zip(alternate[prefix..].iter().rev())
            .take_while(|(r, a)| r == a)
            .count();
        (
            self.pos + prefix,
            self.end() - suffix,
            &alternate[prefix..alternate.len() - suffix],
        )
    }

    /// Identidad textual, `secuencia:posición base 1:ref:alt`, con la que se
    /// nombran los ámbitos de azar del sitio.
    #[must_use]
    pub fn identity(&self, reference: &Reference) -> String {
        format!(
            "{}:{}:{}:{}",
            reference.sequences[self.seq].id,
            self.pos + 1,
            String::from_utf8_lossy(&self.reference),
            String::from_utf8_lossy(&self.alternate)
        )
    }
}

/// Sorteo categórico con los pesos acumulados ya calculados. Con un solo
/// peso positivo no consume azar, como [`categorical`].
#[derive(Clone, Debug)]
pub struct Categorical {
    cumulative: Vec<f64>,
    total: f64,
    only: Option<u8>,
    last_positive: u8,
}

impl Categorical {
    /// Prepara el sorteo; los pesos deben ser finitos, no negativos y con
    /// suma positiva.
    #[must_use]
    pub fn new(weights: &[f64]) -> Self {
        let mut cumulative = Vec::with_capacity(weights.len());
        let mut running = 0.0;
        for weight in weights {
            running += weight;
            cumulative.push(running);
        }
        let positives: Vec<usize> = (0..weights.len()).filter(|i| weights[*i] > 0.0).collect();
        Self {
            cumulative,
            total: neumaier_sum(weights.iter().copied()),
            only: (positives.len() == 1).then(|| positives[0] as u8),
            last_positive: positives.last().copied().unwrap_or(0) as u8,
        }
    }

    /// El índice sorteado: 0 es la referencia y `i` el sitio `i` del locus.
    pub fn sample(&self, rng: &mut impl WordSource) -> u8 {
        if let Some(only) = self.only {
            return only;
        }
        let target = open_unit(rng) * self.total;
        self.cumulative
            .iter()
            .position(|cumulative| *cumulative > target)
            .map_or(self.last_positive, |index| index as u8)
    }
}

/// Cómo sale el alelo de cada copia en un locus: sorteado con las
/// frecuencias de su población, **fijado** por lo suministrado con
/// genotipos por copia (formas 2 y 3, F1-SNV-07 y F1-SNV-08): el alelo de
/// cada copia de todo el escenario, individuo a individuo y copia a copia,
/// empaquetado ([`FixedAlleles`]), sin gastar azar; o **de sus portadores**,
/// las variantes privadas (F1-PRIV-02): solo las copias que lo llevan,
/// `(copia del escenario, alelo)` en orden de copia, y la referencia todas
/// las demás, sin gastar azar ni guardar nada por cada copia del escenario
/// (F1-RAP-01).
#[derive(Clone, Debug)]
pub enum Draw {
    Sampled(Vec<Categorical>),
    Fixed(FixedAlleles),
    Owned(Vec<(u32, u8)>),
}

/// **Los alelos fijados de un locus, empaquetados** (V2-ESC-04): el índice
/// del alelo de cada copia del escenario (0 es la referencia e `i` el sitio
/// `i` del locus) con 1, 2, 4 u 8 bits por copia, los que pide el mayor
/// índice del locus. Un locus bialélico, el caso de casi todos los
/// genotipos suministrados, ocupa un bit por copia: con los fundadores del
/// tomate de 10 Mb y 5000 individuos (unos 320 000 sitios y 10 000 copias),
/// unos 400 MB en vez de los 3,2 GB de un byte por copia.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FixedAlleles {
    /// Copias del escenario.
    copies: usize,
    /// Bits por copia: 1, 2, 4 u 8 (divisores de 64: una copia nunca
    /// queda partida entre dos palabras).
    width: u32,
    words: Vec<u64>,
}

impl FixedAlleles {
    /// Las copias `copies` con la referencia salvo las de `carriers`
    /// (`(copia, alelo)`, alelo de 1 a 255, en cualquier orden).
    #[must_use]
    pub fn from_carriers(copies: usize, carriers: &[(u32, u8)]) -> Self {
        let highest = carriers
            .iter()
            .map(|(_, allele)| *allele)
            .max()
            .unwrap_or(0);
        let width = match highest {
            0..=1 => 1,
            2..=3 => 2,
            4..=15 => 4,
            _ => 8,
        };
        let mut fixed = Self {
            copies,
            width,
            words: vec![0; (copies * width as usize).div_ceil(64)],
        };
        for (copy, allele) in carriers {
            let copy = *copy as usize;
            assert!(copy < copies, "copy {copy} of {copies}");
            let bit = copy * width as usize;
            fixed.words[bit / 64] |= u64::from(*allele) << (bit % 64);
        }
        fixed
    }

    /// Copias del escenario.
    #[must_use]
    pub fn len(&self) -> usize {
        self.copies
    }

    /// Si el locus no tiene ninguna copia (solo en pruebas sin individuos).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.copies == 0
    }

    /// El alelo de la copia `copy`.
    #[must_use]
    pub fn get(&self, copy: usize) -> u8 {
        debug_assert!(copy < self.copies);
        let bit = copy * self.width as usize;
        let mask = (1_u64 << self.width) - 1;
        ((self.words[bit / 64] >> (bit % 64)) & mask) as u8
    }

    /// Los alelos de las copias, en orden.
    pub fn iter(&self) -> impl Iterator<Item = u8> + '_ {
        (0..self.copies).map(|copy| self.get(copy))
    }

    /// Las copias que no llevan la referencia, `(copia, alelo)` en orden de
    /// copia, saltando de una vez las palabras sin ningún portador.
    pub fn carriers(&self) -> impl Iterator<Item = (u32, u8)> + '_ {
        let per_word = 64 / self.width as usize;
        self.words
            .iter()
            .enumerate()
            .filter(|(_, word)| **word != 0)
            .flat_map(move |(index, _)| {
                let first = index * per_word;
                (first..(first + per_word).min(self.copies)).filter_map(|copy| {
                    let allele = self.get(copy);
                    (allele > 0).then_some((copy as u32, allele))
                })
            })
    }

    /// Añade a `out` los alelos de las copias `first..first + count`.
    pub fn extend_copies(&self, first: usize, count: usize, out: &mut Vec<u8>) {
        out.extend((first..first + count).map(|copy| self.get(copy)));
    }

    /// Un byte por copia, en orden.
    #[must_use]
    pub fn to_vec(&self) -> Vec<u8> {
        self.iter().collect()
    }
}

impl From<Vec<u8>> for FixedAlleles {
    /// Empaqueta un byte por copia.
    fn from(row: Vec<u8>) -> Self {
        let carriers: Vec<(u32, u8)> = row
            .iter()
            .enumerate()
            .filter(|(_, allele)| **allele > 0)
            .map(|(copy, allele)| (copy as u32, *allele))
            .collect();
        Self::from_carriers(row.len(), &carriers)
    }
}

impl PartialEq<[u8]> for FixedAlleles {
    fn eq(&self, other: &[u8]) -> bool {
        self.copies == other.len() && self.iter().eq(other.iter().copied())
    }
}

/// Un locus compuesto: los sitios `first..last` de la matriz y el sorteo
/// (o los alelos fijados) de qué alelo lleva una copia.
#[derive(Clone, Debug)]
pub struct Locus {
    pub first: usize,
    pub last: usize,
    pub draw: Draw,
}

/// La matriz lista para sortear: sitios en orden canónico (secuencia,
/// posición, `ref`, `alt`) y sus loci compuestos, contiguos y en orden.
#[derive(Clone, Debug)]
pub struct Matrix {
    pub sites: Vec<Site>,
    pub loci: Vec<Locus>,
    /// Sitios descartados porque su frecuencia es 0 en todas las poblaciones.
    pub dropped_all_zero: usize,
}

// ---------------------------------------------------------------------------
// Configuración de la matriz generada
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Count {
    Exact(u64),
    Mean(f64),
    Density(f64),
}

/// Región con peso, en base 0 y semiabierta.
#[derive(Clone, Debug, PartialEq)]
pub struct Region {
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    pub weight: f64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SubstitutionProfile {
    Uniform,
    HumanHarris2017,
}

#[derive(Clone, Debug, PartialEq)]
pub struct IndelParameters {
    pub count: Count,
    pub insertion_fraction: f64,
    pub length_geometric_p: f64,
    pub max_length: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Component {
    Fixed {
        value: f64,
        weight: f64,
    },
    Interval {
        min: f64,
        max: f64,
        weight: f64,
        log: bool,
    },
}

impl Component {
    fn weight(&self) -> f64 {
        match self {
            Self::Fixed { weight, .. } | Self::Interval { weight, .. } => *weight,
        }
    }
}

/// Espectro de frecuencias de una población: componentes con peso, asignados
/// a cada sitio al azar (`exact = false`) o en proporción exacta por mayor
/// resto (`exact = true`).
#[derive(Clone, Debug, PartialEq)]
pub struct Spectrum {
    pub exact: bool,
    pub components: Vec<Component>,
}

impl Spectrum {
    /// Uniforme lineal entre dos cotas.
    #[must_use]
    pub fn uniform(min: f64, max: f64) -> Self {
        Self {
            exact: false,
            components: vec![Component::Interval {
                min,
                max,
                weight: 1.0,
                log: false,
            }],
        }
    }

    /// El espectro humano aproximado de 1000 Genomes, leído del recurso
    /// `resources/f2_2_6/human_1000g_global_sfs_approx_v1.tsv`.
    #[must_use]
    pub fn human_1000g() -> Self {
        let components = HUMAN_SFS_PROFILE
            .lines()
            .skip(1)
            .filter(|line| !line.trim().is_empty())
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                Component::Interval {
                    min: fields[1].parse().expect("profile minimum"),
                    max: fields[2].parse().expect("profile maximum"),
                    weight: fields[3].parse().expect("profile weight"),
                    log: fields[4] == "log_uniform",
                }
            })
            .collect();
        Self {
            exact: false,
            components,
        }
    }

    /// Comprueba pesos y cotas.
    pub fn check(&self, population: &str) -> Result<(), String> {
        let error = |detail: &str| {
            Err(format!(
                "espectro de frecuencias de la población «{population}»: {detail}"
            ))
        };
        if self.components.is_empty() {
            return error("no tiene componentes");
        }
        let mut total = 0.0;
        for component in &self.components {
            let weight = component.weight();
            if !weight.is_finite() || weight < 0.0 {
                return error("cada peso debe ser finito y no negativo");
            }
            total += weight;
            match component {
                Component::Fixed { value, .. } => {
                    if !value.is_finite() || !(0.0..=1.0).contains(value) {
                        return error("un valor fijo debe estar en [0, 1]");
                    }
                }
                Component::Interval { min, max, log, .. } => {
                    if !min.is_finite()
                        || !max.is_finite()
                        || *min < 0.0
                        || min >= max
                        || *max > 1.0
                    {
                        return error("cada intervalo necesita 0 ≤ min < max ≤ 1");
                    }
                    if *log && *min <= 0.0 {
                        return error("un intervalo logarítmico necesita min > 0");
                    }
                }
            }
        }
        if total <= 0.0 {
            return error("los pesos suman 0");
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct GenerateConfig {
    pub snps: Count,
    pub indels: Option<IndelParameters>,
    /// Regiones con peso; vacío es uniforme.
    pub regions: Vec<Region>,
    pub outside_weight: f64,
    pub substitution: SubstitutionProfile,
    /// Un espectro por población, en el orden de la configuración.
    pub spectra: Vec<(String, Spectrum)>,
    /// Tractos de microsatélite `(secuencia, inicio, fin)`, base 0,
    /// semiabiertos y ordenados: un *indel* no se ancla en ellos ni en la
    /// base anterior, y una deleción no los alcanza (F1-SNV-03, desde E2).
    pub tracts: Vec<(usize, usize, usize)>,
    /// Tramos `(secuencia, inicio, fin)` que lo generado no toca (F1-SNV-09):
    /// los de lo suministrado (con su ancla) y los microsatélites que tocan
    /// los genotipos suministrados; base 0, semiabiertos y ordenados por
    /// inicio (pueden solaparse). Ni un SNP ni el ancla de un *indel* caen
    /// dentro, y una deleción no los alcanza.
    pub occupied: Vec<(usize, usize, usize)>,
}

/// Lo que el generador sorteó, para `scenario.json`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GenerationReport {
    pub snps: u64,
    pub indels: u64,
    pub insertions: u64,
    pub deletions: u64,
}

// ---------------------------------------------------------------------------
// Generación
// ---------------------------------------------------------------------------

/// Peso espacial por posición, recorrido en orden de posición, con los
/// tractos de microsatélite de la secuencia.
struct SpatialWeights<'a> {
    regions: Vec<&'a Region>,
    outside: f64,
    cursor: usize,
    tracts: &'a [(usize, usize, usize)],
    tract_cursor: usize,
    occupied: &'a [(usize, usize, usize)],
    occupied_cursor: usize,
}

/// Los tramos de la secuencia `seq` de una lista ordenada.
fn spans_of(spans: &[(usize, usize, usize)], seq: usize) -> &[(usize, usize, usize)] {
    let first = spans.partition_point(|(s, _, _)| *s < seq);
    let last = spans.partition_point(|(s, _, _)| *s <= seq);
    &spans[first..last]
}

/// Dónde empieza el primer tramo de `spans` que empieza después de `pos` en
/// la secuencia `seq`, o `usize::MAX`.
fn next_start(spans: &[(usize, usize, usize)], seq: usize, pos: usize) -> usize {
    let next = spans.partition_point(|(s, start, _)| (*s, *start) <= (seq, pos));
    spans
        .get(next)
        .filter(|(s, _, _)| *s == seq)
        .map_or(usize::MAX, |(_, start, _)| *start)
}

impl<'a> SpatialWeights<'a> {
    fn new(config: &'a GenerateConfig, seq: usize) -> Self {
        let mut regions: Vec<&Region> = config.regions.iter().filter(|r| r.seq == seq).collect();
        regions.sort_by_key(|region| region.start);
        let outside = if config.regions.is_empty() {
            1.0
        } else {
            config.outside_weight
        };
        Self {
            regions,
            outside,
            cursor: 0,
            tracts: spans_of(&config.tracts, seq),
            tract_cursor: 0,
            occupied: spans_of(&config.occupied, seq),
            occupied_cursor: 0,
        }
    }

    /// Si `pos` está dentro de un sitio suministrado; las llamadas deben ir
    /// en orden creciente.
    fn is_occupied(&mut self, pos: usize) -> bool {
        while self.occupied_cursor < self.occupied.len()
            && self.occupied[self.occupied_cursor].2 <= pos
        {
            self.occupied_cursor += 1;
        }
        self.occupied
            .get(self.occupied_cursor)
            .is_some_and(|(_, start, _)| *start <= pos)
    }

    /// Si `pos` está en un tracto o es la base anterior a uno; las llamadas
    /// deben ir en orden creciente.
    fn blocks_anchor(&mut self, pos: usize) -> bool {
        while self.tract_cursor < self.tracts.len() && self.tracts[self.tract_cursor].2 <= pos {
            self.tract_cursor += 1;
        }
        self.tracts
            .get(self.tract_cursor)
            .is_some_and(|(_, start, _)| *start <= pos + 1)
    }

    /// Peso de la posición `pos`; las llamadas deben ir en orden creciente.
    fn at(&mut self, pos: usize) -> f64 {
        while self.cursor < self.regions.len() && self.regions[self.cursor].end <= pos {
            self.cursor += 1;
        }
        match self.regions.get(self.cursor) {
            Some(region) if region.start <= pos => region.weight,
            _ => self.outside,
        }
    }
}

fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// Peso de una base como sitio de SNP: `None` si no es A/C/G/T (no cuenta en
/// el índice canónico); cero si está en un sitio suministrado; si no, el
/// peso espacial.
fn snp_weight(bases: &[u8], pos: usize, spatial: &mut SpatialWeights<'_>) -> Option<f64> {
    if !is_acgt(bases[pos]) {
        return None;
    }
    let weight = spatial.at(pos);
    Some(if spatial.is_occupied(pos) {
        0.0
    } else {
        weight
    })
}

/// Peso de una base como **ancla de un *indel***: `None` si no es A/C/G/T;
/// cero si es la última de la secuencia (detrás no cabe una inserción ni
/// queda base tras una deleción), si está en un microsatélite o es la base
/// anterior a uno, o si está en un sitio suministrado; si no, el peso
/// espacial.
fn anchor_weight(bases: &[u8], pos: usize, spatial: &mut SpatialWeights<'_>) -> Option<f64> {
    if !is_acgt(bases[pos]) {
        return None;
    }
    let weight = spatial.at(pos);
    let blocked = spatial.blocks_anchor(pos) | spatial.is_occupied(pos);
    Some(if pos + 1 >= bases.len() || blocked {
        0.0
    } else {
        weight
    })
}

type WeightFn = fn(&[u8], usize, &mut SpatialWeights<'_>) -> Option<f64>;

fn count_positive(reference: &Reference, config: &GenerateConfig, weight: WeightFn) -> u64 {
    let mut available = 0;
    for (seq, sequence) in reference.sequences.iter().enumerate() {
        let mut spatial = SpatialWeights::new(config, seq);
        for pos in 0..sequence.bases.len() {
            if weight(&sequence.bases, pos, &mut spatial).is_some_and(|w| w > 0.0) {
                available += 1;
            }
        }
    }
    available
}

#[derive(Debug, PartialEq)]
struct Candidate {
    score: f64,
    canonical_index: u64,
    seq: usize,
    pos: usize,
}

impl Eq for Candidate {}

impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.score
            .total_cmp(&other.score)
            .then_with(|| other.canonical_index.cmp(&self.canonical_index))
    }
}

impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

/// **Selección ponderada sin reemplazo** por Gumbel-top-k: recorre las bases
/// en orden canónico; una con peso `None` no cuenta en el índice canónico,
/// una con peso cero cuenta pero no consume azar y cada una con peso positivo
/// consume una palabra. Devuelve `(secuencia, posición)` en orden.
fn select_positions(
    reference: &Reference,
    config: &GenerateConfig,
    mut rng: LocalRng,
    requested: usize,
    weight: WeightFn,
) -> Vec<(usize, usize)> {
    if requested == 0 {
        return Vec::new();
    }
    let mut selected = BinaryHeap::with_capacity(requested + 1);
    let mut canonical_index = 0_u64;
    for (seq, sequence) in reference.sequences.iter().enumerate() {
        let mut spatial = SpatialWeights::new(config, seq);
        for pos in 0..sequence.bases.len() {
            let Some(weight) = weight(&sequence.bases, pos, &mut spatial) else {
                continue;
            };
            let index = canonical_index;
            canonical_index += 1;
            if weight == 0.0 {
                continue;
            }
            let candidate = Candidate {
                score: libm::log(weight) - libm::log(-libm::log(open_unit(&mut rng))),
                canonical_index: index,
                seq,
                pos,
            };
            if selected.len() < requested {
                selected.push(Reverse(candidate));
            } else if let Some(lowest) = selected.peek()
                && candidate > lowest.0
            {
                selected.pop();
                selected.push(Reverse(candidate));
            }
        }
    }
    let mut positions: Vec<(usize, usize)> = selected
        .into_iter()
        .map(|Reverse(candidate)| (candidate.seq, candidate.pos))
        .collect();
    positions.sort_unstable();
    positions
}

fn resolve_count(
    count: Count,
    available: u64,
    seed: RootSeed,
    scope: &str,
    what: &str,
) -> Result<usize, String> {
    let requested = match count {
        Count::Exact(value) => value,
        Count::Mean(mean) => poisson(&mut seed.stream(scope, &[]), mean)?,
        Count::Density(density) => {
            poisson(&mut seed.stream(scope, &[]), density * available as f64)?
        }
    };
    if requested > available {
        return Err(format!(
            "se piden {requested} {what} pero solo hay {available} posiciones elegibles"
        ));
    }
    usize::try_from(requested).map_err(|_| format!("demasiados {what}: {requested}"))
}

pub(crate) fn substitution_weights(
    profile: SubstitutionProfile,
    reference: u8,
    alternatives: &[u8],
) -> Vec<f64> {
    match profile {
        SubstitutionProfile::Uniform => vec![1.0; alternatives.len()],
        SubstitutionProfile::HumanHarris2017 => {
            let mut table = BTreeMap::new();
            for line in HARRIS_PROFILE.lines().skip(1) {
                let mut fields = line.split('\t');
                if let (Some(change), Some(weight)) = (fields.next(), fields.next()) {
                    table.insert(change.to_owned(), weight.parse::<f64>().unwrap_or(0.0));
                }
            }
            alternatives
                .iter()
                .map(|alternate| {
                    let change = format!("{}>{}", char::from(reference), char::from(*alternate));
                    table.get(&change).copied().unwrap_or(0.0)
                })
                .collect()
        }
    }
}

/// Pesos de la geométrica truncada en `[1, max_length]`, `p (1 − p)^(k−1)`,
/// por productos sucesivos.
pub(crate) fn truncated_geometric_weights(p: f64, max_length: usize) -> Vec<f64> {
    let mut weights = Vec::with_capacity(max_length);
    let mut weight = p;
    for _ in 0..max_length {
        weights.push(weight);
        weight *= 1.0 - p;
    }
    weights
}

/// **La forma del *indel* de un ancla, normalizada por construcción**
/// (trasplante de `generated_indel_alleles`): `(ref, alt)`.
///
/// Una deleción de `k` solo puede tener las longitudes que dejan una base
/// detrás, no borran una N, no alcanzan el microsatélite siguiente (que
/// empieza en `next_tract`) y la dejan alineada a la izquierda
/// (`ref[a] ≠ ref[a + k]`); la geométrica se renormaliza entre ellas. Si no
/// queda ninguna, el *indel* es una inserción sin sortear la clase. La
/// inserción toma su longitud de la geométrica entera, bases A/C/G/T
/// uniformes y la última entre las tres distintas del ancla, que es lo que la
/// deja alineada.
pub(crate) fn indel_alleles(
    bases: &[u8],
    anchor: usize,
    next_tract: usize,
    parameters: &IndelParameters,
    geometric: &[f64],
    shape: &mut impl WordSource,
    content: &mut impl WordSource,
) -> (Vec<u8>, Vec<u8>) {
    let anchor_base = bases[anchor];
    let mut deletion_weights = vec![0.0; geometric.len()];
    for (index, weight) in geometric.iter().enumerate() {
        let last = anchor + index + 1;
        // Quedarse sin base detrás o pisar una N siguen rotas para toda
        // longitud mayor.
        if last + 1 >= bases.len() || !is_acgt(bases[last]) || last >= next_tract {
            break;
        }
        if bases[last] != anchor_base {
            deletion_weights[index] = *weight;
        }
    }
    let insertion = !deletion_weights.iter().any(|weight| *weight > 0.0)
        || categorical(
            shape,
            &[
                1.0 - parameters.insertion_fraction,
                parameters.insertion_fraction,
            ],
        ) == 1;
    if !insertion {
        let length = categorical(shape, &deletion_weights) + 1;
        return (bases[anchor..=anchor + length].to_vec(), vec![anchor_base]);
    }
    let length = categorical(shape, geometric) + 1;
    let mut alternate = vec![anchor_base];
    for _ in 1..length {
        alternate.push(b"ACGT"[uniform_below(content, 4) as usize]);
    }
    let others: Vec<u8> = b"ACGT"
        .iter()
        .copied()
        .filter(|b| *b != anchor_base)
        .collect();
    alternate.push(others[uniform_below(content, 3) as usize]);
    (vec![anchor_base], alternate)
}

/// Genera los sitios y sus frecuencias. Los sitios salen en orden canónico.
pub fn generate(
    config: &GenerateConfig,
    reference: &Reference,
    seed: RootSeed,
) -> Result<(Vec<Site>, GenerationReport), String> {
    let mut report = GenerationReport::default();
    let available = count_positive(reference, config, snp_weight);
    let requested = resolve_count(config.snps, available, seed, "snp_count", "SNP")?;
    let positions = select_positions(
        reference,
        config,
        seed.stream("snp_positions", &[]),
        requested,
        snp_weight,
    );
    let mut sites = Vec::with_capacity(positions.len());
    for (seq, pos) in positions {
        let sequence = &reference.sequences[seq];
        let reference_base = sequence.bases[pos];
        let alternatives: Vec<u8> = b"ACGT"
            .iter()
            .copied()
            .filter(|base| *base != reference_base)
            .collect();
        let position_text = (pos + 1).to_string();
        let mut rng = seed.stream("snp_alternate", &[&sequence.id, &position_text]);
        let weights = substitution_weights(config.substitution, reference_base, &alternatives);
        let alternate = alternatives[categorical(&mut rng, &weights)];
        sites.push(Site {
            seq,
            pos,
            reference: vec![reference_base],
            alternate: vec![alternate],
            frequencies: Vec::new(),
        });
    }
    report.snps = sites.len() as u64;
    if let Some(parameters) = &config.indels {
        let available = count_positive(reference, config, anchor_weight);
        let requested = resolve_count(parameters.count, available, seed, "indel_count", "indels")?;
        let anchors = select_positions(
            reference,
            config,
            seed.stream("indel_anchors", &[]),
            requested,
            anchor_weight,
        );
        let geometric =
            truncated_geometric_weights(parameters.length_geometric_p, parameters.max_length);
        for (seq, anchor) in anchors {
            let sequence = &reference.sequences[seq];
            let position_text = (anchor + 1).to_string();
            let mut shape = seed.stream("indel_shape", &[&sequence.id, &position_text]);
            let mut content = seed.stream("indel_content", &[&sequence.id, &position_text]);
            // Una deleción no alcanza el microsatélite ni el sitio
            // suministrado siguientes.
            let next_tract = next_start(&config.tracts, seq, anchor).min(next_start(
                &config.occupied,
                seq,
                anchor,
            ));
            let (reference_allele, alternate) = indel_alleles(
                &sequence.bases,
                anchor,
                next_tract,
                parameters,
                &geometric,
                &mut shape,
                &mut content,
            );
            if reference_allele.len() == 1 {
                report.insertions += 1;
            } else {
                report.deletions += 1;
            }
            sites.push(Site {
                seq,
                pos: anchor,
                reference: reference_allele,
                alternate,
                frequencies: Vec::new(),
            });
        }
        report.indels = report.insertions + report.deletions;
    }
    sort_sites(&mut sites);
    for (population, spectrum) in &config.spectra {
        let frequencies = sample_frequencies(spectrum, &sites, reference, seed, population);
        for (site, frequency) in sites.iter_mut().zip(frequencies) {
            site.frequencies.push(frequency);
        }
    }
    Ok((sites, report))
}

fn sort_sites(sites: &mut [Site]) {
    sites.sort_by(|left, right| {
        (left.seq, left.pos, &left.reference, &left.alternate).cmp(&(
            right.seq,
            right.pos,
            &right.reference,
            &right.alternate,
        ))
    });
}

fn sample_frequencies(
    spectrum: &Spectrum,
    sites: &[Site],
    reference: &Reference,
    seed: RootSeed,
    population: &str,
) -> Vec<f64> {
    let identities: Vec<String> = sites.iter().map(|site| site.identity(reference)).collect();
    let weights: Vec<f64> = spectrum.components.iter().map(Component::weight).collect();
    let assigned: Vec<usize> = if spectrum.exact {
        let counts = largest_remainder_counts(sites.len(), &weights);
        let mut permuted: Vec<usize> = (0..sites.len()).collect();
        permuted.sort_by(|left, right| identities[*left].cmp(&identities[*right]));
        shuffle(
            &mut seed.stream("frequency_exact", &[population]),
            &mut permuted,
        );
        let mut assigned = vec![0; sites.len()];
        let mut offset = 0;
        for (component, count) in counts.into_iter().enumerate() {
            for site in &permuted[offset..offset + count] {
                assigned[*site] = component;
            }
            offset += count;
        }
        assigned
    } else {
        identities
            .iter()
            .map(|identity| {
                categorical(
                    &mut seed.stream("frequency_component", &[population, identity]),
                    &weights,
                )
            })
            .collect()
    };
    identities
        .iter()
        .zip(assigned)
        .map(
            |(identity, component)| match spectrum.components[component] {
                Component::Fixed { value, .. } => value,
                Component::Interval { min, max, log, .. } => {
                    let mut rng = seed.stream("frequency_value", &[population, identity]);
                    if log {
                        log_uniform(&mut rng, min, max)
                    } else {
                        linear_uniform(&mut rng, min, max)
                    }
                }
            },
        )
        .collect()
}

fn largest_remainder_counts(count: usize, weights: &[f64]) -> Vec<usize> {
    let total = neumaier_sum(weights.iter().copied());
    let mut quotas: Vec<(usize, usize, f64)> = weights
        .iter()
        .enumerate()
        .map(|(index, weight)| {
            let quota = count as f64 * weight / total;
            let floor = quota.floor() as usize;
            (index, floor, quota - floor as f64)
        })
        .collect();
    let assigned: usize = quotas.iter().map(|(_, floor, _)| floor).sum();
    quotas.sort_by(|left, right| right.2.total_cmp(&left.2).then(left.0.cmp(&right.0)));
    for quota in quotas.iter_mut().take(count.saturating_sub(assigned)) {
        quota.1 += 1;
    }
    quotas.sort_by_key(|(index, _, _)| *index);
    quotas.into_iter().map(|(_, floor, _)| floor).collect()
}

// ---------------------------------------------------------------------------
// Matriz suministrada: TSV de sitios con frecuencia
// ---------------------------------------------------------------------------

/// Secuencia, posición base 0, `ref` y `alt` de un sitio suministrado.
type SiteKey = (usize, usize, Vec<u8>, Vec<u8>);

/// Cabecera exacta del TSV suministrado (posición base 1).
pub const SUPPLIED_HEADER: &str = "contig\tposition\tref\talt\tpopulation_id\talt_af";

/// Lee el TSV de sitios con frecuencia. Una población sin fila para un sitio
/// tiene frecuencia 0 en él.
pub fn parse_supplied(
    text: &str,
    reference: &Reference,
    populations: &[String],
) -> Result<Vec<Site>, String> {
    let mut lines = text.lines().enumerate();
    match lines.next() {
        Some((_, header)) if header.trim_end_matches('\r') == SUPPLIED_HEADER => {}
        _ => {
            return Err(format!(
                "la primera línea del TSV de sitios debe ser «{}»",
                SUPPLIED_HEADER.replace('\t', "<tab>")
            ));
        }
    }
    let mut by_site: BTreeMap<SiteKey, Vec<Option<f64>>> = BTreeMap::new();
    for (index, raw) in lines {
        let line = raw.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let row = index + 1;
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 6 {
            return Err(format!("línea {row} del TSV: se esperan 6 columnas"));
        }
        let seq = reference.index_of(fields[0]).ok_or_else(|| {
            format!(
                "línea {row} del TSV: la secuencia «{}» no existe",
                fields[0]
            )
        })?;
        let position: usize = fields[1]
            .parse()
            .ok()
            .filter(|position| *position >= 1)
            .ok_or_else(|| format!("línea {row} del TSV: posición «{}» inválida", fields[1]))?;
        let population = populations
            .iter()
            .position(|population| population == fields[4])
            .ok_or_else(|| {
                format!(
                    "línea {row} del TSV: la población «{}» no está declarada",
                    fields[4]
                )
            })?;
        let frequency: f64 = fields[5]
            .parse()
            .ok()
            .filter(|value: &f64| value.is_finite() && (0.0..=1.0).contains(value))
            .ok_or_else(|| {
                format!(
                    "línea {row} del TSV: alt_af «{}» debe estar en [0, 1]",
                    fields[5]
                )
            })?;
        let (reference_allele, alternate) = (fields[2].as_bytes(), fields[3].as_bytes());
        check_row(
            &reference.sequences[seq].bases,
            fields[0],
            position - 1,
            reference_allele,
            alternate,
        )
        .map_err(|detail| format!("línea {row} del TSV: {detail}"))?;
        let slot = by_site
            .entry((
                seq,
                position - 1,
                reference_allele.to_vec(),
                alternate.to_vec(),
            ))
            .or_insert_with(|| vec![None; populations.len()]);
        if slot[population].replace(frequency).is_some() {
            return Err(format!(
                "línea {row} del TSV: el sitio ya tiene frecuencia para la población «{}»",
                fields[4]
            ));
        }
    }
    let mut sites: Vec<Site> = by_site
        .into_iter()
        .map(|((seq, pos, reference, alternate), frequencies)| Site {
            seq,
            pos,
            reference,
            alternate,
            frequencies: frequencies.into_iter().map(|f| f.unwrap_or(0.0)).collect(),
        })
        .collect();
    sort_sites(&mut sites);
    Ok(sites)
}

/// Juzga una fila contra su secuencia: alelos A/C/G/T, forma de SNP o de
/// *indel* anclado, `ref` igual a la referencia, longitud de 1 a 49 pb, una
/// base detrás del `ref` en un *indel* y forma normalizada. La usan el TSV
/// de sitios, el VCF de frecuencias y los cambios por copia.
pub(crate) fn check_row(
    bases: &[u8],
    contig: &str,
    pos: usize,
    reference: &[u8],
    alternate: &[u8],
) -> Result<(), String> {
    let text = |allele: &[u8]| String::from_utf8_lossy(allele).into_owned();
    if reference.is_empty() || !reference.iter().all(|b| is_acgt(*b)) {
        return Err(format!(
            "ref «{}» debe ser A, C, G o T (una N no puede ser ancla ni SNP)",
            text(reference)
        ));
    }
    if alternate.is_empty() || !alternate.iter().all(|b| is_acgt(*b)) {
        return Err(format!("alt «{}» debe ser A, C, G o T", text(alternate)));
    }
    let anchored = reference[0] == alternate[0];
    let kind = match (reference.len(), alternate.len()) {
        (1, 1) if reference == alternate => return Err("ref y alt son iguales".to_owned()),
        (1, 1) => SiteKind::Snp,
        (1, _) if anchored => SiteKind::Insertion,
        (_, 1) if anchored => SiteKind::Deletion,
        _ => {
            return Err(format!(
                "{}>{} no es un SNP ni un indel anclado en su primera base",
                text(reference),
                text(alternate)
            ));
        }
    };
    let observed = bases.get(pos..pos + reference.len());
    if observed != Some(reference) {
        return Err(format!(
            "ref «{}» no coincide con la referencia en {contig}:{} («{}»)",
            text(reference),
            pos + 1,
            observed.map_or_else(|| "fuera de la secuencia".to_owned(), text)
        ));
    }
    if kind == SiteKind::Snp {
        return Ok(());
    }
    let length = reference.len().abs_diff(alternate.len());
    if length > MAX_INDEL_LENGTH {
        return Err(format!(
            "un indel de {length} pb no es pequeño (máximo {MAX_INDEL_LENGTH}; desde 50 es \
             estructural)"
        ));
    }
    if pos + reference.len() >= bases.len() {
        return Err(format!(
            "el indel en {contig}:{} necesita una base de la referencia detrás",
            pos + 1
        ));
    }
    match left_aligned_form(bases, pos, reference, alternate, kind) {
        None => Ok(()),
        Some(Some((normal_pos, normal_ref, normal_alt))) => Err(format!(
            "{contig}:{} {}>{} no está normalizado; su forma normal es {contig}:{} {}>{}",
            pos + 1,
            text(reference),
            text(alternate),
            normal_pos + 1,
            text(&normal_ref),
            text(&normal_alt)
        )),
        Some(None) => Err(format!(
            "{contig}:{} {}>{} no está normalizado y su forma alineada a la izquierda no deja \
             una base de anclaje delante",
            pos + 1,
            text(reference),
            text(alternate)
        )),
    }
}

fn is_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// `None` si el *indel* ya está alineado a la izquierda; si no, su forma
/// normalizada, o `Some(None)` si esa forma empezaría sin ancla delante
/// (trasplante de `left_aligned_form`). La deleción de `D` tras el ancla `a`
/// está alineada si `a ≠ último(D)`, y la inserción de `I`, si
/// `último(I) ≠ a`. El alineamiento no cruza una N: si el ancla llega a una,
/// no hay forma normal con ancla. En la primera base de la secuencia no hay
/// más izquierda adonde ir: un *indel* anclado ahí está normalizado aunque
/// la condición no se cumpla (`1 AA>A` sobre `AAAAC…`, como lo deja
/// `bcftools norm` y lo escribe la verdad), y es la forma normal de los que
/// se alinean hasta ella (revisión de la versión 0.5.0, caso límite 128).
/// Si esa primera base es una N, tampoco hay forma normal con ancla.
#[allow(clippy::type_complexity)]
fn left_aligned_form(
    bases: &[u8],
    pos: usize,
    reference: &[u8],
    alternate: &[u8],
    kind: SiteKind,
) -> Option<Option<(usize, Vec<u8>, Vec<u8>)>> {
    let mut anchor = pos;
    match kind {
        SiteKind::Snp | SiteKind::Complex => None,
        SiteKind::Deletion => {
            let length = reference.len() - 1;
            let aligned = |anchor: usize| anchor == 0 || bases[anchor] != bases[anchor + length];
            if aligned(anchor) {
                return None;
            }
            while !aligned(anchor) {
                anchor -= 1;
            }
            Some(is_base(bases[anchor]).then(|| {
                (
                    anchor,
                    bases[anchor..=anchor + length].to_vec(),
                    vec![bases[anchor]],
                )
            }))
        }
        SiteKind::Insertion => {
            let mut inserted = alternate[1..].to_vec();
            let aligned = |anchor: usize, inserted: &[u8]| {
                anchor == 0 || inserted.last() != Some(&bases[anchor])
            };
            if aligned(anchor, &inserted) {
                return None;
            }
            while !aligned(anchor, &inserted) {
                inserted.rotate_right(1);
                anchor -= 1;
            }
            Some(is_base(bases[anchor]).then(|| {
                let mut alternate = vec![bases[anchor]];
                alternate.extend_from_slice(&inserted);
                (anchor, vec![bases[anchor]], alternate)
            }))
        }
    }
}

// ---------------------------------------------------------------------------
// Loci compuestos
// ---------------------------------------------------------------------------

/// Agrupa los sitios en loci compuestos y prepara el sorteo. `generated`
/// decide qué se hace con un locus cuyas frecuencias suman más de 1: en la
/// matriz generada se reparten «por el resto» y en la suministrada se
/// rechaza. Los sitios con frecuencia 0 en todas las poblaciones se
/// descartan antes de agrupar: nunca aparecen y no deben unir loci.
pub fn build(sites: Vec<Site>, reference: &Reference, generated: bool) -> Result<Matrix, String> {
    build_named(sites, reference, generated, &[])
}

/// [`build`] con los nombres de las poblaciones, en el orden de las
/// frecuencias, para los mensajes; sin nombres, se dice su número.
pub fn build_named(
    mut sites: Vec<Site>,
    reference: &Reference,
    generated: bool,
    names: &[String],
) -> Result<Matrix, String> {
    let before = sites.len();
    sites.retain(|site| site.frequencies.iter().any(|f| *f > 0.0));
    let dropped_all_zero = before - sites.len();
    sort_sites(&mut sites);
    let ranges = composite_ranges(&sites);
    let mut loci = Vec::with_capacity(ranges.len());
    let populations = sites.first().map_or(0, |site| site.frequencies.len());
    for (first, last) in ranges {
        let describe = |sites: &[Site]| {
            let site = &sites[first];
            format!(
                "del locus compuesto que empieza en {}:{}",
                reference.sequences[site.seq].id,
                site.pos + 1
            )
        };
        let alternates = last - first;
        if alternates > LOCUS_ALTERNATE_LIMIT {
            let advice = if generated {
                "; baje el número, la media o la densidad de SNP e indels de [snvs]"
            } else {
                ""
            };
            return Err(format!(
                "el {} tiene {alternates} alelos alternativos (máximo {LOCUS_ALTERNATE_LIMIT}){advice}",
                &describe(&sites)[4..]
            ));
        }
        let mut alleles = Vec::with_capacity(populations);
        for population in 0..populations {
            if generated && alternates > 1 {
                // **Reparto por el resto**: en orden canónico,
                // efectiva_i = sorteada_i × (1 − Σ efectiva_j, j < i).
                let mut effective: Vec<f64> = Vec::with_capacity(alternates);
                for site in &mut sites[first..last] {
                    let sampled = site.frequencies[population];
                    let value = if effective.is_empty() {
                        sampled
                    } else {
                        sampled * (1.0 - neumaier_sum(effective.iter().copied())).max(0.0)
                    };
                    site.frequencies[population] = value;
                    effective.push(value);
                }
            }
            let frequencies: Vec<f64> = sites[first..last]
                .iter()
                .map(|site| site.frequencies[population])
                .collect();
            let sum = neumaier_sum(frequencies.iter().copied());
            if sum > 1.0 + FREQUENCY_SUM_TOLERANCE {
                return Err(format!(
                    "las frecuencias {} suman {sum} en {} (máximo 1)",
                    describe(&sites),
                    names.get(population).map_or_else(
                        || format!("la población número {}", population + 1),
                        |name| format!("la población «{name}»")
                    )
                ));
            }
            let mut weights = Vec::with_capacity(alternates + 1);
            weights.push((1.0 - sum).max(0.0));
            weights.extend(frequencies);
            alleles.push(Categorical::new(&weights));
        }
        loci.push(Locus {
            first,
            last,
            draw: Draw::Sampled(alleles),
        });
    }
    Ok(Matrix {
        sites,
        loci,
        dropped_all_zero,
    })
}

impl Matrix {
    /// La matriz sin los loci marcados en `remove` (los absorbidos por un
    /// microsatélite), con los índices de sitio rehechos. Los loci que quedan
    /// conservan su sorteo.
    #[must_use]
    pub fn without_loci(self, remove: &[bool]) -> Self {
        let mut sites = Vec::with_capacity(self.sites.len());
        let mut loci = Vec::with_capacity(self.loci.len());
        let mut old_sites: Vec<Option<Site>> = self.sites.into_iter().map(Some).collect();
        for (locus, removed) in self.loci.into_iter().zip(remove) {
            if *removed {
                continue;
            }
            let first = sites.len();
            for slot in &mut old_sites[locus.first..locus.last] {
                sites.push(slot.take().expect("each site belongs to one locus"));
            }
            loci.push(Locus {
                first,
                last: sites.len(),
                draw: locus.draw,
            });
        }
        Self {
            sites,
            loci,
            dropped_all_zero: self.dropped_all_zero,
        }
    }
}

impl Matrix {
    /// Los tramos `(secuencia, inicio, fin)` de sus loci, base 0 y
    /// semiabiertos, en orden: la unión de los `REF` con ancla de cada locus.
    #[must_use]
    pub fn spans(&self) -> Vec<(usize, usize, usize)> {
        self.loci
            .iter()
            .map(|locus| {
                let sites = &self.sites[locus.first..locus.last];
                let end = sites.iter().map(Site::end).max().unwrap_or(0);
                (sites[0].seq, sites[0].pos, end)
            })
            .collect()
    }

    /// **Junta matrices cuyos loci no comparten bases** (lo suministrado de
    /// cada forma y lo generado, F1-SNV-09) en una sola, con los loci en
    /// orden de posición. Si un locus de una comparte alguna base con uno de
    /// otra, lo suministrado choca consigo mismo y se rechaza, nombrando los
    /// dos; lo generado nunca debería chocar, porque evita lo suministrado.
    ///
    /// Cada parte va con el nombre de su fuente, para el mensaje.
    pub fn merge(parts: Vec<(Self, String)>, reference: &Reference) -> Result<Self, String> {
        let (parts, sources): (Vec<Self>, Vec<String>) = parts.into_iter().unzip();
        let mut order: Vec<((usize, usize, usize), usize, usize)> = Vec::new();
        for (part, matrix) in parts.iter().enumerate() {
            for (index, span) in matrix.spans().into_iter().enumerate() {
                order.push((span, part, index));
            }
        }
        order.sort_unstable();
        for pair in order.windows(2) {
            let ((seq, start, end), part, _) = pair[0];
            let ((next_seq, next_start, next_end), next_part, _) = pair[1];
            if seq == next_seq && next_start < end {
                let id = &reference.sequences[seq].id;
                return Err(format!(
                    "lo suministrado choca: el sitio de {id}:{}-{end} ({}) y el de \
                     {id}:{}-{next_end} ({}) comparten bases; cada base puede venir de una sola \
                     fuente",
                    start + 1,
                    sources[part],
                    next_start + 1,
                    sources[next_part]
                ));
            }
        }
        let dropped_all_zero = parts.iter().map(|m| m.dropped_all_zero).sum();
        let mut slots: Vec<Vec<Option<Locus>>> = Vec::with_capacity(parts.len());
        let mut part_sites: Vec<Vec<Option<Site>>> = Vec::with_capacity(parts.len());
        for matrix in parts {
            slots.push(matrix.loci.into_iter().map(Some).collect());
            part_sites.push(matrix.sites.into_iter().map(Some).collect());
        }
        let mut sites = Vec::with_capacity(part_sites.iter().map(Vec::len).sum());
        let mut loci = Vec::with_capacity(order.len());
        for (_, part, index) in order {
            let locus = slots[part][index].take().expect("each locus once");
            let first = sites.len();
            for slot in &mut part_sites[part][locus.first..locus.last] {
                sites.push(slot.take().expect("each site belongs to one locus"));
            }
            loci.push(Locus {
                first,
                last: sites.len(),
                draw: locus.draw,
            });
        }
        Ok(Self {
            sites,
            loci,
            dropped_all_zero,
        })
    }
}

/// Rangos de sitios contiguos que forman cada locus compuesto: los que
/// comparten alguna base de su `ref` con ancla, de forma transitiva; lo solo
/// adyacente no se une.
fn composite_ranges(sites: &[Site]) -> Vec<(usize, usize)> {
    let mut ranges = Vec::new();
    let mut start = 0;
    let mut end = 0;
    for (index, site) in sites.iter().enumerate() {
        if index > start && site.seq == sites[start].seq && site.pos < end {
            end = end.max(site.end());
            continue;
        }
        if index > 0 {
            ranges.push((start, index));
        }
        start = index;
        end = site.end();
    }
    if !sites.is_empty() {
        ranges.push((start, sites.len()));
    }
    ranges
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::reference::Sequence;
    use crate::rng::uniform_below;

    pub(crate) fn reference_of(bases: &[u8]) -> Reference {
        Reference {
            sequences: vec![Sequence {
                id: "chr1".to_owned(),
                bases: bases.to_vec(),
            }],
        }
    }

    pub(crate) fn site(pos1: usize, reference: &str, alternate: &str, frequency: f64) -> Site {
        Site {
            seq: 0,
            pos: pos1 - 1,
            reference: reference.as_bytes().to_vec(),
            alternate: alternate.as_bytes().to_vec(),
            frequencies: vec![frequency],
        }
    }

    fn base_config(snps: u64, indels: u64) -> GenerateConfig {
        GenerateConfig {
            snps: Count::Exact(snps),
            indels: (indels > 0).then_some(IndelParameters {
                count: Count::Exact(indels),
                insertion_fraction: DEFAULT_INSERTION_FRACTION,
                length_geometric_p: DEFAULT_LENGTH_GEOMETRIC_P,
                max_length: MAX_INDEL_LENGTH,
            }),
            regions: Vec::new(),
            outside_weight: 1.0,
            substitution: SubstitutionProfile::Uniform,
            spectra: vec![("P1".to_owned(), Spectrum::uniform(0.05, 0.5))],
            tracts: Vec::new(),
            occupied: Vec::new(),
        }
    }

    /// Caso límite 2: con todas las bases elegibles como ancla, la última de
    /// la secuencia nunca lo es y ningún *indel* la toca. Con 9 bases A/C/G/T
    /// y 8 anclas pedidas, el espacio elegible son exactamente las 8 primeras
    /// y pedir 9 falla: la variante que admitiese la última como ancla
    /// aceptaría las 9.
    #[test]
    fn the_last_base_is_never_an_indel_anchor() {
        let reference = reference_of(b"ACGTACGTA");
        let config = base_config(0, 8);
        let (sites, _) = generate(&config, &reference, RootSeed::from_bytes([5; 32])).unwrap();
        assert_eq!(sites.len(), 8);
        for site in &sites {
            assert!(site.end() < 9, "{site:?} touches the last base");
        }
        let error = generate(
            &base_config(0, 9),
            &reference,
            RootSeed::from_bytes([5; 32]),
        )
        .unwrap_err();
        assert!(error.contains("8 posiciones"), "{error}");
        for seed in 0..50_u8 {
            let reference = reference_of(b"ACGTTGCAACGT");
            let (sites, _) = generate(
                &base_config(0, 11),
                &reference,
                RootSeed::from_bytes([seed; 32]),
            )
            .unwrap();
            assert!(sites.iter().all(|site| site.end() < 12 && site.pos < 11));
        }
    }

    /// F1-SNV-03, desde la entrega 2: un *indel* generado no se ancla en un
    /// microsatélite ni en la base anterior a él, y una deleción no alcanza
    /// el siguiente. Con deleciones largas (geométrica de p = 0,1 hasta 20)
    /// y casi todas las anclas elegibles ocupadas, sin la regla caerían
    /// decenas en los tractos. Las anclas elegibles son las que quedan: pedir
    /// una más falla.
    #[test]
    fn generated_indels_avoid_microsatellite_tracts() {
        let mut bases = Vec::new();
        for _ in 0..20 {
            bases.extend_from_slice(b"GTCAGTCTGAGCATG");
            bases.extend_from_slice(&b"CA".repeat(8));
        }
        bases.extend_from_slice(b"GTCAGTCTGA");
        let reference = reference_of(&bases);
        let tracts: Vec<(usize, usize, usize)> =
            (0..20).map(|i| (0, i * 31 + 15, i * 31 + 31)).collect();
        let mut config = base_config(0, 1);
        config.tracts = tracts.clone();
        let parameters = config.indels.as_mut().unwrap();
        parameters.insertion_fraction = 0.3;
        parameters.length_geometric_p = 0.1;
        parameters.max_length = 20;
        // 630 bases: sin la última y sin 20 × 17 bloqueadas quedan 289.
        parameters.count = Count::Exact(289);
        let (sites, _) = generate(&config, &reference, RootSeed::from_bytes([8; 32])).unwrap();
        assert_eq!(sites.len(), 289);
        let mut deletions = 0;
        for site in &sites {
            for (_, start, end) in &tracts {
                assert!(
                    !(start - 1..*end).contains(&site.pos),
                    "{site:?} anchored in a tract"
                );
                if site.kind() == SiteKind::Deletion {
                    assert!(
                        site.end() <= *start || site.pos + 1 >= *end,
                        "{site:?} reaches a tract"
                    );
                }
            }
            deletions += usize::from(site.kind() == SiteKind::Deletion);
        }
        assert!(deletions > 100, "{deletions}");
        parameters_count(&mut config, 290);
        assert!(generate(&config, &reference, RootSeed::from_bytes([8; 32])).is_err());
    }

    fn parameters_count(config: &mut GenerateConfig, count: u64) {
        config.indels.as_mut().unwrap().count = Count::Exact(count);
    }

    /// Longitud de las inserciones generadas: la distribución realizada
    /// (media y fracción de longitud 1, con semilla fija) sigue la geométrica
    /// truncada pedida. Una longitud uniforme en `[1, 20]` daría media 10,5 y
    /// fracción 0,05 y no pasa las tolerancias.
    #[test]
    fn generated_insertion_lengths_follow_the_truncated_geometric() {
        let mut bases = Vec::new();
        for _ in 0..400 {
            bases.extend_from_slice(b"ACGTTGCAGC");
        }
        let reference = reference_of(&bases);
        let mut config = base_config(0, 3000);
        let parameters = config.indels.as_mut().unwrap();
        parameters.insertion_fraction = 1.0;
        parameters.length_geometric_p = 0.3;
        parameters.max_length = 20;
        // Fórmula escrita aparte, para no depender de la función probada.
        let weights: Vec<f64> = (0..20).map(|k| 0.3 * 0.7_f64.powi(k)).collect();
        let total: f64 = weights.iter().sum();
        let expected_one = weights[0] / total;
        let expected_mean: f64 = weights
            .iter()
            .enumerate()
            .map(|(index, weight)| (index + 1) as f64 * weight / total)
            .sum();
        let (sites, report) = generate(&config, &reference, RootSeed::from_bytes([7; 32])).unwrap();
        assert_eq!(report.insertions, 3000, "{report:?}");
        let lengths: Vec<f64> = sites
            .iter()
            .map(|site| (site.alternate.len() - 1) as f64)
            .collect();
        let mean = lengths.iter().sum::<f64>() / lengths.len() as f64;
        let one =
            lengths.iter().filter(|length| **length == 1.0).count() as f64 / lengths.len() as f64;
        assert!(
            (mean - expected_mean).abs() < 0.25,
            "{mean} vs {expected_mean}"
        );
        assert!((one - expected_one).abs() < 0.04, "{one} vs {expected_one}");
    }

    /// Caso límite 3 y 5: un ancla sin ninguna longitud de deleción válida da
    /// una inserción. En `AAAAAC`, toda deleción anclada en la base 1 quedaría
    /// sin alinear (borra una A y deja otra A delante) hasta la que borra la
    /// C, que no deja base detrás: el *indel* tiene que ser una inserción
    /// aunque la fracción de inserciones sea 0.
    #[test]
    fn an_anchor_without_a_valid_deletion_gives_an_insertion() {
        let bases = b"AAAAAC";
        let parameters = IndelParameters {
            count: Count::Exact(1),
            insertion_fraction: 0.0,
            length_geometric_p: 0.3,
            max_length: MAX_INDEL_LENGTH,
        };
        let geometric = truncated_geometric_weights(0.3, MAX_INDEL_LENGTH);
        let seed = RootSeed::from_bytes([9; 32]);
        for draw in 0..20 {
            let (reference, alternate) = indel_alleles(
                bases,
                0,
                usize::MAX,
                &parameters,
                &geometric,
                &mut seed.stream("shape", &[&draw.to_string()]),
                &mut seed.stream("content", &[&draw.to_string()]),
            );
            assert_eq!(reference, b"A");
            assert!(alternate.len() >= 2 && *alternate.last().unwrap() != b'A');
        }
        // Junto a una N: la deleción de la base 2 borraría la N.
        let (reference, alternate) = indel_alleles(
            b"ANCC",
            0,
            usize::MAX,
            &parameters,
            &geometric,
            &mut seed.stream("shape", &[]),
            &mut seed.stream("content", &[]),
        );
        assert_eq!(reference, b"A");
        assert!(alternate.len() >= 2);
    }

    /// Caso límite 5: con fracción de inserciones 0, toda deleción generada
    /// sale alineada a la izquierda (`ref[a] ≠ ref[a + k]`), con base detrás y
    /// sin borrar una N.
    #[test]
    fn generated_deletions_are_left_aligned_with_a_base_behind() {
        let mut bases = Vec::new();
        for _ in 0..200 {
            bases.extend_from_slice(b"AAACAGGGTTNTTA");
        }
        let reference = reference_of(&bases);
        let mut config = base_config(0, 1500);
        config.indels.as_mut().unwrap().insertion_fraction = 0.0;
        let (sites, report) = generate(&config, &reference, RootSeed::from_bytes([2; 32])).unwrap();
        assert!(report.deletions > 1000, "{report:?}");
        for site in sites
            .iter()
            .filter(|site| site.kind() == SiteKind::Deletion)
        {
            let last = site.end() - 1;
            assert_ne!(bases[site.pos], bases[last], "{site:?} is not left-aligned");
            assert!(site.end() < bases.len());
            assert!(!site.reference.contains(&b'N'));
            assert!(
                left_aligned_form(
                    &bases,
                    site.pos,
                    &site.reference,
                    &site.alternate,
                    SiteKind::Deletion
                )
                .is_none()
            );
        }
        for site in sites
            .iter()
            .filter(|site| site.kind() == SiteKind::Insertion)
        {
            assert_ne!(site.alternate.last(), Some(&bases[site.pos]));
        }
    }

    /// Caso límite 13: ni SNP ni ancla de *indel* sobre una N; la N tampoco
    /// cuenta como posición elegible.
    #[test]
    fn n_bases_are_never_snp_sites_nor_anchors() {
        let reference = reference_of(b"NNACNNGTNN");
        let (sites, _) = generate(
            &base_config(4, 0),
            &reference,
            RootSeed::from_bytes([1; 32]),
        )
        .unwrap();
        assert!(sites.iter().all(|site| site.reference != b"N"));
        assert!(
            generate(
                &base_config(5, 0),
                &reference,
                RootSeed::from_bytes([1; 32])
            )
            .is_err()
        );
        let (sites, _) = generate(
            &base_config(0, 3),
            &reference,
            RootSeed::from_bytes([1; 32]),
        )
        .unwrap();
        assert!(sites.iter().all(|site| site.reference[0] != b'N'));
    }

    /// Caso límite 4: una deleción solo está alineada si su ancla difiere de
    /// la última base borrada; la fila sin normalizar se rechaza mostrando su
    /// forma normal.
    #[test]
    fn supplied_rows_must_be_normalized_and_show_the_normal_form() {
        let reference = reference_of(b"GCAAAAT");
        let populations = ["P1".to_owned()];
        let header = SUPPLIED_HEADER;
        let error = parse_supplied(
            &format!("{header}\nchr1\t4\tAA\tA\tP1\t0.1\n"),
            &reference,
            &populations,
        )
        .unwrap_err();
        assert!(error.contains("chr1:2 CA>C"), "{error}");
        let error = parse_supplied(
            &format!("{header}\nchr1\t5\tA\tAA\tP1\t0.1\n"),
            &reference,
            &populations,
        )
        .unwrap_err();
        assert!(error.contains("chr1:2 C>CA"), "{error}");
        let sites = parse_supplied(
            &format!("{header}\nchr1\t2\tCA\tC\tP1\t0.1\nchr1\t6\tA\tAG\tP1\t0.2\n"),
            &reference,
            &populations,
        )
        .unwrap();
        assert_eq!(sites.len(), 2);
    }

    /// Caso límite 4 junto a una N: el alineamiento a la izquierda no cruza
    /// una N, de modo que el rechazo no propone una forma normal con una N de
    /// ancla (que también se rechazaría), sino que dice que no queda ancla.
    #[test]
    fn left_alignment_stops_at_an_n_and_never_proposes_an_n_anchor() {
        let reference = reference_of(b"GNAATCGTACGT");
        let populations = ["P1".to_owned()];
        for row in ["chr1\t3\tAA\tA", "chr1\t3\tA\tAA"] {
            let error = parse_supplied(
                &format!("{SUPPLIED_HEADER}\n{row}\tP1\t0.1\n"),
                &reference,
                &populations,
            )
            .unwrap_err();
            assert!(
                error.contains("no deja una base de anclaje delante"),
                "{error}"
            );
            assert!(!error.contains("su forma normal es"), "{error}");
        }
    }

    /// **Caso límite 128**, la primera base de la secuencia (hallazgo M2 de
    /// la revisión de la versión 0.5.0). Sobre `AAAACG…`, `1 AA>A` y
    /// `1 A>AA` son la forma normal (la de `bcftools norm` y la de la verdad,
    /// comprobado con `bcftools` 1.24): delante de la base 1 no hay adonde
    /// ir. Se aceptan, y las filas sin normalizar de la misma tirada se
    /// rechazan mostrando esa forma, también con un motivo de dos bases
    /// (`CACAC…`: `5 C>CAC` es `1 C>CAC` y `3 CAC>C`, `1 CAC>C`). Hasta la
    /// versión 0.5.0 todas se rechazaban con «no deja una base de anclaje
    /// delante», que no es verdad. Lo mismo para el VCF de frecuencias y los
    /// cambios por copia en `supplied::tests`.
    #[test]
    fn an_indel_aligned_to_the_first_base_of_a_sequence_is_normalized() {
        let reference = reference_of(b"AAAACGTTTTGCAGCAG");
        let populations = ["P1".to_owned()];
        let rows = |rows: &str| {
            parse_supplied(
                &format!("{SUPPLIED_HEADER}\n{rows}"),
                &reference,
                &populations,
            )
        };
        let sites = rows("chr1\t1\tAA\tA\tP1\t0.1\nchr1\t1\tA\tAA\tP1\t0.2\n").unwrap();
        assert_eq!(sites.len(), 2);
        for (row, normal) in [
            ("chr1\t3\tAA\tA", "su forma normal es chr1:1 AA>A"),
            ("chr1\t2\tAAA\tA", "su forma normal es chr1:1 AAA>A"),
            ("chr1\t4\tA\tAA", "su forma normal es chr1:1 A>AA"),
        ] {
            let error = rows(&format!("{row}\tP1\t0.1\n")).unwrap_err();
            assert!(error.contains(normal), "{error}");
        }
        let reference = reference_of(b"CACACGTTGCAGTCAGT");
        for (row, normal) in [
            ("chr1\t5\tC\tCAC", "su forma normal es chr1:1 C>CAC"),
            ("chr1\t3\tCAC\tC", "su forma normal es chr1:1 CAC>C"),
        ] {
            let error = parse_supplied(
                &format!("{SUPPLIED_HEADER}\n{row}\tP1\t0.1\n"),
                &reference,
                &populations,
            )
            .unwrap_err();
            assert!(error.contains(normal), "{error}");
        }
        let sites = parse_supplied(
            &format!("{SUPPLIED_HEADER}\nchr1\t1\tC\tCAC\tP1\t0.1\n"),
            &reference,
            &populations,
        )
        .unwrap();
        assert_eq!(sites.len(), 1);
        // Con una N en la primera base, sigue sin haber ancla.
        let reference = reference_of(b"NAAACGTTGCAGTCAGT");
        for row in ["chr1\t3\tAA\tA", "chr1\t3\tA\tAA"] {
            let error = parse_supplied(
                &format!("{SUPPLIED_HEADER}\n{row}\tP1\t0.1\n"),
                &reference,
                &populations,
            )
            .unwrap_err();
            assert!(
                error.contains("no deja una base de anclaje delante"),
                "{error}"
            );
        }
    }

    #[test]
    fn supplied_rows_are_checked_against_the_reference() {
        let reference = reference_of(b"GCANAAT");
        let populations = ["P1".to_owned(), "P2".to_owned()];
        let header = SUPPLIED_HEADER;
        let bad = [
            "chr1\t4\tN\tA\tP1\t0.1",   // SNP con REF=N
            "chr1\t3\tAN\tA\tP1\t0.1",  // ancla que no puede borrar una N
            "chr1\t1\tC\tA\tP1\t0.1",   // ref distinto de la referencia
            "chr1\t7\tT\tTA\tP1\t0.1",  // inserción tras la última base
            "chr1\t1\tGC\tAT\tP1\t0.1", // ni SNP ni indel anclado
            "chr2\t1\tG\tA\tP1\t0.1",   // secuencia inexistente
            "chr1\t1\tG\tA\tP3\t0.1",   // población no declarada
            "chr1\t1\tG\tA\tP1\t1.5",   // frecuencia fuera de [0, 1]
            "chr1\t1\tG\tG\tP1\t0.1",   // alt igual a ref
        ];
        for row in bad {
            assert!(
                parse_supplied(&format!("{header}\n{row}\n"), &reference, &populations).is_err(),
                "{row}"
            );
        }
        let long = format!("chr1\t1\tG\tG{}\tP1\t0.1", "C".repeat(50));
        assert!(parse_supplied(&format!("{header}\n{long}\n"), &reference, &populations).is_err());
        let duplicate = format!("{header}\nchr1\t1\tG\tA\tP1\t0.1\nchr1\t1\tG\tA\tP1\t0.2\n");
        assert!(parse_supplied(&duplicate, &reference, &populations).is_err());
        let sites = parse_supplied(
            &format!("{header}\nchr1\t1\tG\tA\tP2\t0.25\n"),
            &reference,
            &populations,
        )
        .unwrap();
        assert_eq!(sites[0].frequencies, [0.0, 0.25]);
    }

    /// Caso límite 7: lo solo adyacente queda separado y A-B-C se une aunque A
    /// y C no se toquen.
    #[test]
    fn composite_loci_are_transitive_and_adjacency_does_not_join() {
        let sites = vec![
            site(10, "ACG", "A", 0.1), // 10-12
            site(12, "G", "T", 0.1),   // comparte la 12
            site(13, "TTA", "T", 0.1), // adyacente: no se une
            site(15, "A", "C", 0.1),   // comparte la 15 con el anterior
            site(16, "C", "CA", 0.1),  // adyacente
        ];
        assert_eq!(composite_ranges(&sites), [(0, 2), (2, 4), (4, 5)]);
        let chain = vec![
            site(10, "ACG", "A", 0.1),
            site(12, "GTT", "G", 0.1),
            site(14, "T", "C", 0.1),
        ];
        assert_eq!(composite_ranges(&chain), [(0, 3)]);
        // El fin del locus es el **máximo** de los de sus sitios, no el del
        // último: el `C>G` de la 15 solo toca a la deleción larga, no al SNP
        // de la 11 que va entre los dos.
        let nested = vec![
            site(10, "ACGTACG", "A", 0.1), // 10-16
            site(11, "C", "T", 0.1),       // dentro
            site(15, "C", "G", 0.1),       // solo toca la deleción
        ];
        assert_eq!(composite_ranges(&nested), [(0, 3)]);
    }

    /// Caso límite 8: en la matriz generada, un locus cuyas frecuencias
    /// suman más de 1 se reparte por el resto; en la suministrada se rechaza.
    #[test]
    fn overlapping_generated_frequencies_are_split_by_the_remainder() {
        let reference = reference_of(b"ACGTACGTAC");
        let sites = vec![site(2, "CGT", "C", 0.7), site(3, "G", "A", 0.6)];
        let matrix = build(sites.clone(), &reference, true).unwrap();
        let effective: Vec<f64> = matrix.sites.iter().map(|s| s.frequencies[0]).collect();
        assert_eq!(effective[0], 0.7);
        assert!((effective[1] - 0.6 * 0.3).abs() < 1e-15);
        let error = build_named(sites, &reference, false, &["P1".to_owned()]).unwrap_err();
        assert!(
            error
                .starts_with("las frecuencias del locus compuesto que empieza en chr1:2 suman 1.2")
                && error.ends_with("en la población «P1» (máximo 1)"),
            "{error}"
        );
    }

    /// Caso límite 9: más de 255 alternativos o demasiados genotipos se
    /// rechazan antes de sortear.
    #[test]
    fn composite_locus_bounds_are_enforced() {
        let mut bases = vec![b'A'];
        bases.extend(std::iter::repeat_n(b'C', 300));
        bases.push(b'G');
        let reference = reference_of(&bases);
        let sites: Vec<Site> = (0..256)
            .map(|k| {
                let mut reference_allele = vec![b'A'];
                reference_allele.extend(std::iter::repeat_n(b'C', k + 1));
                site(
                    1,
                    std::str::from_utf8(&reference_allele).unwrap(),
                    "A",
                    0.001,
                )
            })
            .collect();
        let error = build(sites[..256].to_vec(), &reference, false).unwrap_err();
        assert!(
            error.starts_with("el locus compuesto que empieza en chr1:1 tiene 256 alelos"),
            "{error}"
        );
        assert!(!error.contains("[snvs]"), "{error}");
        // En la matriz generada, el mensaje dice qué bajar.
        let error = build(sites[..256].to_vec(), &reference, true).unwrap_err();
        assert!(
            error.starts_with("el locus compuesto que empieza en chr1:1 tiene 256 alelos")
                && error.ends_with(
                    "(máximo 255); baje el número, la media o la densidad de SNP e indels de [snvs]"
                ),
            "{error}"
        );
        // 255 alternativos caben: ya no hay tope de genotipos, que con
        // ploidía 2 habría rechazado más de 139.
        assert!(build(sites[..255].to_vec(), &reference, false).is_ok());
    }

    #[test]
    fn all_zero_sites_are_dropped_and_do_not_join_loci() {
        let reference = reference_of(b"ACGTACGTAC");
        let sites = vec![
            site(2, "C", "A", 0.1),
            site(2, "CGT", "C", 0.0),
            site(4, "T", "G", 0.2),
        ];
        let matrix = build(sites, &reference, false).unwrap();
        assert_eq!(matrix.dropped_all_zero, 1);
        assert_eq!(matrix.loci.len(), 2);
    }

    #[test]
    fn generation_is_reproducible_and_counts_are_exact() {
        let mut bases = Vec::new();
        for i in 0..5000_u32 {
            bases.push(b"ACGT"[(i.wrapping_mul(2_654_435_761) >> 30) as usize]);
        }
        let reference = reference_of(&bases);
        let config = base_config(300, 40);
        let seed = RootSeed::from_bytes([4; 32]);
        let (sites, report) = generate(&config, &reference, seed).unwrap();
        assert_eq!(report.snps, 300);
        assert_eq!(report.indels, 40);
        assert_eq!(sites.len(), 340);
        assert_eq!(generate(&config, &reference, seed).unwrap().0, sites);
        for site in &sites {
            let f = site.frequencies[0];
            assert!((0.05..0.5).contains(&f));
        }
    }

    /// El recuento de Poisson sale de su propio ámbito, con la media pedida o
    /// con la densidad por las posiciones elegibles: aquí 2000 bases C seguidas
    /// de 2000 N, que no cuentan (contarlas duplicaría la media).
    #[test]
    fn poisson_counts_use_the_mean_or_the_density_over_eligible_bases() {
        let mut bases = vec![b'C'; 2000];
        bases.extend_from_slice(&[b'N'; 2000]);
        let reference = reference_of(&bases);
        let seed = RootSeed::from_bytes([10; 32]);
        let mut config = base_config(0, 0);
        config.snps = Count::Mean(150.0);
        let (_, report) = generate(&config, &reference, seed).unwrap();
        let expected = poisson(&mut seed.stream("snp_count", &[]), 150.0).unwrap();
        assert_eq!(report.snps, expected);
        config.snps = Count::Density(0.05);
        let (_, report) = generate(&config, &reference, seed).unwrap();
        assert_eq!(
            report.snps,
            poisson(&mut seed.stream("snp_count", &[]), 100.0).unwrap()
        );
        config.indels = Some(IndelParameters {
            count: Count::Density(0.05),
            insertion_fraction: 0.5,
            length_geometric_p: 0.3,
            max_length: 10,
        });
        let (_, report) = generate(&config, &reference, seed).unwrap();
        // 2000 anclas posibles: la última base de la secuencia es una N.
        let indels = poisson(&mut seed.stream("indel_count", &[]), 0.05 * 2000.0).unwrap();
        assert_eq!(report.indels, indels);
    }

    #[test]
    fn weighted_regions_concentrate_the_sites() {
        let reference = reference_of(&[b'A'; 10_000]);
        let mut config = base_config(500, 0);
        config.regions = vec![Region {
            seq: 0,
            start: 0,
            end: 1000,
            weight: 1.0,
        }];
        config.outside_weight = 0.0;
        let (sites, _) = generate(&config, &reference, RootSeed::from_bytes([8; 32])).unwrap();
        assert!(sites.iter().all(|site| site.pos < 1000));
    }

    #[test]
    fn exact_spectrum_assignment_uses_the_largest_remainder() {
        assert_eq!(largest_remainder_counts(10, &[1.0, 1.0, 1.0]), [4, 3, 3]);
        let reference = reference_of(&[b'C'; 1000]);
        let mut config = base_config(100, 0);
        config.spectra = vec![(
            "P1".to_owned(),
            Spectrum {
                exact: true,
                components: vec![
                    Component::Fixed {
                        value: 0.5,
                        weight: 3.0,
                    },
                    Component::Fixed {
                        value: 0.1,
                        weight: 1.0,
                    },
                ],
            },
        )];
        let (sites, _) = generate(&config, &reference, RootSeed::from_bytes([6; 32])).unwrap();
        assert_eq!(sites.iter().filter(|s| s.frequencies[0] == 0.5).count(), 75);
    }

    /// El cambio de un sitio deja fuera las bases que `ref` y `alt`
    /// comparten, primero por delante y después por detrás: en un sitio
    /// normalizado es el de siempre (sin el ancla), y en el alelo de una
    /// copia sobre un tramo más ancho (lo suministrado con genotipos por
    /// copia) es solo lo que cambia. Muere si no se quita el sufijo común.
    #[test]
    fn the_change_of_a_site_leaves_out_the_bases_it_shares() {
        type Edit<'a> = (usize, usize, &'a [u8]);
        let cases: [(&str, &str, Edit<'_>, SiteKind); 7] = [
            ("C", "T", (9, 10, b"T"), SiteKind::Snp),
            ("C", "CTT", (10, 10, b"TT"), SiteKind::Insertion),
            ("CGT", "C", (10, 12, b""), SiteKind::Deletion),
            ("ATG", "ACG", (10, 11, b"C"), SiteKind::Snp),
            ("ATG", "ATGTG", (12, 12, b"TG"), SiteKind::Insertion),
            ("GCACA", "GCA", (12, 14, b""), SiteKind::Deletion),
            ("A", "CTG", (9, 10, b"CTG"), SiteKind::Complex),
        ];
        for (reference, alternate, edit, kind) in cases {
            let site = site(10, reference, alternate, 0.1);
            assert_eq!(site.edit(), edit, "{reference}>{alternate}");
            assert_eq!(site.kind(), kind, "{reference}>{alternate}");
        }
    }

    /// **F1-SNV-09**: lo generado no comparte ninguna base con lo
    /// suministrado. Con todas las posiciones elegibles pedidas, ningún SNP
    /// ni ancla cae en un tramo ocupado y pedir una más falla (lo ocupado no
    /// cuenta como elegible); con solo deleciones largas y todas las anclas,
    /// ninguna alcanza el tramo siguiente (las anclas justo delante, 10, 50
    /// y 100, quedan como inserciones). Muere si el SNP, el ancla o la
    /// longitud de la deleción ignoran lo ocupado.
    #[test]
    fn generated_sites_never_share_a_base_with_supplied_ones() {
        let mut rng = RootSeed::from_bytes([9; 32]).stream("reference", &[]);
        let bases: Vec<u8> = (0..300)
            .map(|_| b"ACGT"[uniform_below(&mut rng, 4) as usize])
            .collect();
        let reference = reference_of(&bases);
        let occupied = vec![(0, 10, 20), (0, 50, 53), (0, 100, 101)];
        let touches = |site: &Site| {
            occupied
                .iter()
                .any(|(_, start, end)| site.pos < *end && *start < site.end())
        };
        let free = 300 - 14;
        let mut config = base_config(free, 0);
        config.occupied = occupied.clone();
        let seed = RootSeed::from_bytes([3; 32]);
        let (sites, _) = generate(&config, &reference, seed).unwrap();
        assert_eq!(sites.len() as u64, free);
        assert!(!sites.iter().any(touches));
        config.snps = Count::Exact(free + 1);
        let error = generate(&config, &reference, seed).unwrap_err();
        assert!(error.contains(&format!("{free} posiciones")), "{error}");

        let anchors = 299 - 14;
        let mut config = base_config(0, anchors);
        config.occupied = occupied.clone();
        let parameters = config.indels.as_mut().unwrap();
        parameters.insertion_fraction = 0.0;
        parameters.length_geometric_p = 0.1;
        for round in 0..5_u8 {
            let (sites, report) =
                generate(&config, &reference, RootSeed::from_bytes([round; 32])).unwrap();
            assert_eq!(sites.len() as u64, anchors);
            assert!(!sites.iter().any(touches));
            assert!(report.deletions > 200, "{report:?}");
        }
        parameters_count(&mut config, anchors + 1);
        assert!(generate(&config, &reference, seed).is_err());
    }

    /// Juntar matrices deja los loci en orden de posición, cada uno con sus
    /// sitios; dos sitios de fuentes distintas que comparten una base se
    /// rechazan nombrando los dos.
    #[test]
    fn merging_keeps_position_order_and_rejects_sources_that_share_bases() {
        let reference = reference_of(b"ACGTACGTAC");
        let parts = || {
            vec![
                build(
                    vec![site(2, "C", "A", 0.1), site(8, "G", "T", 0.2)],
                    &reference,
                    false,
                )
                .unwrap(),
                build(vec![site(5, "A", "C", 0.3)], &reference, true).unwrap(),
            ]
        };
        let named = |parts: Vec<Matrix>| {
            parts
                .into_iter()
                .enumerate()
                .map(|(i, m)| (m, format!("fuente {i}")))
                .collect::<Vec<_>>()
        };
        let merged = Matrix::merge(named(parts()), &reference).unwrap();
        let got: Vec<(usize, f64)> = merged
            .sites
            .iter()
            .map(|s| (s.pos + 1, s.frequencies[0]))
            .collect();
        assert_eq!(got, [(2, 0.1), (5, 0.3), (8, 0.2)]);
        let ranges: Vec<(usize, usize)> = merged.loci.iter().map(|l| (l.first, l.last)).collect();
        assert_eq!(ranges, [(0, 1), (1, 2), (2, 3)]);
        let mut clashing = parts();
        clashing.push(build(vec![site(4, "TA", "T", 0.1)], &reference, false).unwrap());
        let error = Matrix::merge(named(clashing), &reference).unwrap_err();
        assert!(
            error.contains(
                "el sitio de chr1:4-5 (fuente 2) y el de chr1:5-5 (fuente 1) comparten bases; \
                 cada base puede venir de una sola fuente"
            ),
            "{error}"
        );
    }

    #[test]
    fn human_profiles_are_read_from_the_resources() {
        let spectrum = Spectrum::human_1000g();
        assert_eq!(spectrum.components.len(), 3);
        spectrum.check("P1").unwrap();
        let weights = substitution_weights(SubstitutionProfile::HumanHarris2017, b'C', b"AGT");
        assert!(weights[2] > weights[0] && weights[2] > weights[1]);
    }

    /// **Los alelos fijados empaquetados** (V2-ESC-04): con el mayor índice
    /// de alelo 1, 3, 15 y 255, cada copia ocupa 1, 2, 4 y 8 bits, y las
    /// copias a ambos lados del borde entre palabras (63 y 64, 127 y 128) y
    /// la última de una palabra a medias (130 de 131) devuelven su alelo,
    /// igual que la fila de un byte por copia de la que salen; los
    /// portadores salen en orden de copia y sin las de la referencia. Un
    /// locus bialélico de 10 000 copias ocupa 157 palabras: un bit por
    /// copia. Muere si el ancho no basta para el mayor índice, si una copia
    /// se lee de la palabra o del desplazamiento de otra, o si los
    /// portadores se saltan una palabra con alguno.
    #[test]
    fn fixed_alleles_pack_each_copy_in_the_bits_its_locus_needs() {
        let copies = 131;
        for (highest, width) in [(1_u8, 1_u32), (3, 2), (15, 4), (255, 8)] {
            let mut row = vec![0_u8; copies];
            for (index, copy) in [0, 1, 63, 64, 100, 127, 128, 130].into_iter().enumerate() {
                row[copy] = if index % 2 == 0 {
                    highest
                } else {
                    1 + index as u8 % highest
                };
            }
            let carriers: Vec<(u32, u8)> = row
                .iter()
                .enumerate()
                .filter(|(_, allele)| **allele > 0)
                .map(|(copy, allele)| (copy as u32, *allele))
                .rev()
                .collect();
            let fixed = FixedAlleles::from_carriers(copies, &carriers);
            assert_eq!(fixed.width, width, "highest {highest}");
            assert_eq!(fixed.to_vec(), row, "highest {highest}");
            assert_eq!(fixed, FixedAlleles::from(row.clone()));
            assert!(fixed == *row.as_slice());
            let mut sorted = carriers.clone();
            sorted.sort_unstable();
            assert_eq!(fixed.carriers().collect::<Vec<_>>(), sorted);
            let mut out = Vec::new();
            fixed.extend_copies(63, 2, &mut out);
            assert_eq!(out, row[63..65]);
        }
        let biallelic = FixedAlleles::from_carriers(10_000, &[(9_999, 1)]);
        assert_eq!(biallelic.words.len(), 157);
        assert_eq!(biallelic.carriers().collect::<Vec<_>>(), [(9_999, 1)]);
    }
}
