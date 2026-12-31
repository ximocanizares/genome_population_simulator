//! Cambios estructurales por individuo y copia (F1-EST-01 a 04): deleciones
//! e inserciones de 50 pb o más, duplicaciones en tándem e inversiones, con
//! recuento de Poisson por copia o lista explícita. Desde la entrega 6b
//! (F1-EST-07), también duplicaciones **dispersas** (la copia de una región
//! de origen insertada en otro sitio de la misma copia), duplicaciones
//! **invertidas** (en las dos clases) y **divergencia** de las repeticiones
//! añadidas por una duplicación.
//!
//! **Duplicación dispersa.** Tiene un destino como el de una inserción (ancla
//! `q`, lo insertado va entre `q` y `q+1`, huella `[q, q]`) y un **origen**,
//! las bases `s..s+longitud` de una secuencia, que se leen y no cambian. El
//! origen cuenta como una huella más: no comparte bases con ninguna huella ni
//! con el origen de otro estructural de su copia (ni con su propio destino).
//!
//! **Lo insertado por una duplicación** (en tándem: `copias − 1`
//! repeticiones delante del cuerpo original; dispersa: una) es el cuerpo con
//! los cambios de su copia, invertido y complementado si la duplicación es
//! invertida, y después, si su clase tiene divergencia, cada repetición con
//! sus cambios propios ([`Divergence`]).
//!
//! **Coordenadas.** Un estructural tiene una **base de anclaje** `p` (base 0,
//! la `POS` del VCF menos uno) y un **cuerpo**: la deleción borra, la
//! inversión invierte y complementa y la duplicación repite las bases
//! `p+1..=e`; la inserción pone sus bases entre `p` y `p+1`. Su **huella** es
//! `[p, e]` (en la inserción, `[p, p]`). Siempre queda al menos una base a cada
//! lado (F1-EST-02, caso límite 49): el ancla y la base `e+1`.
//!
//! **Normalizado de origen.** La deleción y la duplicación exigen que el ancla
//! y la última base del cuerpo difieran (si no, alineadas a la izquierda
//! empezarían antes); la inversión, que sus extremos no sean complementarios
//! (si no, recortada sería más corta); la última base de una inserción nunca es
//! la del ancla. En una duplicación en tándem invertida, la última base
//! insertada es la complementaria de la primera del cuerpo, y tampoco puede
//! repetir el ancla (sigue haciendo falta lo de la duplicación: su registro
//! simbólico, `<DUP:TANDEM>`, lo alinea `bcftools norm` igual); en una
//! dispersa, la última base insertada (la última del origen, o la
//! complementaria de la primera si es invertida). Así el registro
//! explícito ya está como lo deja `bcftools norm`. Lo sorteado que no lo
//! cumple se vuelve a sortear; lo escrito a mano se rechaza diciendo dónde
//! empezaría la forma alineada.
//!
//! **Sobre las variantes pequeñas de su propia copia** (*propuesto por el
//! implementador de E6 y aceptado por el responsable el 10/11/2026*): el
//! estructural actúa sobre la secuencia de la copia, y lo que el VCF no podría
//! reconstruir se anula en esa copia (su alelo pasa a ser el de referencia,
//! sin gastar azar):
//!
//! - la deleción y la inversión anulan las variantes pequeñas y el alelo del
//!   microsatélite de la copia cuyo registro posible toca la huella; la
//!   inversión deja así el tracto de referencia invertido y complementado
//!   (caso límite 52);
//! - la duplicación conserva lo que cae del todo dentro del cuerpo sin tocar
//!   su última base, que se copia con él (la dosis del caso límite 53), y anula
//!   lo que cruza sus bordes; la invertida, lo mismo con la primera base del
//!   cuerpo en lugar de la última (la que da la última base insertada);
//! - la dispersa trata su origen como el cuerpo de una duplicación (sin
//!   ancla) y su destino como una inserción;
//! - la inserción anula lo que toca su ancla;
//! - en todas, **un SNP de la copia en la base de anclaje se conserva** si el
//!   registro que lo contiene no puede pasar de esa base.
//!
//! «Registro posible» es el **envoltorio** del locus: la unión de los loci de
//! la matriz y de los microsatélites que comparten bases, y de los loci solo
//! adyacentes que la regla de la inserción justo antes del ancla juntaba
//! hasta la versión 0.5.3 (caso límite 18). Desde la 0.6.0 el escritor de la
//! verdad solo los junta con la excepción del microsatélite o la regla de los
//! registros que se anulan (F1-VER-02); el envoltorio conserva la unión
//! vieja, que anula de más y nunca de menos, para que los haplotipos no
//! cambien. Un registro de la verdad nunca sale de él, de modo que lo que se
//! conserva nunca comparte registro con la huella: la regla de los registros
//! que se anulan, que podría juntar una inserción con el microsatélite
//! pegado detrás (fuera del envoltorio), no funde cuando el fundido pisaría
//! la huella de un estructural de una copia que lleva alelo en él (su
//! guarda, decidida por el responsable el 05/12/2026).
//!
//! **El alelo `*`** (decidido por el responsable el 10/11/2026, DA-2 con la
//! precisión de la opción 1): una copia lleva `*` en un registro cuya
//! posición borró una deleción suya (estructural, o pequeña en el registro de
//! un estructural); si conserva esa base y solo pierde la cola, lleva 0. La
//! inversión y la duplicación no borran bases: la copia lleva 0.

use std::collections::BTreeMap;
use std::path::PathBuf;

use crate::cross::Footprint;
use crate::individual::PlacedRepeat;
use crate::matrix::{Draw, Locus, Matrix, Site, SiteKind};
use crate::microsatellite::Microsatellite;
use crate::reads::reverse_complement_into;
use crate::reference::Reference;
use crate::rng::{LocalRng, RootSeed, WordSource, bernoulli, categorical, poisson, uniform_below};
use crate::vcf::normalize;

/// Longitud mínima de un estructural (F1-EST-01, D3 de la propuesta).
pub const MIN_LENGTH: usize = 50;
/// Por encima de esta longitud del cambio, el registro es simbólico
/// (F1-EST-03).
pub const EXPLICIT_MAX_LENGTH: usize = 1000;
/// Tope de la longitud de un estructural, en la configuración y en la lista:
/// la función 1 trabaja con genomas de menos de 1 Mb, y así una longitud
/// absurda no desborda ni agota la memoria al crear una inserción.
pub const MAX_LENGTH: usize = 1_000_000;
/// Longitudes por omisión de una clase sorteada.
pub const DEFAULT_MIN_LENGTH: usize = 50;
pub const DEFAULT_MAX_LENGTH: usize = 2000;
/// Copias de una duplicación en tándem: 2 por omisión y como mucho 10
/// (F1-EST-02).
pub const DEFAULT_COPIES: u8 = 2;
pub const MAX_COPIES: u8 = 10;
/// Intentos de colocar un estructural sorteado antes de descartarlo.
pub const MAX_ATTEMPTS: usize = 10;
/// Cabecera de la lista explícita (desde la entrega 6b, F1-EST-07): con el
/// contig y la posición de origen de una duplicación dispersa y la
/// orientación de una duplicación.
pub const LIST_HEADER: &str = "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\t\
                               source_contig\tsource_position\torientation";
/// La cabecera de la entrega 6, sin las tres últimas columnas, que se sigue
/// admitiendo (las columnas que faltan valen `.`).
pub const LIST_HEADER_E6: &str = "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies";
/// Fracción de *indels* de la divergencia por omisión (F1-EST-07).
pub const DEFAULT_DIVERGENCE_INDEL_FRACTION: f64 = 0.1;

/// La clase de un estructural.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Class {
    Deletion,
    Insertion,
    TandemDuplication,
    Inversion,
    DispersedDuplication,
}

impl Class {
    pub const ALL: [Class; 5] = [
        Class::Deletion,
        Class::Insertion,
        Class::TandemDuplication,
        Class::Inversion,
        Class::DispersedDuplication,
    ];

    /// El nombre en la lista explícita.
    #[must_use]
    pub fn code(self) -> &'static str {
        match self {
            Class::Deletion => "DEL",
            Class::Insertion => "INS",
            Class::TandemDuplication => "DUP",
            Class::Inversion => "INV",
            Class::DispersedDuplication => "DISP",
        }
    }

    /// El `SVTYPE` de su registro: la dispersa es una inserción en el destino.
    #[must_use]
    pub fn svtype(self) -> &'static str {
        match self {
            Class::DispersedDuplication => "INS",
            other => other.code(),
        }
    }

    /// Si es una duplicación (en tándem o dispersa): lo que admite
    /// divergencia y orientación.
    #[must_use]
    pub fn is_duplication(self) -> bool {
        matches!(self, Class::TandemDuplication | Class::DispersedDuplication)
    }

    /// La clave de su sección en la configuración.
    #[must_use]
    pub fn key(self) -> &'static str {
        match self {
            Class::Deletion => "deletions",
            Class::Insertion => "insertions",
            Class::TandemDuplication => "tandem_duplications",
            Class::Inversion => "inversions",
            Class::DispersedDuplication => "dispersed_duplications",
        }
    }

    fn symbol(self) -> &'static [u8] {
        match self {
            Class::Deletion => b"<DEL>",
            Class::Insertion | Class::DispersedDuplication => b"<INS>",
            Class::TandemDuplication => b"<DUP:TANDEM>",
            Class::Inversion => b"<INV>",
        }
    }

    fn parse(text: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|class| class.code() == text)
    }

    fn index(self) -> usize {
        self as usize
    }
}

/// Los parámetros de una clase sorteada: media de Poisson por copia y
/// longitud uniforme en `[min_length, max_length]`; `copies` solo en la
/// duplicación en tándem. En las dos duplicaciones, además, la divergencia
/// (tasa de cambios por base de cada repetición añadida y fracción de ellos
/// que son *indels*) y la fracción de invertidas (F1-EST-07); en las demás
/// clases valen 0, 0,1 y 0. La divergencia de una clase vale también para
/// las duplicaciones de esa clase escritas en la lista.
#[derive(Clone, Debug, PartialEq)]
pub struct ClassConfig {
    pub mean: f64,
    pub min_length: usize,
    pub max_length: usize,
    pub copies: u8,
    pub divergence: f64,
    pub divergence_indel_fraction: f64,
    pub inverted_fraction: f64,
}

impl ClassConfig {
    /// Una clase sin divergencia ni invertidas.
    #[must_use]
    pub fn new(mean: f64, min_length: usize, max_length: usize, copies: u8) -> Self {
        Self {
            mean,
            min_length,
            max_length,
            copies,
            divergence: 0.0,
            divergence_indel_fraction: DEFAULT_DIVERGENCE_INDEL_FRACTION,
            inverted_fraction: 0.0,
        }
    }
}

/// La sección `[structural]`. `indel_length_p` y `indel_max_length` son la
/// ley de longitud de los *indels* pequeños de la matriz (`[snvs]`), que
/// siguen los *indels* de la divergencia.
#[derive(Clone, Debug, PartialEq)]
pub struct StructuralConfig {
    pub classes: Vec<(Class, ClassConfig)>,
    pub list: Option<PathBuf>,
    pub indel_length_p: f64,
    pub indel_max_length: usize,
}

impl StructuralConfig {
    /// Los parámetros de la clase `class`, si está configurada.
    #[must_use]
    pub fn class(&self, class: Class) -> Option<&ClassConfig> {
        self.classes
            .iter()
            .find(|(c, _)| *c == class)
            .map(|(_, parameters)| parameters)
    }
}

/// Un estructural de una copia. `copy` es la copia global (columna del
/// individuo × ploidía + copia); `length` es la del cuerpo (en la inserción,
/// la de lo insertado; en la dispersa, la del origen). `inverted`, solo en
/// una duplicación invertida; `source`, solo en la dispersa: la secuencia y
/// la primera base (base 0) de su origen.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Structural {
    pub class: Class,
    pub seq: usize,
    pub anchor: usize,
    pub length: usize,
    pub copies: u8,
    pub inserted: Vec<u8>,
    pub copy: u32,
    pub inverted: bool,
    pub source: Option<(usize, usize)>,
}

fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

/// La **divergencia** de una clase de duplicación (F1-EST-07): cada
/// repetición añadida recibe un recuento de Poisson de cambios, de media
/// `rate` × su longitud, en posiciones uniformes; cada uno es un *indel* con
/// probabilidad `indel_fraction` (mitad inserciones, mitad deleciones, con la
/// longitud de los *indels* pequeños de la matriz, `lengths`, y lo insertado
/// con la composición de la referencia) y si no, un cambio de base a una de
/// las otras tres.
#[derive(Clone, Debug, PartialEq)]
pub struct Divergence {
    pub rate: f64,
    pub indel_fraction: f64,
    /// Pesos de la longitud de un *indel*, de 1 en adelante: la geométrica
    /// truncada de `[snvs]`.
    pub lengths: Vec<f64>,
    /// La composición de bases de la referencia (A, C, G, T).
    pub composition: [f64; 4],
}

/// Lo que inserta una duplicación en su copia: las bases, dónde quedan en
/// ellas los tractos de microsatélite que siguen intactos (para el
/// tartamudeo), cuántos cambios de base e *indels* de la divergencia se
/// aplicaron y, por repetición añadida, esos cambios (para el fichero chain,
/// F1-VER-09).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Added {
    pub bases: Vec<u8>,
    pub tracts: Vec<PlacedRepeat>,
    pub base_changes: u64,
    pub indels: u64,
    pub changes: Vec<Vec<Change>>,
}

/// Un cambio aplicado de la divergencia, en coordenadas de la repetición: las
/// bases `[start, end)` pasan a ser `inserted` bases (una inserción tiene
/// `start == end`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Change {
    pub start: usize,
    pub end: usize,
    pub inserted: usize,
}

/// Un cambio sorteado de la divergencia, antes de aplicarlo.
#[derive(Clone, Debug)]
enum Drawn {
    Insertion(Vec<u8>),
    Deletion(usize),
    Substitution(u8),
}

/// **Divergencia de una repetición añadida** (F1-EST-07): sortea sus
/// cambios, los aplica en una pasada ordenada y añade el resultado a
/// `out.bases`. Devuelve los cambios aplicados.
///
/// *Propuesto por el implementador de E6b, pendiente del responsable:* un
/// *indel* queda dentro de su repetición: la inserción va delante de una de
/// sus bases y la deleción no pasa de su final. En la última repetición
/// insertada (la que da la última base del registro), la deleción tampoco se
/// lleva su última base, y el cambio de base en ella elige entre las que no
/// repiten el ancla (el normalizado del contrato), de modo que la última base
/// insertada nunca repite el ancla. Dos cambios que se pisan (el segundo cae
/// en lo que el primero ya cambió) se quedan en el primero; solo se cuentan
/// los aplicados.
fn diverge(
    repeat: &[u8],
    last: bool,
    anchor: u8,
    model: &Divergence,
    rng: &mut LocalRng,
    out: &mut Added,
) -> Result<Vec<Change>, String> {
    let length = repeat.len();
    if length == 0 {
        return Ok(Vec::new());
    }
    let count = poisson(rng, model.rate * length as f64)?;
    let mut drawn: Vec<(usize, u8, Drawn)> = Vec::with_capacity(count.min(1 << 20) as usize);
    for _ in 0..count {
        if bernoulli(rng, model.indel_fraction) {
            if bernoulli(rng, 0.5) {
                let at = uniform_below(rng, length as u64) as usize;
                let size = categorical(rng, &model.lengths) + 1;
                let content = (0..size)
                    .map(|_| b"ACGT"[categorical(rng, &model.composition)])
                    .collect();
                drawn.push((at, 0, Drawn::Insertion(content)));
            } else {
                let limit = length - usize::from(last);
                if limit == 0 {
                    continue;
                }
                let at = uniform_below(rng, limit as u64) as usize;
                let longest = model.lengths.len().min(limit - at);
                let size = categorical(rng, &model.lengths[..longest]) + 1;
                drawn.push((at, 1, Drawn::Deletion(size)));
            }
        } else {
            let at = uniform_below(rng, length as u64) as usize;
            let protected = last && at + 1 == length;
            let others: Vec<u8> = b"ACGT"
                .iter()
                .copied()
                .filter(|base| *base != repeat[at] && !(protected && *base == anchor))
                .collect();
            let base = others[uniform_below(rng, others.len() as u64) as usize];
            drawn.push((at, 1, Drawn::Substitution(base)));
        }
    }
    // Las inserciones van delante del cambio de la misma base; el orden de
    // sorteo deshace los empates.
    drawn.sort_by_key(|(at, rank, _)| (*at, *rank));
    let mut changes = Vec::with_capacity(drawn.len());
    let mut cursor = 0;
    for (at, _, change) in drawn {
        if at < cursor {
            continue;
        }
        out.bases.extend_from_slice(&repeat[cursor..at]);
        let (removed, inserted) = match &change {
            Drawn::Insertion(content) => {
                out.bases.extend_from_slice(content);
                out.indels += 1;
                (0, content.len())
            }
            Drawn::Deletion(size) => {
                out.indels += 1;
                (*size, 0)
            }
            Drawn::Substitution(base) => {
                out.bases.push(*base);
                out.base_changes += 1;
                (1, 1)
            }
        };
        changes.push(Change {
            start: at,
            end: at + removed,
            inserted,
        });
        cursor = at + removed;
    }
    out.bases.extend_from_slice(&repeat[cursor..]);
    Ok(changes)
}

/// Dónde empieza, tras los cambios `changes` de su repetición, el tracto
/// `[start, end)` de la repetición; `None` si un cambio le cae dentro (cambia
/// una de sus bases o inserta entre dos de ellas): ese tracto no tartamudea
/// (F1-EST-07). Una inserción justo delante o justo detrás no le cae dentro.
/// Una sola condición cubre los dos casos: una inserción entre dos bases del
/// tracto tiene `start < change.start = change.end < end`.
fn shifted(start: usize, end: usize, changes: &[Change]) -> Option<usize> {
    let mut shift = 0_isize;
    for change in changes {
        if change.end > start && change.start < end {
            return None;
        }
        if change.end <= start {
            shift += change.inserted as isize - (change.end - change.start) as isize;
        }
    }
    start.checked_add_signed(shift)
}

impl Structural {
    /// La última base de la huella: la del cuerpo, o el ancla en la inserción
    /// y en el destino de la dispersa. La suma es saturada por si acaso: la
    /// lista y la configuración ya rechazan longitudes por encima de
    /// [`MAX_LENGTH`], así que ninguna prueba puede ejercitar el
    /// desbordamiento desde fuera.
    #[must_use]
    pub fn last(&self) -> usize {
        match self.class {
            Class::Insertion | Class::DispersedDuplication => self.anchor,
            _ => self.anchor.saturating_add(self.length),
        }
    }

    /// La longitud del cambio, la que decide entre explícito y simbólico: en
    /// la duplicación en tándem, lo añadido; en la dispersa, su origen.
    /// *Propuesto por el implementador de E6b, pendiente del responsable:* se
    /// mide en la referencia, sin los cambios de la copia ni la divergencia,
    /// como en la entrega 6.
    #[must_use]
    pub fn change_length(&self) -> usize {
        match self.class {
            Class::TandemDuplication => self
                .length
                .saturating_mul(usize::from(self.copies.saturating_sub(1))),
            _ => self.length,
        }
    }

    /// Si su registro lleva la secuencia explícita (hasta 1000 pb).
    #[must_use]
    pub fn is_explicit(&self) -> bool {
        self.change_length() <= EXPLICIT_MAX_LENGTH
    }

    /// Cuántas repeticiones añade una duplicación (0 en las demás clases).
    #[must_use]
    pub fn added_repeats(&self) -> usize {
        match self.class {
            Class::TandemDuplication => usize::from(self.copies.saturating_sub(1)),
            Class::DispersedDuplication => 1,
            _ => 0,
        }
    }

    /// El tramo que copia una duplicación, `(secuencia, inicio, fin)` con fin
    /// exclusivo: el cuerpo de la de tándem o el origen de la dispersa.
    #[must_use]
    pub fn body(&self) -> (usize, usize, usize) {
        match self.source {
            Some((seq, start)) => (seq, start, start.saturating_add(self.length)),
            None => (self.seq, self.anchor + 1, self.last() + 1),
        }
    }

    /// Sus huellas, `(secuencia, primera, última)`: la de siempre y, en la
    /// dispersa, su origen.
    fn footprints(&self) -> impl Iterator<Item = (usize, usize, usize)> + '_ {
        let source = self.source.map(|(seq, start)| {
            (
                seq,
                start,
                start.saturating_add(self.length).saturating_sub(1),
            )
        });
        std::iter::once((self.seq, self.anchor, self.last())).chain(source)
    }

    /// Si dos estructurales de la misma copia se tocan: alguna de sus huellas
    /// (el origen de una dispersa también lo es) comparte bases con alguna
    /// de las del otro (dos de una copia no pueden tocarse).
    #[must_use]
    pub fn touches(&self, other: &Structural) -> bool {
        self.copy == other.copy
            && self.footprints().any(|(seq, first, last)| {
                other
                    .footprints()
                    .any(|(s, f, l)| s == seq && first <= l && f <= last)
            })
    }

    /// Si toca alguna de las huellas `placed`, de otros estructurales de su
    /// copia: lo mismo que [`Structural::touches`] con cada uno de ellos.
    fn touches_footprints(&self, placed: &[(usize, usize, usize)]) -> bool {
        self.footprints().any(|(seq, first, last)| {
            placed
                .iter()
                .any(|&(s, f, l)| s == seq && first <= l && f <= last)
        })
    }

    /// Si cabe sobre la secuencia `bases` de su ancla (F1-EST-02 y el
    /// normalizado de origen de la cabecera); si no, por qué. El origen de una
    /// dispersa se juzga en [`Structural::fits`].
    pub fn check(&self, bases: &[u8]) -> Result<(), String> {
        if self.class == Class::TandemDuplication && !(2..=MAX_COPIES).contains(&self.copies) {
            return Err(format!(
                "una duplicación lleva de 2 a {MAX_COPIES} copias; lleva {}",
                self.copies
            ));
        }
        let length = if self.class == Class::Insertion {
            self.inserted.len()
        } else {
            self.length
        };
        if length < MIN_LENGTH {
            return Err(format!(
                "mide {length} pb; un estructural mide al menos {MIN_LENGTH}"
            ));
        }
        let last = self.last();
        if last.saturating_add(1) >= bases.len() {
            return Err(format!(
                "debe dejar al menos una base a cada lado y llega a la base {} de una secuencia \
                 de {}",
                last + 2,
                bases.len()
            ));
        }
        let anchor = bases[self.anchor];
        if !is_acgt(anchor) {
            return Err(format!(
                "la base de anclaje ({}) no es A, C, G o T",
                self.anchor + 1
            ));
        }
        match self.class {
            Class::Deletion | Class::TandemDuplication => {
                if anchor == bases[last] {
                    let mut shift = 0;
                    while shift < self.anchor && bases[self.anchor - shift] == bases[last - shift] {
                        shift += 1;
                    }
                    return Err(format!(
                        "no está alineada a la izquierda: su ancla y la última base del cuerpo \
                         son iguales; alineada, su ancla sería la base {}",
                        self.anchor - shift + 1
                    ));
                }
                let first = bases[self.anchor + 1];
                if self.inverted && complement(first) == anchor {
                    return Err(format!(
                        "es invertida y su última base insertada, la complementaria de la primera \
                         del cuerpo ({}), repite la del ancla; elige otra posición",
                        first as char
                    ));
                }
            }
            Class::Inversion => {
                let (first, end) = (bases[self.anchor + 1], bases[last]);
                if !is_acgt(first) || !is_acgt(end) {
                    return Err("los extremos de la inversión deben ser A, C, G o T".to_owned());
                }
                if complement(first) == end {
                    return Err(format!(
                        "los extremos de la inversión son complementarios ({} y {}): recortada \
                         sería más corta; elige otros extremos",
                        first as char, end as char
                    ));
                }
            }
            Class::Insertion => {
                if self.inserted.last() == Some(&anchor) {
                    return Err("la última base insertada repite la del ancla".to_owned());
                }
            }
            Class::DispersedDuplication => {}
        }
        Ok(())
    }

    /// Si cabe en la referencia: [`Structural::check`] y, en una dispersa, su
    /// origen: dentro de su secuencia, sin contener el destino y con su
    /// última base insertada distinta del ancla (F1-EST-07). El destino (el
    /// ancla, tras la que va lo insertado) no puede caer dentro del origen:
    /// sí en la base anterior a él o en la primera después de él (F1-EST-08).
    pub fn fits(&self, reference: &Reference) -> Result<(), String> {
        let bases = &reference.sequences[self.seq].bases;
        self.check(bases)?;
        let Some((seq, start)) = self.source else {
            return Ok(());
        };
        let source = &reference.sequences[seq].bases;
        let end = start
            .checked_add(self.length)
            .filter(|end| *end <= source.len())
            .ok_or_else(|| {
                format!(
                    "el origen ({}, desde la base {}, {} pb) pasa del final de su secuencia ({})",
                    reference.sequences[seq].id,
                    start + 1,
                    self.length,
                    source.len()
                )
            })?;
        if seq == self.seq && (start..end).contains(&self.anchor) {
            return Err("el destino cae dentro del origen".to_owned());
        }
        let last_inserted = if self.inverted {
            complement(source[start])
        } else {
            source[end - 1]
        };
        if last_inserted == bases[self.anchor] {
            return Err(format!(
                "la última base insertada ({}{}) repite la del ancla; elige otro destino",
                last_inserted as char,
                if self.inverted {
                    ", la complementaria de la primera del origen"
                } else {
                    ", la última del origen"
                }
            ));
        }
        Ok(())
    }

    /// **Lo que inserta esta duplicación** en su copia: `body` es su cuerpo
    /// (u origen) con los cambios de la copia y `tracts`, dónde quedan en él
    /// sus tractos de microsatélite; `anchor`, la base de anclaje en la
    /// referencia. Cada repetición añadida es el cuerpo, invertido y
    /// complementado si la duplicación es invertida (también sus tractos, que
    /// se leen con el motivo complementado) y, con `divergence`, con sus
    /// cambios propios; un tracto con un cambio dentro no se devuelve.
    ///
    /// *Propuesto por el implementador de E6b, pendiente del responsable:* en
    /// la duplicación en tándem invertida, todas las repeticiones añadidas van
    /// invertidas y delante del cuerpo original, que no cambia (`ancla,
    /// inv(cuerpo), …, inv(cuerpo), cuerpo`).
    pub fn added(
        &self,
        body: &[u8],
        tracts: &[PlacedRepeat],
        anchor: u8,
        mut divergence: Option<(&Divergence, &mut LocalRng)>,
    ) -> Result<Added, String> {
        let repeats = self.added_repeats();
        let mut oriented = Vec::with_capacity(body.len());
        let oriented_tracts: Vec<PlacedRepeat> = if self.inverted {
            reverse_complement_into(body, &mut oriented);
            tracts
                .iter()
                .map(|tract| PlacedRepeat {
                    start: body.len() - tract.end,
                    end: body.len() - tract.start,
                    repeat: tract.repeat,
                    inverted: !tract.inverted,
                })
                .collect()
        } else {
            oriented.extend_from_slice(body);
            tracts.to_vec()
        };
        let mut added = Added {
            bases: Vec::with_capacity(body.len() * repeats),
            ..Added::default()
        };
        for repeat in 0..repeats {
            let offset = added.bases.len();
            let changes = match divergence.as_mut() {
                Some((model, rng)) if model.rate > 0.0 => diverge(
                    &oriented,
                    repeat + 1 == repeats,
                    anchor,
                    model,
                    rng,
                    &mut added,
                )?,
                _ => {
                    added.bases.extend_from_slice(&oriented);
                    Vec::new()
                }
            };
            for tract in &oriented_tracts {
                if let Some(start) = shifted(tract.start, tract.end, &changes) {
                    added.tracts.push(PlacedRepeat {
                        start: offset + start,
                        end: offset + start + (tract.end - tract.start),
                        ..*tract
                    });
                }
            }
            added.changes.push(changes);
        }
        Ok(added)
    }

    /// El cambio de la copia como sustitución del tramo `[start, end)` de la
    /// secuencia de su ancla por bases: la deleción y la inversión sustituyen
    /// el cuerpo; la inserción y las duplicaciones ponen bases detrás del
    /// ancla. `added` es lo que inserta la duplicación ([`Structural::added`]);
    /// sin él, el cuerpo de la referencia, orientado y sin divergencia.
    #[must_use]
    pub fn replacement(
        &self,
        reference: &Reference,
        added: Option<&[u8]>,
    ) -> (usize, usize, Vec<u8>) {
        let bases = &reference.sequences[self.seq].bases;
        let (start, end) = (self.anchor + 1, self.last() + 1);
        match self.class {
            Class::Deletion => (start, end, Vec::new()),
            Class::Insertion => (start, start, self.inserted.clone()),
            Class::Inversion => {
                let mut inverted = Vec::with_capacity(self.length);
                reverse_complement_into(&bases[start..end], &mut inverted);
                (start, end, inverted)
            }
            Class::TandemDuplication | Class::DispersedDuplication => {
                let inserted = match added {
                    Some(added) => added.to_vec(),
                    None => {
                        let (seq, from, to) = self.body();
                        let body = &reference.sequences[seq].bases[from..to];
                        let mut oriented = Vec::with_capacity(body.len());
                        if self.inverted {
                            reverse_complement_into(body, &mut oriented);
                        } else {
                            oriented.extend_from_slice(body);
                        }
                        oriented.repeat(self.added_repeats())
                    }
                };
                (start, start, inserted)
            }
        }
    }
}

/// El flujo de azar de la divergencia de una duplicación (F1-EST-07): uno
/// por duplicación, por su identidad (individuo, copia de 0 en adelante,
/// secuencia y ancla de su destino), del que salen sus repeticiones añadidas
/// una tras otra. Activar la divergencia no gasta azar de nada más.
#[must_use]
pub fn divergence_stream(
    seed: RootSeed,
    individual: &str,
    copy: usize,
    contig: &str,
    anchor: usize,
) -> LocalRng {
    seed.stream(
        "divergence",
        &[
            individual,
            &(copy + 1).to_string(),
            contig,
            &(anchor + 1).to_string(),
        ],
    )
}

/// Recuentos de los estructurales, para `scenario.json`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DrawReport {
    /// Colocados por clase, en el orden de [`Class::ALL`] (sorteados y de la
    /// lista).
    pub placed: [u64; 5],
    /// De la lista explícita.
    pub listed: u64,
    /// Sorteados que no cupieron tras [`MAX_ATTEMPTS`] intentos.
    pub not_placed: u64,
    /// Los heredados de los fundadores (entrega 22, V2-CON-04), uno por
    /// copia portadora, que también cuentan en `placed`; `None` sin
    /// `[founders] structural_rate`, y entonces `scenario.json` no los
    /// nombra.
    pub inherited: Option<u64>,
}

impl DrawReport {
    /// Suma a los colocados por clase los estructurales heredados de los
    /// fundadores, `inherited`: uno por alelo, con su lista de copias
    /// portadoras, que cuenta una vez por copia.
    pub fn add_inherited(&mut self, inherited: &[Shared]) {
        let mut total = 0;
        for shared in inherited {
            self.placed[shared.structural.class.index()] += shared.copies.len() as u64;
            total += shared.copies.len() as u64;
        }
        self.inherited = Some(total);
    }
}

/// La composición de bases de la referencia (A, C, G, T), con la que se
/// sortea el contenido de una inserción; uniforme si no hay ninguna.
pub(crate) fn composition(reference: &Reference) -> [f64; 4] {
    let mut counts = [0.0; 4];
    for sequence in &reference.sequences {
        for base in &sequence.bases {
            if let Some(index) = b"ACGT".iter().position(|b| b == base) {
                counts[index] += 1.0;
            }
        }
    }
    if counts.iter().all(|count| *count == 0.0) {
        [1.0; 4]
    } else {
        counts
    }
}

/// `length` bases con la composición dada; la última, distinta de `anchor`.
pub(crate) fn insertion_content(
    rng: &mut impl WordSource,
    weights: &[f64; 4],
    length: usize,
    anchor: u8,
) -> Vec<u8> {
    let mut content: Vec<u8> = (0..length - 1)
        .map(|_| b"ACGT"[categorical(rng, weights)])
        .collect();
    let mut last = *weights;
    if let Some(index) = b"ACGT".iter().position(|b| *b == anchor) {
        last[index] = 0.0;
    }
    if last.iter().all(|w| *w == 0.0) {
        last = [1.0; 4];
        if let Some(index) = b"ACGT".iter().position(|b| *b == anchor) {
            last[index] = 0.0;
        }
    }
    content.push(b"ACGT"[categorical(rng, &last)]);
    content
}

/// **Lista explícita**: un TSV con [`LIST_HEADER`]; `position` es la base de
/// anclaje en base 1 (la `POS` del VCF), en coordenadas de la referencia;
/// `class` es `DEL`, `INS`, `DUP`, `INV` o `DISP`; `length`, la del cuerpo,
/// la de lo insertado o la del origen; `copies`, `.` (o el número de copias
/// de una duplicación en tándem, 2 por omisión). Desde la entrega 6b
/// (F1-EST-07), `source_contig` y `source_position` dan el origen de una
/// dispersa (su primera base, en base 1) y son `.` en las demás clases;
/// `orientation` es `+` o `-` (invertida) en una duplicación, donde `.` vale
/// `+`, y `.` en las demás. *Propuesto por el implementador de E6b, pendiente
/// del responsable:* la cabecera de la entrega 6, sin esas tres columnas,
/// se sigue admitiendo. Lo que no cabe, o dos de una copia que se tocan, se
/// rechaza con la línea. El contenido de una inserción sale de un flujo
/// propio de su secuencia, posición y longitud: la misma inserción escrita en
/// dos copias es la misma secuencia.
pub fn parse_list(
    text: &str,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
    seed: RootSeed,
) -> Result<Vec<Structural>, String> {
    let mut lines = text.lines().enumerate();
    let columns = match lines
        .next()
        .map(|(_, header)| header.trim_end_matches('\r'))
    {
        Some(LIST_HEADER) => 10,
        Some(LIST_HEADER_E6) => 7,
        _ => {
            return Err(format!(
                "la primera línea de la lista de estructurales debe ser «{}» (o, sin las tres \
                 últimas columnas, la de la entrega 6)",
                LIST_HEADER.replace('\t', "<tab>")
            ));
        }
    };
    let weights = composition(reference);
    let mut listed: Vec<(Structural, usize)> = Vec::new();
    for (index, raw) in lines {
        let line = raw.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let number = index + 1;
        let at = |detail: String| format!("línea {number} de la lista de estructurales: {detail}");
        let mut fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != columns {
            return Err(at(format!("se esperan {columns} columnas")));
        }
        fields.resize(10, ".");
        let column = individuals
            .iter()
            .position(|id| id == fields[0])
            .ok_or_else(|| {
                at(format!(
                    "el individuo «{}» no está en la configuración",
                    fields[0]
                ))
            })?;
        let copy: usize = fields[1]
            .parse()
            .ok()
            .filter(|copy| (1..=ploidy).contains(copy))
            .ok_or_else(|| {
                at(format!(
                    "copy «{}» debe estar entre 1 y {ploidy}",
                    fields[1]
                ))
            })?;
        let seq = reference.index_of(fields[2]).ok_or_else(|| {
            at(format!(
                "la secuencia «{}» no está en la referencia",
                fields[2]
            ))
        })?;
        let anchor = fields[3]
            .parse::<usize>()
            .ok()
            .filter(|position| *position >= 1)
            .ok_or_else(|| at(format!("posición «{}» inválida", fields[3])))?
            - 1;
        let class = Class::parse(fields[4]).ok_or_else(|| {
            at(format!(
                "clase «{}» desconocida (DEL, INS, DUP, INV o DISP)",
                fields[4]
            ))
        })?;
        let length: usize = fields[5]
            .parse()
            .map_err(|_| at(format!("longitud «{}» inválida", fields[5])))?;
        if length > MAX_LENGTH {
            return Err(at(format!(
                "la longitud {length} pasa del tope de un estructural ({MAX_LENGTH})"
            )));
        }
        let copies = match (class, fields[6]) {
            (Class::TandemDuplication, ".") => DEFAULT_COPIES,
            (Class::TandemDuplication, text) => text
                .parse()
                .map_err(|_| at(format!("copias «{text}» inválidas")))?,
            (_, ".") => 1,
            (_, _) => {
                return Err(at(
                    "copies solo se escribe en una duplicación en tándem (DUP)".to_owned(),
                ));
            }
        };
        let source = match (class, fields[7], fields[8]) {
            (Class::DispersedDuplication, ".", _) | (Class::DispersedDuplication, _, ".") => {
                return Err(at(
                    "una duplicación dispersa (DISP) necesita source_contig y source_position, \
                     las columnas de la cabecera de 10"
                        .to_owned(),
                ));
            }
            (Class::DispersedDuplication, contig, position) => {
                let source_seq = reference.index_of(contig).ok_or_else(|| {
                    at(format!(
                        "la secuencia de origen «{contig}» no está en la referencia"
                    ))
                })?;
                let start = position
                    .parse::<usize>()
                    .ok()
                    .filter(|position| *position >= 1)
                    .ok_or_else(|| at(format!("posición de origen «{position}» inválida")))?;
                Some((source_seq, start - 1))
            }
            (_, ".", ".") => None,
            _ => {
                return Err(at(
                    "source_contig y source_position solo se escriben en una duplicación \
                     dispersa (DISP); en las demás clases, «.»"
                        .to_owned(),
                ));
            }
        };
        let inverted = match (class.is_duplication(), fields[9]) {
            (_, ".") | (true, "+") => false,
            (true, "-") => true,
            (true, other) => {
                return Err(at(format!("orientación «{other}» inválida (+, - o .)")));
            }
            (false, _) => {
                return Err(at(
                    "orientation solo se escribe en una duplicación (DUP o DISP)".to_owned(),
                ));
            }
        };
        let bases = &reference.sequences[seq].bases;
        if anchor >= bases.len() {
            return Err(at(format!(
                "la posición {} pasa del final de la secuencia ({})",
                anchor + 1,
                bases.len()
            )));
        }
        let inserted = if class == Class::Insertion && length >= 1 {
            let mut rng = seed.stream(
                "structural-list",
                &[fields[2], &(anchor + 1).to_string(), &length.to_string()],
            );
            insertion_content(&mut rng, &weights, length, bases[anchor])
        } else {
            Vec::new()
        };
        let structural = Structural {
            class,
            seq,
            anchor,
            length,
            copies,
            inserted,
            copy: (column * ploidy + copy - 1) as u32,
            inverted,
            source,
        };
        structural.fits(reference).map_err(at)?;
        if let Some((_, other)) = listed.iter().find(|(s, _)| s.touches(&structural)) {
            return Err(at(format!(
                "toca al estructural de la línea {other} en la misma copia; dos estructurales \
                 de una copia no pueden compartir bases"
            )));
        }
        listed.push((structural, number));
    }
    Ok(listed
        .into_iter()
        .map(|(structural, _)| structural)
        .collect())
}

/// La secuencia y la posición de la base `at` de la referencia contada de
/// principio a fin.
fn locate(reference: &Reference, mut at: usize) -> (usize, usize) {
    let mut seq = 0;
    while at >= reference.sequences[seq].bases.len() {
        at -= reference.sequences[seq].bases.len();
        seq += 1;
    }
    (seq, at)
}

/// **Sorteo** de los estructurales de cada copia, junto a los de la lista
/// (que fijan su sitio): por clase configurada, un recuento de Poisson con su
/// media por copia, y cada estructural con longitud uniforme y posición
/// uniforme en la referencia (la dispersa, también su origen). Lo que no
/// cabe (fuera de la secuencia, sin normalizar o tocando otro de la copia) se
/// vuelve a sortear hasta [`MAX_ATTEMPTS`] veces y después se descarta,
/// contado. Cada copia y clase tiene su flujo de azar (ámbito `structural`,
/// con individuo, copia y clase): añadir una clase o un individuo no cambia
/// lo demás. La dispersa se sortea la última de cada copia, de modo que
/// activarla no mueve las demás. La orientación de cada duplicación sale de
/// otro flujo (`structural-orientation`), que con `inverted_fraction = 0` no
/// se consume.
pub fn draw(
    config: &StructuralConfig,
    listed: Vec<Structural>,
    reference: &Reference,
    seed: RootSeed,
    individuals: &[String],
    ploidy: usize,
) -> Result<(Vec<Structural>, DrawReport), String> {
    draw_around(config, listed, &[], reference, seed, individuals, ploidy)
}

/// [`draw`] con los estructurales **heredados** de los fundadores
/// (versión 2, V2-CON-04): lo sorteado de cada copia no toca los heredados
/// de esa copia, como no toca los de la lista, pero los heredados no se
/// devuelven ni se cuentan en el informe (los cuenta el bloque `founders`
/// de `scenario.json`). Sin heredados, es [`draw`].
pub fn draw_around(
    config: &StructuralConfig,
    listed: Vec<Structural>,
    inherited: &[Shared],
    reference: &Reference,
    seed: RootSeed,
    individuals: &[String],
    ploidy: usize,
) -> Result<(Vec<Structural>, DrawReport), String> {
    let mut report = DrawReport {
        listed: listed.len() as u64,
        ..DrawReport::default()
    };
    let weights = composition(reference);
    let total: u64 = reference
        .sequences
        .iter()
        .map(|sequence| sequence.bases.len() as u64)
        .sum();
    let mut all = listed;
    // Las huellas de lo ya puesto en cada copia: basta para saber si un
    // candidato de esa copia toca algo ([`Structural::touches`]), sin copiar
    // en cada copia los heredados.
    let mut placed_by_copy: Vec<Vec<(usize, usize, usize)>> =
        vec![Vec::new(); individuals.len() * ploidy];
    for structural in &all {
        placed_by_copy[structural.copy as usize].extend(structural.footprints());
    }
    for shared in inherited {
        let footprints: Vec<_> = shared.structural.footprints().collect();
        for &copy in &shared.copies {
            placed_by_copy[copy as usize].extend_from_slice(&footprints);
        }
    }
    for (column, id) in individuals.iter().enumerate() {
        for local in 0..ploidy {
            let copy = column * ploidy + local;
            let copy_name = (local + 1).to_string();
            for (class, parameters) in &config.classes {
                let mut rng = seed.stream("structural", &[id, &copy_name, class.code()]);
                let mut orientation =
                    seed.stream("structural-orientation", &[id, &copy_name, class.code()]);
                let count = poisson(&mut rng, parameters.mean)?;
                for _ in 0..count {
                    let inverted = class.is_duplication()
                        && bernoulli(&mut orientation, parameters.inverted_fraction);
                    let mut placed = None;
                    for _ in 0..MAX_ATTEMPTS {
                        let span = (parameters.max_length - parameters.min_length + 1) as u64;
                        let length = parameters.min_length + uniform_below(&mut rng, span) as usize;
                        let (seq, at) = locate(reference, uniform_below(&mut rng, total) as usize);
                        let source = (*class == Class::DispersedDuplication)
                            .then(|| locate(reference, uniform_below(&mut rng, total) as usize));
                        let bases = &reference.sequences[seq].bases;
                        let mut candidate = Structural {
                            class: *class,
                            seq,
                            anchor: at,
                            length,
                            copies: parameters.copies,
                            inserted: Vec::new(),
                            copy: copy as u32,
                            inverted,
                            source,
                        };
                        if *class == Class::Insertion {
                            // Antes de crear el contenido: ancla y base detrás.
                            // Solo ahorra trabajo (la comprobación de después
                            // también lo rechaza); no es observable.
                            if !is_acgt(bases[at]) || at + 1 >= bases.len() {
                                continue;
                            }
                            candidate.inserted =
                                insertion_content(&mut rng, &weights, length, bases[at]);
                        }
                        if candidate.fits(reference).is_ok()
                            && !candidate.touches_footprints(&placed_by_copy[copy])
                        {
                            placed = Some(candidate);
                            break;
                        }
                    }
                    match placed {
                        Some(structural) => {
                            placed_by_copy[copy].extend(structural.footprints());
                            all.push(structural);
                        }
                        None => report.not_placed += 1,
                    }
                }
            }
        }
    }
    for structural in &all {
        report.placed[structural.class.index()] += 1;
    }
    all.sort_by_key(|s| (s.seq, s.anchor, s.class, s.copy, s.length));
    Ok((all, report))
}

/// Una variante pequeña de la verdad: un locus de la matriz o un
/// microsatélite.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Small {
    Locus(u32),
    Repeat(u32),
}

/// Lo que un estructural (`sv`, su índice en el plan) anula en cada una de
/// sus copias: una variante pequeña, salvo que la copia lleve en ella un SNP
/// en `keep_snp_at` (la base de anclaje).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Cancel {
    small: Small,
    sv: u32,
    keep_snp_at: Option<usize>,
}

/// **Un estructural y todas las copias que lo llevan** (entrega 24). Los de
/// cada copia (la lista y lo sorteado de `[structural]`) llevan una sola;
/// uno heredado de los fundadores (V2-CON-04) es el mismo alelo de msprime
/// en todas sus copias, y se guarda una sola vez: guardarlo copia a copia,
/// con lo que anula en cada una, no cabía en el tomate de 10 Mb con tres
/// poblaciones (más de 12 GB, por alelos que llevan miles de copias).
/// `copies` va en orden y sin repetidos, y `structural.copy` es la primera:
/// los campos son privados para que solo [`Shared::new`] y
/// [`Shared::single`] los creen.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Shared {
    structural: Structural,
    copies: Vec<u32>,
}

impl Shared {
    /// El estructural de una sola copia, la suya.
    #[must_use]
    pub fn single(structural: Structural) -> Self {
        Self {
            copies: vec![structural.copy],
            structural,
        }
    }

    /// El estructural `structural` en las copias `copies` (no vacías):
    /// las ordena y pone la primera en `structural.copy`.
    #[must_use]
    pub fn new(mut structural: Structural, mut copies: Vec<u32>) -> Self {
        copies.sort_unstable();
        copies.dedup();
        structural.copy = *copies.first().expect("a shared structural has copies");
        Self { structural, copies }
    }

    /// El estructural; su `copy` es la primera de [`Shared::copies`].
    #[must_use]
    pub fn structural(&self) -> &Structural {
        &self.structural
    }

    /// Las copias que lo llevan, en orden y sin repetidos.
    #[must_use]
    pub fn copies(&self) -> &[u32] {
        &self.copies
    }
}

/// Un registro estructural de la verdad, ya normalizado.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct SvRecord {
    pub seq: usize,
    pub pos: usize,
    pub reference: Vec<u8>,
    pub alternate: Vec<u8>,
    pub svtype: &'static str,
    pub svlen: usize,
    /// `END` en base 1, solo en los simbólicos.
    pub end: Option<usize>,
    /// `CN`, solo en la duplicación en tándem.
    pub copy_number: Option<u8>,
    /// Solo en la dispersa: la región de origen, `(secuencia, primera,
    /// última)` en base 0 (el campo `ORIGIN`).
    pub origin: Option<(usize, usize, usize)>,
    /// La marca `INVDUP`: una duplicación **simbólica** (en tándem o
    /// dispersa) cuya copia añadida va invertida y complementada
    /// (F1-EST-08, decidido por el responsable el 14/11/2026; caso límite
    /// 111). Las explícitas ya lo dicen con su secuencia.
    pub inverted_duplication: bool,
    pub carriers: Vec<u32>,
}

/// La clave de orden y de fusión de un registro estructural: todo salvo
/// quién lo lleva. Incluye `SVTYPE` y `SVLEN`, porque dos inserciones
/// simbólicas en la misma ancla tienen el mismo `ALT` y el mismo `END` aunque
/// midan distinto (hallazgo de la revisión de la entrega 6), el origen,
/// porque dos dispersas simbólicas en la misma ancla y de la misma longitud
/// pueden venir de sitios distintos, y la marca `INVDUP`, porque es del
/// registro: una simbólica invertida y otra que no lo es salen en dos
/// (decidido por el responsable el 14/11/2026).
type RecordKey<'a> = (
    usize,
    usize,
    &'a [u8],
    &'a [u8],
    &'static str,
    usize,
    Option<usize>,
    Option<u8>,
    Option<(usize, usize, usize)>,
    bool,
);

impl SvRecord {
    fn key(&self) -> RecordKey<'_> {
        (
            self.seq,
            self.pos,
            &self.reference,
            &self.alternate,
            self.svtype,
            self.svlen,
            self.end,
            self.copy_number,
            self.origin,
            self.inverted_duplication,
        )
    }

    #[must_use]
    pub fn is_symbolic(&self) -> bool {
        self.alternate.first() == Some(&b'<')
    }
}

/// **El plan**: los estructurales del escenario y lo que cada uno anula en su
/// copia, listo para la verdad y para construir las copias.
///
/// Cada estructural se guarda **una vez con todas sus copias** ([`Shared`]):
/// lo que anula y sus zonas son del estructural, y se aplican a cada copia
/// al usarlos. El campo `copy` de un estructural de varias copias es el de
/// la primera; quien recorre los de una copia ([`Plan::of_copy`]) no debe
/// leerlo. Las duplicaciones son de una sola copia de `[[populations]]` (los
/// fundadores solo heredan deleciones e inserciones, V2-CON-05).
///
/// **Las copias de los cruces** se añaden después ([`Plan::inherit`]) a las
/// de cada estructural que heredan: cuatro bytes por copia portadora y otros
/// ocho en `by_copy_svs`, lleve lo que lleve el estructural. Lo que inserta
/// una duplicación sigue siendo lo de su primera copia, la del parental
/// (V3-HER-05), y los alelos de esas copias llegan ya anulados: nada de lo
/// que anula el plan se les aplica (V3-HER-04).
#[derive(Clone, Debug, Default)]
pub struct Plan {
    svs: Vec<Structural>,
    /// Las copias de cada estructural de `svs`, en orden.
    copies: Vec<Vec<u32>>,
    /// La primera copia de los cruces, que van detrás de todas las de
    /// `[[populations]]`; `None` si no se ha heredado nada.
    first_inherited: Option<u32>,
    /// `(copia, índice en svs)`, en orden de copia, secuencia y posición.
    by_copy_svs: Vec<(u32, u32)>,
    /// Lo que anula cada estructural, en orden de variante pequeña.
    by_small: Vec<Cancel>,
    /// Lo mismo, en orden de estructural.
    by_sv: Vec<Cancel>,
    /// Cuerpos de las deleciones, `(secuencia, inicio, fin exclusivo,
    /// primera copia, índice en svs)`.
    deletions: Vec<(usize, usize, usize, u32, u32)>,
    max_deletion: usize,
    /// La divergencia de cada clase de duplicación que la tiene.
    divergences: Vec<(Class, Divergence)>,
    /// Las zonas de todos los estructurales con su primera copia y su
    /// índice en `svs`, en orden de secuencia e inicio ([`Plan::touching`]).
    zones: Vec<(Zone, u32, usize)>,
    /// La zona más larga, para buscar hacia atrás.
    max_zone: usize,
}

/// Lo que inserta una duplicación, para su registro: las bases, si el
/// registro es explícito; su longitud, si no (la de una dispersa simbólica
/// es su `SVLEN`); o nada, y entonces se toma el cuerpo de la referencia
/// orientado y sin divergencia.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum Inserted {
    #[default]
    FromReference,
    Bases(Vec<u8>),
    Length(usize),
}

/// Una zona de la huella de un estructural para lo que anula en su copia:
/// `[start, end)` de `seq`; `keep`, el tramo de un cuerpo cuyo contenido se
/// conserva (lo que cae del todo en él); `anchor`, la base de anclaje cuyo
/// SNP se conserva.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Zone {
    seq: usize,
    start: usize,
    end: usize,
    keep: Option<(usize, usize)>,
    anchor: Option<usize>,
}

impl Structural {
    /// Las zonas de su huella. Un cuerpo copiado conserva lo de dentro salvo
    /// lo que toca la base que da la última base insertada: la última del
    /// cuerpo, o la primera si la duplicación es invertida.
    fn zones(&self) -> Vec<Zone> {
        let (inverted, forward) = (usize::from(self.inverted), usize::from(!self.inverted));
        let main = Zone {
            seq: self.seq,
            start: self.anchor,
            end: self.last() + 1,
            keep: None,
            anchor: Some(self.anchor),
        };
        match self.class {
            Class::TandemDuplication => vec![Zone {
                keep: Some((self.anchor + 1 + inverted, self.last() + 1 - forward)),
                ..main
            }],
            Class::DispersedDuplication => {
                let (seq, start, end) = self.body();
                vec![
                    main,
                    Zone {
                        seq,
                        start,
                        end,
                        keep: Some((start + inverted, end - forward)),
                        anchor: None,
                    },
                ]
            }
            _ => vec![main],
        }
    }
}

/// **El tramo de registro de cada locus de la matriz**, `(secuencia, inicio,
/// fin)`: la unión de los `REF` con ancla de sus sitios, empezando donde
/// empezaría el más a la izquierda alineado como lo alinea el escritor de la
/// verdad. Lo suministrado con genotipos por copia (la forma 2) no tiene que
/// venir normalizado, y un `1009 TT>T` en una tira de T sale en el ancla de
/// la tira (hallazgo de la revisión de la entrega 6). Alinear cada sitio por
/// separado no basta con lo suministrado por copia: dos cambios de una copia
/// en loci distintos pueden combinarse en uno que se alinea más a la
/// izquierda que cada uno (casos límite 105 y 115); por eso el tramo de cada
/// locus de las formas 2 y 3 empieza también donde empieza la combinación
/// ([`combined_starts`]; hallazgo grave de la revisión de la versión 0.5.0).
/// Lo usan el envoltorio de los estructurales, lo que no puede pisar lo
/// generado, lo que no pueden pisar las variantes privadas y el suelo del
/// escritor de la verdad.
pub(crate) fn locus_spans(matrix: &Matrix, reference: &Reference) -> Vec<(usize, usize, usize)> {
    let aligned: Vec<usize> = matrix
        .sites
        .iter()
        .map(|site| aligned_start(site, reference))
        .collect();
    let mut spans: Vec<(usize, usize, usize)> = matrix
        .spans()
        .into_iter()
        .zip(&matrix.loci)
        .map(|((seq, start, end), locus)| {
            let leftmost = aligned[locus.first..locus.last]
                .iter()
                .copied()
                .min()
                .unwrap_or(start);
            (seq, start.min(leftmost), end)
        })
        .collect();
    combined_starts(matrix, reference, &aligned, &mut spans);
    spans
}

/// Dónde empieza el registro de `site` solo, alineado como lo alinea el
/// escritor de la verdad.
fn aligned_start(site: &Site, reference: &Reference) -> usize {
    normalize(
        &reference.sequences[site.seq].bases,
        site.pos,
        vec![site.reference.clone(), site.alternate.clone()],
    )
    .0
}

/// **Los cambios suministrados de una copia que se combinan** (hallazgo
/// grave de la revisión de la versión 0.5.0, el mismo supuesto que la
/// entrega 9 corrigió en el escritor de la verdad). Lo fijado por copia (las
/// formas 2 y 3, [`Draw::Fixed`]) no tiene que venir normalizado en
/// conjunto: `210 A>C` y `211 CC>C` en una copia, sobre una tirada de diez
/// `A` seguida de `CC`, son juntos una `A` menos, que la verdad escribe en el
/// ancla de la tirada, diez bases a la izquierda de los dos. Un registro de
/// la verdad lleva, de cada copia, los cambios suyos que caen en su tramo,
/// que son seguidos en el orden de la copia; y un registro multialélico no
/// empieza más a la izquierda que el de alguno de sus alelos solo. Así que
/// basta con mirar, en cada copia, cada tanda seguida de cambios suyos
/// `i..=j` alineada sola, y llevar el inicio de cada uno de sus loci hasta
/// el de la tanda. La tanda solo crece hacia la izquierda mientras su
/// registro empiece antes del primer cambio de la tanda y el cambio de
/// delante llegue a él: si no, la comparación por la derecha que alinea el
/// registro se detiene antes de ese cambio, y añadirlo no lleva el registro
/// más allá de su propio tramo, que ya está en el de su locus. Una tanda que
/// deja la copia como la referencia no da registro y se detiene. Cuando el
/// cambio de delante acaba justo donde empieza el registro, la tanda crece
/// sin necesidad (el registro se detiene en su ancla, que ese cambio no
/// toca): por eso cambiar `<` por `<=` en esa comparación no hace fallar
/// ninguna prueba; se deja `<` por prudencia.
///
/// Se lleva el inicio a **todos** los loci de la tanda, aunque llevarlo
/// solo al último (`j`) daría lo mismo, y por eso esa mutación no hace
/// fallar ninguna prueba: el tramo del último ya cubre los de los demás
/// (empieza en el inicio de la tanda y acaba después de ellos), y cada uso
/// de estos tramos toma su unión o su mínimo: el envoltorio une lo que se
/// pisa, el suelo del escritor y lo que no pueden pisar las privadas toman
/// el menor inicio de lo que falta o la unión, y el tracto que alcanza lo
/// suministrado busca el menor inicio de los tramos que acaban después
/// (`occupied_spans` en `run.rs`, que antes miraba solo el primero y no lo
/// habría sido). Se deja en todos porque así cada locus dice por sí solo
/// dónde puede empezar su registro.
///
/// Lo generado y las privadas no entran (vienen normalizados, uno por locus
/// y copia, y no pisan el tramo de lo suministrado); si alguna vez un
/// registro saliera del envoltorio, el escritor de la verdad se detiene en
/// vez de escribirlo ([`Plan::touching`]).
///
/// **Memoria** (V2-ESC-04). Solo una tanda que empieza en un cambio que se
/// alinea a la izquierda de su posición puede crecer, así que se parte de
/// esos cambios y, para cada copia que lleva uno, se busca hacia atrás el
/// cambio anterior de la copia en los loci vecinos. Hasta la entrega 19 se
/// reunían antes los `(copia, locus, sitio)` de todo lo fijado: con los
/// fundadores del tomate de 10 Mb y 5000 individuos eran 418 millones de
/// entradas y 6 GB de una vez, aunque todos sus cambios sean SNP.
fn combined_starts(
    matrix: &Matrix,
    reference: &Reference,
    aligned: &[usize],
    spans: &mut [(usize, usize, usize)],
) {
    let loci = &matrix.loci;
    let mut allele: Vec<u8> = Vec::new();
    // La tanda de la copia, `(locus, sitio)` del último cambio al primero.
    let mut batch: Vec<(usize, usize)> = Vec::new();
    for (index, locus) in loci.iter().enumerate() {
        let Draw::Fixed(row) = &locus.draw else {
            continue;
        };
        for (copy, carried) in row.carriers() {
            let site = locus.first + usize::from(carried) - 1;
            let last = &matrix.sites[site];
            let mut start = aligned[site];
            // Un cambio que se alinea solo donde está (todo SNP, y cualquier
            // cambio normalizado) no hace crecer ninguna tanda.
            if start >= last.pos {
                continue;
            }
            let bases = &reference.sequences[last.seq].bases;
            batch.clear();
            batch.push((index, site));
            loop {
                let (first_locus, first) = *batch.last().expect("never empty");
                if start >= matrix.sites[first].pos {
                    break;
                }
                // El cambio anterior de la copia. Los loci van en orden y no
                // se pisan, así que sus finales tampoco bajan: si un locus es
                // de otra secuencia o acaba antes de `start`, también los
                // anteriores, y el cambio anterior de la copia, esté donde
                // esté, no llega a la tanda.
                let previous = (0..first_locus)
                    .rev()
                    .take_while(|k| spans[*k].0 == last.seq && spans[*k].2 >= start)
                    .find_map(|k| match &loci[k].draw {
                        Draw::Fixed(row) => {
                            let allele = row.get(copy as usize);
                            (allele > 0).then(|| (k, loci[k].first + usize::from(allele) - 1))
                        }
                        _ => None,
                    });
                let Some((previous_locus, previous)) = previous else {
                    break;
                };
                // Como en el cálculo de antes. **Ninguna prueba puede
                // ejercitarlo**: [`crate::supplied::build_fixed`] reescribe
                // el alelo de cada copia sobre todo el tramo de su locus, de
                // modo que cada sitio fijado acaba donde su locus, y eso ya lo
                // mira la búsqueda de arriba.
                if matrix.sites[previous].end() < start {
                    break;
                }
                let low = matrix.sites[previous].pos;
                batch.push((previous_locus, previous));
                let high = last.end();
                allele.clear();
                let mut cursor = low;
                for &(_, site) in batch.iter().rev() {
                    let (from, to, new) = matrix.sites[site].edit();
                    allele.extend_from_slice(&bases[cursor..from]);
                    allele.extend_from_slice(new);
                    cursor = to;
                }
                allele.extend_from_slice(&bases[cursor..high]);
                if allele == bases[low..high] {
                    break;
                }
                start = normalize(bases, low, vec![bases[low..high].to_vec(), allele.clone()]).0;
                for &(locus, _) in &batch {
                    let span = &mut spans[locus];
                    span.1 = span.1.min(start);
                }
            }
        }
    }
}

/// Las copias que pueden llevar en `locus` un sitio que cumple `wanted`:
/// `None` si ninguna; todas si el locus se sortea (cualquiera puede);
/// las que lo llevan si está fijado o es de portadores.
fn possible_carriers(
    matrix: &Matrix,
    locus: &Locus,
    wanted: impl Fn(&Site) -> bool,
) -> Option<Carriers> {
    let sites = &matrix.sites[locus.first..locus.last];
    let allele_wanted = |allele: u8| allele > 0 && wanted(&sites[usize::from(allele) - 1]);
    match &locus.draw {
        Draw::Sampled(_) => sites.iter().any(&wanted).then_some(Carriers::All),
        Draw::Fixed(row) => {
            let copies: Vec<u32> = row
                .carriers()
                .filter(|(_, allele)| allele_wanted(*allele))
                .map(|(copy, _)| copy)
                .collect();
            (!copies.is_empty()).then_some(Carriers::Some(copies))
        }
        Draw::Owned(carriers) => {
            let copies: Vec<u32> = carriers
                .iter()
                .filter(|(_, allele)| allele_wanted(*allele))
                .map(|(copy, _)| *copy)
                .collect();
            (!copies.is_empty()).then_some(Carriers::Some(copies))
        }
    }
}

/// Copias que pueden llevar algo: todas, o las de la lista (en orden).
enum Carriers {
    All,
    Some(Vec<u32>),
}

impl Carriers {
    fn meets(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::All, _) | (_, Self::All) => true,
            (Self::Some(left), Self::Some(right)) => {
                left.iter().any(|c| right.binary_search(c).is_ok())
            }
        }
    }
}

/// **La regla de la inserción justo antes del ancla** (caso límite 18), como
/// la aplicaba el escritor de la verdad hasta la versión 0.5.3: el locus
/// `next`, que empieza donde acaban `members`, salía en el mismo registro si
/// alguna copia podía llevar a la vez una inserción anclada en la última
/// base de `members` (su cambio es un tramo vacío en `end`) y algún sitio de
/// `next`, que empieza ahí. Desde la 0.6.0 el escritor solo los junta con la
/// excepción del microsatélite o la regla de los registros que se anulan
/// (F1-VER-02); el envoltorio conserva esta unión (F1-EST-06) para que lo
/// anulado, y con ello los haplotipos, no cambien.
fn may_join(matrix: &Matrix, members: &[Small], end: usize, next: &Locus) -> bool {
    // Un locus que empieza en `end` lo empieza con un sitio suyo; solo lo
    // suministrado sin normalizar podría tenerlo más a la derecha, y unirlo
    // entonces es anular de más, no de menos.
    let Some(right) = possible_carriers(matrix, next, |_| true) else {
        return false;
    };
    members.iter().any(|small| {
        let Small::Locus(index) = small else {
            return false;
        };
        possible_carriers(matrix, &matrix.loci[*index as usize], |site| {
            let (start, stop, _) = site.edit();
            start == stop && start == end
        })
        .is_some_and(|left| left.meets(&right))
    })
}

/// El envoltorio de cada variante pequeña: los tramos de registro
/// ([`locus_spans`]; microsatélite con su ancla y el tracto) unidos cuando
/// comparten bases, y los loci de la matriz solo adyacentes que el escritor
/// de la verdad **podía** juntar en un registro hasta la versión 0.5.3
/// ([`may_join`]; el que el
/// grupo tenga un microsatélite no lo impide, porque si ninguna copia lo
/// realiza el escritor no lo ve). Unir todo lo adyacente anulaba de más: una variante de otra copia pegada al ancla de
/// un estructural le quitaba a la copia del estructural el SNP de su ancla
/// (hallazgo de la revisión de la entrega 7; ya ocurría en la entrega 6 con
/// lo suministrado). Lo solo adyacente con un microsatélite no se une: la
/// regla vieja no juntaba registros de microsatélite. La de los registros que
/// se anulan (desde la 0.6.0) sí puede juntar una inserción con el
/// microsatélite pegado detrás, y por eso no funde cuando el fundido pisaría
/// la huella de un estructural de una copia que lleva alelo en él (su
/// guarda, en el escritor de la verdad). Devuelve `(secuencia, inicio, fin,
/// miembros)` en orden.
fn envelopes(
    matrix: &Matrix,
    repeats: &[Microsatellite],
    reference: &Reference,
) -> Vec<(usize, usize, usize, Vec<Small>)> {
    let mut items: Vec<(usize, usize, usize, Small)> = locus_spans(matrix, reference)
        .into_iter()
        .enumerate()
        .map(|(index, (seq, start, end))| (seq, start, end, Small::Locus(index as u32)))
        .chain(repeats.iter().enumerate().map(|(index, repeat)| {
            (
                repeat.tract.seq,
                repeat.record_start(),
                repeat.tract.end,
                Small::Repeat(index as u32),
            )
        }))
        .collect();
    items.sort_unstable();
    let mut clusters: Vec<(usize, usize, usize, Vec<Small>)> = Vec::new();
    for (seq, start, end, small) in items {
        if let Some(cluster) = clusters.last_mut()
            && cluster.0 == seq
            && (start < cluster.2
                || (start == cluster.2
                    && match small {
                        // Un microsatélite del grupo no impide unir: si
                        // ninguna copia lo realiza, el escritor no lo ve.
                        Small::Locus(index) => {
                            may_join(matrix, &cluster.3, cluster.2, &matrix.loci[index as usize])
                        }
                        Small::Repeat(_) => false,
                    }))
        {
            cluster.2 = cluster.2.max(end);
            cluster.3.push(small);
            continue;
        }
        clusters.push((seq, start, end, vec![small]));
    }
    clusters
}

impl Plan {
    /// Prepara el plan de `svs`, cada uno de su copia (en el orden de
    /// [`draw`]), sobre la matriz y los microsatélites ya clasificados.
    #[must_use]
    pub fn new(
        svs: Vec<Structural>,
        matrix: &Matrix,
        repeats: &[Microsatellite],
        reference: &Reference,
    ) -> Self {
        Self::shared(
            svs.into_iter().map(Shared::single).collect(),
            matrix,
            repeats,
            reference,
        )
    }

    /// Prepara el plan de `shared`, cada estructural con todas sus copias
    /// (en el orden de [`draw`] por su primera copia).
    #[must_use]
    pub fn shared(
        shared: Vec<Shared>,
        matrix: &Matrix,
        repeats: &[Microsatellite],
        reference: &Reference,
    ) -> Self {
        let mut svs = Vec::with_capacity(shared.len());
        let mut copies = Vec::with_capacity(shared.len());
        for Shared {
            structural,
            copies: carriers,
        } in shared
        {
            debug_assert!(!carriers.is_empty() && carriers.is_sorted());
            debug_assert_eq!(carriers.first(), Some(&structural.copy));
            debug_assert!(!structural.class.is_duplication() || carriers.len() == 1);
            svs.push(structural);
            copies.push(carriers);
        }
        let clusters = envelopes(matrix, repeats, reference);
        let mut by_small = Vec::new();
        for (index, structural) in svs.iter().enumerate() {
            for zone in structural.zones() {
                let first = clusters.partition_point(|c| (c.0, c.2) <= (zone.seq, zone.start));
                for (_, start, end, members) in clusters[first..]
                    .iter()
                    .take_while(|c| c.0 == zone.seq && c.1 < zone.end)
                {
                    if zone
                        .keep
                        .is_some_and(|(low, high)| *start >= low && *end <= high)
                    {
                        continue;
                    }
                    let keep_snp_at = zone
                        .anchor
                        .filter(|anchor| *start == *anchor && *end == *anchor + 1);
                    for small in members {
                        by_small.push(Cancel {
                            small: *small,
                            sv: index as u32,
                            keep_snp_at: match small {
                                Small::Locus(_) => keep_snp_at,
                                Small::Repeat(_) => None,
                            },
                        });
                    }
                }
            }
        }
        by_small.sort_unstable();
        by_small.dedup();
        let mut by_sv = by_small.clone();
        by_sv.sort_unstable_by_key(|c| (c.sv, c.small));
        let mut deletions: Vec<(usize, usize, usize, u32, u32)> = svs
            .iter()
            .enumerate()
            .filter(|(_, s)| s.class == Class::Deletion)
            .map(|(index, s)| (s.seq, s.anchor + 1, s.last() + 1, s.copy, index as u32))
            .collect();
        deletions.sort_unstable();
        let max_deletion = deletions.iter().map(|d| d.2 - d.1).max().unwrap_or(0);
        let mut by_copy_svs: Vec<(u32, u32)> = copies
            .iter()
            .enumerate()
            .flat_map(|(index, carriers)| carriers.iter().map(move |copy| (*copy, index as u32)))
            .collect();
        by_copy_svs.sort_unstable_by_key(|&(copy, index)| {
            let s = &svs[index as usize];
            (copy, s.seq, s.anchor, index)
        });
        let mut zones: Vec<(Zone, u32, usize)> = svs
            .iter()
            .enumerate()
            .flat_map(|(index, s)| s.zones().into_iter().map(move |z| (z, s.copy, index)))
            .collect();
        zones.sort_unstable();
        let max_zone = zones
            .iter()
            .map(|(z, ..)| z.end - z.start)
            .max()
            .unwrap_or(0);
        Self {
            svs,
            copies,
            first_inherited: None,
            by_copy_svs,
            by_small,
            by_sv,
            deletions,
            max_deletion,
            divergences: Vec::new(),
            zones,
            max_zone,
        }
    }

    /// Añade las copias de los individuos de los cruces, que empiezan en la
    /// copia global `first`: `carried` da, por copia y en orden, los índices
    /// en [`Plan::svs`] de los que hereda, en orden de secuencia y ancla. Se
    /// llama una vez.
    pub fn inherit(&mut self, first: u32, carried: impl Iterator<Item = (u32, Vec<u32>)>) {
        debug_assert!(self.first_inherited.is_none());
        self.first_inherited = Some(first);
        for (copy, indices) in carried {
            debug_assert!(self.by_copy_svs.last().is_none_or(|last| last.0 < copy));
            for index in indices {
                self.copies[index as usize].push(copy);
                self.by_copy_svs.push((copy, index));
            }
        }
    }

    /// **Cada estructural como lo ve la meiosis** ([`Footprint`]), en el
    /// orden de [`Plan::svs`]. Dos son **el mismo** (V3-HER-02) si dan el
    /// mismo registro de la verdad: la misma clase, ancla, longitud y
    /// contenido insertado, con el origen, las repeticiones y la orientación
    /// en una duplicación. `added` da, por índice, lo que inserta cada
    /// duplicación de una copia parental, con los cambios de esa copia y su
    /// divergencia: dos simbólicas que comparten registro pero insertan
    /// bases distintas no son la misma. Las que no están en `added` no las
    /// lleva ningún parental.
    #[must_use]
    pub fn footprints(&self, added: &BTreeMap<usize, Vec<u8>>) -> Vec<Footprint> {
        let mut numbers = BTreeMap::new();
        self.svs
            .iter()
            .enumerate()
            .map(|(index, s)| {
                let next = numbers.len() as u32;
                let record = *numbers
                    .entry((
                        (s.class, s.seq, s.anchor, s.length),
                        (s.copies, s.inverted, s.source),
                        &s.inserted,
                        added.get(&index),
                    ))
                    .or_insert(next);
                Footprint {
                    seq: s.seq,
                    start: s.anchor,
                    end: s.last() + 1,
                    origin: s.source.map(|_| s.body()),
                    record,
                }
            })
            .collect()
    }

    /// Cuántas de las copias del estructural `index` son de individuos de
    /// `[[populations]]`: las primeras.
    fn own_count(&self, index: usize) -> usize {
        let copies = &self.copies[index];
        self.first_inherited.map_or(copies.len(), |first| {
            copies.partition_point(|copy| *copy < first)
        })
    }

    /// Si algún individuo de un cruce ha heredado el estructural `index`.
    #[must_use]
    pub fn is_inherited(&self, index: usize) -> bool {
        self.own_count(index) < self.copies[index].len()
    }

    /// **Los estructurales cuya huella pisa un registro pequeño** de la
    /// verdad, `[start, end)` de `seq`, sin que su copia pueda llevar alelo
    /// en él: devuelve, por cada uno, su copia, el estructural y si la copia
    /// podría llevar en el registro un SNP (el registro es solo su base de
    /// anclaje, F1-EST-06). Lo que cae del todo en lo que conserva el cuerpo
    /// de una duplicación no lo pisa. Es la red del escritor de la verdad
    /// (hallazgo grave de la revisión de la versión 0.5.0): el plan anula en
    /// cada copia lo que su envoltorio deja en la huella, así que en un
    /// estado correcto ninguna copia lleva alelo en un registro que devuelva
    /// esta función, y si lo llevara la verdad no describiría la copia.
    ///
    /// El **origen** de una dispersa no cuenta para las copias de los cruces
    /// que la heredan: puede haberles llegado de otra copia parental, con sus
    /// alelos, y lo insertado ya no sale de él (V3-HER-05). La huella sí: va
    /// en un solo grupo de herencia con todo lo que la toca.
    pub fn touching(
        &self,
        seq: usize,
        start: usize,
        end: usize,
    ) -> impl Iterator<Item = (u32, &Structural, bool)> + '_ {
        let low = start.saturating_sub(self.max_zone);
        let first = self
            .zones
            .partition_point(|(z, ..)| (z.seq, z.start) < (seq, low));
        self.zones[first..]
            .iter()
            .take_while(move |(z, ..)| (z.seq, z.start) < (seq, end))
            .filter(move |(z, ..)| {
                z.seq == seq
                    && z.start < end
                    && start < z.end
                    && !z
                        .keep
                        .is_some_and(|(low, high)| start >= low && end <= high)
            })
            .flat_map(move |(z, _, index)| {
                let snp_allowed = z.anchor == Some(start) && end == start + 1;
                let structural = &self.svs[*index];
                // Solo la zona de un origen no tiene ancla.
                let copies = match z.anchor {
                    Some(_) => &self.copies[*index][..],
                    None => &self.copies[*index][..self.own_count(*index)],
                };
                copies
                    .iter()
                    .map(move |copy| (*copy, structural, snp_allowed))
            })
    }

    /// Añade la divergencia de las clases de duplicación de `config` que la
    /// tienen (F1-EST-07), con la composición de `reference` para lo
    /// insertado.
    #[must_use]
    pub fn with_divergence(mut self, config: &StructuralConfig, reference: &Reference) -> Self {
        let lengths = crate::matrix::truncated_geometric_weights(
            config.indel_length_p,
            config.indel_max_length,
        );
        let composition = composition(reference);
        self.divergences = config
            .classes
            .iter()
            .filter(|(class, parameters)| class.is_duplication() && parameters.divergence > 0.0)
            .map(|(class, parameters)| {
                (
                    *class,
                    Divergence {
                        rate: parameters.divergence,
                        indel_fraction: parameters.divergence_indel_fraction,
                        lengths: lengths.clone(),
                        composition,
                    },
                )
            })
            .collect();
        self
    }

    /// La divergencia de la clase `class`, si la tiene.
    #[must_use]
    pub fn divergence(&self, class: Class) -> Option<&Divergence> {
        self.divergences
            .iter()
            .find(|(c, _)| *c == class)
            .map(|(_, divergence)| divergence)
    }

    #[must_use]
    pub fn svs(&self) -> &[Structural] {
        &self.svs
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.svs.is_empty()
    }

    /// Los estructurales de la copia global `copy`, en orden de secuencia y
    /// posición. El campo `copy` de uno de varias copias es el de la primera
    /// ([`Plan`]).
    pub fn of_copy(&self, copy: u32) -> impl Iterator<Item = &Structural> {
        self.indices_of_copy(copy)
            .map(|index| &self.svs[index as usize])
    }

    /// Los índices en [`Plan::svs`] de [`Plan::of_copy`].
    pub fn indices_of_copy(&self, copy: u32) -> impl Iterator<Item = u32> + '_ {
        let first = self.by_copy_svs.partition_point(|&(c, _)| c < copy);
        self.by_copy_svs[first..]
            .iter()
            .take_while(move |&&(c, _)| c == copy)
            .map(|&(_, index)| index)
    }

    /// Si la copia conserva su alelo `allele` del locus `locus`.
    fn keeps(matrix: &Matrix, locus: u32, allele: u8, keep_snp_at: Option<usize>) -> bool {
        let Some(anchor) = keep_snp_at else {
            return false;
        };
        if allele == 0 {
            return false;
        }
        let site = &matrix.sites[matrix.loci[locus as usize].first + usize::from(allele) - 1];
        site.kind() == SiteKind::Snp && site.pos == anchor
    }

    /// Anula en `column` (el alelo de cada copia de la variante `small`, en el
    /// orden de las copias) lo que anula un estructural de cada copia: su
    /// alelo pasa a 0. Las copias de los cruces no se tocan: toman los suyos
    /// de esta columna, ya anulada (V3-HER-04). Devuelve cuántos alelos
    /// distintos de la referencia anuló.
    pub fn cancel_column(&self, small: Small, matrix: &Matrix, column: &mut [u8]) -> u64 {
        // Una copia puede recibir la misma anulación de dos estructurales:
        // anular es idempotente y conservar el SNP del ancla solo depende del
        // alelo, así que el orden no cambia el resultado ni la cuenta.
        let first = self.by_small.partition_point(|c| c.small < small);
        let mut cancelled = 0;
        for cancel in self.by_small[first..]
            .iter()
            .take_while(|c| c.small == small)
        {
            let sv = cancel.sv as usize;
            for &copy in &self.copies[sv][..self.own_count(sv)] {
                let allele = &mut column[copy as usize];
                if let Small::Locus(locus) = small
                    && Self::keeps(matrix, locus, *allele, cancel.keep_snp_at)
                {
                    continue;
                }
                cancelled += u64::from(*allele > 0);
                *allele = 0;
            }
        }
        cancelled
    }

    /// Lo mismo para las copias `first_copy..first_copy + ploidy` de un
    /// individuo de `[[populations]]`: `matrix_alleles` lleva un byte por
    /// locus y copia (locus a locus) y `repeat_alleles`, uno por
    /// microsatélite y copia, que pasa a `None` si su copia lo anula
    /// (entonces no se aplica ni se coloca).
    pub fn cancel_individual(
        &self,
        matrix: &Matrix,
        first_copy: u32,
        ploidy: usize,
        matrix_alleles: &mut [u8],
        repeat_alleles: &mut [Option<u8>],
    ) {
        let start = self.by_copy_svs.partition_point(|&(c, _)| c < first_copy);
        for &(copy, sv) in self.by_copy_svs[start..]
            .iter()
            .take_while(|&&(c, _)| (c as usize) < first_copy as usize + ploidy)
        {
            let local = (copy - first_copy) as usize;
            let first = self.by_sv.partition_point(|c| c.sv < sv);
            for cancel in self.by_sv[first..].iter().take_while(|c| c.sv == sv) {
                match cancel.small {
                    Small::Locus(locus) => {
                        let allele = &mut matrix_alleles[locus as usize * ploidy + local];
                        if !Self::keeps(matrix, locus, *allele, cancel.keep_snp_at) {
                            *allele = 0;
                        }
                    }
                    Small::Repeat(repeat) => {
                        repeat_alleles[repeat as usize * ploidy + local] = None;
                    }
                }
            }
        }
    }

    /// Las copias que perdieron por una deleción estructural suya la base
    /// `pos` de la secuencia `seq`.
    pub fn deleted_at(&self, seq: usize, pos: usize) -> impl Iterator<Item = u32> + '_ {
        let low = pos.saturating_sub(self.max_deletion);
        let first = self.deletions.partition_point(|d| (d.0, d.1) < (seq, low));
        self.deletions[first..]
            .iter()
            .take_while(move |d| (d.0, d.1) <= (seq, pos))
            .filter(move |d| d.0 == seq && d.1 <= pos && pos < d.2)
            .flat_map(|d| self.copies[d.4 as usize].iter().copied())
    }

    /// Los registros estructurales, en orden y con los idénticos de varias
    /// copias fundidos en uno. `inserted[i]` es lo que inserta la duplicación
    /// `i` de [`Plan::svs`] en su copia ([`Inserted`]). La dispersa es una
    /// inserción en su destino, con `SVLEN` la longitud de lo insertado y su
    /// origen en `ORIGIN` (F1-EST-07).
    #[must_use]
    pub fn records(&self, reference: &Reference, inserted: &[Inserted]) -> Vec<SvRecord> {
        let mut records: Vec<SvRecord> = self
            .svs
            .iter()
            .enumerate()
            .map(|(index, structural)| {
                let bases = &reference.sequences[structural.seq].bases;
                let (p, e) = (structural.anchor, structural.last());
                let explicit = structural.is_explicit();
                let added = match &inserted[index] {
                    Inserted::Bases(bases) => Some(bases.as_slice()),
                    _ => None,
                };
                let svlen = match (structural.class, &inserted[index]) {
                    (Class::DispersedDuplication, Inserted::Bases(bases)) => bases.len(),
                    (Class::DispersedDuplication, Inserted::Length(length)) => *length,
                    _ => structural.length,
                };
                let mut record = SvRecord {
                    seq: structural.seq,
                    pos: p,
                    reference: vec![bases[p]],
                    alternate: structural.class.symbol().to_vec(),
                    svtype: structural.class.svtype(),
                    svlen,
                    end: (!explicit).then_some(e + 1),
                    copy_number: (structural.class == Class::TandemDuplication)
                        .then_some(structural.copies),
                    origin: structural.source.map(|_| {
                        let (seq, start, end) = structural.body();
                        (seq, start, end - 1)
                    }),
                    inverted_duplication: !explicit
                        && structural.inverted
                        && structural.class.is_duplication(),
                    carriers: self.copies[index].clone(),
                };
                if explicit {
                    let (start, end, bases_new) = structural.replacement(reference, added);
                    match structural.class {
                        Class::Inversion => {
                            record.pos = start;
                            record.reference = bases[start..end].to_vec();
                            record.alternate = bases_new;
                        }
                        _ => {
                            record.reference = bases[p..end].to_vec();
                            record.alternate = std::iter::once(bases[p]).chain(bases_new).collect();
                        }
                    }
                }
                record
            })
            .collect();
        records.sort_unstable_by(|a, b| a.key().cmp(&b.key()));
        let mut merged: Vec<SvRecord> = Vec::with_capacity(records.len());
        for record in records {
            match merged.last_mut() {
                Some(last) if last.key() == record.key() => {
                    last.carriers.extend(record.carriers);
                    last.carriers.sort_unstable();
                }
                _ => merged.push(record),
            }
        }
        merged
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::tests::{reference_of, site};
    use crate::matrix::{Matrix, build};

    fn sv(class: Class, anchor: usize, length: usize, copy: u32) -> Structural {
        Structural {
            class,
            seq: 0,
            anchor,
            length,
            copies: if class == Class::TandemDuplication {
                2
            } else {
                1
            },
            inserted: if class == Class::Insertion {
                vec![b'C'; length]
            } else {
                Vec::new()
            },
            copy,
            inverted: false,
            source: None,
        }
    }

    /// Caso límite 49: una deleción o una inversión que toca el borde de la
    /// secuencia se rechaza; la que deja una base a cada lado cabe. Muere si
    /// la comprobación del final se relaja en una base.
    #[test]
    fn a_structural_touching_the_sequence_border_is_rejected() {
        // A, 50 C, T, G: 53 bases.
        let mut bases = vec![b'A'];
        bases.extend(std::iter::repeat_n(b'C', 50));
        bases.extend_from_slice(b"TG");
        // Ancla 0 y cuerpo 1..=51: deja la base 52 detrás.
        let ok = sv(Class::Deletion, 0, 51, 0);
        assert_eq!(ok.check(&bases), Ok(()));
        // Una base más a la derecha: el cuerpo llega a la última base.
        let border = sv(Class::Deletion, 1, 51, 0);
        let error = border.check(&bases).unwrap_err();
        assert!(error.contains("al menos una base a cada lado"), "{error}");
        let inversion = sv(Class::Inversion, 1, 51, 0);
        assert!(inversion.check(&bases).unwrap_err().contains("a cada lado"));
        assert_eq!(sv(Class::Inversion, 0, 51, 0).check(&bases), Ok(()));
        // La inserción necesita una base detrás de su ancla.
        assert!(
            sv(Class::Insertion, 52, 60, 0)
                .check(&bases)
                .unwrap_err()
                .contains("a cada lado")
        );
        assert_eq!(sv(Class::Insertion, 51, 60, 0).check(&bases), Ok(()));
    }

    /// Lo que no está normalizado de origen se rechaza: deleción con ancla y
    /// última base iguales (con la posición alineada), inversión de extremos
    /// complementarios, inserción cuya última base repite el ancla,
    /// duplicación fuera de 2..=10 copias, y menos de 50 pb.
    #[test]
    fn a_structural_that_is_not_normalized_is_rejected() {
        let mut bases = b"GTCA".to_vec();
        bases.extend(std::iter::repeat_n(b'C', 60));
        bases.extend_from_slice(b"AGT");
        // Ancla 3 (A) y última base 3 + 60 = 63 (C): cabe.
        assert!(sv(Class::Deletion, 3, 60, 0).check(&bases).is_ok());
        // Ancla 4 (C) y última base 64 (A): cabe; ancla 5 (C) y 65 (G): cabe.
        // Ancla 2 (C) y última base 62 (C): se alinea hasta el ancla 1 (T≠C).
        let error = sv(Class::Deletion, 2, 60, 0).check(&bases).unwrap_err();
        assert!(error.ends_with("la base 2"), "{error}");
        let error = sv(Class::TandemDuplication, 2, 60, 0)
            .check(&bases)
            .unwrap_err();
        assert!(error.contains("alineada"), "{error}");
        // Inversión 4..=63: C…C, no complementarios; 3..=62 empieza en C y acaba en C.
        assert!(sv(Class::Inversion, 3, 60, 0).check(&bases).is_ok());
        let mut palindromic = bases.clone();
        palindromic[63] = b'G';
        let error = sv(Class::Inversion, 3, 60, 0)
            .check(&palindromic)
            .unwrap_err();
        assert!(error.contains("complementarios"), "{error}");
        let mut insertion = sv(Class::Insertion, 3, 60, 0);
        insertion.inserted[59] = b'A';
        assert!(insertion.check(&bases).unwrap_err().contains("ancla"));
        insertion.inserted[59] = b'G';
        assert!(insertion.check(&bases).is_ok());
        let mut duplication = sv(Class::TandemDuplication, 3, 60, 0);
        duplication.copies = 11;
        assert!(duplication.check(&bases).unwrap_err().contains("de 2 a 10"));
        duplication.copies = 10;
        assert!(duplication.check(&bases).is_ok());
        duplication.copies = 1;
        assert!(duplication.check(&bases).is_err());
        assert!(
            sv(Class::Deletion, 3, 49, 0)
                .check(&bases)
                .unwrap_err()
                .contains("al menos 50")
        );
    }

    fn bases_200() -> Vec<u8> {
        (0..200).map(|i| b"ACGTTGCA"[i % 8]).collect()
    }

    /// Lo que anula un estructural en su copia. Deleción de la copia 0 con
    /// ancla en la base 11 (base 1) y cuerpo 12..=61: el SNP del ancla se
    /// conserva; una deleción pequeña dentro del cuerpo se anula en la copia
    /// 0 y no en la 1; un SNP en la base 62, detrás, se conserva. **Muere** si
    /// no se conserva el SNP del ancla o si se anula lo de otra copia o lo de
    /// detrás.
    #[test]
    fn a_deletion_cancels_its_copy_variants_but_the_anchor_snp() {
        let bases = bases_200();
        let reference = reference_of(&bases);
        let snp = |pos1: usize| {
            let base = bases[pos1 - 1];
            let alternate = if base == b'A' { "C" } else { "A" };
            site(pos1, &(base as char).to_string(), alternate, 0.1)
        };
        let deletion = site(
            30,
            std::str::from_utf8(&bases[29..33]).unwrap(),
            std::str::from_utf8(&bases[29..30]).unwrap(),
            0.1,
        );
        let matrix = build(vec![snp(11), deletion, snp(62)], &reference, false).unwrap();
        assert_eq!(matrix.loci.len(), 3);
        let plan = Plan::new(
            vec![sv(Class::Deletion, 10, 50, 0)],
            &matrix,
            &[],
            &reference,
        );
        let mut column = vec![1, 1];
        assert_eq!(plan.cancel_column(Small::Locus(0), &matrix, &mut column), 0);
        assert_eq!(column, [1, 1]);
        assert_eq!(plan.cancel_column(Small::Locus(1), &matrix, &mut column), 1);
        assert_eq!(column, [0, 1]);
        let mut column = vec![1, 1];
        assert_eq!(plan.cancel_column(Small::Locus(2), &matrix, &mut column), 0);
        assert_eq!(column, [1, 1]);
        // Lo mismo por individuo.
        let mut alleles = vec![1, 1, 1, 1, 1, 1];
        plan.cancel_individual(&matrix, 0, 2, &mut alleles, &mut []);
        assert_eq!(alleles, [1, 1, 0, 1, 1, 1]);
    }

    /// **Un estructural de varias copias se guarda una vez** (entrega 24):
    /// el plan de una deleción heredada en cuatro copias y una inserción en
    /// tres, junto a una deleción de una sola copia, guarda tres
    /// estructurales y lo que anula cada uno una vez, no una vez por copia
    /// (en el tomate de 10 Mb con tres poblaciones, guardarlo copia a copia
    /// pasaba de 12 GB). Y hace lo mismo que el plan de los mismos
    /// estructurales copia a copia: lo que anula por variante y por
    /// individuo, las copias que pierden cada base, lo que pisa cada tramo,
    /// los estructurales de cada copia, los registros y los recuentos del
    /// informe. Muere si el plan vuelve a guardar cada copia aparte, o si
    /// alguno de esos caminos solo mira la primera copia de cada uno.
    #[test]
    fn a_shared_structural_is_stored_once_and_acts_on_every_copy() {
        let bases = bases_200();
        let reference = reference_of(&bases);
        let snp = |pos1: usize| {
            let base = bases[pos1 - 1];
            let alternate = if base == b'A' { "C" } else { "A" };
            site(pos1, &(base as char).to_string(), alternate, 0.1)
        };
        let deletion = site(
            30,
            std::str::from_utf8(&bases[29..33]).unwrap(),
            std::str::from_utf8(&bases[29..30]).unwrap(),
            0.1,
        );
        let sites = vec![snp(11), deletion, snp(45), snp(62), snp(121), snp(150)];
        let matrix = build(sites, &reference, false).unwrap();
        let shared = vec![
            Shared::new(sv(Class::Deletion, 10, 50, 0), vec![9, 1, 5, 4]),
            Shared::single(sv(Class::Deletion, 140, 20, 2)),
            Shared::new(sv(Class::Insertion, 120, 60, 0), vec![0, 4, 11]),
        ];
        let copies = 12;
        let expanded: Vec<Structural> = shared
            .iter()
            .flat_map(|s| {
                s.copies.iter().map(|&copy| Structural {
                    copy,
                    ..s.structural.clone()
                })
            })
            .collect();
        let once = Plan::shared(shared.clone(), &matrix, &[], &reference);
        let apart = Plan::new(expanded.clone(), &matrix, &[], &reference);
        // Lo guardado: por estructural, no por copia.
        assert_eq!(once.svs().len(), 3);
        assert_eq!(apart.svs().len(), 8);
        assert!(!once.by_small.is_empty());
        assert_eq!(
            apart.by_small.len(),
            once.by_small
                .iter()
                .map(|c| once.copies[c.sv as usize].len())
                .sum::<usize>()
        );
        assert!(once.by_small.len() < apart.by_small.len());
        assert_eq!(once.by_sv.len(), once.by_small.len());
        assert_eq!(once.zones.len(), 3);
        assert_eq!(once.deletions.len(), 2);
        // Lo que anula, por variante y por individuo.
        // Alelos de 0 y 1 (los loci son bialélicos), la mayoría 1.
        let start: Vec<u8> = (0..copies).map(|copy| u8::from(copy % 3 != 0)).collect();
        for locus in 0..matrix.loci.len() as u32 {
            let (mut a, mut b) = (start.clone(), start.clone());
            assert_eq!(
                once.cancel_column(Small::Locus(locus), &matrix, &mut a),
                apart.cancel_column(Small::Locus(locus), &matrix, &mut b),
                "{locus}"
            );
            assert_eq!(a, b, "{locus}");
        }
        let loci = matrix.loci.len();
        for first in (0..copies as u32).step_by(2) {
            let mut a: Vec<u8> = (0..loci * 2).map(|i| u8::from(i % 3 != 1)).collect();
            let mut b = a.clone();
            once.cancel_individual(&matrix, first, 2, &mut a, &mut []);
            apart.cancel_individual(&matrix, first, 2, &mut b, &mut []);
            assert_eq!(a, b, "{first}");
        }
        // Las copias que pierden cada base y lo que pisa cada tramo.
        let sorted = |mut v: Vec<u32>| {
            v.sort_unstable();
            v
        };
        let mut lost = 0;
        for pos in 0..bases.len() {
            let a = sorted(once.deleted_at(0, pos).collect());
            lost += a.len();
            assert_eq!(a, sorted(apart.deleted_at(0, pos).collect()), "{pos}");
        }
        assert_eq!(lost, 4 * 50 + 20);
        let touched = |plan: &Plan, start: usize, end: usize| {
            let mut v: Vec<(u32, usize, bool)> = plan
                .touching(0, start, end)
                .map(|(copy, s, snp)| (copy, s.anchor, snp))
                .collect();
            v.sort_unstable();
            v
        };
        for start in (0..bases.len() - 1).step_by(3) {
            for end in [start + 1, start + 7] {
                assert_eq!(
                    touched(&once, start, end),
                    touched(&apart, start, end),
                    "{start}"
                );
            }
        }
        assert_eq!(touched(&once, 10, 11).len(), 4);
        // Los de cada copia y los registros.
        for copy in 0..copies as u32 {
            let of = |plan: &Plan| -> Vec<(Class, usize, usize)> {
                plan.of_copy(copy)
                    .map(|s| (s.class, s.anchor, s.length))
                    .collect()
            };
            assert_eq!(of(&once), of(&apart), "{copy}");
        }
        assert_eq!(
            once.records(&reference, &vec![Inserted::FromReference; 3]),
            apart.records(&reference, &vec![Inserted::FromReference; 8])
        );
        // Los recuentos del informe cuentan copias.
        let mut report = DrawReport::default();
        report.add_inherited(&shared);
        assert_eq!(report.inherited, Some(8));
        assert_eq!(report.placed[Class::Deletion.index()], 5);
        assert_eq!(report.placed[Class::Insertion.index()], 3);
    }

    /// El SNP del ancla **se anula si su registro puede pasar de esa base**:
    /// con una inserción en el ancla (mismo locus) y un SNP en la base
    /// siguiente, la regla de la inserción justo antes del ancla puede
    /// juntarlos en un registro que entra en el cuerpo. Muere si el
    /// envoltorio no junta los loci adyacentes de la matriz.
    #[test]
    fn the_anchor_snp_is_cancelled_when_its_record_can_reach_the_body() {
        let bases = bases_200();
        let reference = reference_of(&bases);
        let anchor = (bases[10] as char).to_string();
        let alternate = if bases[10] == b'A' { "C" } else { "A" };
        let next = (bases[11] as char).to_string();
        let next_alternate = if bases[11] == b'A' { "C" } else { "A" };
        let sites = vec![
            site(11, &anchor, alternate, 0.1),
            // Inserción normalizada: su última base no repite el ancla (si
            // no, alineada empezaría antes y el envoltorio ya pasaría del
            // ancla sin juntar loci adyacentes).
            site(
                11,
                &anchor,
                &format!("{anchor}{}", if anchor == "C" { "AA" } else { "CC" }),
                0.1,
            ),
            site(12, &next, next_alternate, 0.1),
        ];
        let matrix = build(sites, &reference, false).unwrap();
        assert_eq!(matrix.loci.len(), 2);
        let plan = Plan::new(
            vec![sv(Class::Deletion, 10, 50, 0)],
            &matrix,
            &[],
            &reference,
        );
        let snp_allele = (1..=2)
            .find(|&a| matrix.sites[usize::from(a) - 1].kind() == SiteKind::Snp)
            .unwrap();
        let mut column = vec![snp_allele, snp_allele];
        assert_eq!(plan.cancel_column(Small::Locus(0), &matrix, &mut column), 1);
        assert_eq!(column, [0, snp_allele]);
    }

    /// **El envoltorio solo une lo adyacente que el escritor podía juntar
    /// hasta la versión 0.5.3** (hallazgo medio de la revisión de la entrega
    /// 7; desde la 0.6.0 el escritor ya no los junta salvo la excepción del
    /// microsatélite o la regla de los registros que se anulan, y el
    /// envoltorio conserva la unión vieja): una inserción
    /// anclada en la base 10 (base 0) y un SNP en el ancla 11 de la deleción
    /// de la copia 0, los dos fijados o de portadores. Si ninguna copia
    /// puede llevar los dos, el SNP del ancla de la copia 0 se conserva; si
    /// alguna puede (la copia 1 lleva ambos), se anula. Con un locus
    /// sorteado, cualquiera puede. Muere si se une todo lo adyacente, si no
    /// se une nada o si las copias posibles se cuentan mal.
    #[test]
    fn adjacent_loci_join_only_if_some_copy_can_carry_both() {
        let bases = bases_200();
        let reference = reference_of(&bases);
        let anchor = (bases[11] as char).to_string();
        let alternate = if bases[11] == b'A' { "C" } else { "A" };
        let before = (bases[10] as char).to_string();
        let inserted = format!("{before}{}", if before == "C" { "GG" } else { "CC" });
        let sites = vec![
            site(11, &before, &inserted, 0.0),
            site(12, &anchor, alternate, 0.0),
        ];
        let deletion = vec![sv(Class::Deletion, 11, 50, 0)];
        let with = |left: Draw, right: Draw| {
            let matrix = Matrix {
                sites: sites.clone(),
                loci: vec![
                    Locus {
                        first: 0,
                        last: 1,
                        draw: left,
                    },
                    Locus {
                        first: 1,
                        last: 2,
                        draw: right,
                    },
                ],
                dropped_all_zero: 0,
            };
            let plan = Plan::new(deletion.clone(), &matrix, &[], &reference);
            let mut column = vec![1, 1, 0, 0];
            plan.cancel_column(Small::Locus(1), &matrix, &mut column);
            column[0] == 1
        };
        // Inserción de la copia 1, SNP de la copia 0: nadie lleva los dos.
        assert!(with(
            Draw::Fixed(vec![0, 1, 0, 0].into()),
            Draw::Fixed(vec![1, 0, 0, 0].into())
        ));
        assert!(with(Draw::Owned(vec![(1, 1)]), Draw::Owned(vec![(0, 1)])));
        // La copia 1 lleva los dos: el escritor de la 0.5.3 los juntaba.
        assert!(!with(
            Draw::Fixed(vec![0, 1, 0, 0].into()),
            Draw::Fixed(vec![1, 1, 0, 0].into())
        ));
        assert!(!with(
            Draw::Owned(vec![(1, 1)]),
            Draw::Owned(vec![(0, 1), (1, 1)])
        ));
        // Sorteada, cualquiera puede llevar la inserción.
        assert!(!with(
            Draw::Sampled(Vec::new()),
            Draw::Owned(vec![(0, 1), (3, 1)])
        ));
        // Un SNP (no una inserción) delante del ancla no se junta nunca.
        let snp_before = vec![
            site(11, &before, if before == "A" { "C" } else { "A" }, 0.0),
            site(12, &anchor, alternate, 0.0),
        ];
        let matrix = Matrix {
            sites: snp_before,
            loci: vec![
                Locus {
                    first: 0,
                    last: 1,
                    draw: Draw::Sampled(Vec::new()),
                },
                Locus {
                    first: 1,
                    last: 2,
                    draw: Draw::Sampled(Vec::new()),
                },
            ],
            dropped_all_zero: 0,
        };
        let plan = Plan::new(deletion, &matrix, &[], &reference);
        let mut column = vec![1, 1];
        plan.cancel_column(Small::Locus(1), &matrix, &mut column);
        assert_eq!(column, [1, 1]);
    }

    /// La duplicación conserva lo que cae del todo dentro de su cuerpo sin
    /// tocar su última base (se copia con él) y anula lo que toca la última
    /// base o cruza el borde de la izquierda; la inversión anula el
    /// microsatélite que contiene (queda el tracto de referencia, invertido).
    /// Muere si la duplicación anula lo de dentro o conserva lo del borde.
    #[test]
    fn a_duplication_keeps_what_is_inside_and_an_inversion_cancels_its_tract() {
        let bases = bases_200();
        let reference = reference_of(&bases);
        let snp = |pos1: usize| {
            let base = bases[pos1 - 1];
            let alternate = if base == b'A' { "C" } else { "A" };
            site(pos1, &(base as char).to_string(), alternate, 0.1)
        };
        // Ancla 11 (base 1), cuerpo 12..=61: SNP en 30 (dentro), en 61 (la
        // última base) y una deleción anclada en 10 que borra 11 y 12.
        let crossing = site(
            10,
            std::str::from_utf8(&bases[9..12]).unwrap(),
            std::str::from_utf8(&bases[9..10]).unwrap(),
            0.1,
        );
        let matrix = build(vec![crossing, snp(30), snp(61)], &reference, false).unwrap();
        let mut duplication = sv(Class::TandemDuplication, 10, 50, 1);
        duplication.copies = 3;
        let plan = Plan::new(vec![duplication], &matrix, &[], &reference);
        let mut alleles = vec![1, 1, 1, 1, 1, 1];
        plan.cancel_individual(&matrix, 0, 2, &mut alleles, &mut []);
        assert_eq!(alleles, [1, 0, 1, 1, 1, 0]);
        let repeat = Microsatellite {
            tract: crate::detection::Tract {
                seq: 0,
                start: 100,
                end: 120,
                motif: b"AC".to_vec(),
            },
            id: "r".to_owned(),
            alleles: vec![Vec::new()],
            draw: crate::matrix::Draw::Fixed(Vec::new().into()),
        };
        let plan = Plan::new(
            vec![sv(Class::Inversion, 90, 50, 0)],
            &matrix,
            &[repeat],
            &reference,
        );
        let mut repeat_alleles = vec![Some(0), Some(0)];
        plan.cancel_individual(&matrix, 0, 2, &mut [0; 6], &mut repeat_alleles);
        assert_eq!(repeat_alleles, [None, Some(0)]);
    }

    /// Las copias que perdieron una base por una deleción suya: no el ancla,
    /// sí el cuerpo, no la base de después. Con una deleción larga lejos y
    /// una corta cerca, la larga se encuentra (muere si la búsqueda no mira
    /// tan atrás como la deleción más larga).
    #[test]
    fn deleted_at_finds_the_copies_that_lost_a_base() {
        let plan = Plan::new(
            vec![
                sv(Class::Deletion, 10, 900, 3),
                sv(Class::Deletion, 800, 50, 1),
            ],
            &Matrix {
                sites: Vec::new(),
                loci: Vec::new(),
                dropped_all_zero: 0,
            },
            &[],
            &reference_of(&[b'A'; 2000]),
        );
        let at = |pos: usize| plan.deleted_at(0, pos).collect::<Vec<_>>();
        assert_eq!(at(10), [] as [u32; 0]);
        assert_eq!(at(11), [3]);
        assert_eq!(at(810), [3, 1]);
        assert_eq!(at(910), [3]);
        assert_eq!(at(911), [] as [u32; 0]);
        assert_eq!(plan.deleted_at(1, 11).count(), 0);
    }

    /// **Caso límite 50**: hasta 1000 pb de cambio el registro es explícito;
    /// por encima, simbólico con `END` dentro de la secuencia. En la
    /// duplicación cuenta lo añadido (500 × 2 = 1000, explícita; 501 × 2,
    /// simbólica). La inversión explícita empieza tras el ancla, sin ella.
    /// Dos estructurales idénticos de copias distintas salen en un registro.
    #[test]
    fn the_explicit_and_symbolic_boundary_is_1000_bases() {
        let bases: Vec<u8> = (0..3000).map(|i| b"ACGTTGCAAC"[i % 10]).collect();
        let reference = reference_of(&bases);
        let empty = Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        };
        let mut svs = vec![
            sv(Class::Deletion, 0, 1000, 0),
            sv(Class::Deletion, 1, 1001, 1),
            sv(Class::Deletion, 1, 1001, 2),
        ];
        let mut duplication = sv(Class::TandemDuplication, 0, 500, 3);
        duplication.copies = 3;
        svs.push(duplication.clone());
        duplication.length = 501;
        duplication.copy = 4;
        svs.push(duplication);
        svs.push(sv(Class::Inversion, 0, 1000, 5));
        svs.push(sv(Class::Insertion, 4, 1001, 6));
        let plan = Plan::new(svs.clone(), &empty, &[], &reference);
        let records = plan.records(&reference, &vec![Inserted::FromReference; svs.len()]);
        type Summary = (usize, usize, String, Option<usize>, Vec<u32>);
        let summary: Vec<Summary> = records
            .iter()
            .map(|r| {
                let alternate = if r.is_symbolic() {
                    String::from_utf8_lossy(&r.alternate).into_owned()
                } else {
                    r.alternate.len().to_string()
                };
                (
                    r.pos,
                    r.reference.len(),
                    alternate,
                    r.end,
                    r.carriers.clone(),
                )
            })
            .collect();
        assert_eq!(
            summary,
            [
                (0, 1, "<DUP:TANDEM>".to_owned(), Some(502), vec![4]),
                (0, 1, "1001".to_owned(), None, vec![3]),
                (0, 1001, "1".to_owned(), None, vec![0]),
                (1, 1, "<DEL>".to_owned(), Some(1003), vec![1, 2]),
                (1, 1000, "1000".to_owned(), None, vec![5]),
                (4, 1, "<INS>".to_owned(), Some(5), vec![6]),
            ]
        );
        for record in &records {
            assert!(record.end.unwrap_or(0) <= bases.len(), "{record:?}");
        }
    }

    /// **Dos inserciones simbólicas de longitud distinta en la misma ancla**
    /// tienen el mismo `ALT` (`<INS>`) y el mismo `END`, pero no son el mismo
    /// estructural: dos registros, cada uno con su `SVLEN` (hallazgo de la
    /// revisión de la entrega 6). Muere si la clave de fusión no lleva
    /// `SVLEN`. Las de la misma longitud sí se funden.
    #[test]
    fn symbolic_insertions_of_different_length_are_not_fused() {
        let bases: Vec<u8> = (0..3000).map(|i| b"ACGTTGCAAC"[i % 10]).collect();
        let reference = reference_of(&bases);
        let empty = Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        };
        let svs = vec![
            sv(Class::Insertion, 4, 1200, 0),
            sv(Class::Insertion, 4, 1300, 1),
            sv(Class::Insertion, 4, 1300, 2),
        ];
        let plan = Plan::new(svs, &empty, &[], &reference);
        let records = plan.records(&reference, &vec![Inserted::FromReference; 3]);
        let summary: Vec<(usize, Vec<u32>)> = records
            .iter()
            .map(|r| (r.svlen, r.carriers.clone()))
            .collect();
        assert_eq!(summary, [(1200, vec![0]), (1300, vec![1, 2])]);
    }

    /// **Dos duplicaciones simbólicas iguales salvo en el número de copias**
    /// (F1-EST-06; hallazgo menor de la revisión de cierre, área de
    /// estructurales y verdad): la misma `<DUP:TANDEM>` de 1100 pb en la
    /// misma ancla, con 2 copias en la copia 0 y con 3 en las copias 1 y 2,
    /// tiene el mismo `ALT`, `SVLEN` y `END`, pero no es el mismo
    /// estructural: dos registros, uno con `CN=2` y otro con `CN=3`, y las
    /// dos de `CN=3` sí se funden. Muere si la clave de fusión no lleva `CN`
    /// (un solo registro con `CN=2` para las tres copias: una verdad falsa).
    #[test]
    fn symbolic_duplications_of_different_copy_number_are_not_fused() {
        let bases: Vec<u8> = (0..3000).map(|i| b"ACGTTGCAAC"[i % 10]).collect();
        let reference = reference_of(&bases);
        let empty = Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        };
        let mut svs = Vec::new();
        for (copy, copies) in [(0, 2), (1, 3), (2, 3)] {
            let mut duplication = sv(Class::TandemDuplication, 4, 1100, copy);
            duplication.copies = copies;
            svs.push(duplication);
        }
        let plan = Plan::new(svs, &empty, &[], &reference);
        let records = plan.records(&reference, &vec![Inserted::FromReference; 3]);
        type Summary<'a> = (&'a [u8], usize, Option<usize>, Option<u8>, Vec<u32>);
        let summary: Vec<Summary<'_>> = records
            .iter()
            .map(|r| {
                (
                    r.alternate.as_slice(),
                    r.svlen,
                    r.end,
                    r.copy_number,
                    r.carriers.clone(),
                )
            })
            .collect();
        assert_eq!(
            summary,
            [
                (&b"<DUP:TANDEM>"[..], 1100, Some(1105), Some(2), vec![0]),
                (&b"<DUP:TANDEM>"[..], 1100, Some(1105), Some(3), vec![1, 2]),
            ]
        );
    }

    /// El contenido de una inserción sigue la composición de la referencia:
    /// con una referencia de 90 % A y 10 % C, ninguna G ni T y cerca de un
    /// 90 % de A. Muere con bases uniformes.
    #[test]
    fn insertion_content_follows_the_reference_composition() {
        let bases: Vec<u8> = (0..1000)
            .map(|i| if i % 10 == 0 { b'C' } else { b'A' })
            .collect();
        let weights = composition(&reference_of(&bases));
        let mut rng = RootSeed::from_bytes([5; 32]).stream("t", &[]);
        let content = insertion_content(&mut rng, &weights, 5000, b'C');
        assert!(!content.iter().any(|b| matches!(b, b'G' | b'T')));
        let a = content.iter().filter(|b| **b == b'A').count() as f64 / 5000.0;
        assert!((a - 0.9).abs() < 0.02, "{a}");
        assert_ne!(content.last(), Some(&b'C'));
    }

    /// La lista explícita: cabecera, errores con su línea, `copies` solo en
    /// la duplicación, dos de una copia que se tocan, y la misma inserción
    /// escrita en dos copias es la misma secuencia (y un solo registro).
    #[test]
    fn the_list_is_parsed_and_checked() {
        let bases: Vec<u8> = (0..400).map(|i| b"ACGTTGCAAC"[i % 10]).collect();
        let reference = reference_of(&bases);
        let individuals = vec!["I1".to_owned(), "I2".to_owned()];
        let seed = RootSeed::from_bytes([3; 32]);
        let parse = |body: &str| {
            parse_list(
                &format!("{LIST_HEADER_E6}\n{body}"),
                &reference,
                &individuals,
                2,
                seed,
            )
        };
        let listed = parse("I1\t1\tchr1\t11\tINS\t60\t.\nI2\t2\tchr1\t11\tINS\t60\t.\n\nI1\t2\tchr1\t101\tDUP\t52\t.\n").unwrap();
        assert_eq!(listed.len(), 3);
        assert_eq!(listed[0].inserted, listed[1].inserted);
        assert_eq!(listed[0].inserted.len(), 60);
        assert_eq!(
            (listed[1].copy, listed[2].copy, listed[2].copies),
            (3, 1, 2)
        );
        let plan = Plan::new(
            listed.clone(),
            &Matrix {
                sites: Vec::new(),
                loci: Vec::new(),
                dropped_all_zero: 0,
            },
            &[],
            &reference,
        );
        let records = plan.records(&reference, &vec![Inserted::FromReference; 3]);
        assert_eq!(
            records
                .iter()
                .map(|r| r.carriers.clone())
                .collect::<Vec<_>>(),
            [vec![0, 3], vec![1]]
        );
        for (body, expected) in [
            (
                "I3\t1\tchr1\t11\tDEL\t61\t.",
                "línea 2 de la lista de estructurales: el individuo «I3»",
            ),
            ("I1\t3\tchr1\t11\tDEL\t61\t.", "copy «3»"),
            ("I1\t1\tchrX\t11\tDEL\t61\t.", "«chrX»"),
            ("I1\t1\tchr1\t11\tCNV\t60\t.", "clase «CNV»"),
            ("I1\t1\tchr1\t11\tDEL\t61\t2", "copies solo"),
            ("I1\t1\tchr1\t11\tDUP\t60\t11", "de 2 a 10"),
            ("I1\t1\tchr1\t390\tDEL\t61\t.", "a cada lado"),
            ("I1\t1\tchr1\t11\tDEL\t61", "7 columnas"),
            // Longitudes absurdas (hallazgo de la revisión): desbordaban o
            // agotaban la memoria al crear la inserción.
            (
                "I1\t1\tchr1\t11\tDEL\t18446744073709551116\t.",
                "línea 2 de la lista de estructurales: la longitud 18446744073709551116 pasa del tope",
            ),
            (
                "I1\t1\tchr1\t11\tINS\t100000000000\t.",
                "la longitud 100000000000 pasa del tope de un estructural (1000000)",
            ),
            ("I1\t1\tchr1\t11\tINV\t1000000\t.", "a cada lado"),
            (
                "I1\t1\tchr1\t11\tDEL\t61\t.\nI1\t1\tchr1\t72\tINV\t61\t.",
                "línea 3 de la lista de estructurales: toca al estructural de la línea 2",
            ),
        ] {
            let error = parse(body).unwrap_err();
            assert!(error.contains(expected), "{body}: {error}");
        }
        // La deleción acaba en la 72: otro con ancla en la 72 la toca; en la
        // 73, no.
        assert!(parse("I1\t1\tchr1\t11\tDEL\t61\t.\nI1\t1\tchr1\t73\tINV\t61\t.").is_ok());
        assert!(
            parse_list("x\n", &reference, &individuals, 2, seed)
                .unwrap_err()
                .contains("primera línea")
        );
    }

    fn config(classes: &[(Class, f64)], max_length: usize) -> StructuralConfig {
        StructuralConfig {
            classes: classes
                .iter()
                .map(|(class, mean)| {
                    (
                        *class,
                        ClassConfig::new(
                            *mean,
                            50,
                            max_length,
                            if *class == Class::TandemDuplication {
                                3
                            } else {
                                1
                            },
                        ),
                    )
                })
                .collect(),
            list: None,
            indel_length_p: crate::matrix::DEFAULT_LENGTH_GEOMETRIC_P,
            indel_max_length: crate::matrix::MAX_INDEL_LENGTH,
        }
    }

    /// **Lo sorteado por copia esquiva lo heredado** (entrega 22,
    /// V2-CON-04): con una deleción heredada de los fundadores cada 1000
    /// bases en las copias 0 y 7 (de 400 pb, el 40 % de cada copia), ninguna
    /// deleción sorteada de esas copias la toca, y las demás copias no se
    /// enteran: lo que sortean es lo mismo que sin heredados. Lo heredado no
    /// sale entre lo devuelto (lo añade quien llama). Muere si lo heredado no
    /// entra en lo ya colocado de cada una de sus copias (se sortearía
    /// encima, como sin él); con la entrega 24 cada heredado va una sola vez
    /// con sus dos copias ([`Shared`]).
    #[test]
    fn drawing_around_inherited_structurals_never_touches_them() {
        let bases: Vec<u8> = (0..20_000)
            .map(|i| b"ACGTTGCAACGT"[(i * 7 + i / 13) % 12])
            .collect();
        let reference = reference_of(&bases);
        let individuals: Vec<String> = (0..20).map(|i| format!("I{i}")).collect();
        let seed = RootSeed::from_bytes([22; 32]);
        let deletions = config(&[(Class::Deletion, 15.0)], 300);
        let inherited: Vec<Shared> = (0..20)
            .map(|k| k * 1000 + 100)
            .filter(|&anchor| bases[anchor] != bases[anchor + 400])
            .map(|anchor| {
                Shared::new(
                    Structural {
                        class: Class::Deletion,
                        seq: 0,
                        anchor,
                        length: 400,
                        copies: 1,
                        inserted: Vec::new(),
                        copy: 0,
                        inverted: false,
                        source: None,
                    },
                    vec![7, 0],
                )
            })
            .collect();
        assert!(inherited.len() >= 10);
        let (around, _) = draw_around(
            &deletions,
            Vec::new(),
            &inherited,
            &reference,
            seed,
            &individuals,
            2,
        )
        .unwrap();
        let (plain, _) = draw(&deletions, Vec::new(), &reference, seed, &individuals, 2).unwrap();
        let in_copy = |list: &[Structural], copy: u32| -> Vec<Structural> {
            list.iter().filter(|s| s.copy == copy).cloned().collect()
        };
        // Si `structural` toca lo heredado de su copia.
        let touches_inherited = |structural: &Structural| {
            inherited.iter().any(|shared| {
                shared.copies.contains(&structural.copy)
                    && Structural {
                        copy: structural.copy,
                        ..shared.structural.clone()
                    }
                    .touches(structural)
            })
        };
        for carrier in [0, 7] {
            let mine = in_copy(&around, carrier);
            assert!(mine.len() >= 5, "{}", mine.len());
            for structural in &mine {
                assert!(!touches_inherited(structural), "{structural:?}");
            }
            // Sin esquivar, alguna de las de esa copia caía encima.
            assert!(in_copy(&plain, carrier).iter().any(touches_inherited));
        }
        for copy in (1..40).filter(|copy| *copy != 7) {
            assert_eq!(in_copy(&around, copy), in_copy(&plain, copy), "{copy}");
        }
        assert!(!around.iter().any(|s| {
            inherited.iter().any(|shared| {
                shared.structural.anchor == s.anchor
                    && shared.structural.length == s.length
                    && shared.copies.contains(&s.copy)
            })
        }));
    }

    /// El sorteo: recuento de Poisson por copia (media realizada cerca de la
    /// pedida), cada uno cabe y no toca otro de su copia, lo que no cabe se
    /// cuenta, y el azar es por copia y clase: añadir una clase no cambia las
    /// demás.
    #[test]
    fn drawing_is_poisson_per_copy_and_class_and_independent() {
        let bases: Vec<u8> = (0..20_000)
            .map(|i| b"ACGTTGCAACGT"[(i * 7 + i / 13) % 12])
            .collect();
        let reference = reference_of(&bases);
        let individuals: Vec<String> = (0..200).map(|i| format!("I{i}")).collect();
        let seed = RootSeed::from_bytes([4; 32]);
        let deletions = config(&[(Class::Deletion, 1.5)], 300);
        let (alone, report) =
            draw(&deletions, Vec::new(), &reference, seed, &individuals, 2).unwrap();
        let mean = alone.len() as f64 / 400.0;
        assert!((mean - 1.5).abs() < 0.15, "{mean}");
        assert_eq!(report.placed[0], alone.len() as u64);
        for structural in &alone {
            assert_eq!(structural.check(&bases), Ok(()));
            assert!(
                !alone
                    .iter()
                    .any(|other| other != structural && other.touches(structural))
            );
        }
        let both = config(&[(Class::Deletion, 1.5), (Class::Inversion, 1.0)], 300);
        let (together, _) = draw(&both, Vec::new(), &reference, seed, &individuals, 2).unwrap();
        let only_deletions: Vec<&Structural> = together
            .iter()
            .filter(|s| s.class == Class::Deletion)
            .collect();
        assert_eq!(only_deletions, alone.iter().collect::<Vec<_>>());
        // Una secuencia demasiado corta: nada cabe y todo se cuenta.
        let short = reference_of(&bases[..51]);
        let (none, report) = draw(&deletions, Vec::new(), &short, seed, &individuals, 2).unwrap();
        assert!(none.is_empty());
        assert_eq!(
            report.not_placed,
            report.placed.iter().sum::<u64>() + mean_count(&deletions, &individuals, seed)
        );
    }

    /// Los recuentos de Poisson que pide el sorteo (para la prueba anterior).
    fn mean_count(config: &StructuralConfig, individuals: &[String], seed: RootSeed) -> u64 {
        let mut total = 0;
        for id in individuals {
            for copy in ["1", "2"] {
                for (class, parameters) in &config.classes {
                    let mut rng = seed.stream("structural", &[id, copy, class.code()]);
                    total += poisson(&mut rng, parameters.mean).unwrap();
                }
            }
        }
        total
    }

    /// Bases A/C/G/T pseudoaleatorias y deterministas.
    fn pseudo_bases(length: usize, mut state: u64) -> Vec<u8> {
        (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    fn duplication(class: Class, anchor: usize, length: usize, copies: u8) -> Structural {
        Structural {
            copies,
            ..sv(class, anchor, length, 0)
        }
    }

    fn divergence(rate: f64, indel_fraction: f64, composition: [f64; 4]) -> Divergence {
        Divergence {
            rate,
            indel_fraction,
            lengths: crate::matrix::truncated_geometric_weights(0.3, 49),
            composition,
        }
    }

    /// **Lo que inserta una duplicación, sin divergencia** (F1-EST-07): la de
    /// tándem con 3 copias, dos repeticiones del cuerpo; invertida, dos del
    /// complementario inverso, con sus tractos reflejados y marcados como
    /// invertidos; la dispersa, una sola. Muere si la orientación no se aplica,
    /// si los tractos no se reflejan o si se cuentan mal las repeticiones.
    #[test]
    fn added_repeats_follow_the_orientation_and_keep_their_tracts() {
        let body = b"AACCGGTTTTACGTAAAAAAAAAAGG".to_vec();
        let tract = PlacedRepeat {
            start: 14,
            end: 24,
            repeat: 7,
            inverted: false,
        };
        let forward = duplication(Class::TandemDuplication, 0, 60, 3);
        let added = forward.added(&body, &[tract], b'C', None).unwrap();
        assert_eq!(added.bases, [body.clone(), body.clone()].concat());
        assert_eq!(
            added.tracts,
            [
                tract,
                PlacedRepeat {
                    start: 40,
                    end: 50,
                    ..tract
                }
            ]
        );
        assert_eq!((added.base_changes, added.indels), (0, 0));
        let inverted = Structural {
            inverted: true,
            ..forward.clone()
        };
        let added = inverted.added(&body, &[tract], b'C', None).unwrap();
        let mut reverse = Vec::new();
        reverse_complement_into(&body, &mut reverse);
        assert_eq!(&reverse[2..12], b"TTTTTTTTTT");
        assert_eq!(added.bases, [reverse.clone(), reverse.clone()].concat());
        let mirrored = PlacedRepeat {
            start: 2,
            end: 12,
            repeat: 7,
            inverted: true,
        };
        assert_eq!(
            added.tracts,
            [
                mirrored,
                PlacedRepeat {
                    start: 28,
                    end: 38,
                    ..mirrored
                }
            ]
        );
        let dispersed = Structural {
            source: Some((0, 100)),
            ..duplication(Class::DispersedDuplication, 0, 26, 1)
        };
        let added = dispersed.added(&body, &[tract], b'C', None).unwrap();
        assert_eq!((added.bases, added.tracts), (body, vec![tract]));
    }

    /// **Recuento de la divergencia** (F1-EST-07): con tasa 0,01 sobre un
    /// origen de 200 000 pb, unos 2000 cambios, y la fracción de *indels*
    /// pedida. Las comprobaciones no se fían de los contadores:
    ///
    /// - sin *indels*, los cambios de base son las diferencias, base a base,
    ///   entre lo insertado y el cuerpo (y lo insertado mide lo mismo);
    /// - solo con *indels*, sobre un cuerpo sin T y con lo insertado solo de
    ///   T (la composición), las tiras de T son las inserciones (la mitad) y
    ///   las bases que faltan, las borradas: la mitad de los *indels* por la
    ///   longitud media de la geométrica truncada (unas 3,33).
    ///
    /// Muere si la tasa no se multiplica por la longitud, si la fracción de
    /// *indels* o la mitad de inserciones se invierte, si los cambios se
    /// cuentan sin aplicarse o si lo insertado no sigue la composición.
    #[test]
    fn divergence_counts_follow_the_rate_and_the_indel_fraction() {
        let body = pseudo_bases(200_000, 11);
        let dispersed = Structural {
            source: Some((0, 0)),
            ..duplication(Class::DispersedDuplication, 0, body.len(), 1)
        };
        let anchor = b'A';
        let run = |model: &Divergence, seed: u8| {
            let mut rng = RootSeed::from_bytes([seed; 32]).stream("t", &[]);
            dispersed
                .added(&body, &[], anchor, Some((model, &mut rng)))
                .unwrap()
        };
        let mixed = run(&divergence(0.01, 0.25, [1.0; 4]), 1);
        let total = (mixed.base_changes + mixed.indels) as f64;
        assert!((total - 2000.0).abs() < 130.0, "{total}");
        let fraction = mixed.indels as f64 / total;
        assert!((fraction - 0.25).abs() < 0.03, "{fraction}");
        let substitutions = run(&divergence(0.01, 0.0, [1.0; 4]), 2);
        assert_eq!(substitutions.indels, 0);
        assert_eq!(substitutions.bases.len(), body.len());
        let differences = substitutions
            .bases
            .iter()
            .zip(&body)
            .filter(|(a, b)| a != b)
            .count() as u64;
        assert_eq!(differences, substitutions.base_changes);
        assert!((differences as f64 - 2000.0).abs() < 130.0, "{differences}");
        // Solo indels, sobre un cuerpo sin T, con lo insertado solo de T.
        let no_t: Vec<u8> = body
            .iter()
            .map(|b| if *b == b'T' { b'G' } else { *b })
            .collect();
        let mut rng = RootSeed::from_bytes([3; 32]).stream("t", &[]);
        let indels = dispersed
            .added(
                &no_t,
                &[],
                anchor,
                Some((&divergence(0.01, 1.0, [0.0, 0.0, 0.0, 1.0]), &mut rng)),
            )
            .unwrap();
        assert_eq!(indels.base_changes, 0);
        let n = indels.indels as f64;
        assert!((n - 2000.0).abs() < 130.0, "{n}");
        let inserted_bases = indels.bases.iter().filter(|b| **b == b'T').count();
        let runs = indels
            .bases
            .windows(2)
            .filter(|w| w[1] == b'T' && w[0] != b'T')
            .count() as f64;
        assert!((runs - n / 2.0).abs() < 0.08 * n / 2.0, "{runs} de {n}");
        let deleted = (no_t.len() + inserted_bases - indels.bases.len()) as f64;
        let mean = 1.0 / 0.3;
        assert!(
            (deleted - n / 2.0 * mean).abs() < 0.1 * n / 2.0 * mean,
            "{deleted}"
        );
        // Cada repetición añadida se sortea por separado: en una de tándem
        // con 3 copias, las dos añadidas salen distintas.
        let tandem = duplication(Class::TandemDuplication, 0, 1000, 3);
        let mut rng = RootSeed::from_bytes([4; 32]).stream("t", &[]);
        let two = tandem
            .added(
                &body[..1000],
                &[],
                anchor,
                Some((&divergence(0.01, 0.0, [1.0; 4]), &mut rng)),
            )
            .unwrap();
        assert_ne!(two.bases[..1000], two.bases[1000..]);
        for half in [&two.bases[..1000], &two.bases[1000..]] {
            assert_ne!(half, &body[..1000]);
        }
    }

    /// **Normalizado** (F1-EST-07): la última base insertada nunca repite el
    /// ancla, aunque la divergencia le caiga encima. Con tasa 0,2 y la mitad
    /// de *indels* sobre un cuerpo de 60 pb que acaba en C, ancla A, en 3000
    /// sorteos de una dispersa y de una de tándem con 4 copias (la última base
    /// es la de su tercera repetición añadida): la última base cambia muchas
    /// veces y nunca es A. Muere si el cambio de base de la última no excluye
    /// el ancla, si una deleción se la puede llevar (la nueva última sería
    /// cualquier base) o si la protección cae en otra repetición que la
    /// última.
    #[test]
    fn the_last_inserted_base_never_repeats_the_anchor() {
        let mut body = pseudo_bases(60, 5);
        body[59] = b'C';
        let dispersed = Structural {
            source: Some((0, 0)),
            ..duplication(Class::DispersedDuplication, 0, 60, 1)
        };
        let tandem = duplication(Class::TandemDuplication, 0, 60, 4);
        let model = divergence(0.2, 0.5, [1.0; 4]);
        for duplication in [dispersed, tandem] {
            let mut changed = 0;
            for index in 0..3000_u32 {
                let mut rng = RootSeed::from_bytes([9; 32]).stream("t", &[&index.to_string()]);
                let added = duplication
                    .added(&body, &[], b'A', Some((&model, &mut rng)))
                    .unwrap();
                let last = *added.bases.last().unwrap();
                assert_ne!(last, b'A', "{:?}, sorteo {index}", duplication.class);
                changed += usize::from(last != b'C');
            }
            assert!(changed > 200, "{changed}");
        }
    }

    /// **Un tracto con un cambio dentro no tartamudea; los demás se mueven**
    /// (F1-EST-07): para el tracto 10..20 de una repetición, una inserción
    /// delante o justo en su inicio lo desplaza, una deleción delante lo
    /// acerca, y una inserción justo detrás no lo toca; un cambio de base, una
    /// deleción que lo pisa o una inserción entre dos de sus bases lo quitan.
    #[test]
    fn a_tract_with_a_change_inside_is_dropped_and_the_others_shift() {
        let change = |start: usize, end: usize, inserted: usize| Change {
            start,
            end,
            inserted,
        };
        assert_eq!(shifted(10, 20, &[]), Some(10));
        assert_eq!(shifted(10, 20, &[change(3, 3, 4)]), Some(14));
        assert_eq!(shifted(10, 20, &[change(10, 10, 2)]), Some(12));
        assert_eq!(shifted(10, 20, &[change(2, 7, 0)]), Some(5));
        assert_eq!(shifted(10, 20, &[change(4, 5, 1)]), Some(10));
        assert_eq!(shifted(10, 20, &[change(20, 20, 3)]), Some(10));
        assert_eq!(shifted(10, 20, &[change(20, 21, 1)]), Some(10));
        assert_eq!(shifted(10, 20, &[change(19, 20, 1)]), None);
        assert_eq!(shifted(10, 20, &[change(10, 11, 1)]), None);
        assert_eq!(shifted(10, 20, &[change(15, 15, 2)]), None);
        assert_eq!(shifted(10, 20, &[change(11, 11, 2)]), None);
        assert_eq!(shifted(10, 20, &[change(5, 11, 0)]), None);
        assert_eq!(shifted(10, 20, &[change(19, 25, 0)]), None);
    }

    /// **Lo que anulan una duplicación invertida y una dispersa en su copia**
    /// (F1-EST-07), en base 1. En la copia 0, la de tándem invertida (ancla 11,
    /// cuerpo 12..=61) anula el SNP de la primera base del cuerpo, que daría
    /// la última insertada, y conserva el de la última; una dispersa con
    /// destino en 181 anula la deleción anclada en 179 que cruza su ancla. En
    /// la copia 1, una dispersa con destino en 151 y origen 100..=129 conserva
    /// el SNP de dentro del origen, anula el de su última base y la deleción
    /// que cruza su borde izquierdo, y conserva el SNP del ancla. Muere si la
    /// invertida protege la base que no toca, si el origen no cuenta como
    /// zona o si el destino no se trata como una inserción.
    #[test]
    fn an_inverted_and_a_dispersed_duplication_cancel_what_their_insertion_end_touches() {
        let bases = bases_200();
        let reference = reference_of(&bases);
        let snp = |pos1: usize| {
            let base = bases[pos1 - 1];
            let alternate = if base == b'A' { "C" } else { "A" };
            site(pos1, &(base as char).to_string(), alternate, 0.1)
        };
        let crossing = site(
            99,
            std::str::from_utf8(&bases[98..101]).unwrap(),
            std::str::from_utf8(&bases[98..99]).unwrap(),
            0.1,
        );
        let at_destination = site(
            179,
            std::str::from_utf8(&bases[178..181]).unwrap(),
            std::str::from_utf8(&bases[178..179]).unwrap(),
            0.1,
        );
        let matrix = build(
            vec![
                snp(12),
                snp(61),
                crossing,
                snp(115),
                snp(129),
                snp(151),
                at_destination,
            ],
            &reference,
            false,
        )
        .unwrap();
        assert_eq!(matrix.loci.len(), 7);
        let inverted = Structural {
            inverted: true,
            ..duplication(Class::TandemDuplication, 10, 50, 2)
        };
        let elsewhere = Structural {
            source: Some((0, 62)),
            ..duplication(Class::DispersedDuplication, 180, 30, 1)
        };
        let dispersed = Structural {
            source: Some((0, 99)),
            copy: 1,
            ..duplication(Class::DispersedDuplication, 150, 30, 1)
        };
        let plan = Plan::new(
            vec![inverted, elsewhere, dispersed],
            &matrix,
            &[],
            &reference,
        );
        let mut alleles = vec![1; 14];
        plan.cancel_individual(&matrix, 0, 2, &mut alleles, &mut []);
        let by_locus: Vec<[u8; 2]> = alleles.chunks(2).map(|c| [c[0], c[1]]).collect();
        assert_eq!(
            by_locus,
            [
                [0, 1], // 12: primera base del cuerpo invertido
                [1, 1], // 61: última base del cuerpo invertido
                [1, 0], // 99: cruza el borde izquierdo del origen
                [1, 1], // 115: dentro del origen
                [1, 0], // 129: última base del origen
                [1, 1], // 151: ancla del destino
                [0, 1], // 179: cruza el ancla del destino de la copia 0
            ]
        );
    }

    /// **Lo que ve la meiosis de cada estructural** (V3-HER-01 y 02): la
    /// huella con su ancla, el origen de una dispersa, y el mismo número solo
    /// en los que dan el mismo registro: iguales en clase, ancla, longitud,
    /// repeticiones, orientación, origen y bases insertadas, también las de
    /// una duplicación, que salen de `added`. Cada fila cambia una sola
    /// cosa. Muere si alguna deja de compararse.
    #[test]
    fn two_structurals_are_the_same_only_with_the_same_record_and_insert() {
        let bases = bases_200();
        let reference = reference_of(&bases);
        let matrix = build(Vec::new(), &reference, false).unwrap();
        let tandem = duplication(Class::TandemDuplication, 20, 30, 2);
        let dispersed = Structural {
            source: Some((0, 99)),
            ..duplication(Class::DispersedDuplication, 150, 30, 1)
        };
        let mut other_insertion = sv(Class::Insertion, 60, 50, 0);
        other_insertion.inserted[7] = b'T';
        let same = Some(&b"CCGG"[..]);
        let changed = Some(&b"CCGT"[..]);
        let cases = [
            (sv(Class::Deletion, 20, 30, 0), None, None),
            (sv(Class::Inversion, 20, 30, 0), None, None),
            (sv(Class::Deletion, 21, 30, 0), None, None),
            (sv(Class::Deletion, 20, 31, 0), None, None),
            (sv(Class::Insertion, 60, 50, 0), None, None),
            (other_insertion, None, None),
            (tandem.clone(), same, None),
            (tandem.clone(), changed, None),
            (
                Structural {
                    copies: 3,
                    ..tandem.clone()
                },
                same,
                None,
            ),
            (
                Structural {
                    inverted: true,
                    ..tandem
                },
                same,
                None,
            ),
            (dispersed.clone(), same, Some((0, 99, 129))),
            (
                Structural {
                    source: Some((0, 98)),
                    ..dispersed
                },
                same,
                Some((0, 98, 128)),
            ),
        ];
        // Cada una dos veces, en las copias 0 y 1.
        let mut svs = Vec::new();
        let mut expected = Vec::new();
        for copy in 0..2 {
            for (index, (structural, added, origin)) in cases.iter().enumerate() {
                svs.push(Structural {
                    copy,
                    ..structural.clone()
                });
                expected.push((index, *added, *origin));
            }
        }
        // El plan los guarda ordenados: se busca cada uno por su contenido.
        let plan = Plan::new(svs.clone(), &matrix, &[], &reference);
        assert_eq!(plan.svs().len(), svs.len());
        let mut left: Vec<(Structural, _)> = svs.into_iter().zip(expected).collect();
        let order: Vec<_> = plan
            .svs()
            .iter()
            .map(|stored| {
                let at = left.iter().position(|(s, _)| s == stored).unwrap();
                left.remove(at).1
            })
            .collect();
        let added: BTreeMap<usize, Vec<u8>> = order
            .iter()
            .enumerate()
            .filter_map(|(index, (_, added, _))| added.map(|bases| (index, bases.to_vec())))
            .collect();
        let footprints = plan.footprints(&added);
        for ((case, _, origin), (footprint, structural)) in
            order.iter().zip(footprints.iter().zip(plan.svs()))
        {
            assert_eq!(footprint.start, structural.anchor);
            assert_eq!(footprint.end, structural.last() + 1);
            assert_eq!(footprint.origin, *origin);
            for ((other, _, _), found) in order.iter().zip(&footprints) {
                assert_eq!(
                    found.record == footprint.record,
                    other == case,
                    "{case} {other}"
                );
            }
        }
    }

    /// **Las copias de los cruces en el plan** (V3-HER-04): heredan el
    /// estructural, así que cuentan en sus copias, en las que pierden una
    /// base y en lo que pisa su huella; pero no se les anula nada, porque
    /// sus alelos llegan anulados, y el origen de una dispersa no les
    /// prohíbe el suyo. La copia 0 lleva una deleción (ancla 11, cuerpo
    /// 12..=61) y la 1, una dispersa con el origen en 100..=129 y un cambio
    /// que lo cruza (99); la 2 hereda la deleción y la 3, la dispersa, con
    /// los alelos de otra copia en el origen. Muere si `cancel_column` anula
    /// a los herederos, si `touching` les aplica el origen, y si dejan de
    /// contar en la huella o en `deleted_at`.
    #[test]
    fn crosses_inherit_structurals_without_cancelling_again() {
        let bases = bases_200();
        let reference = reference_of(&bases);
        let inside = site(
            30,
            std::str::from_utf8(&bases[29..33]).unwrap(),
            std::str::from_utf8(&bases[29..30]).unwrap(),
            0.1,
        );
        let crossing = site(
            99,
            std::str::from_utf8(&bases[98..101]).unwrap(),
            std::str::from_utf8(&bases[98..99]).unwrap(),
            0.1,
        );
        let matrix = build(vec![inside, crossing], &reference, false).unwrap();
        let dispersed = Structural {
            source: Some((0, 99)),
            copy: 1,
            ..duplication(Class::DispersedDuplication, 150, 30, 1)
        };
        let svs = vec![sv(Class::Deletion, 10, 50, 0), dispersed];
        let mut plan = Plan::new(svs, &matrix, &[], &reference);
        let index = |class: Class| plan.svs().iter().position(|s| s.class == class).unwrap();
        let (deletion, dispersed) = (
            index(Class::Deletion) as u32,
            index(Class::DispersedDuplication) as u32,
        );
        assert!(!plan.is_inherited(deletion as usize));
        plan.inherit(2, [(2, vec![deletion]), (3, vec![dispersed])].into_iter());
        assert!(plan.is_inherited(deletion as usize) && plan.is_inherited(dispersed as usize));
        assert_eq!(plan.indices_of_copy(2).collect::<Vec<_>>(), [deletion]);
        assert_eq!(plan.indices_of_copy(3).collect::<Vec<_>>(), [dispersed]);
        // El 30, dentro de la deleción, solo se anula en la copia 0; el 99,
        // solo en la 1.
        let mut column = vec![1; 4];
        assert_eq!(plan.cancel_column(Small::Locus(0), &matrix, &mut column), 1);
        assert_eq!(column, [0, 1, 1, 1]);
        let mut column = vec![1; 4];
        assert_eq!(plan.cancel_column(Small::Locus(1), &matrix, &mut column), 1);
        assert_eq!(column, [1, 0, 1, 1]);
        let mut deleted: Vec<u32> = plan.deleted_at(0, 30).collect();
        deleted.sort_unstable();
        assert_eq!(deleted, [0, 2]);
        let touching = |start: usize, end: usize| {
            let mut copies: Vec<u32> = plan.touching(0, start, end).map(|t| t.0).collect();
            copies.sort_unstable();
            copies
        };
        assert_eq!(touching(29, 33), [0, 2]);
        assert_eq!(touching(98, 101), [1]);
        assert_eq!(touching(149, 152), [1, 3]);
    }

    /// **Lo que cabe de una duplicación dispersa o invertida** (F1-EST-07):
    /// el origen dentro de su secuencia; el destino fuera de él (justo delante
    /// sí); la última base insertada distinta del ancla, en la dispersa (la
    /// última del origen, o la complementaria de la primera si es invertida)
    /// y en la de tándem invertida (la complementaria de la primera del
    /// cuerpo); y el origen cuenta como huella para tocarse con otro de la
    /// copia, en los dos sentidos.
    #[test]
    fn dispersed_and_inverted_duplications_fit_only_where_they_can() {
        let mut bases = pseudo_bases(400, 21);
        bases[199] = b'A'; // ancla del destino
        bases[99] = b'G'; // primera base del origen 99..=158
        bases[158] = b'C'; // última base del origen
        bases[9] = b'C'; // ancla de la de tándem
        bases[10] = b'G'; // primera base de su cuerpo
        let reference = reference_of(&bases);
        let dispersed = |anchor: usize, start: usize, inverted: bool| Structural {
            source: Some((0, start)),
            inverted,
            ..duplication(Class::DispersedDuplication, anchor, 60, 1)
        };
        assert_eq!(dispersed(199, 99, false).fits(&reference), Ok(()));
        assert_eq!(dispersed(98, 99, false).fits(&reference), Ok(()));
        let error = dispersed(120, 99, false).fits(&reference).unwrap_err();
        assert!(error.contains("dentro del origen"), "{error}");
        // Los bordes del origen (revisión de la versión 0.5.0): el destino en
        // su primera base o en la última cae dentro; justo detrás, no. Sin
        // invertir, un destino en la última base del origen repetiría
        // siempre el ancla (la última insertada es esa misma base), así que
        // los bordes se prueban invertidos, con la última del origen (A)
        // distinta de la complementaria de la primera (G → C), y la de
        // detrás (T) también.
        let mut edges = bases.clone();
        edges[158] = b'A';
        edges[159] = b'T';
        let edges = reference_of(&edges);
        for anchor in [99, 158] {
            let error = dispersed(anchor, 99, true).fits(&edges).unwrap_err();
            assert!(error.contains("dentro del origen"), "{anchor}: {error}");
        }
        assert_eq!(dispersed(159, 99, true).fits(&edges), Ok(()));
        let error = dispersed(199, 341, false).fits(&reference).unwrap_err();
        assert!(error.contains("pasa del final"), "{error}");
        assert_eq!(dispersed(199, 340, false).fits(&reference), Ok(()));
        // La última del origen (C) repite un ancla C; invertida, la
        // complementaria de la primera (G → C), también.
        let mut other = bases.clone();
        other[199] = b'C';
        let other = reference_of(&other);
        for inverted in [false, true] {
            let error = dispersed(199, 99, inverted).fits(&other).unwrap_err();
            assert!(error.contains("repite la del ancla"), "{inverted}: {error}");
        }
        // Invertida con ancla A: la complementaria de G es C, cabe.
        assert_eq!(dispersed(199, 99, true).fits(&reference), Ok(()));
        // De tándem invertida: ancla C y primera base del cuerpo G (su
        // complementaria repite el ancla), con la última del cuerpo T; sin
        // invertir, cabe. Con la primera T cabe invertida, pero no si la
        // última del cuerpo repite el ancla: `bcftools norm` alinea su
        // registro simbólico como el de cualquier duplicación.
        let tandem = |inverted: bool| Structural {
            inverted,
            ..duplication(Class::TandemDuplication, 9, 60, 2)
        };
        let mut body_ends = bases.clone();
        body_ends[69] = b'T';
        let error = tandem(true).fits(&reference_of(&body_ends)).unwrap_err();
        assert!(error.contains("es invertida"), "{error}");
        assert_eq!(tandem(false).fits(&reference_of(&body_ends)), Ok(()));
        body_ends[10] = b'T';
        assert_eq!(tandem(true).fits(&reference_of(&body_ends)), Ok(()));
        body_ends[69] = b'C';
        let error = tandem(true).fits(&reference_of(&body_ends)).unwrap_err();
        assert!(error.contains("alineada a la izquierda"), "{error}");
        // El origen es huella: una deleción sobre él lo toca, y al revés.
        let deletion = sv(Class::Deletion, 140, 50, 0);
        assert!(deletion.touches(&dispersed(250, 99, false)));
        assert!(dispersed(250, 99, false).touches(&deletion));
        // Su última base también (revisión de la versión 0.5.0): una deleción
        // anclada en ella lo toca; la anclada justo detrás, no.
        assert!(sv(Class::Deletion, 158, 50, 0).touches(&dispersed(250, 99, false)));
        assert!(dispersed(250, 99, false).touches(&sv(Class::Deletion, 158, 50, 0)));
        assert!(!sv(Class::Deletion, 159, 50, 0).touches(&dispersed(250, 99, false)));
        assert!(!sv(Class::Deletion, 159, 50, 1).touches(&dispersed(140, 30, false)));
    }

    /// **El registro de una dispersa** (F1-EST-07): una inserción en su
    /// destino (`SVTYPE=INS`), explícita con lo insertado o `<INS>` por
    /// encima de 1000 pb, con `SVLEN` la longitud de lo insertado y su
    /// origen; dos simbólicas en la misma ancla, de la misma longitud y de
    /// orígenes distintos, son dos registros. Muere si la clave de fusión no
    /// lleva el origen o si `SVLEN` no es lo insertado.
    #[test]
    fn a_dispersed_duplication_is_an_insertion_with_its_origin() {
        let bases = pseudo_bases(5000, 31);
        let reference = reference_of(&bases);
        let empty = Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        };
        let dispersed = |start: usize, length: usize, copy: u32| Structural {
            source: Some((0, start)),
            copy,
            ..duplication(Class::DispersedDuplication, 10, length, 1)
        };
        let svs = vec![
            dispersed(100, 60, 0),
            dispersed(2000, 1200, 1),
            dispersed(3500, 1200, 2),
        ];
        let plan = Plan::new(svs, &empty, &[], &reference);
        let inserted = [
            Inserted::Bases(b"ACGT".repeat(16)),
            Inserted::Length(1190),
            Inserted::Length(1190),
        ];
        let records = plan.records(&reference, &inserted);
        let summary: Vec<_> = records
            .iter()
            .map(|r| {
                (
                    r.svtype,
                    r.svlen,
                    r.origin,
                    r.is_symbolic(),
                    r.alternate.len(),
                    r.carriers.clone(),
                )
            })
            .collect();
        // `<` va antes que las bases: los simbólicos, delante.
        assert_eq!(
            summary,
            [
                ("INS", 1190, Some((0, 2000, 3199)), true, 5, vec![1]),
                ("INS", 1190, Some((0, 3500, 4699)), true, 5, vec![2]),
                ("INS", 64, Some((0, 100, 159)), false, 65, vec![0]),
            ]
        );
        assert_eq!(records[0].end, Some(11));
        assert_eq!(records[2].reference, [bases[10]]);
        assert_eq!(records[2].alternate[1..], b"ACGT".repeat(16)[..]);
    }

    /// **La lista con las columnas de la entrega 6b** (F1-EST-07): origen y
    /// orientación de una dispersa, orientación de una de tándem, y sus
    /// errores con la línea. Muere si una columna se lee en la clase que no
    /// le toca o si un error pierde la línea.
    #[test]
    fn the_list_reads_the_origin_and_the_orientation() {
        let mut bases = pseudo_bases(600, 41);
        bases[299] = b'A'; // ancla del destino (300)
        bases[59] = b'C'; // última base del origen 1..=60
        bases[0] = b'C'; // primera base del origen
        bases[399] = b'C'; // ancla de la de tándem (400)
        bases[400] = b'T'; // primera base de su cuerpo
        bases[459] = b'G'; // última base de su cuerpo
        let reference = reference_of(&bases);
        let individuals = vec!["I1".to_owned()];
        let seed = RootSeed::from_bytes([3; 32]);
        let parse = |body: &str| {
            parse_list(
                &format!("{LIST_HEADER}\n{body}"),
                &reference,
                &individuals,
                2,
                seed,
            )
        };
        let listed = parse(
            "I1\t1\tchr1\t300\tDISP\t60\t.\tchr1\t1\t-\n\
             I1\t2\tchr1\t400\tDUP\t60\t3\t.\t.\t-\n\
             I1\t2\tchr1\t300\tDISP\t60\t.\tchr1\t1\t.\n\
             I1\t1\tchr1\t500\tDEL\t60\t.\t.\t.\t.\n",
        )
        .unwrap();
        let summary: Vec<_> = listed
            .iter()
            .map(|s| (s.class, s.anchor, s.copies, s.source, s.inverted, s.copy))
            .collect();
        assert_eq!(
            summary,
            [
                (Class::DispersedDuplication, 299, 1, Some((0, 0)), true, 0),
                (Class::TandemDuplication, 399, 3, None, true, 1),
                (Class::DispersedDuplication, 299, 1, Some((0, 0)), false, 1),
                (Class::Deletion, 499, 1, None, false, 0),
            ]
        );
        for (body, expected) in [
            (
                "I1\t1\tchr1\t300\tDISP\t60\t.\tchrX\t1\t+",
                "línea 2 de la lista de estructurales: la secuencia de origen «chrX»",
            ),
            (
                "I1\t1\tchr1\t300\tDISP\t60\t.\tchr1\t0\t+",
                "línea 2 de la lista de estructurales: posición de origen «0»",
            ),
            (
                "I1\t1\tchr1\t300\tDISP\t60\t2\tchr1\t1\t+",
                "copies solo se escribe en una duplicación en tándem",
            ),
            (
                "I1\t1\tchr1\t500\tDEL\t60\t.\tchr1\t1\t.",
                "línea 2 de la lista de estructurales: source_contig y source_position solo",
            ),
            (
                "I1\t1\tchr1\t500\tINV\t60\t.\t.\t.\t-",
                "línea 2 de la lista de estructurales: orientation solo se escribe",
            ),
            (
                "I1\t1\tchr1\t400\tDUP\t60\t.\t.\t.\tx",
                "orientación «x» inválida",
            ),
            (
                "I1\t1\tchr1\t300\tDISP\t60\t.\tchr1\t560\t+",
                "línea 2 de la lista de estructurales: el origen (chr1, desde la base 560, 60 pb) \
                 pasa del final",
            ),
            (
                "I1\t1\tchr1\t30\tDISP\t60\t.\tchr1\t1\t+",
                "el destino cae dentro del origen",
            ),
            (
                "I1\t1\tchr1\t300\tDISP\t60\t.\tchr1\t1",
                "se esperan 10 columnas",
            ),
            (
                "I1\t1\tchr1\t300\tDISP\t60\t.\t.\t.\t+",
                "línea 2 de la lista de estructurales: una duplicación dispersa (DISP) necesita \
                 source_contig y source_position",
            ),
            (
                "I1\t1\tchr1\t300\tDISP\t60\t.\tchr1\t.\t+",
                "una duplicación dispersa (DISP) necesita",
            ),
            (
                "I1\t1\tchr1\t300\tDISP\t60\t.\tchr1\t1\t+\nI1\t1\tchr1\t30\tDEL\t60\t.\t.\t.\t.",
                "línea 3 de la lista de estructurales: toca al estructural de la línea 2",
            ),
        ] {
            let error = parse(body).unwrap_err();
            assert!(error.contains(expected), "{body}: {error}");
        }
        // Una dispersa en la lista de 7 columnas de la entrega 6.
        let error = parse_list(
            &format!("{LIST_HEADER_E6}\nI1\t1\tchr1\t300\tDISP\t60\t.\n"),
            &reference,
            &individuals,
            2,
            seed,
        )
        .unwrap_err();
        assert!(
            error.contains(
                "línea 2 de la lista de estructurales: una duplicación dispersa (DISP) necesita"
            ),
            "{error}"
        );
    }

    /// **Lo sorteado esquiva también el origen de las dispersas de su
    /// copia**, no solo su ancla. Caso saturado: una dispersa de la lista en
    /// cada copia par, con un origen largo (1000..2500) lejos del ancla
    /// (5000), y dispersas sorteadas a tasa 6 en una secuencia de 6 kb. Nada
    /// toca a nada; y sin la lista alguna sorteada de una copia par sí cae en
    /// ese origen, así que el sorteo lo esquiva de verdad. Muere si la
    /// colocación anota de lo ya puesto solo la primera huella (el ancla),
    /// tanto de la lista como de lo que va sorteando (revisión de cierre de
    /// la 2.0.0).
    #[test]
    fn drawn_structurals_avoid_the_origins_of_the_dispersed_of_their_copy() {
        let bases: Vec<u8> = pseudo_bases(6_000, 51);
        let reference = reference_of(&bases);
        let individuals: Vec<String> = (0..40).map(|i| format!("I{i}")).collect();
        let seed = RootSeed::from_bytes([24; 32]);
        let mut dispersed = config(&[], 300);
        dispersed.classes.push((
            Class::DispersedDuplication,
            ClassConfig::new(6.0, 50, 300, 1),
        ));
        // Una dispersa de la lista en cada copia par, con un origen largo.
        let listed: Vec<Structural> = (0..80)
            .step_by(2)
            .map(|copy| Structural {
                class: Class::DispersedDuplication,
                seq: 0,
                anchor: 5_000,
                length: 1_500,
                copies: 1,
                inserted: Vec::new(),
                copy,
                inverted: false,
                source: Some((0, 1_000)),
            })
            .filter(|s| s.fits(&reference).is_ok())
            .collect();
        assert_eq!(listed.len(), 40);
        let (all, report) = draw(
            &dispersed,
            listed.clone(),
            &reference,
            seed,
            &individuals,
            2,
        )
        .unwrap();
        assert!(report.placed[4] > 300, "{:?}", report.placed);
        for structural in &all {
            assert!(
                !all.iter()
                    .any(|other| other != structural && other.touches(structural)),
                "{structural:?}"
            );
        }
        // Sin la lista, alguna sorteada de una copia par cae en ese origen.
        let (plain, _) = draw(&dispersed, Vec::new(), &reference, seed, &individuals, 2).unwrap();
        assert!(plain.iter().any(|s| listed.iter().any(|l| l.touches(s))));
    }
    /// **El sorteo de la dispersa y de la orientación** (F1-EST-07): cada
    /// dispersa sorteada cabe y no toca a otro de su copia; añadirla no
    /// cambia las demás clases (se sortea la última); la fracción de
    /// invertidas se acerca a la pedida, y con fracción 0 las duplicaciones
    /// salen como sin ella. Muere si la dispersa se sortea antes que las
    /// demás o si la orientación sale del flujo de la posición.
    #[test]
    fn dispersed_duplications_and_orientation_are_drawn_independently() {
        let bases: Vec<u8> = pseudo_bases(30_000, 51);
        let reference = reference_of(&bases);
        let individuals: Vec<String> = (0..150).map(|i| format!("I{i}")).collect();
        let seed = RootSeed::from_bytes([6; 32]);
        let others = config(
            &[
                (Class::Deletion, 0.5),
                (Class::TandemDuplication, 1.0),
                (Class::Inversion, 0.5),
            ],
            300,
        );
        let (alone, _) = draw(&others, Vec::new(), &reference, seed, &individuals, 2).unwrap();
        let mut with = others.clone();
        with.classes.push((
            Class::DispersedDuplication,
            ClassConfig::new(1.0, 50, 300, 1),
        ));
        let (together, report) =
            draw(&with, Vec::new(), &reference, seed, &individuals, 2).unwrap();
        let dispersed: Vec<&Structural> = together
            .iter()
            .filter(|s| s.class == Class::DispersedDuplication)
            .collect();
        assert_eq!(report.placed[4], dispersed.len() as u64);
        let mean = dispersed.len() as f64 / 300.0;
        assert!((mean - 1.0).abs() < 0.12, "{mean}");
        for structural in &dispersed {
            assert_eq!(structural.fits(&reference), Ok(()));
            assert!(
                !together
                    .iter()
                    .any(|other| other != *structural && other.touches(structural))
            );
        }
        let rest: Vec<&Structural> = together
            .iter()
            .filter(|s| s.class != Class::DispersedDuplication)
            .collect();
        assert_eq!(rest, alone.iter().collect::<Vec<_>>());
        // Orientación: con fracción 0,5, cerca de la mitad invertidas; con 0,
        // ninguna y las mismas posiciones que sin la clave.
        let mut half = others.clone();
        half.classes[1].1.inverted_fraction = 0.5;
        let (inverted, _) = draw(&half, Vec::new(), &reference, seed, &individuals, 2).unwrap();
        let duplications: Vec<&Structural> = inverted
            .iter()
            .filter(|s| s.class == Class::TandemDuplication)
            .collect();
        let fraction =
            duplications.iter().filter(|s| s.inverted).count() as f64 / duplications.len() as f64;
        assert!((fraction - 0.5).abs() < 0.07, "{fraction}");
        for structural in &duplications {
            assert_eq!(structural.fits(&reference), Ok(()));
        }
        // Invertir no mueve la duplicación: solo las que necesitan otro
        // intento para quedar normalizadas (y las siguientes de su copia)
        // cambian de sitio. Si la orientación gastara el azar de la
        // posición, casi ninguna quedaría donde estaba.
        let place = |s: &Structural| (s.copy, s.seq, s.anchor, s.length);
        let before: std::collections::BTreeSet<_> = alone
            .iter()
            .filter(|s| s.class == Class::TandemDuplication)
            .map(place)
            .collect();
        let kept = duplications
            .iter()
            .filter(|s| before.contains(&place(s)))
            .count() as f64;
        assert!(
            kept > 0.7 * before.len() as f64,
            "{kept} de {}",
            before.len()
        );
        let mut zero = others.clone();
        zero.classes[1].1.inverted_fraction = 0.0;
        let (same, _) = draw(&zero, Vec::new(), &reference, seed, &individuals, 2).unwrap();
        assert_eq!(same, alone);
    }

    /// **El flujo de la divergencia es propio de cada duplicación**
    /// (F1-EST-07): cambia con el individuo, la copia, la secuencia y el ancla
    /// de su destino, y solo con ellos. Muere si se olvida uno de los cuatro
    /// (dos duplicaciones de una copia saldrían con la misma divergencia).
    #[test]
    fn each_duplication_has_its_own_divergence_stream() {
        let seed = RootSeed::from_bytes([8; 32]);
        let word = |individual: &str, copy: usize, contig: &str, anchor: usize| {
            divergence_stream(seed, individual, copy, contig, anchor).next_word()
        };
        let base = word("I1", 0, "chr1", 100);
        assert_eq!(base, word("I1", 0, "chr1", 100));
        for other in [
            word("I2", 0, "chr1", 100),
            word("I1", 1, "chr1", 100),
            word("I1", 0, "chr2", 100),
            word("I1", 0, "chr1", 101),
        ] {
            assert_ne!(base, other);
        }
    }

    /// [`combined_starts`] como era hasta la entrega 19, con la lista de los
    /// `(copia, locus, sitio)` de todo lo fijado: el oráculo de
    /// [`combined_starts_walks_back_like_the_list_of_every_carrier`].
    fn combined_starts_with_the_list(
        matrix: &Matrix,
        reference: &Reference,
        spans: &mut [(usize, usize, usize)],
    ) {
        let mut carried: Vec<(u32, u32, u32)> = Vec::new();
        for (index, locus) in matrix.loci.iter().enumerate() {
            if let Draw::Fixed(row) = &locus.draw {
                for (copy, allele) in row.iter().enumerate() {
                    if allele > 0 {
                        carried.push((
                            copy as u32,
                            index as u32,
                            (locus.first + usize::from(allele) - 1) as u32,
                        ));
                    }
                }
            }
        }
        carried.sort_unstable();
        let mut allele: Vec<u8> = Vec::new();
        for copy in carried.chunk_by(|a, b| a.0 == b.0) {
            for j in 1..copy.len() {
                let last = &matrix.sites[copy[j].2 as usize];
                let bases = &reference.sequences[last.seq].bases;
                let mut start = aligned_start(last, reference);
                let mut i = j;
                while i > 0 {
                    let first = &matrix.sites[copy[i].2 as usize];
                    let previous = &matrix.sites[copy[i - 1].2 as usize];
                    if start >= first.pos || previous.seq != last.seq || previous.end() < start {
                        break;
                    }
                    i -= 1;
                    let (low, high) = (previous.pos, last.end());
                    allele.clear();
                    let mut cursor = low;
                    for &(_, _, site) in &copy[i..=j] {
                        let (from, to, new) = matrix.sites[site as usize].edit();
                        allele.extend_from_slice(&bases[cursor..from]);
                        allele.extend_from_slice(new);
                        cursor = to;
                    }
                    allele.extend_from_slice(&bases[cursor..high]);
                    if allele == bases[low..high] {
                        break;
                    }
                    start =
                        normalize(bases, low, vec![bases[low..high].to_vec(), allele.clone()]).0;
                    for &(_, locus, _) in &copy[i..=j] {
                        let span = &mut spans[locus as usize];
                        span.1 = span.1.min(start);
                    }
                }
            }
        }
    }

    /// **La búsqueda hacia atrás da los mismos tramos que la lista de todos
    /// los portadores** (V2-ESC-04): sobre referencias de dos secuencias con
    /// tiradas y repeticiones, cada copia lleva SNP en el borde de una
    /// tirada y *indels* desplazados a la derecha (sin normalizar, como los
    /// admite la forma 2), que se combinan con los de delante, y los tramos
    /// de [`locus_spans`] coinciden con los del cálculo de antes. Cuenta
    /// además los casos en que la combinación lleva algún tramo más a la
    /// izquierda que el de sus sitios solos, para que la búsqueda no pase
    /// sin ejercitar nada, y los que cruzan de secuencia. Muere si la
    /// búsqueda no comprueba que el cambio de delante llega a la tanda, si
    /// se para en el primer locus que la copia no lleva o si salta de
    /// secuencia.
    #[test]
    fn combined_starts_walks_back_like_the_list_of_every_carrier() {
        use crate::reference::Sequence;
        use crate::supplied::{FixedAllele, Origin, build_fixed};
        let seed = RootSeed::from_bytes([19; 32]);
        let (mut cases, mut moved) = (0, 0);
        for case in 0..3000_u64 {
            let mut rng = seed.stream("combined-starts", &[&case.to_string()]);
            let sequence = |rng: &mut LocalRng| {
                let mut bases = Vec::new();
                while bases.len() < 30 {
                    let first = b"ACGT"[uniform_below(rng, 4) as usize];
                    match uniform_below(rng, 3) {
                        0 => bases.extend(std::iter::repeat_n(
                            first,
                            2 + uniform_below(rng, 5) as usize,
                        )),
                        1 => {
                            let second = if first == b'A' { b'C' } else { b'A' };
                            for _ in 0..2 + uniform_below(rng, 3) {
                                bases.extend_from_slice(&[first, second]);
                            }
                        }
                        _ => bases.push(first),
                    }
                }
                bases
            };
            let reference = Reference {
                sequences: vec![
                    Sequence {
                        id: "chr1".to_owned(),
                        bases: sequence(&mut rng),
                    },
                    Sequence {
                        id: "chr2".to_owned(),
                        bases: sequence(&mut rng),
                    },
                ],
            };
            let individuals = 2 + uniform_below(&mut rng, 3) as usize;
            let names: Vec<String> = (0..individuals).map(|i| format!("S{i}")).collect();
            let mut alleles = Vec::new();
            for copy in 0..individuals * 2 {
                for _ in 0..uniform_below(&mut rng, 6) {
                    let seq = uniform_below(&mut rng, 2) as usize;
                    let bases = &reference.sequences[seq].bases;
                    let n = bases.len();
                    let p = uniform_below(&mut rng, (n - 4) as u64) as usize;
                    let (reference_allele, alternate) = match uniform_below(&mut rng, 3) {
                        // SNP con la base de un vecino: alarga o une tiradas.
                        0 => {
                            let alt = if uniform_below(&mut rng, 2) == 0 {
                                bases[p + 1]
                            } else {
                                b"ACGT"[uniform_below(&mut rng, 4) as usize]
                            };
                            if alt == bases[p] {
                                continue;
                            }
                            (vec![bases[p]], vec![alt])
                        }
                        // Deleción de 1 o 2 bases tras el ancla `p`.
                        1 => {
                            let k = 1 + uniform_below(&mut rng, 2) as usize;
                            (bases[p..=p + k].to_vec(), vec![bases[p]])
                        }
                        // Inserción que repite la base siguiente.
                        _ => (vec![bases[p]], vec![bases[p], bases[p + 1]]),
                    };
                    alleles.push(FixedAllele {
                        site: Site {
                            seq,
                            pos: p,
                            reference: reference_allele,
                            alternate,
                            frequencies: Vec::new(),
                        },
                        carriers: vec![copy as u32],
                        origin: Origin {
                            source: 0,
                            line: alleles.len() + 1,
                        },
                    });
                }
            }
            let sources = ["genotipos".to_owned()];
            let Ok((matrix, _)) = build_fixed(alleles, &reference, &names, 2, &sources) else {
                continue;
            };
            cases += 1;
            let spans = locus_spans(&matrix, &reference);
            let mut expected: Vec<(usize, usize, usize)> = matrix
                .spans()
                .into_iter()
                .zip(&matrix.loci)
                .map(|((seq, start, end), locus)| {
                    let leftmost = matrix.sites[locus.first..locus.last]
                        .iter()
                        .map(|site| aligned_start(site, &reference))
                        .min()
                        .unwrap_or(start);
                    (seq, start.min(leftmost), end)
                })
                .collect();
            let alone = expected.clone();
            combined_starts_with_the_list(&matrix, &reference, &mut expected);
            assert_eq!(spans, expected, "case {case}");
            if expected != alone {
                moved += 1;
            }
        }
        assert!(cases > 1500, "{cases} accepted cases");
        assert!(moved > 50, "{moved} cases where a combination moved a span");
    }
}
