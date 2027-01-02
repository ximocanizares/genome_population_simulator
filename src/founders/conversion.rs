//! **La conversión de los alelos de los fundadores** (versión 2, entrega 22,
//! sección 8.1 de la especificación): de los alelos derivados de msprime a
//! SNP, *indels* y estructurales, y lo que se hace cuando no caben.
//!
//! 1. **Sorteo** ([`Conversion::draw_site`]). msprime simula con la tasa
//!    total (V2-MUT-01) y cada alelo derivado, por su cuenta (V2-CON-02), es
//!    un *indel* con probabilidad `indel_rate / total`, un estructural con
//!    `structural_rate / total` y un SNP en el resto: una palabra por alelo,
//!    en el orden de msprime, de un flujo propio por secuencia
//!    ([`CONVERSION_SCOPE`]), gaste o no el sitio, de modo que la clase de un
//!    alelo no depende de lo suministrado ni de lo que se descarte. La forma
//!    sale de otro flujo, propio de cada alelo (su secuencia, su posición y su
//!    número): [`INDEL_SCOPE`] y [`STRUCTURAL_SCOPE`].
//!    - Un *indel* (V2-CON-03) toma la forma de `[snvs]` y se genera ya
//!      normalizado, con las reglas de los generados (F1-SNV-03): su ancla es
//!      la base del sitio; no puede ser la última de la secuencia; la
//!      deleción solo tiene las longitudes que dejan una base detrás, no
//!      borran una N y la dejan alineada a la izquierda, y si no queda
//!      ninguna es una inserción; la inserción, con su última base distinta
//!      del ancla. **Las reglas de los tractos** (V2-CON-03, entrega 23): el
//!      ancla nunca cae en un tracto ni en su base de anclaje, porque ahí la
//!      tasa de msprime es 0 (V2-SSR-03), y la deleción solo tiene las
//!      longitudes que se quedan antes de la base de anclaje del tracto
//!      siguiente; si no queda ninguna, es una inserción, como en la
//!      versión 1. Los estructurales no se cortan: como los de la versión 1,
//!      el que alcanza un tracto anula el microsatélite de sus copias
//!      (F1-EST-06).
//!    - Un estructural (V2-CON-05) es una inserción con probabilidad
//!      `insertion_fraction` y si no una deleción, de longitud uniforme entre
//!      `min_length` y `max_length`; la deleción, entre las longitudes que
//!      dejan una base detrás y la dejan alineada a la izquierda (el ancla y
//!      la última base borrada distintas, F1-EST-06); la inserción, con el
//!      contenido de la versión 1 (composición de la referencia, la última
//!      base distinta del ancla) y una base detrás de su ancla.
//!    - Dos alelos de un sitio que saldrían iguales (V2-CON-02): el segundo
//!      vuelve a sortear su forma entre las que no repiten la del primero
//!      (la longitud de una deleción se sortea entre las no usadas; la
//!      inserción se vuelve a sortear hasta [`MAX_REDRAWS`] veces). Se aplica
//!      también a los estructurales, por lo mismo: dos alelos de msprime
//!      nunca se funden en uno. Una inserción estructural, además, ha de
//!      medir distinto que las del sitio: si es simbólica, su registro no
//!      lleva el contenido y dos de la misma longitud se fundirían.
//!    - Lo que no cabe se queda como SNP y se cuenta por motivo
//!      ([`Reason`]): un *indel* en la última base de la secuencia, o sin
//!      ninguna forma distinta de las de su sitio, es
//!      [`Reason::IndelNoAnchor`]; un estructural sin longitud posible, es
//!      [`Reason::StructuralRules`].
//! 2. **Resolución** de cada secuencia ([`resolve`]), sobre los alelos que
//!    pasaron los descartes de V2-MUT-03 y con las copias portadoras de
//!    después de la autofecundación, en un bucle que se repite mientras algo
//!    cambie:
//!    1. un sitio con más alelos de tipo SNP que bases (tres) se descarta
//!       (V2-MUT-03), contando los que se volvieron SNP;
//!    2. **la deleción manda** (V2-CON-06): las copias que llevan una
//!       deleción (pequeña o estructural) pierden todo alelo de otro sitio de
//!       los fundadores que caiga en las bases que borra; si ese alelo es a su
//!       vez una deleción **pequeña** y la primera también, las copias que
//!       llevan las dos llevan su unión, una deleción nueva desde el ancla de
//!       la primera hasta el final de la que más alcanza. Con un estructural
//!       de por medio, la unión no puede escribirse en el registro compartido
//!       del estructural (V2-CON-04) y manda la que borra el sitio de la
//!       otra; ver el informe de la entrega 22;
//!    3. un estructural que toca, en alguna de sus copias, a un estructural
//!       ya aceptado de esa copia (de los fundadores o de la lista de
//!       `[structural]`) se queda como SNP ([`Reason::StructuralRules`],
//!       V2-CON-07);
//!    4. un tramo de alelos pequeños que se tocan (el locus que reunirá
//!       [`crate::supplied::FixedBuilder`]) con más de 255 alternativos
//!       distintos deshace todas sus conversiones a *indel*
//!       ([`Reason::TooManyAlternatives`], V2-CON-07).
//!
//!    Cada vuelta solo puede volver SNP alelos o descartar sitios, así que el
//!    bucle termina. Al acabar, ninguna copia lleva dos alelos cuyos `REF` se
//!    solapan, de modo que la reunión de los loci nunca rechaza nada
//!    (V2-MUT-06, nunca se aborta por lo generado).
//!
//! Las bases de los alelos de tipo SNP de un sitio son las que se sortearon
//! para él (como mucho tres, V2-MUT-02), repartidas primero entre los SNP de
//! origen y después entre los que se volvieron SNP, cada grupo en el orden de
//! msprime. Sin conversiones, cada alelo recibe la base de su número, como en
//! la entrega 19.

use std::collections::BTreeMap;

use crate::config::FoundersStructural;
use crate::matrix::{LOCUS_ALTERNATE_LIMIT, Site};
use crate::reference::Reference;
use crate::rng::{LocalRng, RootSeed, bernoulli, categorical, open_unit, uniform_below};
use crate::structural::{Class, Shared, Structural, composition, insertion_content};
use crate::supplied::{FixedAllele, Origin};

/// Ámbito del sorteo de la clase de cada alelo derivado (V2-CON-01,
/// V2-LOT-02), con el identificador de la secuencia como componente: una
/// palabra por alelo derivado de cada sitio de msprime, en su orden.
pub const CONVERSION_SCOPE: &str = "founders_conversion";
/// Ámbito de la forma de un alelo convertido en *indel* (V2-CON-03), con la
/// secuencia, la posición (base 1) y el número del alelo como componentes.
pub const INDEL_SCOPE: &str = "founders_indel";
/// Ámbito de la forma de un alelo convertido en estructural (V2-CON-05), con
/// los mismos componentes que [`INDEL_SCOPE`].
pub const STRUCTURAL_SCOPE: &str = "founders_structural";
/// Intentos de sortear una inserción distinta de las de su sitio antes de
/// dejar el alelo como SNP. Solo se agotan con formas casi únicas (por
/// ejemplo, `max_indel_length = 1` y más de tres inserciones en un sitio).
pub const MAX_REDRAWS: usize = 1000;
/// Más alelos de tipo SNP que bases distintas de la de referencia.
const MAX_SNPS: usize = 3;
/// Con un tramo de hasta tantos alelos, cada copia lleva uno de como mucho
/// 2⁸ − 1 = 255 subconjuntos no vacíos: no hace falta contar los
/// alternativos.
const SMALL_CLUSTER: usize = 8;

/// La forma de un alelo derivado.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Form {
    Snp,
    /// `REF` y `ALT` con el ancla, normalizados.
    Indel {
        reference: Vec<u8>,
        alternate: Vec<u8>,
    },
    /// Una deleción o una inserción de 50 pb o más; `length`, la del cuerpo
    /// o la de lo insertado.
    Structural {
        class: Class,
        length: usize,
        inserted: Vec<u8>,
    },
}

/// Por qué un alelo convertido se quedó como SNP (V2-CON-07).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reason {
    /// Un estructural que no cumple las reglas de la versión 1: sin
    /// longitud que deje una base detrás y alineada, o tocando a otro
    /// estructural de una de sus copias.
    StructuralRules,
    /// Un *indel* sin ancla posible: en la última base de la secuencia, o
    /// sin ninguna forma distinta de las de los otros alelos de su sitio.
    IndelNoAnchor,
    /// Su tramo pasaría de 255 alternativos.
    TooManyAlternatives,
}

/// Un alelo derivado sorteado: su forma y, si se quedó como SNP, por qué.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Drawn {
    pub form: Form,
    pub reverted: Option<Reason>,
}

impl Drawn {
    const SNP: Self = Self {
        form: Form::Snp,
        reverted: None,
    };

    /// Si es de tipo SNP: de origen o vuelto SNP.
    #[must_use]
    pub fn is_snp(&self) -> bool {
        self.reverted.is_some() || self.form == Form::Snp
    }

    /// El final (exclusivo) de lo que ocupa en la referencia a partir de su
    /// posición `pos` (V2-MUT-05): el `REF` de un SNP o de un *indel* con su
    /// ancla, y la huella entera de un estructural (del ancla a la última
    /// base borrada).
    #[must_use]
    pub fn extent_end(&self, pos: usize) -> usize {
        if self.is_snp() {
            return pos + 1;
        }
        match &self.form {
            Form::Snp => pos + 1,
            Form::Indel { reference, .. } => pos + reference.len(),
            Form::Structural { class, length, .. } => match class {
                Class::Deletion => pos + length + 1,
                _ => pos + 1,
            },
        }
    }
}

/// Lo convertido de una secuencia o del total, para `scenario.json`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    /// Alelos escritos como *indel* (los que lleva alguna copia, solos o
    /// dentro de la unión de dos deleciones).
    pub indels: u64,
    /// Alelos escritos como estructural.
    pub structurals: u64,
    /// Alelos convertidos que se quedaron como SNP, por motivo.
    pub structural_rules: u64,
    pub indel_no_anchor: u64,
    pub too_many_alternatives: u64,
}

impl Counts {
    pub fn add(&mut self, other: Self) {
        self.indels += other.indels;
        self.structurals += other.structurals;
        self.structural_rules += other.structural_rules;
        self.indel_no_anchor += other.indel_no_anchor;
        self.too_many_alternatives += other.too_many_alternatives;
    }
}

/// Las tasas y las formas de la conversión; solo existe si alguna de las
/// tasas de *indels* o estructurales es positiva.
#[derive(Clone, Debug)]
pub struct Conversion {
    /// Probabilidad de que un alelo sea un *indel*: `indel_rate / total`.
    indel: f64,
    /// Probabilidad de que sea un estructural: `structural_rate / total`.
    structural: f64,
    /// La fracción de inserciones de los *indels*, de `[snvs]`.
    indel_insertion_fraction: f64,
    /// Los pesos de la longitud de los *indels* (geométrica truncada de
    /// `[snvs]`).
    geometric: Vec<f64>,
    shape: FoundersStructural,
    /// La composición de la referencia, para lo insertado por un
    /// estructural.
    composition: [f64; 4],
}

impl Conversion {
    /// La conversión con las tasas de los fundadores, `None` si las de
    /// *indels* y estructurales son 0. `insertion_fraction`,
    /// `length_geometric_p` y `max_indel_length` son los de `[snvs]`.
    #[must_use]
    pub fn new(
        rates: (f64, f64, f64),
        indel_shape: (f64, f64, usize),
        shape: FoundersStructural,
        reference: &Reference,
    ) -> Option<Self> {
        let (snp, indel, structural) = rates;
        if indel <= 0.0 && structural <= 0.0 {
            return None;
        }
        let total = snp + indel + structural;
        let (insertion_fraction, p, max_length) = indel_shape;
        Some(Self {
            indel: indel / total,
            structural: structural / total,
            indel_insertion_fraction: insertion_fraction,
            geometric: crate::matrix::truncated_geometric_weights(p, max_length),
            shape,
            composition: composition(reference),
        })
    }

    /// Sortea la clase y la forma de los `derived` alelos del sitio de la
    /// base `pos` (base 0) de la secuencia `id` de bases `bases`: una palabra
    /// de `words` por alelo, y la forma de los convertidos de su propio flujo.
    /// `limit` es la primera base, después de `pos`, que una deleción
    /// pequeña no puede borrar: la de anclaje del tracto siguiente
    /// (V2-CON-03), o `usize::MAX` si no hay.
    #[allow(clippy::too_many_arguments)]
    #[must_use]
    pub fn draw_site(
        &self,
        seed: RootSeed,
        id: &str,
        bases: &[u8],
        pos: usize,
        limit: usize,
        derived: u32,
        words: &mut LocalRng,
    ) -> Vec<Drawn> {
        let mut drawn: Vec<Drawn> = Vec::with_capacity(derived as usize);
        let position = (pos + 1).to_string();
        for number in 1..=derived {
            let u = open_unit(words);
            let allele = if u < self.indel {
                let mut rng = seed.stream(INDEL_SCOPE, &[id, &position, &number.to_string()]);
                match self.indel_form(bases, pos, limit, &drawn, &mut rng) {
                    Some((reference, alternate)) => Drawn {
                        form: Form::Indel {
                            reference,
                            alternate,
                        },
                        reverted: None,
                    },
                    None => Drawn {
                        form: Form::Indel {
                            reference: Vec::new(),
                            alternate: Vec::new(),
                        },
                        reverted: Some(Reason::IndelNoAnchor),
                    },
                }
            } else if u < self.indel + self.structural {
                let mut rng = seed.stream(STRUCTURAL_SCOPE, &[id, &position, &number.to_string()]);
                match self.structural_form(bases, pos, &drawn, &mut rng) {
                    Some((class, length, inserted)) => Drawn {
                        form: Form::Structural {
                            class,
                            length,
                            inserted,
                        },
                        reverted: None,
                    },
                    None => Drawn {
                        form: Form::Structural {
                            class: Class::Deletion,
                            length: 0,
                            inserted: Vec::new(),
                        },
                        reverted: Some(Reason::StructuralRules),
                    },
                }
            } else {
                Drawn::SNP
            };
            drawn.push(allele);
        }
        drawn
    }

    /// La forma de un *indel* anclado en `anchor` (F1-SNV-03), distinta de
    /// las de los *indels* ya sorteados del sitio (`previous`); `None` si no
    /// cabe ninguna. Una deleción no borra `limit` ni lo que sigue.
    fn indel_form(
        &self,
        bases: &[u8],
        anchor: usize,
        limit: usize,
        previous: &[Drawn],
        rng: &mut LocalRng,
    ) -> Option<(Vec<u8>, Vec<u8>)> {
        if anchor + 1 >= bases.len() {
            return None;
        }
        let taken: Vec<(&[u8], &[u8])> = previous
            .iter()
            .filter(|d| d.reverted.is_none())
            .filter_map(|d| match &d.form {
                Form::Indel {
                    reference,
                    alternate,
                } => Some((reference.as_slice(), alternate.as_slice())),
                _ => None,
            })
            .collect();
        let anchor_base = bases[anchor];
        let mut deletion_weights = vec![0.0; self.geometric.len()];
        for (index, weight) in self.geometric.iter().enumerate() {
            let last = anchor + index + 1;
            // Sin base detrás, sobre una N o sobre el ancla del tracto
            // siguiente, toda longitud mayor tampoco.
            if last + 1 >= bases.len() || !is_acgt(bases[last]) || last >= limit {
                break;
            }
            let used = taken.iter().any(|(r, _)| r.len() == index + 2);
            if bases[last] != anchor_base && !used {
                deletion_weights[index] = *weight;
            }
        }
        let insertion = !deletion_weights.iter().any(|weight| *weight > 0.0)
            || categorical(
                rng,
                &[
                    1.0 - self.indel_insertion_fraction,
                    self.indel_insertion_fraction,
                ],
            ) == 1;
        if !insertion {
            let length = categorical(rng, &deletion_weights) + 1;
            return Some((bases[anchor..=anchor + length].to_vec(), vec![anchor_base]));
        }
        let others: Vec<u8> = b"ACGT"
            .iter()
            .copied()
            .filter(|b| *b != anchor_base)
            .collect();
        for _ in 0..MAX_REDRAWS {
            let length = categorical(rng, &self.geometric) + 1;
            let mut alternate = vec![anchor_base];
            for _ in 1..length {
                alternate.push(b"ACGT"[uniform_below(rng, 4) as usize]);
            }
            alternate.push(others[uniform_below(rng, 3) as usize]);
            if !taken
                .iter()
                .any(|(r, a)| r.len() == 1 && *a == alternate.as_slice())
            {
                return Some((vec![anchor_base], alternate));
            }
        }
        None
    }

    /// La forma de un estructural anclado en `anchor` (V2-CON-05), distinta
    /// de las de los estructurales ya sorteados del sitio; `None` si no cabe.
    fn structural_form(
        &self,
        bases: &[u8],
        anchor: usize,
        previous: &[Drawn],
        rng: &mut LocalRng,
    ) -> Option<(Class, usize, Vec<u8>)> {
        let taken: Vec<(Class, usize, &[u8])> = previous
            .iter()
            .filter(|d| d.reverted.is_none())
            .filter_map(|d| match &d.form {
                Form::Structural {
                    class,
                    length,
                    inserted,
                } => Some((*class, *length, inserted.as_slice())),
                _ => None,
            })
            .collect();
        let (min, max) = (self.shape.min_length, self.shape.max_length);
        if bernoulli(rng, self.shape.insertion_fraction) {
            // Lo insertado va entre el ancla y la base siguiente.
            if anchor + 1 >= bases.len() {
                return None;
            }
            for _ in 0..MAX_REDRAWS {
                let length = min + uniform_below(rng, (max - min + 1) as u64) as usize;
                let inserted = insertion_content(rng, &self.composition, length, bases[anchor]);
                // De otra longitud que las inserciones del sitio, no solo de
                // otro contenido: una simbólica (de más de 1000 pb) no
                // escribe su contenido, y dos de la misma ancla y la misma
                // longitud se fundirían en un registro.
                if !taken
                    .iter()
                    .any(|(class, other, _)| *class == Class::Insertion && *other == length)
                {
                    return Some((Class::Insertion, length, inserted));
                }
            }
            return None;
        }
        // La última base borrada, `anchor + length`, deja otra detrás y es
        // distinta del ancla (alineada a la izquierda, F1-EST-06).
        let valid = |length: usize| {
            anchor + length + 1 < bases.len()
                && bases[anchor + length] != bases[anchor]
                && !taken
                    .iter()
                    .any(|(class, other, _)| *class == Class::Deletion && *other == length)
        };
        let count = (min..=max).filter(|&length| valid(length)).count();
        if count == 0 {
            return None;
        }
        let chosen = uniform_below(rng, count as u64) as usize;
        let length = (min..=max)
            .filter(|&length| valid(length))
            .nth(chosen)
            .expect("chosen < count");
        Some((Class::Deletion, length, Vec::new()))
    }
}

fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// Un sitio de los fundadores que pasó los descartes de V2-MUT-03, listo
/// para resolver: su posición (base 0), su base de referencia, las bases
/// sorteadas para sus alelos de tipo SNP y sus alelos en el orden de msprime,
/// con sus copias portadoras tras la autofecundación (pueden quedar vacías).
#[derive(Clone, Debug)]
pub struct Pending {
    pub pos: usize,
    pub reference_base: u8,
    pub bases: Vec<u8>,
    pub alleles: Vec<(Drawn, Vec<u32>)>,
}

/// Lo que deja la resolución de una secuencia.
#[derive(Debug, Default)]
pub struct Resolved {
    /// Los alelos pequeños, para el camino de la forma 2.
    pub small: Vec<FixedAllele>,
    /// Los estructurales, cada uno con sus copias portadoras (V2-CON-04).
    pub structurals: Vec<Shared>,
    pub counts: Counts,
    /// Sitios descartados durante la resolución por quedarse con más de tres
    /// alelos de tipo SNP (V2-MUT-03).
    pub discarded_sites: u64,
    /// Sitios que las deleciones de los fundadores dejaron sin ninguna copia
    /// portadora (V2-CON-06): no se escriben (`deletion_lost`, V2-SAL-01).
    /// Un sitio cuya deleción solo se ve dentro de una unión sí se escribe.
    pub deletion_lost: u64,
}

/// Una deleción en curso en la resolución: borra las bases `anchor + 1 ..
/// end` en las copias `carriers`.
#[derive(Clone, Debug)]
struct Group {
    anchor: usize,
    end: usize,
    carriers: Vec<u32>,
    owner: Owner,
}

#[derive(Clone, Debug)]
enum Owner {
    /// La deleción pequeña de un alelo (índice plano), con los alelos que
    /// se ven en ella (ella misma; en una unión, también las deleciones que
    /// la alargan).
    Small { allele: usize, members: Vec<usize> },
    /// La unión de varias deleciones pequeñas en unas copias.
    Union { members: Vec<usize> },
    /// Un estructural (deleción): solo quita alelos, nunca se une.
    Structural,
}

impl Owner {
    fn members(&self) -> &[usize] {
        match self {
            Self::Small { members, .. } | Self::Union { members } => members,
            Self::Structural => &[],
        }
    }
}

/// Una unión de deleciones pequeñas: borra `anchor + 1 .. end` en `carriers`.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Union {
    anchor: usize,
    end: usize,
    carriers: Vec<u32>,
}

/// La intersección de dos listas ordenadas.
fn intersect(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (mut i, mut j, mut out) = (0, 0, Vec::new());
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                out.push(a[i]);
                i += 1;
                j += 1;
            }
        }
    }
    out
}

/// `a` sin los elementos de `b` (las dos ordenadas).
fn subtract(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut j = 0;
    let mut out = Vec::with_capacity(a.len());
    for &x in a {
        while j < b.len() && b[j] < x {
            j += 1;
        }
        if j >= b.len() || b[j] != x {
            out.push(x);
        }
    }
    out
}

/// La unión de dos listas ordenadas.
fn merge(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out: Vec<u32> = a.iter().chain(b).copied().collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Lo que dejan las reglas de las deleciones en una vuelta de la
/// resolución: las copias de cada alelo cuando cambian (índice plano;
/// `None`, las de siempre), las uniones y qué alelos están escritos dentro
/// de una deleción que lleva alguien.
struct Deletions {
    carriers: Vec<Option<Vec<u32>>>,
    unions: Vec<Union>,
    in_written_group: Vec<bool>,
}

/// **La deleción manda** (V2-CON-06) sobre los alelos efectivos de los
/// sitios no descartados de `pending` (`offsets[s]`, el índice plano del
/// primer alelo del sitio `s`), en orden de posición.
fn deletions(pending: &[Pending], discarded: &[bool], offsets: &[usize]) -> Deletions {
    let total = *offsets.last().expect("one offset per site and one more");
    let mut carriers: Vec<Option<Vec<u32>>> = vec![None; total];
    let mut in_written_group = vec![false; total];
    let mut unions: Vec<Union> = Vec::new();
    let mut active: Vec<Group> = Vec::new();
    let finish = |group: Group,
                  carriers: &mut Vec<Option<Vec<u32>>>,
                  in_written_group: &mut Vec<bool>,
                  unions: &mut Vec<Union>| {
        if !group.carriers.is_empty() {
            for &member in group.owner.members() {
                in_written_group[member] = true;
            }
        }
        match group.owner {
            Owner::Small { allele, .. } => carriers[allele] = Some(group.carriers),
            Owner::Union { .. } if !group.carriers.is_empty() => unions.push(Union {
                anchor: group.anchor,
                end: group.end,
                carriers: group.carriers,
            }),
            Owner::Union { .. } | Owner::Structural => {}
        }
    };
    for (s, site) in pending.iter().enumerate() {
        if discarded[s] {
            continue;
        }
        let p = site.pos;
        let mut index = 0;
        while index < active.len() {
            if active[index].end <= p {
                let group = active.remove(index);
                finish(group, &mut carriers, &mut in_written_group, &mut unions);
            } else {
                index += 1;
            }
        }
        for (j, (drawn, original)) in site.alleles.iter().enumerate() {
            let flat = offsets[s] + j;
            if original.is_empty() {
                continue;
            }
            let small_end = match (&drawn.form, drawn.reverted) {
                (Form::Indel { reference, .. }, None) if reference.len() > 1 => {
                    Some(p + reference.len())
                }
                _ => None,
            };
            let mut own: Option<Vec<u32>> = None;
            let groups = active.len();
            for g in 0..groups {
                if !(active[g].anchor < p && p < active[g].end) {
                    continue;
                }
                let current = own.as_deref().unwrap_or(original);
                let both = intersect(current, &active[g].carriers);
                if both.is_empty() {
                    continue;
                }
                own = Some(subtract(current, &both));
                let Some(end) = small_end else { continue };
                if matches!(active[g].owner, Owner::Structural) {
                    continue;
                }
                if end <= active[g].end {
                    // Contenida en la deleción de esas copias: ya la llevan,
                    // y no se ve (no cuenta como convertida por esas copias).
                    continue;
                }
                let anchor = active[g].anchor;
                let mut members = active[g].owner.members().to_vec();
                members.push(flat);
                active[g].carriers = subtract(&active[g].carriers, &both);
                if let Some(existing) = active.iter_mut().find(|other| {
                    matches!(other.owner, Owner::Union { .. })
                        && other.anchor == anchor
                        && other.end == end
                }) {
                    existing.carriers = merge(&existing.carriers, &both);
                    if let Owner::Union { members: theirs } = &mut existing.owner {
                        theirs.extend(members);
                        theirs.sort_unstable();
                        theirs.dedup();
                    }
                } else {
                    active.push(Group {
                        anchor,
                        end,
                        carriers: both,
                        owner: Owner::Union { members },
                    });
                }
            }
            let structural_end = match (&drawn.form, drawn.reverted) {
                (
                    Form::Structural {
                        class: Class::Deletion,
                        length,
                        ..
                    },
                    None,
                ) => Some(p + length + 1),
                _ => None,
            };
            if small_end.is_none() && structural_end.is_none() {
                if let Some(own) = own {
                    carriers[flat] = Some(own);
                }
                continue;
            }
            let remaining: Vec<u32> = own.clone().unwrap_or_else(|| original.clone());
            if let Some(own) = own {
                carriers[flat] = Some(own);
            }
            if remaining.is_empty() {
                continue;
            }
            if let Some(end) = small_end {
                active.push(Group {
                    anchor: p,
                    end,
                    carriers: remaining,
                    owner: Owner::Small {
                        allele: flat,
                        members: vec![flat],
                    },
                });
            } else if let Some(end) = structural_end {
                active.push(Group {
                    anchor: p,
                    end,
                    carriers: remaining,
                    owner: Owner::Structural,
                });
            }
        }
    }
    for group in active {
        finish(group, &mut carriers, &mut in_written_group, &mut unions);
    }
    unions.sort_by_key(|a| (a.anchor, a.end));
    Deletions {
        carriers,
        unions,
        in_written_group,
    }
}

/// Un alelo pequeño efectivo para contar alternativos: dónde empieza y
/// acaba su `REF`, su cambio sin las bases comunes (como [`Site::edit`]) y
/// sus copias.
struct Item<'a> {
    pos: usize,
    end: usize,
    edit: (usize, usize, &'a [u8]),
    carriers: &'a [u32],
}

/// El cambio de `REF`/`ALT` en `pos` sin sus bases comunes, como
/// [`Site::edit`].
fn edit_of<'a>(pos: usize, reference: &[u8], alternate: &'a [u8]) -> (usize, usize, &'a [u8]) {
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
        pos + prefix,
        pos + reference.len() - suffix,
        &alternate[prefix..alternate.len() - suffix],
    )
}

/// Los tramos `[inicio, fin)` de alelos pequeños que se tocan (como los
/// reúne [`crate::supplied::FixedBuilder`]: cada alelo entra en el tramo si
/// empieza antes de que acabe) con más de 255 alternativos distintos, como
/// los cuenta la reunión: el alelo de cada copia es el tramo de la
/// referencia con todos sus cambios aplicados, y el de referencia no cuenta.
fn overflowing(items: &mut [Item<'_>], bases: &[u8]) -> Vec<(usize, usize)> {
    items.sort_by_key(|item| (item.pos, item.end));
    let mut out = Vec::new();
    let mut start = 0;
    while start < items.len() {
        let span_start = items[start].pos;
        let mut span_end = items[start].end;
        let mut stop = start + 1;
        while stop < items.len() && items[stop].pos < span_end {
            span_end = span_end.max(items[stop].end);
            stop += 1;
        }
        let cluster = &items[start..stop];
        start = stop;
        if cluster.len() <= SMALL_CLUSTER {
            continue;
        }
        let mut carried: Vec<(u32, usize)> = cluster
            .iter()
            .enumerate()
            .flat_map(|(index, item)| item.carriers.iter().map(move |copy| (*copy, index)))
            .collect();
        carried.sort_unstable();
        let reference_span = &bases[span_start..span_end];
        let mut distinct: BTreeMap<Vec<u8>, ()> = BTreeMap::new();
        let mut index = 0;
        while index < carried.len() {
            let copy = carried[index].0;
            let mut edits = Vec::new();
            while index < carried.len() && carried[index].0 == copy {
                edits.push(cluster[carried[index].1].edit);
                index += 1;
            }
            edits.sort_by_key(|(start, end, _)| (*start, *end));
            let mut allele = Vec::with_capacity(reference_span.len() + 8);
            let mut cursor = span_start;
            for (start, end, new) in edits {
                allele.extend_from_slice(&bases[cursor..start]);
                allele.extend_from_slice(new);
                cursor = end;
            }
            allele.extend_from_slice(&bases[cursor..span_end]);
            if allele != reference_span {
                distinct.insert(allele, ());
            }
        }
        if distinct.len() > LOCUS_ALTERNATE_LIMIT {
            out.push((span_start, span_end));
        }
    }
    out
}

/// Qué base sorteada lleva cada alelo de tipo SNP del sitio (índice en
/// `site.bases`): primero los SNP de origen, después los vueltos SNP, cada
/// grupo en el orden de msprime. `None` en los demás.
fn snp_bases(site: &Pending) -> Vec<Option<usize>> {
    let mut rank = 0;
    let mut out = vec![None; site.alleles.len()];
    for pass in [true, false] {
        for (j, (drawn, _)) in site.alleles.iter().enumerate() {
            if drawn.is_snp() && (drawn.form == Form::Snp) == pass {
                out[j] = Some(rank);
                rank += 1;
            }
        }
    }
    out
}

/// Si dos huellas `[primera, última]` comparten bases.
fn overlap(a: (usize, usize), b: (usize, usize)) -> bool {
    a.0 <= b.1 && b.0 <= a.1
}

/// **Resuelve una secuencia** (`seq`, de bases `bases`): las reglas del
/// paso 2 de la cabecera, hasta que nada cambie, y lo que se escribe.
/// `listed` son los estructurales de la lista de `[structural]` (de todas
/// las secuencias), que mandan sobre los de los fundadores.
pub fn resolve(
    seq: usize,
    bases: &[u8],
    mut pending: Vec<Pending>,
    listed: &[Structural],
) -> Resolved {
    let mut offsets = Vec::with_capacity(pending.len() + 1);
    let mut total = 0;
    for site in &pending {
        offsets.push(total);
        total += site.alleles.len();
    }
    offsets.push(total);
    let mut discarded = vec![false; pending.len()];
    let mut resolved = Resolved::default();
    let converted = pending
        .iter()
        .any(|site| site.alleles.iter().any(|(d, _)| d.form != Form::Snp));
    let (deleted, accepted) = loop {
        let mut changed = false;
        for (s, site) in pending.iter().enumerate() {
            if !discarded[s] && site.alleles.iter().filter(|(d, _)| d.is_snp()).count() > MAX_SNPS {
                discarded[s] = true;
                resolved.discarded_sites += 1;
                changed = true;
            }
        }
        if !converted {
            break (None, Vec::new());
        }
        let deleted = deletions(&pending, &discarded, &offsets);
        let effective = |flat: usize, original: &'_ [u32]| -> Vec<u32> {
            deleted.carriers[flat]
                .clone()
                .unwrap_or_else(|| original.to_vec())
        };
        // Los estructurales, en orden de posición, contra los ya aceptados
        // y los de la lista en sus copias (V2-CON-07).
        let mut accepted: Vec<(usize, (usize, usize), Vec<u32>)> = Vec::new();
        let mut revert: Vec<(usize, usize, Reason)> = Vec::new();
        for (s, site) in pending.iter().enumerate() {
            if discarded[s] {
                continue;
            }
            for (j, (drawn, original)) in site.alleles.iter().enumerate() {
                let (Form::Structural { class, length, .. }, None) = (&drawn.form, drawn.reverted)
                else {
                    continue;
                };
                let carriers = effective(offsets[s] + j, original);
                if carriers.is_empty() {
                    continue;
                }
                let footprint = (
                    site.pos,
                    if *class == Class::Deletion {
                        site.pos + length
                    } else {
                        site.pos
                    },
                );
                let candidate = |copy: u32| Structural {
                    class: *class,
                    seq,
                    anchor: site.pos,
                    length: *length,
                    copies: 1,
                    inserted: Vec::new(),
                    copy,
                    inverted: false,
                    source: None,
                };
                let touches = listed.iter().any(|other| {
                    carriers.binary_search(&other.copy).is_ok()
                        && other.touches(&candidate(other.copy))
                }) || accepted.iter().any(|(_, other, copies)| {
                    overlap(footprint, *other) && !intersect(copies, &carriers).is_empty()
                });
                if touches {
                    revert.push((s, j, Reason::StructuralRules));
                } else {
                    accepted.push((offsets[s] + j, footprint, carriers));
                }
            }
        }
        if revert.is_empty() {
            // Los tramos que pasarían de 255 alternativos (V2-CON-07).
            let unions: Vec<(Site, &[u32])> = deleted
                .unions
                .iter()
                .map(|union| (union_site(seq, bases, union), union.carriers.as_slice()))
                .collect();
            let mut items: Vec<Item<'_>> = Vec::new();
            for (s, site) in pending.iter().enumerate() {
                if discarded[s] {
                    continue;
                }
                let snp = snp_bases(site);
                for (j, (drawn, original)) in site.alleles.iter().enumerate() {
                    let carriers = deleted.carriers[offsets[s] + j]
                        .as_deref()
                        .unwrap_or(original);
                    if carriers.is_empty() {
                        continue;
                    }
                    let (end, edit) = match (&drawn.form, snp[j]) {
                        (_, Some(rank)) => (
                            site.pos + 1,
                            (site.pos, site.pos + 1, &site.bases[rank..=rank]),
                        ),
                        (
                            Form::Indel {
                                reference,
                                alternate,
                            },
                            None,
                        ) => (
                            site.pos + reference.len(),
                            edit_of(site.pos, reference, alternate),
                        ),
                        _ => continue,
                    };
                    items.push(Item {
                        pos: site.pos,
                        end,
                        edit,
                        carriers,
                    });
                }
            }
            for (site, carriers) in &unions {
                items.push(Item {
                    pos: site.pos,
                    end: site.end(),
                    edit: site.edit(),
                    carriers,
                });
            }
            for (start, end) in overflowing(&mut items, bases) {
                for (s, site) in pending.iter().enumerate() {
                    if discarded[s] || site.pos < start || site.pos >= end {
                        continue;
                    }
                    for (j, (drawn, _)) in site.alleles.iter().enumerate() {
                        if matches!(drawn.form, Form::Indel { .. }) && drawn.reverted.is_none() {
                            revert.push((s, j, Reason::TooManyAlternatives));
                        }
                    }
                }
            }
        }
        if revert.is_empty() && !changed {
            break (Some(deleted), accepted);
        }
        for (s, j, reason) in revert {
            pending[s].alleles[j].0.reverted = Some(reason);
        }
    };
    // Lo que se escribe.
    let in_union = deleted
        .as_ref()
        .map_or_else(|| vec![false; total], |d| d.in_written_group.clone());
    let mut accepted = accepted.into_iter().peekable();
    for (s, site) in pending.iter_mut().enumerate() {
        if discarded[s] {
            continue;
        }
        let snp = snp_bases(site);
        // Si algún alelo del sitio se escribe (solo o dentro de una unión).
        let mut written = false;
        for (j, (drawn, original)) in site.alleles.iter_mut().enumerate() {
            let flat = offsets[s] + j;
            if !original.is_empty() {
                match drawn.reverted {
                    Some(Reason::StructuralRules) => resolved.counts.structural_rules += 1,
                    Some(Reason::IndelNoAnchor) => resolved.counts.indel_no_anchor += 1,
                    Some(Reason::TooManyAlternatives) => {
                        resolved.counts.too_many_alternatives += 1;
                    }
                    None => {}
                }
            }
            let carriers = match deleted.as_ref().and_then(|d| d.carriers[flat].clone()) {
                Some(carriers) => carriers,
                None => std::mem::take(original),
            };
            if let Some(rank) = snp[j] {
                if !carriers.is_empty() {
                    written = true;
                    resolved.small.push(fixed(
                        Site {
                            seq,
                            pos: site.pos,
                            reference: vec![site.reference_base],
                            alternate: vec![site.bases[rank]],
                            frequencies: Vec::new(),
                        },
                        carriers,
                    ));
                }
                continue;
            }
            match &drawn.form {
                Form::Indel {
                    reference,
                    alternate,
                } => {
                    if !carriers.is_empty() || in_union[flat] {
                        written = true;
                        resolved.counts.indels += 1;
                    }
                    if !carriers.is_empty() {
                        resolved.small.push(fixed(
                            Site {
                                seq,
                                pos: site.pos,
                                reference: reference.clone(),
                                alternate: alternate.clone(),
                                frequencies: Vec::new(),
                            },
                            carriers,
                        ));
                    }
                }
                Form::Structural {
                    class,
                    length,
                    inserted,
                } => {
                    if accepted.peek().is_some_and(|(index, ..)| *index == flat) {
                        let (_, _, copies) = accepted.next().expect("peeked");
                        written = true;
                        resolved.counts.structurals += 1;
                        resolved.structurals.push(Shared::new(
                            Structural {
                                class: *class,
                                seq,
                                anchor: site.pos,
                                length: *length,
                                copies: 1,
                                inserted: inserted.clone(),
                                copy: 0,
                                inverted: false,
                                source: None,
                            },
                            copies,
                        ));
                    }
                }
                Form::Snp => unreachable!("a SNP has its base"),
            }
        }
        if !written {
            resolved.deletion_lost += 1;
        }
    }
    if let Some(deleted) = deleted {
        for union in deleted.unions {
            let site = union_site(seq, bases, &union);
            resolved.small.push(fixed(site, union.carriers));
        }
    }
    resolved
}

/// El sitio de una unión de deleciones: `REF` del ancla al final, `ALT` el
/// ancla.
fn union_site(seq: usize, bases: &[u8], union: &Union) -> Site {
    Site {
        seq,
        pos: union.anchor,
        reference: bases[union.anchor..union.end].to_vec(),
        alternate: vec![bases[union.anchor]],
        frequencies: Vec::new(),
    }
}

/// **Los alelos de un sitio sin conversión** (sin `indel_rate` ni
/// `structural_rate`): cada alelo derivado con alguna copia es el SNP de su
/// número, con la base sorteada `bases[j]`, en el orden de msprime. Es lo
/// mismo que deja [`resolve`] cuando ningún alelo se convierte (lo comprueba
/// `without_conversion_resolve_writes_the_snps_of_each_site`), pero sin
/// guardar la secuencia entera: los fundadores lo usan para reunir cada sitio
/// en cuanto se lee, como en la entrega 19. Guardarla entera para nada (entrega
/// 22) hacía que la reunión de loci y el escritor de la verdad, con el mismo
/// trabajo, tardaran un 45 % más en el humano de 50 Mb (entrega 24).
pub fn snp_alleles(
    seq: usize,
    pos: usize,
    reference_base: u8,
    bases: &[u8],
    carriers: Vec<Vec<u32>>,
) -> impl Iterator<Item = FixedAllele> + '_ {
    carriers
        .into_iter()
        .enumerate()
        .filter(|(_, carriers)| !carriers.is_empty())
        .map(move |(j, carriers)| {
            fixed(
                Site {
                    seq,
                    pos,
                    reference: vec![reference_base],
                    alternate: vec![bases[j]],
                    frequencies: Vec::new(),
                },
                carriers,
            )
        })
}

fn fixed(site: Site, carriers: Vec<u32>) -> FixedAllele {
    FixedAllele {
        site,
        carriers,
        origin: Origin { source: 0, line: 0 },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::tests::reference_of;

    fn root() -> RootSeed {
        RootSeed::parse("5eed00000000000000000000000000000000000000000000000000000000f001").unwrap()
    }

    /// Bases sin repeticiones de una base: ACGT repetido.
    fn bases(length: usize) -> Vec<u8> {
        (0..length).map(|i| b"ACGT"[i % 4]).collect()
    }

    fn snp() -> Drawn {
        Drawn::SNP
    }

    /// La primera base sorteada de un sitio de [`site`]: la primera de las
    /// tres distintas de la de referencia, en orden ACGT.
    fn alt(bases: &[u8], pos: usize) -> Vec<u8> {
        vec![*b"ACGT".iter().find(|b| **b != bases[pos]).unwrap()]
    }

    fn deletion(bases: &[u8], pos: usize, length: usize) -> Drawn {
        Drawn {
            form: Form::Indel {
                reference: bases[pos..=pos + length].to_vec(),
                alternate: vec![bases[pos]],
            },
            reverted: None,
        }
    }

    fn insertion(anchor: u8) -> Drawn {
        Drawn {
            form: Form::Indel {
                reference: vec![anchor],
                alternate: vec![anchor, b'G'],
            },
            reverted: None,
        }
    }

    fn structural(class: Class, length: usize) -> Drawn {
        Drawn {
            form: Form::Structural {
                class,
                length,
                inserted: if class == Class::Insertion {
                    vec![b'C'; length]
                } else {
                    Vec::new()
                },
            },
            reverted: None,
        }
    }

    fn site(bases: &[u8], pos: usize, alleles: Vec<(Drawn, Vec<u32>)>) -> Pending {
        let snps = alleles.len().min(3);
        let reference_base = bases[pos];
        let others: Vec<u8> = b"ACGT"
            .iter()
            .copied()
            .filter(|b| *b != reference_base)
            .collect();
        Pending {
            pos,
            reference_base,
            bases: others[..snps].to_vec(),
            alleles,
        }
    }

    /// Las copias de cada alelo pequeño escrito, por `(posición, REF, ALT)`.
    fn written(resolved: &Resolved) -> BTreeMap<(usize, Vec<u8>, Vec<u8>), Vec<u32>> {
        resolved
            .small
            .iter()
            .map(|a| {
                (
                    (
                        a.site.pos,
                        a.site.reference.clone(),
                        a.site.alternate.clone(),
                    ),
                    a.carriers.clone(),
                )
            })
            .collect()
    }

    /// **La deleción manda** (V2-CON-06): las copias que llevan una deleción
    /// pequeña pierden el SNP y la inserción de otros sitios que caen en lo
    /// que borra; las demás los conservan; el sitio del ancla y el de la base
    /// siguiente al final no cuentan. Muere si la deleción no quita nada, si
    /// quita también en las copias que no la llevan o si cuenta el ancla o la
    /// base de detrás como borradas.
    #[test]
    fn a_small_deletion_removes_the_alleles_it_deletes_in_its_copies() {
        let b = bases(60);
        // La deleción en 10 borra 11..=15.
        let pending = vec![
            site(&b, 10, vec![(deletion(&b, 10, 5), vec![0, 1, 2])]),
            site(&b, 11, vec![(snp(), vec![1, 3])]),
            site(&b, 15, vec![(insertion(b[15]), vec![2, 3, 4])]),
            site(&b, 16, vec![(snp(), vec![0, 1])]),
        ];
        let resolved = resolve(0, &b, pending, &[]);
        let w = written(&resolved);
        assert_eq!(w[&(10, b[10..16].to_vec(), vec![b[10]])], vec![0, 1, 2]);
        assert_eq!(w[&(11, vec![b[11]], alt(&b, 11))], vec![3]);
        assert_eq!(w[&(15, vec![b[15]], vec![b[15], b'G'])], vec![3, 4]);
        assert_eq!(w[&(16, vec![b[16]], alt(&b, 16))], vec![0, 1]);
        assert_eq!(resolved.counts.indels, 2);
    }

    /// **Dos deleciones solapadas de una copia borran la unión**
    /// (V2-CON-06): en la copia que lleva las dos, una deleción nueva desde el
    /// ancla de la primera hasta el final de la segunda; cada una sigue en las
    /// copias que solo la llevan a ella. Con una tercera que se solapa con la
    /// segunda, la unión crece. Una contenida en otra no añade nada en las
    /// copias que llevan las dos. Muere si la segunda se pierde (no hay
    /// unión), si se escriben las dos en la copia (la reunión de loci la
    /// rechazaría) o si la unión no llega al final de la que más alcanza.
    #[test]
    fn two_overlapping_deletions_of_a_copy_delete_their_union() {
        let b = bases(80);
        let pending = vec![
            // 10 borra 11..=15; 13 borra 14..=20; 19 borra 20..=24; 30 borra
            // 31..=40 y 33 borra 34..=35 (contenida).
            site(&b, 10, vec![(deletion(&b, 10, 5), vec![0, 1, 5])]),
            site(&b, 13, vec![(deletion(&b, 13, 7), vec![1, 2, 5])]),
            site(&b, 19, vec![(deletion(&b, 19, 5), vec![3, 5])]),
            site(&b, 30, vec![(deletion(&b, 30, 10), vec![0, 1])]),
            site(&b, 33, vec![(deletion(&b, 33, 2), vec![1, 2])]),
        ];
        let resolved = resolve(0, &b, pending, &[]);
        let w = written(&resolved);
        let del = |pos: usize, end: usize| (pos, b[pos..end].to_vec(), vec![b[pos]]);
        assert_eq!(w[&del(10, 16)], vec![0]);
        assert_eq!(w[&del(13, 21)], vec![2]);
        assert_eq!(w[&del(19, 25)], vec![3]);
        // La copia 1: 10 y 13 → 10..21; la 5: 10, 13 y 19 → 10..25.
        assert_eq!(w[&del(10, 21)], vec![1]);
        assert_eq!(w[&del(10, 25)], vec![5]);
        // La contenida: solo en la copia 2, que no lleva la de 30.
        assert_eq!(w[&del(30, 41)], vec![0, 1]);
        assert_eq!(w[&del(33, 36)], vec![2]);
        assert_eq!(w.len(), 7, "{w:?}");
        assert_eq!(resolved.counts.indels, 5);
        // Ninguna copia lleva dos alelos cuyos REF se solapan.
        let mut by_copy: BTreeMap<u32, Vec<(usize, usize)>> = BTreeMap::new();
        for allele in &resolved.small {
            for copy in &allele.carriers {
                by_copy
                    .entry(*copy)
                    .or_default()
                    .push((allele.site.pos, allele.site.end()));
            }
        }
        for (copy, mut spans) in by_copy {
            spans.sort_unstable();
            assert!(
                spans.windows(2).all(|w| w[0].1 <= w[1].0),
                "{copy}: {spans:?}"
            );
        }
    }

    /// Una deleción estructural de los fundadores también manda: las copias
    /// que la llevan pierden los alelos pequeños que borra (y no se unen con
    /// una deleción pequeña anclada dentro); una deleción pequeña que borra
    /// el ancla de un estructural se lo quita a las copias que la llevan.
    /// Muere si el estructural no quita nada o si la deleción pequeña no le
    /// quita las copias al estructural.
    #[test]
    fn a_structural_deletion_removes_what_it_deletes_and_loses_its_anchor_to_a_small_one() {
        let b = bases(400);
        let pending = vec![
            // 20 borra 21..=25 y alcanza el ancla del estructural de 24.
            site(&b, 20, vec![(deletion(&b, 20, 5), vec![0, 9])]),
            site(
                &b,
                24,
                vec![(structural(Class::Deletion, 60), vec![0, 1, 2, 3])],
            ),
            // Dentro del estructural (25..=84): un SNP y una deleción pequeña
            // que sale de él.
            site(&b, 40, vec![(snp(), vec![1, 4])]),
            site(&b, 82, vec![(deletion(&b, 82, 6), vec![2, 5])]),
            site(&b, 85, vec![(snp(), vec![1, 2, 3])]),
        ];
        let resolved = resolve(0, &b, pending, &[]);
        let w = written(&resolved);
        assert_eq!(w[&(40, vec![b[40]], alt(&b, 40))], vec![4]);
        assert_eq!(w[&(82, b[82..89].to_vec(), vec![b[82]])], vec![5]);
        // La 85 no la borra nadie en la copia 2: la deleción de 82 no actúa
        // en ella porque la borró el estructural.
        assert_eq!(w[&(85, vec![b[85]], alt(&b, 85))], vec![1, 2, 3]);
        assert_eq!(resolved.structurals.len(), 1);
        assert_eq!(resolved.structurals[0].copies(), [1, 2, 3]);
        let s = resolved.structurals[0].structural();
        assert!(s.anchor == 24 && s.length == 60 && s.class == Class::Deletion && s.seq == 0);
        assert_eq!(s.copy, 1);
        assert_eq!(resolved.counts.structurals, 1);
    }

    /// **Sin conversión, [`resolve`] escribe los SNP de cada sitio** tal como
    /// los da [`snp_alleles`], el camino de los fundadores sin `indel_rate`
    /// ni `structural_rate` (entrega 24): mismo sitio, misma base, mismas
    /// copias y mismo orden, sin descartes ni pérdidas. Con uno, dos y tres
    /// alelos por sitio, alelos sin copias y sitios seguidos. Muere si los
    /// dos caminos se separan (por ejemplo, si `snp_alleles` toma la base de
    /// otro número o escribe un alelo sin copias).
    #[test]
    fn without_conversion_resolve_writes_the_snps_of_each_site() {
        let b = bases(200);
        let pending = vec![
            site(&b, 3, vec![(snp(), vec![0, 5])]),
            site(&b, 4, vec![(snp(), vec![1]), (snp(), vec![2, 7])]),
            site(&b, 9, vec![(snp(), Vec::new()), (snp(), vec![3])]),
            site(
                &b,
                30,
                vec![(snp(), vec![4]), (snp(), vec![0, 6]), (snp(), vec![1, 2])],
            ),
            site(&b, 31, vec![(snp(), vec![3, 4, 5, 6, 7])]),
        ];
        let direct: Vec<FixedAllele> = pending
            .iter()
            .flat_map(|p| {
                let carriers = p.alleles.iter().map(|(_, c)| c.clone()).collect();
                snp_alleles(0, p.pos, p.reference_base, &p.bases, carriers).collect::<Vec<_>>()
            })
            .collect();
        let resolved = resolve(0, &b, pending, &[]);
        let key = |a: &FixedAllele| {
            (
                a.site.seq,
                a.site.pos,
                a.site.reference.clone(),
                a.site.alternate.clone(),
                a.carriers.clone(),
                a.origin.source,
                a.origin.line,
            )
        };
        assert_eq!(direct.len(), 8);
        assert_eq!(
            resolved.small.iter().map(key).collect::<Vec<_>>(),
            direct.iter().map(key).collect::<Vec<_>>()
        );
        assert!(resolved.structurals.is_empty());
        assert_eq!((resolved.discarded_sites, resolved.deletion_lost), (0, 0));
        assert_eq!(resolved.counts, Counts::default());
    }

    /// Un estructural que toca, en alguna de sus copias, a uno de la lista de
    /// `[structural]` se queda como SNP (V2-CON-07) y se cuenta; con la base
    /// sorteada para el sitio. Uno que toca a uno de la lista en otra copia,
    /// no. Muere si el estructural se escribe igual, si se pierde en vez de
    /// quedarse como SNP o si el motivo no se cuenta.
    #[test]
    fn a_structural_touching_a_listed_one_in_a_copy_stays_as_a_snp() {
        let b = bases(400);
        let listed = |copy, anchor| Structural {
            class: Class::Deletion,
            seq: 0,
            anchor,
            length: 50,
            copies: 1,
            inserted: Vec::new(),
            copy,
            inverted: false,
            source: None,
        };
        let pending = vec![
            site(
                &b,
                100,
                vec![(structural(Class::Insertion, 70), vec![0, 3])],
            ),
            site(&b, 200, vec![(structural(Class::Deletion, 70), vec![1, 2])]),
        ];
        // La de 100 toca en la copia 3 a la de la lista que borra hasta 100;
        // la de 200 no toca a la de la copia 0 en 180.
        let resolved = resolve(0, &b, pending, &[listed(3, 50), listed(0, 180)]);
        let w = written(&resolved);
        assert_eq!(w[&(100, vec![b[100]], alt(&b, 100))], vec![0, 3]);
        assert_eq!(resolved.structurals.len(), 1);
        assert_eq!(resolved.structurals[0].copies(), [1, 2]);
        assert_eq!(resolved.structurals[0].structural().anchor, 200);
        assert_eq!(resolved.counts.structural_rules, 1);
        assert_eq!(resolved.counts.structurals, 1);
    }

    /// Un tramo con más de 255 alternativos deshace sus conversiones a
    /// *indel* (V2-CON-07): una deleción que cubre diez sitios de SNP cuyas
    /// copias llevan 300 combinaciones distintas. Con la deleción vuelta SNP,
    /// cada sitio es su propio locus. Fuera del tramo, otra deleción no se
    /// toca. Muere si el tramo no se deshace (la reunión de loci abortaría),
    /// si se deshace sin pasar de 255 o si el motivo no se cuenta.
    #[test]
    fn a_stretch_with_more_than_255_alternates_undoes_its_indels() {
        let b = bases(200);
        let copies: Vec<u32> = (1..=300).collect();
        let mut pending = vec![site(&b, 0, vec![(deletion(&b, 0, 20), vec![0])])];
        for k in 0..10 {
            let carriers = copies.iter().copied().filter(|c| c >> k & 1 == 1).collect();
            pending.push(site(&b, 2 + k, vec![(snp(), carriers)]));
        }
        pending.push(site(&b, 100, vec![(deletion(&b, 100, 3), vec![5])]));
        let resolved = resolve(0, &b, pending.clone(), &[]);
        assert_eq!(resolved.counts.too_many_alternatives, 1);
        assert_eq!(resolved.counts.indels, 1);
        let w = written(&resolved);
        assert_eq!(w[&(0, vec![b[0]], vec![b'C'])], vec![0]);
        assert!(w.contains_key(&(100, b[100..104].to_vec(), vec![b[100]])));
        // Con 200 copias (menos de 255 combinaciones) no se deshace.
        for site in &mut pending[1..11] {
            site.alleles[0].1.retain(|c| *c <= 200);
        }
        let resolved = resolve(0, &b, pending, &[]);
        assert_eq!(resolved.counts.too_many_alternatives, 0);
        assert_eq!(resolved.counts.indels, 2);
    }

    /// Las bases de un sitio van primero a los SNP de origen y después a los
    /// vueltos SNP, en el orden de msprime; si al volver SNP un alelo el
    /// sitio pasa de tres alelos de tipo SNP, se descarta entero (V2-MUT-03).
    #[test]
    fn reverted_alleles_take_the_remaining_bases_and_a_fourth_snp_discards_the_site() {
        let b = bases(400);
        let listed = Structural {
            class: Class::Deletion,
            seq: 0,
            anchor: 90,
            length: 50,
            copies: 1,
            inserted: Vec::new(),
            copy: 0,
            inverted: false,
            source: None,
        };
        // El estructural (primer alelo) toca al de la lista en la copia 0 y
        // se vuelve SNP: toma la segunda base, tras el SNP de origen.
        let mut first = site(
            &b,
            100,
            vec![
                (structural(Class::Insertion, 60), vec![0]),
                (snp(), vec![1]),
            ],
        );
        first.bases = vec![b'X', b'Y'];
        let resolved = resolve(0, &b, vec![first.clone()], std::slice::from_ref(&listed));
        let w = written(&resolved);
        assert_eq!(w[&(100, vec![b[100]], vec![b'X'])], vec![1]);
        assert_eq!(w[&(100, vec![b[100]], vec![b'Y'])], vec![0]);
        // Con tres SNP de origen, el cuarto descarta el sitio.
        let mut full = site(
            &b,
            100,
            vec![
                (structural(Class::Insertion, 60), vec![0]),
                (snp(), vec![1]),
                (snp(), vec![2]),
                (snp(), vec![3]),
            ],
        );
        full.bases = vec![b'X', b'Y', b'Z'];
        let resolved = resolve(0, &b, vec![full], &[listed]);
        assert!(resolved.small.is_empty());
        assert_eq!(resolved.discarded_sites, 1);
        assert_eq!(resolved.counts.structural_rules, 0);
    }

    fn conversion(rates: (f64, f64, f64), indel: (f64, f64, usize)) -> Conversion {
        Conversion::new(
            rates,
            indel,
            FoundersStructural {
                insertion_fraction: 0.5,
                min_length: 50,
                max_length: 120,
            },
            &reference_of(b"ACGT"),
        )
        .unwrap()
    }

    /// Cada alelo es un *indel* con probabilidad `indel_rate / total` y un
    /// estructural con `structural_rate / total` (V2-CON-01). Con tasas 6, 3
    /// y 1 (en esa unidad), 30 % y 10 %, escritos aparte; 20 000 alelos, con
    /// desviaciones típicas 0,0032 y 0,0021, y tolerancia 0,015. Muere si las
    /// probabilidades se intercambian o si una no se divide por el total.
    /// Sin tasas de *indels* ni estructurales no hay conversión.
    #[test]
    fn alleles_are_converted_with_their_rate_over_the_total() {
        const EXPECTED_INDELS: f64 = 0.3;
        const EXPECTED_STRUCTURALS: f64 = 0.1;
        let b = bases(5000);
        let conversion = conversion((6e-8, 3e-8, 1e-8), (0.5, 0.5, 10));
        let mut words = root().stream(CONVERSION_SCOPE, &["chr1"]);
        let (mut indels, mut structurals, mut total) = (0, 0, 0);
        for pos in 0..2000 {
            for drawn in
                conversion.draw_site(root(), "chr1", &b, pos * 2, usize::MAX, 10, &mut words)
            {
                total += 1;
                match drawn.form {
                    Form::Indel { .. } => indels += 1,
                    Form::Structural { .. } => structurals += 1,
                    Form::Snp => {}
                }
            }
        }
        let indels = f64::from(indels) / f64::from(total);
        let structurals = f64::from(structurals) / f64::from(total);
        assert!((indels - EXPECTED_INDELS).abs() < 0.015, "{indels}");
        assert!(
            (structurals - EXPECTED_STRUCTURALS).abs() < 0.015,
            "{structurals}"
        );
        let none = FoundersStructural {
            insertion_fraction: 0.5,
            min_length: 50,
            max_length: 2000,
        };
        assert!(
            Conversion::new((1e-8, 0.0, 0.0), (0.5, 0.5, 10), none, &reference_of(b"A")).is_none()
        );
    }

    /// Los *indels* salen normalizados (F1-SNV-03): la deleción deja una base
    /// detrás, no borra una N, su ancla y su última base borrada son
    /// distintas; la inserción acaba en una base distinta del ancla; ninguna
    /// pasa de `max_indel_length`. En la última base, el *indel* se queda
    /// como SNP (`indel_no_anchor`). Muere si se generan sin normalizar.
    #[test]
    fn converted_indels_are_normalized_and_never_on_the_last_base() {
        let mut b: Vec<u8> = b"AAAACCCGTTTTTGACNACCCCAGT".to_vec();
        b.extend_from_slice(&bases(30));
        let conversion = conversion((0.0, 1.0, 0.0), (0.5, 0.3, 6));
        let mut words = root().stream(CONVERSION_SCOPE, &["chr1"]);
        let (mut deletions, mut insertions) = (0, 0);
        for round in 0..200 {
            for pos in 0..b.len() - 1 {
                if b[pos] == b'N' {
                    continue;
                }
                let id = format!("chr{round}");
                let drawn = conversion.draw_site(root(), &id, &b, pos, usize::MAX, 1, &mut words);
                let Form::Indel {
                    reference,
                    alternate,
                } = &drawn[0].form
                else {
                    panic!("{drawn:?}");
                };
                assert_eq!(drawn[0].reverted, None);
                assert_eq!(reference[0], b[pos]);
                assert_eq!(alternate[0], b[pos]);
                if reference.len() > 1 {
                    deletions += 1;
                    let last = pos + reference.len() - 1;
                    assert!(last + 1 < b.len());
                    assert_eq!(&b[pos..=last], reference.as_slice());
                    assert_ne!(b[last], b[pos], "{pos} {reference:?}");
                    assert!(!reference.contains(&b'N'));
                    assert!(reference.len() - 1 <= 6);
                } else {
                    insertions += 1;
                    assert_ne!(alternate.last(), Some(&b[pos]));
                    assert!(alternate.len() - 1 <= 6);
                }
            }
        }
        assert!(
            deletions > 1000 && insertions > 1000,
            "{deletions} {insertions}"
        );
        let last = b.len() - 1;
        let drawn = conversion.draw_site(root(), "chr1", &b, last, usize::MAX, 1, &mut words);
        assert_eq!(drawn[0].reverted, Some(Reason::IndelNoAnchor));
        assert!(drawn[0].is_snp());
    }

    /// Los estructurales miden entre `min_length` y `max_length`; la deleción
    /// deja una base detrás y está alineada (ancla y última base borrada
    /// distintas); la inserción acaba en una base distinta del ancla. Cerca
    /// del final, donde no cabe ninguna deleción, se quedan como SNP
    /// (`structural_rules`). Muere si una longitud se sale de los límites.
    #[test]
    fn converted_structurals_respect_their_lengths_and_the_version_1_rules() {
        let b = bases(1000);
        let conversion = conversion((0.0, 0.0, 1.0), (0.5, 0.5, 10));
        let mut words = root().stream(CONVERSION_SCOPE, &["chr1"]);
        let mut seen = [0usize; 2];
        let (mut shortest, mut longest) = (usize::MAX, 0);
        for pos in 0..800 {
            for drawn in conversion.draw_site(root(), "chr1", &b, pos, usize::MAX, 2, &mut words) {
                let Form::Structural {
                    class,
                    length,
                    inserted,
                } = &drawn.form
                else {
                    panic!("{drawn:?}");
                };
                assert_eq!(drawn.reverted, None);
                assert!((50..=120).contains(length), "{length}");
                shortest = shortest.min(*length);
                longest = longest.max(*length);
                if *class == Class::Deletion {
                    seen[0] += 1;
                    assert!(pos + length + 1 < b.len());
                    assert_ne!(b[pos + length], b[pos]);
                } else {
                    seen[1] += 1;
                    assert_eq!(inserted.len(), *length);
                    assert_ne!(inserted.last(), Some(&b[pos]));
                }
            }
        }
        assert!(seen[0] > 500 && seen[1] > 500, "{seen:?}");
        assert_eq!((shortest, longest), (50, 120));
        // A 40 bases del final no cabe ninguna deleción de 50 o más: la
        // inserción sí, y la deleción se queda como SNP.
        let mut reverted = 0;
        for round in 0..200 {
            let id = format!("chr{round}");
            for drawn in
                conversion.draw_site(root(), &id, &b, b.len() - 40, usize::MAX, 1, &mut words)
            {
                match (&drawn.form, drawn.reverted) {
                    (_, Some(Reason::StructuralRules)) => reverted += 1,
                    (Form::Structural { class, .. }, None) => assert_eq!(*class, Class::Insertion),
                    other => panic!("{other:?}"),
                }
            }
        }
        assert!(reverted > 50, "{reverted}");
    }

    /// **Dos inserciones estructurales de un sitio miden distinto** (menor de
    /// la revisión de la entrega 22): una simbólica no lleva su contenido y
    /// dos de la misma ancla y longitud se fundirían en un registro. Con solo
    /// dos longitudes posibles (50 y 51) y tres inserciones en el sitio, las
    /// dos primeras miden distinto y la tercera se queda como SNP
    /// (`structural_rules`). Muere si solo se exige otro contenido.
    #[test]
    fn two_structural_insertions_of_a_site_never_have_the_same_length() {
        let b = bases(400);
        let conversion = Conversion::new(
            (0.0, 0.0, 1.0),
            (0.5, 0.5, 10),
            FoundersStructural {
                insertion_fraction: 1.0,
                min_length: 50,
                max_length: 51,
            },
            &reference_of(b"ACGT"),
        )
        .unwrap();
        let mut words = root().stream(CONVERSION_SCOPE, &["chr1"]);
        for pos in 0..300 {
            let drawn = conversion.draw_site(root(), "chr1", &b, pos, usize::MAX, 3, &mut words);
            let lengths: Vec<usize> = drawn[..2]
                .iter()
                .map(|d| match (&d.form, d.reverted) {
                    (Form::Structural { length, .. }, None) => *length,
                    other => panic!("{other:?}"),
                })
                .collect();
            assert_ne!(lengths[0], lengths[1], "{pos}");
            assert_eq!(drawn[2].reverted, Some(Reason::StructuralRules), "{pos}");
        }
    }

    /// Dos alelos de un sitio nunca salen iguales (V2-CON-02): con una sola
    /// longitud de deleción posible, el segundo es una inserción; con
    /// inserciones de una base (tres formas), los tres primeros son
    /// distintos y el cuarto se queda como SNP. Muere sin el nuevo sorteo.
    #[test]
    fn two_alleles_of_a_site_never_get_the_same_indel() {
        let b = bases(40);
        let mut words = root().stream(CONVERSION_SCOPE, &["chr1"]);
        // Solo deleciones de una base (max 1) y nunca inserciones por
        // elección.
        let only_deletions = conversion((0.0, 1.0, 0.0), (0.0, 0.5, 1));
        for pos in 0..30 {
            let drawn =
                only_deletions.draw_site(root(), "chr1", &b, pos, usize::MAX, 2, &mut words);
            assert_ne!(drawn[0], drawn[1], "{pos}: {drawn:?}");
            let Form::Indel { reference, .. } = &drawn[1].form else {
                panic!()
            };
            assert_eq!(reference.len(), 1, "{drawn:?}");
        }
        let only_insertions = conversion((0.0, 1.0, 0.0), (1.0, 0.5, 1));
        for pos in 0..30 {
            let drawn =
                only_insertions.draw_site(root(), "chr1", &b, pos, usize::MAX, 4, &mut words);
            let forms: Vec<&Form> = drawn[..3].iter().map(|d| &d.form).collect();
            assert!(forms[0] != forms[1] && forms[0] != forms[2] && forms[1] != forms[2]);
            assert_eq!(drawn[3].reverted, Some(Reason::IndelNoAnchor), "{drawn:?}");
        }
    }

    /// **Un tramo de más de 255 alternativos deja sus *indels* como SNP**
    /// (V2-CON-07): dos tramos de nueve alelos que se tocan (una deleción
    /// que borra 30 bases, llevada por la copia 0, y ocho inserciones dentro
    /// de lo que borra, una por bit del número de copia). En el primero, las
    /// copias 1 a 254 llevan 254 combinaciones distintas: con la deleción,
    /// 255 alternativos, el límite, y se quedan como *indels*. En el
    /// segundo, las copias 1 a 255: 256, y sus nueve *indels* se quedan como
    /// SNP, contados en `too_many_alternatives`, cada uno con la base de su
    /// sitio. Las inserciones van tras bases cuya siguiente no es G (la base
    /// insertada), para que dos combinaciones nunca den la misma secuencia.
    /// Muere si el límite se cuenta con `>=`, si el tramo no se revierte, si
    /// se revierte solo en parte o si el motivo se cuenta en otro sitio.
    /// Complementa a [`a_stretch_with_more_than_255_alternates_undoes_its_indels`]
    /// (300 frente a 200 combinaciones, con SNP): aquí, el límite exacto y
    /// los *indels* del tramo.
    #[test]
    fn a_locus_with_more_than_255_alternatives_reverts_its_indels_to_snps() {
        let b = bases(200);
        // Posiciones (base 0) con `p % 4` en {0, 2, 3}: la base siguiente
        // no es G.
        let offsets = [2, 4, 5, 6, 8, 9, 10, 12];
        let cluster = |anchor: usize, copies: u32| -> Vec<Pending> {
            let mut sites = vec![site(&b, anchor, vec![(deletion(&b, anchor, 30), vec![0])])];
            for (bit, offset) in offsets.iter().enumerate() {
                let pos = anchor + offset;
                let carriers: Vec<u32> = (1..=copies).filter(|c| c >> bit & 1 == 1).collect();
                sites.push(site(&b, pos, vec![(insertion(b[pos]), carriers)]));
            }
            sites
        };
        assert!(
            offsets
                .iter()
                .all(|o| (10 + o) % 4 != 1 && (102 + o) % 4 != 1)
        );
        let mut pending = cluster(10, 254);
        pending.extend(cluster(102, 255));
        let resolved = resolve(0, &b, pending, &[]);
        assert_eq!(
            resolved.counts.too_many_alternatives, 9,
            "{:?}",
            resolved.counts
        );
        assert_eq!(resolved.counts.indels, 9, "{:?}", resolved.counts);
        assert_eq!(
            resolved.counts.indel_no_anchor + resolved.counts.structural_rules,
            0
        );
        let w = written(&resolved);
        assert_eq!(w[&(10, b[10..41].to_vec(), vec![b[10]])], vec![0]);
        assert_eq!(w[&(102, vec![b[102]], alt(&b, 102))], vec![0]);
        for (bit, offset) in offsets.iter().enumerate() {
            let carriers: Vec<u32> = (1..=255).filter(|c| c >> bit & 1 == 1).collect();
            let pos = 102 + offset;
            assert_eq!(w[&(pos, vec![b[pos]], alt(&b, pos))], carriers, "{pos}");
            let pos = 10 + offset;
            assert!(
                w.contains_key(&(pos, vec![b[pos]], vec![b[pos], b'G'])),
                "{pos}"
            );
        }
    }
}
