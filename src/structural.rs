//! Cambios estructurales por individuo y copia (F1-EST-01 a 04): deleciones
//! e inserciones de 50 pb o más, duplicaciones en tándem e inversiones, con
//! recuento de Poisson por copia o lista explícita.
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
//! la del ancla. Así el registro explícito ya está como lo deja `bcftools
//! norm`. Lo sorteado que no lo cumple se vuelve a sortear; lo escrito a mano
//! se rechaza diciendo dónde empezaría la forma alineada.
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
//!   lo que cruza sus bordes;
//! - la inserción anula lo que toca su ancla;
//! - en todas, **un SNP de la copia en la base de anclaje se conserva** si el
//!   registro que lo contiene no puede pasar de esa base.
//!
//! «Registro posible» es el **envoltorio** del locus: la unión de los loci de
//! la matriz y de los microsatélites que comparten bases (o que la regla de la
//! inserción justo antes del ancla puede juntar). Un registro de la verdad
//! nunca sale de él, de modo que lo que se conserva nunca comparte registro
//! con la huella.
//!
//! **El alelo `*`** (decidido por el responsable el 10/11/2026, DA-2 con la
//! precisión de la opción 1): una copia lleva `*` en un registro cuya
//! posición borró una deleción suya (estructural, o pequeña en el registro de
//! un estructural); si conserva esa base y solo pierde la cola, lleva 0. La
//! inversión y la duplicación no borran bases: la copia lleva 0.

use std::path::PathBuf;

use crate::matrix::{Matrix, SiteKind};
use crate::microsatellite::Microsatellite;
use crate::reads::reverse_complement_into;
use crate::reference::Reference;
use crate::rng::{RootSeed, WordSource, categorical, poisson, uniform_below};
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
/// Cabecera de la lista explícita.
pub const LIST_HEADER: &str = "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies";

/// La clase de un estructural.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Class {
    Deletion,
    Insertion,
    TandemDuplication,
    Inversion,
}

impl Class {
    pub const ALL: [Class; 4] = [
        Class::Deletion,
        Class::Insertion,
        Class::TandemDuplication,
        Class::Inversion,
    ];

    /// El nombre en la lista explícita y en `SVTYPE`.
    #[must_use]
    pub fn code(self) -> &'static str {
        match self {
            Class::Deletion => "DEL",
            Class::Insertion => "INS",
            Class::TandemDuplication => "DUP",
            Class::Inversion => "INV",
        }
    }

    /// La clave de su sección en la configuración.
    #[must_use]
    pub fn key(self) -> &'static str {
        match self {
            Class::Deletion => "deletions",
            Class::Insertion => "insertions",
            Class::TandemDuplication => "tandem_duplications",
            Class::Inversion => "inversions",
        }
    }

    fn symbol(self) -> &'static [u8] {
        match self {
            Class::Deletion => b"<DEL>",
            Class::Insertion => b"<INS>",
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
/// duplicación.
#[derive(Clone, Debug, PartialEq)]
pub struct ClassConfig {
    pub mean: f64,
    pub min_length: usize,
    pub max_length: usize,
    pub copies: u8,
}

/// La sección `[structural]`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StructuralConfig {
    pub classes: Vec<(Class, ClassConfig)>,
    pub list: Option<PathBuf>,
}

/// Un estructural de una copia. `copy` es la copia global (columna del
/// individuo × ploidía + copia); `length` es la del cuerpo (en la inserción,
/// la de lo insertado).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Structural {
    pub class: Class,
    pub seq: usize,
    pub anchor: usize,
    pub length: usize,
    pub copies: u8,
    pub inserted: Vec<u8>,
    pub copy: u32,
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

impl Structural {
    /// La última base de la huella: la del cuerpo, o el ancla en la inserción.
    /// La suma es saturada por si acaso: la lista y la configuración ya
    /// rechazan longitudes por encima de [`MAX_LENGTH`], así que ninguna
    /// prueba puede ejercitar el desbordamiento desde fuera.
    #[must_use]
    pub fn last(&self) -> usize {
        match self.class {
            Class::Insertion => self.anchor,
            _ => self.anchor.saturating_add(self.length),
        }
    }

    /// La longitud del cambio, la que decide entre explícito y simbólico: en
    /// la duplicación, lo añadido.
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

    /// Si dos estructurales de la misma copia se tocan: sus huellas
    /// comparten alguna base (dos de una copia no pueden tocarse).
    #[must_use]
    pub fn touches(&self, other: &Structural) -> bool {
        self.copy == other.copy
            && self.seq == other.seq
            && self.anchor <= other.last()
            && other.anchor <= self.last()
    }

    /// Si cabe sobre la secuencia `bases` (F1-EST-02 y el normalizado de
    /// origen de la cabecera); si no, por qué.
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
        }
        Ok(())
    }

    /// El cambio de la copia como sustitución del tramo `[start, end)` por
    /// bases: la deleción y la inversión sustituyen el cuerpo; la inserción y
    /// la duplicación ponen bases detrás del ancla. `duplicated` es el cuerpo
    /// de la duplicación con los cambios de la copia que conserva.
    #[must_use]
    pub fn replacement(&self, bases: &[u8], duplicated: Option<&[u8]>) -> (usize, usize, Vec<u8>) {
        let (start, end) = (self.anchor + 1, self.last() + 1);
        match self.class {
            Class::Deletion => (start, end, Vec::new()),
            Class::Insertion => (start, start, self.inserted.clone()),
            Class::Inversion => {
                let mut inverted = Vec::with_capacity(self.length);
                reverse_complement_into(&bases[start..end], &mut inverted);
                (start, end, inverted)
            }
            Class::TandemDuplication => {
                let body = duplicated.unwrap_or(&bases[start..end]);
                (start, start, body.repeat(usize::from(self.copies - 1)))
            }
        }
    }
}

/// Recuentos de los estructurales, para `scenario.json`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DrawReport {
    /// Colocados por clase, en el orden de [`Class::ALL`] (sorteados y de la
    /// lista).
    pub placed: [u64; 4],
    /// De la lista explícita.
    pub listed: u64,
    /// Sorteados que no cupieron tras [`MAX_ATTEMPTS`] intentos.
    pub not_placed: u64,
}

/// La composición de bases de la referencia (A, C, G, T), con la que se
/// sortea el contenido de una inserción; uniforme si no hay ninguna.
fn composition(reference: &Reference) -> [f64; 4] {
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
fn insertion_content(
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
/// `class` es `DEL`, `INS`, `DUP` o `INV`; `length`, la del cuerpo o la de lo
/// insertado; `copies`, `.` (o el número de copias de una duplicación, 2 por
/// omisión). Lo que no cabe, o dos de una copia que se tocan, se rechaza con
/// la línea. El contenido de una inserción sale de un flujo propio de su
/// secuencia, posición y longitud: la misma inserción escrita en dos copias
/// es la misma secuencia.
pub fn parse_list(
    text: &str,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
    seed: RootSeed,
) -> Result<Vec<Structural>, String> {
    let mut lines = text.lines().enumerate();
    match lines.next() {
        Some((_, header)) if header.trim_end_matches('\r') == LIST_HEADER => {}
        _ => {
            return Err(format!(
                "la primera línea de la lista de estructurales debe ser «{}»",
                LIST_HEADER.replace('\t', "<tab>")
            ));
        }
    }
    let weights = composition(reference);
    let mut listed: Vec<(Structural, usize)> = Vec::new();
    for (index, raw) in lines {
        let line = raw.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let number = index + 1;
        let at = |detail: String| format!("línea {number} de la lista de estructurales: {detail}");
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 7 {
            return Err(at("se esperan 7 columnas".to_owned()));
        }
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
                "clase «{}» desconocida (DEL, INS, DUP o INV)",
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
                    "copies solo se escribe en una duplicación (DUP)".to_owned()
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
        };
        structural.check(bases).map_err(at)?;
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

/// **Sorteo** de los estructurales de cada copia, junto a los de la lista
/// (que fijan su sitio): por clase configurada, un recuento de Poisson con su
/// media por copia, y cada estructural con longitud uniforme y posición
/// uniforme en la referencia. Lo que no cabe (fuera de la secuencia, sin
/// normalizar o tocando otro de la copia) se vuelve a sortear hasta
/// [`MAX_ATTEMPTS`] veces y después se descarta, contado. Cada copia y clase
/// tiene su flujo de azar (ámbito `structural`, con individuo, copia y
/// clase): añadir una clase o un individuo no cambia lo demás.
pub fn draw(
    config: &StructuralConfig,
    listed: Vec<Structural>,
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
    let mut placed_by_copy: Vec<Vec<Structural>> = vec![Vec::new(); individuals.len() * ploidy];
    for structural in &all {
        placed_by_copy[structural.copy as usize].push(structural.clone());
    }
    for (column, id) in individuals.iter().enumerate() {
        for local in 0..ploidy {
            let copy = column * ploidy + local;
            let copy_name = (local + 1).to_string();
            for (class, parameters) in &config.classes {
                let mut rng = seed.stream("structural", &[id, &copy_name, class.code()]);
                let count = poisson(&mut rng, parameters.mean)?;
                for _ in 0..count {
                    let mut placed = None;
                    for _ in 0..MAX_ATTEMPTS {
                        let span = (parameters.max_length - parameters.min_length + 1) as u64;
                        let length = parameters.min_length + uniform_below(&mut rng, span) as usize;
                        let mut at = uniform_below(&mut rng, total) as usize;
                        let mut seq = 0;
                        while at >= reference.sequences[seq].bases.len() {
                            at -= reference.sequences[seq].bases.len();
                            seq += 1;
                        }
                        let bases = &reference.sequences[seq].bases;
                        let mut candidate = Structural {
                            class: *class,
                            seq,
                            anchor: at,
                            length,
                            copies: parameters.copies,
                            inserted: Vec::new(),
                            copy: copy as u32,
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
                        if candidate.check(bases).is_ok()
                            && !placed_by_copy[copy].iter().any(|s| s.touches(&candidate))
                        {
                            placed = Some(candidate);
                            break;
                        }
                    }
                    match placed {
                        Some(structural) => {
                            placed_by_copy[copy].push(structural.clone());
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

/// Lo que un estructural anula en su copia: una variante pequeña, salvo que
/// la copia lleve en ella un SNP en `keep_snp_at` (la base de anclaje).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Cancel {
    small: Small,
    copy: u32,
    keep_snp_at: Option<usize>,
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
    /// `CN`, solo en la duplicación.
    pub copy_number: Option<u8>,
    pub carriers: Vec<u32>,
}

/// La clave de orden y de fusión de un registro estructural: todo salvo
/// quién lo lleva. Incluye `SVTYPE` y `SVLEN`, porque dos inserciones
/// simbólicas en la misma ancla tienen el mismo `ALT` y el mismo `END` aunque
/// midan distinto (hallazgo de la revisión de la entrega 6).
type RecordKey<'a> = (
    usize,
    usize,
    &'a [u8],
    &'a [u8],
    &'static str,
    usize,
    Option<usize>,
    Option<u8>,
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
        )
    }

    #[must_use]
    pub fn is_symbolic(&self) -> bool {
        self.alternate.first() == Some(&b'<')
    }
}

/// **El plan**: los estructurales del escenario y lo que cada uno anula en su
/// copia, listo para la verdad y para construir las copias.
#[derive(Clone, Debug, Default)]
pub struct Plan {
    svs: Vec<Structural>,
    /// Índices de `svs` en orden de copia.
    by_copy_svs: Vec<usize>,
    by_small: Vec<Cancel>,
    by_copy: Vec<Cancel>,
    /// Cuerpos de las deleciones, `(secuencia, inicio, fin exclusivo, copia)`.
    deletions: Vec<(usize, usize, usize, u32)>,
    max_deletion: usize,
}

/// El envoltorio de cada variante pequeña: los tramos de registro (sitios con
/// su ancla; microsatélite con su ancla y el tracto) unidos cuando comparten
/// bases, y los loci de la matriz solo adyacentes, que la regla de la
/// inserción justo antes del ancla puede juntar. Un locus empieza donde
/// empezaría el más a la izquierda de sus sitios alineado como lo alinea el
/// escritor de la verdad: lo suministrado con genotipos por copia (la forma
/// 2) no tiene que venir normalizado, y un `1009 TT>T` en una tira de T sale
/// en el ancla de la tira (hallazgo de la revisión de la entrega 6). Los
/// registros de microsatélite no se alinean. Lo solo adyacente con un
/// microsatélite no se une: la regla de la inserción justo antes del ancla
/// no junta registros de microsatélite. Devuelve `(secuencia, inicio, fin,
/// miembros)` en orden.
fn envelopes(
    matrix: &Matrix,
    repeats: &[Microsatellite],
    reference: &Reference,
) -> Vec<(usize, usize, usize, Vec<Small>)> {
    let mut items: Vec<(usize, usize, usize, Small)> = matrix
        .spans()
        .into_iter()
        .zip(&matrix.loci)
        .enumerate()
        .map(|(index, ((seq, start, end), locus))| {
            let bases = &reference.sequences[seq].bases;
            let leftmost = matrix.sites[locus.first..locus.last]
                .iter()
                .map(|site| {
                    normalize(
                        bases,
                        site.pos,
                        vec![site.reference.clone(), site.alternate.clone()],
                    )
                    .0
                })
                .min()
                .unwrap_or(start);
            (seq, start.min(leftmost), end, Small::Locus(index as u32))
        })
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
                    && matches!(small, Small::Locus(_))
                    && matches!(cluster.3.last(), Some(Small::Locus(_)))))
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
    /// Prepara el plan de `svs` (en el orden de [`draw`]) sobre la matriz y
    /// los microsatélites ya clasificados.
    #[must_use]
    pub fn new(
        svs: Vec<Structural>,
        matrix: &Matrix,
        repeats: &[Microsatellite],
        reference: &Reference,
    ) -> Self {
        let clusters = envelopes(matrix, repeats, reference);
        let mut by_small = Vec::new();
        for structural in &svs {
            let (seq, zone_start, zone_end) =
                (structural.seq, structural.anchor, structural.last() + 1);
            let first = clusters.partition_point(|c| (c.0, c.2) <= (seq, zone_start));
            for (_, start, end, members) in clusters[first..]
                .iter()
                .take_while(|c| c.0 == seq && c.1 < zone_end)
            {
                if structural.class == Class::TandemDuplication
                    && *start > structural.anchor
                    && *end <= structural.last()
                {
                    continue;
                }
                let keep_snp_at = (*start == structural.anchor && *end == structural.anchor + 1)
                    .then_some(structural.anchor);
                for small in members {
                    by_small.push(Cancel {
                        small: *small,
                        copy: structural.copy,
                        keep_snp_at: match small {
                            Small::Locus(_) => keep_snp_at,
                            Small::Repeat(_) => None,
                        },
                    });
                }
            }
        }
        by_small.sort_unstable();
        by_small.dedup();
        let mut by_copy = by_small.clone();
        by_copy.sort_unstable_by_key(|c| (c.copy, c.small));
        let mut deletions: Vec<(usize, usize, usize, u32)> = svs
            .iter()
            .filter(|s| s.class == Class::Deletion)
            .map(|s| (s.seq, s.anchor + 1, s.last() + 1, s.copy))
            .collect();
        deletions.sort_unstable();
        let max_deletion = deletions.iter().map(|d| d.2 - d.1).max().unwrap_or(0);
        let mut by_copy_svs: Vec<usize> = (0..svs.len()).collect();
        by_copy_svs.sort_by_key(|&i| (svs[i].copy, svs[i].seq, svs[i].anchor));
        Self {
            svs,
            by_copy_svs,
            by_small,
            by_copy,
            deletions,
            max_deletion,
        }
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
    /// posición.
    pub fn of_copy(&self, copy: u32) -> impl Iterator<Item = &Structural> {
        let first = self
            .by_copy_svs
            .partition_point(|&i| self.svs[i].copy < copy);
        self.by_copy_svs[first..]
            .iter()
            .map(|&i| &self.svs[i])
            .take_while(move |s| s.copy == copy)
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
    /// alelo pasa a 0. Devuelve cuántos alelos distintos de la referencia
    /// anuló.
    pub fn cancel_column(&self, small: Small, matrix: &Matrix, column: &mut [u8]) -> u64 {
        let first = self.by_small.partition_point(|c| c.small < small);
        let mut cancelled = 0;
        for cancel in self.by_small[first..]
            .iter()
            .take_while(|c| c.small == small)
        {
            let allele = &mut column[cancel.copy as usize];
            if let Small::Locus(locus) = small
                && Self::keeps(matrix, locus, *allele, cancel.keep_snp_at)
            {
                continue;
            }
            cancelled += u64::from(*allele > 0);
            *allele = 0;
        }
        cancelled
    }

    /// Lo mismo para las copias `first_copy..first_copy + ploidy` de un
    /// individuo: `matrix_alleles` lleva un byte por locus y copia (locus a
    /// locus) y `repeat_alleles`, uno por microsatélite y copia, que pasa a
    /// `None` si su copia lo anula (entonces no se aplica ni se coloca).
    pub fn cancel_individual(
        &self,
        matrix: &Matrix,
        first_copy: u32,
        ploidy: usize,
        matrix_alleles: &mut [u8],
        repeat_alleles: &mut [Option<u8>],
    ) {
        let start = self.by_copy.partition_point(|c| c.copy < first_copy);
        for cancel in self.by_copy[start..]
            .iter()
            .take_while(|c| (c.copy as usize) < first_copy as usize + ploidy)
        {
            let local = (cancel.copy - first_copy) as usize;
            match cancel.small {
                Small::Locus(locus) => {
                    let allele = &mut matrix_alleles[locus as usize * ploidy + local];
                    if !Self::keeps(matrix, locus, *allele, cancel.keep_snp_at) {
                        *allele = 0;
                    }
                }
                Small::Repeat(repeat) => repeat_alleles[repeat as usize * ploidy + local] = None,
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
            .map(|d| d.3)
    }

    /// Los registros estructurales, en orden y con los idénticos de varias
    /// copias fundidos en uno. `duplicated[i]` es el cuerpo, con los cambios
    /// de su copia, de la duplicación explícita `i` de [`Plan::svs`].
    #[must_use]
    pub fn records(&self, reference: &Reference, duplicated: &[Option<Vec<u8>>]) -> Vec<SvRecord> {
        let mut records: Vec<SvRecord> = self
            .svs
            .iter()
            .enumerate()
            .map(|(index, structural)| {
                let bases = &reference.sequences[structural.seq].bases;
                let (p, e) = (structural.anchor, structural.last());
                let explicit = structural.is_explicit();
                let mut record = SvRecord {
                    seq: structural.seq,
                    pos: p,
                    reference: vec![bases[p]],
                    alternate: structural.class.symbol().to_vec(),
                    svtype: structural.class.code(),
                    svlen: structural.length,
                    end: (!explicit).then_some(e + 1),
                    copy_number: (structural.class == Class::TandemDuplication)
                        .then_some(structural.copies),
                    carriers: vec![structural.copy],
                };
                if explicit {
                    let (start, end, bases_new) =
                        structural.replacement(bases, duplicated[index].as_deref());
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
            draw: crate::matrix::Draw::Fixed(Vec::new()),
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
        let records = plan.records(&reference, &vec![None; svs.len()]);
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
        let records = plan.records(&reference, &[None, None, None]);
        let summary: Vec<(usize, Vec<u32>)> = records
            .iter()
            .map(|r| (r.svlen, r.carriers.clone()))
            .collect();
        assert_eq!(summary, [(1200, vec![0]), (1300, vec![1, 2])]);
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
                &format!("{LIST_HEADER}\n{body}"),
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
        let records = plan.records(&reference, &[None, None, None]);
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
                        ClassConfig {
                            mean: *mean,
                            min_length: 50,
                            max_length,
                            copies: if *class == Class::TandemDuplication {
                                3
                            } else {
                                1
                            },
                        },
                    )
                })
                .collect(),
            list: None,
        }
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
}
