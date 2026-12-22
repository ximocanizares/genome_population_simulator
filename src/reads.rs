//! Lecturas Illumina pareadas con el perfil técnico PE150, sin PCR o con ella
//! ([`crate::pcr`]).
//!
//! El perfil (`resources/f4/gps-hiseqx-pcrfree-pe150-v1.json`) fija la
//! longitud de lectura, el inserto normal truncado y la curva de calidad por
//! ciclo de cada compañera; el modelo de error se trasplanta de
//! `src/error_quality.rs` de la etiqueta `v0.2.0-alfa-f5`: probabilidad de
//! error `10^(−Q/10)` por base, sustitución uniforme entre las otras tres y
//! una N de la plantilla que sale como `N` con calidad 0 sin gastar azar.
//!
//! **Calidades variables** (F1-LEC-02 desde E8b): la calidad de cada base es
//! la de la curva en su ciclo más un desplazamiento **de la lectura** y otro
//! **de la base**, los dos normales redondeados al entero
//! ([`QualitySpread`]), llevada al nivel más cercano de los siete que
//! escribe un HiSeq X ([`QUALITY_LEVELS`]); el error de la base se sortea
//! con **su** nivel. El desplazamiento de la base lleva una corrección por
//! valor de la curva, calculada al construir el muestreador sin azar, para
//! que el error medio esperado de cada ciclo sea el de la curva,
//! `10^(−curva/10)` ([`VariableQuality`]). Con las dos desviaciones en 0 no
//! se gasta azar, ni se agrupa ni se corrige: sale la curva fija de antes,
//! byte a byte. Una `N` sigue saliendo con calidad 0 sin gastar azar, y las
//! calidades varían también sin errores.
//!
//! El inserto se sortea **sin rechazo**: la distribución discreta del normal
//! redondeado y truncado a `[mínimo, máximo]`, multiplicada por las posiciones
//! en que cabe cada longitud, se recorre por inversión con un solo uniforme.
//! El programa viejo sorteaba por rechazo y cerca del mínimo podía necesitar
//! millones de intentos por pareja.
//!
//! Cada lectura lleva en el nombre su **origen verdadero**:
//! `individuo:copia:secuencia:inicio_R1:hebra_R1:inicio_R2:hebra_R2:pareja`,
//! con los inicios en base 1 sobre el haplotipo (la base más a la izquierda
//! que cubre la lectura) y la hebra `+` o `-`. Las dos compañeras comparten
//! nombre, como piden los alineadores. Con PCR el nombre lleva un noveno
//! campo, la **familia** de duplicados: el número de su primera pareja. Las
//! parejas de una familia salen de la misma molécula (copia, secuencia e
//! inicios iguales), son consecutivas y cada una sortea su hebra, su
//! tartamudeo de base y sus errores.
//!
//! Con **tartamudeo** ([`crate::stutter`]), la molécula puede ganar o perder
//! unidades de un microsatélite antes de leerse; R1 y R2 salen de la misma
//! molécula. El nombre sigue diciendo dónde empieza y acaba la molécula en el
//! haplotipo: el inicio de la lectura izquierda y el de la derecha contado
//! desde el final del fragmento, como sin tartamudeo.
//!
//! Con **quimeras** (F1-LEC-08; trasplante de `src/chimera.rs` de la etiqueta
//! `v0.2.0-alfa-f5`, DTC-084), cada molécula se vuelve quimera con la tasa
//! pedida: conserva su prefijo de `b` bases (`b` uniforme en `1..L−1`, con
//! `L` el inserto) y le pega un segundo trozo de `L − b` bases en orientación
//! directa, elegido uniformemente entre todos los inicios válidos de las
//! plantillas del individuo (cualquier copia y secuencia; en la misma
//! plantilla, sin solapar ni tocar el primer trozo). Si no hay ninguno, la
//! molécula queda sin quimera y se cuenta. Se decide por molécula: con PCR,
//! los duplicados de una familia heredan la quimera. El nombre lleva un
//! campo más, el último: `-`, o `copia,secuencia,inicio,unión` del segundo
//! trozo (inicio en base 1 en su haplotipo; `unión` es `b`, las bases del
//! primer trozo). Los campos de inicio no cambian: siguen diciendo dónde
//! empieza y acaba la molécula contada en el haplotipo del primer trozo,
//! como sin quimera, de modo que `L` es la distancia entre los dos inicios
//! más una lectura y la molécula entera se reconstruye desde el nombre.
//!
//! Los tractos de cada trozo se buscan en la plantilla de la que sale ese
//! trozo (caso límite 48); el tartamudeo clonal heredado de la PCR, solo en
//! los del primero. Todo el azar de una pareja quimérica (tartamudeo y
//! errores) sale de su propio flujo (ámbito `chimera`); los flujos
//! compartidos avanzan como si la molécula no fuera quimera (se sortea la
//! pareja que habría salido y se descarta), de modo que activar las quimeras
//! no cambia ninguna pareja no quimérica.

use std::fmt::Write as _;
use std::io::{self, Write};

use serde::Deserialize;

use crate::pcr::{
    GC_MAX_ATTEMPTS, Lineage, LineageTract, MAX_FAMILY_SIZE, PcrModel, PcrStats,
    composition_factor, family_size_weights, gc_fraction, resolve_lineage,
};
use crate::rng::{WordSource, bernoulli, categorical, open_unit, uniform_below};
use crate::stutter::{
    InheritedSteps, StutterEvent, StutterModel, StutterStats, TractSpan, longest_run,
    stutter_fragment_recording,
};

const PROFILE_JSON: &str = include_str!("../resources/f4/gps-hiseqx-pcrfree-pe150-v1.json");

/// Inserto: normal de media y desviación dadas, redondeado al entero y
/// truncado a `[min, max]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InsertModel {
    pub mean: f64,
    pub sd: f64,
    pub min: usize,
    pub max: usize,
}

/// Tramo lineal de la curva de calidad, en ciclos base 1 cerrados.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq)]
pub struct QualitySegment {
    pub first_cycle: usize,
    pub last_cycle: usize,
    pub first_phred: u8,
    pub last_phred: u8,
}

/// Desviaciones típicas, en unidades Phred, de los dos desplazamientos que
/// se suman a la curva: uno por lectura y otro por base (F1-LEC-02 desde
/// E8b). Con las dos en 0, la curva fija.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QualitySpread {
    pub read_sd: f64,
    pub base_sd: f64,
}

impl QualitySpread {
    /// Por omisión: 1,5 por lectura y 2,5 por base (desviación total de
    /// unos 2,9 Phred antes de llevar la calidad a su nivel; el error medio
    /// de cada ciclo lo conserva la corrección de [`VariableQuality`]).
    pub const DEFAULT: Self = Self {
        read_sd: 1.5,
        base_sd: 2.5,
    };
    /// La curva fija de antes de E8b.
    pub const NONE: Self = Self {
        read_sd: 0.0,
        base_sd: 0.0,
    };
    /// Desviación máxima que admite la configuración.
    pub const MAX_SD: f64 = 10.0;
    /// Desviación positiva mínima que admite la configuración: por debajo,
    /// el desplazamiento de la base no tiene anchura, el error esperado va a
    /// escalones y la corrección del error medio no cumple su tolerancia
    /// (10^−7). 0 exacto sí vale: es la curva fija, o la mezcla de dos
    /// valores en la base.
    pub const MIN_SD: f64 = 0.01;

    /// Si alguna desviación es positiva.
    #[must_use]
    pub fn varies(self) -> bool {
        self.read_sd > 0.0 || self.base_sd > 0.0
    }
}

/// Los niveles de calidad que se escriben con calidades variables: los que
/// se observan en los FASTQ de un HiSeq X (`#`, `-`, `7`, `<`, `A`, `F` y
/// `J`). Es una aproximación a los niveles observados, no la tabla de
/// Illumina. 0 queda para las `N`.
pub const QUALITY_LEVELS: [u8; 7] = [2, 12, 22, 27, 32, 37, 41];

/// **El nivel de una calidad entera**: el más cercano de
/// [`QUALITY_LEVELS`], con los empates (7, 17 y 39) hacia el nivel de
/// arriba; lo que queda por debajo de 2 o por encima de 41 va al nivel
/// extremo. En tramos: hasta 6 → 2; 7 a 16 → 12; 17 a 24 → 22; 25 a 29 →
/// 27; 30 a 34 → 32; 35 a 38 → 37; desde 39 → 41.
#[must_use]
pub fn quality_level(phred: i32) -> u8 {
    match phred {
        ..=6 => 2,
        7..=16 => 12,
        17..=24 => 22,
        25..=29 => 27,
        30..=34 => 32,
        35..=38 => 37,
        _ => 41,
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ReadProfile {
    pub id: String,
    pub read_length: usize,
    pub insert: InsertModel,
    pub r1: Vec<QualitySegment>,
    pub r2: Vec<QualitySegment>,
    pub quality_spread: QualitySpread,
}

#[derive(Deserialize)]
struct ProfileFile {
    profile_id: String,
    read: ProfileRead,
    insert: ProfileInsert,
    quality: ProfileQuality,
}

#[derive(Deserialize)]
struct ProfileRead {
    common_length_bases: usize,
}

#[derive(Deserialize)]
struct ProfileInsert {
    mean_bases: f64,
    standard_deviation_bases: f64,
    minimum_bases: usize,
    maximum_bases: usize,
}

#[derive(Deserialize)]
struct ProfileQuality {
    r1: Vec<QualitySegment>,
    r2: Vec<QualitySegment>,
}

impl ReadProfile {
    /// El perfil PE150 del recurso.
    #[must_use]
    pub fn pe150() -> Self {
        let file: ProfileFile =
            serde_json::from_str(PROFILE_JSON).expect("the bundled PE150 profile is valid JSON");
        Self {
            id: file.profile_id,
            read_length: file.read.common_length_bases,
            insert: InsertModel {
                mean: file.insert.mean_bases,
                sd: file.insert.standard_deviation_bases,
                min: file.insert.minimum_bases,
                max: file.insert.maximum_bases,
            },
            r1: file.quality.r1,
            r2: file.quality.r2,
            quality_spread: QualitySpread::DEFAULT,
        }
    }

    /// El último ciclo que cubren las dos curvas.
    #[must_use]
    pub fn max_read_length(&self) -> usize {
        let last = |curve: &[QualitySegment]| curve.iter().map(|s| s.last_cycle).max();
        last(&self.r1).min(last(&self.r2)).unwrap_or(0)
    }
}

/// Phred del ciclo `cycle` (base 1) por interpolación lineal redondeada al
/// entero, con el empate hacia arriba.
#[must_use]
pub fn phred_at(curve: &[QualitySegment], cycle: usize) -> Option<u8> {
    let segment = curve
        .iter()
        .find(|segment| (segment.first_cycle..=segment.last_cycle).contains(&cycle))?;
    let span = (segment.last_cycle - segment.first_cycle) as i64;
    if span == 0 {
        return Some(segment.first_phred);
    }
    let offset = (cycle - segment.first_cycle) as i64;
    let numerator = i64::from(segment.first_phred) * span
        + (i64::from(segment.last_phred) - i64::from(segment.first_phred)) * offset;
    u8::try_from((2 * numerator + span) / (2 * span)).ok()
}

/// Lo que se publica de las lecturas de un individuo.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ReadStats {
    pub pairs: u64,
    pub bases: u64,
    pub errors: u64,
    pub stutter: StutterStats,
    pub pcr: PcrStats,
    pub chimera: ChimeraStats,
    /// Parejas sorteadas con bases de cada plantilla, en el orden de las
    /// plantillas: la del nombre de la pareja y, en una quimera, también la
    /// de su segundo trozo (una vez si es la misma). El segundo trozo es el
    /// final de la molécula, así que siempre sale en una lectura. Vacío si no
    /// se sorteó ninguna. De aquí sale la lista de secuencias de cobertura
    /// cero de `scenario.json` (caso límite 40). *Corregido por decisión del
    /// responsable del 15/11/2026* (opción (a) del hallazgo B-1 de la
    /// revisión de la versión 0.5.0; caso límite 132): antes solo contaba la
    /// plantilla del primer trozo, y una secuencia que solo salía en segundos
    /// trozos figuraba como sin cobertura aunque hubiera lecturas con sus
    /// bases.
    pub pairs_by_template: Vec<u64>,
}

/// Recuentos de las quimeras de un individuo (solo con quimeras activas).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ChimeraStats {
    /// Moléculas en las que se decidió: una por pareja sin PCR, una por
    /// familia con ella.
    pub molecules: u64,
    /// Moléculas quiméricas formadas.
    pub formed: u64,
    /// Parejas que salen de una molécula quimérica, duplicados incluidos.
    pub pairs: u64,
    /// Moléculas elegidas para quimera sin ningún sitio para el segundo
    /// trozo: quedan sin quimera (caso límite 48b).
    pub not_formed: u64,
}

/// La quimera de una molécula: el primer trozo es su prefijo de `junction`
/// bases y el segundo empieza en `start` (base 0) de la plantilla `index`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Chimera {
    junction: usize,
    index: usize,
    start: usize,
}

/// Una copia de una secuencia de la que se pueden sacar lecturas, con sus
/// microsatélites en coordenadas del haplotipo, ordenados.
pub struct Template<'a> {
    pub copy: usize,
    pub sequence: &'a str,
    pub bases: &'a [u8],
    pub tracts: &'a [TractSpan<'a>],
}

/// **La tabla de tartamudeo** de un individuo (F1-LEC-11): por plantilla y
/// por tracto suyo (en el orden de [`Template::tracts`]), la secuencia de la
/// referencia y la base de anclaje, en base 1, de su microsatélite; y dónde
/// se escriben las filas.
pub struct StutterTable<'a> {
    pub anchors: &'a [Vec<(&'a str, usize)>],
    pub out: &'a mut dyn Write,
}

/// La cabecera de la tabla de tartamudeo (F1-LEC-11). `tract_end`, la última
/// base del tracto en base 1, desde la versión 0.5.1 (decisión del
/// responsable del 15/11/2026, opción (a) del hallazgo B-2 de la revisión de
/// la versión 0.5.0; caso límite 133).
pub const STUTTER_TABLE_HEADER: &str = "pair\tfamily\tpiece\tcopy\tsequence\ttract_start\t\
                                        tract_end\trepeat_sequence\trepeat_position\tmotif\t\
                                        steps\tclonal_steps\n";

/// Una fila de la tabla antes de escribirla: el trozo (1 o 2), la plantilla
/// y el tracto de esa plantilla, y los pasos.
#[derive(Clone, Copy, Debug)]
struct StutterRow {
    piece: u8,
    template: usize,
    tract: usize,
    steps: i64,
    clonal: i64,
}

/// Tablas de un individuo para sortear parejas sin rechazo.
pub struct PairSampler<'a> {
    templates: &'a [Template<'a>],
    read_length: usize,
    min_insert: usize,
    /// Peso acumulado de cada longitud de inserto: probabilidad × posiciones.
    cumulative: Vec<f64>,
    /// Índice en `cumulative` de la última longitud con peso: la primera
    /// cuyo acumulado llega al total (0 si no hay ninguna).
    last_weighted: usize,
    /// Por longitud, posiciones de inicio acumuladas por plantilla.
    starts: Vec<Vec<u64>>,
    /// Calidad de la curva en cada ciclo de cada compañera.
    qualities: [Vec<u8>; 2],
    /// Umbral de error de cada calidad, de 0 a 255: `10^(−Q/10) × 2^53`.
    thresholds: Vec<f64>,
    /// Las calidades variables; `None` con las dos desviaciones en 0 (la
    /// curva fija).
    variable: Option<VariableQuality>,
    errors: bool,
    stutter: Option<&'a StutterModel>,
    pcr: Option<&'a PcrModel>,
    chimera_rate: Option<f64>,
}

/// La familia de PCR en curso: su molécula, lo que le queda por emitir y la
/// genealogía de sus copias.
struct Family {
    index: usize,
    start: usize,
    insert: usize,
    /// Número de la primera pareja de la familia, que la identifica.
    first_pair: u64,
    remaining: u64,
    next_member: usize,
    lineage: Lineage,
    chimera: Option<Chimera>,
}

/// Los tractos de una molécula original que entran en la genealogía: los que
/// tienen al menos una unidad completa en la molécula y probabilidad por
/// ciclo positiva (con el multiplicador de homopolímeros en 1, un
/// homopolímero no entra: caso límite 46).
#[must_use]
pub fn lineage_tracts(
    pcr: &PcrModel,
    tracts: &[TractSpan<'_>],
    fragment: &[u8],
    fragment_start: usize,
) -> Vec<LineageTract> {
    let fragment_end = fragment_start + fragment.len();
    let first = tracts.partition_point(|tract| tract.end <= fragment_start);
    tracts
        .iter()
        .enumerate()
        .skip(first)
        .take_while(|(_, tract)| tract.start < fragment_end)
        .filter_map(|(index, tract)| {
            let window = &fragment[tract.start.max(fragment_start) - fragment_start
                ..tract.end.min(fragment_end) - fragment_start];
            let (_, run_units) = longest_run(window, tract.motif)?;
            let motif_length = tract.motif.len();
            let probability = pcr.clonal_probability(motif_length, run_units);
            (probability > 0.0).then_some(LineageTract {
                index,
                run_units,
                motif_length,
                probability_bits: probability.to_bits(),
            })
        })
        .collect()
}

const TWO_POW_53: f64 = 9_007_199_254_740_992.0;

/// El nombre de lectura más largo que admiten SAM y BAM (`QNAME`, 254
/// caracteres; F1-LEC-03).
pub const MAX_READ_NAME: usize = 254;

/// Cifras decimales de `n`.
fn digits(n: u64) -> usize {
    n.checked_ilog10().map_or(1, |log| log as usize + 1)
}

impl<'a> PairSampler<'a> {
    #[must_use]
    pub fn new(
        profile: &ReadProfile,
        errors: bool,
        stutter: Option<&'a StutterModel>,
        templates: &'a [Template<'a>],
    ) -> Self {
        let insert = profile.insert;
        let probabilities = insert_probabilities(insert);
        let mut cumulative = Vec::with_capacity(insert.max - insert.min + 1);
        let mut starts = Vec::with_capacity(insert.max - insert.min + 1);
        let mut running = 0.0;
        for (length, probability) in (insert.min..=insert.max).zip(probabilities) {
            let mut prefix = Vec::with_capacity(templates.len());
            let mut total = 0_u64;
            for template in templates {
                total += (template.bases.len() + 1).saturating_sub(length) as u64;
                prefix.push(total);
            }
            running += probability * total as f64;
            cumulative.push(running);
            starts.push(prefix);
        }
        let curve = |curve: &[QualitySegment]| -> Vec<u8> {
            (1..=profile.read_length)
                .map(|cycle| phred_at(curve, cycle).expect("the curve covers every cycle"))
                .collect()
        };
        let thresholds = (0..=u8::MAX)
            .map(|phred| libm::pow(10.0, -f64::from(phred) / 10.0) * TWO_POW_53)
            .collect();
        let qualities = [curve(&profile.r1), curve(&profile.r2)];
        let variable = profile
            .quality_spread
            .varies()
            .then(|| VariableQuality::new(profile.quality_spread, &qualities));
        let last_weighted = cumulative.partition_point(|weight| *weight < running);
        Self {
            templates,
            read_length: profile.read_length,
            min_insert: insert.min,
            cumulative,
            last_weighted,
            starts,
            qualities,
            thresholds,
            variable,
            errors,
            stutter,
            pcr: None,
            chimera_rate: None,
        }
    }

    /// Si alguna longitud de inserto cabe en alguna plantilla.
    #[must_use]
    pub fn can_sample(&self) -> bool {
        self.cumulative.last().is_some_and(|total| *total > 0.0)
    }

    /// Con PCR: familias de duplicados y, si hay tartamudeo, linaje clonal.
    #[must_use]
    pub fn with_pcr(mut self, pcr: &'a PcrModel) -> Self {
        self.pcr = Some(pcr);
        self
    }

    /// Con quimeras a la tasa `rate` por molécula, en `(0, 1]`.
    #[must_use]
    pub fn with_chimeras(mut self, rate: f64) -> Self {
        self.chimera_rate = Some(rate);
        self
    }

    /// **La longitud más larga que puede tener el nombre** (sin la `@`) de
    /// las `pairs` parejas de un individuo llamado `name` (F1-LEC-03,
    /// decidido por el responsable el 14/11/2026; caso límite 103), o 0 si no
    /// sale ninguna. Cada campo numérico con su valor más alto posible, **por
    /// plantilla**: la copia, el identificador de la secuencia y las dos
    /// posiciones con las cifras de la longitud de esa plantilla, en las que
    /// caben el inserto mínimo (de las demás no sale ninguna pareja); la
    /// pareja y la familia, `pairs`; en una quimera, además el segundo trozo
    /// con lo mismo de cualquier plantilla y la unión más larga (el inserto
    /// máximo menos uno). Sumar por separado el identificador más largo y las
    /// cifras de la secuencia más larga rechazaba con varios caracteres de
    /// margen (hallazgo de la revisión de la entrega 9). Es una cota: una
    /// cifra de más solo si ninguna lectura llega a una posición con tantas
    /// cifras como su plantilla. Los campos, en `write_pairs_to`:
    /// `individuo:copia:secuencia:inicio:hebra:inicio:hebra:pareja`, más
    /// `:familia` con PCR y `:-` o `:copia,secuencia,inicio,unión` con
    /// quimeras.
    #[must_use]
    pub fn longest_name(&self, name: &str, pairs: u64) -> usize {
        if pairs == 0 || !self.can_sample() {
            return 0;
        }
        // Copia, secuencia y una posición de cada plantilla.
        let fields = |t: &Template<'_>| {
            digits(t.copy as u64) + t.sequence.len() + digits(t.bases.len() as u64)
        };
        let origin = self
            .templates
            .iter()
            .filter(|t| t.bases.len() >= self.min_insert)
            .map(|t| fields(t) + digits(t.bases.len() as u64))
            .max()
            .unwrap_or(0);
        let pair = digits(pairs);
        let mut longest = name.len() + origin + pair + 9;
        if self.pcr.is_some() {
            longest += pair + 1;
        }
        if self.chimera_rate.is_some() {
            let max_insert = self.min_insert + self.cumulative.len() - 1;
            let junction = digits(max_insert.saturating_sub(1) as u64);
            let piece = self.templates.iter().map(fields).max().unwrap_or(0);
            longest += piece + junction + 4;
        }
        longest
    }

    /// Decide si la molécula `(index, start, insert)` es quimera, con el
    /// flujo de las quimeras: Bernoulli de la tasa, punto de unión y segundo
    /// trozo. Sin quimeras activas no hace nada ni gasta azar.
    fn draw_chimera(
        &self,
        rng: &mut impl WordSource,
        (index, start, insert): (usize, usize, usize),
        stats: &mut ChimeraStats,
    ) -> Option<Chimera> {
        let rate = self.chimera_rate?;
        stats.molecules += 1;
        if !bernoulli(rng, rate) {
            return None;
        }
        if insert < 2 {
            stats.not_formed += 1;
            return None;
        }
        let junction = 1 + uniform_below(rng, insert as u64 - 1) as usize;
        let suffix = insert - junction;
        let first_end = start + junction;
        // Los inicios válidos del segundo trozo, en orden de plantilla y de
        // inicio: `(plantilla, primer inicio, cuántos)`. En la plantilla del
        // primer trozo, solapar o tocar `[start, first_end)` es
        // `inicio ≤ first_end` y `inicio + suffix ≥ start`.
        let mut ranges: Vec<(usize, usize, u64)> = Vec::with_capacity(self.templates.len() + 1);
        for (candidate, template) in self.templates.iter().enumerate() {
            let Some(last) = template.bases.len().checked_sub(suffix) else {
                continue;
            };
            if candidate != index {
                ranges.push((candidate, 0, last as u64 + 1));
                continue;
            }
            if let Some(left_last) = start.checked_sub(suffix + 1) {
                ranges.push((candidate, 0, left_last.min(last) as u64 + 1));
            }
            if first_end < last {
                ranges.push((candidate, first_end + 1, (last - first_end) as u64));
            }
        }
        let total: u64 = ranges.iter().map(|range| range.2).sum();
        if total == 0 {
            stats.not_formed += 1;
            return None;
        }
        let mut drawn = uniform_below(rng, total);
        for (candidate, first, count) in ranges {
            if drawn < count {
                stats.formed += 1;
                return Some(Chimera {
                    junction,
                    index: candidate,
                    start: first + drawn as usize,
                });
            }
            drawn -= count;
        }
        unreachable!("the drawn index lies below the counted candidates")
    }

    /// Sortea una molécula: plantilla, inicio e inserto.
    ///
    /// La longitud es la primera cuyo peso acumulado pasa de `target`, y como
    /// mucho la **última con peso** (`last_weighted`), nunca una de las
    /// longitudes finales que no caben en ninguna plantilla: con una de ellas
    /// se pediría un uniforme entre cero posiciones (sospecha de la revisión
    /// de la versión 0.5.0). Hoy no se puede ejercitar: `open_unit` es como
    /// mucho `1 − 2^−53`, y `(1 − 2^−53) × total`, redondeado, queda siempre
    /// por debajo de `total` (la resta, `total × 2^−53`, es al menos media
    /// unidad del último lugar de `total`, y si es justo media, `total` es una
    /// potencia de 2 y la diferencia es exacta). Con `target < total`, la
    /// longitud elegida tiene peso y el tope no cambia nada: ningún byte de
    /// la salida cambia. Queda como defensa por si cambia el uniforme.
    fn draw_molecule(&self, rng: &mut impl WordSource) -> (usize, usize, usize) {
        let total = *self.cumulative.last().expect("non-empty");
        let target = open_unit(rng) * total;
        let slot = self
            .cumulative
            .partition_point(|cumulative| *cumulative <= target)
            .min(self.last_weighted);
        let insert = self.min_insert + slot;
        let prefix = &self.starts[slot];
        let drawn = uniform_below(rng, *prefix.last().expect("templates"));
        let index = prefix.partition_point(|cumulative| *cumulative <= drawn);
        let start = (drawn - if index == 0 { 0 } else { prefix[index - 1] }) as usize;
        (index, start, insert)
    }

    /// Abre una familia de PCR ([`crate::pcr`]): copias tras los primeros
    /// ciclos, molécula aceptada por composición, tamaño (recortado a las
    /// `left` parejas que quedan) y genealogía.
    fn open_family(
        &self,
        pcr: &PcrModel,
        rng: &mut impl WordSource,
        pcr_rng: &mut impl WordSource,
        left: u64,
        first_pair: u64,
        stats: &mut PcrStats,
    ) -> Family {
        let m = pcr.mean_pairs_per_molecule;
        let early = if pcr.early_cycles == 0 || m == 0.0 {
            1
        } else {
            categorical(pcr_rng, &pcr.early_copies) + 1
        };
        let mut attempt = 0;
        let (molecule, composition) = loop {
            let molecule = self.draw_molecule(rng);
            let (index, start, insert) = molecule;
            let bases = &self.templates[index].bases[start..start + insert];
            let relative = pcr.gc_curve.evaluate(gc_fraction(bases));
            let factor = composition_factor(pcr.efficiency, relative, pcr.cycles);
            attempt += 1;
            if factor == 1.0 || bernoulli(pcr_rng, factor) {
                break (molecule, factor);
            }
            if attempt >= GC_MAX_ATTEMPTS {
                // Agotado el tope se acepta el último intento, y se cuenta.
                stats.gc_exhausted += 1;
                break (molecule, factor);
            }
            stats.gc_rejected += 1;
        };
        let lambda = m * (early as f64 / pcr.mean_early_copies) * composition;
        let drawn = if lambda == 0.0 {
            1
        } else {
            let mut weights = [0.0; MAX_FAMILY_SIZE];
            family_size_weights(lambda, &mut weights);
            categorical(pcr_rng, &weights) as u64 + 1
        };
        let size = drawn.min(left);
        stats.families += 1;
        stats.duplicates += size - 1;
        let (index, start, insert) = molecule;
        let lineage = match self.stutter {
            Some(stutter) => {
                let template = &self.templates[index];
                let fragment = &template.bases[start..start + insert];
                let tracts = lineage_tracts(pcr, template.tracts, fragment, start);
                resolve_lineage(
                    pcr_rng,
                    size as usize,
                    &pcr.divergence,
                    pcr.cycles,
                    &tracts,
                    &stutter.step_weights,
                    insert,
                    self.read_length,
                    stats,
                )
            }
            None => Lineage::default(),
        };
        Family {
            index,
            start,
            insert,
            first_pair,
            remaining: size,
            next_member: 0,
            lineage,
            chimera: None,
        }
    }

    /// Sortea y escribe `pairs` parejas. `name` es el prefijo del nombre (el
    /// individuo); `stutter_rng` es el flujo del tartamudeo de base,
    /// `pcr_rng` el de la PCR y `chimera_rng` el de las quimeras, que solo se
    /// usan con tartamudeo, con PCR y con quimeras.
    ///
    /// Con PCR, cada pareja sale de la molécula de su familia; las de una
    /// familia comparten plantilla, inicio e inserto (los duplicados), y la
    /// quimera si la hay, y cada una sortea su hebra, su tartamudeo de base y
    /// sus errores. El nombre lleva un noveno campo, la **familia**: el
    /// número de su primera pareja. Con quimeras, un campo más al final.
    #[allow(clippy::too_many_arguments)]
    pub fn write_pairs(
        &self,
        rng: &mut impl WordSource,
        stutter_rng: &mut impl WordSource,
        pcr_rng: &mut impl WordSource,
        chimera_rng: &mut impl WordSource,
        name: &str,
        pairs: u64,
        r1: &mut impl Write,
        r2: &mut impl Write,
    ) -> io::Result<ReadStats> {
        self.write_pairs_to(
            rng,
            stutter_rng,
            pcr_rng,
            chimera_rng,
            name,
            pairs,
            &mut MateFiles { r1, r2 },
            None,
        )
    }

    /// Como [`Self::write_pairs`], pero cada pareja terminada va a `sink`,
    /// en orden de pareja, con sus dos registros FASTQ completos (el salto
    /// de índice y la contaminación deciden allí a qué fichero va,
    /// F1-LEC-09). Con `table`, escribe además una fila por pareja y tracto
    /// que tartamudeó en la molécula que se leyó (F1-LEC-11), sin gastar azar:
    /// las lecturas salen idénticas con tabla y sin ella.
    #[allow(clippy::too_many_arguments)]
    pub fn write_pairs_to(
        &self,
        rng: &mut impl WordSource,
        stutter_rng: &mut impl WordSource,
        pcr_rng: &mut impl WordSource,
        chimera_rng: &mut impl WordSource,
        name: &str,
        pairs: u64,
        sink: &mut impl PairSink,
        mut table: Option<&mut StutterTable<'_>>,
    ) -> io::Result<ReadStats> {
        let mut stats = ReadStats::default();
        if pairs == 0 || !self.can_sample() {
            return Ok(stats);
        }
        let length = self.read_length;
        let mut records = [
            Vec::with_capacity(2 * length + 128),
            Vec::with_capacity(2 * length + 128),
        ];
        let mut mate = [Vec::with_capacity(length), Vec::with_capacity(length)];
        let mut quality = Vec::with_capacity(length);
        let mut discarded = [Vec::with_capacity(length), Vec::with_capacity(length)];
        let mut header = String::with_capacity(128);
        let mut family: Option<Family> = None;
        let mut events: Vec<StutterEvent> = Vec::new();
        let mut rows: Vec<StutterRow> = Vec::new();
        let mut line = String::new();
        stats.pairs_by_template = vec![0; self.templates.len()];
        for pair in 1..=pairs {
            let (index, start, insert, member, chimera) = match self.pcr {
                None => {
                    let molecule = self.draw_molecule(rng);
                    let chimera = self.draw_chimera(chimera_rng, molecule, &mut stats.chimera);
                    (molecule.0, molecule.1, molecule.2, None, chimera)
                }
                Some(pcr) => {
                    if family.as_ref().is_none_or(|f| f.remaining == 0) {
                        let mut opened = self.open_family(
                            pcr,
                            rng,
                            pcr_rng,
                            pairs - pair + 1,
                            pair,
                            &mut stats.pcr,
                        );
                        opened.chimera = self.draw_chimera(
                            chimera_rng,
                            (opened.index, opened.start, opened.insert),
                            &mut stats.chimera,
                        );
                        family = Some(opened);
                    }
                    let current = family.as_mut().expect("just opened");
                    current.remaining -= 1;
                    current.next_member += 1;
                    (
                        current.index,
                        current.start,
                        current.insert,
                        Some(current.next_member - 1),
                        current.chimera,
                    )
                }
            };
            let template = &self.templates[index];
            let fragment = &template.bases[start..start + insert];
            let inherited = family.as_ref().zip(member).and_then(|(f, member)| {
                Some(InheritedSteps {
                    tracts: &f.lineage.tracts,
                    net: f.lineage.member(member)?,
                })
            });
            // La molécula que habría salido sin quimera. Con quimera se sortea
            // igual, con los flujos compartidos, y se descarta.
            let mut plain_stutter = StutterStats::default();
            // Solo se anota lo de la molécula que se lee: la descartada de
            // una quimera no da filas.
            let recording = table.is_some() && chimera.is_none();
            events.clear();
            rows.clear();
            let stuttered = self.stutter.and_then(|model| {
                stutter_fragment_recording(
                    model,
                    stutter_rng,
                    fragment,
                    start,
                    template.tracts,
                    length,
                    if chimera.is_some() {
                        &mut plain_stutter
                    } else {
                        &mut stats.stutter
                    },
                    inherited,
                    recording.then_some(&mut events),
                )
            });
            rows.extend(events.iter().map(|event| StutterRow {
                piece: 1,
                template: index,
                tract: event.tract,
                steps: event.steps,
                clonal: event.clonal,
            }));
            let plain: &[u8] = stuttered.as_deref().unwrap_or(fragment);
            let chimeric = chimera.map(|chimera| {
                self.chimeric_molecule(
                    chimera_rng,
                    (index, start, insert),
                    chimera,
                    family.as_ref().zip(member),
                    &mut stats.stutter,
                    table.is_some().then_some(&mut rows),
                )
            });
            let forward = uniform_below(rng, 2) == 0;
            if chimeric.is_some() {
                // Las calidades y los errores de la pareja descartada: mismo
                // consumo del flujo de las lecturas que sin quimera (ninguno
                // sin errores y con la curva fija).
                fill_mates(plain, length, forward, &mut discarded);
                for (which, bases) in discarded.iter_mut().enumerate() {
                    self.observe(rng, which, bases, &mut quality);
                }
            }
            let molecule: &[u8] = chimeric.as_deref().unwrap_or(plain);
            fill_mates(molecule, length, forward, &mut mate);
            let (left, right) = (start + 1, start + insert - length + 1);
            let (first, second) = if forward {
                (left, right)
            } else {
                (right, left)
            };
            let (s1, s2) = if forward { ('+', '-') } else { ('-', '+') };
            header.clear();
            write!(
                header,
                "@{name}:{}:{}:{first}:{s1}:{second}:{s2}:{pair}",
                template.copy, template.sequence
            )
            .expect("writing to a String");
            if let Some(current) = &family {
                write!(header, ":{}", current.first_pair).expect("writing to a String");
            }
            if self.chimera_rate.is_some() {
                match chimera {
                    None => header.push_str(":-"),
                    Some(chimera) => {
                        let source = &self.templates[chimera.index];
                        write!(
                            header,
                            ":{},{},{},{}",
                            source.copy,
                            source.sequence,
                            chimera.start + 1,
                            chimera.junction
                        )
                        .expect("writing to a String");
                        stats.chimera.pairs += 1;
                    }
                }
            }
            header.push('\n');
            for (which, record) in records.iter_mut().enumerate() {
                record.clear();
                record.extend_from_slice(header.as_bytes());
                stats.errors += if chimeric.is_some() {
                    self.observe(chimera_rng, which, &mut mate[which], &mut quality)
                } else {
                    self.observe(rng, which, &mut mate[which], &mut quality)
                };
                record.extend_from_slice(&mate[which]);
                record.extend_from_slice(b"\n+\n");
                record.extend(quality.iter().map(|phred| phred + 33));
                record.push(b'\n');
            }
            sink.pair(&records[0], &records[1])?;
            if let Some(table) = table.as_deref_mut() {
                for row in &rows {
                    let template = &self.templates[row.template];
                    let tract = &template.tracts[row.tract];
                    let (repeat_sequence, repeat_position) = table.anchors[row.template][row.tract];
                    line.clear();
                    write!(line, "{pair}\t").expect("writing to a String");
                    match &family {
                        Some(current) => write!(line, "{}", current.first_pair),
                        None => write!(line, "."),
                    }
                    .expect("writing to a String");
                    // El tracto entero en su haplotipo, en base 1 y cerrado:
                    // `[start, end)` en base 0 es `start + 1 ..= end`.
                    writeln!(
                        line,
                        "\t{}\t{}\t{}\t{}\t{}\t{repeat_sequence}\t{repeat_position}\t{}\t{}\t{}",
                        row.piece,
                        template.copy,
                        template.sequence,
                        tract.start + 1,
                        tract.end,
                        String::from_utf8_lossy(tract.motif),
                        row.steps,
                        row.clonal
                    )
                    .expect("writing to a String");
                    table.out.write_all(line.as_bytes())?;
                }
            }
            stats.pairs += 1;
            stats.pairs_by_template[index] += 1;
            if let Some(chimera) = chimera.filter(|chimera| chimera.index != index) {
                stats.pairs_by_template[chimera.index] += 1;
            }
            stats.bases += 2 * length as u64;
        }
        Ok(stats)
    }

    /// **La molécula quimérica**: el prefijo de `junction` bases de la
    /// molécula `(index, start, insert)` seguido del segundo trozo, con su
    /// tartamudeo (flujo de las quimeras). Los tractos de cada trozo son los
    /// de su propia plantilla, recortados al trozo (caso límite 48); con PCR,
    /// los pasos heredados del linaje de la familia se aplican solo a los
    /// tractos del primer trozo.
    ///
    /// Con `rows`, añade una fila por tracto que tartamudeó, con su trozo, su
    /// plantilla y su índice en ella (F1-LEC-11).
    fn chimeric_molecule(
        &self,
        rng: &mut impl WordSource,
        (index, start, insert): (usize, usize, usize),
        chimera: Chimera,
        family: Option<(&Family, usize)>,
        stats: &mut StutterStats,
        rows: Option<&mut Vec<StutterRow>>,
    ) -> Vec<u8> {
        let first = &self.templates[index];
        let second = &self.templates[chimera.index];
        let suffix = insert - chimera.junction;
        let mut molecule = Vec::with_capacity(insert);
        molecule.extend_from_slice(&first.bases[start..start + chimera.junction]);
        molecule.extend_from_slice(&second.bases[chimera.start..chimera.start + suffix]);
        let Some(model) = self.stutter else {
            return molecule;
        };
        let mut tracts = Vec::new();
        let first_tract = piece_tracts(
            first.tracts,
            start,
            start + chimera.junction,
            0,
            &mut tracts,
        );
        let in_first = tracts.len();
        let second_tract = piece_tracts(
            second.tracts,
            chimera.start,
            chimera.start + suffix,
            chimera.junction,
            &mut tracts,
        );
        // El linaje se resolvió sobre la molécula original: sus índices son
        // de la plantilla del primer trozo y solo valen los que caen en él.
        let (indices, net): (Vec<usize>, Vec<i64>) = family
            .and_then(|(family, member)| {
                let net = family.lineage.member(member)?;
                Some(
                    family
                        .lineage
                        .tracts
                        .iter()
                        .zip(net)
                        .filter(|(tract, _)| (first_tract..first_tract + in_first).contains(tract))
                        .map(|(tract, step)| (tract - first_tract, *step))
                        .unzip(),
                )
            })
            .unwrap_or_default();
        let inherited = (!indices.is_empty()).then_some(InheritedSteps {
            tracts: &indices,
            net: &net,
        });
        let mut events = Vec::new();
        let recording = rows.is_some();
        let stuttered = stutter_fragment_recording(
            model,
            rng,
            &molecule,
            0,
            &tracts,
            self.read_length,
            stats,
            inherited,
            recording.then_some(&mut events),
        );
        if let Some(rows) = rows {
            rows.extend(events.iter().map(|event| {
                let (piece, template, tract) = if event.tract < in_first {
                    (1, index, first_tract + event.tract)
                } else {
                    (2, chimera.index, second_tract + event.tract - in_first)
                };
                StutterRow {
                    piece,
                    template,
                    tract,
                    steps: event.steps,
                    clonal: event.clonal,
                }
            }));
        }
        stuttered.unwrap_or(molecule)
    }

    /// **Calidades y errores de una compañera**: deja en `quality` la
    /// calidad de cada base y aplica los errores de secuenciación; devuelve
    /// cuántos. Con la curva fija, la calidad es la de la curva; con
    /// calidades variables, el nivel ([`quality_level`]) de la curva más el
    /// desplazamiento de la lectura (uno por compañera, sorteado antes de
    /// las bases) y el de la base, con su corrección. Una base que no es `N`
    /// cambia con probabilidad `10^(−Q/10)` de **su** calidad, a una de las
    /// otras tres al azar. Una `N` sale con calidad 0 sin gastar azar. Con
    /// calidades variables, una palabra por compañera (el desplazamiento de
    /// la lectura) y una por base (nivel, error y base sustituta,
    /// [`VariableQuality`]), haya o no errores: con `errors = false` se gasta
    /// lo mismo, y las lecturas solo difieren en las bases cambiadas
    /// (decisión del responsable del 13/11/2026). Con la curva fija, una por
    /// base solo si hay errores, y la sustitución gasta aparte, en el mismo
    /// flujo (la de antes de E8b, byte a byte).
    fn observe(
        &self,
        rng: &mut impl WordSource,
        which: usize,
        bases: &mut [u8],
        quality: &mut Vec<u8>,
    ) -> u64 {
        quality.clear();
        let Some(variable) = &self.variable else {
            return self.observe_fixed(rng, which, bases, quality);
        };
        let rows = variable.rows_for(variable.read.draw(rng));
        let by_cycle = &variable.by_cycle[which];
        let mut errors = 0;
        for (base, curve) in bases.iter_mut().zip(by_cycle) {
            if *base == b'N' {
                quality.push(0);
                continue;
            }
            // Una palabra por base: los 32 bits bajos dan el nivel y los
            // altos, el error y, si lo hay, la base sustituta.
            let word = rng.next_word();
            let row = &rows[*curve];
            let level = row.iter().filter(|t| **t <= word & 0xffff_ffff).count();
            quality.push(QUALITY_LEVELS[level]);
            let high = word >> 32;
            if self.errors && high < variable.error_thresholds[level] {
                // Con error, `high` es uniforme en [0, T), T el umbral del
                // nivel, e independiente del nivel (sale de otros bits): su
                // resto entre 3 elige la base. La decisión de errar no
                // cambia, así que la calibración del error por nivel queda
                // igual; la elección se desvía de 1/3 como mucho en 1/T
                // (T ≈ 339 000 en el nivel 41: menos de 3 en un millón).
                replace(base, (high % 3) as usize);
                errors += 1;
            }
        }
        errors
    }

    /// [`Self::observe`] con la curva fija: la de antes de E8b, byte a byte.
    fn observe_fixed(
        &self,
        rng: &mut impl WordSource,
        which: usize,
        bases: &mut [u8],
        quality: &mut Vec<u8>,
    ) -> u64 {
        let mut errors = 0;
        for (base, curve) in bases.iter_mut().zip(&self.qualities[which]) {
            if *base == b'N' {
                quality.push(0);
                continue;
            }
            quality.push(*curve);
            if !self.errors {
                continue;
            }
            let numerator = (rng.next_word() >> 11) as f64;
            if numerator < self.thresholds[usize::from(*curve)] {
                substitute(rng, base);
                errors += 1;
            }
        }
        errors
    }
}

/// Cambia una base por una de las otras tres, al azar.
fn substitute(rng: &mut impl WordSource, base: &mut u8) {
    replace(base, uniform_below(rng, 3) as usize);
}

/// Cambia una base por la `choice`-ésima (0, 1 o 2) de las otras tres.
fn replace(base: &mut u8, choice: usize) {
    let others: [u8; 3] = match *base {
        b'A' => *b"CGT",
        b'C' => *b"AGT",
        b'G' => *b"ACT",
        _ => *b"ACG",
    };
    *base = others[choice];
}

/// Probabilidad de error de una calidad: `10^(−Q/10)`.
fn error_probability(phred: u8) -> f64 {
    libm::pow(10.0, -f64::from(phred) / 10.0)
}

/// Lo más que se desplaza el centro del desplazamiento de la base al
/// corregir el error medio, en Phred.
const MAX_CORRECTION: f64 = 60.0;

const TWO_POW_32: f64 = 4_294_967_296.0;

/// **Las calidades variables** de un muestreador, en filas listas para
/// sortear con 32 bits.
///
/// El desplazamiento de la lectura se sortea una vez por compañera, con su
/// tabla de 53 bits. Para cada valor `c` de la curva y cada valor `r` de
/// ese desplazamiento hay una **fila**: los umbrales acumulados, sobre
/// 2^32, de los siete niveles de `nivel(c + r + b)`, con `b` el
/// desplazamiento de la base (normal de desviación `base_sd` redondeado,
/// de centro `δ_c`; con `base_sd = 0`, `⌊δ_c⌋` o `⌊δ_c⌋ + 1` con
/// probabilidad la parte fraccionaria). Cada base gasta **una palabra**:
/// sus 32 bits bajos eligen el nivel en la fila y los 32 altos deciden el
/// error, con umbral `round(10^(−Q/10) · 2^32)` (para Q = 41, unos 339 000:
/// la probabilidad se desvía menos de 2·10^−6 en relativo); si yerra, su
/// resto entre 3 elige la base sustituta, sin gastar otra palabra.
///
/// La **corrección** `δ_c` hace que el error esperado de una base con
/// curva `c`, calculado sobre esas mismas filas y umbrales, sea
/// `10^(−c/10)`. Ese error no sube al subir `δ_c`, así que se busca por
/// bisección en `[−60, 60]` hasta que el intervalo mide menos de 10^−12
/// Phred: sin azar, una vez por valor distinto de la curva. Las filas están
/// cuantizadas a 2^−32, así que el error esperado va a saltos, pero tan
/// pequeños que la coincidencia es mejor que 10^−7 en relativo (medido:
/// 4·10^−9 como mucho). Una curva cuyo error queda
/// fuera del alcance de los niveles (`c ≤ 2` o `c ≥ 41`) se queda en el
/// extremo del intervalo.
#[derive(Clone, Debug)]
struct VariableQuality {
    read: OffsetTable,
    /// Primer valor del desplazamiento de la lectura y cuántos hay.
    read_first: i32,
    read_count: usize,
    /// Por valor distinto de la curva, el valor y su corrección.
    corrected: Vec<(u8, f64)>,
    /// Filas: por desplazamiento de la lectura (bloque) y valor de la curva.
    rows: Vec<[u64; 7]>,
    /// Por compañera y ciclo, el índice del valor de su curva.
    by_cycle: [Vec<usize>; 2],
    /// Umbral de error de cada nivel, sobre 2^32.
    error_thresholds: [u64; 7],
}

impl VariableQuality {
    fn new(spread: QualitySpread, curves: &[Vec<u8>; 2]) -> Self {
        let read = OffsetTable::shifted(spread.read_sd, 0.0);
        let read_masses = read.masses();
        let error_thresholds =
            QUALITY_LEVELS.map(|level| (error_probability(level) * TWO_POW_32).round() as u64);
        let mut values: Vec<u8> = Vec::new();
        let by_cycle = curves.clone().map(|curve| {
            curve
                .iter()
                .map(|value| {
                    values.iter().position(|v| v == value).unwrap_or_else(|| {
                        values.push(*value);
                        values.len() - 1
                    })
                })
                .collect()
        });
        let corrected: Vec<(u8, f64)> = values
            .iter()
            .map(|value| {
                let shift = correction(*value, &read_masses, spread.base_sd, &error_thresholds);
                (*value, shift)
            })
            .collect();
        let mut rows = vec![[0; 7]; read_masses.len() * values.len()];
        for (index, (value, shift)) in corrected.iter().enumerate() {
            for (block, (r, _)) in read_masses.iter().enumerate() {
                let (first, masses) = shifted_masses(spread.base_sd, *shift);
                rows[block * values.len() + index] = level_row(*value, *r, (first, &masses));
            }
        }
        Self {
            read_first: read_masses[0].0,
            read_count: read_masses.len(),
            read,
            corrected,
            rows,
            by_cycle,
            error_thresholds,
        }
    }

    /// Las filas de un desplazamiento de la lectura, por valor de la curva.
    fn rows_for(&self, read_offset: i32) -> &[[u64; 7]] {
        let width = self.corrected.len();
        let block = (read_offset - self.read_first) as usize;
        debug_assert!(block < self.read_count);
        &self.rows[block * width..(block + 1) * width]
    }
}

/// La fila de la curva `curve` con desplazamiento de la lectura `read`:
/// umbrales acumulados sobre 2^32 de los siete niveles; el último es 2^32.
fn level_row(curve: u8, read: i32, (first, masses): (i32, &[f64])) -> [u64; 7] {
    let mut row = [0; 7];
    let mut running = 0.0;
    for (k, mass) in masses.iter().enumerate() {
        running += mass;
        let level = quality_level(i32::from(curve) + read + first + k as i32);
        let index = QUALITY_LEVELS
            .iter()
            .position(|l| *l == level)
            .expect("a level");
        row[index] = (running * TWO_POW_32).round() as u64;
    }
    // Los niveles sin ningún valor heredan el umbral del anterior.
    for index in 1..7 {
        row[index] = row[index].max(row[index - 1]);
    }
    row[6] = 1 << 32;
    row
}

/// Error esperado de una base con curva `curve` sobre las filas que se
/// sortean: `Σ_r P(r) Σ_nivel P(nivel | r) · umbral/2^32`.
fn row_error(curve: u8, read: &[(i32, f64)], base_sd: f64, shift: f64, errors: &[u64; 7]) -> f64 {
    let (first, masses) = shifted_masses(base_sd, shift);
    read.iter()
        .map(|(r, p)| {
            let row = level_row(curve, *r, (first, &masses));
            let mut previous = 0;
            let within: f64 = row
                .iter()
                .zip(errors)
                .map(|(threshold, error)| {
                    let mass = (threshold - previous) as f64 / TWO_POW_32;
                    previous = *threshold;
                    mass * *error as f64 / TWO_POW_32
                })
                .sum();
            p * within
        })
        .sum()
}

/// La corrección `δ` del valor `curve` de la curva ([`VariableQuality`]).
fn correction(curve: u8, read: &[(i32, f64)], base_sd: f64, errors: &[u64; 7]) -> f64 {
    let target = error_probability(curve);
    let expected = |shift: f64| row_error(curve, read, base_sd, shift, errors);
    let (mut low, mut high) = (-MAX_CORRECTION, MAX_CORRECTION);
    if expected(low) <= target {
        return low;
    }
    if expected(high) >= target {
        return high;
    }
    while high - low > 1e-12 {
        let middle = 0.5 * (low + high);
        if middle <= low || middle >= high {
            break;
        }
        if expected(middle) > target {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

/// Masas de un desplazamiento entero de centro `shift`: normal de
/// desviación `sd` redondeado al entero, de `⌊shift⌋ − K` a
/// `⌈shift⌉ + K` con `K = ⌈8·sd⌉` (lo que queda fuera no llega a 10^−15),
/// normalizadas; con `sd = 0`, `⌊shift⌋` y `⌊shift⌋ + 1` con probabilidad
/// la parte fraccionaria (uno solo si `shift` es entero). Devuelve el
/// primer valor y las masas.
fn shifted_masses(sd: f64, shift: f64) -> (i32, Vec<f64>) {
    let floor = shift.floor();
    if sd <= 0.0 {
        let fraction = shift - floor;
        let masses = if fraction == 0.0 {
            vec![1.0]
        } else {
            vec![1.0 - fraction, fraction]
        };
        return (floor as i32, masses);
    }
    let bound = (8.0 * sd).ceil() as i32;
    let (first, last) = (floor as i32 - bound, shift.ceil() as i32 + bound);
    let scale = sd * std::f64::consts::SQRT_2;
    // Masa de `[k − 0,5, k + 0,5)` alrededor de `shift`, por la cola más
    // cercana.
    let masses: Vec<f64> = (first..=last)
        .map(|k| {
            let low = (f64::from(k) - 0.5 - shift) / scale;
            let high = (f64::from(k) + 0.5 - shift) / scale;
            if low > 0.0 {
                0.5 * (libm::erfc(low) - libm::erfc(high))
            } else {
                0.5 * (libm::erfc(-high) - libm::erfc(-low))
            }
        })
        .collect();
    let total: f64 = masses.iter().sum();
    (first, masses.iter().map(|m| m / total).collect())
}

/// **Un desplazamiento entero de calidad** con las masas de
/// [`shifted_masses`]. Se sortea por inversión con una palabra; con un solo
/// valor posible no gasta azar. Una tabla guía de 256 casillas da, para los
/// 8 bits altos del uniforme, el primer valor posible, y desde él se avanza:
/// el mismo resultado que la búsqueda binaria, en uno o dos pasos (se
/// sortea una vez por compañera, para el desplazamiento de la lectura; el
/// de cada base sale de filas precalculadas).
#[derive(Clone, Debug, PartialEq)]
struct OffsetTable {
    /// El desplazamiento del primer valor.
    first: i32,
    /// Umbrales acumulados sobre 2^53; el último es 2^53.
    cumulative: Vec<u64>,
    /// Por casilla `j`, el primer índice cuyo umbral pasa de `j × 2^45`.
    guide: Vec<u16>,
}

impl OffsetTable {
    fn shifted(sd: f64, shift: f64) -> Self {
        let (first, masses) = shifted_masses(sd, shift);
        let mut running = 0.0;
        let mut cumulative: Vec<u64> = masses
            .iter()
            .map(|mass| {
                running += mass;
                (running * TWO_POW_53) as u64
            })
            .collect();
        *cumulative.last_mut().expect("at least one value") = 1 << 53;
        let guide = (0..256_u64)
            .map(|bucket| {
                let index = cumulative.partition_point(|c| *c <= bucket << 45);
                u16::try_from(index).expect("far fewer than 65 536 values")
            })
            .collect();
        Self {
            first,
            cumulative,
            guide,
        }
    }

    /// Cada valor con la masa con que se sortea de verdad.
    fn masses(&self) -> Vec<(i32, f64)> {
        let mut previous = 0;
        self.cumulative
            .iter()
            .enumerate()
            .map(|(index, threshold)| {
                let mass = (threshold - previous) as f64 / TWO_POW_53;
                previous = *threshold;
                (self.first + index as i32, mass)
            })
            .collect()
    }

    fn draw(&self, rng: &mut impl WordSource) -> i32 {
        if self.cumulative.len() == 1 {
            return self.first;
        }
        let drawn = rng.next_word() >> 11;
        let mut index = usize::from(self.guide[(drawn >> 45) as usize]);
        while self.cumulative[index] <= drawn {
            index += 1;
        }
        self.first + index as i32
    }
}

/// **Adónde va cada pareja terminada**: recibe sus dos registros FASTQ
/// (cabecera, bases, `+` y calidades), en orden de pareja.
pub trait PairSink {
    fn pair(&mut self, r1: &[u8], r2: &[u8]) -> io::Result<()>;
}

/// Cada compañera a su fichero, tal cual: lo de siempre, sin salto de
/// índice ni contaminación.
pub struct MateFiles<A, B> {
    pub r1: A,
    pub r2: B,
}

impl<A: Write, B: Write> PairSink for MateFiles<A, B> {
    fn pair(&mut self, r1: &[u8], r2: &[u8]) -> io::Result<()> {
        self.r1.write_all(r1)?;
        self.r2.write_all(r2)
    }
}

/// Probabilidad de cada longitud de `min` a `max` del normal redondeado: la
/// masa de `[L − 0,5, L + 0,5)`, calculada por la cola más cercana para no
/// perderla por cancelación. Si todo el intervalo queda tan lejos que la masa
/// no se puede representar, se concentra en la cota más cercana a la media,
/// que es el límite de la distribución truncada.
fn insert_probabilities(insert: InsertModel) -> Vec<f64> {
    let scale = insert.sd * std::f64::consts::SQRT_2;
    let probabilities: Vec<f64> = (insert.min..=insert.max)
        .map(|length| {
            let low = (length as f64 - 0.5 - insert.mean) / scale;
            let high = (length as f64 + 0.5 - insert.mean) / scale;
            if low > 0.0 {
                0.5 * (libm::erfc(low) - libm::erfc(high))
            } else {
                0.5 * (libm::erfc(-high) - libm::erfc(-low))
            }
        })
        .collect();
    if probabilities.iter().any(|p| *p > 0.0) {
        return probabilities;
    }
    let mut concentrated = vec![0.0; probabilities.len()];
    let nearest = if insert.mean <= insert.min as f64 {
        0
    } else {
        concentrated.len() - 1
    };
    concentrated[nearest] = 1.0;
    concentrated
}

/// **La longitud de inserto más corta con peso**: la menor de `[min, max]`
/// cuya probabilidad en el normal redondeado y truncado es representable
/// (mayor que 0), o la cota a la que va toda la masa si ninguna lo es. Una
/// plantilla más corta no da ninguna pareja (F1-LEC-01, aviso de cero
/// parejas).
#[must_use]
pub fn shortest_insert(insert: InsertModel) -> usize {
    let first = insert_probabilities(insert)
        .iter()
        .position(|probability| *probability > 0.0)
        .expect("some insert length always carries the mass");
    insert.min + first
}

/// **La media esperada del inserto** (F1-LEC-01, aviso del inserto): la de la
/// longitud que sortea [`PairSampler`] sobre plantillas de `template_lengths`
/// bases, con el peso de su tabla: la probabilidad de cada longitud del
/// normal redondeado y truncado a `[min, max]` por las posiciones donde cabe
/// en las plantillas (`S − L + 1` en una de `S` bases). Recoge el recorte de
/// una media pedida fuera de los límites o cerca de ellos y el acortamiento
/// en secuencias de pocos cientos de bases. `None` si ninguna longitud con
/// peso cabe en ninguna plantilla: no sale ninguna pareja.
#[must_use]
pub fn expected_insert_mean(insert: InsertModel, template_lengths: &[usize]) -> Option<f64> {
    let mut weight = 0.0;
    let mut moment = 0.0;
    for (length, probability) in (insert.min..=insert.max).zip(insert_probabilities(insert)) {
        let positions: u64 = template_lengths
            .iter()
            .map(|bases| (bases + 1).saturating_sub(length) as u64)
            .sum();
        let mass = probability * positions as f64;
        weight += mass;
        moment += mass * length as f64;
    }
    (weight > 0.0).then(|| moment / weight)
}

/// Pares que corresponden a una cobertura media: `cobertura × longitud
/// haploide / (2 × longitud de lectura)`, redondeado.
#[must_use]
pub fn pair_count(coverage: f64, haploid_length: u64, read_length: usize) -> u64 {
    (coverage * haploid_length as f64 / (2 * read_length) as f64).round() as u64
}

/// Los tractos de `tracts` que caen en `[from, to)` de su plantilla,
/// recortados a ese trozo y trasladados a la molécula, donde el trozo empieza
/// en `offset`. Devuelve el índice en `tracts` del primero que cae.
fn piece_tracts<'t>(
    tracts: &[TractSpan<'t>],
    from: usize,
    to: usize,
    offset: usize,
    out: &mut Vec<TractSpan<'t>>,
) -> usize {
    let first = tracts.partition_point(|tract| tract.end <= from);
    out.extend(
        tracts[first..]
            .iter()
            .take_while(|tract| tract.start < to)
            .map(|tract| TractSpan {
                start: tract.start.max(from) - from + offset,
                end: tract.end.min(to) - from + offset,
                motif: tract.motif,
            }),
    );
    first
}

/// Las dos compañeras de una molécula: la lectura izquierda y la derecha,
/// R1 desde el extremo 5' de la hebra que sale (la directa si `forward`).
fn fill_mates(molecule: &[u8], length: usize, forward: bool, mate: &mut [Vec<u8>; 2]) {
    let left = &molecule[..length];
    let right = &molecule[molecule.len() - length..];
    mate[0].clear();
    mate[1].clear();
    if forward {
        mate[0].extend_from_slice(left);
        reverse_complement_into(right, &mut mate[1]);
    } else {
        reverse_complement_into(right, &mut mate[0]);
        mate[1].extend_from_slice(left);
    }
}

pub(crate) fn reverse_complement_into(bases: &[u8], out: &mut Vec<u8>) {
    out.extend(bases.iter().rev().map(|base| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => *other,
    }));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::RootSeed;
    use crate::rng::tests::Scripted;
    use crate::stutter::{StutterModel, TractSpan};
    use std::collections::{BTreeMap, BTreeSet};

    #[test]
    fn the_bundled_profile_matches_the_specification() {
        let profile = ReadProfile::pe150();
        assert_eq!(profile.read_length, 150);
        assert_eq!(profile.max_read_length(), 150);
        assert_eq!(
            profile.insert,
            InsertModel {
                mean: 350.0,
                sd: 20.0,
                min: 250,
                max: 450
            }
        );
        assert_eq!(phred_at(&profile.r1, 1), Some(36));
        assert_eq!(phred_at(&profile.r1, 150), Some(28));
        assert_eq!(phred_at(&profile.r2, 150), Some(25));
        // 36 + (32 − 36) × 45/90 = 34.
        assert_eq!(phred_at(&profile.r1, 56), Some(34));
    }

    fn parse_name(name: &str) -> (usize, usize, char, usize, char) {
        let fields: Vec<&str> = name.trim_start_matches('@').split(':').collect();
        (
            fields[1].parse().unwrap(),
            fields[3].parse().unwrap(),
            fields[4].chars().next().unwrap(),
            fields[5].parse().unwrap(),
            fields[6].chars().next().unwrap(),
        )
    }

    fn reverse_complement(bases: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        reverse_complement_into(bases, &mut out);
        out
    }

    /// Sin errores, cada lectura es un trozo exacto del haplotipo que dice su
    /// nombre, en la hebra que dice.
    #[test]
    fn without_errors_every_read_is_an_exact_slice_of_its_haplotype() {
        let seed = RootSeed::from_bytes([11; 32]);
        let mut rng = seed.stream("bases", &[]);
        let copies: Vec<Vec<u8>> = (0..2)
            .map(|_| {
                (0..3000)
                    .map(|_| b"ACGT"[uniform_below(&mut rng, 4) as usize])
                    .collect()
            })
            .collect();
        let templates: Vec<Template<'_>> = copies
            .iter()
            .enumerate()
            .map(|(copy, bases)| Template {
                copy: copy + 1,
                sequence: "chr1",
                bases,
                tracts: &[],
            })
            .collect();
        let profile = ReadProfile::pe150();
        let sampler = PairSampler::new(&profile, false, None, &templates);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut seed.stream("reads", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I1",
                500,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        assert_eq!(stats.pairs, 500);
        assert_eq!(stats.errors, 0);
        let (r1, r2) = (
            String::from_utf8(r1).unwrap(),
            String::from_utf8(r2).unwrap(),
        );
        let (l1, l2): (Vec<&str>, Vec<&str>) = (r1.lines().collect(), r2.lines().collect());
        let mut strands = [0, 0];
        let mut inserts = Vec::new();
        for record in 0..500 {
            let name = l1[4 * record];
            assert_eq!(name, l2[4 * record]);
            let (copy, s1, d1, s2, d2) = parse_name(name);
            let haplotype = &copies[copy - 1];
            for (read, start, strand) in
                [(l1[4 * record + 1], s1, d1), (l2[4 * record + 1], s2, d2)]
            {
                let slice = &haplotype[start - 1..start - 1 + 150];
                let expected = if strand == '+' {
                    slice.to_vec()
                } else {
                    reverse_complement(slice)
                };
                assert_eq!(read.as_bytes(), expected, "{name}");
            }
            assert_ne!(d1, d2);
            strands[usize::from(d1 == '-')] += 1;
            inserts.push(s1.max(s2) + 150 - s1.min(s2));
            assert_eq!(l1[4 * record + 3].len(), 150);
        }
        assert!(strands[0] > 200 && strands[1] > 200, "{strands:?}");
        let mean = inserts.iter().sum::<usize>() as f64 / inserts.len() as f64;
        assert!((mean - 350.0).abs() < 3.0, "{mean}");
        assert!(inserts.iter().all(|i| (250..=450).contains(i)));
    }

    /// **La base que sustituye un error se reparte por igual entre las otras
    /// tres**, por los dos caminos: el de las calidades variables (la de
    /// posición `h mod 3`, con `h` los 32 bits altos de la palabra que
    /// decide el error) y el de la curva fija (`substitute`, con su propia
    /// palabra). Con una curva de calidad 3 (la mitad de las bases yerran),
    /// cada base original (A, C, G y T, en lecturas de 150 iguales) acumula
    /// unos 40 000 errores. Cada sustituta sigue una binomial con p = 1/3:
    /// su desviación típica es `√(n · 2/9)`, unos 94, y se exige estar a
    /// menos de 5 (con la semilla fija, el resultado no cambia de una
    /// ejecución a otra). El sesgo de `h mod 3`, como mucho `1/T` con T el
    /// umbral del nivel (más de 10^9 en el nivel 2), queda muy por debajo.
    /// Muere si el error pone siempre la misma base, si solo usa dos o si
    /// alguna sale con otra frecuencia.
    #[test]
    fn a_substituted_base_is_uniform_among_the_other_three() {
        let bases = [b'A'; 400];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        for spread in [QualitySpread::DEFAULT, QualitySpread::NONE] {
            let mut profile = ReadProfile::pe150();
            profile.quality_spread = spread;
            for segment in profile.r1.iter_mut().chain(profile.r2.iter_mut()) {
                segment.first_phred = 3;
                segment.last_phred = 3;
            }
            let sampler = PairSampler::new(&profile, true, None, &templates);
            let mut rng = RootSeed::from_bytes([7; 32]).stream("substitution", &[]);
            let mut quality = Vec::new();
            for original in *b"ACGT" {
                let mut counts: BTreeMap<u8, u64> = BTreeMap::new();
                for _ in 0..1100 {
                    let mut read = [original; 150];
                    sampler.observe(&mut rng, 0, &mut read, &mut quality);
                    for base in read.iter().filter(|b| **b != original) {
                        *counts.entry(*base).or_default() += 1;
                    }
                }
                let errors: u64 = counts.values().sum();
                assert!(errors > 30_000, "{spread:?} {errors}");
                let others: Vec<u8> = b"ACGT".iter().copied().filter(|b| *b != original).collect();
                assert_eq!(
                    counts.keys().copied().collect::<Vec<_>>(),
                    others,
                    "{spread:?} {}",
                    char::from(original)
                );
                let n = errors as f64;
                let sd = (n * 2.0 / 9.0).sqrt();
                for (base, count) in &counts {
                    assert!(
                        (*count as f64 - n / 3.0).abs() < 5.0 * sd,
                        "{spread:?} {}→{}: {count} de {errors}",
                        char::from(original),
                        char::from(*base)
                    );
                }
            }
        }
    }

    /// Caso límite 41: una N de la plantilla sale como `N` con calidad 0 y el
    /// modelo de error no crea N. Por los dos caminos de las calidades: el de
    /// las calidades variables (por omisión) y el de la curva fija (las dos
    /// desviaciones en 0), que tiene su propio tratamiento de la N.
    #[test]
    fn template_n_is_emitted_with_quality_zero_and_errors_never_create_n() {
        for spread in [QualitySpread::DEFAULT, QualitySpread::NONE] {
            template_n_with_spread(spread);
        }
    }

    fn template_n_with_spread(spread: QualitySpread) {
        let bases = [b'N'; 400]
            .iter()
            .chain([b'A'; 400].iter())
            .copied()
            .collect::<Vec<_>>();
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let mut profile = ReadProfile::pe150();
        profile.quality_spread = spread;
        // Una curva de calidad 3 da un error por cada dos bases: muchos.
        for segment in profile.r1.iter_mut().chain(profile.r2.iter_mut()) {
            segment.first_phred = 3;
            segment.last_phred = 3;
        }
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut RootSeed::from_bytes([1; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I",
                300,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        assert!(stats.errors > 10_000, "{spread:?} {stats:?}");
        // Cada base de cada lectura se compara con la de la plantilla en la
        // posición que dice el nombre: N si y solo si la plantilla tiene N, y
        // entonces con calidad 0 (`!`). Muere si el modelo de error toca una
        // N o si la N sale con la calidad de la curva.
        let mut n_seen = 0;
        for (text, mate) in [(r1, 0), (r2, 1)] {
            let text = String::from_utf8(text).unwrap();
            let lines: Vec<&str> = text.lines().collect();
            for record in lines.chunks(4) {
                let (sequence, quality) = (record[1].as_bytes(), record[3].as_bytes());
                let (_, s1, d1, s2, d2) = parse_name(record[0]);
                let (start, strand) = if mate == 0 { (s1, d1) } else { (s2, d2) };
                let slice = &bases[start - 1..start - 1 + 150];
                let template: Vec<u8> = if strand == '+' {
                    slice.to_vec()
                } else {
                    reverse_complement(slice)
                };
                for ((base, phred), expected) in sequence.iter().zip(quality).zip(&template) {
                    assert_eq!(*base == b'N', *expected == b'N', "{spread:?} {}", record[0]);
                    assert_eq!(
                        *phred == b'!',
                        *expected == b'N',
                        "{spread:?} {}",
                        record[0]
                    );
                    n_seen += usize::from(*base == b'N');
                }
            }
        }
        assert!(n_seen > 1000);
        // Una N de la plantilla no gasta azar (F1-LEC-02, punto 4): una
        // lectura toda de N gasta lo mismo que una vacía (con las calidades
        // variables, la palabra del desplazamiento de la lectura; con la
        // curva fija, nada), y una toda de A, al menos una palabra por base
        // (lo que muestra que la cuenta mide algo). Añadido tras la revisión
        // de la versión 0.5.0 (hallazgo B-3): muere si una N gasta una
        // palabra por cualquiera de los dos caminos.
        let words = |read: &mut [u8]| {
            let mut rng = Scripted::new(&[1 << 63; 1000]);
            sampler.observe(&mut rng, 0, read, &mut Vec::new());
            rng.consumed
        };
        let empty = words(&mut []);
        assert_eq!(words(&mut [b'N'; 150]), empty, "{spread:?}");
        assert!(words(&mut [b'A'; 150]) >= empty + 150, "{spread:?}");
        // Las N de las lecturas son exactamente las de la plantilla: con
        // errores en la mitad de las bases A, ninguna se vuelve N.
        let only_a = [b'A'; 800];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &only_a,
            tracts: &[],
        }];
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let mut r1 = Vec::new();
        sampler
            .write_pairs(
                &mut RootSeed::from_bytes([2; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I",
                200,
                &mut r1,
                &mut io::sink(),
            )
            .unwrap();
        let text = String::from_utf8(r1).unwrap();
        assert!(
            text.lines()
                .skip(1)
                .step_by(4)
                .all(|read| !read.contains('N'))
        );
    }

    /// Caso límite 40: una plantilla más corta que el inserto mínimo no da
    /// lecturas ni detiene nada.
    #[test]
    fn a_template_shorter_than_the_minimum_insert_gives_no_pairs() {
        let short = [b'A'; 249];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &short,
            tracts: &[],
        }];
        let sampler = PairSampler::new(&ReadProfile::pe150(), true, None, &templates);
        assert!(!sampler.can_sample());
        let stats = sampler
            .write_pairs(
                &mut RootSeed::from_bytes([2; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I",
                10,
                &mut io::sink(),
                &mut io::sink(),
            )
            .unwrap();
        assert_eq!(stats, ReadStats::default());
    }

    /// Caso límite 139: la media esperada del aviso del inserto usa el peso
    /// de la tabla del muestreador (probabilidad × posiciones), no solo la
    /// probabilidad. Se compara con la media de la propia tabla, sacada de
    /// los saltos del acumulado, con plantillas cortas (donde las posiciones
    /// pesan), una larga y una que no alcanza el inserto mínimo; con la media
    /// tan lejos que toda la masa va a una cota; y sin ninguna longitud que
    /// quepa, `None`. Muere si la media olvida las posiciones o las cuenta
    /// con una de más o de menos. La verdad independiente (los insertos de
    /// los nombres de lectura) está en `tests/cli.rs`.
    #[test]
    fn the_expected_insert_mean_weighs_each_length_like_the_sampler_table() {
        let models = [
            InsertModel {
                mean: 350.0,
                sd: 20.0,
                min: 250,
                max: 450,
            },
            InsertModel {
                mean: 570.0,
                sd: 100.0,
                min: 250,
                max: 450,
            },
            InsertModel {
                mean: 400.0,
                sd: 1.0,
                min: 300,
                max: 310,
            },
        ];
        let lengths = [500, 320, 249, 100_000, 451];
        let sequences: Vec<Vec<u8>> = lengths.iter().map(|&n| vec![b'C'; n]).collect();
        for short_only in [true, false] {
            let used: Vec<&Vec<u8>> = sequences
                .iter()
                .filter(|s| !short_only || s.len() < 1000)
                .collect();
            let templates: Vec<Template<'_>> = used
                .iter()
                .map(|bases| Template {
                    copy: 1,
                    sequence: "s",
                    bases,
                    tracts: &[],
                })
                .collect();
            let template_lengths: Vec<usize> = used.iter().map(|s| s.len()).collect();
            for insert in models {
                let mut profile = ReadProfile::pe150();
                profile.insert = insert;
                let sampler = PairSampler::new(&profile, false, None, &templates);
                let mut previous = 0.0;
                let mut moment = 0.0;
                for (slot, cumulative) in sampler.cumulative.iter().enumerate() {
                    moment += (cumulative - previous) * (insert.min + slot) as f64;
                    previous = *cumulative;
                }
                let table = moment / previous;
                let expected = expected_insert_mean(insert, &template_lengths).unwrap();
                assert!(
                    (expected - table).abs() < 1e-9 * table,
                    "{insert:?} {template_lengths:?}: {expected} {table}"
                );
            }
        }
        // Con solo secuencias cortas y la media por omisión, la esperada
        // baja (en 500 pb, unas σ² / (S − μ) = 2,7 bases): no es la pedida.
        let short = expected_insert_mean(models[0], &[500; 40]).unwrap();
        assert!((short - 347.35).abs() < 0.01, "{short}");
        assert_eq!(expected_insert_mean(models[0], &[249, 100]), None);
    }

    /// Caso límite 42: un inserto truncado cerca del mínimo se sortea sin
    /// rechazo. Con media 250, desviación 1 y mínimo 300 un muestreador por
    /// rechazo necesitaría del orden de 10^500 intentos por pareja; aquí cada
    /// pareja consume un número fijo de palabras (inserto, posición, hebra:
    /// tres con estos tamaños, sin errores). Con la curva fija de calidad
    /// (desde E8b, con las desviaciones en 0), porque las calidades
    /// variables gastan además una palabra por compañera y otra por base.
    ///
    /// Con la media tan lejos que ninguna longitud tiene masa representable,
    /// toda va a la **cota más cercana a la media**: 300 con la media 250 por
    /// debajo del intervalo y 310 con la media 400 por encima (añadido tras
    /// la revisión de la versión 0.5.0, hallazgo B-4: muere si va a la cota
    /// más lejana).
    #[test]
    fn a_truncated_insert_far_in_the_tail_is_sampled_without_rejection() {
        let bases = [b'C'; 1000];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        struct Counting<'a>(crate::rng::LocalRng, &'a mut u64);
        impl WordSource for Counting<'_> {
            fn next_word(&mut self) -> u64 {
                *self.1 += 1;
                self.0.next_word()
            }
        }
        for (mean, nearest) in [(250.0, 300), (400.0, 310)] {
            let mut profile = ReadProfile::pe150();
            profile.insert = InsertModel {
                mean,
                sd: 1.0,
                min: 300,
                max: 310,
            };
            profile.quality_spread = QualitySpread::NONE;
            let mut consumed = 0;
            let sampler = PairSampler::new(&profile, false, None, &templates);
            let mut r1 = Vec::new();
            let mut rng = Counting(
                RootSeed::from_bytes([3; 32]).stream("r", &[]),
                &mut consumed,
            );
            let stats = sampler
                .write_pairs(
                    &mut rng,
                    &mut Scripted::new(&[]),
                    &mut Scripted::new(&[]),
                    &mut Scripted::new(&[]),
                    "I",
                    100,
                    &mut r1,
                    &mut io::sink(),
                )
                .unwrap();
            assert_eq!(stats.pairs, 100);
            assert!(consumed <= 100 * 3 + 5, "{consumed}");
            let text = String::from_utf8(r1).unwrap();
            for name in text.lines().step_by(4) {
                let (_, s1, _, s2, _) = parse_name(name);
                let insert = s1.max(s2) + 150 - s1.min(s2);
                assert_eq!(insert, nearest, "mean {mean}");
            }
        }
    }

    /// La palabra más alta posible sortea la **última longitud de inserto
    /// con peso**, aunque detrás haya longitudes que no caben en ninguna
    /// plantilla (aquí, de 306 a 310 en una plantilla de 305). Sospecha de
    /// la revisión de la versión 0.5.0: con un sorteo igual al peso total, la
    /// última longitud de la tabla no tendría posiciones y el uniforme entre
    /// cero posiciones detendría el programa. **No discrimina el tope de
    /// `draw_molecule`**: como explica su comentario, `open_unit` nunca da un
    /// sorteo igual al total, y esta prueba también pasa sin el tope. Queda
    /// para vigilar el extremo.
    #[test]
    fn the_highest_word_draws_the_last_insert_length_that_fits() {
        let bases = [b'C'; 305];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let mut profile = ReadProfile::pe150();
        profile.insert = InsertModel {
            mean: 305.0,
            sd: 3.0,
            min: 300,
            max: 310,
        };
        let sampler = PairSampler::new(&profile, false, None, &templates);
        assert_eq!(sampler.last_weighted, 5);
        let mut rng = Scripted::new(&[u64::MAX, 0]);
        assert_eq!(sampler.draw_molecule(&mut rng), (0, 0, 305));
    }

    /// Con la curva fija (las dos desviaciones en 0, el modelo de antes de
    /// E8b), los errores son los de la curva, a menos de un 3 %.
    #[test]
    fn realized_error_rate_follows_the_quality_curve() {
        let bases = [b'G'; 5000];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let mut profile = ReadProfile::pe150();
        profile.quality_spread = QualitySpread::NONE;
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let stats = sampler
            .write_pairs(
                &mut RootSeed::from_bytes([4; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I",
                20_000,
                &mut io::sink(),
                &mut io::sink(),
            )
            .unwrap();
        let expected: f64 = (1..=150)
            .map(|cycle| {
                libm::pow(
                    10.0,
                    -f64::from(phred_at(&profile.r1, cycle).unwrap()) / 10.0,
                ) + libm::pow(
                    10.0,
                    -f64::from(phred_at(&profile.r2, cycle).unwrap()) / 10.0,
                )
            })
            .sum::<f64>()
            * 20_000.0;
        let ratio = stats.errors as f64 / expected;
        assert!((ratio - 1.0).abs() < 0.03, "{ratio}");
    }

    /// Caso límite 43: **R1 y R2 ven las mismas unidades**. Con inserto fijo
    /// de 200, lecturas de 150 y un `(CAG)×20` en las bases 60..120, las dos
    /// lecturas cubren el tracto entero; con tasa 1 y los cuatro pasos con
    /// peso, cada molécula resbala, y las dos lecturas muestran el mismo
    /// número de unidades. Muere contra la variante que tartamudea cada
    /// lectura por separado.
    #[test]
    fn both_mates_show_the_same_stuttered_units() {
        let mut bases = b"T".repeat(60);
        bases.extend_from_slice(&b"CAG".repeat(20));
        bases.extend_from_slice(&b"T".repeat(80));
        let tracts = [TractSpan {
            start: 60,
            end: 120,
            motif: b"CAG",
        }];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &tracts,
        }];
        let mut profile = ReadProfile::pe150();
        profile.insert = InsertModel {
            mean: 200.0,
            sd: 1.0,
            min: 200,
            max: 200,
        };
        let model = StutterModel {
            rates: [1.0; 6],
            step_weights: [1.0, 1.0, 1.0, 1.0],
        };
        let sampler = PairSampler::new(&profile, false, Some(&model), &templates);
        let seed = RootSeed::from_bytes([62; 32]);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut seed.stream("reads", &[]),
                &mut seed.stream("stutter", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I",
                400,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        assert_eq!(stats.stutter.applied, 400);
        let (r1, r2) = (
            String::from_utf8(r1).unwrap(),
            String::from_utf8(r2).unwrap(),
        );
        let units = |read: &str, forward: bool| {
            let read = if forward {
                read.as_bytes().to_vec()
            } else {
                reverse_complement(read.as_bytes())
            };
            crate::stutter::longest_run(&read, b"CAG").unwrap().1
        };
        let mut seen = std::collections::BTreeSet::new();
        let (l1, l2): (Vec<&str>, Vec<&str>) = (r1.lines().collect(), r2.lines().collect());
        for record in (0..l1.len()).step_by(4) {
            let (_, _, strand, _, _) = parse_name(l1[record]);
            let forward = strand == '+';
            let one = units(l1[record + 1], forward);
            let two = units(l2[record + 1], !forward);
            assert_eq!(one, two, "{}", l1[record]);
            seen.insert(one);
        }
        assert_eq!(seen.into_iter().collect::<Vec<_>>(), [17, 18, 19, 21]);
    }

    /// **Tasa de tartamudeo realizada, con semilla fija** (regresión de la
    /// entrega 2): una plantilla de 450 bases con un tracto en medio que todo
    /// inserto contiene entero; con la columna sin PCR, un `A×20` (por encima
    /// del tramo medido: factor 1) resbala en el 2,7 % de las moléculas y un
    /// `(CA)×20` en el 1,1 %. Los recuentos con esta semilla se anotan
    /// exactos: cambian si cambia el modelo o su consumo de azar; y caen a
    /// menos de 4 desviaciones de la tasa pedida.
    #[test]
    fn realized_stutter_rate_with_a_fixed_seed() {
        let mut realized = Vec::new();
        for (core, expected) in [(b"A".repeat(20), 0.027), (b"CA".repeat(20), 0.011)] {
            let mut bases = b"GTCGTG".repeat(34)[..200].to_vec();
            bases.extend_from_slice(&core);
            bases.extend_from_slice(&b"TGCGTG".repeat(50)[..450 - bases.len()]);
            let motif = &core[..core.len() / 20];
            let tracts = [TractSpan {
                start: 200,
                end: 200 + core.len(),
                motif,
            }];
            let templates = [Template {
                copy: 1,
                sequence: "s",
                bases: &bases,
                tracts: &tracts,
            }];
            let model = StutterModel {
                rates: crate::stutter::PCR_FREE_RATES,
                step_weights: [0.05, 0.15, 0.6, 0.2],
            };
            let sampler = PairSampler::new(&ReadProfile::pe150(), false, Some(&model), &templates);
            let seed = RootSeed::from_bytes([61; 32]);
            let pairs = 100_000;
            let stats = sampler
                .write_pairs(
                    &mut seed.stream("reads", &[]),
                    &mut seed.stream("stutter", &[]),
                    &mut Scripted::new(&[]),
                    &mut Scripted::new(&[]),
                    "I",
                    pairs,
                    &mut io::sink(),
                    &mut io::sink(),
                )
                .unwrap();
            assert_eq!(stats.stutter.evaluated, pairs);
            let sigma = (pairs as f64 * expected * (1.0 - expected)).sqrt();
            let mean = pairs as f64 * expected;
            assert!(
                (stats.stutter.applied as f64 - mean).abs() < 4.0 * sigma,
                "{} vs {mean}",
                stats.stutter.applied
            );
            realized.push(stats.stutter.applied);
        }
        assert_eq!(realized, [2768, 1144]);
    }

    #[test]
    fn pair_count_rounds_the_requested_coverage() {
        assert_eq!(pair_count(30.0, 1_000_000, 150), 100_000);
        assert_eq!(pair_count(0.0, 1_000_000, 150), 0);
        assert_eq!(pair_count(1.0, 450, 150), 2);
    }

    fn random_bases(seed: u8, length: usize) -> Vec<u8> {
        let mut rng = RootSeed::from_bytes([seed; 32]).stream("bases", &[]);
        (0..length)
            .map(|_| b"ACGT"[uniform_below(&mut rng, 4) as usize])
            .collect()
    }

    fn pcr(fraction: f64, early_cycles: u32) -> PcrModel {
        PcrModel::new(
            fraction,
            10,
            0.9,
            Some(early_cycles),
            crate::pcr::GcCurve::default(),
            None,
        )
        .unwrap()
    }

    /// Las parejas de una semilla fija: nombres y lecturas de R1.
    fn pcr_pairs(
        sampler: &PairSampler<'_>,
        seed: u8,
        pairs: u64,
    ) -> (ReadStats, Vec<String>, Vec<String>) {
        let seed = RootSeed::from_bytes([seed; 32]);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut seed.stream("reads", &[]),
                &mut seed.stream("stutter", &[]),
                &mut seed.stream("pcr", &[]),
                &mut Scripted::new(&[]),
                "I",
                pairs,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        let text = String::from_utf8(r1).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        let names = lines.iter().step_by(4).map(|s| (*s).to_owned()).collect();
        let reads = lines
            .iter()
            .skip(1)
            .step_by(4)
            .map(|s| (*s).to_owned())
            .collect();
        (stats, names, reads)
    }

    /// **Fracción de duplicados realizada frente a la pedida, con semilla
    /// fija** (regresión de la entrega 3). La esperada es `1 − 1/E[K]`, con
    /// `K` el tamaño de familia; calculada aparte (Python, enumerando los
    /// caminos de los primeros ciclos y la Poisson pinzada): sin ciclos
    /// explícitos ni curva la biblioteca es homogénea y vale la pedida; con
    /// tres ciclos explícitos y eficiencia 0,9 la desigualdad de los
    /// primeros ciclos la sube a 0,2080. La realizada cae a menos de 0,005
    /// (unas cuatro desviaciones con 100 000 parejas), lo que separa también
    /// los dos casos de 0,2. Los recuentos con esta semilla se anotan
    /// exactos: cambian si cambia el modelo o su consumo de azar.
    #[test]
    fn realized_duplicate_fraction_with_a_fixed_seed() {
        let bases = random_bases(31, 20_000);
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let profile = ReadProfile::pe150();
        let mut realized = Vec::new();
        for (fraction, early, expected) in [
            (0.2, 0, 0.2),
            (0.2, 3, 0.207_990_226_862_813_5),
            (0.05, 0, 0.05),
        ] {
            let model = pcr(fraction, early);
            let sampler = PairSampler::new(&profile, false, None, &templates).with_pcr(&model);
            let pairs = 100_000;
            let (stats, _, _) = pcr_pairs(&sampler, 32, pairs);
            assert_eq!(stats.pairs, pairs);
            assert_eq!(stats.pcr.families + stats.pcr.duplicates, pairs);
            let fraction_realized = stats.pcr.duplicates as f64 / pairs as f64;
            assert!(
                (fraction_realized - expected).abs() < 0.005,
                "{fraction} {early}: {fraction_realized} vs {expected}"
            );
            realized.push(stats.pcr.duplicates);
        }
        assert_eq!(realized, [19811, 20589, 4936]);
    }

    /// Los duplicados son honestos: sin errores cada lectura, duplicados
    /// incluidos, es el trozo del haplotipo que dice su nombre; las parejas
    /// de una familia son consecutivas, comparten copia, secuencia e inicios
    /// (cada una con su hebra), y el noveno campo es el número de la primera
    /// pareja de la familia.
    #[test]
    fn duplicates_share_their_molecule_and_name_their_family() {
        let copies = [random_bases(41, 3000), random_bases(42, 2500)];
        let templates: Vec<Template<'_>> = copies
            .iter()
            .enumerate()
            .map(|(copy, bases)| Template {
                copy: copy + 1,
                sequence: "chr1",
                bases,
                tracts: &[],
            })
            .collect();
        let model = pcr(0.5, 3);
        let sampler =
            PairSampler::new(&ReadProfile::pe150(), false, None, &templates).with_pcr(&model);
        let (stats, names, reads) = pcr_pairs(&sampler, 43, 2000);
        assert!(stats.pcr.duplicates > 500, "{stats:?}");
        let mut families = std::collections::BTreeMap::new();
        let mut strands = std::collections::BTreeSet::new();
        for (index, (name, read)) in names.iter().zip(&reads).enumerate() {
            let fields: Vec<&str> = name.trim_start_matches('@').split(':').collect();
            assert_eq!(fields.len(), 9, "{name}");
            assert_eq!(fields[7], (index + 1).to_string());
            let (copy, start, strand, start2, _) = parse_name(name);
            let slice = &copies[copy - 1][start - 1..start - 1 + 150];
            let expected = if strand == '+' {
                slice.to_vec()
            } else {
                reverse_complement(slice)
            };
            assert_eq!(read.as_bytes(), expected, "{name}");
            let family: usize = fields[8].parse().unwrap();
            let key = (copy, start.min(start2), start.max(start2));
            let members = families.entry(family).or_insert_with(Vec::new);
            members.push((index + 1, key));
            strands.insert((family, strand));
        }
        assert_eq!(
            families.values().map(Vec::len).sum::<usize>() - families.len(),
            stats.pcr.duplicates as usize
        );
        let mut both_strands = 0;
        for (family, members) in &families {
            assert_eq!(members[0].0, *family);
            for (offset, (pair, key)) in members.iter().enumerate() {
                assert_eq!(*pair, family + offset, "consecutive");
                assert_eq!(*key, members[0].1);
            }
            both_strands +=
                usize::from(strands.contains(&(*family, '+')) && strands.contains(&(*family, '-')));
        }
        assert!(both_strands > 50, "{both_strands}");
    }

    /// **Sesgo por composición**: con una curva que castiga el GC, una
    /// plantilla rica en GC casi no da moléculas (se rechazan, y agotado el
    /// tope se acepta la última y se cuenta); sin PCR da la mitad.
    #[test]
    fn the_composition_curve_thins_gc_rich_molecules() {
        let poor = b"AATT".repeat(600);
        let rich = b"GGCC".repeat(600);
        let templates = [
            Template {
                copy: 1,
                sequence: "poor",
                bases: &poor,
                tracts: &[],
            },
            Template {
                copy: 1,
                sequence: "rich",
                bases: &rich,
                tracts: &[],
            },
        ];
        let mut model = pcr(0.0, 0);
        model.gc_curve = crate::pcr::GcCurve::new(vec![(0.0, 1.0), (1.0, 0.1)]).unwrap();
        let profile = ReadProfile::pe150();
        let rich_share = |sampler: &PairSampler<'_>| {
            let (stats, names, _) = pcr_pairs(sampler, 51, 4000);
            let rich = names.iter().filter(|n| n.contains(":rich:")).count();
            (rich as f64 / names.len() as f64, stats.pcr)
        };
        let (without, none) = rich_share(&PairSampler::new(&profile, false, None, &templates));
        assert!((without - 0.5).abs() < 0.05, "{without}");
        assert_eq!(none, PcrStats::default());
        let sampler = PairSampler::new(&profile, false, None, &templates).with_pcr(&model);
        let (with, stats) = rich_share(&sampler);
        assert!(with < 0.02, "{with}");
        assert!(
            stats.gc_rejected > 3000 && stats.gc_exhausted > 0,
            "{stats:?}"
        );
        assert_eq!(stats.families, 4000);
    }

    /// **El factor de composición entra en la media del tamaño de familia**,
    /// y por eso la curva **baja** la fracción realizada. Con una curva
    /// constante de 0,5 cada molécula tiene `G = ((1 + 0,45)/1,9)^10 = 0,0670`
    /// y la media del tamaño pasa de `m = 0,7614` (lo que da 0,3) a
    /// `m·G = 0,0510`; la fracción esperada, `1 − 1/E[K]`, calculada aparte
    /// (Python, Poisson condicionada y pinzada), es 0,02508. Con 100 000
    /// parejas la realizada cae a menos de 0,005; sin el factor en la media
    /// saldría cerca de 0,3.
    #[test]
    fn the_composition_factor_lowers_the_family_size() {
        let bases = random_bases(91, 20_000);
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let mut model = pcr(0.3, 0);
        model.gc_curve = crate::pcr::GcCurve::new(vec![(0.0, 0.5), (1.0, 0.5)]).unwrap();
        let sampler =
            PairSampler::new(&ReadProfile::pe150(), false, None, &templates).with_pcr(&model);
        let (stats, _, _) = pcr_pairs(&sampler, 92, 100_000);
        let realized = stats.pcr.duplicates as f64 / 100_000.0;
        assert!(
            (realized - 0.025_083_661_406_848_37).abs() < 0.005,
            "{realized}"
        );
        assert!(stats.pcr.gc_exhausted > 0 && stats.pcr.gc_rejected > 0);
    }

    /// Con fracción 0, curva neutra y sin tartamudeo, las lecturas son las
    /// mismas que sin PCR (las moléculas salen del mismo flujo y la PCR no
    /// gasta azar), salvo el campo de la familia, que es la propia pareja.
    #[test]
    fn a_zero_fraction_with_a_neutral_curve_reads_as_without_pcr() {
        let bases = random_bases(61, 5000);
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let profile = ReadProfile::pe150();
        let model = pcr(0.0, 3);
        let (_, plain_names, plain_reads) =
            pcr_pairs(&PairSampler::new(&profile, true, None, &templates), 62, 500);
        let sampler = PairSampler::new(&profile, true, None, &templates).with_pcr(&model);
        let seed = RootSeed::from_bytes([62; 32]);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut seed.stream("reads", &[]),
                &mut seed.stream("stutter", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I",
                500,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        assert_eq!((stats.pcr.families, stats.pcr.duplicates), (500, 0));
        let text = String::from_utf8(r1).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        for (index, record) in lines.chunks(4).enumerate() {
            let pair = index + 1;
            assert_eq!(record[0], format!("{}:{pair}", plain_names[index]));
            assert_eq!(record[1], plain_reads[index]);
        }
    }

    /// **Caso límite 46** por el camino de las lecturas: con el multiplicador
    /// de homopolímeros en 1, un homopolímero no entra en la genealogía y la
    /// PCR no gasta azar (fracción 0 y curva neutra: sin sorteos de familia).
    /// Con 2,5 sí entra y pide azar del flujo de la PCR.
    #[test]
    fn a_homopolymer_fold_of_one_spends_no_pcr_randomness() {
        let mut bases = random_bases(71, 200);
        bases.extend_from_slice(&[b'A'; 15]);
        bases.extend(random_bases(72, 200));
        let tracts = [TractSpan {
            start: 200,
            end: 215,
            motif: b"A",
        }];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &tracts,
        }];
        let silent = StutterModel {
            rates: [0.0; 6],
            step_weights: [0.05, 0.15, 0.6, 0.2],
        };
        let mut profile = ReadProfile::pe150();
        profile.insert = InsertModel {
            mean: 400.0,
            sd: 1.0,
            min: 400,
            max: 400,
        };
        let with_fold = |fold| {
            PcrModel::new(
                0.0,
                10,
                0.9,
                Some(0),
                crate::pcr::GcCurve::default(),
                Some(fold),
            )
            .unwrap()
        };
        let one = with_fold(1.0);
        let fragment = &bases[5..405];
        assert!(lineage_tracts(&one, &tracts, fragment, 5).is_empty());
        let sampler = PairSampler::new(&profile, false, Some(&silent), &templates).with_pcr(&one);
        let run = |sampler: &PairSampler<'_>| {
            sampler.write_pairs(
                &mut RootSeed::from_bytes([73; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I",
                50,
                &mut io::sink(),
                &mut io::sink(),
            )
        };
        let stats = run(&sampler).unwrap();
        assert_eq!(stats.pcr.lineage_slips, 0);
        assert_eq!(stats.stutter.evaluated, 50);
        let fold = with_fold(2.5);
        assert_eq!(lineage_tracts(&fold, &tracts, fragment, 5).len(), 1);
        let sampler = PairSampler::new(&profile, false, Some(&silent), &templates).with_pcr(&fold);
        let spent = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run(&sampler)));
        assert!(
            spent.is_err(),
            "the fold of 2.5 must draw from the PCR stream"
        );
    }

    /// **Tartamudeo clonal heredado**, fixture saturado: un `(CAG)×20` dentro
    /// de toda molécula, tasa de base 0 (solo actúa el linaje), resbalón por
    /// ciclo muy probable y la divergencia forzada al último ciclo: todas las
    /// copias de una familia heredan el linaje entero y muestran las mismas
    /// unidades, que cambian de una familia a otra. Con la divergencia
    /// forzada a 0, las copias son independientes y las familias muestran
    /// varios alelos.
    #[test]
    fn duplicates_inherit_their_lineage_within_the_family() {
        let mut bases = random_bases(81, 70);
        bases.extend_from_slice(&b"CAG".repeat(20));
        bases.extend(random_bases(82, 70));
        let tracts = [TractSpan {
            start: 70,
            end: 130,
            motif: b"CAG",
        }];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &tracts,
        }];
        let silent = StutterModel {
            rates: [0.0; 6],
            step_weights: [0.05, 0.15, 0.6, 0.2],
        };
        let mut profile = ReadProfile::pe150();
        // Inserto de 200: las dos lecturas cubren el tracto entero.
        profile.insert = InsertModel {
            mean: 200.0,
            sd: 1.0,
            min: 200,
            max: 200,
        };
        let mut model = pcr(0.8, 0);
        model.with_pcr[2] = 0.9;
        let alleles_per_family = |divergence: Vec<f64>| {
            let mut model = model.clone();
            model.divergence = divergence;
            let sampler =
                PairSampler::new(&profile, false, Some(&silent), &templates).with_pcr(&model);
            let (stats, names, reads) = pcr_pairs(&sampler, 83, 600);
            assert!(stats.stutter.inherited_applied > 100, "{stats:?}");
            let mut families: std::collections::BTreeMap<
                String,
                std::collections::BTreeSet<usize>,
            > = std::collections::BTreeMap::new();
            for (name, read) in names.iter().zip(&reads) {
                let (_, _, strand, _, _) = parse_name(name);
                let read = if strand == '+' {
                    read.as_bytes().to_vec()
                } else {
                    reverse_complement(read.as_bytes())
                };
                let units = crate::stutter::longest_run(&read, b"CAG").unwrap().1;
                let family = name.rsplit(':').next().unwrap().to_owned();
                families.entry(family).or_default().insert(units);
            }
            let sizes: Vec<usize> = families.values().map(|units| units.len()).collect();
            let distinct: std::collections::BTreeSet<usize> =
                families.values().flatten().copied().collect();
            (sizes, distinct.len())
        };
        let mut last = vec![0.0; 11];
        last[10] = 1.0;
        let (sizes, distinct) = alleles_per_family(last);
        assert!(sizes.iter().all(|alleles| *alleles == 1), "{sizes:?}");
        assert!(distinct > 3, "{distinct}");
        let mut first = vec![0.0; 11];
        first[0] = 1.0;
        let (sizes, _) = alleles_per_family(first);
        assert!(
            sizes.iter().filter(|alleles| **alleles > 1).count() > 20,
            "{sizes:?}"
        );
    }

    // ---- Quimeras (entrega 7b). El oráculo de estas pruebas lee el nombre y
    // rehace la molécula desde las bases de las plantillas con su propio
    // código, sin usar el que construye la quimera.

    /// Lo que dice el nombre de una pareja, leído aparte del programa.
    struct Named {
        copy: usize,
        sequence: String,
        /// Inicio (base 0) de la molécula en la plantilla del primer trozo.
        left: usize,
        insert: usize,
        /// Hebra de R1.
        forward: bool,
        family: Option<String>,
        /// El último campo, tal cual.
        field: String,
        /// `(copia, secuencia, inicio base 0, unión)` del segundo trozo.
        second: Option<(usize, String, usize, usize)>,
    }

    fn parse_chimeric(name: &str, with_pcr: bool) -> Named {
        let fields: Vec<&str> = name.trim_start_matches('@').split(':').collect();
        assert_eq!(fields.len(), if with_pcr { 10 } else { 9 }, "{name}");
        let (one, two): (usize, usize) = (fields[3].parse().unwrap(), fields[5].parse().unwrap());
        let field = (*fields.last().unwrap()).to_owned();
        let second = (field != "-").then(|| {
            let parts: Vec<&str> = field.split(',').collect();
            assert_eq!(parts.len(), 4, "{name}");
            (
                parts[0].parse().unwrap(),
                parts[1].to_owned(),
                parts[2].parse::<usize>().unwrap() - 1,
                parts[3].parse().unwrap(),
            )
        });
        Named {
            copy: fields[1].parse().unwrap(),
            sequence: fields[2].to_owned(),
            left: one.min(two) - 1,
            insert: one.abs_diff(two) + 150,
            forward: fields[4] == "+",
            family: with_pcr.then(|| fields[8].to_owned()),
            field,
            second,
        }
    }

    /// Una ventana de tracto en la molécula: inicio, fin, periodo y si es del
    /// primer trozo.
    type Window = (usize, usize, usize, bool);

    /// Una plantilla de prueba: copia, secuencia, bases y tractos
    /// `(inicio, fin, motivo)`.
    type Plain<'a> = (usize, &'a str, &'a [u8], &'a [(usize, usize, &'a [u8])]);

    fn find<'a>(plain: &'a [Plain<'a>], copy: usize, sequence: &str) -> &'a Plain<'a> {
        plain
            .iter()
            .find(|p| p.0 == copy && p.1 == sequence)
            .expect("a known template")
    }

    /// La molécula sin tartamudeo que dice el nombre y sus ventanas de
    /// tracto en coordenadas de la molécula: `(inicio, fin, periodo, del
    /// primer trozo)`, recortadas a su trozo.
    fn expected_molecule(plain: &[Plain<'_>], named: &Named) -> (Vec<u8>, Vec<Window>) {
        let first = find(plain, named.copy, &named.sequence);
        let (junction, pieces) = match &named.second {
            None => (
                named.insert,
                vec![(first, named.left, named.insert, 0, true)],
            ),
            Some((copy, sequence, start, junction)) => (
                *junction,
                vec![
                    (first, named.left, *junction, 0, true),
                    (
                        find(plain, *copy, sequence),
                        *start,
                        named.insert - junction,
                        *junction,
                        false,
                    ),
                ],
            ),
        };
        assert!((1..=named.insert).contains(&junction));
        let mut molecule = Vec::new();
        let mut windows = Vec::new();
        for (template, from, length, offset, is_first) in pieces {
            molecule.extend_from_slice(&template.2[from..from + length]);
            for (start, end, motif) in template.3 {
                let (low, high) = ((*start).max(from), (*end).min(from + length));
                if low < high {
                    windows.push((
                        low - from + offset,
                        high - from + offset,
                        motif.len(),
                        is_first,
                    ));
                }
            }
        }
        (molecule, windows)
    }

    /// Las moléculas que salen de `molecule` si cada ventana gana o pierde
    /// las unidades enteras que permite `steps(ventana)`, insertando o
    /// borrando al principio de la ventana; de derecha a izquierda, para
    /// que las coordenadas de las demás no se muevan.
    fn candidates(
        molecule: &[u8],
        windows: &[Window],
        steps: &dyn Fn(&Window) -> Vec<i64>,
    ) -> Vec<(Vec<u8>, Vec<i64>)> {
        let mut out = vec![(molecule.to_vec(), Vec::new())];
        for window in windows.iter().rev() {
            let (start, _, period, _) = *window;
            let mut next = Vec::new();
            for (candidate, chosen) in &out {
                for step in steps(window) {
                    let mut changed = candidate.clone();
                    if step > 0 {
                        let unit = changed[start..start + period].to_vec();
                        for _ in 0..step {
                            changed.splice(start..start, unit.iter().copied());
                        }
                    } else {
                        changed.drain(start..start + step.unsigned_abs() as usize * period);
                    }
                    let mut chosen = chosen.clone();
                    chosen.insert(0, step);
                    next.push((changed, chosen));
                }
            }
            out = next;
        }
        out
    }

    type Ends = (Vec<u8>, Vec<u8>);

    /// Los dos extremos de la molécula, en la hebra directa: la lectura
    /// izquierda y la derecha.
    fn ends(named: &Named, read1: &str, read2: &str) -> Ends {
        let (left, right) = if named.forward {
            (read1, read2)
        } else {
            (read2, read1)
        };
        (
            left.as_bytes().to_vec(),
            reverse_complement(right.as_bytes()),
        )
    }

    /// Las parejas de una semilla fija: `(nombre, R1, R2)`.
    fn chimera_pairs(
        sampler: &PairSampler<'_>,
        seed: u8,
        pairs: u64,
    ) -> (ReadStats, Vec<(String, String, String)>) {
        let seed = RootSeed::from_bytes([seed; 32]);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut seed.stream("reads", &[]),
                &mut seed.stream("stutter", &[]),
                &mut seed.stream("pcr", &[]),
                &mut seed.stream("chimera", &[]),
                "I",
                pairs,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        let (r1, r2) = (
            String::from_utf8(r1).unwrap(),
            String::from_utf8(r2).unwrap(),
        );
        let (l1, l2): (Vec<&str>, Vec<&str>) = (r1.lines().collect(), r2.lines().collect());
        let records = (0..l1.len())
            .step_by(4)
            .map(|i| {
                assert_eq!(l1[i], l2[i]);
                (l1[i].to_owned(), l1[i + 1].to_owned(), l2[i + 1].to_owned())
            })
            .collect();
        (stats, records)
    }

    fn fixed_insert(length: usize) -> ReadProfile {
        let mut profile = ReadProfile::pe150();
        profile.insert = InsertModel {
            mean: length as f64,
            sd: 1.0,
            min: length,
            max: length,
        };
        profile
    }

    /// **Caso límite 48**: cada tracto se busca en la plantilla del trozo que
    /// lo contiene. Plantilla `a` (copia 1) con un `(AGC)×10` y plantilla `b`
    /// (copia 2, otra secuencia) con un `(ATCC)×8`; inserto de 200 (las dos
    /// lecturas cubren la molécula entera), tartamudeo de tasa 1 en todos los
    /// motivos (los de 3 y 4 pb no tienen curva: toda ventana con una unidad
    /// completa resbala sin gastar azar en el ensayo) y quimeras de tasa 1.
    /// Cada pareja debe ser la molécula que dice el nombre con **un paso
    /// distinto de cero en cada ventana de tracto** de su trozo (y nada más
    /// cambiado). Hay parejas con el `(ATCC)×8` solo en el segundo trozo y
    /// parejas con el `(AGC)×10` en el primero. Muere contra la variante que
    /// busca los tractos de toda la molécula en la plantilla del primer
    /// trozo: el tracto del segundo trozo no resbala, y un tracto de la
    /// primera plantilla caería sobre bases del segundo trozo que no son
    /// tracto.
    #[test]
    fn each_tract_stutters_in_the_piece_that_contains_it() {
        let mut a = random_bases(101, 600);
        a[250..280].copy_from_slice(&b"AGC".repeat(10));
        let mut b = random_bases(102, 600);
        b[300..332].copy_from_slice(&b"ATCC".repeat(8));
        let ta = [TractSpan {
            start: 250,
            end: 280,
            motif: b"AGC",
        }];
        let tb = [TractSpan {
            start: 300,
            end: 332,
            motif: b"ATCC",
        }];
        let templates = [
            Template {
                copy: 1,
                sequence: "a",
                bases: &a,
                tracts: &ta,
            },
            Template {
                copy: 2,
                sequence: "b",
                bases: &b,
                tracts: &tb,
            },
        ];
        let tracts_a: [(usize, usize, &[u8]); 1] = [(250, 280, b"AGC")];
        let tracts_b: [(usize, usize, &[u8]); 1] = [(300, 332, b"ATCC")];
        let plain: [Plain<'_>; 2] = [(1, "a", &a, &tracts_a), (2, "b", &b, &tracts_b)];
        let model = StutterModel {
            rates: [1.0; 6],
            step_weights: [1.0, 1.0, 1.0, 1.0],
        };
        let profile = fixed_insert(200);
        let sampler =
            PairSampler::new(&profile, false, Some(&model), &templates).with_chimeras(1.0);
        let (stats, records) = chimera_pairs(&sampler, 103, 3000);
        assert_eq!(stats.chimera.formed, 3000);
        let (mut only_second, mut in_first) = (0, 0);
        for (name, read1, read2) in &records {
            let named = parse_chimeric(name, false);
            let (molecule, windows) = expected_molecule(&plain, &named);
            let (left, right) = ends(&named, read1, read2);
            let steps = |window: &Window| -> Vec<i64> {
                let units = (window.1 - window.0) / window.2;
                if units == 0 {
                    return vec![0];
                }
                [-3_i64, -2, -1, 1]
                    .into_iter()
                    .filter(|step| *step > 0 || (step.unsigned_abs() as usize) < units)
                    .collect()
            };
            let matched =
                candidates(&molecule, &windows, &steps)
                    .into_iter()
                    .any(|(candidate, _)| {
                        candidate[..150] == left[..]
                            && candidate[candidate.len() - 150..] == right[..]
                    });
            assert!(matched, "{name}");
            let whole = |w: &&Window| (w.1 - w.0) >= w.2;
            let second_windows = windows.iter().filter(|w| !w.3).filter(whole).count();
            let first_windows = windows.iter().filter(|w| w.3).filter(whole).count();
            let second = named.second.as_ref().unwrap();
            only_second += usize::from(
                second_windows > 0
                    && first_windows == 0
                    && (second.0, second.1.as_str()) == (2, "b"),
            );
            in_first += usize::from(first_windows > 0 && named.copy == 1);
        }
        assert!(
            only_second > 50 && in_first > 50,
            "{only_second} {in_first}"
        );
    }

    /// **Requisito de la PCR y caso límite 85**: los duplicados de una
    /// familia quimérica llevan la misma quimera, y el tartamudeo clonal
    /// heredado solo afecta a los tractos del primer trozo. Plantilla `a`
    /// con un `(CAG)×10` al principio y un `(CAG)×20` más adelante (con
    /// moléculas que empiezan después del primero, el linaje no empieza en
    /// el índice 0 de la plantilla), plantilla `b` con un `(ATCC)×10`;
    /// tartamudeo de base nulo, resbalón clonal muy probable, divergencia
    /// forzada al último ciclo (todas las copias heredan el linaje entero) y
    /// quimeras de tasa 1. Por familia: un solo campo de quimera y una sola
    /// molécula (los extremos de todas las parejas, iguales); esa molécula
    /// es la que dice el nombre con pasos solo en las ventanas del primer
    /// trozo; y hay familias en las que el linaje cambió algo. Muere si la
    /// quimera se sortea por pareja, si los pasos heredados caen en tractos
    /// del segundo trozo (índices sin trasladar al primer trozo o sin
    /// filtrar) o si no se heredan en las moléculas quiméricas.
    #[test]
    fn a_chimeric_family_shares_its_chimera_and_inherits_only_on_the_first_piece() {
        let mut a = random_bases(111, 400);
        a[0..30].copy_from_slice(&b"CAG".repeat(10));
        a[200..260].copy_from_slice(&b"CAG".repeat(20));
        let mut b = random_bases(112, 300);
        b[130..170].copy_from_slice(&b"ATCC".repeat(10));
        let ta = [
            TractSpan {
                start: 0,
                end: 30,
                motif: b"CAG",
            },
            TractSpan {
                start: 200,
                end: 260,
                motif: b"CAG",
            },
        ];
        let tb = [TractSpan {
            start: 130,
            end: 170,
            motif: b"ATCC",
        }];
        let templates = [
            Template {
                copy: 1,
                sequence: "a",
                bases: &a,
                tracts: &ta,
            },
            Template {
                copy: 2,
                sequence: "b",
                bases: &b,
                tracts: &tb,
            },
        ];
        let tracts_a: [(usize, usize, &[u8]); 2] = [(0, 30, b"CAG"), (200, 260, b"CAG")];
        let tracts_b: [(usize, usize, &[u8]); 1] = [(130, 170, b"ATCC")];
        let plain: [Plain<'_>; 2] = [(1, "a", &a, &tracts_a), (2, "b", &b, &tracts_b)];
        let silent = StutterModel {
            rates: [0.0; 6],
            step_weights: [0.05, 0.15, 0.6, 0.2],
        };
        let mut model = pcr(0.8, 0);
        model.with_pcr[2] = 0.9;
        model.divergence = vec![0.0; 11];
        model.divergence[10] = 1.0;
        let profile = fixed_insert(200);
        let sampler = PairSampler::new(&profile, false, Some(&silent), &templates)
            .with_pcr(&model)
            .with_chimeras(1.0);
        let (stats, records) = chimera_pairs(&sampler, 113, 1500);
        assert!(stats.pcr.duplicates > 500, "{stats:?}");
        assert_eq!(stats.chimera.molecules, stats.pcr.families);
        let mut families: BTreeMap<String, Vec<(Named, Ends)>> = BTreeMap::new();
        for (name, read1, read2) in &records {
            let named = parse_chimeric(name, true);
            let (left, right) = ends(&named, read1, read2);
            families
                .entry(named.family.clone().unwrap())
                .or_default()
                .push((named, (left, right)));
        }
        let (mut changed, mut with_second_tract) = (0, 0);
        for members in families.values() {
            let (first, (left, right)) = &members[0];
            for (named, (l, r)) in members {
                assert_eq!(
                    (&named.field, named.left, named.insert),
                    (&first.field, first.left, first.insert)
                );
                assert_eq!((l, r), (left, right), "{}", first.field);
            }
            let (molecule, windows) = expected_molecule(&plain, first);
            let steps = |window: &Window| -> Vec<i64> {
                let units = ((window.1 - window.0) / window.2) as i64;
                if window.3 && units > 0 {
                    (1 - units..=20).collect()
                } else {
                    vec![0]
                }
            };
            let matched: Vec<Vec<i64>> = candidates(&molecule, &windows, &steps)
                .into_iter()
                .filter(|(candidate, _)| {
                    candidate.len() >= 150
                        && candidate[..150] == left[..]
                        && candidate[candidate.len() - 150..] == right[..]
                })
                .map(|(_, chosen)| chosen)
                .collect();
            assert!(!matched.is_empty(), "{}", first.field);
            changed += usize::from(matched.iter().all(|steps| steps.iter().any(|s| *s != 0)));
            with_second_tract += usize::from(windows.iter().any(|w| !w.3 && (w.1 - w.0) >= w.2));
        }
        assert!(changed > 50, "{changed}");
        assert!(with_second_tract > 50, "{with_second_tract}");
    }

    /// **Requisito del recuento**: la fracción realizada de moléculas
    /// quiméricas se acerca a la tasa pedida (0,2), sin PCR (una molécula por
    /// pareja) y con ella (una por familia), a menos de cuatro desviaciones
    /// binomiales; con plantillas largas ninguna queda sin formar. Las parejas
    /// quiméricas contadas son las que lo dicen en el nombre (con PCR, los
    /// duplicados incluidos). Los recuentos con esta semilla se anotan
    /// exactos: cambian si cambia el modelo o su consumo de azar. Con la
    /// curva fija de calidad (desde E8b): los recuentos anotados son los de
    /// la entrega 7b, y las calidades variables mueven el flujo de las
    /// lecturas (y con él las moléculas de las familias de PCR).
    #[test]
    fn realized_chimera_fraction_with_a_fixed_seed() {
        let copies = [random_bases(121, 20_000), random_bases(122, 20_000)];
        let templates: Vec<Template<'_>> = copies
            .iter()
            .enumerate()
            .map(|(copy, bases)| Template {
                copy: copy + 1,
                sequence: "s",
                bases,
                tracts: &[],
            })
            .collect();
        let mut profile = ReadProfile::pe150();
        profile.quality_spread = QualitySpread::NONE;
        let model = pcr(0.3, 3);
        let mut realized = Vec::new();
        for with_pcr in [false, true] {
            let mut sampler = PairSampler::new(&profile, true, None, &templates).with_chimeras(0.2);
            if with_pcr {
                sampler = sampler.with_pcr(&model);
            }
            let (stats, records) = chimera_pairs(&sampler, 123, 40_000);
            let molecules = if with_pcr { stats.pcr.families } else { 40_000 };
            assert_eq!(stats.chimera.molecules, molecules);
            assert_eq!(stats.chimera.not_formed, 0);
            let named = records
                .iter()
                .filter(|(name, _, _)| !name.ends_with(":-"))
                .count();
            assert_eq!(stats.chimera.pairs, named as u64);
            let mean = molecules as f64 * 0.2;
            let sigma = (molecules as f64 * 0.2 * 0.8).sqrt();
            assert!(
                (stats.chimera.formed as f64 - mean).abs() < 4.0 * sigma,
                "{} vs {mean}",
                stats.chimera.formed
            );
            realized.push((stats.chimera.formed, stats.chimera.pairs));
        }
        assert_eq!(realized, [(7875, 7875), (5627, 8157)]);
    }

    /// **Caso límite 88 con un fixture saturado** y caso 48b en pequeño: con
    /// un inserto de 2 la unión es siempre 1 y el segundo trozo mide 1, de
    /// modo que los inicios válidos se cuentan a mano: los 12 de otra copia,
    /// los 12 de otra secuencia de la misma copia (donde 7, 8 y 9 sí valen)
    /// y los 30 de la primera menos los tres que solapan o tocan el primer
    /// trozo (7, 8 y 9), 51 en total. Con 51 000 sorteos, cada uno sale unas
    /// 1000 veces (cuatro desviaciones son unas 125) y ninguno de los
    /// prohibidos. El end-to-end apenas cae justo en el borde del primer
    /// trozo; aquí la mitad de los prohibidos lo son por tocar.
    /// Después, un inserto igual a su única plantilla no deja sitio: la
    /// molécula queda sin quimera y se cuenta, sin pánico.
    #[test]
    fn the_second_piece_is_drawn_uniformly_among_the_valid_starts() {
        let (t0, t1, t2) = (
            random_bases(131, 30),
            random_bases(132, 12),
            random_bases(133, 12),
        );
        let templates = [
            Template {
                copy: 1,
                sequence: "s",
                bases: &t0,
                tracts: &[],
            },
            Template {
                copy: 2,
                sequence: "s",
                bases: &t1,
                tracts: &[],
            },
            Template {
                copy: 1,
                sequence: "t",
                bases: &t2,
                tracts: &[],
            },
        ];
        let sampler =
            PairSampler::new(&ReadProfile::pe150(), false, None, &templates).with_chimeras(1.0);
        let mut rng = RootSeed::from_bytes([134; 32]).stream("chimera", &[]);
        let mut stats = ChimeraStats::default();
        let mut counts: BTreeMap<(usize, usize), u64> = BTreeMap::new();
        for _ in 0..51_000 {
            let chimera = sampler
                .draw_chimera(&mut rng, (0, 8, 2), &mut stats)
                .expect("there is room");
            assert_eq!(chimera.junction, 1);
            *counts.entry((chimera.index, chimera.start)).or_default() += 1;
        }
        let valid: Vec<(usize, usize)> = (0..30)
            .filter(|start| !(7..=9).contains(start))
            .map(|start| (0, start))
            .chain((0..12).map(|start| (1, start)))
            .chain((0..12).map(|start| (2, start)))
            .collect();
        assert_eq!(counts.keys().copied().collect::<Vec<_>>(), valid);
        assert!(
            counts.values().all(|n| n.abs_diff(1000) < 130),
            "{counts:?}"
        );
        assert_eq!(
            (stats.molecules, stats.formed, stats.not_formed),
            (51_000, 51_000, 0)
        );
        let only = [Template {
            copy: 1,
            sequence: "s",
            bases: &t0,
            tracts: &[],
        }];
        let sampler =
            PairSampler::new(&ReadProfile::pe150(), false, None, &only).with_chimeras(1.0);
        let mut stats = ChimeraStats::default();
        for _ in 0..100 {
            assert_eq!(sampler.draw_chimera(&mut rng, (0, 0, 30), &mut stats), None);
        }
        assert_eq!(
            (stats.molecules, stats.formed, stats.not_formed),
            (100, 0, 100)
        );
    }

    /// Una compañera leída: su plantilla esperada (el trozo del haplotipo que
    /// dice el nombre, en su hebra), sus bases y sus calidades Phred.
    struct Observed {
        expected: Vec<u8>,
        bases: Vec<u8>,
        phred: Vec<u8>,
    }

    /// Escribe `pairs` parejas sin tartamudeo, PCR ni quimeras y devuelve,
    /// por compañera (`[R1, R2]`), cada lectura con el trozo de **su**
    /// plantilla que dice el nombre: el juez de los errores es el haplotipo,
    /// no el programa.
    fn observed_mates(
        sampler: &PairSampler<'_>,
        templates: &[Template<'_>],
        seed: u8,
        pairs: u64,
    ) -> [Vec<Observed>; 2] {
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        sampler
            .write_pairs(
                &mut RootSeed::from_bytes([seed; 32]).stream("reads", &[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                &mut Scripted::new(&[]),
                "I",
                pairs,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        let mut observed = [Vec::new(), Vec::new()];
        for (mate, text) in [r1, r2].into_iter().enumerate() {
            let text = String::from_utf8(text).unwrap();
            let lines: Vec<&str> = text.lines().collect();
            for record in lines.chunks(4) {
                let copy: usize = record[0].split(':').nth(1).unwrap().parse().unwrap();
                let template = templates.iter().find(|t| t.copy == copy).unwrap();
                let (_, s1, d1, s2, d2) = parse_name(record[0]);
                let (start, strand) = if mate == 0 { (s1, d1) } else { (s2, d2) };
                let bases = record[1].as_bytes().to_vec();
                let slice = &template.bases[start - 1..start - 1 + bases.len()];
                let expected = if strand == '+' {
                    slice.to_vec()
                } else {
                    reverse_complement(slice)
                };
                observed[mate].push(Observed {
                    expected,
                    bases,
                    phred: record[3].bytes().map(|q| q - 33).collect(),
                });
            }
        }
        observed
    }

    fn mean_sd(values: &[f64]) -> (f64, f64) {
        let n = values.len() as f64;
        let mean = values.iter().sum::<f64>() / n;
        let variance = values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
        (mean, variance.sqrt())
    }

    /// Los umbrales de una fila como masas de los siete niveles.
    fn level_masses(row: &[u64; 7]) -> [f64; 7] {
        let mut previous = 0;
        row.map(|threshold| {
            let mass = (threshold - previous) as f64 / TWO_POW_32;
            previous = threshold;
            mass
        })
    }

    /// El nivel más cercano con los empates hacia arriba, calculado por
    /// distancias: el juez de [`quality_level`].
    fn nearest_level(phred: i32) -> u8 {
        *QUALITY_LEVELS
            .iter()
            .rev()
            .min_by_key(|level| (i32::from(**level) - phred).abs())
            .unwrap()
    }

    /// **Regla de los niveles**: cada calidad entera de −20 a 60 va al
    /// nivel más cercano de los siete, con los empates (7, 17, 39) hacia
    /// arriba, comparado con un juez que mide distancias. Muere si un tramo
    /// se corre uno o si los empates van hacia abajo.
    #[test]
    fn each_quality_goes_to_its_nearest_level_with_ties_upwards() {
        assert_eq!(QUALITY_LEVELS, [2, 12, 22, 27, 32, 37, 41]);
        for phred in -20..=60 {
            assert_eq!(quality_level(phred), nearest_level(phred), "{phred}");
        }
        assert_eq!(
            [7, 17, 39].map(quality_level),
            [12, 22, 41],
            "ties go upwards"
        );
    }

    /// **El error medio esperado de cada ciclo es el de la curva, sobre las
    /// filas que se sortean.** Para cada valor de las curvas del perfil, de
    /// los fixtures de estas pruebas (3, 8 a 22, 15, 40) y con varias
    /// dispersiones (las de omisión, solo la de la lectura, solo la de la
    /// base, 2 y 4, 10 y 10, y las mínimas que admite la configuración,
    /// 0,01, solas y juntas), el error esperado se recalcula aquí desde las
    /// filas guardadas, las masas de la tabla de la lectura y los umbrales
    /// de error, y coincide con `10^(−c/10)` a menos de 10^−7 en relativo
    /// (lo medido no pasa de 4·10^−9: la cuantización a 2^−32 apenas deja
    /// saltos). Los umbrales
    /// de error son `round(10^(−Q/10) · 2^32)`. Muere sin la corrección o
    /// con la corrección calculada sobre otra tabla que la que se sortea.
    #[test]
    fn the_expected_error_of_each_curve_value_is_that_of_the_curve() {
        let profile = ReadProfile::pe150();
        let curve = |segments: &[QualitySegment]| -> Vec<u8> {
            (1..=150).map(|c| phred_at(segments, c).unwrap()).collect()
        };
        let fixtures: Vec<[Vec<u8>; 2]> = vec![
            [curve(&profile.r1), curve(&profile.r2)],
            [vec![3; 150], vec![40; 150]],
            [(8..=22).cycle().take(150).collect(), vec![15; 150]],
        ];
        let spreads = [
            QualitySpread::DEFAULT,
            QualitySpread {
                read_sd: 2.0,
                base_sd: 0.0,
            },
            QualitySpread {
                read_sd: 0.0,
                base_sd: 2.5,
            },
            QualitySpread {
                read_sd: 2.0,
                base_sd: 4.0,
            },
            QualitySpread {
                read_sd: 10.0,
                base_sd: 10.0,
            },
            QualitySpread {
                read_sd: 0.0,
                base_sd: QualitySpread::MIN_SD,
            },
            QualitySpread {
                read_sd: QualitySpread::MIN_SD,
                base_sd: 0.0,
            },
            QualitySpread {
                read_sd: QualitySpread::MIN_SD,
                base_sd: QualitySpread::MIN_SD,
            },
            QualitySpread {
                read_sd: 1.5,
                base_sd: QualitySpread::MIN_SD,
            },
        ];
        for spread in spreads {
            for curves in &fixtures {
                let variable = VariableQuality::new(spread, curves);
                assert_eq!(
                    variable.error_thresholds,
                    QUALITY_LEVELS
                        .map(|q| (10_f64.powf(-f64::from(q) / 10.0) * TWO_POW_32).round() as u64)
                );
                let read = variable.read.masses();
                for (index, (value, shift)) in variable.corrected.iter().enumerate() {
                    let expected: f64 = read
                        .iter()
                        .map(|(r, p)| {
                            let row = &variable.rows_for(*r)[index];
                            assert_eq!(row[6], 1 << 32);
                            let errors: f64 = level_masses(row)
                                .iter()
                                .zip(variable.error_thresholds)
                                .map(|(mass, threshold)| mass * threshold as f64 / TWO_POW_32)
                                .sum();
                            p * errors
                        })
                        .sum();
                    let target = 10_f64.powf(-f64::from(*value) / 10.0);
                    let relative = (expected / target - 1.0).abs();
                    assert!(
                        relative < 1e-7,
                        "{spread:?} curve {value}: shift {shift}, {expected} vs {target}"
                    );
                }
            }
        }
    }

    /// **Caso límite 96: una curva fuera del alcance de los niveles.** Con
    /// curva 0 (error 1, más que el 0,63 del nivel 2) y curva 45 (error
    /// 3·10^−5, menos que el del nivel 41), la corrección se queda en el
    /// extremo del intervalo, −60 y 60, sin pánico, y las filas dan solo el
    /// nivel 2 y solo el 41. Las salidas tempranas de la bisección son un
    /// atajo: sin ellas, la bisección acaba en el mismo extremo, y esta
    /// prueba vigila el resultado, no el atajo.
    #[test]
    fn a_curve_beyond_the_reach_of_the_levels_stays_at_the_end_of_the_correction() {
        let variable = VariableQuality::new(QualitySpread::DEFAULT, &[vec![0; 150], vec![45; 150]]);
        assert_eq!(
            variable.corrected,
            [(0, -MAX_CORRECTION), (45, MAX_CORRECTION)]
        );
        for (r, _) in variable.read.masses() {
            let rows = variable.rows_for(r);
            assert_eq!(level_masses(&rows[0])[0], 1.0, "{r}");
            assert_eq!(level_masses(&rows[1])[6], 1.0, "{r}");
        }
    }

    /// **Las filas son el normal redondeado alrededor de la corrección.**
    /// Con las desviaciones por omisión y la curva del perfil, la masa de
    /// cada nivel de cada fila es la de los desplazamientos de la base `b`
    /// que lo dan, `Φ((b + 0,5 − δ)/σ) − Φ((b − 0,5 − δ)/σ)`, calculada aquí
    /// con la función de error, a menos de 10^−6. Muere si la escala del
    /// normal no es la de la desviación, si los valores se corren uno o si
    /// un nivel se lleva la masa de otro.
    #[test]
    fn the_rows_are_the_rounded_normal_around_the_correction() {
        let profile = ReadProfile::pe150();
        let curves = [&profile.r1, &profile.r2]
            .map(|segments| (1..=150).map(|c| phred_at(segments, c).unwrap()).collect());
        let variable = VariableQuality::new(QualitySpread::DEFAULT, &curves);
        let sigma = QualitySpread::DEFAULT.base_sd;
        let phi = |x: f64| 0.5 * (1.0 + libm::erf(x / (sigma * std::f64::consts::SQRT_2)));
        let mut checked = 0;
        for (r, _) in variable.read.masses() {
            for (index, (value, shift)) in variable.corrected.iter().enumerate() {
                let mut expected = [0.0; 7];
                for b in -60..=60 {
                    let level = nearest_level(i32::from(*value) + r + b);
                    let slot = QUALITY_LEVELS.iter().position(|l| *l == level).unwrap();
                    expected[slot] +=
                        phi(f64::from(b) + 0.5 - shift) - phi(f64::from(b) - 0.5 - shift);
                }
                let seen = level_masses(&variable.rows_for(r)[index]);
                for (a, b) in seen.iter().zip(expected) {
                    assert!(
                        (a - b).abs() < 1e-6,
                        "{value} {r}: {seen:?} vs {expected:?}"
                    );
                }
                checked += 1;
            }
        }
        assert!(checked > 200, "{checked}");
    }

    /// **F1-LEC-02 desde E8b, punto 1: las calidades varían por lectura y
    /// por base, y solo en los siete niveles.** Con el perfil por omisión
    /// y 4000 parejas: casi todas las cadenas de calidad son distintas y
    /// solo llevan niveles; cada ciclo tiene al menos tres niveles; la
    /// calidad media de cada lectura varía entre lecturas con desviación
    /// entre 1,3 y 2,0 (la del desplazamiento de la lectura, 1,5, más el
    /// ruido de los niveles), y dentro de cada lectura las calidades se
    /// alejan de esa media con desviación entre 2,5 y 4,0 (la de la base,
    /// 2,5, ensanchada por los niveles); y la caída del final se mantiene.
    /// Muere sin el desplazamiento de la lectura, con el de la base sorteado
    /// una vez por lectura o con las dos desviaciones cambiadas entre sí.
    #[test]
    fn qualities_vary_between_reads_and_along_each_read_in_the_seven_levels() {
        let bases = random_bases(131, 20_000);
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let profile = ReadProfile::pe150();
        assert_eq!(profile.quality_spread, QualitySpread::DEFAULT);
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let observed = observed_mates(&sampler, &templates, 132, 4000);
        for (mate, reads) in observed.iter().enumerate() {
            let distinct: BTreeSet<&[u8]> = reads.iter().map(|r| r.phred.as_slice()).collect();
            assert!(distinct.len() >= 3990, "{}", distinct.len());
            let mut means = Vec::new();
            for cycle in 0..150 {
                let column: BTreeSet<u8> = reads.iter().map(|r| r.phred[cycle]).collect();
                assert!(column.is_subset(&QUALITY_LEVELS.into()), "{column:?}");
                assert!(column.len() >= 3, "{mate} {cycle} {column:?}");
                let values: Vec<f64> = reads.iter().map(|r| f64::from(r.phred[cycle])).collect();
                means.push(mean_sd(&values).0);
            }
            let head = means[..10].iter().sum::<f64>() / 10.0;
            let tail = means[140..].iter().sum::<f64>() / 10.0;
            assert!(head - tail > 5.0, "{head} {tail}");
            let mut read_means = Vec::new();
            let mut within = Vec::new();
            for read in reads {
                let deviations: Vec<f64> = read
                    .phred
                    .iter()
                    .zip(&means)
                    .map(|(q, m)| f64::from(*q) - m)
                    .collect();
                let (mean, sd) = mean_sd(&deviations);
                read_means.push(mean);
                within.push(sd);
            }
            let (_, between) = mean_sd(&read_means);
            let (within, _) = mean_sd(&within);
            assert!((1.3..2.0).contains(&between), "{mate}: between {between}");
            assert!((2.5..4.0).contains(&within), "{mate}: within {within}");
        }
    }

    /// **F1-LEC-02 desde E8b, punto 2: cada base yerra con la probabilidad
    /// del nivel que se escribe.** Curva constante 15 en las dos compañeras
    /// con desviaciones 2 y 4 y 30 000 parejas sobre dos copias al azar:
    /// agrupando las bases por la calidad escrita, los errores (bases
    /// distintas del haplotipo en la posición que dice el nombre) son
    /// `n · 10^(−Q/10)` a menos de cuatro desviaciones binomiales, en cada
    /// grupo con al menos 300 errores esperados, que son los de los niveles
    /// 2, 12, 22 y 27. Muere si el error se sortea con el umbral del nivel
    /// de al lado o con los mismos bits que eligen el nivel.
    #[test]
    fn the_observed_error_rate_of_each_level_is_ten_to_minus_q_over_ten() {
        let copies = [random_bases(141, 20_000), random_bases(142, 20_000)];
        let templates: Vec<Template<'_>> = copies
            .iter()
            .enumerate()
            .map(|(copy, bases)| Template {
                copy: copy + 1,
                sequence: "s",
                bases,
                tracts: &[],
            })
            .collect();
        let mut profile = ReadProfile::pe150();
        for segment in profile.r1.iter_mut().chain(profile.r2.iter_mut()) {
            segment.first_phred = 15;
            segment.last_phred = 15;
        }
        profile.quality_spread = QualitySpread {
            read_sd: 2.0,
            base_sd: 4.0,
        };
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let mut by_quality: BTreeMap<u8, (u64, u64)> = BTreeMap::new();
        for reads in observed_mates(&sampler, &templates, 143, 30_000) {
            for read in reads {
                for ((base, expected), phred) in
                    read.bases.iter().zip(&read.expected).zip(&read.phred)
                {
                    let entry = by_quality.entry(*phred).or_default();
                    entry.0 += 1;
                    entry.1 += u64::from(base != expected);
                }
            }
        }
        let mut checked = Vec::new();
        for (phred, (n, errors)) in &by_quality {
            assert!(QUALITY_LEVELS.contains(phred), "{phred}");
            let p = 10_f64.powf(-f64::from(*phred) / 10.0);
            let expected = *n as f64 * p;
            if expected < 300.0 {
                continue;
            }
            let sigma = (expected * (1.0 - p)).sqrt();
            assert!(
                (*errors as f64 - expected).abs() < 4.0 * sigma,
                "Q{phred}: {errors} errors in {n} bases, expected {expected:.0}"
            );
            checked.push(*phred);
        }
        assert_eq!(checked, [2, 12, 22, 27]);
    }

    /// Los errores observados por compañera y por tramos de `block` ciclos,
    /// frente a los que da la curva, `Σ 10^(−curva/10)` por lectura.
    fn errors_against_the_curve(
        profile: &ReadProfile,
        observed: &[Vec<Observed>; 2],
        block: usize,
    ) -> Vec<(usize, usize, f64, f64)> {
        let mut rows = Vec::new();
        for (mate, reads) in observed.iter().enumerate() {
            let curve = [&profile.r1, &profile.r2][mate];
            for first in (0..150).step_by(block) {
                let cycles = first..first + block;
                let errors: usize = reads
                    .iter()
                    .map(|read| {
                        cycles
                            .clone()
                            .filter(|&cycle| read.bases[cycle] != read.expected[cycle])
                            .count()
                    })
                    .sum();
                let curve_errors: f64 = cycles
                    .clone()
                    .map(|cycle| {
                        10_f64.powf(-f64::from(phred_at(curve, cycle + 1).unwrap()) / 10.0)
                    })
                    .sum::<f64>()
                    * reads.len() as f64;
                rows.push((mate, first, errors as f64, curve_errors));
            }
        }
        rows
    }

    /// **F1-LEC-02 desde E8b, punto 3: el error medio de cada ciclo es el de
    /// la curva**, con un fixture que lo discrimina: R1 con la curva de 8 a
    /// 22 y R2 de 22 a 12 (errores del 0,6 % al 16 %), las desviaciones por
    /// omisión y 40 000 parejas. En cada compañera, los errores observados
    /// (frente al haplotipo) caen a menos de un 1 % de los de la curva (el
    /// error típico es del 0,2 %); en cada tramo de 15 ciclos, a menos de un
    /// 7 % (el tramo con menos errores esperados, unos 3800, tiene un error
    /// típico del 1,6 %). Sin la corrección, los niveles y la dispersión
    /// mueven el error mucho más que eso. Muere sin la corrección, con la
    /// corrección de otro valor de la curva, con la corrección calculada sin
    /// el desplazamiento de la lectura o con el umbral del nivel de al lado.
    #[test]
    fn the_mean_error_rate_of_each_cycle_is_that_of_the_curve() {
        let copies = [random_bases(151, 20_000), random_bases(152, 20_000)];
        let templates: Vec<Template<'_>> = copies
            .iter()
            .enumerate()
            .map(|(copy, bases)| Template {
                copy: copy + 1,
                sequence: "s",
                bases,
                tracts: &[],
            })
            .collect();
        let mut profile = ReadProfile::pe150();
        profile.r1 = vec![QualitySegment {
            first_cycle: 1,
            last_cycle: 150,
            first_phred: 8,
            last_phred: 22,
        }];
        profile.r2 = vec![QualitySegment {
            first_cycle: 1,
            last_cycle: 150,
            first_phred: 22,
            last_phred: 12,
        }];
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let observed = observed_mates(&sampler, &templates, 153, 40_000);
        let rows = errors_against_the_curve(&profile, &observed, 15);
        for (mate, first, errors, curve) in &rows {
            let ratio = errors / curve;
            assert!((ratio - 1.0).abs() < 0.07, "{mate} {first}: {ratio}");
        }
        for mate in 0..2 {
            let (errors, curve) = rows
                .iter()
                .filter(|row| row.0 == mate)
                .fold((0.0, 0.0), |(e, c), row| (e + row.2, c + row.3));
            let ratio = errors / curve;
            assert!((ratio - 1.0).abs() < 0.01, "{mate}: {ratio}");
        }
    }

    /// **Lo mismo con el perfil por omisión**, cuyos errores son pocos
    /// (del 0,03 % al 0,3 %): con 40 000 parejas sobre una plantilla de G, los
    /// errores observados frente a los de la curva quedan a menos de un 3 %
    /// en total (error típico del 0,9 %) y entre 0,8 y 1,2 en cada tramo de
    /// 30 ciclos (error típico de hasta el 5,5 %). Antes de la corrección el
    /// cociente era 1,26.
    #[test]
    fn the_mean_error_rate_of_the_bundled_profile_is_that_of_its_curve() {
        let bases = [b'G'; 5000];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let profile = ReadProfile::pe150();
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let observed = observed_mates(&sampler, &templates, 151, 40_000);
        let rows = errors_against_the_curve(&profile, &observed, 30);
        for (mate, first, errors, curve) in &rows {
            let ratio = errors / curve;
            assert!((0.8..1.2).contains(&ratio), "{mate} {first}: {ratio}");
        }
        let (errors, curve) = rows
            .iter()
            .fold((0.0, 0.0), |(e, c), row| (e + row.2, c + row.3));
        assert!((errors / curve - 1.0).abs() < 0.03, "{}", errors / curve);
    }

    /// **Punto 4, con un fixture saturado: solo salen los siete niveles, y
    /// todos.** R1 con curva 3 y R2 con curva 40, desviación 10 por base y
    /// sin errores: las calidades sin agrupar irían de −30 a 70, y solo
    /// aparecen los siete niveles, cada uno cientos de veces. Sin errores,
    /// las calidades varían igual y las bases son el haplotipo. Muere sin
    /// los niveles o con un nivel cambiado.
    #[test]
    fn only_the_seven_levels_appear_and_vary_without_errors() {
        let bases = random_bases(161, 5000);
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let mut profile = ReadProfile::pe150();
        for (curve, phred) in [(&mut profile.r1, 3), (&mut profile.r2, 40)] {
            for segment in curve.iter_mut() {
                segment.first_phred = phred;
                segment.last_phred = phred;
            }
        }
        profile.quality_spread = QualitySpread {
            read_sd: 0.0,
            base_sd: 10.0,
        };
        let sampler = PairSampler::new(&profile, false, None, &templates);
        let observed = observed_mates(&sampler, &templates, 162, 2000);
        let mut seen: BTreeMap<u8, usize> = BTreeMap::new();
        for reads in &observed {
            let distinct: BTreeSet<&[u8]> = reads.iter().map(|r| r.phred.as_slice()).collect();
            // Con curva 3, la corrección baja casi todo al nivel 2 y unas
            // pocas cadenas se repiten.
            assert!(distinct.len() > 1900, "{}", distinct.len());
            for read in reads {
                assert_eq!(read.bases, read.expected);
                for phred in &read.phred {
                    *seen.entry(*phred).or_default() += 1;
                }
            }
        }
        assert_eq!(
            seen.keys().copied().collect::<Vec<_>>(),
            QUALITY_LEVELS,
            "{seen:?}"
        );
        assert!(seen.values().all(|count| *count > 500), "{seen:?}");
    }

    /// **Punto 7: R1 y R2 sortean cada una su desplazamiento.** Con la
    /// misma curva plana en las dos compañeras, desviación 5 por lectura y
    /// ninguna por base, la calidad media de una lectura la decide casi
    /// entera su desplazamiento. En 4000 parejas, la correlación entre la
    /// de R1 y la de R2 de la misma pareja queda cerca de 0: 0,041 con esta
    /// semilla, frente a un error típico de 0,016 y un umbral de 0,08 (con
    /// 40 000 parejas y otra semilla, −0,002). Si R2 reutilizara el
    /// desplazamiento de R1, sería 0,9997.
    #[test]
    fn the_two_mates_draw_independent_read_offsets() {
        let bases = random_bases(171, 3000);
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let mut profile = ReadProfile::pe150();
        for segment in profile.r1.iter_mut().chain(profile.r2.iter_mut()) {
            segment.first_phred = 27;
            segment.last_phred = 27;
        }
        profile.quality_spread = QualitySpread {
            read_sd: 5.0,
            base_sd: 0.0,
        };
        let sampler = PairSampler::new(&profile, false, None, &templates);
        let observed = observed_mates(&sampler, &templates, 172, 4000);
        let means = observed.map(|reads| {
            reads
                .iter()
                .map(|read| {
                    read.phred.iter().map(|q| f64::from(*q)).sum::<f64>() / read.phred.len() as f64
                })
                .collect::<Vec<f64>>()
        });
        let (m1, s1) = mean_sd(&means[0]);
        let (m2, s2) = mean_sd(&means[1]);
        // El fixture no es degenerado: la calidad media varía entre lecturas.
        assert!(s1 > 3.0 && s2 > 3.0, "{s1} {s2}");
        let covariance = means[0]
            .iter()
            .zip(&means[1])
            .map(|(a, b)| (a - m1) * (b - m2))
            .sum::<f64>()
            / means[0].len() as f64;
        let correlation = covariance / (s1 * s2);
        assert!(correlation.abs() < 0.08, "{correlation}");
    }

    /// **La tabla del desplazamiento de la lectura es el normal
    /// redondeado.** Con desviación 2,5, la frecuencia de cada valor de −6
    /// a 6 en 400 000 sorteos cae a menos de cuatro desviaciones binomiales
    /// de su masa `Φ((k + 0,5)/σ) − Φ((k − 0,5)/σ)`, calculada aquí por otra
    /// vía; con desviación 0 vale siempre 0 sin gastar azar; y con
    /// desviación 0 y centro 2,25, las masas son 0,75 para 2 y 0,25 para 3.
    /// Muere si la tabla guía se desplaza una casilla, si los valores se
    /// corren uno o si la escala no es la de la desviación.
    #[test]
    fn the_offset_table_draws_the_rounded_normal() {
        let mut rng = RootSeed::from_bytes([171; 32]).stream("offsets", &[]);
        let table = OffsetTable::shifted(2.5, 0.0);
        let draws = 400_000;
        let mut counts: BTreeMap<i32, u64> = BTreeMap::new();
        for _ in 0..draws {
            *counts.entry(table.draw(&mut rng)).or_default() += 1;
        }
        let phi = |x: f64| 0.5 * (1.0 + libm::erf(x / (2.5 * std::f64::consts::SQRT_2)));
        for k in -6..=6 {
            let p = phi(f64::from(k) + 0.5) - phi(f64::from(k) - 0.5);
            let expected = draws as f64 * p;
            let sigma = (expected * (1.0 - p)).sqrt();
            let seen = counts.get(&k).copied().unwrap_or(0) as f64;
            assert!(
                (seen - expected).abs() < 4.0 * sigma,
                "{k}: {seen} vs {expected}"
            );
        }
        let zero = OffsetTable::shifted(0.0, 0.0);
        assert_eq!(zero.draw(&mut Scripted::new(&[])), 0);
        assert_eq!(shifted_masses(0.0, 2.25), (2, vec![0.75, 0.25]));
    }
}
