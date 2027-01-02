//! La configuración de un escenario: un TOML pequeño escrito por la persona.
//!
//! La referencia de todas las claves, con su valor por omisión y sus límites,
//! es `uso/referencia.toml`, que es además un escenario válido;
//! `tests/examples.rs` comprueba que nombra todos los campos de las
//! estructuras `Raw…` de este módulo. Las configuraciones del banco de
//! medidas (`benchmarks/funcion-1/nuevo/`) son los ejemplos R0, R1 y R2.
//!
//! Las rutas relativas se resuelven desde el directorio del TOML.

use std::collections::{BTreeMap, HashSet};
use std::path::{Path, PathBuf};

use serde::Deserialize;
use serde_json::{Value, json};

use crate::batch::{Piece, parse_template};
use crate::detection::{Criteria, DEFAULT_MAX_UNITS, DEFAULT_MIN_COPIES, MOTIF_LENGTHS};
use crate::inbreeding::{IndividualInbreeding, RohConfig, RohDraw};
use crate::matrix::{
    Component, Count, DEFAULT_INSERTION_FRACTION, DEFAULT_LENGTH_GEOMETRIC_P, MAX_INDEL_LENGTH,
    Spectrum, SubstitutionProfile,
};
use crate::microsatellite::{
    DEFAULT_EXPANSION_BIAS, MAX_MEAN_STEPS, SLIPPAGE_LIMITATIONS, Slippage,
};
use crate::pcr::{
    CLONAL_COARSE_REASON, CLONAL_FORMULA, CLONAL_STUTTER_ALGORITHM, GC_MAX_ATTEMPTS, GcCurve,
    INVERSION_METHOD, MAX_FAMILY_SIZE, PCR_ALGORITHM, PcrModel,
};
use crate::planting::{PLANTING_MARGIN, PlantedMotif, check_table, layout};
use crate::private::{
    Amount, LIMITATIONS as PRIVATE_LIMITATIONS, MAX_ATTEMPTS as PRIVATE_MAX_ATTEMPTS, PrivateConfig,
};
use crate::reads::{InsertModel, QUALITY_LEVELS, QualitySpread, ReadProfile};
use crate::reference::{check_identifier, normalize_composition};
use crate::rng::RootSeed;
use crate::structural::{
    Class, ClassConfig, DEFAULT_COPIES, DEFAULT_MAX_LENGTH, DEFAULT_MIN_LENGTH,
    EXPLICIT_MAX_LENGTH, MAX_ATTEMPTS, MAX_COPIES, MAX_LENGTH, MIN_LENGTH, StructuralConfig,
};
use crate::stutter::{PCR_FREE_RATES, STUTTER_STEPS, StutterModel};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawConfig {
    seed: Option<String>,
    ploidy: Option<u8>,
    reference: RawReference,
    snvs: Option<RawSnvs>,
    populations: Vec<RawPopulation>,
    microsatellites: Option<RawMicrosatellites>,
    reads: Option<RawReads>,
    structural: Option<RawStructural>,
    private: Option<RawPrivate>,
    roh: Option<RawRoh>,
    output: Option<RawOutput>,
    founders: Option<RawFounders>,
    crosses: Option<Vec<RawCross>>,
}

/// `[[crosses]]`, un cruce entre dos individuos de `[[populations]]`
/// (versión 3, V3-CRU-01 y V3-CRU-02). Las claves de entregas posteriores
/// se leen para rechazarlas con la versión en que llegan.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawCross {
    id: String,
    design: String,
    parents: Vec<String>,
    size: usize,
    recombination_rate: Option<f64>,
    recombination_map: Option<String>,
    generation: Option<u32>,
    backcrosses: Option<u32>,
    inbred_parents: Option<bool>,
    coverage: Option<f64>,
}

/// `[founders]`, los fundadores generados con msprime (V2-FUN-01).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawFounders {
    model: String,
    snp_rate: f64,
    indel_rate: Option<f64>,
    structural_rate: Option<f64>,
    microsatellite_rate: Option<f64>,
    recombination_rate: Option<f64>,
    recombination_map: Option<String>,
    selfing: Option<f64>,
    selfing_recombination_rate: Option<f64>,
    python: Option<String>,
    parameters: Option<toml::Table>,
    structural: Option<RawFoundersStructural>,
}

/// `[founders.structural]`, la forma de los estructurales ligados
/// (V2-CON-05, entrega 22).
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawFoundersStructural {
    insertion_fraction: Option<f64>,
    min_length: Option<usize>,
    max_length: Option<usize>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawPrivate {
    snp_mean: Option<f64>,
    snp_per_mb: Option<f64>,
    indel_mean: Option<f64>,
    indel_per_mb: Option<f64>,
    max_extra_carriers: Option<u32>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawRoh {
    mean: Option<f64>,
    min_length: Option<usize>,
    max_length: Option<usize>,
    list: Option<String>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawIndividualInbreeding {
    model: String,
    min: Option<f64>,
    max: Option<f64>,
    mean: Option<f64>,
    sd: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawStructural {
    list: Option<String>,
    deletions: Option<RawStructuralClass>,
    insertions: Option<RawStructuralClass>,
    tandem_duplications: Option<RawStructuralClass>,
    inversions: Option<RawStructuralClass>,
    dispersed_duplications: Option<RawStructuralClass>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawStructuralClass {
    mean: f64,
    min_length: Option<usize>,
    max_length: Option<usize>,
    copies: Option<u8>,
    divergence: Option<f64>,
    divergence_indel_fraction: Option<f64>,
    inverted_fraction: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawMicrosatellites {
    mean_steps: Option<f64>,
    expansion_bias: Option<f64>,
    min_copies: Option<Vec<usize>>,
    max_units: Option<usize>,
    planted: Option<Vec<RawPlanted>>,
    write_tracts: Option<bool>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawPlanted {
    motif: String,
    per_mb: f64,
    mean_extra_copies: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawStutter {
    step_weights: Vec<f64>,
    rates: Option<Vec<f64>>,
    write_events: Option<bool>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawReference {
    fasta: Option<String>,
    composition: Option<RawComposition>,
    sequences: Option<Vec<RawSequence>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(non_snake_case)]
struct RawComposition {
    A: f64,
    C: f64,
    G: f64,
    T: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawSequence {
    id: String,
    length: u64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawSnvs {
    tsv: Option<String>,
    vcf: Option<String>,
    genotypes: Option<String>,
    changes: Option<String>,
    snps: Option<u64>,
    snp_mean: Option<f64>,
    snp_density: Option<f64>,
    indels: Option<u64>,
    indel_mean: Option<f64>,
    indel_density: Option<f64>,
    insertion_fraction: Option<f64>,
    length_geometric_p: Option<f64>,
    max_indel_length: Option<usize>,
    substitution_profile: Option<String>,
    outside_weight: Option<f64>,
    regions: Option<Vec<RawRegion>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawRegion {
    sequence: String,
    start: u64,
    end: u64,
    weight: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawPopulation {
    id: String,
    size: Option<usize>,
    individual_ids: Option<Vec<String>>,
    inbreeding: Option<f64>,
    individual_inbreeding: Option<RawIndividualInbreeding>,
    frequencies: Option<RawFrequencies>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawFrequencies {
    model: String,
    min: Option<f64>,
    max: Option<f64>,
    exact: Option<bool>,
    components: Option<Vec<RawComponent>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawComponent {
    weight: f64,
    fixed: Option<f64>,
    min: Option<f64>,
    max: Option<f64>,
    log: Option<bool>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawReads {
    coverage: f64,
    read_length: Option<usize>,
    insert_mean: Option<f64>,
    insert_sd: Option<f64>,
    insert_min: Option<usize>,
    insert_max: Option<usize>,
    errors: Option<bool>,
    quality_read_sd: Option<f64>,
    quality_base_sd: Option<f64>,
    stutter: Option<RawStutter>,
    pcr: Option<RawPcr>,
    chimeras: Option<RawChimeras>,
    index_hopping: Option<RawIndexHopping>,
    contamination: Option<RawContamination>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawIndexHopping {
    rate: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawContamination {
    min: Option<f64>,
    max: Option<f64>,
    donors: Option<Vec<RawDonor>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawDonor {
    receptor: String,
    donor: String,
    fraction: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawChimeras {
    rate: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawPcr {
    duplicate_fraction: f64,
    cycles: u32,
    efficiency: f64,
    early_cycles: Option<u32>,
    gc_curve: Option<Vec<Vec<f64>>>,
    homopolymer_pcr_fold: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawOutput {
    haplotypes: Option<bool>,
    chain: Option<bool>,
    trees: Option<bool>,
}

/// De dónde sale la referencia.
#[derive(Clone, Debug, PartialEq)]
pub enum ReferenceSource {
    Simulated {
        sequences: Vec<(String, usize)>,
        composition: [f64; 4],
    },
    Supplied {
        fasta: PathBuf,
    },
}

/// Región con peso, todavía con el nombre de la secuencia y en base 1.
#[derive(Clone, Debug, PartialEq)]
pub struct NamedRegion {
    pub sequence: String,
    pub start: u64,
    pub end: u64,
    pub weight: f64,
}

/// Parámetros de la matriz generada; las regiones se resuelven contra la
/// referencia cuando existe.
#[derive(Clone, Debug, PartialEq)]
pub struct GeneratedSnvs {
    pub snps: Count,
    pub indels: Option<Count>,
    pub insertion_fraction: f64,
    pub length_geometric_p: f64,
    pub max_indel_length: usize,
    pub substitution: SubstitutionProfile,
    pub outside_weight: f64,
    pub regions: Vec<NamedRegion>,
}

impl GeneratedSnvs {
    /// Si pide algún sitio. Con todos los recuentos a 0 (`snps = 0`, una
    /// sección `[snvs]` vacía o solo con parámetros de los *indels*) no se
    /// sortea nada y el espectro de frecuencias no hace falta (menor m4 de
    /// la revisión de la versión 0.5.0).
    #[must_use]
    pub fn draws_sites(&self) -> bool {
        let some = |count: Count| match count {
            Count::Exact(count) => count > 0,
            Count::Mean(value) | Count::Density(value) => value > 0.0,
        };
        some(self.snps) || self.indels.is_some_and(some)
    }
}

/// Un fichero de sitios con frecuencia (formas 1 y 1 bis).
#[derive(Clone, Debug, PartialEq)]
pub enum FrequencyFile {
    Tsv(PathBuf),
    Vcf(PathBuf),
}

/// De dónde salen los SNV: lo generado, lo suministrado de cada forma, o una
/// mezcla, en la que lo suministrado fija sus sitios y lo generado rellena
/// el resto (F1-SNV-09). Sin `[snvs]`, todo vacío.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SnvSource {
    pub generated: Option<GeneratedSnvs>,
    /// Formas 1 (TSV) y 1 bis (VCF con `INFO/AF`): una de las dos.
    pub frequencies: Option<FrequencyFile>,
    /// Forma 2: VCF con genotipos faseados por individuo.
    pub genotypes: Option<PathBuf>,
    /// Forma 3: TSV de cambios por individuo y copia.
    pub changes: Option<PathBuf>,
}

impl SnvSource {
    /// Si hay algo suministrado con genotipos por copia (formas 2 y 3).
    #[must_use]
    pub fn has_fixed(&self) -> bool {
        self.genotypes.is_some() || self.changes.is_some()
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Population {
    pub id: String,
    pub individuals: Vec<String>,
    pub inbreeding: f64,
    /// La F propia de cada individuo, uniforme o de una beta, que sustituye
    /// a `inbreeding` (F1-IND-06 y F1-IND-07).
    pub individual_inbreeding: Option<IndividualInbreeding>,
    /// Espectro de frecuencias, solo con la matriz generada.
    pub spectrum: Option<Spectrum>,
    /// Nombre del modelo tal como se escribió, para `scenario.json`.
    pub model: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ReadsConfig {
    pub coverage: f64,
    pub profile: ReadProfile,
    pub errors: bool,
    pub stutter: Option<StutterModel>,
    /// Escribir la tabla de tartamudeo de cada individuo (`write_events` de
    /// `[reads.stutter]`, F1-LEC-11).
    pub stutter_events: bool,
    pub pcr: Option<PcrModel>,
    /// Tasa de quimeras por molécula; `None` sin `[reads.chimeras]` o con
    /// tasa 0, que no cambia nada (F1-LEC-08).
    pub chimera_rate: Option<f64>,
    /// Probabilidad de salto de índice por pareja; `None` sin
    /// `[reads.index_hopping]` o con tasa 0, que no cambia nada (F1-LEC-09).
    pub index_hopping_rate: Option<f64>,
    /// Rango `(min, max)` de la fracción de contaminación de cada receptor;
    /// `None` sin `[reads.contamination]`, sin `min` ni `max` o con
    /// `max = 0`, que no cambia nada (F1-LEC-09).
    pub contamination: Option<(f64, f64)>,
    /// Los donantes indicados (`[[reads.contamination.donors]]`,
    /// F1-LEC-10), en el orden del TOML; vacía sin ellos.
    pub donors: Vec<DesignatedDonor>,
}

/// Un receptor con su donante indicado y su fracción fija (F1-LEC-10).
#[derive(Clone, Debug, PartialEq)]
pub struct DesignatedDonor {
    pub receptor: String,
    pub donor: String,
    pub fraction: f64,
}

impl ReadsConfig {
    /// Si hay contaminación de alguna clase: al azar o con donante indicado.
    #[must_use]
    pub fn contaminates(&self) -> bool {
        self.contamination.is_some() || !self.donors.is_empty()
    }
}

/// La sección de microsatélites: detección, deslizamiento y plantado.
#[derive(Clone, Debug, PartialEq)]
pub struct MicrosatelliteConfig {
    pub criteria: Criteria,
    pub slippage: Slippage,
    /// Tabla de motivos que se plantan; vacía si no se planta.
    pub planted: Vec<PlantedMotif>,
    /// Escribir la lista de microsatélites, `microsatellites.tsv`
    /// (`write_tracts`, F1-VER-10).
    pub write_tracts: bool,
}

/// La sección `[founders]` validada: los fundadores que genera msprime a
/// partir de una historia demográfica (V2-FUN-01).
#[derive(Clone, Debug, PartialEq)]
pub struct Founders {
    /// El fichero demes, resuelto contra el directorio del TOML.
    pub model_path: PathBuf,
    /// El texto del fichero demes tal como se leyó, con sus huecos.
    pub model_template: String,
    /// El texto del modelo con los huecos ya rellenados (V2-FUN-06). gps no
    /// lo interpreta: lo valida el ayudante.
    pub model: String,
    /// Los valores de `[founders.parameters]`, por nombre, con el texto que
    /// se insertó en cada hueco.
    pub parameters: BTreeMap<String, String>,
    /// Tasa de mutación que da SNP, por base y generación, en (0, 10⁻²].
    pub snp_rate: f64,
    /// Tasa de mutación que da *indels* (menos de 50 pb), por base y
    /// generación, ≥ 0; 0 sin la clave (V2-CON-01).
    pub indel_rate: f64,
    /// Tasa de mutación que da estructurales (50 pb o más), por base y
    /// generación, ≥ 0; 0 sin la clave (V2-CON-01).
    pub structural_rate: f64,
    /// Tasa de mutación de los microsatélites, por repetición y generación,
    /// en (0, 10⁻²] (V2-SSR-02, entrega 23); `None` sin la clave. Va con
    /// `[microsatellites]` y solo con ella.
    pub microsatellite_rate: Option<f64>,
    /// La forma de los estructurales ligados, de `[founders.structural]`
    /// (V2-CON-05); los valores por omisión sin la sección.
    pub structural: FoundersStructural,
    /// La recombinación: una tasa uniforme o un mapa (V2-REC-01, V2-REC-02),
    /// tal como se configuró: sin multiplicar por el factor de la
    /// autofecundación, que se aplica al preparar la petición al ayudante
    /// ([`Founders::recombination_factor`]).
    pub recombination: Recombination,
    /// La tasa de autofecundación *s*, en [0, 1), de `selfing` (V2-FUN-01,
    /// V2-AUT-01); `None` sin la clave. Solo con ploidía 2. `Some(0.0)` no
    /// autofecunda: F = 0, factor 1 y T = 0 para todos.
    pub selfing: Option<f64>,
    /// `selfing_recombination_rate` (V3-AUT-09): la tasa uniforme de las
    /// meiosis de la autofecundación, por base, en
    /// [0, [`MAX_RECOMBINATION_RATE`]], en lugar de `recombination`, que es la
    /// que usan sin la clave (`None`). No cambia lo que recibe msprime. Solo
    /// con `selfing`.
    pub selfing_recombination_rate: Option<f64>,
    /// El intérprete de Python que sustituye a uv (V2-AYU-02). Un nombre sin
    /// separador de directorios se queda tal cual, para buscarlo en `PATH`;
    /// una ruta relativa se resuelve contra el directorio del TOML.
    pub python: Option<PathBuf>,
}

/// La forma de los estructurales ligados de los fundadores (V2-CON-05):
/// solo deleciones e inserciones, con `insertion_fraction` la fracción de
/// inserciones y la longitud uniforme entre `min_length` y `max_length`, como
/// las clases sorteadas de `[structural]` (F1-EST-05).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FoundersStructural {
    pub insertion_fraction: f64,
    pub min_length: usize,
    pub max_length: usize,
}

impl Default for FoundersStructural {
    fn default() -> Self {
        Self {
            insertion_fraction: DEFAULT_FOUNDERS_INSERTION_FRACTION,
            min_length: DEFAULT_MIN_LENGTH,
            max_length: DEFAULT_MAX_LENGTH,
        }
    }
}

/// Fracción de inserciones de los estructurales ligados por omisión
/// (V2-CON-05).
pub const DEFAULT_FOUNDERS_INSERTION_FRACTION: f64 = 0.5;
/// Cota de la tasa total de mutación de los fundadores, la suma de
/// `snp_rate`, `indel_rate` y `structural_rate` que recibe msprime
/// (V2-FUN-01, V2-CON-01): la de `snp_rate` sola en la entrega 19.
pub const MAX_FOUNDERS_TOTAL_RATE: f64 = 1e-2;

impl Founders {
    /// La tasa total de mutación que recibe msprime: la suma de `snp_rate`,
    /// `indel_rate` y `structural_rate`, en ese orden y en `f64`
    /// (V2-MUT-01, V2-CON-01).
    #[must_use]
    pub fn total_rate(&self) -> f64 {
        self.snp_rate + self.indel_rate + self.structural_rate
    }

    /// F = s / (2 − s), la endogamia de equilibrio de la autofecundación
    /// (V2-AUT-01); 0 sin ella.
    #[must_use]
    pub fn inbreeding(&self) -> f64 {
        self.selfing.map_or(0.0, |s| s / (2.0 - s))
    }

    /// 1 − F, el factor por el que se multiplica la recombinación, uniforme o
    /// de cada tramo del mapa, antes de pasársela a msprime (V2-AUT-01,
    /// V2-REC-04, Nordborg); 1 sin autofecundación.
    #[must_use]
    pub fn recombination_factor(&self) -> f64 {
        1.0 - self.inbreeding()
    }
}

/// La recombinación de los fundadores: hace falta una de las dos formas, y
/// se excluyen (V2-FUN-01).
#[derive(Clone, Debug, PartialEq)]
pub enum Recombination {
    /// `recombination_rate`: la misma tasa, por base y generación, en todas
    /// las secuencias (V2-REC-01), en [0, [`MAX_RECOMBINATION_RATE`]].
    Uniform(f64),
    /// `recombination_map`: un mapa HapMap leído por gps (V2-REC-02).
    Map(RecombinationMap),
}

/// Un mapa de recombinación HapMap leído y validado (V2-REC-02,
/// V2-REC-03): la cabecera, las columnas, los números, los límites de las
/// tasas y que las posiciones crezcan dentro de cada secuencia, al leer la
/// configuración; lo que depende de la referencia (que cada secuencia del
/// mapa exista, que cada posición sea menor que su longitud y que cada
/// secuencia de la referencia tenga filas), en
/// [`RecombinationMap::check_reference`].
#[derive(Clone, Debug, PartialEq)]
pub struct RecombinationMap {
    /// Quién lo pide, al principio de cada mensaje: `[founders]
    /// recombination_map` o `el cruce «X»: recombination_map` (V3-MEI-05:
    /// los errores del mapa de un cruce lo nombran).
    pub label: String,
    /// La ruta tal como la dio el usuario, para los mensajes.
    pub name: String,
    /// La ruta resuelta contra el directorio del TOML.
    pub path: PathBuf,
    /// La huella BLAKE3 del fichero, en hexadecimal.
    pub blake3: String,
    /// Una por secuencia del mapa, en el orden de su primera fila.
    pub sequences: Vec<MapSequence>,
}

/// Los tramos de una secuencia del mapa, ya convertidos: lo que recibe
/// msprime, salvo el final, que es la longitud de la secuencia.
#[derive(Clone, Debug, PartialEq)]
pub struct MapSequence {
    pub id: String,
    /// El inicio de cada tramo en coordenadas de msprime (base 0; la base
    /// `p + 1` de gps), estrictamente creciente. El primero es siempre 0:
    /// el tramo anterior a la primera fila se rellena con la tasa de esa
    /// fila (V2-REC-03). Cada tramo llega hasta el inicio del siguiente, y
    /// el último hasta el final de la secuencia.
    pub starts: Vec<u64>,
    /// La tasa de cada tramo, por base y generación: la de su fila en
    /// cM/Mb por 10⁻⁸, en [0, [`MAX_RECOMBINATION_RATE`]].
    pub rates: Vec<f64>,
    /// Las bases del principio que no tenían información y se rellenaron:
    /// la posición de la primera fila (0 si el mapa empieza en 0).
    pub filled: u64,
    /// La línea del fichero de cada fila, para los mensajes.
    lines: Vec<usize>,
}

impl MapSequence {
    /// La posición que da el fichero en la fila `row` (la primera, sin
    /// rellenar).
    fn position(&self, row: usize) -> u64 {
        if row == 0 {
            self.filled
        } else {
            self.starts[row]
        }
    }
}

/// Las columnas obligatorias de la cabecera del mapa, en su orden.
const MAP_COLUMNS: [&str; 3] = ["Chromosome", "Position(bp)", "Rate(cM/Mb)"];
/// La cuarta columna, opcional, que no se usa.
const MAP_OPTIONAL_COLUMN: &str = "Map(cM)";
/// Bases por unidad de tasa: *x* cM/Mb es *x* / 10⁸ por base y generación
/// (V2-REC-02). Se divide, no se multiplica por 10⁻⁸ (que no es exacto en
/// binario): así un entero *x* da el mismo número que escribir
/// `recombination_rate = xe-8`, lo que `x * 1e-8` no hace en 14 036 de los
/// enteros de 1 a 100 000 (nota 5 de la revisión de la entrega 20).
const CM_PER_MB_DIVISOR: f64 = 1e8;

/// **El techo de la tasa de recombinación**, por base y generación, de
/// `recombination_rate` y de cada fila del mapa (10 000 cM/Mb), incluido
/// (V2-REC-01, V2-REC-02). Hasta la 2.0.0 era 0,5; lo bajó el responsable
/// el 29/12/2026 porque con tasas así msprime no acaba.
pub const MAX_RECOMBINATION_RATE: f64 = 1e-4;

/// El principio de los mensajes del mapa de `[founders]`.
const FOUNDERS_MAP_LABEL: &str = "[founders] recombination_map";

/// Por qué hay techo, para los mensajes de error.
const RECOMBINATION_CEILING_REASON: &str = "con tasas mayores msprime no acaba en un tiempo \
     razonable, y las tasas reales más altas rondan 1e-5 por base";

/// Por qué hay techo en el mapa de un cruce, donde msprime no interviene.
const CROSS_CEILING_REASON: &str =
    "más de un entrecruzamiento cada 10 kb por meiosis no tiene sentido biológico";

impl RecombinationMap {
    /// Si es el mapa de `[founders]`; si no, es el de un cruce.
    fn of_founders(&self) -> bool {
        self.label == FOUNDERS_MAP_LABEL
    }

    /// La unidad de sus tasas en los mensajes: por generación en el de los
    /// fundadores, que recibe msprime, y por meiosis en el de un cruce.
    pub fn rate_unit(&self) -> &'static str {
        if self.of_founders() {
            "por base y generación"
        } else {
            "por base y meiosis"
        }
    }

    /// Comprueba el mapa contra las secuencias de la referencia, con su
    /// identificador y su longitud (V2-REC-02): cada secuencia del mapa
    /// existe, cada posición es menor que la longitud de su secuencia, y
    /// cada secuencia de la referencia tiene al menos una fila. El error
    /// nombra el fichero y la línea, o la secuencia sin filas.
    pub fn check_reference<'a>(
        &self,
        reference: impl Iterator<Item = (&'a str, u64)> + Clone,
    ) -> Result<(), String> {
        for sequence in &self.sequences {
            let Some((_, length)) = reference.clone().find(|(id, _)| *id == sequence.id) else {
                return error(format!(
                    "{}: la secuencia «{}» no está en la referencia",
                    self.at(sequence.lines[0]),
                    sequence.id
                ));
            };
            if let Some(row) =
                (0..sequence.lines.len()).find(|&row| sequence.position(row) >= length)
            {
                return error(format!(
                    "{}: la posición {} no es menor que la longitud de la secuencia «{}» \
                     ({length}); las posiciones son de msprime, desde 0, y el mapa de un \
                     cromosoma real hay que recortarlo a la ventana simulada",
                    self.at(sequence.lines[row]),
                    sequence.position(row),
                    sequence.id
                ));
            }
        }
        for (id, _) in reference {
            if self.sequence(id).is_none() {
                return error(format!(
                    "{} {}: la secuencia «{id}» de la referencia no tiene filas en el mapa; cada \
                     secuencia necesita al menos una (una sola fila en la posición 0 le da una \
                     tasa uniforme)",
                    self.label, self.name
                ));
            }
        }
        Ok(())
    }

    /// Los tramos de la secuencia `id`, si el mapa la tiene.
    #[must_use]
    pub fn sequence(&self, id: &str) -> Option<&MapSequence> {
        self.sequences.iter().find(|sequence| sequence.id == id)
    }

    fn at(&self, line: usize) -> String {
        format!("{} {}, línea {line}", self.label, self.name)
    }
}

/// Lee y valida el mapa `name`, relativo a `base` (V2-REC-02); `label`
/// encabeza sus mensajes ([`RecombinationMap::label`]). Las líneas en
/// blanco no son filas y se saltan.
fn read_recombination_map(
    name: &str,
    base: &Path,
    label: &str,
) -> Result<RecombinationMap, String> {
    let path = base.join(name);
    let bytes = std::fs::read(&path)
        .map_err(|e| format!("{label}: no se puede leer el mapa {}: {e}", path.display()))?;
    let mut map = RecombinationMap {
        label: label.to_owned(),
        name: name.to_owned(),
        path,
        blake3: blake3::hash(&bytes).to_hex().to_string(),
        sequences: Vec::new(),
    };
    let text = std::str::from_utf8(&bytes)
        .map_err(|e| format!("{label} {name}: no es texto UTF-8 ({e})"))?;
    // La marca de orden de bytes de UTF-8 al principio no es texto del mapa
    // (como en la tabla del lote): sin quitarla, la cabecera no se reconoce.
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut lines = text
        .lines()
        .enumerate()
        .map(|(index, line)| (index + 1, line));
    let header: Vec<&str> = lines
        .next()
        .map(|(_, line)| line.split_whitespace().collect())
        .unwrap_or_default();
    let [chromosome, position, rate] = MAP_COLUMNS;
    if header != MAP_COLUMNS && header != [chromosome, position, rate, MAP_OPTIONAL_COLUMN] {
        return error(format!(
            "{}: la primera línea debe ser la cabecera, con las columnas «{}» y, opcional, \
             «{MAP_OPTIONAL_COLUMN}», separadas por espacios o tabuladores; es «{}»",
            map.at(1),
            MAP_COLUMNS.join(" "),
            header.join(" ")
        ));
    }
    let mut index: BTreeMap<&str, usize> = BTreeMap::new();
    for (line, text) in lines {
        let fields: Vec<&str> = text.split_whitespace().collect();
        if fields.is_empty() {
            continue;
        }
        let at = map.at(line);
        if fields.len() != header.len() {
            return error(format!(
                "{at}: tiene {} columnas y la cabecera {}",
                fields.len(),
                header.len()
            ));
        }
        let position: u64 = fields[1].parse().map_err(|_| {
            format!(
                "{at}: la posición «{}» no es un número entero no negativo",
                fields[1]
            )
        })?;
        let cm_per_mb: f64 = fields[2]
            .parse()
            .ok()
            .filter(|rate: &f64| rate.is_finite())
            .ok_or_else(|| format!("{at}: la tasa «{}» no es un número finito", fields[2]))?;
        if cm_per_mb < 0.0 {
            return error(format!("{at}: la tasa {} cM/Mb es negativa", fields[2]));
        }
        // `-0` pasa la comprobación; se guarda como 0.
        let rate = (cm_per_mb / CM_PER_MB_DIVISOR).abs();
        if rate > MAX_RECOMBINATION_RATE {
            return error(format!(
                "{at}: la tasa {} cM/Mb da {rate} {}, fuera de [0, 1e-4] (hasta 10000 \
                 cM/Mb): {}",
                fields[2],
                map.rate_unit(),
                if map.of_founders() {
                    RECOMBINATION_CEILING_REASON
                } else {
                    CROSS_CEILING_REASON
                }
            ));
        }
        let slot = *index.entry(fields[0]).or_insert_with(|| {
            map.sequences.push(MapSequence {
                id: fields[0].to_owned(),
                starts: Vec::new(),
                rates: Vec::new(),
                filled: position,
                lines: Vec::new(),
            });
            map.sequences.len() - 1
        });
        let sequence = &mut map.sequences[slot];
        if let Some(last) = sequence.starts.len().checked_sub(1) {
            let previous = sequence.position(last);
            if position <= previous {
                return error(format!(
                    "{at}: las posiciones de la secuencia «{}» deben crecer estrictamente: \
                     {position} después de {previous} (línea {})",
                    sequence.id,
                    sequence.lines.last().copied().unwrap_or(0)
                ));
            }
            sequence.starts.push(position);
        } else {
            // El tramo anterior a la primera fila no tiene información: se
            // rellena con la tasa de esa fila (V2-REC-03).
            sequence.starts.push(0);
        }
        sequence.rates.push(rate);
        sequence.lines.push(line);
    }
    Ok(map)
}

/// El diseño de un cruce (V3-CRU-03): `f1` y `f2` (entrega 26),
/// `backcross`, `ril` y `dh` (entrega 27).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Design {
    /// Un gameto de A y uno de B.
    F1,
    /// Dos gametos de la planta F1.
    F2,
    /// El retrocruce BC*n*, `n` de 1 a [`MAX_CROSS_GENERATIONS`]: un gameto
    /// de A y uno de la planta F1 (BC1) o del BC anterior.
    Backcross(u32),
    /// La RIL hasta la generación filial `g`, de 2 a
    /// [`MAX_CROSS_GENERATIONS`]: una F2 y autofecundaciones.
    Ril(u32),
    /// Un gameto de la planta F1, duplicado.
    Dh,
}

impl Design {
    /// El valor de `design` en la configuración.
    #[must_use]
    pub fn key(self) -> &'static str {
        match self {
            Self::F1 => "f1",
            Self::F2 => "f2",
            Self::Backcross(_) => "backcross",
            Self::Ril(_) => "ril",
            Self::Dh => "dh",
        }
    }
}

/// El máximo de `generation` y de `backcrosses` (cuestión 3 de la
/// especificación de la versión 3): más ya es desmesurado.
pub const MAX_CROSS_GENERATIONS: u32 = 50;

/// La versión de gps que trae las claves y las secciones que la entrega 28
/// aún rechaza con `[[crosses]]` (V3-CRU-02 y V3-CRU-05).
const CROSSES_FINAL: &str = "3.0.0";

/// Un cruce validado de `[[crosses]]` (V3-CRU-01 a V3-CRU-04, V3-PAR-04 y
/// V3-MEI-04).
#[derive(Clone, Debug, PartialEq)]
pub struct Cross {
    pub id: String,
    pub design: Design,
    /// A y B, individuos de `[[populations]]`; pueden ser el mismo.
    pub parents: [String; 2],
    /// Descendientes.
    pub size: usize,
    /// La tasa uniforme de entrecruzamiento por base y meiosis, en
    /// `[0, 1e-4]`, o el mapa (V3-MEI-04 y V3-MEI-05).
    pub recombination: Recombination,
    /// Purificar los parentales: cada uno se sustituye por un doble
    /// haploide suyo, `<id>_A` y `<id>_B` (V3-PAR-04).
    pub inbred_parents: bool,
    /// Los individuos del cruce en el orden de V3-NOM-03: `<id>_A` y
    /// `<id>_B` (con purificación), `<id>_F1` (salvo en `f1`) y los
    /// descendientes `<id>_<n>`, con ceros a la izquierda según `size`.
    pub individuals: Vec<String>,
}

impl Cross {
    /// Si el cruce escribe la planta F1 (`<id>_F1`), que va entonces detrás
    /// de los parentales purificados (V3-NOM-01 y V3-NOM-02).
    #[must_use]
    pub fn has_plant(&self) -> bool {
        self.design != Design::F1
    }

    /// La tasa uniforme, si el cruce no lleva mapa.
    #[must_use]
    pub fn uniform_rate(&self) -> Option<f64> {
        match &self.recombination {
            Recombination::Uniform(rate) => Some(*rate),
            Recombination::Map(_) => None,
        }
    }
}

/// Un escenario validado.
#[derive(Clone, Debug, PartialEq)]
pub struct Scenario {
    pub seed: Option<RootSeed>,
    pub ploidy: u8,
    pub reference: ReferenceSource,
    pub snvs: SnvSource,
    pub populations: Vec<Population>,
    pub microsatellites: Option<MicrosatelliteConfig>,
    pub reads: Option<ReadsConfig>,
    pub structural: Option<StructuralConfig>,
    pub private: Option<PrivateConfig>,
    pub roh: Option<RohConfig>,
    pub haplotypes: bool,
    /// Escribir el fichero chain de cada individuo (`chain` de `[output]`,
    /// F1-VER-09).
    pub chain: bool,
    /// Los fundadores generados con msprime; `None` sin `[founders]`.
    pub founders: Option<Founders>,
    /// Escribir la genealogía de cada secuencia, `trees/<secuencia>.trees`
    /// (`trees` de `[output]`, V2-SAL-02); solo con `[founders]`.
    pub trees: bool,
    /// Los cruces de `[[crosses]]`, en su orden; vacía sin ellos
    /// (versión 3).
    pub crosses: Vec<Cross>,
}

/// `individual_inbreeding` de la población `population` (F1-IND-06 y
/// F1-IND-07): el modelo, sus claves (las del otro modelo no valen y la
/// falta de una es un error, con la clave nombrada) y sus límites, con la
/// condición que falla.
fn individual_model(
    population: &str,
    raw: RawIndividualInbreeding,
) -> Result<IndividualInbreeding, String> {
    let fail = |detail: String| {
        error(format!(
            "la población «{population}»: individual_inbreeding {detail}"
        ))
    };
    let (own, foreign) = match raw.model.as_str() {
        "uniform" => (
            [("min", raw.min), ("max", raw.max)],
            [("mean", raw.mean), ("sd", raw.sd)],
        ),
        "beta" => (
            [("mean", raw.mean), ("sd", raw.sd)],
            [("min", raw.min), ("max", raw.max)],
        ),
        other => {
            return fail(format!(
                "admite los modelos «uniform» y «beta», no «{other}»"
            ));
        }
    };
    if let Some((key, _)) = foreign.iter().find(|(_, value)| value.is_some()) {
        return fail(format!(
            "con el modelo «{}» no admite la clave `{key}`",
            raw.model
        ));
    }
    let mut values = [0.0; 2];
    for (slot, (key, value)) in values.iter_mut().zip(own) {
        match value {
            Some(value) => *slot = value,
            None => {
                return fail(format!(
                    "con el modelo «{}» necesita la clave `{key}`",
                    raw.model
                ));
            }
        }
    }
    let [first, second] = values;
    if raw.model == "uniform" {
        let (min, max) = (first, second);
        if !min.is_finite() || !max.is_finite() || min < 0.0 || min > max || max > 1.0 {
            return fail("necesita 0 ≤ min ≤ max ≤ 1".to_owned());
        }
        return Ok(IndividualInbreeding::Uniform { min, max });
    }
    let (mean, sd) = (first, second);
    if !(mean > 0.0 && mean < 1.0) {
        return fail(format!("con la beta necesita 0 < mean < 1; mean = {mean}"));
    }
    if !(sd.is_finite() && sd >= 0.0) {
        return fail(format!(
            "con la beta necesita una sd finita y sd ≥ 0; sd = {sd}"
        ));
    }
    // Con `sd² < mean × (1 − mean)`, el cociente de `ν` redondea al menos a
    // `1 + 2⁻⁵²` (la división de IEEE 754 redondea bien), así que `α` y `β`
    // salen positivos.
    if sd * sd >= mean * (1.0 - mean) {
        return fail(format!(
            "con la beta necesita sd² < mean × (1 − mean); mean = {mean}, sd = {sd}"
        ));
    }
    // `sd = -0.0` pasa `sd >= 0.0`; se publica como `0.0`, no como `-0.0`.
    Ok(IndividualInbreeding::Beta { mean, sd: sd.abs() })
}

fn error<T>(detail: impl Into<String>) -> Result<T, String> {
    Err(detail.into())
}

impl Scenario {
    /// Lee y valida el TOML del fichero `path`.
    pub fn load(path: &Path) -> Result<Self, String> {
        Self::load_with_base(path, path.parent().unwrap_or(Path::new(".")))
    }

    /// Como `load`, con las rutas relativas resueltas contra `base`.
    pub fn load_with_base(path: &Path, base: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("no se puede leer la configuración {}: {e}", path.display()))?;
        Self::parse(&text, base)
    }

    /// Los ficheros de entrada que lee el escenario (FASTA, sitios con
    /// frecuencia, genotipos, cambios), ya resueltos contra la base.
    #[must_use]
    pub fn input_files(&self) -> Vec<&Path> {
        let mut files = Vec::new();
        if let ReferenceSource::Supplied { fasta } = &self.reference {
            files.push(fasta.as_path());
        }
        match &self.snvs.frequencies {
            Some(FrequencyFile::Tsv(path) | FrequencyFile::Vcf(path)) => files.push(path),
            None => {}
        }
        files.extend(self.snvs.genotypes.as_deref());
        files.extend(self.snvs.changes.as_deref());
        files.extend(self.structural.as_ref().and_then(|s| s.list.as_deref()));
        files.extend(self.roh.as_ref().and_then(|r| r.list.as_deref()));
        files.extend(self.founders.as_ref().map(|f| f.model_path.as_path()));
        files.extend(self.founders.as_ref().and_then(|f| match &f.recombination {
            Recombination::Map(map) => Some(map.path.as_path()),
            Recombination::Uniform(_) => None,
        }));
        // El mapa de cada cruce, para la huella de reanudación de un lote
        // (V3-LOT-01, como V2-LOT-03 con el de los fundadores).
        files.extend(self.crosses.iter().filter_map(|c| match &c.recombination {
            Recombination::Map(map) => Some(map.path.as_path()),
            Recombination::Uniform(_) => None,
        }));
        files
    }

    /// Valida el texto TOML; `base` es el directorio de las rutas relativas.
    pub fn parse(text: &str, base: &Path) -> Result<Self, String> {
        let mut raw: RawConfig =
            toml::from_str(text).map_err(|e| format!("configuración inválida: {e}"))?;
        let seed = raw.seed.as_deref().map(RootSeed::parse).transpose()?;
        let ploidy = raw.ploidy.unwrap_or(2);
        if !(1..=10).contains(&ploidy) {
            return error(format!("ploidy debe estar entre 1 y 10; vale {ploidy}"));
        }
        let founders = match raw.founders.take() {
            None => None,
            Some(founders) => {
                check_founders_compatibility(&raw)?;
                let founders = parse_founders(founders, base)?;
                check_founders_microsatellites(&founders, raw.microsatellites.as_ref())?;
                // V2-AUT-01: la autofecundación (V3-AUT-01) forma las dos
                // copias de un diploide, y el reescalado de Nordborg es el
                // suyo.
                if founders.selfing.is_some() && ploidy != 2 {
                    return error(format!(
                        "[founders] selfing (la autofecundación) solo se admite en diploides, \
                         con ploidy = 2; vale ploidy = {ploidy}"
                    ));
                }
                Some(founders)
            }
        };
        let trees = raw.output.as_ref().and_then(|o| o.trees).unwrap_or(false);
        if trees && founders.is_none() {
            return error(
                "[output] trees = true necesita la sección [founders]: la genealogía solo \
                 existe con fundadores generados",
            );
        }
        let reference = parse_reference(raw.reference, base)?;
        // Con la referencia simulada, las secuencias y sus longitudes ya se
        // conocen: el mapa se comprueba contra ellas aquí, y un lote lo
        // rechaza antes de lanzar nada. Con un FASTA, al cargarlo
        // ([`crate::founders::load`], que lo comprueba siempre).
        if let (
            Some(Founders {
                recombination: Recombination::Map(map),
                ..
            }),
            ReferenceSource::Simulated { sequences, .. },
        ) = (&founders, &reference)
        {
            map.check_reference(
                sequences
                    .iter()
                    .map(|(id, length)| (id.as_str(), *length as u64)),
            )?;
        }
        let snvs = match raw.snvs {
            None => SnvSource::default(),
            Some(snvs) => parse_snvs(snvs, base)?,
        };
        let generated = snvs.generated.is_some();
        let draws = snvs
            .generated
            .as_ref()
            .is_some_and(GeneratedSnvs::draws_sites);
        if raw.populations.is_empty() {
            return error("hace falta al menos una población en [[populations]]");
        }
        let mut populations = Vec::with_capacity(raw.populations.len());
        let mut all_ids: HashSet<String> = HashSet::new();
        for population in raw.populations {
            let population = parse_population(population, ploidy, generated, draws)?;
            if populations
                .iter()
                .any(|p: &Population| p.id == population.id)
            {
                return error(format!("la población «{}» está repetida", population.id));
            }
            if all_ids.len() + population.individuals.len() > MAX_INDIVIDUALS {
                return error(format!(
                    "el escenario no puede tener más de {MAX_INDIVIDUALS} individuos"
                ));
            }
            for id in &population.individuals {
                if !all_ids.insert(id.clone()) {
                    return error(format!("el individuo «{id}» está repetido"));
                }
            }
            populations.push(population);
        }
        let microsatellites = raw
            .microsatellites
            .map(|raw| parse_microsatellites(raw, &reference, founders.is_some()))
            .transpose()?;
        let reads = raw.reads.map(parse_reads).transpose()?;
        if let Some(reads) = &reads {
            check_exchange(reads, &populations)?;
        }
        if reads.as_ref().is_some_and(|r| r.stutter.is_some()) && microsatellites.is_none() {
            return error("[reads.stutter] necesita la sección [microsatellites]");
        }
        let structural = raw
            .structural
            .map(|raw| parse_structural(raw, base, snvs.generated.as_ref()))
            .transpose()?;
        let private = raw
            .private
            .map(|raw| parse_private(raw, snvs.generated.as_ref()))
            .transpose()?;
        let roh = raw
            .roh
            .map(|raw| parse_roh(raw, ploidy, base))
            .transpose()?;
        let crosses = match raw.crosses {
            None => Vec::new(),
            Some(crosses) => {
                let excluded = Excluded {
                    index_hopping: reads
                        .as_ref()
                        .is_some_and(|r| r.index_hopping_rate.is_some()),
                    contamination: reads.as_ref().is_some_and(ReadsConfig::contaminates),
                };
                let context = CrossContext {
                    ploidy,
                    base,
                    reference: &reference,
                    excluded,
                    populations: &populations,
                };
                parse_crosses(crosses, &context, &mut all_ids)?
            }
        };
        Ok(Self {
            seed,
            ploidy,
            reference,
            snvs,
            populations,
            microsatellites,
            reads,
            structural,
            private,
            roh,
            haplotypes: raw
                .output
                .as_ref()
                .and_then(|o| o.haplotypes)
                .unwrap_or(false),
            chain: raw.output.and_then(|o| o.chain).unwrap_or(false),
            founders,
            trees,
            crosses,
        })
    }

    /// Los parámetros efectivos, para `scenario.json`. Las rutas se escriben
    /// tal como resultaron, sin el directorio de la configuración.
    #[must_use]
    pub fn effective_json(&self) -> Value {
        let reference = match &self.reference {
            ReferenceSource::Simulated {
                sequences,
                composition,
            } => json!({
                "kind": "simulated",
                "composition": {"A": composition[0], "C": composition[1], "G": composition[2], "T": composition[3]},
                "sequences": sequences.iter().map(|(id, length)| json!({"id": id, "length": length})).collect::<Vec<_>>(),
            }),
            ReferenceSource::Supplied { fasta } => json!({
                "kind": "supplied",
                "fasta": file_name(fasta),
            }),
        };
        let (tsv, vcf) = match &self.snvs.frequencies {
            None => (None, None),
            Some(FrequencyFile::Tsv(path)) => (Some(file_name(path)), None),
            Some(FrequencyFile::Vcf(path)) => (None, Some(file_name(path))),
        };
        let snvs = json!({
            "tsv": tsv,
            "vcf": vcf,
            "genotypes": self.snvs.genotypes.as_deref().map(file_name),
            "changes": self.snvs.changes.as_deref().map(file_name),
            "generated": self.snvs.generated.as_ref().map(|generated| json!({
                "snps": count_json(generated.snps),
                "indels": generated.indels.map(count_json),
                "insertion_fraction": generated.insertion_fraction,
                "length_geometric_p": generated.length_geometric_p,
                "max_indel_length": generated.max_indel_length,
                "substitution_profile": match generated.substitution {
                    SubstitutionProfile::Uniform => "uniform",
                    SubstitutionProfile::HumanHarris2017 => "human_harris2017_approx",
                },
                "outside_weight": generated.outside_weight,
                "regions": generated.regions.iter().map(|r| json!({
                    "sequence": r.sequence, "start": r.start, "end": r.end, "weight": r.weight,
                })).collect::<Vec<_>>(),
            })),
        });
        let mut parameters = json!({
            "ploidy": self.ploidy,
            "reference": reference,
            "snvs": snvs,
            "populations": self.populations.iter().map(|p| {
                let mut population = json!({
                    "id": p.id,
                    "size": p.individuals.len(),
                    "individual_ids": p.individuals,
                    "inbreeding": p.inbreeding,
                    "frequencies": p.spectrum.as_ref().map(|s| spectrum_json(p.model.as_deref(), s)),
                });
                // Las claves nuevas solo con lo nuevo: sin ello, la salida es
                // la de antes byte a byte.
                if let Some(model) = p.individual_inbreeding {
                    population["individual_inbreeding"] = match model {
                        IndividualInbreeding::Uniform { min, max } => {
                            json!({"model": "uniform", "min": min, "max": max})
                        }
                        IndividualInbreeding::Beta { mean, sd } => {
                            json!({"model": "beta", "mean": mean, "sd": sd})
                        }
                    };
                }
                population
            }).collect::<Vec<_>>(),
            "reads": self.reads.as_ref().map(|r| json!({
                "coverage": r.coverage,
                "read_length": r.profile.read_length,
                "insert_mean": r.profile.insert.mean,
                "insert_sd": r.profile.insert.sd,
                "insert_min": r.profile.insert.min,
                "insert_max": r.profile.insert.max,
                "errors": r.errors,
                "profile": r.profile.id,
                "stutter": r.stutter.as_ref().map(|s| json!({
                    "algorithm": "stutter-v2 sin PCR",
                    "steps": STUTTER_STEPS,
                    "step_weights": s.step_weights,
                    "rates_by_motif_length": s.rates,
                })),
                "pcr": r.pcr.as_ref().map(|p| pcr_json(p, r.stutter.is_some())),
            })),
            "microsatellites": self.microsatellites.as_ref().map(|m| json!({
                "min_copies": m.criteria.min_copies,
                "max_units": m.criteria.max_units,
                // Con fundadores no hay deslizamiento de la versión 1
                // (V2-SSR-02): ni media de pasos ni sus limitaciones.
                "mean_steps": self.founders.is_none().then_some(m.slippage.mean_steps),
                "expansion_bias": m.slippage.expansion_bias,
                "planting_margin": PLANTING_MARGIN,
                "slippage_limitations": self.founders.is_none().then_some(SLIPPAGE_LIMITATIONS),
                "planted": m.planted.iter().map(|row| json!({
                    "motif": String::from_utf8_lossy(&row.motif),
                    "per_mb": row.per_mb,
                    "mean_extra_copies": row.mean_extra_copies,
                })).collect::<Vec<_>>(),
            })),
            "structural": self.structural.as_ref().map(structural_json),
            "haplotypes": self.haplotypes,
        });
        // Con las dos desviaciones en 0 (la curva fija de antes de E8b) no
        // hay clave: la salida es la de antes byte a byte.
        if let Some(spread) = self
            .reads
            .as_ref()
            .map(|r| r.profile.quality_spread)
            .filter(|spread| spread.varies())
        {
            parameters["reads"]["quality"] = json!({
                "model": "curva + desplazamiento por lectura + desplazamiento por base \
                          (normales redondeados, el de la base corregido para que el \
                          error medio de cada ciclo sea el de la curva), llevada al \
                          nivel más cercano; error con 10^(-Q/10) del nivel escrito",
                "read_sd": spread.read_sd,
                "base_sd": spread.base_sd,
                "levels": QUALITY_LEVELS,
            });
        }
        // Las salidas de la entrega 10, solo si se piden: sin ellas, la salida
        // es la de antes byte a byte (F1-LEC-11, F1-VER-09).
        if self.reads.as_ref().is_some_and(|r| r.stutter_events) {
            parameters["reads"]["stutter"]["write_events"] = json!(true);
        }
        if self.chain {
            parameters["chain"] = json!(true);
        }
        // La genealogía, solo si se pide, y solo puede pedirse con
        // `[founders]`: sin fundadores, la salida es la de antes byte a byte
        // (V2-SAL-02). El bloque `founders` (V2-SAL-01) lo escribe quien
        // ejecuta los fundadores.
        if self.trees {
            parameters["trees"] = json!(true);
        }
        // La lista de microsatélites, solo si se pide: sin ella, la salida es
        // la de antes byte a byte (F1-VER-10).
        if self
            .microsatellites
            .as_ref()
            .is_some_and(|m| m.write_tracts)
        {
            parameters["microsatellites"]["write_tracts"] = json!(true);
        }
        if let Some(rate) = self.reads.as_ref().and_then(|r| r.chimera_rate) {
            parameters["reads"]["chimeras"] = json!({ "rate": rate });
        }
        if let Some(rate) = self.reads.as_ref().and_then(|r| r.index_hopping_rate) {
            parameters["reads"]["index_hopping"] = json!({ "rate": rate });
        }
        if let Some(reads) = self.reads.as_ref().filter(|r| r.contaminates()) {
            let range = reads.contamination;
            parameters["reads"]["contamination"] = json!({
                "model": range.map(|_| "uniform"),
                "min": range.map(|(min, _)| min),
                "max": range.map(|(_, max)| max),
                "limitations": CONTAMINATION_LIMITATIONS,
            });
            // Los donantes indicados, solo con la lista (F1-LEC-10).
            if !reads.donors.is_empty() {
                parameters["reads"]["contamination"]["donors"] = reads
                    .donors
                    .iter()
                    .map(|d| json!({"receptor": d.receptor, "donor": d.donor, "fraction": d.fraction}))
                    .collect();
            }
        }
        if let Some(private) = &self.private {
            parameters["private"] = private_json(private);
        }
        // Los cruces, solo con ellos: sin `[[crosses]]`, la salida es la de
        // antes byte a byte (V3-VER-04).
        if !self.crosses.is_empty() {
            parameters["crosses"] = self.crosses.iter().map(cross_json).collect();
        }
        if let Some(roh) = &self.roh {
            let draw = roh.draw.as_ref();
            parameters["roh"] = json!({
                "poisson_mean_per_individual": draw.map(|d| d.mean),
                "min_length": draw.map(|d| d.min_length),
                "max_length": draw.map(|d| d.max_length),
            });
            // La lista, solo si la hay (F1-IND-07).
            if let Some(list) = &roh.list {
                parameters["roh"]["list"] = json!(file_name(list));
            }
        }
        parameters
    }

    /// Todos los individuos, en el orden de las columnas del VCF, con el
    /// índice de su población.
    #[must_use]
    pub fn individuals(&self) -> Vec<(String, usize)> {
        self.populations
            .iter()
            .enumerate()
            .flat_map(|(index, population)| {
                population
                    .individuals
                    .iter()
                    .map(move |id| (id.clone(), index))
            })
            .collect()
    }

    /// El donante indicado de cada individuo (F1-LEC-10), en el orden de las
    /// columnas: la columna del donante y la fracción; vacía sin donantes
    /// indicados. Los nombres ya se comprobaron al validar.
    #[must_use]
    pub fn designated_donors(&self) -> Vec<Option<(usize, f64)>> {
        let donors = self.reads.as_ref().map_or(&[][..], |r| &r.donors[..]);
        if donors.is_empty() {
            return Vec::new();
        }
        let individuals = self.individuals();
        let column = |id: &str| {
            individuals
                .iter()
                .position(|(other, _)| other == id)
                .expect("checked when validating")
        };
        let mut designated = vec![None; individuals.len()];
        for entry in donors {
            designated[column(&entry.receptor)] = Some((column(&entry.donor), entry.fraction));
        }
        designated
    }
}

/// Los parámetros efectivos de la PCR; el tartamudeo clonal solo con
/// tartamudeo.
fn pcr_json(pcr: &PcrModel, stutter: bool) -> Value {
    json!({
        "algorithm": PCR_ALGORITHM,
        "duplicate_fraction_requested": pcr.duplicate_fraction,
        "mean_pairs_per_molecule": pcr.mean_pairs_per_molecule,
        "inversion_method": INVERSION_METHOD,
        "cycles": pcr.cycles,
        "efficiency": pcr.efficiency,
        "early_cycles": pcr.early_cycles,
        "max_family_size": MAX_FAMILY_SIZE,
        "gc_curve": pcr.gc_curve.knots,
        "gc_max_attempts": GC_MAX_ATTEMPTS,
        "clonal_stutter": stutter.then(|| json!({
            "algorithm": CLONAL_STUTTER_ALGORITHM,
            "formula": CLONAL_FORMULA,
            "homopolymer_pcr_fold": pcr.homopolymer_fold,
            "with_pcr_fractions": pcr.with_pcr,
            "with_pcr_fractions_source": "Gymrek (2016), table 1, CC BY 4.0",
            "without_pcr_fractions": PCR_FREE_RATES,
            "per_cycle_probability_at_reference_length": pcr.per_cycle_at_reference(),
            "coarse": true,
            "coarse_reason": CLONAL_COARSE_REASON,
        })),
    })
}

/// Los parámetros efectivos de las variantes privadas.
fn private_json(private: &PrivateConfig) -> Value {
    let amount = |amount: Amount| match amount {
        Amount::Mean(value) => json!({"poisson_mean_per_copy": value}),
        Amount::PerMb(value) => json!({"poisson_density_per_mb_of_copy": value}),
    };
    json!({
        "snps": amount(private.snps),
        "indels": amount(private.indels),
        "max_extra_carriers": private.max_extra_carriers,
        "insertion_fraction": private.insertion_fraction,
        "length_geometric_p": private.length_geometric_p,
        "max_indel_length": private.max_indel_length,
        "substitution_profile": match private.substitution {
            SubstitutionProfile::Uniform => "uniform",
            SubstitutionProfile::HumanHarris2017 => "human_harris2017_approx",
        },
        "max_attempts": PRIVATE_MAX_ATTEMPTS,
        "position": "uniform over the whole reference",
        "limitations": PRIVATE_LIMITATIONS,
    })
}

/// `[private]`: una media o una densidad por Mb para SNP y otra para
/// *indels* (sin ninguna, 0), y el máximo de portadores extra. La forma de
/// los *indels* y el perfil de sustituciones son los de la matriz generada
/// (`generated`) o, sin ella, los de por omisión.
fn parse_private(
    raw: RawPrivate,
    generated: Option<&GeneratedSnvs>,
) -> Result<PrivateConfig, String> {
    let amount = |mean: Option<f64>, per_mb: Option<f64>, what: &str| {
        let amount = match (mean, per_mb) {
            (None, None) => return Ok(None),
            (Some(value), None) => Amount::Mean(value),
            (None, Some(value)) => Amount::PerMb(value),
            (Some(_), Some(_)) => {
                return error(format!(
                    "[private] lleva {what}_mean o {what}_per_mb, no los dos"
                ));
            }
        };
        let (Amount::Mean(value) | Amount::PerMb(value)) = amount;
        if !value.is_finite() || !(0.0..=1e6).contains(&value) {
            return error(format!(
                "[private] la media o densidad de {what} debe ser finita y estar en [0, 10^6]"
            ));
        }
        Ok(Some(amount))
    };
    let snps = amount(raw.snp_mean, raw.snp_per_mb, "snp")?;
    let indels = amount(raw.indel_mean, raw.indel_per_mb, "indel")?;
    if snps.is_none() && indels.is_none() {
        return error("[private] necesita snp_mean, snp_per_mb, indel_mean o indel_per_mb");
    }
    Ok(PrivateConfig {
        snps: snps.unwrap_or(Amount::Mean(0.0)),
        indels: indels.unwrap_or(Amount::Mean(0.0)),
        max_extra_carriers: raw.max_extra_carriers.unwrap_or(0),
        insertion_fraction: generated.map_or(DEFAULT_INSERTION_FRACTION, |g| g.insertion_fraction),
        length_geometric_p: generated.map_or(DEFAULT_LENGTH_GEOMETRIC_P, |g| g.length_geometric_p),
        max_indel_length: generated.map_or(MAX_INDEL_LENGTH, |g| g.max_indel_length),
        substitution: generated.map_or(SubstitutionProfile::Uniform, |g| g.substitution),
    })
}

/// `[roh]`: solo en diploides; lo sorteado (las tres claves, con media en
/// [0, 10^6] y `1 ≤ min_length ≤ max_length ≤ 10^9`), la lista explícita o
/// las dos (F1-IND-07). Sin lista, lo sorteado es obligatorio.
fn parse_roh(raw: RawRoh, ploidy: u8, base: &Path) -> Result<RohConfig, String> {
    if ploidy != 2 {
        return error("[roh] (tramos de homocigosis) solo se admite en diploides");
    }
    let list = raw.list.map(|path| base.join(path));
    let draw = match (raw.mean, raw.min_length, raw.max_length) {
        (None, None, None) if list.is_some() => None,
        (Some(mean), Some(min_length), Some(max_length)) => {
            if !mean.is_finite() || !(0.0..=1e6).contains(&mean) {
                return error("[roh] mean debe ser finita y estar en [0, 10^6]");
            }
            if min_length == 0 || min_length > max_length || max_length > 1_000_000_000 {
                return error("[roh] hace falta 1 ≤ min_length ≤ max_length ≤ 10^9");
            }
            Some(RohDraw {
                mean,
                min_length,
                max_length,
            })
        }
        _ if list.is_some() => {
            return error("[roh] mean, min_length y max_length van las tres o ninguna");
        }
        _ => {
            return error("[roh] necesita mean, min_length y max_length (obligatorias sin `list`)");
        }
    };
    Ok(RohConfig { draw, list })
}

/// Los parámetros efectivos de los estructurales.
fn structural_json(structural: &StructuralConfig) -> Value {
    let mut value = json!({
        "list": structural.list.as_deref().map(file_name),
        "min_length": MIN_LENGTH,
        "max_length": MAX_LENGTH,
        "explicit_max_length": EXPLICIT_MAX_LENGTH,
        "max_copies": MAX_COPIES,
        "max_attempts": MAX_ATTEMPTS,
        "insertion_content": "bases al azar con la composición de la referencia; la última, distinta del ancla",
        "divergence_indel_lengths": {
            "length_geometric_p": structural.indel_length_p,
            "max_length": structural.indel_max_length,
        },
    });
    for class in Class::ALL {
        value[class.key()] =
            structural
                .classes
                .iter()
                .find(|(c, _)| *c == class)
                .map_or(Value::Null, |(_, p)| {
                    let mut entry = json!({
                        "poisson_mean_per_copy": p.mean,
                        "min_length": p.min_length,
                        "max_length": p.max_length,
                    });
                    if class == Class::TandemDuplication {
                        entry["copies"] = json!(p.copies);
                    }
                    if class.is_duplication() {
                        entry["divergence"] = json!(p.divergence);
                        entry["divergence_indel_fraction"] = json!(p.divergence_indel_fraction);
                        entry["inverted_fraction"] = json!(p.inverted_fraction);
                    }
                    entry
                });
    }
    value
}

/// `[structural]`: la lista explícita y una sección por clase sorteada. La
/// dispersa va la última: se sortea después de las demás. Los *indels* de la
/// divergencia siguen la ley de longitud de la matriz generada (`generated`)
/// o, sin ella, la de por omisión.
fn parse_structural(
    raw: RawStructural,
    base: &Path,
    generated: Option<&GeneratedSnvs>,
) -> Result<StructuralConfig, String> {
    let mut classes = Vec::new();
    for (class, section) in [
        (Class::Deletion, raw.deletions),
        (Class::Insertion, raw.insertions),
        (Class::TandemDuplication, raw.tandem_duplications),
        (Class::Inversion, raw.inversions),
        (Class::DispersedDuplication, raw.dispersed_duplications),
    ] {
        let Some(section) = section else { continue };
        let name = format!("[structural.{}]", class.key());
        if !section.mean.is_finite() || section.mean < 0.0 || section.mean > 1e6 {
            return error(format!("{name} mean debe ser finita y estar en [0, 10^6]"));
        }
        let min_length = section.min_length.unwrap_or(DEFAULT_MIN_LENGTH);
        let max_length = section
            .max_length
            .unwrap_or(DEFAULT_MAX_LENGTH.max(min_length));
        if min_length < MIN_LENGTH || min_length > max_length {
            return error(format!(
                "{name} hace falta {MIN_LENGTH} ≤ min_length ≤ max_length"
            ));
        }
        if max_length > MAX_LENGTH {
            return error(format!(
                "{name} max_length debe ser como mucho {MAX_LENGTH} (el tope de un estructural)"
            ));
        }
        let copies = match (class, section.copies) {
            (Class::TandemDuplication, copies) => {
                let copies = copies.unwrap_or(DEFAULT_COPIES);
                if !(2..=MAX_COPIES).contains(&copies) {
                    return error(format!("{name} copies debe estar entre 2 y {MAX_COPIES}"));
                }
                copies
            }
            (_, None) => 1,
            (_, Some(_)) => {
                return error(format!(
                    "{name}: copies solo se admite en [structural.tandem_duplications]"
                ));
            }
        };
        let mut parameters = ClassConfig::new(section.mean, min_length, max_length, copies);
        for (key, value, slot) in [
            ("divergence", section.divergence, &mut parameters.divergence),
            (
                "divergence_indel_fraction",
                section.divergence_indel_fraction,
                &mut parameters.divergence_indel_fraction,
            ),
            (
                "inverted_fraction",
                section.inverted_fraction,
                &mut parameters.inverted_fraction,
            ),
        ] {
            let Some(value) = value else { continue };
            if !class.is_duplication() {
                return error(format!(
                    "{name}: {key} solo se admite en [structural.tandem_duplications] y \
                     [structural.dispersed_duplications]"
                ));
            }
            if !(0.0..=1.0).contains(&value) {
                return error(format!("{name} {key} debe estar en [0, 1]"));
            }
            *slot = value;
        }
        classes.push((class, parameters));
    }
    let list = raw.list.map(|path| base.join(path));
    if classes.is_empty() && list.is_none() {
        return error(
            "[structural] necesita `list` o alguna de [structural.deletions], insertions, \
             tandem_duplications, inversions o dispersed_duplications",
        );
    }
    let (indel_length_p, indel_max_length) = generated.map_or(
        (DEFAULT_LENGTH_GEOMETRIC_P, MAX_INDEL_LENGTH),
        |generated| (generated.length_geometric_p, generated.max_indel_length),
    );
    Ok(StructuralConfig {
        classes,
        list,
        indel_length_p,
        indel_max_length,
    })
}

fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |name| name.to_string_lossy().into_owned(),
    )
}

fn count_json(count: Count) -> Value {
    match count {
        Count::Exact(value) => json!({"exact": value}),
        Count::Mean(value) => json!({"poisson_mean": value}),
        Count::Density(value) => json!({"poisson_density_per_base": value}),
    }
}

fn spectrum_json(model: Option<&str>, spectrum: &Spectrum) -> Value {
    json!({
        "model": model,
        "exact": spectrum.exact,
        "components": spectrum.components.iter().map(|c| match c {
            Component::Fixed { value, weight } => json!({"fixed": value, "weight": weight}),
            Component::Interval { min, max, weight, log } =>
                json!({"min": min, "max": max, "weight": weight, "log": log}),
        }).collect::<Vec<_>>(),
    })
}

/// Lo que no se admite junto a `[founders]` (V2-SUM-01, V2-AUT-03,
/// V2-FUN-03), comprobado sobre el TOML leído y antes de validar nada más,
/// para que el mensaje diga qué hacer con los fundadores y no otra cosa.
fn check_founders_compatibility(raw: &RawConfig) -> Result<(), String> {
    if let Some(snvs) = &raw.snvs {
        let snp_count = "la tasa de SNP de los fundadores es [founders] snp_rate";
        let indel_count = "los indels de los fundadores salen de la genealogía, con la tasa \
                           [founders] indel_rate y la forma de insertion_fraction, \
                           length_geometric_p y max_indel_length de [snvs]";
        let density = "quítala: con [founders], dónde caen las variantes lo decide la genealogía";
        let generated = [
            ("`snps`", snvs.snps.is_some(), snp_count),
            ("`snp_mean`", snvs.snp_mean.is_some(), snp_count),
            ("`snp_density`", snvs.snp_density.is_some(), snp_count),
            ("`indels`", snvs.indels.is_some(), indel_count),
            ("`indel_mean`", snvs.indel_mean.is_some(), indel_count),
            ("`indel_density`", snvs.indel_density.is_some(), indel_count),
            ("`outside_weight`", snvs.outside_weight.is_some(), density),
            ("[[snvs.regions]]", snvs.regions.is_some(), density),
        ];
        if let Some((key, _, what)) = generated.iter().find(|(_, present, _)| *present) {
            return error(format!(
                "[snvs] {key} no se admite con [founders]: duplicaría, sin ligamiento, lo que da \
                 la genealogía; {what}"
            ));
        }
    }
    for population in &raw.populations {
        let id = &population.id;
        check_identifier("el identificador de población", id)?;
        // Las reglas de gps (letras y cifras ASCII y `_ . | + -`) y las de
        // demes (un identificador válido de Python, `str.isidentifier()` en
        // demes 0.2.3) a la vez: letras y cifras ASCII y `_`, sin empezar
        // por cifra.
        if id.starts_with(|c: char| c.is_ascii_digit())
            || !id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
        {
            return error(format!(
                "la población «{id}»: con [founders], su id nombra un deme del modelo y debe \
                 ser también un nombre válido de demes: solo letras y cifras ASCII y `_`, sin \
                 empezar por cifra"
            ));
        }
        let selfing = "toda la endogamia de los fundadores sale de la autofecundación: usa \
                       [founders] selfing, la tasa de autofecundación";
        if population.inbreeding.is_some() {
            return error(format!(
                "la población «{id}»: `inbreeding` no se admite con [founders]; {selfing}"
            ));
        }
        if population.individual_inbreeding.is_some() {
            return error(format!(
                "la población «{id}»: `individual_inbreeding` no se admite con [founders]; \
                 {selfing}"
            ));
        }
        if population.frequencies.is_some() {
            return error(format!(
                "la población «{id}»: `frequencies` no se admite con [founders]: las \
                 frecuencias salen de la genealogía (solo se usa con la matriz generada)"
            ));
        }
    }
    if raw.roh.is_some() {
        return error(
            "[roh] no se admite con [founders]: publicaría tramos de homocigosis que no existen; \
             toda la endogamia de los fundadores sale de la autofecundación: usa [founders] \
             selfing, la tasa de autofecundación",
        );
    }
    if raw
        .microsatellites
        .as_ref()
        .is_some_and(|m| m.mean_steps.is_some())
    {
        return error(
            "[microsatellites] mean_steps no se admite con [founders]: el número de pasos de \
             cada microsatélite sale de la genealogía y de la tasa [founders] \
             microsatellite_rate, la tasa de mutación de los microsatélites por repetición y \
             generación",
        );
    }
    Ok(())
}

/// `[founders] microsatellite_rate` y `[microsatellites]` van juntas
/// (V2-FUN-01): la tasa es obligatoria con la sección, porque no tiene valor
/// por omisión (depende de la especie), y un error sin ella, porque no habría
/// tractos que mutar. Con fundadores, `expansion_bias` ha de estar en (0, 1):
/// el modelo de microsatélites de msprime no admite 0 ni 1 (V2-SSR-02).
fn check_founders_microsatellites(
    founders: &Founders,
    microsatellites: Option<&RawMicrosatellites>,
) -> Result<(), String> {
    match (founders.microsatellite_rate, microsatellites) {
        (None, Some(_)) => {
            return error(
                "[microsatellites] con [founders] necesita [founders] microsatellite_rate, la \
                 tasa de mutación de los microsatélites por repetición y generación: no tiene \
                 valor por omisión, porque depende de la especie",
            );
        }
        (Some(_), None) => {
            return error(
                "[founders] microsatellite_rate, la tasa de mutación de los microsatélites, \
                 necesita la sección [microsatellites]: sin ella no hay microsatélites que \
                 muten; añádela o quita la clave",
            );
        }
        _ => {}
    }
    if let Some(bias) = microsatellites.and_then(|m| m.expansion_bias)
        && (0.0..=1.0).contains(&bias)
        && (bias <= 0.0 || bias >= 1.0)
    {
        return error(format!(
            "[microsatellites] expansion_bias debe estar en (0, 1) con [founders]: el modelo de \
             microsatélites de msprime no admite 0 ni 1; vale {bias}"
        ));
    }
    Ok(())
}

/// `[founders]`: las tasas con sus límites, el intérprete y el modelo demes
/// leído y con los huecos rellenados (V2-FUN-01, V2-FUN-06).
fn parse_founders(raw: RawFounders, base: &Path) -> Result<Founders, String> {
    if !(raw.snp_rate > 0.0 && raw.snp_rate <= MAX_FOUNDERS_TOTAL_RATE) {
        return error(format!(
            "[founders] snp_rate debe estar en (0, 0.01]; vale {}",
            raw.snp_rate
        ));
    }
    let rate = |value: Option<f64>, key: &str, what: &str| match value {
        None => Ok(0.0),
        Some(value) if value.is_finite() && value >= 0.0 => Ok(value),
        Some(value) => error(format!(
            "[founders] {key}, la tasa de mutación que da {what} por base y generación, debe \
             ser finita y no negativa; vale {value}"
        )),
    };
    let indel_rate = rate(raw.indel_rate, "indel_rate", "indels")?;
    if let Some(value) = raw.microsatellite_rate
        && !(value > 0.0 && value <= MAX_FOUNDERS_TOTAL_RATE)
    {
        return error(format!(
            "[founders] microsatellite_rate, la tasa de mutación de los microsatélites por \
             repetición y generación, debe estar en (0, 0.01]; vale {value}"
        ));
    }
    let structural_rate = rate(raw.structural_rate, "structural_rate", "estructurales")?;
    let total = raw.snp_rate + indel_rate + structural_rate;
    if total > MAX_FOUNDERS_TOTAL_RATE {
        return error(format!(
            "[founders] la tasa total de mutación, snp_rate + indel_rate + structural_rate, \
             debe ser como mucho 0.01 (msprime la recibe entera); vale {total}"
        ));
    }
    let structural = match raw.structural {
        None => FoundersStructural::default(),
        Some(_) if structural_rate <= 0.0 => {
            return error(
                "[founders.structural] necesita [founders] structural_rate mayor que 0: da la \
                 forma de los estructurales ligados, que sin esa tasa no existen",
            );
        }
        Some(section) => parse_founders_structural(section)?,
    };
    let recombination = match (raw.recombination_rate, raw.recombination_map) {
        (None, None) => {
            return error(
                "[founders] necesita recombination_rate o recombination_map, la tasa de \
                 recombinación uniforme por base y generación o un mapa: no hay una por omisión \
                 que sirva a todos los organismos",
            );
        }
        (Some(_), Some(_)) => {
            return error(
                "[founders] recombination_rate y recombination_map se excluyen: da la tasa \
                 uniforme o el mapa, no las dos",
            );
        }
        (Some(rate), None) => {
            if !(0.0..=MAX_RECOMBINATION_RATE).contains(&rate) {
                // El porqué del techo solo cuando se pasa de él, no con un
                // valor negativo o NaN.
                let reason = if rate > MAX_RECOMBINATION_RATE {
                    format!(": {RECOMBINATION_CEILING_REASON}")
                } else {
                    String::new()
                };
                return error(format!(
                    "[founders] recombination_rate debe estar en [0, 1e-4]; vale {rate}{reason}"
                ));
            }
            Recombination::Uniform(rate)
        }
        (None, Some(name)) => {
            Recombination::Map(read_recombination_map(&name, base, FOUNDERS_MAP_LABEL)?)
        }
    };
    if let Some(selfing) = raw.selfing
        && !(0.0..1.0).contains(&selfing)
    {
        return error(format!(
            "[founders] selfing, la tasa de autofecundación, debe estar en [0, 1); vale {selfing}"
        ));
    }
    if let Some(rate) = raw.selfing_recombination_rate {
        if raw.selfing.is_none() {
            return error(
                "[founders] selfing_recombination_rate, la tasa de recombinación de las \
                 generaciones de autofecundación, necesita [founders] selfing: sin ella no hay \
                 autofecundación; añádela o quita la clave",
            );
        }
        if !(0.0..=MAX_RECOMBINATION_RATE).contains(&rate) {
            return error(format!(
                "[founders] selfing_recombination_rate, la tasa de recombinación de las \
                 generaciones de autofecundación, debe estar en [0, 1e-4]; vale {rate}"
            ));
        }
    }
    let python = match raw.python {
        None => None,
        Some(python) if python.is_empty() => {
            return error("[founders] python no puede estar vacía");
        }
        // Un nombre suelto se busca en `PATH`, como en la línea de órdenes;
        // una ruta, relativa al TOML como todas las del programa.
        Some(python) if !python.contains('/') => Some(PathBuf::from(python)),
        Some(python) => Some(base.join(python)),
    };
    let model_path = base.join(&raw.model);
    let model_template = std::fs::read_to_string(&model_path).map_err(|e| {
        format!(
            "[founders] model: no se puede leer el modelo demes {}: {e}",
            model_path.display()
        )
    })?;
    let mut parameters = BTreeMap::new();
    for (name, value) in raw.parameters.unwrap_or_default() {
        let text = parameter_text(&name, &value)?;
        parameters.insert(name, text);
    }
    let model = fill_model(&raw.model, &model_template, &parameters)?;
    Ok(Founders {
        model_path,
        model_template,
        model,
        parameters,
        snp_rate: raw.snp_rate,
        indel_rate,
        structural_rate,
        microsatellite_rate: raw.microsatellite_rate,
        structural,
        recombination,
        // `-0.0` pasa el rango y se anotaría tal cual en `scenario.json`: se
        // guarda como 0, que es lo que significa.
        selfing: raw.selfing.map(unsigned_zero),
        selfing_recombination_rate: raw.selfing_recombination_rate.map(unsigned_zero),
        python,
    })
}

/// `value`, con el cero sin signo.
fn unsigned_zero(value: f64) -> f64 {
    if value == 0.0 { 0.0 } else { value }
}

/// `[founders.structural]` (V2-CON-05): la fracción de inserciones en
/// [0, 1] (0,5 por omisión) y `50 ≤ min_length ≤ max_length ≤ 10⁶` (50 y
/// 2000 por omisión; sin `max_length`, 2000 o `min_length` si es mayor),
/// con los límites de las clases sorteadas de `[structural]` (F1-EST-05,
/// F1-EST-06).
fn parse_founders_structural(raw: RawFoundersStructural) -> Result<FoundersStructural, String> {
    let insertion_fraction = raw
        .insertion_fraction
        .unwrap_or(DEFAULT_FOUNDERS_INSERTION_FRACTION);
    if !(0.0..=1.0).contains(&insertion_fraction) {
        return error(format!(
            "[founders.structural] insertion_fraction, la fracción de inserciones, debe estar en \
             [0, 1]; vale {insertion_fraction}"
        ));
    }
    let min_length = raw.min_length.unwrap_or(DEFAULT_MIN_LENGTH);
    let max_length = raw.max_length.unwrap_or(DEFAULT_MAX_LENGTH.max(min_length));
    if min_length < MIN_LENGTH || min_length > max_length {
        return error(format!(
            "[founders.structural] hace falta {MIN_LENGTH} ≤ min_length ≤ max_length; valen \
             {min_length} y {max_length}"
        ));
    }
    if max_length > MAX_LENGTH {
        return error(format!(
            "[founders.structural] max_length debe ser como mucho {MAX_LENGTH} (el tope de un \
             estructural); vale {max_length}"
        ));
    }
    Ok(FoundersStructural {
        insertion_fraction,
        min_length,
        max_length,
    })
}

/// El texto que se inserta en el hueco del valor `value` de
/// `[founders.parameters]`: un número, en su forma decimal más corta que se
/// relee igual (sin exponente); una cadena, tal cual (V2-FUN-06).
fn parameter_text(name: &str, value: &toml::Value) -> Result<String, String> {
    match value {
        toml::Value::String(text) => Ok(text.clone()),
        toml::Value::Integer(number) => Ok(number.to_string()),
        // `Display` de `f64` da los dígitos más cortos que se releen igual,
        // sin exponente.
        toml::Value::Float(number) if number.is_finite() => Ok(number.to_string()),
        toml::Value::Float(number) => error(format!(
            "[founders.parameters] `{name}` = {number}: un número debe ser finito; el infinito \
             de demes se escribe como la cadena \".inf\""
        )),
        _ => error(format!(
            "[founders.parameters] `{name}` debe ser un número o una cadena"
        )),
    }
}

/// Rellena los huecos `{{nombre}}` del modelo `template` (leído de `file`)
/// con las reglas de la plantilla de `gps batch` (F1-LOT-03). Cada hueco
/// necesita un valor y cada valor, un hueco.
fn fill_model(
    file: &str,
    template: &str,
    parameters: &BTreeMap<String, String>,
) -> Result<String, String> {
    let pieces = parse_template(template).map_err(|e| format!("[founders] model {file}, {e}"))?;
    let mut filled = String::with_capacity(template.len());
    for piece in &pieces {
        match piece {
            Piece::Text(text) => filled.push_str(text),
            Piece::Hole(name) => match parameters.get(name) {
                Some(value) => filled.push_str(value),
                None => {
                    return error(format!(
                        "[founders] model {file}: el hueco «{{{{{name}}}}}» no tiene valor en \
                         [founders.parameters]"
                    ));
                }
            },
        }
    }
    for name in parameters.keys() {
        let used = pieces
            .iter()
            .any(|piece| matches!(piece, Piece::Hole(hole) if hole == name));
        if !used {
            return error(format!(
                "[founders.parameters] `{name}` no aparece como hueco «{{{{{name}}}}}» en el \
                 modelo {file}"
            ));
        }
    }
    Ok(filled)
}

fn parse_reference(raw: RawReference, base: &Path) -> Result<ReferenceSource, String> {
    match (raw.fasta, raw.sequences) {
        (Some(fasta), None) => {
            if raw.composition.is_some() {
                return error("[reference] con `fasta` no admite `composition`");
            }
            Ok(ReferenceSource::Supplied {
                fasta: base.join(fasta),
            })
        }
        (None, Some(sequences)) => {
            if sequences.is_empty() {
                return error("[reference] necesita al menos una secuencia");
            }
            let mut resolved: Vec<(String, usize)> = Vec::new();
            let mut total: u64 = 0;
            for sequence in sequences {
                check_identifier("el identificador de secuencia", &sequence.id)?;
                if resolved.iter().any(|(id, _)| *id == sequence.id) {
                    return error(format!("la secuencia «{}» está repetida", sequence.id));
                }
                if sequence.length == 0 {
                    return error(format!("la secuencia «{}» tiene longitud 0", sequence.id));
                }
                total = total.saturating_add(sequence.length);
                if total > MAX_REFERENCE_LENGTH {
                    return error(format!(
                        "[reference] las secuencias simuladas suman más de \
                         {MAX_REFERENCE_LENGTH} bases"
                    ));
                }
                let length = usize::try_from(sequence.length)
                    .map_err(|_| format!("la secuencia «{}» es demasiado larga", sequence.id))?;
                resolved.push((sequence.id, length));
            }
            let composition = raw.composition.map_or([0.25; 4], |c| [c.A, c.C, c.G, c.T]);
            Ok(ReferenceSource::Simulated {
                sequences: resolved,
                composition: normalize_composition(composition)?,
            })
        }
        _ => {
            error("[reference] necesita `fasta` (suministrada) o `sequences` (simulada), no ambas")
        }
    }
}

fn parse_count(
    exact: Option<u64>,
    mean: Option<f64>,
    density: Option<f64>,
    what: &str,
) -> Result<Option<Count>, String> {
    let count = match (exact, mean, density) {
        (None, None, None) => return Ok(None),
        (Some(value), None, None) => Count::Exact(value),
        (None, Some(value), None) => Count::Mean(value),
        (None, None, Some(value)) => Count::Density(value),
        _ => {
            return error(format!(
                "[snvs] declara el número de {what} de más de una forma"
            ));
        }
    };
    if let Count::Mean(value) | Count::Density(value) = count
        && (!value.is_finite() || value < 0.0)
    {
        return error(format!(
            "[snvs]: la media o densidad de {what} debe ser finita y no negativa"
        ));
    }
    Ok(Some(count))
}

/// `[snvs]`: lo suministrado de cada forma y, si se escribe algún parámetro
/// del generador o no se suministra nada, la matriz generada.
fn parse_snvs(mut raw: RawSnvs, base: &Path) -> Result<SnvSource, String> {
    let frequencies = match (raw.tsv.take(), raw.vcf.take()) {
        (Some(_), Some(_)) => {
            return error(
                "[snvs] lleva `tsv` o `vcf` (sitios con frecuencia, formas 1 y 1 bis), no los dos",
            );
        }
        (Some(tsv), None) => Some(FrequencyFile::Tsv(base.join(tsv))),
        (None, Some(vcf)) => Some(FrequencyFile::Vcf(base.join(vcf))),
        (None, None) => None,
    };
    let genotypes = raw.genotypes.take().map(|path| base.join(path));
    let changes = raw.changes.take().map(|path| base.join(path));
    let generator_fields = raw.snps.is_some()
        || raw.snp_mean.is_some()
        || raw.snp_density.is_some()
        || raw.indels.is_some()
        || raw.indel_mean.is_some()
        || raw.indel_density.is_some()
        || raw.insertion_fraction.is_some()
        || raw.length_geometric_p.is_some()
        || raw.max_indel_length.is_some()
        || raw.substitution_profile.is_some()
        || raw.outside_weight.is_some()
        || raw.regions.is_some();
    let supplied = frequencies.is_some() || genotypes.is_some() || changes.is_some();
    let generated = if generator_fields || !supplied {
        Some(parse_generated(raw)?)
    } else {
        None
    };
    Ok(SnvSource {
        generated,
        frequencies,
        genotypes,
        changes,
    })
}

fn parse_generated(raw: RawSnvs) -> Result<GeneratedSnvs, String> {
    let snps =
        parse_count(raw.snps, raw.snp_mean, raw.snp_density, "SNP")?.unwrap_or(Count::Exact(0));
    let indels = parse_count(raw.indels, raw.indel_mean, raw.indel_density, "indels")?;
    let insertion_fraction = raw.insertion_fraction.unwrap_or(DEFAULT_INSERTION_FRACTION);
    if !(0.0..=1.0).contains(&insertion_fraction) {
        return error("[snvs] insertion_fraction debe estar en [0, 1]");
    }
    let length_geometric_p = raw.length_geometric_p.unwrap_or(DEFAULT_LENGTH_GEOMETRIC_P);
    if !(length_geometric_p > 0.0 && length_geometric_p <= 1.0) {
        return error("[snvs] length_geometric_p debe estar en (0, 1]");
    }
    let max_indel_length = raw.max_indel_length.unwrap_or(MAX_INDEL_LENGTH);
    if !(1..=MAX_INDEL_LENGTH).contains(&max_indel_length) {
        return error(format!(
            "[snvs] max_indel_length debe estar entre 1 y {MAX_INDEL_LENGTH}"
        ));
    }
    let substitution = match raw.substitution_profile.as_deref().unwrap_or("uniform") {
        "uniform" => SubstitutionProfile::Uniform,
        "human_harris2017_approx" => SubstitutionProfile::HumanHarris2017,
        other => {
            return error(format!(
                "[snvs] substitution_profile «{other}» desconocido (uniform o \
                 human_harris2017_approx)"
            ));
        }
    };
    let outside_weight = raw.outside_weight.unwrap_or(1.0);
    if !outside_weight.is_finite() || outside_weight < 0.0 {
        return error("[snvs] outside_weight debe ser finito y no negativo");
    }
    let mut regions = Vec::new();
    for region in raw.regions.unwrap_or_default() {
        if region.start == 0 || region.start > region.end {
            return error(format!(
                "[[snvs.regions]] en «{}»: hace falta 1 ≤ start ≤ end",
                region.sequence
            ));
        }
        if !region.weight.is_finite() || region.weight < 0.0 {
            return error("[[snvs.regions]] weight debe ser finito y no negativo");
        }
        regions.push(NamedRegion {
            sequence: region.sequence,
            start: region.start,
            end: region.end,
            weight: region.weight,
        });
    }
    regions.sort_by(|a, b| a.sequence.cmp(&b.sequence).then(a.start.cmp(&b.start)));
    for pair in regions.windows(2) {
        if pair[0].sequence == pair[1].sequence && pair[1].start <= pair[0].end {
            return error(format!(
                "[[snvs.regions]] se solapan en «{}»",
                pair[0].sequence
            ));
        }
    }
    Ok(GeneratedSnvs {
        snps,
        indels,
        insertion_fraction,
        length_geometric_p,
        max_indel_length,
        substitution,
        outside_weight,
        regions,
    })
}

/// `generated`: hay matriz generada (el espectro se admite); `draws`: además
/// pide algún sitio (el espectro es obligatorio).
fn parse_population(
    raw: RawPopulation,
    ploidy: u8,
    generated: bool,
    draws: bool,
) -> Result<Population, String> {
    check_identifier("el identificador de población", &raw.id)?;
    let individuals = match (raw.size, raw.individual_ids) {
        (Some(size), None) => {
            if size == 0 {
                return error(format!("la población «{}» no tiene individuos", raw.id));
            }
            if size > MAX_INDIVIDUALS {
                return error(format!(
                    "la población «{}»: size no puede pasar de {MAX_INDIVIDUALS}",
                    raw.id
                ));
            }
            let width = size.to_string().len();
            (1..=size)
                .map(|index| format!("{}_{index:0width$}", raw.id))
                .collect()
        }
        (size, Some(ids)) => {
            if ids.is_empty() || size.is_some_and(|size| size != ids.len()) {
                return error(format!(
                    "la población «{}»: individual_ids no puede estar vacío y debe tener \
                     `size` elementos",
                    raw.id
                ));
            }
            for id in &ids {
                check_identifier("el identificador de individuo", id)?;
            }
            ids
        }
        (None, None) => {
            return error(format!(
                "la población «{}» necesita `size` o `individual_ids`",
                raw.id
            ));
        }
    };
    let inbreeding = raw.inbreeding.unwrap_or(0.0);
    if !inbreeding.is_finite() || !(0.0..=1.0).contains(&inbreeding) {
        return error(format!(
            "la población «{}»: inbreeding debe estar en [0, 1]",
            raw.id
        ));
    }
    if inbreeding > 0.0 && ploidy != 2 {
        return error(format!(
            "la población «{}»: el coeficiente de endogamia solo se admite en diploides",
            raw.id
        ));
    }
    let individual_inbreeding = match raw.individual_inbreeding {
        None => None,
        Some(distribution) => {
            let model = individual_model(&raw.id, distribution)?;
            if ploidy != 2 {
                return error(format!(
                    "la población «{}»: el coeficiente de endogamia solo se admite en diploides",
                    raw.id
                ));
            }
            Some(model)
        }
    };
    let (spectrum, model) = match (raw.frequencies, generated) {
        (Some(frequencies), true) => {
            let model = frequencies.model.clone();
            let spectrum = parse_spectrum(frequencies, &raw.id)?;
            spectrum.check(&raw.id)?;
            (Some(spectrum), Some(model))
        }
        (None, true) if draws => {
            return error(format!(
                "la población «{}» necesita `frequencies` porque la matriz se genera",
                raw.id
            ));
        }
        (None, true) => (None, None),
        (Some(_), false) => {
            return error(format!(
                "la población «{}»: `frequencies` solo se usa con la matriz generada",
                raw.id
            ));
        }
        (None, false) => (None, None),
    };
    Ok(Population {
        id: raw.id,
        individuals,
        inbreeding,
        individual_inbreeding,
        spectrum,
        model,
    })
}

/// Lo que con `[[crosses]]` se rechaza hasta la entrega que lo trae
/// (V3-CRU-05): cada campo dice si el escenario lo pide.
struct Excluded {
    index_hopping: bool,
    contamination: bool,
}

/// Lo que necesita la lectura de `[[crosses]]` del resto del escenario.
struct CrossContext<'a> {
    ploidy: u8,
    /// El directorio de las rutas relativas (el del TOML).
    base: &'a Path,
    reference: &'a ReferenceSource,
    excluded: Excluded,
    populations: &'a [Population],
}

/// **`[[crosses]]`** (V3-CRU-01 a V3-CRU-05, V3-PAR-02, V3-PAR-04,
/// V3-MEI-04, V3-MEI-05 y V3-NOM-01 a V3-NOM-04). `all_ids` trae los
/// individuos de `[[populations]]` y sale con los de los cruces: un nombre
/// de cruce no puede repetir ninguno. Todos los errores de un cruce lo
/// nombran.
fn parse_crosses(
    raw: Vec<RawCross>,
    context: &CrossContext<'_>,
    all_ids: &mut HashSet<String>,
) -> Result<Vec<Cross>, String> {
    if raw.is_empty() {
        return Ok(Vec::new());
    }
    let excluded = &context.excluded;
    let rejected = [
        (excluded.index_hopping, "[reads.index_hopping]"),
        (excluded.contamination, "[reads.contamination]"),
    ];
    if let Some((_, what)) = rejected.iter().find(|(present, _)| *present) {
        return error(format!(
            "{what} todavía no se admite con [[crosses]]: llega en la versión {CROSSES_FINAL}"
        ));
    }
    let ploidy = context.ploidy;
    if ploidy != 2 {
        // Nombra el primer cruce, como todos los errores de un cruce
        // (V3-NOM-04): con otra ploidía, ninguno vale.
        return error(format!(
            "el cruce «{}»: [[crosses]] solo cruza diploides y exige ploidy = 2; vale ploidy = \
             {ploidy}",
            raw[0].id
        ));
    }
    let populations = context.populations;
    let population_individuals: HashSet<&str> = populations
        .iter()
        .flat_map(|p| p.individuals.iter().map(String::as_str))
        .collect();
    let mut crosses: Vec<Cross> = Vec::with_capacity(raw.len());
    for raw in raw {
        let id = raw.id;
        check_identifier("el identificador de cruce", &id)?;
        let fail = |detail: String| error(format!("el cruce «{id}»: {detail}"));
        if populations.iter().any(|p| p.id == id) {
            return fail("su id es el de una población de [[populations]]".to_owned());
        }
        if crosses.iter().any(|c| c.id == id) {
            return fail("su id es el de otro cruce".to_owned());
        }
        // Las claves propias de un diseño solo valen en él (V3-CRU-02).
        let design_keys = [
            ("generation", raw.generation.is_some(), "ril"),
            ("backcrosses", raw.backcrosses.is_some(), "backcross"),
        ];
        if let Some((key, _, owner)) = design_keys
            .iter()
            .find(|(_, present, owner)| *present && raw.design != *owner)
        {
            return fail(format!(
                "la clave `{key}` solo vale en el diseño «{owner}», no en «{}»",
                raw.design
            ));
        }
        let generations = |key: &str, value: u32| {
            if (1..=MAX_CROSS_GENERATIONS).contains(&value) && (key != "generation" || value >= 2) {
                Ok(value)
            } else {
                let min = if key == "generation" { 2 } else { 1 };
                error(format!(
                    "el cruce «{id}»: {key} debe estar entre {min} y {MAX_CROSS_GENERATIONS}; \
                     vale {value}"
                ))
            }
        };
        let design = match raw.design.as_str() {
            "f1" => Design::F1,
            "f2" => Design::F2,
            "dh" => Design::Dh,
            "backcross" => {
                Design::Backcross(generations("backcrosses", raw.backcrosses.unwrap_or(1))?)
            }
            "ril" => match raw.generation {
                None => {
                    return fail(
                        "el diseño «ril» necesita generation, la generación filial final de \
                         las líneas (8 es la F8)"
                            .to_owned(),
                    );
                }
                Some(generation) => Design::Ril(generations("generation", generation)?),
            },
            other => {
                return fail(format!(
                    "design admite «f1», «f2», «backcross», «ril» y «dh», no «{other}»"
                ));
            }
        };
        if raw.recombination_rate.is_some() && raw.recombination_map.is_some() {
            return fail(
                "recombination_rate y recombination_map se excluyen: escribe solo una".to_owned(),
            );
        }
        if raw.coverage.is_some() {
            return fail(format!(
                "la clave `coverage` todavía no se admite: llega en la versión {CROSSES_FINAL}"
            ));
        }
        let parents: [String; 2] = match <[String; 2]>::try_from(raw.parents) {
            Ok(parents) => parents,
            Err(parents) => {
                return fail(format!(
                    "parents necesita dos individuos, A y B; tiene {}",
                    parents.len()
                ));
            }
        };
        for parent in &parents {
            if population_individuals.contains(parent.as_str()) {
                continue;
            }
            if let Some(other) = crosses.iter().find(|c| c.individuals.contains(parent)) {
                return fail(format!(
                    "el parental «{parent}» es un individuo del cruce «{}»: los parentales son \
                     siempre individuos de [[populations]] (los cruces no se encadenan)",
                    other.id
                ));
            }
            return fail(format!(
                "el parental «{parent}» no es un individuo de [[populations]]"
            ));
        }
        if raw.size == 0 {
            return fail("size debe ser al menos 1".to_owned());
        }
        let recombination = match (raw.recombination_rate, raw.recombination_map) {
            (None, None) => {
                return fail("necesita recombination_rate o recombination_map".to_owned());
            }
            (Some(rate), _) => {
                if !rate.is_finite() || !(0.0..=MAX_RECOMBINATION_RATE).contains(&rate) {
                    return fail(format!(
                        "recombination_rate debe estar en [0, {MAX_RECOMBINATION_RATE}] (por \
                         base y meiosis; 1e-8 es 1 cM/Mb); vale {rate}"
                    ));
                }
                Recombination::Uniform(rate)
            }
            (None, Some(name)) => {
                let label = format!("el cruce «{id}»: recombination_map");
                let map = read_recombination_map(&name, context.base, &label)?;
                // Con la referencia simulada, las secuencias ya se conocen
                // (como el mapa de `[founders]`); con un FASTA, al cargarlo.
                if let ReferenceSource::Simulated { sequences, .. } = context.reference {
                    map.check_reference(
                        sequences
                            .iter()
                            .map(|(id, length)| (id.as_str(), *length as u64)),
                    )?;
                }
                Recombination::Map(map)
            }
        };
        let inbred_parents = raw.inbred_parents.unwrap_or(false);
        let extra = usize::from(design != Design::F1) + 2 * usize::from(inbred_parents);
        if raw.size > MAX_INDIVIDUALS || all_ids.len() + raw.size + extra > MAX_INDIVIDUALS {
            return fail(format!(
                "el escenario no puede tener más de {MAX_INDIVIDUALS} individuos, contando los \
                 de los cruces"
            ));
        }
        let width = raw.size.to_string().len();
        let mut individuals = Vec::with_capacity(raw.size + extra);
        if inbred_parents {
            individuals.push(format!("{id}_A"));
            individuals.push(format!("{id}_B"));
        }
        if design != Design::F1 {
            individuals.push(format!("{id}_F1"));
        }
        individuals.extend((1..=raw.size).map(|n| format!("{id}_{n:0width$}")));
        for individual in &individuals {
            if !all_ids.insert(individual.clone()) {
                return fail(format!(
                    "su individuo «{individual}» se llama como otro individuo del escenario"
                ));
            }
        }
        crosses.push(Cross {
            id,
            design,
            parents,
            size: raw.size,
            recombination,
            inbred_parents,
            individuals,
        });
    }
    Ok(crosses)
}

/// El eco de un cruce en `parameters.crosses` (V3-VER-04): el diseño, los
/// parentales, el tamaño, lo propio del diseño (`generation` en `ril`,
/// `backcrosses` en `backcross`), `inbred_parents` y la recombinación. Con
/// mapa, la tasa queda en `null` y el mapa se anota con el nombre de su
/// fichero, su huella BLAKE3 y las bases rellenadas de cada secuencia
/// (V2-REC-03), como en `[founders]`.
fn cross_json(cross: &Cross) -> Value {
    let mut value = json!({
        "id": cross.id,
        "design": cross.design.key(),
        "parents": cross.parents,
        "size": cross.size,
        "recombination_rate": cross.uniform_rate(),
        "inbred_parents": cross.inbred_parents,
    });
    match cross.design {
        Design::Ril(generation) => value["generation"] = json!(generation),
        Design::Backcross(backcrosses) => value["backcrosses"] = json!(backcrosses),
        Design::F1 | Design::F2 | Design::Dh => {}
    }
    if let Recombination::Map(map) = &cross.recombination {
        value["recombination_map"] = json!({
            "file": file_name(&map.path),
            "blake3": map.blake3,
            "filled_bases": map
                .sequences
                .iter()
                .map(|sequence| json!({"sequence": sequence.id, "bases": sequence.filled}))
                .collect::<Vec<_>>(),
        });
    }
    value
}

fn parse_spectrum(raw: RawFrequencies, population: &str) -> Result<Spectrum, String> {
    match raw.model.as_str() {
        "uniform" => match (raw.min, raw.max, raw.exact, raw.components) {
            (Some(min), Some(max), None, None) => Ok(Spectrum::uniform(min, max)),
            _ => error(format!(
                "población «{population}»: el modelo uniform lleva `min` y `max` y nada más"
            )),
        },
        "human_1000g_approx" => {
            if raw.min.is_some()
                || raw.max.is_some()
                || raw.exact.is_some()
                || raw.components.is_some()
            {
                return error(format!(
                    "población «{population}»: el modelo human_1000g_approx no lleva parámetros"
                ));
            }
            Ok(Spectrum::human_1000g())
        }
        "spectrum" => {
            if raw.min.is_some() || raw.max.is_some() {
                return error(format!(
                    "población «{population}»: el modelo spectrum usa `components`"
                ));
            }
            let components = raw
                .components
                .unwrap_or_default()
                .into_iter()
                .map(
                    |component| match (component.fixed, component.min, component.max) {
                        (Some(value), None, None) if component.log.is_none() => {
                            Ok(Component::Fixed {
                                value,
                                weight: component.weight,
                            })
                        }
                        (None, Some(min), Some(max)) => Ok(Component::Interval {
                            min,
                            max,
                            weight: component.weight,
                            log: component.log.unwrap_or(false),
                        }),
                        _ => error(format!(
                            "población «{population}»: cada componente es `fixed` o `min`+`max`"
                        )),
                    },
                )
                .collect::<Result<Vec<_>, _>>()?;
            Ok(Spectrum {
                exact: raw.exact.unwrap_or(false),
                components,
            })
        }
        other => error(format!(
            "población «{population}»: modelo de frecuencias «{other}» desconocido (uniform, \
             human_1000g_approx o spectrum)"
        )),
    }
}

/// `[microsatellites]`. Con `[founders]` (`founders`), `mean_steps` ya se ha
/// rechazado y el deslizamiento de la versión 1 no se usa: queda en 0, que
/// solo deja sus alelos a lo que suministrado absorbe un tracto
/// (V2-SSR-04).
fn parse_microsatellites(
    raw: RawMicrosatellites,
    reference: &ReferenceSource,
    founders: bool,
) -> Result<MicrosatelliteConfig, String> {
    let mean_steps = match raw.mean_steps {
        Some(value) => value,
        None if founders => 0.0,
        None => {
            return error(
                "[microsatellites] necesita mean_steps, la media de pasos de deslizamiento por \
                 linaje",
            );
        }
    };
    if !mean_steps.is_finite() || !(0.0..=MAX_MEAN_STEPS).contains(&mean_steps) {
        return error(format!(
            "[microsatellites] mean_steps debe estar entre 0 y {MAX_MEAN_STEPS}"
        ));
    }
    let expansion_bias = raw.expansion_bias.unwrap_or(DEFAULT_EXPANSION_BIAS);
    if !expansion_bias.is_finite() || !(0.0..=1.0).contains(&expansion_bias) {
        return error("[microsatellites] expansion_bias debe estar en [0, 1]");
    }
    let min_copies = match raw.min_copies {
        None => DEFAULT_MIN_COPIES,
        Some(values) => {
            let Ok(values) = <[usize; MOTIF_LENGTHS]>::try_from(values) else {
                return error(
                    "[microsatellites] min_copies lleva seis valores, para motivos de 1 a 6 pb",
                );
            };
            if values.iter().any(|value| *value < 2) {
                return error("[microsatellites] cada valor de min_copies debe ser al menos 2");
            }
            values
        }
    };
    let max_units = raw.max_units.unwrap_or(DEFAULT_MAX_UNITS);
    if max_units < 2 {
        return error("[microsatellites] max_units debe ser al menos 2");
    }
    // Con fundadores, el número máximo de repeticiones de cada tracto viaja
    // al ayudante como un entero de 32 bits.
    if founders && u32::try_from(max_units).is_err() {
        return error(format!(
            "[microsatellites] max_units no puede pasar de {} con [founders]: es el número \
             máximo de repeticiones que recibe msprime",
            u32::MAX
        ));
    }
    let criteria = Criteria {
        min_copies,
        max_units,
    };
    let planted: Vec<PlantedMotif> = raw
        .planted
        .unwrap_or_default()
        .into_iter()
        .map(|row| PlantedMotif {
            motif: row.motif.into_bytes(),
            per_mb: row.per_mb,
            mean_extra_copies: row.mean_extra_copies,
        })
        .collect();
    if !planted.is_empty() {
        let ReferenceSource::Simulated { sequences, .. } = reference else {
            return error("[[microsatellites.planted]] solo se admite con la referencia simulada");
        };
        check_table(&planted)?;
        for (id, length) in sequences {
            layout(&planted, &criteria, id, *length)?;
        }
    }
    Ok(MicrosatelliteConfig {
        criteria,
        slippage: Slippage {
            mean_steps,
            expansion_bias,
        },
        planted,
        write_tracts: raw.write_tracts.unwrap_or(false),
    })
}

fn parse_stutter(raw: RawStutter) -> Result<StutterModel, String> {
    let Ok(step_weights) = <[f64; 4]>::try_from(raw.step_weights) else {
        return error(
            "[reads.stutter] step_weights lleva cuatro pesos, de los pasos −3, −2, −1 y +1",
        );
    };
    if step_weights.iter().any(|w| !w.is_finite() || *w < 0.0)
        || !step_weights.iter().any(|w| *w > 0.0)
    {
        return error("[reads.stutter] los pesos deben ser finitos, no negativos y no todos 0");
    }
    let rates = match raw.rates {
        None => PCR_FREE_RATES,
        Some(values) => {
            let Ok(values) = <[f64; 6]>::try_from(values) else {
                return error("[reads.stutter] rates lleva seis tasas, para motivos de 1 a 6 pb");
            };
            if values
                .iter()
                .any(|r| !r.is_finite() || !(0.0..=1.0).contains(r))
            {
                return error("[reads.stutter] cada tasa debe estar en [0, 1]");
            }
            values
        }
    };
    Ok(StutterModel {
        rates,
        step_weights,
    })
}

/// La longitud total más larga de la referencia simulada: cien veces el
/// genoma de la función 1 (1 Mb). La referencia y cada copia en curso
/// ocupan su longitud en bytes, así que una longitud desmesurada agotaba la
/// memoria y abortaba en vez de dar un error de configuración (corrección de
/// la revisión de cierre, 13/11/2026).
pub const MAX_REFERENCE_LENGTH: u64 = 100_000_000;

/// Los individuos que admite un escenario, sumadas todas las poblaciones:
/// cien veces los de R2 (1000). Sus nombres se construyen al leer la
/// configuración y la verdad guarda un lote de loci por copia, así que un
/// `size` desmesurado agotaba la memoria o daba un pánico (corrección de la
/// revisión de cierre, 13/11/2026).
pub const MAX_INDIVIDUALS: usize = 100_000;

/// El inserto más largo que admite `[reads]`: 1 kb, el límite de la
/// tecnología que simula el perfil (lecturas cortas pareadas de Illumina;
/// decisión del responsable, 13/11/2026). El muestreador guarda, por
/// individuo, una tabla por longitud de inserto y plantilla, así que un
/// máximo desmesurado agotaba la memoria en vez de dar un error de
/// configuración.
pub const MAX_INSERT: usize = 1_000;

fn parse_reads(raw: RawReads) -> Result<ReadsConfig, String> {
    if !raw.coverage.is_finite() || raw.coverage < 0.0 {
        return error("[reads] coverage debe ser finita y no negativa");
    }
    let default = ReadProfile::pe150();
    let insert = InsertModel {
        mean: raw.insert_mean.unwrap_or(default.insert.mean),
        sd: raw.insert_sd.unwrap_or(default.insert.sd),
        min: raw.insert_min.unwrap_or(default.insert.min),
        max: raw.insert_max.unwrap_or(default.insert.max),
    };
    let read_length = raw.read_length.unwrap_or(default.read_length);
    if read_length == 0 || read_length > default.max_read_length() {
        return error(format!(
            "[reads] read_length debe estar entre 1 y {}",
            default.max_read_length()
        ));
    }
    if !insert.mean.is_finite() || !insert.sd.is_finite() || insert.sd <= 0.0 {
        return error("[reads] insert_mean e insert_sd deben ser finitos, con insert_sd > 0");
    }
    if insert.min < read_length || insert.min > insert.max {
        return error("[reads] hace falta read_length ≤ insert_min ≤ insert_max");
    }
    if insert.max > MAX_INSERT {
        return error(format!(
            "[reads] insert_max no puede pasar de {MAX_INSERT} pb (el perfil es de \
             lecturas cortas pareadas; el muestreador guarda una tabla por longitud)"
        ));
    }
    let quality_spread = QualitySpread {
        read_sd: raw
            .quality_read_sd
            .unwrap_or(QualitySpread::DEFAULT.read_sd),
        base_sd: raw
            .quality_base_sd
            .unwrap_or(QualitySpread::DEFAULT.base_sd),
    };
    for (key, sd) in [
        ("quality_read_sd", quality_spread.read_sd),
        ("quality_base_sd", quality_spread.base_sd),
    ] {
        // Una desviación positiva diminuta no tiene anchura: la corrección
        // del error medio (F1-LEC-02, punto 3) deja de cumplir su
        // tolerancia. Por eso, 0 exacto o al menos MIN_SD.
        if !(sd == 0.0 || (QualitySpread::MIN_SD..=QualitySpread::MAX_SD).contains(&sd)) {
            return error(format!(
                "[reads] {key} debe ser 0 (la curva fija) o estar entre {} y {}",
                QualitySpread::MIN_SD,
                QualitySpread::MAX_SD
            ));
        }
    }
    let pcr = raw.pcr.map(parse_pcr).transpose()?;
    if pcr.as_ref().is_some_and(|p| p.homopolymer_fold.is_some()) && raw.stutter.is_none() {
        return error("[reads.pcr] homopolymer_pcr_fold necesita la sección [reads.stutter]");
    }
    let chimera_rate = match raw.chimeras {
        None => None,
        Some(RawChimeras { rate }) if !rate.is_finite() || !(0.0..=1.0).contains(&rate) => {
            return error("[reads.chimeras] rate debe estar en [0, 1]");
        }
        Some(RawChimeras { rate }) => (rate > 0.0).then_some(rate),
    };
    let index_hopping_rate = match raw.index_hopping {
        None => None,
        Some(RawIndexHopping { rate }) if !rate.is_finite() || !(0.0..=1.0).contains(&rate) => {
            return error("[reads.index_hopping] rate debe estar en [0, 1]");
        }
        Some(RawIndexHopping { rate }) => (rate > 0.0).then_some(rate),
    };
    let (contamination, donors) = match raw.contamination {
        None => (None, Vec::new()),
        Some(raw) => parse_contamination(raw)?,
    };
    Ok(ReadsConfig {
        coverage: raw.coverage,
        profile: ReadProfile {
            read_length,
            insert,
            quality_spread,
            ..default
        },
        errors: raw.errors.unwrap_or(true),
        stutter_events: raw
            .stutter
            .as_ref()
            .and_then(|s| s.write_events)
            .unwrap_or(false),
        stutter: raw.stutter.map(parse_stutter).transpose()?,
        pcr,
        chimera_rate,
        index_hopping_rate,
        contamination,
        donors,
    })
}

/// El rango de la contaminación al azar y los donantes indicados.
type ContaminationParts = (Option<(f64, f64)>, Vec<DesignatedDonor>);

/// `[reads.contamination]`: el rango de la fracción al azar (`min` y `max`,
/// los dos o ninguno) y los donantes indicados (F1-LEC-09, F1-LEC-10). Lo
/// que necesita los individuos se comprueba en [`check_exchange`].
fn parse_contamination(raw: RawContamination) -> Result<ContaminationParts, String> {
    let range = match (raw.min, raw.max) {
        (None, None) if raw.donors.is_some() => None,
        (None, None) => {
            return error("[reads.contamination] necesita min y max, donors o los dos");
        }
        (Some(min), Some(max))
            if !min.is_finite()
                || !max.is_finite()
                || !(0.0 <= min && min <= max && max <= 1.0) =>
        {
            return error("[reads.contamination] hace falta 0 ≤ min ≤ max ≤ 1");
        }
        (Some(min), Some(max)) => (max > 0.0).then_some((min, max)),
        _ => return error("[reads.contamination] min y max van los dos o ninguno"),
    };
    let mut donors: Vec<DesignatedDonor> = Vec::new();
    for (index, raw) in raw.donors.unwrap_or_default().into_iter().enumerate() {
        let at = |detail: String| {
            format!(
                "[[reads.contamination.donors]] número {} (receptor «{}»): {detail}",
                index + 1,
                raw.receptor
            )
        };
        if !raw.fraction.is_finite() || !(0.0..=1.0).contains(&raw.fraction) {
            return Err(at("fraction debe estar en [0, 1]".to_owned()));
        }
        if raw.receptor == raw.donor {
            return Err(at("el receptor no puede ser su propio donante".to_owned()));
        }
        if donors.iter().any(|d| d.receptor == raw.receptor) {
            return Err(at(
                "el receptor ya tiene donante: cada receptor tiene uno a lo sumo".to_owned(),
            ));
        }
        donors.push(DesignatedDonor {
            receptor: raw.receptor,
            donor: raw.donor,
            fraction: raw.fraction,
        });
    }
    Ok((range, donors))
}

/// Lo que se publica como limitación de la contaminación (F1-LEC-09).
pub const CONTAMINATION_LIMITATIONS: &[&str] = &[
    "la pareja contaminante llega terminada, con el tartamudeo y los errores \
     del donante, y no pasa por la PCR del receptor",
];

/// El salto de índice necesita dos individuos o más, y la contaminación al
/// azar, que tenga dos o más cada población con algún receptor al azar (un
/// individuo sin donante indicado): una población de uno cuyo individuo
/// tiene donante indicado no recibe nada al azar (F1-LEC-09 y F1-LEC-10;
/// casos límite 90, 93 y 138). Los donantes indicados deben existir y lo
/// que da cada uno suma como mucho 1 (F1-LEC-10; caso límite 107).
fn check_exchange(reads: &ReadsConfig, populations: &[Population]) -> Result<(), String> {
    let individuals: usize = populations.iter().map(|p| p.individuals.len()).sum();
    if reads.index_hopping_rate.is_some() && individuals < 2 {
        return error(
            "[reads.index_hopping] necesita al menos dos individuos: una pareja salta \
             siempre a otro individuo",
        );
    }
    let designated = |id: &String| reads.donors.iter().any(|d| &d.receptor == id);
    if reads.contamination.is_some()
        && let Some(alone) = populations
            .iter()
            .find(|p| p.individuals.len() < 2 && !p.individuals.iter().all(designated))
    {
        return error(format!(
            "[reads.contamination] la contaminación al azar necesita al menos dos \
             individuos en cada población con algún individuo sin donante indicado: \
             viene de otro individuo de la misma, y la población «{}» tiene uno",
            alone.id
        ));
    }
    check_donors(reads, populations)
}

/// Holgura de la suma de lo que da un donante: las fracciones decimales no
/// suman 1 exacto en coma flotante (0,7 + 0,2 + 0,1 da 0,999…), y una suma
/// que pasa de 1 por una milmillonésima solo quita esa probabilidad al
/// último receptor del sorteo.
const DONOR_SUM_SLACK: f64 = 1e-9;

/// Los donantes indicados (F1-LEC-10): receptor y donante existen y, para
/// cada donante, sus fracciones indicadas más lo que puede dar al azar en el
/// peor caso (`max × m / k`: `m` los receptores al azar de su población y
/// `k` los otros individuos de ella) suman como mucho 1.
fn check_donors(reads: &ReadsConfig, populations: &[Population]) -> Result<(), String> {
    let population_of = |id: &str| {
        populations
            .iter()
            .position(|p| p.individuals.iter().any(|i| i == id))
    };
    for (index, entry) in reads.donors.iter().enumerate() {
        for (role, id) in [("receptor", &entry.receptor), ("donante", &entry.donor)] {
            if population_of(id).is_none() {
                return error(format!(
                    "[[reads.contamination.donors]] número {}: el {role} «{id}» no está en \
                     el escenario",
                    index + 1
                ));
            }
        }
    }
    let mut seen: Vec<&str> = Vec::new();
    for entry in &reads.donors {
        let donor = entry.donor.as_str();
        if seen.contains(&donor) {
            continue;
        }
        seen.push(donor);
        let mut total: f64 = reads
            .donors
            .iter()
            .filter(|d| d.donor == donor)
            .map(|d| d.fraction)
            .sum();
        if let Some((_, max)) = reads.contamination {
            let population = &populations[population_of(donor).expect("checked above")];
            let others = population.individuals.len() - 1;
            let random = population
                .individuals
                .iter()
                .filter(|id| *id != donor && !reads.donors.iter().any(|d| &d.receptor == *id))
                .count();
            // Sin receptores al azar no da nada al azar. Un donante solo en
            // su población (con donante indicado, caso límite 138) tiene
            // `others = 0`, y `0 / 0` daría NaN, que pasa la comparación.
            if random > 0 {
                total += max * random as f64 / others as f64;
            }
        }
        if total > 1.0 + DONOR_SUM_SLACK {
            return error(format!(
                "[reads.contamination] el donante «{donor}» da a sus receptores una \
                 fracción que suma {total} (sus receptores indicados más, con \
                 contaminación al azar, lo que puede dar al azar con max): debe sumar \
                 como mucho 1"
            ));
        }
    }
    Ok(())
}

fn parse_pcr(raw: RawPcr) -> Result<PcrModel, String> {
    let gc_curve = match raw.gc_curve {
        None => GcCurve::default(),
        Some(knots) => {
            // Cada nudo, exactamente dos valores: leído como par, un tercero
            // se ignoraba (C-11 de la revisión de cierre).
            let pairs = knots
                .iter()
                .map(|knot| match knot[..] {
                    [gc, efficiency] => Ok((gc, efficiency)),
                    _ => error(format!(
                        "[reads.pcr] cada nudo de gc_curve es [GC, eficiencia], dos valores; \
                         hay uno con {}",
                        knot.len()
                    )),
                })
                .collect::<Result<Vec<_>, _>>()?;
            GcCurve::new(pairs)?
        }
    };
    PcrModel::new(
        raw.duplicate_fraction,
        raw.cycles,
        raw.efficiency,
        raw.early_cycles,
        gc_curve,
        raw.homopolymer_pcr_fold,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    const MINIMAL: &str = r#"
        seed = "5eed00000000000000000000000000000000000000000000000000000000f001"
        [reference]
        sequences = [{ id = "chr1", length = 1000 }]
        [snvs]
        snps = 10
        indels = 2
        [[populations]]
        id = "P1"
        size = 3
        frequencies = { model = "uniform", min = 0.05, max = 0.5 }
    "#;

    /// Menor m4 de la revisión de la versión 0.5.0: el espectro es
    /// obligatorio solo si se pide algún sitio generado. Sin `frequencies`,
    /// `snps = 0`, `snp_mean = 0.0` con `indels = 0` y una sección vacía
    /// valen; `snps = 1` o `indels = 1` no. Con la matriz generada y nada que
    /// sortear, el espectro se sigue admitiendo (una plantilla de lote con
    /// `snps` en la tabla puede llevar una fila con 0); sin matriz generada
    /// sigue prohibido.
    #[test]
    fn the_frequency_spectrum_is_required_only_when_sites_are_drawn() {
        let parse = |snvs: &str, frequencies: bool| {
            let text = MINIMAL.replace("snps = 10\n        indels = 2", snvs);
            let text = if frequencies {
                text
            } else {
                text.replace(
                    "frequencies = { model = \"uniform\", min = 0.05, max = 0.5 }",
                    "",
                )
            };
            Scenario::parse(&text, Path::new("/x"))
        };
        for snvs in ["snps = 0", "snp_mean = 0.0\nindels = 0", ""] {
            let scenario = parse(snvs, false).unwrap();
            assert!(scenario.populations[0].spectrum.is_none(), "{snvs}");
            assert!(parse(snvs, true).is_ok(), "{snvs}");
        }
        for snvs in ["snps = 1", "snps = 0\nindels = 1", "snp_density = 0.5"] {
            let error = parse(snvs, false).unwrap_err();
            assert!(error.contains("necesita `frequencies`"), "{snvs}: {error}");
        }
        let error = parse("genotypes = \"g.vcf\"", true).unwrap_err();
        assert!(
            error.contains("solo se usa con la matriz generada"),
            "{error}"
        );
    }

    /// **Topes de `length` y `size`** (C-2 de la revisión de cierre): una
    /// longitud o un tamaño desmesurados son un error de configuración, antes
    /// de reservar nada, y no un aborto por memoria o un pánico. El tope de
    /// la referencia es de la suma de sus secuencias; el de individuos, por
    /// población (antes de construir sus nombres) y del escenario entero.
    #[test]
    fn huge_lengths_and_sizes_are_rejected_before_allocating() {
        let parse = |text: String| Scenario::parse(&text, Path::new("/x"));
        let sequences = |a: u64, b: u64| {
            MINIMAL.replace(
                "sequences = [{ id = \"chr1\", length = 1000 }]",
                &format!(
                    "sequences = [{{ id = \"chr1\", length = {a} }}, \
                     {{ id = \"chr2\", length = {b} }}]"
                ),
            )
        };
        assert!(parse(sequences(60_000_000, 40_000_000)).is_ok());
        for (a, b) in [
            (60_000_000, 40_000_001),
            (100_000_001, 1),
            (1_000_000_000_000, 1),
            (i64::MAX as u64, i64::MAX as u64),
        ] {
            let error = parse(sequences(a, b)).unwrap_err();
            assert!(
                error.contains("suman más de 100000000 bases"),
                "{a} {b}: {error}"
            );
        }
        let size = |n: &str| MINIMAL.replace("size = 3", &format!("size = {n}"));
        assert!(parse(size("100000")).is_ok());
        for n in ["100001", "4294967296", "9223372036854775807"] {
            let error = parse(size(n)).unwrap_err();
            assert!(
                error.contains("size no puede pasar de 100000"),
                "{n}: {error}"
            );
        }
        let two = |a: usize, b: usize| {
            MINIMAL.replace("size = 3", &format!("size = {a}"))
                + &format!(
                    "[[populations]]\nid = \"P2\"\nsize = {b}\n\
                     frequencies = {{ model = \"uniform\", min = 0.05, max = 0.5 }}\n"
                )
        };
        assert!(parse(two(60_000, 40_000)).is_ok());
        let error = parse(two(60_000, 40_001)).unwrap_err();
        assert!(
            error.contains("no puede tener más de 100000 individuos"),
            "{error}"
        );
    }

    #[test]
    fn a_minimal_configuration_gets_its_defaults() {
        let scenario = Scenario::parse(MINIMAL, Path::new("/x")).unwrap();
        assert_eq!(scenario.ploidy, 2);
        assert_eq!(
            scenario.populations[0].individuals,
            ["P1_1", "P1_2", "P1_3"]
        );
        assert!(scenario.reads.is_none());
        assert!(!scenario.haplotypes);
        let Some(generated) = &scenario.snvs.generated else {
            panic!("generated");
        };
        assert_eq!(generated.indels, Some(Count::Exact(2)));
        assert_eq!(generated.max_indel_length, 49);
    }

    #[test]
    fn invalid_configurations_are_rejected_with_a_message() {
        let cases = [
            (
                MINIMAL.replace("[reference]", "ploidy = 11\n[reference]"),
                "ploidy debe estar entre 1 y 10",
            ),
            (
                MINIMAL.replace("snps = 10", "snps = 10\nsnp_mean = 3.0"),
                "más de una forma",
            ),
            (
                MINIMAL.replace("model = \"uniform\", ", "model = \"other\", "),
                "desconocido",
            ),
            (
                MINIMAL.replace("id = \"chr1\"", "id = \"chr 1\""),
                "no es válido",
            ),
            (
                MINIMAL.replace("size = 3", "size = 0"),
                "no tiene individuos",
            ),
            (
                MINIMAL.replace("indels = 2", "indels = 2\nmax_indel_length = 50"),
                "max_indel_length",
            ),
            (MINIMAL.replace("[snvs]", "[snvs]\nunknown = 1"), "unknown"),
        ];
        for (text, expected) in cases {
            let error = Scenario::parse(&text, Path::new("/x")).unwrap_err();
            assert!(error.contains(expected), "{expected}: {error}");
        }
        let inbred_triploid = MINIMAL
            .replace("size = 3", "size = 3\ninbreeding = 0.5")
            .replace("[reference]", "ploidy = 3\n[reference]");
        assert!(
            Scenario::parse(&inbred_triploid, Path::new("/x"))
                .unwrap_err()
                .contains("diploides")
        );
    }

    /// **Caso límite 137: las comprobaciones de la configuración que ninguna
    /// prueba vigilaba** (hallazgo C-4 de la revisión de la versión 0.5.0:
    /// quitadas a la vez, pasaba la batería entera). Cada fila es una
    /// configuración que solo esa comprobación rechaza, con el trozo de su
    /// mensaje. Las primeras, los identificadores de población y de
    /// individuo, son las que impiden escribir fuera de la salida
    /// (`../../fuera`) o romper el nombre de lectura (`a:b`); la de
    /// población importa también con `size`, porque los nombres generados
    /// (`<población>_<n>`) no se vuelven a comprobar. Muere si desaparece
    /// cualquiera de ellas: o la configuración pasa, o falla después con otro
    /// mensaje (una población repetida, con el de sus individuos repetidos).
    #[test]
    fn every_remaining_guard_rejects_with_its_message() {
        let population = |id: &str, members: &str| {
            format!(
                "[[populations]]\nid = \"{id}\"\n{members}\n\
                 frequencies = {{ model = \"uniform\", min = 0.05, max = 0.5 }}\n"
            )
        };
        let region = |start: u64, end: u64, weight: &str| {
            format!(
                "[[snvs.regions]]\nsequence = \"chr1\"\nstart = {start}\nend = {end}\n\
                 weight = {weight}\n"
            )
        };
        let snvs = |extra: &str| MINIMAL.replace("indels = 2", &format!("indels = 2\n{extra}"));
        let ms = |extra: &str| format!("{MINIMAL}[microsatellites]\nmean_steps = 1.0\n{extra}\n");
        let cases = [
            (
                MINIMAL.replace("\"P1\"", "\"../x\""),
                "el identificador de población «../x»",
            ),
            (
                MINIMAL.replace("\"P1\"", "\"a:b\""),
                "el identificador de población «a:b»",
            ),
            (
                MINIMAL.replace("size = 3", "individual_ids = [\"../../fuera\"]"),
                "el identificador de individuo «../../fuera»",
            ),
            (
                MINIMAL.replace("size = 3", "individual_ids = [\"a:b\"]"),
                "el identificador de individuo «a:b»",
            ),
            (
                format!("{MINIMAL}{}", population("P1", "size = 1")),
                "la población «P1» está repetida",
            ),
            (
                format!(
                    "{MINIMAL}{}",
                    population("P2", "individual_ids = [\"x\", \"x\"]")
                ),
                "el individuo «x» está repetido",
            ),
            (
                MINIMAL.replace("size = 3", "individual_ids = []"),
                "individual_ids no puede estar vacío",
            ),
            (
                MINIMAL.replace("size = 3", "size = 3\nindividual_ids = [\"a\", \"b\"]"),
                "debe tener `size` elementos",
            ),
            (
                MINIMAL.replace(
                    "sequences = [{ id = \"chr1\", length = 1000 }]",
                    "fasta = \"r.fa\"\ncomposition = { A = 0.25, C = 0.25, G = 0.25, T = 0.25 }",
                ),
                "con `fasta` no admite `composition`",
            ),
            (
                MINIMAL.replace("length = 1000", "length = 0"),
                "la secuencia «chr1» tiene longitud 0",
            ),
            (
                MINIMAL.replace(
                    "{ id = \"chr1\", length = 1000 }",
                    "{ id = \"chr1\", length = 1000 }, { id = \"chr1\", length = 10 }",
                ),
                "la secuencia «chr1» está repetida",
            ),
            (
                MINIMAL.replace("[{ id = \"chr1\", length = 1000 }]", "[]"),
                "necesita al menos una secuencia",
            ),
            (
                format!(
                    "populations = []\n{}",
                    MINIMAL
                        .split("[[populations]]")
                        .next()
                        .unwrap()
                        .replace("snps = 10\n        indels = 2", "")
                ),
                "hace falta al menos una población",
            ),
            (
                format!("{MINIMAL}{}", region(0, 10, "1")),
                "hace falta 1 ≤ start ≤ end",
            ),
            (
                format!("{MINIMAL}{}", region(20, 10, "1")),
                "hace falta 1 ≤ start ≤ end",
            ),
            (
                format!("{MINIMAL}{}{}", region(1, 10, "1"), region(10, 20, "1")),
                "se solapan",
            ),
            (
                format!("{MINIMAL}{}", region(1, 10, "-1")),
                "weight debe ser finito y no negativo",
            ),
            (
                snvs("outside_weight = -1"),
                "outside_weight debe ser finito y no negativo",
            ),
            (
                snvs("insertion_fraction = 1.5"),
                "insertion_fraction debe estar en [0, 1]",
            ),
            (
                snvs("length_geometric_p = 0.0"),
                "length_geometric_p debe estar en (0, 1]",
            ),
            (
                MINIMAL.replace("size = 3", "size = 3\ninbreeding = 2.0"),
                "inbreeding debe estar en [0, 1]",
            ),
            (
                MINIMAL.replace("[reference]", "ploidy = 0\n[reference]"),
                "ploidy debe estar entre 1 y 10; vale 0",
            ),
            (
                ms("expansion_bias = 2.0"),
                "expansion_bias debe estar en [0, 1]",
            ),
            (ms("max_units = 1"), "max_units debe ser al menos 2"),
            (
                ms("min_copies = [1, 6, 6, 6, 5, 4]"),
                "cada valor de min_copies debe ser al menos 2",
            ),
            (
                format!("{MINIMAL}[roh]\nmean = -1\nmin_length = 10\nmax_length = 20\n"),
                "[roh] mean debe ser finita y estar en [0, 10^6]",
            ),
            (
                format!("{MINIMAL}[roh]\nmean = 1\nmin_length = 10\nmax_length = 10000000000\n"),
                "[roh] hace falta 1 ≤ min_length ≤ max_length ≤ 10^9",
            ),
            (
                format!("{MINIMAL}[structural.deletions]\nmean = 2000000\n"),
                "mean debe ser finita y estar en [0, 10^6]",
            ),
        ];
        for (text, expected) in cases {
            let error = Scenario::parse(&text, Path::new("/x")).unwrap_err();
            assert!(error.contains(expected), "{expected}: {error}");
        }
    }

    #[test]
    fn supplied_matrix_forbids_frequency_models() {
        let text = MINIMAL.replace("snps = 10\n        indels = 2", "tsv = \"s.tsv\"");
        assert!(
            Scenario::parse(&text, Path::new("/x"))
                .unwrap_err()
                .contains("frequencies")
        );
        let text = text.replace(
            "frequencies = { model = \"uniform\", min = 0.05, max = 0.5 }",
            "",
        );
        let scenario = Scenario::parse(&text, Path::new("/x")).unwrap();
        assert_eq!(
            scenario.snvs,
            SnvSource {
                frequencies: Some(FrequencyFile::Tsv(PathBuf::from("/x/s.tsv"))),
                ..SnvSource::default()
            }
        );
    }

    /// `quality_read_sd` y `quality_base_sd` (F1-LEC-02 desde E8b): por
    /// omisión 1,5 y 2,5; cada una 0 exacto o en `[0,01, 10]` (una positiva
    /// más pequeña rompe la corrección del error medio); `scenario.json` las publica,
    /// con los niveles, salvo con las dos en 0 (la curva fija de antes, sin
    /// claves nuevas).
    #[test]
    fn the_quality_spread_is_validated() {
        let parse = |extra: &str| {
            Scenario::parse(
                &format!("{MINIMAL}[reads]\ncoverage = 5\n{extra}"),
                Path::new("/x"),
            )
        };
        let spread = |extra: &str| parse(extra).map(|s| s.reads.unwrap().profile.quality_spread);
        assert_eq!(spread(""), Ok(QualitySpread::DEFAULT));
        assert_eq!(
            QualitySpread::DEFAULT,
            QualitySpread {
                read_sd: 1.5,
                base_sd: 2.5
            }
        );
        assert_eq!(
            spread("quality_read_sd = 0\nquality_base_sd = 10\n"),
            Ok(QualitySpread {
                read_sd: 0.0,
                base_sd: 10.0
            })
        );
        assert_eq!(
            spread("quality_read_sd = 3\n"),
            Ok(QualitySpread {
                read_sd: 3.0,
                base_sd: 2.5
            })
        );
        for key in ["quality_read_sd", "quality_base_sd"] {
            for bad in ["-0.5", "10.5", "nan", "inf", "1e-12", "0.0099"] {
                let detail = spread(&format!("{key} = {bad}\n")).unwrap_err();
                assert!(detail.contains(key), "{key} = {bad}: {detail}");
                assert!(detail.contains("0.01"), "{key} = {bad}: {detail}");
            }
            // Los dos bordes del rango positivo y el 0 exacto valen.
            for good in ["0", "0.01", "10"] {
                assert!(
                    spread(&format!("{key} = {good}\n")).is_ok(),
                    "{key} = {good}"
                );
            }
        }
        let json = parse("").unwrap().effective_json();
        let quality = &json["reads"]["quality"];
        assert_eq!(
            (&quality["read_sd"], &quality["base_sd"], &quality["levels"]),
            (
                &json!(1.5),
                &json!(2.5),
                &json!([2, 12, 22, 27, 32, 37, 41])
            )
        );
        let json = parse("quality_base_sd = 0\n").unwrap().effective_json();
        assert_eq!(json["reads"]["quality"]["base_sd"], 0.0);
        let json = parse("quality_read_sd = 0\nquality_base_sd = 0\n")
            .unwrap()
            .effective_json();
        assert!(json["reads"].get("quality").is_none());
    }

    /// `[reads]`: cada validación con un valor que solo ella rechaza (los
    /// demás, en su valor por omisión), y los bordes que valen. Muere si
    /// cualquiera de las comprobaciones de cobertura, longitud de lectura,
    /// inserto (media, desviación, orden y tope) desaparece.
    #[test]
    fn the_reads_section_is_validated() {
        let parse =
            |extra: &str| Scenario::parse(&format!("{MINIMAL}[reads]\n{extra}"), Path::new("/x"));
        for (extra, expected) in [
            ("coverage = -1\n", "coverage"),
            ("coverage = nan\n", "coverage"),
            ("coverage = inf\n", "coverage"),
            ("coverage = 5\nread_length = 0\n", "read_length"),
            ("coverage = 5\nread_length = 151\n", "read_length"),
            ("coverage = 5\ninsert_mean = nan\n", "insert_mean"),
            ("coverage = 5\ninsert_mean = inf\n", "insert_mean"),
            ("coverage = 5\ninsert_sd = 0\n", "insert_sd"),
            ("coverage = 5\ninsert_sd = -1\n", "insert_sd"),
            ("coverage = 5\ninsert_sd = inf\n", "insert_sd"),
            ("coverage = 5\ninsert_min = 149\n", "insert_min"),
            ("coverage = 5\ninsert_min = 451\n", "insert_min"),
            (
                "coverage = 5\ninsert_max = 1001\n",
                "insert_max no puede pasar de 1000",
            ),
        ] {
            let detail = parse(extra).unwrap_err();
            assert!(detail.contains(expected), "{extra:?}: {detail}");
        }
        for good in [
            "coverage = 0\n",
            "coverage = 5\nread_length = 1\n",
            "coverage = 5\nread_length = 150\ninsert_min = 150\n",
            "coverage = 5\ninsert_min = 300\ninsert_max = 300\n",
            "coverage = 5\ninsert_max = 1000\n",
        ] {
            assert!(parse(good).is_ok(), "{good:?}: {:?}", parse(good).err());
        }
    }

    /// `[reads.stutter]`: cuatro pesos finitos, no negativos y no todos 0;
    /// seis tasas, cada una en [0, 1]. Cada caso rechaza por una sola razón.
    /// Muere si desaparece la comprobación del dominio de los pesos o la de
    /// las tasas.
    #[test]
    fn the_stutter_section_is_validated() {
        let parse = |stutter: &str| {
            Scenario::parse(
                &format!(
                    "{MINIMAL}[microsatellites]\nmean_steps = 1.0\n\
                     [reads]\ncoverage = 5\n[reads.stutter]\n{stutter}"
                ),
                Path::new("/x"),
            )
        };
        let weights = "step_weights = [0.05, 0.15, 0.6, 0.2]\n";
        for (stutter, expected) in [
            (
                "step_weights = [0.15, 0.6, 0.2]\n".to_owned(),
                "cuatro pesos",
            ),
            (
                "step_weights = [-0.05, 0.15, 0.6, 0.2]\n".to_owned(),
                "pesos",
            ),
            ("step_weights = [nan, 0.15, 0.6, 0.2]\n".to_owned(), "pesos"),
            ("step_weights = [inf, 0.15, 0.6, 0.2]\n".to_owned(), "pesos"),
            ("step_weights = [0, 0, 0, 0]\n".to_owned(), "pesos"),
            (
                format!("{weights}rates = [0.1, 0.1, 0.1, 0.1, 0.1]\n"),
                "seis tasas",
            ),
            (
                format!("{weights}rates = [0.1, 0.1, 0.1, 0.1, 0.1, 1.5]\n"),
                "tasa",
            ),
            (
                format!("{weights}rates = [-0.1, 0.1, 0.1, 0.1, 0.1, 0.1]\n"),
                "tasa",
            ),
            (
                format!("{weights}rates = [0.1, 0.1, nan, 0.1, 0.1, 0.1]\n"),
                "tasa",
            ),
        ] {
            let detail = parse(&stutter).unwrap_err();
            assert!(
                detail.contains("[reads.stutter]") && detail.contains(expected),
                "{stutter:?}: {detail}"
            );
        }
        for good in [
            weights.to_owned(),
            "step_weights = [0, 0, 0, 1]\n".to_owned(),
            format!("{weights}rates = [0, 0, 0, 0, 0, 1]\n"),
        ] {
            assert!(parse(&good).is_ok(), "{good:?}: {:?}", parse(&good).err());
        }
    }

    /// `[reads.chimeras]`: `rate` obligatoria en [0, 1]; con 0 no se activa
    /// nada (ni parámetros nuevos ni, por tanto, muestreador con quimeras).
    #[test]
    fn the_chimera_section_is_validated() {
        let parse = |extra: &str| {
            Scenario::parse(
                &format!("{MINIMAL}[reads]\ncoverage = 5\n{extra}"),
                Path::new("/x"),
            )
        };
        let rate = |value: &str| {
            parse(&format!("[reads.chimeras]\nrate = {value}\n"))
                .map(|scenario| scenario.reads.unwrap().chimera_rate)
        };
        assert_eq!(parse("").unwrap().reads.unwrap().chimera_rate, None);
        // Con tasa 0 la sección no activa nada: ni campo en el nombre ni
        // claves en `scenario.json`.
        assert_eq!(rate("0"), Ok(None));
        assert_eq!(rate("0.25"), Ok(Some(0.25)));
        assert_eq!(rate("1"), Ok(Some(1.0)));
        for bad in ["-0.1", "1.5", "nan", "inf"] {
            assert!(rate(bad).unwrap_err().contains("rate"), "{bad}");
        }
        assert!(parse("[reads.chimeras]\n").is_err());
        assert!(parse("[reads.chimeras]\nrate = 0.1\nfoo = 1\n").is_err());
        let json = parse("[reads.chimeras]\nrate = 0.25\n")
            .unwrap()
            .effective_json();
        assert_eq!(json["reads"]["chimeras"]["rate"], 0.25);
        let json = parse("[reads.chimeras]\nrate = 0\n")
            .unwrap()
            .effective_json();
        assert!(json["reads"].get("chimeras").is_none());
    }

    /// `[reads.index_hopping]` y `[reads.contamination]` (F1-LEC-09): dominios;
    /// con tasa 0 o `max = 0` no se activa nada (ni parámetros nuevos ni,
    /// por tanto, reparto ni azar); el salto exige dos individuos o más y la
    /// contaminación al azar, dos o más en cada población con algún
    /// individuo sin donante indicado (casos límite 90, 93 y 138), y solo
    /// cuando están activos.
    #[test]
    fn the_exchange_sections_are_validated() {
        let parse = |extra: &str| {
            Scenario::parse(
                &format!("{MINIMAL}[reads]\ncoverage = 5\n{extra}"),
                Path::new("/x"),
            )
        };
        let hop = |value: &str| {
            parse(&format!("[reads.index_hopping]\nrate = {value}\n"))
                .map(|scenario| scenario.reads.unwrap().index_hopping_rate)
        };
        let reads = parse("").unwrap().reads.unwrap();
        assert_eq!(
            (reads.index_hopping_rate, reads.contamination),
            (None, None)
        );
        assert_eq!(hop("0"), Ok(None));
        assert_eq!(hop("0.01"), Ok(Some(0.01)));
        assert_eq!(hop("1"), Ok(Some(1.0)));
        for bad in ["-0.1", "1.5", "nan", "inf"] {
            assert!(hop(bad).unwrap_err().contains("rate"), "{bad}");
        }
        assert!(parse("[reads.index_hopping]\n").is_err());
        assert!(parse("[reads.index_hopping]\nrate = 0.1\nfoo = 1\n").is_err());
        let contamination = |min: &str, max: &str| {
            parse(&format!(
                "[reads.contamination]\nmin = {min}\nmax = {max}\n"
            ))
            .map(|scenario| scenario.reads.unwrap().contamination)
        };
        assert_eq!(contamination("0", "0"), Ok(None));
        assert_eq!(contamination("0", "0.1"), Ok(Some((0.0, 0.1))));
        assert_eq!(contamination("0.2", "0.2"), Ok(Some((0.2, 0.2))));
        assert_eq!(contamination("1", "1"), Ok(Some((1.0, 1.0))));
        for (min, max) in [
            ("0.2", "0.1"),
            ("-0.1", "0.1"),
            ("0", "1.5"),
            ("nan", "0.1"),
        ] {
            assert!(
                contamination(min, max).unwrap_err().contains("min ≤ max"),
                "{min} {max}"
            );
        }
        assert!(parse("[reads.contamination]\nmax = 0.1\n").is_err());
        let json = parse(
            "[reads.index_hopping]\nrate = 0.25\n[reads.contamination]\nmin = 0.1\nmax = 0.3\n",
        )
        .unwrap()
        .effective_json();
        assert_eq!(json["reads"]["index_hopping"]["rate"], 0.25);
        assert_eq!(json["reads"]["contamination"]["min"], 0.1);
        assert_eq!(json["reads"]["contamination"]["max"], 0.3);
        assert!(json["reads"]["contamination"]["limitations"][0].is_string());
        let json =
            parse("[reads.index_hopping]\nrate = 0\n[reads.contamination]\nmin = 0\nmax = 0\n")
                .unwrap()
                .effective_json();
        assert!(json["reads"].get("index_hopping").is_none());
        assert!(json["reads"].get("contamination").is_none());

        // Un individuo solo: el salto es un error, salvo con tasa 0.
        let alone = MINIMAL.replace("size = 3", "size = 1");
        let with = |base: &str, extra: &str| {
            Scenario::parse(
                &format!("{base}[reads]\ncoverage = 5\n{extra}"),
                Path::new("/x"),
            )
        };
        let error = with(&alone, "[reads.index_hopping]\nrate = 0.1\n").unwrap_err();
        assert!(error.contains("dos individuos"), "{error}");
        assert!(with(&alone, "[reads.index_hopping]\nrate = 0\n").is_ok());
        // Dos poblaciones de 3 y 1: el salto vale; la contaminación, no, y
        // el mensaje nombra la población sola.
        let two = format!(
            "{MINIMAL}[[populations]]\nid = \"Q\"\nsize = 1\nfrequencies = {{ model = \"uniform\", min = 0.05, max = 0.5 }}\n"
        );
        assert!(with(&two, "[reads.index_hopping]\nrate = 0.1\n").is_ok());
        let error = with(&two, "[reads.contamination]\nmin = 0\nmax = 0.1\n").unwrap_err();
        assert!(error.contains("«Q»"), "{error}");
        assert!(with(&two, "[reads.contamination]\nmin = 0\nmax = 0\n").is_ok());

        // Caso límite 138: si el único individuo de Q tiene donante indicado,
        // no recibe nada al azar y se acepta; si lo tiene otro individuo,
        // Q_1 sigue siendo receptor al azar y es un error. Muere con la
        // regla anterior (dos por población siempre) y si se mira el
        // donante indicado de cualquier individuo y no el de los de Q.
        let random = "[reads.contamination]\nmin = 0\nmax = 0.1\n";
        let entry = |receptor: &str, donor: &str, fraction: &str| {
            format!(
                "[[reads.contamination.donors]]\nreceptor = \"{receptor}\"\ndonor = \"{donor}\"\nfraction = {fraction}\n"
            )
        };
        let designated = with(&two, &format!("{random}{}", entry("Q_1", "P1_1", "0.2")));
        assert!(designated.is_ok(), "{designated:?}");
        let error = with(&two, &format!("{random}{}", entry("P1_2", "P1_1", "0.2"))).unwrap_err();
        assert!(error.contains("«Q»"), "{error}");
        // Ser donante indicado de otro no quita a Q_1 de los receptores al
        // azar: sigue siendo un error (muere si se cuenta también al donante).
        let error = with(&two, &format!("{random}{}", entry("P1_2", "Q_1", "0.2"))).unwrap_err();
        assert!(error.contains("«Q»"), "{error}");
        // Q_1, solo en su población, como donante: no da nada al azar
        // (`0 / 0` daría NaN y aceptaría cualquier suma), así que 0,6 + 0,6
        // pasa de 1 y es un error que lo nombra.
        let error = with(
            &two,
            &format!(
                "{random}{}{}{}",
                entry("Q_1", "P1_1", "0.2"),
                entry("P1_2", "Q_1", "0.6"),
                entry("P1_3", "Q_1", "0.6")
            ),
        )
        .unwrap_err();
        assert!(
            error.contains("«Q_1»") && error.contains("como mucho 1"),
            "{error}"
        );
    }

    /// **Donantes indicados** (F1-LEC-10; caso límite 107): `min` y `max`
    /// dejan de ser obligatorios; los nombres deben existir; un receptor no
    /// es su propio donante ni tiene dos; lo que da cada donante suma como
    /// mucho 1, con lo que puede dar al azar en el peor caso (`max × m / k`,
    /// con `m` solo los receptores al azar). Exactamente 1 se acepta. La
    /// lista sola no exige poblaciones de dos. Muere sin la comprobación de
    /// la suma, sin la parte al azar, si `m` cuenta también a los receptores
    /// indicados y si se compara con `≥`.
    #[test]
    fn designated_donors_are_validated() {
        let base = format!(
            "{MINIMAL}[[populations]]\nid = \"Q\"\nsize = 3\nfrequencies = {{ model = \"uniform\", min = 0.05, max = 0.5 }}\n[reads]\ncoverage = 5\n[reads.contamination]\n"
        );
        let parse = |extra: &str| Scenario::parse(&format!("{base}{extra}"), Path::new("/x"));
        let entry = |receptor: &str, donor: &str, fraction: &str| {
            format!(
                "[[reads.contamination.donors]]\nreceptor = \"{receptor}\"\ndonor = \"{donor}\"\nfraction = {fraction}\n"
            )
        };
        // Solo la lista: sin contaminación al azar, con los parámetros a
        // `null` y la lista publicada.
        let scenario = parse(&entry("P1_1", "Q_2", "0.25")).unwrap();
        let reads = scenario.reads.as_ref().unwrap();
        assert_eq!(reads.contamination, None);
        assert!(reads.contaminates());
        assert_eq!(
            reads.donors,
            [DesignatedDonor {
                receptor: "P1_1".to_owned(),
                donor: "Q_2".to_owned(),
                fraction: 0.25
            }]
        );
        let json = &scenario.effective_json()["reads"]["contamination"];
        for key in ["model", "min", "max"] {
            assert!(json[key].is_null(), "{key}: {json}");
        }
        assert_eq!(json["donors"][0]["receptor"], "P1_1");
        assert_eq!(json["donors"][0]["donor"], "Q_2");
        assert_eq!(json["donors"][0]["fraction"], 0.25);
        assert!(json["limitations"][0].is_string());
        // Una lista vacía sin `min` ni `max`, como sin la sección.
        let scenario = parse("donors = []\n").unwrap();
        assert!(!scenario.reads.as_ref().unwrap().contaminates());
        assert!(
            scenario.effective_json()["reads"]
                .get("contamination")
                .is_none()
        );
        // Con contaminación al azar y sin lista, la clave no aparece.
        let json = parse("min = 0\nmax = 0.1\n").unwrap().effective_json();
        assert!(json["reads"]["contamination"].get("donors").is_none());
        assert_eq!(json["reads"]["contamination"]["model"], "uniform");

        for (extra, expected) in [
            (String::new(), "necesita min y max"),
            ("min = 0.1\n".to_owned(), "los dos o ninguno"),
            (entry("P1_9", "Q_2", "0.1"), "«P1_9» no está"),
            (entry("P1_1", "Q_9", "0.1"), "«Q_9» no está"),
            (entry("P1_1", "P1_1", "0.1"), "su propio donante"),
            (entry("P1_1", "Q_1", "1.5"), "[0, 1]"),
            (entry("P1_1", "Q_1", "nan"), "[0, 1]"),
            (
                format!(
                    "{}{}",
                    entry("P1_1", "Q_1", "0.1"),
                    entry("P1_1", "Q_2", "0.1")
                ),
                "ya tiene donante",
            ),
            (
                format!(
                    "{}{}",
                    entry("P1_1", "Q_1", "0.5"),
                    entry("P1_2", "Q_1", "0.6")
                ),
                "«Q_1»",
            ),
            // Con contaminación al azar, P1_1 puede dar además
            // 0,3 × 2 / 2 a P1_2 y P1_3: 0,8 + 0,3 pasa de 1.
            (
                format!("min = 0\nmax = 0.3\n{}", entry("Q_1", "P1_1", "0.8")),
                "«P1_1»",
            ),
        ] {
            let error = parse(&extra).unwrap_err();
            assert!(error.contains(expected), "{extra}: {error}");
        }
        // Justo por encima de 1, error: la holgura del redondeo es de una
        // milmillonésima, no más (menor de la revisión de la entrega 11).
        let error = parse(&format!(
            "{}{}",
            entry("P1_1", "Q_1", "0.5"),
            entry("P1_2", "Q_1", "0.500001")
        ))
        .unwrap_err();
        assert!(error.contains("«Q_1»"), "{error}");
        // Exactamente 1 se acepta, sin y con la parte al azar.
        for extra in [
            format!(
                "{}{}",
                entry("P1_1", "Q_1", "0.5"),
                entry("P1_2", "Q_1", "0.5")
            ),
            format!(
                "{}{}{}",
                entry("P1_1", "Q_1", "0.7"),
                entry("P1_2", "Q_1", "0.2"),
                entry("P1_3", "Q_1", "0.1")
            ),
            format!("min = 0\nmax = 0.2\n{}", entry("Q_1", "P1_1", "0.8")),
            // P1_2 tiene donante indicado: P1_1 solo puede dar al azar a
            // P1_3, 0,3 × 1 / 2, y 0,8 + 0,15 no pasa de 1.
            format!(
                "min = 0\nmax = 0.3\n{}{}",
                entry("Q_1", "P1_1", "0.8"),
                entry("P1_2", "Q_2", "0.1")
            ),
        ] {
            assert!(parse(&extra).is_ok(), "{extra}: {:?}", parse(&extra));
        }
        // La lista sola no exige poblaciones de dos individuos.
        let alone = format!(
            "{MINIMAL}[[populations]]\nid = \"Q\"\nsize = 1\nfrequencies = {{ model = \"uniform\", min = 0.05, max = 0.5 }}\n[reads]\ncoverage = 5\n[reads.contamination]\n{}",
            entry("P1_1", "Q_1", "0.3")
        );
        assert!(Scenario::parse(&alone, Path::new("/x")).is_ok());
    }

    /// `[roh]` con lista (F1-IND-07): sin las tres claves del sorteo no se
    /// sortea, y `parameters.roh` las publica a `null` con el nombre de la
    /// lista; con las tres, las dos cosas. La lista entra en los ficheros de
    /// entrada (la huella del lote).
    #[test]
    fn the_roh_list_is_configured() {
        let parse = |extra: &str| {
            Scenario::parse(&format!("{MINIMAL}[roh]\n{extra}"), Path::new("/x")).unwrap()
        };
        let scenario = parse("list = \"dir/t.tsv\"\n");
        let roh = scenario.roh.as_ref().unwrap();
        assert_eq!(roh.draw, None);
        assert_eq!(roh.list, Some(PathBuf::from("/x/dir/t.tsv")));
        assert_eq!(scenario.input_files(), [Path::new("/x/dir/t.tsv")]);
        let json = &scenario.effective_json()["roh"];
        assert_eq!(json["list"], "t.tsv");
        for key in ["poisson_mean_per_individual", "min_length", "max_length"] {
            assert!(json[key].is_null(), "{key}: {json}");
        }
        let scenario = parse("list = \"t.tsv\"\nmean = 2\nmin_length = 10\nmax_length = 20\n");
        let json = &scenario.effective_json()["roh"];
        assert_eq!(json["list"], "t.tsv");
        assert_eq!(json["poisson_mean_per_individual"], 2.0);
        assert_eq!(json["max_length"], 20);
    }

    /// `[reads.pcr]`: valores por omisión, dominios y el multiplicador de
    /// homopolímeros solo con tartamudeo (caso límite 46: de 1 a 37).
    #[test]
    fn the_pcr_section_is_validated() {
        let reads = "[reads]\ncoverage = 5\n[reads.pcr]\nduplicate_fraction = 0.1\ncycles = 10\nefficiency = 0.9\n";
        let micro = "[microsatellites]\nmean_steps = 1.0\n";
        let stutter = "[reads.stutter]\nstep_weights = [0.05, 0.15, 0.6, 0.2]\n";
        let parse = |extra: &str| Scenario::parse(&format!("{MINIMAL}{extra}"), Path::new("/x"));
        let scenario = parse(reads).unwrap();
        let pcr = scenario.reads.unwrap().pcr.unwrap();
        assert_eq!(pcr.early_cycles, 3);
        assert!(pcr.gc_curve.is_neutral());
        assert_eq!(pcr.homopolymer_fold, None);
        let fold = |value: &str| {
            parse(&format!(
                "{micro}{}homopolymer_pcr_fold = {value}\n{stutter}",
                reads
            ))
        };
        assert!(fold("1.0").is_ok());
        assert!(fold("37.0").is_ok());
        for bad in ["0.99", "37.5"] {
            assert!(
                fold(bad).unwrap_err().contains("homopolymer_pcr_fold"),
                "{bad}"
            );
        }
        let without_stutter = parse(&format!("{reads}homopolymer_pcr_fold = 2.0\n")).unwrap_err();
        assert!(
            without_stutter.contains("[reads.stutter]"),
            "{without_stutter}"
        );
        for (extra, expected) in [
            ("early_cycles = 7\n", "early_cycles"),
            ("gc_curve = [[0.5, 1.0]]\n", "gc_curve"),
            (
                "gc_curve = [[0.0, 1.0, 0.5], [1.0, 1.0]]\n",
                "dos valores; hay uno con 3",
            ),
            ("gc_curve = [[0.0], [1.0, 1.0]]\n", "hay uno con 1"),
            ("max_family_size = 3\n", "max_family_size"),
        ] {
            let error = parse(&format!("{reads}{extra}")).unwrap_err();
            assert!(error.contains(expected), "{expected}: {error}");
        }
        let error = parse(&reads.replace("0.1", "0.99")).unwrap_err();
        assert!(error.contains("no es alcanzable"), "{error}");
        let error = parse(&reads.replace("cycles = 10\n", "")).unwrap_err();
        assert!(error.contains("cycles"), "{error}");
    }

    /// `[structural]` de la entrega 6b (F1-EST-07): la dispersa, y
    /// divergencia, fracción de *indels* e invertidas solo en las dos
    /// duplicaciones, en [0, 1] y con sus valores por omisión; los *indels*
    /// de la divergencia toman la ley de longitud de `[snvs]`. Muere si una de
    /// las claves se admite fuera de las duplicaciones, si se acepta fuera de
    /// [0, 1] o si la ley de longitud no se toma de `[snvs]`.
    #[test]
    fn the_divergence_and_orientation_keys_are_validated() {
        let parse = |snvs: &str, extra: &str| {
            Scenario::parse(
                &format!("{}{extra}", MINIMAL.replace("indels = 2", snvs)),
                Path::new("/x"),
            )
        };
        let scenario = parse(
            "indels = 2\nlength_geometric_p = 0.5\nmax_indel_length = 7",
            "[structural.dispersed_duplications]\nmean = 0.5\ndivergence = 0.02\n\
             inverted_fraction = 0.3\n[structural.tandem_duplications]\nmean = 1\n\
             divergence_indel_fraction = 0.4\n",
        )
        .unwrap();
        let structural = scenario.structural.clone().unwrap();
        let mut dispersed = ClassConfig::new(0.5, 50, 2000, 1);
        dispersed.divergence = 0.02;
        dispersed.inverted_fraction = 0.3;
        let mut tandem = ClassConfig::new(1.0, 50, 2000, 2);
        tandem.divergence_indel_fraction = 0.4;
        assert_eq!(
            structural.classes,
            [
                (Class::TandemDuplication, tandem),
                (Class::DispersedDuplication, dispersed),
            ]
        );
        assert_eq!(
            (structural.indel_length_p, structural.indel_max_length),
            (0.5, 7)
        );
        let parameters = scenario.effective_json()["structural"].clone();
        assert_eq!(parameters["dispersed_duplications"]["divergence"], 0.02);
        assert_eq!(parameters["divergence_indel_lengths"]["max_length"], 7);
        for (extra, expected) in [
            (
                "[structural.deletions]\nmean = 1\ndivergence = 0.1\n",
                "[structural.deletions]: divergence solo se admite",
            ),
            (
                "[structural.inversions]\nmean = 1\ninverted_fraction = 0.1\n",
                "[structural.inversions]: inverted_fraction solo se admite",
            ),
            (
                "[structural.dispersed_duplications]\nmean = 1\ndivergence = 1.5\n",
                "divergence debe estar en [0, 1]",
            ),
            (
                "[structural.tandem_duplications]\nmean = 1\ndivergence_indel_fraction = -0.1\n",
                "divergence_indel_fraction debe estar en [0, 1]",
            ),
            (
                "[structural.dispersed_duplications]\nmean = 1\ninverted_fraction = 1.01\n",
                "inverted_fraction debe estar en [0, 1]",
            ),
            (
                "[structural.dispersed_duplications]\nmean = 1\ncopies = 2\n",
                "copies solo se admite",
            ),
        ] {
            let error = parse("indels = 2", extra).unwrap_err();
            assert!(error.contains(expected), "{extra}: {error}");
        }
        for (extra, ok) in [
            (
                "[structural.dispersed_duplications]\nmean = 1\ndivergence = 1.0\n",
                true,
            ),
            (
                "[structural.dispersed_duplications]\nmean = 1\ndivergence = 0.0\n",
                true,
            ),
        ] {
            assert_eq!(parse("indels = 2", extra).is_ok(), ok, "{extra}");
        }
    }

    /// `[private]`, `[roh]` e `individual_inbreeding` (entrega 7): valores
    /// por omisión, la forma de los *indels* tomada de `[snvs]`, dominios, y
    /// F por individuo y tramos solo en diploides (caso límite 75; las
    /// privadas valen en cualquier ploidía). Sin ellos, los parámetros
    /// efectivos no ganan ninguna clave.
    #[test]
    fn the_entrega_7_sections_are_validated() {
        let parse = |text: &str| Scenario::parse(text, Path::new("/x"));
        let plain = parse(MINIMAL).unwrap();
        assert!(plain.private.is_none() && plain.roh.is_none());
        let parameters = plain.effective_json();
        assert!(parameters.get("private").is_none() && parameters.get("roh").is_none());
        assert!(
            parameters["populations"][0]
                .get("individual_inbreeding")
                .is_none()
        );
        let full = MINIMAL
            .replace(
                "indels = 2",
                "indels = 2\ninsertion_fraction = 0.5\nmax_indel_length = 9",
            )
            .replace(
                "size = 3",
                "size = 3\nindividual_inbreeding = { model = \"uniform\", min = 0.2, max = 0.2 }",
            );
        let scenario = parse(&format!(
            "{full}[private]\nsnp_per_mb = 12.5\nmax_extra_carriers = 3\n[roh]\nmean = 1.5\n\
             min_length = 100\nmax_length = 100\n"
        ))
        .unwrap();
        let private = scenario.private.clone().unwrap();
        assert_eq!(private.snps, Amount::PerMb(12.5));
        assert_eq!(private.indels, Amount::Mean(0.0));
        assert_eq!(private.max_extra_carriers, 3);
        assert_eq!(
            (private.insertion_fraction, private.max_indel_length),
            (0.5, 9)
        );
        assert_eq!(
            scenario.roh,
            Some(RohConfig {
                draw: Some(RohDraw {
                    mean: 1.5,
                    min_length: 100,
                    max_length: 100
                }),
                list: None,
            })
        );
        assert!(scenario.effective_json()["roh"].get("list").is_none());
        assert_eq!(
            scenario.populations[0].individual_inbreeding,
            Some(IndividualInbreeding::Uniform { min: 0.2, max: 0.2 })
        );
        let parameters = scenario.effective_json();
        assert_eq!(parameters["private"]["max_extra_carriers"], 3);
        assert_eq!(parameters["roh"]["min_length"], 100);
        assert_eq!(
            parameters["populations"][0]["individual_inbreeding"]["max"],
            0.2
        );
        let defaults = parse(&format!("{MINIMAL}[private]\nindel_mean = 1\n"))
            .unwrap()
            .private
            .unwrap();
        assert_eq!(defaults.max_extra_carriers, 0);
        assert_eq!(defaults.insertion_fraction, DEFAULT_INSERTION_FRACTION);
        let triploid = MINIMAL.replace("[reference]", "ploidy = 3\n[reference]");
        assert!(parse(&format!("{triploid}[private]\nsnp_mean = 1\n")).is_ok());
        for (text, expected) in [
            (format!("{MINIMAL}[private]\n"), "[private] necesita"),
            (
                format!("{MINIMAL}[private]\nsnp_mean = 1\nsnp_per_mb = 2\n"),
                "no los dos",
            ),
            (format!("{MINIMAL}[private]\nindel_mean = -1\n"), "finita"),
            (format!("{MINIMAL}[private]\nsnps = 3\n"), "unknown field"),
            (
                format!("{triploid}[roh]\nmean = 1\nmin_length = 1\nmax_length = 2\n"),
                "solo se admite en diploides",
            ),
            (
                format!("{MINIMAL}[roh]\nmean = 1\nmin_length = 0\nmax_length = 2\n"),
                "1 ≤ min_length",
            ),
            (
                format!("{MINIMAL}[roh]\nmean = 1\nmin_length = 5\nmax_length = 2\n"),
                "min_length ≤ max_length",
            ),
            (format!("{MINIMAL}[roh]\nmean = 1\n"), "min_length"),
            (format!("{MINIMAL}[roh]\n"), "obligatorias sin `list`"),
            (
                format!("{MINIMAL}[roh]\nlist = \"t.tsv\"\nmean = 1\n"),
                "las tres o ninguna",
            ),
            (
                format!("{triploid}[roh]\nlist = \"t.tsv\"\n"),
                "solo se admite en diploides",
            ),
            (
                triploid.replace(
                    "size = 3",
                    "size = 3\nindividual_inbreeding = { model = \"uniform\", min = 0.0, max = 0.1 }",
                ),
                "solo se admite en diploides",
            ),
            (
                MINIMAL.replace(
                    "size = 3",
                    "size = 3\nindividual_inbreeding = { model = \"uniform\", min = 0.3, max = 0.1 }",
                ),
                "0 ≤ min ≤ max ≤ 1",
            ),
            (
                MINIMAL.replace(
                    "size = 3",
                    "size = 3\nindividual_inbreeding = { model = \"gamma\", min = 0.0, max = 0.1 }",
                ),
                "admite los modelos «uniform» y «beta», no «gamma»",
            ),
        ] {
            let error = parse(&text).unwrap_err();
            assert!(error.contains(expected), "{expected}: {error}");
        }
    }

    /// **Caso límite 152 y la beta en los parámetros** (F1-IND-07): una
    /// beta válida se lee y `scenario.json` la anota como
    /// `{"model": "beta", "mean", "sd"}`; `sd = 0` vale. Cada límite roto
    /// (`mean` 0, 1, negativa o `NaN`; `sd` negativa, infinita o `NaN`;
    /// `sd² = mean × (1 − mean)` exacto; las claves del otro modelo; la
    /// falta de una clave; triploides) da un error que nombra la población
    /// y la condición o la clave. Muere si se quita cualquiera de esas
    /// comprobaciones (la configuración pasaría) o si los parámetros anotan
    /// otra cosa.
    #[test]
    fn the_beta_individual_inbreeding_is_validated() {
        let with = |model: &str| {
            MINIMAL.replace(
                "size = 3",
                &format!("size = 3\nindividual_inbreeding = {{ {model} }}"),
            )
        };
        let parse = |text: &str| Scenario::parse(text, Path::new("/x"));
        let scenario = parse(&with("model = \"beta\", mean = 0.1, sd = 0.05")).unwrap();
        let population = &scenario.populations[0];
        assert_eq!(
            population.individual_inbreeding,
            Some(IndividualInbreeding::Beta {
                mean: 0.1,
                sd: 0.05
            })
        );
        assert_eq!(
            scenario.effective_json()["populations"][0]["individual_inbreeding"],
            json!({"model": "beta", "mean": 0.1, "sd": 0.05})
        );
        assert!(parse(&with("model = \"beta\", mean = 0.3, sd = 0.0")).is_ok());
        let negative_zero = parse(&with("model = \"beta\", mean = 0.3, sd = -0.0")).unwrap();
        let published =
            &negative_zero.effective_json()["populations"][0]["individual_inbreeding"]["sd"];
        assert!(
            published.as_f64().is_some_and(f64::is_sign_positive),
            "sd = -0.0 se publica como 0.0, no {published}"
        );
        assert!(parse(&with("model = \"beta\", mean = 0.5, sd = 0.4999")).is_ok());
        let id = &population.id;
        let triploid = with("model = \"beta\", mean = 0.3, sd = 0.1")
            .replace("[reference]", "ploidy = 3\n[reference]");
        for (text, expected) in [
            (
                with("model = \"beta\", mean = 0.0, sd = 0.1"),
                "0 < mean < 1",
            ),
            (
                with("model = \"beta\", mean = 1.0, sd = 0.1"),
                "0 < mean < 1",
            ),
            (
                with("model = \"beta\", mean = -0.2, sd = 0.1"),
                "0 < mean < 1",
            ),
            (
                with("model = \"beta\", mean = nan, sd = 0.1"),
                "0 < mean < 1",
            ),
            (with("model = \"beta\", mean = 0.3, sd = -0.1"), "sd ≥ 0"),
            (with("model = \"beta\", mean = 0.3, sd = inf"), "sd ≥ 0"),
            (with("model = \"beta\", mean = 0.3, sd = nan"), "sd ≥ 0"),
            (
                with("model = \"beta\", mean = 0.5, sd = 0.5"),
                "sd² < mean × (1 − mean)",
            ),
            (
                with("model = \"beta\", mean = 0.2, sd = 0.45"),
                "sd² < mean × (1 − mean)",
            ),
            (
                with("model = \"beta\", mean = 0.3, sd = 0.1, min = 0.0"),
                "con el modelo «beta» no admite la clave `min`",
            ),
            (
                with("model = \"beta\", mean = 0.3, sd = 0.1, max = 0.5"),
                "con el modelo «beta» no admite la clave `max`",
            ),
            (
                with("model = \"uniform\", min = 0.0, max = 0.5, mean = 0.3"),
                "con el modelo «uniform» no admite la clave `mean`",
            ),
            (
                with("model = \"uniform\", min = 0.0, max = 0.5, sd = 0.3"),
                "con el modelo «uniform» no admite la clave `sd`",
            ),
            (
                with("model = \"beta\", mean = 0.3"),
                "con el modelo «beta» necesita la clave `sd`",
            ),
            (
                with("model = \"beta\", sd = 0.1"),
                "con el modelo «beta» necesita la clave `mean`",
            ),
            (
                with("model = \"uniform\", max = 0.5"),
                "con el modelo «uniform» necesita la clave `min`",
            ),
            (triploid, "solo se admite en diploides"),
        ] {
            let error = parse(&text).unwrap_err();
            assert!(
                error.contains(&format!("la población «{id}»")) && error.contains(expected),
                "{expected}: {error}"
            );
        }
    }

    /// `[structural]`: valores por omisión, la lista resuelta contra la base y
    /// los dominios (al menos 50 pb, copias solo en la duplicación y de 2 a
    /// 10, alguna clase o la lista).
    #[test]
    fn the_structural_section_is_validated() {
        let parse = |extra: &str| Scenario::parse(&format!("{MINIMAL}{extra}"), Path::new("/x"));
        let scenario = parse(
            "[structural]\nlist = \"sv.tsv\"\n[structural.deletions]\nmean = 1.5\n\
             [structural.tandem_duplications]\nmean = 0.5\nmax_length = 300\n",
        )
        .unwrap();
        let structural = scenario.structural.clone().unwrap();
        assert_eq!(structural.list, Some(PathBuf::from("/x/sv.tsv")));
        assert_eq!(
            structural.classes,
            [
                (Class::Deletion, ClassConfig::new(1.5, 50, 2000, 1)),
                (Class::TandemDuplication, ClassConfig::new(0.5, 50, 300, 2)),
            ]
        );
        assert_eq!(
            (structural.indel_length_p, structural.indel_max_length),
            (DEFAULT_LENGTH_GEOMETRIC_P, MAX_INDEL_LENGTH)
        );
        assert_eq!(scenario.input_files(), [Path::new("/x/sv.tsv")]);
        for (extra, expected) in [
            ("[structural]\n", "necesita `list`"),
            (
                "[structural.inversions]\nmean = 1\nmin_length = 49\n",
                "50 ≤ min_length",
            ),
            (
                "[structural.inversions]\nmean = 1\nmin_length = 80\nmax_length = 79\n",
                "min_length ≤ max_length",
            ),
            ("[structural.inversions]\nmean = -1\n", "mean"),
            (
                "[structural.insertions]\nmean = 1\nmin_length = 100000000000\nmax_length = 100000000000\n",
                "[structural.insertions] max_length debe ser como mucho 1000000",
            ),
            (
                "[structural.deletions]\nmean = 1\nmax_length = 1000001\n",
                "[structural.deletions] max_length debe ser como mucho",
            ),
            (
                "[structural.deletions]\nmean = 1\ncopies = 3\n",
                "solo se admite",
            ),
            (
                "[structural.tandem_duplications]\nmean = 1\ncopies = 11\n",
                "entre 2 y 10",
            ),
            (
                "[structural.tandem_duplications]\nmean = 1\ncopies = 1\n",
                "entre 2 y 10",
            ),
        ] {
            let error = parse(extra).unwrap_err();
            assert!(error.contains(expected), "{extra}: {error}");
        }
    }

    /// Un escenario con dos poblaciones de un individuo (`P1_1` y `P2_1`) y
    /// los cruces de `crosses`; `extra` va delante de las poblaciones.
    fn with_crosses(extra: &str, crosses: &str) -> Result<Scenario, String> {
        let text = format!(
            "seed = \"5eed00000000000000000000000000000000000000000000000000000000f001\"\n\
             {extra}\n[reference]\nsequences = [{{ id = \"chr1\", length = 1000 }}]\n\
             [[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\n\
             individual_ids = [\"P2_1\"]\n{crosses}"
        );
        Scenario::parse(&text, Path::new("/x"))
    }

    /// Un cruce con las claves obligatorias y `more`.
    fn cross(id: &str, design: &str, parents: &str, size: &str, more: &str) -> String {
        format!(
            "[[crosses]]\nid = \"{id}\"\ndesign = \"{design}\"\nparents = {parents}\n\
             size = {size}\n{more}\n"
        )
    }

    const RATE: &str = "recombination_rate = 1e-8";
    const AB: &str = "[\"P1_1\", \"P2_1\"]";

    /// **`[[crosses]]` válido** (V3-CRU-01 a V3-CRU-03, V3-NOM-01 y
    /// V3-NOM-03): una F1 sin planta y una F2 con `<id>_F1` delante de los
    /// numerados, con ceros a la izquierda según `size`; los dos parentales
    /// pueden ser el mismo; la tasa admite 0 y 1e-4; los parámetros
    /// efectivos los recogen, y sin cruces no hay clave.
    #[test]
    fn valid_crosses_name_their_individuals() {
        let scenario = with_crosses(
            "",
            &format!(
                "{}{}{}",
                cross("A", "f1", AB, "2", "recombination_rate = 0.0"),
                cross(
                    "RIL",
                    "f2",
                    "[\"P2_1\", \"P2_1\"]",
                    "10",
                    "recombination_rate = 1e-4"
                ),
                cross("B", "f2", AB, "1", RATE),
            ),
        )
        .unwrap();
        let names: Vec<&[String]> = scenario
            .crosses
            .iter()
            .map(|c| c.individuals.as_slice())
            .collect();
        assert_eq!(names[0], ["A_1", "A_2"]);
        assert_eq!(names[1][..3], ["RIL_F1", "RIL_01", "RIL_02"]);
        assert_eq!(names[1].last().unwrap(), "RIL_10");
        assert_eq!(names[2], ["B_F1", "B_1"]);
        assert!(!scenario.crosses[0].has_plant() && scenario.crosses[1].has_plant());
        assert_eq!(scenario.crosses[1].parents, ["P2_1", "P2_1"]);
        assert_eq!(scenario.individuals().len(), 2);
        let json = scenario.effective_json();
        assert_eq!(
            json["crosses"][1],
            json!({"id": "RIL", "design": "f2", "parents": ["P2_1", "P2_1"], "size": 10, "recombination_rate": 1e-4, "inbred_parents": false})
        );
        let plain = with_crosses("", "").unwrap();
        assert!(plain.crosses.is_empty());
        assert!(plain.effective_json().get("crosses").is_none());
    }

    /// **Los diseños de la entrega 27** (V3-CRU-02, V3-CRU-03, V3-PAR-04 y
    /// V3-NOM-01): `backcross` con `backcrosses` por omisión 1 y en sus
    /// límites, `ril` con `generation` en los suyos, `dh`, y la purificación,
    /// que pone `<id>_A` y `<id>_B` delante de `<id>_F1` y los numerados
    /// (cuestión 4), también en `f1` (sin planta); el eco de cada uno lleva
    /// lo propio de su diseño e `inbred_parents`.
    #[test]
    fn the_designs_of_delivery_27_are_read_with_their_keys() {
        let scenario = with_crosses(
            "",
            &[
                cross("B", "backcross", AB, "2", RATE),
                cross(
                    "C",
                    "backcross",
                    AB,
                    "1",
                    &format!("{RATE}\nbackcrosses = 50"),
                ),
                cross("R", "ril", AB, "3", &format!("{RATE}\ngeneration = 2")),
                cross("S", "ril", AB, "1", &format!("{RATE}\ngeneration = 50")),
                cross("D", "dh", AB, "12", RATE),
                cross(
                    "P",
                    "f2",
                    "[\"P1_1\", \"P1_1\"]",
                    "2",
                    &format!("{RATE}\ninbred_parents = true"),
                ),
                cross(
                    "Q",
                    "f1",
                    AB,
                    "1",
                    &format!("{RATE}\ninbred_parents = true"),
                ),
                cross(
                    "N",
                    "dh",
                    AB,
                    "1",
                    &format!("{RATE}\ninbred_parents = false"),
                ),
            ]
            .concat(),
        )
        .unwrap();
        let designs: Vec<Design> = scenario.crosses.iter().map(|c| c.design).collect();
        assert_eq!(
            designs,
            [
                Design::Backcross(1),
                Design::Backcross(50),
                Design::Ril(2),
                Design::Ril(50),
                Design::Dh,
                Design::F2,
                Design::F1,
                Design::Dh,
            ]
        );
        let names = |index: usize| scenario.crosses[index].individuals.clone();
        assert_eq!(names(0), ["B_F1", "B_1", "B_2"]);
        assert_eq!(names(2), ["R_F1", "R_1", "R_2", "R_3"]);
        assert_eq!(names(4)[..2], ["D_F1", "D_01"]);
        assert_eq!(names(5), ["P_A", "P_B", "P_F1", "P_1", "P_2"]);
        assert_eq!(names(6), ["Q_A", "Q_B", "Q_1"]);
        assert_eq!(names(7), ["N_F1", "N_1"]);
        assert!(scenario.crosses[5].inbred_parents && !scenario.crosses[7].inbred_parents);
        assert!(!scenario.crosses[0].inbred_parents);
        let json = scenario.effective_json();
        assert_eq!(
            json["crosses"][0],
            json!({"id": "B", "design": "backcross", "parents": ["P1_1", "P2_1"], "size": 2, "recombination_rate": 1e-8, "inbred_parents": false, "backcrosses": 1})
        );
        assert_eq!(json["crosses"][3]["generation"], 50);
        assert!(json["crosses"][3].get("backcrosses").is_none());
        assert!(json["crosses"][4].get("generation").is_none());
        assert_eq!(json["crosses"][5]["inbred_parents"], true);
    }

    /// **El mapa de recombinación de un cruce** (V3-MEI-04, V3-MEI-05 y
    /// V3-LOT-01): relativo al TOML, con el lector de la versión 2; el eco
    /// lleva el nombre, la huella y las bases rellenadas de cada secuencia;
    /// es un fichero de entrada (la huella de reanudación de un lote lo
    /// cuenta). Sus errores nombran el cruce: el fichero que no se lee, una
    /// línea mal formada, una tasa por encima del techo (por meiosis, con su
    /// propio motivo: el de msprime es de los fundadores) y, con la
    /// referencia simulada, una secuencia sin filas o una que no está.
    #[test]
    fn a_cross_recombination_map_is_read_checked_and_named() {
        let base =
            std::env::temp_dir().join(format!("gps-config-cross-map-{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        let header = "Chromosome Position(bp) Rate(cM/Mb)\n";
        std::fs::write(
            base.join("m.txt"),
            format!("{header}chr1 100 2.5\nchr1 500 0\n"),
        )
        .unwrap();
        std::fs::write(base.join("otra.txt"), format!("{header}chr9 0 1\n")).unwrap();
        std::fs::write(base.join("sin.txt"), header).unwrap();
        std::fs::write(base.join("mal.txt"), format!("{header}chr1 x 1\n")).unwrap();
        std::fs::write(base.join("alta.txt"), format!("{header}chr1 0 10001\n")).unwrap();
        let parse = |file: &str| {
            let text = format!(
                "[reference]\nsequences = [{{ id = \"chr1\", length = 1000 }}]\n[[populations]]\n\
                 id = \"P1\"\nsize = 2\n{}",
                cross(
                    "X",
                    "dh",
                    "[\"P1_1\", \"P1_2\"]",
                    "1",
                    &format!("recombination_map = \"{file}\"")
                )
            );
            Scenario::parse(&text, &base)
        };
        let scenario = parse("m.txt").unwrap();
        let Recombination::Map(map) = &scenario.crosses[0].recombination else {
            panic!("a map");
        };
        assert_eq!(map.sequences[0].starts, [0, 500]);
        assert_eq!(map.sequences[0].rates, [2.5e-8, 0.0]);
        assert_eq!(scenario.crosses[0].uniform_rate(), None);
        assert!(
            scenario
                .input_files()
                .contains(&base.join("m.txt").as_path())
        );
        let json = scenario.effective_json();
        let echo = &json["crosses"][0];
        assert!(echo["recombination_rate"].is_null());
        assert_eq!(echo["recombination_map"]["file"], "m.txt");
        assert_eq!(
            echo["recombination_map"]["blake3"],
            blake3::hash(&std::fs::read(base.join("m.txt")).unwrap())
                .to_hex()
                .as_str()
        );
        assert_eq!(
            echo["recombination_map"]["filled_bases"],
            json!([{"sequence": "chr1", "bases": 100}])
        );
        for (file, expected) in [
            (
                "nada.txt",
                "el cruce «X»: recombination_map: no se puede leer el mapa",
            ),
            (
                "mal.txt",
                "el cruce «X»: recombination_map mal.txt, línea 2: la posición «x»",
            ),
            (
                "alta.txt",
                "el cruce «X»: recombination_map alta.txt, línea 2: la tasa 10001 cM/Mb da \
                 0.00010001 por base y meiosis, fuera de [0, 1e-4] (hasta 10000 cM/Mb): más de \
                 un entrecruzamiento cada 10 kb por meiosis no tiene sentido biológico",
            ),
            (
                "otra.txt",
                "el cruce «X»: recombination_map otra.txt, línea 2: la secuencia «chr9» no está \
                 en la referencia",
            ),
            (
                "sin.txt",
                "el cruce «X»: recombination_map sin.txt: la secuencia «chr1» de la referencia no \
                 tiene filas",
            ),
        ] {
            let error = parse(file).unwrap_err();
            assert!(error.contains(expected), "{error}\nexpected: {expected}");
        }
        std::fs::remove_dir_all(&base).unwrap();
    }

    /// **Los errores de configuración de `[[crosses]]`** (V3-NOM-04,
    /// V3-CRU-02, V3-CRU-04, V3-PAR-02; V3-VAL-18), cada uno nombrando el
    /// cruce: el `id` de una población o de otro cruce, o no válido; un
    /// nombre de individuo que ya existe; `parents` sin dos elementos o con un
    /// individuo que no es de `[[populations]]` (también uno de otro cruce);
    /// `size = 0`; sin tasa ni mapa, con tasa y mapa, con tasa fuera de
    /// [0, 1e-4]; un diseño desconocido; las claves de un diseño en otro y
    /// `generation` y `backcrosses` fuera de sus límites; `coverage`, que
    /// llega en la 3.0.0; más de 100 000 individuos contando los de los
    /// cruces, también los purificados; otra ploidía.
    #[test]
    fn cross_configuration_errors_name_the_cross() {
        let fails = |extra: &str, crosses: &str, expected: &str| {
            let error = with_crosses(extra, crosses).unwrap_err();
            assert!(error.contains(expected), "{error}\nexpected: {expected}");
        };
        fails(
            "",
            &cross("P1", "f1", AB, "1", RATE),
            "el cruce «P1»: su id es el de una población",
        );
        fails(
            "",
            &format!(
                "{}{}",
                cross("X", "f1", AB, "1", RATE),
                cross("X", "f2", AB, "1", RATE)
            ),
            "el cruce «X»: su id es el de otro cruce",
        );
        fails(
            "",
            &cross(".X", "f1", AB, "1", RATE),
            "el identificador de cruce «.X» no es válido",
        );
        // Un nombre que ya tiene un individuo de `[[populations]]` o de otro
        // cruce.
        let named = |ids: &str, crosses: &str| {
            let text = format!(
                "[reference]\nsequences = [{{ id = \"chr1\", length = 1000 }}]\n\
                 [[populations]]\nid = \"P1\"\nindividual_ids = [{ids}]\n{crosses}"
            );
            Scenario::parse(&text, Path::new("/x"))
        };
        let error = named(
            "\"P1_1\", \"RIL_F1\"",
            &cross("RIL", "f2", "[\"P1_1\", \"P1_1\"]", "2", RATE),
        )
        .unwrap_err();
        assert!(
            error.contains("el cruce «RIL»: su individuo «RIL_F1» se llama como otro individuo"),
            "{error}"
        );
        let error = named(
            "\"P1_1\", \"RIL_001\"",
            &cross("RIL", "f1", "[\"P1_1\", \"P1_1\"]", "200", RATE),
        )
        .unwrap_err();
        assert!(error.contains("su individuo «RIL_001»"), "{error}");
        let error = named(
            "\"P1_1\"",
            &format!(
                "{}{}",
                cross("A", "f2", "[\"P1_1\", \"P1_1\"]", "1", RATE),
                cross("A_F1", "f1", "[\"P1_1\", \"P1_1\"]", "1", RATE)
                    .replace("id = \"A_F1\"", "id = \"A\"")
            ),
        )
        .unwrap_err();
        assert!(error.contains("su id es el de otro cruce"), "{error}");
        let error = named(
            "\"P1_1\", \"A_1\"",
            &cross("A", "f1", "[\"P1_1\", \"P1_1\"]", "1", RATE),
        )
        .unwrap_err();
        assert!(error.contains("su individuo «A_1»"), "{error}");
        for parents in ["[\"P1_1\"]", "[\"P1_1\", \"P2_1\", \"P1_1\"]", "[]"] {
            fails(
                "",
                &cross("X", "f1", parents, "1", RATE),
                "el cruce «X»: parents necesita dos individuos",
            );
        }
        fails(
            "",
            &cross("X", "f1", "[\"P1_1\", \"nadie\"]", "1", RATE),
            "el cruce «X»: el parental «nadie» no es un individuo de [[populations]]",
        );
        fails(
            "",
            &format!(
                "{}{}",
                cross("X", "f2", AB, "1", RATE),
                cross("Y", "f1", "[\"X_F1\", \"P2_1\"]", "1", RATE)
            ),
            "el cruce «Y»: el parental «X_F1» es un individuo del cruce «X»",
        );
        fails(
            "",
            &cross("X", "f1", AB, "0", RATE),
            "el cruce «X»: size debe ser al menos 1",
        );
        fails(
            "",
            &cross("X", "f1", AB, "1", ""),
            "el cruce «X»: necesita recombination_rate o recombination_map",
        );
        fails(
            "",
            &cross(
                "X",
                "f1",
                AB,
                "1",
                "recombination_rate = 1e-8\nrecombination_map = \"m.txt\"",
            ),
            "el cruce «X»: recombination_rate y recombination_map se excluyen",
        );
        for rate in ["1.0001e-4", "-1e-9", "nan", "inf"] {
            fails(
                "",
                &cross("X", "f1", AB, "1", &format!("recombination_rate = {rate}")),
                "el cruce «X»: recombination_rate debe estar en [0, 0.0001]",
            );
        }
        fails(
            "",
            &cross("X", "F2", AB, "1", RATE),
            "el cruce «X»: design admite «f1», «f2», «backcross», «ril» y «dh», no «F2»",
        );
        // Las claves propias de un diseño, en otro (V3-CRU-02), y sus
        // límites (cuestión 3).
        for (design, key, expected) in [
            (
                "f1",
                "generation = 8",
                "la clave `generation` solo vale en el diseño «ril», no en «f1»",
            ),
            (
                "dh",
                "generation = 8",
                "la clave `generation` solo vale en el diseño «ril», no en «dh»",
            ),
            (
                "backcross",
                "generation = 8",
                "la clave `generation` solo vale en el diseño «ril»",
            ),
            (
                "ril",
                "backcrosses = 1",
                "la clave `backcrosses` solo vale en el diseño «backcross», no en «ril»",
            ),
            (
                "f2",
                "backcrosses = 2",
                "la clave `backcrosses` solo vale en el diseño «backcross»",
            ),
            ("ril", "", "el diseño «ril» necesita generation"),
            (
                "ril",
                "generation = 1",
                "generation debe estar entre 2 y 50; vale 1",
            ),
            (
                "ril",
                "generation = 51",
                "generation debe estar entre 2 y 50; vale 51",
            ),
            (
                "backcross",
                "backcrosses = 0",
                "backcrosses debe estar entre 1 y 50; vale 0",
            ),
            (
                "backcross",
                "backcrosses = 51",
                "backcrosses debe estar entre 1 y 50; vale 51",
            ),
            (
                "f2",
                "coverage = 1.0",
                "la clave `coverage` todavía no se admite: llega en la versión 3.0.0",
            ),
        ] {
            let more = format!("{RATE}\n{key}");
            let expected = format!("el cruce «X»: {expected}");
            let error = with_crosses("", &cross("X", design, AB, "1", &more)).unwrap_err();
            assert!(error.contains(&expected), "{error}\nexpected: {expected}");
        }
        fails(
            "",
            &cross("X", "ril", AB, "1", &format!("{RATE}\ngeneration = -1")),
            "configuración inválida",
        );
        fails(
            "",
            &cross("X", "dh", AB, "1", &format!("{RATE}\ninbred_parents = 1")),
            "configuración inválida",
        );
        // El tope de individuos cuenta los de los cruces: 2 + 99 997 + la F1
        // caben; uno más, no. Con purificación, `<id>_A` y `<id>_B` cuentan.
        assert!(with_crosses("", &cross("X", "f2", AB, "99997", RATE)).is_ok());
        fails(
            "",
            &cross("X", "f2", AB, "99998", RATE),
            "el cruce «X»: el escenario no puede tener más de 100000 individuos, contando los \
             de los cruces",
        );
        let purified = format!("{RATE}\ninbred_parents = true");
        assert!(with_crosses("", &cross("X", "f2", AB, "99995", &purified)).is_ok());
        fails(
            "",
            &cross("X", "f2", AB, "99996", &purified),
            "el cruce «X»: el escenario no puede tener más de 100000 individuos",
        );
        // Un parental purificado que se llama como otro individuo.
        let error = named(
            "\"P1_1\", \"Z_B\"",
            &cross("Z", "dh", "[\"P1_1\", \"P1_1\"]", "1", &purified),
        )
        .unwrap_err();
        assert!(
            error.contains("el cruce «Z»: su individuo «Z_B» se llama como otro individuo"),
            "{error}"
        );
        fails(
            "",
            &format!(
                "{}{}",
                cross("X", "f1", AB, "50000", RATE),
                cross("Y", "f1", AB, "49999", RATE)
            ),
            "el cruce «Y»: el escenario no puede tener más de 100000",
        );
        fails(
            "ploidy = 3",
            &cross("X", "f1", AB, "1", RATE),
            "el cruce «X»: [[crosses]] solo cruza diploides y exige ploidy = 2; vale ploidy = 3",
        );
        fails(
            "ploidy = 1",
            &cross("X", "f1", AB, "1", RATE),
            "exige ploidy = 2; vale ploidy = 1",
        );
        // Una clave desconocida, como en todo el programa.
        fails(
            "",
            &cross("X", "f1", AB, "1", "recombination_rate = 1e-8\nfoo = 1"),
            "unknown field `foo`",
        );
    }

    /// **Lo que `[[crosses]]` rechaza hasta la entrega que lo trae**
    /// (V3-CRU-05; V3-VAL-18), con la versión en que llega: el salto de
    /// índice y la contaminación (al azar o con donante indicado). Sin
    /// cruces, cada uno se admite. Desde la entrega 28 se admiten también con
    /// ellos `[microsatellites]`, el tartamudeo, `[structural]` y
    /// `structural_rate` de `[founders]`: muere si alguno se vuelve a
    /// rechazar.
    #[test]
    fn crosses_reject_what_arrives_later() {
        let reads = "[reads]\ncoverage = 1.0\n";
        let text = |section: &str, crosses: &str| {
            format!(
                "seed = \"5eed00000000000000000000000000000000000000000000000000000000f001\"\n\
                 [reference]\nsequences = [{{ id = \"chr1\", length = 1000 }}]\n\
                 [[populations]]\nid = \"P1\"\nsize = 2\n[[populations]]\nid = \"P2\"\n\
                 size = 2\n{section}{crosses}"
            )
        };
        let cases = [
            (
                format!("{reads}[reads.index_hopping]\nrate = 0.01\n"),
                "[reads.index_hopping] todavía no se admite con [[crosses]]: llega en la \
                 versión 3.0.0",
            ),
            (
                format!("{reads}[reads.contamination]\nmin = 0.0\nmax = 0.1\n"),
                "[reads.contamination] todavía no se admite con [[crosses]]: llega en la \
                 versión 3.0.0",
            ),
            (
                format!(
                    "{reads}[reads.contamination]\n[[reads.contamination.donors]]\nreceptor = \
                     \"P1_1\"\ndonor = \"P2_1\"\nfraction = 0.1\n"
                ),
                "[reads.contamination] todavía no se admite con [[crosses]]",
            ),
        ];
        for (section, expected) in cases {
            Scenario::parse(&text(&section, ""), Path::new("/x"))
                .unwrap_or_else(|e| panic!("{section}: {e}"));
            let crossed = text(&section, &cross("X", "f1", AB, "1", RATE));
            let error = Scenario::parse(&crossed, Path::new("/x")).unwrap_err();
            assert!(error.contains(expected), "{error}\nexpected: {expected}");
        }
        let admitted = format!(
            "[microsatellites]\nmean_steps = 1.0\n[structural]\n[structural.deletions]\nmean = \
             0.3\nmin_length = 50\nmax_length = 200\n{reads}[reads.stutter]\nstep_weights = [0.05, \
             0.15, 0.6, 0.2]\n"
        );
        let crossed = text(&admitted, &cross("X", "f1", AB, "1", RATE));
        let scenario = Scenario::parse(&crossed, Path::new("/x")).unwrap();
        assert!(scenario.microsatellites.is_some() && scenario.structural.is_some());
        assert!(scenario.reads.is_some_and(|reads| reads.stutter.is_some()));
        assert_eq!(scenario.crosses.len(), 1);
        let founders = |rate: &str| {
            format!(
                "seed = \"5eed00000000000000000000000000000000000000000000000000000000f001\"\n\
                 [reference]\nsequences = [{{ id = \"chr1\", length = 1000 }}]\n[founders]\n\
                 model = \"m.yaml\"\nsnp_rate = 1e-8\nrecombination_rate = 1e-8\n{rate}\n\
                 [[populations]]\nid = \"P1\"\nsize = 2\n{}",
                cross("X", "f1", "[\"P1_1\", \"P1_2\"]", "1", RATE)
            )
        };
        // El modelo se lee como texto al validar: basta un fichero que exista.
        let base = std::env::temp_dir().join(format!("gps-config-crosses-{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        std::fs::write(base.join("m.yaml"), "time_units: generations\n").unwrap();
        let scenario = Scenario::parse(&founders("structural_rate = 1e-9"), &base).unwrap();
        std::fs::remove_dir_all(&base).unwrap();
        assert_eq!(scenario.crosses.len(), 1);
        assert!(scenario.founders.is_some_and(|f| f.structural_rate > 0.0));
    }
}
