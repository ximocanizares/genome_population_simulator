//! **Los fundadores generados con msprime** (versión 2, entregas 19 y 20): de
//! `[founders]` a loci fijados de la matriz.
//!
//! 1. La petición al ayudante ([`crate::helper`]): el modelo demes ya
//!    rellenado, la ploidía, los demes muestreados (uno por población, en
//!    el orden de las poblaciones) y sus individuos, las tasas y,
//!    por secuencia de la referencia, su longitud, sus semillas de msprime
//!    (V2-AYU-04, V2-LOT-02) y, con un mapa de recombinación, sus tramos ya
//!    convertidos (V2-REC-02); con `[output] trees`, la ruta de su `.trees`
//!    (V2-SAL-02). El mapa se comprueba antes contra la referencia, y se
//!    avisa en `stderr` de las bases que se rellenaron al principio de cada
//!    secuencia (V2-REC-03). Con autofecundación (entrega 21), la
//!    recombinación, uniforme o de cada tramo del mapa, llega multiplicada
//!    por 1 − F (V2-AUT-01, V2-REC-04): el ayudante no sabe de
//!    autofecundación.
//! 2. El ayudante se lanza en un directorio de trabajo propio, dentro del
//!    temporal del escenario, que se borra al acabar (V2-AYU-03); lo que
//!    escribe en `stderr` se reenvía al de gps como avisos de gps, con el
//!    prefijo `gps: aviso: ` (V2-AYU-05).
//! 3. Su binario se lee **secuencia a secuencia** (V2-ESC-04). En cada sitio,
//!    por este orden, se descarta entero (V2-MUT-03), y se cuenta por el
//!    primer motivo que cumpla: más de tres alelos derivados; una base de
//!    referencia que no es A, C, G ni T; o una base compartida con algo
//!    suministrado (V2-MUT-05: lo suministrado manda y se queda tal cual). Los
//!    demás reciben sus bases (V2-MUT-02): la de referencia es la ancestral, y
//!    cada alelo derivado, en el orden de msprime, una base distinta de la de
//!    referencia y de las ya puestas en el sitio, sorteada con el perfil de
//!    sustituciones de `[snvs]` condicionado a esas exclusiones. El sorteo usa
//!    un flujo propio por secuencia ([`BASES_SCOPE`]) y se hace **antes** de
//!    mirar lo suministrado, de modo que añadir un sitio suministrado no
//!    cambia las bases de los demás sitios de los fundadores.
//! 4. Con autofecundación, el retoque (V2-AUT-02): cada individuo sortea
//!    una vez T, las generaciones de autofecundación desde su último cruce
//!    ([`selfing_generations`]), y en cada secuencia su segunda copia pasa a
//!    ser igual a la primera, en la secuencia entera, con probabilidad
//!    1 − (½)ᵀ ([`equalized_individuals`]). Se aplica al leer las copias
//!    portadoras de cada alelo, antes de juntar nada con lo suministrado:
//!    la verdad, el VCF, los haplotipos y las lecturas lo ven; el `.trees`,
//!    no (V2-SAL-02). Un alelo que solo llevaban segundas copias igualadas
//!    se queda sin copias y no se escribe, como los de V2-MUT-04; un sitio
//!    sin ningún alelo llevado tampoco. Se cuentan en `scenario.json`.
//! 5. Cada alelo derivado entra, con sus copias portadoras, en un
//!    [`FixedBuilder`], el mismo camino que los genotipos faseados de la
//!    forma 2 (V2-MUT-06): la verdad, el VCF y los haplotipos salen con las
//!    reglas de la versión 1. Su origen se nombra por la secuencia y la
//!    posición, no por un fichero y una línea.
//!
//! 6. **Microsatélites ligados** (entrega 23, sección 8.2). Cada tracto
//!    detectado, con su base de anclaje, va en la máscara de la petición:
//!    ahí la tasa de SNP, *indels* y estructurales es 0 (V2-SSR-03). Los
//!    tractos que no toca lo suministrado ([`crate::microsatellite::touched_by`])
//!    se agrupan por repeticiones del antepasado (las de su tirada pura más
//!    larga en la referencia) y máximo (las que la llevan a `max_units` con
//!    el tracto entero), y cada grupo es una llamada de msprime con el
//!    modelo de un paso y su propia semilla (V2-SSR-02, V2-ESC-05,
//!    V2-LOT-02); la tasa de cada tracto es `microsatellite_rate` por las
//!    repeticiones del tracto entero. Con las repeticiones de cada copia
//!    (retocadas por la autofecundación, como los demás alelos), cada
//!    tracto se construye directamente: su tirada gana o pierde unidades
//!    como en el deslizamiento de la versión 1, y sus alelos van a
//!    [`crate::microsatellite::classify`] como un locus fijado
//!    ([`Inherited`]), sin pasar por la forma 2 (V2-SSR-04). Los que toca lo
//!    suministrado siguen las reglas de la versión 1, sin deslizamiento.
//!
//! Nada de lo generado hace abortar (V2-MUT-06): con alelos de un solo
//! nucleótido, a lo sumo tres por sitio y una sola base por sitio, la reunión
//! de loci no puede rechazar nada (cada copia lleva un alelo por sitio y los
//! sitios no se solapan entre sí).

use std::fs;
use std::io::Write;
use std::path::Path;

use serde_json::{Value, json};

use crate::config::{Founders, MicrosatelliteConfig, Recombination, RecombinationMap, Scenario};
use crate::detection::Tract;
use crate::helper::{
    DemeSample, FounderSite, FoundersReader, HelperRequest, Interpreter, MicrosatelliteCall,
    RateSegments, SequenceRequest, SiteGenotypes, TractValues, microsatellite_stage, msprime_seed,
    msprime_seeds, run_helper,
};
use crate::matrix::{
    DEFAULT_INSERTION_FRACTION, DEFAULT_LENGTH_GEOMETRIC_P, MAX_INDEL_LENGTH, Matrix,
    SubstitutionProfile, substitution_weights,
};
use crate::microsatellite::{Inherited, stepped};
use crate::reference::Reference;
use crate::rng::{RootSeed, WordSource, categorical, open_unit};
use crate::structural::{Shared, Structural};
use crate::stutter::longest_run;
use crate::supplied::FixedBuilder;

pub mod conversion;

use conversion::{CONVERSION_SCOPE, Conversion, Counts, Drawn, Pending};

/// El directorio de la salida con la genealogía de cada secuencia
/// (V2-SAL-02).
pub const TREES_DIR: &str = "trees";
/// El directorio de trabajo del ayudante, dentro del temporal del escenario;
/// se borra al terminar.
const WORK_DIR: &str = ".founders";
/// Ámbito del sorteo de las bases de los alelos derivados (V2-LOT-02), con
/// el identificador de la secuencia como componente.
pub const BASES_SCOPE: &str = "founders_bases";
/// Ámbito del sorteo de T, las generaciones de autofecundación de un
/// individuo (V2-AUT-02, V2-LOT-02), con el identificador del individuo
/// como componente: no depende de las secuencias ni de los demás
/// individuos.
pub const SELFING_GENERATIONS_SCOPE: &str = "founders_selfing_generations";
/// Ámbito del sorteo del retoque de la autofecundación (V2-AUT-02,
/// V2-LOT-02), con el identificador de la secuencia como componente: una
/// palabra por individuo, en su orden, de modo que el retoque de una
/// secuencia no cambia al añadir otra.
pub const SELFING_EQUALIZE_SCOPE: &str = "founders_selfing_equalize";
/// Cómo se nombra la fuente de los fundadores en los mensajes.
pub const SOURCE: &str = "los fundadores";
/// Más alelos derivados que bases distintas de la de referencia.
const MAX_DERIVED: u32 = 3;

/// Los sitios de msprime descartados, por motivo (V2-MUT-03).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Discarded {
    /// Más de tres alelos derivados.
    pub more_than_three_alleles: u64,
    /// La base de referencia no es A, C, G ni T.
    pub reference_not_acgt: u64,
    /// Comparte al menos una base con algo suministrado (V2-MUT-05).
    pub supplied: u64,
}

impl Discarded {
    fn add(&mut self, other: Self) {
        self.more_than_three_alleles += other.more_than_three_alleles;
        self.reference_not_acgt += other.reference_not_acgt;
        self.supplied += other.supplied;
    }

    fn json(self) -> Value {
        json!({
            "more_than_three_alleles": self.more_than_three_alleles,
            "reference_not_acgt": self.reference_not_acgt,
            "supplied": self.supplied,
        })
    }
}

/// Lo que dejan los fundadores: sus loci fijados, la retención del escritor
/// de la verdad por secuencia (la del último *indel*, si hay), sus
/// estructurales, cada uno con sus copias portadoras (V2-CON-04), y el bloque
/// `founders` de `scenario.json` (V2-SAL-01).
pub struct LoadedFounders {
    pub matrix: Matrix,
    /// La retención del escritor de la verdad por secuencia
    /// ([`crate::vcf::TruthWriter::hold_unnormalized`]): **ninguna**
    /// (entrega 22, V2-ESC-04). La de lo suministrado por copia (formas 2 y
    /// 3) no escribe nada de la secuencia hasta pasar su último cambio que
    /// altera la longitud, porque esos cambios pueden venir sin normalizar y
    /// combinarse más a la izquierda que cualquier cálculo previo (caso
    /// límite 105 y el caso 10800 de la búsqueda del escritor). Los
    /// fundadores vienen normalizados, uno por copia y locus tras la
    /// reunión, como lo generado: les basta el suelo de cada locus, que ya
    /// empieza donde puede empezar su registro, y un locus que se desplaza
    /// retiene solo las bases que se desplaza. Con una retención hasta el
    /// último locus desplazado, en el tomate de 10 Mb (un sitio cada 25 pb)
    /// se retenía casi toda la secuencia (9,9 GB). Lo sostienen la búsqueda
    /// adversarial `founders_need_no_hold_in_a_search` de `vcf.rs` y, si
    /// alguna vez no bastara, el escritor se detiene con un defecto interno
    /// en vez de escribir un registro que pise otro.
    pub held: Vec<Option<usize>>,
    pub structurals: Vec<Shared>,
    /// Los alelos que hereda cada tracto detectado, en su orden (V2-SSR-04):
    /// [`Inherited::No`] los que toca lo suministrado.
    pub inherited: Vec<Inherited>,
    pub report: Value,
}

/// Lo que los fundadores hacen con los tractos detectados (entrega 23).
struct TractPlan {
    /// Por secuencia, los tramos sin SNP, *indels* ni estructurales: cada
    /// tracto con su base de anclaje, juntos los que se tocan (V2-SSR-03).
    masked: Vec<Vec<(u64, u64)>>,
    /// Por secuencia, las llamadas de microsatélites, en orden de grupo.
    calls: Vec<Vec<MicrosatelliteCall>>,
    /// Por secuencia, el tracto (su índice) de cada tracto de las llamadas,
    /// en su orden.
    order: Vec<Vec<usize>>,
    /// Por tracto que muta, dónde empieza su tirada pura más larga dentro
    /// del tracto y sus repeticiones en la referencia.
    runs: Vec<Option<(usize, u32)>>,
    /// Por tracto: [`Inherited::No`] los que toca lo suministrado; los
    /// demás se rellenan al leer el binario.
    inherited: Vec<Inherited>,
    /// Cuántos toca lo suministrado.
    touched: u64,
}

impl TractPlan {
    /// El plan de `tracts` (en orden de secuencia y posición) con
    /// `[microsatellites]` `config` y la tasa `rate`; `touched`, los que toca
    /// lo suministrado. Sin `config` no hay tractos.
    fn new(
        config: Option<(&MicrosatelliteConfig, f64)>,
        reference: &Reference,
        tracts: &[Tract],
        touched: &[bool],
        seed: RootSeed,
    ) -> Self {
        let sequences = reference.sequences.len();
        let mut plan = Self {
            masked: vec![Vec::new(); sequences],
            calls: vec![Vec::new(); sequences],
            order: vec![Vec::new(); sequences],
            runs: vec![None; tracts.len()],
            inherited: vec![Inherited::No; tracts.len()],
            touched: 0,
        };
        let Some((config, rate)) = config else {
            debug_assert!(tracts.is_empty());
            return plan;
        };
        let max_units = config.criteria.max_units;
        let mut groups: Vec<std::collections::BTreeMap<(u32, u32), Vec<usize>>> =
            vec![std::collections::BTreeMap::new(); sequences];
        for (index, tract) in tracts.iter().enumerate() {
            plan.masked[tract.seq].push((tract.start as u64 - 1, tract.end as u64));
            if touched[index] {
                plan.touched += 1;
                continue;
            }
            let bases = &reference.sequences[tract.seq].bases[tract.start..tract.end];
            let (run_start, run_units) = longest_run(bases, &tract.motif)
                .expect("a detected tract starts with two copies of its motif");
            let period = tract.motif.len();
            // Lo que puede crecer la tirada sin que el tracto entero pase de
            // `max_units` (la misma cota que el deslizamiento de la versión
            // 1); la detección ya lo deja en `max_units` o menos.
            let room = (max_units * period).saturating_sub(tract.len()) / period;
            let ancestral = u32::try_from(run_units).expect("a run fits in u32");
            let maximum = u32::try_from(run_units + room).expect("max_units fits in u32");
            // Un tracto detectado empieza con dos copias de su motivo: su
            // tirada tiene al menos 2 y msprime recibe siempre dos estados o
            // más.
            debug_assert!(maximum >= 2);
            plan.runs[index] = Some((run_start, ancestral));
            groups[tract.seq]
                .entry((ancestral, maximum))
                .or_default()
                .push(index);
        }
        for (seq, groups) in groups.into_iter().enumerate() {
            let id = &reference.sequences[seq].id;
            for ((ancestral, maximum), mut members) in groups {
                members.sort_by_key(|index| tracts[*index].start);
                plan.calls[seq].push(MicrosatelliteCall {
                    seed: msprime_seed(seed, id, &microsatellite_stage(ancestral, maximum)),
                    ancestral,
                    maximum,
                    tracts: members
                        .iter()
                        .map(|index| {
                            let tract = &tracts[*index];
                            (tract.start as u64, rate * tract.units())
                        })
                        .collect(),
                });
                plan.order[seq].extend(members);
            }
            let masked = &mut plan.masked[seq];
            masked.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(masked.len());
            for &(start, end) in masked.iter() {
                match merged.last_mut() {
                    Some(last) if start <= last.1 => last.1 = last.1.max(end),
                    _ => merged.push((start, end)),
                }
            }
            *masked = merged;
        }
        plan
    }
}

/// Los alelos de un tracto de bases `bases` (el de la referencia) cuya
/// tirada pura más larga empieza en `run_start` y tiene `ancestral`
/// repeticiones, con `per_copy` las repeticiones de esa tirada en cada copia
/// (V2-SSR-02, V2-SSR-04): la tirada gana o pierde unidades al principio,
/// como en el deslizamiento de la versión 1 (F1-SSR-03), y el resto del
/// tracto no cambia. El alelo 0 es el de la referencia; los demás, en orden
/// de longitud. Con más de 256 alelos distintos, [`Inherited::Retired`].
fn tract_alleles(
    bases: &[u8],
    period: usize,
    run_start: usize,
    ancestral: u32,
    per_copy: &[u32],
) -> Inherited {
    let mut values: Vec<u32> = per_copy
        .iter()
        .copied()
        .filter(|value| *value != ancestral)
        .collect();
    values.sort_unstable();
    values.dedup();
    if values.len() + 1 > 256 {
        return Inherited::Retired;
    }
    let mut alleles = Vec::with_capacity(values.len() + 1);
    alleles.push(bases.to_vec());
    for value in &values {
        let delta = i64::from(*value) - i64::from(ancestral);
        alleles.push(stepped(bases, period, run_start, delta));
    }
    let copies = per_copy
        .iter()
        .map(|value| match values.binary_search(value) {
            Ok(position) => u8::try_from(position + 1).expect("at most 255 alternates"),
            Err(_) => 0,
        })
        .collect();
    Inherited::Alleles(alleles, copies)
}

/// Genera los fundadores de `scenario` (que lleva `[founders]`) y los
/// convierte en loci fijados y estructurales. `supplied` es la matriz de lo
/// suministrado, que manda; `listed`, los estructurales de la lista de
/// `[structural]`, que también mandan (V2-CON-07); `tracts`, los tractos
/// detectados, y `touched`, cuáles toca lo suministrado (entrega 23); `dir`,
/// el directorio temporal del escenario.
#[allow(clippy::too_many_arguments)]
pub fn load(
    scenario: &Scenario,
    founders: &Founders,
    reference: &Reference,
    supplied: &Matrix,
    listed: &[Structural],
    tracts: &[Tract],
    touched: &[bool],
    seed: RootSeed,
    dir: &Path,
) -> Result<LoadedFounders, String> {
    let individuals: Vec<String> = scenario
        .individuals()
        .into_iter()
        .map(|(id, _)| id)
        .collect();
    let ploidy = usize::from(scenario.ploidy);
    // Un deme muestreado por población, en el orden de `scenario.populations`,
    // que es el de `scenario.individuals()` (V2-FUN-03). msprime crea los
    // individuos en el orden de los `SampleSet` y el ayudante escribe las
    // copias en el orden de los individuos, así que el individuo `i` de gps
    // es el individuo `i` de msprime (lo comprueba el juez de identidad, que
    // lee el deme de cada individuo del `.trees`).
    let samples: Vec<DemeSample> = scenario
        .populations
        .iter()
        .map(|population| DemeSample {
            deme: population.id.clone(),
            individuals: population.individuals.len() as u64,
        })
        .collect();
    debug_assert_eq!(
        samples.iter().map(|s| s.individuals).sum::<u64>(),
        individuals.len() as u64
    );
    let (recombination_rate, map) = match &founders.recombination {
        Recombination::Uniform(rate) => (Some(*rate), None),
        Recombination::Map(map) => (None, Some(map)),
    };
    if let Some(map) = map {
        // Con la referencia simulada ya se comprobó al leer la
        // configuración; con un FASTA, este es el primer momento en que se
        // conocen sus secuencias (V2-REC-02).
        map.check_reference(
            reference
                .sequences
                .iter()
                .map(|sequence| (sequence.id.as_str(), sequence.bases.len() as u64)),
        )?;
        warn_filled(map);
    }
    let factor = founders.recombination_factor();
    // El retoque (V2-AUT-02), sorteado antes de lanzar el ayudante: T por
    // individuo y, por secuencia, qué individuos igualan su segunda copia.
    let selfing = founders.selfing.map(|rate| {
        let generations: Vec<u64> = individuals
            .iter()
            .map(|id| selfing_generations(seed, rate, id))
            .collect();
        let equalized: Vec<Vec<bool>> = reference
            .sequences
            .iter()
            .map(|sequence| equalized_individuals(seed, &sequence.id, &generations))
            .collect();
        (rate, generations, equalized)
    });
    let copies = individuals.len() * ploidy;
    let microsatellites = scenario
        .microsatellites
        .as_ref()
        .zip(founders.microsatellite_rate);
    let mut plan = TractPlan::new(microsatellites, reference, tracts, touched, seed);
    let trees = scenario.trees.then(|| dir.join(TREES_DIR));
    if let Some(trees) = &trees {
        fs::create_dir(trees).map_err(|e| format!("no se puede crear {}: {e}", trees.display()))?;
    }
    let request = HelperRequest {
        model: founders.model.clone(),
        ploidy: scenario.ploidy,
        samples,
        // La tasa total (V2-MUT-01, V2-CON-01).
        mutation_rate: founders.total_rate(),
        recombination_rate: recombination_rate.map(|rate| rate * factor),
        expansion_bias: microsatellites.map(|(config, _)| config.slippage.expansion_bias),
        sequences: reference
            .sequences
            .iter()
            .enumerate()
            .map(|(seq, sequence)| SequenceRequest {
                id: sequence.id.clone(),
                length: sequence.bases.len() as u64,
                seeds: msprime_seeds(seed, &sequence.id),
                trees: trees
                    .as_ref()
                    .map(|trees| trees.join(format!("{}.trees", sequence.id))),
                recombination_map: map.map(|map| {
                    let segments = map
                        .sequence(&sequence.id)
                        .expect("check_reference: every sequence has rows");
                    RateSegments {
                        positions: segments.starts.clone(),
                        rates: segments.rates.iter().map(|rate| rate * factor).collect(),
                    }
                }),
                masked: std::mem::take(&mut plan.masked[seq]),
                microsatellites: std::mem::take(&mut plan.calls[seq]),
            })
            .collect(),
    };
    let (interpreter, runner) = match &founders.python {
        Some(python) => (Interpreter::Python(python.clone()), "python"),
        None => (Interpreter::uv()?, "uv"),
    };
    let work = dir.join(WORK_DIR);
    fs::create_dir(&work).map_err(|e| format!("no se puede crear {}: {e}", work.display()))?;
    let run = run_helper(&request, &interpreter, &work)?;
    // Los avisos del ayudante (versiones distintas, avisos de msprime o
    // demes), con la forma de los avisos de gps, para que `gps batch` los
    // reenvíe con el id del escenario. Sin pánico si `stderr` está cerrado.
    let _ = std::io::stderr().write_all(helper_warnings(&run.stderr).as_bytes());
    let profile = scenario
        .snvs
        .generated
        .as_ref()
        .map_or(SubstitutionProfile::Uniform, |generated| {
            generated.substitution
        });
    // La forma de los *indels* convertidos es la de `[snvs]` (V2-CON-01), con
    // sus valores por omisión si no se escribe.
    let generated = scenario.snvs.generated.as_ref();
    let conversion = Conversion::new(
        (
            founders.snp_rate,
            founders.indel_rate,
            founders.structural_rate,
        ),
        (
            generated.map_or(DEFAULT_INSERTION_FRACTION, |g| g.insertion_fraction),
            generated.map_or(DEFAULT_LENGTH_GEOMETRIC_P, |g| g.length_geometric_p),
            generated.map_or(MAX_INDEL_LENGTH, |g| g.max_indel_length),
        ),
        founders.structural,
        reference,
    );
    let mut structurals = Vec::new();
    let mut converted_total = Counts::default();
    let sources = [SOURCE.to_owned()];
    let mut builder =
        FixedBuilder::new(reference, &individuals, ploidy, &sources, &[], true, false);
    let occupied = Occupied::new(supplied, reference.sequences.len());
    let mut reader = FoundersReader::open(&run.output, &request)?;
    let versions = reader.versions().clone();
    let mut sequences = Vec::with_capacity(reference.sequences.len());
    let mut total = Discarded::default();
    let (mut msprime_sites, mut uncarried, mut kept_sites) = (0_u64, 0_u64, 0_u64);
    let mut deletion_lost = 0_u64;
    let mut lost_total = Lost::default();
    debug_assert_eq!(copies as u64, request.copies());
    let mut repeats_total = RepeatCounts::default();
    while let Some(mut sequence) = reader.next_sequence()? {
        let seq = sequence.index;
        let bases = &reference.sequences[seq].bases;
        let id = &reference.sequences[seq].id;
        let mut rng = seed.stream(BASES_SCOPE, &[id]);
        let mut discarded = Discarded::default();
        let mut kept = 0_u64;
        let mut lost = Lost::default();
        // Los individuos que igualan su segunda copia en esta secuencia;
        // `None` si no hay ninguno.
        let equalized = selfing
            .as_ref()
            .map(|(_, _, equalized)| equalized[seq].as_slice())
            .filter(|row| row.contains(&true));
        let mut words = conversion
            .as_ref()
            .map(|_| seed.stream(CONVERSION_SCOPE, &[id]));
        let mut pending: Vec<Pending> = Vec::new();
        // La máscara de la secuencia (V2-SSR-03): ningún sitio cae en ella, y
        // una deleción pequeña no llega a su tramo siguiente (V2-CON-03).
        let masked = &request.sequences[seq].masked;
        let mut next_masked = 0;
        // Los sitios se consumen: el genotipo empaquetado de cada uno se
        // libera en cuanto da sus portadoras, en vez de seguir vivo junto a
        // ellas hasta el final de la secuencia (entrega 24: en el tomate de
        // 10 Mb, unos 1250 bytes por sitio y 340 000 sitios).
        for site in std::mem::take(&mut sequence.sites) {
            let pos = usize::try_from(site.position - 1).expect("checked against the length");
            while masked.get(next_masked).is_some_and(|m| m.1 <= pos as u64) {
                next_masked += 1;
            }
            let limit = match masked.get(next_masked) {
                Some(&(start, _)) if start <= pos as u64 => {
                    return Err(format!(
                        "defecto interno: msprime puso un sitio en la base {} de «{id}», dentro \
                         de un microsatélite o de su base de anclaje",
                        pos + 1
                    ));
                }
                Some(&(start, _)) => start as usize,
                None => usize::MAX,
            };
            let reference_base = bases[pos];
            // La clase y la forma de cada alelo (V2-CON-01): una palabra por
            // alelo derivado, gaste o no el sitio.
            let drawn: Vec<Drawn> = match (&conversion, &mut words) {
                (Some(conversion), Some(words)) => {
                    conversion.draw_site(seed, id, bases, pos, limit, site.derived, words)
                }
                _ => vec![
                    Drawn {
                        form: conversion::Form::Snp,
                        reverted: None,
                    };
                    site.derived as usize
                ],
            };
            // Más alelos de tipo SNP que bases (V2-MUT-03): con conversión,
            // los *indels* y estructurales no cuentan.
            if drawn.iter().filter(|d| d.is_snp()).count() > MAX_DERIVED as usize {
                discarded.more_than_three_alleles += 1;
                continue;
            }
            if !matches!(reference_base, b'A' | b'C' | b'G' | b'T') {
                discarded.reference_not_acgt += 1;
                continue;
            }
            let alternates = derived_bases(
                &mut rng,
                profile,
                reference_base,
                site.derived.min(MAX_DERIVED),
            );
            // Lo suministrado manda (V2-MUT-05), contando el ancla y lo que
            // borra un *indel* y la huella entera de un estructural.
            let end = drawn
                .iter()
                .map(|d| d.extent_end(pos))
                .max()
                .unwrap_or(pos + 1);
            if occupied.overlaps(seq, pos, end) {
                discarded.supplied += 1;
                continue;
            }
            let mut site_carriers = carriers(&site, copies);
            if let Some(equalized) = equalized {
                for list in &mut site_carriers {
                    *list = retouched(list, equalized);
                }
            }
            let carried = site_carriers.iter().filter(|c| !c.is_empty()).count();
            lost.alleles += (site_carriers.len() - carried) as u64;
            if carried == 0 {
                lost.sites += 1;
                continue;
            }
            kept += 1;
            // Sin conversión, cada sitio se reúne en cuanto se lee
            // ([`conversion::snp_alleles`]): la resolución no cambiaría nada.
            if conversion.is_none() {
                for allele in
                    conversion::snp_alleles(seq, pos, reference_base, &alternates, site_carriers)
                {
                    builder.push(allele);
                }
                continue;
            }
            pending.push(Pending {
                pos,
                reference_base,
                bases: alternates,
                alleles: drawn.into_iter().zip(site_carriers).collect(),
            });
        }
        // La conversión de la secuencia (V2-CON-02 a V2-CON-07): la deleción
        // manda, los estructurales que tocan a otro de su copia y los tramos
        // de más de 255 alternativos se quedan como SNP. Sin conversión,
        // `pending` llega vacío: cada sitio se reunió al leerlo.
        let resolved = conversion::resolve(seq, bases, pending, listed);
        kept -= resolved.discarded_sites + resolved.deletion_lost;
        discarded.more_than_three_alleles += resolved.discarded_sites;
        deletion_lost += resolved.deletion_lost;
        for allele in resolved.small {
            builder.push(allele);
        }
        structurals.extend(resolved.structurals);
        converted_total.add(resolved.counts);
        msprime_sites += sequence.msprime_sites;
        uncarried += sequence.uncarried_alleles;
        kept_sites += kept;
        total.add(discarded);
        // Los microsatélites de la secuencia (V2-SSR-04): cada tracto de las
        // llamadas, con las repeticiones de cada copia retocadas como los
        // demás alelos.
        let calls = &request.sequences[seq].microsatellites;
        let mut repeats = RepeatCounts {
            tracts: plan.order[seq].len() as u64,
            calls: calls.len() as u64,
            mutations: sequence.microsatellite_mutations,
            too_many_alleles: 0,
        };
        for (values, &index) in sequence.microsatellites.iter().zip(&plan.order[seq]) {
            let tract = &tracts[index];
            let (run_start, ancestral) = plan.runs[index].expect("a mutated tract has its run");
            let per_copy = retouched_values(values, copies, equalized);
            let inherited = tract_alleles(
                &bases[tract.start..tract.end],
                tract.motif.len(),
                run_start,
                ancestral,
                &per_copy,
            );
            repeats.too_many_alleles += u64::from(inherited == Inherited::Retired);
            plan.inherited[index] = inherited;
        }
        let seeds = request.sequences[seq].seeds;
        let mut entry = json!({
            "id": id,
            "ancestry_seed": seeds.ancestry,
            "mutation_seed": seeds.mutations,
            "msprime_sites": sequence.msprime_sites,
            "uncarried_alleles": sequence.uncarried_alleles,
            "discarded_sites": discarded.json(),
            "sites": kept,
            "converted": converted_json(resolved.counts),
            "kept_as_snp": kept_json(resolved.counts),
        });
        // Las bases rellenadas del mapa (V2-REC-03), solo con mapa.
        if let Some(segments) = map.and_then(|map| map.sequence(id)) {
            entry["map_filled_bases"] = json!(segments.filled);
        }
        // Lo que las deleciones dejaron sin copias, solo con conversión.
        if conversion.is_some() {
            entry["deletion_lost"] = json!({"sites": resolved.deletion_lost});
        }
        // Lo que el retoque dejó sin copias, solo con autofecundación.
        if selfing.is_some() {
            entry["selfing_lost"] = lost.json();
            lost_total.add(lost);
        }
        // Los microsatélites, solo con `[microsatellites]`: los tractos que
        // mutó msprime, sus llamadas con su semilla y las mutaciones.
        if microsatellites.is_some() {
            entry["microsatellites"] = json!({
                "tracts": repeats.tracts,
                "calls": calls.iter().map(|call| json!({
                    "ancestral": call.ancestral,
                    "maximum": call.maximum,
                    "tracts": call.tracts.len(),
                    "seed": call.seed,
                })).collect::<Vec<_>>(),
                "mutations": repeats.mutations,
                "too_many_alleles": repeats.too_many_alleles,
            });
            repeats_total.add(repeats);
        }
        sequences.push(entry);
    }
    let loaded = builder.finish()?;
    fs::remove_dir_all(&work).map_err(|e| format!("no se puede borrar {}: {e}", work.display()))?;
    let mut report = json!({
        "model": {
            "file": founders
                .model_path
                .file_name()
                .map_or_else(|| founders.model_path.display().to_string(), |name| name.to_string_lossy().into_owned()),
            "blake3": blake3::hash(founders.model_template.as_bytes()).to_hex().as_str(),
            "filled": founders.model,
            "parameters": founders.parameters,
        },
        "sizes": "effective",
        "snp_rate": founders.snp_rate,
        "indel_rate": founders.indel_rate,
        "structural_rate": founders.structural_rate,
        // La forma de los estructurales ligados (V2-CON-05), solo con su
        // tasa: sin ella no se usa.
        "structural": (founders.structural_rate > 0.0).then(|| json!({
            "insertion_fraction": founders.structural.insertion_fraction,
            "min_length": founders.structural.min_length,
            "max_length": founders.structural.max_length,
        })),
        "recombination_rate": recombination_rate,
        "helper": {
            "runner": runner,
            "versions": {
                "python": versions.python,
                "msprime": versions.msprime,
                "tskit": versions.tskit,
                "demes": versions.demes,
                "numpy": versions.numpy,
            },
        },
        "trees": scenario.trees,
        "sequences": sequences,
        "counts": {
            "msprime_sites": msprime_sites,
            "uncarried_alleles": uncarried,
            "discarded_sites": total.json(),
            "sites": kept_sites,
            "loci": loaded.report.loci,
            "converted": converted_json(converted_total),
            "kept_as_snp": kept_json(converted_total),
        },
    });
    // Los sitios que las deleciones dejaron sin copias (V2-CON-06), solo con
    // conversión, como `selfing_lost` solo con autofecundación.
    if conversion.is_some() {
        report["counts"]["deletion_lost"] = json!({"sites": deletion_lost});
    }
    // Los microsatélites ligados (entrega 23), solo con `[microsatellites]`:
    // la tasa y, en los recuentos, los tractos que mutó msprime, los que toca
    // lo suministrado, los grupos (uno por llamada), las mutaciones y los
    // tractos retirados por tener más de 256 alelos.
    if let Some((_, rate)) = microsatellites {
        report["microsatellite_rate"] = json!(rate);
        report["counts"]["microsatellites"] = json!({
            "tracts": repeats_total.tracts,
            "touched_by_supplied": plan.touched,
            "calls": repeats_total.calls,
            "mutations": repeats_total.mutations,
            "too_many_alleles": repeats_total.too_many_alleles,
        });
    }
    // La autofecundación (V2-SAL-01): `null` sin ella; con ella, s, F, el
    // factor de la recombinación y, por individuo en su orden, T y las
    // secuencias en las que su segunda copia se igualó a la primera. Las
    // tasas de recombinación anotadas arriba son las configuradas.
    report["selfing"] = match &selfing {
        None => Value::Null,
        Some((rate, generations, equalized)) => {
            report["counts"]["selfing_lost"] = lost_total.json();
            json!({
                "rate": rate,
                "inbreeding": founders.inbreeding(),
                "recombination_factor": factor,
                "individuals": individuals
                    .iter()
                    .zip(generations)
                    .enumerate()
                    .map(|(i, (id, t))| json!({
                        "id": id,
                        "generations": t,
                        "equalized_sequences": reference
                            .sequences
                            .iter()
                            .zip(equalized)
                            .filter(|(_, row)| row[i])
                            .map(|(sequence, _)| sequence.id.as_str())
                            .collect::<Vec<_>>(),
                    }))
                    .collect::<Vec<_>>(),
            })
        }
    };
    // Con mapa, la tasa uniforme queda en `null` y el mapa se anota como el
    // modelo: el nombre del fichero y su huella BLAKE3. Sin mapa, el bloque
    // es el de la entrega 19.
    if let Some(map) = map {
        report["recombination_map"] = json!({
            "file": map
                .path
                .file_name()
                .map_or_else(|| map.path.display().to_string(), |name| name.to_string_lossy().into_owned()),
            "blake3": map.blake3,
        });
    }
    // Sin retención global del escritor de la verdad (V2-ESC-04): el suelo
    // de cada locus ([`crate::structural::locus_spans`]) ya empieza donde
    // empieza su registro alineado, el del alelo de cada copia solo y el de
    // la combinación de los de una copia en loci seguidos, así que un locus
    // que se desplaza solo retiene lo que se desplaza. Ver [`LoadedFounders`].
    let held = vec![None; reference.sequences.len()];
    Ok(LoadedFounders {
        matrix: loaded.matrix,
        held,
        structurals,
        inherited: plan.inherited,
        report,
    })
}

/// Los recuentos de los microsatélites ligados de una secuencia o de todas.
#[derive(Clone, Copy, Debug, Default)]
struct RepeatCounts {
    tracts: u64,
    calls: u64,
    mutations: u64,
    too_many_alleles: u64,
}

impl RepeatCounts {
    fn add(&mut self, other: Self) {
        self.tracts += other.tracts;
        self.calls += other.calls;
        self.mutations += other.mutations;
        self.too_many_alleles += other.too_many_alleles;
    }
}

/// Las repeticiones de cada copia en un tracto, con el retoque de la
/// autofecundación (V2-AUT-02): la segunda copia de un individuo igualado
/// lleva las de su primera. `equalized`, los individuos igualados en la
/// secuencia, o `None`.
fn retouched_values(values: &TractValues, copies: usize, equalized: Option<&[bool]>) -> Vec<u32> {
    let mut per_copy: Vec<u32> = (0..copies).map(|copy| values.value(copy)).collect();
    if let Some(equalized) = equalized {
        for (individual, _) in equalized.iter().enumerate().filter(|(_, e)| **e) {
            per_copy[2 * individual + 1] = per_copy[2 * individual];
        }
    }
    per_copy
}

/// Los alelos convertidos que se escribieron (V2-SAL-01).
fn converted_json(counts: Counts) -> Value {
    json!({"indels": counts.indels, "structurals": counts.structurals})
}

/// Los alelos convertidos que se quedaron como SNP, por motivo (V2-CON-07,
/// V2-SAL-01).
fn kept_json(counts: Counts) -> Value {
    json!({
        "structural_rules": counts.structural_rules,
        "indel_no_anchor": counts.indel_no_anchor,
        "too_many_alternatives": counts.too_many_alternatives,
    })
}

/// Lo que el retoque de la autofecundación dejó sin copias (V2-AUT-02):
/// alelos derivados que solo llevaban segundas copias igualadas, y sitios
/// que se quedaron sin ningún alelo llevado. Solo cuenta sitios que pasaron
/// los descartes de V2-MUT-03.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Lost {
    alleles: u64,
    sites: u64,
}

impl Lost {
    fn add(&mut self, other: Self) {
        self.alleles += other.alleles;
        self.sites += other.sites;
    }

    fn json(self) -> Value {
        json!({"alleles": self.alleles, "sites": self.sites})
    }
}

/// T, las generaciones de autofecundación desde el último cruce del
/// individuo `individual` con tasa `rate` (V2-AUT-02): geométrica con
/// P(T = t) = (1 − s) · sᵗ, t ≥ 0, por inversión (P(T ≥ t) = sᵗ), con una
/// palabra del ámbito [`SELFING_GENERATIONS_SCOPE`] y el individuo como
/// componente. Con s = 0, siempre 0.
#[must_use]
pub fn selfing_generations(seed: RootSeed, rate: f64, individual: &str) -> u64 {
    let u = open_unit(&mut seed.stream(SELFING_GENERATIONS_SCOPE, &[individual]));
    if rate <= 0.0 {
        return 0;
    }
    // u en (0, 1): ln u < 0 y ln s < 0, así que el cociente es positivo y
    // finito; `as` satura si no cupiera.
    (u.ln() / rate.ln()).floor() as u64
}

/// Qué individuos, en su orden, igualan su segunda copia a la primera en
/// la secuencia `sequence` (V2-AUT-02): cada uno con probabilidad
/// 1 − (½)ᵀ, con `generations` su T. Una palabra por individuo del ámbito
/// [`SELFING_EQUALIZE_SCOPE`] con la secuencia como componente, gaste o no
/// azar su T, de modo que no depende de las demás secuencias.
#[must_use]
pub fn equalized_individuals(seed: RootSeed, sequence: &str, generations: &[u64]) -> Vec<bool> {
    let mut rng = seed.stream(SELFING_EQUALIZE_SCOPE, &[sequence]);
    generations
        .iter()
        .map(|&t| {
            let u = open_unit(&mut rng);
            // (½)ᵀ; con T de 1075 o más es 0 en `f64`, y el retoque, seguro.
            let kept_apart = 0.5_f64.powi(i32::try_from(t).unwrap_or(i32::MAX));
            u < 1.0 - kept_apart
        })
        .collect()
}

/// Las copias portadoras `carriers` de un alelo (en orden de copia) tras el
/// retoque de un diploide (V2-AUT-02): la segunda copia de un individuo de
/// `equalized` lleva el alelo si y solo si lo lleva su primera. Sigue en
/// orden de copia, y puede quedarse vacía.
fn retouched(carriers: &[u32], equalized: &[bool]) -> Vec<u32> {
    let mut out = Vec::with_capacity(carriers.len());
    for &copy in carriers {
        let individual = copy as usize / 2;
        if !equalized[individual] {
            out.push(copy);
        } else if copy % 2 == 0 {
            out.push(copy);
            out.push(copy + 1);
        }
    }
    out
}

/// Avisa en `stderr`, por secuencia, de las bases del principio que no
/// tenían información en el mapa y se rellenaron con la tasa de su primera
/// fila (V2-REC-03). Nada si el mapa empieza en 0 en todas. Vale para el
/// mapa de `[founders]` y para el de un cruce (V3-MEI-05), que se nombran
/// por su [`RecombinationMap::label`].
pub fn warn_filled(map: &RecombinationMap) {
    let mut message = String::new();
    for sequence in map.sequences.iter().filter(|s| s.filled > 0) {
        message.push_str(&format!(
            "{WARNING}{} {}: la secuencia «{}» empieza en la \
             posición {} del mapa; sus primeras {} bases no tenían tasa y se rellenaron con \
             la de su primera fila, {} {}\n",
            map.label,
            map.name,
            sequence.id,
            sequence.filled,
            sequence.filled,
            readable_rate(sequence.rates[0]),
            map.rate_unit()
        ));
    }
    // Sin pánico si `stderr` está cerrado.
    let _ = std::io::stderr().write_all(message.as_bytes());
}

/// Una tasa para un aviso: `0`, en decimal de 0,001 a 10 000 (`0.5`) y, fuera
/// de ahí, en notación científica con su forma más corta (`1e-7`), como en
/// `scenario.json` y en la petición. Con `{:e}` a secas, 0 y 0,5 salían como
/// `0e0` y `5e-1` (revisión de cierre de la 2.0.0).
fn readable_rate(rate: f64) -> String {
    if rate == 0.0 {
        "0".to_string()
    } else if (1e-3..1e4).contains(&rate.abs()) {
        format!("{rate}")
    } else {
        format!("{rate:e}")
    }
}

/// El prefijo de los avisos de gps: `gps batch` reenvía las líneas del
/// `stderr` de cada escenario que empiezan por él (F1-LOT-03).
const WARNING: &str = "gps: aviso: ";

/// El `stderr` de un ayudante que terminó bien, como avisos de gps (sección
/// 1 del formato del ayudante): cada línea no vacía, con el prefijo
/// [`WARNING`] en vez de su propio «aviso: » si lo trae.
fn helper_warnings(stderr: &str) -> String {
    let mut out = String::new();
    for line in stderr.lines().map(str::trim_end).filter(|l| !l.is_empty()) {
        out.push_str(WARNING);
        out.push_str(line.strip_prefix("aviso: ").unwrap_or(line));
        out.push('\n');
    }
    out
}

/// Las bases de los `derived` alelos derivados de un sitio sobre
/// `reference_base` (A, C, G o T), en el orden de msprime (V2-MUT-02): cada
/// una distinta de la de referencia y de las anteriores, con el perfil
/// `profile` condicionado a esas exclusiones. El último alelo de un sitio
/// con tres no gasta azar: solo queda una base.
#[must_use]
pub fn derived_bases(
    rng: &mut impl WordSource,
    profile: SubstitutionProfile,
    reference_base: u8,
    derived: u32,
) -> Vec<u8> {
    let alternatives: Vec<u8> = b"ACGT"
        .iter()
        .copied()
        .filter(|base| *base != reference_base)
        .collect();
    let mut weights = substitution_weights(profile, reference_base, &alternatives);
    let mut drawn = Vec::with_capacity(derived as usize);
    for _ in 0..derived {
        let index = categorical(rng, &weights);
        drawn.push(alternatives[index]);
        weights[index] = 0.0;
    }
    drawn
}

/// Las copias portadoras de cada alelo derivado de un sitio (de 1 a
/// `derived`), en orden de copia.
fn carriers(site: &FounderSite, copies: usize) -> Vec<Vec<u32>> {
    let mut carriers = vec![Vec::new(); site.derived as usize];
    match &site.genotypes {
        SiteGenotypes::Bits(bits) => {
            for (byte_index, byte) in bits.iter().enumerate() {
                let mut byte = *byte;
                while byte != 0 {
                    let bit = byte.trailing_zeros() as usize;
                    carriers[0].push((byte_index * 8 + bit) as u32);
                    byte &= byte - 1;
                }
            }
        }
        _ => {
            for copy in 0..copies {
                let allele = site.allele(copy) as usize;
                if allele > 0 {
                    carriers[allele - 1].push(copy as u32);
                }
            }
        }
    }
    carriers
}

/// Los tramos de lo suministrado por secuencia, ordenados y disjuntos (los
/// junta [`Matrix::merge`], que rechaza los que comparten bases).
struct Occupied(Vec<Vec<(usize, usize)>>);

impl Occupied {
    fn new(supplied: &Matrix, sequences: usize) -> Self {
        let mut spans = vec![Vec::new(); sequences];
        for (seq, start, end) in supplied.spans() {
            spans[seq].push((start, end));
        }
        for list in &mut spans {
            list.sort_unstable();
        }
        Self(spans)
    }

    /// Si alguna base de `start..end` (base 0) de la secuencia `seq` es de
    /// algo suministrado.
    fn overlaps(&self, seq: usize, start: usize, end: usize) -> bool {
        let spans = &self.0[seq];
        let first = spans.partition_point(|(_, span_end)| *span_end <= start);
        spans
            .get(first)
            .is_some_and(|(span_start, _)| *span_start < end)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::{Draw, Locus, Site};

    fn root() -> RootSeed {
        RootSeed::parse("5eed00000000000000000000000000000000000000000000000000000000f001").unwrap()
    }

    /// Las tasas de los avisos se leen: 0 y 0,5 tal cual, no `0e0` ni
    /// `5e-1`; las muy pequeñas o muy grandes, en notación científica.
    #[test]
    fn warning_rates_are_written_readably() {
        let written: Vec<String> = [0.0, 0.5, 1.5, 0.001, 2e-4, 1e-7, 1e4]
            .into_iter()
            .map(readable_rate)
            .collect();
        assert_eq!(written, ["0", "0.5", "1.5", "0.001", "2e-4", "1e-7", "1e4"]);
    }

    /// Las bases derivadas son distintas entre sí y de la de referencia, en
    /// todos los casos de uno a tres alelos y cada base de referencia; con
    /// tres, son las tres que quedan.
    #[test]
    fn derived_bases_exclude_the_reference_and_each_other() {
        let mut rng = root().stream(BASES_SCOPE, &["chr1"]);
        for profile in [
            SubstitutionProfile::Uniform,
            SubstitutionProfile::HumanHarris2017,
        ] {
            for reference_base in *b"ACGT" {
                for derived in 1..=3 {
                    for _ in 0..200 {
                        let bases = derived_bases(&mut rng, profile, reference_base, derived);
                        assert_eq!(bases.len(), derived as usize);
                        let mut distinct = bases.clone();
                        distinct.sort_unstable();
                        distinct.dedup();
                        assert_eq!(distinct.len(), bases.len(), "{bases:?}");
                        assert!(!bases.contains(&reference_base), "{bases:?}");
                        assert!(bases.iter().all(|b| b"ACGT".contains(b)));
                    }
                }
            }
        }
    }

    /// El primer alelo sigue el perfil de sustituciones (V2-MUT-02): con el
    /// humano, C>T pesa 0,200 frente a 0,045 de C>A y 0,043 de C>G (un 69 %
    /// de las C, 0,6929), y el segundo, condicionado a no repetir la primera, sale
    /// casi siempre A o G cuando la primera es T. Con el perfil uniforme, la
    /// primera es T en un tercio de las veces. Falla si el perfil no se usa
    /// o si el condicionamiento se hace mal.
    #[test]
    fn derived_bases_follow_the_substitution_profile() {
        let mut rng = root().stream(BASES_SCOPE, &["chr1"]);
        let draws = 20_000;
        let share = |profile, rng: &mut _| {
            let mut transitions = 0;
            for _ in 0..draws {
                if derived_bases(rng, profile, b'C', 1)[0] == b'T' {
                    transitions += 1;
                }
            }
            f64::from(transitions) / f64::from(draws)
        };
        let human = share(SubstitutionProfile::HumanHarris2017, &mut rng);
        let uniform = share(SubstitutionProfile::Uniform, &mut rng);
        assert!((human - 0.6929).abs() < 0.02, "{human}");
        assert!((uniform - 1.0 / 3.0).abs() < 0.02, "{uniform}");
        // El segundo alelo con el humano: tras una T, A (0,045) frente a G
        // (0,043), casi a la par; nunca T ni C.
        let mut second_a = 0;
        let mut seconds = 0;
        for _ in 0..draws {
            let bases = derived_bases(&mut rng, SubstitutionProfile::HumanHarris2017, b'C', 2);
            if bases[0] == b'T' {
                seconds += 1;
                assert!(matches!(bases[1], b'A' | b'G'), "{bases:?}");
                second_a += usize::from(bases[1] == b'A');
            }
        }
        let share_a = second_a as f64 / f64::from(seconds);
        assert!((share_a - 0.5116).abs() < 0.03, "{share_a}");
    }

    /// Cada línea no vacía del `stderr` del ayudante sale como aviso de gps,
    /// sin repetir el «aviso: » que ya trae; las demás (un aviso de Python,
    /// por ejemplo), con el prefijo delante.
    #[test]
    fn helper_stderr_lines_become_gps_warnings() {
        assert_eq!(helper_warnings(""), "");
        assert_eq!(
            helper_warnings(
                "aviso: numpy 9.9.9 en vez de la versión fijada 2.5.5\n\n  \n\
                 /x/demes.py:1: UserWarning: algo\r\n"
            ),
            "gps: aviso: numpy 9.9.9 en vez de la versión fijada 2.5.5\n\
             gps: aviso: /x/demes.py:1: UserWarning: algo\n"
        );
    }

    /// Las copias portadoras de cada alelo, en las tres codificaciones del
    /// binario: con bits, del menos significativo al más, y por byte.
    #[test]
    fn carriers_read_every_encoding() {
        let bits = FounderSite {
            position: 1,
            derived: 1,
            genotypes: SiteGenotypes::Bits(vec![0b1000_0101, 0b0000_0010]),
        };
        assert_eq!(carriers(&bits, 10), vec![vec![0, 2, 7, 9]]);
        let bytes = FounderSite {
            position: 1,
            derived: 3,
            genotypes: SiteGenotypes::Bytes(vec![0, 3, 1, 0, 2, 1]),
        };
        assert_eq!(carriers(&bytes, 6), vec![vec![2, 5], vec![4], vec![1]]);
        let wide = FounderSite {
            position: 1,
            derived: 2,
            genotypes: SiteGenotypes::Wide(vec![2, 0, 1]),
        };
        assert_eq!(carriers(&wide, 3), vec![vec![2], vec![0]]);
    }

    /// T es geométrica con P(T = t) = (1 − s) · sᵗ (V2-AUT-02). Con s = 0,6
    /// y 20 000 individuos: P(T = 0) = 0,4 y E[T] = s / (1 − s) = 1,5,
    /// escritos aparte y no calculados de s. Desviaciones típicas: 0,0035 y
    /// 0,0137 (Var T = s / (1 − s)² = 3,75); tolerancias 0,02 y 0,08, más de
    /// cinco desviaciones. Con el parámetro cambiado (1 − s en vez de s),
    /// P(T = 0) = 0,6 y E[T] = 0,667: falla. Con s = 0, siempre 0. La semilla
    /// es fija, así que la prueba es determinista.
    #[test]
    fn selfing_generations_are_geometric_with_the_selfing_rate() {
        const RATE: f64 = 0.6;
        const EXPECTED_ZERO: f64 = 0.4;
        const EXPECTED_MEAN: f64 = 1.5;
        let draws = 20_000;
        let generations: Vec<u64> = (0..draws)
            .map(|i| selfing_generations(root(), RATE, &format!("P_{i}")))
            .collect();
        let zero = generations.iter().filter(|&&t| t == 0).count() as f64 / f64::from(draws);
        let mean = generations.iter().sum::<u64>() as f64 / f64::from(draws);
        assert!((zero - EXPECTED_ZERO).abs() < 0.02, "P(T = 0) = {zero}");
        assert!((mean - EXPECTED_MEAN).abs() < 0.08, "E[T] = {mean}");
        assert!((0..100).all(|i| selfing_generations(root(), 0.0, &format!("P_{i}")) == 0));
        // T sale de la semilla raíz: otra semilla da otras T (de 200
        // individuos, casi todos con T distinta salvo coincidencias; con
        // P(T = t) geométrica, coinciden en un 25 % de los casos en
        // promedio, así que exigir menos de la mitad no puede fallar por
        // azar con una semilla fija). Muere si T no usa la semilla. Que T
        // salga del id del individuo, y no de su posición, lo comprueba
        // `the_selfing_block_records_the_rate_f_the_factor_and_each_individual`
        // (tests/founders_run.rs) contra lo que anota `scenario.json`.
        let other = RootSeed::parse(&"7".repeat(64)).unwrap();
        let equal = (0..200)
            .filter(|i| {
                let id = format!("P_{i}");
                selfing_generations(root(), RATE, &id) == selfing_generations(other, RATE, &id)
            })
            .count();
        assert!(equal < 100, "{equal} de 200 T iguales con otra semilla");
    }

    /// El retoque iguala con probabilidad 1 − (½)ᵀ (V2-AUT-02): con T = 0,
    /// nunca; con T = 1, la mitad; con T = 2, tres cuartos; con T = 3, 7/8;
    /// con T enorme, siempre. 20 000 individuos por T; desviación típica de
    /// una fracción, como mucho 0,0035; tolerancia 0,02. Con (½)ᵀ en vez de
    /// 1 − (½)ᵀ, T = 2 da un cuarto: falla. Cada individuo gasta una palabra
    /// aunque su T sea 0, así que la decisión del individuo `i` no depende
    /// de la T de los anteriores.
    #[test]
    fn equalization_happens_with_probability_one_minus_a_half_to_the_t() {
        let draws = 20_000;
        for (t, expected) in [
            (0_u64, 0.0),
            (1, 0.5),
            (2, 0.75),
            (3, 0.875),
            (u64::MAX, 1.0),
        ] {
            let equalized = equalized_individuals(root(), "chr1", &vec![t; draws]);
            let share = equalized.iter().filter(|&&e| e).count() as f64 / draws as f64;
            assert!((share - expected).abs() < 0.02, "T = {t}: {share}");
        }
        let mixed = equalized_individuals(root(), "chr1", &[0, 5, 0, 5]);
        let after_zeros = equalized_individuals(root(), "chr1", &[3, 5, 3, 5]);
        assert_eq!(mixed[1], after_zeros[1]);
        assert_eq!(mixed[3], after_zeros[3]);
        // Otra secuencia, otro flujo.
        let long = vec![1_u64; 200];
        assert_ne!(
            equalized_individuals(root(), "chr1", &long),
            equalized_individuals(root(), "chr2", &long)
        );
    }

    /// La segunda copia de un individuo igualado lleva un alelo si y solo
    /// si lo lleva su primera, y no al revés; los demás individuos no
    /// cambian, y las portadoras siguen en orden de copia. Un alelo que solo
    /// llevaba la segunda copia de un igualado se queda sin copias.
    #[test]
    fn an_equalized_second_copy_takes_the_alleles_of_the_first() {
        // Tres individuos (copias 0 a 5); el 0 y el 2, igualados.
        let equalized = [true, false, true];
        assert_eq!(retouched(&[0, 2, 3, 5], &equalized), vec![0, 1, 2, 3]);
        assert_eq!(retouched(&[1, 4], &equalized), vec![4, 5]);
        assert_eq!(retouched(&[1, 5], &equalized), Vec::<u32>::new());
        assert_eq!(retouched(&[2, 3], &[false; 3]), vec![2, 3]);
    }

    /// Lo suministrado ocupa su `REF` entero (V2-MUT-05): las bases de
    /// dentro, sí; las de al lado, no; y cada secuencia por su cuenta.
    #[test]
    fn occupied_spans_are_the_supplied_reference_bases() {
        let site = |seq, pos, reference: &[u8]| Site {
            seq,
            pos,
            reference: reference.to_vec(),
            alternate: reference[..1].to_vec(),
            frequencies: Vec::new(),
        };
        let supplied = Matrix {
            sites: vec![site(0, 10, b"ACG"), site(0, 20, b"A"), site(1, 5, b"AC")],
            loci: (0..3)
                .map(|i| Locus {
                    first: i,
                    last: i + 1,
                    draw: Draw::Fixed(vec![0].into()),
                })
                .collect(),
            dropped_all_zero: 0,
        };
        let occupied = Occupied::new(&supplied, 3);
        let touched: Vec<(usize, usize)> = (0..3)
            .flat_map(|seq| (0..30).map(move |pos| (seq, pos)))
            .filter(|(seq, pos)| occupied.overlaps(*seq, *pos, *pos + 1))
            .collect();
        assert_eq!(
            touched,
            [(0, 10), (0, 11), (0, 12), (0, 20), (1, 5), (1, 6)]
        );
    }
}
