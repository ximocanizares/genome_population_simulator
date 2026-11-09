//! **PCR de biblioteca** (F1-LEC-06): familias de duplicados, sesgo por
//! composición y tartamudeo clonal heredado dentro de la familia.
//!
//! Trasplante de `src/pcr_amplification.rs` y `src/clonal_stutter.rs` de la
//! etiqueta `v0.2.0-alfa-f5` (algoritmos `pcr-amplification-v1` de DTC-091 y
//! `clonal-stutter-v2` de DTC-092/093, con el multiplicador de homopolímeros
//! de DTC-099), sin las clases de eficiencia, la sustitución de la
//! probabilidad por ciclo, la cota de recursos publicada ni los catálogos de
//! subsemillas, que la función 1 no usa.
//!
//! # Familias hacia atrás
//!
//! La población de moléculas crece como `2^ciclos` y no se simula: como el
//! número de parejas ya lo fija la cobertura, se abren **familias** una tras
//! otra hasta cubrirlas. Cada familia es una molécula original de la que
//! salen una o más parejas (los duplicados).
//!
//! - **La persona pide la fracción de duplicados**, no el parámetro del
//!   modelo: las parejas por molécula `m` se derivan invirtiendo
//!   `f(m) = 1 − (1 − e^(−m))/m` por bisección con 64 iteraciones fijas y la
//!   exponencial de `libm` ([`invert_duplicate_fraction`]); `f = 0` da `m = 0`
//!   exacto, sin iterar.
//! - **La fracción pedida es la esperada de una biblioteca homogénea.** La
//!   realizada, `duplicados / parejas`, sale **mayor** con ciclos explícitos
//!   (la desigualdad de los primeros ciclos concentra parejas en menos
//!   familias) y **menor** con curva de composición (el factor `G ≤ 1`
//!   multiplica la media del tamaño de familia); `scenario.json` publica las
//!   dos. El diseño archivado (`design/archivo/diseno-bibliotecas-pcr-0.1.md`
//!   y el módulo viejo) decía que la curva también la sube: no es así, y lo
//!   comprueba `reads::the_composition_factor_lowers_the_family_size`.
//! - **Primeros ciclos**: las copias `z` tras `early_cycles` ciclos, por
//!   programación dinámica exacta y **sesgadas por tamaño**
//!   (`p*(z) ∝ z·p(z)`): una familia observada es más probable cuantas más
//!   copias tenga su molécula.
//! - **Composición**: la molécula se acepta con probabilidad
//!   `G = ((1 + e·g(GC)) / (1 + e))^c`, con la fracción de GC del fragmento
//!   entero sobre A/C/G/T; tope de [`GC_MAX_ATTEMPTS`] intentos, y agotado el
//!   tope se acepta el último y se cuenta. Con curva neutra `G = 1` y no se
//!   gasta azar.
//! - **Tamaño de familia**: Poisson de media `λ = m · z/E[z] · G`
//!   condicionada a `K ≥ 1` y pinzada en [`MAX_FAMILY_SIZE`] (el último peso
//!   recoge toda la cola), con un solo sorteo categórico; con `λ = 0`, 1 sin
//!   gastar azar. La última familia se recorta a las parejas que quedan.
//!
//! # Tartamudeo clonal
//!
//! Con PCR la polimerasa puede resbalar en **cualquier ciclo**, y una copia
//! que resbala transmite sus unidades a toda su descendencia: una familia de
//! duplicados puede mostrar dos o tres alelos en proporciones que imitan a un
//! heterocigoto.
//!
//! - **La probabilidad por ciclo se despeja de las dos columnas de Gymrek
//!   (2016)**, que son totales: `r_pcr = 1 − (1 − r_con)/(1 − r_sin)` y
//!   `p = 1 − (1 − r_pcr)^(1/c)`. La parte de base (columna sin PCR, en
//!   [`crate::stutter`]) y esta componen exactamente la columna con PCR. Las
//!   dos columnas se modulan por el mismo factor de la tirada más larga
//!   (DTC-093), y **son toscas**: proceden de dos individuos distintos.
//! - **Genealogía mínima, declarada como aproximación**: la copia 0 tiene
//!   linaje propio; la copia `i ≥ 1` elige un progenitor uniforme entre las
//!   anteriores y un ciclo de divergencia `d` con `P(d = j) = (1 − q)·q^j`,
//!   `q = 1/(1 + e)`, y toda la masa restante en `d = c`; hereda los
//!   resbalones del progenitor de los ciclos `≤ d` y sortea los demás.
//! - **Guardas sobre el paso neto acumulado**: un resbalón entra en el sorteo
//!   solo si deja una unidad completa en la tirada y la molécula al menos tan
//!   larga como una lectura; se excluye antes de sortear, sin reintentos.
//! - **Solo entran los tractos con probabilidad por ciclo positiva**: con el
//!   multiplicador de homopolímeros en 1 (caso límite 46) un homopolímero no
//!   abre linaje ni gasta azar.
//! - **Orden de aplicación** en cada pareja ([`crate::stutter`]): primero el
//!   paso neto heredado, que se vuelve a comprobar contra la molécula que se
//!   va a leer, y después la decisión de base sobre la molécula ya cambiada
//!   (caso límite 45).
//!
//! # Azar
//!
//! Un flujo por individuo (ámbito `pcr`), aparte del de las lecturas y del
//! tartamudeo de base, recorrido en el orden de las familias: copias tras los
//! primeros ciclos, aceptaciones por composición, tamaño y genealogía. Las
//! moléculas (inserto, posición) y los reintentos por composición salen del
//! flujo de las lecturas, de modo que con fracción 0 y curva neutra las
//! lecturas son las mismas que sin PCR.

use crate::rng::{WordSource, bernoulli, categorical, neumaier_sum, uniform_below};
use crate::stutter::{PCR_FREE_RATES, STUTTER_STEPS, choose_step, step_is_viable};

/// Nombre del modelo de familias que publica `scenario.json`.
pub const PCR_ALGORITHM: &str = "pcr-amplification-v1";
/// Nombre del modelo de tartamudeo clonal.
pub const CLONAL_STUTTER_ALGORITHM: &str = "clonal-stutter-v2";
/// Método de la inversión de la fracción de duplicados.
pub const INVERSION_METHOD: &str = "bisection-64-fixed-v1";
/// Iteraciones fijas de la bisección.
pub const INVERSION_ITERATIONS: u32 = 64;
/// La derivación de la probabilidad por ciclo, tal cual se publica.
pub const CLONAL_FORMULA: &str =
    "r_pcr = 1 - (1 - r_with_pcr) / (1 - r_without_pcr); p_cycle = 1 - (1 - r_pcr)^(1/cycles)";
/// Por qué las tasas por ciclo son toscas.
pub const CLONAL_COARSE_REASON: &str = "the two calibration columns come from two different individuals, \
     from different projects and at different coverages, so the subtraction may carry individual \
     and batch effects besides the amplification";

/// Ciclos de PCR admitidos, como mucho.
pub const MAX_CYCLES: u32 = 30;
/// Ciclos explícitos (primeros ciclos) admitidos, como mucho.
pub const MAX_EARLY_CYCLES: u32 = 6;
/// Ciclos explícitos por omisión (o los ciclos, si son menos).
pub const DEFAULT_EARLY_CYCLES: u32 = 3;
/// Tope del tamaño de familia: el último peso recoge toda la cola.
pub const MAX_FAMILY_SIZE: usize = 64;
/// Intentos de la aceptación por composición.
pub const GC_MAX_ATTEMPTS: u32 = 8;
/// Parejas por molécula, como mucho: fija la fracción máxima alcanzable.
pub const MAX_MEAN_PAIRS_PER_MOLECULE: f64 = 64.0;

/// Fracción de lecturas con tartamudeo por longitud de motivo (1 a 6 pb),
/// **columna con PCR** de Gymrek (2016), tabla 1, CC BY 4.0. Es un total:
/// contiene la columna sin PCR ([`PCR_FREE_RATES`]) más la PCR.
pub const PCR_RATES: [f64; 6] = [0.17, 0.038, 0.011, 0.0069, 0.0074, 0.0140];

/// Dominio del multiplicador de la PCR en los homopolímeros (DTC-099): con
/// 1 la PCR no añade tartamudeo; 37 es el mayor entero que deja
/// `37 × 0,027 = 0,999` por debajo de 1.
pub const HOMOPOLYMER_FOLD_MIN: f64 = 1.0;
pub const HOMOPOLYMER_FOLD_MAX: f64 = 37.0;

/// Fracción **esperada** de parejas duplicadas de una biblioteca homogénea
/// con `m` parejas por molécula: `1 − (1 − e^(−m))/m`, estrictamente
/// creciente, `f(0) = 0`. La exponencial es la de `libm`.
#[must_use]
pub fn expected_duplicate_fraction(mean_pairs_per_molecule: f64) -> f64 {
    if mean_pairs_per_molecule <= 0.0 {
        return 0.0;
    }
    1.0 - (1.0 - libm::exp(-mean_pairs_per_molecule)) / mean_pairs_per_molecule
}

/// Las parejas por molécula que dan la fracción pedida: bisección sobre
/// `[0, 64]` con [`INVERSION_ITERATIONS`] pasos fijos, sin criterio de
/// parada (el mismo resultado en cualquier máquina, porque la exponencial es
/// la de `libm`). `0` devuelve `0` exacto sin iterar; una fracción por encima
/// de la alcanzable se rechaza nombrando el máximo. Devuelve el extremo
/// superior: `f(m) ≥` lo pedido.
pub fn invert_duplicate_fraction(target: f64) -> Result<f64, String> {
    if !target.is_finite() || !(0.0..1.0).contains(&target) {
        return Err(format!(
            "[reads.pcr] duplicate_fraction debe estar en [0, 1); vale {target}"
        ));
    }
    if target == 0.0 {
        return Ok(0.0);
    }
    let maximum = expected_duplicate_fraction(MAX_MEAN_PAIRS_PER_MOLECULE);
    if target > maximum {
        return Err(format!(
            "[reads.pcr] duplicate_fraction {target} no es alcanzable: el máximo, con \
             {MAX_MEAN_PAIRS_PER_MOLECULE} parejas por molécula, es {maximum}"
        ));
    }
    let (mut low, mut high) = (0.0_f64, MAX_MEAN_PAIRS_PER_MOLECULE);
    for _ in 0..INVERSION_ITERATIONS {
        let middle = 0.5 * (low + high);
        if expected_duplicate_fraction(middle) < target {
            low = middle;
        } else {
            high = middle;
        }
    }
    Ok(high)
}

/// Distribución exacta de las copias tras `early_cycles` ciclos con
/// eficiencia `e`, partiendo de una: con `z` copias, el ciclo siguiente da
/// `z + Binomial(z, e)`. El índice `i` es `z = i + 1`. Programación dinámica
/// sobre el triángulo de Pascal ponderado, sin factoriales ni `libm`.
#[must_use]
pub fn early_copy_distribution(early_cycles: u32, efficiency: f64) -> Vec<f64> {
    let states = 1_usize << early_cycles;
    let mut distribution = vec![0.0_f64; states];
    distribution[0] = 1.0;
    // `rows[n][k] = C(n, k)·e^k·(1 − e)^(n − k)`, fila a fila.
    let mut rows: Vec<Vec<f64>> = vec![vec![1.0]];
    for trials in 1..=states {
        let previous = &rows[trials - 1];
        let row = (0..=trials)
            .map(|k| {
                let stay = previous.get(k).map_or(0.0, |p| p * (1.0 - efficiency));
                let grow = if k > 0 {
                    previous[k - 1] * efficiency
                } else {
                    0.0
                };
                stay + grow
            })
            .collect();
        rows.push(row);
    }
    for _ in 0..early_cycles {
        let mut next = vec![0.0_f64; states];
        for (index, probability) in distribution.iter().enumerate() {
            if *probability == 0.0 {
                continue;
            }
            let copies = index + 1;
            for (successes, weight) in rows[copies].iter().enumerate() {
                next[copies + successes - 1] += probability * weight;
            }
        }
        distribution = next;
    }
    distribution
}

/// La versión **sesgada por tamaño**: `p*(z) ∝ z·p(z)`.
#[must_use]
pub fn size_biased(distribution: &[f64]) -> Vec<f64> {
    let weighted: Vec<f64> = distribution
        .iter()
        .enumerate()
        .map(|(index, p)| (index + 1) as f64 * p)
        .collect();
    let total = neumaier_sum(weighted.iter().copied());
    weighted.into_iter().map(|w| w / total).collect()
}

/// `E[z] = (1 + e)^early_cycles`, por multiplicación repetida.
#[must_use]
pub fn mean_early_copies(early_cycles: u32, efficiency: f64) -> f64 {
    (0..early_cycles).fold(1.0, |value, _| value * (1.0 + efficiency))
}

/// Pesos del tamaño de familia `k = 1..=weights.len()`: Poisson de media `λ`
/// condicionada a `k ≥ 1`, con el último peso recogiendo **toda** la masa de
/// la cola. Con `λ = 0` (o no finita), todo en `k = 1`.
pub fn family_size_weights(lambda: f64, weights: &mut [f64]) {
    weights.fill(0.0);
    let exponential = libm::exp(-lambda);
    let denominator = 1.0 - exponential;
    if !(lambda.is_finite() && lambda > 0.0 && denominator > 0.0) || weights.len() == 1 {
        weights[0] = 1.0;
        return;
    }
    let last = weights.len() - 1;
    let mut term = lambda * exponential / denominator;
    weights[0] = term;
    for (size, weight) in weights.iter_mut().enumerate().take(last).skip(1) {
        term = term * lambda / (size + 1) as f64;
        *weight = term;
    }
    weights[last] = (1.0 - neumaier_sum(weights[..last].iter().copied())).max(0.0);
}

/// Curva de eficiencia relativa por fracción de GC, en tramos lineales.
#[derive(Clone, Debug, PartialEq)]
pub struct GcCurve {
    pub knots: Vec<(f64, f64)>,
}

impl Default for GcCurve {
    /// La neutra: eficiencia relativa 1 en todo el intervalo.
    fn default() -> Self {
        Self {
            knots: vec![(0.0, 1.0), (1.0, 1.0)],
        }
    }
}

impl GcCurve {
    /// Al menos dos nudos, fracciones estrictamente crecientes en `[0, 1]` y
    /// eficiencias relativas en `(0, 1]`.
    pub fn new(knots: Vec<(f64, f64)>) -> Result<Self, String> {
        if knots.len() < 2 {
            return Err("[reads.pcr] gc_curve necesita al menos dos nudos".to_owned());
        }
        for (index, (gc, efficiency)) in knots.iter().enumerate() {
            if !gc.is_finite()
                || !(0.0..=1.0).contains(gc)
                || !efficiency.is_finite()
                || *efficiency <= 0.0
                || *efficiency > 1.0
            {
                return Err(format!(
                    "[reads.pcr] gc_curve: el nudo [{gc}, {efficiency}] necesita GC en [0, 1] \
                     y eficiencia relativa en (0, 1]"
                ));
            }
            if index > 0 && *gc <= knots[index - 1].0 {
                return Err("[reads.pcr] gc_curve: las fracciones de GC deben crecer".to_owned());
            }
        }
        Ok(Self { knots })
    }

    #[must_use]
    pub fn is_neutral(&self) -> bool {
        self.knots.iter().all(|(_, efficiency)| *efficiency == 1.0)
    }

    /// Eficiencia relativa por interpolación lineal, pinzada fuera de los
    /// nudos.
    #[must_use]
    pub fn evaluate(&self, gc: f64) -> f64 {
        let first = self.knots[0];
        let last = self.knots[self.knots.len() - 1];
        if gc <= first.0 {
            return first.1;
        }
        if gc >= last.0 {
            return last.1;
        }
        for window in self.knots.windows(2) {
            let ((x0, y0), (x1, y1)) = (window[0], window[1]);
            if gc <= x1 {
                return y0 + (y1 - y0) * ((gc - x0) / (x1 - x0));
            }
        }
        last.1
    }
}

/// Fracción de GC sobre A/C/G/T; sin ninguna, 1 (no distorsiona).
#[must_use]
pub fn gc_fraction(bases: &[u8]) -> f64 {
    let (mut acgt, mut gc) = (0_u64, 0_u64);
    for base in bases {
        match base {
            b'G' | b'C' => {
                acgt += 1;
                gc += 1;
            }
            b'A' | b'T' => acgt += 1,
            _ => {}
        }
    }
    if acgt == 0 {
        1.0
    } else {
        gc as f64 / acgt as f64
    }
}

/// `G = ((1 + e·g) / (1 + e))^c`, por multiplicación repetida; con `g = 1`,
/// exactamente 1.
#[must_use]
pub fn composition_factor(efficiency: f64, relative: f64, cycles: u32) -> f64 {
    let ratio = (1.0 + efficiency * relative) / (1.0 + efficiency);
    (0..cycles)
        .fold(1.0, |value, _| value * ratio)
        .clamp(0.0, 1.0)
}

/// Probabilidad de resbalón **por ciclo** despejada de las dos columnas
/// (totales): `r_pcr = 1 − (1 − r_con)/(1 − r_sin)` y
/// `p = 1 − (1 − r_pcr)^(1/c)`, con la potencia de `libm`. Cero si la
/// columna con PCR no supera a la sin PCR.
#[must_use]
pub fn per_cycle_slip_probability(with_pcr: f64, without_pcr: f64, cycles: u32) -> f64 {
    if cycles == 0
        || !(0.0..=1.0).contains(&with_pcr)
        || !(0.0..1.0).contains(&without_pcr)
        || with_pcr <= without_pcr
    {
        return 0.0;
    }
    let increment = 1.0 - (1.0 - with_pcr) / (1.0 - without_pcr);
    if increment >= 1.0 {
        return 1.0;
    }
    (1.0 - libm::pow(1.0 - increment, 1.0 / f64::from(cycles))).clamp(0.0, 1.0)
}

/// Pesos del ciclo de divergencia `d = 0..=c`: `(1 − q)·q^j` para `j < c` y
/// toda la masa restante en `d = c`, con `q = 1/(1 + e)`.
#[must_use]
pub fn divergence_weights(cycles: u32, efficiency: f64) -> Vec<f64> {
    let slots = cycles as usize + 1;
    let mut weights = vec![0.0_f64; slots];
    let ratio = 1.0 / (1.0 + efficiency);
    let mut power = 1.0_f64;
    for slot in weights.iter_mut().take(slots - 1) {
        *slot = (1.0 - ratio) * power;
        power *= ratio;
    }
    weights[slots - 1] = power;
    weights
}

/// La PCR de un escenario, validada.
#[derive(Clone, Debug, PartialEq)]
pub struct PcrModel {
    /// La fracción de duplicados pedida.
    pub duplicate_fraction: f64,
    /// Las parejas por molécula derivadas de ella.
    pub mean_pairs_per_molecule: f64,
    pub cycles: u32,
    pub efficiency: f64,
    pub early_cycles: u32,
    pub gc_curve: GcCurve,
    /// El multiplicador de homopolímeros declarado, si se declaró.
    pub homopolymer_fold: Option<f64>,
    /// La columna con PCR efectiva: la de Gymrek, salvo el homopolímero con
    /// multiplicador (`k × 0,027`).
    pub with_pcr: [f64; 6],
    /// Copias tras los primeros ciclos, sesgadas por tamaño (`z = índice + 1`).
    pub early_copies: Vec<f64>,
    /// `E[z]`, sin sesgar.
    pub mean_early_copies: f64,
    /// Pesos del ciclo de divergencia.
    pub divergence: Vec<f64>,
}

impl PcrModel {
    /// Valida los dominios y deriva `m` y las tablas.
    pub fn new(
        duplicate_fraction: f64,
        cycles: u32,
        efficiency: f64,
        early_cycles: Option<u32>,
        gc_curve: GcCurve,
        homopolymer_fold: Option<f64>,
    ) -> Result<Self, String> {
        if !(1..=MAX_CYCLES).contains(&cycles) {
            return Err(format!(
                "[reads.pcr] cycles debe estar entre 1 y {MAX_CYCLES}; vale {cycles}"
            ));
        }
        if !efficiency.is_finite() || efficiency <= 0.0 || efficiency > 1.0 {
            return Err(format!(
                "[reads.pcr] efficiency debe estar en (0, 1]; vale {efficiency}"
            ));
        }
        let early_cycles = early_cycles.unwrap_or(DEFAULT_EARLY_CYCLES.min(cycles));
        if early_cycles > MAX_EARLY_CYCLES || early_cycles > cycles {
            return Err(format!(
                "[reads.pcr] early_cycles debe estar entre 0 y {MAX_EARLY_CYCLES} y no pasar de \
                 cycles; vale {early_cycles}"
            ));
        }
        let mut with_pcr = PCR_RATES;
        if let Some(fold) = homopolymer_fold {
            if !(HOMOPOLYMER_FOLD_MIN..=HOMOPOLYMER_FOLD_MAX).contains(&fold) {
                return Err(format!(
                    "[reads.pcr] homopolymer_pcr_fold debe estar entre {HOMOPOLYMER_FOLD_MIN} y \
                     {HOMOPOLYMER_FOLD_MAX}; vale {fold}"
                ));
            }
            with_pcr[0] = fold * PCR_FREE_RATES[0];
        }
        let mean_pairs_per_molecule = invert_duplicate_fraction(duplicate_fraction)?;
        Ok(Self {
            duplicate_fraction,
            mean_pairs_per_molecule,
            cycles,
            efficiency,
            early_cycles,
            gc_curve,
            homopolymer_fold,
            with_pcr,
            early_copies: size_biased(&early_copy_distribution(early_cycles, efficiency)),
            mean_early_copies: mean_early_copies(early_cycles, efficiency),
            divergence: divergence_weights(cycles, efficiency),
        })
    }

    /// Probabilidad de resbalón por ciclo de una tirada de `run_units`
    /// unidades de un motivo de `motif_length` pb: las dos columnas
    /// moduladas por el mismo factor de la tirada (DTC-093).
    #[must_use]
    pub fn clonal_probability(&self, motif_length: usize, run_units: usize) -> f64 {
        let factor = crate::stutter::tract_length_factor(motif_length, run_units);
        per_cycle_slip_probability(
            self.with_pcr[motif_length - 1] * factor,
            PCR_FREE_RATES[motif_length - 1] * factor,
            self.cycles,
        )
    }

    /// La probabilidad por ciclo de cada longitud de motivo a la longitud de
    /// referencia (factor 1), para `scenario.json`.
    #[must_use]
    pub fn per_cycle_at_reference(&self) -> [f64; 6] {
        std::array::from_fn(|index| {
            per_cycle_slip_probability(self.with_pcr[index], PCR_FREE_RATES[index], self.cycles)
        })
    }
}

/// Recuentos de la PCR de un individuo.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PcrStats {
    /// Familias abiertas (moléculas originales observadas).
    pub families: u64,
    /// Parejas que son duplicado de otra de su familia: parejas − familias.
    pub duplicates: u64,
    /// Moléculas rechazadas por composición.
    pub gc_rejected: u64,
    /// Familias en las que se agotó el tope de intentos y se aceptó el último.
    pub gc_exhausted: u64,
    /// Resbalones de la **genealogía**: uno por copia, ciclo y tracto con
    /// paso distinto de cero, heredados incluidos. Se cuentan al sortearla,
    /// llegue o no el paso neto a escribirse en una lectura; no es comparable
    /// con los pasos netos escritos ([`crate::stutter::StutterStats`]).
    pub lineage_slips: u64,
    /// De ellos, los que una copia heredó de su progenitor.
    pub lineage_inherited_slips: u64,
}

/// Un tracto de la molécula original que entra en la genealogía.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LineageTract {
    /// Índice del tracto en la plantilla.
    pub index: usize,
    pub run_units: usize,
    pub motif_length: usize,
    /// Probabilidad de resbalón por ciclo, en bits para poder comparar.
    pub probability_bits: u64,
}

/// Los pasos netos de cada copia de una familia, por tracto.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Lineage {
    /// Índices en la plantilla de los tractos, en orden.
    pub tracts: Vec<usize>,
    /// `net[copia × tractos + tracto]`.
    pub net: Vec<i64>,
}

impl Lineage {
    /// Los pasos netos de la copia `member`, alineados con `tracts`; `None`
    /// si la familia no tiene tractos.
    #[must_use]
    pub fn member(&self, member: usize) -> Option<&[i64]> {
        if self.tracts.is_empty() {
            return None;
        }
        let width = self.tracts.len();
        self.net.get(member * width..(member + 1) * width)
    }
}

/// **La genealogía de una familia** de `family_size` copias sobre una
/// molécula de `molecule_length` bases. Para cada copia, ciclo a ciclo y en
/// cada ciclo tracto a tracto: el paso heredado (ciclos `≤ d`) o uno nuevo
/// (Bernoulli con la probabilidad por ciclo y, si resbala, el paso entre los
/// viables con el paso neto acumulado). Sin tractos no gasta azar.
#[allow(clippy::too_many_arguments)]
pub fn resolve_lineage(
    rng: &mut impl WordSource,
    family_size: usize,
    divergence: &[f64],
    cycles: u32,
    tracts: &[LineageTract],
    step_weights: &[f64; 4],
    molecule_length: usize,
    read_length: usize,
    stats: &mut PcrStats,
) -> Lineage {
    if tracts.is_empty() || family_size == 0 {
        return Lineage::default();
    }
    let cycles = cycles as usize;
    let width = tracts.len();
    // `steps[(copia × tractos + tracto) × ciclos + ciclo − 1]`.
    let mut steps = vec![0_i64; family_size * width * cycles];
    let mut lineage = Lineage {
        tracts: tracts.iter().map(|tract| tract.index).collect(),
        net: Vec::with_capacity(family_size * width),
    };
    for member in 0..family_size {
        let (parent, split) = if member == 0 {
            (0, 0)
        } else {
            (
                uniform_below(rng, member as u64) as usize,
                categorical(rng, divergence),
            )
        };
        let mut net = vec![0_i64; width];
        let mut length = molecule_length as i64;
        for cycle in 1..=cycles {
            for (k, tract) in tracts.iter().enumerate() {
                let inherited = member > 0 && cycle <= split;
                let step = if inherited {
                    steps[(parent * width + k) * cycles + cycle - 1]
                } else if bernoulli(rng, f64::from_bits(tract.probability_bits)) {
                    let run = (tract.run_units as i64 + net[k]) as usize;
                    let viable: [bool; 4] = std::array::from_fn(|index| {
                        step_is_viable(
                            STUTTER_STEPS[index],
                            run,
                            tract.motif_length,
                            length as usize,
                            read_length,
                        )
                    });
                    choose_step(rng, step_weights, &viable).unwrap_or(0)
                } else {
                    0
                };
                if step == 0 {
                    continue;
                }
                steps[(member * width + k) * cycles + cycle - 1] = step;
                net[k] += step;
                length += step * tract.motif_length as i64;
                stats.lineage_slips += 1;
                if inherited {
                    stats.lineage_inherited_slips += 1;
                }
            }
        }
        lineage.net.extend_from_slice(&net);
    }
    lineage
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::RootSeed;
    use crate::rng::tests::Scripted;

    /// La inversión devuelve las parejas por molécula del cálculo directo,
    /// hecho aparte (oráculo del programa viejo).
    #[test]
    fn inverting_the_worked_fractions_recovers_their_mean_pairs_per_molecule() {
        for (mean, fraction) in [
            (0.02, 0.009_933_665_337_762_632),
            (0.1, 0.048_374_180_359_595_176),
            (0.5, 0.213_061_319_425_266_85),
        ] {
            let observed = invert_duplicate_fraction(fraction).unwrap();
            assert!(
                (observed - mean).abs() / mean < 1e-12,
                "{fraction}: {observed}"
            );
        }
    }

    /// `0` da `0` exacto (un residuo de la bisección haría sortear tamaños de
    /// familia y cambiaría todas las lecturas); lo inalcanzable y lo que no
    /// es fracción se rechazan.
    #[test]
    fn zero_inverts_to_exactly_zero_and_unreachable_fractions_are_rejected() {
        assert_eq!(invert_duplicate_fraction(0.0).unwrap().to_bits(), 0);
        let maximum = expected_duplicate_fraction(MAX_MEAN_PAIRS_PER_MOLECULE);
        assert!(invert_duplicate_fraction(maximum).is_ok());
        let error = invert_duplicate_fraction(0.99).unwrap_err();
        assert!(error.contains("no es alcanzable"), "{error}");
        for bad in [-0.1, 1.0, f64::NAN] {
            assert!(invert_duplicate_fraction(bad).is_err(), "{bad}");
        }
    }

    /// Enumeración exhaustiva de los caminos del proceso de ramificación,
    /// escrita aparte: cada copia se copia o no por su cuenta.
    fn enumerate_paths(cycles: u32, efficiency: f64, states: usize) -> Vec<f64> {
        fn walk(copies: usize, remaining: u32, weight: f64, e: f64, totals: &mut Vec<f64>) {
            if remaining == 0 {
                totals[copies - 1] += weight;
                return;
            }
            for mask in 0_u32..(1 << copies) {
                let replicated = mask.count_ones() as usize;
                let path = e.powi(replicated as i32) * (1.0 - e).powi((copies - replicated) as i32);
                walk(copies + replicated, remaining - 1, weight * path, e, totals);
            }
        }
        let mut totals = vec![0.0; states];
        walk(1, cycles, 1.0, efficiency, &mut totals);
        totals
    }

    #[test]
    fn the_early_copies_match_a_path_enumeration_and_are_size_biased() {
        let distribution = early_copy_distribution(3, 0.5);
        let enumerated = enumerate_paths(3, 0.5, 8);
        for (computed, hand) in distribution.iter().zip(&enumerated) {
            assert!((computed - hand).abs() < 1e-12);
        }
        assert!(distribution.iter().filter(|p| **p > 1e-12).count() > 3);
        let first: f64 = (1..=8).map(|z| z as f64 * enumerated[z - 1]).sum();
        let second: f64 = (1..=8).map(|z| (z * z) as f64 * enumerated[z - 1]).sum();
        let biased = size_biased(&distribution);
        let mean: f64 = (1..=8).map(|z| z as f64 * biased[z - 1]).sum();
        assert!((mean - second / first).abs() < 1e-12 && mean > first);
        assert!((first - mean_early_copies(3, 0.5)).abs() < 1e-12);
        assert_eq!(early_copy_distribution(0, 0.9), [1.0]);
    }

    /// Los pesos coinciden con los calculados a mano y el último recoge toda
    /// la cola: sin pinzar valdría 0,000 964 67.
    #[test]
    fn the_family_size_weights_are_a_clamped_zero_truncated_poisson() {
        let mut weights = [0.0; 4];
        family_size_weights(0.3, &mut weights);
        let hand = [
            0.857_488_774_053_024_8,
            0.128_623_316_107_953_72,
            0.012_862_331_610_795_37,
        ];
        for (computed, expected) in weights.iter().zip(hand) {
            assert!((computed - expected).abs() < 1e-15);
        }
        let tail = 1.0 - hand.iter().sum::<f64>();
        assert!((weights[3] - tail).abs() < 1e-15);
        assert!((weights[3] - 0.000_964_674_870_809_652_7).abs() > 1e-6);
        family_size_weights(0.0, &mut weights);
        assert_eq!(weights, [1.0, 0.0, 0.0, 0.0]);
    }

    #[test]
    fn the_composition_factor_is_exactly_one_with_a_neutral_curve() {
        let neutral = GcCurve::default();
        assert!(neutral.is_neutral());
        assert_eq!(composition_factor(0.9, neutral.evaluate(0.73), 10), 1.0);
        let curve = GcCurve::new(vec![(0.0, 0.5), (0.5, 1.0), (1.0, 0.5)]).unwrap();
        assert_eq!(curve.evaluate(0.25), 0.75);
        assert_eq!(curve.evaluate(0.5), 1.0);
        let factor = composition_factor(1.0, 0.5, 2);
        assert!((factor - 0.5625).abs() < 1e-15, "{factor}");
        assert_eq!(gc_fraction(b"GCATNN"), 0.5);
        assert_eq!(gc_fraction(b"NNN"), 1.0);
        assert!(GcCurve::new(vec![(0.0, 1.0)]).is_err());
        assert!(GcCurve::new(vec![(0.5, 1.0), (0.5, 0.9)]).is_err());
        assert!(GcCurve::new(vec![(0.0, 0.0), (1.0, 1.0)]).is_err());
    }

    /// Las seis probabilidades por ciclo, a mano desde las dos columnas, y la
    /// composición con la parte de base cierra exactamente en la columna con
    /// PCR, a cualquier longitud de tirada. Usar la columna con PCR como si
    /// fuera el incremento la sobrepasaría.
    #[test]
    fn the_per_cycle_probability_composes_back_to_the_pcr_column() {
        let model = PcrModel::new(0.1, 10, 0.9, None, GcCurve::default(), None).unwrap();
        for index in 0..6 {
            let increment = 1.0 - (1.0 - PCR_RATES[index]) / (1.0 - PCR_FREE_RATES[index]);
            let hand = 1.0 - (1.0 - increment).powf(0.1);
            let computed = model.per_cycle_at_reference()[index];
            assert!((computed - hand).abs() < 1e-14, "{index}");
        }
        for (length, units) in [(1, 15), (1, 7), (2, 17), (2, 6), (3, 9)] {
            let factor = crate::stutter::tract_length_factor(length, units);
            let p = model.clonal_probability(length, units);
            let accumulated = 1.0 - libm::pow(1.0 - p, 10.0);
            let base = PCR_FREE_RATES[length - 1] * factor;
            let composed = 1.0 - (1.0 - base) * (1.0 - accumulated);
            let target = PCR_RATES[length - 1] * factor;
            assert!(
                (composed - target).abs() / target < 1e-9,
                "{length} {units}"
            );
            let naive = 1.0 - (1.0 - base) * (1.0 - target);
            assert!(naive > target * 1.001);
        }
    }

    /// **Caso límite 46**: el multiplicador de homopolímeros va de 1 a 37.
    /// Con 1 la PCR no añade tartamudeo al homopolímero: probabilidad por
    /// ciclo cero exacta, a cualquier longitud de tirada, y las demás
    /// longitudes de motivo no cambian. Con 37, la columna es 0,999.
    #[test]
    fn the_homopolymer_fold_spans_one_to_thirty_seven() {
        let model = |fold| PcrModel::new(0.1, 10, 0.9, None, GcCurve::default(), fold);
        let one = model(Some(1.0)).unwrap();
        for units in [3, 5, 10, 15, 40] {
            assert_eq!(one.clonal_probability(1, units).to_bits(), 0, "{units}");
        }
        let gymrek = model(None).unwrap();
        assert!(gymrek.clonal_probability(1, 15) > 0.0);
        for length in 2..=6 {
            assert_eq!(
                one.clonal_probability(length, 12),
                gymrek.clonal_probability(length, 12)
            );
        }
        let top = model(Some(37.0)).unwrap();
        assert!((top.with_pcr[0] - 0.999).abs() < 1e-12);
        let fold = model(Some(2.5)).unwrap();
        assert!((fold.with_pcr[0] - 0.0675).abs() < 1e-15);
        for bad in [0.99, 37.01, f64::NAN, f64::INFINITY] {
            let error = model(Some(bad)).unwrap_err();
            assert!(error.contains("homopolymer_pcr_fold"), "{bad}: {error}");
        }
    }

    #[test]
    fn invalid_pcr_parameters_are_rejected() {
        let neutral = GcCurve::default;
        assert!(PcrModel::new(0.1, 0, 0.9, None, neutral(), None).is_err());
        assert!(PcrModel::new(0.1, 31, 0.9, None, neutral(), None).is_err());
        assert!(PcrModel::new(0.1, 10, 0.0, None, neutral(), None).is_err());
        assert!(PcrModel::new(0.1, 10, 1.1, None, neutral(), None).is_err());
        assert!(PcrModel::new(0.1, 10, 0.9, Some(7), neutral(), None).is_err());
        assert!(PcrModel::new(0.1, 2, 0.9, Some(3), neutral(), None).is_err());
        assert_eq!(
            PcrModel::new(0.1, 2, 0.9, None, neutral(), None)
                .unwrap()
                .early_cycles,
            2
        );
    }

    fn tract(index: usize, run_units: usize, motif_length: usize, p: f64) -> LineageTract {
        LineageTract {
            index,
            run_units,
            motif_length,
            probability_bits: p.to_bits(),
        }
    }

    /// Fixture **saturado**: resbalón seguro en cada ciclo y un solo paso con
    /// peso (+1, sin gastar azar). Con la divergencia forzada al último ciclo,
    /// todas las copias heredan el linaje entero y muestran lo mismo; con la
    /// divergencia forzada a 0, ninguna hereda nada. Las dos juntas cazan una
    /// herencia que copie también los ciclos posteriores a la divergencia o
    /// que no herede.
    #[test]
    fn copies_inherit_their_parent_slips_up_to_the_divergence_cycle() {
        let weights = [0.0, 0.0, 0.0, 1.0];
        let tracts = [tract(0, 10, 2, 1.0)];
        // Divergencia en el último ciclo (3): hereda los tres.
        let mut stats = PcrStats::default();
        let mut rng = RootSeed::from_bytes([5; 32]).stream("lineage", &[]);
        let lineage = resolve_lineage(
            &mut rng,
            6,
            &[0.0, 0.0, 0.0, 1.0],
            3,
            &tracts,
            &weights,
            400,
            150,
            &mut stats,
        );
        assert_eq!(lineage.net, [3; 6]);
        assert_eq!(
            (stats.lineage_slips, stats.lineage_inherited_slips),
            (18, 15)
        );
        // Divergencia en 0: cada copia sortea sus tres ciclos.
        let mut stats = PcrStats::default();
        let lineage = resolve_lineage(
            &mut rng,
            6,
            &[1.0, 0.0, 0.0, 0.0],
            3,
            &tracts,
            &weights,
            400,
            150,
            &mut stats,
        );
        assert_eq!(lineage.net, [3; 6]);
        assert_eq!(
            (stats.lineage_slips, stats.lineage_inherited_slips),
            (18, 0)
        );
        // Divergencia en el ciclo 1 con resbalón imposible después: cada
        // copia hereda solo el primer ciclo de la copia 0 (que resbala en
        // los tres) y se queda en +1.
        let mut stats = PcrStats::default();
        let mut words = Vec::new();
        // Copia 0: tres Bernoulli con p = 0,5 que salen (palabra 0).
        words.extend([0, 0, 0]);
        for member in 1..4_u64 {
            // Progenitor (solo si hay más de un candidato) y dos Bernoulli
            // que no salen (palabra máxima).
            if member > 1 {
                words.push(3);
            }
            words.extend([u64::MAX, u64::MAX]);
        }
        let mut scripted = Scripted::new(&words);
        let lineage = resolve_lineage(
            &mut scripted,
            4,
            &[0.0, 1.0, 0.0, 0.0],
            3,
            &[tract(0, 10, 2, 0.5)],
            &weights,
            400,
            150,
            &mut stats,
        );
        assert_eq!(lineage.net, [3, 1, 1, 1]);
        assert_eq!(scripted.consumed, words.len());
        assert_eq!((stats.lineage_slips, stats.lineage_inherited_slips), (6, 3));
    }

    /// Las guardas miran el paso neto **acumulado**: con 4 unidades y solo
    /// el paso −3 con peso, el primer ciclo contrae a 1 y los siguientes ya
    /// no tienen paso viable; con la guarda sobre cada paso por separado la
    /// tirada se vaciaría.
    #[test]
    fn the_viability_guards_use_the_accumulated_net_step() {
        let mut stats = PcrStats::default();
        let lineage = resolve_lineage(
            &mut Scripted::new(&[]),
            1,
            &[0.0, 0.0, 0.0, 1.0],
            3,
            &[tract(7, 4, 2, 1.0)],
            &[1.0, 0.0, 0.0, 0.0],
            400,
            150,
            &mut stats,
        );
        assert_eq!(lineage.tracts, [7]);
        assert_eq!(lineage.member(0), Some(&[-3_i64][..]));
        assert_eq!(stats.lineage_slips, 1);
    }

    /// Caso límite 47, a esta altura: sin tractos no hay linaje ni se gasta
    /// azar, aunque la familia tenga varias copias.
    #[test]
    fn a_family_without_tracts_has_no_lineage_and_spends_nothing() {
        let mut stats = PcrStats::default();
        let lineage = resolve_lineage(
            &mut Scripted::new(&[]),
            5,
            &divergence_weights(10, 0.9),
            10,
            &[],
            &[0.05, 0.15, 0.6, 0.2],
            400,
            150,
            &mut stats,
        );
        assert_eq!(lineage, Lineage::default());
        assert_eq!(lineage.member(3), None);
        assert_eq!(stats, PcrStats::default());
    }

    /// `P(d = j) = (1 − q)·q^j` con `q = 1/(1 + e)` y la cola en `d = c`.
    /// Con `e = 0,5`, `q = 2/3`: 1/3, 2/9, 4/27 y 8/27. (Con `e = 1` las dos
    /// lecturas de la fórmula, `q` y `1 − q`, coinciden y no discriminan.)
    #[test]
    fn divergence_weights_keep_the_tail_in_the_last_cycle() {
        let weights = divergence_weights(3, 0.5);
        for (computed, expected) in
            weights
                .iter()
                .zip([1.0 / 3.0, 2.0 / 9.0, 4.0 / 27.0, 8.0 / 27.0])
        {
            assert!((computed - expected).abs() < 1e-15, "{weights:?}");
        }
    }

    /// La otra mitad de la guarda acumulada: la molécula no puede quedar más
    /// corta que una lectura **contando los pasos ya dados**. Molécula de 157
    /// bases, lectura de 150, `(CA)×10`, resbalón seguro y solo el paso −1:
    /// tres contracciones la dejan en 151 y la cuarta (149) ya no cabe,
    /// aunque la tirada aún tenga unidades. Con la longitud original como
    /// guarda, los seis ciclos contraerían.
    #[test]
    fn the_length_guard_uses_the_accumulated_molecule_length() {
        let mut stats = PcrStats::default();
        let lineage = resolve_lineage(
            &mut Scripted::new(&[]),
            1,
            &[0.0; 7],
            6,
            &[tract(0, 10, 2, 1.0)],
            &[0.0, 0.0, 1.0, 0.0],
            157,
            150,
            &mut stats,
        );
        assert_eq!(lineage.net, [-3]);
        assert_eq!(stats.lineage_slips, 3);
    }
}
