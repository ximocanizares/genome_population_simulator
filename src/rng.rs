//! Semilla raíz, subsemillas por ámbito y primitivas de muestreo.
//!
//! La semilla raíz tiene 256 bits y se escribe con 64 cifras hexadecimales.
//! Cada ámbito con nombre (la referencia, un individuo, sus lecturas, un sitio
//! de la matriz…) deriva su propia subsemilla con BLAKE3 y la usa como semilla
//! de un ChaCha12 local, de modo que el azar de un ámbito no depende de cuántos
//! hilos haya ni del orden en que se recorran los demás. No hay catálogos
//! congelados: el nombre del ámbito y sus componentes son la identidad.
//!
//! Las primitivas (uniforme abierto, Poisson, categórica, uniformes lineal y
//! logarítmico) se trasplantan de `src/randomness.rs` de la etiqueta
//! `v0.2.0-alfa-f5`, con sus pruebas de vectores fijos.

use rand_chacha::ChaCha12Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

/// Contexto de derivación de BLAKE3; cambiarlo cambia todas las salidas.
const DERIVATION_CONTEXT: &str = "gps funcion-1 subseed v1";

/// Algoritmo de los flujos locales, que `scenario.json` publica.
pub const RANDOM_ALGORITHM: &str = "ChaCha12";

/// Semilla raíz de 256 bits.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct RootSeed([u8; 32]);

impl RootSeed {
    /// Lee 64 cifras hexadecimales (mayúsculas o minúsculas).
    pub fn parse(text: &str) -> Result<Self, String> {
        let bytes = text.as_bytes();
        if bytes.len() != 64 || !bytes.iter().all(u8::is_ascii_hexdigit) {
            return Err(format!(
                "la semilla debe tener exactamente 64 cifras hexadecimales; se recibió «{text}»"
            ));
        }
        let mut seed = [0_u8; 32];
        for (slot, pair) in seed.iter_mut().zip(bytes.chunks_exact(2)) {
            *slot = (nibble(pair[0]) << 4) | nibble(pair[1]);
        }
        Ok(Self(seed))
    }

    #[must_use]
    pub const fn from_bytes(bytes: [u8; 32]) -> Self {
        Self(bytes)
    }

    /// Las 64 cifras en minúscula.
    #[must_use]
    pub fn to_hex(self) -> String {
        self.0.iter().map(|byte| format!("{byte:02x}")).collect()
    }

    /// El flujo local del ámbito `scope` con sus componentes, en orden.
    ///
    /// La materia de la derivación codifica el nombre y cada componente con
    /// su longitud delante, de modo que `("a", "bc")` y `("ab", "c")` nunca
    /// coinciden.
    #[must_use]
    pub fn stream(self, scope: &str, components: &[&str]) -> LocalRng {
        let mut material = Vec::with_capacity(64 + scope.len());
        material.extend_from_slice(&self.0);
        push_prefixed(&mut material, scope.as_bytes());
        material.extend_from_slice(&(components.len() as u64).to_be_bytes());
        for component in components {
            push_prefixed(&mut material, component.as_bytes());
        }
        LocalRng(ChaCha12Rng::from_seed(blake3::derive_key(
            DERIVATION_CONTEXT,
            &material,
        )))
    }
}

fn push_prefixed(material: &mut Vec<u8>, bytes: &[u8]) {
    material.extend_from_slice(&(bytes.len() as u64).to_be_bytes());
    material.extend_from_slice(bytes);
}

fn nibble(digit: u8) -> u8 {
    match digit {
        b'0'..=b'9' => digit - b'0',
        b'a'..=b'f' => digit - b'a' + 10,
        _ => digit - b'A' + 10,
    }
}

/// Fuente de palabras de 64 bits. Las pruebas la sustituyen por una lista
/// fija para comprobar valores y consumo exactos.
pub trait WordSource {
    fn next_word(&mut self) -> u64;
}

/// Flujo ChaCha12 de un ámbito.
#[derive(Debug)]
pub struct LocalRng(ChaCha12Rng);

impl WordSource for LocalRng {
    fn next_word(&mut self) -> u64 {
        self.0.next_u64()
    }
}

/// Uniforme en `(0, 1)` abierto por los dos lados, con 52 bits y un
/// semiintervalo de desplazamiento: nunca devuelve 0 ni 1.
pub fn open_unit(rng: &mut impl WordSource) -> f64 {
    (((rng.next_word() >> 12) as f64) + 0.5) * (1.0 / 4_503_599_627_370_496.0)
}

/// Entero uniforme en `0..n`, por rechazo sin sesgo. `n` debe ser positivo.
pub fn uniform_below(rng: &mut impl WordSource, n: u64) -> u64 {
    assert!(n > 0, "uniform_below needs a positive bound");
    if n == 1 {
        return 0;
    }
    let threshold = n.wrapping_neg() % n;
    loop {
        let value = rng.next_word();
        if value >= threshold {
            return value % n;
        }
    }
}

/// Suma compensada de Neumaier.
#[must_use]
pub fn neumaier_sum(values: impl IntoIterator<Item = f64>) -> f64 {
    let mut sum = 0.0;
    let mut correction = 0.0;
    for value in values {
        let next = sum + value;
        if sum.abs() >= value.abs() {
            correction += (sum - next) + value;
        } else {
            correction += (value - next) + sum;
        }
        sum = next;
    }
    sum + correction
}

/// Índice sorteado con probabilidad proporcional a `weights`, que deben ser
/// finitos, no negativos y con suma positiva (lo comprueba quien los
/// construye). Con un solo peso positivo no consume azar.
pub fn categorical(rng: &mut impl WordSource, weights: &[f64]) -> usize {
    let positives = weights.iter().filter(|weight| **weight > 0.0).count();
    if positives == 1 {
        return weights
            .iter()
            .position(|weight| *weight > 0.0)
            .expect("one positive weight");
    }
    let total = neumaier_sum(weights.iter().copied());
    let target = open_unit(rng) * total;
    let mut cumulative = 0.0;
    let mut last_positive = 0;
    for (index, weight) in weights.iter().enumerate() {
        if *weight > 0.0 {
            last_positive = index;
        }
        cumulative += weight;
        if cumulative > target {
            return index;
        }
    }
    last_positive
}

/// Uniforme en `[min, max)` con `0 ≤ min < max ≤ 1`; nunca devuelve 0.
pub fn linear_uniform(rng: &mut impl WordSource, min: f64, max: f64) -> f64 {
    let mut value = min + open_unit(rng) * (max - min);
    if value >= max {
        value = f64::from_bits(max.to_bits() - 1);
    }
    if value == 0.0 {
        value = f64::from_bits(1);
    }
    value
}

/// Log-uniforme en `[min, max)` con `0 < min < max ≤ 1`.
pub fn log_uniform(rng: &mut impl WordSource, min: f64, max: f64) -> f64 {
    let mut value = libm::exp(libm::log(min) + open_unit(rng) * (libm::log(max) - libm::log(min)));
    if value >= max {
        value = f64::from_bits(max.to_bits() - 1);
    }
    if value < min {
        value = min;
    }
    value
}

/// **Beta(`a0`, `b0`)**, con `a0` y `b0` positivos y `a0 + b0` finito, por
/// el algoritmo de Cheng (1978, *Communications of the ACM* 21, 317–322):
/// la variante BB si los dos pasan de 1 y la BC si no (F1-IND-07). Cada
/// intento gasta dos uniformes de `rng`; cuántos intentos hacen falta
/// depende de los rechazos. Las constantes son las que publica el artículo
/// (las mismas que usa `rbeta` de R).
///
/// `W = a × e^V` se acota en el mayor `f64` finito cuando desborda, como en
/// `rbeta` de R: con `a0` o `b0` diminutos (desviación cerca de su máximo),
/// `V` puede pasar de 709 y sin la cota saldría `∞ / ∞ = NaN`. Con ella, el
/// resultado está siempre en `[0, 1]` y nunca es `NaN`; puede ser 0 o 1
/// exactos.
///
/// **Límite de precisión** (revisión de la entrega 16): con `a0` y `b0` por
/// encima de unos 10¹⁵ (desviación por debajo de unas 10⁻⁸), `a + r − w`
/// de la variante BB resta números de ese orden y el resultado es ruido de
/// redondeo: la aceptación queda casi al azar y la desviación realizada
/// puede pasar de la pedida hasta un 28 %. Termina y sigue en `[0, 1]`.
pub fn beta(rng: &mut impl WordSource, a0: f64, b0: f64) -> f64 {
    // ln 4 y 1 + ln 5, tal como los imprime Cheng.
    const LN_4: f64 = 1.386_294_4;
    const ONE_PLUS_LN_5: f64 = 2.609_438;
    let w_of = |a: f64, v: f64| {
        let w = a * libm::exp(v);
        if w.is_finite() { w } else { f64::MAX }
    };
    if a0.min(b0) > 1.0 {
        // Algoritmo BB: `a` es el menor de los dos parámetros.
        let (a, b) = (a0.min(b0), a0.max(b0));
        let alpha = a + b;
        // `√((α − 2) / (2ab − α))`, con numerador y denominador divididos
        // por `α`: así `2ab` no desborda con parámetros enormes (con `ν` de
        // 10³⁰⁰, una `sd` de 10⁻¹⁵⁰), donde saldría `β = 0` y `NaN` sin fin.
        let beta = libm::sqrt((1.0 - 2.0 / alpha) / (2.0 * a * (b / alpha) - 1.0));
        let gamma = a + 1.0 / beta;
        let w = loop {
            let u1 = open_unit(rng);
            let u2 = open_unit(rng);
            let v = beta * libm::log(u1 / (1.0 - u1));
            let w = w_of(a, v);
            let z = u1 * u1 * u2;
            let r = gamma * v - LN_4;
            let s = a + r - w;
            if s + ONE_PLUS_LN_5 >= 5.0 * z {
                break w;
            }
            let t = libm::log(z);
            if s > t || r + alpha * libm::log(alpha / (b + w)) >= t {
                break w;
            }
        };
        if a == a0 { w / (b + w) } else { b / (b + w) }
    } else {
        // Algoritmo BC: `a` es el mayor de los dos parámetros.
        let (a, b) = (a0.max(b0), a0.min(b0));
        let alpha = a + b;
        let beta = 1.0 / b;
        let delta = 1.0 + a - b;
        let k1 = delta * (0.013_888_9 + 0.041_666_7 * b) / (a * beta - 0.777_778);
        let k2 = 0.25 + (0.5 + 0.25 / delta) * b;
        let w = loop {
            let u1 = open_unit(rng);
            let u2 = open_unit(rng);
            let z = if u1 < 0.5 {
                let y = u1 * u2;
                let z = u1 * y;
                if 0.25 * u2 + z - y >= k1 {
                    continue;
                }
                z
            } else {
                let z = u1 * u1 * u2;
                if z <= 0.25 {
                    break w_of(a, beta * libm::log(u1 / (1.0 - u1)));
                }
                if z >= k2 {
                    continue;
                }
                z
            };
            let v = beta * libm::log(u1 / (1.0 - u1));
            let w = w_of(a, v);
            if alpha * (libm::log(alpha / (b + w)) + v) - LN_4 >= libm::log(z) {
                break w;
            }
        };
        if a == a0 { w / (b + w) } else { b / (b + w) }
    }
}

/// Ensayo de Bernoulli (`bernoulli-v1` del programa viejo): con probabilidad
/// 0 o 1 no consume azar; si no, una palabra, comparada con `p × 2^53`.
pub fn bernoulli(rng: &mut impl WordSource, probability: f64) -> bool {
    if probability <= 0.0 || probability.is_nan() {
        return false;
    }
    if probability >= 1.0 {
        return true;
    }
    ((rng.next_word() >> 11) as f64) < probability * 9_007_199_254_740_992.0
}

/// Fisher-Yates completo.
pub fn shuffle<T>(rng: &mut impl WordSource, values: &mut [T]) {
    for index in (1..values.len()).rev() {
        let other = uniform_below(rng, (index + 1) as u64) as usize;
        values.swap(index, other);
    }
}

/// La media de Poisson más alta que se admite (2^52).
pub const POISSON_MAX_LAMBDA: f64 = 4_503_599_627_370_496.0;

/// Recuento de Poisson `poisson-count-v1`: Knuth por debajo de 10 y PTRS de
/// Hörmann desde 10, con la matemática de `libm`. Un candidato negativo del
/// PTRS se rechaza y se repite (no es un error).
pub fn poisson(rng: &mut impl WordSource, lambda: f64) -> Result<u64, String> {
    poisson_with_override(rng, lambda, None)
}

fn poisson_with_override(
    rng: &mut impl WordSource,
    lambda: f64,
    candidate_override: Option<f64>,
) -> Result<u64, String> {
    if !lambda.is_finite() || !(0.0..=POISSON_MAX_LAMBDA).contains(&lambda) {
        return Err(format!(
            "la media de Poisson debe ser finita y estar en [0, 2^52]; se recibió {lambda}"
        ));
    }
    if lambda == 0.0 {
        return Ok(0);
    }
    if lambda < 10.0 {
        let threshold = libm::exp(-lambda);
        let mut product = 1.0;
        let mut count = 0_u64;
        loop {
            product *= open_unit(rng);
            if product <= threshold {
                return Ok(count);
            }
            count += 1;
        }
    }
    let sqrt_lambda = libm::sqrt(lambda);
    let b = 0.931 + 2.53 * sqrt_lambda;
    let a = -0.059 + 0.02483 * b;
    let inverse_alpha = 1.1239 + 1.1328 / (b - 3.4);
    let vr = 0.9277 - 3.6224 / (b - 2.0);
    let log_lambda = libm::log(lambda);
    loop {
        let u = open_unit(rng) - 0.5;
        let v = open_unit(rng);
        let us = 0.5 - u.abs();
        let candidate = candidate_override
            .unwrap_or_else(|| libm::floor((2.0 * a / us + b) * u + lambda + 0.43));
        if candidate.is_nan() || candidate > 9_007_199_254_740_991.0 {
            return Err("el sorteo de Poisson produjo un candidato no numérico".to_owned());
        }
        if candidate < 0.0 {
            if candidate_override.is_some() {
                return Err("candidato forzado negativo".to_owned());
            }
            continue;
        }
        if us >= 0.07 && v <= vr {
            return Ok(candidate as u64);
        }
        if us < 0.013 && v > us {
            continue;
        }
        let left = libm::log(v * inverse_alpha / (a / (us * us) + b));
        let right = -lambda + candidate * log_lambda - libm::lgamma(candidate + 1.0);
        if left <= right {
            return Ok(candidate as u64);
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Fuente con palabras fijas que cuenta cuántas se consumen.
    pub(crate) struct Scripted {
        words: Vec<u64>,
        pub(crate) consumed: usize,
    }

    impl Scripted {
        pub(crate) fn new(words: &[u64]) -> Self {
            Self {
                words: words.to_vec(),
                consumed: 0,
            }
        }
    }

    impl WordSource for Scripted {
        fn next_word(&mut self) -> u64 {
            let word = self.words[self.consumed];
            self.consumed += 1;
            word
        }
    }

    #[test]
    fn seeds_parse_both_cases_and_reject_other_lengths() {
        let lower = "5eed00000000000000000000000000000000000000000000000000000000f001";
        let seed = RootSeed::parse(lower).unwrap();
        assert_eq!(seed.to_hex(), lower);
        assert_eq!(RootSeed::parse(&lower.to_uppercase()).unwrap(), seed);
        assert!(RootSeed::parse(&lower[1..]).is_err());
        assert!(RootSeed::parse(&format!("{}g", &lower[1..])).is_err());
    }

    #[test]
    fn scopes_are_separated_by_length_prefixes() {
        let seed = RootSeed::from_bytes([7; 32]);
        let mut a = seed.stream("x", &["ab", "c"]);
        let mut b = seed.stream("x", &["a", "bc"]);
        let mut c = seed.stream("x", &["ab", "c"]);
        let first = a.next_word();
        assert_ne!(first, b.next_word());
        assert_eq!(first, c.next_word());
        assert_ne!(
            seed.stream("x", &[]).next_word(),
            seed.stream("y", &[]).next_word()
        );
    }

    #[test]
    fn categorical_uses_neumaier_total_for_adversarial_weights() {
        let weights = [1e16, 1.0, 1.0];
        assert_eq!(weights.iter().sum::<f64>(), 1e16);
        assert_eq!(neumaier_sum(weights), 10_000_000_000_000_002.0);
        let mut rng = Scripted::new(&[u64::MAX]);
        assert_eq!(categorical(&mut rng, &weights), 2);
        assert_eq!(rng.consumed, 1);
    }

    #[test]
    fn categorical_with_a_single_positive_weight_consumes_nothing() {
        let mut rng = Scripted::new(&[]);
        assert_eq!(categorical(&mut rng, &[0.0, 0.3, 0.0]), 1);
        assert_eq!(rng.consumed, 0);
    }

    #[test]
    fn poisson_frozen_boundary_vectors_have_exact_output_and_consumption() {
        for lambda in [f64::from_bits(1), 10.0_f64.next_down(), 1.0, 5.0] {
            let mut rng = Scripted::new(&[0]);
            assert_eq!(poisson(&mut rng, lambda), Ok(0));
            assert_eq!(rng.consumed, 1, "lambda={lambda}");
        }
        for lambda in [
            10.0,
            100.0,
            POISSON_MAX_LAMBDA.next_down(),
            POISSON_MAX_LAMBDA,
        ] {
            let mut rng = Scripted::new(&[1 << 63, 0]);
            let expected = if lambda == POISSON_MAX_LAMBDA.next_down() {
                4_503_599_627_370_496
            } else {
                lambda as u64
            };
            assert_eq!(poisson(&mut rng, lambda), Ok(expected));
            assert_eq!(rng.consumed, 2, "lambda={lambda}");
        }
        assert!(poisson(&mut Scripted::new(&[]), -1.0).is_err());
        assert!(poisson(&mut Scripted::new(&[]), f64::NAN).is_err());
        assert_eq!(poisson(&mut Scripted::new(&[]), 0.0), Ok(0));
    }

    #[test]
    fn ptrs_ordinary_rejection_then_acceptance_consumes_four_words() {
        let mut rng = Scripted::new(&[1 << 63, u64::MAX, 1 << 63, 0]);
        assert_eq!(poisson(&mut rng, 10.0), Ok(10));
        assert_eq!(rng.consumed, 4);
    }

    /// Un candidato negativo del PTRS se rechaza y se repite. Con media 10 el
    /// primer uniforme vale 0,02 y el candidato sale −2; la segunda pareja
    /// acepta por el camino corto y devuelve 10. Muere contra la versión que
    /// devolvía error en vez de repetir.
    #[test]
    fn ptrs_negative_candidate_is_rejected_and_retried_instead_of_failing() {
        let negative_word = (((0.02_f64 * 4_503_599_627_370_496.0) - 0.5) as u64) << 12;
        let mut rng = Scripted::new(&[negative_word, 1 << 62, 1 << 63, 0]);
        assert_eq!(poisson(&mut rng, 10.0), Ok(10));
        assert_eq!(rng.consumed, 4);
    }

    #[test]
    fn ptrs_out_of_domain_candidate_fails_after_its_two_uniforms() {
        let mut rng = Scripted::new(&[1 << 63, 1 << 63]);
        assert!(poisson_with_override(&mut rng, 10.0, Some(f64::NAN)).is_err());
        assert_eq!(rng.consumed, 2);
    }

    #[test]
    fn poisson_mean_and_variance_match_lambda() {
        let seed = RootSeed::from_bytes([3; 32]);
        for lambda in [0.7, 4.0, 12.5, 300.0] {
            let mut rng = seed.stream("poisson-test", &[&lambda.to_string()]);
            let draws = 40_000;
            let values: Vec<f64> = (0..draws)
                .map(|_| poisson(&mut rng, lambda).unwrap() as f64)
                .collect();
            let mean = values.iter().sum::<f64>() / f64::from(draws);
            let variance =
                values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / f64::from(draws - 1);
            let tolerance = 5.0 * (lambda / f64::from(draws)).sqrt();
            assert!(
                (mean - lambda).abs() < tolerance,
                "lambda={lambda} mean={mean}"
            );
            assert!(
                (variance / lambda - 1.0).abs() < 0.05,
                "lambda={lambda} variance={variance}"
            );
        }
    }

    /// Las probabilidades exactas 0 y 1 no consumen azar (un sesgo extremo no
    /// puede desplazar el flujo); una intermedia consume una palabra.
    #[test]
    fn bernoulli_consumes_nothing_at_zero_and_one() {
        let mut rng = Scripted::new(&[]);
        assert!(!bernoulli(&mut rng, 0.0));
        assert!(bernoulli(&mut rng, 1.0));
        assert_eq!(rng.consumed, 0);
        let mut rng = Scripted::new(&[0, u64::MAX]);
        assert!(bernoulli(&mut rng, 0.5));
        assert!(!bernoulli(&mut rng, 0.5));
        assert_eq!(rng.consumed, 2);
    }

    #[test]
    fn uniforms_stay_inside_their_intervals() {
        let mut low = Scripted::new(&[0, 0]);
        assert!(linear_uniform(&mut low, 0.0, 0.5) > 0.0);
        assert!(log_uniform(&mut low, 0.001, 0.5) >= 0.001);
        let mut high = Scripted::new(&[u64::MAX, u64::MAX]);
        assert!(linear_uniform(&mut high, 0.05, 1.0) < 1.0);
        assert!(log_uniform(&mut high, 0.001, 0.5) < 0.5);
        // Con n = 3 el umbral de rechazo es 2^64 mod 3 = 1: la palabra 0 se
        // rechaza y se repite.
        let mut rng = Scripted::new(&[0, 5]);
        assert_eq!(uniform_below(&mut rng, 3), 2);
        assert_eq!(rng.consumed, 2);
    }
}
