//! Estadísticos de los fundadores contra lo esperado (entrega 19, V2-VAL-02,
//! y el ligamiento entre secuencias de V2-VAL-03).
//!
//! Todos se calculan sobre **la verdad de gps** (`truth.vcf.gz`), con
//! semillas fijas, y cada uno debe fallar si se multiplica por 2 la tasa que
//! mide. Junto a cada prueba: la cifra esperada, la tolerancia y la tasa de
//! falsa alarma, es decir, la probabilidad de que la prueba falle con un gps
//! correcto y otra semilla. Las desviaciones típicas que fijan esas tasas se
//! midieron el 24/12/2026 con 200 réplicas simuladas directamente con msprime
//! (sin gps) de cada escenario de estas pruebas; la falsa alarma se da con la
//! aproximación normal.
//!
//! Los fundadores los genera `gps run` con `[founders]` (`generate_founders`,
//! en `tests/common/founders.rs`). Las desviaciones típicas se midieron con
//! un generador provisional equivalente, ya retirado, que llamaba a msprime
//! con los mismos parámetros y otras semillas; con `gps run` los
//! estadísticos de estas semillas siguen dentro de sus tolerancias (24/12/2026).

mod common;

use std::sync::OnceLock;

use common::founders::{
    FoundersCase, Sequence, generate_founders, read_truth, reference_sequences,
};
use common::workdir;

/// El escenario principal: diploide, 25 individuos (50 copias), N = 1000,
/// μ = 2,5·10⁻⁷ (θ = 4Nμ = 10⁻³ por base), r = 10⁻⁶ (ρ = 4Nr = 4·10⁻³ por
/// base), 50 secuencias de 10 kb. Muchas secuencias independientes y
/// recombinación dentro de cada una dan estadísticos con poca varianza.
fn main_case() -> FoundersCase {
    FoundersCase {
        ploidy: 2,
        individuals: 25,
        population_size: 1000.0,
        snp_rate: 2.5e-7,
        recombination_rate: 1e-6,
        sequences: 50,
        length: 10_000,
        seed: 190_201,
    }
}

/// La verdad del escenario principal, generada una sola vez para todas las
/// pruebas de este fichero.
fn main_truth() -> &'static (FoundersCase, Vec<Sequence>) {
    static TRUTH: OnceLock<(FoundersCase, Vec<Sequence>)> = OnceLock::new();
    TRUTH.get_or_init(|| {
        let case = main_case();
        let generated = generate_founders(&case, &workdir("founders_statistics_main"));
        let truth = read_truth(&generated.truth, case.ploidy);
        assert_eq!(
            truth.len(),
            case.sequences,
            "todas las secuencias tienen sitios"
        );
        (case, truth)
    })
}

/// a_n = Σ 1/i, de 1 a n − 1.
fn harmonic(n: usize) -> f64 {
    (1..n).map(|i| 1.0 / i as f64).sum()
}

/// Número de sitios de la verdad entre su esperanza de Watterson,
/// θ · L · a_n, con L la longitud total y n el número de copias.
fn watterson_ratio(case: &FoundersCase, truth: &[Sequence]) -> f64 {
    let sites: usize = truth.iter().map(|s| s.sites.len()).sum();
    let length = (case.sequences * case.length) as f64;
    sites as f64 / (case.theta() * length * harmonic(case.copies()))
}

/// **Sitios segregantes (Watterson).** Esperado: E[S] = θ · L · a_n (sitios
/// con varias mutaciones y descartes, del orden de 0,1 %, despreciables).
/// Medido en el escenario principal: S / E[S] = 1,000 con desviación típica
/// 0,030. Tolerancia: ±15 % (5 desviaciones; falsa alarma del orden de
/// 10⁻⁶). Con la tasa de mutación ×2, el cociente sale entre 1,92 y 2,02
/// (cinco semillas).
#[test]
fn segregating_sites_match_watterson() {
    let (case, truth) = main_truth();
    let ratio = watterson_ratio(case, truth);
    eprintln!("S / E[S] = {ratio:.4}");
    assert!((ratio - 1.0).abs() <= 0.15, "S / E[S] = {ratio:.4}");
}

/// **Espectro de frecuencias de una población de tamaño constante.** Con
/// alelos infinitos, el número esperado de alelos derivados que llevan `i`
/// copias es ξᵢ = θ · L / i, así que i · ξᵢ es θ · L en cada frecuencia. Se
/// estima θ · L en tres tramos del espectro, cada uno con la media de
/// i · ξᵢ: los únicos (i = 1), las frecuencias bajas e intermedias
/// (2 ≤ i ≤ n/2) y las altas (n/2 < i < n). Cada estimación, entre θ · L,
/// debe ser 1: falla con la tasa ×2 (las tres se doblan) y también si el
/// espectro se deforma, por ejemplo si se cambian derivado y ancestral (los
/// únicos pasarían a ser las frecuencias n − 1).
///
/// Medido en el escenario principal: medias 1,00, desviaciones típicas
/// 0,051 (únicos), 0,046 (intermedias) y 0,067 (altas). Tolerancia: ±35 %
/// en cada tramo (5,2 desviaciones o más; falsa alarma del orden de 10⁻⁷ en
/// el tramo más ancho). Con la tasa ×2, los tres tramos salen entre 1,85 y
/// 2,15 (cinco semillas).
#[test]
fn site_frequency_spectrum_matches_a_constant_population() {
    let (case, truth) = main_truth();
    let n = case.copies();
    let mut spectrum = vec![0usize; n + 1];
    for site in truth.iter().flat_map(|s| &s.sites) {
        for allele in 1..=site.alternates {
            let carriers = site
                .alleles
                .iter()
                .filter(|&&a| usize::from(a) == allele)
                .count();
            spectrum[carriers] += 1;
        }
    }
    assert_eq!(spectrum[0], 0, "alelo escrito sin copias");
    assert_eq!(spectrum[n], 0, "alelo derivado fijado");
    let theta_length = case.theta() * (case.sequences * case.length) as f64;
    let estimate = |range: std::ops::RangeInclusive<usize>| {
        let classes = range.clone().count() as f64;
        let sum: f64 = range.map(|i| (i * spectrum[i]) as f64).sum();
        sum / classes / theta_length
    };
    let bins = [
        ("únicos", estimate(1..=1)),
        ("intermedias", estimate(2..=n / 2)),
        ("altas", estimate(n / 2 + 1..=n - 1)),
    ];
    eprintln!("espectro, θ estimado / θ: {bins:?}");
    let outside: Vec<_> = bins
        .iter()
        .filter(|(_, value)| (value - 1.0).abs() > 0.35)
        .collect();
    assert!(outside.is_empty(), "tramos fuera: {outside:?}");
}

/// Los sitios bialélicos de una secuencia cuyo alelo derivado llevan entre
/// `min` y `n − min` copias, como vectores de 0 y 1 por copia.
fn biallelic(sequence: &Sequence, min: usize) -> Vec<(usize, Vec<f64>)> {
    let n = sequence.sites.first().map_or(0, |s| s.alleles.len());
    sequence
        .sites
        .iter()
        .filter(|site| site.alternates == 1)
        .filter_map(|site| {
            let carriers = site.alleles.iter().filter(|&&a| a == 1).count();
            (min <= carriers && carriers <= n - min).then(|| {
                let vector = site.alleles.iter().map(|&a| f64::from(a)).collect();
                (site.position, vector)
            })
        })
        .collect()
}

/// D y p(1 − p) q(1 − q) de dos sitios bialélicos.
fn linkage(x: &[f64], y: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let p = x.iter().sum::<f64>() / n;
    let q = y.iter().sum::<f64>() / n;
    let pq = x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>() / n;
    let d = pq - p * q;
    (d * d, p * (1.0 - p) * q * (1.0 - q))
}

/// Distancias, en bases, del tramo donde se mide la caída del ligamiento:
/// con ρ = 4 · 10⁻³ por base, de ρ = 2 a ρ = 8, donde el ligamiento cae
/// deprisa y más depende de la tasa.
const DECAY_DISTANCES: std::ops::Range<usize> = 500..2000;

/// Por secuencia, Σ D² y Σ p(1 − p) q(1 − q) sobre los pares de sitios
/// bialélicos no únicos (de 2 a n − 2 copias) a una distancia de
/// [`DECAY_DISTANCES`]. Su cociente acumulado es σ²_d, la medida de Ohta y
/// Kimura del ligamiento a esa distancia.
fn decay_terms(sequence: &Sequence) -> (f64, f64) {
    let sites = biallelic(sequence, 2);
    let (mut numerator, mut denominator) = (0.0, 0.0);
    for (i, (left, x)) in sites.iter().enumerate() {
        for (right, y) in &sites[i + 1..] {
            if DECAY_DISTANCES.contains(&(right - left)) {
                let (a, b) = linkage(x, y);
                numerator += a;
                denominator += b;
            }
        }
    }
    (numerator, denominator)
}

/// **Escala de la recombinación uniforme.** Se mide σ²_d, el ligamiento
/// entre sitios a 500–2000 bases ([`decay_terms`]), en la verdad de gps. No
/// hay una fórmula fiable para su valor con una muestra finita: la de Ohta y
/// Kimura, (10 + ρ) / (22 + 13ρ + ρ²), promediada sobre los pares del tramo,
/// da 0,145 donde msprime da 0,177, un 22 % menos, que son dos tercios del
/// efecto que hay que detectar (0,177 frente a 0,116). Así que lo esperado
/// sale de **300
/// secuencias simuladas directamente con msprime** con los mismos
/// parámetros por secuencia (`tests/founders/reference.py`). No es un
/// oráculo circular: la referencia no pasa por gps, y lo que se prueba es
/// que gps pasa a msprime la tasa que se le pide y conserva las copias.
///
/// La desviación típica de σ²_d con las 50 secuencias del escenario se
/// estima de la referencia por el método delta: con eᵢ = aᵢ − m · bᵢ por
/// secuencia (a y b, numerador y denominador; m, el cociente de la
/// referencia), sd = √(media de eᵢ² / 50) / media de bᵢ. Tolerancia:
/// |σ²_d − m| ≤ 4 sd (falsa alarma del orden de 10⁻⁴ con la aproximación
/// normal). Medido con 200 réplicas directas del escenario: σ²_d = 0,177
/// con desviación típica 0,010 (la del método delta sale 0,0097); con la
/// tasa ×2, 0,116 con desviación 0,006: en cinco semillas, z entre −6,5 y
/// −7,1. σ²_d apenas depende de la tasa de mutación (z entre −0,2 y −0,8 con
/// la tasa de mutación ×2), así que la prueba mide la recombinación.
#[test]
fn linkage_decays_with_distance_as_in_msprime_at_the_same_rate() {
    let (case, truth) = main_truth();
    let reference = reference_sequences(case, 300, 7_190_203);
    let terms: Vec<(f64, f64)> = reference.iter().map(decay_terms).collect();
    let expected = terms.iter().map(|t| t.0).sum::<f64>() / terms.iter().map(|t| t.1).sum::<f64>();
    let count = terms.len() as f64;
    let residual = terms
        .iter()
        .map(|(a, b)| (a - expected * b).powi(2))
        .sum::<f64>()
        / count;
    let mean_denominator = terms.iter().map(|t| t.1).sum::<f64>() / count;
    let sd = (residual / case.sequences as f64).sqrt() / mean_denominator;
    let (numerator, denominator) = truth
        .iter()
        .map(decay_terms)
        .fold((0.0, 0.0), |acc, t| (acc.0 + t.0, acc.1 + t.1));
    let observed = numerator / denominator;
    let z = (observed - expected) / sd;
    eprintln!("σ²_d = {observed:.4}; referencia {expected:.4} ± {sd:.4}; z = {z:.2}");
    assert!(
        z.abs() <= 4.0,
        "σ²_d = {observed:.4}, referencia {expected:.4} ± {sd:.4}, z = {z:.2}"
    );
}

/// **Escala de tiempo según la ploidía** (V2-FUN-05): θ = 2 · ploidía · N ·
/// μ. Un haploide y un tetraploide con el mismo N y la misma μ y 40 copias
/// cada uno (40 individuos y 10), 30 secuencias de 10 kb: el número de
/// sitios debe seguir a su θ, 5·10⁻⁴ y 2·10⁻³ por base. Si la escala de
/// tiempo fuera la de un diploide en los dos, el haploide tendría el doble
/// de sitios y el tetraploide la mitad. Medido: S / E[S] = 1,00 con
/// desviación típica 0,049 (haploide) y 0,023 (tetraploide). Tolerancia:
/// ±25 % (5,1 y 10,7 desviaciones; falsa alarma del orden de 10⁻⁶ en el
/// haploide). Con la escala de tiempo de un diploide en los dos, 1,97 a
/// 2,04 y 0,49 a 0,53 (cuatro semillas).
#[test]
fn diversity_scales_with_the_ploidy() {
    let mut ratios = Vec::new();
    for (ploidy, individuals, seed) in [(1u8, 40, 190_204u64), (4, 10, 190_205)] {
        let case = FoundersCase {
            ploidy,
            individuals,
            population_size: 1000.0,
            snp_rate: 2.5e-7,
            recombination_rate: 1e-6,
            sequences: 30,
            length: 10_000,
            seed,
        };
        let generated = generate_founders(
            &case,
            &workdir(&format!("founders_statistics_ploidy_{ploidy}")),
        );
        let truth = read_truth(&generated.truth, ploidy);
        ratios.push((ploidy, watterson_ratio(&case, &truth)));
    }
    eprintln!("ploidía y S / E[S]: {ratios:?}");
    let outside: Vec<_> = ratios
        .iter()
        .filter(|(_, ratio)| (ratio - 1.0).abs() > 0.25)
        .collect();
    assert!(outside.is_empty(), "fuera: {outside:?}");
}

/// **F alrededor de 0 sin autofecundación.** F = 1 − Hₒ / Hₑ, con Hₒ la
/// fracción de individuos heterocigotos de cada sitio y Hₑ = (1 − Σ pₐ²) ·
/// n / (n − 1), la probabilidad de que dos copias distintas tomadas al azar
/// difieran, sumadas sobre los sitios. Sin autofecundación, las copias de un
/// individuo son dos copias cualesquiera de la población y E[F] = 0. Medido:
/// media 0,000 y desviación típica 0,011. Tolerancia: |F| ≤ 0,05 (4,7
/// desviaciones; falsa alarma del orden de 10⁻⁶).
///
/// «La tasa ×2» no tiene sentido con una F de 0. Lo que la prueba detecta,
/// medido: la segunda copia igualada a la primera en una de cada diez
/// secuencias de cada individuo (F = 0,107) o en una de cada veinte (F =
/// 0,060, ya en el límite), y las copias agrupadas en individuos por su
/// orden en el primer árbol en vez de al azar (F = 0,45).
#[test]
fn inbreeding_is_near_zero_without_selfing() {
    let (case, truth) = main_truth();
    assert_eq!(case.ploidy, 2);
    let n = case.copies() as f64;
    let (mut observed, mut expected) = (0.0, 0.0);
    for site in truth.iter().flat_map(|s| &s.sites) {
        let heterozygous = site
            .alleles
            .chunks(2)
            .filter(|pair| pair[0] != pair[1])
            .count();
        observed += heterozygous as f64 / case.individuals as f64;
        let homozygosity: f64 = (0..=3u8)
            .map(|allele| {
                let p = site.alleles.iter().filter(|&&a| a == allele).count() as f64 / n;
                p * p
            })
            .sum();
        expected += (1.0 - homozygosity) * n / (n - 1.0);
    }
    let f = 1.0 - observed / expected;
    eprintln!("F = {f:.4}");
    assert!(f.abs() <= 0.05, "F = {f:.4}");
}

/// **Sin ligamiento entre secuencias distintas** (V2-FUN-04, V2-VAL-03). Para
/// dos sitios independientes, el r² de una muestra de n copias tiene
/// esperanza 1 / (n − 1). Se toma la media de r² sobre todos los pares de
/// sitios comunes (el derivado en un 20 a un 80 % de las copias) de
/// secuencias distintas, multiplicada por n − 1: debe ser 1. Medido: media
/// 0,999 y desviación típica 0,010. Tolerancia: ±0,10 (10 desviaciones;
/// falsa alarma despreciable). Con secuencias que comparten semilla, la
/// genealogía se repite y el ligamiento dentro de cada secuencia aparece
/// entre secuencias: 10,4 si todas la comparten, 8,5 si solo comparten la
/// de la genealogía y 1,20 si solo la comparten 25 parejas de las 1225.
#[test]
fn sites_on_different_sequences_are_unlinked() {
    let (case, truth) = main_truth();
    let n = case.copies();
    let common = (n as f64 * 0.2).ceil() as usize;
    let standardized: Vec<(usize, Vec<f64>)> = truth
        .iter()
        .enumerate()
        .flat_map(|(index, sequence)| {
            biallelic(sequence, common).into_iter().map(move |(_, x)| {
                let mean = x.iter().sum::<f64>() / n as f64;
                let centred: Vec<f64> = x.iter().map(|v| v - mean).collect();
                let norm = (centred.iter().map(|v| v * v).sum::<f64>() / n as f64).sqrt();
                (index, centred.iter().map(|v| v / norm).collect())
            })
        })
        .collect();
    let (mut sum, mut pairs) = (0.0, 0usize);
    for (i, (left_sequence, x)) in standardized.iter().enumerate() {
        for (right_sequence, y) in &standardized[i + 1..] {
            if left_sequence != right_sequence {
                let r = x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>() / n as f64;
                sum += r * r;
                pairs += 1;
            }
        }
    }
    assert!(pairs > 100_000, "solo {pairs} pares");
    let scaled = sum / pairs as f64 * (n - 1) as f64;
    eprintln!("(n − 1) · r² medio entre secuencias = {scaled:.4} ({pairs} pares)");
    assert!((scaled - 1.0).abs() <= 0.10, "(n − 1) · r² = {scaled:.4}");
}
