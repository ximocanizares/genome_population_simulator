//! Estadísticos de los fundadores contra lo esperado (entregas 19 y 20,
//! V2-VAL-02, y el ligamiento entre secuencias de V2-VAL-03).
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
//!
//! Los de dos poblaciones (entrega 20: diferenciación tras una separación y
//! sentido de la migración) se calibraron el 27/12/2026 con réplicas
//! simuladas directamente con msprime (sin gps), con los mismos modelos demes
//! y parámetros, y con `gps run` en cinco semillas; las cifras, junto a cada
//! prueba.
//!
//! El del punto caliente del mapa de recombinación (entrega 20) se calibró
//! el 27/12/2026 igual, con 200 réplicas directas con msprime y el mismo
//! `RateMap`; las cifras, junto a la prueba.
//!
//! Los tres de la autofecundación (entrega 21: F realizada, correlación de
//! la heterocigosis de un individuo entre secuencias y ligamiento de las
//! primeras copias) se calibraron el 27/12/2026 con réplicas simuladas
//! directamente con msprime (sin gps), con la recombinación ya multiplicada
//! por 1 − F y la autofecundación de la versión 2 reproducida en numpy (T
//! geométrica por individuo e igualación de la secuencia entera con
//! probabilidad 1 − (½)ᵀ), y las variantes defectuosas simuladas igual; las
//! cifras, junto a cada prueba. Valen con la de la entrega 28b, por tramos:
//! en estos escenarios una secuencia mide de 0,5 a 3 cM y casi ninguna
//! queda a medias (como mucho, un 1 % por cM). Con `gps run` se midieron de
//! nuevo el 02/01/2027, en cinco semillas. Los tramos y su distribución los
//! comprueba `tests/founders_selfing.rs`.

mod common;

use std::sync::OnceLock;

use common::founders::{
    CONSTANT_MODEL, FoundersCase, Sequence, breakpoints, founders_config, generate_founders,
    generate_with, generate_with_files, populations_config, read_truth, reference_sequences,
    with_map, with_selfing,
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

/// Las diferencias medias por pareja de copias, sumadas sobre los sitios,
/// de dos poblaciones: las copias `0..first` son de la primera y las demás,
/// de la segunda. Devuelve (dentro de la primera, dentro de la segunda,
/// entre las dos). En cada sitio, dos copias difieren si llevan alelos
/// distintos; con alelos infinitos y θ pequeña, es el número de mutaciones
/// entre ellas, y su esperanza es 2μ por el tiempo esperado hasta su
/// antepasado común, por base.
fn pairwise_diversity(truth: &[Sequence], first: usize) -> (f64, f64, f64) {
    let (mut first_within, mut second_within, mut between) = (0.0, 0.0, 0.0);
    for site in truth.iter().flat_map(|s| &s.sites) {
        let (one, two) = site.alleles.split_at(first);
        let count = |copies: &[u8]| {
            let mut counts = [0.0_f64; 4];
            for &allele in copies {
                counts[usize::from(allele)] += 1.0;
            }
            counts
        };
        let (a, b) = (count(one), count(two));
        let (na, nb) = (one.len() as f64, two.len() as f64);
        let same = |x: &[f64; 4], y: &[f64; 4]| x.iter().zip(y).map(|(p, q)| p * q).sum::<f64>();
        first_within += (na * na - same(&a, &a)) / (na * (na - 1.0));
        second_within += (nb * nb - same(&b, &b)) / (nb * (nb - 1.0));
        between += (na * nb - same(&a, &b)) / (na * nb);
    }
    (first_within, second_within, between)
}

/// Dos demes `A` y `B` de 1000 individuos que se separaron de un ancestro
/// de 1000 individuos hace `{{T}}` generaciones, sin migración.
const SPLIT_MODEL: &str = "\
time_units: generations
demes:
  - name: ANC
    epochs:
      - start_size: 1000
        end_time: {{T}}
  - name: A
    ancestors: [ANC]
    epochs:
      - start_size: 1000
  - name: B
    ancestors: [ANC]
    epochs:
      - start_size: 1000
";

/// El tiempo de separación que se pasa al modelo de la prueba, en
/// generaciones.
const SPLIT_TIME: f64 = 1000.0;

/// Lo esperado de π entre / π dentro − 1 con ese tiempo: T / 2N = 1000 /
/// 2000. Escrito aparte de [`SPLIT_TIME`] a propósito, para que doblar el
/// tiempo del modelo no doble también lo esperado.
const EXPECTED_DIFFERENTIATION: f64 = 0.5;

/// **Diferenciación entre dos poblaciones que se separaron** (V2-VAL-02,
/// entrega 20). Con dos demes de N individuos diploides que se separaron
/// hace T generaciones de un ancestro también de N, sin migración, dos
/// copias de la misma población tardan en media 2N generaciones en
/// encontrar su antepasado común (antes y después de la separación la tasa
/// es la misma, 1 / 2N, y no tiene memoria), y dos de poblaciones distintas,
/// T + 2N. Así que π entre / π dentro − 1 = T / 2N, con π dentro la media de
/// la diversidad por pareja de las dos poblaciones ([`pairwise_diversity`]);
/// es la Fst de Hudson escrita de otro modo, Fst = 1 − π dentro / π entre =
/// (T / 2N) / (1 + T / 2N). Con T = 1000 y N = 1000, se espera 0,5 (Fst =
/// 1/3).
///
/// Escenario: `B` (18 individuos) y `A` (12), en ese orden, θ = 4Nμ = 10⁻³
/// por base, r = 10⁻⁶ (ρ = 4Nr = 4·10⁻³ por base), 50 secuencias de 10 kb.
/// Calibración (27/12/2026): 200 réplicas directas con msprime, media 0,500
/// y desviación típica 0,029; con T × 2, media 1,006 (se espera 1,0),
/// desviación 0,049 y mínimo 0,90. Tolerancia: ±0,15 (5,3 desviaciones;
/// falsa alarma del orden de 10⁻⁷ con la aproximación normal). Con `gps
/// run`, en cinco semillas (esta y otras cuatro): 0,449, 0,517, 0,485, 0,496
/// y 0,480; con T × 2, de 0,895 a 0,996. Muere si el tiempo de separación
/// del modelo se dobla (comprobado: 0,895 con esta semilla), si la
/// petición al ayudante muestrea una sola población (0,003) o si las
/// columnas de gps no son de la población que dice la configuración (0,196
/// con las poblaciones pedidas en orden inverso).
#[test]
fn two_populations_that_split_are_differentiated_as_expected() {
    let populations = [("B", 18), ("A", 12)];
    let case = FoundersCase {
        ploidy: 2,
        individuals: 30,
        // No se usa: los tamaños son los del modelo.
        population_size: f64::NAN,
        snp_rate: 2.5e-7,
        recombination_rate: 1e-6,
        sequences: 50,
        length: 10_000,
        seed: 200_201,
    };
    let config = populations_config(&case, &populations, &format!("T = {SPLIT_TIME}"), "");
    let generated = generate_with(SPLIT_MODEL, &config, &workdir("founders_statistics_split"));
    let truth = read_truth(&generated.truth, case.ploidy);
    let (within_b, within_a, between) = pairwise_diversity(&truth, 2 * populations[0].1);
    let differentiation = between / ((within_a + within_b) / 2.0) - 1.0;
    let expected = EXPECTED_DIFFERENTIATION;
    eprintln!(
        "π entre / π dentro − 1 = {differentiation:.4} (se espera {expected}); Fst = {:.4}",
        1.0 - (within_a + within_b) / 2.0 / between
    );
    assert!(
        (differentiation - expected).abs() <= 0.15,
        "π entre / π dentro − 1 = {differentiation:.4}, se espera {expected}"
    );
}

/// Dos demes `A` y `B` de 1000 individuos, sin ancestro común en el modelo,
/// con migración de `{{source}}` hacia `{{dest}}` (en el sentido del
/// tiempo) a la tasa `{{m}}`: cada generación, esa fracción de `{{dest}}`
/// llega de `{{source}}`. Hacia atrás en el tiempo, los linajes de
/// `{{dest}}` pasan a `{{source}}` y nunca al revés, así que todos acaban
/// encontrándose en `{{source}}`.
const MIGRATION_MODEL: &str = "\
time_units: generations
demes:
  - name: A
    epochs:
      - start_size: 1000
  - name: B
    epochs:
      - start_size: 1000
migrations:
  - source: {{source}}
    dest: {{dest}}
    rate: {{m}}
";

/// La tasa de migración del modelo de la prueba: una fracción 1 / 2N de la
/// población receptora por generación (M = 2Nm = 1).
const MIGRATION_RATE: f64 = 5e-4;

/// **Migración en el sentido correcto** (V2-VAL-02, entrega 20). Con
/// migración de `A` hacia `B` (en el sentido del tiempo) a la tasa m, y dos
/// demes de N diploides, hacia atrás cada linaje de `B` pasa a `A` a la tasa
/// m y dos linajes de una misma población se encuentran a la tasa λ = 1 /
/// 2N. Los tiempos esperados hasta el antepasado común de dos copias son:
/// en `A`, T_AA = 1 / λ (sus linajes no salen de `A`); una de cada
/// población, T_AB = 1 / m + T_AA (espera a que la de `B` pase a `A`); en
/// `B`, T_BB = 1 / (λ + 2m) + T_AB · 2m / (λ + 2m). Con M = m / λ = 1, los
/// cocientes con la diversidad de `A` son π_BB / π_AA = 5/3 y π_AB / π_AA
/// = 2.
///
/// - π_BB / π_AA mide **el sentido**: `B`, que recibe, es más diversa que
///   `A`, que solo da. Con el sentido invertido sale 3/5; con la tasa × 2
///   (M = 2), 7/5.
/// - π_AB / π_AA mide **la tasa**: con la tasa × 2, 3/2; con el sentido
///   invertido, 6/5. Su tolerancia es más ancha porque la tasa × 2 ya la
///   caza π_BB / π_AA, y esta queda lejos de las dos variantes.
///
/// Escenario: `B` (18 individuos) y `A` (12), en ese orden, θ = 4Nμ = 10⁻³
/// por base, r = 5·10⁻⁶ (ρ = 4Nr = 0,02 por base, para que haya muchos
/// árboles por secuencia y poca varianza), 100 secuencias de 10 kb.
/// Calibración (27/12/2026), 200 réplicas directas con msprime:
///
/// | Modelo | π_BB / π_AA | π_AB / π_AA |
/// |---|---|---|
/// | el de la prueba | 1,664 ± 0,039 (1,549 a 1,774) | 1,998 ± 0,043 |
/// | sentido invertido | 0,599 ± 0,014 | 1,198 ± 0,017 |
/// | tasa × 2 | 1,404 ± 0,029 (máximo 1,488) | 1,503 ± 0,024 (máximo 1,587) |
///
/// (media ± desviación típica). Tolerancias: π_BB / π_AA, ±0,15 (3,8
/// desviaciones; falsa alarma 1,3·10⁻⁴ con la aproximación normal, la
/// mayor de las dos: no se puede abrir más sin acercarse al máximo de la
/// tasa × 2); π_AB / π_AA, ±0,25 (5,8 desviaciones; falsa alarma del orden
/// de 10⁻⁸). Con `gps run`, en cinco semillas (esta y otras cuatro):
/// π_BB / π_AA de 1,587 a 1,706 y π_AB / π_AA de 1,945 a 2,055; con el
/// sentido invertido, 0,581 a 0,595 y 1,180 a 1,204; con la tasa × 2, 1,343
/// a 1,403 y 1,469 a 1,504. Muere si se invierte el sentido (0,581 con esta
/// semilla), si se dobla la tasa (1,375 y 1,504), si la petición al
/// ayudante muestrea las poblaciones en otro orden que el de la
/// configuración o si muestrea una sola.
#[test]
fn migration_goes_in_the_configured_direction_at_the_configured_rate() {
    let populations = [("B", 18), ("A", 12)];
    let case = FoundersCase {
        ploidy: 2,
        individuals: 30,
        // No se usa: los tamaños son los del modelo.
        population_size: f64::NAN,
        snp_rate: 2.5e-7,
        recombination_rate: 5e-6,
        sequences: 100,
        length: 10_000,
        seed: 200_202,
    };
    let parameters = format!("source = \"A\"\ndest = \"B\"\nm = {MIGRATION_RATE}");
    let config = populations_config(&case, &populations, &parameters, "");
    let generated = generate_with(
        MIGRATION_MODEL,
        &config,
        &workdir("founders_statistics_migration"),
    );
    let truth = read_truth(&generated.truth, case.ploidy);
    let (within_b, within_a, between) = pairwise_diversity(&truth, 2 * populations[0].1);
    let direction = within_b / within_a;
    let rate = between / within_a;
    eprintln!(
        "π_BB / π_AA = {direction:.4} (se espera 5/3); π_AB / π_AA = {rate:.4} (se espera 2)"
    );
    assert!(
        (direction - 5.0 / 3.0).abs() <= 0.15,
        "π_BB / π_AA = {direction:.4}, se espera 5/3"
    );
    assert!(
        (rate - 2.0).abs() <= 0.25,
        "π_AB / π_AA = {rate:.4}, se espera 2"
    );
}

/// El punto caliente del mapa de la prueba siguiente: de la posición 24 000
/// a la 26 000 (base 0, sin incluir el final), en secuencias de 50 kb.
const HOTSPOT: std::ops::Range<usize> = 24_000..26_000;
/// La tasa del fondo y la del punto caliente, en cM/Mb (10⁻⁷ y 2·10⁻⁶ por
/// base): veinte veces más.
const BACKGROUND_CM_MB: f64 = 10.0;
const HOTSPOT_CM_MB: f64 = 200.0;
/// El cociente esperado entre la densidad de cortes dentro del punto
/// caliente y fuera: el de las dos tasas, escrito aparte y no calculado de
/// ellas, para que la prueba muera si cambia la tasa del punto caliente.
const EXPECTED_CUT_RATIO: f64 = 20.0;

/// σ²_d (Σ D² / Σ p(1 − p) q(1 − q)) de los pares de sitios bialélicos no
/// únicos a una distancia de 2000 a 4000 bases, de dos clases: los que
/// **cruzan** el punto caliente (uno antes y otro después) y los del
/// **fondo** (los dos al mismo lado, sin tocarlo). Acumulado sobre las
/// secuencias: (cruzan, fondo).
fn hotspot_linkage(truth: &[Sequence]) -> (f64, f64) {
    let mut sums = [[0.0_f64; 2]; 2];
    for sequence in truth {
        let sites = biallelic(sequence, 2);
        for (i, (left, x)) in sites.iter().enumerate() {
            for (right, y) in &sites[i + 1..] {
                if !(2000..4000).contains(&(right - left)) {
                    continue;
                }
                // Posiciones de msprime (base 0).
                let (l, r) = (left - 1, right - 1);
                let class = if l < HOTSPOT.start && r >= HOTSPOT.end {
                    0
                } else if r < HOTSPOT.start || l >= HOTSPOT.end {
                    1
                } else {
                    continue;
                };
                let (a, b) = linkage(x, y);
                sums[class][0] += a;
                sums[class][1] += b;
            }
        }
    }
    (sums[0][0] / sums[0][1], sums[1][0] / sums[1][1])
}

/// **Caída del ligamiento en un punto caliente del mapa** (V2-VAL-02,
/// entrega 20). Veinte secuencias de 50 kb con el mapa de tres filas
/// «0 10», «24000 200» y «26000 10» (cM/Mb): un fondo de 10⁻⁷ por base y un
/// punto caliente de 2 kb veinte veces más intenso. Diploide, 25 individuos,
/// N = 1000, θ = 4Nμ = 10⁻³ por base.
///
/// - **Lo que mide la escala** son las genealogías: cada corte (un cambio
///   de árbol, `tests/founders/breakpoints.py`) es una recombinación, y su
///   densidad sigue a la tasa del tramo. El cociente entre la densidad de
///   cortes dentro del punto caliente y fuera debe ser el cociente de las
///   tasas, 20, con una tolerancia de ±5.
/// - **La caída del ligamiento en la verdad de gps**: σ²_d de los pares de
///   sitios a 2–4 kb que cruzan el punto caliente, entre la de los pares del
///   fondo a la misma distancia ([`hotspot_linkage`]), es menor que 0,6. Sin
///   punto caliente sería 1. Comprueba que lo que dicen las genealogías llega
///   a la verdad, no la escala: es demasiado ruidoso para distinguir la tasa
///   ×2.
///
/// Calibración (27/12/2026), 200 réplicas del escenario simuladas
/// directamente con msprime (sin gps), con el mismo `RateMap`
/// (media ± desviación típica, mínimo y máximo):
///
/// | Punto caliente | Cociente de cortes | σ²_d cruzan / fondo |
/// |---|---|---|
/// | 200 cM/Mb, el de la prueba | 19,79 ± 0,98 (17,5 a 23,7) | 0,23 ± 0,05 (0,13 a 0,53) |
/// | 400 cM/Mb, tasa × 2 | 38,6 ± 1,6 (34,0 a 43,6) | 0,16 ± 0,04 |
/// | 10 cM/Mb, sin punto caliente | 0,99 ± 0,14 | 0,94 ± 0,18 (0,55 a 1,59) |
///
/// Falsa alarma: el cociente de cortes, ±5 son 5,1 desviaciones (del orden
/// de 3·10⁻⁷ con la aproximación normal); el de σ²_d, sesgado a la
/// derecha, 0,6 está a 4,3 desviaciones en escala logarítmica (media de su
/// logaritmo −1,46, desviación 0,22; del orden de 10⁻⁵). Con la tasa del
/// punto caliente × 2 el cociente de cortes no baja de 34 en 200 réplicas:
/// la prueba muere. Con `gps run`, en cinco semillas (esta y otras cuatro):
/// cociente de cortes 19,22, 18,83, 21,17, 21,92 y 20,31; σ²_d cruzan /
/// fondo 0,193, 0,262, 0,192, 0,218 y 0,228. Con esta semilla y el punto
/// caliente a 400 cM/Mb, el cociente de cortes sale 39,82.
#[test]
fn linkage_falls_faster_across_a_hotspot_of_the_map() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 25,
        population_size: 1000.0,
        snp_rate: 2.5e-7,
        recombination_rate: f64::NAN,
        sequences: 20,
        length: 50_000,
        seed: 200_301,
    };
    let mut map = "Chromosome Position(bp) Rate(cM/Mb)\n".to_owned();
    for id in case.sequence_ids() {
        map.push_str(&format!(
            "{id} 0 {BACKGROUND_CM_MB}\n{id} {} {HOTSPOT_CM_MB}\n{id} {} {BACKGROUND_CM_MB}\n",
            HOTSPOT.start, HOTSPOT.end
        ));
    }
    let config = with_map(&founders_config(&case, ""));
    let generated = generate_with_files(
        CONSTANT_MODEL,
        &config,
        &[("mapa.txt", &map)],
        &workdir("founders_statistics_hotspot"),
    );
    let cuts = breakpoints(&generated.trees);
    assert_eq!(cuts.len(), case.sequences);
    let inside = cuts
        .values()
        .flatten()
        .filter(|&&cut| HOTSPOT.contains(&(cut as usize)))
        .count() as f64;
    let outside = cuts.values().map(Vec::len).sum::<usize>() as f64 - inside;
    let hotspot = HOTSPOT.len() as f64;
    let ratio = (inside / hotspot) / (outside / (case.length as f64 - hotspot));
    let expected = EXPECTED_CUT_RATIO;
    let truth = read_truth(&generated.truth, case.ploidy);
    let (across, background) = hotspot_linkage(&truth);
    eprintln!(
        "cortes: {inside} dentro, {outside} fuera, cociente de densidades {ratio:.2} (se espera \
         {expected}); σ²_d cruzan {across:.4}, fondo {background:.4}, cociente {:.3}",
        across / background
    );
    assert!(
        (ratio - expected).abs() <= 5.0,
        "cociente de densidades de cortes {ratio:.2}, se espera {expected}"
    );
    assert!(
        across / background < 0.6,
        "σ²_d cruzan {across:.4} / fondo {background:.4} = {:.3}",
        across / background
    );
}

/// La tasa de autofecundación de las pruebas de F realizada y de la
/// correlación entre secuencias.
const SELFING: f64 = 0.25;
/// F = s / (2 − s) = 1/7 con s = 0,25, **escrita aparte** y no calculada de
/// [`SELFING`], para que la prueba muera si cambia la tasa que llega al
/// sorteo de T.
const EXPECTED_SELFING_F: f64 = 0.142_857;

/// El escenario de la autofecundación: diploide, 200 individuos, N = 1000,
/// μ = 2,5·10⁻⁷, r = 10⁻⁶ (antes del factor), 40 secuencias de 5 kb y
/// `selfing = 0.25`. Muchos individuos, porque la F realizada varía sobre
/// todo con la T de cada uno. Generado una vez para las dos pruebas.
fn selfing_truth() -> &'static (FoundersCase, Vec<Sequence>) {
    static TRUTH: OnceLock<(FoundersCase, Vec<Sequence>)> = OnceLock::new();
    TRUTH.get_or_init(|| {
        let case = FoundersCase {
            ploidy: 2,
            individuals: 200,
            population_size: 1000.0,
            snp_rate: 2.5e-7,
            recombination_rate: 1e-6,
            sequences: 40,
            length: 5000,
            seed: 210_201,
        };
        let config = with_selfing(&founders_config(&case, ""), SELFING);
        let generated = generate_with(
            CONSTANT_MODEL,
            &config,
            &workdir("founders_statistics_selfing"),
        );
        let truth = read_truth(&generated.truth, case.ploidy);
        assert_eq!(truth.len(), case.sequences);
        (case, truth)
    })
}

/// F = 1 − Hₒ / Hₑ de un diploide, como en
/// [`inbreeding_is_near_zero_without_selfing`]: Hₒ, la fracción de
/// individuos heterocigotos de cada sitio, y Hₑ = (1 − Σ pₐ²) · n / (n − 1),
/// sumadas sobre los sitios.
fn realized_inbreeding(case: &FoundersCase, truth: &[Sequence]) -> f64 {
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
    1.0 - observed / expected
}

/// **F realizada con autofecundación** (V3-AUT-01, V2-VAL-02, entrega 21):
/// F = 1 − Hₒ / Hₑ ([`realized_inbreeding`]) en la verdad de gps debe ser
/// s / (2 − s) = 1/7 ([`EXPECTED_SELFING_F`]) con `selfing = 0.25`. Los
/// tamaños son efectivos, así que la autofecundación no cambia Hₑ: solo
/// bajan Hₒ las T generaciones de cada individuo.
///
/// Calibración (27/12/2026), réplicas del escenario simuladas directamente
/// con msprime (sin gps), recombinación × (1 − F) y la igualación de la
/// secuencia entera reproducida en numpy (media ± desviación típica, mínimo y máximo):
///
/// | Variante | F realizada |
/// |---|---|
/// | s = 0,25, la de la prueba (200 réplicas) | 0,143 ± 0,019 (0,095 a 0,202) |
/// | F × 2, s = 4/9 (100) | 0,284 ± 0,027 (0,233 a 0,351) |
/// | T geométrica con parámetro 1 − s (50) | 0,599 ± 0,028 |
/// | igualación con probabilidad (½)ᵀ (50) | 0,858 ± 0,017 |
/// | sin igualación (50) | 0,000 ± 0,005 |
///
/// Tolerancia: |F − 1/7| ≤ 0,07, 3,6 desviaciones (falsa alarma del orden
/// de 3·10⁻⁴ con la aproximación normal; ninguna de las 200 réplicas fuera).
/// Con F × 2 la réplica más baja da 0,233, por encima del límite de 0,213:
/// la prueba muere, y también con las otras variantes. Con `gps run`, en
/// cinco semillas (esta y las cuatro siguientes, 02/01/2027): 0,164, 0,106,
/// 0,143, 0,132 y 0,097.
#[test]
fn realized_inbreeding_with_selfing_is_s_over_two_minus_s() {
    let (case, truth) = selfing_truth();
    let f = realized_inbreeding(case, truth);
    eprintln!("F realizada = {f:.4}; se espera {EXPECTED_SELFING_F}");
    assert!(
        (f - EXPECTED_SELFING_F).abs() <= 0.07,
        "F realizada {f:.4}, se espera {EXPECTED_SELFING_F}"
    );
}

/// **Correlación de la heterocigosis de un individuo entre secuencias**
/// (V3-AUT-01, V2-VAL-02, entrega 21). T es del individuo, no de la
/// secuencia: uno con T grande tiene homocigotas casi todas sus secuencias, y
/// uno con T = 0, ninguna. Por individuo, los sitios heterocigotos de las
/// secuencias impares y los de las pares; su correlación de Pearson entre
/// los 200 individuos debe ser positiva y grande. Si T se sorteara por
/// secuencia, las secuencias de un individuo serían independientes y la
/// correlación, 0, porque cada secuencia tiene su propia genealogía.
///
/// Calibración (27/12/2026), con las réplicas de
/// [`realized_inbreeding_with_selfing_is_s_over_two_minus_s`]: correlación
/// 0,774 ± 0,029 (0,686 a 0,864) en 200 réplicas; con T sorteada por
/// secuencia, −0,006 ± 0,074 (máximo 0,157 en 100); sin autofecundación,
/// 0,006 ± 0,063 (máximo 0,170 en 100). Límite: mayor que 0,4, a 12,7
/// desviaciones de la media correcta (falsa alarma despreciable) y a 5,5
/// de la de T por secuencia. Con `gps run`, en las cinco semillas de la
/// prueba anterior: 0,808, 0,736, 0,763, 0,750 y 0,746.
#[test]
fn heterozygosity_of_an_individual_is_correlated_across_sequences() {
    let (case, truth) = selfing_truth();
    let mut halves = vec![[0.0_f64; 2]; case.individuals];
    for (index, sequence) in truth.iter().enumerate() {
        for site in &sequence.sites {
            for (individual, pair) in site.alleles.chunks(2).enumerate() {
                if pair[0] != pair[1] {
                    halves[individual][index % 2] += 1.0;
                }
            }
        }
    }
    let n = halves.len() as f64;
    let mean = |k: usize| halves.iter().map(|h| h[k]).sum::<f64>() / n;
    let (ma, mb) = (mean(0), mean(1));
    let covariance = halves
        .iter()
        .map(|h| (h[0] - ma) * (h[1] - mb))
        .sum::<f64>();
    let variance = |k: usize, m: f64| halves.iter().map(|h| (h[k] - m).powi(2)).sum::<f64>();
    let correlation = covariance / (variance(0, ma) * variance(1, mb)).sqrt();
    eprintln!("correlación de la heterocigosis entre secuencias pares e impares: {correlation:.3}");
    assert!(correlation > 0.4, "correlación {correlation:.3}");
}

/// La tasa de autofecundación de la prueba del ligamiento: F = 2/3.
const LINKAGE_SELFING: f64 = 0.8;
/// La recombinación configurada con autofecundación, por base y generación.
const CONFIGURED_RATE: f64 = 3e-6;
/// La que debe recibir msprime: 3·10⁻⁶ × (1 − 2/3) = 10⁻⁶, **escrita
/// aparte** y no calculada de las dos anteriores. Es la de la ejecución de
/// referencia, sin autofecundación.
const EFFECTIVE_RATE: f64 = 1e-6;

/// σ²_d (Σ D² / Σ p(1 − p) q(1 − q)) de las **primeras copias** de cada
/// individuo, una copia por individuo para que la homocigosis no cuente dos
/// veces el mismo haplotipo, a 500–2000 bases
/// ([`DECAY_DISTANCES`]).
fn first_copies_decay(truth: &[Sequence]) -> f64 {
    let (mut numerator, mut denominator) = (0.0, 0.0);
    for sequence in truth {
        let first = Sequence {
            name: sequence.name.clone(),
            sites: sequence
                .sites
                .iter()
                .map(|site| common::founders::Site {
                    position: site.position,
                    alternates: site.alternates,
                    alleles: site.alleles.iter().step_by(2).copied().collect(),
                })
                .collect(),
        };
        let (a, b) = decay_terms(&first);
        numerator += a;
        denominator += b;
    }
    numerator / denominator
}

/// Los cortes de árbol de cada mitad de las secuencias de `trees`, sumados
/// sobre las secuencias: (primera mitad, segunda mitad).
fn cuts_by_half(trees: &std::path::Path, length: usize) -> [f64; 2] {
    let mut halves = [0.0; 2];
    for cut in breakpoints(trees).values().flatten() {
        halves[usize::from(*cut as usize >= length / 2)] += 1.0;
    }
    halves
}

/// **Ligamiento de las primeras copias con autofecundación** (V2-AUT-01,
/// V2-REC-04, V2-VAL-02, entrega 21). Con `selfing = 0.8` (F = 2/3) y una
/// recombinación de 3·10⁻⁶ ([`CONFIGURED_RATE`]), msprime debe recibir
/// 10⁻⁶ ([`EFFECTIVE_RATE`]). Se compara con una ejecución de referencia
/// sin autofecundación y recombinación 10⁻⁶ (otra semilla); las dos,
/// diploides de 25 individuos, N = 1000, 20 secuencias de 10 kb.
///
/// - **Cortes de árbol** (`tests/founders/breakpoints.py`), por mitad de
///   secuencia: el cociente entre los de la autofecundación y los de la
///   referencia debe ser 1 ± 0,3 en cada mitad. Lo mismo con un **mapa** de
///   dos filas, «0 300» y «5000 300» (cM/Mb, es decir, 3·10⁻⁶ en dos
///   tramos): cada tramo debe llegar multiplicado.
/// - **σ²_d de las primeras copias** en la verdad de gps
///   ([`first_copies_decay`]): su cociente con el de la referencia debe ser
///   mayor que 0,7. Sin la reducción, el ligamiento cae tres veces más
///   deprisa.
///
/// Calibración (27/12/2026), con réplicas de las dos ejecuciones simuladas
/// directamente con msprime (sin gps) (media ± desviación típica, mínimo y
/// máximo):
///
/// | Recombinación recibida | Cortes, cociente por mitad | σ²_d, cociente |
/// |---|---|---|
/// | 10⁻⁶, la correcta (200 réplicas) | 0,99 ± 0,05 y 1,00 ± 0,06 (0,87 a 1,20) | 1,01 ± 0,10 (0,77 a 1,38) |
/// | 2·10⁻⁶, tasa × 2 (50) | 1,98 ± 0,09 y 1,97 ± 0,10 (1,74 a 2,22) | 0,69 ± 0,07 |
/// | 3·10⁻⁶, sin el factor (50) | 2,95 ± 0,13 y 2,97 ± 0,12 (2,59 a 3,27) | 0,55 ± 0,05 (0,45 a 0,63) |
///
/// Falsa alarma: los cortes, ±0,3 son más de cinco desviaciones en cada
/// mitad (del orden de 10⁻⁷); σ²_d, 0,7 está a 3,1 desviaciones (del orden
/// de 10⁻³). Sin el factor, o con él en la tasa uniforme y no en el mapa, el
/// cociente de cortes no baja de 2,59: la prueba muere. Con `gps run`, en
/// cinco semillas (esta y 210 311, 210 321, 210 331 y 210 341, cada una con
/// su referencia en la semilla siguiente), cocientes de cortes por mitad
/// entre 0,95 y 1,11, iguales con la tasa uniforme y con el mapa (son la
/// misma tasa); σ²_d (02/01/2027), 0,924, 0,982, 1,106, 1,007 y 0,970.
///
/// La primera copia de un individuo es un mosaico de los dos nodos de su
/// antepasado, así que lleva además la recombinación de sus T meiosis, con la
/// tasa configurada (V3-AUT-02). Aquí apenas cuenta: entre dos sitios a 2000
/// bases hay 0,6 cM.
#[test]
fn selfing_reduces_the_recombination_of_the_first_copies_by_one_minus_f() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 25,
        population_size: 1000.0,
        snp_rate: 2.5e-7,
        recombination_rate: CONFIGURED_RATE,
        sequences: 20,
        length: 10_000,
        seed: 210_301,
    };
    let selfing_config = with_selfing(&founders_config(&case, ""), LINKAGE_SELFING);
    let selfing = generate_with(
        CONSTANT_MODEL,
        &selfing_config,
        &workdir("founders_statistics_selfing_linkage"),
    );
    let mut map = "Chromosome Position(bp) Rate(cM/Mb)\n".to_owned();
    for id in case.sequence_ids() {
        map.push_str(&format!("{id} 0 300\n{id} {} 300\n", case.length / 2));
    }
    let mapped = generate_with_files(
        CONSTANT_MODEL,
        &with_map(&selfing_config),
        &[("mapa.txt", &map)],
        &workdir("founders_statistics_selfing_map"),
    );
    let reference_case = FoundersCase {
        recombination_rate: EFFECTIVE_RATE,
        seed: 210_302,
        ..case.clone()
    };
    let reference = generate_founders(
        &reference_case,
        &workdir("founders_statistics_selfing_reference"),
    );
    let expected = cuts_by_half(&reference.trees, case.length);
    let mut ratios = Vec::new();
    for (name, generated) in [("tasa uniforme", &selfing), ("mapa", &mapped)] {
        let observed = cuts_by_half(&generated.trees, case.length);
        for half in 0..2 {
            ratios.push((name, half, observed[half] / expected[half]));
        }
    }
    let first = |generated: &common::founders::Generated| {
        first_copies_decay(&read_truth(&generated.truth, case.ploidy))
    };
    let decay = first(&selfing) / first(&reference);
    eprintln!(
        "cortes de la referencia {expected:?}; cocientes {ratios:?}; σ²_d de las primeras \
         copias, cociente {decay:.3}"
    );
    let outside: Vec<_> = ratios
        .iter()
        .filter(|(_, _, ratio)| (ratio - 1.0).abs() > 0.3)
        .collect();
    assert!(
        outside.is_empty(),
        "cocientes de cortes fuera de 1 ± 0,3: {outside:?}"
    );
    assert!(
        decay > 0.7,
        "σ²_d de las primeras copias, cociente {decay:.3}"
    );
}

/// La tasa de SNP del escenario de la conversión (entrega 22).
const CONVERSION_SNP_RATE: f64 = 1.25e-7;
/// La de *indels*: un 40 % de la tasa total.
const CONVERSION_INDEL_RATE: f64 = 1e-7;
/// La de estructurales: un 10 % de la tasa total.
const CONVERSION_STRUCTURAL_RATE: f64 = 2.5e-8;
/// La proporción esperada de *indels* entre los alelos (V2-CON-01):
/// `indel_rate / total`.
const EXPECTED_INDEL_SHARE: f64 = 0.4;
/// La de estructurales: `structural_rate / total`.
const EXPECTED_STRUCTURAL_SHARE: f64 = 0.1;
/// El cociente esperado entre el ligamiento de un *indel* con sus SNP
/// vecinos y el de un SNP con los suyos: 1, porque la clase de cada alelo
/// se sortea sin mirar la genealogía.
const EXPECTED_LINKAGE_RATIO: f64 = 1.0;

/// La clase de un alelo de la verdad.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AlleleKind {
    Snp,
    Indel,
    Structural,
}

/// Un registro de la verdad con *indels* y estructurales: posición, la
/// clase de cada alternativo (sin el `*`) y, si es bialélico y sin `*`, la
/// copia lleva o no el alternativo, como 0 y 1.
struct ConvertedRecord {
    position: usize,
    kinds: Vec<AlleleKind>,
    biallelic: Option<Vec<f64>>,
}

/// La verdad por secuencia, en orden ([`ConvertedRecord`]).
fn read_converted(path: &std::path::Path) -> Vec<Vec<ConvertedRecord>> {
    let mut out: Vec<(String, Vec<ConvertedRecord>)> = Vec::new();
    for line in common::read_gz(path)
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let fields: Vec<&str> = line.split('\t').collect();
        let structural = fields[7].contains("SVTYPE=");
        let alternates: Vec<&str> = fields[4].split(',').collect();
        let kinds = alternates
            .iter()
            .filter(|a| **a != "*")
            .map(|a| match () {
                () if structural => AlleleKind::Structural,
                () if a.len() == fields[3].len() => AlleleKind::Snp,
                () => AlleleKind::Indel,
            })
            .collect();
        let biallelic = (alternates == [alternates[0]] && alternates[0] != "*").then(|| {
            fields[9..]
                .iter()
                .flat_map(|g| g.split('|'))
                .map(|a| if a == "0" { 0.0 } else { 1.0 })
                .collect()
        });
        let record = ConvertedRecord {
            position: fields[1].parse().unwrap(),
            kinds,
            biallelic,
        };
        match out.last_mut() {
            Some((name, records)) if name == fields[0] => records.push(record),
            _ => out.push((fields[0].to_owned(), vec![record])),
        }
    }
    out.into_iter().map(|(_, records)| records).collect()
}

/// El escenario de la conversión: el principal ([`main_case`]) con la tasa
/// total de 2,5·10⁻⁷ repartida en SNP, *indels* y estructurales (40 % de
/// *indels*, 10 % de estructurales), generado una sola vez.
fn conversion_truth() -> &'static (FoundersCase, Vec<Vec<ConvertedRecord>>, serde_json::Value) {
    static TRUTH: OnceLock<(FoundersCase, Vec<Vec<ConvertedRecord>>, serde_json::Value)> =
        OnceLock::new();
    TRUTH.get_or_init(|| {
        let case = FoundersCase {
            snp_rate: CONVERSION_SNP_RATE,
            seed: 220_201,
            ..main_case()
        };
        let config = common::founders::with_conversion(
            &founders_config(&case, ""),
            CONVERSION_INDEL_RATE,
            CONVERSION_STRUCTURAL_RATE,
            "",
        );
        let generated = generate_with(
            CONSTANT_MODEL,
            &config,
            &workdir("founders_statistics_conversion"),
        );
        let scenario =
            serde_json::from_str(&std::fs::read_to_string(&generated.scenario).unwrap()).unwrap();
        (case, read_converted(&generated.truth), scenario)
    })
}

/// **Proporción de *indels* y de estructurales entre los alelos**
/// (V2-CON-01, V2-VAL-02, entrega 22), y la tasa total que recibe msprime.
/// Se cuentan los alternativos de la verdad por clase (estructural, si el
/// registro lleva `SVTYPE`; *indel*, si su longitud no es la de `REF`; SNP,
/// el resto).
///
/// - Esperado: [`EXPECTED_INDEL_SHARE`] = 0,4 y
///   [`EXPECTED_STRUCTURAL_SHARE`] = 0,1. **Calibración analítica**: la
///   clase de cada alelo se sortea por su cuenta, así que, dado el número
///   de alelos (unos 2200 aquí), el de cada clase es binomial; desviación
///   típica √(p(1 − p)/n): 0,010 y 0,0064. Tolerancia: 4 desviaciones
///   (falsa alarma de 6·10⁻⁵ por proporción con la aproximación normal).
///   Lo que la verdad pierde (alelos que una deleción borra en todas sus
///   copias, los que se quedan como SNP, menos de un 1 %) mueve las
///   proporciones mucho menos que la tolerancia. Con la tasa de *indels*
///   ×2, la proporción esperada pasa a 0,57 (17 desviaciones); con la de
///   estructurales ×2, a 0,18 (12 desviaciones); con las probabilidades
///   intercambiadas, a 0,1 y 0,4.
/// - La tasa total: los alelos de la verdad (contados por sitio, como en
///   [`segregating_sites_match_watterson`]) entre θ · L · a_n con la tasa
///   **total**, con la misma tolerancia que allí (±15 %, cinco
///   desviaciones de 0,030 medidas con 200 réplicas de msprime del mismo
///   escenario). Si msprime recibiera solo la tasa de SNP, el cociente
///   saldría 0,5.
#[test]
fn indels_and_structurals_are_their_share_of_the_alleles() {
    let (case, truth, scenario) = conversion_truth();
    let mut count = [0usize; 3];
    for record in truth.iter().flatten() {
        for kind in &record.kinds {
            count[*kind as usize] += 1;
        }
    }
    let total: usize = count.iter().sum();
    let share = |kind: AlleleKind| count[kind as usize] as f64 / total as f64;
    let sd = |p: f64| (p * (1.0 - p) / total as f64).sqrt();
    let (indels, structurals) = (share(AlleleKind::Indel), share(AlleleKind::Structural));
    eprintln!(
        "alelos {total}: indels {indels:.4} (esperado {EXPECTED_INDEL_SHARE}), estructurales \
         {structurals:.4} (esperado {EXPECTED_STRUCTURAL_SHARE}); {}",
        scenario["founders"]["counts"]
    );
    assert!(total > 1500, "{total}");
    assert!(
        (indels - EXPECTED_INDEL_SHARE).abs() <= 4.0 * sd(EXPECTED_INDEL_SHARE),
        "proporción de indels {indels:.4}"
    );
    assert!(
        (structurals - EXPECTED_STRUCTURAL_SHARE).abs() <= 4.0 * sd(EXPECTED_STRUCTURAL_SHARE),
        "proporción de estructurales {structurals:.4}"
    );
    // La tasa total.
    let total_rate = CONVERSION_SNP_RATE + CONVERSION_INDEL_RATE + CONVERSION_STRUCTURAL_RATE;
    let sites: usize = truth.iter().map(Vec::len).sum();
    let theta = 2.0 * f64::from(case.ploidy) * case.population_size * total_rate;
    let expected = theta * (case.sequences * case.length) as f64 * harmonic(case.copies());
    let ratio = sites as f64 / expected;
    eprintln!("sitios / E[S] con la tasa total = {ratio:.4}");
    assert!((ratio - 1.0).abs() <= 0.15, "S / E[S] = {ratio:.4}");
}

/// Distancias, en bases, de los pares del ligamiento de la conversión:
/// desde 50, para que una deleción no borre al vecino, hasta 1000.
const CONVERSION_LINKAGE_DISTANCES: std::ops::Range<usize> = 50..1000;

/// Por secuencia, Σ D² y Σ p(1 − p) q(1 − q) de los pares (*indel*, SNP) y
/// de los pares (SNP, SNP) de sitios bialélicos no únicos (de 2 a n − 2
/// copias) a una distancia de [`CONVERSION_LINKAGE_DISTANCES`]:
/// `[indel-SNP numerador, denominador, SNP-SNP numerador, denominador]`.
fn conversion_linkage_terms(records: &[ConvertedRecord]) -> [f64; 4] {
    let sites: Vec<(usize, AlleleKind, &Vec<f64>)> = records
        .iter()
        .filter_map(|r| {
            let vector = r.biallelic.as_ref()?;
            let carriers = vector.iter().sum::<f64>() as usize;
            (r.kinds[0] != AlleleKind::Structural && carriers >= 2 && carriers <= vector.len() - 2)
                .then_some((r.position, r.kinds[0], vector))
        })
        .collect();
    let mut terms = [0.0; 4];
    for (i, (left, a, x)) in sites.iter().enumerate() {
        for (right, b, y) in &sites[i + 1..] {
            if right - left >= CONVERSION_LINKAGE_DISTANCES.end {
                break;
            }
            if !CONVERSION_LINKAGE_DISTANCES.contains(&(right - left)) {
                continue;
            }
            let (d2, pq) = linkage(x, y);
            match (a, b) {
                (AlleleKind::Snp, AlleleKind::Snp) => {
                    terms[2] += d2;
                    terms[3] += pq;
                }
                (AlleleKind::Snp, AlleleKind::Indel) | (AlleleKind::Indel, AlleleKind::Snp) => {
                    terms[0] += d2;
                    terms[1] += pq;
                }
                _ => {}
            }
        }
    }
    terms
}

/// **Ligamiento entre un *indel* y los SNP vecinos** (V2-CON-02,
/// V2-VAL-02, entrega 22): R = σ²_d de los pares (*indel*, SNP) entre σ²_d
/// de los pares (SNP, SNP), a 50–1000 bases
/// ([`conversion_linkage_terms`]), en la verdad del escenario de la
/// conversión. Esperado: [`EXPECTED_LINKAGE_RATIO`] = 1, porque un *indel*
/// es una mutación de la genealogía como las demás.
///
/// **Calibración** (27/12/2026), con 200 réplicas simuladas directamente
/// con msprime (sin gps) del mismo escenario (diploide, 25 individuos,
/// N = 1000, r = 10⁻⁶, 50 secuencias de 10 kb, tasa 2,5·10⁻⁷), con un 40 %
/// de los alelos marcados como *indel* al azar y un 10 % apartados (los
/// estructurales): R = 1,001 con desviación típica 0,059 (la del jackknife
/// sobre las secuencias sale 0,061 de media). Tolerancia: |R − 1| ≤ 0,25
/// (4,3 desviaciones; falsa alarma del orden de 2·10⁻⁵ con la aproximación
/// normal; ninguna réplica pasó de 2,9). Con las portadoras de cada *indel*
/// permutadas al azar (la variante defectuosa: portadoras que no salen de
/// su alelo), R = 0,072 con desviación 0,006 en 20 réplicas.
#[test]
fn an_indel_is_linked_to_its_neighbouring_snps_like_a_snp() {
    let (_, truth, _) = conversion_truth();
    let terms = truth
        .iter()
        .map(|records| conversion_linkage_terms(records))
        .fold([0.0; 4], |acc, t| {
            [acc[0] + t[0], acc[1] + t[1], acc[2] + t[2], acc[3] + t[3]]
        });
    let ratio = (terms[0] / terms[1]) / (terms[2] / terms[3]);
    eprintln!("R = {ratio:.4} (esperado {EXPECTED_LINKAGE_RATIO}); términos {terms:?}");
    assert!(terms[1] > 0.0 && terms[3] > 0.0);
    assert!(
        (ratio - EXPECTED_LINKAGE_RATIO).abs() <= 0.25,
        "R = {ratio:.4}"
    );
}

/// La tasa de mutación de los microsatélites del escenario de la varianza
/// de las repeticiones (entrega 23), por repetición y generación.
const REPEATS_RATE: f64 = 2e-5;
/// La varianza esperada de las repeticiones de un tracto, por repetición
/// del tracto entero, en una población constante de `N` = 1000 diploides:
/// con el modelo de un paso simétrico en cuanto a la varianza (cada
/// mutación suma o resta una repetición), E[s²] = 2·N·μ_tracto con
/// μ_tracto = `microsatellite_rate` × repeticiones del tracto
/// (V2-SSR-02), así que Σ s² / Σ repeticiones = 2·N·`microsatellite_rate`
/// = 0,04. Escrita aparte del cálculo, como pide la prueba.
const EXPECTED_REPEAT_VARIANCE: f64 = 0.04;

/// Σ s² / Σ repeticiones de los tractos de una ejecución con `write_tracts`:
/// s² es la varianza muestral (con n − 1) de la longitud de los alelos de
/// las copias en unidades del motivo, en cada registro de microsatélite de
/// la verdad (`RUS=`); el denominador, la suma de las repeticiones del
/// tracto entero de la referencia (longitud / periodo) de todos los tractos
/// de `microsatellites.tsv`, varíen o no. Devuelve también el número de
/// tractos.
fn repeat_variance(generated: &common::founders::Generated) -> (f64, usize) {
    let listed =
        std::fs::read_to_string(generated.truth.with_file_name("microsatellites.tsv")).unwrap();
    let mut tracts = std::collections::BTreeMap::new();
    for line in listed.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let first: usize = fields[2].parse().unwrap();
        let last: usize = fields[3].parse().unwrap();
        tracts.insert(
            (fields[0].to_owned(), fields[1].to_owned()),
            (fields[4].len(), last - first + 1),
        );
    }
    let mut numerator = 0.0;
    for line in common::read_gz(&generated.truth).lines() {
        if line.starts_with('#') || !line.contains("RUS=") {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let (period, _) = tracts[&(fields[0].to_owned(), fields[1].to_owned())];
        let alleles: Vec<&str> = std::iter::once(fields[3])
            .chain(fields[4].split(','))
            .collect();
        let values: Vec<f64> = fields[9..]
            .iter()
            .flat_map(|g| g.split('|'))
            .map(|a| alleles[a.parse::<usize>().unwrap()].len() as f64 / period as f64)
            .collect();
        let n = values.len() as f64;
        let mean = values.iter().sum::<f64>() / n;
        numerator += values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
    }
    let denominator: f64 = tracts
        .values()
        .map(|(period, length)| *length as f64 / *period as f64)
        .sum();
    (numerator / denominator, tracts.len())
}

/// **Varianza de las repeticiones de los microsatélites** (V2-SSR-02,
/// V2-VAL-02, entrega 23): sobre unos 300 tractos plantados (A, AC y AAT)
/// en 4 secuencias de 25 kb, 50 diploides de una población constante de
/// N = 1000 y `microsatellite_rate` = 2·10⁻⁵, Σ s² / Σ repeticiones frente
/// a [`EXPECTED_REPEAT_VARIANCE`] = 0,04 ([`repeat_variance`]).
///
/// **Calibración** (27/12/2026, con `gps run` y 100 semillas del mismo
/// escenario, guion fuera del árbol): media 0,0403, desviación típica
/// 0,0032, de 0,034 a 0,048; los bordes del modelo (1 y `max_units`) no se
/// notan a esta diversidad. Tolerancia: ±0,0126, cuatro desviaciones
/// (falsa alarma de 6·10⁻⁵ con la aproximación normal). Con la tasa ×2
/// (30 semillas): media 0,0804, desviación típica 0,0073, mínimo 0,069; el
/// límite superior, 0,0526, queda 3,8 de esas desviaciones por debajo de la
/// media (probabilidad de no verlo, unos 7·10⁻⁵). Si la tasa no se
/// multiplicara por las repeticiones del tracto (10,4 de media aquí), el
/// cociente bajaría a una décima parte.
#[test]
fn the_variance_of_the_repeats_is_two_n_times_the_rate() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 50,
        population_size: 1000.0,
        snp_rate: 1e-7,
        recombination_rate: 5e-5,
        sequences: 4,
        length: 25_000,
        seed: 230_201,
    };
    let config = common::founders::with_microsatellites(
        &founders_config(&case, ""),
        REPEATS_RATE,
        "write_tracts = true\n\
         [[microsatellites.planted]]\nmotif = \"A\"\nper_mb = 1500\nmean_extra_copies = 3.0\n\
         [[microsatellites.planted]]\nmotif = \"AC\"\nper_mb = 1000\nmean_extra_copies = 5.0\n\
         [[microsatellites.planted]]\nmotif = \"AAT\"\nper_mb = 500\nmean_extra_copies = 2.0",
    );
    let generated = generate_with(
        CONSTANT_MODEL,
        &config,
        &workdir("founders_statistics_repeats"),
    );
    let (variance, tracts) = repeat_variance(&generated);
    eprintln!(
        "Σ s² / Σ repeticiones = {variance:.5} (esperado {EXPECTED_REPEAT_VARIANCE}) en {tracts} \
         tractos"
    );
    assert!(tracts > 250, "{tracts} tractos");
    assert!(
        (variance - EXPECTED_REPEAT_VARIANCE).abs() <= 0.0126,
        "Σ s² / Σ repeticiones = {variance:.5}"
    );
}

/// El sesgo de expansión del escenario del desplazamiento de las
/// repeticiones (entrega 23, revisión): distinto de 0,5, para que se note.
const DISPLACEMENT_BIAS: f64 = 0.7;
/// El desplazamiento medio esperado de las repeticiones, por repetición del
/// tracto entero: cada mutación suma una repetición con probabilidad `u` y
/// resta una con `1 − u`, así que una copia gana de media (2u − 1)·μ_tracto
/// por generación de su camino hasta la raíz, y ese camino mide de media
/// el tiempo hasta el antepasado común de la muestra, 4N(1 − 1/n) con N
/// diploides y n copias. Con u = 0,7, `microsatellite_rate` = 2·10⁻⁵,
/// N = 1000 y n = 40: 0,4 · 2·10⁻⁵ · 4000 · 0,975 = 0,0312. Escrito aparte
/// del cálculo.
const EXPECTED_REPEAT_DISPLACEMENT: f64 = 0.0312;

/// Σ_tractos (media de las repeticiones ganadas por las copias) /
/// Σ_tractos repeticiones del tracto entero, sobre la verdad y
/// `microsatellites.tsv` (como [`repeat_variance`]). Devuelve también el
/// número de tractos.
fn repeat_displacement(generated: &common::founders::Generated) -> (f64, usize) {
    let listed =
        std::fs::read_to_string(generated.truth.with_file_name("microsatellites.tsv")).unwrap();
    let mut tracts = std::collections::BTreeMap::new();
    for line in listed.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let first: usize = fields[2].parse().unwrap();
        let last: usize = fields[3].parse().unwrap();
        tracts.insert(
            (fields[0].to_owned(), fields[1].to_owned()),
            (fields[4].len(), last - first + 1),
        );
    }
    let mut numerator = 0.0;
    for line in common::read_gz(&generated.truth).lines() {
        if line.starts_with('#') || !line.contains("RUS=") {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let (period, _) = tracts[&(fields[0].to_owned(), fields[1].to_owned())];
        let alleles: Vec<&str> = std::iter::once(fields[3])
            .chain(fields[4].split(','))
            .collect();
        let gains: Vec<f64> = fields[9..]
            .iter()
            .flat_map(|g| g.split('|'))
            .map(|a| {
                (alleles[a.parse::<usize>().unwrap()].len() as f64 - fields[3].len() as f64)
                    / period as f64
            })
            .collect();
        numerator += gains.iter().sum::<f64>() / gains.len() as f64;
    }
    let denominator: f64 = tracts
        .values()
        .map(|(period, length)| *length as f64 / *period as f64)
        .sum();
    (numerator / denominator, tracts.len())
}

/// **El sesgo de expansión** (V2-SSR-02, V2-VAL-02, entrega 23, revisión):
/// con `expansion_bias` = 0,7, unos 1460 tractos plantados (A, AC y AAT) en
/// 12 secuencias de 40 kb, 20 diploides de una población constante de
/// N = 1000 y `microsatellite_rate` = 2·10⁻⁵, el desplazamiento medio de
/// las repeticiones ([`repeat_displacement`]) frente a
/// [`EXPECTED_REPEAT_DISPLACEMENT`] = 0,0312. La procedencia del `.trees`
/// no guarda el sesgo, así que esta es la prueba que mira que el ayudante
/// lo use y en qué sentido.
///
/// **Calibración** (28/12/2026, con `gps run` y semillas distintas del
/// mismo escenario, guion fuera del árbol): con u = 0,7, 100 semillas,
/// media 0,0311, desviación típica 0,0015, de 0,027 a 0,035. Tolerancia:
/// ±0,0061, cuatro desviaciones (falsa alarma de 6·10⁻⁵ con la
/// aproximación normal). Con el sesgo al revés (u = 0,3, 30 semillas):
/// media −0,0310, desviación 0,0017; con el sesgo ignorado (u = 0,5, 30
/// semillas): media −0,0005, desviación 0,0014, y el límite inferior,
/// 0,0251, queda a 18 de esas desviaciones. La recombinación (10⁻⁵ por
/// base) basta para que tractos vecinos, a unas 330 bases, tengan
/// genealogías casi independientes, y mantiene la prueba en unos segundos.
#[test]
fn the_repeats_drift_upwards_with_an_expansion_bias_above_one_half() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 20,
        population_size: 1000.0,
        snp_rate: 1e-7,
        recombination_rate: 1e-5,
        sequences: 12,
        length: 40_000,
        seed: 230_202,
    };
    let config = common::founders::with_microsatellites(
        &founders_config(&case, ""),
        REPEATS_RATE,
        &format!(
            "expansion_bias = {DISPLACEMENT_BIAS}\nwrite_tracts = true\n\
             [[microsatellites.planted]]\nmotif = \"A\"\nper_mb = 1500\nmean_extra_copies = 3.0\n\
             [[microsatellites.planted]]\nmotif = \"AC\"\nper_mb = 1000\nmean_extra_copies = 5.0\n\
             [[microsatellites.planted]]\nmotif = \"AAT\"\nper_mb = 500\nmean_extra_copies = 2.0"
        ),
    );
    let generated = generate_with(
        CONSTANT_MODEL,
        &config,
        &workdir("founders_statistics_displacement"),
    );
    let (displacement, tracts) = repeat_displacement(&generated);
    eprintln!(
        "desplazamiento medio por repetición = {displacement:.5} (esperado \
         {EXPECTED_REPEAT_DISPLACEMENT}) en {tracts} tractos"
    );
    assert!(tracts > 1300, "{tracts} tractos");
    assert!(
        (displacement - EXPECTED_REPEAT_DISPLACEMENT).abs() <= 0.0061,
        "desplazamiento medio por repetición = {displacement:.5}"
    );
}
