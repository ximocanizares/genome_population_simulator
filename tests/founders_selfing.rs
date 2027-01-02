//! **La distribución de los tramos homocigotos de los fundadores** (entrega
//! 28b, sección 18 de `design/especificaciones-version-3-0.1.md`): los que
//! `scenario.json` anota en `founders.selfing.individuals[].runs`, contra
//! la probabilidad exacta de dos loci (V3-VAL-21) y contra msprime con
//! pedigrí fijo (V3-VAL-22); y contra la misma probabilidad, con la tasa
//! propia de la autofecundación (V3-VAL-25). Que esos tramos son los de la verdad lo
//! comprueba el juez de identidad de `tests/founders_identity.rs`
//! (V3-VAL-20).
//!
//! Los fundadores los genera `gps run`, con una población diminuta y casi sin
//! mutación, porque aquí solo cuentan los tramos.

mod common;

use std::fs;
use std::path::Path;

use common::founders::{
    CONSTANT_MODEL, FoundersCase, SelfedIndividual, founders_config, generate_with_files, python,
    selfed_individuals, with_map, with_selfing, with_selfing_recombination,
};
use common::workdir;

/// La tasa de autofecundación de las tres pruebas.
const SELFING: f64 = 0.85;

/// Genera `case` con `selfing` [`SELFING`] y, si no son `None`, con `map` en
/// vez de la tasa uniforme y con `own` de `selfing_recombination_rate`, y
/// devuelve lo anotado de cada individuo.
fn selfed(
    case: &FoundersCase,
    map: Option<&str>,
    own: Option<f64>,
    dir: &Path,
) -> Vec<SelfedIndividual> {
    let mut config = with_selfing(&founders_config(case, ""), SELFING);
    if let Some(own) = own {
        config = with_selfing_recombination(&config, own);
    }
    let generated = match map {
        None => generate_with_files(CONSTANT_MODEL, &config, &[], dir),
        Some(map) => generate_with_files(
            CONSTANT_MODEL,
            &with_map(&config),
            &[("mapa.txt", map)],
            dir,
        ),
    };
    let scenario = serde_json::from_str(&fs::read_to_string(&generated.scenario).unwrap()).unwrap();
    selfed_individuals(&scenario, &case.lengths())
}

/// **Dos loci a distancia *d*** (V3-VAL-21), contados en `runs`. Con *r* = ½(1
/// − e^(−2*d*)) (Haldane, *d* en Morgan), una planta heterocigota en los dos
/// loci da por autofecundación otra heterocigota en los dos con probabilidad
/// (1 − 2*r* + 2*r*²) / 2, y T es geométrica, así que la probabilidad de que
/// ninguno sea homocigoto es
///
/// P(d) = (1 − *s*) / (1 − *s*(1 − 2*r* + 2*r*²)/2),
///
/// y la de que lo sea **uno solo**, 2(P(0) − P(d)). Se comprueban las dos a
/// seis distancias, de 0,5 a 90 cM: la primera fija T (con una generación de
/// más o de menos cambia en todas las distancias) y la segunda, que varía
/// poco de un individuo a otro, la recombinación. 3000 individuos, 20
/// secuencias de un Morgan, una pareja de loci por secuencia y distancia.
///
/// Tolerancia: 4,5 errores típicos, estimados con la varianza entre
/// individuos, que son independientes (los de un mismo individuo comparten
/// T). Falsa alarma, con la aproximación normal: 7·10⁻⁶ por comparación, del
/// orden de 10⁻⁴ en las doce.
///
/// Muere con la secuencia entera igualada (nunca uno solo), con la tasa ×2,
/// con el factor 1 − F en la meiosis y con T ± 1.
#[test]
fn two_loci_are_heterozygous_with_the_probability_of_their_distance() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 3000,
        population_size: 50.0,
        snp_rate: 1e-7,
        recombination_rate: 1e-4,
        sequences: 20,
        length: 10_001,
        seed: 280_201,
    };
    let individuals = selfed(&case, None, None, &workdir("founders_selfing_two_loci"));
    assert_eq!(individuals.len(), case.individuals);
    assert_two_loci(&individuals, &case, case.recombination_rate);
}

/// Comprueba las dos probabilidades de
/// [`two_loci_are_heterozygous_with_the_probability_of_their_distance`] en los
/// tramos de `individuals`, con `rate` la tasa de las meiosis.
fn assert_two_loci(individuals: &[SelfedIndividual], case: &FoundersCase, rate: f64) {
    let both_heterozygous = |morgans: f64| {
        let r = 0.5 * (1.0 - (-2.0 * morgans).exp());
        (1.0 - SELFING) / (1.0 - SELFING * (1.0 - 2.0 * r + 2.0 * r * r) / 2.0)
    };
    let names = case.sequence_ids();
    let mut wrong = Vec::new();
    for distance in [50, 200, 1000, 2000, 5000, 9000] {
        let first = (case.length - distance) / 2;
        // Por individuo, la fracción de secuencias sin ningún locus
        // homocigoto y con uno solo.
        let (mut neither, mut one) = (Vec::new(), Vec::new());
        for individual in individuals {
            let (mut none, mut single) = (0, 0);
            for name in &names {
                let a = individual.homozygous_at(name, first);
                let b = individual.homozygous_at(name, first + distance);
                none += usize::from(!a && !b);
                single += usize::from(a != b);
            }
            neither.push(none as f64 / names.len() as f64);
            one.push(single as f64 / names.len() as f64);
        }
        let morgans = distance as f64 * rate;
        let p = both_heterozygous(morgans);
        for (what, values, expected) in [
            ("ninguno", &neither, p),
            ("uno solo", &one, 2.0 * (both_heterozygous(0.0) - p)),
        ] {
            let n = values.len() as f64;
            let mean = values.iter().sum::<f64>() / n;
            let variance = values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
            let error = (variance / n).sqrt();
            let line = format!(
                "{:.1} cM, {what}: {mean:.5} (se espera {expected:.5}; {:.2} errores típicos de \
                 {error:.5})",
                100.0 * morgans,
                (mean - expected) / error
            );
            eprintln!("{line}");
            if (mean - expected).abs() > 4.5 * error {
                wrong.push(line);
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// **La tasa propia de la autofecundación** (V3-VAL-25, V3-AUT-09): con
/// `selfing_recombination_rate = 1e-4`, los tramos siguen la fórmula de
/// V3-VAL-21 con esa tasa, tanto si `[founders]` lleva una tasa uniforme cien
/// veces menor como si lleva un mapa de 1 cM/Mb, diez mil veces menor. Misma
/// tolerancia, y el doble de comparaciones.
///
/// Muere con la clave ignorada, ignorada solo si hay mapa, o multiplicada por
/// 1 − F.
#[test]
fn the_runs_follow_the_selfing_recombination_rate() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 3000,
        population_size: 50.0,
        snp_rate: 1e-7,
        recombination_rate: 1e-6,
        sequences: 20,
        length: 10_001,
        seed: 280_203,
    };
    let dir = workdir("founders_selfing_own_rate");
    let mut map = String::from("Chromosome Position(bp) Rate(cM/Mb)\n");
    for name in case.sequence_ids() {
        map.push_str(&format!("{name} 0 1\n"));
    }
    for (name, map) in [("uniform", None), ("map", Some(map.as_str()))] {
        let individuals = selfed(&case, map, Some(1e-4), &dir.join(name));
        assert_eq!(individuals.len(), case.individuals);
        assert_two_loci(&individuals, &case, 1e-4);
    }
}

/// Hasta dónde alterna el mapa de `chr1` en el juez.
const ALTERNATING: usize = 10_000;

/// El mapa del juez sobre dos secuencias de 20 001 bases: en `chr1`, 10 000
/// cM/Mb en las posiciones pares y 0 en las impares hasta la 10 000 (medio
/// Morgan) y 2000 después (0,2 Morgan); `chr2`, sin recombinación en la
/// primera mitad y 10 000 cM/Mb en la segunda (un Morgan).
fn judge_map() -> String {
    let mut map = String::from("Chromosome Position(bp) Rate(cM/Mb)\n");
    for position in 0..ALTERNATING {
        let rate = if position % 2 == 0 { 10_000 } else { 0 };
        map.push_str(&format!("chr1 {position} {rate}\n"));
    }
    map.push_str(&format!(
        "chr1 {ALTERNATING} 2000\nchr2 0 0\nchr2 10000 10000\n"
    ));
    map
}

/// Los tramos de un individuo en una secuencia: primera y última base.
type Runs = Vec<(usize, usize)>;
/// Un estadístico de los tramos de una secuencia, dada la mitad de su
/// longitud.
type Statistic = fn(&Runs, usize) -> usize;

/// El estadístico de Kolmogorov-Smirnov de dos muestras (el de
/// `tests/crosses_judge.rs`).
fn two_sample_ks(a: &[f64], b: &[f64]) -> f64 {
    let (mut a, mut b) = (a.to_vec(), b.to_vec());
    a.sort_by(f64::total_cmp);
    b.sort_by(f64::total_cmp);
    let (mut i, mut j, mut d) = (0, 0, 0.0_f64);
    while i < a.len() && j < b.len() {
        let x = a[i].min(b[j]);
        while i < a.len() && a[i] <= x {
            i += 1;
        }
        while j < b.len() && b[j] <= x {
            j += 1;
        }
        d = d.max((i as f64 / a.len() as f64 - j as f64 / b.len() as f64).abs());
    }
    d
}

/// Los huecos de los bordes de los tramos de `chr1` en la zona que alterna:
/// cuántos, y cuántos impares. El tramo que empieza en la base `b` (base 1)
/// tiene su borde en el hueco `b − 1`, y el que acaba en la `e`, en el `e`.
fn odd_borders(units: &[(String, Runs)]) -> (usize, usize) {
    let inside: Vec<usize> = units
        .iter()
        .filter(|(name, _)| name == "chr1")
        .flat_map(|(_, runs)| runs.iter().flat_map(|(start, end)| [start - 1, *end]))
        .filter(|gap| (1..ALTERNATING).contains(gap))
        .collect();
    (inside.len(), inside.iter().filter(|g| *g % 2 == 1).count())
}

/// **gps frente a msprime con pedigrí fijo** (V3-VAL-22). `gps run` genera 500
/// individuos con dos secuencias de 20 001 bases, una vez con tasa uniforme
/// (dos Morgan cada una) y otra con un mapa ([`judge_map`]); msprime simula
/// (`tests/founders/selfing.py`, sin gps ni el ayudante), con **las T que
/// anota `scenario.json`**, dos réplicas de la cadena de autofecundaciones de
/// cada individuo con T mayor que 0. Por individuo y secuencia se comparan el
/// número de tramos, la longitud del más largo, las bases homocigotas de la
/// primera mitad y las de la segunda, cada uno con el KS de dos muestras y
/// falsa alarma 10⁻⁴ (conservador: valores repetidos, y las mismas T en los
/// dos lados); ocho comparaciones, menos de 10⁻³ en total. Además, exacto: en
/// los dos programas, todo borde de la zona que alterna cae en un hueco par.
///
/// Muere con el mapa ignorado (los bordes, en cualquier hueco) o desplazado
/// una base (en huecos impares), con los dos gametos del mismo flujo (todo
/// homocigoto) y con la misma meiosis repetida en cada generación.
#[test]
fn the_runs_match_msprime_with_a_fixed_pedigree() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 500,
        population_size: 50.0,
        snp_rate: 1e-7,
        recombination_rate: 1e-4,
        sequences: 2,
        length: 20_001,
        seed: 280_202,
    };
    let dir = workdir("founders_selfing_judge");
    let map = judge_map();
    fs::write(dir.join("mapa.txt"), &map).unwrap();
    let map_path = dir.join("mapa.txt").display().to_string();
    let rate = case.recombination_rate.to_string();
    let sequences: Vec<String> = case
        .lengths()
        .iter()
        .map(|(name, length)| format!("{name}:{length}"))
        .collect();
    for (what, map, argument, seed) in [
        ("tasa uniforme", None, &rate, "1"),
        ("mapa", Some(map.as_str()), &map_path, "2"),
    ] {
        let individuals = selfed(&case, map, None, &dir.join(seed));
        let selfing: Vec<&SelfedIndividual> =
            individuals.iter().filter(|i| i.generations > 0).collect();
        assert!(selfing.len() > 350, "{}", selfing.len());
        let ours: Vec<(String, Runs)> = selfing
            .iter()
            .flat_map(|individual| {
                case.sequence_ids().into_iter().map(|name| {
                    let runs = individual
                        .runs
                        .iter()
                        .filter(|(sequence, ..)| *sequence == name)
                        .map(|(_, start, end)| (*start, *end))
                        .collect();
                    (name, runs)
                })
            })
            .collect();
        let generations = dir.join(format!("generations-{seed}.txt"));
        let lines: Vec<String> = selfing.iter().map(|i| i.generations.to_string()).collect();
        fs::write(&generations, lines.join("\n")).unwrap();
        let text = python(
            "selfing.py",
            &[
                argument.clone(),
                sequences.join(","),
                generations.display().to_string(),
                "2".to_owned(),
                seed.to_owned(),
            ],
        );
        let theirs: Vec<(String, Runs)> = text
            .lines()
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                let runs = fields[3]
                    .split_whitespace()
                    .map(|run| {
                        let (start, end) = run.split_once('-').unwrap();
                        (start.parse().unwrap(), end.parse().unwrap())
                    })
                    .collect();
                (fields[2].to_owned(), runs)
            })
            .collect();
        assert_eq!(theirs.len(), 2 * ours.len());
        if map.is_some() {
            for (who, units) in [("gps", &ours), ("msprime", &theirs)] {
                let (inside, odd) = odd_borders(units);
                assert!(inside > 50, "{who}: {inside}");
                assert_eq!(odd, 0, "{who}: bordes en huecos impares");
            }
        }
        let half = case.length / 2;
        let statistics: [(&str, Statistic); 4] = [
            ("número de tramos", |runs, _| runs.len()),
            ("el más largo", |runs, _| {
                runs.iter().map(|(s, e)| e + 1 - s).max().unwrap_or(0)
            }),
            ("bases de la primera mitad", |runs, half| {
                runs.iter()
                    .map(|(s, e)| (half.min(*e) + 1).saturating_sub(*s))
                    .sum()
            }),
            ("bases de la segunda mitad", |runs, half| {
                runs.iter()
                    .map(|(s, e)| (e + 1).saturating_sub((half + 1).max(*s)))
                    .sum()
            }),
        ];
        for (name, statistic) in statistics {
            let values = |units: &[(String, Runs)]| -> Vec<f64> {
                units
                    .iter()
                    .map(|(_, runs)| statistic(runs, half) as f64)
                    .collect()
            };
            let (a, b) = (values(&ours), values(&theirs));
            // c(10⁻⁴) = √(−½ ln(10⁻⁴ / 2)) = 2,225.
            let (n, m) = (a.len() as f64, b.len() as f64);
            let limit = 2.225 * ((n + m) / (n * m)).sqrt();
            let d = two_sample_ks(&a, &b);
            let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
            let line = format!(
                "{what}, {name}: KS {d:.4} (límite {limit:.4}); medias {:.3} y {:.3}",
                mean(&a),
                mean(&b)
            );
            eprintln!("{line}");
            assert!(d < limit, "{line}");
        }
    }
}
