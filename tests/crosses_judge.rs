//! **El juez de msprime de los cruces** (V3-VAL-19, entrega 27): para una
//! RIL y un retrocruce de varias generaciones, la distribución del número y
//! la longitud de los tramos de gps, contados por `parent`, se compara con
//! la de msprime 1.4.5 con pedigrí fijo (modelo `fixed_pedigree`, que admite
//! la autofecundación) y el mismo mapa. Es una prueba de dos muestras, no de
//! identidad: los azares son distintos. El lado de msprime lo simula un
//! guion propio, `tests/crosses/pedigree.py`, que no usa gps ni el ayudante;
//! se ejecuta con el intérprete del entorno fijado del ayudante
//! ([`common::founders::locked_python`]), así que necesita uv, como las
//! pruebas de los fundadores. El doble haploide no se expresa en un pedigrí
//! y queda fuera.
//!
//! **Lo que el juez no ve**, medido en la revisión de la entrega 27 con
//! estos tamaños (300 líneas de gps contra 600 de msprime): no distingue la
//! RIL F5 ni la F7 de la F6, ni el BC4 ni el BC2 del BC3, ni el retrocruce a
//! B del retrocruce a A, ni el orden de las copias (la comparación es
//! simétrica en los dos parentales y en las dos copias). Una generación de
//! más o de menos cambia poco la distribución de los tramos, que ya está
//! cerca de su límite. Eso lo cazan otras pruebas: la heterocigosis de la
//! RIL y la segregación del retrocruce y del DH (`tests/crosses_designs.rs`)
//! y la identidad con la procedencia (`tests/crosses.rs`). Lo que sí ve es
//! la RIL que no acumula los entrecruzamientos de cada generación y el mapa
//! desplazado una base (el hueco par exacto).

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::Command;

use common::crosses::{cross, read_ancestry};
use common::founders::locked_python;
use common::{SEED, run_ok, workdir};

/// Las secuencias del juez: `chr1` con el mapa que alterna 10 000 cM/Mb en
/// las posiciones pares y 0 en las impares hasta la 10 000 (medio Morgan),
/// y 2000 cM/Mb después (0,2 Morgan); `chr2`, con 5000 cM/Mb (medio Morgan).
const SEQUENCES: [(&str, usize); 2] = [("chr1", 20_001), ("chr2", 10_001)];

/// Hasta dónde alterna el mapa de `chr1`.
const ALTERNATING: usize = 10_000;

/// Escribe el mapa del juez.
fn write_map(path: &Path) {
    let mut map = String::from("Chromosome Position(bp) Rate(cM/Mb)\n");
    for position in 0..ALTERNATING {
        let rate = if position % 2 == 0 { 10_000 } else { 0 };
        map.push_str(&format!("chr1 {position} {rate}\n"));
    }
    map.push_str(&format!("chr1 {ALTERNATING} 2000\nchr2 0 5000\n"));
    fs::write(path, map).unwrap();
}

/// Los bordes por `parent` de cada copia: (línea, copia, secuencia) →
/// posiciones de msprime (el hueco: la base de comienzo del tramo menos 1).
type Borders = BTreeMap<(usize, usize, String), Vec<usize>>;

/// Los bordes de los descendientes numerados del cruce `id` de gps.
fn gps_borders(out: &Path, id: &str) -> Borders {
    let prefix = format!("{id}_");
    let mut rows: BTreeMap<(usize, usize, String), Vec<(usize, String)>> = BTreeMap::new();
    for tract in read_ancestry(out) {
        let Some(Ok(line)) = tract
            .individual
            .strip_prefix(&prefix)
            .map(str::parse::<usize>)
        else {
            continue;
        };
        rows.entry((line - 1, tract.copy - 1, tract.sequence))
            .or_default()
            .push((tract.start, tract.parent));
    }
    rows.into_iter()
        .map(|(key, tracts)| {
            let borders = tracts
                .windows(2)
                .filter(|pair| pair[0].1 != pair[1].1)
                .map(|pair| pair[1].0 - 1)
                .collect();
            (key, borders)
        })
        .collect()
}

/// Los bordes del mismo pedigrí simulado por msprime
/// (`tests/crosses/pedigree.py`).
fn msprime_borders(map: &Path, design: &str, lines: usize, seed: u64) -> Borders {
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/crosses/pedigree.py");
    let sequences: Vec<String> = SEQUENCES
        .iter()
        .map(|(name, length)| format!("{name}:{length}"))
        .collect();
    let output = Command::new(locked_python())
        .arg("-I")
        .arg(&script)
        .arg(map)
        .arg(sequences.join(","))
        .arg(design)
        .arg(lines.to_string())
        .arg(seed.to_string())
        .output()
        .unwrap_or_else(|error| panic!("no se pudo ejecutar Python ({error})"));
    assert!(
        output.status.success(),
        "pedigree.py falló: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let borders = fields[4]
                .split_whitespace()
                .map(|b| b.parse().unwrap())
                .collect();
            (
                (
                    fields[0].parse().unwrap(),
                    fields[1].parse().unwrap(),
                    fields[2].to_owned(),
                ),
                borders,
            )
        })
        .collect()
}

/// Por (línea, secuencia), dos estadísticos que no dependen del orden de
/// las copias: el número de tramos por `parent` de las dos copias juntas y
/// la longitud del primer tramo más corto de las dos.
fn statistics(borders: &Borders) -> (Vec<f64>, Vec<f64>) {
    let lengths: BTreeMap<&str, usize> = SEQUENCES.into_iter().collect();
    let mut by_unit: BTreeMap<(usize, &str), Vec<&Vec<usize>>> = BTreeMap::new();
    for ((line, _, sequence), list) in borders {
        by_unit
            .entry((*line, sequence.as_str()))
            .or_default()
            .push(list);
    }
    let mut tracts = Vec::new();
    let mut first = Vec::new();
    for ((_, sequence), copies) in by_unit {
        assert_eq!(copies.len(), 2);
        tracts.push(copies.iter().map(|c| c.len() + 1).sum::<usize>() as f64);
        let shortest = copies
            .iter()
            .map(|c| c.first().copied().unwrap_or(lengths[sequence]))
            .min()
            .unwrap();
        first.push(shortest as f64);
    }
    (tracts, first)
}

/// El estadístico de Kolmogorov-Smirnov de dos muestras.
fn two_sample_ks(a: &[f64], b: &[f64]) -> f64 {
    let mut a = a.to_vec();
    let mut b = b.to_vec();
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

/// El umbral del KS de dos muestras con falsa alarma 10⁻³ (con valores
/// repetidos, como el número de tramos, es conservador).
fn threshold(n: usize, m: usize) -> f64 {
    1.95 * ((n + m) as f64 / (n * m) as f64).sqrt()
}

/// Todos los bordes de `chr1` en la zona que alterna caen en huecos pares.
fn odd_borders(borders: &Borders) -> (usize, usize) {
    let inside: Vec<usize> = borders
        .iter()
        .filter(|((_, _, sequence), _)| sequence == "chr1")
        .flat_map(|(_, list)| list.iter().copied())
        .filter(|b| *b < ALTERNATING)
        .collect();
    let odd = inside.iter().filter(|b| *b % 2 == 1).count();
    (inside.len(), odd)
}

/// **gps frente a msprime con pedigrí fijo** (V3-VAL-19): una RIL F6 y un
/// BC3 de 300 líneas en gps y de 600 en msprime, con el mismo mapa en las
/// dos secuencias de [`SEQUENCES`]. Por (línea, secuencia), el número de
/// tramos por `parent` de las dos copias y la longitud del primer tramo más
/// corto tienen la misma distribución: el KS de dos muestras no pasa del
/// umbral de falsa alarma 10⁻³ (cuatro comparaciones: 4·10⁻³ en total).
/// Además, exacto: en los dos programas, todo borde de la zona que alterna
/// cae en un hueco par (el convenio del mapa de la cuestión 2 es el de
/// msprime). Mueren la RIL que no acumula los entrecruzamientos de cada
/// generación y el mapa desplazado una base (los bordes de gps, en huecos
/// impares).
#[test]
fn the_ril_and_the_backcross_match_msprime_with_a_fixed_pedigree() {
    let dir = workdir("crosses_judge");
    let map = dir.join("mapa.txt");
    write_map(&map);
    let sequences: Vec<String> = SEQUENCES
        .iter()
        .map(|(name, length)| format!("{{ id = \"{name}\", length = {length} }}"))
        .collect();
    let recombination = "recombination_map = \"mapa.txt\"";
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{}]\n[[populations]]\nid = \"P1\"\nsize = \
         1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
        sequences.join(", "),
        [
            cross("R", "ril", 300, recombination, "generation = 6\n"),
            cross("B", "backcross", 300, recombination, "backcrosses = 3\n"),
        ]
        .concat()
    );
    let path = dir.join("out.toml");
    fs::write(&path, config).unwrap();
    let out = dir.join("out");
    run_ok(&path, &out, 2);
    for (id, design, seed) in [("R", "ril:6", 27), ("B", "bc:3", 28)] {
        let ours = gps_borders(&out, id);
        let theirs = msprime_borders(&map, design, 600, seed);
        assert_eq!(ours.len(), 300 * 2 * SEQUENCES.len(), "{id}");
        assert_eq!(theirs.len(), 600 * 2 * SEQUENCES.len(), "{id}");
        for (who, borders) in [("gps", &ours), ("msprime", &theirs)] {
            let (inside, odd) = odd_borders(borders);
            assert!(inside > 100, "{id} {who}: {inside}");
            assert_eq!(odd, 0, "{id} {who}: odd gaps in the alternating map");
        }
        let (our_tracts, our_first) = statistics(&ours);
        let (their_tracts, their_first) = statistics(&theirs);
        let limit = threshold(our_tracts.len(), their_tracts.len());
        let d = two_sample_ks(&our_tracts, &their_tracts);
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        assert!(
            d < limit,
            "{id}: tracts KS {d} > {limit} (means {} and {})",
            mean(&our_tracts),
            mean(&their_tracts)
        );
        let d = two_sample_ks(&our_first, &their_first);
        assert!(d < limit, "{id}: first tract KS {d} > {limit}");
    }
}

/// El KS de dos muestras: cero entre una muestra y sí misma, uno entre
/// dos que no se tocan, y con valores repetidos, la mayor diferencia entre
/// las dos distribuciones acumuladas.
#[test]
fn the_two_sample_statistic_is_the_largest_gap_between_the_distributions() {
    assert_eq!(two_sample_ks(&[1.0, 2.0, 3.0], &[1.0, 2.0, 3.0]), 0.0);
    assert_eq!(two_sample_ks(&[1.0, 2.0], &[3.0, 4.0]), 1.0);
    assert_eq!(
        two_sample_ks(&[1.0, 1.0, 2.0, 2.0], &[1.0, 2.0, 2.0, 2.0]),
        0.25
    );
}
