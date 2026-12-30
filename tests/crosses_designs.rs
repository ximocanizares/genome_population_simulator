//! **Los diseños de la entrega 27** (retrocruce, RIL, doble haploide, mapa
//! de recombinación y purificación;
//! `design/especificaciones-version-3-0.1.md`, sección 14): segregación del
//! BC y del DH, heterocigosis de la RIL, número y posición de los
//! entrecruzamientos en el DH, con tasa y con mapa, función de mapa,
//! expansión del mapa en la RIL, garantías de las semillas, recuentos de
//! `scenario.json` y errores que dependen de los ficheros.
//!
//! Los oráculos son de la prueba: las cifras esperadas salen de las
//! fórmulas de la especificación, y la distribución acumulada del mapa, del
//! propio fichero del mapa, leído aquí. Las pruebas estadísticas llevan
//! semilla fija (la de [`common::SEED`]) y declaran su tasa de falsa alarma.
//! La identidad con la procedencia, los parentales sin cambios y Mendel con
//! los diseños nuevos están en `tests/crosses.rs`, con sus fixtures; el juez
//! de msprime, en `tests/crosses_judge.rs`.

mod common;

use std::fs;
use std::path::{Path, PathBuf};

use common::crosses::{
    Tract, alleles, cross, crossover_statistics, kolmogorov_smirnov, marker_fixture,
    parent_borders, read_ancestry, read_truth_columns,
};
use common::{SEED, gps, run_ok, workdir};

/// Escribe `<name>.toml` en `dir` y lo ejecuta con dos hilos en
/// `dir/<name>`.
fn run(dir: &Path, name: &str, config: &str) -> PathBuf {
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, config).unwrap();
    let out = dir.join(name);
    run_ok(&path, &out, 2);
    out
}

fn scenario_json(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

/// Los genotipos de los descendientes numerados del cruce `id` en cada
/// registro de la verdad de un [`marker_fixture`]: la suma de sus dos
/// alelos (0, AA; 1, AB; 2, BB) por (descendiente, secuencia).
fn genotype_classes(out: &Path, id: &str) -> Vec<usize> {
    let (samples, records) = read_truth_columns(out);
    let prefix = format!("{id}_");
    let columns: Vec<usize> = samples
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            s.strip_prefix(&prefix)
                .is_some_and(|n| n.chars().all(|c| c.is_ascii_digit()))
        })
        .map(|(column, _)| column)
        .collect();
    assert!(!columns.is_empty(), "{id}");
    records
        .iter()
        .flat_map(|record| {
            columns
                .iter()
                .map(|column| alleles(&record[9 + column]).iter().sum())
        })
        .collect()
}

/// La fracción de `classes` iguales a `class`.
fn fraction(classes: &[usize], class: usize) -> f64 {
    classes.iter().filter(|c| **c == class).count() as f64 / classes.len() as f64
}

/// Exige que `observed`, una fracción sobre `n` muestras independientes, no
/// se aleje de `expected` más de 4 errores típicos (falsa alarma 6·10⁻⁵).
fn near(observed: f64, expected: f64, n: usize, what: &str) {
    let sd = (expected * (1.0 - expected) / n as f64).sqrt();
    assert!(
        (observed - expected).abs() < 4.0 * sd,
        "{what}: {observed} against {expected} ± {}",
        4.0 * sd
    );
}

/// **Segregación del retrocruce y del DH** (V3-VAL-06, y la heterocigosis
/// del BC*n* de V3-CRU-03): 50 secuencias de 500 bases con un SNP en la
/// primera en que A y B son homocigotos distintos, y una tasa de 10⁻⁸ (la
/// copia con que empieza cada gameto lo decide todo; cada secuencia es una
/// muestra independiente). En el BC1 (60 descendientes, 3000 genotipos),
/// AA y AB 1 : 1 y nunca BB; en el BC3 (100, 5000), heterocigosis (½)³; en
/// el DH (60, 3000), AA y BB 1 : 1 y ningún heterocigoto. Cada fracción, a
/// menos de 4 errores típicos (falsa alarma 6·10⁻⁵ cada una). Mueren: el DH
/// que duplica siempre la copia 1 de la F1 (todo AA), el retrocruce a B
/// (BB), un retrocruce de más o de menos (¼ o 1/16 en el BC3) y el BC que
/// no recombina la planta anterior.
#[test]
fn backcross_and_doubled_haploids_segregate_one_to_one() {
    let dir = workdir("designs_segregation");
    let rate = "recombination_rate = 1e-8";
    let crosses = [
        cross("B", "backcross", 60, rate, ""),
        cross("C", "backcross", 100, rate, "backcrosses = 3\n"),
        cross("D", "dh", 60, rate, ""),
    ]
    .concat();
    let out = run(&dir, "out", &marker_fixture(&dir, 50, 500, &crosses));
    let bc1 = genotype_classes(&out, "B");
    assert_eq!(bc1.len(), 3000);
    assert_eq!(fraction(&bc1, 2), 0.0);
    near(fraction(&bc1, 1), 0.5, bc1.len(), "BC1 heterozygotes");
    let bc3 = genotype_classes(&out, "C");
    assert_eq!(bc3.len(), 5000);
    assert_eq!(fraction(&bc3, 2), 0.0);
    near(fraction(&bc3, 1), 0.125, bc3.len(), "BC3 heterozygotes");
    let dh = genotype_classes(&out, "D");
    assert_eq!(dh.len(), 3000);
    assert_eq!(fraction(&dh, 1), 0.0);
    near(fraction(&dh, 2), 0.5, dh.len(), "DH BB");
}

/// **Heterocigosis de la RIL** (V3-VAL-07), contada por línea y secuencia,
/// no por sitio: con el fixture de la segregación, 200 líneas F6 y 200 F3
/// (10 000 muestras independientes cada una), la fracción de heterocigotos
/// es (½)^(g−1): 3,125 % y 25 %, a menos de 4 errores típicos (falsa
/// alarma 6·10⁻⁵ cada una). Mueren una generación de más o de menos (en la
/// F6, 1,56 % o 6,25 %: a 9 y 18 errores típicos) y el cruce entre
/// hermanos (que baja mucho más despacio).
#[test]
fn ril_heterozygosity_halves_each_generation() {
    let dir = workdir("designs_ril_heterozygosity");
    let rate = "recombination_rate = 1e-8";
    let crosses = [
        cross("R", "ril", 200, rate, "generation = 6\n"),
        cross("S", "ril", 200, rate, "generation = 3\n"),
    ]
    .concat();
    let out = run(&dir, "out", &marker_fixture(&dir, 50, 500, &crosses));
    let f6 = genotype_classes(&out, "R");
    assert_eq!(f6.len(), 10_000);
    near(fraction(&f6, 1), 1.0 / 32.0, f6.len(), "F6 heterozygotes");
    let f3 = genotype_classes(&out, "S");
    near(fraction(&f3, 1), 0.25, f3.len(), "F3 heterozygotes");
    // Las homocigotas se reparten entre AA y BB.
    near(
        fraction(&f6, 0),
        (1.0 - 1.0 / 32.0) / 2.0,
        f6.len(),
        "F6 AA",
    );
}

/// **Número y posición de los entrecruzamientos en el DH** (V3-VAL-08 y
/// V3-VAL-09): una secuencia de 100 kb sin variantes y una tasa de 10⁻⁵, un
/// Morgan; 400 DH, cada uno un gameto de la planta F1 (cuyas copias son
/// enteras de A y de B), contados en `ancestry.tsv` por los bordes en que
/// cambia `parent` en la copia 1 (la 2 tiene las mismas filas). El número es
/// de Poisson de media 1 (a menos de 0,2, 4 errores típicos, falsa alarma
/// 6·10⁻⁵; el índice de dispersión, a menos de 0,3) y las posiciones son
/// uniformes (Kolmogorov-Smirnov por debajo de 1,95/√n, falsa alarma 10⁻³).
/// Muere el DH que duplica una copia al azar de la F1 sin recombinar
/// (ningún borde) y la tasa por dos.
#[test]
fn doubled_haploid_crossovers_are_poisson_and_uniform() {
    let dir = workdir("designs_dh_crossovers");
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 100001 }}]\n\
         [[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
        cross("D", "dh", 400, "recombination_rate = 1e-5", "")
    );
    let out = run(&dir, "out", &config);
    let tracts = read_ancestry(&out);
    let rows = |copy: usize| -> Vec<(String, usize, usize, String, usize)> {
        tracts
            .iter()
            .filter(|t| t.copy == copy && t.individual != "D_F1")
            .map(|t| {
                (
                    t.individual.clone(),
                    t.start,
                    t.end,
                    t.parent.clone(),
                    t.parent_copy,
                )
            })
            .collect()
    };
    assert_eq!(rows(1), rows(2));
    let borders = parent_borders(&tracts, |t| t.individual != "D_F1" && t.copy == 1);
    assert_eq!(borders.len(), 400);
    let (mean, dispersion, ks, n) = crossover_statistics(&borders, 100_000);
    assert!((mean - 1.0).abs() < 0.2, "mean {mean}");
    assert!((dispersion - 1.0).abs() < 0.3, "dispersion {dispersion}");
    assert!(ks < 1.95 / (n as f64).sqrt(), "KS {ks} over {n}");
}

/// La cabecera de un mapa HapMap.
const MAP_HEADER: &str = "Chromosome Position(bp) Rate(cM/Mb)\n";

/// **Las posiciones siguen el mapa y su punto caliente** (V3-VAL-09 con
/// mapa, V3-MEI-05): una secuencia de 100 001 bases con un mapa que empieza
/// en la posición 1000 (las 1000 primeras bases se rellenan con la tasa de
/// la primera fila, con su aviso y su anotación, V2-REC-03), 100 cM/Mb de
/// fondo y un punto caliente de 10 000 cM/Mb entre las posiciones 40 000 y
/// 50 000: 1,09 Morgan, el 92 % en el punto caliente. 400 DH, contados por
/// los bordes en que cambia `parent`. La media no se aleja de 1,09 más de
/// 0,21 (4 errores típicos), las posiciones siguen la distribución
/// acumulada del mapa, calculada aquí desde el fichero (Kolmogorov-Smirnov
/// por debajo de 1,95/√n, falsa alarma 10⁻³), y la fracción en el punto
/// caliente, la suya. Muere con las posiciones uniformes que ignoran el
/// mapa (el KS pasa de 0,4).
#[test]
fn crossovers_follow_the_map_and_its_hotspot() {
    let dir = workdir("designs_map_hotspot");
    fs::write(
        dir.join("mapa.txt"),
        format!("{MAP_HEADER}chr1 1000 100\nchr1 40000 10000\nchr1 50000 100\n"),
    )
    .unwrap();
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 100001 }}]\n\
         [[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
        cross("D", "dh", 400, "recombination_map = \"mapa.txt\"", "")
    );
    let path = dir.join("out.toml");
    fs::write(&path, config).unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        path.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--no-reads",
    ]);
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{stderr}");
    assert!(
        stderr.contains(
            "gps: aviso: el cruce «D»: recombination_map mapa.txt: la secuencia «chr1» empieza \
             en la posición 1000 del mapa; sus primeras 1000 bases no tenían tasa y se \
             rellenaron con la de su primera fila, 1e-6 por base y meiosis\n"
        ),
        "{stderr}"
    );
    let echo = &scenario_json(&out)["parameters"]["crosses"][0];
    assert!(echo["recombination_rate"].is_null());
    assert_eq!(echo["recombination_map"]["file"], "mapa.txt");
    assert_eq!(
        echo["recombination_map"]["filled_bases"],
        serde_json::json!([{"sequence": "chr1", "bases": 1000}])
    );
    // La distribución acumulada del mapa sobre los huecos 1 a 100 000: el
    // hueco g toma la tasa del tramo que contiene la base g (base 0).
    let total = 39_999.0 * 1e-6 + 10_000.0 * 1e-4 + 50_001.0 * 1e-6;
    let cdf = |x: f64| {
        let below = |a: f64, b: f64| (x.min(b) - a).max(0.0);
        (below(0.0, 40_000.0) * 1e-6
            + below(40_000.0, 50_000.0) * 1e-4
            + below(50_000.0, 100_001.0) * 1e-6)
            / total
    };
    let borders = parent_borders(&read_ancestry(&out), |t| {
        t.individual != "D_F1" && t.copy == 1
    });
    assert_eq!(borders.len(), 400);
    let counts: Vec<usize> = borders.iter().map(Vec::len).collect();
    let mean = counts.iter().sum::<usize>() as f64 / 400.0;
    assert!(
        (mean - total).abs() < 4.0 * (total / 400.0).sqrt(),
        "mean {mean}"
    );
    let mut positions: Vec<f64> = borders.iter().flatten().map(|b| (b - 1) as f64).collect();
    let n = positions.len();
    let hot = positions
        .iter()
        .filter(|g| (40_000.0..50_000.0).contains(*g))
        .count();
    near(hot as f64 / n as f64, 1.0 / total, n, "hotspot fraction");
    let ks = kolmogorov_smirnov(&mut positions, cdf);
    assert!(ks < 1.95 / (n as f64).sqrt(), "KS {ks} over {n}");
}

/// **Cada fila del mapa empieza en su propia base** (V3-MEI-05, cuestión
/// 2), exacta: diez secuencias de 4001 bases con un mapa que alterna 10 000
/// cM/Mb en las posiciones pares y 0 en las impares. El hueco `g` (entre
/// las bases `g` y `g + 1` en base 1) toma la tasa de la fila que cubre la
/// base `g + 1`, la de la posición `g`: solo recombinan los huecos pares, y
/// todo borde en que cambia `parent` en los DH empieza en una base impar.
/// Con 200 DH a 0,2 Morgan por secuencia salen unos 400 bordes; el mapa
/// desplazado una base los pone todos en bases pares.
#[test]
fn each_map_row_starts_at_its_own_base() {
    let dir = workdir("designs_map_alternating");
    let names: Vec<String> = (0..10).map(|i| format!("c{i}")).collect();
    let mut map = String::from(MAP_HEADER);
    for name in &names {
        for position in 0..4001 {
            let rate = if position % 2 == 0 { 10_000 } else { 0 };
            map.push_str(&format!("{name} {position} {rate}\n"));
        }
    }
    fs::write(dir.join("mapa.txt"), map).unwrap();
    let sequences: Vec<String> = names
        .iter()
        .map(|name| format!("{{ id = \"{name}\", length = 4001 }}"))
        .collect();
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{}]\n[[populations]]\nid = \"P1\"\nsize = \
         1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
        sequences.join(", "),
        cross("D", "dh", 200, "recombination_map = \"mapa.txt\"", "")
    );
    let out = run(&dir, "out", &config);
    let borders = parent_borders(&read_ancestry(&out), |t| {
        t.individual != "D_F1" && t.copy == 1
    });
    let starts: Vec<usize> = borders.into_iter().flatten().collect();
    assert!(starts.len() > 250, "{}", starts.len());
    let even: Vec<&usize> = starts.iter().filter(|b| *b % 2 == 0).collect();
    assert!(
        even.is_empty(),
        "{} borders start at an even base",
        even.len()
    );
}

/// La probabilidad de que la procedencia por `parent` de la copia 1 de los
/// descendientes del cruce `id` cambie entre las bases `from` y `to` de cada
/// secuencia, y el número de pares (descendiente, secuencia).
fn recombinant_fraction(tracts: &[Tract], id: &str, from: usize, to: usize) -> (f64, usize) {
    let prefix = format!("{id}_");
    let plant = format!("{id}_F1");
    let mut pairs = std::collections::BTreeMap::new();
    for tract in tracts
        .iter()
        .filter(|t| t.copy == 1 && t.individual.starts_with(&prefix) && t.individual != plant)
    {
        for (slot, base) in [from, to].into_iter().enumerate() {
            if tract.start <= base && base <= tract.end {
                pairs
                    .entry((tract.individual.clone(), tract.sequence.clone()))
                    .or_insert([String::new(), String::new()])[slot]
                    .clone_from(&tract.parent);
            }
        }
    }
    let n = pairs.len();
    let recombinant = pairs.values().filter(|[a, b]| a != b).count();
    (recombinant as f64 / n as f64, n)
}

/// **La función de mapa de Haldane** (V3-VAL-10), en DH: ocho secuencias de
/// 20 001 bases a 10⁻⁴ (2 Morgan) y 300 DH, 2400 pares (DH, secuencia)
/// independientes. Entre la base 1 y la 5001 (50 cM) la fracción de
/// recombinantes por `parent` es ½(1 − e^(−1)) = 0,316, y entre la 1 y la
/// 10 001 (100 cM), ½(1 − e^(−2)) = 0,432, cada una a menos de 4 errores
/// típicos (falsa alarma 6·10⁻⁵). Muere el gameto que cambia de copia una
/// sola vez (0,393 y 0,632: a 8 y 20 errores típicos) y el DH sin
/// recombinar (0).
#[test]
fn recombinant_fractions_follow_haldane() {
    let dir = workdir("designs_haldane");
    let sequences: Vec<String> = (0..8)
        .map(|i| format!("{{ id = \"h{i}\", length = 20001 }}"))
        .collect();
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{}]\n[[populations]]\nid = \"P1\"\nsize = \
         1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
        sequences.join(", "),
        cross("D", "dh", 300, "recombination_rate = 1e-4", "")
    );
    let out = run(&dir, "out", &config);
    let tracts = read_ancestry(&out);
    let (half, n) = recombinant_fraction(&tracts, "D", 1, 5001);
    assert_eq!(n, 2400);
    near(half, 0.5 * (1.0 - (-1.0_f64).exp()), n, "50 cM");
    let (one, n) = recombinant_fraction(&tracts, "D", 1, 10_001);
    near(one, 0.5 * (1.0 - (-2.0_f64).exp()), n, "100 cM");
}

/// **La expansión del mapa en la RIL** (V3-VAL-11): diez secuencias de
/// 1001 bases a 10⁻⁴ (10 cM entre la primera base y la última) y 200 RIL
/// F20, 2000 pares (línea, secuencia) independientes. La fracción de
/// recombinantes por `parent` en la copia 1 es la del límite, 2r/(1 + 2r)
/// con r = ½(1 − e^(−0,2)): 0,153 (en la F20 la distancia al límite es del
/// orden de (½)¹⁹), a menos de 4 errores típicos (falsa alarma 6·10⁻⁵).
/// Muere la RIL que no acumula los entrecruzamientos de cada generación (la
/// r de una meiosis, 0,091: a 8 errores típicos).
#[test]
fn ril_expands_the_map() {
    let dir = workdir("designs_ril_expansion");
    let sequences: Vec<String> = (0..10)
        .map(|i| format!("{{ id = \"e{i}\", length = 1001 }}"))
        .collect();
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{}]\n[[populations]]\nid = \"P1\"\nsize = \
         1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
        sequences.join(", "),
        cross(
            "R",
            "ril",
            200,
            "recombination_rate = 1e-4",
            "generation = 20\n"
        )
    );
    let out = run(&dir, "out", &config);
    let (observed, n) = recombinant_fraction(&read_ancestry(&out), "R", 1, 1001);
    assert_eq!(n, 2000);
    let r = 0.5 * (1.0 - (-0.2_f64).exp());
    near(observed, 2.0 * r / (1.0 + 2.0 * r), n, "RIL F20 at 10 cM");
}

/// Las filas de `ancestry.tsv` de los individuos del cruce `id`, con el
/// número del descendiente sin ceros a la izquierda.
fn rows_of(out: &Path, id: &str) -> Vec<Tract> {
    let prefix = format!("{id}_");
    read_ancestry(out)
        .into_iter()
        .filter(|t| t.individual.starts_with(&prefix))
        .map(|t| {
            let suffix = &t.individual[prefix.len()..];
            let individual = match suffix.parse::<usize>() {
                Ok(n) => format!("{prefix}{n}"),
                Err(_) => t.individual.clone(),
            };
            Tract { individual, ..t }
        })
        .collect()
}

/// **Las garantías de las semillas con los diseños nuevos** (V3-VAL-16,
/// segunda y cuarta garantías de V3-SEM-02): una RIL F4, un BC2, un DH y una
/// F2 con los parentales purificados, de 9 descendientes; después, de 10
/// (cambia el ancho de los nombres: `R_1` pasa a `R_01`) y con otra RIL
/// delante. Las filas de `ancestry.tsv` y las columnas de la verdad de los
/// individuos que ya había son las mismas. Muere si el flujo de un
/// descendiente sale de su nombre (con el ancho de los ceros), del número
/// de orden del cruce o del tamaño. No puede fallar si un flujo sale del
/// nombre de un purificado o de una planta (`R_A`, `R_F1`), que no cambian
/// al crecer: eso lo vigila la huella congelada de
/// [`the_lineages_of_the_five_designs_are_frozen`].
#[test]
fn the_new_designs_keep_their_lineages_when_size_grows_or_a_cross_is_added() {
    let dir = workdir("designs_seeds");
    let config = |size: usize, extra: &str| {
        let rate = "recombination_rate = 1e-4";
        format!(
            "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 6000 }}, {{ \
             id = \"chr2\", length = 3000 }}]\n[snvs]\nsnps = 80\nindels = 8\n[[populations]]\nid = \
             \"P1\"\nsize = 1\nfrequencies = {{ model = \"uniform\", min = 0.3, max = 0.7 }}\n\
             [[populations]]\nid = \"P2\"\nsize = 1\nfrequencies = {{ model = \"uniform\", min = \
             0.3, max = 0.7 }}\n{extra}{}",
            [
                cross("R", "ril", size, rate, "generation = 4\n"),
                cross("B", "backcross", size, rate, "backcrosses = 2\n"),
                cross("D", "dh", size, rate, ""),
                cross("I", "f2", size, rate, "inbred_parents = true\n"),
            ]
            .concat()
        )
    };
    let small = run(&dir, "small", &config(9, ""));
    let large = run(
        &dir,
        "large",
        &config(
            10,
            &cross(
                "W",
                "ril",
                3,
                "recombination_rate = 1e-4",
                "generation = 3\n",
            ),
        ),
    );
    for id in ["R", "B", "D", "I"] {
        let tenth = format!("{id}_10");
        let expected = rows_of(&small, id);
        assert!(expected.iter().any(|t| t.start > 1), "{id}");
        let grown: Vec<Tract> = rows_of(&large, id)
            .into_iter()
            .filter(|t| t.individual != tenth)
            .collect();
        assert_eq!(grown, expected, "{id}");
    }
    let (small_samples, small_records) = read_truth_columns(&small);
    let (large_samples, large_records) = read_truth_columns(&large);
    assert_eq!(small_records.len(), large_records.len());
    let rename = |id: &str| match id.split_once('_') {
        Some((cross, n))
            if ["R", "B", "D", "I"].contains(&cross) && n.chars().all(|c| c.is_ascii_digit()) =>
        {
            format!("{cross}_0{n}")
        }
        _ => id.to_owned(),
    };
    for (column, sample) in small_samples.iter().enumerate() {
        let other = large_samples
            .iter()
            .position(|s| *s == rename(sample))
            .unwrap_or_else(|| panic!("{sample}"));
        for (a, b) in small_records.iter().zip(&large_records) {
            assert_eq!(a[..9], b[..9]);
            assert_eq!(a[9 + column], b[9 + other], "{sample}");
        }
    }
}

/// **La huella congelada de los linajes** (V3-SEM-01 y V3-SEM-02): un
/// escenario pequeño con los cinco diseños (F1, F2 con los parentales
/// purificados, BC2, RIL F4 y DH, de tres descendientes) da siempre el
/// mismo `ancestry.tsv` y los mismos registros de la verdad (sin la
/// cabecera, que lleva la versión). Muere con cualquier cambio del esquema
/// de flujos de `src/cross.rs` (el nombre de un purificado o de una planta
/// en vez de su número, otra generación, otra posición) o del sorteo de una
/// meiosis. Si un cambio deliberado del esquema la rompe, la huella se
/// actualiza en el mismo cambio, diciéndolo.
#[test]
fn the_lineages_of_the_five_designs_are_frozen() {
    let dir = workdir("designs_frozen");
    let rate = "recombination_rate = 1e-4";
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 8000 }}, {{ \
         id = \"chr2\", length = 5000 }}]\n[snvs]\nsnps = 60\nindels = 6\n[[populations]]\nid = \
         \"P1\"\nsize = 1\nfrequencies = {{ model = \"uniform\", min = 0.3, max = 0.7 }}\n\
         [[populations]]\nid = \"P2\"\nsize = 1\nfrequencies = {{ model = \"uniform\", min = \
         0.3, max = 0.7 }}\n{}",
        [
            cross("X", "f1", 3, rate, ""),
            cross("I", "f2", 3, rate, "inbred_parents = true\n"),
            cross("B", "backcross", 3, rate, "backcrosses = 2\n"),
            cross("R", "ril", 3, rate, "generation = 4\n"),
            cross("D", "dh", 3, rate, ""),
        ]
        .concat()
    );
    let out = run(&dir, "out", &config);
    // Los linajes tienen entrecruzamientos en todos los cruces (con un
    // linaje sin bordes, la huella vigilaría menos).
    let tracts = read_ancestry(&out);
    for id in ["X", "I", "B", "R", "D"] {
        let prefix = format!("{id}_");
        let borders = tracts
            .iter()
            .filter(|t| t.individual.starts_with(&prefix) && t.start > 1)
            .count();
        assert!(borders >= 3, "{id}: {borders}");
    }
    let ancestry = fs::read(out.join("ancestry.tsv")).unwrap();
    let (_, records) = read_truth_columns(&out);
    let records: Vec<String> = records.iter().map(|r| r.join("\t")).collect();
    assert_eq!(
        blake3::hash(&ancestry).to_hex().as_str(),
        "7ae88213639e014e6cf5e001cc0e47c560973557e2da809376bb580ac54a79c6"
    );
    assert_eq!(
        blake3::hash(records.join("\n").as_bytes())
            .to_hex()
            .as_str(),
        "8ce7f3595a1e015f48f7aebe26ba5e2fdcd1a82853f7bc3dcd5bd421c299cffd"
    );
}

/// **Añadir una secuencia no cambia los entrecruzamientos de las demás,
/// también con mapa** (tercera garantía de V3-SEM-02): sin variantes, con
/// una RIL y un DH purificado, cada uno con su mapa, y `chr0` delante de
/// `chr1` en el segundo escenario (con sus filas en el mapa), las filas de
/// `chr1` de `ancestry.tsv` son las mismas. Muere si el flujo de un gameto
/// lleva el índice de la secuencia en vez de su nombre.
#[test]
fn adding_a_sequence_keeps_the_crossovers_of_the_others_with_a_map() {
    let dir = workdir("designs_sequence_map");
    let chr1 = "chr1 0 5000\nchr1 8000 10000\n";
    fs::write(dir.join("uno.txt"), format!("{MAP_HEADER}{chr1}")).unwrap();
    fs::write(
        dir.join("dos.txt"),
        format!("{MAP_HEADER}chr0 0 3000\n{chr1}"),
    )
    .unwrap();
    let config = |sequences: &str, map: &str| {
        let recombination = format!("recombination_map = \"{map}\"");
        format!(
            "seed = \"{SEED}\"\n[reference]\nsequences = [{sequences}]\n[[populations]]\nid = \
             \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
            [
                cross("R", "ril", 10, &recombination, "generation = 5\n"),
                cross("D", "dh", 10, &recombination, "inbred_parents = true\n"),
            ]
            .concat()
        )
    };
    let one = run(
        &dir,
        "one",
        &config("{ id = \"chr1\", length = 20000 }", "uno.txt"),
    );
    let two = run(
        &dir,
        "two",
        &config(
            "{ id = \"chr0\", length = 15000 }, { id = \"chr1\", length = 20000 }",
            "dos.txt",
        ),
    );
    let of_chr1 = |out: &Path| -> Vec<Tract> {
        read_ancestry(out)
            .into_iter()
            .filter(|t| t.sequence == "chr1")
            .collect()
    };
    let expected = of_chr1(&one);
    assert!(expected.iter().filter(|t| t.start > 1).count() > 20);
    assert_eq!(of_chr1(&two), expected);
}

/// **Con el mismo parental dos veces, dos purificados distintos**
/// (V3-PAR-04, cuestión 6, y la quinta garantía de V3-SEM-02): un DH con
/// `inbred_parents` y `P_1`, heterocigoto, en los dos lados. Con seis
/// secuencias de 10 kb a un Morgan, `X_A` y `X_B` difieren en sus tramos y
/// en sus alelos (salen iguales por azar con probabilidad de unos 10⁻⁷).
/// Muere con un solo doble haploide para los dos.
#[test]
fn the_two_purified_parents_of_a_selfed_cross_differ() {
    let dir = workdir("designs_purified_selfing");
    let sequences: Vec<String> = (0..6)
        .map(|i| format!("{{ id = \"c{i}\", length = 10000 }}"))
        .collect();
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{}]\n[snvs]\nsnps = 600\n[[populations]]\n\
         id = \"P\"\nsize = 1\nfrequencies = {{ model = \"uniform\", min = 0.4, max = 0.6 }}\n\
         [[crosses]]\nid = \"X\"\ndesign = \"dh\"\nparents = [\"P_1\", \"P_1\"]\nsize = 2\n\
         inbred_parents = true\nrecombination_rate = 1e-4\n",
        sequences.join(", ")
    );
    let out = run(&dir, "out", &config);
    let tracts = read_ancestry(&out);
    let rows = |id: &str| -> Vec<(String, usize, usize, usize)> {
        tracts
            .iter()
            .filter(|t| t.individual == id && t.copy == 1)
            .map(|t| (t.sequence.clone(), t.start, t.end, t.parent_copy))
            .collect()
    };
    assert_ne!(rows("X_A"), rows("X_B"));
    let (samples, records) = read_truth_columns(&out);
    let column = |id: &str| samples.iter().position(|s| s == id).unwrap();
    assert!(
        records
            .iter()
            .any(|r| r[9 + column("X_A")] != r[9 + column("X_B")])
    );
    // Los dos, homocigotos en todo (V3-PAR-04).
    for id in ["X_A", "X_B"] {
        assert!(records.iter().all(|r| {
            let a = alleles(&r[9 + column(id)]);
            a[0] == a[1]
        }));
    }
}

/// **Los recuentos de `scenario.json`** (V3-VER-04) con los diseños nuevos:
/// una RIL F4 de tres líneas purificada cuenta aparte las meiosis de la
/// purificación y la de la planta F1, y una por generación de la 2 a la 4;
/// un BC3 de dos líneas, de la 2 a la 4; un DH de dos, la 2. El eco lleva
/// `generation`, `backcrosses` e `inbred_parents`, y los individuos (los
/// purificados incluidos) tienen su entrada con el cruce como población, en
/// el orden de V3-NOM-03.
///
/// Los recuentos se miden, no solo se exige que no sean cero: con 25
/// secuencias de 20 001 bases a 10⁻⁴ (2 Morgan cada una, 50 por gameto),
/// cada `drawn` es de Poisson de media gametos × 50 y debe quedar a menos
/// de 4 errores típicos (√media) de ella (falsa alarma 6·10⁻⁵ cada uno,
/// 11 recuentos: 7·10⁻⁴ en total). Gametos: 2 en la purificación (uno por
/// parental), 2 en cada planta F1, 6 por generación de la RIL, 4 por
/// generación del BC3 y 2 en el DH. Mueren el gameto de A del retrocruce
/// sin contar (la mitad: a 7 errores típicos), el purificado de B sin
/// contar (a 5) y la RIL que solo cuenta su primera línea (un tercio: a 11).
#[test]
fn scenario_json_counts_the_meioses_of_each_design() {
    let dir = workdir("designs_scenario_json");
    let rate = "recombination_rate = 1e-4";
    let sequences: Vec<String> = (0..25)
        .map(|i| format!("{{ id = \"c{i:02}\", length = 20001 }}"))
        .collect();
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{}]\n\
         [[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
        sequences.join(", "),
        [
            cross(
                "R",
                "ril",
                3,
                rate,
                "generation = 4\ninbred_parents = true\n"
            ),
            cross("B", "backcross", 2, rate, "backcrosses = 3\n"),
            cross("D", "dh", 2, rate, ""),
        ]
        .concat()
    );
    let out = run(&dir, "out", &config);
    let document = scenario_json(&out);
    let ids: Vec<(&str, &str)> = document["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| (i["id"].as_str().unwrap(), i["population"].as_str().unwrap()))
        .collect();
    assert_eq!(
        ids,
        [
            ("P1_1", "P1"),
            ("P2_1", "P2"),
            ("R_A", "R"),
            ("R_B", "R"),
            ("R_F1", "R"),
            ("R_1", "R"),
            ("R_2", "R"),
            ("R_3", "R"),
            ("B_F1", "B"),
            ("B_1", "B"),
            ("B_2", "B"),
            ("D_F1", "D"),
            ("D_1", "D"),
            ("D_2", "D"),
        ]
    );
    let parameters = &document["parameters"]["crosses"];
    assert_eq!(parameters[0]["generation"], 4);
    assert_eq!(parameters[0]["inbred_parents"], true);
    assert_eq!(parameters[1]["backcrosses"], 3);
    assert_eq!(parameters[1]["inbred_parents"], false);
    assert!(parameters[2].get("generation").is_none());
    assert!(document["crosses"][1]["crossovers"]["purification"].is_null());
    assert!(document["crosses"][2]["crossovers"]["purification"].is_null());
    // Morgan por gameto.
    const MORGANS: f64 = 50.0;
    let check = |what: String, counts: &serde_json::Value, gametes: f64| {
        let drawn = counts["drawn"].as_u64().unwrap() as f64;
        let expected = gametes * MORGANS;
        assert!(
            (drawn - expected).abs() < 4.0 * expected.sqrt(),
            "{what}: {drawn} entrecruzamientos, se esperaban {expected}"
        );
    };
    let crossovers = |index: usize| &document["crosses"][index]["crossovers"];
    check("R purification".into(), &crossovers(0)["purification"], 2.0);
    for (index, (id, lines, generations)) in [
        ("R", 3.0, vec![2, 3, 4]),
        ("B", 2.0, vec![2, 3, 4]),
        ("D", 2.0, vec![2]),
    ]
    .into_iter()
    .enumerate()
    {
        check(
            format!("{id} f1_plant"),
            &crossovers(index)["f1_plant"],
            2.0,
        );
        let listed = crossovers(index)["generations"].as_array().unwrap();
        let numbers: Vec<u64> = listed
            .iter()
            .map(|g| g["generation"].as_u64().unwrap())
            .collect();
        assert_eq!(numbers, generations, "{id}");
        // Dos gametos por línea, salvo el DH, que duplica uno.
        let gametes = if id == "D" { lines } else { 2.0 * lines };
        for generation in listed {
            check(
                format!("{id} generation {}", generation["generation"]),
                generation,
                gametes,
            );
        }
    }
}

/// Ejecuta `gps run` y exige que falle sin dejar salida; devuelve el error.
fn run_fails(dir: &Path, config: &str) -> String {
    let path = dir.join("config.toml");
    fs::write(&path, config).unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        path.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
    assert!(!out.exists());
    String::from_utf8(result.stderr).unwrap()
}

/// **Los errores del mapa de un cruce con una referencia de un FASTA**
/// (V3-MEI-05, V3-VAL-18): las secuencias se conocen al cargarlo; una
/// secuencia de la referencia sin filas y una del mapa que no está en la
/// referencia son errores que nombran el cruce y no dejan salida. El mapa se
/// comprueba nada más cargar la referencia, antes que los fundadores: con
/// `[founders]` y un intérprete de Python que no existe, el error es el del
/// mapa (muere si la comprobación vuelve a hacerse al construir los cruces,
/// después de msprime: el error sería el del intérprete). Los de la
/// configuración (con la referencia simulada) están en las pruebas
/// unitarias de `src/config.rs`.
#[test]
fn a_cross_map_is_checked_against_a_supplied_reference() {
    let dir = workdir("designs_map_errors");
    common::crosses::write_reference(
        &dir.join("ref.fa"),
        &[
            ("chr1".into(), b"ACGT".repeat(500)),
            ("chr2".into(), b"ACGT".repeat(300)),
        ],
    );
    fs::write(dir.join("corto.txt"), format!("{MAP_HEADER}chr1 0 1\n")).unwrap();
    fs::write(
        dir.join("ajeno.txt"),
        format!("{MAP_HEADER}chr1 0 1\nchr2 0 1\nchr3 0 1\n"),
    )
    .unwrap();
    let config = |map: &str| {
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[[populations]]\nid = \"P1\"\n\
             size = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n{}",
            cross("Q", "dh", 2, &format!("recombination_map = \"{map}\""), "")
        )
    };
    let error = run_fails(&dir, &config("corto.txt"));
    assert!(
        error.contains(
            "el cruce «Q»: recombination_map corto.txt: la secuencia «chr2» de la referencia no \
             tiene filas en el mapa"
        ),
        "{error}"
    );
    let error = run_fails(&dir, &config("ajeno.txt"));
    assert!(
        error.contains(
            "el cruce «Q»: recombination_map ajeno.txt, línea 4: la secuencia «chr3» no está en \
             la referencia"
        ),
        "{error}"
    );
    fs::write(
        dir.join("modelo.yaml"),
        "time_units: generations\ndemes:\n  - name: P1\n    epochs:\n      - start_size: 100\n",
    )
    .unwrap();
    let error = run_fails(
        &dir,
        &format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[founders]\nmodel = \
             \"modelo.yaml\"\nsnp_rate = 1e-7\nrecombination_rate = 1e-8\npython = \
             \"/no/existe/python\"\n[[populations]]\nid = \"P1\"\nsize = 2\n[[crosses]]\nid \
             = \"Q\"\ndesign = \"dh\"\nparents = [\"P1_1\", \"P1_2\"]\nsize = 2\n\
             recombination_map = \"corto.txt\"\n"
        ),
    );
    assert!(
        error.contains("el cruce «Q»: recombination_map corto.txt: la secuencia «chr2»"),
        "{error}"
    );
}

/// Ejecuta `gps batch` sobre `template` y `table` en `out`, sin lecturas, y
/// devuelve su salida estándar; exige que acabe bien.
fn batch_ok(template: &Path, table: &Path, out: &Path) -> String {
    let output = gps(&[
        "batch",
        template.to_str().unwrap(),
        table.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
        "--no-reads",
        "--jobs",
        "2",
        "--threads",
        "1",
    ]);
    assert!(
        output.status.success(),
        "gps batch failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

/// Las filas de `batch.tsv`, campo a campo, sin la cabecera.
fn batch_summary(out: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(out.join("batch.tsv"))
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

/// **El mapa de un cruce entra en la huella de reanudación de un lote**
/// (V3-LOT-01, como V2-LOT-03): con una plantilla cuyo cruce lleva
/// `recombination_map` y su tamaño como hueco de la tabla, reanudar con el
/// mismo mapa salta los escenarios; una línea en blanco al final del mapa
/// (que no es una fila: el mapa leído es el mismo) cambia `config_hash` de
/// todos, que se rehacen con la misma verdad. Muere si el mapa del cruce no
/// entra en la huella.
#[test]
fn changing_a_cross_map_redoes_the_batch() {
    let dir = workdir("designs_batch_map");
    let template = dir.join("template.toml");
    fs::write(
        &template,
        "[reference]\nsequences = [{ id = \"chr1\", length = 5000 }]\n[snvs]\nsnps = 30\n\
         [[populations]]\nid = \"P\"\nsize = 2\nfrequencies = { model = \"uniform\", min = 0.3, \
         max = 0.7 }\n[[crosses]]\nid = \"D\"\ndesign = \"dh\"\nparents = [\"P_1\", \"P_2\"]\n\
         size = {{tamano}}\nrecombination_map = \"mapa.txt\"\n",
    )
    .unwrap();
    let table = dir.join("table.tsv");
    fs::write(&table, "scenario_id\ttamano\na\t3\nb\t5\n").unwrap();
    let map = format!("{MAP_HEADER}chr1 0 5000\nchr1 2500 100\n");
    fs::write(dir.join("mapa.txt"), &map).unwrap();
    let out = dir.join("out");
    batch_ok(&template, &table, &out);
    let first = batch_summary(&out);
    assert_eq!(first.len(), 2);
    for id in ["a", "b"] {
        let echo = &scenario_json(&out.join(id))["parameters"]["crosses"][0];
        assert_eq!(
            echo["recombination_map"]["blake3"],
            blake3::hash(map.as_bytes()).to_hex().as_str(),
            "{id}"
        );
    }
    let again = batch_ok(&template, &table, &out);
    assert!(
        again.contains("2 escenarios, 2 ya terminados, 0 por ejecutar"),
        "{again}"
    );
    fs::write(dir.join("mapa.txt"), format!("{map}\n")).unwrap();
    let changed = batch_ok(&template, &table, &out);
    assert!(
        changed.contains("2 escenarios, 0 ya terminados, 2 por ejecutar"),
        "{changed}"
    );
    for (before, after) in first.iter().zip(&batch_summary(&out)) {
        assert_eq!(after[2], "complete");
        assert_ne!(before[6], after[6], "config_hash de {}", before[0]);
        assert_eq!(before[5], after[5], "vcf_blake3 de {}", before[0]);
    }
}
