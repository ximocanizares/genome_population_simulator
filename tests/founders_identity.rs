//! Juez de identidad de los fundadores (entregas 19 y 20, V2-VAL-01).
//!
//! Con la misma semilla, las copias que llevan cada alelo derivado en la
//! verdad de gps deben ser exactamente las que lo llevan en el `.trees`. Se
//! comparan **particiones de copias**, no bases: en cada sitio, el conjunto
//! de los conjuntos de copias portadoras de cada alelo derivado. El lado de
//! msprime lo lee un guion mínimo propio (`tests/founders/partitions.py`),
//! no el ayudante. La posición `p` de msprime es la base `p + 1` de gps
//! (V2-FUN-04) y la copia `k` del individuo `i` es la copia `k` de la columna
//! `i` de la verdad (V2-FUN-05).
//!
//! Como la referencia es siempre la ancestral, «`REF` igual al FASTA» ya no
//! detecta un desplazamiento de coordenadas: lo detecta este juez
//! (V2-VAL-03).
//!
//! Con varias poblaciones (entrega 20, V2-FUN-03), el juez exige además que
//! el individuo `i` del `.trees` sea del deme al que gps asigna su columna
//! `i`: el de la `[[populations]]` a la que pertenece, en el orden de la
//! configuración. Sin eso, un cambio en el orden de las poblaciones no se
//! vería: el `.trees` y la verdad seguirían de acuerdo en las particiones,
//! porque las dos numeran las copias en el orden de los individuos de
//! msprime.
//!
//! Con autofecundación (V3-AUT-01 a V3-AUT-06, V3-VAL-20, entrega 28b), el
//! `.trees` no la recoge: sus nodos son las dos copias del antepasado de
//! cada individuo. El juez ([`judge_selfing`]) comprueba, sitio a sitio, que
//! fuera de los tramos homocigotos de `scenario.json` las dos copias son, sin
//! orden, los dos nodos, y que dentro las dos son iguales y uno de ellos.
//!
//! Los fundadores los genera `gps run` con `[founders]` y `[output] trees =
//! true` (`generate_founders` y `generate_with`, en
//! `tests/common/founders.rs`).

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use common::founders::{
    CONSTANT_MODEL, FoundersCase, Generated, founders_config, generate_founders, generate_with,
    populations_config, python, read_truth, selfed_copies_of, selfed_individuals, with_selfing,
};
use common::{read_gz, workdir};
use genome_population_simulator::cross::{Segments, source_at};

/// Las copias portadoras de cada alelo derivado de un sitio.
type Partition = BTreeSet<Vec<u32>>;

/// Lo que el juez lee de una genealogía.
struct TreesSequence {
    name: String,
    individuals: usize,
    ploidy: u8,
    ancestry_seed: u64,
    mutation_seed: u64,
    /// El deme de cada individuo del `.trees`, en su orden.
    demes: Vec<String>,
}

/// El lado de msprime, ya filtrado como lo exige la especificación.
struct TreesSide {
    sequences: Vec<TreesSequence>,
    /// Por secuencia y base (base 1), la partición de los sitios que deben
    /// estar en la verdad.
    sites: BTreeMap<(String, usize), Partition>,
    /// Sitios con más de tres alelos derivados que lleva alguna copia, que
    /// gps descarta (V2-MUT-03).
    discarded: usize,
    /// Alelos derivados que no lleva ninguna copia (V2-MUT-04).
    uncarried: usize,
    /// Sitios de msprime, todos.
    msprime_sites: usize,
}

fn trees_side(dir: &Path) -> TreesSide {
    let text = python("partitions.py", &[dir.display().to_string()]);
    let mut side = TreesSide {
        sequences: Vec::new(),
        sites: BTreeMap::new(),
        discarded: 0,
        uncarried: 0,
        msprime_sites: 0,
    };
    for line in text.lines() {
        if let Some(header) = line.strip_prefix("#sequence ") {
            let fields: Vec<&str> = header.split(' ').collect();
            side.sequences.push(TreesSequence {
                name: fields[0].to_owned(),
                individuals: fields[2].parse().unwrap(),
                ploidy: fields[3].parse().unwrap(),
                ancestry_seed: fields[4].parse().unwrap(),
                mutation_seed: fields[5].parse().unwrap(),
                demes: fields[6].split(',').map(str::to_owned).collect(),
            });
            continue;
        }
        side.msprime_sites += 1;
        let fields: Vec<&str> = line.split('\t').collect();
        let mut partition = Partition::new();
        for set in fields[2].split(';') {
            if set.is_empty() {
                side.uncarried += 1;
            } else {
                partition.insert(set.split(',').map(|c| c.parse().unwrap()).collect());
            }
        }
        if partition.len() > 3 {
            side.discarded += 1;
        } else if !partition.is_empty() {
            let position: usize = fields[1].parse().unwrap();
            side.sites
                .insert((fields[0].to_owned(), position + 1), partition);
        }
    }
    side
}

/// El deme que gps asigna a cada uno de sus individuos, en el orden de sus
/// columnas: el de cada `[[populations]]`, tantas veces como individuos
/// tiene, en el orden de la configuración.
fn expected_demes(populations: &[(&str, usize)]) -> Vec<String> {
    populations
        .iter()
        .flat_map(|(deme, size)| std::iter::repeat_n((*deme).to_owned(), *size))
        .collect()
}

/// Los individuos (desde 0) cuyo deme en el `.trees` no es el que gps les
/// asigna.
fn deme_mismatches(sequence: &TreesSequence, expected: &[String]) -> Vec<usize> {
    assert_eq!(sequence.demes.len(), expected.len(), "{}", sequence.name);
    (0..expected.len())
        .filter(|&i| sequence.demes[i] != expected[i])
        .collect()
}

/// Lo que el juez exige, con los recuentos de lo que ha ejercitado:
/// (sitios comparados, sitios con más de un alelo derivado). `demes` es el
/// deme de cada individuo de gps ([`expected_demes`]).
fn judge(
    case: &FoundersCase,
    generated: &Generated,
    demes: &[String],
) -> (usize, usize, TreesSide) {
    let trees = trees_side(&generated.trees);
    assert_eq!(
        trees.sequences.len(),
        case.sequences,
        "una genealogía por secuencia"
    );
    for sequence in &trees.sequences {
        assert_eq!(sequence.individuals, case.individuals, "{}", sequence.name);
        assert_eq!(sequence.ploidy, case.ploidy, "{}", sequence.name);
        let wrong = deme_mismatches(sequence, demes);
        assert!(
            wrong.is_empty(),
            "{}: individuos de gps cuyo deme en el .trees no es el de su población: {wrong:?} \
             (.trees {:?}; gps {demes:?})",
            sequence.name,
            sequence.demes
        );
    }
    // Semillas que se cruzan entre secuencias (V2-LOT-02): con secuencias de
    // la misma longitud, dos secuencias con la misma semilla tendrían la
    // misma genealogía, y la comparación de particiones no lo vería, porque
    // el `.trees` y la verdad seguirían de acuerdo.
    let ancestry: BTreeSet<u64> = trees.sequences.iter().map(|s| s.ancestry_seed).collect();
    let mutation: BTreeSet<u64> = trees.sequences.iter().map(|s| s.mutation_seed).collect();
    assert_eq!(
        ancestry.len(),
        case.sequences,
        "semillas de genealogía repetidas"
    );
    assert_eq!(
        mutation.len(),
        case.sequences,
        "semillas de mutación repetidas"
    );

    let truth = read_truth(&generated.truth, case.ploidy);
    let mut sites = BTreeMap::new();
    for sequence in &truth {
        for site in &sequence.sites {
            assert_eq!(site.alleles.len(), case.copies(), "{}", sequence.name);
            let mut partition = Partition::new();
            for allele in 1..=site.alternates {
                let carriers: Vec<u32> = (0u32..)
                    .zip(&site.alleles)
                    .filter(|&(_, &a)| usize::from(a) == allele)
                    .map(|(copy, _)| copy)
                    .collect();
                // V2-MUT-04: un alelo que no lleva nadie no se escribe.
                // **Tampoco con `gps run` puede fallar** (comprobado el
                // 24/12/2026): el ayudante no escribe esos alelos y el lector
                // del binario rechaza uno que llegue (sección 5 del formato);
                // la reunión de los loci solo crea sitios con portadoras; y el
                // escritor de la verdad solo escribe los alelos que lleva
                // alguna copia del locus. Quitar `distinct.dedup()` de
                // `build_carried` no la hace fallar: los alelos de un sitio de
                // los fundadores tienen bases distintas, y aunque no las
                // tuvieran, el escritor no escribiría el sitio sin copias. Se
                // queda como red por si un cambio futuro del camino escribe
                // los alternativos por su cuenta.
                assert!(
                    !carriers.is_empty(),
                    "{}:{} lleva un alternativo sin copias",
                    sequence.name,
                    site.position
                );
                partition.insert(carriers);
            }
            sites.insert((sequence.name.clone(), site.position), partition);
        }
    }
    let only_trees: Vec<_> = trees
        .sites
        .keys()
        .filter(|k| !sites.contains_key(*k))
        .take(5)
        .collect();
    let only_truth: Vec<_> = sites
        .keys()
        .filter(|k| !trees.sites.contains_key(*k))
        .take(5)
        .collect();
    let different: Vec<_> = sites
        .iter()
        .filter(|(k, p)| trees.sites.get(*k).is_some_and(|q| q != *p))
        .map(|(k, _)| k)
        .take(5)
        .collect();
    assert!(
        only_trees.is_empty() && only_truth.is_empty() && different.is_empty(),
        "la verdad no es la genealogía: solo en el .trees {only_trees:?}; solo en la verdad \
         {only_truth:?}; con otras copias {different:?}"
    );
    let multiallelic = sites.values().filter(|p| p.len() > 1).count();
    (sites.len(), multiallelic, trees)
}

/// Caso corriente: diploide, cuatro secuencias con recombinación, de modo
/// que cada secuencia tiene muchos árboles y todos los individuos son
/// heterocigotos en algún sitio (sin eso, intercambiar sus dos copias no
/// cambiaría nada).
#[test]
fn the_copies_carrying_each_derived_allele_are_those_of_the_trees() {
    let case = FoundersCase {
        ploidy: 2,
        individuals: 15,
        population_size: 1000.0,
        snp_rate: 2.5e-7,
        recombination_rate: 1e-6,
        sequences: 4,
        length: 20_000,
        seed: 190_101,
    };
    let dir = workdir("founders_identity_diploid");
    let generated = generate_founders(&case, &dir);
    let (compared, _, _) = judge(
        &case,
        &generated,
        &expected_demes(&[("P", case.individuals)]),
    );
    assert!(compared > 200, "solo {compared} sitios comparados");
    let truth = read_truth(&generated.truth, case.ploidy);
    for individual in 0..case.individuals {
        let heterozygous = truth
            .iter()
            .flat_map(|s| &s.sites)
            .any(|site| site.alleles[2 * individual] != site.alleles[2 * individual + 1]);
        assert!(
            heterozygous,
            "el individuo {individual} no es heterocigoto en ningún sitio"
        );
    }
}

/// Caso **saturado**: triploide (la copia `k` no puede confundirse con «la
/// primera o la segunda») y una diversidad por base de 0,3, de modo que hay
/// muchos sitios con dos y tres alelos derivados (particiones de varios
/// conjuntos), sitios con más de tres que gps descarta (V2-MUT-03) y alelos
/// que no lleva nadie porque otra mutación de debajo los sustituye en todas
/// sus copias (V2-MUT-04). El juez exige que cada caso ocurra, para que la
/// prueba no pase porque no se dio.
#[test]
fn the_identity_holds_with_multiallelic_sites_discards_and_uncarried_alleles() {
    let case = FoundersCase {
        ploidy: 3,
        individuals: 8,
        population_size: 1000.0,
        snp_rate: 5e-5,
        recombination_rate: 1e-5,
        sequences: 2,
        length: 2000,
        seed: 190_102,
    };
    let dir = workdir("founders_identity_saturated");
    let generated = generate_founders(&case, &dir);
    let (compared, multiallelic, trees) = judge(
        &case,
        &generated,
        &expected_demes(&[("P", case.individuals)]),
    );
    assert!(compared > 500, "solo {compared} sitios comparados");
    assert!(
        multiallelic > 50,
        "solo {multiallelic} sitios con varios alelos derivados"
    );
    assert!(
        trees.discarded > 0,
        "ningún sitio con más de tres alelos derivados"
    );
    assert!(trees.uncarried > 0, "ningún alelo derivado sin copias");
    // Los recuentos de `scenario.json` (V2-SAL-01) son los del `.trees`: los
    // sitios de msprime, los descartados por tener más de tres alelos
    // derivados (55 con esta semilla) y los alelos que no lleva nadie.
    // Con una referencia simulada (sin N) y sin nada suministrado, los otros
    // dos motivos de descarte quedan a 0.
    let scenario: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&generated.scenario).unwrap()).unwrap();
    let counts = &scenario["founders"]["counts"];
    assert_eq!(counts["msprime_sites"], trees.msprime_sites, "{counts}");
    assert_eq!(
        counts["discarded_sites"]["more_than_three_alleles"], trees.discarded,
        "{counts}"
    );
    assert_eq!(
        counts["discarded_sites"]["reference_not_acgt"], 0,
        "{counts}"
    );
    assert_eq!(counts["discarded_sites"]["supplied"], 0, "{counts}");
    assert_eq!(counts["uncarried_alleles"], trees.uncarried, "{counts}");
    assert_eq!(counts["sites"], compared, "{counts}");
    eprintln!(
        "descartados por más de tres alelos: {}; sin copias: {}",
        trees.discarded, trees.uncarried
    );
}

/// Tres demes hijos de un ancestro que se separaron hace 400 generaciones,
/// con migración de `A` hacia `C`, para que haya alelos de una sola
/// población y alelos compartidos.
const THREE_DEMES: &str = "\
time_units: generations
demes:
  - name: ANC
    epochs:
      - start_size: 1000
        end_time: 400
  - name: A
    ancestors: [ANC]
    epochs:
      - start_size: 800
  - name: B
    ancestors: [ANC]
    epochs:
      - start_size: 1500
  - name: C
    ancestors: [ANC]
    epochs:
      - start_size: 600
migrations:
  - source: A
    dest: C
    rate: 0.001
";

/// **Varias poblaciones** (entrega 20, V2-FUN-03): tres `[[populations]]` de
/// tamaños distintos (5, 3 y 8 individuos diploides) que nombran tres demes
/// del modelo **en otro orden que el del fichero demes** (`C`, `A`, `B`). Las
/// copias de cada alelo en la verdad son las del `.trees`, el individuo `i`
/// del `.trees` es del deme de la población de la columna `i` de gps, y las
/// columnas de la verdad se llaman como los individuos de las poblaciones,
/// en su orden. Muere si la petición al ayudante muestrea una sola
/// población, si invierte el orden de las poblaciones o si las ordena como
/// el modelo. El intercambio del orden se detecta: el mismo `.trees` con las
/// dos primeras poblaciones intercambiadas en lo esperado da individuos con
/// otro deme (comprueba que el juez no puede pasar por construcción).
#[test]
fn the_identity_holds_with_several_populations_in_the_configured_order() {
    let populations = [("C", 5), ("A", 3), ("B", 8)];
    let case = FoundersCase {
        ploidy: 2,
        individuals: 16,
        // No se usa: los tamaños son los del modelo.
        population_size: f64::NAN,
        snp_rate: 2.5e-7,
        recombination_rate: 1e-6,
        sequences: 3,
        length: 20_000,
        seed: 200_101,
    };
    let dir = workdir("founders_identity_populations");
    let config = populations_config(&case, &populations, "", "");
    let generated = generate_with(THREE_DEMES, &config, &dir);
    let demes = expected_demes(&populations);
    let (compared, _, trees) = judge(&case, &generated, &demes);
    assert!(compared > 150, "solo {compared} sitios comparados");
    // El intercambio de las dos primeras poblaciones se ve en el `.trees`.
    let swapped = expected_demes(&[("A", 3), ("C", 5), ("B", 8)]);
    for sequence in &trees.sequences {
        assert!(
            !deme_mismatches(sequence, &swapped).is_empty(),
            "{}",
            sequence.name
        );
    }
    // Las columnas de la verdad, por población y en su orden.
    let truth = read_gz(&generated.truth);
    let header = truth
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .unwrap();
    let columns: Vec<&str> = header.split('\t').skip(9).collect();
    let names: Vec<String> = populations
        .iter()
        .flat_map(|(deme, size)| (1..=*size).map(move |i| format!("{deme}_{i}")))
        .collect();
    assert_eq!(columns, names);
    // Hay alelos que llevan copias de varias poblaciones y alelos de una
    // sola, en cada una: las particiones cruzan las fronteras de las
    // poblaciones.
    let population_of = |copy: u32| demes[copy as usize / 2].as_str();
    let mut private: BTreeMap<&str, usize> = BTreeMap::new();
    let mut shared = 0;
    for partition in trees.sites.values() {
        for carriers in partition {
            let mut seen: BTreeSet<&str> = carriers.iter().map(|&c| population_of(c)).collect();
            if seen.len() == 1 {
                *private.entry(seen.pop_first().unwrap()).or_default() += 1;
            } else {
                shared += 1;
            }
        }
    }
    eprintln!("alelos de una sola población {private:?}; compartidos {shared}");
    assert!(shared > 20, "{shared}");
    for (deme, _) in populations {
        assert!(
            private.get(deme).is_some_and(|n| *n > 5),
            "{deme}: {private:?}"
        );
    }
}

/// El alelo de cada copia por secuencia y base (base 1).
type TreesAlleles = BTreeMap<(String, usize), Vec<u8>>;

/// El alelo de cada copia en cada sitio del `.trees` (0, el ancestral; `k`,
/// el `k`-ésimo alelo derivado llevado, en el orden de msprime), por
/// secuencia y base (base 1), sin los sitios con más de tres alelos
/// derivados llevados, que gps descarta antes de la autofecundación
/// (V2-MUT-03).
/// Con ellos, los recuentos del `.trees`: (sitios de msprime, sitios con
/// algún alelo llevado, sitios con más de tres).
fn trees_alleles(dir: &Path, copies: usize) -> (TreesAlleles, [usize; 3]) {
    let text = python("partitions.py", &[dir.display().to_string()]);
    let mut sites = BTreeMap::new();
    let mut counts = [0; 3];
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        counts[0] += 1;
        let fields: Vec<&str> = line.split('\t').collect();
        let carried: Vec<&str> = fields[2].split(';').filter(|set| !set.is_empty()).collect();
        if carried.is_empty() {
            continue;
        }
        counts[1] += 1;
        if carried.len() > 3 {
            counts[2] += 1;
            continue;
        }
        let mut alleles = vec![0_u8; copies];
        for (index, set) in carried.iter().enumerate() {
            for copy in set.split(',') {
                alleles[copy.parse::<usize>().unwrap()] = index as u8 + 1;
            }
        }
        let position: usize = fields[1].parse().unwrap();
        sites.insert((fields[0].to_owned(), position + 1), alleles);
    }
    (sites, counts)
}

/// Lo que ha ejercitado [`judge_selfing`].
#[derive(Debug, Default)]
struct SelfingJudged {
    /// Individuos con T = 0.
    zero: usize,
    /// Tramos homocigotos de `scenario.json`, y sus bordes que no son los de
    /// la secuencia.
    runs: usize,
    borders: usize,
    /// Parejas (secuencia, individuo) con tramos que no la cubren entera, y
    /// las cubiertas enteras.
    partial: BTreeSet<(String, usize)>,
    whole: BTreeSet<(String, usize)>,
    /// Veces que un individuo es heterocigoto en el `.trees` en un sitio de
    /// dentro de un tramo (donde la verdad lo iguala) y de fuera (donde la
    /// verdad lo conserva).
    fixed: usize,
    kept: usize,
    /// Cambios de la copia del antepasado de la que viene una copia, vistos
    /// en los sitios de fuera y de dentro que la delatan, y los que se
    /// esperan, como mucho: los entrecruzamientos de las T meiosis de cada
    /// copia.
    switches: usize,
    crossovers: f64,
}

/// La asignación de los alelos de la verdad de un sitio (1 a `k`, los del
/// registro) a los derivados del `.trees` (1 a `m`), todas las inyectivas:
/// `gps` no numera los alelos como msprime. Sin alelos en la verdad, la vacía.
fn assignments(k: usize, m: usize) -> Vec<Vec<u8>> {
    let mut out = vec![Vec::new()];
    for _ in 0..k {
        out = out
            .into_iter()
            .flat_map(|partial: Vec<u8>| {
                (1..=u8::try_from(m).unwrap())
                    .filter(|allele| !partial.contains(allele))
                    .map(|allele| [partial.clone(), vec![allele]].concat())
                    .collect::<Vec<_>>()
            })
            .collect();
    }
    out
}

/// **El juez de la autofecundación** (V3-VAL-20), para el caso de `case`
/// generado en `generated` con `selfing = rate` y el deme de cada individuo
/// `demes` ([`expected_demes`]). En cada sitio del `.trees`, con `a` y `b` los
/// alelos de los dos nodos de un individuo, las dos copias de la verdad son:
///
/// - con T = 0, `a` y `b`, en ese orden;
/// - dentro de un tramo homocigoto de `scenario.json`, `a` las dos o `b` las
///   dos;
/// - fuera, `a` y `b`, en cualquier orden.
///
/// Un sitio del `.trees` que no está en la verdad se juzga igual, con todas
/// las copias en la referencia: es uno que la autofecundación dejó sin
/// portadoras, y `selfing_lost` los cuenta. Además, los cambios de origen de
/// cada copia que se ven en los sitios no pasan de los entrecruzamientos que
/// caben en sus meiosis: las copias son tramos, no un sorteo por sitio.
fn judge_selfing(
    case: &FoundersCase,
    generated: &Generated,
    rate: f64,
    demes: &[String],
) -> SelfingJudged {
    for sequence in &trees_side(&generated.trees).sequences {
        let wrong = deme_mismatches(sequence, demes);
        assert!(wrong.is_empty(), "{}: {wrong:?}", sequence.name);
    }
    let scenario: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&generated.scenario).unwrap()).unwrap();
    assert_eq!(scenario["founders"]["selfing"]["rate"], rate);
    let individuals = selfed_individuals(&scenario, &case.lengths());
    // En el orden de los individuos: el de las columnas de la verdad.
    let truth_text = read_gz(&generated.truth);
    let columns: Vec<&str> = truth_text
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .unwrap()
        .split('\t')
        .skip(9)
        .collect();
    assert_eq!(columns.len(), case.individuals);
    assert_eq!(
        individuals
            .iter()
            .map(|i| i.id.as_str())
            .collect::<Vec<_>>(),
        columns
    );
    let mut judged = SelfingJudged::default();
    let morgans = case.recombination_rate * (case.length - 1) as f64 * case.sequences as f64;
    for (i, individual) in individuals.iter().enumerate() {
        judged.zero += usize::from(individual.generations == 0);
        judged.crossovers += 2.0 * individual.generations as f64 * morgans;
        judged.runs += individual.runs.len();
        for (_, start, end) in &individual.runs {
            judged.borders += usize::from(*start > 1) + usize::from(*end < case.length);
        }
        for name in case.sequence_ids() {
            match individual.bases_in(&name) {
                0 => {}
                bases if bases == case.length => {
                    judged.whole.insert((name, i));
                }
                _ => {
                    judged.partial.insert((name, i));
                }
            }
        }
    }
    let copies = case.copies();
    let (trees, [msprime_sites, carried_sites, more_than_three]) =
        trees_alleles(&generated.trees, copies);
    let mut truth: BTreeMap<(String, usize), Vec<u8>> = BTreeMap::new();
    for sequence in read_truth(&generated.truth, case.ploidy) {
        for site in sequence.sites {
            truth.insert((sequence.name.clone(), site.position), site.alleles);
        }
    }
    let only_truth: Vec<_> = truth.keys().filter(|k| !trees.contains_key(*k)).collect();
    assert!(only_truth.is_empty(), "solo en la verdad: {only_truth:?}");
    let reference = vec![0_u8; copies];
    let (mut lost_sites, mut lost_alleles) = (0, 0);
    let mut wrong = Vec::new();
    // El último origen visto de cada copia, por secuencia.
    let mut origins: Vec<Option<bool>> = vec![None; copies];
    let mut current = String::new();
    for ((name, position), nodes) in &trees {
        if *name != current {
            current.clone_from(name);
            origins.fill(None);
        }
        let written = truth.get(&(name.clone(), *position));
        let row = written.unwrap_or(&reference);
        let in_truth = usize::from(*row.iter().max().unwrap());
        let in_trees = usize::from(*nodes.iter().max().unwrap());
        assert!(in_truth <= in_trees, "{name}:{position}");
        lost_sites += usize::from(written.is_none());
        lost_alleles += in_trees - in_truth;
        let misfits = |assignment: &[u8]| -> Vec<usize> {
            let allele = |copy: usize| match row[copy] {
                0 => 0,
                k => assignment[usize::from(k) - 1],
            };
            (0..case.individuals)
                .filter(|&i| {
                    let (a, b) = (nodes[2 * i], nodes[2 * i + 1]);
                    let own = (allele(2 * i), allele(2 * i + 1));
                    let fits = if individuals[i].generations == 0 {
                        own == (a, b)
                    } else if individuals[i].homozygous_at(name, *position) {
                        own == (a, a) || own == (b, b)
                    } else {
                        own == (a, b) || own == (b, a)
                    };
                    !fits
                })
                .collect()
        };
        let (assignment, misfit) = assignments(in_truth, in_trees)
            .into_iter()
            .map(|assignment| {
                let misfit = misfits(&assignment);
                (assignment, misfit)
            })
            .min_by_key(|(_, misfit)| misfit.len())
            .unwrap();
        if !misfit.is_empty() {
            wrong.push((name.clone(), *position, misfit));
            continue;
        }
        for i in 0..case.individuals {
            let (a, b) = (nodes[2 * i], nodes[2 * i + 1]);
            if a == b {
                continue;
            }
            if individuals[i].homozygous_at(name, *position) {
                judged.fixed += 1;
            } else {
                judged.kept += 1;
            }
            for copy in [2 * i, 2 * i + 1] {
                let allele = match row[copy] {
                    0 => 0,
                    k => assignment[usize::from(k) - 1],
                };
                let second = allele == b;
                if origins[copy].is_some_and(|before| before != second) {
                    judged.switches += 1;
                }
                origins[copy] = Some(second);
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} sitios en que las copias no son las de los tramos (secuencia, base, individuos); los \
         primeros: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(5)]
    );
    assert!(
        judged.switches as f64 <= 1.3 * judged.crossovers + 10.0,
        "{judged:?}"
    );
    // Lo que la autofecundación deja sin copias se cuenta (V3-AUT-04): los
    // alelos que no hereda nadie y los sitios que se quedan sin ninguno.
    let counts = &scenario["founders"]["counts"];
    assert_eq!(counts["selfing_lost"]["sites"], lost_sites, "{counts}");
    assert_eq!(counts["selfing_lost"]["alleles"], lost_alleles, "{counts}");
    assert!(lost_sites > 0, "ningún sitio perdido");
    // La contabilidad de los sitios (V2-SAL-01), contra lo contado en el
    // `.trees` y en la verdad, no en gps: los sitios escritos son los de la
    // verdad, y cada sitio con algún alelo llevado acaba escrito, descartado
    // por un motivo o perdido por la autofecundación. Muere si `sites` cuenta
    // los perdidos o si un sitio se cuenta en dos sitios.
    let number = |value: &serde_json::Value| value.as_u64().unwrap() as usize;
    let discarded = &counts["discarded_sites"];
    assert_eq!(number(&counts["msprime_sites"]), msprime_sites, "{counts}");
    assert_eq!(number(&counts["sites"]), truth.len(), "{counts}");
    assert_eq!(
        number(&discarded["more_than_three_alleles"]),
        more_than_three,
        "{counts}"
    );
    assert_eq!(
        number(&counts["sites"])
            + number(&discarded["more_than_three_alleles"])
            + number(&discarded["reference_not_acgt"])
            + number(&discarded["supplied"])
            + number(&counts["selfing_lost"]["sites"]),
        carried_sites,
        "{counts}"
    );
    eprintln!(
        "T = 0 {}; tramos {}, bordes {}; secuencias a medias {}, enteras {}; heterocigotos \
         igualados {} y conservados {}; cambios de origen {} (entrecruzamientos {:.0}); sitios \
         {}; perdidos {lost_sites} sitios y {lost_alleles} alelos",
        judged.zero,
        judged.runs,
        judged.borders,
        judged.partial.len(),
        judged.whole.len(),
        judged.fixed,
        judged.kept,
        judged.switches,
        judged.crossovers,
        truth.len()
    );
    judged
}

/// Que el juez ha tenido qué juzgar: más de 150 bordes de tramo en
/// secuencias en que cada individuo tiene sus dos nodos distintos en más de
/// una base de cada diez (un borde corrido una base se ve si la base de al
/// lado es una de ellas), individuos sin autofecundar, y secuencias a medias
/// y enteras.
fn assert_dense(case: &FoundersCase, judged: &SelfingJudged) {
    assert!(judged.zero > 0, "{judged:?}");
    assert!(judged.borders > 150, "{judged:?}");
    assert!(judged.partial.len() > 60, "{judged:?}");
    assert!(!judged.whole.is_empty(), "{judged:?}");
    assert!(judged.switches > 100, "{judged:?}");
    // La densidad de sitios en que un individuo es heterocigoto en el
    // `.trees`: más de uno cada diez bases.
    let bases = case.individuals * case.sequences * case.length;
    assert!((judged.fixed + judged.kept) * 10 > bases, "{judged:?}");
    assert!(judged.fixed * 20 > bases, "{judged:?}");
}

/// **Identidad con autofecundación** (V3-VAL-20, sustituye a la de
/// V2-VAL-01). Diploide, 30 individuos, ocho secuencias de 10 kb de un
/// Morgan (10⁻⁴ por base), `selfing = 0.6` y sitios muy densos (cada individuo
/// es heterocigoto en el `.trees` más de una base de cada diez), sin
/// conversión. El juez ([`judge_selfing`]) compara la verdad con los nodos
/// del `.trees` y los tramos de `scenario.json`; [`assert_dense`] exige que
/// haya qué juzgar.
///
/// Muere si un borde publicado se desplaza una base (con una densidad mayor
/// que 0,1 y más de 150 bordes, la probabilidad de que ninguno lo delate es
/// del orden de 10⁻⁷), si los tramos de un individuo se publican en otro, si las
/// copias salen de un flujo y los tramos de otro, si la segunda copia se
/// iguala en la secuencia entera o si no se aplica nada.
#[test]
fn with_selfing_the_copies_are_the_two_nodes_outside_the_runs_and_one_of_them_inside() {
    const SELFING: f64 = 0.6;
    let case = FoundersCase {
        ploidy: 2,
        individuals: 30,
        population_size: 1000.0,
        snp_rate: 5e-5,
        recombination_rate: 1e-4,
        sequences: 8,
        length: 10_000,
        seed: 210_101,
    };
    let dir = workdir("founders_identity_selfing");
    let config = with_selfing(&founders_config(&case, ""), SELFING);
    let generated = generate_with(CONSTANT_MODEL, &config, &dir);
    let judged = judge_selfing(
        &case,
        &generated,
        SELFING,
        &expected_demes(&[("P", case.individuals)]),
    );
    assert_dense(&case, &judged);
}

/// **Identidad con autofecundación y varias poblaciones** (V3-VAL-20,
/// V2-FUN-03): el mismo juez que
/// [`with_selfing_the_copies_are_the_two_nodes_outside_the_runs_and_one_of_them_inside`]
/// con tres `[[populations]]` (10, 8 y 12 individuos) que nombran tres demes
/// en otro orden que el del modelo. El individuo `i` del `.trees` es del deme
/// de la columna `i`, y los tramos son los de la columna que anota
/// `scenario.json`, en todas las poblaciones. Muere si los tramos o su
/// anotación se desalinean con las poblaciones.
#[test]
fn with_selfing_the_identity_holds_with_several_populations() {
    let populations = [("C", 10), ("A", 8), ("B", 12)];
    let case = FoundersCase {
        ploidy: 2,
        individuals: 30,
        population_size: f64::NAN,
        snp_rate: 5e-5,
        recombination_rate: 1e-4,
        sequences: 8,
        length: 10_000,
        seed: 210_102,
    };
    let dir = workdir("founders_identity_selfing_populations");
    let config = with_selfing(&populations_config(&case, &populations, "", ""), 0.6);
    let generated = generate_with(THREE_DEMES, &config, &dir);
    let demes = expected_demes(&populations);
    let judged = judge_selfing(&case, &generated, 0.6, &demes);
    assert_dense(&case, &judged);
    // Hay secuencias a medias en cada población.
    for (deme, _) in populations {
        assert!(
            judged.partial.iter().any(|(_, i)| demes[*i] == deme),
            "ninguna secuencia a medias en {deme}"
        );
    }
}

/// Un alelo de un registro de la verdad, por copia: el de referencia, un
/// alternativo (índice en `ALT`, desde 0) o el `*` de DA-2.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Call {
    Reference,
    Alternate(usize),
    Star,
}

/// Un registro de la verdad, con `GT` faseado de `ploidy` alelos.
#[derive(Clone, Debug)]
struct Record {
    sequence: String,
    position: usize,
    reference: Vec<u8>,
    alternates: Vec<Vec<u8>>,
    /// Si es un estructural (`SVTYPE` en `INFO`).
    structural: bool,
    calls: Vec<Call>,
}

fn read_records(path: &Path, ploidy: u8) -> Vec<Record> {
    read_gz(path)
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            assert_eq!(fields[8], "GT", "{line}");
            let alternates: Vec<Vec<u8>> = fields[4]
                .split(',')
                .map(|a| a.as_bytes().to_vec())
                .collect();
            assert!(
                alternates.iter().all(|a| !a.starts_with(b"<")),
                "simbólico: {line}"
            );
            let mut calls = Vec::new();
            for genotype in &fields[9..] {
                let copies: Vec<&str> = genotype.split('|').collect();
                assert_eq!(copies.len(), usize::from(ploidy), "{line}");
                for copy in copies {
                    let allele: usize = copy.parse().unwrap();
                    calls.push(match allele {
                        0 => Call::Reference,
                        k if alternates[k - 1] == b"*" => Call::Star,
                        k => Call::Alternate(k - 1),
                    });
                }
            }
            Record {
                sequence: fields[0].to_owned(),
                position: fields[1].parse().unwrap(),
                reference: fields[3].as_bytes().to_vec(),
                alternates,
                structural: fields[7].contains("SVTYPE="),
                calls,
            }
        })
        .collect()
}

/// Las secuencias de un FASTA, por nombre.
fn read_fasta(path: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut sequences: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    let mut name = String::new();
    for line in std::fs::read_to_string(path).unwrap().lines() {
        if let Some(header) = line.strip_prefix('>') {
            name = header.split_whitespace().next().unwrap().to_owned();
            sequences.insert(name.clone(), Vec::new());
        } else {
            sequences
                .get_mut(&name)
                .unwrap()
                .extend(line.trim().bytes());
        }
    }
    sequences
}

/// El alelo de cada copia en cada sitio del `.trees` con algún alelo
/// llevado (0, el ancestral; `k`, el `k`-ésimo alelo derivado llevado),
/// por secuencia y base (base 1), **con** los sitios de más de tres alelos
/// llevados: con conversión, los *indels* y estructurales no cuentan para
/// el límite de tres (V2-MUT-03), así que gps puede escribirlos.
fn trees_alleles_all(dir: &Path, copies: usize) -> TreesAlleles {
    let text = python("partitions.py", &[dir.display().to_string()]);
    let mut sites = BTreeMap::new();
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let carried: Vec<&str> = fields[2].split(';').filter(|set| !set.is_empty()).collect();
        if carried.is_empty() {
            continue;
        }
        let mut alleles = vec![0_u8; copies];
        for (index, set) in carried.iter().enumerate() {
            for copy in set.split(',') {
                alleles[copy.parse::<usize>().unwrap()] = u8::try_from(index + 1).unwrap();
            }
        }
        let position: usize = fields[1].parse().unwrap();
        sites.insert((fields[0].to_owned(), position + 1), alleles);
    }
    sites
}

/// La forma con que la verdad expresa un alelo de la genealogía.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Shape {
    Snp(u8),
    Insertion(Vec<u8>),
    /// Las bases que borra tras el ancla.
    Deletion(usize),
    /// Un estructural: bases que borra y bases que inserta tras el ancla.
    Structural(usize, Vec<u8>),
}

/// Un paso de la explicación de un alelo de una copia en un registro.
#[derive(Clone, Debug)]
enum Step {
    /// El sitio (base 1) se expresa con esa forma.
    Expressed(usize, Shape),
    /// El sitio cae en las bases que borra una deleción anterior de la
    /// copia en el mismo registro (V2-CON-06).
    Dropped(usize),
}

/// Las explicaciones del alternativo `alternate` de una copia en un
/// registro de `REF` `reference` que empieza en la base `start` a partir de
/// los sitios `sites` (bases, en orden) donde la copia lleva un alelo
/// derivado: cada sitio es un SNP, una inserción o una deleción tras su
/// base, o cae en lo que borra una deleción anterior; entre sitios, las
/// bases son las de la referencia. `reference` y `alternate` llevan detrás
/// las mismas bases de la referencia, que no son del registro: `limits` es
/// dónde acaban las del registro en cada una. Las añade a `out` (como mucho
/// [`EXPLANATIONS`]); `steps` es la explicación en curso.
#[allow(clippy::too_many_arguments)]
fn explain(
    reference: &[u8],
    alternate: &[u8],
    start: usize,
    sites: &[usize],
    limits: (usize, usize),
    from: (usize, usize),
    steps: &mut Vec<Step>,
    out: &mut Vec<Vec<Step>>,
) {
    if out.len() >= EXPLANATIONS {
        return;
    }
    let (i, j) = from;
    let Some((&site, rest)) = sites.split_first() else {
        if reference[i..] == alternate[j..] {
            out.push(steps.clone());
        }
        return;
    };
    let mut go = |step: Step, from: (usize, usize), out: &mut Vec<Vec<Step>>| {
        steps.push(step);
        explain(reference, alternate, start, rest, limits, from, steps, out);
        steps.pop();
    };
    let offset = site - start;
    if offset < i {
        go(Step::Dropped(site), (i, j), out);
        return;
    }
    let j = j + (offset - i);
    if alternate.len() <= j || reference[i..offset] != alternate[j - (offset - i)..j] {
        return;
    }
    if alternate[j] != reference[offset] {
        go(
            Step::Expressed(site, Shape::Snp(alternate[j])),
            (offset + 1, j + 1),
            out,
        );
        return;
    }
    for length in 1..reference.len() - offset {
        // Una deleción solo pasa del registro si borra otro sitio de la
        // copia: es una unión normalizada a la izquierda.
        if offset + length >= limits.0
            && rest
                .first()
                .is_none_or(|&next| next - start > offset + length)
        {
            break;
        }
        go(
            Step::Expressed(site, Shape::Deletion(length)),
            (offset + 1 + length, j + 1),
            out,
        );
    }
    for length in 1..alternate.len() - j {
        // Una inserción no sale de su registro.
        if j + length >= limits.1 {
            break;
        }
        let inserted = alternate[j + 1..j + 1 + length].to_vec();
        go(
            Step::Expressed(site, Shape::Insertion(inserted)),
            (offset + 1, j + 1 + length),
            out,
        );
    }
}

/// Como mucho, cuántas explicaciones de una copia se buscan.
const EXPLANATIONS: usize = 256;

/// Lo que una explicación fija de un alelo (sitio y alelo).
#[derive(Clone, Debug, PartialEq, Eq)]
enum Fix {
    /// Su forma.
    Exact((usize, u8), Shape),
    /// Es una deleción de esa longitud que borra otros sitios de su copia
    /// (con sus alelos): una unión, o una deleción que contiene un SNP. Su
    /// forma propia es una deleción de como mucho esa longitud, y la
    /// longitud es la de la unión con las deleciones que borra (V2-CON-06).
    AtMost((usize, u8), usize, Vec<(usize, u8)>),
}

/// Lo fijado hasta ahora al elegir explicaciones.
#[derive(Clone, Debug, Default)]
struct Fixed {
    exact: BTreeMap<(usize, u8), Shape>,
    at_most: BTreeMap<(usize, u8), usize>,
}

impl Fixed {
    /// Lo fijado con `fixes` añadido, si casa: un alelo, una forma; dos
    /// alelos de un sitio, formas distintas; una forma propia de deleción
    /// no más larga que las uniones del alelo.
    fn with(&self, fixes: &[Fix]) -> Option<Fixed> {
        let mut next = self.clone();
        for fix in fixes {
            match fix {
                Fix::Exact(key, shape) => {
                    if let Some(known) = next.exact.get(key) {
                        if known != shape {
                            return None;
                        }
                        continue;
                    }
                    if next
                        .exact
                        .iter()
                        .any(|((q, a), s)| *q == key.0 && *a != key.1 && s == shape)
                    {
                        return None;
                    }
                    if let Some(&limit) = next.at_most.get(key)
                        && !matches!(shape, Shape::Deletion(length) if *length <= limit)
                    {
                        return None;
                    }
                    next.exact.insert(*key, shape.clone());
                }
                Fix::AtMost(key, length, _) => {
                    if let Some(known) = next.exact.get(key)
                        && !matches!(known, Shape::Deletion(own) if own <= length)
                    {
                        return None;
                    }
                    let limit = next.at_most.entry(*key).or_insert(*length);
                    *limit = (*limit).min(*length);
                }
            }
        }
        Some(next)
    }

    /// Si las uniones de `fixes` casan con las formas fijadas: una deleción
    /// que borra otros sitios llega hasta el final de la más larga de ella
    /// misma y de las deleciones que borra, cuando todas se conocen.
    fn unions_hold(&self, fixes: &[Fix]) -> bool {
        fixes.iter().all(|fix| {
            let Fix::AtMost(key, length, dropped) = fix else {
                return true;
            };
            let Some(Shape::Deletion(own)) = self.exact.get(key) else {
                return true;
            };
            let mut end = key.0 + own;
            for other in dropped {
                match self.exact.get(other) {
                    Some(Shape::Deletion(l)) => end = end.max(other.0 + l),
                    Some(_) => {}
                    None => return true,
                }
            }
            end == key.0 + length
        })
    }
}

/// Elige una explicación por patrón de modo que lo fijado case entre todos
/// ([`Fixed::with`]), con vuelta atrás. `options[p]` son las explicaciones
/// del patrón `p`, cada una con lo que fija; `budget` acota los intentos.
fn choose(
    options: &[Vec<Vec<Fix>>],
    fixed: &Fixed,
    chosen: &mut Vec<usize>,
    budget: &mut usize,
) -> bool {
    let Some(candidates) = options.get(chosen.len()) else {
        // Al final, las uniones de lo elegido.
        return options
            .iter()
            .zip(chosen.iter())
            .all(|(candidates, &index)| fixed.unions_hold(&candidates[index]));
    };
    for (index, fixes) in candidates.iter().enumerate() {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let Some(next) = fixed.with(fixes) else {
            continue;
        };
        chosen.push(index);
        if choose(options, &next, chosen, budget) {
            return true;
        }
        chosen.pop();
    }
    false
}

/// Una deleción que borra otros sitios de su copia: (secuencia, sitio,
/// alelo, longitud, sitios y alelos borrados).
type Joined = (String, usize, u8, usize, Vec<(usize, u8)>);

/// La explicación de una copia en un registro: sus pasos (`None`, un `*`)
/// y los sitios que le anula un estructural suyo.
type Explanation = (Option<Vec<Step>>, Vec<usize>);

/// Lo que ha ejercitado el juez de la conversión.
#[derive(Debug, Default)]
struct ConversionJudged {
    /// Posiciones de la verdad juzgadas.
    positions: usize,
    /// Registros pequeños que expresan alelos de más de un sitio.
    compound: usize,
    /// Alelos (sitio y alelo) que la verdad expresa como *indel*, sin
    /// contar las uniones.
    indels: usize,
    /// Alelos expresados como estructural.
    structurals: usize,
    /// Alelos de una copia que borra una deleción de los fundadores de la
    /// misma copia (V2-CON-06).
    deleted_alleles: usize,
    /// Sitios que las deleciones dejan sin ninguna copia.
    erased_sites: usize,
    /// Copias con `*` (DA-2).
    stars: usize,
    /// Uniones comprobadas: una deleción de una copia que se alarga hasta
    /// el final de otra que borra (V2-CON-06).
    unions: usize,
    /// Deleciones que borran otros sitios de su copia sin alargarse por
    /// ellos (su forma propia es la que se ve).
    contained: usize,
    /// Deleciones que borran otro sitio de su copia cuya forma no se pudo
    /// comprobar porque ninguna copia expresa el alelo por separado.
    unverified: usize,
    /// Sitios de más de tres alelos llevados (antes de la autofecundación) que la
    /// verdad expresa.
    written_more_than_three: usize,
    /// Registros compuestos con las bases iniciales recortadas.
    trimmed: usize,
    /// Alelos pequeños de una copia que anula un estructural suyo
    /// (V2-CON-04, reglas de la versión 1).
    annulled: usize,
    /// Sitios sin registro porque un estructural anula todas sus copias.
    annulled_unwritten: usize,
}

/// **El juez de identidad con conversión** (V2-VAL-01 tras la entrega 22).
/// Lee el `.trees` con el guion propio (con autofecundación, cada copia con
/// los alelos de la del antepasado de la que viene cada base,
/// [`selfed_copies_of`]) y la verdad, registro a registro y en orden, y
/// exige:
///
/// - **cada copia de cada registro se explica con sus alelos de la
///   genealogía** ([`explain`]): sus alelos de los sitios que cubre el
///   registro, cada uno un SNP, una inserción o una deleción tras su base,
///   y nada más; las copias con el alelo de referencia no llevan ninguno.
///   Un estructural, en su registro propio, es el alelo de su sitio;
/// - **la deleción manda** (V2-CON-06): los alelos de una copia en las
///   bases que borra una deleción suya (de un registro anterior, o del
///   mismo registro) no se expresan, y en un registro de otra posición esa
///   copia lleva `*` (DA-2) o la referencia (cuando el escritor no puede
///   saber qué bases borró un registro compuesto, F1-VER-04), nunca un
///   alternativo; una copia con `*` lleva una deleción que se solapa con el
///   registro;
/// - **una forma por alelo**: cada alelo de la genealogía (sitio y número)
///   se expresa igual en todas sus copias, y dos alelos de un sitio, de
///   forma distinta (V2-CON-02). Así las particiones de copias por alelo
///   son las del `.trees` menos las copias borradas;
/// - **las uniones** (V2-CON-06): una deleción que borra otro sitio de su
///   copia llega hasta el final de la más larga de las deleciones
///   implicadas, cuando las dos formas se conocen por otras copias;
/// - un sitio del `.trees` que la verdad no expresa es uno que las
///   deleciones dejan sin copias o uno de más de tres alelos llevados
///   (descartado), y estos casan con `scenario.json`; los estructurales e
///   *indels* expresados son los de `converted`.
#[allow(clippy::too_many_lines)]
fn judge_conversion(case: &FoundersCase, generated: &Generated) -> ConversionJudged {
    let copies = case.copies();
    let scenario: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&generated.scenario).unwrap()).unwrap();
    let raw = trees_alleles_all(&generated.trees, copies);
    let carried_before =
        |key: &(String, usize)| raw.get(key).map_or(0, |row| *row.iter().max().unwrap());
    let mut alleles = raw.clone();
    if !scenario["founders"]["selfing"].is_null() {
        let selfed = selfed_copies_of(case, &scenario);
        let ids = case.sequence_ids();
        for ((name, position), row) in &mut alleles {
            let seq = ids.iter().position(|id| id == name).unwrap();
            for (copies, pair) in selfed.iter().zip(row.chunks_mut(2)) {
                let nodes = [pair[0], pair[1]];
                for (allele, copy) in pair.iter_mut().zip(copies) {
                    *allele = nodes[source_at(copy, seq, position - 1) as usize];
                }
            }
        }
    }
    let records = read_records(&generated.truth, case.ploidy);
    let reference = read_fasta(&generated.truth.with_file_name("reference.fa"));
    // Las posiciones con registro pequeño propio (un estructural va en
    // registro aparte, y los alelos pequeños de su sitio pueden ir en el
    // registro de otra posición).
    let keys: BTreeSet<(String, usize)> = records
        .iter()
        .filter(|r| !r.structural)
        .map(|r| (r.sequence.clone(), r.position))
        .collect();
    let mut judged = ConversionJudged::default();
    // Los alelos que expresa un registro estructural: (secuencia, sitio,
    // copia).
    let as_structural: BTreeSet<(String, usize, u32)> = records
        .iter()
        .filter(|r| r.structural)
        .flat_map(|r| {
            (0u32..)
                .zip(&r.calls)
                .filter(|(_, call)| matches!(call, Call::Alternate(_)))
                .map(|(copy, _)| (r.sequence.clone(), r.position, copy))
        })
        .collect();
    // Las huellas de los estructurales de cada copia (ancla y última base
    // borrada; la inserción, su ancla), para lo que anulan.
    let mut svs: BTreeMap<(String, u32), Vec<(usize, usize)>> = BTreeMap::new();
    for record in records.iter().filter(|r| r.structural) {
        for (copy, call) in (0u32..).zip(&record.calls) {
            if let Call::Alternate(_) = call {
                svs.entry((record.sequence.clone(), copy))
                    .or_default()
                    .push((
                        record.position,
                        record.position + record.reference.len() - 1,
                    ));
            }
        }
    }
    let mut annulled: BTreeSet<(String, usize, u32)> = BTreeSet::new();
    let mut deleted: BTreeMap<(String, u32), Vec<(usize, usize)>> = BTreeMap::new();
    let covered = |deleted: &BTreeMap<(String, u32), Vec<(usize, usize)>>,
                   name: &str,
                   copy: u32,
                   from: usize,
                   to: usize| {
        deleted
            .get(&(name.to_owned(), copy))
            .is_some_and(|ranges| ranges.iter().any(|&(a, b)| a <= to && from <= b))
    };
    let mut expressed: BTreeSet<(String, usize)> = BTreeSet::new();
    let mut in_span: BTreeSet<(String, usize)> = BTreeSet::new();
    let mut shapes: BTreeMap<(String, usize, u8), Shape> = BTreeMap::new();
    let set_shape = |shapes: &mut BTreeMap<(String, usize, u8), Shape>,
                     name: &str,
                     site: usize,
                     allele: u8,
                     shape: Shape| {
        let previous = shapes.insert((name.to_owned(), site, allele), shape.clone());
        assert!(
            previous.as_ref().is_none_or(|p| *p == shape),
            "{name}:{site} alelo {allele} con dos formas: {previous:?} y {shape:?}"
        );
    };
    // Las formas de los estructurales, antes que nada: así una explicación
    // de un registro pequeño no puede dar otra forma a un alelo que la
    // verdad escribe como estructural.
    for record in records.iter().filter(|r| r.structural) {
        let Some(site) = alleles.get(&(record.sequence.clone(), record.position)) else {
            continue;
        };
        for (copy, call) in (0u32..).zip(&record.calls) {
            if let Call::Alternate(k) = call {
                let shape = Shape::Structural(
                    record.reference.len() - 1,
                    record.alternates[*k][1..].to_vec(),
                );
                set_shape(
                    &mut shapes,
                    &record.sequence,
                    record.position,
                    site[copy as usize],
                    shape,
                );
            }
        }
    }
    // Deleciones que borran otro sitio de su copia: (secuencia, sitio,
    // alelo, longitud, sitios y alelos borrados).
    let mut joined: Vec<Joined> = Vec::new();
    let mut start = 0;
    while start < records.len() {
        let (name, position) = (records[start].sequence.clone(), records[start].position);
        let end = start
            + records[start..]
                .iter()
                .take_while(|r| r.sequence == name && r.position == position)
                .count();
        let mut group: Vec<&Record> = records[start..end].iter().collect();
        start = end;
        group.sort_by_key(|r| !r.structural);
        judged.positions += 1;
        let key = (name.clone(), position);
        if carried_before(&key) > 3 {
            judged.written_more_than_three += 1;
        }
        let mut new_deletions: Vec<(u32, (usize, usize))> = Vec::new();
        for record in group {
            if record.structural {
                let last = position + record.reference.len() - 1;
                let site = alleles
                    .get(&key)
                    .unwrap_or_else(|| panic!("{name}:{position}: estructural sin sitio"));
                assert!(
                    record.reference.len() == 1 || record.alternates.iter().all(|a| a.len() == 1),
                    "{name}:{position}: estructural compuesto"
                );
                for (copy, call) in (0u32..).zip(&record.calls) {
                    match call {
                        Call::Reference => {}
                        Call::Star => {
                            judged.stars += 1;
                            assert!(covered(&deleted, &name, copy, position, last));
                        }
                        Call::Alternate(k) => {
                            let allele = site[copy as usize];
                            assert!(
                                allele > 0 && !covered(&deleted, &name, copy, position, position),
                                "{name}:{position} copia {copy}: estructural sin alelo ({allele}, {:?})",
                                deleted.get(&(name.clone(), copy))
                            );
                            let removed = record.reference.len() - 1;
                            let shape =
                                Shape::Structural(removed, record.alternates[*k][1..].to_vec());
                            set_shape(&mut shapes, &name, position, allele, shape);
                            if removed > 0 {
                                new_deletions.push((copy, (position + 1, last)));
                            }
                            expressed.insert(key.clone());
                        }
                    }
                }
                continue;
            }
            // El escritor recorta las bases iniciales comunes a todos los
            // alelos de un registro (`ATTC` → `AC,ATT` sale `TTC` → `C,TT`,
            // una base después): se prueba a devolverlas hasta cada uno de
            // los sitios anteriores seguidos sin registro propio ni sitio en
            // otro registro, en las 60 bases anteriores (del más lejano al
            // más cercano: los alelos de esos sitios no se expresan en otro
            // registro) y, por último, a empezar en el propio registro.
            let previous: Vec<usize> = alleles
                .range((name.clone(), position.saturating_sub(60))..(name.clone(), position))
                .rev()
                .map(|((_, q), _)| *q)
                .take_while(|q| {
                    !keys.contains(&(name.clone(), *q)) && !in_span.contains(&(name.clone(), *q))
                })
                .collect();
            // El propio registro, aunque no sea un sitio: una unión cuya
            // última base borrada es la de su ancla sale normalizada a la
            // izquierda, una base antes.
            let mut begins: Vec<usize> = previous.into_iter().rev().collect();
            begins.push(position);
            let mut solution = None;
            'begins: for &begin in &begins {
                // Detrás, las bases de la referencia que siguen al registro,
                // para que una deleción normalizada a la izquierda se
                // explique en su sitio aunque borre más allá del registro.
                let sequence = &reference[&name];
                let last = position + record.reference.len() - 1;
                let prefix = &sequence[begin - 1..position - 1];
                let suffix = &sequence[last..sequence.len().min(last + 60)];
                let extend = |bases: &[u8]| -> Vec<u8> {
                    if bases == b"*" {
                        bases.to_vec()
                    } else {
                        prefix.iter().chain(bases).chain(suffix).copied().collect()
                    }
                };
                let reference_bases = extend(&record.reference);
                let alternates: Vec<Vec<u8>> =
                    record.alternates.iter().map(|a| extend(a)).collect();
                // Los sitios que cubre el registro: el primero y los de
                // dentro sin registro propio; los de más de tres alelos
                // llevados pueden estar descartados.
                let span: Vec<usize> = alleles
                    .range((name.clone(), begin)..=(name.clone(), last))
                    .map(|((_, q), _)| *q)
                    .filter(|&q| q == position || !keys.contains(&(name.clone(), q)))
                    .collect();
                let optional: Vec<usize> = span
                    .iter()
                    .copied()
                    .filter(|&q| q != begin && carried_before(&(name.clone(), q)) > 3)
                    .collect();
                let carried = |copy: u32, included: &[usize]| -> Vec<usize> {
                    included
                        .iter()
                        .copied()
                        .filter(|&q| {
                            alleles[&(name.clone(), q)][copy as usize] > 0
                                && !covered(&deleted, &name, copy, q, q)
                                && !as_structural.contains(&(name.clone(), q, copy))
                        })
                        .collect()
                };
                for mask in 0..1_usize << optional.len() {
                    let included: Vec<usize> = span
                        .iter()
                        .copied()
                        .filter(|q| {
                            optional
                                .iter()
                                .position(|o| o == q)
                                .is_none_or(|bit| mask >> bit & 1 == 0)
                        })
                        .collect();
                    // Las explicaciones de cada copia: con todos sus
                    // alelos y, si la copia lleva un estructural cuya huella
                    // toca el registro, con lo que este anula (V2-CON-04,
                    // reglas de la versión 1: todo, salvo quizá el SNP de su
                    // ancla).
                    let mut options: Vec<Vec<Explanation>> = Vec::new();
                    for (copy, call) in (0u32..).zip(&record.calls) {
                        let sites = carried(copy, &included);
                        let alternate = match call {
                            Call::Star => None,
                            Call::Reference => Some(&reference_bases),
                            Call::Alternate(k) => Some(&alternates[*k]),
                        };
                        let attempt = |sites: &[usize]| -> Vec<Option<Vec<Step>>> {
                            match alternate {
                                None if sites.is_empty() => vec![None],
                                None => Vec::new(),
                                Some(alternate) => {
                                    let mut out = Vec::new();
                                    let limits = (
                                        reference_bases.len() - suffix.len(),
                                        alternate.len() - suffix.len(),
                                    );
                                    explain(
                                        &reference_bases,
                                        alternate,
                                        begin,
                                        sites,
                                        limits,
                                        (0, 0),
                                        &mut Vec::new(),
                                        &mut out,
                                    );
                                    // Primero las más parsimoniosas: las que
                                    // expresan menos alelos (una deleción
                                    // larga que borra otros sitios antes que
                                    // una cadena de piezas que casan con la
                                    // referencia por azar).
                                    // A igualdad, las que no borran más allá
                                    // del registro.
                                    out.sort_by_key(|steps| {
                                        let expressed = steps
                                            .iter()
                                            .filter(|s| matches!(s, Step::Expressed(..)))
                                            .count();
                                        let beyond = steps
                                            .iter()
                                            .filter(|s| matches!(s, Step::Expressed(q, Shape::Deletion(l)) if q + l > last))
                                            .count();
                                        (expressed, beyond)
                                    });
                                    out.into_iter().map(Some).collect()
                                }
                            }
                        };
                        let mut list: Vec<(Option<Vec<Step>>, Vec<usize>)> = attempt(&sites)
                            .into_iter()
                            .map(|e| (e, Vec::new()))
                            .collect();
                        if let Some(footprints) = svs.get(&(name.clone(), copy))
                            && footprints
                                .iter()
                                .any(|&(a, b)| a <= last + 1 && begin <= b + 1)
                            && !sites.is_empty()
                        {
                            // Si la huella pisa el registro, lo anulado va
                            // primero: es lo que hace la versión 1; si solo
                            // es contigua (el envoltorio puede ser mayor que
                            // el registro), después.
                            let touches =
                                footprints.iter().any(|&(a, b)| a <= last && position <= b);
                            let normal = std::mem::take(&mut list);
                            let anchors: Vec<usize> = sites
                                .iter()
                                .copied()
                                .filter(|q| footprints.iter().any(|&(a, _)| a == *q))
                                .collect();
                            let mut kept_options = vec![Vec::new()];
                            if !anchors.is_empty() {
                                kept_options.insert(0, anchors);
                            }
                            for kept in kept_options {
                                let cancelled: Vec<usize> = sites
                                    .iter()
                                    .copied()
                                    .filter(|q| !kept.contains(q))
                                    .collect();
                                list.extend(
                                    attempt(&kept).into_iter().map(|e| (e, cancelled.clone())),
                                );
                            }
                            if touches {
                                list.extend(normal);
                            } else {
                                list.splice(0..0, normal);
                            }
                        }
                        options.push(list);
                    }
                    let fixes_of = |copy: u32, steps: &Option<Vec<Step>>| -> Vec<Fix> {
                        let Some(steps) = steps else {
                            return Vec::new();
                        };
                        steps
                            .iter()
                            .filter_map(|step| match step {
                                Step::Expressed(q, shape) => {
                                    let key = (*q, alleles[&(name.clone(), *q)][copy as usize]);
                                    if let Shape::Deletion(length) = shape
                                        && steps.iter().any(|s| {
                                            matches!(s, Step::Dropped(d) if q < d && *d <= q + length)
                                        })
                                    {
                                        let dropped = steps
                                            .iter()
                                            .filter_map(|s| match s {
                                                Step::Dropped(d) if q < d && *d <= q + length => {
                                                    Some((*d, alleles[&(name.clone(), *d)][copy as usize]))
                                                }
                                                _ => None,
                                            })
                                            .collect();
                                        return Some(Fix::AtMost(key, *length, dropped));
                                    }
                                    Some(Fix::Exact(key, shape.clone()))
                                }
                                Step::Dropped(_) => None,
                            })
                            .collect()
                    };
                    let fixes: Vec<Vec<Vec<Fix>>> = (0u32..)
                        .zip(&options)
                        .map(|(copy, list)| {
                            list.iter()
                                .map(|(steps, _)| fixes_of(copy, steps))
                                .collect()
                        })
                        .collect();
                    // Las formas ya conocidas de los sitios del registro.
                    let seed = Fixed {
                        exact: shapes
                            .range((name.clone(), begin, 0)..=(name.clone(), last, u8::MAX))
                            .map(|((_, q, a), shape)| ((*q, *a), shape.clone()))
                            .collect(),
                        at_most: BTreeMap::new(),
                    };
                    // Las copias con las mismas opciones se eligen juntas, y
                    // primero las que tienen menos.
                    let mut patterns: Vec<(Vec<Vec<Fix>>, Vec<usize>)> = Vec::new();
                    for (copy, fix) in fixes.into_iter().enumerate() {
                        match patterns.iter_mut().find(|(f, _)| *f == fix) {
                            Some((_, members)) => members.push(copy),
                            None => patterns.push((fix, vec![copy])),
                        }
                    }
                    patterns.sort_by_key(|(fix, _)| fix.len());
                    let pattern_fixes: Vec<Vec<Vec<Fix>>> =
                        patterns.iter().map(|(fix, _)| fix.clone()).collect();
                    let mut chosen = Vec::new();
                    let mut budget = 2_000_000;
                    let explained =
                        choose(&pattern_fixes, &seed, &mut chosen, &mut budget).then(|| {
                            let mut index_of = vec![0; options.len()];
                            for ((_, members), &index) in patterns.iter().zip(&chosen) {
                                for &copy in members {
                                    index_of[copy] = index;
                                }
                            }
                            options
                                .into_iter()
                                .zip(index_of)
                                .map(|(mut list, index)| list.swap_remove(index))
                                .collect::<Vec<_>>()
                        });
                    if let Some(explained) = explained {
                        solution = Some((begin, last, included, explained));
                        break 'begins;
                    }
                }
            }
            let Some((begin, last, included, explained)) = solution else {
                let detail: Vec<String> = (0u32..)
                    .zip(&record.calls)
                    .filter(|(copy, call)| {
                        **call != Call::Reference
                            || alleles
                                .range(
                                    (name.clone(), position)
                                        ..=(name.clone(), position + record.reference.len()),
                                )
                                .any(|(_, row)| row[*copy as usize] > 0)
                    })
                    .map(|(copy, call)| {
                        let alternate = match call {
                            Call::Alternate(k) => {
                                String::from_utf8_lossy(&record.alternates[*k]).into_owned()
                            }
                            Call::Reference => "REF".to_owned(),
                            Call::Star => "*".to_owned(),
                        };
                        let sites: Vec<(usize, u8)> = alleles
                            .range(
                                (name.clone(), position.saturating_sub(60))
                                    ..(name.clone(), position + 60),
                            )
                            .filter(|(_, row)| row[copy as usize] > 0)
                            .map(|((_, q), row)| (*q, row[copy as usize]))
                            .collect();
                        format!("copia {copy} {alternate}: {sites:?}")
                    })
                    .collect();
                panic!(
                    "{name}:{position}: la verdad no se explica con los alelos del .trees: {} \
                     (comienzos {begins:?}):\n{}",
                    String::from_utf8_lossy(&record.reference),
                    detail.join("\n")
                );
            };
            if begin != position {
                judged.trimmed += 1;
            }
            if included.len() > 1 {
                judged.compound += 1;
            }
            for &q in &included {
                if q != position {
                    assert!(
                        in_span.insert((name.clone(), q)),
                        "{name}:{q} en dos registros"
                    );
                }
            }
            for ((copy, (steps, cancelled)), call) in (0u32..).zip(explained).zip(&record.calls) {
                for q in cancelled {
                    judged.annulled += 1;
                    annulled.insert((name.clone(), q, copy));
                }
                let Some(steps) = steps else {
                    judged.stars += 1;
                    assert!(
                        covered(&deleted, &name, copy, position, last),
                        "{name}:{position} copia {copy}: `*` sin deleción que se solape"
                    );
                    continue;
                };
                // Una copia borrada aquí lleva `*` o, si el escritor no
                // puede saber qué bases borró su registro compuesto
                // (`surely_lost` del escritor de la verdad), la referencia;
                // nunca un alternativo.
                assert!(
                    *call == Call::Reference || !covered(&deleted, &name, copy, position, position),
                    "{name}:{position} copia {copy}: borrada y sin `*` ({:?})",
                    deleted.get(&(name.clone(), copy))
                );
                for step in &steps {
                    match step {
                        Step::Dropped(_) => judged.deleted_alleles += 1,
                        Step::Expressed(q, shape) => {
                            let allele = alleles[&(name.clone(), *q)][copy as usize];
                            expressed.insert((name.clone(), *q));
                            if let Shape::Deletion(length) = shape {
                                new_deletions.push((copy, (q + 1, q + length)));
                                let dropped: Vec<(usize, u8)> = steps
                                    .iter()
                                    .filter_map(|s| match s {
                                        Step::Dropped(d) if q < d && *d <= q + length => {
                                            Some((*d, alleles[&(name.clone(), *d)][copy as usize]))
                                        }
                                        _ => None,
                                    })
                                    .collect();
                                if !dropped.is_empty() {
                                    joined.push((name.clone(), *q, allele, *length, dropped));
                                    continue;
                                }
                            }
                            set_shape(&mut shapes, &name, *q, allele, shape.clone());
                        }
                    }
                }
            }
        }
        for (copy, range) in new_deletions {
            deleted.entry((name.clone(), copy)).or_default().push(range);
        }
    }
    // Las copias borradas por una deleción de otro registro.
    for ((name, q), row) in &alleles {
        for (copy, &allele) in (0u32..).zip(row) {
            if allele > 0
                && covered(&deleted, name, copy, *q, *q)
                && !in_span.contains(&(name.clone(), *q))
            {
                judged.deleted_alleles += 1;
            }
        }
    }
    // Las uniones. Primero, las deleciones que solo borran sitios cuyas
    // formas se conocen y que no las alargan: su forma propia es la que se
    // ve (una deleción que contiene un SNP, por ejemplo).
    for (name, q, allele, length, dropped) in &joined {
        let inner_ends: Option<Vec<usize>> = dropped
            .iter()
            .map(|(d, a)| match shapes.get(&(name.clone(), *d, *a))? {
                Shape::Deletion(other) => Some(d + other),
                _ => Some(0),
            })
            .collect();
        if inner_ends.is_some_and(|ends| ends.iter().all(|&e| e < q + length)) {
            set_shape(&mut shapes, name, *q, *allele, Shape::Deletion(*length));
            judged.contained += 1;
        }
    }
    for (name, q, allele, length, dropped) in &joined {
        let own = shapes.get(&(name.clone(), *q, *allele));
        let Some(Shape::Deletion(own)) = own else {
            assert!(own.is_none(), "{name}:{q} alelo {allele} con dos formas");
            judged.unverified += 1;
            continue;
        };
        let mut end = Some(q + own);
        for (d, a) in dropped {
            match shapes.get(&(name.clone(), *d, *a)) {
                Some(Shape::Deletion(other)) => end = end.map(|e| e.max(d + other)),
                Some(_) => {}
                None => end = None,
            }
        }
        match end {
            Some(end) => {
                assert_eq!(
                    q + length,
                    end,
                    "{name}:{q}: la deleción no borra la unión: alelo {allele} propia {own}, \
                     borrados {:?}",
                    dropped
                        .iter()
                        .map(|(d, a)| (d, a, shapes.get(&(name.clone(), *d, *a))))
                        .collect::<Vec<_>>()
                );
                if *length > *own {
                    judged.unions += 1;
                }
            }
            None => judged.unverified += 1,
        }
    }
    // Dos alelos de un sitio, de forma distinta.
    let mut by_site: BTreeMap<(String, usize), Vec<&Shape>> = BTreeMap::new();
    for ((name, q, _), shape) in &shapes {
        by_site.entry((name.clone(), *q)).or_default().push(shape);
        match shape {
            Shape::Snp(_) => {}
            Shape::Structural(..) => judged.structurals += 1,
            Shape::Insertion(_) | Shape::Deletion(_) => judged.indels += 1,
        }
    }
    for (key, list) in &by_site {
        let distinct: BTreeSet<&&Shape> = list.iter().collect();
        assert_eq!(
            distinct.len(),
            list.len(),
            "{key:?}: dos alelos con la misma forma"
        );
    }
    let union_only = joined
        .iter()
        .map(|(n, q, a, ..)| (n.clone(), *q, *a))
        .filter(|k| !shapes.contains_key(k))
        .collect::<BTreeSet<_>>()
        .len();
    // Los sitios que la verdad no expresa.
    let (mut sure, mut maybe) = (0, 0);
    let mut erased_and_annulled = 0;
    for (key, row) in &alleles {
        if expressed.contains(key) || row.iter().all(|&a| a == 0) {
            continue;
        }
        let surviving = (0u32..).zip(row).any(|(copy, &a)| {
            a > 0
                && !covered(&deleted, &key.0, copy, key.1, key.1)
                && !annulled.contains(&(key.0.clone(), key.1, copy))
        });
        let more = carried_before(key) > 3;
        // Un sitio cuyas copias anula todas un estructural suyo cercano
        // (V2-CON-04) no tiene registro: lo anulado se cuenta igual.
        let near: Vec<u32> = (0u32..)
            .zip(row)
            .filter(|&(copy, &a)| {
                a > 0
                    && !covered(&deleted, &key.0, copy, key.1, key.1)
                    && !annulled.contains(&(key.0.clone(), key.1, copy))
            })
            .map(|(copy, _)| copy)
            .collect();
        let annullable = near.iter().all(|&copy| {
            svs.get(&(key.0.clone(), copy)).is_some_and(|footprints| {
                footprints
                    .iter()
                    .any(|&(a, b)| a <= key.1 + 60 && key.1 <= b + 60)
            })
        });
        if surviving && !more && annullable {
            judged.annulled += near.len();
            for &copy in &near {
                annulled.insert((key.0.clone(), key.1, copy));
            }
            judged.annulled_unwritten += 1;
            continue;
        }
        match (surviving, more) {
            (true, true) => sure += 1,
            (true, false) => panic!("{key:?} falta en la verdad"),
            (false, true) => maybe += 1,
            (false, false) => {
                judged.erased_sites += 1;
                if (0u32..)
                    .zip(row)
                    .any(|(copy, &a)| a > 0 && annulled.contains(&(key.0.clone(), key.1, copy)))
                {
                    erased_and_annulled += 1;
                }
            }
        }
    }
    let counts = &scenario["founders"]["counts"];
    let number = |value: &serde_json::Value| value.as_u64().unwrap() as usize;
    let discarded = number(&counts["discarded_sites"]["more_than_three_alleles"]);
    assert!(
        sure <= discarded && discarded <= sure + maybe,
        "descartados {discarded}, esperados entre {sure} y {}: {counts}",
        sure + maybe
    );
    assert_eq!(
        number(&counts["converted"]["structurals"]),
        judged.structurals,
        "{counts}"
    );
    // Ningún sitio sin contar (V2-SAL-01): cada sitio de msprime se escribe,
    // se descarta, lo deja sin copias la autofecundación o lo dejan sin copias las
    // deleciones; por secuencia y en total.
    let founders = &scenario["founders"];
    for block in founders["sequences"]
        .as_array()
        .unwrap()
        .iter()
        .chain(std::iter::once(counts))
    {
        let gone = &block["discarded_sites"];
        let selfing = block
            .get("selfing_lost")
            .map_or(0, |lost| number(&lost["sites"]));
        assert_eq!(
            number(&block["msprime_sites"]),
            number(&block["sites"])
                + number(&gone["more_than_three_alleles"])
                + number(&gone["reference_not_acgt"])
                + number(&gone["supplied"])
                + selfing
                + number(&block["deletion_lost"]["sites"]),
            "{block}"
        );
    }
    // Los alelos que un estructural anula en todas sus copias no se ven en
    // la verdad, pero gps los cuenta como convertidos si lo eran.
    let mut hidden = 0;
    for ((name, q), row) in &alleles {
        let mut by_allele: BTreeMap<u8, Vec<u32>> = BTreeMap::new();
        for (copy, &a) in (0u32..).zip(row) {
            if a > 0 && !covered(&deleted, name, copy, *q, *q) {
                by_allele.entry(a).or_default().push(copy);
            }
        }
        for (a, list) in by_allele {
            let key = (name.clone(), *q, a);
            if !shapes.contains_key(&key)
                && !joined
                    .iter()
                    .any(|(n, s, b, ..)| (n, s, b) == (name, q, &a))
                && list
                    .iter()
                    .all(|&c| annulled.contains(&(name.clone(), *q, c)))
            {
                hidden += 1;
            }
        }
    }
    // Y una deleción que alarga una unión y no se ve sola tampoco: la
    // verdad no dice su forma.
    let extending = joined
        .iter()
        .flat_map(|(n, _, _, _, dropped)| dropped.iter().map(move |(d, a)| (n.clone(), *d, *a)))
        .filter(|k| {
            !shapes.contains_key(k)
                && !joined
                    .iter()
                    .any(|(n, q, a, ..)| (n, q, a) == (&k.0, &k.1, &k.2))
        })
        .collect::<BTreeSet<_>>()
        .len();
    let indels = number(&counts["converted"]["indels"]);
    let seen = judged.indels + union_only;
    assert!(
        seen <= indels && indels <= seen + hidden + extending,
        "indels {indels}, vistos {seen}, {hidden} ocultos y {extending} que pueden alargar una \
         unión: {counts}"
    );
    // Los que dejan sin copias las deleciones: los borrados del juez, salvo
    // los que tienen alguna copia anulada por un estructural (V2-CON-04:
    // gps los escribe, la anulación llega después, en el plan de los
    // estructurales, y el juez no distingue en ellos lo borrado de lo
    // anulado) y las deleciones que solo alargan una unión (gps las escribe
    // dentro de ella; el juez las ve borradas).
    let lost = number(&counts["deletion_lost"]["sites"]);
    let unexplained = judged.erased_sites - erased_and_annulled;
    assert!(
        unexplained.saturating_sub(extending) <= lost && lost <= judged.erased_sites,
        "deletion_lost {lost}, borrados {} ({erased_and_annulled} con copias anuladas, \
         {extending} que pueden alargar una unión)",
        judged.erased_sites
    );
    // gps cuenta lo anulado por locus y copia; el juez, por sitio y copia,
    // y atribuye a la anulación cualquier alelo que falte en una copia con
    // un estructural que toque su registro, así que solo da una cota alta.
    let cancelled = number(&scenario["counts"]["structural"]["small_alleles_cancelled"]);
    assert!(
        cancelled <= judged.annulled && (cancelled == 0) == (judged.annulled == 0),
        "anulados {cancelled}, como mucho {}: {}",
        judged.annulled,
        scenario["counts"]["structural"]
    );
    eprintln!("{judged:?}; {counts}");
    judged
}

/// **Identidad con conversión** (V2-VAL-01, V2-CON-01 a 07, entrega 22):
/// triploide, diversidad de 0,06 por base con un tercio de los alelos
/// convertidos, para que haya deleciones que borran otros sitios
/// (V2-CON-06), `*` (DA-2), registros compuestos (también recortados por el
/// escritor) y estructurales que anulan lo pequeño de su copia (V2-CON-04).
/// El juez ([`judge_conversion`]) exige que cada caso ocurra. Muere si las
/// portadoras de un *indel* o un estructural salen de otro alelo o si la
/// deleción no manda.
///
/// **Lo que no puede ejercitar.** Con más diversidad (0,2 por base) la
/// descomposición de los registros compuestos deja de ser única y el juez
/// tiene que adivinar; por eso no pide sitios de más de tres alelos
/// llevados (salen con 0,2). Y las uniones de dos deleciones solapadas solo
/// se comprueban cuando las dos formas se ven por separado en otras copias,
/// lo que casi nunca pasa (si una nació sobre la otra, todas las copias de
/// la joven llevan la vieja): el juez las cuenta, pero no las exige; las
/// comprueba la prueba unitaria
/// `two_overlapping_deletions_of_a_copy_delete_their_union`.
#[test]
fn the_identity_holds_with_converted_indels_and_structurals() {
    use common::founders::with_conversion;
    let case = FoundersCase {
        ploidy: 3,
        individuals: 8,
        population_size: 1000.0,
        snp_rate: 6e-6,
        recombination_rate: 1e-5,
        sequences: 2,
        length: 6000,
        seed: 220_101,
    };
    let dir = workdir("founders_identity_conversion");
    let config = with_conversion(
        &founders_config(&case, ""),
        2.5e-6,
        5e-7,
        "min_length = 50\nmax_length = 200",
    );
    let generated = generate_with(CONSTANT_MODEL, &config, &dir);
    let judged = judge_conversion(&case, &generated);
    assert!(judged.positions > 500, "{judged:?}");
    assert!(judged.indels > 150, "{judged:?}");
    assert!(judged.structurals > 20, "{judged:?}");
    assert!(judged.deleted_alleles > 100, "{judged:?}");
    assert!(judged.stars > 100, "{judged:?}");
    assert!(judged.compound > 20, "{judged:?}");
    assert!(judged.trimmed > 0, "{judged:?}");
}

/// **Identidad con conversión y autofecundación** (V2-VAL-01, V3-AUT-03):
/// diploide, `selfing = 0.6`, con *indels* y estructurales y secuencias de
/// 0,6 Morgan, para que haya tramos a medias. El juez de la conversión aplica
/// antes la autofecundación ([`selfed_copies_of`]): las deleciones de la
/// verdad son las de las copias ya autofecundadas. Muere si la conversión ve
/// las portadoras de antes.
#[test]
fn the_identity_holds_with_conversion_and_selfing() {
    use common::founders::with_conversion;
    let case = FoundersCase {
        ploidy: 2,
        individuals: 20,
        population_size: 1000.0,
        snp_rate: 4e-6,
        recombination_rate: 1e-4,
        sequences: 3,
        length: 6000,
        seed: 220_102,
    };
    let dir = workdir("founders_identity_conversion_selfing");
    let config = with_selfing(
        &with_conversion(
            &founders_config(&case, ""),
            2e-6,
            1e-6,
            "min_length = 50\nmax_length = 300",
        ),
        0.6,
    );
    let generated = generate_with(CONSTANT_MODEL, &config, &dir);
    let scenario: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&generated.scenario).unwrap()).unwrap();
    let partial: usize = selfed_individuals(&scenario, &case.lengths())
        .iter()
        .map(|individual| individual.partial_sequences(&case.lengths()))
        .sum();
    assert!(partial > 10, "{partial} secuencias a medias");
    let judged = judge_conversion(&case, &generated);
    assert!(judged.positions > 200, "{judged:?}");
    assert!(judged.indels > 50, "{judged:?}");
    assert!(judged.deleted_alleles > 5, "{judged:?}");
    assert!(judged.structurals > 5, "{judged:?}");
}

/// Los motivos plantados de las pruebas de los microsatélites ligados: una
/// densidad alta (unos 3000 tractos por Mb) para que haya decenas en pocas
/// kb.
const PLANTED: &str = "\
[[microsatellites.planted]]
motif = \"A\"
per_mb = 1500
mean_extra_copies = 3.0
[[microsatellites.planted]]
motif = \"AC\"
per_mb = 1000
mean_extra_copies = 5.0
[[microsatellites.planted]]
motif = \"AAT\"
per_mb = 500
mean_extra_copies = 2.0";

/// Lo que ha ejercitado [`judge_repeats`].
#[derive(Debug, Default)]
struct RepeatsJudged {
    /// Tractos de las genealogías comparados con la verdad.
    tracts: usize,
    /// Tractos con más de un valor entre las copias del `.trees`.
    varying: usize,
    /// Registros de microsatélite de la verdad.
    records: usize,
    /// Veces que un individuo con repeticiones distintas en sus dos nodos del
    /// `.trees` las tiene iguales tras la autofecundación, y veces que las
    /// conserva cambiadas de copia.
    fixed: usize,
    swapped: usize,
    /// Tractos partidos por un cambio de origen de alguna copia (el corte cae
    /// dentro del tracto) con repeticiones distintas en los dos nodos.
    split: usize,
    /// Lo mismo, con el corte entre la base de anclaje y la primera del
    /// tracto.
    anchored: usize,
    /// Tractos interrumpidos (el tracto no es una sola tirada pura) de la
    /// genealogía.
    interrupted: usize,
    /// Tractos interrumpidos con alguna copia fuera del antepasado cuyo alelo
    /// se ha comparado base a base.
    interrupted_varying: usize,
    /// Mutaciones silenciosas de los tractos en el `.trees` (las que
    /// cruzarían un borde), que `mutations` no debe contar.
    silent: u64,
    /// Tractos cuyo registro de la verdad abarca más que el tracto (dos
    /// microsatélites pegados en un registro): de esos solo se comparan las
    /// repeticiones, no las bases.
    fused: usize,
}

/// La tirada pura más larga de `motif` (o de una rotación suya) en `bases`:
/// su inicio y sus unidades completas, la de más a la izquierda si hay
/// empate (F1-SSR-03). Escrita aquí aparte de la de gps.
fn pure_run(bases: &[u8], motif: &[u8]) -> (usize, usize) {
    let period = motif.len();
    let rotations: Vec<Vec<u8>> = (0..period)
        .map(|shift| [&motif[shift..], &motif[..shift]].concat())
        .collect();
    let mut best = (0, 0);
    for start in 0..bases.len().saturating_sub(period - 1) {
        if !rotations
            .iter()
            .any(|r| bases[start..start + period] == r[..])
        {
            continue;
        }
        let mut end = start + period;
        while end < bases.len() && bases[end] == bases[end - period] {
            end += 1;
        }
        let units = (end - start) / period;
        if units > best.1 {
            best = (start, units);
        }
    }
    best
}

/// El alelo esperado de un tracto de bases `bases` cuya tirada más larga
/// empieza en `start` y tiene `units` unidades, con `value` repeticiones en
/// esa tirada: las unidades se ganan o se pierden al principio de la
/// tirada y el resto del tracto no cambia (V2-SSR-04, F1-SSR-03).
fn expected_allele(
    bases: &[u8],
    period: usize,
    start: usize,
    units: usize,
    value: usize,
) -> Vec<u8> {
    let unit = &bases[start..start + period];
    let mut allele = bases[..start].to_vec();
    if value >= units {
        allele.extend(unit.repeat(value - units));
        allele.extend_from_slice(&bases[start..]);
    } else {
        allele.extend_from_slice(&bases[start + (units - value) * period..]);
    }
    allele
}

/// Los tractos de `microsatellites.tsv` de una salida: por (secuencia, base
/// de anclaje), las bases del tracto en la referencia escrita
/// (`reference.fa`) y su motivo.
fn listed_tracts(generated: &Generated) -> BTreeMap<(String, usize), (Vec<u8>, Vec<u8>)> {
    let mut reference: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    let mut name = String::new();
    for line in std::fs::read_to_string(generated.truth.with_file_name("reference.fa"))
        .unwrap()
        .lines()
    {
        if let Some(header) = line.strip_prefix('>') {
            name = header.split_whitespace().next().unwrap().to_owned();
            reference.insert(name.clone(), Vec::new());
        } else {
            reference
                .get_mut(&name)
                .unwrap()
                .extend(line.trim().bytes());
        }
    }
    let listed =
        std::fs::read_to_string(generated.truth.with_file_name("microsatellites.tsv")).unwrap();
    listed
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let first: usize = fields[2].parse().unwrap();
            let last: usize = fields[3].parse().unwrap();
            let bases = reference[fields[0]][first - 1..last].to_ascii_uppercase();
            (
                (fields[0].to_owned(), fields[1].parse().unwrap()),
                (bases, fields[4].as_bytes().to_vec()),
            )
        })
        .collect()
}

/// **Juez de los microsatélites ligados** (V2-VAL-01, V2-SSR-02, V2-SSR-04,
/// entrega 23). El lado de msprime lo lee `tests/founders/repeats.py` de los
/// `.trees`, con la procedencia de cada llamada de microsatélites, sin el
/// ayudante. Exige:
///
/// - que cada copia de cada tracto de la genealogía tenga en la verdad un
///   alelo cuyas repeticiones (las del antepasado más lo que el alelo gana
///   o pierde, en motivos) sean su estado en el `.trees`; con
///   autofecundación (`selfed`, de [`selfed_copies_of`], y los nombres de
///   las secuencias), el estado de la copia del antepasado de la que viene
///   la primera base del tracto (V3-AUT-03). Un tracto sin
///   registro en la verdad debe estar en el antepasado en todas las copias;
/// - que todo registro de microsatélite de la verdad sea un tracto de la
///   genealogía (en estas pruebas nada suministrado toca un tracto);
/// - que el alelo de cada copia sea, **base a base**, el tracto de la
///   referencia con las unidades ganadas o perdidas al principio de su
///   tirada pura más larga ([`pure_run`], [`expected_allele`]), también en
///   los tractos interrumpidos; salvo si el registro abarca dos tractos
///   pegados, donde solo se comparan las repeticiones;
/// - las repeticiones del antepasado: las de la tirada pura más larga del
///   tracto (`microsatellites.tsv`, que la prueba pide con `write_tracts`);
///   el máximo, las que llevan el tracto entero a `max_units`; la tasa,
///   `microsatellite_rate` por las repeticiones del tracto entero; la
///   semilla, la de la llamada de su grupo en `scenario.json`, y los
///   recuentos de `counts.microsatellites` (tractos);
/// - que `mutations`, por secuencia y en total, sean las mutaciones de los
///   tractos del `.trees` que cambian el número de repeticiones (las
///   silenciosas de los bordes no cuentan; las cuenta `repeats.py`).
fn judge_repeats(
    generated: &Generated,
    ploidy: u8,
    rate: f64,
    max_units: usize,
    selfed: Option<(&[String], &[[Segments; 2]])>,
) -> RepeatsJudged {
    use common::founders::{read_repeat_records, repeats_side};
    let side = repeats_side(&generated.trees);
    let records = read_repeat_records(&generated.truth, ploidy);
    let listed = listed_tracts(generated);
    let by_anchor: BTreeMap<(String, usize), &common::founders::RepeatRecord> = records
        .iter()
        .map(|record| ((record.name.clone(), record.anchor), record))
        .collect();
    let scenario: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&generated.scenario).unwrap()).unwrap();
    let founders = &scenario["founders"];
    assert_eq!(founders["microsatellite_rate"], rate, "{founders}");
    let mut judged = RepeatsJudged {
        records: records.len(),
        ..RepeatsJudged::default()
    };
    let mut groups: BTreeSet<(String, u32, u32)> = BTreeSet::new();
    let mut matched = BTreeSet::new();
    for tract in &side.tracts {
        judged.tracts += 1;
        groups.insert((tract.name.clone(), tract.ancestral, tract.maximum));
        let distinct: BTreeSet<u32> = tract.values.iter().copied().collect();
        judged.varying += usize::from(distinct.len() > 1);
        // El valor que debe tener cada copia: el del `.trees` o, con
        // autofecundación, el de la copia del antepasado de la que viene la
        // primera base del tracto (la `position`, en base 0).
        let mut expected = tract.values.clone();
        if let Some((names, selfed)) = selfed {
            let seq = names.iter().position(|name| *name == tract.name).unwrap();
            let length = listed[&(tract.name.clone(), tract.position)].0.len();
            for (individual, copies) in selfed.iter().enumerate() {
                let nodes = [
                    tract.values[2 * individual],
                    tract.values[2 * individual + 1],
                ];
                let at = |base: usize| copies.each_ref().map(|copy| source_at(copy, seq, base));
                let sources = at(tract.position);
                for (copy, source) in sources.into_iter().enumerate() {
                    expected[2 * individual + copy] = nodes[source as usize];
                }
                if nodes[0] != nodes[1] {
                    judged.fixed += usize::from(sources[0] == sources[1]);
                    judged.swapped += usize::from(sources == [1, 0]);
                    judged.split += usize::from(sources != at(tract.position + length - 1));
                    judged.anchored += usize::from(sources != at(tract.position - 1));
                }
            }
        }
        // La primera base del tracto es la `position + 1` (base 1); su
        // ancla, la `position`.
        let Some(record) = by_anchor.get(&(tract.name.clone(), tract.position)) else {
            assert!(
                expected.iter().all(|value| *value == tract.ancestral),
                "{}:{} varía en el .trees y no está en la verdad",
                tract.name,
                tract.position
            );
            continue;
        };
        matched.insert((tract.name.clone(), tract.position));
        let (bases, motif) = &listed[&(tract.name.clone(), tract.position)];
        assert_eq!(&record.motif, motif, "{record:?}");
        let period = motif.len();
        let units = bases.len() as f64 / period as f64;
        let (run_start, run_units) = pure_run(bases, motif);
        let interrupted = run_units * period != bases.len();
        judged.interrupted += usize::from(interrupted);
        assert_eq!(tract.ancestral as usize, run_units, "{record:?}");
        assert_eq!(
            tract.maximum as usize - tract.ancestral as usize,
            (max_units * period - bases.len()) / period,
            "{record:?}"
        );
        assert!(
            (tract.rate - rate * units).abs() <= 1e-12 * rate * units,
            "{}: tasa {} y no {rate} × {units}",
            tract.name,
            tract.rate
        );
        let single = record.reference == *bases;
        judged.fused += usize::from(!single);
        for (copy, value) in expected.iter().enumerate() {
            assert_eq!(
                record.units(copy, tract.ancestral),
                Some(i64::from(*value)),
                "{}:{} copia {copy}",
                tract.name,
                tract.position
            );
            if single {
                let allele = match record.alleles[copy].unwrap() {
                    0 => &record.reference,
                    k => &record.alternates[k - 1],
                };
                assert_eq!(
                    *allele,
                    expected_allele(bases, period, run_start, run_units, *value as usize),
                    "{}:{} copia {copy}: alelo de la verdad y esperado",
                    tract.name,
                    tract.position
                );
            }
        }
        judged.interrupted_varying +=
            usize::from(single && interrupted && expected.iter().any(|v| *v != tract.ancestral));
        // La semilla de su llamada, en `scenario.json`.
        let sequence = founders["sequences"]
            .as_array()
            .unwrap()
            .iter()
            .find(|s| s["id"] == tract.name.as_str())
            .unwrap();
        let call = sequence["microsatellites"]["calls"]
            .as_array()
            .unwrap()
            .iter()
            .find(|call| call["ancestral"] == tract.ancestral && call["maximum"] == tract.maximum)
            .unwrap_or_else(|| panic!("sin llamada para {tract:?}"));
        assert_eq!(call["seed"], tract.seed, "{call}");
    }
    let unmatched: Vec<_> = records
        .iter()
        .filter(|record| !matched.contains(&(record.name.clone(), record.anchor)))
        .map(|record| (&record.name, record.anchor))
        .collect();
    assert!(
        unmatched.is_empty(),
        "microsatélites de la verdad sin tracto: {unmatched:?}"
    );
    let counts = &founders["counts"]["microsatellites"];
    assert_eq!(counts["tracts"], judged.tracts, "{counts}");
    assert!(counts.get("groups").is_none(), "{counts}");
    // Las mutaciones que cambian el número de repeticiones, por secuencia y
    // en total, contadas en el `.trees` por `repeats.py`.
    let mut changing = 0;
    for (name, changed, all) in &side.mutations {
        let sequence = founders["sequences"]
            .as_array()
            .unwrap()
            .iter()
            .find(|s| s["id"] == name.as_str())
            .unwrap();
        assert_eq!(sequence["microsatellites"]["mutations"], *changed, "{name}");
        changing += changed;
        judged.silent += all - changed;
    }
    assert_eq!(counts["mutations"], changing, "{counts}");
    assert_eq!(counts["calls"], groups.len(), "{counts}");
    judged
}

/// **Identidad de los microsatélites ligados** (V2-VAL-01, V2-SSR-02,
/// V2-SSR-04, entrega 23). Diploide, 20 individuos, dos secuencias de 20 kb
/// con unos 120 tractos plantados (A, AC y AAT), `microsatellite_rate =
/// 1.5e-5` (θ de 0,06 por repetición, en torno a 0,6 en un tracto de 10:
/// unos tractos varían y otros no) y `expansion_bias = 0.6`. El juez ([`judge_repeats`]) compara las
/// repeticiones de cada copia en la verdad con su estado en el `.trees`, y
/// las repeticiones del antepasado, el máximo, la tasa y la semilla de cada
/// tracto con la referencia y `scenario.json`.
///
/// Muere si el alelo de un tracto se construye con otra cuenta (otro
/// antepasado, unidades de más o de menos), si las copias se desalinean, si
/// un tracto desliza además con el modelo de la versión 1, si la tasa no es
/// por repetición del tracto entero o si la semilla no es la de su grupo.
#[test]
fn the_repeats_of_each_copy_are_the_states_of_the_trees() {
    use common::founders::with_microsatellites;
    let case = FoundersCase {
        ploidy: 2,
        individuals: 20,
        population_size: 1000.0,
        snp_rate: 1e-6,
        recombination_rate: 1e-6,
        sequences: 2,
        length: 20_000,
        seed: 230_101,
    };
    let dir = workdir("founders_identity_repeats");
    let config = with_microsatellites(
        &founders_config(&case, ""),
        1.5e-5,
        &format!("expansion_bias = 0.6\nwrite_tracts = true\n{PLANTED}"),
    );
    let generated = generate_with(CONSTANT_MODEL, &config, &dir);
    let judged = judge_repeats(&generated, case.ploidy, 1.5e-5, 200, None);
    eprintln!("{judged:?}");
    // Se ejercitan los tres casos: tractos que varían, tractos sin
    // registro (todas las copias en el antepasado) y, como hay más
    // registros que tractos que varían, alguno con todas las copias en un
    // mismo alelo derivado.
    assert!(judged.tracts > 80, "{judged:?}");
    assert!(judged.varying > 60, "{judged:?}");
    assert!(judged.tracts >= judged.records + 5, "{judged:?}");
    assert!(judged.records > judged.varying, "{judged:?}");
}

/// **Microsatélites con autofecundación** (V3-AUT-03, V2-SSR-04): diploide,
/// 40 individuos, `selfing = 0.6`, secuencias de un Morgan. Cada copia lleva
/// en cada tracto las repeticiones de la copia del antepasado de la que viene
/// la primera base del tracto. El juez exige que haya cientos de individuos
/// igualados con repeticiones distintas en el `.trees`, otros con las dos
/// cambiadas de copia, tractos **partidos** por un corte, que son los que
/// distinguen la primera base de la última, y alguno con el corte entre la
/// base de anclaje y la primera (con esta semilla, muy pocos). Muere si la
/// autofecundación no se aplica a los microsatélites, si la segunda copia se
/// iguala siempre a la primera o si manda la base de anclaje o la última del
/// tracto.
#[test]
fn with_selfing_each_copy_carries_the_repeats_of_the_first_base_of_the_tract() {
    use common::founders::with_microsatellites;
    let case = FoundersCase {
        ploidy: 2,
        individuals: 40,
        population_size: 1000.0,
        snp_rate: 5e-7,
        recombination_rate: 1e-4,
        sequences: 8,
        length: 10_000,
        seed: 230_102,
    };
    let dir = workdir("founders_identity_repeats_selfing");
    let config = with_selfing(
        &with_microsatellites(
            &founders_config(&case, ""),
            1e-4,
            &format!("write_tracts = true\n{PLANTED}"),
        ),
        0.6,
    );
    let generated = generate_with(CONSTANT_MODEL, &config, &dir);
    let scenario: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&generated.scenario).unwrap()).unwrap();
    let selfed = selfed_copies_of(&case, &scenario);
    let names = case.sequence_ids();
    let judged = judge_repeats(&generated, case.ploidy, 1e-4, 200, Some((&names, &selfed)));
    eprintln!("{judged:?}");
    assert!(judged.fixed > 500, "{judged:?}");
    assert!(judged.swapped > 50, "{judged:?}");
    assert!(judged.split > 10, "{judged:?}");
    assert!(judged.anchored > 0, "{judged:?}");
}

/// Una referencia FASTA de una secuencia `chr1` con `blocks` microsatélites
/// **interrumpidos**: dos tiradas del motivo separadas por una unidad con
/// una base cambiada (`(CA)×a TA (CA)×b`, `(GAT)×a GAA (GAT)×b`…), con
/// `b` casi siempre mayor que `a`, para que la tirada más larga sea la
/// segunda y no empiece en la primera base del tracto. Entre bloques, dos o
/// tres bases que no prolongan ninguna tirada.
fn interrupted_reference(blocks: usize) -> String {
    let motifs: [(&str, &str); 4] = [("CA", "TA"), ("GAT", "GAA"), ("TC", "TA"), ("AAG", "AGG")];
    let spacers = ["GT", "CG", "TG", "GC", "ACG", "TGC"];
    let mut sequence = String::from("ACGTTGCA");
    for i in 0..blocks {
        let (motif, broken) = motifs[i % motifs.len()];
        let first = 3 + i % 3;
        let second = first + 1 + i % 4;
        let (first, second) = if i % 7 == 6 {
            (second, first)
        } else {
            (first, second)
        };
        sequence.push_str(spacers[i % spacers.len()]);
        sequence.push_str(&motif.repeat(first));
        sequence.push_str(broken);
        sequence.push_str(&motif.repeat(second));
    }
    sequence.push_str("GATTACAGGCT");
    let lines: Vec<&str> = sequence
        .as_bytes()
        .chunks(60)
        .map(|chunk| std::str::from_utf8(chunk).unwrap())
        .collect();
    format!(">chr1\n{}\n", lines.join("\n"))
}

/// **Tractos interrumpidos** (V2-SSR-02, V2-SSR-04, entrega 23, revisión):
/// una referencia de 80 microsatélites con una interrupción cada uno
/// ([`interrupted_reference`]), diploide, 10 individuos, una diversidad
/// alta (`microsatellite_rate = 2e-3`, `max_units = 22`) y sesgo 0,4. El
/// juez ([`judge_repeats`]) exige, en cada tracto, que el antepasado sea la
/// tirada pura más larga (no el tracto entero), que la tasa sea por
/// repetición del tracto entero (con fracción: no la del antepasado) y que
/// el alelo de cada copia sea, base a base, el tracto con las unidades
/// ganadas o perdidas al principio de esa tirada. Muere si gps gana o pierde
/// las unidades al principio del tracto en vez de al de la tirada, o si la
/// tasa se cuenta con las repeticiones del antepasado.
#[test]
fn interrupted_tracts_change_their_longest_pure_run() {
    use common::founders::generate_with_files;
    let dir = workdir("founders_identity_interrupted");
    let reference = interrupted_reference(80);
    let config = "seed = \"5eed00000000000000000000000000000000000000000000000000000000f0ab\"\n\
         [reference]\nfasta = \"ref.fa\"\n\
         [[populations]]\nid = \"P\"\nsize = 10\n\
         [founders]\nmodel = \"model.yaml\"\nrecombination_rate = 1e-6\nsnp_rate = 1e-6\n\
         microsatellite_rate = 2e-3\n\
         [founders.parameters]\nN = 1000\n\
         [output]\ntrees = true\n\
         [microsatellites]\nmax_units = 22\nexpansion_bias = 0.4\nwrite_tracts = true\n";
    let generated = generate_with_files(CONSTANT_MODEL, config, &[("ref.fa", &reference)], &dir);
    let judged = judge_repeats(&generated, 2, 2e-3, 22, None);
    eprintln!("{judged:?}");
    // De los 80 bloques, la detección da 67 tractos (60 interrumpidos);
    // todos varían a esta diversidad.
    assert!(judged.tracts >= 60, "{judged:?}");
    assert!(judged.interrupted >= 50, "{judged:?}");
    assert!(judged.interrupted_varying >= 50, "{judged:?}");
    // Con `max_units = 22` y esta diversidad, las mutaciones silenciosas
    // de los bordes abundan: el recuento `mutations` debe dejarlas fuera.
    assert!(judged.silent > 100, "{judged:?}");
}
