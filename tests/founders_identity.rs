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
//! Los fundadores los genera `gps run` con `[founders]` y `[output] trees =
//! true` (`generate_founders` y `generate_with`, en
//! `tests/common/founders.rs`).

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use common::founders::{
    FoundersCase, Generated, generate_founders, generate_with, populations_config, python,
    read_truth,
};
use common::{read_gz, workdir};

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
