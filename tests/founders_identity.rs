//! Juez de identidad de los fundadores (entrega 19, V2-VAL-01).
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
//! Los fundadores los genera `gps run` con `[founders]` y `[output] trees =
//! true` (`generate_founders`, en `tests/common/founders.rs`).

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use common::founders::{FoundersCase, Generated, generate_founders, python, read_truth};
use common::workdir;

/// Las copias portadoras de cada alelo derivado de un sitio.
type Partition = BTreeSet<Vec<u32>>;

/// Lo que el juez lee de una genealogía.
struct TreesSequence {
    name: String,
    individuals: usize,
    ploidy: u8,
    ancestry_seed: u64,
    mutation_seed: u64,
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

/// Lo que el juez exige, con los recuentos de lo que ha ejercitado:
/// (sitios comparados, sitios con más de un alelo derivado).
fn judge(case: &FoundersCase, generated: &Generated) -> (usize, usize, TreesSide) {
    let trees = trees_side(&generated.trees);
    assert_eq!(
        trees.sequences.len(),
        case.sequences,
        "una genealogía por secuencia"
    );
    for sequence in &trees.sequences {
        assert_eq!(sequence.individuals, case.individuals, "{}", sequence.name);
        assert_eq!(sequence.ploidy, case.ploidy, "{}", sequence.name);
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
    let (compared, _, _) = judge(&case, &generated);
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
    let (compared, multiallelic, trees) = judge(&case, &generated);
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
