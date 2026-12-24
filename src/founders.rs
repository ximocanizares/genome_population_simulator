//! **Los fundadores generados con msprime** (versión 2, entrega 19): de
//! `[founders]` a loci fijados de la matriz.
//!
//! 1. La petición al ayudante ([`crate::helper`]): el modelo demes ya
//!    rellenado, la ploidía, el deme muestreado y sus individuos, las tasas y,
//!    por secuencia de la referencia, su longitud y sus semillas de msprime
//!    (V2-AYU-04, V2-LOT-02); con `[output] trees`, la ruta de su `.trees`
//!    (V2-SAL-02).
//! 2. El ayudante se lanza en un directorio de trabajo propio, dentro del
//!    temporal del escenario, que se borra al acabar (V2-AYU-03); lo que
//!    escribe en `stderr` se reenvía al de gps (V2-AYU-05).
//! 3. Su binario se lee **secuencia a secuencia** (V2-ESC-04). En cada sitio,
//!    por este orden, se descarta entero (V2-MUT-03), y se cuenta por el
//!    primer motivo que cumpla: más de tres alelos derivados; una base de
//!    referencia que no es A, C, G ni T; o una base compartida con algo
//!    suministrado (V2-MUT-05: lo suministrado manda y se queda tal cual). Los
//!    demás reciben sus bases (V2-MUT-02): la de referencia es la ancestral, y
//!    cada alelo derivado, en el orden de msprime, una base distinta de la de
//!    referencia y de las ya puestas en el sitio, sorteada con el perfil de
//!    sustituciones de `[snvs]` condicionado a esas exclusiones. El sorteo usa
//!    un flujo propio por secuencia ([`BASES_SCOPE`]) y se hace **antes** de
//!    mirar lo suministrado, de modo que añadir un sitio suministrado no
//!    cambia las bases de los demás sitios de los fundadores.
//! 4. Cada alelo derivado entra, con sus copias portadoras, en un
//!    [`FixedBuilder`], el mismo camino que los genotipos faseados de la
//!    forma 2 (V2-MUT-06): la verdad, el VCF y los haplotipos salen con las
//!    reglas de la versión 1. Su origen se nombra por la secuencia y la
//!    posición, no por un fichero y una línea.
//!
//! Nada de lo generado hace abortar (V2-MUT-06): con alelos de un solo
//! nucleótido, a lo sumo tres por sitio y una sola base por sitio, la reunión
//! de loci no puede rechazar nada (cada copia lleva un alelo por sitio y los
//! sitios no se solapan entre sí).

use std::fs;
use std::io::Write;
use std::path::Path;

use serde_json::{Value, json};

use crate::config::{Founders, Scenario};
use crate::helper::{
    DemeSample, FounderSite, FoundersReader, HelperRequest, Interpreter, SequenceRequest,
    SiteGenotypes, msprime_seeds, run_helper,
};
use crate::matrix::{Matrix, Site, SubstitutionProfile, substitution_weights};
use crate::reference::Reference;
use crate::rng::{RootSeed, WordSource, categorical};
use crate::supplied::{FixedAllele, FixedBuilder, Origin};

/// El directorio de la salida con la genealogía de cada secuencia
/// (V2-SAL-02).
pub const TREES_DIR: &str = "trees";
/// El directorio de trabajo del ayudante, dentro del temporal del escenario;
/// se borra al terminar.
const WORK_DIR: &str = ".founders";
/// Ámbito del sorteo de las bases de los alelos derivados (V2-LOT-02), con
/// el identificador de la secuencia como componente.
pub const BASES_SCOPE: &str = "founders_bases";
/// Cómo se nombra la fuente de los fundadores en los mensajes.
pub const SOURCE: &str = "los fundadores";
/// Más alelos derivados que bases distintas de la de referencia.
const MAX_DERIVED: u32 = 3;

/// Los sitios de msprime descartados, por motivo (V2-MUT-03).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Discarded {
    /// Más de tres alelos derivados.
    pub more_than_three_alleles: u64,
    /// La base de referencia no es A, C, G ni T.
    pub reference_not_acgt: u64,
    /// Comparte al menos una base con algo suministrado (V2-MUT-05).
    pub supplied: u64,
}

impl Discarded {
    fn add(&mut self, other: Self) {
        self.more_than_three_alleles += other.more_than_three_alleles;
        self.reference_not_acgt += other.reference_not_acgt;
        self.supplied += other.supplied;
    }

    fn json(self) -> Value {
        json!({
            "more_than_three_alleles": self.more_than_three_alleles,
            "reference_not_acgt": self.reference_not_acgt,
            "supplied": self.supplied,
        })
    }
}

/// Lo que dejan los fundadores: sus loci fijados, la retención del escritor
/// de la verdad por secuencia (ninguna con alelos de un nucleótido) y el
/// bloque `founders` de `scenario.json` (V2-SAL-01).
pub struct LoadedFounders {
    pub matrix: Matrix,
    pub held: Vec<Option<usize>>,
    pub report: Value,
}

/// Genera los fundadores de `scenario` (que lleva `[founders]`) y los
/// convierte en loci fijados. `supplied` es la matriz de lo suministrado, que
/// manda; `dir`, el directorio temporal del escenario.
pub fn load(
    scenario: &Scenario,
    founders: &Founders,
    reference: &Reference,
    supplied: &Matrix,
    seed: RootSeed,
    dir: &Path,
) -> Result<LoadedFounders, String> {
    let individuals: Vec<String> = scenario
        .individuals()
        .into_iter()
        .map(|(id, _)| id)
        .collect();
    let ploidy = usize::from(scenario.ploidy);
    // La configuración solo deja una población con `[founders]` (V2-FUN-03).
    let deme = &scenario.populations[0].id;
    let trees = scenario.trees.then(|| dir.join(TREES_DIR));
    if let Some(trees) = &trees {
        fs::create_dir(trees).map_err(|e| format!("no se puede crear {}: {e}", trees.display()))?;
    }
    let request = HelperRequest {
        model: founders.model.clone(),
        ploidy: scenario.ploidy,
        samples: vec![DemeSample {
            deme: deme.clone(),
            individuals: individuals.len() as u64,
        }],
        mutation_rate: founders.snp_rate,
        recombination_rate: founders.recombination_rate,
        sequences: reference
            .sequences
            .iter()
            .map(|sequence| SequenceRequest {
                id: sequence.id.clone(),
                length: sequence.bases.len() as u64,
                seeds: msprime_seeds(seed, &sequence.id),
                trees: trees
                    .as_ref()
                    .map(|trees| trees.join(format!("{}.trees", sequence.id))),
            })
            .collect(),
    };
    let (interpreter, runner) = match &founders.python {
        Some(python) => (Interpreter::Python(python.clone()), "python"),
        None => (Interpreter::uv()?, "uv"),
    };
    let work = dir.join(WORK_DIR);
    fs::create_dir(&work).map_err(|e| format!("no se puede crear {}: {e}", work.display()))?;
    let run = run_helper(&request, &interpreter, &work)?;
    if !run.stderr.is_empty() {
        // Los avisos del ayudante (versiones distintas, avisos de msprime o
        // demes), tal cual. Sin pánico si `stderr` está cerrado.
        let _ = std::io::stderr().write_all(run.stderr.as_bytes());
    }
    let profile = scenario
        .snvs
        .generated
        .as_ref()
        .map_or(SubstitutionProfile::Uniform, |generated| {
            generated.substitution
        });
    let sources = [SOURCE.to_owned()];
    let mut builder =
        FixedBuilder::new(reference, &individuals, ploidy, &sources, &[], true, false);
    let occupied = Occupied::new(supplied, reference.sequences.len());
    let mut reader = FoundersReader::open(&run.output, &request)?;
    let versions = reader.versions().clone();
    let mut sequences = Vec::with_capacity(reference.sequences.len());
    let mut total = Discarded::default();
    let (mut msprime_sites, mut uncarried, mut kept_sites) = (0_u64, 0_u64, 0_u64);
    while let Some(sequence) = reader.next_sequence()? {
        let seq = sequence.index;
        let bases = &reference.sequences[seq].bases;
        let id = &reference.sequences[seq].id;
        let mut rng = seed.stream(BASES_SCOPE, &[id]);
        let mut discarded = Discarded::default();
        let mut kept = 0_u64;
        for site in &sequence.sites {
            let pos = usize::try_from(site.position - 1).expect("checked against the length");
            let reference_base = bases[pos];
            if site.derived > MAX_DERIVED {
                discarded.more_than_three_alleles += 1;
                continue;
            }
            if !matches!(reference_base, b'A' | b'C' | b'G' | b'T') {
                discarded.reference_not_acgt += 1;
                continue;
            }
            let alternates = derived_bases(&mut rng, profile, reference_base, site.derived);
            if occupied.touches(seq, pos) {
                discarded.supplied += 1;
                continue;
            }
            kept += 1;
            for (index, carriers) in carriers(site, request.copies() as usize)
                .into_iter()
                .enumerate()
            {
                builder.push(FixedAllele {
                    site: Site {
                        seq,
                        pos,
                        reference: vec![reference_base],
                        alternate: vec![alternates[index]],
                        frequencies: Vec::new(),
                    },
                    carriers,
                    origin: Origin { source: 0, line: 0 },
                });
            }
        }
        msprime_sites += sequence.msprime_sites;
        uncarried += sequence.uncarried_alleles;
        kept_sites += kept;
        total.add(discarded);
        let seeds = request.sequences[seq].seeds;
        sequences.push(json!({
            "id": id,
            "ancestry_seed": seeds.ancestry,
            "mutation_seed": seeds.mutations,
            "msprime_sites": sequence.msprime_sites,
            "uncarried_alleles": sequence.uncarried_alleles,
            "discarded_sites": discarded.json(),
            "sites": kept,
        }));
    }
    let loaded = builder.finish()?;
    fs::remove_dir_all(&work).map_err(|e| format!("no se puede borrar {}: {e}", work.display()))?;
    let report = json!({
        "model": {
            "file": founders
                .model_path
                .file_name()
                .map_or_else(|| founders.model_path.display().to_string(), |name| name.to_string_lossy().into_owned()),
            "blake3": blake3::hash(founders.model_template.as_bytes()).to_hex().as_str(),
            "filled": founders.model,
            "parameters": founders.parameters,
        },
        "sizes": "effective",
        "snp_rate": founders.snp_rate,
        "recombination_rate": founders.recombination_rate,
        "helper": {
            "runner": runner,
            "versions": {
                "python": versions.python,
                "msprime": versions.msprime,
                "tskit": versions.tskit,
                "demes": versions.demes,
                "numpy": versions.numpy,
            },
        },
        "trees": scenario.trees,
        "sequences": sequences,
        "counts": {
            "msprime_sites": msprime_sites,
            "uncarried_alleles": uncarried,
            "discarded_sites": total.json(),
            "sites": kept_sites,
            "loci": loaded.report.loci,
        },
    });
    Ok(LoadedFounders {
        matrix: loaded.matrix,
        held: loaded.held,
        report,
    })
}

/// Las bases de los `derived` alelos derivados de un sitio sobre
/// `reference_base` (A, C, G o T), en el orden de msprime (V2-MUT-02): cada
/// una distinta de la de referencia y de las anteriores, con el perfil
/// `profile` condicionado a esas exclusiones. El último alelo de un sitio
/// con tres no gasta azar: solo queda una base.
#[must_use]
pub fn derived_bases(
    rng: &mut impl WordSource,
    profile: SubstitutionProfile,
    reference_base: u8,
    derived: u32,
) -> Vec<u8> {
    let alternatives: Vec<u8> = b"ACGT"
        .iter()
        .copied()
        .filter(|base| *base != reference_base)
        .collect();
    let mut weights = substitution_weights(profile, reference_base, &alternatives);
    let mut drawn = Vec::with_capacity(derived as usize);
    for _ in 0..derived {
        let index = categorical(rng, &weights);
        drawn.push(alternatives[index]);
        weights[index] = 0.0;
    }
    drawn
}

/// Las copias portadoras de cada alelo derivado de un sitio (de 1 a
/// `derived`), en orden de copia.
fn carriers(site: &FounderSite, copies: usize) -> Vec<Vec<u32>> {
    let mut carriers = vec![Vec::new(); site.derived as usize];
    match &site.genotypes {
        SiteGenotypes::Bits(bits) => {
            for (byte_index, byte) in bits.iter().enumerate() {
                let mut byte = *byte;
                while byte != 0 {
                    let bit = byte.trailing_zeros() as usize;
                    carriers[0].push((byte_index * 8 + bit) as u32);
                    byte &= byte - 1;
                }
            }
        }
        _ => {
            for copy in 0..copies {
                let allele = site.allele(copy) as usize;
                if allele > 0 {
                    carriers[allele - 1].push(copy as u32);
                }
            }
        }
    }
    carriers
}

/// Los tramos de lo suministrado por secuencia, ordenados y disjuntos (los
/// junta [`Matrix::merge`], que rechaza los que comparten bases).
struct Occupied(Vec<Vec<(usize, usize)>>);

impl Occupied {
    fn new(supplied: &Matrix, sequences: usize) -> Self {
        let mut spans = vec![Vec::new(); sequences];
        for (seq, start, end) in supplied.spans() {
            spans[seq].push((start, end));
        }
        for list in &mut spans {
            list.sort_unstable();
        }
        Self(spans)
    }

    /// Si la base `pos` (base 0) de la secuencia `seq` es de algo
    /// suministrado.
    fn touches(&self, seq: usize, pos: usize) -> bool {
        let spans = &self.0[seq];
        let first = spans.partition_point(|(_, end)| *end <= pos);
        spans.get(first).is_some_and(|(start, _)| *start <= pos)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::{Draw, Locus};

    fn root() -> RootSeed {
        RootSeed::parse("5eed00000000000000000000000000000000000000000000000000000000f001").unwrap()
    }

    /// Las bases derivadas son distintas entre sí y de la de referencia, en
    /// todos los casos de uno a tres alelos y cada base de referencia; con
    /// tres, son las tres que quedan.
    #[test]
    fn derived_bases_exclude_the_reference_and_each_other() {
        let mut rng = root().stream(BASES_SCOPE, &["chr1"]);
        for profile in [
            SubstitutionProfile::Uniform,
            SubstitutionProfile::HumanHarris2017,
        ] {
            for reference_base in *b"ACGT" {
                for derived in 1..=3 {
                    for _ in 0..200 {
                        let bases = derived_bases(&mut rng, profile, reference_base, derived);
                        assert_eq!(bases.len(), derived as usize);
                        let mut distinct = bases.clone();
                        distinct.sort_unstable();
                        distinct.dedup();
                        assert_eq!(distinct.len(), bases.len(), "{bases:?}");
                        assert!(!bases.contains(&reference_base), "{bases:?}");
                        assert!(bases.iter().all(|b| b"ACGT".contains(b)));
                    }
                }
            }
        }
    }

    /// El primer alelo sigue el perfil de sustituciones (V2-MUT-02): con el
    /// humano, C>T pesa 0,200 frente a 0,045 de C>A y 0,043 de C>G (un 69 %
    /// de las C, 0,6929), y el segundo, condicionado a no repetir la primera, sale
    /// casi siempre A o G cuando la primera es T. Con el perfil uniforme, la
    /// primera es T en un tercio de las veces. Falla si el perfil no se usa
    /// o si el condicionamiento se hace mal.
    #[test]
    fn derived_bases_follow_the_substitution_profile() {
        let mut rng = root().stream(BASES_SCOPE, &["chr1"]);
        let draws = 20_000;
        let share = |profile, rng: &mut _| {
            let mut transitions = 0;
            for _ in 0..draws {
                if derived_bases(rng, profile, b'C', 1)[0] == b'T' {
                    transitions += 1;
                }
            }
            f64::from(transitions) / f64::from(draws)
        };
        let human = share(SubstitutionProfile::HumanHarris2017, &mut rng);
        let uniform = share(SubstitutionProfile::Uniform, &mut rng);
        assert!((human - 0.6929).abs() < 0.02, "{human}");
        assert!((uniform - 1.0 / 3.0).abs() < 0.02, "{uniform}");
        // El segundo alelo con el humano: tras una T, A (0,045) frente a G
        // (0,043), casi a la par; nunca T ni C.
        let mut second_a = 0;
        let mut seconds = 0;
        for _ in 0..draws {
            let bases = derived_bases(&mut rng, SubstitutionProfile::HumanHarris2017, b'C', 2);
            if bases[0] == b'T' {
                seconds += 1;
                assert!(matches!(bases[1], b'A' | b'G'), "{bases:?}");
                second_a += usize::from(bases[1] == b'A');
            }
        }
        let share_a = second_a as f64 / f64::from(seconds);
        assert!((share_a - 0.5116).abs() < 0.03, "{share_a}");
    }

    /// Las copias portadoras de cada alelo, en las tres codificaciones del
    /// binario: con bits, del menos significativo al más, y por byte.
    #[test]
    fn carriers_read_every_encoding() {
        let bits = FounderSite {
            position: 1,
            derived: 1,
            genotypes: SiteGenotypes::Bits(vec![0b1000_0101, 0b0000_0010]),
        };
        assert_eq!(carriers(&bits, 10), vec![vec![0, 2, 7, 9]]);
        let bytes = FounderSite {
            position: 1,
            derived: 3,
            genotypes: SiteGenotypes::Bytes(vec![0, 3, 1, 0, 2, 1]),
        };
        assert_eq!(carriers(&bytes, 6), vec![vec![2, 5], vec![4], vec![1]]);
        let wide = FounderSite {
            position: 1,
            derived: 2,
            genotypes: SiteGenotypes::Wide(vec![2, 0, 1]),
        };
        assert_eq!(carriers(&wide, 3), vec![vec![2], vec![0]]);
    }

    /// Lo suministrado ocupa su `REF` entero (V2-MUT-05): las bases de
    /// dentro, sí; las de al lado, no; y cada secuencia por su cuenta.
    #[test]
    fn occupied_spans_are_the_supplied_reference_bases() {
        let site = |seq, pos, reference: &[u8]| Site {
            seq,
            pos,
            reference: reference.to_vec(),
            alternate: reference[..1].to_vec(),
            frequencies: Vec::new(),
        };
        let supplied = Matrix {
            sites: vec![site(0, 10, b"ACG"), site(0, 20, b"A"), site(1, 5, b"AC")],
            loci: (0..3)
                .map(|i| Locus {
                    first: i,
                    last: i + 1,
                    draw: Draw::Fixed(vec![0].into()),
                })
                .collect(),
            dropped_all_zero: 0,
        };
        let occupied = Occupied::new(&supplied, 3);
        let touched: Vec<(usize, usize)> = (0..3)
            .flat_map(|seq| (0..30).map(move |pos| (seq, pos)))
            .filter(|(seq, pos)| occupied.touches(*seq, *pos))
            .collect();
        assert_eq!(
            touched,
            [(0, 10), (0, 11), (0, 12), (0, 20), (1, 5), (1, 6)]
        );
    }
}
