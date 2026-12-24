//! **Variantes pequeñas privadas** (F1-PRIV-01 y F1-PRIV-02, entrega 7): SNP
//! e *indels* de 1 a 49 pb sin frecuencia poblacional, con uno o varios
//! portadores.
//!
//! **Recuento y posición.** Cada copia de cada individuo sortea un número de
//! SNP y otro de *indels* de Poisson (media por copia o densidad por Mb de
//! la copia) y coloca cada uno en una posición uniforme de toda la
//! referencia. Un SNP no cae en una N; un *indel* tiene la forma de los de
//! la matriz (fracción de inserciones, ley de longitud y perfil de
//! sustituciones de `[snvs]`, normalizado por construcción: la última base
//! de una secuencia y una N nunca son ancla, una deleción no borra una N).
//!
//! **Dónde no caen.** Nunca sobre las bases (con su ancla) de un locus de la
//! matriz, generado o suministrado; nunca dentro de un microsatélite, en su
//! base de anclaje ni en la siguiente, y una deleción no las alcanza. Dos
//! privadas de una misma copia no comparten bases. Lo que no cumple se
//! vuelve a sortear, hasta [`MAX_ATTEMPTS`] veces, y después se cuenta como
//! no colocado. De copias distintas sí pueden compartir bases: forman un
//! locus de portadores, que sale en un registro multialélico
//! ([`crate::supplied::build_owned`]).
//!
//! **Portadores extra.** Cada privada la llevan además entre 0 y
//! `max_extra_carriers` individuos (uniforme), elegidos al azar en la población
//! del de origen sin repetir y sin él, cada uno en una copia al azar
//! (heterocigoto). Si choca con una privada que el portador ya lleva en esa
//! copia, se prueban sus otras copias en orden y, si en ninguna cabe, ese
//! portador se quita y se cuenta. Si la población tiene menos candidatos que
//! los sorteados, la llevan todos.
//!
//! **Azar.** Las privadas de origen de una copia salen de sus flujos
//! (ámbitos `private` y `private_content`, con individuo y copia): añadir un
//! individuo no cambia las de los demás. Los portadores extra salen de otro
//! flujo por copia de origen (`private_carriers`), que con `max_extra_carriers
//! = 0` no se gasta: activarlos no mueve ninguna privada de origen. Ninguno
//! toca el flujo de los genotipos compartidos: el locus de portadores no se
//! sortea ([`crate::matrix::Draw::Owned`]).
//!
//! **Memoria.** Cada privada guarda su sitio y sus portadores; nada por cada
//! copia del escenario (F1-RAP-01).

use std::collections::BTreeSet;

use rayon::prelude::*;

use crate::matrix::{
    self, IndelParameters, Matrix, Site, SubstitutionProfile, truncated_geometric_weights,
};
use crate::microsatellite::Microsatellite;
use crate::reference::Reference;
use crate::rng::{RootSeed, WordSource, categorical, poisson, uniform_below};
use crate::structural::locus_spans;
use crate::supplied::{FixedAllele, Origin, build_owned};

/// Intentos de colocar una privada antes de contarla como no colocada (los
/// mismos que un estructural).
pub const MAX_ATTEMPTS: usize = 10;

/// Las limitaciones de las variantes privadas (F1-PRIV-02), que
/// `scenario.json` publica con los parámetros.
pub const LIMITATIONS: [&str; 2] = [
    "a private variant never falls on the bases of a matrix locus, inside a microsatellite, on \
     its anchor base or on the base after it",
    "a private variant inside a run of homozygosity is not copied to the other copy: it is a \
     mutation after the common ancestor",
];

/// Cuántas privadas de una clase por copia.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Amount {
    /// Media de Poisson por copia.
    Mean(f64),
    /// Densidad por Mb de la copia (la longitud total de la referencia).
    PerMb(f64),
}

impl Amount {
    fn lambda(self, genome: usize) -> f64 {
        match self {
            Self::Mean(mean) => mean,
            Self::PerMb(density) => density * genome as f64 / 1e6,
        }
    }
}

/// `[private]`, con la forma de los *indels* y el perfil de sustituciones
/// tomados de `[snvs]` (o los de por omisión).
#[derive(Clone, Debug, PartialEq)]
pub struct PrivateConfig {
    pub snps: Amount,
    pub indels: Amount,
    /// Máximo de portadores extra por privada.
    pub max_extra_carriers: u32,
    pub insertion_fraction: f64,
    pub length_geometric_p: f64,
    pub max_indel_length: usize,
    pub substitution: SubstitutionProfile,
}

/// Lo que se colocó, para `scenario.json`. Los vectores van por copia del
/// escenario (individuo a individuo, copia a copia).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PrivateReport {
    pub snps: u64,
    pub insertions: u64,
    pub deletions: u64,
    /// Privadas de origen colocadas, por copia.
    pub placed: Vec<u64>,
    /// Privadas que no se pudieron colocar, por copia de origen.
    pub not_placed: Vec<u64>,
    /// Privadas que lleva cada copia como portadora extra.
    pub extra_carried: Vec<u64>,
    /// Portadores extra quitados porque chocaban en todas sus copias.
    pub extra_carriers_removed: u64,
    /// Loci de portadores, y copias cuyos cambios en uno se anularon (no
    /// debería ocurrir: dos privadas de una copia no comparten bases).
    pub loci: u64,
    pub net_null_copies: u64,
}

/// La huella de una privada: su `REF` con ancla, `(secuencia, inicio,
/// fin)`.
fn footprint(site: &Site) -> (usize, usize, usize) {
    (site.seq, site.pos, site.end())
}

/// Tramos `(secuencia, inicio, fin)` ordenados y sin solaparse, con
/// búsquedas de intersección.
struct Spans(Vec<(usize, usize, usize)>);

impl Spans {
    fn merged(mut spans: Vec<(usize, usize, usize)>) -> Self {
        spans.sort_unstable();
        let mut merged: Vec<(usize, usize, usize)> = Vec::with_capacity(spans.len());
        for (seq, start, end) in spans {
            match merged.last_mut() {
                Some(last) if last.0 == seq && start < last.2 => last.2 = last.2.max(end),
                _ => merged.push((seq, start, end)),
            }
        }
        Self(merged)
    }

    /// Si `[start, end)` de `seq` comparte alguna base con un tramo.
    fn touches(&self, seq: usize, start: usize, end: usize) -> bool {
        let first = self.0.partition_point(|s| (s.0, s.2) <= (seq, start));
        self.0.get(first).is_some_and(|s| s.0 == seq && s.1 < end)
    }

    /// Dónde empieza el primer tramo de `seq` que empieza después de `pos`,
    /// o `usize::MAX`.
    fn next_start(&self, seq: usize, pos: usize) -> usize {
        let next = self.0.partition_point(|s| (s.0, s.1) <= (seq, pos));
        self.0
            .get(next)
            .filter(|s| s.0 == seq)
            .map_or(usize::MAX, |s| s.1)
    }

    /// Añade un tramo que no comparte bases con ninguno.
    fn insert(&mut self, span: (usize, usize, usize)) {
        let at = self.0.partition_point(|s| *s < span);
        self.0.insert(at, span);
    }
}

/// Lo que no puede pisar una privada: los loci de la matriz con su ancla,
/// desde donde los empieza la verdad (lo suministrado sin normalizar se
/// escribe desplazado a la izquierda, [`locus_spans`]), y cada microsatélite
/// con su base de anclaje y la siguiente.
fn forbidden(matrix: &Matrix, repeats: &[Microsatellite], reference: &Reference) -> Spans {
    let mut spans = locus_spans(matrix, reference);
    spans.extend(
        repeats
            .iter()
            .map(|r| (r.tract.seq, r.record_start(), r.tract.end + 1)),
    );
    Spans::merged(spans)
}

/// La posición `index` de la referencia vista como una sola tira.
fn locate(starts: &[usize], index: usize) -> (usize, usize) {
    let seq = starts.partition_point(|start| *start <= index) - 1;
    (seq, index - starts[seq])
}

fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// Lo de una copia de origen: sus privadas colocadas y cuántas no cupieron.
struct CopyPrivates {
    placed: Vec<Site>,
    not_placed: u64,
}

/// Coloca las privadas de origen de una copia.
#[allow(clippy::too_many_arguments)]
fn place_copy(
    config: &PrivateConfig,
    reference: &Reference,
    starts: &[usize],
    genome: usize,
    forbidden: &Spans,
    geometric: &[f64],
    seed: RootSeed,
    id: &str,
    copy: usize,
) -> Result<CopyPrivates, String> {
    let copy_text = (copy + 1).to_string();
    let mut rng = seed.stream("private", &[id, &copy_text]);
    let mut content = seed.stream("private_content", &[id, &copy_text]);
    let snps = poisson(&mut rng, config.snps.lambda(genome))?;
    let indels = poisson(&mut rng, config.indels.lambda(genome))?;
    let parameters = IndelParameters {
        count: matrix::Count::Exact(0),
        insertion_fraction: config.insertion_fraction,
        length_geometric_p: config.length_geometric_p,
        max_length: config.max_indel_length,
    };
    let mut own = Spans(Vec::new());
    let mut placed = Vec::new();
    let mut not_placed = 0;
    for index in 0..snps + indels {
        let is_snp = index < snps;
        let mut site = None;
        for _ in 0..MAX_ATTEMPTS {
            let (seq, pos) = locate(starts, uniform_below(&mut rng, genome as u64) as usize);
            let bases = &reference.sequences[seq].bases;
            let base = bases[pos];
            if !is_acgt(base) || forbidden.touches(seq, pos, pos + 1) {
                continue;
            }
            let candidate = if is_snp {
                let alternatives: Vec<u8> =
                    b"ACGT".iter().copied().filter(|b| *b != base).collect();
                let weights =
                    matrix::substitution_weights(config.substitution, base, &alternatives);
                Site {
                    seq,
                    pos,
                    reference: vec![base],
                    alternate: vec![alternatives[categorical(&mut rng, &weights)]],
                    frequencies: Vec::new(),
                }
            } else {
                // La última base de una secuencia no es ancla (detrás no cabe
                // una inserción ni queda base tras una deleción).
                if pos + 1 >= bases.len() {
                    continue;
                }
                let (reference_allele, alternate) = matrix::indel_alleles(
                    bases,
                    pos,
                    forbidden.next_start(seq, pos),
                    &parameters,
                    geometric,
                    &mut rng,
                    &mut content,
                );
                Site {
                    seq,
                    pos,
                    reference: reference_allele,
                    alternate,
                    frequencies: Vec::new(),
                }
            };
            if own.touches(seq, candidate.pos, candidate.end()) {
                continue;
            }
            site = Some(candidate);
            break;
        }
        match site {
            Some(site) => {
                own.insert(footprint(&site));
                placed.push(site);
            }
            None => not_placed += 1,
        }
    }
    Ok(CopyPrivates { placed, not_placed })
}

/// **Los portadores extra de una privada** de huella `footprint`: entre 0
/// y `max` (uniforme) de los individuos `candidates` (columnas), sin
/// repetir (algoritmo de Floyd), cada uno en una copia al azar; si choca
/// con una privada que ya lleva en ella (`footprints`, las huellas de cada
/// copia del escenario), se prueban sus otras copias en orden y, si en
/// ninguna cabe, se quita y se cuenta. Devuelve las copias que la llevan.
fn extra_carriers(
    rng: &mut impl WordSource,
    max: u32,
    candidates: &[usize],
    ploidy: usize,
    footprint: (usize, usize, usize),
    footprints: &mut [Spans],
    report: &mut PrivateReport,
) -> Vec<u32> {
    let wanted = (uniform_below(rng, u64::from(max) + 1) as usize).min(candidates.len());
    let mut chosen = BTreeSet::new();
    for top in candidates.len() - wanted..candidates.len() {
        let pick = uniform_below(rng, top as u64 + 1) as usize;
        if !chosen.insert(pick) {
            chosen.insert(top);
        }
    }
    let mut carriers = Vec::with_capacity(chosen.len());
    for index in chosen {
        let carrier = candidates[index];
        let first = uniform_below(rng, ploidy as u64) as usize;
        let fits = (0..ploidy)
            .map(|offset| carrier * ploidy + (first + offset) % ploidy)
            .find(|copy| !footprints[*copy].touches(footprint.0, footprint.1, footprint.2));
        match fits {
            Some(copy) => {
                footprints[copy].insert(footprint);
                report.extra_carried[copy] += 1;
                carriers.push(copy as u32);
            }
            None => report.extra_carriers_removed += 1,
        }
    }
    carriers
}

/// **Coloca las privadas de todas las copias** y las reúne en loci de
/// portadores. `individuals` son los del escenario con el índice de su
/// población, en el orden de sus columnas; `matrix` y `repeats`, la matriz y
/// los microsatélites ya clasificados, que las privadas no pisan.
pub fn generate(
    config: &PrivateConfig,
    reference: &Reference,
    matrix: &Matrix,
    repeats: &[Microsatellite],
    individuals: &[(String, usize)],
    ploidy: usize,
    seed: RootSeed,
) -> Result<(Matrix, PrivateReport), String> {
    let forbidden = forbidden(matrix, repeats, reference);
    let mut starts = Vec::with_capacity(reference.sequences.len());
    let mut genome = 0;
    for sequence in &reference.sequences {
        starts.push(genome);
        genome += sequence.bases.len();
    }
    let geometric = truncated_geometric_weights(config.length_geometric_p, config.max_indel_length);
    let copies = individuals.len() * ploidy;
    let by_copy: Vec<CopyPrivates> = (0..copies)
        .into_par_iter()
        .map(|copy| {
            place_copy(
                config,
                reference,
                &starts,
                genome,
                &forbidden,
                &geometric,
                seed,
                &individuals[copy / ploidy].0,
                copy % ploidy,
            )
        })
        .collect::<Result<_, String>>()?;
    let mut report = PrivateReport {
        placed: by_copy.iter().map(|c| c.placed.len() as u64).collect(),
        not_placed: by_copy.iter().map(|c| c.not_placed).collect(),
        extra_carried: vec![0; copies],
        ..PrivateReport::default()
    };
    for site in by_copy.iter().flat_map(|c| &c.placed) {
        match (site.reference.len(), site.alternate.len()) {
            (1, 1) => report.snps += 1,
            (1, _) => report.insertions += 1,
            _ => report.deletions += 1,
        }
    }
    // Las huellas de cada copia: las de origen y las de portador extra.
    let mut footprints: Vec<Spans> = by_copy
        .iter()
        .map(|c| Spans(c.placed.iter().map(footprint).collect()))
        .collect();
    for spans in &mut footprints {
        spans.0.sort_unstable();
    }
    let mut members: Vec<Vec<usize>> = Vec::new();
    for (column, (_, population)) in individuals.iter().enumerate() {
        if members.len() <= *population {
            members.resize(*population + 1, Vec::new());
        }
        members[*population].push(column);
    }
    let mut alleles = Vec::with_capacity(by_copy.iter().map(|c| c.placed.len()).sum());
    for (origin, privates) in by_copy.into_iter().enumerate() {
        let column = origin / ploidy;
        let (id, population) = &individuals[column];
        let mut rng = (config.max_extra_carriers > 0).then(|| {
            seed.stream(
                "private_carriers",
                &[id, &(origin % ploidy + 1).to_string()],
            )
        });
        let candidates: Vec<usize> = match rng {
            None => Vec::new(),
            Some(_) => members[*population]
                .iter()
                .copied()
                .filter(|other| *other != column)
                .collect(),
        };
        for (line, site) in privates.placed.into_iter().enumerate() {
            let mut carriers = vec![origin as u32];
            if let Some(rng) = &mut rng {
                carriers.extend(extra_carriers(
                    rng,
                    config.max_extra_carriers,
                    &candidates,
                    ploidy,
                    footprint(&site),
                    &mut footprints,
                    &mut report,
                ));
                carriers.sort_unstable();
            }
            alleles.push(FixedAllele {
                site,
                carriers,
                origin: Origin { source: 0, line },
            });
        }
    }
    let names: Vec<String> = individuals.iter().map(|(id, _)| id.clone()).collect();
    let (owned, fixed_report) = build_owned(alleles, reference, &names, ploidy)?;
    report.loci = fixed_report.loci;
    report.net_null_copies = fixed_report.net_null_copies;
    Ok((owned, report))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detection::Tract;
    use crate::matrix::tests::{reference_of, site};
    use crate::matrix::{Draw, build, check_row};
    use crate::rng::tests::Scripted;

    fn config(snps: f64, indels: f64, extra_carriers: u32) -> PrivateConfig {
        PrivateConfig {
            snps: Amount::Mean(snps),
            indels: Amount::Mean(indels),
            max_extra_carriers: extra_carriers,
            insertion_fraction: matrix::DEFAULT_INSERTION_FRACTION,
            length_geometric_p: matrix::DEFAULT_LENGTH_GEOMETRIC_P,
            max_indel_length: matrix::MAX_INDEL_LENGTH,
            substitution: SubstitutionProfile::Uniform,
        }
    }

    fn individuals(count: usize) -> Vec<(String, usize)> {
        (0..count).map(|i| (format!("I{i}"), 0)).collect()
    }

    fn empty() -> Matrix {
        Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        }
    }

    fn repeat(start: usize, end: usize) -> Microsatellite {
        Microsatellite {
            tract: Tract {
                seq: 0,
                start,
                end,
                motif: b"A".to_vec(),
            },
            id: String::new(),
            alleles: Vec::new(),
            draw: Draw::Sampled(Vec::new()),
        }
    }

    /// Bases A/C/G/T pseudoaleatorias deterministas.
    fn bases(length: usize, mut state: u64) -> Vec<u8> {
        (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    /// Las privadas de origen de la copia `copy` (base 0) de `id`.
    fn placed(
        config: &PrivateConfig,
        reference: &Reference,
        forbidden: &Spans,
        seed: u8,
        copy: usize,
    ) -> CopyPrivates {
        let genome = reference.sequences.iter().map(|s| s.bases.len()).sum();
        let mut starts = Vec::new();
        let mut at = 0;
        for sequence in &reference.sequences {
            starts.push(at);
            at += sequence.bases.len();
        }
        let geometric =
            truncated_geometric_weights(config.length_geometric_p, config.max_indel_length);
        place_copy(
            config,
            reference,
            &starts,
            genome,
            forbidden,
            &geometric,
            RootSeed::from_bytes([seed; 32]),
            "I0",
            copy,
        )
        .unwrap()
    }

    /// **Caso límite 48c**: con sitios de la matriz cada 7 bases en el primer
    /// cuarto y en cada base del resto, microsatélites densos y muchas
    /// privadas, ninguna comparte una base
    /// con un locus de la matriz (con su ancla) ni cae en un tracto, en su
    /// base de anclaje o en la siguiente; las que no caben se cuentan. El
    /// juez recorre base a base cada tramo de los loci de portadores (la
    /// unión de las privadas que lo forman) frente a la lista prohibida
    /// escrita aparte. Muere si se olvida la matriz, los tractos, la base de
    /// anclaje o la siguiente, o si una deleción puede alcanzarlos.
    #[test]
    fn private_variants_never_touch_matrix_sites_or_microsatellites() {
        let reference = reference_of(&bases(3000, 5));
        let sites: Vec<Site> = (1..=750)
            .step_by(7)
            .chain(751..=3000)
            .map(|position| {
                let base = reference.sequences[0].bases[position - 1];
                let alternate = if base == b'A' { "C" } else { "A" };
                site(position, &(base as char).to_string(), alternate, 0.3)
            })
            .collect();
        let matrix = build(sites, &reference, false).unwrap();
        let repeats: Vec<Microsatellite> =
            (0..7).map(|i| repeat(50 + 97 * i, 60 + 97 * i)).collect();
        let mut forbidden_bases = vec![false; 3000];
        for (_, start, end) in matrix.spans() {
            forbidden_bases[start..end].fill(true);
        }
        for repeat in &repeats {
            forbidden_bases[repeat.tract.start - 1..repeat.tract.end + 1].fill(true);
        }
        let (owned, report) = generate(
            &config(30.0, 30.0, 0),
            &reference,
            &matrix,
            &repeats,
            &individuals(20),
            2,
            RootSeed::from_bytes([7; 32]),
        )
        .unwrap();
        let placed: u64 = report.placed.iter().sum();
        assert!(placed > 1000, "{placed}");
        assert!(
            report.deletions > 50 && report.insertions > 50,
            "{report:?}"
        );
        assert!(report.not_placed.iter().sum::<u64>() > 50, "{report:?}");
        for (_, start, end) in owned.spans() {
            assert!(
                !forbidden_bases[start..end].iter().any(|b| *b),
                "{start}..{end}"
            );
        }
    }

    /// **Lo prohibido empieza donde la verdad escribe el locus** (menores 2
    /// y 3 de la revisión de la entrega 7): un `TT>T` suministrado sin
    /// normalizar al final de una tira de T (forma 2) sale en la verdad
    /// anclado en la base anterior a la tira, y ninguna privada cae en ese
    /// tramo. Con la referencia de 60 pb casi llena de privadas, muere si lo
    /// prohibido se toma del `REF` tal como viene.
    #[test]
    fn private_variants_avoid_the_normalized_span_of_an_unnormalized_site() {
        let mut sequence = bases(60, 21);
        sequence[19] = b'G';
        sequence[20..30].fill(b'T');
        sequence[30] = b'C';
        let reference = reference_of(&sequence);
        let matrix = Matrix {
            sites: vec![site(29, "TT", "T", 0.0)],
            loci: vec![crate::matrix::Locus {
                first: 0,
                last: 1,
                draw: Draw::Fixed(vec![1, 0].into()),
            }],
            dropped_all_zero: 0,
        };
        let (owned, report) = generate(
            &config(40.0, 5.0, 0),
            &reference,
            &matrix,
            &[],
            &individuals(20),
            2,
            RootSeed::from_bytes([23; 32]),
        )
        .unwrap();
        assert!(report.placed.iter().sum::<u64>() > 400);
        for (_, start, end) in owned.spans() {
            assert!(end <= 19 || start >= 30, "{start}..{end}");
        }
    }

    /// **Casos límite 70 y 72**: dos privadas de una misma copia nunca
    /// comparten bases, y cada una pasa el juez de las filas suministradas
    /// (`check_row`: A/C/G/T, `REF` igual a la referencia, una base detrás
    /// de un *indel*, normalizada). Sobre una referencia de 20 pb con 100
    /// privadas pedidas, las que no caben se cuentan. Muere si una copia
    /// puede repetir bases, o si un *indel* se ancla en la última base o en
    /// una N, o borra una N.
    #[test]
    fn private_variants_of_one_copy_never_share_bases_and_are_normalized() {
        let mut sequence = bases(400, 9);
        for at in [37, 38, 39, 120, 250, 251, 399] {
            sequence[at] = b'N';
        }
        sequence[100..130].copy_from_slice(&[b'T'; 30]);
        let reference = reference_of(&sequence);
        for seed in 1..=8 {
            let copy = placed(
                &config(20.0, 40.0, 0),
                &reference,
                &Spans(Vec::new()),
                seed,
                0,
            );
            assert!(copy.placed.len() > 40);
            let mut footprints: Vec<(usize, usize)> =
                copy.placed.iter().map(|p| (p.pos, p.end())).collect();
            footprints.sort_unstable();
            for pair in footprints.windows(2) {
                assert!(pair[0].1 <= pair[1].0, "{pair:?}");
            }
            for p in &copy.placed {
                check_row(&sequence, "c", p.pos, &p.reference, &p.alternate).unwrap();
            }
        }
        let tiny = reference_of(&bases(20, 3));
        let copy = placed(&config(60.0, 40.0, 0), &tiny, &Spans(Vec::new()), 1, 0);
        assert!(
            copy.placed.len() <= 20 && copy.not_placed > 50,
            "{}",
            copy.not_placed
        );
    }

    /// **Caso límite 72**: la última base de una secuencia nunca es ancla
    /// (con `NNNNA`, ningún *indel* cabe y todos se cuentan; un SNP sí), y
    /// sin longitud de deleción posible el *indel* es una inserción (con
    /// cada A seguida de una N, todos lo son). Muere si se admite el ancla
    /// en la última base o si una deleción puede borrar una N.
    #[test]
    fn indels_respect_the_anchor_and_n_rules() {
        let last = reference_of(b"NNNNA");
        let copy = placed(&config(0.0, 5.0, 0), &last, &Spans(Vec::new()), 2, 0);
        assert!(copy.placed.is_empty());
        assert!(copy.not_placed > 0);
        let copy = placed(&config(3.0, 0.0, 0), &last, &Spans(Vec::new()), 2, 0);
        assert_eq!(copy.placed.len(), 1);
        let alternating = reference_of(&b"AN".repeat(200));
        let mut insertions = 0;
        for seed in 1..=5 {
            let copy = placed(
                &config(0.0, 20.0, 0),
                &alternating,
                &Spans(Vec::new()),
                seed,
                0,
            );
            for p in &copy.placed {
                assert_eq!(p.reference.len(), 1, "{p:?}");
                assert!(p.alternate.len() > 1);
                insertions += 1;
            }
        }
        assert!(insertions > 50, "{insertions}");
    }

    /// **Recuento realizado frente a la media pedida** (sección 6.2 del
    /// planteamiento): con `λ` por copia y `K` copias, el total es de Poisson
    /// de media `λK`; en una familia de semillas cae dentro de `4 √(λK)`, la
    /// fracción de inserciones dentro de cuatro desviaciones de la pedida, y
    /// los portadores extra (uniformes entre 0 y 4) dentro de cuatro
    /// desviaciones de dos por privada. La primera semilla se congela como
    /// regresión. Muere si el recuento no es por copia, si la densidad no es
    /// por Mb de la copia (con 50 por Mb en 100 kb sale lo mismo que con
    /// media 5) o si el sorteo de portadores extra está sesgado en cuántos,
    /// en quiénes (todos los individuos llevan alguno, ninguno más del triple
    /// de la media) o en qué copia.
    #[test]
    fn realized_counts_follow_the_requested_means() {
        let reference = reference_of(&bases(100_000, 11));
        let copies = 40.0 * 2.0;
        let mut frozen = None;
        for seed in 1..=6_u8 {
            let run = |config: &PrivateConfig| {
                generate(
                    config,
                    &reference,
                    &empty(),
                    &[],
                    &individuals(40),
                    2,
                    RootSeed::from_bytes([seed; 32]),
                )
                .unwrap()
            };
            let (owned, report) = run(&config(5.0, 2.0, 4));
            let snps = report.snps as f64;
            let indels = (report.insertions + report.deletions) as f64;
            assert!(
                (snps - 5.0 * copies).abs() < 4.0 * (5.0 * copies).sqrt(),
                "{snps}"
            );
            assert!(
                (indels - 2.0 * copies).abs() < 4.0 * (2.0 * copies).sqrt(),
                "{indels}"
            );
            let fraction = report.insertions as f64 / indels;
            let sd = (0.34 * 0.66 / indels).sqrt();
            assert!((fraction - 0.34).abs() < 4.0 * sd, "{fraction}");
            let placed: u64 = report.placed.iter().sum();
            let extra: u64 =
                report.extra_carried.iter().sum::<u64>() + report.extra_carriers_removed;
            let expected = 2.0 * placed as f64;
            assert!(
                (extra as f64 - expected).abs() < 4.0 * (2.0 * placed as f64).sqrt(),
                "{extra} de {expected}"
            );
            // Los portadores extra se reparten entre todos los individuos y
            // entre las dos copias.
            let carried = &report.extra_carried;
            let by_individual: Vec<u64> = carried.chunks(2).map(|c| c[0] + c[1]).collect();
            let mean = carried.iter().sum::<u64>() as f64 / 40.0;
            assert!(
                by_individual
                    .iter()
                    .all(|n| *n > 0 && (*n as f64) < 3.0 * mean),
                "{by_individual:?}"
            );
            let first: u64 = carried.iter().step_by(2).sum();
            let total: u64 = carried.iter().sum();
            assert!(
                (first as f64 - total as f64 / 2.0).abs() < 2.0 * (total as f64).sqrt(),
                "{first} de {total}"
            );
            let mut per_mb = config(0.0, 0.0, 4);
            per_mb.snps = Amount::PerMb(50.0);
            per_mb.indels = Amount::PerMb(20.0);
            let (same, _) = run(&per_mb);
            assert_eq!(same.sites, owned.sites);
            frozen.get_or_insert((report.snps, report.insertions, report.deletions, extra));
        }
        assert_eq!(frozen, Some((413, 56, 100, 1177)));
    }

    /// **Memoria (F1-RAP-01)**: un locus de portadores guarda solo sus
    /// portadores, nunca una fila por cada copia del escenario: la suma de
    /// las entradas de todos los loci es la de las privadas de origen más
    /// sus portadores extra. Muere si las privadas se guardan como lo
    /// suministrado (`Draw::Fixed`, el alelo de cada copia del escenario).
    #[test]
    fn a_locus_of_carriers_stores_only_its_carriers() {
        let reference = reference_of(&bases(50_000, 13));
        let (owned, report) = generate(
            &config(3.0, 1.0, 2),
            &reference,
            &empty(),
            &[],
            &individuals(300),
            2,
            RootSeed::from_bytes([17; 32]),
        )
        .unwrap();
        let mut entries = 0;
        for locus in &owned.loci {
            let Draw::Owned(carriers) = &locus.draw else {
                panic!("a private locus is a locus of carriers");
            };
            assert!(carriers.windows(2).all(|pair| pair[0].0 < pair[1].0));
            entries += carriers.len() as u64;
        }
        let expected = report.placed.iter().sum::<u64>() + report.extra_carried.iter().sum::<u64>();
        assert_eq!(entries, expected);
    }

    /// **Un portador extra que choca con una privada suya** prueba su otra
    /// copia y, si tampoco cabe, se quita y se cuenta (F1-PRIV-02). Con las
    /// palabras fijadas: se piden dos portadores de los dos candidatos; el
    /// primero empieza por su copia 1, ocupada, y cabe en la 2; el segundo
    /// tiene las dos ocupadas. Muere si no se prueba la otra copia, si se
    /// admite un choque o si el quitado no se cuenta.
    #[test]
    fn an_extra_carrier_that_clashes_tries_its_other_copy() {
        let footprint = (0, 10, 11);
        let mut footprints = vec![
            Spans(vec![(0, 10, 12)]),
            Spans(Vec::new()),
            Spans(vec![(0, 9, 11)]),
            Spans(vec![(0, 10, 11)]),
        ];
        let mut report = PrivateReport {
            extra_carried: vec![0; 4],
            ..PrivateReport::default()
        };
        // Palabras: cuántos (2, de 0..=2); Floyd (`top` 0 no gasta; `top` 1
        // elige el 0, ya escogido, y toma el 1); la primera copia que se
        // prueba de cada uno (la 1 del candidato 0, la 2 del candidato 1).
        let mut rng = Scripted::new(&[2, 0, 0, 1]);
        let carriers = extra_carriers(
            &mut rng,
            2,
            &[0, 1],
            2,
            footprint,
            &mut footprints,
            &mut report,
        );
        assert_eq!(carriers, [1]);
        assert_eq!(report.extra_carried, [0, 1, 0, 0]);
        assert_eq!(report.extra_carriers_removed, 1);
        assert!(footprints[1].touches(0, 10, 11));
    }
}
