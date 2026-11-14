//! Genotipos de cada individuo y aplicación de sus variantes.
//!
//! Cada individuo tiene su propio flujo de azar (ámbito `genotypes` con su
//! identificador) y recorre los loci compuestos en orden: en cada uno, cada
//! copia lleva la referencia o uno solo de los sitios del locus. Sin
//! endogamia, las copias se sortean independientes con las frecuencias de su
//! población (Hardy-Weinberg multinomial, con la fase al azar). Con un
//! coeficiente F en un diploide, con probabilidad F las dos copias son
//! idénticas por descendencia (un solo sorteo) y si no, independientes: da
//! `P(AA) = p² + F p (1 − p)` y `P(AB) = 2 (1 − F) p_A p_B`, las fórmulas de
//! DTC-028, sin enumerar genotipos.
//!
//! Como el flujo es por individuo, el resultado no depende del número de
//! hilos, y volver a sortear un individuo desde el principio da los mismos
//! alelos: así la verdad se escribe por loci y las lecturas por individuo sin
//! guardar la matriz entera de genotipos.
//!
//! Los microsatélites no usan este flujo: cada uno sortea con un flujo propio
//! del locus y del individuo ([`crate::microsatellite`]), con el mismo
//! sorteo de copias ([`draw_copies`]).
//!
//! Un locus **fijado** por lo suministrado con genotipos por copia (formas 2
//! y 3) no se sortea: el individuo copia sus alelos de la columna que le
//! toca, sin gastar azar, de modo que los loci sorteados no dependen de
//! cuántos fijados haya entre ellos. Tampoco se sortea un locus **de
//! portadores** (una variante privada, F1-PRIV-02): lo llevan sus copias y
//! las demás llevan la referencia.

use crate::matrix::{Categorical, Draw, Matrix, Site};
use crate::rng::{LocalRng, RootSeed, WordSource};

const TWO_POW_53: f64 = 9_007_199_254_740_992.0;

/// El sorteo de genotipos de un individuo, que avanza locus a locus.
#[derive(Debug)]
pub struct GenotypeSampler {
    rng: LocalRng,
    /// Posición del individuo entre todos (la de su columna del VCF).
    column: usize,
    population: usize,
    /// `F × 2^53`, o `None` sin endogamia.
    inbreeding_threshold: Option<f64>,
    ploidy: usize,
    next_locus: usize,
}

impl GenotypeSampler {
    #[must_use]
    pub fn new(
        seed: RootSeed,
        individual: &str,
        column: usize,
        population: usize,
        inbreeding: f64,
        ploidy: u8,
    ) -> Self {
        Self {
            rng: seed.stream("genotypes", &[individual]),
            column,
            population,
            inbreeding_threshold: inbreeding_threshold(inbreeding, ploidy),
            ploidy: usize::from(ploidy),
            next_locus: 0,
        }
    }

    /// Sortea los `count` loci siguientes y añade a `out` un byte por copia y
    /// locus (locus a locus): 0 es la referencia e `i` el sitio `i` del locus.
    pub fn sample_next(&mut self, matrix: &Matrix, count: usize, out: &mut Vec<u8>) {
        let end = self.next_locus + count;
        for locus in &matrix.loci[self.next_locus..end] {
            match &locus.draw {
                Draw::Sampled(alleles) => draw_copies(
                    &mut self.rng,
                    &alleles[self.population],
                    self.inbreeding_threshold,
                    self.ploidy,
                    out,
                ),
                Draw::Fixed(copies) => {
                    out.extend_from_slice(fixed_copies(copies, self.column, self.ploidy))
                }
                Draw::Owned(carriers) => owned_copies(carriers, self.column, self.ploidy, out),
            }
        }
        self.next_locus = end;
    }
}

/// El sorteo de las copias de un locus: con endogamia en un diploide, con
/// probabilidad F las dos copias son idénticas por descendencia (un solo
/// sorteo); si no, cada copia se sortea por separado.
pub(crate) fn draw_copies(
    rng: &mut impl WordSource,
    alleles: &Categorical,
    inbreeding_threshold: Option<f64>,
    ploidy: usize,
    out: &mut Vec<u8>,
) {
    match inbreeding_threshold {
        Some(threshold) if ((rng.next_word() >> 11) as f64) < threshold => {
            let allele = alleles.sample(rng);
            out.extend_from_slice(&[allele, allele]);
        }
        _ => {
            for _ in 0..ploidy {
                out.push(alleles.sample(rng));
            }
        }
    }
}

/// Los alelos fijados de las copias del individuo de la columna `column`.
#[must_use]
pub fn fixed_copies(copies: &[u8], column: usize, ploidy: usize) -> &[u8] {
    &copies[column * ploidy..(column + 1) * ploidy]
}

/// Añade a `out` los alelos de las copias del individuo de la columna
/// `column` en un locus de portadores ([`Draw::Owned`], `(copia, alelo)` en
/// orden de copia): el suyo las que lo llevan y la referencia las demás.
pub fn owned_copies(carriers: &[(u32, u8)], column: usize, ploidy: usize, out: &mut Vec<u8>) {
    let first = column * ploidy;
    let base = out.len();
    out.resize(base + ploidy, 0);
    let start = carriers.partition_point(|(copy, _)| (*copy as usize) < first);
    for (copy, allele) in carriers[start..]
        .iter()
        .take_while(|(copy, _)| (*copy as usize) < first + ploidy)
    {
        out[base + *copy as usize - first] = *allele;
    }
}

/// `F × 2^53` si hay endogamia en un diploide.
#[must_use]
pub fn inbreeding_threshold(inbreeding: f64, ploidy: u8) -> Option<f64> {
    (inbreeding > 0.0 && ploidy == 2).then_some(inbreeding * TWO_POW_53)
}

/// Los sitios que lleva cada copia, en orden de locus, a partir de los
/// alelos de todos los loci (como los deja [`GenotypeSampler::sample_next`]).
#[must_use]
pub fn sites_per_copy(matrix: &Matrix, alleles: &[u8], ploidy: usize) -> Vec<Vec<usize>> {
    let mut copies = vec![Vec::new(); ploidy];
    for (locus, chunk) in matrix.loci.iter().zip(alleles.chunks_exact(ploidy)) {
        for (copy, allele) in chunk.iter().enumerate() {
            if *allele > 0 {
                copies[copy].push(locus.first + usize::from(*allele) - 1);
            }
        }
    }
    copies
}

/// Un cambio de una copia sobre su secuencia, en base 0: `[start, end)` se
/// sustituye por `bases`. Los sitios de la matriz entran sin su base de
/// anclaje ([`Site::edit`]); `repeat` marca el tramo de un microsatélite, con
/// su índice, para devolver dónde queda en el haplotipo; `structural`, el
/// cambio de un estructural, con su índice entre los de la copia y la
/// secuencia (para el fichero chain, [`crate::chain`]).
#[derive(Clone, Copy, Debug)]
pub struct Edit<'a> {
    pub start: usize,
    pub end: usize,
    pub bases: &'a [u8],
    pub repeat: Option<u32>,
    pub structural: Option<u32>,
}

impl<'a> Edit<'a> {
    #[must_use]
    pub fn of_site(site: &'a Site) -> Self {
        let (start, end, bases) = site.edit();
        Self {
            start,
            end,
            bases,
            repeat: None,
            structural: None,
        }
    }
}

/// Dónde quedó el tramo de un microsatélite en un haplotipo: `[start, end)`
/// en coordenadas del haplotipo e índice del microsatélite; `inverted` si
/// está dentro de una inversión de la copia (se lee con el motivo invertido y
/// complementado).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PlacedRepeat {
    pub start: usize,
    pub end: usize,
    pub repeat: u32,
    pub inverted: bool,
}

/// **Aplica en una sola pasada ordenada** los cambios de una copia a las
/// bases de su secuencia. Se ordenan aquí por posición (el programa viejo
/// abortaba si le llegaban fuera de orden; un tramo vacío, una inserción, va
/// antes que un cambio que empieza donde él) y no pueden pisarse. Añade a
/// `placed` el intervalo en el haplotipo de cada tramo de microsatélite.
pub fn apply_edits(
    bases: &[u8],
    edits: &mut [Edit<'_>],
    placed: &mut Vec<PlacedRepeat>,
) -> Result<Vec<u8>, String> {
    edits.sort_by_key(|edit| (edit.start, edit.end));
    let mut haplotype = Vec::with_capacity(bases.len() + 64);
    let mut cursor = 0;
    for edit in edits.iter() {
        if edit.start < cursor {
            return Err(format!(
                "defecto interno: dos cambios de la misma copia se pisan en la posición {}",
                edit.start + 1
            ));
        }
        haplotype.extend_from_slice(&bases[cursor..edit.start]);
        let start = haplotype.len();
        haplotype.extend_from_slice(edit.bases);
        if let Some(repeat) = edit.repeat {
            placed.push(PlacedRepeat {
                start,
                end: haplotype.len(),
                repeat,
                inverted: false,
            });
        }
        cursor = edit.end;
    }
    haplotype.extend_from_slice(&bases[cursor..]);
    Ok(haplotype)
}

/// Los sitios de la matriz de una copia, aplicados con [`apply_edits`]: dos
/// sitios que comparten una base son del mismo locus compuesto y una copia
/// lleva uno solo.
pub fn apply_sites(bases: &[u8], sites: &mut [&Site]) -> Result<Vec<u8>, String> {
    let mut edits: Vec<Edit<'_>> = sites.iter().map(|site| Edit::of_site(site)).collect();
    apply_edits(bases, &mut edits, &mut Vec::new())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::tests::{reference_of, site};
    use crate::matrix::{Matrix, build};

    /// Caso límite 10: los cambios llegan fuera de orden de posición y se
    /// aplican igual que en orden. Muere contra la versión que no ordena: la
    /// deleción de la 2 iría después del SNP de la 8 y el cursor retrocedería.
    #[test]
    fn sites_out_of_order_are_applied_as_if_sorted() {
        let bases = b"ACGTACGTAC";
        let snp = site(8, "T", "G", 0.1);
        let deletion = site(2, "CGT", "C", 0.1);
        let insertion = site(5, "A", "ATT", 0.1);
        let expected = b"ACATTCGGAC".to_vec();
        let mut ordered = vec![&deletion, &insertion, &snp];
        assert_eq!(apply_sites(bases, &mut ordered).unwrap(), expected);
        let mut shuffled = vec![&snp, &deletion, &insertion];
        assert_eq!(apply_sites(bases, &mut shuffled).unwrap(), expected);
        let overlapping = site(3, "G", "A", 0.1);
        let mut clash = vec![&deletion, &overlapping];
        assert!(apply_sites(bases, &mut clash).is_err());
    }

    fn sample_many(f: f64, ploidy: u8, frequency: f64, individuals: usize) -> Vec<[u8; 2]> {
        let reference = reference_of(b"ACGTACGTAC");
        let matrix = build(vec![site(3, "G", "A", frequency)], &reference, false).unwrap();
        let seed = RootSeed::from_bytes([12; 32]);
        (0..individuals)
            .map(|i| {
                let mut sampler = GenotypeSampler::new(seed, &i.to_string(), 0, 0, f, ploidy);
                let mut out = Vec::new();
                sampler.sample_next(&matrix, 1, &mut out);
                [out[0], out[1]]
            })
            .collect()
    }

    #[test]
    fn hardy_weinberg_and_inbreeding_give_the_expected_heterozygosity() {
        let p = 0.3;
        for f in [0.0, 0.5, 0.8] {
            let genotypes = sample_many(f, 2, p, 40_000);
            let heterozygous = genotypes.iter().filter(|g| g[0] != g[1]).count() as f64;
            let observed = heterozygous / genotypes.len() as f64;
            let expected = 2.0 * p * (1.0 - p) * (1.0 - f);
            assert!(
                (observed - expected).abs() < 0.01,
                "F={f}: {observed} vs {expected}"
            );
            let alt = genotypes.iter().flatten().filter(|a| **a == 1).count() as f64;
            assert!((alt / (2.0 * genotypes.len() as f64) - p).abs() < 0.01);
            // Las dos fases del heterocigoto, a partes iguales.
            let first = genotypes.iter().filter(|g| g == &&[1, 0]).count() as f64;
            assert!((first / heterozygous - 0.5).abs() < 0.03);
        }
    }

    /// Caso límite 6: un SNV en el ancla o en una base borrada de una
    /// deleción forma con ella un locus compuesto, y una copia lleva uno solo
    /// de sus alelos. Discrimina el recuento: con alelos excluyentes la
    /// referencia sale con frecuencia 1 − 3 × 0,3 = 0,1; si cada sitio se
    /// sortease por separado, saldría 0,7³ ≈ 0,34. Que una copia no lleve dos
    /// sitios del locus es estructural (un byte por copia y locus) y no se
    /// comprueba aquí.
    #[test]
    fn a_copy_carries_at_most_one_site_of_a_composite_locus() {
        let reference = reference_of(b"ACGTACGTAC");
        let matrix = build(
            vec![
                site(2, "CGT", "C", 0.3),
                site(2, "C", "A", 0.3),
                site(3, "G", "A", 0.3),
            ],
            &reference,
            false,
        )
        .unwrap();
        assert_eq!(matrix.loci.len(), 1);
        let seed = RootSeed::from_bytes([13; 32]);
        let mut counts = [0; 4];
        for i in 0..5000 {
            let mut sampler = GenotypeSampler::new(seed, &i.to_string(), 0, 0, 0.0, 2);
            let mut out = Vec::new();
            sampler.sample_next(&matrix, 1, &mut out);
            for allele in &out {
                counts[usize::from(*allele)] += 1;
            }
        }
        let total = 10_000.0;
        for (allele, expected) in [0.1, 0.3, 0.3, 0.3].into_iter().enumerate() {
            assert!(
                (f64::from(counts[allele]) / total - expected).abs() < 0.02,
                "{counts:?}"
            );
        }
    }

    /// Un locus fijado no gasta azar: los loci sorteados de un individuo
    /// salen iguales con y sin loci fijados entre ellos (así lo afirma la
    /// cabecera del módulo). Muere si el locus fijado consume una palabra.
    #[test]
    fn fixed_loci_spend_no_randomness() {
        let reference = reference_of(&[b'A'; 100]);
        let sampled = || {
            build(
                (1..=20).map(|i| site(4 * i, "A", "C", 0.5)).collect(),
                &reference,
                false,
            )
            .unwrap()
        };
        let fixed_sites: Vec<Site> = (1..=20)
            .map(|i| Site {
                frequencies: Vec::new(),
                ..site(4 * i + 2, "A", "G", 0.0)
            })
            .collect();
        let fixed_loci = (0..20)
            .map(|i| crate::matrix::Locus {
                first: i,
                last: i + 1,
                draw: Draw::Fixed(vec![1, 0]),
            })
            .collect();
        let fixed = Matrix {
            sites: fixed_sites,
            loci: fixed_loci,
            dropped_all_zero: 0,
        };
        let mixed = Matrix::merge(
            vec![(sampled(), "s".to_owned()), (fixed, "f".to_owned())],
            &reference,
        )
        .unwrap();
        let seed = RootSeed::from_bytes([15; 32]);
        let mut alone = Vec::new();
        GenotypeSampler::new(seed, "x", 0, 0, 0.0, 2).sample_next(&sampled(), 20, &mut alone);
        let mut together = Vec::new();
        GenotypeSampler::new(seed, "x", 0, 0, 0.0, 2).sample_next(&mixed, 40, &mut together);
        let sampled_part: Vec<u8> = together.chunks(2).step_by(2).flatten().copied().collect();
        assert_eq!(sampled_part, alone);
        assert!(together.chunks(2).skip(1).step_by(2).all(|c| c == [1, 0]));
    }

    #[test]
    fn resampling_an_individual_in_batches_gives_the_same_alleles() {
        let reference = reference_of(&[b'A'; 100]);
        let sites: Vec<_> = (1..=40).map(|i| site(2 * i, "A", "C", 0.5)).collect();
        let matrix = build(sites, &reference, false).unwrap();
        let seed = RootSeed::from_bytes([14; 32]);
        let mut whole = Vec::new();
        GenotypeSampler::new(seed, "x", 0, 0, 0.0, 3).sample_next(&matrix, 40, &mut whole);
        let mut batched = Vec::new();
        let mut sampler = GenotypeSampler::new(seed, "x", 0, 0, 0.0, 3);
        for count in [7, 0, 13, 20] {
            sampler.sample_next(&matrix, count, &mut batched);
        }
        assert_eq!(whole, batched);
        assert_eq!(whole.len(), 120);
    }
}
