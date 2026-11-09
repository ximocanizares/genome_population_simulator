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

use crate::matrix::{Matrix, Site};
use crate::rng::{LocalRng, RootSeed, WordSource};

const TWO_POW_53: f64 = 9_007_199_254_740_992.0;

/// El sorteo de genotipos de un individuo, que avanza locus a locus.
#[derive(Debug)]
pub struct GenotypeSampler {
    rng: LocalRng,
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
        population: usize,
        inbreeding: f64,
        ploidy: u8,
    ) -> Self {
        Self {
            rng: seed.stream("genotypes", &[individual]),
            population,
            inbreeding_threshold: (inbreeding > 0.0 && ploidy == 2)
                .then_some(inbreeding * TWO_POW_53),
            ploidy: usize::from(ploidy),
            next_locus: 0,
        }
    }

    /// Sortea los `count` loci siguientes y añade a `out` un byte por copia y
    /// locus (locus a locus): 0 es la referencia e `i` el sitio `i` del locus.
    pub fn sample_next(&mut self, matrix: &Matrix, count: usize, out: &mut Vec<u8>) {
        let end = self.next_locus + count;
        for locus in &matrix.loci[self.next_locus..end] {
            let alleles = &locus.alleles[self.population];
            match self.inbreeding_threshold {
                Some(threshold) if ((self.rng.next_word() >> 11) as f64) < threshold => {
                    let allele = alleles.sample(&mut self.rng);
                    out.extend_from_slice(&[allele, allele]);
                }
                _ => {
                    for _ in 0..self.ploidy {
                        out.push(alleles.sample(&mut self.rng));
                    }
                }
            }
        }
        self.next_locus = end;
    }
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

/// **Aplica en una sola pasada ordenada** los sitios de una copia a las bases
/// de su secuencia. Los sitios se ordenan aquí por posición (el programa
/// viejo abortaba si le llegaban fuera de orden) y no pueden pisarse: dos
/// sitios que comparten una base son del mismo locus compuesto y una copia
/// lleva uno solo.
pub fn apply_sites(bases: &[u8], sites: &mut [&Site]) -> Result<Vec<u8>, String> {
    sites.sort_by_key(|site| site.pos);
    let mut haplotype = Vec::with_capacity(bases.len() + 64);
    let mut cursor = 0;
    for site in sites.iter() {
        if site.pos < cursor {
            return Err(format!(
                "defecto interno: dos sitios de la misma copia se pisan en la posición {}",
                site.pos + 1
            ));
        }
        haplotype.extend_from_slice(&bases[cursor..site.pos]);
        haplotype.extend_from_slice(&site.alternate);
        cursor = site.end();
    }
    haplotype.extend_from_slice(&bases[cursor..]);
    Ok(haplotype)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::build;
    use crate::matrix::tests::{reference_of, site};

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
                let mut sampler = GenotypeSampler::new(seed, &i.to_string(), 0, f, ploidy);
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
            let mut sampler = GenotypeSampler::new(seed, &i.to_string(), 0, 0.0, 2);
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

    #[test]
    fn resampling_an_individual_in_batches_gives_the_same_alleles() {
        let reference = reference_of(&[b'A'; 100]);
        let sites: Vec<_> = (1..=40).map(|i| site(2 * i, "A", "C", 0.5)).collect();
        let matrix = build(sites, &reference, false).unwrap();
        let seed = RootSeed::from_bytes([14; 32]);
        let mut whole = Vec::new();
        GenotypeSampler::new(seed, "x", 0, 0.0, 3).sample_next(&matrix, 40, &mut whole);
        let mut batched = Vec::new();
        let mut sampler = GenotypeSampler::new(seed, "x", 0, 0.0, 3);
        for count in [7, 0, 13, 20] {
            sampler.sample_next(&matrix, count, &mut batched);
        }
        assert_eq!(whole, batched);
        assert_eq!(whole.len(), 120);
    }
}
