//! La verdad: un VCF 4.5 faseado multimuestra, normalizado, escrito por
//! flujo locus a locus.
//!
//! **Construcción de un registro.** Los sitios realizados (los que lleva al
//! menos una copia) de un locus compuesto se agrupan por bases compartidas,
//! de forma transitiva; lo solo adyacente no se une. Cada grupo es un
//! registro que cubre la unión de sus `REF` con ancla: el alelo de cada copia
//! sobre ese tramo es la referencia con sus propios sitios aplicados, y los
//! alelos distintos de la referencia son los `ALT`, en orden de bytes. Así
//! una copia cuyo sitio borró otra variante suya nunca aparece con el alelo
//! de referencia en él, y no hace falta el alelo `*`.
//!
//! **Inserción justo antes del ancla de un registro, en la misma copia**
//! (caso límite 18 y deuda DT-066 del programa viejo): si una copia lleva una
//! inserción anclada en la última base de un grupo y un sitio que empieza en
//! la base siguiente, los dos grupos salen en un solo registro, como hacía el
//! programa viejo (`400 TACGGA>CCAT`).
//!
//! **Normalización**, la de `bcftools norm` para un registro multialélico:
//! mientras todos los alelos acaban en la misma base se quita esa base, y si
//! alguno se vacía se antepone a todos la base anterior de la referencia;
//! después se quita el prefijo común mientras todos conserven dos bases. Si
//! un registro normalizado pisara al anterior se funden y se reconstruyen.
//! Con sitios normalizados eso no ocurre (el sitio realizado que llega al
//! final del registro deja en su copia una última base distinta de la de
//! `REF`), pero la regla se conserva por si la premisa fallara.

use std::collections::BTreeMap;
use std::io::{self, Write};

use crate::matrix::{Matrix, SiteKind};
use crate::reference::Reference;

/// Un grupo de sitios realizados que sale en un registro. `carriers` lleva
/// `(copia, sitio)` ordenado por copia y posición; `start..end` es la unión
/// de los `REF` con ancla, en base 0.
#[derive(Clone, Debug)]
struct Group {
    seq: usize,
    start: usize,
    end: usize,
    carriers: Vec<(u32, u32)>,
}

/// Un registro ya normalizado.
#[derive(Clone, Debug)]
struct Built {
    group: Group,
    pos: usize,
    reference: Vec<u8>,
    alternates: Vec<Vec<u8>>,
    /// `(copia, índice VCF del alelo)` de las copias que no llevan `REF`.
    alleles: Vec<(u32, u32)>,
}

impl Built {
    fn end(&self) -> usize {
        self.pos + self.reference.len()
    }
}

/// Recuentos de la verdad, para `scenario.json`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TruthStats {
    pub records: u64,
    pub multiallelic_records: u64,
    /// Registros con más de un sitio de la matriz.
    pub fused_records: u64,
}

/// Escritor de `truth.vcf.gz`, alimentado locus a locus.
pub struct TruthWriter<'a, W: Write> {
    out: W,
    matrix: &'a Matrix,
    reference: &'a Reference,
    ploidy: usize,
    copies: usize,
    open: Option<Group>,
    pending: Option<Built>,
    last_written: Option<(usize, usize)>,
    line: Vec<u8>,
    genotypes: Vec<u32>,
    stats: TruthStats,
}

impl<'a, W: Write> TruthWriter<'a, W> {
    /// Escribe la cabecera.
    pub fn new(
        mut out: W,
        matrix: &'a Matrix,
        reference: &'a Reference,
        samples: &[String],
        ploidy: u8,
    ) -> io::Result<Self> {
        let mut header = String::new();
        header.push_str("##fileformat=VCFv4.5\n");
        header.push_str(&format!("##source=gps {}\n", crate::VERSION));
        header.push_str("##reference=reference.fa\n");
        for sequence in &reference.sequences {
            header.push_str(&format!(
                "##contig=<ID={},length={}>\n",
                sequence.id,
                sequence.bases.len()
            ));
        }
        header.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
        header.push_str(
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased genotype, one allele \
             per copy in copy order\">\n",
        );
        header.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for sample in samples {
            header.push('\t');
            header.push_str(sample);
        }
        header.push('\n');
        out.write_all(header.as_bytes())?;
        let ploidy = usize::from(ploidy);
        Ok(Self {
            out,
            matrix,
            reference,
            ploidy,
            copies: samples.len() * ploidy,
            open: None,
            pending: None,
            last_written: None,
            line: Vec::new(),
            genotypes: Vec::new(),
            stats: TruthStats::default(),
        })
    }

    /// Añade el locus `locus` con el alelo de cada copia (`0` es la
    /// referencia e `i` su sitio `i`), en el orden de las muestras.
    pub fn push_locus(&mut self, locus: usize, column: &[u8]) -> Result<(), String> {
        debug_assert_eq!(column.len(), self.copies);
        let locus = &self.matrix.loci[locus];
        let mut carriers: Vec<(u32, u32)> = column
            .iter()
            .enumerate()
            .filter(|(_, allele)| **allele > 0)
            .map(|(copy, allele)| (copy as u32, (locus.first + usize::from(*allele) - 1) as u32))
            .collect();
        if carriers.is_empty() {
            return Ok(());
        }
        let mut realized: Vec<u32> = carriers.iter().map(|(_, site)| *site).collect();
        realized.sort_unstable();
        realized.dedup();
        // Grupos de sitios realizados que comparten bases, en orden.
        let sites = &self.matrix.sites;
        let mut groups: Vec<Group> = Vec::new();
        let mut group_of = BTreeMap::new();
        for site_index in realized {
            let site = &sites[site_index as usize];
            match groups.last_mut() {
                Some(group) if site.pos < group.end => group.end = group.end.max(site.end()),
                _ => groups.push(Group {
                    seq: site.seq,
                    start: site.pos,
                    end: site.end(),
                    carriers: Vec::new(),
                }),
            }
            group_of.insert(site_index, groups.len() - 1);
        }
        carriers.sort_unstable();
        for (copy, site) in carriers {
            groups[group_of[&site]].carriers.push((copy, site));
        }
        for group in groups {
            self.push_group(group)?;
        }
        Ok(())
    }

    fn push_group(&mut self, group: Group) -> Result<(), String> {
        match self.open.take() {
            Some(mut open) if self.joins(&open, &group) => {
                open.end = group.end;
                open.carriers.extend(group.carriers);
                open.carriers.sort_unstable();
                self.open = Some(open);
            }
            Some(open) => {
                self.finalize(open)?;
                self.open = Some(group);
            }
            None => self.open = Some(group),
        }
        Ok(())
    }

    /// La regla de la inserción justo antes del ancla: alguna copia lleva una
    /// inserción anclada en la última base de `open` y un sitio que empieza
    /// en la primera de `next`.
    fn joins(&self, open: &Group, next: &Group) -> bool {
        if open.seq != next.seq || open.end != next.start {
            return false;
        }
        let sites = &self.matrix.sites;
        next.carriers.iter().any(|(copy, site)| {
            sites[*site as usize].pos == next.start
                && open.carriers.iter().any(|(other, inserted)| {
                    let inserted = &sites[*inserted as usize];
                    other == copy
                        && inserted.pos + 1 == open.end
                        && inserted.kind() == SiteKind::Insertion
                })
        })
    }

    fn finalize(&mut self, group: Group) -> Result<(), String> {
        let Some(mut built) = self.build(group) else {
            return Ok(());
        };
        if let Some(pending) = self.pending.take() {
            if pending.group.seq == built.group.seq && built.pos < pending.end() {
                let mut carriers = pending.group.carriers;
                carriers.extend(built.group.carriers);
                carriers.sort_unstable();
                let merged = Group {
                    seq: pending.group.seq,
                    start: pending.group.start.min(built.group.start),
                    end: pending.group.end.max(built.group.end),
                    carriers,
                };
                let Some(rebuilt) = self.build(merged) else {
                    return Ok(());
                };
                built = rebuilt;
            } else {
                self.write(&pending)?;
            }
        }
        if let Some((seq, end)) = self.last_written
            && seq == built.group.seq
            && built.pos < end
        {
            return Err(format!(
                "defecto interno: un registro normalizado en {}:{} pisa uno ya escrito",
                self.reference.sequences[seq].id,
                built.pos + 1
            ));
        }
        self.pending = Some(built);
        Ok(())
    }

    /// El registro de un grupo, o `None` si ninguna copia difiere de la
    /// referencia sobre su tramo.
    fn build(&self, group: Group) -> Option<Built> {
        let bases = &self.reference.sequences[group.seq].bases;
        let reference = &bases[group.start..group.end];
        let sites = &self.matrix.sites;
        let mut per_copy: Vec<(u32, Vec<u8>)> = Vec::new();
        let mut index = 0;
        while index < group.carriers.len() {
            let copy = group.carriers[index].0;
            let mut allele = Vec::with_capacity(reference.len() + 8);
            let mut cursor = group.start;
            while index < group.carriers.len() && group.carriers[index].0 == copy {
                let site = &sites[group.carriers[index].1 as usize];
                allele.extend_from_slice(&bases[cursor..site.pos]);
                allele.extend_from_slice(&site.alternate);
                cursor = site.end();
                index += 1;
            }
            allele.extend_from_slice(&bases[cursor..group.end]);
            if allele != reference {
                per_copy.push((copy, allele));
            }
        }
        if per_copy.is_empty() {
            return None;
        }
        let mut distinct: Vec<Vec<u8>> = per_copy.iter().map(|(_, a)| a.clone()).collect();
        distinct.sort_unstable();
        distinct.dedup();
        let mut alleles = Vec::with_capacity(distinct.len() + 1);
        alleles.push(reference.to_vec());
        alleles.extend(distinct.iter().cloned());
        let (pos, normalized) = normalize(bases, group.start, alleles);
        let mut alternates: Vec<(Vec<u8>, &Vec<u8>)> = normalized[1..]
            .iter()
            .cloned()
            .zip(distinct.iter())
            .collect();
        alternates.sort_unstable();
        let index_of: BTreeMap<&Vec<u8>, u32> = alternates
            .iter()
            .enumerate()
            .map(|(index, (_, original))| (*original, index as u32 + 1))
            .collect();
        let copy_alleles = per_copy
            .iter()
            .map(|(copy, allele)| (*copy, index_of[allele]))
            .collect();
        Some(Built {
            pos,
            reference: normalized[0].clone(),
            alternates: alternates.into_iter().map(|(alt, _)| alt).collect(),
            alleles: copy_alleles,
            group,
        })
    }

    fn write(&mut self, built: &Built) -> Result<(), String> {
        let sequence = &self.reference.sequences[built.group.seq];
        self.line.clear();
        self.line.extend_from_slice(sequence.id.as_bytes());
        self.line.push(b'\t');
        self.line
            .extend_from_slice((built.pos + 1).to_string().as_bytes());
        self.line.extend_from_slice(b"\t.\t");
        self.line.extend_from_slice(&built.reference);
        self.line.push(b'\t');
        for (index, alternate) in built.alternates.iter().enumerate() {
            if index > 0 {
                self.line.push(b',');
            }
            self.line.extend_from_slice(alternate);
        }
        self.line.extend_from_slice(b"\t.\tPASS\t.\tGT");
        self.genotypes.clear();
        self.genotypes.resize(self.copies, 0);
        for (copy, allele) in &built.alleles {
            self.genotypes[*copy as usize] = *allele;
        }
        for (copy, allele) in self.genotypes.iter().enumerate() {
            self.line
                .push(if copy % self.ploidy == 0 { b'\t' } else { b'|' });
            push_number(&mut self.line, *allele);
        }
        self.line.push(b'\n');
        if built.reference == b"N" && built.alternates.iter().any(|a| a.len() == 1) {
            return Err(format!(
                "defecto interno: SNP con REF=N en {}:{}",
                sequence.id,
                built.pos + 1
            ));
        }
        self.out
            .write_all(&self.line)
            .map_err(|e| format!("no se puede escribir la verdad: {e}"))?;
        self.stats.records += 1;
        if built.alternates.len() > 1 {
            self.stats.multiallelic_records += 1;
        }
        let mut sites: Vec<u32> = built.group.carriers.iter().map(|(_, s)| *s).collect();
        sites.sort_unstable();
        sites.dedup();
        if sites.len() > 1 {
            self.stats.fused_records += 1;
        }
        self.last_written = Some((built.group.seq, built.end()));
        Ok(())
    }

    /// Cierra el último grupo y el último registro y devuelve el destino.
    pub fn finish(mut self) -> Result<(W, TruthStats), String> {
        if let Some(open) = self.open.take() {
            self.finalize(open)?;
        }
        if let Some(pending) = self.pending.take() {
            self.write(&pending)?;
        }
        Ok((self.out, self.stats))
    }
}

fn push_number(line: &mut Vec<u8>, value: u32) {
    if value < 10 {
        line.push(b'0' + value as u8);
    } else {
        line.extend_from_slice(value.to_string().as_bytes());
    }
}

/// Normaliza un registro multialélico como `bcftools norm`: devuelve la
/// nueva posición (base 0) y los alelos, en el mismo orden.
fn normalize(bases: &[u8], mut pos: usize, mut alleles: Vec<Vec<u8>>) -> (usize, Vec<Vec<u8>>) {
    loop {
        let last = alleles[0].last().copied();
        if last.is_none() || alleles.iter().any(|allele| allele.last().copied() != last) {
            break;
        }
        let min_len = alleles.iter().map(Vec::len).min().unwrap_or(0);
        if min_len <= 1 && pos == 0 {
            break;
        }
        let mut pad = false;
        for allele in &mut alleles {
            allele.pop();
            pad |= allele.is_empty();
        }
        if pad {
            pos -= 1;
            for allele in &mut alleles {
                allele.insert(0, bases[pos]);
            }
        }
    }
    let mut trim = 0;
    loop {
        let min_len = alleles.iter().map(|a| a.len() - trim).min().unwrap_or(0);
        if min_len <= 1 || alleles.iter().any(|a| a[trim] != alleles[0][trim]) {
            break;
        }
        trim += 1;
    }
    for allele in &mut alleles {
        allele.drain(..trim);
    }
    (pos + trim, alleles)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::individual::apply_sites;
    use crate::matrix::tests::{reference_of, site};
    use crate::matrix::{Site, build};
    use crate::rng::{RootSeed, uniform_below};

    /// Registros como texto: `(pos base 1, REF, ALT, GT de cada muestra)`.
    pub(crate) fn records(
        bases: &[u8],
        sites: Vec<Site>,
        ploidy: u8,
        copies: &[&[usize]],
    ) -> Vec<(usize, String, String, Vec<String>)> {
        let reference = reference_of(bases);
        let matrix = build(sites, &reference, false).unwrap();
        let samples: Vec<String> = (0..copies.len() / usize::from(ploidy))
            .map(|i| format!("S{i}"))
            .collect();
        let mut writer =
            TruthWriter::new(Vec::new(), &matrix, &reference, &samples, ploidy).unwrap();
        for (locus_index, locus) in matrix.loci.iter().enumerate() {
            let column: Vec<u8> = copies
                .iter()
                .map(|carried| {
                    carried
                        .iter()
                        .find(|site| (locus.first..locus.last).contains(*site))
                        .map_or(0, |site| (site - locus.first + 1) as u8)
                })
                .collect();
            writer.push_locus(locus_index, &column).unwrap();
        }
        let (out, _) = writer.finish().unwrap();
        String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                (
                    fields[1].parse().unwrap(),
                    fields[3].to_owned(),
                    fields[4].to_owned(),
                    fields[9..].iter().map(|s| (*s).to_owned()).collect(),
                )
            })
            .collect()
    }

    /// Caso límite 14: la copia cuya deleción borró el sitio de un SNP de
    /// otra copia no sale con el alelo de referencia en él: un solo registro.
    /// Lo garantizan dos mecanismos: la agrupación por bases compartidas y,
    /// detrás, la fusión de un registro que pisa al anterior. La prueba solo
    /// muere si faltan los dos (verificado el 09/11/2026): quitar uno solo no
    /// es un defecto observable.
    #[test]
    fn a_snp_inside_another_copys_deletion_is_fused_into_one_record() {
        let sites = vec![site(2, "CGT", "C", 0.3), site(3, "G", "A", 0.3)];
        let out = records(b"ACGTACGTAC", sites, 2, &[&[0], &[1], &[], &[]]);
        assert_eq!(
            out,
            [(
                2,
                "CGT".into(),
                "C,CAT".into(),
                vec!["1|2".into(), "0|0".into()]
            )]
        );
    }

    /// Caso límite 15: deleciones de copias distintas que se pisan se funden
    /// de forma transitiva (A pisa B, B pisa C); lo solo adyacente no.
    #[test]
    fn overlapping_deletions_fuse_transitively_and_adjacent_ones_do_not() {
        let bases = b"GACTGCATGCAGTCAGT";
        let sites = vec![
            site(2, "ACT", "A", 0.2), // 2-4
            site(4, "TGC", "T", 0.2), // 4-6, pisa la anterior
            site(6, "CAT", "C", 0.2), // 6-8, pisa la anterior y no la primera
            site(9, "GCA", "G", 0.2), // 9-11, adyacente: registro aparte
        ];
        let out = records(bases, sites, 1, &[&[0], &[1], &[2], &[3]]);
        assert_eq!(out.len(), 2, "{out:?}");
        // El prefijo común `A` se recorta: el registro empieza en la 3.
        assert_eq!(out[0].0, 3);
        assert_eq!(out[0].1, "CTGCAT");
        assert_eq!(out[0].2, "CTAT,CTGC,GCAT");
        assert_eq!(
            out[1],
            (
                9,
                "GCA".into(),
                "G".into(),
                vec!["0".into(), "0".into(), "0".into(), "1".into()]
            )
        );
    }

    /// Caso límite 15, dentro de **un mismo locus compuesto**: A (`2 ACT>A`),
    /// B (`4 TGC>T`) y C (`5 G>A`) forman un locus por solaparse, pero B no
    /// lleva ninguna copia y los sitios realizados A (2-4) y C (5) solo son
    /// adyacentes: dos registros, no uno `3 CTG>CTA,G`.
    #[test]
    fn adjacent_realized_sites_of_one_composite_locus_are_not_fused() {
        let gts = |values: [&str; 4]| values.iter().map(|v| (*v).to_owned()).collect::<Vec<_>>();
        let bases = b"GACTGCATGCAGTCAGT";
        let sites = vec![
            site(2, "ACT", "A", 0.2),
            site(4, "TGC", "T", 0.2),
            site(5, "G", "A", 0.2),
        ];
        let out = records(bases, sites, 1, &[&[0], &[2], &[], &[]]);
        assert_eq!(
            out,
            [
                (2, "ACT".into(), "A".into(), gts(["1", "0", "0", "0"])),
                (5, "G".into(), "A".into(), gts(["0", "1", "0", "0"])),
            ]
        );
    }

    /// Caso límite 16: un registro que al normalizarse pisa al anterior se
    /// funde con él. **Con sitios normalizados no ocurre** (ver la cabecera
    /// del módulo): la prueba lo provoca con una deleción sin alinear (`4
    /// TT>T` en una tira de T), que el generador y el TSV nunca dejan pasar.
    #[test]
    fn a_record_shifted_onto_its_neighbour_is_merged_with_it() {
        let bases = b"GATTTTC";
        let sites = vec![site(2, "A", "C", 0.3), site(4, "TT", "T", 0.3)];
        let out = records(bases, sites, 1, &[&[0], &[1], &[]]);
        assert_eq!(
            out,
            [(
                2,
                "AT".into(),
                "A,CT".into(),
                vec!["2".into(), "1".into(), "0".into()]
            )]
        );
    }

    /// Caso límite 18: inserción justo antes del ancla de una deleción en la
    /// misma copia (`399 G>GCCA` y `400 TACGGA>T`): un solo registro, como el
    /// programa viejo (`400 TACGGA>CCAT`). Otra copia con solo la deleción
    /// queda en el mismo registro.
    #[test]
    fn an_insertion_just_before_a_deletion_anchor_is_fused_like_the_old_program() {
        let mut bases = vec![b'C'; 398];
        bases.extend_from_slice(b"GTACGGAC");
        let sites = vec![site(399, "G", "GCCA", 0.3), site(400, "TACGGA", "T", 0.3)];
        let out = records(&bases, sites.clone(), 1, &[&[0, 1], &[]]);
        assert_eq!(
            out,
            [(
                400,
                "TACGGA".into(),
                "CCAT".into(),
                vec!["1".into(), "0".into()]
            )]
        );
        // Si las dos están en copias distintas solo son adyacentes.
        let out = records(&bases, sites, 1, &[&[0], &[1]]);
        assert_eq!(out.len(), 2, "{out:?}");
        assert_eq!((out[0].0, out[1].0), (399, 400));
    }

    /// Caso límite 20: en un registro multialélico, `GT` conserva la fase y
    /// la dosis de cada copia.
    #[test]
    fn genotypes_keep_phase_and_dosage_in_multiallelic_records() {
        let sites = vec![site(3, "G", "A", 0.3), site(3, "G", "T", 0.3)];
        let out = records(b"ACGTA", sites, 2, &[&[0], &[1], &[1], &[], &[1], &[1]]);
        assert_eq!(
            out,
            [(
                3,
                "G".into(),
                "A,T".into(),
                vec!["1|2".into(), "2|0".into(), "2|2".into()]
            )]
        );
    }

    /// Caso límite 21: inserción y deleción en la misma ancla salen en un
    /// registro con los `ALT` en orden de bytes.
    #[test]
    fn insertion_and_deletion_on_one_anchor_have_a_canonical_order() {
        let sites = vec![site(2, "CG", "C", 0.3), site(2, "C", "CTT", 0.3)];
        let out = records(b"ACGTA", sites.clone(), 1, &[&[1], &[0]]);
        assert_eq!(
            out,
            [(
                2,
                "CG".into(),
                "C,CTTG".into(),
                vec!["1".into(), "2".into()]
            )]
        );
        let reversed = records(b"ACGTA", sites, 1, &[&[0], &[1]]);
        assert_eq!(reversed[0].2, "C,CTTG");
    }

    /// Un registro leído: posición base 0, `REF`, `ALT` y `GT` haploides.
    type Parsed = (usize, Vec<u8>, Vec<Vec<u8>>, Vec<usize>);

    /// Caso límite 17: cada sitio aparece una sola vez en la reconstrucción.
    /// Propiedad sobre matrices densas al azar: aplicar los `GT` de los
    /// registros a la referencia reproduce cada copia, los registros no se
    /// pisan, no repiten posición y ya están normalizados.
    #[test]
    fn records_reconstruct_every_copy_exactly() {
        let seed = RootSeed::from_bytes([21; 32]);
        for round in 0..60 {
            let mut rng = seed.stream("vcf-property", &[&round.to_string()]);
            let bases: Vec<u8> = (0..60)
                .map(|_| {
                    b"ACGT"[uniform_below(&mut rng, if round % 3 == 0 { 2 } else { 4 }) as usize]
                })
                .collect();
            let reference = reference_of(&bases);
            let mut sites = Vec::new();
            for _ in 0..25 {
                let pos = uniform_below(&mut rng, 57) as usize;
                let kind = uniform_below(&mut rng, 3);
                let candidate = match kind {
                    0 => {
                        let alt = b"ACGT"[uniform_below(&mut rng, 4) as usize];
                        (alt != bases[pos]).then(|| (vec![bases[pos]], vec![alt]))
                    }
                    1 => {
                        let k = 1 + uniform_below(&mut rng, 3) as usize;
                        (pos + k + 1 < bases.len() && bases[pos] != bases[pos + k])
                            .then(|| (bases[pos..=pos + k].to_vec(), vec![bases[pos]]))
                    }
                    _ => {
                        let mut alt = vec![bases[pos]];
                        alt.push(b"ACGT"[uniform_below(&mut rng, 4) as usize]);
                        (alt[1] != bases[pos]).then_some((vec![bases[pos]], alt))
                    }
                };
                if let Some((r, a)) = candidate
                    && !sites
                        .iter()
                        .any(|s: &Site| s.pos == pos && s.reference == r && s.alternate == a)
                {
                    sites.push(Site {
                        seq: 0,
                        pos,
                        reference: r,
                        alternate: a,
                        frequencies: vec![0.01],
                    });
                }
            }
            let matrix = build(sites, &reference, false).unwrap();
            // Cada copia lleva un sitio al azar de cada locus, o ninguno.
            let copies = 6;
            let columns: Vec<Vec<u8>> = matrix
                .loci
                .iter()
                .map(|locus| {
                    (0..copies)
                        .map(|_| {
                            uniform_below(&mut rng, (locus.last - locus.first + 1) as u64) as u8
                        })
                        .collect()
                })
                .collect();
            let samples: Vec<String> = (0..copies).map(|i| format!("S{i}")).collect();
            let mut writer =
                TruthWriter::new(Vec::new(), &matrix, &reference, &samples, 1).unwrap();
            for (index, column) in columns.iter().enumerate() {
                writer.push_locus(index, column).unwrap();
            }
            let (out, _) = writer.finish().unwrap();
            let text = String::from_utf8(out).unwrap();
            let parsed: Vec<Parsed> = text
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|line| {
                    let f: Vec<&str> = line.split('\t').collect();
                    (
                        f[1].parse::<usize>().unwrap() - 1,
                        f[3].as_bytes().to_vec(),
                        f[4].split(',').map(|a| a.as_bytes().to_vec()).collect(),
                        f[9..].iter().map(|g| g.parse().unwrap()).collect(),
                    )
                })
                .collect();
            for pair in parsed.windows(2) {
                assert!(
                    pair[0].0 + pair[0].1.len() <= pair[1].0,
                    "round {round}: {text}"
                );
            }
            for (pos, reference_allele, alternates, _) in &parsed {
                let mut alleles = vec![reference_allele.clone()];
                alleles.extend(alternates.iter().cloned());
                assert_eq!(normalize(&bases, *pos, alleles.clone()), (*pos, alleles));
            }
            for copy in 0..copies {
                let mut carried: Vec<&Site> = matrix
                    .loci
                    .iter()
                    .zip(&columns)
                    .filter(|(_, column)| column[copy] > 0)
                    .map(|(locus, column)| {
                        &matrix.sites[locus.first + usize::from(column[copy]) - 1]
                    })
                    .collect();
                let truth = apply_sites(&bases, &mut carried).unwrap();
                let mut rebuilt = Vec::new();
                let mut cursor = 0;
                for (pos, reference_allele, alternates, genotypes) in &parsed {
                    rebuilt.extend_from_slice(&bases[cursor..*pos]);
                    match genotypes[copy] {
                        0 => rebuilt.extend_from_slice(reference_allele),
                        g => rebuilt.extend_from_slice(&alternates[g - 1]),
                    }
                    cursor = pos + reference_allele.len();
                }
                rebuilt.extend_from_slice(&bases[cursor..]);
                assert_eq!(rebuilt, truth, "round {round}, copy {copy}: {text}");
            }
        }
    }

    #[test]
    fn normalization_matches_bcftools_on_known_records() {
        let bases = b"GCAAAAT";
        // Deleción sin alinear dentro de una tira: sale anclada antes.
        assert_eq!(
            normalize(bases, 4, vec![b"AA".to_vec(), b"A".to_vec()]),
            (1, vec![b"CA".to_vec(), b"C".to_vec()])
        );
        // Prefijo común: se recorta mientras todos conservan dos bases.
        assert_eq!(
            normalize(bases, 0, vec![b"GCA".to_vec(), b"GTA".to_vec()]),
            (1, vec![b"C".to_vec(), b"T".to_vec()])
        );
        // En la primera base no se puede anteponer nada.
        assert_eq!(
            normalize(b"AAC", 0, vec![b"AA".to_vec(), b"A".to_vec()]),
            (0, vec![b"AA".to_vec(), b"A".to_vec()])
        );
    }
}
