//! Lecturas Illumina pareadas, sin PCR, con el perfil técnico PE150.
//!
//! El perfil (`resources/f4/gps-hiseqx-pcrfree-pe150-v1.json`) fija la
//! longitud de lectura, el inserto normal truncado y la curva de calidad por
//! ciclo de cada compañera; el modelo de error se trasplanta de
//! `src/error_quality.rs` de la etiqueta `v0.2.0-alfa-f5`: probabilidad de
//! error `10^(−Q/10)` por base, sustitución uniforme entre las otras tres y
//! una N de la plantilla que sale como `N` con calidad 0 sin gastar azar.
//!
//! El inserto se sortea **sin rechazo**: la distribución discreta del normal
//! redondeado y truncado a `[mínimo, máximo]`, multiplicada por las posiciones
//! en que cabe cada longitud, se recorre por inversión con un solo uniforme.
//! El programa viejo sorteaba por rechazo y cerca del mínimo podía necesitar
//! millones de intentos por pareja.
//!
//! Cada lectura lleva en el nombre su **origen verdadero**:
//! `individuo:copia:secuencia:inicio_R1:hebra_R1:inicio_R2:hebra_R2:pareja`,
//! con los inicios en base 1 sobre el haplotipo (la base más a la izquierda
//! que cubre la lectura) y la hebra `+` o `-`. Las dos compañeras comparten
//! nombre, como piden los alineadores.
//!
//! Con **tartamudeo** ([`crate::stutter`]), la molécula puede ganar o perder
//! unidades de un microsatélite antes de leerse; R1 y R2 salen de la misma
//! molécula. El nombre sigue diciendo dónde empieza y acaba la molécula en el
//! haplotipo: el inicio de la lectura izquierda y el de la derecha contado
//! desde el final del fragmento, como sin tartamudeo.

use std::io::{self, Write};

use serde::Deserialize;

use crate::rng::{WordSource, open_unit, uniform_below};
use crate::stutter::{StutterModel, StutterStats, TractSpan, stutter_fragment};

const PROFILE_JSON: &str = include_str!("../resources/f4/gps-hiseqx-pcrfree-pe150-v1.json");

/// Inserto: normal de media y desviación dadas, redondeado al entero y
/// truncado a `[min, max]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InsertModel {
    pub mean: f64,
    pub sd: f64,
    pub min: usize,
    pub max: usize,
}

/// Tramo lineal de la curva de calidad, en ciclos base 1 cerrados.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Eq)]
pub struct QualitySegment {
    pub first_cycle: usize,
    pub last_cycle: usize,
    pub first_phred: u8,
    pub last_phred: u8,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ReadProfile {
    pub id: String,
    pub read_length: usize,
    pub insert: InsertModel,
    pub r1: Vec<QualitySegment>,
    pub r2: Vec<QualitySegment>,
}

#[derive(Deserialize)]
struct ProfileFile {
    profile_id: String,
    read: ProfileRead,
    insert: ProfileInsert,
    quality: ProfileQuality,
}

#[derive(Deserialize)]
struct ProfileRead {
    common_length_bases: usize,
}

#[derive(Deserialize)]
struct ProfileInsert {
    mean_bases: f64,
    standard_deviation_bases: f64,
    minimum_bases: usize,
    maximum_bases: usize,
}

#[derive(Deserialize)]
struct ProfileQuality {
    r1: Vec<QualitySegment>,
    r2: Vec<QualitySegment>,
}

impl ReadProfile {
    /// El perfil PE150 del recurso.
    #[must_use]
    pub fn pe150() -> Self {
        let file: ProfileFile =
            serde_json::from_str(PROFILE_JSON).expect("the bundled PE150 profile is valid JSON");
        Self {
            id: file.profile_id,
            read_length: file.read.common_length_bases,
            insert: InsertModel {
                mean: file.insert.mean_bases,
                sd: file.insert.standard_deviation_bases,
                min: file.insert.minimum_bases,
                max: file.insert.maximum_bases,
            },
            r1: file.quality.r1,
            r2: file.quality.r2,
        }
    }

    /// El último ciclo que cubren las dos curvas.
    #[must_use]
    pub fn max_read_length(&self) -> usize {
        let last = |curve: &[QualitySegment]| curve.iter().map(|s| s.last_cycle).max();
        last(&self.r1).min(last(&self.r2)).unwrap_or(0)
    }
}

/// Phred del ciclo `cycle` (base 1) por interpolación lineal redondeada al
/// entero, con el empate hacia arriba.
#[must_use]
pub fn phred_at(curve: &[QualitySegment], cycle: usize) -> Option<u8> {
    let segment = curve
        .iter()
        .find(|segment| (segment.first_cycle..=segment.last_cycle).contains(&cycle))?;
    let span = (segment.last_cycle - segment.first_cycle) as i64;
    if span == 0 {
        return Some(segment.first_phred);
    }
    let offset = (cycle - segment.first_cycle) as i64;
    let numerator = i64::from(segment.first_phred) * span
        + (i64::from(segment.last_phred) - i64::from(segment.first_phred)) * offset;
    u8::try_from((2 * numerator + span) / (2 * span)).ok()
}

/// Lo que se publica de las lecturas de un individuo.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ReadStats {
    pub pairs: u64,
    pub bases: u64,
    pub errors: u64,
    pub stutter: StutterStats,
}

/// Una copia de una secuencia de la que se pueden sacar lecturas, con sus
/// microsatélites en coordenadas del haplotipo, ordenados.
pub struct Template<'a> {
    pub copy: usize,
    pub sequence: &'a str,
    pub bases: &'a [u8],
    pub tracts: &'a [TractSpan<'a>],
}

/// Tablas de un individuo para sortear parejas sin rechazo.
pub struct PairSampler<'a> {
    templates: &'a [Template<'a>],
    read_length: usize,
    min_insert: usize,
    /// Peso acumulado de cada longitud de inserto: probabilidad × posiciones.
    cumulative: Vec<f64>,
    /// Por longitud, posiciones de inicio acumuladas por plantilla.
    starts: Vec<Vec<u64>>,
    qualities: [Vec<u8>; 2],
    thresholds: [Vec<f64>; 2],
    errors: bool,
    stutter: Option<&'a StutterModel>,
}

const TWO_POW_53: f64 = 9_007_199_254_740_992.0;

impl<'a> PairSampler<'a> {
    #[must_use]
    pub fn new(
        profile: &ReadProfile,
        errors: bool,
        stutter: Option<&'a StutterModel>,
        templates: &'a [Template<'a>],
    ) -> Self {
        let insert = profile.insert;
        let probabilities = insert_probabilities(insert);
        let mut cumulative = Vec::with_capacity(insert.max - insert.min + 1);
        let mut starts = Vec::with_capacity(insert.max - insert.min + 1);
        let mut running = 0.0;
        for (length, probability) in (insert.min..=insert.max).zip(probabilities) {
            let mut prefix = Vec::with_capacity(templates.len());
            let mut total = 0_u64;
            for template in templates {
                total += (template.bases.len() + 1).saturating_sub(length) as u64;
                prefix.push(total);
            }
            running += probability * total as f64;
            cumulative.push(running);
            starts.push(prefix);
        }
        let table = |curve: &[QualitySegment]| -> (Vec<u8>, Vec<f64>) {
            (1..=profile.read_length)
                .map(|cycle| {
                    let phred = phred_at(curve, cycle).expect("the curve covers every cycle");
                    let probability = libm::pow(10.0, -f64::from(phred) / 10.0);
                    (phred, probability * TWO_POW_53)
                })
                .unzip()
        };
        let (q1, t1) = table(&profile.r1);
        let (q2, t2) = table(&profile.r2);
        Self {
            templates,
            read_length: profile.read_length,
            min_insert: insert.min,
            cumulative,
            starts,
            qualities: [q1, q2],
            thresholds: [t1, t2],
            errors,
            stutter,
        }
    }

    /// Si alguna longitud de inserto cabe en alguna plantilla.
    #[must_use]
    pub fn can_sample(&self) -> bool {
        self.cumulative.last().is_some_and(|total| *total > 0.0)
    }

    /// Sortea y escribe `pairs` parejas. `name` es el prefijo del nombre (el
    /// individuo); `stutter_rng` es el flujo del tartamudeo, que solo se usa
    /// con tartamudeo.
    #[allow(clippy::too_many_arguments)]
    pub fn write_pairs(
        &self,
        rng: &mut impl WordSource,
        stutter_rng: &mut impl WordSource,
        name: &str,
        pairs: u64,
        r1: &mut impl Write,
        r2: &mut impl Write,
    ) -> io::Result<ReadStats> {
        let mut stats = ReadStats::default();
        if pairs == 0 || !self.can_sample() {
            return Ok(stats);
        }
        let total = *self.cumulative.last().expect("non-empty");
        let length = self.read_length;
        let mut record = Vec::with_capacity(2 * length + 128);
        let mut mate = [Vec::with_capacity(length), Vec::with_capacity(length)];
        for pair in 1..=pairs {
            let target = open_unit(rng) * total;
            let slot = self
                .cumulative
                .partition_point(|cumulative| *cumulative <= target)
                .min(self.cumulative.len() - 1);
            let insert = self.min_insert + slot;
            let prefix = &self.starts[slot];
            let drawn = uniform_below(rng, *prefix.last().expect("templates"));
            let index = prefix.partition_point(|cumulative| *cumulative <= drawn);
            let start = (drawn - if index == 0 { 0 } else { prefix[index - 1] }) as usize;
            let template = &self.templates[index];
            let fragment = &template.bases[start..start + insert];
            let stuttered = self.stutter.and_then(|model| {
                stutter_fragment(
                    model,
                    stutter_rng,
                    fragment,
                    start,
                    template.tracts,
                    length,
                    &mut stats.stutter,
                )
            });
            let molecule: &[u8] = stuttered.as_deref().unwrap_or(fragment);
            let forward = uniform_below(rng, 2) == 0;
            let left = (start + 1, &molecule[..length]);
            let right = (
                start + insert - length + 1,
                &molecule[molecule.len() - length..],
            );
            // R1 lee la hebra de la que sale el fragmento desde su extremo 5'.
            let (first, second) = if forward {
                (left, right)
            } else {
                (right, left)
            };
            mate[0].clear();
            mate[1].clear();
            if forward {
                mate[0].extend_from_slice(first.1);
                reverse_complement_into(second.1, &mut mate[1]);
            } else {
                reverse_complement_into(first.1, &mut mate[0]);
                mate[1].extend_from_slice(second.1);
            }
            let (s1, s2) = if forward { ('+', '-') } else { ('-', '+') };
            let header = format!(
                "@{name}:{}:{}:{}:{s1}:{}:{s2}:{pair}\n",
                template.copy, template.sequence, first.0, second.0
            );
            for (which, out) in [(0_usize, &mut *r1 as &mut dyn Write), (1, &mut *r2)] {
                record.clear();
                record.extend_from_slice(header.as_bytes());
                stats.errors += self.observe(rng, which, &mut mate[which]);
                record.extend_from_slice(&mate[which]);
                record.extend_from_slice(b"\n+\n");
                for (base, phred) in mate[which].iter().zip(&self.qualities[which]) {
                    record.push(if *base == b'N' { 33 } else { phred + 33 });
                }
                record.push(b'\n');
                out.write_all(&record)?;
            }
            stats.pairs += 1;
            stats.bases += 2 * length as u64;
        }
        Ok(stats)
    }

    /// Aplica los errores de secuenciación a una compañera; devuelve cuántos.
    fn observe(&self, rng: &mut impl WordSource, which: usize, bases: &mut [u8]) -> u64 {
        if !self.errors {
            return 0;
        }
        let mut errors = 0;
        for (base, threshold) in bases.iter_mut().zip(&self.thresholds[which]) {
            if *base == b'N' {
                continue;
            }
            let numerator = (rng.next_word() >> 11) as f64;
            if numerator < *threshold {
                let others: [u8; 3] = match *base {
                    b'A' => *b"CGT",
                    b'C' => *b"AGT",
                    b'G' => *b"ACT",
                    _ => *b"ACG",
                };
                *base = others[uniform_below(rng, 3) as usize];
                errors += 1;
            }
        }
        errors
    }
}

/// Probabilidad de cada longitud de `min` a `max` del normal redondeado: la
/// masa de `[L − 0,5, L + 0,5)`, calculada por la cola más cercana para no
/// perderla por cancelación. Si todo el intervalo queda tan lejos que la masa
/// no se puede representar, se concentra en la cota más cercana a la media,
/// que es el límite de la distribución truncada.
fn insert_probabilities(insert: InsertModel) -> Vec<f64> {
    let scale = insert.sd * std::f64::consts::SQRT_2;
    let probabilities: Vec<f64> = (insert.min..=insert.max)
        .map(|length| {
            let low = (length as f64 - 0.5 - insert.mean) / scale;
            let high = (length as f64 + 0.5 - insert.mean) / scale;
            if low > 0.0 {
                0.5 * (libm::erfc(low) - libm::erfc(high))
            } else {
                0.5 * (libm::erfc(-high) - libm::erfc(-low))
            }
        })
        .collect();
    if probabilities.iter().any(|p| *p > 0.0) {
        return probabilities;
    }
    let mut concentrated = vec![0.0; probabilities.len()];
    let nearest = if insert.mean <= insert.min as f64 {
        0
    } else {
        concentrated.len() - 1
    };
    concentrated[nearest] = 1.0;
    concentrated
}

/// Pares que corresponden a una cobertura media: `cobertura × longitud
/// haploide / (2 × longitud de lectura)`, redondeado.
#[must_use]
pub fn pair_count(coverage: f64, haploid_length: u64, read_length: usize) -> u64 {
    (coverage * haploid_length as f64 / (2 * read_length) as f64).round() as u64
}

fn reverse_complement_into(bases: &[u8], out: &mut Vec<u8>) {
    out.extend(bases.iter().rev().map(|base| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => *other,
    }));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::RootSeed;
    use crate::rng::tests::Scripted;
    use crate::stutter::{StutterModel, TractSpan};

    #[test]
    fn the_bundled_profile_matches_the_specification() {
        let profile = ReadProfile::pe150();
        assert_eq!(profile.read_length, 150);
        assert_eq!(profile.max_read_length(), 150);
        assert_eq!(
            profile.insert,
            InsertModel {
                mean: 350.0,
                sd: 20.0,
                min: 250,
                max: 450
            }
        );
        assert_eq!(phred_at(&profile.r1, 1), Some(36));
        assert_eq!(phred_at(&profile.r1, 150), Some(28));
        assert_eq!(phred_at(&profile.r2, 150), Some(25));
        // 36 + (32 − 36) × 45/90 = 34.
        assert_eq!(phred_at(&profile.r1, 56), Some(34));
    }

    fn parse_name(name: &str) -> (usize, usize, char, usize, char) {
        let fields: Vec<&str> = name.trim_start_matches('@').split(':').collect();
        (
            fields[1].parse().unwrap(),
            fields[3].parse().unwrap(),
            fields[4].chars().next().unwrap(),
            fields[5].parse().unwrap(),
            fields[6].chars().next().unwrap(),
        )
    }

    fn reverse_complement(bases: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        reverse_complement_into(bases, &mut out);
        out
    }

    /// Sin errores, cada lectura es un trozo exacto del haplotipo que dice su
    /// nombre, en la hebra que dice.
    #[test]
    fn without_errors_every_read_is_an_exact_slice_of_its_haplotype() {
        let seed = RootSeed::from_bytes([11; 32]);
        let mut rng = seed.stream("bases", &[]);
        let copies: Vec<Vec<u8>> = (0..2)
            .map(|_| {
                (0..3000)
                    .map(|_| b"ACGT"[uniform_below(&mut rng, 4) as usize])
                    .collect()
            })
            .collect();
        let templates: Vec<Template<'_>> = copies
            .iter()
            .enumerate()
            .map(|(copy, bases)| Template {
                copy: copy + 1,
                sequence: "chr1",
                bases,
                tracts: &[],
            })
            .collect();
        let profile = ReadProfile::pe150();
        let sampler = PairSampler::new(&profile, false, None, &templates);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut seed.stream("reads", &[]),
                &mut Scripted::new(&[]),
                "I1",
                500,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        assert_eq!(stats.pairs, 500);
        assert_eq!(stats.errors, 0);
        let (r1, r2) = (
            String::from_utf8(r1).unwrap(),
            String::from_utf8(r2).unwrap(),
        );
        let (l1, l2): (Vec<&str>, Vec<&str>) = (r1.lines().collect(), r2.lines().collect());
        let mut strands = [0, 0];
        let mut inserts = Vec::new();
        for record in 0..500 {
            let name = l1[4 * record];
            assert_eq!(name, l2[4 * record]);
            let (copy, s1, d1, s2, d2) = parse_name(name);
            let haplotype = &copies[copy - 1];
            for (read, start, strand) in
                [(l1[4 * record + 1], s1, d1), (l2[4 * record + 1], s2, d2)]
            {
                let slice = &haplotype[start - 1..start - 1 + 150];
                let expected = if strand == '+' {
                    slice.to_vec()
                } else {
                    reverse_complement(slice)
                };
                assert_eq!(read.as_bytes(), expected, "{name}");
            }
            assert_ne!(d1, d2);
            strands[usize::from(d1 == '-')] += 1;
            inserts.push(s1.max(s2) + 150 - s1.min(s2));
            assert_eq!(l1[4 * record + 3].len(), 150);
        }
        assert!(strands[0] > 200 && strands[1] > 200, "{strands:?}");
        let mean = inserts.iter().sum::<usize>() as f64 / inserts.len() as f64;
        assert!((mean - 350.0).abs() < 3.0, "{mean}");
        assert!(inserts.iter().all(|i| (250..=450).contains(i)));
    }

    /// Caso límite 41: una N de la plantilla sale como `N` con calidad 0 y el
    /// modelo de error no crea N.
    #[test]
    fn template_n_is_emitted_with_quality_zero_and_errors_never_create_n() {
        let bases = [b'N'; 400]
            .iter()
            .chain([b'A'; 400].iter())
            .copied()
            .collect::<Vec<_>>();
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let mut profile = ReadProfile::pe150();
        // Una curva de calidad 3 da un error por cada dos bases: muchos.
        for segment in profile.r1.iter_mut().chain(profile.r2.iter_mut()) {
            segment.first_phred = 3;
            segment.last_phred = 3;
        }
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut RootSeed::from_bytes([1; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                "I",
                300,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        assert!(stats.errors > 10_000, "{stats:?}");
        // Cada base de cada lectura se compara con la de la plantilla en la
        // posición que dice el nombre: N si y solo si la plantilla tiene N, y
        // entonces con calidad 0 (`!`). Muere si el modelo de error toca una
        // N o si la N sale con la calidad de la curva.
        let mut n_seen = 0;
        for (text, mate) in [(r1, 0), (r2, 1)] {
            let text = String::from_utf8(text).unwrap();
            let lines: Vec<&str> = text.lines().collect();
            for record in lines.chunks(4) {
                let (sequence, quality) = (record[1].as_bytes(), record[3].as_bytes());
                let (_, s1, d1, s2, d2) = parse_name(record[0]);
                let (start, strand) = if mate == 0 { (s1, d1) } else { (s2, d2) };
                let slice = &bases[start - 1..start - 1 + 150];
                let template: Vec<u8> = if strand == '+' {
                    slice.to_vec()
                } else {
                    reverse_complement(slice)
                };
                for ((base, phred), expected) in sequence.iter().zip(quality).zip(&template) {
                    assert_eq!(*base == b'N', *expected == b'N', "{}", record[0]);
                    assert_eq!(*phred == b'!', *expected == b'N', "{}", record[0]);
                    n_seen += usize::from(*base == b'N');
                }
            }
        }
        assert!(n_seen > 1000);
        // Las N de las lecturas son exactamente las de la plantilla: con
        // errores en la mitad de las bases A, ninguna se vuelve N.
        let only_a = [b'A'; 800];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &only_a,
            tracts: &[],
        }];
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let mut r1 = Vec::new();
        sampler
            .write_pairs(
                &mut RootSeed::from_bytes([2; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                "I",
                200,
                &mut r1,
                &mut io::sink(),
            )
            .unwrap();
        let text = String::from_utf8(r1).unwrap();
        assert!(
            text.lines()
                .skip(1)
                .step_by(4)
                .all(|read| !read.contains('N'))
        );
    }

    /// Caso límite 40: una plantilla más corta que el inserto mínimo no da
    /// lecturas ni detiene nada.
    #[test]
    fn a_template_shorter_than_the_minimum_insert_gives_no_pairs() {
        let short = [b'A'; 249];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &short,
            tracts: &[],
        }];
        let sampler = PairSampler::new(&ReadProfile::pe150(), true, None, &templates);
        assert!(!sampler.can_sample());
        let stats = sampler
            .write_pairs(
                &mut RootSeed::from_bytes([2; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                "I",
                10,
                &mut io::sink(),
                &mut io::sink(),
            )
            .unwrap();
        assert_eq!(stats, ReadStats::default());
    }

    /// Caso límite 42: un inserto truncado cerca del mínimo se sortea sin
    /// rechazo. Con media 250, desviación 1 y mínimo 300 un muestreador por
    /// rechazo necesitaría del orden de 10^500 intentos por pareja; aquí cada
    /// pareja consume un número fijo de palabras (inserto, posición, hebra:
    /// tres con estos tamaños, sin errores).
    #[test]
    fn a_truncated_insert_far_in_the_tail_is_sampled_without_rejection() {
        let bases = [b'C'; 1000];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let mut profile = ReadProfile::pe150();
        profile.insert = InsertModel {
            mean: 250.0,
            sd: 1.0,
            min: 300,
            max: 310,
        };
        struct Counting<'a>(crate::rng::LocalRng, &'a mut u64);
        impl WordSource for Counting<'_> {
            fn next_word(&mut self) -> u64 {
                *self.1 += 1;
                self.0.next_word()
            }
        }
        let mut consumed = 0;
        let sampler = PairSampler::new(&profile, false, None, &templates);
        let mut r1 = Vec::new();
        let mut rng = Counting(
            RootSeed::from_bytes([3; 32]).stream("r", &[]),
            &mut consumed,
        );
        let stats = sampler
            .write_pairs(
                &mut rng,
                &mut Scripted::new(&[]),
                "I",
                100,
                &mut r1,
                &mut io::sink(),
            )
            .unwrap();
        assert_eq!(stats.pairs, 100);
        assert!(consumed <= 100 * 3 + 5, "{consumed}");
        let text = String::from_utf8(r1).unwrap();
        for name in text.lines().step_by(4) {
            let (_, s1, _, s2, _) = parse_name(name);
            let insert = s1.max(s2) + 150 - s1.min(s2);
            assert!((300..=310).contains(&insert), "{insert}");
        }
    }

    #[test]
    fn realized_error_rate_follows_the_quality_curve() {
        let bases = [b'G'; 5000];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &[],
        }];
        let profile = ReadProfile::pe150();
        let sampler = PairSampler::new(&profile, true, None, &templates);
        let stats = sampler
            .write_pairs(
                &mut RootSeed::from_bytes([4; 32]).stream("r", &[]),
                &mut Scripted::new(&[]),
                "I",
                20_000,
                &mut io::sink(),
                &mut io::sink(),
            )
            .unwrap();
        let expected: f64 = (1..=150)
            .map(|cycle| {
                libm::pow(
                    10.0,
                    -f64::from(phred_at(&profile.r1, cycle).unwrap()) / 10.0,
                ) + libm::pow(
                    10.0,
                    -f64::from(phred_at(&profile.r2, cycle).unwrap()) / 10.0,
                )
            })
            .sum::<f64>()
            * 20_000.0;
        let ratio = stats.errors as f64 / expected;
        assert!((ratio - 1.0).abs() < 0.03, "{ratio}");
    }

    /// Caso límite 43: **R1 y R2 ven las mismas unidades**. Con inserto fijo
    /// de 200, lecturas de 150 y un `(CAG)×20` en las bases 60..120, las dos
    /// lecturas cubren el tracto entero; con tasa 1 y los cuatro pasos con
    /// peso, cada molécula resbala, y las dos lecturas muestran el mismo
    /// número de unidades. Muere contra la variante que tartamudea cada
    /// lectura por separado.
    #[test]
    fn both_mates_show_the_same_stuttered_units() {
        let mut bases = b"T".repeat(60);
        bases.extend_from_slice(&b"CAG".repeat(20));
        bases.extend_from_slice(&b"T".repeat(80));
        let tracts = [TractSpan {
            start: 60,
            end: 120,
            motif: b"CAG",
        }];
        let templates = [Template {
            copy: 1,
            sequence: "s",
            bases: &bases,
            tracts: &tracts,
        }];
        let mut profile = ReadProfile::pe150();
        profile.insert = InsertModel {
            mean: 200.0,
            sd: 1.0,
            min: 200,
            max: 200,
        };
        let model = StutterModel {
            rates: [1.0; 6],
            step_weights: [1.0, 1.0, 1.0, 1.0],
        };
        let sampler = PairSampler::new(&profile, false, Some(&model), &templates);
        let seed = RootSeed::from_bytes([62; 32]);
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        let stats = sampler
            .write_pairs(
                &mut seed.stream("reads", &[]),
                &mut seed.stream("stutter", &[]),
                "I",
                400,
                &mut r1,
                &mut r2,
            )
            .unwrap();
        assert_eq!(stats.stutter.applied, 400);
        let (r1, r2) = (
            String::from_utf8(r1).unwrap(),
            String::from_utf8(r2).unwrap(),
        );
        let units = |read: &str, forward: bool| {
            let read = if forward {
                read.as_bytes().to_vec()
            } else {
                reverse_complement(read.as_bytes())
            };
            crate::stutter::longest_run(&read, b"CAG").unwrap().1
        };
        let mut seen = std::collections::BTreeSet::new();
        let (l1, l2): (Vec<&str>, Vec<&str>) = (r1.lines().collect(), r2.lines().collect());
        for record in (0..l1.len()).step_by(4) {
            let (_, _, strand, _, _) = parse_name(l1[record]);
            let forward = strand == '+';
            let one = units(l1[record + 1], forward);
            let two = units(l2[record + 1], !forward);
            assert_eq!(one, two, "{}", l1[record]);
            seen.insert(one);
        }
        assert_eq!(seen.into_iter().collect::<Vec<_>>(), [17, 18, 19, 21]);
    }

    /// **Tasa de tartamudeo realizada, con semilla fija** (regresión de la
    /// entrega 2): una plantilla de 450 bases con un tracto en medio que todo
    /// inserto contiene entero; con la columna sin PCR, un `A×20` (por encima
    /// del tramo medido: factor 1) resbala en el 2,7 % de las moléculas y un
    /// `(CA)×20` en el 1,1 %. Los recuentos con esta semilla se anotan
    /// exactos: cambian si cambia el modelo o su consumo de azar; y caen a
    /// menos de 4 desviaciones de la tasa pedida.
    #[test]
    fn realized_stutter_rate_with_a_fixed_seed() {
        let mut realized = Vec::new();
        for (core, expected) in [(b"A".repeat(20), 0.027), (b"CA".repeat(20), 0.011)] {
            let mut bases = b"GTCGTG".repeat(34)[..200].to_vec();
            bases.extend_from_slice(&core);
            bases.extend_from_slice(&b"TGCGTG".repeat(50)[..450 - bases.len()]);
            let motif = &core[..core.len() / 20];
            let tracts = [TractSpan {
                start: 200,
                end: 200 + core.len(),
                motif,
            }];
            let templates = [Template {
                copy: 1,
                sequence: "s",
                bases: &bases,
                tracts: &tracts,
            }];
            let model = StutterModel {
                rates: crate::stutter::PCR_FREE_RATES,
                step_weights: [0.05, 0.15, 0.6, 0.2],
            };
            let sampler = PairSampler::new(&ReadProfile::pe150(), false, Some(&model), &templates);
            let seed = RootSeed::from_bytes([61; 32]);
            let pairs = 100_000;
            let stats = sampler
                .write_pairs(
                    &mut seed.stream("reads", &[]),
                    &mut seed.stream("stutter", &[]),
                    "I",
                    pairs,
                    &mut io::sink(),
                    &mut io::sink(),
                )
                .unwrap();
            assert_eq!(stats.stutter.evaluated, pairs);
            let sigma = (pairs as f64 * expected * (1.0 - expected)).sqrt();
            let mean = pairs as f64 * expected;
            assert!(
                (stats.stutter.applied as f64 - mean).abs() < 4.0 * sigma,
                "{} vs {mean}",
                stats.stutter.applied
            );
            realized.push(stats.stutter.applied);
        }
        assert_eq!(realized, [2768, 1144]);
    }

    #[test]
    fn pair_count_rounds_the_requested_coverage() {
        assert_eq!(pair_count(30.0, 1_000_000, 150), 100_000);
        assert_eq!(pair_count(0.0, 1_000_000, 150), 0);
        assert_eq!(pair_count(1.0, 450, 150), 2);
    }
}
