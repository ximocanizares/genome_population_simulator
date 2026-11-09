//! **Plantado de microsatélites al azar** en la referencia simulada
//! (F1-REF-04; trasplante de `src/repeat_planting.rs` de la etiqueta
//! `v0.2.0-alfa-f5`, algoritmo de DTC-108).
//!
//! 1. En cada secuencia de longitud `L` se plantan `k = ⌊D × L / 10⁶ + ½⌋`
//!    tractos, con `D` la suma de las densidades por Mb de la tabla (en `f64`;
//!    el programa viejo lo hacía en decimal exacto para un juez que aquí no
//!    existe).
//! 2. La secuencia se parte en `k` ventanas `[⌊j·L/k⌋, ⌊(j+1)·L/k⌋)` y cada
//!    una recibe un tracto puro con un margen de `g = 10` bases a cada lado:
//!    dos plantados nunca se tocan y ninguno toca el borde.
//! 3. En cada ventana, con su propia subsemilla (ámbito `planting`, secuencia
//!    e inicio de la ventana en base 1) y en este orden: motivo (por las
//!    densidades), hebra (al 50 %), copias extra (geométrica de la media
//!    pedida, truncada en el tope) e inicio (uniforme entre los que dejan el
//!    tracto entero con su margen).
//!
//! Las copias son el suelo de la detección para su longitud de motivo más las
//! extra; el tope es el menor entre el de la detección y lo que cabe en la
//! ventana más corta. Si para algún motivo el suelo no cabe, la configuración
//! se rechaza antes de simular: o cabe siempre o no cabe nunca.
//!
//! El plantado sobrescribe la referencia ya simulada, de modo que el resto de
//! sus bases no cambia y la detección corre después sobre la referencia final
//! (caso límite 34). Un plantado puede fundirse con bases vecinas que
//! continúan su motivo, o quedarse sin detectar; no se reintenta: se publica
//! en `scenario.json` (caso límite 33).

use crate::detection::{Criteria, MOTIF_LENGTHS, Tract, is_primitive, is_rotation};
use crate::reference::Reference;
use crate::rng::{RootSeed, bernoulli, categorical, uniform_below};

/// Margen fijo, en bases, a cada lado de un tracto dentro de su ventana.
pub const PLANTING_MARGIN: usize = 10;

/// Una fila de la tabla de motivos.
#[derive(Clone, Debug, PartialEq)]
pub struct PlantedMotif {
    pub motif: Vec<u8>,
    pub per_mb: f64,
    pub mean_extra_copies: f64,
}

/// Un tracto plantado: el motivo tal como quedó (con la hebra) y sus copias.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlantedTract {
    pub seq: usize,
    pub start: usize,
    pub motif: Vec<u8>,
    pub copies: usize,
}

impl PlantedTract {
    #[must_use]
    pub fn end(&self) -> usize {
        self.start + self.copies * self.motif.len()
    }
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// La clase de un motivo salvo rotación y complemento inverso.
fn motif_class(motif: &[u8]) -> Vec<u8> {
    [motif.to_vec(), reverse_complement(motif)]
        .into_iter()
        .flat_map(|strand| {
            (0..strand.len())
                .map(|shift| {
                    let mut rotated = strand[shift..].to_vec();
                    rotated.extend_from_slice(&strand[..shift]);
                    rotated
                })
                .collect::<Vec<_>>()
        })
        .min()
        .unwrap_or_default()
}

/// Valida la tabla: al menos una fila; motivos de 1 a 6 bases A/C/G/T,
/// primitivos y distintos salvo rotación o complemento inverso; densidad
/// finita y positiva; media de copias extra finita y no negativa.
pub fn check_table(motifs: &[PlantedMotif]) -> Result<(), String> {
    if motifs.is_empty() {
        return Err("[[microsatellites.planted]] necesita al menos un motivo".to_owned());
    }
    let mut classes: Vec<Vec<u8>> = Vec::new();
    for row in motifs {
        let text = String::from_utf8_lossy(&row.motif).into_owned();
        if row.motif.is_empty()
            || row.motif.len() > MOTIF_LENGTHS
            || !row
                .motif
                .iter()
                .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        {
            return Err(format!(
                "[[microsatellites.planted]]: el motivo «{text}» debe tener de 1 a 6 bases A, C, G o T"
            ));
        }
        if !is_primitive(&row.motif) {
            return Err(format!(
                "[[microsatellites.planted]]: el motivo «{text}» no es primitivo (repite uno más corto)"
            ));
        }
        let class = motif_class(&row.motif);
        if classes.contains(&class) {
            return Err(format!(
                "[[microsatellites.planted]]: el motivo «{text}» repite otro de la tabla salvo \
                 rotación o complemento inverso"
            ));
        }
        classes.push(class);
        if !row.per_mb.is_finite() || row.per_mb <= 0.0 {
            return Err(format!(
                "[[microsatellites.planted]]: per_mb de «{text}» debe ser finito y mayor que 0"
            ));
        }
        if !row.mean_extra_copies.is_finite() || row.mean_extra_copies < 0.0 {
            return Err(format!(
                "[[microsatellites.planted]]: mean_extra_copies de «{text}» debe ser finito y no \
                 negativo"
            ));
        }
    }
    Ok(())
}

/// `k = ⌊D × L / 10⁶ + ½⌋`.
#[must_use]
pub fn tract_count(motifs: &[PlantedMotif], length: usize) -> usize {
    let density: f64 = motifs.iter().map(|row| row.per_mb).sum();
    (density * length as f64 / 1e6 + 0.5).floor() as usize
}

/// El número de tractos y el tope de copias de cada motivo en una secuencia
/// de longitud `length`; rechaza si el suelo de algún motivo no cabe.
pub fn layout(
    motifs: &[PlantedMotif],
    criteria: &Criteria,
    sequence: &str,
    length: usize,
) -> Result<(usize, Vec<usize>), String> {
    let count = tract_count(motifs, length);
    if count == 0 {
        return Ok((0, Vec::new()));
    }
    let shortest = length / count;
    let usable = shortest.saturating_sub(2 * PLANTING_MARGIN);
    let mut caps = Vec::with_capacity(motifs.len());
    for row in motifs {
        let floor = criteria.min_copies[row.motif.len() - 1];
        let cap = criteria.max_units.min(usable / row.motif.len());
        if floor > cap {
            return Err(format!(
                "[[microsatellites.planted]]: el motivo «{}» no cabe en la secuencia «{sequence}» \
                 ({length} pb): con {count} ventanas, la más corta de {shortest} bases deja sitio \
                 para {cap} copias con {PLANTING_MARGIN} bases de margen a cada lado, y el mínimo \
                 de la detección es {floor}; baje la densidad o el mínimo de copias",
                String::from_utf8_lossy(&row.motif)
            ));
        }
        caps.push(cap);
    }
    Ok((count, caps))
}

/// Pesos de las copias extra: `p (1 − p)^x` para `x` de 0 a `span`, con
/// `p = 1 / (1 + media)`: la geométrica de esa media truncada en el tope.
#[must_use]
pub fn extra_copy_weights(mean: f64, span: usize) -> Vec<f64> {
    let p = 1.0 / (1.0 + mean);
    let mut weights = Vec::with_capacity(span + 1);
    let mut weight = p;
    for _ in 0..=span {
        weights.push(weight);
        weight *= 1.0 - p;
    }
    weights
}

/// Planta los tractos en la referencia simulada y los devuelve en orden.
pub fn plant(
    reference: &mut Reference,
    motifs: &[PlantedMotif],
    criteria: &Criteria,
    seed: RootSeed,
) -> Result<Vec<PlantedTract>, String> {
    let motif_weights: Vec<f64> = motifs.iter().map(|row| row.per_mb).collect();
    let mut planted = Vec::new();
    for (seq, sequence) in reference.sequences.iter_mut().enumerate() {
        let length = sequence.bases.len();
        let (count, caps) = layout(motifs, criteria, &sequence.id, length)?;
        let extra_weights: Vec<Vec<f64>> = motifs
            .iter()
            .zip(&caps)
            .map(|(row, cap)| {
                extra_copy_weights(
                    row.mean_extra_copies,
                    cap - criteria.min_copies[row.motif.len() - 1],
                )
            })
            .collect();
        for window in 0..count {
            let window_start = window * length / count;
            let window_end = (window + 1) * length / count;
            let start_text = (window_start + 1).to_string();
            let mut rng = seed.stream("planting", &[&sequence.id, &start_text]);
            let index = categorical(&mut rng, &motif_weights);
            let row = &motifs[index];
            let reverse = bernoulli(&mut rng, 0.5);
            let extra = categorical(&mut rng, &extra_weights[index]);
            let copies = criteria.min_copies[row.motif.len() - 1] + extra;
            let tract_length = copies * row.motif.len();
            let room = window_end - window_start - 2 * PLANTING_MARGIN - tract_length;
            let offset = uniform_below(&mut rng, room as u64 + 1) as usize;
            let motif = if reverse {
                reverse_complement(&row.motif)
            } else {
                row.motif.clone()
            };
            let start = window_start + PLANTING_MARGIN + offset;
            for (slot, base) in sequence.bases[start..start + tract_length]
                .iter_mut()
                .zip(motif.iter().cycle())
            {
                *slot = *base;
            }
            planted.push(PlantedTract {
                seq,
                start,
                motif,
                copies,
            });
        }
    }
    Ok(planted)
}

/// Los plantados que ningún tracto detectado cubre: un detectado que los
/// solapa con un motivo que es rotación del plantado.
#[must_use]
pub fn undetected<'a>(planted: &'a [PlantedTract], detected: &[Tract]) -> Vec<&'a PlantedTract> {
    planted
        .iter()
        .filter(|tract| {
            let first = detected.partition_point(|d| (d.seq, d.end) <= (tract.seq, tract.start));
            !detected[first..]
                .iter()
                .take_while(|d| d.seq == tract.seq && d.start < tract.end())
                .any(|d| is_rotation(&d.motif, &tract.motif))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detection::detect;
    use crate::reference::normalize_composition;

    fn row(motif: &str, per_mb: f64, mean: f64) -> PlantedMotif {
        PlantedMotif {
            motif: motif.as_bytes().to_vec(),
            per_mb,
            mean_extra_copies: mean,
        }
    }

    #[test]
    fn invalid_tables_are_rejected() {
        assert!(check_table(&[]).is_err());
        assert!(check_table(&[row("AA", 1.0, 1.0)]).is_err());
        assert!(check_table(&[row("ACGTACG", 1.0, 1.0)]).is_err());
        assert!(check_table(&[row("AN", 1.0, 1.0)]).is_err());
        assert!(check_table(&[row("CA", 0.0, 1.0)]).is_err());
        assert!(check_table(&[row("CA", 1.0, -1.0)]).is_err());
        // AC es rotación de CA y TG su complemento inverso.
        assert!(check_table(&[row("CA", 1.0, 1.0), row("AC", 1.0, 1.0)]).is_err());
        assert!(check_table(&[row("CA", 1.0, 1.0), row("TG", 1.0, 1.0)]).is_err());
        assert!(check_table(&[row("CA", 1.0, 1.0), row("A", 1.0, 1.0)]).is_ok());
    }

    /// Viabilidad antes de simular: 5000 tractos por Mb en 10 kb son 50
    /// ventanas de 200 bases, donde caben 90 copias de `CA` con su margen (y
    /// 200, el tope, de `A` con ventanas de 1000); a 100 000 por Mb son
    /// ventanas de 10 bases y no cabe nada.
    #[test]
    fn an_infeasible_density_is_rejected_before_simulating() {
        let criteria = Criteria::default();
        let (count, caps) = layout(&[row("CA", 5000.0, 1.0)], &criteria, "s", 10_000).unwrap();
        assert_eq!((count, caps), (50, vec![90]));
        let (count, caps) = layout(&[row("A", 1000.0, 1.0)], &criteria, "s", 10_000).unwrap();
        assert_eq!((count, caps), (10, vec![200]));
        let error = layout(&[row("CA", 100_000.0, 1.0)], &criteria, "s", 10_000).unwrap_err();
        assert!(error.contains("no cabe"), "{error}");
        // Con densidad baja y secuencia corta, k redondea a 0.
        assert_eq!(
            layout(&[row("CA", 1.0, 1.0)], &criteria, "s", 1000)
                .unwrap()
                .0,
            0
        );
    }

    fn simulated(length: usize, seed: RootSeed) -> Reference {
        let composition = normalize_composition([0.25; 4]).unwrap();
        Reference::simulate(seed, &[("chr1".to_owned(), length)], composition)
    }

    /// Caso límite 34: los tractos plantados están en la referencia antes de
    /// detectar, y la detección sobre la referencia final los encuentra. Cada
    /// uno queda en su ventana con su margen, con el suelo de copias como
    /// mínimo y el motivo de la tabla o su complemento inverso.
    #[test]
    fn planted_tracts_are_in_the_reference_and_are_detected() {
        let seed = RootSeed::from_bytes([31; 32]);
        let mut reference = simulated(200_000, seed);
        let before = reference.clone();
        let motifs = [
            row("A", 300.0, 1.0),
            row("CA", 150.0, 4.0),
            row("AAT", 50.0, 2.0),
        ];
        let criteria = Criteria::default();
        let planted = plant(&mut reference, &motifs, &criteria, seed).unwrap();
        assert_eq!(planted.len(), 100);
        let bases = &reference.sequences[0].bases;
        let mut changed_outside = 0;
        for (index, tract) in planted.iter().enumerate() {
            let window_start = index * 200_000 / 100;
            let window_end = (index + 1) * 200_000 / 100;
            assert!(tract.start >= window_start + PLANTING_MARGIN);
            assert!(tract.end() + PLANTING_MARGIN <= window_end);
            let floor = criteria.min_copies[tract.motif.len() - 1];
            assert!(tract.copies >= floor, "{tract:?}");
            let expected: Vec<u8> = tract
                .motif
                .iter()
                .copied()
                .cycle()
                .take(tract.end() - tract.start)
                .collect();
            assert_eq!(&bases[tract.start..tract.end()], expected.as_slice());
            let in_table = motifs.iter().any(|row| {
                row.motif == tract.motif || reverse_complement(&row.motif) == tract.motif
            });
            assert!(in_table, "{tract:?}");
            if index > 0 {
                changed_outside += bases[planted[index - 1].end()..tract.start]
                    .iter()
                    .zip(&before.sequences[0].bases[planted[index - 1].end()..tract.start])
                    .filter(|(a, b)| a != b)
                    .count();
            }
        }
        assert_eq!(changed_outside, 0, "only the tracts are overwritten");
        let detected = detect(&reference, &criteria);
        assert!(undetected(&planted, &detected).is_empty());
        // Sin plantar, la referencia azarosa tiene muchos menos.
        assert!(detect(&before, &criteria).len() < 40);
    }

    /// Las copias extra siguen la geométrica truncada pedida: con media 3 y
    /// mucho tope, la media realizada de las extra se acerca a 3.
    #[test]
    fn extra_copies_follow_the_requested_mean() {
        let seed = RootSeed::from_bytes([32; 32]);
        let mut reference = simulated(1_000_000, seed);
        let criteria = Criteria::default();
        let planted = plant(&mut reference, &[row("CA", 2000.0, 3.0)], &criteria, seed).unwrap();
        assert_eq!(planted.len(), 2000);
        let mean = planted.iter().map(|t| (t.copies - 6) as f64).sum::<f64>() / 2000.0;
        assert!((mean - 3.0).abs() < 0.25, "{mean}");
        let reverse = planted.iter().filter(|t| t.motif == b"TG").count();
        assert!((800..1200).contains(&reverse), "{reverse}");
    }

    /// Caso límite 33: un plantado que se funde con bases vecinas que
    /// continúan su motivo sigue cubierto por el detectado (más largo); uno
    /// pegado a una N no se detecta y queda en la lista de no detectados, sin
    /// detener nada.
    #[test]
    fn fused_planted_tracts_are_covered_and_undetected_ones_are_listed() {
        let mut bases = b"GT".to_vec();
        bases.extend_from_slice(&b"CA".repeat(9)); // vecino que continúa el motivo
        bases.extend_from_slice(&b"CA".repeat(6)); // plantado en 20..32
        bases.extend_from_slice(b"GGTTN");
        bases.extend_from_slice(&b"AC".repeat(7)); // plantado pegado a la N, 37..51
        bases.extend_from_slice(b"GT");
        let reference = crate::matrix::tests::reference_of(&bases);
        let planted = [
            PlantedTract {
                seq: 0,
                start: 20,
                motif: b"CA".to_vec(),
                copies: 6,
            },
            PlantedTract {
                seq: 0,
                start: 37,
                motif: b"AC".to_vec(),
                copies: 7,
            },
        ];
        let detected = detect(&reference, &Criteria::default());
        assert_eq!(detected.len(), 1, "{detected:?}");
        assert_eq!((detected[0].start, detected[0].end), (2, 32));
        let missing = undetected(&planted, &detected);
        assert_eq!(missing, [&planted[1]]);
    }

    /// El azar es por ventana (secuencia e inicio): cambiar la secuencia
    /// anterior (otra longitud, otros plantados) no cambia los plantados de
    /// la siguiente. Muere contra un flujo recorrido en orden de ventanas.
    #[test]
    fn planting_randomness_is_per_window() {
        let seed = RootSeed::from_bytes([33; 32]);
        let composition = normalize_composition([0.25; 4]).unwrap();
        let motifs = [row("A", 200.0, 1.0), row("CA", 100.0, 3.0)];
        let mut planted_b = Vec::new();
        for first_length in [50_000, 30_000] {
            let specs = [("a".to_owned(), first_length), ("b".to_owned(), 50_000)];
            let mut reference = Reference::simulate(seed, &specs, composition);
            let planted = plant(&mut reference, &motifs, &Criteria::default(), seed).unwrap();
            planted_b.push(
                planted
                    .into_iter()
                    .filter(|tract| tract.seq == 1)
                    .collect::<Vec<_>>(),
            );
        }
        assert_eq!(planted_b[0].len(), 15);
        assert_eq!(planted_b[0], planted_b[1]);
    }
}
