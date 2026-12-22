//! **Endogamia por individuo** (F1-IND-04 a F1-IND-06, entrega 7): la F de
//! cada individuo y sus tramos de homocigosis.
//!
//! **F por individuo.** Una población puede dar a sus individuos una F
//! propia, uniforme entre dos valores (con los dos iguales, fija). La F del
//! individuo **sustituye** a la de su población en todos sus loci, de la
//! matriz y de los microsatélites; sin ella vale la de la población. Sale de
//! un flujo por individuo (ámbito `inbreeding`), de modo que la verdad y los
//! haplotipos, que sortean cada uno por su lado, usan la misma.
//!
//! **Tramos de homocigosis** (`[roh]`, solo diploides), independientes de F:
//! por individuo, un número de tramos de Poisson, cada uno de longitud
//! uniforme entre un mínimo y un máximo, en una posición uniforme entre todas
//! las de todas las secuencias donde cabe entero; los que se solapan o se
//! tocan se funden, y el que no cabe en ninguna secuencia se cuenta. Sale de
//! un flujo por individuo (ámbito `roh`). Dentro de un tramo, la copia 2
//! copia a la 1 en lo **heredado**: los loci sorteados de la matriz y el
//! alelo sorteado de los microsatélites, cuando su registro (con su base de
//! anclaje) cae entero dentro. Se sortea como sin tramos y después se
//! sobrescribe ([`Runs::copy_matrix`], [`Runs::copy_repeat`]), de modo que
//! activar los tramos no cambia nada fuera. Lo suministrado, las variantes
//! privadas y los estructurales no se tocan (mutaciones posteriores al
//! antepasado común): se anulan después, como sin tramos.
//!
//! **Lista explícita** (F1-IND-07, entrega 11): un TSV con tramos concretos
//! por individuo ([`parse_list`]), en base 1 y cerrados, que se suman a los
//! sorteados y se funden con ellos ([`Runs::with_listed`]). Leerla no gasta
//! azar: los sorteados son los mismos con lista que sin ella.

use std::path::PathBuf;

use crate::config::Population;
use crate::matrix::{Draw, Matrix, Site};
use crate::microsatellite::Microsatellite;
use crate::reference::Reference;
use crate::rng::{RootSeed, WordSource, beta, linear_uniform, poisson, uniform_below};

/// La F propia de los individuos de una población (`individual_inbreeding`,
/// F1-IND-06 y F1-IND-07), que sustituye a la `inbreeding` de la población.
/// La configuración la valida antes de construirla.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum IndividualInbreeding {
    /// Uniforme en `[min, max)`, con `0 ≤ min ≤ max ≤ 1`; con `min = max`,
    /// esa F exacta, sin sorteo.
    Uniform { min: f64, max: f64 },
    /// Beta con esa media y esa desviación típica (desde la 0.9.0), con
    /// `0 < mean < 1`, `sd ≥ 0` y `sd² < mean × (1 − mean)`; con `sd = 0`,
    /// `mean` exacta, sin sorteo.
    Beta { mean: f64, sd: f64 },
}

impl IndividualInbreeding {
    /// Sortea una F de `rng`. Con `min = max`, o con una beta sin forma
    /// ([`beta_shape`] da `None`), no gasta azar.
    pub fn draw(self, rng: &mut impl WordSource) -> f64 {
        match self {
            Self::Uniform { min, max } if min == max => min,
            Self::Uniform { min, max } => linear_uniform(rng, min, max),
            Self::Beta { mean, sd } => match beta_shape(mean, sd) {
                None => mean,
                Some((a, b)) => beta(rng, a, b),
            },
        }
    }
}

/// **Paso de la media y la desviación a los parámetros de la beta**
/// (F1-IND-07): `ν = mean × (1 − mean) / sd² − 1`, `α = mean × ν` y
/// `β = (1 − mean) × ν`. Devuelve `None` si `α + β` no es finito: con
/// `sd = 0` (la F es `mean`, sin sorteo) y también si `sd` es tan pequeña
/// (por debajo de 10⁻¹⁵⁴, más o menos) que `ν` no cabe en un `f64`, donde la
/// beta ya no se distingue de `mean`. Con `sd² ≥ mean × (1 − mean)`, `α` y
/// `β` saldrían nulos o negativos: la configuración lo rechaza.
#[must_use]
pub fn beta_shape(mean: f64, sd: f64) -> Option<(f64, f64)> {
    let nu = mean * (1.0 - mean) / (sd * sd) - 1.0;
    let (alpha, beta) = (mean * nu, (1.0 - mean) * nu);
    (alpha + beta).is_finite().then_some((alpha, beta))
}

/// La F de un individuo: la suya si su población la da
/// ([`IndividualInbreeding`]), del flujo del individuo (ámbito
/// `inbreeding`), o, si no, la de su población.
#[must_use]
pub fn individual_inbreeding(seed: RootSeed, id: &str, population: &Population) -> f64 {
    match population.individual_inbreeding {
        None => population.inbreeding,
        Some(model) => model.draw(&mut seed.stream("inbreeding", &[id])),
    }
}

/// `[roh]`: lo sorteado, la lista explícita o las dos (F1-IND-07).
#[derive(Clone, Debug, PartialEq)]
pub struct RohConfig {
    /// Lo sorteado; `None` si solo hay lista (y entonces no se sortea nada
    /// ni se usa el flujo `roh`).
    pub draw: Option<RohDraw>,
    /// La lista explícita de tramos, ya resuelta contra la base.
    pub list: Option<PathBuf>,
}

/// Media de Poisson de tramos por individuo y longitudes, en pb.
#[derive(Clone, Debug, PartialEq)]
pub struct RohDraw {
    pub mean: f64,
    pub min_length: usize,
    pub max_length: usize,
}

/// Cabecera de la lista explícita de tramos.
pub const LIST_HEADER: &str = "individual\tsequence\tstart\tend";

/// Un tramo: `(secuencia, inicio, fin)`, base 0 y semiabierto.
pub type Span = (usize, usize, usize);

/// Los tramos de homocigosis de un individuo: `(secuencia, inicio, fin)`,
/// base 0 y semiabiertos, en orden y sin solaparse ni tocarse.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Runs {
    spans: Vec<Span>,
    /// Tramos sorteados y, de ellos, los que no cupieron en ninguna
    /// secuencia.
    pub drawn: u64,
    pub not_placed: u64,
    /// Filas de la lista explícita de este individuo, antes de fundir.
    pub listed: u64,
}

/// **Lee la lista explícita de tramos** (F1-IND-07): un TSV con
/// [`LIST_HEADER`] y una fila por tramo, con el inicio y el fin en base 1 y
/// cerrado. Devuelve los tramos de cada individuo (en el orden de
/// `individuals`), en base 0 y semiabiertos: `[start − 1, end)`. Los
/// errores llevan el número de línea; la ruta la pone el llamador.
pub fn parse_list(
    text: &str,
    reference: &Reference,
    individuals: &[String],
) -> Result<Vec<Vec<Span>>, String> {
    let mut lines = text.lines().enumerate();
    if lines
        .next()
        .map(|(_, header)| header.trim_end_matches('\r'))
        != Some(LIST_HEADER)
    {
        return Err(format!(
            "la primera línea de la lista de tramos debe ser «{}»",
            LIST_HEADER.replace('\t', "<tab>")
        ));
    }
    let mut listed = vec![Vec::new(); individuals.len()];
    for (index, raw) in lines {
        let line = raw.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let number = index + 1;
        let at = |detail: String| format!("línea {number} de la lista de tramos: {detail}");
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 4 {
            return Err(at("se esperan 4 columnas".to_owned()));
        }
        let column = individuals
            .iter()
            .position(|id| id == fields[0])
            .ok_or_else(|| {
                at(format!(
                    "el individuo «{}» no está en la configuración",
                    fields[0]
                ))
            })?;
        let seq = reference.index_of(fields[1]).ok_or_else(|| {
            at(format!(
                "la secuencia «{}» no está en la referencia",
                fields[1]
            ))
        })?;
        let number_of = |text: &str, what: &str| {
            text.parse::<usize>()
                .map_err(|_| at(format!("{what} «{text}» no es un número")))
        };
        let start = number_of(fields[2], "start")?;
        let end = number_of(fields[3], "end")?;
        let length = reference.sequences[seq].bases.len();
        if start == 0 || start > end || end > length {
            return Err(at(format!(
                "el tramo {start}-{end} está fuera de la secuencia «{}» (hace falta \
                 1 ≤ start ≤ end ≤ {length})",
                fields[1]
            )));
        }
        // Base 1 cerrado → base 0 semiabierto: el inicio baja una base y el
        // fin se queda donde está.
        listed[column].push((seq, start - 1, end));
    }
    Ok(listed)
}

/// Los tramos en orden, con los que se solapan **o se tocan** fundidos en
/// uno.
fn merged(mut spans: Vec<Span>) -> Vec<Span> {
    spans.sort_unstable();
    let mut merged: Vec<Span> = Vec::with_capacity(spans.len());
    for (seq, start, end) in spans {
        match merged.last_mut() {
            Some(last) if last.0 == seq && start <= last.2 => last.2 = last.2.max(end),
            _ => merged.push((seq, start, end)),
        }
    }
    merged
}

impl Runs {
    /// Sortea los tramos del individuo `id`.
    pub fn draw(
        config: &RohDraw,
        reference: &Reference,
        seed: RootSeed,
        id: &str,
    ) -> Result<Self, String> {
        let mut rng = seed.stream("roh", &[id]);
        let drawn = poisson(&mut rng, config.mean)?;
        let mut spans = Vec::new();
        let mut not_placed = 0;
        for _ in 0..drawn {
            let span = (config.max_length - config.min_length) as u64 + 1;
            let length = config.min_length + uniform_below(&mut rng, span) as usize;
            let starts = |bases: usize| (bases + 1).saturating_sub(length) as u64;
            let total: u64 = reference
                .sequences
                .iter()
                .map(|s| starts(s.bases.len()))
                .sum();
            if total == 0 {
                not_placed += 1;
                continue;
            }
            let mut index = uniform_below(&mut rng, total);
            for (seq, sequence) in reference.sequences.iter().enumerate() {
                let here = starts(sequence.bases.len());
                if index < here {
                    let start = index as usize;
                    spans.push((seq, start, start + length));
                    break;
                }
                index -= here;
            }
        }
        Ok(Self {
            spans: merged(spans),
            drawn,
            not_placed,
            listed: 0,
        })
    }

    /// Suma los tramos de la lista del individuo (`listed`, base 0 y
    /// semiabiertos) a los suyos y los funde con ellos (F1-IND-07).
    #[must_use]
    pub fn with_listed(mut self, listed: Vec<Span>) -> Self {
        self.listed = listed.len() as u64;
        if !listed.is_empty() {
            let mut all = std::mem::take(&mut self.spans);
            all.extend(listed);
            self.spans = merged(all);
        }
        self
    }

    /// Los tramos, ya fundidos.
    #[must_use]
    pub fn spans(&self) -> &[Span] {
        &self.spans
    }

    /// Bases del genoma dentro de algún tramo.
    #[must_use]
    pub fn bases(&self) -> u64 {
        self.spans.iter().map(|(_, s, e)| (e - s) as u64).sum()
    }

    /// Si `[start, end)` de `seq` cae entero dentro de un tramo.
    #[must_use]
    pub fn covers(&self, seq: usize, start: usize, end: usize) -> bool {
        let next = self.spans.partition_point(|r| (r.0, r.1) <= (seq, start));
        next > 0 && {
            let (s, first, last) = self.spans[next - 1];
            s == seq && first <= start && end <= last
        }
    }

    /// **Copia la copia 1 en la 2** en los loci sorteados de la matriz
    /// `first_locus..` cuyos alelos lleva `alleles` (dos bytes por locus, de
    /// un diploide), cuando el tramo del locus (la unión de sus `REF` con
    /// ancla) cae entero dentro de un tramo. Lo fijado y lo de portadores no
    /// se toca.
    pub fn copy_matrix(&self, matrix: &Matrix, first_locus: usize, alleles: &mut [u8]) {
        if self.spans.is_empty() {
            return;
        }
        for (offset, pair) in alleles.chunks_exact_mut(2).enumerate() {
            let locus = &matrix.loci[first_locus + offset];
            if !matches!(locus.draw, Draw::Sampled(_)) {
                continue;
            }
            let sites = &matrix.sites[locus.first..locus.last];
            let end = sites.iter().map(Site::end).max().unwrap_or(0);
            if self.covers(sites[0].seq, sites[0].pos, end) {
                pair[1] = pair[0];
            }
        }
    }

    /// Lo mismo para el alelo sorteado de un microsatélite (`pair`, sus dos
    /// copias), si su registro (base de anclaje y tracto) cae entero dentro.
    pub fn copy_repeat(&self, repeat: &Microsatellite, pair: &mut [u8]) {
        if matches!(repeat.draw, Draw::Sampled(_))
            && self.covers(repeat.tract.seq, repeat.record_start(), repeat.tract.end)
        {
            pair[1] = pair[0];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::Sequence;
    use crate::rng::tests::Scripted;

    fn reference(lengths: &[usize]) -> Reference {
        Reference {
            sequences: lengths
                .iter()
                .enumerate()
                .map(|(index, length)| Sequence {
                    id: format!("s{index}"),
                    bases: vec![b'A'; *length],
                })
                .collect(),
        }
    }

    /// Caso límite 79: los tramos que se solapan o se tocan se funden, y la
    /// fracción, calculada sobre la unión, no pasa de 1. Con una secuencia de
    /// 100 pb y 50 tramos de 30 a 60 pb, casi todo se solapa: la suma de las
    /// longitudes pasa de largo de 100 y la unión no. Muere si no se funde
    /// (habría tramos que se pisan y más bases que la secuencia).
    #[test]
    fn overlapping_runs_merge_and_the_fraction_stays_below_one() {
        let config = RohDraw {
            mean: 50.0,
            min_length: 30,
            max_length: 60,
        };
        let reference = reference(&[100]);
        let runs = Runs::draw(&config, &reference, RootSeed::from_bytes([3; 32]), "x").unwrap();
        assert!(runs.drawn > 30, "{}", runs.drawn);
        assert_eq!(runs.not_placed, 0);
        assert!(runs.bases() <= 100, "{}", runs.bases());
        for pair in runs.spans().windows(2) {
            assert!(pair[0].0 < pair[1].0 || pair[0].2 < pair[1].1, "{pair:?}");
        }
        assert!(runs.spans().iter().all(|(_, s, e)| s < e && *e <= 100));
    }

    /// Caso límite 83: un tramo más largo que toda secuencia no cabe, se
    /// cuenta y no falla; uno que cabe justo ocupa la secuencia entera. Muere
    /// si se coloca uno que no cabe o si se deja fuera la última posición.
    #[test]
    fn a_run_longer_than_every_sequence_is_counted_not_placed() {
        let config = RohDraw {
            mean: 20.0,
            min_length: 50,
            max_length: 50,
        };
        let runs = Runs::draw(
            &config,
            &reference(&[49, 50]),
            RootSeed::from_bytes([4; 32]),
            "x",
        )
        .unwrap();
        assert!(runs.drawn > 0);
        assert_eq!(runs.not_placed, 0);
        assert_eq!(runs.spans(), &[(1, 0, 50)]);
        let runs = Runs::draw(
            &config,
            &reference(&[49, 10]),
            RootSeed::from_bytes([4; 32]),
            "x",
        )
        .unwrap();
        assert_eq!(runs.not_placed, runs.drawn);
        assert!(runs.spans().is_empty());
    }

    /// **Tramos realizados frente a la media pedida** (sección 6.2 del
    /// planteamiento): con 300 individuos, media 2 y longitudes uniformes
    /// entre 1000 y 3000 pb en 200 kb, el total de tramos cae dentro de
    /// cuatro desviaciones de 600 y la fracción media del genoma dentro de
    /// cuatro desviaciones de 2 × 2000 / 200 000 (los solapes la bajan en
    /// unas dos diezmilésimas). Muere si el recuento no es de Poisson por
    /// individuo o si la longitud no es uniforme entre las cotas.
    #[test]
    fn realized_runs_follow_the_requested_mean() {
        let config = RohDraw {
            mean: 2.0,
            min_length: 1000,
            max_length: 3000,
        };
        let reference = reference(&[200_000]);
        let seed = RootSeed::from_bytes([5; 32]);
        let (mut drawn, mut fraction) = (0, 0.0);
        for index in 0..300 {
            let runs = Runs::draw(&config, &reference, seed, &format!("I{index}")).unwrap();
            assert_eq!(runs.not_placed, 0);
            drawn += runs.drawn;
            fraction += runs.bases() as f64 / 200_000.0 / 300.0;
        }
        assert!(
            (drawn as f64 - 600.0).abs() < 4.0 * 600_f64.sqrt(),
            "{drawn}"
        );
        let sd = (2.0 * (2000.0_f64.powi(2) + 2000.0_f64.powi(2) / 12.0)).sqrt()
            / 200_000.0
            / 300_f64.sqrt();
        assert!((fraction - 0.02).abs() < 4.0 * sd, "{fraction} ± {sd}");
    }

    /// La F de un individuo: la de su población sin `individual_inbreeding`;
    /// con `min = max`, ese valor exacto (sin el redondeo de la uniforme, que
    /// nunca devuelve su cota alta); si no, en `[min, max)` y distinta entre
    /// individuos. Muere si la fija sale corrida o si todos sacan la misma.
    #[test]
    fn an_individual_takes_its_own_inbreeding_or_its_population_one() {
        let mut population = Population {
            id: "P".to_owned(),
            individuals: Vec::new(),
            inbreeding: 0.25,
            individual_inbreeding: None,
            spectrum: None,
            model: None,
        };
        let seed = RootSeed::from_bytes([6; 32]);
        assert_eq!(individual_inbreeding(seed, "a", &population), 0.25);
        population.individual_inbreeding =
            Some(IndividualInbreeding::Uniform { min: 1.0, max: 1.0 });
        assert_eq!(individual_inbreeding(seed, "a", &population), 1.0);
        population.individual_inbreeding =
            Some(IndividualInbreeding::Uniform { min: 0.1, max: 0.4 });
        let values: Vec<f64> = (0..50)
            .map(|i| individual_inbreeding(seed, &i.to_string(), &population))
            .collect();
        assert!(values.iter().all(|f| (0.1..0.4).contains(f)));
        let mean = values.iter().sum::<f64>() / 50.0;
        assert!((mean - 0.25).abs() < 0.05, "{mean}");
    }

    /// Una población con la F por individuo `model` y nada más.
    fn population_with(model: IndividualInbreeding) -> Population {
        Population {
            id: "P".to_owned(),
            individuals: Vec::new(),
            inbreeding: 0.0,
            individual_inbreeding: Some(model),
            spectrum: None,
            model: None,
        }
    }

    /// **Paso a los parámetros de la beta** (F1-IND-07): el ejemplo de la
    /// especificación (`mean = 0,1` y `sd = 0,05` dan `α = 3,5` y
    /// `β = 31,5`) y los tres juegos del caso límite 150; sin forma con
    /// `sd = 0` y con una `sd` cuyo cuadrado no cabe en un `f64`. Muere si
    /// `ν` pierde el `− 1` (daría 3,6 y 32,4), si `α` y `β` se cambian, o si
    /// `sd = 0` da una forma.
    #[test]
    fn mean_and_sd_become_the_beta_parameters() {
        let close = |(a, b): (f64, f64), (x, y): (f64, f64)| {
            assert!(
                (a - x).abs() < 1e-9 && (b - y).abs() < 1e-9,
                "{a} {b} vs {x} {y}"
            );
        };
        close(beta_shape(0.1, 0.05).unwrap(), (3.5, 31.5));
        close(
            beta_shape(0.25, (0.1875_f64 / 9.0).sqrt()).unwrap(),
            (2.0, 6.0),
        );
        close(
            beta_shape(0.2, (0.16_f64 / 6.0).sqrt()).unwrap(),
            (1.0, 4.0),
        );
        close(beta_shape(0.5, 0.125_f64.sqrt()).unwrap(), (0.5, 0.5));
        assert_eq!(beta_shape(0.3, 0.0), None);
        assert_eq!(beta_shape(0.3, 1e-160), None);
    }

    /// **Caso límite 151, sin gastar azar**: con `sd = 0` la F es `mean`
    /// exacta y no se lee ninguna palabra (la fuente fija vacía entra en
    /// pánico si se le pide una); lo mismo la uniforme con `min = max`. Una
    /// beta de verdad sí gasta. Muere si `sd = 0` sortea (saldría `NaN` o
    /// pediría palabras) o devuelve otra cosa que `mean`.
    #[test]
    fn a_zero_sd_gives_the_mean_without_drawing() {
        let mut empty = Scripted::new(&[]);
        assert_eq!(
            IndividualInbreeding::Beta { mean: 0.3, sd: 0.0 }.draw(&mut empty),
            0.3
        );
        assert_eq!(
            IndividualInbreeding::Uniform { min: 0.3, max: 0.3 }.draw(&mut empty),
            0.3
        );
        assert_eq!(empty.consumed, 0);
        let seed = RootSeed::from_bytes([8; 32]);
        let fixed = population_with(IndividualInbreeding::Beta { mean: 0.3, sd: 0.0 });
        assert!((0..20).all(|i| individual_inbreeding(seed, &i.to_string(), &fixed) == 0.3));
        let mut words = Scripted::new(&[1 << 63; 64]);
        let drawn = IndividualInbreeding::Beta { mean: 0.3, sd: 0.1 }.draw(&mut words);
        assert!(words.consumed >= 2 && drawn != 0.3, "{drawn}");
    }

    /// Una palabra que [`open_unit`](crate::rng::open_unit) convierte en
    /// `u`, redondeada a su rejilla de 2⁻⁵², y ese valor exacto.
    fn word_for(u: f64) -> (u64, f64) {
        let k = (u * 4_503_599_627_370_496.0) as u64;
        (k << 12, (k as f64 + 0.5) / 4_503_599_627_370_496.0)
    }

    /// **Variante de Cheng elegida y orientación del resultado**, con dos
    /// uniformes fijas (`U1 ≈ 0,7`, `U2 ≈ 0,1`) que aceptan en el primer
    /// intento en las dos variantes. El valor esperado se calcula aquí con
    /// las fórmulas del artículo: BB para `(2, 6)` (`β = √(6/16)`,
    /// `γ = a + 1/β`, aceptación en el paso 2, `X = W/(b + W)`) y su
    /// complemento para `(6, 2)`; BC para `(0,5, 0,5)` y `(1, 4)`
    /// (`β = 1/b`, aceptación en el paso 3 porque `Z ≤ 0,25`). Con BC, `(2, 6)`
    /// daría 0,179 en vez de 0,359. Muere si la variante se elige al revés
    /// para `(2, 6)`, si la salida no se orienta por cuál de los dos
    /// parámetros es `a0`, o si un intento gasta otra cosa que dos palabras.
    #[test]
    fn cheng_variant_and_orientation_follow_the_paper() {
        let ((w1, u1), (w2, u2)) = (word_for(0.7), word_for(0.1));
        let logit = libm::log(u1 / (1.0 - u1));
        let draw = |a0: f64, b0: f64| {
            let mut words = Scripted::new(&[w1, w2]);
            let value = crate::rng::beta(&mut words, a0, b0);
            assert_eq!(words.consumed, 2, "{a0} {b0}");
            value
        };
        // BB, (2, 6): a = 2, b = 6.
        let (a, b) = (2.0_f64, 6.0_f64);
        let bb = libm::sqrt((a + b - 2.0) / (2.0 * a * b - a - b));
        let v = bb * logit;
        let w = a * libm::exp(v);
        let s = a + (a + 1.0 / bb) * v - 1.386_294_4 - w;
        assert!(s + 2.609_438 >= 5.0 * u1 * u1 * u2, "el paso 2 acepta");
        let expected = w / (b + w);
        assert!((expected - 0.359).abs() < 1e-3, "{expected}");
        assert!((draw(2.0, 6.0) - expected).abs() < 1e-12);
        assert!((draw(6.0, 2.0) - b / (b + w)).abs() < 1e-12);
        // BC, (0,5, 0,5) y (1, 4): a es el mayor, b el menor.
        assert!(u1 >= 0.5 && u1 * u1 * u2 <= 0.25, "el paso 3 acepta");
        for (a0, b0) in [(0.5, 0.5), (1.0, 4.0), (4.0, 1.0)] {
            let (a, b) = (f64::max(a0, b0), f64::min(a0, b0));
            let w = a * libm::exp(logit / b);
            let expected = if a == a0 { w / (b + w) } else { b / (b + w) };
            assert!((draw(a0, b0) - expected).abs() < 1e-12, "{a0} {b0}");
        }
    }

    /// **Caso límite 150: la beta sorteada es la pedida.** 20 000 F por el
    /// camino de `gps run` (un flujo `inbreeding` por individuo), en tres
    /// juegos con función de distribución exacta: `α = 2, β = 6` (BB;
    /// `P(F ≤ x) = P(Binomial(7, x) ≥ 2)`), `α = 1, β = 4` (BC;
    /// `1 − (1 − x)⁴`) y `α = β = 0,5` (BC; `(2/π) arcsin √x`). La media
    /// muestral cae a menos de 5 errores típicos (`sd / √n`) de `mean`, y la
    /// fracción de F que no pasa de 0,1, 0,25, 0,5 y 0,75, a menos de 5
    /// errores típicos binomiales (`√(p (1 − p) / n)`) de la exacta. Las
    /// cotas se calculan aquí, no a ojo.
    ///
    /// **Falsos fallos.** Con n = 20 000 cada estadístico es normal en muy
    /// buena aproximación, y salir de 5 errores típicos tiene una
    /// probabilidad de 5,7 × 10⁻⁷; con 15 comprobaciones, menos de 10⁻⁵ en
    /// total. La semilla es fija, así que la prueba da siempre lo mismo: esa
    /// es la probabilidad de que una implementación correcta tuviera la mala
    /// suerte de fallar con esta semilla.
    ///
    /// Muere si `ν` pierde el `− 1` (con `α = β = 0,5` saldría la uniforme:
    /// 0,10 en vez de 0,20 bajo 0,1), si `α` y `β` se intercambian (medias
    /// 0,75 y 0,8), si la salida de BB se orienta al revés, si se usa BC
    /// con los dos parámetros por encima de 1 o BB con los dos por debajo.
    /// Usar BB con `(1, 4)`, en la frontera, no la hace fallar (con 20 000
    /// F no se distingue de BC); eso lo caza
    /// [`cheng_variant_and_orientation_follow_the_paper`].
    #[test]
    fn the_drawn_beta_is_the_requested_one() {
        let pi = std::f64::consts::PI;
        let n = 20_000;
        type Cdf = fn(f64) -> f64;
        let cases: [(f64, f64, Cdf); 3] = [
            (0.25, (0.1875_f64 / 9.0).sqrt(), |x| {
                1.0 - (1.0 - x).powi(7) - 7.0 * x * (1.0 - x).powi(6)
            }),
            (0.2, (0.16_f64 / 6.0).sqrt(), |x| 1.0 - (1.0 - x).powi(4)),
            (0.5, 0.125_f64.sqrt(), |x| {
                2.0 / std::f64::consts::PI * x.sqrt().asin()
            }),
        ];
        assert!((cases[2].2(0.5) - 0.5).abs() < 1e-12 && pi > 3.0);
        let seed = RootSeed::from_bytes([11; 32]);
        for (mean, sd, cdf) in cases {
            let population = population_with(IndividualInbreeding::Beta { mean, sd });
            let values: Vec<f64> = (0..n)
                .map(|i| individual_inbreeding(seed, &format!("I{i}"), &population))
                .collect();
            let n = f64::from(n);
            let sample = values.iter().sum::<f64>() / n;
            let bound = 5.0 * sd / n.sqrt();
            assert!(
                (sample - mean).abs() < bound,
                "{mean} {sd}: {sample} ± {bound}"
            );
            for x in [0.1, 0.25, 0.5, 0.75] {
                let exact = cdf(x);
                let below = values.iter().filter(|f| **f <= x).count() as f64 / n;
                let bound = 5.0 * (exact * (1.0 - exact) / n).sqrt();
                assert!(
                    (below - exact).abs() < bound,
                    "{mean} {sd} x={x}: {below} vs {exact} ± {bound}"
                );
            }
        }
    }

    /// **Caso límite 153: desviación cerca de su máximo.** Con `mean = 0,5` y
    /// `sd = 0,4999` (`α = β ≈ 0,0002`), 4000 F: todas en `[0, 1]`, ninguna
    /// `NaN`, casi todas 0 o 1 (la beta es casi una moneda) y su media a
    /// menos de 5 errores típicos (`sd / √n`) de 0,5, de modo que la cota del
    /// desbordamiento no tuerce el sorteo hacia un lado. Además, el sorteo
    /// directo con parámetros extremos (de 10⁻³⁰⁰ a 10³⁰⁰, combinados) acaba y
    /// da siempre un valor en `[0, 1]`. Muere si `W = a e^V` no se acota al
    /// desbordar (sale `∞ / ∞ = NaN`).
    #[test]
    fn a_sd_near_its_maximum_gives_valid_inbreeding() {
        let seed = RootSeed::from_bytes([12; 32]);
        let population = population_with(IndividualInbreeding::Beta {
            mean: 0.5,
            sd: 0.4999,
        });
        let values: Vec<f64> = (0..4000)
            .map(|i| individual_inbreeding(seed, &format!("I{i}"), &population))
            .collect();
        assert!(
            values.iter().all(|f| (0.0..=1.0).contains(f)),
            "NaN o fuera"
        );
        let extreme = values
            .iter()
            .filter(|f| **f < 1e-6 || **f > 1.0 - 1e-6)
            .count();
        assert!(extreme > 3900, "{extreme}");
        let mean = values.iter().sum::<f64>() / 4000.0;
        assert!(
            (mean - 0.5).abs() < 5.0 * 0.4999 / 4000_f64.sqrt(),
            "{mean}"
        );
        let grid = [
            1e-300,
            1e-16,
            2e-4,
            0.5,
            1.0,
            1.000_000_1,
            2.0,
            1e8,
            1e150,
            1e300,
        ];
        let mut rng = seed.stream("beta-extremes", &[]);
        for a in grid {
            for b in grid {
                for _ in 0..50 {
                    let f = crate::rng::beta(&mut rng, a, b);
                    assert!((0.0..=1.0).contains(&f), "{a} {b}: {f}");
                }
            }
        }
    }

    /// Caso límite 79, de forma determinista: los tramos que se solapan **o
    /// se tocan** se funden, y los de otra secuencia no. Muere si los que
    /// solo se tocan quedan separados (un locus sobre la unión no estaría
    /// cubierto).
    #[test]
    fn touching_and_overlapping_runs_merge() {
        assert_eq!(
            merged(vec![
                (1, 0, 5),
                (0, 10, 20),
                (0, 0, 10),
                (0, 15, 30),
                (0, 31, 40),
                (1, 5, 6)
            ]),
            [(0, 0, 30), (0, 31, 40), (1, 0, 6)]
        );
    }

    /// Caso límite 80 sobre el registro: el de un microsatélite empieza en
    /// su base de anclaje y el de un locus de la matriz en su ancla. Un
    /// tramo que empieza en la primera base del tracto (o justo detrás del
    /// ancla de una deleción) no los cubre y no se copian; uno que empieza en
    /// el ancla, sí. Muere si el registro se mide sin su ancla.
    #[test]
    fn a_record_is_covered_with_its_anchor_base() {
        let repeat = Microsatellite {
            tract: crate::detection::Tract {
                seq: 0,
                start: 10,
                end: 20,
                motif: b"A".to_vec(),
            },
            id: String::new(),
            alleles: Vec::new(),
            draw: Draw::Sampled(Vec::new()),
        };
        let reference = crate::matrix::tests::reference_of(&[b'A'; 40]);
        let matrix = crate::matrix::build(
            vec![crate::matrix::tests::site(31, "AC", "A", 0.5)],
            &reference,
            false,
        )
        .unwrap();
        for (start, copied) in [(10, false), (9, true)] {
            let runs = Runs {
                spans: vec![(0, start, 20)],
                drawn: 1,
                ..Runs::default()
            };
            let mut pair = [1, 2];
            runs.copy_repeat(&repeat, &mut pair);
            assert_eq!(pair == [1, 1], copied, "{start}");
            let runs = Runs {
                spans: vec![(0, start + 21, 40)],
                drawn: 1,
                ..Runs::default()
            };
            let mut pair = [1, 0];
            runs.copy_matrix(&matrix, 0, &mut pair);
            assert_eq!(pair == [1, 1], copied, "{start}");
        }
    }

    /// F1-IND-07, el locus compuesto se mide con **todos** sus sitios (menor
    /// m1 de la revisión de la versión 0.5.0). El locus de `12 A>G` y
    /// `12 ATG>A` ocupa las bases 12 a 14; su primer sitio, el SNP, acaba en
    /// la 12. Un tramo de 1 a 12 no lo cubre entero y la copia 2 no cambia;
    /// uno de 1 a 14, sí. Muere si el locus se mide solo con su primer sitio
    /// (el SNP ordena antes que la deleción en la misma posición).
    #[test]
    fn a_composite_locus_is_covered_with_all_its_sites() {
        let mut bases = [b'C'; 40];
        bases[11..14].copy_from_slice(b"ATG");
        let reference = crate::matrix::tests::reference_of(&bases);
        let matrix = crate::matrix::build(
            vec![
                crate::matrix::tests::site(12, "A", "G", 0.3),
                crate::matrix::tests::site(12, "ATG", "A", 0.3),
            ],
            &reference,
            false,
        )
        .unwrap();
        assert_eq!(matrix.loci.len(), 1);
        assert_eq!(matrix.sites[matrix.loci[0].first].end(), 12);
        for (end, copied) in [(12, false), (13, false), (14, true)] {
            let runs = Runs {
                spans: vec![(0, 0, end)],
                drawn: 1,
                ..Runs::default()
            };
            let mut pair = [1, 2];
            runs.copy_matrix(&matrix, 0, &mut pair);
            assert_eq!(pair == [1, 1], copied, "{end}");
        }
    }

    /// `covers`: dentro, en el borde y cruzando el borde.
    #[test]
    fn a_span_is_covered_only_if_it_lies_whole_inside_a_run() {
        let runs = Runs {
            spans: vec![(0, 10, 20), (1, 5, 8)],
            drawn: 2,
            ..Runs::default()
        };
        assert!(runs.covers(0, 10, 20));
        assert!(runs.covers(0, 12, 13));
        assert!(!runs.covers(0, 9, 11));
        assert!(!runs.covers(0, 19, 21));
        assert!(!runs.covers(0, 20, 21));
        assert!(runs.covers(1, 5, 8));
        assert!(!runs.covers(1, 10, 20));
        assert!(!runs.covers(2, 0, 1));
    }

    fn ids() -> Vec<String> {
        vec!["a".to_owned(), "b".to_owned()]
    }

    /// **Caso límite 110, el paso de coordenadas**: el tramo `[start, end]`
    /// en base 1 cerrado es `[start − 1, end)` en base 0; uno que acaba en la
    /// última base de la secuencia vale y uno de una sola base también. Las
    /// líneas vacías y el retorno de carro se saltan, y cada tramo va a su
    /// individuo. Muere si el fin pierde o gana una base o si el inicio no
    /// baja una.
    ///
    /// La lectura por líneas quita el retorno de carro de `\r\n`, pero no el
    /// de una última línea que acaba en `\r` sin `\n`: ese lo quita el
    /// lector, en la cabecera y en los datos. Muere si se quita cualquiera
    /// de los dos recortes.
    #[test]
    fn a_listed_run_goes_from_base_one_closed_to_base_zero_half_open() {
        let text = "individual\tsequence\tstart\tend\r\n\
                    b\ts1\t1\t20\r\n\
                    \n\
                    a\ts0\t5\t5\n\
                    a\ts0\t31\t40\r";
        let listed = parse_list(text, &reference(&[40, 20]), &ids()).unwrap();
        assert_eq!(listed, [vec![(0, 4, 5), (0, 30, 40)], vec![(1, 0, 20)]]);
        let header_only = parse_list(
            "individual\tsequence\tstart\tend\r",
            &reference(&[40, 20]),
            &ids(),
        );
        assert_eq!(header_only, Ok(vec![Vec::new(), Vec::new()]));
        let runs = Runs::default().with_listed(listed[0].clone());
        assert_eq!(runs.listed, 2);
        assert!(runs.covers(0, 4, 5) && runs.covers(0, 39, 40));
        assert!(!runs.covers(0, 3, 4) && !runs.covers(0, 5, 6) && !runs.covers(0, 29, 30));
    }

    /// **Caso límite 110, los errores**: cada uno con su número de línea (la
    /// ruta la pone el llamador). Muere si se acepta un fin mayor que la
    /// longitud, un inicio 0 o un inicio mayor que el fin.
    #[test]
    fn a_wrong_listed_run_is_an_error_with_its_line() {
        let reference = reference(&[40, 20]);
        let header = "individual\tsequence\tstart\tend\n";
        for (row, expected) in [
            ("a\ts0\t1\t41", "fuera de la secuencia «s0»"),
            ("a\ts1\t1\t21", "1 ≤ start ≤ end ≤ 20"),
            ("a\ts0\t0\t10", "fuera de la secuencia"),
            ("a\ts0\t11\t10", "fuera de la secuencia"),
            ("c\ts0\t1\t10", "el individuo «c» no está"),
            ("a\ts9\t1\t10", "la secuencia «s9» no está"),
            ("a\ts0\t1", "4 columnas"),
            ("a\ts0\tx\t10", "start «x» no es un número"),
            ("a\ts0\t1\t-3", "end «-3» no es un número"),
        ] {
            let text = format!("{header}a\ts0\t1\t40\n{row}\n");
            let error = parse_list(&text, &reference, &ids()).unwrap_err();
            assert!(
                error.starts_with("línea 3 de la lista de tramos"),
                "{error}"
            );
            assert!(error.contains(expected), "{row}: {error}");
        }
        for text in ["", "individual\tsequence\tstart\n", "a\ts0\t1\t40\n"] {
            let error = parse_list(text, &reference, &ids()).unwrap_err();
            assert!(error.contains("primera línea"), "{error}");
        }
    }

    /// **Caso límite 109**: los tramos de la lista se suman a los sorteados
    /// y se funden con ellos (los que se solapan o se tocan); los sorteados
    /// y sus recuentos no cambian. Muere si la lista sustituye a lo sorteado
    /// o si no se funde.
    #[test]
    fn listed_runs_merge_with_the_drawn_ones() {
        let drawn = Runs {
            spans: vec![(0, 100, 110), (0, 200, 210), (0, 500, 510)],
            drawn: 4,
            not_placed: 1,
            listed: 0,
        };
        // Uno que pisa el primero, otro que toca el segundo por delante y
        // otro suelto.
        let both = drawn.with_listed(vec![(0, 105, 113), (0, 190, 200), (0, 0, 1)]);
        assert_eq!((both.drawn, both.not_placed, both.listed), (4, 1, 3));
        assert_eq!(
            both.spans(),
            [(0, 0, 1), (0, 100, 113), (0, 190, 210), (0, 500, 510)]
        );
        // `listed` cuenta las filas antes de fundir, también las repetidas y
        // las que se tocan entre sí (hallazgo medio de la revisión de la
        // entrega 11: ningún fixture tenía filas que se fundieran entre
        // ellas, y contar los tramos ya fundidos sobrevivía).
        let alone = Runs::default().with_listed(vec![(0, 105, 113), (0, 105, 113), (0, 113, 120)]);
        assert_eq!(alone.listed, 3);
        assert_eq!(alone.spans(), [(0, 105, 120)]);
    }
}
