//! **Salto de índice y contaminación entre individuos** (F1-LEC-09, entrega
//! 7c): parejas de un individuo que acaban en el fichero de otro.
//!
//! - **Salto de índice**: cada pareja terminada que queda en la biblioteca
//!   de su individuo salta con probabilidad `rate` a otro individuo del
//!   escenario, uniforme entre los demás.
//! - **Contaminación**: cada individuo tiene una fracción `c` sorteada
//!   uniforme en `[min, max]`. Cada pareja propia sale de su biblioteca con
//!   probabilidad `c` (la sustituida), y cada pareja terminada de otro
//!   individuo `D` de su población entra en ella, copiada, con probabilidad
//!   `c / k`, con `k` los otros individuos de la población: en esperanza,
//!   tantas como salen. Una pareja de `D` se copia a lo sumo a un receptor
//!   (las probabilidades de todos los receptores suman `≤ 1`) y `D` la
//!   conserva.
//!
//! Si el salto y la copia de una misma pareja eligen el mismo receptor, la
//! copia no se hace: ningún fichero recibe dos veces la misma pareja.
//!
//! Una pareja recibida, por salto o por contaminación, ya no vuelve a
//! moverse. La pareja **conserva su nombre**, el de su donante: la
//! discrepancia entre el nombre y el fichero es la verdad.
//!
//! **Independencia de los hilos.** La suerte de una pareja es una función
//! pura de la semilla, del donante y del número de pareja: sale de dos
//! flujos propios del donante (ámbitos `index_hopping` y `contamination`),
//! que avanzan exactamente igual en cada pareja que genera, sin depender de
//! cuándo se genere ni de los demás individuos. Cada individuo escribe sus
//! parejas que se quedan en su fichero, como siempre, pero sin el bloque de
//! final de BGZF, y las que salen, sin comprimir, en un fichero temporal
//! suyo. Al terminar todos, [`compose`] completa el fichero de cada
//! individuo: le añade las recibidas, en orden de donante y, dentro de un
//! donante, de pareja, y el bloque final. En memoria solo hay, por pareja
//! que sale, dónde está en el temporal (24 bytes).

use std::fs::{File, OpenOptions};
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use noodles_bgzf as bgzf;
use rayon::prelude::*;

use crate::reads::PairSink;
use crate::rng::{LocalRng, RootSeed, bernoulli, linear_uniform, open_unit, uniform_below};

/// El reparto del escenario: la tasa de salto y la fracción de
/// contaminación de cada individuo (en el orden de las columnas).
#[derive(Clone, Debug, PartialEq)]
pub struct Exchange {
    hop_rate: Option<f64>,
    /// La fracción de cada individuo; vacía sin contaminación.
    fractions: Vec<f64>,
    /// La población de cada individuo.
    populations: Vec<usize>,
}

/// La fracción de contaminación del individuo `id`: uniforme en
/// `[min, max]`, de su propio flujo; fija y sin gastar azar si son iguales.
#[must_use]
pub fn contamination_fraction(seed: RootSeed, id: &str, min: f64, max: f64) -> f64 {
    if min == max {
        min
    } else {
        linear_uniform(&mut seed.stream("contamination_fraction", &[id]), min, max)
    }
}

impl Exchange {
    /// `None` si no hay ni salto ni contaminación: entonces nada cambia.
    /// `individuals` son los del escenario, con el índice de su población.
    #[must_use]
    pub fn new(
        seed: RootSeed,
        hop_rate: Option<f64>,
        contamination: Option<(f64, f64)>,
        individuals: &[(String, usize)],
    ) -> Option<Self> {
        if hop_rate.is_none() && contamination.is_none() {
            return None;
        }
        let fractions = contamination.map_or_else(Vec::new, |(min, max)| {
            individuals
                .iter()
                .map(|(id, _)| contamination_fraction(seed, id, min, max))
                .collect()
        });
        Some(Self {
            hop_rate,
            fractions,
            populations: individuals.iter().map(|(_, p)| *p).collect(),
        })
    }

    /// La fracción de contaminación sorteada del individuo de la columna
    /// `column`, si hay contaminación.
    #[must_use]
    pub fn fraction(&self, column: usize) -> Option<f64> {
        self.fractions.get(column).copied()
    }

    /// El que decide la suerte de cada pareja del donante `column` (`id`).
    #[must_use]
    pub fn router(&self, seed: RootSeed, column: usize, id: &str) -> Router {
        let contamination = (!self.fractions.is_empty()).then(|| {
            let population = self.populations[column];
            let receptors: Vec<usize> = (0..self.populations.len())
                .filter(|&other| other != column && self.populations[other] == population)
                .collect();
            // Con `k` otros individuos en la población, cada uno de ellos
            // recibe la pareja con probabilidad `c / k`, de su propia `c`;
            // la población tiene al menos dos individuos (lo exige la
            // configuración), así que `k ≥ 1`.
            let others = receptors.len() as f64;
            let mut total = 0.0;
            let cumulative = receptors
                .iter()
                .map(|&receptor| {
                    total += self.fractions[receptor] / others;
                    total
                })
                .collect();
            Contamination {
                fraction: self.fractions[column],
                rng: seed.stream("contamination", &[id]),
                receptors,
                cumulative,
            }
        });
        Router {
            column,
            individuals: self.populations.len(),
            hop: self
                .hop_rate
                .map(|rate| (rate, seed.stream("index_hopping", &[id]))),
            contamination,
        }
    }
}

struct Contamination {
    fraction: f64,
    rng: LocalRng,
    /// Los receptores posibles de las parejas del donante (los otros
    /// individuos de su población) y su probabilidad acumulada.
    receptors: Vec<usize>,
    cumulative: Vec<f64>,
}

/// La suerte de una pareja terminada.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Route {
    /// Queda en el fichero de su individuo.
    pub keep: bool,
    /// Salta al individuo de esta columna.
    pub hop: Option<usize>,
    /// Se copia, como contaminante, al individuo de esta columna.
    pub copy: Option<usize>,
}

/// Decide la suerte de las parejas de un donante, una a una y en orden.
pub struct Router {
    column: usize,
    individuals: usize,
    hop: Option<(f64, LocalRng)>,
    contamination: Option<Contamination>,
}

impl Router {
    /// La suerte de la pareja siguiente. Cada flujo avanza igual sea cual
    /// sea la suerte de la pareja: el salto se sortea también para una
    /// pareja sustituida (que no salta, porque ya no está en la biblioteca),
    /// de modo que activar la contaminación no cambia qué parejas saltan.
    pub fn route(&mut self) -> Route {
        let (replaced, copy) = match &mut self.contamination {
            None => (false, None),
            Some(c) => {
                let replaced = bernoulli(&mut c.rng, c.fraction);
                let copy = match c.cumulative.last() {
                    Some(total) if *total > 0.0 => {
                        let draw = open_unit(&mut c.rng);
                        let index = c.cumulative.partition_point(|value| *value <= draw);
                        c.receptors.get(index).copied()
                    }
                    _ => None,
                };
                (replaced, copy)
            }
        };
        let hop = match &mut self.hop {
            None => None,
            Some((rate, rng)) => bernoulli(rng, *rate).then(|| {
                let other = uniform_below(rng, (self.individuals - 1) as u64) as usize;
                if other >= self.column {
                    other + 1
                } else {
                    other
                }
            }),
        };
        let hop = if replaced { None } else { hop };
        // Si el salto y la copia eligen el mismo receptor, la copia no se
        // hace: el fichero del receptor recibiría la misma pareja dos veces,
        // con el mismo nombre (hallado en la revisión de la entrega 7c). Los
        // dos sorteos ya se hicieron, así que los flujos avanzan igual.
        let copy = copy.filter(|receptor| hop != Some(*receptor));
        Route {
            keep: !replaced && hop.is_none(),
            hop,
            copy,
        }
    }
}

/// Por qué sale una pareja de su fichero.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Hop,
    Contamination,
}

/// Una pareja que sale: a quién va y dónde está en el temporal del donante
/// (su R1 y, seguido, su R2).
#[derive(Clone, Copy, Debug)]
struct Entry {
    receptor: u32,
    kind: Kind,
    r1: u32,
    r2: u32,
    offset: u64,
}

/// Recuentos de un donante.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Sent {
    /// Parejas que quedan en su fichero.
    pub kept: u64,
    /// Parejas propias sustituidas por la contaminación: no van a ningún
    /// fichero.
    pub replaced: u64,
    /// Parejas que saltan a otro individuo.
    pub hopped: u64,
    /// Copias de sus parejas que contaminan a otro individuo.
    pub contaminant: u64,
}

/// Recuentos de un receptor.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Received {
    pub hopped: u64,
    pub contaminant: u64,
}

/// Lo que dejó un donante para el paso final: su temporal y sus entradas,
/// ordenadas por receptor y, dentro de cada uno, por pareja.
#[derive(Debug)]
pub struct Outbox {
    path: PathBuf,
    entries: Vec<Entry>,
}

impl Outbox {
    fn of(&self, receptor: usize) -> &[Entry] {
        let receptor = receptor as u32;
        let first = self.entries.partition_point(|e| e.receptor < receptor);
        let last = self.entries.partition_point(|e| e.receptor <= receptor);
        &self.entries[first..last]
    }
}

/// Un error del temporal de las parejas que salen, con su ruta: sin ella,
/// el llamador lo atribuiría a los ficheros de lecturas del donante.
fn in_temporary(path: &Path, error: &io::Error) -> io::Error {
    io::Error::new(
        error.kind(),
        format!(
            "temporal de las parejas que salen {}: {error}",
            path.display()
        ),
    )
}

/// El destino de las parejas de un donante con salto o contaminación: las
/// que quedan, a sus ficheros (`r1` y `r2`); las que salen, a su temporal.
pub struct Routed<W1, W2> {
    pub r1: W1,
    pub r2: W2,
    router: Router,
    temporary: BufWriter<File>,
    path: PathBuf,
    offset: u64,
    entries: Vec<Entry>,
    pub sent: Sent,
}

impl<W1: Write, W2: Write> Routed<W1, W2> {
    /// Crea el temporal `path` del donante.
    pub fn new(r1: W1, r2: W2, router: Router, path: PathBuf) -> io::Result<Self> {
        let temporary = BufWriter::new(File::create(&path)?);
        Ok(Self {
            r1,
            r2,
            router,
            temporary,
            path,
            offset: 0,
            entries: Vec::new(),
            sent: Sent::default(),
        })
    }

    fn send(&mut self, receptor: usize, kind: Kind, r1: &[u8], r2: &[u8]) -> io::Result<()> {
        let length = |bytes: &[u8]| {
            u32::try_from(bytes.len())
                .map_err(|_| io::Error::other("registro FASTQ demasiado largo"))
        };
        self.entries.push(Entry {
            receptor: receptor as u32,
            kind,
            r1: length(r1)?,
            r2: length(r2)?,
            offset: self.offset,
        });
        self.temporary
            .write_all(r1)
            .and_then(|()| self.temporary.write_all(r2))
            .map_err(|e| in_temporary(&self.path, &e))?;
        self.offset += (r1.len() + r2.len()) as u64;
        Ok(())
    }

    /// Cierra el temporal y devuelve los ficheros propios, sin cerrar, y lo
    /// que sale.
    pub fn finish(mut self) -> io::Result<(W1, W2, Outbox, Sent)> {
        self.temporary
            .flush()
            .map_err(|e| in_temporary(&self.path, &e))?;
        // Estable: dentro de cada receptor, las entradas siguen en orden de
        // pareja.
        self.entries.sort_by_key(|entry| entry.receptor);
        Ok((
            self.r1,
            self.r2,
            Outbox {
                path: self.path,
                entries: self.entries,
            },
            self.sent,
        ))
    }
}

impl<W1: Write, W2: Write> PairSink for Routed<W1, W2> {
    fn pair(&mut self, r1: &[u8], r2: &[u8]) -> io::Result<()> {
        let route = self.router.route();
        if route.keep {
            self.r1.write_all(r1)?;
            self.r2.write_all(r2)?;
            self.sent.kept += 1;
        } else if route.hop.is_none() {
            self.sent.replaced += 1;
        }
        if let Some(receptor) = route.hop {
            self.send(receptor, Kind::Hop, r1, r2)?;
            self.sent.hopped += 1;
        }
        if let Some(receptor) = route.copy {
            self.send(receptor, Kind::Contamination, r1, r2)?;
            self.sent.contaminant += 1;
        }
        Ok(())
    }
}

/// **El paso final**: a los ficheros de cada individuo (`files[columna]`,
/// R1 y R2, escritos sin el bloque de final de BGZF) les añade las parejas
/// que recibe, en orden de donante y de pareja, y el bloque final.
/// Devuelve lo recibido por cada individuo. Cada individuo lee los
/// temporales de los donantes, que no cambian: el resultado no depende del
/// número de hilos.
pub fn compose(
    outboxes: &[Outbox],
    files: &[(PathBuf, PathBuf)],
    level: u8,
) -> Result<Vec<Received>, String> {
    files
        .par_iter()
        .enumerate()
        .map(|(receptor, (r1_path, r2_path))| {
            let mut r1 = appender(r1_path, level)?;
            let mut r2 = appender(r2_path, level)?;
            let mut received = Received::default();
            let mut buffer = Vec::new();
            for outbox in outboxes {
                let entries = outbox.of(receptor);
                if entries.is_empty() {
                    continue;
                }
                let mut temporary = File::open(&outbox.path)
                    .map_err(|e| format!("no se puede abrir {}: {e}", outbox.path.display()))?;
                for entry in entries {
                    let (one, two) = (entry.r1 as usize, entry.r2 as usize);
                    buffer.resize(one + two, 0);
                    temporary
                        .seek(SeekFrom::Start(entry.offset))
                        .and_then(|_| temporary.read_exact(&mut buffer))
                        .map_err(|e| format!("no se puede leer {}: {e}", outbox.path.display()))?;
                    r1.write_all(&buffer[..one])
                        .map_err(|e| format!("no se puede escribir {}: {e}", r1_path.display()))?;
                    r2.write_all(&buffer[one..])
                        .map_err(|e| format!("no se puede escribir {}: {e}", r2_path.display()))?;
                    match entry.kind {
                        Kind::Hop => received.hopped += 1,
                        Kind::Contamination => received.contaminant += 1,
                    }
                }
            }
            for (writer, path) in [(r1, r1_path), (r2, r2_path)] {
                writer
                    .finish()
                    .and_then(|mut inner| inner.flush())
                    .map_err(|e| format!("no se puede cerrar {}: {e}", path.display()))?;
            }
            Ok(received)
        })
        .collect()
}

/// Un escritor BGZF que sigue al final de `path`.
fn appender(path: &Path, level: u8) -> Result<bgzf::io::Writer<BufWriter<File>>, String> {
    let file = OpenOptions::new()
        .append(true)
        .open(path)
        .map_err(|e| format!("no se puede abrir {}: {e}", path.display()))?;
    let level = bgzf::io::writer::CompressionLevel::new(level).expect("valid BGZF level");
    Ok(bgzf::io::writer::Builder::default()
        .set_compression_level(level)
        .build_from_writer(BufWriter::new(file)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seed() -> RootSeed {
        RootSeed::parse("5eed00000000000000000000000000000000000000000000000000000000f001").unwrap()
    }

    /// Cuatro individuos en la población 0 y tres en la 1.
    fn individuals() -> Vec<(String, usize)> {
        (0..7)
            .map(|i| (format!("I{i}"), usize::from(i >= 4)))
            .collect()
    }

    /// Sin salto ni contaminación no hay reparto.
    #[test]
    fn without_either_phenomenon_there_is_no_exchange() {
        assert!(Exchange::new(seed(), None, None, &individuals()).is_none());
    }

    /// **El salto nunca va al propio individuo** y se reparte uniforme entre
    /// los demás: con tasa 1, de 60 000 parejas del individuo 2, ninguna
    /// queda ni va a él, y cada uno de los otros seis recibe unas 10 000
    /// (a menos de cuatro desviaciones). Muere si el destino se sortea entre
    /// todos (incluido el propio) o si el desplazamiento tras el propio
    /// falla, y si el reparto no es uniforme.
    #[test]
    fn a_hop_never_goes_to_its_own_individual_and_is_uniform_among_the_others() {
        let exchange = Exchange::new(seed(), Some(1.0), None, &individuals()).unwrap();
        let mut router = exchange.router(seed(), 2, "I2");
        let mut counts = [0_u64; 7];
        let draws = 60_000;
        for _ in 0..draws {
            let route = router.route();
            assert!(!route.keep);
            assert_eq!(route.copy, None);
            counts[route.hop.unwrap()] += 1;
        }
        assert_eq!(counts[2], 0);
        let expected = draws as f64 / 6.0;
        let sd = (draws as f64 * (1.0 / 6.0) * (5.0 / 6.0)).sqrt();
        for (column, count) in counts.iter().enumerate().filter(|(c, _)| *c != 2) {
            assert!(
                (*count as f64 - expected).abs() < 4.0 * sd,
                "{column}: {count} frente a {expected}"
            );
        }
    }

    /// **Fracción realizada del salto frente a la pedida**, con semilla
    /// fija: de 100 000 parejas, las que saltan quedan a menos de cuatro
    /// desviaciones binomiales de la tasa; el recuento exacto de esta
    /// semilla queda congelado.
    #[test]
    fn realized_hop_fraction_with_a_fixed_seed() {
        let exchange = Exchange::new(seed(), Some(0.03), None, &individuals()).unwrap();
        let mut router = exchange.router(seed(), 0, "I0");
        let pairs = 100_000;
        let hopped = (0..pairs).filter(|_| router.route().hop.is_some()).count();
        let expected = pairs as f64 * 0.03;
        let sd = (pairs as f64 * 0.03 * 0.97).sqrt();
        assert!((hopped as f64 - expected).abs() < 4.0 * sd, "{hopped}");
        assert_eq!(hopped, 2981);
    }

    /// **La contaminación solo va a la misma población**, a cada receptor
    /// con probabilidad `c_R / k` (`k` = 3 otros individuos en la
    /// población 0), y cada pareja propia se sustituye con la `c` del
    /// donante. Con 100 000 parejas del individuo 1 y fracciones en
    /// [0,1; 0,4]: ninguna copia a la población 1 ni a sí mismo, y los
    /// recuentos a menos de cuatro desviaciones. Muere si los receptores
    /// incluyen otra población o al propio, si la probabilidad se divide
    /// entre todos los de la población (`c / 4`), o si la sustitución usa
    /// otra fracción.
    #[test]
    fn contamination_copies_only_to_the_same_population_with_probability_c_over_k() {
        let exchange = Exchange::new(seed(), None, Some((0.1, 0.4)), &individuals()).unwrap();
        let fractions: Vec<f64> = (0..7).map(|c| exchange.fraction(c).unwrap()).collect();
        assert!(fractions.iter().all(|f| (0.1..0.4).contains(f)));
        let mut router = exchange.router(seed(), 1, "I1");
        let pairs = 100_000_u64;
        let mut copies = [0_u64; 7];
        let mut replaced = 0;
        for _ in 0..pairs {
            let route = router.route();
            assert_eq!(route.hop, None);
            if !route.keep {
                replaced += 1;
            }
            if let Some(receptor) = route.copy {
                copies[receptor] += 1;
            }
        }
        let near = |count: u64, p: f64| {
            let expected = pairs as f64 * p;
            let sd = (pairs as f64 * p * (1.0 - p)).sqrt();
            (count as f64 - expected).abs() < 4.0 * sd
        };
        assert!(near(replaced, fractions[1]), "{replaced}");
        for receptor in [0, 2, 3] {
            let p = fractions[receptor] / 3.0;
            assert!(
                near(copies[receptor], p),
                "{receptor}: {}",
                copies[receptor]
            );
        }
        assert_eq!(copies[1] + copies[4] + copies[5] + copies[6], 0);
    }

    /// Una fracción fija (`min = max`) vale tal cual para todos; con
    /// fracción 1, toda pareja propia se sustituye y, aunque el salto tenga
    /// tasa 1, **una sustituida no salta**: ya no está en la biblioteca.
    /// Muere si la fracción fija se sortea (con 1 daría el valor anterior)
    /// o si la sustituida también salta.
    #[test]
    fn a_fixed_fraction_of_one_replaces_every_own_pair() {
        let exchange = Exchange::new(seed(), Some(1.0), Some((1.0, 1.0)), &individuals()).unwrap();
        assert!((0..7).all(|c| exchange.fraction(c) == Some(1.0)));
        let mut router = exchange.router(seed(), 5, "I5");
        for _ in 0..1000 {
            let route = router.route();
            assert!(!route.keep && route.hop.is_none(), "{route:?}");
            // Con todas las fracciones a 1 y dos receptores, cada pareja
            // va a uno de los dos.
            assert!(matches!(route.copy, Some(4 | 6)), "{route:?}");
        }
    }

    /// **El salto y la copia contaminante de una pareja nunca van al mismo
    /// receptor** (grave de la revisión de la entrega 7c: el fichero del
    /// receptor recibía la misma pareja dos veces, con el mismo nombre). Con
    /// salto de tasa 1 y fracciones en [0,5; 0,9], de 20 000 parejas hay
    /// cientos con salto y copia a la vez (a receptores distintos) y
    /// ninguna con el mismo; sin la regla, unas 4 de cada 100 coincidirían.
    #[test]
    fn a_hop_and_a_copy_never_go_to_the_same_receptor() {
        let exchange = Exchange::new(seed(), Some(1.0), Some((0.5, 0.9)), &individuals()).unwrap();
        let mut router = exchange.router(seed(), 0, "I0");
        let mut both = 0;
        for _ in 0..20_000 {
            let route = router.route();
            if let (Some(hop), Some(copy)) = (route.hop, route.copy) {
                assert_ne!(hop, copy, "{route:?}");
                both += 1;
            }
        }
        assert!(both > 300, "{both}");
    }

    /// Un error del temporal de las parejas que salen nombra el temporal,
    /// no los ficheros de lecturas del donante (menor de la revisión de la
    /// entrega 7c). `/dev/full` falla al escribir; los registros pasan del
    /// búfer, así que el error sale en el envío.
    #[test]
    fn a_failing_temporary_is_named_in_the_error() {
        let exchange = Exchange::new(seed(), Some(1.0), None, &individuals()).unwrap();
        let mut routed = Routed::new(
            Vec::new(),
            Vec::new(),
            exchange.router(seed(), 0, "I0"),
            PathBuf::from("/dev/full"),
        )
        .unwrap();
        let record = vec![b'A'; 20_000];
        let error = routed.pair(&record, &record).unwrap_err();
        assert!(error.to_string().contains("/dev/full"), "{error}");
        assert!(error.to_string().contains("temporal"), "{error}");
    }

    /// **Activar la contaminación no cambia qué parejas saltan**: cada flujo
    /// avanza igual sea cual sea la suerte de la pareja, así que la pareja
    /// no sustituida salta al mismo individuo que sin contaminación, y la
    /// sustituida no salta. Muere si el salto solo se sortea para las
    /// parejas no sustituidas o si los dos fenómenos comparten flujo.
    #[test]
    fn activating_contamination_changes_no_hop_decision() {
        let hop_only = Exchange::new(seed(), Some(0.2), None, &individuals()).unwrap();
        let both = Exchange::new(seed(), Some(0.2), Some((0.2, 0.5)), &individuals()).unwrap();
        let mut alone = hop_only.router(seed(), 3, "I3");
        let mut together = both.router(seed(), 3, "I3");
        let (mut replaced, mut hopped) = (0, 0);
        for _ in 0..20_000 {
            let (a, b) = (alone.route(), together.route());
            if b.keep || b.hop.is_some() {
                assert_eq!(a.hop, b.hop);
                assert_eq!(a.keep, b.keep);
                hopped += u64::from(b.hop.is_some());
            } else {
                replaced += 1;
            }
        }
        assert!(replaced > 1000 && hopped > 1000, "{replaced} {hopped}");
    }
}
