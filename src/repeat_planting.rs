//! **Plantado de microsatélites al azar en la referencia simulada**
//! (REQ-CONF-144, DTC-108, algoritmo `ssr-planting-v1`).
//!
//! Es una función pura: de la tabla de motivos, las secuencias (o las regiones
//! de detección), los loci declarados, los criterios de la detección y la
//! semilla, devuelve la lista de tractos y los recuentos. No conoce ni la
//! configuración ni la ejecución; quien la llama convierte cada tracto en una
//! región con su secuencia exacta antes del relleno (REQ-REF-19).
//!
//! # El algoritmo, en una frase por paso
//!
//! 1. En cada secuencia o región de longitud `L` se plantan
//!    `k = ⌊D × L / 10⁶ + ½⌋` tractos, con `D` la suma de las densidades,
//!    calculado en **decimal exacto** (nota del 07/11/2026 en DTC-108).
//! 2. La unidad se parte en `k` ventanas `[⌊j·L/k⌋, ⌊(j+1)·L/k⌋)`.
//! 3. Una ventana que toca un locus declarado ampliado en el margen se salta.
//! 4. En cada ventana no saltada, con su propia subsemilla y en este orden:
//!    motivo, hebra, copias extra e inicio.
//!
//! Por construcción dos tractos no se solapan, cada uno queda a `g` bases del
//! borde de su ventana, y la viabilidad se decide antes de simular: o cabe
//! siempre o no cabe nunca.

use crate::diagnostics::Diagnostic;
use crate::exact_decimal::ExactDecimal;
use crate::randomness::{
    RandomWordSource, RootSeed, RuntimeSubseedScope, categorical_f64_with_source, derive_subseed,
    f4_bernoulli_with_source, uniform_u64_below_with_source,
};

/// Versión del algoritmo que se publica (DTC-108).
pub const PLANTING_ALGORITHM_VERSION: &str = "ssr-planting-v1";

/// Margen fijo `g`, en bases, a cada lado de un tracto dentro de su ventana.
/// No se declara; se publica (DTC-108).
pub const PLANTING_MARGIN: u64 = 10;

/// Escenario del ámbito de azar: el mismo que usan los generadores de la
/// matriz, porque el plantado pertenece a la ejecución directa.
pub const PLANTING_SCENARIO_ID: &str = "direct";

/// Longitudes de motivo que la detección ve, de 1 a 6 pb.
const MOTIF_LENGTHS: usize = crate::repeat_detection::DETECTION_MOTIF_LENGTHS;

/// Una fila de la tabla ya validada.
#[derive(Clone, Debug, PartialEq)]
pub struct PlantingMotif {
    bases: Vec<u8>,
    per_mb: f64,
    mean_extra_copies: f64,
}

impl PlantingMotif {
    /// Valida una fila: motivo de 1 a 6 bases A/C/G/T y primitivo, densidad
    /// finita y mayor que 0, media finita y no negativa.
    pub fn new(
        bases: impl Into<Vec<u8>>,
        per_mb: f64,
        mean_extra_copies: f64,
    ) -> Result<Self, PlantingTableError> {
        let bases = bases.into();
        let text = String::from_utf8_lossy(&bases).into_owned();
        if bases.is_empty() {
            return Err(PlantingTableError::EmptyMotif);
        }
        if bases.len() > MOTIF_LENGTHS {
            return Err(PlantingTableError::MotifTooLong { motif: text });
        }
        if let Some(&base) = bases
            .iter()
            .find(|base| !matches!(base, b'A' | b'C' | b'G' | b'T'))
        {
            return Err(PlantingTableError::MotifBase { motif: text, base });
        }
        if let Some(period) = smallest_period(&bases)
            && period < bases.len()
        {
            return Err(PlantingTableError::NotPrimitive {
                primitive: String::from_utf8_lossy(&bases[..period]).into_owned(),
                motif: text,
            });
        }
        if !per_mb.is_finite() || per_mb <= 0.0 {
            return Err(PlantingTableError::PerMb { value: per_mb });
        }
        if !mean_extra_copies.is_finite() || mean_extra_copies < 0.0 {
            return Err(PlantingTableError::MeanExtraCopies {
                value: mean_extra_copies,
            });
        }
        Ok(Self {
            bases,
            per_mb,
            mean_extra_copies,
        })
    }

    /// El motivo en la fase escrita.
    #[must_use]
    pub fn bases(&self) -> &[u8] {
        &self.bases
    }

    #[must_use]
    pub const fn per_mb(&self) -> f64 {
        self.per_mb
    }

    #[must_use]
    pub const fn mean_extra_copies(&self) -> f64 {
        self.mean_extra_copies
    }

    fn length(&self) -> u64 {
        self.bases.len() as u64
    }
}

/// La tabla entera ya validada, con su densidad total en decimal exacto.
#[derive(Clone, Debug, PartialEq)]
pub struct PlantingTable {
    motifs: Vec<PlantingMotif>,
    density: ExactDecimal,
}

impl PlantingTable {
    /// Valida la tabla: al menos una fila y ningún par de motivos iguales
    /// salvo rotación o complemento inverso (con la hebra sorteada serían el
    /// mismo motivo). Los índices de los errores son de base cero.
    pub fn new(motifs: Vec<PlantingMotif>) -> Result<Self, PlantingTableError> {
        if motifs.is_empty() {
            return Err(PlantingTableError::Empty);
        }
        let classes = motifs
            .iter()
            .map(|motif| motif_class(&motif.bases))
            .collect::<Vec<_>>();
        for second in 1..classes.len() {
            if let Some(first) = (0..second).find(|first| classes[*first] == classes[second]) {
                return Err(PlantingTableError::Duplicate {
                    first: first + 1,
                    first_motif: String::from_utf8_lossy(&motifs[first].bases).into_owned(),
                    second: second + 1,
                    second_motif: String::from_utf8_lossy(&motifs[second].bases).into_owned(),
                });
            }
        }
        // **La densidad total en decimal exacto** (nota del 07/11/2026 en
        // DTC-108): cada `per_mb` entra con la representación decimal más
        // corta que recupera su `f64`, la que publicará la efectiva, de modo
        // que un juez con solo el número publicado obtiene el mismo `D`.
        let decimals = motifs
            .iter()
            .map(|motif| {
                ExactDecimal::from_shortest_f64(motif.per_mb).ok_or(PlantingTableError::PerMb {
                    value: motif.per_mb,
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let density = ExactDecimal::sum(&decimals);
        Ok(Self { motifs, density })
    }

    #[must_use]
    pub fn motifs(&self) -> &[PlantingMotif] {
        &self.motifs
    }

    /// `D`, la suma exacta de las densidades.
    #[must_use]
    pub const fn density(&self) -> &ExactDecimal {
        &self.density
    }
}

/// Por qué una tabla no se admite. Los índices de fila son de base uno.
#[derive(Clone, Debug, PartialEq)]
pub enum PlantingTableError {
    Empty,
    EmptyMotif,
    MotifTooLong {
        motif: String,
    },
    MotifBase {
        motif: String,
        base: u8,
    },
    NotPrimitive {
        motif: String,
        primitive: String,
    },
    Duplicate {
        first: usize,
        first_motif: String,
        second: usize,
        second_motif: String,
    },
    PerMb {
        value: f64,
    },
    MeanExtraCopies {
        value: f64,
    },
}

/// Los criterios de la detección que fijan el suelo y el tope de copias.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PlantingCriteria {
    /// Mínimo de copias completas por longitud de motivo, de 1 a 6 pb.
    pub min_copies: [u64; MOTIF_LENGTHS],
    /// Tope de unidades de un locus detectado.
    pub max_units: u64,
}

impl PlantingCriteria {
    fn floor(&self, motif: &PlantingMotif) -> u64 {
        self.min_copies[motif.bases.len() - 1]
    }
}

/// Dónde se planta: una secuencia entera o una región de detección, en base
/// cero dentro de su secuencia.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PlantingUnit<'a> {
    pub sequence_id: &'a str,
    /// Desplazamiento en base cero del comienzo de la unidad.
    pub start: u64,
    pub length: u64,
}

/// El intervalo de un locus declarado, en base cero y semiabierto.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct DeclaredTractInterval<'a> {
    pub sequence_id: &'a str,
    pub start: u64,
    pub end: u64,
}

/// **El recuento determinista** `k = ⌊D × L / 10⁶ + ½⌋`, en decimal exacto
/// con el medio hacia arriba. `None` si no cabe en `u64`, lo que solo pasa
/// con densidades absurdas y equivale a no caber.
#[must_use]
pub fn planted_tract_count(table: &PlantingTable, length: u64) -> Option<u64> {
    table.density.round_half_up_scaled_product(length, -6)
}

/// Lo que una unidad admite: su recuento, su ventana más corta y el tope de
/// copias de cada motivo, en el orden de la tabla.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct UnitLayout {
    count: u64,
    shortest_window: u64,
    caps: Vec<u64>,
}

impl UnitLayout {
    #[must_use]
    pub const fn count(&self) -> u64 {
        self.count
    }

    /// `⌊L/k⌋`; 0 si `k` es 0.
    #[must_use]
    pub const fn shortest_window(&self) -> u64 {
        self.shortest_window
    }

    /// `min(max_units, ⌊(⌊L/k⌋ − 2g) / m⌋)` por motivo; vacío si `k` es 0.
    #[must_use]
    pub fn caps(&self) -> &[u64] {
        &self.caps
    }
}

/// Un motivo cuyo suelo no cabe en el tope de una unidad.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PlantingInfeasible {
    pub motif: String,
    pub sequence_id: String,
    /// Base cero.
    pub unit_start: u64,
    pub unit_length: u64,
    /// `None` si `k` no cabe en `u64`.
    pub count: Option<u64>,
    pub shortest_window: u64,
    pub floor: u64,
    pub cap: u64,
    /// `D` en notación posicional.
    pub density: String,
}

/// **Tope y viabilidad** de una unidad (DTC-108, punto 4): calcula `k`, la
/// ventana más corta `⌊L/k⌋` y el tope de cada motivo, y rechaza si el suelo
/// de algún motivo pasa de su tope. Con `k = 0` no hay nada que comprobar.
// Trabajo parado y no conectado (replanteamiento del 07/11/2026): se archiva tal
// cual en vez de rediseñar el tipo de rechazo.
#[allow(clippy::result_large_err)]
pub fn unit_layout(
    table: &PlantingTable,
    criteria: PlantingCriteria,
    unit: PlantingUnit<'_>,
) -> Result<UnitLayout, PlantingInfeasible> {
    let count = planted_tract_count(table, unit.length);
    if count == Some(0) {
        return Ok(UnitLayout {
            count: 0,
            shortest_window: 0,
            caps: Vec::new(),
        });
    }
    let shortest_window = count.map_or(0, |count| unit.length / count);
    let usable = shortest_window.saturating_sub(2 * PLANTING_MARGIN);
    let mut caps = Vec::with_capacity(table.motifs.len());
    for motif in &table.motifs {
        let cap = criteria.max_units.min(usable / motif.length());
        let floor = criteria.floor(motif);
        if floor > cap || count.is_none() {
            return Err(PlantingInfeasible {
                motif: String::from_utf8_lossy(&motif.bases).into_owned(),
                sequence_id: unit.sequence_id.to_owned(),
                unit_start: unit.start,
                unit_length: unit.length,
                count,
                shortest_window,
                floor,
                cap,
                density: table.density.to_plain_string(),
            });
        }
        caps.push(cap);
    }
    Ok(UnitLayout {
        count: count.unwrap_or(0),
        shortest_window,
        caps,
    })
}

/// Un tracto plantado: puro, de copias completas, en base cero.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PlantedTract<'a> {
    sequence_id: &'a str,
    start: u64,
    motif: Vec<u8>,
    copies: u64,
}

impl<'a> PlantedTract<'a> {
    #[must_use]
    pub const fn sequence_id(&self) -> &'a str {
        self.sequence_id
    }

    /// Base cero, dentro de la secuencia.
    #[must_use]
    pub const fn start(&self) -> u64 {
        self.start
    }

    /// Final semiabierto, base cero.
    #[must_use]
    pub fn end(&self) -> u64 {
        self.start + self.length()
    }

    /// El motivo tal como quedó en la referencia, ya con la hebra.
    #[must_use]
    pub fn motif(&self) -> &[u8] {
        &self.motif
    }

    #[must_use]
    pub const fn copies(&self) -> u64 {
        self.copies
    }

    #[must_use]
    pub fn length(&self) -> u64 {
        self.copies * self.motif.len() as u64
    }

    /// Las bases del tracto: el motivo plantado repetido `copies` veces.
    #[must_use]
    pub fn bases(&self) -> Vec<u8> {
        let length = usize::try_from(self.length()).unwrap_or(usize::MAX);
        self.motif.iter().copied().cycle().take(length).collect()
    }
}

/// Recuentos de una unidad: ventanas, saltadas por un declarado y plantadas.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct UnitCounts<'a> {
    pub sequence_id: &'a str,
    /// Base cero.
    pub start: u64,
    pub length: u64,
    pub windows: u64,
    pub skipped: u64,
    pub planted: u64,
}

/// Lo que devuelve el plantador: los tractos en el orden de las unidades y
/// por inicio, y los recuentos de cada unidad.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PlantingOutcome<'a> {
    pub tracts: Vec<PlantedTract<'a>>,
    pub units: Vec<UnitCounts<'a>>,
}

/// La ventana `j` de una unidad, en base cero dentro de la secuencia:
/// `[start + ⌊j·L/k⌋, start + ⌊(j+1)·L/k⌋)`, con enteros.
#[must_use]
pub fn window_bounds(unit: PlantingUnit<'_>, count: u64, index: u64) -> (u64, u64) {
    let edge = |j: u64| {
        let offset = u128::from(j) * u128::from(unit.length) / u128::from(count.max(1));
        unit.start + u64::try_from(offset).unwrap_or(u64::MAX)
    };
    (edge(index), edge(index + 1))
}

/// **Los pesos de las copias extra**: `p (1 − p)^x` para `x` de 0 a
/// `cap − floor`, con `p = 1 / (1 + media)`, por productos sucesivos como el
/// generador de *indels*. Es la geométrica de esa media **truncada**: el
/// muestreador los renormaliza sobre el intervalo, sin acumular la cola en el
/// tope.
#[must_use]
pub fn extra_copy_weights(mean_extra_copies: f64, span: u64) -> Vec<f64> {
    let p = 1.0 / (1.0 + mean_extra_copies);
    let mut weights = Vec::with_capacity(usize::try_from(span).unwrap_or(0).saturating_add(1));
    let mut weight = p;
    for _ in 0..=span {
        weights.push(weight);
        weight *= 1.0 - p;
    }
    weights
}

/// **Los cuatro sorteos de una ventana**, en el orden fijo de DTC-108 y sobre
/// una fuente de palabras cualquiera, para que una prueba pueda contar las que
/// consume: motivo (`categorical-f64-v1` con las densidades como pesos),
/// hebra (`bernoulli-v1` con 0,5), copias extra (`categorical-f64-v1` sobre
/// la geométrica truncada) e inicio (`uniform-u64-below-v1` entre los que
/// dejan el tracto entero con `g` bases a cada lado).
///
/// `caps` son los topes de la unidad, en el orden de la tabla
/// ([`UnitLayout::caps`]). Los casos degenerados consumen lo que dicta su
/// muestreador: una sola fila o un solo número de copias no consumen; la
/// hebra consume siempre una palabra; un solo inicio posible no consume.
pub fn plant_window_from_source<'a>(
    source: &mut impl RandomWordSource,
    table: &PlantingTable,
    criteria: PlantingCriteria,
    caps: &[u64],
    sequence_id: &'a str,
    window: (u64, u64),
) -> Result<PlantedTract<'a>, Diagnostic> {
    let weights = table
        .motifs
        .iter()
        .map(PlantingMotif::per_mb)
        .collect::<Vec<_>>();
    let extra = unit_extra_weights(table, criteria, caps);
    draw_window(
        source,
        table,
        criteria,
        &weights,
        &extra,
        sequence_id,
        window,
    )
}

/// Los pesos de las copias extra de cada motivo de una unidad, en el orden
/// de la tabla.
fn unit_extra_weights(
    table: &PlantingTable,
    criteria: PlantingCriteria,
    caps: &[u64],
) -> Vec<Vec<f64>> {
    table
        .motifs
        .iter()
        .zip(caps)
        .map(|(motif, cap)| {
            extra_copy_weights(
                motif.mean_extra_copies,
                cap.saturating_sub(criteria.floor(motif)),
            )
        })
        .collect()
}

fn draw_window<'a>(
    source: &mut impl RandomWordSource,
    table: &PlantingTable,
    criteria: PlantingCriteria,
    motif_weights: &[f64],
    extra_weights: &[Vec<f64>],
    sequence_id: &'a str,
    (window_start, window_end): (u64, u64),
) -> Result<PlantedTract<'a>, Diagnostic> {
    let index = categorical_f64_with_source(source, motif_weights)
        .map_err(|error| internal(format!("motif draw: {error:?}")))?;
    let motif = &table.motifs[index];
    let reverse = f4_bernoulli_with_source(source, 0.5)
        .map_err(|error| internal(format!("strand draw: {error:?}")))?;
    let extra = categorical_f64_with_source(source, &extra_weights[index])
        .map_err(|error| internal(format!("copy draw: {error:?}")))?;
    let copies = criteria.floor(motif) + extra as u64;
    let length = copies * motif.length();
    let room = (window_end - window_start)
        .checked_sub(2 * PLANTING_MARGIN + length)
        .ok_or_else(|| {
            internal(format!(
                "a tract of {length} bases does not fit the window [{window_start}, {window_end})"
            ))
        })?;
    let offset = uniform_u64_below_with_source(source, room + 1)
        .map_err(|error| internal(format!("start draw: {error:?}")))?;
    let planted = if reverse {
        reverse_complement(&motif.bases)
    } else {
        motif.bases.clone()
    };
    Ok(PlantedTract {
        sequence_id,
        start: window_start + PLANTING_MARGIN + offset,
        motif: planted,
        copies,
    })
}

/// **El plantador** (DTC-108): recorre las unidades en el orden recibido —las
/// secuencias en el de la referencia o las regiones por secuencia e inicio—,
/// salta las ventanas que tocan un declarado ampliado en `g` y planta un
/// tracto en cada una de las demás con la subsemilla de esa ventana.
///
/// Los declarados pueden llegar en cualquier orden. Una unidad que no cabe se
/// rechaza aquí también, aunque la resolución de la configuración ya lo hizo
/// antes de simular.
pub fn plant<'a>(
    table: &PlantingTable,
    criteria: PlantingCriteria,
    units: &[PlantingUnit<'a>],
    declared: &[DeclaredTractInterval<'_>],
    root_seed: RootSeed,
    reference_id: &str,
) -> Result<PlantingOutcome<'a>, Diagnostic> {
    let motif_weights = table
        .motifs
        .iter()
        .map(PlantingMotif::per_mb)
        .collect::<Vec<_>>();
    let mut tracts = Vec::new();
    let mut counts = Vec::with_capacity(units.len());
    for unit in units {
        let layout = unit_layout(table, criteria, *unit)
            .map_err(|infeasible| infeasible_diagnostic(&infeasible))?;
        // Los pesos de las copias, una vez por unidad y motivo.
        let extra_weights = unit_extra_weights(table, criteria, &layout.caps);
        let mut nearby = declared
            .iter()
            .filter(|interval| interval.sequence_id == unit.sequence_id)
            .map(|interval| {
                (
                    interval.start.saturating_sub(PLANTING_MARGIN),
                    interval.end.saturating_add(PLANTING_MARGIN),
                )
            })
            .collect::<Vec<_>>();
        nearby.sort_unstable();
        let mut cursor = 0;
        let mut unit_counts = UnitCounts {
            sequence_id: unit.sequence_id,
            start: unit.start,
            length: unit.length,
            windows: layout.count,
            skipped: 0,
            planted: 0,
        };
        for index in 0..layout.count {
            let window = window_bounds(*unit, layout.count, index);
            // Las ventanas crecen: un declarado ampliado que acaba antes de
            // esta ventana no tocará ninguna de las siguientes.
            while cursor < nearby.len() && nearby[cursor].1 <= window.0 {
                cursor += 1;
            }
            let touches = nearby[cursor..]
                .iter()
                .take_while(|(start, _)| *start < window.1)
                .any(|(_, end)| *end > window.0);
            if touches {
                unit_counts.skipped += 1;
                continue;
            }
            let mut rng = derive_subseed(
                root_seed,
                RuntimeSubseedScope::ReferenceRepeatPlanting {
                    scenario_id: PLANTING_SCENARIO_ID,
                    reference_id,
                    sequence_id: unit.sequence_id,
                    window_start_1based: window.0 + 1,
                },
            )?
            .local_rng();
            tracts.push(draw_window(
                &mut rng,
                table,
                criteria,
                &motif_weights,
                &extra_weights,
                unit.sequence_id,
                window,
            )?);
            unit_counts.planted += 1;
        }
        counts.push(unit_counts);
    }
    Ok(PlantingOutcome {
        tracts,
        units: counts,
    })
}

/// El diagnóstico de viabilidad, nombrando el motivo, la secuencia o región,
/// la ventana más corta y la densidad (REQ-CONF-144).
#[must_use]
pub fn infeasible_detail(infeasible: &PlantingInfeasible) -> String {
    let count = infeasible
        .count
        .map_or_else(|| "más de 2^64".to_owned(), |count| count.to_string());
    format!(
        "el motivo {} no cabe en {}:{}..{} (base uno, cerrado): con D = {} tractos por Mb \
         salen k = {count} ventanas, la más corta de ⌊L/k⌋ = {} bases; con un margen de {} \
         bases a cada lado caben como mucho {} copias y el suelo de la detección para su \
         longitud de motivo es {}. Baje la densidad o el mínimo de copias de la sección",
        infeasible.motif,
        infeasible.sequence_id,
        infeasible.unit_start + 1,
        infeasible.unit_start + infeasible.unit_length,
        infeasible.density,
        infeasible.shortest_window,
        PLANTING_MARGIN,
        infeasible.cap,
        infeasible.floor,
    )
}

fn infeasible_diagnostic(infeasible: &PlantingInfeasible) -> Diagnostic {
    Diagnostic::configuration(
        "GPS-CONF-008",
        "La configuración contiene una combinación de campos incompatible.",
    )
    .with("path", "effective-config")
    .with("fields", "reference.random_repeats.motifs")
    .with("detail", infeasible_detail(infeasible))
}

/// El periodo más corto de un motivo: el menor divisor `d` de su longitud tal
/// que el motivo es su prefijo de `d` bases repetido.
fn smallest_period(bases: &[u8]) -> Option<usize> {
    (1..=bases.len()).find(|period| {
        bases.len().is_multiple_of(*period)
            && bases
                .iter()
                .enumerate()
                .all(|(index, base)| *base == bases[index % period])
    })
}

/// La clase de un motivo salvo rotación y complemento inverso: la menor, en
/// orden de bytes, de sus rotaciones y de las de su complemento inverso.
fn motif_class(bases: &[u8]) -> Vec<u8> {
    let reverse = reverse_complement(bases);
    [bases.to_vec(), reverse]
        .into_iter()
        .flat_map(|strand| {
            (0..strand.len())
                .map(|shift| {
                    strand[shift..]
                        .iter()
                        .chain(&strand[..shift])
                        .copied()
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        })
        .min()
        .unwrap_or_default()
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => *other,
        })
        .collect()
}

fn internal(detail: String) -> Diagnostic {
    Diagnostic::internal(
        "GPS-INTERNAL-001",
        "Una invariante interna considerada imposible se ha roto.",
    )
    .with("component", "repeat_planting")
    .with("operation", "plant")
    .with("detail", detail)
}
