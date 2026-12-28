//! **Microsatélites de la verdad**: absorción de la matriz, abanico de
//! alelos por deslizamiento y sorteo por copia (F1-SSR-03 a F1-SSR-05,
//! F1-IND-03).
//!
//! **Absorción (F1-SSR-05, DTC-105).** Con el tracto `[s, e)` en base 0, un
//! sitio de la matriz con ancla `a` lo **toca** si es un SNV con
//! `a ∈ [s, e)`, una deleción de `k` con `[a+1, a+k] ∩ [s, e) ≠ ∅` o una
//! inserción con `a ∈ [s−1, e−1]`: «tocar» se define por bases, no por
//! posición (caso límite 23: quitar una `CA` de `G(CA)12T` es `GCA>G`,
//! anclada fuera). Un locus compuesto que toca un solo tracto y **cabe**
//! entero en él (cada sitio lo toca; una deleción no cruza un borde ni borra
//! el tracto entero) se **absorbe**: cada sitio es un alelo más, el tracto de
//! la referencia con el sitio aplicado. Si no cabe —cruza un borde, borra el
//! tracto entero (caso límite 25), toca dos tractos o tiene un sitio fuera—,
//! el tracto se **retira** y los sitios siguen en la matriz. También se
//! retira el tracto cuyos absorbidos suman más de 1 en alguna población. Un
//! sitio que no toca el tracto aunque comparta una base con su registro (un
//! SNV en la base de anclaje, una deleción anclada en su última base, caso
//! límite 24) no retira nada: sale fundido con él en el VCF. Un locus de
//! genotipos por copia (formas 2 y 3) se juzga por el alelo de cada copia y,
//! además, por cada cambio tal como se escribió, como los sitios de la forma
//! 1 (PC-2 del responsable, 21/12/2026; ver [`classify`]).
//!
//! **Abanico (F1-SSR-03, DTC-094, DTC-095).** Tantos linajes como copias
//! haplotípicas tiene el escenario; cada uno parte del tracto de la referencia
//! y da un número de pasos de Poisson de la media pedida; cada paso añade o
//! quita una unidad, con el sesgo de expansión, en la **tirada pura más
//! larga** del tracto de la referencia (la tirada ininterrumpida del motivo
//! con más unidades completas, la de la izquierda si empatan; en un tracto
//! puro, el tracto entero): las unidades se ganan o se pierden al principio
//! de esa tirada, y las interrupciones del tracto quedan como están
//! (F1-SSR-03, decisión del 9/11/2026). **En el borde el linaje se
//! detiene**: si una contracción dejaría la tirada sin ninguna unidad
//! completa o una expansión llevaría el tracto más allá del tope de
//! unidades, el paso no se aplica, no gasta azar y los que quedan tampoco
//! (caso límite 35). La frecuencia de cada alelo es la proporción de linajes
//! que acaban en él, y cada copia sortea el suyo con esas frecuencias
//! ([`Microsatellite::sample`]): con reemplazo, así que dos copias pueden
//! tomar el mismo linaje. El abanico es uno por locus para todas las
//! poblaciones.
//!
//! **Frecuencias por población (DTC-105).** Cada absorbido conserva su
//! frecuencia de la matriz; el abanico llena el resto en proporción a sus
//! linajes, sin el alelo que repite uno absorbido (manda la matriz); si el
//! abanico se queda vacío, el resto es de la referencia (caso límite 28).
//!
//! **Azar por identidad (F1-SSR-04, DTC-096).** El abanico usa el ámbito
//! `slippage` y el sorteo de cada copia el ámbito `repeat_genotypes`, los dos
//! con el identificador del locus (`secuencia:inicio-fin:motivo`, base 1), y
//! el segundo con el individuo: añadir un microsatélite no cambia los demás
//! (caso límite 38).
//!
//! **Limitaciones declaradas (DTC-095).** Sin genealogía: cada copia sortea
//! su alelo del abanico, con reemplazo, así que dos copias pueden compartirlo
//! (corregido el 05/12/2026, petición 13 del estudio de evaluación: decía que
//! cada copia derivaba por su cuenta), pero los individuos emparentados no
//! comparten historia, todas las poblaciones sortean del mismo abanico y el
//! espectro sale más plano que el real; el número de pasos no es un proceso
//! en el tiempo; la referencia puede llevar un alelo que ningún individuo
//! tiene; un alelo absorbido no desliza.

use std::collections::BTreeMap;

use crate::detection::Tract;
use crate::individual::{draw_copies, fixed_copies, owned_copies};
use crate::matrix::{Categorical, Draw, FREQUENCY_SUM_TOLERANCE, FixedAlleles, Matrix, Site};
use crate::reference::Reference;
use crate::rng::{LocalRng, RootSeed, WordSource, bernoulli, poisson};
use crate::stutter::longest_run;

/// Techo de la media de pasos por linaje (DTC-095): por encima la media ya no
/// cambia el resultado, solo el coste.
pub const MAX_MEAN_STEPS: f64 = 1000.0;
/// Sesgo de expansión por omisión: simétrico.
pub const DEFAULT_EXPANSION_BIAS: f64 = 0.5;

/// Las limitaciones del modelo de deslizamiento (DTC-095 y DTF-069), que
/// `scenario.json` publica con los parámetros.
pub const SLIPPAGE_LIMITATIONS: [&str; 4] = [
    "no genealogy: the alleles of a locus come from a fan of as many lineages as haplotype copies \
     in the scenario, each starting from the reference allele, and every copy draws its allele \
     from that fan with replacement, so copies can share an allele; related individuals share no \
     history, all populations share the fan, and the frequency spectrum is flatter than a real \
     population's",
    "the step count is not a process in time: a single initialisation draw, not generations",
    "the reference genome may carry an allele that no individual carries",
    "an allele absorbed from the SNV matrix does not slip",
];

/// Parámetros del deslizamiento biológico.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Slippage {
    pub mean_steps: f64,
    pub expansion_bias: f64,
}

/// Un microsatélite de la verdad.
#[derive(Clone, Debug)]
pub struct Microsatellite {
    pub tract: Tract,
    /// `secuencia:inicio-fin:motivo`, en base 1 y cerrado.
    pub id: String,
    /// El tramo `[start, end)` de cada alelo; el 0 es el de la referencia.
    pub alleles: Vec<Vec<u8>>,
    /// El sorteo del alelo de una copia, por población, o los alelos que
    /// fijó lo suministrado con genotipos por copia.
    pub draw: Draw,
}

/// Recuentos del deslizamiento y de la clasificación, para `scenario.json`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RepeatReport {
    pub detected: u64,
    pub retired: u64,
    pub absorbed_sites: u64,
    /// Copias cuyos cambios suministrados absorbidos por un tracto se anulan
    /// entre sí: llevan el alelo de la referencia y cuentan en
    /// `counts.supplied.net_null_copies` (F1-VER-07, caso límite 116).
    pub absorbed_null_copies: u64,
    pub lineages: u64,
    /// Abanicos sorteados: uno por microsatélite cuyo alelo sale del
    /// deslizamiento (no los fijados por lo suministrado con genotipos por
    /// copia, que no deslizan).
    pub fans: u64,
    pub drawn_steps: u64,
    pub applied_steps: u64,
    pub unapplied_steps: u64,
}

/// Relación de un sitio con un tracto.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Relation {
    Apart,
    Fits,
    DoesNotFit,
    /// Una inserción que cae en la primera base del tracto o delante de
    /// él según cómo se alinee: no decide ([`relation`]).
    Undecided,
}

/// El cambio de un sitio sin sus bases comunes **alineado a la izquierda**,
/// como `(inicio, fin, bases nuevas)` en base 0: se quita primero el sufijo
/// común y después el prefijo de lo que queda, al revés que [`Site::edit`].
/// En un sitio normalizado los dos coinciden.
fn left_aligned_edit(site: &Site) -> (usize, usize, &[u8]) {
    let (reference, alternate) = (&site.reference, &site.alternate);
    let suffix = reference
        .iter()
        .rev()
        .zip(alternate.iter().rev())
        .take_while(|(r, a)| r == a)
        .count();
    let prefix = reference[..reference.len() - suffix]
        .iter()
        .zip(&alternate[..alternate.len() - suffix])
        .take_while(|(r, a)| r == a)
        .count();
    (
        site.pos + prefix,
        site.end() - suffix,
        &alternate[prefix..alternate.len() - suffix],
    )
}

/// La relación se mide sobre el cambio del sitio sin sus bases comunes
/// ([`Site::edit`], `[i, f)` y sus bases nuevas): una inserción (`i = f`)
/// toca el tracto si cae en `[s, e]`; un cambio que sustituye bases, si
/// `[i, f)` corta `[s, e)`, y cabe si queda dentro sin borrar el tracto
/// entero. En un sitio normalizado es la regla de la cabecera: SNV con
/// `a ∈ [s, e)`, inserción con `a ∈ [s−1, e−1]`, deleción por sus bases.
///
/// **Una inserción en la primera base del tracto que, alineada a la
/// izquierda ([`left_aligned_edit`]), queda delante de él no decide**
/// (`Undecided`): [`Site::edit`] lleva una inserción en una tirada de bases
/// iguales hasta el final de la tirada, pegada al tracto si la tirada
/// sigue en él. Pasa con el alelo de una copia en un locus fijado (formas 2
/// y 3: el tramo entero con todos sus cambios) o con un registro de la
/// forma 2 sin normalizar. Deciden los demás sitios y cambios escritos del
/// locus, que [`classify`] juzga con él: si ninguno toca el tracto, no se
/// toca, como con frecuencias; si caben, el alelo se absorbe con
/// [`Site::edit`], que cae en el tracto (revisión de cierre de la 1.0,
/// hallazgo M1 del área A1). Si el tracto queda sin absorberlo, el sitio se
/// aplica aparte con [`Site::edit`]: una inserción en la frontera va
/// delante del alelo del tracto y no lo pisa. Por eso no se alinea ningún
/// otro cambio: una deleción de una base de la tirada, alineada a la
/// izquierda, caería fuera, y aplicada pisaría el tracto.
fn relation(site: &Site, tract: &Tract) -> Relation {
    if site.seq != tract.seq {
        return Relation::Apart;
    }
    let (s, e) = (tract.start, tract.end);
    let (start, end, bases) = site.edit();
    if start == end && start == s && left_aligned_edit(site).0 < s {
        return Relation::Undecided;
    }
    if start == end {
        return if (s..=e).contains(&start) {
            Relation::Fits
        } else {
            Relation::Apart
        };
    }
    if end <= s || start >= e {
        Relation::Apart
    } else if start >= s && end <= e && !(start == s && end == e && bases.is_empty()) {
        Relation::Fits
    } else {
        Relation::DoesNotFit
    }
}

/// Los tractos que toca un sitio, con su relación.
fn touched(site: &Site, tracts: &[Tract]) -> Vec<(usize, Relation)> {
    let first = tracts.partition_point(|t| (t.seq, t.end) < (site.seq, site.pos));
    tracts[first..]
        .iter()
        .enumerate()
        .take_while(|(_, t)| t.seq == site.seq && t.start <= site.end() + 1)
        .filter_map(|(offset, t)| match relation(site, t) {
            Relation::Apart => None,
            other => Some((first + offset, other)),
        })
        .collect()
}

/// El tramo `[s, e)` de la referencia con un sitio que cabe en él aplicado.
fn absorbed_allele(bases: &[u8], tract: &Tract, site: &Site) -> Vec<u8> {
    let (start, end, new) = site.edit();
    let mut allele = bases[tract.start..start].to_vec();
    allele.extend_from_slice(new);
    allele.extend_from_slice(&bases[end..tract.end]);
    allele
}

/// **Abanico de un tracto**: lo que cada linaje cambia en unidades
/// (positivo, expansión) y cuántos linajes acaban en cada cambio. `run_units`
/// son las unidades completas de la tirada pura más larga, la que desliza.
fn slippage_fan(
    rng: &mut impl WordSource,
    tract: &Tract,
    run_units: usize,
    max_units: usize,
    slippage: Slippage,
    lineages: u64,
    report: &mut RepeatReport,
) -> Result<BTreeMap<i64, u64>, String> {
    let complete = run_units as i64;
    let units = tract.units();
    let mut fan = BTreeMap::new();
    for _ in 0..lineages {
        let steps = poisson(rng, slippage.mean_steps)?;
        report.drawn_steps += steps;
        let mut delta = 0_i64;
        for step in 0..steps {
            let expands = units + (delta + 1) as f64 <= max_units as f64;
            let contracts = complete + delta >= 2;
            if !(expands && contracts) {
                report.unapplied_steps += steps - step;
                break;
            }
            delta += if bernoulli(rng, slippage.expansion_bias) {
                1
            } else {
                -1
            };
            report.applied_steps += 1;
        }
        *fan.entry(delta).or_insert(0) += 1;
    }
    report.lineages += lineages;
    report.fans += 1;
    Ok(fan)
}

/// El alelo de un tracto con `delta` unidades de más o de menos, ganadas o
/// perdidas al principio de la tirada que empieza en `run_start`.
pub(crate) fn stepped(tract_bases: &[u8], period: usize, run_start: usize, delta: i64) -> Vec<u8> {
    let mut allele = tract_bases[..run_start].to_vec();
    if delta >= 0 {
        for _ in 0..delta {
            allele.extend_from_slice(&tract_bases[run_start..run_start + period]);
        }
        allele.extend_from_slice(&tract_bases[run_start..]);
    } else {
        allele
            .extend_from_slice(&tract_bases[run_start + delta.unsigned_abs() as usize * period..]);
    }
    allele
}

/// Lo que fue de un tracto detectado (F1-VER-10): si se retiró y, si no,
/// cuántos sitios de la matriz absorbió.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TractFate {
    pub tract: Tract,
    pub retired: bool,
    pub absorbed_sites: u64,
}

/// Lo que deja la clasificación: la matriz sin los loci absorbidos, los
/// microsatélites en orden, lo que fue de cada tracto detectado, en el
/// orden de la detección, y los recuentos.
pub struct Classified {
    pub matrix: Matrix,
    pub repeats: Vec<Microsatellite>,
    pub fates: Vec<TractFate>,
    pub report: RepeatReport,
}

/// Los alelos que un tracto hereda de los fundadores (versión 2, entrega 23,
/// V2-SSR-04).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Inherited {
    /// Sin fundadores, o un tracto que toca lo suministrado: las reglas de la
    /// versión 1, sin mutaciones de msprime.
    No,
    /// Los alelos del tracto (el 0, el de la referencia) y el índice del de
    /// cada copia, de las repeticiones que dio msprime.
    Alleles(Vec<Vec<u8>>, Vec<u8>),
    /// Más de 256 alelos distintos, que no caben en un índice de un byte: el
    /// tracto se retira y todas las copias llevan el de la referencia.
    Retired,
}

/// El tracto en que cabe entero cada locus compuesto de la matriz, si lo hay,
/// y los tractos que se retiran porque un locus los toca sin caber (los dos
/// primeros pasos de [`classify`]).
fn targets(
    tracts: &[Tract],
    matrix: &Matrix,
    supplied_changes: &[Site],
) -> (Vec<Option<usize>>, Vec<bool>) {
    let mut retired = vec![false; tracts.len()];
    // Para cada locus compuesto: el tracto en que cabe entero, si lo hay.
    let mut target: Vec<Option<usize>> = vec![None; matrix.loci.len()];
    for (index, locus) in matrix.loci.iter().enumerate() {
        let mut touched_tracts: Vec<usize> = Vec::new();
        let mut fits = true;
        let mut apart = false;
        // Los cambios suministrados de un locus fijado: los que caen en su
        // tramo (todos sus sitios lo cubren entero; lo de otras formas no
        // comparte bases con él, F1-SNV-09).
        let changes: &[Site] = match locus.draw {
            Draw::Fixed(_) => {
                let span = &matrix.sites[locus.first];
                let first =
                    supplied_changes.partition_point(|c| (c.seq, c.pos) < (span.seq, span.pos));
                let count = supplied_changes[first..]
                    .iter()
                    .take_while(|c| c.seq == span.seq && c.pos < span.end())
                    .count();
                &supplied_changes[first..first + count]
            }
            _ => &[],
        };
        for site in matrix.sites[locus.first..locus.last].iter().chain(changes) {
            let relations = touched(site, tracts);
            if relations.is_empty() {
                apart = true;
            }
            for (tract, relation) in relations {
                if relation == Relation::Undecided {
                    continue;
                }
                fits &= relation == Relation::Fits;
                if !touched_tracts.contains(&tract) {
                    touched_tracts.push(tract);
                }
            }
        }
        match touched_tracts.as_slice() {
            [] => {}
            [only] if fits && !apart => target[index] = Some(*only),
            many => {
                for tract in many {
                    retired[*tract] = true;
                }
            }
        }
    }
    (target, retired)
}

/// Qué tractos toca la matriz `matrix` (con los cambios suministrados por
/// copia tal como se escribieron), con la misma regla que [`classify`]: los
/// que absorbería o retiraría. Con fundadores, son los que toca lo
/// suministrado, que siguen las reglas de la versión 1 y no reciben
/// mutaciones de msprime (V2-SSR-04).
#[must_use]
pub fn touched_by(tracts: &[Tract], matrix: &Matrix, supplied_changes: &[Site]) -> Vec<bool> {
    let (target, mut touched) = targets(tracts, matrix, supplied_changes);
    for tract in target.into_iter().flatten() {
        touched[tract] = true;
    }
    touched
}

/// Clasifica la matriz frente a los tractos, genera los abanicos y prepara
/// el sorteo de cada microsatélite. `lineages` son las copias haplotípicas
/// del escenario y `populations`, cuántas hay.
///
/// `supplied_changes` son los cambios suministrados por copia (formas 2 y
/// 3) tal como se escribieron, uno por `REF`/`ALT` llevado por alguna
/// copia, en orden de secuencia y posición. Un locus fijado se juzga por el
/// alelo de cada copia (sus sitios) **y** por cada uno de esos cambios, como
/// se juzgan los sitios de la forma 1 (*decidido por el responsable el
/// 21/12/2026*, PC-2; F1-SSR-05): el alelo de una copia con una deleción que
/// acaba en el ancla del tracto y una inserción en el ancla no toca el
/// tracto (sustituye bases de fuera), pero la inserción sí lo toca y la
/// deleción queda fuera, así que no cabe y el tracto se retira, como con
/// frecuencias. Hasta la 0.7.0 solo se miraba el alelo, y el tracto quedaba
/// como locus y deslizaba.
///
/// `inherited` son los alelos que cada tracto hereda de los fundadores
/// (V2-SSR-04), en el orden de `tracts`, o vacío sin fundadores. Un tracto
/// con alelos heredados no desliza ni absorbe nada: es un locus fijado con
/// el alelo de cada copia. Que la matriz no lo toque es un invariante (la
/// máscara de las tasas y el corte de las deleciones de los fundadores, y
/// lo suministrado solo toca los que no heredan, [`touched_by`]); si no se
/// cumple, es un defecto interno.
#[allow(clippy::too_many_arguments)]
pub fn classify(
    tracts: Vec<Tract>,
    matrix: Matrix,
    supplied_changes: &[Site],
    reference: &Reference,
    seed: RootSeed,
    slippage: Slippage,
    max_units: usize,
    lineages: u64,
    populations: usize,
    inherited: &[Inherited],
) -> Result<Classified, String> {
    let mut report = RepeatReport {
        detected: tracts.len() as u64,
        ..RepeatReport::default()
    };
    let inherited_of = |index: usize| inherited.get(index).unwrap_or(&Inherited::No);
    let (target, mut retired) = targets(&tracts, &matrix, supplied_changes);
    if let Some(index) = (0..tracts.len())
        .find(|&index| retired[index] && *inherited_of(index) != Inherited::No)
        .or_else(|| {
            target
                .iter()
                .flatten()
                .copied()
                .find(|&index| *inherited_of(index) != Inherited::No)
        })
    {
        return Err(format!(
            "defecto interno: la matriz toca el microsatélite heredado de los fundadores en {}:{}",
            reference.sequences[tracts[index].seq].id,
            tracts[index].start + 1
        ));
    }
    // Absorbidos por tracto, y la suma de sus frecuencias por población.
    let mut absorbed: Vec<Vec<usize>> = vec![Vec::new(); tracts.len()];
    for (index, tract) in target.iter().enumerate() {
        if let Some(tract) = tract
            && !retired[*tract]
        {
            absorbed[*tract].push(index);
        }
    }
    // Un tracto con loci fijados por lo suministrado toma sus alelos de las
    // copias, sin deslizamiento; si también le caen loci sorteados, no hay
    // forma de dar a cada copia un solo alelo y se retira.
    let mut fixed = vec![false; tracts.len()];
    for (tract, loci) in absorbed.iter_mut().enumerate() {
        if loci.is_empty() {
            continue;
        }
        // Las variantes privadas (`Draw::Owned`) llegan a la matriz después
        // de clasificar, y nunca tocan un tracto: aquí solo hay sorteados y
        // fijados.
        let is_fixed = |locus: &usize| matches!(matrix.loci[*locus].draw, Draw::Fixed(_));
        if loci.iter().all(is_fixed) {
            fixed[tract] = true;
            continue;
        }
        if loci.iter().any(is_fixed) {
            retired[tract] = true;
            loci.clear();
            continue;
        }
        let too_much = (0..populations).any(|population| {
            let sum: f64 = loci
                .iter()
                .flat_map(|locus| {
                    let locus = &matrix.loci[*locus];
                    matrix.sites[locus.first..locus.last]
                        .iter()
                        .map(|site| site.frequencies[population])
                })
                .sum();
            sum > 1.0 + FREQUENCY_SUM_TOLERANCE
        });
        if too_much {
            retired[tract] = true;
            loci.clear();
        }
    }
    let mut remove = vec![false; matrix.loci.len()];
    let mut repeats = Vec::new();
    let mut fates = Vec::with_capacity(tracts.len());
    for (index, tract) in tracts.into_iter().enumerate() {
        if let Inherited::Alleles(alleles, copies) = inherited_of(index) {
            let id = format!(
                "{}:{}-{}:{}",
                reference.sequences[tract.seq].id,
                tract.start + 1,
                tract.end,
                String::from_utf8_lossy(&tract.motif)
            );
            fates.push(TractFate {
                tract: tract.clone(),
                retired: false,
                absorbed_sites: 0,
            });
            repeats.push(Microsatellite {
                tract,
                id,
                alleles: alleles.clone(),
                draw: Draw::Fixed(copies.clone().into()),
            });
            continue;
        }
        if retired[index] || *inherited_of(index) == Inherited::Retired {
            report.retired += 1;
            fates.push(TractFate {
                tract,
                retired: true,
                absorbed_sites: 0,
            });
            continue;
        }
        let absorbed_before = report.absorbed_sites;
        let bases = &reference.sequences[tract.seq].bases;
        let reference_allele = bases[tract.start..tract.end].to_vec();
        let id = format!(
            "{}:{}-{}:{}",
            reference.sequences[tract.seq].id,
            tract.start + 1,
            tract.end,
            String::from_utf8_lossy(&tract.motif)
        );
        if fixed[index] {
            // Con más de 256 alelos distintos no cabe un índice de un byte:
            // el tracto se retira, como lo que no cabe, y los cambios
            // siguen en la matriz con el alelo de cada copia.
            let Some((alleles, copies, null)) =
                fixed_alleles(&matrix, &absorbed[index], bases, &tract)
            else {
                report.retired += 1;
                fates.push(TractFate {
                    tract,
                    retired: true,
                    absorbed_sites: 0,
                });
                continue;
            };
            report.absorbed_null_copies += null;
            for locus in &absorbed[index] {
                remove[*locus] = true;
                let locus = &matrix.loci[*locus];
                report.absorbed_sites += (locus.last - locus.first) as u64;
            }
            fates.push(TractFate {
                tract: tract.clone(),
                retired: false,
                absorbed_sites: report.absorbed_sites - absorbed_before,
            });
            repeats.push(Microsatellite {
                tract,
                id,
                alleles,
                draw: Draw::Fixed(copies.into()),
            });
            continue;
        }
        // Los absorbidos: alelo y frecuencias por población.
        let mut matrix_alleles: Vec<(Vec<u8>, &[f64])> = Vec::new();
        for locus in &absorbed[index] {
            remove[*locus] = true;
            let locus = &matrix.loci[*locus];
            for site in &matrix.sites[locus.first..locus.last] {
                matrix_alleles.push((absorbed_allele(bases, &tract, site), &site.frequencies));
                report.absorbed_sites += 1;
            }
        }
        let mut rng: LocalRng = seed.stream("slippage", &[&id]);
        // Todo tracto detectado empieza por dos copias de su motivo
        // (`detection::minimal_trim`): tiene al menos una tirada.
        let (run_start, run_units) = longest_run(&reference_allele, &tract.motif)
            .expect("a detected tract starts with two copies of its motif");
        let fan = slippage_fan(
            &mut rng,
            &tract,
            run_units,
            max_units,
            slippage,
            lineages,
            &mut report,
        )?;
        let period = tract.motif.len();
        // Manda la matriz: el alelo del abanico que repite uno absorbido sale.
        let fan: Vec<(Vec<u8>, u64)> = fan
            .into_iter()
            .map(|(delta, count)| (stepped(&reference_allele, period, run_start, delta), count))
            .filter(|(allele, _)| !matrix_alleles.iter().any(|(other, _)| other == allele))
            .collect();
        let mut alleles: Vec<Vec<u8>> = fan
            .iter()
            .map(|(allele, _)| allele.clone())
            .chain(matrix_alleles.iter().map(|(allele, _)| allele.clone()))
            .filter(|allele| *allele != reference_allele)
            .collect();
        alleles.sort_by(|left, right| (left.len(), left).cmp(&(right.len(), right)));
        alleles.dedup();
        alleles.insert(0, reference_allele);
        if alleles.len() > 256 {
            // Cuántos vienen de los sitios absorbidos y cuántos del
            // abanico, para que el consejo apunte a lo que sobra.
            let mut absorbed_alleles: Vec<&Vec<u8>> = matrix_alleles
                .iter()
                .map(|(allele, _)| allele)
                .filter(|allele| **allele != alleles[0])
                .collect();
            absorbed_alleles.sort();
            absorbed_alleles.dedup();
            let from_sites = absorbed_alleles.len();
            return Err(format!(
                "el microsatélite {id} tiene {} alelos (máximo 256): la referencia, {from_sites} \
                 de los {} sitios de la matriz que absorbe y {} del deslizamiento; baje la \
                 media de pasos o, si sobran los absorbidos, la densidad de SNV o el número \
                 de sitios suministrados dentro del tracto",
                alleles.len(),
                matrix_alleles.len(),
                alleles.len() - 1 - from_sites
            ));
        }
        let position = |allele: &Vec<u8>| {
            alleles
                .iter()
                .position(|other| other == allele)
                .expect("every allele is listed")
        };
        let fan_total: u64 = fan.iter().map(|(_, count)| count).sum();
        let weights = (0..populations)
            .map(|population| {
                let mut weights = vec![0.0; alleles.len()];
                let mut matrix_sum = 0.0;
                for (allele, frequencies) in &matrix_alleles {
                    weights[position(allele)] += frequencies[population];
                    matrix_sum += frequencies[population];
                }
                let rest = (1.0 - matrix_sum).max(0.0);
                if fan_total > 0 {
                    for (allele, count) in &fan {
                        weights[position(allele)] += rest * *count as f64 / fan_total as f64;
                    }
                } else {
                    weights[0] += rest;
                }
                Categorical::new(&weights)
            })
            .collect();
        fates.push(TractFate {
            tract: tract.clone(),
            retired: false,
            absorbed_sites: report.absorbed_sites - absorbed_before,
        });
        repeats.push(Microsatellite {
            tract,
            id,
            alleles,
            draw: Draw::Sampled(weights),
        });
    }
    Ok(Classified {
        matrix: matrix.without_loci(&remove),
        repeats,
        fates,
        report,
    })
}

/// **Alelos de un tracto fijado por lo suministrado** (F1-SSR-05 con
/// genotipos por copia): el de cada copia es el tracto de la referencia con
/// los cambios que lleva en los loci absorbidos; los distintos de la
/// referencia, ordenados por longitud y bytes, tras ella. Devuelve los
/// alelos, el índice del de cada copia y cuántas copias llevan algún cambio
/// absorbido y quedan como la referencia (sus cambios se anulan: copias
/// nulas, F1-VER-07), o `None` si son más de 256 (no caben en un byte).
fn fixed_alleles(
    matrix: &Matrix,
    loci: &[usize],
    bases: &[u8],
    tract: &Tract,
) -> Option<(Vec<Vec<u8>>, Vec<u8>, u64)> {
    let rows: Vec<(&FixedAlleles, usize)> = loci
        .iter()
        .map(|locus| {
            let locus = &matrix.loci[*locus];
            let Draw::Fixed(copies) = &locus.draw else {
                unreachable!("only fixed loci reach a fixed tract");
            };
            (copies, locus.first)
        })
        .collect();
    let copies = rows.first().map_or(0, |(row, _)| row.len());
    let mut per_copy: Vec<Vec<u8>> = Vec::with_capacity(copies);
    let mut edits: Vec<(usize, usize, &[u8])> = Vec::new();
    let reference_allele = &bases[tract.start..tract.end];
    // Copias con algún cambio absorbido que queda como la referencia.
    let mut null = 0;
    for copy in 0..copies {
        edits.clear();
        for (row, first) in &rows {
            let allele = row.get(copy);
            if allele > 0 {
                edits.push(matrix.sites[first + usize::from(allele) - 1].edit());
            }
        }
        edits.sort_by_key(|(start, end, _)| (*start, *end));
        let mut allele = Vec::with_capacity(tract.len() + 8);
        let mut cursor = tract.start;
        for (start, end, new) in &edits {
            allele.extend_from_slice(&bases[cursor..*start]);
            allele.extend_from_slice(new);
            cursor = *end;
        }
        allele.extend_from_slice(&bases[cursor..tract.end]);
        if !edits.is_empty() && allele == reference_allele {
            null += 1;
        }
        per_copy.push(allele);
    }
    let mut alleles: Vec<Vec<u8>> = per_copy
        .iter()
        .filter(|allele| allele.as_slice() != reference_allele)
        .cloned()
        .collect();
    alleles.sort_by(|left, right| (left.len(), left).cmp(&(right.len(), right)));
    alleles.dedup();
    alleles.insert(0, reference_allele.to_vec());
    if alleles.len() > 256 {
        return None;
    }
    let index: BTreeMap<&[u8], u8> = alleles
        .iter()
        .enumerate()
        .take(256)
        .map(|(index, allele)| (allele.as_slice(), index as u8))
        .collect();
    let genotypes = per_copy
        .iter()
        .map(|allele| {
            *index
                .get(allele.as_slice())
                .expect("every copy's allele is listed and indexed in one byte")
        })
        .collect();
    Some((alleles, genotypes, null))
}

impl Microsatellite {
    /// El alelo de cada copia de un individuo, que se añade a `out` (un byte
    /// por copia): sorteado con un flujo propio del locus y del individuo, o
    /// copiado de la columna `column` si lo fijó lo suministrado.
    #[allow(clippy::too_many_arguments)]
    pub fn sample(
        &self,
        seed: RootSeed,
        individual: &str,
        column: usize,
        population: usize,
        inbreeding_threshold: Option<f64>,
        ploidy: usize,
        out: &mut Vec<u8>,
    ) {
        match &self.draw {
            Draw::Fixed(copies) => fixed_copies(copies, column, ploidy, out),
            // Las variantes privadas no se absorben (se colocan fuera de los
            // tractos, F1-PRIV-02); el brazo existe para que ninguna clase de
            // sorteo caiga en el de los sorteados.
            Draw::Owned(carriers) => owned_copies(carriers, column, ploidy, out),
            Draw::Sampled(weights) => {
                let mut rng = seed.stream("repeat_genotypes", &[individual, &self.id]);
                draw_copies(
                    &mut rng,
                    &weights[population],
                    inbreeding_threshold,
                    ploidy,
                    out,
                );
            }
        }
    }

    /// El inicio del registro del VCF: la base de anclaje.
    #[must_use]
    pub fn record_start(&self) -> usize {
        self.tract.start - 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detection::{Criteria, detect};
    use crate::individual::inbreeding_threshold;
    use crate::matrix::tests::{reference_of, site};
    use crate::matrix::{Matrix, build};

    fn weights(repeat: &Microsatellite) -> &[Categorical] {
        let Draw::Sampled(weights) = &repeat.draw else {
            panic!("sampled");
        };
        weights
    }

    const NO_SLIPPAGE: Slippage = Slippage {
        mean_steps: 0.0,
        expansion_bias: 0.5,
    };

    fn classify_sites(
        bases: &[u8],
        sites: Vec<Site>,
        slippage: Slippage,
        lineages: u64,
    ) -> Classified {
        try_classify(bases, sites, slippage, lineages).unwrap()
    }

    fn try_classify(
        bases: &[u8],
        sites: Vec<Site>,
        slippage: Slippage,
        lineages: u64,
    ) -> Result<Classified, String> {
        let reference = reference_of(bases);
        let tracts = detect(&reference, &Criteria::default());
        let matrix = build(sites, &reference, false).unwrap();
        classify(
            tracts,
            matrix,
            &[],
            &reference,
            RootSeed::from_bytes([41; 32]),
            slippage,
            200,
            lineages,
            1,
            &[],
        )
    }

    /// `G (CA)×12 T` con el tracto en las bases 2..25 (base 1).
    fn ca12() -> Vec<u8> {
        let mut bases = b"TTG".to_vec();
        bases.extend_from_slice(&b"CA".repeat(12));
        bases.extend_from_slice(b"TTGC");
        bases
    }

    /// Lo de `rows` (forma 3, dos diploides «A» y «B») reunido en loci
    /// fijados.
    fn fixed_matrix(bases: &[u8], rows: &str) -> Matrix {
        let reference = reference_of(bases);
        let individuals = ["A".to_owned(), "B".to_owned()];
        let changes = crate::supplied::parse_changes(
            &format!("{}\n{rows}", crate::supplied::CHANGES_HEADER),
            &reference,
            &individuals,
            2,
            0,
        )
        .unwrap();
        crate::supplied::build_fixed(changes, &reference, &individuals, 2, &["c.tsv".to_owned()])
            .unwrap()
            .0
    }

    /// Como [`fixed_matrix`], y además los cambios tal como se escribieron,
    /// en el orden en que los recibe [`classify`].
    fn fixed_matrix_and_changes(bases: &[u8], rows: &str) -> (Matrix, Vec<Site>) {
        fixed_matrix_and_changes_on(&reference_of(bases), rows)
    }

    fn fixed_matrix_and_changes_on(reference: &Reference, rows: &str) -> (Matrix, Vec<Site>) {
        let individuals = ["A".to_owned(), "B".to_owned()];
        let changes = crate::supplied::parse_changes(
            &format!("{}\n{rows}", crate::supplied::CHANGES_HEADER),
            reference,
            &individuals,
            2,
            0,
        )
        .unwrap();
        let mut sites: Vec<Site> = changes.iter().map(|c| c.site.clone()).collect();
        sites.sort_unstable_by_key(|site| (site.seq, site.pos));
        let (matrix, _) = crate::supplied::build_fixed(
            changes,
            reference,
            &individuals,
            2,
            &["c.tsv".to_owned()],
        )
        .unwrap();
        (matrix, sites)
    }

    /// **PC-2 del responsable (21/12/2026)**: con genotipos por copia, una
    /// copia con una deleción que acaba en el ancla del tracto (`4 CTG>C`,
    /// que borra la `G` de la 6) y una inserción en el ancla (`6 G>GCA`)
    /// tiene el alelo `[5, 7) → CA`, que sustituye bases de fuera y, mirado
    /// solo, no toca el tracto: hasta la 0.7.0 el tracto quedaba como locus
    /// y deslizaba. Mirando cada cambio, como con frecuencias, la inserción
    /// lo toca y la deleción queda fuera: no cabe y se retira, y los cambios
    /// siguen en la matriz. Igual con un SNP en el ancla (`6 G>T`) en lugar
    /// de la deleción. La inserción sola en el ancla cabe y se absorbe.
    /// Muere si [`classify`] solo mira el alelo de cada copia.
    #[test]
    fn a_copy_changing_the_anchor_and_inserting_on_it_retires_the_tract() {
        let mut bases = b"GATCTG".to_vec();
        bases.extend_from_slice(&b"CA".repeat(12));
        bases.extend_from_slice(b"TTGC");
        assert_eq!(&bases[3..6], b"CTG");
        let slippage = Slippage {
            mean_steps: 3.0,
            expansion_bias: 0.5,
        };
        let classify_rows = |rows: &str| {
            let reference = reference_of(&bases);
            let (matrix, changes) = fixed_matrix_and_changes(&bases, rows);
            classify(
                detect(&reference, &Criteria::default()),
                matrix,
                &changes,
                &reference,
                RootSeed::from_bytes([41; 32]),
                slippage,
                200,
                4,
                1,
                &[],
            )
            .unwrap()
        };
        for rows in [
            "A\t1\tchr1\t4\tCTG\tC\nA\t1\tchr1\t6\tG\tGCA\n",
            "A\t1\tchr1\t6\tG\tT\nA\t1\tchr1\t6\tG\tGCA\n",
        ] {
            let out = classify_rows(rows);
            assert_eq!(out.report.detected, 1, "{rows}");
            assert_eq!(out.report.retired, 1, "{rows}");
            assert!(out.repeats.is_empty(), "{rows}");
            assert_eq!(out.report.absorbed_sites, 0, "{rows}");
            assert_eq!(out.matrix.loci.len(), 1, "{rows}");
        }
        let alone = classify_rows("A\t1\tchr1\t6\tG\tGCA\n");
        assert_eq!(alone.report.retired, 0);
        assert_eq!(alone.report.absorbed_sites, 1);
        assert!(alone.matrix.loci.is_empty());
        assert_eq!(
            alone.repeats[0].alleles,
            [b"CA".repeat(12), b"CA".repeat(13)]
        );
    }

    /// **PC-2, límites del recorte** (revisión de la entrega 15, hallazgo
    /// menor m1): con un locus fijado solo se juzgan los cambios que caen en
    /// su tramo y en su secuencia. Un SNP en la última base de un `(CA)×12`
    /// (`30 A>G`) se absorbe aunque otra copia lleve un SNP pegado detrás
    /// (`31 T>G`, otro locus: no comparten bases); muere si el recorte llega
    /// a la base siguiente al tramo (`<=` en vez de `<`). Y un SNP en otra
    /// secuencia (`chr2:5 C>T`) que va detrás en el orden de los cambios
    /// tampoco cuenta; muere si se quita la comprobación de la secuencia.
    #[test]
    fn only_the_supplied_changes_inside_a_fixed_locus_are_judged_with_it() {
        let mut bases = b"GATCTG".to_vec();
        bases.extend_from_slice(&b"CA".repeat(12));
        bases.extend_from_slice(b"TTGC");
        assert_eq!(&bases[29..31], b"AT");
        let mut two = reference_of(&bases);
        two.sequences.push(crate::reference::Sequence {
            id: "chr2".to_owned(),
            bases: b"GATGCATGCTGA".to_vec(),
        });
        assert_eq!(two.sequences[1].bases[4], b'C');
        for (reference, rows) in [
            (
                reference_of(&bases),
                "A\t1\tchr1\t30\tA\tG\nA\t2\tchr1\t31\tT\tG\n",
            ),
            (two, "A\t1\tchr1\t20\tA\tG\nB\t1\tchr2\t5\tC\tT\n"),
        ] {
            let (matrix, changes) = fixed_matrix_and_changes_on(&reference, rows);
            assert_eq!(matrix.loci.len(), 2, "{rows}");
            let out = classify(
                detect(&reference, &Criteria::default()),
                matrix,
                &changes,
                &reference,
                RootSeed::from_bytes([41; 32]),
                Slippage {
                    mean_steps: 3.0,
                    expansion_bias: 0.5,
                },
                200,
                4,
                1,
                &[],
            )
            .unwrap();
            assert_eq!(out.report.detected, 1, "{rows}");
            assert_eq!(out.report.retired, 0, "{rows}");
            assert_eq!(out.report.absorbed_sites, 1, "{rows}");
            assert_eq!(out.repeats.len(), 1, "{rows}");
            assert_eq!(out.matrix.loci.len(), 1, "{rows}");
        }
    }

    /// **Una inserción pegada al ancla no toca el tracto** (revisión de
    /// cierre de la 1.0, hallazgo M1 del área A1; F1-SSR-05, F1-SNV-09). Con
    /// genotipos por copia, el alelo de un locus fijado es el tramo entero
    /// con los cambios de la copia; recortado empezando por el prefijo, una
    /// inserción en una tirada que sigue en la primera base del tracto queda
    /// pegada a él y parecía tocarlo. Dos casos que encontró la revisión,
    /// con ningún cambio escrito que toque el tracto:
    ///
    /// - un `(CT)×9` en 31-48 con el ancla `C` en la 30: A#1 lleva
    ///   `26 TCACC>T` (borra 27-30, acaba en el ancla) y B#1 `28 A>ACCC`
    ///   (inserta delante de la tirada `C29 C30 C31`); el alelo de B#1,
    ///   `TCACC>TCACCCCC`, recortado por el prefijo es una inserción en la
    ///   31;
    /// - un `(AC)×13` en 28-53 con el ancla `A` en la 27: A#2 lleva
    ///   `26 CA>C` y `26 C>CAAA`, y su alelo `CA>CAAA` recortado por el
    ///   prefijo es una inserción en la 28.
    ///
    /// El tracto queda como locus, sin absorber nada, y desliza (como con
    /// frecuencias, forma 1). Muere si [`relation`] mide con
    /// [`Site::edit`]: el tracto se retira.
    #[test]
    fn an_insertion_next_to_the_anchor_in_a_fixed_locus_does_not_touch_the_tract() {
        let slippage = Slippage {
            mean_steps: 1.0,
            expansion_bias: 0.5,
        };
        for (bases, rows, tract) in [
            (
                "TCCTGTTATGAGGTTTTATTAATTTTCACCCTCTCTCTCTCTCTCTCTATTTACTCCTAGATTTCAATCATCCAAGAT",
                "A\t1\tchr1\t26\tTCACC\tT\nB\t1\tchr1\t28\tA\tACCC\n",
                (30, 48),
            ),
            (
                "AGGCCTCCGCGATTAGTATTGAACACAACACACACACACACACACACACACACCACAACAACAAGTGTTAGAAACCAAGCGG",
                "A\t2\tchr1\t26\tCA\tC\nA\t2\tchr1\t26\tC\tCAAA\n",
                (27, 53),
            ),
        ] {
            let reference = reference_of(bases.as_bytes());
            let tracts = detect(&reference, &Criteria::default());
            assert_eq!(tracts.len(), 1, "{rows}");
            assert_eq!((tracts[0].start, tracts[0].end), tract, "{rows}");
            let (matrix, changes) = fixed_matrix_and_changes(bases.as_bytes(), rows);
            assert_eq!(matrix.loci.len(), 1, "{rows}");
            let locus = &matrix.loci[0];
            let locus_site = matrix.sites[locus.first..locus.last]
                .iter()
                .find(|site| site.alternate.len() > site.reference.len())
                .expect("the inserting copy's allele");
            // El alelo recortado por el prefijo cae en el tracto; alineado a
            // la izquierda, no.
            let (start, end, _) = locus_site.edit();
            assert_eq!((start, end), (tract.0, tract.0), "{rows}");
            let (start, end, _) = left_aligned_edit(locus_site);
            assert!(start == end && start < tract.0, "{rows}");
            let out = classify(
                tracts,
                matrix,
                &changes,
                &reference,
                RootSeed::from_bytes([41; 32]),
                slippage,
                200,
                4,
                1,
                &[],
            )
            .unwrap();
            assert_eq!(out.report.retired, 0, "{rows}");
            assert_eq!(out.report.absorbed_sites, 0, "{rows}");
            assert_eq!(out.matrix.loci.len(), 1, "{rows}");
            assert_eq!(out.repeats.len(), 1, "{rows}");
            assert!(
                matches!(out.repeats[0].draw, Draw::Sampled(_)),
                "{rows}: the tract slides"
            );
            assert_eq!(out.report.fans, 1, "{rows}");
        }
    }

    /// **Solo la inserción en la frontera se alinea a la izquierda**
    /// (revisión de cierre de la 1.0, hallazgo M1 del área A1). Un `(CA)×8`
    /// con el ancla `C` en la 6: una copia lleva `6 CCA>C` (borra la `CA`
    /// de 7-8) y `6 C>CA` (inserta una `A` tras el ancla); los dos caben, y
    /// su alelo `CCA>CA` borra una `C` de la tirada `C6 C7`. Recortado por
    /// el prefijo, como se aplica, borra la 7, dentro del tracto; alineado a
    /// la izquierda borraría el ancla. El tracto queda con su alelo
    /// absorbido, como con frecuencias. Muere si todo cambio se mide
    /// alineado a la izquierda: el alelo queda fuera mientras los cambios
    /// caben, y el tracto se retira (y un registro de la forma 2 `6 CCA>CA`
    /// solo, juzgado fuera, se aplicaría dentro del tracto deslizado: el
    /// programa aborta con un defecto interno).
    #[test]
    fn a_deletion_in_a_run_reaching_the_tract_is_judged_as_applied() {
        let mut bases = b"GATCTC".to_vec();
        bases.extend_from_slice(&b"CA".repeat(8));
        bases.extend_from_slice(b"TTGC");
        let reference = reference_of(&bases);
        let tracts = detect(&reference, &Criteria::default());
        assert_eq!(tracts.len(), 1);
        assert_eq!((tracts[0].start, tracts[0].end), (6, 22));
        let (matrix, changes) =
            fixed_matrix_and_changes(&bases, "A\t1\tchr1\t6\tCCA\tC\nA\t1\tchr1\t6\tC\tCA\n");
        assert_eq!(matrix.loci.len(), 1);
        let allele = &matrix.sites[matrix.loci[0].first];
        assert_eq!(
            (allele.reference.as_slice(), allele.alternate.as_slice()),
            (&b"CCA"[..], &b"CA"[..])
        );
        assert_eq!(left_aligned_edit(allele).0, 5, "the anchor, aligned left");
        assert_eq!(allele.edit().0, 6, "inside, as applied");
        let out = classify(
            tracts,
            matrix,
            &changes,
            &reference,
            RootSeed::from_bytes([41; 32]),
            Slippage {
                mean_steps: 3.0,
                expansion_bias: 0.5,
            },
            200,
            4,
            1,
            &[],
        )
        .unwrap();
        assert_eq!(out.report.retired, 0);
        assert_eq!(out.report.absorbed_sites, 1);
        assert!(out.matrix.loci.is_empty());
        let mut shorter = b"CA".repeat(8);
        shorter.remove(0);
        assert_eq!(out.repeats[0].alleles, [b"CA".repeat(8), shorter]);
    }

    /// **El alelo ambiguo no decide; deciden los cambios** (revisión de
    /// cierre de la 1.0, hallazgo M1 del área A1). Un `T×9` en 6-14 con el
    /// ancla `A` en la 5: una copia lleva `5 ATT>A` (borra 6-7) y
    /// `5 A>AATT` (inserta `ATT` tras el ancla); los dos caben. Su alelo,
    /// `ATT>AATT`, es una `A` insertada: recortada por el prefijo, en la 6
    /// (dentro); alineada a la izquierda, delante del ancla (fuera). Como
    /// con frecuencias, el tracto queda y absorbe el alelo. Muere si la
    /// inserción ambigua cuenta como fuera (el tracto se retira); si cuenta
    /// como dentro, muere
    /// `an_insertion_next_to_the_anchor_in_a_fixed_locus_does_not_touch_the_tract`.
    #[test]
    fn an_ambiguous_allele_defers_to_its_written_changes() {
        let mut bases = b"GCGCA".to_vec();
        bases.extend_from_slice(&[b'T'; 9]);
        bases.extend_from_slice(b"GCGCA");
        let reference = reference_of(&bases);
        let tracts = detect(&reference, &Criteria::default());
        assert_eq!(tracts.len(), 1);
        assert_eq!((tracts[0].start, tracts[0].end), (5, 14));
        let (matrix, changes) =
            fixed_matrix_and_changes(&bases, "A\t1\tchr1\t5\tATT\tA\nA\t1\tchr1\t5\tA\tAATT\n");
        let allele = &matrix.sites[matrix.loci[0].first];
        assert_eq!(
            (allele.reference.as_slice(), allele.alternate.as_slice()),
            (&b"ATT"[..], &b"AATT"[..])
        );
        assert_eq!(allele.edit().0, 5);
        assert!(left_aligned_edit(allele).0 < 5);
        let out = classify(
            tracts,
            matrix,
            &changes,
            &reference,
            RootSeed::from_bytes([41; 32]),
            NO_SLIPPAGE,
            200,
            4,
            1,
            &[],
        )
        .unwrap();
        assert_eq!(out.report.retired, 0);
        assert_eq!(out.report.absorbed_sites, 1);
        let mut longer = vec![b'A'];
        longer.extend_from_slice(&[b'T'; 9]);
        assert_eq!(out.repeats[0].alleles, [vec![b'T'; 9], longer]);
    }

    /// **D3 del responsable (hallazgo M2 de la revisión)**: un tracto con
    /// alelos fijados que pasan de 256 se retira, como lo que no cabe, en vez
    /// de abortar, y cada copia conserva su alelo en la matriz. Cinco SNP en
    /// las `C` de un `(CA)×15` sobre 150 diploides: la copia `k` lleva en el
    /// SNP `j` la cifra `j` de `k` en base 4 (0 nada; 1, 2 y 3, `A`, `G` y
    /// `T`), y salen 300 alelos distintos. Muere si se sube el tope (la
    /// copia sin índice de un byte hace saltar el `expect`) o si el tracto se
    /// queda.
    #[test]
    fn a_fixed_tract_with_more_than_256_alleles_is_retired() {
        let mut bases = b"TTG".to_vec();
        bases.extend_from_slice(&b"CA".repeat(15));
        bases.extend_from_slice(b"TTGC");
        let reference = reference_of(&bases);
        let individuals: Vec<String> = (0..150).map(|i| format!("I{i}")).collect();
        let positions = [6, 10, 14, 18, 22];
        let digit = |copy: usize, snp: usize| (copy >> (2 * snp)) & 3;
        let mut rows = String::new();
        for copy in 0..300 {
            for (snp, position) in positions.iter().enumerate() {
                if digit(copy, snp) > 0 {
                    rows.push_str(&format!(
                        "{}\t{}\tchr1\t{position}\tC\t{}\n",
                        individuals[copy / 2],
                        copy % 2 + 1,
                        char::from(b"AGT"[digit(copy, snp) - 1])
                    ));
                }
            }
        }
        let changes = crate::supplied::parse_changes(
            &format!("{}\n{rows}", crate::supplied::CHANGES_HEADER),
            &reference,
            &individuals,
            2,
            0,
        )
        .unwrap();
        let (matrix, _) = crate::supplied::build_fixed(
            changes,
            &reference,
            &individuals,
            2,
            &["c.tsv".to_owned()],
        )
        .unwrap();
        let out = classify(
            detect(&reference, &Criteria::default()),
            matrix,
            &[],
            &reference,
            RootSeed::from_bytes([41; 32]),
            NO_SLIPPAGE,
            200,
            300,
            1,
            &[],
        )
        .unwrap();
        assert!(out.repeats.is_empty());
        assert_eq!(out.report.retired, 1);
        assert_eq!(out.matrix.loci.len(), 5);
        for (snp, locus) in out.matrix.loci.iter().enumerate() {
            assert_eq!(out.matrix.sites[locus.first].pos + 1, positions[snp]);
            let Draw::Fixed(row) = &locus.draw else {
                panic!("fixed");
            };
            for (copy, allele) in row.to_vec().iter().enumerate() {
                assert_eq!(
                    usize::from(*allele),
                    digit(copy, snp),
                    "copy {copy}, SNP {snp}"
                );
            }
        }
    }

    fn classify_matrix(bases: &[u8], matrix: Matrix, slippage: Slippage) -> Classified {
        let reference = reference_of(bases);
        classify(
            detect(&reference, &Criteria::default()),
            matrix,
            &[],
            &reference,
            RootSeed::from_bytes([41; 32]),
            slippage,
            200,
            4,
            1,
            &[],
        )
        .unwrap()
    }

    /// **Un tracto que solo tocan genotipos suministrados** (formas 2 y 3)
    /// toma sus alelos de las copias, sin deslizamiento aunque la media de
    /// pasos sea 3: A#1 lleva el SNP `10 C>T`, A#2 la deleción `3 GCA>G`
    /// (dos loci distintos), B#1 los dos y B#2 nada. Si además lo toca un
    /// sitio sorteado, o un cambio suministrado no cabe (cruza el borde), el
    /// tracto se retira y los cambios siguen en la matriz.
    #[test]
    fn a_tract_touched_by_supplied_genotypes_takes_its_alleles_from_the_copies() {
        let slippage = Slippage {
            mean_steps: 3.0,
            expansion_bias: 0.5,
        };
        let rows = "A\t1\tchr1\t10\tC\tT\n\
                    A\t2\tchr1\t3\tGCA\tG\n\
                    B\t1\tchr1\t10\tC\tT\n\
                    B\t1\tchr1\t3\tGCA\tG\n";
        let out = classify_matrix(&ca12(), fixed_matrix(&ca12(), rows), slippage);
        assert!(out.matrix.sites.is_empty());
        assert_eq!(out.report.absorbed_sites, 2);
        assert_eq!(out.report.lineages, 0);
        let repeat = &out.repeats[0];
        let mut snp = b"CA".repeat(12);
        snp[6] = b'T';
        let mut both = b"CA".repeat(11);
        both[4] = b'T';
        assert_eq!(
            repeat.alleles,
            [b"CA".repeat(12), b"CA".repeat(11), both, snp]
        );
        let Draw::Fixed(copies) = &repeat.draw else {
            panic!("fixed");
        };
        assert_eq!(copies.to_vec(), [3, 1, 2, 0]);
        let mut out_alleles = Vec::new();
        repeat.sample(
            RootSeed::from_bytes([1; 32]),
            "B",
            1,
            0,
            None,
            2,
            &mut out_alleles,
        );
        assert_eq!(out_alleles, [2, 0]);

        let fixed = fixed_matrix(&ca12(), "A\t1\tchr1\t10\tC\tT\n");
        let sampled = build(vec![site(14, "C", "G", 0.3)], &reference_of(&ca12()), false).unwrap();
        let mixed = Matrix::merge(
            vec![(fixed, "f".to_owned()), (sampled, "s".to_owned())],
            &reference_of(&ca12()),
        )
        .unwrap();
        let out = classify_matrix(&ca12(), mixed, slippage);
        assert!(out.repeats.is_empty());
        assert_eq!((out.report.retired, out.matrix.sites.len()), (1, 2));

        let crossing = fixed_matrix(&ca12(), "B\t2\tchr1\t26\tCAT\tC\n");
        let out = classify_matrix(&ca12(), crossing, slippage);
        assert!(out.repeats.is_empty());
        assert_eq!(out.matrix.sites.len(), 1);
    }

    /// Caso límite 23: quitar una `CA` de `G(CA)12T` es, normalizado,
    /// `3 GCA>G`, anclado fuera del tracto. «Tocar» se mide por bases
    /// borradas: la deleción se absorbe como el alelo `(CA)11`, y el tracto
    /// sigue. Muere contra una regla por posición del ancla.
    #[test]
    fn a_deletion_anchored_before_the_tract_touches_it_by_its_bases() {
        let out = classify_sites(&ca12(), vec![site(3, "GCA", "G", 0.3)], NO_SLIPPAGE, 10);
        assert!(out.matrix.sites.is_empty());
        assert_eq!(out.report.absorbed_sites, 1);
        assert_eq!(out.repeats.len(), 1);
        assert_eq!(out.repeats[0].alleles, [b"CA".repeat(12), b"CA".repeat(11)]);
    }

    /// Caso límite 24: una deleción anclada en la última base del tracto no
    /// lo toca: no se absorbe, no retira el tracto y nada se rechaza.
    #[test]
    fn a_deletion_anchored_on_the_last_tract_base_does_not_touch_it() {
        let out = classify_sites(&ca12(), vec![site(27, "AT", "A", 0.3)], NO_SLIPPAGE, 10);
        assert_eq!(out.matrix.sites.len(), 1);
        assert_eq!(out.repeats.len(), 1);
        assert_eq!(out.report.retired, 0);
    }

    /// Caso límite 25: una deleción que borra el tracto entero no cabe: el
    /// tracto se retira y la deleción sigue en la matriz. Una que cruza el
    /// borde derecho, tampoco (el izquierdo, en
    /// `a_composite_locus_with_a_site_outside_or_a_deletion_crossing_the_left_border_retires`).
    #[test]
    fn deleting_the_whole_tract_or_crossing_a_border_retires_it() {
        let whole = format!("G{}", "CA".repeat(12));
        let out = classify_sites(&ca12(), vec![site(3, &whole, "G", 0.3)], NO_SLIPPAGE, 10);
        assert!(out.repeats.is_empty());
        assert_eq!(out.report.retired, 1);
        assert_eq!(out.matrix.sites.len(), 1);
        let crossing = classify_sites(&ca12(), vec![site(26, "CAT", "C", 0.3)], NO_SLIPPAGE, 10);
        assert!(crossing.repeats.is_empty());
        assert_eq!(crossing.matrix.sites.len(), 1);
    }

    /// Las dos guardas de la absorción que el caso 25 no ejercita, con el
    /// escenario que encontró la revisión: un locus compuesto con un sitio
    /// que toca el tracto (`37 G>GT`, inserción en su ancla) y otro que no
    /// (`37 G>A`, el SNV del ancla) no cabe; una deleción que cruza el borde
    /// izquierdo de un `(CA)×10` (`95 GTC>G`, borra la base anterior y la
    /// primera del tracto) tampoco. Los dos tractos se retiran, los tres
    /// sitios siguen en la matriz y el tercer tracto queda. Sin cualquiera de
    /// las dos guardas, la clasificación absorbe un sitio que no cabe y
    /// aborta al construir su alelo.
    #[test]
    fn a_composite_locus_with_a_site_outside_or_a_deletion_crossing_the_left_border_retires() {
        let bases = concat!(
            "TGACTGCATGCTAGCATGCATCGATGCTAGTCAGTCGCACACACACACACACACACATTG",
            "ACTGCATGCTAGCATGCATCGATGCTAGTCAGTCGTCACACACACACACACACACATTGA",
            "CTGCATGCTAGCATGCATCGATGCTAGTCAGTCAAAAAAAAAAAAGTGACTGCATGCTAG",
            "CATGCATCGATGCTAGTCAGTC",
        );
        let sites = vec![
            site(37, "G", "A", 0.2),
            site(37, "G", "GT", 0.2),
            site(95, "GTC", "G", 0.3),
        ];
        assert_eq!(&bases[36..37], "G");
        assert_eq!(&bases[94..97], "GTC");
        let out = classify_sites(bases.as_bytes(), sites, NO_SLIPPAGE, 10);
        assert_eq!(out.report.detected, 3);
        assert_eq!(out.report.retired, 2);
        assert_eq!(out.report.absorbed_sites, 0);
        assert_eq!(out.matrix.sites.len(), 3);
        assert_eq!(out.repeats.len(), 1);
        assert_eq!(out.repeats[0].tract.motif, b"A");
    }

    /// El tope de 256 alelos por microsatélite (el índice de un alelo es un
    /// byte): un `(CA)×100` con 100 SNV absorbidos de 3 alternativos cada uno
    /// da 301 alelos y se rechaza con un mensaje, sin abortar.
    #[test]
    fn a_microsatellite_with_more_than_256_alleles_is_rejected() {
        let mut bases = b"TTG".to_vec();
        bases.extend_from_slice(&b"CA".repeat(100));
        bases.extend_from_slice(b"TTGC");
        let mut sites = Vec::new();
        for offset in 0..100 {
            let pos1 = 4 + 2 * offset;
            let base = char::from(bases[pos1 - 1]).to_string();
            for alternate in ["A", "C", "G", "T"] {
                if alternate != base {
                    sites.push(site(pos1, &base, alternate, 0.001));
                }
            }
        }
        assert_eq!(sites.len(), 300);
        let error = try_classify(&bases, sites, NO_SLIPPAGE, 10).err().unwrap();
        assert!(error.contains("301 alelos"), "{error}");
        assert!(
            error.contains("300 de los 300 sitios") && error.contains("y 0 del deslizamiento"),
            "{error}"
        );
    }

    /// Caso límite 26: un SNV dentro del tracto se absorbe como un alelo más
    /// (el tracto con el cambio), con su frecuencia; el programa viejo
    /// retiraba el tracto. Y dos SNV de loci distintos dentro del mismo
    /// tracto que suman más de 1 lo retiran.
    #[test]
    fn a_snv_inside_a_tract_is_absorbed_as_one_more_allele() {
        let out = classify_sites(&ca12(), vec![site(10, "C", "T", 0.4)], NO_SLIPPAGE, 10);
        assert!(out.matrix.sites.is_empty());
        let repeat = &out.repeats[0];
        let mut expected = b"CA".repeat(12);
        expected[6] = b'T';
        assert_eq!(repeat.alleles, [b"CA".repeat(12), expected]);
        // Sin deslizamiento el abanico es solo la referencia: 0,6 y 0,4.
        let mut counts = [0; 2];
        let mut rng = RootSeed::from_bytes([1; 32]).stream("t", &[]);
        for _ in 0..20_000 {
            counts[usize::from(weights(repeat)[0].sample(&mut rng))] += 1;
        }
        assert!(
            (f64::from(counts[1]) / 20_000.0 - 0.4).abs() < 0.015,
            "{counts:?}"
        );
        let crowded = classify_sites(
            &ca12(),
            vec![site(10, "C", "T", 0.6), site(14, "C", "G", 0.6)],
            NO_SLIPPAGE,
            10,
        );
        assert!(crowded.repeats.is_empty());
        assert_eq!(crowded.matrix.sites.len(), 2);
    }

    /// **Entrega 23** (V2-SSR-03): un tracto que hereda sus alelos de los
    /// fundadores está enmascarado, así que ninguna variante de la matriz
    /// puede tocarlo; si lo toca (un SNP dentro, o una inserción en su
    /// ancla, que sin herencia se absorberían), es un defecto interno, no una
    /// absorción.
    /// Sin variantes que lo toquen, el tracto es un locus con los alelos
    /// heredados y las copias fijadas. Esta guarda es la que hace fallar la
    /// prueba del caso saturado de `tests/founders_microsatellites.rs`
    /// cuando la máscara no llega a msprime.
    #[test]
    fn a_matrix_touching_an_inherited_tract_is_an_internal_defect() {
        let bases = ca12();
        let reference = reference_of(&bases);
        let inherited = [Inherited::Alleles(
            vec![b"CA".repeat(12), b"CA".repeat(13)],
            vec![0, 1, 1, 0],
        )];
        let run = |sites: Vec<Site>| {
            let tracts = detect(&reference, &Criteria::default());
            let matrix = build(sites, &reference, false).unwrap();
            classify(
                tracts,
                matrix,
                &[],
                &reference,
                RootSeed::from_bytes([41; 32]),
                NO_SLIPPAGE,
                200,
                10,
                1,
                &inherited,
            )
        };
        let error = run(vec![site(10, "C", "T", 0.4)]).err().unwrap();
        assert!(
            error.starts_with("defecto interno: la matriz toca"),
            "{error}"
        );
        let error = run(vec![site(3, "G", "GT", 0.2)]).err().unwrap();
        assert!(
            error.starts_with("defecto interno: la matriz toca"),
            "{error}"
        );
        let out = run(vec![site(29, "T", "C", 0.3)]).unwrap();
        assert_eq!(out.matrix.sites.len(), 1);
        let repeat = &out.repeats[0];
        assert_eq!(repeat.alleles, [b"CA".repeat(12), b"CA".repeat(13)]);
        assert!(matches!(&repeat.draw, Draw::Fixed(copies) if *copies == [0u8, 1, 1, 0][..]));
    }

    /// Caso límite 27: la inserción `G>GT` anclada en la base anterior al
    /// tracto lo toca y se absorbe; su alelo es `T(CA)12`.
    #[test]
    fn an_insertion_on_the_border_is_absorbed() {
        let out = classify_sites(&ca12(), vec![site(3, "G", "GT", 0.2)], NO_SLIPPAGE, 10);
        let mut expected = b"T".to_vec();
        expected.extend_from_slice(&b"CA".repeat(12));
        assert_eq!(out.repeats[0].alleles[1], expected);
        // Una inserción anclada dos bases antes no lo toca.
        let apart = classify_sites(&ca12(), vec![site(2, "T", "TG", 0.2)], NO_SLIPPAGE, 10);
        assert_eq!(apart.matrix.sites.len(), 1);
        assert_eq!(apart.repeats[0].alleles.len(), 1);
    }

    /// El otro borde: una inserción anclada en la última base del tracto
    /// (`27 A>AC`, tras la última `A` de `(CA)12`) lo toca y se absorbe; una
    /// anclada en la base siguiente, no. Muere si la inserción en el final
    /// del tracto (el punto `e`) no cuenta como dentro.
    #[test]
    fn an_insertion_on_the_last_tract_base_is_absorbed() {
        let out = classify_sites(&ca12(), vec![site(27, "A", "AC", 0.2)], NO_SLIPPAGE, 10);
        assert!(out.matrix.sites.is_empty());
        let mut expected = b"CA".repeat(12);
        expected.push(b'C');
        assert_eq!(out.repeats[0].alleles[1], expected);
        let apart = classify_sites(&ca12(), vec![site(28, "T", "TG", 0.2)], NO_SLIPPAGE, 10);
        assert_eq!(apart.matrix.sites.len(), 1);
        assert_eq!(apart.repeats[0].alleles.len(), 1);
    }

    /// Caso límite 28: un alelo de la matriz idéntico a uno del abanico:
    /// manda la matriz (conserva su frecuencia) y el del abanico sale; si el
    /// abanico se queda vacío, el resto lo completa la referencia. Con media
    /// de pasos altísima y sesgo 0, todos los linajes contraen hasta el
    /// borde: el abanico es solo `(CA)×1`... y la deleción absorbida de 11
    /// unidades es ese mismo alelo.
    #[test]
    fn a_matrix_allele_equal_to_a_fan_allele_wins_and_the_reference_fills_an_empty_fan() {
        let contracting = Slippage {
            mean_steps: 200.0,
            expansion_bias: 0.0,
        };
        let deletion = format!("G{}", "CA".repeat(11));
        let out = classify_sites(&ca12(), vec![site(3, &deletion, "G", 0.3)], contracting, 50);
        let repeat = &out.repeats[0];
        assert_eq!(repeat.alleles, [b"CA".repeat(12), b"CA".to_vec()]);
        let mut counts = [0; 2];
        let mut rng = RootSeed::from_bytes([2; 32]).stream("t", &[]);
        for _ in 0..20_000 {
            counts[usize::from(weights(repeat)[0].sample(&mut rng))] += 1;
        }
        // 0,3 del absorbido y 0,7 de la referencia, que completa.
        assert!(
            (f64::from(counts[1]) / 20_000.0 - 0.3).abs() < 0.015,
            "{counts:?}"
        );
    }

    /// Caso límite 35: en el borde el linaje **se detiene**, no rebota. Con
    /// un tracto de 12 unidades, tope 12 y sesgo intermedio (0,7), el primer
    /// paso de cada linaje encuentra la expansión inviable: se detiene y
    /// todos sus pasos quedan sin aplicar; ningún linaje contrae. Si el borde
    /// empujara, el paso viable (contraer) se aplicaría y saldrían alelos
    /// más cortos. Con sesgo 0 o 1 las dos conductas no se distinguen.
    #[test]
    fn a_lineage_stops_at_the_border_and_does_not_bounce() {
        let tract = Tract {
            seq: 0,
            start: 3,
            end: 27,
            motif: b"CA".to_vec(),
        };
        let slippage = Slippage {
            mean_steps: 3.0,
            expansion_bias: 0.7,
        };
        let mut report = RepeatReport::default();
        let mut rng = RootSeed::from_bytes([3; 32]).stream("t", &[]);
        let fan = slippage_fan(&mut rng, &tract, 12, 12, slippage, 2000, &mut report).unwrap();
        assert_eq!(fan.keys().copied().collect::<Vec<_>>(), [0]);
        assert_eq!(report.applied_steps, 0);
        assert_eq!(report.unapplied_steps, report.drawn_steps);
        assert!(report.drawn_steps > 5000);
        // Con más tope, el sesgo decide: hay expansiones y contracciones, más
        // de las primeras.
        let mut report = RepeatReport::default();
        let fan = slippage_fan(&mut rng, &tract, 12, 200, slippage, 2000, &mut report).unwrap();
        let up: u64 = fan.iter().filter(|(d, _)| **d > 0).map(|(_, c)| c).sum();
        let down: u64 = fan.iter().filter(|(d, _)| **d < 0).map(|(_, c)| c).sum();
        assert!(up > 2 * down && down > 50, "{fan:?}");
        // En el suelo: un tracto de 2 unidades con sesgo 0,3 se detiene en 1.
        let short = Tract {
            end: 7,
            ..tract.clone()
        };
        let mut report = RepeatReport::default();
        let fan = slippage_fan(&mut rng, &short, 2, 200, slippage, 2000, &mut report).unwrap();
        assert!(fan.keys().all(|delta| *delta >= -1), "{fan:?}");
        assert!(report.unapplied_steps > 0);
    }

    /// Los alelos del abanico de `TTG core TTGC`, con el tope `max_units`
    /// (el tracto detectado debe ser `core` entero). El de la referencia va
    /// primero.
    fn fan_alleles(core: &[u8], slippage: Slippage, max_units: usize) -> Vec<Vec<u8>> {
        let mut bases = b"TTG".to_vec();
        bases.extend_from_slice(core);
        bases.extend_from_slice(b"TTGC");
        let reference = reference_of(&bases);
        let tracts = detect(&reference, &Criteria::default());
        assert_eq!(
            tracts.iter().map(|t| (t.start, t.end)).collect::<Vec<_>>(),
            [(3, 3 + core.len())]
        );
        let matrix = build(Vec::new(), &reference, false).unwrap();
        let out = classify(
            tracts,
            matrix,
            &[],
            &reference,
            RootSeed::from_bytes([42; 32]),
            slippage,
            max_units,
            400,
            1,
            &[],
        )
        .unwrap();
        out.repeats[0].alleles.clone()
    }

    /// F1-SSR-03 en un tracto con una interrupción: `(CA)×5 TA (CA)×8`. Su
    /// tirada pura más larga es la de la derecha (`A(CA)×8`, 8 unidades,
    /// desde la `A` que sigue a la `T`); con sesgo 1 cada alelo gana unidades
    /// **en ella** y el resto del tracto queda igual. Muere si las unidades
    /// se añaden al principio del tracto (la primera tirada).
    #[test]
    fn slippage_acts_on_the_longest_pure_run() {
        let core = format!("{}TA{}", "CA".repeat(5), "CA".repeat(8)).into_bytes();
        let slippage = Slippage {
            mean_steps: 2.0,
            expansion_bias: 1.0,
        };
        let alleles = fan_alleles(&core, slippage, 200);
        assert_eq!(alleles[0], core);
        assert!(alleles.len() > 2, "{alleles:?}");
        for allele in &alleles[1..] {
            let gained = (allele.len() - core.len()) / 2;
            let mut expected = core[..11].to_vec();
            expected.extend_from_slice(&b"AC".repeat(gained));
            expected.extend_from_slice(&core[11..]);
            assert_eq!(*allele, expected);
        }
    }

    /// Con dos tiradas igual de largas (`(CA)×6 TA (CA)×6`: 6 unidades a cada
    /// lado), desliza la de la izquierda. Muere si el empate se resuelve a la
    /// derecha.
    #[test]
    fn slippage_breaks_a_tie_between_runs_to_the_left() {
        let core = format!("{}TA{}", "CA".repeat(6), "CA".repeat(6)).into_bytes();
        let slippage = Slippage {
            mean_steps: 2.0,
            expansion_bias: 1.0,
        };
        let alleles = fan_alleles(&core, slippage, 200);
        assert!(alleles.len() > 2, "{alleles:?}");
        for allele in &alleles[1..] {
            let mut expected = b"CA".repeat((allele.len() - core.len()) / 2);
            expected.extend_from_slice(&core);
            assert_eq!(*allele, expected);
        }
    }

    /// Caso límite 35 en un tracto con interrupciones (`(CA)×6 TA (CA)×6`,
    /// 13 unidades, tirada más larga de 6): el suelo es **la tirada** con una
    /// unidad (el alelo más corto pierde 5 unidades, 16 bases) y el tope es
    /// **el tracto** (con tope 15 gana como mucho 2 unidades, 30 bases).
    /// Muere si el suelo se mide en el tracto (perdería hasta 12 unidades) o
    /// el tope en la tirada (ganaría hasta 9).
    #[test]
    fn the_slippage_border_is_the_run_below_and_the_tract_above() {
        let core = format!("{}TA{}", "CA".repeat(6), "CA".repeat(6)).into_bytes();
        let shrinking = Slippage {
            mean_steps: 30.0,
            expansion_bias: 0.0,
        };
        let alleles = fan_alleles(&core, shrinking, 200);
        assert_eq!(alleles.iter().map(Vec::len).min(), Some(16), "{alleles:?}");
        let growing = Slippage {
            mean_steps: 30.0,
            expansion_bias: 1.0,
        };
        let alleles = fan_alleles(&core, growing, 15);
        assert_eq!(alleles.iter().map(Vec::len).max(), Some(30), "{alleles:?}");
    }

    /// El abanico sigue la media de pasos: sin borde a la vista, con sesgo
    /// 0,5, la varianza del cambio de unidades es la media de pasos.
    #[test]
    fn the_fan_spread_follows_the_mean_step_count() {
        let tract = Tract {
            seq: 0,
            start: 3,
            end: 63,
            motif: b"CA".to_vec(),
        };
        let slippage = Slippage {
            mean_steps: 2.0,
            expansion_bias: 0.5,
        };
        let mut report = RepeatReport::default();
        let mut rng = RootSeed::from_bytes([4; 32]).stream("t", &[]);
        let fan = slippage_fan(&mut rng, &tract, 30, 200, slippage, 20_000, &mut report).unwrap();
        let variance: f64 = fan
            .iter()
            .map(|(delta, count)| (*delta as f64).powi(2) * *count as f64)
            .sum::<f64>()
            / 20_000.0;
        assert!((variance - 2.0).abs() < 0.1, "{variance}");
        assert_eq!(report.lineages, 20_000);
    }

    /// Caso límite 36: F en los microsatélites. Con F = 0,8, la
    /// heterocigosis observada entre la esperada sale 1 − F = 0,2 (el
    /// programa viejo daba 1,015).
    #[test]
    fn inbreeding_lowers_microsatellite_heterozygosity() {
        let slippage = Slippage {
            mean_steps: 3.0,
            expansion_bias: 0.5,
        };
        let out = classify_sites(&ca12(), Vec::new(), slippage, 400);
        let repeat = &out.repeats[0];
        let seed = RootSeed::from_bytes([5; 32]);
        for f in [0.0, 0.8] {
            let threshold = inbreeding_threshold(f, 2);
            let mut heterozygous = 0;
            let mut counts = vec![0_u32; repeat.alleles.len()];
            let individuals = 20_000;
            for individual in 0..individuals {
                let mut out = Vec::new();
                repeat.sample(seed, &individual.to_string(), 0, 0, threshold, 2, &mut out);
                heterozygous += u32::from(out[0] != out[1]);
                counts[usize::from(out[0])] += 1;
                counts[usize::from(out[1])] += 1;
            }
            let total = f64::from(2 * individuals);
            let expected: f64 = 1.0
                - counts
                    .iter()
                    .map(|c| (f64::from(*c) / total).powi(2))
                    .sum::<f64>();
            let ratio = f64::from(heterozygous) / f64::from(individuals) / expected;
            assert!((ratio - (1.0 - f)).abs() < 0.03, "F={f}: {ratio}");
        }
    }

    /// Caso límite 38: el azar de un microsatélite depende de su identidad,
    /// no de su orden. Plantar otro tracto antes (sustituyendo bases, sin
    /// mover coordenadas) no cambia el abanico ni los alelos de cada copia
    /// del que ya estaba.
    #[test]
    fn adding_a_microsatellite_before_does_not_change_the_others() {
        let slippage = Slippage {
            mean_steps: 2.0,
            expansion_bias: 0.5,
        };
        let mut bases = b"ACGGTCATGCTGGCTTCGTC".to_vec();
        bases.extend_from_slice(&ca12());
        let without = classify_sites(&bases, Vec::new(), slippage, 40);
        let mut with_first = bases.clone();
        with_first[2..14].copy_from_slice(b"AAAAAAAAAAAA");
        let with = classify_sites(&with_first, Vec::new(), slippage, 40);
        assert_eq!((without.repeats.len(), with.repeats.len()), (1, 2));
        let (old, new) = (&without.repeats[0], &with.repeats[1]);
        assert_eq!(old.id, new.id);
        assert_eq!(old.alleles, new.alleles);
        let seed = RootSeed::from_bytes([6; 32]);
        for individual in ["a", "b", "c", "d", "e"] {
            let (mut first, mut second) = (Vec::new(), Vec::new());
            old.sample(seed, individual, 0, 0, None, 2, &mut first);
            new.sample(seed, individual, 0, 0, None, 2, &mut second);
            assert_eq!(first, second, "{individual}");
        }
    }

    /// F1-SSR-04, la otra mitad del caso límite 38: el azar del abanico
    /// **depende de la identidad del locus**. Dos tractos iguales (mismo
    /// motivo, misma tirada, mismo contexto) en sitios distintos sacan cada
    /// uno su abanico. Si el flujo del deslizamiento dejara de llevar la
    /// identidad, los dos recibirían las mismas palabras de azar y saldrían
    /// con los mismos alelos y los mismos pesos; la prueba de añadir uno
    /// antes no lo nota, porque sin identidad tampoco hay orden.
    #[test]
    fn two_identical_tracts_draw_their_own_fan() {
        let slippage = Slippage {
            mean_steps: 2.0,
            expansion_bias: 0.5,
        };
        let mut bases = ca12();
        bases.extend_from_slice(b"ACGGTCATGCTGGCTTCGTC");
        bases.extend_from_slice(&ca12());
        let out = classify_sites(&bases, Vec::new(), slippage, 400);
        assert_eq!(out.repeats.len(), 2);
        let (first, second) = (&out.repeats[0], &out.repeats[1]);
        let tract_bases =
            |repeat: &Microsatellite| bases[repeat.tract.start..repeat.tract.end].to_vec();
        assert_eq!(tract_bases(first), tract_bases(second));
        assert_ne!(first.id, second.id);
        assert_ne!(
            (&first.alleles, format!("{:?}", weights(first))),
            (&second.alleles, format!("{:?}", weights(second))),
        );
    }

    /// F1-SSR-04 en el genotipo: el alelo de cada copia sale de un flujo
    /// **del individuo y del locus**. Dos microsatélites con los mismos
    /// alelos y los mismos pesos, que solo difieren en su identidad, no dan
    /// el mismo vector de genotipos en 200 individuos: coinciden en una copia
    /// con la probabilidad de que dos sorteos independientes den el mismo
    /// alelo (la suma de los cuadrados de los pesos, unos 0,2 con 3 pasos de
    /// media), no siempre. Si el flujo perdiera la identidad del locus,
    /// todos los microsatélites de un individuo con los mismos pesos
    /// llevarían el mismo alelo en cada copia.
    #[test]
    fn two_microsatellites_with_the_same_weights_draw_independent_genotypes() {
        let slippage = Slippage {
            mean_steps: 3.0,
            expansion_bias: 0.5,
        };
        let out = classify_sites(&ca12(), Vec::new(), slippage, 400);
        let first = &out.repeats[0];
        let mut second = first.clone();
        second.id = format!("{}-other", first.id);
        let seed = RootSeed::from_bytes([9; 32]);
        let (mut left, mut right) = (Vec::new(), Vec::new());
        for individual in 0..200 {
            let individual = individual.to_string();
            first.sample(seed, &individual, 0, 0, None, 2, &mut left);
            second.sample(seed, &individual, 0, 0, None, 2, &mut right);
        }
        let agreeing = left.iter().zip(&right).filter(|(l, r)| l == r).count();
        let agreement = agreeing as f64 / left.len() as f64;
        assert!(agreement < 0.8, "{agreement}");
    }
}
