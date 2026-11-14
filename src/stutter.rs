//! **Tartamudeo sin PCR** (F1-LEC-05; trasplante de `src/stutter.rs` de la
//! etiqueta `v0.2.0-alfa-f5`, algoritmo `stutter-v2` de DTC-093, sin la parte
//! de PCR ni la de quimeras).
//!
//! Una molécula que contiene un microsatélite puede **mostrar** otro número de
//! unidades del que el individuo tiene, porque la polimerasa resbala al
//! copiarla (amplificación en puente y síntesis; aun sin PCR de biblioteca).
//! Es un artefacto de la lectura: la verdad no cambia.
//!
//! - **Por molécula y tracto**: cada tracto de la copia que cae en la molécula
//!   (entero o en parte) se evalúa una vez, en orden; un paso desplaza lo que
//!   queda a su derecha. Las dos lecturas de una pareja salen de la misma
//!   molécula y ven las mismas unidades (caso límite 43).
//! - **La tasa** es la de la longitud del motivo (columna sin PCR de Gymrek,
//!   2016) multiplicada por un factor de la **tirada ininterrumpida más
//!   larga** del motivo dentro de la molécula (curva de Fungtammasan y col.,
//!   2015, normalizada en el tope del tramo medido: 15 unidades en
//!   homopolímeros y 17 en dinucleótidos). **Fuera del tramo medido no se
//!   extrapola**: se mantiene el valor del extremo; los motivos de 3 a 6 pb
//!   no tienen curva y su factor es 1 (caso límite 44).
//! - **Los pasos** son −3, −2, −1 y +1 unidades con los pesos pedidos. Un paso
//!   que dejaría la tirada sin ninguna unidad completa, o la molécula más
//!   corta que una lectura, se excluye **antes** de sortear: no se reintenta
//!   ni gasta azar; con un solo candidato con peso no se sortea (caso límite
//!   43).
//! - **Azar**: un flujo por individuo (ámbito `stutter`), aparte del de las
//!   lecturas, recorrido en el orden de las parejas. Un ensayo de Bernoulli
//!   por tracto evaluado (que no gasta azar con probabilidad 0 o 1) y, si
//!   resbala, la elección del paso.

use crate::rng::{WordSource, bernoulli, categorical};

/// Los cuatro pasos admitidos, en orden canónico.
pub const STUTTER_STEPS: [i64; 4] = [-3, -2, -1, 1];

/// Fracción de lecturas con tartamudeo por longitud de motivo (1 a 6 pb),
/// **columna sin PCR** de Gymrek (2016), tabla 1, CC BY 4.0. La de 6 pb es
/// la menos fiable (pocos loci).
pub const PCR_FREE_RATES: [f64; 6] = [0.027, 0.011, 0.0029, 0.0016, 0.0015, 0.0010];

/// Primera entrada de las dos curvas, en unidades.
const FIRST_UNITS: usize = 5;

/// Factor de los homopolímeros de 5 a 15 unidades, normalizado en 15.
const MONONUCLEOTIDE_FACTORS: [f64; 11] = [
    5.30884444230989e-05,
    0.0002660725059798814,
    0.001333521432163324,
    0.0047315125896148025,
    0.016788040181225598,
    0.04466835921509633,
    0.11885022274370183,
    0.2238721138568339,
    0.4216965034285822,
    0.6493816315762113,
    1.0,
];

/// Factor de los dinucleótidos de 5 a 17 unidades (10 a 34 pb),
/// normalizado en 17.
const DINUCLEOTIDE_FACTORS: [f64; 13] = [
    0.003758374042884443,
    0.008175230379436493,
    0.01778279410038922,
    0.03868120546330523,
    0.08413951416451952,
    0.12409377607517195,
    0.18302061063110558,
    0.26992928231542934,
    0.39810717055349715,
    0.5011872336272722,
    0.6309573444801934,
    0.7943282347242814,
    1.0,
];

/// Cuánto multiplica la tirada a la tasa de su longitud de motivo: el valor
/// del extremo fuera del tramo medido, y 1 sin curva.
#[must_use]
pub fn tract_length_factor(motif_length: usize, run_units: usize) -> f64 {
    let factors: &[f64] = match motif_length {
        1 => &MONONUCLEOTIDE_FACTORS,
        2 => &DINUCLEOTIDE_FACTORS,
        _ => return 1.0,
    };
    factors[run_units.saturating_sub(FIRST_UNITS).min(factors.len() - 1)]
}

/// El modelo de un escenario.
#[derive(Clone, Debug, PartialEq)]
pub struct StutterModel {
    /// Tasa por longitud de motivo, de 1 a 6 pb.
    pub rates: [f64; 6],
    /// Pesos de los pasos −3, −2, −1 y +1.
    pub step_weights: [f64; 4],
}

impl StutterModel {
    /// La probabilidad de resbalón de una tirada, acotada a `[0, 1]`.
    #[must_use]
    pub fn probability(&self, motif_length: usize, run_units: usize) -> f64 {
        (self.rates[motif_length - 1] * tract_length_factor(motif_length, run_units))
            .clamp(0.0, 1.0)
    }
}

/// Un tracto de microsatélite en una plantilla, en sus coordenadas.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TractSpan<'a> {
    pub start: usize,
    pub end: usize,
    pub motif: &'a [u8],
}

/// Recuentos del tartamudeo.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct StutterStats {
    /// Tractos evaluados (con al menos una unidad completa en la molécula).
    pub evaluated: u64,
    /// Pasos aplicados.
    pub applied: u64,
    /// Pasos **netos** heredados del linaje de PCR escritos en una molécula:
    /// uno por pareja y tracto con paso neto distinto de cero que cupo (los
    /// que no cabían no cuentan). No es comparable con los resbalones de la
    /// genealogía ([`crate::pcr::PcrStats`]), que se cuentan por ciclo y
    /// copia.
    pub inherited_applied: u64,
}

fn is_rotation_at(bases: &[u8], motif: &[u8]) -> bool {
    let period = motif.len();
    (0..period)
        .any(|shift| (0..period).all(|index| bases[index] == motif[(index + shift) % period]))
}

/// **La tirada ininterrumpida más larga** del motivo en `bases`: su inicio y
/// sus unidades completas, la de más a la izquierda si hay empate; `None` si
/// no hay ni una unidad completa.
#[must_use]
pub fn longest_run(bases: &[u8], motif: &[u8]) -> Option<(usize, usize)> {
    let period = motif.len();
    let mut best: Option<(usize, usize)> = None;
    let mut start = 0;
    while start + period <= bases.len() {
        if !is_rotation_at(&bases[start..start + period], motif) {
            start += 1;
            continue;
        }
        let mut end = start + period;
        while end < bases.len() && bases[end] == bases[end - period] {
            end += 1;
        }
        let units = (end - start) / period;
        if best.is_none_or(|(_, best_units)| units > best_units) {
            best = Some((start, units));
        }
        start = end + 1 - period;
    }
    best
}

/// Si un paso es viable: deja al menos una unidad completa en la tirada y la
/// molécula al menos tan larga como una lectura.
#[must_use]
pub fn step_is_viable(
    step: i64,
    run_units: usize,
    motif_length: usize,
    molecule_length: usize,
    read_length: usize,
) -> bool {
    if step >= 0 {
        return true;
    }
    let removed = step.unsigned_abs() as usize;
    removed < run_units
        && molecule_length
            .checked_sub(removed * motif_length)
            .is_some_and(|length| length >= read_length)
}

/// Elige el paso entre los viables con peso; `None` (sin gastar azar) si
/// ninguno lo tiene, y sin gastar azar si solo uno lo tiene.
pub fn choose_step(
    rng: &mut impl WordSource,
    weights: &[f64; 4],
    viable: &[bool; 4],
) -> Option<i64> {
    let candidate: [f64; 4] =
        std::array::from_fn(|index| if viable[index] { weights[index] } else { 0.0 });
    if !candidate.iter().any(|weight| *weight > 0.0) {
        return None;
    }
    Some(STUTTER_STEPS[categorical(rng, &candidate)])
}

/// Pasos netos heredados del linaje de PCR de una molécula
/// ([`crate::pcr`]): `net[k]` es el del tracto de la plantilla `tracts[k]`.
#[derive(Clone, Copy, Debug)]
pub struct InheritedSteps<'a> {
    pub tracts: &'a [usize],
    pub net: &'a [i64],
}

/// Aplica `step` unidades en la posición `at`: inserta copias de la unidad
/// que empieza ahí o borra unidades desde ahí.
fn apply_step(target: &mut Vec<u8>, at: usize, period: usize, step: i64) {
    if step > 0 {
        let unit = target[at..at + period].to_vec();
        let inserted: Vec<u8> = unit.repeat(step as usize);
        target.splice(at..at, inserted);
    } else {
        target.drain(at..at + step.unsigned_abs() as usize * period);
    }
}

/// Lo que tartamudeó un tracto de una molécula (F1-LEC-11): el índice del
/// tracto en la lista que recibió [`stutter_fragment_recording`], el paso sin
/// PCR aplicado (0 si no resbaló o no cupo ningún paso) y el paso neto
/// clonal escrito (0 sin PCR o si no cupo, caso límite 45). Solo se anota si
/// alguno de los dos no es 0.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct StutterEvent {
    pub tract: usize,
    pub steps: i64,
    pub clonal: i64,
}

/// **El tartamudeo de una molécula**: `fragment` empieza en `fragment_start`
/// de una plantilla con los tractos `tracts` (ordenados). Devuelve la
/// molécula cambiada, o `None` si ningún tracto resbaló.
///
/// Con PCR, `inherited` trae los pasos netos del linaje de la copia: en cada
/// tracto se aplica **primero** el paso heredado, si cabe en la molécula tal
/// como está (una unidad completa en la tirada, la molécula al menos tan
/// larga como una lectura; si no cabe no se escribe y no se gasta azar), y
/// **después** la decisión de base, que vuelve a leer la tirada más larga
/// sobre la molécula ya cambiada (caso límite 45: en tractos cortos los dos
/// órdenes no conmutan).
#[allow(clippy::too_many_arguments)]
pub fn stutter_fragment(
    model: &StutterModel,
    rng: &mut impl WordSource,
    fragment: &[u8],
    fragment_start: usize,
    tracts: &[TractSpan<'_>],
    read_length: usize,
    stats: &mut StutterStats,
    inherited: Option<InheritedSteps<'_>>,
) -> Option<Vec<u8>> {
    stutter_fragment_recording(
        model,
        rng,
        fragment,
        fragment_start,
        tracts,
        read_length,
        stats,
        inherited,
        None,
    )
}

/// [`stutter_fragment`] que además anota en `events`, si se le da, lo que
/// tartamudeó cada tracto, en el orden en que se evalúan ([`StutterEvent`]).
/// Anotar no gasta azar ni cambia la molécula.
#[allow(clippy::too_many_arguments)]
pub fn stutter_fragment_recording(
    model: &StutterModel,
    rng: &mut impl WordSource,
    fragment: &[u8],
    fragment_start: usize,
    tracts: &[TractSpan<'_>],
    read_length: usize,
    stats: &mut StutterStats,
    inherited: Option<InheritedSteps<'_>>,
    mut events: Option<&mut Vec<StutterEvent>>,
) -> Option<Vec<u8>> {
    let fragment_end = fragment_start + fragment.len();
    let first = tracts.partition_point(|tract| tract.end <= fragment_start);
    let mut rewritten: Option<Vec<u8>> = None;
    let mut shift: isize = 0;
    for (index, tract) in tracts
        .iter()
        .enumerate()
        .skip(first)
        .take_while(|(_, tract)| tract.start < fragment_end)
    {
        let window_start =
            (tract.start.max(fragment_start) - fragment_start).saturating_add_signed(shift);
        let mut window_end =
            (tract.end.min(fragment_end) - fragment_start).saturating_add_signed(shift);
        let period = tract.motif.len();
        let net = inherited
            .and_then(|steps| {
                let k = steps.tracts.iter().position(|t| *t == index)?;
                Some(steps.net[k])
            })
            .unwrap_or(0);
        let mut clonal = 0;
        if net != 0 {
            let molecule: &[u8] = rewritten.as_deref().unwrap_or(fragment);
            if let Some((run_start, run_units)) =
                longest_run(&molecule[window_start..window_end], tract.motif)
                && step_is_viable(net, run_units, period, molecule.len(), read_length)
            {
                let target = rewritten.get_or_insert_with(|| fragment.to_vec());
                apply_step(target, window_start + run_start, period, net);
                let delta = net as isize * period as isize;
                window_end = window_end.saturating_add_signed(delta);
                shift += delta;
                stats.inherited_applied += 1;
                clonal = net;
            }
        }
        let steps = base_step(
            model,
            rng,
            &mut rewritten,
            fragment,
            (window_start, window_end),
            tract.motif,
            read_length,
            stats,
        );
        shift += steps as isize * period as isize;
        if let Some(events) = events.as_deref_mut()
            && (steps != 0 || clonal != 0)
        {
            events.push(StutterEvent {
                tract: index,
                steps,
                clonal,
            });
        }
    }
    rewritten
}

/// La decisión de base de un tracto (sin PCR): su tirada más larga dentro
/// de la ventana `[start, end)` de la molécula tal como va, el ensayo de
/// Bernoulli y el paso. Devuelve el paso aplicado, o 0.
#[allow(clippy::too_many_arguments)]
fn base_step(
    model: &StutterModel,
    rng: &mut impl WordSource,
    rewritten: &mut Option<Vec<u8>>,
    fragment: &[u8],
    (window_start, window_end): (usize, usize),
    motif: &[u8],
    read_length: usize,
    stats: &mut StutterStats,
) -> i64 {
    let period = motif.len();
    let molecule: &[u8] = rewritten.as_deref().unwrap_or(fragment);
    let Some((run_start, run_units)) = longest_run(&molecule[window_start..window_end], motif)
    else {
        return 0;
    };
    stats.evaluated += 1;
    if !bernoulli(rng, model.probability(period, run_units)) {
        return 0;
    }
    let viable: [bool; 4] = std::array::from_fn(|index| {
        step_is_viable(
            STUTTER_STEPS[index],
            run_units,
            period,
            molecule.len(),
            read_length,
        )
    });
    let Some(step) = choose_step(rng, &model.step_weights, &viable) else {
        return 0;
    };
    let target = rewritten.get_or_insert_with(|| fragment.to_vec());
    apply_step(target, window_start + run_start, period, step);
    stats.applied += 1;
    step
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::RootSeed;
    use crate::rng::tests::Scripted;

    #[test]
    fn longest_run_finds_complete_units_of_any_phase() {
        assert_eq!(longest_run(b"CACACA", b"CA"), Some((0, 3)));
        assert_eq!(longest_run(b"ACACAC", b"CA"), Some((0, 3)));
        assert_eq!(longest_run(b"CACATACACACA", b"CA"), Some((5, 3)));
        assert_eq!(longest_run(b"CACAC", b"CA"), Some((0, 2)));
        assert_eq!(longest_run(b"C", b"CA"), None);
        assert_eq!(longest_run(b"GGG", b"CA"), None);
        assert_eq!(longest_run(b"AAAATAAAAAA", b"A"), Some((5, 6)));
    }

    /// Caso límite 44: la tasa usa la **tirada ininterrumpida más larga**, no
    /// el tracto entero, y **no se extrapola** fuera de lo medido. Un
    /// homopolímero de 21 bases con una interrupción en medio (dos tiradas de
    /// 10) tartamudea como uno de 10, no como uno de 21; por encima de 15
    /// unidades el factor se queda en 1 y por debajo de 5 en el de 5; sin
    /// curva (3 a 6 pb), 1.
    #[test]
    fn the_rate_uses_the_longest_run_and_does_not_extrapolate() {
        let model = StutterModel {
            rates: PCR_FREE_RATES,
            step_weights: [0.05, 0.15, 0.6, 0.2],
        };
        let interrupted = b"AAAAAAAAAACAAAAAAAAAA";
        let (_, units) = longest_run(interrupted, b"A").unwrap();
        assert_eq!(units, 10);
        let rate = model.probability(1, units);
        assert!((rate - 0.027 * 0.04466835921509633).abs() < 1e-15, "{rate}");
        assert_eq!(model.probability(1, 15), 0.027);
        assert_eq!(model.probability(1, 40), 0.027);
        assert_eq!(model.probability(1, 2), model.probability(1, 5));
        assert_eq!(model.probability(2, 17), 0.011);
        assert_eq!(model.probability(2, 100), 0.011);
        assert_eq!(model.probability(3, 4), 0.0029);
        assert_eq!(model.probability(6, 30), 0.0010);
    }

    /// Caso límite 43: un paso inviable se excluye antes de sortear, sin
    /// gastar azar. Con una tirada de 2 unidades solo caben −1 y +1; si los
    /// pesos solo los tienen −2 y −3, no hay paso y no se consume nada; si
    /// solo −1 tiene peso, sale −1 sin consumir.
    #[test]
    fn unviable_steps_are_excluded_without_spending_randomness() {
        let viable: [bool; 4] =
            std::array::from_fn(|index| step_is_viable(STUTTER_STEPS[index], 2, 2, 400, 150));
        assert_eq!(viable, [false, false, true, true]);
        let mut rng = Scripted::new(&[]);
        assert_eq!(choose_step(&mut rng, &[1.0, 1.0, 0.0, 0.0], &viable), None);
        assert_eq!(
            choose_step(&mut rng, &[1.0, 1.0, 1.0, 0.0], &viable),
            Some(-1)
        );
        assert_eq!(rng.consumed, 0);
        // La molécula no puede quedar más corta que una lectura.
        assert!(!step_is_viable(-1, 10, 2, 151, 150));
        assert!(step_is_viable(-1, 10, 2, 152, 150));
    }

    /// Caso límite 44, por el camino real de la molécula: el predictor es la
    /// tirada más larga **dentro de la molécula**, no la longitud del tracto.
    /// Un `A×10 C A×10` (21 bases) tartamudea con la tasa de 10 unidades
    /// (0,027 × 0,045 ≈ 0,0012): con una palabra que vale 0,01, no resbala.
    /// Con el tracto entero como predictor (21 unidades, tasa 0,027) sí
    /// resbalaría y pediría otra palabra, que no hay.
    #[test]
    fn the_molecule_stutters_with_its_longest_run() {
        let mut core = b"A".repeat(10);
        core.push(b'C');
        core.extend_from_slice(&b"A".repeat(10));
        let template = template_with(&core);
        let tracts = [TractSpan {
            start: 300,
            end: 321,
            motif: b"A",
        }];
        let model = StutterModel {
            rates: PCR_FREE_RATES,
            step_weights: [0.05, 0.15, 0.6, 0.2],
        };
        let word = ((0.01 * 9_007_199_254_740_992.0) as u64) << 11;
        let mut rng = Scripted::new(&[word]);
        let mut stats = StutterStats::default();
        let fragment = &template[150..500];
        assert!(
            stutter_fragment(
                &model, &mut rng, fragment, 150, &tracts, 150, &mut stats, None
            )
            .is_none()
        );
        assert_eq!((rng.consumed, stats.evaluated), (1, 1));
    }

    /// Caso límite 43, por el camino real de la molécula: con una tirada de 2
    /// unidades y peso solo en −2 y −3, que no caben, no hay paso y no se
    /// gasta azar (tasa 1 en trinucleótidos: tampoco el ensayo).
    #[test]
    fn unviable_steps_are_excluded_inside_a_molecule() {
        let template = template_with(&b"CAG".repeat(2));
        let tracts = [TractSpan {
            start: 300,
            end: 306,
            motif: b"CAG",
        }];
        let model = StutterModel {
            rates: [1.0; 6],
            step_weights: [1.0, 1.0, 0.0, 0.0],
        };
        let mut rng = Scripted::new(&[]);
        let mut stats = StutterStats::default();
        let fragment = &template[100..500];
        assert!(
            stutter_fragment(
                &model, &mut rng, fragment, 100, &tracts, 150, &mut stats, None
            )
            .is_none()
        );
        assert_eq!(
            stats,
            StutterStats {
                evaluated: 1,
                applied: 0,
                inherited_applied: 0
            }
        );
    }

    fn template_with(core: &[u8]) -> Vec<u8> {
        let mut rng = RootSeed::from_bytes([51; 32]).stream("flank", &[]);
        let mut flank = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| b"GT"[crate::rng::uniform_below(&mut rng, 2) as usize])
                .collect()
        };
        let mut bases = flank(300);
        bases.extend_from_slice(core);
        bases.extend(flank(300));
        bases
    }

    /// Caso límite 43, molécula con parte de un tracto: solo cuenta la
    /// tirada que cae dentro. Con tasa 1 y solo el paso +1, una molécula que
    /// corta un `(CAG)×20` y deja dentro 6 unidades gana una: la tirada se
    /// busca en la parte del tracto que contiene la molécula (los
    /// trinucleótidos no tienen curva de longitud: la probabilidad es la
    /// tasa, 1, y no se gasta azar).
    #[test]
    fn a_molecule_with_part_of_a_tract_stutters_on_the_part_it_holds() {
        let template = template_with(&b"CAG".repeat(20));
        let tracts = [TractSpan {
            start: 300,
            end: 360,
            motif: b"CAG",
        }];
        let model = StutterModel {
            rates: [1.0; 6],
            step_weights: [0.0, 0.0, 0.0, 1.0],
        };
        let mut stats = StutterStats::default();
        let mut rng = Scripted::new(&[]);
        // La molécula acaba 18 bases después del inicio del tracto.
        let fragment = &template[100..318];
        let out = stutter_fragment(
            &model, &mut rng, fragment, 100, &tracts, 150, &mut stats, None,
        )
        .unwrap();
        assert_eq!(out.len(), fragment.len() + 3);
        assert_eq!(&out[200..], b"CAG".repeat(7).as_slice());
        assert_eq!(
            stats,
            StutterStats {
                evaluated: 1,
                applied: 1,
                inherited_applied: 0
            }
        );
        assert_eq!(rng.consumed, 0);
        // Una molécula que solo roza dos bases del tracto no lo evalúa.
        let fragment = &template[100..302];
        assert!(
            stutter_fragment(
                &model, &mut rng, fragment, 100, &tracts, 150, &mut stats, None
            )
            .is_none()
        );
        assert_eq!(stats.evaluated, 1);
    }

    /// Dos tractos en la misma molécula: el paso del primero desplaza la
    /// ventana del segundo, que se sigue evaluando sobre sus propias bases.
    #[test]
    fn a_step_shifts_the_tracts_to_its_right() {
        let mut core = b"A".repeat(16);
        core.extend_from_slice(b"GTCG");
        core.extend_from_slice(&b"CA".repeat(17));
        let template = template_with(&core);
        let tracts = [
            TractSpan {
                start: 300,
                end: 316,
                motif: b"A",
            },
            TractSpan {
                start: 320,
                end: 354,
                motif: b"CA",
            },
        ];
        let model = StutterModel {
            rates: [1.0; 6],
            step_weights: [0.0, 1.0, 0.0, 0.0],
        };
        let mut stats = StutterStats::default();
        let fragment = &template[200..500];
        let out = stutter_fragment(
            &model,
            &mut Scripted::new(&[]),
            fragment,
            200,
            &tracts,
            150,
            &mut stats,
            None,
        )
        .unwrap();
        let mut expected = template[200..300].to_vec();
        expected.extend_from_slice(&b"A".repeat(14));
        expected.extend_from_slice(b"GTCG");
        expected.extend_from_slice(&b"CA".repeat(15));
        expected.extend_from_slice(&template[354..500]);
        assert_eq!(out, expected);
        assert_eq!(stats.applied, 2);
    }

    /// **Caso límite 45**: con PCR, el paso heredado del linaje va **antes**
    /// que la decisión de base, y en un tracto corto los dos órdenes no
    /// conmutan. `(CAG)×4` (sin curva de longitud: la probabilidad es la
    /// tasa), paso heredado −3, tasa de base 1 y pesos `−3 → 0,9`,
    /// `+1 → 0,1`. En el orden vigente el linaje deja una unidad
    /// y la base ya solo puede expandir: todas las moléculas muestran 2
    /// unidades. En el orden invertido la base contraería primero a una
    /// unidad, el −3 heredado ya no cabría, y nueve de cada diez moléculas
    /// mostrarían una sola unidad.
    #[test]
    fn the_inherited_step_goes_before_the_base_decision() {
        let template = template_with(&b"CAG".repeat(4));
        let tracts = [TractSpan {
            start: 300,
            end: 312,
            motif: b"CAG",
        }];
        let model = StutterModel {
            rates: [1.0; 6],
            step_weights: [0.9, 0.0, 0.0, 0.1],
        };
        let inherited = InheritedSteps {
            tracts: &[0],
            net: &[-3],
        };
        let mut rng = RootSeed::from_bytes([45; 32]).stream("order", &[]);
        let mut stats = StutterStats::default();
        let fragment = &template[100..500];
        let mut shown = std::collections::BTreeMap::new();
        for _ in 0..300 {
            let out = stutter_fragment(
                &model,
                &mut rng,
                fragment,
                100,
                &tracts,
                150,
                &mut stats,
                Some(inherited),
            )
            .unwrap();
            let units = longest_run(&out[190..230], b"CAG").unwrap().1;
            *shown.entry(units).or_insert(0) += 1;
        }
        assert_eq!(shown.into_iter().collect::<Vec<_>>(), [(2, 300)]);
        assert_eq!(
            stats,
            StutterStats {
                evaluated: 300,
                applied: 300,
                inherited_applied: 300
            }
        );
    }

    /// El paso heredado se vuelve a comprobar contra la molécula que se va a
    /// leer: un −3 sobre una tirada de 2 unidades no se escribe, ni gasta
    /// azar; el +2 del tracto siguiente sí se escribe. (Aquí la tirada
    /// empieza en el inicio de la ventana y no hay tracto detrás del +2: el
    /// desplazamiento y el punto de inserción los fijan
    /// `an_inherited_step_shifts_the_tracts_to_its_right` y
    /// `an_inherited_step_lands_on_the_longest_run`.)
    #[test]
    fn an_inherited_step_that_does_not_fit_is_not_written() {
        let mut core = b"CAG".repeat(2);
        core.extend_from_slice(b"TTGT");
        core.extend_from_slice(&b"AC".repeat(6));
        let template = template_with(&core);
        let tracts = [
            TractSpan {
                start: 300,
                end: 306,
                motif: b"CAG",
            },
            TractSpan {
                start: 310,
                end: 322,
                motif: b"AC",
            },
        ];
        let silent = StutterModel {
            rates: [0.0; 6],
            step_weights: [1.0, 1.0, 1.0, 1.0],
        };
        let mut stats = StutterStats::default();
        let fragment = &template[100..500];
        let out = stutter_fragment(
            &silent,
            &mut Scripted::new(&[]),
            fragment,
            100,
            &tracts,
            150,
            &mut stats,
            Some(InheritedSteps {
                tracts: &[0, 1],
                net: &[-3, 2],
            }),
        )
        .unwrap();
        let mut expected = template[100..310].to_vec();
        expected.extend_from_slice(&b"AC".repeat(8));
        expected.extend_from_slice(&template[322..500]);
        assert_eq!(out, expected);
        assert_eq!(stats.inherited_applied, 1);
        assert_eq!(stats.evaluated, 2);
    }

    /// Un paso heredado **desplaza los tractos de su derecha**. `TAGTT(CAG)×5`
    /// con +2 y, detrás, `(AC)×6` con −3: el segundo solo cabe si su ventana
    /// se desplaza con el primero (si no, leería tres unidades del `(AC)` y el
    /// −3 no cabría; o, con un paso negativo, se saldría de la molécula). La
    /// tirada del primero no empieza en su ventana, de modo que la prueba
    /// también exige el punto de inserción.
    #[test]
    fn an_inherited_step_shifts_the_tracts_to_its_right() {
        let mut core = b"TAGTT".to_vec();
        core.extend_from_slice(&b"CAG".repeat(5));
        core.extend_from_slice(b"TTGT");
        core.extend_from_slice(&b"AC".repeat(6));
        let template = template_with(&core);
        let tracts = [
            TractSpan {
                start: 300,
                end: 320,
                motif: b"CAG",
            },
            TractSpan {
                start: 324,
                end: 336,
                motif: b"AC",
            },
        ];
        let silent = StutterModel {
            rates: [0.0; 6],
            step_weights: [1.0, 1.0, 1.0, 1.0],
        };
        let mut stats = StutterStats::default();
        let out = stutter_fragment(
            &silent,
            &mut Scripted::new(&[]),
            &template[100..500],
            100,
            &tracts,
            150,
            &mut stats,
            Some(InheritedSteps {
                tracts: &[0, 1],
                net: &[2, -3],
            }),
        )
        .unwrap();
        let mut expected = template[100..305].to_vec();
        expected.extend_from_slice(&b"CAG".repeat(7));
        expected.extend_from_slice(b"TTGT");
        expected.extend_from_slice(&b"AC".repeat(3));
        expected.extend_from_slice(&template[336..500]);
        assert_eq!(out, expected);
        assert_eq!(stats.inherited_applied, 2);
    }

    /// F1-LEC-11: lo que anota [`stutter_fragment_recording`] es lo que se
    /// aplicó, tracto a tracto, y anotar no cambia nada. Tres tractos: el
    /// `(CAG)` hereda +2 y resbala +1 (tasa 1 en trinucleótidos y solo peso
    /// en +1: sin azar); el `(AC)` hereda −3 y no resbala (tasa 0 en
    /// dinucleótidos); el `(TCA)` no hereda nada y resbala +1. Las filas
    /// llevan el índice del tracto en la lista recibida, su paso sin PCR y el
    /// clonal, cada uno en su columna. Que un tracto sin ningún paso no dé
    /// fila lo ejercita el caso límite 112 (recuentos), no esta prueba.
    #[test]
    fn the_recorded_events_are_the_applied_steps_of_each_tract() {
        let mut core = b"TAGTT".to_vec();
        core.extend_from_slice(&b"CAG".repeat(5));
        core.extend_from_slice(b"TTGT");
        core.extend_from_slice(&b"AC".repeat(6));
        core.extend_from_slice(b"TTC");
        core.extend_from_slice(&b"TCA".repeat(5));
        let template = template_with(&core);
        let tracts = [
            TractSpan {
                start: 300,
                end: 320,
                motif: b"CAG",
            },
            TractSpan {
                start: 324,
                end: 336,
                motif: b"AC",
            },
            TractSpan {
                start: 339,
                end: 354,
                motif: b"TCA",
            },
        ];
        let model = StutterModel {
            rates: [0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
            step_weights: [0.0, 0.0, 0.0, 1.0],
        };
        let inherited = Some(InheritedSteps {
            tracts: &[0, 1],
            net: &[2, -3],
        });
        let mut plain_stats = StutterStats::default();
        let plain = stutter_fragment(
            &model,
            &mut Scripted::new(&[]),
            &template[100..500],
            100,
            &tracts,
            150,
            &mut plain_stats,
            inherited,
        );
        let mut stats = StutterStats::default();
        let mut events = Vec::new();
        let recorded = stutter_fragment_recording(
            &model,
            &mut Scripted::new(&[]),
            &template[100..500],
            100,
            &tracts,
            150,
            &mut stats,
            inherited,
            Some(&mut events),
        );
        assert_eq!(recorded, plain);
        assert_eq!(stats, plain_stats);
        assert_eq!(
            events,
            [
                StutterEvent {
                    tract: 0,
                    steps: 1,
                    clonal: 2
                },
                StutterEvent {
                    tract: 1,
                    steps: 0,
                    clonal: -3
                },
                StutterEvent {
                    tract: 2,
                    steps: 1,
                    clonal: 0
                },
            ]
        );
        let mut expected = template[100..305].to_vec();
        expected.extend_from_slice(&b"CAG".repeat(8));
        expected.extend_from_slice(b"TTGT");
        expected.extend_from_slice(&b"AC".repeat(3));
        expected.extend_from_slice(b"TTC");
        expected.extend_from_slice(&b"TCA".repeat(6));
        expected.extend_from_slice(&template[354..500]);
        assert_eq!(recorded.unwrap(), expected);
    }

    /// El paso heredado cae **donde empieza la tirada más larga**, no al
    /// principio de la ventana del tracto. Tracto `TAGTT(CAG)×3` con +1: sale
    /// `TAGTT(CAG)×4`; aplicado al inicio de la ventana insertaría `TAG`,
    /// que no es una unidad de la repetición. Detrás, `(AC)×6` con −4, que
    /// solo cabe si el +1 desplazó su ventana (sin desplazar, la ventana
    /// pierde tres bases del `(AC)` y ve cuatro unidades).
    #[test]
    fn an_inherited_step_lands_on_the_longest_run() {
        let mut core = b"TAGTT".to_vec();
        core.extend_from_slice(&b"CAG".repeat(3));
        core.extend_from_slice(b"TTGT");
        core.extend_from_slice(&b"AC".repeat(6));
        let template = template_with(&core);
        let tracts = [
            TractSpan {
                start: 300,
                end: 314,
                motif: b"CAG",
            },
            TractSpan {
                start: 318,
                end: 330,
                motif: b"AC",
            },
        ];
        let silent = StutterModel {
            rates: [0.0; 6],
            step_weights: [1.0, 1.0, 1.0, 1.0],
        };
        let mut stats = StutterStats::default();
        let out = stutter_fragment(
            &silent,
            &mut Scripted::new(&[]),
            &template[100..500],
            100,
            &tracts,
            150,
            &mut stats,
            Some(InheritedSteps {
                tracts: &[0, 1],
                net: &[1, -4],
            }),
        )
        .unwrap();
        let mut expected = template[100..305].to_vec();
        expected.extend_from_slice(&b"CAG".repeat(4));
        expected.extend_from_slice(b"TTGT");
        expected.extend_from_slice(&b"AC".repeat(2));
        expected.extend_from_slice(&template[330..500]);
        assert_eq!(out, expected);
        assert_eq!(stats.inherited_applied, 2);
    }
}
