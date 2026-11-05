//! **El generador de *indels* de la matriz poblacional** (DTC-106; pasos
//! F2.2.30 y F2.2.31 del plan de *indels* poblacionales).
//!
//! Tres propiedades, cada una con su fixture **saturado** y su oráculo escrito
//! aquí, sin llamar al programa para decidir lo que comprueba:
//!
//! 1. **Cada fila sale normalizada por construcción.** Sobre una referencia
//!    hecha de homopolímeros —donde casi cualquier deleción de longitud libre
//!    quedaría desalineada—, un normalizador escrito en la prueba (recorte por
//!    la derecha y desplazamiento a la izquierda, el algoritmo de `vt
//!    normalize`) tiene que devolver cada fila tal cual.
//! 2. **Ninguna fila toca un tracto del catálogo**, con la regla de tocar de
//!    REQ-IND-70 **reescrita aquí** en base 1, con dos semillas y tractos que
//!    cubren el 40 % de la referencia.
//! 3. **El reparto por el resto**: con espectros altos (`[0,6; 0,99)`) y
//!    densidades que fuerzan solapes, ninguna suma por locus compuesto pasa de
//!    1 —sin el reparto, la preparación rechazaría—, la auditoría publicada
//!    cumple la fórmula y existe al menos un locus compuesto de tres filas.

use std::collections::{BTreeMap, BTreeSet};

use genome_population_simulator::identity::ReferenceId;
use genome_population_simulator::population_snvs::{
    ExcludedIntervals, GeneratedIndels, GeneratedLocusCount, GeneratedPopulationFrequency,
    GeneratedSpatialMode, GeneratedSubstitutionProfile, MatrixVariantKind,
    PopulationSnvsGenerationConfig, PopulationSnvsGenerationError, PreparedPopulationSnv,
    PreparedPopulationSnvs, generate_population_snvs_from_reference_excluding,
};
use genome_population_simulator::randomness::RootSeed;
use genome_population_simulator::reference::{
    DnaSequence, FastaHeader, Reference, ReferenceOrigin, ReferenceSequence, SequenceClass,
};

fn reference(sequences: &[(&str, Vec<u8>)]) -> Reference {
    let sequences = sequences
        .iter()
        .map(|(id, bases)| {
            let sequence_id = genome_population_simulator::identity::SequenceId::parse(*id, "test")
                .expect("sequence id");
            let sequence = DnaSequence::try_from_bytes(bases).expect("DNA sequence");
            ReferenceSequence::new(
                sequence_id,
                FastaHeader::parse(id.as_bytes()).expect("FASTA header"),
                SequenceClass::Chromosome,
                &sequence,
            )
            .expect("reference sequence")
        })
        .collect();
    Reference::new(
        ReferenceId::parse("ref-indels", "test").expect("reference id"),
        ReferenceOrigin::Generated,
        sequences,
    )
    .expect("reference")
}

/// Bases pseudoaleatorias reproducibles (xorshift64), sin depender del
/// programa.
fn random_bases(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[usize::try_from(state >> 62).expect("dos bits")]
        })
        .collect()
}

/// Homopolímeros de 2 a 9 bases, cada uno de una base distinta de la del
/// anterior, con un tramo de `N` cada veinte tiradas.
fn homopolymer_bases(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut bases = Vec::with_capacity(length);
    let mut previous = b'N';
    let mut runs = 0;
    while bases.len() < length {
        runs += 1;
        let base = if runs % 20 == 0 {
            b'N'
        } else {
            let mut base;
            loop {
                base = b"ACGT"[usize::try_from(next() >> 62).expect("dos bits")];
                if base != previous {
                    break;
                }
            }
            base
        };
        let run = 2 + usize::try_from(next() % 8).expect("pequeño");
        bases.extend(std::iter::repeat_n(base, run));
        previous = base;
    }
    bases.truncate(length);
    bases
}

fn population(id: &str, min: f64, max: f64) -> GeneratedPopulationFrequency {
    GeneratedPopulationFrequency {
        population_id: id.into(),
        min_alt_af: min,
        max_alt_af: max,
        spectrum: None,
    }
}

fn config(
    snvs: u64,
    indels: u64,
    insertion_fraction: Option<f64>,
    populations: Vec<GeneratedPopulationFrequency>,
) -> PopulationSnvsGenerationConfig {
    PopulationSnvsGenerationConfig {
        count: GeneratedLocusCount::Exact(snvs),
        spatial: GeneratedSpatialMode::Uniform,
        substitution_profile: GeneratedSubstitutionProfile::UniformSnv12V1,
        populations,
        indels: Some(GeneratedIndels {
            count: GeneratedLocusCount::Exact(indels),
            insertion_fraction,
            length_geometric_p: None,
            max_length: None,
        }),
    }
}

fn seed(byte: u8) -> RootSeed {
    RootSeed::from_bytes([byte; 32])
}

fn generate(
    config: &PopulationSnvsGenerationConfig,
    reference: &Reference,
    seed: RootSeed,
    excluded: &ExcludedIntervals,
) -> Result<PreparedPopulationSnvs, PopulationSnvsGenerationError> {
    generate_population_snvs_from_reference_excluding(config, reference, seed, 1e-9, excluded)
}

/// Las variantes *indel* distintas de la matriz, una por identificador.
fn indel_variants(matrix: &PreparedPopulationSnvs) -> Vec<&PreparedPopulationSnv> {
    let mut seen = BTreeSet::new();
    matrix
        .rows()
        .iter()
        .filter(|row| row.reference().len() != row.alternate().len())
        .filter(|row| seen.insert(row.variant_id().as_str()))
        .collect()
}

/// **Normalizador independiente** (Tan, Abecasis y Kang, 2015, el de `vt
/// normalize`): mientras los dos alelos acaben en la misma base, se recorta
/// esa base y, si un alelo se queda vacío, se le antepone la base de la
/// referencia anterior y se retrocede una posición; después se recortan por la
/// izquierda las bases comunes mientras los dos alelos tengan más de una. Si
/// no puede retroceder porque está en la primera base, devuelve `None`.
fn normalized(
    sequence: &[u8],
    position: usize,
    reference: &str,
    alternate: &str,
) -> Option<(usize, String, String)> {
    let mut position = position;
    let mut reference = reference.as_bytes().to_vec();
    let mut alternate = alternate.as_bytes().to_vec();
    loop {
        let mut changed = false;
        if reference.last() == alternate.last() && !reference.is_empty() && !alternate.is_empty() {
            reference.pop();
            alternate.pop();
            changed = true;
        }
        if reference.is_empty() || alternate.is_empty() {
            if position == 1 {
                return None;
            }
            position -= 1;
            let base = sequence[position - 1];
            reference.insert(0, base);
            alternate.insert(0, base);
            changed = true;
        }
        if !changed {
            break;
        }
    }
    while reference.len() > 1 && alternate.len() > 1 && reference[0] == alternate[0] {
        reference.remove(0);
        alternate.remove(0);
        position += 1;
    }
    Some((
        position,
        String::from_utf8(reference).expect("ASCII"),
        String::from_utf8(alternate).expect("ASCII"),
    ))
}

/// Lo que toda fila *indel* generada cumple contra la referencia, comprobado
/// sin el programa: `ref` es la referencia, solo A/C/G/T, ancla compartida,
/// una base detrás, longitud en `[1, 49]` y forma normalizada.
fn assert_well_formed(sequence: &[u8], row: &PreparedPopulationSnv) {
    let position = usize::try_from(row.position_1based()).expect("posición");
    let reference = row.reference();
    let alternate = row.alternate();
    let label = format!(
        "{}:{} {reference}>{alternate}",
        row.contig().as_str(),
        position
    );
    assert_eq!(
        &sequence[position - 1..position - 1 + reference.len()],
        reference.as_bytes(),
        "{label}: ref no es la referencia"
    );
    for allele in [reference, alternate] {
        assert!(
            allele.bytes().all(|base| b"ACGT".contains(&base)),
            "{label}: base que no es A/C/G/T"
        );
    }
    assert_eq!(
        reference.as_bytes()[0],
        alternate.as_bytes()[0],
        "{label}: sin ancla"
    );
    assert!(
        position - 1 + reference.len() < sequence.len(),
        "{label}: no deja una base detrás"
    );
    let length = reference.len().abs_diff(alternate.len());
    assert!((1..=49).contains(&length), "{label}: longitud {length}");
    assert!(
        reference.len() == 1 || alternate.len() == 1,
        "{label}: no es pura"
    );
    assert_eq!(
        normalized(sequence, position, reference, alternate),
        Some((position, reference.to_owned(), alternate.to_owned())),
        "{label}: no está normalizada"
    );
}

/// **Cada fila *indel* generada sale ya alineada a la izquierda** (F2.2.30,
/// DP-IND-07).
///
/// La referencia es de homopolímeros: una deleción dentro de una tirada solo
/// queda alineada si alcanza la tirada siguiente, de modo que quitar la
/// condición `ref[a] ≠ ref[a + k]` del generador produce deleciones
/// desalineadas a montones y esta prueba muere. Se piden casi todas las anclas
/// elegibles, con las dos clases, y se exige que haya de las dos; el recuento
/// exacto se conserva.
#[test]
fn generated_indels_are_left_aligned_by_construction_on_a_homopolymer_reference() {
    let bases = homopolymer_bases(0x5eed_0001, 3000);
    let reference = reference(&[("chr1", bases.clone())]);
    for root in [seed(3), seed(11)] {
        let matrix = generate(
            &config(0, 2000, Some(0.5), vec![population("P1", 0.1, 0.5)]),
            &reference,
            root,
            &ExcludedIntervals::new(),
        )
        .expect("matriz generada");
        let indels = indel_variants(&matrix);
        assert_eq!(indels.len(), 2000, "el recuento exacto se conserva");
        let deletions = indels
            .iter()
            .filter(|row| row.kind() == MatrixVariantKind::Deletion)
            .count();
        let insertions = indels
            .iter()
            .filter(|row| row.kind() == MatrixVariantKind::Insertion)
            .count();
        assert!(
            deletions > 200 && insertions > 200,
            "{deletions} deleciones, {insertions} inserciones"
        );
        // Fixture no degenerado: buena parte de las deleciones nace dentro de
        // una tirada, donde la longitud libre estaría casi siempre desalineada.
        let inside_a_run = indels
            .iter()
            .filter(|row| row.kind() == MatrixVariantKind::Deletion)
            .filter(|row| {
                let anchor = usize::try_from(row.position_1based()).expect("posición") - 1;
                bases[anchor + 1] == bases[anchor]
            })
            .count();
        assert!(
            inside_a_run > 100,
            "solo {inside_a_run} deleciones dentro de una tirada"
        );
        for row in &indels {
            assert_well_formed(&bases, row);
        }
        // Una sola fila por ancla.
        let anchors = indels
            .iter()
            .map(|row| row.position_1based())
            .collect::<BTreeSet<_>>();
        assert_eq!(anchors.len(), indels.len());
    }
}

/// La regla de tocar de REQ-IND-70, **escrita aquí** en base 1 y sin llamar
/// al programa: tracto `S..E` cerrado, fila anclada en `p`. Un SNV toca si
/// `S ≤ p ≤ E`; una deleción de `k` si `p+1..p+k` comparte una base con
/// `S..E`; una inserción si `S − 1 ≤ p ≤ E`.
fn touches(row: &PreparedPopulationSnv, first: u64, last: u64) -> bool {
    let p = row.position_1based();
    let k = u64::try_from(row.reference().len().abs_diff(row.alternate().len())).expect("k");
    match row.kind() {
        MatrixVariantKind::Snv => first <= p && p <= last,
        MatrixVariantKind::Deletion => p < last && first <= p + k,
        MatrixVariantKind::Insertion => first - 1 <= p && p <= last,
    }
}

/// **Ninguna fila generada toca un microsatélite del catálogo** (F2.2.30,
/// DP-IND-15), con dos semillas.
///
/// Tractos de 10 bases cada 25 —el 40 % de la referencia— y se piden casi
/// todas las anclas elegibles, contadas aquí: una ancla en la base anterior a
/// un tracto se elegiría con certeza práctica si el generador la admitiera.
/// Por eso muere si excluye solo `[s, e)` para los *indels* (la inserción y la
/// deleción ancladas en la base anterior se cuelan) y si no condiciona la
/// longitud de la deleción a no alcanzar el tracto siguiente.
#[test]
fn generated_rows_never_touch_a_catalog_tract_with_two_seeds() {
    let length = 4000_u64;
    let bases = random_bases(0x5eed_0002, usize::try_from(length).expect("longitud"));
    let reference = reference(&[("chr1", bases)]);
    // Tramos en base 0, semiabiertos: [20, 30), [45, 55), ...
    let tracts = (0..)
        .map(|index| (20 + 25 * index, 30 + 25 * index))
        .take_while(|(_, end)| *end < length - 5)
        .collect::<Vec<(u64, u64)>>();
    let excluded = ExcludedIntervals::from([("chr1".to_owned(), tracts.clone())]);
    // Anclas elegibles, contadas sin el programa: ni la última base ni
    // `[s − 1, e)` de ningún tracto.
    let eligible = (0..length - 1)
        .filter(|anchor| {
            !tracts
                .iter()
                .any(|(start, end)| start.saturating_sub(1) <= *anchor && anchor < end)
        })
        .count() as u64;
    let requested = eligible * 9 / 10;
    for root in [seed(5), seed(23)] {
        let matrix = generate(
            &config(1000, requested, None, vec![population("P1", 0.01, 0.2)]),
            &reference,
            root,
            &excluded,
        )
        .expect("matriz generada");
        assert_eq!(indel_variants(&matrix).len() as u64, requested);
        let mut close_calls = 0;
        for row in matrix.rows() {
            for (start, end) in &tracts {
                let (first, last) = (start + 1, *end);
                assert!(
                    !touches(row, first, last),
                    "{}:{} {}>{} toca el tracto {first}..{last}",
                    row.contig().as_str(),
                    row.position_1based(),
                    row.reference(),
                    row.alternate()
                );
                // Una deleción que se queda justo antes del tracto.
                if row.kind() == MatrixVariantKind::Deletion
                    && row.reference_end_1based() + 1 == first
                {
                    close_calls += 1;
                }
            }
        }
        assert!(
            close_calls > 5,
            "solo {close_calls} deleciones que rozan un tracto"
        );
    }
}

/// Une las filas de una población cuyos `REF` con ancla comparten una base,
/// de forma transitiva, escrito aquí: devuelve los loci como listas de filas
/// en el orden de la matriz.
fn composite_loci<'a>(rows: &[&'a PreparedPopulationSnv]) -> Vec<Vec<&'a PreparedPopulationSnv>> {
    let mut loci: Vec<(u64, Vec<&PreparedPopulationSnv>)> = Vec::new();
    for row in rows {
        let (start, end) = (row.position_1based(), row.reference_end_1based());
        match loci.last_mut() {
            Some((reach, members)) if start <= *reach => {
                *reach = (*reach).max(end);
                members.push(row);
            }
            _ => loci.push((end, vec![row])),
        }
    }
    loci.into_iter().map(|(_, members)| members).collect()
}

fn neumaier(values: &[f64]) -> f64 {
    let mut sum = 0.0_f64;
    let mut correction = 0.0;
    for value in values {
        let next = sum + value;
        correction += if sum.abs() >= value.abs() {
            (sum - next) + value
        } else {
            (value - next) + sum
        };
        sum = next;
    }
    sum + correction
}

/// **El reparto por el resto** (F2.2.31, DP-IND-08), sobre un fixture
/// saturado: 400 SNV y 300 *indels* en 600 bases, con frecuencias en
/// `[0,6; 0,99)` en dos poblaciones.
///
/// Sin el reparto, casi todo locus compuesto suma más de 1 y la preparación
/// rechaza la matriz: la prueba muere en el `expect`. Con él: ninguna suma pasa
/// de 1; cada locus de una fila conserva su frecuencia sorteada (cae en el
/// intervalo); cada locus de varias filas está en la auditoría, con la
/// efectiva igual a la del TSV, la primera sin cambiar y las demás según la
/// fórmula, recalculada aquí; y hay loci compuestos de tres filas o más, o la
/// prueba no probaría nada.
#[test]
fn overlapping_generated_rows_split_their_frequencies_by_the_remainder() {
    let bases = random_bases(0x5eed_0003, 600);
    let reference = reference(&[("chr1", bases)]);
    let matrix = generate(
        &config(
            400,
            300,
            None,
            vec![population("P1", 0.6, 0.99), population("P2", 0.6, 0.99)],
        ),
        &reference,
        seed(9),
        &ExcludedIntervals::new(),
    )
    .expect("sin el reparto por el resto la preparación rechazaría la matriz");
    let report = matrix.generated_indels().expect("informe del generador");
    let audited = report
        .remainder_split()
        .iter()
        .map(|group| {
            (
                (
                    group.population_id(),
                    group.position().parse::<u64>().expect("posición"),
                ),
                group,
            )
        })
        .collect::<BTreeMap<_, _>>();
    let mut largest = 0;
    let mut multi_row_loci = 0;
    for population in ["P1", "P2"] {
        let rows = matrix
            .rows()
            .iter()
            .filter(|row| row.population_id().as_str() == population)
            .collect::<Vec<_>>();
        for locus in composite_loci(&rows) {
            let frequencies = locus.iter().map(|row| row.alt_af()).collect::<Vec<_>>();
            assert!(
                neumaier(&frequencies) <= 1.0,
                "{population}: suma {frequencies:?}"
            );
            if locus.len() == 1 {
                assert!(
                    (0.6..0.99).contains(&locus[0].alt_af()),
                    "un locus suelto no se toca"
                );
                assert!(!audited.contains_key(&(population, locus[0].position_1based())));
                continue;
            }
            multi_row_loci += 1;
            largest = largest.max(locus.len());
            let group = audited
                .get(&(population, locus[0].position_1based()))
                .unwrap_or_else(|| panic!("{population}: locus compuesto sin auditar"));
            assert_eq!(group.values().len(), locus.len());
            let mut previous: Vec<f64> = Vec::new();
            for (value, row) in group.values().iter().zip(&locus) {
                assert_eq!(value.variant_id(), row.variant_id().as_str());
                assert_eq!(value.effective().to_bits(), row.alt_af().to_bits());
                assert!((0.6..0.99).contains(&value.sampled()));
                let expected = if previous.is_empty() {
                    value.sampled()
                } else {
                    value.sampled() * (1.0 - neumaier(&previous))
                };
                assert_eq!(value.effective().to_bits(), expected.to_bits());
                previous.push(value.effective());
            }
        }
    }
    assert_eq!(
        audited.len(),
        multi_row_loci,
        "la auditoría no lleva loci de más"
    );
    assert!(
        largest >= 3,
        "el locus compuesto mayor tiene {largest} filas"
    );
}

/// **Sin la tabla de *indels*, y fuera de los loci compuestos, los SNV no se
/// mueven** (REQ-IND-63): añadir la tabla no cambia ni las posiciones ni los
/// alelos de los SNV, y en modo estocástico tampoco la frecuencia de un SNV
/// que no se solapa con ningún *indel*. La matriz es reproducible.
#[test]
fn adding_the_indel_table_keeps_every_snv_and_the_frequency_of_the_lone_ones() {
    let bases = random_bases(0x5eed_0004, 2000);
    let reference = reference(&[("chr1", bases)]);
    let populations = vec![population("P1", 0.1, 0.9), population("P2", 0.2, 0.4)];
    let with = config(100, 60, None, populations.clone());
    let mut without = with.clone();
    without.indels = None;
    let plain = generate(&without, &reference, seed(4), &ExcludedIntervals::new()).expect("SNV");
    let mixed = generate(&with, &reference, seed(4), &ExcludedIntervals::new()).expect("mezcla");
    assert_eq!(
        mixed,
        generate(&with, &reference, seed(4), &ExcludedIntervals::new()).expect("otra vez")
    );
    assert!(plain.generated_indels().is_none());
    let spans = indel_variants(&mixed)
        .iter()
        .map(|row| (row.position_1based(), row.reference_end_1based()))
        .collect::<Vec<_>>();
    let snvs = |matrix: &PreparedPopulationSnvs| {
        matrix
            .rows()
            .iter()
            .filter(|row| row.kind() == MatrixVariantKind::Snv)
            .map(|row| {
                (
                    row.variant_id().as_str().to_owned(),
                    row.population_id().as_str().to_owned(),
                    row.position_1based(),
                    row.alt_af(),
                )
            })
            .collect::<Vec<_>>()
    };
    let (plain_snvs, mixed_snvs) = (snvs(&plain), snvs(&mixed));
    assert_eq!(plain_snvs.len(), mixed_snvs.len());
    let mut lone = 0;
    for (before, after) in plain_snvs.iter().zip(&mixed_snvs) {
        assert_eq!(before.0, after.0);
        let overlaps = spans
            .iter()
            .any(|(start, end)| *start <= before.2 && before.2 <= *end);
        if !overlaps {
            lone += 1;
            assert_eq!(before.3.to_bits(), after.3.to_bits(), "{before:?}");
        }
    }
    assert!(lone > 150);
}

/// Una alteración de la tabla de *indels*.
type IndelsMutation = Box<dyn Fn(&mut GeneratedIndels)>;

/// **La tabla de *indels* se juzga antes de generar** (REQ-CONF-129): el
/// recuento con un campo distinto del padre, una proporción fuera de
/// `[0, 1]`, un parámetro geométrico fuera de `(0, 1]` y una longitud máxima
/// de cero o que alcanza el umbral estructural (50). Y pedir más *indels* que
/// anclas elegibles. Cada caso rompe una sola cosa y espera su campo.
#[test]
fn the_indel_table_is_judged_before_generating() {
    let reference = reference(&[("chr1", random_bases(0x5eed_0005, 200))]);
    let base = config(10, 10, None, vec![population("P1", 0.1, 0.5)]);
    generate(&base, &reference, seed(1), &ExcludedIntervals::new()).expect("caso base válido");
    let cases: Vec<(&str, IndelsMutation)> = vec![
        (
            "count",
            Box::new(|indels| indels.count = GeneratedLocusCount::PoissonMean(3.0)),
        ),
        (
            "insertion_fraction",
            Box::new(|indels| indels.insertion_fraction = Some(1.000_001)),
        ),
        (
            "insertion_fraction",
            Box::new(|indels| indels.insertion_fraction = Some(-0.1)),
        ),
        (
            "insertion_fraction",
            Box::new(|indels| indels.insertion_fraction = Some(f64::NAN)),
        ),
        (
            "length_geometric_p",
            Box::new(|indels| indels.length_geometric_p = Some(0.0)),
        ),
        (
            "length_geometric_p",
            Box::new(|indels| indels.length_geometric_p = Some(1.5)),
        ),
        ("max_length", Box::new(|indels| indels.max_length = Some(0))),
        (
            "max_length",
            Box::new(|indels| indels.max_length = Some(50)),
        ),
    ];
    for (field, mutate) in cases {
        let mut broken = base.clone();
        mutate(broken.indels.as_mut().expect("tabla"));
        assert_eq!(
            generate(&broken, &reference, seed(1), &ExcludedIntervals::new()),
            Err(PopulationSnvsGenerationError::InvalidIndelParameter { field }),
            "{field}"
        );
    }
    // Los extremos admitidos: 0 y 1 de proporción, p = 1, 49 bases.
    for mutate in [
        |indels: &mut GeneratedIndels| indels.insertion_fraction = Some(0.0),
        |indels: &mut GeneratedIndels| indels.insertion_fraction = Some(1.0),
        |indels: &mut GeneratedIndels| indels.length_geometric_p = Some(1.0),
        |indels: &mut GeneratedIndels| indels.max_length = Some(49),
    ] {
        let mut edge = base.clone();
        mutate(edge.indels.as_mut().expect("tabla"));
        generate(&edge, &reference, seed(1), &ExcludedIntervals::new()).expect("extremo admitido");
    }
    let mut too_many = base;
    too_many.indels.as_mut().expect("tabla").count = GeneratedLocusCount::Exact(200);
    assert_eq!(
        generate(&too_many, &reference, seed(1), &ExcludedIntervals::new()),
        Err(PopulationSnvsGenerationError::InsufficientIndelSpace {
            requested: 200,
            available: 199,
        })
    );
}

/// **Los valores por omisión son los de Montgomery y col. (2013)** y el
/// recuento de Poisson usa su propio ámbito: con una media de *indels*, el
/// recuento de los SNV es el mismo que sin la tabla.
#[test]
fn defaults_and_the_poisson_count_of_the_indels() {
    let reference = reference(&[("chr1", random_bases(0x5eed_0006, 3000))]);
    let mut poisson = config(0, 0, None, vec![population("P1", 0.1, 0.5)]);
    poisson.count = GeneratedLocusCount::PoissonMean(40.0);
    poisson.indels.as_mut().expect("tabla").count = GeneratedLocusCount::PoissonMean(30.0);
    let mut plain = poisson.clone();
    plain.indels = None;
    let with = generate(&poisson, &reference, seed(2), &ExcludedIntervals::new()).expect("mezcla");
    let without = generate(&plain, &reference, seed(2), &ExcludedIntervals::new()).expect("SNV");
    let report = with.generated_indels().expect("informe");
    assert_eq!(report.parameters().effective_insertion_fraction(), 0.34);
    assert_eq!(report.parameters().effective_length_geometric_p(), 0.30);
    assert_eq!(report.parameters().effective_max_length(), 49);
    assert_eq!(indel_variants(&with).len() as u64, report.drawn_count());
    assert!(report.drawn_count() > 10, "{}", report.drawn_count());
    let snv_count = |matrix: &PreparedPopulationSnvs| {
        matrix
            .rows()
            .iter()
            .filter(|row| row.kind() == MatrixVariantKind::Snv)
            .count()
    };
    assert_eq!(snv_count(&with), snv_count(&without));
    // Las inserciones son algo más de una de cada tres.
    let insertions = indel_variants(&with)
        .iter()
        .filter(|row| row.kind() == MatrixVariantKind::Insertion)
        .count();
    assert!(insertions > 0 && insertions < indel_variants(&with).len());
}
