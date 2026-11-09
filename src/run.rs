//! Ejecución de un escenario: `gps run` y `gps batch`.
//!
//! 1. Referencia (simulada o leída), con los microsatélites plantados si se
//!    piden → `reference.fa`; detección de microsatélites sobre ella.
//! 2. Matriz (generada, suministrada o vacía) y sus loci compuestos; los que
//!    caben en un microsatélite se absorben y lo que no cabe lo retira.
//!    Abanico de alelos de cada microsatélite.
//! 3. **Verdad por loci**: en lotes de loci (de la matriz y microsatélites,
//!    en orden de posición), cada individuo (en paralelo) sortea sus alelos
//!    y el escritor del VCF los recibe locus a locus. Los de la matriz salen
//!    de un flujo por individuo; los de cada microsatélite, de un flujo por
//!    individuo y locus. En memoria solo hay un lote de loci × copias.
//! 4. **Haplotipos y lecturas por individuo** (en paralelo): cada individuo
//!    vuelve a sortear sus alelos desde el principio (salen los mismos),
//!    construye sus copias en una pasada ordenada y escribe su FASTA de
//!    haplotipos y sus lecturas, con el tartamudeo sobre los microsatélites
//!    de cada copia y, con PCR, en familias de duplicados con tartamudeo
//!    clonal. En memoria, las copias de los individuos en curso.
//! 5. `scenario.json`, y el directorio temporal pasa a ser el de salida: un
//!    escenario a medias nunca queda con el nombre de uno terminado.

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use noodles_bgzf as bgzf;
use rayon::prelude::*;
use serde_json::{Value, json};

use crate::config::{ReferenceSource, Scenario, SnvSource};
use crate::detection::{Tract, detect};
use crate::individual::{
    Edit, GenotypeSampler, PlacedRepeat, apply_edits, inbreeding_threshold, sites_per_copy,
};
use crate::matrix::{self, GenerateConfig, Matrix, Region, SiteKind};
use crate::microsatellite::{Classified, Microsatellite, RepeatReport, classify};
use crate::pcr::PcrStats;
use crate::planting::{PlantedTract, plant, undetected};
use crate::reads::{PairSampler, ReadStats, Template, pair_count};
use crate::reference::{Reference, write_fasta_record};
use crate::rng::{RANDOM_ALGORITHM, RootSeed};
use crate::stutter::TractSpan;
use crate::vcf::{TruthStats, TruthWriter};

/// Loci por lote al escribir la verdad.
const LOCI_PER_BATCH: usize = 1024;
/// Nivel de compresión del VCF (BGZF).
const VCF_COMPRESSION: u8 = 6;
/// Nivel de compresión de los FASTQ (BGZF, legible como gzip). La compresión
/// es casi todo el coste de las lecturas; medido en R0 el 09/11/2026 (un
/// núcleo): nivel 1, 1,8 s y 106 MB; nivel 3, 2,7 s y 65 MB; nivel 6, 5,7 s
/// y 61 MB. El 3 da casi todo el ahorro de disco por la mitad de tiempo que
/// el 6.
const FASTQ_COMPRESSION: u8 = 3;

/// Opciones de la línea de órdenes.
#[derive(Clone, Debug)]
pub struct RunOptions {
    pub output: PathBuf,
    pub threads: usize,
    pub seed: Option<RootSeed>,
}

/// Lo que devuelve un escenario terminado.
#[derive(Clone, Debug)]
pub struct RunSummary {
    pub records: u64,
    pub read_pairs: u64,
}

fn io_error(what: &str, path: &Path) -> impl Fn(std::io::Error) -> String {
    let message = format!("{what} {}", path.display());
    move |error| format!("{message}: {error}")
}

fn bgzf_writer(path: &Path, level: u8) -> Result<bgzf::io::Writer<BufWriter<File>>, String> {
    let file = File::create(path).map_err(io_error("no se puede crear", path))?;
    let level = bgzf::io::writer::CompressionLevel::new(level).expect("valid BGZF level");
    Ok(bgzf::io::writer::Builder::default()
        .set_compression_level(level)
        .build_from_writer(BufWriter::new(file)))
}

/// Ejecuta el escenario de `config` y lo deja en `options.output`, que no
/// debe existir.
pub fn run(config: &Path, options: &RunOptions) -> Result<RunSummary, String> {
    let scenario = Scenario::load(config)?;
    let seed = options.seed.or(scenario.seed).ok_or_else(|| {
        "falta la semilla: escribe `seed` en la configuración o usa --seed".to_owned()
    })?;
    run_scenario(&scenario, seed, options)
}

/// El directorio temporal de una salida: hermano del final y con un nombre
/// que no puede confundirse con un escenario terminado.
fn partial_dir(output: &Path) -> Result<PathBuf, String> {
    let name = output
        .file_name()
        .ok_or_else(|| format!("la salida {} no tiene nombre", output.display()))?;
    let mut partial = name.to_os_string();
    partial.push(".gps-partial");
    Ok(output.with_file_name(partial))
}

/// Ejecuta un escenario ya leído con una semilla dada.
pub fn run_scenario(
    scenario: &Scenario,
    seed: RootSeed,
    options: &RunOptions,
) -> Result<RunSummary, String> {
    if options.output.exists() {
        return Err(format!(
            "la salida {} ya existe; no se sobrescribe",
            options.output.display()
        ));
    }
    let partial = partial_dir(&options.output)?;
    if partial.exists() {
        fs::remove_dir_all(&partial).map_err(io_error("no se puede borrar", &partial))?;
    }
    fs::create_dir_all(&partial).map_err(io_error("no se puede crear", &partial))?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads.max(1))
        .build()
        .map_err(|e| format!("no se pueden crear los hilos: {e}"))?;
    let result = pool.install(|| produce(scenario, seed, &partial));
    match result {
        Ok(summary) => {
            fs::rename(&partial, &options.output)
                .map_err(io_error("no se puede renombrar a", &options.output))?;
            Ok(summary)
        }
        Err(error) => {
            let _ = fs::remove_dir_all(&partial);
            Err(error)
        }
    }
}

fn load_reference(scenario: &Scenario, seed: RootSeed) -> Result<Reference, String> {
    match &scenario.reference {
        ReferenceSource::Simulated {
            sequences,
            composition,
        } => Ok(Reference::simulate(seed, sequences, *composition)),
        ReferenceSource::Supplied { fasta } => {
            let bytes = fs::read(fasta).map_err(io_error("no se puede leer el FASTA", fasta))?;
            Reference::parse_fasta(&bytes).map_err(|e| format!("{}: {e}", fasta.display()))
        }
    }
}

fn load_matrix(
    scenario: &Scenario,
    reference: &Reference,
    tracts: &[Tract],
    seed: RootSeed,
) -> Result<(Matrix, Value), String> {
    let populations: Vec<String> = scenario.populations.iter().map(|p| p.id.clone()).collect();
    let (sites, generated, report) = match &scenario.snvs {
        SnvSource::None => (Vec::new(), false, Value::Null),
        SnvSource::Supplied { tsv } => {
            let text = fs::read_to_string(tsv).map_err(io_error("no se puede leer el TSV", tsv))?;
            let sites = matrix::parse_supplied(&text, reference, &populations)
                .map_err(|e| format!("{}: {e}", tsv.display()))?;
            (sites, false, Value::Null)
        }
        SnvSource::Generated(generated) => {
            let mut regions = Vec::with_capacity(generated.regions.len());
            for region in &generated.regions {
                let seq = reference.index_of(&region.sequence).ok_or_else(|| {
                    format!(
                        "[[snvs.regions]]: la secuencia «{}» no existe",
                        region.sequence
                    )
                })?;
                let length = reference.sequences[seq].bases.len() as u64;
                if region.end > length {
                    return Err(format!(
                        "[[snvs.regions]]: {}:{}-{} pasa del final de la secuencia ({length})",
                        region.sequence, region.start, region.end
                    ));
                }
                regions.push(Region {
                    seq,
                    start: (region.start - 1) as usize,
                    end: region.end as usize,
                    weight: region.weight,
                });
            }
            let config = GenerateConfig {
                snps: generated.snps,
                indels: generated.indels.map(|count| matrix::IndelParameters {
                    count,
                    insertion_fraction: generated.insertion_fraction,
                    length_geometric_p: generated.length_geometric_p,
                    max_length: generated.max_indel_length,
                }),
                regions,
                outside_weight: generated.outside_weight,
                substitution: generated.substitution,
                spectra: scenario
                    .populations
                    .iter()
                    .map(|p| (p.id.clone(), p.spectrum.clone().expect("checked by config")))
                    .collect(),
                tracts: tracts.iter().map(|t| (t.seq, t.start, t.end)).collect(),
            };
            let (sites, report) = matrix::generate(&config, reference, seed)?;
            let report = json!({
                "snps": report.snps,
                "indels": report.indels,
                "insertions": report.insertions,
                "deletions": report.deletions,
            });
            (sites, true, report)
        }
    };
    let matrix = matrix::build(sites, reference, generated)?;
    Ok((matrix, report))
}

/// Recuentos de un individuo.
#[derive(Clone, Debug, Default)]
struct IndividualCounts {
    alternate_sites: Vec<u64>,
    reads: ReadStats,
}

/// Lo que sale de preparar la referencia y los microsatélites.
struct Prepared {
    reference: Reference,
    planted: Vec<PlantedTract>,
    undetected: Vec<PlantedTract>,
    matrix: Matrix,
    generation: Value,
    repeats: Vec<Microsatellite>,
    report: Option<RepeatReport>,
}

/// Referencia, plantado, detección, matriz y clasificación.
fn prepare(scenario: &Scenario, seed: RootSeed) -> Result<Prepared, String> {
    let mut reference = load_reference(scenario, seed)?;
    let microsatellites = scenario.microsatellites.as_ref();
    let planted = match microsatellites {
        Some(config) if !config.planted.is_empty() => {
            plant(&mut reference, &config.planted, &config.criteria, seed)?
        }
        _ => Vec::new(),
    };
    let tracts =
        microsatellites.map_or_else(Vec::new, |config| detect(&reference, &config.criteria));
    let undetected: Vec<PlantedTract> =
        undetected(&planted, &tracts).into_iter().cloned().collect();
    let (matrix, generation) = load_matrix(scenario, &reference, &tracts, seed)?;
    let (matrix, repeats, report) = match microsatellites {
        None => (matrix, Vec::new(), None),
        Some(config) => {
            let copies = scenario.individuals().len() as u64 * u64::from(scenario.ploidy);
            let Classified {
                matrix,
                repeats,
                report,
            } = classify(
                tracts,
                matrix,
                &reference,
                seed,
                config.slippage,
                config.criteria.max_units,
                copies,
                scenario.populations.len(),
            )?;
            (matrix, repeats, Some(report))
        }
    };
    Ok(Prepared {
        reference,
        planted,
        undetected,
        matrix,
        generation,
        repeats,
        report,
    })
}

fn produce(scenario: &Scenario, seed: RootSeed, dir: &Path) -> Result<RunSummary, String> {
    let prepared = prepare(scenario, seed)?;
    let reference = &prepared.reference;
    let path = dir.join("reference.fa");
    let mut out =
        BufWriter::new(File::create(&path).map_err(io_error("no se puede crear", &path))?);
    for sequence in &reference.sequences {
        write_fasta_record(&mut out, &sequence.id, &sequence.bases)
            .map_err(io_error("no se puede escribir", &path))?;
    }
    out.flush()
        .map_err(io_error("no se puede escribir", &path))?;
    drop(out);

    let individuals = scenario.individuals();
    let ploidy = usize::from(scenario.ploidy);
    let samples: Vec<String> = individuals.iter().map(|(id, _)| id.clone()).collect();
    let truth_input = TruthInput {
        scenario,
        seed,
        matrix: &prepared.matrix,
        repeats: &prepared.repeats,
        reference,
    };

    let (truth, alternate_sites) = write_truth(&truth_input, &samples, dir)?;
    let mut counts: Vec<IndividualCounts> = alternate_sites
        .chunks(ploidy)
        .map(|chunk| IndividualCounts {
            alternate_sites: chunk.to_vec(),
            reads: ReadStats::default(),
        })
        .collect();

    let mut zero_coverage = Vec::new();
    if scenario.reads.is_some() || scenario.haplotypes {
        if scenario.reads.is_some() {
            fs::create_dir(dir.join("reads")).map_err(io_error("no se puede crear", dir))?;
        }
        if scenario.haplotypes {
            fs::create_dir(dir.join("haplotypes")).map_err(io_error("no se puede crear", dir))?;
        }
        if let Some(reads) = &scenario.reads {
            zero_coverage = reference
                .sequences
                .iter()
                .filter(|sequence| sequence.bases.len() < reads.profile.insert.min)
                .map(|sequence| sequence.id.clone())
                .collect();
        }
        let read_stats: Vec<ReadStats> = individuals
            .par_iter()
            .map(|(id, population)| individual_outputs(&truth_input, dir, id, *population))
            .collect::<Result<_, _>>()?;
        for (count, stats) in counts.iter_mut().zip(read_stats) {
            count.reads = stats;
        }
    }

    let read_pairs: u64 = counts.iter().map(|c| c.reads.pairs).sum();
    let document = scenario_document(
        &truth_input,
        &prepared,
        truth,
        &individuals,
        &counts,
        &zero_coverage,
    );
    let path = dir.join("scenario.json");
    let mut text = serde_json::to_string_pretty(&document).expect("JSON");
    text.push('\n');
    fs::write(&path, text).map_err(io_error("no se puede escribir", &path))?;
    Ok(RunSummary {
        records: truth.records,
        read_pairs,
    })
}

/// Lo que comparten la verdad y las salidas por individuo.
struct TruthInput<'a> {
    scenario: &'a Scenario,
    seed: RootSeed,
    matrix: &'a Matrix,
    repeats: &'a [Microsatellite],
    reference: &'a Reference,
}

/// Un locus de la verdad: de la matriz o un microsatélite.
#[derive(Clone, Copy, Debug)]
enum Item {
    Locus(usize),
    Repeat(usize),
}

/// Los loci de la matriz y los microsatélites en orden de inicio de
/// registro (el de un microsatélite es su base de anclaje).
fn truth_order(matrix: &Matrix, repeats: &[Microsatellite]) -> Vec<Item> {
    let mut items: Vec<((usize, usize, u8), Item)> = matrix
        .loci
        .iter()
        .enumerate()
        .map(|(index, locus)| {
            let site = &matrix.sites[locus.first];
            ((site.seq, site.pos, 0), Item::Locus(index))
        })
        .chain(repeats.iter().enumerate().map(|(index, repeat)| {
            (
                (repeat.tract.seq, repeat.record_start(), 1),
                Item::Repeat(index),
            )
        }))
        .collect();
    items.sort_by_key(|(key, _)| *key);
    items.into_iter().map(|(_, item)| item).collect()
}

/// El sorteo de un individuo durante la escritura de la verdad.
struct TruthSampler<'a> {
    id: &'a str,
    population: usize,
    threshold: Option<f64>,
    matrix: GenotypeSampler,
    matrix_alleles: Vec<u8>,
    repeat_alleles: Vec<u8>,
}

/// Escribe `truth.vcf.gz` y su índice; devuelve los recuentos y los alelos
/// alternativos de cada copia (individuo a individuo, copia a copia).
fn write_truth(
    input: &TruthInput<'_>,
    samples: &[String],
    dir: &Path,
) -> Result<(TruthStats, Vec<u64>), String> {
    let scenario = input.scenario;
    let ploidy = usize::from(scenario.ploidy);
    let path = dir.join("truth.vcf.gz");
    let writer = bgzf_writer(&path, VCF_COMPRESSION)?;
    let mut truth = TruthWriter::new(
        writer,
        input.matrix,
        input.repeats,
        input.reference,
        samples,
        scenario.ploidy,
    )
    .map_err(io_error("no se puede escribir", &path))?;
    let individuals = scenario.individuals();
    let mut samplers: Vec<TruthSampler<'_>> = individuals
        .iter()
        .map(|(id, population)| {
            let inbreeding = scenario.populations[*population].inbreeding;
            TruthSampler {
                id,
                population: *population,
                threshold: inbreeding_threshold(inbreeding, scenario.ploidy),
                matrix: GenotypeSampler::new(
                    input.seed,
                    id,
                    *population,
                    inbreeding,
                    scenario.ploidy,
                ),
                matrix_alleles: Vec::new(),
                repeat_alleles: Vec::new(),
            }
        })
        .collect();
    let order = truth_order(input.matrix, input.repeats);
    let copies = samples.len() * ploidy;
    let mut alternate_sites = vec![0_u64; copies];
    let mut column = vec![0_u8; copies];
    for batch in order.chunks(LOCI_PER_BATCH) {
        let matrix_count = batch
            .iter()
            .filter(|item| matches!(item, Item::Locus(_)))
            .count();
        samplers.par_iter_mut().for_each(|state| {
            state.matrix_alleles.clear();
            state
                .matrix
                .sample_next(input.matrix, matrix_count, &mut state.matrix_alleles);
            state.repeat_alleles.clear();
            for item in batch {
                if let Item::Repeat(index) = item {
                    input.repeats[*index].sample(
                        input.seed,
                        state.id,
                        state.population,
                        state.threshold,
                        ploidy,
                        &mut state.repeat_alleles,
                    );
                }
            }
        });
        let (mut matrix_offset, mut repeat_offset) = (0, 0);
        for item in batch {
            let is_repeat = matches!(item, Item::Repeat(_));
            let offset = if is_repeat {
                &mut repeat_offset
            } else {
                &mut matrix_offset
            };
            for (individual, state) in samplers.iter().enumerate() {
                let alleles = if is_repeat {
                    &state.repeat_alleles
                } else {
                    &state.matrix_alleles
                };
                let chunk = &alleles[*offset * ploidy..(*offset + 1) * ploidy];
                column[individual * ploidy..(individual + 1) * ploidy].copy_from_slice(chunk);
            }
            *offset += 1;
            for (copy, allele) in column.iter().enumerate() {
                if *allele > 0 {
                    alternate_sites[copy] += 1;
                }
            }
            match item {
                Item::Locus(index) => truth.push_locus(*index, &column)?,
                Item::Repeat(index) => truth.push_repeat(*index, &column)?,
            }
        }
    }
    let (writer, stats) = truth.finish()?;
    writer
        .finish()
        .and_then(|mut inner| inner.flush())
        .map_err(io_error("no se puede cerrar", &path))?;
    let index = noodles_vcf::fs::index(&path).map_err(io_error("no se puede indexar", &path))?;
    let index_path = dir.join("truth.vcf.gz.tbi");
    noodles_tabix::fs::write(&index_path, &index)
        .map_err(io_error("no se puede escribir", &index_path))?;
    Ok((stats, alternate_sites))
}

/// Las copias de un individuo: `haplotypes[copia][secuencia]` y, en las
/// mismas posiciones, dónde quedó cada microsatélite.
type Copies = (Vec<Vec<Vec<u8>>>, Vec<Vec<Vec<PlacedRepeat>>>);

/// Vuelve a sortear un individuo y construye sus copias.
fn build_copies(input: &TruthInput<'_>, id: &str, population: usize) -> Result<Copies, String> {
    let scenario = input.scenario;
    let matrix = input.matrix;
    let reference = input.reference;
    let ploidy = usize::from(scenario.ploidy);
    let inbreeding = scenario.populations[population].inbreeding;
    let mut alleles = Vec::with_capacity(matrix.loci.len() * ploidy);
    GenotypeSampler::new(input.seed, id, population, inbreeding, scenario.ploidy).sample_next(
        matrix,
        matrix.loci.len(),
        &mut alleles,
    );
    let per_copy = sites_per_copy(matrix, &alleles, ploidy);
    drop(alleles);
    let threshold = inbreeding_threshold(inbreeding, scenario.ploidy);
    let mut repeat_alleles = Vec::with_capacity(input.repeats.len() * ploidy);
    for repeat in input.repeats {
        repeat.sample(
            input.seed,
            id,
            population,
            threshold,
            ploidy,
            &mut repeat_alleles,
        );
    }
    let mut haplotypes: Vec<Vec<Vec<u8>>> = Vec::with_capacity(ploidy);
    let mut placed_repeats: Vec<Vec<Vec<PlacedRepeat>>> = Vec::with_capacity(ploidy);
    for (copy, sites) in per_copy.iter().enumerate() {
        let mut by_sequence = Vec::with_capacity(reference.sequences.len());
        let mut placed_by_sequence = Vec::with_capacity(reference.sequences.len());
        let mut cursor = 0;
        let mut repeat_cursor = 0;
        for (seq, sequence) in reference.sequences.iter().enumerate() {
            let mut edits: Vec<Edit<'_>> = Vec::new();
            while cursor < sites.len() && matrix.sites[sites[cursor]].seq == seq {
                edits.push(Edit::of_site(&matrix.sites[sites[cursor]]));
                cursor += 1;
            }
            while repeat_cursor < input.repeats.len()
                && input.repeats[repeat_cursor].tract.seq == seq
            {
                let repeat = &input.repeats[repeat_cursor];
                let allele = repeat_alleles[repeat_cursor * ploidy + copy];
                edits.push(Edit {
                    start: repeat.tract.start,
                    end: repeat.tract.end,
                    bases: &repeat.alleles[usize::from(allele)],
                    repeat: Some(repeat_cursor as u32),
                });
                repeat_cursor += 1;
            }
            let mut placed = Vec::new();
            by_sequence.push(apply_edits(&sequence.bases, &mut edits, &mut placed)?);
            placed_by_sequence.push(placed);
        }
        haplotypes.push(by_sequence);
        placed_repeats.push(placed_by_sequence);
    }
    Ok((haplotypes, placed_repeats))
}

/// Haplotipos y lecturas de un individuo.
fn individual_outputs(
    input: &TruthInput<'_>,
    dir: &Path,
    id: &str,
    population: usize,
) -> Result<ReadStats, String> {
    let scenario = input.scenario;
    let reference = input.reference;
    let (haplotypes, placed) = build_copies(input, id, population)?;
    if scenario.haplotypes {
        let path = dir.join("haplotypes").join(format!("{id}.fa"));
        let file = File::create(&path).map_err(io_error("no se puede crear", &path))?;
        let mut out = BufWriter::new(file);
        for (copy, by_sequence) in haplotypes.iter().enumerate() {
            for (sequence, bases) in reference.sequences.iter().zip(by_sequence) {
                write_fasta_record(
                    &mut out,
                    &format!("{id}#{}#{}", copy + 1, sequence.id),
                    bases,
                )
                .map_err(io_error("no se puede escribir", &path))?;
            }
        }
        out.flush()
            .map_err(io_error("no se puede escribir", &path))?;
    }
    let Some(reads) = &scenario.reads else {
        return Ok(ReadStats::default());
    };
    let spans: Vec<Vec<Vec<TractSpan<'_>>>> = placed
        .iter()
        .map(|by_sequence| {
            by_sequence
                .iter()
                .map(|placed| {
                    placed
                        .iter()
                        .map(|p| TractSpan {
                            start: p.start,
                            end: p.end,
                            motif: &input.repeats[p.repeat as usize].tract.motif,
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    let templates: Vec<Template<'_>> = haplotypes
        .iter()
        .zip(&spans)
        .enumerate()
        .flat_map(|(copy, (by_sequence, spans))| {
            reference.sequences.iter().zip(by_sequence).zip(spans).map(
                move |((sequence, bases), tracts)| Template {
                    copy: copy + 1,
                    sequence: &sequence.id,
                    bases,
                    tracts,
                },
            )
        })
        .collect();
    let haploid_length: u64 = reference
        .sequences
        .iter()
        .filter(|sequence| sequence.bases.len() >= reads.profile.insert.min)
        .map(|sequence| sequence.bases.len() as u64)
        .sum();
    let pairs = pair_count(reads.coverage, haploid_length, reads.profile.read_length);
    let mut sampler = PairSampler::new(
        &reads.profile,
        reads.errors,
        reads.stutter.as_ref(),
        &templates,
    );
    if let Some(pcr) = &reads.pcr {
        sampler = sampler.with_pcr(pcr);
    }
    let r1_path = dir.join("reads").join(format!("{id}_R1.fastq.gz"));
    let r2_path = dir.join("reads").join(format!("{id}_R2.fastq.gz"));
    let mut r1 = bgzf_writer(&r1_path, FASTQ_COMPRESSION)?;
    let mut r2 = bgzf_writer(&r2_path, FASTQ_COMPRESSION)?;
    let stats = sampler
        .write_pairs(
            &mut input.seed.stream("reads", &[id]),
            &mut input.seed.stream("stutter", &[id]),
            &mut input.seed.stream("pcr", &[id]),
            id,
            pairs,
            &mut r1,
            &mut r2,
        )
        .map_err(io_error("no se pueden escribir las lecturas de", &r1_path))?;
    for (writer, path) in [(r1, r1_path), (r2, r2_path)] {
        writer
            .finish()
            .and_then(|mut inner| inner.flush())
            .map_err(io_error("no se puede cerrar", &path))?;
    }
    Ok(stats)
}

fn planted_json(reference: &Reference, tract: &PlantedTract) -> Value {
    json!({
        "sequence": reference.sequences[tract.seq].id,
        "start": tract.start + 1,
        "end": tract.end(),
        "motif": String::from_utf8_lossy(&tract.motif),
        "copies": tract.copies,
    })
}

fn scenario_document(
    input: &TruthInput<'_>,
    prepared: &Prepared,
    truth: TruthStats,
    individuals: &[(String, usize)],
    counts: &[IndividualCounts],
    zero_coverage: &[String],
) -> Value {
    let scenario = input.scenario;
    let matrix = input.matrix;
    let kinds = |kind: SiteKind| matrix.sites.iter().filter(|s| s.kind() == kind).count();
    let total_alternates: u64 = counts.iter().flat_map(|c| &c.alternate_sites).sum();
    let copies = (individuals.len() * usize::from(scenario.ploidy)) as f64;
    let read_pairs: u64 = counts.iter().map(|c| c.reads.pairs).sum();
    let pcr = counts.iter().fold(PcrStats::default(), |mut total, c| {
        let one = c.reads.pcr;
        total.families += one.families;
        total.duplicates += one.duplicates;
        total.gc_rejected += one.gc_rejected;
        total.gc_exhausted += one.gc_exhausted;
        total.lineage_slips += one.lineage_slips;
        total.lineage_inherited_slips += one.lineage_inherited_slips;
        total
    });
    let microsatellites = prepared.report.map(|report| {
        json!({
            "detected": report.detected,
            "retired": report.retired,
            "loci": input.repeats.len(),
            "absorbed_sites": report.absorbed_sites,
            "planted": prepared.planted.len(),
            "planted_not_detected": prepared
                .undetected
                .iter()
                .map(|tract| planted_json(input.reference, tract))
                .collect::<Vec<_>>(),
            "slippage_lineages_per_locus": if input.repeats.is_empty() { 0 } else { report.lineages / input.repeats.len() as u64 },
            "slippage_steps_drawn": report.drawn_steps,
            "slippage_steps_applied": report.applied_steps,
            "slippage_steps_unapplied": report.unapplied_steps,
            "vcf_records": truth.repeat_records,
        })
    });
    json!({
        "program": "gps",
        "version": crate::VERSION,
        "seed": input.seed.to_hex(),
        "random_algorithm": RANDOM_ALGORITHM,
        "parameters": scenario.effective_json(),
        "counts": {
            "generated": prepared.generation,
            "sites": matrix.sites.len(),
            "snps": kinds(SiteKind::Snp),
            "insertions": kinds(SiteKind::Insertion),
            "deletions": kinds(SiteKind::Deletion),
            "sites_dropped_all_zero": matrix.dropped_all_zero,
            "composite_loci": matrix.loci.len(),
            "composite_loci_with_several_sites": matrix.loci.iter().filter(|l| l.last - l.first > 1).count(),
            "microsatellites": microsatellites,
            "vcf_records": truth.records,
            "vcf_multiallelic_records": truth.multiallelic_records,
            "vcf_fused_records": truth.fused_records,
            "alternate_alleles_per_copy_mean": if copies > 0.0 { total_alternates as f64 / copies } else { 0.0 },
            "read_pairs": read_pairs,
            "read_bases": counts.iter().map(|c| c.reads.bases).sum::<u64>(),
            "sequencing_errors": counts.iter().map(|c| c.reads.errors).sum::<u64>(),
            "pcr_duplicates": pcr.duplicates,
            "pcr": scenario.reads.as_ref().and_then(|r| r.pcr.as_ref()).map(|model| json!({
                "families": pcr.families,
                "duplicates": pcr.duplicates,
                "duplicate_fraction_requested": model.duplicate_fraction,
                "duplicate_fraction_realized": if read_pairs > 0 { pcr.duplicates as f64 / read_pairs as f64 } else { 0.0 },
                "gc_rejected_molecules": pcr.gc_rejected,
                "gc_exhausted_families": pcr.gc_exhausted,
                "clonal_lineage_slips": pcr.lineage_slips,
                "clonal_lineage_inherited_slips": pcr.lineage_inherited_slips,
                "clonal_net_steps_written": counts.iter().map(|c| c.reads.stutter.inherited_applied).sum::<u64>(),
            })),
            "stutter_evaluated": counts.iter().map(|c| c.reads.stutter.evaluated).sum::<u64>(),
            "stutter_events": counts.iter().map(|c| c.reads.stutter.applied).sum::<u64>(),
            "zero_coverage_sequences": zero_coverage,
        },
        "individuals": individuals.iter().zip(counts).map(|((id, population), c)| json!({
            "id": id,
            "population": scenario.populations[*population].id,
            "alternate_alleles_per_copy": c.alternate_sites,
            "read_pairs": c.reads.pairs,
            "sequencing_errors": c.reads.errors,
            "pcr_duplicates": c.reads.pcr.duplicates,
            "stutter_events": c.reads.stutter.applied,
        })).collect::<Vec<_>>(),
    })
}

/// El resultado de un escenario del lote.
pub type BatchResult = (RootSeed, Result<RunSummary, String>);

/// `gps batch`: un escenario por semilla, cada uno en `salida/<semilla>`.
/// Sigue con las demás semillas si una falla y devuelve los fallos.
pub fn batch(
    config: &Path,
    seeds: &[RootSeed],
    output: &Path,
    threads: usize,
) -> Result<Vec<BatchResult>, String> {
    let scenario = Scenario::load(config)?;
    let mut unique = seeds.to_vec();
    unique.sort_by_key(|seed| seed.to_hex());
    unique.dedup();
    if unique.len() != seeds.len() {
        return Err("la lista de semillas tiene semillas repetidas".to_owned());
    }
    fs::create_dir_all(output).map_err(io_error("no se puede crear", output))?;
    Ok(seeds
        .iter()
        .map(|seed| {
            let options = RunOptions {
                output: output.join(seed.to_hex()),
                threads,
                seed: Some(*seed),
            };
            (*seed, run_scenario(&scenario, *seed, &options))
        })
        .collect())
}
