//! Ejecución de un escenario: `gps run` (y cada proceso de trabajo de
//! `gps batch`).
//!
//! 1. Referencia (simulada o leída), con los microsatélites plantados si se
//!    piden → `reference.fa`; detección de microsatélites sobre ella.
//! 2. Matriz: lo suministrado (sitios con frecuencia, genotipos faseados
//!    por individuo y cambios por copia, que fijan sus alelos) y lo
//!    generado, que rellena el resto sin pisarlo; sus loci compuestos. Los
//!    que caben en un microsatélite se absorben y lo que no cabe lo retira.
//!    Abanico de alelos de cada microsatélite (o sus alelos fijados).
//!    Después, las variantes privadas, loci de portadores que no pisan nada
//!    de lo anterior ([`crate::private`]); la F de cada individuo y sus
//!    tramos de homocigosis ([`crate::inbreeding`]); y los estructurales: los
//!    de la lista y los sorteados por copia, y lo que cada uno anula en su
//!    copia ([`crate::structural`]), también en las privadas.
//! 3. **Verdad por loci**: en lotes de loci (de la matriz y microsatélites,
//!    en orden de posición), cada individuo (en paralelo) sortea sus alelos
//!    con su F, iguala dentro de sus tramos de homocigosis la copia 2 a la 1
//!    en lo sorteado, y el escritor del VCF los recibe locus a locus, ya sin
//!    lo que anula un estructural de su copia; los registros estructurales van intercalados
//!    en orden. Los de la matriz salen de un flujo por individuo; los de
//!    cada microsatélite, de un flujo por individuo y locus. En memoria solo
//!    hay un lote de loci × copias.
//! 4. **Haplotipos y lecturas por individuo** (en paralelo): cada individuo
//!    vuelve a sortear sus alelos desde el principio (salen los mismos),
//!    construye sus copias en una pasada ordenada y escribe su FASTA de
//!    haplotipos y sus lecturas, con el tartamudeo sobre los microsatélites
//!    de cada copia y, con PCR, en familias de duplicados con tartamudeo
//!    clonal. En memoria, las copias de los individuos en curso.
//!    Con salto de índice o contaminación ([`crate::exchange`]), las parejas
//!    que salen de un individuo van a un temporal suyo y, al terminar
//!    todos, un paso final las añade a los ficheros de sus receptores.
//! 5. `scenario.json`, y el directorio temporal pasa a ser el de salida: un
//!    escenario a medias nunca queda con el nombre de uno terminado.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use noodles_bgzf as bgzf;
use rayon::prelude::*;
use serde_json::{Value, json};

use crate::chain;
use crate::config::{FrequencyFile, ReadsConfig, Recombination, ReferenceSource, Scenario};
use crate::cross::{self, Carried, Groups, Meiosis, Member, source_at};
use crate::detection::{Tract, detect};
use crate::exchange::{self, Exchange, Outbox, Received, Routed, Sent};
use crate::inbreeding::{self, Runs, individual_inbreeding};
use crate::individual::{
    Edit, GenotypeSampler, PlacedRepeat, apply_edits, inbreeding_threshold, sites_per_copy,
};
use crate::matrix::{self, Draw, GenerateConfig, Matrix, Region, Site, SiteKind};
use crate::microsatellite::{
    Classified, Inherited, Microsatellite, RepeatReport, TractFate, classify, touched_by,
};
use crate::pcr::PcrStats;
use crate::planting::{PlantedTract, plant, undetected};
use crate::private::{self, PrivateReport};
use crate::reads::{
    ChimeraStats, InsertModel, MAX_READ_NAME, MateFiles, PairSampler, ReadStats,
    STUTTER_TABLE_HEADER, StutterTable, Template, expected_insert_mean, pair_count,
    shortest_insert,
};
use crate::reference::{Reference, write_fasta_record};
use crate::rng::{RANDOM_ALGORITHM, RootSeed};
use crate::structural::{
    self, Added, Divergence, DrawReport, Inserted, Plan, Shared, Small, Structural,
};
use crate::stutter::TractSpan;
use crate::supplied::{self, FixedBuilder};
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
    /// Directorio contra el que se resuelven las rutas relativas de la
    /// configuración; por omisión, el de la propia configuración.
    pub config_base: Option<PathBuf>,
    /// Ignora la sección `[reads]`: solo verdad y VCF (y haplotipos, si se
    /// piden).
    pub no_reads: bool,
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
    let mut scenario = match &options.config_base {
        Some(base) => Scenario::load_with_base(config, base)?,
        None => Scenario::load(config)?,
    };
    if options.no_reads {
        scenario.reads = None;
    }
    let seed = options.seed.or(scenario.seed).ok_or_else(|| {
        "falta la semilla: escribe `seed` en la configuración o usa --seed".to_owned()
    })?;
    run_scenario(&scenario, seed, options)
}

/// Sufijo del directorio temporal de `gps run`.
pub const PARTIAL_SUFFIX: &str = ".gps-partial";

/// El directorio temporal de una salida: hermano del final, con un nombre
/// que no puede confundirse con un escenario terminado y **único por
/// ejecución** (`<salida>.<proceso>-<instante>.gps-partial`). Dos `gps run`
/// sobre la misma salida escriben cada uno en el suyo y ninguno toca el del
/// otro (corrección de la revisión de cierre, 13/11/2026: con un nombre fijo,
/// el segundo borraba el temporal del primero y escribía en él, y el primero
/// dejaba como terminado un escenario con ficheros de los dos).
fn partial_dir(output: &Path) -> Result<PathBuf, String> {
    let name = output
        .file_name()
        .ok_or_else(|| format!("la salida {} no tiene nombre", output.display()))?;
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let mut partial = name.to_os_string();
    partial.push(format!(".{}-{nanos}{PARTIAL_SUFFIX}", std::process::id()));
    Ok(output.with_file_name(partial))
}

/// Los directorios antecesores de `output` que no existen, del más hondo al
/// más alto: los que crea `gps run` y borra si falla.
fn missing_parents(output: &Path) -> Vec<PathBuf> {
    output
        .ancestors()
        .skip(1)
        .take_while(|dir| !dir.as_os_str().is_empty() && fs::symlink_metadata(dir).is_err())
        .map(Path::to_path_buf)
        .collect()
}

/// Ejecuta un escenario ya leído con una semilla dada.
///
/// Escribe en un temporal propio y solo al terminar lo renombra a la salida.
/// Si la salida apareció mientras tanto (otro `gps run`, o el usuario), no
/// la toca y falla: un escenario a medias o mezclado nunca queda con el
/// nombre de uno terminado (F1-LOT-01). Entre la comprobación y el renombrado
/// queda una ventana mínima en la que solo un directorio **vacío** podría ser
/// sustituido (en Linux, renombrar sobre uno que no está vacío falla), así
/// que nada se mezcla. Si falla, borra el temporal y los directorios padres
/// que creó, si siguen vacíos.
pub fn run_scenario(
    scenario: &Scenario,
    seed: RootSeed,
    options: &RunOptions,
) -> Result<RunSummary, String> {
    // Sin seguir los enlaces, como la comprobación final: un enlace simbólico
    // colgante también es una salida que existe. Con `exists()`, que los
    // sigue, se simulaba el escenario entero y fallaba al renombrar
    // (hallazgo C-2 de la revisión de la versión 0.5.0; caso límite 135).
    if let Ok(metadata) = fs::symlink_metadata(&options.output) {
        let link = if metadata.file_type().is_symlink() {
            " (es un enlace simbólico, apunte o no a algo que existe)"
        } else {
            ""
        };
        return Err(format!(
            "la salida {} ya existe{link}; no se sobrescribe",
            options.output.display()
        ));
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads.max(1))
        .build()
        .map_err(|e| format!("no se pueden crear los hilos: {e}"))?;
    let partial = partial_dir(&options.output)?;
    let parents = missing_parents(&partial);
    let clean = || {
        let _ = fs::remove_dir_all(&partial);
        for dir in &parents {
            let _ = fs::remove_dir(dir);
        }
    };
    let result = (|| {
        if let Some(parent) = parents.first() {
            fs::create_dir_all(parent).map_err(io_error("no se puede crear", parent))?;
        }
        fs::create_dir(&partial).map_err(io_error("no se puede crear", &partial))?;
        let summary = pool.install(|| produce(scenario, seed, &partial))?;
        let appeared = || fs::symlink_metadata(&options.output).is_ok();
        let refuse = || {
            format!(
                "la salida {} apareció mientras se trabajaba (¿otro gps run con la misma \
                 --output?); no se sobrescribe y este escenario se descarta",
                options.output.display()
            )
        };
        if appeared() {
            return Err(refuse());
        }
        fs::rename(&partial, &options.output).map_err(|e| {
            if appeared() {
                refuse()
            } else {
                format!("no se puede renombrar a {}: {e}", options.output.display())
            }
        })?;
        Ok(summary)
    })();
    if result.is_err() {
        clean();
    }
    result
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

/// La matriz y lo que la acompaña ([`load_matrix`]).
struct LoadedMatrix {
    matrix: Matrix,
    /// Los recuentos de lo generado.
    generation: Value,
    /// Los recuentos de lo suministrado.
    supplied: Value,
    /// El bloque `founders` de `scenario.json`; `Null` sin `[founders]`.
    founders: Value,
    /// Por secuencia, la posición que retiene el escritor de la verdad.
    held: Vec<Option<usize>>,
    /// Los cambios suministrados por copia tal como se escribieron, en orden
    /// (los juzga [`classify`] frente a los tractos, PC-2).
    changes: Vec<Site>,
    /// Los estructurales de los fundadores, cada uno con sus copias
    /// portadoras (V2-CON-04); vacío sin `[founders]`.
    founder_structurals: Vec<Shared>,
    /// Los alelos que hereda cada tracto de los fundadores (V2-SSR-04);
    /// vacío sin `[founders]`.
    inherited: Vec<Inherited>,
}

/// La matriz: lo suministrado de cada forma (que no puede chocar entre sí)
/// y, si se pide, lo generado, que lo evita y rellena el resto (F1-SNV-09);
/// con `[founders]`, en vez de lo generado, los fundadores de msprime, de los
/// que se descarta lo que comparte bases con lo suministrado (V2-MUT-05).
/// Devuelve también los recuentos de lo generado, de lo suministrado y de los
/// fundadores. `dir` es el directorio temporal del escenario, donde trabaja
/// el ayudante de los fundadores y donde deja la genealogía.
fn load_matrix(
    scenario: &Scenario,
    reference: &Reference,
    tracts: &[Tract],
    listed: &[Structural],
    seed: RootSeed,
    dir: &Path,
) -> Result<LoadedMatrix, String> {
    let populations: Vec<String> = scenario.populations.iter().map(|p| p.id.clone()).collect();
    let snvs = &scenario.snvs;
    fn in_file(path: &Path) -> impl Fn(String) -> String + '_ {
        move |e| format!("{}: {e}", path.display())
    }
    let mut parts = Vec::new();
    let mut supplied = serde_json::Map::new();
    // Por secuencia, la posición del último cambio suministrado por copia
    // (formas 2 y 3) que altera la longitud: el escritor de la verdad retiene
    // sus registros hasta pasarlo (F1-SNV-07; acotado a los cambios que
    // alteran la longitud en la versión 2, enmienda del 24/12/2026). La
    // forma 3 viene normalizada, pero los cambios de una copia que comparten
    // bases se reescriben juntos sobre su tramo y pueden dar un cambio sin
    // normalizar (decidido por el responsable el 14/11/2026, caso límite
    // 115). El cálculo, [`supplied::held_positions`], es el mismo que usan
    // las búsquedas adversariales del escritor.
    let mut held: Vec<Option<usize>> = vec![None; reference.sequences.len()];
    let mut changes: Vec<Site> = Vec::new();
    if let Some(file) = &snvs.frequencies {
        let (path, sites) = match file {
            FrequencyFile::Tsv(tsv) => {
                let text =
                    fs::read_to_string(tsv).map_err(io_error("no se puede leer el TSV", tsv))?;
                (tsv, matrix::parse_supplied(&text, reference, &populations))
            }
            FrequencyFile::Vcf(vcf) => {
                let text = supplied::read_text(vcf)?;
                (
                    vcf,
                    supplied::parse_frequency_vcf(&text, reference, &populations),
                )
            }
        };
        let sites = sites.map_err(in_file(path))?;
        supplied.insert("frequency_sites".to_owned(), json!(sites.len()));
        parts.push((
            matrix::build_named(sites, reference, false, &populations).map_err(in_file(path))?,
            format!("«{}»", file_label(path)),
        ));
    }
    if snvs.has_fixed() {
        let individuals: Vec<String> = scenario
            .individuals()
            .into_iter()
            .map(|(id, _)| id)
            .collect();
        let ploidy = usize::from(scenario.ploidy);
        let mut sources = Vec::new();
        if let Some(path) = &snvs.genotypes {
            sources.push(file_label(path));
        }
        // La forma 3 se lee antes, porque sus cambios se reúnen con los de la
        // forma 2 de su secuencia, pero sus errores salen después de los de
        // la forma 2, como cuando se leían en ese orden.
        let changes_read = snvs.changes.as_ref().map(|path| {
            let source = sources.len();
            sources.push(file_label(path));
            supplied::read_text(path).and_then(|text| {
                let mut read =
                    supplied::parse_changes(&text, reference, &individuals, ploidy, source)
                        .map_err(|e| explain_cross_member(scenario, "[snvs] changes", e))
                        .map_err(in_file(path))?;
                read.sort_by_key(|allele| allele.site.seq);
                Ok(read)
            })
        });
        let extra = match &changes_read {
            Some(Ok(read)) => read.as_slice(),
            _ => &[],
        };
        // Los cambios suministrados, para la clasificación de los
        // microsatélites, solo si los hay.
        let keep_changes = scenario.microsatellites.is_some();
        let new_builder = |grouped| {
            FixedBuilder::new(
                reference,
                &individuals,
                ploidy,
                &sources,
                extra,
                grouped,
                keep_changes,
            )
        };
        let mut builder = new_builder(true);
        if let Some(path) = &snvs.genotypes {
            // Secuencia a secuencia (V2-ESC-04); si el VCF no viene agrupado
            // por secuencia, se vuelve a leer reuniéndolo todo al final.
            let report = match supplied::read_genotype_vcf(
                path,
                reference,
                &individuals,
                ploidy,
                0,
                &mut builder,
            )? {
                Some(report) => report,
                None => {
                    builder = new_builder(false);
                    supplied::read_genotype_vcf(
                        path,
                        reference,
                        &individuals,
                        ploidy,
                        0,
                        &mut builder,
                    )?
                    .expect("an ungrouped builder never restarts")
                }
            };
            // Las muestras de más se ignoran, salvo las que se llaman como un
            // individuo de un cruce (V3-NOM-04).
            if let Some((sample, cross)) = report
                .ignored_samples
                .iter()
                .find_map(|sample| cross_of(scenario, sample).map(|cross| (sample, cross)))
            {
                return Err(format!(
                    "{}: la muestra «{sample}» es un individuo del cruce «{cross}», y [snvs] \
                     genotypes no puede traerlo: los individuos de los cruces solo heredan de \
                     sus parentales",
                    path.display()
                ));
            }
            supplied.insert("genotype_records".to_owned(), json!(report.records));
            supplied.insert("genotype_alleles".to_owned(), json!(report.alleles));
            supplied.insert(
                "genotype_samples_ignored".to_owned(),
                json!(report.ignored_samples.len()),
            );
            supplied.insert(
                "genotype_samples_ignored_ids".to_owned(),
                json!(report.ignored_samples),
            );
        }
        if let Some(read) = &changes_read {
            let read = read.as_ref().map_err(Clone::clone)?;
            supplied.insert("changes".to_owned(), json!(read.len()));
        }
        let loaded = builder.finish()?;
        held = loaded.held;
        changes = loaded.changes;
        supplied.insert("fixed_loci".to_owned(), json!(loaded.report.loci));
        supplied.insert(
            "net_null_copies".to_owned(),
            json!(loaded.report.net_null_copies),
        );
        let label = sources
            .iter()
            .map(|source| format!("«{source}»"))
            .collect::<Vec<_>>()
            .join(" o ");
        parts.push((loaded.matrix, label));
    }
    let supplied_matrix = Matrix::merge(parts, reference)?;
    let mut parts = Vec::with_capacity(2);
    let mut generation = Value::Null;
    let mut founders_report = Value::Null;
    let mut founder_structurals = Vec::new();
    let mut inherited = Vec::new();
    if let Some(founders) = &scenario.founders {
        // Con `[founders]`, `[snvs]` solo puede dar el perfil de
        // sustituciones, la forma de los *indels* (y lo suministrado): no se
        // genera nada sin ligamiento. Los tractos que toca lo suministrado
        // siguen las reglas de la versión 1, sin mutaciones de msprime
        // (V2-SSR-04).
        let touched = touched_by(tracts, &supplied_matrix, &changes);
        let loaded = crate::founders::load(
            scenario,
            founders,
            reference,
            &supplied_matrix,
            listed,
            tracts,
            &touched,
            seed,
            dir,
        )?;
        inherited = loaded.inherited;
        for (held, founders_held) in held.iter_mut().zip(loaded.held) {
            *held = (*held).max(founders_held);
        }
        founders_report = loaded.report;
        founder_structurals = loaded.structurals;
        parts.push((loaded.matrix, crate::founders::SOURCE.to_owned()));
    } else if let Some(generated) = &snvs.generated {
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
            // Una población sin espectro solo si no se sortea ningún sitio
            // (lo comprueba la configuración): sin sitios, no se usa.
            spectra: scenario
                .populations
                .iter()
                .filter_map(|p| {
                    assert!(
                        p.spectrum.is_some() || !generated.draws_sites(),
                        "checked by config"
                    );
                    p.spectrum.clone().map(|s| (p.id.clone(), s))
                })
                .collect(),
            tracts: tracts.iter().map(|t| (t.seq, t.start, t.end)).collect(),
            occupied: occupied_spans(&supplied_matrix, tracts, reference),
        };
        let (sites, report) = matrix::generate(&config, reference, seed)?;
        generation = json!({
            "snps": report.snps,
            "indels": report.indels,
            "insertions": report.insertions,
            "deletions": report.deletions,
        });
        parts.push((
            matrix::build(sites, reference, true)?,
            "lo generado".to_owned(),
        ));
    }
    parts.push((supplied_matrix, "lo suministrado".to_owned()));
    let matrix = Matrix::merge(parts, reference)?;
    let supplied = if supplied.is_empty() {
        Value::Null
    } else {
        Value::Object(supplied)
    };
    Ok(LoadedMatrix {
        matrix,
        generation,
        supplied,
        founders: founders_report,
        held,
        changes,
        founder_structurals,
        inherited,
    })
}

/// El nombre de un fichero suministrado para los mensajes: sin directorio.
fn file_label(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |name| name.to_string_lossy().into_owned(),
    )
}

/// Lo que lo generado no puede tocar (F1-SNV-09): los tramos de lo
/// suministrado y, si lo fijado por copia (formas 2 y 3) llega a un
/// microsatélite o a la base de cada lado, el tracto con esas dos bases, para
/// que tome sus alelos solo de las copias (si le cayera además un sitio
/// sorteado, se retiraría). Cada tramo suministrado empieza donde lo empieza
/// la verdad ([`structural::locus_spans`]): un genotipo sin normalizar se
/// escribe alineado a la izquierda, y lo generado que cayera en ese hueco
/// saldría fundido con él en un registro, o pisaría el ya escrito.
///
/// Los tramos no tienen por qué ser disjuntos (el inicio alineado de un
/// locus, o el de la combinación de los cambios de una copia, puede quedar
/// a la izquierda de loci anteriores): un tracto lo alcanza cualquier tramo
/// fijado que acaba después de su inicio y empieza antes de su fin, no solo
/// el primero en orden de fin (verificación de la raíz de la revisión de la
/// versión 0.5.0). Van en orden de fin; se mira el menor inicio de los que
/// acaban después.
fn occupied_spans(
    supplied: &Matrix,
    tracts: &[Tract],
    reference: &Reference,
) -> Vec<(usize, usize, usize)> {
    let spans = structural::locus_spans(supplied, reference);
    let fixed: Vec<(usize, usize, usize)> = spans
        .iter()
        .zip(&supplied.loci)
        .filter(|(_, locus)| matches!(locus.draw, Draw::Fixed(_)))
        .map(|(span, _)| *span)
        .collect();
    // `lowest[i]`: el menor `(secuencia, inicio)` de `fixed[i..]`.
    let mut lowest = vec![(usize::MAX, usize::MAX); fixed.len() + 1];
    for (index, span) in fixed.iter().enumerate().rev() {
        lowest[index] = lowest[index + 1].min((span.0, span.1));
    }
    let mut occupied = spans;
    for tract in tracts {
        let (seq, start, end) = (tract.seq, tract.start - 1, tract.end + 1);
        let first = fixed.partition_point(|span| (span.0, span.2) <= (seq, start));
        if fixed.get(first).is_some_and(|span| span.0 == seq) && lowest[first] < (seq, end) {
            occupied.push((seq, start, end));
        }
    }
    occupied.sort_unstable();
    occupied
}

/// Recuentos de un individuo.
#[derive(Clone, Debug, Default)]
struct IndividualCounts {
    alternate_sites: Vec<u64>,
    reads: ReadStats,
    /// Con salto de índice o contaminación: lo que salió y lo que entró.
    exchange: Option<(Sent, Received)>,
}

/// El directorio, dentro de la salida a medias, de los temporales de las
/// parejas que salen de cada individuo; se borra al terminar.
const EXCHANGE_DIR: &str = ".exchange";

/// Los ficheros R1 y R2 de un individuo.
fn read_files(dir: &Path, id: &str) -> (PathBuf, PathBuf) {
    let reads = dir.join("reads");
    (
        reads.join(format!("{id}_R1.fastq.gz")),
        reads.join(format!("{id}_R2.fastq.gz")),
    )
}

/// Lo que sale de preparar la referencia y los microsatélites.
struct Prepared {
    reference: Reference,
    planted: Vec<PlantedTract>,
    undetected: Vec<PlantedTract>,
    matrix: Matrix,
    generation: Value,
    supplied: Value,
    /// El bloque `founders` de `scenario.json` (V2-SAL-01); `Null` sin
    /// `[founders]`.
    founders: Value,
    /// Por secuencia, el último cambio suministrado por copia que altera la
    /// longitud, de las formas 2 y 3 ([`TruthWriter::hold_unnormalized`]).
    held: Vec<Option<usize>>,
    repeats: Vec<Microsatellite>,
    /// Lo que fue de cada tracto detectado, para la lista de microsatélites
    /// (F1-VER-10).
    fates: Vec<TractFate>,
    report: Option<RepeatReport>,
    structural: Option<(Plan, DrawReport)>,
    /// Lo que colocaron las variantes privadas, si se piden.
    private: Option<PrivateReport>,
    /// La F de cada individuo y sus tramos de homocigosis (vacíos sin
    /// `[roh]`), en el orden de las columnas.
    inbreeding: Vec<f64>,
    runs: Vec<Runs>,
    /// Los individuos de los cruces, en el orden de sus columnas
    /// (V3-NOM-03), y lo realizado en cada cruce; vacíos sin `[[crosses]]`.
    members: Vec<Member>,
    cross_reports: Vec<cross::Report>,
}

/// Por encima de esta longitud total de la referencia (10 Mb), `gps run`
/// avisa y simula igual (decisión del responsable, 13/11/2026; F1-REF-01).
const WARN_REFERENCE_LENGTH: u64 = 10_000_000;
/// Por encima de estos individuos, sumadas las poblaciones, `gps run` avisa
/// y simula igual (decisión del responsable, 13/11/2026; F1-IND-01).
const WARN_INDIVIDUALS: usize = 1_000;
/// Por encima de estas bases de lectura estimadas (cobertura × longitud de la
/// referencia × individuos: diez veces R1), `gps run` avisa y simula igual
/// (decisión del responsable, 14/11/2026; F1-LEC-01).
const WARN_READ_BASES: f64 = 3e10;

/// El aviso por volumen de lecturas, si las bases de lectura estimadas pasan
/// de [`WARN_READ_BASES`]: una errata en la cobertura multiplica el tiempo,
/// el disco y, con salto de índice o contaminación, la memoria. Sin lecturas
/// (`coverage` es `None`), ninguno. No cambia ningún byte de la salida.
fn read_volume_warning(
    coverage: Option<f64>,
    reference_length: u64,
    individuals: usize,
) -> Option<String> {
    let estimate = coverage? * reference_length as f64 * individuals as f64;
    (estimate > WARN_READ_BASES).then(|| {
        format!(
            "las lecturas sumarán unas {estimate:.0} bases (cobertura × longitud de la \
             referencia × individuos), más que el umbral de {WARN_READ_BASES:.0} (diez \
             veces R1); se simula igual, pero el tiempo y el disco crecen en proporción \
             (en el umbral, unos 22 GB de lecturas con las calidades por omisión) y, con \
             salto de índice o contaminación, también la memoria (24 bytes por pareja \
             que sale)"
        )
    })
}

/// Los avisos de tamaño grande: el tiempo y el disco crecen en proporción a
/// la longitud y a los individuos. Las cifras son las medidas el 13/11/2026
/// con 8 hilos y lecturas a 30×. No cambian ningún byte de la salida.
fn size_warnings(reference_length: u64, individuals: usize) -> Vec<String> {
    let mut warnings = Vec::new();
    if reference_length > WARN_REFERENCE_LENGTH {
        warnings.push(format!(
            "la referencia suma {reference_length} bases, más que el umbral de \
             {WARN_REFERENCE_LENGTH} (10 Mb); se simula igual, pero el tiempo y el disco \
             crecen en proporción a la longitud (con 8 hilos, lecturas a 30× y 100 \
             individuos: 1 Mb, 24 s y 2,2 GB; 10 Mb, 3 min 54 s y 22 GB; la memoria \
             apenas crece)"
        ));
    }
    if individuals > WARN_INDIVIDUALS {
        warnings.push(format!(
            "el escenario tiene {individuals} individuos, más que el umbral de \
             {WARN_INDIVIDUALS}; se simula igual, pero el tiempo y el disco crecen en \
             proporción a los individuos (con 8 hilos, lecturas a 30× y 1 Mb: 100, 24 s \
             y 2,2 GB; 1000, 3 min 55 s y 22 GB; 10 000, unos 70 min y 220 GB; la \
             memoria apenas crece)"
        ));
    }
    warnings
}

/// Umbral del aviso del inserto: la media esperada se aleja de `insert_mean`
/// más de esta fracción de `insert_mean` (PE-4 (a) del planteamiento de las
/// peticiones del estudio de evaluación, decidido por el responsable el
/// 04/12/2026; F1-LEC-01).
const WARN_INSERT_DEVIATION: f64 = 0.01;

/// El aviso del inserto, si la **media esperada** (la de la tabla del
/// muestreador sobre las secuencias de la referencia,
/// [`expected_insert_mean`]) se aleja de la pedida más de `threshold` veces
/// la pedida. Compara con la media esperada, no con los límites: avisa de
/// una media pedida fuera de `[insert_min, insert_max]` o tan cerca de un
/// borde que el recorte la mueve, y del acortamiento en secuencias de pocos
/// cientos de bases. Sin lecturas (`insert` es `None`: sin `[reads]` o con
/// `--no-reads`), o si ninguna longitud con peso representable cabe en
/// ninguna secuencia, ninguno; con `[reads]` se calcula igual aunque la
/// cobertura sea 0. Se calcula sobre la referencia, no sobre cada copia, y
/// el mensaje lo dice. No cambia ningún byte de la salida.
fn insert_warning(
    insert: Option<InsertModel>,
    sequence_lengths: &[usize],
    threshold: f64,
) -> Option<String> {
    let insert = insert?;
    let expected = expected_insert_mean(insert, sequence_lengths)?;
    ((expected - insert.mean).abs() > threshold * insert.mean.abs()).then(|| {
        format!(
            "la media esperada del inserto es {expected:.1} pb (calculada sobre las \
             secuencias de la referencia, no sobre cada copia) y la pedida, {} \
             (insert_mean): se aleja de ella más de un {} %, porque el inserto es un normal \
             redondeado y truncado a [{}, {}] (insert_min, insert_max) y cada longitud pesa \
             además por las posiciones donde cabe en las secuencias de la referencia; se \
             simula igual",
            insert.mean,
            threshold * 100.0,
            insert.min,
            insert.max,
        )
    })
}

/// **El aviso de cero parejas** (*decidido por el responsable el
/// 21/12/2026*, PC-4; F1-LEC-01): con lecturas y cobertura mayor que 0, si
/// ninguna longitud del inserto con peso cabe en ninguna secuencia de la
/// referencia (la más corta con peso, [`shortest_insert`], mide más que la
/// más larga), no sale ninguna pareja salvo de copias que los *indels* o
/// los estructurales alarguen en una secuencia que alcance `insert_min`
/// (el número de parejas solo cuenta esas, F1-LEC-01). Es justo el caso en que
/// [`expected_insert_mean`] no tiene media y el aviso del inserto calla.
/// Sin lecturas o con cobertura 0, ninguno. No cambia ningún byte de la
/// salida.
fn zero_pairs_warning(
    insert: Option<InsertModel>,
    coverage: Option<f64>,
    sequence_lengths: &[usize],
) -> Option<String> {
    let insert = insert?;
    if coverage? <= 0.0 || expected_insert_mean(insert, sequence_lengths).is_some() {
        return None;
    }
    Some(format!(
        "ninguna longitud del inserto cabe en ninguna secuencia de la referencia: la más \
         corta con peso mide {} pb (insert_mean {}, insert_sd {}, truncado a [{}, {}]) y la \
         secuencia más larga, {} pb; no saldrá ninguna pareja, salvo de las copias que los \
         indels o los estructurales alarguen hasta esa longitud en una secuencia de {} pb o \
         más; se simula igual",
        shortest_insert(insert),
        insert.mean,
        insert.sd,
        insert.min,
        insert.max,
        sequence_lengths.iter().max().copied().unwrap_or(0),
        insert.min,
    ))
}

/// Referencia, plantado, detección, matriz y clasificación; después, las
/// variantes privadas, que no pisan nada de lo anterior y entran en la
/// matriz antes de los estructurales para que estos las vean; la F de cada
/// individuo y sus tramos de homocigosis.
///
/// `dir` es el directorio temporal del escenario: con `[founders]`, el
/// ayudante trabaja en él y deja allí la genealogía.
fn prepare(scenario: &Scenario, seed: RootSeed, dir: &Path) -> Result<Prepared, String> {
    let mut reference = load_reference(scenario, seed)?;
    // El mapa de cada cruce, en cuanto se conocen las secuencias: con un
    // FASTA, este es el primer momento; con la referencia simulada ya se
    // comprobó al leer la configuración (V3-MEI-05, como V2-REC-02). Antes
    // de la matriz y de los fundadores, para no lanzar msprime en vano.
    for cross in &scenario.crosses {
        if let Recombination::Map(map) = &cross.recombination {
            map.check_reference(
                reference
                    .sequences
                    .iter()
                    .map(|sequence| (sequence.id.as_str(), sequence.bases.len() as u64)),
            )?;
            crate::founders::warn_filled(map);
        }
    }
    let length = reference
        .sequences
        .iter()
        .map(|sequence| sequence.bases.len() as u64)
        .sum();
    // Los avisos cuentan también a los individuos de los cruces (V3-ESC-01).
    let individuals = scenario.individuals().len()
        + scenario
            .crosses
            .iter()
            .map(|cross| cross.individuals.len())
            .sum::<usize>();
    let coverage = scenario.reads.as_ref().map(|reads| reads.coverage);
    // El plantado escribe sobre bases de la referencia sin cambiar su
    // longitud: estas son las de la referencia final.
    let sequence_lengths: Vec<usize> = reference
        .sequences
        .iter()
        .map(|sequence| sequence.bases.len())
        .collect();
    for warning in size_warnings(length, individuals)
        .into_iter()
        .chain(read_volume_warning(coverage, length, individuals))
        .chain(insert_warning(
            scenario.reads.as_ref().map(|reads| reads.profile.insert),
            &sequence_lengths,
            WARN_INSERT_DEVIATION,
        ))
        .chain(zero_pairs_warning(
            scenario.reads.as_ref().map(|reads| reads.profile.insert),
            coverage,
            &sequence_lengths,
        ))
    {
        // Sin pánico si `stderr` está cerrado: el aviso no cambia nada y el
        // escenario sigue (hallazgo C-1 de la revisión de la versión 0.5.0;
        // con `eprintln!`, el pánico dejaba además el temporal).
        let _ = writeln!(std::io::stderr(), "gps: aviso: {warning}");
    }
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
    // La lista de estructurales por copia de `[structural]`. Con
    // `[founders]` se lee antes de los fundadores, porque manda sobre sus
    // estructurales (V2-CON-07); sin ellos, donde siempre, después de la
    // matriz, para que los errores salgan en el mismo orden que antes.
    let read_listed = || -> Result<Vec<Structural>, String> {
        let Some(path) = scenario.structural.as_ref().and_then(|c| c.list.as_ref()) else {
            return Ok(Vec::new());
        };
        let individuals: Vec<String> = scenario
            .individuals()
            .into_iter()
            .map(|(id, _)| id)
            .collect();
        let text = supplied::read_text(path)?;
        structural::parse_list(
            &text,
            &reference,
            &individuals,
            usize::from(scenario.ploidy),
            seed,
        )
        .map_err(|e| explain_cross_member(scenario, "[structural] list", e))
        .map_err(|e| format!("{}: {e}", path.display()))
    };
    let mut listed = match scenario.founders {
        Some(_) => Some(read_listed()?),
        None => None,
    };
    let LoadedMatrix {
        matrix,
        generation,
        supplied,
        founders,
        held,
        changes: supplied_changes,
        founder_structurals,
        inherited,
    } = load_matrix(
        scenario,
        &reference,
        &tracts,
        listed.as_deref().unwrap_or(&[]),
        seed,
        dir,
    )?;
    let (matrix, repeats, fates, report) = match microsatellites {
        None => (matrix, Vec::new(), Vec::new(), None),
        Some(config) => {
            let copies = scenario.individuals().len() as u64 * u64::from(scenario.ploidy);
            let Classified {
                matrix,
                repeats,
                fates,
                report,
            } = classify(
                tracts,
                matrix,
                &supplied_changes,
                &reference,
                seed,
                config.slippage,
                config.criteria.max_units,
                copies,
                scenario.populations.len(),
                &inherited,
            )?;
            (matrix, repeats, fates, Some(report))
        }
    };
    let individuals = scenario.individuals();
    let ploidy = usize::from(scenario.ploidy);
    let (matrix, private) = match &scenario.private {
        None => (matrix, None),
        Some(config) => {
            let (owned, report) = private::generate(
                config,
                &reference,
                &matrix,
                &repeats,
                &individuals,
                ploidy,
                seed,
            )?;
            let matrix = Matrix::merge(
                vec![
                    (matrix, "la matriz".to_owned()),
                    (owned, "las variantes privadas".to_owned()),
                ],
                &reference,
            )?;
            (matrix, Some(report))
        }
    };
    let inbreeding: Vec<f64> = individuals
        .iter()
        .map(|(id, population)| individual_inbreeding(seed, id, &scenario.populations[*population]))
        .collect();
    let runs = match &scenario.roh {
        None => Vec::new(),
        Some(config) => {
            // La lista explícita (F1-IND-07) se suma a lo sorteado de cada
            // individuo y se funde con ello; leerla no gasta azar.
            let mut listed = match &config.list {
                None => vec![Vec::new(); individuals.len()],
                Some(path) => {
                    let ids: Vec<String> = individuals.iter().map(|(id, _)| id.clone()).collect();
                    let text = supplied::read_text(path)?;
                    inbreeding::parse_list(&text, &reference, &ids)
                        .map_err(|e| explain_cross_member(scenario, "[roh] list", e))
                        .map_err(|e| format!("{}: {e}", path.display()))?
                }
            };
            individuals
                .iter()
                .zip(&mut listed)
                .map(|((id, _), listed)| {
                    let runs = match &config.draw {
                        None => Runs::default(),
                        Some(draw) => Runs::draw(draw, &reference, seed, id)?,
                    };
                    Ok(runs.with_listed(std::mem::take(listed)))
                })
                .collect::<Result<_, String>>()?
        }
    };
    // Los estructurales: los de cada copia de `[structural]` (la lista y lo
    // sorteado, que no toca a los heredados de su copia) y los heredados de
    // los fundadores (V2-CON-04), en un solo plan. Con fundadores que pueden
    // tenerlos, hay plan aunque no salga ninguno, para que `scenario.json`
    // tenga siempre la misma forma.
    let founders_structural = scenario
        .founders
        .as_ref()
        .is_some_and(|founders| founders.structural_rate > 0.0);
    let mut structural = if scenario.structural.is_none() && !founders_structural {
        None
    } else {
        let (svs, mut report) = match &scenario.structural {
            None => (Vec::new(), DrawReport::default()),
            Some(config) => {
                let individuals: Vec<String> = scenario
                    .individuals()
                    .into_iter()
                    .map(|(id, _)| id)
                    .collect();
                let listed = match listed.take() {
                    Some(listed) => listed,
                    None => read_listed()?,
                };
                structural::draw_around(
                    config,
                    listed,
                    &founder_structurals,
                    &reference,
                    seed,
                    &individuals,
                    usize::from(scenario.ploidy),
                )?
            }
        };
        // Por clase, los heredados cuentan con los de cada copia, y aparte
        // en `founders` (V2-SAL-01).
        if founders_structural {
            report.add_inherited(&founder_structurals);
        }
        // Cada heredado va una vez con todas sus copias (entrega 24).
        let mut svs: Vec<Shared> = svs.into_iter().map(Shared::single).collect();
        if !founder_structurals.is_empty() {
            svs.extend(founder_structurals);
            svs.sort_by_key(|shared| {
                let s = shared.structural();
                (s.seq, s.anchor, s.class, s.copy, s.length)
            });
        }
        let plan = Plan::shared(svs, &matrix, &repeats, &reference);
        let plan = match &scenario.structural {
            Some(config) => plan.with_divergence(config, &reference),
            None => plan,
        };
        Some((plan, report))
    };
    let mut members = Vec::new();
    let mut cross_reports = Vec::new();
    if !scenario.crosses.is_empty() {
        let crossed = build_crosses(&TruthInput {
            scenario,
            seed,
            matrix: &matrix,
            repeats: &repeats,
            reference: &reference,
            structural: structural.as_ref().map(|(plan, _)| plan),
            held: &held,
            inbreeding: &inbreeding,
            runs: &runs,
            members: &[],
            parents: BTreeMap::new(),
            inherited: BTreeMap::new(),
        })?;
        if let Some((plan, _)) = &mut structural {
            // Las copias de los cruces van detrás de las de `[[populations]]`.
            let first = (individuals.len() * ploidy) as u32;
            plan.inherit(first, (first..).zip(crossed.structurals));
        }
        members = crossed.members;
        cross_reports = crossed.reports;
    }
    Ok(Prepared {
        reference,
        planted,
        undetected,
        matrix,
        generation,
        supplied,
        founders,
        held,
        repeats,
        fates,
        report,
        structural,
        private,
        inbreeding,
        runs,
        members,
        cross_reports,
    })
}

/// Los individuos de todos los cruces ([`build_crosses`]).
struct Crossed {
    members: Vec<Member>,
    /// Lo realizado en cada cruce.
    reports: Vec<cross::Report>,
    /// Por copia de los cruces, en orden, los índices en el plan de los
    /// estructurales que hereda; vacías sin estructurales.
    structurals: Vec<Vec<u32>>,
}

/// **Los individuos de los cruces** (V3-MEI-01 a V3-MEI-06, V3-HER-01 a
/// V3-HER-03): sus tramos, con los grupos de herencia de todos los loci y
/// microsatélites del escenario y de los estructurales de cada pareja de
/// copias, y los estructurales que hereda cada copia. `input` es el
/// escenario sin los cruces.
fn build_crosses(input: &TruthInput<'_>) -> Result<Crossed, String> {
    let scenario = input.scenario;
    let reference = input.reference;
    let mut spans = structural::locus_spans(input.matrix, reference);
    spans.extend(input.repeats.iter().map(|repeat| {
        let tract = &repeat.tract;
        (tract.seq, repeat.record_start(), tract.end)
    }));
    let groups = Groups::from_spans(&spans, reference.sequences.len());
    let sequences: Vec<(String, usize)> = reference
        .sequences
        .iter()
        .map(|sequence| (sequence.id.clone(), sequence.bases.len()))
        .collect();
    let ploidy = usize::from(scenario.ploidy);
    let mut by_source: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    let mut footprints = Vec::new();
    if let Some(plan) = input.structural {
        let parents = parent_columns(scenario);
        for copy in parents
            .iter()
            .flat_map(|column| column * ploidy..(column + 1) * ploidy)
        {
            let indices: Vec<u32> = plan.indices_of_copy(copy as u32).collect();
            if !indices.is_empty() {
                by_source.insert(copy as u32, indices);
            }
        }
        // Lo que inserta cada duplicación de los parentales, solo para saber
        // cuáles son la misma.
        let added = duplications(input, plan, |index| {
            parents
                .binary_search(&(plan.svs()[index].copy as usize / ploidy))
                .is_ok()
        })?
        .into_iter()
        .map(|(index, duplication)| (index, duplication.added.bases))
        .collect();
        footprints = plan.footprints(&added);
    }
    let carried = Carried::new(&footprints, by_source);
    let meiosis = Meiosis {
        seed: input.seed,
        sequences: &sequences,
        groups: &groups,
        carried: &carried,
        ploidy,
    };
    let individuals = scenario.individuals();
    let column = |id: &str| {
        individuals
            .iter()
            .position(|(other, _)| other == id)
            .expect("checked when validating")
    };
    let mut members = Vec::new();
    let mut reports = Vec::with_capacity(scenario.crosses.len());
    for (index, cross) in scenario.crosses.iter().enumerate() {
        let parents = [column(&cross.parents[0]), column(&cross.parents[1])];
        let (built, report) = meiosis.cross(index, cross, parents)?;
        members.extend(built);
        reports.push(report);
    }
    let structurals = members
        .iter()
        .flat_map(|member| &member.copies)
        .map(|copy| carried.of_copy(copy))
        .collect();
    Ok(Crossed {
        members,
        reports,
        structurals,
    })
}

/// El cruce del individuo `id`, si es de uno.
fn cross_of<'a>(scenario: &'a Scenario, id: &str) -> Option<&'a str> {
    scenario
        .crosses
        .iter()
        .find(|cross| cross.individuals.iter().any(|other| other == id))
        .map(|cross| cross.id.as_str())
}

/// Si `error` dice que un individuo no está en la configuración y ese
/// individuo es de un cruce, lo explica: una lista por individuo (`list`)
/// no puede nombrar a los de los cruces, que solo heredan (V3-NOM-04).
fn explain_cross_member(scenario: &Scenario, list: &str, error: String) -> String {
    for cross in &scenario.crosses {
        for id in &cross.individuals {
            if error.contains(&format!("el individuo «{id}» no está en la configuración")) {
                return format!(
                    "{error}: «{id}» es un individuo del cruce «{}», y {list} no puede \
                     nombrarlo: los individuos de los cruces solo heredan de sus parentales",
                    cross.id
                );
            }
        }
    }
    error
}

/// De dónde salen los alelos de un individuo: de su población, sorteados
/// con el índice de la población, o de un cruce, con el índice del
/// individuo entre los de los cruces ([`Prepared::members`]).
#[derive(Clone, Copy, Debug)]
enum Origin {
    Population(usize),
    Cross(usize),
}

/// Todos los individuos en el orden de las columnas del VCF: los de
/// `[[populations]]` y detrás los de los cruces (V3-NOM-03).
fn all_individuals(scenario: &Scenario, members: &[Member]) -> Vec<(String, Origin)> {
    scenario
        .individuals()
        .into_iter()
        .map(|(id, population)| (id, Origin::Population(population)))
        .chain(
            members
                .iter()
                .enumerate()
                .map(|(index, member)| (member.id.clone(), Origin::Cross(index))),
        )
        .collect()
}

fn produce(scenario: &Scenario, seed: RootSeed, dir: &Path) -> Result<RunSummary, String> {
    let prepared = prepare(scenario, seed, dir)?;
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
    if scenario
        .microsatellites
        .as_ref()
        .is_some_and(|config| config.write_tracts)
    {
        write_tract_list(dir, reference, &prepared.fates)?;
    }

    let individuals = all_individuals(scenario, &prepared.members);
    let ploidy = usize::from(scenario.ploidy);
    let samples: Vec<String> = individuals.iter().map(|(id, _)| id.clone()).collect();
    let mut truth_input = TruthInput {
        scenario,
        seed,
        matrix: &prepared.matrix,
        repeats: &prepared.repeats,
        reference,
        structural: prepared.structural.as_ref().map(|(plan, _)| plan),
        held: &prepared.held,
        inbreeding: &prepared.inbreeding,
        runs: &prepared.runs,
        members: &prepared.members,
        parents: BTreeMap::new(),
        inherited: BTreeMap::new(),
    };
    if !prepared.members.is_empty() {
        write_ancestry(dir, scenario, reference, &prepared.members)?;
    }

    let (truth, alternate_sites, structural_counts) = write_truth(&truth_input, &samples, dir)?;
    let mut counts: Vec<IndividualCounts> = alternate_sites
        .chunks(ploidy)
        .map(|chunk| IndividualCounts {
            alternate_sites: chunk.to_vec(),
            ..IndividualCounts::default()
        })
        .collect();

    let mut zero_coverage = Vec::new();
    if scenario.reads.is_some() || scenario.haplotypes || scenario.chain {
        truth_input.parents = parent_alleles(&truth_input);
        if let Some(plan) = truth_input.structural {
            truth_input.inherited =
                duplications(&truth_input, plan, |index| plan.is_inherited(index))?
                    .into_iter()
                    .collect();
        }
        let truth_input = &truth_input;
        if scenario.reads.is_some() {
            fs::create_dir(dir.join("reads")).map_err(io_error("no se puede crear", dir))?;
        }
        if scenario.haplotypes || scenario.chain {
            fs::create_dir(dir.join("haplotypes")).map_err(io_error("no se puede crear", dir))?;
        }
        let designated = scenario.designated_donors();
        // Con `[[crosses]]` no hay salto de índice ni contaminación
        // (V3-CRU-05): son solo los individuos de `[[populations]]`.
        let exchange = scenario.reads.as_ref().and_then(|reads| {
            Exchange::new(
                seed,
                reads.index_hopping_rate,
                reads.contamination,
                &designated,
                &scenario.individuals(),
            )
        });
        let exchange_dir = dir.join(EXCHANGE_DIR);
        if exchange.is_some() {
            fs::create_dir(&exchange_dir).map_err(io_error("no se puede crear", &exchange_dir))?;
        }
        let outputs: Vec<(ReadStats, Option<(Outbox, Sent)>)> = individuals
            .par_iter()
            .enumerate()
            .map(|(column, (id, origin))| {
                individual_outputs(truth_input, dir, id, column, *origin, exchange.as_ref())
            })
            .collect::<Result<_, _>>()?;
        if scenario.reads.is_some() {
            zero_coverage = zero_coverage_sequences(reference, ploidy, &outputs);
        }
        let mut outboxes = Vec::new();
        for (count, (stats, sent)) in counts.iter_mut().zip(outputs) {
            count.reads = stats;
            if let Some((outbox, sent)) = sent {
                outboxes.push(outbox);
                count.exchange = Some((sent, Received::default()));
            }
        }
        if exchange.is_some() {
            let files: Vec<(PathBuf, PathBuf)> = individuals
                .iter()
                .map(|(id, _)| read_files(dir, id))
                .collect();
            let received = exchange::compose(&outboxes, &files, FASTQ_COMPRESSION)?;
            for (count, received) in counts.iter_mut().zip(received) {
                if let Some((_, slot)) = &mut count.exchange {
                    *slot = received;
                }
            }
            fs::remove_dir_all(&exchange_dir)
                .map_err(io_error("no se puede borrar", &exchange_dir))?;
        }
    }

    let read_pairs: u64 = counts.iter().map(|c| c.reads.pairs).sum();
    let records = truth.records;
    let document = scenario_document(
        &truth_input,
        &prepared,
        truth,
        structural_counts,
        &individuals,
        &counts,
        &zero_coverage,
    );
    let path = dir.join("scenario.json");
    let mut text = serde_json::to_string_pretty(&document).expect("JSON");
    text.push('\n');
    fs::write(&path, text).map_err(io_error("no se puede escribir", &path))?;
    Ok(RunSummary {
        records,
        read_pairs,
    })
}

/// La cabecera de `ancestry.tsv` (V3-VER-03).
const ANCESTRY_HEADER: &str = "individual\tcopy\tsequence\tstart\tend\tparent\tparent_copy\n";

/// **La procedencia** (V3-VER-03): `ancestry.tsv`, una fila por tramo de
/// cada copia de cada individuo de un cruce, por individuo (en el orden de
/// sus columnas), copia, secuencia (en el de la referencia) e inicio, con
/// sus bases en la referencia en base 1 y cerradas y la copia del parental
/// del cruce de la que viene. Dos tramos seguidos nunca tienen el mismo
/// origen ([`cross::gamete`] los funde).
fn write_ancestry(
    dir: &Path,
    scenario: &Scenario,
    reference: &Reference,
    members: &[Member],
) -> Result<(), String> {
    let path = dir.join("ancestry.tsv");
    let mut out =
        BufWriter::new(File::create(&path).map_err(io_error("no se puede crear", &path))?);
    let individuals = scenario.individuals();
    let ploidy = usize::from(scenario.ploidy);
    let mut text = String::from(ANCESTRY_HEADER);
    for member in members {
        // Con purificación, los descendientes vienen de `<id>_A` o `<id>_B`
        // (los dos primeros individuos del cruce), siempre de su copia 1
        // (cuestión 7); los demás, de una copia de un individuo de
        // `[[populations]]`.
        let purified = &scenario.crosses[member.cross].individuals;
        let copies = member.ancestry.as_ref().unwrap_or(&member.copies);
        for (copy, segments) in copies.iter().enumerate() {
            for (sequence, segments) in reference.sequences.iter().zip(segments) {
                for segment in segments {
                    let source = segment.source as usize;
                    let (parent, parent_copy) = if member.ancestry.is_some() {
                        (&purified[source], 1)
                    } else {
                        (&individuals[source / ploidy].0, source % ploidy + 1)
                    };
                    text.push_str(&format!(
                        "{}\t{}\t{}\t{}\t{}\t{parent}\t{parent_copy}\n",
                        member.id,
                        copy + 1,
                        sequence.id,
                        segment.start + 1,
                        segment.end,
                    ));
                }
            }
        }
        out.write_all(text.as_bytes())
            .map_err(io_error("no se puede escribir", &path))?;
        text.clear();
    }
    out.flush().map_err(io_error("no se puede escribir", &path))
}

/// La cabecera de la lista de microsatélites (F1-VER-10).
const TRACT_LIST_HEADER: &str =
    "sequence\tanchor\tstart\tend\tmotif\treference_units\tfate\tabsorbed_sites\n";

/// **La lista de microsatélites** (F1-VER-10): `microsatellites.tsv`, una
/// fila por tracto detectado, en el orden de la detección, con sus
/// coordenadas en la referencia en base 1 y cerradas, su motivo, sus
/// unidades escritas como `RUC`, su destino y los sitios que absorbió.
fn write_tract_list(dir: &Path, reference: &Reference, fates: &[TractFate]) -> Result<(), String> {
    let path = dir.join("microsatellites.tsv");
    let mut out =
        BufWriter::new(File::create(&path).map_err(io_error("no se puede crear", &path))?);
    let mut text = String::from(TRACT_LIST_HEADER);
    for fate in fates {
        let tract = &fate.tract;
        // El ancla es la base anterior al tracto: su posición en base 1 es
        // la del inicio del tracto en base 0.
        text.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            reference.sequences[tract.seq].id,
            tract.start,
            tract.start + 1,
            tract.end,
            String::from_utf8_lossy(&tract.motif),
            // El formato de `RUC` (`vcf::repeat_info`): la representación
            // decimal más corta del cociente en doble precisión.
            tract.len() as f64 / tract.motif.len() as f64,
            if fate.retired { "retired" } else { "locus" },
            fate.absorbed_sites,
        ));
    }
    out.write_all(text.as_bytes())
        .and_then(|()| out.flush())
        .map_err(io_error("no se puede escribir", &path))
}

/// **Las secuencias de cobertura cero** (caso límite 40): aquellas de las
/// que no salió ninguna pareja sorteada en ningún individuo, ni como primer
/// trozo ni como segundo trozo de una quimera (desde la versión 0.5.1,
/// decisión del responsable del 15/11/2026; caso límite 132). Se decide por
/// lo realizado y no por la longitud de la referencia, porque las lecturas
/// se sortean sobre cada haplotipo, que los *indels* y los estructurales
/// alargan o acortan: una copia puede alcanzar el inserto mínimo aunque la
/// referencia no llegue, y al revés. Las plantillas de un individuo van por
/// copia y, dentro, por secuencia (como en [`individual_outputs`]).
fn zero_coverage_sequences<T>(
    reference: &Reference,
    ploidy: usize,
    outputs: &[(ReadStats, T)],
) -> Vec<String> {
    let sequences = reference.sequences.len();
    let mut read = vec![false; sequences];
    for (stats, _) in outputs {
        debug_assert!(
            stats.pairs_by_template.is_empty()
                || stats.pairs_by_template.len() == ploidy * sequences
        );
        for (template, pairs) in stats.pairs_by_template.iter().enumerate() {
            read[template % sequences] |= *pairs > 0;
        }
    }
    reference
        .sequences
        .iter()
        .zip(read)
        .filter(|(_, read)| !read)
        .map(|(sequence, _)| sequence.id.clone())
        .collect()
}

/// Lo que comparten la verdad y las salidas por individuo.
struct TruthInput<'a> {
    scenario: &'a Scenario,
    seed: RootSeed,
    matrix: &'a Matrix,
    repeats: &'a [Microsatellite],
    reference: &'a Reference,
    structural: Option<&'a Plan>,
    /// Por secuencia, el último cambio suministrado por copia, de las formas 2
    /// y 3 ([`TruthWriter::hold_unnormalized`]).
    held: &'a [Option<usize>],
    /// La F de cada individuo (F1-IND-06).
    inbreeding: &'a [f64],
    /// Los tramos de homocigosis de cada individuo; vacío sin `[roh]`.
    runs: &'a [Runs],
    /// Los individuos de los cruces, detrás de los de `[[populations]]`.
    members: &'a [Member],
    /// Los alelos de cada parental de un cruce, por su columna, ya sin lo que
    /// anulan sus estructurales, para las salidas por individuo
    /// ([`parent_alleles`]); vacío sin cruces o mientras se escribe la verdad.
    parents: BTreeMap<usize, Alleles>,
    /// Lo que inserta cada duplicación que ha heredado algún individuo de un
    /// cruce, por su índice en el plan: lo de su copia parental, calculado
    /// una vez para todos los que la llevan (V3-HER-05). Vacío como
    /// `parents`.
    inherited: BTreeMap<usize, Duplication<'a>>,
}

impl TruthInput<'_> {
    /// Los tramos de homocigosis del individuo de la columna `column`.
    fn runs_of(&self, column: usize) -> Option<&Runs> {
        self.runs.get(column)
    }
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
    column: usize,
    population: usize,
    threshold: Option<f64>,
    matrix: GenotypeSampler,
    matrix_alleles: Vec<u8>,
    repeat_alleles: Vec<u8>,
}

/// Escribe `truth.vcf.gz` y su índice; devuelve los recuentos, los alelos
/// alternativos de cada copia (individuo a individuo, copia a copia),
/// cuántos alelos de variantes pequeñas anularon los estructurales y los
/// recuentos de la divergencia.
fn write_truth(
    input: &TruthInput<'_>,
    samples: &[String],
    dir: &Path,
) -> Result<(TruthStats, Vec<u64>, StructuralCounts), String> {
    let scenario = input.scenario;
    let ploidy = usize::from(scenario.ploidy);
    let path = dir.join("truth.vcf.gz");
    let writer = bgzf_writer(&path, VCF_COMPRESSION)?;
    let (sv_records, mut counts) = match input.structural {
        Some(plan) => {
            let (inserted, counts) = added_sequences(input, plan)?;
            (plan.records(input.reference, &inserted), counts)
        }
        None => (Vec::new(), StructuralCounts::default()),
    };
    let mut truth = TruthWriter::with_structural(
        writer,
        input.matrix,
        input.repeats,
        input.reference,
        samples,
        scenario.ploidy,
        input.structural,
        sv_records,
    )
    .map_err(io_error("no se puede escribir", &path))?;
    truth.hold_unnormalized(input.held);
    if !scenario.crosses.is_empty() {
        truth.watch_heterozygosity(parent_columns(scenario));
    }
    let individuals = scenario.individuals();
    let mut samplers: Vec<TruthSampler<'_>> = individuals
        .iter()
        .enumerate()
        .map(|(column, (id, population))| {
            let inbreeding = input.inbreeding[column];
            TruthSampler {
                id,
                column,
                population: *population,
                threshold: inbreeding_threshold(inbreeding, scenario.ploidy),
                matrix: GenotypeSampler::new(
                    input.seed,
                    id,
                    column,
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
    let mut first_locus = 0;
    for batch in order.chunks(LOCI_PER_BATCH) {
        let matrix_count = batch
            .iter()
            .filter(|item| matches!(item, Item::Locus(_)))
            .count();
        samplers.par_iter_mut().for_each(|state| {
            let runs = input.runs_of(state.column);
            state.matrix_alleles.clear();
            state
                .matrix
                .sample_next(input.matrix, matrix_count, &mut state.matrix_alleles);
            if let Some(runs) = runs {
                runs.copy_matrix(input.matrix, first_locus, &mut state.matrix_alleles);
            }
            state.repeat_alleles.clear();
            for item in batch {
                if let Item::Repeat(index) = item {
                    let repeat = &input.repeats[*index];
                    repeat.sample(
                        input.seed,
                        state.id,
                        state.column,
                        state.population,
                        state.threshold,
                        ploidy,
                        &mut state.repeat_alleles,
                    );
                    if let Some(runs) = runs {
                        let start = state.repeat_alleles.len() - ploidy;
                        runs.copy_repeat(repeat, &mut state.repeat_alleles[start..]);
                    }
                }
            }
        });
        first_locus += matrix_count;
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
            if let Some(plan) = input.structural {
                let small = match item {
                    Item::Locus(index) => Small::Locus(*index as u32),
                    Item::Repeat(index) => Small::Repeat(*index as u32),
                };
                counts.cancelled += plan.cancel_column(small, input.matrix, &mut column);
            }
            // Cada copia de un individuo de un cruce toma el alelo de la copia
            // parental del tramo que contiene el locus (V3-HER-03): los
            // parentales son de `[[populations]]` y sus alelos ya están en la
            // columna, sin lo que anulan sus estructurales (V3-HER-04).
            if !input.members.is_empty() {
                let (seq, pos) = match item {
                    Item::Locus(index) => {
                        let site = &input.matrix.sites[input.matrix.loci[*index].first];
                        (site.seq, site.pos)
                    }
                    Item::Repeat(index) => {
                        let tract = &input.repeats[*index].tract;
                        (tract.seq, tract.start)
                    }
                };
                let (parents, descendants) = column.split_at_mut(samplers.len() * ploidy);
                for (copy, slot) in input
                    .members
                    .iter()
                    .flat_map(|member| &member.copies)
                    .zip(descendants)
                {
                    *slot = parents[source_at(copy, seq, pos) as usize];
                }
            }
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
    // Las copias que quedaron como la referencia en un registro final no
    // llevan alelo en sus loci (F1-VER-07, caso límite 102).
    for (count, null) in alternate_sites.iter_mut().zip(&stats.null_loci_per_copy) {
        *count -= null;
    }
    writer
        .finish()
        .and_then(|mut inner| inner.flush())
        .map_err(io_error("no se puede cerrar", &path))?;
    let index = noodles_vcf::fs::index(&path).map_err(io_error("no se puede indexar", &path))?;
    let index_path = dir.join("truth.vcf.gz.tbi");
    noodles_tabix::fs::write(&index_path, &index)
        .map_err(io_error("no se puede escribir", &index_path))?;
    Ok((stats, alternate_sites, counts))
}

/// Las copias de un individuo: `haplotypes[copia][secuencia]` y, en las
/// mismas posiciones, dónde quedó cada microsatélite y, si se piden, sus
/// cadenas haplotipo → referencia (F1-VER-09).
type Copies = (
    Vec<Vec<Vec<u8>>>,
    Vec<Vec<Vec<PlacedRepeat>>>,
    Option<Vec<Vec<chain::HaplotypeChains>>>,
);

/// Las variantes pequeñas de un individuo, ya sin lo que anulan sus
/// estructurales: los sitios de cada copia y, por microsatélite y copia, su
/// alelo (`None` si lo anula un estructural de la copia).
struct SmallVariants {
    sites: Vec<Vec<usize>>,
    repeat_alleles: Vec<Option<u8>>,
}

/// Los alelos de un individuo: de la matriz, un byte por locus y copia
/// (locus a locus), y de los microsatélites, uno por microsatélite y copia,
/// `None` si lo anula un estructural de la copia.
struct Alleles {
    matrix: Vec<u8>,
    repeats: Vec<Option<u8>>,
}

/// Los alelos de un individuo de `[[populations]]`, vueltos a sortear desde
/// el principio, con sus tramos de homocigosis y sin lo que anulan sus
/// estructurales.
fn population_alleles(
    input: &TruthInput<'_>,
    id: &str,
    column: usize,
    population: usize,
) -> Alleles {
    let scenario = input.scenario;
    let matrix = input.matrix;
    let ploidy = usize::from(scenario.ploidy);
    let inbreeding = input.inbreeding[column];
    let runs = input.runs_of(column);
    let mut alleles = Vec::with_capacity(matrix.loci.len() * ploidy);
    GenotypeSampler::new(
        input.seed,
        id,
        column,
        population,
        inbreeding,
        scenario.ploidy,
    )
    .sample_next(matrix, matrix.loci.len(), &mut alleles);
    if let Some(runs) = runs {
        runs.copy_matrix(matrix, 0, &mut alleles);
    }
    let threshold = inbreeding_threshold(inbreeding, scenario.ploidy);
    let mut drawn = Vec::with_capacity(input.repeats.len() * ploidy);
    for repeat in input.repeats {
        repeat.sample(
            input.seed, id, column, population, threshold, ploidy, &mut drawn,
        );
        if let Some(runs) = runs {
            let start = drawn.len() - ploidy;
            runs.copy_repeat(repeat, &mut drawn[start..]);
        }
    }
    let mut repeats: Vec<Option<u8>> = drawn.into_iter().map(Some).collect();
    if let Some(plan) = input.structural {
        plan.cancel_individual(
            matrix,
            (column * ploidy) as u32,
            ploidy,
            &mut alleles,
            &mut repeats,
        );
    }
    Alleles {
        matrix: alleles,
        repeats,
    }
}

/// Las columnas de los parentales de los cruces, sin repetir y en orden.
fn parent_columns(scenario: &Scenario) -> Vec<usize> {
    let individuals = scenario.individuals();
    let mut columns: Vec<usize> = scenario
        .crosses
        .iter()
        .flat_map(|cross| &cross.parents)
        .map(|parent| {
            individuals
                .iter()
                .position(|(id, _)| id == parent)
                .expect("checked when validating")
        })
        .collect();
    columns.sort_unstable();
    columns.dedup();
    columns
}

/// Los alelos de cada parental de un cruce, por su columna: los que copian
/// sus descendientes en las salidas por individuo. Sin cruces, ninguno.
fn parent_alleles(input: &TruthInput<'_>) -> BTreeMap<usize, Alleles> {
    let individuals = input.scenario.individuals();
    parent_columns(input.scenario)
        .into_par_iter()
        .map(|column| {
            let (id, population) = &individuals[column];
            (column, population_alleles(input, id, column, *population))
        })
        .collect()
}

/// Los alelos del individuo `member` de un cruce: en cada locus y en cada
/// microsatélite, cada copia lleva el alelo de la copia parental del tramo
/// que lo contiene (V3-HER-03), con lo que anulan los estructurales del
/// parental ya anulado; no se vuelve a anular nada (V3-HER-04).
fn member_alleles(input: &TruthInput<'_>, member: &Member) -> Alleles {
    let matrix = input.matrix;
    let ploidy = usize::from(input.scenario.ploidy);
    let source = |copy, seq, pos| {
        let source = source_at(copy, seq, pos) as usize;
        (&input.parents[&(source / ploidy)], source % ploidy)
    };
    let mut alleles = Alleles {
        matrix: Vec::with_capacity(matrix.loci.len() * ploidy),
        repeats: Vec::with_capacity(input.repeats.len() * ploidy),
    };
    for (index, locus) in matrix.loci.iter().enumerate() {
        let site = &matrix.sites[locus.first];
        for copy in &member.copies {
            let (parent, local) = source(copy, site.seq, site.pos);
            alleles.matrix.push(parent.matrix[index * ploidy + local]);
        }
    }
    for (index, repeat) in input.repeats.iter().enumerate() {
        for copy in &member.copies {
            let (parent, local) = source(copy, repeat.tract.seq, repeat.tract.start);
            alleles.repeats.push(parent.repeats[index * ploidy + local]);
        }
    }
    alleles
}

/// Las variantes pequeñas de un individuo: de uno de `[[populations]]`,
/// vueltas a sortear; de uno de un cruce, las de sus parentales.
fn sample_individual(
    input: &TruthInput<'_>,
    id: &str,
    column: usize,
    origin: Origin,
) -> SmallVariants {
    let alleles = match origin {
        Origin::Population(population) => population_alleles(input, id, column, population),
        Origin::Cross(index) => member_alleles(input, &input.members[index]),
    };
    SmallVariants {
        sites: sites_per_copy(
            input.matrix,
            &alleles.matrix,
            usize::from(input.scenario.ploidy),
        ),
        repeat_alleles: alleles.repeats,
    }
}

/// Los cambios pequeños de la copia `copy` sobre la secuencia `seq`: sus
/// sitios y el alelo de cada microsatélite que no anula un estructural.
fn small_edits<'a>(
    input: &TruthInput<'a>,
    variants: &SmallVariants,
    copy: usize,
    seq: usize,
) -> Vec<Edit<'a>> {
    let ploidy = usize::from(input.scenario.ploidy);
    let sites = &variants.sites[copy];
    let first = sites.partition_point(|&site| input.matrix.sites[site].seq < seq);
    let mut edits: Vec<Edit<'a>> = sites[first..]
        .iter()
        .map(|&site| &input.matrix.sites[site])
        .take_while(|site| site.seq == seq)
        .map(Edit::of_site)
        .collect();
    let first = input
        .repeats
        .partition_point(|repeat| repeat.tract.seq < seq);
    for (offset, repeat) in input.repeats[first..]
        .iter()
        .enumerate()
        .take_while(|(_, repeat)| repeat.tract.seq == seq)
    {
        let index = first + offset;
        if let Some(allele) = variants.repeat_alleles[index * ploidy + copy] {
            edits.push(Edit {
                start: repeat.tract.start,
                end: repeat.tract.end,
                bases: &repeat.alleles[usize::from(allele)],
                repeat: Some(index as u32),
                structural: None,
            });
        }
    }
    edits
}

/// Los cambios pequeños de la copia que se copian con el cuerpo de una
/// duplicación (o el origen de una dispersa), en coordenadas del cuerpo: los
/// que caen del todo dentro (caso límite 53). Una inserción anclada justo
/// antes del cuerpo (su tramo, vacío, empieza en la primera base) o en su
/// última base no se copia: queda solo en su sitio. En la de tándem, la
/// primera la anula ya su ancla; en el origen de una dispersa no la anula
/// nada, y copiada podría dejar la última base insertada de la invertida
/// igual al ancla (hallado al revisar la entrega 6b). `bases` y `edits` son
/// los de la secuencia del cuerpo.
///
/// **Se decide sobre el cambio como lo escribe la verdad** (hallazgo medio
/// de la revisión de la versión 0.5.0, contra el caso límite 111): un
/// genotipo de la forma 2 sin normalizar puede poner una inserción justo
/// detrás de la última base del cuerpo (`1699 GG>GGG` sobre un cuerpo que
/// acaba en la 1700) que la verdad alinea a la izquierda, anclada **dentro**
/// del cuerpo. Si la inserción en bruto, corrida a la izquierda como la
/// corre `bcftools norm`, queda anclada en una base del cuerpo que no es la
/// última, se copia: insertar en bruto al final del cuerpo da la misma
/// secuencia que insertar donde la alinea la verdad. Si se queda en la
/// última base, o se corre hasta delante del cuerpo, no se copia, como
/// cualquier inserción anclada ahí. En la duplicación no invertida el caso no
/// llega aquí: lo que toca la última base del cuerpo lo anula el plan.
fn body_edits<'a>(bases: &[u8], edits: &[Edit<'a>], structural: &Structural) -> Vec<Edit<'a>> {
    let (_, start, end) = structural.body();
    let slides_inside = |edit: &Edit<'_>| {
        if edit.start != end || edit.end != end || edit.bases.is_empty() {
            return false;
        }
        // Dónde queda el hueco de la inserción alineada a la izquierda: se
        // corre una base mientras la de delante repite la última insertada
        // (que rota al principio).
        let mut inserted = edit.bases.to_vec();
        let mut at = end;
        while at > start && inserted.last() == Some(&bases[at - 1]) {
            inserted.rotate_right(1);
            at -= 1;
        }
        // **Ninguna prueba puede ejercitar la cota de abajo** (`start <
        // at`): una inserción que se corre hasta la primera base del cuerpo
        // o más allá tiene un envoltorio que sale de lo que conserva la
        // duplicación, y el plan ya la anuló en esta copia. Queda como red.
        start < at && at < end
    };
    edits
        .iter()
        .filter(|edit| {
            edit.start >= start
                && edit.end > start
                && edit.end <= end
                && (edit.start < end || slides_inside(edit))
        })
        .map(|edit| Edit {
            start: edit.start - start,
            end: edit.end - start,
            ..*edit
        })
        .collect()
}

/// **De dónde viene cada base que añade una duplicación** (F1-VER-09): una
/// pieza por repetición añadida, sobre su cuerpo (u origen) en la referencia,
/// en hebra contraria si es invertida, con los cambios pequeños de la copia
/// que se copiaron (alineados como en la cadena principal, sin salir del
/// cuerpo) y la divergencia de cada repetición donde se sorteó.
fn duplication_map(
    reference: &Reference,
    structural: &Structural,
    duplication: &Duplication<'_>,
) -> chain::StructuralMap {
    let Duplication { added, inside } = duplication;
    let (seq, start, end) = structural.body();
    let bases = &reference.sequences[seq].bases;
    let mut body = chain::mapped_bases(&bases[start..end], 0, end - start, inside);
    for base in body.iter_mut().flatten() {
        *base += start;
    }
    if structural.inverted {
        body.reverse();
    }
    let pieces = (0..structural.added_repeats())
        .map(|repeat| {
            let mut mapped = Vec::with_capacity(body.len() + 8);
            let mut cursor = 0;
            for change in added.changes.get(repeat).into_iter().flatten() {
                mapped.extend_from_slice(&body[cursor..change.start]);
                if change.end - change.start == 1 && change.inserted == 1 {
                    // Un cambio de base: sigue alineada.
                    mapped.push(body[change.start]);
                } else {
                    mapped.extend(std::iter::repeat_n(None, change.inserted));
                }
                cursor = change.end;
            }
            mapped.extend_from_slice(&body[cursor..]);
            chain::Piece {
                q_seq: seq,
                reverse: structural.inverted,
                mapped,
            }
        })
        .collect();
    chain::StructuralMap { pieces }
}

/// De dónde vienen las bases que pone un estructural que no es una
/// duplicación (F1-VER-09): la inversión, de su cuerpo en hebra contraria;
/// la inserción, de ningún sitio; la deleción no pone nada.
fn structural_map(structural: &Structural) -> chain::StructuralMap {
    let pieces = match structural.class {
        structural::Class::Inversion => vec![chain::Piece {
            q_seq: structural.seq,
            reverse: true,
            mapped: (structural.anchor + 1..=structural.last())
                .rev()
                .map(Some)
                .collect(),
        }],
        _ => Vec::new(),
    };
    chain::StructuralMap { pieces }
}

/// Lo que inserta una duplicación en su copia y los cambios pequeños de la
/// copia que se copiaron con el cuerpo, en coordenadas del cuerpo y en orden.
struct Duplication<'a> {
    added: Added,
    inside: Vec<Edit<'a>>,
}

/// **Lo que inserta la duplicación** `structural` (en tándem o dispersa) en
/// la copia `copy` (de 0 en adelante) del individuo `id`: su cuerpo con los
/// cambios de la copia (`edits`, los de la secuencia del cuerpo), orientado
/// y, si su clase la tiene, con la divergencia de su propio flujo de azar
/// (F1-EST-07).
fn added_sequence<'a>(
    input: &TruthInput<'_>,
    id: &str,
    copy: usize,
    structural: &Structural,
    edits: &[Edit<'a>],
) -> Result<Duplication<'a>, String> {
    let reference = input.reference;
    let (seq, start, end) = structural.body();
    let bases = &reference.sequences[seq].bases;
    let mut inside = body_edits(bases, edits, structural);
    let mut tracts = Vec::new();
    // Deja `inside` en orden.
    let body = apply_edits(&bases[start..end], &mut inside, &mut tracts)?;
    let destination = &reference.sequences[structural.seq];
    let anchor = destination.bases[structural.anchor];
    let divergence: Option<&Divergence> = input
        .structural
        .and_then(|plan| plan.divergence(structural.class));
    let added = match divergence {
        None => structural.added(&body, &tracts, anchor, None),
        Some(model) => {
            let mut rng = structural::divergence_stream(
                input.seed,
                id,
                copy,
                &destination.id,
                structural.anchor,
            );
            structural.added(&body, &tracts, anchor, Some((model, &mut rng)))
        }
    }?;
    Ok(Duplication { added, inside })
}

/// Lo que inserta en su copia cada duplicación del plan que elige `wanted`
/// (por su índice), con ese índice: un sorteo más de los individuos de
/// `[[populations]]` que las llevan.
fn duplications<'a>(
    input: &TruthInput<'a>,
    plan: &Plan,
    wanted: impl Fn(usize) -> bool,
) -> Result<Vec<(usize, Duplication<'a>)>, String> {
    let ploidy = usize::from(input.scenario.ploidy);
    let individuals = input.scenario.individuals();
    let mut by_owner: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (index, structural) in plan.svs().iter().enumerate() {
        if structural.class.is_duplication() && wanted(index) {
            by_owner
                .entry(structural.copy as usize / ploidy)
                .or_default()
                .push(index);
        }
    }
    let found: Vec<Vec<(usize, Duplication<'a>)>> = by_owner
        .into_par_iter()
        .map(|(column, indices)| {
            let (id, population) = &individuals[column];
            let variants = sample_individual(input, id, column, Origin::Population(*population));
            indices
                .into_iter()
                .map(|index| {
                    let structural = &plan.svs()[index];
                    let copy = structural.copy as usize % ploidy;
                    let edits = small_edits(input, &variants, copy, structural.body().0);
                    let duplication = added_sequence(input, id, copy, structural, &edits)?;
                    Ok((index, duplication))
                })
                .collect()
        })
        .collect::<Result<_, String>>()?;
    Ok(found.into_iter().flatten().collect())
}

/// Recuentos de los estructurales que salen al escribir la verdad, para
/// `scenario.json`: alelos de variantes pequeñas anulados y, de la
/// divergencia (F1-EST-07), cambios de base e *indels* aplicados y cuántas
/// duplicaciones simbólicas la llevan (el VCF no la expresa; solo la recoge
/// el FASTA de haplotipos).
#[derive(Clone, Copy, Debug, Default)]
struct StructuralCounts {
    cancelled: u64,
    base_changes: u64,
    indels: u64,
    symbolic_with_divergence: u64,
}

/// Lo que inserta cada duplicación (en tándem o dispersa) en su copia, para
/// sus registros (las bases si el registro es explícito, su longitud si no),
/// y los recuentos de su divergencia ([`duplications`]).
fn added_sequences(
    input: &TruthInput<'_>,
    plan: &Plan,
) -> Result<(Vec<Inserted>, StructuralCounts), String> {
    let mut inserted = vec![Inserted::FromReference; plan.svs().len()];
    let mut counts = StructuralCounts::default();
    for (index, Duplication { added, .. }) in duplications(input, plan, |_| true)? {
        let explicit = plan.svs()[index].is_explicit();
        counts.base_changes += added.base_changes;
        counts.indels += added.indels;
        if !explicit && added.base_changes + added.indels > 0 {
            counts.symbolic_with_divergence += 1;
        }
        inserted[index] = if explicit {
            Inserted::Bases(added.bases)
        } else {
            Inserted::Length(added.bases.len())
        };
    }
    Ok((inserted, counts))
}

/// Vuelve a sortear un individuo y construye sus copias: sus cambios
/// pequeños y sus estructurales, en una sola pasada ordenada por secuencia.
/// Uno de un cruce toma lo que insertan sus duplicaciones de sus parentales
/// ([`TruthInput::inherited`]), sin recalcularlo con sus propios alelos.
fn build_copies(
    input: &TruthInput<'_>,
    id: &str,
    column: usize,
    origin: Origin,
    with_chains: bool,
) -> Result<Copies, String> {
    let reference = input.reference;
    let ploidy = usize::from(input.scenario.ploidy);
    let variants = sample_individual(input, id, column, origin);
    let mut haplotypes: Vec<Vec<Vec<u8>>> = Vec::with_capacity(ploidy);
    let mut placed_repeats: Vec<Vec<Vec<PlacedRepeat>>> = Vec::with_capacity(ploidy);
    let mut chains: Vec<Vec<chain::HaplotypeChains>> = Vec::new();
    for copy in 0..ploidy {
        let structurals: Vec<(usize, &Structural)> = input
            .structural
            .map(|plan| {
                plan.indices_of_copy((column * ploidy + copy) as u32)
                    .map(|index| (index as usize, &plan.svs()[index as usize]))
                    .collect()
            })
            .unwrap_or_default();
        let mut by_sequence = Vec::with_capacity(reference.sequences.len());
        let mut placed_by_sequence = Vec::with_capacity(reference.sequences.len());
        let mut chains_by_sequence = Vec::new();
        for (seq, sequence) in reference.sequences.iter().enumerate() {
            let mut edits = small_edits(input, &variants, copy, seq);
            let mut replacements = Vec::new();
            // Por estructural, los tractos de lo que inserta una duplicación.
            let mut added_tracts = Vec::new();
            // Por estructural, de dónde viene lo que pone (solo con chain).
            let mut maps = Vec::new();
            let mut on_sequence: Vec<&Structural> = Vec::new();
            for &(index, structural) in structurals.iter().filter(|(_, s)| s.seq == seq) {
                on_sequence.push(structural);
                let own;
                let duplication = if !structural.class.is_duplication() {
                    None
                } else if let Origin::Cross(_) = origin {
                    Some(&input.inherited[&index])
                } else {
                    // El origen de una dispersa puede estar en otra secuencia.
                    let source = structural.body().0;
                    let source_edits;
                    let body_edits = if source == seq {
                        &edits
                    } else {
                        source_edits = small_edits(input, &variants, copy, source);
                        &source_edits
                    };
                    own = added_sequence(input, id, copy, structural, body_edits)?;
                    Some(&own)
                };
                if with_chains {
                    maps.push(match duplication {
                        Some(duplication) => duplication_map(reference, structural, duplication),
                        None => structural_map(structural),
                    });
                }
                let added = duplication.map(|duplication| &duplication.added);
                replacements
                    .push(structural.replacement(reference, added.map(|a| a.bases.as_slice())));
                added_tracts.push(added.map_or_else(Vec::new, |a| a.tracts.clone()));
            }
            edits.extend(
                replacements
                    .iter()
                    .enumerate()
                    .map(|(index, (start, end, bases))| Edit {
                        start: *start,
                        end: *end,
                        bases,
                        repeat: None,
                        structural: Some(index as u32),
                    }),
            );
            let mut placed = Vec::new();
            by_sequence.push(apply_edits(&sequence.bases, &mut edits, &mut placed)?);
            if with_chains {
                // Los cambios ya van ordenados, como los aplicó `apply_edits`.
                chains_by_sequence.push(chain::haplotype_chains(
                    seq,
                    &sequence.bases,
                    &edits,
                    |index| &maps[index as usize],
                ));
            }
            place_structural_tracts(input, &edits, &on_sequence, &added_tracts, &mut placed);
            placed_by_sequence.push(placed);
        }
        haplotypes.push(by_sequence);
        placed_repeats.push(placed_by_sequence);
        chains.push(chains_by_sequence);
    }
    Ok((haplotypes, placed_repeats, with_chains.then_some(chains)))
}

/// **Los tractos que añaden los estructurales**, para el tartamudeo de las
/// lecturas (decidido por el responsable el 10/11/2026): cada copia que
/// añade una duplicación (en tándem o dispersa) de un tracto de su cuerpo,
/// salvo si la divergencia le cambió algo dentro (con el motivo invertido y
/// complementado si la duplicación es invertida, F1-EST-07), y el tracto de
/// referencia que contiene una inversión, en su sitio invertido y con el
/// motivo invertido y complementado. `edits` son los cambios de la copia ya
/// ordenados por [`apply_edits`]; `added`, por estructural, los tractos de
/// lo que inserta una duplicación ([`Added::tracts`]). Deja `placed` en orden
/// de inicio.
fn place_structural_tracts(
    input: &TruthInput<'_>,
    edits: &[Edit<'_>],
    structurals: &[&Structural],
    added: &[Vec<PlacedRepeat>],
    placed: &mut Vec<PlacedRepeat>,
) {
    if structurals.is_empty() {
        return;
    }
    // Dónde empieza en el haplotipo lo que sigue a la base de anclaje: la
    // posición en la referencia más lo que alargaron o acortaron los cambios
    // anteriores (que no se pisan con el estructural).
    let start_after_anchor = |structural: &Structural| -> usize {
        let at = structural.anchor + 1;
        let shift: isize = edits
            .iter()
            .filter(|edit| edit.start < at)
            .map(|edit| edit.bases.len() as isize - (edit.end - edit.start) as isize)
            .sum();
        at.checked_add_signed(shift).expect("haplotype position")
    };
    let mut new = Vec::new();
    for (structural, tracts) in structurals.iter().zip(added) {
        let start = start_after_anchor(structural);
        match structural.class {
            structural::Class::TandemDuplication | structural::Class::DispersedDuplication => {
                // Lo añadido va justo detrás del ancla.
                for tract in tracts {
                    new.push(PlacedRepeat {
                        start: start + tract.start,
                        end: start + tract.end,
                        ..*tract
                    });
                }
            }
            structural::Class::Inversion => {
                let end = structural.last() + 1;
                let seq = structural.seq;
                let first = input.repeats.partition_point(|r| r.tract.seq < seq);
                for (offset, repeat) in input.repeats[first..]
                    .iter()
                    .enumerate()
                    .take_while(|(_, r)| r.tract.seq == seq)
                {
                    let tract = &repeat.tract;
                    if tract.start > structural.anchor && tract.end <= end {
                        new.push(PlacedRepeat {
                            start: start + (end - tract.end),
                            end: start + (end - tract.start),
                            repeat: (first + offset) as u32,
                            inverted: true,
                        });
                    }
                }
            }
            _ => {}
        }
    }
    if !new.is_empty() {
        placed.extend(new);
        placed.sort_unstable_by_key(|p| p.start);
    }
}

/// Haplotipos y lecturas de un individuo. Con salto de índice o
/// contaminación (`exchange`), sus ficheros de lecturas quedan sin el bloque
/// de final de BGZF, para que el paso final les añada lo que reciben, y
/// devuelve también lo que sale de ellos.
fn individual_outputs(
    input: &TruthInput<'_>,
    dir: &Path,
    id: &str,
    column: usize,
    origin: Origin,
    exchange: Option<&Exchange>,
) -> Result<(ReadStats, Option<(Outbox, Sent)>), String> {
    let scenario = input.scenario;
    let reference = input.reference;
    let (haplotypes, placed, chains) = build_copies(input, id, column, origin, scenario.chain)?;
    if let Some(chains) = chains {
        // El fichero chain (F1-VER-09): haplotipo → referencia, por copia y
        // secuencia.
        let path = dir.join("haplotypes").join(format!("{id}.chain"));
        let file = File::create(&path).map_err(io_error("no se puede crear", &path))?;
        let mut out = BufWriter::new(file);
        let names: Vec<(&str, usize)> = reference
            .sequences
            .iter()
            .map(|sequence| (sequence.id.as_str(), sequence.bases.len()))
            .collect();
        let mut next_id = 1;
        for (copy, (by_sequence, chains)) in haplotypes.iter().zip(&chains).enumerate() {
            for ((sequence, bases), chains) in
                reference.sequences.iter().zip(by_sequence).zip(chains)
            {
                chain::write_chains(
                    &mut out,
                    &format!("{id}#{}#{}", copy + 1, sequence.id),
                    bases.len(),
                    &names,
                    chains,
                    &mut next_id,
                )
                .map_err(io_error("no se puede escribir", &path))?;
            }
        }
        out.flush()
            .map_err(io_error("no se puede escribir", &path))?;
    }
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
        return Ok((ReadStats::default(), None));
    };
    // El motivo invertido y complementado de cada microsatélite, solo si
    // alguna copia lleva un tracto invertido.
    let inverted_motifs: Vec<Vec<u8>> = if placed.iter().flatten().flatten().any(|p| p.inverted) {
        input
            .repeats
            .iter()
            .map(|repeat| {
                let mut motif = Vec::with_capacity(repeat.tract.motif.len());
                crate::reads::reverse_complement_into(&repeat.tract.motif, &mut motif);
                motif
            })
            .collect()
    } else {
        Vec::new()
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
                            motif: if p.inverted {
                                &inverted_motifs[p.repeat as usize]
                            } else {
                                &input.repeats[p.repeat as usize].tract.motif
                            },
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
    // El número de parejas sale de la longitud de la **referencia** de las
    // secuencias que alcanzan el inserto mínimo, no de la de cada copia: es
    // el mismo para todos los individuos. Lo que se publica como cobertura
    // cero se decide aparte, por lo realizado (`zero_coverage_sequences`).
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
    if let Some(rate) = reads.chimera_rate {
        sampler = sampler.with_chimeras(rate);
    }
    // SAM y BAM no admiten nombres de lectura de más de 254 caracteres: se
    // comprueba antes de la primera lectura del individuo (F1-LEC-03).
    let longest = sampler.longest_name(id, pairs);
    if longest > MAX_READ_NAME {
        return Err(format!(
            "el nombre de lectura de «{id}» puede medir hasta {longest} caracteres, más que \
             los {MAX_READ_NAME} que admiten SAM y BAM; acorte el identificador del individuo \
             o los de las secuencias"
        ));
    }
    let (r1_path, r2_path) = read_files(dir, id);
    let mut r1 = bgzf_writer(&r1_path, FASTQ_COMPRESSION)?;
    let mut r2 = bgzf_writer(&r2_path, FASTQ_COMPRESSION)?;
    let mut rng = input.seed.stream("reads", &[id]);
    let mut stutter_rng = input.seed.stream("stutter", &[id]);
    let mut pcr_rng = input.seed.stream("pcr", &[id]);
    let mut chimera_rng = input.seed.stream("chimera", &[id]);
    // La tabla de tartamudeo (F1-LEC-11): de cada tracto de cada plantilla,
    // la secuencia y la base de anclaje (base 1) de su microsatélite.
    let table_path = dir.join("reads").join(format!("{id}_stutter.tsv"));
    let anchors: Vec<Vec<(&str, usize)>> = if reads.stutter_events {
        placed
            .iter()
            .flatten()
            .map(|placed| {
                placed
                    .iter()
                    .map(|p| {
                        let tract = &input.repeats[p.repeat as usize].tract;
                        (reference.sequences[tract.seq].id.as_str(), tract.start)
                    })
                    .collect()
            })
            .collect()
    } else {
        Vec::new()
    };
    let mut table_file = if reads.stutter_events {
        let file = File::create(&table_path).map_err(io_error("no se puede crear", &table_path))?;
        let mut out = BufWriter::new(file);
        out.write_all(STUTTER_TABLE_HEADER.as_bytes())
            .map_err(io_error("no se puede escribir", &table_path))?;
        Some(out)
    } else {
        None
    };
    let mut table = table_file.as_mut().map(|out| StutterTable {
        anchors: &anchors,
        out,
    });
    let Some(exchange) = exchange else {
        let stats = sampler
            .write_pairs_to(
                &mut rng,
                &mut stutter_rng,
                &mut pcr_rng,
                &mut chimera_rng,
                id,
                pairs,
                &mut MateFiles {
                    r1: &mut r1,
                    r2: &mut r2,
                },
                table.as_mut(),
            )
            .map_err(io_error("no se pueden escribir las lecturas de", &r1_path))?;
        finish_table(table_file, &table_path)?;
        for (writer, path) in [(r1, r1_path), (r2, r2_path)] {
            writer
                .finish()
                .and_then(|mut inner| inner.flush())
                .map_err(io_error("no se puede cerrar", &path))?;
        }
        return Ok((stats, None));
    };
    let temporary = dir.join(EXCHANGE_DIR).join(format!("{column}.pairs"));
    let mut sink = Routed::new(
        r1,
        r2,
        exchange.router(input.seed, column, id),
        temporary.clone(),
    )
    .map_err(io_error("no se puede crear", &temporary))?;
    let stats = sampler
        .write_pairs_to(
            &mut rng,
            &mut stutter_rng,
            &mut pcr_rng,
            &mut chimera_rng,
            id,
            pairs,
            &mut sink,
            table.as_mut(),
        )
        .map_err(|e| {
            // Un error del temporal ya lleva su ruta.
            format!(
                "no se pueden escribir las lecturas de {id} en {}: {e}",
                dir.join("reads").display()
            )
        })?;
    finish_table(table_file, &table_path)?;
    let (r1, r2, outbox, sent) = sink
        .finish()
        .map_err(|e| format!("no se pueden escribir las lecturas de {id}: {e}"))?;
    // Sin el bloque de final: lo pone el paso final, tras lo recibido.
    for (mut writer, path) in [(r1, r1_path), (r2, r2_path)] {
        writer
            .flush()
            .and_then(|()| writer.into_inner().flush())
            .map_err(io_error("no se puede escribir", &path))?;
    }
    Ok((stats, Some((outbox, sent))))
}

/// Cierra la tabla de tartamudeo, si se escribe (F1-LEC-11).
fn finish_table(table: Option<BufWriter<File>>, path: &Path) -> Result<(), String> {
    match table {
        Some(mut out) => out.flush().map_err(io_error("no se puede escribir", path)),
        None => Ok(()),
    }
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

/// El bloque `crosses` de `scenario.json` (V3-VER-04): por cruce, la
/// heterocigosis de cada parental (V3-PAR-03; cuestión 9) y los
/// entrecruzamientos realizados, los de las meiosis de la purificación y los
/// de la planta F1 aparte de los de cada generación. El diseño, los
/// parentales, el tamaño, lo propio del diseño y la recombinación están en
/// `parameters.crosses`.
fn crosses_json(scenario: &Scenario, truth: &TruthStats, reports: &[cross::Report]) -> Value {
    let columns = parent_columns(scenario);
    let individuals = scenario.individuals();
    let records = truth.records_by_group();
    let counts_json = |counts: &cross::Counts| {
        json!({
            "drawn": counts.drawn,
            "shifted": counts.shifted,
            "discarded": counts.discarded,
        })
    };
    let heterozygosity = |parent: &String| {
        let column = individuals
            .iter()
            .position(|(id, _)| id == parent)
            .expect("checked when validating");
        let watched = columns.binary_search(&column).expect("a watched parent");
        let heterozygous = truth.heterozygous[watched];
        let group = |index: usize| {
            json!({
                "records": heterozygous[index],
                "fraction": if records[index] > 0 {
                    heterozygous[index] as f64 / records[index] as f64
                } else {
                    0.0
                },
            })
        };
        json!({
            "individual": parent,
            "snps_and_indels": group(0),
            "microsatellites": group(1),
            "structural": group(2),
        })
    };
    scenario
        .crosses
        .iter()
        .zip(reports)
        .map(|(cross, report)| {
            json!({
                "id": cross.id,
                "parents_heterozygosity": cross.parents.iter().map(heterozygosity).collect::<Vec<_>>(),
                "crossovers": {
                    "purification": report.purification.as_ref().map(counts_json),
                    "f1_plant": report.plant.as_ref().map(counts_json),
                    "generations": report.generations.iter().map(|(generation, counts)| {
                        let mut value = counts_json(counts);
                        value["generation"] = json!(generation);
                        value
                    }).collect::<Vec<_>>(),
                },
            })
        })
        .collect()
}

fn scenario_document(
    input: &TruthInput<'_>,
    prepared: &Prepared,
    truth: TruthStats,
    structural_counts: StructuralCounts,
    individuals: &[(String, Origin)],
    counts: &[IndividualCounts],
    zero_coverage: &[String],
) -> Value {
    let scenario = input.scenario;
    let matrix = input.matrix;
    // Los recuentos de la matriz son de lo compartido: las variantes
    // privadas se cuentan aparte.
    let shared: Vec<&matrix::Locus> = matrix
        .loci
        .iter()
        .filter(|locus| !matches!(locus.draw, Draw::Owned(_)))
        .collect();
    let shared_sites = || {
        shared
            .iter()
            .flat_map(|locus| &matrix.sites[locus.first..locus.last])
    };
    let kinds = |kind: SiteKind| shared_sites().filter(|s| s.kind() == kind).count();
    // Las copias nulas entre loci, que solo ve el escritor de la verdad, y
    // las que deja un microsatélite al absorber lo suministrado se suman a
    // las nulas dentro de un locus (F1-VER-07, casos límite 102 y 116).
    let mut supplied = prepared.supplied.clone();
    let absorbed_null = prepared
        .report
        .map_or(0, |report| report.absorbed_null_copies);
    let null = truth.net_null_copies + absorbed_null;
    if null > 0
        && let Some(entry) = supplied.get_mut("net_null_copies")
    {
        // Solo se cuentan con algo suministrado ([`TruthStats`]).
        *entry = json!(entry.as_u64().unwrap_or(0) + null);
    }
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
            // Los linajes del abanico de cada locus que desliza: las copias
            // del escenario. Los fijados por lo suministrado con genotipos
            // por copia no tienen abanico (hasta la versión 0.6.0 contaban
            // en el divisor y la cifra salía de menos); sin ningún abanico,
            // 0.
            "slippage_lineages_per_locus": report.lineages.checked_div(report.fans).unwrap_or(0),
            "slippage_steps_drawn": report.drawn_steps,
            "slippage_steps_applied": report.applied_steps,
            "slippage_steps_unapplied": report.unapplied_steps,
            "vcf_records": truth.repeat_records,
            "net_null_copies": truth.microsatellite_null_copies,
        })
    });
    let structural = prepared.structural.as_ref().map(|(_, report)| {
        let mut value = json!({
            "listed": report.listed,
            "not_placed": report.not_placed,
            "small_alleles_cancelled": structural_counts.cancelled,
            "vcf_records": truth.structural_records,
            "vcf_symbolic_records": truth.symbolic_records,
            "inverted_duplications": input.structural.map_or(0, |plan| plan.svs().iter().filter(|s| s.inverted).count()),
            "divergence_base_changes": structural_counts.base_changes,
            "divergence_indels": structural_counts.indels,
            "symbolic_duplications_with_divergence": structural_counts.symbolic_with_divergence,
        });
        for (class, placed) in structural::Class::ALL.iter().zip(report.placed) {
            value[class.key()] = json!(placed);
        }
        if let Some(inherited) = report.inherited {
            value["founders"] = json!(inherited);
        }
        value
    });
    let mut document = json!({
        "program": "gps",
        "version": crate::VERSION,
        "seed": input.seed.to_hex(),
        "random_algorithm": RANDOM_ALGORITHM,
        "parameters": scenario.effective_json(),
        "counts": {
            "generated": prepared.generation,
            "supplied": supplied,
            "sites": shared_sites().count(),
            "snps": kinds(SiteKind::Snp),
            "insertions": kinds(SiteKind::Insertion),
            "deletions": kinds(SiteKind::Deletion),
            "complex": kinds(SiteKind::Complex),
            "sites_dropped_all_zero": matrix.dropped_all_zero,
            "composite_loci": shared.len(),
            "composite_loci_with_several_sites": shared.iter().filter(|l| l.last - l.first > 1).count(),
            "microsatellites": microsatellites,
            "vcf_records": truth.records,
            "vcf_multiallelic_records": truth.multiallelic_records,
            "vcf_fused_records": truth.fused_records,
            "vcf_star_records": truth.star_records,
            "structural": structural,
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
        "individuals": individuals.iter().zip(counts).map(|((id, origin), c)| json!({
            "id": id,
            // Los de un cruce, con el id del cruce como población (V3-VER-04).
            "population": match origin {
                Origin::Population(population) => &scenario.populations[*population].id,
                Origin::Cross(index) => &scenario.crosses[input.members[*index].cross].id,
            },
            "alternate_alleles_per_copy": c.alternate_sites,
            "read_pairs": c.reads.pairs,
            "sequencing_errors": c.reads.errors,
            "pcr_duplicates": c.reads.pcr.duplicates,
            "stutter_events": c.reads.stutter.applied,
        })).collect::<Vec<_>>(),
    });
    // El tartamudeo clonal de cada individuo, solo con PCR; la suma es
    // `counts.pcr.clonal_net_steps_written` (decisión del responsable del
    // 13/11/2026).
    if scenario.reads.as_ref().is_some_and(|r| r.pcr.is_some()) {
        let entries = document["individuals"]
            .as_array_mut()
            .expect("individuals is an array");
        for (entry, c) in entries.iter_mut().zip(counts) {
            entry["clonal_net_steps_written"] = json!(c.reads.stutter.inherited_applied);
        }
    }
    // Los fundadores (V2-SAL-01), solo con `[founders]`: sin ellos, el
    // documento es el de antes byte a byte.
    if !prepared.founders.is_null() {
        document["founders"] = prepared.founders.clone();
    }
    // Los cruces (V3-VER-04), solo con `[[crosses]]`.
    if !scenario.crosses.is_empty() {
        document["crosses"] = crosses_json(scenario, &truth, &prepared.cross_reports);
    }
    // Lo de la entrega 7, solo si se pide: sin ello, el documento es el de
    // antes byte a byte.
    let ploidy = usize::from(scenario.ploidy);
    let individual_f = scenario
        .populations
        .iter()
        .any(|p| p.individual_inbreeding.is_some());
    let genome: u64 = input
        .reference
        .sequences
        .iter()
        .map(|s| s.bases.len() as u64)
        .sum();
    if let Some(report) = &prepared.private {
        let total = |values: &[u64]| values.iter().sum::<u64>();
        document["counts"]["private"] = json!({
            "placed": total(&report.placed),
            "snps": report.snps,
            "insertions": report.insertions,
            "deletions": report.deletions,
            "not_placed": total(&report.not_placed),
            "extra_carriers": total(&report.extra_carried),
            "extra_carriers_removed": report.extra_carriers_removed,
            "loci": report.loci,
            "net_null_copies": report.net_null_copies,
            "placed_per_copy_mean": if report.placed.is_empty() { 0.0 } else { total(&report.placed) as f64 / report.placed.len() as f64 },
        });
    }
    if let Some(config) = &scenario.roh {
        let runs = &prepared.runs;
        document["counts"]["roh"] = json!({
            "drawn": runs.iter().map(|r| r.drawn).sum::<u64>(),
            "not_placed": runs.iter().map(|r| r.not_placed).sum::<u64>(),
            "runs_after_merging": runs.iter().map(|r| r.spans().len()).sum::<usize>(),
            "genome_fraction_mean": if runs.is_empty() || genome == 0 { 0.0 } else {
                runs.iter().map(|r| r.bases() as f64 / genome as f64).sum::<f64>() / runs.len() as f64
            },
        });
        // Las filas de la lista, aparte y solo con ella (F1-IND-07).
        if config.list.is_some() {
            document["counts"]["roh"]["listed"] = json!(runs.iter().map(|r| r.listed).sum::<u64>());
        }
    }
    // Lo de la entrega 7b, solo con quimeras activas.
    let chimera_rate = scenario.reads.as_ref().and_then(|r| r.chimera_rate);
    if let Some(rate) = chimera_rate {
        let sum = |field: fn(&ChimeraStats) -> u64| -> u64 {
            counts.iter().map(|c| field(&c.reads.chimera)).sum()
        };
        let molecules = sum(|c| c.molecules);
        let formed = sum(|c| c.formed);
        let pairs = sum(|c| c.pairs);
        document["counts"]["chimeras"] = json!({
            "rate_requested": rate,
            "molecules": molecules,
            "chimeric_molecules": formed,
            "chimeric_molecule_fraction_realized": if molecules > 0 { formed as f64 / molecules as f64 } else { 0.0 },
            "chimeric_pairs": pairs,
            "chimeric_pair_fraction_realized": if read_pairs > 0 { pairs as f64 / read_pairs as f64 } else { 0.0 },
            "not_formed": sum(|c| c.not_formed),
        });
    }
    // Lo de la entrega 7c, solo con salto de índice o contaminación.
    let reads = scenario.reads.as_ref();
    let hop_rate = reads.and_then(|r| r.index_hopping_rate);
    let contamination = reads.and_then(|r| r.contamination);
    let contaminates = reads.is_some_and(ReadsConfig::contaminates);
    let designated = scenario.designated_donors();
    let fractions = exchange::fractions(
        input.seed,
        &scenario.individuals(),
        contamination,
        &designated,
    );
    let is_designated = |column: usize| designated.get(column).copied().flatten();
    let exchanged: Vec<(Sent, Received)> = counts.iter().filter_map(|c| c.exchange).collect();
    let in_file =
        |(sent, received): &(Sent, Received)| sent.kept + received.hopped + received.contaminant;
    // La biblioteca de un individuo, antes del salto: sus parejas no
    // sustituidas y las contaminantes que recibe.
    let library = |c: &IndividualCounts, (sent, received): &(Sent, Received)| {
        c.reads.pairs - sent.replaced + received.contaminant
    };
    let fraction = |part: u64, whole: u64| {
        if whole > 0 {
            part as f64 / whole as f64
        } else {
            0.0
        }
    };
    if !exchanged.is_empty() {
        document["counts"]["read_pairs_in_files"] =
            json!(exchanged.iter().map(in_file).sum::<u64>());
    }
    if let Some(rate) = hop_rate {
        let hopped: u64 = exchanged.iter().map(|(sent, _)| sent.hopped).sum();
        let candidates: u64 = exchanged
            .iter()
            .map(|(sent, _)| sent.kept + sent.hopped)
            .sum();
        document["counts"]["index_hopping"] = json!({
            "rate_requested": rate,
            "candidate_pairs": candidates,
            "hopped_pairs": hopped,
            "hopped_fraction_realized": fraction(hopped, candidates),
        });
    }
    if contaminates {
        let replaced: u64 = exchanged.iter().map(|(sent, _)| sent.replaced).sum();
        let received: u64 = exchanged.iter().map(|(_, r)| r.contaminant).sum();
        let libraries: u64 = counts
            .iter()
            .filter_map(|c| c.exchange.as_ref().map(|e| library(c, e)))
            .sum();
        // La media de las fracciones sorteadas: las de los receptores sin
        // donante indicado; `null` sin ninguna (F1-LEC-10). Sin donantes
        // indicados, la de todos, como antes.
        let drawn: Vec<f64> = fractions
            .iter()
            .enumerate()
            .filter(|(column, _)| is_designated(*column).is_none())
            .map(|(_, fraction)| *fraction)
            .collect();
        let drawn_mean = (contamination.is_some() && !drawn.is_empty())
            .then(|| drawn.iter().sum::<f64>() / drawn.len() as f64);
        document["counts"]["contamination"] = json!({
            "fraction_min": contamination.map(|(min, _)| min),
            "fraction_max": contamination.map(|(_, max)| max),
            "fraction_drawn_mean": drawn_mean,
            "replaced_pairs": replaced,
            "contaminant_pairs": received,
            "contaminant_fraction_realized": fraction(received, libraries),
        });
    }
    if let Some(entries) = document["individuals"].as_array_mut() {
        for (column, entry) in entries.iter_mut().enumerate() {
            if let Some(exchanged) = &counts[column].exchange {
                let (sent, received) = exchanged;
                entry["read_pairs_in_file"] = json!(in_file(exchanged));
                if hop_rate.is_some() {
                    entry["index_hopping"] = json!({
                        "sent": sent.hopped,
                        "received": received.hopped,
                    });
                }
                if contaminates {
                    entry["contamination"] = json!({
                        "fraction": fractions[column],
                        "replaced": sent.replaced,
                        "sent": sent.contaminant,
                        "received": received.contaminant,
                        "fraction_realized": fraction(received.contaminant, library(&counts[column], exchanged)),
                    });
                    // El donante indicado, solo en su receptor (F1-LEC-10).
                    if let Some((donor, _)) = is_designated(column) {
                        entry["contamination"]["donor"] = json!(individuals[donor].0);
                    }
                }
            }
            if chimera_rate.is_some() {
                let chimera = counts[column].reads.chimera;
                entry["chimeras"] = json!({
                    "molecules": chimera.molecules,
                    "chimeric_molecules": chimera.formed,
                    "chimeric_pairs": chimera.pairs,
                    "not_formed": chimera.not_formed,
                });
            }
            // La F, las privadas y los tramos de homocigosis son solo de los
            // individuos de `[[populations]]` (V3-HER-07).
            if column >= prepared.inbreeding.len() {
                continue;
            }
            if individual_f {
                entry["inbreeding"] = json!(prepared.inbreeding[column]);
            }
            if let Some(report) = &prepared.private {
                let copies = column * ploidy..(column + 1) * ploidy;
                entry["private"] = json!({
                    "placed_per_copy": report.placed[copies.clone()],
                    "not_placed": report.not_placed[copies.clone()].iter().sum::<u64>(),
                    "extra_carried_per_copy": report.extra_carried[copies],
                });
            }
            if let Some(runs) = prepared.runs.get(column) {
                entry["roh"] = json!({
                    "runs": runs.spans().iter().map(|(seq, start, end)| json!({
                        "sequence": input.reference.sequences[*seq].id,
                        "start": start + 1,
                        "end": end,
                    })).collect::<Vec<_>>(),
                    "bases": runs.bases(),
                    "genome_fraction": if genome == 0 { 0.0 } else { runs.bases() as f64 / genome as f64 },
                });
            }
        }
    }
    document
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **Un tracto lo alcanza cualquier tramo fijado, no solo el primero en
    /// orden de fin** (verificación de la raíz de la revisión de la versión
    /// 0.5.0). Sobre `G` y dieciséis `A`, la copia 0 lleva el SNP `11 A>G`
    /// (tramo 10..11, base 0) y la copia 1 el genotipo sin normalizar `16
    /// AA>A`, cuyo tramo empieza donde lo alinea la verdad, en la base 0. El
    /// tracto está puesto a mano en 2..4 (base 0): el primer tramo que acaba
    /// después de su inicio es el del SNP, que no llega; el de la deleción,
    /// que acaba más tarde, sí. Con los tractos que detecta el programa no se
    /// ha construido un caso así (el tracto sería la tirada entera, y el SNP
    /// ya la tocaría). Muere si solo se mira el primer tramo.
    #[test]
    fn a_tract_is_reached_by_any_fixed_span_not_only_the_first() {
        let reference = Reference {
            sequences: vec![crate::reference::Sequence {
                id: "c".to_owned(),
                bases: b"GAAAAAAAAAAAAAAAATCG".to_vec(),
            }],
        };
        let site = |pos: usize, reference: &[u8], alternate: &[u8]| crate::matrix::Site {
            seq: 0,
            pos,
            reference: reference.to_vec(),
            alternate: alternate.to_vec(),
            frequencies: Vec::new(),
        };
        let supplied = Matrix {
            sites: vec![site(10, b"A", b"G"), site(15, b"AA", b"A")],
            loci: vec![
                crate::matrix::Locus {
                    first: 0,
                    last: 1,
                    draw: Draw::Fixed(vec![1, 0].into()),
                },
                crate::matrix::Locus {
                    first: 1,
                    last: 2,
                    draw: Draw::Fixed(vec![0, 1].into()),
                },
            ],
            dropped_all_zero: 0,
        };
        let tract = Tract {
            seq: 0,
            start: 2,
            end: 4,
            motif: b"A".to_vec(),
        };
        let occupied = occupied_spans(&supplied, &[tract], &reference);
        assert_eq!(occupied, [(0, 0, 17), (0, 1, 5), (0, 10, 11)]);
    }

    /// **Caso límite 104, el aviso por volumen** (F1-LEC-01): exactamente en
    /// 3·10^10 bases estimadas no avisa y una base más, sí; sin lecturas,
    /// nunca. El producto es el de las tres cifras (cobertura, longitud e
    /// individuos). Muere si el umbral se mueve una base en cualquier
    /// sentido, si se compara con ≥ o si falta un factor.
    #[test]
    fn the_read_volume_warning_starts_just_above_the_threshold() {
        assert_eq!(read_volume_warning(Some(1.0), 30_000_000_000, 1), None);
        assert!(read_volume_warning(Some(1.0), 30_000_000_001, 1).is_some());
        assert_eq!(read_volume_warning(Some(30.0), 1_000_000, 1000), None);
        let warning = read_volume_warning(Some(30.0), 1_000_001, 1000).unwrap();
        assert!(
            warning.starts_with(
                "las lecturas sumarán unas 30000030000 bases (cobertura × longitud de la \
                 referencia × individuos), más que el umbral de 30000000000"
            ),
            "{warning}"
        );
        assert!(read_volume_warning(Some(30.0), 1_000_000, 1001).is_some());
        assert!(read_volume_warning(Some(30.000_001), 1_000_000, 1000).is_some());
        assert_eq!(read_volume_warning(None, 1_000_000_000, 100_000), None);
    }

    /// **El aviso de cero parejas** (PC-4 del responsable, 21/12/2026;
    /// caso límite 148): una secuencia de 260 pb con `insert_mean = 450` e
    /// `insert_sd = 1` (la longitud más corta con peso mide 412 pb) avisa,
    /// con la causa y las cifras; también con todas las secuencias más
    /// cortas que `insert_min`. Con cobertura 0, sin lecturas o con una
    /// secuencia en la que cabe alguna longitud con peso (412 pb), no. Es el
    /// caso en que el aviso del inserto calla. Mueren: el aviso con cobertura
    /// 0, el aviso mirando solo la primera secuencia (el caso de dos) y el
    /// aviso olvidado.
    #[test]
    fn the_zero_pairs_warning_fires_only_when_no_weighted_insert_fits() {
        let insert = InsertModel {
            mean: 450.0,
            sd: 1.0,
            min: 250,
            max: 450,
        };
        assert_eq!(shortest_insert(insert), 412);
        let warning = zero_pairs_warning(Some(insert), Some(30.0), &[260]).unwrap();
        assert_eq!(
            warning,
            "ninguna longitud del inserto cabe en ninguna secuencia de la referencia: la más \
             corta con peso mide 412 pb (insert_mean 450, insert_sd 1, truncado a [250, 450]) \
             y la secuencia más larga, 260 pb; no saldrá ninguna pareja, salvo de las copias \
             que los indels o los estructurales alarguen hasta esa longitud en una secuencia \
             de 250 pb o más; se simula igual"
        );
        assert_eq!(insert_warning(Some(insert), &[260], 0.01), None);
        // La cifra es la de la secuencia más larga, no la de la primera ni
        // la de la más corta (revisión de la entrega 15, hallazgo menor m1).
        assert!(
            zero_pairs_warning(Some(insert), Some(30.0), &[100, 411, 300])
                .unwrap()
                .contains("y la secuencia más larga, 411 pb;")
        );
        assert!(zero_pairs_warning(Some(insert), Some(0.5), &[200, 249]).is_some());
        assert_eq!(zero_pairs_warning(Some(insert), Some(0.0), &[260]), None);
        assert_eq!(zero_pairs_warning(None, None, &[260]), None);
        assert_eq!(
            zero_pairs_warning(Some(insert), Some(30.0), &[260, 412]),
            None
        );
        assert_eq!(
            zero_pairs_warning(Some(insert), Some(30.0), &[412, 260]),
            None
        );
    }

    /// **Caso límite 139, el aviso del inserto** (F1-LEC-01; PE-4 (a),
    /// 04/12/2026): compara la **media esperada** con la pedida, no la
    /// pedida con los límites. Con 40 secuencias de 500 pb y la media por
    /// omisión (350, dentro de `[250, 450]`), la esperada es 347,35, un
    /// 0,76 % menos: con el umbral del 1 % no avisa y con uno del 0,5 %, sí.
    /// Una media de 430 ± 20, también dentro de los límites, sale recortada a
    /// unos 424 (un 1,3 %) y avisa; una de 420, a unos 417 (un 0,6 %), no.
    /// Una de 570, fuera, avisa con las dos cifras. El umbral es relativo a
    /// la media pedida: con límites `[150, 1000]`, 200 ± 30 sale a 203,0 (un
    /// 1,5 %) y avisa, y con `[150, 300]`, 290 ± 10 sale a 287,3 (un 0,93 %)
    /// y no; un 1 % del centro de los límites (5,75 y 2,25 bases) lo
    /// invertiría en los dos. Mueren: comparar la pedida con los límites (el
    /// caso corto con el 0,5 % y el de 430 no avisarían), el umbral sobre el
    /// centro de los límites en vez de sobre la media pedida, y el umbral
    /// olvidado. Sin lecturas, o sin ninguna longitud que quepa, no hay
    /// aviso.
    #[test]
    fn the_insert_warning_compares_the_expected_mean_not_the_limits() {
        let insert = |mean: f64| InsertModel {
            mean,
            sd: 20.0,
            min: 250,
            max: 450,
        };
        let short = [500; 40];
        assert_eq!(insert_warning(Some(insert(350.0)), &short, 0.01), None);
        let lowered = insert_warning(Some(insert(350.0)), &short, 0.005).unwrap();
        assert!(
            lowered.starts_with(
                "la media esperada del inserto es 347.4 pb (calculada sobre las secuencias de \
                 la referencia, no sobre cada copia) y la pedida, 350 (insert_mean): se aleja \
                 de ella más de un 0.5 %"
            ),
            "{lowered}"
        );
        let long = [100_000];
        assert_eq!(insert_warning(Some(insert(350.0)), &long, 0.001), None);
        assert_eq!(insert_warning(Some(insert(420.0)), &long, 0.01), None);
        let border = insert_warning(Some(insert(430.0)), &long, 0.01).unwrap();
        assert!(
            border.starts_with("la media esperada del inserto es 424."),
            "{border}"
        );
        let mut outside = insert(570.0);
        outside.sd = 100.0;
        let warning = insert_warning(Some(outside), &long, 0.01).unwrap();
        assert!(
            warning.starts_with(
                "la media esperada del inserto es 402.7 pb (calculada sobre las secuencias de \
                 la referencia, no sobre cada copia) y la pedida, 570 (insert_mean): se aleja \
                 de ella más de un 1 %, porque el inserto es un normal redondeado y \
                 truncado a [250, 450] (insert_min, insert_max)"
            ),
            "{warning}"
        );
        assert!(warning.ends_with("se simula igual"), "{warning}");
        let wide = InsertModel {
            mean: 200.0,
            sd: 30.0,
            min: 150,
            max: 1000,
        };
        let low = insert_warning(Some(wide), &long, 0.01).unwrap();
        assert!(
            low.starts_with("la media esperada del inserto es 203.0 pb"),
            "{low}"
        );
        let narrow = InsertModel {
            mean: 290.0,
            sd: 10.0,
            min: 150,
            max: 300,
        };
        assert_eq!(insert_warning(Some(narrow), &long, 0.01), None);
        assert_eq!(insert_warning(None, &long, 0.01), None);
        assert_eq!(insert_warning(Some(outside), &[249, 100], 0.01), None);
        assert_eq!(WARN_INSERT_DEVIATION, 0.01);
    }
}
