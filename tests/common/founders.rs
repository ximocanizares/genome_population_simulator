//! Utilidades de las pruebas de los fundadores (entregas 19 y 20, V2-VAL-01 a
//! 03).
//!
//! Los fundadores los genera `gps run` con `[founders]` ([`generate_founders`]).
//! Los guiones de Python de `tests/founders/` leen o simulan con msprime
//! **por su cuenta**, sin el ayudante: el lado de msprime del juez de
//! identidad (`partitions.py`), las secuencias de referencia de los
//! estadísticos sin fórmula (`reference.py`), los puntos de corte de las
//! genealogías, para el mapa de recombinación (`breakpoints.py`), los
//! microsatélites (`repeats.py`) y el pedigrí de autofecundaciones
//! (`selfing.py`). Se ejecutan con el mismo
//! intérprete que el ayudante, el del entorno fijado por
//! `helper/environment.py.lock` que prepara uv
//! ([`genome_population_simulator::helper::resolve_python`]), así que sus
//! versiones de Python, msprime, tskit, demes y numpy son las del bloqueo. Si
//! falta uv o no puede preparar el entorno, las pruebas **fallan**: no se
//! saltan (sección 12 de la especificación de la versión 2).

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;

use genome_population_simulator::cross::{Segments, SequenceRates};
use genome_population_simulator::founders::{homozygous_runs, selfed_copies};
use genome_population_simulator::helper::{Interpreter, resolve_python};
use genome_population_simulator::rng::RootSeed;
use serde_json::Value;

use super::{gps, read_gz};

/// El intérprete del entorno fijado del ayudante, preparado una vez por
/// proceso de pruebas con el mismo mecanismo que `gps run` (uv y el
/// directorio estable por omisión).
pub fn locked_python() -> &'static Path {
    static PYTHON: OnceLock<PathBuf> = OnceLock::new();
    PYTHON.get_or_init(|| {
        let interpreter = Interpreter::uv().unwrap_or_else(|e| panic!("{e}"));
        resolve_python(&interpreter).unwrap_or_else(|e| {
            panic!(
                "no se pudo preparar el entorno de Python con uv ({e}): las pruebas de los \
                 fundadores lo necesitan y no se saltan; instala uv 0.9.30 o posterior \
                 (https://docs.astral.sh/uv/)"
            )
        })
    })
}

/// Ejecuta un guion de `tests/founders/` con el intérprete del entorno fijado
/// ([`locked_python`]) y `-I`, y devuelve su salida estándar. Falla, con lo
/// que el guion escribió en `stderr`, si el guion acaba mal.
pub fn python(script: &str, args: &[String]) -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/founders")
        .join(script);
    let output = Command::new(locked_python())
        .arg("-I")
        .arg(&path)
        .args(args)
        .output()
        .unwrap_or_else(|error| panic!("no se pudo ejecutar Python ({error})"));
    assert!(
        output.status.success(),
        "{script} falló: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).expect("UTF-8 output")
}

/// Un escenario de fundadores: una población de tamaño constante `N`
/// (tamaño efectivo, en individuos), sin autofecundación, con `sequences`
/// secuencias de `length` bases.
#[derive(Clone, Debug)]
pub struct FoundersCase {
    pub ploidy: u8,
    pub individuals: usize,
    pub population_size: f64,
    pub snp_rate: f64,
    pub recombination_rate: f64,
    pub sequences: usize,
    pub length: usize,
    pub seed: u64,
}

impl FoundersCase {
    /// Número de copias del escenario.
    pub fn copies(&self) -> usize {
        self.individuals * usize::from(self.ploidy)
    }

    /// Diversidad esperada por base, θ = 2 · ploidía · N · μ (V2-FUN-05).
    pub fn theta(&self) -> f64 {
        2.0 * f64::from(self.ploidy) * self.population_size * self.snp_rate
    }

    /// Los identificadores de sus secuencias: `chr1`, `chr2`…
    pub fn sequence_ids(&self) -> Vec<String> {
        (1..=self.sequences).map(|i| format!("chr{i}")).collect()
    }

    fn arguments(&self) -> Vec<String> {
        vec![
            format!("--ploidy={}", self.ploidy),
            format!("--individuals={}", self.individuals),
            format!("--population-size={}", self.population_size),
            format!("--snp-rate={}", self.snp_rate),
            format!("--recombination-rate={}", self.recombination_rate),
            format!("--sequences={}", self.sequences),
            format!("--length={}", self.length),
        ]
    }
}

/// Lo que deja la generación: la verdad de gps, el directorio de las
/// genealogías, un `<secuencia>.trees` por secuencia, `scenario.json` y lo
/// que gps escribió en `stderr` (los avisos).
pub struct Generated {
    pub truth: PathBuf,
    pub trees: PathBuf,
    pub scenario: PathBuf,
    pub stderr: String,
}

/// El fichero demes de una población `P` de tamaño constante `N`, con el
/// tamaño como hueco (V2-FUN-06), para que el camino de los huecos también se
/// ejercite.
pub const CONSTANT_MODEL: &str = "\
time_units: generations
demes:
  - name: P
    epochs:
      - start_size: {{N}}
";

/// La configuración de `gps run` de un caso: una referencia simulada de
/// `case.sequences` secuencias de `case.length` bases (sin N), una población
/// `P` con `case.individuals` individuos, `[founders]` con el modelo
/// `model.yaml` ([`CONSTANT_MODEL`]) y la genealogía. `extra` se añade al
/// final (secciones de más, como `[snvs]`).
pub fn founders_config(case: &FoundersCase, extra: &str) -> String {
    populations_config(
        case,
        &[("P", case.individuals)],
        &format!("N = {}", case.population_size),
        extra,
    )
}

/// Como [`founders_config`], con varias poblaciones muestreadas (V2-FUN-03,
/// entrega 20): una `[[populations]]` por elemento de `populations`, en su
/// orden, con el deme que nombra y su número de individuos (cuya suma debe
/// ser `case.individuals`). `parameters` son las líneas de
/// `[founders.parameters]` (vacío si el modelo no tiene huecos);
/// `case.population_size` no se usa.
pub fn populations_config(
    case: &FoundersCase,
    populations: &[(&str, usize)],
    parameters: &str,
    extra: &str,
) -> String {
    assert_eq!(
        populations.iter().map(|(_, n)| n).sum::<usize>(),
        case.individuals,
        "los individuos de las poblaciones son los del caso"
    );
    let sequences: Vec<String> = case
        .sequence_ids()
        .iter()
        .map(|id| format!("{{ id = \"{id}\", length = {} }}", case.length))
        .collect();
    let blocks: String = populations
        .iter()
        .map(|(deme, size)| format!("[[populations]]\nid = \"{deme}\"\nsize = {size}\n"))
        .collect();
    let parameters = if parameters.is_empty() {
        String::new()
    } else {
        format!("[founders.parameters]\n{parameters}\n")
    };
    format!(
        "seed = \"{:064x}\"\nploidy = {}\n\
         [reference]\nsequences = [{}]\n\
         {blocks}\
         [founders]\nmodel = \"model.yaml\"\nsnp_rate = {:e}\nrecombination_rate = {:e}\n\
         {parameters}\
         [output]\ntrees = true\n{extra}",
        case.seed,
        case.ploidy,
        sequences.join(", "),
        case.snp_rate,
        case.recombination_rate,
    )
}

/// **El único punto de generación de las pruebas de los fundadores**: escribe
/// en `dir/input` el modelo demes ([`CONSTANT_MODEL`]) y `config.toml`
/// ([`founders_config`]), ejecuta `gps run --no-reads` con `[founders]` y
/// `[output] trees = true`, y devuelve la verdad y el directorio de las
/// genealogías de la salida. El juez de identidad lee de la procedencia de
/// cada `.trees` la semilla de `sim_ancestry` y la de `sim_mutations`.
pub fn generate_founders(case: &FoundersCase, dir: &Path) -> Generated {
    generate_with(CONSTANT_MODEL, &founders_config(case, ""), dir)
}

/// Como [`generate_founders`], con el modelo demes `model` y la
/// configuración `config` dados (por ejemplo, de [`populations_config`]).
pub fn generate_with(model: &str, config: &str, dir: &Path) -> Generated {
    generate_with_files(model, config, &[], dir)
}

/// Como [`generate_with`], con más ficheros de entrada junto a la
/// configuración: `(nombre, texto)`, por ejemplo un mapa de recombinación.
pub fn generate_with_files(
    model: &str,
    config: &str,
    files: &[(&str, &str)],
    dir: &Path,
) -> Generated {
    let input = dir.join("input");
    fs::create_dir_all(&input).unwrap();
    for (name, text) in files {
        fs::write(input.join(name), text).unwrap();
    }
    fs::write(input.join("model.yaml"), model).unwrap();
    fs::write(input.join("config.toml"), config).unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        input.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--no-reads",
    ]);
    assert!(
        result.status.success(),
        "gps run failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    Generated {
        truth: out.join("truth.vcf.gz"),
        trees: out.join("trees"),
        scenario: out.join("scenario.json"),
        stderr: String::from_utf8_lossy(&result.stderr).into_owned(),
    }
}

/// La configuración `config` (de [`founders_config`] o
/// [`populations_config`]) con el mapa de recombinación `mapa.txt` en vez de
/// la tasa uniforme (V2-REC-02).
pub fn with_map(config: &str) -> String {
    let line = config
        .lines()
        .find(|line| line.starts_with("recombination_rate = "))
        .expect("the configuration has a uniform rate");
    config.replace(line, "recombination_map = \"mapa.txt\"")
}

/// La configuración `config` (de [`founders_config`] o
/// [`populations_config`]) con `[founders] selfing = <rate>`, la tasa de
/// autofecundación (V2-FUN-01, entrega 21), detrás de la recombinación.
pub fn with_selfing(config: &str, rate: f64) -> String {
    let line = config
        .lines()
        .find(|line| {
            line.starts_with("recombination_rate = ") || line.starts_with("recombination_map = ")
        })
        .expect("the configuration has a recombination");
    config.replacen(line, &format!("{line}\nselfing = {rate:?}"), 1)
}

/// La configuración `config` (de [`with_selfing`]) con `[founders]
/// selfing_recombination_rate = <rate>`, la tasa de las meiosis de la
/// autofecundación (V3-AUT-09).
pub fn with_selfing_recombination(config: &str, rate: f64) -> String {
    let line = config
        .lines()
        .find(|line| line.starts_with("selfing = "))
        .expect("the configuration has a selfing rate");
    config.replacen(
        line,
        &format!("{line}\nselfing_recombination_rate = {rate:e}"),
        1,
    )
}

/// Los puntos de corte de cada genealogía del directorio `trees`, por
/// nombre de secuencia (`tests/founders/breakpoints.py`): las posiciones de
/// msprime (base 0) donde cambia el árbol, sin el 0 ni el final.
pub fn breakpoints(trees: &Path) -> BTreeMap<String, Vec<u64>> {
    python("breakpoints.py", &[trees.display().to_string()])
        .lines()
        .map(|line| {
            let mut fields = line.split('\t');
            let name = fields.next().unwrap().to_owned();
            let _length = fields.next().unwrap();
            let cuts = fields
                .next()
                .unwrap_or("")
                .split_whitespace()
                .map(|cut| cut.parse().unwrap())
                .collect();
            (name, cuts)
        })
        .collect()
}

/// Un sitio: su posición (base 1), el número de alelos alternativos de su
/// registro y el alelo de cada copia (0, el de referencia; 1 a 3, los
/// alternativos en el orden del registro).
#[derive(Clone, Debug)]
pub struct Site {
    pub position: usize,
    pub alternates: usize,
    pub alleles: Vec<u8>,
}

/// Los sitios de una secuencia, en orden de posición.
#[derive(Clone, Debug)]
pub struct Sequence {
    pub name: String,
    pub sites: Vec<Site>,
}

/// La verdad de gps como sitios por secuencia, con las copias en el orden
/// de las columnas (individuo a individuo, copia a copia). Exige `GT`
/// faseado con `ploidy` alelos y un registro por posición, como la verdad de
/// los fundadores, que solo lleva SNP.
pub fn read_truth(path: &Path, ploidy: u8) -> Vec<Sequence> {
    let text = read_gz(path);
    let mut sequences: Vec<Sequence> = Vec::new();
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        assert_eq!(fields[8], "GT", "{line}");
        assert_eq!(fields[3].len(), 1, "solo SNP: {line}");
        let alternates = fields[4].split(',').count();
        let mut alleles = Vec::new();
        for genotype in &fields[9..] {
            let copies: Vec<&str> = genotype.split('|').collect();
            assert_eq!(copies.len(), usize::from(ploidy), "{genotype}");
            for copy in copies {
                let allele: u8 = copy.parse().unwrap();
                assert!(usize::from(allele) <= alternates, "{line}");
                alleles.push(allele);
            }
        }
        let site = Site {
            position: fields[1].parse().unwrap(),
            alternates,
            alleles,
        };
        match sequences.last_mut() {
            Some(sequence) if sequence.name == fields[0] => {
                assert!(site.position > sequence.sites.last().unwrap().position);
                sequence.sites.push(site);
            }
            _ => sequences.push(Sequence {
                name: fields[0].to_owned(),
                sites: vec![site],
            }),
        }
    }
    sequences
}

/// Secuencias de referencia simuladas directamente con msprime, con los
/// parámetros por secuencia de `case` y `sequences` secuencias
/// (`tests/founders/reference.py`).
pub fn reference_sequences(case: &FoundersCase, sequences: usize, seed: u64) -> Vec<Sequence> {
    let mut args = case.arguments();
    args.retain(|arg| !arg.starts_with("--sequences="));
    args.push(format!("--sequences={sequences}"));
    args.push(format!("--seed={seed}"));
    let text = python("reference.py", &args);
    let mut out: Vec<Sequence> = Vec::new();
    for line in text.lines() {
        let mut fields = line.split('\t');
        let name = fields.next().unwrap();
        let position = fields.next().unwrap().parse().unwrap();
        let alleles: Vec<u8> = fields.next().unwrap().bytes().map(|b| b - b'0').collect();
        let alternates = usize::from(*alleles.iter().max().unwrap());
        if out.last().is_none_or(|s| s.name != name) {
            out.push(Sequence {
                name: name.to_owned(),
                sites: Vec::new(),
            });
        }
        out.last_mut().unwrap().sites.push(Site {
            position,
            alternates,
            alleles,
        });
    }
    out
}

/// La configuración `config` (de [`founders_config`] o
/// [`populations_config`]) con `[founders] indel_rate` y `structural_rate`,
/// las tasas que dan *indels* y estructurales en la genealogía (entrega 22,
/// V2-MUT-04/05), detrás de `snp_rate`; y, si `structural` no está vacío,
/// con una sección `[founders.structural]` de esas líneas al final.
pub fn with_conversion(
    config: &str,
    indel_rate: f64,
    structural_rate: f64,
    structural: &str,
) -> String {
    let line = config
        .lines()
        .find(|line| line.starts_with("snp_rate = "))
        .expect("the configuration has a SNP rate");
    let mut config = config.replacen(
        line,
        &format!("{line}\nindel_rate = {indel_rate:e}\nstructural_rate = {structural_rate:e}"),
        1,
    );
    if !structural.is_empty() {
        if !config.ends_with('\n') {
            config.push('\n');
        }
        config.push_str(&format!("[founders.structural]\n{structural}\n"));
    }
    config
}

/// La configuración `config` (de [`founders_config`] o
/// [`populations_config`]) con `[founders] microsatellite_rate = <rate>`
/// detrás de `snp_rate` y una sección `[microsatellites]` al final con las
/// líneas `section` (entrega 23).
pub fn with_microsatellites(config: &str, rate: f64, section: &str) -> String {
    let line = config
        .lines()
        .find(|line| line.starts_with("snp_rate = "))
        .expect("the configuration has a SNP rate");
    let mut config = config.replacen(line, &format!("{line}\nmicrosatellite_rate = {rate:e}"), 1);
    if !config.ends_with('\n') {
        config.push('\n');
    }
    config.push_str(&format!("[microsatellites]\n{section}\n"));
    config
}

/// Un tracto de una genealogía, como lo lee `tests/founders/repeats.py` de
/// la procedencia del `.trees`: su posición de msprime (base 0, la de su
/// primera base), las repeticiones del antepasado, el máximo, la tasa y la
/// semilla de su llamada, y las repeticiones de cada copia.
#[derive(Clone, Debug)]
pub struct TreeTract {
    pub name: String,
    pub position: usize,
    pub ancestral: u32,
    pub maximum: u32,
    pub rate: f64,
    pub seed: u64,
    pub values: Vec<u32>,
}

/// Lo que `repeats.py` lee de las genealogías de un directorio: los
/// tractos, los tramos de tasa 0 de la llamada con alelos infinitos (la
/// máscara) y la posición de cada sitio que no es de un tracto.
#[derive(Clone, Debug, Default)]
pub struct RepeatsSide {
    pub tracts: Vec<TreeTract>,
    pub masked: Vec<(String, usize, usize)>,
    pub sites: Vec<(String, usize)>,
    /// Por secuencia, las mutaciones de los tractos que cambian el número
    /// de repeticiones y todas las de los tractos (silenciosas incluidas).
    pub mutations: Vec<(String, u64, u64)>,
}

pub fn repeats_side(trees: &Path) -> RepeatsSide {
    let mut side = RepeatsSide::default();
    for line in python("repeats.py", &[trees.display().to_string()]).lines() {
        if let Some(rest) = line.strip_prefix("#masked ") {
            let fields: Vec<&str> = rest.split(' ').collect();
            side.masked.push((
                fields[0].to_owned(),
                fields[1].parse().unwrap(),
                fields[2].parse().unwrap(),
            ));
            continue;
        }
        if let Some(rest) = line.strip_prefix("#mutations ") {
            let fields: Vec<&str> = rest.split(' ').collect();
            side.mutations.push((
                fields[0].to_owned(),
                fields[1].parse().unwrap(),
                fields[2].parse().unwrap(),
            ));
            continue;
        }
        if let Some(rest) = line.strip_prefix("#site ") {
            let fields: Vec<&str> = rest.split(' ').collect();
            side.sites
                .push((fields[0].to_owned(), fields[1].parse().unwrap()));
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        side.tracts.push(TreeTract {
            name: fields[0].to_owned(),
            position: fields[1].parse().unwrap(),
            ancestral: fields[2].parse().unwrap(),
            maximum: fields[3].parse().unwrap(),
            rate: fields[4].parse().unwrap(),
            seed: fields[5].parse().unwrap(),
            values: fields[6].split(',').map(|v| v.parse().unwrap()).collect(),
        });
    }
    side
}

/// Un registro de microsatélite de la verdad (`RUS` en `INFO`): su
/// secuencia, la posición de su base de anclaje (base 1), su motivo, el
/// tracto de la referencia y los alternativos sin el ancla, y el alelo de
/// cada copia (0, la referencia; `k`, el alternativo `k`; `None`, `*`).
#[derive(Clone, Debug)]
pub struct RepeatRecord {
    pub name: String,
    pub anchor: usize,
    pub motif: Vec<u8>,
    pub reference: Vec<u8>,
    pub alternates: Vec<Vec<u8>>,
    pub alleles: Vec<Option<usize>>,
}

impl RepeatRecord {
    /// Las repeticiones de la tirada que muta en la copia `copy`, si el
    /// tracto tiene `ancestral` en la referencia: las de la referencia más
    /// lo que el alelo de la copia gana o pierde, en motivos enteros; `None`
    /// con `*`.
    pub fn units(&self, copy: usize, ancestral: u32) -> Option<i64> {
        let allele = self.alleles[copy]?;
        let bases = if allele == 0 {
            &self.reference
        } else {
            &self.alternates[allele - 1]
        };
        let difference = bases.len() as i64 - self.reference.len() as i64;
        let period = self.motif.len() as i64;
        assert_eq!(difference % period, 0, "{self:?}");
        Some(i64::from(ancestral) + difference / period)
    }
}

/// Los registros de microsatélite de la verdad, con `GT` faseado de
/// `ploidy` alelos.
pub fn read_repeat_records(truth: &Path, ploidy: u8) -> Vec<RepeatRecord> {
    let text = read_gz(truth);
    let mut records = Vec::new();
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let Some(motif) = fields[7]
            .split(';')
            .find_map(|entry| entry.strip_prefix("RUS="))
            .map(|value| value.split(',').next().unwrap().as_bytes().to_vec())
        else {
            continue;
        };
        let reference = fields[3].as_bytes()[1..].to_vec();
        let alternates = fields[4]
            .split(',')
            .map(|alt| alt.as_bytes()[1..].to_vec())
            .collect();
        let mut alleles = Vec::new();
        for genotype in &fields[9..] {
            let copies: Vec<&str> = genotype.split('|').collect();
            assert_eq!(copies.len(), usize::from(ploidy), "{genotype}");
            alleles.extend(
                copies
                    .iter()
                    .map(|copy| (*copy != "*").then(|| copy.parse().unwrap())),
            );
        }
        records.push(RepeatRecord {
            name: fields[0].to_owned(),
            anchor: fields[1].parse().unwrap(),
            motif,
            reference,
            alternates,
            alleles,
        });
    }
    records
}

/// Cada registro de la verdad como `(secuencia, primera base, última base,
/// es microsatélite)`, en base 1 y con el ancla: las bases de `REF`.
pub fn record_spans(truth: &Path) -> Vec<(String, usize, usize, bool)> {
    read_gz(truth)
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let position: usize = fields[1].parse().unwrap();
            (
                fields[0].to_owned(),
                position,
                position + fields[3].len() - 1,
                fields[7].contains("RUS="),
            )
        })
        .collect()
}

/// Lo que `scenario.json` anota de la autofecundación de un individuo
/// (V3-AUT-04).
#[derive(Clone, Debug, PartialEq)]
pub struct SelfedIndividual {
    pub id: String,
    pub generations: u64,
    /// Los tramos homocigotos: secuencia, primera y última base (base 1, fin
    /// incluido).
    pub runs: Vec<(String, usize, usize)>,
}

impl SelfedIndividual {
    /// Si la base `position` (base 1) de `sequence` cae en un tramo.
    pub fn homozygous_at(&self, sequence: &str, position: usize) -> bool {
        self.runs
            .iter()
            .any(|(name, start, end)| name == sequence && (*start..=*end).contains(&position))
    }

    /// Las bases de `sequence` en algún tramo.
    pub fn bases_in(&self, sequence: &str) -> usize {
        self.runs
            .iter()
            .filter(|(name, ..)| name == sequence)
            .map(|(_, start, end)| end - start + 1)
            .sum()
    }

    /// Cuántas secuencias de `lengths` tienen algún tramo que no las cubre
    /// enteras: las secuencias «a medias», que la versión 2 no daba.
    pub fn partial_sequences(&self, lengths: &[(String, usize)]) -> usize {
        lengths
            .iter()
            .filter(|(name, length)| (1..*length).contains(&self.bases_in(name)))
            .count()
    }
}

/// Los individuos de `founders.selfing.individuals` de un `scenario.json`, en
/// su orden, tras comprobar la forma de V3-AUT-04 en cada uno contra
/// `lengths`, las secuencias de la referencia y su longitud, en orden: las
/// claves justas; los tramos dentro de su secuencia, en orden y separados por
/// al menos una base; `bases`, la suma, y `genome_fraction`, su parte de la
/// referencia; y ningún tramo con T = 0.
pub fn selfed_individuals(scenario: &Value, lengths: &[(String, usize)]) -> Vec<SelfedIndividual> {
    let genome: usize = lengths.iter().map(|(_, length)| length).sum();
    let number = |value: &Value| usize::try_from(value.as_u64().unwrap()).unwrap();
    scenario["founders"]["selfing"]["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|individual| {
            let keys: Vec<&String> = individual.as_object().unwrap().keys().collect();
            assert_eq!(
                keys.iter()
                    .map(|k| k.as_str())
                    .collect::<std::collections::BTreeSet<_>>(),
                ["id", "generations", "runs", "bases", "genome_fraction"].into(),
                "{individual}"
            );
            let runs: Vec<(String, usize, usize)> = individual["runs"]
                .as_array()
                .unwrap()
                .iter()
                .map(|run| {
                    assert_eq!(run.as_object().unwrap().len(), 3, "{run}");
                    (
                        run["sequence"].as_str().unwrap().to_owned(),
                        number(&run["start"]),
                        number(&run["end"]),
                    )
                })
                .collect();
            let order = |name: &str| lengths.iter().position(|(id, _)| id == name).unwrap();
            for (name, start, end) in &runs {
                assert!(
                    1 <= *start && start <= end && *end <= lengths[order(name)].1,
                    "{individual}"
                );
            }
            for pair in runs.windows(2) {
                let (a, b) = (&pair[0], &pair[1]);
                assert!(
                    order(&a.0) < order(&b.0) || (a.0 == b.0 && a.2 + 1 < b.1),
                    "{individual}"
                );
            }
            let bases: usize = runs.iter().map(|(_, start, end)| end - start + 1).sum();
            assert_eq!(number(&individual["bases"]), bases, "{individual}");
            let fraction = individual["genome_fraction"].as_f64().unwrap();
            assert!(
                (fraction - bases as f64 / genome as f64).abs() < 1e-12,
                "{individual}"
            );
            let generations = individual["generations"].as_u64().unwrap();
            assert!(generations > 0 || runs.is_empty(), "{individual}");
            SelfedIndividual {
                id: individual["id"].as_str().unwrap().to_owned(),
                generations,
                runs,
            }
        })
        .collect()
}

impl FoundersCase {
    /// Las secuencias del caso y su longitud, en orden.
    pub fn lengths(&self) -> Vec<(String, usize)> {
        self.sequence_ids()
            .into_iter()
            .map(|id| (id, self.length))
            .collect()
    }
}

/// Las copias de cada individuo de un caso con tasa uniforme, como tramos de
/// las dos de su antepasado, **calculadas con la función de gps**
/// ([`selfed_copies`]) y la T de `scenario.json`; exige que sus tramos
/// homocigotos sean los publicados. `scenario.json` no dice de qué copia del
/// antepasado viene cada base, y los jueces de la conversión y de los
/// microsatélites lo necesitan para saber qué alelos tiene que llevar cada
/// copia. Que esos tramos son los de la verdad lo comprueba, sin esta
/// función, el juez de identidad de `tests/founders_identity.rs`
/// (V3-VAL-20), y que su distribución es la debida, `tests/founders_selfing.rs`.
pub fn selfed_copies_of(case: &FoundersCase, scenario: &Value) -> Vec<[Segments; 2]> {
    let seed = RootSeed::parse(&format!("{:064x}", case.seed)).unwrap();
    let lengths = case.lengths();
    let rates = vec![SequenceRates::Uniform(case.recombination_rate); lengths.len()];
    selfed_individuals(scenario, &lengths)
        .iter()
        .map(|individual| {
            let copies = selfed_copies(
                seed,
                &individual.id,
                individual.generations,
                &lengths,
                &rates,
            )
            .unwrap();
            let runs: Vec<(String, usize, usize)> = homozygous_runs(&copies)
                .into_iter()
                .map(|(seq, start, end)| (lengths[seq].0.clone(), start + 1, end))
                .collect();
            assert_eq!(runs, individual.runs, "{}", individual.id);
            copies
        })
        .collect()
}
