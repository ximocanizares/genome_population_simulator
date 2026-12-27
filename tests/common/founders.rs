//! Utilidades de las pruebas de los fundadores (entregas 19 y 20, V2-VAL-01 a
//! 03).
//!
//! Los fundadores los genera `gps run` con `[founders]` ([`generate_founders`]).
//! Tres guiones de Python, en `tests/founders/`, leen o simulan con msprime
//! **por su cuenta**, sin el ayudante: el lado de msprime del juez de
//! identidad (`partitions.py`), las secuencias de referencia de los
//! estadísticos sin fórmula (`reference.py`) y los puntos de corte de las
//! genealogías, para el mapa de recombinación (`breakpoints.py`). Se ejecutan con el mismo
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

use genome_population_simulator::helper::{Interpreter, resolve_python};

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
