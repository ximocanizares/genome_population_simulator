//! Utilidades de las pruebas de los fundadores (entrega 19, V2-VAL-01 a 03).
//!
//! Los fundadores los genera `gps run` con `[founders]` ([`generate_founders`]).
//! Dos guiones de Python, en `tests/founders/`, leen o simulan con msprime
//! **por su cuenta**, sin el ayudante: el lado de msprime del juez de
//! identidad (`partitions.py`) y las secuencias de referencia de los
//! estadísticos sin fórmula (`reference.py`). Se ejecutan con el mismo
//! intérprete que el ayudante, el del entorno fijado por
//! `helper/environment.py.lock` que prepara uv
//! ([`genome_population_simulator::helper::resolve_python`]), así que sus
//! versiones de Python, msprime, tskit, demes y numpy son las del bloqueo. Si
//! falta uv o no puede preparar el entorno, las pruebas **fallan**: no se
//! saltan (sección 12 de la especificación de la versión 2).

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
/// genealogías, un `<secuencia>.trees` por secuencia, y `scenario.json`.
pub struct Generated {
    pub truth: PathBuf,
    pub trees: PathBuf,
    pub scenario: PathBuf,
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
    let sequences: Vec<String> = case
        .sequence_ids()
        .iter()
        .map(|id| format!("{{ id = \"{id}\", length = {} }}", case.length))
        .collect();
    format!(
        "seed = \"{:064x}\"\nploidy = {}\n\
         [reference]\nsequences = [{}]\n\
         [[populations]]\nid = \"P\"\nsize = {}\n\
         [founders]\nmodel = \"model.yaml\"\nsnp_rate = {:e}\nrecombination_rate = {:e}\n\
         [founders.parameters]\nN = {}\n\
         [output]\ntrees = true\n{extra}",
        case.seed,
        case.ploidy,
        sequences.join(", "),
        case.individuals,
        case.snp_rate,
        case.recombination_rate,
        case.population_size,
    )
}

/// **El único punto de generación de las pruebas de los fundadores**: escribe
/// en `dir/input` el modelo demes ([`CONSTANT_MODEL`]) y `config.toml`
/// ([`founders_config`]), ejecuta `gps run --no-reads` con `[founders]` y
/// `[output] trees = true`, y devuelve la verdad y el directorio de las
/// genealogías de la salida. El juez de identidad lee de la procedencia de
/// cada `.trees` la semilla de `sim_ancestry` y la de `sim_mutations`.
pub fn generate_founders(case: &FoundersCase, dir: &Path) -> Generated {
    let input = dir.join("input");
    fs::create_dir_all(&input).unwrap();
    fs::write(input.join("model.yaml"), CONSTANT_MODEL).unwrap();
    fs::write(input.join("config.toml"), founders_config(case, "")).unwrap();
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
    }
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
