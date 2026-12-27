//! El ayudante de Python que genera los fundadores con msprime (V2-AYU-01 a
//! V2-AYU-05): la petición, las semillas, el lanzamiento y la lectura de su
//! binario.
//!
//! El contrato completo (petición, entorno, binario y errores) está en
//! `design/formato-ayudante-version-2.md`. Este módulo no conoce la
//! configuración: recibe una [`HelperRequest`] ya construida y devuelve, por
//! secuencia, los sitios con el alelo de cada copia. Convertirlos en alelos de
//! gps es de quien lo llama.

use std::fs::{self, File};
use std::io::{BufReader, ErrorKind, Read};
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};

use serde::{Deserialize, Serialize};

use crate::rng::{RootSeed, WordSource, uniform_below};

/// El guion del ayudante, dentro del binario de gps.
pub const HELPER_SOURCE: &str = include_str!("../helper/founders_helper.py");
/// El guion PEP 723 del entorno del ayudante: su cabecera fija el entorno y
/// su código solo escribe la ruta del intérprete.
pub const ENVIRONMENT_SCRIPT: &str = include_str!("../helper/environment.py");
/// El bloqueo de ese entorno: versión y huella de cada paquete.
pub const ENVIRONMENT_LOCK: &str = include_str!("../helper/environment.py.lock");

/// La versión mínima de uv (sección 1 del formato): la primera que sabe
/// descargar CPython 3.13.12.
pub const MIN_UV_VERSION: (u64, u64, u64) = (0, 9, 30);

/// Versión de la petición: la 2 trae el mapa de recombinación (entrega 20).
const REQUEST_FORMAT: u32 = 2;
/// Versión del binario.
const OUTPUT_FORMAT: u32 = 1;
const MAGIC: &[u8; 8] = b"GPSFOUND";
const BLOCK_TAG: &[u8; 4] = b"GSEQ";
const TRAILER: &[u8; 8] = b"GPSFEND!";
const HELPER_FILE: &str = "founders_helper.py";
const REQUEST_FILE: &str = "request.json";
const OUTPUT_FILE: &str = "founders.bin";
const ENVIRONMENT_FILE: &str = "environment.py";
const LOCK_FILE: &str = "environment.py.lock";
/// Ámbito de las semillas de msprime (V2-LOT-02).
const SEED_SCOPE: &str = "founders_msprime";

/// Los individuos que se muestrean de un deme en el presente (V2-FUN-03).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DemeSample {
    pub deme: String,
    pub individuals: u64,
}

/// Las semillas de msprime de una secuencia: de 1 a 2³² − 1.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MsprimeSeeds {
    pub ancestry: u32,
    pub mutations: u32,
}

/// Los tramos de recombinación de una secuencia, ya convertidos (V2-REC-02,
/// V2-AYU-04): el inicio de cada tramo en coordenadas de msprime (desde 0,
/// estrictamente creciente y menor que la longitud) y su tasa por base y
/// generación. El último tramo llega hasta el final de la secuencia.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct RateSegments {
    pub positions: Vec<u64>,
    pub rates: Vec<f64>,
}

/// Una secuencia de la referencia, tal como la recibe el ayudante.
#[derive(Clone, Debug, PartialEq)]
pub struct SequenceRequest {
    pub id: String,
    pub length: u64,
    pub seeds: MsprimeSeeds,
    /// Dónde escribir su `.trees` (V2-SAL-02), si se pide. Una ruta relativa
    /// lo es al directorio actual de gps, no al de trabajo del ayudante.
    pub trees: Option<PathBuf>,
    /// Sus tramos del mapa de recombinación; `None` con la tasa uniforme de
    /// [`HelperRequest::recombination_rate`]. Exactamente una de las dos
    /// formas, en todas las secuencias.
    pub recombination_map: Option<RateSegments>,
}

/// Todo lo que el ayudante necesita (V2-AYU-04).
#[derive(Clone, Debug, PartialEq)]
pub struct HelperRequest {
    /// El modelo demes ya rellenado (V2-FUN-06).
    pub model: String,
    pub ploidy: u8,
    /// En el orden de los individuos de gps.
    pub samples: Vec<DemeSample>,
    /// La tasa total que recibe msprime (V2-MUT-01).
    pub mutation_rate: f64,
    /// La tasa uniforme (V2-REC-01); `None` con un mapa, que lleva cada
    /// secuencia en [`SequenceRequest::recombination_map`].
    pub recombination_rate: Option<f64>,
    pub sequences: Vec<SequenceRequest>,
}

impl HelperRequest {
    /// Copias del escenario: individuos por ploidía.
    #[must_use]
    pub fn copies(&self) -> u64 {
        self.samples
            .iter()
            .map(|sample| sample.individuals)
            .sum::<u64>()
            * u64::from(self.ploidy)
    }
}

/// Las semillas de msprime de la secuencia `sequence_id` (V2-LOT-02): una
/// por etapa, del ámbito `founders_msprime` con la identidad de la secuencia
/// como componente, de modo que añadir una secuencia no cambia las demás.
#[must_use]
pub fn msprime_seeds(root: RootSeed, sequence_id: &str) -> MsprimeSeeds {
    MsprimeSeeds {
        ancestry: msprime_seed(root, sequence_id, "ancestry"),
        mutations: msprime_seed(root, sequence_id, "mutations"),
    }
}

/// Una semilla uniforme de 1 a 2³² − 1 de la etapa `stage` de una secuencia.
/// La entrega 23 la usará también para cada llamada de microsatélites.
#[must_use]
pub fn msprime_seed(root: RootSeed, sequence_id: &str, stage: &str) -> u32 {
    seed_from(&mut root.stream(SEED_SCOPE, &[sequence_id, stage]))
}

/// Uniforme de 1 a 2³² − 1: msprime rechaza el 0 y lo que no cabe en 32 bits.
fn seed_from(rng: &mut impl WordSource) -> u32 {
    let drawn = uniform_below(rng, u64::from(u32::MAX)) + 1;
    u32::try_from(drawn).expect("a value from 1 to 2^32 - 1 fits in u32")
}

/// Con qué intérprete se ejecuta el ayudante.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Interpreter {
    /// Por omisión (V2-AYU-01): el entorno fijado, preparado por uv.
    /// `cache_dir` es el directorio estable donde gps deja la cabecera del
    /// entorno y su bloqueo (sección 1 del formato).
    Uv {
        executable: PathBuf,
        cache_dir: PathBuf,
    },
    /// La clave `python` de `[founders]` (V2-AYU-02).
    Python(PathBuf),
}

impl Interpreter {
    /// uv del camino de búsqueda, con el directorio estable por omisión:
    /// `$XDG_CACHE_HOME/gps`, o `$HOME/.cache/gps`.
    pub fn uv() -> Result<Self, String> {
        let base = std::env::var_os("XDG_CACHE_HOME")
            .map(PathBuf::from)
            .filter(|path| path.is_absolute())
            .or_else(|| {
                std::env::var_os("HOME")
                    .map(PathBuf::from)
                    .filter(|path| path.is_absolute())
                    .map(|home| home.join(".cache"))
            })
            .ok_or_else(|| {
                "no se puede ejecutar el ayudante con uv: ni XDG_CACHE_HOME ni HOME dan un \
                 directorio donde guardar su entorno; da la clave python de [founders]"
                    .to_string()
            })?;
        Ok(Self::Uv {
            executable: PathBuf::from("uv"),
            cache_dir: base.join("gps"),
        })
    }
}

/// Lo que deja una ejecución del ayudante que terminó bien.
#[derive(Clone, Debug)]
pub struct HelperRun {
    /// El binario, dentro del directorio de trabajo.
    pub output: PathBuf,
    /// Lo que el ayudante escribió en `stderr` (avisos): quien llama lo
    /// reenvía a su propio `stderr`.
    pub stderr: String,
}

#[derive(Serialize)]
struct RequestJson<'a> {
    format: u32,
    model: &'a str,
    ploidy: u8,
    samples: Vec<SampleJson<'a>>,
    mutation_rate: f64,
    recombination_rate: Option<f64>,
    sequences: Vec<SequenceJson<'a>>,
    output: &'a str,
}

#[derive(Serialize)]
struct SampleJson<'a> {
    deme: &'a str,
    individuals: u64,
}

#[derive(Serialize)]
struct SequenceJson<'a> {
    id: &'a str,
    length: u64,
    ancestry_seed: u32,
    mutation_seed: u32,
    trees: Option<String>,
    recombination_map: Option<&'a RateSegments>,
}

fn request_json(request: &HelperRequest) -> Result<String, String> {
    // Exactamente una de las dos formas de la recombinación (sección 2 del
    // formato): la tasa uniforme, o un mapa en cada secuencia.
    let uniform = request.recombination_rate.is_some();
    if let Some(sequence) = request
        .sequences
        .iter()
        .find(|sequence| sequence.recombination_map.is_some() == uniform)
    {
        return Err(format!(
            "petición del ayudante: la secuencia «{}» {} mapa de recombinación {}",
            sequence.id,
            if uniform { "lleva" } else { "no lleva" },
            if uniform {
                "junto a la tasa uniforme"
            } else {
                "y no hay tasa uniforme"
            }
        ));
    }
    let mut sequences = Vec::with_capacity(request.sequences.len());
    for sequence in &request.sequences {
        let trees = match &sequence.trees {
            None => None,
            Some(path) => {
                let absolute = std::path::absolute(path)
                    .map_err(|error| format!("ruta del .trees {}: {error}", path.display()))?;
                Some(
                    absolute
                        .to_str()
                        .ok_or_else(|| {
                            format!("la ruta del .trees {} no es UTF-8", absolute.display())
                        })?
                        .to_string(),
                )
            }
        };
        sequences.push(SequenceJson {
            id: &sequence.id,
            length: sequence.length,
            ancestry_seed: sequence.seeds.ancestry,
            mutation_seed: sequence.seeds.mutations,
            trees,
            recombination_map: sequence.recombination_map.as_ref(),
        });
    }
    let json = RequestJson {
        format: REQUEST_FORMAT,
        model: &request.model,
        ploidy: request.ploidy,
        samples: request
            .samples
            .iter()
            .map(|sample| SampleJson {
                deme: &sample.deme,
                individuals: sample.individuals,
            })
            .collect(),
        mutation_rate: request.mutation_rate,
        recombination_rate: request.recombination_rate,
        sequences,
        output: OUTPUT_FILE,
    };
    serde_json::to_string(&json).map_err(|error| format!("petición del ayudante: {error}"))
}

/// Ejecuta el ayudante en `work_dir`, que debe existir y ser propio del
/// escenario (V2-AYU-03): escribe allí el guion y la petición, lo lanza con
/// `python -I` desde ese directorio y devuelve la ruta del binario. Si el
/// ayudante sale con error, el mensaje lleva su `stderr`; si muere sin
/// mensaje, lo dice (V2-AYU-05).
pub fn run_helper(
    request: &HelperRequest,
    interpreter: &Interpreter,
    work_dir: &Path,
) -> Result<HelperRun, String> {
    if !work_dir.is_dir() {
        return Err(format!(
            "el directorio de trabajo del ayudante {} no existe",
            work_dir.display()
        ));
    }
    write_file(&work_dir.join(HELPER_FILE), HELPER_SOURCE)?;
    write_file(&work_dir.join(REQUEST_FILE), &request_json(request)?)?;
    let python = resolve_python(interpreter)?;
    let output = Command::new(&python)
        .arg("-I")
        .arg(HELPER_FILE)
        .arg(REQUEST_FILE)
        .current_dir(work_dir)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .output()
        .map_err(|error| {
            format!(
                "no se pudo ejecutar el intérprete de Python {}: {error}",
                python.display()
            )
        })?;
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    if !output.status.success() {
        return Err(failure_message(&output, &stderr));
    }
    Ok(HelperRun {
        output: work_dir.join(OUTPUT_FILE),
        stderr,
    })
}

fn failure_message(output: &Output, stderr: &str) -> String {
    let message = stderr.trim_end();
    let how = match output.status.code() {
        Some(code) => format!("salió con el código {code}"),
        None => match signal_of(output) {
            Some(signal) => format!("murió por la señal {signal}"),
            None => "terminó de forma anormal".to_string(),
        },
    };
    if message.is_empty() {
        let hint = if output.status.code().is_none() {
            " (quizá por falta de memoria)"
        } else {
            ""
        };
        format!("el ayudante de Python (msprime) {how} sin mensaje{hint}")
    } else {
        format!("el ayudante de Python (msprime) {how}:\n{message}")
    }
}

#[cfg(unix)]
fn signal_of(output: &Output) -> Option<i32> {
    use std::os::unix::process::ExitStatusExt;
    output.status.signal()
}

#[cfg(not(unix))]
fn signal_of(_output: &Output) -> Option<i32> {
    None
}

/// El intérprete con el que se lanza el ayudante. Con uv, prepara antes el
/// entorno fijado (sección 1 del formato); con la clave `python`, la ruta
/// dada, absoluta si tiene directorio.
pub fn resolve_python(interpreter: &Interpreter) -> Result<PathBuf, String> {
    match interpreter {
        Interpreter::Python(path) => {
            if path.components().count() > 1 {
                std::path::absolute(path)
                    .map_err(|error| format!("intérprete de Python {}: {error}", path.display()))
            } else {
                Ok(path.clone())
            }
        }
        Interpreter::Uv {
            executable,
            cache_dir,
        } => {
            check_uv_version(executable)?;
            let environment = prepare_environment(cache_dir)?;
            // `uv run --script` prepara el entorno del guion con su bloqueo
            // (y sus huellas) y lo ejecuta con él: el guion escribe la ruta
            // de su intérprete. `uv python find --script` no sirve: con
            // `UV_PYTHON_PREFERENCE=only-managed` devuelve el Python base.
            let run = uv_command(executable, &environment)
                .args(["run", "--locked", "--no-config", "--quiet", "--script"])
                .arg(environment.join(ENVIRONMENT_FILE))
                .output()
                .map_err(|error| format!("no se pudo ejecutar uv: {error}"))?;
            // La última línea: lo que el Python del usuario escriba al
            // arrancar no se cuela en la ruta (menor 2 de la revisión de la
            // entrega 19), y se exige que sea un fichero.
            let stdout = String::from_utf8_lossy(&run.stdout);
            let found = stdout
                .trim_end()
                .lines()
                .last()
                .unwrap_or("")
                .trim()
                .to_string();
            if run.status.success() && !found.is_empty() && !Path::new(&found).is_file() {
                return Err(format!(
                    "uv preparó el entorno de Python del ayudante, pero su última línea de \
                     salida no es la ruta de un intérprete: «{found}»"
                ));
            }
            if !run.status.success() || found.is_empty() {
                return Err(format!(
                    "uv no pudo preparar el entorno de Python del ayudante (la primera vez \
                     necesita red para descargarlo):\n{}",
                    String::from_utf8_lossy(&run.stderr).trim_end()
                ));
            }
            Ok(PathBuf::from(found))
        }
    }
}

/// uv con el entorno limpio de lo que cambia el arranque de Python: sin
/// `VIRTUAL_ENV` ni ninguna variable `PYTHON*` del usuario (`PYTHONPATH`,
/// `PYTHONSTARTUP`, `PYTHONHOME`…), que podrían ejecutar código o escribir
/// en la salida al preparar el entorno (menor 2 de la revisión de la
/// entrega 19). El ayudante se ejecuta después con `-I`.
fn uv_command(executable: &Path, cwd: &Path) -> Command {
    let mut command = Command::new(executable);
    command
        .current_dir(cwd)
        .env_remove("VIRTUAL_ENV")
        .stdin(Stdio::null());
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("PYTHON") {
            command.env_remove(name);
        }
    }
    command
}

fn install_hint() -> String {
    let (major, minor, patch) = MIN_UV_VERSION;
    format!(
        "instala uv {major}.{minor}.{patch} o posterior \
         (https://docs.astral.sh/uv/getting-started/installation/, o `uv self update`), o da \
         la clave python de [founders] con un intérprete que tenga msprime, tskit, demes y numpy"
    )
}

fn check_uv_version(executable: &Path) -> Result<(), String> {
    let output = Command::new(executable)
        .arg("--version")
        .env_remove("VIRTUAL_ENV")
        .stdin(Stdio::null())
        .output()
        .map_err(|error| {
            if error.kind() == ErrorKind::NotFound {
                format!(
                    "no se encontró uv ({}), que ejecuta el ayudante de Python: {}",
                    executable.display(),
                    install_hint()
                )
            } else {
                format!("no se pudo ejecutar uv ({}): {error}", executable.display())
            }
        })?;
    let text = String::from_utf8_lossy(&output.stdout).into_owned();
    let version = parse_uv_version(&text).ok_or_else(|| {
        format!(
            "no se entiende la versión de uv ({}): «{}»",
            executable.display(),
            text.trim()
        )
    })?;
    if version < MIN_UV_VERSION {
        return Err(format!(
            "uv {}.{}.{} es anterior a la versión mínima: {}",
            version.0,
            version.1,
            version.2,
            install_hint()
        ));
    }
    Ok(())
}

/// La versión de la salida de `uv --version` («uv 0.9.30 (…)»).
#[must_use]
pub fn parse_uv_version(text: &str) -> Option<(u64, u64, u64)> {
    let mut words = text.split_whitespace();
    if words.next() != Some("uv") {
        return None;
    }
    let mut parts = words.next()?.split('.');
    let mut number = || -> Option<u64> {
        let part = parts.next()?;
        let digits: String = part.chars().take_while(char::is_ascii_digit).collect();
        digits.parse().ok()
    };
    Some((number()?, number()?, number()?))
}

/// El directorio estable del entorno: `<cache_dir>/python-<huella>`, con la
/// cabecera y el bloqueo dentro. uv nombra el entorno de un guion por su
/// ruta, así que la ruta no puede depender del escenario.
fn prepare_environment(cache_dir: &Path) -> Result<PathBuf, String> {
    let mut hasher = blake3::Hasher::new();
    hasher.update(ENVIRONMENT_SCRIPT.as_bytes());
    hasher.update(&[0]);
    hasher.update(ENVIRONMENT_LOCK.as_bytes());
    let digest = hasher.finalize().to_hex();
    let dir = cache_dir.join(format!("python-{}", &digest[..16]));
    fs::create_dir_all(&dir)
        .map_err(|error| format!("no se pudo crear {}: {error}", dir.display()))?;
    for (name, content) in [
        (ENVIRONMENT_FILE, ENVIRONMENT_SCRIPT),
        (LOCK_FILE, ENVIRONMENT_LOCK),
    ] {
        let path = dir.join(name);
        if fs::read(&path).is_ok_and(|found| found == content.as_bytes()) {
            continue;
        }
        // Escritura atómica: otro gps del mismo lote puede estar leyéndolo.
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let temporary = dir.join(format!(
            ".{name}.{}.{}",
            std::process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        write_file(&temporary, content)?;
        fs::rename(&temporary, &path)
            .map_err(|error| format!("no se pudo escribir {}: {error}", path.display()))?;
    }
    Ok(dir)
}

fn write_file(path: &Path, content: &str) -> Result<(), String> {
    fs::write(path, content)
        .map_err(|error| format!("no se pudo escribir {}: {error}", path.display()))
}

/// Las versiones del entorno con que se ejecutó el ayudante (V2-SAL-01).
#[derive(Clone, Debug, PartialEq, Eq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EnvironmentVersions {
    pub python: String,
    pub msprime: String,
    pub tskit: String,
    pub demes: String,
    pub numpy: String,
}

// --- Versiones del entorno de la clave `python` (V2-LOT-03, entrega 20) ---

/// Lo que se ejecuta en el intérprete de la clave `python` para conocer las
/// versiones de su entorno: las mismas que anota el ayudante
/// (`check_versions` de `helper/founders_helper.py`), leídas igual, con
/// `importlib.metadata` y sin importar los paquetes. Un paquete ausente sale
/// con 2 y lo dice en `stderr`.
const VERSIONS_SCRIPT: &str = "\
import importlib.metadata, json, sys
found = {}
for name in ('msprime', 'tskit', 'demes', 'numpy'):
    try:
        found[name] = importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        sys.stderr.write(f'falta el paquete {name}\\n')
        sys.exit(2)
found['python'] = '.'.join(str(part) for part in sys.version_info[:3])
print(json.dumps(found, sort_keys=True, separators=(',', ':')))
";

/// Las versiones del entorno del intérprete `python`, la clave `python` de
/// `[founders]` (V2-LOT-03): Python, msprime, tskit, demes y numpy. Se
/// pregunta como se lanza el ayudante, con `-I` (sin el directorio actual ni
/// las variables `PYTHON*` del usuario) y la misma resolución de la ruta
/// ([`resolve_python`]). Si el intérprete no arranca, sale con error o le
/// falta un paquete, el error nombra el intérprete.
pub fn interpreter_versions(python: &Path) -> Result<EnvironmentVersions, String> {
    let resolved = resolve_python(&Interpreter::Python(python.to_path_buf()))?;
    let name = resolved.display();
    let output = Command::new(&resolved)
        .arg("-I")
        .arg("-c")
        .arg(VERSIONS_SCRIPT)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .map_err(|error| format!("no se pudo ejecutar el intérprete de Python {name}: {error}"))?;
    let stderr = String::from_utf8_lossy(&output.stderr);
    if !output.status.success() {
        return Err(format!(
            "el intérprete de Python {name} no pudo dar las versiones de su entorno \
             (Python, msprime, tskit, demes y numpy): {}",
            stderr.trim_end()
        ));
    }
    versions_from_stdout(&String::from_utf8_lossy(&output.stdout)).map_err(|error| {
        format!("el intérprete de Python {name} no dio las versiones de su entorno: {error}")
    })
}

/// Las versiones de la salida de [`VERSIONS_SCRIPT`]: su última línea, de
/// modo que lo que el intérprete escriba al arrancar no cuenta.
fn versions_from_stdout(stdout: &str) -> Result<EnvironmentVersions, String> {
    let last = stdout.trim_end().lines().last().unwrap_or("").trim();
    serde_json::from_str(last).map_err(|error| format!("«{last}» ({error})"))
}

#[cfg(test)]
mod interpreter_versions_tests {
    use super::*;

    const JSON: &str =
        r#"{"demes":"0.2.3","msprime":"1.4.5","numpy":"2.5.5","python":"3.13.12","tskit":"1.0.4"}"#;

    /// Lo que el intérprete escriba antes de la última línea no cuenta; una
    /// última línea sin todas las versiones es un error que la muestra.
    #[test]
    fn the_versions_are_read_from_the_last_line() {
        let versions = versions_from_stdout(&format!("hola\n{JSON}\n\n")).unwrap();
        assert_eq!(versions.python, "3.13.12");
        assert_eq!(versions.msprime, "1.4.5");
        assert_eq!(versions.tskit, "1.0.4");
        assert_eq!(versions.demes, "0.2.3");
        assert_eq!(versions.numpy, "2.5.5");
        let error =
            versions_from_stdout(&format!("{JSON}\n{{\"python\":\"3.13.12\"}}\n")).unwrap_err();
        assert!(error.contains(r#"«{"python":"3.13.12"}»"#), "{error}");
        assert!(versions_from_stdout("").is_err());
    }

    /// Un intérprete que no existe: el error lo nombra. (Los intérpretes que
    /// arrancan y fallan, o a los que falta un paquete, los prueba
    /// `tests/founders_batch.rs`: un guion ejecutable recién escrito no se
    /// puede lanzar con seguridad desde las pruebas unitarias, que crean
    /// procesos en paralelo y pueden heredar su descriptor abierto.)
    #[test]
    fn a_missing_interpreter_is_named() {
        let missing = std::env::temp_dir().join("gps-versions-unit-no-such-python");
        let error = interpreter_versions(&missing).unwrap_err();
        assert!(
            error.contains("gps-versions-unit-no-such-python"),
            "{error}"
        );
    }
}

/// El alelo de cada copia en un sitio, con la codificación del binario.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SiteGenotypes {
    /// Un derivado: un bit por copia, el menos significativo primero.
    Bits(Vec<u8>),
    /// De 2 a 255 derivados: un byte por copia.
    Bytes(Vec<u8>),
    /// 256 o más: dos bytes por copia.
    Wide(Vec<u16>),
}

/// Un sitio de msprime con al menos un alelo derivado llevado.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FounderSite {
    /// Base de gps, desde 1: la posición `p` de msprime más uno (V2-FUN-04).
    pub position: u64,
    /// Alelos derivados, numerados de 1 a `derived`; el 0 es el ancestral.
    pub derived: u32,
    pub genotypes: SiteGenotypes,
}

impl FounderSite {
    /// El alelo de la copia `copy` (individuo × ploidía + copia, desde 0).
    #[must_use]
    pub fn allele(&self, copy: usize) -> u32 {
        match &self.genotypes {
            SiteGenotypes::Bits(bits) => u32::from((bits[copy / 8] >> (copy % 8)) & 1),
            SiteGenotypes::Bytes(bytes) => u32::from(bytes[copy]),
            SiteGenotypes::Wide(words) => u32::from(words[copy]),
        }
    }
}

/// Una secuencia del binario.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FounderSequence {
    /// Su índice en la petición.
    pub index: usize,
    pub length: u64,
    /// Sitios que dio msprime, escritos o no.
    pub msprime_sites: u64,
    /// Alelos derivados que no lleva ninguna copia (V2-MUT-04).
    pub uncarried_alleles: u64,
    pub sites: Vec<FounderSite>,
}

/// Lector del binario del ayudante, secuencia a secuencia (sección 4 del
/// formato), comprobado contra la petición (sección 5).
pub struct FoundersReader {
    input: BufReader<File>,
    path: PathBuf,
    copies: usize,
    lengths: Vec<u64>,
    next: usize,
    finished: bool,
    versions: EnvironmentVersions,
}

impl FoundersReader {
    /// Abre el binario y lee su cabecera.
    pub fn open(path: &Path, request: &HelperRequest) -> Result<Self, String> {
        let file = File::open(path)
            .map_err(|error| format!("no se pudo abrir {}: {error}", path.display()))?;
        let mut reader = Self {
            input: BufReader::new(file),
            path: path.to_path_buf(),
            copies: 0,
            lengths: request
                .sequences
                .iter()
                .map(|sequence| sequence.length)
                .collect(),
            next: 0,
            finished: false,
            versions: EnvironmentVersions {
                python: String::new(),
                msprime: String::new(),
                tskit: String::new(),
                demes: String::new(),
                numpy: String::new(),
            },
        };
        let magic: [u8; 8] = reader.array("la marca inicial")?;
        if &magic != MAGIC {
            return Err(reader.error("no empieza por la marca GPSFOUND"));
        }
        let version = reader.u32("la versión")?;
        if version != OUTPUT_FORMAT {
            return Err(reader.error(&format!(
                "versión de formato {version}, se esperaba {OUTPUT_FORMAT}"
            )));
        }
        let ploidy = reader.u32("la ploidía")?;
        let copies = reader.u64("las copias")?;
        let sequences = reader.u64("las secuencias")?;
        if ploidy != u32::from(request.ploidy)
            || copies != request.copies()
            || sequences != request.sequences.len() as u64
        {
            return Err(reader.error(&format!(
                "dice ploidía {ploidy}, {copies} copias y {sequences} secuencias; la petición, \
                 {}, {} y {}",
                request.ploidy,
                request.copies(),
                request.sequences.len()
            )));
        }
        reader.copies = usize::try_from(copies).map_err(|_| reader.error("demasiadas copias"))?;
        let size = reader.u32("las versiones")? as usize;
        let mut text = vec![0_u8; size];
        reader.fill(&mut text, "las versiones")?;
        reader.versions = serde_json::from_slice(&text)
            .map_err(|error| reader.error(&format!("bloque de versiones inválido: {error}")))?;
        Ok(reader)
    }

    /// Las versiones del entorno de Python que escribió el ayudante.
    #[must_use]
    pub fn versions(&self) -> &EnvironmentVersions {
        &self.versions
    }

    /// La secuencia siguiente, o `None` tras la última (comprobada entonces
    /// la marca final). Hay que llamarla hasta `None` para comprobar el
    /// fichero entero.
    pub fn next_sequence(&mut self) -> Result<Option<FounderSequence>, String> {
        if self.finished {
            return Ok(None);
        }
        if self.next == self.lengths.len() {
            let trailer: [u8; 8] = self.array("la marca final")?;
            if &trailer != TRAILER {
                return Err(self.error("falta la marca final GPSFEND!"));
            }
            let mut extra = [0_u8; 1];
            match self.input.read(&mut extra) {
                Ok(0) => {}
                Ok(_) => return Err(self.error("hay bytes después de la marca final")),
                Err(error) => return Err(self.error(&error.to_string())),
            }
            self.finished = true;
            return Ok(None);
        }
        let tag: [u8; 4] = self.array("la marca de bloque")?;
        if &tag != BLOCK_TAG {
            return Err(self.error(&format!(
                "el bloque de la secuencia {} no empieza por GSEQ",
                self.next
            )));
        }
        let index = self.u64("el índice de la secuencia")?;
        let length = self.u64("la longitud")?;
        let msprime_sites = self.u64("los sitios de msprime")?;
        let uncarried_alleles = self.u64("los alelos no llevados")?;
        let count = self.u64("los sitios escritos")?;
        let payload = self.u64("los bytes de los sitios")?;
        let expected = self.lengths[self.next];
        if index != self.next as u64 || length != expected {
            return Err(self.error(&format!(
                "el bloque {} dice ser la secuencia {index} de longitud {length}; se esperaba \
                 la longitud {expected}",
                self.next
            )));
        }
        if count > msprime_sites {
            return Err(self.error(&format!(
                "secuencia {index}: {count} sitios escritos de {msprime_sites} de msprime"
            )));
        }
        let mut consumed = 0_u64;
        let mut sites = Vec::new();
        let mut previous: Option<u64> = None;
        for _ in 0..count {
            let site = self.site(index, length, previous, &mut consumed)?;
            previous = Some(site.position);
            sites.push(site);
            if consumed > payload {
                break;
            }
        }
        if consumed != payload {
            return Err(self.error(&format!(
                "secuencia {index}: los sitios ocupan {consumed} bytes y el bloque dice {payload}"
            )));
        }
        self.next += 1;
        Ok(Some(FounderSequence {
            index: self.next - 1,
            length,
            msprime_sites,
            uncarried_alleles,
            sites,
        }))
    }

    fn site(
        &mut self,
        index: u64,
        length: u64,
        previous: Option<u64>,
        consumed: &mut u64,
    ) -> Result<FounderSite, String> {
        let offset = self.u64("la posición de un sitio")?;
        let derived = self.u32("los alelos de un sitio")?;
        *consumed += 12;
        if offset >= length {
            return Err(self.error(&format!(
                "secuencia {index}: posición {offset} más allá de la longitud {length}"
            )));
        }
        let position = offset + 1;
        if previous.is_some_and(|before| position <= before) {
            return Err(self.error(&format!("secuencia {index}: la posición {offset} no crece")));
        }
        if derived == 0 || derived > u32::from(u16::MAX) {
            return Err(self.error(&format!(
                "secuencia {index}, posición {offset}: {derived} alelos derivados"
            )));
        }
        let copies = self.copies;
        let genotypes = if derived == 1 {
            let mut bits = vec![0_u8; copies.div_ceil(8)];
            self.fill(&mut bits, "los alelos de un sitio")?;
            *consumed += bits.len() as u64;
            if !copies.is_multiple_of(8) && bits[copies / 8] >> (copies % 8) != 0 {
                return Err(self.error(&format!(
                    "secuencia {index}, posición {offset}: bits de relleno a 1"
                )));
            }
            SiteGenotypes::Bits(bits)
        } else if derived <= 255 {
            let mut bytes = vec![0_u8; copies];
            self.fill(&mut bytes, "los alelos de un sitio")?;
            *consumed += bytes.len() as u64;
            SiteGenotypes::Bytes(bytes)
        } else {
            let mut raw = vec![0_u8; copies * 2];
            self.fill(&mut raw, "los alelos de un sitio")?;
            *consumed += raw.len() as u64;
            SiteGenotypes::Wide(
                raw.chunks_exact(2)
                    .map(|pair| u16::from_le_bytes([pair[0], pair[1]]))
                    .collect(),
            )
        };
        let site = FounderSite {
            position,
            derived,
            genotypes,
        };
        let mut carried = vec![false; derived as usize + 1];
        for copy in 0..copies {
            let allele = site.allele(copy);
            if allele > derived {
                return Err(self.error(&format!(
                    "secuencia {index}, posición {offset}: la copia {copy} lleva el alelo \
                     {allele} de {derived}"
                )));
            }
            carried[allele as usize] = true;
        }
        if let Some(missing) = carried.iter().skip(1).position(|found| !found) {
            return Err(self.error(&format!(
                "secuencia {index}, posición {offset}: ninguna copia lleva el alelo {}",
                missing + 1
            )));
        }
        Ok(site)
    }

    fn error(&self, what: &str) -> String {
        format!("binario del ayudante {}: {what}", self.path.display())
    }

    fn fill(&mut self, buffer: &mut [u8], what: &str) -> Result<(), String> {
        self.input.read_exact(buffer).map_err(|error| {
            if error.kind() == ErrorKind::UnexpectedEof {
                self.error(&format!("el fichero está truncado: se acaba en {what}"))
            } else {
                self.error(&error.to_string())
            }
        })
    }

    fn array<const N: usize>(&mut self, what: &str) -> Result<[u8; N], String> {
        let mut buffer = [0_u8; N];
        self.fill(&mut buffer, what)?;
        Ok(buffer)
    }

    fn u32(&mut self, what: &str) -> Result<u32, String> {
        Ok(u32::from_le_bytes(self.array(what)?))
    }

    fn u64(&mut self, what: &str) -> Result<u64, String> {
        Ok(u64::from_le_bytes(self.array(what)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn root() -> RootSeed {
        RootSeed::parse("5eed00000000000000000000000000000000000000000000000000000000f001").unwrap()
    }

    fn request(copies_per_individual: u8, individuals: u64, lengths: &[u64]) -> HelperRequest {
        HelperRequest {
            model: String::new(),
            ploidy: copies_per_individual,
            samples: vec![DemeSample {
                deme: "pop".to_string(),
                individuals,
            }],
            mutation_rate: 1e-8,
            recombination_rate: Some(0.0),
            sequences: lengths
                .iter()
                .enumerate()
                .map(|(index, length)| SequenceRequest {
                    id: format!("s{index}"),
                    length: *length,
                    seeds: MsprimeSeeds {
                        ancestry: 1,
                        mutations: 2,
                    },
                    trees: None,
                    recombination_map: None,
                })
                .collect(),
        }
    }

    /// Un sitio escrito a mano: posición de msprime, derivados y alelo de
    /// cada copia.
    type HandSite = (u64, u32, Vec<u32>);

    /// Un binario escrito a mano con la sección 4 del formato: cada sitio es
    /// (posición de msprime, derivados, alelo de cada copia).
    fn binary(ploidy: u32, copies: usize, sequences: &[(u64, Vec<HandSite>)]) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend_from_slice(MAGIC);
        out.extend_from_slice(&1_u32.to_le_bytes());
        out.extend_from_slice(&ploidy.to_le_bytes());
        out.extend_from_slice(&(copies as u64).to_le_bytes());
        out.extend_from_slice(&(sequences.len() as u64).to_le_bytes());
        let versions =
            br#"{"demes":"0.2.3","msprime":"1.4.5","numpy":"2.5.5","python":"3.13.12","tskit":"1.0.4"}"#;
        out.extend_from_slice(&(versions.len() as u32).to_le_bytes());
        out.extend_from_slice(versions);
        for (index, (length, sites)) in sequences.iter().enumerate() {
            let mut payload = Vec::new();
            for (position, derived, alleles) in sites {
                payload.extend_from_slice(&position.to_le_bytes());
                payload.extend_from_slice(&derived.to_le_bytes());
                if *derived == 1 {
                    let mut bits = vec![0_u8; copies.div_ceil(8)];
                    for (copy, allele) in alleles.iter().enumerate() {
                        bits[copy / 8] |= (*allele as u8) << (copy % 8);
                    }
                    payload.extend_from_slice(&bits);
                } else if *derived <= 255 {
                    payload.extend(alleles.iter().map(|allele| *allele as u8));
                } else {
                    for allele in alleles {
                        payload.extend_from_slice(&(*allele as u16).to_le_bytes());
                    }
                }
            }
            out.extend_from_slice(BLOCK_TAG);
            for value in [
                index as u64,
                *length,
                sites.len() as u64,
                0,
                sites.len() as u64,
                payload.len() as u64,
            ] {
                out.extend_from_slice(&value.to_le_bytes());
            }
            out.extend_from_slice(&payload);
        }
        out.extend_from_slice(TRAILER);
        out
    }

    fn read_all(
        bytes: &[u8],
        request: &HelperRequest,
        name: &str,
    ) -> Result<Vec<FounderSequence>, String> {
        let dir = std::env::temp_dir().join(format!("gps-helper-unit-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join(name);
        fs::write(&path, bytes).unwrap();
        let result = (|| {
            let mut reader = FoundersReader::open(&path, request)?;
            let mut found = Vec::new();
            while let Some(sequence) = reader.next_sequence()? {
                found.push(sequence);
            }
            Ok(found)
        })();
        fs::remove_file(&path).unwrap();
        result
    }

    fn sample_file() -> (HelperRequest, Vec<u8>) {
        // Tres copias (haploides): un sitio de un derivado, uno de dos, y
        // otro de 300 derivados no cabe en tres copias, así que el ancho de
        // dos bytes se prueba aparte.
        let request = request(1, 3, &[10, 5]);
        let bytes = binary(
            1,
            3,
            &[
                (10, vec![(0, 1, vec![1, 0, 1]), (9, 2, vec![2, 1, 0])]),
                (5, vec![(4, 1, vec![0, 1, 0])]),
            ],
        );
        (request, bytes)
    }

    #[test]
    fn a_hand_written_binary_reads_back_with_base_one_positions() {
        let (request, bytes) = sample_file();
        let sequences = read_all(&bytes, &request, "good.bin").unwrap();
        assert_eq!(sequences.len(), 2);
        assert_eq!(sequences[0].length, 10);
        let first = &sequences[0].sites;
        assert_eq!(first[0].position, 1, "msprime 0 is gps base 1");
        assert_eq!(first[1].position, 10);
        assert_eq!(
            (0..3).map(|copy| first[0].allele(copy)).collect::<Vec<_>>(),
            [1, 0, 1]
        );
        assert_eq!(
            (0..3).map(|copy| first[1].allele(copy)).collect::<Vec<_>>(),
            [2, 1, 0]
        );
        assert_eq!(sequences[1].sites[0].position, 5);
        assert_eq!(sequences[1].index, 1);
    }

    #[test]
    fn wide_sites_read_two_bytes_per_copy() {
        let request = request(1, 300, &[2]);
        let alleles: Vec<u32> = (1..=300).collect();
        let bytes = binary(1, 300, &[(2, vec![(1, 300, alleles.clone())])]);
        let sequences = read_all(&bytes, &request, "wide.bin").unwrap();
        let site = &sequences[0].sites[0];
        assert!(matches!(site.genotypes, SiteGenotypes::Wide(_)));
        assert_eq!(
            (0..300).map(|copy| site.allele(copy)).collect::<Vec<_>>(),
            alleles
        );
    }

    #[test]
    fn every_truncation_of_the_binary_is_an_error() {
        let (request, bytes) = sample_file();
        for cut in 0..bytes.len() {
            let error = read_all(&bytes[..cut], &request, "cut.bin").unwrap_err();
            assert!(
                error.contains("truncado"),
                "cut at {cut} of {}: {error}",
                bytes.len()
            );
        }
    }

    #[test]
    fn trailing_bytes_and_a_wrong_trailer_are_errors() {
        let (request, mut bytes) = sample_file();
        bytes.push(0);
        let error = read_all(&bytes, &request, "extra.bin").unwrap_err();
        assert!(error.contains("después de la marca final"), "{error}");
        bytes.pop();
        let last = bytes.len() - 1;
        bytes[last] = b'?';
        let error = read_all(&bytes, &request, "trailer.bin").unwrap_err();
        assert!(error.contains("marca final"), "{error}");
    }

    #[test]
    fn a_header_that_does_not_match_the_request_is_an_error() {
        let (request, mut bytes) = sample_file();
        let mut other = request.clone();
        other.ploidy = 2;
        other.samples[0].individuals = 1;
        assert!(
            read_all(&bytes, &other, "ploidy.bin")
                .unwrap_err()
                .contains("ploidía")
        );
        let mut longer = request.clone();
        longer.sequences[1].length = 6;
        assert!(
            read_all(&bytes, &longer, "length.bin")
                .unwrap_err()
                .contains("longitud 6")
        );
        bytes[8] = 2;
        assert!(
            read_all(&bytes, &request, "version.bin")
                .unwrap_err()
                .contains("versión de formato 2")
        );
        bytes[0] = b'X';
        assert!(
            read_all(&bytes, &request, "magic.bin")
                .unwrap_err()
                .contains("GPSFOUND")
        );
    }

    #[test]
    fn inconsistent_sites_are_errors() {
        let request = request(1, 3, &[10]);
        let cases: [(&str, Vec<HandSite>); 5] = [
            (
                "4 no crece",
                vec![(5, 1, vec![1, 0, 0]), (4, 1, vec![1, 0, 0])],
            ),
            (
                "5 no crece",
                vec![(5, 1, vec![1, 0, 0]), (5, 1, vec![1, 0, 0])],
            ),
            ("más allá", vec![(10, 1, vec![1, 0, 0])]),
            ("lleva el alelo 3 de 2", vec![(1, 2, vec![1, 2, 3])]),
            (
                "ninguna copia lleva el alelo 2",
                vec![(1, 2, vec![1, 1, 0])],
            ),
        ];
        for (expected, sites) in cases {
            let bytes = binary(1, 3, &[(10, sites)]);
            let error = read_all(&bytes, &request, "site.bin").unwrap_err();
            assert!(error.contains(expected), "{expected}: {error}");
        }
        // Un derivado que nadie lleva en un sitio de un bit, y un bit de
        // relleno a 1.
        let bytes = binary(1, 3, &[(10, vec![(1, 1, vec![0, 0, 0])])]);
        assert!(
            read_all(&bytes, &request, "none.bin")
                .unwrap_err()
                .contains("alelo 1")
        );
        let mut bytes = binary(1, 3, &[(10, vec![(1, 1, vec![1, 0, 0])])]);
        let bits = bytes.len() - TRAILER.len() - 1;
        bytes[bits] |= 0b1000;
        assert!(
            read_all(&bytes, &request, "pad.bin")
                .unwrap_err()
                .contains("relleno")
        );
    }

    #[test]
    fn a_payload_size_that_disagrees_with_the_sites_is_an_error() {
        let (request, mut bytes) = sample_file();
        // El campo P del primer bloque: tras su marca y cinco u64.
        let block = bytes
            .windows(4)
            .position(|window| window == BLOCK_TAG)
            .unwrap();
        let field = block + 4 + 5 * 8;
        let payload = u64::from_le_bytes(bytes[field..field + 8].try_into().unwrap());
        bytes[field..field + 8].copy_from_slice(&(payload + 1).to_le_bytes());
        let error = read_all(&bytes, &request, "payload.bin").unwrap_err();
        assert!(error.contains("ocupan"), "{error}");
    }

    #[test]
    fn seeds_depend_on_the_root_the_sequence_and_the_stage() {
        let seeds = msprime_seeds(root(), "chr1");
        assert_eq!(seeds, msprime_seeds(root(), "chr1"));
        assert_ne!(seeds.ancestry, seeds.mutations);
        assert_ne!(seeds, msprime_seeds(root(), "chr2"));
        let other = RootSeed::parse(&"ab".repeat(32)).unwrap();
        assert_ne!(seeds, msprime_seeds(other, "chr1"));
    }

    struct Words(Vec<u64>);

    impl WordSource for Words {
        fn next_word(&mut self) -> u64 {
            self.0.remove(0)
        }
    }

    /// Los dos extremos: la palabra que da el resto 0 es la semilla 1, y la
    /// que da el mayor resto, 2³² − 1. Con el 0 (rechazado por el muestreo
    /// sin sesgo) se pasa a la palabra siguiente.
    #[test]
    fn seeds_cover_one_to_the_largest_32_bit_value() {
        let modulus = u64::from(u32::MAX);
        assert_eq!(seed_from(&mut Words(vec![modulus])), 1);
        assert_eq!(seed_from(&mut Words(vec![modulus - 1])), u32::MAX);
        assert_eq!(seed_from(&mut Words(vec![0, 5])), 6);
    }

    #[test]
    fn uv_versions_parse_and_compare() {
        assert_eq!(parse_uv_version("uv 0.9.30\n"), Some((0, 9, 30)));
        assert_eq!(
            parse_uv_version("uv 0.14.0 (x86_64-unknown-linux-gnu)"),
            Some((0, 14, 0))
        );
        assert_eq!(parse_uv_version("uv 0.10.0-dev"), Some((0, 10, 0)));
        assert_eq!(parse_uv_version("python 3.13"), None);
        assert!(parse_uv_version("uv 0.9.29").unwrap() < MIN_UV_VERSION);
        assert!(parse_uv_version("uv 0.9.30").unwrap() >= MIN_UV_VERSION);
        assert!(parse_uv_version("uv 0.10.0").unwrap() >= MIN_UV_VERSION);
        assert!(parse_uv_version("uv 0.4.19").unwrap() < MIN_UV_VERSION);
    }

    /// Las versiones de la cabecera de `environment.py` son las de `PINNED`
    /// en el ayudante, que avisa con la clave `python`.
    #[test]
    fn the_helper_pins_the_versions_of_its_environment() {
        let mut pinned = 0;
        for line in ENVIRONMENT_SCRIPT.lines() {
            let Some(spec) = line.trim().strip_prefix("#").map(str::trim) else {
                continue;
            };
            let Some(spec) = spec
                .strip_prefix('"')
                .and_then(|rest| rest.strip_suffix("\","))
            else {
                continue;
            };
            let (name, version) = spec.split_once("==").unwrap();
            assert!(
                HELPER_SOURCE.contains(&format!("\"{name}\": \"{version}\"")),
                "{name} {version} is not pinned in the helper"
            );
            assert!(
                ENVIRONMENT_LOCK.contains(&format!("name = \"{name}\"\nversion = \"{version}\"")),
                "{name} {version} is not in the lock"
            );
            pinned += 1;
        }
        assert_eq!(pinned, 4);
        assert!(ENVIRONMENT_SCRIPT.contains("requires-python = \"==3.13.12\""));
        assert!(ENVIRONMENT_LOCK.contains("requires-python = \"==3.13.12\""));
    }

    #[test]
    fn the_request_is_json_with_absolute_trees_paths() {
        let mut request = request(2, 3, &[100]);
        request.sequences[0].trees = Some(PathBuf::from("trees/s0.trees"));
        let json: serde_json::Value =
            serde_json::from_str(&request_json(&request).unwrap()).unwrap();
        assert_eq!(json["format"], 2);
        assert_eq!(json["recombination_rate"], 0.0);
        assert!(json["sequences"][0]["recombination_map"].is_null());
        assert_eq!(json["ploidy"], 2);
        assert_eq!(json["samples"][0]["individuals"], 3);
        assert_eq!(json["mutation_rate"], 1e-8);
        assert_eq!(json["sequences"][0]["ancestry_seed"], 1);
        assert_eq!(json["sequences"][0]["mutation_seed"], 2);
        assert_eq!(json["output"], OUTPUT_FILE);
        let trees = json["sequences"][0]["trees"].as_str().unwrap();
        assert!(
            Path::new(trees).is_absolute() && trees.ends_with("trees/s0.trees"),
            "{trees}"
        );
    }

    /// Con un mapa, la tasa uniforme va como `null` y cada secuencia lleva
    /// sus tramos (sección 2 del formato).
    #[test]
    fn a_map_goes_in_each_sequence_with_a_null_uniform_rate() {
        let mut request = request(2, 3, &[100, 50]);
        request.recombination_rate = None;
        request.sequences[0].recombination_map = Some(RateSegments {
            positions: vec![0, 40],
            rates: vec![1e-8, 0.0],
        });
        request.sequences[1].recombination_map = Some(RateSegments {
            positions: vec![0],
            rates: vec![2.5e-7],
        });
        let json: serde_json::Value =
            serde_json::from_str(&request_json(&request).unwrap()).unwrap();
        assert!(json["recombination_rate"].is_null());
        assert_eq!(
            json["sequences"][0]["recombination_map"],
            serde_json::json!({"positions": [0, 40], "rates": [1e-8, 0.0]})
        );
        assert_eq!(
            json["sequences"][1]["recombination_map"],
            serde_json::json!({"positions": [0], "rates": [2.5e-7]})
        );
    }

    /// Las dos formas a la vez, o ninguna en alguna secuencia, no llegan al
    /// ayudante: es un error al escribir la petición.
    #[test]
    fn the_two_recombination_forms_exclude_each_other() {
        let segments = RateSegments {
            positions: vec![0],
            rates: vec![1e-8],
        };
        let mut both = request(2, 3, &[100, 50]);
        both.sequences[1].recombination_map = Some(segments.clone());
        let error = request_json(&both).unwrap_err();
        assert!(error.contains("«s1» lleva mapa"), "{error}");
        let mut partial = request(2, 3, &[100, 50]);
        partial.recombination_rate = None;
        partial.sequences[0].recombination_map = Some(segments);
        let error = request_json(&partial).unwrap_err();
        assert!(error.contains("«s1» no lleva mapa"), "{error}");
    }
}
