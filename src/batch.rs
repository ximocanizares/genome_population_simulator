//! `gps batch`: un escenario por fila de una tabla, cada uno en su proceso.
//!
//! La plantilla es un TOML con huecos `{{nombre}}` y la tabla un TSV con la
//! columna `scenario_id` y una columna por hueco. La semilla de cada
//! escenario sale de la raíz del lote y del `scenario_id` (no del número de
//! fila). Cada escenario lo ejecuta un proceso de trabajo (`gps run`), de
//! modo que un fallo o un exceso de memoria no tumban el lote.
//!
//! Cada intento escribe en un directorio propio y de nombre único,
//! `<lote>/.work/<scenario_id>.<marca>`, y solo al terminar (con `--after`)
//! se anota en `<lote>/batch.tsv` y se renombra a `<lote>/<scenario_id>`. Así
//! un proceso huérfano de un lote muerto (el padre murió y su `gps run` o su
//! `--after` siguen vivos) solo puede escribir en un directorio que ya no
//! sirve, nunca en el escenario que se rehace. `batch.tsv` se reescribe
//! entero, de forma atómica, al terminar cada escenario: un lote
//! interrumpido se reanuda saltando los escenarios `complete` cuya huella no
//! ha cambiado.
//!
//! Lo que hay en `<lote>` es del usuario salvo lo que anota `batch.tsv` y
//! los nombres propios del lote: un `<lote>/<scenario_id>` que `batch.tsv` no
//! anota no se borra nunca, y un `<lote>` con otras cosas y sin `batch.tsv`
//! no se usa. `<lote>/batch.lock` impide dos lotes a la vez sobre `<lote>`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use crate::config::Scenario;
use crate::helper::interpreter_versions;
use crate::rng::{RootSeed, WordSource};
// Sufijo del directorio temporal de `gps run`; un `scenario_id` que lo
// llevara se confundiría con el de otro escenario.
use crate::run::PARTIAL_SUFFIX;

/// Cabecera de `batch.tsv`.
const HEADER: &str = "scenario_id\tseed\tstatus\tseconds\tbytes\tvcf_blake3\tconfig_hash\terror";
const ID_COLUMN: &str = "scenario_id";
const SUMMARY: &str = "batch.tsv";
const SUMMARY_TEMPORARY: &str = "batch.tsv.tmp";
const LOCK: &str = "batch.lock";
const CONFIGS: &str = ".configs";
const WORK: &str = ".work";
/// Los nombres que el lote usa en `<lote>`: no valen como `scenario_id` y
/// no hacen que `<lote>` parezca del usuario.
const OWN_NAMES: [&str; 5] = [SUMMARY, SUMMARY_TEMPORARY, LOCK, CONFIGS, WORK];

/// Opciones de `gps batch`.
#[derive(Clone, Debug)]
pub struct BatchOptions {
    pub template: PathBuf,
    pub table: PathBuf,
    pub output: PathBuf,
    pub seed: RootSeed,
    pub jobs: usize,
    /// Hilos de cada proceso de trabajo.
    pub threads: usize,
    pub no_reads: bool,
    pub after: Option<String>,
}

/// Un trozo de la plantilla.
#[derive(Debug, Eq, PartialEq)]
pub(crate) enum Piece {
    Text(String),
    Hole(String),
}

/// Parte la plantilla en texto y huecos `{{nombre}}` (se admiten espacios
/// dentro: `{{ nombre }}`). No hay escape: toda `{{` abre un hueco.
pub(crate) fn parse_template(text: &str) -> Result<Vec<Piece>, String> {
    let mut pieces = Vec::new();
    let mut rest = text;
    while let Some(start) = rest.find("{{") {
        let line = text[..text.len() - rest.len() + start]
            .matches('\n')
            .count()
            + 1;
        if start > 0 {
            pieces.push(Piece::Text(rest[..start].to_owned()));
        }
        let after = &rest[start + 2..];
        let end = after
            .find("}}")
            .ok_or_else(|| format!("línea {line}: hueco «{{{{» sin «}}}}»"))?;
        let name = after[..end].trim();
        if name.is_empty() || !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
            return Err(format!(
                "línea {line}: nombre de hueco no válido «{}» (letras, cifras y «_»)",
                &after[..end]
            ));
        }
        pieces.push(Piece::Hole(name.to_owned()));
        rest = &after[end + 2..];
    }
    if !rest.is_empty() {
        pieces.push(Piece::Text(rest.to_owned()));
    }
    Ok(pieces)
}

/// La tabla: nombres de columna y filas con su número de línea.
struct Table {
    columns: Vec<String>,
    rows: Vec<(usize, Vec<String>)>,
}

fn parse_table(text: &str) -> Result<Table, String> {
    // Una marca de orden de bytes (la dejan algunas hojas de cálculo) no es
    // parte del nombre de la primera columna.
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut lines = text
        .lines()
        .enumerate()
        .filter(|(_, line)| !line.trim().is_empty());
    let (_, header) = lines.next().ok_or("está vacía")?;
    let columns: Vec<String> = header.split('\t').map(|c| c.trim().to_owned()).collect();
    for (i, column) in columns.iter().enumerate() {
        if column.is_empty() {
            return Err(format!(
                "línea 1: la columna {} no tiene nombre (¿un tabulador de más al final \
                 de la cabecera?)",
                i + 1
            ));
        }
        if columns[..i].contains(column) {
            return Err(format!("línea 1: la columna «{column}» está repetida"));
        }
    }
    if !columns.iter().any(|c| c == ID_COLUMN) {
        return Err(format!("falta la columna {ID_COLUMN}"));
    }
    let mut rows = Vec::new();
    for (index, line) in lines {
        let values: Vec<String> = line.split('\t').map(|v| v.trim().to_owned()).collect();
        if values.len() != columns.len() {
            return Err(format!(
                "línea {}: tiene {} campos y la cabecera {}",
                index + 1,
                values.len(),
                columns.len()
            ));
        }
        rows.push((index + 1, values));
    }
    if rows.is_empty() {
        return Err("no tiene ninguna fila de escenario".to_owned());
    }
    Ok(Table { columns, rows })
}

fn check_id(id: &str) -> Result<(), String> {
    let mut chars = id.chars();
    let first_ok = chars
        .next()
        .is_some_and(|c| c.is_ascii_alphanumeric() || c == '_');
    if !first_ok
        || !id
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.'))
        || id.ends_with(PARTIAL_SUFFIX)
        || id.len() > 100
    {
        return Err(format!(
            "scenario_id «{id}» no vale como nombre de directorio: empieza por letra, \
             cifra o «_»; solo letras, cifras, «_», «-» y «.»; hasta 100 caracteres; \
             no termina en «{PARTIAL_SUFFIX}»"
        ));
    }
    if OWN_NAMES.contains(&id) {
        return Err(format!(
            "scenario_id «{id}» es un nombre que usa el propio lote ({})",
            OWN_NAMES.join(", ")
        ));
    }
    Ok(())
}

/// La semilla de un escenario: depende de la raíz y del identificador.
#[must_use]
pub fn scenario_seed(root: RootSeed, scenario_id: &str) -> RootSeed {
    let mut rng = root.stream("scenario", &[scenario_id]);
    let mut bytes = [0_u8; 32];
    for chunk in bytes.chunks_exact_mut(8) {
        chunk.copy_from_slice(&rng.next_word().to_be_bytes());
    }
    RootSeed::from_bytes(bytes)
}

/// Una marca que no se repite: ni entre intentos de un lote ni entre lotes,
/// aunque el sistema reutilice el número de proceso.
fn unique_tag() -> String {
    static COUNTER: AtomicUsize = AtomicUsize::new(0);
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    format!(
        "{}-{nanos}-{}",
        std::process::id(),
        COUNTER.fetch_add(1, Ordering::SeqCst)
    )
}

/// La huella de un fichero de entrada. Un fichero que falta o no se puede
/// leer da una huella cualquiera: el escenario fallará al ejecutarse, y un
/// fallido nunca se salta. Una tubería o un dispositivo no se pueden leer
/// sin consumirlos: su huella es única, y el escenario no se salta nunca.
fn file_fingerprint(path: &Path) -> String {
    match fs::metadata(path) {
        Ok(metadata) if metadata.is_file() => match fs::read(path) {
            Ok(bytes) => blake3::hash(&bytes).to_hex().to_string(),
            Err(e) => format!("ilegible: {e}"),
        },
        Ok(_) => format!("no es un fichero regular: {}", unique_tag()),
        Err(e) => format!("falta: {e}"),
    }
}

/// Un escenario de la tabla, ya rellenado y validado.
struct Planned {
    id: String,
    seed: RootSeed,
    filled: String,
    config_hash: String,
}

/// Lo que sale de leer y validar la plantilla y la tabla.
struct Plan {
    scenarios: Vec<Planned>,
    /// Directorio, absoluto, de las rutas relativas de la plantilla.
    base: PathBuf,
    /// Si la plantilla trae `seed` (que en el lote no cuenta).
    template_seed: bool,
}

/// Lo que `batch.tsv` anota de un escenario terminado o fallido.
#[derive(Clone, Debug, Eq, PartialEq)]
struct Record {
    id: String,
    seed: String,
    status: String,
    seconds: String,
    bytes: String,
    vcf: String,
    config_hash: String,
    error: String,
}

impl Record {
    fn to_line(&self) -> String {
        [
            &self.id,
            &self.seed,
            &self.status,
            &self.seconds,
            &self.bytes,
            &self.vcf,
            &self.config_hash,
            &self.error,
        ]
        .map(String::as_str)
        .join("\t")
    }
}

fn read_records(path: &Path) -> Result<Vec<Record>, String> {
    let text = match fs::read_to_string(path) {
        Ok(text) => text,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Vec::new()),
        Err(e) => return Err(format!("no se puede leer {}: {e}", path.display())),
    };
    let mut lines = text.lines();
    if lines.next() != Some(HEADER) {
        return Err(format!(
            "{}: la cabecera no es la de un lote de gps; bórralo o usa otra salida",
            path.display()
        ));
    }
    lines
        .enumerate()
        .map(|(i, line)| {
            let f: Vec<&str> = line.split('\t').collect();
            let [id, seed, status, seconds, bytes, vcf, config_hash, error] = f[..] else {
                return Err(format!(
                    "{}, línea {}: se esperaban 8 columnas y hay {}",
                    path.display(),
                    i + 2,
                    f.len()
                ));
            };
            Ok(Record {
                id: id.to_owned(),
                seed: seed.to_owned(),
                status: status.to_owned(),
                seconds: seconds.to_owned(),
                bytes: bytes.to_owned(),
                vcf: vcf.to_owned(),
                config_hash: config_hash.to_owned(),
                error: error.to_owned(),
            })
        })
        .collect()
}

/// Reescribe `batch.tsv` con los registros que ya hay, en su orden,
/// mediante un fichero temporal, llevado al disco, y un renombrado.
fn write_records(path: &Path, records: &[Option<Record>]) -> Result<(), String> {
    let mut text = format!("{HEADER}\n");
    for record in records.iter().flatten() {
        text.push_str(&record.to_line());
        text.push('\n');
    }
    let temporary = path.with_file_name(SUMMARY_TEMPORARY);
    let written = File::create(&temporary).and_then(|mut file| {
        file.write_all(text.as_bytes())?;
        file.sync_all()
    });
    written.map_err(|e| format!("no se puede escribir {}: {e}", temporary.display()))?;
    fs::rename(&temporary, path)
        .map_err(|e| format!("no se puede renombrar a {}: {e}", path.display()))
}

/// Lee, rellena y valida toda la tabla antes de lanzar nada: un fallo de la
/// plantilla o de la tabla es del usuario, no de un escenario. La huella de
/// cada escenario (`config_hash`) junta `--no-reads`, la del ejecutable, la
/// de cada fichero de entrada que usa (también el fichero demes de
/// `[founders]`), las versiones del entorno de la clave `python` de
/// `[founders]` y el texto rellenado. Un intérprete de la clave `python`
/// que no da sus versiones es un error del lote, antes de lanzar nada.
fn plan(options: &BatchOptions, executable_hash: &str) -> Result<Plan, String> {
    let template_name = options.template.display();
    let table_name = options.table.display();
    let template_text = fs::read_to_string(&options.template)
        .map_err(|e| format!("no se puede leer la plantilla {template_name}: {e}"))?;
    let table_text = fs::read_to_string(&options.table)
        .map_err(|e| format!("no se puede leer la tabla {table_name}: {e}"))?;
    let pieces =
        parse_template(&template_text).map_err(|e| format!("plantilla {template_name}, {e}"))?;
    let table = parse_table(&table_text).map_err(|e| format!("tabla {table_name}: {e}"))?;
    for piece in &pieces {
        if let Piece::Hole(name) = piece
            && !table.columns.contains(name)
        {
            return Err(format!(
                "plantilla {template_name}: el hueco «{{{{{name}}}}}» no tiene columna en {table_name}"
            ));
        }
    }
    for column in &table.columns {
        let used = pieces
            .iter()
            .any(|piece| matches!(piece, Piece::Hole(name) if name == column));
        if column != ID_COLUMN && !used {
            return Err(format!(
                "tabla {table_name}: la columna «{column}» no aparece como hueco en {template_name}"
            ));
        }
    }
    let id_index = table
        .columns
        .iter()
        .position(|c| c == ID_COLUMN)
        .unwrap_or(0);
    let base = options
        .template
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let base = base
        .canonicalize()
        .map_err(|e| format!("{}: {e}", base.display()))?;
    let mut fingerprints: BTreeMap<PathBuf, String> = BTreeMap::new();
    // Las versiones del entorno de cada intérprete de la clave `python`.
    let mut environments: BTreeMap<PathBuf, String> = BTreeMap::new();
    let mut first_line: BTreeMap<String, usize> = BTreeMap::new();
    let mut template_seed = false;
    let mut scenarios = Vec::new();
    for (line, values) in &table.rows {
        let id = values[id_index].clone();
        let here = || format!("tabla {table_name}, línea {line}");
        check_id(&id).map_err(|e| format!("{}: {e}", here()))?;
        if let Some(previous) = first_line.insert(id.clone(), *line) {
            return Err(format!(
                "{}: scenario_id «{id}» repetido (ya en la línea {previous})",
                here()
            ));
        }
        let mut filled = String::with_capacity(template_text.len());
        for piece in &pieces {
            match piece {
                Piece::Text(text) => filled.push_str(text),
                Piece::Hole(name) => {
                    let column = table.columns.iter().position(|c| c == name).unwrap_or(0);
                    filled.push_str(&values[column]);
                }
            }
        }
        let scenario = Scenario::parse(&filled, &base)
            .map_err(|e| format!("{} (escenario {id}): {e}", here()))?;
        // El modelo demes no se valida aquí: lo valida el ayudante, escenario
        // a escenario, y un modelo inválido deja su escenario `failed`
        // (V2-LOT-03). El fichero demes y el mapa ya están en `input_files`.
        template_seed |= scenario.seed.is_some();
        let mut hasher = blake3::Hasher::new();
        hasher.update(format!("no_reads {}\n", options.no_reads).as_bytes());
        hasher.update(format!("executable {executable_hash}\n").as_bytes());
        for input in scenario.input_files() {
            let fingerprint = fingerprints
                .entry(input.to_path_buf())
                .or_insert_with(|| file_fingerprint(input));
            hasher.update(format!("input {fingerprint}\n").as_bytes());
        }
        // Con la clave `python`, las versiones de su entorno (V2-LOT-03),
        // preguntadas una vez por intérprete. Con uv, el entorno lo fija el
        // bloqueo que va dentro del ejecutable, cuya huella ya cuenta.
        if let Some(python) = scenario.founders.as_ref().and_then(|f| f.python.as_ref()) {
            if !environments.contains_key(python) {
                let versions = interpreter_versions(python)
                    .map_err(|e| format!("{} (escenario {id}): [founders] python: {e}", here()))?;
                let text = format!(
                    "python {} msprime {} tskit {} demes {} numpy {}",
                    versions.python,
                    versions.msprime,
                    versions.tskit,
                    versions.demes,
                    versions.numpy
                );
                environments.insert(python.clone(), text);
            }
            hasher.update(format!("python_environment {}\n", environments[python]).as_bytes());
        }
        hasher.update(b"\n");
        hasher.update(filled.as_bytes());
        scenarios.push(Planned {
            seed: scenario_seed(options.seed, &id),
            config_hash: hasher.finalize().to_hex()[..16].to_owned(),
            id,
            filled,
        });
    }
    Ok(Plan {
        scenarios,
        base,
        template_seed,
    })
}

/// Comprueba que `output` es un lote de gps o no tiene nada del usuario, y
/// lo crea. Devuelve su ruta absoluta.
fn prepare_output(output: &Path) -> Result<PathBuf, String> {
    match fs::read_dir(output) {
        Ok(entries) => {
            let mut foreign = false;
            for entry in entries {
                let entry = entry.map_err(|e| format!("{}: {e}", output.display()))?;
                let name = entry.file_name();
                foreign |= !name.to_str().is_some_and(|n| OWN_NAMES.contains(&n));
            }
            let summary = output.join(SUMMARY);
            if foreign && !summary.exists() {
                return Err(format!(
                    "la salida {} existe, no está vacía y no es un lote de gps (no tiene \
                     {SUMMARY}); no se toca: usa otra salida",
                    output.display()
                ));
            }
            // La cabecera se mira antes de crear nada en un directorio ajeno.
            read_records(&summary)?;
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(format!("la salida {}: {e}", output.display())),
    }
    fs::create_dir_all(output.join(CONFIGS))
        .map_err(|e| format!("no se puede crear {}: {e}", output.display()))?;
    output
        .canonicalize()
        .map_err(|e| format!("{}: {e}", output.display()))
}

/// Toma el cerrojo del lote; se suelta al cerrarse el fichero (también si
/// el proceso muere). Los procesos de trabajo no lo heredan.
fn lock(output: &Path) -> Result<File, String> {
    let path = output.join(LOCK);
    let file = OpenOptions::new()
        .create(true)
        .truncate(false)
        .write(true)
        .open(&path)
        .map_err(|e| format!("no se puede abrir {}: {e}", path.display()))?;
    match file.try_lock() {
        Ok(()) => Ok(file),
        Err(fs::TryLockError::WouldBlock) => Err(format!(
            "otro gps batch está trabajando en {}; espera a que termine o usa otra salida",
            output.display()
        )),
        Err(fs::TryLockError::Error(e)) => {
            Err(format!("no se puede bloquear {}: {e}", path.display()))
        }
    }
}

/// Suma de los tamaños de los ficheros de un directorio, recursiva.
fn directory_bytes(dir: &Path) -> std::io::Result<u64> {
    let mut total = 0;
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        let metadata = entry.metadata()?;
        total += if metadata.is_dir() {
            directory_bytes(&entry.path())?
        } else {
            metadata.len()
        };
    }
    Ok(total)
}

/// Una línea y sin tabuladores, para caber en una celda de `batch.tsv`.
fn one_line(text: &str) -> String {
    let joined = text.split_whitespace().collect::<Vec<_>>().join(" ");
    joined.chars().take(500).collect()
}

/// Lo que dice qué pasó en el error estándar de un `gps run` fallido: desde
/// la línea de `gps: error` hasta el final (un error de varias líneas, como
/// el del ayudante de Python con su `stderr`, V2-AYU-05, sigue en las
/// siguientes) o, si murió de otro modo (un pánico, un aborto por memoria),
/// todo lo que escribió; nunca la nota de `RUST_BACKTRACE` ni las líneas
/// de aviso ([`is_warning`]).
fn error_line(stderr: &str) -> String {
    let from = stderr
        .lines()
        .position(|l| l.starts_with("gps: error"))
        .unwrap_or(0);
    stderr
        .lines()
        .skip(from)
        .filter(|l| {
            !l.trim().is_empty()
                && !l.starts_with("note: run with `RUST_BACKTRACE")
                && !is_warning(l)
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// Una línea de aviso: de gps (`gps: aviso`) o del ayudante de Python dentro
/// del mensaje de su fallo (`aviso: `, V2-AYU-05). No entra en la columna
/// `error`: varios avisos llenarían sus 500 caracteres y taparían el error.
fn is_warning(line: &str) -> bool {
    line.starts_with("gps: aviso") || line.starts_with("aviso: ")
}

/// Lo que comparten todos los escenarios de una ejecución del lote.
struct Context<'a> {
    options: &'a BatchOptions,
    executable: &'a Path,
    base: &'a Path,
    /// `<lote>`, absoluto.
    output: &'a Path,
}

/// Ejecuta un escenario en su proceso de trabajo y, si va bien, la orden
/// `--after`, en un directorio de trabajo propio de este intento. Nunca
/// falla: el fallo se anota en el registro. Devuelve también el directorio
/// de trabajo si `gps run` lo dejó terminado (aunque `--after` fallara).
fn execute(planned: &Planned, context: &Context) -> (Record, Option<PathBuf>) {
    let options = context.options;
    let work = context
        .output
        .join(WORK)
        .join(format!("{}.{}", planned.id, unique_tag()));
    let mut record = Record {
        id: planned.id.clone(),
        seed: planned.seed.to_hex(),
        status: "failed".to_owned(),
        seconds: String::new(),
        bytes: String::new(),
        vcf: String::new(),
        config_hash: planned.config_hash.clone(),
        error: String::new(),
    };
    let start = Instant::now();
    let outcome = (|| -> Result<(), String> {
        let config = context
            .output
            .join(CONFIGS)
            .join(format!("{}.toml", planned.id));
        fs::write(&config, &planned.filled)
            .map_err(|e| format!("no se puede escribir {}: {e}", config.display()))?;
        let mut command = Command::new(context.executable);
        command
            .arg("run")
            .arg(&config)
            .arg("--output")
            .arg(&work)
            .args(["--seed", &planned.seed.to_hex()])
            .args(["--threads", &options.threads.to_string()])
            .arg("--config-base")
            .arg(context.base)
            .stdout(Stdio::null())
            .stderr(Stdio::piped());
        if options.no_reads {
            command.arg("--no-reads");
        }
        let output = command
            .output()
            .map_err(|e| format!("no se puede lanzar {}: {e}", context.executable.display()))?;
        // Los avisos del escenario (los de tamaño grande, por ejemplo) salen
        // por el `stderr` del lote con su id, una vez por intento: una fila
        // ya terminada que se salta al reanudar no se ejecuta ni avisa.
        for warning in String::from_utf8_lossy(&output.stderr)
            .lines()
            .filter_map(|line| line.strip_prefix("gps: aviso: "))
        {
            let _ = writeln!(
                std::io::stderr(),
                "gps: aviso en el escenario {}: {warning}",
                planned.id
            );
        }
        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr);
            return Err(format!(
                "gps run salió con {}: {}",
                output.status,
                error_line(&stderr)
            ));
        }
        let vcf_path = work.join("truth.vcf.gz");
        let vcf = fs::read(&vcf_path)
            .map_err(|e| format!("no se puede leer {}: {e}", vcf_path.display()))?;
        record.vcf = blake3::hash(&vcf).to_hex().to_string();
        if let Some(after) = &options.after {
            let status = Command::new("sh")
                .arg("-c")
                .arg(after)
                .env("GPS_SCENARIO_ID", &planned.id)
                .env("GPS_SCENARIO_DIR", &work)
                .env("GPS_SEED", planned.seed.to_hex())
                .status()
                .map_err(|e| format!("no se puede lanzar --after: {e}"))?;
            if !status.success() {
                return Err(format!("--after salió con {status}"));
            }
        }
        Ok(())
    })();
    record.seconds = format!("{:.3}", start.elapsed().as_secs_f64());
    let produced = work.is_dir();
    if produced {
        record.bytes = directory_bytes(&work).map_or_else(|_| String::new(), |b| b.to_string());
    } else {
        // Un `gps run` muerto de golpe (por memoria, por ejemplo) deja su
        // directorio a medias, `<work>.<marca>.gps-partial`; el siguiente
        // lote también lo limpiaría.
        remove_partials(&work);
    }
    match outcome {
        Ok(()) => record.status = "complete".to_owned(),
        Err(error) => record.error = one_line(&error),
    }
    (record, produced.then_some(work))
}

/// Borra los temporales que `gps run --output work` dejó junto a `work`.
fn remove_partials(work: &Path) {
    let (Some(parent), Some(name)) = (work.parent(), work.file_name().and_then(|n| n.to_str()))
    else {
        return;
    };
    let prefix = format!("{name}.");
    for entry in fs::read_dir(parent).into_iter().flatten().flatten() {
        let entry_name = entry.file_name();
        if entry_name
            .to_str()
            .is_some_and(|n| n.starts_with(&prefix) && n.ends_with(PARTIAL_SUFFIX))
        {
            let _ = fs::remove_dir_all(entry.path());
        }
    }
}

/// Lleva el directorio de trabajo de un escenario a su sitio.
fn put_in_place(work: &Path, dir: &Path) -> Result<(), String> {
    if fs::symlink_metadata(dir).is_ok() {
        return Err(format!(
            "{} apareció durante el lote y no es de este lote; no se toca",
            dir.display()
        ));
    }
    fs::rename(work, dir).map_err(|e| format!("no se puede renombrar a {}: {e}", dir.display()))
}

/// Lo que comparten los hilos del lote.
struct Shared<'a> {
    records: &'a mut Vec<Option<Record>>,
    write_error: Option<String>,
}

/// Escribe en `stdout` o `stderr` sin abortar si están cerrados (por
/// ejemplo, `gps batch … | head -1`): el lote sigue y `batch.tsv` manda.
macro_rules! say {
    ($stream:expr, $($arg:tt)*) => {{
        let _ = writeln!($stream, $($arg)*);
    }};
}

/// Ejecuta el lote. Devuelve error si algún escenario falló (el lote sigue
/// con los demás y `batch.tsv` los anota todos).
pub fn batch(options: &BatchOptions) -> Result<(), String> {
    let executable = std::env::current_exe()
        .map_err(|e| format!("no se encuentra el ejecutable de gps: {e}"))?;
    let executable_hash = fs::read(&executable)
        .map(|bytes| blake3::hash(&bytes).to_hex().to_string())
        .map_err(|e| format!("no se puede leer {}: {e}", executable.display()))?;
    let Plan {
        scenarios: planned,
        base,
        template_seed,
    } = plan(options, &executable_hash)?;
    if template_seed {
        say!(
            std::io::stderr(),
            "gps: aviso: la plantilla trae `seed`, que en el lote no cuenta: cada \
             escenario usa la semilla que sale de --seed y de su scenario_id"
        );
    }
    let output = prepare_output(&options.output)?;
    let _lock = lock(&output)?;
    let summary = output.join(SUMMARY);
    let previous = read_records(&summary)?;

    // Los terminados con la misma semilla y huella, y con su directorio, se
    // saltan; todo lo demás (fallidos, a medias, cambiados) se rehace.
    let mut records: Vec<Option<Record>> = planned
        .iter()
        .map(|p| {
            previous
                .iter()
                .find(|r| {
                    r.id == p.id
                        && r.status == "complete"
                        && r.seed == p.seed.to_hex()
                        && r.config_hash == p.config_hash
                        && output.join(&p.id).is_dir()
                })
                .cloned()
        })
        .collect();
    let pending: Vec<usize> = (0..planned.len())
        .filter(|&i| records[i].is_none())
        .collect();
    // Solo se borra lo que `batch.tsv` anota: lo demás es del usuario.
    let recorded: BTreeSet<&str> = previous.iter().map(|r| r.id.as_str()).collect();
    let mut stale = Vec::new();
    for &index in &pending {
        let id = &planned[index].id;
        let dir = output.join(id);
        if fs::symlink_metadata(&dir).is_ok() {
            if !recorded.contains(id.as_str()) {
                return Err(format!(
                    "{} existe y no es de este lote ({SUMMARY} no lo anota); no se toca: \
                     muévelo o cambia el scenario_id",
                    dir.display()
                ));
            }
            stale.push((dir, id));
        }
    }
    // Los obsoletos salen de su sitio de un solo renombrado a `.work`, que
    // se vacía después: ni un corte ni un borrado que falla a medias dejan
    // con el nombre de un escenario un directorio a medio borrar que
    // `batch.tsv` sigue dando por terminado (hasta la 0.9.0 se borraban en
    // su sitio; revisión de cierre de la 1.0, hallazgo M1 del área C).
    let work = output.join(WORK);
    if !stale.is_empty() {
        fs::create_dir_all(&work)
            .map_err(|e| format!("no se puede crear {}: {e}", work.display()))?;
    }
    for (dir, id) in stale {
        let target = work.join(format!("{id}.{}.stale", unique_tag()));
        fs::rename(&dir, &target)
            .map_err(|e| format!("no se puede apartar {}: {e}", dir.display()))?;
    }
    // Los escenarios anotados que ya no están en la tabla se conservan, sin
    // tocarlos, al final.
    let ids: BTreeSet<&str> = planned.iter().map(|p| p.id.as_str()).collect();
    records.extend(
        previous
            .iter()
            .filter(|r| !ids.contains(r.id.as_str()))
            .cloned()
            .map(Some),
    );
    write_records(&summary, &records)?;
    // Lo que haya en `.work` es de intentos anteriores o de los obsoletos;
    // si un huérfano sigue escribiendo allí, no se puede borrar del todo, y
    // no importa.
    let _ = fs::remove_dir_all(&work);
    fs::create_dir_all(&work).map_err(|e| format!("no se puede crear {}: {e}", work.display()))?;

    say!(
        std::io::stdout(),
        "gps: {} escenarios, {} ya terminados, {} por ejecutar",
        planned.len(),
        planned.len() - pending.len(),
        pending.len()
    );
    let context = Context {
        options,
        executable: &executable,
        base: &base,
        output: &output,
    };
    let next = AtomicUsize::new(0);
    let shared = Mutex::new(Shared {
        records: &mut records,
        write_error: None,
    });
    std::thread::scope(|scope| {
        for _ in 0..options.jobs.max(1).min(pending.len()) {
            scope.spawn(|| {
                loop {
                    let slot = next.fetch_add(1, Ordering::SeqCst);
                    let Some(&index) = pending.get(slot) else {
                        break;
                    };
                    let (mut record, work) = execute(&planned[index], &context);
                    let mut guard = shared
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner);
                    // Primero se anota y después se pone en su sitio: todo
                    // `<lote>/<id>` que exista lo anota `batch.tsv`.
                    guard.records[index] = Some(record.clone());
                    let mut written = write_records(&summary, guard.records);
                    if written.is_ok()
                        && let Some(work) = work
                        && let Err(e) = put_in_place(&work, &output.join(&record.id))
                    {
                        record.status = "failed".to_owned();
                        record.error = one_line(&e);
                        guard.records[index] = Some(record.clone());
                        written = write_records(&summary, guard.records);
                    }
                    if let Err(e) = written
                        && guard.write_error.is_none()
                    {
                        guard.write_error = Some(e);
                    }
                    say!(
                        std::io::stdout(),
                        "{}\t{}\t{}",
                        record.id,
                        record.status,
                        record.seconds
                    );
                    if record.status != "complete" {
                        say!(
                            std::io::stderr(),
                            "gps: error en el escenario {}: {}",
                            record.id,
                            record.error
                        );
                    }
                }
            });
        }
    });
    let Shared {
        records,
        write_error,
    } = shared
        .into_inner()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some(e) = write_error {
        return Err(e);
    }
    let failed = records[..planned.len()]
        .iter()
        .flatten()
        .filter(|r| r.status != "complete")
        .count();
    if failed > 0 {
        return Err(format!("{failed} de {} escenarios fallaron", planned.len()));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// La columna `error` dice qué pasó (C-12 de la revisión de cierre):
    /// la línea `gps: error`, o la primera de un pánico o un aborto, nunca
    /// la nota final de `RUST_BACKTRACE`.
    #[test]
    fn the_error_column_keeps_the_line_that_says_what_happened() {
        let note = "note: run with `RUST_BACKTRACE=1` environment variable to display a backtrace";
        assert_eq!(
            error_line("gps: aviso: algo\ngps: error: falta la semilla\n"),
            "gps: error: falta la semilla"
        );
        assert_eq!(
            error_line(&format!(
                "\nthread 'main' panicked at src/x.rs:1:1:\ncapacity overflow\n{note}\n"
            )),
            "thread 'main' panicked at src/x.rs:1:1: capacity overflow"
        );
        assert_eq!(
            error_line("memory allocation of 1000 bytes failed\n"),
            "memory allocation of 1000 bytes failed"
        );
        assert_eq!(error_line(""), "");
        // Un error de varias líneas (el del ayudante de Python lleva su
        // `stderr` en las siguientes, V2-AYU-05) se conserva entero.
        assert_eq!(
            error_line(
                "aviso: numpy 2.0 en vez de la versión fijada\n\
                 gps: error: el ayudante de Python (msprime) salió con el código 2:\n\
                 el modelo demes no es válido\n\n"
            ),
            "gps: error: el ayudante de Python (msprime) salió con el código 2: el modelo \
             demes no es válido"
        );
        // Los avisos del ayudante dentro del mensaje de su fallo, y los de gps
        // de antes, no entran: con cuatro versiones distintas llenaban los 500
        // caracteres de la celda y el error real se perdía (menor 3 de la
        // revisión de la entrega 20).
        let warning = "aviso: numpy 9.9.9 en vez de la versión fijada 2.5.5; la misma semilla \
                       solo da los mismos fundadores con las versiones fijadas";
        let stderr = format!(
            "gps: aviso: [founders] recombination_map m.txt: la secuencia «chr1» empieza en \
             la posición 5\n\
             gps: error: el ayudante de Python (msprime) salió con el código 2:\n\
             {warning}\n{warning}\n{warning}\n{warning}\n\
             el modelo demes no es válido: start_size debe ser positivo\n"
        );
        let cell = one_line(&error_line(&stderr));
        assert_eq!(
            cell,
            "gps: error: el ayudante de Python (msprime) salió con el código 2: el modelo \
             demes no es válido: start_size debe ser positivo"
        );
    }

    #[test]
    fn template_holes_are_found_with_optional_spaces() {
        assert_eq!(
            parse_template("a = {{ x }}\nb = {{y}}").unwrap(),
            vec![
                Piece::Text("a = ".into()),
                Piece::Hole("x".into()),
                Piece::Text("\nb = ".into()),
                Piece::Hole("y".into()),
            ]
        );
    }

    #[test]
    fn malformed_holes_name_their_line() {
        let open = parse_template("a = 1\nb = {{x").unwrap_err();
        assert!(open.contains("línea 2") && open.contains("sin"), "{open}");
        let name = parse_template("\n\nb = {{a b}}").unwrap_err();
        assert!(
            name.contains("línea 3") && name.contains("no válido"),
            "{name}"
        );
        assert!(parse_template("b = {{}}").is_err());
    }

    #[test]
    fn ids_must_be_directory_names() {
        for good in ["a", "r0_001", "x-1.2", "_a", "batch", "batch.tsv2"] {
            assert!(check_id(good).is_ok(), "{good}");
        }
        for bad in ["", ".a", "-a", "a/b", "a b", "..", "x.gps-partial", "é"] {
            assert!(check_id(bad).is_err(), "{bad}");
        }
    }

    /// Los nombres propios del lote no valen como identificador, aunque
    /// cumplan la forma de un nombre de directorio.
    #[test]
    fn the_batch_own_names_are_reserved() {
        for reserved in ["batch.tsv", "batch.tsv.tmp", "batch.lock"] {
            let error = check_id(reserved).unwrap_err();
            assert!(error.contains("propio lote"), "{reserved}: {error}");
        }
    }

    /// Una marca de orden de bytes al principio no entra en el nombre de la
    /// primera columna; un tabulador al final de la cabecera es un error que
    /// lo dice.
    #[test]
    fn a_byte_order_mark_is_dropped_and_a_trailing_tab_is_named() {
        let table = parse_table("\u{feff}scenario_id\tx\na\t1\n").unwrap();
        assert_eq!(table.columns, ["scenario_id", "x"]);
        let error = parse_table("scenario_id\tx\t\na\t1\t\n").err().unwrap();
        assert!(
            error.contains("columna 3") && error.contains("tabulador"),
            "{error}"
        );
    }

    #[test]
    fn the_scenario_seed_depends_on_the_id_and_the_root_only() {
        let root = RootSeed::from_bytes([7; 32]);
        let other = RootSeed::from_bytes([8; 32]);
        assert_eq!(scenario_seed(root, "a"), scenario_seed(root, "a"));
        assert_ne!(scenario_seed(root, "a"), scenario_seed(root, "b"));
        assert_ne!(scenario_seed(root, "a"), scenario_seed(other, "a"));
    }
}
