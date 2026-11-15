#![forbid(unsafe_code)]

use std::io::Write;
use std::path::PathBuf;
use std::process::ExitCode;

use genome_population_simulator::batch::{BatchOptions, batch};
use genome_population_simulator::rng::RootSeed;
use genome_population_simulator::run::{RunOptions, run};
use genome_population_simulator::{USAGE, VERSION};

/// Los argumentos de `run` y `batch`, ya separados.
struct Parsed {
    positional: Vec<PathBuf>,
    output: PathBuf,
    threads: Option<usize>,
    jobs: Option<usize>,
    seed: Option<RootSeed>,
    config_base: Option<PathBuf>,
    no_reads: bool,
    after: Option<String>,
}

/// Escribe en `stdout` o `stderr` sin detenerse si están cerrados (por
/// ejemplo, `gps run … | head -1` o `2>&-`): `println!` y `eprintln!` dan un
/// pánico si la escritura falla, y un escenario ya terminado salía con
/// código 101 (hallazgo C-1 de la revisión de la versión 0.5.0). Lo que
/// manda es la salida y el código; el lote hace lo mismo.
macro_rules! say {
    ($stream:expr, $($arg:tt)*) => {{
        let _ = write!($stream, $($arg)*);
    }};
}

fn usage_error() -> ExitCode {
    say!(std::io::stderr(), "{USAGE}");
    ExitCode::from(2)
}

/// El tope de `--threads` y de `--jobs` (decisión del responsable,
/// 14/11/2026; F1-LOT-06): ningún uso legítimo pide más, y un valor absurdo
/// (`--threads 100000`) no terminaba.
const MAX_PARALLELISM: usize = 1024;

/// Un entero de 1 a [`MAX_PARALLELISM`]; si no, error de argumentos.
fn parallelism(name: &str, text: &str) -> Result<usize, String> {
    text.parse::<usize>()
        .ok()
        .filter(|n| (1..=MAX_PARALLELISM).contains(n))
        .ok_or_else(|| format!("{name} necesita un entero de 1 a {MAX_PARALLELISM}: {text}"))
}

/// Lo que piden los argumentos de `run` o `batch`: la ayuda o una ejecución.
enum Request {
    Help,
    Execute(Parsed),
}

fn parse(args: &[String]) -> Result<Request, String> {
    let mut parsed = Parsed {
        positional: Vec::new(),
        output: PathBuf::new(),
        threads: None,
        jobs: None,
        seed: None,
        config_base: None,
        no_reads: false,
        after: None,
    };
    let mut output = None;
    let mut iter = args.iter();
    while let Some(arg) = iter.next() {
        let mut value = |name: &str| {
            iter.next()
                .cloned()
                .ok_or_else(|| format!("{name} necesita un valor"))
        };
        match arg.as_str() {
            // Repetida es un error: antes valía la última sin decirlo
            // (hallazgo C-5 de la revisión de la versión 0.5.0).
            "--output" if output.is_some() => {
                return Err("--output aparece más de una vez; da una sola salida".to_owned());
            }
            "--output" => output = Some(PathBuf::from(value("--output")?)),
            "--threads" => {
                parsed.threads = Some(parallelism("--threads", &value("--threads")?)?);
            }
            "--jobs" => parsed.jobs = Some(parallelism("--jobs", &value("--jobs")?)?),
            "--seed" => parsed.seed = Some(RootSeed::parse(&value("--seed")?)?),
            "--config-base" => parsed.config_base = Some(PathBuf::from(value("--config-base")?)),
            "--after" => parsed.after = Some(value("--after")?),
            "--no-reads" => parsed.no_reads = true,
            // La ayuda, en cualquier posición; un argumento erróneo anterior
            // se informa antes.
            "--help" | "-h" => return Ok(Request::Help),
            other if other.starts_with('-') => return Err(format!("opción desconocida: {other}")),
            other => parsed.positional.push(PathBuf::from(other)),
        }
    }
    parsed.output = output.ok_or("falta --output")?;
    Ok(Request::Execute(parsed))
}

fn cores() -> usize {
    std::thread::available_parallelism().map_or(1, std::num::NonZero::get)
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(command) = args.first() else {
        return usage_error();
    };
    match command.as_str() {
        "--version" | "-V" if args.len() == 1 => {
            say!(std::io::stdout(), "gps {VERSION}\n");
            ExitCode::SUCCESS
        }
        "--help" | "-h" if args.len() == 1 => {
            say!(std::io::stdout(), "{USAGE}");
            ExitCode::SUCCESS
        }
        "run" | "batch" if args.len() > 1 => {
            let parsed = match parse(&args[1..]) {
                Ok(Request::Execute(parsed)) => parsed,
                Ok(Request::Help) => {
                    say!(std::io::stdout(), "{USAGE}");
                    return ExitCode::SUCCESS;
                }
                Err(error) => {
                    say!(std::io::stderr(), "gps: {error}\n");
                    return usage_error();
                }
            };
            let result = if command == "run" {
                run_one(parsed)
            } else {
                run_batch(parsed)
            };
            match result {
                Ok(()) => ExitCode::SUCCESS,
                Err(Failure::Usage(error)) => {
                    say!(std::io::stderr(), "gps: {error}\n");
                    usage_error()
                }
                Err(Failure::Run(error)) => {
                    say!(std::io::stderr(), "gps: error: {error}\n");
                    ExitCode::FAILURE
                }
            }
        }
        _ => usage_error(),
    }
}

/// Por qué no terminó bien una orden.
enum Failure {
    /// Los argumentos no valen: sale con el texto de uso y código 2.
    Usage(String),
    /// La orden falló al ejecutarse: código 1.
    Run(String),
}

impl From<String> for Failure {
    fn from(error: String) -> Self {
        Self::Run(error)
    }
}

fn misuse(text: &str) -> Failure {
    Failure::Usage(text.to_owned())
}

fn run_one(parsed: Parsed) -> Result<(), Failure> {
    if parsed.jobs.is_some() || parsed.after.is_some() {
        return Err(misuse("--jobs y --after son de `gps batch`"));
    }
    let [config] = &parsed.positional[..] else {
        return Err(misuse("`gps run` lleva una configuración"));
    };
    let summary = run(
        config,
        &RunOptions {
            output: parsed.output,
            threads: parsed.threads.unwrap_or_else(cores),
            seed: parsed.seed,
            config_base: parsed.config_base,
            no_reads: parsed.no_reads,
        },
    )?;
    say!(
        std::io::stdout(),
        "gps: escenario terminado: {} registros en la verdad, {} parejas de lecturas\n",
        summary.records,
        summary.read_pairs
    );
    Ok(())
}

fn run_batch(parsed: Parsed) -> Result<(), Failure> {
    if parsed.config_base.is_some() {
        return Err(misuse("--config-base es de `gps run`"));
    }
    let [template, table] = &parsed.positional[..] else {
        return Err(misuse("`gps batch` lleva una plantilla y una tabla"));
    };
    batch(&BatchOptions {
        template: template.clone(),
        table: table.clone(),
        output: parsed.output,
        seed: parsed
            .seed
            .ok_or_else(|| misuse("falta --seed (la raíz del lote)"))?,
        jobs: parsed.jobs.unwrap_or_else(cores),
        threads: parsed.threads.unwrap_or(1),
        no_reads: parsed.no_reads,
        after: parsed.after,
    })?;
    Ok(())
}
