#![forbid(unsafe_code)]

use std::path::PathBuf;
use std::process::ExitCode;

use genome_population_simulator::rng::RootSeed;
use genome_population_simulator::run::{RunOptions, batch, run};
use genome_population_simulator::{USAGE, VERSION};

/// Los argumentos de `run` y `batch`, ya separados.
struct Parsed {
    config: PathBuf,
    output: PathBuf,
    threads: usize,
    seed: Option<RootSeed>,
    seeds: Option<PathBuf>,
}

fn usage_error() -> ExitCode {
    eprint!("{USAGE}");
    ExitCode::from(2)
}

fn parse(args: &[String]) -> Result<Parsed, String> {
    let mut config = None;
    let mut output = None;
    let mut threads = None;
    let mut seed = None;
    let mut seeds = None;
    let mut iter = args.iter();
    while let Some(arg) = iter.next() {
        let mut value = |name: &str| {
            iter.next()
                .cloned()
                .ok_or_else(|| format!("{name} necesita un valor"))
        };
        match arg.as_str() {
            "--output" => output = Some(PathBuf::from(value("--output")?)),
            "--threads" => {
                let text = value("--threads")?;
                threads = Some(
                    text.parse::<usize>()
                        .ok()
                        .filter(|n| *n > 0)
                        .ok_or_else(|| format!("--threads necesita un entero positivo: {text}"))?,
                );
            }
            "--seed" => seed = Some(RootSeed::parse(&value("--seed")?)?),
            "--seeds" => seeds = Some(PathBuf::from(value("--seeds")?)),
            other if other.starts_with('-') => return Err(format!("opción desconocida: {other}")),
            other if config.is_none() => config = Some(PathBuf::from(other)),
            other => return Err(format!("argumento de más: {other}")),
        }
    }
    Ok(Parsed {
        config: config.ok_or("falta la configuración")?,
        output: output.ok_or("falta --output")?,
        threads: threads.unwrap_or_else(|| {
            std::thread::available_parallelism().map_or(1, std::num::NonZero::get)
        }),
        seed,
        seeds,
    })
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(command) = args.first() else {
        return usage_error();
    };
    match command.as_str() {
        "--version" | "-V" if args.len() == 1 => {
            println!("gps {VERSION}");
            ExitCode::SUCCESS
        }
        "--help" | "-h" if args.len() == 1 => {
            print!("{USAGE}");
            ExitCode::SUCCESS
        }
        "run" | "batch" if args.len() > 1 => {
            let parsed = match parse(&args[1..]) {
                Ok(parsed) => parsed,
                Err(error) => {
                    eprintln!("gps: {error}");
                    return usage_error();
                }
            };
            let result = if command == "run" {
                if parsed.seeds.is_some() {
                    eprintln!("gps: --seeds es de `gps batch`");
                    return usage_error();
                }
                run(
                    &parsed.config,
                    &RunOptions {
                        output: parsed.output,
                        threads: parsed.threads,
                        seed: parsed.seed,
                    },
                )
                .map(|summary| {
                    println!(
                        "gps: escenario terminado: {} registros en la verdad, {} parejas de lecturas",
                        summary.records, summary.read_pairs
                    );
                })
            } else {
                run_batch(&parsed)
            };
            match result {
                Ok(()) => ExitCode::SUCCESS,
                Err(error) => {
                    eprintln!("gps: error: {error}");
                    ExitCode::FAILURE
                }
            }
        }
        _ => usage_error(),
    }
}

fn run_batch(parsed: &Parsed) -> Result<(), String> {
    if parsed.seed.is_some() {
        return Err("--seed es de `gps run`; `gps batch` lee --seeds".to_owned());
    }
    let path = parsed.seeds.as_ref().ok_or("falta --seeds")?;
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("no se puede leer {}: {e}", path.display()))?;
    let seeds = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(RootSeed::parse)
        .collect::<Result<Vec<_>, _>>()?;
    if seeds.is_empty() {
        return Err(format!("{} no contiene ninguna semilla", path.display()));
    }
    let results = batch(&parsed.config, &seeds, &parsed.output, parsed.threads)?;
    let mut failures = 0;
    for (seed, result) in &results {
        match result {
            Ok(summary) => println!(
                "{}\tcomplete\t{} registros\t{} parejas",
                seed.to_hex(),
                summary.records,
                summary.read_pairs
            ),
            Err(error) => {
                failures += 1;
                println!("{}\tfailed", seed.to_hex());
                eprintln!("gps: error en la semilla {}: {error}", seed.to_hex());
            }
        }
    }
    if failures > 0 {
        return Err(format!(
            "{failures} de {} escenarios fallaron",
            results.len()
        ));
    }
    Ok(())
}
