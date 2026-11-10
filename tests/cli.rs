use std::process::Command;

fn gps(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(args)
        .output()
        .expect("the gps binary runs")
}

#[test]
fn version_prints_the_crate_version() {
    for flag in ["--version", "-V"] {
        let output = gps(&[flag]);
        assert!(output.status.success(), "flag: {flag}");
        assert_eq!(
            String::from_utf8(output.stdout).unwrap(),
            format!("gps {}\n", env!("CARGO_PKG_VERSION")),
            "flag: {flag}"
        );
        assert!(output.stderr.is_empty(), "flag: {flag}");
    }
}

#[test]
fn help_prints_the_usage_on_stdout() {
    for flag in ["--help", "-h"] {
        let output = gps(&[flag]);
        assert!(output.status.success(), "flag: {flag}");
        let stdout = String::from_utf8(output.stdout).unwrap();
        assert!(stdout.starts_with("gps: "), "flag: {flag}");
        assert!(stdout.contains("--version"), "flag: {flag}");
        assert!(output.stderr.is_empty(), "flag: {flag}");
    }
}

#[test]
fn an_unknown_argument_fails_with_the_usage_on_stderr() {
    for args in [&[][..], &["run"], &["--version", "--help"]] {
        let output = gps(args);
        assert_eq!(output.status.code(), Some(2), "args: {args:?}");
        assert!(output.stdout.is_empty(), "args: {args:?}");
        assert!(
            String::from_utf8(output.stderr).unwrap().contains("--help"),
            "args: {args:?}"
        );
    }
}

mod common;

use std::fs;

use common::{SEED, read_gz, run_ok, vcf_records, workdir};

const SMALL: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 5000 }]
[snvs]
snps = 40
indels = 10
[[populations]]
id = "P1"
size = 3
frequencies = { model = "uniform", min = 0.1, max = 0.5 }
"#;

/// Como `SMALL` pero con lecturas, tartamudeo, PCR y haplotipos, para que
/// la comparación entre `gps batch` y `gps run` los cubra.
const BATCH: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 5000 }]
[snvs]
snps = 40
indels = 10
[[populations]]
id = "P1"
size = 3
frequencies = { model = "uniform", min = 0.1, max = 0.5 }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "AC"
per_mb = 2000
mean_extra_copies = 3.0
[reads]
coverage = 3.0
[reads.stutter]
step_weights = [0.05, 0.15, 0.6, 0.2]
rates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]
[reads.pcr]
duplicate_fraction = 0.3
cycles = 10
efficiency = 0.9
gc_curve = [[0.0, 0.6], [0.5, 1.0], [1.0, 0.6]]
[output]
haplotypes = true
"#;

/// Un error sale en `stderr` con un mensaje claro y código distinto de cero,
/// y no deja nada con el nombre de la salida (ni el directorio temporal).
#[test]
fn a_failing_run_reports_on_stderr_and_leaves_no_output() {
    let dir = workdir("cli_failure");
    // Sin semilla.
    fs::write(dir.join("config.toml"), SMALL).unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    assert!(
        String::from_utf8(result.stderr)
            .unwrap()
            .contains("falta la semilla")
    );
    // Pide más SNP que posiciones: falla tras crear el directorio temporal.
    fs::write(
        dir.join("config.toml"),
        format!(
            "seed = \"{SEED}\"\n{}",
            SMALL.replace("snps = 40", "snps = 5001")
        ),
    )
    .unwrap();
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(
        stderr.contains("5001 SNP") && stderr.contains("5000 posiciones"),
        "{stderr}"
    );
    assert!(!out.exists());
    assert_eq!(
        fs::read_dir(&dir).unwrap().count(),
        1,
        "only the config remains"
    );
    // Una configuración mal escrita nombra el campo.
    fs::write(
        dir.join("config.toml"),
        SMALL.replace("size = 3", "sise = 3"),
    )
    .unwrap();
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    assert!(String::from_utf8(result.stderr).unwrap().contains("sise"));
}

#[test]
fn an_existing_output_is_never_overwritten() {
    let dir = workdir("cli_existing");
    fs::write(
        dir.join("config.toml"),
        format!("seed = \"{SEED}\"\n{SMALL}"),
    )
    .unwrap();
    let out = dir.join("out");
    fs::create_dir(&out).unwrap();
    fs::write(out.join("keep"), "x").unwrap();
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert_eq!(result.status.code(), Some(1));
    assert!(
        String::from_utf8(result.stderr)
            .unwrap()
            .contains("ya existe")
    );
    assert_eq!(fs::read_to_string(out.join("keep")).unwrap(), "x");
}

/// `gps batch`: un escenario por semilla, idéntico al de `gps run` con esa
/// semilla.
#[test]
fn batch_runs_one_scenario_per_seed() {
    let dir = workdir("cli_batch");
    fs::write(dir.join("config.toml"), BATCH).unwrap();
    let seeds = [
        SEED,
        "00000000000000000000000000000000000000000000000000000000000000aa",
    ];
    fs::write(
        dir.join("seeds.txt"),
        format!("# semillas\n{}\n\n{}\n", seeds[0], seeds[1].to_uppercase()),
    )
    .unwrap();
    let result = gps(&[
        "batch",
        dir.join("config.toml").to_str().unwrap(),
        "--seeds",
        dir.join("seeds.txt").to_str().unwrap(),
        "--output",
        dir.join("batch").to_str().unwrap(),
        "--threads",
        "2",
    ]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let stdout = String::from_utf8(result.stdout).unwrap();
    assert_eq!(
        stdout
            .lines()
            .filter(|l| l.contains("\tcomplete\t"))
            .count(),
        2,
        "{stdout}"
    );
    for seed in seeds {
        let single = dir.join(format!("single-{seed}"));
        fs::write(dir.join("one.toml"), format!("seed = \"{seed}\"\n{BATCH}")).unwrap();
        run_ok(&dir.join("one.toml"), &single, 1);
        let batched = dir.join("batch").join(seed);
        let single_tree = common::tree(&single);
        assert!(single_tree.len() > 5, "{:?}", single_tree.keys());
        assert_eq!(common::tree(&batched), single_tree);
    }
    let first = vcf_records(&read_gz(
        &dir.join("batch").join(seeds[0]).join("truth.vcf.gz"),
    ));
    let second = vcf_records(&read_gz(
        &dir.join("batch").join(seeds[1]).join("truth.vcf.gz"),
    ));
    assert_ne!(first, second);
    // La configuración del lote lleva microsatélites, tartamudeo y PCR: el
    // lote y `gps run` coinciden también en ellos.
    let scenario: serde_json::Value = serde_json::from_slice(
        &fs::read(dir.join("batch").join(seeds[0]).join("scenario.json")).unwrap(),
    )
    .unwrap();
    assert!(scenario["counts"]["pcr_duplicates"].as_u64().unwrap() > 0);
    assert!(
        first.iter().any(|record| record.contains("RUS=")),
        "{first:?}"
    );
}

/// La referencia se publica siempre como `reference.fa`, en mayúsculas, con
/// la N conservada y líneas de 60, aunque el FASTA suministrado venga en
/// minúsculas, con CRLF y líneas desiguales.
#[test]
fn the_reference_is_always_published_clean() {
    let dir = workdir("cli_reference");
    fs::write(
        dir.join("ref.fa"),
        ">chr1 something\r\nacgtn\r\nACGTACGTAC\r\nNNNN\r\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[[populations]]\nid = \"P\"\nsize = 1\n"
        ),
    )
    .unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("out"), 1);
    assert_eq!(
        fs::read_to_string(dir.join("out").join("reference.fa")).unwrap(),
        ">chr1\nACGTNACGTACGTACNNNN\n"
    );
    assert!(vcf_records(&read_gz(&dir.join("out").join("truth.vcf.gz"))).is_empty());
}

/// `scenario.json` lleva los parámetros efectivos, la semilla, la versión y
/// los recuentos realizados.
#[test]
fn scenario_json_records_parameters_seed_version_and_counts() {
    let dir = workdir("cli_scenario_json");
    fs::write(
        dir.join("config.toml"),
        format!("seed = \"{SEED}\"\n{SMALL}"),
    )
    .unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("out"), 1);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(dir.join("out").join("scenario.json")).unwrap())
            .unwrap();
    assert_eq!(scenario["seed"], SEED);
    assert_eq!(scenario["version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(scenario["parameters"]["ploidy"], 2);
    assert_eq!(
        scenario["parameters"]["snvs"]["generated"]["snps"]["exact"],
        40
    );
    assert_eq!(
        scenario["parameters"]["populations"][0]["individual_ids"][2],
        "P1_3"
    );
    let counts = &scenario["counts"];
    assert_eq!(counts["sites"], 50);
    assert_eq!(counts["snps"], 40);
    let records = vcf_records(&read_gz(&dir.join("out").join("truth.vcf.gz"))).len();
    assert_eq!(counts["vcf_records"], records);
    assert_eq!(scenario["individuals"].as_array().unwrap().len(), 3);
    let per_copy = &scenario["individuals"][0]["alternate_alleles_per_copy"];
    assert_eq!(per_copy.as_array().unwrap().len(), 2);
}
