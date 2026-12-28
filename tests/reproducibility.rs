//! Misma configuración, semilla y versión dan **bytes idénticos** en todas
//! las salidas con cualquier número de hilos; otra semilla da otra cosa. La
//! configuración lleva microsatélites plantados, deslizamiento, tartamudeo,
//! PCR con curva de composición y tartamudeo clonal y, desde la entrega 6,
//! estructurales de las cuatro clases, explícitos y simbólicos; desde la
//! entrega 6b, duplicaciones dispersas, invertidas y con divergencia.

mod common;

use std::fs;
use std::path::Path;

use common::{SEED, gps, run_ok, tree, workdir};

const CONFIG: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 30000 }, { id = "chr2", length = 4000 }]
[snvs]
snps = 300
indels = 60
[[populations]]
id = "A"
size = 7
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[[populations]]
id = "B"
size = 4
inbreeding = 0.2
frequencies = { model = "human_1000g_approx" }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "A"
per_mb = 1000
mean_extra_copies = 3.0
[[microsatellites.planted]]
motif = "AG"
per_mb = 600
mean_extra_copies = 4.0
[reads]
# 8× y no 4×: desde que la base de un error sale de la misma palabra
# (13/11/2026), con 4× no quedaba ningún resbalón clonal heredado.
coverage = 8
[reads.stutter]
step_weights = [0.05, 0.15, 0.6, 0.2]
rates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]
[reads.pcr]
duplicate_fraction = 0.3
cycles = 12
efficiency = 0.8
gc_curve = [[0.0, 0.6], [0.5, 1.0], [1.0, 0.6]]
homopolymer_pcr_fold = 10.0
[structural.deletions]
mean = 1.0
max_length = 1500
[structural.insertions]
mean = 0.5
[structural.tandem_duplications]
mean = 0.5
max_length = 400
copies = 3
divergence = 0.03
inverted_fraction = 0.5
[structural.inversions]
mean = 0.5
[structural.dispersed_duplications]
mean = 0.5
max_length = 1500
divergence = 0.03
divergence_indel_fraction = 0.3
inverted_fraction = 0.5
[output]
haplotypes = true
"#;

#[test]
fn one_and_eight_threads_give_identical_bytes_in_every_output() {
    let dir = workdir("reproducibility");
    fs::write(
        dir.join("config.toml"),
        format!("seed = \"{SEED}\"\n{CONFIG}"),
    )
    .unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("one"), 1);
    run_ok(&dir.join("config.toml"), &dir.join("eight"), 8);
    let one = tree(&dir.join("one"));
    let eight = tree(&dir.join("eight"));
    // reference.fa, truth.vcf.gz, su índice, scenario.json, 11 FASTA de
    // haplotipos y 22 FASTQ.
    assert_eq!(
        one.len(),
        4 + 11 + 22,
        "{:?}",
        one.keys().collect::<Vec<_>>()
    );
    assert_eq!(
        one.keys().collect::<Vec<_>>(),
        eight.keys().collect::<Vec<_>>()
    );
    for (path, bytes) in &one {
        assert!(
            bytes == &eight[path],
            "{} differs between 1 and 8 threads",
            path.display()
        );
    }

    // La semilla de la línea de órdenes manda sobre la del fichero, y otra
    // semilla cambia la verdad y las lecturas.
    let other = "0000000000000000000000000000000000000000000000000000000000000001";
    let output = dir.join("other");
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
        "--seed",
        other,
    ]);
    assert!(result.status.success());
    let changed = tree(&output);
    for name in ["truth.vcf.gz", "reference.fa", "reads/A_1_R1.fastq.gz"] {
        assert_ne!(changed[Path::new(name)], one[Path::new(name)], "{name}");
    }
    let scenario: serde_json::Value =
        serde_json::from_slice(&one[Path::new("scenario.json")]).unwrap();
    assert!(scenario["counts"]["stutter_events"].as_u64().unwrap() > 0);
    let pcr = &scenario["counts"]["pcr"];
    for key in [
        "duplicates",
        "gc_rejected_molecules",
        "clonal_lineage_inherited_slips",
        "clonal_net_steps_written",
    ] {
        assert!(pcr[key].as_u64().unwrap() > 0, "{key}: {pcr}");
    }
    assert!(
        scenario["counts"]["microsatellites"]["vcf_records"]
            .as_u64()
            .unwrap()
            > 20
    );
    let structural = &scenario["counts"]["structural"];
    assert!(
        structural["vcf_records"].as_u64().unwrap() > 10,
        "{structural}"
    );
    assert!(
        structural["vcf_symbolic_records"].as_u64().unwrap() > 0,
        "{structural}"
    );
    for key in [
        "dispersed_duplications",
        "inverted_duplications",
        "divergence_base_changes",
        "divergence_indels",
    ] {
        assert!(structural[key].as_u64().unwrap() > 0, "{key}: {structural}");
    }
}

/// **Con fundadores** (V2-LOT-01): misma configuración y semilla, con 1 y 8
/// hilos, dan los mismos bytes en todas las salidas **salvo los `.trees`**,
/// que tskit nunca escribe iguales (anota la fecha y un identificador
/// único): quedan fuera de la comparación de bytes y se comparan por sus
/// tablas, con el guion del juez de identidad (las particiones de copias de
/// cada sitio y las semillas de la procedencia). La configuración lleva
/// lecturas, estructurales y privadas sobre los fundadores. Otra semilla
/// cambia los fundadores. Muere si los `.trees` se comparan como bytes o si
/// algo más deja de ser idéntico.
#[test]
fn with_founders_every_output_but_the_trees_is_identical_across_threads() {
    use common::founders::{CONSTANT_MODEL, FoundersCase, founders_config, python};
    let dir = workdir("reproducibility_founders");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 4,
        population_size: 1000.0,
        snp_rate: 1e-6,
        recombination_rate: 1e-6,
        sequences: 2,
        length: 6000,
        seed: 190_401,
    };
    let config = founders_config(
        &case,
        "haplotypes = true\n[reads]\ncoverage = 2\n[private]\nsnp_mean = 1.0\n\
         [structural.deletions]\nmean = 0.5\n",
    );
    fs::write(dir.join("config.toml"), &config).unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("one"), 1);
    run_ok(&dir.join("config.toml"), &dir.join("eight"), 8);
    let one = tree(&dir.join("one"));
    let eight = tree(&dir.join("eight"));
    assert_eq!(
        one.keys().collect::<Vec<_>>(),
        eight.keys().collect::<Vec<_>>()
    );
    let trees: Vec<&Path> = one
        .keys()
        .filter(|path| path.starts_with("trees"))
        .map(|path| path.as_path())
        .collect();
    assert_eq!(trees.len(), 2, "{trees:?}");
    // reference.fa, truth.vcf.gz, su índice, scenario.json, 4 FASTA de
    // haplotipos, 8 FASTQ y 2 genealogías.
    assert_eq!(one.len(), 4 + 4 + 8 + 2, "{:?}", one.keys());
    for (path, bytes) in &one {
        if path.starts_with("trees") {
            continue;
        }
        assert!(
            bytes == &eight[path],
            "{} differs between 1 and 8 threads",
            path.display()
        );
    }
    let tables = |run: &str| {
        python(
            "partitions.py",
            &[dir.join(run).join("trees").display().to_string()],
        )
    };
    assert_eq!(tables("one"), tables("eight"));
    let scenario: serde_json::Value =
        serde_json::from_slice(&one[Path::new("scenario.json")]).unwrap();
    assert!(scenario["founders"]["counts"]["sites"].as_u64().unwrap() > 0);
    assert!(scenario["counts"]["private"]["placed"].as_u64().unwrap() > 0);
    assert!(scenario["counts"]["read_pairs"].as_u64().unwrap() > 0);

    let other = "0000000000000000000000000000000000000000000000000000000000000001";
    let output = dir.join("other");
    let result = gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
        "--seed",
        other,
        "--no-reads",
    ]);
    assert!(result.status.success());
    let changed = tree(&output);
    assert_ne!(
        changed[Path::new("truth.vcf.gz")],
        one[Path::new("truth.vcf.gz")]
    );
}

/// **Con autofecundación** (entrega 21, V2-LOT-01, V2-LOT-02), lo mismo: la
/// T de cada individuo y el retoque de cada secuencia salen de sus propios
/// ámbitos de la semilla raíz, así que con 1 y 8 hilos todas las salidas
/// salvo los `.trees` son idénticas byte a byte, incluido el bloque
/// `selfing` de `scenario.json`, y el retoque se aplicó a alguien (si no,
/// la prueba no diría nada de él).
#[test]
fn with_selfing_every_output_but_the_trees_is_identical_across_threads() {
    use common::founders::{CONSTANT_MODEL, FoundersCase, founders_config, with_selfing};
    let dir = workdir("reproducibility_selfing");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 8,
        population_size: 1000.0,
        snp_rate: 1e-6,
        recombination_rate: 1e-6,
        sequences: 3,
        length: 5000,
        seed: 210_401,
    };
    let config = with_selfing(
        &founders_config(&case, "haplotypes = true\n[reads]\ncoverage = 2\n"),
        0.7,
    );
    fs::write(dir.join("config.toml"), &config).unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("one"), 1);
    run_ok(&dir.join("config.toml"), &dir.join("eight"), 8);
    let one = tree(&dir.join("one"));
    let eight = tree(&dir.join("eight"));
    assert_eq!(
        one.keys().collect::<Vec<_>>(),
        eight.keys().collect::<Vec<_>>()
    );
    let mut compared = 0;
    for (path, bytes) in &one {
        if path.starts_with("trees") {
            continue;
        }
        compared += 1;
        assert!(
            bytes == &eight[path],
            "{} differs between 1 and 8 threads",
            path.display()
        );
    }
    assert!(compared > 10, "{compared}");
    let scenario: serde_json::Value =
        serde_json::from_slice(&one[Path::new("scenario.json")]).unwrap();
    let equalized: usize = scenario["founders"]["selfing"]["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i["equalized_sequences"].as_array().unwrap().len())
        .sum();
    assert!(equalized > 0, "{}", scenario["founders"]["selfing"]);
}

/// Las salidas de dos directorios, salvo los `.trees` (tskit anota fecha e
/// identificador), byte a byte; devuelve cuántas comparó.
fn same_but_trees(left: &Path, right: &Path) -> usize {
    let one = tree(left);
    let other = tree(right);
    assert_eq!(
        one.keys().collect::<Vec<_>>(),
        other.keys().collect::<Vec<_>>()
    );
    let mut compared = 0;
    for (path, bytes) in &one {
        if path.starts_with("trees") {
            continue;
        }
        compared += 1;
        assert!(
            bytes == &other[path],
            "{} differs between {} and {}",
            path.display(),
            left.display(),
            right.display()
        );
    }
    compared
}

/// **Con *indels* y estructurales de los fundadores** (entrega 22,
/// V2-LOT-02): la clase y la forma de cada alelo salen de ámbitos propios
/// de la semilla raíz por secuencia (`founders_conversion`,
/// `founders_indel`, `founders_structural`), así que con 1 y 8 hilos todas
/// las salidas salvo los `.trees` son idénticas byte a byte, también con
/// autofecundación, estructurales sorteados por copia, variantes privadas y
/// lecturas. Exige que haya *indels* y estructurales convertidos.
#[test]
fn with_converted_founders_every_output_but_the_trees_is_identical_across_threads() {
    use common::founders::{
        CONSTANT_MODEL, FoundersCase, founders_config, with_conversion, with_selfing,
    };
    let dir = workdir("reproducibility_conversion");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 8,
        population_size: 1000.0,
        snp_rate: 1e-6,
        recombination_rate: 1e-6,
        sequences: 3,
        length: 5000,
        seed: 220_401,
    };
    let config = with_selfing(
        &with_conversion(
            &founders_config(
                &case,
                "haplotypes = true\n[reads]\ncoverage = 2\n\
                 [private]\nsnp_mean = 2.0\nindel_mean = 1.0\n\
                 [structural.deletions]\nmean = 0.5\nmin_length = 50\nmax_length = 300\n",
            ),
            6e-7,
            2e-7,
            "max_length = 400",
        ),
        0.5,
    );
    fs::write(dir.join("config.toml"), &config).unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("one"), 1);
    run_ok(&dir.join("config.toml"), &dir.join("eight"), 8);
    let compared = same_but_trees(&dir.join("one"), &dir.join("eight"));
    assert!(compared > 10, "{compared}");
    let scenario: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.join("one/scenario.json")).unwrap()).unwrap();
    let converted = &scenario["founders"]["counts"]["converted"];
    assert!(converted["indels"].as_u64().unwrap() > 20, "{converted}");
    assert!(
        converted["structurals"].as_u64().unwrap() > 3,
        "{converted}"
    );
}

/// **`indel_rate = structural_rate = 0` es no pedirlos** (entrega 22): las
/// mismas salidas, byte a byte salvo los `.trees`, que sin las claves. Sin
/// conversión, msprime recibe la tasa de SNP y no se gasta ninguna palabra
/// de los ámbitos de la conversión, así que la verdad es la de la entrega
/// 21.
#[test]
fn zero_conversion_rates_are_the_same_as_no_keys() {
    use common::founders::{CONSTANT_MODEL, FoundersCase, founders_config, with_conversion};
    let dir = workdir("reproducibility_zero_conversion");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 6,
        population_size: 1000.0,
        snp_rate: 1e-6,
        recombination_rate: 1e-6,
        sequences: 2,
        length: 5000,
        seed: 220_402,
    };
    let base = founders_config(&case, "haplotypes = true\n[reads]\ncoverage = 2\n");
    let zero = with_conversion(&base, 0.0, 0.0, "");
    assert!(zero.contains("indel_rate = 0e0") && zero.contains("structural_rate = 0e0"));
    fs::write(dir.join("without.toml"), &base).unwrap();
    fs::write(dir.join("zero.toml"), &zero).unwrap();
    run_ok(&dir.join("without.toml"), &dir.join("without"), 2);
    run_ok(&dir.join("zero.toml"), &dir.join("zero"), 2);
    let compared = same_but_trees(&dir.join("without"), &dir.join("zero"));
    assert!(compared > 5, "{compared}");
}

/// **Con microsatélites ligados** (entrega 23, V2-LOT-02, V2-SSR-02): la
/// semilla de cada llamada de microsatélites sale del ámbito de msprime de
/// su secuencia y de la identidad de su grupo (repeticiones del antepasado
/// y máximo), no de un contador, así que con 1 y 8 hilos todas las salidas
/// salvo los `.trees` son idénticas byte a byte, también la tabla de tractos
/// y con autofecundación, conversión y lecturas; y los estados de los
/// tractos en los `.trees`, que lee `tests/founders/repeats.py`, también.
/// Exige que la genealogía haya mutado los microsatélites.
#[test]
fn with_linked_microsatellites_every_output_but_the_trees_is_identical_across_threads() {
    use common::founders::{
        CONSTANT_MODEL, FoundersCase, founders_config, python, with_conversion,
        with_microsatellites, with_selfing,
    };
    let dir = workdir("reproducibility_microsatellites");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 8,
        population_size: 1000.0,
        snp_rate: 1e-6,
        recombination_rate: 1e-6,
        sequences: 3,
        length: 8000,
        seed: 230_401,
    };
    let config = with_microsatellites(
        &with_selfing(
            &with_conversion(
                &founders_config(
                    &case,
                    "haplotypes = true\n[reads]\ncoverage = 2\n\
                     [private]\nsnp_mean = 2.0\nindel_mean = 1.0\n",
                ),
                6e-7,
                2e-7,
                "max_length = 400",
            ),
            0.5,
        ),
        5e-5,
        "write_tracts = true\n\
         [[microsatellites.planted]]\nmotif = \"A\"\nper_mb = 1500\nmean_extra_copies = 3.0\n\
         [[microsatellites.planted]]\nmotif = \"CA\"\nper_mb = 1000\nmean_extra_copies = 4.0",
    );
    fs::write(dir.join("config.toml"), &config).unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("one"), 1);
    run_ok(&dir.join("config.toml"), &dir.join("eight"), 8);
    let compared = same_but_trees(&dir.join("one"), &dir.join("eight"));
    assert!(compared > 10, "{compared}");
    assert!(dir.join("one/microsatellites.tsv").exists());
    let states = |run: &str| {
        python(
            "repeats.py",
            &[dir.join(run).join("trees").display().to_string()],
        )
    };
    assert_eq!(states("one"), states("eight"));
    let scenario: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.join("one/scenario.json")).unwrap()).unwrap();
    let counts = &scenario["founders"]["counts"]["microsatellites"];
    assert!(counts["calls"].as_u64().unwrap() > 3, "{counts}");
    assert!(counts["mutations"].as_u64().unwrap() > 30, "{counts}");
}
