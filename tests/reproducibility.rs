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
