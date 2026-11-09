//! Misma configuración, semilla y versión dan **bytes idénticos** en todas
//! las salidas con cualquier número de hilos; otra semilla da otra cosa.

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
[reads]
coverage = 4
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
}
