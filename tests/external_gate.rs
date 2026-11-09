//! **Puerta externa** de la verdad con `bcftools` y `tabix` exactamente 1.24:
//!
//! 1. para cada individuo y cada copia, `bcftools consensus` con
//!    `truth.vcf.gz` reproduce byte a byte su FASTA de haplotipo;
//! 2. `bcftools norm -f reference.fa --check-ref e` no cambia ningún registro;
//! 3. el índice `truth.vcf.gz.tbi` responde a consultas por región.
//!
//! Las herramientas son jueces de prueba, nunca dependencias del simulador.
//! Si faltan o no son la 1.24, la prueba falla: la integración continua las
//! instala.

mod common;

use std::fs;
use std::path::Path;
use std::process::Command;

use common::{SEED, fasta_records, read_gz, run_ok, vcf_records, workdir};

fn tool(program: &str, args: &[&str]) -> std::process::Output {
    Command::new(program)
        .args(args)
        .output()
        .unwrap_or_else(|error| panic!("{program} must be installed (1.24): {error}"))
}

fn check_versions() {
    let bcftools = String::from_utf8(tool("bcftools", &["--version"]).stdout).unwrap();
    assert!(
        bcftools.starts_with("bcftools 1.24\n") && bcftools.contains("htslib 1.24"),
        "bcftools 1.24 is required: {bcftools}"
    );
    let tabix = String::from_utf8(tool("tabix", &["--version"]).stdout).unwrap();
    assert!(
        tabix.starts_with("tabix (htslib) 1.24\n"),
        "tabix 1.24: {tabix}"
    );
}

/// Las tres comprobaciones sobre una salida. Devuelve cuántos registros y
/// cuántas comparaciones de haplotipo se hicieron.
fn gate(out: &Path, ploidy: usize) -> (usize, usize) {
    let truth = out.join("truth.vcf.gz");
    let reference = out.join("reference.fa");
    let truth_text = read_gz(&truth);
    let records = vcf_records(&truth_text);

    let normalized = out.join("normalized.vcf");
    let norm = tool(
        "bcftools",
        &[
            "norm",
            "-f",
            reference.to_str().unwrap(),
            "--check-ref",
            "e",
            "-Ov",
            "-o",
            normalized.to_str().unwrap(),
            truth.to_str().unwrap(),
        ],
    );
    assert!(
        norm.status.success(),
        "{}",
        String::from_utf8_lossy(&norm.stderr)
    );
    let normalized_text = fs::read_to_string(&normalized).unwrap();
    assert_eq!(
        vcf_records(&normalized_text),
        records,
        "bcftools norm changed records"
    );
    fs::remove_file(&normalized).unwrap();

    let samples: Vec<String> = truth_text
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .unwrap()
        .split('\t')
        .skip(9)
        .map(str::to_owned)
        .collect();
    let mut compared = 0;
    for sample in &samples {
        let haplotypes = fasta_records(
            &fs::read_to_string(out.join("haplotypes").join(format!("{sample}.fa"))).unwrap(),
        );
        for copy in 1..=ploidy {
            let consensus = tool(
                "bcftools",
                &[
                    "consensus",
                    "-f",
                    reference.to_str().unwrap(),
                    "-s",
                    sample,
                    "-H",
                    &copy.to_string(),
                    truth.to_str().unwrap(),
                ],
            );
            assert!(
                consensus.status.success(),
                "{}",
                String::from_utf8_lossy(&consensus.stderr)
            );
            let consensus = fasta_records(&String::from_utf8(consensus.stdout).unwrap());
            assert!(!consensus.is_empty());
            for (sequence, lines) in consensus {
                assert_eq!(
                    haplotypes[&format!("{sample}#{copy}#{sequence}")],
                    lines,
                    "{sample} copy {copy} {sequence}"
                );
                compared += 1;
            }
        }
    }

    let sequences: Vec<String> = fasta_records(&fs::read_to_string(&reference).unwrap())
        .into_keys()
        .collect();
    for sequence in sequences {
        let region = tool("tabix", &[truth.to_str().unwrap(), &sequence]);
        assert!(region.status.success());
        let expected = records
            .iter()
            .filter(|record| record.split('\t').next() == Some(sequence.as_str()))
            .count();
        assert_eq!(
            String::from_utf8(region.stdout).unwrap().lines().count(),
            expected,
            "tabix region {sequence}"
        );
    }
    (records.len(), compared)
}

/// Referencia suministrada con N sueltas y en tramos, minúsculas y dos
/// secuencias, y una matriz densa de SNP e *indels* en dos poblaciones (una
/// con endogamia): muchos loci compuestos y registros fundidos.
#[test]
fn dense_generated_matrix_passes_the_external_gate() {
    check_versions();
    let dir = workdir("gate_dense");
    let mut fasta = String::from(">chrA\n");
    let mut state = 12345_u64;
    for index in 0..12_000 {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let base = if (5000..5040).contains(&index) || index % 997 == 0 {
            'n'
        } else {
            // Tiras de bases repetidas para que haya alineamientos.
            ['A', 'A', 'C', 'G', 'T', 'T'][(state >> 61) as usize % 6]
        };
        fasta.push(base);
        if index % 70 == 69 {
            fasta.push('\n');
        }
    }
    fasta.push_str("\n>chrB\nACGTTTTTGCA\nNNACGGGGGCATCAGTCAGTTTTACGA\n");
    fs::write(dir.join("ref.fa"), fasta).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            snps = 900
            indels = 700
            [[populations]]
            id = "P1"
            size = 6
            frequencies = {{ model = "uniform", min = 0.05, max = 0.6 }}
            [[populations]]
            id = "P2"
            size = 5
            inbreeding = 0.4
            frequencies = {{ model = "spectrum", components = [{{ fixed = 0.5, weight = 1 }}, {{ min = 0.01, max = 0.3, weight = 2, log = true }}] }}
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 4);
    let (records, compared) = gate(&out, 2);
    assert!(records > 1000, "{records}");
    assert_eq!(compared, 11 * 2 * 2);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert!(
        scenario["counts"]["vcf_fused_records"].as_u64().unwrap() > 20,
        "{scenario}"
    );
}

/// Haploides, triploides y de ploidía alta (6 y 10): el `GT` lleva tantas copias como la ploidía.
#[test]
fn other_ploidies_pass_the_external_gate() {
    check_versions();
    for ploidy in [1, 3, 6, 10] {
        let dir = workdir(&format!("gate_ploidy_{ploidy}"));
        fs::write(
            dir.join("config.toml"),
            format!(
                r#"
                seed = "{SEED}"
                ploidy = {ploidy}
                [reference]
                composition = {{ A = 0.4, C = 0.1, G = 0.1, T = 0.4 }}
                sequences = [{{ id = "c1", length = 8000 }}, {{ id = "c2", length = 300 }}]
                [snvs]
                snp_density = 0.03
                indel_density = 0.03
                [[populations]]
                id = "P"
                size = 4
                frequencies = {{ model = "uniform", min = 0.1, max = 0.9 }}
                [output]
                haplotypes = true
                "#
            ),
        )
        .unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 2);
        let (records, compared) = gate(&out, ploidy);
        assert!(records > 200, "{records}");
        assert_eq!(compared, 4 * ploidy * 2);
    }
}

/// Caso límite 18 de punta a punta: con frecuencia 1, todas las copias
/// llevan la inserción `399 G>GCCA` y la deleción `400 TACGGA>T`, que salen
/// en un registro `400 TACGGA>CCAT`; `bcftools` lo acepta sin cambiarlo y
/// `consensus` reproduce cada copia.
#[test]
fn insertion_before_a_deletion_anchor_passes_the_external_gate() {
    check_versions();
    let dir = workdir("gate_dt066");
    let mut bases = "C".repeat(398);
    bases.push_str("GTACGGACTTGACCA");
    fs::write(dir.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    fs::write(
        dir.join("sites.tsv"),
        "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
         chr1\t399\tG\tGCCA\tP1\t1\n\
         chr1\t400\tTACGGA\tT\tP1\t1\n\
         chr1\t408\tT\tA\tP1\t0.5\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            tsv = "sites.tsv"
            [[populations]]
            id = "P1"
            size = 3
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert!(
        records[0].starts_with("chr1\t400\t.\tTACGGA\tCCAT\t.\tPASS\t.\tGT\t1|1\t1|1\t1|1"),
        "{records:?}"
    );
    gate(&out, 2);
}
