//! **Puerta externa** de la verdad con `bcftools` y `tabix` exactamente 1.24
//! (F1-VER-06):
//!
//! 1. para cada individuo y cada copia, `bcftools consensus` con
//!    `truth.vcf.gz` reproduce byte a byte su FASTA de haplotipo;
//! 2. `bcftools norm -f reference.fa --check-ref e` no cambia ningún registro
//!    **sin microsatélite**;
//! 3. los registros **con microsatélite** (`RUS` en `INFO`), que llevan base
//!    de anclaje y tracto entero sin recortar, pasan la comprobación
//!    sustituta: `norm` los acepta, los recorta de verdad (lo cuenta la
//!    función y lo exigen las pruebas con microsatélites) y recortarlos no
//!    cambia ninguna secuencia de alelo reconstruida contra la referencia,
//!    como multiconjunto y copia a copia (caso límite 38b);
//! 4. el índice `truth.vcf.gz.tbi` responde a consultas por región.
//!
//! Las herramientas son jueces de prueba, nunca dependencias del simulador.
//! Si faltan o no son la 1.24, la prueba falla: la integración continua las
//! instala.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::Command;

use common::{SEED, fasta_records, read_gz, run_ok, vcf_records, workdir};
use genome_population_simulator::detection::{Criteria, Tract, detect};
use genome_population_simulator::reference::Reference;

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

/// Si un registro contiene un microsatélite.
fn is_repeat(record: &str) -> bool {
    record
        .split('\t')
        .nth(7)
        .is_some_and(|info| info.split(';').any(|field| field.starts_with("RUS=")))
}

/// Las secuencias de la referencia, ya unidas.
fn reference_sequences(path: &Path) -> BTreeMap<String, Vec<u8>> {
    fasta_records(&fs::read_to_string(path).unwrap())
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect()
}

/// Un registro leído: secuencia, posición base 0, `REF`, `ALT` y `GT`.
type Fields = (String, usize, Vec<u8>, Vec<Vec<u8>>, Vec<String>);

fn fields(record: &str) -> Fields {
    let f: Vec<&str> = record.split('\t').collect();
    (
        f[0].to_owned(),
        f[1].parse::<usize>().unwrap() - 1,
        f[3].as_bytes().to_vec(),
        f[4].split(',').map(|a| a.as_bytes().to_vec()).collect(),
        f[9..].iter().map(|g| (*g).to_owned()).collect(),
    )
}

/// **La comprobación sustituta** de un registro de microsatélite frente a su
/// forma recortada por `bcftools norm`: el mismo contig, la misma `REF`
/// reconstruida, el mismo multiconjunto de `ALT` reconstruidos y, copia a
/// copia, el mismo alelo. Devuelve si `norm` lo cambió.
fn substitute_check(
    original: &str,
    normalized: &str,
    sequences: &BTreeMap<String, Vec<u8>>,
) -> bool {
    let (chrom, pos, reference, alternates, genotypes) = fields(original);
    let (n_chrom, n_pos, n_reference, n_alternates, n_genotypes) = fields(normalized);
    assert_eq!(chrom, n_chrom, "{original}");
    let bases = &sequences[&chrom];
    let start = pos.min(n_pos);
    let end = (pos + reference.len()).max(n_pos + n_reference.len());
    let rebuild = |at: usize, length: usize, allele: &[u8]| {
        let mut out = bases[start..at].to_vec();
        out.extend_from_slice(allele);
        out.extend_from_slice(&bases[at + length..end]);
        out
    };
    assert_eq!(
        &bases[pos..pos + reference.len()],
        reference.as_slice(),
        "{original}"
    );
    assert_eq!(
        &bases[n_pos..n_pos + n_reference.len()],
        n_reference.as_slice(),
        "{normalized}"
    );
    let all = |at: usize, reference: &[u8], alternates: &[Vec<u8>]| -> Vec<Vec<u8>> {
        std::iter::once(reference)
            .chain(alternates.iter().map(Vec::as_slice))
            .map(|allele| rebuild(at, reference.len(), allele))
            .collect()
    };
    let before = all(pos, &reference, &alternates);
    let after = all(n_pos, &n_reference, &n_alternates);
    let mut sorted_before = before[1..].to_vec();
    let mut sorted_after = after[1..].to_vec();
    sorted_before.sort();
    sorted_after.sort();
    assert_eq!(
        sorted_before, sorted_after,
        "ALT changed: {original} -> {normalized}"
    );
    assert_eq!(genotypes.len(), n_genotypes.len());
    for (gt, n_gt) in genotypes.iter().zip(&n_genotypes) {
        for (a, b) in gt.split('|').zip(n_gt.split('|')) {
            let (a, b): (usize, usize) = (a.parse().unwrap(), b.parse().unwrap());
            assert_eq!(before[a], after[b], "{original} -> {normalized}");
        }
    }
    original != normalized
}

/// **Cada registro de microsatélite, uno a uno** (hallazgo de la revisión de
/// la entrega 2: la comprobación sustituta aceptaba registros ya
/// recortados). Los tractos se recalculan con la detección de la biblioteca
/// sobre `reference.fa` y los criterios publicados en `scenario.json`. Un
/// registro con `RUS` debe contener, por cada secuencia repetida que anuncia
/// (`RN`), un tracto entero con su base de anclaje y ese motivo, en orden;
/// si es exactamente ancla y tracto, cada `ALT` lleva `RB = len(ALT) − 1` y
/// `RUC = RB / RUL`. Devuelve cuántos registros comprobó.
fn check_repeat_records(
    out: &Path,
    records: &[String],
    sequences: &BTreeMap<String, Vec<u8>>,
) -> Result<usize, String> {
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let parameters = &scenario["parameters"]["microsatellites"];
    let repeat_records: Vec<&String> = records.iter().filter(|r| is_repeat(r)).collect();
    if parameters.is_null() {
        return if repeat_records.is_empty() {
            Ok(0)
        } else {
            Err("records with RUS without [microsatellites]".to_owned())
        };
    }
    let mut min_copies = [0; 6];
    for (slot, value) in min_copies
        .iter_mut()
        .zip(parameters["min_copies"].as_array().unwrap())
    {
        *slot = value.as_u64().unwrap() as usize;
    }
    let criteria = Criteria {
        min_copies,
        max_units: parameters["max_units"].as_u64().unwrap() as usize,
    };
    let reference = Reference::parse_fasta(&fs::read(out.join("reference.fa")).unwrap()).unwrap();
    let tracts = detect(&reference, &criteria);
    for record in &repeat_records {
        let (chrom, pos, reference_allele, alternates, _) = fields(record);
        let seq = reference.index_of(&chrom).unwrap();
        let end = pos + reference_allele.len();
        let info: BTreeMap<&str, Vec<&str>> = record
            .split('\t')
            .nth(7)
            .unwrap()
            .split(';')
            .filter_map(|f| f.split_once('='))
            .map(|(k, v)| (k, v.split(',').collect()))
            .collect();
        let rn: usize = info["RN"][0].parse().unwrap();
        let motifs = &info["RUS"][..rn];
        let contained: Vec<&Tract> = tracts
            .iter()
            .filter(|t| t.seq == seq && t.start > pos && t.end <= end)
            .collect();
        let mut next = 0;
        for motif in motifs {
            match contained[next..]
                .iter()
                .position(|t| t.motif == motif.as_bytes())
            {
                Some(found) => next += found + 1,
                None => {
                    return Err(format!(
                        "the record does not hold a whole {motif} tract with its anchor: {record}"
                    ));
                }
            }
        }
        if rn == 1
            && let [tract] = contained.as_slice()
            && tract.start == pos + 1
            && tract.end == end
        {
            let unit = tract.motif.len();
            for (index, alternate) in alternates.iter().enumerate() {
                let rb: usize = info["RB"][index].parse().unwrap();
                let ruc: f64 = info["RUC"][index].parse().unwrap();
                if rb != alternate.len() - 1 || ruc != rb as f64 / unit as f64 {
                    return Err(format!("wrong RB or RUC for ALT {}: {record}", index + 1));
                }
            }
        }
        assert_eq!(&sequences[&chrom][pos..end], reference_allele.as_slice());
    }
    Ok(repeat_records.len())
}

/// Lo que cuenta la puerta.
struct GateCounts {
    records: usize,
    compared: usize,
    repeats: usize,
    trimmed: usize,
    /// Cuántas veces `norm` sacó un registro antes que el anterior.
    reordered: usize,
}

/// Los registros que devuelve `norm`, por el número que la puerta escribió
/// en `ID` (y con `ID` vuelto a `.`), y los números en el orden de salida.
fn pair_by_number(normalized: &str) -> (BTreeMap<String, String>, Vec<usize>) {
    let mut by_number: BTreeMap<String, String> = BTreeMap::new();
    let mut order = Vec::new();
    for record in vcf_records(normalized) {
        let mut fields: Vec<&str> = record.split('\t').collect();
        let id = fields[2].to_owned();
        order.push(id[1..].parse::<usize>().unwrap());
        fields[2] = ".";
        assert!(
            by_number.insert(id, fields.join("\t")).is_none(),
            "{record}"
        );
    }
    (by_number, order)
}

/// Las comprobaciones sobre una salida. Devuelve cuántos registros, cuántas
/// comparaciones de haplotipo, cuántos registros de microsatélite, cuántos
/// de ellos recortó `norm` y cuántas veces los reordenó.
fn gate(out: &Path, ploidy: usize) -> GateCounts {
    let truth = out.join("truth.vcf.gz");
    let reference = out.join("reference.fa");
    let truth_text = read_gz(&truth);
    let records = vcf_records(&truth_text);
    let sequences = reference_sequences(&reference);

    // Cada registro lleva su número en `ID` antes de `norm`, que puede
    // reordenarlos; se emparejan por él.
    let numbered = out.join("numbered.vcf");
    let mut numbered_text = String::new();
    let mut number = 0;
    for line in truth_text.lines() {
        if line.starts_with('#') {
            numbered_text.push_str(line);
        } else {
            let mut fields: Vec<&str> = line.split('\t').collect();
            let id = format!("r{number}");
            number += 1;
            fields[2] = &id;
            numbered_text.push_str(&fields.join("\t"));
        }
        numbered_text.push('\n');
    }
    fs::write(&numbered, numbered_text).unwrap();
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
            numbered.to_str().unwrap(),
        ],
    );
    assert!(
        norm.status.success(),
        "{}",
        String::from_utf8_lossy(&norm.stderr)
    );
    let (by_number, order) = pair_by_number(&fs::read_to_string(&normalized).unwrap());
    assert_eq!(by_number.len(), records.len());
    let (mut repeats, mut trimmed) = (0, 0);
    for (number, original) in records.iter().enumerate() {
        let normalized = &by_number[&format!("r{number}")];
        if is_repeat(original) {
            repeats += 1;
            trimmed += usize::from(substitute_check(original, normalized, &sequences));
        } else {
            assert_eq!(original, normalized, "bcftools norm changed a record");
        }
    }
    fs::remove_file(&numbered).unwrap();
    fs::remove_file(&normalized).unwrap();
    check_repeat_records(out, &records, &sequences).unwrap();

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

    for sequence in sequences.keys() {
        let region = tool("tabix", &[truth.to_str().unwrap(), sequence]);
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
    GateCounts {
        records: records.len(),
        compared,
        repeats,
        trimmed,
        reordered: order.windows(2).filter(|pair| pair[0] > pair[1]).count(),
    }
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
    let GateCounts {
        records,
        compared,
        repeats,
        ..
    } = gate(&out, 2);
    assert_eq!(repeats, 0);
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
        let GateCounts {
            records, compared, ..
        } = gate(&out, ploidy);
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

/// Microsatélites plantados en la referencia simulada, con una matriz densa
/// (muchos SNV absorbidos en tractos), dos poblaciones (una con endogamia) y
/// ploidías 2 y 3: la puerta entera pasa, hay registros de microsatélite y
/// `bcftools norm` recorta de verdad alguno (caso límite 38b).
#[test]
fn planted_microsatellites_pass_the_external_gate() {
    check_versions();
    for ploidy in [2, 3] {
        let dir = workdir(&format!("gate_planted_{ploidy}"));
        let inbreeding = if ploidy == 2 { 0.5 } else { 0.0 };
        fs::write(
            dir.join("config.toml"),
            format!(
                r#"
                seed = "{SEED}"
                ploidy = {ploidy}
                [reference]
                composition = {{ A = 0.35, C = 0.15, G = 0.15, T = 0.35 }}
                sequences = [{{ id = "c1", length = 40000 }}, {{ id = "c2", length = 3000 }}]
                [snvs]
                snp_density = 0.03
                indel_density = 0.005
                [[populations]]
                id = "P1"
                size = 5
                frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
                [[populations]]
                id = "P2"
                size = 4
                inbreeding = {inbreeding}
                frequencies = {{ model = "uniform", min = 0.1, max = 0.4 }}
                [microsatellites]
                mean_steps = 2.0
                expansion_bias = 0.4
                [[microsatellites.planted]]
                motif = "A"
                per_mb = 600
                mean_extra_copies = 3.0
                [[microsatellites.planted]]
                motif = "CA"
                per_mb = 400
                mean_extra_copies = 4.0
                [[microsatellites.planted]]
                motif = "AAT"
                per_mb = 200
                mean_extra_copies = 2.0
                [output]
                haplotypes = true
                "#
            ),
        )
        .unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 3);
        let GateCounts {
            records,
            compared,
            repeats,
            trimmed,
            ..
        } = gate(&out, ploidy);
        assert!(records > 500, "{records}");
        assert_eq!(compared, 9 * ploidy * 2);
        assert!(repeats > 30, "{repeats}");
        assert!(trimmed > 20, "{trimmed} of {repeats}");
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        let counts = &scenario["counts"]["microsatellites"];
        assert!(counts["absorbed_sites"].as_u64().unwrap() > 5, "{counts}");
        assert_eq!(counts["vcf_records"], repeats);
    }
}

/// Una referencia escrita a mano con los casos límite de microsatélites, de
/// punta a punta y frente a `bcftools`:
///
/// - casos 29 y 30: `(CA)×10 A×12`, dos microsatélites pegados que comparten
///   frontera; cuando una copia cambia el izquierdo salen en **un registro**
///   con dos secuencias repetidas por alelo (`RN=2`);
/// - caso 27: la inserción `G>GT` en la base de anclaje de un `(CA)×10` se
///   absorbe y su alelo se anota `RUC=10.5;RB=21`;
/// - caso 24: una deleción anclada en la última base de un `(AAT)×6` no lo
///   toca: sale fundida con él, sin rechazar nada;
/// - caso 26: un SNV dentro de un `(GT)×8` es un alelo más del microsatélite;
/// - un SNV en la base de anclaje de un `A×10`: no lo toca y sale fundido;
/// - caso 22: un `A×12` pegado a una N no es microsatélite: no hay registro.
#[test]
fn hand_written_microsatellite_cases_pass_the_external_gate() {
    check_versions();
    let dir = workdir("gate_repeat_cases");
    let pieces = [
        "TGACTGCATGCTAGCATGCATCGATGCTAGTCAGTC", // 1-36
        "G",                                    // 37
        &"CA".repeat(10),                       // 38-57
        &"A".repeat(12),                        // 58-69
        "GTCGATCGTAGCTAGCATGCTAGCTGATCGTAGCTG", // 70-105
        &"CA".repeat(10),                       // 106-125, ancla G en 105
        "TCGATCGATGCTAGCTAGCATGCTAGCTAGCATGCG", // 126-161
        &"AAT".repeat(6),                       // 162-179
        "GCTAGCATCGATCGTAGCTAGCATCGATGCTAGCTC", // 180-215
        &"GT".repeat(8),                        // 216-231
        "CGATCGATCGTAGCTAGCATGCATGCTAGCTAGCTC", // 232-267
        &"A".repeat(10),                        // 268-277, ancla C en 267
        "GCATGCTAGCTAGCATCGATCGTAGCTAGCATGCTA", // 278-313
        "N",                                    // 314
        &"A".repeat(12),                        // 315-326
        "CGATCGTAGCTAGCATGCTAGCATCGATCGTAGCTAGCATGCTAGCATCGATC",
    ];
    let bases: String = pieces.concat();
    assert_eq!(&bases[104..105], "G");
    assert_eq!(&bases[266..267], "C");
    fs::write(dir.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    fs::write(
        dir.join("sites.tsv"),
        "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
         chr1\t105\tG\tGT\tP1\t0.4\n\
         chr1\t179\tTG\tT\tP1\t0.5\n\
         chr1\t222\tG\tC\tP1\t0.4\n\
         chr1\t267\tC\tT\tP1\t0.5\n",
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
            size = 12
            [microsatellites]
            mean_steps = 3.0
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    let at = |pos: usize| {
        records
            .iter()
            .find(|r| r.split('\t').nth(1) == Some(pos.to_string().as_str()))
            .unwrap_or_else(|| panic!("no record at {pos}: {records:#?}"))
    };
    // Casos 29 y 30: un registro desde el ancla del (CA)×10 que cubre los dos.
    let fused = at(37);
    let fields: Vec<&str> = fused.split('\t').collect();
    assert_eq!(fields[3], &bases[36..69], "{fused}");
    assert!(fields[7].starts_with("RN=2,"), "{fused}");
    assert!(fields[7].contains("RUS=CA,A,"), "{fused}");
    // Caso 27: el alelo T(CA)×10 anotado entero.
    let insertion = at(105);
    let fields: Vec<&str> = insertion.split('\t').collect();
    let mut expected = String::from("GT");
    expected.push_str(&"CA".repeat(10));
    let index = fields[4]
        .split(',')
        .position(|alt| alt == expected)
        .unwrap();
    let info: BTreeMap<&str, Vec<&str>> = fields[7]
        .split(';')
        .map(|field| {
            let (key, value) = field.split_once('=').unwrap();
            (key, value.split(',').collect())
        })
        .collect();
    assert_eq!(
        (info["RUC"][index], info["RB"][index]),
        ("10.5", "21"),
        "{insertion}"
    );
    // Caso 24: la deleción anclada en la última T del (AAT)×6 sale fundida.
    let deletion = at(161);
    assert!(
        deletion.split('\t').nth(3).unwrap().ends_with("AATG"),
        "{deletion}"
    );
    // Caso 26: el SNV del (GT)×8 es un ALT del registro del microsatélite.
    let snv = at(215);
    let mut absorbed = format!("C{}", "GT".repeat(8));
    absorbed.replace_range(7..8, "C");
    assert!(
        snv.split('\t')
            .nth(4)
            .unwrap()
            .split(',')
            .any(|alt| alt == absorbed),
        "{snv}"
    );
    // El SNV del ancla del A×10, fundido con él.
    let anchor = at(267);
    assert!(
        anchor
            .split('\t')
            .nth(4)
            .unwrap()
            .split(',')
            .any(|alt| alt.starts_with('T')),
        "{anchor}"
    );
    // Caso 22: nada tras la N.
    assert!(
        records
            .iter()
            .all(|r| r.split('\t').nth(1).unwrap().parse::<usize>().unwrap() < 300),
        "{records:#?}"
    );
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let counts = &scenario["counts"]["microsatellites"];
    assert_eq!(counts["detected"], 6, "{counts}");
    assert_eq!(counts["absorbed_sites"], 2, "{counts}");
    let GateCounts {
        repeats, trimmed, ..
    } = gate(&out, 2);
    assert!(repeats >= 5 && trimmed >= 3, "{repeats} {trimmed}");
}

/// **La puerta rechaza registros de microsatélite ya recortados.** La verdad
/// buena pasa; la misma verdad pasada por `bcftools norm` (que recorta el
/// ancla y el tracto) y vuelta a comprimir e indexar sigue reproduciendo
/// cada haplotipo con `consensus` y `norm` ya no la cambia, pero ningún
/// registro con `RUS` contiene su tracto entero: la comprobación registro a
/// registro falla, y con ella la puerta.
#[test]
fn the_gate_rejects_trimmed_microsatellite_records() {
    check_versions();
    let dir = workdir("gate_trimmed");
    let flank = "TGACTGCATGCTAGCATGCATCGATGCTAGTCAGTC";
    let bases = format!(
        "{flank}G{}T{flank}C{}G{flank}",
        "CA".repeat(10),
        "AAT".repeat(7)
    );
    fs::write(dir.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [[populations]]
            id = "P"
            size = 10
            [microsatellites]
            mean_steps = 3.0
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        repeats, trimmed, ..
    } = gate(&out, 2);
    assert_eq!((repeats, trimmed), (2, 2));
    let truth = out.join("truth.vcf.gz");
    let normalized = dir.join("normalized.vcf.gz");
    let norm = tool(
        "bcftools",
        &[
            "norm",
            "-f",
            out.join("reference.fa").to_str().unwrap(),
            "-Oz",
            "-o",
            normalized.to_str().unwrap(),
            truth.to_str().unwrap(),
        ],
    );
    assert!(norm.status.success());
    fs::rename(&normalized, &truth).unwrap();
    assert!(
        tool("tabix", &["-f", "-p", "vcf", truth.to_str().unwrap()])
            .status
            .success()
    );
    let records = vcf_records(&read_gz(&truth));
    let sequences = reference_sequences(&out.join("reference.fa"));
    let error = check_repeat_records(&out, &records, &sequences).unwrap_err();
    assert!(error.contains("does not hold a whole"), "{error}");
    let result = std::panic::catch_unwind(|| gate(&out, 2));
    assert!(result.is_err(), "the gate accepted trimmed records");
}

/// Menor m-1 de la revisión: `bcftools norm` puede **reordenar** registros,
/// y la puerta los empareja por el número que escribe en `ID`, no por el
/// orden de salida. Con esta semilla (hallada por el revisor de la entrega
/// 2b), un registro de microsatélite `AGATT` en 6258 cuyo tracto empieza
/// tras un recorte de `minimal_trim` es llevado por `norm` a 6255, delante
/// del SNP de 6257. La prueba exige que la reordenación ocurra, así que no
/// pasa en vacío; muere si la puerta empareja por posición (el SNP se
/// compararía con el microsatélite y `norm` «lo habría cambiado»).
#[test]
fn records_reordered_by_norm_are_paired_by_number() {
    check_versions();
    let dir = workdir("gate_reordered");
    fs::write(
        dir.join("config.toml"),
        r#"
        seed = "0000000000000000000000000000000000000000000000000000000000431e21"
        ploidy = 1
        [reference]
        composition = { A = 0.45, C = 0.05, G = 0.05, T = 0.45 }
        sequences = [{ id = "c1", length = 13307 }, { id = "c2", length = 965 }]
        [snvs]
        snp_density = 0.02
        indel_density = 0.01
        [[populations]]
        id = "P1"
        size = 1
        frequencies = { model = "uniform", min = 0.05, max = 0.6 }
        [[populations]]
        id = "P2"
        size = 4
        frequencies = { model = "uniform", min = 0.05, max = 0.6 }
        [microsatellites]
        mean_steps = 0.5
        expansion_bias = 0.0
        min_copies = [5, 4, 3, 3, 3, 2]
        [[microsatellites.planted]]
        motif = "AATCT"
        per_mb = 3000
        mean_extra_copies = 0.0
        [output]
        haplotypes = true
        "#,
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let counts = gate(&out, 1);
    assert!(counts.reordered > 0);
    assert!(counts.repeats > 20, "{}", counts.repeats);
}

/// El emparejamiento por número, sin ejecutar nada: una salida de `norm`
/// escrita a mano en otro orden. Muere si se empareja por posición.
#[test]
fn pair_by_number_pairs_records_out_of_order() {
    let normalized = "##fileformat=VCFv4.2\n\
                      c1\t5800\tr1\tAT\tA\t.\tPASS\t.\n\
                      c1\t5801\tr0\tG\tC\t.\tPASS\t.\n";
    let (by_number, order) = pair_by_number(normalized);
    assert_eq!(order, [1, 0]);
    assert!(order.windows(2).any(|pair| pair[0] > pair[1]));
    assert_eq!(by_number["r0"], "c1\t5801\t.\tG\tC\t.\tPASS\t.");
    assert_eq!(by_number["r1"], "c1\t5800\t.\tAT\tA\t.\tPASS\t.");
}
