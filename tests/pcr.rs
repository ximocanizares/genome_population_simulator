//! PCR de punta a punta (entrega 3): con y sin PCR a la misma semilla, la
//! honestidad de los duplicados y la PCR sin ningún microsatélite.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::{SEED, fasta_records, read_gz, run_ok, tree, workdir};
use serde_json::Value;

const BASE: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 20000 }, { id = "chr2", length = 3000 }]
[snvs]
snps = 120
indels = 30
[[populations]]
id = "P"
size = 4
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "AC"
per_mb = 1500
mean_extra_copies = 4.0
[[microsatellites.planted]]
motif = "A"
per_mb = 1000
mean_extra_copies = 3.0
[reads]
coverage = 10
"#;

const STUTTER: &str = r#"
[reads.stutter]
step_weights = [0.05, 0.15, 0.6, 0.2]
"#;

const PCR: &str = r#"
[reads.pcr]
duplicate_fraction = 0.3
cycles = 10
efficiency = 0.9
gc_curve = [[0.0, 0.7], [0.45, 1.0], [1.0, 0.7]]
"#;

const PCR_ZERO: &str = r#"
[reads.pcr]
duplicate_fraction = 0.0
cycles = 10
efficiency = 0.9
"#;

const HAPLOTYPES: &str = "\n[output]\nhaplotypes = true\n";

/// Escribe la configuración `name` (semilla + trozos) y la ejecuta.
fn scenario(dir: &Path, name: &str, parts: &[&str]) -> PathBuf {
    let config = dir.join(format!("{name}.toml"));
    fs::write(&config, format!("seed = \"{SEED}\"\n{}", parts.concat())).unwrap();
    let out = dir.join(name);
    run_ok(&config, &out, 3);
    out
}

fn json(out: &Path) -> Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

/// Las lecturas de un FASTQ sin el noveno campo del nombre (la familia).
fn without_family(path: &Path) -> String {
    read_gz(path)
        .lines()
        .map(|line| match line.strip_prefix('@') {
            Some(name) if name.split(':').count() == 9 => {
                format!("@{}", name.rsplit_once(':').unwrap().0)
            }
            _ => line.to_owned(),
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// **Con y sin PCR a la misma semilla.** La PCR es de la biblioteca: la
/// referencia, la verdad, su índice y los haplotipos salen **byte a byte**
/// iguales, y `scenario.json` solo cambia en lo de la PCR y lo que sale de
/// las lecturas; el número de parejas no cambia (lo fija la cobertura). Con
/// PCR las lecturas cambian. Y con fracción 0, curva neutra y sin
/// tartamudeo, las lecturas son las mismas salvo el campo de la familia: la
/// PCR toma las moléculas del mismo flujo que sin PCR y no gasta azar.
#[test]
fn with_and_without_pcr_the_truth_is_byte_identical() {
    let dir = workdir("pcr_compare");
    let plain = scenario(&dir, "plain", &[BASE, STUTTER, HAPLOTYPES]);
    let pcr = scenario(&dir, "pcr", &[BASE, STUTTER, PCR, HAPLOTYPES]);
    let (plain_tree, pcr_tree) = (tree(&plain), tree(&pcr));
    assert_eq!(
        plain_tree.keys().collect::<Vec<_>>(),
        pcr_tree.keys().collect::<Vec<_>>()
    );
    let mut same = 0;
    for (path, bytes) in &plain_tree {
        let name = path.to_str().unwrap();
        if name.starts_with("reads/") {
            assert_ne!(bytes, &pcr_tree[path], "{name}");
        } else if name != "scenario.json" {
            assert!(bytes == &pcr_tree[path], "{name} differs with PCR");
            same += 1;
        }
    }
    // reference.fa, truth.vcf.gz, truth.vcf.gz.tbi y cuatro haplotipos.
    assert_eq!(same, 7);

    let (mut a, mut b) = (json(&plain), json(&pcr));
    let counts = b["counts"]["pcr"].clone();
    assert!(counts["duplicates"].as_u64().unwrap() > 500, "{counts}");
    assert!(
        counts["gc_rejected_molecules"].as_u64().unwrap() > 0,
        "{counts}"
    );
    assert!(
        counts["clonal_lineage_slips"].as_u64().unwrap() > 0,
        "{counts}"
    );
    // La curva de GC **baja** la fracción realizada (multiplica la media del
    // tamaño de familia por G ≤ 1) y los tres ciclos explícitos la suben: con
    // esta configuración la esperada es 0,2829 (medida por la revisión con
    // cobertura 300). Con unas 3000 parejas la desviación típica es de unas
    // 0,008: la banda de ±0,04 son cinco. La dirección del efecto de la curva
    // la fija `reads::the_composition_factor_lowers_the_family_size`.
    let realized = counts["duplicate_fraction_realized"].as_f64().unwrap();
    assert!((realized - 0.2829).abs() < 0.04, "{realized}");
    assert_eq!(b["counts"]["pcr_duplicates"], counts["duplicates"]);
    assert_eq!(a["counts"]["pcr"], Value::Null);
    assert_eq!(a["parameters"]["reads"]["pcr"], Value::Null);
    let parameters = &b["parameters"]["reads"]["pcr"];
    assert_eq!(parameters["duplicate_fraction_requested"], 0.3);
    assert_eq!(parameters["clonal_stutter"]["coarse"], true);
    // Lo que depende de las lecturas sí cambia; todo lo demás, no.
    for document in [&mut a, &mut b] {
        let reads = document["parameters"]["reads"].as_object_mut().unwrap();
        reads.remove("pcr");
        let counts = document["counts"].as_object_mut().unwrap();
        for key in [
            "pcr",
            "pcr_duplicates",
            "sequencing_errors",
            "stutter_evaluated",
            "stutter_events",
        ] {
            counts.remove(key);
        }
        for individual in document["individuals"].as_array_mut().unwrap() {
            let individual = individual.as_object_mut().unwrap();
            for key in [
                "clonal_net_steps_written",
                "pcr_duplicates",
                "sequencing_errors",
                "stutter_events",
            ] {
                individual.remove(key);
            }
        }
    }
    assert_eq!(a, b);

    // Fracción 0, curva neutra, sin tartamudeo.
    let plain = scenario(&dir, "plain-no-stutter", &[BASE]);
    let zero = scenario(&dir, "zero", &[BASE, PCR_ZERO]);
    let mut compared = 0;
    for entry in fs::read_dir(plain.join("reads")).unwrap() {
        let path = entry.unwrap().path();
        let other = zero.join("reads").join(path.file_name().unwrap());
        assert_ne!(fs::read(&path).unwrap(), fs::read(&other).unwrap());
        assert_eq!(without_family(&path), without_family(&other));
        compared += 1;
    }
    assert_eq!(compared, 8);
    assert_eq!(json(&zero)["counts"]["pcr"]["duplicates"], 0);
}

fn reverse_complement(bases: &str) -> String {
    bases
        .bytes()
        .rev()
        .map(|base| match base {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            other => char::from(other),
        })
        .collect()
}

/// **Los duplicados no mienten** (F1-LEC-03 y F1-LEC-04 con PCR): sin
/// errores ni tartamudeo, cada lectura, duplicados incluidos, es el trozo
/// del haplotipo que dice su nombre; cada nombre es único (el número de
/// pareja); las parejas de una familia son consecutivas, comparten copia,
/// secuencia e inicios, y su noveno campo es el número de la primera.
#[test]
fn duplicates_are_exact_slices_of_their_haplotype_and_name_their_family() {
    let dir = workdir("pcr_honest");
    let out = scenario(
        &dir,
        "out",
        &[
            BASE,
            "errors = false\n",
            PCR,
            "early_cycles = 3\n",
            HAPLOTYPES,
        ],
    );
    let mut duplicates = 0;
    for individual in ["P_1", "P_2", "P_3", "P_4"] {
        let haplotypes = fasta_records(
            &fs::read_to_string(out.join("haplotypes").join(format!("{individual}.fa"))).unwrap(),
        );
        let mut families: BTreeMap<u64, Vec<(u64, [String; 4])>> = BTreeMap::new();
        for mate in ["R1", "R2"] {
            let text = read_gz(
                &out.join("reads")
                    .join(format!("{individual}_{mate}.fastq.gz")),
            );
            let lines: Vec<&str> = text.lines().collect();
            for (index, record) in lines.chunks(4).enumerate() {
                let fields: Vec<&str> = record[0].trim_start_matches('@').split(':').collect();
                assert_eq!(fields.len(), 9, "{}", record[0]);
                assert_eq!(fields[0], individual);
                let pair: u64 = fields[7].parse().unwrap();
                assert_eq!(pair, index as u64 + 1, "names are unique and in order");
                let (start, strand) = if mate == "R1" {
                    (fields[3], fields[4])
                } else {
                    (fields[5], fields[6])
                };
                let start: usize = start.parse().unwrap();
                let haplotype =
                    haplotypes[&format!("{individual}#{}#{}", fields[1], fields[2])].concat();
                let slice = &haplotype[start - 1..start - 1 + 150];
                let forward = if strand == "+" {
                    record[1].to_owned()
                } else {
                    reverse_complement(record[1])
                };
                assert_eq!(forward, slice, "{}", record[0]);
                if mate == "R1" {
                    let (a, b) = (fields[3].to_owned(), fields[5].to_owned());
                    let (low, high) = if a.parse::<u64>().unwrap() < b.parse::<u64>().unwrap() {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    families
                        .entry(fields[8].parse().unwrap())
                        .or_default()
                        .push((
                            pair,
                            [fields[1].to_owned(), fields[2].to_owned(), low, high],
                        ));
                }
            }
        }
        for (family, members) in &families {
            for (offset, (pair, molecule)) in members.iter().enumerate() {
                assert_eq!(*pair, family + offset as u64, "{individual} {family}");
                assert_eq!(molecule, &members[0].1, "{individual} {family}");
            }
            duplicates += members.len() - 1;
        }
    }
    let scenario = json(&out);
    assert_eq!(
        scenario["counts"]["pcr"]["duplicates"].as_u64().unwrap(),
        duplicates as u64
    );
    assert!(duplicates > 500, "{duplicates}");
}

/// **Caso límite 47: PCR sin ningún microsatélite.** Con la sección de
/// microsatélites, tartamudeo y PCR pero ningún tracto detectado, la
/// ejecución no falla, no hay tartamudeo clonal, y las lecturas son las
/// mismas que sin la sección ni el tartamudeo: sin tractos, la genealogía no
/// gasta azar del flujo de la PCR.
#[test]
fn pcr_without_any_microsatellite_runs_and_spends_no_lineage_randomness() {
    let dir = workdir("pcr_no_microsatellites");
    let reference = r#"
[reference]
sequences = [{ id = "chr1", length = 8000 }]
[snvs]
snps = 40
[[populations]]
id = "P"
size = 2
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
"#;
    let none_detected =
        "[microsatellites]\nmean_steps = 1.0\nmin_copies = [60, 60, 60, 60, 60, 60]\n";
    let reads = "[reads]\ncoverage = 15\n";
    let with = scenario(
        &dir,
        "with",
        &[reference, none_detected, reads, STUTTER, PCR],
    );
    let without = scenario(&dir, "without", &[reference, reads, PCR]);
    let document = json(&with);
    assert_eq!(document["counts"]["microsatellites"]["loci"], 0);
    let counts = &document["counts"]["pcr"];
    assert!(counts["duplicates"].as_u64().unwrap() > 100, "{counts}");
    for key in ["clonal_lineage_slips", "clonal_net_steps_written"] {
        assert_eq!(counts[key], 0, "{key}");
    }
    let (with, without) = (tree(&with), tree(&without));
    let reads: Vec<_> = with
        .keys()
        .filter(|path| path.starts_with("reads"))
        .collect();
    assert_eq!(reads.len(), 4);
    for path in reads {
        assert!(with[path] == without[path], "{}", path.display());
    }
}

/// **El tartamudeo clonal de cada individuo** (decisión del responsable del
/// 13/11/2026): con PCR, `individuals[i].clonal_net_steps_written` suma
/// `counts.pcr.clonal_net_steps_written`, y lo tiene más de un individuo;
/// sin PCR, la clave no está. Muere si la clave publica otro recuento (el
/// tartamudeo sin PCR, por ejemplo) o si sale sin PCR.
#[test]
fn the_clonal_stutter_of_each_individual_adds_up_to_the_total() {
    let dir = workdir("pcr_clonal_per_individual");
    let document = json(&scenario(&dir, "with", &[BASE, STUTTER, PCR]));
    let total = document["counts"]["pcr"]["clonal_net_steps_written"]
        .as_u64()
        .unwrap();
    let each: Vec<u64> = document["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i["clonal_net_steps_written"].as_u64().unwrap())
        .collect();
    assert!(total > 0, "{total}");
    assert_eq!(each.iter().sum::<u64>(), total, "{each:?}");
    assert!(each.iter().filter(|n| **n > 0).count() >= 2, "{each:?}");
    let without = json(&scenario(&dir, "without", &[BASE, STUTTER]));
    for individual in without["individuals"].as_array().unwrap() {
        assert!(individual.get("clonal_net_steps_written").is_none());
    }
}
