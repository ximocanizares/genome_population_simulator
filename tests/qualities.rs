//! Calidades variables por lectura y por base (F1-LEC-02 desde E8b), de
//! punta a punta: desde la configuración hasta el FASTQ, con el FASTA de
//! haplotipos como juez de los errores.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use common::{SEED, fasta_records, read_gz, run_ok, workdir};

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

/// Dos individuos diploides sobre 20 kb simulados, con haplotipos; las
/// lecturas, con lo que se añada delante de `[output]`.
const SCENARIO: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 20000 }]
[snvs]
snps = 40
indels = 5
[[populations]]
id = "P"
size = 2
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[output]
haplotypes = true
"#;

fn run_named(dir: &Path, name: &str, reads: &str) -> PathBuf {
    let config = SCENARIO.replace("[output]", &format!("[reads]\n{reads}[output]"));
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, format!("seed = \"{SEED}\"\n{config}")).unwrap();
    let out = dir.join(name);
    run_ok(&path, &out, 2);
    out
}

fn scenario_json(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

/// Una compañera: bases, calidades Phred y el trozo del haplotipo que dice
/// su nombre, en su hebra.
struct Mate {
    bases: Vec<u8>,
    phred: Vec<u8>,
    expected: Vec<u8>,
}

/// Las compañeras `mate` (`"R1"` o `"R2"`) de todos los individuos.
fn mates(out: &Path, mate: &str) -> Vec<Mate> {
    let mut all = Vec::new();
    for individual in ["P_1", "P_2"] {
        let haplotypes = fasta_records(
            &fs::read_to_string(out.join("haplotypes").join(format!("{individual}.fa"))).unwrap(),
        );
        let text = read_gz(
            &out.join("reads")
                .join(format!("{individual}_{mate}.fastq.gz")),
        );
        let lines: Vec<&str> = text.lines().collect();
        for record in lines.chunks(4) {
            let fields: Vec<&str> = record[0].trim_start_matches('@').split(':').collect();
            let (start, strand) = if mate == "R1" {
                (fields[3], fields[4])
            } else {
                (fields[5], fields[6])
            };
            let start: usize = start.parse().unwrap();
            let haplotype =
                haplotypes[&format!("{individual}#{}#{}", fields[1], fields[2])].concat();
            let slice = &haplotype[start - 1..start - 1 + record[1].len()];
            let expected = if strand == "+" {
                slice.to_owned()
            } else {
                reverse_complement(slice)
            };
            all.push(Mate {
                bases: record[1].as_bytes().to_vec(),
                phred: record[3].bytes().map(|q| q - 33).collect(),
                expected: expected.into_bytes(),
            });
        }
    }
    all
}

/// Los siete niveles de calidad que se escriben con calidades variables.
const LEVELS: [u8; 7] = [2, 12, 22, 27, 32, 37, 41];

/// **Puntos 1 y 2 de punta a punta.** Con `quality_read_sd = 2` y
/// `quality_base_sd = 6` (para tener muchas bases de calidad baja) y
/// cobertura 100: casi todas las cadenas de calidad son distintas, solo
/// llevan los siete niveles y cada ciclo tiene al menos cuatro; agrupando
/// las bases por el nivel escrito, las que difieren del haplotipo en la
/// posición que dice el nombre son `n · 10^(−Q/10)` a menos de cuatro
/// desviaciones binomiales, en cada nivel con al menos 300 errores
/// esperados (cuatro o más); y `scenario.json` publica las dos desviaciones
/// y los niveles. Muere si el error se sortea con la curva y no con el
/// nivel escrito, o si la configuración no llega al muestreador.
#[test]
fn qualities_vary_and_each_base_errs_with_its_own_quality() {
    let dir = workdir("qualities_calibration");
    let out = run_named(
        &dir,
        "spread",
        "coverage = 100\nquality_read_sd = 2\nquality_base_sd = 6\n",
    );
    let quality = &scenario_json(&out)["parameters"]["reads"]["quality"];
    assert_eq!(
        (&quality["read_sd"], &quality["base_sd"]),
        (&2.0.into(), &6.0.into())
    );
    assert_eq!(quality["levels"], serde_json::json!(LEVELS));
    let mut by_quality: BTreeMap<u8, (u64, u64)> = BTreeMap::new();
    for mate in ["R1", "R2"] {
        let reads = mates(&out, mate);
        assert!(reads.len() > 10_000, "{}", reads.len());
        let distinct: BTreeSet<&[u8]> = reads.iter().map(|r| r.phred.as_slice()).collect();
        assert!(
            distinct.len() * 100 >= reads.len() * 99,
            "{}",
            distinct.len()
        );
        for cycle in 0..150 {
            let column: BTreeSet<u8> = reads.iter().map(|r| r.phred[cycle]).collect();
            assert!(
                column.is_subset(&LEVELS.into()),
                "{mate} {cycle}: {column:?}"
            );
            assert!(column.len() >= 4, "{mate} {cycle}: {column:?}");
        }
        for read in &reads {
            for ((base, expected), phred) in read.bases.iter().zip(&read.expected).zip(&read.phred)
            {
                let entry = by_quality.entry(*phred).or_default();
                entry.0 += 1;
                entry.1 += u64::from(base != expected);
            }
        }
    }
    let mut checked = Vec::new();
    for (phred, (n, errors)) in &by_quality {
        assert!(LEVELS.contains(phred), "{phred}");
        let p = 10_f64.powf(-f64::from(*phred) / 10.0);
        let expected = *n as f64 * p;
        if expected < 300.0 {
            continue;
        }
        let sigma = (expected * (1.0 - p)).sqrt();
        assert!(
            (*errors as f64 - expected).abs() < 4.0 * sigma,
            "Q{phred}: {errors} errors in {n} bases, expected {expected:.0}"
        );
        checked.push(*phred);
    }
    assert!(checked.len() >= 4, "{checked:?}");
}

/// **Con las dos desviaciones en 0, la curva fija de antes:** todas las
/// lecturas de cada compañera llevan la misma cadena, que es la curva del
/// perfil (R1 de 36 a 28, `E` a `=`; R2 de 35 a 25, `D` a `:`), y
/// `scenario.json` no gana la clave `quality`. Por omisión, sí la gana con
/// 1,5 y 2,5, y las cadenas varían también sin errores, solo en los siete
/// niveles, con las lecturas iguales al haplotipo. Muere si las desviaciones
/// por omisión cambian, si la curva fija se agrupa en niveles o si
/// `errors = false` deja de variar las calidades.
#[test]
fn zero_spreads_give_the_fixed_curve_and_errors_off_keeps_the_variation() {
    let dir = workdir("qualities_fixed_curve");
    let fixed = run_named(
        &dir,
        "fixed",
        "coverage = 5\nquality_read_sd = 0\nquality_base_sd = 0.0\n",
    );
    assert!(
        scenario_json(&fixed)["parameters"]["reads"]
            .get("quality")
            .is_none()
    );
    for (mate, first, last) in [("R1", b'E', b'='), ("R2", b'D', b':')] {
        let reads = mates(&fixed, mate);
        let distinct: BTreeSet<&[u8]> = reads.iter().map(|r| r.phred.as_slice()).collect();
        assert_eq!(distinct.len(), 1, "{mate}");
        assert_eq!(reads[0].phred[0] + 33, first);
        assert_eq!(reads[0].phred[149] + 33, last);
    }
    let clean = run_named(&dir, "clean", "coverage = 5\nerrors = false\n");
    let quality = &scenario_json(&clean)["parameters"]["reads"]["quality"];
    assert_eq!(
        (&quality["read_sd"], &quality["base_sd"]),
        (&1.5.into(), &2.5.into())
    );
    for mate in ["R1", "R2"] {
        let reads = mates(&clean, mate);
        let distinct: BTreeSet<&[u8]> = reads.iter().map(|r| r.phred.as_slice()).collect();
        assert_eq!(distinct.len(), reads.len(), "{mate}");
        assert!(reads.iter().all(|r| r.bases == r.expected));
        assert!(
            reads
                .iter()
                .flat_map(|r| &r.phred)
                .all(|q| LEVELS.contains(q))
        );
    }
}
