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

/// Todo lo que gasta azar en las lecturas: microsatélites con tartamudeo,
/// PCR, quimeras, salto de índice y (si `contamination`) contaminación, con
/// las calidades por omisión; `errors` se añade al final de `[reads]`.
fn everything(contamination: bool, errors: bool) -> String {
    let contamination = if contamination {
        "[reads.contamination]\nmin = 0.02\nmax = 0.1\n"
    } else {
        ""
    };
    format!(
        r#"seed = "{SEED}"
[reference]
sequences = [{{ id = "chr1", length = 20000 }}, {{ id = "chr2", length = 4000 }}]
[snvs]
snps = 60
indels = 10
[[populations]]
id = "P"
size = 3
frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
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
coverage = 12
errors = {errors}
[reads.stutter]
step_weights = [0.05, 0.15, 0.6, 0.2]
[reads.pcr]
duplicate_fraction = 0.3
cycles = 10
efficiency = 0.9
[reads.chimeras]
rate = 0.05
[reads.index_hopping]
rate = 0.05
{contamination}"#
    )
}

/// `scenario.json` sin lo que depende de `errors`.
fn without_errors(mut document: serde_json::Value) -> serde_json::Value {
    document["parameters"]["reads"]
        .as_object_mut()
        .unwrap()
        .remove("errors");
    document["counts"]
        .as_object_mut()
        .unwrap()
        .remove("sequencing_errors");
    for individual in document["individuals"].as_array_mut().unwrap() {
        individual
            .as_object_mut()
            .unwrap()
            .remove("sequencing_errors");
    }
    document
}

/// Compara las lecturas de dos salidas, fichero a fichero y registro a
/// registro: mismos ficheros, nombres, longitudes y calidades, y bases
/// distintas solo por sustitución (dos bases A, C, G o T distintas).
/// Devuelve cuántas bases difieren.
fn substitutions_between(with: &Path, without: &Path) -> u64 {
    let files = |out: &Path| -> Vec<PathBuf> {
        let mut names: Vec<PathBuf> = fs::read_dir(out.join("reads"))
            .unwrap()
            .map(|e| e.unwrap().path())
            .collect();
        names.sort();
        names
    };
    let (a, b) = (files(with), files(without));
    assert_eq!(
        a.iter().map(|p| p.file_name()).collect::<Vec<_>>(),
        b.iter().map(|p| p.file_name()).collect::<Vec<_>>()
    );
    let mut differences = 0;
    for (a, b) in a.iter().zip(&b) {
        let (a, b) = (read_gz(a), read_gz(b));
        let (a, b): (Vec<&str>, Vec<&str>) = (a.lines().collect(), b.lines().collect());
        assert_eq!(a.len(), b.len());
        for (x, y) in a.chunks(4).zip(b.chunks(4)) {
            assert_eq!(x[0], y[0], "nombre");
            assert_eq!(x[3], y[3], "calidades de {}", x[0]);
            assert_eq!(x[1].len(), y[1].len(), "longitud de {}", x[0]);
            for (p, q) in x[1].bytes().zip(y[1].bytes()) {
                if p != q {
                    assert!(
                        b"ACGT".contains(&p) && b"ACGT".contains(&q),
                        "{} {p} {q}",
                        x[0]
                    );
                    differences += 1;
                }
            }
        }
    }
    differences
}

/// **Con y sin errores, las mismas lecturas salvo las bases cambiadas**
/// (C-3 de la revisión de cierre; decisión del responsable del 13/11/2026):
/// con las calidades por omisión, la base que sustituye un error sale de la
/// misma palabra que decide el error, así que `errors = false` no mueve el
/// sorteo. Con tartamudeo, PCR, quimeras, salto de índice y contaminación:
/// mismos ficheros, nombres, longitudes y calidades; `scenario.json` igual
/// salvo los errores (tartamudeo, duplicados, clonal, quimeras, salto y
/// contaminación incluidos); y las secuencias difieren solo por
/// sustitución. Sin contaminación (que deja una pareja en dos ficheros o en
/// ninguno), las bases que difieren son exactamente `sequencing_errors`.
/// Con la sustitución gastando otra palabra, como antes, las lecturas se
/// separan desde el primer error y la prueba muere en el primer nombre.
#[test]
fn errors_off_gives_the_same_reads_but_the_changed_bases() {
    let dir = workdir("qualities_errors_off_same_reads");
    let run = |name: &str, contamination: bool, errors: bool| {
        let path = dir.join(format!("{name}.toml"));
        fs::write(&path, everything(contamination, errors)).unwrap();
        let out = dir.join(name);
        run_ok(&path, &out, 2);
        out
    };
    for contamination in [true, false] {
        let with = run(&format!("with_{contamination}"), contamination, true);
        let without = run(&format!("without_{contamination}"), contamination, false);
        let document = scenario_json(&with);
        let counts = &document["counts"];
        for key in [
            "/stutter_events",
            "/pcr_duplicates",
            "/pcr/clonal_net_steps_written",
            "/chimeras/chimeric_pairs",
            "/index_hopping/hopped_pairs",
            "/contamination/replaced_pairs",
        ] {
            if key.starts_with("/contamination") && !contamination {
                assert!(counts.get("contamination").is_none());
                continue;
            }
            assert!(
                counts.pointer(key).and_then(serde_json::Value::as_u64) > Some(0),
                "{key}: {counts}"
            );
        }
        let errors = counts["sequencing_errors"].as_u64().unwrap();
        assert!(errors > 300, "{errors}");
        assert_eq!(
            without_errors(document.clone()),
            without_errors(scenario_json(&without))
        );
        let differences = substitutions_between(&with, &without);
        if contamination {
            assert!(differences > 300, "{differences}");
        } else {
            assert_eq!(differences, errors);
        }
    }
}
