//! Cambios estructurales por individuo y copia (entrega 6), de punta a punta:
//! los casos límite 51 a 54 sobre el escenario escrito a mano de
//! [`common::write_structural_cases`], las lecturas que cruzan los puntos de
//! ruptura y la independencia del azar.

mod common;

use std::collections::BTreeMap;
use std::fs;

use common::{fasta_records, read_gz, run_ok, vcf_records, workdir, write_structural_cases};

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => *other,
        })
        .collect()
}

/// Los haplotipos de un FASTA, por «individuo#copia».
fn haplotypes(text: &str) -> BTreeMap<String, Vec<u8>> {
    fasta_records(text)
        .into_iter()
        .map(|(name, lines)| {
            let key = name.rsplit_once('#').unwrap().0.to_owned();
            (key, lines.concat().into_bytes())
        })
        .collect()
}

/// El registro de la verdad que empieza en `pos` (base 1) y es estructural
/// (`structural`) o no: `(REF, ALT, INFO, GT de I1, GT de I2)`.
fn record(records: &[String], pos: usize, structural: bool) -> [String; 5] {
    let found: Vec<[String; 5]> = records
        .iter()
        .map(|line| line.split('\t').map(str::to_owned).collect::<Vec<_>>())
        .filter(|f| f[1] == pos.to_string() && f[7].contains("SVTYPE") == structural)
        .map(|f| {
            [
                f[3].clone(),
                f[4].clone(),
                f[7].clone(),
                f[9].clone(),
                f[10].clone(),
            ]
        })
        .collect();
    assert_eq!(found.len(), 1, "{pos}: {records:#?}");
    found[0].clone()
}

/// **Casos límite 51 a 54** sobre los haplotipos y la verdad del escenario
/// escrito a mano.
#[test]
fn hand_written_structural_cases_reach_haplotypes_and_truth() {
    let dir = workdir("structural_cases");
    let reference = write_structural_cases(&dir);
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let haplotypes = (
        haplotypes(&fs::read_to_string(out.join("haplotypes/I1.fa")).unwrap()),
        haplotypes(&fs::read_to_string(out.join("haplotypes/I2.fa")).unwrap()),
    );
    let text = read_gz(&out.join("truth.vcf.gz"));
    for declared in [
        "##INFO=<ID=SVTYPE,Number=1,Type=String",
        "##INFO=<ID=SVLEN,Number=A,Type=Integer",
        "##INFO=<ID=END,Number=1,Type=Integer",
        "##INFO=<ID=CN,Number=A,Type=Float",
        "##ALT=<ID=DEL,",
        "##ALT=<ID=INS,",
        "##ALT=<ID=DUP:TANDEM,",
        "##ALT=<ID=INV,",
    ] {
        assert!(text.contains(declared), "{declared}");
    }
    let records = vcf_records(&text);
    let base = |position: usize| reference[position - 1];
    let snp = |position: usize| if base(position) == b'A' { b'C' } else { b'A' };
    let slice = |from: usize, to: usize| reference[from - 1..to].to_vec();

    // Caso 51: la copia 1 de I1 no tiene 451..550, conserva su SNP del ancla
    // y pierde los de dentro; las otras copias y su SNP en 470, intactos.
    let i1_1 = &haplotypes.0["I1#1"];
    let mut expected = slice(1, 449);
    expected.push(snp(450));
    expected.extend(slice(551, 600));
    assert_eq!(&i1_1[..expected.len()], expected.as_slice(), "caso 51");
    // El SNP del ancla y la deleción, dos registros en la misma posición:
    // primero el pequeño.
    let at_450: Vec<&String> = records
        .iter()
        .filter(|r| r.split('\t').nth(1) == Some("450"))
        .collect();
    assert_eq!(at_450.len(), 2, "{at_450:?}");
    assert!(
        !at_450[0].contains("SVTYPE") && at_450[1].contains("SVTYPE=DEL"),
        "{at_450:?}"
    );
    let [_, _, _, i1, i2] = record(&records, 450, false);
    assert_eq!((i1.as_str(), i2.as_str()), ("1|0", "0|0"));
    let [reference_allele, alt, info, i1, _] = record(&records, 450, true);
    assert_eq!(reference_allele.len(), 101);
    assert_eq!(alt.len(), 1);
    assert_eq!(info, "SVTYPE=DEL;SVLEN=100");
    assert_eq!(i1, "1|0");
    // El SNP de 470 de I2: la copia 1 de I1 perdió la base, `*`.
    let [_, alt, _, i1, i2] = record(&records, 470, false);
    assert_eq!(alt, format!("{},*", snp(470) as char));
    assert_eq!((i1.as_str(), i2.as_str()), ("2|0", "0|1"));
    // El microsatélite (ancla 500): `*` para la copia que lo borró, RN=0.
    let [_, alt, info, i1, i2] = record(&records, 500, false);
    assert!(alt.ends_with(",*"), "{alt}");
    assert!(info.starts_with("RN=1,0;"), "{info}");
    assert_eq!((i1.as_str(), i2.as_str()), ("2|0", "1|0"));

    // Caso 52: la copia 2 de I2 lleva 1481..1600 invertido y complementado,
    // con el tracto de referencia (su SNP anulado): (AC)×12 sale (GT)×12.
    let i2_2 = &haplotypes.1["I2#2"];
    let inverted = reverse_complement(&slice(1481, 1600));
    assert!(inverted.windows(16).any(|w| w == b"GTGTGTGTGTGTGTGT"));
    // La inserción de 40 C tras la 1200 desplaza 40 bases la copia.
    assert_eq!(&i2_2[1520..1640], inverted.as_slice(), "caso 52");
    let [reference_allele, alt, info, _, i2] = record(&records, 1481, true);
    assert_eq!(reference_allele.as_bytes(), slice(1481, 1600).as_slice());
    assert_eq!(alt.as_bytes(), inverted.as_slice());
    assert_eq!(info, "SVTYPE=INV;SVLEN=120");
    assert_eq!(i2, "0|1");
    // En el registro del microsatélite, la copia invertida lleva 0 (no
    // perdió bases) y la de I1 su alelo.
    let [_, _, _, i1, i2] = record(&records, 1500, false);
    assert_eq!((i1.as_str(), i2.as_str()), ("0|1", "0|0"));

    // Caso 53: la copia 2 de I1 lleva 2501..2580 tres veces, cada una con su
    // SNP de 2540 y sin el de la última base (anulado).
    let i1_2 = &haplotypes.0["I1#2"];
    let mut body = slice(2501, 2580);
    body[39] = snp(2540);
    let mut expected = slice(2401, 2500);
    for _ in 0..3 {
        expected.extend_from_slice(&body);
    }
    expected.extend(slice(2581, 2650));
    // Antes, la copia 2 de I1 lleva un SNP (1503) y borra 2001..2040: 40
    // bases menos.
    assert_eq!(
        &i1_2[2360..2360 + expected.len()],
        expected.as_slice(),
        "caso 53"
    );
    assert_eq!(
        i1_2.windows(80).filter(|w| *w == body.as_slice()).count(),
        3,
        "dosis: tres copias del cuerpo con su SNP"
    );
    let [_, alt, info, i1, _] = record(&records, 2500, true);
    assert_eq!(
        alt.as_bytes()[1..],
        [body.clone(), body.clone()].concat()[..]
    );
    assert_eq!(info, "SVTYPE=DUP;SVLEN=80;CN=3");
    assert_eq!(i1, "0|1");
    let [_, _, _, i1, _] = record(&records, 2540, false);
    assert_eq!(i1, "0|1");
    assert!(
        !records.iter().any(|r| r.split('\t').nth(1) == Some("2580")),
        "el SNP de la última base, anulado"
    );

    // Caso 54: dos deleciones de copias distintas que se solapan. En la
    // primera, la copia de la segunda conserva la base 3000: 0; en la
    // segunda, la copia de la primera perdió la 3050: `*`, y también la
    // copia 2 de I2, cuya deleción pequeña de 3048 la borró.
    let [_, alt, _, i1, i2] = record(&records, 3000, true);
    assert_eq!(alt.len(), 1);
    assert_eq!((i1.as_str(), i2.as_str()), ("0|0", "1|0"));
    let [_, alt, info, i1, i2] = record(&records, 3050, true);
    assert!(alt.ends_with(",*"), "{alt}");
    assert_eq!(info, "SVTYPE=DEL;SVLEN=100,.");
    assert_eq!((i1.as_str(), i2.as_str()), ("1|0", "2|2"));
    // La deleción pequeña: la copia 1 de I2 perdió la 3048 (`*`); la
    // copia 1 de I1 la conserva (su deleción empieza después): 0.
    let [_, alt, _, i1, i2] = record(&records, 3048, false);
    assert!(alt.ends_with(",*"), "{alt}");
    assert_eq!((i1.as_str(), i2.as_str()), ("0|0", "2|1"));

    // La inserción: 70 bases tras la 3500; la última distinta del ancla.
    let [reference_allele, alt, info, _, i2] = record(&records, 3500, true);
    assert_eq!(reference_allele, "C");
    assert_eq!(alt.len(), 71);
    assert_ne!(alt.as_bytes()[70], b'C');
    assert_eq!(info, "SVTYPE=INS;SVLEN=70");
    assert_eq!(i2, "0|1");

    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let structural = &scenario["counts"]["structural"];
    assert_eq!(structural["listed"], 6);
    assert_eq!(structural["deletions"], 3);
    assert_eq!(structural["vcf_records"], 6);
    // Anulados: 470 y 505 (caso 51), 1505 (caso 52) y 2580 (caso 53).
    assert_eq!(structural["small_alleles_cancelled"], 4, "{structural}");
}

/// **F1-EST-04**: las lecturas salen de la copia con el estructural
/// aplicado, de modo que el punto de ruptura aparece en ellas. Sin errores,
/// alguna lectura de la copia 1 de I1 contiene la unión de la deleción
/// (20 bases antes del ancla, con su SNP, y 20 después del cuerpo) y
/// ninguna de las demás copias la contiene; ninguna lectura de esa copia
/// contiene la secuencia borrada.
#[test]
fn reads_cross_the_breakpoints() {
    let dir = workdir("structural_reads");
    let reference = write_structural_cases(&dir);
    let config = fs::read_to_string(dir.join("config.toml")).unwrap();
    fs::write(
        dir.join("config.toml"),
        config.replace(
            "[output]",
            "[reads]\ncoverage = 60\nerrors = false\n[output]",
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let snp = if reference[449] == b'A' { b'C' } else { b'A' };
    let mut junction = reference[430..449].to_vec();
    junction.push(snp);
    junction.extend_from_slice(&reference[550..570]);
    let deleted = reference[480..500].to_vec();
    let reverse = |bases: &[u8]| -> Vec<u8> {
        bases
            .iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => *other,
            })
            .collect()
    };
    let contains = |read: &[u8], needle: &[u8]| {
        read.windows(needle.len())
            .any(|w| w == needle || w == reverse(needle).as_slice())
    };
    let (mut in_copy, mut elsewhere, mut deleted_in_copy) = (0, 0, 0);
    for individual in ["I1", "I2"] {
        for mate in ["R1", "R2"] {
            let text = read_gz(&out.join(format!("reads/{individual}_{mate}.fastq.gz")));
            let lines: Vec<&str> = text.lines().collect();
            for record in lines.chunks(4) {
                let copy = record[0].split(':').nth(1).unwrap();
                let read = record[1].as_bytes();
                let carrier = individual == "I1" && copy == "1";
                if contains(read, &junction) {
                    if carrier {
                        in_copy += 1;
                    } else {
                        elsewhere += 1;
                    }
                }
                if carrier && contains(read, &deleted) {
                    deleted_in_copy += 1;
                }
            }
        }
    }
    assert!(in_copy > 3, "{in_copy}");
    assert_eq!((elsewhere, deleted_in_copy), (0, 0));
}

/// **El azar es por identidad**: quitar de la lista la inserción de la
/// copia 2 de I2 no cambia nada de I1 (haplotipos y lecturas, byte a byte)
/// ni ningún registro de la verdad salvo el suyo.
#[test]
fn removing_a_structural_changes_nothing_else() {
    let dir = workdir("structural_identity");
    write_structural_cases(&dir);
    let config = fs::read_to_string(dir.join("config.toml")).unwrap();
    fs::write(
        dir.join("config.toml"),
        config.replace("[output]", "[reads]\ncoverage = 5\n[output]"),
    )
    .unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("with"), 2);
    let list = fs::read_to_string(dir.join("sv.tsv")).unwrap();
    fs::write(
        dir.join("sv.tsv"),
        list.replace("I2\t2\tchr1\t3500\tINS\t70\t.\n", ""),
    )
    .unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("without"), 2);
    for file in [
        "haplotypes/I1.fa",
        "reads/I1_R1.fastq.gz",
        "reads/I1_R2.fastq.gz",
    ] {
        assert!(
            fs::read(dir.join("with").join(file)).unwrap()
                == fs::read(dir.join("without").join(file)).unwrap(),
            "{file}"
        );
    }
    let with = vcf_records(&read_gz(&dir.join("with/truth.vcf.gz")));
    let without = vcf_records(&read_gz(&dir.join("without/truth.vcf.gz")));
    let mut expected = with.clone();
    expected.retain(|r| !r.contains("SVTYPE=INS"));
    assert_eq!(with.len(), without.len() + 1);
    assert_eq!(expected, without);
}

/// Un error en la lista explícita sale con el fichero y la línea, y no deja
/// salida.
#[test]
fn list_errors_name_the_file_and_line_and_leave_no_output() {
    let dir = workdir("structural_errors");
    write_structural_cases(&dir);
    let list = fs::read_to_string(dir.join("sv.tsv")).unwrap();
    fs::write(
        dir.join("sv.tsv"),
        list.replace("DUP\t80\t3", "DUP\t80\t11"),
    )
    .unwrap();
    let out = dir.join("out");
    let result = common::gps(&[
        "run",
        dir.join("config.toml").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
    let error = String::from_utf8_lossy(&result.stderr);
    assert!(
        error.contains("sv.tsv: línea 4 de la lista de estructurales")
            && error.contains("de 2 a 10 copias"),
        "{error}"
    );
    assert!(!out.exists());
}

/// **El tartamudeo alcanza a los tractos que añaden los estructurales**
/// (decidido por el responsable el 10/11/2026). Con tasa 1 y solo pasos de
/// −1, en lecturas sin errores:
///
/// - la copia 2 de I1 triplica un cuerpo con un `(CAG)×8`; las lecturas que
///   empiezan antes de la segunda copia del tracto (antes de la 2517 del
///   haplotipo) solo pueden verlo en la primera copia, la añadida, y
///   muestran `(CAG)×7` con sus bordes;
/// - la copia 2 de I2 invierte un `(AC)×12`, que en el haplotipo es
///   `(GT)×12` (1597..1620, reflejado dentro de la inversión de 120 pb); sus
///   lecturas muestran `(GT)×11` con sus bordes, lo que
///   exige leerlo con el motivo invertido y complementado.
///
/// Antes, ninguno de los dos tartamudeaba.
#[test]
fn tracts_added_by_structurals_stutter_in_the_reads() {
    let dir = workdir("structural_stutter");
    write_structural_cases(&dir);
    let config = fs::read_to_string(dir.join("config.toml")).unwrap();
    fs::write(
        dir.join("config.toml"),
        config.replace(
            "[output]",
            "[reads]\ncoverage = 200\nerrors = false\nread_length = 60\ninsert_mean = 150\n\
             insert_sd = 10\ninsert_min = 120\ninsert_max = 180\n[reads.stutter]\n\
             step_weights = [0.0, 0.0, 1.0, 0.0]\nrates = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]\n[output]",
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let i1 = haplotypes(&fs::read_to_string(out.join("haplotypes/I1.fa")).unwrap());
    let i2 = haplotypes(&fs::read_to_string(out.join("haplotypes/I2.fa")).unwrap());
    let i1_2 = &i1["I1#2"];
    let i2_2 = &i2["I2#2"];
    // La primera copia añadida del tracto, en el haplotipo (base 0).
    // La deleción de 2001..2040 de la copia 2 de I1 resta 40 bases; la
    // inserción tras la 1200 de la copia 2 de I2 suma 40. Más que la
    // longitud de un tracto: si se olvidaran, el tramo colocado no tocaría
    // el tracto. Por la misma razón, el tracto invertido (offsets 20..44 de
    // un cuerpo de 120) reflejado no pisa su sitio sin reflejar.
    assert_eq!(&i1_2[2470..2494], b"CAG".repeat(8).as_slice());
    assert_eq!(&i2_2[1596..1620], b"GT".repeat(12).as_slice());
    let pattern = |hap: &[u8], start: usize, end: usize, unit: &[u8], units: usize| {
        let mut bases = hap[start - 10..start].to_vec();
        bases.extend(unit.repeat(units));
        bases.extend_from_slice(&hap[end..end + 10]);
        bases
    };
    let duplicated = pattern(i1_2, 2470, 2494, b"CAG", 7);
    let inverted = pattern(i2_2, 1596, 1620, b"GT", 11);
    let count = |individual: &str, copy: &str, needle: &[u8], before: usize| {
        let mut found = 0;
        for (mate, field) in [("R1", 3), ("R2", 5)] {
            let text = read_gz(&out.join(format!("reads/{individual}_{mate}.fastq.gz")));
            let lines: Vec<&str> = text.lines().collect();
            for record in lines.chunks(4) {
                let name: Vec<&str> = record[0].split(':').collect();
                let start: usize = name[field].parse().unwrap();
                if name[1] != copy || start > before {
                    continue;
                }
                let read = record[1].as_bytes();
                if read
                    .windows(needle.len())
                    .any(|w| w == needle || w == reverse_complement(needle).as_slice())
                {
                    found += 1;
                }
            }
        }
        found
    };
    let in_duplicate = count("I1", "2", &duplicated, 2517);
    let in_inversion = count("I2", "2", &inverted, usize::MAX);
    assert!(in_duplicate > 5, "{in_duplicate}");
    assert!(in_inversion > 3, "{in_inversion}");
}
