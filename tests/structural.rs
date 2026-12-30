//! Cambios estructurales por individuo y copia (entrega 6), de punta a punta:
//! los casos límite 51 a 54 sobre el escenario escrito a mano de
//! [`common::write_structural_cases`], las lecturas que cruzan los puntos de
//! ruptura y la independencia del azar. Desde la entrega 6b (F1-EST-07), las
//! duplicaciones dispersas, invertidas y divergentes, sobre
//! [`common::write_duplication_cases`], y la identidad con la entrega 6 sin
//! ellas.

mod common;

use std::collections::BTreeMap;
use std::fs;

use common::{
    SEED, fasta_records, frozen_tree, read_gz, run_ok, snp_base, tree, vcf_records, workdir,
    write_duplication_cases, write_structural_cases,
};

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

/// **F1-EST-06, `*` en una duplicación** (revisión de cierre de la 1.0,
/// menor 3 del área A2): una duplicación en tándem de I1 en la 1000 (80 pb,
/// tres copias) y una deleción de I2 en la 950 que borra la 1000: en el
/// registro de la duplicación, la copia de I2 lleva `*`, y `SVLEN` y `CN`
/// llevan `.` para él. Hasta aquí, el `.` de `CN` solo lo sostenía una
/// huella congelada. Muere si se quita el `.` de `CN` o el de `SVLEN`.
#[test]
fn a_duplication_record_with_a_star_has_no_length_or_copies_for_it() {
    let dir = workdir("structural_duplication_star");
    fs::write(
        dir.join("ref.fa"),
        format!(
            ">chr1\n{}\n",
            String::from_utf8_lossy(&common::lcg_bases(3000, 5))
        ),
    )
    .unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
         I1\t1\tchr1\t1000\tDUP\t80\t3\n\
         I2\t1\tchr1\t950\tDEL\t100\t.\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[[populations]]\n\
             id = \"P\"\nindividual_ids = [\"I1\", \"I2\"]\n[structural]\nlist = \"sv.tsv\"\n"
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    let [_, alt, info, i1, i2] = record(&records, 1000, true);
    assert!(alt.ends_with(",*"), "{alt}");
    assert_eq!(info, "SVTYPE=DUP;SVLEN=80,.;CN=3,.");
    assert_eq!((i1.as_str(), i2.as_str()), ("1|0", "2|0"));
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

/// Los haplotipos de un FASTA, por «individuo#copia#secuencia».
fn haplotypes_by_sequence(text: &str) -> BTreeMap<String, Vec<u8>> {
    fasta_records(text)
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect()
}

/// Los haplotipos de los dos individuos de una salida.
fn all_haplotypes(out: &std::path::Path) -> BTreeMap<String, Vec<u8>> {
    let mut all = BTreeMap::new();
    for individual in ["I1", "I2"] {
        all.extend(haplotypes_by_sequence(
            &fs::read_to_string(out.join(format!("haplotypes/{individual}.fa"))).unwrap(),
        ));
    }
    all
}

/// Los campos de los registros estructurales que empiezan en `contig:pos`.
fn structural_records(records: &[String], contig: &str, pos: usize) -> Vec<Vec<String>> {
    records
        .iter()
        .map(|line| line.split('\t').map(str::to_owned).collect::<Vec<_>>())
        .filter(|f| f[0] == contig && f[1] == pos.to_string() && f[7].contains("SVTYPE"))
        .collect()
}

/// **Duplicaciones dispersas e invertidas escritas a mano** (entrega 6b,
/// F1-EST-07), sin divergencia: los haplotipos, construidos aquí desde la
/// referencia, y los registros de la verdad (la dispersa, inserción en su
/// destino con `ORIGIN`; la invertida, con lo invertido en `ALT`), con los
/// SNP de cada copia copiados o anulados como manda el lado que da la
/// última base insertada.
#[test]
fn dispersed_and_inverted_duplications_reach_haplotypes_and_truth() {
    let dir = workdir("duplication_cases");
    let (chr1, chr2) = write_duplication_cases(&dir);
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let haplotypes = all_haplotypes(&out);
    let with_snps = |bases: &[u8], positions: &[usize]| {
        let mut copy = bases.to_vec();
        for &position in positions {
            copy[position - 1] = snp_base(bases, position);
        }
        copy
    };
    // I1 copia 1: el origen 1001..1100 con su SNP de 1050 (el de 1100,
    // anulado), tras la 500 de chr2.
    let source = with_snps(&chr1, &[1050])[1000..1100].to_vec();
    assert_eq!(haplotypes["I1#1#chr1"], with_snps(&chr1, &[1050]));
    assert_eq!(
        haplotypes["I1#1#chr2"],
        [&chr2[..500], &source, &chr2[500..]].concat()
    );
    // I1 copia 2: dos repeticiones invertidas delante del cuerpo, con el SNP
    // de 2080 (el de 2001, anulado).
    let body = with_snps(&chr1, &[2080])[2000..2080].to_vec();
    let inverted = common::reverse_complement(&body);
    assert_eq!(
        haplotypes["I1#2#chr1"],
        [&chr1[..2000], &inverted, &inverted, &body, &chr1[2080..]].concat()
    );
    assert_eq!(haplotypes["I1#2#chr2"], chr2);
    // I2 copia 1: el origen 501..580 con su SNP de 540 (el de 501, anulado),
    // invertido, tras el SNP del ancla 3000.
    let own = with_snps(&chr1, &[540, 3000]);
    let origin = common::reverse_complement(&own[500..580]);
    assert_eq!(
        haplotypes["I2#1#chr1"],
        [&own[..3000], &origin, &own[3000..]].concat()
    );
    let tandem = &chr2[1200..1260];
    assert_eq!(
        haplotypes["I2#2#chr2"],
        [&chr2[..1200], tandem, tandem, &chr2[1260..]].concat()
    );
    assert_eq!(haplotypes["I2#2#chr1"], chr1);

    let text = read_gz(&out.join("truth.vcf.gz"));
    assert!(text.contains("##INFO=<ID=ORIGIN,Number=1,Type=String,"));
    let records = vcf_records(&text);
    let text_of = |bases: &[u8]| String::from_utf8_lossy(bases).into_owned();
    let expected = [
        (
            "chr2",
            500,
            format!("A{}", text_of(&source)),
            "SVTYPE=INS;SVLEN=100;ORIGIN=chr1:1001-1100",
            "1|0",
            "0|0",
        ),
        (
            "chr1",
            2000,
            format!("C{}{}", text_of(&inverted), text_of(&inverted)),
            "SVTYPE=DUP;SVLEN=80;CN=3",
            "0|1",
            "0|0",
        ),
        (
            "chr1",
            3000,
            format!("C{}", text_of(&origin)),
            "SVTYPE=INS;SVLEN=80;ORIGIN=chr1:501-580",
            "0|0",
            "1|0",
        ),
        (
            "chr2",
            1200,
            format!("A{}", text_of(tandem)),
            "SVTYPE=DUP;SVLEN=60;CN=2",
            "0|0",
            "0|1",
        ),
    ];
    for (contig, pos, alternate, info, i1, i2) in expected {
        let found = structural_records(&records, contig, pos);
        assert_eq!(found.len(), 1, "{contig}:{pos}");
        let f = &found[0];
        assert_eq!(
            (f[4].as_str(), f[7].as_str(), f[9].as_str(), f[10].as_str()),
            (alternate.as_str(), info, i1, i2),
            "{contig}:{pos}"
        );
    }
    // Los SNP anulados no salen (eran de una sola copia); el del ancla de la
    // dispersa invertida va delante de su registro.
    for position in ["1100", "2001", "501"] {
        assert!(
            !records
                .iter()
                .any(|r| r.starts_with(&format!("chr1\t{position}\t"))),
            "{position}"
        );
    }
    let at_3000: Vec<&String> = records
        .iter()
        .filter(|r| r.starts_with("chr1\t3000\t"))
        .collect();
    assert_eq!(at_3000.len(), 2);
    assert!(!at_3000[0].contains("SVTYPE") && at_3000[1].contains("SVTYPE=INS"));
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let structural = &scenario["counts"]["structural"];
    assert_eq!(structural["dispersed_duplications"], 2, "{structural}");
    assert_eq!(structural["tandem_duplications"], 2, "{structural}");
    assert_eq!(structural["inverted_duplications"], 2, "{structural}");
    assert_eq!(structural["small_alleles_cancelled"], 3, "{structural}");
    assert_eq!(structural["divergence_base_changes"], 0, "{structural}");
}

/// **La divergencia llega a lo insertado y se cuenta** (F1-EST-07). En las
/// explícitas, va dentro de `ALT`, que coincide con el haplotipo y ya no es
/// el cuerpo; en las simbólicas, solo la recoge el FASTA de haplotipos: los
/// bordes son los de la referencia y lo añadido no es la copia del cuerpo;
/// `SVLEN` de la dispersa simbólica es lo que mide lo insertado en su
/// haplotipo, y `scenario.json` cuenta las dos simbólicas con divergencia.
/// La copia original del cuerpo no cambia (la divergencia es de las
/// repeticiones añadidas).
#[test]
fn divergence_reaches_the_inserted_sequence_and_is_counted() {
    let dir = workdir("duplication_divergence");
    let (chr1, chr2) = write_duplication_cases(&dir);
    common::with_divergence(&dir);
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let haplotypes = all_haplotypes(&out);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    // Explícita: la dispersa de I1 copia 1 en chr2.
    let disp = &structural_records(&records, "chr2", 500)[0];
    let inserted = &disp[4].as_bytes()[1..];
    let i1_1_chr2 = &haplotypes["I1#1#chr2"];
    assert_eq!(i1_1_chr2.len(), 2000 + inserted.len());
    assert_eq!(&i1_1_chr2[500..500 + inserted.len()], inserted);
    let mut source = chr1[1000..1100].to_vec();
    source[49] = snp_base(&chr1, 1050);
    assert_ne!(inserted, source.as_slice(), "la divergencia cambió algo");
    assert!(disp[7].contains(&format!("SVLEN={}", inserted.len())));
    // Explícita: la de tándem invertida de I1 copia 2. El cuerpo original
    // sigue tal cual tras lo añadido.
    let dup = &structural_records(&records, "chr1", 2000)[0];
    let added = &dup[4].as_bytes()[1..];
    let mut body = chr1[2000..2080].to_vec();
    body[79] = snp_base(&chr1, 2080);
    let inverted = common::reverse_complement(&body);
    assert_ne!(added, [inverted.clone(), inverted].concat().as_slice());
    let i1_2 = &haplotypes["I1#2#chr1"];
    assert_eq!(i1_2, &[&chr1[..2000], added, &body, &chr1[2080..]].concat());
    // Simbólica de tándem: bordes de la referencia (con el SNP de 1050 de la
    // copia delante) y lo añadido, que no es el cuerpo dos veces.
    let i1_1_chr1 = &haplotypes["I1#1#chr1"];
    let mut prefix = chr1[..1500].to_vec();
    prefix[1049] = snp_base(&chr1, 1050);
    assert_eq!(&i1_1_chr1[..1500], prefix.as_slice());
    let tail = &chr1[1500..];
    assert!(i1_1_chr1.ends_with(tail));
    let symbolic = &i1_1_chr1[1500..i1_1_chr1.len() - tail.len()];
    let body = &chr1[1500..2020];
    assert_ne!(symbolic, [body, body].concat().as_slice());
    assert!(symbolic.len().abs_diff(1040) < 60, "{}", symbolic.len());
    let differences = symbolic
        .iter()
        .zip(body.repeat(2))
        .filter(|(a, b)| **a != *b)
        .count();
    assert!(differences > 0);
    let record = &structural_records(&records, "chr1", 1500)[0];
    assert_eq!(record[4], "<DUP:TANDEM>");
    // Simbólica dispersa: `SVLEN` es lo que mide lo insertado.
    let i2_2_chr2 = &haplotypes["I2#2#chr2"];
    assert_eq!(&i2_2_chr2[..300], &chr2[..300]);
    let length = i2_2_chr2.len() - 2000 - 60;
    let record = &structural_records(&records, "chr2", 300)[0];
    assert_eq!(record[4], "<INS>");
    assert_eq!(
        record[7],
        format!("SVTYPE=INS;SVLEN={length};END=300;ORIGIN=chr1:1201-2300")
    );
    assert_ne!(&i2_2_chr2[300..300 + length], &chr1[1200..2300]);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let structural = &scenario["counts"]["structural"];
    assert_eq!(
        structural["symbolic_duplications_with_divergence"], 2,
        "{structural}"
    );
    let changes = structural["divergence_base_changes"].as_u64().unwrap()
        + structural["divergence_indels"].as_u64().unwrap();
    // 0,05 × (100 + 80 × 2 + 80 + 60 + 520 × 2 + 1100) ≈ 127.
    assert!((80..180).contains(&changes), "{structural}");
}

/// Escribe el escenario de los casos 51 a 54 con lecturas sin errores y
/// tartamudeo de tasa 1 y solo pasos de −1 (como en
/// [`tracts_added_by_structurals_stutter_in_the_reads`]), con la lista en las
/// columnas de la entrega 6b, la orientación dada para la duplicación de la
/// copia 2 de I1, las líneas de lista `extra` y la sección de duplicaciones
/// en tándem dada.
fn stutter_scenario(
    name: &str,
    orientation: &str,
    tandem: &str,
    extra: &str,
) -> std::path::PathBuf {
    let dir = workdir(name);
    write_structural_cases(&dir);
    let list = fs::read_to_string(dir.join("sv.tsv")).unwrap();
    let mut lines = list.lines();
    let mut rewritten = format!(
        "{}\tsource_contig\tsource_position\torientation\n",
        lines.next().unwrap()
    );
    for line in lines {
        let last = if line.contains("\tDUP\t") {
            orientation
        } else {
            "."
        };
        rewritten.push_str(&format!("{line}\t.\t.\t{last}\n"));
    }
    rewritten.push_str(extra);
    fs::write(dir.join("sv.tsv"), rewritten).unwrap();
    let config = fs::read_to_string(dir.join("config.toml")).unwrap();
    fs::write(
        dir.join("config.toml"),
        config.replace(
            "[output]",
            &format!(
                "{tandem}[reads]\ncoverage = 200\nerrors = false\nread_length = 60\n\
                 insert_mean = 150\ninsert_sd = 10\ninsert_min = 120\ninsert_max = 180\n\
                 [reads.stutter]\nstep_weights = [0.0, 0.0, 1.0, 0.0]\n\
                 rates = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]\n[output]"
            ),
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    out
}

/// **Un tracto de una repetición añadida con un cambio dentro no tartamudea**
/// (F1-EST-07, caso límite 60). La copia 2 de I1 triplica un cuerpo con un
/// `(CAG)×8` con divergencia 0,01 sin *indels*: con esta semilla, la primera
/// repetición añadida recibe un solo cambio de base, dentro del tracto, que
/// conserva una tirada pura de 5 `CAG` (tartamudearía si se colocara), y la
/// segunda ninguno. Con tartamudeo de tasa 1 y lecturas sin errores, toda
/// lectura que cubre el tracto cambiado (2471..2494 del haplotipo, base 1)
/// sin llegar al intacto es un trozo exacto del haplotipo; las que cubren el
/// intacto (2551..2574), no siempre: ese sí tartamudea.
#[test]
fn a_diverged_tract_of_an_added_repeat_does_not_stutter() {
    let out = stutter_scenario(
        "duplication_stutter_diverged",
        "+",
        "[structural.tandem_duplications]\nmean = 0.0\ndivergence = 0.01\n\
         divergence_indel_fraction = 0.0\n",
        "",
    );
    let i1 = haplotypes(&fs::read_to_string(out.join("haplotypes/I1.fa")).unwrap());
    let hap = &i1["I1#2"];
    // Lo añadido empieza en la 2460 del haplotipo (base 0: 2500 − 40 de la
    // deleción de 2001..2040) y cada repetición mide 80; el tracto va a 10
    // bases de su inicio.
    let (changed, intact) = ((2470, 2494), (2550, 2574));
    let pure = b"CAG".repeat(8);
    let differences = hap[changed.0..changed.1]
        .iter()
        .zip(&pure)
        .filter(|(a, b)| a != b)
        .count();
    assert_eq!(differences, 1);
    assert!(
        hap[changed.0..changed.1]
            .windows(15)
            .any(|w| w == b"CAG".repeat(5).as_slice()),
        "le queda una tirada de 5 unidades"
    );
    assert_eq!(&hap[intact.0..intact.1], pure.as_slice());
    let (mut exact, mut inexact, mut control) = (0, 0, 0);
    for name in ["R1", "R2"] {
        let text = read_gz(&out.join(format!("reads/I1_{name}.fastq.gz")));
        let lines: Vec<&str> = text.lines().collect();
        for record in lines.chunks(4) {
            let fields: Vec<&str> = record[0].split(':').collect();
            if fields[1] != "2" {
                continue;
            }
            let field = if name == "R1" { 3 } else { 5 };
            // El nombre da el inicio en base 1.
            let start = fields[field].parse::<usize>().unwrap() - 1;
            let read = record[1].as_bytes();
            let end = start + read.len();
            let slice = &hap[start..end];
            let same = read == slice || common::reverse_complement(read) == slice;
            if start <= changed.0 && end >= changed.1 && end <= intact.0 {
                if same {
                    exact += 1;
                } else {
                    inexact += 1;
                }
            }
            if start >= changed.1 && start <= intact.0 && end >= intact.1 && end <= 2620 && !same {
                control += 1;
            }
        }
    }
    assert!(exact > 20, "{exact}");
    assert_eq!(inexact, 0);
    assert!(control > 5, "{control}");
}

/// **Un tracto de una duplicación invertida tartamudea con el motivo
/// complementado** (F1-EST-07). La copia 2 de I1 triplica, invertido, un
/// cuerpo con un `(CAG)×8`: las dos repeticiones añadidas lo llevan como
/// `(CTG)×8` (en 2507..2530 y 2587..2610 del haplotipo, base 1). Con tasa 1
/// y solo pasos de −1, las lecturas que empiezan antes de la 2541 solo
/// pueden ver la primera, y la muestran como `(CTG)×7` con sus bordes; leído
/// con el motivo sin complementar, el tracto no tendría tirada pura y no
/// tartamudearía.
#[test]
fn an_inverted_duplication_tract_stutters_with_the_complemented_motif() {
    let out = stutter_scenario("duplication_stutter_inverted", "-", "", "");
    let i1 = haplotypes(&fs::read_to_string(out.join("haplotypes/I1.fa")).unwrap());
    let hap = &i1["I1#2"];
    assert_eq!(&hap[2506..2530], b"CTG".repeat(8).as_slice());
    assert_eq!(&hap[2586..2610], b"CTG".repeat(8).as_slice());
    let mut needle = hap[2496..2506].to_vec();
    needle.extend(b"CTG".repeat(7));
    needle.extend_from_slice(&hap[2530..2540]);
    let mut found = 0;
    for (mate, field) in [("R1", 3), ("R2", 5)] {
        let text = read_gz(&out.join(format!("reads/I1_{mate}.fastq.gz")));
        let lines: Vec<&str> = text.lines().collect();
        for record in lines.chunks(4) {
            let name: Vec<&str> = record[0].split(':').collect();
            let start: usize = name[field].parse().unwrap();
            if name[1] != "2" || start > 2540 {
                continue;
            }
            let read = record[1].as_bytes();
            let reverse = common::reverse_complement(&needle);
            if read
                .windows(needle.len())
                .any(|w| w == needle.as_slice() || w == reverse.as_slice())
            {
                found += 1;
            }
        }
    }
    assert!(found > 5, "{found}");
}

/// **Un tracto del origen de una duplicación dispersa tartamudea también en
/// su destino** (el tartamudeo alcanza a todo tracto del haplotipo, decidido
/// el 10/11/2026, y F1-EST-07). La copia 1 de I2 copia `chr1:2505-2560`, con
/// el `(CAG)×8` de 2511..2534, tras la 3700: en su haplotipo, con la deleción
/// de 3001..3100 delante, el tracto copiado queda en 3607..3630 (base 1). Con
/// tasa 1 y solo pasos de −1, las lecturas muestran `(CAG)×7` con los bordes
/// del destino (cuatro bases de la referencia antes de lo insertado).
#[test]
fn a_dispersed_duplication_tract_stutters_in_the_reads() {
    let out = stutter_scenario(
        "duplication_stutter_dispersed",
        "+",
        "",
        "I2\t1\tchr1\t3700\tDISP\t56\t.\tchr1\t2505\t+\n",
    );
    let i2 = haplotypes(&fs::read_to_string(out.join("haplotypes/I2.fa")).unwrap());
    let hap = &i2["I2#1"];
    assert_eq!(&hap[3606..3630], b"CAG".repeat(8).as_slice());
    let mut needle = hap[3596..3606].to_vec();
    needle.extend(b"CAG".repeat(7));
    needle.extend_from_slice(&hap[3630..3640]);
    let reverse = common::reverse_complement(&needle);
    let mut found = 0;
    for mate in ["R1", "R2"] {
        let text = read_gz(&out.join(format!("reads/I2_{mate}.fastq.gz")));
        let lines: Vec<&str> = text.lines().collect();
        for record in lines.chunks(4) {
            if record[0].split(':').nth(1) != Some("1") {
                continue;
            }
            let read = record[1].as_bytes();
            if read
                .windows(needle.len())
                .any(|w| w == needle.as_slice() || w == reverse.as_slice())
            {
                found += 1;
            }
        }
    }
    assert!(found > 5, "{found}");
}

/// Los individuos que llevan algún alelo alternativo en los registros de
/// `records` que cumplen `select`.
fn carriers(
    records: &[String],
    samples: &[&str],
    select: impl Fn(&[&str]) -> bool,
) -> std::collections::BTreeSet<String> {
    let mut found = std::collections::BTreeSet::new();
    for record in records {
        let f: Vec<&str> = record.split('\t').collect();
        if !select(&f) {
            continue;
        }
        for (column, sample) in samples.iter().enumerate() {
            if f[9 + column].split('|').any(|allele| allele != "0") {
                found.insert((*sample).to_owned());
            }
        }
    }
    found
}

/// **Activar la divergencia, las invertidas o las dispersas no cambia el
/// resto del escenario** (F1-EST-07). Sobre un escenario sorteado con las
/// cuatro clases de la entrega 6:
///
/// - con divergencia en las de tándem, la verdad es la misma salvo el `ALT`
///   de sus registros, y los haplotipos de quien no lleva ninguna, iguales;
/// - con la mitad invertidas, los registros de las demás clases son los
///   mismos, y los haplotipos de quien no lleva ninguna de tándem en
///   ninguna de las dos salidas, iguales;
/// - con dispersas, los registros estructurales de las demás clases son los
///   mismos, y los haplotipos de quien no lleva ninguna dispersa, iguales.
///
/// Muere si la divergencia, la orientación o la dispersa gastan azar de
/// otro flujo.
#[test]
fn activating_the_new_duplications_changes_nothing_else() {
    let dir = workdir("duplication_independence");
    let base = format!(
        r#"
        seed = "{SEED}"
        [reference]
        sequences = [{{ id = "c1", length = 30000 }}, {{ id = "c2", length = 5000 }}]
        [snvs]
        snp_density = 0.01
        indel_density = 0.002
        [[populations]]
        id = "P"
        size = 8
        frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
        [structural.deletions]
        mean = 1.0
        max_length = 400
        [structural.insertions]
        mean = 1.0
        max_length = 400
        [structural.tandem_duplications]
        mean = 1.0
        max_length = 300
        [structural.inversions]
        mean = 1.0
        max_length = 400
        [output]
        haplotypes = true
        "#
    );
    let variants = [
        ("base", base.clone()),
        (
            "divergence",
            base.replace("max_length = 300", "max_length = 300\ndivergence = 0.05"),
        ),
        (
            "inverted",
            base.replace(
                "max_length = 300",
                "max_length = 300\ninverted_fraction = 0.5",
            ),
        ),
        (
            "dispersed",
            base.replace(
                "[output]",
                "[structural.dispersed_duplications]\nmean = 1.0\nmax_length = 400\n[output]",
            ),
        ),
    ];
    let mut outputs = BTreeMap::new();
    for (name, config) in variants {
        let path = dir.join(format!("{name}.toml"));
        fs::write(&path, config).unwrap();
        let out = dir.join(name);
        run_ok(&path, &out, 2);
        let files = tree(&out);
        let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
        outputs.insert(name, (files, records));
    }
    let samples: Vec<String> = (1..=8).map(|i| format!("P_{i}")).collect();
    let samples: Vec<&str> = samples.iter().map(String::as_str).collect();
    let (base_files, base_records) = &outputs["base"];
    let svtype = |f: &[&str], kind: &str| f[7].contains(&format!("SVTYPE={kind}"));
    let is_dispersed = |f: &[&str]| f[7].contains("ORIGIN=");
    let same_haplotypes = |files: &BTreeMap<std::path::PathBuf, Vec<u8>>,
                           except: &std::collections::BTreeSet<String>| {
        let mut compared = 0;
        for sample in &samples {
            if except.contains(*sample) {
                continue;
            }
            let path = std::path::PathBuf::from(format!("haplotypes/{sample}.fa"));
            assert!(files[&path] == base_files[&path], "{sample}");
            compared += 1;
        }
        compared
    };
    for (name, (files, _)) in &outputs {
        assert!(
            files[std::path::Path::new("reference.fa")]
                == base_files[std::path::Path::new("reference.fa")],
            "{name}"
        );
    }
    // Divergencia: la misma verdad salvo el ALT de las de tándem.
    let (files, records) = &outputs["divergence"];
    let masked = |records: &[String]| -> Vec<String> {
        records
            .iter()
            .map(|r| {
                let mut f: Vec<&str> = r.split('\t').collect();
                if f[7].contains("SVTYPE=DUP") {
                    f[4] = "?";
                }
                f.join("\t")
            })
            .collect()
    };
    assert_eq!(masked(records), masked(base_records));
    assert_ne!(records, base_records, "la divergencia cambió algo");
    let with_duplication = carriers(base_records, &samples, |f| svtype(f, "DUP"));
    assert!(same_haplotypes(files, &with_duplication) > 0);
    // Invertidas: los registros de las demás clases, iguales.
    let others = |records: &[String]| -> Vec<String> {
        records
            .iter()
            .filter(|r| {
                let f: Vec<&str> = r.split('\t').collect();
                f[7].contains("SVTYPE=") && !svtype(&f, "DUP")
            })
            .cloned()
            .collect()
    };
    let (files, records) = &outputs["inverted"];
    assert!(!others(base_records).is_empty());
    assert_eq!(others(records), others(base_records));
    assert_ne!(records, base_records, "la orientación cambió algo");
    let mut with_duplication = carriers(base_records, &samples, |f| svtype(f, "DUP"));
    with_duplication.extend(carriers(records, &samples, |f| svtype(f, "DUP")));
    assert!(same_haplotypes(files, &with_duplication) > 0);
    // Dispersas: los registros estructurales de las demás clases, iguales.
    let not_dispersed = |records: &[String]| -> Vec<String> {
        records
            .iter()
            .filter(|r| {
                let f: Vec<&str> = r.split('\t').collect();
                f[7].contains("SVTYPE=") && !is_dispersed(&f)
            })
            .cloned()
            .collect()
    };
    let (files, records) = &outputs["dispersed"];
    assert_eq!(not_dispersed(records), not_dispersed(base_records));
    let with_dispersed = carriers(records, &samples, |f| is_dispersed(f));
    assert!(!with_dispersed.is_empty());
    assert!(same_haplotypes(files, &with_dispersed) > 0);
}

/// Un error en las columnas nuevas de la lista (entrega 6b) sale con el
/// fichero y la línea, y no deja salida.
#[test]
fn new_list_column_errors_name_the_file_and_line_and_leave_no_output() {
    let dir = workdir("duplication_errors");
    write_duplication_cases(&dir);
    for (from, to, expected) in [
        (
            "I2\t1\tchr1\t3000\tDISP\t80\t.\tchr1\t501\t-",
            "I2\t1\tchr1\t3000\tDISP\t80\t.\tchr1\t501\tx",
            "sv.tsv: línea 4 de la lista de estructurales: orientación «x» inválida",
        ),
        (
            "I1\t2\tchr1\t2000\tDUP\t80\t3\t.\t.\t-",
            "I1\t2\tchr1\t2000\tDUP\t80\t3\tchr1\t1\t-",
            "sv.tsv: línea 3 de la lista de estructurales: source_contig y source_position",
        ),
        (
            "I1\t1\tchr2\t500\tDISP\t100\t.\tchr1\t1001\t+",
            "I1\t1\tchr2\t500\tDISP\t100\t.\tchr1\t3950\t+",
            "sv.tsv: línea 2 de la lista de estructurales: el origen (chr1, desde la base 3950",
        ),
    ] {
        let list = fs::read_to_string(dir.join("sv.tsv")).unwrap();
        assert!(list.contains(from), "{from}");
        fs::write(dir.join("bad.tsv"), list.replace(from, to)).unwrap();
        let config = fs::read_to_string(dir.join("config.toml")).unwrap();
        fs::write(
            dir.join("bad.toml"),
            config.replace("\"sv.tsv\"", "\"bad.tsv\""),
        )
        .unwrap();
        let out = dir.join("out");
        let result = common::gps(&[
            "run",
            dir.join("bad.toml").to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
        ]);
        assert!(!result.status.success());
        let error = String::from_utf8_lossy(&result.stderr).replace("bad.tsv", "sv.tsv");
        assert!(error.contains(expected), "{error}");
        assert!(!out.exists());
    }
}

/// FNV-1a de 64 bits: una huella sin dependencias para congelar salidas.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
        (hash ^ u64::from(*byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// El escenario sorteado de `tests/reproducibility.rs` tal como era en la
/// entrega 6: las cuatro clases de entonces, explícitas y simbólicas, con
/// lecturas, tartamudeo y PCR.
const ENTREGA_6_SCENARIO: &str = r#"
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
coverage = 4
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
[structural.inversions]
mean = 0.5
[output]
haplotypes = true
"#;

/// Las huellas FNV-1a de cada salida (salvo `scenario.json`) de los dos
/// escenarios de [`without_the_new_duplications_the_output_is_that_of_entrega_6`],
/// tomadas con el programa de la entrega 6 (commit `aefc3a0`) el 10/11/2026.
const ENTREGA_6_DIGESTS: &[(&str, &str, u64)] = &[
    ("cases", "haplotypes/I1.fa", 0xa2719bcdfb08194b),
    ("cases", "haplotypes/I2.fa", 0x2046ea835bef7373),
    ("cases", "reads/I1_R1.fastq.gz", 0xaa87bf1d2ed741ca),
    ("cases", "reads/I1_R2.fastq.gz", 0x8d475a2dc68b8278),
    ("cases", "reads/I2_R1.fastq.gz", 0x69f60fe57bb3f8d3),
    ("cases", "reads/I2_R2.fastq.gz", 0x2af005045a936989),
    ("cases", "reference.fa", 0x8cee85bab8161071),
    ("cases", "truth.vcf.gz", 0x8fb4413fbc1663a8),
    // Rehecha el 24/12/2026 con la versión 2.0.0-alfa.1 (entrega 19): solo
    // cambia el índice, por la longitud de la versión en la cabecera; el
    // mismo árbol con la versión 1.0.0 da la huella de antes.
    // Rehecha el 28/12/2026 con la 2.0.0-alfa.5 (entrega 23): solo cambia el
    // índice, por la versión de la cabecera; con la versión aún en alfa.4,
    // la huella de antes pasa.
    // Rehecha el 28/12/2026 con la 2.0.0 (entrega 24), por la misma causa:
    // solo cambia el índice.
    // Rehecha el 30/12/2026 con la 3.0.0-alfa.1 (entrega 26), por la misma
    // causa: solo cambia el índice. Con el código de la entrega 26 y la
    // versión aún en 2.0.2, la huella de antes pasa.
    ("cases", "truth.vcf.gz.tbi", 0x56aaab031eea04dd),
    ("drawn", "haplotypes/A_1.fa", 0x42cf1161203e4e9d),
    ("drawn", "haplotypes/A_2.fa", 0xc43b59115f75848d),
    ("drawn", "haplotypes/A_3.fa", 0xd4ef3a70764d5e25),
    ("drawn", "haplotypes/A_4.fa", 0x44e975ee91d8d9eb),
    ("drawn", "haplotypes/A_5.fa", 0x834b0cc1c723c6ac),
    ("drawn", "haplotypes/A_6.fa", 0xd2bbde34c4529ec4),
    ("drawn", "haplotypes/A_7.fa", 0x2158085829e9917b),
    ("drawn", "haplotypes/B_1.fa", 0x8f3746c2d1970dd3),
    ("drawn", "haplotypes/B_2.fa", 0x17593014376e719e),
    ("drawn", "haplotypes/B_3.fa", 0x8e089500888c252e),
    ("drawn", "haplotypes/B_4.fa", 0x53c44491671e27a7),
    ("drawn", "reads/A_1_R1.fastq.gz", 0xe2308ebda04c3a09),
    ("drawn", "reads/A_1_R2.fastq.gz", 0x5b8bbb8898105241),
    ("drawn", "reads/A_2_R1.fastq.gz", 0x4839ccd28af563ca),
    ("drawn", "reads/A_2_R2.fastq.gz", 0xfbb967f0b5473684),
    ("drawn", "reads/A_3_R1.fastq.gz", 0x13f543cdcb5c2e53),
    ("drawn", "reads/A_3_R2.fastq.gz", 0x00113b36a3b7437d),
    ("drawn", "reads/A_4_R1.fastq.gz", 0x280cebb5a2ff2076),
    ("drawn", "reads/A_4_R2.fastq.gz", 0xf0443b92f7f92323),
    ("drawn", "reads/A_5_R1.fastq.gz", 0xf865eafd8bd75db6),
    ("drawn", "reads/A_5_R2.fastq.gz", 0x3e2ea0a7fb33fa8f),
    ("drawn", "reads/A_6_R1.fastq.gz", 0x0a7fe92cd5d59c83),
    ("drawn", "reads/A_6_R2.fastq.gz", 0xb88173b9d3e9105f),
    ("drawn", "reads/A_7_R1.fastq.gz", 0x3b135e1a2672b243),
    ("drawn", "reads/A_7_R2.fastq.gz", 0xefdabcc0884e5cfc),
    ("drawn", "reads/B_1_R1.fastq.gz", 0x80c5f2449cd8db1f),
    ("drawn", "reads/B_1_R2.fastq.gz", 0x14632d740f6cd1f3),
    ("drawn", "reads/B_2_R1.fastq.gz", 0x640220886e67027d),
    ("drawn", "reads/B_2_R2.fastq.gz", 0x87e4f827eca2b528),
    ("drawn", "reads/B_3_R1.fastq.gz", 0x2207a6a2dc612301),
    ("drawn", "reads/B_3_R2.fastq.gz", 0xe181ed03f0a69360),
    ("drawn", "reads/B_4_R1.fastq.gz", 0x8a03408efaf2c568),
    ("drawn", "reads/B_4_R2.fastq.gz", 0xb21554486602a251),
    ("drawn", "reference.fa", 0x4fb5ccffcd0ea6e7),
    ("drawn", "truth.vcf.gz", 0x3c0a0550e90f23d6),
    // Rehecha el 24/12/2026 con la versión 2.0.0-alfa.1 (entrega 19): solo
    // cambia el índice, por la longitud de la versión en la cabecera; el
    // mismo árbol con la versión 1.0.0 da la huella de antes.
    // Rehecha el 28/12/2026 con la 2.0.0-alfa.5 (entrega 23): solo cambia el
    // índice, por la versión de la cabecera; con la versión aún en alfa.4,
    // la huella de antes pasa.
    // Rehecha el 28/12/2026 con la 2.0.0 (entrega 24), por la misma causa:
    // solo cambia el índice.
    // Rehecha el 30/12/2026 con la 3.0.0-alfa.1 (entrega 26), por la misma
    // causa: solo cambia el índice. Con el código de la entrega 26 y la
    // versión aún en 2.0.2, la huella de antes pasa.
    ("drawn", "truth.vcf.gz.tbi", 0x7732c865d3b4681a),
];

/// **Sin divergencia, sin dispersas y sin invertidas, la salida es la de la
/// entrega 6 byte a byte** (F1-EST-07, «sin ella, todo sale como en E6»).
/// Dos escenarios: el escrito a mano de los casos 51 a 54 (en la lista de la
/// entrega 6, de 7 columnas) con lecturas y tartamudeo, que lleva una
/// duplicación con un microsatélite en su cuerpo, y el sorteado de la
/// entrega 6 con las cuatro clases. Cada fichero, salvo `scenario.json`
/// (que puede ganar claves nuevas), tiene la huella que daba el programa de
/// la entrega 6. Muere ante cualquier cambio de esas salidas: si un cambio
/// futuro las mueve a propósito, esta tabla se renueva con él.
///
/// **Renovada en E8b** (calidades variables, que cambian los FASTQ a
/// propósito): los dos escenarios se ejecutan con la curva fija de calidad
/// (las dos desviaciones en 0), que reproduce la salida de antes byte a
/// byte; las huellas congeladas siguen siendo las de la entrega 6.
///
/// **Desde la entrega 9** (política de versión, F1-VER-07): la versión se
/// neutraliza a [`common::FROZEN_VERSION`] en la línea `##source` de la verdad
/// ([`common::frozen_tree`]), así que subirla no
/// cambia las huellas; cualquier otra línea o registro, sí. La huella
/// de `truth.vcf.gz` es ahora la de su texto descomprimido, rehecha el
/// 14/11/2026: con el binario de 0.3.0 (commit `ddf7b18`), la verdad
/// comprimida daba la huella congelada de antes y su texto, la de ahora.
#[test]
fn without_the_new_duplications_the_output_is_that_of_entrega_6() {
    let dir = workdir("entrega_6_identity");
    let cases = dir.join("cases");
    fs::create_dir(&cases).unwrap();
    write_structural_cases(&cases);
    let config = fs::read_to_string(cases.join("config.toml")).unwrap();
    fs::write(
        cases.join("config.toml"),
        config.replace(
            "[output]",
            "[reads]\ncoverage = 8\nquality_read_sd = 0\nquality_base_sd = 0\n\
             [reads.stutter]\nstep_weights = [0.05, 0.15, 0.6, 0.2]\n\
             rates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]\n[output]",
        ),
    )
    .unwrap();
    let drawn = dir.join("drawn");
    fs::create_dir(&drawn).unwrap();
    fs::write(
        drawn.join("config.toml"),
        format!("seed = \"{SEED}\"\n{ENTREGA_6_SCENARIO}").replace(
            "[reads]\n",
            "[reads]\nquality_read_sd = 0\nquality_base_sd = 0\n",
        ),
    )
    .unwrap();
    let mut digests = Vec::new();
    for (name, input) in [("cases", &cases), ("drawn", &drawn)] {
        let out = input.join("out");
        run_ok(&input.join("config.toml"), &out, 2);
        for (path, bytes) in frozen_tree(&out) {
            if path != std::path::Path::new("scenario.json") {
                digests.push((name, path.to_string_lossy().into_owned(), fnv1a(&bytes)));
            }
        }
    }
    digests.sort();
    let expected: Vec<(&str, String, u64)> = ENTREGA_6_DIGESTS
        .iter()
        .map(|(name, path, digest)| (*name, (*path).to_owned(), *digest))
        .collect();
    assert_eq!(digests, expected);
}

/// Escribe y ejecuta el escenario de la marca `INVDUP`: `chr1` de 12 000
/// bases, tres individuos y la lista `list` (filas de la lista de la entrega
/// 6b). Devuelve la referencia, la verdad entera y los haplotipos.
fn run_invdup(name: &str, list: &str) -> (Vec<u8>, String, BTreeMap<String, Vec<u8>>) {
    let dir = workdir(name);
    let mut chr1 = common::lcg_bases(12_000, 111);
    // Anclas y bordes de los cuerpos y orígenes, para que cada duplicación
    // quepa normalizada en las dos orientaciones (F1-EST-08): el ancla no
    // repite la última base del cuerpo ni la complementaria de la primera.
    for (at, base) in [
        (1000, b'A'),
        (1001, b'C'),
        (2100, b'C'),
        (6000, b'A'),
        (9000, b'A'),
        (3001, b'C'),
        (4100, b'C'),
        (4501, b'C'),
        (5600, b'C'),
        (11_000, b'A'),
        (11_001, b'C'),
        (11_080, b'C'),
    ] {
        chr1[at - 1] = base;
    }
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&chr1)),
    )
    .unwrap();
    fs::write(
        dir.join("sv.tsv"),
        format!(
            "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\tsource_contig\t\
             source_position\torientation\n{list}"
        ),
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [[populations]]
            id = "P"
            individual_ids = ["I1", "I2", "I3"]
            [structural]
            list = "sv.tsv"
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let mut haplotypes = BTreeMap::new();
    for individual in ["I1", "I2", "I3"] {
        let text = fs::read_to_string(out.join(format!("haplotypes/{individual}.fa"))).unwrap();
        for (name, lines) in fasta_records(&text) {
            haplotypes.insert(name, lines.concat().into_bytes());
        }
    }
    (chr1, read_gz(&out.join("truth.vcf.gz")), haplotypes)
}

/// **Caso límite 111** (F1-EST-08, marca de orientación; decidido por el
/// responsable el 14/11/2026). Sin divergencia, en `chr1` (posiciones base
/// 1):
///
/// - `I1`: en la copia 1, una duplicación en tándem **simbólica e invertida**
///   (ancla 1000, cuerpo de 1100 pb, 2 copias); en la copia 2, la misma sin
///   invertir. Solo difieren en la orientación: salen en **dos** registros,
///   y solo el de la copia 1 lleva `INVDUP`;
/// - `I2`: en la copia 1, una dispersa simbólica invertida (origen
///   3001-4100, destino tras la 6000), con `INVDUP`; en la copia 2, una
///   dispersa simbólica sin invertir (origen 4501-5600, destino tras la
///   9000), sin ella;
/// - `I3`: una duplicación en tándem **explícita** invertida (80 pb), sin la
///   marca: su secuencia ya dice la orientación.
///
/// La cabecera declara `INVDUP` una vez. En los haplotipos, el hueco de cada
/// simbólica es el complementario inverso del cuerpo o del origen si es
/// invertida, y el cuerpo o el origen tal cual si no. Con la misma lista sin
/// las simbólicas invertidas, ni la marca ni su cabecera. Muere si la marca
/// va en todas las simbólicas, en las explícitas o en ninguna, si la
/// cabecera se declara siempre o nunca, o si la orientación no separa los
/// registros.
#[test]
fn only_inverted_symbolic_duplications_carry_the_invdup_flag() {
    let rows = "I1\t1\tchr1\t1000\tDUP\t1100\t2\t.\t.\t-\n\
                I1\t2\tchr1\t1000\tDUP\t1100\t2\t.\t.\t+\n\
                I2\t1\tchr1\t6000\tDISP\t1100\t.\tchr1\t3001\t-\n\
                I2\t2\tchr1\t9000\tDISP\t1100\t.\tchr1\t4501\t+\n\
                I3\t1\tchr1\t11000\tDUP\t80\t2\t.\t.\t-\n";
    let (chr1, truth, haplotypes) = run_invdup("structural_invdup", rows);
    let declared: Vec<&str> = truth
        .lines()
        .filter(|line| line.starts_with("##INFO=<ID=INVDUP,"))
        .collect();
    assert_eq!(
        declared,
        [
            "##INFO=<ID=INVDUP,Number=0,Type=Flag,Description=\"The added copy of this symbolic \
          duplication is inverted and complemented\">"
        ]
    );
    let records = vcf_records(&truth);
    let summary: Vec<(String, String, String, String)> = records
        .iter()
        .map(|record| {
            let f: Vec<&str> = record.split('\t').collect();
            let alternate = if f[4].len() > 20 { "explicit" } else { f[4] };
            (
                f[1].to_owned(),
                alternate.to_owned(),
                f[7].to_owned(),
                f[9..].join(" "),
            )
        })
        .collect();
    let owned = |pos: &str, alt: &str, info: &str, gt: &str| {
        (
            pos.to_owned(),
            alt.to_owned(),
            info.to_owned(),
            gt.to_owned(),
        )
    };
    assert_eq!(
        summary,
        [
            owned(
                "1000",
                "<DUP:TANDEM>",
                "SVTYPE=DUP;SVLEN=1100;END=2100;CN=2",
                "0|1 0|0 0|0"
            ),
            owned(
                "1000",
                "<DUP:TANDEM>",
                "SVTYPE=DUP;SVLEN=1100;END=2100;CN=2;INVDUP",
                "1|0 0|0 0|0"
            ),
            owned(
                "6000",
                "<INS>",
                "SVTYPE=INS;SVLEN=1100;END=6000;ORIGIN=chr1:3001-4100;INVDUP",
                "0|0 1|0 0|0"
            ),
            owned(
                "9000",
                "<INS>",
                "SVTYPE=INS;SVLEN=1100;END=9000;ORIGIN=chr1:4501-5600",
                "0|0 0|1 0|0"
            ),
            owned(
                "11000",
                "explicit",
                "SVTYPE=DUP;SVLEN=80;CN=2",
                "0|0 0|0 1|0"
            ),
        ]
    );
    // El hueco de cada simbólica en su haplotipo, en base 0.
    let body = &chr1[1000..2100];
    let hole = |name: &str, at: usize| haplotypes[name][at..at + 1100].to_vec();
    assert_eq!(hole("I1#1#chr1", 1000), reverse_complement(body));
    assert_eq!(&hole("I1#1#chr1", 2100)[..], body);
    assert_eq!(&hole("I1#2#chr1", 1000)[..], body);
    assert_eq!(
        hole("I2#1#chr1", 6000),
        reverse_complement(&chr1[3000..4100])
    );
    assert_eq!(&hole("I2#2#chr1", 9000)[..], &chr1[4500..5600]);
    // Sin simbólicas invertidas, ni la marca ni su cabecera.
    let rows = "I1\t2\tchr1\t1000\tDUP\t1100\t2\t.\t.\t+\n\
                I2\t2\tchr1\t9000\tDISP\t1100\t.\tchr1\t4501\t+\n\
                I3\t1\tchr1\t11000\tDUP\t80\t2\t.\t.\t-\n";
    let (_, truth, _) = run_invdup("structural_invdup_none", rows);
    assert!(!truth.contains("INVDUP"), "{truth}");
}
