//! **Los cruces de la versión 3, entrega 26** (meiosis, F1 y F2;
//! `design/especificaciones-version-3-0.1.md`, sección 14): identidad con
//! la procedencia, parentales sin cambios, tramos bien formados, Mendel,
//! copia 1 de la F1, segregación, número y posición de los
//! entrecruzamientos, independencia entre secuencias, grupos de herencia,
//! garantías de las semillas y errores que dependen de los ficheros.
//!
//! Los oráculos son de la prueba ([`common::crosses`]): la reconstrucción
//! de cada copia desde la verdad y los grupos se calculan aquí, no con el
//! código de gps. `bcftools` 1.24 es el juez de Mendel. La prueba con
//! parentales de `[founders]` necesita uv, como las de los fundadores.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use common::crosses::{
    SATURATED_CROSSES, SATURATED_SEQUENCES, Supplied, Tract, alleles, check_tracts,
    crossover_statistics, groups_of, marker_fixture, parent_borders, read_ancestry, read_supplied,
    read_truth_columns, rebuild, reference_of, saturated, saturated_members, saturated_parents,
    saturated_trios, write_genotypes, write_reference,
};
use common::founders::{
    CONSTANT_MODEL, FoundersCase, founders_config, generate_with, with_selfing,
};
use common::{SEED, fasta_records, gps, lcg_bases, read_gz, run_ok, tree, vcf_records, workdir};

/// Escribe `config.toml` en `dir` y lo ejecuta con `threads` hilos en
/// `dir/<name>`.
fn run(dir: &Path, name: &str, config: &str, threads: usize) -> PathBuf {
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, config).unwrap();
    let out = dir.join(name);
    run_ok(&path, &out, threads);
    out
}

fn scenario_json(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

/// Los registros de la verdad recortados a las nueve primeras columnas y
/// las `keep` siguientes.
fn trimmed(out: &Path, keep: usize) -> Vec<String> {
    vcf_records(&read_gz(&out.join("truth.vcf.gz")))
        .iter()
        .map(|record| {
            record
                .split('\t')
                .take(9 + keep)
                .collect::<Vec<_>>()
                .join("\t")
        })
        .collect()
}

/// **Parentales sin cambios** (V3-VAL-02 y la primera garantía de
/// V3-SEM-02): con el fixture saturado, el VCF con `[[crosses]]` recortado a
/// las nueve primeras columnas y las dos de `[[populations]]` es idéntico,
/// registro a registro, al de sin `[[crosses]]`, y los haplotipos y las
/// lecturas de los parentales son los mismos bytes. El fixture lo exige
/// así: los cortes caen dentro de los grupos (se comprueba que hay
/// desplazados y descartados) y, sin el desplazamiento, una copia mezclaría
/// la deleción de una copia parental con el SNP o la inserción de la otra,
/// un alelo nuevo que da registros nuevos. Muere sin el desplazamiento, con
/// grupos sacados de los `REF` en bruto y con los de otra secuencia.
#[test]
fn the_crosses_leave_the_populations_unchanged() {
    let dir = workdir("crosses_populations_unchanged");
    let head = saturated(&dir);
    let tail = "[reads]\ncoverage = 1.0\n[output]\nhaplotypes = true\n";
    let alone = run(&dir, "alone", &format!("{head}{tail}"), 2);
    let crossed = run(
        &dir,
        "crossed",
        &format!("{head}{SATURATED_CROSSES}{tail}"),
        2,
    );
    let expected = trimmed(&alone, 2);
    assert!(expected.len() > 2000, "{}", expected.len());
    assert_eq!(trimmed(&crossed, 2), expected);
    for file in [
        "haplotypes/P1_1.fa",
        "haplotypes/P2_1.fa",
        "reads/P1_1_R1.fastq.gz",
        "reads/P1_1_R2.fastq.gz",
        "reads/P2_1_R1.fastq.gz",
        "reads/P2_1_R2.fastq.gz",
    ] {
        assert_eq!(
            fs::read(alone.join(file)).unwrap(),
            fs::read(crossed.join(file)).unwrap(),
            "{file}"
        );
    }
    // El fixture está saturado: hay cortes desplazados y descartados.
    let crosses = &scenario_json(&crossed)["crosses"];
    let sum = |key: &str| -> u64 {
        crosses
            .as_array()
            .unwrap()
            .iter()
            .map(|cross| {
                let counts = &cross["crossovers"];
                counts["generations"][0][key].as_u64().unwrap()
                    + counts["f1_plant"]
                        .get(key)
                        .and_then(serde_json::Value::as_u64)
                        .unwrap_or(0)
            })
            .sum()
    };
    assert!(sum("shifted") >= 5, "{crosses}");
    assert!(sum("discarded") >= 1, "{crosses}");
    // Sin cruces, ni procedencia ni bloque de cruces.
    assert!(!alone.join("ancestry.tsv").exists());
    assert!(scenario_json(&alone).get("crosses").is_none());
}

/// **Grupos de herencia** (V3-VAL-13) y **tramos bien formados**
/// (V3-VAL-03), con el fixture saturado: ningún borde de tramo de
/// `ancestry.tsv` cae dentro de un grupo, calculado aquí desde los
/// registros suministrados ([`groups_of`]). Muere sin el desplazamiento (los
/// cortes caen dentro de las unidades y de la cola), con los grupos sacados
/// de los `REF` en bruto en vez de los tramos alineados (la segunda clase de
/// unidades) y con los grupos de otra secuencia (los loci están en la
/// segunda).
#[test]
fn no_tract_border_falls_inside_an_inheritance_group() {
    let dir = workdir("crosses_groups");
    let head = saturated(&dir);
    let out = run(&dir, "out", &format!("{head}{SATURATED_CROSSES}"), 2);
    let tracts = read_ancestry(&out);
    check_tracts(
        &tracts,
        &SATURATED_SEQUENCES,
        &saturated_members(),
        saturated_parents,
    );
    let reference = reference_of(&out);
    let groups = groups_of(&read_supplied(&dir.join("genotypes.vcf")), &reference);
    // Las 300 + 500 unidades y la cola, todo en `chr2`: los de la segunda
    // clase, por la alineación, de la 2 a la 7 de su unidad.
    assert_eq!(groups.len(), 1);
    assert_eq!(groups["chr2"].len(), 801);
    assert_eq!(groups["chr2"][0], (3, 6));
    assert_eq!(groups["chr2"][300], (3002, 3007));
    assert_eq!(groups["chr2"][800], (8001, 10_000));
    let mut borders = 0;
    for tract in tracts
        .iter()
        .filter(|t| t.start > 1 && t.sequence == "chr2")
    {
        borders += 1;
        let border = tract.start;
        assert!(
            !groups["chr2"]
                .iter()
                .any(|(start, end)| *start < border && border <= *end),
            "a border falls inside a group: {tract:?}"
        );
    }
    assert!(borders >= 5, "{borders}");
}

/// Ejecuta `bcftools +mendelian2` 1.24 sobre la verdad de `out` con el
/// pedigrí `trios` (hijo, padre, madre) y devuelve sus líneas de recuento.
fn mendelian(out: &Path, trios: &[(String, String, String)]) -> BTreeMap<String, Vec<u64>> {
    let version = Command::new("bcftools").arg("--version").output().unwrap();
    assert!(String::from_utf8_lossy(&version.stdout).starts_with("bcftools 1.24\n"));
    let pedigree = out.join("pedigree.txt");
    let text: String = trios
        .iter()
        .map(|(child, father, mother)| format!("f\t{child}\t{father}\t{mother}\t1\n"))
        .collect();
    fs::write(&pedigree, text).unwrap();
    let result = Command::new("bcftools")
        .args([
            "+mendelian2",
            out.join("truth.vcf.gz").to_str().unwrap(),
            "-P",
            pedigree.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let stdout = String::from_utf8(result.stdout).unwrap();
    // El aviso del número de tríos sale por la salida de error.
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        stderr.contains(&format!("Identified {} complete trios", trios.len())),
        "{stderr}"
    );
    assert_eq!(stdout.matches("\nTRIO\t").count(), trios.len(), "{stdout}");
    stdout
        .lines()
        .filter(|line| !line.starts_with('#') && !line.starts_with("TRIO"))
        .map(|line| {
            let mut fields = line.split('\t');
            let key = fields.next().unwrap().to_owned();
            let values = fields
                .take_while(|f| !f.starts_with('#'))
                .map(|f| f.trim().parse().unwrap())
                .collect();
            (key, values)
        })
        .collect()
}

/// **Mendel** (V3-VAL-04) con el fixture saturado: `bcftools +mendelian2`
/// sobre los tríos escritos ([`saturated_trios`]): cada F1 frente a (A, B),
/// las plantas F1 frente a (A, B), cada F2 frente a (F1, F1), con la
/// autofecundación como el mismo padre y madre, cada BC1 frente a (A, F1)
/// y, con purificación, cada purificado frente a su parental dos veces y la
/// planta F1 frente a los dos purificados. Ningún error, todos los sitios
/// evaluables y buenos en todos los tríos, y nada saltado ni sin regla: si
/// no, pasaría en vacío. Muere sin el desplazamiento, con grupos sacados de
/// los `REF` en bruto y con los grupos de otra secuencia: una copia con un
/// alelo nuevo no viene de ninguna copia parental.
#[test]
fn every_written_trio_is_mendelian() {
    let dir = workdir("crosses_mendel");
    let head = saturated(&dir);
    let out = run(&dir, "out", &format!("{head}{SATURATED_CROSSES}"), 2);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz"))).len() as u64;
    let trios = saturated_trios();
    let counts = mendelian(&out, &trios);
    for key in [
        "sites_ref_only",
        "sites_many_als",
        "sites_no_GT",
        "sites_not_diploid",
        "sites_no_rule",
        "sites_missing",
        "sites_merr",
    ] {
        assert_eq!(counts[key], [0], "{key}");
    }
    assert_eq!(counts["sites_good"], [records]);
    assert_eq!(counts["ngood"], vec![records; trios.len()]);
    for key in ["nmerr", "nmissing", "nno_rule"] {
        assert_eq!(counts[key], vec![0; trios.len()], "{key}");
    }
}

/// El fixture de la identidad (V3-VAL-01): dos secuencias en las que, en
/// una base de cada dos (bases alternas: seguidas se tocarían y formarían
/// un solo grupo), hay un SNP con cuatro alelos, uno por cada copia de los
/// dos parentales (`P1_1`: la referencia y el primer alternativo; `P2_1`, el
/// segundo y el tercero). Así cada tramo de cada copia se distingue de los
/// de las otras tres copias en cada sitio, y un borde desplazado una base
/// cambia un alelo. Una F1 (`X`, A = `P1_1`) y una F2 (`Y`), y de la
/// entrega 27 un BC2 (`B`), una RIL F4 (`R`), un DH (`D`) y una F2 con los
/// parentales purificados (`I`).
fn identity_fixture(dir: &Path) -> String {
    let lengths = [("chr1", 3000), ("chr2", 2001)];
    let mut sequences = Vec::new();
    let mut records: Vec<Supplied> = Vec::new();
    for (index, (name, length)) in lengths.iter().enumerate() {
        let bases = lcg_bases(*length, 101 + index as u64);
        for pos in (1..=*length).step_by(2) {
            let base = bases[pos - 1];
            let alternates: Vec<String> = b"ACGT"
                .iter()
                .filter(|b| **b != base)
                .map(|b| (*b as char).to_string())
                .collect();
            records.push((
                (*name).to_owned(),
                pos,
                (base as char).to_string(),
                alternates.join(","),
                vec!["0|1".into(), "2|3".into()],
            ));
        }
        sequences.push(((*name).to_owned(), bases));
    }
    write_reference(&dir.join("ref.fa"), &sequences);
    let contigs: Vec<(String, usize)> = lengths.iter().map(|(n, l)| ((*n).into(), *l)).collect();
    write_genotypes(
        &dir.join("genotypes.vcf"),
        &contigs,
        &["P1_1", "P2_1"],
        &records,
    );
    format!(
        "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\ngenotypes = \
         \"genotypes.vcf\"\n[[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \
         \"P2\"\nsize = 1\n[[crosses]]\nid = \"X\"\ndesign = \"f1\"\nparents = [\"P1_1\", \
         \"P2_1\"]\nsize = 12\nrecombination_rate = 1e-4\n[[crosses]]\nid = \"Y\"\ndesign = \
         \"f2\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = 12\nrecombination_rate = 1e-4\n\
         {}[output]\nhaplotypes = true\n",
        IDENTITY_E27_CROSSES.join("")
    )
}

/// Los cruces de la entrega 27 del fixture de la identidad.
const IDENTITY_E27_CROSSES: [&str; 4] = [
    "[[crosses]]\nid = \"B\"\ndesign = \"backcross\"\nbackcrosses = 2\nparents = [\"P1_1\", \
     \"P2_1\"]\nsize = 5\nrecombination_rate = 1e-4\n",
    "[[crosses]]\nid = \"R\"\ndesign = \"ril\"\ngeneration = 4\nparents = [\"P1_1\", \"P2_1\"]\n\
     size = 5\nrecombination_rate = 1e-4\n",
    "[[crosses]]\nid = \"D\"\ndesign = \"dh\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = 5\n\
     recombination_rate = 1e-4\n",
    "[[crosses]]\nid = \"I\"\ndesign = \"f2\"\ninbred_parents = true\nparents = [\"P1_1\", \
     \"P2_1\"]\nsize = 5\nrecombination_rate = 1e-4\n",
];

/// **Alelos y procedencia** (V3-VAL-01), **tramos bien formados**
/// (V3-VAL-03) y **copia 1 de la F1** (V3-VAL-04b). Cada copia de cada
/// individuo de los cruces, en su FASTA de haplotipos, es la referencia con,
/// en cada registro de la verdad, el alelo de la copia parental del tramo de
/// `ancestry.tsv` que lo contiene: lo reconstruye la prueba
/// ([`rebuild`]), por secuencia y no por `POS`; y en su columna de la verdad,
/// registro a registro, lleva ese mismo alelo (el escritor de la verdad toma
/// los alelos por otro camino). Con alelos distintos en las
/// cuatro copias parentales en una base de cada dos, muere si tramos y
/// alelos salen de flujos distintos y si un borde se desplaza una base. En
/// la F1, toda fila de la copia 1 viene de A (`P1_1`): la identidad no lo
/// caza si tramos y alelos se intercambian a la vez.
///
/// Con los diseños de la entrega 27: en el retrocruce, toda fila de la
/// copia 1 viene de A (muere el retrocruce a B); con purificación, los
/// descendientes vienen de `I_A` o `I_B` con `parent_copy` 1 (muere otra
/// copia, cuestión 7), la planta `I_F1` tiene la copia 1 entera de `I_A` y
/// la 2 de `I_B`, y las dos copias de cada purificado tienen las mismas
/// filas (V3-PAR-04).
#[test]
fn every_copy_is_its_parent_copy_tract_by_tract() {
    let dir = workdir("crosses_identity");
    let config = identity_fixture(&dir);
    let out = run(&dir, "out", &config, 2);
    let tracts = read_ancestry(&out);
    let mut members: Vec<String> = (1..=12).map(|n| format!("X_{n:02}")).collect();
    members.push("Y_F1".into());
    members.extend((1..=12).map(|n| format!("Y_{n:02}")));
    for (id, purified) in [("B", false), ("R", false), ("D", false), ("I", true)] {
        if purified {
            members.push(format!("{id}_A"));
            members.push(format!("{id}_B"));
        }
        members.push(format!("{id}_F1"));
        members.extend((1..=5).map(|n| format!("{id}_{n}")));
    }
    let parents = |id: &str| match id {
        "I_A" => ["P1_1".into(), "P1_1".into()],
        "I_B" => ["P2_1".into(), "P2_1".into()],
        _ if id.starts_with("I_") => ["I_A".into(), "I_B".into()],
        _ => saturated_parents(id),
    };
    check_tracts(
        &tracts,
        &[("chr1", 3000), ("chr2", 2001)],
        &members,
        parents,
    );
    // V3-VAL-04b: la copia 1 de toda F1 viene de A, y la 2 de B; con
    // purificación, de los purificados.
    for tract in tracts
        .iter()
        .filter(|t| t.individual.starts_with("X_") || t.individual.ends_with("_F1"))
    {
        let expected = match (tract.individual.as_str(), tract.copy) {
            ("I_F1", 1) => "I_A",
            ("I_F1", _) => "I_B",
            (_, 1) => "P1_1",
            _ => "P2_1",
        };
        assert_eq!(tract.parent, expected, "{tract:?}");
    }
    // El retrocruce vuelve siempre a A: su copia 1 es un gameto de A.
    let backcross: Vec<&Tract> = tracts
        .iter()
        .filter(|t| t.individual.starts_with("B_") && t.individual != "B_F1")
        .collect();
    assert!(
        backcross
            .iter()
            .filter(|t| t.copy == 1)
            .all(|t| t.parent == "P1_1")
    );
    assert!(backcross.iter().any(|t| t.copy == 2 && t.parent == "P2_1"));
    // Con purificación, siempre la copia 1 del purificado, y los dos
    // purificados, homocigotos en todo.
    let purified_rows: Vec<&Tract> = tracts
        .iter()
        .filter(|t| t.individual.starts_with("I_") && !t.individual.ends_with(['A', 'B']))
        .collect();
    assert!(purified_rows.iter().all(|t| t.parent_copy == 1));
    assert!(purified_rows.iter().any(|t| t.parent == "I_B"));
    for id in ["I_A", "I_B"] {
        let copy = |c: usize| -> Vec<(&str, usize, usize, &str, usize)> {
            tracts
                .iter()
                .filter(|t| t.individual == id && t.copy == c)
                .map(|t| {
                    (
                        t.sequence.as_str(),
                        t.start,
                        t.end,
                        t.parent.as_str(),
                        t.parent_copy,
                    )
                })
                .collect()
        };
        assert_eq!(copy(1), copy(2), "{id}");
        assert!(copy(1).len() >= 2, "{id}");
    }
    let (samples, records) = read_truth_columns(&out);
    let column = |id: &str| samples.iter().position(|s| s == id).unwrap();
    let reference = reference_of(&out);
    let mut borders = 0;
    for member in &members {
        let haplotypes = fasta_records(
            &fs::read_to_string(out.join(format!("haplotypes/{member}.fa"))).unwrap(),
        );
        for copy in 1..=2 {
            for (sequence, bases) in &reference {
                let own: Vec<&Tract> = tracts
                    .iter()
                    .filter(|t| {
                        &t.individual == member && t.copy == copy && &t.sequence == sequence
                    })
                    .collect();
                borders += own.len() - 1;
                let expected = rebuild(bases, &records, sequence, |record| {
                    let pos: usize = record[1].parse().unwrap();
                    let tract = own.iter().find(|t| t.start <= pos && pos <= t.end).unwrap();
                    alleles(&record[9 + column(&tract.parent)])[tract.parent_copy - 1]
                });
                let written = haplotypes[&format!("{member}#{copy}#{sequence}")].concat();
                assert_eq!(
                    written.as_bytes(),
                    expected.as_slice(),
                    "{member} copy {copy} {sequence}"
                );
                // Y registro a registro, en su columna de la verdad: el
                // escritor y las salidas por individuo toman los alelos por
                // caminos distintos, y el FASTA solo vigila el segundo.
                for record in records.iter().filter(|r| r[0] == *sequence) {
                    let pos: usize = record[1].parse().unwrap();
                    let tract = own.iter().find(|t| t.start <= pos && pos <= t.end).unwrap();
                    assert_eq!(
                        alleles(&record[9 + column(member)])[copy - 1],
                        alleles(&record[9 + column(&tract.parent)])[tract.parent_copy - 1],
                        "{member} copy {copy} {sequence}:{pos}"
                    );
                }
            }
        }
    }
    assert!(borders >= 10, "{borders}");
}

/// Las secuencias de [`marker_fixture`] y una F2 de `size` con la tasa
/// `rate`.
fn segregation_fixture(dir: &Path, count: usize, length: usize, size: usize, rate: f64) -> String {
    marker_fixture(
        dir,
        count,
        length,
        &format!(
            "[[crosses]]\nid = \"F\"\ndesign = \"f2\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = \
             {size}\nrecombination_rate = {rate:e}\n"
        ),
    )
}

/// **Segregación de la F2** (V3-VAL-05) e **independencia entre
/// secuencias** (V3-VAL-12): 50 secuencias de 500 bases con un SNP en la
/// primera en que A y B difieren, y una tasa de 10⁻⁸ (un entrecruzamiento
/// cada 200 000 gametos y secuencia: la copia con que empieza el gameto lo
/// decide todo). Sobre los 60 descendientes y las 50 secuencias (3000
/// genotipos, de secuencias distintas: independientes), las proporciones son
/// 1 : 2 : 1; el estadístico ji cuadrado con dos grados de libertad no pasa
/// de 13,82 (falsa alarma 10⁻³). En cada copia, las parejas disjuntas de
/// secuencias (la 0 y la 1, la 2 y la 3…; 3000 parejas) son recombinantes
/// (un alelo de cada parental) con probabilidad ½: la fracción no se aleja
/// de ½ más de 4 errores típicos (0,0365; falsa alarma 6·10⁻⁵). Mueren: el
/// gameto que empieza siempre por la misma copia (todo AA), la F2 por cruce
/// con un parental (1 : 1 : 0) y un solo sorteo de copia inicial para todas
/// las secuencias (ningún recombinante).
#[test]
fn the_f2_segregates_one_two_one_and_sequences_are_independent() {
    let dir = workdir("crosses_segregation");
    let config = segregation_fixture(&dir, 50, 500, 60, 1e-8);
    let out = run(&dir, "out", &config, 2);
    let (samples, records) = read_truth_columns(&out);
    assert_eq!(records.len(), 50);
    let mut counts = [0_u64; 3];
    let descendants: Vec<usize> = samples
        .iter()
        .enumerate()
        .filter(|(_, s)| s.starts_with("F_") && *s != "F_F1")
        .map(|(column, _)| column)
        .collect();
    assert_eq!(descendants.len(), 60);
    for record in &records {
        for column in &descendants {
            let a = alleles(&record[9 + column]);
            counts[a[0] + a[1]] += 1;
        }
    }
    let total = counts.iter().sum::<u64>() as f64;
    let expected = [total / 4.0, total / 2.0, total / 4.0];
    let chi: f64 = counts
        .iter()
        .zip(expected)
        .map(|(o, e)| (*o as f64 - e).powi(2) / e)
        .sum();
    assert!(chi < 13.82, "{counts:?} chi² = {chi}");
    let mut recombinant = 0_u64;
    let mut pairs = 0_u64;
    for column in &descendants {
        for pair in records.chunks_exact(2) {
            for copy in 0..2 {
                let first = alleles(&pair[0][9 + column])[copy];
                let second = alleles(&pair[1][9 + column])[copy];
                recombinant += u64::from(first != second);
                pairs += 1;
            }
        }
    }
    let fraction = recombinant as f64 / pairs as f64;
    let sd = (0.25 / pairs as f64).sqrt();
    assert!((fraction - 0.5).abs() < 4.0 * sd, "{fraction} over {pairs}");
}

/// **Número y posición de los entrecruzamientos** (V3-VAL-08 y V3-VAL-09,
/// con la tasa uniforme): una secuencia de 100 kb sin variantes (sin grupos
/// que desplacen nada) y una tasa de 10⁻⁵, un Morgan; una F2 de 200, cuyas
/// 400 copias son gametos de la planta F1, contados en `ancestry.tsv` por
/// los bordes en que cambia `parent` (no con los recuentos de
/// `scenario.json`). El número es de Poisson de media 1: la media no se
/// aleja de 1 más de 0,2 (4 errores típicos; falsa alarma 6·10⁻⁵) y el
/// índice de dispersión, de 1 más de 0,3 (unos 4 errores típicos). Las
/// posiciones son uniformes: el estadístico de Kolmogorov-Smirnov no pasa de
/// 1,95/√n (falsa alarma 10⁻³). Mueren: la tasa por dos (media 2), un
/// entrecruzamiento obligatorio (media 1,37 y dispersión 0,5) y las
/// posiciones amontonadas en una mitad.
#[test]
fn crossovers_are_poisson_and_uniform() {
    let dir = workdir("crosses_crossovers");
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 100001 }}]\n\
         [[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n\
         [[crosses]]\nid = \"F\"\ndesign = \"f2\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = 200\n\
         recombination_rate = 1e-5\n"
    );
    let out = run(&dir, "out", &config, 2);
    let tracts = read_ancestry(&out);
    let borders = parent_borders(&tracts, |t| t.individual != "F_F1");
    assert_eq!(borders.len(), 400);
    let (mean, dispersion, ks, n) = crossover_statistics(&borders, 100_000);
    assert!((mean - 1.0).abs() < 0.2, "mean {mean}");
    assert!((dispersion - 1.0).abs() < 0.3, "dispersion {dispersion}");
    assert!(ks < 1.95 / (n as f64).sqrt(), "KS {ks} over {n}");
    // Los recuentos de `scenario.json` cuentan todos los sorteados.
    let document = scenario_json(&out);
    let drawn = document["crosses"][0]["crossovers"]["generations"][0]["drawn"]
        .as_u64()
        .unwrap();
    assert!(drawn as usize >= borders.iter().map(Vec::len).sum::<usize>());
}

/// **La misma media con parentales de `[founders]` y autofecundación alta**
/// (V3-VAL-08): A y B son dos fundadores de msprime con `selfing = 0.95`
/// (F de unos 0,9), y la F2 de 200 sobre 100 kb a 10⁻⁵ es la de
/// [`crossovers_are_poisson_and_uniform`], con sus umbrales. La meiosis de
/// los cruces no conoce la endogamia de los parentales: la media por copia
/// sigue siendo 1. Se cuenta por `parent`, no por alelos, así que no hace
/// falta que los fundadores sean homocigotos distintos. Caería con el factor
/// 1 − F de la autofecundación aplicado a la meiosis (media de unos 0,1);
/// el código no tiene ese factor, así que no se ha mutado: equivale a la
/// tasa multiplicada por 0,1, que caza la media.
#[test]
fn crossovers_keep_their_mean_with_selfed_founder_parents() {
    let dir = workdir("crosses_founders_selfing");
    let case = FoundersCase {
        ploidy: 2,
        individuals: 2,
        population_size: 1000.0,
        snp_rate: 1e-8,
        recombination_rate: 1e-8,
        sequences: 1,
        length: 100_001,
        seed: 26,
    };
    let crosses = "[[crosses]]\nid = \"F\"\ndesign = \"f2\"\nparents = [\"P_1\", \"P_2\"]\nsize \
                   = 200\nrecombination_rate = 1e-5\n";
    let config = with_selfing(&founders_config(&case, crosses), 0.95);
    let generated = generate_with(CONSTANT_MODEL, &config, &dir);
    let out = generated.scenario.parent().unwrap();
    let tracts = read_ancestry(out);
    let borders = parent_borders(&tracts, |t| t.individual != "F_F1");
    assert_eq!(borders.len(), 400);
    let (mean, dispersion, _, _) = crossover_statistics(&borders, 100_000);
    assert!((mean - 1.0).abs() < 0.2, "mean {mean}");
    assert!((dispersion - 1.0).abs() < 0.3, "dispersion {dispersion}");
}

/// **Subir `size` no cambia los tramos ni los alelos** de los descendientes
/// que ya había (segunda garantía de V3-SEM-02), aunque cambie el ancho de
/// sus nombres: de 999 (`F_001`) a 1000 (`F_0001`). Se comparan las filas de
/// `ancestry.tsv` y las columnas de la verdad de la planta F1 y de los 999.
/// Muere si el flujo de una meiosis sale del nombre del descendiente.
#[test]
fn raising_size_keeps_the_existing_descendants() {
    let dir = workdir("crosses_size");
    let config = |size: usize| {
        format!(
            "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 4000 }}]\n\
             [snvs]\nsnps = 60\nindels = 6\n[[populations]]\nid = \"P1\"\nsize = 1\nfrequencies \
             = {{ model = \"uniform\", min = 0.3, max = 0.7 }}\n[[populations]]\nid = \"P2\"\n\
             size = 1\nfrequencies = {{ model = \"uniform\", min = 0.3, max = 0.7 }}\n\
             [[crosses]]\nid = \"F\"\ndesign = \"f2\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = \
             {size}\nrecombination_rate = 1e-4\n"
        )
    };
    let small = run(&dir, "small", &config(999), 2);
    let large = run(&dir, "large", &config(1000), 2);
    let rename = |id: &str| match id.strip_prefix("F_") {
        Some(n) if n != "F1" => format!("F_{:04}", n.parse::<usize>().unwrap()),
        _ => id.to_owned(),
    };
    let small_tracts: Vec<Tract> = read_ancestry(&small)
        .into_iter()
        .map(|t| Tract {
            individual: rename(&t.individual),
            ..t
        })
        .collect();
    let large_tracts: Vec<Tract> = read_ancestry(&large)
        .into_iter()
        .filter(|t| t.individual != "F_1000")
        .collect();
    assert_eq!(small_tracts, large_tracts);
    assert!(small_tracts.iter().any(|t| t.start > 1));
    let (small_samples, small_records) = read_truth_columns(&small);
    let (large_samples, large_records) = read_truth_columns(&large);
    assert_eq!(small_records.len(), large_records.len());
    for (column, sample) in small_samples.iter().enumerate() {
        let other = large_samples
            .iter()
            .position(|s| *s == rename(sample))
            .unwrap();
        for (a, b) in small_records.iter().zip(&large_records) {
            assert_eq!(a[..9], b[..9]);
            assert_eq!(a[9 + column], b[9 + other], "{sample}");
        }
    }
}

/// **Los avisos de tamaño cuentan a los individuos de los cruces**
/// (V3-ESC-01): 4 de `[[populations]]` y una F2 de 1000, con su planta,
/// son 1005 y pasan el umbral de 1000. Muere si los avisos solo cuentan los
/// de `[[populations]]` (4, sin aviso).
#[test]
fn size_warnings_count_the_cross_individuals() {
    let dir = workdir("crosses_size_warning");
    let config = dir.join("config.toml");
    fs::write(
        &config,
        format!(
            "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 200 }}]\n\
             [[populations]]\nid = \"P\"\nsize = 4\n[[crosses]]\nid = \"F\"\ndesign = \"f2\"\n\
             parents = [\"P_1\", \"P_2\"]\nsize = 1000\nrecombination_rate = 1e-4\n"
        ),
    )
    .unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--no-reads",
    ]);
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(result.status.success(), "{stderr}");
    assert!(
        stderr.contains(
            "gps: aviso: el escenario tiene 1005 individuos, más que el umbral de 1000; se \
             simula igual"
        ),
        "{stderr}"
    );
}

/// **Un lote con claves de `[[crosses]]` como huecos de la tabla**
/// (V3-LOT-01): `size` y `recombination_rate` de un cruce salen de la
/// tabla de `gps batch`. Cada escenario tiene sus descendientes; el de tasa
/// 0, ningún borde; y uno de ellos es el de `gps run` con su semilla.
#[test]
fn crosses_keys_can_be_batch_table_slots() {
    let dir = workdir("crosses_batch");
    let template = dir.join("template.toml");
    fs::write(
        &template,
        "[reference]\nsequences = [{ id = \"chr1\", length = 5000 }]\n[snvs]\nsnps = 40\n\
         [[populations]]\nid = \"P\"\nsize = 2\nfrequencies = { model = \"uniform\", min = \
         0.3, max = 0.7 }\n[[crosses]]\nid = \"F\"\ndesign = \"f2\"\nparents = [\"P_1\", \
         \"P_2\"]\nsize = {{tamano}}\nrecombination_rate = {{tasa}}\n",
    )
    .unwrap();
    let table = dir.join("table.tsv");
    fs::write(
        &table,
        "scenario_id\ttamano\ttasa\nuno\t4\t1e-4\ndos\t6\t0.0\n",
    )
    .unwrap();
    let out = dir.join("lote");
    let result = gps(&[
        "batch",
        template.to_str().unwrap(),
        table.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
        "--no-reads",
    ]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let individuals = |id: &str| -> Vec<String> {
        let mut names: Vec<String> = read_ancestry(&out.join(id))
            .into_iter()
            .map(|t| t.individual)
            .collect();
        names.dedup();
        names
    };
    assert_eq!(individuals("uno"), ["F_F1", "F_1", "F_2", "F_3", "F_4"]);
    assert_eq!(individuals("dos").len(), 7);
    assert!(read_ancestry(&out.join("dos")).iter().all(|t| t.start == 1));
    assert!(read_ancestry(&out.join("uno")).iter().any(|t| t.start > 1));
    // El escenario `uno`, rellenado a mano y ejecutado con su semilla del
    // lote, da los mismos bytes.
    let summary = fs::read_to_string(out.join("batch.tsv")).unwrap();
    let columns: Vec<&str> = summary.lines().next().unwrap().split('\t').collect();
    let seed_column = columns.iter().position(|c| *c == "seed").unwrap();
    let seed = summary
        .lines()
        .find(|line| line.starts_with("uno\t"))
        .unwrap()
        .split('\t')
        .nth(seed_column)
        .unwrap()
        .to_owned();
    let filled = fs::read_to_string(&template)
        .unwrap()
        .replace("{{tamano}}", "4")
        .replace("{{tasa}}", "1e-4");
    let config = dir.join("uno.toml");
    fs::write(&config, filled).unwrap();
    let alone = dir.join("alone");
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        alone.to_str().unwrap(),
        "--seed",
        &seed,
        "--no-reads",
        "--threads",
        "1",
    ]);
    assert!(result.status.success());
    assert_eq!(tree(&alone), tree(&out.join("uno")));
}

/// **Añadir una secuencia no cambia los entrecruzamientos de las demás**
/// (tercera garantía de V3-SEM-02), sin variantes: con `chr0` delante de
/// `chr1`, las filas de `chr1` de `ancestry.tsv` son las mismas. Muere si el
/// flujo de un gameto lleva el índice de la secuencia en vez de su nombre.
/// Si no lleva la secuencia, esta prueba no puede caerse (el flujo de `chr1`
/// es el mismo con `chr0` o sin ella): lo caza la independencia entre
/// secuencias (V3-VAL-12), porque todas las de la misma longitud sortean
/// igual.
#[test]
fn adding_a_sequence_keeps_the_crossovers_of_the_others() {
    let dir = workdir("crosses_sequence");
    let config = |sequences: &str| {
        format!(
            "seed = \"{SEED}\"\n[reference]\nsequences = [{sequences}]\n[[populations]]\n\
             id = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n[[crosses]]\nid = \
             \"F\"\ndesign = \"f2\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = 20\n\
             recombination_rate = 1e-4\n"
        )
    };
    let one = run(&dir, "one", &config("{ id = \"chr1\", length = 20000 }"), 2);
    let two = run(
        &dir,
        "two",
        &config("{ id = \"chr0\", length = 15000 }, { id = \"chr1\", length = 20000 }"),
        2,
    );
    let of_chr1 = |out: &Path| -> Vec<Tract> {
        read_ancestry(out)
            .into_iter()
            .filter(|t| t.sequence == "chr1")
            .collect()
    };
    let expected = of_chr1(&one);
    assert!(expected.iter().filter(|t| t.start > 1).count() > 20);
    assert_eq!(of_chr1(&two), expected);
}

/// **Añadir un cruce no cambia los otros** (cuarta garantía de V3-SEM-02):
/// con el cruce `W` delante de `F`, las filas de `F` en `ancestry.tsv`, sus
/// columnas de la verdad y las de los parentales son las mismas. Muere si
/// el flujo de un gameto lleva el número de orden del cruce. `W` es otra F2
/// de los mismos parentales: sus tramos no son los de `F`, y por eso muere
/// también si el flujo no lleva el cruce (las dos sortearían lo mismo).
#[test]
fn adding_a_cross_keeps_the_others() {
    let dir = workdir("crosses_another");
    let head = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 20000 }}]\n\
         [snvs]\nsnps = 80\n[[populations]]\nid = \"P1\"\nsize = 2\nfrequencies = {{ model = \
         \"uniform\", min = 0.3, max = 0.7 }}\n[[populations]]\nid = \"P2\"\nsize = 1\n\
         frequencies = {{ model = \"uniform\", min = 0.3, max = 0.7 }}\n"
    );
    let f = "[[crosses]]\nid = \"F\"\ndesign = \"f2\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = \
             10\nrecombination_rate = 1e-4\n";
    let w = "[[crosses]]\nid = \"W\"\ndesign = \"f2\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = \
             10\nrecombination_rate = 1e-4\n";
    let alone = run(&dir, "alone", &format!("{head}{f}"), 2);
    let both = run(&dir, "both", &format!("{head}{w}{f}"), 2);
    let of_f = |out: &Path| -> Vec<Tract> {
        read_ancestry(out)
            .into_iter()
            .filter(|t| t.individual.starts_with("F_"))
            .collect()
    };
    let expected = of_f(&alone);
    assert!(expected.iter().any(|t| t.start > 1));
    assert_eq!(of_f(&both), expected);
    let (alone_samples, alone_records) = read_truth_columns(&alone);
    let (both_samples, both_records) = read_truth_columns(&both);
    assert_eq!(alone_records.len(), both_records.len());
    for (column, sample) in alone_samples.iter().enumerate() {
        let other = both_samples.iter().position(|s| s == sample).unwrap();
        for (a, b) in alone_records.iter().zip(&both_records) {
            assert_eq!(a[9 + column], b[9 + other], "{sample}");
        }
    }
    // Los individuos de `W` van delante de los de `F` (V3-NOM-03).
    let w1 = both_samples.iter().position(|s| s == "W_F1").unwrap();
    let f1 = both_samples.iter().position(|s| s == "F_F1").unwrap();
    assert!(w1 < f1 && both_samples[..w1].iter().all(|s| s.starts_with('P')));
    // Mismo diseño y mismos parentales, otro cruce: otros tramos.
    let of_w: Vec<Tract> = read_ancestry(&both)
        .into_iter()
        .filter(|t| t.individual.starts_with("W_"))
        .map(|t| Tract {
            individual: t.individual.replacen("W_", "F_", 1),
            ..t
        })
        .collect();
    assert!(!of_w.is_empty());
    assert_ne!(of_w, expected);
}

/// **Una familia de autofecundación** (quinta garantía de V3-SEM-02): con
/// el mismo parental heterocigoto dos veces, los dos gametos de cada
/// descendiente difieren, en sus tramos y en sus alelos. Con seis
/// secuencias de 10 kb a un Morgan, dos gametos salen iguales por azar con
/// probabilidad de unos 10⁻⁷ por descendiente. Muere si el flujo de un
/// gameto sale del nombre del parental en vez de su posición.
#[test]
fn the_two_gametes_of_a_selfed_descendant_differ() {
    let dir = workdir("crosses_selfing_family");
    let sequences: Vec<String> = (0..6)
        .map(|i| format!("{{ id = \"c{i}\", length = 10000 }}"))
        .collect();
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{}]\n[snvs]\nsnps = 600\n[[populations]]\n\
         id = \"P\"\nsize = 1\nfrequencies = {{ model = \"uniform\", min = 0.4, max = 0.6 }}\n\
         [[crosses]]\nid = \"S\"\ndesign = \"f1\"\nparents = [\"P_1\", \"P_1\"]\nsize = 20\n\
         recombination_rate = 1e-4\n",
        sequences.join(", ")
    );
    let out = run(&dir, "out", &config, 2);
    let tracts = read_ancestry(&out);
    check_tracts(
        &tracts,
        &(0..6)
            .map(|i| (["c0", "c1", "c2", "c3", "c4", "c5"][i], 10_000))
            .collect::<Vec<_>>(),
        &(1..=20).map(|n| format!("S_{n:02}")).collect::<Vec<_>>(),
        |_| ["P_1".into(), "P_1".into()],
    );
    let (samples, records) = read_truth_columns(&out);
    for n in 1..=20 {
        let id = format!("S_{n:02}");
        let copy = |c: usize| -> Vec<(String, usize, usize, usize)> {
            tracts
                .iter()
                .filter(|t| t.individual == id && t.copy == c)
                .map(|t| (t.sequence.clone(), t.start, t.end, t.parent_copy))
                .collect()
        };
        assert_ne!(copy(1), copy(2), "{id}");
        let column = samples.iter().position(|s| *s == id).unwrap();
        assert!(
            records.iter().any(|r| {
                let a = alleles(&r[9 + column]);
                a[0] != a[1]
            }),
            "{id}"
        );
    }
}

/// **Mismos bytes con cualquier número de hilos** (sexta garantía de
/// V3-SEM-02): el fixture saturado con lecturas y haplotipos, con 1 y con 3
/// hilos.
#[test]
fn crosses_give_the_same_bytes_with_any_number_of_threads() {
    let dir = workdir("crosses_threads");
    let head = saturated(&dir);
    let config = format!(
        "{head}{SATURATED_CROSSES}[reads]\ncoverage = 0.5\n[output]\nhaplotypes = true\nchain = \
         true\n"
    );
    let one = run(&dir, "one", &config, 1);
    let three = run(&dir, "three", &config, 3);
    let (a, b) = (tree(&one), tree(&three));
    assert!(a.contains_key(Path::new("ancestry.tsv")));
    assert!(a.contains_key(Path::new("reads/Y_8_R1.fastq.gz")));
    assert!(a.contains_key(Path::new("haplotypes/Y_F1.chain")));
    assert_eq!(a, b);
}

/// **Los individuos de los cruces en `scenario.json`** (V3-VER-04 y
/// V3-NOM-03): detrás de los de `[[populations]]`, con el `id` del cruce
/// como población; la planta F1 antes de los numerados; los parámetros de
/// cada cruce en `parameters.crosses`; los recuentos de la planta F1 aparte
/// de los de la generación; la heterocigosis de cada parental, la que
/// cuenta la prueba en la verdad. Los de los cruces no llevan F, privadas ni
/// tramos de homocigosis (V3-HER-07), aunque los parentales sí.
#[test]
fn scenario_json_lists_the_cross_individuals() {
    let dir = workdir("crosses_scenario_json");
    let config = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 5000 }}]\n\
         [snvs]\nsnps = 30\n[[populations]]\nid = \"P1\"\nsize = 2\nindividual_inbreeding = {{ \
         model = \"uniform\", min = 0.0, max = 0.5 }}\nfrequencies = {{ model = \"uniform\", min \
         = 0.3, max = 0.7 }}\n[private]\nsnp_mean = 2.0\n[roh]\nmean = 1.0\nmin_length = 100\n\
         max_length = 500\n[[crosses]]\nid = \"F\"\ndesign = \"f2\"\nparents = [\"P1_1\", \
         \"P1_2\"]\nsize = 3\nrecombination_rate = 1e-4\n[[crosses]]\nid = \"G\"\ndesign = \
         \"f1\"\nparents = [\"P1_2\", \"P1_1\"]\nsize = 2\nrecombination_rate = 0.0\n"
    );
    let out = run(&dir, "out", &config, 2);
    let document = scenario_json(&out);
    let individuals: Vec<(String, String)> = document["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| {
            (
                i["id"].as_str().unwrap().to_owned(),
                i["population"].as_str().unwrap().to_owned(),
            )
        })
        .collect();
    let expected: Vec<(String, String)> = [
        ("P1_1", "P1"),
        ("P1_2", "P1"),
        ("F_F1", "F"),
        ("F_1", "F"),
        ("F_2", "F"),
        ("F_3", "F"),
        ("G_1", "G"),
        ("G_2", "G"),
    ]
    .iter()
    .map(|(a, b)| ((*a).to_owned(), (*b).to_owned()))
    .collect();
    assert_eq!(individuals, expected);
    for (index, entry) in document["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
    {
        for key in ["inbreeding", "private", "roh"] {
            assert_eq!(entry.get(key).is_some(), index < 2, "{key} {entry}");
        }
    }
    assert_eq!(
        document["parameters"]["crosses"],
        serde_json::json!([
            {"id": "F", "design": "f2", "parents": ["P1_1", "P1_2"], "size": 3, "recombination_rate": 1e-4, "inbred_parents": false},
            {"id": "G", "design": "f1", "parents": ["P1_2", "P1_1"], "size": 2, "recombination_rate": 0.0, "inbred_parents": false},
        ])
    );
    let crosses = &document["crosses"];
    assert!(crosses[0]["crossovers"]["f1_plant"]["drawn"].is_u64());
    assert_eq!(crosses[0]["crossovers"]["generations"][0]["generation"], 2);
    assert!(crosses[1]["crossovers"]["f1_plant"].is_null());
    assert!(crosses[0]["crossovers"]["purification"].is_null());
    assert_eq!(crosses[1]["crossovers"]["generations"][0]["generation"], 1);
    // Con tasa 0 no hay entrecruzamientos ni bordes.
    assert_eq!(crosses[1]["crossovers"]["generations"][0]["drawn"], 0);
    assert!(
        read_ancestry(&out)
            .iter()
            .filter(|t| t.individual.starts_with("G_"))
            .all(|t| t.start == 1 && t.end == 5000)
    );
    // La heterocigosis de cada parental (V3-VER-04): los registros en que
    // sus dos copias llevan alelos distintos, contados aquí en la verdad. Con
    // frecuencias intermedias y endogamia, ni ninguno ni todos.
    let (samples, records) = read_truth_columns(&out);
    let column = |id: &str| samples.iter().position(|s| s == id).unwrap();
    for cross in crosses.as_array().unwrap() {
        for entry in cross["parents_heterozygosity"].as_array().unwrap() {
            let id = entry["individual"].as_str().unwrap();
            let heterozygous = records
                .iter()
                .filter(|r| {
                    let a = alleles(&r[9 + column(id)]);
                    a[0] != a[1]
                })
                .count() as u64;
            assert!(
                0 < heterozygous && heterozygous < records.len() as u64,
                "{id}"
            );
            assert_eq!(entry["snps_and_indels"]["records"], heterozygous);
            assert_eq!(
                entry["snps_and_indels"]["fraction"].as_f64().unwrap(),
                heterozygous as f64 / records.len() as f64
            );
            assert_eq!(entry["microsatellites"]["records"], 0);
            assert_eq!(entry["structural"]["records"], 0);
        }
    }
    let parents: Vec<&str> = crosses[0]["parents_heterozygosity"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["individual"].as_str().unwrap())
        .collect();
    assert_eq!(parents, ["P1_1", "P1_2"]);
}

/// Ejecuta `gps run` y exige que falle sin dejar salida; devuelve el error.
fn run_fails(dir: &Path, config: &str) -> String {
    let path = dir.join("config.toml");
    fs::write(&path, config).unwrap();
    let out = dir.join("out");
    let result = gps(&[
        "run",
        path.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
    assert!(!out.exists());
    String::from_utf8(result.stderr).unwrap()
}

/// **Las listas por individuo no pueden nombrar a un individuo de un
/// cruce** (V3-NOM-04): `[roh] list`, `[structural] list`, `[snvs] changes` y
/// `[snvs] genotypes` (en este, una excepción: las demás muestras de más se
/// ignoran). Cada error nombra el cruce y no deja salida.
#[test]
fn per_individual_lists_cannot_name_a_cross_individual() {
    let dir = workdir("crosses_lists");
    let head = format!(
        "seed = \"{SEED}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 2000 }}]\n"
    );
    let populations = "[[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\n\
                       size = 1\n";
    let cross = "[[crosses]]\nid = \"X\"\ndesign = \"f1\"\nparents = [\"P1_1\", \"P2_1\"]\n\
                 size = 3\nrecombination_rate = 1e-4\n";
    fs::write(
        dir.join("tramos.tsv"),
        "individual\tsequence\tstart\tend\nP1_1\tchr1\t1\t100\nX_2\tchr1\t1\t100\n",
    )
    .unwrap();
    let error = run_fails(
        &dir,
        &format!("{head}{populations}{cross}[roh]\nlist = \"tramos.tsv\"\n"),
    );
    assert!(
        error.contains("«X_2» es un individuo del cruce «X», y [roh] list no puede nombrarlo"),
        "{error}"
    );
    // La referencia simulada se conoce al ejecutar: los cambios necesitan la
    // base de la referencia; se usa una suministrada.
    write_reference(&dir.join("ref.fa"), &[("chr1".into(), b"ACGT".repeat(500))]);
    let supplied_head = format!("seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n");
    fs::write(
        dir.join("cambios.tsv"),
        "individual\tcopy\tcontig\tposition\tref\talt\nX_1\t1\tchr1\t2\tC\tT\n",
    )
    .unwrap();
    let error = run_fails(
        &dir,
        &format!("{supplied_head}[snvs]\nchanges = \"cambios.tsv\"\n{populations}{cross}"),
    );
    assert!(
        error.contains("«X_1» es un individuo del cruce «X», y [snvs] changes no puede nombrarlo"),
        "{error}"
    );
    // Cuerpo de `C` a `C` tras una `A`: normalizada; en un parental vale.
    for (individual, valid) in [("P1_1", true), ("X_1", false), ("X_3", false)] {
        fs::write(
            dir.join("sv.tsv"),
            format!(
                "{}\n{individual}\t1\tchr1\t101\tDEL\t61\t.\t.\t.\t.\n",
                genome_population_simulator::structural::LIST_HEADER
            ),
        )
        .unwrap();
        let config =
            format!("{supplied_head}{populations}{cross}[structural]\nlist = \"sv.tsv\"\n");
        if valid {
            let path = dir.join("structural.toml");
            fs::write(&path, config).unwrap();
            run_ok(&path, &dir.join("structural"), 1);
            continue;
        }
        let error = run_fails(&dir, &config);
        let expected = format!(
            "«{individual}» es un individuo del cruce «X», y [structural] list no puede nombrarlo"
        );
        assert!(error.contains(&expected), "{error}");
    }
    write_genotypes(
        &dir.join("fases.vcf"),
        &[("chr1".into(), 2000)],
        &["P1_1", "P2_1", "otra", "X_3"],
        &[(
            "chr1".into(),
            2,
            "C".into(),
            "T".into(),
            vec!["0|1".into(), "0|0".into(), "1|1".into(), "1|0".into()],
        )],
    );
    let error = run_fails(
        &dir,
        &format!("{supplied_head}[snvs]\ngenotypes = \"fases.vcf\"\n{populations}{cross}"),
    );
    assert!(
        error.contains("la muestra «X_3» es un individuo del cruce «X», y [snvs] genotypes no"),
        "{error}"
    );
    // Sin el cruce, la muestra de más se ignora, como siempre.
    let path = dir.join("plain.toml");
    fs::write(
        &path,
        format!("{supplied_head}[snvs]\ngenotypes = \"fases.vcf\"\n{populations}"),
    )
    .unwrap();
    run_ok(&path, &dir.join("plain"), 1);
}
