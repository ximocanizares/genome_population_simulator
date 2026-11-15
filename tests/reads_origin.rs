//! Las lecturas salen del haplotipo y su nombre dice su origen verdadero.

mod common;

use std::fs;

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

/// Sin errores, cada lectura es el trozo del haplotipo que dice su nombre
/// (individuo, copia, secuencia, inicio y hebra). Y, caso límite 39, hay
/// lecturas que cruzan la junta de una deleción y lecturas que leen las
/// bases insertadas: con frecuencia 1 todas las copias llevan una deleción
/// de 30 pb y una inserción de 12 pb, y la prueba exige ver las dos en las
/// lecturas, que la referencia no contiene.
#[test]
fn reads_are_exact_haplotype_slices_and_cross_deletions_and_insertions() {
    let dir = workdir("reads_origin");
    let mut state = 99_u64;
    let mut bases = String::new();
    for _ in 0..6000 {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        bases.push(['A', 'C', 'G', 'T'][(state >> 62) as usize]);
    }
    // Deleción de 30 pb anclada en la 2000 e inserción de 12 en la 4000,
    // normalizadas a mano: ancla distinta de la última base borrada, y última
    // insertada distinta del ancla.
    let b = bases.as_bytes();
    let mut anchor = 2000;
    while b[anchor - 1] == b[anchor + 29] {
        anchor += 1;
    }
    let deletion_ref = &bases[anchor - 1..anchor + 30];
    let insertion_anchor = 4000;
    let anchor_base = b[insertion_anchor - 1] as char;
    let last = if anchor_base == 'T' { 'G' } else { 'T' };
    let inserted = format!("GATTACAGATT{last}");
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{bases}\n>tiny\nACGTACGT\n"),
    )
    .unwrap();
    fs::write(
        dir.join("sites.tsv"),
        format!(
            "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
             chr1\t{anchor}\t{deletion_ref}\t{}\tP\t1\n\
             chr1\t{insertion_anchor}\t{anchor_base}\t{anchor_base}{inserted}\tP\t1\n",
            &deletion_ref[..1]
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
            [snvs]
            tsv = "sites.tsv"
            [[populations]]
            id = "P"
            size = 2
            [reads]
            coverage = 20
            errors = false
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let junction = format!(
        "{}{}",
        &bases[anchor - 11..anchor],
        &bases[anchor + 30..anchor + 40]
    );
    let insertion = format!(
        "{anchor_base}{inserted}{}",
        &bases[insertion_anchor..insertion_anchor + 3]
    );
    assert!(!bases.contains(&junction) && !bases.contains(&insertion));
    let (mut crossing, mut inserting) = (0, 0);
    for individual in ["P_1", "P_2"] {
        let haplotypes = fasta_records(
            &fs::read_to_string(out.join("haplotypes").join(format!("{individual}.fa"))).unwrap(),
        );
        for mate in ["R1", "R2"] {
            let text = read_gz(
                &out.join("reads")
                    .join(format!("{individual}_{mate}.fastq.gz")),
            );
            let lines: Vec<&str> = text.lines().collect();
            assert!(lines.len() > 1000);
            for record in lines.chunks(4) {
                let fields: Vec<&str> = record[0].trim_start_matches('@').split(':').collect();
                assert_eq!(fields.len(), 8, "{}", record[0]);
                assert_eq!(fields[0], individual);
                let (start, strand) = if mate == "R1" {
                    (fields[3], fields[4])
                } else {
                    (fields[5], fields[6])
                };
                let start: usize = start.parse().unwrap();
                let haplotype =
                    haplotypes[&format!("{individual}#{}#{}", fields[1], fields[2])].concat();
                let slice = &haplotype[start - 1..start - 1 + 150];
                let read = record[1];
                let forward = if strand == "+" {
                    read.to_owned()
                } else {
                    reverse_complement(read)
                };
                assert_eq!(forward, slice, "{}", record[0]);
                assert_eq!(fields[2], "chr1", "tiny is shorter than any insert");
                crossing += usize::from(forward.contains(&junction));
                inserting += usize::from(forward.contains(&insertion));
            }
        }
    }
    assert!(crossing > 10 && inserting > 10, "{crossing} {inserting}");
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert_eq!(
        scenario["counts"]["zero_coverage_sequences"],
        serde_json::json!(["tiny"])
    );
    assert_eq!(scenario["counts"]["sequencing_errors"], 0);
}

/// **Caso límite 40, por lo realizado.** `zero_coverage_sequences` lista las
/// secuencias de las que no salió ninguna pareja, y no las que miden menos
/// que el inserto mínimo en la referencia: las lecturas se sortean sobre
/// cada haplotipo, y los *indels* lo alargan o lo acortan. Dos escenarios,
/// los del revisor de cierre, con una secuencia `corta` a pocas bases del
/// inserto mínimo (250): con 249 pb e inserciones, alguna copia lo alcanza y
/// da lecturas; con 251 pb y deleciones, ninguna copia llega y no da
/// ninguna. La prueba exige las dos condiciones de partida (que la
/// referencia y las copias queden a lados distintos del mínimo, y que haya o
/// no lecturas de `corta`), así que muere si la lista vuelve a decidirse
/// con la longitud de la referencia: en el primero diría `["corta"]` y en el
/// segundo `[]`.
#[test]
fn zero_coverage_follows_the_pairs_that_came_out_and_not_the_reference_length() {
    let dir = workdir("zero_coverage_realized");
    for (case, length, insertions, seed, expect_reads) in [
        ("grows", 249, "1.0", "b003", true),
        ("shrinks", 251, "0.0", "b004", false),
    ] {
        let config = dir.join(format!("{case}.toml"));
        fs::write(
            &config,
            format!(
                r#"
                seed = "5eed00000000000000000000000000000000000000000000000000000000{seed}"
                ploidy = 2
                [reference]
                sequences = [{{ id = "chr1", length = 20000 }}, {{ id = "corta", length = {length} }}]
                [snvs]
                indels = 600
                insertion_fraction = {insertions}
                [[populations]]
                id = "P1"
                size = 4
                frequencies = {{ model = "uniform", min = 0.3, max = 0.9 }}
                [reads]
                coverage = 200
                errors = false
                insert_mean = 250.0
                [output]
                haplotypes = true
                "#
            ),
        )
        .unwrap();
        let out = dir.join(case);
        run_ok(&config, &out, 4);
        let reference = fasta_records(&fs::read_to_string(out.join("reference.fa")).unwrap());
        assert_eq!(reference["corta"].concat().len(), length, "{case}");
        let mut copy_lengths = Vec::new();
        let mut named = std::collections::BTreeSet::new();
        for individual in ["P1_1", "P1_2", "P1_3", "P1_4"] {
            let haplotypes = fasta_records(
                &fs::read_to_string(out.join("haplotypes").join(format!("{individual}.fa")))
                    .unwrap(),
            );
            for copy in 1..=2 {
                copy_lengths.push(
                    haplotypes[&format!("{individual}#{copy}#corta")]
                        .concat()
                        .len(),
                );
            }
            let text = read_gz(&out.join("reads").join(format!("{individual}_R1.fastq.gz")));
            for header in text.lines().step_by(4) {
                named.insert(header.split(':').nth(2).unwrap().to_owned());
            }
        }
        let reached = copy_lengths.iter().any(|l| *l >= 250);
        assert_eq!(
            reached, expect_reads,
            "{case}: copies of corta {copy_lengths:?}"
        );
        assert_eq!(named.contains("corta"), expect_reads, "{case}");
        assert!(named.contains("chr1"), "{case}");
        let expected: Vec<&str> = ["chr1", "corta"]
            .into_iter()
            .filter(|id| !named.contains(*id))
            .collect();
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        assert_eq!(
            scenario["counts"]["zero_coverage_sequences"],
            serde_json::json!(expected),
            "{case}"
        );
        // El número de parejas sale de la longitud de la referencia de las
        // secuencias que alcanzan el inserto mínimo (F1-LEC-01): `corta`
        // cuenta con 251 pb y no con 249, sea cual sea lo realizado.
        // Añadido tras la revisión de la versión 0.5.0 (hallazgo B-7): muere
        // si se suman todas las secuencias (13 499 parejas en vez de 13 333
        // con 249).
        let counted = 20_000 + if length >= 250 { length } else { 0 };
        let pairs = (200.0 * counted as f64 / 300.0).round() as u64;
        for individual in scenario["individuals"].as_array().unwrap() {
            assert_eq!(individual["read_pairs"], pairs, "{case}");
        }
    }
}

/// **Caso límite 132: el segundo trozo de una quimera cuenta para la
/// cobertura** (decisión del responsable del 15/11/2026, opción (a) del
/// hallazgo B-1 de la revisión de la versión 0.5.0). El escenario del
/// revisor: secuencias de 250, 249 y 251 pb, cobertura 200 y quimeras a
/// tasa 1. De `b` (249 pb) no sale ninguna pareja como primer trozo, pero
/// sí segundos trozos, que son el final de la molécula y salen en una
/// lectura; hasta la corrección, `zero_coverage_sequences` decía `["b"]`.
/// Ahora lista exactamente las secuencias que no aparecen en ningún campo
/// de secuencia de ningún nombre. **Fixture saturado:** se exige que alguna
/// secuencia salga solo como segundo trozo (medido: `b`, en 276 parejas
/// entre los dos individuos). Muere si el segundo trozo deja de contar.
#[test]
fn a_sequence_read_only_as_a_second_chimeric_piece_has_coverage() {
    let dir = workdir("zero_coverage_second_piece");
    let config = dir.join("config.toml");
    fs::write(
        &config,
        r#"
seed = "5eed00000000000000000000000000000000000000000000000000000000ed9e"
[reference]
sequences = [{ id = "a", length = 250 }, { id = "b", length = 249 }, { id = "c", length = 251 }]
[snvs]
snps = 3
indels = 4
[[populations]]
id = "P"
size = 2
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[reads]
coverage = 200
[reads.chimeras]
rate = 1.0
"#,
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&config, &out, 2);
    let mut first = std::collections::BTreeSet::new();
    let mut second = std::collections::BTreeMap::<String, usize>::new();
    for individual in ["P_1", "P_2"] {
        let text = read_gz(&out.join("reads").join(format!("{individual}_R1.fastq.gz")));
        for header in text.lines().step_by(4) {
            let fields: Vec<&str> = header.split(':').collect();
            first.insert(fields[2].to_owned());
            if let Some(piece) = fields[8].split(',').nth(1) {
                *second.entry(piece.to_owned()).or_default() += 1;
            }
        }
    }
    let only_second: Vec<&String> = second.keys().filter(|id| !first.contains(*id)).collect();
    assert!(
        !only_second.is_empty(),
        "fixture not saturated: first pieces {first:?}, second pieces {second:?}"
    );
    let expected: Vec<&str> = ["a", "b", "c"]
        .into_iter()
        .filter(|id| !first.contains(*id) && !second.contains_key(*id))
        .collect();
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert_eq!(
        scenario["counts"]["zero_coverage_sequences"],
        serde_json::json!(expected),
        "only as second pieces: {only_second:?} {second:?}"
    );
}
