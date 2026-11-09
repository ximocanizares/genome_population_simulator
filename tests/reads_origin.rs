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
