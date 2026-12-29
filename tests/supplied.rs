//! Variantes suministradas por el usuario (entrega 4, F1-SNV-06 a
//! F1-SNV-09), de punta a punta con `gps run`: la ida y vuelta de la verdad
//! como genotipos faseados, la mezcla con lo generado, las coordenadas de
//! los cambios por copia, la reproducibilidad y los errores.

mod common;

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use common::{SEED, fasta_records, gps, read_gz, run_ok, tree, vcf_records, workdir};

/// Bases A/C/G/T pseudoaleatorias y deterministas.
fn random_bases(length: usize, mut state: u64) -> Vec<u8> {
    (0..length)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect()
}

fn write_fasta(path: &Path, sequences: &[(&str, &[u8])]) {
    let mut text = String::new();
    for (id, bases) in sequences {
        writeln!(text, ">{id}").unwrap();
        for line in bases.chunks(60) {
            writeln!(text, "{}", String::from_utf8_lossy(line)).unwrap();
        }
    }
    fs::write(path, text).unwrap();
}

/// La ida y vuelta de un escenario: el primero genera (SNP, *indels* densos
/// con loci compuestos y registros fundidos, microsatélites plantados que
/// deslizan, dos poblaciones, una con endogamia); el segundo lee su
/// `reference.fa` y su `truth.vcf.gz` como genotipos faseados (forma 2), con
/// los mismos individuos, y `microsatellites` (si no es `None`) como su
/// sección de microsatélites.
fn round_trip(dir: &Path, ploidy: u8, microsatellites: Option<&str>) {
    let inbreeding = if ploidy == 2 { "inbreeding = 0.3" } else { "" };
    let populations = format!(
        r#"
        [[populations]]
        id = "P1"
        size = 6
        {{frequencies}}
        [[populations]]
        id = "P2"
        size = 5
        {inbreeding}
        {{frequencies}}
        [output]
        haplotypes = true
        "#
    );
    fs::write(
        dir.join("first.toml"),
        format!(
            r#"
            seed = "{SEED}"
            ploidy = {ploidy}
            [reference]
            sequences = [{{ id = "chr1", length = 20000 }}, {{ id = "chr2", length = 3000 }}]
            [snvs]
            snps = 500
            indels = 300
            [microsatellites]
            mean_steps = 2.0
            [[microsatellites.planted]]
            motif = "A"
            per_mb = 2000
            mean_extra_copies = 3.0
            [[microsatellites.planted]]
            motif = "AG"
            per_mb = 1500
            mean_extra_copies = 4.0
            {}
            "#,
            populations.replace(
                "{frequencies}",
                r#"frequencies = { model = "uniform", min = 0.05, max = 0.6 }"#
            )
        ),
    )
    .unwrap();
    let first = dir.join("first");
    run_ok(&dir.join("first.toml"), &first, 4);
    fs::write(
        dir.join("second.toml"),
        format!(
            r#"
            seed = "{SEED}"
            ploidy = {ploidy}
            [reference]
            fasta = "first/reference.fa"
            [snvs]
            genotypes = "first/truth.vcf.gz"
            {}
            {}
            "#,
            microsatellites.unwrap_or(""),
            populations.replace("{frequencies}", "")
        ),
    )
    .unwrap();
    let second = dir.join("second");
    run_ok(&dir.join("second.toml"), &second, 3);
}

/// **Criterio de aceptación de la entrega 4, la ida y vuelta**: la verdad
/// que escribió el propio programa, leída como genotipos faseados (forma
/// 2), da los mismos haplotipos, byte a byte en el FASTA de cada individuo.
/// Con la sección de microsatélites y media de pasos 0, los tractos que
/// llevan alelos suministrados los toman de las copias y siguen saliendo
/// como registros de microsatélite; sin ella, cada registro se lee como un
/// cambio cualquiera. Diploides (con endogamia) y triploides. La verdad de
/// partida lleva registros fundidos, multialélicos y de microsatélite
/// (comprobado: el escenario no es degenerado).
///
/// La verdad releída **no** sale idéntica, y no tiene por qué: un registro
/// que funde un sitio con un microsatélite se lee como un locus en el que el
/// alelo de alguna copia cambia también la base de anclaje, que no cabe en
/// el tracto, y sale como registro corriente; y un tracto que el primer
/// escenario retiró porque sus SNV absorbidos sumaban más de 1 se queda en
/// el segundo con los alelos de las copias.
#[test]
fn a_truth_read_back_as_phased_genotypes_gives_the_same_haplotypes() {
    for ploidy in [2_u8, 3] {
        for (name, section) in [
            ("with", Some("[microsatellites]\nmean_steps = 0.0")),
            ("without", None),
        ] {
            let dir = workdir(&format!("supplied_round_trip_{ploidy}_{name}"));
            round_trip(&dir, ploidy, section);
            let first = tree(&dir.join("first").join("haplotypes"));
            let second = tree(&dir.join("second").join("haplotypes"));
            assert_eq!(first.len(), 11);
            assert_eq!(
                first.keys().collect::<Vec<_>>(),
                second.keys().collect::<Vec<_>>()
            );
            for (path, bytes) in &first {
                assert!(
                    bytes == &second[path],
                    "ploidy {ploidy}, {name}: {} differs",
                    path.display()
                );
            }
            let scenario: serde_json::Value = serde_json::from_str(
                &fs::read_to_string(dir.join("first").join("scenario.json")).unwrap(),
            )
            .unwrap();
            let counts = &scenario["counts"];
            assert!(
                counts["vcf_fused_records"].as_u64().unwrap() > 5,
                "{counts}"
            );
            assert!(counts["vcf_multiallelic_records"].as_u64().unwrap() > 20);
            assert!(counts["microsatellites"]["vcf_records"].as_u64().unwrap() > 10);
            let first_truth = read_gz(&dir.join("first").join("truth.vcf.gz"));
            let second_truth = read_gz(&dir.join("second").join("truth.vcf.gz"));
            assert!(first_truth.contains("RUS="));
            let repeats = |truth: &str| truth.matches("RUS=").count();
            if section.is_some() {
                assert!(
                    repeats(&second_truth) * 2 > repeats(&first_truth),
                    "ploidy {ploidy}"
                );
            } else {
                assert_eq!(repeats(&second_truth), 0);
            }
        }
    }
}

/// Bases con un `(CA)×10` en 151..170 (base 1), con una `G` delante y una
/// `T` detrás.
fn bases_with_a_tract() -> Vec<u8> {
    let mut bases = random_bases(400, 77);
    bases[149] = b'G';
    bases[150..170].copy_from_slice(&b"CA".repeat(10));
    bases[170] = b'T';
    bases
}

/// **Caso límite 12**: las coordenadas de un cambio escrito a mano después
/// de una inserción de la misma copia son las de la referencia, y con ellas
/// se juzga si toca un microsatélite. A#1 lleva una inserción de 40 pb en la
/// 100 y el SNP `155 C>T`, dentro del `(CA)×10` de 151..170: el SNP se
/// absorbe en el microsatélite (su registro, con ancla en la 150, lleva el
/// alelo) y en el haplotipo cae 40 bases más allá. A#2 lleva la misma
/// inserción y el SNP `120`, fuera del tracto. Muere si las posiciones
/// posteriores a una inserción se leen en coordenadas vigentes (el SNP
/// caería en la 115: otra base, u otro alelo de referencia, y se rechaza).
#[test]
fn changes_after_an_insertion_use_reference_coordinates() {
    let dir = workdir("supplied_case_12");
    let bases = bases_with_a_tract();
    write_fasta(&dir.join("ref.fa"), &[("chr1", &bases)]);
    let anchor = bases[99];
    let inserted: Vec<u8> = random_bases(39, 5)
        .into_iter()
        .chain(std::iter::once(if anchor == b'A' { b'C' } else { b'A' }))
        .collect();
    let insertion = |copy: usize| {
        format!(
            "A\t{copy}\tchr1\t100\t{}\t{}{}\n",
            char::from(anchor),
            char::from(anchor),
            String::from_utf8_lossy(&inserted)
        )
    };
    let snp_120_alt = if bases[119] == b'G' { b'C' } else { b'G' };
    let mut changes = String::from("individual\tcopy\tcontig\tposition\tref\talt\n");
    changes.push_str(&insertion(1));
    changes.push_str("A\t1\tchr1\t155\tC\tT\n");
    changes.push_str(&insertion(2));
    writeln!(
        changes,
        "A\t2\tchr1\t120\t{}\t{}",
        char::from(bases[119]),
        char::from(snp_120_alt)
    )
    .unwrap();
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            changes = "changes.tsv"
            [[populations]]
            id = "P"
            individual_ids = ["A", "B"]
            [microsatellites]
            mean_steps = 0.0
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let haplotypes = fasta_records(&fs::read_to_string(out.join("haplotypes/A.fa")).unwrap());
    let mut expected_first = bases[..100].to_vec();
    expected_first.extend_from_slice(&inserted);
    expected_first.extend_from_slice(&bases[100..]);
    let mut expected_second = expected_first.clone();
    assert_eq!(expected_first[154 + 40], b'C');
    expected_first[154 + 40] = b'T';
    expected_second[119 + 40] = snp_120_alt;
    assert_eq!(haplotypes["A#1#chr1"].concat().as_bytes(), expected_first);
    assert_eq!(haplotypes["A#2#chr1"].concat().as_bytes(), expected_second);
    let truth = read_gz(&out.join("truth.vcf.gz"));
    let records = vcf_records(&truth);
    let repeat: Vec<&String> = records.iter().filter(|r| r.contains("RUS=CA")).collect();
    assert_eq!(repeat.len(), 1, "{truth}");
    let fields: Vec<&str> = repeat[0].split('\t').collect();
    let mut tract = b"CA".repeat(10);
    tract[4] = b'T';
    assert_eq!(fields[1], "150");
    assert_eq!(fields[4].as_bytes()[1..], tract);
    assert_eq!(fields[9], "1|0");
}

/// La referencia de las pruebas de mezcla: 3000 bases y el `(CA)×10`.
fn mixing_fixture(dir: &Path) -> Vec<u8> {
    let mut bases = random_bases(3000, 4242);
    bases[1149] = b'G';
    bases[1150..1170].copy_from_slice(&b"CA".repeat(10));
    bases[1170] = b'T';
    write_fasta(&dir.join("ref.fa"), &[("chr1", &bases)]);
    bases
}

/// Otra base que la de la referencia.
fn other(base: u8) -> char {
    char::from(if base == b'A' { b'G' } else { b'A' })
}

/// Una verdad leída: `(posición, REF, ALT, GT)` de cada registro.
fn parsed(truth: &str) -> Vec<(usize, String, String, Vec<String>)> {
    vcf_records(truth)
        .iter()
        .map(|record| {
            let f: Vec<&str> = record.split('\t').collect();
            (
                f[1].parse().unwrap(),
                f[3].to_owned(),
                f[4].to_owned(),
                f[9..].iter().map(|g| (*g).to_owned()).collect(),
            )
        })
        .collect()
}

/// **F1-SNV-09, la mezcla**: lo suministrado fija sus sitios y lo generado
/// rellena el resto sin pisarlos. Sobre 3000 bases, 60 SNP con genotipos
/// faseados (forma 2), 8 sitios con frecuencia 1 en un TSV (forma 1) y 4
/// cambios por copia (forma 3), y 2000 SNP generados (sin *indels*, para que
/// ningún registro se funda con uno vecino): cada sitio suministrado sale en
/// la verdad tal cual, con sus genotipos, y se generan los 2000 pedidos. Con
/// tanta densidad, un generador que no evitase lo suministrado caería
/// encima casi seguro y el escenario se rechazaría por el choque.
#[test]
fn supplied_sites_are_fixed_and_generated_ones_fill_the_rest() {
    let dir = workdir("supplied_mixing");
    let bases = mixing_fixture(&dir);
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\tA\tD\tC\n",
    );
    let mut expected = Vec::new();
    for index in 0..60 {
        let pos = 20 + index * 47;
        let gts = [
            ["0|1", "1|1", "0|0"],
            ["1|0", "0|0", "0|1"],
            ["1|1", "0|1", "1|0"],
        ][index % 3];
        writeln!(
            vcf,
            "chr1\t{pos}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}\t{}\t1|1\t{}",
            char::from(bases[pos - 1]),
            other(bases[pos - 1]),
            gts[0],
            gts[1],
            gts[2]
        )
        .unwrap();
        // Columnas del escenario: A, B, C.
        expected.push((pos, [gts[1], gts[0], gts[2]]));
    }
    fs::write(dir.join("genotypes.vcf"), vcf).unwrap();
    let mut tsv = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
    for index in 0..8 {
        let pos = 41 + index * 311;
        writeln!(
            tsv,
            "chr1\t{pos}\t{}\t{}\tP\t1",
            char::from(bases[pos - 1]),
            other(bases[pos - 1])
        )
        .unwrap();
    }
    fs::write(dir.join("sites.tsv"), tsv).unwrap();
    let mut changes = String::from("individual\tcopy\tcontig\tposition\tref\talt\n");
    for (individual, copy, pos) in [
        ("A", 1, 2500),
        ("B", 2, 2600),
        ("C", 1, 2700),
        ("C", 2, 2700),
    ] {
        writeln!(
            changes,
            "{individual}\t{copy}\tchr1\t{pos}\t{}\t{}",
            char::from(bases[pos - 1]),
            other(bases[pos - 1])
        )
        .unwrap();
    }
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            tsv = "sites.tsv"
            genotypes = "genotypes.vcf"
            changes = "changes.tsv"
            snps = 2000
            [[populations]]
            id = "P"
            individual_ids = ["A", "B", "C"]
            frequencies = {{ model = "uniform", min = 0.1, max = 0.5 }}
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 4);
    let records = parsed(&read_gz(&out.join("truth.vcf.gz")));
    for (pos, gts) in &expected {
        let record = records
            .iter()
            .find(|r| r.0 == *pos)
            .unwrap_or_else(|| panic!("no record at {pos}"));
        assert_eq!(record.1.as_bytes(), [bases[pos - 1]]);
        assert_eq!(record.2, other(bases[pos - 1]).to_string());
        assert_eq!(record.3, gts.map(str::to_owned), "{pos}");
    }
    for index in 0..8 {
        let record = records.iter().find(|r| r.0 == 41 + index * 311).unwrap();
        assert_eq!(record.3, ["1|1", "1|1", "1|1"]);
    }
    for (pos, gts) in [
        (2500, ["1|0", "0|0", "0|0"]),
        (2600, ["0|0", "0|1", "0|0"]),
        (2700, ["0|0", "0|0", "1|1"]),
    ] {
        let record = records.iter().find(|r| r.0 == pos).unwrap();
        assert_eq!(record.3, gts, "{pos}");
    }
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let counts = &scenario["counts"];
    assert_eq!(counts["generated"]["snps"], 2000);
    assert_eq!(counts["sites"], 2000 + 60 + 8 + 3);
    assert_eq!(counts["supplied"]["fixed_loci"], 63);
    assert_eq!(counts["supplied"]["frequency_sites"], 8);
    // D1 del responsable: la muestra D del VCF, que no es un individuo del
    // escenario, se ignora y se anota.
    assert_eq!(counts["supplied"]["genotype_samples_ignored"], 1);
    assert_eq!(
        counts["supplied"]["genotype_samples_ignored_ids"],
        serde_json::json!(["D"])
    );
}

/// Con lo suministrado de todas las formas (sitios con frecuencia en un VCF
/// comprimido con BGZF, genotipos faseados y cambios por copia), lo
/// generado, microsatélites, tartamudeo y PCR, 1 y 8 hilos dan bytes
/// idénticos en todas las salidas.
#[test]
fn supplied_scenarios_are_identical_with_one_and_eight_threads() {
    let dir = workdir("supplied_reproducibility");
    let bases = mixing_fixture(&dir);
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC\tA\tB\n",
    );
    for index in 0..40 {
        let pos = 30 + index * 53;
        writeln!(
            vcf,
            "chr1\t{pos}\t.\t{}\t{}\t.\t.\t.\tGT\t0|1\t{}\t{}",
            char::from(bases[pos - 1]),
            other(bases[pos - 1]),
            ["0|1", "1|0", "1|1"][index % 3],
            ["1|1", "0|1", "0|0"][index % 3]
        )
        .unwrap();
    }
    // Un SNP dentro del (CA)×10, que se absorbe con alelos fijados.
    vcf.push_str("chr1\t1155\t.\tC\tT\t.\t.\t.\tGT\t1|1\t0|1\t0|0\n");
    fs::write(dir.join("genotypes.vcf"), vcf).unwrap();
    let mut af =
        String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for index in 0..10 {
        let pos = 2400 + index * 37;
        writeln!(
            af,
            "chr1\t{pos}\t.\t{}\t{}\t.\t.\tAF=0.4;AF_Q=0.9",
            char::from(bases[pos - 1]),
            other(bases[pos - 1])
        )
        .unwrap();
    }
    let mut writer =
        noodles_bgzf::io::Writer::new(fs::File::create(dir.join("sites.vcf.gz")).unwrap());
    std::io::Write::write_all(&mut writer, af.as_bytes()).unwrap();
    writer.finish().unwrap();
    fs::write(
        dir.join("changes.tsv"),
        format!(
            "individual\tcopy\tcontig\tposition\tref\talt\nC\t2\tchr1\t2900\t{}\t{}\n",
            char::from(bases[2899]),
            other(bases[2899])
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
            vcf = "sites.vcf.gz"
            genotypes = "genotypes.vcf"
            changes = "changes.tsv"
            snps = 100
            indels = 30
            [[populations]]
            id = "P"
            individual_ids = ["A", "B"]
            frequencies = {{ model = "uniform", min = 0.1, max = 0.5 }}
            [[populations]]
            id = "Q"
            individual_ids = ["C"]
            inbreeding = 0.5
            frequencies = {{ model = "uniform", min = 0.1, max = 0.5 }}
            [microsatellites]
            mean_steps = 2.0
            [reads]
            coverage = 3
            [reads.stutter]
            step_weights = [0.05, 0.15, 0.6, 0.2]
            rates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]
            [reads.pcr]
            duplicate_fraction = 0.2
            cycles = 10
            efficiency = 0.9
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    run_ok(&dir.join("config.toml"), &dir.join("one"), 1);
    run_ok(&dir.join("config.toml"), &dir.join("eight"), 8);
    let one = tree(&dir.join("one"));
    let eight = tree(&dir.join("eight"));
    assert_eq!(one.len(), 4 + 3 + 6);
    assert_eq!(
        one.keys().collect::<Vec<_>>(),
        eight.keys().collect::<Vec<_>>()
    );
    for (path, bytes) in &one {
        assert!(bytes == &eight[path], "{} differs", path.display());
    }
    let scenario: serde_json::Value =
        serde_json::from_slice(&one[Path::new("scenario.json")]).unwrap();
    let supplied = &scenario["counts"]["supplied"];
    assert_eq!(supplied["frequency_sites"], 10);
    assert_eq!(supplied["genotype_records"], 41);
    assert_eq!(supplied["changes"], 1);
}

/// Un error en lo suministrado sale en `stderr` con el fichero y la línea,
/// con código distinto de cero y sin dejar salida.
#[test]
fn supplied_errors_name_the_file_and_leave_no_output() {
    let dir = workdir("supplied_errors");
    let bases = mixing_fixture(&dir);
    let snp = format!("chr1\t10\t.\t{}\t{}", char::from(bases[9]), other(bases[9]));
    let cases = [
        (
            "genotypes",
            "g.vcf",
            format!(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n{snp}\t.\t.\t.\tGT\t0/1\n"
            ),
            "g.vcf: línea 2 del VCF: el genotipo «0/1» de «A»: no está faseado",
        ),
        (
            "vcf",
            "s.vcf",
            format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{snp}\t.\t.\tDP=3\n"),
            "s.vcf: línea 2 del VCF: falta INFO/AF",
        ),
        (
            "changes",
            "c.tsv",
            "individual\tcopy\tcontig\tposition\tref\talt\nA\t1\tchrZ\t10\tA\tC\n".to_owned(),
            "c.tsv: línea 2 del TSV de cambios: la secuencia «chrZ» no está en la referencia",
        ),
    ];
    let cases = cases.map(|(key, file, content, expected)| {
        (
            format!("{key} = \"{file}\""),
            vec![(file, content)],
            expected.to_owned(),
        )
    });
    let base = |at: usize| char::from(bases[at - 1]);
    let more = [
        (
            "vcf = \"s2.vcf\"".to_owned(),
            vec![(
                "s2.vcf",
                format!(
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                     chr1\t10\t.\t{}\t{},{}\t.\t.\tAF=0.6,0.5\n",
                    base(10),
                    other(bases[9]),
                    ['C', 'T', 'G', 'A']
                        .into_iter()
                        .find(|b| *b != base(10) && *b != other(bases[9]))
                        .unwrap()
                ),
            )],
            "s2.vcf: las frecuencias del locus compuesto que empieza en chr1:10 suman 1.1 en la \
             población «P» (máximo 1)"
                .to_owned(),
        ),
        (
            "tsv = \"t.tsv\"\nchanges = \"k.tsv\"".to_owned(),
            vec![
                (
                    "t.tsv",
                    format!(
                        "contig\tposition\tref\talt\tpopulation_id\talt_af\nchr1\t10\t{}\t{}\tP\t0.5\n",
                        base(10),
                        other(bases[9])
                    ),
                ),
                (
                    "k.tsv",
                    format!(
                        "individual\tcopy\tcontig\tposition\tref\talt\nA\t1\tchr1\t10\t{}\t{}\n",
                        base(10),
                        other(bases[9])
                    ),
                ),
            ],
            "lo suministrado choca: el sitio de chr1:10-10 («t.tsv») y el de chr1:10-10 \
             («k.tsv») comparten bases; cada base puede venir de una sola fuente"
                .to_owned(),
        ),
    ];
    for (keys, files, expected) in cases.into_iter().chain(more) {
        for (file, content) in files {
            fs::write(dir.join(file), content).unwrap();
        }
        let key = keys.split(' ').next().unwrap().to_owned();
        let config = dir.join(format!("{key}.toml"));
        fs::write(
            &config,
            format!(
                "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\n{keys}\n\
                 [[populations]]\nid = \"P\"\nindividual_ids = [\"A\"]\n"
            ),
        )
        .unwrap();
        let out = dir.join(format!("out_{key}"));
        let result = gps(&[
            "run",
            config.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
        ]);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success());
        assert!(stderr.contains(expected.as_str()), "{expected}: {stderr}");
        assert!(!out.exists());
    }
}

/// Lo generado tampoco entra en un microsatélite que tocan los genotipos
/// suministrados, para que el tracto tome sus alelos solo de las copias: un
/// SNP faseado dentro del `(CA)×10` y 2000 SNP generados en 3000 bases. Si
/// lo generado pudiera caer en el tracto (20 bases a esa densidad, casi
/// seguro), el tracto se retiraría.
#[test]
fn generated_sites_stay_out_of_a_tract_touched_by_supplied_genotypes() {
    let dir = workdir("supplied_tract_kept");
    mixing_fixture(&dir);
    fs::write(
        dir.join("genotypes.vcf"),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n\
         chr1\t1155\t.\tC\tT\t.\t.\t.\tGT\t0|1\n",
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
            genotypes = "genotypes.vcf"
            snps = 2000
            [[populations]]
            id = "P"
            individual_ids = ["A"]
            frequencies = {{ model = "uniform", min = 0.1, max = 0.5 }}
            [microsatellites]
            mean_steps = 0.0
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let microsatellites = &scenario["counts"]["microsatellites"];
    assert_eq!(microsatellites["absorbed_sites"], 1, "{microsatellites}");
    assert_eq!(microsatellites["retired"], 0, "{microsatellites}");
    assert_eq!(scenario["counts"]["generated"]["snps"], 2000);
}

/// **F1-SNV-09 con un genotipo sin normalizar** (hallazgo M2 de la revisión
/// de cierre): lo generado evita el tramo de lo suministrado **desde donde
/// lo empieza la verdad**, no solo las bases tal como viene escrito. Un
/// `TT>T` faseado al final de una tira de diez `T` (en 1509) la verdad lo
/// escribe alineado a la izquierda, `GT>G` en 1500, sobre la `G` que precede
/// a la tira. Con 2000 SNP y 200 *indels* generados en 3000 bases, si lo
/// generado solo evitase 1509-1510 caería casi seguro entre 1500 y 1508, y
/// el registro del usuario saldría fundido con lo generado. Debe salir solo
/// y con sus genotipos.
#[test]
fn generated_sites_stay_out_of_the_normalized_span_of_unnormalized_genotypes() {
    let dir = workdir("supplied_unnormalized_span");
    let mut bases = random_bases(3000, 777);
    bases[1498] = b'A';
    bases[1499] = b'G';
    bases[1500..1510].copy_from_slice(b"TTTTTTTTTT");
    bases[1510] = b'C';
    write_fasta(&dir.join("ref.fa"), &[("chr1", &bases)]);
    fs::write(
        dir.join("genotypes.vcf"),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n\
         chr1\t1509\t.\tTT\tT\t.\t.\t.\tGT\t1|0\t0|1\n",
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
            genotypes = "genotypes.vcf"
            snps = 2000
            indels = 200
            [[populations]]
            id = "P"
            individual_ids = ["A", "B"]
            frequencies = {{ model = "uniform", min = 0.1, max = 0.5 }}
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let truth = parsed(&read_gz(&out.join("truth.vcf.gz")));
    let touching: Vec<_> = truth
        .iter()
        .filter(|(pos, reference, _, _)| *pos <= 1510 && pos + reference.len() > 1500)
        .collect();
    assert_eq!(
        touching,
        [&(
            1500,
            "GT".to_owned(),
            "G".to_owned(),
            vec!["1|0".to_owned(), "0|1".to_owned()]
        )]
    );
}

/// **Una N dentro de una repetición** (hallazgo M1 de la revisión de
/// cierre; decisión del responsable del 13/11/2026: la N corta la
/// repetición). La reproducción del revisor: un `(CA)×n` con una N en
/// medio, en un FASTA propio, con deslizamiento. Antes salía como un solo
/// microsatélite con la N en `REF` y en cada `ALT`, y esa verdad, releída
/// como genotipos faseados, se rechazaba (`REF` debe ser A/C/G/T). Ahora
/// ningún registro lleva una N, el lado izquierdo (que tiene flanco) sigue
/// siendo microsatélite y la ida y vuelta da los mismos haplotipos byte a
/// byte. Una segunda secuencia lleva tres microsatélites **después** de una
/// N (sola, doble, y con N en la primera y en la última base): sus
/// registros salen en su posición, escrita a mano, con el ancla y el tracto
/// de la referencia; un desplazamiento mal llevado de un tramo sin N al
/// siguiente los movería.
#[test]
fn an_n_inside_a_repeat_keeps_the_truth_readable_as_genotypes() {
    let dir = workdir("supplied_n_inside_a_repeat");
    let mut after_n = b"NT".to_vec();
    after_n.extend_from_slice(&b"CA".repeat(8));
    after_n.extend_from_slice(b"GNG");
    after_n.extend_from_slice(&b"AT".repeat(7));
    after_n.extend_from_slice(b"CNNC");
    after_n.extend_from_slice(&b"A".repeat(10));
    after_n.extend_from_slice(b"GN");
    write_fasta(
        &dir.join("ref.fa"),
        &[
            (
                "c1",
                b"GATTACAGATCGTCACACACACACACACACACNCACACACACACACACACATGGATCCATGCAGT",
            ),
            ("c2", &after_n),
        ],
    );
    let population = "[[populations]]\nid = \"P1\"\nsize = 4\n[output]\nhaplotypes = true\n";
    fs::write(
        dir.join("first.toml"),
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n\
             [microsatellites]\nmean_steps = 2.0\n{population}"
        ),
    )
    .unwrap();
    let first = dir.join("first");
    run_ok(&dir.join("first.toml"), &first, 2);
    let truth = parsed(&read_gz(&first.join("truth.vcf.gz")));
    assert!(
        truth.iter().all(
            |(_, reference, alternate, _)| !reference.contains('N') && !alternate.contains('N')
        ),
        "{truth:?}"
    );
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(first.join("scenario.json")).unwrap()).unwrap();
    assert_eq!(scenario["counts"]["microsatellites"]["detected"], 4);
    assert_eq!(scenario["counts"]["microsatellites"]["vcf_records"], 4);
    // Los de `c2`: posición del ancla (base 1), `REF` y motivo.
    let after: Vec<(String, String, String)> = vcf_records(&read_gz(&first.join("truth.vcf.gz")))
        .iter()
        .filter(|record| record.starts_with("c2\t") && record.contains("RUS="))
        .map(|record| {
            let fields: Vec<&str> = record.split('\t').collect();
            let motif = fields[7].split("RUS=").nth(1).unwrap();
            (
                fields[1].to_owned(),
                fields[3].to_owned(),
                motif.split([',', ';']).next().unwrap().to_owned(),
            )
        })
        .collect();
    let expected = [
        ("2", format!("T{}", "CA".repeat(8)), "CA"),
        ("21", format!("G{}", "AT".repeat(7)), "AT"),
        ("39", format!("C{}", "A".repeat(10)), "A"),
    ]
    .map(|(pos, reference, motif)| (pos.to_owned(), reference, motif.to_owned()));
    assert_eq!(after, expected);
    fs::write(
        dir.join("second.toml"),
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"first/reference.fa\"\n\
             [snvs]\ngenotypes = \"first/truth.vcf.gz\"\n\
             [microsatellites]\nmean_steps = 0.0\n{population}"
        ),
    )
    .unwrap();
    let second = dir.join("second");
    run_ok(&dir.join("second.toml"), &second, 2);
    assert_eq!(
        tree(&first.join("haplotypes")),
        tree(&second.join("haplotypes"))
    );
}

/// **Caso límite 129, la verdad anclada en una N se relee** (hallazgo M1 de
/// la revisión de la versión 0.5.0; decisión del responsable del 15/11/2026:
/// la lectura de genotipos admite una N en la primera base de `REF` si todos
/// los `ALT` la conservan, y la verdad no cambia). En `s1`
/// (`GNAATCG…`), el genotipo sin normalizar `3 AA>A` en una copia y
/// `3 A>AA` en otra: la verdad los alinea hasta la N y escribe
/// `2 NA>N,NAA`. En `s2` (`NAAGTC…`), la reproducción 2 del revisor: dos
/// cambios normalizados de una copia, `3 A>G` y `3 AG>A`, que juntos son una
/// `A` menos de la tirada y salen `1 NA>N`; por la forma 2 en una copia y
/// por la forma 3 en otra. Los dos registros, escritos a mano, comprueban
/// que el escenario sí ancla en la N. Releída esa verdad como genotipos, el
/// escenario termina, da los mismos haplotipos byte a byte y la misma
/// verdad. Muere si la lectura de genotipos rechaza la N de ancla (hasta la
/// versión 0.5.0: «REF «NA» debe ser A, C, G o T»).
#[test]
fn a_truth_anchored_on_an_n_is_read_back_as_genotypes() {
    let dir = workdir("supplied_truth_anchored_on_an_n");
    write_fasta(
        &dir.join("ref.fa"),
        &[
            ("s1", b"GNAATCGTACGTNNACACACACACACTTGA"),
            ("s2", b"NAAGTCGTACGTACGATCGATTGA"),
        ],
    );
    fs::write(
        dir.join("genotypes.vcf"),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tI1\tI2\n\
         s1\t3\t.\tAA\tA\t.\t.\t.\tGT\t1|0\t0|0\n\
         s1\t3\t.\tA\tAA\t.\t.\t.\tGT\t0|0\t1|0\n\
         s2\t3\t.\tA\tG\t.\t.\t.\tGT\t0|0\t0|1\n\
         s2\t3\t.\tAG\tA\t.\t.\t.\tGT\t0|0\t0|1\n",
    )
    .unwrap();
    fs::write(
        dir.join("changes.tsv"),
        "individual\tcopy\tcontig\tposition\tref\talt\n\
         I1\t2\ts2\t3\tA\tG\n\
         I1\t2\ts2\t3\tAG\tA\n",
    )
    .unwrap();
    let config = |reference: &str, snvs: &str| {
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"{reference}\"\n[snvs]\n{snvs}\n\
             [[populations]]\nid = \"P\"\nindividual_ids = [\"I1\", \"I2\"]\n\
             [output]\nhaplotypes = true\n"
        )
    };
    fs::write(
        dir.join("first.toml"),
        config(
            "ref.fa",
            "genotypes = \"genotypes.vcf\"\nchanges = \"changes.tsv\"",
        ),
    )
    .unwrap();
    let first = dir.join("first");
    run_ok(&dir.join("first.toml"), &first, 2);
    let truth = vcf_records(&read_gz(&first.join("truth.vcf.gz")));
    assert_eq!(
        truth,
        [
            "s1\t2\t.\tNA\tN,NAA\t.\tPASS\t.\tGT\t1|0\t2|0",
            "s2\t1\t.\tNA\tN\t.\tPASS\t.\tGT\t0|1\t0|1",
        ]
    );
    fs::write(
        dir.join("second.toml"),
        config("first/reference.fa", "genotypes = \"first/truth.vcf.gz\""),
    )
    .unwrap();
    let second = dir.join("second");
    run_ok(&dir.join("second.toml"), &second, 1);
    assert_eq!(
        tree(&first.join("haplotypes")),
        tree(&second.join("haplotypes"))
    );
    assert_eq!(vcf_records(&read_gz(&second.join("truth.vcf.gz"))), truth);
}

/// Escribe y ejecuta un escenario con la referencia de los recuentos nulos
/// entre loci (`…ATGTG…` en 11-15) y las filas de genotipos `rows` para
/// `A` y `B`; devuelve los registros de la verdad y `scenario.json`.
fn run_null_between_loci(name: &str, rows: &str) -> (Vec<String>, serde_json::Value) {
    let dir = workdir(name);
    write_fasta(
        &dir.join("ref.fa"),
        &[("chr1", b"GCATCGACGTATGTGCAGCTAGGCATCC")],
    );
    fs::write(
        dir.join("genotypes.vcf"),
        format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n{rows}"),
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
            genotypes = "genotypes.vcf"
            [[populations]]
            id = "P"
            individual_ids = ["A", "B"]
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let scenario =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    (vcf_records(&read_gz(&out.join("truth.vcf.gz"))), scenario)
}

/// `alternate_alleles_per_copy` de cada individuo.
fn alternates_per_copy(scenario: &serde_json::Value) -> Vec<serde_json::Value> {
    scenario["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|individual| individual["alternate_alleles_per_copy"].clone())
        .collect()
}

/// **Caso límite 102, el registro descartado** (F1-VER-07, corrección de la
/// entrega 9; el ejemplo de `TO_DO.md`). La copia 1 de `A` lleva `11 A>ATG`
/// y `13 GTG>G`, dos registros de la forma 2 en loci distintos que juntos
/// dan la referencia; su copia 2 lleva `5 C>A`, que no tiene nada que ver.
/// La verdad solo tiene el SNP (el registro fundido se descarta: nadie más
/// lleva nada en él), y `scenario.json` no cuenta alelos en la copia 1 y la
/// cuenta una vez como nula. Hasta la entrega 9 decía `[2, 1]` y 0 nulas.
/// Muere si la rama del registro descartado no resta o no cuenta, o si
/// resta de otra copia.
#[test]
fn a_copy_whose_changes_cancel_across_loci_carries_nothing_when_the_record_is_dropped() {
    let (records, scenario) = run_null_between_loci(
        "supplied_null_between_loci_dropped",
        "chr1\t5\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\n\
         chr1\t11\t.\tA\tATG\t.\t.\t.\tGT\t1|0\t0|0\n\
         chr1\t13\t.\tGTG\tG\t.\t.\t.\tGT\t1|0\t0|0\n",
    );
    assert_eq!(records, ["chr1\t5\t.\tC\tA\t.\tPASS\t.\tGT\t0|1\t0|0"]);
    assert_eq!(
        alternates_per_copy(&scenario),
        [serde_json::json!([0, 1]), serde_json::json!([0, 0])]
    );
    assert_eq!(scenario["counts"]["supplied"]["fixed_loci"], 3);
    assert_eq!(scenario["counts"]["supplied"]["net_null_copies"], 1);
}

/// **Caso límite 102, el registro escrito**: lo mismo, con `12 T>C` en la
/// copia 1 de `B`, entre los dos registros de `A`. El fundido se escribe
/// (lo lleva `B`) y en él la copia 1 de `A` queda como la referencia: no se
/// le cuentan alelos y cuenta una vez como nula; a `B` se le cuenta el suyo.
/// Muere si la rama del registro escrito no resta o no cuenta, si resta de
/// la copia que sí lleva alelo o si cuenta en un paso intermedio de la
/// fusión (aquí hay dos: el registro de `B` con el de la deleción y el
/// resultado con el de la inserción).
#[test]
fn a_copy_whose_changes_cancel_across_loci_carries_nothing_in_a_written_record() {
    let (records, scenario) = run_null_between_loci(
        "supplied_null_between_loci_written",
        "chr1\t5\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\n\
         chr1\t11\t.\tA\tATG\t.\t.\t.\tGT\t1|0\t0|0\n\
         chr1\t12\t.\tT\tC\t.\t.\t.\tGT\t0|0\t1|0\n\
         chr1\t13\t.\tGTG\tG\t.\t.\t.\tGT\t1|0\t0|0\n",
    );
    assert_eq!(
        records,
        [
            "chr1\t5\t.\tC\tA\t.\tPASS\t.\tGT\t0|1\t0|0",
            "chr1\t12\t.\tT\tC\t.\tPASS\t.\tGT\t0|0\t1|0",
        ]
    );
    assert_eq!(
        alternates_per_copy(&scenario),
        [serde_json::json!([0, 1]), serde_json::json!([1, 0])]
    );
    assert_eq!(scenario["counts"]["supplied"]["fixed_loci"], 4);
    assert_eq!(scenario["counts"]["supplied"]["net_null_copies"], 1);
}

/// **Caso límite 116** (F1-VER-07; decidido por el responsable el
/// 14/11/2026, tras la revisión de la entrega 9). La copia 1 de `A` lleva
/// `8 A>ACA` y `16 ACA>A`, dos registros de la forma 2 dentro del tracto
/// `(CA)n`, que los absorbe (sin deslizamiento): juntos dan la referencia y
/// el microsatélite le da el alelo 0. Su copia 2 lleva `30 C>G`. La verdad
/// solo tiene el SNP; la copia 1 no cuenta alelos y cuenta una vez en
/// `counts.supplied.net_null_copies`, y no en la de los microsatélites. Sin
/// la sección `[microsatellites]` (sin absorción) sale lo mismo, por el
/// escritor (caso 102). Hasta la corrección, con microsatélites daba 0
/// copias nulas. Muere si la absorción no cuenta la copia nula o si la
/// cuenta en los microsatélites.
#[test]
fn supplied_changes_that_cancel_inside_an_absorbing_repeat_count_as_a_null_copy() {
    for (name, microsatellites) in [
        (
            "supplied_null_absorbed",
            "[microsatellites]\nmean_steps = 0.0\n",
        ),
        ("supplied_null_not_absorbed", ""),
    ] {
        let dir = workdir(name);
        write_fasta(
            &dir.join("ref.fa"),
            &[("chr1", b"GTCAGTCACACACACACACACACAGGTTACGTTGACCTAG")],
        );
        fs::write(
            dir.join("genotypes.vcf"),
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n\
             chr1\t8\t.\tA\tACA\t.\t.\t.\tGT\t1|0\t0|0\n\
             chr1\t16\t.\tACA\tA\t.\t.\t.\tGT\t1|0\t0|0\n\
             chr1\t30\t.\tC\tG\t.\t.\t.\tGT\t0|1\t0|0\n",
        )
        .unwrap();
        fs::write(
            dir.join("config.toml"),
            format!(
                "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n\
                 [snvs]\ngenotypes = \"genotypes.vcf\"\n\
                 [[populations]]\nid = \"P\"\nindividual_ids = [\"A\", \"B\"]\n\
                 {microsatellites}"
            ),
        )
        .unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 1);
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        assert_eq!(
            vcf_records(&read_gz(&out.join("truth.vcf.gz"))),
            ["chr1\t30\t.\tC\tG\t.\tPASS\t.\tGT\t0|1\t0|0"],
            "{name}"
        );
        assert_eq!(
            alternates_per_copy(&scenario),
            [serde_json::json!([0, 1]), serde_json::json!([0, 0])],
            "{name}"
        );
        assert_eq!(
            scenario["counts"]["supplied"]["net_null_copies"], 1,
            "{name}"
        );
        if !microsatellites.is_empty() {
            assert_eq!(scenario["counts"]["microsatellites"]["loci"], 1, "{name}");
            assert_eq!(
                scenario["counts"]["microsatellites"]["net_null_copies"], 0,
                "{name}"
            );
        }
    }
}

/// Un escenario de dos individuos sobre dos secuencias de 300 bases, con
/// `genotypes` (y `changes`, si se da) escritos en `dir`.
fn two_sequence_case(dir: &Path, genotypes: &[u8], changes: Option<&str>) -> (Vec<u8>, Vec<u8>) {
    let chr1 = random_bases(300, 19);
    let chr2 = random_bases(300, 1919);
    write_fasta(&dir.join("ref.fa"), &[("chr1", &chr1), ("chr2", &chr2)]);
    fs::write(dir.join("g.vcf"), genotypes).unwrap();
    let mut keys = "genotypes = \"g.vcf\"".to_owned();
    if let Some(changes) = changes {
        fs::write(dir.join("c.tsv"), changes).unwrap();
        keys.push_str("\nchanges = \"c.tsv\"");
    }
    fs::write(
        dir.join("config.toml"),
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\n{keys}\n\
             [[populations]]\nid = \"P\"\nindividual_ids = [\"A\", \"B\"]\n\
             [output]\nhaplotypes = true\n"
        ),
    )
    .unwrap();
    (chr1, chr2)
}

const TWO_SAMPLES: &str = "##fileformat=VCFv4.3\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";

/// Un SNP de `seq` en `pos` (base 1) con los genotipos de A y B.
fn snp_record(seq: &str, bases: &[u8], pos: usize, a: &str, b: &str) -> String {
    format!(
        "{seq}\t{pos}\t.\t{}\t{}\t.\t.\t.\tGT\t{a}\t{b}\n",
        char::from(bases[pos - 1]),
        other(bases[pos - 1])
    )
}

/// **La forma 2 se reúne secuencia a secuencia en cualquier orden**
/// (V2-ESC-04): el VCF se lee en flujo y cada secuencia se reúne en cuanto
/// llega otra; si una ya reunida vuelve a aparecer, se lee otra vez
/// reuniéndolo todo al final. Con los mismos registros en orden, con las
/// secuencias intercaladas, con ellas al revés y comprimido con BGZF, y con
/// un cambio de la forma 3 en cada secuencia, todas las salidas son
/// idénticas byte a byte. Muere si la secuencia que vuelve a aparecer no
/// hace volver a leer (sus registros de después se pierden).
#[test]
fn genotypes_in_any_order_of_sequences_give_the_same_bytes() {
    let dir = workdir("supplied_any_order");
    let (chr1, chr2) = two_sequence_case(&dir, b"", None);
    let gts = ["0|1", "1|1", "1|0", "0|0"];
    let first: Vec<String> = (0..30)
        .map(|i| snp_record("chr1", &chr1, 10 + 9 * i, gts[i % 4], gts[(i + 1) % 3]))
        .collect();
    let second: Vec<String> = (0..20)
        .map(|i| snp_record("chr2", &chr2, 12 + 13 * i, gts[(i + 2) % 3], gts[i % 4]))
        .collect();
    let changes = format!(
        "{}\nB\t2\tchr2\t5\t{}\t{}\nA\t1\tchr1\t3\t{}\t{}\n",
        "individual\tcopy\tcontig\tposition\tref\talt",
        char::from(chr2[4]),
        other(chr2[4]),
        char::from(chr1[2]),
        other(chr1[2])
    );
    let orders = [
        [&first[..], &second[..]].concat(),
        [&first[..10], &second[..10], &first[10..], &second[10..]].concat(),
        [&second[..], &first[..]].concat(),
    ];
    let mut trees = Vec::new();
    for (index, records) in orders.iter().enumerate() {
        let text = format!("{TWO_SAMPLES}{}", records.concat());
        two_sequence_case(&dir, text.as_bytes(), Some(&changes));
        let out = dir.join(format!("out{index}"));
        run_ok(&dir.join("config.toml"), &out, 2);
        trees.push(tree(&out));
    }
    let mut compressed = noodles_bgzf::io::Writer::new(Vec::new());
    std::io::Write::write_all(
        &mut compressed,
        format!("{TWO_SAMPLES}{}", orders[1].concat()).as_bytes(),
    )
    .unwrap();
    two_sequence_case(&dir, &compressed.finish().unwrap(), Some(&changes));
    let out = dir.join("out_bgzf");
    run_ok(&dir.join("config.toml"), &out, 2);
    trees.push(tree(&out));
    let truth = read_gz(&dir.join("out0/truth.vcf.gz"));
    assert_eq!(vcf_records(&truth).len(), 52);
    for (index, other) in trees.iter().enumerate().skip(1) {
        assert!(*other == trees[0], "order {index} gives other bytes");
    }
}

/// **Los errores de la forma 2 leída en flujo salen como antes** (V2-ESC-04),
/// cuando se leía el fichero entero y se comprobaba después: con un
/// registro mal formado al principio, manda un error que aparece más
/// adelante si es de más prioridad (que no sea UTF-8, en texto o en BGZF;
/// que el BGZF esté cortado; una línea de cabecera entre los registros);
/// entre dos errores de reunir lo fijado manda el de la primera secuencia
/// de la referencia, aunque en el VCF venga antes el de la otra; y un error
/// de la forma 2 manda sobre uno de la forma 3, que ahora se lee antes. Los
/// mensajes son los de la versión 1.0.0. Muere si el flujo devuelve el
/// primer error que encuentra o si sale antes el de la forma 3.
#[test]
fn a_streamed_genotype_vcf_keeps_the_order_of_its_errors() {
    let dir = workdir("supplied_streamed_errors");
    let (chr1, chr2) = two_sequence_case(&dir, b"", None);
    let bad = "chr1\t5\t.\tN\tA\t.\t.\t.\tGT\t0|1\t0|0\n";
    let bgzf = |bytes: &[u8]| {
        let mut writer = noodles_bgzf::io::Writer::new(Vec::new());
        std::io::Write::write_all(&mut writer, bytes).unwrap();
        writer.finish().unwrap()
    };
    let not_utf8 = [
        format!("{TWO_SAMPLES}{bad}").as_bytes(),
        b"chr1\t30\t\xff\n",
    ]
    .concat();
    let long: String = (0..400)
        .map(|i| snp_record("chr1", &chr1, 20 + i % 250, "0|1", "1|0"))
        .collect();
    let mut cut = bgzf(format!("{TWO_SAMPLES}{bad}{long}").as_bytes());
    cut.truncate(cut.len() / 2);
    // Dos cambios de la copia 2 de A que se pisan (una deleción y un SNP en
    // la base que borra), en chr2 y después en chr1.
    let clash = |seq: &str, bases: &[u8], pos: usize| {
        format!(
            "{seq}\t{pos}\t.\t{}\t{}\t.\t.\t.\tGT\t0|1\t0|0\n{}",
            String::from_utf8_lossy(&bases[pos - 1..pos + 2]),
            char::from(bases[pos - 1]),
            snp_record(seq, bases, pos + 1, "0|1", "0|0")
        )
    };
    let path = dir.join("g.vcf");
    let path = path.display();
    let bad_changes = "individual\tcopy\tcontig\tposition\tref\talt\nA\t1\tchrZ\t10\tA\tC\n";
    let cases: [(Vec<u8>, String); 6] = [
        (
            format!("{TWO_SAMPLES}{bad}chr1\t9\n#x\n").into_bytes(),
            format!("{path}: línea 5: una línea de cabecera después de los registros"),
        ),
        (not_utf8.clone(), format!("{path}: no es texto UTF-8")),
        (
            bgzf(&not_utf8),
            format!(
                "{path}: no se puede descomprimir (stream did not contain valid UTF-8); debe \
                 ser texto o BGZF (bgzip)"
            ),
        ),
        (
            cut,
            format!(
                "{path}: no se puede descomprimir (failed to fill whole buffer); debe ser texto \
                 o BGZF (bgzip)"
            ),
        ),
        (
            format!(
                "{TWO_SAMPLES}{}{}",
                clash("chr2", &chr2, 50),
                clash("chr1", &chr1, 60)
            )
            .into_bytes(),
            format!(
                "la copia 2 de «A» lleva dos cambios que se pisan: chr1:61 {}>{} («g.vcf», \
                 línea 6) y chr1:60 {}>{} («g.vcf», línea 5)",
                char::from(chr1[60]),
                other(chr1[60]),
                String::from_utf8_lossy(&chr1[59..62]),
                char::from(chr1[59])
            ),
        ),
        (
            format!("{TWO_SAMPLES}{bad}").into_bytes(),
            format!(
                "{path}: línea 3 del VCF: ALT «A» cambia la N de REF «N» (una N no puede ser \
                 ancla ni SNP, salvo como primera base de REF que todos los ALT conservan)"
            ),
        ),
    ];
    for (index, (content, expected)) in cases.into_iter().enumerate() {
        two_sequence_case(&dir, &content, (index == 5).then_some(bad_changes));
        let out = dir.join(format!("out{index}"));
        let result = gps(&[
            "run",
            dir.join("config.toml").to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
        ]);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success(), "case {index}");
        assert_eq!(stderr, format!("gps: error: {expected}\n"), "case {index}");
    }
}

/// **Un BGZF con un bloque corrupto da un error limpio, no un pánico**
/// (versión 2.0.1). Un bloque cuyo tamaño descomprimido declarado (ISIZE,
/// los cuatro últimos bytes del bloque) pasa del máximo de 64 KiB hacía que
/// noodles-bgzf 0.47.0 entrase en pánico (`range end index … out of
/// range`, salida 101) en los dos caminos de lectura: los genotipos de la
/// forma 2, leídos en flujo, y lo que se lee entero (aquí los cambios de la
/// forma 3, el mismo camino que el VCF de frecuencias y las listas de
/// estructurales y de tramos). Desde noodles-bgzf 0.48.0 el bloque se
/// rechaza. Sin corromper, los dos ficheros se leen bien: el error sale
/// solo del bloque. Muere con noodles-bgzf 0.47.0.
#[test]
fn a_corrupt_bgzf_block_gives_an_error_not_a_panic() {
    let dir = workdir("supplied_corrupt_bgzf");
    let chr1 = random_bases(40_000, 1919);
    write_fasta(&dir.join("ref.fa"), &[("chr1", &chr1)]);
    // Más de 64 KiB sin comprimir, para que haya varios bloques.
    let padding: String = (0..6000)
        .map(|i| format!("##note=padding line {i} to fill several BGZF blocks\n"))
        .collect();
    let genotypes = format!(
        "##fileformat=VCFv4.3\n{padding}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\
         \tA\tB\n{}",
        snp_record("chr1", &chr1, 100, "0|1", "1|0")
    );
    let changes: String =
        std::iter::once("individual\tcopy\tcontig\tposition\tref\talt\n".to_owned())
            .chain((1..=chr1.len()).step_by(2).map(|pos| {
                format!(
                    "B\t1\tchr1\t{pos}\t{}\t{}\n",
                    char::from(chr1[pos - 1]),
                    other(chr1[pos - 1])
                )
            }))
            .collect();
    let bgzf = |bytes: &[u8]| {
        let mut writer = noodles_bgzf::io::Writer::new(Vec::new());
        std::io::Write::write_all(&mut writer, bytes).unwrap();
        writer.finish().unwrap()
    };
    // El ISIZE del tercer bloque, a un valor imposible.
    let corrupt = |mut bytes: Vec<u8>| {
        let mut start = 0;
        for _ in 0..2 {
            start += usize::from(u16::from_le_bytes([bytes[start + 16], bytes[start + 17]])) + 1;
        }
        let end =
            start + usize::from(u16::from_le_bytes([bytes[start + 16], bytes[start + 17]])) + 1;
        assert!(
            end < bytes.len() - 28,
            "the third block is not the last one"
        );
        bytes[end - 4..end].copy_from_slice(&0xFFFF_FFF0_u32.to_le_bytes());
        bytes
    };
    let cases = [
        ("genotypes", "g.vcf.gz", bgzf(genotypes.as_bytes())),
        ("changes", "c.tsv.gz", bgzf(changes.as_bytes())),
    ];
    for (key, name, compressed) in cases {
        fs::write(
            dir.join("config.toml"),
            format!(
                "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\n{key} = \"{name}\"\n\
                 [[populations]]\nid = \"P\"\nindividual_ids = [\"A\", \"B\"]\n"
            ),
        )
        .unwrap();
        let path = dir.join(name);
        fs::write(&path, &compressed).unwrap();
        run_ok(&dir.join("config.toml"), &dir.join(format!("{key}_ok")), 2);
        fs::write(&path, corrupt(compressed)).unwrap();
        let result = gps(&[
            "run",
            dir.join("config.toml").to_str().unwrap(),
            "--output",
            dir.join(format!("{key}_bad")).to_str().unwrap(),
        ]);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert_eq!(result.status.code(), Some(1), "{key}: {stderr}");
        assert_eq!(
            stderr,
            format!(
                "gps: error: {}: no se puede descomprimir (invalid BGZF ISIZE); debe ser texto o \
                 BGZF (bgzip)\n",
                path.display()
            ),
            "{key}"
        );
    }
}
