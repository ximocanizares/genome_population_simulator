//! Microsatélites de punta a punta: unidades en el haplotipo frente a `RUC`,
//! azar por identidad del locus y tartamudeo en las lecturas.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use common::{SEED, fasta_records, read_gz, run_ok, vcf_records, workdir};

const PLANTED: &str = r#"
[reference]
composition = { A = 0.3, C = 0.2, G = 0.2, T = 0.3 }
sequences = [{ id = "c1", length = 30000 }, { id = "c2", length = 2000 }]
[snvs]
snp_density = 0.02
indel_density = 0.003
[[populations]]
id = "P"
size = 8
inbreeding = 0.2
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[microsatellites]
mean_steps = 2.5
[[microsatellites.planted]]
motif = "A"
per_mb = 800
mean_extra_copies = 3.0
[[microsatellites.planted]]
motif = "AC"
per_mb = 500
mean_extra_copies = 5.0
[[microsatellites.planted]]
motif = "ATT"
per_mb = 300
mean_extra_copies = 2.0
[output]
haplotypes = true
"#;

fn sequences(path: &Path) -> BTreeMap<String, Vec<u8>> {
    fasta_records(&fs::read_to_string(path).unwrap())
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect()
}

fn info(field: &str) -> BTreeMap<&str, Vec<&str>> {
    field
        .split(';')
        .filter_map(|item| item.split_once('='))
        .map(|(key, value)| (key, value.split(',').collect()))
        .collect()
}

/// Puerta propia de la entrega 2: **`RUC` es la longitud del alelo en el
/// haplotipo entre la del motivo** (F1-SSR-03, decisión del 9/11/2026). Para
/// cada registro de un solo microsatélite y cada copia, se sitúa el alelo en
/// el FASTA de haplotipo (desplazado por los registros anteriores de esa
/// copia): las bases tras el ancla hasta el final del alelo, entre `RUL`, son
/// su `RUC`, decimal si no es entera. La única aserción por alelo es esa. Los
/// alelos impuros (un SNV absorbido o una interrupción de la referencia: no
/// todas sus bases siguen el motivo `RUS` en fase) se comprueban igual, y la
/// prueba exige que haya más de 50: son los que la hacen morir contra un
/// `RUC` que cuente solo las unidades puras; con un alelo puro las dos
/// cuentas coinciden.
///
/// Las copias con el alelo de la referencia (`GT = 0`) solo se usan para
/// situar los alelos siguientes de la copia: el VCF no da `RUC` de `REF`, y
/// medir su tracto contra la longitud del propio `REF` sería una identidad
/// tras comprobar que el haplotipo lleva `REF` (menor m7 de la revisión de
/// la versión 0.5.0; hasta entonces se contaban, también entre los
/// impuros). Los recuentos del final son solo de alelos alternativos.
#[test]
fn motif_copies_in_the_haplotype_equal_ruc() {
    let dir = workdir("ms_units");
    fs::write(
        dir.join("config.toml"),
        format!("seed = \"{SEED}\"\n{PLANTED}"),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let reference = sequences(&out.join("reference.fa"));
    let text = read_gz(&out.join("truth.vcf.gz"));
    let samples: Vec<String> = text
        .lines()
        .find(|l| l.starts_with("#CHROM"))
        .unwrap()
        .split('\t')
        .skip(9)
        .map(str::to_owned)
        .collect();
    let records = vcf_records(&text);
    let mut checked = 0;
    let mut impure = 0;
    for (index, sample) in samples.iter().enumerate() {
        let haplotypes = sequences(&out.join("haplotypes").join(format!("{sample}.fa")));
        for copy in 0..2 {
            let mut offsets: BTreeMap<String, isize> = BTreeMap::new();
            for record in &records {
                let f: Vec<&str> = record.split('\t').collect();
                let pos = f[1].parse::<usize>().unwrap() - 1;
                let reference_allele = f[3].as_bytes();
                let alternates: Vec<&[u8]> = f[4].split(',').map(str::as_bytes).collect();
                let gt: usize = f[9 + index].split('|').nth(copy).unwrap().parse().unwrap();
                let allele = if gt == 0 {
                    reference_allele
                } else {
                    alternates[gt - 1]
                };
                let offset = offsets.entry(f[0].to_owned()).or_insert(0);
                let hap = &haplotypes[&format!("{sample}#{}#{}", copy + 1, f[0])];
                let at = pos.checked_add_signed(*offset).unwrap();
                assert_eq!(&hap[at..at + allele.len()], allele, "{record}");
                *offset += allele.len() as isize - reference_allele.len() as isize;
                let fields = info(f[7]);
                let Some(motif) = fields.get("RUS").map(|m| m[0].as_bytes()) else {
                    continue;
                };
                if fields["RN"].iter().any(|rn| *rn != "1") {
                    continue;
                }
                assert_eq!(&reference[f[0]][pos..pos + 1], &reference_allele[..1]);
                if gt == 0 {
                    continue;
                }
                let expected: f64 = fields["RUC"][gt - 1].parse().unwrap();
                let tract = &hap[at + 1..at + allele.len()];
                assert_eq!(
                    tract.len() as f64 / motif.len() as f64,
                    expected,
                    "{record}"
                );
                let run = tract
                    .iter()
                    .enumerate()
                    .take_while(|(i, base)| **base == motif[i % motif.len()])
                    .count();
                // Solo cuenta los alelos impuros; no es una aserción.
                impure += usize::from(run < tract.len());
                checked += 1;
            }
        }
    }
    // Con la semilla fija salen 675 alelos alternativos, 119 impuros.
    assert!(checked > 300 && impure > 50, "{checked} {impure}");
}

/// Caso límite 38 de punta a punta: añadir un microsatélite antes (aquí, un
/// `T×14` escrito sobre bases de la referencia, sin mover coordenadas) no
/// cambia el registro de los demás: mismos alelos, misma anotación y mismo
/// genotipo de cada copia. Muere si el sorteo de los alelos de una copia sale
/// de un flujo recorrido en orden de loci.
#[test]
fn adding_a_microsatellite_before_does_not_change_the_others() {
    let dir = workdir("ms_identity");
    let flank = "TGACTGCATGCTAGCATGCATCGATGCTAGTCAGTCGATCGTAGCTAGCATGC";
    let base = format!(
        "{flank}{flank}G{}C{flank}G{}T{flank}",
        "CA".repeat(9),
        "AAG".repeat(7)
    );
    let mut with_first = base.clone().into_bytes();
    with_first[20..34].copy_from_slice(b"TTTTTTTTTTTTTT");
    let with_first = String::from_utf8(with_first).unwrap();
    let mut outputs = Vec::new();
    for (name, bases) in [("without", &base), ("with", &with_first)] {
        fs::write(dir.join(format!("{name}.fa")), format!(">chr1\n{bases}\n")).unwrap();
        fs::write(
            dir.join(format!("{name}.toml")),
            format!(
                r#"
                seed = "{SEED}"
                [reference]
                fasta = "{name}.fa"
                [[populations]]
                id = "P"
                size = 10
                [microsatellites]
                mean_steps = 2.0
                "#
            ),
        )
        .unwrap();
        let out = dir.join(name);
        run_ok(&dir.join(format!("{name}.toml")), &out, 2);
        outputs.push(vcf_records(&read_gz(&out.join("truth.vcf.gz"))));
    }
    assert_eq!(outputs[0].len(), 2, "{:#?}", outputs[0]);
    assert_eq!(outputs[1].len(), 3, "{:#?}", outputs[1]);
    assert!(outputs[1][0].starts_with("chr1\t20\t"), "{}", outputs[1][0]);
    assert_eq!(outputs[0], outputs[1][1..]);
}

/// El tartamudeo cambia las lecturas y nada más: con la misma semilla, con y
/// sin tartamudeo salen las mismas parejas, con los mismos nombres (el origen
/// en el haplotipo no cambia) y, en las que cambian, el mismo comienzo de
/// R1 o el mismo de R2 (la molécula solo cambia por dentro); cambian como
/// mucho tantas parejas como pasos aplicados, y alguna cambia. La verdad es
/// la misma.
#[test]
fn stutter_changes_only_the_stuttered_molecules() {
    let dir = workdir("ms_stutter");
    let reads = "[reads]\ncoverage = 20\nerrors = false\n";
    let stutter = "[reads.stutter]\nstep_weights = [0.05, 0.15, 0.6, 0.2]\nrates = [0.5, 0.5, 0.5, 0.5, 0.5, 0.5]\n";
    let mut runs = Vec::new();
    for (name, extra) in [("plain", String::new()), ("stutter", stutter.to_owned())] {
        fs::write(
            dir.join(format!("{name}.toml")),
            format!("seed = \"{SEED}\"\n{PLANTED}{reads}{extra}"),
        )
        .unwrap();
        let out = dir.join(name);
        run_ok(&dir.join(format!("{name}.toml")), &out, 3);
        runs.push(out);
    }
    assert_eq!(
        read_gz(&runs[0].join("truth.vcf.gz")),
        read_gz(&runs[1].join("truth.vcf.gz"))
    );
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(runs[1].join("scenario.json")).unwrap()).unwrap();
    let events = scenario["counts"]["stutter_events"].as_u64().unwrap();
    let evaluated = scenario["counts"]["stutter_evaluated"].as_u64().unwrap();
    assert!(events > 50 && evaluated > events, "{events} {evaluated}");
    let mut changed_pairs = 0;
    for individual in 1..=8 {
        let read = |run: &Path, mate: u8| {
            read_gz(
                &run.join("reads")
                    .join(format!("P_{individual}_R{mate}.fastq.gz")),
            )
        };
        let (plain1, plain2) = (read(&runs[0], 1), read(&runs[0], 2));
        let (st1, st2) = (read(&runs[1], 1), read(&runs[1], 2));
        let lines = |text: &str| text.lines().map(str::to_owned).collect::<Vec<_>>();
        let (p1, p2, s1, s2) = (lines(&plain1), lines(&plain2), lines(&st1), lines(&st2));
        assert_eq!(p1.len(), s1.len());
        for record in (0..p1.len()).step_by(4) {
            assert_eq!(p1[record], s1[record]);
            assert_eq!(p2[record], s2[record]);
            let (a, b) = (&p1[record + 1], &s1[record + 1]);
            let (c, d) = (&p2[record + 1], &s2[record + 1]);
            if a != b || c != d {
                changed_pairs += 1;
                assert!(a[..20] == b[..20] || c[..20] == d[..20], "{}", p1[record]);
            }
        }
    }
    assert!(
        changed_pairs > 0 && changed_pairs as u64 <= events,
        "{changed_pairs} {events}"
    );
}

/// Configuraciones de microsatélites que no se admiten.
#[test]
fn invalid_microsatellite_configurations_are_rejected() {
    let dir = workdir("ms_invalid");
    fs::write(dir.join("ref.fa"), ">chr1\nACGTACGTACGTAAAAAAAAAACGT\n").unwrap();
    let cases = [
        (
            "[reference]\nfasta = \"ref.fa\"\n[[populations]]\nid = \"P\"\nsize = 1\n\
             [microsatellites]\nmean_steps = 1.0\n[[microsatellites.planted]]\nmotif = \"A\"\n\
             per_mb = 10\nmean_extra_copies = 1\n",
            "solo se admite con la referencia simulada",
        ),
        (
            "[reference]\nfasta = \"ref.fa\"\n[[populations]]\nid = \"P\"\nsize = 1\n\
             [reads]\ncoverage = 1\n[reads.stutter]\nstep_weights = [0, 0, 1, 0]\n",
            "necesita la sección [microsatellites]",
        ),
        (
            "[reference]\nfasta = \"ref.fa\"\n[[populations]]\nid = \"P\"\nsize = 1\n\
             [microsatellites]\nmean_steps = 1001.0\n",
            "mean_steps",
        ),
        (
            "[reference]\nsequences = [{ id = \"c\", length = 1000 }]\n[[populations]]\n\
             id = \"P\"\nsize = 1\n[microsatellites]\nmean_steps = 1.0\n\
             [[microsatellites.planted]]\nmotif = \"CA\"\nper_mb = 100000\nmean_extra_copies = 1\n",
            "no cabe",
        ),
        (
            "[reference]\nfasta = \"ref.fa\"\n[[populations]]\nid = \"P\"\nsize = 1\n\
             [microsatellites]\nmean_steps = 1.0\n[reads]\ncoverage = 1\n[reads.stutter]\n\
             step_weights = [0, 0, 1]\n",
            "cuatro pesos",
        ),
    ];
    for (index, (config, expected)) in cases.iter().enumerate() {
        let path = dir.join(format!("c{index}.toml"));
        fs::write(&path, format!("seed = \"{SEED}\"\n{config}")).unwrap();
        let result = common::gps(&[
            "run",
            path.to_str().unwrap(),
            "--output",
            dir.join(format!("out{index}")).to_str().unwrap(),
        ]);
        assert!(!result.status.success());
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(stderr.contains(expected), "{expected}: {stderr}");
    }
}

/// Cada copia lleva en su FASTA de haplotipo el alelo que dice el VCF: se
/// recorre la verdad en orden, desplazando por lo que cambió cada registro
/// anterior de esa copia. Devuelve cuántos alelos se compararon.
fn haplotypes_match_the_truth(out: &Path, ploidy: usize) -> usize {
    let text = read_gz(&out.join("truth.vcf.gz"));
    let samples: Vec<String> = text
        .lines()
        .find(|l| l.starts_with("#CHROM"))
        .unwrap()
        .split('\t')
        .skip(9)
        .map(str::to_owned)
        .collect();
    let records = vcf_records(&text);
    let mut compared = 0;
    for (index, sample) in samples.iter().enumerate() {
        let haplotypes = sequences(&out.join("haplotypes").join(format!("{sample}.fa")));
        for copy in 0..ploidy {
            let mut offsets: BTreeMap<String, isize> = BTreeMap::new();
            for record in &records {
                let f: Vec<&str> = record.split('\t').collect();
                let pos = f[1].parse::<usize>().unwrap() - 1;
                let gt: usize = f[9 + index].split('|').nth(copy).unwrap().parse().unwrap();
                let allele = if gt == 0 {
                    f[3]
                } else {
                    f[4].split(',').nth(gt - 1).unwrap()
                };
                let offset = offsets.entry(f[0].to_owned()).or_insert(0);
                let hap = &haplotypes[&format!("{sample}#{}#{}", copy + 1, f[0])];
                let at = pos.checked_add_signed(*offset).unwrap();
                assert_eq!(
                    &hap[at..at + allele.len()],
                    allele.as_bytes(),
                    "{sample} copy {} {record}",
                    copy + 1
                );
                *offset += allele.len() as isize - f[3].len() as isize;
                compared += 1;
            }
        }
    }
    compared
}

/// **Los parámetros llegan a los microsatélites por el camino de
/// ejecución** (hallazgo de la revisión de la entrega 2: las pruebas
/// unitarias los pasaban a mano). Dos poblaciones de 400, una sin
/// endogamia y otra con F = 0,8; un SNV dentro del `(CA)×10` con frecuencia
/// 0,44 en la primera y ninguna fila en la segunda; sesgo de expansión 1 y
/// tope de 14 unidades. Sobre el VCF:
///
/// - Ho/He por población: ≈ 1 sin endogamia y ≈ 0,2 con F = 0,8 (caso
///   límite 36 de punta a punta; muere si la F no llega al sorteo);
/// - el alelo absorbido: ≈ 0,44 de las copias de la primera y ninguna de la
///   segunda (muere si todas las poblaciones usan las frecuencias de una);
/// - ningún alelo más corto que el de la referencia (sesgo 1) y ninguno de
///   más de 14 unidades, que sí se alcanzan (muere si el sesgo o el tope no
///   son los configurados);
/// - y cada haplotipo lleva el alelo del VCF (muere si la F no llega al
///   sorteo que construye las copias).
#[test]
fn microsatellite_parameters_reach_the_alleles_by_population() {
    let dir = workdir("ms_parameters");
    let flank = "TGACTGCATGCTAGCATGCATCGATGCTAGTCAGTC";
    let bases = format!(
        "{flank}G{}T{flank}C{}G{flank}G{}C{flank}",
        "CA".repeat(10),
        "A".repeat(12),
        "AAT".repeat(6)
    );
    assert_eq!(&bases[41..42], "C");
    fs::write(dir.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    fs::write(
        dir.join("sites.tsv"),
        "contig\tposition\tref\talt\tpopulation_id\talt_af\nchr1\t42\tC\tG\tP1\t0.44\n",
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
            size = 400
            [[populations]]
            id = "P2"
            size = 400
            inbreeding = 0.8
            [microsatellites]
            mean_steps = 4.0
            expansion_bias = 1.0
            max_units = 14
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 4);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert_eq!(records.len(), 3, "{records:#?}");
    let (mut ho, mut he) = ([0.0; 2], [0.0; 2]);
    let mut absorbed = [0_u32; 2];
    let mut reached_cap = false;
    for record in &records {
        let f: Vec<&str> = record.split('\t').collect();
        let fields = info(f[7]);
        let unit = fields["RUL"][0].parse::<usize>().unwrap();
        let reference_bases = f[3].len() - 1;
        let alternates: Vec<&str> = f[4].split(',').collect();
        for (alternate, (rb, ruc)) in alternates
            .iter()
            .zip(fields["RB"].iter().zip(&fields["RUC"]))
        {
            let rb: usize = rb.parse().unwrap();
            let ruc: f64 = ruc.parse().unwrap();
            assert!(
                rb >= reference_bases,
                "shorter than the reference: {record}"
            );
            assert!(ruc <= 14.0, "above the cap: {record}");
            assert_eq!(rb, alternate.len() - 1);
            assert_eq!(ruc, rb as f64 / unit as f64);
            reached_cap |= ruc == 14.0;
        }
        let snv = alternates
            .iter()
            .position(|alt| alt.starts_with("GCACAGA"))
            .map(|index| index + 1);
        for population in 0..2 {
            let genotypes: Vec<[usize; 2]> = f[9 + 400 * population..9 + 400 * (population + 1)]
                .iter()
                .map(|gt| {
                    let mut alleles = gt.split('|').map(|a| a.parse::<usize>().unwrap());
                    [alleles.next().unwrap(), alleles.next().unwrap()]
                })
                .collect();
            let mut counts = vec![0.0; alternates.len() + 1];
            for genotype in &genotypes {
                counts[genotype[0]] += 1.0;
                counts[genotype[1]] += 1.0;
                ho[population] += f64::from(u8::from(genotype[0] != genotype[1]));
                if Some(genotype[0]) == snv {
                    absorbed[population] += 1;
                }
                if Some(genotype[1]) == snv {
                    absorbed[population] += 1;
                }
            }
            he[population] += 400.0
                * (1.0
                    - counts
                        .iter()
                        .map(|c: &f64| (c / 800.0).powi(2))
                        .sum::<f64>());
        }
    }
    assert!(reached_cap, "{records:#?}");
    let ratio = [ho[0] / he[0], ho[1] / he[1]];
    assert!((ratio[0] - 1.0).abs() < 0.1, "{ratio:?}");
    assert!((ratio[1] - 0.2).abs() < 0.08, "{ratio:?}");
    assert!(
        (f64::from(absorbed[0]) / 800.0 - 0.44).abs() < 0.06,
        "{absorbed:?}"
    );
    assert_eq!(absorbed[1], 0, "{absorbed:?}");
    assert_eq!(haplotypes_match_the_truth(&out, 2), 800 * 2 * 3);
}

/// **Caso límite 117** (F1-VER-07; decidido por el responsable el
/// 14/11/2026, tras la revisión de la entrega 9). Sin nada suministrado, un
/// alelo de microsatélite y variantes generadas o privadas pegadas a su
/// tracto pueden juntas dar la referencia en una copia. El escenario es el
/// que halló la búsqueda del revisor (caso 9776 de su generador; uno de cada
/// 15 000 escenarios pequeños): 23 bases, triploide, SNP e *indels*
/// generados, privadas y la tirada de `T` como microsatélite. En el registro
/// del microsatélite (`chr1:8`, fundido con lo de su ancla), la copia 3 de
/// `S1` lleva tres loci con alelo y queda como la referencia. Desde la
/// corrección, `alternate_alleles_per_copy` de esa copia baja de 7 a 4, la
/// copia cuenta en `counts.microsatellites.net_null_copies` y no hay
/// `counts.supplied`; la verdad es la de 0.3.0 byte a byte (salvo la
/// versión). Muere si no se restan esos loci o si la copia no se cuenta.
#[test]
fn a_repeat_allele_and_adjacent_variants_that_cancel_count_as_a_null_copy() {
    let dir = workdir("microsatellite_null_copy");
    fs::write(dir.join("ref.fa"), ">chr1\nAAAAAAAAACTTTTTTTCCACCA\n").unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            ploidy = 3
            [reference]
            fasta = "ref.fa"
            [snvs]
            snps = 4
            indels = 3
            max_indel_length = 4
            [[populations]]
            id = "P"
            individual_ids = ["S0", "S1", "S2"]
            frequencies = {{ model = "uniform", min = 0.1, max = 0.9 }}
            [microsatellites]
            mean_steps = 1.0
            min_copies = [5, 3, 3, 3, 3, 3]
            [private]
            snp_mean = 1.0
            indel_mean = 1.0
            max_extra_carriers = 1
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let alternates: Vec<serde_json::Value> = scenario["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|individual| individual["alternate_alleles_per_copy"].clone())
        .collect();
    assert_eq!(
        alternates,
        [
            serde_json::json!([6, 6, 3]),
            serde_json::json!([7, 4, 4]),
            serde_json::json!([4, 6, 2])
        ]
    );
    assert_eq!(scenario["counts"]["microsatellites"]["net_null_copies"], 1);
    assert!(scenario["counts"]["supplied"].is_null());
    let record = vcf_records(&read_gz(&out.join("truth.vcf.gz")))
        .into_iter()
        .find(|record| record.starts_with("chr1\t8\t"))
        .unwrap();
    assert!(record.ends_with("\t5|3|0\t1|4|0\t3|6|2"), "{record}");
    assert_eq!(haplotypes_match_the_truth(&out, 3), 8 * 9);
}
