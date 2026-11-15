//! El fichero chain haplotipo → referencia (entrega 10, F1-VER-09): un juez
//! propio, que lee solo lo publicado (`reference.fa`, el FASTA de
//! haplotipos, la verdad, `scenario.json` y las cadenas), y los casos
//! límite 118 a 123.
//!
//! El juez comprueba: (1) el **formato** de UCSC (cabeceras, sumas, nombres
//! y longitudes contra los dos FASTA, `tStrand` `+`, identificadores
//! seguidos, puntuación = bases alineadas, la principal de cada haplotipo
//! primero y las demás por `tStart`); (2) la **partición**: cada base del
//! haplotipo está como mucho en un bloque; (3) la **reconstrucción**: cada
//! base de bloque es la de la referencia (complementada en `-`) salvo las
//! que explica la verdad (un registro pequeño que lleva esa copia y cubre su
//! posición) o la divergencia, que no pasan en total de
//! `divergence_base_changes`; cada base nueva, explicada por un registro de
//! la copia en su ancla; cada base de la referencia que la principal salta,
//! dentro de un registro de la copia; (4) los **estructurales**: cada
//! inversión de la copia da una cadena `-` sobre su cuerpo, cada duplicación
//! en tándem `CN − 1` cadenas sobre su cuerpo y cada dispersa una sobre su
//! `ORIGIN`, y no hay ninguna cadena más.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use common::{
    SEED, fasta_records, lcg_bases, read_gz, reverse_complement, run_ok, tree, vcf_records,
    with_divergence, workdir, write_duplication_cases,
};

/// Una cadena leída del fichero.
#[derive(Clone, Debug)]
struct Chain {
    score: usize,
    t_name: String,
    t_size: usize,
    t_start: usize,
    t_end: usize,
    q_name: String,
    q_size: usize,
    reverse: bool,
    q_start: usize,
    q_end: usize,
    id: u64,
    /// `(t, q, len)`, con `q` en la hebra de la cadena.
    blocks: Vec<(usize, usize, usize)>,
}

impl Chain {
    /// La base de la referencia (hebra directa) de la posición `q` de la
    /// hebra de la cadena.
    fn forward(&self, q: usize) -> usize {
        if self.reverse { self.q_size - 1 - q } else { q }
    }

    /// El tramo de la referencia que cubre, en hebra directa.
    fn q_span(&self) -> (usize, usize) {
        if self.reverse {
            (self.q_size - self.q_end, self.q_size - self.q_start)
        } else {
            (self.q_start, self.q_end)
        }
    }
}

/// Lee un fichero chain y comprueba su formato: cabecera de 13 campos,
/// líneas de bloque de 3 campos y la última de 1, una línea en blanco tras
/// cada cadena, sumas iguales a los extremos de la cabecera y puntuación
/// igual a las bases alineadas.
fn parse_chains(text: &str) -> Vec<Chain> {
    let mut chains = Vec::new();
    let mut lines = text.lines();
    while let Some(header) = lines.next() {
        let h: Vec<&str> = header.split(' ').collect();
        assert_eq!(h.len(), 13, "{header}");
        assert_eq!(h[0], "chain");
        assert_eq!(h[4], "+", "{header}");
        let number = |i: usize| -> usize { h[i].parse().unwrap() };
        let mut chain = Chain {
            score: number(1),
            t_name: h[2].to_owned(),
            t_size: number(3),
            t_start: number(5),
            t_end: number(6),
            q_name: h[7].to_owned(),
            q_size: number(8),
            reverse: match h[9] {
                "+" => false,
                "-" => true,
                other => panic!("strand {other}"),
            },
            q_start: number(10),
            q_end: number(11),
            id: h[12].parse().unwrap(),
            blocks: Vec::new(),
        };
        let (mut t, mut q) = (chain.t_start, chain.q_start);
        loop {
            let line = lines.next().expect("a block line");
            let f: Vec<usize> = line.split(' ').map(|x| x.parse().unwrap()).collect();
            assert!(f[0] > 0, "{line}");
            chain.blocks.push((t, q, f[0]));
            t += f[0];
            q += f[0];
            match f.len() {
                1 => break,
                3 => {
                    assert!(f[1] + f[2] > 0, "an empty gap: {line}");
                    t += f[1];
                    q += f[2];
                }
                _ => panic!("{line}"),
            }
        }
        assert_eq!(
            lines.next(),
            Some(""),
            "a blank line after chain {}",
            chain.id
        );
        assert_eq!((t, q), (chain.t_end, chain.q_end), "{header}");
        assert!(
            chain.t_end <= chain.t_size && chain.q_end <= chain.q_size,
            "{header}"
        );
        let aligned: usize = chain.blocks.iter().map(|b| b.2).sum();
        assert_eq!(chain.score, aligned, "{header}");
        chains.push(chain);
    }
    chains
}

/// Las secuencias de un FASTA, ya unidas.
fn sequences(path: &Path) -> BTreeMap<String, Vec<u8>> {
    fasta_records(&fs::read_to_string(path).unwrap())
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect()
}

/// Los nombres de los registros de un FASTA, en orden.
fn record_names(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter_map(|line| line.strip_prefix('>'))
        .map(str::to_owned)
        .collect()
}

/// Un registro de la verdad: su tramo en la referencia (base 0, semiabierto),
/// si es pequeño (sin `SVTYPE`), su `INFO` y el alelo de cada copia de cada
/// muestra (`None` si es `*`).
#[derive(Clone, Debug)]
struct Record {
    chrom: String,
    pos: usize,
    reference: String,
    alternates: Vec<String>,
    start: usize,
    end: usize,
    small: bool,
    info: BTreeMap<String, String>,
    alleles: BTreeMap<String, Vec<Option<usize>>>,
}

impl Record {
    /// Si la copia `copy` (de 1 en adelante) de `sample` lleva un alelo
    /// distinto de la referencia (ni 0 ni `*`).
    fn carried(&self, sample: &str, copy: usize) -> bool {
        self.alleles[sample][copy - 1].is_some_and(|a| a > 0)
    }

    /// El primer valor de un campo numérico de `INFO` (con `*`, los demás
    /// son `.`).
    fn info_number(&self, key: &str) -> Option<usize> {
        self.info
            .get(key)
            .map(|v| v.split(',').next().unwrap().parse().unwrap())
    }
}

fn parse_vcf(text: &str) -> Vec<Record> {
    let mut samples: Vec<String> = Vec::new();
    let mut records = Vec::new();
    for line in text.lines() {
        if let Some(header) = line.strip_prefix("#CHROM") {
            samples = header.split('\t').skip(9).map(str::to_owned).collect();
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let info: BTreeMap<String, String> = f[7]
            .split(';')
            .filter(|x| *x != ".")
            .map(|x| match x.split_once('=') {
                Some((k, v)) => (k.to_owned(), v.to_owned()),
                None => (x.to_owned(), String::new()),
            })
            .collect();
        let pos: usize = f[1].parse().unwrap();
        let alternates: Vec<String> = f[4].split(',').map(str::to_owned).collect();
        let star = alternates.iter().position(|a| a == "*").map(|i| i + 1);
        let alleles = samples
            .iter()
            .zip(&f[9..])
            .map(|(sample, gt)| {
                let gt = gt.split(':').next().unwrap();
                let copies = gt
                    .split('|')
                    .map(|a| {
                        let a: usize = a.parse().unwrap();
                        (Some(a) != star).then_some(a)
                    })
                    .collect();
                (sample.clone(), copies)
            })
            .collect();
        let start = pos - 1;
        let end = match info.get("END") {
            Some(end) => end.parse().unwrap(),
            None => start + f[3].len(),
        };
        records.push(Record {
            chrom: f[0].to_owned(),
            pos,
            reference: f[3].to_owned(),
            alternates,
            start,
            end,
            small: !info.contains_key("SVTYPE"),
            info,
            alleles,
        });
    }
    records
}

fn scenario_json(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

fn complement(base: u8) -> u8 {
    reverse_complement(&[base])[0]
}

/// Lo que el juez cuenta, para exigir fixtures saturados.
#[derive(Debug, Default)]
struct Tally {
    haplotypes: usize,
    chains: usize,
    reverse: usize,
    main_mismatches: usize,
    copied_mismatches: usize,
    divergence_mismatches: usize,
    new_bases: usize,
    deleted_bases: usize,
    inversions: usize,
    tandem: usize,
    dispersed: usize,
}

/// **El juez** de las cadenas de un escenario terminado con `chain = true`
/// y `haplotypes = true`. Devuelve sus recuentos.
fn judge(out: &Path) -> Tally {
    let reference = sequences(&out.join("reference.fa"));
    let records = parse_vcf(&read_gz(&out.join("truth.vcf.gz")));
    let document = scenario_json(out);
    let budget = document["counts"]["structural"]["divergence_base_changes"]
        .as_u64()
        .unwrap_or(0) as usize;
    let mut tally = Tally::default();
    for individual in document["individuals"].as_array().unwrap() {
        let id = individual["id"].as_str().unwrap();
        let fasta = out.join("haplotypes").join(format!("{id}.fa"));
        let haplotypes = sequences(&fasta);
        let order = record_names(&fasta);
        let chains = parse_chains(
            &fs::read_to_string(out.join("haplotypes").join(format!("{id}.chain"))).unwrap(),
        );
        for (expected, chain) in (1..).zip(&chains) {
            assert_eq!(chain.id, expected, "ids in file order");
        }
        // (1) Por haplotipo, en el orden del FASTA: la principal primero, en
        // `+` sobre su propia secuencia; las demás por `tStart`.
        let mut position = 0;
        for name in &order {
            let mine: Vec<&Chain> = chains.iter().filter(|c| &c.t_name == name).collect();
            assert!(!mine.is_empty(), "{name}: no chain");
            assert!(
                chains[position..position + mine.len()]
                    .iter()
                    .all(|c| &c.t_name == name),
                "{name}: chains not together in FASTA order"
            );
            position += mine.len();
            let fields: Vec<&str> = name.split('#').collect();
            let (copy, seq): (usize, &str) = (fields[1].parse().unwrap(), fields[2]);
            let bases = &haplotypes[name];
            let main = mine[0];
            assert!(!main.reverse && main.q_name == seq, "{name}: main chain");
            for pair in mine[1..].windows(2) {
                assert!(pair[0].t_start <= pair[1].t_start, "{name}: order");
            }
            for chain in &mine {
                assert_eq!(chain.t_size, bases.len(), "{name}");
                assert_eq!(chain.q_size, reference[&chain.q_name].len(), "{name}");
            }
            tally.haplotypes += 1;
            tally.chains += mine.len();
            tally.reverse += mine.iter().filter(|c| c.reverse).count();
            let carried = |chrom: &str, q: usize, small_only: bool| {
                records.iter().any(|r| {
                    r.chrom == chrom
                        && r.start <= q
                        && q < r.end
                        && (r.small || !small_only)
                        && r.carried(id, copy)
                })
            };
            // (2) Partición y (3) reconstrucción.
            let mut owner: Vec<Option<usize>> = vec![None; bases.len()];
            for (index, chain) in mine.iter().enumerate() {
                let reference = &reference[&chain.q_name];
                for &(t, q, len) in &chain.blocks {
                    for i in 0..len {
                        assert!(owner[t + i].is_none(), "{name}: base {} twice", t + i);
                        owner[t + i] = Some(index);
                        let forward = chain.forward(q + i);
                        let expected = if chain.reverse {
                            complement(reference[forward])
                        } else {
                            reference[forward]
                        };
                        if bases[t + i] == expected {
                            continue;
                        }
                        if index == 0 {
                            assert!(
                                carried(&chain.q_name, forward, true),
                                "{name}: unexplained difference at {} (reference {}:{})",
                                t + i,
                                chain.q_name,
                                forward + 1
                            );
                            tally.main_mismatches += 1;
                        } else if carried(&chain.q_name, forward, true) {
                            tally.copied_mismatches += 1;
                        } else {
                            tally.divergence_mismatches += 1;
                        }
                    }
                }
            }
            // Las bases nuevas, explicadas por un registro de la copia que
            // cubre la última base de la principal antes de ellas.
            let mut main_q: Vec<Option<usize>> = vec![None; bases.len()];
            for &(t, q, len) in &main.blocks {
                for i in 0..len {
                    main_q[t + i] = Some(q + i);
                }
            }
            let mut last_main: Option<usize> = None;
            for t in 0..bases.len() {
                if main_q[t].is_some() {
                    last_main = main_q[t];
                }
                if owner[t].is_none() {
                    let anchor = last_main.unwrap_or_else(|| panic!("{name}: new base {t} first"));
                    assert!(
                        carried(seq, anchor, false),
                        "{name}: unexplained new base at {t} (anchor {seq}:{})",
                        anchor + 1
                    );
                    tally.new_bases += 1;
                }
            }
            // Las bases de la referencia que salta la principal, dentro de un
            // registro de la copia.
            let mut covered = vec![false; main.q_size];
            for &(_, q, len) in &main.blocks {
                covered[q..q + len].iter_mut().for_each(|c| *c = true);
            }
            for (q, covered) in covered.iter().enumerate() {
                if !covered {
                    assert!(
                        carried(seq, q, false),
                        "{name}: reference base {seq}:{} skipped without a record",
                        q + 1
                    );
                    tally.deleted_bases += 1;
                }
            }
            // (4) Los estructurales de la copia y sus cadenas.
            let mut expected = 0;
            for record in records
                .iter()
                .filter(|r| r.chrom == seq && !r.small && r.carried(id, copy))
            {
                let svtype = record.info["SVTYPE"].as_str();
                let symbolic = record.alternates[0].starts_with('<');
                let (body_chrom, body, count, kind) = match svtype {
                    "INV" => {
                        let body = if symbolic {
                            (record.pos, record.end)
                        } else {
                            (record.start, record.end)
                        };
                        tally.inversions += 1;
                        (seq.to_owned(), body, 1, "INV")
                    }
                    "DUP" => {
                        let length = record.info_number("SVLEN").unwrap();
                        let copies = record.info_number("CN").unwrap();
                        tally.tandem += 1;
                        (
                            seq.to_owned(),
                            (record.pos, record.pos + length),
                            copies - 1,
                            "DUP",
                        )
                    }
                    "INS" if record.info.contains_key("ORIGIN") => {
                        let origin = &record.info["ORIGIN"];
                        let (chrom, span) = origin.split_once(':').unwrap();
                        let (from, to) = span.split_once('-').unwrap();
                        let from: usize = from.parse().unwrap();
                        let to: usize = to.parse().unwrap();
                        tally.dispersed += 1;
                        (chrom.to_owned(), (from - 1, to), 1, "DISP")
                    }
                    _ => continue,
                };
                let found = mine[1..]
                    .iter()
                    .filter(|c| {
                        let (from, to) = c.q_span();
                        c.q_name == body_chrom
                            && body.0 <= from
                            && to <= body.1
                            && (kind != "INV" || (c.reverse && (from, to) == body))
                    })
                    .count();
                assert_eq!(
                    found, count,
                    "{name}: {kind} at {seq}:{} has {found} chains, not {count}",
                    record.pos
                );
                expected += count;
            }
            assert_eq!(
                mine.len() - 1,
                expected,
                "{name}: chains without a structural"
            );
        }
        assert_eq!(position, chains.len(), "{id}: chains of unknown haplotypes");
    }
    assert!(
        tally.divergence_mismatches <= budget,
        "{} differences in copied chains not explained (divergence: {budget})",
        tally.divergence_mismatches
    );
    tally
}

/// Escribe `config` en `dir/<name>.toml`, lo ejecuta y devuelve la salida.
fn run_named(dir: &Path, name: &str, config: &str, threads: usize) -> PathBuf {
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, format!("seed = \"{SEED}\"\n{config}")).unwrap();
    let out = dir.join(name);
    run_ok(&path, &out, threads);
    out
}

/// Un escenario al azar con todo: SNV e *indels* generados, microsatélites
/// plantados que deslizan, privadas, tramos de homocigosis y las seis
/// clases de estructural, con duplicaciones invertidas y divergencia
/// (también simbólicas, de más de 1000 pb añadidos).
const EVERYTHING: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 30000 }, { id = "chr2", length = 8000 }]
[snvs]
snps = 300
indels = 80
[[populations]]
id = "A"
size = 3
frequencies = { model = "uniform", min = 0.05, max = 0.6 }
[[populations]]
id = "B"
size = 2
frequencies = { model = "uniform", min = 0.05, max = 0.6 }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "A"
per_mb = 1000
mean_extra_copies = 3.0
[[microsatellites.planted]]
motif = "AC"
per_mb = 1000
mean_extra_copies = 4.0
[private]
snp_mean = 4
indel_mean = 2
[roh]
mean = 1
min_length = 2000
max_length = 6000
[structural.deletions]
mean = 0.6
max_length = 1500
[structural.insertions]
mean = 0.6
max_length = 1500
[structural.inversions]
mean = 0.6
max_length = 1500
[structural.tandem_duplications]
mean = 0.6
max_length = 700
copies = 3
divergence = 0.03
divergence_indel_fraction = 0.3
inverted_fraction = 0.5
[structural.dispersed_duplications]
mean = 0.6
max_length = 1500
divergence = 0.03
divergence_indel_fraction = 0.3
inverted_fraction = 0.5
[output]
haplotypes = true
chain = true
"#;

/// El escenario escrito a mano de las duplicaciones (entrega 6b) con
/// divergencia y dos simbólicas, más una inversión, una deleción y una
/// inserción en lista, SNP de `I1` copia 2 en `chr2` (sin estructurales
/// ahí) y `chain = true`. Devuelve `chr1`.
fn hand_written(dir: &Path) -> Vec<u8> {
    let (chr1, chr2) = write_duplication_cases(dir);
    with_divergence(dir);
    // Una inversión de I1 copia 2 (ancla 3200), una deleción de I2 copia 2
    // (ancla 3500) y una inserción de I1 copia 1 (ancla 3700), con
    // longitudes que cumplen el normalizado de origen.
    let inversion = (150..)
        .find(|n| complement(chr1[3200]) != chr1[3200 + n - 1])
        .unwrap();
    let deletion = (120..).find(|n| chr1[3499] != chr1[3500 + n - 1]).unwrap();
    let list = fs::read_to_string(dir.join("sv.tsv")).unwrap();
    fs::write(
        dir.join("sv.tsv"),
        format!(
            "{list}I1\t2\tchr1\t3200\tINV\t{inversion}\t.\t.\t.\t.\n\
             I2\t2\tchr1\t3500\tDEL\t{deletion}\t.\t.\t.\t.\n\
             I1\t1\tchr1\t3700\tINS\t80\t.\t.\t.\t.\n"
        ),
    )
    .unwrap();
    let changes = fs::read_to_string(dir.join("changes.tsv")).unwrap();
    let snp = |position: usize| {
        let base = chr2[position - 1];
        format!(
            "I1\t2\tchr2\t{position}\t{}\t{}\n",
            base as char,
            if base == b'A' { 'C' } else { 'A' }
        )
    };
    fs::write(
        dir.join("changes.tsv"),
        format!("{changes}{}{}", snp(100), snp(200)),
    )
    .unwrap();
    let config = fs::read_to_string(dir.join("config.toml")).unwrap();
    fs::write(
        dir.join("config.toml"),
        config.replace("haplotypes = true", "haplotypes = true\nchain = true"),
    )
    .unwrap();
    chr1
}

/// **Caso límite 118: el juez con todas las clases de estructural.** En un
/// escenario al azar con todo y en el escrito a mano (deleción, inserción,
/// inversión, duplicaciones en tándem e invertidas de tres copias,
/// dispersas a otra secuencia e invertidas, explícitas y simbólicas, SNP en
/// un ancla), cada fichero cumple el formato, cada base de cada haplotipo
/// está como mucho en un bloque y cada haplotipo se rehace desde la
/// referencia y sus cadenas con solo las diferencias que explica la verdad
/// ([`judge`]). Una copia sin cambios en una secuencia da una sola cadena de
/// un bloque, y una con solo SNP también (los SNP no cortan bloques).
///
/// Fixture saturado: exige cadenas de hebra contraria, diferencias en la
/// principal y en lo copiado, bases nuevas, bases borradas y las tres
/// clases que dan cadenas. Muere si un bloque se corre una base, si la
/// principal sigue a través de una inversión, si las coordenadas van en base
/// 1, si `tSize` es la longitud de la referencia o si un SNP corta un
/// bloque.
#[test]
fn every_haplotype_is_rebuilt_from_the_reference_and_its_chains() {
    let dir = workdir("chain_judge");
    let mut total = Tally::default();
    for seed in [
        "5eed00000000000000000000000000000000000000000000000000000000f001",
        "0000000000000000000000000000000000000000000000000000000000000118",
    ] {
        let path = dir.join(format!("{}.toml", &seed[60..]));
        fs::write(&path, format!("seed = \"{seed}\"\n{EVERYTHING}")).unwrap();
        let out = dir.join(&seed[60..]);
        run_ok(&path, &out, 4);
        let tally = judge(&out);
        total.reverse += tally.reverse;
        total.main_mismatches += tally.main_mismatches;
        total.copied_mismatches += tally.copied_mismatches;
        total.new_bases += tally.new_bases;
        total.deleted_bases += tally.deleted_bases;
        total.inversions += tally.inversions;
        total.tandem += tally.tandem;
        total.dispersed += tally.dispersed;
        total.divergence_mismatches += tally.divergence_mismatches;
    }
    assert!(
        total.reverse >= 15
            && total.main_mismatches >= 1000
            && total.copied_mismatches >= 15
            && total.new_bases >= 5000
            && total.deleted_bases >= 10000
            && total.inversions >= 5
            && total.tandem >= 5
            && total.dispersed >= 5
            && total.divergence_mismatches >= 100,
        "fixture not saturated: {total:?}"
    );
    let hand = dir.join("hand");
    fs::create_dir(&hand).unwrap();
    hand_written(&hand);
    let out = hand.join("out");
    run_ok(&hand.join("config.toml"), &out, 2);
    let tally = judge(&out);
    assert_eq!(
        (tally.inversions, tally.tandem, tally.dispersed),
        (1, 3, 3),
        "{tally:?}"
    );
    // Sin cambios en chr2: una cadena de un bloque. Con dos SNP: también, y
    // las dos bases son las únicas distintas.
    let i2 = parse_chains(&fs::read_to_string(out.join("haplotypes/I2.chain")).unwrap());
    let plain: Vec<&Chain> = i2.iter().filter(|c| c.t_name == "I2#1#chr2").collect();
    assert_eq!(plain.len(), 1);
    assert_eq!(plain[0].blocks, [(0, 0, 2000)]);
    let i1 = parse_chains(&fs::read_to_string(out.join("haplotypes/I1.chain")).unwrap());
    let snps: Vec<&Chain> = i1.iter().filter(|c| c.t_name == "I1#2#chr2").collect();
    assert_eq!(snps.len(), 1);
    assert_eq!(snps[0].blocks, [(0, 0, 2000)]);
    let haplotype = &sequences(&out.join("haplotypes/I1.fa"))["I1#2#chr2"];
    let reference = &sequences(&out.join("reference.fa"))["chr2"];
    let differences: Vec<usize> = (0..2000)
        .filter(|&i| haplotype[i] != reference[i])
        .collect();
    assert_eq!(differences, [99, 199]);
}

/// **Caso límite 119: hebra contraria.** La inversión de `I1` copia 2 (ancla
/// 3200) da una cadena `-` cuya consulta cuenta sobre la complementaria
/// inversa: `qStart = qSize − fin` y `qEnd = qSize − inicio`, con su cuerpo
/// `[3200, 3200 + n)` en base 0; la primera base del tramo invertido en el
/// haplotipo es la complementaria de la última del cuerpo en la referencia.
/// La duplicación en tándem invertida de la misma copia (cuerpo 2001..2080)
/// da dos cadenas `-` con `qStart` 1920 y `qEnd` 2000 en una `chr1` de 4000.
/// Muere si las cadenas `-` llevan coordenadas de la hebra directa, si van
/// una base desplazadas (`qSize − fin − 1`) o si una inversión sale en `+`.
#[test]
fn minus_strand_chains_count_on_the_reverse_complement() {
    let dir = workdir("chain_minus_strand");
    let chr1 = hand_written(&dir);
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let chains = parse_chains(&fs::read_to_string(out.join("haplotypes/I1.chain")).unwrap());
    let haplotype = &sequences(&out.join("haplotypes/I1.fa"))["I1#2#chr1"];
    let mine: Vec<&Chain> = chains.iter().filter(|c| c.t_name == "I1#2#chr1").collect();
    let n = (150..)
        .find(|n| complement(chr1[3200]) != chr1[3200 + n - 1])
        .unwrap();
    let inversion: Vec<&&Chain> = mine
        .iter()
        .filter(|c| c.q_span() == (3200, 3200 + n))
        .collect();
    assert_eq!(inversion.len(), 1, "{mine:#?}");
    let inversion = inversion[0];
    assert!(inversion.reverse);
    assert_eq!(
        (inversion.q_start, inversion.q_end, inversion.q_size),
        (4000 - 3200 - n, 4000 - 3200, 4000)
    );
    assert_eq!(inversion.blocks.len(), 1);
    assert_eq!(haplotype[inversion.t_start], complement(chr1[3200 + n - 1]));
    let tandem: Vec<&&Chain> = mine
        .iter()
        .filter(|c| c.reverse && (c.q_start, c.q_end) == (1920, 2000))
        .collect();
    assert_eq!(tandem.len(), 2, "{mine:#?}");
}

/// **Caso límite 120: las copias de una duplicación apuntan al mismo
/// origen.** Sin divergencia: la duplicación en tándem invertida de tres
/// copias de `I1` copia 2 da dos cadenas `-` sobre su cuerpo, 2001..2080, y
/// el cuerpo original sigue en la principal; la dispersa de `I1` copia 1 de
/// `chr1:1001-1100` a `chr2` da una cadena `+` con `qName` `chr1` en el
/// haplotipo de `chr2`, y su SNP de 1050 (que se copia) sale como la misma
/// diferencia en la principal de `chr1` y en esa cadena; la dispersa
/// invertida de `I2` copia 1 de `chr1:501-580` da una cadena `-` sobre ese
/// origen. Muere si la repetición de una dispersa apunta a su destino, si
/// las de tándem se corren por lo añadido, si se olvida la hebra de una
/// dispersa invertida o si la dispersa lleva el `qName` del destino.
#[test]
fn the_copies_of_a_duplication_point_to_the_same_origin() {
    let dir = workdir("chain_same_origin");
    let (chr1, _) = write_duplication_cases(&dir);
    let config = fs::read_to_string(dir.join("config.toml")).unwrap();
    fs::write(
        dir.join("config.toml"),
        config.replace("haplotypes = true", "haplotypes = true\nchain = true"),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    judge(&out);
    let i1 = parse_chains(&fs::read_to_string(out.join("haplotypes/I1.chain")).unwrap());
    let i1_fa = sequences(&out.join("haplotypes/I1.fa"));
    // La de tándem invertida: el cuerpo, en base 0, es [2000, 2080).
    let tandem: Vec<&Chain> = i1.iter().filter(|c| c.t_name == "I1#2#chr1").collect();
    let main = tandem[0];
    let covers = |chain: &Chain, q: usize| {
        chain
            .blocks
            .iter()
            .any(|&(_, start, len)| (start..start + len).contains(&q))
    };
    assert!((2000..2080).all(|q| covers(main, q)));
    let added: Vec<&&Chain> = tandem[1..]
        .iter()
        .filter(|c| c.q_name == "chr1" && c.reverse && c.q_span() == (2000, 2080))
        .collect();
    assert_eq!(added.len(), 2, "{tandem:#?}");
    // Las dos repeticiones van delante del cuerpo original, tras el ancla.
    let anchor_t = main
        .blocks
        .iter()
        .find(|&&(_, q, len)| (q..q + len).contains(&1999))
        .map(|&(t, q, _)| t + (1999 - q))
        .unwrap();
    assert_eq!(added[0].t_start, anchor_t + 1);
    assert_eq!(added[1].t_start, anchor_t + 81);
    // La dispersa a chr2: su origen es [1000, 1100) de chr1.
    let dispersed: Vec<&Chain> = i1
        .iter()
        .filter(|c| c.t_name == "I1#1#chr2" && c.q_name == "chr1")
        .collect();
    assert_eq!(dispersed.len(), 1);
    assert!(!dispersed[0].reverse);
    let (from, to) = dispersed[0].q_span();
    // La última base del origen lleva un SNP de la copia que se anula: el
    // origen copiado acaba en la 1100 con la base de la referencia.
    assert_eq!((from, to), (1000, 1100));
    let copied = &i1_fa["I1#1#chr2"][dispersed[0].t_start..dispersed[0].t_end];
    let original = &i1_fa["I1#1#chr1"];
    let differences: Vec<usize> = (0..100).filter(|&i| copied[i] != chr1[1000 + i]).collect();
    assert_eq!(differences, [49]);
    let chr1_main = i1.iter().find(|c| c.t_name == "I1#1#chr1").unwrap();
    let t_1049 = chr1_main
        .blocks
        .iter()
        .find(|&&(_, q, len)| (q..q + len).contains(&1049))
        .map(|&(t, q, _)| t + (1049 - q))
        .unwrap();
    assert_eq!(original[t_1049], copied[49]);
    assert_ne!(original[t_1049], chr1[1049]);
    // La dispersa invertida de I2 copia 1: origen [500, 580), hebra `-`.
    let i2 = parse_chains(&fs::read_to_string(out.join("haplotypes/I2.chain")).unwrap());
    let inverted: Vec<&Chain> = i2
        .iter()
        .filter(|c| c.t_name == "I2#1#chr1" && c.reverse)
        .collect();
    assert_eq!(inverted.len(), 1);
    assert_eq!(inverted[0].q_span(), (500, 580));
}

/// `bcftools` y `tabix` han de ser exactamente la 1.24.
fn check_bcftools() {
    let output = Command::new("bcftools").arg("--version").output().unwrap();
    let text = String::from_utf8(output.stdout).unwrap();
    assert!(
        text.starts_with("bcftools 1.24\n") && text.contains("htslib 1.24"),
        "bcftools 1.24 is required: {text}"
    );
}

/// **Los huecos de los *indels*, comparados con `bcftools norm`** (F1-VER-09,
/// caso límite 121): para cada registro de *indel* puro que da `bcftools norm
/// -m -any` sobre la verdad y cada copia que lo lleva sin otro registro suyo
/// a menos de 30 bases (que podría frenar el hueco), la cadena principal de
/// esa copia tiene su hueco exactamente ahí: un bloque acaba en el ancla y
/// el siguiente salta lo borrado o lo insertado. Se dejan fuera los
/// registros de varios microsatélites que la copia lleva cambiados más de
/// uno (`reference_rb` da las bases de cada tracto en la referencia; sin
/// ella, todos los de varios microsatélites): la verdad y `norm` dan su
/// combinación y la cadena alinea cada cambio por separado (F1-VER-09,
/// cambios que se combinan). Devuelve los comprobados:
/// individuo, copia y `POS` normalizada.
fn left_aligned_gaps(
    out: &Path,
    samples: &[&str],
    ploidy: usize,
    reference_rb: &dyn Fn(&Record) -> Option<Vec<usize>>,
) -> Vec<(String, usize, usize)> {
    let normalized = Command::new("bcftools")
        .args(["norm", "-m", "-any", "-f"])
        .arg(out.join("reference.fa"))
        .arg(out.join("truth.vcf.gz"))
        .output()
        .unwrap();
    assert!(
        normalized.status.success(),
        "{}",
        String::from_utf8_lossy(&normalized.stderr)
    );
    let split = parse_vcf(&String::from_utf8(normalized.stdout).unwrap());
    let truth = parse_vcf(&read_gz(&out.join("truth.vcf.gz")));
    let mut checked = Vec::new();
    for id in samples {
        let chains =
            parse_chains(&fs::read_to_string(out.join(format!("haplotypes/{id}.chain"))).unwrap());
        for copy in 1..=ploidy {
            for record in split.iter().filter(|r| r.carried(id, copy)) {
                let (reference, alternate) = (&record.reference, &record.alternates[0]);
                let pure = reference.len() != alternate.len()
                    && (reference.len() == 1 || alternate.len() == 1)
                    && reference.as_bytes()[0] == alternate.as_bytes()[0]
                    && !alternate.starts_with('<');
                if !pure {
                    continue;
                }
                let anchor = record.pos - 1;
                let near = truth
                    .iter()
                    .filter(|r| {
                        r.carried(id, copy)
                            && r.end + 30 > anchor
                            && r.start < anchor + 30 + reference.len()
                    })
                    .count();
                // Un registro con varios microsatélites (`RN` mayor que 1)
                // que la copia lleva cambiados más de uno: `norm` da su
                // combinación, y la cadena alinea cada cambio por separado
                // (F1-VER-09). Cuántos cambió se sabe comparando el `RB` de
                // su alelo con el de la referencia, que da `reference_rb`;
                // si no lo da, el registro se deja fuera.
                let fused = truth.iter().any(|r| {
                    let several = r
                        .info
                        .get("RN")
                        .is_some_and(|rn| rn.split(',').any(|n| n != "1"));
                    if !(r.carried(id, copy) && r.start <= anchor && anchor < r.end && several) {
                        return false;
                    }
                    let Some(reference) = reference_rb(r) else {
                        return true;
                    };
                    let allele = r.alleles[*id][copy - 1].unwrap();
                    let rb: Vec<usize> = r.info["RB"]
                        .split(',')
                        .map(|x| x.parse().unwrap())
                        .collect();
                    let tracts = reference.len();
                    let changed = (0..tracts)
                        .filter(|i| rb[(allele - 1) * tracts + i] != reference[*i])
                        .count();
                    changed > 1
                });
                if near != 1 || fused {
                    continue;
                }
                let main = chains
                    .iter()
                    .find(|c| c.t_name == format!("{id}#{copy}#{}", record.chrom))
                    .unwrap();
                let block = main
                    .blocks
                    .iter()
                    .position(|&(_, q, len)| q + len == anchor + 1)
                    .unwrap_or_else(|| panic!("{id}#{copy}: no block ends at {}", record.pos));
                let (t, q, len) = main.blocks[block];
                let (next_t, next_q, _) = main.blocks[block + 1];
                assert_eq!(
                    (next_t - (t + len), next_q - (q + len)),
                    (alternate.len() - 1, reference.len() - 1),
                    "{id}#{copy}: gap at {}:{}",
                    record.chrom,
                    record.pos
                );
                checked.push(((*id).to_owned(), copy, record.pos));
            }
        }
    }
    checked
}

/// **Caso límite 121: alineamiento a la izquierda, como `bcftools norm`.**
/// Con microsatélites que deslizan y genotipos de la forma 2 sin normalizar
/// en tiradas (`1003 AA>A` en el `GAAAAT` de 1000, y `2006 C>CC` al final de
/// una tira de 6 C, por debajo del umbral de la detección: una inserción
/// pequeña corriente), cada hueco comprobado por [`left_aligned_gaps`] está
/// donde lo pone `bcftools norm`. En el `GAAAAT`, el hueco es la segunda
/// base. Fixture saturado: exige 100 huecos de microsatélite y los cinco de
/// la forma 2 (dos deleciones y tres inserciones) comprobados. Muere si el
/// hueco no se corre, y si no se corren las inserciones puras. Que un cambio
/// anterior de la copia frene el hueco no se ejercita aquí (el filtro de 30
/// bases deja fuera justo esos casos): lo cubren las pruebas unitarias de
/// `chain`. Que un microsatélite que la copia lleva como la referencia
/// **no** lo frene, y que el hueco salga del tracto, lo cubre
/// [`a_repeat_carried_as_the_reference_does_not_stop_the_gap`].
#[test]
fn indels_in_runs_align_left_like_bcftools_norm() {
    check_bcftools();
    let dir = workdir("chain_left_alignment");
    let mut chr1 = lcg_bases(20000, 121);
    // Microsatélites cada 250 bases a partir de la 3000, que deslizan.
    for (index, at) in (3000..19500).step_by(250).enumerate() {
        let body = if index % 2 == 0 {
            b"AC".repeat(10)
        } else {
            b"A".repeat(12)
        };
        chr1[at - 1] = b'T';
        chr1[at..at + body.len()].copy_from_slice(&body);
        chr1[at + body.len()] = b'G';
    }
    // `GAAAAT` en 1000..1005 (base 1) y una tira de 6 C en 2001..2006, por
    // debajo de las 8 copias que pide la detección de un homopolímero: la
    // inserción que la alarga es una inserción pequeña corriente, no el
    // alelo de un microsatélite (hallazgo de la revisión de la entrega 10:
    // con 8 C caía en un microsatélite y nada ejercitaba el corrimiento de
    // una inserción corriente).
    chr1[999..1005].copy_from_slice(b"GAAAAT");
    chr1[1999..2008].copy_from_slice(b"TCCCCCCGA");
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&chr1)),
    )
    .unwrap();
    fs::write(
        dir.join("gt.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=20000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tI1\tI2\n\
         chr1\t1003\t.\tAA\tA\t.\tPASS\t.\tGT\t1|0\t0|1\n\
         chr1\t2006\t.\tC\tCC\t.\tPASS\t.\tGT\t0|1\t1|1\n",
    )
    .unwrap();
    let config = r#"
[reference]
fasta = "ref.fa"
[snvs]
genotypes = "gt.vcf"
[[populations]]
id = "P"
individual_ids = ["I1", "I2"]
[microsatellites]
mean_steps = 1.5
[output]
haplotypes = true
chain = true
"#;
    let out = run_named(&dir, "run", config, 1);
    judge(&out);
    let truth = parse_vcf(&read_gz(&out.join("truth.vcf.gz")));
    let (mut repeat_checked, mut supplied_checked) = (0, 0);
    for (_, _, pos) in left_aligned_gaps(&out, &["I1", "I2"], 2, &|_| None) {
        let anchor = pos - 1;
        let repeat = truth
            .iter()
            .any(|r| r.info.contains_key("RUS") && r.start <= anchor && anchor < r.end);
        if pos == 1000 || pos == 2000 {
            supplied_checked += 1;
        } else if repeat {
            repeat_checked += 1;
        }
    }
    assert!(
        repeat_checked >= 100 && supplied_checked == 5,
        "fixture not saturated: {repeat_checked} {supplied_checked}"
    );
    // El `4 AA>A` de I1 copia 1: el hueco es la segunda base (base 0, 1000).
    let chains = parse_chains(&fs::read_to_string(out.join("haplotypes/I1.chain")).unwrap());
    let main = chains.iter().find(|c| c.t_name == "I1#1#chr1").unwrap();
    assert!(main.blocks.iter().any(|&(_, q, len)| q + len == 1000));
    assert!(main.blocks.iter().any(|&(_, q, _)| q == 1001));
}

/// **Caso límite 122, el chain:** con `chain = true`, todo lo demás sale
/// idéntico byte a byte (también las lecturas), salvo `scenario.json`, que
/// solo gana `parameters.chain`; sin la clave no hay fichero ni clave. Con
/// `haplotypes = false`, el chain se escribe igual, solo, en `haplotypes/`;
/// con `--no-reads`, también. El fichero sale idéntico con 1 y 8 hilos.
/// Muere si no se escribe con `--no-reads` o sin `haplotypes`, si la clave
/// se publica siempre o si cambia algún otro byte.
#[test]
fn the_chain_changes_no_other_byte_and_needs_no_reads() {
    let dir = workdir("chain_identity");
    let with_reads = EVERYTHING.replace(
        "[output]",
        "[reads]\ncoverage = 3\n[reads.stutter]\nstep_weights = [0.1, 0.2, 0.5, 0.2]\n[output]",
    );
    let without = with_reads.replace("chain = true\n", "");
    assert_ne!(without, with_reads);
    let with = tree(&run_named(&dir, "with", &with_reads, 1));
    assert_eq!(with, tree(&run_named(&dir, "with8", &with_reads, 8)));
    let plain = tree(&run_named(&dir, "without", &without, 8));
    assert!(
        !plain
            .keys()
            .any(|p| p.extension().is_some_and(|e| e == "chain"))
    );
    for (path, bytes) in &plain {
        if path != Path::new("scenario.json") {
            assert!(with[path] == *bytes, "{}", path.display());
        }
    }
    assert_eq!(with.len(), plain.len() + 5);
    let mut published: serde_json::Value =
        serde_json::from_slice(&with[Path::new("scenario.json")]).unwrap();
    let absent: serde_json::Value =
        serde_json::from_slice(&plain[Path::new("scenario.json")]).unwrap();
    assert!(absent["parameters"].get("chain").is_none());
    assert_eq!(published["parameters"]["chain"], serde_json::json!(true));
    published["parameters"]
        .as_object_mut()
        .unwrap()
        .remove("chain");
    assert_eq!(published, absent);
    // Solo el chain, sin haplotipos y sin lecturas.
    let alone = with_reads.replace("haplotypes = true", "haplotypes = false");
    let path = dir.join("alone.toml");
    fs::write(&path, format!("seed = \"{SEED}\"\n{alone}")).unwrap();
    let out = dir.join("alone");
    let result = common::gps(&[
        "run",
        path.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--no-reads",
        "--threads",
        "2",
    ]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let alone = tree(&out);
    assert!(!out.join("reads").exists());
    let chains: Vec<&PathBuf> = alone
        .keys()
        .filter(|p| p.starts_with("haplotypes"))
        .collect();
    assert_eq!(chains.len(), 5);
    for path in chains {
        assert_eq!(path.extension().unwrap(), "chain");
        assert!(alone[path] == with[path], "{}", path.display());
    }
}

/// **Caso límite 123: divergencia y bordes de una cadena.** En el escenario
/// escrito a mano con divergencia (tasa 0,05, un 30 % de *indels* en las
/// dispersas; dos simbólicas, cuya divergencia no expresa la verdad), el
/// juez rehace cada haplotipo con las diferencias de divergencia dentro de
/// los bloques de las repeticiones añadidas; lo que inserta la divergencia
/// queda fuera de todo bloque y lo que borra es un hueco de la consulta
/// dentro de su cadena. Ninguna cadena empieza ni acaba en hueco (lo
/// exige el formato: su primer y su último bloque son los extremos de la
/// cabecera). Fixture saturado: exige diferencias de divergencia y huecos de
/// los dos lados en cadenas añadidas. Muere si los bloques no se desplazan
/// tras un *indel* de divergencia, si una cadena empieza con un hueco o si
/// falta la cadena de una duplicación simbólica con divergencia.
#[test]
fn divergence_stays_inside_the_chain_of_its_repeat() {
    let dir = workdir("chain_divergence");
    hand_written(&dir);
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let tally = judge(&out);
    let document = scenario_json(&out);
    let structural = &document["counts"]["structural"];
    assert!(
        structural["divergence_indels"].as_u64().unwrap() >= 5,
        "{structural}"
    );
    assert!(
        structural["symbolic_duplications_with_divergence"]
            .as_u64()
            .unwrap()
            >= 2,
        "{structural}"
    );
    assert!(tally.divergence_mismatches >= 30, "{tally:?}");
    let (mut t_gaps, mut q_gaps) = (0, 0);
    for id in ["I1", "I2"] {
        let chains =
            parse_chains(&fs::read_to_string(out.join(format!("haplotypes/{id}.chain"))).unwrap());
        let mut main_name = String::new();
        for chain in &chains {
            if chain.t_name != main_name {
                main_name = chain.t_name.clone();
                continue;
            }
            for pair in chain.blocks.windows(2) {
                let (t, q, len) = pair[0];
                let (next_t, next_q, _) = pair[1];
                t_gaps += usize::from(next_t > t + len);
                q_gaps += usize::from(next_q > q + len);
            }
        }
    }
    assert!(t_gaps >= 5 && q_gaps >= 5, "{t_gaps} {q_gaps}");
}

/// **Caso límite 121, compuestos** (hallazgo medio de la revisión de la
/// entrega 10). En un compuesto como `(AAG)×6 G×10`, la tirada de `G`
/// empieza en la última base de la primera: una copia que lleva el primer
/// microsatélite como la referencia y una `G` menos en el segundo tiene el
/// hueco en esa última `G` del `(AAG)`, que es donde lo pone `bcftools
/// norm`. Antes, el alelo de referencia del primer microsatélite contaba como
/// «el cambio anterior de la copia» y frenaba el hueco una base a la derecha.
/// Cuarenta individuos haploides, compuestos de cuatro clases cada 300
/// bases; cada hueco comprobado por [`left_aligned_gaps`]. Fixture saturado:
/// exige 300 huecos que salen de su tracto hacia el anterior; medido: 750
/// de 1894 comprobados.
/// Muere si el alelo de referencia de un microsatélite frena el hueco y si
/// el alineamiento de un microsatélite no sale de su tracto.
#[test]
fn a_repeat_carried_as_the_reference_does_not_stop_the_gap() {
    check_bcftools();
    let dir = workdir("chain_compound_repeats");
    let mut chr1 = lcg_bases(30000, 1210);
    let compounds: [(&[u8], usize, u8); 4] = [
        (b"AAG", 6, b'G'),
        (b"CA", 8, b'A'),
        (b"ATT", 6, b'T'),
        (b"GC", 8, b'C'),
    ];
    // El inicio de la segunda tirada de cada compuesto (base 0).
    let mut junctions = Vec::new();
    for (index, at) in (300..29500).step_by(300).enumerate() {
        let (motif, units, base) = compounds[index % 4];
        let mut body = motif.repeat(units);
        let junction = at + body.len();
        body.extend(std::iter::repeat_n(base, 10));
        // Flancos que no siguen ninguna de las dos tiradas.
        chr1[at - 1] = if motif[motif.len() - 1] == b'T' {
            b'C'
        } else {
            b'T'
        };
        chr1[at..at + body.len()].copy_from_slice(&body);
        chr1[at + body.len()] = if base == b'C' { b'A' } else { b'C' };
        junctions.push(junction);
    }
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&chr1)),
    )
    .unwrap();
    let config = r#"
ploidy = 1
[reference]
fasta = "ref.fa"
[[populations]]
id = "P"
size = 40
[microsatellites]
mean_steps = 0.7
[output]
haplotypes = true
chain = true
"#;
    let out = run_named(&dir, "run", config, 2);
    judge(&out);
    let samples: Vec<String> = (1..=40).map(|i| format!("P_{i:02}")).collect();
    let samples: Vec<&str> = samples.iter().map(String::as_str).collect();
    // Las bases de cada tracto en la referencia: el primero se queda la base
    // que comparten, y el segundo, las 10 de detrás (F1-SSR-01, tractos que
    // se pisan).
    let tracts: BTreeMap<usize, Vec<usize>> = (300..29500)
        .step_by(300)
        .enumerate()
        .map(|(index, at)| {
            let (motif, units, _) = compounds[index % 4];
            (at, vec![motif.len() * units, 10])
        })
        .collect();
    let checked = left_aligned_gaps(&out, &samples, 1, &|record| {
        tracts.get(&record.pos).cloned()
    });
    // Un hueco sale de su tracto si su primera base queda antes de la
    // segunda tirada del compuesto, a menos de una unidad de ella.
    let crossed = checked
        .iter()
        .filter(|(_, _, pos)| junctions.iter().any(|&j| *pos < j && j <= pos + 3))
        .count();
    assert!(
        crossed >= 300,
        "fixture not saturated: {crossed} of {}",
        checked.len()
    );
}

/// **Ningún bloque de longitud 0** (revisión de la versión 0.5.0: la guarda
/// que lo impide no la fijaba ninguna prueba). Los genotipos de la forma 2
/// `30 T>TCC` y `31 TA>A` (una deleción escrita sin ancla) en la copia de
/// `S2` ponen dos bases nuevas y borran la siguiente sin ninguna base entre
/// medias: un solo hueco con las dos cosas, `30 2 1`. Sin la guarda, la
/// cadena llevaba un bloque de tamaño 0 entre los dos huecos (`30 2 0`,
/// `0 0 1`), que el formato no admite. No se pasa el juez entero: la verdad
/// funde los dos cambios en `31 T>CC` y la cadena los muestra uno a uno (la
/// deuda anotada en F1-VER-09), así que las bases nuevas quedan fuera del
/// registro.
#[test]
fn an_insertion_right_before_a_deletion_gives_no_empty_block() {
    let dir = workdir("chain_no_empty_block");
    fs::write(
        dir.join("ref.fa"),
        ">chr1\nCGTCCAACAGGGCCTATTTTTCTATCAGTTTAGAATTAAGCATCCAATCCTTGGTCCAGGTCGCGGACGCAGG\n",
    )
    .unwrap();
    fs::write(
        dir.join("gt.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         chr1\t30\t.\tT\tTCC\t.\t.\t.\tGT\t0\t1\n\
         chr1\t31\t.\tTA\tA\t.\t.\t.\tGT\t0\t1\n",
    )
    .unwrap();
    let config = r#"
ploidy = 1
[reference]
fasta = "ref.fa"
[snvs]
genotypes = "gt.vcf"
[[populations]]
id = "P"
individual_ids = ["S1", "S2"]
[output]
haplotypes = true
chain = true
"#;
    let out = run_named(&dir, "run", config, 1);
    let text = fs::read_to_string(out.join("haplotypes/S2.chain")).unwrap();
    parse_chains(&text);
    assert_eq!(
        text,
        "chain 72 S2#1#chr1 74 + 0 74 chr1 73 + 0 73 1\n30 2 1\n42\n\n"
    );
    assert_eq!(
        vcf_records(&read_gz(&out.join("truth.vcf.gz"))),
        ["chr1\t31\t.\tT\tCC\t.\tPASS\t.\tGT\t0\t1"]
    );
}
