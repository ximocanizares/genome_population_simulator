//! Utilidades de las pruebas de los cruces (versión 3, entrega 26).
//!
//! Los oráculos son de las pruebas, no de gps: la lectura de `ancestry.tsv`
//! y su forma (V3-VAL-03), la reconstrucción de una copia a partir de la
//! verdad y la referencia, y los grupos de herencia calculados desde los
//! registros suministrados ([`groups_of`]).

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use super::{fasta_records, lcg_bases, read_gz, vcf_records};

pub const ANCESTRY_HEADER: &str = "individual\tcopy\tsequence\tstart\tend\tparent\tparent_copy";

/// Una fila de `ancestry.tsv`: el tramo `start..=end` (base 1) de la copia
/// `copy` de `individual` en `sequence` viene de la copia `parent_copy` de
/// `parent`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tract {
    pub individual: String,
    pub copy: usize,
    pub sequence: String,
    pub start: usize,
    pub end: usize,
    pub parent: String,
    pub parent_copy: usize,
}

/// Las filas de `ancestry.tsv` de una salida, tras su cabecera.
pub fn read_ancestry(out: &Path) -> Vec<Tract> {
    let text = fs::read_to_string(out.join("ancestry.tsv")).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(ANCESTRY_HEADER));
    lines
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(f.len(), 7, "{line}");
            Tract {
                individual: f[0].to_owned(),
                copy: f[1].parse().unwrap(),
                sequence: f[2].to_owned(),
                start: f[3].parse().unwrap(),
                end: f[4].parse().unwrap(),
                parent: f[5].to_owned(),
                parent_copy: f[6].parse().unwrap(),
            }
        })
        .collect()
}

/// **Tramos bien formados** (V3-VAL-03, como dice V3-VER-03): los
/// individuos de `individuals` aparecen en ese orden, cada uno en un bloque;
/// dentro, la copia 1 y la 2; en cada copia, las secuencias de `sequences`
/// en su orden, cada una cubierta entera desde la base 1, en orden, sin
/// huecos ni solapes; dos tramos seguidos se diferencian en `parent` o en
/// `parent_copy`; el origen es uno de los parentales que da `parents` para
/// el individuo, y su copia, 1 o 2.
pub fn check_tracts(
    tracts: &[Tract],
    sequences: &[(&str, usize)],
    individuals: &[String],
    parents: impl Fn(&str) -> [String; 2],
) {
    let mut rows = tracts.iter().peekable();
    for individual in individuals {
        let allowed = parents(individual);
        for copy in 1..=2 {
            for (sequence, length) in sequences {
                let mut expected_start = 1;
                let mut previous: Option<&Tract> = None;
                while let Some(row) = rows.peek() {
                    if &row.individual != individual
                        || row.copy != copy
                        || row.sequence != *sequence
                    {
                        break;
                    }
                    let row = rows.next().unwrap();
                    assert_eq!(row.start, expected_start, "{row:?}");
                    assert!(row.end >= row.start && row.end <= *length, "{row:?}");
                    assert!(allowed.contains(&row.parent), "{row:?} {allowed:?}");
                    assert!((1..=2).contains(&row.parent_copy), "{row:?}");
                    if let Some(previous) = previous {
                        assert!(
                            (&previous.parent, previous.parent_copy)
                                != (&row.parent, row.parent_copy),
                            "{previous:?} {row:?}"
                        );
                    }
                    expected_start = row.end + 1;
                    previous = Some(row);
                }
                assert_eq!(
                    expected_start,
                    length + 1,
                    "{individual} copy {copy} {sequence} is not covered"
                );
            }
        }
    }
    assert!(rows.next().is_none(), "rows after the last individual");
}

/// Escribe un FASTA de una línea por secuencia.
pub fn write_reference(path: &Path, sequences: &[(String, Vec<u8>)]) {
    let mut text = String::new();
    for (name, bases) in sequences {
        text.push_str(&format!(">{name}\n{}\n", String::from_utf8_lossy(bases)));
    }
    fs::write(path, text).unwrap();
}

/// Un registro suministrado: secuencia, posición base 1, `REF`, `ALT`
/// (separados por comas) y un `GT` por muestra.
pub type Supplied = (String, usize, String, String, Vec<String>);

/// Escribe un VCF de genotipos faseados (forma 2).
pub fn write_genotypes(
    path: &Path,
    contigs: &[(String, usize)],
    samples: &[&str],
    records: &[Supplied],
) {
    let mut text = String::from("##fileformat=VCFv4.2\n");
    for (name, length) in contigs {
        text.push_str(&format!("##contig=<ID={name},length={length}>\n"));
    }
    text.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for sample in samples {
        text.push('\t');
        text.push_str(sample);
    }
    text.push('\n');
    for (seq, pos, reference, alternate, genotypes) in records {
        text.push_str(&format!(
            "{seq}\t{pos}\t.\t{reference}\t{alternate}\t.\tPASS\t.\tGT\t{}\n",
            genotypes.join("\t")
        ));
    }
    fs::write(path, text).unwrap();
}

/// La primera unidad del fixture saturado: sobre `GGATCTCAGG`, la deleción
/// `3 ATC>A` y, en la 6, el SNP `T>C` y la inserción sin normalizar `T>TCT`,
/// que con la deleción da la referencia (el caso de `a_deletion_and_the_
/// insertion_that_undoes_it_are_fused` en `src/vcf.rs`): el escritor funde
/// los dos registros contiguos en uno. Sus tramos en bruto ya se tocan.
const UNIT: &[u8] = b"GGATCTCAGG";
/// La segunda unidad: sobre `GATCTCTCAG`, el SNP `4 C>G` en una copia y la
/// inserción sin normalizar `7 T>TCT` en la otra, que se alinea en la 2
/// (`2 A>ATC`). En bruto no se tocan (quedan la 5 y la 6 en medio): solo
/// los tramos alineados de `locus_spans` los unen en un grupo de la 2 a la
/// 7, y la verdad los funde en `4 C>CTC,G`. Un grupo sacado de los `REF` en
/// bruto dejaría cortar entre los dos (revisión de la entrega 26, medio 1).
const ALIGNED_UNIT: &[u8] = b"GATCTCTCAG";
/// Unidades seguidas de cada clase, y bases de la cola.
const UNITS: usize = 300;
const ALIGNED_UNITS: usize = 500;
const TAIL: usize = 2000;

/// Las secuencias del fixture saturado: una primera sin loci y la de los
/// loci detrás, para que un grupo de herencia tomado de la secuencia que no
/// es caiga (revisión de la entrega 26, medio 2).
pub const SATURATED_SEQUENCES: [(&str, usize); 2] = [("chr1", 3000), ("chr2", 10_000)];

/// **El fixture saturado** de V3-VAL-02, V3-VAL-04 y V3-VAL-13. `chr1`, de
/// 3 kb, no tiene loci. `chr2`, de 10 kb (un Morgan con la tasa de 10⁻⁴),
/// lleva 300 unidades de [`UNIT`] (grupos de la 3 a la 6), 500 de
/// [`ALIGNED_UNIT`] (grupos de la 2 a la 7, por la alineación) y una cola de
/// 2000 bases con un SNP en cada una, un solo grupo de tramos que se tocan
/// que llega a la última base. Los dos parentales, `P1_1` y `P2_1`, son
/// heterocigotos en todo: en cada unidad de [`UNIT`], `P1_1` lleva en su
/// copia 1 la deleción y la inserción (que se anulan) y en la 2 el SNP;
/// `P2_1`, el SNP en la 1 y la deleción en la 2. En cada una de
/// [`ALIGNED_UNIT`], `P1_1` lleva la inserción en la 1 y el SNP en la 2, y
/// `P2_1` al revés. Un corte dentro de un grupo que no se desplace da una
/// copia con un cambio de un lado y otro del otro: un alelo que ningún
/// parental tiene, y con él un registro nuevo. Escribe `ref.fa` y
/// `genotypes.vcf` en `dir` y devuelve el principio de la configuración
/// (semilla, referencia, `[snvs]` y las dos poblaciones).
pub fn saturated(dir: &Path) -> String {
    let empty = lcg_bases(SATURATED_SEQUENCES[0].1, 29);
    let mut bases = UNIT.repeat(UNITS);
    bases.extend_from_slice(&ALIGNED_UNIT.repeat(ALIGNED_UNITS));
    let tail = lcg_bases(TAIL, 17);
    bases.extend_from_slice(&tail);
    assert_eq!(bases.len(), SATURATED_SEQUENCES[1].1);
    let mut records: Vec<Supplied> = Vec::new();
    let mut push = |pos: usize, reference: &str, alternate: &str, genotypes: [&str; 2]| {
        records.push((
            "chr2".into(),
            pos,
            reference.into(),
            alternate.into(),
            genotypes.iter().map(|g| (*g).to_owned()).collect(),
        ));
    };
    for unit in 0..UNITS {
        let offset = unit * UNIT.len();
        push(offset + 3, "ATC", "A", ["1|0", "0|1"]);
        push(offset + 6, "T", "C,TCT", ["2|1", "1|0"]);
    }
    for unit in 0..ALIGNED_UNITS {
        let offset = UNITS * UNIT.len() + unit * ALIGNED_UNIT.len();
        push(offset + 4, "C", "G", ["0|1", "1|0"]);
        push(offset + 7, "T", "TCT", ["1|0", "0|1"]);
    }
    let start = UNITS * UNIT.len() + ALIGNED_UNITS * ALIGNED_UNIT.len();
    for (index, base) in tail.iter().enumerate() {
        let alternate = b"ACGT".iter().find(|b| *b != base).unwrap();
        let first = index % 2;
        let second = (index / 2) % 2;
        push(
            start + index + 1,
            &(*base as char).to_string(),
            &(*alternate as char).to_string(),
            [
                &format!("{first}|{}", 1 - first),
                &format!("{second}|{}", 1 - second),
            ],
        );
    }
    write_reference(
        &dir.join("ref.fa"),
        &[("chr1".into(), empty), ("chr2".into(), bases)],
    );
    write_genotypes(
        &dir.join("genotypes.vcf"),
        &SATURATED_SEQUENCES.map(|(name, length)| (name.to_owned(), length)),
        &["P1_1", "P2_1"],
        &records,
    );
    format!(
        "seed = \"{}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\ngenotypes = \
         \"genotypes.vcf\"\n[[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \
         \"P2\"\nsize = 1\n",
        super::SEED
    )
}

/// Los cruces del fixture saturado, todos de `P1_1` × `P2_1` con la tasa
/// más alta: una F1 (`X`) y una F2 (`Y`) de la entrega 26, y de la 27 un
/// BC1 (`Z`), un BC3 (`W`), una RIL F5 (`R`), un DH (`D`), una F2 con los
/// parentales purificados (`I`) y un DH purificado con `P1_1` dos veces
/// (`J`).
pub const SATURATED_CROSSES: &str = "[[crosses]]\nid = \"X\"\ndesign = \"f1\"\nparents = \
     [\"P1_1\", \"P2_1\"]\nsize = 8\nrecombination_rate = 1e-4\n[[crosses]]\nid = \"Y\"\ndesign \
     = \"f2\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = 8\nrecombination_rate = 1e-4\n\
     [[crosses]]\nid = \"Z\"\ndesign = \"backcross\"\nparents = [\"P1_1\", \"P2_1\"]\nsize = 8\n\
     recombination_rate = 1e-4\n[[crosses]]\nid = \"W\"\ndesign = \"backcross\"\nbackcrosses = \
     3\nparents = [\"P1_1\", \"P2_1\"]\nsize = 4\nrecombination_rate = 1e-4\n[[crosses]]\nid = \
     \"R\"\ndesign = \"ril\"\ngeneration = 5\nparents = [\"P1_1\", \"P2_1\"]\nsize = 6\n\
     recombination_rate = 1e-4\n[[crosses]]\nid = \"D\"\ndesign = \"dh\"\nparents = [\"P1_1\", \
     \"P2_1\"]\nsize = 6\nrecombination_rate = 1e-4\n[[crosses]]\nid = \"I\"\ndesign = \"f2\"\n\
     inbred_parents = true\nparents = [\"P1_1\", \"P2_1\"]\nsize = 4\nrecombination_rate = 1e-4\n\
     [[crosses]]\nid = \"J\"\ndesign = \"dh\"\ninbred_parents = true\nparents = [\"P1_1\", \
     \"P1_1\"]\nsize = 3\nrecombination_rate = 1e-4\n";

/// Los individuos de los cruces del fixture saturado, en orden.
pub fn saturated_members() -> Vec<String> {
    let numbered =
        |id: &str, size: usize| (1..=size).map(|n| format!("{id}_{n}")).collect::<Vec<_>>();
    let mut members: Vec<String> = numbered("X", 8);
    for (id, size, purified) in [
        ("Y", 8, false),
        ("Z", 8, false),
        ("W", 4, false),
        ("R", 6, false),
        ("D", 6, false),
        ("I", 4, true),
        ("J", 3, true),
    ] {
        if purified {
            members.push(format!("{id}_A"));
            members.push(format!("{id}_B"));
        }
        members.push(format!("{id}_F1"));
        members.extend(numbered(id, size));
    }
    members
}

/// Los parentales del cruce de un individuo del fixture saturado, A y B: los
/// originales, o los purificados de su cruce; y el de cada purificado, el
/// original del que viene (V3-VER-03 y cuestión 7).
pub fn saturated_parents(id: &str) -> [String; 2] {
    match id {
        "I_A" | "J_A" | "J_B" => ["P1_1".into(), "P1_1".into()],
        "I_B" => ["P2_1".into(), "P2_1".into()],
        _ if id.starts_with("I_") || id.starts_with("J_") => {
            let cross = &id[..1];
            [format!("{cross}_A"), format!("{cross}_B")]
        }
        _ => ["P1_1".into(), "P2_1".into()],
    }
}

/// Los tríos escritos del fixture saturado (V3-VAL-04), hijo, padre y
/// madre: cada F1 y cada planta F1 frente a sus parentales del cruce, cada
/// F2 frente a su planta (autofecundación: el mismo padre y madre), cada
/// BC1 frente a A y su planta F1, y cada purificado frente a su parental
/// original dos veces (un doble haploide es un gameto suyo duplicado). En
/// el BC3, la RIL y los DH no hay trío escrito: sus plantas intermedias no
/// se publican, y un DH es un gameto de la F1 duplicado.
pub fn saturated_trios() -> Vec<(String, String, String)> {
    let trio =
        |child: String, father: &str, mother: &str| (child, father.to_owned(), mother.to_owned());
    let mut trios: Vec<(String, String, String)> = (1..=8)
        .map(|n| trio(format!("X_{n}"), "P1_1", "P2_1"))
        .collect();
    trios.push(trio("Y_F1".into(), "P1_1", "P2_1"));
    trios.extend((1..=8).map(|n| trio(format!("Y_{n}"), "Y_F1", "Y_F1")));
    trios.push(trio("Z_F1".into(), "P1_1", "P2_1"));
    trios.extend((1..=8).map(|n| trio(format!("Z_{n}"), "P1_1", "Z_F1")));
    trios.push(trio("I_A".into(), "P1_1", "P1_1"));
    trios.push(trio("I_B".into(), "P2_1", "P2_1"));
    trios.push(trio("I_F1".into(), "I_A", "I_B"));
    trios.extend((1..=4).map(|n| trio(format!("I_{n}"), "I_F1", "I_F1")));
    trios.push(trio("J_A".into(), "P1_1", "P1_1"));
    trios.push(trio("J_B".into(), "P1_1", "P1_1"));
    trios.push(trio("J_F1".into(), "J_A", "J_B"));
    trios
}

/// **Un fixture de marcadores**: `count` secuencias cortas de `length`
/// bases, `s00`, `s01`…, con un SNP en la primera base de cada una en que A
/// (`P1_1`) es homocigoto de la referencia y B (`P2_1`), del alternativo.
/// Con una tasa baja, la copia con que empieza cada gameto lo decide todo,
/// y cada secuencia es una muestra independiente. Escribe `ref.fa` y
/// `genotypes.vcf` en `dir` y devuelve la configuración, con `crosses`
/// detrás de las poblaciones.
pub fn marker_fixture(dir: &Path, count: usize, length: usize, crosses: &str) -> String {
    let mut sequences = Vec::new();
    let mut records: Vec<Supplied> = Vec::new();
    for index in 0..count {
        let name = format!("s{index:02}");
        let bases = lcg_bases(length, 1000 + index as u64);
        let alternate = b"ACGT".iter().find(|b| **b != bases[0]).unwrap();
        records.push((
            name.clone(),
            1,
            (bases[0] as char).to_string(),
            (*alternate as char).to_string(),
            vec!["0|0".into(), "1|1".into()],
        ));
        sequences.push((name, bases));
    }
    write_reference(&dir.join("ref.fa"), &sequences);
    let contigs: Vec<(String, usize)> = sequences
        .iter()
        .map(|(n, b)| (n.clone(), b.len()))
        .collect();
    write_genotypes(
        &dir.join("genotypes.vcf"),
        &contigs,
        &["P1_1", "P2_1"],
        &records,
    );
    format!(
        "seed = \"{}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\ngenotypes = \
         \"genotypes.vcf\"\n[[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \
         \"P2\"\nsize = 1\n{crosses}",
        super::SEED
    )
}

/// Un cruce de `P1_1` × `P2_1` con el diseño `design`, `size`
/// descendientes, la recombinación `recombination` (una línea entera, la
/// tasa o el mapa) y las claves de `more`.
pub fn cross(id: &str, design: &str, size: usize, recombination: &str, more: &str) -> String {
    format!(
        "[[crosses]]\nid = \"{id}\"\ndesign = \"{design}\"\nparents = [\"P1_1\", \"P2_1\"]\n\
         size = {size}\n{recombination}\n{more}"
    )
}

/// **Los bordes en que cambia `parent`** en las copias de `tracts` que
/// elige `keep`, por copia y secuencia: las bases de comienzo de los
/// tramos cuyo `parent` no es el del anterior. Con parentales homocigotos
/// distintos y una planta F1 cuyas copias vienen enteras de A y de B, cada
/// uno es un entrecruzamiento de la meiosis de la planta F1 (en una F2 o un
/// DH); los de las meiosis de la purificación o entre las dos copias de un
/// parental no cambian `parent`.
pub fn parent_borders(tracts: &[Tract], keep: impl Fn(&Tract) -> bool) -> Vec<Vec<usize>> {
    let mut copies: BTreeMap<(String, usize, String), Vec<&Tract>> = BTreeMap::new();
    for tract in tracts.iter().filter(|t| keep(t)) {
        copies
            .entry((tract.individual.clone(), tract.copy, tract.sequence.clone()))
            .or_default()
            .push(tract);
    }
    copies
        .values()
        .map(|rows| {
            rows.windows(2)
                .filter(|pair| pair[0].parent != pair[1].parent)
                .map(|pair| pair[1].start)
                .collect()
        })
        .collect()
}

/// El estadístico de Kolmogorov-Smirnov de `positions` frente a la
/// distribución acumulada `cdf`.
pub fn kolmogorov_smirnov(positions: &mut [f64], cdf: impl Fn(f64) -> f64) -> f64 {
    positions.sort_by(f64::total_cmp);
    let m = positions.len() as f64;
    positions
        .iter()
        .enumerate()
        .map(|(i, x)| {
            let cdf = cdf(*x);
            (cdf - i as f64 / m)
                .abs()
                .max(((i + 1) as f64 / m - cdf).abs())
        })
        .fold(0.0, f64::max)
}

/// La media, el índice de dispersión (varianza entre media) y el
/// estadístico de Kolmogorov-Smirnov de las posiciones frente a la uniforme
/// discreta entre 1 y `gaps`, y el número de posiciones.
pub fn crossover_statistics(borders: &[Vec<usize>], gaps: usize) -> (f64, f64, f64, usize) {
    let n = borders.len() as f64;
    let counts: Vec<f64> = borders.iter().map(|b| b.len() as f64).collect();
    let mean = counts.iter().sum::<f64>() / n;
    let variance = counts.iter().map(|c| (c - mean).powi(2)).sum::<f64>() / (n - 1.0);
    // El hueco de un borde que empieza en la base `b` es `b − 1`.
    let mut positions: Vec<f64> = borders.iter().flatten().map(|b| (b - 1) as f64).collect();
    let count = positions.len();
    let ks = kolmogorov_smirnov(&mut positions, |x| x / gaps as f64);
    (mean, variance / mean, ks, count)
}

/// **Los grupos de herencia, calculados por la prueba** (V3-VAL-13): el
/// tramo de cada registro suministrado (su `REF` desde donde lo alinea a la
/// izquierda `bcftools norm`, alelo por alelo), unidos cuando se pisan o se
/// tocan; en base 1 y cerrados, por secuencia. Basta para el fixture
/// saturado, cuyos cambios por copia no se combinan más a la izquierda que
/// cada uno (los de la copia 1 de `P1_1` en [`UNIT`] se anulan, y en
/// [`ALIGNED_UNIT`] cada copia lleva un solo cambio).
pub fn groups_of(
    records: &[Supplied],
    reference: &BTreeMap<String, Vec<u8>>,
) -> BTreeMap<String, Vec<(usize, usize)>> {
    let mut spans: Vec<(String, usize, usize)> = Vec::new();
    for (seq, pos, reference_allele, alternates, _) in records {
        let bases = &reference[seq];
        let end = pos + reference_allele.len() - 1;
        let start = alternates
            .split(',')
            .map(|alternate| left_aligned(bases, *pos, reference_allele, alternate))
            .min()
            .unwrap();
        spans.push((seq.clone(), start, end));
    }
    spans.sort();
    let mut groups: BTreeMap<String, Vec<(usize, usize)>> = BTreeMap::new();
    for (seq, start, end) in spans {
        let list = groups.entry(seq).or_default();
        match list.last_mut() {
            Some(last) if start <= last.1 + 1 => last.1 = last.1.max(end),
            _ => list.push((start, end)),
        }
    }
    groups
}

/// Dónde empieza (base 1) el registro `pos REF>ALT` alineado a la izquierda:
/// mientras los dos alelos acaban en la misma base se quita, y si uno se
/// vacía se antepone la base anterior; después se quita el prefijo común
/// mientras los dos conserven dos bases.
fn left_aligned(bases: &[u8], pos: usize, reference: &str, alternate: &str) -> usize {
    let (mut pos, mut r, mut a) = (
        pos,
        reference.as_bytes().to_vec(),
        alternate.as_bytes().to_vec(),
    );
    loop {
        if !r.is_empty() && !a.is_empty() && r.last() == a.last() {
            r.pop();
            a.pop();
        }
        if r.is_empty() || a.is_empty() {
            pos -= 1;
            let base = bases[pos - 1];
            r.insert(0, base);
            a.insert(0, base);
            continue;
        }
        if r.last() != a.last() {
            break;
        }
    }
    while r.len() >= 2 && a.len() >= 2 && r[0] == a[0] {
        r.remove(0);
        a.remove(0);
        pos += 1;
    }
    pos
}

/// Los registros suministrados del fixture saturado, leídos de su VCF.
pub fn read_supplied(path: &Path) -> Vec<Supplied> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            (
                f[0].to_owned(),
                f[1].parse().unwrap(),
                f[3].to_owned(),
                f[4].to_owned(),
                f[9..].iter().map(|g| (*g).to_owned()).collect(),
            )
        })
        .collect()
}

/// La verdad de una salida: los nombres de las muestras y los registros,
/// cada uno partido en sus columnas.
pub fn read_truth_columns(out: &Path) -> (Vec<String>, Vec<Vec<String>>) {
    let text = read_gz(&out.join("truth.vcf.gz"));
    let samples = text
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .unwrap()
        .split('\t')
        .skip(9)
        .map(str::to_owned)
        .collect();
    let records = vcf_records(&text)
        .iter()
        .map(|record| record.split('\t').map(str::to_owned).collect())
        .collect();
    (samples, records)
}

/// Los alelos de un `GT` faseado.
pub fn alleles(genotype: &str) -> Vec<usize> {
    genotype.split('|').map(|a| a.parse().unwrap()).collect()
}

/// Las secuencias de la referencia de una salida, ya unidas.
pub fn reference_of(out: &Path) -> BTreeMap<String, Vec<u8>> {
    fasta_records(&fs::read_to_string(out.join("reference.fa")).unwrap())
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect()
}

/// **Una copia reconstruida por la prueba**: la referencia de `sequence`
/// con, en cada registro de la verdad de esa secuencia, el alelo que dé
/// `allele` para ese registro (0 es `REF`). Los registros de una copia no se
/// pisan; se aplican de derecha a izquierda.
pub fn rebuild(
    reference: &[u8],
    records: &[Vec<String>],
    sequence: &str,
    allele: impl Fn(&[String]) -> usize,
) -> Vec<u8> {
    let mut bases = reference.to_vec();
    for record in records.iter().rev().filter(|r| r[0] == sequence) {
        let index = allele(record);
        if index == 0 {
            continue;
        }
        let pos: usize = record[1].parse::<usize>().unwrap() - 1;
        let reference_allele = record[3].as_bytes();
        let alternate = record[4].split(',').nth(index - 1).unwrap().as_bytes();
        assert_eq!(&bases[pos..pos + reference_allele.len()], reference_allele);
        bases.splice(pos..pos + reference_allele.len(), alternate.iter().copied());
    }
    bases
}
