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

/// Las secuencias de [`inherited_fixture`].
pub const INHERITED_SEQUENCES: [(&str, usize); 2] = [("chr1", 7000), ("chr2", 5000)];

/// **Estructurales y microsatélites heredados, escritos a mano** (entrega
/// 28), en `dir`: `ref.fa`, los cambios por copia (`changes.tsv`) y la
/// lista de estructurales (`sv.tsv`) de dos parentales, `P1_1` y `P2_1`.
/// Las cuatro copias parentales llevan SNP propios cada 40 bases, para que
/// se distingan. Además (posiciones en base 1):
///
/// - **deleciones** que se solapan entre copias (`P1_1` copia 1 borra
///   501..800; `P2_1` copia 1, 701..850; `P2_1` en las dos, 4501..4900, cuya
///   ancla cae dentro de un microsatélite), un SNP que la primera anula en
///   su copia y otras conservan (600), uno en su ancla (500), y deleciones
///   pequeñas que cruzan su borde (798) o se llevan el ancla de otro
///   estructural (2999), para el alelo `*`;
/// - una **inversión** en las dos copias de `P1_1` (1301..1500) con un
///   microsatélite dentro;
/// - una **duplicación en tándem distinta en cada copia** de `P1_1`
///   (2001..2080, tres copias, con un SNP dentro solo en la copia 1), con un
///   microsatélite en el cuerpo;
/// - **la misma duplicación** en tres copias (2501..2600);
/// - una **inserción** en una sola copia (tras la 3000);
/// - una **dispersa** de `chr1:3501-3700` a `chr2`, tras la 500, en las dos
///   copias de `P1_1`. Las cuatro copias parentales llevan una deleción
///   pequeña que cruza el principio del origen (3499) y un SNP en su última
///   base (3700): `P1_1` los tiene anulados, `P2_1` no. Como el origen y el
///   destino están en secuencias distintas, muchos descendientes llevan la
///   dispersa con el origen de `P2_1`, o el origen de `P1_1` sin la
///   dispersa;
/// - una dispersa **invertida** de `chr2:1001-1100` a `chr2`, tras la 3000.
///
/// Con `symbolic`, además, estructurales de más de 1000 pb (deleción,
/// inversión, dispersa y duplicación en tándem) y divergencia en las
/// dispersas. Devuelve el principio de la configuración, con
/// `[microsatellites]` (con deslizamiento) y `[structural]`.
pub fn inherited_fixture(dir: &Path, symbolic: bool) -> String {
    let mut chr1 = lcg_bases(INHERITED_SEQUENCES[0].1, 281);
    let mut chr2 = lcg_bases(INHERITED_SEQUENCES[1].1, 282);
    let put = |bases: &mut [u8], at: usize, text: &[u8]| {
        bases[at - 1..at - 1 + text.len()].copy_from_slice(text);
    };
    // Los microsatélites, con flancos que no los alargan.
    let mut protected: Vec<(usize, usize)> = Vec::new();
    for (at, unit, copies) in [
        (1001, &b"CA"[..], 12),
        (1401, b"AC", 10),
        (2051, b"CAG", 8),
        (4491, b"AG", 10),
    ] {
        let tract = unit.repeat(copies);
        let end = at + tract.len();
        put(&mut chr1, at - 3, b"TTT");
        put(&mut chr1, at, &tract);
        put(&mut chr1, end, b"TTT");
        protected.push((at - 3, end + 2));
    }
    // El ancla de cada estructural y la última base de su cuerpo (o la que
    // da la última insertada) difieren: están normalizados.
    for (anchor, last) in [(500, 800), (700, 850), (2000, 2080), (2500, 2600)] {
        put(&mut chr1, anchor, b"A");
        put(&mut chr1, last, b"C");
    }
    put(&mut chr1, 4900, b"C");
    put(&mut chr1, 1301, b"A");
    put(&mut chr1, 1500, b"C");
    put(&mut chr1, 3000, b"T");
    put(&mut chr1, 6200, b"A");
    put(&mut chr1, 6800, b"C");
    put(&mut chr2, 500, b"A");
    put(&mut chr1, 3700, b"G");
    put(&mut chr2, 3000, b"C");
    put(&mut chr2, 1001, b"A");
    put(&mut chr2, 1500, b"A");
    put(&mut chr2, 2700, b"C");
    put(&mut chr2, 3500, b"A");
    put(&mut chr1, 6100, b"G");
    put(&mut chr2, 3701, b"A");
    put(&mut chr2, 4800, b"C");
    // Las deleciones pequeñas, también normalizadas: `(ancla, borradas)`.
    let small_deletions = [(798, 4), (2999, 3), (3499, 3)];
    for (anchor, deleted) in small_deletions {
        put(&mut chr1, anchor, b"A");
        put(&mut chr1, anchor + deleted, b"T");
    }
    write_reference(
        &dir.join("ref.fa"),
        &[("chr1".into(), chr1.clone()), ("chr2".into(), chr2.clone())],
    );
    let copies = [("P1_1", 1), ("P1_1", 2), ("P2_1", 1), ("P2_1", 2)];
    let mut changes = String::from("individual\tcopy\tcontig\tposition\tref\talt\n");
    let mut change = |copy: usize, contig: &str, at: usize, reference: &[u8], alternate: &[u8]| {
        let (individual, copy) = copies[copy];
        changes.push_str(&format!(
            "{individual}\t{copy}\t{contig}\t{at}\t{}\t{}\n",
            String::from_utf8_lossy(reference),
            String::from_utf8_lossy(alternate)
        ));
    };
    let hand_written = [
        (500, &[0][..]),
        (600, &[0, 1, 2]),
        (1450, &[0, 2]),
        (2040, &[0]),
        (3600, &[0]),
        (3620, &[2, 3]),
        (3700, &[0, 1, 2]),
    ];
    for (at, carriers) in hand_written {
        for copy in carriers {
            let base = [super::snp_base(&chr1, at)];
            change(*copy, "chr1", at, &chr1[at - 1..at], &base);
        }
    }
    for ((anchor, deleted), carriers) in
        small_deletions
            .into_iter()
            .zip([&[3][..], &[0], &[0, 1, 2, 3]])
    {
        let reference = &chr1[anchor - 1..anchor + deleted];
        for copy in carriers {
            change(*copy, "chr1", anchor, reference, &reference[..1]);
        }
    }
    // Lo que el fondo de SNP no toca: los tractos, las duplicaciones en
    // tándem (la de 2501 es la misma en tres copias) y lo de arriba.
    protected.extend([(1998, 2082), (2498, 2602), (2997, 3004), (3497, 3504)]);
    protected.extend([(796, 804), (498, 502)]);
    protected.extend(hand_written.map(|(at, _)| (at - 1, at + 1)));
    for (contig, bases) in [("chr1", &chr1), ("chr2", &chr2)] {
        for (index, at) in (20..bases.len()).step_by(40).enumerate() {
            if contig == "chr1" && protected.iter().any(|(a, b)| (*a..=*b).contains(&at)) {
                continue;
            }
            let base = [super::snp_base(bases, at)];
            change(index % 4, contig, at, &bases[at - 1..at], &base);
        }
    }
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    let mut list = String::from(
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\tsource_contig\t\
         source_position\torientation\n\
         P1_1\t1\tchr1\t500\tDEL\t300\t.\t.\t.\t.\n\
         P2_1\t1\tchr1\t700\tDEL\t150\t.\t.\t.\t.\n\
         P1_1\t1\tchr1\t1300\tINV\t200\t.\t.\t.\t.\n\
         P1_1\t2\tchr1\t1300\tINV\t200\t.\t.\t.\t.\n\
         P1_1\t1\tchr1\t2000\tDUP\t80\t3\t.\t.\t.\n\
         P1_1\t2\tchr1\t2000\tDUP\t80\t3\t.\t.\t.\n\
         P1_1\t1\tchr1\t2500\tDUP\t100\t.\t.\t.\t.\n\
         P1_1\t2\tchr1\t2500\tDUP\t100\t.\t.\t.\t.\n\
         P2_1\t1\tchr1\t2500\tDUP\t100\t.\t.\t.\t.\n\
         P2_1\t2\tchr1\t3000\tINS\t70\t.\t.\t.\t.\n\
         P2_1\t1\tchr1\t4500\tDEL\t400\t.\t.\t.\t.\n\
         P2_1\t2\tchr1\t4500\tDEL\t400\t.\t.\t.\t.\n\
         P1_1\t1\tchr2\t500\tDISP\t200\t.\tchr1\t3501\t+\n\
         P1_1\t2\tchr2\t500\tDISP\t200\t.\tchr1\t3501\t+\n\
         P2_1\t1\tchr2\t3000\tDISP\t100\t.\tchr2\t1001\t-\n",
    );
    let mut classes = String::new();
    if symbolic {
        list.push_str(
            "P2_1\t1\tchr2\t1500\tDEL\t1200\t.\t.\t.\t.\n\
             P2_1\t2\tchr2\t1500\tDEL\t1200\t.\t.\t.\t.\n\
             P1_1\t2\tchr2\t3500\tDISP\t1100\t.\tchr1\t5001\t.\n\
             P2_1\t2\tchr2\t3700\tINV\t1100\t.\t.\t.\t.\n\
             P1_1\t1\tchr1\t6200\tDUP\t600\t3\t.\t.\t.\n",
        );
        classes.push_str(
            "[structural.dispersed_duplications]\nmean = 0.0\ndivergence = 0.05\n\
             divergence_indel_fraction = 0.3\n",
        );
    }
    fs::write(dir.join("sv.tsv"), list).unwrap();
    format!(
        "seed = \"{}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\nchanges = \"changes.tsv\"\n\
         [[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n\
         [microsatellites]\nmean_steps = 1.5\n[structural]\nlist = \"sv.tsv\"\n{classes}",
        super::SEED
    )
}

/// Los cruces de [`inherited_fixture`]: los cinco diseños, a un Morgan por
/// cada 10 kb, una F2 con los parentales purificados (`I`) y una F1 sin
/// recombinación (`Z`), cuyas copias son copias parentales enteras.
pub fn inherited_crosses() -> String {
    let rate = "recombination_rate = 1e-4";
    [
        cross("X", "f1", 4, rate, ""),
        cross("F", "f2", 12, rate, ""),
        cross("B", "backcross", 5, rate, "backcrosses = 2\n"),
        cross("R", "ril", 6, rate, "generation = 4\n"),
        cross("D", "dh", 6, rate, ""),
        cross("I", "f2", 5, rate, "inbred_parents = true\n"),
        cross("Z", "f1", 6, "recombination_rate = 0.0", ""),
    ]
    .concat()
}

/// **La identidad de los descendientes con estructurales y microsatélites**
/// (V3-VAL-01), sin mirar nada que calcule gps para ellos: cada copia de
/// cada individuo de un cruce, en su FASTA de haplotipos, es la unión de
/// los trozos de los haplotipos parentales que da `ancestry.tsv`, y en cada
/// registro de la verdad lleva el alelo de la copia parental del tramo que
/// contiene su `POS`, también `*`. Dónde cae un borde en el haplotipo de un
/// parental sale de los registros de ese parental que empiezan antes: cada
/// uno alarga o acorta la copia en la diferencia entre `ALT` y `REF`, o en
/// lo que dicen `SVLEN` y `CN` en los simbólicos. Devuelve cuántos bordes de
/// tramo vio.
pub fn check_inherited_copies(out: &Path) -> usize {
    let (samples, records) = read_truth_columns(out);
    let column = |id: &str| 9 + samples.iter().position(|s| s == id).unwrap();
    let reference = reference_of(out);
    let mut haplotypes: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    for sample in &samples {
        let text = fs::read_to_string(out.join(format!("haplotypes/{sample}.fa"))).unwrap();
        for (name, lines) in fasta_records(&text) {
            haplotypes.insert(name, lines.concat().into_bytes());
        }
    }
    // Cuánto alarga un registro la copia que lleva el alelo `allele`.
    let growth = |record: &[String], allele: usize| -> isize {
        if allele == 0 {
            return 0;
        }
        let alternate = record[4].split(',').nth(allele - 1).unwrap();
        let info = |key: &str| -> isize {
            let field = record[7].split(';').find_map(|f| f.strip_prefix(key));
            field.unwrap().split(',').next().unwrap().parse().unwrap()
        };
        match alternate {
            "*" | "<INV>" => 0,
            "<DEL>" => -info("SVLEN="),
            "<INS>" => info("SVLEN="),
            "<DUP:TANDEM>" => info("SVLEN=") * (info("CN=") - 1),
            bases => bases.len() as isize - record[3].len() as isize,
        }
    };
    // La posición en el haplotipo de una copia parental de la base
    // `at` (base 0) de la referencia, un borde de tramo.
    let position = |parent: &str, copy: usize, sequence: &str, at: usize| -> usize {
        let column = column(parent);
        let shift: isize = records
            .iter()
            .filter(|r| r[0] == sequence && r[1].parse::<usize>().unwrap() <= at)
            .map(|r| growth(r, alleles(&r[column])[copy - 1]))
            .sum();
        at.checked_add_signed(shift).unwrap()
    };
    let mut copies: BTreeMap<(String, usize, String), Vec<Tract>> = BTreeMap::new();
    for tract in read_ancestry(out) {
        copies
            .entry((tract.individual.clone(), tract.copy, tract.sequence.clone()))
            .or_default()
            .push(tract);
    }
    let mut borders = 0;
    for ((individual, copy, sequence), tracts) in &copies {
        let mut expected: Vec<u8> = Vec::new();
        for tract in tracts {
            let (parent, parent_copy) = (tract.parent.as_str(), tract.parent_copy);
            let whole = &haplotypes[&format!("{parent}#{parent_copy}#{sequence}")];
            let end = position(parent, parent_copy, sequence, tract.end);
            if tract.end == reference[sequence].len() {
                assert_eq!(end, whole.len(), "{parent} copy {parent_copy} {sequence}");
            }
            let start = position(parent, parent_copy, sequence, tract.start - 1);
            expected.extend_from_slice(&whole[start..end]);
        }
        borders += tracts.len() - 1;
        let written = &haplotypes[&format!("{individual}#{copy}#{sequence}")];
        let difference = written.iter().zip(&expected).position(|(a, b)| a != b);
        assert!(
            written == &expected,
            "{individual} copy {copy} {sequence}: {} bases, expected {}, first difference at \
             {difference:?}",
            written.len(),
            expected.len()
        );
        for record in records.iter().filter(|r| r[0] == *sequence) {
            let at: usize = record[1].parse().unwrap();
            let tract = tracts
                .iter()
                .find(|t| t.start <= at && at <= t.end)
                .unwrap();
            assert_eq!(
                alleles(&record[column(individual)])[copy - 1],
                alleles(&record[column(&tract.parent)])[tract.parent_copy - 1],
                "{individual} copy {copy} {}",
                record[..8].join("\t")
            );
        }
    }
    borders
}

/// **Un escenario sorteado denso** (entrega 28) con todo lo que se hereda:
/// matriz de SNP e *indels* con lo que se funde, variantes privadas, tramos
/// de homocigosis, microsatélites plantados que deslizan y estructurales al
/// azar de las cinco clases, explícitos, con divergencia e invertidas. Dos
/// poblaciones de dos individuos (`P1_1`, `P1_2`, `P2_1`, `P2_2`) y la
/// semilla `seed` (una cifra hexadecimal). Devuelve el principio de la
/// configuración.
pub fn dense_inherited(seed: char) -> String {
    let population = |id: &str| {
        format!(
            "[[populations]]\nid = \"{id}\"\nsize = 2\nfrequencies = {{ model = \"uniform\", min = \
             0.2, max = 0.8 }}\n"
        )
    };
    let duplication = "divergence = 0.02\ndivergence_indel_fraction = 0.3\ninverted_fraction = \
                       0.4\n";
    format!(
        "seed = \"{}\"\n[reference]\nsequences = [{{ id = \"chr1\", length = 8000 }}, {{ id = \
         \"chr2\", length = 6000 }}]\n[snvs]\nsnps = 250\nindels = 60\n{}{}\
         [private]\nsnp_mean = 10.0\nindel_mean = 4.0\n[roh]\nmean = 1.0\nmin_length = 500\n\
         max_length = 1500\n[microsatellites]\nmean_steps = 1.5\n[[microsatellites.planted]]\n\
         motif = \"CA\"\nper_mb = 800\nmean_extra_copies = 3.0\n[structural]\n\
         [structural.deletions]\nmean = 1.5\nmin_length = 50\nmax_length = 300\n\
         [structural.insertions]\nmean = 1.0\nmin_length = 50\nmax_length = 200\n\
         [structural.inversions]\nmean = 1.0\nmin_length = 50\nmax_length = 300\n\
         [structural.tandem_duplications]\nmean = 1.5\nmin_length = 50\nmax_length = 200\n\
         copies = 3\n{duplication}\
         [structural.dispersed_duplications]\nmean = 2.0\nmin_length = 50\nmax_length = 300\n\
         {duplication}",
        String::from(seed).repeat(64),
        population("P1"),
        population("P2"),
    )
}

/// Las secuencias y el número de bloques de [`block_fixture`]: cada bloque
/// ocupa 447 bases, su ancla y 446 de cuerpo, y los separan 50.
pub const BLOCKS_LENGTH: usize = 10_000;
pub const BLOCKS: usize = 20;
const BLOCK_BODY: usize = 446;

/// La huella del bloque `index`, `(ancla, última base)` en base 1.
pub fn block(index: usize) -> (usize, usize) {
    let anchor = 50 + index * (BLOCK_BODY + 51);
    (anchor, anchor + BLOCK_BODY)
}

/// **El fixture saturado de V3-VAL-14**: `chr1`, de 10 kb, con 20
/// estructurales pegados (deleciones, inversiones y duplicaciones en tándem
/// por turno, [`block`]) que cubren 8920 de sus 9999 huecos, y `chr2`, de
/// 10 kb, sin nada. Los lleva cada copia de `carriers`, los mismos; `rows`
/// añade filas a la lista, y `changes`, cambios por copia. Sin más
/// variantes. Escribe los ficheros en `dir` y devuelve el principio de la
/// configuración, con las poblaciones de `P1_1` y `P2_1`.
pub fn block_fixture(
    dir: &Path,
    carriers: &[(&str, usize)],
    rows: &str,
    changes: impl Fn(&[u8]) -> String,
) -> String {
    let mut chr1 = lcg_bases(BLOCKS_LENGTH, 314);
    let mut chr2 = lcg_bases(BLOCKS_LENGTH, 315);
    let mut list = format!("{}\n", genome_population_simulator::structural::LIST_HEADER);
    for index in 0..BLOCKS {
        let (anchor, last) = block(index);
        // Normalizados: ni el ancla repite la última base del cuerpo ni los
        // extremos de la inversión son complementarios.
        chr1[anchor - 1] = b'A';
        chr1[anchor] = b'C';
        chr1[last - 1] = b'C';
        for (individual, copy) in carriers {
            let class = ["DEL", "INV", "DUP"][index % 3];
            list.push_str(&format!(
                "{individual}\t{copy}\tchr1\t{anchor}\t{class}\t{BLOCK_BODY}\t.\t.\t.\t.\n"
            ));
        }
    }
    chr2[99] = b'A';
    chr2[8999] = b'C';
    list.push_str(rows);
    fs::write(dir.join("sv.tsv"), list).unwrap();
    fs::write(
        dir.join("changes.tsv"),
        format!(
            "individual\tcopy\tcontig\tposition\tref\talt\n{}",
            changes(&chr1)
        ),
    )
    .unwrap();
    write_reference(
        &dir.join("ref.fa"),
        &[("chr1".into(), chr1), ("chr2".into(), chr2)],
    );
    format!(
        "seed = \"{}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\nchanges = \"changes.tsv\"\n\
         [[populations]]\nid = \"P1\"\nsize = 1\n[[populations]]\nid = \"P2\"\nsize = 1\n\
         [structural]\nlist = \"sv.tsv\"\n",
        super::SEED
    )
}
