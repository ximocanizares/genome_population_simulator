//! Los microsatélites ligados de los fundadores (entrega 23, sección 8.2 de
//! la especificación de la versión 2): la máscara de las tasas en un caso
//! saturado de tractos (V2-SSR-03, V2-VAL-04) y el corte de las deleciones
//! pequeñas (V2-CON-03), los límites del modelo de un paso (V2-SSR-02) y los
//! tractos que toca lo suministrado (V2-SSR-04). La identidad con el
//! `.trees` está en `founders_identity.rs` y la varianza de las
//! repeticiones, en `founders_statistics.rs`.
//!
//! El lado de msprime lo lee `tests/founders/repeats.py`, un guion propio
//! que no usa el ayudante.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;

use common::founders::{
    CONSTANT_MODEL, Generated, generate_with_files, read_repeat_records, record_spans, repeats_side,
};
use common::workdir;

/// Un tracto de `microsatellites.tsv`: secuencia, ancla y última base (base
/// 1), motivo y destino.
#[derive(Clone, Debug)]
struct Listed {
    name: String,
    anchor: usize,
    end: usize,
    motif: String,
    fate: String,
}

fn listed(generated: &Generated) -> Vec<Listed> {
    let path = generated.truth.with_file_name("microsatellites.tsv");
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            Listed {
                name: fields[0].to_owned(),
                anchor: fields[1].parse().unwrap(),
                end: fields[3].parse().unwrap(),
                motif: fields[4].to_owned(),
                fate: fields[6].to_owned(),
            }
        })
        .collect()
}

fn scenario(generated: &Generated) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(&generated.scenario).unwrap()).unwrap()
}

/// Una referencia FASTA de una secuencia `chr1` hecha de bloques de dos
/// bases de separación y un microsatélite (motivos de 2 y 3 pb que se
/// alternan, de 8 a 12 y de 6 a 8 copias), entre un principio y un final
/// sin repeticiones. `blocks` bloques. Las dos bases de separación no
/// repiten la última base anterior ni la primera o la última del motivo, de
/// modo que cada tracto acaba donde acaba su motivo y la segunda es su
/// ancla.
fn tiled_reference(
    blocks: usize,
    motifs: &[&str],
    copies: impl Fn(usize, &str) -> usize,
) -> String {
    let mut sequence = String::from("ACGTTGCA");
    for i in 0..blocks {
        let motif = motifs[i % motifs.len()];
        let previous = sequence.as_bytes()[sequence.len() - 1];
        let (first, last) = (motif.as_bytes()[0], motif.as_bytes()[motif.len() - 1]);
        let spacers: Vec<[u8; 2]> = b"ACGT"
            .iter()
            .flat_map(|a| b"ACGT".iter().map(move |b| [*a, *b]))
            .filter(|[a, b]| *a != previous && *b != first && *b != last && a != b && *a != last)
            .collect();
        let spacer = spacers[i % spacers.len()];
        sequence.push_str(std::str::from_utf8(&spacer).unwrap());
        sequence.push_str(&motif.repeat(copies(i, motif)));
    }
    sequence.push_str("GATTACAGGCT");
    let lines: Vec<&str> = sequence
        .as_bytes()
        .chunks(60)
        .map(|chunk| std::str::from_utf8(chunk).unwrap())
        .collect();
    format!(">chr1\n{}\n", lines.join("\n"))
}

/// Una configuración con la referencia `ref.fa`, una población `P` de
/// `individuals` individuos con el modelo de tamaño constante (`N = 1000`),
/// la genealogía y `founders` y `extra` como líneas de `[founders]` y del
/// final.
fn fasta_config(individuals: usize, founders: &str, extra: &str) -> String {
    format!(
        "seed = \"5eed00000000000000000000000000000000000000000000000000000000f001\"\n\
         [reference]\nfasta = \"ref.fa\"\n\
         [[populations]]\nid = \"P\"\nsize = {individuals}\n\
         [founders]\nmodel = \"model.yaml\"\nrecombination_rate = 1e-6\n{founders}\n\
         [founders.parameters]\nN = 1000\n\
         [output]\ntrees = true\n{extra}\n"
    )
}

/// **Caso saturado** (V2-SSR-03, V2-CON-03, V2-VAL-04): 130 tractos que,
/// con su ancla, cubren más del 90 % de la secuencia, separados por una
/// base libre y la del ancla. Con SNP e *indels* de los fundadores a una
/// tasa alta (casi toda base libre lleva sitios):
///
/// - en el `.trees`, ningún sitio de alelos infinitos cae en un tracto ni en
///   su ancla, y la máscara de la llamada de alelos infinitos los cubre a
///   todos;
/// - en la verdad, ningún registro que no sea de microsatélite comparte una
///   base con un tracto o su ancla: tampoco una deleción, que se corta antes
///   del ancla del tracto siguiente.
///
/// **Qué la hace fallar, y qué no puede ejercitarse.** Sin la máscara, con
/// la máscara sin la base de anclaje o sin el corte de las deleciones, la
/// prueba falla, pero **antes de llegar a sus aserciones**: msprime rechaza
/// un sitio de alelos infinitos en la posición de un tracto («Existing
/// allele(s) incompatible with mutation model alphabet»), o gps se para con
/// el defecto interno de una variante que toca un tracto heredado
/// (`classify`, con su prueba unitaria) o de un sitio dentro de la máscara.
/// Quitando también esas guardas, gps se rompe más adelante. Las aserciones
/// sobre el `.trees` y la verdad quedan como última comprobación de punta a
/// punta, sin una variante defectuosa que llegue hasta ellas.
#[test]
fn in_a_saturated_case_no_site_falls_in_a_tract_or_its_anchor() {
    let dir = workdir("founders_microsatellites_saturated");
    let reference = tiled_reference(
        130,
        &["CA", "GAT", "TC", "AAG", "CT", "TGG", "AC", "GTA"],
        |i, m| {
            if m.len() == 2 { 8 + i % 5 } else { 6 + i % 3 }
        },
    );
    let length = reference.lines().skip(1).map(str::len).sum::<usize>();
    let config = fasta_config(
        10,
        "snp_rate = 2e-4\nindel_rate = 2e-4\nmicrosatellite_rate = 1e-4",
        "[microsatellites]\nwrite_tracts = true",
    );
    let generated = generate_with_files(CONSTANT_MODEL, &config, &[("ref.fa", &reference)], &dir);
    let tracts = listed(&generated);
    let covered: usize = tracts.iter().map(|t| t.end - t.anchor + 1).sum();
    assert!(tracts.len() >= 120, "{} tractos", tracts.len());
    assert!(tracts.iter().all(|t| t.name == "chr1"), "{tracts:?}");
    assert!(covered * 10 >= length * 9, "{covered} de {length} bases");
    let in_tract = |position: usize| {
        tracts
            .iter()
            .any(|t| (t.anchor..=t.end).contains(&position))
    };
    // El `.trees`: posiciones de msprime (base 0), la base `p + 1` de gps.
    let side = repeats_side(&generated.trees);
    let inside: Vec<usize> = side
        .sites
        .iter()
        .map(|(_, p)| p + 1)
        .filter(|p| in_tract(*p))
        .collect();
    assert!(
        inside.is_empty(),
        "sitios de msprime en tractos: {inside:?}"
    );
    assert!(side.sites.len() > 80, "{} sitios", side.sites.len());
    for tract in &tracts {
        assert!(
            side.masked
                .iter()
                .any(|(_, start, end)| *start < tract.anchor && tract.end <= *end),
            "{tract:?} fuera de la máscara {:?}",
            side.masked
        );
    }
    // La verdad: ningún registro pequeño toca un tracto o su ancla.
    let spans = record_spans(&generated.truth);
    let mut small = 0;
    let mut deletions = 0;
    let mut insertions_before_anchor = 0;
    let anchors: BTreeSet<usize> = tracts.iter().map(|t| t.anchor).collect();
    let text = common::read_gz(&generated.truth);
    let records: BTreeMap<usize, (usize, usize)> = text
        .lines()
        .filter(|line| !line.starts_with('#') && !line.contains("RUS="))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let lengths = fields[4].split(',').map(str::len).max().unwrap();
            (fields[1].parse().unwrap(), (fields[3].len(), lengths))
        })
        .collect();
    for (name, first, last, repeat) in &spans {
        assert_eq!(name, "chr1");
        if *repeat {
            continue;
        }
        small += 1;
        let touching: Vec<usize> = (*first..=*last).filter(|p| in_tract(*p)).collect();
        assert!(
            touching.is_empty(),
            "el registro {first}-{last} toca un tracto en {touching:?}"
        );
        let (reference, alternate) = records[first];
        deletions += usize::from(reference > 1);
        insertions_before_anchor += usize::from(alternate > 1 && anchors.contains(&(last + 1)));
    }
    eprintln!(
        "tractos {}; registros pequeños {small}; deleciones {deletions}; inserciones junto a un \
         ancla {insertions_before_anchor}",
        tracts.len()
    );
    assert!(small > 80, "{small} registros pequeños");
    assert!(deletions > 0, "ninguna deleción");
    assert!(
        insertions_before_anchor > 10,
        "{insertions_before_anchor} indels anclados justo antes de un ancla"
    );
}

/// **Límites del modelo de un paso** (V2-SSR-02): tractos cortos (A×8,
/// (CA)×6, T×9 y (GT)×7) con diversidad altísima (`microsatellite_rate =
/// 0.01`, θ de unos 300 por tracto) y `max_units = 14`. En cada copia, la
/// tirada conserva al menos 1 repetición y el tracto entero no pasa de 14
/// unidades, y los dos límites se alcanzan (si no, la prueba no los
/// ejercitaría). El máximo de cada tracto en el `.trees` es el que lleva el
/// tracto entero a 14. Muere si el máximo que gps pide a msprime pasa del
/// tope (comprobado con el máximo + 3: falla la igualdad del máximo). La
/// cota de bases de cada alelo se sigue de esa igualdad y de que el lector
/// rechaza un estado fuera de 1 a `maximum`; queda como expresión directa
/// del contrato. Un mínimo por debajo de 1 no llega a la prueba: msprime no
/// puede producir un estado fuera de `lo..=hi`, y el lector lo rechazaría.
#[test]
fn the_repeats_never_cross_their_limits() {
    const MAX_UNITS: usize = 14;
    let dir = workdir("founders_microsatellites_limits");
    let reference = tiled_reference(40, &["A", "CA", "T", "GT"], |_, m| match m {
        "A" => 8,
        "CA" => 6,
        "T" => 9,
        _ => 7,
    });
    let config = fasta_config(
        10,
        "snp_rate = 1e-6\nmicrosatellite_rate = 0.01",
        &format!("[microsatellites]\nmax_units = {MAX_UNITS}\nwrite_tracts = true"),
    );
    let generated = generate_with_files(CONSTANT_MODEL, &config, &[("ref.fa", &reference)], &dir);
    let side = repeats_side(&generated.trees);
    let records = read_repeat_records(&generated.truth, 2);
    let by_anchor: BTreeMap<usize, _> = records.iter().map(|r| (r.anchor, r)).collect();
    assert!(side.tracts.len() >= 36, "{} tractos", side.tracts.len());
    let (mut at_one, mut at_cap) = (0, 0);
    for tract in &side.tracts {
        let record = by_anchor[&tract.position];
        let period = record.motif.len();
        assert_eq!(
            tract.maximum as usize - tract.ancestral as usize,
            (MAX_UNITS * period - record.reference.len()) / period,
            "{record:?}"
        );
        for copy in 0..record.alleles.len() {
            let run = record.units(copy, tract.ancestral).unwrap();
            let allele = match record.alleles[copy].unwrap() {
                0 => &record.reference,
                k => &record.alternates[k - 1],
            };
            assert!(run >= 1, "{record:?}: copia {copy} con {run} repeticiones");
            assert!(
                allele.len() <= MAX_UNITS * period,
                "{record:?}: copia {copy} con {} bases",
                allele.len()
            );
            at_one += usize::from(run == 1);
            at_cap += usize::from(allele.len() + period > MAX_UNITS * period);
        }
    }
    eprintln!("copias con 1 repetición {at_one}; en el tope {at_cap}");
    assert!(at_one > 20, "{at_one} copias con 1 repetición");
    assert!(at_cap > 20, "{at_cap} copias en el tope");
}

/// **Lo suministrado sobre un tracto** (V2-SSR-04, V2-MUT-05): un SNP de
/// genotipos por copia (forma 2) dentro del primer tracto, uno con
/// frecuencia (forma 1) dentro del segundo y una deleción de genotipos que
/// cruza el borde del tercero. Los tres siguen las reglas de la versión 1
/// (el primero toma los alelos de las copias, el segundo absorbe el SNP sin
/// deslizar y el tercero se retira) y no reciben mutaciones de msprime: no
/// están en ninguna llamada del `.trees`, `scenario.json` los cuenta en
/// `touched_by_supplied`, y en la verdad solo llevan los alelos de lo
/// suministrado. Los demás tractos sí mutan. Muere si un tracto que toca lo
/// suministrado se pide a msprime o si desliza además.
#[test]
fn a_tract_touched_by_supplied_variants_gets_no_msprime_mutations() {
    let dir = workdir("founders_microsatellites_supplied");
    let reference = tiled_reference(20, &["CA", "GAT", "TC", "AAG"], |_, m| {
        if m.len() == 2 { 10 } else { 7 }
    });
    let bases: Vec<u8> = reference.lines().skip(1).flat_map(str::bytes).collect();
    // Primero, la lista de tractos de la referencia, con una ejecución sin
    // nada suministrado.
    let config = fasta_config(
        6,
        "snp_rate = 1e-6\nmicrosatellite_rate = 2e-4",
        "[microsatellites]\nwrite_tracts = true",
    );
    let first = generate_with_files(
        CONSTANT_MODEL,
        &config,
        &[("ref.fa", &reference)],
        &dir.join("first"),
    );
    let tracts = listed(&first);
    assert!(tracts.len() >= 18, "{tracts:?}");
    let base = |position: usize| bases[position - 1] as char;
    let other = |position: usize| if base(position) == 'G' { 'T' } else { 'G' };
    // Una base dentro de cada uno de los dos primeros tractos, y una
    // deleción que empieza en el tercero y sale de él.
    let (t1, t2, t3) = (&tracts[1], &tracts[2], &tracts[3]);
    let p1 = t1.anchor + 3;
    let p2 = t2.anchor + 4;
    let p3 = t3.end - 1;
    let genotypes = format!(
        "##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t\
         P_1\tP_2\tP_3\tP_4\tP_5\tP_6\n\
         chr1\t{p1}\t.\t{}\t{}\t.\tPASS\t.\tGT\t0|1\t1|1\t0|0\t1|0\t0|0\t0|1\n\
         chr1\t{p3}\t.\t{}\t{}\t.\tPASS\t.\tGT\t0|0\t0|1\t0|0\t0|0\t1|0\t0|0\n",
        base(p1),
        other(p1),
        std::str::from_utf8(&bases[p3 - 1..p3 + 3]).unwrap(),
        base(p3),
    );
    let frequencies = format!(
        "contig\tposition\tref\talt\tpopulation_id\talt_af\nchr1\t{p2}\t{}\t{}\tP\t0.5\n",
        base(p2),
        other(p2)
    );
    let config = fasta_config(
        6,
        "snp_rate = 1e-6\nmicrosatellite_rate = 2e-4",
        "[microsatellites]\nwrite_tracts = true\n\
         [snvs]\ngenotypes = \"g.vcf\"\ntsv = \"f.tsv\"",
    )
    .replace(
        "size = 6",
        "individual_ids = [\"P_1\", \"P_2\", \"P_3\", \"P_4\", \"P_5\", \"P_6\"]",
    );
    let generated = generate_with_files(
        CONSTANT_MODEL,
        &config,
        &[
            ("ref.fa", &reference),
            ("g.vcf", &genotypes),
            ("f.tsv", &frequencies),
        ],
        &dir.join("second"),
    );
    let fates: BTreeMap<usize, String> = listed(&generated)
        .into_iter()
        .map(|t| (t.anchor, t.fate))
        .collect();
    assert_eq!(fates[&t1.anchor], "locus");
    assert_eq!(fates[&t2.anchor], "locus");
    assert_eq!(fates[&t3.anchor], "retired");
    let counts = &scenario(&generated)["founders"]["counts"]["microsatellites"];
    assert_eq!(counts["touched_by_supplied"], 3, "{counts}");
    assert_eq!(counts["tracts"], tracts.len() - 3, "{counts}");
    // Ninguno de los tres en las llamadas del `.trees`; los demás, todos.
    let side = repeats_side(&generated.trees);
    let called: BTreeSet<usize> = side.tracts.iter().map(|t| t.position).collect();
    for touched in [t1, t2, t3] {
        assert!(!called.contains(&touched.anchor), "{touched:?} mutado");
    }
    assert_eq!(called.len(), tracts.len() - 3);
    // En la verdad, los dos que quedan solo llevan la referencia y el SNP
    // suministrado: sin cambios de longitud.
    let records = read_repeat_records(&generated.truth, 2);
    for (tract, position) in [(t1, p1), (t2, p2)] {
        let record = records
            .iter()
            .find(|r| r.anchor == tract.anchor)
            .unwrap_or_else(|| panic!("{tract:?} sin registro"));
        let mut expected = record.reference.clone();
        expected[position - tract.anchor - 1] = other(position) as u8;
        assert_eq!(record.alternates, vec![expected], "{record:?}");
        assert_eq!(record.motif, tract.motif.as_bytes());
    }
    let first_record = records.iter().find(|r| r.anchor == t1.anchor).unwrap();
    let carriers: Vec<Option<usize>> = [0, 1, 1, 1, 0, 0, 1, 0, 0, 0, 0, 1]
        .into_iter()
        .map(Some)
        .collect();
    assert_eq!(first_record.alleles, carriers);
    // Los que no toca lo suministrado mutan: la mayoría varía.
    let varying = side
        .tracts
        .iter()
        .filter(|t| t.values.iter().any(|v| *v != t.values[0]))
        .count();
    assert!(
        varying * 2 > side.tracts.len(),
        "{varying} de {}",
        side.tracts.len()
    );
}

/// **Más de 256 alelos en un tracto** (V2-SSR-04, F1-SSR-05, entrega 23,
/// revisión): con una diversidad enorme (`N` = 20 000, 1000 diploides,
/// `microsatellite_rate = 0.01`, `max_units = 1000`, tractos `A×30` y
/// `(CA)×15`: la varianza de las repeticiones de un tracto de 30 es 2·N·0,3
/// = 12 000), algunos tractos acaban
/// con más de 256 números de repeticiones distintos entre sus 2000 copias.
/// Como en la versión 1, un microsatélite con más de 256 alelos no cabe: el
/// tracto se retira (destino `retired` en `microsatellites.tsv`, sin
/// registro en la verdad) y se cuenta en `too_many_alleles`. Muere si no
/// se cuenta. Si no se retira, gps no llega a escribirlo: se rompe al
/// numerar sus alelos en un byte (comprobado), así que la aserción del
/// destino `retired` queda como expresión del contrato.
#[test]
fn a_tract_with_more_than_256_alleles_is_retired_and_counted() {
    let dir = workdir("founders_microsatellites_many");
    let reference = tiled_reference(2, &["A", "CA"], |_, m| if m == "A" { 30 } else { 15 });
    let config = fasta_config(
        1000,
        "snp_rate = 1e-9\nmicrosatellite_rate = 0.01",
        "[microsatellites]\nmax_units = 1000\nwrite_tracts = true",
    )
    .replace("N = 1000", "N = 20000");
    let generated = generate_with_files(CONSTANT_MODEL, &config, &[("ref.fa", &reference)], &dir);
    let tracts = listed(&generated);
    let counts = &scenario(&generated)["founders"]["counts"]["microsatellites"];
    let side = repeats_side(&generated.trees);
    let many: BTreeSet<usize> = side
        .tracts
        .iter()
        // Los alelos del registro: la referencia (el antepasado) y cada
        // número de repeticiones distinto.
        .filter(|t| {
            let mut alleles: BTreeSet<u32> = t.values.iter().copied().collect();
            alleles.insert(t.ancestral);
            alleles.len() > 256
        })
        .map(|t| t.position)
        .collect();
    eprintln!("{counts}; tractos con más de 256 valores: {many:?}");
    assert!(!many.is_empty(), "{counts}");
    assert_eq!(counts["too_many_alleles"], many.len(), "{counts}");
    let records: BTreeSet<usize> = read_repeat_records(&generated.truth, 2)
        .iter()
        .map(|r| r.anchor)
        .collect();
    for tract in &tracts {
        let retired = many.contains(&tract.anchor);
        assert_eq!(tract.fate == "retired", retired, "{tract:?}");
        assert_eq!(records.contains(&tract.anchor), !retired, "{tract:?}");
    }
}
