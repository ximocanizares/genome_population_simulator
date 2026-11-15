//! Tartamudeo lectura a lectura (entrega 10, F1-LEC-11): la tabla
//! `reads/<individuo>_stutter.tsv`, sus recuentos (caso límite 112), la
//! reconstrucción de cada lectura sin errores desde el haplotipo y la tabla
//! (caso límite 113) y que activarla no cambia nada más (caso límite 122).

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::{SEED, fasta_records, lcg_bases, read_gz, reverse_complement, run_ok, tree, workdir};

const HEADER: &str = "pair\tfamily\tpiece\tcopy\tsequence\ttract_start\ttract_end\t\
                      repeat_sequence\trepeat_position\tmotif\tsteps\tclonal_steps";

fn scenario_json(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

/// Escribe `config` en `dir/<name>.toml`, lo ejecuta en `dir/<name>` y
/// devuelve la salida.
fn run_named(dir: &Path, name: &str, config: &str, threads: usize) -> PathBuf {
    let path = dir.join(format!("{name}.toml"));
    fs::write(&path, format!("seed = \"{SEED}\"\n{config}")).unwrap();
    let out = dir.join(name);
    run_ok(&path, &out, threads);
    out
}

/// Una fila de la tabla.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Row {
    pair: u64,
    family: String,
    piece: u8,
    copy: usize,
    sequence: String,
    tract_start: usize,
    tract_end: usize,
    repeat_sequence: String,
    repeat_position: usize,
    motif: String,
    steps: i64,
    clonal: i64,
}

/// La tabla de un individuo, comprobando la cabecera y el número de
/// columnas.
fn table(out: &Path, individual: &str) -> Vec<Row> {
    let text =
        fs::read_to_string(out.join("reads").join(format!("{individual}_stutter.tsv"))).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(HEADER));
    lines
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(f.len(), 12, "{line}");
            Row {
                pair: f[0].parse().unwrap(),
                family: f[1].to_owned(),
                piece: f[2].parse().unwrap(),
                copy: f[3].parse().unwrap(),
                sequence: f[4].to_owned(),
                tract_start: f[5].parse().unwrap(),
                tract_end: f[6].parse().unwrap(),
                repeat_sequence: f[7].to_owned(),
                repeat_position: f[8].parse().unwrap(),
                motif: f[9].to_owned(),
                steps: f[10].parse().unwrap(),
                clonal: f[11].parse().unwrap(),
            }
        })
        .collect()
}

/// Un escenario con todo lo que mueve las parejas o el tartamudeo:
/// microsatélites plantados que deslizan, tartamudeo a tasa alta, PCR con
/// tartamudeo clonal, quimeras, salto de índice y contaminación (también
/// parejas sustituidas, que no llegan a ningún fichero), errores, una
/// inversión y deleciones estructurales.
const SCENARIO: &str = r#"
[reference]
sequences = [{ id = "chr1", length = 20000 }, { id = "chr2", length = 4000 }]
[snvs]
snps = 100
indels = 20
[[populations]]
id = "A"
size = 3
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[[populations]]
id = "B"
size = 2
frequencies = { model = "uniform", min = 0.05, max = 0.5 }
[microsatellites]
mean_steps = 2.0
[[microsatellites.planted]]
motif = "A"
per_mb = 1500
mean_extra_copies = 3.0
[[microsatellites.planted]]
motif = "AG"
per_mb = 1500
mean_extra_copies = 4.0
[[microsatellites.planted]]
motif = "AAG"
per_mb = 1000
mean_extra_copies = 3.0
[reads]
coverage = 8
[reads.stutter]
step_weights = [0.05, 0.15, 0.6, 0.2]
rates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]
write_events = true
[reads.pcr]
duplicate_fraction = 0.3
cycles = 12
efficiency = 0.8
homopolymer_pcr_fold = 10.0
[reads.chimeras]
rate = 0.3
[reads.index_hopping]
rate = 0.05
[reads.contamination]
min = 0.05
max = 0.2
[structural.deletions]
mean = 0.5
max_length = 1500
[structural.inversions]
mean = 0.5
max_length = 3000
[output]
haplotypes = true
"#;

/// **Caso límite 112: recuentos.** En la tabla de cada individuo, las filas
/// con `steps` distinto de 0 son su `stutter_events` y las de `clonal_steps`
/// distinto de 0, su `clonal_net_steps_written`; las sumas, las de
/// `counts`. Con PCR, quimeras, salto de índice y contaminación a la vez:
/// cada pareja tiene sus filas una sola vez, en la tabla del individuo de
/// su nombre, también la que salta, la que se copia y la que se sustituye.
/// Además, la forma: filas en orden de pareja, de trozo y de tracto, sin
/// repetirse; la familia es la de PCR; el trozo 2 solo en parejas
/// quiméricas.
///
/// Fixture saturado: exige filas del segundo trozo, filas solo clonales,
/// filas con los dos pasos y parejas con filas que no están en el fichero
/// del individuo (sustituidas o saltadas). Muere si faltan las filas del
/// segundo trozo, si se escriben las de la molécula descartada de una
/// quimera, si faltan las que solo tienen paso clonal o si solo se escriben
/// las parejas que se quedan en su fichero.
#[test]
fn the_stutter_rows_count_the_published_stutter_events() {
    let dir = workdir("stutter_events_counts");
    let out = run_named(&dir, "run", SCENARIO, 4);
    let document = scenario_json(&out);
    let (mut second_piece, mut clonal_only, mut both, mut away) = (0, 0, 0, 0);
    let (mut total_steps, mut total_clonal) = (0, 0);
    for individual in document["individuals"].as_array().unwrap() {
        let id = individual["id"].as_str().unwrap();
        let rows = table(&out, id);
        let steps = rows.iter().filter(|r| r.steps != 0).count() as u64;
        let clonal = rows.iter().filter(|r| r.clonal != 0).count() as u64;
        assert_eq!(
            steps,
            individual["stutter_events"].as_u64().unwrap(),
            "{id}"
        );
        assert_eq!(
            clonal,
            individual["clonal_net_steps_written"].as_u64().unwrap(),
            "{id}"
        );
        total_steps += steps;
        total_clonal += clonal;
        // Las parejas que están en el fichero del individuo con su nombre.
        let names: BTreeMap<u64, String> =
            read_gz(&out.join("reads").join(format!("{id}_R1.fastq.gz")))
                .lines()
                .step_by(4)
                .filter_map(|header| {
                    let fields: Vec<&str> = header[1..].split(':').collect();
                    (fields[0] == id).then(|| (fields[7].parse().unwrap(), header[1..].to_owned()))
                })
                .collect();
        let mut previous: Option<(u64, u8, usize)> = None;
        for row in &rows {
            assert!((-3..=1).contains(&row.steps), "{row:?}");
            assert!(row.steps != 0 || row.clonal != 0, "{row:?}");
            let key = (row.pair, row.piece, row.tract_start);
            if let Some((pair, piece, start)) = previous {
                assert!(
                    (pair, piece) < (row.pair, row.piece)
                        || ((pair, piece) == (row.pair, row.piece) && start < row.tract_start),
                    "{row:?} after {previous:?}"
                );
            }
            previous = Some(key);
            assert!(row.family != ".", "{row:?}");
            let family: u64 = row.family.parse().unwrap();
            assert!(family <= row.pair);
            second_piece += usize::from(row.piece == 2);
            clonal_only += usize::from(row.steps == 0);
            both += usize::from(row.steps != 0 && row.clonal != 0);
            match names.get(&row.pair) {
                None => away += 1,
                Some(name) => {
                    let fields: Vec<&str> = name.split(':').collect();
                    assert_eq!(fields[8], row.family, "{name}");
                    let chimera = fields[9];
                    if row.piece == 1 {
                        assert_eq!(fields[1], row.copy.to_string(), "{name}");
                        assert_eq!(fields[2], row.sequence, "{name}");
                    } else {
                        let second: Vec<&str> = chimera.split(',').collect();
                        assert_eq!(second.len(), 4, "{name}");
                        assert_eq!(second[0], row.copy.to_string(), "{name}");
                        assert_eq!(second[1], row.sequence, "{name}");
                    }
                }
            }
        }
    }
    assert_eq!(
        total_steps,
        document["counts"]["stutter_events"].as_u64().unwrap()
    );
    assert_eq!(
        total_clonal,
        document["counts"]["pcr"]["clonal_net_steps_written"]
            .as_u64()
            .unwrap()
    );
    assert!(
        second_piece >= 50 && clonal_only >= 50 && both >= 10 && away >= 50,
        "fixture not saturated: {second_piece} {clonal_only} {both} {away}"
    );
}

/// La referencia del caso 113: tractos puros a menos de un inserto unos de
/// otros, para que muchas moléculas lleven dos o más, sobre un fondo
/// pseudoaleatorio, y bases de flanco que cortan cada tracto, en las dos
/// secuencias. Devuelve el FASTA y las dos secuencias.
fn dense_reference() -> (String, Vec<u8>, Vec<u8>) {
    let plant = |bases: &mut Vec<u8>| {
        let tracts: [&[u8]; 3] = [b"A", b"AC", b"AAG"];
        let mut at = 200;
        let mut index = 0;
        while at + 200 < bases.len() {
            let motif = tracts[index % 3];
            let units = [15, 17, 8][index % 3];
            let body = motif.repeat(units);
            // Flancos que cortan la tirada a cada lado.
            bases[at - 1] = b'T';
            bases[at..at + body.len()].copy_from_slice(&body);
            bases[at + body.len()] = b'C';
            at += body.len() + 90 + (index * 37) % 60;
            index += 1;
        }
    };
    let mut chr1 = lcg_bases(9000, 113);
    let mut chr2 = lcg_bases(3000, 114);
    plant(&mut chr1);
    plant(&mut chr2);
    let fasta = format!(
        ">chr1\n{}\n>chr2\n{}\n",
        String::from_utf8_lossy(&chr1),
        String::from_utf8_lossy(&chr2)
    );
    (fasta, chr1, chr2)
}

/// La complementaria de una base.
fn complement(base: u8) -> u8 {
    reverse_complement(&[base])[0]
}

/// Un trozo de una molécula: su haplotipo, su primera base en él (base 0),
/// dónde empieza y acaba en la molécula, y su copia y su secuencia.
type Piece<'a> = (&'a Vec<u8>, usize, usize, usize, String, String);

/// Si `bases[at..]` empieza por una rotación de `motif`.
fn rotation_at(bases: &[u8], at: usize, motif: &[u8]) -> bool {
    let p = motif.len();
    at + p <= bases.len()
        && (0..p).any(|shift| (0..p).all(|i| bases[at + i] == motif[(i + shift) % p]))
}

/// La tirada ininterrumpida más larga del motivo en `window`, escrita aquí
/// sin el código del programa: inicio y unidades completas, la de más a la
/// izquierda si empatan.
fn longest(window: &[u8], motif: &[u8]) -> Option<(usize, usize)> {
    let p = motif.len();
    let mut best: Option<(usize, usize)> = None;
    for start in 0..window.len() {
        if !rotation_at(window, start, motif) {
            continue;
        }
        let mut end = start + p;
        while end < window.len() && window[end] == window[end - p] {
            end += 1;
        }
        let units = (end - start) / p;
        if best.is_none_or(|(_, u)| units > u) {
            best = Some((start, units));
        }
    }
    best
}

/// Aplica `step` unidades en la tirada más larga de `[from, to)`: ganar
/// repite la unidad del principio de la tirada; perder la quita desde ahí.
/// Devuelve cuánto cambió la longitud.
fn apply(molecule: &mut Vec<u8>, from: usize, to: usize, motif: &[u8], step: i64) -> isize {
    if step == 0 {
        return 0;
    }
    let (start, _) = longest(&molecule[from..to], motif).expect("a run to stutter");
    let at = from + start;
    let p = motif.len();
    if step > 0 {
        let unit = molecule[at..at + p].to_vec();
        for _ in 0..step {
            molecule.splice(at..at, unit.iter().copied());
        }
    } else {
        molecule.drain(at..at + step.unsigned_abs() as usize * p);
    }
    step as isize * p as isize
}

/// **Caso límite 113: sin errores, cada lectura es su haplotipo con los
/// pasos publicados.** Con `errors = false`, PCR, quimeras, una inversión y
/// una duplicación con tractos dentro, y tractos lo bastante juntos para que
/// muchas moléculas lleven dos que tartamudean: para cada pareja, la
/// molécula se rehace desde el FASTA de haplotipos y el nombre (las
/// quiméricas, con el segundo trozo del último campo, F1-LEC-08) y, tracto a
/// tracto, con sus filas (el paso clonal y después el sin PCR, cada uno en
/// la tirada más larga del motivo dentro de la parte del tracto que cae en
/// la molécula tal como va quedando); R1 y R2 han de ser sus extremos con la
/// hebra del nombre. El fixture solo tiene tractos puros con flancos que
/// los cortan, así que se exige que `tract_end` (desde la versión 0.5.1) sea
/// el final de la tirada pura que empieza en `tract_start`, y que la tabla
/// diga una rotación del motivo en `tract_start`. Los tractos impuros, cuyo
/// final no se deduce de la tirada, los cubre
/// `the_tract_end_rebuilds_the_reads_of_impure_tracts_without_a_record`.
///
/// Cada fila nombra además su microsatélite en la referencia: tras la base
/// `repeat_position` de `repeat_sequence` empieza una tirada de su motivo (o
/// del complementario inverso) que esa base no sigue; con tractos copiados a
/// otra secuencia por una duplicación dispersa (de chr1 a chr2) y tractos
/// propios de chr2 (añadido tras la revisión de la entrega 10: nada
/// comprobaba estas dos columnas).
///
/// Fixture saturado: exige parejas con dos tractos con filas, filas del
/// segundo trozo, filas clonales, filas con el motivo invertido, 40 filas
/// de tractos en otra secuencia que su microsatélite y 500 de
/// microsatélites de chr2 (medido: 1848, 1324, 806, 224, 86 y 1680). Muere si
/// la posición del microsatélite va una base corrida, si su secuencia es la
/// del haplotipo o la primera de la referencia, si
/// se escriben los pasos del tracto equivocado cuando la molécula tiene dos,
/// si faltan los del segundo trozo, si cambia el signo de `steps`, si
/// `tract_start` va en base 0, si `tract_end` va una base corrida o si el
/// motivo de un tracto invertido sale sin invertir.
#[test]
fn without_errors_every_read_is_its_haplotype_with_the_published_steps() {
    let dir = workdir("stutter_events_rebuild");
    let (fasta, chr1, chr2) = dense_reference();
    fs::write(dir.join("ref.fa"), fasta).unwrap();
    // Una inversión que contiene tractos en la copia 1 de I1 (ancla 2000, de
    // unas 1500 pb, con extremos que no son complementarios) y una
    // duplicación en tándem de tres copias en la copia 2 de I2 (ancla 5000,
    // de unas 600 pb, con la última base del cuerpo distinta del ancla).
    let inversion = (1500..)
        .find(|n| complement(chr1[2000]) != chr1[2000 + n - 1])
        .unwrap();
    let duplication = (600..).find(|n| chr1[4999] != chr1[5000 + n - 1]).unwrap();
    // Y una dispersa de I1 copia 2 de unas 500 pb de chr1 (desde la 6500,
    // con tractos) a chr2, tras la 1500: sus tractos están en chr2 y su
    // microsatélite, en chr1 (la última base copiada no repite el ancla).
    let dispersed = (500..).find(|n| chr1[6500 + n - 2] != chr2[1499]).unwrap();
    fs::write(
        dir.join("sv.tsv"),
        format!(
            "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\tsource_contig\t\
             source_position\torientation\n\
             I1\t1\tchr1\t2000\tINV\t{inversion}\t.\t.\t.\t.\n\
             I2\t2\tchr1\t5000\tDUP\t{duplication}\t3\t.\t.\t.\n\
             I1\t2\tchr2\t1500\tDISP\t{dispersed}\t.\tchr1\t6500\t+\n"
        ),
    )
    .unwrap();
    let config = r#"
[reference]
fasta = "ref.fa"
[[populations]]
id = "P"
individual_ids = ["I1", "I2"]
[microsatellites]
mean_steps = 0.0
[reads]
coverage = 40
read_length = 100
errors = false
[reads.stutter]
step_weights = [0.1, 0.2, 0.4, 0.3]
rates = [0.6, 0.6, 0.6, 0.6, 0.6, 0.6]
write_events = true
[reads.pcr]
duplicate_fraction = 0.4
cycles = 15
efficiency = 0.9
homopolymer_pcr_fold = 10.0
[reads.chimeras]
rate = 0.4
[structural]
list = "sv.tsv"
[output]
haplotypes = true
"#;
    let out = run_named(&dir, "run", config, 2);
    let length = 100;
    let (mut two_tracts, mut second_piece, mut clonal, mut inverted, mut pairs_seen) =
        (0, 0, 0, 0, 0);
    let (mut elsewhere, mut in_chr2) = (0, 0);
    for id in ["I1", "I2"] {
        let haplotypes: BTreeMap<String, Vec<u8>> = fasta_records(
            &fs::read_to_string(out.join("haplotypes").join(format!("{id}.fa"))).unwrap(),
        )
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect();
        let reference: BTreeMap<String, Vec<u8>> =
            fasta_records(&fs::read_to_string(out.join("reference.fa")).unwrap())
                .into_iter()
                .map(|(name, lines)| (name, lines.concat().into_bytes()))
                .collect();
        let haplotype = |copy: &str, sequence: &str| -> &Vec<u8> {
            &haplotypes[&format!("{id}#{copy}#{sequence}")]
        };
        let mut by_pair: BTreeMap<u64, Vec<Row>> = BTreeMap::new();
        for row in table(&out, id) {
            by_pair.entry(row.pair).or_default().push(row);
        }
        let r1 = read_gz(&out.join("reads").join(format!("{id}_R1.fastq.gz")));
        let r2 = read_gz(&out.join("reads").join(format!("{id}_R2.fastq.gz")));
        let r1: Vec<&str> = r1.lines().collect();
        let r2: Vec<&str> = r2.lines().collect();
        for (one, two) in r1.chunks(4).zip(r2.chunks(4)) {
            pairs_seen += 1;
            let name = &one[0][1..];
            let f: Vec<&str> = name.split(':').collect();
            let (s1, h1, s2, h2): (usize, &str, usize, &str) =
                (f[3].parse().unwrap(), f[4], f[5].parse().unwrap(), f[6]);
            let pair: u64 = f[7].parse().unwrap();
            let left = s1.min(s2);
            let insert = s1.abs_diff(s2) + length;
            let first = haplotype(f[1], f[2]);
            // Por trozo: haplotipo, primera base del trozo en él (base 0),
            // y dónde empieza y acaba el trozo en la molécula.
            let mut pieces: Vec<Piece<'_>> = Vec::new();
            if f[9] == "-" {
                pieces.push((first, left - 1, 0, insert, f[1].to_owned(), f[2].to_owned()));
            } else {
                let c: Vec<&str> = f[9].split(',').collect();
                let (start, junction): (usize, usize) =
                    (c[2].parse().unwrap(), c[3].parse().unwrap());
                pieces.push((
                    first,
                    left - 1,
                    0,
                    junction,
                    f[1].to_owned(),
                    f[2].to_owned(),
                ));
                pieces.push((
                    haplotype(c[0], c[1]),
                    start - 1,
                    junction,
                    insert,
                    c[0].to_owned(),
                    c[1].to_owned(),
                ));
            }
            let mut molecule = Vec::with_capacity(insert + 20);
            for (bases, from, start, end, ..) in &pieces {
                molecule.extend_from_slice(&bases[*from..*from + (end - start)]);
            }
            let rows = by_pair.remove(&pair).unwrap_or_default();
            two_tracts += usize::from(rows.iter().filter(|r| r.piece == 1).count() >= 2);
            let mut shift: isize = 0;
            for row in &rows {
                let (bases, from, start, end, copy, sequence) = &pieces[usize::from(row.piece) - 1];
                assert_eq!(
                    (row.copy.to_string(), &row.sequence),
                    (copy.clone(), sequence),
                    "{row:?}"
                );
                let motif = row.motif.as_bytes();
                // El microsatélite de la fila, en la referencia: tras su
                // ancla empieza una tirada de su motivo (o del complementario
                // inverso, si el tracto está invertido) y el ancla no la
                // sigue (los tractos de esta referencia son puros).
                let repeat = &reference[&row.repeat_sequence];
                let anchor = row.repeat_position - 1;
                let rc = reverse_complement(motif);
                let read_as = if rotation_at(repeat, anchor + 1, motif) {
                    motif
                } else {
                    &rc[..]
                };
                assert!(
                    rotation_at(repeat, anchor + 1, read_as)
                        && repeat[anchor] != repeat[anchor + read_as.len()],
                    "{name}: {row:?} is not the anchor of a repeat"
                );
                elsewhere += usize::from(row.sequence != row.repeat_sequence);
                in_chr2 += usize::from(row.repeat_sequence == "chr2");
                let ts = row.tract_start - 1;
                assert!(rotation_at(bases, ts, motif), "{name}: {row:?}");
                let mut te = ts + motif.len();
                while te < bases.len() && bases[te] == bases[te - motif.len()] {
                    te += 1;
                }
                // Tractos puros con flancos que los cortan: el final
                // publicado (base 1, cerrado) es el de la tirada pura que
                // empieza en `tract_start`.
                assert_eq!(row.tract_end, te, "{name}: {row:?}");
                // La parte del tracto en el trozo, en coordenadas de la
                // molécula, desplazada por los pasos anteriores.
                let window_start = (ts.max(*from) - from + start) as isize + shift;
                let window_end = (te.min(from + (end - start)) - from + start) as isize + shift;
                let (ws, mut we) = (window_start as usize, window_end as usize);
                let delta = apply(&mut molecule, ws, we, motif, row.clonal);
                we = (we as isize + delta) as usize;
                let total = delta + apply(&mut molecule, ws, we, motif, row.steps);
                shift += total;
                second_piece += usize::from(row.piece == 2);
                clonal += usize::from(row.clonal != 0);
                inverted += usize::from(
                    ["T", "GT", "TG", "CTT", "TTC", "TCT"].contains(&row.motif.as_str()),
                );
            }
            let read = |start: usize, strand: &str| -> Vec<u8> {
                if start == left {
                    assert_eq!(strand, "+", "{name}");
                    molecule[..length].to_vec()
                } else {
                    assert_eq!(strand, "-", "{name}");
                    reverse_complement(&molecule[molecule.len() - length..])
                }
            };
            assert_eq!(one[1].as_bytes(), read(s1, h1), "{name} R1");
            assert_eq!(two[1].as_bytes(), read(s2, h2), "{name} R2");
        }
        assert!(by_pair.is_empty(), "rows without a pair in {id}");
    }
    assert!(
        pairs_seen > 1000
            && two_tracts >= 500
            && second_piece >= 500
            && clonal >= 300
            && inverted >= 100
            && elsewhere >= 40
            && in_chr2 >= 500,
        "fixture not saturated: {pairs_seen} {two_tracts} {second_piece} {clonal} {inverted} \
         {elsewhere} {in_chr2}"
    );
}

/// La referencia de estrés del revisor de la versión 0.5.0 (hallazgo B-2,
/// `make_stress_ref.py` con semilla 7), escrita aquí sin Python: los mismos
/// bloques de microsatélites compuestos, impuros y pegados, con los mismos
/// huecos entre ellos y las mismas secuencias (con N en `chrA`, una más
/// corta que el inserto mínimo y otra de 900 pb), sobre un fondo
/// pseudoaleatorio. Las elecciones al azar salen de un generador
/// congruencial en vez del de Python, así que las bases no son las del
/// revisor; la estructura sí.
fn stress_reference() -> String {
    let rep = |parts: &[(&str, usize)]| -> Vec<u8> {
        parts
            .iter()
            .flat_map(|(unit, count)| unit.repeat(*count).into_bytes())
            .collect()
    };
    let blocks: Vec<Vec<u8>> = vec![
        rep(&[("A", 12), ("T", 12)]),
        rep(&[("CA", 10), ("GT", 10)]),
        rep(&[("CA", 10), ("A", 12)]),
        rep(&[("A", 8), ("TA", 7), ("T", 1)]),
        rep(&[("AC", 5), ("AT", 1), ("AC", 6)]),
        rep(&[("AAG", 10)]),
        rep(&[("AGAT", 8)]),
        rep(&[("AAAAG", 6)]),
        rep(&[("AAAAAG", 5)]),
        rep(&[("A", 20)]),
        rep(&[("T", 30)]),
        rep(&[("AC", 17)]),
        rep(&[("AC", 25)]),
        rep(&[("G", 15)]),
        rep(&[("AG", 9), ("AC", 9), ("AT", 9)]),
        rep(&[("AAT", 7), ("AAC", 7)]),
        rep(&[("A", 9), ("C", 1), ("A", 9)]),
        rep(&[("CAG", 6), ("CAA", 1), ("CAG", 6)]),
        rep(&[("TTTTA", 7)]),
        rep(&[("A", 40)]),
        rep(&[("AT", 40)]),
    ];
    let mut state: u64 = 7;
    let mut below = |n: usize| -> usize {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 33) % n as u64) as usize
    };
    let mut fasta = String::new();
    for (index, (name, length, with_n)) in [
        ("chrA", 30_000, true),
        ("chrB", 12_000, false),
        ("corta", 300, false),
        ("mini", 100, false),
        ("chrC", 900, false),
    ]
    .into_iter()
    .enumerate()
    {
        let mut bases = lcg_bases(length, 700 + index as u64);
        let (mut at, mut i) = (150, 0);
        while at + 300 < length {
            let block = &blocks[(i * 5 + below(blocks.len())) % blocks.len()];
            bases[at..at + block.len()].copy_from_slice(block);
            at += block.len() + [3, 20, 60, 90, 140, 260][below(6)];
            i += 1;
        }
        if with_n {
            for p in [length / 3, 2 * length / 3] {
                bases[p..p + 25].fill(b'N');
            }
            bases[length / 2] = b'N';
        }
        fasta.push_str(&format!(">{name}\n{}\n", String::from_utf8(bases).unwrap()));
    }
    fasta
}

/// **Caso límite 133: el final del tracto** (`tract_end`, decisión del
/// responsable del 15/11/2026, opción (a) del hallazgo B-2 de la revisión
/// de la versión 0.5.0). Sin `tract_end`, el final de un tracto **impuro**
/// (`A×13 CC A×40`) solo se deducía del alelo de su registro en la verdad;
/// si no lo tiene (todas las copias como la referencia), no había forma de
/// rehacer la lectura: el paso cae en la tirada más larga, que puede estar
/// decenas de bases a la derecha de `tract_start`. El escenario del revisor
/// (su referencia de estrés, dos individuos, sin deslizamiento, tartamudeo
/// a 0,5 y sin errores; la verdad sale **sin ningún registro**) dejaba 134
/// de 5711 parejas con filas sin poder rehacerse.
///
/// Con la columna, cada pareja se rehace desde el haplotipo, el nombre y
/// sus filas, con la ventana `[tract_start, tract_end]`. **Fixture
/// saturado:** se exige que la verdad no tenga registros y que al menos 50
/// parejas **no** se rehagan si el final se toma de la tirada pura que
/// empieza en `tract_start` (medido: 95 de 6248 parejas con filas, sobre
/// 8640). Muere si `tract_end` desaparece (la tabla tiene 11 columnas) o si
/// da el final de la primera tirada en vez del del tracto.
#[test]
fn the_tract_end_rebuilds_the_reads_of_impure_tracts_without_a_record() {
    let dir = workdir("stutter_events_tract_end");
    fs::write(dir.join("ref.fa"), stress_reference()).unwrap();
    let config = r#"
[reference]
fasta = "ref.fa"
[[populations]]
id = "P"
size = 2
[microsatellites]
mean_steps = 0.0
[reads]
coverage = 30
errors = false
[reads.stutter]
step_weights = [0.1, 0.2, 0.4, 0.3]
rates = [0.5, 0.5, 0.5, 0.5, 0.5, 0.5]
write_events = true
[output]
haplotypes = true
"#;
    let out = run_named(&dir, "run", config, 2);
    assert!(
        common::vcf_records(&read_gz(&out.join("truth.vcf.gz"))).is_empty(),
        "no microsatellite may have its own record"
    );
    let length = 150;
    let (mut with_rows, mut needs_end, mut pairs_seen) = (0, 0, 0);
    for id in ["P_1", "P_2"] {
        let haplotypes: BTreeMap<String, Vec<u8>> = fasta_records(
            &fs::read_to_string(out.join("haplotypes").join(format!("{id}.fa"))).unwrap(),
        )
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect();
        let mut by_pair: BTreeMap<u64, Vec<Row>> = BTreeMap::new();
        for row in table(&out, id) {
            by_pair.entry(row.pair).or_default().push(row);
        }
        let r1 = read_gz(&out.join("reads").join(format!("{id}_R1.fastq.gz")));
        let r2 = read_gz(&out.join("reads").join(format!("{id}_R2.fastq.gz")));
        let r1: Vec<&str> = r1.lines().collect();
        let r2: Vec<&str> = r2.lines().collect();
        for (one, two) in r1.chunks(4).zip(r2.chunks(4)) {
            pairs_seen += 1;
            let name = &one[0][1..];
            let f: Vec<&str> = name.split(':').collect();
            let (s1, s2): (usize, usize) = (f[3].parse().unwrap(), f[5].parse().unwrap());
            let left = s1.min(s2);
            let insert = s1.abs_diff(s2) + length;
            let bases = &haplotypes[&format!("{id}#{}#{}", f[1], f[2])];
            let rows = by_pair.remove(&f[7].parse().unwrap()).unwrap_or_default();
            with_rows += usize::from(!rows.is_empty());
            // La molécula rehecha con el final de cada tracto que da `end`,
            // y sus dos lecturas en el orden de R1 y R2; `None` si con ese
            // final la parte del tracto en la molécula no tiene ninguna
            // tirada del motivo.
            let rebuild = |end: &dyn Fn(&Row) -> usize| -> Option<(Vec<u8>, Vec<u8>)> {
                let from = left - 1;
                let mut molecule = bases[from..from + insert].to_vec();
                let mut shift: isize = 0;
                for row in &rows {
                    assert_eq!((row.piece, row.clonal), (1, 0), "{name}: {row:?}");
                    let motif = row.motif.as_bytes();
                    let (ts, te) = (row.tract_start - 1, end(row));
                    if te <= from {
                        return None;
                    }
                    let ws = ((ts.max(from) - from) as isize + shift) as usize;
                    let we = ((te.min(from + insert) - from) as isize + shift) as usize;
                    longest(&molecule[ws..we.max(ws)], motif)?;
                    shift += apply(&mut molecule, ws, we, motif, row.steps);
                }
                let forward = molecule[..length].to_vec();
                let backward = reverse_complement(&molecule[molecule.len() - length..]);
                Some(if s1 == left {
                    (forward, backward)
                } else {
                    (backward, forward)
                })
            };
            let published = rebuild(&|row: &Row| row.tract_end).expect("a run in every tract");
            assert_eq!(
                (one[1].as_bytes(), two[1].as_bytes()),
                (&published.0[..], &published.1[..]),
                "{name}: {rows:?}"
            );
            // El final que se deducía sin la columna: el de las unidades
            // completas de la tirada pura que empieza en `tract_start`.
            let pure = rebuild(&|row: &Row| {
                let (ts, p) = (row.tract_start - 1, row.motif.len());
                let mut te = ts + p;
                while te < bases.len() && bases[te] == bases[te - p] {
                    te += 1;
                }
                ts + (te - ts) / p * p
            });
            needs_end += usize::from(pure != Some(published));
        }
        assert!(by_pair.is_empty(), "rows without a pair in {id}");
    }
    assert!(
        needs_end >= 50,
        "fixture not saturated: {needs_end} of {with_rows} pairs with rows ({pairs_seen} pairs)"
    );
}

/// **Caso límite 122, la tabla:** con `write_events`, los FASTQ y todo lo
/// demás salen idénticos byte a byte a los de sin la clave, salvo
/// `scenario.json`, que solo gana `parameters.reads.stutter.write_events`;
/// sin la clave no hay tabla ni clave. La tabla y los FASTQ salen idénticos
/// con 1 y con 8 hilos. Muere si anotar gasta una palabra del flujo del
/// tartamudeo, si la clave se publica siempre o si el orden de las filas
/// depende del hilo.
#[test]
fn the_stutter_table_changes_no_other_byte() {
    let dir = workdir("stutter_events_identity");
    let without = SCENARIO.replace("write_events = true\n", "");
    assert_ne!(without, SCENARIO);
    let off = SCENARIO.replace("write_events = true", "write_events = false");
    let with = tree(&run_named(&dir, "with", SCENARIO, 1));
    let with8 = tree(&run_named(&dir, "with8", SCENARIO, 8));
    assert_eq!(with, with8);
    let plain = tree(&run_named(&dir, "without", &without, 8));
    assert_eq!(plain, tree(&run_named(&dir, "off", &off, 3)));
    assert!(
        !plain
            .keys()
            .any(|p| p.to_string_lossy().ends_with("_stutter.tsv"))
    );
    let tables = with
        .keys()
        .filter(|p| p.to_string_lossy().ends_with("_stutter.tsv"))
        .count();
    assert_eq!(tables, 5);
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
    assert!(
        absent["parameters"]["reads"]["stutter"]
            .get("write_events")
            .is_none()
    );
    assert_eq!(
        published["parameters"]["reads"]["stutter"]["write_events"],
        serde_json::json!(true)
    );
    published["parameters"]["reads"]["stutter"]
        .as_object_mut()
        .unwrap()
        .remove("write_events");
    assert_eq!(published, absent);
}
