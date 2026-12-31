//! **Los cruces con estructurales y microsatélites** (versión 3, entrega
//! 28; `design/especificaciones-version-3-0.1.md`, V3-HER-01 a 06 y sección
//! 14): identidad de cada copia con sus parentales, también lo que inserta
//! una duplicación heredada y lo que un estructural anuló en el parental;
//! huellas en que las dos copias difieren, que descartan los
//! entrecruzamientos, y las que llevan las dos, que los desplazan; las
//! garantías de las semillas; el tartamudeo de los descendientes y los
//! parentales de `[founders]`. La puerta externa está en
//! `tests/external_gate.rs`.
//!
//! Los oráculos son de la prueba ([`common::crosses`]): los haplotipos
//! parentales cortados por `ancestry.tsv`, no el código de gps. La prueba con
//! `[founders]` necesita uv.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::crosses::{
    BLOCKS, BLOCKS_LENGTH, INHERITED_SEQUENCES, Tract, alleles, block, block_fixture,
    check_inherited_copies, check_tracts, cross, dense_inherited, inherited_crosses,
    inherited_fixture, parent_borders, read_ancestry, read_truth_columns,
};
use common::founders::{
    CONSTANT_MODEL, FoundersCase, founders_config, generate_with, with_conversion,
    with_microsatellites,
};
use common::{read_gz, run_ok, tree, vcf_records, workdir};

const RATE: &str = "recombination_rate = 1e-4";

/// Escribe `<name>.toml` en `dir` y lo ejecuta con `threads` hilos en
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

/// El parental del que viene la base `at` (en base 1) de `sequence`, por
/// `(individuo, copia)`, en los individuos de los cruces, sin los del cruce
/// `I`, cuyos parentales son los purificados.
fn origins(tracts: &[Tract], sequence: &str, at: usize) -> BTreeMap<(String, usize), String> {
    tracts
        .iter()
        .filter(|t| !t.individual.starts_with("I_"))
        .filter(|t| t.sequence == sequence && t.start <= at && at <= t.end)
        .map(|t| ((t.individual.clone(), t.copy), t.parent.clone()))
        .collect()
}

/// **Alelos y procedencia con estructurales y microsatélites** (V3-VAL-01;
/// V3-HER-04 a 06), con [`inherited_fixture`], explícito y con simbólicos y
/// divergencia, y los cinco diseños: cada copia de cada individuo de un
/// cruce es, por secuencia, la unión de los trozos de haplotipo parental que
/// da `ancestry.tsv`, y lleva en cada registro el alelo de su copia parental
/// ([`check_inherited_copies`]).
///
/// Cubre las dos filas de la sección 14.5 de esta entrega, y la prueba exige
/// que se den: descendientes con la dispersa de `P1_1` y el origen de
/// `P2_1` (con otros alelos dentro y en sus bordes), y con el origen de
/// `P1_1` sin la dispersa. Mueren: lo insertado recalculado con los alelos
/// del descendiente; los alelos tomados sin anular (la deleción que cruza el
/// borde del origen reaparece en quien no lleva la dispersa); y anular otra
/// vez en el descendiente (se pierde en quien lleva la dispersa con el
/// origen de `P2_1`). Los recuentos de los estructurales de `scenario.json`
/// son los de `[[populations]]`, los mismos que sin cruces.
#[test]
fn structurals_and_repeats_are_inherited_as_they_were_in_the_parent() {
    for symbolic in [false, true] {
        let dir = workdir(&format!("crosses_structural_identity_{symbolic}"));
        let head = inherited_fixture(&dir, symbolic);
        let output = "[output]\nhaplotypes = true\n";
        let alone = run(&dir, "alone", &format!("{head}{output}"), 2);
        let config = format!("{head}{}{output}", inherited_crosses());
        let out = run(&dir, "out", &config, 3);
        let borders = check_inherited_copies(&out);
        assert!(borders > 60, "{borders}");
        let tracts = read_ancestry(&out);
        // El destino de la dispersa (`chr2:500`) y su origen
        // (`chr1:3501-3700`), de parentales distintos en los dos sentidos.
        let destination = origins(&tracts, "chr2", 500);
        let origin = origins(&tracts, "chr1", 3600);
        let count = |to: &str, from: &str| {
            destination
                .iter()
                .filter(|(copy, parent)| *parent == to && origin[*copy] == from)
                .count()
        };
        assert!(count("P1_1", "P2_1") >= 5, "{}", count("P1_1", "P2_1"));
        assert!(count("P2_1", "P1_1") >= 5, "{}", count("P2_1", "P1_1"));
        // Los parentales están como dice el fixture: la deleción que cruza
        // el origen, anulada en `P1_1` y no en `P2_1`; registros con `*`; y
        // microsatélites en que los parentales difieren.
        let (samples, records) = read_truth_columns(&out);
        assert_eq!(samples[..2], ["P1_1", "P2_1"]);
        let crossing = records
            .iter()
            .find(|r| r[0] == "chr1" && r[1] == "3499")
            .unwrap();
        assert_eq!(crossing[9..11], ["0|0", "1|1"]);
        let stars = records.iter().filter(|r| r[4].contains('*')).count();
        assert!(stars >= 2, "{stars}");
        let repeats = records
            .iter()
            .filter(|r| r[7].starts_with("RN=") && r[9] != r[10])
            .count();
        assert!(repeats >= 3, "{repeats}");
        let symbolic_records = records.iter().filter(|r| r[4].contains('<')).count();
        assert_eq!(symbolic_records >= 4, symbolic, "{symbolic_records}");
        // Nada se cuenta dos veces: ni lo anulado ni la divergencia.
        let (alone, crossed) = (scenario_json(&alone), scenario_json(&out));
        assert_eq!(
            alone["counts"]["structural"],
            crossed["counts"]["structural"]
        );
        assert!(
            alone["counts"]["structural"]["small_alleles_cancelled"]
                .as_u64()
                .unwrap()
                > 10
        );
    }
}

/// Las columnas fijas y las `keep` primeras muestras de cada registro.
fn trimmed(out: &Path, keep: usize) -> Vec<String> {
    vcf_records(&read_gz(&out.join("truth.vcf.gz")))
        .iter()
        .map(|record| {
            let fields: Vec<&str> = record.split('\t').take(9 + keep).collect();
            fields.join("\t")
        })
        .collect()
}

/// **Añadir `[[crosses]]` no cambia lo de `[[populations]]`** (V3-VAL-02 y
/// la primera garantía de V3-SEM-02), entre variación densa y sorteada
/// ([`dense_inherited`], con cinco semillas): los registros de la verdad
/// recortados a las columnas de `[[populations]]`, y los haplotipos, cadenas,
/// lecturas y tablas de tartamudeo de sus individuos son los mismos bytes.
/// Y, con los mismos escenarios, la identidad de cada copia de los
/// descendientes (V3-VAL-01) y sus tramos bien formados. Los estructurales
/// al azar solo eligen portadores entre los de `[[populations]]`
/// (V3-HER-07): si un descendiente llevara uno suyo, su columna no sería la
/// de su parental. Muere si un registro de un descendiente mezcla dos
/// copias (los grupos sin las zonas de los estructurales o sin los
/// microsatélites).
#[test]
fn crosses_with_random_structurals_leave_the_populations_unchanged() {
    let crosses = [
        cross("X", "f1", 6, RATE, ""),
        cross("F", "f2", 15, RATE, ""),
        cross("R", "ril", 8, RATE, "generation = 5\n"),
        cross("I", "backcross", 6, RATE, "inbred_parents = true\n"),
    ]
    .concat()
    .replace("\"P2_1\"", "\"P2_2\"");
    let tail = "[reads]\ncoverage = 1.0\n[reads.stutter]\nstep_weights = [0.05, 0.15, 0.6, \
                0.2]\nwrite_events = true\n[output]\n\
                haplotypes = true\nchain = true\n";
    let mut borders = 0;
    for seed in ['1', '2', '3', '4', '5'] {
        let dir = workdir(&format!("crosses_structural_populations_{seed}"));
        let head = dense_inherited(seed);
        let alone = run(&dir, "alone", &format!("{head}{tail}"), 2);
        let crossed = run(&dir, "crossed", &format!("{head}{crosses}{tail}"), 3);
        assert_eq!(trimmed(&crossed, 4), trimmed(&alone, 4), "seed {seed}");
        let (alone_files, crossed_files) = (tree(&alone), tree(&crossed));
        let mut compared = 0;
        for (path, bytes) in &alone_files {
            if path.starts_with("reads") || path.starts_with("haplotypes") {
                assert_eq!(&crossed_files[path], bytes, "{}", path.display());
                compared += 1;
            }
        }
        // Dos FASTQ, la tabla, el FASTA y las cadenas de cuatro individuos.
        assert_eq!(compared, 4 * 5);
        assert_eq!(
            scenario_json(&alone)["counts"]["structural"],
            scenario_json(&crossed)["counts"]["structural"]
        );
        borders += check_inherited_copies(&crossed);
        let mut members: Vec<String> = (1..=6).map(|n| format!("X_{n}")).collect();
        members.push("F_F1".into());
        members.extend((1..=15).map(|n| format!("F_{n:02}")));
        members.push("R_F1".into());
        members.extend((1..=8).map(|n| format!("R_{n}")));
        members.extend(["I_A".into(), "I_B".into(), "I_F1".into()]);
        members.extend((1..=6).map(|n| format!("I_{n}")));
        check_tracts(
            &read_ancestry(&crossed),
            &[("chr1", 8000), ("chr2", 6000)],
            &members,
            |id| match id {
                "I_A" => ["P1_1".into(), "P1_1".into()],
                "I_B" => ["P2_2".into(), "P2_2".into()],
                _ if id.starts_with("I_") => ["I_A".into(), "I_B".into()],
                _ => ["P1_1".into(), "P2_2".into()],
            },
        );
    }
    assert!(borders > 100, "{borders}");
}

/// Si un borde que empieza en la base `start` (base 1) cae dentro de un
/// bloque de [`block_fixture`]; en su final justo (la base siguiente a la
/// última) no.
fn inside_a_block(start: usize) -> bool {
    (0..BLOCKS).any(|index| {
        let (anchor, last) = block(index);
        anchor < start && start <= last
    })
}

/// **Huellas en que las dos copias difieren** (V3-HER-02; V3-VAL-14), con el
/// fixture saturado: `P1_1` lleva en sus dos copias 20 estructurales que
/// cubren 8920 de los 9999 huecos de `chr1`, y `P2_1` ninguno. En los 800
/// gametos de la planta F1 (una F2 de 400, un Morgan por secuencia), ningún
/// borde cae dentro de un bloque; los descartados son la fracción cubierta
/// de los sorteados en `chr1`, y ninguno se desplaza; y la longitud
/// realizada, contada en `ancestry.tsv`, baja a la fracción no cubierta:
/// 0,108 Morgan, dentro de 4 errores típicos (0,046; falsa alarma 6·10⁻⁵).
/// `chr2`, sin nada, sigue en 1 (0,141).
///
/// Mueren: desplazar en vez de descartar (cada bloque pone un borde en su
/// final cuando le caen un número impar de cortes: unos 0,96 Morgan) y no
/// descartar (1 Morgan, con bordes dentro). En la meiosis de `P1_1`, cuyas
/// dos copias llevan los mismos, no se descarta ninguno: los de la planta F1
/// solo pueden desplazarse.
#[test]
fn crossovers_inside_differing_structurals_are_discarded() {
    let dir = workdir("crosses_structural_saturated");
    let head = block_fixture(&dir, &[("P1_1", 1), ("P1_1", 2)], "", |_| String::new());
    let config = format!("{head}{}", cross("F", "f2", 400, RATE, ""));
    let out = run(&dir, "out", &config, 2);
    let tracts = read_ancestry(&out);
    let borders = |sequence: &str| {
        let kept = |t: &Tract| t.individual != "F_F1" && t.sequence == sequence;
        parent_borders(&tracts, kept)
    };
    let covered = (0..BLOCKS).map(|i| block(i).1 - block(i).0).sum::<usize>();
    assert_eq!(covered, 8920);
    let mean = |borders: &[Vec<usize>]| {
        assert_eq!(borders.len(), 800);
        borders.iter().map(Vec::len).sum::<usize>() as f64 / 800.0
    };
    let near = |observed: f64, expected: f64| {
        let error = (expected / 800.0).sqrt();
        assert!(
            (observed - expected).abs() < 4.0 * error,
            "{observed} instead of {expected}"
        );
    };
    let on_blocks = borders("chr1");
    assert!(
        !on_blocks
            .iter()
            .flatten()
            .any(|start| inside_a_block(*start))
    );
    let gaps = BLOCKS_LENGTH - 1;
    near(mean(&on_blocks), (gaps - covered) as f64 * 1e-4);
    near(mean(&borders("chr2")), gaps as f64 * 1e-4);
    let crossovers = &scenario_json(&out)["crosses"][0]["crossovers"];
    let descendants = &crossovers["generations"][0];
    assert_eq!(descendants["shifted"], 0, "{crossovers}");
    // De los sorteados en las dos secuencias, la mitad son de `chr1`.
    let drawn = descendants["drawn"].as_f64().unwrap();
    let discarded = descendants["discarded"].as_f64().unwrap();
    let expected = covered as f64 / (2.0 * gaps as f64);
    let error = (expected * (1.0 - expected) / drawn).sqrt();
    assert!(
        (discarded / drawn - expected).abs() < 4.0 * error,
        "{crossovers}"
    );
    assert_eq!(crossovers["f1_plant"]["discarded"], 0, "{crossovers}");
}

/// **El mismo estructural en las dos copias desplaza, no descarta**
/// (V3-HER-02), en los gametos de `P1_1`, cuyas dos copias llevan los 20
/// bloques de [`block_fixture`]: 300 F1, con los bordes entre sus dos copias
/// parentales. Ningún borde cae dentro de un bloque.
///
/// - Con las copias iguales, no se descarta ninguno, y los bordes se
///   amontonan en el final de los bloques de las tres clases.
/// - Con un SNP dentro del cuerpo de cada duplicación solo en la copia 1, lo
///   que insertan difiere: sus bloques descartan, y los demás siguen
///   desplazando.
/// - Con divergencia en las duplicaciones, lo mismo: cada copia tiene la
///   suya.
///
/// Muere si «el mismo» se decide solo por clase, ancla y longitud, sin lo
/// insertado (el segundo y el tercer caso), o por el índice en el plan, que
/// es distinto en cada copia (el primero).
#[test]
fn the_same_structural_in_both_copies_shifts_and_a_different_insert_discards() {
    let dir = workdir("crosses_structural_same");
    let copies = [("P1_1", 1), ("P1_1", 2)];
    let snps = |bases: &[u8]| {
        (0..BLOCKS)
            .filter(|index| index % 3 == 2)
            .map(|index| {
                let at = block(index).0 + 200;
                let alternate = common::snp_base(bases, at) as char;
                format!(
                    "P1_1\t1\tchr1\t{at}\t{}\t{alternate}\n",
                    bases[at - 1] as char
                )
            })
            .collect::<String>()
    };
    let diverged = "[structural.tandem_duplications]\nmean = 0.0\ndivergence = 0.05\n";
    for (name, with_snps, divergence) in [
        ("same", false, ""),
        ("changed", true, ""),
        ("diverged", false, diverged),
    ] {
        let head = block_fixture(&dir, &copies, "", |bases| {
            if with_snps {
                snps(bases)
            } else {
                String::new()
            }
        });
        let config = format!("{head}{divergence}{}", cross("X", "f1", 300, RATE, ""));
        let out = run(&dir, name, &config, 2);
        // Por clase, los bordes en el final justo de sus bloques.
        let mut ends = [0; 3];
        for tract in read_ancestry(&out) {
            if tract.copy == 1 && tract.sequence == "chr1" && tract.start > 1 {
                assert!(!inside_a_block(tract.start), "{name}: {tract:?}");
                if let Some(index) = (0..BLOCKS).find(|i| block(*i).1 + 1 == tract.start) {
                    ends[index % 3] += 1;
                }
            }
        }
        let crossovers = scenario_json(&out)["crosses"][0]["crossovers"]["generations"][0].clone();
        let discarded = crossovers["discarded"].as_u64().unwrap();
        // Unos 0,043 bordes por bloque y gameto: 90 en los siete bloques de
        // deleción y en los siete de inversión, y 77 en los seis de
        // duplicación.
        assert!(ends[0] > 50 && ends[1] > 50, "{name}: {ends:?}");
        if name == "same" {
            assert_eq!(discarded, 0, "{crossovers}");
            assert!(ends[2] > 40, "{name}: {ends:?}");
        } else {
            // Los sorteados en los seis bloques: 300 × 6 × 446 × 10⁻⁴ = 80.
            assert!((45..=120).contains(&discarded), "{name}: {crossovers}");
            // Que uno caiga por azar en el final justo de un bloque de
            // duplicación: 300 × 6 × 10⁻⁴ = 0,18 esperados.
            assert!(ends[2] <= 3, "{name}: {ends:?}");
        }
    }
}

/// **El origen de una dispersa que solo lleva una copia desplaza** (V3-HER-01
/// y 02): `P1_1` lleva en su copia 1 una dispersa cuyo origen son las bases
/// 101 a 9000 de `chr2` y cuyo destino está en `chr1`. En los gametos de
/// `P1_1`, ningún borde cae dentro del origen, los cortes que le caen van a
/// la base 9001 y no se descarta ninguno. Muere si el origen no entra en el
/// grupo (bordes dentro) y si se trata como una huella en que las copias
/// difieren (descartados).
#[test]
fn crossovers_inside_a_dispersed_origin_move_to_its_end() {
    let dir = workdir("crosses_structural_origin");
    // El fixture pone una A en el ancla (`chr1:50`) y una C en la última
    // base del origen (`chr2:9000`): la dispersa está normalizada.
    let row = "P1_1\t1\tchr1\t50\tDISP\t8900\t.\tchr2\t101\t+\n";
    let head = block_fixture(&dir, &[], row, |_| String::new());
    let out = run(
        &dir,
        "out",
        &format!("{head}{}", cross("X", "f1", 300, RATE, "")),
        2,
    );
    let mut at_the_end = 0;
    for tract in read_ancestry(&out) {
        if tract.copy == 1 && tract.sequence == "chr2" && tract.start > 1 {
            assert!(
                tract.start <= 101 || tract.start >= 9001,
                "a border inside the origin: {tract:?}"
            );
            at_the_end += usize::from(tract.start == 9001);
        }
    }
    // Un número impar de cortes en 0,89 Morgan: ½(1 − e^(−1,78)) = 0,416
    // por gameto, 125 de 300.
    assert!((90..=160).contains(&at_the_end), "{at_the_end}");
    let crossovers = &scenario_json(&out)["crosses"][0]["crossovers"]["generations"][0];
    assert_eq!(crossovers["discarded"], 0, "{crossovers}");
    assert!(
        crossovers["shifted"].as_u64().unwrap() > 200,
        "{crossovers}"
    );
}

/// **Los microsatélites agrupan su ancla y su tracto** (V3-HER-01): con
/// microsatélites largos plantados por toda la secuencia y ningún otro
/// locus, ningún borde cae dentro del ancla y el tracto de ninguno, con el
/// ancla de `microsatellites.tsv`, y hay cortes desplazados. Muere si los
/// grupos no llevan los tractos, o solo el tracto sin su ancla (los
/// desplazados de menos no se ven, pero sí los bordes entre el ancla y la
/// primera base).
#[test]
fn no_border_falls_inside_a_repeat() {
    let dir = workdir("crosses_structural_repeats");
    // 300 tractos (CA)×12 cada 33 bases: 24 de los 33 huecos son de un
    // tracto, y uno, el de entre el ancla y su primera base.
    let mut unit = b"GGATCTGAT".to_vec();
    unit.extend(b"CA".repeat(12));
    let mut bases = unit.repeat(300);
    bases.extend(b"GGATCTGAT");
    common::crosses::write_reference(&dir.join("ref.fa"), &[("chr1".into(), bases)]);
    let config = format!(
        "seed = \"{}\"\n[reference]\nfasta = \"ref.fa\"\n[[populations]]\nid = \"P1\"\nsize = 1\n\
         [[populations]]\nid = \"P2\"\nsize = 1\n[microsatellites]\nmean_steps = 1.0\n\
         write_tracts = true\n{}[output]\nhaplotypes = true\n",
        common::SEED,
        cross("F", "f2", 300, RATE, "")
    );
    let out = run(&dir, "out", &config, 2);
    let list = fs::read_to_string(out.join("microsatellites.tsv")).unwrap();
    let spans: Vec<(usize, usize)> = list
        .lines()
        .skip(1)
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            (f[1].parse().unwrap(), f[3].parse().unwrap())
        })
        .collect();
    assert_eq!(spans.len(), 300);
    let tracts = read_ancestry(&out);
    let borders: Vec<usize> = tracts.iter().map(|t| t.start).filter(|s| *s > 1).collect();
    assert!(borders.len() > 200, "{}", borders.len());
    for start in borders {
        assert!(
            !spans.iter().any(|(a, b)| *a < start && start <= *b),
            "a border inside a repeat: {start}"
        );
    }
    check_inherited_copies(&out);
}

/// **Subir `size` y añadir un cruce no cambian a los descendientes que ya
/// había**, tampoco con estructurales y microsatélites (segunda y cuarta
/// garantías de V3-SEM-02): con `F` de 999 a 1000 (que cambia el ancho de
/// sus nombres) y otro cruce delante, las filas de `ancestry.tsv` y las
/// columnas de la verdad de la planta F1 y de los 999 son las mismas.
#[test]
fn raising_size_or_adding_a_cross_keeps_the_descendants() {
    let dir = workdir("crosses_structural_size");
    let head = inherited_fixture(&dir, true);
    let f = |size: usize| cross("F", "f2", size, RATE, "");
    let small = run(&dir, "small", &format!("{head}{}", f(999)), 3);
    let other = cross(
        "W",
        "ril",
        5,
        RATE,
        "generation = 3\ninbred_parents = true\n",
    );
    let large = run(&dir, "large", &format!("{head}{other}{}", f(1000)), 3);
    let rename = |id: &str| match id.strip_prefix("F_") {
        Some(n) if n != "F1" => format!("F_{:04}", n.parse::<usize>().unwrap()),
        _ => id.to_owned(),
    };
    let expected: Vec<Tract> = read_ancestry(&small)
        .into_iter()
        .map(|t| Tract {
            individual: rename(&t.individual),
            ..t
        })
        .collect();
    let found: Vec<Tract> = read_ancestry(&large)
        .into_iter()
        .filter(|t| t.individual.starts_with("F_") && t.individual != "F_1000")
        .collect();
    assert_eq!(found, expected);
    let (small_samples, small_records) = read_truth_columns(&small);
    let (large_samples, large_records) = read_truth_columns(&large);
    assert_eq!(small_records.len(), large_records.len());
    let columns: Vec<(usize, usize)> = small_samples
        .iter()
        .enumerate()
        .map(|(column, sample)| {
            let renamed = rename(sample);
            let other = large_samples.iter().position(|s| *s == renamed).unwrap();
            (9 + column, 9 + other)
        })
        .collect();
    for (a, b) in small_records.iter().zip(&large_records) {
        assert_eq!(a[..9], b[..9]);
        assert!(columns.iter().all(|(i, j)| a[*i] == b[*j]), "{:?}", &a[..9]);
    }
}

/// **Mismos bytes con cualquier número de hilos** (sexta garantía de
/// V3-SEM-02), y **el tartamudeo y las cadenas de los descendientes**
/// (V3-LEC-01, V3-HER-05 y 06). Con [`inherited_fixture`], simbólico, y
/// todo lo que se escribe por individuo, con 1 y con 3 hilos.
///
/// - Los descendientes tartamudean en los microsatélites que heredan, y
///   también en las copias que añade la duplicación en tándem de `P1_1`:
///   en muchas copias de descendientes, ese microsatélite tartamudea en más
///   de un sitio del haplotipo.
/// - Sin recombinación (el cruce `Z`), cada copia de un descendiente es una
///   copia parental entera por secuencia, y sus cadenas son las de esa
///   copia, letra a letra salvo el nombre y el número de la cadena; también
///   las de lo que inserta la dispersa, cuyo origen está en otra secuencia y
///   puede venir de la otra copia parental.
#[test]
fn descendants_stutter_and_chain_like_their_parents_with_any_threads() {
    let dir = workdir("crosses_structural_threads");
    let head = inherited_fixture(&dir, true);
    let config = format!(
        "{head}{}[reads]\ncoverage = 6.0\n[reads.stutter]\nstep_weights = [0.05, 0.15, 0.6, \
         0.2]\nrates = [0.3, 0.3, 0.3, 0.3, 0.3, 0.3]\nwrite_events = true\n[output]\n\
         haplotypes = true\nchain = true\n",
        inherited_crosses()
    );
    let one = run(&dir, "one", &config, 1);
    let three = run(&dir, "three", &config, 3);
    assert_eq!(tree(&one), tree(&three));
    let document = scenario_json(&one);
    let events: u64 = document["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|i| i["population"] == "R")
        .map(|i| i["stutter_events"].as_u64().unwrap())
        .sum();
    assert!(events > 20, "{events}");
    // Las copias de descendientes que tartamudean en el microsatélite de
    // `chr1:2050` en más de un sitio de su haplotipo: llevan la duplicación.
    let members = document["individuals"].as_array().unwrap().iter();
    let duplicated: usize = members
        .filter(|i| !["P1", "P2"].contains(&i["population"].as_str().unwrap()))
        .map(|individual| {
            let id = individual["id"].as_str().unwrap();
            let table = fs::read_to_string(one.join(format!("reads/{id}_stutter.tsv"))).unwrap();
            let mut places: BTreeMap<String, Vec<String>> = BTreeMap::new();
            for line in table.lines().skip(1) {
                let f: Vec<&str> = line.split('\t').collect();
                if f[7] == "chr1" && f[8] == "2050" {
                    places
                        .entry(f[3].to_owned())
                        .or_default()
                        .push(f[5].to_owned());
                }
            }
            for list in places.values_mut() {
                list.sort_unstable();
                list.dedup();
            }
            places.values().filter(|list| list.len() > 1).count()
        })
        .sum();
    assert!(duplicated >= 10, "{duplicated}");

    // Las cadenas de cada haplotipo, sin su nombre ni su número.
    let chains = |id: &str| -> BTreeMap<String, Vec<String>> {
        let text = fs::read_to_string(one.join(format!("haplotypes/{id}.chain"))).unwrap();
        let mut by_haplotype: BTreeMap<String, Vec<String>> = BTreeMap::new();
        let mut name = String::new();
        for line in text.lines() {
            let mut fields: Vec<&str> = line.split(' ').collect();
            if fields[0] == "chain" {
                name = fields.remove(2).to_owned();
                fields.pop();
            }
            by_haplotype
                .entry(name.clone())
                .or_default()
                .push(fields.join(" "));
        }
        by_haplotype
    };
    let mut compared = 0;
    for tract in read_ancestry(&one) {
        if !tract.individual.starts_with("Z_") {
            continue;
        }
        let whole = INHERITED_SEQUENCES
            .iter()
            .any(|(id, length)| tract.sequence == *id && tract.end == *length);
        assert!(tract.start == 1 && whole, "{tract:?}");
        let own = &chains(&tract.individual)
            [&format!("{}#{}#{}", tract.individual, tract.copy, tract.sequence)];
        let parental = &chains(&tract.parent)
            [&format!("{}#{}#{}", tract.parent, tract.parent_copy, tract.sequence)];
        assert_eq!(own, parental, "{tract:?}");
        compared += 1;
    }
    assert_eq!(compared, 6 * 2 * 2);
}

/// **La heterocigosis de los parentales cuenta microsatélites y
/// estructurales** (V3-PAR-03): en cada grupo, los registros de la verdad
/// en que las dos copias del parental llevan alelos distintos y su fracción
/// sobre los del grupo, contados aquí en la verdad. Con
/// [`dense_inherited`], cada parental es heterocigoto en algún registro de
/// cada grupo y no en todos. Muere si alguno se cuenta en otro grupo.
#[test]
fn parent_heterozygosity_counts_repeats_and_structurals() {
    let dir = workdir("crosses_structural_heterozygosity");
    let head = dense_inherited('1');
    let config = format!("{head}{}", cross("X", "f1", 1, RATE, ""));
    let out = run(&dir, "out", &config, 2);
    let document = scenario_json(&out);
    let (samples, records) = read_truth_columns(&out);
    let group = |record: &[String]| match &record[7] {
        info if info.starts_with("SVTYPE=") => "structural",
        info if info.starts_with("RN=") => "microsatellites",
        _ => "snps_and_indels",
    };
    let parents = &document["crosses"][0]["parents_heterozygosity"];
    for (index, id) in ["P1_1", "P2_1"].iter().enumerate() {
        assert_eq!(parents[index]["individual"], *id);
        let column = 9 + samples.iter().position(|s| s == id).unwrap();
        for name in ["snps_and_indels", "microsatellites", "structural"] {
            let of_group: Vec<&Vec<String>> = records.iter().filter(|r| group(r) == name).collect();
            let heterozygous = of_group
                .iter()
                .filter(|r| {
                    let a = alleles(&r[column]);
                    a[0] != a[1]
                })
                .count();
            assert!(
                0 < heterozygous && heterozygous < of_group.len(),
                "{id} {name}: {heterozygous} of {}",
                of_group.len()
            );
            let found = &parents[index][name];
            assert_eq!(found["records"], heterozygous as u64, "{id} {name}");
            assert_eq!(
                found["fraction"].as_f64().unwrap(),
                heterozygous as f64 / of_group.len() as f64
            );
        }
    }
}

/// **Con parentales de `[founders]`** (V3-PAR-01), `structural_rate` y
/// microsatélites de la genealogía: un estructural de los fundadores que
/// llevan varias copias se guarda una vez con todas, y los descendientes se
/// suman a ellas. Una F2 y una RIL con los parentales purificados cumplen la
/// identidad (V3-VAL-01), y lo de los fundadores no cambia al añadirlas.
#[test]
fn founder_structurals_and_repeats_are_inherited() {
    let dir = workdir("crosses_structural_founders");
    let case = FoundersCase {
        ploidy: 2,
        individuals: 4,
        population_size: 1000.0,
        snp_rate: 6e-6,
        recombination_rate: 1e-5,
        sequences: 2,
        length: 10_000,
        seed: 28,
    };
    let config = |crosses: &str| {
        with_microsatellites(
            &with_conversion(
                &founders_config(&case, &format!("haplotypes = true\n{crosses}")),
                3e-6,
                1.5e-6,
                "insertion_fraction = 0.5\nmin_length = 50\nmax_length = 300",
            ),
            5e-5,
            "[[microsatellites.planted]]\nmotif = \"CA\"\nper_mb = 1000\nmean_extra_copies = 4.0",
        )
    };
    let crosses = [
        cross("F", "f2", 10, RATE, ""),
        cross(
            "R",
            "ril",
            6,
            RATE,
            "generation = 4\ninbred_parents = true\n",
        ),
    ]
    .concat()
    .replace("\"P1_1\", \"P2_1\"", "\"P_1\", \"P_2\"");
    let (alone_dir, crossed_dir) = (dir.join("alone"), dir.join("crossed"));
    for path in [&alone_dir, &crossed_dir] {
        fs::create_dir_all(path).unwrap();
    }
    let alone = generate_with(CONSTANT_MODEL, &config(""), &alone_dir);
    let crossed = generate_with(CONSTANT_MODEL, &config(&crosses), &crossed_dir);
    let out = crossed.scenario.parent().unwrap();
    assert_eq!(
        trimmed(out, 4),
        trimmed(alone.scenario.parent().unwrap(), 4)
    );
    assert!(check_inherited_copies(out) > 20);
    let (samples, records) = read_truth_columns(out);
    // Estructurales y microsatélites que segregan en los descendientes.
    let descendants = samples.iter().position(|s| s == "F_F1").unwrap();
    for prefix in ["SVTYPE=", "RN="] {
        let segregating = records
            .iter()
            .filter(|r| r[7].starts_with(prefix))
            .filter(|r| {
                let mut seen: Vec<usize> = r[9 + descendants..]
                    .iter()
                    .flat_map(|g| alleles(g))
                    .collect();
                seen.sort_unstable();
                seen.dedup();
                seen.len() > 1
            })
            .count();
        assert!(segregating >= 3, "{prefix}: {segregating}");
    }
}
