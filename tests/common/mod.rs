//! Utilidades compartidas por las pruebas de integración.
#![allow(dead_code)]

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

pub mod crosses;
pub mod founders;

pub const SEED: &str = "5eed00000000000000000000000000000000000000000000000000000000f001";

/// Directorio de trabajo vacío y propio de una prueba.
pub fn workdir(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    if dir.exists() {
        fs::remove_dir_all(&dir).unwrap();
    }
    fs::create_dir_all(&dir).unwrap();
    dir
}

pub fn gps(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(args)
        .output()
        .expect("the gps binary runs")
}

/// Ejecuta `gps run` y exige que termine bien.
pub fn run_ok(config: &Path, output: &Path, threads: usize) {
    let result = gps(&[
        "run",
        config.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
        "--threads",
        &threads.to_string(),
    ]);
    assert!(
        result.status.success(),
        "gps run failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
}

/// Descomprime un fichero gzip o BGZF entero.
pub fn read_gz(path: &Path) -> String {
    let mut text = String::new();
    noodles_bgzf::io::Reader::new(fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text
}

/// Registros de un FASTA: nombre (primera palabra) → líneas de secuencia.
pub fn fasta_records(text: &str) -> BTreeMap<String, Vec<String>> {
    let mut records = BTreeMap::new();
    let mut name = String::new();
    for line in text.lines() {
        if let Some(header) = line.strip_prefix('>') {
            name = header.split_whitespace().next().unwrap().to_owned();
            records.insert(name.clone(), Vec::new());
        } else {
            records.get_mut(&name).unwrap().push(line.to_owned());
        }
    }
    records
}

/// Las líneas de registro (sin cabecera) de un VCF.
pub fn vcf_records(text: &str) -> Vec<String> {
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

/// Todos los ficheros de un directorio, por ruta relativa.
pub fn tree(root: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
    let mut files = BTreeMap::new();
    let mut pending = vec![root.to_path_buf()];
    while let Some(dir) = pending.pop() {
        for entry in fs::read_dir(&dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                pending.push(path);
            } else {
                files.insert(
                    path.strip_prefix(root).unwrap().to_path_buf(),
                    fs::read(&path).unwrap(),
                );
            }
        }
    }
    files
}

/// La versión del programa con la que se tomaron las huellas congeladas de
/// `scenario.json` de las pruebas de identidad.
pub const FROZEN_VERSION: &str = "0.3.0";

/// `scenario.json` con el valor de su clave `version` (la de primer nivel)
/// sustituido por [`FROZEN_VERSION`] (F1-VER-07, política de versión: una
/// subida de versión no obliga a rehacer las huellas). Exige que la clave
/// aparezca exactamente una vez con la versión del programa; cualquier otro
/// byte queda igual, así que cambiar otra clave sigue cambiando la huella.
pub fn with_frozen_version(bytes: &[u8]) -> Vec<u8> {
    let text = std::str::from_utf8(bytes).expect("scenario.json is UTF-8");
    let current = format!("\n  \"version\": \"{}\"", env!("CARGO_PKG_VERSION"));
    assert_eq!(
        text.matches(&current).count(),
        1,
        "scenario.json must carry the program version once at the top level"
    );
    text.replace(&current, &format!("\n  \"version\": \"{FROZEN_VERSION}\""))
        .into_bytes()
}

/// El texto **descomprimido** de `truth.vcf.gz` con su línea `##source=gps
/// <versión>` sustituida por la de [`FROZEN_VERSION`] (F1-VER-07, política de
/// versión: la verdad también lleva la versión, en su cabecera). Exige que
/// esa línea aparezca exactamente una vez con la versión del programa;
/// cualquier otro byte del texto queda igual, así que cambiar otra línea de
/// la cabecera o un registro sigue cambiando la huella. La huella se toma
/// sobre el texto y no sobre los bytes comprimidos, que cambian con la
/// versión aunque la neutralicemos.
pub fn with_frozen_truth_version(bytes: &[u8]) -> Vec<u8> {
    let mut text = String::new();
    noodles_bgzf::io::Reader::new(bytes)
        .read_to_string(&mut text)
        .expect("truth.vcf.gz is BGZF text");
    let current = format!("\n##source=gps {}\n", env!("CARGO_PKG_VERSION"));
    assert_eq!(
        text.matches(&current).count(),
        1,
        "truth.vcf.gz must carry the program version once in its header"
    );
    text.replace(&current, &format!("\n##source=gps {FROZEN_VERSION}\n"))
        .into_bytes()
}

/// Como [`tree`], con la versión neutralizada en `scenario.json`
/// ([`with_frozen_version`]) y en `truth.vcf.gz`, que pasa a ser su texto
/// descomprimido ([`with_frozen_truth_version`]): lo que comparan las
/// pruebas de identidad con sus huellas congeladas. El índice
/// `truth.vcf.gz.tbi` se compara tal cual: guarda desplazamientos dentro del
/// fichero comprimido, que dependen de lo que mida comprimido el bloque de la
/// cabecera, y eso puede cambiar con cualquier subida de versión, también
/// del mismo número de cifras (corregido tras la revisión de la entrega 10).
/// **Si cambia, hay que rehacer su huella** en las pruebas de identidad,
/// comprobando que solo cambió eso.
pub fn frozen_tree(root: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
    let mut files = tree(root);
    if let Some(bytes) = files.get_mut(Path::new("scenario.json")) {
        *bytes = with_frozen_version(bytes);
    }
    if let Some(bytes) = files.get_mut(Path::new("truth.vcf.gz")) {
        *bytes = with_frozen_truth_version(bytes);
    }
    files
}

/// Bases A/C/G/T pseudoaleatorias y deterministas (generador congruencial).
pub fn lcg_bases(length: usize, mut state: u64) -> Vec<u8> {
    (0..length)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect()
}

/// **Los casos límite 51 a 54 escritos a mano** (entrega 6), en `dir`:
/// referencia `ref.fa` de 4000 pb con dos microsatélites, SNP por copia
/// (`changes.tsv`) y estructurales en lista (`sv.tsv`), dos individuos
/// diploides y `config.toml` con haplotipos. Posiciones en base 1:
///
/// - caso 51: `I1` copia 1 borra 451..550 (ancla 450), que cubre el `(CA)×10`
///   de 501..520 y su SNP en 470; lleva además un SNP en el ancla (450), que
///   conserva, y otro dentro del tracto (505), que la deleción anula. `I2`
///   copia 2 lleva el SNP de 470 y `I2` copia 1 uno en el tracto (507);
/// - caso 52: `I2` copia 2 invierte 1481..1600, que contiene el `(AC)×12` de
///   1501..1524, y lleva un SNP en el tracto (1505), que la inversión anula;
///   `I1` copia 2 lleva otro en él (1503);
/// - caso 53: `I1` copia 2 triplica 2501..2580 (ancla 2500) con un SNP suyo
///   dentro (2540), que se copia, y otro en la última base (2580), que se
///   anula; el cuerpo lleva un `(CAG)×8` en 2511..2534, que se copia con él;
///   `I2` copia 1 lleva un SNP en 2550;
/// - caso 54: `I2` copia 1 borra 3001..3100 e `I1` copia 1 borra 3051..3150;
///   `I2` copia 2 lleva una deleción pequeña (`3048`, borra 3049..3052) que
///   se lleva la base de anclaje de la segunda;
/// - una inserción de 70 pb de `I2` copia 2 tras la 3500;
/// - cambios pequeños que desplazan las coordenadas del haplotipo antes de
///   los estructurales, más que la longitud de un tracto: `I1` copia 2 borra
///   2001..2040 y `I2` copia 2 inserta 40 C tras la 1200.
///
/// Devuelve la referencia.
pub fn write_structural_cases(dir: &Path) -> Vec<u8> {
    let mut bases = lcg_bases(4000, 66);
    let mut put = |at: usize, text: &[u8]| bases[at - 1..at - 1 + text.len()].copy_from_slice(text);
    put(498, b"TTG");
    put(501, &b"CA".repeat(10));
    put(521, b"TTG");
    put(1478, b"GGT");
    put(1481, b"A");
    put(1498, b"TTG");
    put(1501, &b"AC".repeat(12));
    put(1525, b"GTT");
    put(1600, b"A");
    put(1200, b"A");
    put(2000, b"A");
    put(2040, b"C");
    put(2500, b"C");
    put(2510, b"T");
    put(2511, &b"CAG".repeat(8));
    put(2535, b"T");
    put(2580, b"G");
    put(3000, b"C");
    put(3100, b"G");
    put(3048, b"A");
    put(3050, b"T");
    put(3052, b"C");
    put(3150, b"A");
    put(3500, b"C");
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    let snp = |position: usize| {
        let base = bases[position - 1];
        let alternate = if base == b'A' { 'C' } else { 'A' };
        format!("{}\t{alternate}", base as char)
    };
    let mut changes = String::from("individual\tcopy\tcontig\tposition\tref\talt\n");
    for (individual, copy, position) in [
        ("I1", 1, 450),
        ("I1", 1, 470),
        ("I2", 2, 470),
        ("I1", 1, 505),
        ("I2", 1, 507),
        ("I2", 2, 1505),
        ("I1", 2, 1503),
        ("I1", 2, 2540),
        ("I1", 2, 2580),
        ("I2", 1, 2550),
    ] {
        changes.push_str(&format!(
            "{individual}\t{copy}\tchr1\t{position}\t{}\n",
            snp(position)
        ));
    }
    changes.push_str(&format!(
        "I1\t2\tchr1\t2000\t{}\t{}\nI2\t2\tchr1\t1200\tA\tA{}\n",
        String::from_utf8_lossy(&bases[1999..2040]),
        bases[1999] as char,
        "C".repeat(40)
    ));
    changes.push_str(&format!(
        "I2\t2\tchr1\t3048\t{}\t{}\n",
        String::from_utf8_lossy(&bases[3047..3052]),
        bases[3047] as char
    ));
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
         I1\t1\tchr1\t450\tDEL\t100\t.\n\
         I2\t2\tchr1\t1480\tINV\t120\t.\n\
         I1\t2\tchr1\t2500\tDUP\t80\t3\n\
         I2\t1\tchr1\t3000\tDEL\t100\t.\n\
         I1\t1\tchr1\t3050\tDEL\t100\t.\n\
         I2\t2\tchr1\t3500\tINS\t70\t.\n",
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
            changes = "changes.tsv"
            [[populations]]
            id = "P"
            individual_ids = ["I1", "I2"]
            [microsatellites]
            mean_steps = 0.0
            [structural]
            list = "sv.tsv"
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    bases
}

/// Complementario inverso.
pub fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => *other,
        })
        .collect()
}

/// La base de un SNP de la referencia `bases` en `position` (base 1): A, o
/// C si la referencia es A.
pub fn snp_base(bases: &[u8], position: usize) -> u8 {
    if bases[position - 1] == b'A' {
        b'C'
    } else {
        b'A'
    }
}

/// **Duplicaciones dispersas e invertidas escritas a mano** (entrega 6b,
/// F1-EST-07), en `dir`: referencia `ref.fa` con `chr1` (4000 pb) y `chr2`
/// (2000 pb), SNP por copia (`changes.tsv`), duplicaciones en lista
/// (`sv.tsv`, con las columnas de la entrega 6b), dos individuos diploides
/// y `config.toml` con haplotipos. Todas explícitas. Posiciones en base 1:
///
/// - `I1` copia 1: dispersa de `chr1:1001-1100` a `chr2`, tras la 500; su
///   SNP de 1050 se copia y el de 1100 (última base del origen) se anula;
/// - `I1` copia 2: de tándem **invertida**, 3 copias, ancla 2000 y cuerpo
///   2001..2080: dos repeticiones invertidas y complementadas delante del
///   cuerpo; su SNP de 2001 (la primera base, que da la última insertada)
///   se anula y el de 2080 se copia;
/// - `I2` copia 1: dispersa **invertida** de `chr1:501-580` a `chr1`, tras
///   la 3000; su SNP de 540 se copia, el de 501 se anula y el del ancla
///   (3000) se conserva;
/// - `I2` copia 2: de tándem de las de la entrega 6 en `chr2`, ancla 1200,
///   60 pb y 2 copias.
///
/// Devuelve las dos secuencias de la referencia.
pub fn write_duplication_cases(dir: &Path) -> (Vec<u8>, Vec<u8>) {
    let mut chr1 = lcg_bases(4000, 77);
    let mut chr2 = lcg_bases(2000, 78);
    for (at, base) in [
        (1100, b'G'),
        (2000, b'C'),
        (2001, b'T'),
        (2080, b'G'),
        (501, b'A'),
        (3000, b'C'),
    ] {
        chr1[at - 1] = base;
    }
    for (at, base) in [(500, b'A'), (1200, b'A'), (1260, b'C')] {
        chr2[at - 1] = base;
    }
    fs::write(
        dir.join("ref.fa"),
        format!(
            ">chr1\n{}\n>chr2\n{}\n",
            String::from_utf8_lossy(&chr1),
            String::from_utf8_lossy(&chr2)
        ),
    )
    .unwrap();
    let mut changes = String::from("individual\tcopy\tcontig\tposition\tref\talt\n");
    for (individual, copy, position) in [
        ("I1", 1, 1050),
        ("I1", 1, 1100),
        ("I1", 2, 2001),
        ("I1", 2, 2080),
        ("I2", 1, 540),
        ("I2", 1, 501),
        ("I2", 1, 3000),
    ] {
        changes.push_str(&format!(
            "{individual}\t{copy}\tchr1\t{position}\t{}\t{}\n",
            chr1[position - 1] as char,
            snp_base(&chr1, position) as char
        ));
    }
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\tsource_contig\t\
         source_position\torientation\n\
         I1\t1\tchr2\t500\tDISP\t100\t.\tchr1\t1001\t+\n\
         I1\t2\tchr1\t2000\tDUP\t80\t3\t.\t.\t-\n\
         I2\t1\tchr1\t3000\tDISP\t80\t.\tchr1\t501\t-\n\
         I2\t2\tchr2\t1200\tDUP\t60\t.\t.\t.\t.\n",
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
            changes = "changes.tsv"
            [[populations]]
            id = "P"
            individual_ids = ["I1", "I2"]
            [structural]
            list = "sv.tsv"
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    (chr1, chr2)
}

/// Añade divergencia a las dos clases de duplicación del escenario escrito a
/// mano y dos duplicaciones simbólicas: una de tándem de `I1` copia 1 (ancla
/// 1500, 520 pb × 3) y una dispersa de `I2` copia 2 (de `chr1:1201-2300` a
/// `chr2`, tras la 300).
pub fn with_divergence(dir: &std::path::Path) {
    let config = fs::read_to_string(dir.join("config.toml")).unwrap();
    fs::write(
        dir.join("config.toml"),
        config.replace(
            "[output]",
            "[structural.tandem_duplications]\nmean = 0.0\ndivergence = 0.05\n\
             [structural.dispersed_duplications]\nmean = 0.0\ndivergence = 0.05\n\
             divergence_indel_fraction = 0.3\n[output]",
        ),
    )
    .unwrap();
    let list = fs::read_to_string(dir.join("sv.tsv")).unwrap();
    fs::write(
        dir.join("sv.tsv"),
        format!(
            "{list}I1\t1\tchr1\t1500\tDUP\t520\t3\t.\t.\t.\n\
             I2\t2\tchr2\t300\tDISP\t1100\t.\tchr1\t1201\t.\n"
        ),
    )
    .unwrap();
}
