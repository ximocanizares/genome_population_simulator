//! Los ejemplos de uso no se desfasan: las configuraciones del banco de
//! medidas (que son los ejemplos R0, R1 y R2), la configuración de
//! referencia `uso/referencia.toml`, la de los fundadores
//! `uso/fundadores.toml` (V2-SUM-02), la de los cruces `uso/cruces.toml`
//! (versión 3) y el ejemplo de lote de `uso/lote/`.
//! Como la configuración rechaza claves desconocidas, un ejemplo con una
//! clave caducada falla al leerse. Los dos ejemplos de los fundadores que
//! la guía escribe en su texto (el mínimo y el del tomate, sección 4.1) se
//! sacan de la guía, se ejecutan y dan las cifras que ella cita.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use common::{SEED, gps, run_ok, workdir};
use genome_population_simulator::config::Scenario;

fn repository(path: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(path)
}

/// Todas las configuraciones de `benchmarks/funcion-1/nuevo/` se leen sin
/// error, también las variantes que se añadan después.
#[test]
fn every_benchmark_configuration_is_valid() {
    let mut names = Vec::new();
    for entry in fs::read_dir(repository("benchmarks/funcion-1/nuevo")).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|e| e == "toml") {
            Scenario::load(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            names.push(path.file_stem().unwrap().to_string_lossy().into_owned());
        }
    }
    for expected in ["r0", "r1", "r2", "r1-completo"] {
        assert!(
            names.iter().any(|n| n == expected),
            "missing {expected}: {names:?}"
        );
    }
}

/// `uso/referencia.toml` es una configuración que `gps run` acepta y
/// ejecuta entera, lecturas incluidas.
#[test]
fn the_reference_configuration_runs() {
    let config = repository("uso/referencia.toml");
    Scenario::load(&config).unwrap();
    let dir = workdir("examples_reference");
    run_ok(&config, &dir.join("out"), 2);
}

/// `uso/fundadores.toml` (V2-SUM-02), con su modelo demes, es una
/// configuración que `gps run` acepta y ejecuta entera, lecturas y
/// genealogía incluidas. Necesita uv, como todas las pruebas de los
/// fundadores.
#[test]
fn the_founders_configuration_runs() {
    let config = repository("uso/fundadores.toml");
    let scenario = Scenario::load(&config).unwrap();
    assert!(scenario.founders.is_some() && scenario.trees);
    let dir = workdir("examples_founders");
    let out = dir.join("out");
    run_ok(&config, &out, 2);
    for id in ["chr1", "chr2"] {
        assert!(out.join(format!("trees/{id}.trees")).is_file(), "{id}");
    }
    let document: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert!(
        document["founders"]["counts"]["sites"].as_u64().unwrap() > 0,
        "{}",
        document["founders"]
    );
    // El tartamudeo con fundadores (V2-SSR-05) se ejercita: hay tractos
    // evaluados y alguno tartamudea (3 de 545 con esta semilla).
    let counts = &document["counts"];
    assert!(
        counts["stutter_evaluated"].as_u64().unwrap() > 0
            && counts["stutter_events"].as_u64().unwrap() > 0,
        "{counts}"
    );
}

/// `uso/cruces.toml` (V3-GUI-02, adelantado a la entrega 26) es una
/// configuración que `gps run` acepta y ejecuta entera, lecturas incluidas,
/// con sus cuatro cruces (una F1, una F2, unas RIL con los parentales
/// purificados y un retrocruce con mapa): la procedencia, los haplotipos y
/// las lecturas de los descendientes, de las plantas F1 y de los
/// purificados. Sus claves de `[[crosses]]`
/// figuran, comentadas, en `uso/referencia.toml` (prueba siguiente).
#[test]
fn the_crosses_configuration_runs() {
    let config = repository("uso/cruces.toml");
    let scenario = Scenario::load(&config).unwrap();
    assert_eq!(scenario.crosses.len(), 4);
    let dir = workdir("examples_crosses");
    let out = dir.join("out");
    run_ok(&config, &out, 2);
    let ancestry = fs::read_to_string(out.join("ancestry.tsv")).unwrap();
    assert!(ancestry.starts_with("individual\tcopy\tsequence\tstart\tend\tparent\tparent_copy\n"));
    for id in [
        "F1_1", "F1_3", "F2_F1", "F2_01", "F2_10", "RIL_A", "RIL_B", "RIL_F1", "RIL_6", "BC_F1",
        "BC_4",
    ] {
        assert!(ancestry.contains(&format!("\n{id}\t")), "{id}");
        assert!(out.join(format!("haplotypes/{id}.fa")).is_file(), "{id}");
        assert!(
            out.join(format!("reads/{id}_R1.fastq.gz")).is_file(),
            "{id}"
        );
    }
}

/// Los campos de cada estructura `Raw…` de `src/config.rs`, que son las
/// claves que acepta la configuración (todas llevan `deny_unknown_fields` y
/// ninguna renombra sus campos): nombre → `(campo, tipo)`.
///
/// Es un recorrido del texto fuente, no de la configuración de referencia:
/// una clave nueva en el código aparece aquí sin tocar la prueba. Si la forma
/// de escribir las estructuras cambia (por ejemplo, `pub struct Raw…`), la
/// estructura falta y [`walk`] falla al llegar a ella, en vez de dejar sus
/// campos sin vigilar.
fn raw_structs() -> BTreeMap<String, Vec<(String, String)>> {
    let source = include_str!("../src/config.rs");
    for forbidden in [
        "serde(rename",
        "serde(alias",
        "serde(flatten",
        "serde(default",
    ] {
        assert!(
            !source.contains(forbidden),
            "{forbidden}: the field names are no longer the keys; adapt this walk"
        );
    }
    let mut structs = BTreeMap::new();
    let mut current: Option<(String, Vec<(String, String)>)> = None;
    for line in source.lines() {
        if let Some((name, fields)) = &mut current {
            let line = line.trim();
            if line == "}" {
                structs.insert(std::mem::take(name), std::mem::take(fields));
                current = None;
            } else if !line.is_empty() && !line.starts_with("//") && !line.starts_with("#[") {
                let (field, kind) = line
                    .split_once(':')
                    .unwrap_or_else(|| panic!("unexpected line in {name}: {line}"));
                fields.push((
                    field.trim().to_owned(),
                    kind.trim().trim_end_matches(',').to_owned(),
                ));
            }
        } else if let Some(rest) = line.strip_prefix("struct Raw") {
            let name = rest
                .strip_suffix(" {")
                .expect("a Raw struct opens on its line");
            current = Some((format!("Raw{name}"), Vec::new()));
        }
    }
    // Cada estructura de la configuración lleva su `deny_unknown_fields`: si
    // el recorrido se salta alguna, no coinciden.
    assert_eq!(
        structs.len(),
        source.matches("deny_unknown_fields").count(),
        "some Raw struct was not read: {:?}",
        structs.keys()
    );
    structs
}

/// La estructura `Raw…` que contiene un tipo de campo, si la hay.
fn inner_raw(kind: &str) -> Option<String> {
    let start = kind.find("Raw")?;
    let name: String = kind[start..]
        .chars()
        .take_while(char::is_ascii_alphanumeric)
        .collect();
    Some(name)
}

/// Recorre `value` como una `structure` y anota cada `(estructura, campo)`
/// que encuentra. Una clave que no es campo de su estructura falla.
fn walk(
    value: &toml::Value,
    structure: &str,
    structs: &BTreeMap<String, Vec<(String, String)>>,
    covered: &mut BTreeSet<(String, String)>,
    path: &str,
) {
    match value {
        toml::Value::Array(items) => {
            for item in items {
                walk(item, structure, structs, covered, path);
            }
        }
        toml::Value::Table(table) => {
            let fields = structs
                .get(structure)
                .unwrap_or_else(|| panic!("{structure} not found in src/config.rs"));
            for (key, child) in table {
                let here = format!("{path}.{key}");
                let (_, kind) = fields
                    .iter()
                    .find(|(field, _)| field == key)
                    .unwrap_or_else(|| panic!("{here}: not a field of {structure}"));
                covered.insert((structure.to_owned(), key.clone()));
                if let Some(inner) = inner_raw(kind) {
                    walk(child, &inner, structs, covered, &here);
                }
            }
        }
        _ => panic!("{path}: expected a table of {structure}"),
    }
}

/// Las claves de un ejemplo, con las desactivadas («#clave = …», con la
/// almohadilla pegada) activadas: cada `(estructura, campo)` que nombra. Una
/// clave que no acepta el programa, o un TOML que deja de ser válido al
/// activarlas todas, falla.
fn example_keys(
    path: &str,
    structs: &BTreeMap<String, Vec<(String, String)>>,
) -> BTreeSet<(String, String)> {
    let text = fs::read_to_string(repository(path)).unwrap();
    let mut disabled = 0;
    let enabled: String = text
        .lines()
        .map(|line| match line.strip_prefix('#') {
            Some(rest) if rest.starts_with(|c: char| c.is_ascii_alphabetic() || c == '[') => {
                disabled += 1;
                format!("{rest}\n")
            }
            _ => format!("{line}\n"),
        })
        .collect();
    assert!(disabled > 0, "{path}: the disabled keys were not found");
    let value: toml::Value = toml::Value::Table(
        enabled
            .parse::<toml::Table>()
            .unwrap_or_else(|e| panic!("{path}, with every key enabled: {e}")),
    );
    let mut covered = BTreeSet::new();
    walk(&value, "RawConfig", structs, &mut covered, "");
    covered
}

/// `uso/referencia.toml` nombra todas las claves que acepta el programa
/// salvo las de los fundadores, y `uso/fundadores.toml` nombra las de los
/// fundadores; ninguno nombra una que no acepte, contando las desactivadas,
/// que existen porque excluyen a otra activa o porque necesitan un fichero.
/// La de referencia no puede llevar `[founders]` junto a las claves que esta
/// excluye (V2-SUM-02): las claves de los fundadores (`[founders]` y su
/// sección) y `[output] trees`, que solo vale con ellos, se exigen en el
/// segundo; las demás, en el primero, aunque el segundo también las nombre
/// (menor 4 de la revisión de la entrega 19). El programa valida los valores de las activas (pruebas
/// anteriores); de las desactivadas, esta prueba solo comprueba el nombre y
/// que el TOML sigue siendo válido al activarlas todas.
#[test]
fn the_reference_configuration_names_every_accepted_key() {
    let structs = raw_structs();
    let reference = example_keys("uso/referencia.toml", &structs);
    let founders = example_keys("uso/fundadores.toml", &structs);
    assert!(
        !reference
            .iter()
            .any(|(structure, _)| structure == "RawFounders"),
        "referencia.toml must not carry [founders]"
    );
    assert!(
        founders.contains(&("RawConfig".to_owned(), "founders".to_owned())),
        "fundadores.toml must carry [founders]"
    );
    let founders_only = |structure: &str, field: &str| {
        structure.starts_with("RawFounders")
            || (structure, field) == ("RawConfig", "founders")
            || (structure, field) == ("RawOutput", "trees")
    };
    let missing: Vec<String> = structs
        .iter()
        .flat_map(|(structure, fields)| {
            fields
                .iter()
                .filter(|(field, _)| {
                    let key = (structure.clone(), field.clone());
                    if founders_only(structure, field) {
                        !founders.contains(&key)
                    } else {
                        !reference.contains(&key)
                    }
                })
                .map(move |(field, _)| format!("{structure}.{field}"))
        })
        .collect();
    assert!(
        missing.is_empty(),
        "keys missing (founders keys from fundadores.toml, the rest from referencia.toml): \
         {missing:?}"
    );
}

/// La plantilla de `uso/lote/` se rellena con cada fila de su tabla y cada
/// escenario termina (sin lecturas, por tiempo; la sección `[reads]` se
/// valida igual).
#[test]
fn the_batch_example_runs_every_row() {
    let dir = workdir("examples_batch");
    let out = dir.join("lote");
    let table = fs::read_to_string(repository("uso/lote/tabla.tsv")).unwrap();
    let result = gps(&[
        "batch",
        repository("uso/lote/plantilla.toml").to_str().unwrap(),
        repository("uso/lote/tabla.tsv").to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--seed",
        SEED,
        "--jobs",
        "2",
        "--no-reads",
    ]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let ids: Vec<&str> = table
        .lines()
        .skip(1)
        .filter(|line| !line.trim().is_empty())
        .map(|line| line.split('\t').next().unwrap())
        .collect();
    assert!(ids.len() >= 2, "{ids:?}");
    let summary = fs::read_to_string(out.join("batch.tsv")).unwrap();
    let mut rows: Vec<(&str, &str)> = summary
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (fields[0], fields[2])
        })
        .collect();
    rows.sort_unstable();
    let mut expected: Vec<(&str, &str)> = ids.iter().map(|id| (*id, "complete")).collect();
    expected.sort_unstable();
    assert_eq!(rows, expected);
}

/// La parte de `uso/GUIA.md` que va desde el encabezado `start` hasta el
/// siguiente `end`.
fn guide_section(start: &str, end: &str) -> String {
    let guide = fs::read_to_string(repository("uso/GUIA.md")).unwrap();
    let from = guide
        .find(start)
        .unwrap_or_else(|| panic!("the guide has no «{start}»"));
    let to = from
        + guide[from..]
            .find(end)
            .unwrap_or_else(|| panic!("the guide has no «{end}» after «{start}»"));
    guide[from..to].to_owned()
}

/// Los bloques de código de una sección, en orden: `(lenguaje, texto)`.
fn code_blocks(section: &str) -> Vec<(String, String)> {
    let mut blocks = Vec::new();
    let mut rest = section;
    while let Some(open) = rest.find("```") {
        let after = &rest[open + 3..];
        let newline = after.find('\n').unwrap();
        let body = &after[newline + 1..];
        let close = body.find("```").unwrap();
        blocks.push((after[..newline].to_owned(), body[..close].to_owned()));
        rest = &body[close + 3..];
    }
    blocks
}

/// La sección sigue diciendo `text` (con los espacios y saltos de línea
/// reducidos a un espacio): si la guía cambia una cifra, la prueba tiene
/// que cambiar con ella, y al revés.
fn cites(section: &str, text: &str) {
    let flat = |s: &str| s.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(
        flat(section).contains(&flat(text)),
        "the guide no longer says «{text}»"
    );
}

/// `value` está a menos de un 10 % de `cited`: la tolerancia de las cifras
/// que la guía da con «unos» o «unas».
fn about(value: f64, cited: f64, what: &str) {
    assert!(
        (value - cited).abs() <= 0.1 * cited,
        "{what}: {value}, the guide says about {cited}"
    );
}

/// Ejecuta `gps run` con dos hilos en un ejemplo de la guía y devuelve su
/// salida estándar, que lleva la línea final.
fn run_guide_example(config: &Path, out: &Path, extra: &[&str]) -> String {
    let mut args = vec![
        "run",
        config.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--threads",
        "2",
    ];
    args.extend_from_slice(extra);
    let result = gps(&args);
    assert!(
        result.status.success(),
        "gps run failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

fn scenario_json(out: &Path) -> serde_json::Value {
    serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap()
}

/// **Las cifras del ejemplo mínimo de los fundadores** (`uso/GUIA.md`,
/// sección 4.1, «Un ejemplo mínimo»), con la historia y la configuración
/// sacadas de la propia guía: los registros de la verdad y las parejas de
/// lecturas con que termina, los sitios que salen con esa semilla y los
/// que da la fórmula del valor esperado.
#[test]
fn the_minimal_founders_example_of_the_guide_gives_its_figures() {
    let section = guide_section("#### Un ejemplo mínimo", "#### Las claves");
    let blocks = code_blocks(&section);
    let languages: Vec<&str> = blocks.iter().map(|(l, _)| l.as_str()).collect();
    assert_eq!(languages, ["yaml", "toml"]);
    let dir = workdir("examples_guide_minimal");
    fs::write(dir.join("historia.yaml"), &blocks[0].1).unwrap();
    fs::write(dir.join("escenario.toml"), &blocks[1].1).unwrap();
    let out = dir.join("salida");
    let stdout = run_guide_example(&dir.join("escenario.toml"), &out, &[]);
    // Guía, 4.1, tras la configuración: «termina con 154 registros en la
    // verdad y 2670 parejas de lecturas».
    cites(
        &section,
        "termina con 154 registros en la verdad y 2670 parejas de lecturas",
    );
    assert!(
        stdout.contains(
            "gps: escenario terminado: 154 registros en la verdad, 2670 parejas de lecturas\n"
        ),
        "{stdout}"
    );
    let document = scenario_json(&out);
    // Guía, 4.1, «Cuántos SNP salen»: «salen, con esta semilla, 154».
    cites(&section, "salen, con esta semilla, 154");
    assert_eq!(document["founders"]["counts"]["sites"], 154);
    // Guía, 4.1, «Cuántos SNP salen»: «aquí da unos 142 sitios», con
    // θ × L × (1 + 1/2 + … + 1/(n − 1)) y θ = 2 × ploidy × N × snp_rate,
    // tomando los valores de lo que la ejecución dice haber usado.
    cites(&section, "aquí da unos 142 sitios");
    let parameters = &document["parameters"];
    let ploidy = parameters["ploidy"].as_f64().unwrap();
    let size: f64 = document["founders"]["model"]["parameters"]["tamano"]
        .as_str()
        .unwrap()
        .parse()
        .unwrap();
    let rate = document["founders"]["snp_rate"].as_f64().unwrap();
    let length: f64 = parameters["reference"]["sequences"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s["length"].as_f64().unwrap())
        .sum();
    let copies = parameters["populations"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["size"].as_u64().unwrap())
        .sum::<u64>()
        * parameters["ploidy"].as_u64().unwrap();
    let harmonic: f64 = (1..copies).map(|k| 1.0 / k as f64).sum();
    let expected = 2.0 * ploidy * size * rate * length * harmonic;
    assert_eq!(expected.round(), 142.0, "{expected}");
}

/// Un registro de la verdad: `INFO` y los alelos de cada copia, muestra a
/// muestra.
struct TruthRecord {
    reference: String,
    info: String,
    copies: Vec<Vec<String>>,
}

impl TruthRecord {
    fn info(&self, key: &str) -> Option<Vec<&str>> {
        self.info
            .split(';')
            .find_map(|kv| kv.strip_prefix(key)?.strip_prefix('='))
            .map(|value| value.split(',').collect())
    }

    /// Los alelos de las copias de unas muestras.
    fn alleles<'a>(&'a self, samples: &'a [usize]) -> impl Iterator<Item = &'a str> + 'a {
        samples
            .iter()
            .flat_map(|&s| self.copies[s].iter().map(String::as_str))
    }

    fn varies_in(&self, samples: &[usize]) -> bool {
        self.alleles(samples).collect::<BTreeSet<_>>().len() > 1
    }
}

/// Los nombres de las muestras y los registros de `truth.vcf.gz`.
fn truth_records(out: &Path) -> (Vec<String>, Vec<TruthRecord>) {
    let text = common::read_gz(&out.join("truth.vcf.gz"));
    let mut samples = Vec::new();
    let mut records = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with("##")) {
        let fields: Vec<&str> = line.split('\t').collect();
        if line.starts_with('#') {
            samples = fields[9..].iter().map(|s| (*s).to_owned()).collect();
            continue;
        }
        records.push(TruthRecord {
            reference: fields[3].to_owned(),
            info: fields[7].to_owned(),
            copies: fields[9..]
                .iter()
                .map(|gt| gt.split('|').map(str::to_owned).collect())
                .collect(),
        });
    }
    (samples, records)
}

/// Las unidades del tracto de cada copia de `samples` en un registro de
/// microsatélite sin fundir (`RN` de 0 o 1 en cada `ALT`): las de `REF` son
/// `(longitud de REF − 1) / RUL` (guía, 5.1); las de un `ALT`, `RB / RUL`.
/// Las copias con `*` (el tracto borrado) no cuentan. Devuelve también las
/// de la referencia.
fn tract_units(record: &TruthRecord, samples: &[usize]) -> (f64, Vec<f64>) {
    let rn = record.info("RN").unwrap();
    assert!(
        rn.iter().all(|n| *n == "0" || *n == "1"),
        "a fused microsatellite record: {}",
        record.info
    );
    let unit: f64 = record.info("RUL").unwrap()[0].parse().unwrap();
    let reference = (record.reference.len() - 1) as f64 / unit;
    let mut bases = record.info("RB").unwrap().into_iter();
    let mut units = vec![Some(reference)];
    for n in rn {
        units.push((n == "1").then(|| bases.next().unwrap().parse::<f64>().unwrap() / unit));
    }
    let copies = record
        .alleles(samples)
        .filter_map(|a| units[a.parse::<usize>().unwrap()])
        .collect();
    (reference, copies)
}

/// Las muestras de un grupo, por su prefijo (`sp_01`…).
fn group_of(samples: &[String], id: &str) -> Vec<usize> {
    let prefix = format!("{id}_");
    (0..samples.len())
        .filter(|&s| samples[s].starts_with(&prefix))
        .collect()
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
}

/// Lo que se mide de los microsatélites de un grupo: alelos por tracto
/// (media y máximo), desviación típica de las unidades por tracto (media) y
/// longitud media en las copias entre la de la referencia.
fn microsatellite_spread(records: &[TruthRecord], samples: &[usize]) -> (f64, usize, f64, f64) {
    let (mut alleles, mut deviations, mut copies, mut references) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for record in records.iter().filter(|r| r.info("RN").is_some()) {
        alleles.push(record.alleles(samples).collect::<BTreeSet<_>>().len());
        let (reference, units) = tract_units(record, samples);
        let centre = mean(&units);
        deviations.push(
            (units.iter().map(|u| (u - centre).powi(2)).sum::<f64>() / units.len() as f64).sqrt(),
        );
        copies.push(centre);
        references.push(reference);
    }
    let counts: Vec<f64> = alleles.iter().map(|&a| a as f64).collect();
    (
        mean(&counts),
        *alleles.iter().max().unwrap(),
        mean(&deviations),
        mean(&copies) / mean(&references),
    )
}

/// **Las cifras del ejemplo trabajado del tomate** (`uso/GUIA.md`,
/// sección 4.1, «Ejemplo trabajado: el tomate»), con la historia y la
/// configuración sacadas de la propia guía: la línea final, el tamaño de la
/// salida, la tabla de `scenario.json`, la de registros que varían por
/// grupo y lo que se dice de los microsatélites, los estructurales y la
/// homocigosis. Las cifras que la guía da con «unos» se comprueban con un
/// 10 % de margen; las demás, exactas. La memoria («unos 65 MB») no se
/// comprueba: depende de la compilación. La fila de `microsatellite_rate`
/// compara con 5e-5, así que se ejecuta también así, sin lecturas.
#[test]
fn the_tomato_example_of_the_guide_gives_its_figures() {
    let section = guide_section("#### Ejemplo trabajado: el tomate", "#### Python y uv");
    let blocks = code_blocks(&section);
    let languages: Vec<&str> = blocks.iter().map(|(l, _)| l.as_str()).collect();
    assert_eq!(languages, ["yaml", "toml", ""]);
    let dir = workdir("examples_guide_tomato");
    fs::write(dir.join("tomate.yaml"), &blocks[0].1).unwrap();
    fs::write(dir.join("tomate.toml"), &blocks[1].1).unwrap();
    let out = dir.join("salida");
    let stdout = run_guide_example(&dir.join("tomate.toml"), &out, &[]);
    // Guía, tomate, el bloque tras «`gps run tomate.toml --output salida`
    // termina con:».
    let last =
        "gps: escenario terminado: 3394 registros en la verdad, 160020 parejas de lecturas\n";
    assert_eq!(blocks[2].1, last);
    assert!(stdout.ends_with(last), "{stdout}");
    // Guía, tomate: «La salida ocupa unos 36 MB». Una cifra redondeada: con el
    // margen de «unos».
    cites(&section, "La salida ocupa unos 36 MB");
    let bytes: u64 = common::tree(&out).values().map(|b| b.len() as u64).sum();
    about(bytes as f64 / 1e6, 36.0, "output MB");

    // Guía, tomate, la tabla de lo que dice `scenario.json`.
    let document = scenario_json(&out);
    let rows: [(&str, &[(&str, u64)]); 10] = [
        (
            "| `founders.counts.msprime_sites` | 3686 |",
            &[("/founders/counts/msprime_sites", 3686)],
        ),
        (
            "| `founders.counts.selfing_lost.sites` | 370 |",
            &[("/founders/counts/selfing_lost/sites", 370)],
        ),
        (
            "| `founders.counts.deletion_lost.sites` | 66 |",
            &[("/founders/counts/deletion_lost/sites", 66)],
        ),
        (
            "| `founders.counts.sites` | 3250 |",
            &[("/founders/counts/sites", 3250)],
        ),
        (
            "| `counts.snps`, `insertions`, `deletions` | 2925, 112, 207 |",
            &[
                ("/counts/snps", 2925),
                ("/counts/insertions", 112),
                ("/counts/deletions", 207),
            ],
        ),
        (
            "| `founders.counts.converted` | 319 *indels*, 39 estructurales |",
            &[
                ("/founders/counts/converted/indels", 319),
                ("/founders/counts/converted/structurals", 39),
            ],
        ),
        (
            "| `founders.counts.kept_as_snp` | 0 |",
            &[
                ("/founders/counts/kept_as_snp/indel_no_anchor", 0),
                ("/founders/counts/kept_as_snp/structural_rules", 0),
                ("/founders/counts/kept_as_snp/too_many_alternatives", 0),
            ],
        ),
        (
            "| `counts.structural` | 39 registros; 1022 alelos en las copias |",
            &[
                ("/counts/structural/vcf_records", 39),
                ("/counts/structural/founders", 1022),
            ],
        ),
        (
            "| `counts.structural.small_alleles_cancelled` | 367 |",
            &[("/counts/structural/small_alleles_cancelled", 367)],
        ),
        (
            "| `counts.microsatellites` | 150 detectados, 100 plantados | 50 ya estaban en la \
             referencia simulada |",
            &[
                ("/counts/microsatellites/detected", 150),
                ("/counts/microsatellites/planted", 100),
            ],
        ),
    ];
    for (row, keys) in rows {
        cites(&section, row);
        for (key, expected) in keys {
            assert_eq!(
                document.pointer(key).and_then(serde_json::Value::as_u64),
                Some(*expected),
                "{row}"
            );
        }
    }
    // Las dos filas de la autofecundación, a tres decimales.
    let selfing = &document["founders"]["selfing"];
    for (row, key, expected) in [
        (
            "| `founders.selfing.inbreeding` | 0,739 |",
            "inbreeding",
            0.739,
        ),
        (
            "| `founders.selfing.recombination_factor` | 0,261 |",
            "recombination_factor",
            0.261,
        ),
    ] {
        cites(&section, row);
        let value = selfing[key].as_f64().unwrap();
        assert!((value - expected).abs() < 5e-4, "{row}: {value}");
    }

    // Guía, tomate, «Qué esperar, biológicamente»: la tabla por grupo, los
    // microsatélites fijados en un alelo que no es el de la referencia y
    // los estructurales que segregan.
    let (samples, records) = truth_records(&out);
    let group = |id: &str| group_of(&samples, id);
    let is_repeat = |r: &TruthRecord| r.info("RN").is_some();
    let is_structural = |r: &TruthRecord| r.info("SVTYPE").is_some();
    for (id, varying, repeats, fixed, structural) in [
        ("sp", 3350, 150, None, 39),
        ("slc", 8, 7, Some(134), 0),
        ("sl", 16, 14, Some(127), 0),
    ] {
        let members = group(id);
        assert_eq!(members.len(), 20, "{id}");
        let variable: Vec<&TruthRecord> =
            records.iter().filter(|r| r.varies_in(&members)).collect();
        cites(&section, &format!("| `{id}` | {varying} | {repeats} |"));
        assert_eq!(variable.len(), varying, "{id}: records that vary");
        assert_eq!(
            variable.iter().filter(|r| is_repeat(r)).count(),
            repeats,
            "{id}: microsatellites that vary"
        );
        // «Los 39 estructurales segregan en `sp`; en `slc` y `sl`, ninguno».
        assert_eq!(
            variable.iter().filter(|r| is_structural(r)).count(),
            structural,
            "{id}: structural that vary"
        );
        if let Some(fixed) = fixed {
            // «La mayoría de sus microsatélites (134 de 150 en `slc` y 127
            // en `sl`) están fijados en un alelo distinto del de la
            // referencia».
            let found = records
                .iter()
                .filter(|r| is_repeat(r) && !r.varies_in(&members))
                .filter(|r| r.alleles(&members).next() != Some("0"))
                .count();
            assert_eq!(
                found, fixed,
                "{id}: microsatellites fixed off the reference"
            );
        }
    }
    cites(&section, "(134 de 150 en `slc` y 127 en `sl`)");
    cites(
        &section,
        "Los 39 estructurales segregan en `sp`; en `slc` y `sl`, ninguno.",
    );
    assert_eq!(records.iter().filter(|r| is_structural(r)).count(), 39);

    // Guía, tomate: «Los microsatélites de `sp` tienen unos 9 alelos por
    // tracto (hasta 14), con una desviación típica de unas 3,3
    // repeticiones, y la misma longitud media que en la referencia»; y la
    // fila de `microsatellite_rate`: «con 5e-6 cada tracto tiene en `sp`
    // unos 9 alelos entre 40 copias».
    let sp = group("sp");
    let (alleles, most, deviation, ratio) = microsatellite_spread(&records, &sp);
    cites(
        &section,
        "tienen unos 9 alelos por tracto (hasta 14), con una desviación típica de unas 3,3 repeticiones, y la misma longitud media que en la referencia",
    );
    cites(
        &section,
        "con 5e-6 cada tracto tiene en `sp` unos 9 alelos entre 40 copias",
    );
    about(alleles, 9.0, "alleles per tract in sp");
    assert_eq!(most, 14, "most alleles in a tract of sp");
    about(deviation, 3.3, "standard deviation of the units in sp");
    assert!(
        (ratio - 1.0).abs() < 0.02,
        "mean length / reference: {ratio}"
    );

    // Guía, tomate: «En `sp`, 15 individuos tienen las dos secuencias
    // homocigotas enteras y ningún registro heterocigoto; 3 tienen una, con
    // unos 490 de media; y 2 ninguna, con unos 1060», y «Aquí ninguna
    // secuencia de `sp` queda a medias».
    cites(
        &section,
        "En `sp`, 15 individuos tienen las dos secuencias homocigotas enteras y ningún registro heterocigoto; 3 tienen una, con unos 490 de media; y 2 ninguna, con unos 1060.",
    );
    cites(&section, "Aquí ninguna secuencia de `sp` queda a medias");
    let fixed: BTreeMap<String, usize> = selfing["individuals"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| {
            let id = i["id"].as_str().unwrap().to_owned();
            let runs = i["runs"].as_array().unwrap();
            if id.starts_with("sp") {
                for run in runs {
                    assert_eq!(
                        (run["start"].as_u64(), run["end"].as_u64()),
                        (Some(1), Some(100_000)),
                        "{id}: a sequence fixed in part"
                    );
                }
            }
            (id, runs.len())
        })
        .collect();
    let mut heterozygous: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    for &s in &sp {
        let count = records
            .iter()
            .filter(|r| r.copies[s].iter().collect::<BTreeSet<_>>().len() > 1)
            .count();
        heterozygous
            .entry(fixed[&samples[s]])
            .or_default()
            .push(count as f64);
    }
    let both = &heterozygous[&2];
    assert_eq!(both.len(), 15, "individuals with both sequences fixed");
    assert!(both.iter().all(|&c| c == 0.0), "{both:?}");
    assert_eq!(heterozygous[&1].len(), 3, "individuals with one");
    about(
        mean(&heterozygous[&1]),
        490.0,
        "heterozygous records with one",
    );
    assert_eq!(heterozygous[&0].len(), 2, "individuals with none");
    about(
        mean(&heterozygous[&0]),
        1060.0,
        "heterozygous records with none",
    );

    // Guía, tomate, la fila de `microsatellite_rate`: «con 5e-5 serían unos
    // 14, con una longitud media un 50 % mayor que la de la referencia».
    cites(
        &section,
        "con 5e-5 serían unos 14, con una longitud media un 50 % mayor que la de la referencia",
    );
    let faster = blocks[1]
        .1
        .replace("microsatellite_rate = 5e-6", "microsatellite_rate = 5e-5");
    assert_ne!(faster, blocks[1].1);
    fs::write(dir.join("tomate-5e-5.toml"), faster).unwrap();
    let out = dir.join("salida-5e-5");
    run_guide_example(&dir.join("tomate-5e-5.toml"), &out, &["--no-reads"]);
    let (samples, records) = truth_records(&out);
    assert_eq!(group_of(&samples, "sp"), sp);
    let (alleles, _, _, ratio) = microsatellite_spread(&records, &sp);
    about(alleles, 14.0, "alleles per tract in sp with 5e-5");
    about(ratio, 1.5, "mean length / reference with 5e-5");
}
