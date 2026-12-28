//! Los ejemplos de uso no se desfasan: las configuraciones del banco de
//! medidas (que son los ejemplos R0, R1 y R2), la configuración de
//! referencia `uso/referencia.toml`, la de los fundadores
//! `uso/fundadores.toml` (V2-SUM-02) y el ejemplo de lote de `uso/lote/`.
//! Como la configuración rechaza claves desconocidas, un ejemplo con una
//! clave caducada falla al leerse.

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
