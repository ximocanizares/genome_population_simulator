//! Los ejemplos de uso no se desfasan: las configuraciones del banco de
//! medidas (que son los ejemplos R0, R1 y R2), la configuración de
//! referencia `uso/referencia.toml` y el ejemplo de lote de `uso/lote/`.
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

/// `uso/referencia.toml` nombra todas las claves que acepta el programa, y
/// ninguna que no acepte, contando las desactivadas («#clave = …», con la
/// almohadilla pegada), que existen porque excluyen a otra activa o porque
/// necesitan un fichero. El programa valida los valores de las activas
/// (prueba anterior); de las desactivadas, esta prueba solo comprueba el
/// nombre y que el TOML sigue siendo válido al activarlas todas.
#[test]
fn the_reference_configuration_names_every_accepted_key() {
    let text = fs::read_to_string(repository("uso/referencia.toml")).unwrap();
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
    assert!(disabled > 0, "the disabled keys were not found");
    let value: toml::Value = toml::Value::Table(
        enabled
            .parse::<toml::Table>()
            .unwrap_or_else(|e| panic!("with every key enabled: {e}")),
    );
    let structs = raw_structs();
    let mut covered = BTreeSet::new();
    walk(&value, "RawConfig", &structs, &mut covered, "");
    let missing: Vec<String> = structs
        .iter()
        .flat_map(|(structure, fields)| {
            fields
                .iter()
                .filter(|(field, _)| !covered.contains(&(structure.clone(), field.clone())))
                .map(move |(field, _)| format!("{structure}.{field}"))
        })
        .collect();
    assert!(
        missing.is_empty(),
        "keys missing from referencia.toml: {missing:?}"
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
