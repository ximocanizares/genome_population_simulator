//! Utilidades compartidas por las pruebas de integración.
#![allow(dead_code)]

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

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
