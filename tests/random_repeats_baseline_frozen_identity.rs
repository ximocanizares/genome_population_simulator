//! **Línea base del plan de microsatélites al azar en genomas simulados**:
//! huella de cambios involuntarios del escenario 10, el único camino que ese
//! plan toca y que ninguna huella anterior cubría.
//!
//! # Qué protege, dicho sin rodeos
//!
//! El plan (`design/plan-implementacion-microsatelites-azar-0.1.md`, paso
//! F6.4.6.2, sección 5) cambia el generador de la referencia simulada: le añade
//! tractos plantados al azar antes del relleno, y deja de comparar cada región
//! con todas las demás. Una ejecución **sin** la tabla `random_repeats` tiene que
//! publicar los mismos bytes que antes. Las huellas que ya existían cubren la
//! referencia simulada **sin** microsatélites
//! (`tests/repeat_detection_frozen_identity.rs`, escenario 1;
//! `tests/indel_baseline_frozen_identity.rs`, escenario 6) y los tractos
//! plantados sobre referencia **suministrada**; ninguna cubría una referencia
//! **simulada con loci declarados y detección**, que es justo donde el
//! generador planta hoy sus regiones (`simulated_repeat_tracts`, en
//! `src/execution.rs`). Este fichero congela, como literales, el SHA-256 de
//! **todos los ficheros publicados** por ese escenario:
//!
//! 10. **Referencia simulada con la sección de microsatélites y dos loci
//!     declarados en dos secuencias**: un `(AC)12` de un motivo en `chr1`, sin
//!     alelos propios (usa el deslizamiento común), y un compuesto
//!     `(CAG)4(CA)9` con `reference_units` en `chr2`, con dos alelos escritos a
//!     mano; matriz generada y VCF comprimido con índice.
//!
//! # Qué NO protege
//!
//! **No es una obligación de compatibilidad.** La etiqueta `v0.2.0-test` es una
//! versión alfa y no una publicación (nota del 28/10/2026 de DTC-036). Si un
//! cambio **decidido** mueve estos bytes, se actualizan los literales **tras
//! decidirlo por escrito**, no para que la prueba calle. Con la tabla
//! `random_repeats` el relleno cambia a propósito (DTC-108): este escenario no
//! la declara.
//!
//! # De dónde salen los literales, y por qué no es circular
//!
//! Se obtuvieron el 6 de noviembre de 2026 ejecutando **este mismo fichero**
//! contra un árbol aparte extraído con `git archive 7acd7e9` (el commit que
//! cerró el plan de *indels* poblacionales, base de este plan), con su propio
//! directorio de compilación y su propio binario. No se calcularon con el árbol
//! de trabajo. El escenario ejecuta el binario `run`, no la biblioteca.
//!
//! # Qué discrimina, comprobado el 6 de noviembre de 2026
//!
//! Sobre una copia extraída con `git archive 7acd7e9`, fuera de git, con su
//! propio directorio de compilación y la copia de seguridad del fichero mutado
//! fuera de la copia. SHA-256 del fichero antes → mutado; restaurado, vuelve al
//! de antes en los tres casos, y la prueba vuelve a pasar:
//!
//! - **Desplazar una base el tracto que planta** `simulated_repeat_tracts`
//!   (`src/execution.rs`, `start: interval.start() + 1`;
//!   `fcef526b…1a91` → `513ec923…196b`): muere porque **la ejecución falla**. El
//!   juez de los recursos publicados regenera la referencia con su propia
//!   geometría de los declarados y rechaza el FASTA («no coincide base a
//!   base») antes de publicar.
//! - **Desplazarlo a la vez en el productor y en el juez** (lo anterior y, en
//!   `published_simulated_tracts` de `src/results.rs`, el tramo una base más
//!   allá; `ab1409ee…02a1` → `bdc8fe71…d7de`): la publicación pasa y muere el
//!   **control positivo**, que lee el `(AC)12` en el FASTA publicado y
//!   encuentra `AACACA…`.
//! - **Consumir una palabra aleatoria también por cada base declarada** en el
//!   relleno (`generate_reference_from_source`, `src/reference_generation.rs`,
//!   `6d690f23…9ed9` → `b9fabae8…7c8d`): productor y juez comparten el
//!   relleno, así que la publicación pasa; los tractos siguen en su sitio, así
//!   que el control pasa; y muere **la comparación de huellas**, con todos los
//!   ficheros movidos salvo la copia del TOML. Es la que vigila el relleno que
//!   rodea a lo plantado. (De paso demuestra que el docstring de
//!   `generate_reference_with_regions`, que dice que ese generador «produciría
//!   el mismo FASTA», no es cierto: contradicción C-7 del plan.)
//!
//! # Qué hacer cuando esta prueba falle
//!
//! El mensaje imprime **la tabla observada completa**. No se copia sin más: una
//! huella que cambia es o un defecto o una decisión que hay que escribir.
//!
//! # Honestidad sobre el compresor
//!
//! Los `.gz` los comprime `noodles-bgzf`, que puede elegir rutina según el
//! procesador. Por eso cada fichero comprimido lleva **dos** huellas: la del
//! fichero y la de su contenido descomprimido (entrada `#content`). Si solo
//! fallara la primera, el culpable sería el compresor y no el productor. El
//! índice del VCF describe desplazamientos dentro del fichero comprimido y
//! cambia con él.

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use noodles_bgzf as bgzf;
use serde_json::Value;
use sha2::{Digest, Sha256};

const SEED: &str = "000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f";
static NONCE: AtomicU64 = AtomicU64::new(0);

// ---------------------------------------------------------------------------
// Los literales congelados, obtenidos con el commit `7acd7e9` compilado aparte.
// Cada fila es `(ruta publicada relativa, SHA-256)`.
// ---------------------------------------------------------------------------

const SIMULATED_REFERENCE_WITH_DECLARED_LOCI: &[(&str, &str)] = &[
    (
        "effective-config.json",
        "07d4f6d622f576dac2e8c5554af048b11c3b35b6d01bc27397290a013d03d354",
    ),
    (
        "inputs/config/general.toml",
        "93831f5e3bd3cc41fe32d908cea153c7cb27951a1edd141d1305b04e22bc0789",
    ),
    (
        "manifest.json",
        "92be1cc5831f1b2aa145d7e41d40dfbcc5a0cb4eda360a6576c1fc2fb326c829",
    ),
    (
        "outputs/truth.jsonl",
        "afad71a9ab8c07ee98903f67e1e027a8bc02f60687da9c3adee9a115ff73f84a",
    ),
    (
        "outputs/truth.vcf.gz",
        "e68ac05054e07c4d52f60f8eedf0862fbad005fc02d856d4c01b3a1a5d6b55ae",
    ),
    (
        "outputs/truth.vcf.gz#content",
        "2ed473c2fcda0b0c9940ccf0638ce8dcf014639a834f2de9d345b7a51bfd92e5",
    ),
    (
        "outputs/truth.vcf.gz.tbi",
        "5905e5b523ef67617864b7f02435ceadcad1f7c06d299a8a73f1d2a7ec2348a3",
    ),
    (
        "population_snvs.metadata.json",
        "c9d7e681387902d2cf633467c00a4db6d88a482d6c4275651e72344580088950",
    ),
    (
        "population_snvs.tsv",
        "ecfd803973444de28e3e4bd775b8b2bb0b6ba6ce51d88a07f08850c17aecf414",
    ),
    (
        "repeat_alleles.tsv",
        "116b713c399d1af40b9f47fcbc7e3dfa9cd82279286b8494ab981e2dbb244b50",
    ),
    (
        "repeat_catalog.metadata.json",
        "3458c73eac9521abc77eb5c90aabb1db7007b9390e79149d003f06e2d5cd3296",
    ),
    (
        "repeat_catalog.tsv",
        "768fe42dfacd5d2199ee1fb0b185dddcc2a8a473b2592dc42c84b541fd654462",
    ),
    (
        "resources/references/ref-main.fa",
        "d0982fb1ffedb5c12b26792a6cf5bfcc531747239ccd6155d89827150a5aff86",
    ),
];

/// El tracto del locus de un motivo, en `chr1`, de la base 701 a la 724.
const SINGLE_MOTIF_TRACT: (&str, usize, usize) = ("chr1", 701, 724);
/// El tracto del locus compuesto, en `chr2`, de la base 301 a la 330.
const COMPOSITE_TRACT: (&str, usize, usize) = ("chr2", 301, 330);

fn temporary() -> PathBuf {
    std::env::temp_dir().join(format!(
        "gps-huella-ssr-azar-{}-{}-{}",
        std::process::id(),
        NONCE.fetch_add(1, Ordering::Relaxed),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("reloj")
            .as_nanos()
    ))
}

/// Directorio temporal del escenario: se borra al soltarse.
struct TemporaryRoot(PathBuf);

impl Drop for TemporaryRoot {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

/// Escenario 10: referencia simulada muy rica en A/T (A y T a 0,4), de modo que
/// el relleno también deja homopolímeros casuales que la detección encuentra, la
/// sección de microsatélites con el deslizamiento común, el `(AC)12` declarado
/// en `chr1` sin alelos propios y el compuesto `(CAG)4(CA)9` en `chr2` con dos
/// alelos escritos; matriz generada de treinta SNV y VCF comprimido.
fn simulated_reference_with_declared_loci(root: &Path) -> PathBuf {
    let config = root.join("general.toml");
    fs::write(
        &config,
        format!(
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
             [population_snvs]\nmode = \"generate\"\n\n[population_snvs.generate]\n\
             count_mode = \"exact\"\nlocus_count = 30\nspatial_mode = \"uniform\"\n\
             substitution_profile = \"uniform_snv12_v1\"\n\n\
             [[population_snvs.generate.populations]]\npopulation_id = \"P1\"\n\
             frequency_model = \"uniform\"\nmin_alt_af = 0.2\nmax_alt_af = 0.8\n\n\
             [reference]\nkind = \"simulated\"\nid = \"ref-main\"\n\n\
             [reference.composition]\nA = 0.4\nC = 0.1\nG = 0.1\nT = 0.4\n\n\
             [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 2000\n\n\
             [[reference.sequences]]\nid = \"chr2\"\nclass = \"chromosome\"\nlength = 1500\n\n\
             [reference.repeat_detection]\n\n\
             [reference.repeat_detection.slippage]\nmodel = \"stepwise\"\nmean_events = 1.0\n\n\
             [[reference.repeat_loci]]\nid = \"STR-AC\"\nsequence = \"chr1\"\nstart = 701\n\
             end = 724\nmotif = \"AC\"\n\n\
             [[reference.repeat_loci]]\nid = \"STR-C\"\nsequence = \"chr2\"\nstart = 301\n\
             end = 330\nmotifs = [\"CAG\", \"CA\"]\nreference_units = [4, 9]\n\n\
             [[reference.repeat_loci.alleles]]\nunits = [4, 9]\nfrequency = 0.5\n\n\
             [[reference.repeat_loci.alleles]]\nunits = [4, 10]\nfrequency = 0.5\n\n\
             [[initial_populations]]\npopulation_id = \"P1\"\nindividual_count = 3\nploidy = 2\n\
             genotype_model = \"hwe\"\nindividual_ids = [\"sample-A\", \"sample-B\", \"sample-C\"]\n\n\
             [vcf_output]\nmode = \"bgzf\"\n\n"
        ),
    )
    .expect("configuración");
    config
}

/// Ejecuta `run` con el binario del proyecto y devuelve el directorio
/// publicado.
///
/// **La configuración se pasa por una ruta relativa, desde el propio
/// directorio del escenario**: la ruta tal como se escribe se publica en la
/// configuración efectiva y en el manifiesto, y una absoluta cambiaría en cada
/// ejecución.
fn run_binary(root: &Path, config: &Path) -> PathBuf {
    let destination = root.join("published");
    let output = Command::new(env!("CARGO_BIN_EXE_genome-population-simulator"))
        .current_dir(root)
        .arg("run")
        .arg(config.file_name().expect("nombre de la configuración"))
        .arg("--output")
        .arg("published")
        .output()
        .expect("binario del simulador");
    assert!(
        output.status.success(),
        "la ejecución falló\n{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    destination
}

fn walk(root: &Path, directory: &Path, found: &mut Vec<PathBuf>) {
    for entry in fs::read_dir(directory).expect("directorio publicado") {
        let path = entry.expect("entrada").path();
        if path.is_dir() {
            walk(root, &path, found);
        } else {
            found.push(path.strip_prefix(root).expect("relativa").to_path_buf());
        }
    }
}

/// El contenido descomprimido de un fichero BGZF.
fn decompressed(path: &Path) -> Option<Vec<u8>> {
    let mut text = Vec::new();
    bgzf::io::Reader::new(fs::File::open(path).ok()?)
        .read_to_end(&mut text)
        .ok()?;
    Some(text)
}

/// Huella de **todos** los ficheros publicados: la del fichero y, para los
/// comprimidos, la de su contenido.
fn fingerprint(destination: &Path) -> BTreeMap<String, String> {
    let mut paths = Vec::new();
    walk(destination, destination, &mut paths);
    let mut table = BTreeMap::new();
    for relative in paths {
        let full = destination.join(&relative);
        let name = relative.to_string_lossy().into_owned();
        table.insert(name.clone(), digest(&fs::read(&full).expect("fichero")));
        if name.ends_with(".gz") {
            let content =
                decompressed(&full).unwrap_or_else(|| panic!("{name}: no es un BGZF legible"));
            table.insert(format!("{name}#content"), digest(&content));
        }
    }
    table
}

fn render(table: &BTreeMap<String, String>) -> String {
    table
        .iter()
        .map(|(path, sha)| format!("    (\"{path}\", \"{sha}\"),\n"))
        .collect()
}

/// Las bases de una secuencia del FASTA publicado, leído como texto.
fn published_sequence(destination: &Path, id: &str) -> String {
    let fasta = fs::read_to_string(destination.join("resources/references/ref-main.fa"))
        .expect("FASTA publicado");
    fasta
        .split('>')
        .find(|record| record.lines().next().is_some_and(|header| header == id))
        .unwrap_or_else(|| panic!("la secuencia {id} en el FASTA publicado"))
        .lines()
        .skip(1)
        .collect()
}

/// Control positivo del escenario 10, con aritmética de aquí y leyendo solo lo
/// publicado:
///
/// - el FASTA lleva, en el tramo de cada locus declarado, el tracto escrito en
///   esta prueba: `AC` doce veces, y `CAG` cuatro veces seguido de `CA` nueve;
/// - el catálogo publicado lleva los dos declarados con sus fronteras y origen
///   `declared`, y además algún detectado, de modo que la huella cubre
///   también el relleno que la detección barre;
/// - la configuración efectiva publica los dos loci declarados.
///
/// **Lo que este control no discrimina:** que el catálogo nombre los dos loci
/// con esas fronteras lo impone la propia entrada (mandan las del declarado), y
/// un productor que plante una base más allá ya hace fallar la ejecución en el
/// juez de los recursos publicados, que regenera la referencia por su cuenta.
/// La lectura del tracto en el FASTA solo es la que muere cuando productor y
/// juez se equivocan a la vez. Un cambio del relleno que los dos compartan lo
/// caza solo la huella (cabecera).
fn control(destination: &Path) {
    let chr1 = published_sequence(destination, SINGLE_MOTIF_TRACT.0);
    assert_eq!(
        &chr1[SINGLE_MOTIF_TRACT.1 - 1..SINGLE_MOTIF_TRACT.2],
        "AC".repeat(12),
        "el (AC)12 en chr1:701-724"
    );
    let chr2 = published_sequence(destination, COMPOSITE_TRACT.0);
    assert_eq!(
        &chr2[COMPOSITE_TRACT.1 - 1..COMPOSITE_TRACT.2],
        "CAG".repeat(4) + &"CA".repeat(9),
        "el (CAG)4(CA)9 en chr2:301-330"
    );
    let catalog = fs::read_to_string(destination.join("repeat_catalog.tsv")).expect("catálogo");
    let rows = catalog
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let declared = rows
        .iter()
        .filter(|fields| fields[6] == "declared")
        .map(|fields| (fields[0], fields[1], fields[2], fields[3]))
        .collect::<Vec<_>>();
    assert_eq!(
        declared,
        vec![
            ("STR-AC", "chr1", "701", "724"),
            ("STR-C", "chr2", "301", "330")
        ],
        "{catalog}"
    );
    assert!(
        rows.iter().any(|fields| fields[6] == "detected"),
        "el relleno tiene que dejar algún microsatélite detectado:\n{catalog}"
    );
    let effective: Value = serde_json::from_slice(
        &fs::read(destination.join("effective-config.json")).expect("configuración efectiva"),
    )
    .expect("JSON");
    let ids = effective["repeat_loci"]
        .as_array()
        .expect("loci declarados en la efectiva")
        .iter()
        .map(|locus| locus["id"].as_str().expect("identificador").to_owned())
        .collect::<Vec<_>>();
    assert_eq!(ids, ["STR-AC", "STR-C"]);
}

/// **Escenario 10. Referencia simulada con dos loci declarados —uno de un
/// motivo y uno compuesto— y detección, con matriz generada y VCF comprimido:
/// los bytes son los congelados.**
///
/// Muere si cambia el plantado de los declarados en la referencia simulada, el
/// relleno que lo rodea, la detección sobre esa referencia, el catálogo, los
/// alelos, la matriz generada, la verdad, el VCF o su índice, y también si la
/// configuración efectiva o el manifiesto ganan un campo.
#[test]
fn a_simulated_reference_with_declared_loci_and_detection_keeps_its_frozen_bytes() {
    let root = temporary();
    fs::create_dir_all(&root).expect("raíz del escenario");
    let _cleanup = TemporaryRoot(root.clone());
    let config = simulated_reference_with_declared_loci(&root);
    let destination = run_binary(&root, &config);
    // Control positivo: el escenario es de verdad el que dice ser, de modo que
    // la huella no es la de un caso degenerado.
    control(&destination);
    let observed = fingerprint(&destination);
    for needle in [
        "population_snvs.tsv",
        "population_snvs.metadata.json",
        "effective-config.json",
        "manifest.json",
        "outputs/truth.jsonl",
        "outputs/truth.vcf.gz",
        "outputs/truth.vcf.gz.",
        "repeat_catalog.tsv",
        "repeat_catalog.metadata.json",
        "repeat_alleles.tsv",
        "resources/references/ref-main.fa",
    ] {
        assert!(
            observed.keys().any(|path| path.contains(needle)),
            "el escenario tiene que publicar algo que contenga «{needle}»; publicó\n{}",
            render(&observed)
        );
    }
    let expected: BTreeMap<String, String> = SIMULATED_REFERENCE_WITH_DECLARED_LOCI
        .iter()
        .map(|(path, sha)| ((*path).to_owned(), (*sha).to_owned()))
        .collect();
    assert_eq!(
        observed,
        expected,
        "los bytes publicados han cambiado. NO se actualiza el literal sin decidir por escrito \
         que el cambio es intencionado. Tabla observada:\n{}",
        render(&observed)
    );
}
