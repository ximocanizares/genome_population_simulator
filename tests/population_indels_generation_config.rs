//! **`[population_snvs.generate.indels]` en los documentos, la configuración
//! efectiva, el manifiesto y el juez** (paso F2.2.32 del plan de *indels*
//! poblacionales; REQ-CONF-129, REQ-MAN-91, DTC-106).
//!
//! - La tabla se admite en el documento general v2 y en el v4 y llega igual a
//!   la configuración efectiva en memoria y a la publicada.
//! - Un campo desconocido dentro de la tabla, o un recuento con un campo que
//!   no es el del padre, se rechazan, en Rust y en el esquema, juzgado por el
//!   validador externo en Python.
//! - La efectiva y el manifiesto publican el bloque `generated_indels`, que
//!   valida su esquema, y el juez de los recursos publicados rechaza cada
//!   cosa que el bloque puede decir mal.
//! - Con microsatélites detectados de verdad, ninguna fila generada toca un
//!   tracto del catálogo publicado (regla de tocar reescrita aquí).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use genome_population_simulator::application::{EffectivePopulationSnvs, load_and_validate_config};
use genome_population_simulator::execution::execute_validated_config;
use genome_population_simulator::population_snvs::{GeneratedIndels, GeneratedLocusCount};
use genome_population_simulator::results::validate_published_resources;
use serde_json::{Value, json};

static NONCE: AtomicU64 = AtomicU64::new(0);

const SEED: &str = "000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f";

struct Package {
    root: PathBuf,
}

impl Drop for Package {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.root);
    }
}

impl Package {
    fn new() -> Self {
        let root = std::env::temp_dir().join(format!(
            "gps-indels-generation-config-{}-{}",
            std::process::id(),
            NONCE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&root).expect("directorio");
        Self { root }
    }

    fn destination(&self) -> PathBuf {
        self.root.join("published")
    }

    fn json(&self, name: &str) -> Value {
        serde_json::from_slice(&fs::read(self.destination().join(name)).expect("publicado"))
            .expect("JSON")
    }
}

/// Un documento general con matriz generada, `generate` con la cantidad
/// `count` y la tabla `indels` tal cual.
fn document(version: &str, count: &str, indels: &str) -> String {
    format!(
        "config_kind = \"general\"\nschema_version = \"{version}\"\nseed = \"{SEED}\"\n\n\
         [population_snvs]\nmode = \"generate\"\n\n[population_snvs.generate]\n{count}\n\
         spatial_mode = \"uniform\"\nsubstitution_profile = \"uniform_snv12_v1\"\n\n\
         {indels}\
         [[population_snvs.generate.populations]]\npopulation_id = \"P1\"\n\
         frequency_model = \"uniform\"\nmin_alt_af = 0.6\nmax_alt_af = 0.99\n\n\
         [[population_snvs.generate.populations]]\npopulation_id = \"P2\"\n\
         frequency_model = \"uniform\"\nmin_alt_af = 0.6\nmax_alt_af = 0.99\n\n\
         [reference]\nkind = \"simulated\"\nid = \"ref-main\"\n\n\
         [reference.composition]\nA = 0.3\nC = 0.2\nG = 0.2\nT = 0.3\n\n\
         [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 900\n\n\
         [[initial_populations]]\npopulation_id = \"P1\"\nindividual_count = 2\nploidy = 2\n\
         genotype_model = \"hwe\"\nindividual_ids = [\"sample-A\", \"sample-B\"]\n\n\
         [[initial_populations]]\npopulation_id = \"P2\"\nindividual_count = 1\nploidy = 2\n\
         genotype_model = \"hwe\"\nindividual_ids = [\"sample-C\"]\n\n"
    )
}

const EXACT: &str = "count_mode = \"exact\"\nlocus_count = 200";
const INDELS: &str = "[population_snvs.generate.indels]\nlocus_count = 150\n\
                      insertion_fraction = 0.25\nmax_length = 12\n\n";

fn write(package: &Package, text: &str) -> PathBuf {
    let path = package.root.join("general.toml");
    fs::write(&path, text).expect("TOML");
    path
}

fn publish(text: &str) -> Package {
    let package = Package::new();
    let config = load_and_validate_config(&write(&package, text)).expect("configuración válida");
    execute_validated_config(&config, &package.destination()).expect("publicación");
    package
}

/// El validador de esquemas externo, en Python: `true` si la instancia vale.
fn schema_accepts(schema: &str, instance: &Value) -> bool {
    let path = std::env::temp_dir().join(format!(
        "gps-indels-schema-{}-{}.json",
        std::process::id(),
        NONCE.fetch_add(1, Ordering::Relaxed)
    ));
    fs::write(&path, serde_json::to_vec(instance).expect("JSON")).expect("instancia");
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let output = Command::new("python3")
        .arg(root.join("tests/external_jsonschema_validator.py"))
        .arg(root.join("schemas").join(schema))
        .arg(&path)
        .output()
        .expect("validador externo en Python");
    let _ = fs::remove_file(&path);
    output.status.success()
}

/// El documento TOML como JSON, leído por `tomllib` de Python: independiente
/// del lector del programa.
/// Una alteración del bloque `generated_indels`.
type BlockEdit = fn(&mut Value);

/// **El esquema cierra el bloque `generated_indels`**: un recuento exacto no
/// entero, una lista de limitaciones que no son las cuatro y una longitud
/// máxima por encima de 49 se rechazan; el documento intacto vale.
fn assert_schema_closes_the_indel_block(schema: &str, document: &Value) {
    assert!(
        schema_accepts(schema, document),
        "{schema}: el documento intacto"
    );
    let mutations: [(&str, BlockEdit); 4] = [
        ("recuento exacto no entero", |block| {
            block["count"]["declared"] = json!(80.5);
        }),
        ("una sola limitación", |block| {
            block["limitations"]
                .as_array_mut()
                .expect("lista")
                .truncate(1);
        }),
        ("longitud efectiva 60", |block| {
            block["max_length"]["effective"] = json!(60);
        }),
        ("longitud declarada 60", |block| {
            block["max_length"]["declared"] = json!(60);
        }),
    ];
    for (label, mutate) in mutations {
        let mut broken = document.clone();
        mutate(&mut broken["population_snvs"]["generated_indels"]);
        assert!(!schema_accepts(schema, &broken), "{schema}: {label}");
    }
}

/// El esquema de la versión que el documento publicado declara.
fn effective_schema(document: &Value) -> String {
    format!(
        "effective-config-v{}.schema.json",
        document["schema_version"].as_str().expect("versión")
    )
}

fn manifest_schema(document: &Value) -> String {
    format!(
        "manifest-general-v{}.schema.json",
        document["schema_version"].as_str().expect("versión")
    )
}

fn toml_as_json(text: &str) -> Value {
    let output = Command::new("python3")
        .arg("-c")
        .arg("import json, sys, tomllib; print(json.dumps(tomllib.loads(sys.stdin.read())))")
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .spawn()
        .and_then(|mut child| {
            use std::io::Write as _;
            child
                .stdin
                .take()
                .expect("entrada")
                .write_all(text.as_bytes())?;
            child.wait_with_output()
        })
        .expect("tomllib de Python");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("JSON")
}

fn judge(package: &Package, effective: &Value, manifest: &Value) -> String {
    match validate_published_resources(
        &package.destination(),
        &package.destination().join("effective-config.json"),
        &serde_json::to_vec_pretty(effective).expect("JSON"),
        &package.destination().join("manifest.json"),
        &serde_json::to_vec_pretty(manifest).expect("JSON"),
        None,
    ) {
        Ok(()) => "ACCEPTED".to_owned(),
        Err(error) => error.context().get("detail").cloned().unwrap_or_default(),
    }
}

/// **La tabla se admite en v2 y en v4 y llega igual a la efectiva**: en
/// memoria, con lo declarado y lo omitido; y publicada, con los parámetros
/// declarados y efectivos, la cita y los avisos de los valores por omisión,
/// las limitaciones, el recuento sorteado y el reparto por el resto. Los
/// documentos publicados valen contra su esquema, y el documento general
/// contra el suyo, con el validador externo.
#[test]
fn the_indel_table_is_admitted_in_v2_and_v4_and_reaches_the_effective_config() {
    for version in ["2", "4"] {
        let text = document(version, EXACT, INDELS);
        assert!(
            schema_accepts(
                &format!("config-general-v{version}.schema.json"),
                &toml_as_json(&text)
            ),
            "v{version}: el esquema del documento general rechaza la tabla"
        );
        let package = Package::new();
        let config = load_and_validate_config(&write(&package, &text)).expect("configuración");
        let Some(EffectivePopulationSnvs::Generate { parameters }) = config.population_snvs()
        else {
            panic!("matriz generada");
        };
        assert_eq!(
            parameters.indels,
            Some(GeneratedIndels {
                count: GeneratedLocusCount::Exact(150),
                insertion_fraction: Some(0.25),
                length_geometric_p: None,
                max_length: Some(12),
            })
        );
        execute_validated_config(&config, &package.destination()).expect("publicación");
        let effective = package.json("effective-config.json");
        let manifest = package.json("manifest.json");
        let block = &effective["population_snvs"]["generated_indels"];
        assert_eq!(block, &manifest["population_snvs"]["generated_indels"]);
        assert_eq!(
            block["count"],
            json!({"field": "locus_count", "declared": 150})
        );
        assert_eq!(
            block["insertion_fraction"],
            json!({"declared": 0.25, "effective": 0.25})
        );
        assert_eq!(
            block["length_geometric_p"],
            json!({"declared": null, "effective": 0.3})
        );
        assert_eq!(
            block["max_length"],
            json!({"declared": 12, "effective": 12})
        );
        assert_eq!(block["drawn_count"], json!(150));
        assert!(
            block["defaults_source"]["citation"]
                .as_str()
                .is_some_and(|text| text.contains("doi:10.1101/gr.148718.112"))
        );
        assert_eq!(
            block["defaults_source"]["warnings"]
                .as_array()
                .map(Vec::len),
            Some(3)
        );
        assert_eq!(block["limitations"].as_array().map(Vec::len), Some(5));
        assert!(
            block["remainder_split"]
                .as_array()
                .is_some_and(|groups| !groups.is_empty()),
            "con 350 variantes en 900 bases tiene que haber solapes"
        );
        assert_schema_closes_the_indel_block(&effective_schema(&effective), &effective);
        assert_schema_closes_the_indel_block(&manifest_schema(&manifest), &manifest);
        assert_eq!(judge(&package, &effective, &manifest), "ACCEPTED");
    }
}

/// **Sin la tabla no se publica el bloque**, y el esquema lo rechaza en una
/// matriz que no es generada.
#[test]
fn without_the_table_there_is_no_block_and_it_only_fits_a_generated_matrix() {
    let package = publish(&document("4", EXACT, ""));
    let effective = package.json("effective-config.json");
    assert!(
        effective["population_snvs"]
            .get("generated_indels")
            .is_none()
    );
    assert!(schema_accepts(&effective_schema(&effective), &effective));
    let with = publish(&document("4", EXACT, INDELS)).json("effective-config.json");
    let mut foreign = with.clone();
    foreign["population_snvs"]["mode"] = json!("supplied");
    assert!(schema_accepts(&effective_schema(&with), &with));
    assert!(!schema_accepts(&effective_schema(&foreign), &foreign));
}

/// **Un campo desconocido dentro de la tabla, o un recuento con un campo que
/// no es el del padre, se rechazan** en Rust y en el esquema. Cada caso tiene
/// su lado aceptado en la misma prueba: la tabla con el campo del padre.
#[test]
fn unknown_fields_and_a_foreign_count_field_are_rejected() {
    let cases = [
        (
            EXACT,
            "[population_snvs.generate.indels]\nlocus_count = 3\nmystery = 1\n\n",
            false,
        ),
        (
            EXACT,
            "[population_snvs.generate.indels]\nmean_loci = 3\n\n",
            false,
        ),
        (EXACT, "[population_snvs.generate.indels]\n\n", false),
        (
            EXACT,
            "[population_snvs.generate.indels]\nlocus_count = 3\nmean_loci = 3\n\n",
            false,
        ),
        (
            "count_mode = \"poisson\"\nmean_loci = 20",
            "[population_snvs.generate.indels]\nmean_density_per_base = 0.01\n\n",
            false,
        ),
        (
            "count_mode = \"poisson\"\nmean_loci = 20",
            "[population_snvs.generate.indels]\nmean_loci = 5\n\n",
            true,
        ),
        (
            EXACT,
            "[population_snvs.generate.indels]\nlocus_count = 3\n\n",
            true,
        ),
    ];
    for (count, indels, valid) in cases {
        for version in ["2", "4"] {
            let text = document(version, count, indels);
            let package = Package::new();
            assert_eq!(
                load_and_validate_config(&write(&package, &text)).is_ok(),
                valid,
                "Rust, v{version}: {indels}"
            );
            assert_eq!(
                schema_accepts(
                    &format!("config-general-v{version}.schema.json"),
                    &toml_as_json(&text)
                ),
                valid,
                "esquema, v{version}: {indels}"
            );
        }
    }
    // Y los dominios de los parámetros, que juzga la validación del generador
    // al resolver la configuración.
    for (indels, field) in [
        ("insertion_fraction = 1.5", "insertion_fraction"),
        ("length_geometric_p = 0.0", "length_geometric_p"),
        ("max_length = 50", "max_length"),
    ] {
        let text = document(
            "4",
            EXACT,
            &format!("[population_snvs.generate.indels]\nlocus_count = 3\n{indels}\n\n"),
        );
        let package = Package::new();
        let error = load_and_validate_config(&write(&package, &text)).expect_err(field);
        assert!(
            error.render_human().contains(field),
            "{field}: {}",
            error.render_human()
        );
        assert!(
            !schema_accepts("config-general-v4.schema.json", &toml_as_json(&text)),
            "{field}"
        );
    }
}

/// Una alteración de los dos documentos publicados.
type Mutation = Box<dyn Fn(&mut Value)>;

fn block(document: &mut Value) -> &mut Value {
    &mut document["population_snvs"]["generated_indels"]
}

/// **El juez de los recursos publicados juzga el bloque `generated_indels`**:
/// cada caso altera una sola cosa **en los dos documentos por igual** —para
/// que la comparación entre efectiva y manifiesto no lo cace antes— y espera
/// el motivo exacto. El control positivo es el paquete intacto.
#[test]
fn the_published_judge_rejects_what_the_indel_block_can_say_wrong() {
    let package = publish(&document("4", EXACT, INDELS));
    let effective = package.json("effective-config.json");
    let manifest = package.json("manifest.json");
    assert_eq!(judge(&package, &effective, &manifest), "ACCEPTED");
    let presence = "population_snvs.generated_indels aparece si y solo si el TOML declara \
                    population_snvs.generate.indels";
    let parameters = "population_snvs.generated_indels no publica los parámetros, la fuente y \
                      las limitaciones que da la configuración";
    let drawn = "population_snvs.generated_indels.drawn_count no es el número de indels del TSV";
    let split = "population_snvs.generated_indels.remainder_split no es el reparto por el resto \
                 de las frecuencias del TSV";
    let not_a_row = "un valor de population_snvs.generated_indels.remainder_split no es una \
                     fila del TSV de esa población";
    let twice = "una fila aparece dos veces en population_snvs.generated_indels.remainder_split";
    let span = "un grupo de population_snvs.generated_indels.remainder_split no es el tramo de \
                sus filas, en su orden";
    let missing = "un locus compuesto del TSV con más de una fila no está en \
                   population_snvs.generated_indels.remainder_split";
    let first_value = "/remainder_split/0/values";
    let cases: Vec<(&str, &str, Mutation)> = vec![
        (
            "sin bloque",
            presence,
            Box::new(|document| {
                document["population_snvs"]
                    .as_object_mut()
                    .expect("enlace")
                    .remove("generated_indels");
            }),
        ),
        (
            "proporción efectiva",
            parameters,
            Box::new(|document| {
                block(document)["insertion_fraction"]["effective"] = json!(0.26);
            }),
        ),
        (
            "lo declarado",
            parameters,
            Box::new(|document| {
                block(document)["max_length"]["declared"] = json!(null);
            }),
        ),
        (
            "un aviso",
            parameters,
            Box::new(|document| {
                block(document)["defaults_source"]["warnings"][0] = json!("Otra cosa.");
            }),
        ),
        (
            "una limitación de menos",
            parameters,
            Box::new(|document| {
                block(document)["limitations"]
                    .as_array_mut()
                    .expect("lista")
                    .pop();
            }),
        ),
        (
            "un campo de más",
            parameters,
            Box::new(|document| {
                block(document)["extra"] = json!(1);
            }),
        ),
        (
            "sin recuento sorteado",
            parameters,
            Box::new(|document| {
                block(document)
                    .as_object_mut()
                    .expect("bloque")
                    .remove("drawn_count");
            }),
        ),
        (
            "recuento sorteado",
            drawn,
            Box::new(|document| {
                block(document)["drawn_count"] = json!(151);
            }),
        ),
        (
            "efectiva que no es la del TSV",
            split,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                // **El último alelo del grupo**, y con la sorteada cambiada a la
                // vez: la fórmula sigue cumpliéndose en él y ningún alelo
                // posterior depende de su efectiva, así que solo la igualdad
                // con el TSV puede cazarlo. Con el segundo de un grupo de tres
                // o más, la fórmula del tercero lo cazaría antes y la igualdad
                // con el TSV quedaría sin probar (lo comprobó una mutación el
                // 05/11/2026).
                let last = values.as_array().expect("lista").len() - 1;
                let value = values[last]["effective"].as_f64().expect("decimal");
                let sampled = values[last]["sampled"].as_f64().expect("decimal");
                values[last]["effective"] = json!(value / 2.0);
                values[last]["sampled"] = json!(sampled / 2.0);
            }),
        ),
        (
            "sorteada que no da la efectiva",
            split,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                let sampled = values[1]["sampled"].as_f64().expect("decimal");
                values[1]["sampled"] = json!(sampled * 0.99);
            }),
        ),
        (
            "sorteada que no es un número",
            split,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                values[0]["sampled"] = json!("0.5");
            }),
        ),
        (
            "la primera repartida",
            split,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                let sampled = values[0]["sampled"].as_f64().expect("decimal");
                values[0]["sampled"] = json!(sampled * 0.99);
            }),
        ),
        (
            "un grupo de una fila",
            split,
            Box::new(|document| {
                // **Un grupo cuya primera fila cubre el tramo entero** (una
                // deleción con algo dentro): truncado a esa fila sigue siendo
                // una fila del TSV y el tramo de sus filas, de modo que solo la
                // exigencia de dos filas puede cazarlo. Con otro grupo lo
                // cazaría antes la coherencia del tramo.
                let groups = block(document)["remainder_split"]
                    .as_array_mut()
                    .expect("grupos");
                let group = groups
                    .iter_mut()
                    .find(|group| {
                        group["values"][0]["position"] == group["position"]
                            && group["values"][0]["ref"] == group["ref"]
                    })
                    .expect("un grupo cuya primera fila cubre el tramo");
                group["values"].as_array_mut().expect("lista").truncate(1);
            }),
        ),
        (
            "una variante ajena",
            not_a_row,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                values[0]["variant_id"] = json!("VAR_AJENA");
            }),
        ),
        (
            "alt de un valor",
            not_a_row,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                values[0]["alt"] = json!("ACGTACGT");
            }),
        ),
        (
            "posición de un valor",
            not_a_row,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                values[0]["position"] = json!("999");
            }),
        ),
        (
            "ref de un valor",
            not_a_row,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                values[0]["ref"] = json!("ACGTACGT");
            }),
        ),
        (
            "un valor repetido dentro del grupo",
            twice,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                let copy = values[0].clone();
                values.as_array_mut().expect("lista").insert(1, copy);
            }),
        ),
        (
            "un grupo duplicado",
            twice,
            Box::new(|document| {
                let groups = block(document)["remainder_split"]
                    .as_array_mut()
                    .expect("grupos");
                let copy = groups[0].clone();
                groups.push(copy);
            }),
        ),
        (
            "posición del grupo",
            span,
            Box::new(|document| {
                block(document)["remainder_split"][0]["position"] = json!("1");
            }),
        ),
        (
            "ref del grupo",
            span,
            Box::new(|document| {
                block(document)["remainder_split"][0]["ref"] = json!("A");
            }),
        ),
        (
            "secuencia del grupo",
            span,
            Box::new(|document| {
                block(document)["remainder_split"][0]["contig"] = json!("chrX");
            }),
        ),
        (
            "valores fuera de orden",
            span,
            Box::new(move |document| {
                let values = block(document).pointer_mut(first_value).expect("valores");
                values.as_array_mut().expect("lista").swap(0, 1);
            }),
        ),
        (
            "reparto vacío",
            missing,
            Box::new(|document| {
                block(document)["remainder_split"] = json!([]);
            }),
        ),
        (
            "un grupo quitado",
            missing,
            Box::new(|document| {
                block(document)["remainder_split"]
                    .as_array_mut()
                    .expect("grupos")
                    .remove(0);
            }),
        ),
        (
            "una fila quitada de un grupo de tres o más",
            missing,
            Box::new(|document| {
                // La última: el tramo y la fórmula de las que quedan siguen
                // valiendo si la quitada no alargaba el tramo, de modo que se
                // elige un grupo donde no lo alarga.
                let groups = block(document)["remainder_split"]
                    .as_array_mut()
                    .expect("grupos");
                let group = groups
                    .iter_mut()
                    .find(|group| {
                        let values = group["values"].as_array().expect("lista");
                        values.len() >= 3
                            && values[0]["position"] == group["position"]
                            && values[0]["ref"] == group["ref"]
                    })
                    .expect("un grupo de tres filas cuya primera cubre el tramo");
                group["values"].as_array_mut().expect("lista").pop();
            }),
        ),
        (
            "dos loci en un grupo",
            span,
            Box::new(|document| {
                // El primer grupo absorbe otro posterior de la misma población
                // y secuencia que no lo toca, con el `ref` de los dos seguidos:
                // las filas, el orden y la secuencia valen, y solo la exigencia
                // de un tramo sin huecos puede cazarlo. Sin ella, lo cazaría
                // después la fórmula, con otro motivo (lo comprobó una mutación
                // de la raíz el 05/11/2026).
                let groups = block(document)["remainder_split"]
                    .as_array_mut()
                    .expect("grupos");
                let first = groups[0].clone();
                let end = |group: &Value| {
                    group["position"]
                        .as_str()
                        .and_then(|position| position.parse::<u64>().ok())
                        .expect("posición")
                        + group["ref"].as_str().expect("ref").len() as u64
                };
                let index = groups
                    .iter()
                    .position(|group| {
                        group["population_id"] == first["population_id"]
                            && group["contig"] == first["contig"]
                            && group["position"]
                                .as_str()
                                .and_then(|position| position.parse::<u64>().ok())
                                .is_some_and(|start| start > end(&first))
                    })
                    .expect("un grupo posterior que no toca al primero");
                let other = groups.remove(index);
                let merged = &mut groups[0];
                merged["ref"] = json!(format!(
                    "{}{}",
                    first["ref"].as_str().expect("ref"),
                    other["ref"].as_str().expect("ref")
                ));
                let values = merged["values"].as_array_mut().expect("lista");
                values.extend(other["values"].as_array().expect("lista").iter().cloned());
            }),
        ),
        (
            "un grupo de dos filas quitado",
            missing,
            Box::new(|document| {
                // Un locus de exactamente dos filas: el más pequeño que la
                // auditoría tiene que contener.
                let groups = block(document)["remainder_split"]
                    .as_array_mut()
                    .expect("grupos");
                let index = groups
                    .iter()
                    .position(|group| group["values"].as_array().expect("lista").len() == 2)
                    .expect("un grupo de dos filas");
                groups.remove(index);
            }),
        ),
        (
            "dos valores de la misma posición fuera de orden",
            span,
            Box::new(|document| {
                // Dos alelos con la misma posición, que el orden canónico
                // separa por `ref` y `alt`: solo esa parte del orden puede
                // cazarlo. Sin ella, lo cazaría después la fórmula, con otro
                // motivo (mutación de la raíz del 05/11/2026).
                let groups = block(document)["remainder_split"]
                    .as_array_mut()
                    .expect("grupos");
                let (group, index) = groups
                    .iter_mut()
                    .find_map(|group| {
                        let values = group["values"].as_array().expect("lista");
                        let index = values
                            .windows(2)
                            .position(|pair| pair[0]["position"] == pair[1]["position"])?;
                        Some((group, index))
                    })
                    .expect("un grupo con dos alelos en la misma posición");
                group["values"]
                    .as_array_mut()
                    .expect("lista")
                    .swap(index, index + 1);
            }),
        ),
        (
            "sin reparto",
            split,
            Box::new(|document| {
                block(document)["remainder_split"] = json!({});
            }),
        ),
    ];
    for (label, expected, mutate) in cases {
        let (mut effective, mut manifest) = (effective.clone(), manifest.clone());
        mutate(&mut effective);
        mutate(&mut manifest);
        assert_ne!(
            effective,
            package.json("effective-config.json"),
            "{label}: no alteró"
        );
        assert_eq!(judge(&package, &effective, &manifest), expected, "{label}");
    }
}

/// **Un bloque sin tabla en el TOML se rechaza**, y el lector del manifiesto
/// no lo admite en una matriz que no sea generada ni si no es un objeto.
#[test]
fn a_block_without_the_table_or_outside_a_generated_matrix_is_rejected() {
    let with = publish(&document("4", EXACT, INDELS));
    let without = publish(&document("4", EXACT, ""));
    let mut effective = without.json("effective-config.json");
    let mut manifest = without.json("manifest.json");
    let borrowed = with.json("manifest.json")["population_snvs"]["generated_indels"].clone();
    for document in [&mut effective, &mut manifest] {
        *block(document) = borrowed.clone();
    }
    assert_eq!(
        judge(&without, &effective, &manifest),
        "population_snvs.generated_indels aparece si y solo si el TOML declara \
         population_snvs.generate.indels"
    );
    let reader = "population_snvs.generated_indels solo cabe, como objeto, en una matriz generada";
    let mut effective = with.json("effective-config.json");
    let mut manifest = with.json("manifest.json");
    for document in [&mut effective, &mut manifest] {
        *block(document) = json!([]);
    }
    assert_eq!(judge(&with, &effective, &manifest), reader);
    let mut effective = with.json("effective-config.json");
    let mut manifest = with.json("manifest.json");
    for document in [&mut effective, &mut manifest] {
        document["population_snvs"]["mode"] = json!("supplied");
    }
    assert_eq!(judge(&with, &effective, &manifest), reader);
}

/// Bases sin tiradas: ninguna repite la anterior ni la de dos atrás, para que
/// el detector solo encuentre lo plantado.
fn background(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    let mut bases: Vec<u8> = Vec::with_capacity(length);
    while bases.len() < length {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let candidate = b"ACGT"[usize::try_from(state % 4).expect("dos bits")];
        let n = bases.len();
        if (n >= 1 && bases[n - 1] == candidate) || (n >= 2 && bases[n - 2] == candidate) {
            continue;
        }
        bases.push(candidate);
    }
    bases
}

/// **Con microsatélites detectados de verdad, ninguna fila generada toca un
/// tracto del catálogo publicado** (DP-IND-15), con dos semillas. Las regiones
/// ponderadas rodean cada tracto plantado con seis bases a cada lado y no hay
/// peso fuera, de modo que casi todas las anclas elegibles están pegadas a un
/// tracto; la regla de tocar está reescrita aquí, en base 1.
#[test]
fn with_detected_microsatellites_no_generated_row_touches_the_published_catalog() {
    let mut chr1 = background(0x5DEE_CE66_D1CE_4E5B, 2400);
    let mut tracts = Vec::new();
    for (index, (motif, units)) in [("A", 12), ("CA", 10), ("GAT", 7), ("AAAG", 6), ("AC", 9)]
        .iter()
        .cycle()
        .take(20)
        .enumerate()
    {
        let start = 61 + 110 * index;
        let tract = motif.repeat(*units);
        let motif = motif.as_bytes();
        let flank = *b"ACGT"
            .iter()
            .find(|base| **base != motif[0] && **base != motif[motif.len() - 1])
            .expect("base libre");
        chr1[start - 1..start - 1 + tract.len()].copy_from_slice(tract.as_bytes());
        chr1[start - 2] = flank;
        chr1[start - 1 + tract.len()] = flank;
        tracts.push((start, start - 1 + tract.len()));
    }
    let regions: String = tracts
        .iter()
        .map(|(start, end)| {
            format!(
                "[[population_snvs.generate.regions]]\ncontig = \"chr1\"\nstart = {}\nend = {}\n\
                 weight = 1.0\n\n",
                start - 6,
                end + 6
            )
        })
        .collect();
    for seed in [
        SEED,
        "ff0102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1eff",
    ] {
        let package = Package::new();
        let mut fasta = String::from(">chr1\n");
        for chunk in chr1.chunks(70) {
            fasta.push_str(std::str::from_utf8(chunk).expect("ASCII"));
            fasta.push('\n');
        }
        fs::write(package.root.join("reference.fa"), fasta).expect("FASTA");
        let text = format!(
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{seed}\"\n\n\
             [population_snvs]\nmode = \"generate\"\n\n[population_snvs.generate]\n\
             count_mode = \"exact\"\nlocus_count = 60\nspatial_mode = \"weighted_regions\"\n\
             outside_weight = 0.0\nsubstitution_profile = \"uniform_snv12_v1\"\n\n{regions}\
             [population_snvs.generate.indels]\nlocus_count = 120\n\n\
             [[population_snvs.generate.populations]]\npopulation_id = \"P1\"\n\
             frequency_model = \"uniform\"\nmin_alt_af = 0.2\nmax_alt_af = 0.8\n\n\
             [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
             [reference.repeat_detection]\n\n[reference.repeat_detection.slippage]\n\
             model = \"stepwise\"\nmean_events = 1.0\n\n\
             [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = {}\n\n\
             [[initial_populations]]\npopulation_id = \"P1\"\nindividual_count = 2\nploidy = 2\n\
             genotype_model = \"hwe\"\nindividual_ids = [\"sample-A\", \"sample-B\"]\n\n",
            chr1.len()
        );
        let config = load_and_validate_config(&write(&package, &text)).expect("configuración");
        execute_validated_config(&config, &package.destination()).expect("publicación");
        let catalog = fs::read_to_string(package.destination().join("repeat_catalog.tsv"))
            .expect("catálogo")
            .lines()
            .skip(1)
            .map(|line| {
                let fields = line.split('\t').collect::<Vec<_>>();
                (
                    fields[2].parse::<u64>().expect("inicio"),
                    fields[3].parse::<u64>().expect("fin"),
                )
            })
            .collect::<Vec<_>>();
        assert!(
            catalog.len() >= 18,
            "se detectan los tractos plantados: {catalog:?}"
        );
        let matrix =
            fs::read_to_string(package.destination().join("population_snvs.tsv")).expect("matriz");
        let mut indels = 0;
        let mut beside = 0;
        for line in matrix.lines().skip(1) {
            let fields = line.split('\t').collect::<Vec<_>>();
            let p = fields[2].parse::<u64>().expect("posición");
            let (reference, alternate) = (fields[3], fields[4]);
            let k = reference.len().abs_diff(alternate.len()) as u64;
            for (first, last) in &catalog {
                let touches = match (reference.len(), alternate.len()) {
                    (1, 1) => *first <= p && p <= *last,
                    (_, 1) => p < *last && *first <= p + k,
                    _ => *first - 1 <= p && p <= *last,
                };
                assert!(!touches, "{p} {reference}>{alternate} toca {first}..{last}");
                if k > 0 && (p + 2 == *first || p == *last + 1) {
                    beside += 1;
                }
            }
            if k > 0 {
                indels += 1;
            }
        }
        assert_eq!(indels, 120);
        assert!(beside > 0, "ninguna fila *indel* queda junto a un tracto");
        let (effective, manifest) = (
            package.json("effective-config.json"),
            package.json("manifest.json"),
        );
        assert!(effective["population_snvs"]["generated_indels"].is_object());
        assert_eq!(manifest["schema_version"], json!("6"));
        assert_schema_closes_the_indel_block(&effective_schema(&effective), &effective);
        assert_schema_closes_the_indel_block(&manifest_schema(&manifest), &manifest);
        assert_eq!(judge(&package, &effective, &manifest), "ACCEPTED");
    }
}
