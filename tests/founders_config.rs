//! La sección `[founders]` de la configuración (entrega 19 de la versión 2):
//! sus claves y límites (V2-FUN-01), los huecos del modelo demes
//! (V2-FUN-06), la población muestreada (V2-FUN-03), lo que no se admite
//! junto a ella (V2-SUM-01, V2-AUT-03) y `[output] trees` (V2-SAL-02). Sin
//! `[founders]`, la configuración sale igual que antes.
//!
//! Solo se lee la configuración: aquí no se ejecuta msprime.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::workdir;
use genome_population_simulator::config::Scenario;

/// Un modelo demes de un deme, con dos huecos.
const MODEL: &str = "\
time_units: generations
demes:
  - name: P1
    epochs:
      - start_size: {{ size }}
        end_time: {{end}}
";

/// Escribe `model` como `modelo.yaml` en un directorio propio de la prueba
/// y devuelve el directorio.
fn with_model(name: &str, model: &str) -> PathBuf {
    let dir = workdir(name);
    fs::write(dir.join("modelo.yaml"), model).unwrap();
    dir
}

/// Una configuración mínima con `[founders]`; `founders` son las líneas de
/// la sección y `rest`, lo que va detrás.
fn config(founders: &str, rest: &str) -> String {
    format!(
        "seed = \"5eed00000000000000000000000000000000000000000000000000000000f001\"\n\
         [reference]\n\
         sequences = [{{ id = \"chr1\", length = 1000 }}]\n\
         [[populations]]\n\
         id = \"P1\"\n\
         size = 3\n\
         [founders]\n\
         model = \"modelo.yaml\"\n\
         {founders}\n\
         {rest}\n"
    )
}

const RATES: &str = "snp_rate = 1.25e-8\nrecombination_rate = 1e-8";
const PARAMETERS: &str = "[founders.parameters]\nsize = 10000\nend = 0";

fn parse(dir: &Path, text: &str) -> Result<Scenario, String> {
    Scenario::parse(text, dir)
}

fn rejected(dir: &Path, text: &str, expected: &str) {
    let error = parse(dir, text).unwrap_err();
    assert!(error.contains(expected), "{expected}: {error}\n{text}");
}

/// La sección se lee entera: la ruta del modelo resuelta contra el
/// directorio del TOML, su texto tal cual, el modelo rellenado, los valores
/// de los huecos como texto, las tasas y el intérprete.
#[test]
fn the_founders_section_is_read_with_its_model_filled() {
    let dir = with_model("founders_config_read", MODEL);
    let text = config(
        &format!("{RATES}\npython = \"/usr/bin/python3\""),
        PARAMETERS,
    );
    let scenario = parse(&dir, &text).unwrap();
    let founders = scenario.founders.as_ref().expect("founders");
    assert_eq!(founders.model_path, dir.join("modelo.yaml"));
    assert_eq!(founders.model_template, MODEL);
    assert_eq!(
        founders.model,
        MODEL.replace("{{ size }}", "10000").replace("{{end}}", "0")
    );
    assert_eq!(
        founders.parameters,
        BTreeMap::from([
            ("end".to_owned(), "0".to_owned()),
            ("size".to_owned(), "10000".to_owned()),
        ])
    );
    assert_eq!(founders.snp_rate, 1.25e-8);
    assert_eq!(founders.recombination_rate, 1e-8);
    assert_eq!(founders.python, Some(PathBuf::from("/usr/bin/python3")));
    assert!(!scenario.trees);
    assert_eq!(scenario.populations.len(), 1);
    assert!(
        scenario
            .input_files()
            .contains(&dir.join("modelo.yaml").as_path())
    );
}

/// Un modelo sin huecos no necesita `[founders.parameters]`, y se pasa
/// byte a byte.
#[test]
fn a_model_without_holes_needs_no_parameters() {
    let model =
        "time_units: generations\ndemes:\n  - name: P1\n    epochs:\n      - start_size: 100\n";
    let dir = with_model("founders_config_no_holes", model);
    let founders = parse(&dir, &config(RATES, "")).unwrap().founders.unwrap();
    assert_eq!(founders.model, model);
    assert!(founders.parameters.is_empty());
}

/// Un número se inserta con su forma decimal más corta que se relee igual,
/// sin exponente; un entero, tal cual.
#[test]
fn numbers_are_inserted_in_their_shortest_decimal_form() {
    let cases = [
        ("1.25e-8", "0.0000000125"),
        ("0.1", "0.1"),
        ("1e4", "10000"),
        ("2.5e5", "250000"),
        ("0.30000000000000004", "0.30000000000000004"),
        ("-2.5", "-2.5"),
        ("150000", "150000"),
        ("-7", "-7"),
        ("1.0", "1"),
    ];
    let dir = with_model("founders_config_numbers", "value: {{x}}\n");
    for (written, inserted) in cases {
        let text = config(RATES, &format!("[founders.parameters]\nx = {written}"));
        let founders = parse(&dir, &text).unwrap().founders.unwrap();
        assert_eq!(founders.model, format!("value: {inserted}\n"), "{written}");
        assert_eq!(founders.parameters["x"], inserted, "{written}");
        // Se relee igual.
        let reread: f64 = inserted.parse().unwrap();
        let original: f64 = written.parse().unwrap();
        assert_eq!(reread.to_bits(), original.to_bits(), "{written}");
    }
}

/// Una cadena se inserta tal cual, sin comillas añadidas: con espacios,
/// comillas y el infinito de demes.
#[test]
fn strings_are_inserted_as_they_are() {
    let dir = with_model("founders_config_strings", "a: {{a}}\nb: {{b}}\nc: {{c}}\n");
    let text = config(
        RATES,
        "[founders.parameters]\na = \".inf\"\nb = 'dos  palabras \"x\"'\nc = \"\"",
    );
    let founders = parse(&dir, &text).unwrap().founders.unwrap();
    assert_eq!(founders.model, "a: .inf\nb: dos  palabras \"x\"\nc: \n");
}

/// Los huecos admiten espacios dentro, y un mismo hueco puede repetirse.
#[test]
fn holes_admit_spaces_inside_and_may_repeat() {
    let dir = with_model("founders_config_spaces", "{{x}} {{ x }} {{   x\t}}\n");
    let text = config(RATES, "[founders.parameters]\nx = 3");
    let founders = parse(&dir, &text).unwrap().founders.unwrap();
    assert_eq!(founders.model, "3 3 3\n");
}

/// Cada hueco necesita un valor y cada valor, un hueco; el error nombra el
/// que falla. Toda `{{` abre un hueco, sin escape: una sin cerrar es un
/// error con su línea, y un nombre que no es de letras, cifras y `_`,
/// también.
#[test]
fn holes_and_values_must_match_one_to_one() {
    let dir = with_model("founders_config_holes", MODEL);
    rejected(
        &dir,
        &config(RATES, "[founders.parameters]\nsize = 10000"),
        "el hueco «{{end}}» no tiene valor en [founders.parameters]",
    );
    rejected(
        &dir,
        &config(RATES, ""),
        "el hueco «{{size}}» no tiene valor",
    );
    rejected(
        &dir,
        &config(RATES, &format!("{PARAMETERS}\nmigration = 0.1")),
        "[founders.parameters] `migration` no aparece como hueco «{{migration}}» en el modelo \
         modelo.yaml",
    );
    let dir = with_model("founders_config_unclosed", "a: 1\nb: {{x\n");
    rejected(
        &dir,
        &config(RATES, "[founders.parameters]\nx = 1"),
        "[founders] model modelo.yaml, línea 2: hueco «{{» sin «}}»",
    );
    let dir = with_model("founders_config_bad_name", "a: {{a-b}}\n");
    rejected(
        &dir,
        &config(RATES, "[founders.parameters]\na = 1"),
        "nombre de hueco no válido «a-b»",
    );
    // Una `{{` dentro de un comentario del YAML también abre un hueco.
    let dir = with_model("founders_config_comment", "# usa {{size}} aquí\na: 1\n");
    rejected(
        &dir,
        &config(RATES, ""),
        "el hueco «{{size}}» no tiene valor",
    );
}

/// Los valores son números finitos o cadenas.
#[test]
fn parameters_must_be_finite_numbers_or_strings() {
    let dir = with_model("founders_config_values", "{{x}}\n");
    for value in ["true", "[1, 2]", "{ a = 1 }", "1979-05-27"] {
        rejected(
            &dir,
            &config(RATES, &format!("[founders.parameters]\nx = {value}")),
            "[founders.parameters] `x` debe ser un número o una cadena",
        );
    }
    for value in ["inf", "-inf", "nan"] {
        rejected(
            &dir,
            &config(RATES, &format!("[founders.parameters]\nx = {value}")),
            "un número debe ser finito",
        );
    }
}

/// `snp_rate` en (0, 10⁻²], obligatoria; `recombination_rate` en [0, 0,5],
/// obligatoria en esta entrega (no hay mapa).
#[test]
fn the_rates_are_checked_at_their_limits() {
    let dir = with_model("founders_config_rates", MODEL);
    let with = |snp: &str, recombination: &str| {
        config(
            &format!("snp_rate = {snp}\nrecombination_rate = {recombination}"),
            PARAMETERS,
        )
    };
    for (snp, recombination) in [("1e-2", "0"), ("5e-324", "0.5"), ("0.00999", "0.4999999")] {
        let founders = parse(&dir, &with(snp, recombination))
            .unwrap_or_else(|e| panic!("{snp} {recombination}: {e}"))
            .founders
            .unwrap();
        assert_eq!(founders.snp_rate, snp.parse::<f64>().unwrap());
        assert_eq!(
            founders.recombination_rate,
            recombination.parse::<f64>().unwrap()
        );
    }
    for snp in [
        "0",
        "-0.0",
        "-1e-8",
        "0.010000000000000002",
        "1",
        "nan",
        "inf",
    ] {
        rejected(
            &dir,
            &with(snp, "1e-8"),
            "[founders] snp_rate debe estar en (0, 0.01]",
        );
    }
    for recombination in ["-5e-324", "-1e-8", "0.5000000000000001", "1", "nan", "inf"] {
        rejected(
            &dir,
            &with("1e-8", recombination),
            "[founders] recombination_rate debe estar en [0, 0.5]",
        );
    }
    rejected(
        &dir,
        &config("snp_rate = 1e-8", PARAMETERS),
        "[founders] necesita recombination_rate",
    );
    rejected(
        &dir,
        &config("recombination_rate = 1e-8", PARAMETERS),
        "missing field `snp_rate`",
    );
}

/// Las claves de entregas posteriores son un error que dice que aún no
/// están disponibles, no una clave desconocida; las demás claves
/// desconocidas, sí.
#[test]
fn later_keys_are_not_available_yet_and_unknown_keys_are_refused() {
    let dir = with_model("founders_config_later", MODEL);
    for (line, rest, expected) in [
        (
            "recombination_map = \"mapa.txt\"",
            "",
            "[founders] recombination_map (el mapa de recombinación",
        ),
        (
            "selfing = 0.5",
            "",
            "[founders] selfing (la autofecundación",
        ),
        ("indel_rate = 1e-9", "", "[founders] indel_rate (los indels"),
        (
            "structural_rate = 1e-9",
            "",
            "[founders] structural_rate (los estructurales",
        ),
        (
            "microsatellite_rate = 1e-5",
            "",
            "[founders] microsatellite_rate (los microsatélites",
        ),
        (
            "",
            "[founders.structural]\ninsertion_fraction = 0.5",
            "[founders.structural] (los estructurales",
        ),
    ] {
        let text = config(
            &format!("{RATES}\n{line}"),
            &format!("{PARAMETERS}\n{rest}"),
        );
        let error = parse(&dir, &text).unwrap_err();
        assert!(error.contains(expected), "{expected}: {error}");
        assert!(
            error.contains("aún no está disponible en esta versión de gps"),
            "{error}"
        );
        assert!(!error.contains("unknown field"), "{error}");
    }
    let error = parse(
        &dir,
        &config(&format!("{RATES}\nmutation_rate = 1e-8"), PARAMETERS),
    )
    .unwrap_err();
    assert!(error.contains("unknown field `mutation_rate`"), "{error}");
}

/// `python`: un nombre suelto se queda tal cual (se busca en `PATH`), una
/// ruta relativa se resuelve contra el directorio del TOML y una absoluta
/// se queda; vacía, es un error.
#[test]
fn the_python_key_is_a_name_or_a_path() {
    let dir = with_model("founders_config_python", MODEL);
    for (written, expected) in [
        ("python3", PathBuf::from("python3")),
        (".venv/bin/python", dir.join(".venv/bin/python")),
        ("/opt/py/bin/python", PathBuf::from("/opt/py/bin/python")),
    ] {
        let text = config(&format!("{RATES}\npython = \"{written}\""), PARAMETERS);
        let founders = parse(&dir, &text).unwrap().founders.unwrap();
        assert_eq!(founders.python, Some(expected), "{written}");
    }
    rejected(
        &dir,
        &config(&format!("{RATES}\npython = \"\""), PARAMETERS),
        "[founders] python no puede estar vacía",
    );
}

/// Un modelo que no se puede leer es un error que lo nombra.
#[test]
fn an_unreadable_model_is_named() {
    let dir = workdir("founders_config_missing_model");
    let error = parse(&dir, &config(RATES, PARAMETERS)).unwrap_err();
    assert!(
        error.contains("[founders] model: no se puede leer el modelo demes")
            && error.contains("modelo.yaml"),
        "{error}"
    );
}

/// Lo que no se admite junto a `[founders]` (V2-SUM-01), cada cosa con su
/// mensaje, que dice qué hacer.
#[test]
fn what_founders_exclude_is_refused_with_what_to_do() {
    let dir = with_model("founders_config_excluded", MODEL);
    let base = config(RATES, PARAMETERS);
    let snvs = |line: &str| format!("{base}[snvs]\n{line}\n");
    for (line, expected) in [
        ("snps = 10", "[snvs] `snps` no se admite con [founders]"),
        ("snp_mean = 1.0", "[snvs] `snp_mean` no se admite"),
        ("snp_density = 0.1", "[snvs] `snp_density` no se admite"),
        ("indels = 1", "[snvs] `indels` no se admite"),
        ("indel_mean = 1.0", "[snvs] `indel_mean` no se admite"),
        ("indel_density = 0.1", "[snvs] `indel_density` no se admite"),
        (
            "outside_weight = 1.0",
            "[snvs] `outside_weight` no se admite",
        ),
        (
            "[[snvs.regions]]\nsequence = \"chr1\"\nstart = 1\nend = 10\nweight = 1.0",
            "[snvs] [[snvs.regions]] no se admite",
        ),
    ] {
        rejected(&dir, &snvs(line), expected);
    }
    rejected(&dir, &snvs("snps = 0"), "[founders] snp_rate");
    rejected(
        &dir,
        &snvs("indels = 0"),
        "los indels ligados de los fundadores aún no están disponibles",
    );
    rejected(
        &dir,
        &snvs("outside_weight = 1.0"),
        "dónde caen las variantes lo decide la genealogía",
    );
    let population = |line: &str| base.replace("size = 3\n", &format!("size = 3\n{line}\n"));
    for (line, expected) in [
        (
            "inbreeding = 0.0",
            "la población «P1»: `inbreeding` no se admite con [founders]",
        ),
        (
            "individual_inbreeding = { model = \"uniform\", min = 0.0, max = 0.1 }",
            "la población «P1»: `individual_inbreeding` no se admite con [founders]",
        ),
        (
            "frequencies = { model = \"uniform\", min = 0.05, max = 0.5 }",
            "la población «P1»: `frequencies` no se admite con [founders]",
        ),
    ] {
        rejected(&dir, &population(line), expected);
    }
    // Con `[snvs]` que solo da el perfil de sustituciones hay matriz
    // generada (vacía) para el resto del programa, que admitiría el
    // espectro: lo rechaza la comprobación de los fundadores, no la de
    // siempre.
    rejected(
        &dir,
        &format!(
            "{}[snvs]\nsubstitution_profile = \"uniform\"\n",
            population("frequencies = { model = \"uniform\", min = 0.05, max = 0.5 }")
        ),
        "la población «P1»: `frequencies` no se admite con [founders]",
    );
    rejected(
        &dir,
        &population("inbreeding = 0.5"),
        "[founders] selfing, que aún no está disponible",
    );
    rejected(
        &dir,
        &format!("{base}[roh]\nmean = 1.0\n"),
        "[roh] no se admite con [founders]",
    );
    rejected(
        &dir,
        &format!("{base}[microsatellites]\nmean_steps = 1.0\n"),
        "[microsatellites] aún no se admite con [founders]",
    );
}

/// Lo que sí se admite junto a `[founders]` (V2-SUM-01): lo suministrado,
/// el perfil de sustituciones y la forma de los *indels* de `[snvs]`, las
/// privadas, los estructurales por copia, las lecturas, las salidas y otra
/// ploidía.
#[test]
fn what_founders_admit_is_read_as_today() {
    let dir = with_model("founders_config_admitted", MODEL);
    let base = config(RATES, PARAMETERS);
    for extra in [
        "[snvs]\ngenotypes = \"g.vcf.gz\"",
        "[snvs]\ntsv = \"s.tsv\"",
        "[snvs]\nvcf = \"s.vcf.gz\"",
        "[snvs]\nchanges = \"c.tsv\"",
        "[snvs]\nsubstitution_profile = \"human_harris2017_approx\"\ninsertion_fraction = 0.3\n\
         length_geometric_p = 0.5\nmax_indel_length = 10",
        "[private]\nsnp_mean = 1.0",
        "[structural]\ndeletions = { mean = 1.0 }",
        "[reads]\ncoverage = 1.0",
        "[output]\nhaplotypes = true\nchain = true",
    ] {
        let scenario =
            parse(&dir, &format!("{base}{extra}\n")).unwrap_or_else(|e| panic!("{extra}: {e}"));
        assert!(scenario.founders.is_some(), "{extra}");
    }
    let haploid = format!("ploidy = 1\n{base}");
    assert_eq!(parse(&dir, &haploid).unwrap().ploidy, 1);
}

/// En esta entrega se muestrea un solo deme, y su `id` debe valer para gps
/// y para demes a la vez: letras y cifras ASCII y `_`, sin empezar por
/// cifra. Una palabra reservada de Python es un identificador válido para
/// demes (`str.isidentifier()`).
#[test]
fn exactly_one_population_whose_id_is_a_deme_name() {
    let dir = with_model("founders_config_population", MODEL);
    let base = config(RATES, PARAMETERS);
    let two = base.replace(
        "[founders]",
        "[[populations]]\nid = \"P2\"\nsize = 1\n[founders]",
    );
    rejected(&dir, &two, "hace falta una sola [[populations]] y hay 2");
    for id in ["_a", "class", "A1_b", "x"] {
        let text = base.replace("id = \"P1\"", &format!("id = \"{id}\""));
        let scenario = parse(&dir, &text).unwrap_or_else(|e| panic!("{id}: {e}"));
        assert_eq!(scenario.populations[0].id, id);
    }
    for id in ["1a", "9", "a-b", "a.b", "a|b", "a+b"] {
        let text = base.replace("id = \"P1\"", &format!("id = \"{id}\""));
        rejected(&dir, &text, "debe ser también un nombre válido de demes");
    }
    // Lo que gps ya no admite se rechaza con el mensaje de gps.
    let text = base.replace("id = \"P1\"", "id = \"a b\"");
    rejected(
        &dir,
        &text,
        "el identificador de población «a b» no es válido",
    );
}

/// `[output] trees`: falso por omisión; verdadero, solo con `[founders]`, y
/// entonces aparece en `scenario.json`.
#[test]
fn trees_need_founders() {
    let dir = with_model("founders_config_trees", MODEL);
    let base = config(RATES, PARAMETERS);
    let scenario = parse(&dir, &format!("{base}[output]\ntrees = true\n")).unwrap();
    assert!(scenario.trees);
    assert_eq!(scenario.effective_json()["trees"], true);
    let scenario = parse(&dir, &format!("{base}[output]\ntrees = false\n")).unwrap();
    assert!(!scenario.trees);
    assert!(scenario.effective_json().get("trees").is_none());
    let plain = "[reference]\nsequences = [{ id = \"chr1\", length = 1000 }]\n\
                 [[populations]]\nid = \"P1\"\nsize = 1\n[output]\ntrees = true\n";
    rejected(
        &dir,
        plain,
        "[output] trees = true necesita la sección [founders]",
    );
    let scenario = parse(&dir, &plain.replace("trees = true", "trees = false")).unwrap();
    assert!(!scenario.trees && scenario.founders.is_none());
}

fn repository(path: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(path)
}

/// **Sin `[founders]`, todo igual que antes** (V2-FUN-01, V2-VAL-03): los
/// parámetros efectivos de `scenario.json` de la configuración de
/// referencia y de las del banco son los de la versión 1, con su huella
/// BLAKE3 tomada en el commit 92d6594, antes de esta entrega; y no hay
/// fundadores ni genealogía.
#[test]
fn without_founders_the_configuration_is_read_as_before() {
    let frozen = [
        ("uso/referencia.toml", FROZEN_REFERENCIA),
        ("benchmarks/funcion-1/nuevo/r0.toml", FROZEN_R0),
        (
            "benchmarks/funcion-1/nuevo/r1-completo.toml",
            FROZEN_R1_COMPLETO,
        ),
        ("benchmarks/funcion-1/nuevo/r2.toml", FROZEN_R2),
    ];
    for (path, expected) in frozen {
        let scenario = Scenario::load(&repository(path)).unwrap();
        assert!(scenario.founders.is_none() && !scenario.trees, "{path}");
        let json = scenario.effective_json().to_string();
        assert_eq!(
            blake3::hash(json.as_bytes()).to_hex().as_str(),
            expected,
            "{path}"
        );
    }
}

const FROZEN_REFERENCIA: &str = "ac1e916981b6643d9facf59913f8e2c0549873a697bc0a4f080d6fe50c84c928";
const FROZEN_R0: &str = "d6e93f836a1327aa20c514410c7d73b4be7cb0e93cd69e85538c3109ab478aa8";
const FROZEN_R1_COMPLETO: &str = "75c8ce59b4053e5e3dd6d62512a57fd06c80a47774da275851902e42e3469d11";
const FROZEN_R2: &str = "9e7fd580cb642e28d9ca546f7ec1410568e671cb1a886b656573ef274581eb6f";
