//! La sección `[founders]` de la configuración (entrega 19 de la versión 2):
//! sus claves y límites (V2-FUN-01), los huecos del modelo demes
//! (V2-FUN-06), las poblaciones muestreadas (V2-FUN-03, entrega 20), el mapa
//! de recombinación (V2-REC-02 y V2-REC-03, entrega 20), lo que no se admite
//! junto a ella (V2-SUM-01, V2-AUT-03) y `[output] trees` (V2-SAL-02). Sin
//! `[founders]`, la configuración sale igual que antes.
//!
//! Solo se lee la configuración: aquí no se ejecuta msprime.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use common::workdir;
use genome_population_simulator::config::{Recombination, Scenario};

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
    assert_eq!(founders.recombination, Recombination::Uniform(1e-8));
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

/// `snp_rate` en (0, 10⁻²], obligatoria; `recombination_rate` en
/// [0, 10⁻⁴] (hasta la 2.0.0, [0, 0,5]; el techo lo bajó el responsable el
/// 29/12/2026), obligatoria si no hay mapa. El mensaje dice por qué hay
/// techo. Muere con el techo de antes (0,5 y 10⁻³ se admitirían).
#[test]
fn the_rates_are_checked_at_their_limits() {
    let dir = with_model("founders_config_rates", MODEL);
    let with = |snp: &str, recombination: &str| {
        config(
            &format!("snp_rate = {snp}\nrecombination_rate = {recombination}"),
            PARAMETERS,
        )
    };
    for (snp, recombination) in [
        ("1e-2", "0"),
        ("5e-324", "1e-4"),
        ("0.00999", "9.999999e-5"),
    ] {
        let founders = parse(&dir, &with(snp, recombination))
            .unwrap_or_else(|e| panic!("{snp} {recombination}: {e}"))
            .founders
            .unwrap();
        assert_eq!(founders.snp_rate, snp.parse::<f64>().unwrap());
        assert_eq!(
            founders.recombination,
            Recombination::Uniform(recombination.parse::<f64>().unwrap())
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
    for recombination in [
        "-5e-324",
        "-1e-8",
        "0.00010000000000000002",
        "1e-3",
        "0.5",
        "1",
        "nan",
        "inf",
    ] {
        rejected(
            &dir,
            &with("1e-8", recombination),
            "[founders] recombination_rate debe estar en [0, 1e-4]",
        );
    }
    rejected(
        &dir,
        &with("1e-8", "1e-3"),
        "[founders] recombination_rate debe estar en [0, 1e-4]; vale 0.001: con tasas mayores \
         msprime no acaba en un tiempo razonable, y las tasas reales más altas rondan 1e-5 por \
         base",
    );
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

/// Todas las claves de la 2.0 están disponibles desde la entrega 23
/// (V2-FUN-01): ninguna dice ya «aún no está disponible», y una clave
/// desconocida sigue siendo un error de clave desconocida.
#[test]
fn every_key_is_available_and_unknown_keys_are_refused() {
    let dir = with_model("founders_config_later", MODEL);
    for (line, rest) in [
        ("indel_rate = 1e-9", ""),
        ("structural_rate = 1e-9", ""),
        (
            "structural_rate = 1e-9",
            "[founders.structural]\ninsertion_fraction = 0.5",
        ),
        ("microsatellite_rate = 1e-5", "[microsatellites]"),
        ("selfing = 0.5\nselfing_recombination_rate = 1e-5", ""),
    ] {
        let text = config(
            &format!("{RATES}\n{line}"),
            &format!("{PARAMETERS}\n{rest}"),
        );
        assert!(parse(&dir, &text).is_ok(), "{text}");
    }
    let error = parse(
        &dir,
        &config(&format!("{RATES}\nmutation_rate = 1e-8"), PARAMETERS),
    )
    .unwrap_err();
    assert!(error.contains("unknown field `mutation_rate`"), "{error}");
}

/// `microsatellite_rate` y `[microsatellites]` con fundadores (V2-FUN-01,
/// V2-SSR-02, V2-SUM-01, entrega 23): la tasa se lee, en (0, 0,01], sin
/// valor por omisión; es obligatoria con la sección y un error sin ella;
/// `mean_steps` es un error que remite a la tasa y ya no se exige;
/// `expansion_bias` ha de estar en (0, 1) (msprime no admite 0 ni 1), y
/// `max_units` se lee como siempre. Cada mensaje dice qué hacer.
#[test]
fn microsatellites_with_founders_need_their_rate_and_refuse_mean_steps() {
    let dir = with_model("founders_config_microsatellites", MODEL);
    let with = |line: &str, section: &str| {
        config(
            &format!("{RATES}\n{line}"),
            &format!("{PARAMETERS}\n{section}"),
        )
    };
    let scenario = parse(
        &dir,
        &with(
            "microsatellite_rate = 5e-5",
            "[microsatellites]\nexpansion_bias = 0.6\nmax_units = 50",
        ),
    )
    .unwrap();
    assert_eq!(
        scenario.founders.as_ref().unwrap().microsatellite_rate,
        Some(5e-5)
    );
    let microsatellites = scenario.microsatellites.as_ref().unwrap();
    assert_eq!(microsatellites.slippage.expansion_bias, 0.6);
    assert_eq!(microsatellites.slippage.mean_steps, 0.0);
    assert_eq!(microsatellites.criteria.max_units, 50);
    // Los extremos del rango: 0,01 sí; 0, negativo, más de 0,01, infinito o
    // NaN, no.
    assert!(
        parse(
            &dir,
            &with("microsatellite_rate = 0.01", "[microsatellites]")
        )
        .is_ok()
    );
    for value in ["0.0", "-1e-5", "0.0100001", "inf", "nan"] {
        rejected(
            &dir,
            &with(
                &format!("microsatellite_rate = {value}"),
                "[microsatellites]",
            ),
            "[founders] microsatellite_rate, la tasa de mutación de los microsatélites por \
             repetición y generación, debe estar en (0, 0.01]",
        );
    }
    rejected(
        &dir,
        &with("", "[microsatellites]"),
        "[microsatellites] con [founders] necesita [founders] microsatellite_rate",
    );
    rejected(
        &dir,
        &with("microsatellite_rate = 5e-5", ""),
        "[founders] microsatellite_rate, la tasa de mutación de los microsatélites, necesita \
         la sección [microsatellites]",
    );
    for section in [
        "[microsatellites]\nmean_steps = 1.0",
        "[microsatellites]\nmean_steps = 0.0",
    ] {
        rejected(
            &dir,
            &with("microsatellite_rate = 5e-5", section),
            "[microsatellites] mean_steps no se admite con [founders]: el número de pasos de \
             cada microsatélite sale de la genealogía y de la tasa [founders] \
             microsatellite_rate",
        );
    }
    for bias in ["0.0", "1.0"] {
        rejected(
            &dir,
            &with(
                "microsatellite_rate = 5e-5",
                &format!("[microsatellites]\nexpansion_bias = {bias}"),
            ),
            "[microsatellites] expansion_bias debe estar en (0, 1) con [founders]: el modelo de \
             microsatélites de msprime no admite 0 ni 1",
        );
    }
    // `max_units` llega hasta 2³² − 1, el tope de lo que recibe msprime;
    // por encima es un error de configuración, no un pánico al convertir.
    let units = |value: u64| {
        with(
            "microsatellite_rate = 5e-5",
            &format!("[microsatellites]\nmax_units = {value}"),
        )
    };
    assert_eq!(
        parse(&dir, &units(u64::from(u32::MAX)))
            .unwrap()
            .microsatellites
            .unwrap()
            .criteria
            .max_units,
        u32::MAX as usize
    );
    rejected(
        &dir,
        &units(u64::from(u32::MAX) + 1),
        "[microsatellites] max_units no puede pasar de 4294967295 con [founders]",
    );
    // Fuera de [0, 1], el mensaje de siempre.
    rejected(
        &dir,
        &with(
            "microsatellite_rate = 5e-5",
            "[microsatellites]\nexpansion_bias = 2.0",
        ),
        "[microsatellites] expansion_bias debe estar en [0, 1]",
    );
}

/// Sin `[founders]`, `mean_steps` sigue siendo obligatoria, ahora con un
/// mensaje propio en vez del de una clave que falta, y `expansion_bias` de
/// 0 o 1 sigue admitiéndose.
#[test]
fn without_founders_mean_steps_is_still_required() {
    let dir = workdir("founders_config_mean_steps");
    let text = |section: &str| {
        format!(
            "[reference]\nsequences = [{{ id = \"chr1\", length = 1000 }}]\n\
             [[populations]]\nid = \"P1\"\nsize = 3\n{section}\n"
        )
    };
    rejected(
        &dir,
        &text("[microsatellites]"),
        "[microsatellites] necesita mean_steps, la media de pasos de deslizamiento por linaje",
    );
    for bias in ["0.0", "1.0"] {
        let scenario = parse(
            &dir,
            &text(&format!(
                "[microsatellites]\nmean_steps = 1.0\nexpansion_bias = {bias}"
            )),
        )
        .unwrap();
        assert!(scenario.founders.is_none());
    }
}

/// `indel_rate` y `structural_rate` (V2-FUN-01, V2-CON-01, entrega 22): por
/// base y generación, 0 por omisión, finitas y no negativas; la suma de las
/// tres tasas, la que recibe msprime, como mucho 0,01, y el límite exacto
/// vale (0,005 + 0,003 + 0,002 suma 0,01 en `f64`). Fuera de eso, un error que
/// nombra la clave o la suma. Muere si se admite una tasa negativa, si la
/// cota se mira sobre `snp_rate` sola o si el límite se aplica estricto.
#[test]
fn indel_and_structural_rates_are_non_negative_and_the_total_is_bounded() {
    let dir = with_model("founders_config_conversion_rates", MODEL);
    let read = |lines: &str| {
        parse(
            &dir,
            &config(
                &format!("snp_rate = 0.005\nrecombination_rate = 1e-8\n{lines}"),
                PARAMETERS,
            ),
        )
    };
    let founders = read("").unwrap().founders.unwrap();
    assert_eq!((founders.indel_rate, founders.structural_rate), (0.0, 0.0));
    assert_eq!(founders.total_rate(), 0.005);
    let founders = read("indel_rate = 0.003\nstructural_rate = 0.002")
        .unwrap()
        .founders
        .unwrap();
    assert_eq!(
        (founders.indel_rate, founders.structural_rate),
        (0.003, 0.002)
    );
    assert_eq!(founders.total_rate(), 0.01);
    let founders = read("indel_rate = 0\nstructural_rate = 0")
        .unwrap()
        .founders
        .unwrap();
    assert_eq!(founders.total_rate(), 0.005);
    for (lines, expected) in [
        (
            "indel_rate = -1e-9",
            "[founders] indel_rate, la tasa de mutación que da indels por base y generación, \
             debe ser finita y no negativa; vale -0.000000001",
        ),
        (
            "structural_rate = -1e-9",
            "[founders] structural_rate, la tasa de mutación que da estructurales",
        ),
        ("indel_rate = inf", "[founders] indel_rate"),
        ("structural_rate = nan", "[founders] structural_rate"),
        (
            "indel_rate = 0.003\nstructural_rate = 0.0021",
            "[founders] la tasa total de mutación, snp_rate + indel_rate + structural_rate, \
             debe ser como mucho 0.01",
        ),
        ("indel_rate = 0.006", "debe ser como mucho 0.01"),
        ("structural_rate = 0.006", "debe ser como mucho 0.01"),
        ("indel_rate = \"1e-9\"", "invalid type"),
    ] {
        let error = read(lines).unwrap_err();
        assert!(error.contains(expected), "{expected}: {error}");
    }
}

/// `[founders.structural]` (V2-CON-05, entrega 22): `insertion_fraction` en
/// [0, 1], 0,5 por omisión; `min_length` 50 por omisión y nunca menos;
/// `max_length` 2000 por omisión (o `min_length` si es mayor) y como mucho
/// 10⁶; sin la sección, los valores por omisión. Necesita `structural_rate`
/// mayor que 0, y una clave desconocida es un error. Muere si se cambian los
/// valores por omisión o si un límite se aplica estricto.
#[test]
fn the_founders_structural_section_has_its_defaults_and_limits() {
    use genome_population_simulator::config::FoundersStructural;
    let dir = with_model("founders_config_structural", MODEL);
    let read = |rate: &str, section: &str| {
        parse(
            &dir,
            &config(
                &format!("{RATES}\n{rate}"),
                &format!("{PARAMETERS}\n{section}"),
            ),
        )
    };
    let shape =
        |rate: &str, section: &str| read(rate, section).unwrap().founders.unwrap().structural;
    let rate = "structural_rate = 1e-9";
    let default = FoundersStructural {
        insertion_fraction: 0.5,
        min_length: 50,
        max_length: 2000,
    };
    assert_eq!(shape("", ""), default);
    assert_eq!(shape(rate, ""), default);
    assert_eq!(shape(rate, "[founders.structural]"), default);
    assert_eq!(
        shape(
            rate,
            "[founders.structural]\ninsertion_fraction = 1.0\nmin_length = 50\nmax_length = 1000000"
        ),
        FoundersStructural {
            insertion_fraction: 1.0,
            min_length: 50,
            max_length: 1_000_000,
        }
    );
    assert_eq!(
        shape(
            rate,
            "[founders.structural]\ninsertion_fraction = 0.0\nmin_length = 3000"
        ),
        FoundersStructural {
            insertion_fraction: 0.0,
            min_length: 3000,
            max_length: 3000,
        }
    );
    assert_eq!(
        shape(
            rate,
            "[founders.structural]\nmin_length = 70\nmax_length = 70"
        )
        .max_length,
        70
    );
    for (rate, section, expected) in [
        (
            "",
            "[founders.structural]\ninsertion_fraction = 0.5",
            "[founders.structural] necesita [founders] structural_rate mayor que 0",
        ),
        (
            "structural_rate = 0",
            "[founders.structural]",
            "[founders.structural] necesita [founders] structural_rate mayor que 0",
        ),
        (
            rate,
            "[founders.structural]\ninsertion_fraction = 1.01",
            "[founders.structural] insertion_fraction, la fracción de inserciones, debe estar en \
             [0, 1]; vale 1.01",
        ),
        (
            rate,
            "[founders.structural]\ninsertion_fraction = -0.1",
            "insertion_fraction, la fracción de inserciones, debe estar en [0, 1]",
        ),
        (
            rate,
            "[founders.structural]\nmin_length = 49",
            "[founders.structural] hace falta 50 ≤ min_length ≤ max_length; valen 49 y 2000",
        ),
        (
            rate,
            "[founders.structural]\nmin_length = 80\nmax_length = 79",
            "hace falta 50 ≤ min_length ≤ max_length; valen 80 y 79",
        ),
        (
            rate,
            "[founders.structural]\nmax_length = 1000001",
            "[founders.structural] max_length debe ser como mucho 1000000",
        ),
        (
            rate,
            "[founders.structural]\nmean = 0.5",
            "unknown field `mean`",
        ),
    ] {
        let error = read(rate, section).unwrap_err();
        assert!(error.contains(expected), "{expected}: {error}");
    }
}

/// `selfing` (V2-FUN-01, V2-AUT-01, entrega 21): la tasa de
/// autofecundación, en [0, 1); por omisión, `None`. 0 se admite (sin
/// autofecundación), también escrito como entero. F = s / (2 − s) y el
/// factor de la recombinación, 1 − F; la recombinación configurada no se
/// toca al leer. Fuera de [0, 1), o con una ploidía distinta de 2, es un
/// error que lo dice; un valor que no es número, el error de tipo de
/// siempre. Ya no dice «aún no está disponible».
#[test]
fn selfing_is_a_rate_in_zero_one_and_needs_diploids() {
    let dir = with_model("founders_config_selfing", MODEL);
    let read = |line: &str, ploidy: &str| {
        let text = format!(
            "{ploidy}{}",
            config(&format!("{RATES}\n{line}"), PARAMETERS)
        );
        parse(&dir, &text)
    };
    let founders = read("", "").unwrap().founders.unwrap();
    assert_eq!(founders.selfing, None);
    assert_eq!(founders.inbreeding(), 0.0);
    assert_eq!(founders.recombination_factor(), 1.0);
    for (line, rate) in [
        ("selfing = 0", 0.0),
        ("selfing = 0.0", 0.0),
        ("selfing = 0.5", 0.5),
    ] {
        let founders = read(line, "").unwrap().founders.unwrap();
        assert_eq!(founders.selfing, Some(rate), "{line}");
        assert_eq!(founders.recombination, Recombination::Uniform(1e-8));
    }
    // `-0.0` es 0 y se guarda como 0, sin signo: si no, `scenario.json`
    // anotaría `-0.0` (revisión de cierre de la 2.0.0).
    let founders = read("selfing = -0.0", "").unwrap().founders.unwrap();
    assert!(founders.selfing.unwrap().is_sign_positive());
    // F = 0,5 / 1,5 = 1/3; factor 2/3, escritos aparte.
    let founders = read("selfing = 0.5", "").unwrap().founders.unwrap();
    assert!((founders.inbreeding() - 1.0 / 3.0).abs() < 1e-15);
    assert!((founders.recombination_factor() - 2.0 / 3.0).abs() < 1e-15);
    let founders = read("selfing = 0.999", "").unwrap().founders.unwrap();
    assert_eq!(founders.selfing, Some(0.999));
    for value in ["-0.1", "-1e-300", "1", "1.0", "1.5", "nan", "inf"] {
        let error = read(&format!("selfing = {value}"), "").unwrap_err();
        assert!(
            error.contains("[founders] selfing, la tasa de autofecundación, debe estar en [0, 1)"),
            "{value}: {error}"
        );
        assert!(!error.contains("aún no"), "{error}");
    }
    let error = read("selfing = \"0.5\"", "").unwrap_err();
    assert!(error.contains("invalid type"), "{error}");
    for ploidy in [1, 3, 4] {
        let error = read("selfing = 0.5", &format!("ploidy = {ploidy}\n")).unwrap_err();
        assert!(
            error.contains("[founders] selfing (la autofecundación) solo se admite en diploides")
                && error.contains(&format!("vale ploidy = {ploidy}")),
            "{ploidy}: {error}"
        );
        // Con 0 también: la clave solo es válida en diploides.
        assert!(read("selfing = 0", &format!("ploidy = {ploidy}\n")).is_err());
        // Sin la clave, cualquier ploidía.
        assert!(read("", &format!("ploidy = {ploidy}\n")).is_ok());
    }
    assert!(read("selfing = 0.5", "ploidy = 2\n").is_ok());
}

/// `selfing_recombination_rate` (V3-AUT-09, entrega 28b): por omisión,
/// `None`; en [0, 10⁻⁴], con los dos extremos, y sin tocar la recombinación de
/// `[founders]`, sea una tasa o un mapa. Con `selfing = 0` se admite; sin
/// `selfing`, o fuera de los límites, es un error que lo dice. `-0.0` se
/// guarda como 0, sin signo.
#[test]
fn the_selfing_recombination_rate_is_bounded_and_needs_selfing() {
    let dir = with_model("founders_config_selfing_recombination", MODEL);
    let read = |lines: &str| parse(&dir, &config(&format!("{RATES}\n{lines}"), PARAMETERS));
    let founders = read("selfing = 0.5").unwrap().founders.unwrap();
    assert_eq!(founders.selfing_recombination_rate, None);
    for (value, rate) in [("0", 0.0), ("1e-5", 1e-5), ("1e-4", 1e-4)] {
        for selfing in ["0.5", "0"] {
            let founders = read(&format!(
                "selfing = {selfing}\nselfing_recombination_rate = {value}"
            ))
            .unwrap()
            .founders
            .unwrap();
            assert_eq!(founders.selfing_recombination_rate, Some(rate), "{value}");
            assert_eq!(founders.recombination, Recombination::Uniform(1e-8));
        }
    }
    let founders = read("selfing = 0.5\nselfing_recombination_rate = -0.0")
        .unwrap()
        .founders
        .unwrap();
    assert!(
        founders
            .selfing_recombination_rate
            .unwrap()
            .is_sign_positive()
    );
    for value in ["-1e-9", "1.1e-4", "nan", "inf"] {
        let error = read(&format!(
            "selfing = 0.5\nselfing_recombination_rate = {value}"
        ))
        .unwrap_err();
        assert!(
            error.contains(
                "[founders] selfing_recombination_rate, la tasa de recombinación de las \
                 generaciones de autofecundación, debe estar en [0, 1e-4]; vale"
            ),
            "{value}: {error}"
        );
    }
    let error = read("selfing_recombination_rate = 1e-5").unwrap_err();
    assert!(
        error.contains(
            "[founders] selfing_recombination_rate, la tasa de recombinación de las \
             generaciones de autofecundación, necesita [founders] selfing"
        ),
        "{error}"
    );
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
        "los indels de los fundadores salen de la genealogía, con la tasa [founders] indel_rate",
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
    // V2-AUT-03 (entrega 21): la endogamia y los tramos de homocigosis
    // remiten a `[founders] selfing`, que ya existe; ninguno dice que «aún no
    // está disponible».
    for text in [
        population("inbreeding = 0.5"),
        population("individual_inbreeding = { model = \"uniform\", min = 0.0, max = 0.1 }"),
        format!("{base}[roh]\nmean = 1.0\n"),
    ] {
        let error = parse(&dir, &text).unwrap_err();
        assert!(
            error.contains(
                "toda la endogamia de los fundadores sale de la autofecundación: usa \
                            [founders] selfing"
            ),
            "{error}"
        );
        assert!(!error.contains("aún no"), "{error}");
    }
    rejected(
        &dir,
        &format!("{base}[roh]\nmean = 1.0\n"),
        "[roh] no se admite con [founders]",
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

/// **Varias poblaciones** (entrega 20, V2-FUN-03): con `[founders]`, el
/// escenario admite varias `[[populations]]`, cada una con su deme, y se
/// leen en el orden de la configuración, con sus individuos. El error de
/// «una sola población» de la entrega 19 ya no existe. Las comprobaciones de
/// cada población siguen valiendo para todas, también para la segunda: su
/// `id` debe valer para gps y para demes a la vez (letras y cifras ASCII y
/// `_`, sin empezar por cifra; una palabra reservada de Python es un
/// identificador válido para demes, `str.isidentifier()`), y no admite
/// endogamia ni frecuencias. Que el deme exista en el modelo y en el
/// presente lo comprueba el ayudante (`tests/founders_run.rs`).
#[test]
fn several_populations_whose_ids_are_deme_names() {
    let dir = with_model("founders_config_population", MODEL);
    let base = config(RATES, PARAMETERS);
    let two = base.replace(
        "[founders]",
        "[[populations]]\nid = \"P2\"\nindividual_ids = [\"x\", \"y\"]\n[founders]",
    );
    let scenario = parse(&dir, &two).unwrap();
    let ids: Vec<&str> = scenario.populations.iter().map(|p| p.id.as_str()).collect();
    assert_eq!(ids, ["P1", "P2"]);
    let individuals: Vec<(String, usize)> = scenario.individuals();
    let expected: Vec<(String, usize)> =
        [("P1_1", 0), ("P1_2", 0), ("P1_3", 0), ("x", 1), ("y", 1)]
            .iter()
            .map(|(id, population)| ((*id).to_owned(), *population))
            .collect();
    assert_eq!(individuals, expected);
    // Tres, sin que el mensaje de la entrega 19 aparezca.
    let three = two.replace(
        "[founders]",
        "[[populations]]\nid = \"P3\"\nsize = 1\n[founders]",
    );
    assert_eq!(parse(&dir, &three).unwrap().populations.len(), 3);
    // Las reglas de cada población también se aplican a la segunda.
    for id in ["_a", "class", "A1_b", "x"] {
        let text = base.replace("id = \"P1\"", &format!("id = \"{id}\""));
        let scenario = parse(&dir, &text).unwrap_or_else(|e| panic!("{id}: {e}"));
        assert_eq!(scenario.populations[0].id, id);
        let text = two.replace("id = \"P2\"", &format!("id = \"{id}\""));
        let scenario = parse(&dir, &text).unwrap_or_else(|e| panic!("{id}: {e}"));
        assert_eq!(scenario.populations[1].id, id);
    }
    for id in ["1a", "9", "a-b", "a.b", "a|b", "a+b"] {
        let text = base.replace("id = \"P1\"", &format!("id = \"{id}\""));
        rejected(&dir, &text, "debe ser también un nombre válido de demes");
        let text = two.replace("id = \"P2\"", &format!("id = \"{id}\""));
        rejected(&dir, &text, "debe ser también un nombre válido de demes");
    }
    rejected(
        &dir,
        &two.replace(
            "individual_ids = [\"x\", \"y\"]",
            "size = 2\ninbreeding = 0.1",
        ),
        "la población «P2»: `inbreeding` no se admite con [founders]",
    );
    rejected(
        &dir,
        &two.replace(
            "individual_ids = [\"x\", \"y\"]",
            "size = 2\nfrequencies = { model = \"uniform\", min = 0.05, max = 0.5 }",
        ),
        "la población «P2»: `frequencies` no se admite con [founders]",
    );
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

/// Una configuración con mapa de recombinación: dos secuencias, `chr1` de
/// 1000 bases y `chr2` de 500, y el mapa `mapa.txt` con el texto `map`, en
/// el directorio `dir` (que ya tiene el modelo).
fn map_config(dir: &Path, map: &str) -> String {
    fs::write(dir.join("mapa.txt"), map).unwrap();
    format!(
        "seed = \"5eed00000000000000000000000000000000000000000000000000000000f001\"\n\
         [reference]\n\
         sequences = [{{ id = \"chr1\", length = 1000 }}, {{ id = \"chr2\", length = 500 }}]\n\
         [[populations]]\n\
         id = \"P1\"\n\
         size = 3\n\
         [founders]\n\
         model = \"modelo.yaml\"\n\
         snp_rate = 1e-8\n\
         recombination_map = \"mapa.txt\"\n\
         {PARAMETERS}\n"
    )
}

const MAP_HEADER: &str = "Chromosome\tPosition(bp)\tRate(cM/Mb)\tMap(cM)\n";

/// El mapa leído (V2-REC-02, V2-REC-03): por secuencia, los tramos desde 0
/// (la primera fila llevada a 0, con las bases rellenadas anotadas) y la
/// tasa de cada tramo convertida de cM/Mb a por base (× 10⁻⁸), con la
/// cabecera de cuatro columnas, espacios y tabuladores mezclados, fin de
/// línea de Windows y líneas en blanco, que no son filas. Las filas de una
/// secuencia pueden ir intercaladas con las de otra. El mapa entra en los
/// ficheros de entrada (la huella del lote, V2-LOT-03) y su BLAKE3 es la
/// del fichero. Muere si la conversión no es 10⁻⁸ (con 10⁻⁶ las tasas
/// salen 100 veces mayores), si la primera fila no se lleva a 0 o si el
/// mapa no está en `input_files`.
#[test]
fn a_recombination_map_is_read_into_segments_per_sequence() {
    let dir = with_model("founders_config_map_read", MODEL);
    let map = format!(
        "{MAP_HEADER}chr1 100\t2.5 0.1\r\nchr2\t0\t1.5\t0\n\n   \nchr1\t400\t0\t0.2\nchr1  999  10  3\n"
    );
    let scenario = parse(&dir, &map_config(&dir, &map)).unwrap();
    let founders = scenario.founders.as_ref().unwrap();
    let Recombination::Map(read) = &founders.recombination else {
        panic!("{:?}", founders.recombination);
    };
    assert_eq!(read.name, "mapa.txt");
    assert_eq!(read.path, dir.join("mapa.txt"));
    assert_eq!(read.blake3, blake3::hash(map.as_bytes()).to_hex().as_str());
    let ids: Vec<&str> = read.sequences.iter().map(|s| s.id.as_str()).collect();
    assert_eq!(ids, ["chr1", "chr2"]);
    let chr1 = read.sequence("chr1").unwrap();
    assert_eq!(chr1.starts, [0, 400, 999]);
    assert_eq!(chr1.filled, 100);
    let close = |found: &[f64], expected: &[f64]| {
        assert_eq!(found.len(), expected.len(), "{found:?}");
        for (f, e) in found.iter().zip(expected) {
            assert!((f - e).abs() <= e * 1e-12, "{found:?} != {expected:?}");
        }
    };
    close(&chr1.rates, &[2.5e-8, 0.0, 1e-7]);
    let chr2 = read.sequence("chr2").unwrap();
    assert_eq!((chr2.starts.as_slice(), chr2.filled), (&[0][..], 0));
    close(&chr2.rates, &[1.5e-8]);
    assert!(read.sequence("chr3").is_none());
    assert!(
        scenario
            .input_files()
            .contains(&dir.join("mapa.txt").as_path()),
        "{:?}",
        scenario.input_files()
    );
    // La cabecera de tres columnas también vale, y las tasas en los límites
    // (0 y 10⁻⁴ por base, el techo: 10 000 cM/Mb).
    let three = "Chromosome Position(bp) Rate(cM/Mb)\nchr1 0 0\nchr1 10 1e4\nchr2 0 1\n";
    let scenario = parse(&dir, &map_config(&dir, three)).unwrap();
    let Recombination::Map(read) = scenario.founders.unwrap().recombination else {
        panic!("map");
    };
    close(&read.sequence("chr1").unwrap().rates, &[0.0, 1e-4]);
    // Con la marca de orden de bytes de UTF-8 al principio, se lee igual
    // (menor 4 de la revisión de la entrega 20: antes, la cabecera no se
    // reconocía).
    let marked = format!("\u{feff}{three}");
    let scenario = parse(&dir, &map_config(&dir, &marked)).unwrap();
    let Recombination::Map(read) = scenario.founders.unwrap().recombination else {
        panic!("map");
    };
    close(&read.sequence("chr1").unwrap().rates, &[0.0, 1e-4]);
    // La conversión es una división por 10⁸: un entero x da exactamente el
    // número de `xe-8`, también donde `x * 1e-8` da otro.
    for x in [3_u32, 12, 116] {
        let written: f64 = format!("{x}e-8").parse().unwrap();
        assert_ne!(f64::from(x) * 1e-8, written, "{x} must discriminate");
        let map = format!("{MAP_HEADER}chr1 0 {x} 0\nchr2 0 {x} 0\n");
        let scenario = parse(&dir, &map_config(&dir, &map)).unwrap();
        let Recombination::Map(read) = scenario.founders.unwrap().recombination else {
            panic!("map");
        };
        assert_eq!(read.sequence("chr1").unwrap().rates, [written], "{x}");
    }
}

/// `recombination_rate` y `recombination_map` se excluyen, y hace falta una
/// de las dos (V2-FUN-01).
#[test]
fn the_rate_and_the_map_exclude_each_other_and_one_is_needed() {
    let dir = with_model("founders_config_map_keys", MODEL);
    let map = format!("{MAP_HEADER}chr1 0 1 0\nchr2 0 1 0\n");
    let both = map_config(&dir, &map).replace(
        "recombination_map",
        "recombination_rate = 1e-8\nrecombination_map",
    );
    rejected(
        &dir,
        &both,
        "[founders] recombination_rate y recombination_map se excluyen",
    );
    rejected(
        &dir,
        &config("snp_rate = 1e-8", PARAMETERS),
        "[founders] necesita recombination_rate o recombination_map",
    );
}

/// **Cada error del mapa de V2-REC-02 nombra el fichero y la línea**, sin
/// salida: la cabecera que falta o trae otras columnas; una fila con otro
/// número de columnas; una secuencia que no está en la referencia;
/// posiciones que no crecen estrictamente; una posición o una tasa que no
/// es un número; una tasa negativa o fuera de límites tras convertirla; y
/// una posición igual o mayor que la longitud de su secuencia, también en
/// la primera fila. Una secuencia de la referencia sin filas es un error
/// que la nombra. Muere si se acepta una posición igual a la longitud.
#[test]
fn every_map_error_names_the_file_and_the_line() {
    let dir = with_model("founders_config_map_errors", MODEL);
    let tail = "chr2 0 1 0\n";
    let cases: Vec<(String, &str)> = vec![
        (
            String::new(),
            "línea 1: la primera línea debe ser la cabecera",
        ),
        (
            format!("chr1 0 1 0\n{tail}"),
            "línea 1: la primera línea debe ser la cabecera",
        ),
        (
            format!("Chromosome Position Rate(cM/Mb)\nchr1 0 1\n{tail}"),
            "línea 1: la primera línea debe ser la cabecera",
        ),
        (
            format!("Chromosome Rate(cM/Mb) Position(bp)\nchr1 0 1\n{tail}"),
            "línea 1: la primera línea debe ser la cabecera",
        ),
        (
            format!("Chromosome Position(bp) Rate(cM/Mb) Map(cM) Extra\nchr1 0 1 0 0\n{tail}"),
            "línea 1: la primera línea debe ser la cabecera",
        ),
        (
            format!("Chromosome Position(bp) Rate(cM/Mb) Other\nchr1 0 1 0\n{tail}"),
            "línea 1: la primera línea debe ser la cabecera",
        ),
        (
            format!("{MAP_HEADER}chr1 0 1 0\n{tail}chr1 10 1\n"),
            "línea 4: tiene 3 columnas y la cabecera 4",
        ),
        (
            format!("{MAP_HEADER}chr1 0 1 0 0\n{tail}"),
            "línea 2: tiene 5 columnas y la cabecera 4",
        ),
        (
            format!("{MAP_HEADER}chr1 0 1 0\n{tail}chrX 5 1 0\n"),
            "línea 4: la secuencia «chrX» no está en la referencia",
        ),
        (
            format!("{MAP_HEADER}chr1 100 1 0\nchr1 100 1 0\n{tail}"),
            "línea 3: las posiciones de la secuencia «chr1» deben crecer estrictamente: 100 \
             después de 100 (línea 2)",
        ),
        (
            format!("{MAP_HEADER}chr1 0 1 0\nchr1 500 1 0\n{tail}chr1 400 1 0\n"),
            "línea 5: las posiciones de la secuencia «chr1» deben crecer estrictamente: 400 \
             después de 500 (línea 3)",
        ),
        (
            format!("{MAP_HEADER}chr1 abc 1 0\n{tail}"),
            "línea 2: la posición «abc» no es un número entero no negativo",
        ),
        (
            format!("{MAP_HEADER}chr1 -5 1 0\n{tail}"),
            "línea 2: la posición «-5» no es un número entero no negativo",
        ),
        (
            format!("{MAP_HEADER}chr1 1.5 1 0\n{tail}"),
            "línea 2: la posición «1.5» no es un número entero no negativo",
        ),
        (
            format!("{MAP_HEADER}chr1 0 x 0\n{tail}"),
            "línea 2: la tasa «x» no es un número finito",
        ),
        (
            format!("{MAP_HEADER}chr1 0 nan 0\n{tail}"),
            "línea 2: la tasa «nan» no es un número finito",
        ),
        (
            format!("{MAP_HEADER}chr1 0 inf 0\n{tail}"),
            "línea 2: la tasa «inf» no es un número finito",
        ),
        (
            format!("{MAP_HEADER}chr1 0 -1e-300 0\n{tail}"),
            "línea 2: la tasa -1e-300 cM/Mb es negativa",
        ),
        (
            format!("{MAP_HEADER}chr1 0 1 0\n{tail}chr1 7 6e7 0\n"),
            "línea 4: la tasa 6e7 cM/Mb da 0.6",
        ),
        // Por encima del techo de 10⁻⁴ (desde la 2.0.1; antes, 0,5), por
        // poco.
        (
            format!("{MAP_HEADER}chr1 0 1 0\n{tail}chr1 7 10000.000000000002 0\n"),
            "línea 4: la tasa 10000.000000000002 cM/Mb da 0.00010000000000000002 por base y \
             generación, fuera de [0, 1e-4] (hasta 10000 cM/Mb): con tasas mayores msprime no \
             acaba en un tiempo razonable, y las tasas reales más altas rondan 1e-5 por base",
        ),
        (
            format!("{MAP_HEADER}chr1 0 1 0\nchr1 1000 1 0\n{tail}"),
            "línea 3: la posición 1000 no es menor que la longitud de la secuencia «chr1» (1000)",
        ),
        (
            format!("{MAP_HEADER}chr1 1000 1 0\n{tail}"),
            "línea 2: la posición 1000 no es menor que la longitud de la secuencia «chr1» (1000)",
        ),
        (
            format!("{MAP_HEADER}{tail}chr2 300 1 0\nchr2 500 1 0\nchr1 0 1 0\n"),
            "línea 4: la posición 500 no es menor que la longitud de la secuencia «chr2» (500)",
        ),
        (
            format!("{MAP_HEADER}chr1 0 1 0\n"),
            "[founders] recombination_map mapa.txt: la secuencia «chr2» de la referencia no \
             tiene filas en el mapa",
        ),
    ];
    for (map, expected) in &cases {
        let error = parse(&dir, &map_config(&dir, map)).unwrap_err();
        assert!(
            error.contains(expected) && error.contains("[founders] recombination_map mapa.txt"),
            "{expected}\n{error}\n{map}"
        );
    }
    // Justo por debajo de la longitud, sí.
    let edge = format!("{MAP_HEADER}chr1 999 1 0\nchr2 0 1 0\nchr2 499 0 0\n");
    parse(&dir, &map_config(&dir, &edge)).unwrap();
    // El fichero que no se puede leer o no es texto.
    let config = map_config(&dir, "").replace("mapa.txt", "no-existe.txt");
    rejected(
        &dir,
        &config,
        "[founders] recombination_map: no se puede leer el mapa",
    );
    fs::write(dir.join("binario.txt"), b"Chromosome\xff\n").unwrap();
    let config = map_config(&dir, "").replace("mapa.txt", "binario.txt");
    rejected(
        &dir,
        &config,
        "[founders] recombination_map binario.txt: no es texto UTF-8",
    );
}

/// Con un FASTA, las secuencias y sus longitudes no se conocen al leer la
/// configuración: lo que depende de la referencia se comprueba al cargarla
/// (lo prueba `tests/founders_run.rs`); el resto del mapa, ya aquí.
#[test]
fn with_a_fasta_the_map_is_checked_against_it_later() {
    let dir = with_model("founders_config_map_fasta", MODEL);
    let config = map_config(&dir, &format!("{MAP_HEADER}chrX 5000 1 0\n")).replace(
        "sequences = [{ id = \"chr1\", length = 1000 }, { id = \"chr2\", length = 500 }]",
        "fasta = \"ref.fa\"",
    );
    let scenario = parse(&dir, &config).unwrap();
    assert!(matches!(
        scenario.founders.unwrap().recombination,
        Recombination::Map(_)
    ));
    fs::write(dir.join("mapa.txt"), format!("{MAP_HEADER}chrX x 1 0\n")).unwrap();
    rejected(&dir, &config, "línea 2: la posición «x»");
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
