"""F6.4.a.16: el panel «Detectar microsatélites» de la interfaz.

El panel escribe la sección `[reference.repeat_detection]` (REQ-CONF-142,
REQ-UI-17). Qué hace que estas pruebas puedan fallar:

- **El deslizamiento común no se rellena.** Se ejecuta el cuaderno entero y se
  comprueba que sus controles arrancan vacíos, que con ellos vacíos el TOML sale
  sin modelo ni media y que el lector de Rust lo rechaza nombrando el campo.
  Lleva su pareja válida al lado: con los dos escritos, valida. Un panel que
  pusiera `"stepwise"` o `1.0` de partida, en el control, en la función que lo
  reconstruye o en el escritor, muere aquí.
- **Cada campo llega a la configuración efectiva**, pasando por los controles
  del cuaderno, la función que reconstruye la sección, el escritor y el
  simulador, con valores **distintos de los de omisión** para que perder uno se
  vea. El modelo y el tamaño de paso solo admiten un valor, el mismo que el de
  omisión, y la efectiva publica siempre esa constante: perderlos no se vería
  ahí. Para ellos se comprueba que un valor inadmisible escrito en el panel
  llega al lector y lo rechaza nombrándolo.
- **Sin la detección, el TOML es byte a byte el de antes**: las huellas son
  literales medidas con el editor y el cuaderno del commit `6d1f0cd`, no
  calculadas aquí.

Las pruebas que ejecutan el simulador crean su directorio con
`tempfile.TemporaryDirectory`, que lo borra también si fallan.
"""

from __future__ import annotations

import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ui"))

from config_editor import (  # noqa: E402
    DETECTION_DEFAULT_MAX_UNITS,
    DETECTION_DEFAULT_MIN_COPIES,
    EditorError,
    InitialPopulationRow,
    PopulationSnvsForm,
    REPEAT_SLIPPAGE_DRAFT_ROW,
    default_form,
    parse_general_toml,
    render_general_toml,
    repeat_detection_from_editor_rows,
    repeat_detection_min_copies_editor_rows,
    repeat_loci_from_editor_rows,
)
from process_adapter import SUPPORTED_BINARY_NAME, run_toml, validate_toml  # noqa: E402
from ui_panels import repeat_detection_panel  # noqa: E402

BINARY = ROOT / "target" / "debug" / SUPPORTED_BINARY_NAME
SEED = "00" * 32
REFERENCE_BASES = "G" * 100 + "CA" * 50 + "G" * 100

# Documento de partida sin detección, con referencia suministrada: lo que el
# cuaderno importa antes de que el usuario toque el panel.
BASE_TOML = f"""config_kind = "general"
schema_version = "2"
seed = "{SEED}"
ploidy = 2
normalization_tolerance = 1e-9

[reference]
kind = "supplied"
id = "ref-main"
fasta = "reference.fa"

[[reference.sequences]]
id = "chr1"
class = "chromosome"
length = {len(REFERENCE_BASES)}
"""

# Un documento de la versión que conoce los microsatélites, **sin** la sección:
# la admisión general y el tope de bases de tracto lo hacen subir de versión.
V4_WITHOUT_DETECTION = f"""config_kind = "general"
schema_version = "4"
seed = "{SEED}"
ploidy = 2
normalization_tolerance = 1e-9

[reference]
kind = "supplied"
id = "ref-main"
fasta = "reference.fa"
max_tract_output_bases = 5000

[[reference.sequences]]
id = "chr1"
class = "chromosome"
length = 300

[reference.repeat_admission]
min_purity = 0.85
min_longest_run_units = 4
"""

# Huellas SHA-256 de los TOML que escribían el editor y el cuaderno **del commit
# 6d1f0cd**, el anterior al panel, medidas extrayendo ese commit con
# `git archive`: el formulario por omisión, y `V4_WITHOUT_DETECTION` importado y
# vuelto a escribir. El cuaderno sin fichero importado escribe el formulario
# por omisión, y con `V4_WITHOUT_DETECTION` importado, ese mismo documento.
FROZEN_DEFAULT_FORM_SHA256 = (
    "35453c4990d5f99ed445c380f553ac0ec30fc1e3c5f17ae15292c317fcd23147"
)
FROZEN_V4_WITHOUT_DETECTION_SHA256 = (
    "08e5dedcc164b994ceee43935b5a807b0d760f2a93322ae9be4f4b99eed37525"
)

# Los ocho controles del panel, tal y como el cuaderno los define, y lo que
# valen sin tocar nada con el formulario por omisión.
DETECTION_CONTROLS = (
    "repeat_detection_enabled_control",
    "repeat_detection_min_copies_editor",
    "repeat_detection_max_units_control",
    "repeat_detection_model_control",
    "repeat_detection_mean_events_control",
    "repeat_detection_expansion_bias_control",
    "repeat_detection_step_units_control",
    "repeat_detection_regions_editor",
)
EMPTY_REGION_DRAFT = [{"order": 1, "sequence": "", "start": 1, "end": 1}]

# Un valor distinto del de omisión para cada campo del panel.
AUTHORED_MIN_COPIES = [7, 5, 5, 5, 4, 3]
AUTHORED_CONTROLS = {
    "repeat_detection_enabled_control": True,
    "repeat_detection_max_units_control": "150",
    "repeat_detection_model_control": "stepwise",
    "repeat_detection_mean_events_control": "2.5",
    "repeat_detection_expansion_bias_control": "0.3",
    "repeat_detection_step_units_control": "1",
    "repeat_detection_regions_editor": [
        {"order": 1, "sequence": "chr1", "start": 1, "end": 250}
    ],
}


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _floor_rows(values) -> list[dict]:
    rows = repeat_detection_min_copies_editor_rows(None)
    for row, value in zip(rows, values, strict=True):
        row["min_copies"] = value
    return rows


# Los nueve controles de la celda del editor de loci, con lo que valen sin
# tocar nada con el formulario por omisión (los borradores de cada tabla).
REPEAT_CONTROL_DEFAULTS = {
    "inserted_reference_id_control": "",
    "repeat_allele_source_control": "Declarar los alelos",
    "repeat_alleles_editor": [
        {"order": 1, "locus_id": "", "units": "", "sequence": "", "frequency": "1.0"}
    ],
    "repeat_interruptions_editor": [
        {"order": 1, "locus_id": "", "allele_order": 1, "offset": 0, "bases": ""}
    ],
    "repeat_loci_editor": [],
    "repeat_max_tract_output_control": "",
    "repeat_min_longest_run_control": "",
    "repeat_min_purity_control": "",
    "repeat_slippage_editor": [{"order": 1, **REPEAT_SLIPPAGE_DRAFT_ROW}],
}


def _run_notebook(
    upload: str | None = None, controls: dict | None = None, repeats: dict | None = None
) -> dict:
    """Ejecuta `ui/gps_app.py` entero y devuelve sus definiciones.

    Sustituye solo la carga del fichero y, si se dan, los ocho controles del
    panel o los nueve del editor de loci, que es lo que el usuario escribiría.
    Lo demás —las funciones que reconstruyen la sección y los loci, el
    formulario y el escritor— es el camino real.
    """
    import gps_app

    defs: dict = {
        "config_upload": SimpleNamespace(
            value=(
                []
                if upload is None
                else [SimpleNamespace(name="config.toml", contents=upload.encode("utf-8"))]
            )
        ),
        "load_default_config_button": SimpleNamespace(value=False),
    }
    if controls is not None:
        values = {
            "repeat_detection_enabled_control": False,
            "repeat_detection_min_copies_editor": repeat_detection_min_copies_editor_rows(None),
            "repeat_detection_max_units_control": "",
            "repeat_detection_model_control": "",
            "repeat_detection_mean_events_control": "",
            "repeat_detection_expansion_bias_control": "",
            "repeat_detection_step_units_control": "",
            "repeat_detection_regions_editor": EMPTY_REGION_DRAFT,
            **controls,
        }
        defs.update({name: SimpleNamespace(value=value) for name, value in values.items()})
    if repeats is not None:
        defs.update(
            {
                name: SimpleNamespace(value=value)
                for name, value in {**REPEAT_CONTROL_DEFAULTS, **repeats}.items()
            }
        )
    _, notebook = gps_app.app.run(defs=defs)
    return notebook


def _validate(toml: str, base: Path):
    (base / "reference.fa").write_text(f">chr1\n{REFERENCE_BASES}\n", encoding="utf-8")
    return validate_toml(BINARY, toml, base)


def _diagnostic_fields(result) -> list[str]:
    diagnostics = (result.diagnostics or {}).get("diagnostics", [])
    return [
        str(item.get("context", {}).get("fields", item.get("context", {}).get("field", "")))
        for item in diagnostics
    ]


def _effective(toml: str, base: Path, files: dict[str, str] | None = None) -> dict:
    for name, text in (files or {}).items():
        (base / name).write_text(text, encoding="utf-8")
    validation, session = _validate(toml, base)
    if not validation.succeeded:
        raise AssertionError(validation.stdout or validation.stderr)
    execution = run_toml(session, toml, BINARY, base, base / "result")
    if not execution.succeeded:
        raise AssertionError(execution.stdout or execution.stderr)
    return json.loads((base / "result" / "effective-config.json").read_text(encoding="utf-8"))


class RecordingMo:
    """Doble de la biblioteca de la interfaz que devuelve los hijos que recibe."""

    @staticmethod
    def md(value: str):
        return ("markdown", value)

    @staticmethod
    def callout(value: str, kind: str = "info"):
        return ("callout", kind, value)

    @staticmethod
    def vstack(children):
        return list(children)


class RepeatDetectionPanelTests(unittest.TestCase):
    # -------------------------------------------------------------------
    # Sin la detección, nada cambia
    # -------------------------------------------------------------------

    def test_without_detection_the_editor_writes_the_previous_bytes(self) -> None:
        self.assertEqual(
            _sha256(render_general_toml(default_form())), FROZEN_DEFAULT_FORM_SHA256
        )
        self.assertEqual(
            _sha256(render_general_toml(parse_general_toml(V4_WITHOUT_DETECTION))),
            FROZEN_V4_WITHOUT_DETECTION_SHA256,
        )

    def test_without_detection_the_notebook_writes_the_previous_bytes(self) -> None:
        """Con el interruptor apagado, el cuaderno escribe lo de antes.

        Incluido el caso en que el usuario **sí** escribió el deslizamiento y
        cambió un suelo y luego dejó la detección apagada: sin el interruptor no
        hay sección, y nada de lo escrito debajo puede colarse en el documento.
        """
        self.assertEqual(
            _sha256(_run_notebook()["preview_toml"]), FROZEN_DEFAULT_FORM_SHA256
        )
        imported = _run_notebook(V4_WITHOUT_DETECTION)
        self.assertIsNone(imported["preview_error"])
        self.assertEqual(
            _sha256(imported["preview_toml"]), FROZEN_V4_WITHOUT_DETECTION_SHA256
        )
        typed_but_off = _run_notebook(
            controls={
                **AUTHORED_CONTROLS,
                "repeat_detection_enabled_control": False,
                "repeat_detection_min_copies_editor": _floor_rows(AUTHORED_MIN_COPIES),
            }
        )
        self.assertIsNone(typed_but_off["preview_error"])
        self.assertEqual(
            _sha256(typed_but_off["preview_toml"]), FROZEN_DEFAULT_FORM_SHA256
        )

    # -------------------------------------------------------------------
    # El deslizamiento común no tiene valor por omisión
    # -------------------------------------------------------------------

    def test_the_panel_starts_with_the_default_floors_and_an_empty_common_slippage(
        self,
    ) -> None:
        """Lo que el cuaderno enseña sin tocar nada.

        Los suelos, rellenos con los de omisión **escritos aquí como literal**,
        no copiados de la constante del editor: si la constante cambiara, la
        tabla dejaría de enseñar lo que Rust usa y esto lo cazaría. El
        deslizamiento común, el tope y las regiones, vacíos.

        Es **la única** prueba que caza un control del deslizamiento que
        arranque relleno en el cuaderno: las demás que ejecutan el cuaderno
        sustituyen los controles por los valores que escribiría el usuario.
        Mitad de la prueba que debe fallar contra un deslizamiento rellenado; la
        otra mitad es `test_an_unwritten_common_slippage_reaches_the_reader_unfilled`.
        """
        notebook = _run_notebook()
        self.assertIs(notebook["repeat_detection_enabled_control"].value, False)
        self.assertEqual(
            [
                (row["motif_length_bases"], row["min_copies"])
                for row in notebook["repeat_detection_min_copies_editor"].value
            ],
            [(1, 8), (2, 6), (3, 6), (4, 6), (5, 5), (6, 4)],
        )
        for name in (
            "repeat_detection_model_control",
            "repeat_detection_mean_events_control",
            "repeat_detection_expansion_bias_control",
            "repeat_detection_step_units_control",
            "repeat_detection_max_units_control",
        ):
            with self.subTest(control=name):
                self.assertEqual(notebook[name].value, "")
        self.assertEqual(
            [row["sequence"] for row in notebook["repeat_detection_regions_editor"].value],
            [""],
        )

    @unittest.skipUnless(BINARY.exists(), "compile the Rust binary before this integration test")
    def test_an_unwritten_common_slippage_reaches_the_reader_unfilled(self) -> None:
        """Un deslizamiento sin escribir llega sin rellenar al lector.

        **Lo que caza y lo que no.** Sustituye los ocho controles del panel, así
        que caza un relleno en la función que reconstruye la sección o en el
        escritor, pero **no puede** cazar un control que arranque relleno en el
        cuaderno: eso lo caza solo
        `test_the_panel_starts_with_the_default_floors_and_an_empty_common_slippage`.
        Las dos juntas son la prueba que debe fallar contra un deslizamiento
        rellenado por el panel.

        Se activa la detección en el cuaderno sin escribir el deslizamiento: el
        TOML sale con la sección y sin modelo ni media, y el lector lo rechaza
        nombrando el deslizamiento. Con solo el modelo, lo rechaza nombrando la
        media. Con los dos, valida: es el control positivo que impide que un
        lector que lo rechazara todo hiciera pasar la prueba.
        """
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            empty = _run_notebook(
                controls={"repeat_detection_enabled_control": True}
            )
            self.assertIsNone(empty["preview_error"])
            toml = empty["preview_toml"]
            self.assertIn("[reference.repeat_detection]", toml)
            self.assertNotIn("model", toml)
            self.assertNotIn("mean_events", toml)
            validation, _ = _validate(toml, base)
            self.assertFalse(validation.succeeded)
            self.assertIn("reference.repeat_detection.slippage", _diagnostic_fields(validation))

            model_only = _run_notebook(
                controls={
                    "repeat_detection_enabled_control": True,
                    "repeat_detection_model_control": "stepwise",
                }
            )["preview_toml"]
            self.assertIn('model = "stepwise"', model_only)
            self.assertNotIn("mean_events", model_only)
            validation, _ = _validate(model_only, base)
            self.assertFalse(validation.succeeded)
            self.assertIn(
                "reference.repeat_detection.slippage.mean_events",
                _diagnostic_fields(validation),
            )

            written = _run_notebook(
                controls={
                    "repeat_detection_enabled_control": True,
                    "repeat_detection_model_control": "stepwise",
                    "repeat_detection_mean_events_control": "1.0",
                }
            )["preview_toml"]
            validation, _ = _validate(written, base)
            self.assertTrue(validation.succeeded, validation.stdout or validation.stderr)

    def test_the_reconstruction_fills_nothing_in(self) -> None:
        """La función que el cuaderno llama no inventa ningún campo.

        Sin el cuaderno de por medio, para que un relleno en esta función no
        quede tapado por los controles.
        """
        section = repeat_detection_from_editor_rows(
            True, repeat_detection_min_copies_editor_rows(None), "", "", "", "", "", []
        )
        self.assertIsNotNone(section)
        self.assertIsNone(section.slippage_model)
        self.assertIsNone(section.slippage_mean_events)
        self.assertIsNone(section.slippage_expansion_bias)
        self.assertIsNone(section.slippage_step_units)
        self.assertIsNone(section.max_units)
        self.assertIsNone(section.regions)
        form = default_form()
        form.reference.repeat_detection = section
        rendered = render_general_toml(form)
        self.assertIn("[reference.repeat_detection]", rendered)
        for key in ("slippage", "model", "mean_events", "expansion_bias", "step_units"):
            with self.subTest(key=key):
                self.assertNotIn(key, rendered)
        # Y lo que no se escribe tampoco se acepta al importar: el lector de la
        # interfaz rechaza el documento igual que el de Rust.
        with self.assertRaises(EditorError) as raised:
            parse_general_toml(rendered)
        self.assertEqual(raised.exception.path, "reference.repeat_detection.slippage")

    # -------------------------------------------------------------------
    # Cada campo llega a la configuración efectiva
    # -------------------------------------------------------------------

    @unittest.skipUnless(BINARY.exists(), "compile the Rust binary before this integration test")
    def test_every_field_reaches_the_effective_configuration(self) -> None:
        notebook = _run_notebook(
            BASE_TOML,
            controls={
                **AUTHORED_CONTROLS,
                "repeat_detection_min_copies_editor": _floor_rows(AUTHORED_MIN_COPIES),
            },
        )
        self.assertIsNone(notebook["preview_error"])
        toml = notebook["preview_toml"]
        self.assertIn('model = "stepwise"', toml)
        self.assertIn("step_units = 1", toml)
        with tempfile.TemporaryDirectory() as directory:
            effective = _effective(toml, Path(directory))
        detection = effective["repeat_detection"]
        self.assertEqual(detection["min_copies"], AUTHORED_MIN_COPIES)
        self.assertEqual(detection["max_units"], 150)
        self.assertEqual(detection["slippage"]["mean_events"], 2.5)
        self.assertEqual(detection["slippage"]["expansion_bias"], 0.3)
        self.assertEqual(
            detection["regions"], [{"sequence_id": "chr1", "start": 1, "end": 250}]
        )

    @unittest.skipUnless(BINARY.exists(), "compile the Rust binary before this integration test")
    def test_the_model_and_the_step_reach_the_reader(self) -> None:
        """El modelo y el paso solo admiten un valor, y la efectiva lo publica fijo.

        Por eso su paridad no se ve en la efectiva: se ve en que un valor
        inadmisible escrito en el panel llega al lector y lo rechaza nombrando
        **ese** campo. Si el panel perdiera el campo, el documento validaría.
        """
        cases = (
            ("repeat_detection_model_control", "geometric", "slippage.model"),
            ("repeat_detection_step_units_control", "2", "slippage.step_units"),
        )
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            for control, value, field in cases:
                with self.subTest(control=control):
                    toml = _run_notebook(
                        BASE_TOML, controls={**AUTHORED_CONTROLS, control: value}
                    )["preview_toml"]
                    validation, _ = _validate(toml, base)
                    self.assertFalse(validation.succeeded)
                    self.assertIn(
                        f"reference.repeat_detection.{field}", _diagnostic_fields(validation)
                    )
            validation, _ = _validate(
                _run_notebook(BASE_TOML, controls=AUTHORED_CONTROLS)["preview_toml"], base
            )
            self.assertTrue(validation.succeeded, validation.stdout or validation.stderr)

    @unittest.skipUnless(BINARY.exists(), "compile the Rust binary before this integration test")
    def test_untouched_floors_are_not_written_and_resolve_to_the_rust_defaults(self) -> None:
        """Los suelos que enseña el panel son los que Rust usa.

        Sin tocarlos no se escriben, y la efectiva publica los de omisión de
        Rust, que tienen que ser los de la tabla y los de la constante del
        editor: si las dos copias se separaran, el panel enseñaría unos suelos y
        el simulador usaría otros. Lo mismo con el tope de unidades. Cambiar un
        solo suelo escribe los seis.
        """
        untouched = repeat_detection_from_editor_rows(
            True, repeat_detection_min_copies_editor_rows(None), "", "stepwise", "1.0", "", "", []
        )
        self.assertIsNone(untouched.min_copies)
        form = parse_general_toml(BASE_TOML)
        form.reference.repeat_detection = untouched
        toml = render_general_toml(form)
        self.assertNotIn("min_copies", toml)
        self.assertNotIn("max_units", toml)
        with tempfile.TemporaryDirectory() as directory:
            effective = _effective(toml, Path(directory))
        self.assertEqual(
            effective["repeat_detection"]["min_copies"], list(DETECTION_DEFAULT_MIN_COPIES)
        )
        self.assertEqual(effective["repeat_detection"]["max_units"], DETECTION_DEFAULT_MAX_UNITS)

        one_changed = repeat_detection_from_editor_rows(
            True, _floor_rows([8, 6, 6, 6, 5, 3]), "", "stepwise", "1.0", "", "", []
        )
        self.assertEqual(one_changed.min_copies, [8, 6, 6, 6, 5, 3])
        form.reference.repeat_detection = one_changed
        self.assertIn("min_copies = [8, 6, 6, 6, 5, 3]", render_general_toml(form))

    def test_an_imported_section_survives_the_notebook(self) -> None:
        """Un fichero con la sección entera vuelve a salir igual del cuaderno.

        Cada campo pasa por su control al importarse y del control al documento
        al escribirse. Un control que arrancara vacío en vez de con lo
        importado, o que no se pasara a la reconstrucción, perdería su campo.
        """
        authored = parse_general_toml(BASE_TOML)
        authored.reference.repeat_detection = repeat_detection_from_editor_rows(
            True,
            _floor_rows(AUTHORED_MIN_COPIES),
            AUTHORED_CONTROLS["repeat_detection_max_units_control"],
            AUTHORED_CONTROLS["repeat_detection_model_control"],
            AUTHORED_CONTROLS["repeat_detection_mean_events_control"],
            AUTHORED_CONTROLS["repeat_detection_expansion_bias_control"],
            AUTHORED_CONTROLS["repeat_detection_step_units_control"],
            AUTHORED_CONTROLS["repeat_detection_regions_editor"],
        )
        text = render_general_toml(authored)
        notebook = _run_notebook(text)
        self.assertIsNone(notebook["preview_error"])
        self.assertIs(notebook["repeat_detection_enabled_control"].value, True)
        self.assertEqual(
            parse_general_toml(notebook["preview_toml"]).reference.repeat_detection,
            authored.reference.repeat_detection,
        )
        self.assertEqual(notebook["preview_toml"], text)

    # -------------------------------------------------------------------
    # Los loci declarados y la sección
    # -------------------------------------------------------------------

    def test_loci_are_written_and_imported_only_with_the_section(self) -> None:
        """REQ-UI-17: el editor de loci solo escribe loci con la sección presente.

        Y el lector de la interfaz rechaza al importar un documento con loci y
        sin sección, como el de Rust. Pareja válida al lado: con la sección, se
        escribe y se lee.
        """
        loci = repeat_loci_from_editor_rows(
            [_locus_row()],
            [{"order": 1, "locus_id": "STR-1", "units": "50", "sequence": "", "frequency": "1.0"}],
            [],
        )
        form = parse_general_toml(BASE_TOML)
        form.reference.repeat_loci = loci
        with self.assertRaises(EditorError) as raised:
            render_general_toml(form)
        self.assertEqual(raised.exception.path, "reference.repeat_detection")
        form.reference.repeat_detection = _confined_detection()
        rendered = render_general_toml(form)
        self.assertEqual(parse_general_toml(rendered), form)
        start, end = rendered.index("[reference.repeat_detection"), rendered.index(
            "[[reference.repeat_loci]]"
        )
        without_section = rendered[:start] + rendered[end:]
        with self.assertRaises(EditorError) as raised:
            parse_general_toml(without_section)
        self.assertEqual(raised.exception.path, "reference.repeat_detection")

    @unittest.skipUnless(BINARY.exists(), "compile the Rust binary before this integration test")
    def test_a_declared_locus_without_alleles_inherits_the_common_slippage(self) -> None:
        """Con la sección, un locus sin alelos ni generador hereda el común.

        Es la forma de ajustar un locus detectado (REQ-REF-40, REQ-CONF-139): se
        declara para cambiar su tope, y sus alelos los genera el deslizamiento
        común. Sin la sección, la misma fila se rechaza en la interfaz. La
        media y el sesgo comunes son distintos de los de omisión, de modo que la
        efectiva solo puede publicarlos si llegaron del panel.
        """
        with self.assertRaises(EditorError):
            repeat_loci_from_editor_rows([_locus_row()], [], [])
        loci = repeat_loci_from_editor_rows([_locus_row()], [], [], detection=True)
        self.assertEqual(loci[0].alleles, [])
        self.assertIsNone(loci[0].slippage)
        form = parse_general_toml(BASE_TOML)
        form.reference.repeat_loci = loci
        form.reference.repeat_detection = _confined_detection(mean_events="2.0", bias="0.4")
        form.population_snvs = PopulationSnvsForm(
            mode="supplied", input_path="population-snvs.tsv", metadata_path=None, generate=None
        )
        form.initial_populations = [
            InitialPopulationRow(
                population_id="P1",
                individual_count=2,
                ploidy=2,
                genotype_model="hwe",
                inbreeding_coefficient=None,
                individual_ids=["I1", "I2"],
                founder_keys=None,
            )
        ]
        toml = render_general_toml(form)
        locus_text = toml.split("[[reference.repeat_loci]]")[1]
        self.assertNotIn("alleles", locus_text)
        self.assertNotIn("slippage", locus_text)
        self.assertEqual(parse_general_toml(toml), form)
        with tempfile.TemporaryDirectory() as directory:
            effective = _effective(
                toml,
                Path(directory),
                {
                    "population-snvs.tsv": "contig\tposition\tref\talt\tpopulation_id\talt_af\n"
                    "chr1\t20\tG\tT\tP1\t0.5\n"
                },
            )
        published = effective["repeat_loci"][0]
        self.assertEqual(published["id"], "STR-1")
        self.assertEqual(published["max_units"], 120)
        self.assertEqual(published["slippage"]["mean_events"], 2.0)
        self.assertEqual(published["slippage"]["expansion_bias"], 0.4)
        self.assertEqual(published["slippage"]["lineages"], 4)
        self.assertTrue(published["alleles"])
        for allele in published["alleles"]:
            self.assertEqual(allele["origin"], "generated")

    def test_nameless_written_rows_stop_a_locus_from_inheriting(self) -> None:
        """**Con la detección activa, olvidar el nombre del locus no pierde lo escrito.**

        Una fila sin nombre de locus es el borrador de la tabla y se ignora.
        Antes de la herencia, un locus cuyas filas de alelos no lo nombraban se
        rechazaba por no tener alelos; con la herencia pasaba a heredar el
        deslizamiento común y los alelos escritos se perdían sin aviso. Se
        recorre el cuaderno entero: con las filas sin nombre, error de vista
        previa; con el nombre escrito (la pareja válida), el TOML lleva los
        alelos y la interrupción.
        """
        locus = [{**_locus_row(), "max_units": ""}]
        nameless_alleles = [
            {"order": 1, "locus_id": "", "units": "45", "sequence": "", "frequency": "0.7"},
            {"order": 2, "locus_id": "", "units": "40", "sequence": "", "frequency": "0.3"},
        ]
        interruption = [
            {"order": 1, "locus_id": "STR-1", "allele_order": 2, "offset": 4, "bases": "TT"}
        ]
        detection = {
            **AUTHORED_CONTROLS,
            "repeat_detection_regions_editor": [
                {"order": 1, "sequence": "chr1", "start": 95, "end": 206}
            ],
        }
        repeats = {
            "repeat_loci_editor": locus,
            "repeat_alleles_editor": nameless_alleles,
            "repeat_interruptions_editor": interruption,
        }
        forgotten = _run_notebook(BASE_TOML, controls=detection, repeats=repeats)
        self.assertIsNotNone(forgotten["preview_error"])
        self.assertIn("sin nombre de locus", forgotten["preview_error"])
        named = _run_notebook(
            BASE_TOML,
            controls=detection,
            repeats={
                **repeats,
                "repeat_alleles_editor": [
                    {**row, "locus_id": "STR-1"} for row in nameless_alleles
                ],
            },
        )
        self.assertIsNone(named["preview_error"])
        self.assertIn("units = 45", named["preview_toml"])
        self.assertIn('bases = "TT"', named["preview_toml"])

    def test_inheritance_needs_no_written_row_without_a_locus(self) -> None:
        """La misma regla, llamando a la función, para cada tabla.

        Un alelo, una interrupción o un generador escritos sin nombre de locus
        impiden heredar; los borradores sin tocar, que el cuaderno pone en cada
        tabla (`REPEAT_CONTROL_DEFAULTS`), no: con ellos el locus hereda. Y una
        interrupción escrita para un locus que no declara alelos —porque los
        genera o porque hereda— se denuncia, porque no tendría ningún efecto.

        La copia del borrador del generador que usa la comprobación tiene que
        ser la fila con la que el cuaderno arranca la tabla; si se separaran,
        el borrador sin tocar contaría como fila escrita.
        """
        self.assertEqual(
            _run_notebook()["repeat_slippage_editor"].value,
            [{"order": 1, **REPEAT_SLIPPAGE_DRAFT_ROW}],
        )
        drafts = (
            REPEAT_CONTROL_DEFAULTS["repeat_alleles_editor"],
            REPEAT_CONTROL_DEFAULTS["repeat_interruptions_editor"],
            REPEAT_CONTROL_DEFAULTS["repeat_slippage_editor"],
        )
        inherited = repeat_loci_from_editor_rows([_locus_row()], *drafts, detection=True)
        self.assertEqual(inherited[0].alleles, [])
        self.assertIsNone(inherited[0].slippage)
        written = (
            [{"order": 1, "locus_id": "", "units": "45", "sequence": "", "frequency": "1.0"}],
            [{"order": 1, "locus_id": "", "allele_order": 1, "offset": 4, "bases": "TT"}],
            [{**drafts[2][0], "mean_events": "3.0"}],
            # Un alelo escrito solo por su secuencia también cuenta.
            [{"order": 1, "locus_id": "", "units": "", "sequence": "CACACA", "frequency": "1.0"}],
        )
        tables = (0, 1, 2, 0)
        for case, table in enumerate(tables):
            rows = list(drafts)
            rows[table] = written[case]
            with self.subTest(case=case), self.assertRaises(EditorError) as raised:
                repeat_loci_from_editor_rows([_locus_row()], *rows, detection=True)
            self.assertIn("sin nombre de locus", str(raised.exception))
        stray = [{"order": 1, "locus_id": "STR-1", "allele_order": 1, "offset": 4, "bases": "TT"}]
        own_generator = [{**drafts[2][0], "locus_id": "STR-1"}]
        for detection, generator in ((True, drafts[2]), (False, own_generator)):
            with self.subTest(detection=detection), self.assertRaises(EditorError) as raised:
                repeat_loci_from_editor_rows(
                    [_locus_row()], drafts[0], stray, generator, detection=detection
                )
            self.assertIn("interrupciones", str(raised.exception))

    def test_an_imported_inheriting_locus_survives_the_notebook(self) -> None:
        """Un documento válido con un locus que hereda se importa y se reexporta.

        Ejercita el cableado del cuaderno: la celda que reconstruye los loci
        tiene que decirle a la función que la detección está activa. Sin eso,
        el locus sin alelos se rechaza y el documento no puede reexportarse.
        """
        form = parse_general_toml(BASE_TOML)
        form.reference.repeat_loci = repeat_loci_from_editor_rows(
            [_locus_row()], [], [], detection=True
        )
        form.reference.repeat_detection = _confined_detection()
        text = render_general_toml(form)
        notebook = _run_notebook(text)
        self.assertIsNone(notebook["import_error"])
        self.assertIsNone(notebook["preview_error"])
        self.assertEqual(notebook["preview_toml"], text)

    def test_the_interface_reader_names_a_missing_model_or_mean(self) -> None:
        """Una sección importada sin modelo o sin media se rechaza nombrándolo.

        Sin esta comprobación el lector de la interfaz llegaba a leer la clave
        ausente y reventaba con un error de `tomlkit` que la celda de
        importación del cuaderno no captura. Pareja válida: con los dos, se lee.
        """
        form = parse_general_toml(BASE_TOML)
        form.reference.repeat_detection = _confined_detection()
        text = render_general_toml(form)
        parse_general_toml(text)
        for missing in ("model", "mean_events"):
            line = 'model = "stepwise"\n' if missing == "model" else "mean_events = 1.0\n"
            self.assertIn(line, text)
            broken = text.replace(line, "", 1)
            with self.subTest(missing=missing):
                with self.assertRaises(EditorError) as raised:
                    parse_general_toml(broken)
                self.assertEqual(
                    raised.exception.path, f"reference.repeat_detection.slippage.{missing}"
                )
                notebook = _run_notebook(broken)
                self.assertIn(f"slippage.{missing}", notebook["import_error"] or "")

    # -------------------------------------------------------------------
    # El panel y la regla de cierre
    # -------------------------------------------------------------------

    def test_the_panel_shows_the_settings_only_with_detection_enabled(self) -> None:
        """Sin el interruptor no se enseña nada que no llegaría al documento."""
        controls = [SimpleNamespace(name=name, value=None) for name in DETECTION_CONTROLS]
        controls[0].value = False
        hidden = repeat_detection_panel(RecordingMo(), *controls)
        controls[0].value = True
        shown = repeat_detection_panel(RecordingMo(), *controls)
        self.assertEqual([child for child in hidden if child in controls], controls[:1])
        self.assertEqual(
            sorted(child.name for child in shown if child in controls),
            sorted(DETECTION_CONTROLS),
        )

    def test_every_option_of_the_section_has_a_control(self) -> None:
        """**Regla de cierre para la sección**: cada clave del esquema tiene control.

        Las claves salen del esquema del documento general, no de una lista
        escrita a mano, y la tabla de correspondencia tiene que cubrirlas
        **exactamente**: una clave nueva sin control rompe la prueba. Como la
        prueba hermana del editor de loci, comprueba que el control exista y
        esté definido en el cuaderno, no que atienda a esa clave: eso lo hacen
        las pruebas de ida y vuelta de arriba.
        """
        schema = json.loads(
            (ROOT / "schemas" / "config-general-v4.schema.json").read_text(encoding="utf-8")
        )
        section = schema["$defs"]["repeat_detection"]["properties"]
        options = {f"repeat_detection.{key}" for key in section}
        options |= {
            f"repeat_detection.slippage.{key}"
            for key in schema["$defs"]["repeat_slippage"]["properties"]
        }
        options |= {
            f"repeat_detection.regions.{key}" for key in section["regions"]["items"]["properties"]
        }
        controls = {
            "repeat_detection.min_copies": "repeat_detection_min_copies_editor",
            "repeat_detection.max_units": "repeat_detection_max_units_control",
            "repeat_detection.slippage": "repeat_detection_enabled_control",
            "repeat_detection.regions": "repeat_detection_regions_editor",
            "repeat_detection.slippage.model": "repeat_detection_model_control",
            "repeat_detection.slippage.mean_events": "repeat_detection_mean_events_control",
            "repeat_detection.slippage.expansion_bias": "repeat_detection_expansion_bias_control",
            "repeat_detection.slippage.step_units": "repeat_detection_step_units_control",
            "repeat_detection.regions.sequence": "repeat_detection_regions_editor",
            "repeat_detection.regions.start": "repeat_detection_regions_editor",
            "repeat_detection.regions.end": "repeat_detection_regions_editor",
        }
        # Control positivo: el barrido encontró lo que se sabe que está.
        self.assertIn("repeat_detection.slippage.mean_events", options)
        self.assertIn("repeat_detection.regions.start", options)
        self.assertEqual(set(controls), options)
        notebook = (ROOT / "ui" / "gps_app.py").read_text(encoding="utf-8")
        for option, control in sorted(controls.items()):
            with self.subTest(option=option):
                self.assertIn(f"{control} = ", notebook)


def _locus_row() -> dict:
    return {
        "order": 1,
        "id": "STR-1",
        "sequence": "chr1",
        "start": 101,
        "end": 200,
        "insert_after": "",
        "motifs": "CA",
        "reference_units": "",
        "max_units": "120",
        "min_purity": "",
        "min_longest_run_units": "",
    }


def _confined_detection(mean_events: str = "1.0", bias: str = ""):
    """La sección limitada al tracto `(CA)50` con seis bases de margen.

    Así el catálogo es solo el locus declarado: los flancos de `G` no caben en
    la región y no se detectan, de modo que la fila de la matriz en chr1:20 no
    retira ningún tramo.
    """
    return repeat_detection_from_editor_rows(
        True,
        repeat_detection_min_copies_editor_rows(None),
        "",
        "stepwise",
        mean_events,
        bias,
        "",
        [{"order": 1, "sequence": "chr1", "start": 95, "end": 206}],
    )


if __name__ == "__main__":
    unittest.main()
