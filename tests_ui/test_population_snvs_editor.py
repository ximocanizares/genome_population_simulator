import sys
import unittest
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ui"))

import tempfile

from config_editor import (
    EditorError,
    parse_general_toml,
    population_snvs_indels_from_controls,
    population_snvs_population_from_editor_row,
    render_general_toml,
    supplied_matrix_preview,
)

INDELS_TOML = '''config_kind = "general"
schema_version = "2"
[population_snvs]
mode = "generate"
[population_snvs.generate]
count_mode = "poisson"
mean_loci = 20.0
spatial_mode = "uniform"
substitution_profile = "uniform_snv12_v1"
[[population_snvs.generate.populations]]
population_id = "P1"
frequency_model = "uniform"
min_alt_af = 0.1
max_alt_af = 0.9
[population_snvs.generate.indels]
mean_loci = 4.0
insertion_fraction = 0.25
max_length = 12
[reference]
kind = "simulated"
id = "ref"
[reference.composition]
A = 0.25
C = 0.25
G = 0.25
T = 0.25
[[reference.sequences]]
id = "chr1"
class = "chromosome"
length = 100
'''


class PopulationSnvsEditorTest(unittest.TestCase):
    def test_simulated_reference_round_trips_optional_n_fraction(self):
        source = '''config_kind = "general"
schema_version = "2"
[reference]
kind = "simulated"
id = "ref"
[reference.composition]
A = 0.25
C = 0.25
G = 0.25
T = 0.25
N = 0.05
[[reference.sequences]]
id = "chr1"
class = "chromosome"
length = 5
'''
        form = parse_general_toml(source)
        self.assertEqual(form.reference.composition["N"], "0.05")
        self.assertEqual(parse_general_toml(render_general_toml(form)), form)

    def test_draft_schema_rejects_generate_with_supplied_or_reuse(self):
        # `jsonschema` es dependencia de desarrollo declarada: si falta, la
        # prueba **falla** en vez de saltarse y dejar el contrato sin vigilar.
        from jsonschema import Draft202012Validator

        schema = json.loads((Path(__file__).resolve().parents[1] / "schemas/config-general-v2.schema.json").read_text())
        validator = Draft202012Validator(schema)
        generation = {
            "count_mode": "exact",
            "locus_count": 1,
            "spatial_mode": "uniform",
            "substitution_profile": "uniform_snv12_v1",
            "populations": [{
                "population_id": "P1",
                "frequency_model": "uniform",
                "min_alt_af": 0.1,
                "max_alt_af": 0.9,
            }],
        }
        reference = {
            "kind": "simulated",
            "id": "ref",
            "composition": {base: 0.25 for base in "ACGT"},
            "sequences": [{"id": "chr1", "class": "chromosome", "length": 5}],
        }
        for mode, path in (("supplied", "input_path"), ("reuse", "metadata_path")):
            document = {
                "config_kind": "general",
                "schema_version": "2",
                "reference": reference,
                "population_snvs": {"mode": mode, path: "matrix", "generate": generation},
            }
            self.assertTrue(list(validator.iter_errors(document)))
            # Control positivo: los mismos documentos sin la tabla `generate`
            # son válidos, así que el rechazo de arriba es por `generate`.
            without_generate = {
                **document,
                "population_snvs": {"mode": mode, path: "matrix"},
            }
            self.assertEqual(list(validator.iter_errors(without_generate)), [])

        inverted_af = {
            "config_kind": "general",
            "schema_version": "2",
            "reference": reference,
            "population_snvs": {
                "mode": "generate",
                "generate": {**generation, "populations": [{**generation["populations"][0], "min_alt_af": 0.9, "max_alt_af": 0.1}]},
            },
        }
        self.assertFalse(list(validator.iter_errors(inverted_af)))

        inverted_region = {
            "config_kind": "general",
            "schema_version": "2",
            "reference": reference,
            "population_snvs": {
                "mode": "generate",
                "generate": {
                    **generation,
                    "spatial_mode": "weighted_regions",
                    "outside_weight": 1.0,
                    "regions": [{"contig": "chr1", "start": 4, "end": 3, "weight": 1.0}],
                },
            },
        }
        self.assertFalse(list(validator.iter_errors(inverted_region)))

        uniform_with_mode = {
            "config_kind": "general",
            "schema_version": "2",
            "reference": reference,
            "population_snvs": {
                "mode": "generate",
                "generate": {
                    **generation,
                    "populations": [{**generation["populations"][0], "frequency_mode": "exact"}],
                },
            },
        }
        self.assertTrue(list(validator.iter_errors(uniform_with_mode)))

    def test_population_editor_omits_uniform_mode_and_keeps_spectrum_modes(self):
        uniform = population_snvs_population_from_editor_row(
            {
                "population_id": "P1",
                "frequency_model": "uniform",
                "frequency_mode": "exact",
                "min_alt_af": 0.1,
                "max_alt_af": 0.9,
            },
            {},
        )
        self.assertNotIn("frequency_mode", uniform)
        self.assertEqual(
            population_snvs_population_from_editor_row(
                {"population_id": "P2", "frequency_model": "spectrum", "frequency_mode": "exact"},
                {"P2": [{"kind": "fixed", "fixed_alt_af": 0.5, "weight": 1.0}]},
            )["frequency_mode"],
            "exact",
        )
        self.assertEqual(
            population_snvs_population_from_editor_row(
                {"population_id": "P3", "frequency_model": "human_1000g_global_sfs_approx_v1"},
                {},
            )["frequency_mode"],
            "stochastic",
        )
        source = '''config_kind = "general"
schema_version = "2"
[population_snvs]
mode = "generate"
[population_snvs.generate]
count_mode = "exact"
locus_count = 1
spatial_mode = "uniform"
substitution_profile = "uniform_snv12_v1"
[[population_snvs.generate.populations]]
population_id = "P1"
frequency_model = "uniform"
min_alt_af = 0.1
max_alt_af = 0.9
[reference]
kind = "simulated"
id = "ref"
[reference.composition]
A = 0.25
C = 0.25
G = 0.25
T = 0.25
[[reference.sequences]]
id = "chr1"
class = "chromosome"
length = 1
'''
        rendered = render_general_toml(parse_general_toml(source))
        self.assertNotIn("frequency_mode =", rendered)
        self.assertEqual(parse_general_toml(rendered), parse_general_toml(source))
    def test_generate_round_trip_preserves_poisson_regions_and_populations(self):
        source = '''config_kind = "general"
schema_version = "2"
[population_snvs]
mode = "generate"
[population_snvs.generate]
count_mode = "poisson"
mean_density_per_base = 0.2
spatial_mode = "weighted_regions"
substitution_profile = "uniform_snv12_v1"
outside_weight = 0.5
[[population_snvs.generate.regions]]
contig = "chr1"
start = 1
end = 2
weight = 3.0
[[population_snvs.generate.populations]]
population_id = "P1"
frequency_model = "uniform"
min_alt_af = 0.1
max_alt_af = 0.7
[[population_snvs.generate.populations]]
population_id = "P2"
frequency_model = "uniform"
min_alt_af = 0.2
max_alt_af = 0.8
[reference]
kind = "simulated"
id = "ref"
[reference.composition]
A = 0.25
C = 0.25
G = 0.25
T = 0.25
[[reference.sequences]]
id = "chr1"
class = "chromosome"
length = 2
'''
        form = parse_general_toml(source)
        rendered = render_general_toml(form)
        reparsed = parse_general_toml(rendered)
        self.assertEqual(form.population_snvs, reparsed.population_snvs)

    def test_generate_round_trip_preserves_spectrum_and_approved_profiles(self):
        source = '''config_kind = "general"
schema_version = "2"
[population_snvs]
mode = "generate"
[population_snvs.generate]
count_mode = "exact"
locus_count = 1
spatial_mode = "uniform"
substitution_profile = "human_harris2017_snv12_approx_v1"
[[population_snvs.generate.populations]]
population_id = "P1"
frequency_model = "spectrum"
frequency_mode = "exact"
[[population_snvs.generate.populations.spectrum]]
kind = "fixed"
fixed_alt_af = 0
weight = 1
[[population_snvs.generate.populations.spectrum]]
kind = "interval"
min_alt_af = 0.1
max_alt_af = 0.9
weight = 2
sampling = "linear_uniform"
[[population_snvs.generate.populations]]
population_id = "P2"
frequency_model = "human_1000g_global_sfs_approx_v1"
[reference]
kind = "simulated"
id = "ref"
[reference.composition]
A = 0.25
C = 0.25
G = 0.25
T = 0.25
[[reference.sequences]]
id = "chr1"
class = "chromosome"
length = 1
'''
        form = parse_general_toml(source)
        self.assertEqual(parse_general_toml(render_general_toml(form)), form)

    def test_generate_requires_its_nested_table(self):
        with self.assertRaises(EditorError):
            parse_general_toml('''config_kind = "general"\nschema_version = "2"\n[population_snvs]\nmode = "generate"\n[reference]\nkind = "simulated"\nid = "ref"\n[reference.composition]\nA = 0.25\nC = 0.25\nG = 0.25\nT = 0.25\n[[reference.sequences]]\nid = "chr1"\nclass = "chromosome"\nlength = 1\n''')

    def test_supplied_and_reuse_reject_a_generate_table(self):
        base = '''config_kind = "general"\nschema_version = "2"\n[population_snvs]\nmode = "{mode}"\n{path} = "matrix"\n[population_snvs.generate]\ncount_mode = "exact"\nlocus_count = 1\nspatial_mode = "uniform"\nsubstitution_profile = "uniform_snv12_v1"\n[[population_snvs.generate.populations]]\npopulation_id = "P1"\nfrequency_model = "uniform"\nmin_alt_af = 0.1\nmax_alt_af = 0.9\n[reference]\nkind = "simulated"\nid = "ref"\n[reference.composition]\nA = 0.25\nC = 0.25\nG = 0.25\nT = 0.25\n[[reference.sequences]]\nid = "chr1"\nclass = "chromosome"\nlength = 1\n'''
        for mode, path in (("supplied", "input_path"), ("reuse", "metadata_path")):
            with self.assertRaises(EditorError) as raised:
                parse_general_toml(base.format(mode=mode, path=path))
            self.assertIn("generate", raised.exception.detail)


class GeneratedIndelsEditorTest(unittest.TestCase):
    """La tabla `[population_snvs.generate.indels]` en el editor (F2.2.33)."""

    def test_controls_shape_the_table_with_the_parent_count_field(self):
        counts = {"locus_count": 5, "mean_loci": "3.5", "mean_density_per_base": "0.001"}
        self.assertIsNone(
            population_snvs_indels_from_controls(False, "exact", "mean_loci", counts, "0.5", "", "")
        )
        # El campo de cantidad lo decide el padre: recuento exacto, o el
        # parámetro de Poisson que eligió; los otros dos controles se ignoran.
        for count_mode, parameter, expected in (
            ("exact", "mean_loci", {"locus_count": 5}),
            ("exact", "mean_density_per_base", {"locus_count": 5}),
            ("poisson", "mean_loci", {"mean_loci": 3.5}),
            ("poisson", "mean_density_per_base", {"mean_density_per_base": 0.001}),
        ):
            with self.subTest(count_mode=count_mode, parameter=parameter):
                self.assertEqual(
                    population_snvs_indels_from_controls(
                        True, count_mode, parameter, counts, "", "", ""
                    ),
                    expected,
                )
        self.assertEqual(
            population_snvs_indels_from_controls(
                True, "poisson", "mean_density_per_base", counts, "0.25", " 0.4 ", "12"
            ),
            {
                "mean_density_per_base": 0.001,
                "insertion_fraction": 0.25,
                "length_geometric_p": 0.4,
                "max_length": 12,
            },
        )
        for arguments in (
            (True, "exact", "mean_loci", {**counts, "locus_count": "5.5"}, "", "", ""),
            (True, "poisson", "mean_loci", {**counts, "mean_loci": "muchos"}, "", "", ""),
            (True, "poisson", "mean_loci", counts, "nan", "", ""),
            (True, "poisson", "mean_loci", counts, "", "", "3.5"),
            (True, "poisson", "otra_cosa", counts, "", "", ""),
        ):
            with self.subTest(arguments=arguments):
                with self.assertRaises(EditorError):
                    population_snvs_indels_from_controls(*arguments)

    def test_the_indel_table_round_trips_and_the_version_follows_only_microsatellites(self):
        form = parse_general_toml(INDELS_TOML)
        self.assertEqual(
            form.population_snvs.generate["indels"],
            {"mean_loci": 4.0, "insertion_fraction": 0.25, "max_length": 12},
        )
        exported = render_general_toml(form)
        self.assertEqual(parse_general_toml(exported), form)
        # La tabla de indels no sube la versión: la decide la sección de
        # microsatélites, que este documento no tiene.
        self.assertIn('schema_version = "2"', exported)
        self.assertIn("[population_snvs.generate.indels]", exported)

    def test_the_draft_schemas_admit_the_table_with_the_parent_count_field_only(self):
        import tomllib

        from jsonschema import Draft202012Validator

        root = Path(__file__).resolve().parents[1]
        document = tomllib.loads(INDELS_TOML)
        for version in ("2", "4"):
            schema = json.loads((root / f"schemas/config-general-v{version}.schema.json").read_text())
            validator = Draft202012Validator(schema)
            case = {**document, "schema_version": version}
            self.assertEqual(list(validator.iter_errors(case)), [], version)
            for broken in (
                {"locus_count": 4},
                {"mean_loci": 4.0, "mystery": 1},
                {"mean_loci": 4.0, "max_length": 50},
            ):
                generate = {**document["population_snvs"]["generate"], "indels": broken}
                bad = {**case, "population_snvs": {**document["population_snvs"], "generate": generate}}
                self.assertTrue(list(validator.iter_errors(bad)), (version, broken))


class SuppliedMatrixPreviewTest(unittest.TestCase):
    """La vista previa de una matriz suministrada con filas *indel* (F2.2.33)."""

    def preview(self, text):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "matrix.tsv"
            path.write_text(text, encoding="utf-8")
            return supplied_matrix_preview(path)

    def test_rows_group_into_composite_loci_with_their_sums(self):
        rows = self.preview(
            "contig\tposition\tref\talt\tpopulation_id\talt_af\n"
            # Deleción de 10..13 con un SNV dentro y una inserción en su
            # última base: un solo locus; la cadena se une por transitividad.
            "chr1\t10\tACGT\tA\tP1\t0.5\n"
            "chr1\t12\tG\tT\tP1\t0.25\n"
            "chr1\t13\tT\tTA\tP1\t0.125\n"
            # Adyacente sin base común: locus aparte.
            "chr1\t14\tC\tG\tP1\t0.75\n"
            # Nula en todas las poblaciones y solapada con 14 y con 16: no
            # los une, y se cuenta en el primero.
            "chr1\t14\tCAG\tC\tP1\t0\n"
            "chr1\t16\tG\tA\tP1\t0.5\n"
            "chr1\t10\tACGT\tA\tP2\t0.9\n"
            "chr1\t12\tG\tT\tP2\t0.2\n"
        )
        summary = {
            (row["population_id"], row["start"], row["end"]): (
                row["snv"],
                row["insertion"],
                row["deletion"],
                row["alt_af_sum"],
                row["composite"],
            )
            for row in rows
        }
        self.assertEqual(
            summary,
            {
                ("P1", 10, 13): (1, 1, 1, 0.875, True),
                ("P1", 14, 14): (1, 0, 1, 0.75, True),
                ("P1", 16, 16): (1, 0, 0, 0.5, False),
                ("P2", 10, 13): (1, 0, 1, 1.1, True),
            },
        )

    def test_overlapping_null_rows_without_an_active_locus_form_one_locus(self):
        """Dos variantes nulas que se solapan entre sí y con ningún locus activo
        forman un solo locus, como en Rust (`composite_locus_keys`); una nula
        que no solapa a nadie queda sola."""
        rows = self.preview(
            "contig\tposition\tref\talt\tpopulation_id\talt_af\n"
            "chr1\t10\tACG\tA\tP1\t0\n"
            "chr1\t11\tC\tT\tP1\t0\n"
            "chr1\t20\tA\tG\tP1\t0\n"
        )
        self.assertEqual(
            [(row["start"], row["end"], row["snv"], row["deletion"], row["composite"]) for row in rows],
            [(10, 12, 1, 1, True), (20, 20, 1, 0, False)],
        )

    def test_a_header_or_a_row_that_cannot_be_read_is_reported(self):
        for text in (
            "",
            "contig\tposition\tref\talt\tpopulation\talt_af\n",
            "contig\tposition\tref\talt\tpopulation_id\talt_af\nchr1\t10\tA\tC\tP1\n",
            "contig\tposition\tref\talt\tpopulation_id\talt_af\nchr1\tdiez\tA\tC\tP1\t0.1\n",
        ):
            with self.subTest(text=text):
                with self.assertRaises(EditorError):
                    self.preview(text)


if __name__ == "__main__":
    unittest.main()
