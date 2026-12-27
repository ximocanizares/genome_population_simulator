"""Ayudante de gps: genera los fundadores con msprime (V2-AYU-01 a V2-AYU-05).

gps lo lanza con ``<python> -I founders_helper.py request.json`` desde un
directorio de trabajo propio del escenario. La petición, lo que hace y el
binario que escribe están en ``design/formato-ayudante-version-2.md``; este
guion es la referencia ejecutable de ese documento.

Códigos de salida: 0, bien; 2, un error previsto, con un mensaje en
castellano en ``stderr``; cualquier otro, un error imprevisto (con la traza
de Python).
"""

import importlib.metadata
import json
import struct
import sys

# Versiones fijadas: las mismas que la cabecera de ``environment.py`` (lo
# comprueba una prueba de ``src/helper.rs``). Con uv siempre coinciden; con
# la clave ``python`` de gps, una distinta se avisa y una ausente es error.
PINNED = {
    "msprime": "1.4.5",
    "tskit": "1.0.4",
    "demes": "0.2.3",
    "numpy": "2.5.5",
}

REQUEST_FORMAT = 2
OUTPUT_FORMAT = 1
MAGIC = b"GPSFOUND"
BLOCK_TAG = b"GSEQ"
TRAILER = b"GPSFEND!"
MAX_SEED = 2**32 - 1
MAX_DERIVED = 65_535


class HelperError(Exception):
    """Un error previsto: su mensaje va a ``stderr`` y el ayudante sale con 2."""


def check_versions():
    """Las versiones instaladas de los paquetes fijados, o ``HelperError``.

    Se comprueba antes de importarlos, para que un paquete ausente dé un
    mensaje claro y no una traza de ``import``.
    """
    found = {}
    for name, pinned in PINNED.items():
        try:
            version = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            raise HelperError(
                f"falta el paquete {name} en el intérprete {sys.executable} "
                f"(la versión fijada es la {pinned}); instálalo o quita la clave "
                "python de [founders] para que gps use uv"
            ) from None
        if version != pinned:
            print(
                f"aviso: {name} {version} en vez de la versión fijada {pinned}; "
                "la misma semilla solo da los mismos fundadores con las versiones "
                "fijadas",
                file=sys.stderr,
            )
        found[name] = version
    found["python"] = ".".join(str(part) for part in sys.version_info[:3])
    return found


def _field(table, key, kind, where):
    if key not in table:
        raise HelperError(f"petición inválida: falta {where}{key}")
    value = table[key]
    if kind is int and isinstance(value, bool):
        raise HelperError(f"petición inválida: {where}{key} debe ser un entero")
    if kind is float and isinstance(value, int) and not isinstance(value, bool):
        value = float(value)
    if not isinstance(value, kind):
        raise HelperError(f"petición inválida: {where}{key} no es del tipo esperado")
    return value


def _exact_keys(table, keys, where):
    if not isinstance(table, dict):
        raise HelperError(f"petición inválida: {where or 'la petición'} no es un objeto")
    unknown = sorted(set(table) - set(keys))
    if unknown:
        raise HelperError(f"petición inválida: clave desconocida {where}{unknown[0]}")


def read_request(path):
    """La petición validada (sección 2 del formato), o ``HelperError``."""
    try:
        with open(path, encoding="utf-8") as handle:
            request = json.load(handle)
    except (OSError, ValueError) as exc:
        raise HelperError(f"no se pudo leer la petición {path}: {exc}") from None
    keys = (
        "format", "model", "ploidy", "samples", "mutation_rate",
        "recombination_rate", "sequences", "output",
    )  # fmt: skip
    _exact_keys(request, keys, "")
    if _field(request, "format", int, "") != REQUEST_FORMAT:
        raise HelperError(
            f"petición inválida: formato {request['format']}, se esperaba {REQUEST_FORMAT}"
        )
    _field(request, "model", str, "")
    _field(request, "output", str, "")
    ploidy = _field(request, "ploidy", int, "")
    if not 1 <= ploidy <= 10:
        raise HelperError(f"petición inválida: ploidía {ploidy} fuera de 1 a 10")
    mutation = _field(request, "mutation_rate", float, "")
    if not 0 < mutation < float("inf"):
        raise HelperError(f"petición inválida: tasa de mutación {mutation}")
    request["mutation_rate"] = mutation
    if "recombination_rate" not in request:
        raise HelperError("petición inválida: falta recombination_rate")
    uniform = request["recombination_rate"] is not None
    if uniform:
        recombination = _field(request, "recombination_rate", float, "")
        if not 0 <= recombination < float("inf"):
            raise HelperError(f"petición inválida: tasa de recombinación {recombination}")
        request["recombination_rate"] = recombination
    samples = _field(request, "samples", list, "")
    if not samples:
        raise HelperError("petición inválida: samples está vacía")
    for sample in samples:
        _exact_keys(sample, ("deme", "individuals"), "samples.")
        _field(sample, "deme", str, "samples.")
        if _field(sample, "individuals", int, "samples.") < 1:
            raise HelperError("petición inválida: samples.individuals debe ser al menos 1")
    sequences = _field(request, "sequences", list, "")
    if not sequences:
        raise HelperError("petición inválida: sequences está vacía")
    for sequence in sequences:
        _exact_keys(
            sequence,
            ("id", "length", "ancestry_seed", "mutation_seed", "trees", "recombination_map"),
            "sequences.",
        )
        _field(sequence, "id", str, "sequences.")
        length = _field(sequence, "length", int, "sequences.")
        if length < 1:
            raise HelperError("petición inválida: sequences.length debe ser al menos 1")
        if "recombination_map" not in sequence:
            raise HelperError("petición inválida: falta sequences.recombination_map")
        if uniform:
            if sequence["recombination_map"] is not None:
                raise HelperError(
                    "petición inválida: sequences.recombination_map debe ser null con "
                    "recombination_rate"
                )
        else:
            sequence["recombination_map"] = _rate_map(sequence["recombination_map"], length)
        for key in ("ancestry_seed", "mutation_seed"):
            seed = _field(sequence, key, int, "sequences.")
            if not 1 <= seed <= MAX_SEED:
                raise HelperError(f"petición inválida: sequences.{key} {seed} fuera de 1 a 2³² − 1")
        if "trees" not in sequence:
            raise HelperError("petición inválida: falta sequences.trees")
        if sequence["trees"] is not None and not isinstance(sequence["trees"], str):
            raise HelperError("petición inválida: sequences.trees debe ser una cadena o null")
    return request


def _rate_map(table, length):
    """Los tramos de un mapa validados (sección 2 del formato), o ``HelperError``.

    Devuelve ``(posiciones, tasas)`` como listas de enteros y de números.
    """
    where = "sequences.recombination_map."
    if table is None:
        raise HelperError(
            "petición inválida: sequences.recombination_map no puede ser null sin "
            "recombination_rate"
        )
    _exact_keys(table, ("positions", "rates"), where)
    positions = _field(table, "positions", list, where)
    rates = _field(table, "rates", list, where)
    if not positions:
        raise HelperError(f"petición inválida: {where}positions está vacía")
    if len(rates) != len(positions):
        raise HelperError(
            f"petición inválida: {where}rates tiene {len(rates)} tasas y positions "
            f"{len(positions)} posiciones"
        )
    for position in positions:
        if isinstance(position, bool) or not isinstance(position, int):
            raise HelperError(f"petición inválida: {where}positions debe tener enteros")
    if positions[0] != 0:
        raise HelperError(f"petición inválida: {where}positions debe empezar en 0")
    if any(left >= right for left, right in zip(positions, positions[1:])):
        raise HelperError(f"petición inválida: {where}positions debe crecer estrictamente")
    if positions[-1] >= length:
        raise HelperError(
            f"petición inválida: {where}positions llega a {positions[-1]}, no menor que la "
            f"longitud {length}"
        )
    checked = []
    for rate in rates:
        if isinstance(rate, bool) or not isinstance(rate, (int, float)):
            raise HelperError(f"petición inválida: {where}rates debe tener números")
        if not 0 <= rate < float("inf"):
            raise HelperError(f"petición inválida: {where}rates tiene la tasa {rate}")
        checked.append(float(rate))
    return positions, checked


def demography_of(model_text, samples):
    """La demografía de msprime del modelo demes, o ``HelperError`` (V2-FUN-02, V2-FUN-03)."""
    import demes
    import msprime

    try:
        graph = demes.loads(model_text)
    except Exception as exc:  # demes lanza muchas clases; se dice cuál y se para
        raise HelperError(f"el modelo demes no es válido: {type(exc).__name__}: {exc}") from None
    for deme in graph.demes:
        if any(epoch.selfing_rate != 0 for epoch in deme.epochs):
            raise HelperError(
                f"el modelo demes trae selfing_rate en el deme «{deme.name}»: la "
                "autofecundación se da con la clave selfing de [founders], no en el modelo"
            )
    names = [deme.name for deme in graph.demes]
    for sample in samples:
        name = sample["deme"]
        if name not in names:
            raise HelperError(
                f"la población «{name}» no es un deme del modelo (sus demes: {', '.join(names)})"
            )
        if graph[name].end_time != 0:
            raise HelperError(
                f"el deme «{name}» no existe en el presente: termina en el tiempo "
                f"{graph[name].end_time} (en las unidades del modelo); solo se muestrea en el "
                "tiempo 0"
            )
    try:
        return msprime.Demography.from_demes(graph)
    except Exception as exc:  # msprime rechaza lo que no admite de demes
        raise HelperError(
            f"msprime no admite el modelo demes: {type(exc).__name__}: {exc}"
        ) from None


def simulate(request, sequence, demography):
    """La secuencia de árboles de una secuencia de gps, con sus mutaciones."""
    import msprime

    ploidy = request["ploidy"]
    recombination = request["recombination_rate"]
    if recombination is None:
        # El mapa de gps (V2-REC-02): cada tramo hasta el siguiente, y el
        # último hasta el final de la secuencia.
        positions, rates = sequence["recombination_map"]
        recombination = msprime.RateMap(position=positions + [sequence["length"]], rate=rates)
    sample_sets = [
        msprime.SampleSet(sample["individuals"], population=sample["deme"], ploidy=ploidy, time=0)
        for sample in request["samples"]
    ]
    try:
        ts = msprime.sim_ancestry(
            samples=sample_sets,
            demography=demography,
            ploidy=ploidy,
            sequence_length=sequence["length"],
            discrete_genome=True,
            recombination_rate=recombination,
            random_seed=sequence["ancestry_seed"],
        )
        return msprime.sim_mutations(
            ts,
            rate=request["mutation_rate"],
            model=msprime.InfiniteAlleles(),
            discrete_genome=True,
            random_seed=sequence["mutation_seed"],
        )
    except Exception as exc:  # msprime lanza varias clases según la causa
        raise HelperError(
            f"msprime rechazó la secuencia «{sequence['id']}»: {type(exc).__name__}: {exc}"
        ) from None


def copy_nodes(ts, copies, ploidy):
    """Los nodos de las copias, individuo a individuo y, dentro, copia a copia."""
    import numpy as np

    nodes = []
    for individual in ts.individuals():
        if len(individual.nodes) != ploidy:
            raise HelperError(
                f"msprime devolvió un individuo con {len(individual.nodes)} copias, no {ploidy}"
            )
        nodes.extend(int(node) for node in individual.nodes)
    if len(nodes) != copies:
        raise HelperError(f"msprime devolvió {len(nodes)} copias, no {copies}")
    return np.array(nodes, dtype=np.int32)


def write_sites(out, ts, nodes):
    """Los sitios de una secuencia (sección 4 del formato).

    Devuelve los sitios escritos y los alelos derivados que no lleva nadie.
    """
    import numpy as np

    written = 0
    uncarried = 0
    for variant in ts.variants(samples=nodes, copy=False):
        genotypes = variant.genotypes
        if genotypes.min(initial=0) < 0:
            raise HelperError("msprime devolvió una copia sin alelo (datos ausentes)")
        alleles = len(variant.alleles)
        counts = np.bincount(genotypes, minlength=alleles)
        carried = np.flatnonzero(counts[1:]) + 1
        derived = int(carried.size)
        uncarried += alleles - 1 - derived
        if derived == 0:
            continue
        if derived > MAX_DERIVED:
            raise HelperError(f"un sitio con {derived} alelos derivados (el máximo es {MAX_DERIVED})")
        position = int(variant.site.position)
        out.write(struct.pack("<QI", position, derived))
        if derived == alleles - 1:
            recoded = genotypes
        else:
            table = np.zeros(alleles, dtype=np.int64)
            table[carried] = np.arange(1, derived + 1)
            recoded = table[genotypes]
        if derived == 1:
            out.write(np.packbits(recoded != 0, bitorder="little").tobytes())
        elif derived <= 255:
            out.write(recoded.astype(np.uint8).tobytes())
        else:
            out.write(recoded.astype("<u2").tobytes())
        written += 1
    return written, uncarried


def run(request):
    versions = check_versions()
    demography = demography_of(request["model"], request["samples"])
    ploidy = request["ploidy"]
    copies = ploidy * sum(sample["individuals"] for sample in request["samples"])
    sequences = request["sequences"]
    encoded = json.dumps(versions, sort_keys=True, separators=(",", ":")).encode("utf-8")
    with open(request["output"], "wb") as out:
        out.write(MAGIC)
        out.write(struct.pack("<IIQQI", OUTPUT_FORMAT, ploidy, copies, len(sequences), len(encoded)))
        out.write(encoded)
        for index, sequence in enumerate(sequences):
            ts = simulate(request, sequence, demography)
            if sequence["trees"] is not None:
                ts.dump(sequence["trees"])
            nodes = copy_nodes(ts, copies, ploidy)
            out.write(BLOCK_TAG)
            header = out.tell()
            out.write(struct.pack("<6Q", index, sequence["length"], ts.num_sites, 0, 0, 0))
            start = out.tell()
            written, uncarried = write_sites(out, ts, nodes)
            end = out.tell()
            out.seek(header)
            out.write(
                struct.pack(
                    "<6Q", index, sequence["length"], ts.num_sites, uncarried, written, end - start
                )
            )
            out.seek(end)
        out.write(TRAILER)


def main(argv):
    if len(argv) != 2:
        print("uso: founders_helper.py <request.json>", file=sys.stderr)
        return 2
    try:
        run(read_request(argv[1]))
    except HelperError as exc:
        print(str(exc), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
