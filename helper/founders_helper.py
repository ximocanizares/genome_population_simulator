"""Ayudante de gps: genera los fundadores con msprime (V2-AYU-01 a V2-AYU-05).

gps lo lanza con ``<python> -I founders_helper.py request.json`` desde un
directorio de trabajo propio del escenario. La petición, lo que hace y el
binario que escribe están en ``design/formato-ayudante-version-2.md``; este
guion es la referencia ejecutable de ese documento.

Códigos de salida: 0, bien; 2, un error previsto, con un mensaje en
castellano en ``stderr``; cualquier otro, un error imprevisto (con la traza
de Python).
"""

import bisect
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

REQUEST_FORMAT = 3
OUTPUT_FORMAT = 2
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
        "recombination_rate", "expansion_bias", "sequences", "output",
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
    if "expansion_bias" not in request:
        raise HelperError("petición inválida: falta expansion_bias")
    if request["expansion_bias"] is not None:
        bias = _field(request, "expansion_bias", float, "")
        if not 0 < bias < 1:
            raise HelperError(f"petición inválida: expansion_bias {bias} fuera de (0, 1)")
        request["expansion_bias"] = bias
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
            (
                "id", "length", "ancestry_seed", "mutation_seed", "trees",
                "recombination_map", "masked", "microsatellites",
            ),  # fmt: skip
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
        sequence["masked"] = _masked(_field(sequence, "masked", list, "sequences."), length)
        sequence["microsatellites"] = _calls(
            _field(sequence, "microsatellites", list, "sequences."),
            sequence["masked"],
            request["expansion_bias"],
        )
    return request


def _integer(value, where):
    if isinstance(value, bool) or not isinstance(value, int):
        raise HelperError(f"petición inválida: {where} debe ser un entero")
    return value


def _masked(intervals, length):
    """Los tramos sin SNP, *indels* ni estructurales (sección 2 del formato).

    Devuelve una lista de ``(inicio, fin)``: ordenados, disjuntos, sin
    tocarse y dentro de la secuencia, o ``HelperError``.
    """
    where = "sequences.masked"
    checked = []
    for interval in intervals:
        if not isinstance(interval, list) or len(interval) != 2:
            raise HelperError(f"petición inválida: {where} lleva pares [inicio, fin]")
        start, end = (_integer(value, where) for value in interval)
        if not 0 <= start < end <= length:
            raise HelperError(
                f"petición inválida: {where} [{start}, {end}) fuera de la secuencia de "
                f"longitud {length} o vacío"
            )
        if checked and start <= checked[-1][1]:
            raise HelperError(
                f"petición inválida: {where} [{start}, {end}) no va después del anterior sin "
                "tocarlo"
            )
        checked.append((start, end))
    return checked


def _calls(calls, masked, bias):
    """Las llamadas de microsatélites validadas (sección 2 del formato).

    Cada posición de tracto ha de caer dentro de un tramo enmascarado (así
    ningún sitio de SNP, *indel* o estructural puede coincidir con ella) y
    no repetirse entre llamadas.
    """
    if calls and bias is None:
        raise HelperError("petición inválida: llamadas de microsatélites sin expansion_bias")
    where = "sequences.microsatellites."
    starts = [start for start, _ in masked]
    seen = set()
    checked = []
    for call in calls:
        _exact_keys(call, ("seed", "ancestral", "maximum", "tracts"), where)
        seed = _field(call, "seed", int, where)
        if not 1 <= seed <= MAX_SEED:
            raise HelperError(f"petición inválida: {where}seed {seed} fuera de 1 a 2³² − 1")
        ancestral = _field(call, "ancestral", int, where)
        maximum = _field(call, "maximum", int, where)
        if not 1 <= ancestral <= maximum or maximum < 2:
            raise HelperError(
                f"petición inválida: {where}ancestral {ancestral} y maximum {maximum}: hace "
                "falta 1 ≤ ancestral ≤ maximum y maximum ≥ 2"
            )
        tracts = _field(call, "tracts", list, where)
        if not tracts:
            raise HelperError(f"petición inválida: {where}tracts está vacía")
        positions = []
        rates = []
        for tract in tracts:
            if not isinstance(tract, list) or len(tract) != 2:
                raise HelperError(f"petición inválida: {where}tracts lleva pares [posición, tasa]")
            position = _integer(tract[0], f"{where}tracts")
            rate = tract[1]
            if isinstance(rate, bool) or not isinstance(rate, (int, float)):
                raise HelperError(f"petición inválida: {where}tracts lleva tasas numéricas")
            if not 0 < rate < float("inf"):
                raise HelperError(f"petición inválida: {where}tracts tiene la tasa {rate}")
            if positions and position <= positions[-1]:
                raise HelperError(f"petición inválida: {where}tracts no crece en {position}")
            if position in seen:
                raise HelperError(f"petición inválida: la posición {position} está en dos llamadas")
            # Los tramos van ordenados y sin solaparse: el candidato es el
            # último que empieza en la posición o antes (búsqueda binaria).
            candidate = bisect.bisect_right(starts, position) - 1
            if candidate < 0 or position >= masked[candidate][1]:
                raise HelperError(
                    f"petición inválida: el tracto de la posición {position} no está enmascarado"
                )
            seen.add(position)
            positions.append(position)
            rates.append(float(rate))
        checked.append(
            {
                "seed": seed,
                "ancestral": ancestral,
                "maximum": maximum,
                "positions": positions,
                "rates": rates,
            }
        )
    return checked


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


def demography_of(model_text, samples, ploidy):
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
        demography = msprime.Demography.from_demes(graph)
    except Exception as exc:  # msprime rechaza lo que no admite de demes
        raise HelperError(
            f"msprime no admite el modelo demes: {type(exc).__name__}: {exc}"
        ) from None
    # Con un solo linaje en total (un individuo haploide) no hay nada que
    # coalescer y msprime acaba siempre (revisión de la 2.0.2, menor 2).
    if ploidy * sum(sample["individuals"] for sample in samples) > 1:
        check_common_history(demography, [sample["deme"] for sample in samples])
    return demography


def check_common_history(demography, sampled):
    """``HelperError`` si los linajes muestreados pueden no coalescer nunca.

    Con el depurador de demografías de msprime (``Demography.debug()``), se
    sigue época a época **dónde pueden estar** los linajes de las muestras
    (versión 2.0.2, decisión del responsable del 29/12/2026): una
    separación o una mezcla (``PopulationSplit``, ``Admixture``) los lleva
    a sus ancestros y vacía el deme; un pulso (``MassMigration``) los
    lleva a su fuente y, si su proporción no es 1, también los deja donde
    estaban; dentro de una época, una tasa de migración positiva los lleva
    de un deme a otro. En la última época, la que dura hasta el infinito,
    cada linaje acaba en algún grupo de demes del que la migración ya no
    deja salir; si hay más de uno, dos linajes pueden quedar en grupos
    distintos para siempre, y si quedan, msprime no acaba (con
    recombinación, o sin ella si dentro de un grupo hay migración que dura
    hasta el infinito) o falla con «Infinite waiting time». Cubre
    los demes sin ningún
    vínculo y los vínculos parciales: un pulso de proporción menor que 1
    entre dos raíces o una migración solo en una ventana cerrada.

    No se usa ``possible_lineage_locations`` del depurador, que decide con
    probabilidades en coma flotante: una mezcla de tres ancestros con
    proporciones 0.01, 0.41 y 0.58 deja en el deme mezclado una
    probabilidad de 1.3e-16, y lo daría por posible para siempre. Un pulso
    a menos de 1e-9 de la proporción 1 vacía el deme: es el redondeo de
    msprime al convertir un pulso de varias fuentes que suman 1.
    """
    import warnings

    from msprime.demography import Admixture, MassMigration, PopulationSplit

    try:
        with warnings.catch_warnings():
            # Los avisos del depurador sobre el modelo ya los dio msprime al
            # convertirlo (o los dará al simular): no se repiten.
            warnings.simplefilter("ignore")
            epochs = demography.debug().epochs
    except Exception as exc:  # el depurador construye el simulador de msprime
        # Lo que msprime no admite al construirlo (por ejemplo, más de 100
        # demes en un mismo suceso) se dice y se para, como al simular
        # (revisión de la 2.0.2, menor 1).
        raise HelperError(
            f"msprime no admite el modelo demes: {type(exc).__name__}: {exc}"
        ) from None
    count = demography.num_populations

    def ident(population):
        return demography[population].id

    def spread(start, matrix):
        """Los demes a los que pueden llegar desde ``start`` por migración."""
        reached = set(start)
        pending = list(start)
        while pending:
            j = pending.pop()
            for k in range(count):
                if matrix[j][k] > 0 and k not in reached:
                    reached.add(k)
                    pending.append(k)
        return reached

    possible = {ident(name) for name in sampled}
    for epoch in epochs:
        # Los sucesos del principio de la época, en el orden de msprime.
        for event in epoch.events:
            if isinstance(event, PopulationSplit):
                for derived in map(ident, event.derived):
                    if derived in possible:
                        possible.discard(derived)
                        possible.add(ident(event.ancestral))
            elif isinstance(event, Admixture):
                derived = ident(event.derived)
                if derived in possible:
                    possible.discard(derived)
                    possible.update(
                        ident(ancestral)
                        for ancestral, proportion in zip(event.ancestral, event.proportions)
                        if proportion > 0
                    )
            elif isinstance(event, MassMigration):
                source = ident(event.source)
                if source in possible and event.proportion > 0:
                    possible.add(ident(event.dest))
                    if event.proportion >= 1 - 1e-9:
                        possible.discard(source)
        # Toda época dura un tiempo positivo: cualquier tasa positiva mueve.
        possible = spread(possible, epoch.migration_matrix)
    # En la última época, `possible` ya está cerrado por la migración. Un
    # deme está en un grupo del que no se sale si vuelve desde todo lo que
    # alcanza; su grupo es entonces lo que alcanza.
    last = epochs[-1].migration_matrix
    reach = {j: spread({j}, last) for j in possible}
    closed = sorted(
        {
            tuple(sorted(reach[j]))
            for j in possible
            if all(j in reach[k] for k in reach[j])
        }
    )
    if len(closed) > 1:
        names = [population.name for population in demography.populations]
        groups = " y ".join(
            "{" + ", ".join(f"«{names[j]}»" for j in group) + "}" for group in closed
        )
        raise HelperError(
            "los linajes de las poblaciones muestreadas pueden quedar separados para siempre "
            f"en el modelo demes: en su época más antigua, la que dura hasta el infinito, "
            f"pueden acabar en {groups}, y ninguna migración de esa época los comunica: los "
            "que acaben en grupos distintos no coalescerían nunca y msprime no acabaría; da a "
            "esos demes un ancestro común, o una migración entre ellos que dure hasta el "
            "infinito"
        )


def mutation_rate_of(request, sequence):
    """La tasa de SNP, *indels* y estructurales (V2-MUT-01, V2-SSR-03).

    Sin tramos enmascarados, la tasa total tal cual (como antes de la entrega
    23); con ellos, un ``RateMap`` con esa tasa fuera de los tramos y 0
    dentro.
    """
    import msprime

    rate = request["mutation_rate"]
    if not sequence["masked"]:
        return rate
    positions, rates = [0], []
    for start, end in sequence["masked"]:
        if start > positions[-1]:
            rates.append(rate)
            positions.append(start)
        rates.append(0.0)
        positions.append(end)
    if positions[-1] < sequence["length"]:
        rates.append(rate)
        positions.append(sequence["length"])
    return msprime.RateMap(position=positions, rate=rates)


def microsatellite_model(call, bias):
    """El modelo de un paso de una llamada y el factor de su tasa (V2-SSR-02).

    ``MicrosatMutationModel`` con ``s = 0``, ``p = 1``, ``m = 1`` y ``u`` el
    sesgo de expansión, estados de 1 a ``maximum`` y el antepasado en
    ``ancestral``. msprime divide las tasas del modelo por la mayor suma de
    fila, ``M``. Con un estado interior (``maximum ≥ 3``) esa suma es 1 (sube
    con ``u``, baja con ``1 − u``) y en los bordes la mutación que cruzaría
    el límite es silenciosa, como pide V2-SSR-02. Con solo dos estados
    (``maximum = 2``) no hay estado interior y ``M = max(u, 1 − u) < 1``: la
    tasa se multiplica por ``M`` para que subir siga ocurriendo a ``tasa ·
    u`` y bajar a ``tasa · (1 − u)``.
    """
    import msprime
    import numpy as np

    reuse_microsatellite_matrices()
    maximum = call["maximum"]
    root = np.zeros(maximum)
    root[call["ancestral"] - 1] = 1.0
    model = msprime.MicrosatMutationModel(
        s=0, u=bias, v=0, p=1, m=1, lo=1, hi=maximum, root_distribution=root
    )
    factor = max(bias, 1 - bias) if maximum == 2 else 1.0
    return model, factor


_MATRICES = {}


def reuse_microsatellite_matrices():
    """Que msprime construya una sola vez la matriz de transición de cada
    modelo de microsatélites (mismo sesgo y mismo máximo). msprime la
    construye con bucles de Python, y con ``max_units`` grandes cuesta
    segundos por llamada (0,76 s con 1000 estados, 7,2 s con 3000); los
    grupos con el mismo máximo y distinto antepasado comparten matriz. Cada
    llamada recibe una copia."""
    from msprime import mutations

    original = mutations.general_microsat_rate_matrix
    if getattr(original, "reused", False):
        return

    def matrix(*parameters):
        if parameters not in _MATRICES:
            _MATRICES[parameters] = original(*parameters)
        return _MATRICES[parameters].copy()

    matrix.reused = True
    mutations.general_microsat_rate_matrix = matrix


def microsatellite_rate_map(call, factor, length):
    """La tasa de una llamada: la de cada tracto en su primera base, 0 fuera."""
    import msprime

    positions, rates = [0], []
    for position, rate in zip(call["positions"], call["rates"]):
        if position > positions[-1]:
            rates.append(0.0)
            positions.append(position)
        rates.append(rate * factor)
        positions.append(position + 1)
    if positions[-1] < length:
        rates.append(0.0)
        positions.append(length)
    return msprime.RateMap(position=positions, rate=rates)


def simulate(request, sequence, demography):
    """La genealogía de una secuencia de gps, con sus mutaciones.

    Devuelve ``(ts, copias, repeticiones, mutaciones, piezas)``:

    - ``ts``: la genealogía con las mutaciones de SNP, *indels* y
      estructurales, con alelos infinitos y la máscara de los tractos;
    - ``copias``: los nodos de las copias ([`copy_nodes`]);
    - ``repeticiones``: por posición de tracto con sitio, las repeticiones de
      cada copia;
    - ``mutaciones``: las de msprime en los tractos que cambian el número de
      repeticiones ([`changing_mutations`]);
    - ``piezas``: si se pide el ``.trees``, los sitios, las mutaciones y la
      procedencia de cada llamada de microsatélites, para juntarlas a ``ts``
      ([`with_microsatellites`]); si no, ``None``.

    Cada llamada de microsatélites (una por grupo de tractos, en el orden de
    la petición) se hace **sobre la genealogía sin mutaciones**, sin
    ``keep``: se leen los estados de sus tractos y se suelta. Encadenarlas
    con ``keep=True`` sobre ``ts`` copiaba en cada llamada las mutaciones de
    todas las anteriores, y en genealogías grandes la memoria se doblaba
    (entrega 23, revisión). Las mutaciones son las mismas: la tasa de una
    llamada es 0 fuera de sus tractos, y en ellos no hay otras mutaciones.
    """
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
    copies = ploidy * sum(sample["individuals"] for sample in request["samples"])
    repeats = {}
    mutations = 0
    pieces = [] if sequence["trees"] is not None else None
    try:
        ancestry = msprime.sim_ancestry(
            samples=sample_sets,
            demography=demography,
            ploidy=ploidy,
            sequence_length=sequence["length"],
            discrete_genome=True,
            recombination_rate=recombination,
            random_seed=sequence["ancestry_seed"],
        )
        nodes = copy_nodes(ancestry, copies, ploidy)
        ts = msprime.sim_mutations(
            ancestry,
            rate=mutation_rate_of(request, sequence),
            model=msprime.InfiniteAlleles(),
            discrete_genome=True,
            random_seed=sequence["mutation_seed"],
        )
        for call in sequence["microsatellites"]:
            model, factor = microsatellite_model(call, request["expansion_bias"])
            called = msprime.sim_mutations(
                ancestry,
                rate=microsatellite_rate_map(call, factor, sequence["length"]),
                model=model,
                discrete_genome=True,
                random_seed=call["seed"],
            )
            mutations += changing_mutations(called)
            read_repeats(called, nodes, repeats)
            if pieces is not None:
                tables = called.tables
                provenance = called.provenance(called.num_provenances - 1)
                pieces.append((tables.sites.copy(), tables.mutations.copy(), provenance))
            del called
    except HelperError:
        raise
    except Exception as exc:  # msprime lanza varias clases según la causa
        raise HelperError(
            f"msprime rechazó la secuencia «{sequence['id']}»: {type(exc).__name__}: {exc}"
        ) from None
    return ts, nodes, repeats, mutations, pieces


def changing_mutations(ts):
    """Las mutaciones de ``ts`` cuyo estado derivado no es el de su padre (el
    derivado de la mutación ``parent`` o, sin ella, el ancestral del sitio):
    las que cambian el número de repeticiones. Las silenciosas de los bordes
    (una mutación que cruzaría 1 o ``maximum``) no cuentan."""
    import numpy as np
    import tskit

    tables = ts.tables
    mutations = tables.mutations
    derived = np.array(
        tskit.unpack_strings(mutations.derived_state, mutations.derived_state_offset)
    )
    ancestral = np.array(
        tskit.unpack_strings(tables.sites.ancestral_state, tables.sites.ancestral_state_offset)
    )
    if derived.size == 0:
        return 0
    parent = mutations.parent
    before = np.where(parent >= 0, derived[np.maximum(parent, 0)], ancestral[mutations.site])
    return int(np.count_nonzero(derived != before))


def read_repeats(ts, nodes, repeats):
    """Las repeticiones de cada copia en cada sitio de ``ts``, una llamada de
    microsatélites: el estado de msprime es el número de repeticiones."""
    import numpy as np

    for variant in ts.variants(samples=nodes, copy=False):
        states = np.array([int(allele) for allele in variant.alleles], dtype=np.int64)
        repeats[int(variant.site.position)] = states[variant.genotypes]


def with_microsatellites(ts, pieces):
    """``ts`` con los sitios, las mutaciones y la procedencia de cada llamada
    de microsatélites (``piezas`` de [`simulate`]), para el ``.trees``
    (V2-SAL-02): las tablas de las llamadas se añaden a las de ``ts``, se
    ordenan y se recalculan los padres de las mutaciones. Los sitios de los
    tractos no coinciden con ninguno de ``ts`` (están enmascarados)."""
    import numpy as np

    tables = ts.dump_tables()
    for sites, mutations, provenance in pieces:
        offset = tables.sites.num_rows
        tables.sites.append_columns(
            position=sites.position,
            ancestral_state=sites.ancestral_state,
            ancestral_state_offset=sites.ancestral_state_offset,
        )
        tables.mutations.append_columns(
            site=mutations.site + offset,
            node=mutations.node,
            time=mutations.time,
            derived_state=mutations.derived_state,
            derived_state_offset=mutations.derived_state_offset,
            parent=np.full(mutations.num_rows, -1, dtype=np.int32),
        )
        tables.provenances.add_row(record=provenance.record, timestamp=provenance.timestamp)
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    return tables.tree_sequence()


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
    """Los sitios de una secuencia (sección 4 del formato), sin los de los
    tractos, que van aparte. Devuelve los sitios escritos y los alelos
    derivados que no lleva nadie.
    """
    import numpy as np

    written = 0
    uncarried = 0
    for variant in ts.variants(samples=nodes, copy=False):
        position = int(variant.site.position)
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


def write_tracts(out, sequence, repeats, copies):
    """Las repeticiones de cada copia en cada tracto (sección 4 del formato).

    Un tracto sin sitio no mutó: todas las copias llevan las repeticiones del
    antepasado.
    """
    import numpy as np

    for call in sequence["microsatellites"]:
        for position in call["positions"]:
            states = repeats.get(position)
            if states is None:
                states = np.full(copies, call["ancestral"], dtype=np.int64)
            values, slots = np.unique(states, return_inverse=True)
            out.write(struct.pack("<I", len(values)))
            out.write(values.astype("<u4").tobytes())
            if len(values) == 1:
                continue
            if len(values) <= 256:
                out.write(slots.astype(np.uint8).tobytes())
            else:
                out.write(slots.astype("<u2").tobytes())


def run(request):
    versions = check_versions()
    demography = demography_of(request["model"], request["samples"], request["ploidy"])
    ploidy = request["ploidy"]
    copies = ploidy * sum(sample["individuals"] for sample in request["samples"])
    sequences = request["sequences"]
    encoded = json.dumps(versions, sort_keys=True, separators=(",", ":")).encode("utf-8")
    with open(request["output"], "wb") as out:
        out.write(MAGIC)
        out.write(struct.pack("<IIQQI", OUTPUT_FORMAT, ploidy, copies, len(sequences), len(encoded)))
        out.write(encoded)
        for index, sequence in enumerate(sequences):
            ts, nodes, repeats, mutations, pieces = simulate(request, sequence, demography)
            if sequence["trees"] is not None:
                # Sin microsatélites, el .trees de siempre, sin reordenar.
                (with_microsatellites(ts, pieces) if pieces else ts).dump(sequence["trees"])
                del pieces
            out.write(BLOCK_TAG)
            header = out.tell()
            out.write(struct.pack("<6Q", index, sequence["length"], 0, 0, 0, 0))
            start = out.tell()
            written, uncarried = write_sites(out, ts, nodes)
            end = out.tell()
            # Los sitios de ``ts`` son solo los de SNP, indels y estructurales.
            sites = ts.num_sites
            out.seek(header)
            out.write(
                struct.pack("<6Q", index, sequence["length"], sites, uncarried, written, end - start)
            )
            out.seek(end)
            count = sum(len(call["positions"]) for call in sequence["microsatellites"])
            out.write(struct.pack("<QQQ", count, mutations, 0))
            start = out.tell()
            write_tracts(out, sequence, repeats, copies)
            end = out.tell()
            out.seek(start - 8)
            out.write(struct.pack("<Q", end - start))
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
