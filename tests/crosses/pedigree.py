"""El juez de msprime de los cruces (entrega 27, V3-VAL-19).

Guion mínimo propio de las pruebas, **independiente del ayudante y de gps**:
simula con msprime 1.4.5, modelo `fixed_pedigree`, el pedigrí de una RIL por
descendencia de una sola semilla o de un retrocruce de varias generaciones,
con el mismo mapa de recombinación que el cruce de gps, y escribe, por
copia de cada línea y secuencia, dónde cambia el parental (A o B) del que
viene: los bordes «por parental» de la especificación.

El pedigrí: A y B son fundadores; la planta F1 es hija de los dos. En una
RIL hasta la F*g*, cada línea es una planta F2 hija de la F1 por
autofecundación (el mismo individuo como padre y madre) y g − 2
autofecundaciones más; en un BC*n*, cada línea es una cadena de *n* plantas,
cada una hija de A y de la anterior (la primera, de A y de la F1). Las
líneas comparten la F1 y nada más, como en gps. Solo las últimas plantas
son muestras.

El mapa se lee aquí, en formato HapMap (cabecera `Chromosome Position(bp)
Rate(cM/Mb) [Map(cM)]`): la fila de la posición `p` da su tasa (cM/Mb por
10⁻⁸) desde la coordenada `p` de msprime hasta la de la fila siguiente, y la
primera fila también desde 0. Un corte de msprime en la coordenada `x` deja
a la izquierda las bases `0..x` (base 0); es el hueco `x` de gps, cuyo
borde empieza en la base `x + 1` (base 1).

Salida, una línea por línea, copia (el nodo 0 o 1 del individuo) y
secuencia, en orden:

    <línea>\t<copia>\t<secuencia>\t<longitud>\t<borde> <borde> ...

Uso: python -I pedigree.py MAPA SECUENCIAS DISEÑO LÍNEAS SEMILLA
  SECUENCIAS: nombre:longitud,nombre:longitud...
  DISEÑO: ril:G (la generación filial final) o bc:N (los retrocruces)
"""

import sys

import msprime


def read_map(path):
    """Las filas del mapa por secuencia: [(posición, tasa por base)]."""
    rows = {}
    with open(path) as handle:
        lines = handle.read().splitlines()
    for line in lines[1:]:
        fields = line.split()
        if not fields:
            continue
        rows.setdefault(fields[0], []).append((int(fields[1]), float(fields[2]) / 1e8))
    return rows


def rate_map(rows, length):
    """El RateMap de msprime de una secuencia de `length` bases."""
    positions = [0] + [position for position, _ in rows[1:]] + [length]
    rates = [rate for _, rate in rows]
    return msprime.RateMap(position=positions, rate=rates)


def pedigree(design, generations, lines, length):
    """Las tablas del pedigrí y los individuos de las muestras, en orden."""
    top = generations if design == "ril" else generations + 1
    builder = msprime.PedigreeBuilder()
    a = builder.add_individual(time=top)
    b = builder.add_individual(time=top)
    f1 = builder.add_individual(time=top - 1, parents=[a, b])
    samples = []
    for _ in range(lines):
        previous = f1
        if design == "ril":
            # La F2 en top − 2 y las autofecundaciones hasta la F_g en 0.
            for filial in range(2, generations + 1):
                previous = builder.add_individual(
                    time=top - filial,
                    parents=[previous, previous],
                    is_sample=filial == generations,
                )
        else:
            for step in range(1, generations + 1):
                previous = builder.add_individual(
                    time=top - 1 - step,
                    parents=[a, previous],
                    is_sample=step == generations,
                )
        samples.append(previous)
    return builder.finalise(sequence_length=length), samples, {a: "A", b: "B"}


def main():
    path, sequences, design, lines, seed = sys.argv[1:6]
    design, generations = design.split(":")
    generations, lines, seed = int(generations), int(lines), int(seed)
    rows = read_map(path)
    out = []
    for index, item in enumerate(sequences.split(",")):
        name, length = item.split(":")
        length = int(length)
        tables, samples, founders = pedigree(design, generations, lines, length)
        ts = msprime.sim_ancestry(
            initial_state=tables,
            model="fixed_pedigree",
            recombination_rate=rate_map(rows[name], length),
            random_seed=seed + index,
        )
        # El parental de cada nodo fundador.
        label = {}
        for individual, parent in founders.items():
            for node in ts.individual(individual).nodes:
                label[node] = parent
        nodes = [list(ts.individual(i).nodes) for i in samples]
        flat = [node for pair in nodes for node in pair]
        parents = {node: [] for node in flat}
        for tree in ts.trees():
            left = int(tree.interval.left)
            for node in flat:
                root = node
                while tree.parent(root) != -1:
                    root = tree.parent(root)
                parent = label[root]
                trail = parents[node]
                if not trail or trail[-1][1] != parent:
                    trail.append((left, parent))
        for line, pair in enumerate(nodes):
            for copy, node in enumerate(pair):
                borders = " ".join(str(left) for left, _ in parents[node][1:])
                out.append(f"{line}\t{copy}\t{name}\t{length}\t{borders}\n")
    sys.stdout.write("".join(out))


if __name__ == "__main__":
    main()
