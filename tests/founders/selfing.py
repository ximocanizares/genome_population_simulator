"""El juez de msprime de la autofecundación por tramos (entrega 28b, V3-VAL-22).

Guion mínimo propio de las pruebas, **independiente del ayudante y de gps**:
simula con msprime 1.4.5, modelo `fixed_pedigree`, la cadena de
autofecundaciones de cada individuo y escribe sus tramos homocigotos: las
bases en que sus dos copias vienen de la misma copia del antepasado.

El pedigrí de un individuo con T generaciones: una planta fundadora, el
antepasado nacido del último cruce, hace T generaciones, y T plantas, cada una
hija por autofecundación de la anterior (el mismo individuo como padre y
madre). La última es la muestra. Cada individuo, réplica y secuencia es una
simulación aparte, con su semilla.

El mapa se lee aquí, en formato HapMap (cabecera `Chromosome Position(bp)
Rate(cM/Mb) [Map(cM)]`): la fila de la posición `p` da su tasa (cM/Mb por
10⁻⁸) desde la coordenada `p` de msprime hasta la de la fila siguiente, y la
primera fila también desde 0. El intervalo `[a, b)` de msprime son las bases
`a + 1` a `b` (base 1, fin incluido). Dos tramos que se tocan son uno, aunque
vengan de copias distintas del antepasado.

Salida, una línea por individuo, réplica y secuencia, en orden:

    <individuo>\t<réplica>\t<secuencia>\t<inicio>-<fin> <inicio>-<fin> ...

Uso: python -I selfing.py RECOMBINACIÓN SECUENCIAS GENERACIONES RÉPLICAS SEMILLA
  RECOMBINACIÓN: una tasa por base y generación, o la ruta de un mapa
  SECUENCIAS: nombre:longitud,nombre:longitud...
  GENERACIONES: fichero con la T de cada individuo, una por línea
"""

import random
import sys

import msprime


def read_map(path):
    """Las filas del mapa por secuencia: [(posición, tasa por base)]."""
    rows = {}
    with open(path) as handle:
        lines = handle.read().splitlines()
    for line in lines[1:]:
        fields = line.split()
        if fields:
            rows.setdefault(fields[0], []).append((int(fields[1]), float(fields[2]) / 1e8))
    return rows


def recombination(argument, name, length):
    try:
        return float(argument)
    except ValueError:
        pass
    rows = read_map(argument)[name]
    return msprime.RateMap(
        position=[0] + [position for position, _ in rows[1:]] + [length],
        rate=[rate for _, rate in rows],
    )


def pedigree(generations, length):
    builder = msprime.PedigreeBuilder()
    plant = builder.add_individual(time=generations)
    for time in range(generations - 1, -1, -1):
        plant = builder.add_individual(time=time, parents=[plant, plant], is_sample=time == 0)
    return builder.finalise(sequence_length=length), plant


def runs(ts, sample, generations):
    """Los tramos en que los dos nodos de la muestra tienen la misma raíz: la
    copia de una planta en la que se juntan. Si no se juntan, sus raíces son
    las dos copias del antepasado."""
    out = []
    for tree in ts.trees():
        roots = []
        for node in ts.individual(sample).nodes:
            while tree.parent(node) != -1:
                node = tree.parent(node)
            roots.append(node)
        if roots[0] != roots[1]:
            if any(ts.node(root).time != generations for root in roots):
                sys.exit("una raíz que no es del antepasado")
            continue
        left, right = int(tree.interval.left), int(tree.interval.right)
        if out and out[-1][1] == left:
            out[-1][1] = right
        else:
            out.append([left, right])
    return [(left + 1, right) for left, right in out]


def main():
    argument, sequences, path, replicates, seed = sys.argv[1:6]
    with open(path) as handle:
        generations = [int(line) for line in handle.read().split()]
    draw = random.Random(int(seed))
    parsed = [(name, int(length)) for name, length in (s.split(":") for s in sequences.split(","))]
    rates = {name: recombination(argument, name, length) for name, length in parsed}
    out = []
    for individual, t in enumerate(generations):
        for replicate in range(int(replicates)):
            for name, length in parsed:
                found = []
                if t > 0:
                    tables, sample = pedigree(t, length)
                    ts = msprime.sim_ancestry(
                        initial_state=tables,
                        model="fixed_pedigree",
                        recombination_rate=rates[name],
                        random_seed=draw.randrange(1, 2**32 - 1),
                    )
                    found = runs(ts, sample, t)
                text = " ".join(f"{start}-{end}" for start, end in found)
                out.append(f"{individual}\t{replicate}\t{name}\t{text}\n")
    sys.stdout.write("".join(out))


if __name__ == "__main__":
    main()
