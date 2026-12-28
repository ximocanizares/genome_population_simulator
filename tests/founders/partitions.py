"""Juez de identidad, lado de msprime (V2-VAL-01): lee las genealogías.

Guion mínimo propio de las pruebas, **independiente del ayudante y de
gps**: solo lee los ficheros `.trees` con tskit y escribe, por cada
sitio, qué copias llevan cada alelo derivado. No sabe nada de bases ni de
gps: la comparación con la verdad la hace la prueba en Rust.

La copia `k` del individuo `i` (en el orden de los individuos del `.trees`)
es la copia `i · ploidía + k` de gps (V2-FUN-05); la posición `p` de msprime
se escribe tal cual (base 0) y la prueba la compara con la base `p + 1` de la
verdad (V2-FUN-04).

Salida, por cada `<secuencia>.trees` del directorio, en orden de nombre:

    #sequence <nombre> <longitud> <individuos> <ploidía> <semilla de la genealogía> <semilla de las mutaciones> <demes>
    <nombre>\t<posición base 0>\t<copias del alelo 1>;<copias del alelo 2>...

con las copias de cada alelo en orden creciente y separadas por comas, y los
alelos en el orden de msprime. Un alelo derivado que no lleva ninguna copia
(V2-MUT-04) se escribe vacío, para que la prueba sepa que el caso ocurrió. Las semillas salen de la procedencia que msprime
anota en el `.trees`. `<demes>` es el nombre del deme de cada individuo, en
su orden y separados por comas (entrega 20, V2-FUN-03): con él, la prueba
comprueba que el individuo `i` del `.trees` es de la población a la que gps
asigna su columna `i`. Lo lee de la tabla de nodos y de los metadatos de las
poblaciones que escribe msprime, no del orden de las peticiones.

Con microsatélites (entrega 23), el `.trees` lleva además una llamada de
`sim_mutations` por grupo de tractos, con el modelo de microsatélites de
msprime. La semilla de las mutaciones es la de la llamada con alelos
infinitos, y los sitios de los tractos (las posiciones con tasa en las
llamadas de microsatélites, leídas de la procedencia) no se escriben aquí:
los lee `repeats.py`.

Uso: python -I partitions.py DIRECTORIO
"""

import json
import sys
from pathlib import Path

import numpy as np
import tskit


INFINITE_ALLELES = "msprime.mutations.InfiniteAlleles"
MICROSATELLITES = "msprime.mutations.MicrosatMutationModel"


def records(ts, command: str):
    return [
        json.loads(p.record)["parameters"]
        for p in ts.provenances()
        if json.loads(p.record)["parameters"].get("command") == command
    ]


def seed_of(ts, command: str) -> int:
    found = [
        parameters["random_seed"]
        for parameters in records(ts, command)
        if command != "sim_mutations" or parameters["model"]["__class__"] == INFINITE_ALLELES
    ]
    if len(found) != 1:
        sys.exit(f"{command}: {len(found)} registros de procedencia, se esperaba 1")
    return found[0]


def tract_positions(ts) -> set:
    """Las posiciones con tasa de las llamadas de microsatélites."""
    positions = set()
    for parameters in records(ts, "sim_mutations"):
        if parameters["model"]["__class__"] != MICROSATELLITES:
            continue
        rate = parameters["rate"]
        edges = rate["position"]["__ndarray__"]
        for left, value in zip(edges, rate["rate"]["__ndarray__"]):
            if value > 0:
                positions.add(int(left))
    return positions


def main():
    out = sys.stdout
    for path in sorted(Path(sys.argv[1]).glob("*.trees")):
        ts = tskit.load(path)
        name = path.stem
        samples = set(ts.samples())
        individuals = [ind for ind in ts.individuals() if set(ind.nodes) <= samples]
        ploidy = len(individuals[0].nodes)
        if any(len(ind.nodes) != ploidy for ind in individuals):
            sys.exit(f"{name}: individuos con distinta ploidía")
        copy_of = np.full(ts.num_nodes, -1)
        for i, ind in enumerate(individuals):
            for k, node in enumerate(ind.nodes):
                copy_of[node] = i * ploidy + k
        if len(individuals) * ploidy != ts.num_samples:
            sys.exit(f"{name}: hay muestras fuera de los individuos")
        demes = []
        for ind in individuals:
            populations = {int(ts.node(node).population) for node in ind.nodes}
            if len(populations) != 1:
                sys.exit(f"{name}: un individuo con copias de varias poblaciones")
            demes.append(ts.population(populations.pop()).metadata["name"])
        out.write(
            f"#sequence {name} {int(ts.sequence_length)} {len(individuals)} {ploidy} "
            f"{seed_of(ts, 'sim_ancestry')} {seed_of(ts, 'sim_mutations')} {','.join(demes)}\n"
        )
        copies = copy_of[ts.samples()]
        tracts = tract_positions(ts)
        for var in ts.variants():
            if int(var.site.position) in tracts:
                continue
            sets = []
            for allele in range(1, len(var.alleles)):
                carriers = np.sort(copies[var.genotypes == allele])
                sets.append(",".join(map(str, carriers)))
            out.write(f"{name}\t{int(var.site.position)}\t{';'.join(sets)}\n")


if __name__ == "__main__":
    main()
