"""Juez de los microsatélites ligados, lado de msprime (V2-VAL-01, entrega 23).

Guion mínimo propio de las pruebas, **independiente del ayudante y de gps**:
solo lee los ficheros `.trees` con tskit. Cada llamada de `sim_mutations` con
el modelo de microsatélites de msprime queda en la procedencia del `.trees`
con su tasa (un `RateMap`), su semilla y la distribución de la raíz; de ahí
salen las posiciones de los tractos (las de tasa positiva), la tasa de cada
uno, las repeticiones del antepasado (el estado con probabilidad 1 en la
raíz) y el máximo (el número de estados: van de 1 al máximo). El estado de
cada copia en el sitio del tracto es su número de repeticiones; un tracto
sin sitio no mutó y todas las copias llevan las del antepasado.

La copia `k` del individuo `i` (en el orden de los individuos del `.trees`)
es la copia `i · ploidía + k` de gps (V2-FUN-05).

Salida, por cada `<secuencia>.trees` del directorio, en orden de nombre, y
por tracto en orden de posición:

    <nombre>\t<posición base 0>\t<antepasado>\t<máximo>\t<tasa>\t<semilla>\t<repeticiones de cada copia, separadas por comas>

Además, una línea `#mutations <nombre> <cambian> <todas>` con las
mutaciones de los tractos que cambian el número de repeticiones (estado
derivado distinto del de su padre, o del ancestral del sitio si no tiene) y
todas las de los tractos, silenciosas incluidas; una línea
`#masked <nombre> <inicio> <fin>` por tramo de tasa 0 de la
llamada con alelos infinitos (la máscara, V2-SSR-03), y `#site <nombre>
<posición>` por cada sitio que no es de un tracto, para que la prueba
compruebe que ninguno cae en un tracto ni en su ancla (V2-VAL-04).

Uso: python -I repeats.py DIRECTORIO
"""

import json
import sys
from pathlib import Path

import numpy as np
import tskit

INFINITE_ALLELES = "msprime.mutations.InfiniteAlleles"
MICROSATELLITES = "msprime.mutations.MicrosatMutationModel"


def main():
    out = sys.stdout
    for path in sorted(Path(sys.argv[1]).glob("*.trees")):
        ts = tskit.load(path)
        name = path.stem
        samples = set(ts.samples())
        individuals = [ind for ind in ts.individuals() if set(ind.nodes) <= samples]
        nodes = [int(node) for ind in individuals for node in ind.nodes]
        if len(nodes) != ts.num_samples or len(set(nodes)) != len(nodes):
            sys.exit(f"{name}: las copias no son las muestras")
        tracts = {}
        for provenance in ts.provenances():
            parameters = json.loads(provenance.record)["parameters"]
            if parameters.get("command") != "sim_mutations":
                continue
            rate = parameters["rate"]
            if isinstance(rate, dict):
                edges = rate["position"]["__ndarray__"]
                values = rate["rate"]["__ndarray__"]
            else:
                edges, values = [0, ts.sequence_length], [rate]
            model = parameters["model"]["__class__"]
            if model == INFINITE_ALLELES:
                for left, right, value in zip(edges, edges[1:], values):
                    if value == 0:
                        out.write(f"#masked {name} {int(left)} {int(right)}\n")
                continue
            if model != MICROSATELLITES:
                sys.exit(f"{name}: modelo de mutación inesperado {model}")
            root = np.array(parameters["model"]["root_distribution"]["__ndarray__"])
            if np.count_nonzero(root) != 1 or root.max() != 1.0:
                sys.exit(f"{name}: la raíz no es un estado fijo")
            ancestral = int(np.argmax(root)) + 1
            maximum = len(root)
            for left, right, value in zip(edges, edges[1:], values):
                if value <= 0:
                    continue
                if right - left != 1:
                    sys.exit(f"{name}: un tramo de tasa de microsatélite de más de una base")
                position = int(left)
                if position in tracts:
                    sys.exit(f"{name}: la posición {position} en dos llamadas")
                tracts[position] = (ancestral, maximum, value, parameters["random_seed"])
        # Las mutaciones de los tractos que cambian el estado: el derivado
        # distinto del de su padre (o del ancestral del sitio, sin padre).
        changing = total = 0
        for site in ts.sites():
            if int(site.position) not in tracts:
                continue
            by_id = {mutation.id: mutation for mutation in site.mutations}
            for mutation in site.mutations:
                total += 1
                parent = by_id.get(mutation.parent)
                before = parent.derived_state if parent is not None else site.ancestral_state
                changing += mutation.derived_state != before
        out.write(f"#mutations {name} {changing} {total}\n")
        states = {}
        for var in ts.variants(samples=nodes):
            position = int(var.site.position)
            if position in tracts:
                alleles = np.array([int(allele) for allele in var.alleles])
                states[position] = alleles[var.genotypes]
            else:
                out.write(f"#site {name} {position}\n")
        for position in sorted(tracts):
            ancestral, maximum, value, seed = tracts[position]
            per_copy = states.get(position)
            if per_copy is None:
                per_copy = np.full(len(nodes), ancestral)
            out.write(
                f"{name}\t{position}\t{ancestral}\t{maximum}\t{value!r}\t{seed}\t"
                f"{','.join(map(str, per_copy))}\n"
            )


if __name__ == "__main__":
    main()
