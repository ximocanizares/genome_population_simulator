"""Secuencias de referencia simuladas directamente con msprime.

Guion propio de las pruebas, independiente del ayudante y de gps.
Simula `--sequences` secuencias independientes con los mismos parámetros por
secuencia que se le piden a gps (una población de tamaño constante, alelos
infinitos, genoma discreto), con semillas que no usa nadie más, y escribe sus
genotipos para que la prueba en Rust calcule sobre ellos **el mismo
estadístico** que sobre la verdad de gps. Como el estadístico se acumula
secuencia a secuencia, basta con muchas secuencias: no hacen falta réplicas
del escenario entero.
Sirve de distribución de referencia a los estadísticos que no tienen una
fórmula fiable (la caída del ligamiento con la distancia).

No es un oráculo circular: lo que se prueba es que gps pasa bien las tasas a
msprime y conserva las copias en la verdad; esta referencia no pasa por gps.

Salida, una línea por sitio:

    <secuencia>\t<posición base 1>\t<alelo de cada copia, una cifra por copia>

con 0 el alelo ancestral y los derivados numerados desde 1 en orden de
aparición; los sitios con más de tres derivados se omiten, como en gps.

Uso: python -I reference.py --ploidy P --individuals N --population-size NE
     --snp-rate MU --recombination-rate R --sequences K --length L
     --seed S
"""

import argparse
import sys

import msprime
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    for key in ["ploidy", "individuals", "sequences", "length", "seed"]:
        ap.add_argument(f"--{key}", type=int, required=True)
    for key in ["population-size", "snp-rate", "recombination-rate"]:
        ap.add_argument(f"--{key}", type=float, required=True)
    a = ap.parse_args()
    out = sys.stdout
    rng = np.random.default_rng(a.seed)
    for sequence in range(a.sequences):
        ancestry, mutations = rng.integers(1, 2**31, size=2)
        ts = msprime.sim_ancestry(
            samples=a.individuals,
            ploidy=a.ploidy,
            population_size=a.population_size,
            sequence_length=a.length,
            recombination_rate=a.recombination_rate,
            discrete_genome=True,
            random_seed=int(ancestry),
        )
        ts = msprime.sim_mutations(
            ts,
            rate=a.snp_rate,
            model=msprime.InfiniteAlleles(),
            discrete_genome=True,
            random_seed=int(mutations),
        )
        for var in ts.variants():
            g = var.genotypes
            derived = [x for x in np.unique(g) if x != 0]
            if not derived or len(derived) > 3:
                continue
            remap = np.zeros(len(var.alleles), dtype=np.uint8)
            for i, x in enumerate(derived):
                remap[x] = i + 1
            digits = (remap[g] + ord("0")).tobytes().decode()
            out.write(f"{sequence}\t{int(var.site.position) + 1}\t{digits}\n")


if __name__ == "__main__":
    main()
