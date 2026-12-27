"""Los puntos de corte de las genealogías (entrega 20, V2-VAL-02 y V2-VAL-04).

Guion mínimo propio de las pruebas, **independiente del ayudante y de gps**:
solo lee los ficheros `.trees` con tskit y escribe, por cada uno, las
posiciones donde cambia el árbol, sin el 0 ni el final. Cada corte es la
huella de al menos una recombinación: su densidad por tramo sigue a la tasa
de recombinación del tramo. Las posiciones son de msprime (base 0).

Salida, por cada `<secuencia>.trees` del directorio, en orden de nombre:

    <nombre>\t<longitud>\t<corte> <corte> ...

Uso: python -I breakpoints.py DIRECTORIO
"""

import sys
from pathlib import Path

import tskit


def main():
    for path in sorted(Path(sys.argv[1]).glob("*.trees")):
        ts = tskit.load(path)
        length = int(ts.sequence_length)
        cuts = [str(int(b)) for b in ts.breakpoints() if 0 < b < length]
        sys.stdout.write(f"{path.stem}\t{length}\t{' '.join(cuts)}\n")


if __name__ == "__main__":
    main()
