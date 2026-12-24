# /// script
# requires-python = "==3.13.12"
# dependencies = [
#     "msprime==1.4.5",
#     "tskit==1.0.4",
#     "demes==0.2.3",
#     "numpy==2.5.5",
# ]
# ///
"""El entorno del ayudante de gps (V2-AYU-01).

uv construye el entorno a partir de esta cabecera y de su bloqueo,
``environment.py.lock``, que fija todas las dependencias con versión y huella.
El bloqueo se regenera, con uv 0.9.30 o posterior, con::

    uv lock --script helper/environment.py

gps ejecuta este guion con ``uv run --locked --script``, que prepara el
entorno (verificando las huellas) y lo ejecuta con él; el guion solo escribe
la ruta de su intérprete, con la que gps lanza ``founders_helper.py`` con
``-I``. Las versiones de esta cabecera deben ser las de ``PINNED`` en
``founders_helper.py`` (lo comprueba una prueba de ``src/helper.rs``).
"""

import sys

sys.stdout.write(sys.executable)
