# El ayudante de Python: petición, entorno y formato binario

- **Fecha:** 24 de diciembre de 2026 (entrega 19, pieza del ayudante);
  petición 2, con el mapa de recombinación, el 27 de diciembre de 2026
  (entrega 20); petición 3 y binario 2, con la máscara de los tractos y los
  microsatélites ligados, el 27 de diciembre de 2026 (entrega 23).
- **Qué es:** el contrato interno entre gps y el ayudante en Python que
  llama a msprime (V2-AYU-01 a V2-AYU-05 de
  `design/especificaciones-version-2-0.1.md`). **No es una salida del
  programa**: ni el usuario lo ve ni se promete estable entre versiones de
  gps; cambia con la versión de formato.
- **Dónde está el código:** el ayudante en `helper/founders_helper.py`; su
  entorno en `helper/environment.py` y `helper/environment.py.lock`; el lado
  de Rust en `src/helper.rs`. Los tres ficheros de `helper/` van dentro del
  binario de gps (`include_str!`).

## 1. Cómo se lanza

gps crea un directorio de trabajo propio del escenario, escribe en él el
ayudante (`founders_helper.py`) y la petición (`request.json`) y ejecuta,
**con ese directorio como directorio actual**:

```
<python> -I founders_helper.py request.json
```

`-I` deja fuera el directorio actual, el del guion y las variables de
entorno de Python de la búsqueda de módulos (V2-AYU-03).

**Con uv (por omisión, V2-AYU-01).** `<python>` es el intérprete del entorno
que uv construye a partir de `helper/environment.py` (un guion con la
cabecera de dependencias en línea, PEP 723, que solo escribe la ruta de su
intérprete) y de su bloqueo `environment.py.lock`, que fija Python 3.13.12 y
los once paquetes con su versión y la huella SHA-256 de cada fichero
publicado, para todas las plataformas. gps:

1. comprueba `uv --version`; si uv falta o es anterior a la mínima, es un
   error que dice cómo instalarlo o que se dé la clave `python`;
2. copia `environment.py` y su bloqueo a un directorio **estable** del
   usuario, `$XDG_CACHE_HOME/gps/python-<huella>/` (o
   `$HOME/.cache/gps/...`), con `<huella>` los 16 primeros dígitos de la
   BLAKE3 de los dos ficheros. uv nombra el entorno de un guion por su ruta:
   con una ruta por escenario, cada escenario dejaría un entorno nuevo en
   la caché de uv. La copia se escribe con un fichero temporal y un cambio
   de nombre, porque varios gps de un lote pueden hacerlo a la vez;
3. ejecuta, desde ese directorio, `uv run --locked --no-config --quiet
   --script <estable>/environment.py` y lee de su salida la ruta del
   intérprete. La primera vez, uv descarga Python (si no está en el
   sistema) y los paquetes, **verificando las huellas**; después solo
   comprueba el entorno, sin red. `--locked` hace además que un bloqueo que
   no corresponda a la cabecera sea un error.

Las órdenes de uv se lanzan sin `VIRTUAL_ENV`, para que un entorno activo
del usuario no interfiera. No se usa `uv python find --script`: con
`UV_PYTHON_PREFERENCE=only-managed` devuelve el Python base, sin los
paquetes, en vez del del entorno.

**Versión mínima de uv: 0.9.30.** Medido el 24/12/2026 con las versiones
publicadas en PyPI, instaladas aparte (no se tocó el uv del sistema):

| Qué hace falta | Desde |
|---|---|
| Bloqueo de un guion que rechaza una huella falsa | 0.6.10 o antes |
| Descargar CPython 3.13.12 si el sistema no lo tiene | **0.9.30** (0.9.29 no lo conoce) |
| `uv run --with-requirements` comprueba huellas | **Ninguna** (ni la 0.14.0): por eso no se usa |

uv 0.4.19 no sirve: no tiene bloqueo de guiones, `uv run
--with-requirements` instala sin mirar las huellas, y la única Python 3.13
que sabe descargar es la 3.13.0rc3. Con uv 0.9.30 y nada en caché, la
primera ejecución tarda unos 6 s y deja 73 MB en la caché de uv y 103 MB de
Python; las siguientes, unas centésimas de segundo antes de arrancar
Python.

**Con la clave `python` (V2-AYU-02).** `<python>` es el intérprete dado; uv
no interviene. El ayudante comprueba las versiones de msprime, tskit, demes
y numpy antes de importarlos: si falta alguno, sale con error; si alguno no
es el fijado, lo avisa en `stderr` y sigue.

**Lo que escribe en `stderr`.** Los avisos (versiones distintas, avisos de
msprime o demes). Los suyos empiezan por `aviso: `. Si el ayudante termina
bien, gps reenvía a su propio `stderr` **cada línea no vacía** como un aviso
de gps: con el prefijo `gps: aviso: ` en lugar del `aviso: ` del ayudante si
la línea lo trae (`aviso: numpy 9.9.9 en vez de…` sale como `gps: aviso:
numpy 9.9.9 en vez de…`), y delante de la línea tal cual si no (un aviso de
Python de varias líneas sale con el prefijo en cada una). Así `gps batch`,
que solo reenvía las líneas `gps: aviso: ` de cada escenario, las reenvía
con el id del escenario. Si termina mal, su `stderr` va tal cual en el
mensaje de error (V2-AYU-05), y la columna `error` de `batch.tsv` deja fuera
sus líneas de aviso, para que no tapen el error (entrega 20).

**Códigos de salida.** 0, bien; 2, un error previsto (petición inválida,
modelo demes inválido, paquete ausente), con un mensaje en castellano en
`stderr`; cualquier otro, un error imprevisto (Python escribe la traza).
gps trata igual todo código distinto de 0, y distingue la muerte por señal
sin mensaje (por ejemplo, por falta de memoria).

## 2. La petición (`request.json`)

Un objeto JSON en UTF-8. Una clave desconocida o ausente es un error del
ayudante.

| Clave | Tipo | Qué es |
|---|---|---|
| `format` | entero | Versión de la petición: **3** (la 1, de la entrega 19, no tenía el mapa de recombinación; la 2, de la entrega 20, no tenía la máscara ni los microsatélites) |
| `model` | cadena | El modelo demes **ya rellenado** (V2-FUN-06), como texto YAML |
| `ploidy` | entero, 1 a 10 | La ploidía (V2-FUN-05) |
| `samples` | lista de `{deme, individuals}` | Los demes muestreados en el presente y cuántos individuos de cada uno, en el orden de los individuos de gps. Uno por población del escenario, en su orden (V2-FUN-03; en la entrega 19, solo uno) |
| `mutation_rate` | número > 0 | La tasa total que recibe msprime, por base y generación (en la 19, `snp_rate`; desde la 22, la suma de V2-CON-01) |
| `recombination_rate` | número ≥ 0, o `null` | Tasa uniforme por base y generación (V2-REC-01); `null` si la recombinación la da un mapa, en cada secuencia |
| `expansion_bias` | número en (0, 1), o `null` | El sesgo de expansión `u` del modelo de microsatélites (`[microsatellites] expansion_bias`, V2-SSR-02); `null` sin `[microsatellites]`. Obligatorio si alguna secuencia lleva llamadas de microsatélites |
| `sequences` | lista | Una por secuencia de la referencia, en su orden |
| `output` | cadena | Ruta del binario que escribe el ayudante |

Cada elemento de `sequences`:

| Clave | Tipo | Qué es |
|---|---|---|
| `id` | cadena | Identificador de la secuencia (solo para los mensajes) |
| `length` | entero ≥ 1 | Longitud en bases |
| `ancestry_seed` | entero, 1 a 2³² − 1 | Semilla de `sim_ancestry` |
| `mutation_seed` | entero, 1 a 2³² − 1 | Semilla de `sim_mutations` |
| `trees` | cadena o `null` | Si no es `null`, ruta donde escribir el `.trees` de la secuencia (V2-SAL-02); su directorio debe existir |
| `recombination_map` | objeto o `null` | Los tramos del mapa de recombinación de la secuencia (V2-REC-02), o `null` con `recombination_rate` |
| `masked` | lista de `[inicio, fin]` | Los tramos donde la tasa de SNP, *indels* y estructurales es 0 (V2-SSR-03), en coordenadas de msprime, `fin` excluido; vacía sin microsatélites |
| `microsatellites` | lista | Las llamadas de microsatélites de la secuencia (V2-SSR-02), en el orden en que se hacen; vacía sin microsatélites |

**La máscara (V2-SSR-03).** gps pone un tramo por tracto de microsatélite
de la referencia, de su base de anclaje a su última base: `[inicio − 1,
fin)` con `inicio` la primera base del tracto en base 0 (la base de anclaje
es la anterior, F1-SSR-01). Dos tractos cuyos tramos se tocan o se solapan
van en un solo tramo. Los tramos van ordenados, no se tocan entre sí y caen
dentro de la secuencia (`0 ≤ inicio < fin ≤ length`).

**Cada llamada de microsatélites** es un objeto con estas cuatro claves:

| Clave | Tipo | Qué es |
|---|---|---|
| `seed` | entero, 1 a 2³² − 1 | Semilla de su `sim_mutations` |
| `ancestral` | entero ≥ 1 | Repeticiones del antepasado: las de la tirada pura más larga del tracto en la referencia (V2-SSR-02) |
| `maximum` | entero ≥ 2, ≥ `ancestral` | El estado más alto: las repeticiones de la tirada con las que el tracto entero llega a `max_units` unidades |
| `tracts` | lista no vacía de `[posición, tasa]` | Los tractos del grupo: la posición de su primera base (base 0), creciente, y su tasa por generación, `microsatellite_rate` × las repeticiones del tracto entero (longitud / periodo, con fracción), número finito > 0 |

gps agrupa en una llamada los tractos con las mismas `ancestral` y
`maximum` (V2-ESC-05), y ordena las llamadas por ese par, de menor a mayor.
Cada posición de tracto cae dentro de un tramo de `masked` y no aparece en
dos llamadas. La tirada puede subir de 1 a `maximum`: es la cota de la
versión 1, que no deja contraer una tirada de una repetición ni expandir si
el tracto pasaría de `max_units`. Como un tracto detectado empieza con
dos copias de su motivo, `maximum` es siempre 2 o más (el ayudante rechaza
una llamada con menos). gps no manda los tractos que toca lo suministrado
(V2-SSR-04): siguen la regla de la versión 1.

**Con autofecundación** (entrega 21, V2-AUT-01, V2-REC-04), la petición no
cambia: `recombination_rate` y cada tasa de `recombination_map` llegan ya
multiplicadas por 1 − F. El ayudante no sabe de autofecundación: las
generaciones de cada individuo (V3-AUT-01, que sustituye al retoque de
V2-AUT-02) las aplica gps al leer el binario.

**La recombinación, exactamente de una forma.** O `recombination_rate` es
un número y todas las secuencias llevan `recombination_map: null`, o
`recombination_rate` es `null` y todas llevan un objeto
`{"positions": [...], "rates": [...]}`, con solo esas dos claves:

- `positions`: enteros, el inicio de cada tramo en coordenadas de msprime
  (base 0); empieza en 0, crece estrictamente y es menor que `length`;
- `rates`: una tasa por posición, por base y generación, número finito
  ≥ 0. La tasa de un tramo vale hasta la posición siguiente; **la del
  último, hasta el final de la secuencia** (`length`).

gps lee el mapa HapMap del usuario, lo comprueba y hace esta conversión
(V2-REC-02): pasa las tasas de cM/Mb a por base (× 10⁻⁸) y, si la primera
fila de una secuencia no está en la posición 0, lleva esa fila a la 0 (el
tramo anterior se rellena con su tasa, V2-REC-03). El ayudante no lee el
fichero del mapa ni usa `msprime.RateMap.read_hapmap`. Una forma que no
cumpla lo anterior es un error del ayudante (código 2), aunque gps no la
escribe nunca.

Los números de coma flotante los escribe gps con la forma decimal más corta
que se relee igual, y Python los lee al mismo valor.

**Las semillas (V2-LOT-02).** gps las deriva de la semilla raíz con el
ámbito `founders_msprime` y dos componentes: el identificador de la
secuencia y la etapa (`ancestry`, `mutations`; desde la entrega 23, la
de cada llamada de microsatélites, `microsatellites_<ancestral>_<maximum>`,
que nombra el grupo por su identidad y no por su orden). Cada semilla es un entero uniforme de 1 a
2³² − 1. Como la identidad de la secuencia es un componente, añadir una
secuencia no cambia las semillas de las demás.

## 3. Qué hace el ayudante, por secuencia

1. Lee el modelo con `demes.loads` y comprueba: que ningún deme tenga una
   `selfing_rate` distinta de cero (error que remite a `[founders]
   selfing`, V2-FUN-02); que cada deme de `samples` exista en el modelo y en
   el presente, con `end_time` 0 (V2-FUN-03). Después,
   `msprime.Demography.from_demes`. Un modelo inválido es un error que
   repite el mensaje de demes o msprime.
2. `msprime.sim_ancestry` con un `SampleSet` por elemento de `samples` (en
   tiempo 0 y con la ploidía), la longitud, la recombinación y
   `ancestry_seed`, sobre genoma discreto. La recombinación es
   `recombination_rate` o, con mapa,
   `msprime.RateMap(position=positions + [length], rate=rates)`: los
   tramos de la secuencia con su final en la longitud. Con un solo tramo
   en la posición 0, msprime simula lo mismo que con esa tasa uniforme
   (las mismas tablas con la misma semilla, comprobado con msprime 1.4.5),
   y admite tramos de tasa 0.
3. `msprime.sim_mutations` con `mutation_rate`, `msprime.InfiniteAlleles()`,
   genoma discreto y `mutation_seed` (V2-MUT-01). Si `masked` no está vacía,
   la tasa es un `msprime.RateMap` que vale `mutation_rate` fuera de los
   tramos y 0 dentro (V2-SSR-03); si está vacía, el número tal cual, como
   en la petición 2 (las mismas tablas con la misma semilla).
4. Una llamada de `msprime.sim_mutations` por elemento de
   `microsatellites`, en su orden, **sobre la genealogía sin mutaciones**
   (la del punto 2, sin `keep`), con genoma discreto, la semilla de la
   llamada, una tasa
   `RateMap` que vale la del tracto en la base de su posición y 0 en el
   resto, y el modelo `msprime.MicrosatMutationModel(s=0, u=expansion_bias,
   v=0, p=1, m=1, lo=1, hi=maximum)`, con la distribución de la raíz
   concentrada en `ancestral`: un paso por mutación, hacia arriba con
   probabilidad `u` (V2-SSR-02). msprime divide las tasas del modelo por la
   mayor suma de fila, `M`: con un estado interior (`maximum` ≥ 3), `M = 1`,
   y en los bordes la mutación que cruzaría el límite es silenciosa (queda
   como mutación en el `.trees`, con el mismo estado). Con dos estados
   (`maximum` = 2) no hay estado interior y `M = max(u, 1 − u)`: el
   ayudante multiplica la tasa por `M`, para que subir ocurra a `tasa · u`
   y bajar a `tasa · (1 − u)`. msprime no admite `u` igual a 0 ni a 1, ni
   `maximum` = 1. De cada llamada se leen los estados de sus tractos (punto
   8) y se suelta. Hasta la revisión de la entrega 23 las llamadas se
   encadenaban con `keep=True` sobre la genealogía con las mutaciones
   anteriores; cada una copiaba las de todas las anteriores y, en
   genealogías grandes, la memoria se doblaba. Las mutaciones son las
   mismas (la tasa de una llamada es 0 fuera de sus tractos, donde no hay
   otras): la verdad sale idéntica byte a byte. La matriz de transición de
   cada modelo (mismo sesgo y máximo) se construye una sola vez: msprime la
   hace con bucles de Python, y con miles de estados tarda segundos.
5. Si se pide, escribe el `.trees` (`ts.dump`), con las mutaciones,
   también las de los microsatélites: los sitios y las mutaciones de cada
   llamada se añaden a las tablas del punto 3, se ordenan, se recalculan
   los padres de las mutaciones y se añade la procedencia de cada llamada,
   en su orden. Sin microsatélites, el `.trees` del punto 3 tal cual. La
   procedencia de cada
   `sim_mutations` guarda su tasa, su semilla y su modelo; de ahí lee las
   pruebas sus tractos (`tests/founders/repeats.py`).
6. Recorre los sitios del punto 3 con `ts.variants` (los de los tractos
   van aparte, punto 8), con los nodos de las copias en el
   orden de los individuos y, dentro de cada uno, de sus copias: la copia
   `k` (desde 0) del individuo `i` (desde 0) es la columna `i · ploidía +
   k`, la misma numeración que usa gps para las copias del escenario.
7. En cada sitio, numera de nuevo los alelos derivados que **lleva alguna
   copia**, de 1 a *k*, en el orden de tskit (el de las mutaciones del
   sitio); el 0 es el ancestral. Un alelo derivado que no lleva ninguna
   copia (V2-MUT-04) no se escribe y se cuenta; un sitio sin ningún alelo
   derivado llevado no se escribe (con alelos infinitos no ocurre: queda
   como diferencia entre los sitios de msprime y los escritos).
8. En cada tracto, el estado de cada copia en su sitio es su número de
   repeticiones de la tirada; un tracto sin sitio no mutó y todas las copias
   llevan `ancestral`.

El ayudante **no** pone bases, no descarta sitios por motivo de gps
(V2-MUT-03) ni convierte alelos: eso es de gps.

## 4. El binario

Todo en *little-endian*. `C` es el número de copias (individuos ×
ploidía).

**Cabecera:**

| Tamaño | Qué es |
|---|---|
| 8 bytes | `GPSFOUND` (ASCII) |
| u32 | Versión de formato: **2** (la 1, hasta la entrega 22, no tenía la sección de los tractos) |
| u32 | Ploidía |
| u64 | Copias `C` |
| u64 | Secuencias `N` |
| u32 | Longitud `V` del bloque de versiones |
| `V` bytes | Objeto JSON en UTF-8 con las versiones del entorno: `python`, `msprime`, `tskit`, `demes`, `numpy` (cadenas) |

**Un bloque por secuencia**, `N` bloques en el orden de la petición:

| Tamaño | Qué es |
|---|---|
| 4 bytes | `GSEQ` (ASCII) |
| u64 | Índice de la secuencia en la petición (desde 0) |
| u64 | Longitud en bases |
| u64 | Sitios de msprime fuera de los tractos (`ts.num_sites` menos los de los tractos) |
| u64 | Alelos derivados que no lleva ninguna copia (V2-MUT-04) |
| u64 | Sitios escritos `S` |
| u64 | Bytes `P` de los sitios que siguen |
| `P` bytes | Los `S` sitios |
| u64 | Tractos `T`: los de todas las llamadas de la secuencia |
| u64 | Mutaciones de msprime en los tractos que cambian el número de repeticiones: las de estado derivado distinto del de su padre (el derivado de la mutación padre o, sin ella, el ancestral del sitio); las silenciosas de los bordes no cuentan |
| u64 | Bytes `Q` de los tractos que siguen |
| `Q` bytes | Los `T` tractos, llamada a llamada en el orden de la petición y, dentro de cada una, en el de sus posiciones |

**Cada sitio:**

| Tamaño | Qué es |
|---|---|
| u64 | Posición `p` de msprime (base 0); en gps, la base `p + 1` (V2-FUN-04) |
| u32 | Alelos derivados `k`, de 1 a 65 535 |
| según `k` | Alelo de cada copia |

El alelo de cada copia, según `k`:

- **`k = 1`** (el caso de casi todos los sitios): un bit por copia,
  `⌈C / 8⌉` bytes; el bit `c mod 8` (empezando por el menos significativo)
  del byte `⌊c / 8⌋` vale 1 si la copia `c` lleva el derivado. Los bits de
  relleno del último byte valen 0.
- **`2 ≤ k ≤ 255`:** un byte por copia, con el índice del alelo (0 a `k`).
- **`k ≥ 256`:** dos bytes (u16) por copia.

**Cada tracto:**

| Tamaño | Qué es |
|---|---|
| u32 | Valores distintos `n` (≥ 1) |
| `n` × u32 | Los valores, las repeticiones de la tirada, de menor a mayor, de 1 a `maximum` |
| según `n` | La casilla de cada copia, el índice de su valor (0 a `n` − 1) |

Con `n = 1` no sigue nada (todas las copias llevan el único valor); con
`2 ≤ n ≤ 256`, un byte por copia; con `n > 256`, dos bytes (u16) por copia.

**Final:** 8 bytes `GPSFEND!` (ASCII), y nada más.

El lector puede leer una secuencia, entregarla y pasar a la siguiente sin
cargar el resto: la memoria la marca la secuencia mayor. Con `P` puede
saltar un bloque sin interpretarlo.

## 5. Errores que detecta el lector

`src/helper.rs` lee el binario contra la petición y da un error, que nombra
el fichero, si:

- la marca inicial no es `GPSFOUND`, o la versión del binario no es 2
  (la del binario y la de la petición son independientes: la petición 2
  no cambió el binario; la 3 llegó con el binario 2);
- la ploidía, las copias o el número de secuencias no son los de la
  petición;
- el bloque de versiones no es un JSON con las cinco cadenas;
- **el fichero se acaba antes de tiempo** (truncado) en cualquier campo;
- un bloque no empieza por `GSEQ`, o su índice o su longitud no son los de
  la petición;
- dentro de un bloque: una posición que no crece o que no es menor que la
  longitud; `k = 0`; un alelo mayor que `k`; un alelo de 1 a `k` que no
  lleva ninguna copia; un bit de relleno a 1; los sitios no ocupan
  exactamente `P` bytes, o no son `S`; los sitios escritos son más que los
  de msprime;
- en los tractos: `T` no es el número de tractos de las llamadas de la
  petición; un tracto sin valores, con valores que no crecen o fuera de 1
  a `maximum`, con una casilla que no corresponde a ningún valor o con un
  valor que no lleva ninguna copia; los tractos no ocupan exactamente `Q`
  bytes;
- falta la marca final `GPSFEND!` o hay bytes detrás.

Además, al leer cada secuencia, gps trata como un defecto interno un sitio
de alelos infinitos que caiga en un tramo de `masked` (V2-VAL-04).

## 6. Reproducibilidad

Con la misma petición (modelo, tasas, semillas) y las mismas versiones del
entorno en la misma plataforma, el binario es idéntico byte a byte. El
`.trees` no (tskit anota fecha e identificador único, V2-LOT-01).
