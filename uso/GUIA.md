# Guía de uso de `gps`

`gps` simula poblaciones de genomas pequeños con su verdad conocida (hasta
1 Mb sin fundadores; con fundadores, decenas de Mb: sección 6): una referencia, un VCF faseado con todas las variantes de cada
individuo y, si se piden, lecturas Illumina pareadas. Sirve para generar
cientos o miles de escenarios con los que probar llamadores de variantes.
Desde la versión 2 los individuos pueden salir también de una **historia
demográfica** simulada con msprime, con desequilibrio de ligamiento y
poblaciones emparentadas (`[founders]`, sección 4.1). Las novedades desde la
versión 0.7.0 están en `uso/CAMBIOS.md`.

Esta guía es para quien usa el programa sin conocer su código, en particular
un agente que atiende a un genetista. Trabaja **fuera** del repositorio: su
`CLAUDE.md` es política de desarrollo y no se aplica al uso. Aquí, `REPO` es
la ruta del repositorio y `gps` es
`REPO/target/x86_64-unknown-linux-gnu/release/gps`. Los ejemplos de
`REPO/benchmarks/` y el banco de medidas solo están en el repositorio: con
una copia de `uso/` y el binario, parte de `uso/referencia.toml` y de
`uso/lote/`.

## 1. Qué hace y qué no hace

Hace, en cada escenario: una **referencia** simulada o suministrada
(FASTA; la N se conserva); **SNP e *indels* de 1 a 49 pb** compartidos por la
población, generados con un espectro de frecuencias o suministrados;
**individuos** en una o varias poblaciones, de ploidía 1 a 10, con
Hardy-Weinberg, endogamia F (por población o por individuo) y tramos de
homocigosis, sorteados o dados en una lista (estos dos, solo diploides); **microsatélites** de motivo de 1 a
6 pb, detectados en la referencia (y plantados si es simulada), con alelos
por deslizamiento (con fundadores, por mutación en la genealogía); **estructurales** de 50 pb o más por copia (deleciones,
inserciones, duplicaciones en tándem y dispersas, con divergencia y
orientación invertida, e inversiones; cada uno lo lleva una sola copia de
un solo individuo: no segregan en la población, salvo los que nacen de los
fundadores, sección 4.1); **variantes privadas** de un
individuo y unos pocos portadores; y **lecturas** pareadas 2 × 150 pb con
los errores y calidades de un perfil HiSeq X, con tartamudeo, PCR,
quimeras, salto de índice y contaminación (al azar o con un donante
indicado por receptor) opcionales.

Con **fundadores generados con msprime** (`[founders]`)
los SNP que comparte la población salen de una genealogía: hay
desequilibrio de ligamiento dentro de cada secuencia, poblaciones que se
separan, cambian de tamaño y migran, y autofecundación. También pueden
salir de ella *indels*, estructurales (deleciones e inserciones) y alelos de
microsatélite ligados a los SNP. Sin `[founders]`
cada sitio se sortea por separado y no hay
ligamiento.

No hace: BAM ni CRAM (solo FASTQ), lecturas largas o de un solo extremo,
varias bibliotecas por escenario, genomas grandes, selección natural,
conversión génica, pedigríes, translocaciones, estimación previa de
recursos ni interfaz gráfica. Con fundadores no hay duplicaciones ni
inversiones ligadas (sección 7). Tampoco se puede releer una verdad con estructurales como entrada.

Los **cruces** (`[[crosses]]`, versión 3) están en pruebas desde la
3.0.0-alfa.1, con la F1 y la F2; esta guía tendrá su sección en la 3.0.0.
Mientras tanto, el ejemplo que se ejecuta es `uso/cruces.toml`, las claves
están comentadas en `uso/referencia.toml` y las novedades, en
`uso/CAMBIOS.md`.

## 2. Instalación

Linux (o WSL) con `git`, `curl` y un enlazador de C (`build-essential` en
Debian o Ubuntu):

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh   # Rust
cd REPO && cargo build --release --locked --target x86_64-unknown-linux-gnu
```

`rust-toolchain.toml` fija Rust 1.97.1 y `rustup` lo descarga solo. El
binario queda en `REPO/target/x86_64-unknown-linux-gnu/release/gps`;
`gps --version` da la versión (`gps 2.0.2`) y `gps --help` resume
órdenes, salida y nombre de lectura. Para ejecutarlo no hace falta nada más,
**salvo con `[founders]`**, que necesita uv 0.9.30 o posterior y, la primera
vez, red (sección 4.1). `bcftools` y `tabix` 1.24 solo sirven para
**comprobar** la salida.

## 3. El ciclo de trabajo

### 3.1. Un escenario

1. Escribe un TOML partiendo de `REPO/uso/referencia.toml` o de un ejemplo
   (sección 4). La semilla es obligatoria: `seed` en el TOML o `--seed`.
2. `gps run escenario.toml --output salida` (`salida` no debe existir). Al
   terminar imprime `gps: escenario terminado: N registros en la verdad, M
   parejas de lecturas`.
3. Lee `salida/scenario.json`: comprueba que lo realizado es lo pedido y
   busca ahí las cifras (sección 5.4).

Opciones: `--threads N` (por omisión, todos los núcleos; de 1 a 1024),
`--seed <64 hex>` (manda sobre la del TOML), `--no-reads` (ignora `[reads]`)
y `--config-base <dir>` (desde dónde se resuelven las rutas del TOML; por
omisión, su directorio). Misma configuración, semilla y versión dan los
mismos bytes con cualquier número de hilos.

**Los mismos individuos con otra secuenciación:** repite la configuración y
la semilla cambiando solo `[reads]` (cobertura, longitud, errores,
calidades, PCR, quimeras, salto, contaminación). La referencia, la verdad y
los haplotipos salen idénticos byte a byte; solo cambian las lecturas y
`scenario.json`.

Mientras trabaja, `gps run` escribe en un temporal junto a la salida,
`salida.<marca>.gps-partial`, y solo al terminar lo renombra a `salida`. Dos
`gps run` sobre la misma `--output` no se mezclan: el primero que termina se
queda la salida y el otro falla con «apareció mientras se trabajaba» sin
dejar nada. Si matas un `gps run` (`kill -9`, falta de memoria), puede
quedar su temporal: bórralo.

### 3.2. Un lote

Una **plantilla** TOML con huecos `{{nombre}}` y una **tabla** TSV con la
columna `scenario_id` y una columna por hueco. Cada fila rellena la
plantilla con el texto de sus celdas, tal cual (una cadena lleva sus
comillas en la celda). Ejemplo en `REPO/uso/lote/`:

```bash
gps batch REPO/uso/lote/plantilla.toml REPO/uso/lote/tabla.tsv --output lote \
    --seed 0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef --jobs 8
```

- Cada escenario queda en `lote/<scenario_id>/` y el resumen en
  `lote/batch.tsv`. La semilla de cada uno sale de `--seed` (obligatoria) y
  de su `scenario_id`; la `seed` de la plantilla no cuenta (el lote lo avisa).
- `--jobs N`: escenarios a la vez (por omisión, los núcleos); `--threads`:
  hilos de cada uno (por omisión, 1); los dos, de 1 a 1024; `--no-reads`:
  sin lecturas.
- Antes de lanzar nada, rellena y valida la configuración de **todas** las
  filas. Los ficheros de entrada (FASTA, listas, variantes) no se abren
  hasta ejecutar cada fila: uno que no existe deja esa fila `failed`, y el
  lote sigue con las demás.
- Los avisos de cada escenario (los de tamaño grande, por ejemplo) salen
  por el `stderr` del lote con su id, `gps: aviso en el escenario <id>: …`,
  una vez por ejecución; un escenario saltado al reanudar no avisa.
- **Se reanuda** relanzando la misma orden: salta lo `complete` que no ha
  cambiado y rehace el resto; añadir filas solo ejecuta las nuevas.
  Recompilar `gps` rehace el lote entero. «Sin cambiar» mira la
  configuración rellenada, la semilla, `--no-reads`, el programa y los
  ficheros de entrada. De la salida solo mira que `lote/<id>/` exista: si
  borras sus lecturas (a mano o con `--after`) se sigue saltando y `bytes`
  no se actualiza. Para rehacer un escenario, borra su directorio entero. Si
  `--after` se lleva el directorio a otro sitio, el escenario se rehará al
  relanzar.
- `--after '<orden>'`: se ejecuta con `sh -c` al terminar cada escenario,
  desde el directorio donde se lanzó el lote, con `GPS_SCENARIO_ID`,
  `GPS_SEED` y `GPS_SCENARIO_DIR` (ruta absoluta y provisional del
  escenario: úsala en la orden, no la guardes). Si falla, el escenario queda
  `failed` y el lote sigue (y al final sale con código 1). Ejemplo:
  `--after 'mi_llamador.sh "$GPS_SCENARIO_DIR" && rm -r "$GPS_SCENARIO_DIR/reads"'`.
- Repetir un escenario con `gps run`: `gps run lote/.configs/<id>.toml
  --seed <su seed de batch.tsv> --config-base <directorio de la plantilla>
  --output otra` da la misma verdad.
- Además de los escenarios y `batch.tsv`, el lote deja `lote/.configs/`
  (la configuración rellenada de cada fila), `lote/batch.lock` (vacío;
  impide dos lotes a la vez sobre la misma salida) y `lote/.work/` (vacío
  al terminar; tras un corte guarda escenarios a medias, que la reanudación
  limpia).

**Activar o quitar una sección según la fila.** Una celda puede ser una
línea entera de TOML, y una subsección puede escribirse en línea
(`stutter = { … }` dentro de `[reads]` equivale a `[reads.stutter]`). Con un
hueco `{{pcr}}` en una línea propia dentro de `[reads]`:

```
scenario_id	cobertura	pcr
con-pcr	10	pcr = { duplicate_fraction = 0.1, cycles = 10, efficiency = 0.9 }
sin-pcr	40	# sin PCR
```

No hay escape: toda `{{` abre un hueco, también dentro de un comentario.

## 4. La configuración

Referencia completa: **`REPO/uso/referencia.toml`**, con todas las claves,
su valor por omisión y sus límites; es además un escenario válido. Ejemplos
en `REPO/benchmarks/funcion-1/nuevo/`: `r0.toml` (100 kb, 50 individuos,
microsatélites, tartamudeo y PCR), `r1.toml` (1 Mb, 100 individuos, 30×),
`r2.toml` (1000 individuos, sin lecturas) y `r1-completo.toml` (R1 con todo
activado). Lote: `REPO/uso/lote/`.

Una clave desconocida es un error (nada se ignora); una sección opcional
ausente no tiene efecto; las rutas relativas se resuelven desde el
directorio del TOML; las posiciones van en base 1.

| Sección | Para qué |
|---|---|
| `seed`, `ploidy` | Semilla (64 cifras hexadecimales) y copias por individuo |
| `[founders]` | Fundadores generados con msprime a partir de una historia demográfica (sección 4.1). Cambia lo que admiten `[snvs]`, `[[populations]]`, `[roh]` y `[microsatellites]` |
| `[reference]` | Referencia simulada (`composition`, `sequences`, que suman como mucho 10⁸ bases) o suministrada (`fasta`, sin comprimir). Por encima de 10 Mb, simulada o suministrada, `gps run` avisa y simula igual: el tiempo y el disco crecen en proporción a la longitud (10 Mb con 100 individuos a 30× y 8 hilos: unos 4 min y 22 GB) |
| `[snvs]` | SNV compartidos: generados (`snps`, `snp_mean` o `snp_density`; ídem `indels`; perfil; `[[snvs.regions]]`) y suministrados (`tsv`, `vcf`, `genotypes`, `changes`). `snp_density` e `indel_density` van **por base elegible**, no por base de la referencia: A, C, G o T, con peso positivo según las regiones y fuera de lo suministrado; para un *indel*, además, ni la última base de la secuencia ni un microsatélite ni la base anterior a uno |
| `[[populations]]` | `id`, `size` o `individual_ids`, `inbreeding`, `individual_inbreeding` (la F propia de cada individuo, que sustituye a `inbreeding`; ver abajo), `frequencies` (obligatoria con SNV generados); como mucho 100 000 individuos en el escenario. Por encima de 1000, `gps run` avisa y simula igual: el tiempo y el disco crecen en proporción a los individuos (1000 en 1 Mb a 30× y 8 hilos: unos 4 min y 22 GB; 10 000, unos 70 min y 220 GB) |
| `[microsatellites]` | Detección y deslizamiento (`mean_steps`); `[[microsatellites.planted]]` planta motivos en la referencia simulada. Con `[founders]` no se da `mean_steps` y los alelos salen de la genealogía (sección 4.1, «Microsatélites ligados»). El número de tractos plantados se redondea **en cada secuencia** (`⌊D × L / 10⁶ + ½⌋`, con `D` la suma de los `per_mb`): con muchas secuencias cortas, lo plantado se aleja de lo pedido (100 secuencias de 1 kb a 400 por Mb no plantan ninguno; a 600, 100). Lo realizado sale en `counts.microsatellites.planted`. Orientación: R0 planta 620 por Mb (`A` 330, `AC` 120, `AG` y `AT` 60 cada uno, `AAT` 30 y `AAG` 20). `write_tracts = true` escribe la lista de los tractos detectados y su destino (sección 5.6) |
| `[reads]` | Lecturas: `coverage` (obligatoria y sin tope; si cobertura × longitud de la referencia × individuos pasa de 3·10¹⁰ bases, diez veces R1, `gps run` avisa y simula igual, ver la sección 6), longitud, inserto (`insert_mean` e `insert_sd` de un normal **redondeado a enteros y truncado** a `[insert_min, insert_max]`, en el que cada longitud pesa además por las posiciones donde cabe en el haplotipo: en secuencias de pocos cientos de bases sale más corto, unas `σ² / (S − μ)` bases en una de `S`, 2,7 con 500 pb y el inserto por omisión; una media fuera de los límites o cerca de un borde se recorta; si la media esperada se aleja más de un 1 % de `insert_mean`, `gps run` avisa, sección 6; si ninguna longitud con peso cabe en ninguna secuencia, no sale ninguna pareja y también avisa). La profundidad media es la pedida, pero con muchas secuencias cortas el interior de cada una queda por encima y sus extremos por debajo (sección 5.3); `errors`, `quality_read_sd` y `quality_base_sd` (dispersión de las calidades por lectura y por base, cada una 0 o de 0,01 a 10; se escriben en los siete niveles de un HiSeq X y el error medio de cada ciclo es el de la curva del perfil; con las dos en 0, la curva fija) |
| `[reads.stutter]` | Tartamudeo; exige `[microsatellites]`. Sin él no hay tartamudeo, tampoco con PCR. `rates` es el **techo** de una curva por longitud del tracto, no la fracción de moléculas que tartamudean (ver abajo). `write_events = true` escribe qué tartamudeó cada pareja (sección 5.3) |
| `[reads.pcr]` | Duplicados y tartamudeo clonal (`duplicate_fraction`, `cycles`, `efficiency`; opcionales, `early_cycles`, `gc_curve` y `homopolymer_pcr_fold`). `duplicate_fraction` es la fracción **esperada de una biblioteca homogénea**, no la que sale: con `early_cycles` mayor que 0 (3 por omisión) y `efficiency` menor que 1, las familias salen desiguales y la realizada queda **por encima** (con eficiencia 0,9, de un 4 % a un 6 % más con fracciones de 0,02 a 0,3: 0,1 pedido da 0,104; con 0,5, 0,122); `gc_curve` no neutra la **baja**. Los dos efectos se suman: con los dos, el signo depende de cuál pese más (con los ciclos por omisión y una curva suave puede seguir por encima). Sin curva, con `efficiency = 1` o `early_cycles = 0`, centrada. La que vale es `counts.pcr.duplicate_fraction_realized` |
| `[reads.chimeras]`, `[reads.index_hopping]`, `[reads.contamination]` | Quimeras; salto de índice (dos individuos o más); contaminación: al azar (`min` y `max`, dos o más por población, salvo en una cuyo único individuo tiene donante indicado) y con donante indicado (`[[reads.contamination.donors]]`, ver abajo) |
| `[structural]` | `list` (ver abajo) y una subsección por clase (`deletions`, `insertions`, `tandem_duplications`, `inversions`, `dispersed_duplications`) con `mean` por copia y longitudes. Medias y longitudes muy altas juntas agotan la memoria (sección 7) |
| `[private]` | Variantes privadas por copia y portadores extra |
| `[roh]` | Tramos de homocigosis: sorteados (`mean`, `min_length`, `max_length`), de una lista (`list`) o las dos cosas |
| `[output]` | `haplotypes = true` escribe el FASTA de cada copia; `chain = true`, su correspondencia con la referencia (sección 5.2); `trees = true`, la genealogía de cada secuencia, solo con `[founders]` (sección 5.7) |

**F por individuo** (`individual_inbreeding`, solo en diploides). Cada
individuo saca su F de su propio flujo de azar, así que añadir uno no
cambia la de los demás, y `scenario.json` la anota en
`individuals[i].inbreeding`. Dos formas:

- `{ model = "uniform", min, max }`, uniforme entre `min` y `max`, con
  `0 ≤ min ≤ max ≤ 1`; con `min = max`, esa F fija.
- `{ model = "beta", mean, sd }` (**desde la versión 0.9.0**), una beta con
  esa media y esa desviación típica, con `0 < mean < 1`, `sd ≥ 0` y
  `sd² < mean × (1 − mean)`. Se pasa a los parámetros de la beta con
  `ν = mean (1 − mean) / sd² − 1`, `α = mean ν` y `β = (1 − mean) ν`
  (`mean = 0.1` y `sd = 0.05` dan `α = 3.5` y `β = 31.5`), y se sortea con
  el algoritmo de Cheng (1978). Con `sd = 0`, la F es `mean`, sin sorteo
  (lo mismo que la uniforme con `min = max = mean`). Con la desviación
  cerca de su máximo (`sd = 0.4999` con `mean = 0.5`), la beta es casi una
  moneda y muchas F salen 0 o 1 exactos, que son F válidas. Con una
  desviación diminuta, por debajo de `10⁻⁸`, la desviación de las F
  sorteadas puede pasar de la pedida hasta un 28 % por precisión numérica,
  y por debajo de unos `10⁻¹⁵⁴` todas valen `mean`; a esa escala no tiene
  efecto. Para una F fija de 0 o 1, la uniforme con `min = max`.

Las claves de un modelo no valen en el otro, y una que falte o un valor
fuera de sus límites es un error que nombra la población y la clave o la
condición.

Los individuos se llaman `<población>_<n>` con ceros a la izquierda según
el tamaño (`P1_1` con 3 individuos, `P1_03` con 50, `P1_003` con 100), salvo
que se den con `individual_ids`, y van en el orden de la configuración: «el
individuo 3» de una población de 50 es `P1_03`.

Ficheros de entrada, TSV con tabuladores y esta cabecera exacta:

| Clave | Formato |
|---|---|
| `[snvs] tsv` | `contig position ref alt population_id alt_af`, filas normalizadas |
| `[snvs] vcf` | VCF con `INFO/AF` o `INFO/AF_<población>`; no lee genotipos |
| `[snvs] genotypes` | VCF con `GT` faseado por individuo, buscado por su nombre |
| `[snvs] changes` | `individual copy contig position ref alt`, cambios de 1 a 49 pb por copia |
| `[structural] list` | `individual copy contig position class length copies source_contig source_position orientation`; `position` es la **base de anclaje** (ver abajo); `class` `DEL`, `INS`, `DUP`, `INV` o `DISP`; `.` donde no aplica |
| `[roh] list` | `individual sequence start end`: un tramo de homocigosis por fila, en base 1 y **cerrado** (`1 1000` son las mil primeras bases) |

**Tasas de tartamudeo.** `rates` en `[reads.stutter]` da, por longitud de
motivo, la tasa de un tracto **largo**: uno cuya tirada pura más larga
tiene 15 unidades o más en un homopolímero, o 17 o más en un dinucleótido
(las unidades se cuentan en cualquier rotación del motivo, sección 5.3).
Por debajo, la tasa se multiplica por un factor que baja deprisa con la
longitud (Fungtammasan y col., 2015): un homopolímero de 10 unidades
tartamudea unas 20 veces menos y uno de 8, unas 200; un dinucleótido de 8,
unas 25. Los motivos de 3 a 6 pb no tienen curva. Por eso, con los valores
por omisión (2,7 % y 1,1 %) y tractos de 8 a 15 unidades, lo realizado puede
quedar en torno al 0,4 % de los tractos evaluados, y no es un error. Lo
realizado es `stutter_events` entre `stutter_evaluated` (en
`scenario.json`); `parameters.reads.stutter.rates_by_motif_length` publica
las tasas sin el factor (en el TOML la clave es `rates`).

**Estructurales de una lista.** `list = "estructurales.tsv"` en
`[structural]` pone estructurales concretos en individuos y copias
concretos. `position` es la **base de anclaje**: la base de la referencia
**anterior** a lo que cambia, como la `POS` de un VCF, en todas las clases.
Para borrar las bases 1001 a 1100 de `chr1` en la copia 1 de `P1_1`:

```
individual	copy	contig	position	class	length	copies	source_contig	source_position	orientation
P1_1	1	chr1	1000	DEL	100	.	.	.	.
```

La verdad sale coherente con lo escrito (su registro, en `POS = 1000`).
**No toda posición vale:** los estructurales de la lista deben venir
normalizados, como los dejaría `bcftools norm`. Una `DEL` o una `DUP` cuya
ancla es igual a la última base del cuerpo no está alineada a la izquierda
(lo mismo cabe una base antes) y se rechaza con la posición buena; una
`INV` cuyos extremos son complementarios, también (recortada sería más
corta). Con bases al azar, se rechaza más o menos una de cada cinco
posiciones de `DEL`, `DUP` o `INV`; las `INS`, nunca (los dos mensajes, en
la sección 8). Con la referencia de `REPO/uso/referencia.toml`, por
ejemplo, la fila de arriba vale y la misma con `position = 1001` se
rechaza: su ancla buena sería la 1000. Las demás columnas: `copy` va de 1 a la
ploidía; `length` es lo borrado o invertido, lo insertado, el cuerpo que se
duplica o, en `DISP`, el origen; `copies` es el número de copias del cuerpo
**tras** duplicar en `DUP` (2 por omisión: una copia de más) y `.` en las
demás; `source_contig` y `source_position` dan, solo en `DISP`, la
secuencia y la **primera base** del origen (no su ancla), y `position` es
entonces el ancla del destino; `orientation` es `+` o `-` (copia invertida
y complementada) en `DUP` y `DISP`, donde `.` vale `+`, y `.` en las demás.
En una `INS`, lo insertado son bases al azar con la composición de la
referencia, iguales en todas las copias que lo lleven en la misma posición
y con la misma longitud. La inversión explícita sale en la verdad sin
ancla: su `POS` es `position + 1`, la primera base invertida (sección 5.1).
Lo que no cabe o dos estructurales de una copia que se tocan son un error
con el fichero y la línea.

**Tramos de homocigosis de una lista.** Para poner un tramo concreto en un
individuo concreto (por ejemplo, para probar un detector de tramos con
verdad conocida), `list = "tramos.tsv"` en `[roh]`. Los tramos de la lista se
suman a los sorteados del individuo y se funden con ellos (los que se
solapan o se tocan, en uno); dentro, la segunda copia repite lo heredado de
la primera, como en los sorteados. Un locus se iguala solo si cae **entero**
dentro del tramo, medido con su base de anclaje y con todos los sitios de
su locus compuesto, también los que ninguna copia lleva y por eso no salen
en la verdad. Por eso, en los bordes de un tramo puede verse un registro
heterocigoto: una inserción anclada en la base anterior al tramo, que el
registro escribe ya dentro, o un *indel* cuyo locus empieza antes del tramo
por un sitio que nadie lleva. Con *indels* densos pasa en uno de cada cien
escenarios, más o menos. Con lista, `mean`, `min_length` y
`max_length` van las tres o ninguna, y sin ellas no se sortea nada; los
sorteados son los mismos con lista que sin ella. Un individuo o una
secuencia que no existen, o un tramo fuera de su secuencia, son un error
con el fichero y la línea.

**Contaminación con donante indicado.** Para probar las herramientas que
detectan una muestra contaminada y estiman de quién y cuánto:

```toml
[reads.contamination]
[[reads.contamination.donors]]
receptor = "P1_2"
donor = "P2_1"
fraction = 0.05
```

El receptor recibe **solo** de su donante (de cualquier población, salvo él
mismo), con esa fracción fija: cada pareja suya sale de su fichero con esa
probabilidad, y cada pareja del donante se copia a él con la misma. Los
demás individuos siguen con la contaminación al azar si hay `min` y `max`
(sin ellos, no hay contaminación al azar), y el receptor con donante
indicado deja de recibirla. Por eso, con contaminación al azar, una población puede
tener un solo individuo si este tiene donante indicado; si no lo tiene,
necesita dos o más. Un receptor tiene un donante a lo sumo. Lo que
un donante da a todos sus receptores suma como mucho 1, contando, con
contaminación al azar, lo más que puede darle al azar (`max` por la parte
de su población que recibe al azar); si pasa, es un error que nombra al
donante.

### 4.1. Fundadores generados con msprime (`[founders]`)

Con la sección `[founders]`, gps pide a **msprime** (un simulador de
genealogías) que genere los individuos a partir de una historia de las
poblaciones: tamaños, divisiones, cuellos de botella y migración. gps pone
las bases de los alelos, escribe la verdad y las lecturas y hace todo lo
demás como siempre. Cada secuencia de la referencia es una genealogía
independiente: hay ligamiento dentro de una secuencia y ninguno entre
secuencias.

**Cuándo usarlo y cuándo no.**

| Quieres probar o controlar… | Usa |
|---|---|
| Imputación, faseado, refinado de genotipos con ligamiento o cualquier cosa que dependa de la población y de su estructura (también con *indels*, estructurales y microsatélites que segregan, con o sin tartamudeo) | `[founders]` |
| Un número exacto de SNP o de *indels*, sus frecuencias, microsatélites por deslizamiento (`mean_steps`), F por individuo o tramos de homocigosis | La matriz generada (sin `[founders]`) |

#### Un ejemplo mínimo

Dos ficheros en el mismo directorio. La historia, en formato **demes**
(`historia.yaml`):

```yaml
# Una población de tamaño constante.
time_units: generations
demes:
  - name: P1
    epochs:
      - start_size: {{tamano}}
```

Y la configuración (`escenario.toml`):

```toml
seed = "5eed00000000000000000000000000000000000000000000000000000000f001"
ploidy = 2

[reference]
composition = { A = 0.3, C = 0.2, G = 0.2, T = 0.3 }
sequences = [{ id = "chr1", length = 20000 }, { id = "chr2", length = 20000 }]

[founders]
model = "historia.yaml"
snp_rate = 1.25e-7
recombination_rate = 1e-7

[founders.parameters]
tamano = 2000

[[populations]]
id = "P1"
size = 10

[reads]
coverage = 2
```

`gps run escenario.toml --output salida` termina con 154 registros en la
verdad y 2670 parejas de lecturas. `REPO/uso/fundadores.toml` es un ejemplo
con todas las claves que se admiten y se ejecuta igual.

**Cuántos SNP salen** no se pide: lo decide la genealogía. El valor esperado
es, aproximadamente, `θ × L × (1 + 1/2 + … + 1/(n − 1))`, con
`θ = 2 × ploidy × N × snp_rate` la diversidad por base (`4Nμ` en un
diploide), `N` el tamaño efectivo, `L` las bases de la referencia y `n` las
copias muestreadas (individuos × ploidía). Vale para una población de tamaño
constante; aquí da unos 142 sitios y salen, con esta semilla, 154. Con
autofecundación salen algo menos (en torno a un 10 % con `selfing` alto): los
alelos que no hereda ninguna copia no se escriben.

#### Las claves

| Clave | Qué es | Valores |
|---|---|---|
| `model` | Fichero demes con la historia, relativo al TOML | Obligatoria |
| `snp_rate` | Tasa de mutación que da SNP, por base y generación | Obligatoria, en (0, 0,01] |
| `indel_rate` | Tasa de mutación que da *indels* ligados (de 1 a 49 pb) | 0 por omisión |
| `structural_rate` | Tasa de mutación que da estructurales ligados (50 pb o más) | 0 por omisión; `snp_rate + indel_rate + structural_rate`, como mucho 0,01 |
| `microsatellite_rate` | Tasa de mutación de los microsatélites ligados, **por repetición** y generación | En (0, 0,01]; obligatoria con `[microsatellites]` y error sin esa sección; sin valor por omisión |
| `recombination_rate` | Tasa de recombinación uniforme, por base y generación | En [0, 1e-4] (ver abajo) |
| `recombination_map` | Mapa de recombinación en formato HapMap, relativo al TOML | |
| `selfing` | Tasa de autofecundación *s* | En [0, 1); solo con `ploidy = 2`; por omisión, sin autofecundación |
| `selfing_recombination_rate` | Tasa de recombinación uniforme de las generaciones de autofecundación, por base | En [0, 1e-4]; error sin `selfing`; por omisión, la recombinación de arriba (ver «Autofecundación») |
| `python` | Intérprete de Python que se usa en lugar de uv | Opcional |
| `[founders.parameters]` | Valores de los huecos del fichero demes | Opcional si no hay huecos |
| `[founders.structural]` `insertion_fraction` | Fracción de inserciones entre los estructurales ligados; el resto son deleciones | En [0, 1]; 0,5 por omisión |
| `[founders.structural]` `min_length`, `max_length` | Longitud de los estructurales ligados, uniforme entre ambas | 50 ≤ `min_length` ≤ `max_length` ≤ 1 000 000; 50 y 2000 por omisión |

Hace falta **una y solo una** de `recombination_rate` y `recombination_map`:
no hay recombinación por omisión.

**La recombinación no puede pasar de 1e-4 por base y generación** (10 000
cM/Mb en el mapa): con tasas mayores msprime no acaba en un tiempo razonable,
y las tasas reales más altas rondan 1e-5. Hasta la 2.0.0 se admitía hasta
0,5. El tiempo de msprime crece con el tamaño efectivo × la tasa de
recombinación × la longitud de cada secuencia: con `REPO/uso/fundadores.toml`
(dos secuencias de 20 kb, tamaño 2000), 1e-7 y 1e-5 tardan 0,5 s, 1e-4
tarda 7 s y 1e-3 no acaba en 2 minutos. Si una ejecución no acaba, parte el
genoma en secuencias más cortas (sección 6).

`[founders.structural]` solo se admite con `structural_rate` mayor que 0.

**Qué se admite junto a `[founders]`:**

| Clave o sección | Con `[founders]` |
|---|---|
| `[snvs]` `snps`, `snp_mean`, `snp_density`, `indels`, `indel_mean`, `indel_density`, `outside_weight`, `[[snvs.regions]]` | **Error**: duplicarían, sin ligamiento, lo que da la genealogía |
| `[snvs]` `tsv`, `vcf`, `genotypes`, `changes` (variantes que das tú) | Se admiten y mandan (ver «Lo suministrado manda») |
| `[snvs]` `substitution_profile` | Se usa para las bases de los alelos nuevos y para las variantes privadas |
| `[snvs]` `insertion_fraction`, `length_geometric_p`, `max_indel_length` | La forma de los *indels* de los fundadores (con `indel_rate`) y de las variantes privadas |
| `[[populations]]` `inbreeding`, `individual_inbreeding` | **Error**: la endogamia sale de `selfing` |
| `[[populations]]` `frequencies` | **Error**: las frecuencias salen de la genealogía |
| `[roh]` | **Error** |
| `[microsatellites]` | Se admite con `[founders] microsatellite_rate`, sin `mean_steps` y con `expansion_bias` distinto de 0 y 1 (ver «Microsatélites ligados»). `[reads.stutter]` funciona como siempre |
| `[structural]`, `[private]` | Como siempre: se sortean por copia, **sin ligamiento**, y se suman a los fundadores (incluidos los estructurales ligados) |
| `[reads]`, `[output]`, `[reference]` (simulada o FASTA) | Como siempre |

La referencia no se toca: la base de la referencia es siempre el alelo
**ancestral** (`REF` en la verdad) y cada alelo que añade msprime recibe una
base distinta.

#### El modelo demes y sus huecos

El fichero sigue la [especificación de demes](https://popsim-consortium.github.io/demes-spec-docs/)
y lo valida msprime. Lo que conviene saber:

- Cada población del modelo se llama **deme**. Los tamaños son
  **efectivos**, en individuos (no en copias).
- El tiempo se mide en generaciones hacia atrás desde el presente (tiempo 0).
  Con otras unidades, demes las convierte con el `generation_time` que traiga
  el propio fichero.
- El modelo no puede llevar un `selfing_rate` distinto de cero: la
  autofecundación se da con `selfing`.
- `{{nombre}}` es un **hueco**: gps lo sustituye como texto por el valor de
  `[founders.parameters]` antes de usar el fichero. Un número se inserta en
  su forma decimal más corta (`1e-4` queda `0.0001`); una cadena, tal cual
  (el infinito de demes se escribe como `".inf"`).
- Cada hueco necesita un valor y cada valor un hueco.
- **Toda `{{` abre un hueco, también dentro de un comentario** del YAML. No
  hay escape.
- Con huecos, el fichero **no es YAML válido** hasta rellenarlo: las
  herramientas que dibujan modelos demes solo sirven con el modelo ya
  relleno, que gps copia en `scenario.json` (`founders.model.filled`).

#### Varias poblaciones

Cada `[[populations]]` nombra con su `id` un deme del modelo que **exista en
el presente**, y `size` (o `individual_ids`) es el número de individuos que se
muestrean de él. Los demes que no nombres no se muestrean. El `id` solo
admite letras y cifras ASCII y `_`, sin empezar por cifra.

Ejemplo de dos poblaciones que se separaron y siguen intercambiando
individuos (`dos.yaml`). `sur` crece de 500 a `tamano_sur`; la migración va
de `source` a `dest` en el sentido del tiempo, y `rate` es la fracción del
destino que llega de fuera en cada generación:

```yaml
time_units: generations
demes:
  - name: ancestral
    epochs:
      - start_size: 5000
        end_time: {{separacion}}
  - name: norte
    ancestors: [ancestral]
    epochs:
      - start_size: 4000
  - name: sur
    ancestors: [ancestral]
    epochs:
      - start_size: 500
        end_size: {{tamano_sur}}
migrations:
  - source: norte
    dest: sur
    rate: 1.0e-4
```

La configuración (`dos.toml`):

```toml
seed = "5eed00000000000000000000000000000000000000000000000000000000f002"
ploidy = 2

[reference]
composition = { A = 0.3, C = 0.2, G = 0.2, T = 0.3 }
sequences = [{ id = "chr1", length = 100000 }]

[founders]
model = "dos.yaml"
snp_rate = 1.25e-8
recombination_rate = 1e-8

[founders.parameters]
separacion = 2000
tamano_sur = 2000

[[populations]]
id = "norte"
size = 20

[[populations]]
id = "sur"
size = 20
```

La verdad lleva 40 columnas, `norte_01` a `norte_20` y `sur_01` a `sur_20`, en
el orden de la configuración.

**Los linajes muestreados deben poder juntarse.** Mirando hacia atrás en el
tiempo, los linajes de las muestras tienen que poder llegar a un mismo
antepasado; si no, msprime puede no acabar nunca o fallar. Puede quedarse
sin acabar con recombinación, y también sin ella si dentro de un grupo
separado hay migración que dura hasta el infinito.
Antes de simular, gps sigue con el depurador de demografías de msprime
dónde pueden estar los linajes en cada época, y en la más antigua, la que
dura hasta el infinito, exige que todos acaben en un mismo grupo de demes
comunicados por migración. Si no, es un error que nombra los grupos
separados. Sirven un ancestro común, una migración que dure hasta el
infinito (aunque sea en un solo sentido, si lleva los linajes hacia el
otro grupo) o un pulso de proporción 1. No sirven un pulso de proporción
menor que 1 entre dos demes sin ancestro (parte de los linajes se queda
donde estaba) ni una migración solo en una ventana cerrada de tiempo
(un linaje puede no migrar en ella). Hasta la 2.0.1, gps solo detectaba
dos demes sin ningún vínculo, y con un vínculo parcial msprime podía
quedarse sin acabar. Con un solo linaje en total (un individuo haploide)
no hay nada que juntar y no se comprueba.

#### Mapa de recombinación

En lugar de `recombination_rate`, `recombination_map = "mapa.txt"` da un mapa
en formato HapMap: texto con columnas separadas por espacios o tabuladores y
una cabecera obligatoria en la primera línea.

```
Chromosome Position(bp) Rate(cM/Mb) Map(cM)
chr1 2000 0.5 0.0
chr1 40000 20.0 0.019
chr1 42000 0.5 0.059
chr2 0 1.0 0.0
```

- `Chromosome` es el identificador de una secuencia de la referencia. **Cada
  secuencia necesita al menos una fila**, y el mapa no puede nombrar otras.
- `Position(bp)` es la coordenada de msprime, contada desde 0: la posición
  `p` es la base `p + 1` de gps (y del VCF). Es un entero, crece
  estrictamente dentro de cada secuencia y es **menor que su longitud**.
- `Rate(cM/Mb)` se convierte a tasa por base y generación multiplicando por
  10⁻⁸ (1 cM/Mb = 1e-8). Convertida, está en [0, 1e-4] (hasta 10 000
  cM/Mb).
- Cada tasa vale desde su posición hasta la fila siguiente, y **la de la
  última fila hasta el final de la secuencia**. Una sola fila en la
  posición 0 da una tasa uniforme.
- Las bases anteriores a la primera fila (si no está en 0) se rellenan con la
  tasa de esa fila. gps lo avisa, por ejemplo `gps: aviso: [founders]
  recombination_map mapa.txt: la secuencia «chr1» empieza en la posición 2000
  del mapa; sus primeras 2000 bases no tenían tasa y se rellenaron con la de
  su primera fila, 5e-9 por base y generación`, y lo anota en
  `scenario.json`.
- `Map(cM)` es opcional y no se usa.

**Un mapa de un cromosoma real hay que recortarlo a la ventana simulada** y
restar el inicio de la ventana a las posiciones. Para simular 100 kb que
empiezan en la posición 1 000 000 de `chr20` (con una referencia cuya
secuencia se llame `chr20` y mida 100 000):

```bash
awk -v chr=chr20 -v desde=1000000 -v largo=100000 '
BEGIN { OFS = "\t"; print "Chromosome", "Position(bp)", "Rate(cM/Mb)" }
NR > 1 && $1 == chr {
  if ($2 <= desde) r = $3
  else if ($2 < desde + largo) {
    if (!puesto && r != "") print chr, 0, r
    puesto = 1
    print chr, $2 - desde, $3
  }
}
END { if (!puesto && r != "") print chr, 0, r }' mapa_completo.txt > ventana.txt
```

La primera fila de la salida (posición 0) lleva la tasa que regía en el
inicio de la ventana.

#### Autofecundación

`selfing = s`, con `s` en [0, 1), es la fracción de descendientes que salen de
autofecundarse. Solo se admite con `ploidy = 2` (con otra ploidía es un
error, también con `selfing = 0`). `selfing = 0` equivale a no ponerla: los
mismos genotipos con la misma semilla; solo cambia `scenario.json`.

```toml
[founders]
model = "historia.yaml"
snp_rate = 7e-9
recombination_rate = 1e-7   # la del organismo: gps la reduce
selfing = 0.85
```

gps hace dos cosas, con `F = s / (2 − s)` (0,33 con `s = 0.5`; 0,74 con 0,85;
0,90 con 0,95):

1. **Reduce la recombinación** que recibe msprime, uniforme o la del mapa
   entero, multiplicándola por `1 − F`. Da la tasa real del organismo; no la
   reduzcas tú.
2. **Autofecunda a cada individuo.** Sortea las generaciones de
   autofecundación desde su último cruce, `T` (con probabilidad `(1 − s) sᵗ`
   de que sean `t`). Las dos copias que da msprime son las de su antepasado
   nacido de ese cruce, y gps lo autofecunda `T` veces con meiosis como las
   de los cruces: en cada generación, las dos copias son dos gametos
   independientes de la planta anterior, con entrecruzamientos según la tasa
   o el mapa **que has dado**, sin el factor `1 − F` (o según
   `selfing_recombination_rate`, ver abajo). Con `T = 0` las copias
   son las de msprime. La F esperada de un individuo es `F`.

Cada copia acaba hecha de trozos de las dos del antepasado. Donde las dos
vienen de la misma hay un **tramo homocigoto por autofecundación**; en el
resto, el individuo conserva sus dos copias distintas. Una secuencia puede
quedar homocigota entera, a medias o nada, y cuanto más larga es (en cM), más
a menudo queda a medias: con `s = 0.85`, un 0,8 % de las veces si mide 1 cM,
un 7 % si mide 10 cM y un 22 % si mide 50 cM.

**Cuántos bordes de tramo habrá.** El borde de un tramo es el punto donde la
planta pasa de homocigota a heterocigota dentro de una secuencia. Por planta y
secuencia, el número medio es `8·s·(1 − s) / (2 − s)²` por la longitud de la
secuencia en Morgan (bases × tasa). Con `s = 0.85`, 0,77 por Morgan: en 100 kb
a 1e-8 son 0,0008, menos de uno por cada 1000 plantas.

**Para verlos en secuencias cortas**, `selfing_recombination_rate` da a las
generaciones de autofecundación una tasa propia, uniforme, en lugar de
`recombination_rate` o del mapa:

```toml
selfing = 0.85
selfing_recombination_rate = 1e-5   # 0,77 bordes por planta en 100 kb
```

No cambia la historia (msprime recibe la misma recombinación, la de
`[founders]` por `1 − F`), ni `T`, ni la homocigosis media esperada. **El
precio**, con una tasa mayor que la real, es doble: los tramos salen más
cortos que los naturales de la especie, y baja algo el ligamiento, porque cada
copia de una planta autofecundada mezcla más las dos de su antepasado. Úsala
para probar cómo trata un programa los bordes, no para medir la longitud
natural de los tramos. Con tasas altas **en secuencias muy largas** cuesta
memoria, y `scenario.json` crece: 200 individuos con 100 Mb a 1e-4 gastan 2 GB
y dejan un `scenario.json` de 128 MB, en proporción al número de individuos.

`scenario.json` da los tramos de cada individuo (`founders.selfing`, sección
5.7). **Lo que un tramo no promete:**

- Dentro de un tramo, las dos copias son iguales en lo que da msprime. Pueden
  diferir en lo que va por copia: las variantes suministradas (`genotypes`,
  `changes`…), las privadas y los estructurales de `[structural]`. También en
  lo que borre una deleción que lleva una sola copia y empieza antes del
  tramo.
- Un microsatélite partido por el borde de un tramo va entero con su primera
  base.
- Fuera de los tramos las dos copias también pueden ser iguales, por azar o
  por un parentesco más antiguo que `T`.

Otras consecuencias:

- **Con la misma semilla, los genotipos no son los de la versión 2**, que
  igualaba la segunda copia a la primera en secuencias enteras. Con `selfing`
  mayor que 0 cambian los individuos con `T` mayor que 0; no cambian las
  genealogías de msprime, `T`, los sitios ni sus bases. Sin `selfing`, o con
  `selfing = 0`, todo sale igual.
- Un alelo que no hereda ninguna copia se queda sin portadoras y no se
  escribe (se cuenta en `scenario.json`, `selfing_lost`).
- El `.trees` **no recoge la autofecundación**: los dos nodos de un individuo
  son las dos copias de su antepasado, no las suyas (sección 5.7).
- Los tamaños del modelo son **efectivos** y gps no los cambia. Si en un lote
  varías `selfing`, cambian la homocigosis y el ligamiento, **no la
  diversidad**. El número de variantes sí baja un poco, por los alelos que
  se quedan sin portadoras.
- Con fundadores no se admiten `inbreeding`, `individual_inbreeding` ni
  `[roh]`: toda la endogamia sale de `selfing`.
- Hay una sola tasa para todo el modelo, no una por población.

`scenario.json` anota lo realizado (sección 5.7).

#### Indels y estructurales ligados

Sin las dos tasas, los fundadores solo dan SNP. Con `indel_rate` o
`structural_rate`, una parte de los alelos que da msprime se convierte en
*indels* o estructurales, que **heredan la genealogía**: segregan en la
población y están ligados a los SNP vecinos. Para el ejemplo mínimo, añade a
`[founders]`:

```toml
indel_rate = 1.5e-8
structural_rate = 5e-9

[founders.structural]       # opcional; estos son los valores por omisión
insertion_fraction = 0.5
min_length = 50
max_length = 2000
```

(`[founders.structural]` va después de las claves de `[founders]`, no en
medio.) Con esta semilla la verdad tiene 176 registros: 152 SNP, 6
inserciones y 14 deleciones pequeñas, y 4 estructurales (2 deleciones y 2
inserciones).

- msprime simula con la **suma de las tres tasas**, y cada alelo nuevo es, por
  su cuenta, un *indel* con probabilidad `indel_rate / suma`, un estructural
  con `structural_rate / suma` y un SNP en el resto. El número esperado de
  cada clase sigue la fórmula de arriba con su tasa en lugar de `snp_rate`.
  Con la misma semilla, poner o cambiar estas tasas cambia también qué SNP
  salen.
- Los **indels** toman la forma de `[snvs]` (`insertion_fraction`,
  `length_geometric_p`, `max_indel_length`) y salen normalizados.
- Los **estructurales** son solo **deleciones e inserciones**, con la forma de
  `[founders.structural]`. Se escriben como los demás estructurales (un
  registro con `SVTYPE` y `SVLEN`, sección 5.1), uno por alelo, compartido por
  todos sus portadores. **No nacen inversiones ni duplicaciones ligadas**; las
  de `[structural]`, por copia y sin ligamiento, siguen disponibles.
- **La deleción manda:** una copia que lleva una deleción de los fundadores
  pierde los alelos de otros sitios de los fundadores que caen en las bases
  borradas; las copias que no la llevan los conservan. Si se solapan dos
  deleciones pequeñas de una copia, borra la unión de las dos; si una de las
  dos es un estructural, gana la que borra el sitio de la otra, sin unirlas.
  Un sitio que así se queda sin portadoras no se escribe y se cuenta en
  `deletion_lost`.
- **Lo pequeño dentro de un estructural se anula:** un SNP o *indel* de los
  fundadores que toca a un estructural de los fundadores de la misma copia
  se anula en esa copia, como sin fundadores, y se cuenta en
  `small_alleles_cancelled`. Lo que cae dentro de una **deleción**
  estructural de los fundadores no llega a esta regla: lo quita antes «la
  deleción manda» y no se cuenta por alelo (el sitio que se queda sin
  portadoras va a `deletion_lost`). Ojo: la regla vale para todo el registro que
  toque el estructural, y un registro compuesto puede alargarse por la
  deleción de otra copia. Con densidades realistas son unos pocos alelos;
  con densidades extremas (del orden de una variante cada cinco bases) una
  secuencia entera puede quedar en un solo registro, y las copias con un
  estructural pierden toda su variación pequeña.
- Dos inserciones estructurales de un mismo sitio miden siempre distinto
  (si no queda longitud libre, la segunda se queda como SNP y cuenta en
  `structural_rules`).
- Con el `max_length` por omisión (2000), los estructurales de más de
  1000 pb se escriben **simbólicos** (`<DEL>`, `<INS>`), como los de
  `[structural]` (sección 5.1).
- **Lo que no cabe se queda como SNP**, sin abortar, y se cuenta por motivo en
  `scenario.json` (`kept_as_snp`, sección 5.7): un *indel* en la última base de
  la secuencia o que no pueda ser distinto de los otros alelos de su sitio
  (`indel_no_anchor`, que cuenta también una inserción sin forma distinta
  posible aunque una deleción hubiera cabido); un estructural sin sitio para su longitud o que toca a
  otro estructural de su copia, también de la lista de `[structural]`
  (`structural_rules`); y los *indels* de un tramo que pasaría de 255 alelos
  alternativos (`too_many_alternatives`). Con secuencias cortas y
  estructurales largos o frecuentes, mira `structural_rules`.
- **Lo suministrado manda** también aquí: si un *indel* o estructural de los
  fundadores toca algo que has dado tú, su sitio se descarta entero. Los
  estructurales al azar de `[structural]` se colocan sin tocar a los de los
  fundadores.

#### Microsatélites ligados

Con `[microsatellites]`, los alelos de cada microsatélite salen de la misma
genealogía que los SNP, así que **heredan la historia** y están ligados a sus
vecinos. Hacen falta la sección y la tasa, que van juntas. Para el ejemplo
mínimo, añade `microsatellite_rate` a `[founders]`, y la sección al final:

```toml
microsatellite_rate = 5e-5      # dentro de [founders]
```

```toml
[microsatellites]
write_tracts = true

[[microsatellites.planted]]
motif = "AC"
per_mb = 200
mean_extra_copies = 5.0
```

Con esta semilla hay 11 microsatélites (8 plantados) y 148 registros en la
verdad. Uno de ellos, con 13 `AC` en la referencia, tiene además alelos de
11, 12, 15 y 16.

**La tasa.** Cada tracto muta a `microsatellite_rate` multiplicada por las
repeticiones del **tracto entero en la referencia** (interrupciones
incluidas): con 5·10⁻⁵, uno de 10 repeticiones muta a 5·10⁻⁴ por generación y
uno de 3, a 1,5·10⁻⁴. No tiene valor por omisión, porque depende de la
especie.

**La mutación.** Es el modelo de un paso: cada mutación suma o resta una
repetición, y suma con probabilidad `expansion_bias` (0,5 por omisión; con
fundadores, mayor que 0 y menor que 1). Como en el deslizamiento sin
fundadores, cambia la **tirada pura más larga** del tracto. La tirada conserva al menos
1 repetición y el tracto entero no pasa de `max_units`; una mutación que
cruzaría un límite no ocurre. `mean_steps` es un error: el número de pasos
sale de la genealogía y la tasa.

Lo que conviene saber antes de interpretar los resultados:

- Con diversidad alta, **la longitud media de un tracto corto sube algo**,
  porque se pierden contracciones y no expansiones.
- La tasa no cambia a lo largo de la historia: **un alelo que ha crecido no
  muta más deprisa**.
- **Añadir un tracto cambia todas las mutaciones de su secuencia** (SNP
  incluidos). Lo mismo pasa al poner o quitar `[microsatellites]`: con la misma
  semilla salen otros sitios (en el ejemplo, 148 registros en vez de 154).
- En cada tracto y en su base de anclaje **no hay SNP, *indels* ni
  estructurales** de los fundadores. Una deleción pequeña se sortea de modo
  que acabe antes del ancla del tracto siguiente; si no cabe ninguna, ese
  alelo es una inserción.
- Un **estructural** que alcanza un tracto (de los fundadores o de
  `[structural]`) anula el microsatélite en esa copia, como sin fundadores
  (secciones 5.1 y 7).
- Un tracto que **toca algo que has dado tú** (`[snvs]` `tsv`, `vcf`,
  `genotypes`, `changes`) sigue las reglas de sin fundadores, sin
  deslizamiento ni mutaciones de msprime: absorbe tus variantes como alelos suyos o se
  retira (sección 5.4).
- Un tracto con más de 256 alelos distintos se retira: todas las copias llevan
  el de la referencia.
- Un **`max_units` muy alto hace lento a msprime**: construir su modelo de
  mutación cuesta en torno a 1 s con 1000 repeticiones y 7 s con 3000, una vez
  por cada tope distinto de las tiradas, y **su memoria crece con el cuadrado
  del tope**: en el ejemplo mínimo, 80 MB con 1000, 0,34 GB con 3000 y 1,2 GB
  con 6000. No lo subas «para quitar el tope»: el de omisión, 200, sobra para
  los tractos reales.
- Con autofecundación, los alelos de microsatélite se heredan como los demás:
  cada tracto, entero, de la copia del antepasado de la que viene su primera
  base.
- El **tartamudeo** de `[reads.stutter]` funciona como siempre: es un error de
  laboratorio en las lecturas, no una mutación heredada.

La verdad de cada microsatélite tiene la forma de siempre (`RUS`, `RUC`…,
sección 5.1). Lo que cambia en `scenario.json` está en la sección 5.7.

#### Lotes con fundadores

En `gps batch`, los valores de `[founders.parameters]` de la plantilla pueden
ser huecos de la tabla, así que cada fila puede tener otra historia. Los
huecos del fichero demes **no** son columnas de la tabla: se rellenan desde
`[founders.parameters]`. Con la historia `dos.yaml` de antes, la plantilla
(`lote.toml`) es `dos.toml` sin la `seed` y con

```
[founders.parameters]
separacion = {{separacion}}
tamano_sur = {{tamano_sur}}
```

y la tabla (`historias.tsv`, con tabuladores):

```
scenario_id	separacion	tamano_sur
reciente	200	2000
antigua	20000	2000
cuello	2000	100
```

```bash
gps batch lote.toml historias.tsv --output lote \
    --seed 0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef
```

- gps **no comprueba el modelo demes antes de lanzar**: lo hace msprime,
  escenario a escenario. Una fila con un modelo inválido (por ejemplo, un
  tiempo negativo) queda `failed`, con el mensaje en `batch.tsv`, y las demás
  siguen. Lo que sí se comprueba antes de lanzar nada es la configuración:
  huecos sin valor o valores sin hueco, y el formato del mapa.
- Al reanudar, cuentan además el fichero demes y el mapa de recombinación y,
  con la clave `python`, las versiones de su entorno: si cambian, el
  escenario se rehace.

#### Lo suministrado manda

Las variantes que das tú (`[snvs]` `tsv`, `vcf`, `genotypes`, `changes`) se
quedan tal cual. Un sitio de msprime que comparte al menos una base con una
de ellas se **descarta entero, en todas las copias**, y se cuenta en
`founders.counts.discarded_sites.supplied`. Se descartan también, y se
cuentan aparte, los sitios con más de tres alelos nuevos (no quedan bases) y
los que caen sobre una base de la referencia que no es A, C, G ni T.

#### Ejemplo trabajado: el tomate

Un caso con todo lo anterior a la vez: tres grupos de tomate que se
autofecundan, con SNP, *indels*, estructurales y microsatélites ligados. La
versión de aquí es pequeña (200 kb y 60 individuos) y se ejecuta en un par de
segundos.

**La historia** (`tomate.yaml`). Una población antigua se parte hace 2000
generaciones en la especie silvestre, `sp` (*S. pimpinellifolium*), y en un
linaje que pasa por un cuello de botella de 100 individuos. Hace 1500
generaciones ese linaje se parte en `slc` (*S. lycopersicum* var.
*cerasiforme*) y `sl` (var. *lycopersicum*), los dos de tamaño 100. No hay
migración. Es el modelo de `REPO/benchmarks/version-2/tomate-50.yaml`;
si no tienes el repositorio, copia este.

```yaml
# Tres grupos de tomate, en tamaños efectivos (individuos) y generaciones.
time_units: generations
demes:
  - name: ANC0
    epochs:
      - start_size: 150000
        end_time: 2000
  - name: sp            # S. pimpinellifolium
    ancestors: [ANC0]
    epochs:
      - start_size: 150000
  - name: ANC1          # linaje domesticado, con cuello de botella
    ancestors: [ANC0]
    epochs:
      - start_size: 100
        end_time: 1500
  - name: slc           # var. cerasiforme
    ancestors: [ANC1]
    epochs:
      - start_size: 100
  - name: sl            # var. lycopersicum
    ancestors: [ANC1]
    epochs:
      - start_size: 100
```

**La configuración** (`tomate.toml`). `model` se busca junto al TOML, así que
los dos ficheros van en el mismo directorio (o ajusta la ruta).

```toml
seed = "5eed00000000000000000000000000000000000000000000000000000000e024"
ploidy = 2

[reference]
composition = { A = 0.33, C = 0.17, G = 0.17, T = 0.33 }
sequences = [{ id = "chr1", length = 100000 }, { id = "chr2", length = 100000 }]

[founders]
model = "tomate.yaml"
snp_rate = 6.3e-9
indel_rate = 7e-10
structural_rate = 1e-10
microsatellite_rate = 5e-6
recombination_rate = 1e-7
selfing = 0.85

[[populations]]
id = "sp"
size = 20

[[populations]]
id = "slc"
size = 20

[[populations]]
id = "sl"
size = 20

[microsatellites]

[[microsatellites.planted]]
motif = "A"
per_mb = 300
mean_extra_copies = 2.0

[[microsatellites.planted]]
motif = "AC"
per_mb = 200
mean_extra_copies = 5.0

[reads]
coverage = 4
```

| Clave | Para qué está en este ejemplo |
|---|---|
| `composition` | Referencia rica en A y T, como la de una planta |
| `sequences` | Dos secuencias: ligamiento dentro de cada una, ninguno entre ellas |
| `snp_rate`, `indel_rate`, `structural_rate` | Mutación por base y generación para cada clase. Suman 7,1e-9: un 89 % SNP, un 10 % *indels* y un 1 % estructurales |
| `microsatellite_rate` | Mutación por repetición y generación; los tractos varían mucho más que las bases. Su diversidad crece con la tasa por el tamaño efectivo, y el de `sp` es muy grande (150 000): con 5e-6 cada tracto tiene en `sp` unos 9 alelos entre 40 copias; con 5e-5 serían unos 14, con una longitud media un 50 % mayor que la de la referencia (ver «Microsatélites ligados») |
| `recombination_rate` | La del organismo. gps la reduce por la autofecundación |
| `selfing = 0.85` | El 85 % de los descendientes sale de autofecundarse: F esperada 0,74 |
| `[[populations]]` | Cada `id` es un grupo del modelo; `size`, los individuos que se muestrean |
| `[[microsatellites.planted]]` | 300 tractos de `A` y 200 de `AC` por Mb en la referencia |
| `coverage = 4` | Cobertura baja, el caso en que más importa imputar |

`gps run tomate.toml --output salida` termina con:

```
gps: escenario terminado: 3394 registros en la verdad, 160020 parejas de lecturas
```

La salida ocupa unos 36 MB y la ejecución gasta unos 65 MB de memoria. Lo que dice
`scenario.json` de lo realizado:

| Clave | Valor | Qué significa |
|---|---|---|
| `founders.counts.msprime_sites` | 3686 | Posiciones con mutación en la genealogía |
| `founders.counts.selfing_lost.sites` | 370 | Sitios que la autofecundación dejó sin portadoras |
| `founders.counts.deletion_lost.sites` | 66 | Sitios que las deleciones dejaron sin portadoras |
| `founders.counts.sites` | 3250 | Posiciones que llegan a la verdad |
| `counts.snps`, `insertions`, `deletions` | 2925, 112, 207 | SNP e *indels* (cada alelo cuenta) |
| `founders.counts.converted` | 319 *indels*, 39 estructurales | Alelos de msprime escritos así |
| `founders.counts.kept_as_snp` | 0 | Nada se quedó sin convertir |
| `counts.structural` | 39 registros; 1022 alelos en las copias | Deleciones e inserciones, contadas en cada copia que las lleva |
| `counts.structural.small_alleles_cancelled` | 367 | SNP e *indels* anulados por un estructural de su copia |
| `counts.microsatellites` | 150 detectados, 100 plantados | 50 ya estaban en la referencia simulada |
| `founders.selfing.inbreeding` | 0,739 | F esperada |
| `founders.selfing.recombination_factor` | 0,261 | Lo que se multiplica la recombinación (1 − F) |

**Qué esperar, biológicamente.** Contando en la verdad:

| Grupo | Registros que varían dentro del grupo | De ellos, microsatélites |
|---|---:|---:|
| `sp` | 3350 | 150 |
| `slc` | 8 | 7 |
| `sl` | 16 | 14 |

- **`sp` es muy diverso** y los dos cultivados casi no varían: con tamaño 100
  durante 2000 generaciones se pierde casi toda la variación heredada. En
  `slc` y `sl` quedan sobre todo los microsatélites, que mutan más deprisa.
  La mayoría de sus microsatélites (134 de 150 en `slc` y 127 en `sl`) están
  fijados en un alelo distinto del de la referencia: la referencia es el
  estado del antepasado, y el cuello de botella fijó uno de los muchos alelos
  que había en la población antigua.
- **Los microsatélites de `sp`** tienen unos 9 alelos por tracto (hasta 14),
  con una desviación típica de unas 3,3 repeticiones, y la misma longitud
  media que en la referencia.
  Los 39 estructurales segregan en `sp`; en `slc` y `sl`, ninguno.
- **Hay homocigosis por la autofecundación**, y desigual entre individuos.
  `founders.selfing.individuals` da, para cada uno, sus tramos homocigotos
  (`runs`) y la parte de la referencia que cubren (`genome_fraction`). En
  `sp`, 15 individuos tienen las dos secuencias homocigotas enteras y ningún
  registro heterocigoto; 3 tienen una, con unos 490 de media; y 2 ninguna, con
  unos 1060. Con lecturas a 4×, un llamador verá mucha homocigosis y algunos
  individuos claramente heterocigotos.
- **Aquí ninguna secuencia de `sp` queda a medias**: miden 1 cM (100 kb a 1e-7
  por base), y lo esperable es menos de un 1 % de secuencias así. Con
  secuencias más largas las habrá (ver «Autofecundación»).

**Cómo escalarlo al genoma real.** La referencia no puede pasar de 10⁸ bases
(100 Mb) en total: el genoma entero del tomate, de varios cientos de Mb, no
cabe. Simula la parte que necesites.

- **Parte el genoma en secuencias cortas** (100 kb, o las que necesite el
  ligamiento que quieras estudiar). msprime tarda de 4 a 6 veces más al doblar
  la longitud de una secuencia. Con 10 Mb, 5000 individuos de `sp` y solo SNP
  (sin lecturas): 21 min en una secuencia y 3,8 min en 100 secuencias de
  100 kb. A cambio se **pierde todo el ligamiento entre secuencias**.
- **Con todo activado** (tres grupos, 5000 individuos, 10 Mb en una sola
  secuencia, sin lecturas, con microsatélites a 5e-5): 30 min y 3,0 GB de
  memoria. Partido en secuencias
  no se ha medido.
- **No juntes dos ejecuciones** para hacer un genoma mayor: cada una genera
  individuos distintos. Todas las secuencias de unos mismos individuos tienen
  que ir en el mismo escenario.
- **Las lecturas cuestan aparte** (sección 6): con 100 individuos a 30× sobre
  1 Mb, 25 s y 2,3 GB de disco.

#### Python y uv

gps simula con un guion de Python que va dentro del binario. Por omisión lo
ejecuta con **uv 0.9.30 o posterior**
([cómo instalarlo](https://docs.astral.sh/uv/getting-started/installation/);
si ya lo tienes, `uv self update`), que prepara un entorno fijado: Python
3.13.12, msprime 1.4.5, tskit 1.0.4, demes 0.2.3, numpy 2.5.5 y sus
dependencias, cada paquete con su huella. **La primera vez necesita red** para
descargarlo (unos 4 s y 88 MB en la caché de uv; más si además tiene que
bajar Python); después funciona sin red. gps deja el guion del entorno en
`~/.cache/gps` (o `$XDG_CACHE_HOME/gps`). En una máquina sin red o antes de un
lote, ejecuta una vez un escenario pequeño con red.

La alternativa es `python = "ruta/o/nombre"`: un nombre sin `/` se busca en el
`PATH`; una ruta es relativa al TOML. Ese intérprete debe tener msprime,
tskit, demes y numpy, instalados en él o en su entorno virtual (se ejecuta con
`python -I`, que no ve los paquetes de `pip install --user` ni
`PYTHONPATH`). Si falta alguno es un error; si alguno no es la versión fijada,
gps avisa (`gps: aviso: … en vez de la versión fijada …`) y sigue.

**Reproducibilidad.** La misma configuración, semilla, versión de gps y las
mismas versiones del entorno de Python, **en la misma plataforma**, dan los
mismos bytes con cualquier número de hilos. La excepción son los ficheros
`.trees` (sección 5.7). Con otras versiones de msprime o en otra plataforma,
los fundadores pueden ser otros.

## 5. La salida

```
salida/
  reference.fa                 referencia final, en mayúsculas
  truth.vcf.gz, .tbi           la verdad (VCF 4.5, BGZF) y su índice
  scenario.json                parámetros efectivos, semilla, versión y recuentos
  haplotypes/<individuo>.fa    con [output] haplotypes = true
  haplotypes/<individuo>.chain con [output] chain = true (sección 5.2)
  reads/<individuo>_R1.fastq.gz, _R2.fastq.gz   con [reads] (BGZF)
  reads/<individuo>_stutter.tsv con write_events = true en [reads.stutter] (sección 5.3)
  microsatellites.tsv          con write_tracts = true en [microsatellites] (sección 5.6)
  trees/<secuencia>.trees      con [output] trees = true y [founders] (sección 5.7)
```

`reference.fa` incluye los microsatélites plantados; las coordenadas del VCF
se refieren a ella.

### 5.1. VCF de verdad

Un VCF multimuestra, una columna por individuo en el orden de la
configuración, solo `GT` y **siempre faseado**: el alelo *k* de `a|b` es el
de la copia *k*, la misma que nombran el FASTA de haplotipos y las lecturas.
`ID` y `QUAL` son `.`; `FILTER`, `PASS`. Un sitio que ninguna copia lleva no
se escribe.

- **Normalizado** como `bcftools norm`, un registro por posición: lo que se
  solapa entre copias se funde en un registro multialélico. Lo solo
  adyacente va en registros separados, también una inserción y el cambio
  de la misma copia que empieza justo detrás de su ancla: `100 G>GCC` y
  `101 T>TA`. Es así **desde la versión 0.6.0**; hasta la 0.5.3 salían en un
  registro (`101 T>CCT,CCTA,TA`) que `bcftools norm -a -m-` atomizaba mal:
  daba un alelo que ninguna copia lleva (`101 T>C`) y más alelos
  alternativos que la ploidía. Si usas verdades de la 0.5.3 o anteriores,
  no atomices esos registros. **Excepción:** siguen en un registro cuando
  el cambio de la derecha acaba fundido con un registro de microsatélite
  (comparte bases con su ancla o su tracto), porque separados podrían dar
  en una copia dos registros que se anulan (por ejemplo, una `C` insertada
  delante del ancla `C` de un tracto de `T`, y en el registro del
  microsatélite el ancla cambiada a `T` y una `T` menos); ese registro no se
  recorta y `bcftools norm -a` ya lo trata aparte. **Y dos registros
  contiguos se funden si alguna copia queda en ellos como la referencia**:
  un registro y el que empieza justo detrás (también uno de microsatélite)
  se funden cuando una copia que lleva alelo en los dos los deshace, y esa
  copia sale como la referencia y cuenta como copia nula, en vez de llevar
  dos alelos que se anulan, sea el primero una inserción o una deleción:
  `11 A>ATG` y el `TGT>T` de `12 TGT>T,TGA` en una copia de `genotypes`;
  una `T` insertada delante del ancla `T` de un tracto de `T` y el alelo
  con una `T` menos; o, al revés, `28 ATC>A` y `31 T>TCT` en una copia, con
  un SNP de otra copia en la 31 que impide alinear la inserción. Cuenta
  dónde empiezan los cambios tal como los das, no el registro normalizado:
  si entre los dos queda alguna base (los genotipos `11 A>ATG` y
  `13 GTG>G`, con la 12 en medio), no se funden y la copia sigue llevando
  los dos alelos. Tampoco se funden si el registro fundido pisaría un
  estructural de una copia que lleva alelo en él, ni tres o más registros
  que juntos dan la referencia en una copia sin que la den dos contiguos,
  y una copia puede quedar repartida en dos registros que juntos no son
  su alelo más corto. Estos dos últimos casos dependen de lo que llevan
  las demás copias en esos registros: los mismos cambios en una copia sola
  suelen salir en un registro, o en ninguno si se anulan. En todos estos
  casos la verdad rehace bien cada copia (`bcftools consensus`); solo no es
  la escritura más corta, y atomizada con `bcftools norm -a -m-` puede dar
  a esa copia más alelos alternativos que su ploidía. Es una limitación
  aceptada (21/12/2026): arreglarla tocaría el escritor de la verdad para
  ganar solo una escritura más corta. Es rara: en una búsqueda del estudio
  de evaluación, unas 150 copias en 6000 escenarios densos de `genotypes`,
  8 en 20 000 de `changes` y ninguna en 2000 generales. Cuando se funden, las
  demás copias de ese registro que lleven una inserción y un cambio
  detrás salen en un alelo compuesto, como en la 0.5.3, y atomizado puede
  dar más alelos alternativos que la ploidía. Con cambios generados eso
  solo pasa junto a un microsatélite, cuyo registro no se atomiza; con
  cambios suministrados, no atomices un registro fundido así.
- **Microsatélites, excepción:** el registro no se recorta ni se alinea.
  `REF` es la base de anclaje (la anterior al tracto) más el tracto entero, y
  cada `ALT` lleva el anclaje y el alelo entero. `INFO` da por `ALT`: `RUS`
  (motivo), `RUL` (su longitud), `RUC` (unidades del tracto; decimal si no
  es entera), `RB` (bases del tracto) y `RN` (cuántos microsatélites hay en
  el registro, normalmente 1), sin contar el anclaje ni lo que no es tracto.
  Las unidades de `REF` no van en `INFO`. Si el registro solo lleva el
  microsatélite, son `(longitud de REF − 1) / RUL`. Ejemplo:
  `REF=TCACACACACACACA`, `ALT=TCACACACACACA`, `RUC=6`: la referencia tiene
  7 `CA` y el alelo 6. Un SNP que cae en el tracto se absorbe como un alelo
  más. `RUC` es `RB / RUL` escrito con la representación decimal más corta
  que vuelve al mismo número de doble precisión: `11`, o `9.666666666666666`
  si no es entera. Sale con un *indel* suministrado que el tracto absorbe y
  que no mide unidades enteras, o con un tracto de la referencia cuya
  longitud no es múltiplo del motivo (un FASTA propio con un tracto
  interrumpido, como `(AC)×40 T (AC)×8`, da `RUC=50.5`); el deslizamiento y
  lo generado cambian unidades enteras. También una referencia simulada
  puede dar uno decimal, si trae por azar un tracto interrumpido: se ha
  visto un tracto `CTT` de 35 pb con una interrupción (`TTTTC`), cuyo
  alelo de 44 pb da `RUC=14.666666666666666`. La cabecera lo declara
  `Float`, y `bcftools query` lo lee en precisión simple (`9.66667`): para
  comparar, usa `RB` y `RUL`.
  Los alelos salen por **deslizamiento** (con `[founders]`, por las
  mutaciones de msprime, sección 4.1): en un tracto con interrupciones,
  las unidades se añaden o quitan al principio de su tirada pura más larga
  (la de la izquierda si empatan), con las unidades **contadas en cualquier
  rotación del motivo**, como el tartamudeo (5.3). En
  `(AC)×20 GC (AC)×20 AT (AC)×5` la tirada más larga es la central,
  `C(AC)×20A`, de 21 unidades de `CA`, y sus alelos ganan o pierden `CA`
  tras la `G`; contadas solo en fase serían tres tiradas de 20, 20 y 5.
- **Registro de microsatélite fundido con otro sitio:** si otro sitio
  comparte una base con el ancla o el tracto sin entrar en el tracto, va en
  el mismo registro, que tampoco se recorta. Un SNP en el ancla no alarga
  `REF`. Una deleción que acaba en el ancla lo alarga por delante: en
  `REF=TCCGAAAAAAAAA`, con `ALT` como `TAAAAAAA`, la deleción `TCCG>T`
  borra `CCG`, ancla incluida, y el tracto son las nueve `A`. Una deleción
  anclada en la última base del tracto lo alarga por detrás. Dos
  microsatélites pegados (el ancla del segundo es la última base del
  primero) dan `RN=2`, y cada `ALT` lleva `RUS`, `RUL`, `RUC` y `RB` de los
  dos, en orden. En estos registros la regla de arriba no vale: `RUC` y `RB`
  siguen dando el tracto de cada `ALT`, pero las unidades de la referencia
  hay que contarlas en el tracto de `REF`, sin lo que va antes del ancla ni
  lo que sigue al tracto. Con `write_tracts = true`, la lista de
  microsatélites (5.6) dice dónde está ese tracto, y con ella se sabe qué
  registros están fundidos.
- **Estructurales**, cada uno en su registro, con `SVTYPE` (`DEL`, `INS`,
  `DUP`, `INV`), `SVLEN` y, en duplicaciones, `CN` (copias en la copia que la
  lleva). `SVLEN` es siempre positivo (VCF 4.5), también en las deleciones.
  Hasta 1000 pb de cambio (en una duplicación, lo añadido) van
  **explícitos**; por encima, **simbólicos** (`<DEL>`, `<INS>`,
  `<DUP:TANDEM>`, `<INV>`) con `END`. La duplicación en tándem explícita es
  una inserción tras el anclaje; la inversión explícita no lleva anclaje
  (`POS` es la primera base invertida); la duplicación dispersa es
  `SVTYPE=INS` con `ORIGIN=contig:inicio-fin`, la región copiada. Una
  duplicación **simbólica** (en tándem o dispersa) cuya copia añadida va
  invertida y complementada lleva además la marca `INVDUP` (sin valor), que
  la cabecera declara solo si hay alguna; VCF 4.5 no tiene un campo
  estándar para esto. En las explícitas, la orientación se ve en la
  secuencia. Dos duplicaciones simbólicas que solo difieren en la
  orientación van en registros distintos. **El tramo duplicado**, en cada
  forma. En las de tándem, `SVLEN` es la longitud del **cuerpo** en la
  referencia, no lo añadido: sin divergencia ni *indels* de la copia dentro
  del cuerpo, con `CN = 3` lo insertado mide 2 × `SVLEN`; con ellos, lo
  insertado puede medir otra cosa, pero el tramo de la tabla sigue valiendo.
  En la dispersa, `SVLEN` es lo insertado en la copia (con sus cambios y la
  divergencia), y el tramo es `ORIGIN`. Los registros explícitos no llevan
  `END` en `INFO`: el implícito es `POS` más la longitud de `REF` menos 1,
  que en estos es `POS`.

  | Forma | Cómo sale | Tramo duplicado (base 1, cerrado) |
  |---|---|---|
  | En tándem, explícita (lo añadido, `SVLEN × (CN − 1)`, hasta 1000 pb) | `SVTYPE=DUP`; `ALT` = ancla + cuerpo repetido `CN − 1` veces (complementario inverso si va invertida); sin `END` | `POS + 1` a `POS + SVLEN` |
  | En tándem, simbólica | `<DUP:TANDEM>`, `END = POS + SVLEN` | `POS + 1` a `END` |
  | Dispersa (explícita o simbólica) | `SVTYPE=INS` en el ancla del destino (la simbólica, con `END = POS`) | `ORIGIN` |
- **Varios registros en una posición**, solo con estructurales: primero el
  de las variantes pequeñas, después los estructurales.
- **Alelo `*`:** lo lleva la copia cuya deleción (estructural o pequeña)
  borró la base de `POS`. Si la conserva y solo pierde la cola, lleva 0;
  inversiones y duplicaciones no borran y dan 0. En un microsatélite el `*`
  lleva `RN=0`; en un estructural, `SVLEN` y `CN` llevan `.` para él.
  **Excepción:** lo que borra una copia en un registro que lleva un
  microsatélite no le da `*` en los registros estructurales que caen
  dentro, tampoco la parte que no es tracto (una deleción corriente pegada
  al ancla que salió fundida con él): la copia lleva 0 aunque haya perdido
  esa base. `bcftools consensus` rehace la copia igual, porque el cambio
  ya está aplicado.

Comprobación opcional, con `[output] haplotypes = true`: `bcftools
consensus` reproduce cada copia del FASTA de haplotipos. Solo cambia el
nombre de los registros (`>chr1` frente a `>P1_03#1#chr1`), y el FASTA de
haplotipos trae todas las copias juntas. Para la copia 1 de `P1_03`:

```bash
bcftools consensus -H 1 -s P1_03 -f reference.fa truth.vcf.gz \
  | sed 's/^>/>P1_03#1#/' \
  | cmp - <(awk '/^>/ {keep = index($0, "#1#") > 0} keep' haplotypes/P1_03.fa)
```

Vale salvo con alelos simbólicos distintos de `<DEL>`, que `consensus` no
admite (y a veces se salta sin dar error, por ejemplo si la copia lleva
además un SNP en el ancla del simbólico: entonces la secuencia no es la
copia). Por cada
registro en que la copia lleva `*`, `consensus` avisa `The site … overlaps
with another variant, skipping...` en el error estándar: es lo esperado
(se salta el `*`, porque la deleción que borró esa base ya está aplicada),
y con muchas deleciones son cientos de avisos. Con `bcftools` 1.24,
`consensus` **falla entero**, para todas las copias (`Todo: GT field
represented with BCF_BT_INT8, too many alleles at …`), si algún registro
lleva más de 62 alelos alternativos. `gps` admite hasta 255 por locus
(un locus compuesto, o un microsatélite con su abanico) y escribe registros
así en escenarios muy densos (por ejemplo, ploidía 6 y miles de privadas
por Mb). Un registro que funde dos loci puede llevar más de 255: por
ejemplo, un microsatélite muy variable y un SNP en su base de anclaje, con
miles de individuos. Está bien escrito, pero `consensus` no puede con él.
En todos esos casos esta comprobación no se puede hacer, y la copia es la
del FASTA de haplotipos.

### 5.2. Haplotipos

`haplotypes/<individuo>.fa`: un registro por copia y secuencia, llamado
`individuo#copia#secuencia` (`>P1_1#2#chr1`), con todo aplicado; de ahí
salen las lecturas. Sin comprimir: algo más de 1 byte por base, copia e
individuo.

**De cada haplotipo a la referencia: `haplotypes/<individuo>.chain`.** Con
`chain = true` en `[output]` (con `haplotypes` o sin él, y también con
`--no-reads`), un fichero por individuo en formato **chain** de UCSC, el
que leen `liftOver` y `CrossMap`, sin comprimir. Dice, tramo a tramo, de
qué bases de la referencia sale cada base de cada haplotipo. Sirve para
llevar a la referencia el origen de cada lectura, que el nombre da sobre el
haplotipo, y comparar con donde la deja tu mapeador (receta al final de
5.3). Coordenadas en base 0, como manda el formato (el nombre de lectura va
en base 1: resta 1).

- El objetivo (`tName`) es el haplotipo, con su nombre del FASTA
  (`P1_1#2#chr1`), y la consulta (`qName`), la secuencia de `reference.fa`:
  `liftOver` lleva posiciones del haplotipo a la referencia.
- Por haplotipo, primero la cadena **principal** (hebra `+`, su misma
  secuencia): todo lo que sigue en su sitio. Una deleción es un hueco en la
  referencia; lo insertado (un `INS`, un *indel* pequeño) es un hueco en el
  haplotipo que ninguna cadena cubre: no viene de ningún sitio.
- Una **inversión** da otra cadena, en hebra `-`, sobre su cuerpo. Cada
  repetición que añade una **duplicación** da otra, sobre su cuerpo o su
  origen (el de una dispersa puede estar en otra secuencia), en `-` si va
  invertida. Las copias de una duplicación **apuntan al mismo sitio** de la
  referencia: es la verdad, y tu mapeador tiene ahí una ambigüedad legítima.
  La divergencia de las repeticiones añadidas va dentro, también en las
  simbólicas (que el VCF no expresa).
- Los cambios de base no cortan los tramos (el formato no anota bases
  distintas). Un *indel* en una tirada o en un microsatélite va **a la
  izquierda**, donde lo pone `bcftools norm`.
- En hebra `-`, las posiciones de la referencia cuentan sobre la
  complementaria inversa (`qSize − 1 − x`), como en cualquier chain.

### 5.3. Lecturas y nombre de lectura

Calidades Phred+33. R1 y R2 de una pareja llevan el **mismo nombre**, sin
`/1` ni `/2`, con el origen verdadero en campos separados por `:`:

```
@P1_1:2:chr1:23873:+:24068:-:1:1:-
 individuo:copia:secuencia:inicio_R1:hebra_R1:inicio_R2:hebra_R2:pareja[:familia][:quimera]
```

- `inicio_R1`, `inicio_R2`: base más a la izquierda de cada lectura **en el
  haplotipo de esa copia** (base 1), no en la referencia; el inserto es
  `|inicio_R1 − inicio_R2| +` longitud de lectura. Es entero: su longitud se
  sortea de un normal de media `insert_mean` y desviación `insert_sd`
  redondeado a enteros y truncado a `[insert_min, insert_max]` (cuando el
  truncamiento recorta, la masa se reparte entre los enteros del intervalo
  con el peso del normal), y cada longitud pesa además por las posiciones
  donde cabe el fragmento en cada haplotipo (`S − L + 1` en uno de `S`
  bases). Por eso en secuencias de pocos cientos de bases sale más corto
  que lo pedido: con 40 secuencias de 500 pb y el inserto por omisión, la
  media esperada es 347,35 (unas `σ² / (S − μ)` bases menos); con 20 kb,
  0,02 menos. Si la media esperada se aleja más de un 1 % de `insert_mean`,
  `gps run` avisa (sección 6). Hebra `+`: la lectura es
  el haplotipo tal cual; `-`: su complementario inverso. Con `errors =
  false`, sin tartamudeo ni quimera, cada lectura es exactamente ese trozo.
- `pareja`: número de la pareja en su individuo de origen.
- `familia`, solo con `[reads.pcr]`: número de la primera pareja de su
  familia (el propio si no es duplicado). Misma familia = duplicados de PCR.
- `quimera`, solo con `[reads.chimeras]` y siempre el último: `-`, o
  `copia,secuencia,inicio,unión` (un solo campo): el segundo trozo empieza en
  `inicio` de ese haplotipo y el primero tiene `unión` bases desde el inicio
  menor. Quien use solo los campos de siempre debe descartar las parejas
  cuyo último campo no sea `-`.
- Sin PCR ni quimeras, 8 campos; con una de las dos, 9; con las dos, 10.
- **Salto de índice y contaminación:** la pareja que acaba en el fichero de
  otro individuo **conserva el nombre de su donante**, al final del fichero.
  En `P1_03_R1.fastq.gz`, lo que no empieza por `P1_03:` es ajeno.
- **Picard `MarkDuplicates`** acepta los nombres y marca las familias de la
  PCR, pero avisa una vez de que no entiende el nombre y no busca
  duplicados ópticos (no los hay en datos simulados). Con
  `--READ_NAME_REGEX null` no lo intenta y no avisa.
- **Qué tartamudeó cada pareja: `reads/<individuo>_stutter.tsv`.** Con
  `write_events = true` en `[reads.stutter]`, una fila por pareja y tracto
  que tartamudeó en la molécula que se leyó, sin comprimir. Las lecturas no
  cambian ni un byte. Columnas:

  | Columna | Qué es |
  |---|---|
  | `pair` | El número de pareja del nombre |
  | `family` | La familia de PCR del nombre; `.` sin PCR |
  | `piece` | `2` si el tracto está en el segundo trozo de una quimera; si no, `1` |
  | `copy`, `sequence` | El haplotipo del tracto (en el segundo trozo, el del último campo del nombre) |
  | `tract_start` | Primera base del tracto en ese haplotipo (base 1, como el nombre), aunque la molécula solo lleve una parte |
  | `tract_end` | Última base del tracto en ese haplotipo (base 1, incluida), también del tracto entero. Desde la versión 0.5.1: hasta entonces la tabla tenía once columnas |
  | `repeat_sequence`, `repeat_position` | El microsatélite en la referencia: su secuencia y su base de anclaje, que es la `POS` de su registro en la verdad (salvo si se funde con un cambio que empieza antes: el registro que lo cubre). Un microsatélite que todos llevan como la referencia no tiene registro y tartamudea igual |
  | `motif` | El motivo con que se leyó el tracto: invertido y complementado dentro de una inversión o de una duplicación invertida |
  | `steps` | Paso sin PCR: −3, −2, −1, 1, o 0 si no hubo |
  | `clonal_steps` | Paso neto heredado de la PCR que se escribió; 0 sin PCR o si no cupo |

  Las filas van en orden de pareja, de trozo y de tracto, y en la tabla del
  individuo del **nombre**, también si la pareja salta o contamina, o si la
  contaminación la sustituye (esa no está en ningún fichero): la tabla
  describe las parejas sorteadas, como `stutter_events`. Las filas con
  `steps` distinto de 0 son `stutter_events` del individuo; las de
  `clonal_steps`, su `clonal_net_steps_written`. Sin errores
  (`errors = false`), cada lectura es su haplotipo con esos pasos: en cada
  tracto, primero el clonal y después el otro, cada uno en la tirada pura
  más larga del motivo (la de la izquierda si empatan) dentro de la parte
  de `tract_start` a `tract_end` que cae en la molécula, donde se añaden o
  quitan unidades al principio. Las unidades de una tirada se cuentan **en
  cualquier rotación del motivo**: en un tracto de `AC`, `CACACACA` son 4
  unidades, y ganar una unidad repite la que empieza la tirada (`CA`). En
  `(AC)×20 GC (AC)×20 AT (AC)×5` la tirada que tartamudea es la central,
  `C(AC)×20A` (21 unidades de `CA`), no la primera: contadas solo en fase
  serían 20, 20 y 5. Los alelos de los individuos siguen la misma regla
  (5.1). En un tracto impuro (`A×13 CC A×40`) esa
  tirada puede estar lejos de `tract_start`: por eso hace falta `tract_end`.
  **No toda fila se ve en una lectura:** la tabla lleva los pasos de la
  molécula entera, también los que caen en el centro del inserto, entre las
  dos lecturas. Un tracto se ve en R1 o R2 si alguna de sus bases cae en las
  primeras o en las últimas `L` bases de la molécula (`L`, la longitud de
  lectura). Sin quimera, y salvo las pocas bases que corren los pasos de
  la propia molécula, eso es que `[tract_start, tract_end]` toque
  `[mín, mín + L − 1]` o `[máx, máx + L − 1]`, con `mín` y `máx` los dos
  inicios del nombre. Para contar «cuántos microsatélites tartamudean en lo
  que se lee», filtra así antes de contar pares distintos de
  `repeat_sequence` y `repeat_position`.
- **Longitud del nombre:** lleva el identificador del individuo y el de la
  secuencia (dos veces en una quimera). SAM y BAM no admiten nombres de más
  de 254 caracteres, y `gps` no los escribe: antes de las lecturas de cada
  individuo calcula el nombre más largo que puede tener (con sus
  identificadores, la longitud de sus haplotipos y su número de parejas) y,
  si pasa de 254, falla con un error que nombra al individuo, sin dejar
  salida. Lo verás solo con identificadores de muchas decenas de
  caracteres: acórtalos.

**Profundidad: cuánto sale en cada sitio.** El número de parejas de cada
individuo sale de la cobertura y de la longitud total de las secuencias
(`cobertura × L / (2 × longitud de lectura)`, con `L` la suma de las que
alcanzan `insert_min`), así que la profundidad **media sobre todas sus
bases** es la pedida. Pero cada fragmento se coloca
entre las posiciones donde cabe entero: una secuencia de `S` bases recibe
fragmentos de longitud `F` en proporción a `S − F + 1`, no a `S`, y
ninguno más largo que ella. Por eso los extremos de cada secuencia (sus
primeras y últimas `F` bases, unas 350) quedan por debajo de lo pedido, y
el **interior**, en todas las secuencias por igual, por encima: en torno a
`cobertura × Σ S / Σ (S − F + 1)`. Con secuencias largas no se nota; con
muchas cortas (regiones de pocos kb), sí. Medido con la versión 0.8.0 a
30×, con el inserto por omisión, contando la profundidad de cada individuo
desde el origen de los nombres de lectura:

| Referencia | Interior (a 450 pb o más de cada extremo) | 100 primeras y últimas bases | Media |
|---|---:|---:|---:|
| Una secuencia de 1 Mb | 30,0 | ≈ 5 (de 4,4 a 5,8 según la semilla: son solo 200 posiciones por individuo) | 30,0 |
| 100 secuencias de 5000 pb | 32,2 | 5,5 | 30,0 |
| 100 de 1000 pb y 20 de 10 000 pb | 34,9 (media de las cortas, 22,7; de las largas, 33,7) | 5,9 | 30,0 |
| 500 secuencias de 1000 pb | 46,0 | 7,8 | 30,0 |

Si vas a medir la cobertura en el interior de regiones cortas, cuenta con
ese exceso; en esos cuatro casos la cuenta, con `F` la media del inserto,
dio lo medido con una décima de diferencia como mucho. La profundidad de una posición es **casi de
Poisson**: sin PCR, su varianza entre su media sale de 0,98 a 1,00 en esos
escenarios. La PCR la dispersa (1,25 con `duplicate_fraction = 0.1`, 10
ciclos y eficiencia 0,9, sin curva de GC), y una `gc_curve` no neutra la
hace depender del GC de cada tramo: con la curva
`[[0.35, 0.8], [0.5, 1.0], [0.65, 0.8]]` sobre una referencia de bloques
de 10 kb con GC de 0,35, 0,50 y 0,65, la profundidad fue de 21, 48 y 21,
y la razón de toda la secuencia, 6,6 (dentro de cada bloque, de 1,2 a 1,4).
Aparte de la PCR y su curva de GC, el modelo no dispersa la profundidad:
si tu dato real está más disperso, `gps` no lo imita.

**Mapear las lecturas y compararlas con su origen.** `gps` no escribe BAM:
mapea con tu mapeador, por ejemplo desde el lote, con `--after` (sección
3.2). Con minimap2 y samtools, un BAM ordenado e indexado por individuo, con
su grupo de lecturas:

```bash
gps batch plantilla.toml tabla.tsv --output lote --seed <64 hex> --jobs 4 --after '
  set -e
  cd "$GPS_SCENARIO_DIR/reads"
  for r1 in *_R1.fastq.gz; do
    id=${r1%_R1.fastq.gz}
    minimap2 -ax sr -t 2 -R "@RG\tID:$id\tSM:$id" ../reference.fa "$r1" "${id}_R2.fastq.gz" \
      | samtools sort -o "$id.bam" -
    samtools index "$id.bam"
  done'
```

Cuesta de 3 a 11 veces la simulación (medido en R0 y R1 con 8 hilos), y
`bytes` de `batch.tsv` cuenta los BAM. Para saber dónde está en la
referencia el origen de cada lectura, pasa los inicios del nombre a un BED
sobre el haplotipo (base 0) y llévalo a la referencia con su chain
(`[output] chain = true`). Con lecturas de 150 pb, para `P1_03`:

```bash
zcat reads/P1_03_R1.fastq.gz | awk -v L=150 'NR % 4 == 1 {
    name = substr($1, 2); split(name, f, ":"); hap = f[1] "#" f[2] "#" f[3]
    print hap "\t" f[4] - 1 "\t" f[4] - 1 + L "\t" name "/1\t0\t" f[5]
    print hap "\t" f[6] - 1 "\t" f[6] - 1 + L "\t" name "/2\t0\t" f[7] }' > origen.bed
liftOver -minMatch=0.5 origen.bed haplotypes/P1_03.chain origen_referencia.bed sin_origen.bed
```

Une `origen_referencia.bed` con el BAM por el nombre (`/1` es R1).
`liftOver` da una línea por lectura (lo que cruza un hueco sale como un
solo intervalo, si conserva la mitad de sus bases). Con **CrossMap**
(probado con la 0.7.4), `CrossMap bed --chromid n haplotypes/P1_03.chain
origen.bed origen_referencia.bed`: sin `--chromid n` escribe `1` en vez de
`chr1`, y una lectura que cruza un hueco del chain (un *indel*, una
ruptura) sale partida en **varias líneas** con el mismo nombre, una por
tramo, así que para unir por el nombre hay que quedarse con una (la
primera, por ejemplo) o juntarlas. Lo que
queda en `sin_origen.bed` cae en lo nuevo (una inserción) o cruza una
ruptura de un estructural; una lectura de una repetición añadida sale en el
cuerpo u origen de su duplicación. Con salto de índice o contaminación,
filtra antes las líneas cuyo individuo (primer campo) no es el del fichero,
o usa el chain de su individuo; con quimeras, descarta las parejas cuyo
último campo no es `-` (o trata su segundo trozo aparte). `liftOver` y
`CrossMap` no son parte de `gps` ni de sus pruebas: las pruebas comprueban
el chain con un juez propio que rehace cada haplotipo desde la referencia.
Las dos recetas se probaron a mano el 14/11/2026 sobre un escenario con
inversiones y deleciones.

### 5.4. `scenario.json`

`parameters` (todos los parámetros efectivos, con los valores por omisión),
`counts` (recuentos del escenario), `individuals` (uno por individuo, en
orden), y `program`, `version`, `seed`, `random_algorithm`. Con fundadores hay
además un bloque `founders` (sección 5.7).

Los recuentos generales están siempre, con `null` o 0 cuando la capacidad
no está activa (`counts.pcr`, `counts.microsatellites`, `counts.structural`,
`counts.generated`, `counts.supplied`, `pcr_duplicates`…): para saber si
hubo PCR, mira si `counts.pcr` es `null`, no si la clave existe. Solo
aparecen con su sección `counts.private`, `roh`, `chimeras`,
`index_hopping`, `contamination` y `read_pairs_in_files`, y en
`individuals[i]`, `read_pairs_in_file`, `index_hopping`, `contamination`,
`chimeras`, `private`, `roh`, `inbreeding` (solo si alguna población lleva
`individual_inbreeding`; con `inbreeding` de población, la F está en los
parámetros de la población y no en cada individuo) y, con PCR,
`clonal_net_steps_written`. Con una lista de tramos de homocigosis,
`counts.roh.listed` cuenta sus filas (aparte de `drawn`, los sorteados) y
`parameters.roh.list` da su nombre; sin sorteo, `parameters.roh` tiene la
media y las longitudes a `null`.

| Pregunta | Clave |
|---|---|
| Fracción de duplicados de PCR | `counts.pcr.duplicate_fraction_realized` (y `…_requested`, la pedida: con `early_cycles` y `efficiency` menor que 1 la realizada sube sobre ella, y `gc_curve` no neutra la baja; con los dos, el signo depende de cuál pese más; sección 4, fila de `[reads.pcr]`) |
| Cuántos estructurales de cada clase | `counts.structural.deletions`, `insertions`, `tandem_duplications`, `inversions`, `dispersed_duplications` (`counts.deletions` son las deleciones **pequeñas** de la matriz). Incluyen, por copia, los ligados de los fundadores, que `counts.structural.founders` da aparte (sección 5.7) |
| Tartamudeo | `individuals[i].stutter_events` (sin PCR) e `individuals[i].clonal_net_steps_written` (clonal, con PCR; su suma es `counts.pcr.clonal_net_steps_written`) |
| Microsatélites | `counts.microsatellites.loci`, `planted`, `planted_not_detected`, `retired` (ver abajo), `absorbed_sites`. Con fundadores, además `founders.counts.microsatellites` (sección 5.7) |
| Contaminación de cada individuo | `individuals[i].contamination.fraction` (la usada: sorteada, indicada o 0) y `fraction_realized`; con donante indicado, también `donor` |

Los nombres de las claves dicen lo que cuentan. Conviene saber que `sites`,
`snps`, `insertions` y `deletions` cuentan los sitios compartidos de la
matriz, se escriban o no en el VCF (`vcf_records` cuenta los registros),
**sin** los que absorbe un microsatélite, que van aparte en
`microsatellites.absorbed_sites` (con 1500 SNP pedidos pueden salir 1346 en
`snps` y 154 absorbidos: ver abajo, «La suma de SNP»);
`read_pairs` son las parejas sorteadas y `read_pairs_in_files` las que hay
en los ficheros (solo con salto de índice o contaminación; difieren con
contaminación); y que en `individuals[i]`
están, entre otros, `alternate_alleles_per_copy`, `pcr_duplicates`,
`stutter_events`, la F usada (`inbreeding`, con `individual_inbreeding`) y
los tramos de homocigosis (`roh.runs`, con secuencia, inicio y fin).

`alternate_alleles_per_copy` cuenta, por copia, **loci** con un alelo
distinto de la referencia (sitios de la matriz, también los suministrados y
las privadas, y microsatélites), no registros del VCF ni estructurales: un
microsatélite y un SNP en su ancla, de la misma copia, salen en un registro
y cuentan 2. Una copia que en un registro queda como la referencia aunque
lleve cambios en él no lleva alelo ahí: esos loci no se le cuentan, y la
copia cuenta una vez como **nula**. Va a `counts.supplied.net_null_copies`
si interviene algo suministrado (por ejemplo, una inserción y una deleción
escritas sin normalizar en dos registros de la forma `genotypes`, o que se
anulan dentro de un microsatélite que las absorbe); si no, a
`counts.microsatellites.net_null_copies`, cuando un alelo de microsatélite y
una variante generada o privada pegada a su tracto juntos dan la referencia
(raro: 13 de unos 58 000 escenarios pequeños y densos, de 20 a 45 bases
con tractos, medidos el 05/12/2026 con la 0.6.0; con la 0.5.3, 8, porque
dejaba dos registros que se anulan cuando la variante es una inserción
justo delante del registro del microsatélite).

**La suma de SNP.** Con `snps` y sin variantes suministradas,
`counts.snps + counts.microsatellites.absorbed_sites` es **exactamente** lo
pedido: lo generado que absorbe un microsatélite son siempre SNP (un
*indel* generado no cae en un tracto ni en su base anterior), y los SNP de
un tracto retirado siguen en `snps`. Excepción: un espectro que da
frecuencia 0 en todas las poblaciones (un componente `fixed = 0.0`)
descarta esos sitios, y van a `counts.sites_dropped_all_zero`, que no
separa SNP de *indels*. Con variantes suministradas, `absorbed_sites`
cuenta también las suyas que caen en un tracto (SNP o *indels*), sin
distinguirlas, y la suma ya no es lo pedido.

**Qué se puede rehacer de `alternate_alleles_per_copy` desde la verdad.**
Cuenta, por copia, los registros sin `SVTYPE` en que la copia lleva un
alelo que no es `0` ni `*`. Si la verdad no tiene registros fundidos
(`counts.vcf_fused_records = 0`), esa cuenta es exactamente
`alternate_alleles_per_copy`, porque cada registro lleva un solo locus. Si
los tiene, es una **cota inferior**: un registro fundido puede llevar en un
mismo alelo varios loci (un microsatélite y un SNP en su ancla, o una
deleción que acaba en el ancla y el alelo del tracto: cuentan 2), y la
verdad no dice cuántos lleva cada `ALT`. En escenarios densos (1000 SNP y
1000 *indels* en 100 kb, 20 individuos, con microsatélites `AC` plantados)
se queda unas decenas de loci por debajo: 77 en unos 43 000 con la 0.6.0
(151 con la 0.5.3). Sin microsatélites, en ese mismo escenario, ninguno
desde la 0.6.0 (80 en unos 39 000 con la 0.5.3, que fundía una inserción y
el sitio de detrás). Con la lista de microsatélites (5.6) se sabe qué
registros con `RUS` son fundidos y dónde está su tracto en `REF`, pero no
cuántos loci lleva cada `ALT`.

**Microsatélites retirados.** `counts.microsatellites.retired` cuenta los
tractos detectados que **no** quedan como microsatélite: un locus de la
matriz los toca sin caber entero en ellos (por ejemplo, una deleción que
cruza su borde), un locus toca dos tractos a la vez (por ejemplo, una
inserción justo entre dos tractos pegados que cabe en los dos: se retiran
los dos), las frecuencias de lo que absorberían suman más de 1 en alguna
población, mezclan alelos dados por copia (`genotypes` o `changes`) con
alelos sorteados, o, dados por copia, darían más de 256 alelos. Con
`genotypes` o `changes` se mira además cada cambio tal como lo das, como
los sitios de `tsv`: **desde la versión 0.8.0**, una copia con una
deleción que acaba en el ancla del tracto (que borra la base de antes) y
una inserción en ese ancla lo retira, como ya hacían las frecuencias; hasta
la 0.7.0 el tracto quedaba como `locus` y deslizaba. Lo mismo con un SNP
en el ancla y una inserción en el ancla. Una inserción delante de una
tirada de bases iguales que sigue en la primera base del tracto no lo toca,
en ninguna forma (hasta la 0.9.0, con `genotypes` o `changes` lo retiraba,
y con `tsv` no). Excepción: los cambios de una
copia que se anulan entre sí (una inserción y la deleción que la deshace)
dejan esa copia como la referencia y solo se miran si otra copia cambia
esas mismas bases. Así, con una `86 A>ATCTC` y una `86 ATCTC>A` en una
copia, delante de un `(CT)×6`, el tracto queda como `locus`; si otra
copia lleva además un SNP en ese tramo, se retira. Con `tsv` se retira
siempre. La verdad es correcta en los dos casos. Sus variantes
siguen en la matriz como sitios corrientes (sus SNP cuentan en `snps`), sin
registro de microsatélite ni `RUC`. Un tracto retirado **no desliza ni
tartamudea en ningún individuo**, tampoco en las copias que lo llevan
intacto: quien mida el tartamudeo buscando tractos en las lecturas o en los
haplotipos lo encontrará como un tracto más que nunca tartamudea. `scenario.json` dice cuántos se retiraron, no cuáles; la lista de microsatélites (5.6) dice cuáles.

Con `[founders]`, un tracto se retira además si tiene más de 256 alelos
distintos (`founders.counts.microsatellites.too_many_alleles`, también incluido
en `retired`). Las claves `slippage_steps_…` quedan a 0, y en
`parameters.microsatellites`, `mean_steps` y `slippage_limitations` son
`null`.

Con contaminación, también `read_bases`, `sequencing_errors`,
`pcr_duplicates`, `stutter_events`, `clonal_net_steps_written` y
`chimeras.chimeric_pairs` (en `counts` y, los que están, por individuo)
cuentan las parejas **sorteadas** por cada donante, no las de los ficheros: una pareja sustituida no está en ninguno
y una copiada está en dos. Sin contaminación cuadran con los ficheros.

Con donantes indicados, `parameters.reads.contamination.donors` repite la
lista y cada receptor lleva `contamination.donor`. Sin contaminación al azar,
`parameters.reads.contamination` tiene `model`, `min` y `max` a `null`, y
`counts.contamination`, `fraction_min`, `fraction_max` y
`fraction_drawn_mean`; con ella, `fraction_drawn_mean` es la media de las
fracciones sorteadas (sin las indicadas).

`zero_coverage_sequences` lista las secuencias de las que no salió ninguna
pareja en ningún individuo, ni como primer trozo ni como segundo trozo de
una quimera: las que quedan por debajo del inserto mínimo en todas las
copias (los *indels* y los estructurales cambian la longitud de cada
copia, así que no basta con mirar la referencia) o, con muy poca
cobertura, las que no recibieron ninguna por azar. Con quimeras, una
secuencia más corta que el inserto mínimo puede dar segundos trozos, que
salen en las lecturas, y entonces no está en la lista (desde la versión
0.5.1; antes salía en ella). El número de parejas
de cada individuo se calcula con la longitud de la referencia de las
secuencias que alcanzan el inserto mínimo.

**Tartamudeo.** `stutter_events` cuenta pasos de tartamudeo sin PCR, uno por
pareja y tracto: **no** es el número de microsatélites distintos, y un paso
en el centro del inserto no se ve en ninguna lectura. Con PCR,
`individuals[i].clonal_net_steps_written` da los pasos netos del
tartamudeo clonal escritos en las parejas de cada individuo (también por
pareja y tracto), y `counts.pcr.clonal_net_steps_written`, su suma;
`counts.pcr.clonal_lineage_slips` cuenta los resbalones de la genealogía de
la PCR (por copia, ciclo y tracto, se escriban o no) y no es comparable con
los anteriores. Los alelos de cada individuo (línea germinal) están en el
VCF.

Qué pareja tartamudeó, en qué microsatélite y cuántos pasos lo da la tabla
`reads/<individuo>_stutter.tsv` (`write_events = true`, sección 5.3), también
con errores. Con la clave, `parameters.reads.stutter.write_events` vale
`true`; sin ella no aparece. Lo mismo con el chain: `parameters.chain`, solo
con `chain = true`.

Microsatélites de `P1_03` con algún alelo distinto de la referencia:

```bash
bcftools query -s P1_03 -i 'INFO/RUL>0 && GT!="0|0"' -f '%CHROM\t%POS\t[%GT]\n' truth.vcf.gz
```

### 5.5. `batch.tsv`

Una fila por escenario: `scenario_id`, `seed`, `status` (`complete` o
`failed`), `seconds` (de `gps run` más `--after`), `bytes` (tras
`--after`), `vcf_blake3` (huella de `truth.vcf.gz` antes de `--after`),
`config_hash` (huella de reanudación) y `error`. Las filas que salen de la tabla se conservan al
final.

### 5.6. `microsatellites.tsv`

Con `write_tracts = true` en `[microsatellites]`, una fila por **tracto
detectado** en `reference.fa`, en su orden (por secuencia y posición), y
lo que fue de él. Sirve para saber qué tractos se retiraron, cuáles no
tienen registro en la verdad porque todas las copias llevan el alelo de la
referencia (donde un llamador puede dar un falso positivo de longitud) y
dónde está el tracto de un registro fundido. Sin la clave no se escribe y
ningún otro fichero cambia; con ella, el resto sale idéntico salvo
`parameters.microsatellites.write_tracts = true` en `scenario.json`. El
fichero existe aunque no haya ningún tracto (solo la cabecera), y se
escribe también con `--no-reads`.

Columnas, separadas por tabuladores, con cabecera; posiciones de la
referencia en **base 1 y cerradas**, como el VCF:

| Columna | Qué es |
|---|---|
| `sequence` | Secuencia |
| `anchor` | Base de anclaje, la anterior al tracto: `start − 1`. Es la `POS` del registro del microsatélite si no está fundido con un cambio que empieza antes, y la `repeat_position` de la tabla de tartamudeo (5.3) |
| `start`, `end` | Primera y última base del tracto |
| `motif` | El motivo, el `RUS` del registro |
| `reference_units` | Unidades en la referencia, `(end − start + 1) / longitud del motivo`, escritas como `RUC` (`12`, o `48.5` en un `(AC)×40 T (AC)×8`) |
| `fate` | `locus` si es un microsatélite de la verdad, tenga registro o no; `retired` si se retiró (5.4) |
| `absorbed_sites` | Sitios de la matriz que absorbió como alelos suyos (generados o suministrados); 0 si se retiró. Con `[founders]` solo puede absorber lo suministrado: los alelos que da msprime no cuentan aquí |

Las filas cuadran con `counts.microsatellites`: son `detected`; las de
`locus`, `loci`; las de `retired`, `retired`; y la suma de
`absorbed_sites`, `absorbed_sites`.

**Con la verdad.** El registro de un tracto `locus`, si lo tiene, es el
registro con `RUS` cuyo `REF` contiene el tracto entero; dentro de `REF`,
el tracto ocupa las bases `start − POS + 1` a `end − POS + 1`, y con
`RN=2` el orden de `RUS` es el de las filas. Un registro con `RUS` está
**fundido** si cumple una de estas cuatro condiciones: su `POS` no es el
`anchor` de su primer tracto (una deleción que acaba en el ancla); su `REF`
acaba después del `end` del último (una deleción anclada en la última base
del tracto); algún `ALT` que no es `*` no empieza por la primera base de
`REF` (un SNP en el ancla, que no alarga `REF`); o lleva más de un tracto
(`RN=2`, dos tractos pegados). Son los que cuenta
`counts.vcf_fused_records` entre los registros con `RUS` (comprobado en
los casos de la entrega 14 y sus variantes); un SNP o un
*indel* absorbido por el tracto es un alelo del microsatélite y no lo
funde. Ejemplo: un `A×12` en 505-516 tras `TCCG`
y la deleción `501 TCCG>T` dan la fila `chr1 504 505 516 A 12 locus 0` y
el registro `501 TCCGAAAAAAAAAAAA`, con el tracto en las bases 5 a 16 de
`REF` (12 unidades, no las 15 que daría la regla de 5.1). Dos tractos
pegados dan dos filas, y el `anchor` del segundo es el `end` del primero.
Un tracto `locus` sin registro con `RUS` lo llevan todos como la
referencia, y tartamudea igual; uno `retired` no tiene registro de
microsatélite y no tartamudea.

### 5.7. Salida con fundadores

La verdad, los haplotipos, el chain y las lecturas son los de siempre. Los
SNP e *indels* de los fundadores cuentan en `counts.sites`, `counts.snps`,
`counts.insertions` y `counts.deletions`, como los de la matriz. Los
estructurales ligados se suman, por copia, a las clases `deletions` e
`insertions` de `counts.structural`, junto a los de `[structural]`, y también
a `vcf_records`. La clave `counts.structural.founders` da aparte los ligados
(por copia), así que lo de `[structural]` es la clase menos esa parte. Con
`structural_rate` mayor que 0, `counts.structural` existe aunque no haya
`[structural]`, y solo entonces aparece `founders`.

Los **microsatélites** son los de siempre: `counts.microsatellites`,
`microsatellites.tsv` y los registros con `RUS` se leen igual (5.1, 5.4 y
5.6), aunque sus alelos los dé msprime. Las claves que añaden los fundadores
están en la tabla de abajo y solo aparecen con `[microsatellites]`.

**El bloque `founders` de `scenario.json`** (sin `[founders]` no existe y el
resto del fichero no cambia):

| Clave | Qué es |
|---|---|
| `model` | `file` (nombre del fichero demes), `blake3` (su huella), `filled` (el modelo ya relleno) y `parameters` (los valores de los huecos) |
| `sizes` | `"effective"`: los tamaños son efectivos |
| `snp_rate`, `indel_rate`, `structural_rate`, `recombination_rate` | Las tasas. Con mapa, `recombination_rate` es `null` y hay además `recombination_map` (`file` y `blake3`) |
| `structural` | `insertion_fraction`, `min_length` y `max_length` usados; `null` sin `structural_rate` |
| `helper` | `runner` (`uv` o `python`) y `versions` de Python, msprime, tskit, demes y numpy |
| `microsatellite_rate` | La tasa, por repetición y generación |
| `trees` | Si se escribió la genealogía |
| `sequences` | Por secuencia: `id`, `ancestry_seed` y `mutation_seed` (las semillas de msprime), `msprime_sites`, `discarded_sites`, `uncarried_alleles`, `sites`, `converted`, `kept_as_snp`, con mapa `map_filled_bases` y con autofecundación `selfing_lost` (`alleles` y `sites` que la autofecundación dejó sin portadoras), con conversión `deletion_lost` y con `[microsatellites]` `microsatellites` (`tracts`, `mutations`, `too_many_alleles` y `calls`, las llamadas a msprime, cada una con `ancestral` y `maximum`, repeticiones de la tirada en la referencia y su tope, `tracts` y `seed`). Las semillas de msprime son de 32 bits: en lotes muy grandes (unas 10⁵ secuencias) cabe esperar una pareja con la misma `ancestry_seed`, que con el mismo modelo, longitud y muestras daría la misma genealogía (con otras mutaciones) |
| `counts` | Los totales: `msprime_sites`, `discarded_sites` (`more_than_three_alleles`, `reference_not_acgt`, `supplied`), `uncarried_alleles` (alelos que no lleva ninguna copia y no se escriben), `sites` (los que llegan a la verdad, solos o dentro de un registro compuesto), `loci`, `converted` (`indels` y `structurals`: alelos escritos como tales), `kept_as_snp` (`structural_rules`, `indel_no_anchor`, `too_many_alternatives`: los que se quedaron como SNP) y, con autofecundación, `selfing_lost`; con `indel_rate` o `structural_rate`, `deletion_lost` (`sites` que las deleciones de los fundadores dejaron sin portadoras y no se escriben). `msprime_sites` es la suma de `sites`, los tres descartes, `selfing_lost.sites` y `deletion_lost.sites`. Ojo: este `sites` cuenta **posiciones** de msprime; el `counts.sites` de fuera de `founders` cuenta los sitios pequeños de la verdad como sin fundadores, y no tiene por qué coincidir |
| `counts.microsatellites` | Con `[microsatellites]`: `tracts` (tractos que muta msprime), `touched_by_supplied` (los que toca lo que has dado tú, sin mutaciones), `calls` (las llamadas a msprime, una por grupo de tractos), `mutations` (las de msprime que cambian el número de repeticiones de un tracto; no cuentan las que no ocurren por estar en un límite) y `too_many_alleles` |
| `selfing` | `null` sin autofecundación. Con ella, `rate` (*s*), `inbreeding` (F), `recombination_factor` (1 − F), `recombination_rate` (la de `selfing_recombination_rate`, o `null` si no se dio) e `individuals`, uno por individuo: `id`, `generations` (su `T`), `runs` (sus tramos homocigotos por autofecundación: `sequence`, `start` y `end`, en bases de la referencia desde 1 y con el fin incluido, en orden y separados por alguna base que no lo es), `bases` (las que suman) y `genome_fraction` (la parte de la referencia que cubren), con la misma forma que `individuals[].roh`. Lo que un tramo no promete, en «Autofecundación» (4.1) |

**La genealogía.** Con `[output] trees = true` (solo con `[founders]`), gps
escribe `trees/<secuencia>.trees`, el fichero de tskit de cada secuencia con
las mutaciones de msprime. El individuo *i* es el individuo *i* de gps (el
orden de las columnas del VCF), sus nodos son sus copias en orden, y la
posición `p` es la base `p + 1`. Lleva todos los sitios de msprime, también
los que gps descarta. Cada microsatélite es un sitio en la primera base del
tracto cuyos estados son **números de repeticiones** de la tirada que muta (un
tracto sin mutaciones no tiene sitio). **No recoge** las bases (las sortea
gps), qué alelos son *indels* o estructurales, los alelos que una deleción
quita a sus portadoras, la autofecundación (los nodos de un individuo son las
dos copias de su antepasado nacido del último cruce), las variantes
privadas ni los estructurales por copia.
Con microsatélites, guardar sus mutaciones en el `.trees` **gasta más
memoria**: en el tomate de 2 Mb con 5000 individuos, 1,19 GB con `.trees`
frente a 0,64 GB sin él; en el de 10 Mb en una secuencia, con todo
activado y `microsatellite_rate` 5e-5, 4,85 GB frente a 2,96 GB, con el
mismo tiempo (unos 30 minutos; medido el 29/12/2026 con la 2.0.1). Si la
memoria aprieta, parte el genoma en secuencias más cortas o deja `trees`
sin activar.

Los `.trees` **no son idénticos byte a byte** entre dos ejecuciones (tskit
anota la fecha y un identificador único). Para compararlos, compara sus
tablas:

```bash
uv run --no-project --with tskit==1.0.4 python -c '
import sys, tskit
a, b = tskit.load(sys.argv[1]), tskit.load(sys.argv[2])
a.tables.assert_equals(b.tables, ignore_provenance=True)
print("mismas tablas")' salida_a/trees/chr1.trees salida_b/trees/chr1.trees
```

## 6. Cuánto tarda y cuánto ocupa

Medido en una máquina de 14 núcleos, con las calidades variables por
omisión. La memoria máxima se queda en unos MiB
(mebibytes, como la columna `memoria_mib` del banco): con 1 hilo, 6 en R0 y
11 en R1; con 8 hilos, 13 en R0 y 31 en R1. El banco está en
`REPO/benchmarks/funcion-1/resultados.tsv`.

| Escenario | 1 hilo | 8 hilos | Disco |
|---|---:|---:|---:|
| R0: 100 kb, 50 individuos, 30×, microsatélites, PCR | 4,9–6,1 s | 1,2–2,6 s | 111 MB |
| R1: 1 Mb, 100 individuos, 30×, microsatélites | 85–98 s | 21–40 s | 2,27 GB |
| R2: 1 Mb, 1000 individuos, 10 000 SNV, sin lecturas | 2,0–2,4 s | 1,8–2,2 s | 5 MB |
| R1 con todo activado, medido una vez con la curva fija | — | 18,3 s | 1,41 GB |
| Lote de 100 escenarios tipo R0, `--jobs 8`, con la curva fija | — | 94 s | 6,7 GB |

«—»: sin medir. Los rangos de las tres primeras filas son de medidas con
la máquina libre entre noviembre y la versión 1.0.0 (22/12/2026): el mismo
binario puede tardar un 20 % más de una medida a otra, y con 8 hilos hasta
el doble, según el estado de la máquina; la salida no cambia. Las tres
primeras filas son con las calidades variables;
las dos últimas, **de antes**, con la curva fija: con las calidades
variables, cuenta con unas 1,4 veces ese tiempo (R0 pasó de 3,9 a 5,5 s) y
1,6 veces ese disco (extrapolado de R0 y R1).

**La tabla de tartamudeo y el chain** (secciones 5.2 y 5.3) cuestan poco:
en R0, con las dos activadas, de 5,2 a 6,2 s con 1 hilo (frente a 5,2–5,5 s
sin ellas) y de 1,3 a 1,4 s con 8 (frente a 1,2), la misma memoria, y 146 KB más de
disco (95 KB de tablas y 50 KB de chains, para 50 individuos). Sin ellas no
cuestan nada.

Casi todo el tiempo y el disco son las lecturas. **Regla aproximada**
(extrapolada de R0 y R1): 0,75 MB de disco y 0,03–0,04 s de CPU por
individuo, por × de cobertura y por Mb. Sin lecturas, 1 Mb y 1000
individuos cuestan segundos y unos MB.

**Escenarios grandes**, medidos con 8 hilos y lecturas a 30× sobre R1:
llevado a 10 Mb, 3 min 54 s y 22 GB; con 1000 individuos, 3 min 55 s y
22 GB; con 10 000 individuos, unos 70 min y unos 220 GB (extrapolado de
una medida a 3×). La memoria apenas crece: de 33 a 213 MB con 10 Mb, y
72 MB con 10 000 individuos. Por encima de 10 Mb de referencia o de 1000
individuos, `gps run` avisa en `stderr` y simula igual (ver la sección 8);
los topes que dan error son 10⁸ bases y 100 000 individuos.

**La cobertura no tiene tope**, pero si las bases de lectura estimadas
(cobertura × longitud de la referencia × individuos) pasan de 3·10¹⁰, diez
veces R1 (unos 22 GB de lecturas), `gps run` avisa en `stderr` y simula
igual, sin cambiar la salida; exactamente en el umbral no avisa. Sirve para
cazar una errata como `coverage = 3000` por `30`. Sin lecturas no hay
aviso.

**El inserto que sale no es el pedido** (desde la versión 0.5.3). Si la
media esperada del inserto (la que da el peso de cada longitud: el normal
redondeado y truncado a `[insert_min, insert_max]` por las posiciones donde
cabe en las secuencias de la referencia, sección 5.3) se aleja de
`insert_mean` más de un 1 % de `insert_mean`, `gps run` avisa en `stderr`
con las dos cifras y simula igual, sin cambiar la salida. Pasa con una media
fuera de los límites (`insert_mean = 570` e `insert_sd = 100` con los de
omisión: la esperada es 402,7 y ningún inserto pasa de 450) o cerca de un borde (430 ± 20: unos
424), y con secuencias muy cortas; con 40 secuencias de 500 pb y el inserto
por omisión la esperada es 347,35, un 0,76 % menos, y no avisa; con 450 pb,
346,0, y avisa. Se calcula **sobre la referencia**, no sobre cada copia, y
el aviso lo dice: con estructurales en secuencias de pocos cientos de bases,
lo que sale puede alejarse de esa cifra. Sin `[reads]` o con `--no-reads`
no hay aviso; con `[reads]` se calcula igual aunque la cobertura sea 0. Si
quieres otro inserto, mueve también `insert_min` e `insert_max` (como mucho
1000).

**Cero parejas** (desde la versión 0.8.0). Si ninguna longitud del inserto
con peso cabe en ninguna secuencia de la referencia (una secuencia de 260 pb
con `insert_mean = 450` e `insert_sd = 1`, cuya longitud más corta con peso
es 412), no sale ninguna pareja, y el aviso del inserto no puede dar una
media. `gps run` avisa en `stderr` con la causa y las cifras y simula igual,
sin cambiar la salida; `counts.zero_coverage_sequences` lista las
secuencias sin lecturas. Se calcula sobre la referencia: si los *indels* o
los estructurales alargan alguna copia hasta esa longitud, pueden salir
parejas de ella, siempre que su secuencia mida en la referencia
`insert_min` o más (si ninguna lo alcanza, no sale ninguna pareja), y el
aviso lo dice; al revés, si los acortan hasta que no cabe ninguna
longitud, no sale ninguna pareja y el aviso calla. Sin `[reads]`, con `--no-reads` o con
cobertura 0 no hay aviso.

**Memoria con salto de índice o contaminación.** Cada pareja que sale de
su fichero deja 24 bytes en memoria (y la pareja, sin comprimir, en un
temporal de la salida) hasta el paso final, así que la memoria crece con la
cobertura y con la tasa: con 20 individuos a 300× sobre 100 kb, 8 hilos y
contaminación total (`min = max = 1`), 73 MB frente a 12 sin
contaminación; a 3000×, unos 600 MB (extrapolado).

Todas las cifras de tiempo son con la máquina libre. Con los núcleos
ocupados (un lote con `--jobs` igual a los núcleos, otros trabajos a la vez
o un portátil que baja de frecuencia) el mismo escenario gasta de 1,5 a 3
veces más CPU; el disco no cambia. Antes de un lote grande, mide dos filas
con el `--jobs` que vayas a usar.

**Mil escenarios R1 ocupan 2,3 TB.** En lotes grandes usa `--no-reads` si
basta la verdad, o `--after` para procesar y borrar las lecturas de cada
escenario. Antes de un lote grande, calcula su disco y prueba dos filas.

Las calidades variables ocupan más porque comprimen peor. Con
`quality_read_sd = 0` y `quality_base_sd = 0` (la curva fija), el disco
vuelve a lo de antes: R0 ocupa 67 MB y R1 1,39 GB (0,47 MB por individuo,
× y Mb).

**Con fundadores** hay que sumar lo que tarda msprime, que **crece sobre todo
con la longitud de cada secuencia y con la recombinación de la historia**
(con el tamaño efectivo × la tasa de recombinación × la longitud de cada
secuencia), y poco con el número de individuos. Si una ejecución no acaba,
parte el genoma en secuencias más cortas. Arrancar Python y msprime cuesta unos 0,3 s
por escenario (unos 5 minutos en un lote de 1000), más la descarga de la
primera vez (sección 4.1). msprime simula las secuencias una tras otra.

msprime solo, en un núcleo, medido el 24/12/2026. «Humano»: tamaño efectivo
10 000, recombinación 1e-8. «Tomate»: el modelo de la especie silvestre, con
tamaño efectivo 150 000 y autofecundación 0,85, cuya recombinación efectiva
(4·Ne·r por base) es unas
40 veces mayor:

| Modelo y genoma | 100 individuos | 1000 | 5000 | Memoria de Python con 5000 |
|---|---:|---:|---:|---:|
| Humano, 10 Mb en una secuencia | 0,6 s | 0,7 s | 0,8 s | 102 MB |
| Humano, 50 Mb en una secuencia | 10 s | 11 s | 13 s | 285 MB |
| Tomate, 1 Mb en una secuencia | 5 s | 5 s | 6 s | 144 MB |
| Tomate, 2 Mb | 18 s | 21 s | 22 s | 236 MB |
| Tomate, 5 Mb | 2,1 min | 2,3 min | 2,4 min | 505 MB |
| Tomate, 10 Mb | 13–17 min | 15 min | 16 min | 957 MB |
| Tomate, 10 Mb en 100 secuencias de 100 kb | 8–10 s | 11 s | 15 s | 92 MB |
| Tomate, 50 Mb en una secuencia | parada tras hora y media (unas 10 h, extrapolado) | — | — | — |

gps entero, con msprime y 8 hilos, medido el 28/12/2026 con el código de la
2.0.0 (una medida cada vez, con la máquina libre):

| Caso | Sitios | Tiempo | Memoria máxima | Disco |
|---|---:|---:|---:|---:|
| Tomate (`sp`), 10 Mb en una secuencia, 5000 individuos, solo SNP | 401 822 | 21 min (casi todo msprime) | 2,7 GB | 0,29 GB |
| Tomate (`sp`), 10 Mb en 100 secuencias de 100 kb, 5000, solo SNP | 403 474 | 3,8 min | 0,8 GB | 0,29 GB |
| Humano, 50 Mb en una secuencia, 5000, solo SNP | 242 562 | 2,2 min | 1,6 GB | 0,22 GB |
| Tomate con todo (tres grupos, autofecundación, *indels*, estructurales, microsatélites a 5e-5, diez veces la tasa del ejemplo de 4.1: un caso exigente), 10 Mb en una secuencia, 5000 | 343 281 | 30 min | 3,0 GB | 0,17 GB |
| Tomate con todo, 1 Mb, 100 individuos, **con lecturas a 30×** (10 millones de parejas) | 18 383 | 25 s | 0,15 GB | 2,3 GB |

Las cuatro primeras filas son sin lecturas ni haplotipos; la última, sin
haplotipos. «Sitios» es `founders.counts.sites`. La memoria es la del mayor
de los dos procesos, gps o el de Python. Las configuraciones están en
`REPO/benchmarks/version-2/entrega-24/` y las medidas en
`REPO/benchmarks/version-2/resultados-entrega-24.tsv`.

La memoria de gps depende de la secuencia más grande, no del genoma entero.
Las lecturas cuestan aparte lo de la primera tabla y las reglas de arriba.

**Cuándo partir el genoma.** Al doblar la longitud de una secuencia, msprime
tarda de 4 a 6 veces más. Si la historia recombina mucho y no necesitas
ligamiento a larga distancia, parte la referencia en varias secuencias cortas
en `[reference]` (cientos de kb): es mucho más rápido, a cambio de **perder
todo el ligamiento entre ellas**. gps no avisa de que un modelo vaya a ser
caro: antes de un lote, mide un escenario.

## 7. Limitaciones

Fundadores (`[founders]`):

- **Alelos infinitos:** cada mutación es un alelo nuevo. No hay mutaciones
  que se repitan ni que vuelvan atrás; un sitio puede tener varios alelos (con
  más de tres se descarta).
- **Alelos que no lleva nadie:** si en un mismo sitio una mutación posterior
  sustituye a la anterior en todas las copias que la tenían, el primer alelo
  no se escribe (`uncarried_alleles`). Es raro.
- **La autofecundación no mira qué hay en cada corte:** un entrecruzamiento
  puede caer en cualquier hueco, también dentro de un *indel*, de un
  estructural o de un microsatélite ligados, como los de la genealogía de
  msprime. No hay interferencia entre entrecruzamientos.
- **Microsatélites ligados:** modelo de un paso, sin saltos de varias
  repeticiones ni sesgo que dependa de la longitud; la tasa de un tracto se
  fija con la referencia (un alelo que ha crecido no muta más deprisa); con
  diversidad alta, los tractos cortos se alargan algo de media; muta solo la
  tirada pura más larga; y añadir un tracto cambia todas las mutaciones de su
  secuencia.
- **Estructurales ligados:** solo deleciones e inserciones. No hay
  inversiones ni duplicaciones ligadas. Los estructurales de `[structural]` y
  las variantes privadas se sortean por copia, sin ligamiento.
- No hay selección natural, conversión génica, muestras antiguas,
  ligamiento entre secuencias, una autofecundación por población ni ajuste de
  la historia a datos reales (eso lo hace quien usa gps).

Población y verdad sin fundadores:

- Cada locus se sortea independiente: no hay desequilibrio de ligamiento.
- Microsatélites por deslizamiento (anotadas en `parameters.microsatellites.slippage_limitations`):
  no hay genealogía. Los alelos de un locus salen de un **abanico** de
  tantos linajes como copias haplotípicas tiene el escenario (individuos de
  todas las poblaciones por la ploidía), cada uno desde el alelo de la
  referencia, y cada copia toma su alelo del abanico, **con reemplazo**, en
  proporción a los linajes que acaban en cada alelo: dos copias pueden
  compartir linaje, así que las copias de un locus no son independientes y
  hay más loci sin ningún cambio que si cada copia tuviera su propio linaje
  (con un diploide solo y sin endogamia, `p² + p(1 − p)/2` en vez de `p²`,
  con `p` la probabilidad de que un linaje acabe sin cambio neto). El
  cambio de cada copia, mirada sola, sigue la distribución de un linaje.
  Cuántos linajes tiene el abanico de cada locus lo dice
  `counts.microsatellites.slippage_lineages_per_locus`. Como el abanico
  depende del número de copias, **añadir un individuo cambia los alelos de
  los demás en los microsatélites que deslizan** (con `mean_steps = 0` o en
  los demás loci, no cambia nada de los demás).
  Los individuos emparentados no comparten historia, todas las poblaciones
  sortean del mismo abanico y el espectro es más plano que el real; el número
  de pasos es un sorteo único, no un proceso en el tiempo; la referencia
  puede llevar un alelo que ningún individuo lleva; un alelo absorbido de la
  matriz no desliza.
- Dos microsatélites a menos de 15 pb **no** se agrupan en un registro,
  salvo si están pegados (el ancla del segundo es la última base del
  primero): entonces salen en uno con `RN=2` (ver 5.1).
- Una N corta una repetición: un microsatélite nunca lleva una N dentro, y
  lo que queda a cada lado se juzga por su cuenta (lo pegado a la N no es
  microsatélite, porque le falta la base de anclaje).
- Una variante privada nunca cae en un sitio de la matriz, en un
  microsatélite, en su anclaje ni en la base siguiente; dentro de un tramo de
  homocigosis no se copia a la otra copia (`parameters.private.limitations`).
- Las variantes privadas reservan memoria en proporción a su media por el
  número de copias, y no hay un tope conjunto. Las medias realistas
  (unidades o decenas por copia) no lo notan; con medias muy altas (el
  máximo admitido es 10⁶ por copia) y muchos individuos, la memoria se
  agota: a 50 kb y con `snp_mean` muy alto, 141 MB con 4 individuos y
  490 MB con 16.
- Con los estructurales pasa lo mismo: cada clase admite `mean` hasta 10⁶
  por copia y longitudes hasta 10⁶ pb, sin tope conjunto, y cada copia lleva
  su haplotipo entero en memoria. Con inserciones o duplicaciones de medias
  y longitudes muy altas, las copias crecen hasta agotar la memoria: con
  `[structural.insertions]` `mean = 1000` y longitudes de 10⁶ pb, cada copia
  pasa de 1 Gb, y con un límite de 4 GB el proceso aborta sin un mensaje de
  `gps` (y puede dejar el temporal, como al matarlo; en un lote, el
  escenario queda `failed` y el lote sigue). Calcula antes cuánto añade cada
  copia: `mean × longitud media` en inserciones y dispersas, por las copias
  de más en las de tándem. Tampoco hay tope de tiempo: cada estructural
  sorteado se compara con todos los ya colocados en su copia, así que el
  sorteo crece con el cuadrado de la media. En 1 Mb, un diploide y
  deleciones de 50 pb, `mean = 10000` tarda 2 s y `mean = 100000`, 81 s
  por individuo (la mayoría ya no cabe); con `mean = 1000000` serían del
  orden de 15 minutos por individuo, sin ningún aviso. En 1 Mb no caben más
  de unas 20 000.
- Un estructural anula las variantes pequeñas de su copia que toca
  (`small_alleles_cancelled`); dentro de una inversión, el microsatélite de
  esa copia queda con el alelo de referencia.
- Un microsatélite cuyo ancla o tracto toca la huella o el origen de un
  estructural de su copia **no tartamudea en las lecturas de esa copia**,
  aunque siga entero en el haplotipo: por ejemplo, si el origen de una
  duplicación dispersa acaba en mitad del tracto (el tracto original no
  cambia), si el cuerpo de una en tándem acaba en su última base (el
  original queda entero detrás de lo insertado), o con una inserción
  estructural anclada justo delante de su primera base. La verdad, los
  haplotipos y la tabla de tartamudeo son coherentes; solo faltan esos
  tartamudeos.
- La divergencia de una duplicación **simbólica** no está en el VCF, solo en
  el FASTA de haplotipos y en su chain (`counts.structural` la cuenta); su
  orientación, sí (`INVDUP`, sección 5.1).
- El chain no dice qué bases difieren dentro de un tramo, solo de dónde
  viene cada una. Dentro de una tirada o un microsatélite, dónde va un
  *indel* es una convención (a la izquierda, como `bcftools norm`); en un
  cambio complejo de distinta longitud, el hueco va al principio. Los
  *indels* de la divergencia van donde se sortearon, sin alinear. Una
  lectura que cruza una ruptura de un estructural no tiene un único origen
  en la referencia. El chain alinea **cada cambio de una copia por
  separado**: si varios se combinan en otro (genotipos o cambios
  suministrados sin normalizar, o dos microsatélites pegados cambiados en
  la misma copia), la verdad da su combinación normalizada y el chain los
  cambios uno a uno (por ejemplo, una deleción y una inserción donde la
  verdad tiene una sola deleción en otro sitio, o nada si la copia queda
  como la referencia). Sin nada suministrado, una inserción y el cambio que
  empieza justo detrás de su ancla en la misma copia van en registros
  separados, como en el chain, salvo si el cambio de detrás acaba fundido
  con un microsatélite o si la copia queda como la referencia al fundirlos
  (5.1).
- Releer como `genotypes` una verdad propia (para los mismos individuos con
  otra secuenciación no hace falta: ver la sección 3.1): los alelos
  simbólicos y el `*` se rechazan, y un estructural explícito se aplica como
  una variante más
  (sale sin `SVTYPE`). Un registro que la verdad ancla en una N (un *indel*
  de una tirada que empieza justo detrás de una N, en una referencia propia,
  sale como `NA>N`) se relee: la lectura de genotipos admite una N en la
  primera base de `REF` si todos los `ALT` la conservan. Una N que algún alelo cambia, o en otra base,
  se sigue rechazando. Los haplotipos salen siempre idénticos; lo que puede
  cambiar es la forma de los registros. Un microsatélite fundido con otro
  sitio que cambia su ancla (un SNP en el ancla, o una deleción que la
  borra) se retira y sale recortado y sin `RUC`, con los mismos genotipos
  (en R0, 1 de 68). Al revés, un tracto que el original retiró puede volver
  a ser microsatélite al releer, y sus variantes sueltas pasan a un solo
  registro con `RUC`.

Lecturas:

- Las calidades son la curva del perfil por posición más un desplazamiento
  por lectura y otro por base, normales e independientes (`quality_read_sd`
  y `quality_base_sd`, 1,5 y 2,5 por omisión), llevadas al nivel más
  cercano de 2, 12, 22, 27, 32, 37 y 41 (una aproximación a los niveles que
  escribe un HiSeq X, no su tabla). Cada base yerra con la probabilidad de
  su nivel, y el error medio de cada ciclo es el de la curva; por eso la
  calidad media queda algo por encima de la curva con los valores por
  omisión. **Con desviaciones grandes, mucho por encima:** unas pocas bases
  de calidad muy baja concentran el error, y para compensarlo el centro
  sube; con `quality_read_sd = 10` y `quality_base_sd = 10` (el máximo), el
  87 % de las bases sale con calidad 41 y casi el 40 % de los errores cae
  en el 0,05 % de calidad 2. La
  tasa de error de cada nivel sigue siendo la suya y el error medio de cada
  ciclo, el de la curva. Es lo decidido (el error medio manda); si no es lo
  que buscas, usa desviaciones menores. No hay tramos malos dentro de una
  lectura ni relación entre R1 y R2.
- La pareja contaminante llega terminada y no pasa por la PCR del receptor
  (`parameters.reads.contamination.limitations`); cada receptor al azar
  recibe de todos los demás de su población, y uno con donante indicado,
  solo de su donante. La fracción realizada fluctúa alrededor de la pedida
  (no es una cantidad exacta), también con donante indicado.
- En una quimera, el GC que decide la PCR y el tamaño de la familia se
  calculan sobre la molécula original.
- La calibración del tartamudeo clonal es aproximada
  (`parameters.reads.pcr.clonal_stutter.coarse_reason`).

## 8. Errores frecuentes

Comprobados con `gps` 0.9.0 en la revisión de cierre de la versión 1.0;
los dos de la lista de estructurales, al corregir la guía tras esa
revisión. Un error
de argumentos sale con código 2 y la ayuda; uno de configuración o de
ejecución, con código 1 y `gps: error: …`.
Un `gps run` que falla no deja directorio de salida, ni su temporal, ni los
directorios padres que creó para ella (si siguen vacíos).

| Mensaje (abreviado) | Causa y arreglo |
|---|---|
| `la salida salida ya existe; no se sobrescribe` (con `(es un enlace simbólico…)` si lo es, aunque apunte a algo que no existe) | Otro `--output`, o bórralo si es tuyo |
| `--output aparece más de una vez; da una sola salida` | Error de argumentos (código 2): deja una sola `--output` |
| `la salida salida apareció mientras se trabajaba (¿otro gps run con la misma --output?)` | Otro proceso creó la salida antes de que este terminara; este se descarta y no deja nada. Usa una salida por ejecución |
| `las secuencias simuladas suman más de 100000000 bases`; `size no puede pasar de 100000`; `el escenario no puede tener más de 100000 individuos` | Topes contra el agotamiento de la memoria, cien veces R1 y R2 (1 Mb y 1000 individuos): baja `length` o `size` |
| `gps: aviso: la referencia suma … bases, más que el umbral de 10000000 (10 Mb)`; `gps: aviso: el escenario tiene … individuos, más que el umbral de 1000`; `gps: aviso: las lecturas sumarán unas … bases (cobertura × longitud de la referencia × individuos), más que el umbral de 30000000000` (en el lote, `gps: aviso en el escenario <id>: …`) | **No es un error**: el escenario se simula igual y la salida no cambia. Avisa de que el tiempo y el disco crecerán en proporción al tamaño (ver la sección 6). Si es lo que quieres, no hay nada que arreglar; el de las lecturas suele ser una errata en `coverage` |
| `gps: aviso: la media esperada del inserto es 402.7 pb (calculada sobre las secuencias de la referencia, no sobre cada copia) y la pedida, 570 (insert_mean): se aleja de ella más de un 1 %, …` | **No es un error**: se simula igual. El inserto sale recortado o acortado (sección 6). Si quieres esa media, mueve `insert_min` e `insert_max` para que la contengan con margen |
| `gps: aviso: ninguna longitud del inserto cabe en ninguna secuencia de la referencia: la más corta con peso mide 412 pb (insert_mean 450, insert_sd 1, truncado a [250, 450]) y la secuencia más larga, 260 pb; …` | **No es un error**, pero no saldrá ninguna pareja. Baja `insert_mean` (y `insert_min`) por debajo de la longitud de tus secuencias, o quita `[reads]` si no quieres lecturas (sección 6) |
| `--threads necesita un entero de 1 a 1024: 1025` (o `--jobs`) | Error de argumentos (código 2): como mucho 1024 hilos o trabajos |
| `el nombre de lectura de «…» puede medir hasta 260 caracteres, más que los 254 que admiten SAM y BAM` | Identificadores de individuo o de secuencia demasiado largos (sección 5.3): acórtalos |
| `el FASTA tiene bases antes de la primera cabecera (línea 1)` | Si el FASTA está comprimido, descomprímelo: `gps` lo lee sin comprimir |
| `el FASTA empieza con una marca de orden de bytes (BOM …)` | Guárdalo sin ella (en muchos editores, «UTF-8» en vez de «UTF-8 con BOM») |
| `la secuencia «chr1» del FASTA está vacía; el fichero tiene finales de línea solo CR …` | FASTA de un Mac antiguo: convierte los finales a LF (`tr '\r' '\n'`) |
| `falta la semilla: escribe seed en la configuración o usa --seed` | Añade una de las dos |
| `la semilla debe tener exactamente 64 cifras hexadecimales` | 64 cifras `0-9a-f` (también valen en mayúsculas, `A-F`, y dan la misma salida) |
| `unknown field snp, expected one of …` (con línea) | Clave mal escrita: usa una de la lista |
| `missing field cycles` (con la línea de la sección) | Falta una clave obligatoria |
| `la población «P1» necesita frequencies porque la matriz se genera` | Añade `frequencies = { model = "uniform", min = 0.05, max = 0.5 }` |
| `[snvs] declara el número de SNP de más de una forma` | `snps`, `snp_mean` y `snp_density` se excluyen |
| `[reads.stutter] necesita la sección [microsatellites]`; `homopolymer_pcr_fold necesita la sección [reads.stutter]` | Añade la sección que pide |
| `[reads.contamination] la contaminación al azar necesita al menos dos individuos en cada población con algún individuo sin donante indicado` (o `[reads.index_hopping] necesita al menos dos individuos`, en el escenario) | Más individuos, un donante indicado para el individuo solo, o quita `min` y `max` (con solo donantes indicados no hace falta) |
| `[reads.contamination] el donante «P2_1» da a sus receptores una fracción que suma 1.2 …` | Baja las fracciones de sus receptores indicados o `max` |
| `tramos.tsv: línea 3 de la lista de tramos: el tramo 4900-5100 está fuera de la secuencia «chr2» …` | Corrige la fila: base 1, cerrado, dentro de la secuencia |
| `[[microsatellites.planted]] solo se admite con la referencia simulada` | Con `fasta` no se planta |
| `[microsatellites] necesita mean_steps, …` | Sin `[founders]` es obligatoria |
| `el motivo «AC» no cabe en la secuencia … baje la densidad` | Baja `per_mb` |
| `el locus compuesto que empieza en chr1:5 tiene 264 alelos alternativos (máximo 255); baje …` | Matriz generada demasiado densa: baja `snps`, `indels` o su media o densidad |
| `… solo se admite en diploides` (`[roh]`, endogamia) | `ploidy = 2` o quita la sección |
| `la población «P1»: individual_inbreeding con la beta necesita sd² < mean × (1 − mean)` (u otro límite o clave de `individual_inbreeding`) | Baja `sd`; para una F fija, `sd = 0` o la uniforme con `min = max` |
| `hace falta 50 ≤ min_length ≤ max_length` | Por debajo de 50 pb, usa *indels* de `[snvs]` |
| `estructurales.tsv: línea 2 de la lista de estructurales: no está alineada a la izquierda: su ancla y la última base del cuerpo son iguales; alineada, su ancla sería la base 1000` | Una `DEL` o una `DUP` de la lista sin normalizar: pon la posición que da el mensaje (cambia las mismas bases) |
| `estructurales.tsv: línea 2 de la lista de estructurales: los extremos de la inversión son complementarios (A y T): recortada sería más corta; elige otros extremos` | Una `INV` de la lista: mueve su `position` o cambia su `length` |
| `ref «G» no coincide con la referencia en chrA:1000 («C»)` | Pon la base de la referencia |
| `chrA:2001 CC>C no está normalizado; su forma normal es chrA:1998 GC>G` | Usa la forma que da el mensaje |
| `la primera línea del TSV de sitios debe ser «contig<tab>…»` | Cabecera exacta, con tabuladores |
| `falta --seed (la raíz del lote)` | En `gps batch`, `--seed` es obligatoria |
| `el hueco «{{n}}» no tiene columna`; `la columna «extra» no aparece como hueco` | Una columna por hueco y viceversa |
| `la salida L5 existe, no está vacía y no es un lote de gps` | Otro `--output` |
| `--after salió con exit status: 3` (escenario `failed`) | Arregla la orden y relanza: rehace solo ese |

**Con fundadores.** Mensajes comprobados con la 2.0.0; los dos del techo de
la recombinación, con la 2.0.1, y el de los linajes separados, con la
2.0.2. Los que
empiezan por «el ayudante de Python (msprime) salió con el código 2» llevan el
motivo en la línea siguiente.

| Mensaje (abreviado) | Causa y arreglo |
|---|---|
| `no se encontró uv (uv), que ejecuta el ayudante de Python: instala uv 0.9.30 o posterior …`; `uv 0.4.19 es anterior a la versión mínima: …` | Instala o actualiza uv, o da la clave `python`. Si tienes un uv nuevo y otro viejo, el primero del `PATH` es el que cuenta |
| `uv no pudo preparar el entorno de Python del ayudante (la primera vez necesita red para descargarlo):` | Sin red la primera vez. Ejecuta una vez con red |
| `el ayudante de Python (msprime) murió por la señal 9 sin mensaje (quizá por falta de memoria)` | El sistema lo mató, casi siempre por memoria: parte el genoma en secuencias más cortas o baja los individuos (sección 6) |
| `[output] trees = true necesita la sección [founders]: …` | La genealogía solo existe con fundadores |
| `los linajes de las poblaciones muestreadas pueden quedar separados para siempre en el modelo demes: en su época más antigua, la que dura hasta el infinito, pueden acabar en {«P1»} y {«P2»}, y ninguna migración de esa época los comunica: …` | Los linajes que acaben en grupos distintos no se unirían nunca y msprime no acabaría: da a esos demes un ancestro común, o una migración entre ellos que dure hasta el infinito (sección 4.1, «Varias poblaciones»). Un pulso de proporción menor que 1 o una migración solo en una ventana cerrada no bastan. Desde la 2.0.2; hasta la 2.0.1, `las poblaciones «P1» y «P2» no tienen historia común …`, solo sin ningún vínculo |
| `[microsatellites] max_units no puede pasar de 4294967295 con [founders]…` | Pon un tope realista (sección 4.1: la memoria crece con su cuadrado) |
| `[founders] selfing, la tasa de autofecundación, debe estar en [0, 1); vale 1` | `selfing` es una fracción menor que 1 |
| `[founders] selfing (la autofecundación) solo se admite en diploides, con ploidy = 2; vale ploidy = 4` | Pon `ploidy = 2` o quita `selfing` (también `selfing = 0`) |
| `[founders] selfing_recombination_rate, …, necesita [founders] selfing: …`; `…, debe estar en [0, 1e-4]; vale 0.001` | Es la tasa de las generaciones de autofecundación: sin `selfing` no actúa. Añade `selfing` o quita la clave; como mucho, 1e-4 |
| `falta el paquete msprime en el intérprete … (la versión fijada es la 1.4.5); instálalo o quita la clave python …` | El intérprete de `python` no tiene el paquete |
| `[founders] necesita recombination_rate o recombination_map, …`; `[founders] recombination_rate y recombination_map se excluyen: …` | Da una de las dos |
| `[founders] recombination_rate debe estar en [0, 1e-4]; vale 0.001: con tasas mayores msprime no acaba en un tiempo razonable, …` | Una tasa real (las más altas rondan 1e-5). Hasta la 2.0.0 se admitía hasta 0,5 |
| `la población «este» no es un deme del modelo (sus demes: ancestral, norte, sur)` | El `id` de cada `[[populations]]` es el nombre de un deme |
| `el deme «ancestral» no existe en el presente: termina en el tiempo 2000 …; solo se muestrea en el tiempo 0` | Muestrea un deme que llegue al presente |
| `[founders] model dos.yaml: el hueco «{{separacion}}» no tiene valor en [founders.parameters]` | Añade el valor |
| ``[founders.parameters] `sobra` no aparece como hueco «{{sobra}}» en el modelo dos.yaml`` | Quita el valor o pon el hueco |
| `[founders] model: no se puede leer el modelo demes no.yaml: …` | La ruta es relativa al TOML (en un lote, a la plantilla) |
| `el modelo demes no es válido: ValueError: …` | El modelo ya relleno es inválido: revisa los valores de los huecos y el YAML |
| `el modelo demes trae selfing_rate en el deme «norte»: …` | Quítalo del YAML y usa `selfing` |
| `[microsatellites] con [founders] necesita [founders] microsatellite_rate, …` | Da la tasa o quita la sección |
| `[founders] microsatellite_rate, …, necesita la sección [microsatellites]: …` | Añade la sección o quita la clave |
| `[founders] microsatellite_rate, …, debe estar en (0, 0.01]; vale 0` | Una tasa positiva, como mucho 0,01 |
| `[microsatellites] mean_steps no se admite con [founders]: …` | Quítala; los pasos salen de la genealogía y la tasa |
| `[microsatellites] expansion_bias debe estar en (0, 1) con [founders]: …; vale 0` | Un valor entre 0 y 1, sin los extremos |
| `[founders] indel_rate, la tasa de mutación que da indels por base y generación, debe ser finita y no negativa; vale -1` (igual `structural_rate`) | Pon 0 o una tasa positiva |
| `[founders] la tasa total de mutación, snp_rate + indel_rate + structural_rate, debe ser como mucho 0.01 …` | Baja alguna de las tres |
| `[founders.structural] necesita [founders] structural_rate mayor que 0: …` | Da la tasa o quita la sección |
| `[founders.structural] hace falta 50 ≤ min_length ≤ max_length; valen 20 y 2000`; `… max_length debe ser como mucho 1000000 …`; `… insertion_fraction … debe estar en [0, 1]; vale 2` | Corrige el valor. Por debajo de 50 pb son *indels*: `indel_rate` |
| ``[snvs] `snps` no se admite con [founders]: …`` | Quítala; el número de SNP lo da `snp_rate` y la historia |
| ``[snvs] `indels` no se admite con [founders]: …; los indels de los fundadores salen de la genealogía, con la tasa [founders] indel_rate y la forma de insertion_fraction, length_geometric_p y max_indel_length de [snvs]`` (igual `indel_mean`, `indel_density`) | Quítala y da `[founders] indel_rate` |
| ``la población «norte»: `inbreeding` no se admite con [founders]; …`` (igual `individual_inbreeding` y `frequencies`) | Quítala; la endogamia es `selfing`, y las frecuencias salen de la historia |
| `[roh] no se admite con [founders]: …` | Quita la sección |
| `[founders] recombination_map m.txt, línea 1: la primera línea debe ser la cabecera, con las columnas «Chromosome Position(bp) Rate(cM/Mb)» …` | Añade la cabecera |
| `… línea 4: la posición 100000 no es menor que la longitud de la secuencia «chr1» (100000); …` | Recorta el mapa a la ventana simulada (sección 4.1) |
| `[founders] recombination_map m.txt: la secuencia «chr2» de la referencia no tiene filas en el mapa; …` | Añade al menos una fila de esa secuencia |
| `… línea 5: la secuencia «chrX» no está en la referencia` | Los nombres del mapa son los de la referencia |
| `… línea 3: las posiciones de la secuencia «chr1» deben crecer estrictamente: 1000 después de 2000 (línea 2)` | Ordena las filas |
| `… línea 4: la tasa 20000 cM/Mb da 0.0002 por base y generación, fuera de [0, 1e-4] (hasta 10000 cM/Mb): …` | Revisa la fila: las tasas reales más altas rondan 1000 cM/Mb (1e-5 por base) |

## Para el `CLAUDE.md` de tu agente

```
Para simular con gps, lee REPO/uso/GUIA.md (sustituye REPO por la ruta del repositorio).
Qué cambió desde la versión 0.7.0: REPO/uso/CAMBIOS.md.
Para poblaciones con ligamiento o estructura usa [founders] (guía, 4.1): necesita uv
0.9.30 o posterior y red la primera vez; sus indels y estructurales ligados salen de
[founders] indel_rate y structural_rate; sus microsatélites, de [microsatellites] con
[founders] microsatellite_rate (sin mean_steps). Mide un escenario antes de lanzar un lote (guía, 6).
```
