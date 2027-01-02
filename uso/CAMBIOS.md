# Novedades de `gps` desde la versión 0.7.0

Para quien usaba la 0.7.0 y pasa a la 2.0.2 (y, más abajo, lo de las
versiones de prueba 3.0.0-alfa.1 a 3.0.0-alfa.4). Cómo se usa cada cosa, en
`GUIA.md`.

## Lo que puede romper algo

- **No se ha renombrado ni quitado ninguna clave** de la configuración, ni
  han cambiado valores por omisión. Una configuración de la 0.7.0 sigue
  valiendo.
- **Los bytes de la salida cambian con cada versión**, porque la cabecera de
  la verdad (`truth.vcf.gz`) y `scenario.json` anotan la versión: no compares
  huellas de ficheros entre versiones. Al recompilar, `gps batch` rehace el
  lote entero.
- **Cambia la verdad en dos casos raros** con variantes dadas por copia
  (`genotypes` o `changes`), en los microsatélites (ver 0.8.0 y 1.0.0).
- **La columna `error` de `batch.tsv`** puede traer ahora el texto de varias
  líneas de un error, unido en una y cortado a 500 caracteres (2.0.0-alfa.2).
- **Con `[founders]` hace falta uv** 0.9.30 o posterior y red la primera vez.
  Sin `[founders]`, gps no necesita Python.
- **El bloque `founders` de `scenario.json`** ganó claves en las versiones de
  prueba (alfa) de la 2.0.0. Si usabas una, mira más abajo.
- **La recombinación de `[founders]` no puede pasar de 1e-4 por base y
  generación** desde la 2.0.1 (antes, 0,5): una configuración de la 2.0.0 con
  `recombination_rate` mayor, o con una fila del mapa de más de 10 000 cM/Mb,
  da ahora un error de configuración.
- **Un modelo demes en que los linajes muestreados pueden quedar separados
  para siempre** es un error desde la 2.0.2. Con dos demes sin ningún
  vínculo ya lo era; ahora también con un vínculo parcial (un pulso de
  proporción menor que 1 entre dos demes sin ancestro, o una migración solo
  en una ventana cerrada). Con esos modelos msprime podía quedarse sin
  acabar, sin avisar, aunque a veces, por azar, acababa: si alguno te
  acabó, ahora se rechaza. Dale un ancestro común o una migración que dure
  hasta el infinito.

## 3.0.0-alfa.4

Cuarta versión de prueba de la versión 3: cambia la autofecundación de
`[founders]`. Sigue sin ser una publicación. Sin `selfing`, o con
`selfing = 0`, la salida es la de la 3.0.0-alfa.3, salvo la versión y, con
`selfing = 0`, la forma del bloque `founders.selfing` de `scenario.json`.

- **`[founders] selfing` da tramos homocigotos**, no secuencias enteras
  igualadas. Cada individuo se autofecunda las generaciones que le tocan
  desde su último cruce, con las meiosis de los cruces y la recombinación
  configurada: una secuencia puede quedar homocigota entera, a medias o nada.
  La clave, sus valores y la homocigosis media esperada son los de antes.
- **Clave nueva `[founders] selfing_recombination_rate`**, opcional: una tasa
  uniforme, en [0, 1e-4], solo para las generaciones de autofecundación, en
  lugar de la tasa o del mapa de `[founders]`. Sirve para ver bordes de
  tramos homocigotos en secuencias cortas sin cambiar la historia; a cambio,
  los tramos salen más cortos que los naturales. Sin `selfing` es un error.
  `scenario.json` la anota en `founders.selfing.recombination_rate` (`null`
  sin la clave).
- **Con `selfing` mayor que 0, la misma semilla da otros genotipos** que las
  versiones anteriores, también que la 2.0.2. No cambian las genealogías de
  msprime ni los ficheros `.trees`, las generaciones de cada individuo, los
  sitios ni sus bases; sí qué sitios se quedan sin portadoras y no se
  escriben.
- **`scenario.json`: desaparece `equalized_sequences`** de
  `founders.selfing.individuals`. En su lugar, cada individuo lleva `runs`
  (sus tramos homocigotos: `sequence`, `start` y `end`, desde 1 y con el fin
  incluido), `bases` y `genome_fraction`, como los de `individuals[].roh`. Un
  programa que lea `equalized_sequences` hay que cambiarlo.

## 3.0.0-alfa.3

Tercera versión de prueba de la versión 3: los descendientes de los cruces
heredan también los estructurales y los microsatélites. Sigue sin ser una
publicación. Sin `[[crosses]]` la salida es la de la 2.0.2, salvo la versión;
los cruces de la 3.0.0-alfa.2 dan los mismos descendientes, tramos, verdad y
lecturas.

- **`[[crosses]]` con `[microsatellites]`, `[structural]` y
  `structural_rate` de `[founders]`**, en todos los diseños y con
  `inbred_parents`. Lo que hereda un descendiente es lo que llevaba su
  parental: los alelos que anulaba un estructural siguen anulados, una
  duplicación inserta lo mismo que en el parental aunque el tramo de origen
  le haya llegado del otro, y los microsatélites no mutan en la meiosis. El
  tartamudeo de las lecturas y las cadenas (`chain`) valen también para los
  descendientes.
- **Los entrecruzamientos y los estructurales**: los que caen en un
  estructural que solo lleva una de las dos copias, o que es distinto en
  cada una, se descartan, porque ahí no hay secuencia con que recombinar;
  si las dos llevan el mismo, se desplazan a su final, como en los demás
  grupos de loci. Con estructurales, la longitud genética realizada es
  menor que la pedida; `scenario.json` cuenta los descartados.
- **Los estructurales al azar y `[structural] list`** son solo de los
  individuos de `[[populations]]`: nombrar en la lista a un descendiente es
  un error. En `scenario.json`, `counts.structural` cuenta los de
  `[[populations]]`, no los heredados.
- **Los fundadores usan un solo hilo de cálculo numérico**: gps lanza el
  ayudante de msprime con `OPENBLAS_NUM_THREADS=1` y `OMP_NUM_THREADS=1`. Sin
  ellas, solo arrancar Python ocupaba varios núcleos un instante, y en un
  lote se peleaban por ellos. La salida no cambia.
- **Lo que aún no se admite con `[[crosses]]`**: salto de índice,
  contaminación y cobertura propia de la descendencia (3.0.0).

## 3.0.0-alfa.2

Segunda versión de prueba de la versión 3, la primera con todos los diseños
de cruce. Sigue sin ser una publicación. Sin `[[crosses]]` la salida es la de
la 2.0.2, salvo la versión. Los cruces `f1` y `f2` de la 3.0.0-alfa.1 dan los
mismos descendientes, tramos, verdad y lecturas; en `scenario.json` ganan
`inbred_parents` (en `parameters.crosses`) y `purification` (en
`crossovers`, `null` sin purificación).

- **Tres diseños nuevos**: `backcross` (con `backcrosses`, de 1 a 50, por
  omisión 1; vuelve siempre a A, y la copia 1 es el gameto de A), `ril`
  (con `generation`, obligatoria, de 2 a 50: una F2 y autofecundaciones
  hasta la F*g*) y `dh` (un gameto de la planta F1, duplicado). Todos salen
  de una sola planta F1, `<id>_F1`, que se escribe; cada línea tiene sus
  propias plantas intermedias, que no se escriben. Una clave de un diseño en
  otro es un error.
- **Mapa de recombinación por cruce**, `recombination_map`, en vez de
  `recombination_rate`: el mismo formato, techo y relleno del principio que
  el de `[founders]` (puede ser el mismo fichero), con los errores y el aviso
  nombrando el cruce. Cada secuencia de la referencia necesita filas. El
  hueco entre las bases *k* y *k* + 1 toma la tasa de la fila que cubre la
  base *k* + 1, como msprime. `scenario.json` anota el nombre, la huella y
  las bases rellenadas, y la huella de reanudación de `gps batch` cuenta el
  fichero.
- **Purificación de los parentales**, `inbred_parents = true`: cada parental
  se sustituye en el cruce por un doble haploide suyo, `<id>_A` y `<id>_B`,
  que se escriben como los demás individuos del cruce, delante de la planta
  F1. En `ancestry.tsv`, los descendientes vienen de ellos (siempre de su
  copia 1), y sus propias filas dicen de qué copia del parental original
  viene cada trozo. Con el mismo parental dos veces salen dos purificados
  distintos.
- **`scenario.json`** cuenta los entrecruzamientos de cada generación del
  linaje (de la 2 a la `g` en una RIL, de la 2 a la `n` + 1 en un BC*n*), y
  aparte los de la purificación y los de la planta F1.
- **Lo que aún no se admite con `[[crosses]]`**: `[microsatellites]` y
  estructurales (3.0.0-alfa.3); salto de índice, contaminación y cobertura
  propia de la descendencia (3.0.0).

## 3.0.0-alfa.1

Versión de prueba de la versión 3 (poblaciones segregantes): gps cruza
individuos del escenario. No es una publicación: sus claves y salidas pueden
cambiar hasta la 3.0.0. Sin `[[crosses]]` la salida es la de la 2.0.2, salvo
la versión que anotan la verdad y `scenario.json` (y, por ella, a veces los
bytes del índice `.tbi`).

- **La sección `[[crosses]]`**, con los diseños `f1` y `f2`: cada cruce
  nombra dos individuos de `[[populations]]` (pueden ser el mismo), el
  número de descendientes y una tasa uniforme de entrecruzamiento por base
  y meiosis (de 0 a 1e-4). La F2 sale de una sola planta F1, `<id>_F1`, que
  también se escribe. Ejemplo que se ejecuta: `uso/cruces.toml`; las claves,
  comentadas, en `uso/referencia.toml`.
- **La meiosis** no tiene interferencia y cada secuencia es un cromosoma. Un
  entrecruzamiento que caería entre loci que podrían compartir registro de
  la verdad se desplaza al final de ese grupo, para que ningún registro de
  un descendiente mezcle dos copias.
- **Los descendientes son individuos más**: columnas del VCF detrás de las
  de `[[populations]]`, haplotipos, cadenas y lecturas como los demás. Lo de
  los individuos de `[[populations]]` sale igual que sin cruces.
- **`ancestry.tsv`**: de qué copia de qué parental viene cada tramo de cada
  copia de cada individuo de un cruce (base 1, cerrado).
- **`scenario.json`** anota los cruces en `parameters.crosses` y, en el
  bloque `crosses`, la heterocigosis de cada parental y los
  entrecruzamientos sorteados, desplazados y descartados.
- **Lo que aún no se admite con `[[crosses]]`**, con un error que dice en qué
  versión llega: retrocruce, RIL, dobles haploides, mapa de recombinación y
  purificación (3.0.0-alfa.2); `[microsatellites]` y estructurales
  (3.0.0-alfa.3); salto de índice, contaminación y cobertura propia de la
  descendencia (3.0.0). La guía tendrá su sección de cruces en la 3.0.0.

## 2.0.2

Correcciones. La salida de lo que ya funcionaba no cambia, salvo la versión
que anotan la verdad y `scenario.json` (y, por ella, a veces los bytes del
índice `.tbi`).

- **Comprobación de que los linajes muestreados pueden juntarse**, con el
  depurador de demografías de msprime. Mirando hacia atrás, gps sigue dónde
  pueden estar los linajes en cada época y, en la más antigua, exige que la
  migración comunique todos los demes donde pueden acabar. Antes solo
  detectaba dos demes sin ningún vínculo; con un pulso de proporción menor
  que 1 entre dos demes sin ancestro, o una migración solo en una ventana
  cerrada, msprime podía quedarse sin acabar, sin avisar. Ahora es un error
  que dice qué demes quedan separados y cómo arreglarlo (guía, sección 4.1,
  «Varias poblaciones»). El mensaje cambia también en el caso que ya se
  detectaba.

## 2.0.1

Correcciones. La salida no cambia, salvo la versión que anotan la verdad y
`scenario.json` (y, por ella, a veces los bytes del índice `.tbi`).

- **Techo de la recombinación de los fundadores, de 0,5 a 1e-4 por base y
  generación**, en `recombination_rate` y en cada fila de
  `recombination_map` (10 000 cM/Mb). Con tasas mayores msprime no acababa
  en un tiempo razonable, sin avisar; las tasas reales más altas rondan
  1e-5. Por encima, ahora es un error de configuración que lo explica. La
  guía (sección 4.1) dice de qué depende el tiempo de msprime y qué hacer si
  no acaba.

- **Un fichero de entrada comprimido con un bloque BGZF corrupto** (el VCF de
  `genotypes` o de `vcf`, la tabla de `changes`, la lista de estructurales o
  la de tramos de homocigosis) hacía que gps se detuviera con un fallo
  interno (`range end index … out of range`). Ahora da un error que dice qué
  fichero no se puede descomprimir. Pasaba también en la 1.0.0.

## 2.0.0

La versión 2 frente a la 1.0.0: los individuos pueden salir de una historia
demográfica simulada con msprime (`[founders]`, guía, sección 4.1). Sin
`[founders]` todo funciona como antes y no hace falta Python.

- **Una o varias poblaciones**, con tamaños, separaciones, cuellos de botella
  y migración en formato demes, y ligamiento dentro de cada secuencia.
- **Huecos en el modelo**, que `gps batch` puede rellenar fila a fila.
- **Mapa de recombinación** en formato HapMap, o una tasa uniforme.
- **Autofecundación** (`selfing`, solo diploides).
- **Indels y estructurales ligados** (deleciones e inserciones), que heredan la
  genealogía.
- **Microsatélites ligados**, con mutaciones de un paso en cada tracto.
- La genealogía de cada secuencia se puede escribir (`[output] trees`).

Respecto a las versiones alfa, esta última entrega arregla dos cosas:

- **Memoria con estructurales frecuentes de los fundadores.** Cada estructural
  se guardaba una vez por cada copia que lo llevaba. El tomate de 10 Mb con
  todo activado y 5000 individuos abortaba con más de 8 GB; ahora termina con
  3,0 GB y 30 min.
- **Velocidad de los escenarios solo con SNP.** Desde la alfa.4 eran más
  lentos. El humano de 50 Mb con 5000 individuos tardaba 186 s y ahora tarda
  130 s, un 30 % menos.

## 0.8.0

- Con `genotypes` o `changes`, un microsatélite con una deleción que acaba en
  su base de anclaje y una inserción en ella (o un SNP y una inserción en
  ella) se **retira**, como ya pasaba con `tsv`; antes quedaba como
  microsatélite y deslizaba.
- Aviso nuevo en `stderr`: si ninguna longitud del inserto cabe en ninguna
  secuencia, no saldrá ninguna pareja de lecturas.
- La guía explica cómo se reparte la profundidad entre muchas secuencias
  cortas (la salida no cambia).

## 0.9.0

- `individual_inbreeding` (la F propia de cada individuo) admite
  `{ model = "beta", mean, sd }`; la forma `uniform` no cambia.

## 1.0.0

- Con `genotypes` o `changes`, una inserción delante de una tirada de bases
  iguales que sigue dentro de un microsatélite **ya no lo retira**, como con
  `tsv`.
- Un lote interrumpido ya no puede dejar un escenario obsoleto a medio borrar
  marcado como terminado.
- El mensaje del microsatélite con más de 256 alelos dice cuántos vienen de
  los sitios que absorbió.
- La guía documenta límites que ya existían: un microsatélite pegado a un
  estructural de su copia no tartamudea en ella, y añadir un individuo cambia
  los alelos de los microsatélites de los demás.

## 2.0.0-alfa.1

- Sección nueva **`[founders]`**: los individuos se generan con msprime a
  partir de una historia demográfica en formato demes, con ligamiento dentro
  de cada secuencia. Claves: `model` (el fichero demes), `snp_rate` (mutación),
  `recombination_rate` (recombinación uniforme), `python` (intérprete en lugar
  de uv) y `[founders.parameters]` (valores de los huecos del modelo). En esta
  versión se muestrea un solo deme y `gps batch` no admite `[founders]`.
- Clave nueva `[output] trees = true`: escribe la genealogía de cada
  secuencia en `trees/`; sin `[founders]` es un error.
- Con `[founders]`, `scenario.json` lleva un bloque `founders`.
- Con variantes dadas como genotipos faseados (`genotypes`), gps gasta mucha
  menos memoria: lee el VCF en flujo y guarda cada alelo compacto. La salida
  no cambia.

## 2.0.0-alfa.2

- Con `[founders]` se muestrean **varias poblaciones** (una `[[populations]]`
  por deme), con separaciones y migración.
- **`gps batch` admite `[founders]`**: los valores de `[founders.parameters]`
  pueden ser huecos de la tabla; un modelo inválido deja su fila `failed`. La
  reanudación tiene en cuenta el fichero demes, el mapa y, con `python`, las
  versiones de su entorno.
- Clave nueva `recombination_map`: mapa de recombinación en formato HapMap, en
  lugar de `recombination_rate`. `scenario.json` anota entonces el mapa y las
  bases que hubo que rellenar, y gps lo avisa.
- Los avisos de msprime y de los fundadores salen como `gps: aviso: …`.
- `batch.tsv`, columna `error`: el error completo desde `gps: error`, no solo
  su primera línea, sin los avisos.

## 2.0.0-alfa.3

- Clave nueva **`[founders] selfing`**: autofecundación (solo diploides).
  Reduce la recombinación e iguala las dos copias de secuencias enteras en
  cada individuo.
- El bloque `founders` de `scenario.json` lleva la clave `selfing` (`null` sin
  autofecundación).

## 2.0.0-alfa.4

- Claves nuevas **`[founders] indel_rate`** y **`structural_rate`**: *indels*
  y estructurales **ligados**, que segregan en la población y heredan la
  genealogía. Sección nueva `[founders.structural]` (`insertion_fraction`,
  `min_length`, `max_length`). Solo deleciones e inserciones.
- Un alelo que no cabe como *indel* o estructural se queda como SNP y se
  cuenta por motivo; no es un error.
- El bloque `founders` de `scenario.json` anota las tasas, `structural`, y
  `converted`, `kept_as_snp` y `deletion_lost` (sitios que las deleciones
  de los fundadores dejaron sin portadoras) por secuencia y en total. Los
  estructurales ligados cuentan en las clases de `counts.structural`, y
  aparte en `counts.structural.founders`.

## 2.0.0-alfa.5

- **Microsatélites ligados**: `[microsatellites]` ya se admite con
  `[founders]`, con la clave nueva **`[founders] microsatellite_rate`** (tasa
  por repetición y generación, sin valor por omisión). msprime pone mutaciones
  de un paso en cada tracto y sus alelos heredan la genealogía. Con
  fundadores, `mean_steps` es un error y `expansion_bias` no puede ser 0 ni 1.
  El tartamudeo de las lecturas funciona como siempre.
- Con `[microsatellites]` y `[founders]`, en los tractos no hay SNP, *indels*
  ni estructurales de los fundadores, y añadir un tracto cambia las mutaciones
  de su secuencia.
- `scenario.json` anota `founders.microsatellite_rate`,
  `founders.counts.microsatellites` y `microsatellites` por secuencia.

## Lo que aún no está en la 2.0.0

Con `[founders]` no hay inversiones ni duplicaciones ligadas, ni se admiten
`[roh]` ni la endogamia por población o individuo.
