# Novedades de `gps` desde la versión 0.7.0

Para quien usaba la 0.7.0 y pasa a la 2.0.0-alfa.5. Cómo se usa cada cosa,
en `GUIA.md`.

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
- **El bloque `founders` de `scenario.json`** tiene claves nuevas en la
  2.0.0-alfa.4; sin `indel_rate` ni `structural_rate`, la verdad y las
  lecturas salen como en la alfa.3. La 2.0.0-alfa.5 añade otras con
  `[microsatellites]`; sin esa sección, la verdad y las lecturas salen como en
  la alfa.4.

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

## Lo que aún no está en la 2.0.0-alfa.5

Con `[founders]` no hay inversiones ni duplicaciones ligadas, ni se admiten
`[roh]` ni la endogamia por población o individuo.
