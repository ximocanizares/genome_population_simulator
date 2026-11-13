# Guía de uso de `gps`

`gps` simula poblaciones de genomas pequeños (hasta 1 Mb) con su verdad
conocida: una referencia, un VCF faseado con todas las variantes de cada
individuo y, si se piden, lecturas Illumina pareadas. Sirve para generar
cientos o miles de escenarios con los que probar llamadores de variantes.

Esta guía es para quien usa el programa sin conocer su código, en particular
un agente que atiende a un genetista. Trabaja **fuera** del repositorio: su
`CLAUDE.md` es política de desarrollo y no se aplica al uso. Aquí, `REPO` es
la ruta del repositorio y `gps` es
`REPO/target/x86_64-unknown-linux-gnu/release/gps`.

## 1. Qué hace y qué no hace

Hace, en cada escenario: una **referencia** simulada o suministrada
(FASTA; la N se conserva); **SNP e *indels* de 1 a 49 pb** compartidos por la
población, generados con un espectro de frecuencias o suministrados;
**individuos** en una o varias poblaciones, de ploidía 1 a 10, con
Hardy-Weinberg, endogamia F (por población o por individuo) y tramos de
homocigosis (estos dos, solo diploides); **microsatélites** de motivo de 1 a
6 pb, detectados en la referencia (y plantados si es simulada), con alelos
por deslizamiento; **estructurales** de 50 pb o más por copia (deleciones,
inserciones, duplicaciones en tándem y dispersas, con divergencia y
orientación invertida, e inversiones); **variantes privadas** de un
individuo y unos pocos portadores; y **lecturas** pareadas 2 × 150 pb con
los errores y calidades de un perfil HiSeq X, con tartamudeo, PCR,
quimeras, salto de índice y contaminación opcionales.

No hace: BAM ni CRAM (solo FASTQ), lecturas largas o de un solo extremo,
varias bibliotecas por escenario, genomas grandes, desequilibrio de
ligamiento ni fundadores por coalescente, evolución, cruces, pedigríes,
recombinación, translocaciones, estimación previa de recursos ni interfaz
gráfica. Tampoco, por ahora: lista explícita de tramos de homocigosis,
releer una verdad con estructurales como entrada, ni contaminación con un
donante elegido.

## 2. Instalación

Linux (o WSL) con `git`, `curl` y un enlazador de C (`build-essential` en
Debian o Ubuntu):

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh   # Rust
cd REPO && cargo build --release --locked --target x86_64-unknown-linux-gnu
```

`rust-toolchain.toml` fija Rust 1.97.1 y `rustup` lo descarga solo. El
binario queda en `REPO/target/x86_64-unknown-linux-gnu/release/gps`;
`gps --version` da la versión (`gps 0.3.0`) y `gps --help` resume órdenes,
salida y nombre de lectura. No hace falta nada más para ejecutarlo:
`bcftools` y `tabix` 1.24 solo sirven para **comprobar** la salida.

## 3. El ciclo de trabajo

### 3.1. Un escenario

1. Escribe un TOML partiendo de `REPO/uso/referencia.toml` o de un ejemplo
   (sección 4). Fija `seed` si el resultado debe poder repetirse.
2. `gps run escenario.toml --output salida` (`salida` no debe existir). Al
   terminar imprime `gps: escenario terminado: N registros en la verdad, M
   parejas de lecturas`.
3. Lee `salida/scenario.json`: comprueba que lo realizado es lo pedido y
   busca ahí las cifras (sección 5.4).

Opciones: `--threads N` (por omisión, todos los núcleos), `--seed <64 hex>`
(manda sobre la del TOML), `--no-reads` (ignora `[reads]`) y `--config-base
<dir>` (desde dónde se resuelven las rutas del TOML; por omisión, su
directorio). Misma configuración, semilla y versión dan los mismos bytes con
cualquier número de hilos.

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
  hilos de cada uno (por omisión, 1); `--no-reads`: sin lecturas.
- Antes de lanzar nada, rellena y valida **todas** las filas.
- **Se reanuda** relanzando la misma orden: salta lo `complete` que no ha
  cambiado y rehace el resto; añadir filas solo ejecuta las nuevas.
  Recompilar `gps` rehace el lote entero.
- `--after '<orden>'`: se ejecuta con `sh -c` al terminar cada escenario,
  desde el directorio donde se lanzó el lote, con `GPS_SCENARIO_ID`,
  `GPS_SEED` y `GPS_SCENARIO_DIR` (ruta absoluta y provisional del
  escenario: úsala en la orden, no la guardes). Si falla, el escenario queda
  `failed` y el lote sigue (y al final sale con código 1). Ejemplo:
  `--after 'mi_llamador.sh "$GPS_SCENARIO_DIR" && rm -r "$GPS_SCENARIO_DIR/reads"'`.
- Repetir un escenario con `gps run`: `gps run lote/.configs/<id>.toml
  --seed <su seed de batch.tsv> --config-base <directorio de la plantilla>
  --output otra` da la misma verdad.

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
| `[reference]` | Referencia simulada (`composition`, `sequences`) o suministrada (`fasta`) |
| `[snvs]` | SNV compartidos: generados (`snps`, `snp_mean` o `snp_density`; ídem `indels`; perfil; `[[snvs.regions]]`) y suministrados (`tsv`, `vcf`, `genotypes`, `changes`) |
| `[[populations]]` | `id`, `size` o `individual_ids`, `inbreeding`, `individual_inbreeding`, `frequencies` (obligatoria con SNV generados) |
| `[microsatellites]` | Detección y deslizamiento (`mean_steps`); `[[microsatellites.planted]]` planta motivos en la referencia simulada |
| `[reads]` | Lecturas: `coverage` (obligatoria), longitud, inserto, `errors`, `quality_read_sd` y `quality_base_sd` (dispersión de las calidades por lectura y por base; se escriben en los siete niveles de un HiSeq X y el error medio de cada ciclo es el de la curva del perfil; con las dos en 0, la curva fija) |
| `[reads.stutter]` | Tartamudeo; exige `[microsatellites]`. Sin él no hay tartamudeo, tampoco con PCR |
| `[reads.pcr]` | Duplicados y tartamudeo clonal (`duplicate_fraction`, `cycles`, `efficiency`) |
| `[reads.chimeras]`, `[reads.index_hopping]`, `[reads.contamination]` | Quimeras; salto de índice (dos individuos o más); contaminación (dos o más por población) |
| `[structural]` | `list` y una subsección por clase (`deletions`, `insertions`, `tandem_duplications`, `inversions`, `dispersed_duplications`) con `mean` por copia y longitudes |
| `[private]` | Variantes privadas por copia y portadores extra |
| `[roh]` | Tramos de homocigosis (`mean`, `min_length`, `max_length`) |
| `[output]` | `haplotypes = true` escribe el FASTA de cada copia |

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
| `[structural] list` | `individual copy contig position class length copies source_contig source_position orientation`; `class` `DEL`, `INS`, `DUP`, `INV` o `DISP`; `.` donde no aplica |

## 5. La salida

```
salida/
  reference.fa                 referencia final, en mayúsculas
  truth.vcf.gz, .tbi           la verdad (VCF 4.5, BGZF) y su índice
  scenario.json                parámetros efectivos, semilla, versión y recuentos
  haplotypes/<individuo>.fa    con [output] haplotypes = true
  reads/<individuo>_R1.fastq.gz, _R2.fastq.gz   con [reads] (BGZF)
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
  solapa entre copias se funde en un registro multialélico.
- **Microsatélites, excepción:** el registro no se recorta ni se alinea.
  `REF` es la base de anclaje (la anterior al tracto) más el tracto entero, y
  cada `ALT` lleva el anclaje y el alelo entero. `INFO` da por `ALT`: `RUS`
  (motivo), `RUL` (su longitud), `RUC` (unidades; decimal si no es entera),
  `RB` (bases del tracto) y `RN=1`, sin contar el anclaje. Las unidades de
  `REF` son `(longitud de REF − 1) / RUL`. Ejemplo: `REF=TCACACACACACACA`,
  `ALT=TCACACACACACA`, `RUC=6`: la referencia tiene 7 `CA` y el alelo 6. Un
  SNP que cae en el tracto se absorbe como un alelo más.
- **Estructurales**, cada uno en su registro, con `SVTYPE` (`DEL`, `INS`,
  `DUP`, `INV`), `SVLEN` y, en duplicaciones, `CN` (copias en la copia que la
  lleva). Hasta 1000 pb de cambio (en una duplicación, lo añadido) van
  **explícitos**; por encima, **simbólicos** (`<DEL>`, `<INS>`,
  `<DUP:TANDEM>`, `<INV>`) con `END`. La duplicación en tándem explícita es
  una inserción tras el anclaje; la inversión explícita no lleva anclaje
  (`POS` es la primera base invertida); la duplicación dispersa es
  `SVTYPE=INS` con `ORIGIN=contig:inicio-fin`, la región copiada.
- **Varios registros en una posición**, solo con estructurales: primero el
  de las variantes pequeñas, después los estructurales.
- **Alelo `*`:** lo lleva la copia cuya deleción (estructural o pequeña)
  borró la base de `POS`. Si la conserva y solo pierde la cola, lleva 0;
  inversiones y duplicaciones no borran y dan 0. En un microsatélite el `*`
  lleva `RN=0`; en un estructural, `SVLEN` y `CN` llevan `.` para él.

Comprobación opcional: `bcftools consensus -H 1 -s P1_1 -f reference.fa
truth.vcf.gz` reproduce la copia 1 de `P1_1` del FASTA de haplotipos, salvo
con alelos simbólicos distintos de `<DEL>`, que `consensus` no admite.

### 5.2. Haplotipos

`haplotypes/<individuo>.fa`: un registro por copia y secuencia, llamado
`individuo#copia#secuencia` (`>P1_1#2#chr1`), con todo aplicado; de ahí
salen las lecturas. Sin comprimir: algo más de 1 byte por base, copia e
individuo.

### 5.3. Lecturas y nombre de lectura

Calidades Phred+33. R1 y R2 de una pareja llevan el **mismo nombre**, sin
`/1` ni `/2`, con el origen verdadero en campos separados por `:`:

```
@P1_1:2:chr1:23873:+:24068:-:1:1:-
 individuo:copia:secuencia:inicio_R1:hebra_R1:inicio_R2:hebra_R2:pareja[:familia][:quimera]
```

- `inicio_R1`, `inicio_R2`: base más a la izquierda de cada lectura **en el
  haplotipo de esa copia** (base 1), no en la referencia; el inserto es
  `|inicio_R1 − inicio_R2| +` longitud de lectura. Hebra `+`: la lectura es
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

### 5.4. `scenario.json`

`parameters` (todos los parámetros efectivos, con los valores por omisión),
`counts` (recuentos del escenario), `individuals` (uno por individuo, en
orden), y `program`, `version`, `seed`, `random_algorithm`. Las claves de
una capacidad solo aparecen si está activa.

Los nombres de las claves dicen lo que cuentan. Conviene saber que `sites`,
`snps`, `insertions` y `deletions` cuentan los sitios compartidos de la
matriz, se escriban o no en el VCF (`vcf_records` cuenta los registros);
`read_pairs` son las parejas sorteadas y `read_pairs_in_files` las que hay
en los ficheros (difieren con contaminación); y que en `individuals[i]`
están, entre otros, `alternate_alleles_per_copy`, `pcr_duplicates`,
`stutter_events`, la F usada (`inbreeding`) y los tramos de homocigosis
(`roh.runs`, con secuencia, inicio y fin).

**Tartamudeo.** `stutter_events` cuenta pasos de tartamudeo sin PCR, uno por
pareja y tracto: **no** es el número de microsatélites distintos, y un paso
en el centro del inserto no se ve en ninguna lectura. El clonal de la PCR
solo tiene total (`counts.pcr.clonal_net_steps_written`). Los alelos de cada
individuo (línea germinal) están en el VCF. No se publica qué lectura o qué
locus tartamudeó; para saberlo, simula con `errors = false` y `haplotypes =
true` y compara cada lectura con su trozo de haplotipo: una diferencia de
longitud en un tracto es tartamudeo.

Microsatélites de `P1_03` con algún alelo distinto de la referencia:

```bash
bcftools query -s P1_03 -i 'INFO/RUL>0 && GT!="0|0"' -f '%CHROM\t%POS\t[%GT]\n' truth.vcf.gz
```

### 5.5. `batch.tsv`

Una fila por escenario: `scenario_id`, `seed`, `status` (`complete` o
`failed`), `seconds` (con `--after`), `bytes` (tras `--after`), `vcf_blake3`
(huella de `truth.vcf.gz` antes de `--after`), `config_hash` (huella de
reanudación) y `error`. Las filas que salen de la tabla se conservan al
final.

## 6. Cuánto tarda y cuánto ocupa

Medido en una máquina de 14 núcleos (`REPO/benchmarks/funcion-1/resultados.tsv`,
entregas 7 a 7c). La memoria no pasa de unas decenas de MB.

| Escenario | 1 hilo | 8 hilos | Disco |
|---|---:|---:|---:|
| R0: 100 kb, 50 individuos, 30×, microsatélites, PCR | 3,7–4,2 s | 0,8–0,9 s | 67 MB |
| R1: 1 Mb, 100 individuos, 30×, microsatélites | 54–60 s | 12–16 s | 1,39 GB |
| R2: 1 Mb, 1000 individuos, 10 000 SNV, sin lecturas | 2,0 s | 1,8–1,9 s | 5 MB |
| R1 con todo activado, medido una vez para esta guía | — | 18,3 s | 1,41 GB |
| Lote de 100 escenarios tipo R0, `--jobs 8` | — | 94 s | 6,7 GB |

Casi todo el tiempo y el disco son las lecturas. **Regla aproximada**
(extrapolada de R0 y R1): 0,47 MB de disco y 0,02 s de CPU por individuo,
por × de cobertura y por Mb. Sin lecturas, 1 Mb y 1000 individuos cuestan
segundos y unos MB.

**Mil escenarios R1 ocupan 1,4 TB.** En lotes grandes usa `--no-reads` si
basta la verdad, o `--after` para procesar y borrar las lecturas de cada
escenario. Antes de un lote grande, calcula su disco y prueba dos filas.

## 7. Limitaciones

Población y verdad:

- Cada locus se sortea independiente: no hay desequilibrio de ligamiento.
- Microsatélites (anotadas en `parameters.microsatellites.slippage_limitations`):
  cada copia deriva por su cuenta del alelo de la referencia, sin
  ascendencia compartida, y el espectro es más plano que el real; el número
  de pasos es un sorteo único, no un proceso en el tiempo; la referencia
  puede llevar un alelo que ningún individuo lleva; un alelo absorbido de la
  matriz no desliza.
- Dos microsatélites a menos de 15 pb **no** se agrupan en un registro.
- Una variante privada nunca cae en un sitio de la matriz, en un
  microsatélite, en su anclaje ni en la base siguiente; dentro de un tramo de
  homocigosis no se copia a la otra copia (`parameters.private.limitations`).
- Un estructural anula las variantes pequeñas de su copia que toca
  (`small_alleles_cancelled`); dentro de una inversión, el microsatélite de
  esa copia queda con el alelo de referencia.
- La divergencia y la orientación de una duplicación **simbólica** no están
  en el VCF, solo en el FASTA de haplotipos (`counts.structural` las cuenta).
- Con genotipos suministrados sin normalizar, una inserción y una deleción de
  una copia que juntas dan la referencia dejan la verdad bien, pero
  `net_null_copies` no cuenta esa copia y `alternate_alleles_per_copy` le
  cuenta dos alelos.
- Releer como `genotypes` una verdad propia: los alelos simbólicos y el `*`
  se rechazan, y un estructural explícito se aplica como una variante más
  (sale sin `SVTYPE`). Un microsatélite cuyo anclaje lleva un SNP se retira y
  sale recortado y sin `RUC`, con los mismos genotipos (en R0, 1 de 68).

Lecturas:

- Las calidades son la curva del perfil por posición más un desplazamiento
  por lectura y otro por base, normales e independientes (`quality_read_sd`
  y `quality_base_sd`, 1,5 y 2,5 por omisión), llevadas al nivel más
  cercano de 2, 12, 22, 27, 32, 37 y 41 (una aproximación a los niveles que
  escribe un HiSeq X, no su tabla). Cada base yerra con la probabilidad de
  su nivel, y el error medio de cada ciclo es el de la curva; por eso la
  calidad media queda algo por encima de la curva. No hay tramos malos
  dentro de una lectura ni relación entre R1 y R2.
- La pareja contaminante llega terminada y no pasa por la PCR del receptor
  (`parameters.reads.contamination.limitations`); cada receptor recibe de
  todos los demás de su población.
- En una quimera, el GC que decide la PCR y el tamaño de la familia se
  calculan sobre la molécula original.
- La calibración del tartamudeo clonal es aproximada
  (`parameters.reads.pcr.clonal_stutter.coarse_reason`).

## 8. Errores frecuentes

Comprobados con `gps` 0.3.0. Un error de argumentos sale con código 2 y la
ayuda; uno de configuración o de ejecución, con código 1 y `gps: error: …`.
Un `gps run` que falla no deja directorio de salida.

| Mensaje (abreviado) | Causa y arreglo |
|---|---|
| `la salida salida ya existe; no se sobrescribe` | Otro `--output`, o bórralo si es tuyo |
| `falta la semilla: escribe seed en la configuración o usa --seed` | Añade una de las dos |
| `la semilla debe tener exactamente 64 cifras hexadecimales` | 64 cifras `0-9a-f` |
| `unknown field snp, expected one of …` (con línea) | Clave mal escrita: usa una de la lista |
| `missing field cycles` (con la línea de la sección) | Falta una clave obligatoria |
| `la población «P1» necesita frequencies porque la matriz se genera` | Añade `frequencies = { model = "uniform", min = 0.05, max = 0.5 }` |
| `[snvs] declara el número de SNP de más de una forma` | `snps`, `snp_mean` y `snp_density` se excluyen |
| `[reads.stutter] necesita la sección [microsatellites]`; `homopolymer_pcr_fold necesita la sección [reads.stutter]` | Añade la sección que pide |
| `[reads.contamination] necesita al menos dos individuos en cada población` (o `[reads.index_hopping]` en el escenario) | Más individuos, o quita la sección |
| `[[microsatellites.planted]] solo se admite con la referencia simulada` | Con `fasta` no se planta |
| `el motivo «AC» no cabe en la secuencia … baje la densidad` | Baja `per_mb` |
| `… solo se admite en diploides` (`[roh]`, endogamia) | `ploidy = 2` o quita la sección |
| `hace falta 50 ≤ min_length ≤ max_length` | Por debajo de 50 pb, usa *indels* de `[snvs]` |
| `ref «G» no coincide con la referencia en chrA:1000 («C»)` | Pon la base de la referencia |
| `chrA:2001 CC>C no está normalizado; su forma normal es chrA:1998 GC>G` | Usa la forma que da el mensaje |
| `la primera línea del TSV de sitios debe ser «contig<tab>…»` | Cabecera exacta, con tabuladores |
| `falta --seed (la raíz del lote)` | En `gps batch`, `--seed` es obligatoria |
| `el hueco «{{n}}» no tiene columna`; `la columna «extra» no aparece como hueco` | Una columna por hueco y viceversa |
| `la salida L5 existe, no está vacía y no es un lote de gps` | Otro `--output` |
| `--after salió con exit status: 3` (escenario `failed`) | Arregla la orden y relanza: rehace solo ese |

## Para el `CLAUDE.md` de tu agente

```
Para simular con gps, lee REPO/uso/GUIA.md (sustituye REPO por la ruta del repositorio).
```
