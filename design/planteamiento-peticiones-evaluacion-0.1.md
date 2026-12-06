# Planteamiento de las peticiones del estudio de evaluación

- **Fecha:** 4 de diciembre de 2026.
- **Estado:** **decidido por el responsable el 04/12/2026**: todas las
  decisiones de la sección 3 según su recomendación (PE-1 a, PE-2 b, PE-3 a,
  PE-4 a con umbral del 1 %, PE-7 a, PE-9 a, PE-11 a, PE-12 a; orden 12, 13
  y 14). La entrega 12 empieza ese mismo día; la 13 y la 14, después.
  **Petición 13 añadida el 05/12/2026** (sección 2.13): el responsable eligió
  corregir los textos sin cambiar el modelo (PE-14); entra en la entrega 14.
- **Qué cubre:** las doce peticiones de
  `simulator_evaluation/design/comprobaciones/peticiones-gps.md` (el
  «informe»), escritas por el estudio que evalúa llamadores de variantes con
  poblaciones simuladas por `gps` y que comprueba desde fuera lo que promete
  la guía.
- **Versión evaluada:** `gps 0.5.2`, rama `funcion-1`, commit `f73d737`, que
  es también la cabeza de la rama el 04/12/2026: todo lo que dice el informe
  sigue vigente.
- **Autoridad:** manda `design/especificaciones-funcion-1-0.1.md` (la
  especificación). Casos límite: `design/casos-limite-funcion-1-0.1.md`. Uso:
  `uso/GUIA.md` (la guía) y `uso/referencia.toml`. Cifras:
  `benchmarks/funcion-1/`. Forma de trabajo: `CLAUDE.md`.
- **Cómo se ha hecho.** Se ejecutaron los doce casos del informe tal como
  están escritos, cada uno en un directorio vacío, con el binario compilado de
  `f73d737`, `bcftools`, `samtools` y `tabix` 1.24 (el 04/12/2026, fuera de
  este repositorio). Se leyeron las líneas de la guía, la especificación y el
  código que cita cada petición, y lo que hacía falta para juzgarla
  (`src/vcf.rs`, `src/reads.rs`, `src/config.rs`, `src/stutter.rs`,
  `src/microsatellite.rs`, `src/pcr.rs` y la deuda DT-066 del programa
  viejo). **No** se han ejecutado `cargo test`, las puertas ni el banco: nada
  de esto cambia código.

## 0. Resumen

**Los doce casos se reproducen exactamente**, con las mismas cifras que da el
informe (por ejemplo, 10 424 duplicados de 100 000 parejas en la petición 1;
el registro `101 T>CCT,CCTA,TA` y su atomización con dosis imposibles en la
2; media del inserto 403,4 y máximo 450 en la 4; 347,5 frente a 350,1 en la
5). **Ninguna es un error de cálculo.** Se reparten así:

| Clase | Peticiones | Cambia la salida |
|---|---|---|
| Error de la guía (dice algo falso) | 6 | No |
| Aclaraciones de la guía (no dice algo que hace falta) | 1, 5, 7, 8, 9 (en parte), 11, 12 | No |
| Aviso que falta | 4 (y cubre también la 5) | Solo `stderr` |
| Volver sobre una decisión ya tomada | 2 | Sí, la verdad |
| Dato nuevo que publicar | 9 y 10 (un fichero opcional) | Solo con la opción nueva |
| Error de la guía, la especificación y `scenario.json` (añadida el 05/12/2026) | 13 | Solo un texto de `scenario.json` |
| Forma de la verdad que se puede deducir ya | 3 | No, si basta la guía |

Tres matices al informe, que cambian cómo se responde:

1. **La fusión de la petición 2 no es un descuido: es una decisión.** Es el
   caso límite 18 (`400 TACGGA>CCAT`), heredado de la deuda DT-066 del
   programa viejo y **ratificado por el responsable el 9/11/2026**
   (`src/vcf.rs`, cabecera y función `joins`). DT-066 ya decía que «por la
   letra» de la norma se esperarían dos registros y que no se perdía
   información. Lo nuevo es la consecuencia que entonces no se vio:
   `bcftools norm -a`, que usan casi todas las canalizaciones de comparación,
   atomiza mal el registro fundido. Reabrirla es decisión del responsable
   (PE-2).
2. **El deslizamiento de los alelos cuenta las unidades igual que el
   tartamudeo** (petición 8, que lo dejaba sin comprobar): los dos usan la
   misma función, `longest_run` (`src/stutter.rs`), que cuenta en cualquier
   rotación del motivo; el deslizamiento la llama desde
   `src/microsatellite.rs`.
3. **La suma de la petición 12 es exacta solo sin nada suministrado.**
   `absorbed_sites` cuenta todo sitio absorbido, de cualquier clase y origen
   (`src/microsatellite.rs`, líneas 359 y 376). Lo generado solo puede dar
   SNP absorbidos, porque un *indel* generado no puede caer en un tracto ni en
   la base anterior (guía, sección 4, fila de `[snvs]`); un *indel*
   suministrado sí se absorbe y rompe la suma.

**Propuesta de trabajo:** tres entregas. La **12** (guía, un aviso y una
prueba que fija una promesa) no cambia ningún fichero de salida y se puede
hacer ya. La **13** cambia la verdad y depende de PE-2. La **14** añade un
fichero opcional de microsatélites y depende de PE-9. Las decisiones, en una
línea cada una:

| # | Decisión | Recomendación |
|---|---|---|
| PE-1 | Duplicados de PCR un 4 % por encima de lo pedido | Decirlo en la guía; no recalibrar |
| PE-2 | Inserción fundida con el cambio que empieza tras su ancla | Escribirlos por separado (deshacer el caso límite 18) |
| PE-3 | Tramo duplicado en tres formas | Una tabla en la guía con la regla de cada forma; sin cambiar la verdad |
| PE-4 | Inserto recortado sin aviso | Aviso cuando la media esperada se aleje más de un 1 % de la pedida |
| PE-7 | Decimales de `RUC` | Decir el formato en la guía; no fijar decimales |
| PE-9 | Publicar los microsatélites (detectados y retirados) | Fichero opcional con todos los tractos detectados y su destino |
| PE-11 | `alternate_alleles_per_copy` no se rehace desde la verdad | Decirlo en la guía, con lo que sí se puede rehacer |
| PE-12 | Suma exacta de SNP | Promesa en la guía, con su condición, y una prueba que la fije |
| PE-14 | Linajes de microsatélites (añadida el 05/12/2026) | Corregir los textos al abanico que hace el código; no cambiar el modelo |

Las peticiones 5, 6 y 8 no necesitan decisión: son frases de la guía.

## 1. Alcance

### 1.1. Qué entra

Las doce peticiones del informe, y la 13, añadida el 05/12/2026, cada una con su destino: la guía, una
entrega de código o «no se hace», con su motivo.

### 1.2. Qué no entra

- **Que un tracto retirado siga tartamudeando** en las copias que lo llevan
  intacto (petición 9). El informe no lo pide; cambiaría F1-SSR-05 y las
  lecturas de todo escenario con retirados. Si se quiere, es una petición
  aparte.
- **Un campo por `ALT` con los loci que lleva** (petición 11, primera
  opción). Exige definir «locus» dentro de un alelo complejo en el formato de
  la verdad; no compensa mientras la guía diga lo que se puede rehacer y el
  fichero de la entrega 14 dé los tractos.
- **Lo que cambia en el estudio de evaluación** cuando salgan estas
  versiones (fijar el commit nuevo de `gps`, quitar las exclusiones que hoy
  aplica por la petición 2, ampliar las comprobaciones). Es trabajo de ese
  proyecto, que no se modifica desde aquí.

### 1.3. Modelo de trabajo

El de `CLAUDE.md`: implementador Opus en esfuerzo alto; una revisión
adversarial independiente por entrega, que reproduce cada hallazgo
ejecutando; los hallazgos vuelven al mismo implementador; el agente raíz
verifica las puertas y la discriminación de las regresiones mutando y
restaurando. La entrega 12 es casi toda texto; su único código (el aviso y
una prueba) sigue igualmente el ciclo, pero la revisión puede ser corta.
Commit y push solo con autorización explícita.

## 2. Petición por petición

Cada apartado dice qué se comprobó, qué dicen la guía, la especificación y el
código, y qué se propone.

### 2.1. Duplicados de PCR por encima de lo pedido (petición 1)

**Comprobado.** Semilla 1, 0,1 pedido: 10 424 duplicados de 100 000 parejas,
igual en `scenario.json` y contados en los nombres. El cálculo del modelo del
informe da 0,02089, 0,10427 y 0,31103 con `early_cycles = 3`, y exactamente
lo pedido con 0. El comentario de cabecera de `src/pcr.rs` (líneas 23 a 30)
dice que la fracción pedida es «la esperada de una biblioteca homogénea» y que
la realizada sale mayor con ciclos explícitos y menor con curva de
composición. La guía no lo dice, y `early_cycles` ni siquiera aparece en
ella (solo en `uso/referencia.toml`, línea 264).

**Opciones.** (a) Decirlo en la guía, fila de `[reads.pcr]` (sección 4) y
tabla de 5.4. (b) Calibrar la inversión con el modelo completo para que la
realizada quede centrada; cambia las lecturas de todo escenario con PCR, y
con curva de composición no neutra seguiría sin centrarse.

**Recomendación:** (a). Va en la entrega 12.

### 2.2. Inserción fundida con el cambio que empieza tras su ancla (petición 2)

**Comprobado.** Con los cambios suministrados del informe, la verdad es
`101 T>CCT,CCTA,TA` con `1|0` y `2|3`; `bcftools norm -a -m-` da en la 101 un
`T>C` que ninguna copia lleva y tres alelos alternativos en una copia
diploide. Los mismos genotipos escritos en dos registros (`100 G>GCC` y
`101 T>TA`) se atomizan sin cambios y `bcftools consensus` rehace las cuatro
copias igual que el FASTA de haplotipos.

**Por qué ocurre.** Es la regla de la inserción justo antes del ancla
(`src/vcf.rs`, cabecera y `joins`): si una copia lleva una inserción anclada
en la última base de un grupo y un sitio que empieza en la base siguiente, los
dos grupos salen en un registro. Caso límite 18, ratificado el 9/11/2026, con
una excepción ya aceptada: junto a un microsatélite salen en dos registros
contiguos y `bcftools consensus` rehace bien cada copia. Es decir, la forma
separada ya existe en la verdad y pasa la puerta externa.

**Qué dice la norma.** F1-VER-02 pide un registro por `CHROM`+`POS` y fundir
lo que se **solapa** entre copias. Aquí nada se solapa: la inserción ocupa la
base 100 y el otro cambio la 101. Separarlos cumple la letra de F1-VER-02
mejor que fundirlos, como ya decía DT-066.

**Opciones.** (a) Mantener la fusión y advertir en la guía (5.1) que
`bcftools norm -a` no atomiza bien estos registros. (b) Escribirlos por
separado: quitar la regla (y su eco en la guía, sección 7, el chain),
precisar F1-VER-02 y el caso límite 18.

**Coste de (b).** Cambia la verdad de los escenarios con *indels* donde se
dé el caso (el informe mide de 5 a 6 registros por escenario con 1000 SNP y
1000 *indels* en 100 kb); sube la versión a 0.6.0 y hay que rehacer las
huellas de la verdad de las pruebas de identidad que lo contengan. Toca el
escritor de la verdad, donde estuvo el grave de la revisión de la 0.5.0, así
que la entrega necesita la búsqueda adversarial larga del escritor y la
puerta externa completa.

**Recomendación:** (b). El daño es real (según el informe, en 18 de cada 20
escenarios densos hay que apartar posiciones de la evaluación de todos los
llamadores) y la forma separada ya está probada junto a los microsatélites.
Va en la entrega 13.

### 2.3. El tramo duplicado en tres formas (petición 3)

**Comprobado.** Las cuatro filas del informe salen igual: tándem explícita con
`POS = END` en el ancla, tándem simbólica con `END` al final del cuerpo,
dispersas con el origen solo en `ORIGIN`. Lo insertado en la explícita es el
cuerpo 2001-2300.

**Observación.** El tramo se puede deducir hoy en las tres formas sin
ambigüedad: tándem explícita, cuerpo de `POS + 1` a `POS + SVLEN`;
tándem simbólica, de `POS + 1` a `END` (`= POS + SVLEN`); dispersa,
`ORIGIN`. `SVLEN` es la longitud del cuerpo en la referencia, no lo
añadido: con `CN = 3`, lo insertado mide 2 × `SVLEN` (*corregido el
04/12/2026 en la entrega 12*: aquí decía `POS + SVLEN / (CN − 1)`, con
`SVLEN` como lo añadido, que solo vale con `CN = 2`). Lo que falta es que la guía lo diga junto, en un sitio.

**Opciones.** (a) Una tabla en la guía (5.1) con la regla de cada forma.
(b) Además, escribir `ORIGIN` en toda duplicación en tándem, con su cuerpo:
un solo campo y un solo formato para todas; cambia la verdad de los
escenarios con duplicaciones en tándem.

**Recomendación:** (a), por «contra la sobreingeniería»: el dato ya está, y
(b) cambia bytes para ahorrar una regla de tres líneas. La regla de (a) se
comprueba con una prueba que la aplica a las cuatro formas y compara con la
referencia. Va en la entrega 12.

### 2.4. Media del inserto fuera de los límites, sin aviso (petición 4)

**Comprobado.** `insert_mean = 570` con `[250, 450]`: código de salida 0,
ningún aviso, media realizada 403,4 y máximo 450; con `insert_sd = 20`, media
447,3, desviación 3,0, mínimo 427. `parse_reads` (`src/config.rs`) solo exige
que la media sea finita. `scenario.json` repite lo pedido.

**Observación útil.** El muestreador ya construye, antes de sortear, la tabla
con el peso exacto de cada longitud: la probabilidad del normal redondeado
por el número de posiciones donde cabe el fragmento en cada haplotipo
(`src/reads.rs`, función `new` del muestreador, y `insert_probabilities`).
De esa tabla sale **la media esperada exacta**, que recoge a la vez el
recorte de esta petición y el acortamiento de la 5.

**Opciones.** (a) Avisar en `stderr` cuando la media esperada se aleje de
`insert_mean` más de un umbral, diciendo las dos cifras. (b) Error en vez de
aviso. (c) Además, publicar la media y la desviación realizadas en
`scenario.json` (cambia el documento de todo escenario con lecturas).

**Recomendación:** (a), con un umbral del 1 % de la media pedida (en el caso
del informe, 570 frente a unos 400: avisa; en el de la petición 5, 350 frente
a 347,35, un 0,8 %: no avisa, y lo explica la guía). El aviso se calcula una
vez por escenario, con la tabla que ya existe. (c) no hace falta: el inserto
de cada pareja ya está en su nombre. Va en la entrega 12.

### 2.5. Inserto más corto en secuencias cortas (petición 5)

**Comprobado.** 40 secuencias de 500 pb: media 347,48 (desviación 19,96);
una de 100 kb: 350,12. El código confirma la causa: cada longitud pesa por
`S − L + 1` posiciones (`src/reads.rs`, en la construcción de la tabla). La
guía (5.3) y `referencia.toml` no lo dicen.

**Propuesta:** una frase en la guía (sección 4, fila de `[reads]`, y 5.3): el
inserto es un normal redondeado a enteros y truncado, y cada longitud pesa
además por las posiciones donde cabe, así que en secuencias de pocos cientos
de bases sale más corto (unas `σ² / (S − μ)` bases). Con el aviso de 2.4, si
el efecto pasa del umbral, el programa lo dice. Entrega 12.

### 2.6. Clave mal nombrada en la guía (petición 6)

**Comprobado.** `scenario.json` tiene `parameters.reads.stutter` con
`algorithm`, `rates_by_motif_length`, `step_weights` y `steps`; no hay
`rates`. La guía (sección 4, «Tasas de tartamudeo», línea 203) dice
`parameters.reads.stutter.rates`.

**Propuesta:** corregir la línea. Entrega 12.

### 2.7. Decimales de `RUC` (petición 7)

**Comprobado.** `RUC=9.666666666666666` en el registro y `9.66667` leído con
`bcftools query`. Se escribe con `(length as f64 / period as f64).to_string()`
(`src/vcf.rs`, línea 759), la representación decimal más corta que vuelve al
mismo número.

**Opciones.** (a) Decir el formato en la guía (5.1) y que para comparar se
usen `RB` y `RUL`. (b) Fijar un número de decimales; cambia la verdad donde
haya `RUC` decimal (raro: solo con alelos suministrados que rompen la
unidad).

**Recomendación:** (a). Entrega 12.

### 2.8. Unidades de una tirada en cualquier rotación (petición 8)

**Comprobado.** En el tracto `(AC)×20 GC (AC)×20 AT (AC)×5`, las 72 lecturas
que cubren el tracto con un paso leen la molécula que resulta de contar en
cualquier rotación; ninguna la que resulta de contar en fase. `longest_run`
(`src/stutter.rs`) compara con `is_rotation_at`, y su prueba
`longest_run_finds_complete_units_of_any_phase` lo fija. El deslizamiento de
los alelos usa la misma función (`src/microsatellite.rs`, línea 382), así
que la regla es la misma en los dos.

**Propuesta:** decirlo en la guía (5.3 para el tartamudeo; 5.1 o sección 7
para el deslizamiento) y precisar F1-SSR-03 («tirada pura más larga») y
F1-LEC-05 («tirada ininterrumpida más larga») en la especificación, que no
dicen cómo se cuentan sus unidades. Es documentar lo que el código hace y la prueba fija; no
decide nada nuevo. Entrega 12.

### 2.9. Microsatélites retirados (petición 9)

**Comprobado.** Con la deleción `701 GTA>G` al 30 %: 1 detectado, 0 loci, 1
retirado, 0 parejas evaluadas y 0 filas de tartamudeo, aunque 8 de las 12
copias llevan el `(AC)×25` intacto. Sin la deleción: 1 locus, 656 evaluadas,
276 eventos. Es lo que dice F1-SSR-05 («lo que no cabe retira el tracto»),
pero la guía no menciona `counts.microsatellites.retired` (ni la palabra
«retirado» fuera de la sección 7, a propósito de releer una verdad) ni la
consecuencia para el tartamudeo.

**Propuesta:** la parte de la guía (qué es `retired` y que un tracto retirado
no desliza ni tartamudea en ningún individuo) va en la entrega 12. Qué
tractos se retiraron va en el fichero de PE-9, entrega 14.

### 2.10. La lista de microsatélites y el tracto de un registro fundido (petición 10)

**Comprobado.** Con la deleción `TCCG>T` al 100 % delante de un `A×12`, la
verdad es un solo registro, `501 TCCGAAAAAAAAAAAA` con tres `ALT`, `RN=1`,
y nada en `INFO` dice que el tracto empieza en la quinta base de `REF`; solo
`counts.vcf_fused_records = 1` avisa, sin decir cuál. La regla de la guía
para un registro que solo lleva el microsatélite daría 15 unidades; son 12.

**Opciones.** (a) Un fichero opcional con todos los tractos detectados:
secuencia, ancla, inicio y fin del tracto en la referencia, motivo, unidades
en la referencia y destino (locus, retirado; y cuántos sitios absorbió). Con
él, un registro cuyo tramo contiene un tracto que no empieza en `POS + 1` es
un fundido, y se sabe dónde está su tracto. (b) Además, un campo `INFO` en
los registros fundidos con el inicio y el final del tracto; cambia la verdad
de esos registros.

**Recomendación:** (a) sola, que resuelve también la petición 9 y da los
tractos que no varían (donde un llamador puede dar un falso positivo de
longitud). (b) no añade nada que (a) no dé. El nombre de la opción, el
nombre del fichero y sus columnas se fijan en la especificación antes de
implementar (paso E14.1). Entrega 14.

### 2.11. `alternate_alleles_per_copy` no se rehace desde la verdad (petición 11)

**Comprobado.** En el caso de 2.10, las ocho copias cuentan 2 loci y la
verdad tiene un registro por copia. La guía (5.4) ya define que se cuentan
loci, no registros, y pone el ejemplo del SNP en el ancla.

**Opciones.** (a) Decir en la guía que el recuento solo se rehace exactamente
desde la verdad en las copias sin registros fundidos ni alelos complejos, que
en las demás el número de registros con alelo alternativo es una cota
inferior, y que el fichero de la entrega 14 dice qué registros contienen un
tracto. (b) Un campo por `ALT` con los loci que lleva (fuera del alcance,
sección 1.2).

**Recomendación:** (a). Entrega 12, con la referencia al fichero añadida en
la 14.

### 2.12. ¿Es una promesa que la suma da lo pedido? (petición 12)

**Comprobado.** Con `snps = 1500`, las cinco semillas dan exactamente 1500,
también la que retira un tracto. Por qué (resumen, punto 3): lo generado solo
puede dar SNP absorbidos, y lo suministrado entra en `absorbed_sites` sin
distinguirse. Con un tracto retirado, sus SNP siguen en la matriz y cuentan
en `snps`.

**Opciones.** (a) Prometerlo en la guía (5.4) con su condición: sin variantes
suministradas, `counts.snps + counts.microsatellites.absorbed_sites` es
exactamente lo pedido con `snps`, salvo los sitios que descarta un espectro
con frecuencia 0 en todas las poblaciones (`counts.sites_dropped_all_zero`;
*excepción añadida el 04/12/2026 en la entrega 12*); con suministradas,
`absorbed_sites` incluye las suyas. (b) Además, separar `absorbed_sites` por clase en `scenario.json`.

**Recomendación:** (a), con una prueba de integración que lo fije (varias
semillas, una con un tracto retirado, y un caso con un SNP suministrado
absorbido que demuestre la condición). Entrega 12.

### 2.13. Las copias de un microsatélite comparten un abanico de linajes (petición 13)

*Añadida el 05/12/2026.* El estudio observa, con un diploide y hexámeros
plantados, un 8,4 % de loci sin cambio en ninguna copia: lo que da un abanico
de dos linajes sorteado por las dos copias (8,7 %), no un linaje por copia
(2,3 %).

**Comprobado en el código.** La cabecera de `src/microsatellite.rs` describe
el abanico (DTC-094 y DTC-095): tantos linajes como copias haplotípicas, y
cada copia toma su alelo del abanico; `scenario.json` publica
`counts.microsatellites.slippage_lineages_per_locus`. Pero la guía (sección
7), F1-SSR-03 («un linaje por copia») y el primer texto de
`SLIPPAGE_LIMITATIONS` (`src/microsatellite.rs`, línea 69, que
`src/config.rs` copia en `parameters.microsatellites.slippage_limitations`
de `scenario.json`: «no shared ancestry: every haplotype copy derives
independently…») dicen que cada copia deriva por su cuenta.

**Opciones.** (1) Corregir los tres textos al abanico. (2) Cambiar el código a
un linaje por copia: cambia todos los escenarios con microsatélites.

**Decidido por el responsable el 05/12/2026: (1)** (PE-14). El cambio de
cada copia por separado sigue la distribución pedida en las dos lecturas (la
promesa CU-P17 del estudio pasa); lo que faltaba es decir que las copias de un
locus no son independientes. Entrega 14 (paso E14.4).

## 3. Decisiones que debe tomar el responsable

### PE-1. Duplicados de PCR (2.1)

(a) Guía. (b) Recalibrar. **Recomendado: (a)**: no cambia bytes y el código
ya lo describe; (b) cambia las lecturas de todo escenario con PCR y no centra
la cifra con curva de composición.

### PE-2. Inserción fundida (2.2)

(a) Mantener y advertir. (b) Separar los dos registros, deshaciendo lo
ratificado el 9/11/2026 en el caso límite 18. **Recomendado: (b)**: cumple
mejor F1-VER-02, quita las dosis imposibles al atomizar, y la forma separada
ya existe junto a los microsatélites. Cuesta la entrega 13 entera (versión
0.6.0, huellas, banco).

### PE-3. Tramo duplicado (2.3)

(a) Tabla en la guía. (b) `ORIGIN` también en las duplicaciones en tándem.
**Recomendado: (a)**: el dato ya está y (b) cambia bytes sin dar información
nueva.

### PE-4. Aviso del inserto (2.4)

(a) Aviso con umbral. (b) Error. (c) Publicar lo realizado. **Recomendado:
(a) con umbral del 1 %**. Un error impediría usar a propósito un inserto
recortado, que es una configuración válida.

### PE-7. Formato de `RUC` (2.7)

(a) Guía. (b) Decimales fijos. **Recomendado: (a).**

### PE-9. Fichero de microsatélites (2.9 y 2.10)

(a) Fichero opcional con todos los tractos detectados y su destino. (b)
Además, un campo `INFO` en los fundidos. (c) Nada; solo la guía.
**Recomendado: (a)**: responde a las peticiones 9 y 10, sale solo si se pide
y no cambia ningún byte de lo demás.

### PE-11. Recuento por copia (2.11)

(a) Guía. (b) Campo por `ALT`. **Recomendado: (a).**

### PE-12. Suma de SNP (2.12)

(a) Promesa con su condición y una prueba. (b) Separar `absorbed_sites`.
**Recomendado: (a).**

### PE-14. Linajes de microsatélites (2.13)

(1) Corregir la guía, F1-SSR-03 y `slippage_limitations`. (2) Cambiar el
modelo. **Decidido el 05/12/2026: (1).**

### PE-13. Orden de las entregas

**Recomendado:** 12, después 13 y 14. La 12 no depende de ninguna decisión
salvo las de guía y se puede empezar ya; la 13 y la 14 son independientes
entre sí, y conviene hacerlas en secuencia y no a la vez, porque las dos
tocan `scenario.json`, la guía y la especificación (dos implementadores sobre
el mismo árbol se pisan, `CLAUDE.md` sección 2). La 13 primero, porque es la
que más estorba hoy a la evaluación.

## 4. Entregas

### 4.1. Criterios

- Lo que no cambia ningún fichero de salida va junto y primero (entrega 12).
- Lo que cambia la verdad por omisión va solo (entrega 13): es lo que más
  riesgo tiene de error silencioso y exige banco y huellas.
- Lo que solo sale con una opción nueva va aparte (entrega 14): sin la
  opción, los bytes no cambian.
- Cada cambio de especificación va antes que el código que lo implementa.

### 4.2. Resumen

| Entrega | Qué trae | Depende de | Cambia bytes | Versión |
|---|---|---|---|---|
| **12. Guía y aviso del inserto** | Peticiones 1, 3, 5, 6, 7, 8, 9 (guía), 11, 12 y el aviso de la 4 | PE-1, PE-3, PE-4, PE-7, PE-11, PE-12 | No (solo un aviso nuevo en `stderr`) | 0.5.3 |
| **13. Inserción separada en la verdad** | Petición 2 | Entrega 12; PE-2 = (b) | Sí: la verdad donde se daba la fusión | 0.6.0 |
| **14. Fichero de microsatélites** | Peticiones 9 y 10 (dato) y 13 (textos) | Entrega 12; PE-9 = (a); PE-14 = (1) | Con la opción nueva; sin ella, solo el texto de `slippage_limitations` en `scenario.json` | 0.7.0 |

La subida de versión sigue E8-9 (cualquier cambio de la salida la sube; la
12 la sube porque cambia lo que el programa escribe en `stderr`). Las pruebas
de identidad ya no dependen del campo `version` desde la entrega 9 (PP-6).

### 4.3. Pasos de la entrega 12

- ✅ E12.1. La guía dice lo que el informe pide aclarar, sin cambiar
  comportamiento: PCR (2.1), tabla del tramo duplicado (2.3), inserto en
  secuencias cortas (2.5), la clave `rates_by_motif_length` (2.6), formato de
  `RUC` (2.7), unidades en cualquier rotación, para el tartamudeo y el
  deslizamiento (2.8), qué es `retired` y su consecuencia (2.9), qué se puede
  rehacer de `alternate_alleles_per_copy` (2.11) y la suma de SNP con su
  condición (2.12). `early_cycles` entra en la fila de `[reads.pcr]`.
  - Depende de: PE-1, PE-3, PE-7, PE-11 y PE-12.
  - Procede de: informe, peticiones 1, 3, 5 a 9, 11 y 12; este documento,
    sección 2.
  - Cambia: `uso/GUIA.md` (secciones 4, 5.1, 5.3, 5.4 y 7) y
    `uso/referencia.toml` (comentarios de `insert_*` y `early_cycles`).
  - Se comprueba con: cada caso del informe, ejecutado con el binario de la
    entrega, da lo que la guía dice ahora; relectura por el revisor contra el
    código citado.
- ✅ E12.2. La especificación dice cómo se cuentan las unidades de una tirada.
  - Depende de: ninguno.
  - Procede de: petición 8; F1-SSR-03 y F1-LEC-05.
  - Cambia: `design/especificaciones-funcion-1-0.1.md` (precisión de los dos
    requisitos, con fecha y «documenta lo que el código hace»).
  - Se comprueba con: la prueba `longest_run_finds_complete_units_of_any_phase`
    ya existente sigue pasando; una prueba nueva del deslizamiento en un
    tracto con dos interrupciones (la tirada central gana solo si se cuenta en
    cualquier rotación) que muere si `longest_run` cuenta en fase.
- ✅ E12.3. Una prueba de integración fija la promesa de la suma de SNP y su
  condición.
  - Depende de: E12.1 (la promesa escrita).
  - Procede de: petición 12; PE-12.
  - Cambia: `tests/` (prueba nueva; el nombre lo elige el implementador).
  - Se comprueba con: varias semillas de un escenario con tractos plantados,
    con al menos una que retire un tracto (exigido dentro de la prueba, no
    supuesto), dan `snps + absorbed_sites` igual a lo pedido; un SNP
    suministrado que cae en un tracto sube `absorbed_sites` sin cambiar
    `snps` generados. Mutación: contar en `absorbed_sites` un sitio de más (o
    no restar de `snps` lo absorbido) la hace fallar.
- ✅ E12.4. `gps run` avisa en `stderr` cuando la media esperada del inserto se
  aleja de `insert_mean` más del umbral de PE-4, con las dos cifras.
  - Depende de: PE-4.
  - Procede de: peticiones 4 y 5; especificación F1-LEC-01 (añadir el aviso a
    la lista de avisos, como los de tamaño de la sección 6 de la guía).
  - Cambia: `src/reads.rs` (media esperada desde la tabla del muestreador),
    el sitio donde se emiten los demás avisos, la especificación y la guía
    (sección 6).
  - Se comprueba con: el caso de la petición 4 avisa; el de la petición 5 no;
    un caso con media dentro y lejos de los bordes no avisa; la media esperada
    calculada coincide, dentro de su error, con la realizada en los tres
    casos (verdad independiente: los insertos contados en los nombres). La
    prueba muere si el aviso compara la media pedida con los límites en vez
    de con la media esperada (el caso de secuencias cortas lo distingue si se
    baja el umbral en la propia prueba). Bytes de los ficheros de salida
    idénticos a los de 0.5.2 salvo `version`.
- ✅ E12.5. Versión 0.5.3, puertas enteras.
  - Depende de: E12.1 a E12.4.
  - Procede de: E8-9.
  - Cambia: `Cargo.toml`, `Cargo.lock`.
  - Se comprueba con: las cinco puertas de `CLAUDE.md` sección 7, la puerta
    externa del VCF y la de reproducibilidad. Sin fila del banco: no cambia
    el camino caliente salvo un cálculo por escenario.

> Revisión de la entrega 12: revisión adversarial (guía frente a código y
> frente a los casos del informe; discriminación de E12.2 a E12.4). No
> continuar hasta confirmar el resultado.

### 4.4. Pasos de la entrega 13

- ✅ E13.1. La especificación y los casos límite dicen que una inserción y el
  cambio que empieza tras su ancla, en la misma copia, van en registros
  separados.
  - Depende de: PE-2 = (b).
  - Procede de: petición 2; F1-VER-02; caso límite 18; DT-066.
  - Cambia: F1-VER-02 (precisión con fecha y el motivo: `bcftools norm -a`),
    el caso límite 18 (nueva conducta y su ejemplo), la salvedad del juez del
    chain en la sección 9 de la especificación («que no lleven una inserción
    fundida con el sitio de detrás… no lo garantiza nada»), que deja de hacer
    falta, y la guía (5.1 y la frase de la sección 7 sobre el chain).
  - Se comprueba con: relectura; no hay código.
- ✅ E13.2. El escritor de la verdad deja de fundir esos grupos.
  - Hecho (05/12/2026) con la excepción que decidió el responsable: siguen
    fundidos cuando el registro del cambio de la derecha acaba fundido con
    un registro de microsatélite (caso límite 117), y, tras la revisión
    adversarial, con la regla de los registros que se anulan (también
    decidida el 05/12/2026 y ampliada el mismo día, opción A′): se funden
    dos registros contiguos cuando una copia queda en ellos como la
    referencia, sea el primero una inserción o no, salvo si el fundido pisaría la huella de un estructural de
    una copia que lleva alelo en él. Lo que la regla no cubre queda como
    deuda en `TO_DO.md`.
  - Depende de: E13.1.
  - Procede de: E13.1.
  - Cambia: `src/vcf.rs` (regla de `joins` y su documentación) y el oráculo
    semántico que la reproduce en las pruebas, a la vez (DT-066 lo pedía
    así).
  - Se comprueba con: el caso del informe da `100 G>GCC` y `101 T>TA`; el
    del caso límite 18 da `3399 G>GCCA` y `3400 TACGGA>T`; las dos pruebas
    que hoy fijan la fusión (`supplied_variants_pass_the_external_gate` y
    `vcf::...an_insertion_at_the_end_of_a_wider_allele_joins_the_next_record`)
    se reescriben para la conducta nueva y mueren si se repone la regla; una
    prueba nueva atomiza la verdad con `bcftools norm -a -m-` y exige que
    ninguna copia sume en una posición más alelos alternativos que su
    ploidía (muere con la regla vieja); la búsqueda adversarial del escritor
    y su pasada larga (un millón de casos) sin ningún «defecto interno».
  - **Detención:** si al separar aparece un registro que pisa al anterior,
    o `bcftools consensus` deja de rehacer alguna copia, parar e informar en
    vez de improvisar otra regla.
- ✅ E13.3. Huellas, versión 0.6.0 y medida del cambio.
  - Depende de: E13.2.
  - Procede de: E8-9; PP-6.
  - Cambia: huellas de la verdad en las pruebas de identidad que contengan
    el caso, `Cargo.toml`, `Cargo.lock`.
  - Se comprueba con: para cada huella que cambie, la diferencia entre la
    verdad vieja y la nueva son solo registros fundidos que pasan a dos
    (comprobado con un guion de un solo uso, no a ojo); cuántos registros
    cambian en R0, R1 y R2; los haplotipos, idénticos byte a byte; filas del
    banco de R0, R1 y R2 (toca el escritor), comparadas con las últimas.

> Revisión de la entrega 13: revisión adversarial del escritor (la parte del
> programa con más defectos graves en su historia). No continuar hasta
> confirmar el resultado.

### 4.5. Pasos de la entrega 14

- ✅ E14.1. La especificación define el fichero de microsatélites: la opción
  que lo pide, su nombre, sus columnas y el destino de cada tracto.
  - Depende de: PE-9 = (a).
  - Procede de: peticiones 9 y 10; F1-SSR-01 a F1-SSR-06; sección 8.
  - Cambia: la especificación (requisito nuevo en la sección 8) y los casos
    límite (tracto retirado, fundido con una deleción que acaba en el ancla,
    dos tractos pegados, secuencia sin tractos).
  - Se comprueba con: relectura del responsable. **Pausa**: no se implementa
    hasta que el responsable apruebe el formato.
- ✅ E14.2. `gps run` escribe el fichero cuando se pide.
  - Depende de: E14.1.
  - Procede de: E14.1.
  - Cambia: `src/microsatellite.rs` (el informe de detección ya sabe qué
    tractos quedan como locus, cuáles absorben y cuáles se retiran),
    `src/config.rs` (la opción), `src/run.rs` (la escritura) y la guía (5.x
    nueva, y la referencia desde 2.9, 2.10 y 2.11).
  - Se comprueba con: los casos de las peticiones 9 y 10 dan el tracto, su
    tramo y su destino; el número de filas por destino coincide con
    `counts.microsatellites` (`detected`, `loci`, `retired`); un juez escrito
    aparte busca los tractos en la referencia con la regla de detección de la
    especificación y los compara con el fichero; sin la opción, todos los
    ficheros de salida son idénticos a los de la entrega 13 salvo la versión
    y el texto de E14.4 en `scenario.json`; bytes idénticos con 1 y 8 hilos.
- ✅ E14.4. La guía (sección 7), F1-SSR-03 y el primer texto de
  `SLIPPAGE_LIMITATIONS` dicen que las copias de un locus sortean su alelo de
  un abanico de tantos linajes como copias, y por eso pueden compartirlo.
  - Depende de: PE-14 = (1). Independiente de E14.1 y E14.2.
  - Procede de: petición 13; cabecera de `src/microsatellite.rs` (DTC-094,
    DTC-095).
  - Cambia: la guía, la especificación, `src/microsatellite.rs` (solo el
    texto de la constante) y las huellas de `scenario.json` en las pruebas
    que lo fijen.
  - Se comprueba con: relectura contra el código del abanico (cómo se
    sortea cada copia, con o sin reemplazo); ningún otro byte de salida
    cambia salvo ese texto y la versión.
  - **Detención:** si el código no hace lo que dice su cabecera, parar e
    informar: entonces lo que falla es el código, no el texto.
- ✅ E14.5. `counts.microsatellites.slippage_lineages_per_locus` cuenta solo
  los microsatélites que deslizan. *Decidido por el responsable el
  05/12/2026*, al ver en E14.4 que un tracto fijado por genotipos
  suministrados por copia, que no tiene abanico, contaba en el divisor y la
  cifra salía de menos (2 en vez de 4 con dos diploides y un tracto fijado
  de dos).
  - Depende de: ninguno.
  - Procede de: hallazgo de E14.4; F1-SSR-03.
  - Cambia: `src/microsatellite.rs` (cuenta los abanicos), `src/run.rs`
    (divide entre ellos), la especificación (F1-SSR-03 define la clave) y
    los casos límite (146).
  - Se comprueba con: una prueba de regresión con 0, 1 y 2 tractos fijados
    de dos (4, 4 y 0) que muere con el divisor viejo; ningún otro byte
    cambia en escenarios sin tractos fijados.
- ✅ E14.3. Versión 0.7.0, puertas enteras y filas del banco de R0 y R1 sin la
  opción (no deben cambiar).
  - Depende de: E14.2.
  - Procede de: E8-9.
  - Cambia: `Cargo.toml`, `Cargo.lock`.
  - Se comprueba con: las puertas de `CLAUDE.md` sección 7.
  - Hecho (05/12/2026): las cinco puertas en verde. Las filas del banco
    no se escribieron: la máquina estaba cargada (carga media de 10 a 13);
    las midió el agente raíz con la máquina libre el mismo día: R0 5,3 s y
    R1 80,2 s con 1 hilo, memoria 6 y 11 MiB (0.6.0: 5,4 s y 81,6 s).
    Alternando 0.6.0 y 0.7.0 en orden cruzado, CPU de R0 5,16–5,35 frente a
    4,99–5,12 s y de R1 77,7–78,9 frente a 77,6–78,1 s: sin regresión.

> Revisión de la entrega 14. No continuar hasta confirmar el resultado.

## 5. Riesgos

- **Error silencioso en la entrega 13.** Separar registros en el escritor
  puede dejar un registro que otro pisa o una copia mal rehecha. Lo protegen
  la puerta externa (`bcftools consensus` frente al FASTA de haplotipos), la
  búsqueda adversarial larga y la condición de detención de E13.2.
- **Una guía que promete más de lo que el código cumple** (entrega 12). Cada
  frase nueva que sea una promesa comprobable lleva su prueba (E12.2, E12.3,
  E12.4); las que solo describen, la comprobación del revisor contra el
  código citado.
- **El umbral del aviso** (E12.4) es una elección; si avisa en escenarios
  corrientes (por ejemplo, en R0), se baja su sensibilidad antes de cerrar,
  no se apaga.

## 6. Contra la sobreingeniería

Se descartan, con su motivo: recalibrar la PCR (2.1), `ORIGIN` en toda
duplicación (2.3), publicar el inserto realizado (2.4), decimales fijos en
`RUC` (2.7), un campo `INFO` en los fundidos (2.10), un campo por `ALT` con
sus loci (2.11) y separar `absorbed_sites` por clase (2.12). En todos, el
dato ya está en la salida o lo dará el fichero de la entrega 14.

## 7. Matriz final

| Entrega | Resultado | Evidencia | Riesgo protegido |
|---|---|---|---|
| 12 | Guía que responde a nueve peticiones; aviso del inserto; promesa de la suma de SNP | Casos del informe frente a la guía; pruebas de E12.2 a E12.4, que mueren con sus mutaciones | Que quien comprueba `gps` desde fuera tome por defecto un comportamiento correcto |
| 13 | Inserción y cambio siguiente en registros separados | Caso del informe y del caso límite 18; atomización sin dosis imposibles; búsqueda larga del escritor; banco | Verdad atomizada con alelos que nadie lleva |
| 14 | Fichero opcional con los tractos detectados y su destino; textos del abanico de linajes (petición 13) | Recuentos que cuadran con `scenario.json`; juez de detección aparte; bytes iguales sin la opción | Tasas de tartamudeo sesgadas por tractos retirados; fundidos sin tracto localizable |
