# Planteamiento de los pendientes de la función 1

- **Fecha:** 14 de noviembre de 2026.
- **Estado:** **decidido por el responsable el 14/11/2026**, punto por
  punto (sección 3, «Decidido» en cada decisión). PP-15 y la sección 2.14
  se añadieron en esa misma conversación; el BAM se descartó.
- **Qué cubre:** los doce puntos de `TO_DO.md` en el commit `282e44f`
  (rama `funcion-1`, función 1 cerrada y etiquetada `v0.3.0` en `0ccef62`):
  uno de «Deuda publicada», cuatro de «Deuda menor anotada en la revisión
  de cierre» y siete de «Después de la función 1» (el último de esa lista
  es el tartamudeo lectura a lectura).
- **Autoridad:** manda `design/especificaciones-funcion-1-0.1.md` (la
  especificación). Plan y decisiones: `design/propuesta-replanteamiento-funcion-1-0.1.md`
  (la propuesta), sección 8 y tabla «Decisiones del responsable». Casos
  límite: `design/casos-limite-funcion-1-0.1.md`. Uso:
  `uso/GUIA.md`. Cifras: `benchmarks/funcion-1/`. Contexto de la deuda
  menor: los informes de la revisión de cierre (áreas A2, B y C) del
  13/11/2026, fuera del repositorio.
- **Cómo se ha hecho.** Lectura de `TO_DO.md`, de la especificación
  (secciones 3, 4, 6, 8, 9, 10, 11, 13 y 14), de la propuesta (D6, D9, D11 y
  la sección 10), de los casos límite, de la guía, de los planteamientos de
  las entregas 7 y 8, de los tres informes de cierre y del código de `src/`
  y `tests/`. Sobre una copia extraída con `git archive 282e44f`, con su
  propio directorio de compilación (`scratchpad/plan-pendientes/`), se ha
  ejecutado:
  - la compilación optimizada y unas veinte ejecuciones de `gps run` con
    entradas escritas a mano (reproducciones de la sección 2.5 y 2.1);
  - un **prototipo desechable** de dos formas de contar los alelos por copia
    (en otra copia, `scratchpad/plan-pendientes/proto/`, activado por una
    variable de entorno), ejecutado sobre R0, R1, R2, R1 completo y R2 con
    privadas sin lecturas, para medir a cuántos escenarios afecta cada
    arreglo (sección 2.1);
  - una medida de memoria con contaminación y cobertura alta (sección 2.3);
  - la comprobación de que cambiar solo `[reads]` deja la verdad idéntica
    (sección 2.10).

  **No** se han ejecutado `cargo test`, las puertas ni el banco: nada de
  esto cambia código del repositorio.

## 0. Resumen

**Hallazgo principal: el supuesto del escritor de la verdad es falso.**
`TO_DO.md` lo anota como «sin demostración formal» y dice que una búsqueda
al azar de 200 000 matrices no encontró contraejemplo. Hay contraejemplos de
tres registros, con genotipos suministrados sin normalizar (la forma 2, que
la especificación admite así): `gps run` se detiene con «defecto interno» y
no escribe nada. Es un defecto **medio** con la regla de corte del proyecto
(una entrada válida que el programa rechaza), no falso: la verdad nunca sale
mal. Se reproduce en la sección 2.5 y su arreglo encabeza la primera entrega.

Otros resultados que cambian lo que dice `TO_DO.md`:

- **Los recuentos con cambios que se anulan se pueden corregir sin cambiar
  ningún byte de los escenarios de referencia** (sección 2.1). Contar sobre
  los registros escritos, como propone `TO_DO.md`, sí cambia el recuento en
  todos los escenarios realistas (medido: 21 de 50 individuos en R0, 90 de
  100 en R1, 260 de 1000 en R2). Hay una corrección más estrecha que solo
  toca a las copias cuya combinación da la referencia, y en esos cinco
  escenarios no cambia nada.
- **La cobertura sí reserva memoria en proporción a su valor** cuando hay
  salto de índice o contaminación: 24 bytes por pareja que sale, guardados
  hasta el paso final. Medido: de 12 a 73 MB al activar la contaminación
  total con 20 individuos a 300× (sección 2.3).
- **Cualquier subida de versión cambia las huellas congeladas de
  `scenario.json`**, porque el documento lleva la versión. La política de la
  entrega 8 (E8-9) pide subirla en cuanto cambie la salida, así que el coste
  «rehacer las huellas» lo pagará la primera entrega que cambie algo, sea la
  que sea (decisión PP-6).
- **El BAM colocado y las translocaciones son de tamaño de función**: cada
  uno merece su propia especificación antes de planificarlo (secciones 2.7 y
  2.11). Lo demás cabe en tres entregas ordinarias.

Las decisiones, en una línea cada una:

| # | Decisión | Recomendación |
|---|---|---|
| PP-1 | Recuentos con cambios que se anulan | Corrección estrecha: restar en el escritor las copias que quedan como la referencia; ningún escenario de referencia cambia |
| PP-2 | El supuesto falso del escritor | Suelo prudente mientras quede por delante un locus de la forma 2 en la secuencia; no cambia ningún byte de lo que hoy funciona |
| PP-3 | Nombres de lectura de más de 254 caracteres | Comprobación exacta antes de escribir las lecturas de cada individuo, con las longitudes de sus haplotipos |
| PP-4 | `coverage`, `--threads` y `--jobs` sin tope | Tope de 1024 en `--threads` y `--jobs`; aviso por volumen de lecturas estimado, como los avisos de tamaño; precisar la guía |
| PP-5 | Holgura de la puerta de rendimiento | No tocarla; añadir al ciclo de cada entrega la comparación de sus filas del banco con las anteriores |
| PP-6 | Versión y huellas | 0.3.1 con la primera entrega; las pruebas de identidad dejan de depender del campo de versión |
| PP-7 | Contaminación con donante indicado | Sí, pequeña: lista receptor → donante con fracción fija, exclusiva por receptor, donante de cualquier población |
| PP-8 | Lista explícita de tramos de homocigosis | Sí, pequeña: `[roh] list`, sumada a los sorteados |
| PP-9 | Orientación de una duplicación simbólica | Una marca en `INFO` solo en las simbólicas invertidas; nombre y alcance, del responsable |
| PP-10 | Releer una verdad con estructurales | No ahora: repetir la configuración y la semilla cambiando solo `[reads]` da la misma verdad (comprobado) |
| PP-11 | Tartamudeo lectura a lectura | Un TSV por individuo, opcional; no un campo en el nombre |
| PP-12 | BAM colocado sin mapeador | **Descartado** (responsable, 14/11/2026); lo sustituye PP-15 |
| PP-13 | Translocaciones | Siguen fuera hasta que haya un uso; si se quieren, especificación propia y después del BAM |
| PP-15 | Origen de cada lectura en la referencia (añadida el 14/11/2026) | Fichero chain haplotipo → referencia por individuo, y receta de minimap2 en la guía (**decidido**) |
| PP-14 | Agrupación y orden | Entregas 9 (deuda y verdad), 10 (donante y tramos), 11 (tartamudeo por lectura); BAM y translocaciones aparte |

---

## 1. Alcance

### 1.1. Qué entra

Los doce puntos de `TO_DO.md`, que aquí se tratan en este orden (el de las
secciones 2.1 a 2.13):

| § | Punto de `TO_DO.md` | Sección de `TO_DO.md` | Naturaleza |
|---|---|---|---|
| 2.1 | Recuentos de `scenario.json` con cambios que se anulan | Deuda publicada | Defecto de recuento publicado como limitación |
| 2.2 | Nombres de lectura de más de 254 caracteres (hallazgo B-6) | Deuda menor | Falta de comprobación |
| 2.3 | `coverage` y `--threads` sin tope | Deuda menor | Falta de freno |
| 2.4 | Holgura de la puerta de rendimiento (observación C-15) | Deuda menor | Observación |
| 2.5 | Supuesto del escritor de la verdad | Deuda menor | **Defecto medio** (refutado aquí) |
| 2.6 | Contaminación con donante indicado | Después | Capacidad nueva, pequeña |
| 2.7 | BAM colocado sin mapeador | Después | **Función nueva** |
| 2.8 | Releer una verdad con estructurales | Después | Capacidad nueva |
| 2.9 | Lista explícita de tramos de homocigosis | Después | Capacidad nueva, pequeña |
| 2.10 | Orientación de una duplicación simbólica | Después | Cambio de formato de la verdad |
| 2.11 | Translocaciones | Después | **Función nueva** |
| 2.12 | Tartamudeo lectura a lectura | Después | Salida nueva, pequeña |

(2.13 es la política de versión, que no es un punto de `TO_DO.md` pero
condiciona a todos.)

### 1.2. Qué no entra

El resto de la sección 14 de la especificación (genomas grandes, LD,
evolución, cruces, lecturas largas, varios eventos técnicos, estimación
previa de recursos, Marimo): no está en `TO_DO.md` ni se pide.

### 1.3. Modelo de trabajo

Como en las entregas anteriores (`CLAUDE.md`, secciones 1 y 4): toda
implementación, también la de los arreglos pequeños y sus pruebas, con Opus
en esfuerzo alto; una revisión adversarial por entrega, sobre una copia
extraída con `git archive` y su propio directorio de compilación; los
hallazgos medios o graves vuelven al mismo implementador; la raíz verifica
mutando y restaurando; commit y push solo con autorización. Las
especificaciones del BAM y de las translocaciones, Sonnet en esfuerzo medio
para la redacción y Opus para las decisiones difíciles, si el responsable
no dice otra cosa.

---

## 2. Estado real y opciones, punto por punto

Cada punto lleva: qué es; dónde está en el código; opciones con su coste;
qué cambia en la salida; requisitos y casos límite; pruebas y cómo se
comprueba que discriminan; riesgo. Las cifras sin marca están medidas o
leídas en el código; las marcadas [estimación] o [supuesto], no.

### 2.1. Recuentos de `scenario.json` con cambios que se anulan

**Qué es.** Con genotipos por copia sin normalizar (la forma 2), una copia
puede llevar dos registros en loci distintos que juntos dan la referencia:
`11 A>ATG` y `13 GTG>G` sobre `…ATGTG…`. La verdad sale bien (el escritor
los funde y la copia queda como la referencia), pero `scenario.json` dice
que esa copia lleva **dos** alelos alternativos (`alternate_alleles_per_copy`)
y no la cuenta entre las copias con efecto nulo (`counts.supplied.net_null_copies`).

**Estado en el código.**

- `alternate_alleles_per_copy` se cuenta **por locus** antes de escribir:
  `src/run.rs:958-963` suma 1 a la copia por cada locus de la matriz o
  microsatélite en que lleva un alelo distinto de 0 (después de las
  anulaciones de los estructurales), y `src/run.rs:1666` lo publica.
- `net_null_copies` se cuenta dentro de cada locus fijado:
  `src/supplied.rs:793-795`. La limitación está escrita en la cabecera del
  módulo (`src/supplied.rs:45-58`) y en la guía (`uso/GUIA.md:483-486`).
- Reproducido (copia de `282e44f`): con la referencia
  `ACGTACGTCCATGTGCATGCAACGTTAGC` y esos dos registros en la copia 1 de
  `S1`, la verdad no tiene **ningún** registro y `scenario.json` dice
  `alternate_alleles_per_copy = [2, 0]` y `net_null_copies = 0`.
- Cuando el registro fundido queda igual a la referencia en todas sus
  copias, el escritor lo descarta sin escribirlo (`src/vcf.rs:451-453`,
  rama `let Some(rebuilt) = … else`): ese es uno de los dos sitios donde
  hay que contar.

**Opciones.**

- **(a) Dejarlo como limitación publicada** (lo que decidió el responsable
  para la función 1, E8-8). Coste cero.
- **(b) Corrección estrecha:** el escritor anota, en cada registro que
  escribe o descarta, las copias que llevaban alguna parte de él y han
  quedado como la referencia; se les resta el número de loci que llevaban y
  se suman a `net_null_copies`. El significado de `alternate_alleles_per_copy`
  no cambia: sigue contando **loci** (de la matriz y microsatélites) con
  alelo alternativo, no registros del VCF. Unas 40 líneas en `src/vcf.rs` y
  `src/run.rs`, y dos pruebas.
- **(c) Contar sobre los registros escritos**, como propone `TO_DO.md`:
  `alternate_alleles_per_copy` pasa a ser «registros pequeños en que la
  copia lleva un `ALT`». Un microsatélite con un SNP en su ancla en la misma
  copia contaría 1 y no 2. Unas 30 líneas, más rehacer huellas y la guía.

**Qué cambia en la salida, medido con el prototipo** (los dos arreglos, sin
lecturas, con 8 hilos, comparando `scenario.json` con el del programa sin
tocar):

| Escenario | Registros fundidos | (c) por registros: individuos con otro recuento | (b) estrecha |
|---|---:|---:|---|
| R0 | 2 | 21 de 50 | idéntico |
| R1 | 15 | 90 de 100 | idéntico |
| R2 | 39 | 260 de 1000 | idéntico |
| R1 completo | 22 | 84 de 100 | idéntico |
| R2 con privadas | 1945 | 277 de 1000 | idéntico |

El prototipo de (b) contaba solo los registros escritos, no la rama del
registro descartado; en esos escenarios no hay copias nulas entre loci (lo
generado, las privadas y los cambios de la forma 3 vienen normalizados y no
pueden anularse entre loci distintos), así que la rama que falta tampoco
actuaría. Con (b), el ejemplo de `TO_DO.md` da `[0, 0]` y `net_null_copies =
1`; con (c), `[0, 0]`.

Huellas congeladas: con (b), ninguna; con (c), las de `scenario.json` de las
tres pruebas de identidad que lo congelan (`tests/private.rs`, dos huellas,
la salida de la entrega 6b; `tests/chimeras.rs`, la de la 7;
`tests/hopping_contamination.rs`, la de la 7b). `tests/structural.rs`
congela la salida de la entrega 6 **sin** `scenario.json`.

**Recomendación: (b).** Corrige exactamente lo publicado como limitación,
no cambia nada más y deja que la guía quite una limitación. (c) cambia el
significado de una clave en todos los escenarios para arreglar un caso que
solo existe con la forma 2 sin normalizar. La guía debe decir, con (b), qué
cuenta la clave (loci, no registros).

**Requisitos y casos límite.** Enmienda de F1-VER-07 (qué cuenta
`alternate_alleles_per_copy`) y de la cabecera de `src/supplied.rs`; caso
límite nuevo **102**: «dos registros de la forma 2 de una copia en loci
distintos que juntos dan la referencia: la copia no lleva alelo y cuenta
como nula». Se quita la limitación de `uso/GUIA.md` (sección 7).

**Pruebas.** Una de punta a punta en `tests/supplied.rs` con el ejemplo de
`TO_DO.md` (recuentos exactos) y otra con la variante en que el registro
fundido sí se escribe porque otra copia lleva algo en él (para ejercitar las
dos ramas). **Discriminación:** quitar la resta en cada una de las dos ramas
por separado; cada mutación debe hacer fallar al menos una prueba (SHA del
fichero antes y después, copia de seguridad fuera de git).

**Riesgo.** Bajo. El único riesgo silencioso es contar dos veces una copia
nula cuando el registro se funde hacia atrás varias veces: hay que contar en
el registro final (al escribir o al descartar), nunca en los intermedios del
bucle de fusión (`src/vcf.rs:430-455`).

### 2.2. Nombres de lectura de más de 254 caracteres

**Qué es.** El nombre de cada lectura lleva el identificador del individuo y
el de la secuencia (dos veces en una quimera). SAM y BAM no admiten nombres
de más de 254 caracteres; con identificadores muy largos, `samtools` rechaza
el fichero alineado (reproducido por la revisión de cierre con 98 y 117
caracteres: nombres de 372).

**Estado en el código.**

- Los identificadores no tienen longitud máxima: `src/reference.rs:33-47`
  solo exige caracteres y que no empiece por punto.
- El nombre se compone en `src/reads.rs:755-781`:
  `individuo:copia:secuencia:inicio_R1:hebra:inicio_R2:hebra:pareja[:familia][:quimera]`,
  con la quimera como `copia,secuencia,inicio,unión`.
- La guía lo avisa (`uso/GUIA.md:313-316`); `gps` no comprueba nada.

**Cota del nombre.** Con `L_i` y `L_s` las longitudes de los identificadores
de individuo y de secuencia, `D` las cifras de la posición más alta posible
(la longitud del haplotipo más largo), `P` las del número de parejas del
individuo, `C` las de la ploidía y `U` las del inserto máximo:

- sin PCR ni quimeras: `L_i + L_s + C + 2D + P + 9`;
- con PCR: `+ P + 1`;
- con quimeras: `+ 2` en las parejas sin quimera y `+ C + L_s + D + U + 4`
  en las quiméricas.

**Contradicción con `TO_DO.md`.** Dice que acotarlo exactamente «exige
conocer antes de simular las cifras de posición y de número de pareja».
Antes de simular, sí; pero antes de **escribir las lecturas** de cada
individuo, el muestreador ya tiene sus haplotipos (`self.templates`) y su
número de parejas, que se calcula desde la referencia: la cota exacta se
puede calcular antes de la primera lectura, en el hilo de cada individuo.

**Opciones.**

- **(a) Nada más:** la guía ya lo avisa.
- **(b) La parte segura de `TO_DO.md`:** al validar la configuración,
  rechazar si el nombre más corto posible (identificadores más una cifra por
  número) ya pasa de 254. Solo caza identificadores absurdos y deja pasar
  los que fallarán por pocas cifras. Unas 20 líneas.
- **(c) Comprobación exacta por individuo** antes de escribir su primera
  lectura, con la fórmula de arriba sobre sus haplotipos y su número de
  parejas: error de ejecución con el individuo, la longitud y el límite, y
  sin salida (el temporal se borra como en cualquier fallo). No rechaza nada
  que fuera a funcionar, salvo por una cifra en el caso raro de que la
  posición más alta escrita tenga menos cifras que la longitud del
  haplotipo. Se pierde, como mucho, el tiempo de la verdad y los haplotipos.
  Unas 40 líneas.
- **(d) Tope de 60 caracteres** a los identificadores de individuo y de
  secuencia (también los del FASTA suministrado): con `D` y `P` de 10 cifras
  como mucho, el nombre nunca pasa de 254 (`3·60 + 3·10 + 2·10 + 22 = 252`
  con quimeras). Es la regla más fácil de explicar, pero rechaza entradas
  que hoy funcionan y obliga a renombrar un FASTA con identificadores
  largos: es un cambio de formato público.

**Recomendación: (c).** Es la única que no rechaza nada que funcione ni deja
pasar nada que falle, y cuesta poco. (d) es aceptable si el responsable
prefiere una regla escrita; (b) solo vale como red mínima.

**Qué cambia en la salida.** Nada en lo que hoy funciona; un escenario que
hoy escribiría nombres demasiado largos pasa a fallar con un mensaje.

**Requisitos y casos límite.** Enmienda de F1-LEC-03 («el nombre no pasa de
254 caracteres; si pasaría, error antes de escribir lecturas»). Caso límite
**103**: «identificadores largos: un nombre de 254 caracteres se escribe y
uno de 255 da error sin salida, con y sin quimeras».

**Pruebas.** En `tests/cli.rs`, dos configuraciones con identificadores
calculados para que el nombre más largo mida 254 y 255 (con PCR y quimeras,
que es el caso más largo). **Discriminación:** cambiar `>` por `>=` en la
comparación (la de 254 debe fallar) y quitar el término de la quimera (la de
255 debe pasar sin error y la prueba fallar). Es el caso típico de prueba
que no discrimina si el fixture no está **saturado**: los identificadores se
eligen para que el nombre quede exactamente en el borde con la posición y la
pareja más altas.

**Riesgo.** Bajo. Con salto de índice o contaminación, las parejas recibidas
llevan el nombre del donante, que ya se comprobó en el hilo del donante.

### 2.3. `coverage`, `--threads` y `--jobs` sin tope

**Qué es.** Un valor absurdo (una errata como `coverage = 3000` por `30`, o
`--threads 100000`) no da error: el programa intenta hacerlo, tarda mucho o
llena el disco.

**Estado en el código.**

- `coverage`: solo se exige finita y no negativa (`src/config.rs:1419`).
- `--threads` y `--jobs`: solo positivos (`src/main.rs:62-63`); el
  conjunto de hilos se crea con ese número (`src/run.rs:180-183`). La
  revisión de cierre midió que `--threads 100000` no termina en 60 s.
- **Contradicción con `TO_DO.md`**, que dice que no reservan memoria en
  proporción a su valor. Con salto de índice o contaminación, cada pareja
  que sale de su fichero deja 24 bytes en memoria hasta el paso final
  (`src/exchange.rs:223-229` y `253-257`; la especificación lo dice en
  F1-LEC-09, «Mecanismo»). Esas parejas crecen con la cobertura. **Medido**
  (100 kb, 20 individuos, 300×, curva fija, 8 hilos): 12 MB sin
  contaminación y 73 MB con `min = max = 1`; la diferencia cuadra con 2
  millones de parejas por 24 bytes. A 3000× serían unos 600 MB y a 30 000×
  unos 6 GB [extrapolación lineal].

**Opciones.**

- **(a) Nada en el programa;** precisar la guía (la memoria con
  contaminación crece con la cobertura).
- **(b) Topes duros:** `--threads` y `--jobs` como mucho 1024 (error de uso
  antes de crear nada) y `coverage` como mucho, por ejemplo, 10 000.
- **(c) Tope duro en los hilos y aviso en la cobertura:** como los avisos de
  tamaño que el responsable decidió el 13/11/2026 (más de 10 Mb o de 1000
  individuos: aviso en `stderr` y se simula igual), un tercer aviso cuando
  las bases de lectura estimadas (`cobertura × longitud × individuos`)
  pasan de un umbral, con la estimación de disco de la guía (0,75 MB por
  individuo, × y Mb).

**Recomendación: (c),** con el umbral del aviso en unas 3·10^10 bases de
lectura (diez veces R1, unos 22 GB con las calidades por omisión), que es la
escala del aviso de 1000 individuos. Un tope duro en la cobertura rechazaría
usos legítimos (paneles muy profundos); en los hilos no hay uso legítimo de
miles. Y (a) en todo caso: la guía debe corregir lo de la memoria.

**Qué cambia en la salida.** Nada (los avisos no cambian ningún byte, como
los de tamaño).

**Requisitos y casos límite.** Enmienda de F1-LOT-06 (tope de hilos y
trabajos) y de F1-LEC-01 (aviso por volumen). Caso límite **104**: «1024
hilos se aceptan y 1025 dan error de uso sin crear nada; el aviso de volumen
sale por encima del umbral y no en él, sin cambiar ningún fichero».

**Pruebas.** En `tests/cli.rs` y `src/main.rs`, el borde 1024/1025; para el
aviso, la función pura del umbral (como `size_warnings`, `src/run.rs:483`)
probada en el borde, y una ejecución que comprueba que el aviso no cambia
los bytes. **Discriminación:** desplazar el umbral una unidad en cada
sentido.

**Riesgo.** Ninguno en la salida. El umbral es una cifra del responsable.

### 2.4. La holgura de la puerta de rendimiento

**Qué es.** La puerta de la integración continua (F1-RAP-06) ejecuta R0 y R2
enteros con un hilo y falla si el tiempo de CPU pasa del doble del objetivo
(20 y 120 s) o la memoria del objetivo (100 MB y 1 GB). En la integración
continua, R0 gasta 6,6 s y 6,5 MB, y R2 2,3 s y 13 MB: solo caza una
regresión de más de tres veces en R0 o de cincuenta en R2.

**Estado en el código.** `benchmarks/funcion-1/puerta-ci.sh` y el paso
«Performance gate» de `.github/workflows/ci.yml:59-63`. Los umbrales se
pueden bajar por el entorno sin tocar el guion.

**No es un defecto.** La propuesta (sección 6.3) fijó su propósito: «no mide
rendimiento fino: caza regresiones de orden de magnitud», y el responsable
enmendó F1-RAP-06 en ese sentido (E8-4). La regresión que motivó la puerta,
el coste cuadrático del programa viejo, multiplicaría R2 por mucho más de
cincuenta.

**Opciones.**

- **(a) Dejarla como está** y añadir al ciclo de cada entrega una regla de
  proceso: la raíz compara las filas nuevas del banco (que ya exige
  F1-RAP-05) con las últimas del mismo escenario y explica en el informe
  cualquier subida de más de un 20 % en tiempo o memoria.
- **(b) Bajar los umbrales** al doble de lo medido en la integración
  continua (R0, 13 s; R2, 5 s). Las máquinas de GitHub son compartidas: más
  falsas alarmas.
- **(c) Prueba de escala:** R2 con 250 y con 1000 individuos, y exigir un
  cociente de tiempos lejos del cuadrático. No depende de la máquina, pero
  con 0,5 s el arranque pesa y el umbral del cociente sería otra cifra sin
  fundamento.
- **(d) Contar instrucciones** (`valgrind`, `perf`): no están instalados y
  obligan a mover el umbral en cada entrega.

**Recomendación: (a).** Ninguna línea de código. La regla de proceso es un
cambio de `CLAUDE.md` (sección 4), que decide el responsable.

**Qué cambia en la salida.** Nada. **Requisitos:** ninguno nuevo; si se
acepta la regla, una línea en `CLAUDE.md`. **Riesgo:** ninguno.

### 2.5. El supuesto del escritor de la verdad: refutado

**Qué es.** El escritor de la verdad escribe cada registro en cuanto ningún
locus que falta puede llegar a él. Para saberlo calcula un **suelo**: lo más
a la izquierda que puede empezar el registro de cualquier locus pendiente,
que toma como el sitio más a la izquierda de ese locus una vez alineado. El
supuesto es que un registro fundido nunca llega más a la izquierda que el
más alineado de sus partes. Si llegara, pisaría un registro ya escrito y el
programa se detiene con «defecto interno» (`src/vcf.rs:456-466`), sin
escribir nada falso.

**Estado en el código.** El suelo se calcula en `src/vcf.rs:262-266` con
`crate::structural::locus_spans` (`src/structural.rs:1299-1321`), que
normaliza cada sitio del locus **por separado**. En un locus fijado, cada
«sitio» es el alelo combinado de una copia (`src/supplied.rs:785-796`), así
que dos cambios de una copia que comparten bases ya se combinan antes. Lo
que no se tiene en cuenta: **dos cambios de una misma copia en loci
distintos** (sin bases compartidas en su forma escrita) cuya combinación se
alinea más a la izquierda que cada uno por separado. Eso solo puede pasar
con la forma 2 sin normalizar: lo generado, las privadas y la forma 3 vienen
normalizados, y un cambio normalizado no puede deslizarse por encima de otro
de su copia que no comparte bases con él.

**Reproducciones** (copia de `282e44f`; configuración con `[reference]
fasta`, `[snvs] genotypes` y una población con `S1` y `S2`):

1. Referencia `GACCTGCATG…`. `S2`: `1 G>T` en la copia 1. `S1`, copia 1:
   `2 A>C` y `3 CC>C` (la deleción, escrita sin alinear: alineada sería
   `2 AC>A`). Juntas, la copia 1 de `S1` es `GA>G` en la posición 1, a la
   izquierda del suelo (2).
   `gps: error: defecto interno: un registro normalizado en chr1:1 pisa uno ya escrito`.
   Sin el SNP de `S2` sale bien, en un registro `1 GA>G`.
2. Referencia `CAATTGCATG…`. `S2`: `2 A>G`. `S1`, copia 1: `4 T>A` y
   `5 T>TT` (la inserción, alineada, sería `3 A>AT`). Juntas, la copia es
   una inserción de una `A` en la tirada de `A`, que se alinea en `1 C>CA`.
   Mismo error. Aquí los dos cambios ni siquiera comparten bases una vez
   alineados: solo son **adyacentes**.

Las dos entradas cumplen F1-SNV-07 y F1-SNV-09 (la forma 2 no tiene que
venir normalizada; los dos cambios de `S1` no solapan su `REF` y ninguno es
ambiguo), así que la especificación las admite y el programa las rechaza.

**Por qué la búsqueda de la revisión no lo encontró** [supuesto]: el
generador de matrices al azar no ponía en una misma copia varios cambios sin
normalizar en loci distintos, que es la única forma de llegar aquí.

**Opciones.**

- **(a) Reagrupar lo fijado:** al reunir la forma 2, juntar en un locus los
  cambios de una copia que comparten o tocan bases **una vez alineados**, y
  repetir con el alelo combinado hasta que no cambie nada. Cambia la
  composición de los loci (y `fixed_loci`, `alternate_alleles_per_copy`)
  también en entradas que hoy funcionan, y hay que demostrar que el punto
  fijo basta: la reproducción 2 muestra que «compartir bases» no es la
  condición.
- **(b) Suelo prudente con la forma 2:** mientras quede por delante, en la
  misma secuencia, un locus fijado de la forma 2, el suelo es el principio
  de la secuencia: no se escribe nada de esa secuencia hasta pasar el último
  locus de la forma 2; después, el suelo de siempre. **No cambia ningún byte
  de lo que hoy funciona:** si hoy no aborta, ningún registro tuvo que
  fundirse con uno ya escrito, y retrasar la escritura da los mismos
  registros. Las entradas que hoy abortan pasan a escribirse bien. Precio:
  en memoria, los registros pendientes de la secuencia hasta su último locus
  de la forma 2 (solo con forma 2, cuya entrada ya ocupa un byte por copia y
  locus, F1-SNV-07). Unas 15 líneas en `src/vcf.rs`.
- **(c) Rechazar** esas entradas con un mensaje (regla nueva, como D2 de
  F1-SNV-09): contradice «la forma 2 no tiene que venir normalizada» y
  obliga al usuario a normalizar.
- **(d) Publicarlo como limitación.** Barato, pero deja un «defecto interno»
  en una entrada válida, que la revisión de cierre clasificó como medio.

**Recomendación: (b),** que es técnica y la puede aceptar el responsable sin
más: es la única que no cambia ningún byte de lo que funciona y no
necesita una demostración nueva para la forma 2. La guarda de «defecto
interno» se queda, como última red. La especificación gana una línea en
F1-SNV-07 sobre la memoria.

**Lo que sigue sin demostrar.** Que con partes **normalizadas** el supuesto
se cumpla (lo generado, las privadas, la forma 3, y la forma 2 detrás de su
último locus). El argumento de arriba lo hace plausible, pero hay que
sostenerlo con una búsqueda adversarial nueva que sí genere lo que la
anterior no generaba (ver pruebas).

**Qué cambia en la salida.** Nada en lo que hoy funciona; las entradas de las
reproducciones pasan a tener verdad.

**Requisitos y casos límite.** Enmienda de F1-SNV-07 (memoria con la forma
2) y de la cabecera de `src/vcf.rs` (líneas 22-34, que hoy afirman el
supuesto). Caso límite **105**: «dos cambios sin normalizar de una copia en
loci distintos cuya combinación se alinea a la izquierda de los dos, con un
registro de otra copia delante: la verdad se escribe y pasa la puerta
externa» (las dos reproducciones).

**Pruebas.**

- Las dos reproducciones, de punta a punta en `tests/external_gate.rs`
  (puerta externa: `bcftools consensus` reproduce cada copia y `norm` no
  cambia ningún registro).
- Una búsqueda adversarial reproducible (semilla fija, en `src/vcf.rs` o en
  una prueba de integración): referencias cortas con tiradas de homopolímeros
  y dinucleótidos, dos a cuatro individuos, y en cada copia de uno a cuatro
  cambios **sin normalizar** en loci distintos (desplazados a la derecha
  dentro de su tirada), más cambios normalizados de otras copias delante y
  detrás. Cada caso: ningún «defecto interno» y la reconstrucción de cada
  copia desde la verdad igual a su haplotipo. El número de casos debe caber
  en pocos segundos en la integración continua; la raíz ejecuta además una
  pasada larga (por ejemplo, un millón de casos) fuera de ella.
- **Discriminación:** con el suelo de antes (la mutación es quitar la
  condición de la forma 2), las dos reproducciones fallan con «defecto
  interno» y la búsqueda encuentra casos; se comprueba la huella del fichero
  antes y después y que la búsqueda **genera** de verdad loci de la forma 2
  sin normalizar (un contador dentro de la prueba, no una afirmación al lado
  del bucle).

**Riesgo.** Medio: el escritor es la pieza que dio los graves de las
entregas 6, 6b y 7. Por eso el arreglo elegido es el que no cambia lo que ya
funciona y la búsqueda adversarial es parte del arreglo, no un añadido.

### 2.6. Contaminación con un donante indicado por receptor

**Qué es.** Hoy cada receptor recibe parejas de todos los demás individuos de
su población, al azar. Las herramientas de identidad entre muestras (las que
detectan una muestra contaminada y estiman de quién y cuánto) se prueban con
un donante fijo y una fracción conocida.

**Estado en el código.** `src/exchange.rs`: cada donante tiene un
`Router` (`src/exchange.rs:100-135`) con la lista de sus receptores posibles
y la probabilidad acumulada de cada uno (`c_R / k`, con `k` los otros
individuos de la población). La configuración, `[reads.contamination]` con
`min` y `max` (`src/config.rs:1489-1540`). El mecanismo ya es el que hace
falta: un donante indicado es otro receptor en esa lista acumulada, con
probabilidad `c_R` en vez de `c_R / k`. Como todos los individuos tienen el
mismo número de parejas (se calcula desde la referencia, F1-LEC-01), en
esperanza entran tantas como salen, igual que hoy.

**Preguntas que debe decidir el responsable** (formato público):

1. **Forma.** (i) En el TOML, una lista de tablas
   `[[reads.contamination.donors]]` con `receptor`, `donor` y `fraction`;
   (ii) un TSV `receptor, donor, fraction`, mejor con cientos de receptores;
   (iii) las dos. *Recomendación:* (i): cabe en las plantillas del lote y
   los casos de uso son pocos receptores.
2. **Convivencia con la contaminación al azar.** (i) Exclusiva por receptor:
   el que tiene donante indicado solo recibe de él, los demás siguen como
   hoy; (ii) aditiva. *Recomendación:* (i): la fracción del receptor es la
   que se publica y se puede comprobar.
3. **Población del donante.** (i) Cualquiera del escenario salvo el propio
   receptor; (ii) solo de su población. *Recomendación:* (i): la
   contaminación entre muestras no relacionadas es el caso típico.
4. **Fracción.** Fija (un número en [0, 1]), como pide `TO_DO.md` («una
   fracción conocida»), o un rango como el actual. *Recomendación:* fija.
5. **¿Exige `[reads.contamination]` con `min` y `max`?** *Recomendación:* no;
   la sección con solo `donors` vale, y sin `min`/`max` no hay
   contaminación al azar.

**Reglas técnicas que se recomiendan** (menores): la suma de lo que un
donante da a todos sus receptores no pasa de 1 (error de configuración que
nombra al donante); los nombres del receptor y del donante deben existir;
la regla «si el salto y la copia eligen el mismo receptor, la copia no se
hace» sigue igual.

**Qué cambia en la salida.** Nada sin la lista: el sorteo de cada pareja
avanza igual (un Bernoulli y un uniforme por pareja del donante, como hoy).
Con ella, `parameters.reads.contamination.donors` y, por individuo,
`contamination.donor` y la fracción usada. Ninguna huella congelada cambia.

**Requisitos y casos límite.** F1-LEC-10 nuevo. Casos límite **106** (con
fracción 1 y donante indicado, todas las parejas del fichero del receptor
son del donante, con su nombre), **107** (suma mayor que 1 para un donante:
error que lo nombra, sin salida) y **108** (sin la lista, bytes idénticos;
con ella, bytes idénticos con 1 y 8 hilos).

**Pruebas.** En `tests/hopping_contamination.rs`: los tres casos; la
fracción realizada cerca de la pedida (tolerancia fijada en la prueba,
como en la entrega 7c); el multiconjunto de parejas conservado. La prueba
de identidad de la entrega 7b debe seguir pasando sin tocar sus huellas.
**Discriminación:** que el donante indicado reciba `c / k` en vez de `c`
(la fracción realizada se va a la mitad con dos individuos: el fixture debe
tener `k ≥ 2` para que la mutación se note) y que el receptor siga
recibiendo de su población (con fracción 1, aparecen nombres ajenos al
donante).

**Riesgo.** Bajo. El reparto ya está separado del resto y su independencia
de los hilos está probada.

### 2.7. BAM colocado sin mapeador

> **Descartado por el responsable el 14/11/2026** (PP-12), tras medir el
> coste de mapear con minimap2 (2.14). Esta sección queda como registro de
> por qué; lo sustituye 2.14.

**Qué es.** La decisión D9 de la propuesta, opción (c): un BAM por individuo
en el que cada lectura está colocada donde se generó, con su CIGAR derivado
del haplotipo, sin pasar por un alineador. Aísla al llamador del mapeador,
que es lo que más se agradece al probar un llamador. La especificación lo
llama «la primera ampliación tras la función 1» (sección 14).

**Estado.** No existe nada: ni en el programa nuevo ni en el viejo (en la
etiqueta, la ampliación DTF-051 quedó sin código). Las dependencias de
`Cargo.toml` no tienen `noodles-sam` ni `noodles-bam`; sí `noodles-bgzf` y
la familia `noodles`. Las piezas que hay: cada copia se construye con una
lista ordenada de cambios sobre la referencia (`src/individual.rs:198`), de
la que se puede sacar el mapa haplotipo → referencia; el nombre de lectura
ya dice el origen en el haplotipo.

**Por qué es de tamaño de función** (comprobado sobre el modelo de copia de
la función 1): cada cosa que la función 1 sabe hacer pide una regla de
alineamiento que hoy no está escrita en ningún sitio:

| Lo que hay en el haplotipo | Pregunta que el BAM obliga a decidir |
|---|---|
| SNP, *indels*, microsatélites | Colocación de un *indel* ambiguo en una tirada (a la izquierda, como `bcftools norm` y GATK, es lo natural) |
| Tartamudeo y errores de secuenciación | Si van en el CIGAR (alineamiento verdadero de la lectura) y con qué `NM` y `MD` |
| Deleción e inserción estructurales | Lectura que cruza la ruptura: recorte blando, o alineamiento partido con `SA`; lectura entera dentro de una inserción: sin colocar junto a su compañera |
| Duplicación en tándem y dispersa | Lecturas de la repetición añadida: a qué copia de la referencia se asignan, y con qué `MAPQ` |
| Inversión y duplicación invertida | Lecturas dentro: hebra contraria; las que cruzan: alineamiento partido |
| Quimeras | Alineamiento partido, con el segundo trozo como suplementario |
| Salto y contaminación | La pareja va al BAM del receptor colocada en el haplotipo del donante (la referencia es la misma) |
| `MAPQ` | ¿60 siempre (alineamiento perfecto) o rebajado en lo repetido, como hace un mapeador? Los llamadores lo usan |
| Orden e índice | Un BAM ordenado por coordenada y con índice, que es lo que leen los llamadores, obliga a ordenar las lecturas de cada individuo: R1 son unas 200 000 lecturas por individuo, unos 80 MB por individuo y por hilo sin comprimir [estimación], contra el objetivo de 500 MB de R1 con 8 hilos. Hace falta un orden externo o una forma de generar ya ordenado |
| FASTQ | ¿Se siguen escribiendo, o el BAM los sustituye? |
| Grupos de lectura | `@RG` por individuo con `SM`; un BAM por individuo o uno multimuestra |
| Puerta externa | `samtools` 1.21 en `/opt/samtools` no es la versión fijada de las puertas (`bcftools` y `tabix` 1.24): habría que fijar una y compilarla en la integración continua como se hizo con `bcftools`. Juez propio: rehacer cada lectura desde la referencia y su CIGAR y compararla con su haplotipo |

**Recomendación: especificación propia** (PP-12), con estas preguntas como
decisiones, y después su planteamiento por entregas. Por el tamaño de las
entregas 6 y 6b (unas 3500 líneas cada una con pruebas), el BAM son dos o
tres entregas: colocación sin estructurales; estructurales y alineamientos
partidos; orden, índice y rendimiento [estimación gruesa: de 2500 a 4000
líneas de código y de 1500 a 2500 de pruebas].

**Qué cambia en la salida.** Nada sin la opción que lo active; una salida
nueva con ella.

**Riesgo.** Alto, por silencioso: una coordenada corrida una base o una
hebra cambiada en las inversiones no rompe ningún fichero y estropea toda la
evaluación de un llamador. El juez debe ser independiente del código que
construye el CIGAR.

### 2.8. Releer como entrada una verdad con estructurales

**Qué es.** Usar la verdad de un escenario como genotipos suministrados (la
forma 2) de otro. Hoy, si la verdad tiene estructurales, falla: la lectura
rechaza el alelo `*` y los simbólicos, y los explícitos se aplican como una
variante pequeña más, sin su tratamiento de estructural (F1-EST-06, último
punto; guía, sección 7).

**Estado en el código.** `src/supplied.rs:157-209` (`fixed_columns`) solo
admite alelos de A, C, G y T.

**Lo que hace difícil la versión completa.** Un `<INS>` simbólico no lleva
su secuencia (solo está en el FASTA de haplotipos), y una duplicación
simbólica no dice ni su divergencia ni su orientación (sección 2.10): al
releerla habría que inventar el contenido, y los haplotipos ya no serían
los del original. Una ida y vuelta exacta solo es posible con estructurales
explícitos (hasta 1000 pb).

**Para qué se quiere, y qué hay ya.** El uso típico es «los mismos
individuos con otra secuenciación». **Ya se puede:** la verdad no depende de
`[reads]`. Comprobado en la copia: R0 con cobertura 2, y R0 con cobertura 3,
lecturas de 100 pb, sin errores y sin PCR, dan `truth.vcf.gz` idéntico byte
a byte; la especificación lo dice para la PCR (F1-LEC-06) y la revisión de
cierre lo comprobó para `--no-reads`. Lo que no se puede es **editar** una
verdad a mano y volver a usarla, o mezclar verdades de escenarios
distintos.

**Opciones.**

- **(a) No ahora:** la guía dice cómo obtener la misma verdad con otra
  secuenciación (misma configuración y semilla, cambiando solo `[reads]`).
  Una línea de documentación.
- **(b) Parcial:** aceptar `*` (la copia no aporta nada en ese registro: su
  base la borra otro registro suyo) y los estructurales explícitos con
  `SVTYPE`, que pasan por el motor de estructurales como una entrada de la
  lista con su secuencia dada; los simbólicos se siguen rechazando. Exige
  que el motor de estructurales acepte una secuencia insertada dada (hoy la
  sortea) y decidir qué pasa con la divergencia de una duplicación explícita
  releída. Una entrega pequeña o mediana [estimación: de 600 a 1000 líneas
  con pruebas].
- **(c) Completa,** con los simbólicos y su contenido sorteado de nuevo:
  deja de ser una ida y vuelta.

**Recomendación: (a).** No hay un uso pedido que (a) no cubra, y (b) toca el
motor de estructurales, que es la parte más delicada. Si aparece el uso,
(b) va después de 2.10 (la marca de orientación es lo que permitiría saber
si una duplicación releída era invertida).

**Qué cambia en la salida.** Con (a), nada.

### 2.9. Lista explícita de tramos de homocigosis

**Qué es.** Hoy los tramos de homocigosis de cada individuo se sortean
(número de Poisson, longitud uniforme, posición al azar). Una lista permite
poner un tramo concreto en un individuo concreto, por ejemplo para probar un
detector de tramos con verdad conocida.

**Estado en el código.** `src/inbreeding.rs:44-48` (`RohConfig`, con `mean`,
`min_length` y `max_length` obligatorias) y `src/inbreeding.rs:76-117`
(`Runs::draw`, que sortea y funde los que se solapan o se tocan con
`merged`, `src/inbreeding.rs:63-73`). La configuración, `parse_roh`
(`src/config.rs:759-775`). La especificación lo deja «por ahora» fuera
(F1-IND-06). Todo lo demás (copiar lo heredado dentro del tramo, publicar
los tramos en `scenario.json`) ya funciona sobre la lista de tramos ya
fundidos, venga de donde venga.

**Opciones.**

- **(a) Aplazado.**
- **(b) `[roh] list = "tramos.tsv"`**, TSV `individual, sequence, start,
  end` (base 1, cerrado, como la lista de estructurales), sumado a lo
  sorteado y fundido con ello; `mean`, `min_length` y `max_length` pasan a
  opcionales cuando hay lista (sin ellas, nada sorteado). Un individuo que
  no existe, un tramo fuera de su secuencia o un escenario no diploide: error
  con fichero y línea.

**Recomendación: (b),** si el responsable ve el uso; es pequeña y no toca
nada más.

**Decisión menor del responsable** (formato): si los tramos de la lista
cuentan en `counts.roh.drawn` o en una clave aparte (`listed`, como
`counts.structural.listed`). *Recomendación:* aparte.

**Qué cambia en la salida.** Nada sin la lista (el flujo de azar `roh` no se
toca). Con ella, los tramos en `individuals[].roh` como hoy.

**Requisitos y casos límite.** Enmienda de F1-IND-06 y F1-IND-07. Casos
**109** (un tramo de la lista que se solapa con uno sorteado se funde) y
**110** (tramo fuera de la secuencia o individuo inexistente: error con
línea).

**Pruebas.** En `tests/private.rs` (donde están las de la entrega 7): un
tramo listado copia exactamente lo heredado dentro y nada fuera (como
`runs_copy_inherited_alleles_and_change_nothing_outside`); la prueba de
identidad de la 6b sigue pasando. **Discriminación:** convertir el fin de
base 1 cerrado a semiabierto sin restar uno (el tramo pierde o gana una
base: el fixture debe poner un locus justo en el borde).

**Riesgo.** Bajo. El único silencioso es el error de uno en el borde, que
la prueba con un locus en el borde caza.

### 2.10. Un campo que marque la orientación de una duplicación simbólica

**Qué es.** Una duplicación de más de 1000 pb añadidos sale en la verdad con
alelo simbólico (`<DUP:TANDEM>`, o `<INS>` con `ORIGIN` en la dispersa), y
nada en el registro dice si la copia añadida está invertida; solo el FASTA
de haplotipos lo recoge (F1-EST-08, alternativa «descartada por ahora»).
Tampoco la divergencia.

**Estado en el código.** La orientación vive en el estructural
(`src/structural.rs:260`, `inverted`); el escritor declara `ORIGIN` en la
cabecera solo si hay alguna dispersa (`src/vcf.rs:245`). Añadir una marca es
el mismo patrón: una línea de cabecera solo si hace falta y un campo en el
registro.

**Opciones.**

- **(a) Nada.**
- **(b) Una marca en `INFO` solo en las simbólicas invertidas** (las dos
  clases de duplicación), declarada en la cabecera solo si hay alguna. El
  nombre es formato público: no hay, que sepamos, un campo estándar de VCF
  4.5 para esto [a comprobar en el estándar al especificar]; un `Flag` como
  `INVDUP` es lo más sencillo.
- **(c) (b) y, además, la divergencia** en las simbólicas (por ejemplo, el
  número de cambios aplicados a lo añadido).
- **(d) La marca en todas las invertidas,** también las explícitas, que ya
  dicen su orientación con la secuencia.

**Recomendación: (b).** Es lo que pide `TO_DO.md` y lo que no se puede saber
de otro modo. (c) solo si se quiere la ida y vuelta de 2.8, que se
recomienda aplazar. (d) cambiaría casi seguro las huellas congeladas
(el escenario de la 6b tiene duplicaciones en tándem invertidas
explícitas) sin aportar información.

**Qué cambia en la salida.** Los registros de duplicaciones simbólicas
invertidas y la cabecera de esos escenarios. El escenario congelado de la
entrega 6b (`tests/private.rs`) tiene tres dispersas simbólicas con
`inverted_fraction = 0.5`: si alguna es invertida, su `truth.vcf.gz` y su
índice cambian de huella [no comprobado: una búsqueda de un trozo de 30 pb
del origen invertido en los haplotipos no lo encontró, pero la divergencia
puede ocultarlo]. Por eso conviene que vaya en la misma entrega que rehace
huellas (sección 4).

**Requisitos y casos límite.** Enmienda de F1-EST-08. Caso **111**: «una
duplicación simbólica invertida sin divergencia lleva la marca, y su hueco
en el haplotipo es el complementario inverso del cuerpo de su copia; una no
invertida, no».

**Pruebas.** En `tests/structural.rs`: con la lista de estructurales, una
duplicación en tándem y una dispersa simbólicas, invertidas y no, sin
divergencia; la marca, solo en las invertidas, y la cabecera, solo si hay
alguna. La comprobación propia de la puerta externa (F1-VER-06, punto 4)
puede verificar además, sin divergencia, que el hueco del haplotipo es el
complementario inverso del cuerpo. **Discriminación:** poner la marca en
todas las duplicaciones simbólicas; declarar la cabecera siempre.

**Riesgo.** Bajo.

### 2.11. Translocaciones

**Qué es.** Un trozo de una secuencia que pasa a otra (o a otro sitio de la
misma). Las propone D6 como clase posible y quedaron fuera: «cambian el
modelo de copia y cuestan como todas las demás juntas» (propuesta, D6;
especificación, F1-EST-07 y sección 14).

**Dos clases muy distintas:**

- **Por inserción (cortar y pegar):** un trozo se borra de un sitio y se
  inserta en otro. Es una duplicación dispersa (que ya existe desde la
  entrega 6b) más la deleción de su origen en la misma copia. Se escribiría
  con lo que la verdad ya sabe escribir (una inserción con `ORIGIN` y una
  deleción) y `bcftools consensus` la juzga mientras sea explícita. Hoy el
  origen de una dispersa no puede solaparse con otro estructural de la
  copia (F1-EST-08): habría que levantar esa regla para su propia deleción.
- **Recíproca entre secuencias:** dos secuencias intercambian sus extremos.
  La copia deja de ser «cada secuencia de la referencia con cambios»: la
  secuencia 1 de la copia lleva el final de la 2. Obliga a decidir el nombre
  de las secuencias derivadas en el FASTA de haplotipos y en el nombre de
  lectura, cómo se reparte el número de parejas, y se escribe en el VCF con
  rupturas (`BND`), que `bcftools consensus` no reconstruye: la puerta
  externa necesita una comprobación propia, como la de los simbólicos.

**Recomendación:** que sigan fuera hasta que haya un uso concreto (PP-13).
Si se quieren, la recíproca necesita especificación propia, y conviene que
vaya **después del BAM**: el BAM tendrá que resolver ya los alineamientos
partidos de inversiones y quimeras, y una translocación es otro caso de lo
mismo. La de inserción podría ser una entrega pequeña [estimación: de 800 a
1500 líneas con pruebas] si el responsable la quiere antes.

**Riesgo.** Alto en la recíproca (modelo de copia y puerta externa nuevos);
medio en la de inserción.

### 2.12. Publicar el tartamudeo lectura a lectura

**Qué es.** Saber qué lecturas tartamudean, en qué microsatélite y cuántos
pasos, también en un escenario con errores de secuenciación. Hoy se
publican totales por individuo, y para verlo lectura a lectura hay que
repetir el escenario con `errors = false` (vale con las calidades por
omisión, guía 5.4) o alinear cada lectura con su haplotipo. Es la opción (c)
del hallazgo C-3 de la revisión de cierre, aplazada por el responsable.

**Estado en el código.** El tartamudeo se aplica pareja a pareja en
`stutter_fragment` (`src/stutter.rs:229-238`), llamado desde
`src/reads.rs:705-725` para la molécula y desde la quimera para su segundo
trozo. Cada tracto del haplotipo sabe de qué microsatélite viene
(`PlacedRepeat::repeat`, `src/individual.rs:186-191`), y por tanto su
posición en la referencia (el ancla de su registro en la verdad), que es la
clave para unir con el VCF. Lo que falta es que `stutter_fragment` devuelva,
además de la molécula, los pasos aplicados a cada tracto.

**Opciones.**

- **(a) Aplazado** hasta el BAM: un BAM con el CIGAR verdadero de cada
  lectura enseñaría el tartamudeo como un *indel* dentro del tracto
  [depende de lo que decida su especificación, 2.7].
- **(b) Un TSV por individuo**, `reads/<individuo>_stutter.tsv`, opcional:
  una fila por pareja y tracto con tartamudeo: pareja, familia (con PCR),
  trozo (con quimeras), copia, secuencia, inicio del tracto en el haplotipo
  (base 1, como el nombre), posición del registro del microsatélite en la
  verdad, motivo, pasos sin PCR y pasos clonales. Las filas van con el
  individuo de origen (el del nombre), también si la pareja salta o
  contamina.
- **(c) Un campo más en el nombre de lectura:** cambia el número de campos
  de todas las lecturas, alarga los nombres (empeora 2.2) y obliga a los
  usuarios a volver a partir los nombres.

**Recomendación: (b).** Responde a la pregunta con errores, no cambia
ninguna lectura y es barata. El responsable decide si esperar al BAM: (b) y
el BAM no se estorban, pero si el BAM llega pronto, (b) puede sobrar.

**Decisiones del responsable** (formato público): la clave que lo activa
(*recomendación:* `write_events = true` en `[reads.stutter]`, falso por
omisión), las columnas, y si el TSV se comprime (*recomendación:* sin
comprimir: son pocas filas; R0 tiene del orden de cientos de tartamudeos
por individuo [supuesto, por el recuento de la revisión de cierre: 285 en un
escenario de 20 individuos a 30×]).

**Qué cambia en la salida.** Nada sin la clave (el tartamudeo no gasta otro
azar por publicarse). Con ella, un fichero más por individuo y una clave en
`parameters`.

**Requisitos y casos límite.** Enmienda de F1-LEC-02 punto 10 y F1-LEC-05;
requisito nuevo F1-LEC-11. Casos **112** (la suma de los pasos sin PCR del
TSV de un individuo es su `stutter_events`; la de los clonales, su
`clonal_net_steps_written`) y **113** (con `errors = false`, cada lectura sin
quimera difiere de su haplotipo exactamente en los tractos y pasos que dice
el TSV).

**Pruebas.** Las dos identidades de los casos 112 y 113, con PCR y
quimeras; bytes idénticos de los FASTQ con y sin la clave; bytes idénticos
del TSV con 1 y 8 hilos. **Discriminación:** escribir los pasos del tracto
equivocado cuando una molécula tiene dos (el fixture necesita moléculas con
dos tractos que tartamudean: tasas altas, como el escenario de la 6b con
`rates = 0.3`); omitir los del segundo trozo de una quimera.

**Riesgo.** Bajo. Toca la vía caliente de las lecturas: hace falta la fila
del banco de R0 y R1 para ver que sin la clave no cuesta nada.

### 2.13. Política de versión y huellas congeladas

**Qué pasa.** `scenario.json` lleva la versión del programa
(`src/run.rs:1622`, `crate::VERSION`). E8-9 decidió que, desde la etiqueta
`v0.3.0`, cualquier cambio que altere la salida sube la versión, para que
dos escenarios con la misma versión salgan del mismo código. Subirla cambia
`scenario.json` en todos los escenarios, y con él las cuatro huellas de
`scenario.json` de las tres pruebas de identidad (sección 2.1). Hay que
decidir cuándo se sube y cómo se evita que cada subida obligue a rehacer
huellas a mano.

**Opciones.**

- **Cuándo.** (i) Una subida por entrega que cambie la salida (0.3.1 con la
  9, 0.4.0 con la 10…); (ii) una sola al final de todas.
- **Huellas.** (i) Rehacerlas en cada subida, comprobando que solo cambia la
  versión (como se hizo al cerrar con `clonal_net_steps_written`); (ii) que
  las pruebas de identidad sustituyan el valor de `version` por uno fijo
  antes de calcular la huella de `scenario.json`.

**Recomendación:** subir en cada entrega que cambie la salida (es lo que
dice E8-9; la entrega 9 cambia la salida de las entradas que hoy abortan) y
hacer (ii) en las huellas, en la entrega 9. **Discriminación** de (ii):
cambiar otra clave de `scenario.json` debe seguir haciendo fallar la prueba;
solo `version` queda fuera.

### 2.14. Origen de cada lectura en la referencia (alternativa pequeña al BAM)

Añadido el 14/11/2026 a petición del responsable, al discutir PP-12. No es
un punto de `TO_DO.md`.

**Qué es.** Publicar dónde está en la **referencia** el origen de cada
lectura, para que el usuario mapee con su mapeador (minimap2, bwa) y pueda
atribuir cada fallo del llamador al mapeador (la lectura acabó lejos de su
origen) o al llamador, y evaluar también el mapeador. Hoy el nombre de
lectura da el inicio y la hebra sobre el **haplotipo**; con *indels* y
estructurales por medio, pasarlo a la referencia no es trivial, y el
usuario no tiene con qué hacerlo.

**Medida que lo motiva** (14/11/2026, binario de `282e44f`, 8 hilos,
minimap2 2.26 `-ax sr`, una ejecución de cada cosa):

| | R0 (500 000 parejas) | R1 (10 millones de parejas) |
|---|---:|---:|
| Simulación (`gps run`) | 1,2 s | 19,0 s |
| Solo mapeo (minimap2, SAM descartado) | 4,1 s | 207,4 s |
| Mapeo, orden e índice (minimap2, `samtools sort` e `index`) | 11,6 s | 294,5 s |
| Memoria máxima: simulación / mapeo | 12 / 22 MiB | 32 / 128 MiB |

El mapeo cuesta de 3 a 11 veces la simulación; la cadena completa, de 10 a
15. Un BAM colocado ahorraría el mapeo, pero no el orden, el índice ni la
escritura del BAM (unos 90 s de los 295 en R1). La velocidad sola no
justifica el BAM; lo que lo justifica es separar los errores del llamador
de los del mapeador, y eso lo cubre en buena parte esta alternativa.

**Estado en el código.** Cada copia se construye en una pasada ordenada de
cambios sobre la referencia (`apply_edits`, `src/individual.rs:198-228`),
con los estructurales como un cambio más (`src/run.rs:1240-1290`): entre
cambios, el haplotipo copia la referencia base a base. De esa pasada sale un
**mapa por tramos** del haplotipo: tramo igual a la referencia (hebra
directa), tramo invertido (inversión: hebra contraria), tramo copiado de
otro sitio (duplicación, en su sentido o invertido, con su divergencia),
tramo nuevo (inserción sin origen), y los cambios pequeños dentro.

**Opciones.**

- **(a) Fichero de correspondencia por individuo:** el mapa por tramos de
  cada copia y secuencia, haplotipo → referencia, en formato **chain** de
  UCSC (estándar; lo leen `liftOver`, `CrossMap` y otras herramientas; una
  inversión o lo copiado van como otra cadena con hebra contraria; lo nuevo,
  como hueco). Ocupa en proporción a las variantes, no a las lecturas, y no
  toca la generación de lecturas. El usuario convierte los inicios del
  nombre de lectura con esas herramientas o con un guion; la guía da la
  receta.
- **(b) TSV por individuo, una fila por pareja:** para cada lectura de la
  pareja (y para el segundo trozo de una quimera), secuencia, inicio y fin
  en la referencia y hebra, con una marca si cruza una discontinuidad del
  mapa (ruptura de un estructural) y vacío si cae entera en un tramo nuevo.
  Se une con el BAM del mapeador por el nombre de lectura, sin más
  herramientas. Necesita el mismo mapa por tramos que (a), más la proyección
  de cada lectura en la vía caliente; en R1 serían 10 millones de filas
  (unos 100 MB comprimidos [estimación], el 5 % de los FASTQ).
- **(c) Las dos.**

Las dos llevan además, en la guía, la receta de mapear con minimap2 desde
el lote (`gps batch --after`).

**Preguntas que fija su especificación** (menores; las mismas para a y b):
cómo se alinea dentro de un microsatélite o de un *indel* ambiguo que cambia
de longitud (a la izquierda, como `bcftools norm`); que las dos copias de
una duplicación apunten al mismo origen de la referencia (es la verdad: el
mapeador tiene ahí una ambigüedad legítima); los nombres de las secuencias
del haplotipo (los del FASTA de haplotipos, `individuo#copia#secuencia`).

**Recomendación: (a),** que es pequeña, no toca la vía caliente, usa un
formato estándar y es el cimiento de (b) si después hace falta. (b) si el
responsable prefiere que la comparación con el mapeador no exija ninguna
herramienta más.

**Qué cambia en la salida.** Nada sin la opción que lo active; un fichero
más por individuo con ella.

**Pruebas.** Juez propio, independiente del código que construye el mapa:
rehacer cada haplotipo desde la referencia y su mapa (con los cambios
pequeños y la divergencia conocidos) y compararlo byte a byte con el FASTA
de haplotipos, en escenarios con todas las clases de estructural.
**Discriminación:** correr un tramo una base, invertir la hebra de una
inversión, apuntar lo duplicado al cuerpo y no al origen de una dispersa.

**Riesgo.** Medio: es verdad publicada, y un error de una base no rompe
ningún fichero. Por eso el juez rehace los haplotipos.

**Coste** [estimación]: (a), de 250 a 400 líneas de código y de 300 a 400 de
pruebas; (b), otras 200 a 300 de código y 200 de pruebas.

---

## 3. Decisiones que debe tomar el responsable

Cada una con su pregunta, opciones, recomendación y coste. Las marcadas
**técnica** se pueden aceptar sin más; el resto toca alcance, formato
público o prioridades.

### PP-1. Recuentos con cambios que se anulan (2.1)

- **Opciones:** (a) seguir como limitación; (b) corrección estrecha; (c)
  contar sobre los registros escritos.
- **Recomendación: (b).** Ningún escenario de referencia cambia (medido) y
  desaparece la limitación de la guía.
- **Coste:** unas 40 líneas y dos pruebas, en la entrega 9.
- **Decidido por el responsable (14/11/2026): (b).**
- **Ampliado por el responsable (14/11/2026), tras la revisión de la
  entrega 9.** La revisión halló copias que quedan como la referencia y no
  se cuentan cuando interviene un microsatélite:
  - cambios suministrados que se anulan dentro de un microsatélite que los
    absorbió;
  - sin nada suministrado, un alelo de microsatélite y una variante generada
    o privada pegada a su tracto que juntos dan la referencia (uno de cada
    15 000 escenarios pequeños).

  Se recomendó aplazarlo como deuda. El responsable decidió **corregirlo en
  la entrega 9**:
  - en los dos casos se restan esos loci de `alternate_alleles_per_copy`;
  - el primer caso cuenta en `counts.supplied.net_null_copies`;
  - el segundo cuenta en un campo nuevo, `counts.microsatellites.net_null_copies`,
    que sale siempre en ese objeto.

### PP-2. El supuesto falso del escritor (2.5) — técnica

- **Opciones:** (a) reagrupar lo fijado; (b) suelo prudente mientras quede
  un locus de la forma 2; (c) rechazar la entrada; (d) limitación.
- **Recomendación: (b)** y una búsqueda adversarial nueva como prueba.
- **Coste:** unas 15 líneas de código, dos pruebas de punta a punta y la
  búsqueda (unas 150 líneas). Más memoria solo con forma 2.
- **Decidido por el responsable (14/11/2026): (b),** con la búsqueda
  adversarial.
- **Ampliado por el responsable (14/11/2026), tras la revisión de la
  entrega 9.** La búsqueda larga halló que la verdad abortaba también con
  la forma 3 normalizada, sin microsatélites, y ya en 0.3.0. Ocurre con dos
  cambios de una copia en la misma ancla que se combinan sin normalizar
  (`10 GGGC>G` y `10 G>GGC`) más un SNP de esa copia que alarga la tirada.
  Opciones:
  - (a) retener también los loci de la forma 3;
  - (b) publicarlo como limitación;
  - (c) rechazar esas entradas.

  **Decidido: (a).** Probado en un millón de casos sin ningún error, y lo
  que ya funcionaba sale con los mismos bytes.

### PP-3. Nombres de lectura de más de 254 caracteres (2.2)

- **Opciones:** (a) nada; (b) red mínima al validar; (c) comprobación
  exacta antes de las lecturas de cada individuo; (d) tope de 60 caracteres
  a los identificadores.
- **Recomendación: (c).** No rechaza nada que funcione y no deja pasar nada
  que falle. Si se prefiere una regla escrita, (d).
- **Coste:** unas 40 líneas y dos pruebas en el borde.
- **Decidido por el responsable (14/11/2026): (c).**

### PP-4. `coverage`, `--threads` y `--jobs` (2.3)

- **Opciones:** (a) nada y corregir la guía; (b) topes duros en los tres;
  (c) tope duro en hilos y trabajos y aviso por volumen en la cobertura.
- **Recomendación: (c),** con tope 1024 y aviso por encima de unas 3·10^10
  bases de lectura (diez veces R1); y la guía corregida sobre la memoria con
  contaminación. **El umbral es suyo.**
- **Coste:** unas 30 líneas y sus pruebas en el borde.
- **Decidido por el responsable (14/11/2026): (c),** tope de 1024 en
  `--threads` y `--jobs`, aviso por encima de 3·10^10 bases de lectura
  estimadas, y la guía corregida sobre la memoria con contaminación.

### PP-5. La puerta de rendimiento (2.4)

- **Opciones:** (a) dejarla y añadir la comparación de filas del banco al
  ciclo de cada entrega; (b) bajar umbrales; (c) prueba de escala; (d)
  recuento de instrucciones.
- **Recomendación: (a).** Cero código; una línea en `CLAUDE.md`, sección 4,
  si la acepta (tolerancia propuesta: 20 %).
- **Decidido por el responsable (14/11/2026): (a),** con tolerancia del
  20 %; la regla se añade a `CLAUDE.md`, sección 4.

### PP-6. Versión y huellas (2.13)

- **Opciones:** subir por entrega o una vez; rehacer huellas a mano o
  neutralizar la versión en las pruebas de identidad.
- **Recomendación:** 0.3.1 con la entrega 9 y una subida por entrega que
  cambie la salida; neutralizar `version` en las huellas.
- **Coste:** unas 20 líneas de pruebas.
- **Decidido por el responsable (14/11/2026):** subida en cada entrega que
  cambie la salida, 0.3.1 con la entrega 9; las pruebas de identidad
  neutralizan `version` antes de la huella.
- **Ampliado por el responsable (14/11/2026),** tras hallar el implementador
  que la versión también va en la cabecera de la verdad
  (`##source=gps <versión>`, `src/vcf.rs:205`): las pruebas de identidad
  neutralizan también esa línea, tomando la huella de la verdad sobre el VCF
  descomprimido con `##source` sustituida por la versión congelada (opción
  (a)); el VCF conserva la versión. Las cuatro huellas de la verdad se
  rehacen una vez, demostrando que solo cambia esa línea.

### PP-7. Contaminación con donante indicado (2.6)

- **Opciones de alcance:** (a) seguir aplazada; (b) hacerla.
- **Si (b), forma:** lista en el TOML, TSV, o las dos; exclusiva o aditiva;
  donante de cualquier población o de la suya; fracción fija o rango; si
  exige `min`/`max`.
- **Recomendación: (b)** con lista en el TOML, exclusiva por receptor,
  donante de cualquier población, fracción fija y sin exigir `min`/`max`.
- **Coste:** unas 300 líneas de código y 300 de pruebas [estimación].
- **Decidido por el responsable (14/11/2026): (b),** con lista en el TOML,
  exclusiva por receptor, donante de cualquier población, fracción fija y
  sin exigir `min`/`max`; y las reglas técnicas de 2.6.
- **Formato de `scenario.json` y regla de la suma** (decidido por el
  responsable el 14/11/2026, todo en la opción recomendada por el
  implementador de la entrega 11):
  1. Contaminación solo con donantes: `model`, `min`, `max`,
     `fraction_min` y `fraction_max` valen `null`; `donors` aparece solo si
     no está vacía; `limitations` siempre.
  2. `individuals[].contamination.donor` solo en los receptores con donante
     indicado; `fraction` siempre, 0 si no recibe nada.
  3. `fraction_drawn_mean` es la media de los receptores sorteados, `null`
     si no hay ninguno.
  4. Con contaminación sorteada activa, la suma de fracciones que da un
     donante a sus receptores (no mayor que 1) se comprueba en el peor caso,
     `max × m / k`,
     como error de configuración antes de simular, sin depender de la
     semilla.

### PP-8. Lista explícita de tramos de homocigosis (2.9)

- **Opciones:** (a) aplazada; (b) `[roh] list` con TSV, sumada a lo
  sorteado; y si los listados se cuentan aparte.
- **Recomendación: (b),** contados aparte (`listed`), si ve el uso.
- **Coste:** unas 150 líneas de código y 200 de pruebas [estimación].
- **Decidido por el responsable (14/11/2026): (b),** con los tramos de la
  lista contados aparte (`listed`).
- **Formato de `parameters.roh`** (decidido por el responsable el
  14/11/2026, en la opción recomendada): `list` aparece solo cuando hay
  lista; las tres claves del sorteo valen `null` si no hay sorteo.

### PP-9. Orientación de una duplicación simbólica (2.10)

- **Opciones:** (a) nada; (b) marca en las simbólicas invertidas; (c) (b) y
  la divergencia; (d) marca en todas las invertidas.
- **Recomendación: (b).** El nombre del campo es suyo (sugerencia: `Flag`
  `INVDUP`).
- **Coste:** unas 40 líneas y una prueba; puede rehacer las huellas de la
  verdad de la 6b.
- **Decidido por el responsable (14/11/2026): (b),** `Flag` `INVDUP`
  (comprobar al especificar que VCF 4.5 no tiene un campo estándar).

### PP-10. Releer una verdad con estructurales (2.8)

- **Opciones:** (a) no ahora, con una línea en la guía sobre cómo obtener la
  misma verdad con otra secuenciación; (b) parcial (`*` y explícitos); (c)
  completa.
- **Recomendación: (a).**
- **Coste:** una línea de guía. (b) sería de 600 a 1000 líneas
  [estimación].
- **Decidido por el responsable (14/11/2026): (a).**

### PP-11. Tartamudeo lectura a lectura (2.12)

- **Opciones:** (a) esperar al BAM; (b) TSV por individuo; (c) campo en el
  nombre. Si (b): clave, columnas y compresión.
- **Recomendación: (b),** activado por `write_events = true` en
  `[reads.stutter]`, sin comprimir.
- **Coste:** unas 300 líneas de código y 350 de pruebas [estimación], más
  filas del banco.
- **Decidido por el responsable (14/11/2026): (b),** activado por
  `write_events = true` en `[reads.stutter]`, sin comprimir, con las
  columnas de 2.12.

### PP-12. BAM colocado sin mapeador (2.7)

- **Opciones:** (a) especificación propia y después planteamiento por
  entregas; (b) planteamiento directo como una entrega más.
- **Recomendación: (a).** Las preguntas de la tabla de 2.7 son decisiones de
  diseño, no de implementación. **La prioridad frente a las entregas 10 y
  11 es suya:** la propuesta lo llama la primera ampliación tras la función
  1; si es lo más valioso, la especificación puede redactarse ya, en
  paralelo a la entrega 9 (es documentación y no toca el árbol).
- **Coste:** la especificación, unas 300 a 400 líneas de documento; la
  implementación, dos o tres entregas [estimación gruesa en 2.7].
- **Decidido por el responsable (14/11/2026): descartado del todo,** tras
  la medida de 2.14. Ni especificación ni entregas; sale de `TO_DO.md`, y
  la sección 14 de la especificación deja de llamarlo «la primera
  ampliación» (en E9.0). Lo sustituye 2.14.

### PP-15. Origen de cada lectura en la referencia (2.14)

- **Alcance:** decidido por el responsable (14/11/2026): **se añade**.
- **Forma:** (a) fichero chain por individuo; (b) TSV por pareja; (c) las
  dos. **Recomendación: (a).**
- **Decidido por el responsable (14/11/2026): (a),** con la receta de
  minimap2 desde el lote en la guía.
- **Formato de las dos salidas de la entrega 10** (decidido por el
  responsable el 14/11/2026, al aprobar su especificación; las siete en la
  recomendada; detalle en F1-LEC-11 y F1-VER-09):
  1. la tabla de tartamudeo lleva siempre las mismas columnas, con `.` en
     la familia sin PCR y `1` en el trozo sin quimeras;
  2. el microsatélite se identifica por su secuencia y su base de anclaje
     en la referencia;
  3. el motivo es el leído en el haplotipo, invertido y complementado
     dentro de una inversión;
  4. las parejas que sustituye la contaminación conservan sus filas;
  5. las claves nuevas salen en `parameters` solo cuando están activas;
  6. el chain se activa con `[output] chain = true` y se escribe en
     `haplotypes/<individuo>.chain`, sin comprimir;
  7. versión 0.4.0.
- **Coste:** ver 2.14.

### PP-13. Translocaciones (2.11)

- **Opciones:** (a) siguen fuera; (b) solo las de inserción, con lo que hay;
  (c) también las recíprocas, con especificación propia.
- **Recomendación: (a)** hasta que haya un uso; si se quieren, (c) después
  del BAM, o (b) antes si basta con cortar y pegar.
- **Decidido por el responsable (14/11/2026): (a).** Siguen fuera y en
  `TO_DO.md` hasta que haya un uso concreto.

### PP-14. Agrupación y orden (sección 4)

- **Recomendación:** entregas 9, 10 y 11 como se proponen abajo; el BAM y
  las translocaciones con su especificación.
- **Decidido por el responsable (14/11/2026):** entrega 9 (deuda y verdad);
  entrega 10 (verdad lectura a lectura: tartamudeo por lectura, 2.12, y
  origen en la referencia, 2.14); entrega 11 (donante indicado y lista de
  tramos). La verdad lectura a lectura va antes porque sirve al uso central,
  probar llamadores. Sin BAM ni translocaciones.

---

## 4. Agrupación en entregas

### 4.1. Criterios

1. **Primero el defecto y lo barato.** El supuesto refutado es un defecto
   medio: va primero. Con él, la deuda menor, que es barata y toca los
   mismos ficheros (`src/vcf.rs`, `src/run.rs`, `src/main.rs`).
2. **Juntar lo que rompe las mismas huellas.** La subida de versión (2.13)
   y la marca de orientación (2.10) pueden cambiar huellas congeladas: van
   juntas en la entrega 9, que además neutraliza la versión en las pruebas
   de identidad para que las siguientes no tengan que rehacerlas.
3. **Las capacidades opcionales, aparte y con bytes idénticos cuando están
   apagadas.** Donante indicado y lista de tramos son pequeñas, opcionales y
   no tocan la vía caliente: una entrega. El tartamudeo por lectura y el
   origen en la referencia publican verdad para evaluar herramientas y
   comparten las secciones de la guía sobre lecturas: otra, que va antes
   (PP-14).
4. **Lo que cambia el modelo queda fuera.** El BAM, descartado (PP-12); las
   translocaciones, en `TO_DO.md` (PP-13).
5. Una sola revisión adversarial por entrega (regla de corte de
   `CLAUDE.md`).

### 4.2. Entregas propuestas

Numeración provisional: siguen a las de la función 1 (la última fue la 8b).

| Entrega | Qué trae | Depende de | Cambia bytes | Criterio de cierre |
|---|---|---|---|---|
| **9. Deuda y verdad** | 2.5 (suelo prudente), 2.1 (recuentos), 2.2 (nombres), 2.3 (topes y aviso), 2.4 (solo regla de proceso), 2.10 (marca de orientación, si PP-9 es (b)), 2.13 (versión 0.3.1 y huellas sin versión), 2.8 (una línea de guía, si PP-10 es (a)) | Decisiones PP-1 a PP-6, PP-9, PP-10 | Solo en entradas que hoy abortan, en las copias nulas entre loci de la forma 2, en las duplicaciones simbólicas invertidas y en el campo `version` | Las dos reproducciones de 2.5 pasan la puerta externa; la búsqueda adversarial larga sin ningún «defecto interno»; huellas de identidad sin cambios salvo las explicadas; puertas enteras; filas del banco de R0, R1 y R2 (toca el escritor) |
| **10. Verdad lectura a lectura** | 2.12 (tartamudeo por lectura) y 2.14 (fichero chain haplotipo → referencia y receta de minimap2) | Entrega 9 (huellas sin versión); PP-11, PP-15 | No, salvo con las opciones nuevas | Casos 112 y 113; juez que rehace cada haplotipo desde la referencia y su chain; pruebas de identidad sin tocar; filas del banco de R0 y R1 sin coste apreciable sin las opciones |
| **11. Donante y tramos** | 2.6 y 2.9 | Entrega 9 (huellas sin versión); PP-7, PP-8 | No, salvo con las opciones nuevas | Pruebas de identidad sin tocar; bytes idénticos con 1 y 8 hilos; casos 106 a 110 |

Las entregas 10 y 11 son independientes entre sí; el orden es el decidido
en PP-14. No conviene juntar la 9 con ninguna: es la que corrige un defecto
y rehace huellas.

### 4.3. Pasos de la entrega 9

Coordenadas `E9.n` (la entrega 9 de la función 1). Cada paso, con su origen y
cómo se comprueba.

- ☐ **E9.0.** Enmiendas de la especificación, los casos límite y la guía con
  lo que decida el responsable (F1-SNV-07, F1-VER-07, F1-LEC-03, F1-LEC-01,
  F1-LOT-06, F1-EST-08; casos 102 a 105 y 111), la sección 14 de la
  especificación (el BAM colocado deja de ser «la primera ampliación»:
  descartado, PP-12) y la línea de la guía de PP-10.
  - Depende de: las decisiones PP-1 a PP-6, PP-9 y PP-10.
  - Procede de: este planteamiento.
  - Cambia: `design/especificaciones-funcion-1-0.1.md`,
    `design/casos-limite-funcion-1-0.1.md`.
  - Se comprueba con: revisión del responsable.
- ☐ **E9.1.** Las pruebas de identidad neutralizan `version` antes de la
  huella de `scenario.json`, y la versión sube a 0.3.1.
  - Depende de: E9.0.
  - Procede de: E8-9; 2.13.
  - Cambia: `tests/private.rs`, `tests/chimeras.rs`,
    `tests/hopping_contamination.rs`, `Cargo.toml`, `Cargo.lock`,
    `uso/GUIA.md` (líneas 54 y 518).
  - Se comprueba con: las tres pruebas pasan con 0.3.1; cambiar otra clave
    de `scenario.json` las hace fallar (mutación, SHA antes y después).
- ☐ **E9.2.** Suelo prudente del escritor con la forma 2, con las dos
  reproducciones y la búsqueda adversarial.
  - Depende de: E9.1.
  - Procede de: 2.5; F1-SNV-07, F1-SNV-09, F1-VER-02.
  - Cambia: `src/vcf.rs` (suelo y cabecera del módulo),
    `tests/external_gate.rs`, prueba de la búsqueda.
  - Se comprueba con: `cargo test --all-targets --locked`; sin el arreglo,
    las dos reproducciones fallan con «defecto interno» y la búsqueda
    encuentra casos; las huellas de identidad no cambian.
- ☐ **E9.3.** Corrección estrecha de los recuentos.
  - Depende de: E9.2 (mismo escritor).
  - Procede de: 2.1; F1-VER-07; caso 19.
  - Cambia: `src/vcf.rs`, `src/run.rs`, `src/supplied.rs` (cabecera),
    `tests/supplied.rs`, `uso/GUIA.md` (sección 7).
  - Se comprueba con: las dos pruebas de 2.1; quitar la resta en cada rama
    las hace fallar; R0, R1 y R2 dan `scenario.json` idéntico al de antes
    (salvo `version`).
- ☐ **E9.4.** Comprobación del nombre de lectura antes de las lecturas de
  cada individuo.
  - Depende de: E9.1.
  - Procede de: 2.2; F1-LEC-03; hallazgo B-6.
  - Cambia: `src/reads.rs`, `tests/cli.rs`, `uso/GUIA.md` (5.3).
  - Se comprueba con: 254 pasa y 255 falla, con PCR y quimeras; las dos
    mutaciones de 2.2 matan alguna prueba.
- ☐ **E9.5.** Tope de hilos y trabajos y aviso por volumen de lecturas.
  - Depende de: E9.1.
  - Procede de: 2.3; F1-LOT-06, F1-LEC-01.
  - Cambia: `src/main.rs`, `src/run.rs` (avisos), `tests/cli.rs`,
    `uso/GUIA.md` (6 y 8).
  - Se comprueba con: los bordes; el aviso no cambia ningún byte.
- ☐ **E9.6.** Marca de orientación en las duplicaciones simbólicas
  invertidas (si PP-9 es (b)).
  - Depende de: E9.1.
  - Procede de: 2.10; F1-EST-08.
  - Cambia: `src/vcf.rs` o `src/structural.rs` (registro y cabecera),
    `tests/structural.rs`, `tests/external_gate.rs` si la comprobación
    propia la verifica, `uso/GUIA.md` (5.1 y 7). Si cambia la huella de la
    verdad de la 6b, se rehace comprobando con `bcftools` que solo cambian
    la cabecera y la marca.
  - Se comprueba con: la prueba de 2.10 y sus dos mutaciones.
- ☐ **E9.7.** Filas del banco de R0, R1 y R2 con 1 y 8 hilos sobre el commit
  de la entrega; comparación con las del cierre (regla de PP-5, si se
  acepta).
  - Depende de: E9.2 a E9.6.
  - Procede de: F1-RAP-05.
  - Cambia: `benchmarks/funcion-1/resultados.tsv`.
  - Se comprueba con: `benchmarks/funcion-1/run.sh`, una ejecución cada vez.

> **Revisión de la entrega 9:** una revisión adversarial sobre una copia
> extraída, que reproduce cada hallazgo ejecutando; en especial, una
> búsqueda propia de contraejemplos del escritor distinta de la del
> implementador. No continuar con la 10 hasta confirmar el resultado.

### 4.4. Pasos de las entregas 10 y 11 (resumen)

- ☐ **E10.0.** Especificación de las dos salidas nuevas: requisito nuevo
  F1-LEC-11 (tartamudeo por lectura) y el del fichero chain (2.14, con sus
  preguntas menores: alineamiento dentro de un microsatélite o de un *indel*
  ambiguo, duplicaciones apuntando al mismo origen, nombres de secuencia),
  y los casos límite 112 y 113 y los del chain. Depende de la entrega 9.
- ☐ **E10.1.** `stutter_fragment` devuelve los pasos por tracto, sin cambiar
  ningún byte (prueba: huellas de identidad intactas). Depende de E10.0.
- ☐ **E10.2.** El TSV de tartamudeo por individuo, la clave `write_events`
  y `scenario.json`; pruebas de 2.12. Depende de E10.1.
- ☐ **E10.3.** El mapa por tramos de cada copia, construido en la misma
  pasada que el haplotipo, y su escritura en chain con la opción que lo
  active; juez que rehace cada haplotipo desde la referencia y su chain, en
  escenarios con todas las clases de estructural; pruebas y mutaciones de
  2.14. Depende de E10.0.
- ☐ **E10.4.** Filas del banco de R0 y R1; guía (5.3, 5.4 y la receta de
  minimap2 desde `gps batch --after`); `uso/referencia.toml`. Depende de
  E10.2 y E10.3.
- ☐ **E11.1.** Lista de tramos de homocigosis (2.9): configuración, lectura
  del TSV, fusión con lo sorteado, `scenario.json` (clave `listed`),
  `uso/referencia.toml` (la prueba
  `the_reference_configuration_names_every_accepted_key` exige la clave
  nueva), pruebas de 2.9. Depende de la entrega 9.
- ☐ **E11.2.** Donante indicado (2.6): configuración, reparto en
  `src/exchange.rs`, `scenario.json`, `uso/referencia.toml`, pruebas de
  2.6. Depende de la entrega 9.
- ☐ **E11.3.** Guía (secciones 1, 4, 5.4 y 7) y `TO_DO.md`. Depende de E11.1
  y E11.2.

> Revisión de cada entrega, como la 9.

### 4.5. Tamaño estimado

Todo es [estimación], salvo las líneas de las entregas anteriores, que
salen de `git show --stat`: la 7c sumó 1790 líneas en `src/` y `tests/`, la
7b 1506, la 6b 3650.

| Entrega | Código (`src/`) | Pruebas | Ficheros tocados | Pruebas nuevas |
|---|---:|---:|---|---:|
| 9 | 200–300 | 450–650 | `vcf.rs`, `run.rs`, `reads.rs`, `main.rs`, `supplied.rs`, `structural.rs`; `tests/external_gate.rs`, `supplied.rs`, `cli.rs`, `structural.rs`, `private.rs`, `chimeras.rs`, `hopping_contamination.rs`; especificación, casos límite, guía, `Cargo.toml` | 10–14 |
| 10 | 500–750 | 600–800 | `stutter.rs`, `reads.rs`, `pcr.rs` (si el clonal se separa ahí), `individual.rs`, `config.rs`, `run.rs`; `tests/` nuevo o `microsatellites.rs` y `structural.rs`; `uso/referencia.toml`, guía | 10–14 |
| 11 | 400–500 | 450–600 | `config.rs`, `exchange.rs`, `inbreeding.rs`, `run.rs`; `tests/hopping_contamination.rs`, `private.rs`; `uso/referencia.toml`, guía | 10–12 |

---

## 5. Riesgos y contradicciones

### 5.1. Contradicciones encontradas

1. **`TO_DO.md` frente al código: el supuesto del escritor es falso.** Dice
   que no hay demostración pero tampoco contraejemplo en 200 000 matrices.
   Hay dos de tres registros (2.5). La cabecera de `src/vcf.rs` (líneas
   22-34) afirma el supuesto como cierto para lo que no es la forma 2 y lo
   deja abierto para ella; el código no trata el caso.
2. **La especificación frente al código:** F1-SNV-07 y F1-SNV-09 admiten la
   forma 2 sin normalizar, y el programa rechaza con «defecto interno»
   entradas que las cumplen (2.5). Manda la especificación: se corrige el
   código (PP-2).
3. **`TO_DO.md` frente al código: «`coverage` no reserva memoria en
   proporción a su valor».** Con salto o contaminación sí, 24 bytes por
   pareja que sale (medido, 2.3). La especificación lo dice (F1-LEC-09); la
   guía no.
4. **`TO_DO.md`: «arreglar los recuentos cambia el recuento en todos los
   escenarios».** Solo si se cuenta sobre los registros (medido); la
   corrección estrecha no cambia ninguno de los cinco escenarios de
   referencia (2.1).
5. **`TO_DO.md`: «las huellas congeladas de las pruebas de identidad de las
   entregas 6b, 7, 7b y 7c».** Las pruebas que congelan `scenario.json` son
   tres, en las entregas 7, 7b y 7c, y congelan la salida de la 6b, la 7 y
   la 7b; la de la 6 (`tests/structural.rs`) no congela `scenario.json`.
   Además, cualquier subida de versión cambia esas huellas (2.13).
6. **`TO_DO.md` (hallazgo B-6): «acotarlo exactamente exige conocer antes de
   simular las cifras de posición y de número de pareja».** Antes de
   simular, sí; antes de escribir las lecturas de cada individuo, sus
   haplotipos y su número de parejas ya se conocen (2.2).
7. **La guía no dice qué cuenta `alternate_alleles_per_copy`** (loci, no
   registros del VCF); con la corrección de PP-1 hay que escribirlo.
8. **La puerta de la integración continua y F1-RAP-06:** sin contradicción;
   la puerta hace lo que dice el requisito (2.4).

Ninguna impide planificar: la 1 y la 2 se resuelven con PP-2; la 3 a la 7
son precisiones de documentación.

### 5.2. Riesgos

1. **El escritor de la verdad** (2.5): el arreglo recomendado no cambia lo
   que funciona, pero que las partes normalizadas cumplan el supuesto sigue
   sostenido por un argumento y una búsqueda, no por una demostración. La
   búsqueda adversarial nueva es la mitigación, y la revisión de la entrega
   9 debe hacer la suya.
2. **Huellas congeladas que se rehacen** (2.10, 2.13): rehacer una huella sin
   mirar qué cambió es como no tenerla. Cada huella rehecha se acompaña de
   la comprobación de que solo cambió lo esperado (como se hizo al cerrar la
   función 1 con `clonal_net_steps_written`).
3. **El BAM** (2.7): el riesgo de error silencioso más alto de todo lo
   pendiente (coordenadas, hebras, CIGAR), y uno de rendimiento (ordenar las
   lecturas contra el objetivo de memoria de R1). Por eso especificación
   propia y juez independiente.
4. **Versión fijada de `samtools`** para la puerta del BAM: la instalada
   (1.21, en `/opt/samtools`) no es la de `htslib` de las demás puertas
   (1.24). La integración continua tendría que compilarla como compila
   `bcftools`.
5. **Prioridades:** si el BAM es lo más valioso, retrasarlo tras las
   entregas 10 y 11 es una elección del responsable, no técnica. Ninguna de
   las dos lo bloquea ni lo necesita.
6. **Lo no ejecutado aquí:** `cargo test`, las puertas y el banco. Las
   cifras del prototipo de 2.1 salen de un cambio desechable sobre la copia,
   no del arreglo final.

---

## 6. Contra la sobreingeniería

- **La puerta de rendimiento (2.4) no necesita código.** Hace lo que se le
  pidió; las regresiones finas las ve el banco de cada entrega, y basta con
  mirarlo.
- **Releer una verdad con estructurales (2.8) no merece hacerse ahora.** Su
  uso típico ya se cubre repitiendo la configuración y la semilla con otro
  `[reads]` (comprobado), y su versión exacta es imposible con simbólicos.
  Una línea en la guía.
- **No poner tope a la cobertura** (2.3): un aviso basta; un tope rechazaría
  paneles profundos legítimos.
- **Recuentos (2.1):** no cambiar el significado de una clave en todos los
  escenarios para arreglar un caso de la forma 2 sin normalizar.
- **Nombres de lectura (2.2):** si el responsable prefiere no tocar código,
  la guía ya lo avisa y el caso exige identificadores de más de 60
  caracteres; (a) es defendible.
- **Tartamudeo por lectura (2.12):** si el BAM va a llegar pronto, puede
  sobrar.
- **Translocaciones (2.11):** sin un uso concreto, no.
- **Orientación (2.10):** solo la marca, sin la divergencia, salvo que se
  quiera la ida y vuelta de 2.8.

---

## 7. Matriz final

| Entrega | Resultado | Evidencia | Riesgo protegido |
|---|---|---|---|
| 9 | Verdad sin «defecto interno» con la forma 2; recuentos sin la limitación; nombres, hilos y volumen con freno; marca de orientación; versión 0.3.1 | Las dos reproducciones con la puerta externa; búsqueda adversarial (corta en la integración continua, larga en la raíz); bordes de nombre y de hilos; huellas de identidad con la versión neutralizada; filas del banco | Entradas válidas rechazadas; recuentos falsos; ficheros que `samtools` rechaza; valores absurdos sin freno |
| 10 | Tartamudeo por lectura; origen de cada lectura en la referencia (chain) | Sumas iguales a los totales publicados; diferencias de las lecturas sin errores iguales al TSV; haplotipos rehechos desde la referencia y su chain iguales al FASTA; FASTQ idénticos con y sin las opciones; filas del banco | Tartamudeo publicado que no es el escrito; coordenadas u orientaciones falsas sin fallo visible |
| 11 | Donante indicado; lista de tramos | Fracción realizada; multiconjunto de parejas; tramo en el borde; huellas de identidad intactas; bytes con 1 y 8 hilos | Contaminación que no es la pedida; error de uno en los tramos |
