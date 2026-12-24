# Especificación de la función 1

- **Fecha:** 7 de noviembre de 2026; corregida el 9 de noviembre tras la
  revisión adversarial. **Estado:** aprobada por el responsable el 9 de noviembre de 2026.
  **Enmendada el 14 de noviembre de 2026** (entrega 9) con las decisiones del
  responsable de `design/planteamiento-pendientes-funcion-1-0.1.md` (el
  «planteamiento de los pendientes»): F1-SNV-07, F1-EST-06, F1-EST-08,
  F1-VER-07, F1-LEC-01, F1-LEC-03, F1-LOT-05, F1-LOT-06 y la sección 14.
  **Ampliada el 14 de noviembre de 2026** (paso E10.0 de la entrega 10,
  **aprobado por el responsable el 14/11/2026**) con las dos salidas de la
  verdad lectura a lectura: F1-LEC-11 (tartamudeo por lectura, PP-11) y
  F1-VER-09 (fichero chain haplotipo → referencia, PP-15), y enmiendas de
  F1-VER-05, F1-VER-07 (versión), F1-LEC-02 (punto 10), F1-LEC-05 y la
  sección 14. Lo que el planteamiento no fijaba y es formato público lo
  decidió el responsable el 14/11/2026, en las siete ocasiones la opción
  recomendada; cada punto conserva su alternativa descartada.
  **Ampliada el 14 de noviembre de 2026** (entrega 11) con las dos últimas
  decisiones del planteamiento de los pendientes: la lista explícita de
  tramos de homocigosis (PP-8, enmienda de F1-IND-06 y F1-IND-07) y el
  donante indicado por receptor (PP-7, F1-LEC-10).
  **Corregida el 15 de noviembre de 2026** (versión 0.5.1) tras la revisión
  adversarial de la versión 0.5.0, con las decisiones del responsable de
  ese día; cada corrección lo dice en su requisito.
  **Corregida el 5 de diciembre de 2026** (entrega 14 del planteamiento de
  las peticiones del estudio de evaluación): F1-SSR-03 dice el abanico de
  linajes que hace el código (petición 13), y `slippage_lineages_per_locus`
  deja de contar los microsatélites fijados por lo suministrado. **Ampliada
  ese día** con F1-VER-10, la lista de microsatélites (peticiones 9 y 10),
  aprobada por el responsable el 05/12/2026.
  **Enmendada el 21 de diciembre de 2026** (entrega 15 de
  `design/planteamiento-cierre-version-1-0.1.md`, el «planteamiento del
  cierre») con las decisiones PC-2 a PC-4 del responsable de ese día:
  F1-SNV-09 y F1-SSR-05 (la deleción que acaba en el ancla y la inserción
  en el ancla), F1-LEC-01 (el aviso de cero parejas y el reparto de las
  parejas entre secuencias) y F1-VER-02 (lo que la regla de los registros
  que se anulan no cubre, aceptado).
  **Ampliada el 21 de diciembre de 2026** (entrega 16 del planteamiento
  del cierre, decisión PC-5) con la F por individuo sacada de una beta
  (F1-IND-06 y F1-IND-07), **aprobada por el responsable ese día**.
  **Corregida el 22 de diciembre de 2026** (entrega 17 del planteamiento
  del cierre) tras la revisión de cierre de la versión 1.0, con las
  decisiones del responsable de ese día: F1-SSR-05 (la inserción en la
  frontera de un tracto no decide), F1-EST-05 (límite
  aceptado del tartamudeo junto a un estructural), F1-EST-08 (redacción) y
  F1-LOT-03 (los escenarios obsoletos se apartan antes de borrarlos).
  **Cerrada para la versión 1.0** (`gps` 1.0.0): lo que cambie a partir de
  aquí es de una versión posterior.
  **Enmendada para la versión 2 el 24 de diciembre de 2026** (entrega 19 de
  `design/planteamiento-version-2-msprime-0.1.md`, con las decisiones del
  responsable de ese día): F1-SNV-07, la memoria de los loci fijados
  (V2-ESC-04 de `design/especificaciones-version-2-0.1.md`) y la retención
  del escritor de la verdad, acotada a los cambios que alteran la longitud.
  La salida no cambia.
- **Qué es:** lo que debe hacer el simulador reescrito en su primera función:
  genomas pequeños (menos de 1 Mb), muchos individuos y miles de escenarios con
  variantes distintas, para probar llamadores de variantes. Rápido.
- **Autoridad:** manda sobre los documentos archivados. Plan: sección 8 de
  `design/propuesta-replanteamiento-funcion-1-0.1.md`; decisiones: su tabla
  «Decisiones del responsable». Casos límite: `design/casos-limite-funcion-1-0.1.md`;
  cifras: `benchmarks/funcion-1/`.
- **Origen:** el *Origen* de cada requisito cita la especificación y las
  decisiones archivadas en `design/archivo/` o el código de la etiqueta
  `v0.2.0-alfa-f5`; lo citado vale en lo que no contradiga este documento.
- **Cómo leer un requisito:** `F1-XXX-nn (En)`: identificador y entrega que lo
  trae y añade su prueba o medida.

## 1. Vocabulario

- **SNV**: variante pequeña, SNP o *indel* de 1 a 49 pb (decisión D3).
- **Matriz**: lista de sitios SNV compartidos, cada uno con su frecuencia del
  alelo alternativo por población.
- **Copia**: cada uno de los juegos de cromosomas de un individuo (dos en un
  diploide). **Haplotipo**: la secuencia de una copia.
- **Microsatélite**: repetición en tándem de un motivo de 1 a 6 pb.
  **Estructural**: cambio de 50 pb o más propio de un individuo y una copia.
- **Escenario**: una ejecución con una configuración y una semilla; **lote**:
  muchos escenarios de una orden.

## 2. Referencia

- **F1-REF-01 (E1).** La referencia es **simulada** (por composición de bases,
  una o varias secuencias de longitud dada) o **suministrada** (un FASTA).
  *Origen:* REQ-REF-01 a 04. *Corrección de la revisión de cierre
  (13/11/2026):* las secuencias simuladas suman como mucho **10^8 bases**
  (cien veces el genoma de la función 1); más es un error de configuración.
  Antes, una longitud desmesurada abortaba al reservar la memoria.
  *Decisión del responsable (13/11/2026):* si la referencia, simulada o
  suministrada, suma **más de 10 Mb** (10 000 000 bases), `gps run` escribe
  un aviso en `stderr` con la longitud y el umbral, y simula igual; el aviso
  no cambia ningún byte de la salida ni de `scenario.json`, y exactamente
  en el umbral no hay aviso. No hay clave para cambiar el umbral. Motivo:
  el tiempo y el disco crecen en proporción a la longitud; medido con 8
  hilos y lecturas a 30× sobre R1 (1 Mb, 100 individuos: 24 s y 2,2 GB),
  10 Mb tardan 3 min 54 s y ocupan 22 GB, mientras la memoria apenas crece
  (de 33 a 213 MB).
- **F1-REF-02 (E1).** El FASTA admite A, C, G, T y N en mayúscula o
  minúscula; se lee en mayúsculas y la N se conserva, nunca se sustituye. Otro
  carácter se rechaza diciendo secuencia y posición. *Origen:* REQ-REF-14;
  DTC-032. Los finales de línea pueden ser LF o CRLF; un fichero con
  finales solo CR, o que empieza con una marca de orden de bytes, se
  rechaza con un mensaje que lo dice (*desde la versión 0.5.1*, tras la
  revisión de la versión 0.5.0; caso límite 136: antes se rechazaba con
  «la secuencia está vacía» y «bases antes de la primera cabecera»).
- **F1-REF-03 (E1).** La referencia se publica siempre como `reference.fa`.
- **F1-REF-04 (E2).** En una referencia simulada se pueden **plantar
  microsatélites al azar** desde una tabla de motivos con densidad por Mb y
  copias extra medias, con 10 pb de margen entre tractos. *Origen:*
  REQ-CONF-144; DTC-108.

## 3. SNV compartidos (SNP e *indels* pequeños)

- **F1-SNV-01 (E1).** La matriz se **genera**: número exacto o Poisson de
  sitios, posiciones uniformes o por regiones con peso, perfil de
  sustituciones y modelo de frecuencias (uniforme entre dos cotas, espectro por
  tramos o las aproximaciones humanas de `resources/f2_2_6/`). *Origen:*
  REQ-IND-60 a 71; DTC-052, DTC-068.
- **F1-SNV-02 (E1).** La matriz generada incluye *indels* de 1 a 49 pb con
  número propio, fracción de inserciones y longitud geométrica; se generan ya
  normalizados a la izquierda. *Origen:* DTC-106.
- **F1-SNV-03 (E1).** En la matriz generada, la última base de una secuencia
  (y una que no sea A, C, G o T) nunca es ancla de un *indel*. La longitud de
  una deleción se sortea solo entre las que dejan una base detrás, no borran
  una N y la dejan alineada a la izquierda; si ninguna cumple, el *indel* es
  una inserción. Desde E2, tampoco se ancla un *indel* en un tracto ni en la
  base anterior, ni una deleción alcanza el tracto siguiente. *Origen:*
  REQ-IND-40/41; DTC-106; `src/population_snvs.rs:4564,4610` de la etiqueta.
- **F1-SNV-04 (E1).** Dos sitios cuyos alelos de referencia (con su ancla)
  comparten alguna base forman un **locus compuesto**: una copia lleva como
  mucho uno de sus alelos y las frecuencias del locus no suman más de 1 (en la
  matriz generada se reparten «por el resto»). *Origen:* REQ-IND-60/61;
  DTC-105.
- **F1-SNV-05 (E1).** **Suministrada, forma 1:** sitios con frecuencia en el TSV
  `contig, position, ref, alt, population_id, alt_af` (base 1). Una fila sin
  normalizar se rechaza mostrando su forma normalizada. *Origen:* REQ-IND-60.
  **La primera base de una secuencia** (*corregido tras la revisión de la
  versión 0.5.0*, caso límite 128): delante de ella no hay adonde alinear,
  así que un *indel* anclado ahí está normalizado aunque repita la base
  (`1 AA>A` y `1 A>AA` sobre `AAAAC…`, como los deja `bcftools norm` y los
  escribe la verdad), y es la forma normal que se muestra para los de la
  misma tirada (`3 AA>A` → `1 AA>A`). Hasta la versión 0.5.0 se rechazaban
  con «no deja una base de anclaje delante», que solo es cierto si esa
  primera base es una N. Vale para las tres entradas que exigen filas
  normalizadas (esta, la forma 1 bis y la forma 3). La matriz generada sigue
  sin sortear esas deleciones (F1-SNV-03).
- **F1-SNV-06 (E4).** Forma 1 bis: los mismos sitios en un VCF (`INFO/AF`).
  *Propuesto por el implementador de E4 y aceptado por el responsable el
  9/11/2026:* `[snvs] vcf = …`, que excluye `tsv`; texto o BGZF. `INFO/AF`
  (`Number=A`) vale para todas las poblaciones salvo las que lleven
  `INFO/AF_<población>`; sin ninguno de los dos para una población, el
  registro se rechaza. Cada `ALT` se recorta (primero el sufijo común y
  después el prefijo, sin perder el ancla, como `bcftools norm`) y se juzga
  como una fila del TSV (F1-SNV-05); un sitio repetido entre registros se
  rechaza. Las columnas de genotipos no se leen; un `ALT` `.` no aporta
  nada; alelos simbólicos, `*` y rupturas se rechazan.
- **F1-SNV-07 (E4).** Forma 2: un VCF con genotipos faseados por individuo,
  cuyos haplotipos se toman tal cual. *Propuesto por el implementador de E4
  y aceptado por el responsable el 9/11/2026:* `[snvs] genotypes = …`,
  texto o BGZF. Cada `GT` lleva tantos alelos como la ploidía, separados
  por `|`; un homocigoto con `/` vale; un heterocigoto sin fase o un alelo
  `.` se rechazan. El registro no tiene que estar normalizado: la verdad del
  propio programa lleva microsatélites con ancla y tracto entero. `REF` es de
  A/C/G/T e igual a la referencia; `INFO`, `FILTER` y `QUAL` no se leen.
  Un `ALT` igual a `REF` se rechaza, como en las demás formas (*corregido
  tras la revisión de la versión 0.5.0*; antes entraba y contaba como copia
  nula). **Una N de ancla** (*decidido por el responsable el 15/11/2026*,
  opción (a) del hallazgo M1 de la revisión de la versión 0.5.0; caso
  límite 129): la primera base de `REF` puede ser una N si coincide con la
  referencia y todos los `ALT` empiezan por esa misma N, porque entonces
  solo es la base de anclaje común y no cambia en ningún alelo. Es lo que
  escribe la verdad cuando alinea a la izquierda, como `bcftools norm`, un
  *indel* de una tirada que empieza justo detrás de una N (el genotipo
  `3 AA>A` sobre `GNAATCG…` sale `2 NA>N`), y sin esta regla esa verdad no
  se podía releer. La verdad no cambia. Una N que algún `ALT` cambia (un
  SNP sobre ella, `NA>CA`, o su deleción, `NA>A`), en otra base de `REF`, o
  sin ningún `ALT`, se sigue rechazando; las formas que exigen filas
  normalizadas (1, 1 bis y 3) no admiten ninguna N. La
  endogamia F de una población solo actúa en lo generado y en el
  deslizamiento. En memoria (*enmendado para la versión 2 el 24/12/2026*,
  V2-ESC-04): el VCF se lee en flujo y lo fijado se reúne secuencia a
  secuencia; cada locus fijado guarda el alelo de cada copia empaquetado
  (un bit por copia si es bialélico), más lo que retiene el escritor de la
  verdad (punto siguiente). La versión 1.0 leía el fichero entero y
  guardaba un byte por copia y locus fijado.
  **Escritura de la verdad con la forma 2** (*decidido por el responsable el
  14/11/2026*, PP-2 (b) del planteamiento de los pendientes). Dos cambios sin
  normalizar de una misma copia en loci distintos pueden alinearse juntos más
  a la izquierda que cada uno por separado: con la referencia `GACCTG…`,
  `2 A>C` y `3 CC>C` en una copia equivalen a `1 GA>G`, a la izquierda de
  donde se alinea cada uno (la posición 2). Si otra copia lleva un registro
  en ese tramo (`1 G>T`), ese registro ya estaba escrito cuando llega el
  fundido, y hasta la entrega 9 el programa se
  detenía con «defecto interno» sin escribir nada, aunque la entrada cumple
  este requisito y F1-SNV-09 (caso límite 105). Desde la entrega 9, mientras
  quede por delante, en la misma secuencia, algún locus fijado con cambios de
  la forma 2 (o de la forma 3, ver más abajo), el escritor de la verdad no escribe ningún registro de esa
  secuencia: los retiene en memoria hasta pasar el último de esos loci, y
  después sigue como siempre. **Acotado para la versión 2** (*decidido por
  el responsable el 24/12/2026*, entrega 19): solo cuentan los cambios que
  alteran la longitud (`REF` y `ALT` de longitudes distintas), porque solo
  esos se alinean a la izquierda; un cambio de igual longitud nunca empieza
  antes de su posición. Comprobado por el agente raíz ese día: las
  búsquedas adversariales del escritor fallan sin retención y pasan con la
  retención acotada; los casos límite 105 y 115 necesitan un *indel*, y el
  114 lo resuelve el alcance de los pendientes del escritor, no esta
  retención. Con fundadores solo de SNP (hasta la entrega 22 de la versión
  2) no se retiene nada. Lo que antes se escribía sale con los mismos
  bytes (retrasar la escritura no cambia los registros); lo que antes se
  detenía se escribe bien. Precio: con la forma 2, la memoria de los
  registros de cada secuencia hasta su último cambio suministrado que
  altera la longitud. La
  comprobación de «defecto interno» se conserva como última red.
  **Con microsatélites** (*corregido tras la revisión de la entrega 9*;
  caso límite 114; pasaba ya en 0.3.0). Un registro con microsatélite no se
  normaliza (F1-VER-02) y, si se funde con un locus pendiente, empieza donde
  empieza el tramo en bruto de ese locus: con un genotipo de la forma 2 con
  bases de contexto (`24 TCT>TCC`, cuyo `REF` entra en el tracto) o con un
  locus compuesto de la forma 3, que se reescribe en cada copia sobre todo
  su tramo, ese inicio queda a la izquierda del registro normalizado y del
  final de otro ya escrito, y el programa se detenía con «defecto interno».
  Desde la entrega 9 tampoco se escribe un registro que acabe después del
  inicio en bruto de un locus pendiente que va detrás o del que llega,
  mientras pueda llegar algo más a su secuencia. Como la retención de la
  forma 2, no cambia ningún byte de lo que antes se escribía.
  **También la forma 3** (*decidido por el responsable el 14/11/2026*,
  hallado en la búsqueda larga de la revisión de la entrega 9; caso límite
  115). Dos cambios de la forma 3 de una copia en el mismo locus, una
  inserción y una deleción en la misma ancla (`10 GGGC>G` y `10 G>GGC`), se
  combinan en una deleción de una `G` sin normalizar, aunque cada uno venga
  normalizado; con un SNP de la copia en otro locus (`5 A>G`, que alarga la
  tirada) se alinean juntos a la izquierda de los dos (`4 GA>G`), y si otra
  copia lleva un registro ahí (`4 G>A`), `gps run` se detenía con «defecto
  interno», también en 0.3.0. Desde la entrega 9 los loci de la forma 3 se
  retienen igual que los de la forma 2: mientras quede por delante en la
  secuencia algún locus con cambios de las formas 2 o 3, no se escribe nada
  de ella. Lo que antes se escribía sale con los mismos bytes; el precio es
  la memoria también con la forma 3.
  **Decidido por el responsable el 9/11/2026:**
  - **(D1) Muestras.** Los individuos de la configuración se buscan en el
    VCF por su nombre, en cualquier orden (las columnas de la verdad siguen
    la configuración). Las muestras del VCF que no son individuos del
    escenario se ignoran, y `scenario.json` anota cuántas y cuáles
    (`counts.supplied.genotype_samples_ignored` e `…_ids`). Un individuo
    configurado que falte en el VCF es un error.
  - **(D4) Tamaño.** La forma 2 admite cambios de 50 pb o más: no se le
    aplica la frontera de 49/50 de la forma 3 (un registro fundido de la
    verdad puede sumar dos deleciones de una copia). Hasta la entrega 6 esos
    cambios no reciben tratamiento de estructural: se aplican como un SNV
    más y salen en la verdad con secuencia explícita. Desde E6 sigue igual:
    ver F1-EST-06 (releer una verdad con estructurales).
- **F1-SNV-08 (E4).** Forma 3: cambios por individuo y copia, sin tope.
  *Propuesto por el implementador de E4 y aceptado por el responsable el
  9/11/2026:* `[snvs] changes = …`, TSV `individual, copy, contig, position,
  ref, alt` con `copy` de 1 a la ploidía y `position` base 1 **en
  coordenadas de la referencia**, como la verdad, aunque la copia lleve
  antes una inserción (caso límite 12; el programa viejo usaba coordenadas
  vigentes para los *indels* y se equivocaba al compararlas con los
  tractos). Cada cambio se juzga como una fila del TSV de la forma 1:
  normalizado y de 1 a 49 pb (caso límite 11). Se combina con la forma 2:
  los cambios de una copia se suman a sus haplotipos. **Una deleción
  anclada en una base que otra deleción de la misma copia ya borró se funde
  con ella** (`25 ATG>A` y `27 GC>G` borran juntas las bases 26 a 28); no
  choca con D2, porque las dos están normalizadas y su posición no es
  ambigua.
- **F1-SNV-09 (E4).** Lo suministrado fija sus sitios; lo generado rellena el
  resto sin pisarlos. *Propuesto por el implementador de E4 y aceptado por
  el responsable el 9/11/2026:* sitios de formas distintas (1 o 1 bis frente
  a 2 o 3) que comparten una base se rechazan nombrando los dos y sus
  ficheros. Los cambios de las formas 2 y 3 que comparten bases (de una
  copia o de varias) forman un locus en el que cada copia lleva el tramo con
  **todos** sus cambios aplicados: si se anulan, la copia es la referencia
  (caso límite 19); si dos de una copia se pisan o se repiten, se rechaza
  nombrando el fichero y la línea de cada uno. Lo generado no toca lo
  suministrado ni, si lo tocan genotipos suministrados, un microsatélite y
  la base de cada lado. **Con microsatélites** (F1-SSR-05): un tracto que
  solo tocan genotipos suministrados y en el que caben toma sus alelos de
  las copias, sin deslizamiento; si no caben o lo toca además un sitio
  sorteado, se retira (cada cambio suministrado se juzga además por
  separado, como un sitio de la forma 1; F1-SSR-05). Los tractos que nada suministrado toca deslizan como
  siempre (con `mean_steps = 0` quedan como en la referencia, que es lo que
  pide la ida y vuelta de una verdad). **Decidido por el responsable el
  9/11/2026:**
  - **(D2) Cambios de una copia que se solapan.** En la forma 2, y al
    combinarla con la 3, dos cambios de una misma copia cuyos `REF` se
    solapan se rechazan con mensaje claro, salvo que la posición de los dos
    no sea ambigua: recortar primero el prefijo común y recortar primero el
    sufijo común dan la misma ventana (`G(CA)×10>G(CA)×11` es ambiguo: la
    `CA` puede ir tras la `G` o al final; combinarlo con un SNP de la copia
    dentro de su `REF` dependería de una convención arbitraria, y `bcftools
    consensus` lo rechaza). Siguen valiendo los casos de la forma 3, cuyos
    cambios normalizados nunca son ambiguos: un SNP en el ancla de su
    inserción, una inserción y una deleción que se anulan, y la deleción
    anclada en una base ya borrada.
  - **(D3) Tracto fijado con más de 256 alelos.** Se retira, como lo que no
    cabe, en vez de abortar; los cambios siguen en la matriz con el alelo de
    cada copia.

## 4. Individuos, poblaciones y endogamia

- **F1-IND-01 (E1).** N individuos en una o varias poblaciones, cada una con sus
  frecuencias en la matriz. Una sola ploidía para todo el escenario: 2 por
  omisión, configurable de 1 a 10. *Origen:* REQ-DIR-01/02;
  REQ-IND-01/04/07/08. *Corrección de la revisión de cierre (13/11/2026):*
  como mucho **100 000 individuos** por escenario (cien veces R2), sumadas
  las poblaciones; más es un error de configuración. Antes, un `size`
  desmesurado abortaba o daba un pánico al construir los nombres.
  *Decisión del responsable (13/11/2026):* con **más de 1000 individuos**,
  sumadas las poblaciones, `gps run` escribe un aviso en `stderr` con el
  número y el umbral, y simula igual; el aviso no cambia ningún byte de la
  salida ni de `scenario.json`, y exactamente en el umbral (R2) no hay
  aviso. No hay clave para cambiar el umbral. Motivo: el tiempo y el disco
  crecen en proporción a los individuos; medido con 8 hilos y lecturas a
  30× sobre R1, 1000 individuos tardan 3 min 55 s y ocupan 22 GB, y 10 000,
  unos 70 minutos y unos 220 GB (extrapolado de una medida a 3×), con
  72 MB de memoria.
- **F1-IND-02 (E1).** Genotipos por locus en equilibrio de Hardy-Weinberg
  (multinomial) o, solo en diploides, con un coeficiente de endogamia F por
  población, cada locus independiente. *Origen:* DTC-028.
- **F1-IND-03 (E2).** F también en los microsatélites. *Origen:* DTC-100.
- **F1-IND-04 (E7).** F **por individuo**, fija o sorteada de una distribución.
- **F1-IND-05 (E7).** **Tramos de homocigosis** por individuo, de longitud
  configurable: dentro del tramo la segunda copia copia a la primera.
- **F1-IND-06 (E7). Forma de la endogamia por individuo.** *Decidido por el
  responsable el 12/11/2026* (planteamiento en
  `design/planteamiento-entrega-7-0.1.md`, decisiones E7-6 a E7-10):
  - La F del individuo **sustituye** a la de su población, que queda como
    valor por omisión. Se da fija o uniforme entre dos valores, con la misma
    forma que las frecuencias, o, desde la 0.9.0, de una beta con su media y
    su desviación (F1-IND-07). Solo en diploides. `scenario.json` anota la F
    usada por cada individuo.
  - Los tramos de homocigosis son **independientes de F**. Sección `[roh]`
    (solo diploides): número de tramos por individuo con recuento de
    Poisson, longitud uniforme entre un mínimo y un máximo, posición al azar
    donde quepa entero; los que se solapan se funden; lo que no cabe se
    cuenta y no falla; se publica la fracción del genoma en tramos.
  - Dentro de un tramo se copia de la copia 1 a la 2 lo **heredado**: las
    variantes sorteadas de la matriz y el alelo de los microsatélites, cuando
    su registro cae entero dentro. Se sortea como sin tramo y luego se
    sobrescribe, de modo que activar los tramos no cambia nada fuera. No se
    tocan lo suministrado, las variantes privadas ni los estructurales
    (mutaciones posteriores al antepasado común).
  - Sin lista explícita de tramos por ahora. *Enmendado por el responsable
    el 14/11/2026* (PP-8 (b) del planteamiento de los pendientes, sección
    2.9; entrega 11): además de los sorteados, una **lista explícita** de
    tramos por individuo, que se suma a lo sorteado y se funde con ello
    (F1-IND-07, «Lista explícita»).
- **F1-IND-07 (E7). Detalles de la endogamia por individuo.** *Propuesto
  por el implementador de E7 y aceptado por el responsable el 12/11/2026* (cada punto con su
  alternativa):
  - **F por individuo:** en `[[populations]]`, `individual_inbreeding = {
    model = "uniform", min, max }` con `0 ≤ min ≤ max ≤ 1`; con `min = max`,
    esa F exacta, sin sorteo (la uniforme nunca devuelve su cota alta). Se
    sortea de un flujo por individuo (ámbito `inbreeding`). `scenario.json`
    anota `individuals[].inbreeding` solo si alguna población la da (sin
    ella, el documento sale idéntico al de antes y la F de cada población
    está en los parámetros). *Alternativas:* un número para la fija; anotar
    siempre la F de cada individuo.
  - **F por individuo con una beta** (desde la 0.9.0; entrega 16 del
    planteamiento del cierre, decisión PC-5; **texto aprobado por el
    responsable el 21/12/2026**). Responde a la
    petición del estudio de evaluación del 09/12/2026: una F por individuo
    que no sea uniforme. `individual_inbreeding = { model = "beta", mean,
    sd }`: la F de cada individuo sale de una beta con esa media y esa
    desviación típica. Sustituye a la `inbreeding` de la población, como la
    uniforme.
    - **Límites:** `0 < mean < 1`, `sd ≥ 0` y `sd² < mean × (1 − mean)`;
      fuera de ellos, error de configuración que nombra la población y la
      condición que falla. Los extremos quedan fuera porque ahí no hay
      beta: con `mean` 0 o 1 la F es fija (se escribe con la uniforme y
      `min = max`), y con `sd² = mean × (1 − mean)` sería una moneda que da
      0 o 1. Con `sd = 0`, la F es `mean` exacta, sin sorteo y sin gastar
      azar, como la uniforme con `min = max`. Las claves de un modelo no
      valen en el otro (`min` o `max` con `beta`; `mean` o `sd` con
      `uniform`) y la falta de una da error; los dos mensajes nombran la
      clave.
    - **Paso a los parámetros de la beta:** `ν = mean × (1 − mean) / sd² −
      1`, `α = mean × ν`, `β = (1 − mean) × ν`. Con ellos, la media y la
      desviación de la beta son exactamente las pedidas. Ejemplo: `mean =
      0.1` y `sd = 0.05` dan `ν = 35`, `α = 3.5` y `β = 31.5`.
    - **Sorteo:** algoritmo de Cheng (1978), en su variante BB si `α` y `β`
      pasan de 1 y BC si no, del flujo del individuo (ámbito `inbreeding`,
      el mismo de la uniforme), con `exp` y `log` de `libm`, como los demás
      sorteos: reproducible entre plataformas y sin dependencias nuevas.
      Cuántos números aleatorios gasta depende de los rechazos, pero el
      flujo es del individuo: no mueve el azar de nadie más. La F sorteada
      está siempre en `[0, 1]` y nunca es `NaN`; con `α` o `β` muy pequeños
      (desviación cerca de su máximo) puede salir 0 o 1 exactos, que son F
      válidas. **Desviaciones diminutas** (revisión de la entrega 16,
      21/12/2026): por debajo de `sd ≈ 10⁻⁸`, `α` y `β` pasan de unos 10¹⁵
      y la prueba de aceptación de la variante BB pierde precisión: la
      desviación realizada puede pasar de la pedida hasta un 28 % (sin
      `NaN`, siempre en `[0, 1]` y terminando). Si `sd` es tan pequeña que
      `α + β` no cabe en un `f64` (por debajo de unos 10⁻¹⁵⁴), la F es
      `mean` sin sorteo, como con `sd = 0`. A esas escalas la F varía en la
      novena cifra o más allá, sin efecto práctico. `sd = -0.0` vale como
      `0` y se anota como `0`.
    - **`scenario.json`:** los parámetros anotan
      `individual_inbreeding = {"model": "beta", "mean": …, "sd": …}`, e
      `individuals[].inbreeding` la F sorteada de cada individuo, como con
      la uniforme.
    - **La uniforme no cambia:** con ella, la salida es la de la 0.8.0 byte
      a byte, salvo la versión.
    - *Alternativas:* dar `α` y `β` directamente (el estudio piensa en
      media y desviación); una lista explícita de F por individuo (no
      pedida); sortear la beta con dos gammas (Marsaglia y Tsang), que
      necesita además un sorteo normal que el programa no tiene.
  - **`[roh]`:** `mean` (media de Poisson de tramos por individuo en todo su
    genoma), `min_length` y `max_length` (pb, obligatorias: no hay una
    longitud por omisión que sirva a genomas de 10 kb y de 1 Mb). La
    posición es uniforme entre todos los inicios posibles de todas las
    secuencias en las que el tramo cabe entero; si no cabe en ninguna, se
    cuenta y no se vuelve a sortear. Los tramos que se solapan **o se
    tocan** se funden. Flujo por individuo (ámbito `roh`). *Alternativas:*
    longitudes por omisión (por ejemplo, de 10 a 100 kb); media por Mb.
  - **Registro de un locus para el tramo:** el de la matriz, la unión de los
    `REF` con ancla de sus sitios; el de un microsatélite, su base de
    anclaje y el tracto. Un locus que se funde en la verdad con otro (un SNP
    en el ancla de un microsatélite) se juzga por separado. Como el locus
    cuenta todos sus sitios, también los que ninguna copia lleva, y su
    ancla, en los bordes de un tramo publicado puede verse un registro
    heterocigoto (lo avisa la guía; revisión de la versión 0.5.0, caso
    límite 130).
  - **`scenario.json`:** `counts.roh` (`drawn`, `not_placed`,
    `runs_after_merging`, `genome_fraction_mean`) e `individuals[].roh`
    (`runs` con secuencia, inicio base 1 y fin de cada tramo, `bases` y
    `genome_fraction`), solo con `[roh]`. Publicar los tramos permite usarlos
    como verdad.
  - **Lista explícita** (*decidido por el responsable el 14/11/2026*, PP-8
    (b); entrega 11). Sirve para poner un tramo concreto en un individuo
    concreto, por ejemplo para probar un detector de tramos con verdad
    conocida.
    - **Configuración:** `list = "tramos.tsv"` en `[roh]`, con la ruta
      relativa al TOML, como la lista de estructurales. Con la lista,
      `mean`, `min_length` y `max_length` son opcionales: las tres o
      ninguna; sin ellas no se sortea nada y el flujo `roh` no se usa. Sin
      la lista siguen obligatorias. `[roh]` sin lista y sin las tres es un
      error de configuración. Solo en diploides, como siempre: en otra
      ploidía `[roh]` es un error de configuración antes de leer la lista.
    - **Fichero:** TSV con la cabecera `individual  sequence  start  end`
      (tabuladores) en la primera línea, obligatoria como en la lista de
      estructurales, y una fila por tramo: identificador del individuo,
      secuencia de la referencia, inicio y fin en **base 1, cerrado** (el
      tramo `[start, end]` incluye las dos bases). Las líneas vacías se
      saltan. Hace falta `1 ≤ start ≤ end ≤` longitud de la secuencia. Son
      errores, con la ruta del fichero y el número de línea, sin salida: la
      cabecera distinta, un número de columnas distinto de cuatro, un
      individuo que no está en la configuración, una secuencia que no está
      en la referencia, un número que no se lee y un tramo fuera de su
      secuencia (`start` 0, `start > end` o `end` mayor que su longitud).
      Un individuo puede tener varias filas, y los tramos repetidos o que
      se solapan valen.
    - **Fusión:** el tramo `[start, end]` en base 1 es `[start − 1, end)`
      en base 0 semiabierto. Los tramos de la lista se suman a los
      sorteados del individuo y se funden con ellos, con la misma regla:
      los que se solapan **o se tocan**, en uno. Todo lo demás (qué se
      copia dentro de un tramo, el registro de cada locus, la fracción del
      genoma) es lo de los sorteados, sobre la unión.
    - **Azar:** el flujo `roh` de cada individuo no cambia: con la lista y
      las tres claves, los sorteados son los mismos que sin la lista.
    - **`scenario.json`:** los tramos de cada individuo, ya fundidos con los
      sorteados, en `individuals[].roh` como siempre. En `counts.roh`, la
      clave `listed` con el número de filas de la lista (antes de fundir),
      **aparte** de `drawn`, que sigue contando solo los sorteados; solo con
      lista. *Decidido por el responsable el 14/11/2026* (recomendación del
      implementador): en `parameters.roh`, la clave `list` con el nombre
      del fichero, solo con lista (sin ella, `parameters` no cambia); y sin
      sorteo, `poisson_mean_per_individual`, `min_length` y `max_length` a
      `null`, como las clases de estructural que no se piden.
      *Alternativa descartada:* sin sorteo, omitir esas tres claves.

## 5. Microsatélites

- **F1-SSR-01 (E2; detector de `pvc` desde E2b).** Los microsatélites se
  **detectan** sobre la referencia final (simulada, con o sin plantado, o
  suministrada) con el algoritmo de `pvc repeat-catalog`
  (`~/devel/join_per_sample_vcfs/src/tandem_repeat.rs`): comparación de cada
  base con la de un motivo atrás, segmentos de puntuación máxima (acierto +2,
  fallo −7), corte donde cambia el motivo, y pureza mínima 0,8 medida en fase
  fija; motivo de 1 a 6 pb, mínimo de copias por longitud de motivo
  `[8, 6, 6, 6, 5, 4]` y tope de 200 unidades, configurables. Una interrupción
  por sustitución queda dentro del tracto; una por inserción desplaza la fase,
  baja la pureza y el tramo deja de ser microsatélite, como en el llamador de
  `pvc`. Dos microsatélites a menos de 15 pb **no** se agrupan en un registro
  (`pvc` sí lo hace; los comparadores de haplotipos resuelven la diferencia).
  Decidido por el responsable el 9/11/2026. **Tractos que se pisan**
  (decidido el 9/11/2026): se acepta primero el de más bases en fase con su
  motivo; el otro se recorta en como mucho una copia de su motivo y se
  vuelve a juzgar; si así deja de pasar, se recorta en su lugar el aceptado
  en como mucho una copia del suyo y, si pasan los dos, se quedan ambos sin
  solaparse (`A×8` seguido de `(AT)×7` que empieza en su última `A` da los
  dos); si no, se queda solo el aceptado. Tampoco se agrupan. *Origen:*
  REQ-REF-38; DTC-103.
  **Hasta E2b** solo se detectaban tractos puros (en 960 kb de tomate, 8 de
  335 loci de `pvc` salían partidos).
- **F1-SSR-02 (E2).** Un tracto necesita una base A, C, G o T a cada lado
  (nunca una N ni el borde de la secuencia). *Origen:* DTC-103.
  **Una N corta la repetición** (decidido por el responsable el 13/11/2026,
  tras la revisión de cierre): un tracto nunca lleva una N dentro. La
  detección se hace por separado en cada tramo de la secuencia sin N, y lo
  que queda a cada lado de la N se juzga como un tracto por su cuenta, con
  las reglas de siempre: puede ser microsatélite o no (si llega hasta la N,
  le falta el flanco). Antes, como en `pvc`, una N valía como un fallo
  más (−7) y podía quedar dentro si lo de alrededor la compensaba; el
  registro salía con la N en `REF` y en cada `ALT`, y esa verdad no se podía
  releer como genotipos (F1-SNV-07 exige `REF` de A/C/G/T, que no cambia).
  Solo cambia la salida con referencias que tengan una N dentro de una
  repetición o pegada a ella; la simulada no lleva N. Desde el 15/11/2026
  (F1-SNV-07, «una N de ancla») la lectura de genotipos admite una N como
  primera base de `REF` que todos los `ALT` conservan; esta regla no cambia
  por ello: una N dentro del tracto seguiría sin poder releerse, porque no
  sería la primera base.
- **F1-SSR-03 (E2).** Los alelos de cada locus salen por **deslizamiento
  escalonado**: un **abanico** de tantos linajes como copias haplotípicas
  tiene el escenario (individuos de todas las poblaciones por la ploidía),
  cada uno desde el alelo de la referencia con un número de pasos de
  Poisson, cada paso de una unidad, con sesgo de expansión; en el borde
  (una unidad o el tope) el linaje se detiene. Cada copia toma su alelo del
  abanico, sorteado **con reemplazo** en proporción a los linajes que acaban
  en cada alelo (con la endogamia como en cualquier locus, F1-IND-03); el
  abanico es uno por locus para todas las poblaciones. Dos copias pueden
  compartir linaje. *Corregido el 05/12/2026* (petición 13 del estudio de
  evaluación, PE-14 (1); documenta lo que el código hace desde E2, no
  cambia nada): decía «un linaje por copia», que da a cada copia el suyo.
  Con el abanico, el cambio de cada copia mirada sola sigue la misma
  distribución, pero las copias de un locus no son independientes y hay más
  loci sin ningún cambio: con un diploide solo y sin endogamia,
  `p² + p(1 − p)/2` en vez de `p²`, con `p` la probabilidad de que un
  linaje acabe sin cambio neto.
  **`counts.microsatellites.slippage_lineages_per_locus`** son los linajes
  del abanico de cada microsatélite que desliza, las copias haplotípicas
  del escenario; 0 si ninguno desliza (sin microsatélites, o todos con los
  alelos fijados por lo suministrado con genotipos por copia, F1-SSR-05,
  que no tienen abanico). *Definido y corregido el 05/12/2026* (decisión
  del responsable, entrega 14): hasta la 0.6.0 se dividían los linajes de
  los abanicos entre todos los microsatélites, también los fijados, y con
  alguno fijado la cifra salía de menos (2 en vez de 4 con dos individuos
  diploides, un tracto fijado y otro que desliza; caso límite 146). En un
  tracto con interrupciones, las unidades
  se añaden o quitan en su **tirada pura más larga** (la de la izquierda si
  empatan), y `RUC` es la longitud del alelo entre la del motivo, decimal si
  no es entera (decidido el 9/11/2026). *Origen:* REQ-IND-66/67; DTC-094, DTC-095.
  **Cómo se cuentan las unidades de una tirada** (*precisión del
  04/12/2026*, petición 8 del estudio de evaluación; documenta lo que el
  código hace, no decide nada nuevo): **en cualquier rotación del motivo**.
  Una tirada empieza donde empieza una rotación del motivo y sigue mientras
  cada base repite la de un periodo antes; sus unidades son las completas
  que caben en ella. En un tracto de `AC`, `CACACACA` son 4 unidades; en
  `(AC)×20 GC (AC)×20 AT (AC)×5` la tirada más larga es la central,
  `C(AC)×20A`, de 21 (contadas solo en fase serían 20, 20 y 5, y ganaría la
  de la izquierda). Ganar una unidad repite la que empieza la tirada. La
  misma regla vale para el tartamudeo (F1-LEC-05): los dos usan
  `stutter::longest_run`. Caso límite 140.
- **F1-SSR-04 (E2).** El azar de cada locus depende de su identidad, no de su
  orden: añadir un locus no cambia los demás. *Origen:* DTC-096.
- **F1-SSR-05 (E2).** Un SNV de la matriz que toca un tracto y cabe en él se
  absorbe como un alelo más del microsatélite; lo que no cabe retira el tracto.
  *Origen:* REQ-IND-70; DTC-105.
  **Con genotipos por copia, cada cambio cuenta** (*decidido por el
  responsable el 21/12/2026*, PC-2 del planteamiento del cierre; caso límite
  147). Con las formas 2 y 3 el locus suministrado lleva, en cada copia, el
  alelo con todos sus cambios aplicados (F1-SNV-09), y el tracto se juzga
  frente a esos alelos **y frente a cada cambio tal como se escribió**,
  como los sitios de la forma 1: si alguno toca el tracto y otro del locus
  no cabe o queda fuera, el tracto se retira. **Una inserción en la
  frontera, ambigua, no decide**: la que, recortada empezando por el
  principio, cae justo delante de la primera base del tracto y, alineada a
  la izquierda, delante del ancla (una tirada de bases iguales que sigue en
  el tracto). Pasa con el alelo de una copia o con un registro de la forma
  2 sin normalizar. Deciden los demás sitios y cambios escritos del locus:
  si ninguno toca el tracto, no se toca; si caben, se absorbe, como con
  frecuencias (*corregido tras la revisión de cierre de la 1.0*, hallazgo
  M1 del área A1: hasta la 0.9.0, con `26 TCACC>T` en una copia y
  `28 A>ACCC` en otra delante de un `(CT)×9` en 31-48, las formas 2 y 3
  retiraban el tracto y la forma 1 lo dejaba deslizar; caso límite 155).
  Solo esa inserción: cualquier otro cambio o alelo se mide como se aplica,
  porque lo que no toca el tracto se aplica aparte y no puede pisarlo (una
  deleción de una base de la tirada, alineada a la izquierda, caería en el
  ancla, y aplicada pisaría el tracto); una inserción en la frontera va
  delante del alelo del tracto y no lo pisa. El caso que lo pidió: una
  copia con una deleción que acaba en el ancla del tracto (`201 GTCTGTC>G`,
  que borra la base 207, el ancla) y una inserción en ese ancla
  (`207 C>CAG`), delante de un `(AG)×12` en 208-231. El alelo de la copia
  (`[202, 207] → AG`) sustituye bases de fuera y, mirado solo, no toca el
  tracto, así que hasta la 0.7.0 las formas 2 y 3 lo dejaban como locus y
  deslizaba, con el registro fundido con la deleción; con frecuencias
  (forma 1) los dos sitios forman un locus compuesto que toca el tracto sin
  caber y lo retiraban. Desde la 0.8.0 se retira en las tres formas, que es
  la regla general («lo que no cabe retira el tracto»). Lo mismo con un SNP
  en el ancla y una inserción en el ancla de una copia. Los haplotipos con
  lo suministrado no cambian: el tracto retirado ya no desliza (con
  `mean_steps = 0`, el de la ida y vuelta de una verdad, cada copia sale
  igual que antes) y los cambios siguen en la matriz con el alelo de cada
  copia. Un solo registro de la forma 2 que lleve los dos cambios
  (`201 GTCTGTC>GAG`) no se puede descomponer y se juzga como un cambio:
  no toca el tracto. *Alternativa descartada:* dejar el tracto como locus
  en las tres formas (absorber la inserción): con frecuencias, la deleción
  queda fuera del tracto y el locus compuesto no cabe.
  **Límite aceptado: los cambios que se anulan** (*decidido por el
  responsable el 21/12/2026*, tras la revisión de la entrega 15). Los
  cambios de una copia que se anulan entre sí la dejan como la referencia
  (caso límite 19) y no forman locus por sí solos; se juzgan con el tracto
  solo si otra copia deja un locus en esas bases. Por eso añadir un cambio
  en otra copia puede retirar un tracto que sin él quedaba como locus: con
  `86 A>ATCTC` y `86 ATCTC>A` en una copia, delante de un `(CT)×6` en
  88-99, el tracto queda como locus y desliza; si otra copia lleva además
  `89 T>G`, se retira. Con frecuencias (forma 1) se retira siempre. La
  verdad es correcta en los dos casos. *Alternativa descartada:* juzgar
  también los grupos de cambios que no dejan locus, que tocaría el código
  de más riesgo por un caso rebuscado.
- **F1-SSR-06 (E2).** En el VCF, cada microsatélite es un registro multialélico
  con alelos explícitos (nunca simbólicos), base de anclaje y tracto entero
  (F1-VER-02), y `RUS`, `RUL`, `RUC` y `RB` por alelo, que no cuentan la base
  de anclaje. *Origen:* REQ-VER-20; DTC-064 (nota del 04/11/2026).

## 6. Estructurales por individuo

- **F1-EST-01 (E6).** Deleción e inserción de 50 pb o más, duplicación en
  tándem e inversión (D6), por individuo y copia, con recuento de Poisson o
  lista explícita.
- **F1-EST-02 (E6).** Deleciones e inversiones son internas: dejan al menos una
  base a cada lado. Las duplicaciones respetan un tope de copias (10 por
  omisión). *Origen:* REQ-IND-41/42/49.
- **F1-EST-03 (E6).** En el VCF van con secuencia explícita hasta 1000 pb y con
  alelo simbólico (`<DEL>`, `<INS>`, `<DUP:TANDEM>`, `<INV>`, con `END` y
  `SVLEN`) por encima.
- **F1-EST-04 (E6).** Las lecturas salen del haplotipo con el estructural
  aplicado, de modo que los puntos de ruptura aparecen en ellas.
- **F1-EST-05 (E6). Forma y conducta.** *Propuesto por el implementador de E6
  y aceptado por el responsable el 10/11/2026:*
  - **Configuración:** sección `[structural]` con una subsección por clase
    sorteada (`deletions`, `insertions`, `tandem_duplications`,
    `inversions`), cada una con `mean` (media de Poisson por copia) y
    longitud uniforme entre `min_length` (50 por omisión, nunca menos) y
    `max_length` (2000 por omisión); las duplicaciones llevan `copies` (2 por
    omisión, de 2 a 10). `list` nombra la lista explícita, un TSV
    `individual, copy, contig, position, class, length, copies` con
    `position` en base 1 y en coordenadas de la referencia, `class` `DEL`,
    `INS`, `DUP` o `INV` y `copies` `.` salvo en una duplicación.
  - **Contenido de una inserción:** bases al azar con la composición de la
    referencia.
  - **Lo que no cabe:** lo sorteado se vuelve a sortear unas pocas veces
    (10) y después se descarta, contado en `scenario.json`; en la lista, se
    rechaza con el fichero y la línea. Dos estructurales de una misma copia
    no pueden tocarse (sus huellas, del ancla a la última base del cuerpo,
    no comparten bases).
  - **Frontera de 1000 pb:** se mide sobre la longitud del cambio; en una
    duplicación, lo añadido (cuerpo × (copias − 1)).
  - **Sobre las variantes pequeñas de su copia,** el estructural actúa sobre
    la secuencia propia de la copia: una deleción borra lo que cae dentro y
    la copia lleva `*` en esos registros; una duplicación copia también los
    alelos de la copia (dosis, caso límite 53) y en el VCF es una inserción
    de la región propia tras el ancla, mientras los registros pequeños se
    siguen aplicando a la región original; un SNP de la copia en la base de
    anclaje se conserva, con su registro delante del estructural; dentro de
    una inversión de la copia, sus variantes pequeñas se anulan y su
    microsatélite queda con el alelo de referencia, sin deslizamiento,
    invertido y complementado (caso límite 52).
  - **Copias que difieren entre sí:** ver F1-EST-07 (E6b).
  - **Tartamudeo de las lecturas** (*decidido por el responsable el
    10/11/2026*): el tartamudeo sin PCR y el clonal de la PCR actúan sobre
    todo tracto de microsatélite que aparece en el haplotipo: el original,
    cada copia que añade una duplicación en tándem y el tracto que contiene
    una inversión, leído con el motivo invertido y complementado. La línea
    germinal no cambia: dentro de una inversión el microsatélite sigue con el
    alelo de referencia y sin deslizamiento, y la duplicación copia el alelo
    de la copia. Un tracto cortado por un estructural no tartamudea.
    **Límite aceptado** (*decidido por el responsable el 22/12/2026*, tras
    la revisión de cierre de la 1.0, menor 1 del área A2): tampoco
    tartamudea en esa copia un tracto cuyo envoltorio (ancla y tracto) toca
    la huella o el origen de un estructural de la copia, esté cortado o no.
    El estructural anula el alelo de la copia (F1-EST-06) y, sin alelo, el
    tracto no se coloca para las lecturas aunque siga entero en el
    haplotipo: por ejemplo, cuando el origen de una duplicación dispersa
    acaba en mitad del tracto (el tracto original no cambia) o cuando el
    cuerpo de una en tándem acaba en su última base (el tracto original
    queda entero detrás de lo insertado); también con una inserción
    estructural anclada justo delante de su primera base o una deleción
    anclada en su última base. La verdad, los haplotipos, el chain y la
    tabla de tartamudeo siguen coherentes entre sí; solo faltan los
    tartamudeos de las lecturas de esa copia en ese tracto. *Alternativa
    descartada por ahora:* separar «alelo anulado» de «tracto no colocado»
    (dejar el alelo de la referencia cuando lo anulado es el cuerpo de una
    en tándem o el origen de una dispersa), anotada en `TO_DO.md`.
- **F1-EST-06 (E6). Detalles.** *Propuesto por el implementador de E6
  y aceptado por el responsable el 10/11/2026:*
  - **Normalizado de origen.** La deleción y la duplicación exigen ancla y
    última base del cuerpo distintas; la inversión, extremos no
    complementarios; la última base insertada nunca es la del ancla. Así el
    registro explícito sale ya como lo deja `bcftools norm`. Lo sorteado que
    no lo cumple se vuelve a sortear; lo de la lista se rechaza diciendo
    dónde quedaría el ancla alineada. Alternativa: aceptarlo y alinear el
    registro, que movería el estructural respecto de lo escrito.
  - **Qué anula un estructural en su copia, con precisión.** La deleción, la
    inversión y la inserción anulan las variantes pequeñas y el
    microsatélite de la copia cuyo **envoltorio** toca su huella; la
    duplicación conserva lo que cae del todo dentro del cuerpo sin tocar su
    última base y anula lo que cruza sus bordes o toca esa base (así su
    registro explícito sigue normalizado). El envoltorio contiene el mayor
    registro posible de la variante: la unión de los loci de la matriz y de
    los microsatélites que comparten bases, y de los loci de la matriz solo
    adyacentes cuando el izquierdo tiene una inserción anclada en su última
    base y el derecho un sitio que empieza en la siguiente, si alguna copia
    puede llevar las dos cosas (cualquiera en lo sorteado; las que las
    llevan en lo fijado y en las privadas). *Precisado el 04/12/2026
    (entrega 13, versión 0.6.0):* esta última unión era la regla del
    escritor de la verdad que juntaba esos loci en un registro (caso límite
    18); el escritor ya solo los junta cuando el de la derecha acaba fundido
    con un microsatélite o cuando una copia queda como la referencia al
    juntarlos (F1-VER-02), pero el envoltorio conserva la unión
    siempre, para que lo que anula un estructural, y por tanto los
    haplotipos, no cambien. Anula algo más de lo necesario (separados, esos
    registros ya no pasan de la base del ancla), nunca menos. *Corregido
    tras la revisión de la entrega 7 y aceptado por el responsable el
    12/11/2026:* antes se
    unía todo lo adyacente, y una variante de otra copia pegada al ancla de
    un estructural le quitaba a su copia el SNP del ancla; cada locus empieza donde empezaría el más a la
    izquierda de sus sitios alineado como lo alinea la verdad, porque la
    forma 2 no tiene que venir normalizada (un `1009 TT>T` en una tira de T
    sale en su ancla, 1000; corregido tras la revisión de la entrega 6). *Corregido tras la revisión de la versión 0.5.0
    (hallazgo grave), sin cambiar ninguna regla:* alinear cada sitio por
    separado no basta con lo suministrado por copia (formas 2 y 3): dos
    cambios de una copia en loci distintos pueden combinarse en uno que se
    alinea más a la izquierda que cada uno (casos límite 105 y 115), y el
    registro combinado cruzaba un estructural de la copia sin que nada se
    anulara (la verdad no describía el haplotipo). Ahora el locus empieza
    también donde empieza la combinación de los cambios seguidos de cada
    copia, alineada sola; y el escritor de la verdad se detiene con un error
    que dice qué revisar si un registro pequeño de una copia pisa la huella
    de un estructural suyo fuera de lo que admite esta regla, en vez de
    escribir una verdad falsa (caso límite 124). El SNP del ancla se conserva solo si su envoltorio
    es esa única base: si su registro pudiera pasar al cuerpo, `consensus`
    no reconstruiría la copia. Un alelo anulado no gasta azar: la copia
    lleva la referencia, y `scenario.json` cuenta los anulados.
    Alternativa: anular siempre el SNP del ancla.
  - **Registro de la inversión explícita:** sin base de anclaje (`POS` es la
    primera base invertida, `REF` el cuerpo y `ALT` su complementario
    inverso), porque `bcftools norm` recorta el ancla común. La simbólica
    lleva el ancla, como manda el VCF.
  - **`INFO` de un estructural:** `SVTYPE` (`DEL`, `INS`, `DUP` o `INV`) y
    `SVLEN` (la longitud del cuerpo, o de lo insertado) también en los
    explícitos; `END` en los simbólicos; `CN` (copias de la copia que la
    lleva) en las duplicaciones. `SVLEN` es la longitud del cuerpo en la
    referencia: en una duplicación explícita con *indels* de su copia
    dentro, lo insertado mide el cuerpo de la copia × (`CN` − 1), que no es
    `SVLEN` × (`CN` − 1). Con `*`, `SVLEN` y `CN` llevan `.` para él. Dos
    estructurales idénticos (también en `SVTYPE` y `SVLEN`) de copias
    distintas salen en un solo registro (`1|1` en un homocigoto de la
    lista); la misma inserción
    escrita en la lista en dos copias (misma secuencia, posición y
    longitud) es la misma secuencia.
  - **Tope de longitud:** 1 000 000 pb en la configuración (`max_length`) y
    en la lista, para todas las clases; una deleción, duplicación o
    inversión más larga que su secuencia no cabe. Así una longitud absurda
    no desborda ni agota la memoria al crear una inserción (hallazgo de la
    revisión de la entrega 6).
  - **Releer una verdad con estructurales** como genotipos suministrados (la
    forma 2) no se admite: `*` y los simbólicos se rechazan, y lo grande se
    sigue aplicando como un SNV (D4 de F1-SNV-07). *Decidido por el
    responsable el 14/11/2026* (PP-10 (a) del planteamiento de los
    pendientes): sigue sin admitirse. Su uso típico, los mismos individuos
    con otra secuenciación, ya se cubre: la misma configuración y la misma
    semilla, cambiando solo `[reads]`, dan la misma verdad, la misma
    referencia y los mismos haplotipos byte a byte. Comprobado el 14/11/2026
    con `uso/referencia.toml` (microsatélites, privadas, tramos de
    homocigosis y lecturas con PCR, quimeras, salto y contaminación) con más
    duplicaciones e inversiones, hasta 3000 pb, divergencia 0,02 y la mitad
    invertidas (207 registros, 52 estructurales de todas las clases, 33
    simbólicos), frente a la misma configuración con otra cobertura, otra
    longitud de lectura y sin errores, PCR, quimeras, salto ni
    contaminación: verdad, referencia y haplotipos idénticos.

- **F1-EST-07 (E6b). Duplicaciones divergentes, dispersas e invertidas.**
  *Decidido por el responsable el 10/11/2026:*
  - **Divergencia.** Las repeticiones **añadidas** por una duplicación (la
    original no) acumulan cambios propios: `divergence`, tasa de cambios por
    base (0 por omisión: sin ella, todo sale como en E6), y
    `divergence_indel_fraction`, la fracción de esos cambios que son *indels*
    (0,1 por omisión); el resto son cambios de base a una de las otras tres.
    Los *indels* siguen la ley de longitud de los *indels* pequeños de la
    matriz (parámetros de `[snvs]`), mitad inserciones y mitad deleciones; lo
    insertado, con la composición de la referencia. Cada repetición añadida
    se sortea por separado, con un flujo de azar propio de cada duplicación:
    activar la divergencia no cambia nada más del escenario. Se aplica igual
    a las duplicaciones sorteadas y a las de la lista.
  - **Verdad.** La divergencia va dentro de la secuencia insertada del
    registro de la duplicación, sin registros nuevos. En las simbólicas
    (más de 1000 pb añadidos) también se aplica, aunque el VCF no la
    exprese: solo la recoge el FASTA de haplotipos, y `scenario.json`
    cuenta esas duplicaciones.
  - **Normalizado.** Si un cambio deja la última base insertada igual a la
    de anclaje, se elige otra base.
  - **Tartamudeo.** Un tracto de microsatélite de una repetición añadida que
    recibe un cambio dentro no tartamudea.
  - **Duplicación dispersa,** clase nueva (`[structural.dispersed_duplications]`,
    clase `DISP` en la lista): una copia de una región de origen insertada
    en otro sitio de la misma copia, en la misma o en otra secuencia. El
    origen lleva las variantes de esa copia (como el cuerpo de la
    duplicación en tándem) y no puede pisar otro estructural de la copia.
    En el VCF es una inserción en el destino (explícita hasta 1000 pb,
    `<INS>` con `SVLEN` por encima), con un campo informativo que da la
    región de origen, declarado en la cabecera. Media, longitudes y
    divergencia propias.
  - **Duplicación invertida,** en las dos clases de duplicación: una
    fracción de ellas (`inverted_fraction`, 0 por omisión) inserta la copia
    invertida y complementada; en la lista, una columna de orientación. Sus
    tractos tartamudean con el motivo complementado, como en la inversión.
  - **Lista.** Gana columnas al final: contig y posición de origen (`.` salvo
    en `DISP`) y orientación.
  - Las translocaciones siguen fuera de la función 1.
- **F1-EST-08 (E6b). Detalles de las duplicaciones.** *Propuesto por el
  implementador de E6b y aceptado por el responsable el 10/11/2026* (cada
  punto con su
  alternativa):
  - **Lista.** Cabecera `individual, copy, contig, position, class, length,
    copies, source_contig, source_position, orientation`. En `DISP`,
    `position` es el ancla del destino, `length` la del origen y
    `source_position` la primera base del origen (base 1); `copies` es `.`.
    `orientation` es `+` o `-` en `DUP` y `DISP` (`.` vale `+`) y `.` en las
    demás; las columnas de origen, `.` salvo en `DISP`. La cabecera de E6, de
    7 columnas, se sigue admitiendo. *Alternativa:* solo la nueva.
  - **Configuración.** `divergence`, `divergence_indel_fraction` e
    `inverted_fraction` solo en `[structural.tandem_duplications]` y
    `[structural.dispersed_duplications]`, en [0, 1]. Las duplicaciones de la
    lista toman la divergencia de la sección de su clase (con `mean = 0` si
    no se quieren sorteadas). Sin matriz generada, los *indels* de la
    divergencia siguen la ley por omisión de `[snvs]` (p = 0,30, hasta 49).
    La dispersa sorteada elige destino y origen uniformes en la referencia.
  - **Verdad de la dispersa.** `SVTYPE=INS`, sin `CN`; `SVLEN` es la
    longitud de lo insertado en la copia (con sus cambios y la divergencia),
    también en la simbólica, de modo que la comprobación propia sabe cuánto
    mide el hueco; el origen va en `ORIGIN=contig:inicio-fin` (base 1,
    inclusivo), declarado en la cabecera solo si hay alguna. Dos dispersas
    de copias distintas se funden en un registro solo si coinciden también
    en el origen. *Alternativa:* `SVLEN` del origen en la referencia, como en
    la duplicación en tándem.
  - **Frontera de 1000 pb.** Se mide sobre lo añadido en la referencia:
    cuerpo × (copias − 1) en la de tándem, el origen en la dispersa; ni los
    cambios de la copia ni la divergencia la mueven, como en E6.
    *Alternativa:* medir lo insertado de verdad.
  - **Origen y destino.** El origen cuenta como una huella más: no comparte
    bases con la huella ni con el origen de otro estructural de su copia. El
    destino no puede caer dentro de su propio origen (sí justo delante o
    detrás: el destino es el ancla, tras la que va lo insertado, así que
    vale el ancla en la base anterior al origen o en la primera base
    después de él; en la última base del origen se rechaza, con «el
    destino cae dentro del origen»). Para lo que anula en su copia, el origen es como el cuerpo de
    una duplicación (sin ancla) y el destino, como una inserción. Una
    inserción pequeña de la copia anclada justo antes del cuerpo o del origen
    (o en su última base) no se copia: queda solo en su sitio (hallado al
    revisar la entrega 6b: copiada, la dispersa invertida podía acabar en
    una base igual al ancla y salir sin normalizar). *Precisado tras la
    revisión de la versión 0.5.0 (hallazgo medio):* «anclada» es como la
    escribe la verdad, alineada a la izquierda. Un genotipo de la forma 2
    sin normalizar puede poner una inserción justo detrás de la última base
    del cuerpo que la verdad ancla dentro (`1699 GG>GGG` sobre un cuerpo
    que acaba en `TGG`, escrito `1698 T>TG`); entonces se copia, como
    cualquier cambio de dentro del cuerpo, y la repetición añadida de una
    invertida simbólica es de verdad el complementario inverso del cuerpo
    de la copia (caso límite 111; caso límite 125).
    *Alternativas:* permitir que dos orígenes se solapen; permitir el destino
    dentro del origen.
  - **Duplicación en tándem invertida.** Todas las repeticiones añadidas van
    invertidas y complementadas, delante del cuerpo original, que no cambia
    (`ancla, inv(cuerpo), …, inv(cuerpo), cuerpo`). La última base insertada
    es la complementaria de la primera del cuerpo: no puede repetir el ancla,
    y lo que anula en su copia es lo que toca esa primera base en lugar de la
    última. Sigue exigiendo además ancla y última base del cuerpo distintas,
    porque `bcftools norm` alinea su registro simbólico (`<DUP:TANDEM>`)
    como el de cualquier duplicación (comprobado al implementar: lo movía una
    base). La dispersa invertida inserta el origen invertido y complementado,
    y su última base insertada es la complementaria de la primera del
    origen. *Alternativas:* alternar la orientación de las repeticiones;
    poner la invertida detrás del cuerpo.
  - **Modelo de la divergencia.** Por repetición añadida, un recuento de
    Poisson de media tasa × longitud, en posiciones uniformes; los cambios se
    aplican en una pasada ordenada sobre la repetición sin divergencia, y uno
    que cae en lo que otro ya cambió no se aplica (solo se cuentan los
    aplicados). Un *indel* queda dentro de su repetición: la inserción va
    delante de una de sus bases y la deleción no pasa de su final. En la
    última repetición insertada, la deleción no se lleva su última base y el
    cambio de base en ella elige entre las que no repiten el ancla: así se
    cumple el normalizado del contrato. Un cambio de base sobre una N elige
    entre las cuatro. *Alternativa:* volver a sortear los cambios que se
    pisan.
  - **Azar.** La divergencia de cada duplicación sale de su flujo (ámbito
    `divergence`, con individuo, copia, secuencia y ancla del destino), del
    que salen sus repeticiones una tras otra. La orientación de las sorteadas
    sale de otro flujo por individuo, copia y clase (un sorteo por
    estructural, que con fracción 0 no se gasta), y la dispersa se sortea la
    última de cada copia: activar cualquiera de las tres cosas no cambia las
    demás clases ni las variantes pequeñas. Con fracción de invertidas mayor
    que 0, una de tándem puede necesitar otro intento para quedar
    normalizada y moverse.
  - **Tartamudeo.** Un cambio cae «dentro» de un tracto si cambia una de sus
    bases o inserta entre dos de ellas; una inserción justo delante o detrás
    no lo toca.
  - **Lo que el VCF no expresa de una simbólica.** La divergencia de una
    duplicación simbólica no está en la verdad (como manda F1-EST-07); solo
    en el FASTA de haplotipos. Hasta la entrega 9 tampoco lo estaba su
    orientación (ver el punto siguiente). `scenario.json` cuenta las
    simbólicas con divergencia y las invertidas (`counts.structural`:
    `dispersed_duplications`, `inverted_duplications`,
    `divergence_base_changes`, `divergence_indels` y
    `symbolic_duplications_with_divergence`).
  - **Marca de orientación (desde E9).** *Decidido por el responsable el
    14/11/2026* (PP-9 (b) del planteamiento de los pendientes; antes era la
    alternativa «descartada por ahora»). El registro de una duplicación
    **simbólica** cuya copia añadida va invertida y complementada (un
    `<DUP:TANDEM>`, o el `<INS>` con `ORIGIN` de una dispersa) lleva en
    `INFO` la marca `INVDUP`, de tipo `Flag` (`Number=0`, sin valor). La
    cabecera la declara (`##INFO=<ID=INVDUP,Number=0,Type=Flag,…>`, con una
    descripción que dice que la copia añadida va invertida y complementada)
    solo si el escenario tiene alguna, como `ORIGIN`. No la llevan las
    duplicaciones simbólicas no invertidas, las explícitas (su secuencia ya
    dice la orientación) ni las demás clases. Como la marca es del registro,
    dos duplicaciones simbólicas de copias distintas que solo difieren en la
    orientación salen en registros separados, como las que difieren en `CN`
    (F1-EST-06). Un escenario sin duplicaciones simbólicas
    invertidas no cambia ningún byte de la verdad. *Comprobado en el estándar* (fuente
    `VCFv4.5.tex` de `samtools/hts-specs`, rama `master` en el commit
    `510c107`, 14/11/2026): VCF 4.5 no tiene un campo para esto. Sus claves
    `INFO` reservadas para estructurales (`IMPRECISE`, `NOVEL`, `END`,
    `SVTYPE`, `SVLEN`, `CIPOS`, `CIEND`, `HOMLEN`, `HOMSEQ`, `BKPTID`,
    `MEINFO`, `METRANS`, `DGVID`, `DBVARID`, `DBRIPID`, `MATEID`, `PARID`,
    `EVENT`, `EVENTTYPE`, `CILEN`, `CN`, `CICN`, `SVCLAIM` y las de
    repeticiones en tándem) no marcan la orientación de lo duplicado; la
    polaridad de `MEINFO` y `METRANS` es la de un elemento móvil. Los
    subtipos simbólicos recomendados son `CNV:TR`, `DUP:TANDEM`, `DEL:ME` e
    `INS:ME`, y `EVENTTYPE` reserva `DUP:DISPERSED`, pero ninguno invertido.
    El estándar solo expresa una duplicación invertida con rupturas (`BND`)
    y la orientación de sus corchetes, que `gps` no escribe. `INVDUP` no
    coincide con ninguna clave reservada, de estructurales ni general.
  - **Puerta externa.** Con divergencia o invertidas, la comprobación propia
    trata lo que añade un `<DUP:TANDEM>` como un hueco de longitud
    desconocida y comprueba los bordes de cada tramo entre huecos; la
    dispersa simbólica es un `<INS>` de `SVLEN` bases, como siempre.

## 7. Variantes privadas

- **F1-PRIV-01 (E7).** SNP e *indels* pequeños **privados** de un individuo
  (sin frecuencia poblacional), con recuento de Poisson por copia a partir de
  una media o densidad. *Origen:* REQ-DIR-02/03.
- **F1-PRIV-02 (E7). Forma.** *Decidido por el responsable el 12/11/2026*
  (planteamiento en `design/planteamiento-entrega-7-0.1.md`, decisiones E7-1
  a E7-5):
  - **Representación:** una variante privada es un locus más de la matriz
    cuyo alelo no se sortea: lo llevan sus **portadores** y la referencia
    todas las demás copias. No gasta azar del sorteo de genotipos ni guarda
    nada por cada copia del escenario (F1-RAP-01).
  - **Varios portadores:** además de la copia de origen (Poisson por copia),
    la llevan hasta `max_extra_carriers` individuos más, uniforme entre 0 y ese máximo
    (0 por omisión: una sola muestra), elegidos al azar en la población del
    de origen, cada uno en una sola copia al azar (heterocigoto). Si choca
    con una privada que el portador ya tiene en esa copia, se prueba su otra
    copia y, si tampoco cabe, ese portador se quita y se cuenta.
  - **Dónde no caen:** nunca sobre las bases de un sitio de la matriz ni de
    lo suministrado; nunca dentro de un microsatélite, en su base de anclaje
    ni en la siguiente (limitación publicada). Dos privadas de una misma
    copia no comparten bases (se vuelve a sortear, con tope de intentos, y
    lo que no cabe se cuenta); de copias distintas sí, y se funden en un
    registro multialélico. Con los estructurales valen las reglas de la
    sección 6.
  - **VCF:** como cualquier locus de la matriz, sin marca propia.
  - **Parámetros:** sección `[private]`, con SNP e *indels* por separado
    como media por copia o densidad por Mb de cada copia; la fracción de
    inserciones, la ley de longitud y el perfil de sustituciones, los de la
    matriz; posición uniforme.
- **F1-PRIV-03 (E7). Detalles.** *Propuesto por el implementador de E7 y
  aceptado por el responsable el 12/11/2026* (cada punto con su alternativa):
  - **Claves de `[private]`:** `snp_mean` o `snp_per_mb`, `indel_mean` o
    `indel_per_mb` (una de las dos de cada clase, o ninguna: 0; al menos una
    clase), en [0, 10⁶], y `max_extra_carriers`, el **máximo** de portadores
    extra (0 por omisión; nombre elegido por el responsable el 12/11/2026).
  - **Densidad:** por Mb de la copia, es decir, de la longitud total de la
    referencia (con ploidía 2, cada copia la suya). No es la `snp_density`
    de `[snvs]`, que va por base elegible: por eso se llama `_per_mb`.
    *Alternativa:* por Mb del genoma del escenario.
  - **Tope de intentos:** 10 por privada, como los estructurales. Un
    intento falla si la posición es una N, toca lo prohibido, es la última
    base de su secuencia (un *indel*) o comparte bases con otra privada de
    su copia. *Alternativa:* un tope mayor.
  - **Lo prohibido:** el tramo de cada locus de la matriz ya clasificada
    (sus `REF` con ancla, desde donde lo empieza la verdad: lo suministrado
    sin normalizar de la forma 2 se escribe desplazado a la izquierda) y, por
    microsatélite, su base de anclaje, el
    tracto y la base siguiente. Un tracto retirado ya no es microsatélite y
    no prohíbe nada. Una deleción privada se corta antes de lo prohibido
    siguiente (como la de la matriz ante un tracto).
  - **Portadores extra:** su número es uniforme entre 0 y el máximo, sin
    repetir individuo y sin el de origen; si la población tiene menos
    candidatos, la llevan todos. En ploidía distinta de 2, «su otra copia»
    son las demás, en orden. Se asignan en el orden de las copias de origen
    y, en cada una, en el de colocación, frente a las privadas de origen del
    portador y las extra ya asignadas. Salen de un flujo por copia de origen
    (`private_carriers`), que con máximo 0 no se gasta. **Añadir un
    individuo a la población puede cambiar quién lleva una privada como
    extra**; las privadas de origen de los demás no cambian.
  - **Privadas de una copia en cadena:** si una privada de la copia A y una
    de la B comparten bases, y la de B con otra de A, las tres forman un
    locus y la copia A lleva en él el tramo con sus dos privadas aplicadas
    (como lo suministrado de las formas 2 y 3).
  - **Más de 255 alelos alternativos** en un locus de privadas: el escenario
    se rechaza antes de escribir nada, con el locus y la recomendación de
    bajar la media o la densidad (caso límite 73). *Alternativa:* dejar
    fuera las privadas que no caben.
  - **`scenario.json`:** `counts.private` (`placed`, `snps`, `insertions`,
    `deletions`, `not_placed`, `extra_carriers`, `extra_carriers_removed`,
    `loci`, `net_null_copies`, `placed_per_copy_mean`) e
    `individuals[].private` (`placed_per_copy`, `not_placed`,
    `extra_carried_per_copy`), solo con `[private]`. Los recuentos de la
    matriz (`sites`, `snps`, `composite_loci`…) siguen siendo de lo
    compartido; `alternate_alleles_per_copy` cuenta también las privadas.

## 8. Verdad

- **F1-VER-01 (E1).** La verdad es un único **VCF 4.5 faseado** multimuestra,
  `truth.vcf.gz` (BGZF), con una columna por individuo y `GT` con `|`. No hay
  otro fichero de verdad (decisión D2). *Origen:* REQ-VER-01; DTC-062.
- **F1-VER-02 (E1).** El VCF está **normalizado**: recorte del prefijo y sufijo
  comunes sin perder el ancla, alineamiento a la izquierda, un solo registro por
  `CHROM`+`POS`, y las variantes que se solapan en distintas copias se funden
  en un registro multialélico. **Excepción, desde E6** (*aceptada por el
  responsable el 10/11/2026*, consecuencia de DA-2): cada estructural va en
  su propio registro, así que puede haber varios registros con la misma
  posición; primero va el de las variantes pequeñas y después los
  estructurales. **Excepción, desde E2:** un registro que
  contiene un microsatélite **no se recorta ni se alinea**; lleva delante una
  base de anclaje (la anterior de la referencia) y el tracto entero en `REF` y
  en cada `ALT` (recortado, un `ALT` de pocas bases quedaría anotado como el
  tracto entero). *Origen:* REQ-VER-20/45; DTC-064, con su excepción y el
  «anclaje siempre» del responsable (04/11/2026).
  **Precisión desde la versión 0.6.0** (*decidida por el responsable el
  04/12/2026*, PE-2 (b) del planteamiento de las peticiones del estudio de
  evaluación): solo se funde lo que comparte bases; lo solo adyacente va en
  registros separados, **también** una inserción anclada en la última base
  de un registro y un cambio de la **misma copia** que empieza en la base
  siguiente (caso límite 18). Hasta la 0.5.3 esos dos salían en un registro,
  como en el programa viejo (ratificado el 9/11/2026), y `bcftools norm -a
  -m-` lo atomizaba mal: `100 G>GCC` y `101 T>TA` en una copia salían en
  `101 T>CCT,CCTA,TA` con `1|0` y `2|3`, y atomizado daba en la 101 un
  `T>C` que ninguna copia lleva y tres alelos alternativos en un diploide.
  Separados, `bcftools norm -a -m-` no los cambia y `bcftools consensus`
  rehace cada copia. Es lo que ya pasaba junto a un microsatélite (la
  excepción del caso límite 18), que deja de ser excepción. Si al
  normalizarlos se pisan, se funden por el solape (caso límite 16).
  **Excepción, desde la misma versión** (*decidida por el responsable el
  05/12/2026*): siguen en un registro cuando el registro del cambio de la
  derecha acaba fundido con un registro de **microsatélite** (comparte
  bases con su ancla o su tracto), y así hacia atrás si la inserción es a su
  vez el cambio de la derecha de otra. Motivo: sin ella, el caso límite 117
  daría en una copia dos registros contiguos cuyos alelos se anulan (una
  inserción de la base del ancla, y el alelo de microsatélite con un SNP en
  el ancla y una unidad menos), en contra de los casos límite 19 y 117; el
  registro de microsatélite no se normaliza y `bcftools norm -a` ya lo
  trata aparte de todos modos.
  **Regla de los registros que se anulan, desde la misma versión**
  (*decidida por el responsable el 05/12/2026*, tras la revisión
  adversarial de la entrega 13; **ampliada el mismo día**, opción A′): se
  funden dos registros contiguos, el segundo empezando en la base
  siguiente al final del grupo del primero (los dos grupos antes de
  normalizar), **solo cuando alguna copia que lleva alelo en los dos queda,
  en el fundido, igual a la referencia**, sea el primero una inserción o
  no. Vale también cuando el segundo es un registro de microsatélite. La
  copia queda como copia nula (casos límite 19, 102 y 117; F1-VER-07).
  Dos matices (revisión de cierre de la entrega 13, 05/12/2026; aceptados,
  ver abajo): la condición se mira al fundir el registro con el primer
  tracto de un registro de microsatélite, y si después se funde otro
  tracto pegado que añade un cambio a esa copia, el registro final queda
  fundido sin ninguna copia nula (2 de 60 000 escenarios diminutos; la
  verdad sigue reconstruyendo cada copia); y las demás copias del registro
  fundido que lleven una inserción y un cambio detrás salen en un alelo
  compuesto, como en la 0.5.3.
  Motivo: separados, esa copia llevaría dos alelos que se anulan. Motivo
  de la ampliación: al principio la regla exigía que el primero acabara en
  una inserción anclada en su última base, y dejaba la **anulación al
  revés**, una deleción y, en el registro siguiente, la inserción que la
  deshace (caso `sup3-1995` del estudio de evaluación: una copia lleva
  `28 ATC>A` y `31 T>TCT`, y otra copia un SNP en la 31 que impide alinear
  la inserción); la 0.5.3 la escondía en registros compuestos defectuosos
  (la deleción, fundida con otro cambio de la copia, en un alelo que con el
  registro siguiente daba un solo SNP). Con lo suministrado, la 0.5.3 los fundía y
  separarlos cambiaba `net_null_copies` y `alternate_alleles_per_copy` (la
  copia que lleva `11 A>ATG` y el `TGT>T` de `12 TGT>T,TGA`, que juntos son
  la referencia, es una copia nula y no dos alelos); delante de un registro
  de microsatélite, con lo generado y lo privado, ya pasaba en la 0.5.3 (la
  inserción `7 A>AT` y el alelo con una T menos del tracto de la 8) y queda
  corregido. El caso del informe (`100 G>GCC` y `101 T>TA`) sigue separado:
  ninguna copia queda como la referencia. Dos registros cuyos grupos no son
  contiguos no se funden aunque una copia se anule en ellos (los genotipos
  `11 A>ATG` y `13 GTG>G` de la forma 2, con una base entre los dos loci,
  o una inserción generada y el alelo de un microsatélite unas bases más
  allá, o una deleción y una inserción de la misma base en una tirada,
  desplazadas con la forma 2, que quedan con bases entre sus grupos), ni
  tres o más registros en que la copia se anula sin que se anule en dos
  contiguos: aceptado, ver abajo. **Guarda** (*decidida por el responsable el
  05/12/2026*, opción 1): la regla no funde cuando el registro fundido
  pisaría la huella de un estructural de una copia que lleva alelo en él.
  Motivo: el envoltorio de F1-EST-06 no une una inserción con el
  microsatélite pegado detrás, así que el estructural no le anula a esa
  copia la inserción, y el registro fundido detendría la escritura con
  «defecto interno»; cambiar el envoltorio cambiaría los haplotipos. En
  ese rincón la copia que se anula sigue con dos registros, como en la
  0.5.3 (aceptado, ver abajo).
  **Lo que la regla no cubre, aceptado** (*decidido por el responsable el
  21/12/2026*, PC-3 del planteamiento del cierre; documenta lo que el código
  hace, no cambia nada). En estos casos una copia sigue llevando, en
  registros separados, alelos que juntos son la referencia: los grupos no
  contiguos (con bases entre los dos, también con cambios generados junto
  a un microsatélite), las tiras de tres o más registros en que la copia se
  anula sin que se anule en dos contiguos, y la guarda junto a un
  estructural. Lo mismo con los matices de arriba, y con la **cancelación
  parcial en dos registros** (en el caso `sup2-100485` del estudio, con
  otras copias que llevan cambios en esos registros, una copia con
  `10 ACCC>AC`, `14 C>CCCC` y `15 CCCC>C` sale como `10 ACCC>ACCCC` y
  `14 CCCC>C`, no como un solo alelo `AC` y una copia nula; la misma copia
  sola sale en un registro, `10 ACC>A`). En todos, la verdad rehace bien cada copia
  (`bcftools consensus` y la comprobación propia); solo no es la escritura
  más corta, y atomizada con `bcftools norm -a -m-` puede dar a la copia más
  alelos alternativos que su ploidía. En la búsqueda del estudio de
  evaluación del 05/12/2026 contra la 0.5.3, 146 copias así en 6000
  escenarios de la forma 2, 8 en 20 000 de la forma 3, 1 en 60 000
  diminutos y 0 en 2000 generales. Motivo: ampliar la regla (fundir
  registros no contiguos que se anulan, o buscar copias nulas en tiras de
  registros) tocaría el escritor de la verdad, la parte con más defectos
  graves, para ganar solo una escritura más corta. *Alternativa
  descartada:* ampliarla.
- **F1-VER-03 (E1).** Nunca un SNP con `REF=N` ni bases inventadas (REQ-VER-47).
- **F1-VER-04 (E1).** Una copia cuyo sitio borró otra variante suya nunca
  aparece con el alelo de referencia en ese sitio. Entre SNV no hace falta el
  alelo `*`: los alelos que comparten base forman un locus compuesto
  (F1-SNV-04) y salen en un solo registro. Con estructurales, ver DA-2.
  *Origen:* REQ-REC-26; DTC-064, DTC-080. **Precisión desde E6** (*aceptado
  por el responsable el 10/11/2026*): «su sitio» es la posición del registro.
  Una copia lleva `*` cuando una deleción suya borró la base de esa posición
  (el significado del alelo en el estándar VCF); si conserva esa base y solo
  pierde la cola por una deleción suya que empieza después, lleva 0.
  `bcftools consensus` 1.24 solo se salta un `*` cuando el registro empieza
  dentro de un cambio que ya aplicó a la copia; en otro caso escribe el
  asterisco en la secuencia (comprobado el 10/11/2026). *Propuesto por el
  implementador de E6 y aceptado por el responsable el 10/11/2026:* la
  inversión y la duplicación no borran bases, y la copia lleva 0 en los
  registros que caen sobre ellas; en el registro de un estructural, también lleva `*` la
  copia cuya deleción pequeña borró su posición; en un registro de
  microsatélite, el `*` lleva `RN=0` y nada en `RUS`, `RUL`, `RUC` ni `RB`;
  un microsatélite contraído no da `*` (qué unidad se pierde es ambiguo).
  *Precisado por decisión del responsable el 15/11/2026* (hallazgo menor de
  la revisión de la versión 0.5.0): la excepción es de **cualquier registro
  fundido con un microsatélite**, no solo de la contracción. Lo que borra
  una copia en un registro que lleva un microsatélite no le da `*` en los
  registros estructurales, tampoco la parte que no es tracto (una deleción
  corriente pegada al ancla que sale fundida con él si alguna copia realiza
  el microsatélite): la copia lleva 0. `bcftools consensus` no se ve
  afectado. Es lo que ya hacía el programa; cambia solo el texto.
  *Alternativa descartada:* dar `*` por lo que borra con seguridad la parte
  del registro que no es tracto.
  *Corregido tras la revisión de la entrega 6b (hallazgo grave) y aceptado
  por el responsable el 10/11/2026:* qué base perdió una copia por una deleción pequeña se
  decide sobre el registro que se escribe (fundido y normalizado), no sobre
  el sitio de la matriz, que puede venir sin normalizar (forma 2) o quedar
  en otro sitio al recortar un multialélico. Si el borrado puede ir en
  varios sitios dentro del `REF` (en una tirada), solo se pierde con
  seguridad lo que borran todas las colocaciones: en `TTG>TG` la copia
  conserva la base de la `POS` y lleva 0. Así un `*` cae siempre dentro de
  un cambio aplicado a la copia y nunca en una base que conserva.
  *Alternativa:* la colocación alineada a la izquierda, que pondría `*` en
  bases que la copia puede conservar.
- **F1-VER-05 (E1).** Opcionalmente, un FASTA por individuo con la secuencia
  de cada copia, de la que salen sus lecturas. **Desde E10**, opcionalmente
  también la correspondencia de cada copia con la referencia, en formato
  chain (F1-VER-09).
- **F1-VER-06 (E1).** **Puerta externa** en cada entrega, con `bcftools` y
  `tabix` exactamente 1.24: (1) para cada individuo, `bcftools consensus` con
  `truth.vcf.gz` y cada copia reproduce byte a byte su FASTA de haplotipo; (2)
  `bcftools norm --check-ref e` no cambia ningún registro **sin
  microsatélite**; (3) desde E2, para los registros de microsatélite, que
  `bcftools norm` sí recorta, la comprobación sustituta: `norm` los acepta,
  los recorta de verdad, y recortarlos no cambia ninguna secuencia de alelo
  (reconstruidas contra la referencia, como multiconjunto). *Origen:* DTC-064,
  DTC-066. **Desde E6** (F1-EST-03): (4) para los
  alelos simbólicos, que `consensus` no admite salvo `<DEL>`, una
  comprobación propia: cada copia se reconstruye desde la verdad sin
  `bcftools`, con lo insertado por un `<INS>` como hueco de `SVLEN` bases, y
  coincide con su haplotipo en longitud y en todo lo demás, bordes incluidos;
  la misma reconstrucción exige que un `*` caiga dentro de un cambio ya
  aplicado a la copia y que una copia cuya deleción estructural borró la
  posición de un registro no lleve 0 en él.
- **F1-VER-07 (E1).** Junto a la verdad se escribe `scenario.json`: parámetros
  efectivos, semilla, versión del programa y recuentos realizados (sitios,
  alelos por copia, lecturas, duplicados, tartamudeos).
  **Alelos por copia** (*precisado y corregido por decisión del responsable
  del 14/11/2026*, PP-1 (b) del planteamiento de los pendientes).
  `individuals[i].alternate_alleles_per_copy` da, por copia, cuántos
  **loci** llevan en ella un alelo distinto del de la referencia: loci de la
  matriz (lo generado, lo suministrado y las privadas, F1-PRIV-01; un locus
  compuesto cuenta una vez) y microsatélites, después de las anulaciones de
  los estructurales. No cuenta registros del VCF (un microsatélite fundido
  con un SNP en su ancla puede salir en un registro y contar 2) ni los
  estructurales. **Corrección desde E9:** con la forma 2 sin normalizar,
  una copia puede llevar cambios en loci distintos que juntos dan la
  referencia (`11 A>ATG` y `13 GTG>G` sobre `…ATGTG…`). La verdad sale bien
  (el escritor los funde y la copia queda como la referencia), pero hasta la
  entrega 9 esa copia contaba esos loci como alelos y no entraba en
  `counts.supplied.net_null_copies`. Desde E9, en cada registro final del
  escritor de la verdad, se escriba (porque otra copia lleva algo en él) o
  se descarte (porque todas quedan como la referencia), a cada copia que
  llevaba alelo en alguno de sus loci, alguno de ellos suministrado
  (formas 2 y 3), y ha quedado como la referencia se le restan esos loci de
  `alternate_alleles_per_copy` y cuenta una vez en
  `counts.supplied.net_null_copies` (caso límite 102). Se cuenta en el
  registro final, nunca en los pasos intermedios de una fusión repetida. En
  R0, R1, R2, R1 completo y R2 con privadas, sin lecturas, `scenario.json`
  es idéntico al de 0.3.0 salvo la versión y el campo nuevo de abajo
  (medido el 14/11/2026).
  **Copias nulas con microsatélites** (*decidido y corregido por el
  responsable el 14/11/2026*, tras la revisión de la entrega 9). Dos casos:
  - **Lo suministrado que absorbe un microsatélite** (caso límite 116).
    Cambios suministrados de una copia dentro de un tracto que los absorbe y
    se anulan entre sí: el microsatélite le da el alelo de la referencia.
    Hasta la corrección no contaba como nula; ahora la absorción la cuenta
    en `counts.supplied.net_null_copies`. `alternate_alleles_per_copy` ya no
    le contaba ese microsatélite (lleva su alelo 0).
  - **Sin nada suministrado** (caso límite 117). Un alelo de microsatélite y
    una variante generada o privada pegada a su tracto pueden juntas dar la
    referencia en el registro fundido (un caso en 15 000 escenarios pequeños
    con microsatélites, generado y privadas). La copia cuenta en el campo
    nuevo `counts.microsatellites.net_null_copies`, que sale siempre que
    hay `[microsatellites]`, también con 0.
  - **La regla exacta** en el registro final: a la copia nula se le restan
    siempre de `alternate_alleles_per_copy` los loci que llevaba en él,
    sea cual sea su origen. Se cuenta **una sola vez**: en
    `counts.supplied.net_null_copies` si alguno de esos loci es
    suministrado (un sitio de las formas 2 o 3, o un microsatélite que tomó
    sus alelos de lo suministrado); si no, en
    `counts.microsatellites.net_null_copies` si el registro lleva un
    microsatélite. Una copia nula solo con sitios generados o privados no
    se ha visto en ninguna búsqueda (vienen normalizados y una copia lleva
    uno por locus): se le restarían sus loci, pero no se cuenta en ningún
    campo.
  *Alternativa
  descartada:* contar registros del VCF, que cambiaba el recuento en todos
  esos escenarios (21 de 50 individuos en R0).
  **Versión del programa** (*decidido por el responsable*: E8-9 del
  planteamiento de la entrega 8, 13/11/2026, y PP-6 del de los pendientes,
  14/11/2026). Desde la etiqueta `v0.3.0`, todo cambio que altere la salida
  sube la versión, para que dos escenarios con la misma versión salgan del
  mismo código (F1-LOT-05): una subida en cada entrega que cambie la salida,
  0.3.1 con la entrega 9. La versión va en **dos sitios** de la salida: la
  clave `version` de `scenario.json` y la línea `##source=gps <versión>` de
  la cabecera de la verdad (que el VCF conserva, decidido por el
  responsable el 14/11/2026), así que una subida cambia los bytes de
  `truth.vcf.gz` en todos los escenarios. Las pruebas de identidad, que
  congelan las huellas de salidas de entregas anteriores, neutralizan la
  versión en los dos sitios antes de la huella: sustituyen el valor de
  `version` y esa línea por los de una versión fija (cada uno debe aparecer
  exactamente una vez), y la huella de la verdad se toma sobre su texto
  descomprimido. Así una subida no las obliga a rehacer las huellas, y
  cambiar cualquier otra clave, otra línea de la cabecera o un registro
  sigue haciéndolas fallar. El índice `truth.vcf.gz.tbi` se compara tal
  cual: guarda posiciones dentro del fichero comprimido, que dependen de lo
  que mida comprimido el bloque de la cabecera, y eso puede cambiar con
  cualquier subida, también entre versiones del mismo número de cifras
  (*corregido tras la revisión de la entrega 10:* decía que no cambiaban
  mientras la versión midiera lo mismo; en un escenario de la revisión, el
  bloque pasó de 8546 a 8547 bytes y el índice cambió). Si cambia, hay que
  rehacer la huella del índice, comprobando que solo cambió eso. *Hallado al
  implementar la entrega 9:* el planteamiento suponía la versión solo en
  `scenario.json`.
  **Versión de la entrega 10.** *Decidido por el responsable el 14/11/2026:
  0.4.0.* Sin las claves nuevas (F1-LEC-11, F1-VER-09) ningún byte cambia salvo la
  versión, pero el código que escribe la salida sí cambia (y una
  configuración con las claves nuevas, que 0.3.1 rechaza, ya da salida), así
  que la regla de E8-9 pide subirla. Se elige **0.4.0** porque la
  entrega trae salidas y claves nuevas, no correcciones (la 0.3.1 fue de
  corrección), y es la numeración que ya ponía de ejemplo el planteamiento
  de los pendientes (sección 2.13). *Alternativa descartada:* **0.3.2**, reservando la
  cifra intermedia para un cambio de función. Con 0.4.0, las pruebas de
  identidad pasan sin tocar sus huellas (neutralizan la versión, y en sus
  escenarios el índice `truth.vcf.gz.tbi` no cambió; podría haberlo hecho:
  ver el párrafo anterior).
  **Versión de la entrega 11.** *Decidido por el responsable el 14/11/2026:
  0.5.0,* con el mismo criterio que la 0.4.0: la entrega trae funciones
  nuevas (la lista de tramos, F1-IND-07, y el donante indicado, F1-LEC-10),
  no correcciones. Sin sus claves ningún byte cambia salvo la versión.
  **Versión 0.5.1** (15/11/2026): las correcciones de la revisión de la
  versión 0.5.0, con la regla de E8-9 (cambian la salida). Lo que cambia
  en la salida, además de la versión: `counts.zero_coverage_sequences`
  cuenta también los segundos trozos de las quimeras (F1-LEC-01; solo
  cambia con quimeras y una secuencia de la que no sale ningún primer
  trozo), la tabla de tartamudeo gana la columna `tract_end` (F1-LEC-11),
  y las correcciones de las otras áreas de la misma revisión (verdad,
  estructurales, chain y variantes pequeñas, cada una en su requisito).
  En `gps run`: escribir en `stdout` o `stderr` cerradas ya no detiene el
  programa, un enlace simbólico colgante como `--output` se rechaza antes
  de simular, `--output` repetida es un error de argumentos, y un FASTA con
  marca de orden de bytes o con finales de línea solo CR se rechaza con un
  mensaje que lo dice (F1-LOT-01, F1-REF-02). En las pruebas de identidad
  solo cambia la huella del índice `truth.vcf.gz.tbi` de
  `tests/chimeras.rs`, por la versión, como prevé el párrafo anterior:
  con el mismo código y la versión devuelta a 0.5.0 la prueba pasa, y con
  0.5.1 todas las demás huellas quedan igual. Rehacerla queda para quien
  cierra la entrega.
  **Versión 0.5.2** (15/11/2026, decidido por el responsable): la tanda de
  deuda menor de las entregas 9 y 11. Con contaminación al azar se acepta
  una población de un individuo si este tiene donante indicado (F1-LEC-10,
  caso límite 138); lo que ya se aceptaba sale con los mismos bytes salvo
  la versión. Ninguna huella de las pruebas de identidad cambia: «0.5.2»
  mide lo mismo que «0.5.1», así que el índice `truth.vcf.gz.tbi` no se
  mueve.
  **Versión 0.5.3** (04/12/2026, entrega 12 del planteamiento de las
  peticiones del estudio de evaluación): con la regla de E8-9, porque
  cambia lo que `gps run` escribe en `stderr` (el aviso del inserto,
  F1-LEC-01). Ningún fichero de salida cambia salvo la versión (en
  `scenario.json` y en la cabecera de la verdad).
  **Versión 0.6.0** (04/12/2026, entrega 13 del planteamiento de las
  peticiones del estudio de evaluación; PE-2 (b)): cambia la verdad por
  omisión. Una inserción anclada en la última base de un registro y el
  cambio de la misma copia que empieza en la base siguiente salen en
  registros separados (F1-VER-02, caso límite 18), salvo que el registro
  del cambio de la derecha acabe fundido con un microsatélite (excepción
  decidida el 05/12/2026). Y dos registros contiguos cualesquiera se funden
  si alguna copia que lleva alelo en los dos queda, fundidos, como la
  referencia (regla decidida el 05/12/2026 y ampliada el mismo día, opción
  A′, a los que no empiezan por una inserción: la anulación al revés del
  caso `sup3-1995`, que la regla anterior dejaba y la 0.5.3 escondía en
  registros compuestos defectuosos). Donde se separan registros cambian, además
  de la verdad, sus recuentos en `scenario.json` (`vcf_records`,
  `vcf_multiallelic_records`, `vcf_fused_records` y `vcf_star_records`: un
  registro separado que cae dentro de una deleción estructural de otra
  copia lleva su propio `*`, y el `*` de un registro estructural junto a
  una deleción pequeña se decide con el registro escrito, que ahora es
  otro) y el índice `truth.vcf.gz.tbi`. Los haplotipos, las lecturas, las
  cadenas y el resto de `scenario.json` no cambian salvo la versión: lo que
  anula un estructural sigue igual (el envoltorio de F1-EST-06), y también
  las copias nulas de la 0.5.3 (caso límite 117), salvo dos cambios. Uno,
  a mejor: donde una inserción justo delante de un registro de
  microsatélite y el alelo de ese microsatélite se anulaban en una copia
  con lo generado o lo privado, la 0.5.3 los escribía separados; ahora se
  funden, la copia se cuenta en `counts.microsatellites.net_null_copies` y
  se resta de `alternate_alleles_per_copy` (F1-VER-02, regla de los
  registros que se anulan), salvo junto a un estructural de una copia que
  lleve alelo en el registro fundido (la guarda de la regla, 05/12/2026).
  Otro, con cambios de una copia que se combinan entre registros (las
  formas 2 y 3 densas): al cambiar dónde se cortan los registros, una
  anulación de una copia puede quedar sola en su registro (la copia queda
  nula) o dentro de un registro donde la copia lleva otro cambio (cuenta
  como alelos alternativos), y cambian `counts.supplied.net_null_copies` y
  `alternate_alleles_per_copy`. Medido el 05/12/2026 en escenarios
  pequeños y densos de la forma 2 (6000) y de la forma 3 (20 000):
  `net_null_copies` suma 620 y 6251 con la 0.6.0 frente a 555 y 6245 con
  la 0.5.3; los haplotipos no cambian en ninguno. En las pruebas
  de identidad ninguna verdad cambia; solo la huella del índice
  `truth.vcf.gz.tbi` de `tests/chimeras.rs` y de `tests/private.rs`, por la
  versión: el texto de la verdad conserva su huella, y con los registros ya
  separados y la versión aún en 0.5.3 las dos pasaban. Sube el número
  menor porque cambia lo que la verdad escribe por omisión.
  **Versión 0.7.0** (05/12/2026, entrega 14 del planteamiento de las
  peticiones del estudio de evaluación). Por omisión solo cambia, en todo
  escenario con `[microsatellites]`, el primer texto de
  `parameters.microsatellites.slippage_limitations` en `scenario.json`, que
  ahora dice el abanico de linajes (F1-SSR-03, petición 13), y la versión.
  Comparado con la 0.6.0 en R0 con haplotipos y cadenas: los 204 ficheros
  iguales salvo `scenario.json` (ese texto y `version`) y la línea
  `##source` de la verdad; el índice no cambia. En las pruebas de identidad
  cambia la huella de `scenario.json` de `tests/chimeras.rs`,
  `tests/hopping_contamination.rs` y `tests/private.rs` (escenario
  `drawn`), y con el texto de antes y la versión 0.7.0 pasaban las tres.
  Cambia además `counts.microsatellites.slippage_lineages_per_locus` en los
  escenarios con algún microsatélite fijado por genotipos suministrados por
  copia (F1-SSR-03, corrección del 05/12/2026); sin ellos no cambia. Y trae
  la lista de microsatélites (F1-VER-10), que solo cambia la salida con su
  clave.
  **Versión 0.8.0** (21/12/2026, entrega 15 del planteamiento del cierre).
  Sin variantes suministradas por copia, la salida es la de la 0.7.0 salvo
  la versión (comparado el 21/12/2026 en R0 con haplotipos, cadenas y lista
  de microsatélites, en `r0-verdad-lectura`, `r2-privadas`, `r1-completo`
  sin lecturas y `uso/referencia.toml`: todos los ficheros iguales, índices
  incluidos), y `gps run` puede escribir en `stderr` el aviso de cero
  parejas (F1-LEC-01). Con las formas 2 o 3, cambia el destino de un tracto
  que una copia toca con un cambio en el ancla (una deleción que la borra o
  un SNP) y una inserción en el ancla: se retira (F1-SSR-05, PC-2), y deja
  de deslizar. Y, en general, cualquier combinación de cambios de una copia
  cuyo alelo ocultaba un cambio que toca el tracto sin caber en él o que
  queda fuera (una deleción que cruza el borde derecho con una inserción en
  la última base; la deleción del tracto entero con una inserción en el
  ancla, que antes se absorbía como un alelo raro; una inserción entre dos
  tractos pegados): tractos que antes eran locus, también con sitios
  absorbidos, pasan a retirados, como con frecuencias. De los 87 escenarios
  con las formas 2 o 3 de las pruebas, solo cambian los dos del caso límite
  147; en una búsqueda de 263 escenarios con cambios por copia junto a un
  `(AG)×10`, 31 pasan de `locus` a `retired`, ninguno al revés; en la de la
  revisión adversarial (2983 escenarios con las tres formas), de 92 tractos
  que dejan de absorber y se retiran, 21 son el caso del ancla y 71 las
  otras combinaciones, todos con el mismo destino que con frecuencias, y
  `bcftools consensus` rehace cada copia. En las pruebas de identidad solo cambia la
  huella del índice `truth.vcf.gz.tbi` del escenario de duplicaciones de
  `tests/private.rs`, por la versión: con el código nuevo y la versión aún
  en 0.7.0, pasaba. Sube el número menor porque cambia la salida con lo
  suministrado.
- **F1-VER-08 (E1).** Se publica el índice `truth.vcf.gz.tbi` (lo piden
  `hap.py` y `rtg vcfeval`; decidido por el responsable el 09/11/2026).
- **F1-VER-09 (E10). Correspondencia haplotipo → referencia (fichero
  chain).** *Decidido por el responsable el 14/11/2026* (PP-15 (a) del
  planteamiento de los pendientes, sección 2.14): opcionalmente, un fichero
  por individuo en formato **chain** de UCSC con la correspondencia por
  tramos de cada copia y secuencia de su haplotipo con la referencia,
  construida en la misma pasada que el haplotipo. Sirve para llevar a la
  referencia el origen de cada lectura, que el nombre da sobre el haplotipo
  (F1-LEC-03), y separar así los fallos del mapeador de los del llamador:
  el usuario mapea con su mapeador (la guía da la receta con minimap2 desde
  `gps batch --after`) y compara. Sustituye al BAM colocado, descartado
  (sección 14). Va en la verdad porque describe los haplotipos, no las
  lecturas: no cambia con `[reads]`.
  - **Activación, nombre y compresión.** *Decidido por el responsable el
    14/11/2026:* `chain = true` en `[output]` (falso por
    omisión), junto a `haplotypes`, y el fichero
    `haplotypes/<individuo>.chain`, al lado de su FASTA de haplotipos, **sin
    comprimir** (ocupa en proporción a las variantes de cada copia, no a las
    lecturas: del orden de 1 a 2 MB en todo R1 [estimación: unas 600
    líneas por copia]). Se escribe con `haplotypes` o sin él, y con o sin
    `[reads]` y `--no-reads`. *Alternativa descartada:* `chains = true` y un directorio
    propio, `chains/<individuo>.chain`, o comprimido con gzip (`liftOver` y
    `CrossMap` leen los dos).
  - **Sin la clave**, ningún byte de la salida cambia (ni `scenario.json`,
    ver más abajo) y no se construye nada. Con ella, lo demás sale idéntico
    byte a byte: el mapa no gasta azar.
  - **`scenario.json`.** *Decidido por el responsable el 14/11/2026:*
    `parameters.chain = true` solo con la clave activa, como
    las secciones opcionales de las lecturas (`chimeras`, `index_hopping`),
    de modo que las pruebas de identidad no se tocan (criterio de cierre de
    la entrega 10). *Alternativa descartada:* publicar siempre `chain`, como
    `haplotypes`; cambia `scenario.json` de todos los escenarios y obliga a
    rehacer las huellas de las tres pruebas de identidad.
  - **Formato** (el de UCSC, <https://genome.ucsc.edu/goldenPath/help/chain.html>).
    Cada cadena es una línea `chain score tName tSize tStrand tStart tEnd
    qName qSize qStrand qStart qEnd id`, seguida de una línea `size dt dq`
    por bloque alineado (con el hueco que le sigue en el haplotipo, `dt`, y
    en la referencia, `dq`), la última solo con `size`, y una línea en
    blanco. Coordenadas **en base 0 y semiabiertas**, como manda el formato
    (el nombre de lectura va en base 1: hay que restar 1, y la guía lo
    dice). El **objetivo** (`t`) es el haplotipo y la **consulta** (`q`), la
    referencia: es el sentido en que `liftOver` y `CrossMap` llevan
    posiciones de `t` a `q`. `tStrand` es siempre `+`; con `qStrand` `-`,
    las coordenadas de `q` cuentan sobre la complementaria inversa: la
    posición `x` de la hebra directa es la `qSize − 1 − x`.
  - **Nombres.** `tName` es el del registro del FASTA de haplotipos,
    `individuo#copia#secuencia` (copia de 1 en adelante), y `tSize` su
    longitud; `qName` y `qSize`, los de la secuencia de `reference.fa`. Los
    identificadores no admiten blancos (solo letras, cifras y `_ . | + -`),
    así que los nombres nunca parten un campo.
  - **Orden, puntuación e identificador.** Las cadenas van por copia, por
    secuencia en el orden de la referencia y, dentro, primero la principal y
    después las demás por `tStart`. `score` es el número de bases alineadas
    de la cadena (la suma de sus `size`); `id`, 1, 2, … en el orden del
    fichero. *Propuesto por el implementador de E10* (no es formato que use
    nadie: `liftOver` no mira la puntuación).
  - **Las cadenas de cada haplotipo** (cada copia y secuencia):
    1. **La principal**, hebra `+`, sobre la misma secuencia de la
       referencia: todo lo que sigue en su sitio, de la primera a la última
       base alineada. Una deleción, pequeña o estructural, es un hueco en la
       referencia (`dt = 0`). **Lo nuevo** (lo que inserta un `INS`
       estructural y lo insertado por un cambio pequeño) es un hueco en el
       haplotipo (`dq = 0`) que ninguna cadena cubre. Una inversión es un
       hueco doble (`dt = dq =` longitud del cuerpo), que cubre su propia
       cadena. Una duplicación, en tándem o dispersa, es un hueco en el
       haplotipo justo detrás de su ancla, del tamaño de lo que añade, que
       cubren las cadenas de sus repeticiones añadidas; el cuerpo original
       de una de tándem sigue en la principal. *Alternativa:* partir la
       principal en cada estructural; `liftOver` da lo mismo y el fichero es
       más largo.
    2. **Una por inversión**, hebra `-`, de un solo bloque: su cuerpo, que
       dentro no lleva cambios pequeños (los anula, F1-EST-06).
    3. **Una por repetición añadida de una duplicación**: `copias − 1` en la
       de tándem, todas sobre su cuerpo; una en la dispersa, sobre su origen
       (el `ORIGIN` de su registro, que puede estar en otra secuencia: su
       `qName` es la del origen). Hebra `+`, o `-` si la duplicación es
       invertida (la marca `INVDUP` en las simbólicas, F1-EST-08). **Las
       copias de una duplicación apuntan al mismo origen** de la referencia:
       es la verdad, y el mapeador tiene ahí una ambigüedad legítima. Dentro
       de cada repetición van los cambios pequeños de su copia que se
       copiaron con el cuerpo (F1-EST-05) y la divergencia (F1-EST-07): sus
       cambios de base, dentro de los bloques; lo que inserta, como hueco en
       el haplotipo; lo que borra, como hueco en la referencia. Una cadena
       empieza y acaba en una base alineada: lo insertado en el borde de una
       repetición queda fuera de su cadena, como lo nuevo. Una repetición
       sin ninguna base alineada (toda borrada por la divergencia) no da
       cadena.
  - **Los cambios de base** (SNP, la parte sustituida de un cambio complejo,
    la divergencia) **no cortan los bloques**: el formato chain no anota
    las bases distintas, solo dónde está cada base. Una `N` se alinea como
    cualquier otra base.
  - **Alineamiento de los cambios pequeños: a la izquierda, como `bcftools
    norm`.** Cada cambio pequeño de la copia (un sitio de la matriz,
    generado, suministrado o privado, o el alelo de un microsatélite, que
    sustituye el tracto entero) se alinea con su tramo de la referencia así:
    1. se recorta el sufijo común más largo y después el prefijo común más
       largo (como al normalizar un registro, sin base de anclaje);
    2. si las dos partes que quedan miden lo mismo, se alinean base a base,
       sin hueco;
    3. si una queda vacía, es un hueco (una inserción o una deleción) que se
       **corre a la izquierda** mientras el haplotipo siga igual (la base de
       delante del hueco es igual a la última de las bases del hueco, que
       rotan), sin pasar del final del cambio anterior de la misma copia,
       pequeño o estructural, ni del principio de la secuencia. Es lo que
       hace `bcftools norm` con un registro, mirando solo esa copia. Un
       microsatélite que la copia lleva **como la referencia** no es un
       cambio y no frena nada (*corregido tras la revisión de la entrega
       10, hallazgo medio:* lo frenaba, y en un compuesto como
       `(AAG)n(G)n`, cuya tirada de `G` empieza en la última base del
       `(AAG)`, una `G` menos quedaba una base a la derecha de donde la pone
       `bcftools norm`). Dentro de un microsatélite, las unidades ganadas o
       perdidas van al principio de la tirada, y pasan a la base de anclaje
       si la tirada sigue en ella (como en ese compuesto). Ejemplo: en `GAAAAT`, el genotipo de la forma 2 `4 AA>A`, sin
       normalizar, borra la quinta base, pero su hueco es el de la segunda,
       la primera `A`, que es donde lo pone la verdad (`1 GA>G`);
    4. si las dos quedan con bases y distinta longitud (un cambio complejo),
       el hueco va al principio de lo que queda, sin correrlo más, y el
       resto se alinea base a base.
    En una repetición añadida, la misma regla con el cuerpo (o el origen)
    como contexto: el hueco no sale de la repetición; en una invertida, lo
    alineado sobre el cuerpo se refleja. Los *indels* de la divergencia van
    donde se sortearon (F1-EST-08), sin correrlos: no están en la verdad.
    *Alternativa:* no correr nada (cada hueco en el sitio del cambio tal
    como se aplica), más simple, pero un genotipo de la forma 2 sin
    normalizar o un microsatélite dejarían el hueco donde no lo pone la
    verdad normalizada.
  - **Cambios de una copia que se combinan** (*precisado tras la revisión
    de la entrega 10*). Cada cambio se alinea **por separado**, tal como se
    aplica a la copia (un sitio de la matriz por locus y el alelo de cada
    microsatélite). Cuando varios cambios de una misma copia se combinan en
    uno distinto (genotipos de la forma 2 o cambios de la forma 3 sin
    normalizar, un locus compuesto que se reescribe, dos microsatélites
    pegados que la copia lleva cambiados los dos, o un microsatélite que
    absorbe cambios suministrados), la verdad escribe su combinación
    normalizada, que puede ser otro cambio en otro sitio, o ninguno si la
    copia queda como la referencia (una copia nula, F1-VER-07), y la cadena
    sigue mostrando los cambios uno a uno. *Precisado tras la revisión de la
    versión 0.5.0 (hallazgo menor):* hasta la versión 0.5.3 pasaba también
    **sin nada suministrado**, con la regla de la inserción justo antes del
    ancla (caso límite 18), que fundía una inserción y el sitio que empieza
    en la base siguiente si una copia llevaba los dos: los sitios de
    frecuencia 1 `102 A>AAT` y `103 ATG>A` eran en la verdad el SNP `105
    G>A`, y en la cadena dos bases nuevas y dos borradas (lo generado y las
    privadas lo daban solos en 3 de 5200 escenarios al azar en esa
    revisión). *Desde la 0.6.0* (04/12/2026, F1-VER-02) la verdad los
    escribe separados, `102 A>AAT` y `103 ATG>A`, como la cadena
    (comprobado: al normalizarlos no se pisan). Sin nada suministrado solo
    siguen fundidos cuando el sitio de detrás acaba fundido con un
    microsatélite (la excepción de F1-VER-02, el caso límite 117: la verdad
    da la copia como la referencia, y la cadena, los cambios uno a uno) o
    cuando una copia queda como la referencia al fundirlos (la regla de los
    registros que se anulan de F1-VER-02, decidida el 05/12/2026: la
    inserción justo delante de un registro de microsatélite).
    Ejemplos: los genotipos `58
    TTT>T` y `62 T>TT` de una copia, que la verdad funde en `54 GT>G`,
    salen en la cadena como un hueco de dos bases en la referencia y otro
    de una en el haplotipo; una copia nula en un compuesto que absorbió una
    inserción sale con un hueco de cada lado. El haplotipo que se rehace
    desde la cadena es el mismo; lo que cambia es qué bases se toman por
    nuevas o borradas, y estas pueden caer fuera de todo registro de la
    verdad que lleve esa copia. *Alternativa (no hecha, decisión del
    responsable si se quiere):* alinear juntos los cambios de una copia que
    se combinan, como la verdad.
  - **Lo que no expresa:** el tartamudeo, los errores de secuenciación y las
    quimeras, que son de las lecturas y no del haplotipo. El segundo trozo
    de una quimera se lleva a la referencia con su propio haplotipo (el
    último campo del nombre, F1-LEC-08).
  - **Cómo se comprueba** (casos límite 118 a 123). Un **juez propio** en
    las pruebas, independiente del código que construye el mapa, que lee
    solo lo publicado (`reference.fa`, el FASTA de haplotipos, la verdad y
    las cadenas): (1) **formato**: cabeceras de 13 campos, sumas de
    bloques y huecos iguales a `tEnd − tStart` y `qEnd − qStart`, nombres y
    longitudes iguales a los de los dos FASTA, `tStrand` `+`, identificadores
    distintos; (2) **partición**: cada base del haplotipo está como mucho en
    un bloque de una cadena; (3) **reconstrucción**: rehace cada haplotipo
    desde la referencia y sus cadenas (cada base de bloque, la de la
    referencia, complementada en `-`) y lo compara con el FASTA; cada base
    distinta y cada base fuera de todo bloque ha de estar explicada por la
    verdad (un registro que lleva esa copia y cubre su posición en la
    referencia, o el cuerpo o el origen copiados) o por la divergencia, sin
    pasar en total de lo que cuenta `scenario.json`
    (`divergence_base_changes`). Esta explicación por la verdad solo vale
    sin cambios de una copia que se combinan (punto anterior): con ellos,
    una base nueva o borrada puede caer fuera de todo registro de la copia,
    y los escenarios del juez no los llevan, salvo dos microsatélites
    pegados cambiados en la misma copia, cuyo registro cubre las dos
    tiradas (también pueden llevar, sin que nada lo impida, una inserción
    fundida con el sitio de detrás: hasta la versión 0.5.3 en cualquier
    sitio, y desde la 0.6.0 solo si ese sitio acaba fundido con un
    microsatélite o si una copia queda como la referencia al fundirlos,
    F1-VER-02; hoy no tropiezan con ella); (4) **estructurales**: por cada inversión
    que lleva la copia, una cadena `-` sobre su cuerpo; por cada
    duplicación en tándem, `CN − 1` cadenas sobre su cuerpo, y por cada
    dispersa una sobre su `ORIGIN`, con la hebra que dice su secuencia (o
    `INVDUP`); (5) **alineamiento a la izquierda**: la posición de cada
    hueco de un *indel* es la que da `bcftools norm -m -any` al registro de
    esa copia, cuando ningún otro cambio de la copia lo frena ni se combina
    con él. `liftOver` y
    `CrossMap` no están en las puertas: no son dependencias (y Python
    tampoco lo es).
- **F1-VER-10 (E14). Lista de microsatélites.** *Decidido por el
  responsable el 05/12/2026* (paso E14.1 del planteamiento de las
  peticiones del estudio de evaluación, PE-9 (a)): aprobada la propuesta
  entera, con la opción recomendada en las cuatro elecciones, cada una con
  su alternativa descartada.
  Opcionalmente, un fichero con **todos los tractos detectados** en la
  referencia (F1-SSR-01) y lo que fue de cada uno: si quedó como
  microsatélite de la verdad, y con cuántos sitios de la matriz absorbidos,
  o si se retiró (F1-SSR-05). Responde a dos peticiones del estudio: la 9,
  qué tractos se retiraron (`counts.microsatellites.retired` solo dice
  cuántos, y un tracto retirado no desliza ni tartamudea en ningún
  individuo), y la 10, dónde está el tracto dentro de un registro fundido
  con otro cambio, y cuáles son los microsatélites sin registro en la
  verdad porque todas las copias llevan el alelo de la referencia (donde un
  llamador puede dar un falso positivo de longitud). Describe la referencia
  y la verdad, no las lecturas.
  - **Activación y nombre.** `write_tracts = true` en
    `[microsatellites]` (falso por omisión), como `write_events` en
    `[reads.stutter]` (F1-LEC-11), y el fichero `microsatellites.tsv` en el
    directorio de salida, junto a `truth.vcf.gz`, **sin comprimir** (una
    línea por tracto: 720 tractos en R1, medido el 05/12/2026 con la
    versión 0.6.0). Al ir dentro de la sección, no se puede pedir sin
    `[microsatellites]` y no hace falta un error para ese caso. Se escribe
    también con `--no-reads`. *Alternativa descartada:* `microsatellites = true` en
    `[output]`, junto a `haplotypes` y `chain`; exige una regla más
    (`[output] microsatellites` necesita la sección `[microsatellites]`) y su
    clave en `scenario.json` no puede ser `parameters.microsatellites`, que
    ya es la sección.
  - **Sin la clave**, o con `false`, no se escribe nada más y ningún byte
    cambia. Con ella, todo lo demás sale idéntico byte a byte salvo la clave
    de `scenario.json` del punto siguiente: la lista no gasta azar. El
    fichero es idéntico con cualquier número de hilos y existe siempre que
    se pide, aunque solo tenga la cabecera (ningún tracto detectado).
  - **`scenario.json`.** `parameters.microsatellites.write_tracts = true`
    solo con la clave activa, como `parameters.reads.stutter.write_events`,
    de modo que sin ella `scenario.json` no cambia y las pruebas de
    identidad no se tocan.
  - **Formato y coordenadas.** Columnas separadas por
    tabuladores, con una línea de cabecera con sus nombres (sin `#`, como
    la tabla de tartamudeo). Coordenadas en la referencia final
    (`reference.fa`: la simulada con lo plantado, o la suministrada), **en
    base 1 y cerradas**, como la verdad, la tabla de tartamudeo,
    `counts.microsatellites.planted_not_detected` y la lista de tramos de
    homocigosis. *Alternativa descartada:* BED (base 0, semiabierto, sin cabecera),
    que `bedtools` lee tal cual; se pasa de una forma a otra restando 1 al
    inicio.
  - **Columnas.** Todas salen de lo que el código ya sabe al clasificar
    (`microsatellite::classify`, `src/microsatellite.rs`), que hasta la
    0.6.0 solo publicaba los recuentos. `anchor` y `reference_units` se
    deducen de las demás y se publican igual: unen con la tabla de
    tartamudeo y evitan contar mal las unidades de un fundido (petición
    10). *Alternativa descartada:* quitarlas.

    | Columna | Qué es | De dónde sale |
    |---|---|---|
    | `sequence` | Secuencia de la referencia | El identificador en `reference.fa` de la secuencia del tracto (`Tract::seq`) |
    | `anchor` | Base de anclaje: la anterior al tracto (F1-SSR-02), siempre `start − 1`. Es la `POS` del registro del microsatélite cuando tiene registro y no está fundido con un cambio que empieza antes, y la `repeat_position` de la tabla de tartamudeo (F1-LEC-11), con la que se une | `Tract::start` (la primera base del tracto en base 0 es el ancla en base 1) |
    | `start` | Primera base del tracto | `Tract::start + 1` |
    | `end` | Última base del tracto, incluida | `Tract::end` |
    | `motif` | El motivo: el `RUS` del tracto en su registro | `Tract::motif` |
    | `reference_units` | Unidades del tracto en la referencia, su longitud entre la del motivo, escritas como `RUC` (F1-SSR-06): el `RUC` del alelo de la referencia, decimal si no es entero | `Tract::units()`, con el formato de `RUC` (`repeat_info` en `src/vcf.rs`) |
    | `fate` | `locus` si quedó como microsatélite de la verdad, tenga registro o no (los cuenta `counts.microsatellites.loci`); `retired` si se retiró (los cuenta `counts.microsatellites.retired`) | La marca de retirada de `classify`, con las cinco causas de la guía (5.4): un locus que lo toca sin caber, un locus que toca dos tractos (una inserción justo entre dos tractos pegados que cabe en los dos retira los dos), frecuencias absorbidas que suman más de 1, alelos dados por copia mezclados con sorteados, o más de 256 alelos dados por copia |
    | `absorbed_sites` | Sitios de la matriz que absorbió como alelos suyos (F1-SSR-05), generados o suministrados; un locus compuesto cuenta sus sitios. 0 en un tracto retirado, cuyos sitios siguen en la matriz | Lo que `classify` suma en `counts.microsatellites.absorbed_sites`, contado por tracto |

  - **Un tracto que absorbe sitios** sigue siendo `locus`, con sus sitios
    en `absorbed_sites`: así las filas de `locus` cuadran con `loci` y la
    suma de la columna con `absorbed_sites`. *Alternativa descartada:* un
    tercer destino, `absorbed`, para los `locus` con algún sitio absorbido.
  - **Orden de las filas:** el de la detección, que es el de la referencia
    (las secuencias en el orden de `reference.fa` y, dentro, por `start`).
    Dos tractos no se pisan (F1-SSR-01).
  - **Recuentos que cuadran con `scenario.json`:** las filas son
    `counts.microsatellites.detected`; las de `locus`, `loci`; las de
    `retired`, `retired`; y la suma de `absorbed_sites`, `absorbed_sites`.
  - **Cómo se une con la verdad** (lo dirá la guía). El registro de un
    tracto `locus`, si lo tiene, es el registro con `RUS` cuyo `REF`
    contiene el tracto entero (de `start` a `end`); dentro de `REF`, el
    tracto ocupa las bases `start − POS + 1` a `end − POS + 1`, y con
    `RN=2` el orden de `RUS` es el de las filas. Un registro con `RUS` es
    **fundido** si su `POS` no es el `anchor` de su primer tracto (una
    deleción que acaba en el ancla), si su `REF` acaba después del `end` de
    su último tracto (una deleción anclada en la última base del tracto), si
    algún `ALT` que no es `*` no empieza por la primera base de `REF` (un SNP
    en el ancla) o si lleva más de un tracto (`RN > 1`). Son los que cuenta
    `counts.vcf_fused_records` entre los registros con `RUS` (comprobado en
    los casos 143 y 144 y en sus variantes); un sitio absorbido por el
    tracto es alelo del microsatélite y no lo funde. Un tracto `locus` sin registro
    con `RUS` es un microsatélite que todos llevan como la referencia
    (guía, 5.3), y tartamudea igual.
  - **Lo que no lleva** (contra la sobreingeniería; nadie lo pidió o ya
    está en la salida): la causa de la retirada, los alelos o frecuencias
    del abanico (están en la verdad), si el tracto se plantó, la `POS` del
    registro que lo contiene (se deduce como en el punto anterior) y los
    tractos plantados que no se detectaron (ya están en
    `planted_not_detected`).
  - **Casos límite 142 a 145**, con sus pruebas en la entrega 14: un tracto retirado, un microsatélite
    fundido con una deleción que acaba en su ancla, dos tractos pegados y
    una secuencia sin tractos.
  - **Cómo se comprueba** (paso E14.2 del planteamiento): los casos de las
    peticiones 9 y 10; los recuentos de arriba; dos jueces escritos aparte
    del detector del programa: las listas de `pvc` (el oráculo externo de
    F1-SSR-01, copiadas de su salida) frente al fichero, y un juez de la
    regla de F1-SSR-01 y F1-SSR-02 sobre `reference.fa` (cada fila la
    cumple y no falta ninguna repetición pura clara); sin la clave, todos
    los ficheros iguales a los del programa sin la lista (salvo la clave
    de `scenario.json`); el fichero igual con 1 y 8 hilos. Medido el
    05/12/2026 en R0 con haplotipos y cadenas: sin la clave, los 204
    ficheros idénticos byte a byte a los del código de antes de la lista
    (ya en la 0.7.0, con el texto nuevo de F1-SSR-03); con ella, 68 filas,
    igual con 1 y 8 hilos.

## 9. Lecturas

- **F1-LEC-01 (E1).** Lecturas Illumina pareadas por individuo, 2 × 150 pb por
  omisión, inserto normal 350 ± 20 pb truncado a [250, 450], a una cobertura
  media pedida; `reads/<individuo>_R1.fastq.gz` y `_R2`. *Origen:*
  REQ-WGS-01/05; perfil `resources/f4/gps-hiseqx-pcrfree-pe150-v1.json`.
  El número de parejas de cada individuo es `cobertura × L / (2 ×
  longitud de lectura)`, redondeado, con `L` la suma de las longitudes **en
  la referencia** de las secuencias que alcanzan el inserto mínimo; las
  parejas se sortean después sobre cada haplotipo. `insert_max` no pasa de
  1000 pb, el límite de la tecnología que simula el perfil (*corrección de
  la revisión de cierre; tope fijado por el responsable el 13/11/2026*: el
  muestreador guarda una tabla por longitud de inserto y un máximo
  desmesurado agotaba la memoria). **Cobertura cero** (caso límite 40;
  *corrección de la revisión de cierre, 13/11/2026*):
  `counts.zero_coverage_sequences` de `scenario.json` lista las secuencias
  de las que no salió ninguna pareja sorteada en ningún individuo. Se
  decide por lo realizado y no por la longitud de la referencia, porque los
  *indels* y los estructurales alargan o acortan cada copia: una secuencia
  algo más corta que el inserto mínimo puede dar lecturas si alguna copia
  lo alcanza, y una algo más larga puede no darlas (con muy poca
  cobertura, también por azar). **El segundo trozo de una quimera cuenta**
  (*decidido por el responsable el 15/11/2026*, opción (a) del hallazgo B-1
  de la revisión de la versión 0.5.0; caso límite 132): una secuencia de la
  que solo salen segundos trozos de quimeras (F1-LEC-08) tiene lecturas,
  porque el segundo trozo es el final de la molécula y siempre sale en una,
  así que no está en la lista. Hasta la versión 0.5.0 solo contaba la
  secuencia del primer trozo, y con quimeras una secuencia más corta que el
  inserto mínimo salía «sin cobertura» aunque hubiera lecturas enteras con
  sus bases. *Alternativa descartada:* dejar el recuento y decir en la
  guía que no cuenta los segundos trozos.
  **Aviso por volumen de lecturas** (*decidido por el responsable el
  14/11/2026*, PP-4 (c) del planteamiento de los pendientes). La cobertura
  no tiene tope: un panel muy profundo es un uso legítimo. Pero una errata
  (`coverage = 3000` por `30`) multiplica el tiempo y el disco, y con salto
  de índice o contaminación también la memoria (24 bytes por pareja que
  sale, F1-LEC-09; medido: de 12 a 73 MB con 20 individuos a 300× sobre
  100 kb y contaminación total). Por eso, si las **bases de lectura
  estimadas**, `cobertura × longitud de la referencia × individuos` (la
  longitud es la suma de las secuencias, la misma del aviso de F1-REF-01),
  pasan de **3·10^10** (diez veces R1, unos 22 GB de FASTQ con las calidades
  por omisión), `gps run` escribe un aviso en `stderr` con la estimación y
  el umbral, y simula igual. Como los avisos de tamaño (F1-REF-01,
  F1-IND-01): no cambia ningún byte de la salida ni de `scenario.json`;
  exactamente en el umbral no hay aviso; no hay clave para cambiar el
  umbral; en el lote sale por el `stderr` del lote con el id del escenario.
  Sin lecturas (sin `[reads]` o con `--no-reads`) no hay aviso. Caso límite
  104.
  **Aviso del inserto** (*decidido por el responsable el 04/12/2026*, PE-4
  (a) del planteamiento de las peticiones del estudio de evaluación, con un
  umbral del 1 %; peticiones 4 y 5). La longitud del inserto es un normal de
  media `insert_mean` y desviación `insert_sd` redondeado a enteros y
  truncado a `[insert_min, insert_max]`, y el muestreador pesa cada longitud
  además por las posiciones donde cabe el fragmento en cada haplotipo
  (`S − L + 1` en uno de `S` bases). Así, la media que sale puede alejarse
  de la pedida: una media fuera de los límites o cerca de un borde se
  recorta (570 ± 100 con los límites por omisión da unos 403), y en secuencias de
  pocos cientos de bases sale más corta (unas `σ² / (S − μ)` bases: 347,35
  con 500 pb y el inserto por omisión). Por eso, si la **media esperada**
  —la de ese peso calculado sobre las secuencias de la referencia, una vez
  por escenario— se aleja de `insert_mean` más de un 1 % de `insert_mean`,
  `gps run` escribe un aviso en `stderr` con las dos cifras y simula igual.
  Compara la media esperada, no la pedida con los límites: una media dentro
  de los límites pero recortada por el borde también avisa. Como los avisos
  de tamaño: no cambia ningún byte de la salida ni de `scenario.json`; no
  hay clave para cambiar el umbral; en el lote sale por el `stderr` del lote
  con el id del escenario. Sin lecturas (sin `[reads]` o con `--no-reads`)
  no hay aviso; con `[reads]` se calcula igual aunque la cobertura sea 0.
  Tampoco lo hay si ninguna longitud con peso representable cabe en ninguna
  secuencia, porque no hay media esperada: lo dice el aviso de cero
  parejas, el siguiente. Se
  calcula sobre la referencia, no sobre cada copia, y el aviso lo dice: los
  *indels* y los estructurales de una copia no lo mueven, y con
  estructurales en secuencias de pocos cientos de bases lo que sale puede
  alejarse de la cifra del aviso. *Alternativas descartadas:* un error (impediría
  un inserto recortado a propósito, que es una configuración válida) y
  publicar la media realizada en `scenario.json` (el inserto de cada pareja
  ya está en su nombre). Caso límite 139.
  **Aviso de cero parejas** (*decidido por el responsable el 21/12/2026*,
  PC-4 del planteamiento del cierre; caso límite 148). Si ninguna longitud
  del inserto con peso representable cabe en ninguna secuencia de la
  referencia (una secuencia de 260 pb con `insert_mean = 450` e
  `insert_sd = 1`, cuya longitud más corta con peso es 412), no sale
  ninguna pareja y el aviso del inserto calla. Hasta la 0.7.0 solo lo decía
  `counts.zero_coverage_sequences`. Desde la 0.8.0, con `[reads]` y
  cobertura mayor que 0, `gps run` escribe un aviso en `stderr` con la
  causa y las cifras (la longitud más corta con peso, el inserto pedido,
  sus límites y la secuencia más larga) y simula igual. Como el del
  inserto, se calcula sobre la referencia, una vez por escenario: si los
  *indels* o los estructurales alargan alguna copia hasta esa longitud,
  pueden salir parejas de ella, siempre que su secuencia alcance
  `insert_min` en la referencia (si ninguna lo alcanza, el número de
  parejas es 0), y el aviso lo dice; al revés, si los acortan hasta que no
  cabe ninguna longitud, no sale ninguna pareja y este aviso calla
  (*precisión de la revisión de la entrega 15*). Como los avisos de
  tamaño: no cambia ningún byte de la salida ni de `scenario.json`; en el
  lote sale por el `stderr` del lote con el id del escenario. Sin lecturas
  (sin `[reads]` o con `--no-reads`) o con cobertura 0, no hay aviso.
  *Alternativa descartada:* un error (una referencia con secuencias cortas
  y un inserto largo no es una configuración inválida si las lecturas no
  importan).
  **Cómo se reparten las parejas entre secuencias** (*precisión del
  21/12/2026*, a partir del informe de lecturas del estudio de evaluación;
  documenta lo que el código hace, no cambia nada). Cada pareja sortea su
  longitud de fragmento `F` y después una posición entre todas las de las
  copias donde cabe: una secuencia de `S` bases recibe fragmentos de
  longitud `F` en proporción a `S − F + 1`, no a `S`, y ninguno más largo
  que ella. El número de parejas, en cambio, sale de `L`, la suma de las
  `S` de las secuencias que alcanzan `insert_min`. Así, todas las bases de lectura caen dentro de las secuencias y la
  profundidad media sobre todas las bases es la pedida, pero la de una
  posición depende de dónde está: en el interior de cualquier secuencia (a
  una longitud de fragmento o más de cada extremo) es la misma en todas, en
  torno a `cobertura × Σ S / Σ (S − F + 1)`, por encima de lo pedido, y
  baja en las `F` primeras y últimas bases de cada una. Con secuencias
  largas la diferencia no se nota; con muchas cortas, sí. Medido el
  21/12/2026 con la 0.8.0, a 30×, 4 diploides, inserto por omisión y
  profundidad contada desde el origen de los nombres de lectura: con 500
  secuencias de 1000 pb, 46,0 en el interior (la cuenta da 46,1), 7,8 en
  las 100 primeras y últimas bases y 30,0 en media; con 100 de 5000 pb,
  32,2 en el interior (32,3); con 100 de 1000 pb y 20 de 10 000 pb, 34,9 en
  el interior de todas, 22,7 de media en las cortas y 33,7 en las largas; con
  una de 1 Mb, 30,0. Sin PCR, la profundidad de una posición es casi de
  Poisson (varianza entre media de 0,98 a 1,00 en esos escenarios); la PCR
  la dispersa más (1,25 con `duplicate_fraction = 0.1`, 10 ciclos y
  eficiencia 0,9), y una `gc_curve` no neutra la hace depender del GC de
  cada tramo (F1-LEC-06). *Alternativa descartada:* repartir las parejas
  en proporción a `S` (cambiaría las lecturas de todos los escenarios).
- **F1-LEC-02 (E1).** Errores de secuenciación y calidades con la curva del
  perfil anterior; se pueden desactivar. Una N de la plantilla sale como `N` con
  calidad 0. *Origen:* REQ-DAT-72/73.
  **Desde E8b** (*decidido por el responsable el 13/11/2026*, tras hallarlo
  el redactor de la guía en la entrega 8): las calidades **varían por lectura
  y por base** alrededor de esa curva, y la probabilidad de error de cada
  base sale de **su** calidad. Hasta E8, todas las lecturas de un fichero
  llevaban la misma cadena de calidades, y un llamador no podía distinguir
  una base dudosa de una buena.
  *Propuesto por el implementador de E8b y decidido por el responsable el
  13/11/2026* (los puntos 3 y 4, los niveles y la corrección del error
  medio, los decidió el responsable sobre la propuesta):
  1. **Modelo.** La calidad de cada base parte de la de la curva en su
     ciclo, más un desplazamiento **de la lectura** (uno por compañera) y
     otro **de la base**, los dos normales redondeados al entero e
     independientes, y se lleva a uno de los **niveles** del punto 4. Una
     base que no es `N` yerra con probabilidad `10^(−Q/10)` del nivel que
     se escribe. *Alternativa descartada:* fluctuación correlacionada a lo
     largo de la lectura (tramos malos) o una distribución empírica por
     ciclo, como ART; más realistas, pero más complejas y sin datos propios
     con que calibrarlas.
  2. **Parámetros.** `quality_read_sd` y `quality_base_sd` en `[reads]`,
     desviaciones típicas en Phred, cada una **0 exacto o en `[0,01,
     10]`**; por omisión **1,5 y 2,5**. *Corrección de la revisión de
     cierre (13/11/2026):* una desviación positiva menor que 0,01 se
     rechaza, porque un desplazamiento sin anchura deja el error esperado a
     escalones y la corrección del punto 3 no cumple su tolerancia (con
     10^−12, hasta un 13 % más de errores que la curva); con 0,01 la cumple
     (medido: 1·10^−9 como mucho). *Alternativa descartada:* valores mayores, más cercanos
     a la dispersión de un HiSeq X real.
  3. **El error medio de cada ciclo es el de la curva** (*decidido por el
     responsable*). Sin corrección, la dispersión subía el error medio un
     26 % por la convexidad de `10^(−Q/10)`, y los niveles lo movían más.
     Por eso el desplazamiento de la base no tiene media 0: para cada valor
     `c` de la curva, su centro `δ_c` hace que el **error esperado** de una
     base de ese ciclo, calculado sobre las tablas que se sortean de verdad
     (los dos desplazamientos con su redondeo y su cuantización, los
     niveles y los umbrales de error), sea `10^(−c/10)`. Se busca por
     bisección en `[−60, 60]` Phred, sin azar, una vez por valor distinto de
     la curva, al crear el muestreador de cada individuo; con `base_sd = 0`,
     el desplazamiento de la base es `⌊δ_c⌋` o `⌊δ_c⌋ + 1` con probabilidad
     la parte fraccionaria. **Tolerancia:** el error esperado coincide con
     el de la curva a menos de **10^−7 en relativo** (medido: 4·10^−9 como
     mucho, con las dispersiones de omisión, de 2 y 4 y de 10 y 10); en una
     simulación, el error observado de cada compañera queda a menos de un
     1 % del de la curva en un fixture con un 0,6 % a un 16 % de errores.
     Con los valores por omisión, `δ_c` va de 1,0 a 1,2 Phred, así que la
     calidad media ya no sigue la curva: la curva fija el error medio, no
     la calidad media. En R0, 121 954 errores frente a 121 174 con la curva
     fija. Una curva cuyo error queda fuera del alcance de los niveles
     (`c ≤ 2` o `c ≥ 41`) se queda en el extremo del intervalo.
  4. **Niveles** (*decidido por el responsable*). Las calidades de las
     bases que no son `N` se escriben en los niveles **2, 12, 22, 27, 32,
     37 y 41** (`#`, `-`, `7`, `<`, `A`, `F` y `J`), los que se observan en
     los FASTQ de un HiSeq X. Es una aproximación a los niveles observados,
     no la tabla de Illumina, que no tenemos. **Regla:** el nivel más
     cercano, con los empates hacia arriba; en tramos, hasta 6 → 2; de 7 a
     16 → 12; de 17 a 24 → 22; de 25 a 29 → 27; de 30 a 34 → 32; de 35 a 38
     → 37; desde 39 → 41. Una `N` de la plantilla sale con calidad 0 sin
     gastar azar, como antes. Los niveles comprimen mejor que las calidades
     sueltas (las lecturas de R0 ocupan 111 MB, frente a 159 MB sin niveles
     y 67 MB con la curva fija).
  5. **Sin errores** (`errors = false`), las calidades **siguen variando**
     igual: `errors` quita los errores, no el modelo de calidad, y quien
     quiera la curva fija pone las dos desviaciones en 0. *Alternativa
     descartada:* curva fija sin errores, que mezcla dos controles en uno.
  6. **Las dos desviaciones en 0** dan la salida de antes de E8b byte a
     byte: la curva fija, sin niveles, sin corrección, sin gastar azar y sin
     claves nuevas en `scenario.json`. Si alguna es positiva,
     `scenario.json` publica `parameters.reads.quality` con las dos
     desviaciones y los niveles. Las calidades salen del flujo de las
     lecturas de cada individuo; con quimeras, la pareja descartada las
     sortea igual, de modo que activar las quimeras, el salto de índice o la
     contaminación sigue sin cambiar las parejas no afectadas. Como el flujo
     de las lecturas también sortea las moléculas, las calidades variables
     cambian a propósito todas las lecturas, también las familias de PCR y
     los tartamudeos de cada molécula, pero no la verdad, la referencia ni
     los haplotipos.
  7. **R1 y R2 independientes**: cada compañera sortea su desplazamiento.
     *Alternativa descartada:* una parte común a la pareja (el mismo grupo
     en la celda), más realista y de coste igual.
  8. **Sorteo** (decisión técnica de la raíz, por rendimiento). El
     desplazamiento de la lectura se sortea con 53 bits, una vez por
     compañera. Para cada valor de la curva y cada desplazamiento de la
     lectura hay una fila precalculada con los umbrales acumulados, sobre
     2^32, de los siete niveles. Cada base que no es `N` gasta **una sola
     palabra** de 64 bits: los 32 bits bajos eligen el nivel en la fila y
     los 32 altos deciden el error, con umbral `round(10^(−Q/10) · 2^32)`.
     Para el nivel 41 (`10^−4,1 ≈ 7,9·10^−5`) el umbral es de unos 339 000,
     y la probabilidad se desvía menos de 2·10^−6 en relativo. La
     corrección del punto 3 se calcula con esos mismos umbrales. Con la
     curva fija, el error sigue sorteándose como antes (53 bits, una
     palabra por base).
  9. **La base sustituta sale de la misma palabra** (*decidido por el
     responsable el 13/11/2026*, opción (b) del hallazgo C-3 de la revisión
     de cierre). Con las calidades variables, si los 32 bits altos `h`
     deciden un error (`h < T`, con `T` el umbral del nivel), la base
     sustituta es la `h mod 3`-ésima de las otras tres, sin gastar otra
     palabra. Así `errors = false` gasta el mismo azar que con errores, y
     el mismo escenario con y sin errores da las mismas parejas, nombres,
     calidades, tartamudeo, familias de PCR, quimeras, salto y
     contaminación: solo cambian las bases erradas. Es lo que permite ver
     qué lecturas tartamudean repitiendo el escenario sin errores. La
     decisión de errar no cambia, así que la calibración del punto 3 queda
     igual; la elección entre las tres bases se desvía de 1/3 como mucho en
     `1/T` (menos de 3·10^−6 en el nivel 41), porque condicionado al error
     `h` es uniforme en `[0, T)` e independiente del nivel. Hasta entonces
     la sustitución gastaba una palabra más, y sin errores se sorteaban
     otras moléculas desde el primer error. Cambian los FASTQ con errores y
     calidades variables; la curva fija (las dos desviaciones en 0) sigue
     gastando aparte, como antes de E8b, y en ella `errors = false` sigue
     dando otras parejas. *Alternativa descartada:* un flujo de azar propio
     para los errores, que valdría también con la curva fija, pero rompería
     la identidad del punto 6.
  10. **El tartamudeo clonal por individuo** (*decidido por el responsable
     el 13/11/2026*, opción (d) del mismo hallazgo): con PCR,
     `individuals[i].clonal_net_steps_written` de `scenario.json` da los
     pasos clonales netos escritos de cada individuo (por pareja y tracto,
     de las parejas que sorteó), y su suma es
     `counts.pcr.clonal_net_steps_written`. Publicar qué lectura tartamudeó
     (opción (c)) quedó aplazado por el responsable el 13/11/2026.
     *Enmendado (14/11/2026, PP-11 (b) del planteamiento de los
     pendientes):* desde E10 se publica, opcionalmente, en un TSV por
     individuo con una fila por pareja y tracto que tartamudeó, con los
     pasos sin PCR y los clonales (F1-LEC-11). Este recuento por individuo
     sigue igual: el número de filas del TSV con pasos clonales es
     `clonal_net_steps_written` (caso límite 112).
- **F1-LEC-03 (E1).** El nombre de cada lectura dice su **origen verdadero**:
  individuo, copia, secuencia, posición de inicio y hebra (decisión D9).
  **Longitud del nombre** (*decidido por el responsable el 14/11/2026*,
  PP-3 (c) del planteamiento de los pendientes). El nombre (sin la `@` del
  FASTQ) no pasa de **254 caracteres**, el máximo que admiten SAM y BAM
  para el nombre de una lectura; con identificadores de individuo o de
  secuencia muy largos, `samtools` rechazaría el fichero alineado. Los
  identificadores no tienen longitud máxima. Antes de escribir la primera
  lectura de cada individuo, `gps run` calcula la longitud más larga que
  puede tener un nombre suyo: sus identificadores y, en cada campo
  numérico, el valor más alto posible con sus haplotipos y su número de
  parejas, **haplotipo a haplotipo** (la copia, el identificador de la
  secuencia y las dos posiciones con las cifras de la longitud de ese
  haplotipo, entre los que dan parejas; la pareja y la familia de PCR, con
  su número de parejas; en una quimera, además el segundo trozo con lo
  mismo de cualquiera de sus haplotipos y la unión más larga). *Corregido
  tras la revisión de la entrega 9:* sumar por separado el identificador de
  secuencia más largo y las cifras del haplotipo más largo rechazaba con
  varios caracteres de margen una secuencia de identificador largo y pocas
  bases junto a otra de identificador corto y muchas. Si pasa de 254, la ejecución falla con un
  error que nombra al individuo, esa longitud y el límite, y no deja salida
  (F1-LOT-01); en el lote, la fila queda `failed`. Lo que se pierde es, como
  mucho, el tiempo de la verdad y los haplotipos. Es una cota: supone que
  alguna lectura reúne a la vez las posiciones, la pareja y la familia con
  todas sus cifras. Casi siempre las reúne (en las pruebas del borde, el
  nombre más largo escrito mide justo la cota); si no, se rechaza un
  escenario cuyo nombre más largo habría quedado unas cifras por debajo de
  254. Pasa sobre todo con un haplotipo corto de identificador largo, del
  que salen pocas parejas (medido en la revisión de la entrega 9: cota 254,
  nombre más largo escrito 252). Con salto de índice o contaminación,
  la pareja recibida lleva el nombre del donante, que ya se comprobó en el
  donante. Caso límite 103. *Alternativas descartadas:* rechazar al validar
  solo lo que ya no cabe con una cifra por campo (deja pasar casi todo lo
  que falla) y un tope de 60 caracteres a los identificadores (rechaza
  entradas que funcionan y cambia un formato público).
- **F1-LEC-04 (E1).** Sin errores, cada lectura es un trozo exacto del
  haplotipo que dice su nombre.
  **En una quimera (desde E7b, aceptado por el responsable el 12/11/2026),**
  el origen verdadero lo da el nombre **completo**, incluido su último
  campo: los inicios de R1 y R2 son los de la molécula en el haplotipo del
  primer trozo, como sin quimera, y el último campo dice dónde empieza el
  segundo trozo y cuántas bases tiene el primero (F1-LEC-08). Una lectura
  que cae entera en el segundo trozo no está, por tanto, en la posición que
  dicen los campos de siempre: quien lea solo esos campos debe descartar las
  parejas cuyo último campo no es `-`.
- **F1-LEC-05 (E2).** **Tartamudeo sin PCR**: por molécula y tracto, con tasa
  por longitud de motivo y por la tirada ininterrumpida más larga y pasos de
  −3, −2, −1 y +1 unidades; las dos lecturas de una pareja ven lo mismo.
  *Precisión del 04/12/2026* (petición 8 del estudio de evaluación;
  documenta lo que el código hace): las unidades de la tirada se cuentan en
  cualquier rotación del motivo, como en el deslizamiento (F1-SSR-03), y el
  paso se aplica al principio de esa tirada.
  *Origen:* REQ-DAT-75 a 79; DTC-090, DTC-093; `design/archivo/calibracion-tartamudeo-0.1.md`.
  **Desde E10** (*decidido por el responsable el 14/11/2026*, PP-11 (b)):
  lo que tartamudea cada pareja, tracto a tracto, se puede publicar en
  `reads/<individuo>_stutter.tsv` (F1-LEC-11). `scenario.json` sigue dando
  los totales: `stutter_events` cuenta **sucesos** (uno por pareja y tracto
  con paso), no unidades; `stutter_evaluated`, los tractos evaluados.
- **F1-LEC-06 (E3).** **PCR**: familias de duplicados muestreadas hacia atrás
  desde la fracción de duplicados pedida, sesgo por composición y tartamudeo
  heredado dentro de la familia; la fracción realizada se anota. *Origen:*
  DTC-091, DTC-092, DTC-093, DTC-099. *Propuesto por el implementador de E3
  y aceptado por el responsable el 9/11/2026:* sección `[reads.pcr]` (fracción, ciclos y
  eficiencia obligatorios; ciclos explícitos, curva de GC y multiplicador de
  homopolímeros opcionales); tamaño máximo de familia (64) e intentos por
  composición (8) fijos; sin clases de eficiencia ni sustitución de la
  probabilidad por ciclo; el tartamudeo clonal actúa solo con
  `[reads.stutter]` (sin él no hay tartamudeo de ninguna clase) y el
  multiplicador lo exige; cada duplicado sortea su hebra; con PCR el nombre
  de lectura lleva un noveno campo, la familia (el número de su primera
  pareja); un tracto sin probabilidad de resbalar no entra en la genealogía
  ni gasta azar; la PCR tiene su propio flujo de azar, de modo que con y sin
  PCR a la misma semilla la verdad sale idéntica.
- **F1-LEC-07 (E7).** Opcionales: quimeras, salto de índice entre muestras y
  contaminación entre individuos. *Origen:* DTC-083, DTC-084. *Partido por el
  responsable el 12/11/2026:* las quimeras van en la entrega 7b y el salto de
  índice y la contaminación en la 7c.
- **F1-LEC-08 (E7b). Quimeras.** *Decidido por el responsable el 12/11/2026*
  (planteamiento, Q1 a Q4): modelo del programa viejo (con probabilidad
  `rate`, el fragmento conserva su prefijo y le pega un segundo trozo del
  resto de su longitud, al azar en cualquier copia y secuencia del mismo
  individuo, sin solapar ni tocar el primero en la misma copia). Se decide
  **por fragmento**: con PCR, todos los duplicados de una familia heredan la
  quimera. El nombre de la lectura lleva **un campo más** cuando las
  quimeras están activas (`-`, o copia, secuencia, inicio y punto de unión
  del segundo trozo). Los microsatélites de cada trozo se buscan en la copia
  de la que viene ese trozo; el tartamudeo clonal heredado, solo en el
  primero. Si no hay sitio para el segundo trozo, el fragmento queda sin
  quimera y se cuenta. *Propuesto por el implementador de E7b y aceptado
  por el responsable* (12/11/2026):
  - **Configuración:** sección `[reads.chimeras]` con `rate` obligatoria en
    [0, 1]. `rate = 0` equivale a no poner la sección: ni campo nuevo en el
    nombre, ni claves nuevas en `scenario.json`, ni azar gastado (bytes
    idénticos). *Alternativa:* una clave `chimera_rate` dentro de `[reads]`.
  - **Formato del campo:** es el último del nombre (detrás de la familia, si
    hay PCR). Vale `-` o `copia,secuencia,inicio,unión`, separados por
    comas para que sea **un solo campo** (un identificador de secuencia no
    admite comas ni dos puntos): `inicio` es la primera base del segundo
    trozo en su haplotipo, en base 1, y `unión` es `b`, las bases del primer
    trozo. *Alternativa:* separarlos con dos puntos, como proponía el
    planteamiento, y que el nombre tenga cuatro campos más en las quimeras y
    uno en las demás.
  - **Inicios de R1 y R2 en una quimera:** no cambian. Siguen diciendo dónde
    empieza la molécula y dónde acaba contada desde su final, en el
    haplotipo del primer trozo y como sin quimera (igual que con
    tartamudeo). Así el nombre basta para reconstruir la quimera sin
    ambigüedad: el inserto `L` es la distancia entre los dos inicios más una
    lectura; la molécula, las `unión` bases del haplotipo del primer trozo
    desde el inicio menor seguidas de `L − unión` bases del haplotipo del
    segundo trozo desde su `inicio`; y R1 y R2 son sus extremos en la hebra
    que dice cada una. El origen verdadero de la lectura derecha, si cae
    entera en el segundo trozo, empieza en `inicio + (L − unión) − longitud
    de lectura`. *Alternativa:* que cada inicio sea el de la base más a la
    izquierda de su lectura en el trozo donde cae (lo que sugería el
    planteamiento). Con solo cuatro valores en el campo no se puede saber
    entonces si la lectura derecha empieza en el primer trozo (cruza la
    unión) o en el segundo, y la reconstrucción sería ambigua; haría falta
    un quinto valor, la longitud del segundo trozo.
  - **Azar:** todo lo de una pareja quimérica después de la molécula
    (tartamudeo y errores) sale del flujo de las quimeras (ámbito `chimera`,
    por individuo), igual que su Bernoulli, su punto de unión y su segundo
    trozo; la hebra es la de la pareja descartada, que sale del flujo de las
    lecturas. Los flujos compartidos (lecturas, tartamudeo y PCR) avanzan
    exactamente como sin quimera: se sortea la pareja que habría salido y se
    descarta. Así, activar las quimeras **no cambia ninguna pareja no
    quimérica**, ni su tartamudeo ni sus errores, con cualquier referencia.
    *Alternativa:* sortear la quimérica con los flujos compartidos; las
    parejas siguientes cambiarían de tartamudeo y, si la quimera lee otro
    número de `N`, de errores y de molécula.
  - **Linaje de la PCR:** la genealogía de la familia se resuelve, como sin
    quimera, sobre la molécula original; en la quimérica se aplican solo los
    pasos netos de los tractos que caen en el primer trozo. El sesgo por
    composición (GC) y el tamaño de la familia también se calculan sobre la
    molécula original, porque la familia se abre antes que la quimera
    (limitación publicada). Los resbalones
    de la genealogía que publica `scenario.json` incluyen los de tractos que
    quedaron fuera del primer trozo.
  - **`scenario.json`**, solo con quimeras activas: en `parameters.reads`,
    `chimeras.rate`; en `counts.chimeras`, `rate_requested`, `molecules`
    (una por pareja sin PCR y una por familia con ella),
    `chimeric_molecules`, `chimeric_molecule_fraction_realized`,
    `chimeric_pairs` (duplicados incluidos),
    `chimeric_pair_fraction_realized` y `not_formed`; y por individuo,
    `chimeras` con `molecules`, `chimeric_molecules`, `chimeric_pairs` y
    `not_formed`.
- **F1-LEC-09 (E7c). Salto de índice y contaminación.** *Decidido por el
  responsable el 12/11/2026* (planteamiento, Q5 a Q7): una pareja que salta
  o contamina **conserva el nombre de su donante**, sin campo nuevo. Salto:
  cada pareja terminada salta con probabilidad `rate` a otro individuo al
  azar; una recibida no vuelve a saltar; los duplicados saltan cada uno por
  su cuenta; exige dos individuos o más. Contaminación pareja a pareja: cada
  receptor tiene una fracción sorteada en un rango, cada pareja propia se
  sustituye con esa probabilidad por una de otro individuo de su población,
  sin cantidad exacta y con la fracción realizada publicada; la pareja
  contaminante llega terminada y no pasa por la PCR del receptor
  (limitación publicada). Un donante indicado por receptor queda como mejora
  posterior (entró en la entrega 11: F1-LEC-10). Condición para entrar: bytes idénticos con 1 y con 8 hilos.
  *Propuesto por el implementador de E7c y aceptado por el responsable el
  12/11/2026:*
  - **Configuración:** sección `[reads.index_hopping]` con `rate`
    obligatoria en [0, 1], y sección `[reads.contamination]` con `min` y
    `max` obligatorios, `0 ≤ min ≤ max ≤ 1`: la fracción de cada individuo
    es uniforme en `[min, max]` (fija y sin gastar azar si son iguales), de
    un flujo propio por individuo. `rate = 0` y `max = 0` equivalen a no
    poner la sección: ni claves nuevas en `scenario.json`, ni azar gastado
    (bytes idénticos). El salto exige dos individuos o más en el escenario
    y la contaminación, dos o más en **cada** población (con la salvedad
    de los donantes indicados de F1-LEC-10); si no, error de
    configuración, solo con la sección activa. *Alternativa:* una
    distribución con nombre, como `individual_inbreeding = { model =
    "uniform", min, max }`; o permitir poblaciones de un individuo, que
    simplemente no se contaminan.
  - **De dónde sale la contaminante y qué pasa con la sustituida:** cada
    pareja propia del receptor `R` sale de su fichero con probabilidad
    `c_R` y no va a ningún sitio. Cada pareja terminada de otro individuo
    `D` de su población se **copia** a `R` con probabilidad `c_R / k`, con
    `k` los otros individuos de la población (opción (b) del
    planteamiento): en esperanza entran tantas como salen, y la fracción
    realizada fluctúa. Una pareja de `D` se copia a lo sumo a un receptor
    (un solo sorteo entre todos, cuyas probabilidades suman `≤ 1`) y `D` la
    conserva en su fichero, salvo que la pierda por su propia contaminación
    o por un salto. *Alternativas:* emparejar cada sustituida con una
    pareja concreta de un donante sorteado (sustitución exacta), que exige
    precalcular y guardar la lista de todas las sustituciones; o que el
    donante pierda la pareja que contamina.
  - **Salto y contaminación en la misma pareja:** la contaminación va
    primero y el salto después, sobre la biblioteca resultante: una pareja
    sustituida no salta. **Una contaminante recibida nunca salta** (como una
    pareja recibida por salto, ya no se mueve; *aceptado por el
    responsable el 12/11/2026, tras la revisión de E7c*). Consecuencia: en la biblioteca
    del receptor `R` solo saltan sus parejas propias, así que la fracción
    de su biblioteca que sale por salto es `rate × (1 − c_R)`, no `rate`;
    `hopped_fraction_realized` se mide sobre las candidatas (las propias no
    sustituidas) y por eso sí se acerca a `rate`. Las decisiones salen de
    dos flujos del donante (ámbitos `index_hopping` y `contamination`) que
    avanzan igual en cada pareja, sea cual sea su suerte, así que activar
    uno no cambia las decisiones del otro. **Si el salto y la copia de una
    misma pareja eligen el mismo receptor, la copia no se hace** (*corregido
    tras la revisión de E7c, hallazgo grave*: el fichero del receptor
    recibía la misma pareja dos veces, con el mismo nombre, y `gatk
    MarkDuplicates` se detiene ante eso). Así el par (individuo del nombre,
    número de pareja) es único dentro de cada fichero. Se pierde una
    fracción `rate × (1 − c_D) / (n − 1)` de las copias de cada donante `D`
    (con `n` individuos en el escenario), que la fracción realizada
    publicada ya recoge. *Alternativa:* que las contaminantes recibidas
    también puedan saltar (lo que hacía el programa viejo), que necesita un
    tercer sorteo por pareja copiada.
  - **Orden en el fichero del receptor:** primero sus parejas propias que
    quedan, en su orden; después las recibidas, por salto o por
    contaminación, en el orden de las columnas de sus donantes y, dentro
    de un donante, en orden de pareja. *Alternativa:* intercalarlas al
    azar, que exige recomponer el fichero entero.
  - **Mecanismo:** cada individuo escribe sus parejas que se quedan en su
    fichero, sin el bloque de final de BGZF, y las que salen, sin
    comprimir, en un temporal suyo (`.exchange/` dentro de la salida a
    medias); en memoria, solo 24 bytes por pareja que sale. Al terminar
    todos, un paso final (en paralelo por receptor) añade a cada fichero
    lo que recibe, comprimido una sola vez, y el bloque de final; el
    temporal se borra. Ninguna pareja se comprime dos veces.
  - **`scenario.json`**, solo con alguno activo: en `parameters.reads`,
    `index_hopping.rate` y `contamination` (`model`, `min`, `max` y
    `limitations`, que publica la limitación de la PCR); en `counts`,
    `read_pairs_in_files` (las parejas que hay en los ficheros; con
    contaminación difiere de `read_pairs`, que sigue contando las parejas
    sorteadas de cada individuo), `index_hopping` (`rate_requested`,
    `candidate_pairs`, las que quedaron en su biblioteca, `hopped_pairs` y
    `hopped_fraction_realized`) y `contamination` (`fraction_min`,
    `fraction_max`, `fraction_drawn_mean`, `replaced_pairs`,
    `contaminant_pairs` y `contaminant_fraction_realized`, contaminantes
    entre parejas de las bibliotecas); por individuo, `read_pairs_in_file`,
    `index_hopping` (`sent`, `received`) y `contamination` (`fraction`
    sorteada, `replaced`, `sent`, `received` y `fraction_realized`, que es
    `received / (read_pairs − replaced + received)`).
- **F1-LEC-10 (E11). Contaminación con donante indicado.** *Decidido por
  el responsable el 14/11/2026* (PP-7 (b) del planteamiento de los
  pendientes, sección 2.6): un receptor puede recibir la contaminación de
  un **donante concreto**, con una **fracción fija** conocida. Sirve para
  probar las herramientas que detectan una muestra contaminada y estiman de
  quién y cuánto.
  - **Configuración:** una lista de tablas en el TOML,
    `[[reads.contamination.donors]]`, cada una con `receptor` y `donor`
    (identificadores de individuo) y `fraction` (en [0, 1]). `min` y `max`
    de `[reads.contamination]` dejan de ser obligatorios: los dos o
    ninguno, y sin ellos no hay contaminación al azar. La sección sin
    `min`, `max` ni `donors` es un error; con `donors = []` y sin `min` ni
    `max`, como sin la sección. Son errores de configuración, sin salida,
    que nombran la entrada: un receptor o un donante que no está en el
    escenario, un receptor que es su propio donante, una fracción fuera de
    [0, 1] y un receptor en dos entradas (cada receptor tiene un donante a
    lo sumo).
  - **Exclusiva por receptor:** el receptor con donante indicado recibe
    **solo** de su donante, con su fracción, y nunca de la contaminación al
    azar; los demás siguen como en F1-LEC-09 (fracción sorteada en
    `[min, max]` y parejas de los otros individuos de su población). Su
    fracción no se sortea.
  - **El donante** puede ser de cualquier población, salvo el propio
    receptor. Un individuo puede ser donante indicado de varios receptores,
    y receptor con donante indicado y donante a la vez.
  - **Reparto** (el mecanismo de F1-LEC-09, con un receptor más en la lista
    del donante): cada pareja propia del receptor `R` sale de su fichero con
    probabilidad `c_R`, su fracción indicada; cada pareja terminada de su
    donante `D` se copia a `R` con probabilidad `c_R`, sin dividir entre
    nadie. Las parejas de `D` también se copian, como hasta ahora, a los
    receptores al azar de su población, con `c / k`; los receptores con
    donante indicado dejan de estar entre ellos, pero `k` sigue siendo el
    número de los otros individuos de la población (lo que recibe cada
    receptor al azar no cambia). Como todos los individuos tienen el mismo
    número de parejas (F1-LEC-01), en esperanza entran tantas como salen.
    Una pareja de `D` se sigue copiando a lo sumo a un receptor, en un solo
    sorteo entre todos, y sigue la regla «si el salto y la copia eligen el
    mismo receptor, la copia no se hace».
  - **Lo que da un donante suma como mucho 1:** para cada donante, la suma
    de las fracciones de sus receptores indicados, más lo que puede dar al
    azar, no pasa de 1; si pasa, error de configuración que nombra al
    donante y la suma, antes de simular. Se admite un redondeo de hasta
    10⁻⁹ por encima de 1 (las fracciones decimales no suman 1 exacto en
    coma flotante); 1,000001 ya es un error. *Decidido por el responsable el
    14/11/2026* (recomendación del implementador): lo que puede dar al azar se cuenta
    en el peor caso, `max × m / k`, con `m` los receptores al azar de su
    población y `k` los otros individuos de la población: la fracción de
    cada uno se sortea al simular, y así la comprobación es de
    configuración y no depende de la semilla. Sin contaminación al azar,
    solo cuentan las indicadas. *Alternativa descartada:* comprobar con las fracciones
    ya sorteadas, que acepta más configuraciones pero da un error que
    depende de la semilla.
  - **Requisitos de población:** la contaminación al azar sigue exigiendo
    dos individuos o más en cada población con algún receptor al azar (un
    individuo sin donante indicado), también con la lista; una población
    de un individuo con donante indicado se acepta, porque no recibe nada
    al azar ni tiene a quién darlo (caso límite 138). La lista sola no
    exige nada más que lo anterior. *Decidido por el responsable el
    15/11/2026* (deuda menor de la entrega 11): antes se exigían dos en
    cada población también en ese caso, más estricto de lo necesario.
  - **Azar:** el donante decide la suerte de cada pareja con su flujo de
    contaminación como hasta ahora (un Bernoulli con su propia fracción y,
    si tiene algún receptor posible, un uniforme). **Sin la lista, ningún
    byte cambia.** Con ella cambian las decisiones de los donantes con
    algún receptor indicado y las de los de la población de un receptor
    indicado (que deja de estar entre los suyos), y nada más.
  - **`scenario.json`**, solo con la lista no vacía (sin ella, como en
    F1-LEC-09): `parameters.reads.contamination.donors`, con `receptor`,
    `donor` y `fraction` de cada entrada, en el orden del TOML; y en
    `individuals[].contamination`, `donor` con el identificador del
    donante y `fraction` con la fracción indicada. Los recuentos
    (`replaced`, `sent`, `received`, `fraction_realized` y los de `counts`)
    son los de F1-LEC-09, con el mismo significado. *Decidido por el
    responsable el 14/11/2026* (recomendación del implementador): (a)
    `individuals[].contamination.donor` solo en los receptores con donante
    indicado (*alternativa descartada:* `null` en los demás); (b) sin contaminación al
    azar, `parameters.reads.contamination` lleva `model`, `min` y `max` a
    `null`, y `counts.contamination`, `fraction_min` y `fraction_max` a
    `null` (*alternativa descartada:* omitirlas); (c) `fraction` de un individuo sin
    donante indicado y sin contaminación al azar es 0 (no recibe nada);
    (d) `counts.contamination.fraction_drawn_mean` es la media solo de las
    fracciones sorteadas (las de los receptores al azar), `null` si no hay
    ninguna (*alternativa descartada:* la media de las fracciones usadas por todos,
    con las indicadas y los ceros). `limitations` sale siempre que haya
    contaminación: la pareja contaminante tampoco pasa por la PCR del
    receptor con donante indicado.
  - **Hilos:** bytes idénticos con 1 y con 8 hilos, como en F1-LEC-09.
- **F1-LEC-11 (E10). Tartamudeo lectura a lectura.** *Decidido por el
  responsable el 14/11/2026* (PP-11 (b) del planteamiento de los
  pendientes, sección 2.12): con `write_events = true` en `[reads.stutter]`
  (falso por omisión), cada individuo escribe `reads/<individuo>_stutter.tsv`,
  **sin comprimir**, con una fila por pareja y tracto que tartamudeó en la
  molécula que se leyó. Sirve para saber qué lecturas tartamudean, en qué
  microsatélite y cuántos pasos, también en un escenario con errores de
  secuenciación; hasta E10 había que repetirlo con `errors = false`
  (F1-LEC-02, punto 9) o alinear cada lectura con su haplotipo.
  - **Activación.** Sin la clave, o con `false`, no se escribe nada más y
    ningún byte cambia. Con ella, los FASTQ salen **idénticos byte a byte**:
    publicar no gasta azar ni cambia el orden de nada, y el tartamudeo sigue
    saliendo de su flujo (ámbito `stutter`) como siempre. Exige
    `[reads.stutter]`, que exige `[microsatellites]`. Con `--no-reads` no hay
    lecturas ni TSV. Con la clave, el fichero existe siempre, aunque solo
    tenga la cabecera (ninguna pareja, ningún microsatélite o ningún
    tartamudeo).
  - **`scenario.json`.** *Decidido por el responsable el 14/11/2026:*
    `parameters.reads.stutter.write_events = true` solo con
    la clave activa, como las secciones opcionales de las lecturas, de modo
    que sin ella `scenario.json` no cambia y las pruebas de identidad (que
    llevan `[reads.stutter]`) no se tocan, como pide el criterio de cierre
    de la entrega 10. *Alternativa descartada:* publicar siempre `write_events`, también
    `false`; cambia `scenario.json` de todo escenario con tartamudeo y obliga
    a rehacer las huellas de las tres pruebas de identidad.
  - **Qué es una fila.** Una por pareja sorteada y tracto de su molécula con
    algún paso: el paso sin PCR aplicado (−3, −2, −1 o +1), el paso neto
    clonal escrito (con PCR) o los dos. Un tracto evaluado sin paso no da
    fila; un paso clonal que no cupo (caso límite 45) no se escribió y
    cuenta como 0.
  - **Columnas**, separadas por tabuladores, con una línea de cabecera.
    *Decidido por el responsable el 14/11/2026* (nombres, columnas siempre
    las mismas y las dos que el planteamiento no traía; ver los puntos
    siguientes):

    | Columna | Qué es |
    |---|---|
    | `pair` | Número de la pareja: el octavo campo del nombre de lectura |
    | `family` | Con PCR, la familia de duplicados: el noveno campo del nombre (el número de su primera pareja); sin PCR, `.` |
    | `piece` | `2` si el tracto está en el segundo trozo de una quimera; si no, `1` (también sin quimeras) |
    | `copy` | Copia del haplotipo del tracto, de 1 en adelante (en el segundo trozo, la del último campo del nombre) |
    | `sequence` | Secuencia del haplotipo del tracto |
    | `tract_start` | Primera base del tracto en ese haplotipo, en base 1, como el nombre. Si solo una parte del tracto cae en la molécula, sigue siendo el inicio del tracto entero |
    | `tract_end` | Última base del tracto en ese haplotipo, en base 1 e incluida (desde la versión 0.5.1; ver abajo). Como `tract_start`, la del tracto entero |
    | `repeat_sequence` | Secuencia de la referencia donde está el microsatélite |
    | `repeat_position` | Posición, en base 1, de su base de anclaje en la referencia (ver abajo) |
    | `motif` | El motivo con que se leyó el tracto (ver abajo) |
    | `steps` | Paso sin PCR aplicado: −3, −2, −1, 1 o 0 (entero con signo, sin `+`) |
    | `clonal_steps` | Paso neto clonal escrito: entero con signo; 0 sin PCR o si no cupo |

    *Alternativa descartada:* columnas que solo aparecen con su fenómeno (`family`
    con PCR, `piece` con quimeras), como los campos del nombre de lectura;
    obliga a leer la cabecera para saber cuántas hay.
  - **`tract_end`** (*decidido por el responsable el 15/11/2026*, opción (a)
    del hallazgo B-2 de la revisión de la versión 0.5.0; caso límite 133).
    Hasta la versión 0.5.0 la tabla tenía once columnas y no decía dónde
    acaba el tracto. En un tracto puro se deduce (acaba donde la tirada), y
    si su microsatélite tiene registro propio, por la longitud del alelo de
    esa copia; pero en un tracto **impuro** (`A×13 CC A×40`) cuyo
    microsatélite no tiene registro propio (todas las copias como la
    referencia, o un registro fundido que empieza antes) no se podía
    deducir, y el paso cae en la tirada más larga, que puede estar decenas
    de bases a la derecha de `tract_start`: en el escenario de estrés del
    revisor, 134 de 5711 parejas con filas no se podían rehacer. La columna
    va justo detrás de `tract_start`, en la misma base. Cambia un formato
    público: quien lea la tabla por posición de columna debe correr las
    siete siguientes. *Alternativa descartada:* no publicarla y decir en la
    guía cómo obtener el final cuando hay registro.
  - **Las dos columnas nuevas** (`repeat_sequence` y el sentido exacto de
    `repeat_position`). *Decidido por el responsable el 14/11/2026.* El
    planteamiento pedía «la posición del registro del microsatélite en la
    verdad», que es la clave para unir con el VCF. Tal cual no basta: (a)
    el tracto de una repetición añadida por una duplicación dispersa puede
    estar en otra secuencia que su microsatélite, así que hace falta la
    secuencia; (b) un microsatélite que ninguna copia lleva distinto de la
    referencia **no tiene registro**, y sus tractos tartamudean igual; (c)
    un registro de microsatélite fundido con un cambio que empieza más a la
    izquierda (caso límite 114) empieza antes de su ancla. Se publica
    siempre la base de anclaje del microsatélite (la base anterior
    al tracto en la referencia), que es la `POS` de su registro en todos los
    demás casos y lo identifica aunque no tenga registro; para unir con el
    VCF, el registro que lo contiene es el que cubre esa posición.
    *Alternativa descartada:* la `POS` exacta del registro que lo contiene, o `.` si no
    hay registro; exige pasar al escritor de las lecturas lo que decidió el
    escritor de la verdad.
  - **El motivo.** *Decidido por el responsable el 14/11/2026.* Un tracto
    dentro de una inversión o de una duplicación invertida se lee con el
    motivo invertido y complementado (F1-EST-05, F1-EST-07). Se publica el
    motivo con que se leyó el tracto, el que explica la lectura; el del
    registro (`RUS` en la verdad) se obtiene uniendo por la posición.
    *Alternativa descartada:* el motivo del registro y una columna más con la
    orientación (`+` o `-`).
  - **Orden de las filas:** por número de pareja; dentro de una pareja, los
    del primer trozo y después los del segundo; dentro de un trozo, en el
    orden de los tractos en la molécula (el orden en que se evalúan).
  - **Con PCR**, cada duplicado tiene sus filas: su paso sin PCR es suyo y
    su paso clonal, el neto de su rama de la genealogía (F1-LEC-06).
  - **Con quimeras**, las filas son las de la molécula quimérica que se
    leyó: los tractos del primer trozo, en el haplotipo de la pareja (copia
    y secuencia del nombre), y los del segundo, en el del segundo trozo (el
    último campo del nombre); los pasos clonales, solo en el primero
    (F1-LEC-08). La molécula sin quimera que se sortea para que avancen los
    flujos compartidos y se descarta no da filas: su tartamudeo no se
    escribe ni se cuenta. *Precisión:* el planteamiento decía que la
    quimera tartamudea «su segundo trozo»; el código tartamudea la molécula
    quimérica entera, con los tractos de los dos trozos
    (`chimeric_molecule` en `src/reads.rs`).
  - **Con salto de índice o contaminación**, las filas van en el TSV del
    individuo de origen (el del nombre), acabe la pareja en el fichero que
    acabe. El TSV describe las parejas que **sorteó** el individuo, las
    mismas que cuentan `read_pairs` y `stutter_events`, no las que hay en
    sus ficheros (`read_pairs_in_file`): una pareja copiada a otro individuo
    por contaminación tiene sus filas una vez, en el de origen.
    *Decidido por el responsable el 14/11/2026:* una pareja propia
    **sustituida** por contaminación no está en ningún fichero (F1-LEC-09),
    y sus filas se quedan, porque `stutter_events` la cuenta
    (caso límite 112) y quien una por el nombre simplemente no la encuentra.
    *Alternativa descartada:* quitarlas, con lo que el número de filas deja de ser
    `stutter_events`.
  - **Sin errores** (`errors = false`) el contenido no cambia de
    significado; con las calidades variables, son las mismas filas que con
    errores (las mismas parejas y el mismo tartamudeo, F1-LEC-02, punto 9).
  - **Recuentos** (caso límite 112): en el TSV de un individuo, el número de
    filas con `steps` distinto de 0 es su `stutter_events` y, con PCR, el de
    filas con `clonal_steps` distinto de 0 es su
    `clonal_net_steps_written`. *Corrección del planteamiento:* decía «la
    suma de los pasos»; las dos claves cuentan sucesos (uno por pareja y
    tracto), no unidades.
  - **Cómo se comprueba** (caso límite 113): con `errors = false`, cada
    molécula se rehace desde el FASTA de haplotipos, el nombre de la pareja
    (también una quimera, F1-LEC-08) y sus filas: en cada tracto, en orden,
    primero el paso clonal y después el sin PCR, cada uno sobre la **tirada
    ininterrumpida más larga** del motivo (la de más a la izquierda si
    empatan) en la parte del tracto (de `tract_start` a `tract_end`) que cae
    en la molécula tal como va quedando; ganar unidades repite la unidad del
    principio de la tirada y perderlas las quita desde ahí (caso límite 45). R1 y R2 han de ser los
    extremos de esa molécula, con la hebra que dice el nombre. Además: los
    FASTQ idénticos byte a byte con y sin la clave, y el TSV idéntico con 1
    y 8 hilos.
  - **Coste:** sin la clave, nada (no se guarda ningún paso); con ella, una
    fila por suceso. La fila del banco de R0 y R1 lo comprueba (E10.4).

## 10. Lotes, paralelismo y reproducibilidad

- **F1-LOT-01 (E1).** `gps run <config.toml> --output <dir>` ejecuta un
  escenario. Un error sale en `stderr` con un mensaje claro y código de salida
  distinto de cero; un escenario a medias no queda como terminado.
  *Corrección de la revisión de cierre (13/11/2026):* el temporal de cada
  ejecución tiene un nombre único (`<dir>.<proceso>-<instante>.gps-partial`)
  y, al terminar, si `<dir>` ya existe (otro `gps run` sobre la misma
  salida, o el usuario), no se renombra encima: la ejecución falla con
  mensaje y borra su temporal. Antes el temporal tenía un nombre fijo, el
  segundo `gps run` borraba el del primero y escribía en él, y el primero
  dejaba como terminado un escenario con ficheros de los dos. Un `gps run`
  que falla borra también los directorios padres de `<dir>` que creó, si
  siguen vacíos, y comprueba los hilos antes de crear nada.
  *Correcciones de la revisión de la versión 0.5.0 (15/11/2026):* (1) con
  `stdout` o `stderr` cerradas (`gps run … | head -1`, o un envoltorio que
  las cierra), `gps run` sigue: lo que no puede escribir se pierde, y el
  código y la salida son los de siempre; antes daba un pánico (código 101)
  con el escenario ya completo, y con `stderr` cerrada y un aviso de
  tamaño, dejaba el temporal (caso límite 134). (2) Un enlace simbólico en
  `<dir>`, aunque apunte a algo que no existe, es una salida que existe: se
  rechaza antes de simular, como la comprobación final, que tampoco sigue
  los enlaces (caso límite 135). (3) `--output` repetida es un error de
  argumentos (código 2), en `gps run` y en `gps batch`; antes valía la
  última.
- **F1-LOT-02 (E1).** `gps batch` mínimo: un escenario por semilla de una lista.
  *Sustituido en E5 por F1-LOT-03:* `--seeds` desaparece y la reproducibilidad
  entre `gps run` y `gps batch` se comprueba en `tests/batch.rs` (propuesto
  por el implementador de E5; quitar `--seeds`, aceptado por el responsable el
  10/11/2026, decisión D3 de E5).
- **F1-LOT-03 (E5).** `gps batch plantilla.toml tabla.tsv --output <lote>
  --seed <raíz> --jobs N`: cada fila rellena la plantilla; semilla derivada de la raíz y del
  `scenario_id`; `batch.tsv` con identificador, semilla, estado, segundos,
  bytes y huella del VCF; reanudable; opciones `--no-reads` y `--after`.
  *Propuesto por el implementador de E5 y aceptado por el responsable el
  10/11/2026, con las decisiones D1 a D3 de abajo y las correcciones de la
  revisión:*
  - **Plantilla:** toda `{{` abre un hueco `{{nombre}}` (se admiten espacios
    dentro); no hay escape. El valor de la tabla se inserta tal cual, con sus
    comillas si es una cadena. Un hueco sin columna, o una columna (salvo
    `scenario_id`) sin hueco, es error. Se rellenan y validan **todas** las
    filas antes de lanzar nada; el error nombra fichero y línea.
  - **Tabla:** TSV; líneas en blanco ignoradas; campos recortados; una marca
    de orden de bytes al principio se descarta; una columna sin nombre (por
    ejemplo, por un tabulador al final de la cabecera) es error.
    `scenario_id` de letras, cifras, `_`, `-`, `.`, sin empezar por `.` ni
    `-`, hasta 100 caracteres, sin repetirse ni terminar en `.gps-partial`,
    y distinto de los nombres que usa el propio lote (`batch.tsv`,
    `batch.tsv.tmp`, `batch.lock`).
  - **Semilla** del escenario: subsemilla del ámbito `scenario` con el
    identificador como componente; la `seed` de la plantilla, si la hay, no
    cuenta (`--seed` manda, como en `gps run`), y el lote lo avisa en
    `stderr`.
  - **Proceso de trabajo:** el mismo binario con `gps run`, con `--threads`
    (por omisión 1 en el lote) hilos; `--jobs` por omisión, los núcleos.
    El texto rellenado queda en `lote/.configs/<id>.toml`; las rutas
    relativas de la plantilla se resuelven contra su directorio (el
    trabajador recibe ese directorio con `--config-base`), se lance el lote
    desde donde se lance.
  - **Directorio de trabajo por intento:** cada intento escribe en
    `lote/.work/<id>.<marca>`, con una marca que no se repite (número de
    proceso, instante y contador), y solo al terminar (`gps run` y
    `--after`) se anota en `batch.tsv` y después se renombra a `lote/<id>`.
    Un proceso huérfano de un lote muerto (murió el padre y siguen vivos su
    `gps run` o su `--after`) escribe así en un directorio que la
    reanudación ya ha borrado, nunca en el escenario rehecho. Al empezar, el
    lote vacía `lote/.work`.
  - **La salida es del usuario salvo lo que el lote anota.** Una salida que
    existe, no está vacía y no tiene `batch.tsv` (salvo que solo contenga
    nombres propios del lote: `batch.tsv.tmp`, `batch.lock`, `.configs`,
    `.work`) no se usa: el lote sale con error sin tocarla, como `gps run`,
    que no sobrescribe. Un `lote/<id>` que `batch.tsv` no anota tampoco se
    borra nunca: el lote sale con error antes de lanzar nada.
  - **Un solo lote a la vez** sobre una salida: el lote toma un cerrojo
    sobre `lote/batch.lock`; un segundo lote sale con un error que lo dice.
    El cerrojo se suelta al morir el proceso, y los trabajadores no lo
    heredan.
  - **`batch.tsv`** (se reescribe entero y de forma atómica, con el
    temporal llevado al disco antes del renombrado, al terminar cada
    escenario): `scenario_id`, `seed`, `status` (`complete` o `failed`),
    `seconds` (incluye el tiempo de `--after`), `bytes` (suma de tamaños de
    ficheros del escenario, después de `--after`), `vcf_blake3` (BLAKE3 de
    `truth.vcf.gz`, antes de `--after`), `config_hash` (16 cifras de la
    huella de reanudación, D1) y `error`. Un escenario solo entra como
    `complete` tras terminar `gps run` y `--after`. La salida estándar repite
    cada fila en corto; si está cerrada (`gps batch … | head -1`), el lote
    sigue: manda `batch.tsv`.
  - **D1. Huella de reanudación** (*decidido por el responsable el
    10/11/2026*): un escenario `complete` se salta solo si coinciden la
    semilla y la huella, que junta el texto rellenado, `--no-reads`, la
    BLAKE3 del ejecutable (`std::env::current_exe`) y la BLAKE3 de cada
    fichero de entrada que usa el escenario (FASTA, TSV o VCF de
    frecuencias, VCF de genotipos, TSV de cambios, lista de estructurales y
    lista de tramos de homocigosis; las dos últimas, nombradas aquí tras la
    revisión de la versión 0.5.0: el código ya las incluía), y si su directorio
    sigue en su sitio. Si algo cambia, se borra y se rehace. Por tanto
    **recompilar el programa rehace el lote entero**, aunque la versión sea
    la misma, y cambiar un comentario de la plantilla también (aceptado).
    Una entrada que no es un fichero regular (una tubería con nombre, por
    ejemplo) no se puede leer sin consumirla: su escenario no se salta
    nunca.
  - **Reanudación:** todo lo que no se salta (fallido, a medias, cambiado o
    sin directorio) se borra, si `batch.tsv` lo anota, y se rehace. Para
    borrarlo, cada directorio se aparta primero a `lote/.work` con un solo
    renombrado y se borra allí: un corte (o un borrado que falla a medias)
    nunca deja con el nombre de un escenario un directorio a medio borrar
    que `batch.tsv` sigue dando por `complete` (*corregido tras la revisión
    de cierre de la 1.0*, hallazgo M1 del área C: hasta la 0.9.0 se
    borraba en su sitio y, al deshacer el cambio y relanzar, el escenario a
    medias se saltaba para siempre).
  - **D2. Escenarios que ya no están en la tabla** (*decidido por el
    responsable el 10/11/2026*): sus filas se conservan en `batch.tsv`, sin
    tocarlas, al final, y su directorio no se toca; si vuelven a la tabla
    sin cambios, no se rehacen.
  - **`--no-reads`:** ignora `[reads]` (también existe en `gps run`);
    los haplotipos, si se piden, se escriben.
  - **`--after <orden>`:** `sh -c`, ejecutada desde el directorio desde el
    que se lanzó `gps batch` (no desde el lote), con `GPS_SCENARIO_ID`,
    `GPS_SCENARIO_DIR` y `GPS_SEED` en el entorno. `GPS_SCENARIO_DIR` es una
    ruta absoluta: la del directorio de trabajo del intento, que pasa a
    `lote/<id>` al terminar; la orden no debe guardarla para después
    (*aceptado por el responsable el 10/11/2026*). Si
    sale con error, el escenario queda `failed` (su directorio se conserva en
    `lote/<id>`) y el lote sigue.
  - **Salida:** si algún escenario falla, el lote termina los demás y sale con
    código 1.
- **F1-LOT-04 (E1).** Semilla raíz de 256 bits y subsemillas por ámbito con
  nombre (individuo, locus, biblioteca…), con ChaCha12; sin catálogos
  congelados (decisión D12). *Origen:* DTC-037.
- **F1-LOT-05 (E1).** Misma configuración, semilla y versión dan **bytes
  idénticos** en todas las salidas de cada escenario, con cualquier número de
  hilos (los tiempos que anota `batch.tsv` quedan fuera). Cuándo cambia la
  versión: F1-VER-07.
- **F1-LOT-06 (E1).** Paralelismo por individuo dentro de un escenario
  (`--threads`) y entre escenarios en el lote (`--jobs`, desde E5) (decisión D7).
  **Tope** (*decidido por el responsable el 14/11/2026*, PP-4 (c) del
  planteamiento de los pendientes): `--threads` y `--jobs` admiten de 1 a
  **1024**, en `gps run` y en `gps batch`. Un valor mayor es un error de
  argumentos (código 2, como el resto de errores de argumentos), antes de
  crear nada: ni salida ni temporal ni directorios. Antes, `--threads 100000`
  no terminaba en 60 s (revisión de cierre). Caso límite 104.

## 11. Rapidez

Escenarios de la sección 6 de la propuesta, diploides, 2 × 150 pb. «Hoy»: la
etiqueta vieja en un núcleo, el 07/11/2026 (`benchmarks/funcion-1/`); los
microsatélites, los que detectó sobre el FASTA de la medida.

| | Escenario | Hoy (programa viejo) | Objetivo, 1 núcleo | Objetivo, 8 núcleos | Memoria |
|---|---|---:|---:|---:|---:|
| R0 | 100 kb, 50 individuos, 500 SNP + 50 *indels* + ~60 microsatélites, 30× con PCR y tartamudeo | 2 min 31 s, 192 MiB | ≤ 10 s | ≤ 3 s | ≤ 100 MB |
| R1 | 1 Mb, 100 individuos, 5000 SNP + 500 *indels* + ~620 microsatélites plantados, 30× sin PCR | 64 min 23 s, 3,1 GiB | ≤ 3 min | ≤ 30 s | ≤ 500 MB |
| R2 | 1 Mb, 1000 individuos, 9000 SNP + 1000 *indels*, verdad y VCF, sin lecturas | ~7,4 h, ~31 GiB (extrapolado) | ≤ 1 min | ≤ 15 s | ≤ 1 GB |

- **F1-RAP-01 (E1).** Coste **lineal** en individuos × variantes y en bases
  emitidas; nada en memoria que crezca con individuos × variantes.
- **F1-RAP-02 (E1).** R1 y R2 cumplen sus objetivos de tiempo y memoria. Hasta
  E2, R1 se mide sin microsatélites ni tartamudeo; la fila del banco lo dice.
- **F1-RAP-03 (E2, E3).** R0 cumple sus objetivos: sin PCR desde E2 y completo
  desde E3. Antes de E3 se mide sin lo que falte; la fila lo dice.
- **F1-RAP-04 (E1). Criterio de parada:** si al cerrar la entrega 1 R1 o R2
  pasan del triple de su objetivo de tiempo (R1 > 9 min en 1 núcleo o > 90 s
  en 8; R2 > 3 min en 1 núcleo) o de memoria (R1 > 1,5 GB, R2 > 3 GB), la
  reescritura se para y se reconsidera (decisión D15).
- **F1-RAP-05 (E1).** Desde la 1, cada entrega añade las filas de R0, R1 y R2
  a `benchmarks/funcion-1/resultados.tsv`.
- **F1-RAP-06 (E8).** Una prueba de integración continua sobre **R0 y R2
  enteros**, con 1 hilo, falla si el **tiempo de CPU** pasa del doble del
  objetivo de 1 núcleo (R0, 20 s; R2, 120 s) o si la **memoria máxima** pasa
  del objetivo (R0, 100 MB; R2, 1 GB). *Enmendado por el responsable el
  13/11/2026* (planteamiento de la entrega 8, E8-4): antes decía «un R0
  reducido, el doble del objetivo escalado»; el R0 reducido tarda 0,12 s,
  lo dominan el arranque y el disco, no ejercita el coste por variantes y
  «escalado» no estaba definido.

## 12. Decisiones técnicas que se conservan

En `design/archivo/decisiones-tecnicas-0.1.md` («decisiones»); código, de la etiqueta.

| Decisión | Qué se conserva | Comprobado en |
|---|---|---|
| DTC-062 | VCF 4.5, primera línea `##fileformat=VCFv4.5` | decisiones l. 132; `src/vcf_contract.rs:323` (cabecera del productor) |
| DTC-064 | Normalización: recorte, izquierda, fusión de lo que comparte base, sin alelo `*`; **excepción**: registros de microsatélite con ancla y tracto entero, sin recortar ni alinear, y su comprobación sustituta frente a `bcftools norm` | decisiones l. 141; `src/vcf_projection.rs:1347,1481`; `tests/repeat_vcf_projection.rs:1026` |
| DTC-066 | `bcftools` y `tabix` 1.24 como juez externo, nunca dependencia de ejecución | decisiones l. 143; `src/vcf_projection.rs:3286`; `/usr/local/bin/bcftools` 1.24 |
| DTC-010 | Coordenadas de configuración base 1 y cerradas; cada formato con su convenio | decisiones l. 79 |
| DTC-032 | La N se conserva y nunca se resuelve | decisiones l. 101 |
| DTC-034 | Configuración escrita por la persona en TOML | decisiones l. 103 |
| DTC-037 | ChaCha12 local por ámbito, semilla de 256 bits en 64 hexadecimales | decisiones l. 106; `src/randomness.rs:6,755` |
| DTC-022, DTC-067 | Poisson para recuentos desde una media, algoritmo `poisson-count-v1` | decisiones l. 91 y 144; `src/randomness.rs:1527,3369` |
| DTC-028 | Hardy-Weinberg multinomial (ploidía 1–10) y F solo en diploides | decisiones l. 97; `src/initial_genotypes.rs:509` |
| DTC-068 | Espectros humanos aproximados, nunca por omisión | decisiones l. 145; `resources/f2_2_6/` |
| DTC-094 a 096, 100 | Deslizamiento escalonado, abanico por linajes, azar por locus, F en microsatélites | decisiones l. 2205, 2258, 2376, 2686 |
| DTC-103 | Detección sobre la referencia final, mínimos `[8, 6, 6, 6, 5, 4]` | decisiones l. 2860; `src/repeat_detection.rs:907` |
| DTC-105, 106 | Locus compuesto e *indels* generados normalizados | decisiones l. 3078, 3283 |
| DTC-108 | Plantado de microsatélites al azar | decisiones l. 3550; `src/repeat_planting.rs` (sin pruebas, D14) |
| DTC-091 | PCR `pcr-amplification-v1`, familias hacia atrás | decisiones l. 177; `src/pcr_amplification.rs:51` |
| DTC-093, 099 | Tartamudeo `stutter-v2` y `clonal-stutter-v2`; multiplicador de homopolímeros | decisiones l. 179, 2610; `src/stutter.rs:107`, `src/clonal_stutter.rs:64` |
| — | Perfil técnico PE150 (inserto, curva de calidad) | `resources/f4/gps-hiseqx-pcrfree-pe150-v1.json` |
| DTC-048 | Rust 1.97.1, edición 2024, sin `unsafe` | decisiones l. 117; `rust-toolchain.toml` |

## 13. Decisiones abiertas

La decisión abierta DA-1 (publicar el índice de la verdad) la resolvió el
responsable el 9 de noviembre de 2026: se publica (F1-VER-08).

- **DA-2 (E6). Estructurales que se solapan con variantes pequeñas, de la
  misma copia o de otras.** **Decidida por el responsable el 10/11/2026:
  opción (b)** (registros separados con el alelo `*`; la fusión sin `*`
  sigue solo entre SNV). **Precisada el 10/11/2026** tras comprobar
  `bcftools consensus` 1.24, que solo se salta un `*` cuando el registro
  empieza dentro de un cambio ya aplicado a la copia: la copia lleva `*`
  solo si perdió la base de la posición del registro, y 0 si la conserva y
  solo pierde la cola (F1-VER-04); varios registros pueden compartir
  posición, con el de las variantes pequeñas primero (F1-VER-02). Una
  deleción de
  5 kb cubre, con 5000 SNP por Mb, unos 25 sitios que llevan otras copias;
  F1-VER-02 pide fundirlos en un registro y F1-VER-04 que la copia sin la base
  no salga como referencia. Con alelo simbólico fundir es imposible; con
  explícito, el registro lleva un `ALT` por haplotipo distinto y con cien
  individuos puede pasar de los 255 del locus compuesto (caso límite 9). En la
  misma copia: SNP bajo la deleción, microsatélite en una inversión, sitio
  polimórfico duplicado. Opciones: (a) **no colocar** un estructural sobre
  sitios de la matriz ni tractos de **ninguna** copia (otra posición o
  descarte contado): siempre representable, pero sesga hacia zonas sin
  variación; (b) **registros separados con el alelo `*`** de VCF 4.5 en la
  copia sin la base (como `bcftools norm -a`): vale para todo, pero reabre para
  lo grande la elección del 30/09/2026 (fundir, sin `*`) y hay que comprobar
  `bcftools consensus`; (c) **fundir** los explícitos como los SNV y rechazar
  pasados 255 alternativos; no sirve para simbólicos; (d) **mixta**: (c)
  mientras quepa, (b) para simbólicos y desbordes; (e) prohibir en la misma
  copia y (b) entre copias. *Recomendación:* (b), con la fusión sin `*` solo
  entre SNV: un único convenio para lo grande; si no se quiere reabrir la
  elección del 30/09, la (d).

## 14. Fuera de la función 1

Queda en la etiqueta `v0.2.0-alfa-f5`: BAM o CRAM, lecturas largas o simples, varios
eventos técnicos, estimación previa de recursos, referencias estructurales
derivadas, reducción de referencias, genomas grandes, LD y fundadores (F5 o
coalescente), evolución, cruces y recombinación, translocaciones
(las duplicaciones dispersas entraron en E6b el 10/11/2026), Marimo (D10), y el aparato de contratos viejo
(`truth.jsonl`, manifiestos, identidades, configuración efectiva, publicación
atómica, catálogo de diagnósticos, jueces que releen lo publicado).

**El BAM colocado sin mapeador** (cada lectura escrita donde se generó, con
su CIGAR, sin pasar por un alineador; decisión D9 (c) de la propuesta) se
anunciaba aquí como «la primera ampliación» tras la función 1. **Descartado
por el responsable el 14/11/2026** (PP-12 del planteamiento de los
pendientes), tras medir el coste de mapear con minimap2 (de 3 a 11 veces la
simulación en R0 y R1; la velocidad sola no lo justificaba) y el tamaño de
lo que obliga a decidir (sección 2.7 del planteamiento). Lo sustituye
(PP-15) un **fichero chain** por individuo, haplotipo → referencia, que
dice dónde está en la referencia el origen de cada lectura, con la receta
de mapear con minimap2 en la guía: entrega 10, F1-VER-09 (especificado en
el paso E10.0). Las translocaciones siguen fuera hasta que haya un uso
concreto (PP-13).
