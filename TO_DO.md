# Pendientes para más adelante

Asuntos decididos como aplazados por el responsable. Las decisiones vigentes
están en `design/especificaciones-funcion-1-0.1.md`.

## Después de la función 1

Ampliaciones que la especificación deja «para más adelante», reunidas aquí
al cerrar la función 1 (responsable, 13/11/2026, E8-8). Ninguna impide dar la
función 1 por publicable.

- **Releer como entrada una verdad con estructurales** (F1-EST-06): hoy la
  lectura de genotipos suministrados rechaza el alelo `*` y los alelos
  simbólicos.
- **Translocaciones** (F1-EST-07; especificación, sección 14).
- **`SVTYPE` y `END`, obsoletos en VCF 4.5.** La verdad los escribe en los
  estructurales; el estándar los declara obsoletos. No impide nada hoy.
  Anotado el 14 de noviembre de 2026 al comprobar `INVDUP` contra el
  estándar.
- **Generar los individuos con msprime: poblaciones con historia, ligamiento
  y estructura.** Decidido por el responsable el 10/12/2026 como capacidad
  futura de gps. Hoy gps sortea cada SNP por su cuenta: sus poblaciones no
  tienen ligamiento ni comparten ascendencia, y ningún parámetro puede
  dárselos. Solo los tiene si recibe una población hecha fuera, por los
  genotipos suministrados (`[snvs] genotypes`, F1-SNV-07), que transmite tal
  cual. Eso es lo que hace hoy el estudio `simulator_evaluation`, fuera de
  gps: genera fundadores con msprime (`simeval gps fundadores generar`), los
  ajusta a un dato real (`simeval gps fundadores ajustar`) o importa los de
  fuera (`simeval gps fundadores importar`), y se los da a gps. La idea es
  que gps lo haga por sí mismo, de tres maneras:
  1. **A partir de un VCF real.** Se miden en el VCF las propiedades de la
     población (SNP por ventana, heterocigosis, espectro de frecuencias,
     curva de r² según la distancia, distancia entre pares de individuos) y
     se buscan los parámetros de la historia con los que msprime las
     reproduce. msprime no acepta las propiedades como entrada: hay que
     probar valores en una rejilla, simular, medir igual que el real y
     quedarse con los más parecidos. En el estudio, cada parámetro se guía
     por la propiedad que más mueve (autofecundación, heterocigosis; tamaño,
     densidad de SNP; separación entre poblaciones, estructura; cuello de
     botella, espectro; recombinación, ligamiento), en dos pasadas.
  2. **Con los parámetros de la historia dados directamente**: tamaños,
     autofecundación, separaciones, cuellos de botella, migración,
     recombinación y mutación, sacados de la bibliografía o del conocimiento
     de la especie. No necesita ajuste ni datos reales.
  3. **A partir de unas distribuciones objetivo** dadas en un fichero en
     lugar de un VCF: las mismas propiedades de la manera 1, ya resumidas.
     El ajuste no usa los genotipos, solo esos resúmenes, así que funciona
     igual. La pega: las cifras deben estar medidas exactamente como mide el
     ajuste (ventana, profundidad mínima, datos ausentes, frecuencia mínima
     de los comunes); una heterocigosis o una curva de ligamiento de un
     artículo casi nunca lo están, y el ajuste reproduciría cifras que no
     son comparables.

  Lo aprendido en el estudio con el tomate (628 accesiones de Blanca y col.
  2022, 12 cromosomas): la forma del modelo se fija antes del ajuste, y el
  ajuste solo mueve números dentro de ella. Una familia de grupos sin
  migración (`sp`, y un linaje con cuello de botella que se parte en `slc`
  y `sl`) reproduce el ligamiento, pero da grupos separados donde el tomate
  real tiene un continuo de formas intermedias; para eso hace falta flujo
  génico entre grupos. Conviene, pues, que gps admita migración en el
  modelo. Material de partida en el estudio: la especificación de la
  evaluación de gps (sección 7.6), su arquitectura (7.9 a 7.14) y los
  módulos `generator.py`, `founders.py`, `founders_fit.py` y `trees.py` de
  `src/simeval/gps_eval/`. Lo que gps tendría que resolver además: los
  *indels* y microsatélites que genera no tienen ligamiento con los SNP de
  msprime, y los fundadores a escala de cromosoma no se han medido (unos 5
  min y 10 GB extrapolados de 5 Mb).

## Deuda abierta

- **Pánico con un VCF BGZF corrupto** (revisión de la entrega 19, 24/12/2026,
  ajeno a ella): un bloque BGZF corrupto en un VCF de entrada hace que la
  biblioteca noodles-bgzf entre en pánico (`range end index … out of range`)
  en vez de dar un error limpio. Pasa igual en gps 1.0.0; el revisor lo
  encontró 5 veces en 7000 ensayos de inyección de errores.
- **Restos de las pruebas unitarias del ayudante** (revisión de la entrega
  19, menor): dejan carpetas `gps-helper-unit-<pid>` en el directorio
  temporal del sistema.
- **Mensaje sin clave propia** (revisión de la entrega 19, menor): si falta
  `snp_rate` o `model` en `[founders]`, sale el `missing field` de TOML, como
  en el resto del programa, no un mensaje propio.
- **Recombinación al límite admitido** (revisión de la entrega 20,
  27/12/2026, fuera de su alcance): una fila del mapa de 5·10⁷ cM/Mb (0,5
  por base, el máximo que se admite, igual que para `recombination_rate`
  desde la entrega 19) deja a msprime sin terminar; el revisor lo cortó a
  los 120 s. No se probó con la tasa uniforme. Valorar un techo más bajo o
  un aviso cuando se conozcan tasas reales altas.
- **Cifras del ejemplo mínimo de la guía sin vigilar** (revisión de la
  entrega 21, menor): «154 registros», «2670 parejas» y «unos 142 sitios»
  de la sección 4.1 de `uso/GUIA.md` son correctas el 27/12/2026, pero
  ninguna prueba las comprueba; un cambio que las mueva no avisaría. Lo
  mismo con las unas 25 cifras del ejemplo trabajado del tomate (entrega
  24), correctas el 28/12/2026 según la revisión de cierre.
- **Retoque y lo suministrado, sin mutación** (entrega 21): la prueba
  `selfing_does_not_retouch_the_supplied_changes` comprueba que el retoque
  de la autofecundación deja un cambio suministrado como 0|1, pero no se ha
  verificado fallando: romperla exige mover el retoque de sitio, no cambiar
  una línea.
- **Inserciones simbólicas fundidas** (revisión de la entrega 22, menor):
  `SvRecord::key` no ve el contenido de una inserción, así que una
  inserción estructural de los fundadores y otra de `[structural]` (lista
  o sorteada por copia) en la misma ancla y con la misma longitud se
  escribirían en un solo `<INS>`. Dentro de un sitio de msprime ya no
  ocurre (miden distinto); entre copias pasa igual en la versión 1. Rarísimo.
- **Los fundadores escriben la verdad sin retención global** (entrega 22):
  se apoyan en el suelo por registro del escritor (lo que cada registro se
  desplaza al alinearse a la izquierda, una a tres bases en el tomate) y en
  que sus alelos vienen normalizados. Lo sostienen una búsqueda de un millón
  de casos y 42 escenarios densos idénticos byte a byte, no una
  demostración; si algún día un registro pisara otro ya escrito, el
  escritor se detiene con un defecto interno, no escribe algo falso.
- **Historia común parcial sin detectar** (revisión de cierre, 28/12/2026):
  gps da error si dos demes muestreados no tienen ningún vínculo, pero no
  detecta un vínculo parcial (un pulso de proporción menor que 1 entre dos
  raíces, o una migración solo en una ventana de tiempo cerrada), con el
  que msprime tampoco acaba. La guía lo dice.
- **Memoria con microsatélites y `.trees`** (entrega 23): sin `.trees`, el
  tomate de 10 Mb con 5000 individuos y 5424 tractos se queda en 3,15 GB;
  con `trees = true` el ayudante junta al final las mutaciones de los
  tractos (17 millones) y, extrapolando desde 2 Mb (1,19 GB), pasaría de
  4 GB (unos 4,8). No medido; la guía da la cifra de 2 Mb.


## Aceptado, no se corrige

Deuda menor de la revisión de cierre, de las entregas 9 a 11 y de la
revisión adversarial de la versión 0.5.0 que se queda como está (decidido
por el responsable el 15/11/2026, al repasar la deuda menor). Ninguna escribe
nada falso. Cada una lleva su motivo; si el motivo deja de valer, se reabre.

### Decisiones ya tomadas o coherentes así

- **La puerta de rendimiento de la integración continua es muy holgada**
  (revisión de cierre, observación C-15): R0 gasta unos 5 s de CPU de un
  umbral de 20 y 6 MB de 100; R2, unos 2 s de 120. Caza una regresión
  grosera, no una del 50 %. La compensa la comparación de las filas del
  banco en cada entrega, con tolerancia del 20 % (`CLAUDE.md`, sección 4;
  responsable, 14/11/2026).
- **Los números con signo `+` se aceptan** en todas las listas (estructurales,
  tramos de homocigosis y las tres formas de lo suministrado), porque se leen
  igual. Rechazarlo en una sola sería incoherente (revisión de la 0.5.0).
- **Un FASTA con marca de orden de bytes se rechaza** con un mensaje propio.
  Aceptarlo sería una decisión nueva (revisión de la 0.5.0).
- **Que el reparto al azar siga contando al receptor indicado solo lo
  vigila una prueba unitaria** (entrega 11). De punta a punta, con las
  parejas de las pruebas de integración, contar o no contarlo queda dentro
  del ruido; el revisor lo comprobó a mano con 3000 parejas por individuo y
  está bien.

### Arreglarlo cuesta más de lo que aporta

- **Se anula de más con lo suministrado combinado** (revisión de la 0.5.0).
  El tramo que extiende una combinación de cambios de una copia es del
  locus, no de la copia: otra copia sin esa combinación, con un estructural
  en ese tramo, también pierde su cambio. Es coherente con «el mayor
  registro posible» (F1-EST-06), y lo anulado tampoco entra en el haplotipo,
  así que la salida es coherente. Arreglarlo exige tocar el escritor de la
  verdad donde estaba el grave de esa revisión.
- **La matriz generada nunca sortea una deleción anclada en la base 1 de una
  tirada inicial** (revisión de la 0.5.0). Sesgo diminuto; corregirlo
  cambiaría los bytes de lo generado con la misma semilla.
- **El chain alinea por separado los cambios de una copia que se
  combinan** (entrega 10). Cuando varios cambios de una misma copia se
  combinan (por ejemplo, con la forma 2, `58 TTT>T` y `62 T>TT`, que la
  verdad funde en `54 GT>G`), la verdad escribe su combinación normalizada y
  el chain los muestra uno a uno. Los dos describen el mismo haplotipo;
  solo cambia dónde caen los huecos. Está dicho en F1-VER-09 y en la guía.
- **La huella de la verdad no cubre la compresión** (entrega 9). Para
  neutralizar la versión, las pruebas de identidad toman la huella de la
  verdad descomprimida. Un cambio involuntario en cómo se comprime
  `truth.vcf.gz` lo cazan la puerta externa (`bcftools` y `tabix` leen el
  fichero) y la reproducibilidad byte a byte.
- **Sin tope de memoria ni de tiempo para los estructurales** (revisión de
  la 0.5.0; el tiempo, revisión de cierre de la 1.0, menor 2 del área A2):
  la guía avisa del consumo con medias y longitudes muy grandes, pero no hay
  un error claro antes de agotar la memoria. Ponerlo exige elegir un límite,
  que sería una decisión de diseño nueva. El sorteo es además cuadrático en
  el número de estructurales de una copia (`structural::draw` compara cada
  candidato con todos los ya colocados): en 1 Mb, `mean = 100000` tarda
  81 s por individuo y `mean = 1000000`, del orden de 15 minutos, sin aviso;
  con medias realistas no se nota. Buscar el solape en las huellas
  ordenadas lo quitaría sin cambiar la salida; la guía lo dice entre las
  limitaciones.
- **Un microsatélite pegado a un estructural de su copia no tartamudea en
  esa copia aunque siga entero** (revisión de cierre de la 1.0, menor 1 del
  área A2; decidido por el responsable el 22/12/2026: solo texto, en
  F1-EST-05 y en la guía, sección 7). Cuando el envoltorio del tracto (ancla
  y tracto) toca la huella o el origen de un estructural de la copia, el
  estructural anula su alelo y, sin alelo, el tracto no se coloca para las
  lecturas, también cuando sigue entero en el haplotipo (el borde del
  origen de una dispersa, la última base del cuerpo de una en tándem, una
  inserción estructural anclada delante del tracto). **Motivo:** no falsea
  ninguna verdad (verdad, haplotipos, chain y tabla de tartamudeo son
  coherentes) y solo quita los tartamudeos de esa copia en ese tracto, un
  caso raro. El arreglo de fondo, separar «alelo anulado» de «tracto no
  colocado» en `Plan::cancel_individual`, toca la anulación de los
  estructurales y se deja para cuando haga falta.

### Registros que se anulan: lo que la regla no cubre

Decidido por el responsable el 21/12/2026 (PC-3 del planteamiento del
cierre): no se amplía la regla de los registros que se anulan. **Motivo:**
en todos estos casos la verdad rehace bien cada copia (`bcftools consensus`
y la comprobación propia); solo no es la escritura más corta, y atomizada
con `bcftools norm -a -m-` puede dar a una copia más alelos alternativos
que su ploidía. Ampliar la regla tocaría el escritor de la verdad, la parte
con más defectos graves del proyecto, para ganar solo esa escritura. Dicho
en F1-VER-02 y en la guía (5.1).

- **Registros que se anulan en una copia fuera de la regla del 05/12/2026**
  (entrega 13, tras su revisión adversarial; aceptados por el responsable el
  21/12/2026, PC-3; F1-VER-02 y guía, 5.1). La regla
  funde dos registros contiguos cuando una copia queda en ellos como la
  referencia, sea el primero una inserción o no (F1-VER-02, caso límite 18;
  ampliada el 05/12/2026, opción A′); no cubre:
  - **Grupos no contiguos** (caso `c6` de la revisión): sobre
    `GCATCGACGTATGTGCAGCTAGGCATCC`, los genotipos de la forma 2 `11 A>ATG`
    (`1|0` en `A`) y `13 GTG>G,GTA` (`1|0` en `A`, `2|0` en `B`): la copia 1
    de `A` es la referencia (`ATG` + `T` + `G` = `ATGTG`), pero entre los
    dos loci queda la base 12, y salen en dos registros. Igual en la 0.5.3.
  - **Grupos no contiguos sin inserción al final del primero** (caso 2090
    de la búsqueda sin microsatélites del escritor, `src/vcf.rs`,
    `cancelling_other`): sobre `CCCCCCTGTGGTGTGTTTTTTCCCCC`, una copia
    lleva, desplazadas con la forma 2, la deleción de una `C` y la inserción
    de una `C` en la misma tirada; salen `20 TTC>TT` y `25 C>CC`, que en esa
    copia juntos son la referencia, con bases entre sus grupos. Igual en la
    0.5.3; la opción A′ no lo cambia.
  - **Tiras de tres o más registros** que juntos dan la referencia sin que
    lo den dos contiguos, aunque algún par de grupos sea contiguo. La 0.5.3
    no las tenía a la vista (las escondía en registros compuestos). Caso
    `sup2-1312` del `fuzz.py` del estudio (forma 2, triploide): la copia 1 de
    `S0` lleva `55 TT>T`, `57 TT>T` y `63 T>TTT`, con grupos 55–56, 57–58 y 62
    (base 0, el último una inserción); ningún par da la referencia.
  - **La guarda junto a un estructural** (decidida por el responsable el
    05/12/2026, opción 1): la regla no funde si el registro fundido pisaría
    la huella de un estructural de una copia que lleva alelo en él, porque
    el envoltorio de F1-EST-06 no une una inserción con el microsatélite
    pegado detrás y cambiarlo cambiaría los haplotipos. Casos: de punta a
    punta,
    `tests/external_gate.rs::the_cancelling_rule_does_not_fuse_into_a_structural_footprint`
    (semilla 16196 de una búsqueda, deleción explícita en el ancla del
    tracto); en el escritor
    (`vcf::tests::the_rule_does_not_fuse_into_a_structural_footprint`):
    sobre `TGATATATTTTTTTTTCC…`, tracto de T de 9 a 16 con ancla en la 8;
    la copia 0 lleva `7 A>AT` y el alelo con una T menos (se anulan); la
    copia 1, `7 A>AT` y una deleción estructural anclada en la 8. Salen
    `7 A>AT` y el registro del microsatélite por separado, y la copia 0
    lleva dos alelos que se anulan, como en la 0.5.3. Arreglarlo pide que
    el envoltorio una la inserción con ese microsatélite (cambia los
    haplotipos de esos escenarios).
  - **Con cambios como lo generado** (normalizados, uno por locus), junto a
    un microsatélite y con grupos no contiguos: caso 49924 de la búsqueda
    con microsatélites del escritor. Sobre `TATATATTTTTGGGGGTTTGG…`, una
    copia lleva la inserción `6 A>AT` y, en el registro del microsatélite
    de G (que funde el SNP `11 T>G`), una G menos: juntos son la referencia,
    pero entre los dos grupos quedan las T de la 7 a la 10. Igual en la
    0.5.3. La pasada larga del 05/12/2026 cuenta 46 copias así o de los dos
    casos de arriba en un millón de casos (36 en la de sin microsatélites);
    con la opción A′, 32 y 24, y 48 en la búsqueda de `c1`, `c2` y la
    anulación al revés (grupos no contiguos o tres registros o más).
  - **Cifras con la opción A′** (05/12/2026, `fuzz.py` del estudio contra la
    0.5.3: 6000 escenarios de la forma 2, 20 000 de la forma 3, 60 000
    diminutos con tractos y 2000 generales): copias con registros que juntos
    dan la referencia, 146, 8, 1 y 0 (con la 0.5.3, 168, 9, 6 y 0). Todas,
    comprobadas una a una por sus grupos, son de grupos no contiguos (142, 7
    y 1) o tiras de tres registros (4 en la forma 2, 1 en la 3). De ellas, 22
    no tienen en la 0.5.3 ninguna tira a la vista en esa copia y ese tramo
    (la 0.5.3 escondía la anulación en un registro compuesto defectuoso): 19
    de grupos no contiguos en la forma 2 (caso `sup2-4455`: la copia 2 de `S1` lleva
    `36 GAG>G` y `39 AGA>AGAGA`, con grupos 35–38 y 40–44, base 0, y la 39
    entre medias; la 0.5.3 daba `34 GAGAG>AAG` y `39 AGA>AGAGA`, que juntos
    son un SNP) y 3 tiras de tres (`sup2-1312`, `sup2-1592` y `sup3-17365`).
  Arreglarlas pide ampliar la regla (fundir registros no contiguos que se
  anulan, o detectar copias nulas en tiras de registros).
- **Matices de la regla de anulación** (revisión de cierre de la entrega 13,
  05/12/2026; hallazgos menores, reproducidos por el raíz con su
  compilación de la 0.6.0; aceptados en esa revisión y, con los huecos de
  arriba, el 21/12/2026):
  - **Fusión por un estado intermedio**: la condición se mira al fundir con
    el primer tracto de un registro de microsatélite; si luego se funde otro
    tracto pegado que añade un cambio a esa copia, el registro queda fundido
    sin ninguna copia nula. Caso `tiny-25843` del `fuzz.py` del estudio: sale
    un solo registro `18 ATAAAAAAAAGGGGGTTTTT` con genotipos `7|2|3`,
    `8|4|5` y `6|1|1` y `net_null_copies` 0; la 0.5.3 daba `18 AT>A,ATG` y
    el registro del microsatélite en la 20. Además la inserción `18 AT>ATG`
    de otra copia queda dentro del registro del microsatélite. 2 de 60 000
    diminutos (el otro, `tiny-27604`). La verdad reconstruye cada copia.
  - **Efecto en las demás copias del registro fundido**: si una copia se
    anula y se funden, otra que lleve la inserción y un cambio detrás vuelve
    al alelo compuesto que la petición quería evitar. Caso: forma 2 sobre
    `GCATCGACGTATGTGCAGCTAGGCATCC`, genotipos `11 A>ATG,ACC` (`1|0`, `2|0`)
    y `12 TGT>T,TAGT` (`1|0`, `2|2`): sale `12 T>CCTA,TA` con `0|0` y
    `1|2`, y `bcftools norm -a -m-` da en la 12 `T>C`, `T>TCTA` y `T>TA`
    (tres alternativos en un diploide y un `T>C` que ninguna copia lleva).
    Visto solo con lo suministrado; con lo generado la anulación exige un
    microsatélite, que no se atomiza. Dicho en la guía.
  - **Cancelación parcial en dos registros** (viene de separar los
    registros, no de la regla): caso `sup2-100485`, una copia con
    `10 ACCC>AC`, `14 C>CCCC` y `15 CCCC>C` sale como `10 ACCC>ACCCC` y
    `14 CCCC>C`; la 0.5.3 daba un solo alelo `AC` y una copia nula. Verdad
    correcta, representación no mínima.
### Protecciones sin prueba y casos no observados

- **Protecciones que ninguna prueba ejercita,** dichas en sus comentarios;
  quitarlas no hace fallar nada:
  - el tope por el inicio en bruto del locus que llega, en el escritor de
    la verdad (entrega 9);
  - la cuenta como suministrada de un microsatélite que tomó sus alelos de
    lo suministrado sin ningún sitio suministrado en el registro
    (entrega 9);
  - el tope del sorteo del inserto en la última longitud con peso (revisión
    de la 0.5.0);
  - la comprobación de la copia portadora de un estructural con `*`: la
    comprobación final del escritor para antes el registro que la provocaría
    (revisión de la 0.5.0);
  - la guarda estructural de la regla de registros que se anulan
    (`src/vcf.rs`), que no deja fundir dos registros si el resultado
    pisaría una variante estructural: mirar solo el alelo de la copia en
    el registro izquierdo, o solo el tramo del derecho, pasa la batería
    entera y no se conoce escenario de `gps run` que lo distinga (posible
    equivalencia práctica; revisión de cierre de la entrega 13, 05/12/2026;
    pasada aquí por decisión del responsable el 21/12/2026).
- **La retención de la escritura por los cambios por copia (forma 3) no la
  sostiene ninguna prueba propia** (tanda de deuda menor, 15/11/2026). El
  único caso conocido que necesita la retención se arregla reteniendo por
  cualquiera de las dos formas, así que retener solo por los genotipos
  (forma 2) pasa la batería entera. La sostiene la decisión del 14/11/2026
  (caso límite 115); no se ha buscado un caso que solo la forma 3 resuelva.
- **Copia nula solo con variantes generadas o privadas** (entrega 9). Si una
  copia quedara como la referencia en un registro sin microsatélite y sin
  nada suministrado, se le restarían sus loci de
  `alternate_alleles_per_copy`, pero no se contaría en ningún campo de
  `scenario.json`. Ninguna búsqueda lo ha encontrado.
