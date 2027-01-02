# Especificación de la versión 3: poblaciones segregantes

- **Fecha:** 29 de diciembre de 2026 (entrega 25 del planteamiento de la
  versión 3). **Estado:** aprobada por el responsable el 30/12/2026, con
  las once cuestiones de la sección 16 decididas.
- **Qué es:** lo que debe hacer gps 3 cuando la configuración lleva la
  sección nueva `[[crosses]]`: cruzar individuos del escenario y escribir la
  descendencia por el mismo camino que hoy, más la procedencia de cada tramo.
- **Autoridad:** amplía `design/especificaciones-funcion-1-0.1.md` (la
  «especificación de la función 1») y
  `design/especificaciones-version-2-0.1.md` (la «especificación de la
  versión 2»), que siguen mandando en todo lo que este documento no cambia.
  Las decisiones de fondo son las catorce de
  `design/planteamiento-version-3-segregantes-0.1.md` (V3-1 a V3-14,
  secciones 6 y 12), tomadas por el responsable el 29/12/2026. Aquí se citan
  como «decisión V3-n».
- **Cómo leer un requisito:** `V3-XXX-nn (En)`: identificador y entrega del
  planteamiento que lo trae con su prueba. Las entregas son: 26, meiosis, F1
  y F2 (versión 3.0.0-alfa.1); 27, retrocruce, RIL, doble haploide, mapa y
  purificación (3.0.0-alfa.2, primera versión operativa); 28, estructurales y
  microsatélites heredados (3.0.0-alfa.3); 28b, autofecundación por tramos en
  los fundadores (3.0.0-alfa.4; añadida el 02/01/2027, sección 18); 29, cierre
  (3.0.0).

## 1. Objetivo y alcance

**El problema.** gps genera parentales, pero no los cruza. No hay meiosis ni
descendencia. Para tener una F2 o unas RIL hay que salir a otra herramienta, y
en ese viaje se pierden la verdad por copia y las lecturas de gps.

**Lo que hace la versión 3.** Cada entrada de `[[crosses]]` dice: estos dos
parentales, este diseño, este tamaño y esta recombinación. gps hace las
meiosis y compone cada copia de cada descendiente como un mosaico de las
copias de los parentales.

**El objetivo son las secuencias generadas, no simular mapas genéticos**
(indicación del responsable). La validación mide la recombinación porque así
se comprueba que los tramos salen bien.

**Incluido en la 3.0:**

- cinco diseños: F1, F2, retrocruce (BC*n*), líneas recombinantes
  consanguíneas por descendencia de una sola semilla (RIL) y dobles
  haploides (DH);
- recombinación uniforme o con un mapa en formato HapMap, por cruce;
- purificación opcional de los parentales por doble haploide;
- SNP, *indels*, estructurales y microsatélites heredados;
- verdad, VCF, haplotipos y lecturas de los descendientes, y la tabla de
  procedencia `ancestry.tsv`;
- cobertura propia para la descendencia.

**Fuera de la 3.0, con destino:**

| Qué | Destino |
|---|---|
| Fichero de pedigrí como entrada (cualquier diseño, MAGIC incluido) y encadenar cruces | **Versión 4**: familias por pedigrí, típicas en humanos y mejora animal, sobre la misma meiosis |
| RIL por cruce entre hermanos, BC*n*F*m*, intercruce avanzado, F2:3 | Con el pedigrí de entrada, o como diseños nuevos |
| Líneas de introgresión y casi isogénicas | Necesitan selección por generación; sin destino |
| Mutación nueva en las generaciones del cruce, empezando por los microsatélites | Ampliación posible |
| Interferencia, entrecruzamiento obligatorio, mapas por sexo | Ampliación posible |
| Matriz de genotipos A/H/B para programas de mapeo | Guion en la guía |
| Fenotipos, QTL, análisis en mezcla | Sin destino |
| Poliploides | Sin destino |
| Herencia de orgánulos (una secuencia de cloroplasto se trata como un cromosoma más) | Límite publicado; sin destino |

**Lo que no cambia.**

- Sin `[[crosses]]`, gps 3 da los mismos bytes que gps 2.0.2, salvo donde
  aparece la versión y **salvo con `[founders]` y `selfing` mayor que 0**
  (sección 18, entrega 28b).
- Con `[[crosses]]`, lo de los individuos de `[[populations]]` sale idéntico a
  como saldría sin ella, **siempre que no haya salto de índice ni
  contaminación** (sección 10).

## 2. Vocabulario

- **Parental:** individuo de `[[populations]]` que un cruce nombra en
  `parents`. **A** es el primero y **B** el segundo.
- **Parental del cruce:** el individuo del que salen de verdad los gametos
  del cruce: el parental, o su parental purificado si `inbred_parents = true`
  (cuestión 7 de la sección 16).
- **Descendiente:** individuo que crea un cruce.
- **Población del cruce:** todo lo que el cruce escribe: descendientes, su F1
  y sus parentales purificados.
- **Planta F1:** el único individuo F1 del que salen la F2, el retrocruce, las
  RIL y los DH de un cruce.
- **Gameto:** una copia de cada secuencia, formada por un individuo diploide
  en una meiosis.
- **Entrecruzamiento:** punto entre dos bases donde el gameto cambia de una
  copia a la otra.
- **Tramo de procedencia:** trozo seguido de una copia de un descendiente que
  viene de una sola copia de un solo parental.
- **Parental purificado:** doble haploide de un parental (un gameto suyo,
  duplicado), que sustituye al parental en el cruce.
- **Grupo de herencia:** conjunto de cosas que podrían acabar en un mismo
  registro de la verdad y que se heredan juntas, de una sola copia (sección 6).
- Lo demás (copia, haplotipo, locus, locus compuesto, matriz, estructural,
  escenario, lote), como en las especificaciones anteriores.

## 3. La sección `[[crosses]]`

- **V3-CRU-01 (E26). La sección.** `[[crosses]]` es una lista. Cada entrada es
  un cruce independiente. Puede haber varios en el mismo escenario, y un
  parental puede estar en varios (decisión V3-2). Una clave desconocida es un
  error, como en todo el programa.
- **V3-CRU-02 (E26 a E29). Claves.**

  | Clave | Qué es | Valor | Entrega |
  |---|---|---|---|
  | `id` | Nombre de la población que se crea | Obligatoria; mismas reglas que el identificador de población (letras y cifras ASCII y `_ . \| + -`, sin empezar por `.`) | 26 |
  | `design` | Diseño | Obligatoria: `"f1"`, `"f2"` (26), `"backcross"`, `"ril"`, `"dh"` (27) | 26, 27 |
  | `parents` | Parentales, A × B | Obligatoria: dos identificadores de individuo | 26 |
  | `size` | Número de descendientes | Obligatoria, al menos 1 | 26 |
  | `recombination_rate` | Tasa uniforme, por base y meiosis | De 0 a 10⁻⁴, ambos incluidos; fuera, error (cuestión 1). Excluye `recombination_map`; hace falta una de las dos | 26 |
  | `recombination_map` | Mapa HapMap, relativo al TOML | Excluye `recombination_rate` | 27 |
  | `generation` | Generación filial final de la RIL (8 es la F8) | Solo en `"ril"`, y obligatoria en él; de 2 a 50 (cuestión 3) | 27 |
  | `backcrosses` | Número de retrocruces, *n* | Solo en `"backcross"`; de 1 a 50; por omisión 1 (cuestión 3) | 27 |
  | `inbred_parents` | Purificar los parentales | Booleano; por omisión `false` | 27 |
  | `coverage` | Cobertura de los descendientes y la F1 | Opcional; sustituye a la de `[reads]`; finita y no negativa, como `[reads] coverage` (`src/config.rs`, línea 2438), 0 incluido; sin `[reads]`, error (cuestión 8) | 29 |

  Una clave propia de un diseño en otro diseño es un error. Hasta la entrega
  que la trae, una clave o un valor de la tabla es un error.

  ```toml
  [[populations]]          # parental A
  id = "P1"
  size = 1

  [[populations]]          # parental B
  id = "P2"
  size = 1

  [[crosses]]
  id = "RIL"
  design = "ril"
  parents = ["P1_1", "P2_1"]
  size = 200
  generation = 8
  recombination_rate = 1e-8    # 1 cM/Mb
  ```

- **V3-CRU-03 (E26, E27). Diseños** (decisión V3-1).

  | `design` | Cómo se forma cada descendiente | Lo esperado, con A y B homocigotos distintos |
  |---|---|---|
  | `f1` | Un gameto de A y uno de B | Todos iguales y heterocigotos |
  | `f2` | Dos gametos de la planta F1 | 1 AA : 2 AB : 1 BB |
  | `backcross` | BC1: un gameto de la F1 y uno de A. BC*n*: un gameto del BC anterior y uno de A | Solo AA y AB; heterocigosis (½)ⁿ |
  | `ril` | F2 y autofecundaciones hasta la F*g*; dos gametos por generación y línea | Heterocigosis (½)^(g−1); en la F8, 0,78 % |
  | `dh` | Un gameto de la F1, duplicado | AA o BB, 1 : 1; sin heterocigotos |

  Las reglas que acompañan a los diseños:

  - F2, retrocruce, RIL y DH de un cruce salen de **una sola planta F1**.
  - Los linajes son independientes: cada RIL sale de una planta F2 distinta y
    cada BC*n* de su propia cadena de plantas. No se publican plantas
    intermedias. Es un límite: en la población final no hay hermanos que
    compartan tramos, salvo lo que comparten por la F1.
  - El retrocruce vuelve siempre a A.
  - Los dos parentales pueden ser el mismo individuo (una familia de
    autofecundación).
  - El primer parental manda el orden de las copias: en la F1, la copia 1 es el
    gameto de A y la copia 2 el de B. En el retrocruce, la copia 1 es el
    gameto de A. Cuando los dos gametos salen del mismo individuo (F2, RIL),
    la copia 1 es el gameto de posición 1 y la copia 2 el de posición 2
    (V3-SEM-01; cuestión 5).

- **V3-CRU-04 (E26). Sin encadenar.** Los parentales son siempre individuos de
  `[[populations]]`. Nombrar en `parents` un descendiente de otro cruce, o un
  individuo que no existe, es un error.
- **V3-CRU-05 (E26). Qué queda rechazado hasta que llegue.** Con
  `[[crosses]]` es un error de configuración, que dice en qué versión llega:

  | Qué | Se admite desde |
  |---|---|
  | `[microsatellites]` (y con ella el tartamudeo) | 28 |
  | Estructurales: `[structural]` y `structural_rate` de `[founders]` | 28 |
  | Salto de índice y contaminación | 29 |

## 4. Los parentales

- **V3-PAR-01 (E26). De dónde salen** (decisión V3-4). Vale cualquier individuo
  de `[[populations]]`, nombrado por su identificador: de la matriz, de los
  fundadores de `[founders]` o de genotipos suministrados en un VCF. La meiosis
  no distingue de dónde viene.
- **V3-PAR-02 (E26). Solo diploides.** `[[crosses]]` exige `ploidy = 2`; con
  otra ploidía, error.
- **V3-PAR-03 (E26). No se exige homocigosis.** Un cruce entre parentales
  heterocigotos es válido. `scenario.json` anota la heterocigosis de cada
  parental: el número de registros de la verdad en que sus dos copias llevan
  alelos distintos, y su fracción sobre los registros de ese grupo en el
  escenario, por separado para SNP e *indels*, microsatélites y estructurales
  (cuestión 9).
- **V3-PAR-04 (E27). Purificación.** Con `inbred_parents = true`, gps
  sustituye cada parental del cruce por un doble haploide suyo, y ese es el
  que se cruza. Está **desactivada por omisión**.
  - Los parentales purificados son individuos del cruce: `<id>_A` y `<id>_B`,
    con su VCF, haplotipos, lecturas y tramos.
  - Son homocigotos en todo, sea cual sea la fuente del parental.
  - Los individuos de `[[populations]]` no cambian.
  - Con el mismo individuo dos veces en `parents`, `<id>_A` y `<id>_B` son dos
    dobles haploides distintos, cada uno de su propio gameto (cuestión 6).

## 5. La meiosis

- **V3-MEI-01 (E26). Un gameto.** Para cada gameto de un individuo diploide y
  cada secuencia:
  1. se sortea el número de entrecruzamientos, de Poisson con media la
     longitud genética de la secuencia en Morgan;
  2. se sortea la posición de cada uno según la tasa o el mapa;
  3. se sortea con qué copia empieza el gameto, cada una con probabilidad ½;
     cambia de copia en cada entrecruzamiento.

  La longitud genética es la suma de la tasa en los *L* − 1 huecos entre bases
  de una secuencia de *L* bases.
- **V3-MEI-02 (E26). Sin interferencia** (decisión V3-3). Los
  entrecruzamientos de una meiosis son independientes (modelo de Haldane). No
  hay entrecruzamiento obligatorio. El mismo mapa vale para los dos gametos:
  no hay mapas por sexo.
- **V3-MEI-03 (E26). Cada secuencia es un cromosoma** (decisión V3-11). Dos
  secuencias segregan de forma independiente. No hay forma de declarar que dos
  secuencias son ventanas de un mismo cromosoma.
- **V3-MEI-04 (E26, E27). Tasa o mapa.** Cada cruce lleva una de
  `recombination_rate` o `recombination_map`, nunca las dos. Son claves propias
  del cruce: las de `[founders]` no se usan para la meiosis. El mismo fichero
  de mapa puede servir a las dos.
  - Unidades, las de la versión 2: 10⁻⁸ por base es 1 cM/Mb.
  - La tasa de la meiosis **no** lleva el factor 1 − F de la autofecundación de
    los fundadores (V2-AUT-01).
- **V3-MEI-05 (E27). El mapa.** Mismo formato, comprobaciones y errores que en
  la versión 2 (V2-REC-02), y el mismo relleno del tramo sin información antes
  de la primera fila, con su aviso y su anotación (V2-REC-03). Una secuencia de
  la referencia sin filas es un error. Los errores nombran el cruce.
  El hueco entre las bases *k* y *k* + 1 (base 1) toma la tasa de la fila que
  cubre la base *k* + 1, como msprime con un corte en *k*; la tasa de la base
  1 no se usa nunca (cuestión 2).
- **V3-MEI-06 (E26). Coste.** Las generaciones intermedias no se guardan. De
  cada descendiente solo se guardan sus tramos.

## 6. Qué se hereda junto

Un corte dentro o cerca de un estructural, un *indel* o un microsatélite
podría dar media deleción, o una combinación que ningún parental tenía. La
regla es la decisión V3-5.

- **V3-HER-01 (E26, E28). El grupo de herencia.** En cada meiosis, se unen en
  un grupo, cuando se pisan **o se tocan**, y de forma transitiva:
  - los tramos de registro de los loci, los mismos que usa el escritor de la
    verdad (26);
  - el ancla y el tracto de cada microsatélite (28);
  - las zonas de los estructurales de las **dos** copias que se emparejan: la
    huella y, en una duplicación dispersa, el origen (28).

  Los loci entran con sus tramos de registro de `locus_spans`
  (`src/structural.rs`, línea 1448), calculados sobre **todos** los loci del
  escenario, con los inicios combinados de lo suministrado: no solo los que
  lleva el parental ni los `REF` en bruto. Es la condición para que ningún
  registro de un descendiente quede repartido entre dos grupos.

  Todo el grupo se hereda de una sola copia: la del tramo que contiene el
  principio del grupo. Ningún registro de un descendiente mezcla dos copias
  parentales.

  El origen y la huella de una duplicación dispersa son zonas distintas: solo
  caen en el mismo grupo si se pisan o se tocan.
- **V3-HER-02 (E26, E28). Qué pasa con un corte dentro de un grupo.**

  | Grupo | Regla | Entrega |
  |---|---|---|
  | Contiene la huella de un estructural en que las dos copias difieren | El entrecruzamiento **se descarta** | 28 |
  | Cualquier otro (loci, *indels*, tractos, estructural que llevan las dos copias, origen de una dispersa sin huella diferente en el grupo) | El entrecruzamiento **se desplaza** al final del grupo | 26 |

  - Las dos copias **llevan el mismo estructural** cuando dan el mismo
    registro de la verdad: misma clase, ancla, longitud y contenido insertado,
    divergencia incluida. Es el caso de la misma entrada de `[structural]
    list` puesta en las dos copias, que hoy sale en un registro `1|1`.
  - Un entrecruzamiento desplazado más allá de la última base de la secuencia
    desaparece y se cuenta como descartado.
  - Las posiciones se sortean de forma independiente, con repetición. Dos
    entrecruzamientos en el mismo hueco, o desplazados al mismo borde, se
    anulan; los dos cuentan como sorteados.

  Los desplazados y los descartados se cuentan en `scenario.json`. Con
  estructurales densos y largos, el mapa realizado queda algo más corto que el
  pedido.
- **V3-HER-03 (E26). Cómo se transmite cada cosa.** Un SNP aislado sigue al
  tramo que contiene su posición. Los *indels*, loci compuestos,
  microsatélites, variantes privadas y estructurales siguen a su grupo.
- **V3-HER-04 (E28). Ya anulado.** El descendiente recibe los alelos tal como
  estaban en la copia parental, con lo que anulan sus estructurales **ya
  anulado**. No se vuelve a anular en el descendiente. El alelo `*` se hereda
  igual.
- **V3-HER-05 (E28). Duplicaciones.** Lo que inserta una duplicación heredada
  es **lo mismo que en su parental**. No se recalcula. Muchos individuos pueden
  llevar la misma duplicación.
  **Límite publicado:** si el origen de una duplicación dispersa queda en un
  tramo que viene de la otra copia parental, su `ORIGIN` y el chain del
  descendiente no coinciden con el origen de su propio haplotipo.
- **V3-HER-06 (E28). Microsatélites.** Se heredan con su número de
  repeticiones, sin mutar. El tartamudeo de las lecturas actúa como siempre.
- **V3-HER-07 (E26). Sin mutación nueva** (decisión V3-6). Un descendiente solo
  lleva lo de sus parentales. `[private]`, los estructurales de
  `[structural]`, `[roh]` y la endogamia (`inbreeding`,
  `individual_inbreeding`) actúan solo sobre los individuos de
  `[[populations]]`, también al elegir portadores; su resultado se hereda.

## 7. Nombres y orden

- **V3-NOM-01 (E26). Nombres** (decisión V3-9).

  | Individuo | Nombre |
  |---|---|
  | Descendiente número *n* | `<id>_<n>`, con ceros a la izquierda según `size`, como en una población (`RIL_001` con `size = 200`) |
  | Planta F1, en `f2`, `backcross`, `ril` y `dh` | `<id>_F1` |
  | Parentales purificados (E27) | `<id>_A` y `<id>_B` |

  En el diseño `f1` los descendientes son las F1 y no hay `<id>_F1`.
- **V3-NOM-02 (E26). La planta F1 se escribe** (decisión V3-7), con su VCF,
  haplotipos, lecturas y tramos. Las demás generaciones intermedias, no.
- **V3-NOM-03 (E26). Orden.** En el VCF, las lecturas y `scenario.json`, los
  individuos de los cruces van detrás de todos los de `[[populations]]`, en el
  orden de los cruces. Dentro de cada cruce: `<id>_A` y `<id>_B` (si hay
  purificación), `<id>_F1` y los numerados en orden (cuestión 4). Este orden forma parte de la garantía de que los
  parentales no cambian (V3-SEM-02): los campos del VCF que toman el valor de
  la primera copia con un `ALT` siguen tomándolo de un individuo de
  `[[populations]]`.
- **V3-NOM-04 (E26). Errores de configuración**, todos con su prueba, sin
  salida y nombrando el cruce:

  | Caso | |
  |---|---|
  | `id` de cruce igual al de una población o al de otro cruce | |
  | Nombre de descendiente, F1 o parental purificado igual al de otro individuo (por ejemplo, un `individual_ids` que ya se llama `RIL_F1` o `RIL_001`) | |
  | Una lista por individuo que nombra a un descendiente: `[structural] list`, `[roh] list`, `[snvs] changes`, `[snvs] genotypes` | Los descendientes solo heredan. En `[snvs] genotypes` es una excepción a la regla de hoy, que ignora y anota las muestras del VCF que no son individuos del escenario (`src/supplied.rs`, líneas 516 a 518) |
  | `parents` sin dos elementos, o con un individuo que no está en `[[populations]]` | |
  | `ploidy` distinta de 2 | |
  | `size = 0` | |
  | Ni `recombination_rate` ni `recombination_map`, o las dos | |
  | Más de 100 000 individuos en el escenario, contando los de los cruces | Es el tope de hoy (`src/config.rs`, `MAX_INDIVIDUALS`) |

  Los dos parentales iguales **no** son un error. Los genotipos suministrados
  no tienen que traer a los descendientes.

## 8. La verdad y las salidas

- **V3-VER-01 (E26). Verdad por el camino de hoy.** Los individuos de los
  cruces son columnas del VCF de verdad, con la misma fase, los mismos
  registros y las mismas reglas que los demás. Con `[output] haplotypes` y
  `chain`, tienen sus ficheros como los demás. Un alelo que no lleva ningún
  individuo del escenario no sale.
- **V3-VER-02 (E26). Identidad con la procedencia.** Cada copia de cada
  individuo de un cruce es, tramo a tramo, la copia parental que dice
  `ancestry.tsv`.
- **V3-VER-03 (E26). `ancestry.tsv`.** Se escribe siempre que haya
  `[[crosses]]`, en el directorio de salida, junto a `scenario.json`. Fichero de texto con tabuladores, con cabecera y una fila por
  tramo de cada copia de cada individuo de un cruce:

  ```
  individual	copy	sequence	start	end	parent	parent_copy
  RIL_001	1	chr1	1	412337	P1_1	1
  RIL_001	1	chr1	412338	1000000	P2_1	2
  ```

  | Columna | Qué es |
  |---|---|
  | `individual` | El individuo del cruce |
  | `copy` | Su copia, 1 o 2 |
  | `sequence` | Secuencia de la referencia |
  | `start`, `end` | Primera y última base del tramo, en coordenadas de la referencia, **base 1 y cerradas**, como `[roh] list` |
  | `parent` | Parental del cruce del que viene el tramo (vocabulario, sección 2) |
  | `parent_copy` | Copia de ese parental, 1 o 2 |

  - El origen es **siempre un parental del cruce**, también tras varias
    generaciones. Nunca una planta intermedia ni la F1.
  - Con purificación, `parent` es `<id>_A` o `<id>_B`, siempre con
    `parent_copy = 1` (sus dos copias son idénticas), y los tramos seguidos
    del mismo purificado se funden. Las filas propias de `<id>_A` y `<id>_B`
    dicen de qué copia del parental original viene cada trozo (cuestión 7).
  - Los tramos de cada copia cubren cada secuencia entera, en orden, sin huecos
    ni solapes.
  - Las filas van por individuo, en el orden de V3-NOM-03; dentro de él, por
    copia; luego por secuencia, en el orden de la referencia; y por `start`
    (cuestión 4).
  - Dos tramos seguidos se diferencian en `parent` o en `parent_copy`: cada
    borde es un punto de recombinación visible. Un entrecruzamiento entre dos
    copias del mismo origen no se ve; los sorteados se cuentan en
    `scenario.json`.
- **V3-VER-04 (E26). `scenario.json`.** Con `[[crosses]]` anota además, por
  cruce:
  - el diseño, los parentales, el tamaño y lo propio del diseño
    (`generation`, `backcrosses`, `inbred_parents`, `coverage`);
  - la recombinación: la tasa, o el nombre y la huella BLAKE3 del mapa (y las
    bases rellenadas por secuencia);
  - la heterocigosis de cada parental;
  - los recuentos: entrecruzamientos sorteados por generación, desplazados y
    descartados; las meiosis de la purificación y la de la planta F1 se
    cuentan aparte de las de cada generación.

  Los individuos de los cruces tienen su entrada en `individuals`, como los
  demás, con el `id` del cruce como población. Sin `[[crosses]]`, `scenario.json` no cambia.
- **V3-VER-05 (E26). `.trees`** (decisión V3-13). Con `[founders]` y
  `[output] trees`, el `.trees` es el de los fundadores y **no** recoge el
  cruce. Lo que relaciona a los descendientes con los parentales es
  `ancestry.tsv`.
- **V3-VER-06 (E26). Con `[founders]`.** Un cruce no es una población de
  `[[populations]]`: su `id` no tiene que ser un deme (V2-FUN-03). Sus
  parentales pueden ser fundadores.
- **V3-VER-07 (E26). Sin formatos añadidos.** No se escribe fichero de pedigrí
  ni matriz A/H/B.

## 9. Lecturas y cobertura

- **V3-LEC-01 (E26). Mismo generador.** Desde la entrega 26, las lecturas de un individuo de un
  cruce se generan como las de cualquier otro, con sus alelos y estructurales
  por copia, y con errores, PCR y quimeras según `[reads]`. El tartamudeo
  exige `[microsatellites]`, que con `[[crosses]]` se admite desde la entrega
  28 (V3-CRU-05).
- **V3-LEC-02 (E29). Cobertura** (decisión V3-10). `coverage` en un cruce
  sustituye a `[reads] coverage` para sus descendientes y su F1. Los demás
  parámetros de las lecturas son los de `[reads]`. Los parentales, también los
  purificados, usan la de `[reads]`.
- **V3-LEC-03 (E29). Avisos.** El aviso por volumen de lecturas suma la
  cobertura que usa cada individuo. Los avisos de tamaño cuentan a los
  individuos de los cruces (sección 12).

## 10. Salto de índice y contaminación

Todo en la entrega 29 (decisión V3-14). Hasta entonces, se rechazan
(V3-CRU-05).

- **V3-SIC-01. Cada cruce es una población** para la contaminación al azar:
  descendientes, F1 y parentales purificados. Los parentales originales siguen
  en la suya. La regla de hoy se aplica igual: con contaminación al azar, en
  cada población con algún individuo sin donante indicado tiene que haber de
  dónde sacar un donante (`src/config.rs`, líneas 2607 a 2617). Por eso dos
  parentales en poblaciones de `size = 1`, como el ejemplo de V3-CRU-02, son
  un error con contaminación al azar; la guía lo dice.
- **V3-SIC-02. Donante indicado.** El donante y el receptor pueden ser
  cualquier individuo, parental o descendiente, en los dos sentidos. Los
  nombres se comprueban después de crear los individuos de los cruces.
- **V3-SIC-03. Salto de índice.** Como hoy, cada pareja puede saltar a
  cualquier otro individuo del escenario. Por eso, **añadir un cruce puede
  cambiar las lecturas de los parentales**.
- **V3-SIC-04. Coberturas distintas en el salto de índice.** Se deja como es: lo que salta de un
  parental a 30× pesa mucho más en el fichero de un descendiente a 1× (unas 30
  veces la fracción que habría con coberturas iguales). La guía lo explica con
  esta cuenta.
- **V3-SIC-05. Coberturas distintas en la contaminación** (cuestión 11). La
  contaminación se mide **en el fichero del receptor**: `fraction` es la
  fracción de parejas ajenas que acaban en él, sea cual sea la cobertura de
  cada uno. Para ello, la probabilidad con que se copia cada pareja del
  donante se multiplica por el cociente entre la cobertura del receptor y la
  del donante. Vale para el donante indicado y para la contaminación al
  azar.
  - Con coberturas iguales el factor es 1 y la salida es la de hoy, byte a
    byte.
  - Una pareja se sigue copiando a lo sumo a un receptor. Si la probabilidad
    de copia, o la suma de las de todos los receptores de un donante, pasa de
    1, se usa 1: el donante no tiene parejas suficientes. Entonces gps avisa,
    y `fraction_realized` de `scenario.json` dice la fracción conseguida.
  - El salto de índice sigue medido desde el donante (V3-SIC-04): es otro
    fenómeno, un fallo del lote y no ADN ajeno en el tubo de una muestra.
  - La prueba: con un donante a 30× y un receptor a 1×, `fraction_realized`
    queda cerca de la fracción pedida, y la variante sin el factor da en
    torno a un 61 % con `fraction = 0.05`.

## 11. Semillas, reproducibilidad y lotes

- **V3-SEM-01 (E26). Un flujo por gameto** (decisión V3-12). Cada gameto sortea
  de su propio flujo, derivado de la semilla raíz con el cruce, el **número**
  del descendiente dentro del cruce (no su nombre), la generación, la
  **posición del gameto** (1 o 2, no el nombre del parental: con el mismo
  parental dos veces, los dos gametos tienen que ser distintos) y la
  secuencia. Por ejemplo, `("meiosis", ["RIL", "17", "5", "1", "chr1"])`.
  Los flujos de la planta F1 y de los parentales purificados, que no tienen
  número de descendiente, y la forma de numerar la generación en cada diseño
  los fija la arquitectura, cumpliendo V3-SEM-02.
- **V3-SEM-02 (E26 a E29). Garantías**, cada una con su prueba:
  - añadir `[[crosses]]` no cambia ningún byte de lo de los individuos de
    `[[populations]]` (columna del VCF, haplotipos y lecturas), sin salto de
    índice ni contaminación;
  - subir `size` no cambia los tramos ni los alelos de los descendientes que ya
    había, aunque cambie el ancho de sus nombres. La prueba cruza de 999 a
    1000;
  - añadir una secuencia no cambia el número, la posición ni la copia inicial
    de los entrecruzamientos sorteados en las demás. Los tramos coinciden si
    además no cambian los loci de esas secuencias, que con sitios generados sí
    cambian (los flujos `snp_positions` e `indel_anchors` no llevan la
    secuencia, `src/matrix.rs`, líneas 854 y 886), y con ellos los grupos de
    herencia. La prueba usa variantes suministradas o ninguna;
  - añadir un cruce no cambia los otros, sin salto de índice ni contaminación;
  - en una familia de autofecundación (los dos parentales iguales) con
    parental heterocigoto, los dos gametos de cada descendiente difieren;
  - mismos bytes con cualquier número de hilos.

  La segunda garantía es de tramos y alelos, no de lecturas: las lecturas salen
  de flujos con el nombre del individuo (`src/run.rs`, flujos `reads`,
  `stutter`, `pcr` y `chimera`), que cambia con el ancho.
- **V3-SEM-03 (E26). Reproducibilidad.** La meiosis no usa Python. Vale lo de
  F1-LOT-05 y V2-LOT-01, con su salvedad para los parentales de `[founders]`.
- **V3-LOT-01 (E26, E27). Lotes.** Las claves de `[[crosses]]` pueden ser
  huecos de la tabla de `gps batch`, sin reglas nuevas. La huella de
  reanudación incluye el mapa de recombinación de cada cruce (como V2-LOT-03).

## 12. Escala y avisos

- **V3-ESC-01 (E26). Sin topes ni avisos nuevos** (decisión V3-8). Siguen los
  topes de hoy: 100 000 individuos en el escenario y 10⁸ bases de referencia
  **simulada** (`src/config.rs`, `MAX_INDIVIDUALS` y `MAX_REFERENCE_LENGTH`).
  Los avisos de hoy (más de 10 Mb, más de 1000 individuos, volumen de lecturas)
  cuentan también a los individuos de los cruces (`src/run.rs`,
  `size_warnings` y `read_volume_warning`).
- **V3-ESC-02 (E25, medida el 29/12/2026 con gps 2.0.2).** Caso: un
  cromosoma de 100 Mb, 502 individuos (aproximación de una F2 de 500 más 2
  parentales), 100 000 SNP y 10 000 *indels* (109 962 registros en la
  verdad), 8 hilos, con la máquina libre. Datos en
  `benchmarks/version-3/resultados-entrega-25.tsv`.

  | Escenario | Tiempo | Memoria máxima | Salida |
  |---|---|---|---|
  | Sin lecturas | 19 s | 160 MB | 126 MB |
  | Lecturas a 1× (167 millones de parejas) | 8,1 min | 1,7 GB | 38,5 GB |

  El coste lo marcan las lecturas, sobre todo en disco. La memoria queda muy
  por debajo del límite de 12 GB de las puertas, así que la decisión «sin
  topes ni avisos nuevos» se sostiene; el aviso de hoy por volumen de
  lecturas ya cubre el disco.

  Es una aproximación: gps 2.0.2 no cruza, así que se miden 502 individuos de
  una población con el mismo número de sitios. Acota también las 200 RIL que
  recomendaba la decisión V3-8 (202 individuos sobre el mismo cromosoma), y el
  origen de los parentales (matriz o VCF) no cambia el coste de escribir la
  descendencia.

- **V3-ESC-03 (E29). Banco.** El cierre añade una fila del banco con un cruce.

## 13. La guía y los ejemplos

**V3-GUI-01 (E29).** La guía tiene una sección de cruces y dice:

- **Ninguna fuente da por sí sola un parental homocigoto en todo.** Las
  variantes privadas y los estructurales van por copia, y en los fundadores la
  autofecundación deja tramos heterocigotos (sección 18). Los tramos de
  homocigosis tampoco igualan privadas ni estructurales.
- **La purificación (`inbred_parents = true`) genera parentales puros cuando
  hay estructurales.** Sin ella, un estructural de una sola copia llega a la
  planta F1 con probabilidad ½, y si llega, acaba en la mitad de las RIL. Para
  ver segregar un estructural sin purificar, hay que ponerlo en las dos copias
  del parental con `[structural] list`.
- Cada secuencia es un cromosoma. Con secuencias cortas casi no hay
  recombinantes (en 1 Mb a 1 cM/Mb, un entrecruzamiento cada cien gametos); una
  población de mapeo pide cromosomas enteros.
- Cómo autofecundar una planta una generación con su propia recombinación
  (`design = "f1"` con el mismo individuo dos veces en `parents`), con un
  ejemplo, y cómo se sacan de `ancestry.tsv` los tramos homocigotos por
  descendencia: donde las dos copias tienen el mismo `parent` y `parent_copy`
  (petición del estudio de evaluación, 02/01/2027).
- En una nota breve: el modelo es de Haldane, así que las herramientas de mapas
  se configuran con Haldane.
- Todos los descendientes de F2, retrocruce, RIL y DH salen de una sola planta
  F1, y sus linajes son independientes.
- Cómo calibrar parentales de la matriz: dos líneas puras de una población con
  frecuencia *p* difieren en un sitio con probabilidad 2*p*(1 − *p*), así que
  con un espectro de variantes raras casi no difieren.
- El `.trees` no recoge el cruce.
- El peso del salto de índice con coberturas distintas (V3-SIC-04).
- Los límites publicados: el de las duplicaciones dispersas (V3-HER-05), la
  longitud del mapa realizado (V3-HER-02) y los orgánulos.

**V3-GUI-02 (E29).** Ejemplos: una F2 y unas RIL de tomate con parentales de un
VCF. Un guion corto que saque la matriz A/H/B de `ancestry.tsv` y el VCF.
Un ejemplo propio, `uso/cruces.toml`, que se ejecuta en las pruebas como
`uso/fundadores.toml`; las claves de `[[crosses]]` figuran además, comentadas,
en `uso/referencia.toml`, que la prueba de `tests/examples.rs` admite como
claves desactivadas. En el cierre se decide si se descomentan (cuestión 10). La
frase de la sección 1 de `uso/GUIA.md` que dice que gps no hace «cruces,
pedigríes» se corrige (los pedigríes siguen fuera).

## 14. Validación y criterios de aceptación

Cada prueba se demuestra **fallando** contra su variante defectuosa (sección 4
de `CLAUDE.md`). En lo que sigue, A y B son parentales homocigotos que
difieren en el sitio.

### 14.1. Identidad, exacta

- **V3-VAL-01 (E26, E28). Alelos y procedencia.** Cada copia de cada
  descendiente coincide con la copia parental que da `ancestry.tsv`. Se compara
  por secuencia de haplotipo (`bcftools consensus` o el FASTA de haplotipos) o
  por registro, **no por `POS`**: el escritor alinea a la izquierda y funde
  registros. Lo compara un guion propio y corto, no el código de gps. Falla si
  tramos y alelos salen de flujos distintos. Para que falle también con un
  borde desplazado una base, el fixture tiene parentales que difieren en una
  base de cada dos (bases alternas: seguidas se tocarían y formarían un solo
  grupo). Un grupo que mezcla dos copias **no** lo caza esta prueba: el
  haplotipo sigue siendo, tramo a tramo, el de `ancestry.tsv`; lo cazan
  V3-VAL-02 y V3-VAL-04 con su fixture saturado.
- **V3-VAL-02 (E26). Parentales sin cambios.** El VCF con `[[crosses]]`,
  recortado a las nueve primeras columnas y las de `[[populations]]`, es
  idéntico byte a byte al de sin `[[crosses]]`, cabecera aparte. Así falla
  también un `ALT` reordenado. Fixture **saturado**: una secuencia corta (unos
  10 kb), tasa de 10⁻⁴ (un Morgan) y loci suministrados pegados o que se
  anulan, cubriendo buena parte de la secuencia, con parentales heterocigotos
  en ellos. Con un fixture ordinario un corte casi nunca cae entre dos loci
  que el escritor funde, y la prueba no podría fallar.
- **V3-VAL-03 (E26). Tramos bien formados**, como en V3-VER-03.
- **V3-VAL-04 (E26, E27). Mendel.** `bcftools +mendelian2` (1.24) sobre los
  tríos con individuos escritos: F1 frente a (A, B), F2 frente a (F1, F1) y
  BC1 frente a (F1, A). En un BC*n* con *n* > 1 no hay trío escrito: la planta
  BC anterior no se publica. El pedigrí va en un fichero con `-P`, de cinco
  columnas (`<ignorada>`, hijo, padre, madre, sexo); la autofecundación repite
  el padre como madre. La prueba exige `nmerr = 0`, `ngood` igual a sitios ×
  tríos, y `sites_many_als`, `sites_no_rule` y `nmissing` a cero; si no,
  pasaría en vacío. Las secuencias del fixture no se llaman `X`, `Y` ni `MT`,
  porque las reglas por omisión son las de GRCh37. Mismo fixture saturado que
  V3-VAL-02.
- **V3-VAL-04b (E26). Copia 1 de la F1.** En `ancestry.tsv`, toda fila de una
  F1 con `copy = 1` tiene `parent` = A. La identidad de V3-VAL-01 no lo caza
  si tramos y alelos se intercambian a la vez.

### 14.2. Estadísticos

Con semillas fijas y tasa de falsa alarma declarada.

| Requisito | Prueba | Esperado | Variante que debe fallar |
|---|---|---|---|
| **V3-VAL-05 (E26)** | Segregación F2, con sitios al principio de cada secuencia o tasa baja (lejos del principio, con mucha recombinación, la copia inicial no se nota) | 1 : 2 : 1, sobre sitios de secuencias distintas | El gameto empieza siempre por la misma copia; F2 por cruce con un parental en vez de autofecundación |
| **V3-VAL-06 (E27)** | Segregación BC1 y DH | 1 : 1; sin heterocigotos en DH | El DH duplica siempre la copia 1 de la F1 (la caza la segregación); el DH duplica una copia al azar de la F1 sin recombinar (da 1 : 1 y la cazan V3-VAL-08 y V3-VAL-10) |
| **V3-VAL-07 (E27)** | Heterocigosis de la RIL, contada por línea y secuencia, no por sitio | (½)^(g−1): 3,125 % en F6, 0,78 % en F8 | Cruce entre hermanos; una generación de más o de menos |
| **V3-VAL-08 (E26, E27)** | Número de entrecruzamientos, en `ancestry.tsv` de las copias de una F2 (E26: cada borde en que cambia `parent` es un entrecruzamiento de la meiosis de la planta F1, cuyas copias vienen enteras de A y de B) o de un DH (E27), contando solo los bordes en que cambia `parent`, con parentales homocigotos distintos; los recuentos de `scenario.json` no sirven de esperado. Con parentales de `[founders]` y `selfing` alto, la misma media | Poisson: media la longitud en Morgan, índice de dispersión 1 | Tasa × 2; un entrecruzamiento obligatorio colado; el factor 1 − F de la autofecundación aplicado a la meiosis |
| **V3-VAL-09 (E26, E27)** | Posiciones, contadas como en V3-VAL-08 | Uniformes; con mapa, su distribución acumulada; un punto caliente concentra los puntos | Posiciones uniformes ignorando el mapa |
| **V3-VAL-10 (E27)** | Función de mapa, en DH o BC1, con marcadores a 50 y 100 cM, contada por `parent` | Recombinantes ½(1 − e^(−2d)): 0,316 y 0,432 | El gameto cambia de copia una sola vez (da 0,393 y 0,632) |
| **V3-VAL-11 (E27)** | Expansión del mapa en RIL | 2r/(1 + 2r) en el límite; a 10 cM, 0,153 (F20, o la recursión de dos loci para F*g*) | La RIL no acumula los entrecruzamientos de cada generación |
| **V3-VAL-12 (E26)** | Independencia entre secuencias | Recombinantes ½ | Un solo sorteo de copia inicial para todas las secuencias |
| **V3-VAL-13 (E26)** | Grupos de loci, con el fixture saturado de V3-VAL-02; los grupos los calcula el guion de la prueba, no gps | Ningún borde de tramo cae dentro de un grupo de herencia | Sin desplazamiento |
| **V3-VAL-14 (E28)** | Huellas heterocigotas, con un caso **saturado** (estructurales que cubren casi toda la secuencia) | Casi no hay recombinación; los descartados se cuentan; la longitud realizada baja en la fracción cubierta | Desplazar en vez de descartar; no descartar |

### 14.3. Invariantes

- **V3-VAL-15 (E26).** Sin `[[crosses]]`, los mismos bytes que gps 2.0.2
  (huella congelada), salvo con `selfing` mayor que 0 (V3-AUT-05).
- **V3-VAL-16 (E26).** Las garantías de V3-SEM-02.
- **V3-VAL-17 (E26, E28).** La puerta externa del VCF (`bcftools norm
  --check-ref e` y `bcftools consensus` de cada copia) pasa con descendientes,
  también con estructurales y microsatélites heredados.
- **V3-VAL-18 (E26).** Cada error de V3-NOM-04 y cada rechazo de V3-CRU-05
  tiene su prueba.

### 14.4. Juez independiente

- **V3-VAL-19 (E27). msprime con pedigrí fijo** (modelo `fixed_pedigree`, con
  el mismo mapa; admite la autofecundación). Para la RIL y el retrocruce de
  varias generaciones se compara la distribución del número y la longitud de
  los tramos de gps con la de msprime, contados por `parent`: las líneas de un
  cruce comparten la planta F1, así que los bordes entre las dos copias de un
  parental no son independientes entre líneas. Es una prueba de dos muestras,
  no de identidad. El doble haploide no se expresa en un pedigrí y queda
  fuera. Usa el entorno de Python del ayudante, que ya es dependencia de
  las puertas.

### 14.5. Errores silenciosos que las pruebas deben cubrir

| Error | Lo caza |
|---|---|
| Coordenadas desplazadas una base entre mapa, tramos y VCF | V3-VAL-01 (bases alternas), V3-VAL-09 y el juez V3-VAL-19 |
| Tasa por base confundida con cM/Mb | V3-VAL-08 |
| El factor 1 − F aplicado a la meiosis | V3-VAL-08, con `[founders]` y `selfing` |
| La copia 1 de la F1 que no viene de A | V3-VAL-04b |
| Lo insertado por una duplicación recalculado en el descendiente | V3-VAL-01 y V3-VAL-17 (entrega 28) |
| Un alelo anulado en el parental que reaparece, o que se pierde por anularlo otra vez | V3-VAL-01 y V3-VAL-17 (entrega 28) |
| Un grupo que mezcla dos copias | V3-VAL-02 y V3-VAL-04, con fixture saturado |
| El flujo de una meiosis derivado del nombre del descendiente | V3-VAL-16 (subir `size` de 999 a 1000) |
| El flujo de un gameto derivado del nombre del parental | V3-VAL-16 (familia de autofecundación) |

## 15. Decisiones

Todas tomadas por el responsable el 29/12/2026.

| Decisión | Lo decidido |
|---|---|
| V3-1. Diseños | F1, F2, BC*n* (BC1 por omisión), RIL y DH. Una sola planta F1 por cruce; el mismo parental dos veces se admite; linajes independientes |
| V3-2. Descripción | Un esquema fijo por diseño en `[[crosses]]`, sin encadenar; por dentro, una sucesión de gametos |
| V3-3. Meiosis | Sin interferencia ni entrecruzamiento obligatorio; tasa o mapa con claves propias del cruce; un mapa para los dos sexos |
| V3-4. Parentales | Cualquier individuo de `[[populations]]`; solo diploides; sin exigir homocigosis; `inbred_parents` por cruce, desactivada por omisión |
| V3-5. Unidad de herencia | El grupo de lo que podría compartir registro, de una copia y ya anulado; se descarta en huellas en que las copias difieren y se desplaza en lo demás |
| V3-6. Mutación nueva | Ninguna en la 3.0; la de microsatélites, primera ampliación |
| V3-7. Procedencia | `ancestry.tsv`, base 1 y cerrado; la F1 escrita; sin pedigrí ni A/H/B |
| V3-8. Escala | Sin topes ni avisos nuevos; medir en la entrega 25 |
| V3-9. Nombres | Declarados en el cruce; `<id>_<n>`, `<id>_F1`, `<id>_A`, `<id>_B`; casos límite como errores |
| V3-10. Cobertura | `coverage` por cruce, para descendientes y F1 |
| V3-11. Secuencias | Cada secuencia es un cromosoma |
| V3-12. Semillas | Un flujo por gameto, a partir del número del descendiente |
| V3-13. `.trees` | El de los fundadores, sin el cruce |
| V3-14. Salto y contaminación | Cada cruce es una población; donante parental o descendiente; con salto, las lecturas de los parentales pueden cambiar; el peso con coberturas distintas se explica |

## 16. Cuestiones para el responsable

El planteamiento no las fijaba. El responsable las decidió una a una el
30/12/2026; lo decidido está ya en los requisitos que cita cada una.

1. **Límites de `recombination_rate` en un cruce.** El mapa hereda el techo de
   10⁻⁴ por base de la versión 2 (lo aplica el lector), que allí se puso por
   msprime. *Propuesta:* el mismo intervalo [0, 10⁻⁴] para la tasa uniforme.
   **Decidida por el responsable (30/12/2026): así.** Con 0 el cruce no
   recombina; fuera del intervalo, error.
2. **A qué hueco se aplica cada fila del mapa.** En la versión 2, la fila en la
   posición `p` empieza en la base `p + 1`. *Propuesta:* el hueco entre las
   bases `k` y `k + 1` (base 1) toma la tasa de la fila que cubre la base
   `k + 1`, como hace msprime con un corte en `k` (comprobado con msprime
   1.4.5 en la revisión); la tasa de la base 1 no se usa nunca. El juez de
   msprime lo comprueba. **Decidida por el responsable (30/12/2026): así.**
3. **Límites de `generation` y `backcrosses`.** *Propuesta:* `generation`
   obligatoria en `ril` y al menos 2; `backcrosses` al menos 1; un máximo
   generoso para las dos (1000), para que una errata no cuelgue el programa.
   **Decidida por el responsable (30/12/2026), con un máximo de 50** para las
   dos: más ya es desmesurado. Fuera de los límites, error.
4. **Orden dentro de un cruce y en `ancestry.tsv`.** *Propuesta:* `_A`, `_B`,
   `_F1` y los numerados; las filas, por individuo en ese orden, copia,
   secuencia de la referencia y `start`. **Decidida por el responsable
   (30/12/2026): así.**
5. **Orden de las copias en F2, RIL y BC*n* con *n* > 1.** *Propuesta:* la
   copia 1 es el primer gameto que se sortea; en el retrocruce, el de A (ya
   en V3-CRU-03). **Decidida por el responsable (30/12/2026): así.**
6. **Purificación con el mismo parental dos veces.** ¿`_A` y `_B` son dos
   dobles haploides distintos o uno? *Propuesta:* dos, cada uno con su flujo.
   **Decidida por el responsable (30/12/2026): así.**
7. **`parent` con parentales purificados.** El origen es «un parental del
   cruce»: ¿`<id>_A` o el individuo original? *Propuesta:* `<id>_A` y
   `<id>_B`, con las dos copias idénticas. Los descendientes tendrían entonces
   bordes entre `parent_copy` 1 y 2 sin ninguna diferencia de secuencia;
   *propuesta:* fundirlos y escribir siempre `parent_copy = 1`.
   **Decidida por el responsable (30/12/2026): así.**
8. **`coverage` del cruce sin `[reads]`**, y sus límites. *Propuesta:* error
   sin `[reads]`; los mismos límites que `[reads] coverage`.
   **Decidida por el responsable (30/12/2026): así.**
9. **Qué es la «heterocigosis» de un parental en `scenario.json`.**
   Hace falta en la entrega 26 (V3-PAR-03). *Propuesta:* número de
   registros de la verdad en que las dos copias del parental difieren,
   contados aparte para SNP e *indels*, microsatélites y estructurales (de
   estos dos avisa la guía), y su fracción sobre los registros del escenario.
   **Decidida por el responsable (30/12/2026): así.**
10. **`uso/referencia.toml`** nombra hoy todas las claves. *Propuesta:* un
    ejemplo aparte, `uso/cruces.toml`, que se ejecuta, como
    `uso/fundadores.toml` (V2-SUM-02). **Decidida por el responsable
    (30/12/2026): así, y las claves de los cruces también en
    `uso/referencia.toml`, comentadas.**
11. **Contaminación con coberturas distintas** (hallazgo de la revisión; el
    planteamiento solo decidió el caso del salto de índice). Hoy cada pareja
    del donante pasa al receptor con probabilidad igual a la fracción del
    receptor (`src/exchange.rs`, líneas 7 a 23 y 163 a 171), lo que da la
    fracción pedida solo con coberturas iguales. Con un donante parental a 30×,
    un descendiente a 1× y `fraction = 0.05`, el fichero del descendiente queda
    con un 61 % de contaminación. Lo mismo dentro de la población del cruce,
    entre los parentales purificados y los descendientes. *Opciones:* (a)
    dejarlo y publicar la cuenta (fracción efectiva c·q / (1 − c + c·q), con
    *q* el cociente de coberturas del donante y el receptor); (b) dividir la
    probabilidad de copia por *q*, para que `fraction` siga siendo la fracción
    del fichero del receptor (con *q* < 1 la probabilidad podría pasar de 1, y
    eso habría que acotarlo). *Propuesta:* (b), con su prueba sobre
    `fraction_realized` de `scenario.json`. **Decidida por el responsable
    (30/12/2026): (b), tal como recoge V3-SIC-05.** Se descartó también medir
    la contaminación desde el donante («un 5 % de cada muestra acaba en las
    demás»): es lo que ya hace el salto de índice, y no resuelve las
    coberturas distintas.

## 17. Revisión adversarial (29/12/2026)

Revisión independiente con Fable 5.2 en esfuerzo alto, sobre el borrador:
0 graves, 5 medios y 13 menores, todos aplicados. Los medios fueron:

- la contaminación con coberturas distintas (cuestión 11);
- la garantía de añadir una secuencia, que con sitios generados no se
  cumplía (V3-SEM-02);
- las pruebas que con un fixture ordinario no podían fallar (fixture
  saturado en V3-VAL-02, 04 y 13; tabla de la sección 14.5);
- dónde se cuentan los entrecruzamientos (V3-VAL-08);
- qué es «el mismo estructural» y dónde cae el origen de una dispersa
  (V3-HER-01 y 02).

La revisión comprobó, ejecutando:

- `bcftools +mendelian2` 1.24 con autofecundación;
- el modelo `fixed_pedigree` de msprime 1.4.5 y su convenio del mapa;
- las cifras de Haldane y de la RIL.

La garantía de que los parentales no cambian se sostiene por análisis, con
las dos condiciones que recogen V3-HER-01 y V3-NOM-03. No se puede ejecutar
hasta que haya cruces.

## 18. Autofecundación por tramos en los fundadores (entrega 28b)

Decidida por el responsable el 02/01/2027, a partir de una petición del
estudio de evaluación. No depende de `[[crosses]]`: cambia `[founders]` con
`selfing`, y **sustituye al retoque de V2-AUT-02** de la especificación de la
versión 2.

**El problema.** La versión 2 iguala la segunda copia a la primera en la
secuencia entera o no la toca. Ninguna planta tiene una secuencia con una
parte homocigota y otra heterocigota. En una autógama real, la fracción de
secuencias así es, como mucho, 8*s*(1 − *s*)/(2 − *s*)² por Morgan (0,77 % por
cM con *s* = 0,85; nunca más del 1 % por cM). Con secuencias de decenas de cM
es mucho: un 22 % con 50 cM y *s* = 0,85.

- **V3-AUT-01 (E28b). Meiosis reales.** Cada individuo de los fundadores
  sortea T, sus generaciones de autofecundación desde el último cruce, como en
  V2-AUT-02 (misma distribución, mismo ámbito de semilla, mismos valores). Las
  dos copias que da msprime son las de su antepasado nacido de ese cruce. Ese
  antepasado se autofecunda T veces: en cada generación, la copia 1 y la copia
  2 son dos gametos independientes de la planta anterior, con la meiosis de
  V3-MEI-01 a V3-MEI-03 y V3-MEI-05. Con T = 0, las copias son las de msprime,
  en su orden. La F esperada sigue siendo *s* / (2 − *s*).
- **V3-AUT-02 (E28b). Recombinación.** La meiosis usa la tasa o el mapa de
  `[founders]` **tal como se configuran**, sin el factor 1 − F. msprime sigue
  recibiendo la recombinación por 1 − F (V2-AUT-01), que es la de la historia
  anterior.
- **V3-AUT-09 (E28b). Una tasa propia para la autofecundación** (responsable,
  02/01/2027). `[founders] selfing_recombination_rate`, opcional: una tasa
  uniforme por base y meiosis, en [0, 10⁻⁴], que sustituye a la tasa o al mapa
  de V3-AUT-02 **solo** en las meiosis de la autofecundación. Sin la clave, lo
  de V3-AUT-02. Lo que recibe msprime no cambia: la recombinación configurada
  por 1 − F, con o sin la clave. Tampoco cambian T ni la F esperada.
  - Sin la clave `selfing` es un error; con `selfing = 0` se admite y no actúa.
    Puede ser hueco de la tabla de `gps batch`, como las demás tasas.
  - `scenario.json` anota la tasa configurada en
    `founders.selfing.recombination_rate`, y `null` si no se da.
  - **Para qué:** ver bordes de tramos homocigotos en secuencias cortas sin
    cambiar la historia. El número medio de bordes por planta y secuencia es
    8*s*(1 − *s*)/(2 − *s*)² por Morgan; con *s* = 0,85 y 100 kb, 0,0008 a 10⁻⁸
    y 0,77 a 10⁻⁵. La guía da la cuenta y dice el precio: los tramos salen más
    cortos que los naturales de la especie y baja algo el ligamiento.
- **V3-AUT-03 (E28b). Sin grupos de herencia.** Cada sitio de msprime toma el
  alelo de la copia de la que viene su base, y cada microsatélite, el de la
  copia de la que viene la primera base del tracto. Se hace antes de la
  conversión en *indels* y estructurales y antes de juntar nada con lo
  suministrado, como el retoque al que sustituye. Un corte puede caer en
  cualquier hueco: es lo que hace msprime con su propia recombinación, que
  tampoco sabe de *indels* ni de estructurales; las reglas de conversión
  resuelven después cada copia (V2-CON-06).
- **V3-AUT-04 (E28b). Los tramos en `scenario.json`.** En
  `founders.selfing.individuals[]`, `equalized_sequences` desaparece, y cada
  individuo lleva `id`, `generations`, `runs`, `bases` y `genome_fraction`, los
  tres últimos con la forma de `individuals[].roh` (F1-IND-06). `runs` son los tramos homocigotos por
  autofecundación: `{sequence, start, end}`, en coordenadas de la referencia,
  base 1 y fin **incluido**, en orden, separados por alguna base no homocigota.
  Un tramo homocigoto es aquel en que las dos copias vienen de la **misma** copia
  del antepasado; si en él cambian las dos a la vez a la otra copia, sigue
  siendo un solo tramo. `bases` son las que suman, y
  `genome_fraction`, la parte de la referencia que cubren.

  Lo que un tramo no promete, y dice la guía: dentro pueden diferir las
  variantes suministradas, las privadas y los estructurales de `[structural]`,
  que van por copia, y lo que borre una deleción de una sola copia que empieza
  antes del tramo; un microsatélite partido por el borde va entero con su
  primera base; y fuera de los tramos las dos copias también pueden ser
  iguales, por azar o por parentesco antiguo.

  `selfing_lost` sigue: los alelos y sitios que se quedan sin portadoras.
- **V3-AUT-05 (E28b). Qué cambia con la misma semilla.** Con `selfing` mayor
  que 0 cambian los genotipos de los individuos con T mayor que 0. No cambian
  las genealogías de msprime, ni T, ni los sitios y sus bases. Sin `selfing`, o
  con `selfing = 0`, los mismos genotipos que en la 2.0.2. La guía y las
  novedades lo dicen.
- **V3-AUT-06 (E28b). `.trees`.** Sigue sin recoger la autofecundación
  (V2-SAL-02): sus nodos son las dos copias del antepasado de cada individuo.
- **V3-AUT-07 (E28b). Semillas.** Un flujo por gameto y secuencia, en un ámbito
  propio, con el individuo, la generación, la posición del gameto (1 o 2) y la
  secuencia. Añadir una secuencia, un individuo o una población no cambia los
  tramos de los demás, **mientras no cambien sus nombres**: el identificador
  lleva tantas cifras como pida el tamaño de la población, así que pasar de 9 a
  10 individuos (`P_1` a `P_01`) cambia T y los tramos de todos. T ya se
  comportaba así en la versión 2, y V3-AUT-01 conserva sus valores. El ámbito del retoque de la versión 2 desaparece.
- **V3-AUT-08 (E28b). Escala.** Con `selfing` cercana a 1, T puede ser enorme: en
  una secuencia en que las dos copias ya son iguales de punta a punta no se
  sortea más, porque nada puede cambiar. El coste por sitio sigue siendo
  proporcional a las copias portadoras, no a todas las copias. La memoria y
  `scenario.json` crecen con los individuos por la longitud en Morgan; solo se
  nota en el extremo, que dice la guía (200 individuos con 10 000 Morgan: 2 GB
  y 128 MB, medido en la revisión del 02/01/2027).

**Alternativas descartadas.** Dar a msprime la genealogía de cada planta
(`fixed_pedigree`) y continuar con el coalescente: da casi lo mismo, pero no
se puede combinar con otro modelo en una llamada, y con una T distinta por
planta hay que resolver cuándo entran sus linajes y los sucesos demográficos
recientes. Sirve de juez (V3-VAL-22). Dejar el retoque y publicar solo la
cota: no permite medir dónde empieza y acaba un tramo.

**Pruebas.**

| Requisito | Prueba | Variante que debe fallar |
|---|---|---|
| **V3-VAL-20** | **Identidad con el `.trees`**, sin conversión, con sitios muy densos. Fuera de los tramos, las dos copias son, sin orden, los dos nodos del individuo; dentro, las dos son iguales y son uno de ellos; con T = 0, cada copia es su nodo. Lo compara un guion propio | Un borde desplazado una base; los tramos de un individuo en otro; copias tomadas de otro flujo que los tramos publicados |
| **V3-VAL-21** | **Dos loci a distancia *d***, contados en `runs`: la probabilidad de que ninguno sea homocigoto es (1 − *s*) / (1 − *s*(1 − 2*r* + 2*r*²)/2), con *r* = ½(1 − e^(−2*d*)). A varias distancias, desde menos de 1 cM hasta más de 50 | Secuencia entera igualada; tasa × 2; factor 1 − F en la meiosis; T ± 1 |
| **V3-VAL-22** | **Juez: msprime con `fixed_pedigree`**, con las T de `scenario.json`, tasa uniforme y mapa: distribución del número y la longitud de los tramos, de dos muestras. Entorno de Python del ayudante | El mapa ignorado o desplazado; los dos gametos del mismo flujo |
| **V3-VAL-23** | **Invariantes** de V3-AUT-05 y V3-AUT-07, y mismos bytes con distinto número de hilos | Un flujo sin el individuo o sin la secuencia |
| **V3-VAL-24** | **Puerta externa** del VCF con *indels*, estructurales y microsatélites ligados, secuencias largas en Morgan y tramos a medias (la prueba exige que los haya) | La conversión antes de la autofecundación |
| **V3-VAL-25** | **La tasa propia** (V3-AUT-09): con la clave, la petición al ayudante y las T son las mismas que sin ella; las copias de los individuos con T = 0 no cambian; con la clave igual a la tasa uniforme de `[founders]`, la salida es la de sin ella, salvo su anotación; los `runs` siguen la fórmula de V3-VAL-21 con la tasa nueva, también cuando `[founders]` lleva un mapa; errores de configuración | La clave ignorada; la clave aplicada también a msprime; multiplicada por 1 − F; ignorada si hay mapa |

Las pruebas de la versión 2 que describen el retoque por secuencias enteras
(V2-VAL-01, y las de V2-VAL-02 sobre la F, la correlación entre secuencias y
el ligamiento) se adaptan sin aflojar lo que discriminan.
