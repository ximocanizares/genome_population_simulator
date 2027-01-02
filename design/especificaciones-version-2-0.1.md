# Especificación de la versión 2: fundadores generados con msprime

- **Fecha:** 24 de diciembre de 2026 (entrega 18 del planteamiento de la
  versión 2). **Estado:** **aprobada por el responsable el 24/12/2026**.
  Sus seis decisiones abiertas, tomadas ese mismo día, en la sección 13;
  las medidas de escala, en la sección 11 y en `benchmarks/version-2/`.
- **Qué es:** lo que debe hacer gps 2 cuando la configuración lleva la
  sección nueva `[founders]`: generar los individuos con msprime a partir de
  una historia demográfica, con ligamiento, y pasarlos por el resto del
  programa como hoy pasan los genotipos suministrados.
- **Autoridad:** amplía `design/especificaciones-funcion-1-0.1.md` (la
  «especificación de la función 1»), que sigue mandando en todo lo que este
  documento no cambia. Las decisiones de fondo son las diez del
  planteamiento, `design/planteamiento-version-2-msprime-0.1.md`
  (V2-1 a V2-10, sección 5), con las correcciones de su revisión adversarial
  (sección 9); aquí se citan por su número.
- **Cómo leer un requisito:** `V2-XXX-nn (En)`: identificador y entrega del
  planteamiento que lo trae con su prueba. Las entregas son: 19, una
  población; 20, varias poblaciones, huecos en lotes y mapa de
  recombinación; 21, autofecundación (primera versión operativa); 22,
  *indels* y estructurales ligados; 23, microsatélites ligados; 24, cierre.

## 1. Objetivo y alcance

**El problema.** gps 1 sortea cada SNP por su cuenta: sus poblaciones no
tienen ligamiento, ni historia común, ni estructura. Los llamadores que usan
la población (imputación, refinado de genotipos con ligamiento) no se pueden
probar con ellas.

**Lo que hace la versión 2.** Con `[founders]`, el usuario describe la
historia de las poblaciones en un fichero demes (tamaños, divisiones,
cuellos de botella, migración) y da las tasas de mutación y recombinación y,
si quiere, la de autofecundación. gps llama a msprime, que simula la
genealogía y las mutaciones; gps pone las bases, convierte parte de los
alelos en *indels* y estructurales, escribe los microsatélites y entrega el
resultado al camino que hoy carga los genotipos suministrados (forma 2,
F1-SNV-07). La verdad, las lecturas, las variantes privadas, los
estructurales por copia y los lotes funcionan como en la versión 1.

**Incluido en la 2.0:**

- historia demográfica de una o varias poblaciones en formato demes, con
  huecos que se rellenan desde la configuración y desde la tabla de un lote;
- recombinación uniforme o con un mapa en formato HapMap;
- autofecundación con una tasa única para todo el modelo (solo diploides);
- SNP, *indels*, estructurales y microsatélites heredados, todos de la
  misma genealogía (ligados entre sí);
- la genealogía como salida opcional (fichero `.trees` de tskit).

**Fuera de la 2.0, con destino:**

| Qué | Destino |
|---|---|
| Ajustar la historia a un VCF real | El estudio de evaluación u otro programa que use gps (V2-3) |
| Ajustar a distribuciones publicadas | Descartado (V2-3) |
| Selección natural | Necesitaría SLiM; sin destino |
| Conversión génica | Sin destino |
| Una tasa de autofecundación por población | Ampliación posible, solo para el retoque (V2-4) |
| Muestras de tiempos antiguos | Sin destino |
| Duplicaciones ligadas cuyas copias divergen con su genealogía: por cada duplicación, el ayudante añadiría mutaciones al tramo duplicado solo en el subárbol de sus portadoras y solo desde que nació (msprime lo permite) | Ampliación posible, anotada por el responsable el 24/12/2026 (V2-CON-05) |
| Inversiones ligadas | Ampliación posible (V2-CON-05) |
| Duplicaciones divergentes plantadas en la referencia simulada, como hoy los microsatélites | Idea sin proponer (V2-CON-05) |
| Microsatélites con interrupciones cuyas mutaciones se reparten entre sus tiradas puras, no solo en la más larga | Ampliación posible, anotada por el responsable el 24/12/2026 (V2-SSR-02) |
| Ligamiento entre secuencias distintas | Fuera: cada secuencia es una genealogía independiente (V2-FUN-04) |

**Lo que no cambia.** Sin `[founders]`, gps 2 da los mismos bytes que gps
1.0.0, salvo donde aparece la versión (V2-LOT-01).

## 2. Vocabulario

- **Fundadores:** los individuos que genera msprime. Son la población
  inicial del escenario: lo que heredan sus copias.
- **Modelo demográfico:** la historia de las poblaciones, escrita en un
  fichero demes (YAML). **Deme:** cada población del modelo.
- **Hueco:** un `{{nombre}}` del fichero demes que gps sustituye por un
  valor antes de usarlo.
- **Ayudante:** el guion en Python que va dentro de gps, que gps ejecuta y
  que llama a msprime.
- **Sitio de msprime:** una posición con al menos una mutación. **Alelo
  derivado:** cada mutación; con el modelo de alelos infinitos, cada una es
  un alelo nuevo.
- **Conversión:** la decisión de gps de que un alelo derivado sea un SNP,
  un *indel* o un estructural.
- **Retoque de la autofecundación:** el paso que iguala la segunda copia de
  un individuo a la primera.
- Lo demás (copia, haplotipo, locus, matriz, forma 2, escenario, lote),
  como en la sección 1 de la especificación de la función 1.

## 3. La sección `[founders]` y el modelo

- **V2-FUN-01 (E19). La sección.** `[founders]` activa los fundadores.
  Claves de la 2.0:

  | Clave | Qué es | Valor | Entrega |
  |---|---|---|---|
  | `model` | Fichero demes, relativo al TOML | Obligatoria | 19 |
  | `snp_rate` | Tasa de mutación que da SNP, por base y generación | Obligatoria, en (0, 10⁻²] | 19 |
  | `recombination_rate` | Tasa de recombinación uniforme, por base y generación | En [0, 10⁻⁴] (hasta la 2.0.0, [0, 0,5]; V2-REC-01); excluye `recombination_map` | 19 |
  | `recombination_map` | Mapa HapMap, relativo al TOML | Excluye `recombination_rate` | 20 |
  | `selfing` | Tasa de autofecundación *s* | En [0, 1); por omisión, sin autofecundación; solo con ploidía 2 | 21 |
  | `python` | Intérprete de Python que se usa en vez de uv | Opcional (V2-AYU-02) | 19 |
  | `indel_rate`, `structural_rate` | Ver V2-CON-01 | Opcionales | 22 |
  | `microsatellite_rate` | Tasa de mutación de los microsatélites, por repetición y generación (V2-SSR-02) | En (0, 10⁻²]; obligatoria con `[microsatellites]` y error sin esa sección | 23 |
  | `[founders.parameters]` | Valores de los huecos del fichero demes | Opcional | 19 (huecos en lotes, 20) |

  Hace falta una de `recombination_rate` o `recombination_map`: no hay una
  recombinación por omisión que sirva a todos los organismos. Una clave
  desconocida es un error, como en todo el programa. Los nombres de las
  claves, **decididos por el responsable el 24/12/2026** (sección 13,
  DV2-1).

- **V2-FUN-02 (E19). El modelo demes.** El fichero sigue la especificación
  de demes y lo lee msprime (`Demography.from_demes`). gps no lee YAML: lo
  trata como texto, rellena los huecos y se lo pasa al ayudante, que lo
  valida. Un modelo inválido es un error que repite el mensaje de demes o
  msprime, sin salida. **Los tamaños son efectivos** (V2-4): gps no los
  cambia, tampoco con autofecundación. Si el fichero trae un `selfing_rate`
  distinto de cero, es un error que remite a `[founders] selfing` (msprime
  tampoco lo admite); un `selfing_rate: 0` explícito se admite, porque no
  cambia nada (aclarado en la revisión de la entrega 19).
  El tiempo se mide en generaciones; si el fichero usa otras unidades, las
  convierte demes con el tiempo de generación que trae el propio fichero.

- **V2-FUN-03 (E19, E20). Poblaciones muestreadas.** Cada `[[populations]]`
  del escenario nombra, con su `id`, un deme del modelo que exista en el
  presente (tiempo 0), y su `size` (o `individual_ids`) es el número de
  individuos que se muestrean de él en ese momento. Los demes que ninguna
  `[[populations]]` nombra no se muestrean. Es un error, sin salida, un `id`
  que no sea un deme del modelo o cuyo deme no exista en el presente. El
  `id` debe cumplir las reglas de los identificadores de gps y las de demes
  a la vez. En la entrega 19, el modelo puede tener varios demes, pero el
  escenario muestrea uno solo; la 20 levanta ese límite.
  **Los linajes muestreados deben poder coalescer** (versión 2.0.2,
  decidido por el responsable el 29/12/2026). Antes de simular, el
  ayudante sigue con el depurador de demografías de msprime
  (`Demography.debug()`, sus épocas) dónde pueden estar los linajes de las
  muestras: una separación o una mezcla los lleva a sus ancestros y vacía
  el deme; un pulso los lleva a su fuente y, si su proporción no es 1
  (con un margen de 10⁻⁹ por el redondeo de msprime), también los deja
  donde estaban; dentro de una época, una tasa de migración positiva los
  lleva de un deme a otro. En la última época, la que dura hasta el
  infinito, cada linaje acaba en un grupo de demes del que la migración ya
  no deja salir; si hay más de uno, es un error, sin salida, que nombra
  los grupos y pide un ancestro común o una migración que dure hasta el
  infinito. Cubre los demes sin ningún vínculo (lo único que detectaba la
  2.0.0) y los vínculos parciales, con los que msprime podía no acabar: un
  pulso de proporción menor que 1 entre dos demes sin ancestro, o una
  migración solo en una ventana cerrada. Con un solo linaje en total (un
  individuo haploide) no hay nada que coalescer y no se comprueba. Lo que
  msprime no admite al construir el depurador (por ejemplo, más de 100
  demes en un suceso) es un error que repite su mensaje. No se usa
  `possible_lineage_locations` del depurador, que decide con
  probabilidades en coma flotante: una mezcla de tres ancestros con
  proporciones 0,01, 0,41 y 0,58 deja en el deme mezclado un resto de
  10⁻¹⁶ y lo daría por posible para siempre.

- **V2-FUN-04 (E19). Una genealogía por secuencia.** Cada secuencia de la
  referencia se simula por separado: dentro de una secuencia hay
  ligamiento; entre secuencias, ninguno. La coordenada `p` de msprime
  (genoma discreto, base 0) es la base `p + 1` de gps.

- **V2-FUN-05 (E19). Ploidía.** El ayudante simula con la ploidía del
  escenario (de 1 a 10). Los tamaños del modelo son de individuos, y cada
  individuo tiene tantas copias como la ploidía, así que la diversidad
  esperada por base es θ = 2 · ploidía · N · μ (con N el tamaño efectivo y μ
  la tasa de mutación): un diploide, 4Nμ; un haploide, 2Nμ. La copia `k` de
  un individuo en gps es su copia `k` en msprime.

- **V2-FUN-06 (E19). Los huecos.** `{{nombre}}` en el fichero demes, con las
  reglas de los huecos de la plantilla de `gps batch` (F1-LOT-03: toda `{{`
  abre un hueco, se admiten espacios dentro, no hay escape). Cada hueco
  necesita un valor en `[founders.parameters]` y cada valor, un hueco; si
  no, es un error que nombra el hueco o el valor. Los valores son números o
  cadenas de TOML y se insertan como texto: un número, con su forma decimal
  más corta que se relee igual; una cadena, tal cual. **En un lote**
  (E20), los valores de `[founders.parameters]` de la plantilla pueden ser a
  su vez huecos de la tabla, de modo que cada fila da otra historia. El
  fichero demes con huecos no es YAML válido hasta rellenarlo: la guía lo
  dice, y las herramientas de dibujo de demes solo sirven con el modelo ya
  rellenado.

## 4. El ayudante y Python

- **V2-AYU-01 (E19). uv por omisión.** Sin la clave `python`, gps ejecuta
  el ayudante con uv (V2-8). El ayudante y la lista completa de sus
  dependencias, con versión y huella de cada paquete, van dentro del
  binario de gps; la versión de Python también queda fijada. La primera vez,
  uv descarga ese entorno y lo guarda en su caché, y para eso necesita red;
  las siguientes, gps lo usa sin red. Si falta uv, o su versión es menor
  que la mínima que fije la entrega 19, es un error que dice cómo
  instalarlo o que dé la clave `python`. Versiones de partida: las del
  estudio (Python 3.13, msprime 1.4.5, tskit 1.0.4, demes 0.2.3), con
  numpy y las demás dependencias fijadas en el bloqueo.
- **V2-AYU-02 (E19). La clave `python`.** Con ella, gps ejecuta el ayudante
  con ese intérprete y no usa uv. Comprueba las versiones de msprime, tskit,
  demes y numpy: si falta alguno, es un error; si alguno no es el fijado,
  avisa en `stderr` y sigue.
- **V2-AYU-03 (E19). Aislamiento.** El ayudante se ejecuta siempre con
  `python -I` (sin el directorio actual ni variables de entorno de Python
  en la búsqueda de módulos), desde un directorio temporal propio del
  escenario.
- **V2-AYU-04 (E19). Lo que recibe y lo que devuelve.** gps le pasa el
  modelo rellenado, la ploidía, los individuos de cada deme muestreado, las
  tasas, los tramos ya convertidos del mapa (si lo hay), y por cada
  secuencia su longitud y sus semillas (V2-LOT-02). El ayudante devuelve, por secuencia, los sitios
  (posición y número de alelos derivados) y qué alelo lleva cada copia en
  cada sitio, en un formato binario propio, sin VCF intermedio. Desde la
  entrega 23, también el número de repeticiones de cada copia en cada
  microsatélite. El formato es interno: no es una salida del programa.
- **V2-AYU-05 (E19). Fallos.** Si el ayudante sale con error, `gps run`
  falla sin dejar salida (F1-LOT-01) y su mensaje incluye lo que el
  ayudante escribió en `stderr`. Si muere sin mensaje (por ejemplo, por
  falta de memoria), el error lo dice.

## 5. Mutaciones, bases y lo suministrado

- **V2-MUT-01 (E19). Modelo de mutación.** msprime pone las mutaciones con
  genoma discreto y el **modelo de alelos infinitos**: cada mutación es un
  alelo nuevo, sin retromutaciones ni mutaciones repetidas (V2-5). La tasa
  que recibe es la suma de las tasas de SNP, *indels* y estructurales
  (V2-CON-01).
- **V2-MUT-02 (E19). Bases.** La base de la referencia es siempre la
  ancestral (V2-7): la referencia no se toca. Cada alelo derivado de tipo
  SNP recibe una base distinta de la de referencia y de la de los demás SNP
  del sitio, sorteada con el perfil de sustituciones de `[snvs]`
  (`substitution_profile`, F1-SNV-01: uniforme o la aproximación humana),
  condicionado a esas exclusiones.
- **V2-MUT-03 (E19). Sitios que se descartan.** Se descarta entero, y se
  cuenta por motivo en `scenario.json`, un sitio de msprime:
  - con más alelos de tipo SNP que bases disponibles (tres);
  - sobre una base que no sea A, C, G o T de la referencia;
  - que comparta al menos una base con algo suministrado (V2-MUT-05).
- **V2-MUT-04 (E19). Alelos que no lleva nadie.** Si una mutación más abajo
  en el árbol, en el mismo sitio, sustituye en todas sus copias al alelo de
  encima, ese alelo no lo lleva ninguna copia y no se escribe. Límite que
  se publica: el alelo de abajo sustituye al de arriba en sus copias, y si
  el de arriba era una deleción, esas copias la pierden (V2-5). Es raro.
- **V2-MUT-05 (E19). Lo suministrado manda.** Las formas 1, 1 bis, 2 y 3
  de `[snvs]` (F1-SNV-05 a F1-SNV-08) se admiten junto a `[founders]` y se
  quedan tal cual. Cada sitio de los fundadores que comparte al menos una
  base con un sitio suministrado (contando el ancla de un *indel*, y la
  extensión completa de un estructural de los fundadores) se elimina
  **entero, en todas las copias**, y se cuenta (V2-5). Un microsatélite que
  toca lo suministrado sigue las reglas de la versión 1 (F1-SSR-05) y no
  recibe mutaciones de msprime (V2-SSR-04).
- **V2-MUT-06 (E19). Por el camino de la forma 2.** Los fundadores entran
  en el programa como si fueran genotipos faseados suministrados: la
  verdad, el VCF y los haplotipos se escriben con las reglas de la versión
  1. Los mensajes de error de ese camino, que hoy nombran fichero y línea,
  nombran con fundadores la secuencia y la posición. **Nunca se aborta por
  lo generado** (V2-5): lo que no cabe se queda como SNP, o se descarta, y
  se cuenta.

## 6. Recombinación

- **V2-REC-01 (E19). Tasa uniforme.** `recombination_rate`, por base y
  generación, la misma en todas las secuencias, en [0, 10⁻⁴]; fuera de ese
  intervalo, error de configuración que dice por qué hay techo. **Techo
  bajado de 0,5 a 10⁻⁴ por el responsable el 29/12/2026** (versión 2.0.1):
  con tasas mayores msprime no acaba en un tiempo razonable (la revisión de
  la entrega 20 cortó a los 120 s una fila de 0,5 por base; con el ejemplo
  `uso/fundadores.toml`, de dos secuencias de 20 kb y tamaño 2000, 10⁻⁵
  tarda 0,5 s, 10⁻⁴ unos 7 s y 10⁻³ no acaba en 2 minutos), y las tasas
  reales más altas rondan 10⁻⁵ por base. El tiempo de msprime crece con el
  tamaño efectivo × la tasa × la longitud de cada secuencia.
- **V2-REC-02 (E20). Mapa HapMap.** `recombination_map` nombra un fichero de
  texto con columnas separadas por espacios o tabuladores y una cabecera
  obligatoria en la primera línea: `Chromosome`, `Position(bp)`,
  `Rate(cM/Mb)` y, opcional, `Map(cM)`, que no se usa. **gps lee el mapa;
  el lector de mapas de msprime no se usa** (**decidido por el responsable
  el 27/12/2026**, ver más abajo): gps comprueba el fichero, convierte las
  tasas y le pasa al ayudante los tramos de cada secuencia ya hechos.
  - **Qué significa cada fila.** La columna `Chromosome` es el
    identificador de una secuencia de la referencia. La posición `p` es la
    coordenada `p` de msprime (base 0), es decir, la base `p + 1` de gps,
    como en V2-FUN-04. La tasa de una fila vale desde su posición hasta la
    de la fila siguiente de la misma secuencia; **la de la última fila
    vale hasta el final de la secuencia**. Por eso, para dar una tasa
    uniforme a una secuencia basta una fila en la posición 0, y el mapa de
    una ventana recortada no necesita una fila final artificial.
  - **Conversión.** Una tasa de *x* cM/Mb es *x* · 10⁻⁸ por base y
    generación. Convertida, debe estar en [0, 10⁻⁴] (hasta 10 000 cM/Mb),
    como `recombination_rate` (V2-REC-01; hasta la 2.0.0, [0, 0,5]).
  - **Errores**, con el fichero y la línea, sin salida: la cabecera falta o
    trae otras columnas; una fila con otro número de columnas que la
    cabecera; una secuencia que no está en la referencia; posiciones que no
    crecen estrictamente dentro de una secuencia; una posición o una tasa
    que no es un número, una tasa negativa o fuera de límites; y **una
    posición igual o mayor que la longitud de su secuencia** (el mapa de un
    cromosoma real hay que recortarlo a la ventana simulada). Una secuencia
    de la referencia sin filas en el mapa es un error que la nombra
    (**decidido por el responsable el 24/12/2026**; sección 13, DV2-2).
  - *Por qué gps y no msprime* (comprobado el 27/12/2026 con msprime
    1.4.5): el lector de msprime (`RateMap.read_hapmap`) falla con un error
    interno si el mapa tiene una sola fila, exige que la tasa de la última
    fila sea 0 y la ignora (esa fila solo marca el final), y deja sin tasa
    lo que queda después. Seguir sus reglas obligaría a dos filas por
    secuencia y rechazaría un mapa recortado cuya última tasa no sea 0.
- **V2-REC-03 (E20). Tramo sin información.** msprime no simula nada en un
  tramo de tasa desconocida (hallazgo grave de la revisión del
  planteamiento). Con la regla de V2-REC-02 solo puede quedar sin
  información el tramo anterior a la primera fila de una secuencia, cuando
  esa fila no está en la posición 0, que es lo habitual en los mapas
  HapMap. gps lo rellena con la tasa de esa primera fila, avisa en `stderr`
  de cuántas bases rellenó en cada secuencia y lo anota en `scenario.json`
  (V2-6; **decidido por el responsable el 24/12/2026**, y reducido a este
  tramo el 27/12/2026 al decidir que la última fila vale hasta el final).
- **V2-REC-04 (E21). Con autofecundación** se multiplica la tasa, uniforme o
  la del mapa entero, por 1 − F (V2-AUT-01).

## 7. Autofecundación

- **V2-AUT-01 (E21). Reescalado.** Con `selfing = s`, F = s / (2 − s), y
  msprime recibe la recombinación multiplicada por 1 − F (Nordborg). Los
  tamaños no se tocan (V2-FUN-02). Solo con ploidía 2: con otra, es un error
  de configuración, también con `selfing = 0`. `selfing = 0` con ploidía 2
  equivale a no poner la clave: los mismos genotipos con la misma semilla;
  solo cambia `scenario.json`.
- **V2-AUT-02 (E21). Retoque.** **Sustituido en la versión 3.0** por la
  autofecundación por tramos (`design/especificaciones-version-3-0.1.md`,
  sección 18, V3-AUT-01 a V3-AUT-09; responsable, 02/01/2027), que conserva T
  y cambia lo que sigue y su anotación en `scenario.json` (V2-SAL-01). Cada
  individuo sortea una vez T, las
  generaciones de autofecundación desde su último cruce: geométrica con
  P(T = t) = (1 − s) · sᵗ, t ≥ 0. En cada secuencia, con probabilidad
  1 − (½)ᵀ, su segunda copia pasa a ser igual a la primera en **la
  secuencia entera**. La F esperada de un individuo es entonces s / (2 − s),
  la misma del reescalado. Límite que se publica: el retoque iguala la
  secuencia entera, no tramos; es razonable con secuencias cortas y tosco
  con secuencias largas (V2-4).
  Precisado al implementarlo y **ratificado por el responsable el
  27/12/2026**:
  - el retoque iguala **solo los alelos de msprime**, antes de juntarlos con
    lo suministrado: los genotipos suministrados (V2-MUT-05), las variantes
    privadas y los estructurales de cada copia de la versión 1 no se tocan;
  - un alelo que solo llevaban segundas copias igualadas se queda sin
    portadoras y no se escribe, como los de V2-MUT-04; un sitio que se
    queda sin ningún alelo tampoco. Se cuentan en `scenario.json`
    (`selfing_lost`: alelos y sitios, por secuencia y en total);
  - T y el retoque usan sus propios ámbitos de semilla, con el
    identificador del individuo (T) y el de la secuencia (retoque) como
    componentes: añadir una secuencia no cambia ni T ni el retoque de las
    demás.
- **V2-AUT-03 (E21). Qué no actúa.** Con `[founders]` se rechazan
  `inbreeding` e `individual_inbreeding` de cada población y la sección
  `[roh]` (V2-SUM-01): toda la endogamia sale de la autofecundación. La
  guía dice que variar `selfing` en un lote cambia la homocigosis y el
  ligamiento, no la diversidad, porque los tamaños son efectivos.

## 8. *Indels*, estructurales y microsatélites ligados

### 8.1. Conversión de alelos (entrega 22)

- **V2-CON-01 (E22). Tasas.** `indel_rate` y `structural_rate`, por base y
  generación, opcionales y 0 por omisión. msprime simula con la tasa total
  (SNP + *indels* + estructurales), y cada alelo derivado es un *indel* con
  probabilidad `indel_rate / total`, un estructural con `structural_rate /
  total` y un SNP en el resto. La forma de los *indels* (fracción de
  inserciones, longitud geométrica y longitud máxima) es la de `[snvs]`; la
  de los estructurales, en `[founders.structural]` (V2-CON-05).
- **V2-CON-02 (E22). Por mutación.** Cada alelo se convierte por su cuenta;
  los demás alelos del sitio siguen siendo SNP. Si dos alelos de un sitio
  salen convertidos en el mismo *indel*, gps vuelve a sortear la longitud o
  la secuencia del segundo hasta que sean distintos.
- **V2-CON-03 (E22). *Indels* (menos de 50 pb).** Entran por la forma 2. Se
  generan ya normalizados, con las reglas de la versión 1 para los
  generados (F1-SNV-03): ni en la última base de una secuencia, ni en un
  tracto ni en la base anterior, y la deleción se corta antes de un tracto
  o de su ancla.
- **V2-CON-04 (E22). Estructurales (50 pb o más).** gps construye por
  dentro la lista de portadores de cada uno (lo que hoy es una fila de la
  lista de `[structural]` por copia) y la entrega al camino de
  estructurales, que escribe un registro por estructural compartido, con
  `SVTYPE`, `SVLEN` y el `*` en lo pequeño que anula (decisión DA-2 de la
  versión 1).
- **V2-CON-05 (E22). Clases y longitudes de los estructurales ligados.**
  *Decidido por el responsable el 24/12/2026* (sección 13, DV2-3).
  Solo **deleciones e inserciones**. `[founders.structural]` da
  `insertion_fraction`, la fracción de inserciones, en [0, 1] (0,5 por
  omisión; el resto son deleciones), y la longitud, uniforme entre
  `min_length` (50 por omisión, nunca menos) y `max_length` (2000 por
  omisión), como las clases sorteadas de la versión 1 (F1-EST-05). El
  contenido de una inserción, como en la versión 1. **No nacen
  inversiones** en la historia simulada (decisión del responsable). **Ni
  duplicaciones**, en tándem ni dispersas: una duplicación que aún
  varía en la población es joven, y sus copias apenas difieren (2 · μ · t
  por base, con t las generaciones desde que nació: como mucho del orden
  de 1 diferencia por kb con Ne = 10⁴ y μ = 1,25e-8, y de 8 por kb con el
  modelo del tomate); las duplicaciones divergentes que confunden el
  mapeo son viejas y están ya en el genoma de referencia, si es real. Las
  duplicaciones y las inversiones por copia de `[structural]`, sin
  ligamiento (las duplicaciones, con su divergencia), siguen disponibles
  con fundadores.
- **V2-CON-06 (E22). La deleción manda.** Si una deleción de los fundadores
  borra bases donde hay otro sitio de los fundadores, las copias que la
  llevan pierden ese otro alelo y las demás lo conservan. Dos deleciones de
  una copia que se solapan borran la unión de las dos.
  *Precisado al implementarlo y ratificado por el responsable el
  27/12/2026:*
  - la unión se hace solo entre deleciones pequeñas; si una de las dos es
    un estructural, manda la que borra el sitio de la otra, sin unirlas;
  - un *indel* o un SNP de los fundadores que cae dentro de un estructural
    de los fundadores de la misma copia se anula en esa copia, como lo
    pequeño en la versión 1 (DA-2), y se cuenta (lo que cae dentro de una
    deleción estructural lo quita antes «la deleción manda» y no se cuenta
    por alelo: solo su sitio, si se queda sin portadoras, en
    `deletion_lost`; aclarado en la revisión de cierre, 28/12/2026);
  - un sitio de msprime que, tras las deleciones, se queda sin portadoras
    no se escribe y se cuenta en `deletion_lost` (V2-SAL-01).
- **V2-CON-07 (E22). Nunca abortar.** Si una conversión no cabe (un
  estructural que no cumple las reglas de la versión 1, como tocar a otro
  de su copia o no dejar base al final; un *indel* sin ancla posible; o un
  registro que pasaría de 255 alternativos, en cuyo caso se deshacen las
  conversiones a *indel* de ese tramo), el alelo se queda como SNP y se
  cuenta por motivo.

### 8.2. Microsatélites (entrega 23)

- **V2-SSR-01 (E23). Dónde.** Como en la versión 1: se detectan en la
  referencia final, con lo plantado si se pide (F1-SSR-01, F1-REF-04).
  Hasta la entrega 23, `[microsatellites]` junto a `[founders]` es un error
  de configuración.
- **V2-SSR-02 (E23). Mutación.** msprime pone en cada tracto mutaciones de
  su modelo de microsatélites, con el número de repeticiones del antepasado
  igual al de la referencia, en una llamada por grupo de tractos que
  comparten repeticiones del antepasado y límites (una llamada por tracto
  sería demasiado lenta, V2-ESC-05). gps escribe el tracto de
  cada copia con sus repeticiones, ganando o perdiendo unidades en su
  tirada pura más larga, como el deslizamiento de la versión 1 (F1-SSR-03):
  en un tracto con interrupciones, el alelo de msprime es el número de
  repeticiones de esa tirada, y el resto del tracto no cambia.
  **Modelo de un paso:** cada mutación suma o resta una repetición; suma
  con probabilidad `expansion_bias` (0,5 por omisión), la misma clave y el
  mismo significado que en la versión 1. msprime lo hace con su modelo
  general de microsatélites (`MicrosatMutationModel` con `s = 0`, `p = 1`,
  `m = 1` y `u = expansion_bias`; comprobado sobre su matriz de
  transiciones). Sin saltos de varias repeticiones ni sesgo que dependa de
  la longitud, que tampoco existen en la versión 1. **Límites:** la tirada
  pura conserva al menos 1 repetición y el tracto entero, interrupciones
  incluidas, no pasa de `max_units` (200 por omisión), como en la versión
  1; una mutación que cruzaría un límite no ocurre (el alelo se queda) y
  las siguientes de ese linaje sí pueden ocurrir. Consecuencia que se
  publica: con diversidad alta, la longitud media de un tracto corto sube
  algo, porque se pierden contracciones y no expansiones. **Tasa:** la de
  cada tracto es `microsatellite_rate` (de `[founders]`) por las
  repeticiones del tracto entero en la referencia, interrupciones
  incluidas; con 5·10⁻⁵, un tracto de 10 repeticiones
  muta a 5·10⁻⁴ por generación y uno de 3, a 1,5·10⁻⁴. No tiene valor por
  omisión: depende de la especie. La tasa no cambia a lo largo de la
  historia: un alelo que ha crecido no muta más deprisa (limitación que se
  publica). `mean_steps` no se usa con fundadores: el número de pasos sale
  de la genealogía y la tasa.
- **V2-SSR-03 (E23). Tractos limpios de SNP.** En cada tracto y su base de
  anclaje la tasa de SNP, *indels* y estructurales es cero, de modo que
  ningún sitio de msprime los toca. Consecuencia que se publica: añadir un
  tracto cambia todas las mutaciones de su secuencia, porque cambia la
  máscara de tasas.
- **V2-SSR-04 (E23). Alelos fijados.** Cada microsatélite se construye
  directamente con el alelo de cada copia, sin pasar por registros de la
  forma 2: dos tractos pegados con alelos en los dos harían abortar ese
  camino. Ningún tracto desliza además con el modelo de la versión 1. Los
  que toca lo suministrado siguen las reglas de la versión 1 y no reciben
  mutaciones de msprime.
- **V2-SSR-05 (E23).** El tartamudeo de PCR de las lecturas sigue como hoy:
  es un error de laboratorio, no una mutación heredada.

## 9. Compatibilidad con el resto de la configuración

- **V2-SUM-01 (E19). Clave por clave.** Con `[founders]`:

  | Clave o sección | Con `[founders]` |
  |---|---|
  | `[snvs]` `snps`, `snp_mean`, `snp_density`, `indels`, `indel_mean`, `indel_density`, `outside_weight`, `[[snvs.regions]]` | **Error**: duplicarían, sin ligamiento, lo que da la genealogía |
  | `[snvs]` `tsv`, `vcf`, `genotypes`, `changes` | Se admiten; lo suministrado manda (V2-MUT-05) |
  | `[snvs]` `substitution_profile` | Se usa para las bases derivadas (V2-MUT-02) y para las privadas |
  | `[snvs]` `insertion_fraction`, `length_geometric_p`, `max_indel_length` | Se usan para los *indels* convertidos (E22) y, como hoy, para las privadas |
  | `[[populations]]` `id`, `size`, `individual_ids` | Nombran el deme y los individuos muestreados (V2-FUN-03) |
  | `[[populations]]` `inbreeding`, `individual_inbreeding` | **Error**, que remite a `[founders] selfing` |
  | `[[populations]]` `frequencies` | **Error**, como hoy sin matriz generada |
  | `[roh]` | **Error**: publicaría tramos de homocigosis que no existen |
  | `[microsatellites]` | **Error** hasta la entrega 23; después, la detección y el plantado como hoy; `expansion_bias` y `max_units` se usan en el modelo de un paso (V2-SSR-02); `mean_steps` es **error**, que remite a `[founders] microsatellite_rate` |
  | `[structural]` (lista y clases sorteadas) | Como hoy: estructurales nuevos de cada copia, sin ligamiento; se suman a los de los fundadores |
  | `[private]`, `[reads]`, `[output]` | Como hoy |
  | `ploidy` | La de msprime (V2-FUN-05); `selfing` exige 2 |
  | `[reference]` | Como hoy, simulada o suministrada |

- **V2-SUM-02 (E19). Ejemplos.** `uso/referencia.toml`, que nombra todas
  las claves y se ejecuta, no puede llevar `[founders]` junto a claves que
  esta excluye. Se añade `uso/fundadores.toml`, con las claves de
  `[founders]` y las compatibles, que también se ejecuta, y su fichero
  demes.

## 10. Salidas, reproducibilidad y lotes

- **V2-SAL-01 (E19). `scenario.json`.** Con `[founders]`, un bloque
  `founders` anota:
  - el nombre y la huella BLAKE3 del fichero demes, el modelo ya rellenado
    y los valores de los huecos;
  - el convenio de tamaños («efectivos») y la F de la autofecundación;
  - cómo se ejecutó el ayudante (uv o la clave `python`) y las versiones de
    Python, msprime, tskit, demes y numpy;
  - la recombinación: la tasa uniforme o, con mapa (E20), `null` en su
    lugar y el nombre y la huella BLAKE3 del fichero del mapa;
  - las semillas de msprime de cada secuencia;
  - los recuentos: sitios de msprime, sitios descartados por motivo
    (V2-MUT-03), alelos convertidos y los que se quedaron como SNP por
    motivo (V2-CON-07), bases rellenadas del mapa por secuencia (V2-REC-03);
  - con autofecundación (E21), en la clave `selfing` (`null` sin ella): la
    tasa, F, el factor 1 − F de la recombinación, la T de cada individuo y
    las secuencias en las que su segunda copia se igualó a la primera. Las
    tasas de recombinación anotadas son las configuradas, sin multiplicar.
    Los alelos y sitios que el retoque dejó sin portadoras (V2-AUT-02) van
    con los recuentos, en `selfing_lost`, por secuencia y en total.
  - los sitios que una deleción de los fundadores dejó sin portadoras
    (V2-CON-06), en `deletion_lost`, por secuencia y en total (E22).
  - con `[microsatellites]` (E23): `microsatellite_rate` y, por secuencia
    y en total, los tractos, las llamadas a msprime (una por grupo, con sus
    repeticiones del antepasado, su máximo y su semilla), las mutaciones y
    los tractos retirados por pasar de 256 alelos. Solo cuentan las
    mutaciones que cambian el número de repeticiones, no las que se quedan
    en un límite (decidido por el responsable el 28/12/2026).

  Sin `[founders]`, `scenario.json` no cambia.
- **V2-SAL-02 (E19). La genealogía.** `[output] trees = true` escribe
  `trees/<secuencia>.trees`, el fichero de tskit de cada secuencia, con las
  mutaciones de msprime. La guía dice lo que no recoge: las bases (las
  sortea gps), la conversión en *indels* y estructurales y el retoque de la
  autofecundación. Sí recoge las repeticiones de los microsatélites.
- **V2-LOT-01 (E19). Reproducibilidad.** Misma configuración, semilla,
  versión de gps y **mismas versiones del entorno de Python, en la misma
  plataforma**, dan los mismos bytes en todas las salidas, con cualquier
  número de hilos (F1-LOT-05). **Excepción:** un `.trees` nunca es idéntico
  byte a byte (tskit anota la fecha y un identificador único); dos
  ejecuciones se comparan por sus tablas, y los `.trees` quedan fuera de la
  huella de `batch.tsv` y de la prueba de bytes.
- **V2-LOT-02 (E19). Semillas.** gps deriva en Rust, de la semilla raíz,
  todas las semillas que recibe msprime, una por secuencia y etapa
  (genealogía, mutaciones y, desde la 23, cada llamada de microsatélites),
  con la identidad de la secuencia como componente: añadir una secuencia no
  cambia las demás. msprime solo admite semillas de 32 bits, distintas de
  cero. Los sorteos que hace gps (bases, conversión, T, retoque) usan sus
  propios ámbitos.
- **V2-LOT-03 (E20). Lotes.** `gps batch` no valida el modelo demes antes de
  lanzar: lo valida el ayudante, escenario a escenario, y un modelo inválido
  deja el escenario como `failed`. La huella de reanudación (F1-LOT-03, D1)
  incluye además el fichero demes y el mapa y, con la clave `python`, las
  versiones del entorno.

## 11. Escala y avisos

- **V2-ESC-01 (E18, medida). msprime.** Medido el 24/12/2026 con el
  prototipo (`benchmarks/version-2/resultados-msprime.tsv`), msprime solo,
  un núcleo, tiempos con el reloj crudo (el normal de esta máquina va un
  7 % adelantado). Tiempo de genealogía más mutaciones:

  | Modelo | Genoma | 100 individuos | 1000 | 5000 | Memoria con 5000 |
  |---|---|---:|---:|---:|---:|
  | humano (Ne 10⁴, μ 1,25e-8, r 1e-8) | 10 Mb, una secuencia | 0,6 s | 0,7 s | 0,8 s | 102 MB |
  | humano | 50 Mb, una secuencia | 10 s | 11 s | 13 s | 285 MB |
  | humano | 10 Mb en 100 de 100 kb | 0,6 s | 1,0 s | 2,9 s | 81 MB |
  | tomate (modelo del estudio, s 0,85) | 1 Mb, una secuencia | 5 s | 5 s | 6 s | 144 MB |
  | tomate | 2 Mb | 18 s | 21 s | 22 s | 236 MB |
  | tomate | 5 Mb | 2,1 min | 2,3 min | 2,4 min | 505 MB |
  | tomate | 10 Mb | 13 a 17 min | 15 min | 16 min | 957 MB |
  | tomate | 10 Mb en 100 de 100 kb | 8 a 10 s | 11 s | 15 s | 92 MB |
  | tomate | 50 Mb | parada tras más de hora y media (unas 10 h, extrapolado) | — | — | — |

  **Lo que dicen:** el coste de msprime lo marca la recombinación efectiva
  de cada secuencia (4 · Ne · r · longitud): al doblar la longitud, el
  tiempo se multiplica por 4 a 6; el número de individuos pesa poco. El
  modelo del tomate recombina unas 40 veces más por base que el humano
  (Ne de 150 000 en la especie silvestre) y no se puede simular un
  cromosoma entero de una pieza; partido en secuencias cortas es rápido,
  sin ligamiento entre ellas. Dos medidas del mismo caso (tomate, 10 Mb,
  100 individuos) dieron 17 y 13 minutos.
- **V2-ESC-02 (E18, medida). gps con los fundadores como genotipos
  suministrados.** El mismo prototipo escribe los fundadores como VCF de la
  forma 2 y se los da a gps 1.0.0 sin lecturas
  (`benchmarks/version-2/resultados-gps.tsv`; tiempo de gps y su memoria
  máxima):

  | Caso | Sitios | Copias | gps | Memoria de gps |
  |---|---:|---:|---:|---:|
  | humano, 10 Mb, 1000 individuos | 41 187 | 2000 | 6,7 s | 355 MB |
  | humano, 50 Mb, 1000 | 203 659 | 2000 | 34 s | 1,7 GB |
  | humano, 10 Mb, 5000 | 49 151 | 10 000 | 37 s | 1,7 GB |
  | humano, 50 Mb, 5000 | 244 378 | 10 000 | 3,7 min | 8,5 GB |
  | tomate, 5 Mb, 5000 | 160 371 | 10 000 | 2,1 min | 7,7 GB |
  | tomate, 10 Mb, 5000 (una secuencia o 100) | ~320 000 | 10 000 | **falla**: pide 6 GB de golpe y pasa del límite de 12 GB | — |

  **Lo que dicen:** el tiempo de gps es aceptable, pero **su memoria crece
  con sitios × copias de todo el genoma** (de 3,5 a 5 bytes por sitio y
  copia), también partido en secuencias cortas. Por lo que se ve (falla
  igual partido en 100 secuencias), el camino de la forma 2
  carga en memoria todos los alelos suministrados de todas las secuencias
  antes de empezar, y para cada locus guarda un byte por copia. Es lo que
  F1-SNV-07 ya decía («un byte por copia y locus fijado»), pero con
  genotipos suministrados de un VCF pequeño no importaba; con fundadores,
  sí. Ese byte explica solo una parte de los 3,5 a 5 bytes medidos; el
  resto lo localiza la entrega 19 con un perfil de memoria. Ver V2-ESC-04.
- **V2-ESC-05 (E18, medida). Arranque y microsatélites.** Medido el 24/12/2026
  (`benchmarks/version-2/resultados-arranque-microsatelites.tsv`):
  - **Arranque.** Arrancar Python, importar msprime, demes y numpy y hacer
    una simulación diminuta cuesta unos **0,3 s por escenario**, igual con
    uv (caché llena) que con un Python propio. La primera vez, uv tarda
    unos 4 s y guarda 88 MB en su caché (con Python 3.13 ya instalado en
    el sistema; si no, también lo descarga). En un lote de 1000 escenarios
    son unos 5 minutos de arranque en total.
  - **Microsatélites.** Cada llamada de mutaciones de msprime recorre la
    genealogía entera de la secuencia, aunque solo mute un tracto: unos
    40 ms en el humano de 10 Mb con 1000 individuos (118 000 aristas) y
    140 ms en el tomate de 2 Mb con 5000 (833 000 aristas). Con una llamada
    por tracto, 500 tractos cuestan 20 s y 71 s; con la densidad del
    ejemplo de la guía (500 tractos plantados por Mb), una secuencia de
    10 Mb tendría unos 5000 tractos y minutos de coste. Agrupando los
    tractos que comparten repeticiones del antepasado, una llamada por
    grupo, los mismos 500 tractos cuestan 1,1 s y 8,5 s (18 grupos). Por
    eso V2-SSR-02 agrupa.
- **V2-ESC-03 (E19).** Los avisos de la versión 1 (más de 10 Mb de
  referencia, más de 1000 individuos) se mantienen. **No hay aviso propio
  de los fundadores** (decidido por el responsable el 24/12/2026, sección
  13, DV2-5): gps no lee el modelo demes y no puede saber antes de lanzar
  msprime si la historia es barata o cara. La guía explica, con las cifras
  de V2-ESC-01, que el tiempo de msprime crece con la longitud de cada
  secuencia (de 4 a 6 veces al doblarla) y con la recombinación de la
  historia, y cuándo conviene partir el genoma en secuencias cortas, a
  cambio de perder el ligamiento entre ellas.
- **V2-ESC-04 (E19). Memoria con fundadores.** Decidido por el
  responsable el 24/12/2026 (sección 13, DV2-6):
  - los genotipos se leen y se procesan **secuencia a secuencia**, de modo
    que la memoria depende de la secuencia más grande y no del genoma
    entero;
  - cada sitio se guarda **de forma compacta**, no con un byte por copia;
    la forma (un bit por copia, la lista de portadoras u otra) se elige al
    implementar;
  - el escritor de la verdad **solo retiene registros por los cambios que
    alteran la longitud** (enmienda de F1-SNV-07, decidida por el
    responsable el 24/12/2026 en la entrega 19): con la regla de la versión
    1, una secuencia de fundadores retenía todos sus registros hasta el
    final, y el tomate de 10 Mb en una secuencia seguía pidiendo 11,8 GB
    con lo demás ya compacto; acotada, 2,2 GB;
  - **objetivo medible:** el caso de 10 Mb del tomate con 5000 individuos
    cabe en **4 GB** de memoria de gps, en una secuencia y en 100
    secuencias de 100 kb; se comprueba en la fila del banco de la entrega
    19. Por cálculo, con un bit por copia los genotipos ocuparían unos
    400 MB. **Medido el 24/12/2026** con la entrega 19, muestreando el
    deme silvestre (`sp`, el de más diversidad; unos 400 000 sitios):
    2,8 GB en una secuencia (22 minutos, casi todos de msprime) y 0,8 GB
    en 100 secuencias (4 minutos); el humano de 50 Mb con 5000
    individuos, 1,7 GB y 2,3 minutos
    (`benchmarks/version-2/resultados-entrega-19.tsv`).
  - **Excepción aceptada** (responsable, 29/12/2026): con microsatélites
    ligados **y** `[output] trees = true`, el tomate de 10 Mb en una
    secuencia, con todo activado y `microsatellite_rate` 5e-5, gasta
    **4,85 GB** (2,96 GB sin `.trees`; 29,8 minutos en los dos casos;
    medido con la 2.0.1, `benchmarks/version-2/resultados-2.0.1.tsv`). El
    ayudante junta al final las mutaciones de los
    tractos (15,3 millones) para el `.trees`. No se corrige: solo afecta a
    ese caso extremo, y la guía da la cifra y cómo evitarlo (`TO_DO.md`,
    «Aceptado, no se corrige»).

  Como el camino es el de los genotipos suministrados de la versión 1
  (F1-SNV-07), la mejora vale también sin `[founders]`, y la salida no
  cambia: sin fundadores, los mismos bytes que gps 1.0.0 (V2-VAL-03).

## 12. Validación y criterios de aceptación

Cada prueba se demuestra **fallando** contra su variante defectuosa
(sección 4 de `CLAUDE.md`). Las pruebas que necesitan Python o msprime
**fallan** si faltan, no se saltan, y la integración continua instala uv
(entrega 19, que cambia también la sección 7 de `CLAUDE.md`: Python pasa a
ser dependencia de las puertas).

- **V2-VAL-01 (E19). Identidad.** Con la misma semilla, las copias que
  llevan cada alelo derivado en la verdad de gps coinciden con las del
  `.trees`. La comparación usa un guion mínimo propio, no el ayudante;
  compara particiones de copias, no bases; tras la conversión (E22) descuenta
  las deleciones; con autofecundación (E21) comprueba que la copia 1 es
  siempre su nodo y la copia 2 es su nodo o, en la secuencia entera, la
  copia 1.
- **V2-VAL-02 (E19 a E23). Estadísticos contra lo esperado**, con semillas
  fijas y tasa de falsa alarma declarada; cada uno debe fallar si se
  multiplica por 2 la tasa que mide:
  - sitios segregantes (Watterson) y espectro de frecuencias de una
    población de tamaño constante (E19);
  - escala de la recombinación uniforme (E19) y caída del ligamiento en un
    punto caliente del mapa (E20);
  - escala de tiempo según la ploidía (E19);
  - F alrededor de 0 sin autofecundación (E19);
  - diferenciación entre dos poblaciones que se separaron, y migración en
    el sentido correcto (E20);
  - autofecundación, tres pruebas: F realizada (s / (2 − s)), correlación
    de la heterocigosis de un individuo entre secuencias, y ligamiento de
    las primeras copias, que falla si falta la reducción de la
    recombinación (E21);
  - proporción de *indels* entre los alelos y ligamiento entre un *indel* y
    los SNP vecinos (E22);
  - varianza de repeticiones, agregada sobre decenas de loci (E23).
- **V2-VAL-03 (E19). Invariantes.** Sin `[founders]`, los mismos bytes que
  gps 1.0.0 (huella congelada); añadir una secuencia no cambia las demás;
  no hay ligamiento entre secuencias; la puerta externa del VCF
  (`bcftools norm --check-ref e` y `bcftools consensus`) pasa con
  fundadores. Como la referencia es siempre la ancestral, «`REF` igual al
  FASTA» ya no detecta un desplazamiento de coordenadas: lo detecta la
  identidad con el `.trees`.
- **V2-VAL-04 (E20, E23).** Mapa: hay variantes antes del primer punto del
  mapa y después del último (falla si el tramo inicial queda sin tasa o si
  la última fila no vale hasta el final). Tractos:
  un caso saturado, con tractos que cubren casi toda la secuencia, en el
  que ningún sitio cae en un tracto ni en su ancla.
- **V2-VAL-05.** Contra el estudio: el estudio puede generar los mismos
  fundadores con su generador y con gps 2 y comparar distribuciones. Es
  una petición al estudio, al informarle de la versión operativa (entrega
  21), no una prueba de gps.

## 13. Decisiones de la especificación

Las seis que dejó abiertas el borrador, todas tomadas por el responsable el
24/12/2026. Entre paréntesis, la entrega antes de la cual hacía falta cada
una.

- ~~**DV2-1 (antes de E19). Nombres de las claves**~~ de `[founders]`
  (V2-FUN-01). **Decidido por el responsable el 24/12/2026:** los de la
  tabla, con `snp_rate` en vez de `mutation_rate`, para que la entrega 22
  añada `indel_rate` y `structural_rate` sin cambiar el significado de lo
  que ya existe (msprime recibe la suma).
- ~~**DV2-2 (antes de E20). Secuencia sin filas en el mapa.**~~
  **Decidido por el responsable el 24/12/2026: (a), error** que nombra la
  secuencia. *Alternativa descartada:* (b) usar `recombination_rate` para
  ella, que podría ir junto al mapa; un nombre mal escrito en el mapa
  (`Chr1` por `chr1`) daría la tasa uniforme sin que nadie lo note.
- ~~**DV2-3 (antes de E22). Estructurales ligados.**~~ **Decidido por el
  responsable el 24/12/2026:** solo deleciones e inserciones, con su
  fracción de inserciones y longitud uniforme; **sin duplicaciones ni
  inversiones ligadas** (V2-CON-05). El responsable señaló que una
  duplicación cuyas copias no varían no tiene sentido, con dos salidas:
  que varíen en msprime o que no nazcan en la historia simulada; se elige
  la segunda, y después quitó también las inversiones.
- ~~**DV2-4 (antes de E23). Modelo de microsatélites.**~~ Cuatro puntos
  (revisión del planteamiento, sección 9), todos decididos:
  1. ~~modelo~~: **decidido por el responsable el 24/12/2026: un paso,
     con `expansion_bias`**, como en la versión 1 (V2-SSR-02). *Descartados
     por ahora:* el de dos fases (saltos raros de varias repeticiones) y el
     de sesgo según la longitud (los alelos largos tienden a acortarse);
     se pueden añadir después sin romper la configuración;
  2. ~~límites de repeticiones~~: **decidido por el responsable el
     24/12/2026: de 1 a `max_units`, como en la versión 1** (V2-SSR-02).
     Única diferencia publicada: en la versión 1 un linaje que llega al
     límite deja de mutar; aquí solo se pierde la mutación que lo cruzaría;
  3. ~~tasa por locus~~: **decidido por el responsable el 24/12/2026:
     proporcional a las repeticiones del tracto en la referencia, con
     `microsatellite_rate` en `[founders]`** (V2-FUN-01, V2-SSR-02), junto
     a las demás tasas por generación; `mean_steps` pasa a ser error con
     fundadores. *Alternativa descartada:* una sola tasa para todos los
     tractos, que haría mutar los de 3 repeticiones como los de 20;
  4. ~~tractos con interrupciones~~: **decidido por el responsable el
     24/12/2026: las mutaciones cambian la tirada pura más larga, como hoy,
     y la tasa se cuenta sobre el tracto entero** (V2-SSR-02). *Alternativa
     aplazada:* repartir las mutaciones entre las tiradas puras, anotada
     como ampliación posible (sección 1).
- ~~**DV2-5 (con las medidas). Escala.**~~ Si gps avisa de un escenario
  de fundadores caro. **Decidido por el responsable el 24/12/2026: sin
  aviso nuevo; la guía explica cuándo partir el genoma** (V2-ESC-03).
  *Alternativa descartada:* que el ayudante, que sí lee el modelo, estime
  el coste y avise; no hay una fórmula fiable para cualquier historia, y
  un aviso que se equivoca a menudo acaba ignorándose.
- ~~**DV2-6 (antes de E19). Memoria con fundadores**~~ (V2-ESC-02).
  **Decidido por el responsable el 24/12/2026: secuencia a secuencia y
  compacto, con el objetivo de 4 GB** (V2-ESC-04). Con el camino de la
  forma 2 tal cual, gps no cabe en 12 GB con 5000 individuos y 10 Mb del
  tomate, ni partidos en secuencias cortas. *Alternativa descartada:*
  aceptarlo y publicarlo como límite. *Corrección de la recomendación del borrador:* guardar
  solo las copias portadoras ahorra menos de lo que parecía: la mayoría de
  los sitios son raros, pero con 10 000 copias un sitio tiene de media unas
  1000 portadoras (del orden de n/ln n con el espectro neutro), y una lista
  de índices solo ahorraría unas 2,5 veces; un bit por copia ahorra 8.

