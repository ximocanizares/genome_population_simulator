# Planteamiento de la versión 3: poblaciones segregantes 0.1

- **Fecha:** 29 de diciembre de 2026. **Revisado el mismo día** tras la
  revisión adversarial (Fable 5.2, sección 11): se corrigen V3-1, V3-3,
  V3-4, V3-5, V3-6, V3-8, V3-9 y V3-12, la validación, y se añade V3-14.
- **Estado:** **decidido**. El responsable tomó las catorce decisiones de
  la sección 6 el 29/12/2026, todas en la recomendación, con dos
  indicaciones suyas (sección 12). **No es
  normativo**: no cambia la especificación ni el código; lo normativo será
  la especificación de la primera entrega de la versión 3 (entrega 25,
  sección 8).
- **Origen:** decisión del responsable del 29/12/2026: lo siguiente es la
  versión 3, con poblaciones segregantes, por delante de las ampliaciones
  pendientes de la versión 2 (la tabla «Fuera de la 2.0, con destino» de
  `design/especificaciones-version-2-0.1.md`, sección 1).
- **Fuentes:**
  - la revisión por casos de uso del 05/11/2026
    (`design/revision-casos-uso-0.1.md`, sección 8, «caso 5»), que dejó
    escrito: gps sirve para generar los parentales, no para hacer la
    población segregante;
  - la especificación del programa viejo (`design/archivo/especificaciones-0.1.md`,
    sección 4.3.4, requisitos REQ-CRU, y sección 4.3.10, requisitos REQ-REC),
    que describía cruces y recombinación sin llegar a programarlos. **No es
    autoridad**: se usa como lista de ideas, y en dos puntos este
    planteamiento se aparta de ella a propósito (sección 10);
  - el código de gps 2.0.1 (rama `version-2`, igual a `main`), leído para la
    sección 4; las rutas y líneas citadas se comprobaron el 29/12/2026.
- **Cómo leer las afirmaciones.** «Comprobado» quiere decir leído en el
  código o en un documento del proyecto, con la ruta. «Estimado» o
  «extrapolado» quiere decir calculado, no medido. «De memoria» quiere decir
  lo que sé de una herramienta externa sin haberlo comprobado aquí.

---

## 1. Lo esencial

**El problema.** gps genera parentales, pero no los cruza. No hay meiosis,
ni recombinación entre las copias de un individuo, ni descendencia. Para
tener una F2, un retrocruce o unas RIL hay que sacar los parentales de gps
como VCF, cruzarlos en otra herramienta y volver a meter el resultado en gps
para tener lecturas. Y en ese viaje se pierde lo que distingue a gps: la
verdad por copia de *indels*, estructurales y microsatélites, y las lecturas
con tartamudeo y PCR.

**La propuesta.** Una sección nueva, `[[crosses]]`, en la que cada entrada
dice: estos dos parentales, este diseño (F1, F2, retrocruce, RIL o doble
haploide), este tamaño y esta recombinación. gps hace las meiosis, compone
la descendencia como mosaicos de las copias de los parentales y la escribe
**por el mismo camino que hoy**: verdad, VCF, haplotipos y lecturas. Además
escribe una verdad nueva, la **procedencia**: de qué copia de qué parental
viene cada tramo de cada copia de cada descendiente.

**De dónde salen los parentales.** De cualquier individuo de gps: los de la
matriz de la versión 1 (con F = 1 son líneas puras), los fundadores de
msprime de la versión 2 o los genotipos suministrados en un VCF (por
ejemplo, accesiones reales de tomate). La meiosis no distingue de dónde
vienen.

**Lo que no cambia.** Sin `[[crosses]]`, gps 3 da los mismos bytes que gps 2
(salvo la versión). Con `[[crosses]]`, los parentales salen idénticos a como
saldrían sin ella, siempre que no haya salto de índice ni contaminación,
que mezclan lecturas entre individuos (V3-14).

**Lo nuevo en Rust es poco** (sección 5): sortear los entrecruzamientos,
llevar la cuenta de los tramos de procedencia y, para cada descendiente,
tomar en cada locus el alelo del parental que toca. Lo más delicado es qué
se hereda junto cuando un estructural anula variantes a su alrededor
(V3-5). La meiosis no necesita Python; solo el juez independiente de la
validación usa el entorno de Python que ya tiene el ayudante de msprime.

**Decisiones:** catorce, en la sección 6. Las que más pesan son qué diseños
entran (V3-1), cómo se describe el cruce (V3-2), el modelo de meiosis
(V3-3), cómo tener parentales homocigotos de verdad (V3-4) y qué pasa
cuando un entrecruzamiento cae dentro o cerca de un estructural o de un
microsatélite (V3-5).

---

## 2. Qué gana el usuario

### 2.1. Lo que pide el caso 5 de verdad

El caso 5 de la revisión del 05/11/2026 pedía «la población segregante» a
partir de parentales, para **probar herramientas con verdad conocida**. En
genética vegetal eso son, por orden de lo cerca que está de lo que gps ya
hace:

1. **Llamadores de variantes en poblaciones de mapeo.** Una F2 está en
   Hardy-Weinberg con frecuencia ½ en cada sitio en que difieren los
   parentales; una RIL casi no tiene heterocigotos; un retrocruce solo tiene
   dos clases (AA y AB). Los llamadores con una distribución previa de
   Hardy-Weinberg se equivocan de forma distinta en cada caso, y hoy no hay
   manera de medirlo con gps.
2. **Genotipado de poblaciones de mapeo con secuenciación de baja
   cobertura.** Lo habitual es secuenciar los parentales a fondo y la
   descendencia a 0,5–2× (resecuenciación ligera, GBS) y reconstruir el
   genotipo de cada descendiente por tramos, con un modelo oculto de Markov
   sobre los alelos de los parentales. Para evaluar esas herramientas hace
   falta justo lo que la versión 3 daría: lecturas por individuo, la verdad
   por sitio y la procedencia por tramo.
3. **Detección de puntos de recombinación.** La verdad de la procedencia da
   cada punto de cambio de cada copia; se puede medir con qué resolución y
   con cuántos errores los encuentra una herramienta.
4. **Construcción de mapas genéticos** (orden y distancias). Con el mapa de
   recombinación conocido, se puede medir cuánto se desvía el mapa estimado
   y cómo lo empeoran los errores de genotipado de la baja cobertura.
5. **Imputación en familias.** Rellenar genotipos de la descendencia a partir
   de los de los parentales es mucho más fácil que en una población natural:
   la verdad por copia permite medir cuánto.
6. **Marcadores que segregan además de los SNP.** *Indels*, estructurales y
   microsatélites heredados de forma mendeliana: se puede probar si un
   genotipador de estructurales o de microsatélites da genotipos coherentes
   con la segregación (y con el tartamudeo en las lecturas).
7. **Control de calidad por errores mendelianos.** Con los parentales y la
   F1 o los retrocruces en el mismo VCF, una herramienta que busca
   incoherencias mendelianas tiene una verdad sin ninguna. Esto exige que
   el escritor de la verdad no fabrique combinaciones que ningún parental
   tenía al juntar registros vecinos: lo garantiza la regla de V3-5 y lo
   comprueba la sección 7.1.

### 2.2. Lo especulativo

Útil, pero no es lo que pide el caso 5, y cada uno exige algo que gps no
tiene:

- **Mapeo de QTL y análisis de segregantes en mezcla** (BSA-seq, QTL-seq,
  MutMap). Necesitan un **carácter**: fenotipos generados a partir de
  efectos de unos loci. gps no simula fenotipos. Y el análisis en mezcla
  necesita además lecturas de varios individuos juntos en un solo fichero.
- **Programas de mejora** con selección por generación: es lo que hacen
  AlphaSimR o MoBPS (sección 3), y gps no compite ahí.
- **Poliploides** (patata, fresa, trigo): la meiosis poliploide (bivalentes
  y multivalentes, doble reducción, emparejamiento preferente) es otro
  problema.

Quedan anotados con destino en la sección 8, «Lo que se deja fuera».

---

## 3. Qué hacen otras herramientas

Solo lo necesario para situar gps. Lo marcado «de memoria» no lo he podido
comprobar en esta máquina (no están instaladas; R 4.3.3 sí está, sin los
paquetes `qtl` ni `AlphaSimR`, comprobado el 29/12/2026).

| Herramienta | Qué hace | Qué no hace |
|---|---|---|
| **AlphaSimR** (R) | Programas de mejora: fundadores por coalescente, cruces, autofecundación, dobles haploides, caracteres con efectos aditivos y de dominancia, selección. Mapa genético por cromosoma. De memoria: admite interferencia y mapas por sexo; comprobar | Genotipos de marcadores, no secuencias: ni *indels* como secuencia, ni estructurales, ni microsatélites con alelos de longitud, ni lecturas |
| **MoBPS** (R) | Programas de mejora, parecido a AlphaSimR | Lo mismo |
| **PedigreeSim** (Java) | Genotipos a lo largo de un pedigrí, también en poliploides (bivalentes, multivalentes, emparejamiento preferente). De memoria: da, además de los genotipos, la estructura de tramos de los fundadores | Marcadores, no secuencias ni lecturas |
| **simuPOP** (Python) | Simulación hacia delante general, programable: cualquier diseño de cruces con un guion | Lento a escala; sin secuencias ni lecturas |
| **R/qtl, `sim.cross`** (R) | Retrocruces, F2, RIL y cruces de cuatro vías sobre un mapa de marcadores, con funciones de mapa y, de memoria, interferencia por el modelo chi-cuadrado | Solo genotipos de marcadores |
| **Ped-sim** | Pedigríes humanos a partir de un VCF de fundadores, con mapas por sexo e interferencia; da el VCF de la descendencia y los tramos idénticos por descendencia | Orientado a humanos; sin lecturas ni microsatélites |
| **SeqBreed** (Python) | De memoria: simulación de mejora a partir de secuencias o genotipos reales de los fundadores, con pedigrí y caracteres | Sin lecturas ni microsatélites con tartamudeo (de memoria) |
| **SLiM** | Simulación hacia delante con selección, programable; cualquier esquema de cruces y autofecundación con un guion, y salida en `.trees` o VCF | Sin secuencias de lecturas; cada diseño es un guion |
| **msprime, modelo `fixed_pedigree`** | Simula la genealogía hacia atrás a través de un pedigrí dado, con recombinación y un mapa, solo diploides (comprobado en el código de msprime 1.4.5 que guarda la caché de uv, `msprime/ancestry.py`, clase `FixedPedigree`). Admite la autofecundación: el revisor del plan lo ejecutó (P1 × P2, F1 y tres autofecundaciones: heterocigosis 0,105 frente a 0,125 esperado, error típico 0,019) | No es un simulador de cruces con diseños; da un `.trees`, no secuencias |

**Qué tendría gps que ellas no tienen:** la descendencia como **secuencias**
(SNP, *indels*, estructurales y microsatélites, cada uno con su alelo por
copia), **lecturas** Illumina con errores, tartamudeo, PCR, quimeras y
contaminación, la verdad faseada en VCF y la procedencia por tramo, todo de
una semilla y un TOML. Y los parentales pueden salir de una historia
demográfica (msprime) o de datos reales, en el mismo programa.

**Lo que ellas tienen y gps no tendría:** caracteres y selección, programas
de mejora de muchas generaciones, poliploides, y (según el diseño que se
elija en V3-3) interferencia.

---

## 4. Lo que ya existe en gps (comprobado)

### 4.1. Cómo se representa un individuo

- **No hay copias guardadas como secuencias.** Un individuo es, por cada
  copia, el índice del alelo que lleva en cada **locus compuesto** de la
  matriz (0 es la referencia; `i`, el sitio `i` del locus): `src/individual.rs`,
  líneas 1 a 28 y 66 a 84. Un locus compuesto reúne los sitios que
  comparten bases (`src/matrix.rs`, líneas 12 a 15 y 309 a 326).
- **Cada individuo se vuelve a calcular cuando hace falta**, en vez de
  guardarse: la verdad lo sortea por lotes de loci y las lecturas lo
  vuelven a sortear desde el principio, con el mismo flujo de azar, y sale
  igual (`src/run.rs`, líneas 16 a 30; `src/individual.rs`, líneas 13 a 16).
- **Tres formas de dar los alelos de un locus** (`src/matrix.rs`, líneas 170
  a 185): sorteados con las frecuencias de la población, fijados copia a
  copia (lo suministrado y los fundadores de msprime, empaquetados con 1, 2,
  4 u 8 bits por copia, líneas 187 a 287), o de sus portadores (las
  variantes privadas).
- **Microsatélites:** el alelo de cada copia en cada tracto, aparte de la
  matriz; con fundadores, fijado por msprime (`src/microsatellite.rs`,
  líneas 313 a 323).
- **Estructurales:** cada uno con su base de anclaje, su longitud y **la
  lista de copias que lo llevan** (`src/structural.rs`, líneas 1225 a 1271,
  tipo `Shared`). Un estructural anula en su copia las variantes pequeñas
  cuyo **registro posible** toca su huella (mismo fichero, líneas 42 a 82).
  El registro posible, el «envoltorio», es la unión de los loci y
  microsatélites que comparten bases o que el escritor podría juntar
  (líneas 62 a 75 y función `envelopes`, líneas 1703 a 1744; se aplica en
  `Plan::shared`, líneas 1788 a 1800). Como el registro de un locus
  suministrado sin normalizar puede empezar bastante a la izquierda de su
  posición (`combined_starts`, líneas 1529 a 1611), **un estructural puede
  anular alelos fuera de su huella**. Esto pesa en V3-5.
- **El escritor de la verdad junta registros vecinos.** Alinea cada
  registro a la izquierda y funde registros contiguos de una copia que,
  juntos, dan la referencia (`src/vcf.rs`, líneas 26 a 48, y `cancels`,
  líneas 671 a 696). Si un registro pisara la huella de un estructural de
  una copia que lo lleva, se detiene en vez de escribir una verdad falsa
  (`check_structural`, líneas 1056 a 1085).
- **La revisión del 05/11/2026 se refería al programa viejo.** Decía que
  «la representación por segmentos (`src/segments.rs`) ya admite mosaicos».
  Ese fichero era del programa anterior a la función 1; en gps 2.0.1 no
  existe. Aquí el mosaico se hace todavía más fácil: un descendiente es,
  locus a locus, el índice de alelo de la copia parental que le toca. No
  hay que cortar ni pegar secuencias.

### 4.2. Piezas que se reutilizan

- **El lector de mapas de recombinación HapMap** de la versión 2: lee,
  comprueba y convierte el mapa a tramos de tasa por base, y rellena el
  tramo inicial sin información (`src/config.rs`, líneas 574 a 660,
  `RecombinationMap` y `MapSequence`; V2-REC-02 y V2-REC-03). Para la
  meiosis basta con acumular esos tramos.
- **Los flujos de azar con nombre** (`src/rng.rs`, línea 60): cada sorteo
  sale de un flujo derivado de la semilla raíz con un ámbito y unos
  componentes, como `("genotypes", individuo)`. Una meiosis tendría el suyo,
  y el resultado no depende del número de hilos.
- **El escritor de la verdad por lotes de loci**, que pide a cada individuo
  sus alelos lote a lote (`src/run.rs`, líneas 1298 a 1400). Un
  descendiente sería un individuo más cuyos alelos se calculan a partir de
  los de sus parentales en ese mismo lote.
- **Las lecturas por individuo** (`src/run.rs`, `individual_outputs`, línea
  1968): con los alelos y los estructurales de cada copia, no saben de
  dónde vienen.
- **Un precedente de «locus entero a un lado del corte»:** los tramos de
  homocigosis igualan un locus solo si cae entero dentro del tramo
  (`src/inbreeding.rs`, líneas 296 a 311).

### 4.3. Lo que falta

1. La meiosis: número y posición de los entrecruzamientos, y qué copia
   empieza el gameto.
2. Los diseños: qué meiosis se encadenan para hacer una F2, un retrocruce,
   unas RIL o unos dobles haploides.
3. La procedencia: los tramos de cada copia de cada descendiente, y su
   escritura.
4. Los descendientes como individuos de gps: nombres, columnas del VCF,
   `scenario.json`, lecturas.
5. La herencia de lo que no está en la matriz: microsatélites y
   estructurales, con la unidad de herencia de V3-5.
6. **Lo que hoy supone que un estructural es de una sola copia y que hay
   que cambiar:**
   - lo que inserta una duplicación se calcula con los cambios de su propia
     copia y con un flujo de azar que lleva el nombre del individuo y la
     copia (`src/run.rs`, líneas 1697 a 1722; `src/structural.rs`, líneas
     780 a 801). En un descendiente debe insertar lo mismo que en el
     parental del que viene;
   - el plan de estructurales da por hecho que una duplicación la lleva una
     sola copia (`src/structural.rs`, aserción de depuración de la línea
     1783); con herencia la llevarán muchas;
   - `cancel_column` (líneas 1978 a 2003) anula en todas las copias que
     llevan un estructural. Aplicado tal cual a los descendientes, anularía
     también alelos que vienen de la otra copia parental. Los descendientes
     deben heredar los alelos del parental **ya anulados**, sin volver a
     anular (V3-5);
   - el chain de cada haplotipo (`duplication_map`, `src/run.rs`, línea
     1632) y la duplicación dispersa simbólica de más de 1000 pb, cuyo
     origen se escribe en `ORIGIN`: si en un descendiente el origen viene de
     la otra copia parental, lo insertado (lo del parental) ya no coincide
     con el origen de su propio haplotipo. Se publica como límite.

---

## 5. Cómo encajaría en gps

```
config.toml ─► [[populations]] ─► parentales (matriz, fundadores o VCF) ─┐
                                                                         │
           [[crosses]] ─► meiosis (Rust) ─► tramos de procedencia ◄──────┘
                                                │
                       alelos de cada descendiente, locus a locus
                                                │
              verdad, VCF, haplotipos, lecturas (sin cambios) + ancestry.tsv
```

### 5.1. Los pasos

1. gps prepara la referencia, la matriz, los microsatélites, los
   estructurales y los individuos de `[[populations]]` **como hoy**. Esos
   individuos son los parentales posibles.
2. Por cada entrada de `[[crosses]]`, gps construye los descendientes **solo
   como tramos**: cada copia de cada descendiente es una lista de tramos
   «desde aquí hasta aquí viene de la copia *c* del parental *P*». Para una
   RIL de la F8 eso son siete generaciones de meiosis, pero solo se guarda
   el resultado: unos pocos tramos por copia y secuencia.
3. Al escribir la verdad y las lecturas, cada descendiente se calcula como
   hoy se vuelve a sortear un individuo: en cada locus, el alelo que lleva
   la copia parental del tramo que contiene el locus. Los parentales son
   pocos, y sus alelos de cada lote ya se están calculando.
4. Los estructurales y los microsatélites heredados se tratan como un alelo
   más, con la unidad de herencia de V3-5: el descendiente hereda de una
   sola copia parental todo un grupo de lo que podría compartir registro, y
   lo recibe tal como estaba en el parental, ya anulado.
5. Se escriben la verdad (los descendientes son columnas nuevas del VCF),
   los haplotipos, las lecturas, `scenario.json` y la tabla de procedencia.

### 5.2. La meiosis

Para cada gameto de un parental diploide y cada secuencia:

1. se sortea el número de entrecruzamientos, de Poisson con media la
   longitud genética de la secuencia en Morgan: la suma de la tasa en cada
   uno de sus L − 1 huecos entre bases (una secuencia de L bases tiene
   L − 1 sitios de corte);
2. se sortean sus posiciones, según la tasa uniforme o el mapa (V3-3);
3. se sortea con qué copia empieza el gameto (cada una con probabilidad
   ½), y el gameto cambia de copia en cada entrecruzamiento.

Las secuencias se tratan como cromosomas distintos: cada una hace su
sorteo, así que dos secuencias segregan de forma independiente (la segunda
ley de Mendel), igual que en los fundadores cada secuencia es una genealogía
independiente (V2-FUN-04).

Unidades: las de la versión 2. Una tasa de 10⁻⁸ por base y generación es
1 cM/Mb (V2-REC-02). En la meiosis la tasa es la del mapa genético, **sin**
el factor 1 − F de la autofecundación de los fundadores, que solo corrige
la genealogía que simula msprime (V2-AUT-01).

### 5.3. Cómo se transmite cada cosa

La regla general (V3-5): **lo que podría acabar en un mismo registro de la
verdad se hereda junto, de una sola copia parental.** Ese conjunto es un
**grupo de herencia**: los tramos de registro de los loci, el ancla y el
tracto de cada microsatélite y las zonas de los estructurales de las dos
copias que se emparejan, unidos cuando se pisan o se tocan, de forma
transitiva.

| Qué | Cómo se hereda | Si un entrecruzamiento cae dentro |
|---|---|---|
| SNP aislado | El alelo de la copia parental del tramo que contiene el sitio | No puede caer dentro: va entre dos bases |
| *Indel*, locus compuesto, microsatélite y variante privada | Con todo su grupo de herencia, de la copia del tramo que contiene el principio del grupo | Se desplaza al final del grupo (V3-5, opción a1) |
| Estructural | Con todo su grupo, y con su contenido tal como era en el parental | Si las dos copias que se emparejan difieren en él: se descarta el entrecruzamiento (V3-5, opción a2). Si las dos lo llevan, no hay nada que proteger |
| Alelo `*` y lo anulado por un estructural | Se hereda ya anulado, tal como estaba en la copia parental; no se vuelve a anular en el descendiente | — |

### 5.4. Las lecturas

El generador de lecturas no cambia: un descendiente es un individuo con sus
alelos y sus estructurales por copia, e `individual_outputs` construye sus
haplotipos y sus lecturas como los de cualquier otro, con tartamudeo, PCR y
quimeras. **Lo que sí cambia es cómo se obtienen sus alelos**: hoy cada
individuo se vuelve a sortear desde su flujo (`sample_individual`,
`src/run.rs`, líneas 1461 a 1511); un descendiente tendrá que volver a
calcular a sus parentales, tomar de ellos lo que le dan sus tramos y
recibir lo que insertan las duplicaciones heredadas (sección 4.3, punto 6).

Tres cosas más: una cobertura propia para la descendencia (V3-10), porque
en una población de mapeo los parentales se secuencian a fondo y la
descendencia a poca profundidad; el salto de índice y la contaminación con
descendientes (V3-14); y el chain y el `ORIGIN` de las duplicaciones
dispersas heredadas (sección 4.3, punto 6).

### 5.5. La verdad nueva

- **El VCF de verdad**, con los descendientes como muestras nuevas tras las
  de `[[populations]]`. Como hoy, un alelo que no lleva ningún individuo
  del escenario no sale.
- **La procedencia** (`ancestry.tsv`, V3-7): una fila por tramo de cada
  copia de cada descendiente, con el parental y la copia de la que viene.
  Los puntos de recombinación son los bordes entre tramos.
- **`scenario.json`**: el diseño de cada cruce, sus parentales, su tamaño,
  la recombinación (con la huella del mapa, como en la versión 2) y los
  recuentos de lo realizado (entrecruzamientos por generación, los
  desplazados y los descartados por V3-5).

### 5.6. Lotes, reproducibilidad, escala y memoria

- **Lotes.** `gps batch` rellena el TOML como texto, así que el diseño, el
  tamaño, la generación o la tasa de recombinación pueden ser huecos de la
  tabla sin código nuevo. La huella de reanudación debe incluir el mapa de
  recombinación del cruce, como ya incluye el de los fundadores
  (V2-LOT-03).
- **Reproducibilidad.** La meiosis es Rust puro: mismos bytes con cualquier
  número de hilos, sin la salvedad de las versiones de Python (que sigue
  valiendo para los parentales que vengan de `[founders]`). Las semillas,
  en V3-12. Las pruebas del juez independiente (sección 7.4) sí usan el
  entorno de Python del ayudante, que ya es dependencia de las puertas
  (`CLAUDE.md`, sección 7).
- **Escala.** La meiosis no cuesta casi nada: una RIL de la F8 son 14
  meiosis por línea (dos copias por generación), 300 líneas son 4200, cada
  una con un puñado de sorteos (estimado). Lo que cuesta es lo de siempre:
  sitios × copias en la verdad y bases en las lecturas (V3-8).
- **Memoria.** Los descendientes no se guardan: tramos por copia (unos
  pocos por secuencia) y los alelos de los parentales del lote en curso.
  Las generaciones intermedias no se guardan nunca.

---

## 6. Decisiones

### V3-1. ¿Qué diseños entran en la 3.0?

| Diseño | Qué es | Meiosis | Para qué |
|---|---|---|---|
| **F1** | A × B, *n* individuos | Un gameto de cada parental | Con parentales homocigotos **en todo**, todos iguales (heterocigotos en cada diferencia); ojo, que ninguna fuente de gps da parentales homocigotos en todo sin más (V3-4). Con parentales heterocigotos (especies alógamas, árboles), es una familia de hermanos completos que ya segrega |
| **F2** | Autofecundación de una F1 | Dos gametos de la F1 | La población de mapeo clásica: 1:2:1 |
| **Retrocruce (BC*n*)** | F1 × A (BC1, `backcrosses = 1`, por omisión); después, el resultado × A, hasta *n* veces | Un gameto de la F1 (o del BC anterior) y uno de A | Dos clases, AA y AB; en el BC*n*, heterocigosis esperada (½)ⁿ (BC1, ½; BC2, ¼): introgresión de B en el fondo de A |
| **RIL por descendencia de una sola semilla** | F2 y autofecundaciones hasta la F*g*; cada línea, de una planta F2 distinta | Dos gametos por generación y línea | Líneas casi homocigotas: heterocigosis (½)^(g−1); en la F8, 0,78 % |
| **Doble haploide (DH)** | Un gameto de la F1, duplicado | Un gameto | Líneas homocigotas de una sola meiosis: el diseño más limpio para validar |

**Aplazados**, con destino «después de la 3.0, sobre el mismo motor»:
RIL por cruce entre hermanos; MAGIC (4 u 8 parentales); NAM (un parental
común cruzado con muchos, aunque varias F2 en el mismo escenario lo
aproximan, V3-2); líneas de introgresión y casi isogénicas (exigen
**seleccionar** en cada generación el individuo con el tramo deseado);
retrocruces seguidos de autofecundación (BC*n*F*m*); intercruce avanzado;
familias F2:3; F2 por cruce entre hermanos F1.

| Opción | Consecuencia |
|---|---|
| (a) **F1, F2, BC*n*, RIL y DH** | Cubre las poblaciones de mapeo más usadas. RIL y DH no necesitan un grafo: son la misma meiosis repetida en linajes independientes |
| (b) Solo F1, F2 y BC1, como proponía la revisión del 05/11/2026 | Lo mínimo; pero la RIL es la población de mapeo más común en especies autógamas, y su prueba de la heterocigosis por generación es de las que más discriminan |
| (c) Además MAGIC e introgresiones | MAGIC necesita encadenar cruces entre descendientes; las introgresiones, selección. Las dos cosas son otro tamaño de proyecto |

**Recomendación: (a).** Con la meiosis hecha, la RIL y el DH son unas
decenas de líneas cada uno, y dan las dos validaciones más limpias (la DH,
una meiosis por línea, sin heterocigotos; la RIL, la heterocigosis por
generación y la expansión del mapa). El DH apenas se usa en tomate, pero sí
en maíz, cebada, trigo y colza, y cuesta casi nada.

Dos precisiones que conviene decidir con el diseño:

- **Todas las F2, RIL, DH y retrocruces de un cruce salen de una sola
  planta F1.** Es lo habitual en especies autógamas. Con parentales
  homocigotos en todo da igual, porque todas las F1 son iguales; con un
  parental heterocigoto en algo, no: un estructural o una variante privada
  que el parental lleva en una sola copia llega a esa F1 con probabilidad
  ½, y si llega, a la mitad de las RIL. La guía lo diría (y V3-4 da la
  salida).
- **Los dos parentales pueden ser el mismo individuo.** Es una familia de
  autofecundación (una F2 de un individuo heterocigoto). Se admite.
- **Los linajes son independientes.** Cada RIL sale de una planta F2
  distinta, y cada individuo de un BC2 de su propia planta BC1. Es como
  muestrear de una generación intermedia infinita: no hay hermanos que
  compartan tramos en la población final, salvo los que comparten la F1.
  Se publica como límite.

### V3-2. ¿Cómo se describe el cruce en la configuración?

| Opción | Cómo | A favor | En contra |
|---|---|---|---|
| **(a) Un esquema fijo por diseño** | `[[crosses]]` con `design`, `parents`, `size` y lo propio del diseño | Lo que escribe un mejorador: «una RIL F8 de 200 líneas». Sin grafos que validar | Cada diseño nuevo es código nuevo, aunque pequeño |
| (b) Un fichero de pedigrí | TSV con una fila por individuo y sus dos padres (el mismo dos veces es autofecundación) | Cubre cualquier diseño, MAGIC incluido. Es lo que leen PedigreeSim y msprime | Una RIL F8 de 200 líneas son 1400 filas que hay que escribir con un guion; hay que validar ciclos y nombres; la selección sigue fuera |
| (c) Un grafo declarativo de pasos | Pasos con entradas, salidas y reglas de emparejamiento (como la especificación vieja, REQ-CRU-01 a 45) | Lo más general | Lo más caro de especificar, validar y documentar; la especificación vieja nunca llegó a programarse |

**Recomendación: (a)**, con dos detalles:

- **`[[crosses]]` es una lista**: varios cruces independientes en el mismo
  escenario (por ejemplo, tres F2 con un parental común, que es casi una
  NAM). Lo que no se permite en la 3.0 es **encadenar**: los parentales de
  un cruce son siempre individuos de `[[populations]]`, nunca descendientes
  de otro cruce.
- **Por dentro, cada diseño es una sucesión de meiosis** sobre una sola
  operación (formar un gameto). Así el fichero de pedigrí (b) se puede
  añadir después como otra forma de describir lo mismo, sin tocar la
  meiosis.

Un ejemplo de lo que escribiría el usuario:

```toml
[[populations]]          # parental A: una línea pura de la matriz o un
id = "P1"                # fundador de msprime o una accesión del VCF
size = 1

[[populations]]          # parental B
id = "P2"
size = 1

[[crosses]]
id = "RIL"               # nombre de la población que se crea
design = "ril"           # "f1", "f2", "backcross", "ril" o "dh"
parents = ["P1_1", "P2_1"]   # A × B; el retrocruce vuelve siempre a A
size = 200
generation = 8           # solo en "ril": la generación filial final (F8)
recombination_rate = 1e-8    # por base y meiosis (1 cM/Mb); o recombination_map
```

En el retrocruce, `backcrosses = n` (1 por omisión) y el parental
recurrente es el primero de `parents`. Los nombres de las claves los fija
la especificación.

### V3-3. ¿Qué modelo de meiosis?

Cuatro preguntas, cada una con su recomendación.

**V3-3a. Interferencia.** Sin ella (modelo de Haldane), los
entrecruzamientos de una meiosis son independientes: número de Poisson,
posiciones independientes. Con ella (en las plantas existe: un
entrecruzamiento hace menos probable otro cerca), hace falta un modelo como
el gamma o el chi-cuadrado y un parámetro más. En un cromosoma entero la
diferencia se ve: en 1,2 Morgan, sin interferencia el 30 % de los gametos
no tiene ningún entrecruzamiento y el 12 % tiene tres o más (Poisson,
calculado); con un modelo gamma de parámetro 2,6, el 24 % y el 9 % (cifras
del revisor, por simulación). En una ventana de 1 Mb (unos 0,01 Morgan) no
cambia nada medible.

| Opción | Consecuencia |
|---|---|
| **(a) Sin interferencia** | Lo más sencillo, y lo que suponen la mayoría de los genotipadores por tramos. Hay que configurar las herramientas de mapas con la función de Haldane, no con la de Kosambi: a 50 cM, Haldane da una fracción de recombinantes de 0,316 y Kosambi, 0,381 |
| (b) Con un modelo de interferencia | Más realista en cromosomas enteros (menos dobles recombinantes a menos de 20–30 cM). Cambia solo el sorteo de posiciones; se puede añadir después sin tocar lo demás |

*Recomendación: (a)*, por sencillez y porque es el modelo que suponen los
genotipadores; la guía avisa de usar Haldane en las herramientas de mapas.
La interferencia queda como ampliación con destino «cuando alguien pruebe
constructores de mapas en cromosomas enteros».

**V3-3b. Entrecruzamiento obligatorio** (al menos uno por bivalente, como
pedía la especificación vieja, REQ-REC-09). Solo tiene sentido si la
secuencia es un cromosoma entero, y gps no sabe si lo es: a menudo son
ventanas. *Recomendación: no*, aplazado con la interferencia.

**V3-3c. Tasa o mapa.** Tasa uniforme por base o el mapa HapMap que gps ya
lee en la versión 2 (sección 4.2). En el tomate la recombinación se
concentra en los brazos y es casi nula en la heterocromatina alrededor del
centrómero, así que con cromosomas enteros el mapa importa mucho.
*Recomendación:* **tasa uniforme o mapa HapMap, una y solo una** (como en
`[founders]`, V2-FUN-01), con **claves propias en cada cruce**, no las de
`[founders]`: la tasa que mejor ajusta la genealogía de los fundadores no
es la del mapa genético (el estudio de evaluación ajustó 1·10⁻⁷ para el
tomate, unas seis veces la del mapa;
`design/planteamiento-version-2-msprime-0.1.md`, sección 3.2). El mismo
fichero de mapa puede servir a las dos.

**V3-3d. Mapas por sexo.** En las plantas el mapa masculino y el femenino
pueden diferir. *Recomendación:* uno solo para los dos; mapas por sexo,
aplazados con la interferencia.

### V3-4. ¿De dónde salen los parentales, y con qué ploidía?

**Fuentes.** Cualquier individuo de `[[populations]]`, nombrado por su
identificador. Así entran sin código propio las tres fuentes. Pero
**ninguna da por sí sola una línea homocigota en todo**:

| Fuente | Cómo se consigue una línea pura | Lo que queda heterocigoto |
|---|---|---|
| Matriz de la versión 1 | `inbreeding = 1` en la población | La F solo actúa sobre los loci sorteados. Las variantes privadas se sortean copia a copia y son heterocigotas (`src/private.rs`, líneas 5 a 7 y 22 a 25); los estructurales de `[structural]`, sorteados o de la lista, son de una copia (`src/structural.rs`, líneas 1 a 3); los tramos de homocigosis tampoco los igualan (`src/inbreeding.rs`, líneas 20 a 23). Por lo demás sirve: no hay ligamiento entre los sitios de los parentales, pero en una población biparental el ligamiento lo crea el cruce |
| Fundadores de msprime | `selfing` alto (con 0,99, F ≈ 0,98) | El retoque de la autofecundación iguala la segunda copia en la secuencia entera solo con probabilidad 1 − (½)ᵀ, siendo T las generaciones de autofecundación que sortea cada individuo, y solo en los alelos de msprime (V2-AUT-02, la regla de la autofecundación de la versión 2): lo de `[private]` y `[structural]`, como en la matriz. Y con el modelo del tomate no se puede simular un cromosoma entero: 10 Mb ya cuestan unos 15 minutos (V2-ESC-01, la medida de escala de la versión 2) |
| Genotipos suministrados (forma 2) | Un VCF de accesiones homocigotas | Lo que se añada con `[private]` o `[structural]`. Accesiones reales sobre un FASTA real: para el tomate, probablemente la fuente más útil |

**Consecuencias.** Un estructural sorteado en una copia de un parental
llega a la F1 única con probabilidad ½, y si llega, acaba en la mitad de
las RIL; las F1 de un diseño `f1` no son idénticas. Quien quiera «poner en
un parental un estructural para verlo segregar» tiene que ponerlo en sus
dos copias.

| Opción | Consecuencia |
|---|---|
| (a) Decirlo en la guía: para un estructural homocigoto, la lista explícita de `[structural]` con una fila por copia; no usar `[private]` ni estructurales sorteados en los parentales | Sin código. No arregla los fundadores (las secuencias que el retoque no igualó) ni los estructurales sorteados |
| (b) Una clave para que lo privado y lo estructural de un parental salgan homocigotos | Arregla la matriz y el VCF, no el retoque de los fundadores; toca el código de las privadas y de los estructurales de la versión 1 |
| **(c) Purificar el parental: en cada cruce, `inbred_parents = true` sustituye cada parental por un doble haploide suyo** (un gameto suyo, duplicado), que es el que se cruza | Arregla las tres fuentes a la vez, con la misma operación que el diseño DH. Es también lo que pasa en la realidad: la línea que se cruza es una planta, no la accesión entera. Para no cambiar los individuos de `[[populations]]` (y su invariante, V3-12), los parentales purificados se escriben como individuos del cruce (por ejemplo `RIL_A` y `RIL_B`), con su VCF, sus lecturas y sus tramos |

**Ploidía.** Solo diploides (`ploidy = 2`); con otra, error de
configuración. La meiosis poliploide se aplaza (sección 2.2).

**¿Hay que exigir que los parentales sean homocigotos?** No: la meiosis
funciona igual, y un cruce entre parentales heterocigotos es lo que se hace
en especies alógamas. `scenario.json` anota la heterocigosis de cada
parental.

**Recomendación:** cualquier individuo de `[[populations]]`; solo
diploides; sin exigir homocigosis; un parental puede estar en varios
cruces; **(c) como opción de cada cruce, desactivada por omisión**, y (a)
en la guía. *Corrección tras la revisión adversarial:* la primera versión
de este plan aplazaba (c) porque «hay tres maneras de tener líneas puras»;
no es cierto: ninguna de las tres da una línea pura en todo.

### V3-5. ¿Qué se hereda junto cuando un entrecruzamiento cae dentro o cerca de un estructural, un *indel* o un microsatélite?

**El problema.** Si un entrecruzamiento cae **dentro** de una deleción de
2 kb que lleva una de las dos copias, el descendiente tendría media
deleción, o los alelos de debajo de la deleción de una copia que no tenía
esas bases. Y no basta con mirar la huella del estructural: un estructural
anula toda variante cuyo registro posible toca su huella (sección 4.1), y
ese registro puede empezar fuera de la huella. Si un corte cae entre la
huella y una de esas variantes, o el descendiente pierde un alelo que su
tramo parental sí lleva, o el escritor se detiene con un defecto interno
(`check_structural`). Además, el escritor funde registros contiguos de una
copia; un corte entre dos loci pegados podría dar una combinación que
ningún parental tenía (sección 7.1).

**La unidad de herencia es el grupo de lo que podría compartir registro**:
los tramos de registro de los loci (los de `locus_spans`, que ya usa el
escritor), el ancla y el tracto de cada microsatélite y las zonas (huella y,
en una dispersa, origen) de los estructurales de las **dos** copias que se
emparejan, unidos cuando se pisan **o se tocan**, de forma transitiva (un
locus que cruza un ancla, un tracto pegado a una deleción, estructurales de
las dos copias que se solapan). El descendiente hereda todo el grupo de una
sola copia parental, **con los alelos tal como estaban en el parental, ya
anulados**, sin volver a anular (sección 4.3, punto 6). Así ningún registro
del descendiente mezcla dos copias parentales.

Queda qué hacer con un entrecruzamiento que cae dentro de un grupo:

| Opción | Consecuencia |
|---|---|
| **(a1) Desplazarlo** al final del grupo | Conserva el número de entrecruzamientos, pero crea un punto caliente artificial en el borde derecho de cada grupo. Inocuo en los grupos cortos (loci compuestos y tractos, de pocas bases) |
| **(a2) Descartarlo** | Acorta el mapa realizado en la fracción de genoma cubierta por grupos heterocigotos. Es lo fiel en las huellas de estructurales: donde las dos copias difieren en estructura no hay secuencia homóloga con que recombinar, y en un heterocigoto de inversión o de deleción grande los gametos con un entrecruzamiento dentro son inviables |
| (b) Prohibir cruzar parentales que difieren en estructura, como la especificación vieja (REQ-CRU-30, REQ-REC-03 y 04) | Impediría justo lo interesante: que un estructural segregue en la descendencia |
| (c) Recombinación dentro de los estructurales (entrecruzamiento desigual, gametos desequilibrados) | Otro proyecto |

**Recomendación: (a2) para los grupos que contienen la huella de un
estructural en que las dos copias difieren, y (a1) para los demás** (loci
compuestos y tractos). Si las dos copias llevan el mismo estructural, se
hereda entero de cualquiera de las dos y no hace falta suprimir nada: el
grupo solo protege lo pequeño de alrededor, con (a1). Los desplazados y los
descartados se cuentan en `scenario.json`, y la guía dice que con
estructurales densos y largos el mapa realizado queda algo más corto que el
pedido.

Dos precisiones más para la especificación:

- **Las duplicaciones insertan lo mismo que en su parental** (sección 4.3,
  punto 6), también si el origen de una duplicación dispersa queda en un
  tramo que viene de la otra copia. Límite que se publica: en ese caso, el
  `ORIGIN` y el chain del descendiente no coinciden con el origen de su
  propio haplotipo.
- **Los microsatélites se heredan con su número de repeticiones**, sin
  mutar (V3-6). El tartamudeo de las lecturas, como siempre.

### V3-6. ¿Hay mutación nueva en las generaciones del cruce?

Cifras para situarlo (estimadas, con tasas de manual): con 10⁻⁸ por base y
generación, en 200 RIL de la F8 **entran** unas 28 mutaciones nuevas por Mb
en toda la población (2 copias × 10⁶ bases × 10⁻⁸ × 7 generaciones × 200
líneas), cada una en una sola línea; como en una RIL cada una acaba fijada o
perdida, se queda más o menos la mitad. En microsatélites, con 10⁻⁴ a 10⁻³
por tracto y generación, 1000 tractos darían del orden de 300 a 3000 alelos
nuevos en las mismas 200 líneas (de nuevo, se pierde aproximadamente la
mitad): en las RIL reales aparecen alelos de microsatélite que no tiene
ningún parental.

| Opción | Consecuencia |
|---|---|
| **(a) No**: los descendientes solo llevan lo de los parentales. Las secciones por individuo (`[private]`, los estructurales de `[structural]`, `[roh]`, la F) actúan solo sobre los individuos de `[[populations]]`, y su resultado se hereda | Lo más sencillo; toda diferencia entre un descendiente y sus parentales es recombinación. Un SNP o un estructural que se quiera ver segregar se pone en un parental, **en sus dos copias** si se quiere que llegue a todas las F1 (V3-4) |
| (b) Aplicar también `[private]` y `[structural]` a los descendientes, como aproximación a lo nuevo | Barato, pero lo nuevo no tendría generación ni se repartiría como una mutación real (en una RIL, fijada o perdida con probabilidad ½) |
| (c) Mutación de verdad en cada generación, con tasas propias (SNP y microsatélites) | Lo correcto; un motor más, con su validación |

**Recomendación: (a) en la 3.0**, y anotar (c) para microsatélites como la
primera ampliación, porque es donde la mutación nueva se ve de verdad.

### V3-7. ¿Qué verdad de procedencia, y en qué formato?

**Propuesta:** un fichero `ancestry.tsv` con una fila por tramo:

```
individual  copy  sequence  start  end  parent  parent_copy
RIL_001     1     chr1      1      412337  P1_1  1
RIL_001     1     chr1      412338 1000000 P2_1  2
```

- Coordenadas **en base 1 y cerradas**, como la lista de `[roh]` (sección
  4 de la guía). *Alternativa:* BED (base 0, semiabierto), que leen
  directamente bedtools y similares; pero rompe el convenio de los ficheros
  de gps.
- El origen es siempre **un parental del cruce y su copia**, también tras
  varias generaciones: en una RIL, cada tramo viene de P1 o de P2, sin
  pasar por las plantas intermedias. Es lo que necesita un genotipador.
- Los tramos de cada copia cubren cada secuencia entera, en orden, sin
  huecos ni solapes.
- Los puntos de recombinación son los bordes entre tramos. Un
  entrecruzamiento entre dos copias del mismo origen no se ve, ni en la
  realidad ni aquí: los sorteados se cuentan aparte en `scenario.json`.

**¿Se escribe la F1?** En la F2, la RIL, el DH y el retrocruce, la F1 es la
planta de la que sale todo, y en la práctica se genotipa. **Recomendación:
sí**, como un individuo más (por ejemplo `RIL_F1`), con su VCF, sus lecturas
y sus tramos. Las demás generaciones intermedias, no.

**Lo que no entra en la 3.0:** un fichero de pedigrí de salida (con diseños
fijos, `scenario.json` ya dice de dónde sale cada población; entraría con el
pedigrí de entrada, V3-2) y una matriz de genotipos en formato de mapeo
(A/H/B por marcador, como la que leen R/qtl o JoinMap), que se deriva de la
tabla de procedencia y del VCF con un guion corto que puede traer la guía.

**Recomendación:** `ancestry.tsv` siempre que haya `[[crosses]]`, en base 1
y cerrado; la F1 escrita; sin pedigrí ni formato A/H/B.

### V3-8. ¿Cuántos individuos y generaciones, a qué coste?

**Lo que se sabe (medido en la versión 2):** el coste de gps lo marcan los
sitios × copias de la verdad y las bases de las lecturas, no la longitud
del genoma ni el número de individuos por separado. El humano de 50 Mb con
5000 individuos y unos 244 000 sitios cuesta 2,3 minutos y 1,7 GB sin
lecturas (V2-ESC-04); 10 Mb con 100 individuos a 30× y 8 hilos, unos 4
minutos y 22 GB de disco (guía, sección 4, `[reference]`).

**Lo que se estima (extrapolado, sin medir):**

| Escenario | Verdad | Lecturas |
|---|---|---|
| F2 de 300, un cromosoma de 100 Mb, parentales que difieren en 1 sitio por kb (unos 100 000 sitios, unas 600 copias) | Del orden de un minuto y menos de 1 GB, por debajo del humano de 50 Mb con 5000 | A 1× la descendencia, 3·10¹⁰ bases de lecturas y unos 22 GB de disco, como el ejemplo de 10 Mb × 100 × 30×. **Sin cifra de tiempo**: ese ejemplo construye 200 copias de 10 Mb, y aquí hay que construir unas 600 copias de 100 Mb (30 veces más bases de haplotipo), lo que no está medido. Los parentales a 30×: 6·10⁹ bases más |
| 200 RIL F8 en 20 secuencias de 100 kb | Segundos | Según cobertura |

Las generaciones no cuestan memoria (solo tramos) y la meiosis no cuesta
tiempo apreciable.

**Cuántos sitios dan unos parentales de la matriz.** Dos líneas puras
sacadas de una población con frecuencia *p* en un sitio difieren en él con
probabilidad 2*p*(1 − *p*). Con un espectro realista casi todos los sitios
son raros y casi ninguno lo lleva alguno de los dos parentales, así que el
«1 sitio por kb» de la tabla no sale de pedir 1 SNP por kb a la matriz. La
guía tiene que explicar cómo calibrarlo (por ejemplo, con un espectro
uniforme de frecuencias intermedias); es materia de la
especificación y de la guía, no una decisión.

**Límites de hoy que tocan:** como mucho 100 000 individuos en el escenario
(`src/config.rs`, línea 2427), que con los descendientes contarían todos; y
una referencia **simulada** de como mucho 10⁸ bases (F1-REF-01, el
requisito de la referencia de la función 1; `src/config.rs`, línea 2420),
un cromosoma de tomate como mucho. Una referencia suministrada
en FASTA no tiene ese tope, solo el aviso de 10 Mb.

**Recomendación:** sin topes ni avisos nuevos; los avisos de hoy (más de
10 Mb, más de 1000 individuos, volumen de lecturas) cuentan también los
descendientes. **Medir antes de especificar** (entrega 25): una F2 de 500
y 200 RIL sobre un cromosoma de 100 Mb, con parentales de la matriz y de un
VCF, verdad sola y con lecturas a 1×.

### V3-9. ¿Dónde se declaran los descendientes y cómo se llaman?

Los descendientes no pueden ser `[[populations]]`: con `[founders]`, cada
`[[populations]]` debe ser un deme del modelo (V2-FUN-03), y sin
fundadores, una población con SNV generados necesita frecuencias. Ninguna
de esas reglas tiene sentido para una F2.

**Recomendación:** se declaran en `[[crosses]]`, con su `id` (que no puede
repetir el de una población ni el de otro cruce) y su `size`. Los
individuos se llaman como hoy los de una población, `<id>_<n>` con ceros a
la izquierda (`RIL_001`); la F1, `<id>_F1`; los parentales purificados de
V3-4, `<id>_A` y `<id>_B`. En el VCF, las lecturas y `scenario.json` van
detrás de los de `[[populations]]`, en el orden de los cruces.

Casos límite que la especificación debe convertir en errores de
configuración, con su prueba:

- un nombre de descendiente que coincide con el de otro individuo (por
  ejemplo, un `individual_ids` que ya se llama `RIL_F1` o `RIL_001`);
- una lista por individuo (estructurales de `[structural] list`, tramos de
  `[roh] list`, cambios por copia de `[snvs] changes`, genotipos de
  `[snvs] genotypes`) que nombra a un descendiente: los descendientes solo
  heredan (V3-6);

Los dos parentales sí pueden ser el mismo individuo (V3-1).

### V3-10. ¿Cobertura propia para la descendencia?

En una población de mapeo por secuenciación, lo normal es parentales a
fondo (20–30×) y descendencia a 0,5–2×. Hoy `[reads]` da una sola cobertura
para todos (`coverage`).

| Opción | Consecuencia |
|---|---|
| **(a) Una clave `coverage` en cada cruce** que sustituye a la de `[reads]` para sus descendientes (y su F1); los demás parámetros de las lecturas, los de `[reads]` | Una clave. Cubre el uso principal (sección 2.1, punto 2) |
| (b) Nada nuevo: dos ejecuciones con la misma semilla, una a 30× sin `[[crosses]]` (para los parentales) y otra a 1× con ella | Sin código, pero exige la invariante de que `[[crosses]]` no cambia los parentales (que conviene de todos modos, V3-12), dos salidas que juntar a mano, y la guía tendría que explicarlo |
| (c) Cobertura por población en general, en `[reads]` | Más general, más claves, y nadie lo ha pedido fuera de los cruces |

**Recomendación: (a).** Es el uso normal en plantas, y la alternativa (b)
es frágil para un agente que atiende a un genetista.

### V3-11. ¿Una secuencia es un cromosoma?

Hoy cada secuencia es independiente: en los fundadores no hay ligamiento
entre secuencias (V2-FUN-04), y en la meiosis propuesta segregan por
separado (sección 5.2). Quien simule veinte ventanas de 100 kb de un mismo
cromosoma las verá segregar como si estuvieran en veinte cromosomas.

| Opción | Consecuencia |
|---|---|
| **(a) Cada secuencia es un cromosoma**, y se dice en la guía | Coherente con la versión 2. Para ligamiento a escala de cromosoma, el cromosoma como una sola secuencia (con FASTA, sin tope) |
| (b) Declarar ventanas de un mismo cromosoma con su posición genética, para que la meiosis las ligue | Más realista con ventanas, pero un concepto nuevo en la referencia y en los fundadores, que seguirían sin ligarlas |

**Recomendación: (a).** Con un aviso en la guía: con secuencias cortas
casi no hay recombinantes (una ventana de 1 Mb a 1 cM/Mb tiene un
entrecruzamiento en uno de cada cien gametos, estimado), y una población de
mapeo pide cromosomas enteros.

### V3-12. ¿Qué reglas de semillas?

**Propuesta:** cada gameto tiene su flujo de azar, con el cruce, el
**número** del descendiente dentro del cruce (no su nombre), la
generación, el parental y la secuencia como componentes, por ejemplo
`("meiosis", ["RIL", "17", "5", "1", "chr1"])`: el gameto del primer
parental del descendiente 17 del cruce `RIL` en la generación 5, en la
secuencia `chr1`. El número y no el nombre, porque el nombre cambia de
ancho con el tamaño: con `size = 999` el descendiente 17 se llama
`RIL_017`, y con `size = 1000`, `RIL_0017` (`src/config.rs`, líneas 2149 a
2151, la misma regla que los individuos de una población). Consecuencias,
que serían pruebas:

- añadir `[[crosses]]` no cambia ningún byte de lo de los parentales (su
  columna del VCF, sus haplotipos y sus lecturas), **siempre que no haya
  salto de índice ni contaminación** (V3-14);
- subir `size` no cambia los tramos ni los alelos de los descendientes que
  ya había, aunque cambie el ancho de sus nombres; la prueba debe cruzar
  esa frontera (de 999 a 1000);
- añadir una secuencia no cambia los tramos de las demás;
- añadir un cruce no cambia los otros;
- mismos bytes con cualquier número de hilos.

**Recomendación:** la propuesta, que es la misma disciplina de la versión 2:
allí cada secuencia y cada individuo tienen sus propias semillas, de modo
que añadir uno no cambia los demás (V2-LOT-02, las semillas de msprime, y
V2-AUT-02, las de la autofecundación).

### V3-13. ¿Qué pasa con `[founders]` y su `.trees`?

Los parentales que vienen de fundadores llevan su genealogía de msprime;
los descendientes no están en ella.

**Recomendación:** el `.trees` sigue siendo el de los fundadores; la guía
dice que no recoge el cruce, como ya dice que no recoge las bases ni el
retoque (V2-SAL-02). Lo que relaciona a los descendientes con los
parentales es `ancestry.tsv`. El juez de identidad de la versión 2
(V2-VAL-01) sigue valiendo para los parentales.

### V3-14. ¿Salto de índice y contaminación con descendientes?

*Decisión nueva, de la revisión adversarial.* Hoy (comprobado en
`src/exchange.rs`):

- el **salto de índice** manda cada pareja, con probabilidad `rate`, a
  **cualquier otro individuo del escenario**, no solo de su población
  (líneas 4 a 6 y 258);
- la **contaminación al azar** reparte dentro de la **población** del
  receptor (líneas 7 a 14);
- el **donante indicado** nombra individuos concretos, de cualquier
  población (líneas 16 a 23).

Cuatro preguntas:

1. **¿A qué población pertenece un descendiente para la contaminación?**
   *Recomendación:* cada cruce es una población, con todo lo que escribe:
   los descendientes, su F1 y sus parentales purificados (V3-4).
2. **¿Puede el donante indicado de un descendiente ser un parental, o el
   receptor un descendiente?** Es un caso real (ADN del parental en la
   muestra de un descendiente). *Recomendación:* sí, en los dos sentidos;
   los nombres se comprueban después de crear los descendientes.
3. **Con salto de índice, añadir un cruce cambia las lecturas de los
   parentales**, porque cambia el número de individuos entre los que se
   salta. *Recomendación:* aceptarlo y decirlo; el invariante de V3-12 se
   limita a «sin salto de índice ni contaminación». (La versión anterior de
   este plan hablaba de «salto entre poblaciones», que no existe.)
4. **Con coberturas distintas** (parentales a 30× y descendencia a 1×,
   V3-10), lo que salta de los parentales pesa mucho más en los ficheros de
   los descendientes que al revés: con la misma tasa, la fracción del
   fichero de un descendiente que viene de un parental es unas 30 veces la
   que sería con coberturas iguales (el parental tiene 30 veces más parejas
   que pueden saltar, y el descendiente, las mismas propias).
   *Recomendación:* dejarlo así, porque es lo que pasa en una carrera real
   con muestras de profundidad muy distinta, y publicarlo en la guía con
   esta cuenta.

---

## 7. Validación

Como siempre, cada prueba se demuestra **fallando** contra su variante
defectuosa (`CLAUDE.md`, sección 4). La meiosis es sencilla y su teoría es
exacta, así que la mayoría de las pruebas comparan con una cifra cerrada.

### 7.1. Identidad (exacta)

- **Alelos y procedencia.** Cada copia de cada descendiente es, tramo a
  tramo, la copia parental que da `ancestry.tsv`. Se compara **por
  secuencia de haplotipo** (la copia reconstruida con `bcftools consensus`
  o el FASTA de haplotipos, contra la de la copia parental en el mismo
  tramo) o por registro, **no por `POS`**: el escritor alinea los registros
  a la izquierda y funde los contiguos que se anulan (sección 4.1), así que
  un alelo puede salir en otra posición o en un registro fundido. Un guion
  propio y corto, no el código de gps. Falla si los tramos y los alelos se
  calculan con flujos distintos, si se desplaza una coordenada o si un
  grupo de herencia de V3-5 mezcla dos copias parentales.
- **Las filas de los parentales no cambian** con la descendencia: su
  columna del VCF es la misma con `[[crosses]]` que sin ella (sin salto de
  índice ni contaminación). *Sospecha del revisor, no reproducida:* un
  registro fundido con un descendiente podría cambiar también cómo se
  escribe un parental; la regla de V3-5 (unir también lo que se toca) lo
  evita, y esta prueba lo comprueba.
- **Tramos bien formados.** Cubren cada secuencia entera, en orden, sin
  huecos ni solapes.
- **Mendel.** Con los parentales y la F1 o el retrocruce en el VCF, el
  plugin de errores mendelianos de bcftools 1.24 (`+mendelian2`) no
  encuentra ninguno. Admite la autofecundación (padre igual a madre) con un
  fichero de pedigrí y la opción `-P`; el orden de las columnas es hijo,
  padre, madre (comprobado por el revisor; repetido por mí el 29/12/2026:
  con su VCF de prueba, el plugin reconoce los tres tríos, dos de ellos de
  autofecundación). Es
  un juez independiente que ya está en las puertas. Que no haya errores no
  está garantizado por construcción: depende de V3-5 (sección 2.1, punto
  7).

### 7.2. Estadísticos contra lo esperado

Con semillas fijas y tasa de falsa alarma declarada (por ejemplo, 10⁻⁴ por
prueba). En lo que sigue, A y B son parentales homocigotos que difieren en
el sitio.

| Prueba | Esperado | Variante defectuosa que debe hacerla fallar |
|---|---|---|
| Segregación F2 | AA:AB:BB = 1:2:1 (χ² con 2 grados de libertad), sobre sitios de secuencias distintas para que sean independientes | El gameto siempre empieza por la misma copia; la F2 por cruce con un parental en vez de autofecundación |
| Segregación BC1 y DH | 1:1 (AA:AB en el retrocruce, AA:BB en el DH), sin heterocigotos en el DH | El DH duplica la copia del parental en vez del gameto |
| Heterocigosis de la RIL | (½)^(g−1) en la F*g*: 3,125 % en la F6, 0,78 % en la F8. Se cuenta por secuencias independientes (una por línea y secuencia), no por sitios, que dentro de una secuencia están ligados | Cruce entre hermanos en vez de autofecundación (la heterocigosis baja más despacio, unos 0,81 por generación); una generación de más o de menos (F7 o F9: 1,56 % o 0,39 % frente a 0,78 %) |
| Número de entrecruzamientos | Poisson con media la longitud en Morgan: media e índice de dispersión 1, en DH (una meiosis por línea, y con parentales homocigotos distintos todos se ven) | Tasa × 2; entrecruzamiento obligatorio colado |
| Posiciones | Uniformes con tasa uniforme; con mapa, la distribución acumulada del mapa (Kolmogorov-Smirnov); un punto caliente concentra los puntos de recombinación | Posiciones uniformes ignorando el mapa |
| Función de mapa | Fracción de recombinantes entre dos marcadores a *d* Morgan, en DH o BC1: r = ½(1 − e^(−2d)) (Haldane). Con marcadores a 50 y 100 cM: 0,316 y 0,432. A 10 cM (0,0906) la prueba no discrimina: harían falta unos 109 000 gametos para separar Haldane de la variante defectuosa; a 50 cM, unos 1000, y a 100 cM, unos 160 (cálculo de potencia con falsa alarma de 10⁻⁴ y potencia del 90 %, comprobado) | El gameto cambia de copia una sola vez aunque haya varios entrecruzamientos (la fracción pasa a ser 1 − e^(−d): 0,393 y 0,632) |
| Expansión del mapa en RIL | Fracción de líneas recombinantes entre dos marcadores: 2r/(1 + 2r) en el límite (Haldane y Waddington, 1931); a 10 cM, 0,153; en la F20, o con la recursión exacta de dos loci para la F*g* | RIL que no lleva los entrecruzamientos de cada generación |
| Independencia entre secuencias | Recombinantes entre sitios de secuencias distintas: ½ | Un solo sorteo de copia inicial para todas las secuencias |
| V3-5 | Ningún borde de tramo cae dentro de un grupo de herencia; con estructurales heterocigotos, los entrecruzamientos de su grupo se descartan y la longitud realizada baja en la fracción cubierta; con un caso **saturado** (estructurales que cubren casi toda la secuencia), casi no queda recombinación y los descartados se cuentan | Sin desplazamiento ni descarte; desplazar en vez de descartar en las huellas (deja la longitud intacta y amontona puntos en el borde) |

### 7.3. Invariantes

- Sin `[[crosses]]`, los mismos bytes que gps 2.0.1 (huella congelada).
- Las de semillas de V3-12.
- La puerta externa del VCF (`bcftools norm --check-ref e` y
  `bcftools consensus` de cada copia) pasa con descendientes, también con
  estructurales y microsatélites heredados.

### 7.4. Juez independiente

- **msprime con un pedigrí fijo.** Está ya en el entorno fijado del
  ayudante (msprime 1.4.5) y simula la recombinación a través de un
  pedigrí dado, con el mismo mapa. Para la RIL y el retrocruce de varias
  generaciones, donde la cifra cerrada es incómoda, se compara la
  distribución del número y la longitud de los tramos de gps con la de
  msprime para el mismo pedigrí (prueba de dos muestras, no identidad: los
  azares son distintos). **Admite la autofecundación**: lo comprobó el
  revisor ejecutándolo (sección 3). Estas pruebas usan el entorno de
  Python del ayudante, que ya es dependencia de las puertas.
- *Alternativas*, que exigen instalar algo: `sim.cross` de R/qtl o
  AlphaSimR (R está instalado, los paquetes no).

### 7.5. Riesgos de error silencioso

Coordenadas desplazadas una base entre el mapa, los tramos y el VCF; tasa
por base confundida con cM/Mb; el factor 1 − F de los fundadores aplicado
también a la meiosis; la copia 1 del descendiente que no viene siempre del
primer parental del cruce; lo insertado por una duplicación recalculado en
el descendiente; un alelo anulado en el parental que reaparece en el
descendiente, o uno que el descendiente pierde por anularlo otra vez; un
grupo de herencia de V3-5 que mezcla dos copias parentales y da en el VCF
una combinación que ningún parental tenía; el flujo de una meiosis
derivado del nombre del descendiente, que cambia con el tamaño (V3-12).

---

## 8. Entregas propuestas

Rama nueva `version-3`, desde `main` (2.0.2). Cada entrega sigue el ciclo
por hito de `CLAUDE.md`: implementador Opus, una revisión adversarial Fable
sobre la entrega entera, correcciones y puerta completa por el agente raíz.
La 25 es de texto y medida: la hace el agente raíz.

| Entrega | Qué trae | Cambia la salida sin `[[crosses]]` | Versión |
|---|---|---|---|
| **25. Medida y especificación** | Medidas de V3-8; especificación de la versión 3 con las decisiones tomadas | No | — |
| **26. Meiosis, F1 y F2** | `[[crosses]]` con `f1` y `f2`; meiosis con tasa uniforme; grupos de herencia de V3-5 para los loci (desplazamiento, a1); tramos y alelos de los descendientes por el escritor de la verdad; `ancestry.tsv`; la F1 escrita; nombres, columnas y casos límite (V3-9); semillas por número (V3-12); `scenario.json`; pruebas de identidad por haplotipo, Mendel, 1:2:1, Poisson e invariantes. Con `[[crosses]]` se rechazan `[microsatellites]`, los estructurales, el salto de índice y la contaminación (hasta la 28 y la 29) | No | 3.0.0-alfa.1 |
| **27. Retrocruce, RIL, DH, mapa y purificación** | `backcross`, `ril` y `dh`; parentales purificados (V3-4, opción c); mapa HapMap con el lector de la versión 2; pruebas de heterocigosis por generación, función de mapa a 50 y 100 cM, expansión del mapa, punto caliente; juez de msprime | No | 3.0.0-alfa.2: **primera versión operativa** |
| **28. Estructurales y microsatélites heredados** | V3-5 entera: grupos con tractos y zonas de estructurales de las dos copias, descarte en las huellas (a2), herencia de lo ya anulado; lo insertado por las duplicaciones, el del parental; el plan de estructurales con duplicaciones de muchas copias; se levantan los rechazos de microsatélites y estructurales; pruebas con un caso saturado y la puerta externa | No | 3.0.0-alfa.3 |
| **28b. Autofecundación por tramos en los fundadores** (añadida por el responsable el 02/01/2027) | `[founders] selfing` con las meiosis de los cruces en vez de igualar secuencias enteras; tramos homocigotos en `scenario.json`; sección 18 de la especificación | **Sí, solo con `selfing` mayor que 0** | 3.0.0-alfa.4 |
| **29. Cierre** | Cobertura de la descendencia (V3-10); salto de índice y contaminación con descendientes (V3-14); guía (sección nueva; ejemplos: F2 y RIL de tomate con parentales de un VCF; Haldane en las herramientas de mapas; cómo calibrar los parentales de la matriz); fila del banco con un cruce; **comparación hacia delante de los fundadores en las pruebas** (añadida por el responsable el 02/01/2027): los alelos del `.trees`, con la forma sorteada de cada uno y las reglas de la especificación, deben dar base a base el FASTA de cada copia, también a densidades altas, donde el juez de la conversión de `tests/founders_identity.rs` no sirve (causas en `TO_DO.md`); revisión de cierre; correcciones | No | **3.0.0** |

**Lo que se deja fuera de la 3.0**, con destino:

| Qué | Destino |
|---|---|
| Fichero de pedigrí como entrada (cualquier diseño, MAGIC incluido) y encadenar cruces | **Versión 4**: familias por pedigrí, típicas en humanos y mejora animal (responsable, 29/12/2026), sobre la misma meiosis (V3-2) |
| RIL por cruce entre hermanos, BC*n*F*m*, intercruce avanzado, F2:3 | Con el pedigrí de entrada, o como diseños nuevos (V3-1) |
| Líneas de introgresión y casi isogénicas | Necesitan selección por generación; sin destino |
| Mutación nueva en las generaciones del cruce, empezando por los microsatélites | Ampliación posible (V3-6) |
| Interferencia, entrecruzamiento obligatorio, mapas por sexo | Ampliación posible (V3-3) |
| Matriz de genotipos A/H/B para programas de mapeo | Guion en la guía (V3-7) |
| Fenotipos, QTL, análisis en mezcla | Sin destino (sección 2.2) |
| Poliploides | Sin destino (sección 2.2) |
| Herencia de orgánulos (una secuencia de cloroplasto se trataría como un cromosoma más) | Límite publicado; sin destino |

---

## 9. Qué necesito del responsable

1. ~~Las catorce decisiones de la sección 6~~: tomadas el 29/12/2026;
   ver la sección 12.
2. Si el estudio de evaluación debe saberlo. Hoy no pide poblaciones
   segregantes: en `/home/ximo/devel/simulator_evaluation` (su `TO_DO.md`,
   `design/` y `design/comprobaciones/peticiones-gps.md`) no hay ninguna
   petición de cruces, mapas genéticos ni pedigríes (búsqueda del
   29/12/2026).
3. ~~La revisión adversarial de este planteamiento~~: hecha el
   29/12/2026; ver la sección 11.
4. Permiso para la entrega 25 (medidas y especificación), que no cambia el
   programa; las medidas, sin otro trabajo pesado en la máquina.

---

## 10. Cuestiones abiertas y diferencias con otros documentos

1. **La revisión por casos de uso cita código que ya no existe.** Su
   sección 8 apoya el motor de cruce en `src/segments.rs:322-390`
   (`SegmentChain`), que era del programa viejo (rama `desarrollo`,
   etiqueta `v0.2.0-alfa-f5`). gps 2.0.1 no tiene ese fichero (comprobado
   el 29/12/2026). No cambia la conclusión: la representación actual, por
   índice de alelo en cada locus, hace el mosaico aún más sencillo
   (sección 4.1). La revisión no es normativa; queda anotado.
2. **La especificación vieja prohibía recombinar parentales con
   estructuras distintas** (REQ-CRU-30, REQ-REC-03 y 04). V3-5 recomienda
   otra cosa: dejar que crucen, transmitir los estructurales enteros y
   descartar solo los entrecruzamientos que caen dentro de una huella en
   que las dos copias difieren. El documento está archivado y no es
   autoridad.
3. **La especificación vieja pedía al menos un entrecruzamiento por
   bivalente** (REQ-REC-09). V3-3 recomienda no hacerlo mientras las
   secuencias de gps sean casi siempre ventanas. Mismo caso: archivado.
4. **La guía dice que gps no hace «cruces, pedigríes»** (`uso/GUIA.md`,
   sección 1). Es cierto hoy; cambiará en la entrega 29.
5. **Escala de los fundadores del tomate frente a la escala de una
   población de mapeo.** Una población de mapeo útil pide cromosomas
   enteros (decenas de Mb), y con el modelo del tomate msprime no simula
   más de unos pocos Mb de una pieza en un tiempo razonable (V2-ESC-01: 10
   Mb, unos 15 minutos; 50 Mb, unas 10 horas extrapoladas). Con el tomate,
   los parentales de cromosoma entero tendrán que venir de la matriz o de
   un VCF real. No es una contradicción entre documentos, pero condiciona
   qué ejemplo de la guía tiene sentido.
6. **El caso 5 proponía solo tasa uniforme** («sin mapas ni grafos
   declarativos»). V3-3 añade el mapa porque el lector ya existe desde la
   versión 2; si el responsable prefiere el mínimo estricto, el mapa pasa a
   la entrega 29 sin cambiar nada más.

---

## 11. Revisión adversarial del plan (29/12/2026)

Fable 5.2, esfuerzo alto, sobre la primera versión de este documento:
**0 graves, 7 medios y 12 menores.** Cada hallazgo se comprobó contra el
código antes de aplicarlo; se aplicaron todos.

**Medios:**

- **M1. La unidad indivisible no podía ser solo la huella del
  estructural.** Un estructural anula todo lo que su registro posible toca,
  también fuera de la huella, y un corte en medio haría perder un alelo o
  detendría el escritor (comprobado en `src/structural.rs` y
  `src/vcf.rs`). *Hecho:* V3-5 define el **grupo de herencia** (lo que
  podría compartir registro, unido de forma transitiva, con las zonas de
  las dos copias), los descendientes heredan lo ya anulado sin volver a
  anular, y la sección 4.3 lista lo que hoy supone que un estructural es
  de una sola copia.
- **M2. V3-5 se contradecía:** desplazar un corte no acorta el mapa, crea
  un punto caliente en el borde. *Hecho:* dos opciones, (a1) desplazar y
  (a2) descartar; recomendación (a2) en las huellas de estructurales en
  que las copias difieren y (a1) en loci y tractos; si las dos copias
  llevan el mismo estructural, no se suprime nada.
- **M3. Ninguna fuente da una línea pura en todo:** las privadas y los
  estructurales de `[structural]` son de una copia, y el retoque de la
  autofecundación solo iguala los alelos de msprime (comprobado en
  `src/private.rs`, `src/structural.rs` e `src/inbreeding.rs`). *Hecho:*
  V3-4 lo dice con sus consecuencias y tres salidas, y recomienda la
  purificación por doble haploide como opción del cruce (antes aplazada);
  corregidos V3-1 y V3-6.
- **M4. Faltaba decidir el salto de índice y la contaminación con
  descendientes** (comprobado en `src/exchange.rs`: el salto va a todo el
  escenario; la contaminación, dentro de la población). *Hecho:* decisión
  nueva V3-14; el invariante de V3-12 se limita a «sin salto ni
  contaminación».
- **M5. Dos pruebas no podían fallar o les faltaba la variante:** la
  función de mapa a 10 cM necesita unos 109 000 gametos (recalculado:
  108 631). *Hecho:* marcadores a 50 y 100 cM con la variante «cambia de
  copia una sola vez»; en la RIL, la variante de una generación de más o
  de menos y el recuento por secuencias independientes.
- **M6. «Subir `size` no cambia los que ya había» era falso**, porque el
  ancho del nombre depende del tamaño (`src/config.rs`, líneas 2149 a
  2151). *Hecho:* el flujo sale del número del descendiente, no del
  nombre; la prueba cruza la frontera de cifras; ejemplo corregido.
- **M7. Sospecha, no reproducida: la ausencia de errores mendelianos y la
  identidad no estaban garantizadas**, porque el escritor alinea y funde
  registros vecinos. *Hecho:* la regla de M1 (unir también lo que se toca)
  lo evita; la prueba de identidad compara por haplotipo o registro, no
  por `POS`, y otra comprueba que las filas de los parentales no cambian;
  `+mendelian2` con autofecundación, comprobado (sección 7.1).

**Menores:**

1. La razón contra la interferencia no valía en cromosomas enteros.
   *Hecho:* razón verdadera (sencillez, Haldane en los genotipadores),
   cifras de 1,2 Morgan y aviso de usar Haldane y no Kosambi.
2. «Un sitio en que no difieren los parentales no sale» era inexacto.
   *Hecho:* «un alelo que no lleva ningún individuo».
3. «Las lecturas no cambian» y «no hace falta Python» exageraban.
   *Hecho:* precisado en 1, 5.4 y 5.6.
4. Faltaban el chain y el `ORIGIN` de las dispersas heredadas. *Hecho:*
   en 4.3 y V3-5, como límite publicado.
5. La cifra de tiempo de la F2 sobre 100 Mb solo contaba bases de
   lecturas. *Hecho:* quitada, con la razón.
6. Una secuencia de L bases tiene L − 1 sitios de corte. *Hecho:* 5.2.
7. Faltaba fijar BC1 y la heterocigosis del BC*n*. *Hecho:* V3-1.
8. Casos límite (mismo parental dos veces, nombres que chocan, listas que
   nombran descendientes). *Hecho:* V3-1 y V3-9.
9. Dos líneas puras de la matriz difieren en 2*p*(1 − *p*) de los sitios.
   *Hecho:* V3-8, como materia de la guía.
10. Herramientas: SeqBreed y SLiM; el pedigrí fijo de msprime admite la
    autofecundación (ejecutado por el revisor; yo no lo he repetido, el
    entorno no tenía red). *Hecho:* sección 3 y 7.4.
11. Códigos sin explicar y V3-3 con cuatro preguntas y una sola
    recomendación. *Hecho:* explicados; V3-3 partida en V3-3a a V3-3d.
12. Las 28 mutaciones por Mb son las que entran; en una RIL se pierde la
    mitad. *Hecho:* V3-6.

---

## 12. Decisiones del responsable (29/12/2026)

Tomadas una a una el 29/12/2026, todas en la recomendación de la sección 6
tal como quedó tras la revisión adversarial:

| Decisión | Lo decidido |
|---|---|
| V3-1. Diseños | (a): F1, F2, retrocruce BC*n* (BC1 por omisión), RIL por descendencia de una sola semilla y doble haploide, con las tres precisiones (una sola planta F1 por cruce; el mismo parental dos veces se admite; linajes independientes). Los demás diseños, más adelante |
| V3-2. Descripción | (a): un esquema fijo por diseño en la lista `[[crosses]]`, sin encadenar cruces; por dentro, una sucesión de gametos |
| V3-3. Meiosis | Sin interferencia (a), sin entrecruzamiento obligatorio (b), tasa uniforme o mapa HapMap con claves propias de cada cruce (c), un solo mapa para los dos sexos (d) |
| V3-4. Parentales | Cualquier individuo de `[[populations]]`, solo diploides, sin exigir homocigosis; la purificación por doble haploide (`inbred_parents`), opción de cada cruce **desactivada por omisión** |
| V3-5. Unidad de herencia | El grupo de lo que podría compartir registro, heredado de una sola copia y ya anulado; el entrecruzamiento se descarta en las huellas de estructurales en que las dos copias difieren (a2) y se desplaza al borde en loci compuestos y tractos (a1); con las dos precisiones (duplicaciones y microsatélites) |
| V3-6. Mutación nueva | (a): ninguna en la 3.0; la de microsatélites, primera ampliación |
| V3-7. Procedencia | `ancestry.tsv` en base 1 y cerrado, siempre que haya `[[crosses]]`; la F1 escrita; sin pedigrí de salida ni formato A/H/B |
| V3-8. Escala | Sin topes ni avisos nuevos; medir en la entrega 25 antes de especificar |
| V3-9. Nombres | Los descendientes se declaran en el cruce (`<id>_<n>`, `<id>_F1`, `<id>_A` y `<id>_B`), detrás de los demás individuos; los casos límite, errores de configuración |
| V3-10. Cobertura | (a): una clave `coverage` en cada cruce, para sus descendientes y su F1 |
| V3-11. Secuencias | (a): cada secuencia es un cromosoma independiente, con el aviso en la guía |
| V3-12. Semillas | Un flujo de azar por gameto a partir del número del descendiente, con las garantías de la sección 6 como pruebas |
| V3-13. `.trees` | El de los fundadores, sin el cruce; la guía lo dice |
| V3-14. Salto y contaminación | Las cuatro recomendaciones: cada cruce es una población para la contaminación; el donante indicado puede ser parental o descendiente; con salto de índice, añadir un cruce puede cambiar las lecturas de los parentales; el peso del salto con coberturas distintas se deja como es y se explica |

**Indicaciones del responsable** que la especificación y la guía deben
recoger:

- **La guía avisa** de que ninguna fuente da por sí sola un parental
  homocigoto en todo (las variantes privadas y los estructurales van por
  copia, y en los fundadores el retoque no iguala todas las secuencias), y
  de que la purificación por doble haploide genera parentales puros cuando
  hay estructurales (V3-4).
- **El objetivo son las secuencias generadas, no simular mapas genéticos**
  (a propósito de V3-11). La validación sigue midiendo la recombinación,
  porque es como se comprueba que los tramos salen bien; pero el aviso de
  la guía sobre configurar las herramientas de mapas con Haldane queda como
  una nota breve, no como un apartado.

**Hoja de ruta:** la versión 4 serán las familias por pedigrí, típicas en
humanos y mejora animal; entra por el pedigrí de entrada que V3-2 deja
preparado.

