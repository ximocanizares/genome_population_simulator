# Propuesta: fundadores por coalescente con recombinación 0.1

- **Fecha:** 5 de noviembre de 2026.
- **Estado:** propuesta para discutir punto a punto. **No es normativa**: no
  modifica la especificación, la hoja de ruta, las decisiones técnicas ni el
  plan de ninguna fase. Nada de lo que aquí se recomienda está decidido.
- **Origen:** conversación con el responsable del 5 de noviembre de 2026.
- **Documentos afectados si se aprueba:** `especificaciones-0.1.md`,
  `hoja-de-ruta-0.1.md`, `decisiones-tecnicas-0.1.md` (una decisión nueva y
  una nota en DTC-089), `registro-ampliaciones-futuras-0.1.md` y un plan de
  implementación propio.

---

## 1. Lo esencial en una página

**El problema.** La población fundadora de hoy (F5) se construye por bloques de
LD. Cada bloque tiene un catálogo de pocos haplotipos ajustados para cumplir
unas frecuencias y una curva de `r²` por distancia, y cada copia cromosómica de
cada fundador recibe, bloque a bloque y por separado, un haplotipo entero del
catálogo. No hay recombinación: no aparecen haplotipos nuevos, los límites de
los bloques son fijos e iguales en todas las poblaciones, el LD cae a cero de
golpe en el borde del bloque y las subpoblaciones no comparten ancestros.

**Por qué no basta con la evolución prevista.** La evolución hacia delante de
F7 y los cruces de F8 sirven para poblaciones segregantes y para historia
reciente, de pocos ciclos. El LD de una población natural es el equilibrio
entre deriva, mutación y recombinación a lo largo de un tiempo del orden de
`4·Ne` generaciones o más, y la evolución hacia delante tendría que simular a
toda la población en cada una de ellas.

**La propuesta.** Añadir un **segundo modo de crear la población fundadora**,
por **coalescente con recombinación**: se generan hacia atrás en el tiempo las
genealogías de las copias muestreadas a lo largo de cada cromosoma, se colocan
mutaciones sobre ellas y las copias resultantes se agrupan en individuos. El LD,
los haplotipos, los bloques y la diferenciación entre subpoblaciones **salen
de la historia simulada**, no se imponen. El modo de bloques actual se
conserva.

**Lo que cambia de enfoque.** En el modo coalescente el usuario ya no fija las
frecuencias ni la curva `r²(d)`: fija parámetros biológicos —tamaño efectivo,
tasa de mutación, tasa de recombinación, historia demográfica— y el LD es su
consecuencia.

**Choque con la norma vigente.** REQ-EVO-74, ACE-89, ACE-117 y DTC-089 prohíben
expresamente recombinación, mosaicos y genealogía en los fundadores, y la hoja
de ruta y DTPD-111 reservan toda recombinación a F7.1. Aprobar esta propuesta
exige una decisión del responsable y una decisión técnica nueva.

**Decisiones a discutir:** doce, en la sección 7. Las cinco que más cambian el
trabajo son el lugar en la hoja de ruta (D2), el algoritmo (D3), el alcance
demográfico de la primera entrega (D4), qué se publica (D9) y cómo se acotan
los recursos (D10).

**Planificación:** la sección 9 evalúa una secuencia de siete entregas con una
medición previa. No es todavía un plan ejecutable: falta cerrar las decisiones
y escribir la especificación y la decisión técnica.

---

## 2. El problema, con más detalle

### 2.1. Qué hace hoy el modelo de bloques

Lo describe DTC-089 y lo implementan `src/f5_layout.rs` (posición de los
bloques), `src/f5_marginals.rs` (frecuencia objetivo de cada sitio),
`src/f5_haplotypes.rs` y `src/f5_search.rs` (catálogo de haplotipos y ajuste
del LD) y `src/f5_founders.rs` (asignación a los fundadores).

1. Los bloques se colocan una vez y son comunes a todas las subpoblaciones.
2. Para cada subpoblación y bloque se construye un catálogo de `H` haplotipos
   —como mucho 4096— con sus pesos, y una búsqueda local ajusta sus alelos
   hasta que la media de `r²` por tramo de distancia cae dentro de la
   tolerancia del perfil y los signos de `D` son los pedidos.
3. Cada copia de cada fundador recibe en cada bloque una fila entera del
   catálogo. Los sorteos de bloques distintos usan flujos aleatorios distintos
   y son independientes (`sample_probabilistic_unit`, en
   `src/f5_founders.rs`).
4. La consanguinidad `F` decide, también bloque a bloque, si la segunda copia
   repite la fila de la primera.

### 2.2. Qué no puede dar ese modelo

| Rasgo de una población real | Modelo de bloques |
|---|---|
| Haplotipos recombinantes, distintos de un individuo a otro | Solo los `H` del catálogo, copiados enteros |
| Decaimiento continuo del LD con la distancia | Impuesto a mano dentro del bloque; corte a cero entre bloques |
| Límites de bloque difusos y distintos por población | Fijos e idénticos en todas |
| Subpoblaciones con ancestros comunes y diferenciación graduada | Catálogos independientes, sin historia común |
| Homocigosis por consanguinidad en tramos largos | Repartida al azar, bloque a bloque |
| Espectro de frecuencias coherente con la demografía | Sorteado de un espectro declarado |

El decaimiento del LD dentro del bloque no es un defecto del modelo: el perfil
lo fija por tramos de distancia y la búsqueda lo cumple. Lo que falta es la
**historia** que lo produce en la naturaleza.

### 2.3. Por qué la evolución hacia delante no lo resuelve

Son tres cifras, todas de libro de texto y ninguna medida en este proyecto:

- **Profundidad de la genealogía.** En una población diploide de tamaño
  efectivo `Ne`, el tiempo esperado hasta el ancestro común más reciente de
  una muestra de `n` copias es `4·Ne·(1 − 1/n)` generaciones. Con
  `Ne = 10 000` son unas 40 000 generaciones.
- **Calentamiento habitual.** La regla práctica de los simuladores hacia
  delante es partir de una población arbitraria y dejar correr unas `10·Ne`
  generaciones antes de muestrear.
- **Coste.** Cada una de esas generaciones exige simular a **toda** la
  población, no solo a los individuos que luego se muestrean.

El coalescente solo sigue los linajes de la muestra, y su coste no depende de
cuántas generaciones dure la historia. Por eso los simuladores actuales
combinan los dos: coalescente para la historia larga y neutral, evolución hacia
delante para la reciente, con selección o con pedigrí (en SLiM y msprime a esa
unión se la llama *recapitation*).

La evolución de F7 y los cruces de F8 **no se ponen en duda**: siguen siendo la
herramienta correcta para pocos ciclos. Lo que les falta es un punto de partida
con el LD de una población real.

---

## 3. Hechos comprobados en el repositorio

### 3.1. La norma prohíbe hoy lo que se propone

- **REQ-EVO-74** (`especificaciones-0.1.md`): «F5 no admite panel externo, SV,
  recombinación, mosaicos, genealogía ni continuidad de donante entre
  bloques. F6 incorpora SV y F7.1 la primera meiosis».
- **ACE-89** (criterio de aceptación del LD fundador): los bloques
  «permanecen intactos hasta la primera meiosis de F7.1».
- **ACE-117** (criterio de aceptación de F5): el lector independiente «no
  acepta panel externo, SV, repeticiones, mosaicos ni recombinación F5».
- **DTC-089**, primer párrafo: F5 «rechaza paneles, haplotipos suministrados
  […] mosaicos, recombinación, mapas, genealogía».
- **DTPD-111** (decisión pendiente sobre mapas y meiosis): F7.1 diseñará «un
  motor meiótico propio» que «no introduce recombinación fundadora».
- **Plan de F6**, §1: «la recombinación fundadora se retiró íntegramente el 31
  de agosto de 2026 […] Meiosis, mosaicos y recombinación son propiedad
  exclusiva de F7.1».

### 3.2. Por qué se retiró la recombinación fundadora

El registro histórico `docs/chat-generacion-automatica-bloques-ld-2026-08-13.md`
enumera lo retirado —«recombinación, fuentes primarias/secundarias y segmentos
fundadores», el panel externo de DTC-055 y la dependencia de F5 respecto de
mapas— pero **no da un motivo técnico** contra la recombinación como tal. Lo
retirado era una construcción distinta de la que aquí se propone: mosaicos de
segmentos tomados de un **panel externo**. Por lo que consta, el motivo fue
separar F5 de los paneles y de los mapas de F7.1, no un defecto del
coalescente. Conviene que el responsable confirme que no hubo otro.

### 3.3. La recombinación de F7 ya tiene requisitos

- **REQ-CONF-46 a REQ-CONF-48:** toda la ejecución usa **un solo modo**: una
  tasa uniforme en cM/Mb o un mapa completo con posición física y genética
  acumulada en cM, ligado a su referencia estructural.
- **REQ-REC-01, REQ-REC-02 y REQ-REC-09:** sin interferencia, número de
  entrecruzamientos de Poisson según la longitud genética, posiciones según la
  tasa o el mapa.
- **DTPD-111** sigue pendiente: el formato del mapa, la interpolación y la
  generación de puntos no están decididos.

Un coalescente con recombinación necesita exactamente la misma información.
Si se aprueba, **la tasa y el mapa deberían ser los mismos** para los
fundadores y para la meiosis de F7.1, de modo que la historia antigua y la
reciente usen la misma recombinación.

### 3.4. Azar y aritmética reproducibles

- El proyecto exige resultados idénticos bit a bit a partir de la semilla, con
  un ChaCha12 propio por decisión (`src/randomness.rs`) y la aritmética `f64`
  de DTC-049 (sumas de Neumaier, sin FMA).
- Los logaritmos y exponenciales ya se calculan con `libm` fijado a la versión
  0.2.16 (`Cargo.toml`), no con las funciones de la plataforma: lo usan el
  muestreador de Poisson y el log-uniforme. Un tiempo de espera exponencial
  —`−ln(U)/λ`, la pieza básica del coalescente— cabe en esa disciplina sin
  nada nuevo salvo declarar la primitiva.
- **Precedente de recuentos aleatorios:** DTC-089 y el diseño de bibliotecas
  PCR (§2.6) **pinzan** los recuentos en vez de rechazarlos con reintentos,
  porque el rechazo no tiene cota. Una genealogía no se puede pinzar: el número
  de sucesos de recombinación lo decide la propia historia. La sección 7, D10,
  trata esta diferencia.

### 3.5. Qué publica hoy una ejecución F5

Una ejecución F5 publica siete TSV y la proyección fundadora `truth.jsonl` v2
(hoja de ruta, F5.4). **No he encontrado** ningún camino por el que los
fundadores F5 lleguen al VCF o a las lecturas: ni `src/f5_publication.rs` ni
`src/vcf_publication.rs` se refieren el uno al otro. Hay que confirmarlo antes
de decidir D9, porque si es así un modo coalescente que solo imitara a F5
tampoco daría VCF ni lecturas.

### 3.6. La matriz poblacional de F2 no puede transportar el LD

La otra fuente poblacional, la matriz `population_snvs.tsv` de DTC-052 y
DTC-054, guarda **frecuencias** por locus, y los genotipos se sortean con loci
«marginalmente independientes». Escribir la salida del coalescente en esa
matriz perdería todo el LD. No sirve como atajo de integración.

### 3.7. Obligaciones de cierre que también afectan

- **Paridad Marimo** (hoja de ruta, §2, principio 9, y §7): ninguna opción
  configurable cierra sin su control en la aplicación y la equivalencia
  aplicación → TOML → configuración efectiva.
- **Evolución estadística** (hoja de ruta, F7, evidencia de cierre): los casos
  estadísticos comparan esperado y realizado «sin usar una realización
  aleatoria para aceptar o rechazar la ejecución». La validación estadística
  del coalescente es de **pruebas**, no de cada ejecución.

---

## 4. El modelo biológico, en llano

### 4.1. Qué simula el coalescente

Se parte de las copias cromosómicas de la muestra y se va **hacia atrás en el
tiempo**. Mientras se retrocede ocurren tres tipos de suceso:

- **Coalescencia:** dos linajes encuentran su ancestro común. Cuanto menor es
  el tamaño efectivo, antes ocurre.
- **Recombinación:** un linaje se parte en dos ancestros, uno para cada lado
  del punto de corte. A partir de ahí, la parte izquierda y la derecha del
  cromosoma tienen historias distintas.
- **Migración** (con varias subpoblaciones): un linaje pasa a la subpoblación
  de origen.

El resultado es una **sucesión de árboles genealógicos** a lo largo del
cromosoma, que cambia en cada punto de recombinación. Los árboles de sitios
cercanos se parecen mucho; los de sitios lejanos, poco.

Las **mutaciones** se colocan después sobre las ramas, en proporción a su
longitud en generaciones. Una mutación en una rama la llevan todas las copias
que descienden de ella. Eso da los SNP y, de paso, la fase.

### 4.2. Por qué el LD sale solo

Dos SNP cercanos suelen estar en el mismo árbol o en árboles casi iguales, así
que las copias que llevan uno tienden a llevar el otro: LD alto. Al alejarse, los
árboles difieren y el LD decae de forma gradual. Si la recombinación se
concentra en puntos calientes —con un mapa genético—, entre ellos aparecen
bloques. Y cada individuo es un mosaico diferente, porque cada copia tiene su
propio camino por la sucesión de árboles.

### 4.3. Los parámetros

Para una población diploide de tamaño efectivo `Ne`:

- `θ = 4·Ne·μ`: diversidad esperada por base, con `μ` la tasa de mutación por
  base y generación.
- `ρ = 4·Ne·r`: recombinación escalada, con `r` la probabilidad de
  entrecruzamiento por base y generación. Una tasa de 1 cM/Mb equivale a
  `r ≈ 10⁻⁸`.

Lo que gobierna el LD es `ρ` multiplicado por la distancia. Un mismo LD puede
salir de una población grande con poca recombinación o de una pequeña con
mucha. Para otras ploidías los factores cambian (D7).

### 4.4. Cifras de referencia para comprobar

Son resultados clásicos del coalescente neutral y sirven para escribir pruebas:

- **Sitios segregantes** (Watterson, 1975): en una muestra de `n` copias,
  `E[S] = θ·L·Σ_{i=1}^{n−1} 1/i`, con `L` la longitud en bases.
- **Espectro de frecuencias** (Fu, 1995): el número esperado de sitios cuyo
  alelo derivado está en `i` copias es `θ·L/i`.
- **LD de equilibrio** (Ohta y Kimura, 1971): `σ²_d = (10 + ρ_d)/(22 + 13·ρ_d + ρ_d²)`,
  con `ρ_d = 4·Ne·c` para una pareja de sitios separados por una fracción de
  recombinación `c`. Ojo: `σ²_d` es un **cociente de esperanzas**, no la media
  de `r²`, y en muestras finitas se aparta de ella. Sirve como orientación;
  la comparación fina debe hacerse contra msprime (D11).
- **Profundidad:** `E[T_MRCA] = 4·Ne·(1 − 1/n)` generaciones en diploides.

---

## 5. Qué conserva y qué cambia respecto del modelo de bloques

| Aspecto | Modo de bloques (actual) | Modo coalescente (propuesto) |
|---|---|---|
| Qué fija el usuario | Frecuencias, `H`, pesos, curva `r²(d)`, longitudes de bloque | `Ne`, `μ`, tasa o mapa de recombinación, demografía |
| De dónde sale el LD | Ajuste de una matriz | Historia simulada |
| Haplotipos por región | `H` como mucho | Tantos como copias muestreadas |
| LD entre regiones | Cero entre bloques | Continuo a lo largo del cromosoma; cero entre cromosomas |
| Subpoblaciones | Independientes | Emparentadas según la demografía |
| Control exacto del resultado | Alto (tolerancias) | Ninguno: es aleatorio alrededor de su esperanza |
| Coste | Acotado antes de sortear | Aleatorio; acotable con un tope (D10) |
| Utilidad principal | Escenarios sintéticos controlados, fundadores para cruces | Poblaciones con LD realista para probar herramientas |

Los dos modos son excluyentes en una misma ejecución y conviven en el
programa (D1).

---

## 6. Flujo propuesto

1. **Configuración.** El escenario elige el modo coalescente y declara
   subpoblaciones, tamaños, número de individuos muestreados, ploidía, tasas y
   demografía. El preflight valida todo antes de sortear.
2. **Genealogía por secuencia.** Para cada cromosoma o *scaffold* de la
   referencia, una genealogía independiente con su propia subsemilla.
   Cromosomas distintos no comparten historia: entre ellos no hay LD.
3. **Mutaciones.** Se colocan sobre las ramas, solo en posiciones A/C/G/T
   fuera de máscara. El alelo de referencia es la base de la referencia.
4. **Copias e individuos.** Cada copia muestreada recibe los alelos derivados
   de su linaje; las copias se agrupan en individuos (D7).
5. **Publicación.** Verdad fundadora y, según D9, VCF, genealogía y lecturas.
6. **Después**, opcionalmente, F7 y F8 siguen hacia delante a partir de estos
   fundadores (D12).

Ejemplo **ilustrativo, no decidido**, de cómo podría declararse:

```toml
[founders]
mode = "coalescent"

[founders.coalescent]
mutation_rate_per_base = 1.0e-8
recombination = { uniform_cm_per_mb = 1.0 }   # mismo modo único de REQ-CONF-46

[[founders.coalescent.populations]]
id = "POP1"
effective_size = 10000
sampled_individuals = 50
```

---

## 7. Decisiones a discutir

Cada decisión trae opciones, una recomendación y su motivo. **Ninguna está
tomada.**

### D1. ¿Segundo modo o sustitución del modelo de bloques?

| Opción | Consecuencia |
|---|---|
| **(a) Segundo modo, excluyente por ejecución** | El modelo de bloques y sus jueces quedan intactos; los dos conviven |
| (b) Sustituir el modelo de bloques | Se pierde la capacidad de fijar frecuencias y `r²` a mano; se retira mucho código ya verificado |

**Recomendación: (a).** El modelo de bloques sigue siendo útil para escenarios
controlados y para fundadores de cruces, y está cerrado y verificado. No hay
motivo para tirarlo.

### D2. ¿Dónde entra en la hoja de ruta?

| Opción | A favor | En contra |
|---|---|---|
| **(a) Reapertura acotada de F5**, como se hizo con los *indels* el 03/11/2026 | Los fundadores son de F5; no depende de F6 ni de F7, que están lejos | Reabre una fase cerrada otra vez |
| (b) Hito previo a la meiosis, dentro de F7 | Comparte con F7.1 la tasa, el mapa y `Ne` | F7 depende de F6, cuyo plan está bloqueado por decisiones pendientes: llegaría muy tarde |
| (c) Fase propia entre F6 y F7 | Contrato limpio | Hereda la dependencia de F6 |

**Recomendación: (a)**, **después de cerrar el plan de *indels*
poblacionales en curso**, sin intercalarlo. La tasa uniforme no necesita
DTPD-111; el mapa genético se añadiría cuando DTPD-111 se cierre, y
serviría a la vez a los fundadores y a la meiosis.

### D3. ¿Qué algoritmo?

| Opción | Cómo funciona | A favor | En contra |
|---|---|---|---|
| **(a) Coalescente exacto con recombinación** (algoritmo de Hudson, en la forma eficiente de Kelleher y colaboradores, 2016) | Hacia atrás en el tiempo; cada linaje guarda los tramos del cromosoma de los que aún es ancestro | Exacto: no hay aproximación que declarar. La demografía (migración, divisiones, cambios de tamaño) entra de forma natural en el mismo bucle de sucesos | El coste crece más deprisa que linealmente con la longitud del cromosoma |
| (b) Aproximación secuencial SMC′ (Marjoram y Wall, 2006) | Recorre el cromosoma de izquierda a derecha modificando un árbol en cada punto de recombinación | Coste lineal con la longitud; memoria acotada al tamaño de un árbol | Es una aproximación; con varias subpoblaciones y migración el reacoplamiento del linaje se complica bastante |
| (c) Wright-Fisher discreto hacia atrás | Generación a generación | Exacto también para muestras grandes respecto de `Ne` | Mucho más lento; solo necesario en casos extremos |

**Recomendación: (a)**, con una salvedad: **medir antes** (entrega 0 de la
sección 9). msprime implementa (a) y (b) con los mismos parámetros, de modo que
el coste de ambos sobre los casos que interesan puede medirse sin escribir una
línea de Rust. Si (a) resultara inasumible en esos casos, se pasaría a (b).

En la conversación del 5 de noviembre recomendé (b). Lo cambio por (a) al
pesar que el objetivo declarado son poblaciones reales con subpoblaciones, y
que en (b) es precisamente la demografía lo que más complica el algoritmo.

### D4. ¿Qué demografía en la primera entrega?

Propuesta escalonada:

1. Una población de tamaño constante.
2. Varias subpoblaciones con tiempos de división y una matriz de migración
   constante.
3. Cambios de tamaño por épocas: cuellos de botella y crecimiento
   exponencial.

**Recomendación:** entregar 1 y 2 juntas como mínimo útil, porque sin
subpoblaciones emparentadas no se corrige uno de los defectos señalados (§2.2).
La 3 en una entrega posterior.

### D5. ¿Tasa uniforme o mapa genético?

REQ-CONF-46 ya obliga a elegir uno solo de los dos por ejecución.

**Recomendación:** primera entrega solo con **tasa uniforme**, que no depende
de DTPD-111; el mapa genético cuando DTPD-111 fije su formato, **el mismo**
para fundadores y meiosis. Sin mapa no habrá puntos calientes, y los bloques
serán menos marcados que en datos reales: debe declararse.

### D6. ¿Qué modelo de mutación?

| Opción | Consecuencia |
|---|---|
| **(a) Genoma discreto con Jukes–Cantor** (la base mutada cambia a una de las otras tres con igual probabilidad) | Una posición puede mutar más de una vez: aparecen sitios multialélicos y retromutaciones, como en los datos reales. Es el modelo por defecto de msprime 1.x, lo que simplifica el juez |
| (b) Sitios infinitos | Cada mutación cae en una posición nueva; hay que proyectarlas sobre bases discretas, y las colisiones se resuelven con una regla arbitraria |
| (c) Discreto, pero solo bialélico (se descarta la segunda mutación de una posición) | Sencillo, pero introduce un sesgo y aleja el juez de msprime |

En los tres casos las posiciones con `N` o enmascaradas tienen tasa cero.

**Recomendación: (a)**, **si** la verdad y el VCF admiten ya loci SNP
multialélicos en individuos. Hay que comprobarlo: DTC-054 aplaza la
multialelia **aleatoria** de la matriz (DTF-039), pero la publicación VCF tiene
agrupación multialélica. Si no la admiten, (c) como paso provisional, declarado
como sesgo.

Sin *indels* ni microsatélites en la primera versión.

### D7. ¿Cómo se forman los individuos, y qué pasa con la ploidía y con `F`?

- **Agrupación:** cada individuo recibe `P` copias muestreadas de su
  subpoblación, agrupadas en orden. Como las copias son intercambiables en el
  coalescente, eso equivale a apareamiento al azar (equilibrio de
  Hardy-Weinberg).
- **Ploidía:** con `P = 2` las fórmulas son las de §4.3. Para poliploides la
  escala de tiempo depende de `P·Ne` copias; DTC-089 ya separa diploides de
  poliploides para `F`, y aquí convendría lo mismo.
- **Consanguinidad `F` y autofecundación:** el coalescente puro no la
  produce. Para especies autógamas, como el tomate, existe una teoría propia
  (Nordborg y Donnelly, 1997): la autofecundación reduce el tamaño efectivo y
  hace que las dos copias de un individuo coalezcan pronto.

**Recomendación:** primera versión diploide y poliploide sin `F`, rechazando
un `F` declarado en este modo. Autofecundación como ampliación futura con
registro propio, que probablemente interese pronto por el tipo de especie.

### D8. ¿Varias secuencias?

Cada cromosoma o *scaffold* con su genealogía independiente y su subsemilla.
Equivale a fracción de recombinación 0,5 entre cromosomas.

**Recomendación:** así, sin opción. Los *scaffolds* cortos no necesitan regla
especial: con una tasa uniforme recombinan poco por sí solos.

### D9. ¿Qué se publica?

| Pieza | Opciones | Recomendación |
|---|---|---|
| Verdad fundadora | Obligatoria | `truth.jsonl` con las copias y sus variantes, como hoy |
| VCF y lecturas | (a) no, como F5 hoy (§3.5); (b) sí, conectando los fundadores al recorrido general | **(b)**: el objetivo declarado es probar herramientas con datos realistas, y eso exige VCF y lecturas. Pero puede ser una entrega propia, y quizá deba servir también al modelo de bloques |
| Genealogía | (a) no se publica; (b) resumen; (c) tablas de nodos, aristas, sitios y mutaciones en texto | **(c)** |

Motivo de (c) para la genealogía:

- **Es lo que más vale para el usuario.** Con ella se puede calcular cualquier
  estadístico y saber, para cada SNP, en qué rama apareció.
- **Es un juez barato e independiente.** Comprobar que los portadores de cada
  mutación son exactamente los descendientes de su rama no necesita rehacer la
  simulación.
- **Abre el ecosistema de tskit sin escribir su formato binario.** La
  biblioteca tskit lee tablas en texto (`tskit.load_text`). Un guion corto las
  convierte en un fichero `.trees` usable con tskit, msprime, SLiM o tsinfer.
  Habría que fijar el formato de las tablas en la decisión técnica y comprobar
  esa lectura en una prueba.

### D10. ¿Cómo se acotan los recursos?

El número de sucesos de recombinación es aleatorio y no tiene cota superior.
El proyecto, en cambio, exige que la admisión de un escenario no dependa de la
semilla y que los recursos se acoten antes de sortear (DTC-089).

| Opción | Consecuencia |
|---|---|
| **(a) Tope declarado de sucesos y de memoria, con fallo explícito al superarlo** | Mismo espíritu que agotar `max_layout_attempts`: «no se completó dentro del límite», sin afirmar imposibilidad y sin publicar nada parcial. El preflight calcula la **esperanza** del número de sucesos y rechaza antes de sortear si el tope pedido queda por debajo de ella con un margen declarado |
| (b) Cota garantizada | No existe para una genealogía; habría que deformar el modelo |
| (c) Sin tope | Contrario a la práctica del proyecto |

**Recomendación: (a).** Lo que no se acota se dice expresamente, como hace el
diseño de bibliotecas PCR en su §6.4. La fórmula de la esperanza depende del
algoritmo (D3); para el exacto conviene fijarla midiendo, no suponiendo.

### D11. ¿Cómo se valida?

Hay tres niveles, y ninguno basta solo:

1. **Exactos, en casos pequeños:** sin recombinación ni mutación, la
   genealogía es un árbol con las propiedades de Kingman (número de nodos,
   tiempos crecientes, una sola raíz). Coherencia entre genealogía y
   genotipos en todos los casos (D9 (c)).
2. **Estadísticos contra fórmula:** las cifras de §4.4 sobre muchas réplicas
   con semillas fijas.
3. **Estadísticos contra msprime:** con los mismos parámetros, comparar las
   distribuciones —no los valores— del número de árboles, de los sitios
   segregantes, del espectro de frecuencias, del decaimiento de `r²` y de la
   diferenciación entre subpoblaciones. Es el mismo papel que `bcftools` como
   juez externo del VCF.

msprime entraría como **dependencia de desarrollo en Python**, con versión
fijada en el `uv.lock`, y solo en pruebas. Riesgo conocido del proyecto: ya
hubo que fijar `jsonschema` porque las versiones nuevas retiraban una pieza
(CLAUDE.md, §7). La integración continua tendría que instalarlo.

Las pruebas estadísticas deben tener una tasa de falsa alarma declarada y
semillas fijas, para que no fallen al azar.

**Recomendación:** los tres niveles, con msprime solo en pruebas.

### D12. ¿Cómo se conecta con F7 y F8?

Los fundadores coalescentes son copias con variantes, igual que los de bloques.
La meiosis de F7.1 los puede recombinar sin saber de dónde vienen.

Hay un requisito de coherencia: si después se evoluciona hacia delante, el
tamaño de la población de F7 debería empalmar con el `Ne` usado en el
coalescente, o el LD se desajustará en las primeras generaciones. Se propone que
la decisión técnica lo diga como advertencia, no como regla, porque un cuello
de botella justo después de la fundación es un escenario legítimo.

**Recomendación:** no planificar nada en F7 por ahora; dejar la advertencia
escrita.

---

## 8. Riesgos de error silencioso

Son los fallos que dan un resultado verosímil y equivocado sin que nada se
queje. Cada uno necesita una prueba que falle contra la variante defectuosa.

| Riesgo | Síntoma | Prueba que lo caza |
|---|---|---|
| Escala de tiempo errónea (factor 2 o 4 entre copias, individuos y generaciones) | Diversidad la mitad o el doble de la esperada | `E[S]` de Watterson y msprime con los mismos parámetros |
| Unidades de recombinación (cM/Mb frente a probabilidad por base) | LD cien veces más largo o más corto | Número de árboles contra msprime; decaimiento de `r²` |
| Coordenadas desplazadas en una base | SNP sobre `N` o con la referencia equivocada | Ninguna mutación en `N` ni en máscara; `REF` igual a la base del FASTA |
| Copias agrupadas por individuo de forma no aleatoria | Exceso de homocigosis | `F` realizado alrededor de cero |
| Genotipos que no salen de la genealogía | Verdad incoherente | Juez de portadores por descendencia (D9 (c)) |
| LD entre cromosomas | Correlación espuria | `r²` entre secuencias distintas compatible con cero |
| Migración mal dirigida (hacia atrás frente a hacia delante) | Diferenciación al revés entre subpoblaciones | Caso asimétrico contra msprime |
| Aritmética no reproducible | Otra máquina, otro resultado | Huella congelada del resultado en dos ejecuciones y en la integración continua |
| Prueba estadística que no puede fallar | Pasa siempre | Mutar la tasa (por ejemplo, un factor 2) y ver caer la prueba |

La última fila es el defecto recurrente número uno del proyecto (CLAUDE.md,
§4) aplicado a pruebas estadísticas. Cada una debe demostrarse **fallando**.

---

## 9. Evaluación de la planificación

### 9.1. Por qué no es todavía un plan

Un plan ejecutable exige especificación y arquitectura acordadas, sin
decisiones críticas abiertas. Aquí están abiertas las doce de la sección 7.
Lo que sigue es una **secuencia evaluada** para discutir el tamaño, el orden y
los riesgos. Los identificadores definitivos de los pasos heredarían la
coordenada del hito que fije D2.

### 9.2. Criterios de orden

- Medir antes de decidir el algoritmo (D3) y la cota (D10).
- Motor aislado y probado antes de publicar nada.
- Una dimensión cada vez: primero genealogía, luego recombinación, luego
  mutación, luego demografía.
- Juez externo desde la primera entrega que lo permita, no al final.
- Cada entrega con implementador, revisión adversarial y verificación de la
  raíz (CLAUDE.md, §4).

### 9.3. Secuencia propuesta

| Entrega | Resultado | Depende de | Evidencia de cierre |
|---|---|---|---|
| **0. Medición y decisiones** | Coste medido con msprime (algoritmos exacto y SMC′) sobre los casos objetivo; coste del recorrido VCF y lecturas con esa densidad de SNP; D1 a D12 cerradas; especificación, decisión técnica y hoja de ruta redactadas | Nada | Tabla de tiempos y memoria reproducible; documentos aprobados |
| **1. Genealogía sin recombinación** | Motor en un módulo aislado, una población de tamaño constante; primitiva exponencial declarada en el catálogo de azar | 0 | Propiedades de Kingman exactas; `E[T_MRCA]`; huella reproducible |
| **2. Recombinación con tasa uniforme** | Sucesión de árboles a lo largo de una secuencia; tope de sucesos con fallo explícito | 1 | Número de árboles y su distribución contra msprime; prueba del tope que falla al rebasarlo |
| **3. Mutaciones** | Modelo de D6 sobre la referencia, tasa cero en `N` y máscara | 2 | `E[S]`, espectro de frecuencias, decaimiento de `r²` contra fórmula y msprime |
| **4. Individuos y publicación** | Agrupación (D7), varias secuencias (D8), verdad, tablas de genealogía y su juez de portadores | 3 | Juez de portadores; lectura de las tablas con `tskit.load_text`; huella congelada |
| **5. Subpoblaciones** | Divisiones y migración | 4 | Diferenciación y espectro conjunto contra msprime; caso de migración asimétrica |
| **6. VCF y lecturas** | Fundadores conectados al recorrido general | 4 | `bcftools` sobre el VCF; lecturas regeneradas desde la verdad por el validador FASTQ |
| **7. Marimo y cierre** | Paridad aplicación → TOML → efectiva; revisión independiente de cierre | 5 y 6 | Pruebas de `tests_ui/`; puertas completas |
| *Después* | Cambios de tamaño (D4.3); mapa genético cuando DTPD-111 se cierre; autofecundación | — | — |

### 9.4. Tamaño y riesgos de la planificación

- **Tamaño.** Es del orden de una fase: ocho entregas, una de ellas de medición.
  Las más delicadas son la 2 (la estructura de los tramos de cromosoma de cada
  linaje es donde se equivocan las implementaciones) y la 5 (la migración).
  Para ellas aplicaría el modelo y esfuerzo altos de la tabla de CLAUDE.md, §1.
- **Mayor incertidumbre: el coste.** No hay ninguna cifra medida. La entrega 0
  existe para que D3 y D10 se decidan con números, y cuesta poco porque usa
  msprime ya hecho.
- **Segundo riesgo: el recorrido de VCF y lecturas a esta escala.** El único
  dato a mano es antiguo: el 26 de agosto de 2026, 100 individuos y 1000 SNP
  sobre el tomate reducido tardaron unos dos minutos y unos 890 MiB
  (`design/punto-reanudacion.md`). Un coalescente de un megabase con
  `θ = 10⁻³` ya da miles de sitios segregantes. Hay que volver a medirlo en la
  entrega 0; si no escala, la entrega 6 crece.
- **Tercer riesgo: la dependencia de Python en las pruebas.** msprime arrastra
  numpy y tskit. La integración continua ya tiene un historial de dependencias
  externas que fallan sin que se note (CLAUDE.md, §7).
- **Lo que no bloquea:** DTPD-111 solo bloquea el mapa genético, no la tasa
  uniforme. F6 no bloquea nada si D2 es (a).
- **Paralelismo posible.** La entrega 6 depende solo de la 4 y puede avanzar en
  paralelo a la 5, siempre en directorios de trabajo separados (CLAUDE.md, §2).

---

## 10. Lo que se deja fuera, con destino propuesto

| Fuera de la primera versión | Destino propuesto |
|---|---|
| Mapa genético y puntos calientes | Cuando se cierre DTPD-111; mismo formato que F7.1 |
| Cambios de tamaño por épocas | Entrega posterior del mismo hito |
| Autofecundación y `F` en el modo coalescente | Ampliación futura nueva |
| Selección (barridos, selección de fondo) | F7.4 hacia delante; el coalescente queda neutral |
| Conversión génica | Ampliación futura nueva |
| *Indels*, microsatélites y SV generados por el coalescente | Ampliación futura nueva; mientras tanto, los mecanismos actuales sobre los fundadores |
| Fichero binario `.trees` escrito por el propio simulador | Ampliación futura; mientras tanto, tablas en texto y conversión externa |
| Panel externo o haplotipos suministrados | Sigue retirado (DTC-053, DTC-055); esta propuesta no lo reabre |

---

## 11. Referencias

Citadas de memoria; hay que comprobarlas antes de copiarlas a un documento
normativo.

- Baumdicker F. y colaboradores (2022). Efficient ancestry and mutation
  simulation with msprime 1.0. *Genetics* 220: iyab229.
- Fu Y.-X. (1995). Statistical properties of segregating sites. *Theoretical
  Population Biology* 48: 172–197.
- Haller B. C., Galloway J., Kelleher J., Messer P. W., Ralph P. L. (2019).
  Tree-sequence recording in SLiM opens new horizons for forward-time
  simulation of whole genomes. *Molecular Ecology Resources* 19: 552–566.
- Hudson R. R. (1983). Properties of a neutral allele model with intragenic
  recombination. *Theoretical Population Biology* 23: 183–201.
- Kelleher J., Etheridge A. M., McVean G. (2016). Efficient coalescent
  simulation and genealogical analysis for large sample sizes. *PLoS
  Computational Biology* 12: e1004842.
- Marjoram P., Wall J. D. (2006). Fast «coalescent» simulation. *BMC Genetics*
  7: 16.
- McVean G. A. T., Cardin N. J. (2005). Approximating the coalescent with
  recombination. *Philosophical Transactions of the Royal Society B* 360:
  1387–1393.
- Nordborg M., Donnelly P. (1997). The coalescent process with selfing.
  *Genetics* 146: 1185–1195.
- Ohta T., Kimura M. (1971). Linkage disequilibrium between two segregating
  nucleotide sites under the steady flux of mutations in a finite population.
  *Genetics* 68: 571–580.
- Watterson G. A. (1975). On the number of segregating sites in genetical
  models without recombination. *Theoretical Population Biology* 7: 256–276.
