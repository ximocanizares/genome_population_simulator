# Planteamiento de la entrega 7 de la función 1

- **Fecha:** 10 de noviembre de 2026.
- **Estado:** **revisado por el responsable el 12/11/2026**, que acepta
  todas las recomendaciones, con un cambio en E7-1: una variante privada
  puede tenerla más de una muestra (portadores extra, ver F1-PRIV-02 de la
  especificación). Las decisiones vigentes están en la especificación
  (F1-IND-06, F1-PRIV-02, F1-LEC-08 y F1-LEC-09); este documento queda como
  su justificación.
- **Autoridad:** manda `design/especificaciones-funcion-1-0.1.md`. El
  programa viejo (etiqueta `v0.2.0-alfa-f5`) y `design/archivo/` son fuente
  para trasplantar, no autoridad.
- **Cómo se ha hecho:** lectura de la especificación, de la propuesta de
  replanteamiento, de los casos límite, de `TO_DO.md`, del código de `src/` y
  del programa viejo con `git show` y `git ls-tree`. No se ha compilado ni
  ejecutado nada.

## 0. Resumen

La entrega 7, tal como está escrita, mezcla tres cosas de naturaleza distinta
(variantes privadas, endogamia por individuo, ruido técnico). **Se propone
partirla en tres:**

| Entrega | Qué trae | Toca la verdad (VCF) | Toca las lecturas |
|---|---|---|---|
| **7** | Variantes pequeñas privadas; F por individuo; tramos de homocigosis | Sí | No directamente (salen del haplotipo) |
| **7b** | Quimeras | No | Sí, dentro de un individuo |
| **7c** | Salto de índice entre muestras y contaminación | No | Sí, **entre** individuos: cambia cómo se escriben los ficheros |

La razón de partir en 7b y 7c es de arquitectura, no de tamaño: las quimeras
viven dentro de la generación de parejas de un individuo (un trasplante
pequeño), mientras que el salto de índice y la contaminación mueven parejas de
un individuo a otro, y hoy cada individuo escribe sus lecturas por su cuenta y
en paralelo. Eso exige un mecanismo nuevo (sección 4.3) que merece su propia
revisión.

La decisión de diseño más importante de la entrega 7 es **cómo se representa
una variante privada**. La recomendación es hacerla un locus más de la matriz
cuyo alelo no se sortea: lo lleva una sola copia. Así heredan gratis las
reglas ya hechas (locus compuesto, microsatélites, estructurales, alelo `*`,
escritura del VCF) y no se rompe el requisito de que la memoria no crezca con
individuos × variantes.

---

## 1. Alcance

### 1.1. Qué trae la entrega 7

**Variantes pequeñas privadas.** SNP e *indels* de 1 a 49 pb que lleva **una
sola copia de un solo individuo** y no tienen frecuencia poblacional
(«singletons»). El recuento por copia es de Poisson, a partir de una media o
una densidad. Las pide la persona aparte; no son lo que la propuesta llama
«SNV» (decisión D3 del responsable: «SNV» engloba SNP e *indels* compartidos y
no designa variantes privadas). Origen en la especificación: F1-PRIV-01.

**Endogamia por individuo.** Hoy hay un coeficiente F por población y cada
locus lo aplica de forma independiente (entrega 1, F1-IND-02, F1-IND-03). La
entrega 7 añade:

- F **por individuo**, fija o sorteada de una distribución (F1-IND-04);
- **tramos de homocigosis** por individuo, de longitud configurable: dentro
  del tramo la segunda copia copia a la primera (F1-IND-05).

Decisión D5 del responsable: «F por locus en la entrega 1; F por individuo y
tramos de homocigosis en la entrega 7». Esto último ya está decidido, no es
opción.

### 1.2. Qué trae la entrega 7b y la 7c (si se parte)

**Ruido técnico opcional** (F1-LEC-07, origen DTC-083 y DTC-084 del programa
viejo): quimeras, salto de índice entre muestras y contaminación entre
individuos. Los tres desactivados por omisión.

### 1.3. Qué no trae

- Variantes privadas que cambien los microsatélites (un SNP privado dentro de
  un tracto): se evita colocarlas allí (decisión E7-2).
- Estructurales privados nuevos: ya existen desde la entrega 6.
- Genealogía o pedigrí: los tramos de homocigosis son un sorteo de tramos, no
  una genealogía (así lo dice la propuesta, D5).
- Mutaciones nuevas dentro de un tramo de homocigosis (se deja que las
  privadas y los estructurales caigan donde caigan; ver E7-9).
- Perfiles de salto de índice con códigos de índice (UDI) o bibliotecas: el
  programa nuevo no tiene bibliotecas (ver 4.3).
- BAM, lecturas largas, varios eventos técnicos: fuera de la función 1
  (sección 14 de la especificación).

---

## 2. Lo que ya existe y se reutiliza

### 2.1. En el programa nuevo

| Pieza | Dónde | Qué aporta a la entrega 7 |
|---|---|---|
| Endogamia por locus | `src/individual.rs` (`draw_copies`, `inbreeding_threshold`) y `src/microsatellite.rs` (`sample`) | Con probabilidad F las dos copias son idénticas por descendencia, en un diploide. El umbral se calcula a partir de F: basta darle un F por individuo. Hoy F se lee en `src/run.rs` en dos sitios (`write_truth` y `sample_individual`) y, para los microsatélites, en el mismo flujo |
| Matriz de variantes | `src/matrix.rs` (`Site`, `Locus`, `Draw`, `build`, `merge`, `generate`) | Sitios normalizados, loci compuestos, una ley de longitud de *indels* (geométrica truncada, 1 a 49 pb, fracción de inserciones), el perfil de sustituciones, y las reglas «la última base de una secuencia no es ancla», «no se ancla en un tracto» |
| Alelo fijado por copia | `Draw::Fixed` (`src/matrix.rs`), `src/supplied.rs` | Ya hay variantes con dueño: las formas 2 y 3 de lo suministrado. Pero guarda **un byte por copia del escenario y por locus** |
| Variantes suministradas | `src/supplied.rs`, `occupied_spans` en `src/run.rs` | Lo generado no pisa lo suministrado; es el patrón que seguirán las privadas |
| Estructurales y alelo `*` | `src/structural.rs` (`Plan`, `cancel_column`, envoltorios), `src/vcf.rs` | Un estructural anula en su copia lo que no cabría en el VCF y la copia lleva `*` donde borró la base. Opera sobre loci de la matriz: **si la privada es un locus de la matriz, funciona sin código nuevo** |
| Escritura de la verdad | `write_truth` en `src/run.rs`, `src/vcf.rs` | Por lotes de loci, cada individuo sortea en paralelo; los registros fundidos y la normalización ya existen |
| Lecturas | `src/reads.rs` (`PairSampler`, `Template`, `write_pairs`) | Una plantilla por copia y secuencia, con todas las copias del individuo a mano: lo que necesita una quimera para buscar su segundo tramo |
| PCR y tartamudeo | `src/pcr.rs`, `src/stutter.rs` | Familias de duplicados (una molécula, varias parejas), tartamudeo de base y clonal |
| Azar | `src/rng.rs` (`stream(ámbito, componentes)`) | Un flujo por individuo y copia, de modo que añadir individuos no cambia los demás |
| Recuentos | `scenario_document` en `src/run.rs` | Dónde se anotan los recuentos realizados |

### 2.2. En el programa viejo (etiqueta `v0.2.0-alfa-f5`)

Rutas de la etiqueta; todas se leen con `git show v0.2.0-alfa-f5:<ruta>`.

| Ruta | Líneas | Qué es | Se puede trasplantar |
|---|---:|---|---|
| `src/chimera.rs` | 425 | Quimeras de parejas: Bernoulli por pareja, punto de unión uniforme `b` en `1..L-1`, segundo tramo de `L-b` bases elegido uniformemente entre todos los intervalos válidos del mismo individuo (cualquier copia y secuencia), excluyendo los que solapan o tocan el primer tramo en la misma copia | El **algoritmo** sí (es corto y claro; la lista de candidatas por rangos se adapta a `Template`). El **código** no tal cual: depende de `Individual`, `HaplotypeCopyId`, `EventId` y de las subsemillas F4 del programa viejo. Hay que reescribirlo con `rng.rs` |
| `src/biological_contamination.rs` | 874 | Contaminación «sustitutiva»: cada receptora sortea un porcentaje en un rango, cambia parejas propias por parejas limpias de otros individuos de la misma población, sin reemplazo | La **idea** y las reglas. No el código: planifica sobre una «instantánea» de todas las parejas limpias, lo que no encaja con la escritura por individuo en paralelo (ver 4.3) |
| `src/demultiplexing.rs` | 552 | Salto de índice: Bernoulli por pareja, destino uniforme entre las demás bibliotecas, UDI de ocho bases; una pareja recibida no vuelve a ser candidata | La **regla** (Bernoulli por pareja, destino uniforme, sin cadenas de saltos). No los UDI, que el programa nuevo no tiene |
| `src/technical_identity.rs`, `src/technical_profile.rs`, `src/wgs_sampling.rs`, `src/fastq_output.rs` | 498, 1237, … | Identidades de biblioteca, perfil de PCR-free y de PCR, muestreo, escritura | Ya trasplantado lo útil en las entregas 1 a 3; el resto es el aparato de contratos que la función 1 descarta |
| `src/indel_application.rs`, `src/snp_application.rs`, `src/small_event_composition.rs` | 610, …, 561 | Variantes «directas» e individuales aleatorias, aplicadas una a una sobre un haplotipo con estado | Solo las **ideas** (Poisson por clase, indels normalizados, `N` ni origen ni destino de un SNP). El mecanismo (estado haplotípico, coordenadas vigentes) es el contrario del nuevo, que trabaja sobre coordenadas de la referencia |
| `tests/f4_chimeras_pairs.rs`, `tests/f4_biological_contamination.rs`, `tests/f4_demultiplexing.rs` | — | Pruebas del programa viejo | Sirven de lista de casos a rehacer; no se pueden ejecutar contra el código nuevo |
| `design/archivo/especificaciones-0.1.md` | — | Requisitos de las quimeras (REQ-CONF-99, REQ-DAT-60 a 64), del salto de índice (REQ-CONF-80, REQ-CONT-10) y de la contaminación (REQ-CONF-75 a 77, REQ-CONT-01 a 16) | Fuente de los modelos de 4.1 a 4.3 |
| `design/archivo/decisiones-tecnicas-0.1.md` (DTC-083 y DTC-084) | — | DTC-083: UDI explícitos; DTC-084: algoritmo de la quimera, con su orden de candidatas | DTC-084 sí; DTC-083 no |
| `design/archivo/registro-deudas-tecnicas-0.1.md` (DT-031 y DT-060) | — | DT-031: con referencia corta y muchas quimeras abortaba como «defecto interno»; DT-060: el tartamudeo de una molécula quimérica miraba los tractos en la copia equivocada | Son los casos límite 48b y 48 |

---

## 3. Decisiones de la entrega 7 (variantes privadas y endogamia)

Cada decisión lleva un nombre `E7-n` solo para poder referirse a ella. Las
consecuencias se dan para la **verdad** (el VCF), las **lecturas** y la
**reproducibilidad**.

### E7-1. ¿Cómo se representa una variante privada?

**Pregunta.** Una privada la lleva una sola copia. ¿Dónde vive en el programa?

**Opciones.**

- **(a) Un locus más de la matriz con «dueño».** Se añade una clase de sorteo
  al lado de `Sampled` y `Fixed` (por ejemplo `Owned`): el alelo es el alterno
  para la copia dueña y la referencia para todas las demás, sin gastar azar y
  sin guardar un byte por copia.
- **(b) Una lista aparte por individuo**, fuera de la matriz, fundida con la
  matriz al escribir el VCF y al construir los haplotipos.
- **(c) Reutilizar `Fixed`**: cada privada, un locus con un byte por copia del
  escenario.

**Recomendación: (a).**

- (c) es la más sencilla de escribir, pero guarda individuos × copias bytes
  **por cada privada**, y el número de privadas crece con los individuos: es
  memoria cuadrática en individuos. Con 1000 individuos diploides y 30
  privadas por copia y Mb, serían unos 60 000 loci de 2000 bytes (120 MB), y
  crece con el cuadrado. Contradice el requisito F1-RAP-01 («nada en memoria
  que crezca con individuos × variantes»).
- (b) obliga a reescribir la unión de variantes pequeñas con estructurales
  (envoltorios, `*`, anulaciones), que hoy ya funciona sobre loci de la
  matriz. Es el camino con más código y más riesgo.
- (a) toca pocos sitios: `Draw::Fixed` se compara en unos ocho lugares
  (`src/individual.rs`, `src/microsatellite.rs`, `src/supplied.rs`,
  `src/run.rs`), y las privadas no deberían entrar en ninguno de los de
  microsatélites ni suministrados.

**Consecuencias de (a).**

- *Verdad:* cada privada sale en el VCF como cualquier locus de la matriz,
  con un solo `1` en su columna. Los estructurales las anulan y dan `*` por
  las reglas ya hechas (E7-4).
- *Lecturas:* nada nuevo; el haplotipo se construye con los sitios de la
  copia, como hoy.
- *Reproducibilidad:* un locus `Owned` no consume azar en el flujo de
  genotipos del individuo, así que activar las privadas **no cambia ningún
  alelo de lo compartido**. Es la misma propiedad que se exigió en la entrega
  6b («activar cualquiera de las tres cosas no cambia las demás clases»).
- *Detalle a vigilar:* `build_named` descarta los sitios con frecuencia cero en
  todas las poblaciones (`dropped_all_zero`); las privadas no tienen frecuencia
  y no deben contarse ahí. Deben construirse por otra vía.

### E7-2. ¿Qué relación tiene una privada con lo demás? (caso límite 48c)

El caso límite 48c dice que en la especificación vieja la relación quedó sin
decidir (allí eran excluyentes con la matriz). Hay que decidirla para cada
vecino posible.

**Con la matriz y lo suministrado (sitios, genotipos y cambios por copia).**

- **(a) Las privadas no pisan nada compartido ni suministrado**: se colocan
  fuera de los tramos de sus sitios, con el mismo mecanismo que ya usa lo
  generado frente a lo suministrado (`occupied_spans`).
- **(b) Pueden solaparse** y formar un locus compuesto mixto (parte sorteado,
  parte con dueño).

*Recomendación: (a).* (b) obliga a que un locus compuesto mezcle sorteo y
dueño, con la suma de frecuencias del locus y el reparto «por el resto» sin
sentido para el sitio privado. Es la complicación que más riesgo da y el
beneficio es casi nulo: una privada en la misma base que un SNP compartido es
un tercer alelo muy raro. Consecuencia: la privada no puede caer en las bases
de un sitio de la matriz, de ningún individuo. Con 5000 sitios por Mb, deja
libre casi todo el genoma.

**Con los microsatélites.**

- **(a) No se colocan dentro de un tracto ni en su base de anclaje ni en la
  base siguiente**; una deleción privada no alcanza el tracto (mismas reglas
  que F1-SNV-03 para los indels de la matriz).
- **(b) Se absorben como un alelo más** del tracto (como un SNV compartido).

*Recomendación: (a).* Absorber una privada exige un alelo del tracto con un
solo dueño, y los alelos de un tracto se reparten por población. Un SNP
privado dentro de un tracto es una variante muy rara en un tracto ya variable
por deslizamiento; lo que un probador de llamadores de microsatélites necesita
ya lo da el deslizamiento. Se publica la limitación (como ya se hace con las limitaciones del
deslizamiento y de lo suministrado).

**Entre privadas.**

- **(a) De la misma copia: nunca comparten bases** (se vuelve a sortear una
  posición, con tope de intentos como los estructurales). De copias distintas
  de un mismo o de distintos individuos: sí pueden compartir bases y forman un
  locus compuesto de dueños (cada copia lleva el alelo que es suyo).
- **(b) Nunca comparten bases, ni entre copias distintas.**

*Recomendación: (a).* (b) sesga la densidad cuando hay muchas copias: con
1000 individuos y 30 privadas por copia y Mb hay unos 60 000 sitios en 10⁶
bases, y los solapes son corrientes. (a) reutiliza la regla del locus
compuesto (F1-SNV-04) y el límite de 255 alelos alternativos (caso 9). Efecto
útil: con (a) una privada nunca se anula con otra de su misma copia, así que el
caso límite 19 («efecto neto nulo, solo con cambios a mano o privados») queda,
para privadas, como imposible por construcción; sigue valiendo para los
cambios a mano.

**Con los estructurales, de la misma copia y de otras.** Ver E7-4.

### E7-3. ¿Dónde y cómo se escriben en el VCF?

**Pregunta.** ¿Registros propios, o fundidos con los de la matriz como los SNV?

Con la recomendación E7-1 (a) y E7-2 (a) **no hay elección real**, porque la
privada nunca comparte bases con un sitio compartido:

- Una privada es un registro como cualquier locus de la matriz. Dos privadas de
  copias distintas que comparten bases salen fundidas en un solo registro
  multialélico, con la fase y la dosis de cada copia (caso límite 20).
- La regla ya existente de la inserción anclada justo antes del ancla de otro
  sitio de la misma copia (caso límite 18) sigue valiendo si la privada queda
  pegada a un sitio compartido que lleva la misma copia.
- Alternativa que se descarta: marcarlas con un `INFO` propio (`PRIVATE`).
  `AC=1` ya las identifica y la verdad no cambia. *Si el responsable lo quiere
  de todos modos, es una línea de cabecera y una bandera por registro.*

*Consecuencias.* Verdad: igual que la matriz, con las excepciones de los
estructurales (registro propio, con `*`). Lecturas: ninguna. Reproducibilidad:
el orden de registros es el de siempre (posición, `REF`, `ALT`).

### E7-4. ¿Qué pasa con un estructural de la misma copia o de otra?

**No hace falta decisión nueva**: las reglas de la entrega 6 (decisión del
responsable sobre «estructurales que se solapan con variantes pequeñas»,
alelo `*`) actúan sobre loci de la matriz. Con E7-1 (a) las privadas **son**
loci de la matriz, así que:

- bajo una deleción estructural de **su** copia, la privada se anula en esa
  copia (y se cuenta en `small_alleles_cancelled`);
- bajo una deleción estructural de **otra** copia, la privada sale en su
  registro y la copia que perdió la base lleva `*`;
- dentro del cuerpo de una duplicación de su copia, la privada se copia con él
  (dosis, caso límite 53);
- una privada en la base de anclaje de un estructural se conserva si su
  registro no puede pasar de esa base (regla de la entrega 6).

Lo único nuevo son las **pruebas** de estos casos con privadas (sección 5).
Las privadas se crean **antes** de construir el plan de estructurales, como
hoy la matriz (`prepare` en `src/run.rs`), para que el envoltorio las vea.

### E7-5. Parámetros

**Preguntas.** ¿Media por copia o densidad por Mb? ¿Qué proporción de
*indels*? ¿Qué ley de longitud? ¿Qué espectro de mutación?

**Recomendación** (una sección nueva `[private]`; sigue el estilo de `[snvs]`,
que ya admite `snp_mean`/`snp_density` y `indel_mean`/`indel_density`):

| Parámetro | Recomendación | Por qué |
|---|---|---|
| Cantidad de SNP y de *indels* | `snp_mean` o `snp_density`, e `indel_mean` o `indel_density`; **por copia**, media de Poisson; densidad por Mb de haplotipo y por copia | La especificación pide «recuento de Poisson por copia a partir de una media o densidad». No se admite cantidad exacta: no es un recuento por copia |
| Proporción de *indels* | La que dé `indel_*` frente a `snp_*`; no hay otra | Dos medias independientes, como en `[snvs]` |
| Fracción de inserciones y longitud | `insertion_fraction`, `length_geometric_p` y `max_indel_length` con los **mismos valores por omisión** que la matriz (0,34; 0,30; 49) y la misma función de generación | Un solo modelo de *indel*; ya cumple normalizado a la izquierda, `N` y bordes |
| Espectro de sustituciones | El `substitution_profile` de `[snvs]` (uniforme o humano de Harris 2017) | Un solo perfil por escenario. Se podría poner uno propio si se pide |
| Regiones con peso | **No** en la primera versión | Contra la sobreingeniería; las privadas son uniformes |

*Mecánica que conviene decir.* El generador de la matriz elige las posiciones
**recorriendo toda la referencia** (`select_positions`, coste proporcional a la
longitud), lo que es adecuado para una pasada pero no para una llamada por
copia: con 2000 copias de 1 Mb serían 2×10⁹ pasos. Para las privadas conviene
sortear cada posición **uniforme con rechazo** (el recuento por copia es
pequeño), reutilizando solo la forma del *indel* (`indel_alleles`) y los pesos
de sustitución. Esto cambia solo el modo de elegir la posición, no el modelo.

*Consecuencias.* Verdad: el recuento por copia sale de un flujo propio
(ámbito `private`, individuo y copia): **añadir individuos no cambia las
privadas de los demás**, como los estructurales. Lecturas: ninguna.
Reproducibilidad: con la sección ausente no se gasta azar ni se cambia un byte
(prueba de identidad, sección 6). Lo que no cabe tras los intentos se cuenta en
`not_placed`, no falla (precedente de los estructurales).

### E7-6. F por individuo: cómo convive con la F por población

**Opciones.**

- **(a) La F del individuo sustituye a la de su población** en todos los loci
  de ese individuo (matriz y microsatélites). Si el individuo no tiene F
  propia, usa la de su población, como hoy.
- **(b) Se combinan** (F total = 1 − (1 − F_población)(1 − F_individuo)).

*Recomendación: (a).* Es lo que dice la palabra «por individuo» y no añade una
fórmula que haya que explicar. Consecuencia: con una distribución por
individuo, la `inbreeding` de la población queda como valor por omisión.

*Dónde se anota.* `scenario.json` (`individuals[].inbreeding`) lleva la F
realmente usada por cada individuo; la configuración efectiva sigue mostrando
la de población. F solo en diploides (ya vale para la de población): una F por
individuo con ploidía distinta de 2 se rechaza con el mismo mensaje.

*Consecuencias.* Verdad: los genotipos de cada individuo se sortean con su F;
con F por individuo ausente, bytes idénticos. Lecturas: ninguna. Reproducibilidad:
el sorteo de F_i usa un flujo por individuo (ámbito `inbreeding`) y debe dar lo
mismo en las dos pasadas que hacen `write_truth` y `sample_individual`; lo
natural es una sola función que la calcule desde la semilla y el nombre.

### E7-7. F por individuo: qué distribución

**Opciones.** (a) Fija (el mismo valor para todos los individuos de la
población, distinto del de población); (b) uniforme entre dos cotas; (c) beta
con media y concentración; (d) tabla individuo → F.

*Recomendación: fija o uniforme entre dos cotas* (con cotas iguales se
convierte en fija), con la misma forma que `frequencies = { model = "uniform",
min, max }` ya usa para las frecuencias. (c) no se pide y exige explicar dos
parámetros; (d) es útil solo para reproducir un caso conocido y puede venir
después. Se acepta el rango [0, 1] y el valor 1 (todos los loci homocigotos).

### E7-8. Tramos de homocigosis: cómo se generan

**Preguntas.** ¿Cómo se relacionan con F? ¿Cómo se sortean?

**Relación con F.** Los dos son mecanismos distintos y la especificación los
lista como dos requisitos.

- **(a) Independientes:** F actúa locus a locus (como hoy), y los tramos
  forman homocigosis por segmentos. Una persona puede usar solo tramos (F = 0)
  o solo F.
- **(b) Acoplados:** F_i se interpreta como la fracción del genoma en tramos y
  el sorteo por locus se apaga.

*Recomendación: (a).* Es lo mínimo que cumple lo escrito y no cambia lo que
ya funciona en F por locus. (b) es más realista (el F del genetista es una
fracción del genoma en tramos) pero redefine una entrega ya cerrada. Queda
anotada como posible ampliación. Con (a), si se activan las dos, la homocigosis
total es la suma de ambas; `scenario.json` lo dice por individuo.

**Cómo se sortean.** Sección nueva (por ejemplo `[roh]`, de *runs of
homozygosity*, solo diploides):

- número de tramos por individuo: Poisson con una media (`mean`, tramos por
  individuo y por Mb de genoma, o por individuo);
- longitud: uniforme entre `min_length` y `max_length`, como las longitudes de
  los estructurales;
- posición: uniforme dentro de una secuencia, de modo que quepa entera;
- tramos de un mismo individuo que se solapan o se tocan: se funden en uno (la
  fracción realizada se calcula sobre la unión);
- lo que no cabe (por ejemplo, una secuencia más corta que `min_length`): se
  cuenta y no falla.

*Alternativa:* pedir **la fracción del genoma** en homocigosis y la longitud
media; da la cifra que un genetista suele pensar, pero exige un sorteo con
parada por acumulación (más difícil de reproducir si se cambia la longitud). Se
recomienda la media de tramos y se **publica la fracción realizada**.

*Consecuencias.* Verdad: dentro de un tramo, los loci cuyo registro cae
**entero** dentro quedan con la copia 2 igual a la copia 1; un locus que
cruza el borde del tramo se queda como salió del sorteo. Lecturas: ninguna
directa (salen del haplotipo). Reproducibilidad: flujo propio por individuo
(ámbito `roh`). **Se sortea y luego se sobrescribe**: el flujo de genotipos
gasta lo mismo con y sin tramo, de modo que los loci fuera del tramo no
cambian al activar los tramos.

### E7-9. Qué pasa dentro de un tramo con privadas, estructurales y microsatélites

**Opciones.**

- **(a) Los tramos actúan solo sobre lo sorteado de la matriz y de los
  microsatélites.** Lo **fijado por la persona** (genotipos o cambios por copia
  suministrados) **no se toca** (su palabra manda; es lo que ya hace F). Las
  privadas y los estructurales se sortean independientes del tramo: son
  mutaciones posteriores al antepasado común, así que dentro de un tramo la
  copia 2 puede diferir de la 1 por ellas.
- **(b) El tramo copia todo**, incluidas privadas y estructurales de la copia 1
  a la copia 2.

*Recomendación: (a).* (b) obliga a copiar estructurales que cruzan el borde del
tramo (qué hacer con la mitad) y convierte una privada «de una copia» en
homocigota, lo que contradice su definición. (a) no añade ninguna regla de
borde para los estructurales: el orden es sortear, **luego tramos**, **luego
anulación por estructurales**, y la verdad sigue siendo coherente con el
haplotipo (`bcftools consensus`).

*Microsatélites.* El alelo del tracto (deslizamiento) se trata como un locus:
dentro del tramo (tracto entero dentro), copia 2 := copia 1. Los tractos con
alelos fijados por la persona no se tocan.

*Consecuencia que conviene saber.* Un probador de llamadores verá heterocigotos
dentro de un tramo si hay privadas o estructurales allí: es biológicamente
razonable (mutación nueva), pero no es «homocigosis perfecta». Si el
responsable prefiere (b), se recomienda anotarlo como ampliación y no hacerlo
ahora.

### E7-10. Lista explícita de tramos (opcional)

Para reproducir un caso o poner un tramo exactamente donde se quiere (como la
lista de estructurales), una `list` con individuo, secuencia, inicio y fin es
barata. *Recomendación: no en la entrega 7*, por «contra la sobreingeniería»; si
hace falta para una prueba concreta, se añade entonces.

---

## 4. Decisiones del ruido técnico (entregas 7b y 7c)

### 4.0. ¿Partir la entrega?

**Sí, en tres** (7, 7b, 7c). Razones:

1. Los tres trozos se verifican con puertas distintas: el primero con
   `bcftools consensus` y `norm`; las quimeras con las lecturas y los
   haplotipos; el salto y la contaminación con recuentos entre ficheros.
2. Las quimeras son un trasplante contenido en `src/reads.rs`. El salto y la
   contaminación obligan a cambiar el orden en que se escriben las lecturas.
3. Un hallazgo grave en lo de entre muestras no debe bloquear las privadas.

*Alternativa:* 7 y 7b (quimeras, salto y contaminación juntos); el coste es una
revisión mucho mayor. *Otra:* dejar 7c fuera de la función 1 si el responsable
considera que no hay un probador de llamadores que la use (la contaminación sí
la usan las herramientas de verificación de identidad entre muestras).

### 4.1. Quimeras (7b)

**Qué modelo.** Trasplantar el viejo (DTC-084): con probabilidad `rate`, una
molécula de inserto `L` conserva su prefijo de `b` bases (`b` uniforme en
`1..L-1`) y le añade un segundo tramo de `L-b` bases, leído en orientación
directa, elegido uniformemente entre los intervalos válidos del **mismo
individuo** (cualquier copia y secuencia; en la misma copia que el primer
tramo, que no solape ni toque). La disposición pareada se aplica después al
inserto compuesto. Se hace antes de los errores de secuenciación.

**Preguntas nuevas, que el viejo no tenía.**

**(Q1) ¿La quimera se decide por pareja o por molécula?**

- **(a) Por molécula** (es decir, por familia de duplicados): una familia
  quimérica lleva el mismo inserto compuesto en todos sus duplicados.
- **(b) Por pareja**, como el viejo.

*Recomendación: (a).* Sin PCR es lo mismo (una familia es una pareja). Con PCR,
(b) rompería el invariante documentado en `src/reads.rs` («las parejas de una
familia salen de la misma molécula») y la prueba que lo comprueba; además la
quimera es un artefacto de la preparación de la biblioteca, anterior a la
amplificación, así que sus duplicados la heredan. La tasa pedida es la fracción
de **moléculas**; `scenario.json` publica también la fracción de parejas
realizada (como ya hace con la fracción de duplicados).

**(Q2) ¿Cambia el nombre de la lectura?** Hoy el nombre es
`individuo:copia:secuencia:inicio_R1:hebra_R1:inicio_R2:hebra_R2:pareja`, con
un noveno campo (la familia) cuando hay PCR. Una quimera tiene **dos
orígenes**, y la decisión D9 del responsable dice que el nombre dice el origen
verdadero.

- **(a) Un campo más, siempre presente cuando las quimeras están activas**
  (como el noveno campo con PCR): `-` si la pareja no es quimera;
  `copia:secuencia:inicio:punto` si lo es (segundo tramo y punto de unión).
  Los inicios de R1 y R2 siguen siendo los de cada compañera en su origen.
- **(b) Nombre sin cambio**, con el recuento agregado en `scenario.json`
  (el viejo: «F4 no publica procedencia por lectura»).

*Recomendación: (a).* Es coherente con D9 y hace **verificable** la quimera: la
prueba puede reconstruir el inserto desde el FASTA de haplotipos y el nombre y
compararlo. Con (b) una quimera no se puede comprobar contra la verdad (el
viejo necesitó una batería aparte). Coste: el número de campos varía con la
configuración, igual que con PCR. *Riesgo:* con quimeras, `inicio_R2` ya no
se obtiene de `start + inserto − longitud` en el mismo haplotipo (el segundo
tramo vive en otra posición): el cálculo del nombre es lo más delicado.

**(Q3) ¿Qué hace el tartamudeo?** El tartamudeo actúa sobre la molécula ya
compuesta. La lección del defecto DT-060 del viejo (caso límite 48): hay que
buscar los tractos de cada tramo **en la copia de la que viene ese tramo**, no
los de la copia del primer tramo sobre la molécula entera. En `src/reads.rs`
`stutter_fragment` recibe los tractos de **una** plantilla; hay que darle los
de las dos. Con PCR, el tartamudeo clonal heredado se aplica solo a los tractos
del primer tramo (como decidió el viejo: el segundo tramo no tiene historia de
linaje en la familia). Se hereda sin código nuevo.

**(Q4) Referencia corta o sin candidata (caso límite 48b).** Si, para una
molécula elegida, no hay ningún intervalo válido para el segundo tramo:

- **(a) Falla** con un mensaje de configuración claro (lo que dejó DT-031);
- **(b) La molécula queda sin quimera y se cuenta** (`chimeras_not_formed`).

*Recomendación: (b).* Es el precedente de los estructurales no colocados
(`not_placed`), el lote de miles de escenarios no se aborta por una referencia
corta, y el recuento queda a la vista. (a) es lo que decía el viejo
(«sin reducción silenciosa»): no es silenciosa con (b), porque el recuento
se publica.

*Consecuencias de 7b.* Verdad: ninguna. Lecturas: cambian solo las moléculas
quiméricas. Reproducibilidad: flujo propio (ámbito `chimera`, individuo);
**con tasa 0 no se gasta azar y los bytes son idénticos**, y activar las
quimeras no cambia las moléculas no quiméricas ni sus errores.

**`scenario.json`.** Por individuo y en total: tasa pedida, moléculas y
parejas quiméricas realizadas, fracción realizada, no formadas.

### 4.2. Orden de operaciones por pareja (con todo activo)

1. Se sortea la molécula (plantilla, inicio, inserto) — hoy.
2. Con PCR, se abre la familia — hoy.
3. **Quimera** (7b), sobre la molécula: afecta a toda la familia.
4. Tartamudeo (de base y, con PCR, el heredado), sobre la molécula resultante.
5. Hebra, errores de secuenciación y calidad por pareja — hoy.
6. **Salto de índice y contaminación** (7c), sobre las parejas ya terminadas.

Salto y contaminación van **después** de todo, como en el viejo: una pareja
contaminante se copia con su secuencia y sus calidades ya realizadas, sin
volver a gastar azar de error ni de tartamudeo. Eso significa que una pareja
contaminante **no pasa por la PCR del receptor** (es una limitación que se
publica; la contaminación real ocurre antes de amplificar y sus moléculas sí
formarían familias).

### 4.3. Salto de índice y contaminación (7c)

**El problema de arquitectura.** Hoy `individual_outputs` (en `src/run.rs`)
genera y escribe las lecturas de cada individuo por su cuenta, en paralelo,
con un flujo de azar propio. Una pareja que salta o contamina **cambia de
fichero**. El viejo lo resolvía con una «instantánea» de todas las parejas
limpias en memoria, lo que no cabe en el presupuesto de memoria (estimación sin medir: R1, unas 10⁵ parejas por individuo y
unos 700 bytes por pareja, son 70 MB sin comprimir por individuo y 7 GB con 100) ni es independiente
de los hilos.

**Mecanismo propuesto.** La decisión de «esta pareja salta (o contamina) y va a
tal individuo» se toma con una función **pura de la semilla, el individuo
donante y el número de pareja**, sin depender de cuándo se genera. Con eso:

- cada individuo escribe sus lecturas como hoy, pero las parejas que salen de
  su fichero van a un fichero temporal por donante;
- al terminar todos, un paso final compone el fichero de cada individuo:
  parejas propias que se quedan, y después las recibidas, **en orden de
  donante**; como BGZF admite concatenar miembros, el paso final no tiene que
  recomprimir;
- el resultado no depende del número de hilos.

Hay que comprobarlo con una prueba de bytes con 1 y con 8 hilos. Si esa
prueba no puede pasar, 7c no debe entrar.

**(Q5) ¿El nombre de la lectura cambia?** El nombre dice el origen verdadero
(D9). Una pareja que saltó o contaminó **conserva el nombre de su donante**; el
individuo del nombre ya no coincide con el fichero donde está. Esa
discrepancia **es** la verdad: quien lea el FASTQ ve una pareja de B en el
fichero de A, y quien quiera saber la verdad lee el nombre.
*Recomendación:* no cambiar el nombre y no añadir campo. Consecuencia: el
campo «pareja» (número de pareja del donante) ya no es único dentro de un
fichero; sí lo es el par (individuo, pareja). Con PCR, el campo de familia
sigue siendo el del donante.

**(Q6) Salto de índice: modelo.**

- **(a)** Trasplante de la regla del viejo, sin bibliotecas ni UDI: cada
  pareja ya terminada salta con probabilidad `rate` (sorteo independiente) a
  **otro individuo uniforme entre los demás del escenario**; una pareja
  recibida no vuelve a ser candidata; no hay cadenas.
- **(b)** Con bibliotecas e índices UDI, como el viejo.

*Recomendación: (a).* Los UDI son la parte del viejo que existía para validar
una combinación de índices inesperada (DTC-083); el programa nuevo no tiene
bibliotecas ni nada que los use. La tasa es una fracción **esperada**; el
recuento realizado se anota y no se fuerza. Necesita al menos dos individuos
(error de configuración si no).

*Interacción con la PCR:* cada pareja salta de forma independiente, así que
los duplicados de una familia **pueden terminar en ficheros distintos**. Es lo
físicamente realista (el salto ocurre en el secuenciador, por grupo de
amplificación) y no hay que decidir nada más; el campo de familia sigue
valiendo.

**(Q7) Contaminación: modelo.**

- **(a) Como el viejo (sustitutiva):** cada individuo receptor sortea una
  fracción dentro de un rango y cambia ese número exacto de parejas propias por
  parejas limpias de los demás individuos **de su misma población**, sin
  reemplazo; el donante no pierde parejas. Exige conocer todas las parejas
  limpias de antemano.
- **(b) Por parejas, con sorteo local:** cada pareja propia del receptor se
  sustituye con probabilidad `c` (la fracción sorteada del receptor); y cada
  pareja de otro individuo de su población se copia a él con probabilidad
  `c / (donantes)`, donde la decisión es función de (receptor, donante,
  pareja). No hay número exacto, pero sí una fracción esperada y una realizada.
- **(c) Un donante fijo por receptor** (indicado o sorteado), con una fracción
  conocida: el caso que prueba herramientas de identidad entre muestras.

*Recomendación: (b)*, con la opción de **indicar el donante** (c) como mejora
posterior. (a) exige la instantánea. Con (b) la decisión es local, el paso
final es el mismo que el del salto, y la fracción realizada se publica como la
de duplicados de la PCR. Consecuencia que hay que decir: la fracción realizada
fluctúa en torno a la pedida (con 100 000 parejas, unas ±0,3 %), y **no se
garantiza** una cantidad exacta de parejas contaminantes.

*Interacción con el tartamudeo y la PCR:* la pareja contaminante se copia ya
terminada (con el tartamudeo y los errores del donante) y no se amplifica
otra vez: una familia del donante puede aparecer en el receptor como
duplicados idénticos (con el mismo campo de familia). Es una limitación
declarada.

**`scenario.json` (7c).** Por individuo: parejas propias que se quedaron,
enviadas por salto, recibidas por salto, enviadas por contaminación y
recibidas por contaminación; en total, tasa pedida y realizada, y la
comprobación de que la suma de parejas de todos los ficheros es la de
antes (con salto la suma se conserva; con contaminación sustitutiva se
conserva por individuo en promedio, no exacto).

---

## 5. Casos límite que deben ser pruebas

Se numeran a continuación de los que ya hay (el último es el 65). Cada uno se
verifica **fallando** contra la variante defectuosa, con la disciplina de
CLAUDE.md.

### 5.1. Los que ya estaban asignados a la entrega 7

| # | Caso | Entrega | Qué se prueba |
|---|---|---|---|
| 48 | Quimera: cada tracto se busca en el tramo que lo contiene | 7b | Con tartamudeo a tasa alta y un microsatélite solo en el segundo tramo (otra copia o secuencia) y otro solo en el primero: ambos tartamudean y ninguno tartamudea bases que no son tracto. La variante defectuosa es buscar los tractos en la copia del primer tramo |
| 48b | Referencia corta con muchas quimeras: no aborta como defecto interno | 7b | Referencia de 600 pb, una copia, tasa 1: el escenario termina, `chimeras_not_formed` > 0, o error de configuración claro, según la decisión Q4. Nunca un fallo «interno» ni un pánico |
| 48c | Privadas frente a sitios de la matriz y tractos | 7 | Con una referencia con sitios de la matriz y microsatélites densos y mucha privada: ninguna privada comparte base con un sitio compartido ni cae en un tracto ni en sus bases vecinas; las privadas colocadas son las que caben, el resto se cuenta |

### 5.2. Nuevos: variantes privadas (entrega 7)

| # | Caso |
|---|---|
| 66 | Una privada lleva exactamente una copia: en el VCF, su registro tiene un solo alelo alterno en una sola columna. Variante defectuosa: un sorteo que la reparta |
| 67 | Una privada bajo una deleción estructural de **su** copia: se anula en esa copia (contada). Bajo la de **otra** copia: su registro sale y la copia que perdió la base lleva `*` |
| 68 | Una privada dentro del cuerpo de una duplicación de su copia: se copia con él; en la última base del cuerpo (o la primera, si es invertida): se anula (reglas 53 y 56) |
| 69 | Dos privadas de copias distintas que comparten bases: un solo registro multialélico con la fase de cada copia (caso 20) |
| 70 | Dos privadas de la **misma** copia: nunca comparten bases, de modo que el efecto neto nulo (caso 19) no puede darse; con una referencia de 20 pb y 100 privadas por copia, las que no caben se cuentan en `not_placed` |
| 71 | Una privada pegada a un sitio compartido de la misma copia: inserción anclada justo antes del ancla de otro sitio sale fundida (caso 18) y `bcftools consensus` coincide |
| 72 | Las reglas de los *indels* generados valen para las privadas: la última base de una secuencia y una `N` nunca son ancla, una deleción nunca borra una `N` ni alcanza un tracto, y sin longitud posible el *indel* es inserción (casos 2, 3, 5 y 13) |
| 73 | Densidad alta que lleva un locus compuesto de privadas a más de 255 alelos alternativos: se rechaza con un mensaje, antes de sortear (caso 9) |
| 74 | Añadir un individuo no cambia ninguna privada de los demás ni ningún alelo compartido; activar las privadas no cambia ningún alelo compartido ni estructural |
| 75 | Ploidía 1 y 3: las privadas valen en cualquier ploidía, una por copia; F por individuo y tramos de homocigosis se rechazan fuera de ploidía 2 |
| 76 | Escenario sin ninguna privada colocable (referencia diminuta): el escenario termina y el recuento realizado es 0 |

### 5.3. Nuevos: endogamia por individuo (entrega 7)

| # | Caso |
|---|---|
| 77 | F por individuo igual a 0 y F por individuo ausente dan bytes idénticos a hoy; F = 1: todos los loci sorteados homocigotos |
| 78 | F sorteada de un rango: cada individuo usa la suya, la media realizada de homocigosis esperada sigue la fórmula de Hardy-Weinberg con F (como el caso 36 para microsatélites) |
| 79 | Un tramo de homocigosis solapado con otro del mismo individuo se funde; la fracción realizada se calcula sobre la unión y no pasa de 1 |
| 80 | Un tramo que cae sobre un locus compuesto o un microsatélite **a medias**: ese locus queda como salió del sorteo; los que quedan enteros dentro tienen la copia 2 igual a la copia 1 |
| 81 | Un tramo sobre un locus fijado por la persona (genotipos o cambios por copia suministrados): no se toca |
| 82 | Un tramo con un estructural de la copia 2 dentro: la verdad y el haplotipo coinciden (`bcftools consensus` y la comprobación propia), y los alelos anulados se cuentan |
| 83 | Tramo en el borde de una secuencia o secuencia más corta que `min_length`: no falla; lo que no cabe se cuenta |
| 84 | El flujo de genotipos no cambia al activar los tramos: los loci fuera de los tramos tienen los mismos alelos con y sin tramos (se sortea y luego se sobrescribe) |

### 5.4. Nuevos: ruido técnico (7b y 7c)

| # | Caso | Entrega |
|---|---|---|
| 85 | Quimera con PCR: todos los duplicados de una familia quimérica llevan el mismo inserto compuesto y el mismo nombre de segundo tramo | 7b |
| 86 | Sin errores de secuenciación, cada pareja quimérica es el prefijo de su primer origen más el tramo de su segundo origen, **reconstruido desde el FASTA de haplotipos y el nombre** | 7b |
| 87 | Tasa de quimeras 1: todas las moléculas son quimeras; tasa 0: bytes idénticos a hoy y ningún azar gastado | 7b |
| 88 | El segundo tramo sale de otra copia y de otra secuencia (con dos secuencias), y nunca solapa ni toca el primer tramo en la misma copia | 7b |
| 89 | Una copia con una deleción grande: el segundo tramo no se elige dentro de lo borrado ni lee fuera de la copia | 7b |
| 90 | Salto de índice con un solo individuo: error de configuración; con tasa 1, ninguna pareja se queda en su fichero y no hay cadenas (ninguna salta dos veces) | 7c |
| 91 | La suma de parejas de todos los ficheros con salto es la de sin salto; una pareja saltada conserva el nombre de su donante | 7c |
| 92 | Salto de índice con PCR: los duplicados de una familia pueden acabar en ficheros distintos y el campo de familia no cambia | 7c |
| 93 | Contaminación con un individuo único en su población: error de configuración claro; con fracción 1, todas las parejas del receptor son de otros | 7c |
| 94 | Bytes idénticos de salto y contaminación con 1 y con 8 hilos y entre `gps run` y `gps batch` | 7c |
| 95 | Quimera y salto juntos: una pareja quimérica que salta lleva en el nombre sus dos orígenes | 7c |

---

## 6. Cómo se verifica

### 6.1. Puerta externa del VCF (entrega 7)

- `bcftools consensus` de cada copia de cada individuo, con las privadas
  activadas, coincide **byte a byte** con su FASTA de haplotipo.
- `bcftools norm --check-ref e` no cambia ningún registro sin microsatélite.
  Las privadas están ancladas y normalizadas por construcción; la prueba debe
  incluir *indels* privados en repeticiones cortas que no son microsatélite (la
  forma más fácil de dejar uno sin alinear a la izquierda).
- La comprobación propia de los estructurales simbólicos sigue pasando con
  privadas bajo ellos (`*` y anulaciones).
- Con tramos de homocigosis y F por individuo, la misma puerta (la verdad lleva
  `1|1` y el haplotipo lo refleja).

### 6.2. Recuento realizado frente a la media pedida

Con semilla fija (como exige la propuesta para la entrega 7):

- **Privadas:** con una media por copia `λ` y `K` copias, el total realizado es
  Poisson de media `λK` (la suma de Poisson independientes). La prueba toma una
  semilla fija y comprueba **dos cosas**: el total exacto como regresión
  congelada, y que el total cae dentro de cuatro desviaciones típicas
  (`4 √(λK)`) en una familia de semillas. Se comprueba aparte la proporción de
  *indels* y de inserciones frente a las pedidas (con el mismo margen).
  `scenario.json` anota pedido (`mean`), colocado y no colocado, por individuo y
  en total.
- **F por individuo:** media realizada de la homocigosis frente a la esperada,
  con el mismo margen.
- **Tramos:** tramos realizados y fracción del genoma frente a la media pedida.
- **Quimeras, salto y contaminación:** tasa pedida frente a la realizada, con un
  margen binomial.

### 6.3. Identidad cuando lo nuevo está desactivado

Antes de tocar el código, se toma la huella (SHA-256) de **todas las salidas**
de un escenario que cubra todas las entregas hasta la 6b (referencia simulada,
matriz con *indels*, microsatélites, estructurales de todas las clases, PCR y
tartamudeo, F por población). Tras cada entrega, los mismos escenarios con las
opciones nuevas **ausentes** tienen la misma huella, con 1 y con 8 hilos.
Además, para cada opción nueva, activarla no cambia lo que no le toca (casos 74,
84, 87).

### 6.4. Rapidez

Cada entrega añade las filas R0, R1 y R2 al banco (`benchmarks/funcion-1/`,
regla F1-RAP-05). Hace falta una fila de R2 **con privadas** (por ejemplo, 30 por
copia y Mb): el VCF con 1000 columnas y unos 60 000 registros más es mayor,
aunque la memoria no crezca. Ver riesgo 1.

---

## 7. Riesgos y dudas que la lectura no resuelve

1. **Coste cuadrático de las privadas con muchos individuos.** Aun con la
   representación de E7-1 (a), las privadas crecen como individuos × privadas
   por copia, y cada registro del VCF escribe una columna por individuo. Con
   1000 individuos diploides y 30 privadas por copia y Mb, son unos 60 000
   registros extra de 1000 columnas, es decir, unos 6×10⁷ campos más. Y el
   recorrido por individuo de **todos** los loci de la matriz pasa de unos
   10 000 a unos 70 000. No se ha medido; hay que medirlo antes de dar
   recomendaciones de densidad, y la fila de R2 con privadas es la que decide
   si cumple su objetivo de 1 minuto con 1 núcleo.
2. **`Draw` y los sitios que lo comparan.** Añadir una clase de sorteo toca
   unos ocho lugares (`src/individual.rs`, `src/microsatellite.rs`,
   `src/supplied.rs`, `src/run.rs`, `src/vcf.rs`, `src/structural.rs`). Se ha
   leído la lista, no la lógica de cada uno. Algunos suponen «`Fixed` o
   `Sampled`» y fallarían en silencio con una tercera clase si usan `else`.
   Hay que mirar cada `match` y cada `let ... else`.
3. **Cálculo del nombre de una lectura quimérica.** `inicio_R2` y la hebra
   dependen de dónde esté cada compañera, y con quimeras la molécula viene de
   dos copias. Es el punto donde cabe un error silencioso; la prueba 86 lo
   caza solo si se reconstruye la molécula desde el nombre y no desde el mismo
   cálculo.
4. **Tartamudeo clonal en una familia quimérica.** `lineage_tracts` calcula el
   linaje a partir de una sola plantilla. Con la decisión Q3 (solo el primer
   tramo) basta, pero no hay prueba del viejo que lo cubra en el programa nuevo.
5. **Salto y contaminación en un solo paso final.** La concatenación de ficheros
   BGZF y la independencia de los hilos son plausibles pero no están
   comprobadas aquí. Si falla, hay dos salidas: dejar 7c fuera de la función 1
   o escribir los FASTQ sin comprimir en una fase intermedia (más disco).
6. **Escala de los tramos de homocigosis.** Un tramo real mide megabases y la
   función 1 trabaja con genomas de menos de 1 Mb. Las longitudes que se
   configuren (decenas de kb) son una analogía a escala, no un modelo
   biológico. Conviene que la documentación del parámetro lo diga.
7. **Qué es «densidad» de una privada.** Si la densidad es por copia y por Mb
   de **haplotipo** (la propuesta) o por Mb de genoma del escenario; con
   ploidía 2 los dos números difieren por un factor 2. Se propone por copia y se
   anota; hay que confirmarlo.
8. **La limitación del recuento ya anotada en `TO_DO.md`** (recuentos con
   cambios que se anulan en registros distintos) puede aparecer con privadas
   solo por la vía de lo suministrado; con la regla E7-2 (misma copia sin bases
   compartidas) las privadas no la provocan.
9. **Privadas sobre una referencia suministrada con muchas `N`:** el rechazo por
   posiciones con `N` puede dejar poco espacio. No hay riesgo de corrección
   (se cuenta como no colocada), pero cabe esperar muchos «no colocados» en
   referencias fragmentadas; hay que ver si basta anotarlo.

### Contradicciones encontradas entre la especificación y lo implementado

No hay una contradicción que impida empezar. Hay tres puntos que conviene
saber:

- **Caso límite 19 («efecto neto nulo… o privados»).** Con la regla recomendada
  en E7-2 (privadas de una misma copia no comparten bases), ese caso no puede
  darse con privadas. Si el responsable prefiere permitirlo (por ejemplo,
  admitiendo solapes entre privadas de la misma copia), la prueba 19 pasa a
  cubrir privadas y reaparece la limitación anotada en `TO_DO.md`.
- **F1-RAP-01 frente a reutilizar `Fixed` para las privadas.** La opción más
  corta en código (reutilizar el alelo fijado por copia) viola el requisito de
  memoria. No es una contradicción de la especificación, pero es la tentación
  evidente.
- **Faltan dos cosas en la especificación:** la distribución de F por individuo
  («sorteada de una distribución», sin decir cuál) y qué dice el nombre de
  una lectura quimérica o que saltó (F1-LEC-03 y D9 solo describen la lectura
  limpia). Las dos están planteadas como decisiones (E7-7, Q2 y Q5); no hay que
  tocar la especificación hasta que se decidan.
