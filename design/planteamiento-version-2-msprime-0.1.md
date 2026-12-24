# Planteamiento de la versión 2: individuos generados con msprime 0.1

- **Fecha:** 22 de diciembre de 2026. **Revisado el 24/12/2026:** la
  decisión V2-5 cambia de recomendación (todo lo heredado, ligado), a
  propuesta del responsable.
- **Estado:** las diez decisiones de la sección 5 **tomadas por el
  responsable el 24/12/2026**, cada una anotada en su apartado. **No es
  normativo**: no cambia la especificación ni el código; lo normativo será la
  especificación de la entrega 18.
- **Origen:** decisión del responsable del 10/12/2026 («generar los
  individuos con msprime», `TO_DO.md`, «Después de la función 1») y del
  21/12/2026 («msprime será la versión 2», decisión PC-1 de
  `design/planteamiento-cierre-version-1-0.1.md`).
- **Fuentes:** el estudio `simulator_evaluation`, que ya genera fundadores
  con msprime fuera de gps (inventario del 22/12/2026, resumido en la
  sección 3), y la propuesta de fundadores por coalescente del 05/11/2026
  (`design/propuesta-fundadores-coalescentes-0.1.md`), escrita para el
  programa viejo: sus ideas biológicas (secciones 4 y 8) siguen valiendo; su
  arquitectura y su plan, no.

---

## 1. Lo esencial

**El problema.** gps sortea cada SNP por su cuenta. Sus poblaciones no
tienen ligamiento, ni historia común, ni estructura: el r² entre dos SNP
cualesquiera es el del azar (revisión de ligamiento del estudio, 06/12/2026).
Hoy solo hay ligamiento si la población llega hecha de fuera, como genotipos
faseados (`[snvs] genotypes`), y eso es lo que hace el estudio: genera los
fundadores con msprime, los guarda en un VCF y se los da a gps.

**La propuesta.** Que gps lo haga por sí mismo: una sección nueva,
`[founders]`, describe la historia de las poblaciones (tamaños, divisiones,
cuellos de botella, migración, recombinación, mutación y autofecundación),
y gps llama a msprime para generar los individuos con esa historia. Lo que
sale entra en gps **por el mismo camino que hoy los genotipos
suministrados**, así que todo lo demás —verdad, microsatélites,
estructurales, variantes privadas, lecturas, lotes— funciona sin cambios.

**Lo que cambia de enfoque.** Con `[founders]` el usuario no da densidades ni
frecuencias de SNP: da parámetros biológicos, y la densidad, el espectro de
frecuencias, el ligamiento y la diferenciación entre poblaciones salen de la
historia simulada.

**Lo que no cambia.** Sin `[founders]`, gps 2 da los mismos bytes que gps 1
(salvo la versión).

**Todo lo heredado, ligado** (V2-5, revisada el 24/12/2026). Con
`[founders]`, los *indels*, las estructurales pequeñas y los microsatélites
salen de la misma genealogía que los SNP: los primeros, convirtiendo algunos
alelos derivados de los sitios de msprime; los microsatélites, con los
modelos de mutación de microsatélites que trae msprime.

**Decisiones:** diez, en la sección 5. Las que más pesan son cómo se llama a
msprime (V2-1), cómo se describe la historia (V2-2) y si el ajuste a un VCF
real entra en gps (V2-3).

---

## 2. Qué gana el usuario

- **Probar llamadores con poblaciones realistas**: los llamadores que usan la
  población (imputación, refinado de genotipos con ligamiento, como
  `--refine-genotypes` de pvc, que el estudio quiere evaluar) solo se pueden
  probar si hay ligamiento.
- **Estructura entre poblaciones con historia común**, en vez de poblaciones
  independientes con frecuencias sorteadas.
- **Un solo programa y una sola semilla**: hoy el estudio necesita su propio
  generador, su manifiesto de versiones y su comprobación de que gps
  transmite los genotipos tal cual. Con la versión 2 basta un TOML.
- **Lotes de miles de escenarios** variando la historia (tamaño, cuello de
  botella, recombinación) con la tabla de `gps batch`, como hoy se varía la
  densidad de SNP.

---

## 3. Lo que ya existe en el estudio (inventario del 22/12/2026)

Todo está en `/home/ximo/devel/simulator_evaluation`; las rutas son de ese
proyecto.

### 3.1. Generación (`src/simeval/gps_eval/generator.py`, `trees.py`)

- **Modelo demográfico en formato demes** (YAML), con huecos `{{nombre}}`
  que se rellenan con los parámetros, cargado con
  `msprime.Demography.from_demes`. Los tamaños se escriben como efectivos.
- **Modelo del tomate**: un ancestro que se parte en `sp` y en un linaje con
  cuello de botella que a su vez se parte en `slc` y `sl`. **Sin migración.**
- **Recombinación** uniforme por base; sin mapa genético.
- **Mutación**: `sim_mutations` con genoma discreto y el modelo de
  nucleótidos por omisión de msprime: solo SNV, con hasta tres alelos
  alternativos por sitio.
- **Autofecundación**: msprime no la simula. Se usa el reescalado de
  Nordborg (F = s/(2−s), recombinación multiplicada por 1−F) y un retoque
  posterior: cada individuo sortea cuántas generaciones T lleva de
  autofecundación (geométrica) y, en cada secuencia, su segunda copia pasa a
  ser igual a la primera con probabilidad 1−(½)^T. Solo diploides.
- **De árboles a genotipos**: posición VCF = posición tskit + 1; la fase se
  conserva; un sitio con más de tres derivados se descarta y se cuenta; los
  alelos que no lleva ninguna muestra no se escriben. Con referencia
  simulada, la referencia toma el alelo ancestral; con FASTA dado, el
  ancestral es la base que ya hay y cada derivado recibe otra base, sorteada.
- **Semillas** derivadas de una raíz, una rama por secuencia, de modo que
  añadir secuencias no cambia las ya hechas.
- **Cada secuencia es una genealogía independiente** (no hay ligamiento entre
  secuencias).

### 3.2. Ajuste a un VCF real (`founders_fit.py`, `population_summary.py`)

- Mide en el dato real y en los fundadores, igual: densidad de SNP por
  ventana de 100 kb, espectro plegado, heterocigosis, distancia entre
  heterocigotos, curva de r² según la distancia (todos los sitios y solo
  comunes) y distancia entre pares de individuos.
- **Búsqueda coordenada en dos pasadas** sobre una rejilla de cinco
  parámetros, cada uno guiado por la propiedad que más mueve
  (autofecundación → heterocigosis; tamaño → densidad; separación →
  distancia entre pares; cuello de botella → espectro; recombinación →
  ligamiento).
- **Con el tomate** (628 accesiones de Blanca y col. 2022) reproduce el
  ligamiento (criterio cumplido, del 63 al 95 % del ligamiento recuperado),
  pero no la estructura: salen dos bloques donde el real tiene un continuo,
  porque **falta flujo génico** en el modelo. La recombinación que mejor
  ajusta (1e-7 por base) es unas seis veces la del mapa genético: el ajuste
  busca el ligamiento, no la tasa biológica.
- Un ajuste del genoma entero tarda de 7 a 10 minutos (de 64 a 71 puntos).

### 3.3. Entrega a gps y medidas

- VCF faseado + FASTA + `[snvs] genotypes`, una población con los nombres de
  los individuos, `--no-reads`. Comprobado con gps 0.7.0: la verdad de gps
  son exactamente las copias suministradas.
- **Tiempos** (14 núcleos): 20 secuencias de 100 kb con 455 individuos, 0,16
  s de msprime y **8,6 s de escribir el VCF en Python**; 200 secuencias de
  100 kb (20 Mb) con 333 individuos, de 1,5 a 2,5 minutos el conjunto y de 3
  a 5 minutos y de 1,7 a 3,1 GB pasarlo por gps. **Sin medir:** msprime con
  secuencias de más de 100 kb, o con más de 628 individuos.
- Versiones fijadas en el estudio: Python 3.13, msprime 1.4.5, tskit 1.0.4,
  demes 0.2.3.

### 3.4. Lecciones que el estudio dejó escritas

1. **La forma del modelo se fija antes del ajuste**; el ajuste solo mueve
   números dentro de ella.
2. **Hace falta migración** para el continuo de formas intermedias.
3. **La escritura del VCF en Python es el cuello de botella**, no msprime.
4. **Los *indels* y microsatélites de gps no tienen ligamiento** con los SNP
   de los fundadores. En gps 2 se resuelve (V2-5).
5. **La reproducibilidad depende de las versiones** de msprime, tskit y
   numpy: el manifiesto las guarda.

---

## 4. Cómo encajaría en gps

```
config.toml ──► [founders] ──► ayudante Python (msprime) ──► sitios y genotipos
                                                                   │
           referencia, microsatélites, estructurales, privadas ◄───┘  (el camino
           verdad, lecturas, lotes: sin cambios                        de la forma 2)
```

1. gps lee `[founders]` y valida lo que pueda sin msprime (claves, límites,
   que cada población del modelo tenga su `[[populations]]`).
2. gps lanza un **ayudante en Python**, que viaja dentro del binario, con la
   descripción del modelo, una semilla derivada de la raíz y la posición,
   las repeticiones y la tasa de cada microsatélite plantado. El ayudante
   llama a msprime y devuelve, por secuencia, los sitios (posición y número
   de alelos derivados), las repeticiones de cada copia en cada
   microsatélite y la matriz de genotipos, en un formato binario simple, sin
   VCF intermedio.
3. gps pone las bases (la de la referencia es la ancestral; los derivados,
   otras bases sorteadas), convierte algunos alelos derivados en *indels* o
   estructurales pequeñas (V2-5), escribe los tractos con sus repeticiones,
   aplica la autofecundación si la hay, y entrega el resultado al mismo
   código que hoy carga `[snvs] genotypes`.
4. `scenario.json` anota el modelo, la semilla del ayudante y las versiones
   de Python, msprime y tskit.

Lo nuevo en Rust es poco: lanzar el ayudante, leer su salida, poner bases,
convertir alelos en *indels*, escribir tractos y la autofecundación. Lo
demás es reutilizar.

**El VCF lo escribe gps, en Rust**, así que el cuello de botella del estudio
(escribir el VCF en Python, sección 3.3) no se da aquí.

**Descartado el 23/12/2026 por el responsable: el fichero *vars* de popnei**
(la biblioteca de genética de poblaciones de José Blanca, sucesora de pyNei;
un fichero Arrow con los genotipos como un bloque plano de bytes). No se usa
para pasar los datos del ayudante a gps: es un paso interno, y un binario
mínimo no necesita dependencias, mientras que Arrow añadiría cuatro
bibliotecas. Tampoco entra como salida de gps ni se usa popnei como
biblioteca, que arrastraría álgebra lineal que gps no necesita y un formato
que aún cambia (versión 1.3). Quien quiera el fichero *vars* lo obtiene
leyendo con popnei el VCF que escribe gps.

---

## 5. Decisiones

### V2-1. ¿Cómo se usa msprime?

| Opción | Cómo | A favor | En contra |
|---|---|---|---|
| **(a) Ayudante Python lanzado por gps** | gps lleva dentro un guion Python y lo ejecuta con el Python que el usuario indique (o con `uv`, ver V2-8) | msprime de verdad, con toda su demografía; poco código nuevo | gps depende de Python y msprime **solo** cuando se usa `[founders]`; la salida depende de su versión |
| (b) Coalescente propio en Rust | Reescribir el algoritmo de Hudson con recombinación y demografía | Sin dependencias; reproducible bit a bit | Del tamaño de una fase entera (la propuesta del 05/11 estimaba ocho entregas) y con más riesgo que valor: msprime es el estándar y está validado |
| (c) Dejarlo fuera de gps, como un programa aparte | Formalizar el generador del estudio como herramienta hermana (`gps-founders`) que escribe el VCF | gps no cambia | No es lo pedido: dos programas, dos semillas, y el VCF en Python sigue siendo el cuello de botella |

**Recomendación: (a).** Es lo que se decidió el 10/12/2026 («generar los
individuos con msprime»), aprovecha lo que el estudio ya ha probado y deja
en Rust lo que es rápido (leer la matriz y escribir la verdad).

**Decidido por el responsable el 24/12/2026: (a).**

### V2-2. ¿Cómo se describe la historia?

| Opción | Consecuencia |
|---|---|
| **(a) Un fichero demes** (YAML estándar), con huecos `{{nombre}}` que rellenan valores de `[founders.parameters]` | Admite todo: divisiones, cambios de tamaño, cuellos de botella, crecimiento, migración continua y pulsos. Es el formato que ya usa el estudio y que leen msprime, SLiM y otros; hay herramientas para dibujarlo. Los huecos permiten variar la historia en un lote |
| (b) Claves propias en el TOML para unas pocas formas (una población; una división; una división con cuello de botella) | Más sencillo de leer, pero cada forma nueva es código nuevo, y la migración entre varias poblaciones no cabe bien en claves planas |

**Recomendación: (a)**, con ejemplos en la guía, empezando por el más
sencillo (una población de tamaño constante, cinco líneas). Cada población
del modelo que se muestrea debe tener su `[[populations]]` con el mismo
nombre; su `size` es el número de individuos muestreados.

**Decidido por el responsable el 24/12/2026: (a), con ejemplos en la
guía.**

### V2-3. ¿Entra en gps el ajuste a un VCF real?

Es la primera de las tres maneras que anotó el responsable el 10/12/2026.

| Opción | Consecuencia |
|---|---|
| **(a) No en la 2.0**: gps genera con los parámetros dados (la segunda manera); el ajuste sigue en el estudio, que llamaría a gps 2 para cada punto de la rejilla | gps se queda en simular. El ajuste tiene muchas decisiones propias (qué propiedades, qué ventanas, qué filtros, qué distancias, qué rejilla) que el estudio ya ha tomado y sigue afinando |
| (b) Sí: `gps fit` mide un VCF real y busca los parámetros | Todo en un programa, pero duplica el trabajo del estudio en Rust y lo congela antes de que el estudio acabe de aprender qué funciona |

**Recomendación: (a).** Volver a ello cuando el estudio cierre su método de
ajuste. **La tercera manera** (ajustar a unas distribuciones dadas en un
fichero) se descarta: las cifras de un artículo casi nunca están medidas
como las mide el ajuste, y el resultado no sería comparable (lo dejó escrito
el propio responsable el 10/12/2026).

**Decidido por el responsable el 24/12/2026: (a).** Y como criterio de
alcance: simular poblaciones reales o concretas (ajustar la historia a unos
datos) se hace en otro programa que usa gps; gps simula con los parámetros
que se le dan.

### V2-4. ¿Autofecundación?

| Opción | Consecuencia |
|---|---|
| **(a) Sí, con el método del estudio**: `selfing` por población, reescalado de Nordborg y retoque de la segunda copia por individuo | Ya probado con el tomate; solo diploides |
| (b) No: solo la endogamia que gps ya tiene (F por población o por individuo, tramos de homocigosis), que **no actúa** sobre lo suministrado ni sobre los fundadores | Las especies autógamas, el caso del estudio, quedarían mal |

**Recomendación: (a).** Y que las claves de endogamia que hoy no actúan sobre
lo suministrado (F, F por individuo, `[roh]`) sigan sin actuar sobre los
fundadores, dicho en la guía: la autofecundación de msprime es la que
manda.

**Decidido por el responsable el 24/12/2026: (a).** Límite que publica la
guía: el retoque iguala la secuencia entera, no tramos; es razonable con
secuencias cortas (menos de 1 Mb) y tosco con secuencias largas.

### V2-5. ¿Qué genera msprime y qué sigue generando gps?

msprime da SNV (con hasta tres alternativos por sitio) y, desde su versión
1.3, microsatélites: modelos de mutación cuyo alelo es el número de
repeticiones (SMM, un paso arriba o abajo; TPM, con saltos de varios
pasos; EL2, con una tasa que depende de la longitud). Ninguno de los dos
modelos sabe de *indels* ni de estructurales, pero no les hace falta: la
genealogía de un sitio es la misma sea cual sea el cambio.

**Recomendación (revisada el 24/12/2026, a propuesta del responsable): todo
lo heredado sale ligado de la genealogía de msprime.**

- **SNP, *indels* y estructurales pequeñas.** msprime simula con la tasa
  total, y gps convierte en *indel* o estructural pequeña **cada alelo
  derivado** de un sitio con la probabilidad que dan las tasas; los demás
  alelos del sitio siguen siendo SNP. Longitudes, fracción de inserciones y
  secuencias, con los generadores que gps ya tiene. Un sitio con varios
  alelos no es un problema: la forma 2 ya admite registros con alternativos
  de tipos mezclados (`TT>CT,T,TG`, puerta externa en
  `tests/external_gate.rs`). Es el modelo «*indel* como SNP totalmente
  ligado» que propuso el responsable: los *indels* y estructurales pequeñas
  son mendelianos y se heredan como un SNP.
- **La deleción manda sobre lo que borra.** Si una deleción borra bases
  donde hay otro sitio de msprime, las copias que llevan la deleción
  pierden ese otro alelo (la base no existe); las demás lo conservan, y el
  registro sale fundido como hoy. gps lo resuelve antes de entrar en el
  camino de la forma 2, que rechaza dos cambios de una copia que se pisan
  (decisión D2 del 9/11/2026).
- **Microsatélites.** gps decide dónde van y planta el motivo en la
  referencia, como hoy; msprime pone en cada uno mutaciones de su modelo de
  microsatélites, con el número de repeticiones del antepasado igual al de
  la referencia (coherente con V2-7) y una tasa por locus del orden de
  1e-3 a 1e-4 por generación, que puede depender del motivo o de la
  longitud. gps escribe el tracto de cada copia con sus repeticiones. En
  los tractos y sus bases de anclaje la tasa de SNP es cero, para que
  ningún sitio los toque (gps retiraría el tracto). Comprobado con msprime
  1.4.5 el 24/12/2026 (100 kb, 50 individuos, dos tractos de 10 y 15
  repeticiones: alelos de 5 a 20 y de 8 a 16 repeticiones).
- **Lo que no cambia.** El tartamudeo de PCR de las lecturas es un error de
  laboratorio, no una mutación heredada, y sigue como hoy. Las variantes
  privadas siguen como hoy.
- **Con `[founders]` se rechaza** la generación de SNP, *indels* y
  deslizamiento de `[snvs]` y `[microsatellites]` que duplicaría lo que da
  la genealogía sin ligamiento. Lo suministrado (formas 1, 2 y 3) se mezcla
  con los fundadores con las mismas reglas que hoy con la forma 2: lo
  suministrado fija su sitio.

**Límite que se publicaría:** si en un sitio hubo una mutación después de
la que gps convirtió en deleción, la genealogía la da como un alelo más,
aunque biológicamente no puede ocurrir sobre una base borrada. Es raro y
se acepta.

**Por decidir en la especificación (entrega 18):** las claves de las
tasas de *indels*, estructurales pequeñas y microsatélites, y cuáles se
reutilizan de las secciones de hoy; el modelo de microsatélite por omisión
(SMM o TPM) y sus límites de repeticiones; hasta qué tamaño una
estructural es «pequeña», y si las grandes (duplicaciones e inversiones
largas) pueden ir por el mismo camino, que depende de que gps admita sus
genotipos por individuo.

*Alternativa descartada:* que msprime dé solo los SNP y gps siga generando
*indels*, microsatélites y estructurales sin ligamiento con ellos (la
recomendación del 22/12/2026). Más simple, pero pierde justo lo que un
llamador de variantes con ligamiento querría probar.

**Decidido por el responsable el 24/12/2026: la recomendación revisada,
tal como está escrita.**

### V2-6. ¿Recombinación con tasa o con mapa?

*Recomendación del 22/12/2026:* tasa uniforme por base en la 2.0, como el
estudio, y el mapa genético para después, porque «hace falta elegir su
formato y sus coordenadas». El responsable preguntó el 24/12/2026 por qué no
el formato que msprime ya acepta, y la objeción no se sostenía: msprime
lee mapas en formato HapMap (`RateMap.read_hapmap`, comprobado en la 1.4.5:
texto por columnas con la posición en pb y la tasa en cM/Mb o la posición
en cM; hace él la conversión de unidades, lo que quita uno de los riesgos de
error silencioso de la sección 6).

**Decidido por el responsable el 24/12/2026:** tasa uniforme por omisión y
**mapa en formato HapMap opcional**, que gps pasa al ayudante y lee msprime
directamente. Detalles:

- **Un fichero, partido por secuencia.** msprime ignora la columna del
  cromosoma y espera un fichero por contig; el usuario da uno solo, con el
  nombre de la secuencia de gps en esa columna, y el ayudante lo parte.
- **Debe caber en su secuencia.** Un mapa que pase del final de su
  secuencia se rechaza con mensaje claro (el de un cromosoma real hay que
  recortarlo a la ventana simulada); tras su último punto la tasa es cero,
  como hace msprime.
- **Tramos de tasa desconocida** (el formato permite marcar así el
  principio): se rechazan.
- **Con autofecundación** (V2-4), el mapa entero se multiplica por 1−F, como
  la tasa uniforme.
- **Entrega 20**, con una prueba de que el ligamiento cae más deprisa en un
  punto caliente.

### V2-7. ¿Cómo se ponen las bases?

msprime da, en cada sitio, cuántos alelos derivados hay y qué copias llevan
cada uno; las bases que sortea no tienen por qué coincidir con la referencia.

| Opción | Consecuencia |
|---|---|
| **(a) La base de la referencia es siempre la ancestral**; cada derivado recibe otra base, sorteada por gps con su semilla | Igual con referencia simulada y con FASTA; la referencia no se toca; un sitio sobre N se descarta y se cuenta |
| (b) Como el estudio: con referencia simulada, la referencia toma la base ancestral de msprime | Dos reglas según el tipo de referencia; con referencia simulada, gps tendría que reescribirla después de sortearla |

**Recomendación: (a).** Más sencilla, y la referencia sigue siendo la que
gps ya sabe hacer. La composición de los alelos derivados sigue la de la
referencia (o uniforme: a fijar en la especificación).

**Decidido por el responsable el 24/12/2026: (a)**, y las bases derivadas
se sortean con el perfil de sustituciones que gps ya tiene
(`substitution_profile`: uniforme o la aproximación humana), no con la
composición de la referencia.

### V2-8. ¿Qué Python y cómo se garantiza la reproducibilidad?

| Opción | Consecuencia |
|---|---|
| **(a) gps ejecuta el ayudante con `uv`** fijando las versiones (`uv run --with msprime==X --with tskit==Y`): uv descarga y guarda en caché el entorno exacto la primera vez | Mismo resultado en cualquier máquina con uv, sin que el usuario gestione entornos; necesita uv y red la primera vez |
| (b) gps usa el Python que el usuario indique (`[founders] python = …` o una variable de entorno) y comprueba las versiones | Sin uv, pero la reproducibilidad depende del entorno del usuario; gps avisaría si las versiones no son las probadas |

**Recomendación: (a) por omisión, con (b) como alternativa**: con la clave
`python`, gps usa ese intérprete y anota sus versiones, avisando si no son
las probadas. En los dos casos, `scenario.json` anota las versiones, y la
guía dice que la misma semilla da los mismos bytes **con las mismas
versiones** de msprime y tskit.

**Decidido por el responsable el 24/12/2026: (a) por omisión, con la clave
`python` como alternativa.**

### V2-9. ¿Se publica la genealogía?

**Recomendación:** sí, opcional (`[output] trees = true`): el ayudante guarda
el fichero `.trees` de tskit de cada secuencia, con la historia completa de
cada SNP. Cuesta casi nada (lo escribe tskit), es lo que más vale para un
usuario que quiera calcular otros estadísticos, y es un juez barato: los
genotipos de gps deben coincidir con los del `.trees`. Antes de la
autofecundación, eso sí: el retoque de la segunda copia no está en el
`.trees`, y la guía lo dice.

**Decidido por el responsable el 24/12/2026: sí, opcional.** La guía dice
las tres cosas que el `.trees` no recoge: las bases (gps las sortea, V2-7),
los alelos convertidos en *indels* o estructurales (V2-5) y el retoque de la
autofecundación (V2-4). El juez de identidad compara qué copias llevan cada
alelo derivado, no las bases, y antes del retoque; los microsatélites sí
están en el `.trees`, con sus repeticiones.

### V2-10. ¿A qué escala?

gps se diseñó para genomas de menos de 1 Mb; el estudio usa 200 secuencias
de 100 kb (20 Mb). msprime con secuencias largas, muchos individuos y mucha
recombinación crece deprisa, y no está medido por encima de 100 kb.

**Recomendación:** medir antes de especificar (entrega 18, primer paso):
msprime y el camino completo de gps con 1, 10 y 50 Mb, 100, 1000 y 5000
individuos, con los parámetros del tomate y con unos humanos de referencia.
Con las cifras se fijan los avisos (como los de 10 Mb y 1000 individuos de
hoy) y se dice en la guía qué es razonable.

**Decidido por el responsable el 24/12/2026: medir primero, con esos
tamaños.** Antes de medir se avisa al estudio, que comparte la máquina.

---

## 6. Validación

Hay tres niveles, y el defecto recurrente número uno del proyecto (pruebas
que no pueden fallar) obliga a demostrar cada prueba **fallando** contra su
variante defectuosa.

1. **Identidad**: con los mismos parámetros y semillas, los genotipos que
   gps escribe en la verdad coinciden con los que msprime da en el `.trees`
   (V2-9). Es exacta y no estadística.
2. **Estadísticos contra lo esperado**, en pocos casos con semillas fijas y
   tasa de falsa alarma declarada: número de sitios segregantes (Watterson),
   espectro de frecuencias, F realizada con autofecundación (s/(2−s)),
   ligamiento nulo entre secuencias, diferenciación entre dos poblaciones
   que se separaron; con V2-5, la proporción de *indels* entre los alelos
   derivados, el ligamiento entre un *indel* y los SNP vecinos y la
   varianza de repeticiones de cada microsatélite. Mutar la tasa por un
   factor 2 debe hacerlos fallar.
3. **Contra el estudio**: el estudio puede generar los mismos fundadores con
   su generador y con gps 2 y comparar sus distribuciones con su propia
   medida. Es un juez independiente que ya existe; se le pediría como
   petición, no se reproduciría aquí.

**Riesgos de error silencioso** (los de la propuesta del 05/11, sección 8,
que siguen vigentes): coordenadas desplazadas una base; unidades de
recombinación (por base o cM/Mb); copias agrupadas en individuos de forma no
aleatoria; migración al revés (msprime la da hacia atrás en el tiempo y
demes hacia delante); semillas que se cruzan entre secuencias.

**Integración continua:** tendrá que instalar uv (o Python con msprime) para
las pruebas de los fundadores. Con el historial de la CI en rojo sin que
nadie lo viera (septiembre a octubre de 2026), las pruebas que necesitan
msprime deben **fallar** si falta, no saltarse.

---

## 7. Entregas propuestas

| Entrega | Qué trae | Cambia la salida sin `[founders]` | Versión |
|---|---|---|---|
| **18. Medida y especificación** | Medidas de V2-10 (msprime solo y el camino completo por la forma 2); especificación de la sección de fundadores, con las decisiones tomadas | No | — |
| **19. Una población** | Sección `[founders]` con un modelo demes, el ayudante con uv, lectura binaria de sitios y genotipos, bases (V2-7), verdad y lecturas por el camino de la forma 2; `scenario.json` con modelo y versiones; identidad contra el `.trees` (V2-9); pruebas estadísticas de una población | No | 2.0.0-alfa.1 |
| **19b. Todo ligado** | *Indels* y estructurales pequeñas convertidos desde alelos de msprime, «la deleción manda», microsatélites con el modelo de msprime (V2-5); sus pruebas | No | 2.0.0-alfa.2 |
| **20. Varias poblaciones** | Divisiones, migración y cambios de tamaño del modelo demes (msprime los hace; lo nuevo es el reparto en `[[populations]]` y sus pruebas); huecos `{{nombre}}` y su uso en `gps batch`; mapa de recombinación HapMap opcional (V2-6) | No | 2.0.0-alfa.3 |
| **21. Autofecundación** | `selfing` por población (V2-4), con su prueba de la F realizada | No | 2.0.0-alfa.4 |
| **22. Cierre** | Guía (sección nueva y ejemplos, empezando por el del tomate), banco con fundadores, revisión de cierre, correcciones | No | **2.0.0** |

Cada entrega sigue el ciclo por hito de `CLAUDE.md`: implementador Opus,
una revisión adversarial Fable sobre la entrega entera, correcciones y
puerta completa por el agente raíz. La entrega 18 es de texto y medida: la
hace el agente raíz.

**Lo que se deja fuera de la 2.0**, con destino: ajuste a un VCF real (el
estudio; V2-3); estructurales
grandes ligadas, si gps no admite sus genotipos por individuo (se comprueba
en la entrega 18; V2-5); selección (msprime no la hace; necesitaría SLiM);
conversión génica.

---

## 8. Qué necesito del responsable

1. ~~Las diez decisiones de la sección 5~~: tomadas el 24/12/2026 (V2-5 y
   V2-6 con cambios respecto a la recomendación inicial; V2-7 con el perfil
   de sustituciones de gps).
2. Si el estudio debe saberlo ya: si gps 2 le sirve, podría dejar de
   mantener su generador y pasar a ser el juez independiente (sección 6,
   nivel 3). Su lote largo sigue con gps 0.7.0 y no se toca.
3. Permiso para lanzar la entrega 18 (medidas y especificación), que no
   cambia el programa.
