# Especificación del simulador de genomas y poblaciones

- **Versión:** 0.2
- **Estado:** contrato F5 sintético reconstruido; implementación F5 pendiente
- **Fecha:** 1 de septiembre de 2026
- **Fuentes disponibles:** `README.md`, información confirmada por el usuario y
  la decisión posterior de usar Rust recogida en
  [hoja-de-ruta-0.1.md](./hoja-de-ruta-0.1.md)

## 1. Estado y finalidad del documento

**Simplificación transversal de F2 (21 de agosto de 2026).** F2 adopta el
mismo modelo de confianza local mínimo que cerró F1. La persona usuaria, el
repositorio y el directorio privado de trabajo no se consideran adversarios.
Las entradas externas se validan y los fallos accidentales se diagnostican,
pero F2 no añade defensas frente a manipulación local activa, carreras hostiles,
funciones de entorno inyectadas ni sustituciones deliberadas de ficheros. Ese
endurecimiento solo se evaluará en F9 si el modo de distribución lo necesita.

La aplicación Marimo de F2 es una interfaz local para editar la configuración
que F2 realmente consume, invocar el binario Rust y mostrar diagnósticos y
resúmenes. No crea un protocolo de seguridad, un sistema de expedientes por
paso ni modelos de escenarios futuros. La vía directa usa un único TOML general;
los documentos de escenario se incorporarán en la primera fase que tenga un
consumidor biológico real. Esta decisión prevalece sobre cualquier detalle
técnico anterior que anticipase esas capacidades en F2.

Este documento define el objetivo general y los requisitos funcionales
confirmados para v1. Las elecciones técnicas pendientes se separan del contrato.

La versión 0.1 sigue siendo un borrador documental. Sus requisitos son
obligatorios y las 27 preguntas funcionales de la revisión anterior están
resueltas. La ampliación del 10 de agosto de 2026 confirma la referencia
reducida y la aplicación Marimo; la revisión del 12 de agosto resuelve matrices
y espectros SNV; la corrección F5 posterior sustituye DTC-055 por DTC-089 y
resuelve los haplotipos sintéticos. Aún deben planificarse las representaciones que siguen
abiertas y convertirse los ACE en pruebas.

**Corrección de alcance F2 posterior al cierre F1.** F1 quedó cerrado en
`e14705a` con cierre documental `efca265` y no contiene vía, ploidía, reglas,
escenarios, eventos ni relaciones de resolución futuras. F2 introduce el
TOML general del recorrido directo y solo los campos que consume. Usa
internamente `scenario_id = "direct"`, literal reservado que no representa
biología ni puede escribir la persona usuaria. Se observa en configuración
efectiva, manifiesto general y contexto RNG. Los escenarios se aplazan a su
primer consumidor real. F2 prueba instalación desde repositorio y arranque
local de Marimo; `.tar.gz`, OCI y plataforma oficial se reservan a F9.
El aprovisionamiento inicial explícito mediante `uv sync --frozen` puede usar
Internet únicamente para descargar las dependencias exactas resueltas por
`uv.lock`. Una vez creado el entorno, el arranque y el uso normal de Marimo y
del simulador no consultan la red ni dependen de servicios remotos. La
instalación distribuible sin descarga previa sigue reservada a F9.

**Indels pequeños con frecuencia poblacional (3 de noviembre de 2026).** Por
decisión del responsable del 27/10/2026, la matriz poblacional de F2.2 admite,
además de SNV, *indels* pequeños compartidos por la población —en la matriz
suministrada, en la reutilizada y en la generada—, y la población fundadora de
F5 admite sitios *indel* cuando su perfil los declara. Las decisiones se
cerraron el 28/10 y el 3/11/2026 y están registradas en la sección 3 de
[plan-implementacion-indels-poblacionales-0.1.md](./plan-implementacion-indels-poblacionales-0.1.md).
Cambian ACE-10, ACE-116, ACE-121 (una nota), REQ-IND-04, REQ-IND-09, REQ-IND-60 a REQ-IND-66,
REQ-CONF-128, REQ-CONF-129, REQ-CONF-143, REQ-MAN-91, REQ-MAN-95, REQ-MAN-98,
REQ-VAL-55, REQ-VAL-60, REQ-VAL-64, REQ-UI-14, REQ-EVO-42, REQ-EVO-74,
REQ-EVO-75 y REQ-EVO-77, y se añaden REQ-IND-69 a REQ-IND-71; cada requisito
cambiado lleva una nota fechada con lo que decía antes o con lo que se le
añadió. **El nombre `population_snvs`** —de la tabla
del documento general, de los ficheros publicados y de los identificadores—
**se conserva**, porque cambiarlo movería los bytes de toda ejecución: desde
esta fecha, «matriz SNV» o «matriz de frecuencias SNV» designa la **matriz de
variantes pequeñas**, que contiene SNV e *indels* pequeños. Estos requisitos se
redactaron en la entrega 0 del plan, **los aprobó el responsable el 03/11/2026 en
la revisión de esa entrega** y no están implementados: los implementan los pasos
F2.2.14 a F2.2.40 del plan. No se añade un criterio de aceptación propio
(el ACE-122 que el plan proponía como opcional): la ampliación se acepta con los
ACE que modifica.

**Microsatélites al azar en genomas simulados (6 de noviembre de 2026).** Una
referencia simulada al azar casi no tiene microsatélites: la revisión por casos
de uso del 05/11/2026 midió unos 100 loci detectados por megabase, frente a
unos 725 en el tomate. Por decisión del responsable del 06/11/2026, que cerró
las trece decisiones de la sección 3 de
[plan-implementacion-microsatelites-azar-0.1.md](./plan-implementacion-microsatelites-azar-0.1.md)
en su opción recomendada, el generador de la referencia simulada puede
**plantar tractos al azar** —puros, con los motivos y densidades de una tabla
declarada— antes del relleno, como ya planta los de los loci declarados, y la
detección los encuentra después como a cualquier otro. Solo se planta en la
referencia simulada: **no existen loci de repetición nuevos «por individuo»**,
porque contradirían las tres etapas de REQ-REF-38 (un microsatélite variable
tiene que estar en la referencia), y esa idea pasa a DTF-076. Un tracto
plantado al azar que la detección no encuentra **se publica y la ejecución
sigue**. Cambian REQ-REF-19, REQ-REF-38, REQ-REF-40, REQ-CONF-56, REQ-IND-34,
REQ-IND-55 y REQ-UI-17, y se añaden REQ-CONF-144, REQ-MAN-99, REQ-VAL-65 y
ACE-122 (el número que el plan de *indels* reservaba para un criterio opcional
que no se añadió, y que por tanto estaba libre); cada requisito cambiado lleva
una nota fechada con lo que decía antes.
La decisión técnica es DTC-108. Estos requisitos se redactaron en la entrega 0
del plan y **los aprobó el responsable el 07/11/2026** en la revisión de esa
entrega; todavía no están implementados.

**Comparación pareja a pareja de las lecturas finales (27 de octubre de
2026).** REQ-VAL-03 pedía que cada ejecución reconstruyera de forma
independiente cada pareja final del FASTQ y la comparara con la esperada antes
de destruir las claves técnicas transitorias. El responsable decide que esa
comparación **no se repita en cada ejecución**, por su coste en tiempo y por el
código permanente que añadiría al programa, y que se garantice con una
**prueba obligatoria del proyecto**: una batería de escenarios que combinan
todas las transformaciones autorizadas, juzgada por un oráculo escrito aparte
del productor (DTC-101). Se acepta expresamente lo que eso pierde: una
combinación de configuración que la batería no contemple y que fallara no se
detectaría en la ejecución del usuario. La ejecución conserva sus demás
comprobaciones del FASTQ final (formato, identidades, huellas y recuentos).

**Detección de microsatélites sobre la referencia final (28 de octubre de
2026).** El hito F6.4.a se desarrolla con un **modo único**: la detección se
activa por la presencia de la sección de microsatélites (REQ-CONF-142), que
declara el deslizamiento común; con ella se detectan los loci de la referencia
final de la simulación —suministrada, con tractos insertados o simulada con
tractos plantados— y los loci que el usuario declare solo ajustan parámetros y
deben coincidir con uno detectado (REQ-REF-38 a REQ-REF-40); sin la sección no
hay microsatélites. **Se retira el régimen anterior de loci declarados sin
detección.** Los criterios finos de detección y la forma de publicar el
catálogo son **provisionales**: se fijan en la pausa de decisión que cierra la
medición sobre el tomate reducido (plan
[plan-implementacion-deteccion-microsatelites-0.1.md](./plan-implementacion-deteccion-microsatelites-0.1.md)).
La etiqueta `v0.2.0-test` es una versión de prueba, no una publicación: los
esquemas y formatos se retocan en su versión actual (DTC-036).

La sección 4 es la fuente normativa de requisitos funcionales. Las secciones 2,
5 y 6 los resumen y la sección 7 propone criterios de aceptación preliminares.
Si una redacción resumida difiere de un requisito identificado, prevalece el
requisito y debe corregirse el resumen. Esta regla aclara la fuente que debe
consultarse; no autoriza a ignorar contradicciones entre requisitos.

La cobertura completa REQ→ACE→fase→prueba se mantiene, sin repetir el contrato,
en [trazabilidad-requisitos-0.1.md](./trazabilidad-requisitos-0.1.md).
Toda capacidad funcional aplazada se identifica y encamina en
[registro-ampliaciones-futuras-0.1.md](./registro-ampliaciones-futuras-0.1.md);
las menciones de futuro de este documento heredan el DTF asociado a su rango de
requisitos.

El núcleo del sistema se desarrollará en Rust. Esta elección ya está confirmada
para el producto y no determina por sí sola la arquitectura, los *crates*, la
versión del lenguaje, los formatos, los esquemas ni los algoritmos.

**Convención documental de planificación.** Todo plan nuevo o ampliación de un
plan posterior al 14 de agosto de 2026 debe identificar cada paso mediante la
coordenada jerárquica completa de su hito en la hoja de ruta. Por ejemplo, los
pasos del hito F6.1 serán `F6.1.1`, `F6.1.2`, etc.; si un paso necesita una
subdivisión verificable, usará `F6.1.1.1`, sin reiniciar la numeración con
letras o números locales ambiguos. Pausas, evidencias, revisiones y matrices
deben citar el mismo identificador. Los planes F1 y F2 ya iniciados conservan
sus identificadores históricos para no romper la trazabilidad existente; esta
excepción no se extiende a planes nuevos.

## 2. Objetivo del proyecto

El sistema debe generar una colección coherente de datos genómicos simulados a
partir de un fichero general de configuración. Cuando se use la vía evolutiva o
la vía de familias y poblaciones segregantes, el fichero general referenciará
además un fichero de configuración poblacional propio del escenario. La colección
generada estará formada por una o más referencias, cada una guardada en un único
fichero FASTA, los estados genotípicos completos que sean obligatorios para la
vía utilizada, el historial necesario para reconstruir su procedencia,
copias de las configuraciones utilizadas, un manifiesto general y, cuando haya
eventos, un manifiesto por evento. Cada salida asociada a una observación debe
solicitarse mediante un evento
explícito. Dentro de un evento que active alineamientos, el valor predeterminado
será generar CRAM mediante el modo realista; este modo conserva un FASTQ final
—o una pareja de FASTQ— y un resumen técnico agregado por grupo de lectura
antes de mapearlos. La configuración podrá solicitar un VCF de verdad
sin activar FASTQ, BAM ni CRAM. El modo directo de alineamientos sintéticos
queda aplazado en DTF-051.

El uso principal es preparar datos para probar programas de detección y
genotipado de SNP. Por ello, cuando un evento solicita alineamientos sin
sustituir los valores predeterminados, simula las lecturas desde los haplotipos,
aplica la contaminación y los errores de demultiplexado, conserva el FASTQ final
resultante y mapea esas mismas lecturas para generar CRAM. Una ejecución sin
eventos no genera por omisión ninguna salida asociada a eventos y conserva el
resultado mínimo obligatorio.

El sistema debe poder representar por separado la contaminación biológica,
producida al mezclar material o lecturas de otras fuentes, y la contaminación
técnica entre muestras procesadas en una misma tanda de secuenciación o conjunto
de bibliotecas multiplexadas. Multiplexar consiste en secuenciar juntas varias
bibliotecas y distinguir después sus muestras mediante índices.

Cada evento que genere FASTQ, BAM o CRAM constituye un experimento de
secuenciación independiente y es el único experimento de ese evento, sin una
identidad adicional. Contiene exactamente una tanda de secuenciación y una
biblioteca por individuo seleccionado. Todas las bibliotecas se procesan juntas
en esa tanda y comparten la única tecnología, el único perfil y, cuando se
generan alineamientos, el único mapeador del evento. Un evento que solo
materialice verdad genotípica o VCF no constituye un experimento de
secuenciación y no tiene tecnología, perfil, biblioteca, tanda ni mapeador. Una
misma ejecución biológica puede contener varios eventos con tecnologías,
perfiles o mapeadores distintos, pero no reutiliza FASTQ entre ellos ni tiene
como objetivo comparar mapeadores.

La primera entrega técnica F4 simulará exclusivamente secuenciación del genoma
completo (WGS, *whole-genome sequencing*) de DNA genómico con el perfil corto
Illumina *paired-end* incorporado. El modo Illumina *single-end* queda aplazado
en DTF-057. La preparación de biblioteca **predeterminada** es sin PCR; F4
admite además, por elección expresa, una preparación WGS **amplificada por
PCR** con sus duplicados, su sobrerrepresentación estocástica y su sesgo de
composición configurable. El perfil de sesgo GC calibrado con datos reales, los
duplicados ópticos y de agrupación y el marcado de duplicados quedan aplazados
en DTF-056 y DTF-055. Sobre escenarios que declaran loci de repetición, la
preparación amplificada añade el tartamudeo heredable por linaje de la PCR y
exige el tartamudeo de base activo (REQ-CONF-138, REQ-DAT-82). PacBio HiFi, Oxford Nanopore y PacBio CLR quedan para
futuras ampliaciones con el fin de reducir el alcance inicial y aplazar perfiles
de error más complejos. Esta
decisión de alcance no presupone que una tecnología moderna sea incapaz de
detectar SNP.

F4 materializa inicialmente una sola población seleccionada mediante un único
evento técnico. No acepta varios eventos técnicos ni mezcla varias poblaciones
en la misma ejecución F4. Ambas extensiones quedan aplazadas en DTF-050.

Antes de aplicar sesgos o degradaciones, cada copia o haplotipo contribuirá a las
lecturas en proporción a su dosis y a la ploidía. Las diferencias de soporte
entre alelos aparecerán únicamente por el muestreo aleatorio, la cobertura, los
errores, el mapeo y los demás efectos ya admitidos. La primera versión no forzará
un sesgo de biblioteca a favor de un alelo ni la pérdida completa de un alelo.

El simulador será agnóstico del organismo: no incorporará supuestos funcionales
fijos sobre una especie concreta. La primera versión priorizará ejemplos
pequeños, controlados y reproducibles para probar casos concretos. Los escenarios
grandes o complejos deberán seguir siendo posibles por diseño, pero su
optimización será una prioridad secundaria.

La referencia inicial podrá ser simulada por el programa según la configuración
o proceder de un FASTA real suministrado como entrada. Un genoma podrá tener uno
o varios cromosomas o *scaffolds*. Un *scaffold* es una secuencia que organiza
y orienta fragmentos ensamblados y que puede contener regiones cuya secuencia
exacta no se conoce. La cantidad y el tamaño de estas secuencias, y por tanto el
tamaño total del genoma, podrán variar mediante la configuración cuando la
referencia inicial sea simulada. El único FASTA de cada referencia podrá
contener uno o varios de estos cromosomas o *scaffolds*.

Un FASTA real suministrado también podrá originar una referencia reducida para
casos de prueba manejables. El sistema seleccionará regiones aleatorias
reproducibles, conservará su cromosoma de origen y orden relativo y entregará
un mapa completo entre coordenadas derivadas y originales. Esta reducción no es
captura dirigida ni una simulación WGS de representación reducida: transforma
la referencia de entrada antes de crear individuos u observaciones.

Toda capacidad configurable de v1 deberá poder autorizarse y lanzarse desde una
aplicación Marimo además de mediante TOML y el binario de línea de órdenes. La
aplicación será otra forma de crear el mismo conjunto TOML y ejecutar las mismas órdenes;
no definirá reglas biológicas distintas ni sustituirá la configuración efectiva
o los manifiestos como autoridad.

Una referencia estructural es una nueva referencia creada a partir de otra
referencia disponible previamente. Solo se diferencia de su referencia de
origen por las duplicaciones, deleciones, inversiones y translocaciones
solicitadas. El sistema debe poder mantener disponibles dos o más referencias
estructurales y conservar el origen y los cambios de cada una.

La verdad conocida es la información exacta, definida durante la simulación,
sobre los genotipos reales de los individuos simulados. El VCF de verdad debe
construirse desde ese estado genotípico y recoger esos genotipos cuando se
solicite como salida; nunca debe inferirlos a partir de FASTQ, BAM o CRAM. Cada
muestra corresponde a un individuo simulado. Su estructura puede corresponder a
cualquiera de las referencias disponibles, pero su BAM o CRAM puede estar
mapeado contra otra referencia disponible.

La ploidía será configurable globalmente y por cromosoma o *scaffold*. Para una
secuencia dada, todos los individuos de la ejecución tendrán la misma ploidía.

Los individuos podrán contener SNP, inserciones o deleciones pequeñas (*indels*),
variantes estructurales y repeticiones en tándem respecto a su referencia.
Podrán crearse directamente, mediante la evolución configurada de una población
inicial o mediante uno o más eventos de autofecundación o cruzamiento sexual.

La coherencia de las salidas no exige que todos los archivos utilicen una misma
referencia. En este documento, un conjunto es la agrupación formada por los BAM
o CRAM de todas las muestras incluidas y, cuando se solicite, el VCF de verdad
correspondiente, expresados respecto a una única referencia de mapeo. La
configuración podrá seleccionar una o varias referencias disponibles. Para cada
referencia seleccionada se generará un conjunto independiente y todos los
conjuntos contendrán las mismas muestras. Los FASTQ del modo realista pertenecen
al evento y, dentro de él, se mapean contra todas las referencias seleccionadas.
Nunca se mezclarán en un conjunto archivos o datos que utilicen referencias
distintas. Los identificadores biológicos de muestra se mantienen entre
conjuntos, pero los registros y los identificadores de variante son locales a
cada referencia y no se relacionan registro a registro.

El manifiesto debe dejar constancia de lo que ocurrió en cada ejecución. Debe
permitir conocer la vía de creación, los ficheros de configuración utilizados,
los parámetros realmente aplicados, el origen y los cambios de las referencias,
y los nombres y las rutas de los archivos generados.

V1 tiene un único contrato obligatorio de trazabilidad. No ofrece niveles de
detalle configurables ni reduce automáticamente la verdad, la procedencia o los
metadatos exigidos cuando aumenta el tamaño del escenario. La escala solo puede
cambiar qué materializaciones y salidas solicita la persona usuaria antes de
ejecutar, nunca el contenido mínimo de una salida ya activada.

## 3. Fuera del alcance del proyecto

La ejecución local de v1 no intenta defenderse de una persona con acceso de
escritura simultáneo al directorio privado de trabajo o al mismo sistema de
ficheros. Las entradas proporcionadas por la persona usuaria sí se consideran
no confiables y deben validarse antes de usarse. Una vez copiadas o generadas
dentro del provisional privado, el programa protege los datos frente a errores
de entrada, fallos propios, interrupciones y corrupción accidental mediante
estados, tamaños, SHA-256 y publicación atómica. La defensa adicional frente a
manipulación local activa mediante enlaces físicos o simbólicos, sustitución de
ficheros o carreras TOCTOU pertenece al endurecimiento de despliegue y
publicación de F9; no forma parte de la reproducibilidad científica de F1.

Este proyecto se limita a generar los datos simulados y su verdad conocida. No
ejecutará programas externos de detección y genotipado de SNP, denominados *SNP
callers*. Tampoco comparará sus resultados con la verdad conocida, calculará
medidas de eficacia o fiabilidad ni evaluará herramientas externas.

La ejecución de esas herramientas, la comparación de resultados y su evaluación
pertenecerán a otro proyecto (DTF-024). Ese proyecto podrá utilizar los datos y el VCF de
verdad generados por este simulador, pero no forma parte de esta
especificación.

También quedan fuera de alcance la llamada de variantes y genotipos, la
imputación de genotipos ausentes, el faseado inferido y la corrección de
genotipos a partir de lecturas o alineamientos. Esas operaciones corresponden a
programas externos (DTF-024). La cobertura, la contaminación, los errores, la calidad y
la ambigüedad del mapeo solo afectan a FASTQ, BAM o CRAM y no modifican la verdad
genotípica simulada.

En esta primera versión quedan fuera de alcance las diferencias de ploidía del
mismo cromosoma o *scaffold* entre individuos, incluidos los modelos de
cromosomas sexuales con ploidía individual distinta y las aneuploidías
individuales. Podrán estudiarse como trabajo futuro (DTF-003).

También quedan fuera de alcance los datos crudos del instrumento de
secuenciación, sus señales, los archivos BCL y la generación detallada de
lecturas de índice i5 o i7. La contaminación técnica se representará mediante
el efecto final del demultiplexado, no mediante la simulación completa del
instrumento (DTF-025).

La primera versión no modela carriles de secuenciación ni crea un carril
implícito. Tampoco permite varias tandas dentro de un evento ni varias
bibliotecas del mismo individuo dentro de ese evento. Dividir una tanda en
carriles, repartir una biblioteca entre varios carriles o tandas y representar
réplicas de biblioteca del mismo individuo queda para futuras ampliaciones
(DTF-012).

También quedan para futuras ampliaciones las reglas específicas que apliquen
sustituciones individuales a descendientes todavía no creados y la
preasignación de sus identificadores (DTF-013). En v1, seleccionar un descendiente después
de crearlo solo lo elige para una operación posterior; no cambia los parámetros
que intervinieron en su creación.

En esta versión también quedan fuera de alcance las lecturas quiméricas formadas
por fragmentos de individuos o bibliotecas diferentes. Los intercambios de
lecturas entre muestras se representan exclusivamente mediante contaminación o
errores de demultiplexado (DTF-026).

Quedan para futuras implementaciones los paneles dirigidos, la secuenciación de
amplicones obtenidos por PCR, la genotipificación por secuenciación (GBS,
*genotyping-by-sequencing*) y los demás protocolos de captura o reducción de
representación (DTF-002). Los duplicados de PCR de una biblioteca WGS amplificada sí
pertenecen al alcance: son un artefacto de su preparación, no una secuenciación
dirigida por PCR.

También se aplazan los modelos explícitos de desequilibrio alélico de biblioteca
y pérdida alélica completa (*allele dropout*). El desequilibrio alélico es un
soporte de lecturas desproporcionado respecto a la dosis; la pérdida alélica
completa es la ausencia de lecturas de un alelo que sí existe en el genotipo.
No deben confundirse con variaciones aleatorias del soporte ni con el
desequilibrio de ligamiento entre loci (DTF-027).

La primera versión usa generaciones discretas y no solapadas. No modela edades,
supervivencia entre generaciones ni reproducción entre cohortes distintas.
Tampoco incluye selección por fecundidad, selección poligénica o epistasis,
elección de pareja por parentesco, distancia genética o genotipo, ni tasas de
mutación SNP dependientes del contexto de bases vecinas (DTF-028 y DTF-029).

En este modelo, un cambio demográfico de N no elimina individuos de una
generación que ya existe. Fija el número objetivo de descendientes que formarán
la generación siguiente. Los individuos de la generación actual solo pueden
actuar como progenitores y dejan de ser población activa cuando los sustituye su
descendencia.

La primera versión tampoco modela un componente ambiental del carácter
cuantitativo ni un parámetro de heredabilidad. La heredabilidad describe qué
parte de la variación observada de un carácter se asocia con diferencias
genéticas en una población. Estos modelos quedan para futuras ampliaciones
(DTF-030). En
esta versión, el valor del carácter usado para seleccionar coincide con el valor
genético asignado al genotipo o a la combinación de dosis.

La selección cuantitativa de la primera versión es exclusivamente direccional:
puede favorecer valores mayores o valores menores del carácter. Quedan para
futuras ampliaciones la selección estabilizadora, que favorece valores próximos
a un óptimo intermedio, y la selección disruptiva, que favorece ambos extremos
frente a los valores intermedios (DTF-006).

El único locus de selección de v1 debe ser un SNP bialélico presente exactamente
una vez en cada copia haplotípica aplicable. La selección sobre *indels*,
repeticiones, inserciones, variantes estructurales, loci multialélicos o loci con
número variable de copias queda para futuras ampliaciones (DTF-019).

La primera versión no modela elementos transponibles (TE) como clase funcional.
No admite catálogos, familias, actividad, movilización, mecanismos de copiar o
cortar y pegar, reglas de destino ni metadatos específicos de TE. Un FASTA real
se trata como una secuencia de bases sin anotación TE. Copiar una región
preexistente se representa como duplicación segmentaria genérica y añadir una
secuencia nueva, como inserción genérica. Todo modelado específico de TE queda
para futuras ampliaciones (DTF-007).

También quedan para versiones futuras las distribuciones de recuentos de
variantes aleatorias distintas de Poisson, incluidas opciones como la binomial
negativa o la Poisson inflada con ceros, y los modelos de mutación de repeticiones
en tándem que permitan saltos de varias unidades. V1 no acepta esos parámetros
ni reserva para ellos una semántica implícita (DTF-014 y DTF-015).

Los órdenes generacionales alternativos y los grafos configurables de
dependencias entre procesos quedan para versiones futuras. V1 conserva un orden
único; desactivar una etapa opcional solo la omite y no desplaza las demás
(DTF-022).

La calibración empírica automática desde datos reales queda completamente fuera
de v1. El sistema no acepta FASTQ y referencia para estimar un perfil, no
infiere tecnología ni parámetros desde esos datos y no genera ni reutiliza
ficheros de perfil empírico. Se mantienen los perfiles tecnológicos
incorporados y versionados para lecturas cortas tipo Illumina, así como las
sustituciones explícitas de parámetros ya permitidas. PacBio HiFi queda
aplazado en DTF-049. Una futura
ampliación deberá definir el contrato mínimo de entrada, el esquema del
artefacto, las métricas y umbrales de fiabilidad, la separación entre variantes,
errores, regiones ambiguas y errores de mapeo, y las reglas de reutilización
(DTF-016). La misma ampliación reserva materializar el VCF poblacional de 1000
Genomes u otras fuentes para producir perfiles empíricos exactos; F2 solo
incluye las aproximaciones compactas publicadas de DTC-068.

En reproducción sexual genérica quedan para futuras versiones las ploidías
impares, los multivalentes, la doble reducción y la preferencia de apareamiento
por subgenoma. También se aplazan la interferencia entre entrecruzamientos, la
reproducción de heterocigotos estructurales, los emparejamientos complejos, la
compatibilidad parcial, la recombinación limitada a intervalos colineales entre
estructuras distintas, los gametos desequilibrados y la fertilidad reducida.
Los modelos automáticos de F para ploidías distintas de 2, los
modelos específicos de herencia polisómica o disómica y sus estimadores de F
realizado quedan para futuras ampliaciones (DTF-004, DTF-005, DTF-020 y
DTF-021).

La primera versión solo modela entrecruzamientos como recombinación. La
conversión génica queda para futuras versiones y no debe confundirse con una
translocación no recíproca. También quedan fuera la distorsión de segregación y
el impulso meiótico (*meiotic drive*), que alteran la probabilidad de transmitir
alelos o copias y son distintos de la selección de viabilidad (DTF-005 y
DTF-031).

La reproducción de la primera versión se limita a autofecundación y cruzamiento
sexual. La reproducción clonal, la apomixis y la producción de dobles haploides
quedan para futuras ampliaciones. Tampoco se modelan cruces recíprocos, herencia
citoplasmática ni efectos maternos o paternos; los parentales son simétricos y no
se asignan sexos (DTF-032).

La primera versión tampoco reproduce entre sí individuos cuya estructura se
describa respecto a referencias estructurales distintas. Definir la referencia
de la descendencia, la identidad común de los loci y los mapas de recombinación
entre esas referencias queda para futuras ampliaciones (DTF-011). Esta exclusión no impide
mantener subpoblaciones reproductivamente aisladas basadas en referencias
distintas ni mapear un mismo individuo contra varias referencias disponibles.

La composición de variantes estructurales anidadas o de eventos que modifican
una estructura creada previamente en la misma copia haplotípica y su linaje
queda para versiones futuras (DTF-033). Esta exclusión no impide eventos no solapados o
adyacentes en un mismo haplotipo ni solapamientos situados en haplotipos
distintos.

Quedan también para futuras versiones las inserciones antes de la primera base o
después de la última; las deleciones terminales o de secuencias completas; las
inversiones terminales o de secuencias completas; las translocaciones terminales
o de cromosomas o *scaffolds* completos; y los cambios de ploidía o pérdidas
cromosómicas asociados. En una duplicación parcial dentro de la misma secuencia,
también queda fuera insertar la copia dentro de su intervalo fuente. Esta
prohibición no afecta a la excepción confirmada para una fuente que abarque la
secuencia completa (DTF-034). **Corrección funcional de F5, 31 de agosto de
2026:** F5 genera bloques haplotípicos desde frecuencias alélicas y un perfil
objetivo `r²(d)` por distancia física. Calcula D y `r²`, no calcula D', y
rechaza paneles o haplotipos aportados. REQ-EVO-40/43/44/74–77 y DTC-089
contienen la definición completa; DTF-035 conserva únicamente extensiones
posteriores de LD no definidas por ese contrato.

El VCF de verdad predeterminado no pretende describir posiciones invariantes ni
emitir bloques gVCF (DTF-036). La representación completa de genotipos y haplotipos
corresponde al fichero estructurado obligatorio de verdad.

Los lotes de varias ejecuciones completas quedan fuera de v1 (DTF-037). Una
futura ampliación podrá solicitar X réplicas de la misma configuración, pero
cada réplica será una ejecución normal e independiente, con referencia
aleatoria o derivada, individuos, poblaciones, eventos técnicos y salidas
propios según la vía; también tendrá ID, semilla raíz, subsemillas, directorio y
manifiesto propios. El lote necesitará identidad y resumen, reproducción completa
desde la misma raíz/configuración, estabilidad de prefijo al aumentar X y estado
por réplica, sin presentar un lote incompleto como completo. Esta capacidad solo
podrá definirse después de que existan las vías F3–F8 y deberá incorporarse a
Marimo cuando se implemente; no añade cardinalidad de referencias a F1.6 ni
controles a F2.0.

La conversión de VCF poblacionales a la matriz canónica `alt_af` queda como
utilidad auxiliar futura (DTF-038); F2 no acepta VCF como fuente de frecuencias
ni infiere estas desde genotipos, `AC/AN`, MAF o frecuencia derivada. También se
aplaza la generación aleatoria de loci SNV multialélicos (DTF-039). F2 sí admite
varios `ALT` en una matriz suministrada que supere sus comprobaciones.

## 4. Requisitos confirmados

### 4.1. Ficheros de configuración de entrada

Un fichero estructurado organiza la información en campos y grupos que un
programa puede identificar y leer, en lugar de presentarla como texto libre. No
se fija aquí su formato ni su esquema, es decir, las reglas que definirán sus
campos, tipos y relaciones. Esta decisión se tomará durante la planificación de
la implementación teniendo en cuenta que el núcleo se desarrollará en Rust.

El fichero general contiene las decisiones que afectan a la totalidad de la
ejecución. Un fichero de configuración poblacional describe un escenario
concreto de la vía evolutiva o de la vía de familias y poblaciones segregantes.

La incorporación es incremental. F1 solo interpreta del fichero general la
semilla y la referencia inicial o reducida. No acepta todavía vía, ploidía,
reglas, individuos, poblaciones, fases, eventos ni enlaces a escenarios; si se
declaran antes de su fase propietaria, los rechaza como campos fuera de alcance
y no abre ningún fichero enlazado. F2 incorpora la composición documental de
escenarios y los hitos posteriores activan su semántica cuando exista el primer
consumidor real. Los requisitos siguientes conservan el contrato final de v1;
su asignación por fase está en la matriz de trazabilidad.

- **REQ-CONF-01.** El sistema debe leer los parámetros de cada ejecución desde
  un fichero general de configuración estructurado y legible por el programa.
- **REQ-CONF-02.** El fichero general debe indicar si la referencia inicial será
  simulada o suministrada mediante un FASTA real.
- **REQ-CONF-03.** Cuando la referencia inicial sea suministrada, el fichero
  general debe permitir indicar el archivo FASTA de origen.
- **REQ-CONF-04.** Cuando la referencia inicial sea simulada, el fichero general
  debe permitir configurar el número de cromosomas o *scaffolds*, el tamaño de
  cada uno y la composición general del genoma.
- **REQ-CONF-05.** El sistema debe obtener el tamaño total del genoma a partir de
  los tamaños configurados para sus cromosomas o *scaffolds*.
- **REQ-CONF-06.** El fichero general debe permitir configurar una ploidía global
  predeterminada y sustituciones específicas por cromosoma o *scaffold*. Cada
  valor debe ser un número entero entre 1 y 10, inclusive.
- **REQ-CONF-07.** El fichero general debe seleccionar una de las tres vías de
  creación definidas en la sección 4.3.
- **REQ-CONF-08.** El fichero general debe permitir definir cambios concretos o
  solicitar cambios al azar. Los SNV heredables de una población inicial deben
  proceder de una matriz de frecuencias suministrada o generada; no se crean por
  separado para cada individuo mediante una densidad. Para *indels*, variantes
  estructurales y mutaciones *de novo* de fases posteriores, debe permitir
  elegir por clase entre una cantidad media esperada de eventos o una densidad
  por base, kilobase o megabase.
- **REQ-CONF-09.** Cuando se seleccione la vía evolutiva o la vía de familias y
  poblaciones segregantes, el fichero general debe referenciar el fichero de
  configuración poblacional correspondiente.
- **REQ-CONF-10.** Cada escenario de la vía evolutiva o de la vía de familias y
  poblaciones segregantes debe tener su propio fichero de configuración
  poblacional estructurado y legible por el programa.
- **REQ-CONF-11.** El fichero de un escenario evolutivo debe definir cómo se
  obtiene la población final desde la inicial mediante una secuencia ordenada de
  fases evolutivas. En la versión 1, el identificador de una fase es único en
  toda la ejecución, también cuando las fases proceden de escenarios distintos;
  una colisión debe rechazarse indicando ambas configuraciones.
- **REQ-CONF-12.** El fichero de un escenario de familias o poblaciones
  segregantes debe indicar los parentales, los cruces, su orden o secuencia, las
  relaciones necesarias y las generaciones.
- **REQ-CONF-13.** Todos los parámetros configurables que se acuerden en
  versiones posteriores deben proporcionarse mediante el fichero general o el
  fichero poblacional que corresponda.
- **REQ-CONF-14.** La persona usuaria debe poder variar los parámetros sin
  modificar el código del programa.
- **REQ-CONF-15.** El fichero general debe permitir seleccionar una o varias
  referencias de mapeo entre las referencias disponibles.
- **REQ-CONF-16.** Todos los parámetros de generación aleatoria deben
  proporcionarse mediante el fichero general o el fichero de configuración
  poblacional que corresponda.
- **REQ-CONF-17.** Los parámetros de generación aleatoria deben poder definirse
  como valores globales y, cuando se desee, como valores específicos para un
  individuo declarado y existente antes de iniciar cualquier simulación. En v1,
  estos individuos son los individuos de creación directa, los fundadores y los
  parentales definidos expresamente.
- **REQ-CONF-18.** Durante la validación previa, toda sustitución por individuo
  debe referirse a un identificador existente de una de las categorías admitidas
  por REQ-CONF-17. Un identificador inexistente debe ser un error. El valor
  específico sustituye a los valores de ámbitos más generales solo para ese
  individuo; no se hereda como sustitución individual por sus descendientes. Los
  descendientes futuros deben recibir los valores que correspondan a sus ámbitos
  poblacional, temporal y espacial. Seleccionarlos después de su creación no
  debe modificar retroactivamente los parámetros con los que se generaron.
- **REQ-CONF-19.** En una población, la configuración debe poder indicar una
  frecuencia alélica como proporción poblacional. Para un individuo concreto no
  debe usar una frecuencia alélica, sino la presencia o ausencia del alelo, su
  genotipo o su dosis alélica, según la ploidía.
- **REQ-CONF-20.** La elección entre cantidad media esperada y densidad, el
  valor y, cuando proceda, la unidad de densidad deben poder definirse como
  valores globales y como sustituciones específicas por individuo, con la
  precedencia establecida en REQ-CONF-18.
- **REQ-CONF-21.** Para *indels*, variantes estructurales y mutaciones *de novo*
  por separado, la configuración debe permitir elegir una distribución espacial
  uniforme o definir regiones con una cantidad media esperada o una densidad de
  cambios mayor o menor que el valor general, incluidas regiones con densidad
  cero. En la inicialización desde una matriz de frecuencias SNV, sus filas fijan
  los loci posibles y las regiones solo pueden intervenir al generar esa matriz,
  no al volver a muestrear un individuo.
- **REQ-CONF-22.** La distribución espacial y las regiones deben poder definirse
  como valores globales y como sustituciones específicas por individuo, con la
  precedencia establecida en REQ-CONF-18.
- **REQ-CONF-23.** Toda cantidad configurada directamente debe interpretarse
  como una cantidad media esperada, no como un número exacto de eventos. Cuando
  se configure una densidad, el sistema debe obtener la cantidad media esperada
  multiplicando la densidad por la longitud válida del ámbito al que se aplica.
  Un conjunto exacto de cambios debe declararse mediante eventos explícitos; los
  recuentos alélicos exactos deben usar el modo controlado. Ninguno constituye
  otra distribución probabilística de recuentos. El número exacto de loci de una
  matriz SNV generada es la excepción explícita de REQ-CONF-129 y no fija los
  recuentos alélicos realizados de los individuos.
- **REQ-CONF-24.** El número realizado o sorteado de eventos debe obtenerse al
  azar a partir de la cantidad media esperada mediante una distribución
  probabilística y puede variar entre ejecuciones. El muestreo de alelos desde
  una matriz usa probabilidades por locus y no es un recuento de eventos.
- **REQ-CONF-25.** En v1, la distribución de Poisson debe ser la única
  distribución probabilística admitida para obtener el número realizado o
  sorteado de variantes aleatorias, por clase, región e individuo según las
  sustituciones aplicables. Una configuración que seleccione otra distribución
  debe rechazarse antes de simular e identificar el parámetro y el valor no
  admitido. Esta exclusividad no convierte en Poisson el espectro alélico ni el
  muestreo de genotipos de REQ-IND-60 a REQ-IND-65.

- **REQ-CONF-26.** Toda ejecución debe usar una semilla aleatoria, es decir, un
  valor que determina las decisiones tomadas al azar. El fichero general debe
  permitir proporcionar una semilla. Si no se proporciona, el sistema debe
  generarla antes de iniciar la simulación.
- **REQ-CONF-27.** Al repetir una ejecución con la misma semilla, las mismas
  configuraciones, las mismas entradas y la misma versión del programa, el
  sistema debe reproducir las mismas decisiones aleatorias y la misma simulación
  biológica. Esta es la garantía mínima de reproducibilidad y corresponde al
  nivel biológico definido en REQ-CONF-111.
- **REQ-CONF-28.** Cada región de generación de variantes debe identificar una
  referencia estructural concreta, uno de sus cromosomas o *scaffolds* y un
  intervalo de coordenadas basado en 1 y cerrado, es decir, con los dos extremos
  incluidos. El formato técnico del intervalo todavía no está definido.
- **REQ-CONF-29.** La especificidad espacial debe ordenarse como locus puntual,
  región, cromosoma o *scaffold* y ausencia de selector espacial, pero solo para
  las familias que admitan cada nivel conforme a REQ-CONF-121. Esta jerarquía
  interna no establece prioridad frente a otro eje.
- **REQ-CONF-30.** Dos regiones solapadas para el mismo parámetro y los mismos
  selectores no espaciales deben rechazarse antes de simular, aunque sus valores
  coincidan. No debe suponerse que la región de menor longitud es más específica.
- **REQ-CONF-31.** Cuando coincidan sustituciones de ejes distintos, incluidas
  una espacial y una individual, el valor efectivo debe resolverse mediante la
  relación de dominancia de REQ-CONF-118. No debe combinarse ni priorizarse un
  eje de forma implícita.
- **REQ-CONF-32.** Cuando una población combine un objetivo de frecuencia
  alélica con presencia, ausencia, genotipos o dosis alélicas fijados para
  individuos concretos, estos valores individuales deben tratarse como
  restricciones obligatorias y tener prioridad sobre el objetivo poblacional.
- **REQ-CONF-33.** Cada fase evolutiva debe indicar, como mínimo, su número de
  generaciones, los valores o cambios de N objetivo, el modelo de apareamiento
  y los parámetros evolutivos que se usarán durante la fase. Ne realizado no es
  una entrada.
- **REQ-CONF-34.** Una fase debe poder sustituir valores generales de la
  configuración durante su propio intervalo. Al terminar la fase, esas
  sustituciones no deben aplicarse a las fases siguientes salvo que su propia
  configuración así lo indique.
- **REQ-CONF-35.** El fichero de configuración poblacional evolutiva debe
  permitir solicitar uno o varios muestreos durante la evolución. Cada muestreo
  debe indicar, como mínimo, la generación y su tamaño, expresado como número de
  individuos o como proporción de la población existente en esa generación.
- **REQ-CONF-36.** Los muestreos evolutivos deben interpretarse como
  observaciones no destructivas. Su presencia o ausencia en la configuración no
  debe cambiar la trayectoria evolutiva cuando el resto de la configuración, las
  entradas, la semilla y la versión del programa sean iguales.
- **REQ-CONF-37.** Cada evento de muestreo debe permitir solicitar expresamente
  la generación de BAM o CRAM y de VCF de verdad para sus individuos. Si no se
  solicita, esas salidas no deben generarse para el evento.
- **REQ-CONF-38.** Los individuos definidos por la persona usuaria deben poder
  aportar su identificador. Antes de simular, el sistema debe rechazar la
  configuración si contiene identificadores de individuo duplicados y señalar
  claramente los duplicados.
- **REQ-CONF-39.** Una población evolutiva debe poder contener uno o varios
  subpoblaciones. Cada subpoblación debe tener un identificador único dentro de la ejecución, y
  ese identificador no debe reutilizarse aunque la subpoblación se extinga o se fusione.
  La configuración debe rechazarse antes de simular si repite un identificador.
- **REQ-CONF-40.** Para la población completa y, cuando corresponda, para cada
  subpoblación, N objetivo debe poder variar mediante valores por generación o
  mediante fases o tramos configurados. V1 debe rechazar antes de simular todo
  Ne objetivo, absoluto o expresado como Ne/N, en cualquier ámbito. El
  diagnóstico debe identificar campo y valor y explicar que el control de Ne
  queda fuera de v1.
- **REQ-CONF-41.** La configuración debe permitir definir migración mediante una
  relación dirigida por cada par de subpoblaciones origen y destino. Cada fase
  o intervalo debe elegir de forma excluyente proporciones o números exactos de
  migrantes para todos sus pares; no debe mezclar ambos modos. Cada ruta debe
  seleccionar migrantes mediante el catálogo declarativo común de
  REQ-CONF-108.
- **REQ-CONF-42.** La configuración debe permitir programar, en generaciones o
  fases concretas, eventos de división de una subpoblación, fusión de varias subpoblaciones,
  fundación de una subpoblación nueva mediante individuos seleccionados y extinción de un
  subpoblación. La división y la fundación deben usar el catálogo declarativo
  común de REQ-CONF-108 y realizar la selección sin reemplazo.
  Para una fusión debe permitir indicar dos o más orígenes y una única
  subpoblación nueva. Debe permitir definir N objetivo, selección,
  autofecundación, apareamiento, migración y los demás parámetros aplicables a
  las subpoblaciones resultantes. Para la contribución de una fusión debe elegir
  un modo probabilístico con pesos por origen o un modo controlado con recuentos
  parentales exactos por origen. Ambos modos son excluyentes. Una recolonización debe declarar un
  identificador nuevo, distinto del de cualquier subpoblación extinguida.
- **REQ-CONF-43.** La configuración evolutiva debe permitir activar, desactivar y
  parametrizar por fase, generación y subpoblación, cuando corresponda, la selección, la
  deriva genética, la mutación y la migración. También debe poder incluir otros
  procesos evolutivos que el sistema admita.
- **REQ-CONF-44.** V1 no debe permitir reordenar las categorías de procesos de
  una generación. Debe aplicar siempre la secuencia obligatoria de REQ-REP-24.
  Cualquier campo, lista o valor que solicite un orden alternativo debe
  rechazarse antes de simular e identificar el orden solicitado y la regla fija
  de v1.
- **REQ-CONF-45.** Antes de simular, el sistema debe rechazar procesos
  desconocidos, combinaciones incompatibles y toda solicitud de orden
  generacional alternativo. El diagnóstico debe explicar los procesos, valores
  y conflicto detectados. El orden interno explícito de varios eventos
  demográficos conforme a REQ-CONF-105 no constituye una alternativa.
- **REQ-CONF-46.** La configuración debe elegir para toda la ejecución uno de
  dos modos excluyentes de recombinación: una tasa uniforme para todo el genoma,
  expresada en centimorgan por megabase (cM/Mb), o un mapa completo con
  coordenada física y posición genética acumulada en centimorgan (cM).
- **REQ-CONF-47.** Cada mapa debe identificar explícitamente la referencia
  estructural y contener todos sus cromosomas o *scaffolds* recombinantes. Antes
  de simular, el sistema debe rechazar mapas incompletos, identificadores ajenos
  y coordenadas o posiciones genéticas no válidas.
- **REQ-CONF-48.** No debe permitirse combinar una tasa uniforme para unas
  secuencias y mapas para otras dentro de la misma ejecución. Los perfiles
  generales o específicos de grupo deben respetar el único modo elegido y, si
  usan mapas, aportar un mapa completo.
- **REQ-CONF-49.** La configuración debe permitir definir grupos con
  identificadores y miembros, y asignar a cada grupo una tasa o un mapa de
  recombinación específico que sustituya al perfil general para sus individuos.
  Un grupo puede representar sexo, tipo reproductivo u otra clasificación, pero
  el sistema no debe imponerle un significado biológico.
- **REQ-CONF-50.** Cada individuo debe pertenecer a cero o a un único grupo de
  recombinación. Antes de simular, el sistema debe rechazar una configuración que
  asigne un individuo a más de uno e identificar el individuo y todos los grupos
  en conflicto.
- **REQ-CONF-51.** Los cruces complejos deben representarse como un grafo
  dirigido acíclico de eventos. Cada evento debe tener un identificador único,
  sus parentales o fuentes, su generación u orden y el número de descendientes.
- **REQ-CONF-52.** Antes de simular un grafo de cruces, el sistema debe validar
  que los identificadores sean únicos, las fuentes referenciadas existan, el
  orden temporal sea coherente y no haya ciclos. Cualquier error debe detener la
  ejecución e identificar los eventos y relaciones afectados. Reutilizar un
  parental existente en una autofecundación, un retrocruzamiento o varias ramas
  no debe considerarse un ciclo si cada evento produce descendientes nuevos.
- **REQ-CONF-53.** Para usar descendientes como parentales posteriores, la
  configuración debe permitir indicar identificadores concretos; selección
  aleatoria; pertenencia a una población o grupo configurado; y presencia de un
  alelo, genotipo, dosis o haplotipo configurado en uno o varios loci. Estas
  condiciones deben poder combinarse mediante Y, O y NO. La cantidad solicitada
  debe poder expresarse como número exacto o como proporción del conjunto
  elegible.
- **REQ-CONF-54.** Cada población intermedia de un grafo de cruces debe permitir
  solicitar expresamente BAM o CRAM y VCF de verdad para todos sus individuos.
  Si no se solicitan, esos archivos intermedios no deben generarse.
- **REQ-CONF-55.** El fichero general debe permitir modificar el umbral de
  longitud que distingue inserciones y deleciones pequeñas de variantes
  estructurales. Si no se indica, el sistema debe usar 50 pares de bases. El
  umbral se aplica a la **secuencia nueva** de una inserción o una deleción;
  **un alelo de repetición en tándem declarado sobre un locus declarado no se
  somete a él**, ni al generar, ni al clasificar, ni al contar. Un alelo de
  repetición no es secuencia nueva: es la realización de un tracto que la
  referencia ya tiene, y someterlo al umbral convertiría en estructural un
  microsatélite corriente (decisión S-05).
- **REQ-CONF-56.** La configuración debe permitir definir loci concretos de
  repeticiones en tándem y **plantar tractos de repetición al azar en una
  referencia simulada** (REQ-CONF-144), de forma reproducible, antes de que
  exista ningún individuo; los loci que salen de esos tractos los encuentra la
  detección como a cualquier otro.
  **Con detección (REQ-REF-38) hay una tercera procedencia: los loci
  detectados** en la referencia final. Un locus definido a mano deja de ser una
  fuente independiente: ajusta los parámetros de uno detectado (REQ-REF-40).
  Sin la sección de microsatélites no hay loci de ninguna procedencia.
  *Nota del 06/11/2026 (microsatélites al azar, decisión del responsable de
  ese día sobre DP-SSRA-01 y la contradicción C-1 del plan): hasta esta fecha
  la primera frase pedía «definir loci concretos de repeticiones en tándem y
  generarlos al azar mediante las mismas reglas globales, regionales,
  individuales y reproducibles de la generación de variantes». Generar un locus
  nuevo en un individuo y no en la referencia contradice las tres etapas de
  REQ-REF-38 —no puede existir un microsatélite variable que no esté en la
  referencia—, de modo que la generación al azar es solo el plantado en la
  referencia simulada; la parte regional la cubren las regiones de detección
  (REQ-CONF-144), y los loci nuevos por individuo pasan a DTF-076.*
- **REQ-CONF-57.** Para cada repetición en tándem, la configuración debe poder indicar
  el motivo repetido, la longitud de la unidad, el número de copias o la longitud
  total y la pureza de la repetición.
- **REQ-CONF-58.** La configuración debe permitir variar las repeticiones en tándem entre
  haplotipos, individuos y poblaciones, incluidos el número de copias y las
  interrupciones del motivo.
- **REQ-CONF-59.** La pureza y la variabilidad deben poder definirse para un locus
  concreto o mediante distribuciones aplicables a conjuntos de loci, con valores
  globales y sustituciones específicas cuando corresponda.
- **REQ-CONF-60.** La longitud del motivo debe ser completamente configurable y
  no debe limitarse a 1–6 pb. El sistema debe rechazar un motivo vacío o una
  longitud declarada que no coincida con la longitud de su secuencia, e
  identificar el locus y el error antes de simular. Un motivo que contenga `N`
  tampoco es un locus de repetición modelado válido y debe rechazarse antes de
  simular.
  **La detección de REQ-REF-38 solo ve motivos de 1 a 6 pb**: un locus
  declarado con un motivo de 7 o más pb es la excepción a la regla de coincidir
  con un tramo detectado (REQ-REF-40), conserva su obligación de existir de
  verdad en su tramo de la referencia y no se contrasta con el detector. Detectar
  motivos más largos queda en DTF-064.
- **REQ-CONF-61.** En v1, toda mutación de una repetición en tándem debe usar el
  modelo escalonado simple: añadir exactamente una unidad completa del motivo o
  eliminar exactamente una. La tasa de mutación y el sesgo o probabilidad entre
  expansión y contracción deben seguir siendo configurables. No debe existir una
  distribución configurable del número de unidades ganadas o perdidas.
- **REQ-CONF-62.** La tasa y el sesgo entre expansión y contracción deben poder
  definirse globalmente, por locus o región y, en la vía evolutiva, por fase o
  subpoblación, aplicando REQ-CONF-116 a REQ-CONF-121. Una configuración que seleccione otro modelo o un salto de
  varias unidades debe rechazarse antes de simular e identificar el parámetro y
  el valor no admitido.
- **REQ-CONF-63.** Las mutaciones internas que introducen, eliminan o modifican
  interrupciones y cambian la pureza o el motivo deben estar desactivadas de
  forma predeterminada. Si se activan, la configuración debe permitir definir
  sus tipos, tasas y distribuciones globalmente y por locus, fase o subpoblación según
  las precedencias aplicables.
- **REQ-CONF-64.** Todo evento que solicite alineamientos debe generarlos de
  forma predeterminada en formato CRAM. La configuración del evento debe
  permitir elegir BAM como alternativa o no solicitar alineamientos. Una
  ejecución sin eventos no debe crear un evento implícito ni generar
  alineamientos por omisión. El VCF de verdad debe ser opcional y debe poder
  solicitarse sin FASTQ, BAM ni CRAM. Ninguna de estas salidas, ni los FASTQ
  exigidos por el modo realista, forma parte del mínimo obligatorio de toda
  ejecución.
- **REQ-CONF-65.** Antes de simular, el sistema debe comprobar que cada secuencia
  tiene una ploidía efectiva. Debe rechazar valores no enteros, menores que 1 o
  mayores que 10, o secuencias sin valor efectivo, e identificar la secuencia y
  el problema.
- **REQ-CONF-66.** F4 admite exclusivamente el perfil predefinido Illumina
  *paired-end* y sus sustituciones explícitamente permitidas. Una solicitud
  Illumina *single-end* se rechaza e indica DTF-057; PacBio HiFi queda aplazado
  en DTF-049.
- **REQ-CONF-67.** Cuando la salida BAM o CRAM esté activa, la configuración debe
  usar el modo realista: simula y conserva los FASTQ finales antes de mapearlos.
  El modo directo de alineamientos sintéticos queda aplazado en DTF-051.
- **REQ-CONF-68.** En el modo realista, los FASTQ deben activarse obligatoriamente
  junto con BAM o CRAM. Una configuración que solicite alineamientos sin FASTQ
  final debe rechazarse antes de generar datos.
- **REQ-CONF-69.** Un evento con alineamientos debe seleccionar exactamente un
  mapeador, es decir, un programa que alinea lecturas contra una referencia. El
  predeterminado debe ser minimap2. La configuración puede elegir otro mapeador
  compatible y sus parámetros, pero no varios dentro del mismo evento.
- **REQ-CONF-70.** Cuando el mapeador sea minimap2, el perfil de tecnología debe
  seleccionar automáticamente el *preset* y los parámetros predeterminados
  apropiados para lecturas cortas tipo Illumina.
  La configuración debe permitir sustituirlos y validar, cuando sea posible,
  las opciones desconocidas o incompatibles, además de advertir de cada
  sustitución.
- **REQ-CONF-71.** Si se seleccionan varias referencias de mapeo dentro de un
  evento, el único mapeador seleccionado debe aplicarse a todas. La
  primera versión no debe reutilizar FASTQ entre eventos para comparar
  mapeadores; cada evento debe generar sus propias lecturas.
- **REQ-CONF-72.** En F4, la cobertura se configura como una única cobertura
  media objetivo haploide en «x» para todo el evento. Debe admitir valores altos,
  bajos o cero. El denominador de cada biblioteca es la longitud haploide de su
  referencia estructural definida en REQ-WGS-04.
- **REQ-CONF-73.** F4 no admite sustituciones de cobertura por individuo,
  cromosoma, *scaffold* o región; debe rechazarlas antes de generar datos.
- **REQ-CONF-74.** Las regiones de cobertura y sus coordenadas no forman parte
  de F4. Una solicitud de cobertura regional debe rechazarse, sin convertirla en
  una aproximación global.
- **REQ-CONF-75.** La configuración debe expresar un rango inclusivo de
  porcentaje total de contaminación biológica y puede restringir los receptores
  a un subconjunto explícito. Si se omite el subconjunto, todos los individuos de
  la población seleccionada son receptores. Cada receptor sortea
  reproduciblemente su porcentaje total dentro del rango; no se declaran
  porcentajes ni variaciones independientes por donante. El porcentaje sorteado
  se aplica al número de parejas limpias de la receptora y se redondea a la
  pareja entera más próxima, con empate hacia arriba.
- **REQ-CONF-76.** Cuando una fuente contaminante se cuantifique por número en
  datos *paired-end*, el valor debe contar pares completos, no lecturas sueltas.
  La configuración de esta operación no debe permitir solicitar pares
  huérfanos.
- **REQ-CONF-77.** En F4, las fuentes contaminantes son exclusivamente otros
  individuos simulados de la misma población que la receptora. No se admiten
  FASTQ externos, otra población ni una fuente declarada manualmente. Todas las
  fuentes elegibles comparten tecnología, perfil y disposición con la receptora.
- **REQ-CONF-78.** Cada evento que genere FASTQ, BAM o CRAM debe declarar
  exactamente una tanda de secuenciación. La contaminación técnica debe
  configurarse dentro de esa tanda, identificando todas sus muestras,
  bibliotecas e índices. Debe distinguirse expresamente de la contaminación
  biológica definida por fuentes de lecturas.
- **REQ-CONF-79.** F4 exige para cada biblioteca un índice dual único (UDI,
  *Unique Dual Index*) explícito: `i7` e `i5` son cada uno cadenas de exactamente
  ocho bases del alfabeto `ACGT`, en orientación de secuenciación. Cada valor
  `i7` y cada valor `i5` es único dentro de la tanda. La cabecera los escribe
  literalmente como `i7+i5`, sin complementar ni invertir `i5`. F4 rechaza
  índices simples, duales combinatorios, longitudes o alfabetos distintos,
  duplicados y la ausencia de UDI; el marcador `0` queda reservado para perfiles
  futuros que no usan índice y no es válido en F4.
- **REQ-CONF-80.** En F4, la tasa de *index hopping* es la fracción configurable
  de parejas de la tanda que se reasigna reproduciblemente a otra biblioteca,
  elegida uniformemente entre las restantes. Una tasa positiva exige al menos
  dos bibliotecas; de otro modo se rechaza antes de generar. No hay una
  procedencia ni pesos de destino configurables. Cada pareja se selecciona de
  forma independiente mediante un sorteo Bernoulli de esa tasa y el recuento
  realizado se informa, sin imponer el valor esperado. El sorteo se aplica una
  vez a la instantánea completa posterior a la contaminación biológica, con la
  biblioteca pre-salto congelada; todas las transferencias se materializan
  simultáneamente. Una pareja recibida no vuelve a ser candidata y el resultado
  no depende del orden de las bibliotecas.
- **REQ-CONF-81.** F4 no genera combinaciones UDI inesperadas: el *index
  hopping* solo transfiere una pareja al UDI completo ya declarado para otra
  biblioteca de la tanda. Si una combinación inesperada alcanzara la frontera de
  demultiplexado, se descarta defensivamente y se registra solo su recuento
  agregado. La generación de índices i5/i7 y de combinaciones inesperadas queda
  aplazada en DTF-025. El perfil inicial usa UDI y fija la tasa de reasignación a
  cero.
- **REQ-CONF-82.** Cada tecnología de secuenciación debe tener un perfil
  predeterminado identificado y versionado que incluya, como mínimo, la tasa y
  los tipos de error habituales que pretende representar y su longitud máxima
  respaldada. No debe usarse un perfil «estándar» implícito o sin versión. El
  perfil inicial HiSeq X admite una única longitud común a R1 y R2 entre 1 y
  150 pb: una menor recorta sus curvas y una mayor se rechaza hasta seleccionar
  un perfil compatible. Longitudes asimétricas entre mates quedan fuera de F4.
  En F4, el inserto mínimo debe ser igual o mayor que esa longitud común; de
  otro modo la configuración se rechaza porque el perfil no modela adaptadores.
- **REQ-CONF-83.** En F4, el perfil de errores debe aplicarse homogéneamente a
  toda la población seleccionada del evento. Los valores pueden diferir entre
  R1 y R2, pero no por individuo, cromosoma, *scaffold* o región.
- **REQ-CONF-84.** En F4, la configuración puede sustituir globalmente por
  evento el perfil de errores y, para cada mate, su desplazamiento de calidad y
  escala de error. Si se omiten, usa explícitamente `0 Phred` y `1`,
  respectivamente. Debe rechazar selectores por individuo, secuencia o región;
  dichas sustituciones quedan fuera del alcance de F4.
- **REQ-CONF-85.** Antes de iniciar cualquier simulación, la configuración debe
  rechazar todo FASTQ, referencia u otro campo declarado como entrada para
  calibración empírica automática. El diagnóstico debe identificar el campo y
  explicar que esa capacidad queda fuera de v1.
- **REQ-CONF-86.** Antes de iniciar cualquier simulación, la configuración debe
  rechazar toda solicitud de estimar, inferir o generar un perfil empírico,
  incluida la inferencia de tecnología o parámetros desde datos reales. El
  diagnóstico debe identificar el parámetro y explicar que queda fuera de v1.
- **REQ-CONF-87.** Antes de iniciar cualquier simulación, la configuración debe
  rechazar la selección o reutilización de un fichero de perfil empírico como
  perfil efectivo. Este rechazo no debe impedir seleccionar los perfiles
  tecnológicos incorporados para Illumina ni aplicar las
  sustituciones explícitas permitidas a sus parámetros.
- **REQ-CONF-88.** F4 admite dos preparaciones WGS: `pcr_free`, predeterminada,
  y `pcr`. Con `pcr_free` rechaza cualquier parámetro de amplificación, de
  duplicados o de composición no neutra. Con `pcr` exige **la fracción de
  duplicados esperada**, los ciclos y la eficiencia por ciclo, y admite los
  parámetros de REQ-CONF-134 a 137. Las tasas de duplicados ópticos siguen
  rechazadas en ambas.
- **REQ-CONF-89.** Cada perfil incorporado declara su preparación. El perfil
  `pcr_free` declara duplicados PCR no aplicables; el perfil `pcr` declara los
  dominios y las constantes de contrato de su amplificación. Los duplicados
  ópticos valen cero en los dos y no pueden sustituirse.
- **REQ-CONF-90.** El marcado de duplicados en BAM o CRAM queda aplazado en
  DTF-055 y DTF-056; F4 no ofrece esta elección.
- **REQ-CONF-91.** La configuración debe permitir activar o desactivar la
  incorporación de adaptador cuando una lectura sobrepase el inserto, solo en un
  perfil que admita fragmentos más cortos que la lectura. El perfil inicial
  HiSeq X usa insertos de 250–450 pb y lecturas de hasta 150 pb, por lo que no
  produce adaptadores; activar esa capacidad en F4 se rechaza y remite a DTF-054.
- **REQ-CONF-92.** El perfil inicial no admite secuencia, frecuencia, proporción
  ni longitud residual de adaptador. El contrato de un perfil futuro de
  fragmentos cortos corresponde a DTF-054.
- **REQ-CONF-93.** Un perfil futuro puede aportar secuencia o perfil de adaptador
  y solo generarlo por sobrepasar el inserto, nunca como degradación aleatoria
  implícita.
- **REQ-CONF-94.** Con `pcr_free`, F4 usa una relación GC neutra y rechaza
  curvas o intensidades no nulas. Con `pcr`, admite una curva por tramos
  lineales de eficiencia relativa por fracción de GC **del fragmento completo**,
  neutra por omisión. Un perfil con curva calibrada con datos reales queda
  aplazado en DTF-056.
- **REQ-CONF-95.** Con `pcr`, la composición actúa **al elegir la molécula
  original** de cada familia, con un número máximo de intentos declarado, y
  **además** entra como factor en la media del tamaño de esa familia. No hay
  excepciones regionales ni combinación con la cobertura objetivo, que conserva
  su valor.

  > **Corrección respecto de la redacción propuesta en el diseño con PCR.**
  > Aquella decía que la composición actúa «exclusivamente al elegir la molécula
  > original», y **es falso**: el propio diseño hace entrar el factor en la
  > media del tamaño de familia. Lo que el diseño defiende con la palabra
  > «exclusivamente» es que el sesgo **no puede vivir solo** en el tamaño de
  > familia —ahí no produciría infrarrepresentación con pocos duplicados—, no
  > que no aparezca en él.
- **REQ-CONF-134.** La configuración del evento técnico admite
  `library_preparation` con los valores `pcr_free`, predeterminado, y `pcr`.
  Ausente significa `pcr_free`.
- **REQ-CONF-135.** Con `pcr`, la tabla de amplificación es **obligatoria** y
  debe declarar **la fracción de duplicados esperada**, los ciclos y la
  eficiencia por ciclo, **ninguno con valor por omisión**; y puede declarar
  ciclos explícitos, tamaño máximo de familia, intentos de composición, curva de
  composición y clases de eficiencia, dentro de los dominios y las constantes de
  contrato del perfil. La fracción de duplicados no tiene valor por omisión
  porque depende de la masa de ADN de entrada, del número de ciclos y del
  laboratorio.
- **REQ-CONF-136.** Una configuración con `pcr_free` y cualquier parámetro de
  amplificación, o con `pcr` y un parámetro fuera de dominio, se rechaza antes
  de simular identificando el parámetro y su valor. Una fracción de duplicados
  por encima de la que el tope de parejas por molécula puede producir se rechaza
  nombrando el máximo alcanzable; **no se pinza en silencio**.
- **REQ-CONF-137.** El parámetro interno del modelo —parejas por molécula— se
  **deriva** de la fracción declarada por inversión numérica, y la configuración
  efectiva publica la fracción declarada, la fracción esperada recalculada desde
  el parámetro derivado, el propio parámetro, el método de inversión y su número
  de iteraciones. La fracción declarada es la **esperada para una biblioteca
  homogénea**, no la realizada: la realizada es mayor por las clases de
  eficiencia, por la curva de composición y por la desigualdad de los primeros
  ciclos, que actúa ya por omisión. Cuando se declaran clases de eficiencia, la
  eficiencia escalar deja de intervenir en el modelo y solo se publica.
- **REQ-CONF-138.** Con `pcr` y loci de repetición declarados, las tasas de
  resbalón por ciclo se derivan por longitud de motivo de las fracciones con y
  sin PCR de la calibración y del número de ciclos (DTC-092, DTC-093), con el
  multiplicador de los homopolímeros de REQ-CONF-141 y con sustitución directa
  admitida. La configuración **exige el tartamudeo de base activo**: sin él, con
  la calibración por omisión, una biblioteca amplificada subestimaría lo medido
  entre un 14 % y un 28 % según la longitud del motivo.
- **REQ-CONF-139.** La configuración debe permitir que los alelos de un locus de
  repetición, en vez de escribirse a mano, los **genere el simulador por
  deslizamiento biológico** partiendo del alelo que el genoma de referencia lleva
  en ese locus. Declarar los alelos y pedir además que se generen son
  **excluyentes**, y un locus que no haga ninguna de las dos cosas debe
  rechazarse: en los dos casos el documento no diría de dónde salen sus alelos.
  El generador declara su **modelo** —solo el escalonado—, la **media de pasos**
  por copia haplotípica, el **sesgo de expansión** —simétrico si falta— y el
  **tamaño de paso** —una unidad completa si falta—. Un modelo distinto, un salto
  de varias unidades y una media por encima del techo declarado deben rechazarse
  **antes de simular**, nombrando el parámetro y el valor. **Con la sección de
  microsatélites (REQ-CONF-142)** los loci detectados reciben alelos generados
  con el **deslizamiento común** de esa sección, y un locus declarado que no
  declara alelos ni generador **hereda** ese deslizamiento común en vez de
  rechazarse; un locus declarado que escribe sus alelos a mano los conserva
  (REQ-REF-40), y escribirlos y pedir además el generador sigue siendo
  excluyente.
- **REQ-CONF-140.** El generador debe rechazar, antes de simular, un locus cuyo
  **tramo de referencia rebase el tope de unidades** que ese mismo locus declara,
  igual que se rechaza un alelo escrito a mano que lo rebase. Sin ese rechazo el
  tope actuaría solo como «no crezcas más» y el generador quedaría
  unidireccional, con el sesgo declarado sin efecto. Debe rechazar también un
  locus de **varios motivos**, porque sin fronteras de bloque declaradas no hay
  forma de partir el tramo de la referencia, y un escenario **sin copias
  haplotípicas**, porque no habría ningún linaje que simular.
- **REQ-CONF-141.** Con `pcr` y loci de repetición declarados, la configuración
  debe permitir declarar **cuántas veces multiplica la PCR la fracción de
  lecturas con tartamudeo en los homopolímeros** (motivo de un par de base),
  con `technical_event.pcr.stutter.homopolymer_pcr_fold`. Existe porque las dos
  fuentes publicadas discrepan: Gymrek (2016) mide 0,17 con PCR frente a 0,027
  sin ella, unas 6,3 veces, y Fungtammasan y col. (2015) escriben unas 2,5 veces
  (DT-009). El multiplicador se aplica sobre la fracción **sin PCR** de la
  calibración, que no cambia: la fracción con PCR de los homopolímeros pasa a
  ser el multiplicador por 0,027, y de ella se despeja la probabilidad por ciclo
  como siempre (DTC-092, DTC-093, DTC-099). Actúa sobre esa constante de la
  calibración, **no** sobre la tasa de base que el escenario declare. **Ausente,
  rige la calibración por omisión, la de Gymrek, y todos los artefactos
  publicados son byte a byte los de antes de existir el campo.** Escribir 6,30
  no equivale a omitirlo: daría 0,1701 y no 0,17. El multiplicador debe ser un
  número finito **entre 1 y 37, ambos incluidos**: 1 significa que la PCR no
  añade tartamudeo a los homopolímeros y su probabilidad por ciclo vale cero;
  por debajo de 1 diría que la PCR lo quita, que el modelo no representa; y 37
  es el mayor entero que deja la fracción con PCR por debajo de 1. Un valor
  fuera de ese tramo, o declarado junto a una sustitución directa de la
  probabilidad por ciclo de los homopolímeros, debe rechazarse antes de simular
  nombrando el parámetro y el valor, aunque no haya loci declarados; no se
  pinza. Las demás longitudes de motivo no admiten multiplicador (DTF-063).
  Igual que la sustitución directa, el campo solo tiene efecto con loci de
  repetición declarados.
- **REQ-CONF-142.** La detección de microsatélites se configura en una **sección
  propia** del documento general, `[reference.repeat_detection]`, cuya
  **presencia activa la detección**
  (REQ-REF-38). La sección **declara el deslizamiento común**: el generador
  de REQ-CONF-139 —modelo, media de pasos, sesgo de expansión y tamaño de
  paso—, que se aplica a todo locus detectado y a todo locus declarado que no
  declare el suyo. El deslizamiento común es **obligatorio** y sigue la misma
  regla de valores que el generador de un locus en REQ-CONF-139: el modelo y
  la **media de pasos** no tienen valor por omisión y la sección que omite
  cualquiera de los dos se rechaza antes de simular, nombrando el campo y con
  un ejemplo en el mensaje; el **sesgo de expansión** es simétrico si falta y
  el **tamaño de paso** es una unidad completa si falta (decisión del
  responsable, 28/10/2026: una sola regla para lo mismo). La sección admite además el mínimo de copias por longitud de
  motivo de REQ-REF-39, con `[8, 6, 6, 6, 5, 4]` por omisión y publicado siempre
  en la configuración efectiva aunque no se declare; un mínimo cero o una tabla
  de menos de seis valores se rechaza. **Se retira el régimen anterior de loci
  declarados sin detección** (decisión del responsable, 28/10/2026): un locus
  declarado, un tracto insertado o un tracto plantado en un documento sin la
  sección se rechaza antes de simular, con un diagnóstico que remite a ella.
  Donde otros requisitos hablan de «loci de repetición declarados»
  (REQ-CONF-138, REQ-CONF-141), se entiende **los loci del catálogo** de la
  simulación, detectados o declarados. Decidido en la pausa de la entrega 1
  del plan de detección (29/10/2026): la sección conserva su nombre; admite un
  **tope de unidades** común para los detectados (`max_units`, 200 por
  omisión), por encima del cual un tramo se descarta como satélite; y una
  **lista opcional de regiones** (`[[reference.repeat_detection.regions]]`,
  con secuencia, inicio y fin en base uno y coordenadas de la referencia
  final), sin la cual se barre la referencia entera. Una región fuera de su
  secuencia, dos regiones solapadas de la misma secuencia o una lista vacía
  se rechazan antes de simular.
- **REQ-CONF-143.** Un cambio de base escrito a mano, una fila suministrada de la
  matriz de SNV o un SNV de los cambios directos que caiga **dentro de un tramo
  detectado** **retira ese tramo del catálogo**: queda sin variación, y la
  ejecución **publica cuál se retiró y por qué**, en vez de rechazarse. El
  **generador** de la matriz de SNV **excluye** los tractos detectados de sus
  candidatos, de modo que una matriz generada nunca obliga a retirar ninguno ni
  hace depender el resultado de la semilla. Un locus **declarado** que contenga
  una variante pequeña **sigue rechazándose** como hasta ahora (decisión S-32 del
  plan de repeticiones). **Es una regla provisional por decisión del
  responsable (28/10/2026), con tarea obligatoria:** cuando se construyan los
  loci compuestos del plan de *indels* poblacionales, un SNV dentro de un
  microsatélite formará **un solo locus con él** y pasará a ser un alelo más,
  sustituyendo esta retirada (DTF-066). Los *indels* quedan fuera de este
  requisito: los trata ese plan.

  **Desde el 03/11/2026 la retirada queda solo para lo que no cabe.** Con los
  loci compuestos de REQ-IND-70, una fila de la matriz que toca un microsatélite
  y cabe en él **se absorbe** como alelo del locus, y un SNP escrito a mano
  dentro de un detectado o de un declarado con deslizamiento da a su copia el
  alelo de la referencia con el SNP aplicado; ninguno de los dos retira el
  tracto. La retirada de este requisito, con su publicación, rige solo para un
  locus de la matriz que toca un detectado y **no cabe** en él (REQ-IND-70) y,
  como **estado intermedio**, mientras la absorción no esté implementada
  (entregas 1 y 2 del plan de *indels*): en ese intervalo retira también los
  detectados que toca una fila *indel*, con la regla de tocar de REQ-IND-70 en
  vez de la posición de la fila. El generador excluye las bases que tocarían un
  microsatélite con esa misma regla. *Párrafo añadido el 03/11/2026; el
  anterior se conserva como historia de la regla provisional.*
- **REQ-CONF-144.** Una referencia **simulada** debe poder recibir
  **microsatélites plantados al azar**, declarados en una tabla opcional
  `[reference.random_repeats]` con una fila
  `[[reference.random_repeats.motifs]]` por motivo y tres campos obligatorios,
  sin valor por omisión: `motif`, `per_mb` (tractos plantados por megabase) y
  `mean_extra_copies` (media de copias por encima del suelo). *Requisito nuevo
  del 06/11/2026, por decisión del responsable sobre DP-SSRA-02 a DP-SSRA-09
  del plan de microsatélites al azar; la norma técnica es DTC-108.*
  - **Admisión.** La tabla solo existe en una referencia simulada: con una
    suministrada la clave no existe y se rechaza como campo desconocido. Exige
    la sección de microsatélites de REQ-CONF-142; sin ella se rechaza con el
    mismo diagnóstico que un locus declarado. Se rechazan antes de simular,
    nombrando el campo y el valor: una tabla sin filas; un motivo vacío, de
    siete o más bases o con una base distinta de A, C, G y T; un motivo **no
    primitivo** (`AA` o `ATAT`, que la detección leería como `A` o `AT`, con
    otro suelo); dos filas cuyos motivos sean el mismo **salvo rotación o
    complemento inverso** (`AT` y `TA`, `AC` y `GT`), porque con la hebra
    sorteada serían el mismo motivo; un `per_mb` no finito o no mayor que 0;
    y un `mean_extra_copies` no finito o negativo.
  - **Cuántos.** En cada secuencia —cromosomas y *scaffolds* por igual— se
    plantan `k = ⌊D × L / 10⁶ + ½⌋` tractos, donde `D` es la suma de los
    `per_mb` de la tabla y `L` la longitud de la secuencia. El recuento es
    **determinista**: la misma tabla da siempre el mismo número. Si la sección
    de microsatélites declara **regiones**, se planta solo dentro de ellas y el
    cálculo se hace por región, con `L` la longitud de la región; fuera de las
    regiones no se planta nada, porque nada se detectaría. Un `k` de 0 no
    planta nada y se publica así. La densidad declarada es la de **tractos
    plantados**, no la de loci detectados: la detección encuentra además los
    microsatélites que el relleno produce por casualidad, que dependen de la
    composición (de 50 a 182 por megabase medidos en el plan, sección 2.9).
  - **Dónde.** La secuencia (o la región) se parte en `k` **ventanas**
    consecutivas `[⌊j·L/k⌋, ⌊(j+1)·L/k⌋)`, con un tracto en cada una, entero
    dentro de ella y con un **margen fijo de 10 bases** a cada lado, que no se
    declara y se publica. Dos tractos plantados quedan así separados por al
    menos 20 bases y cada uno a 10 del borde. Una ventana que se solapa con un
    **locus declarado** ampliado en el margen por cada lado **no recibe
    tracto** y se cuenta como saltada.
  - **Cómo es cada tracto.** El motivo se elige con probabilidad proporcional
    a su `per_mb`; la **hebra**, al 50 %: el motivo tal como se escribe o su
    complemento inverso, en la fase escrita (`AT` planta `ATAT…`). El número de
    copias es el **suelo** de la detección para su longitud de motivo (el
    mínimo de copias de REQ-REF-39, declarable en la sección) más un extra
    sorteado de una **geométrica de media `mean_extra_copies`, truncada** en el
    tope: la masa por encima del tope se reparte, no se acumula en él. Con
    `mean_extra_copies = 0` se planta siempre el suelo. El tracto es **puro y
    de copias completas**. Su inicio es uniforme entre los que lo dejan entero
    en su ventana con el margen.
  - **Tope y viabilidad.** El tope de copias de un motivo es el menor entre el
    tope de unidades de la sección (`max_units`) y lo que cabe en la ventana
    más corta, `⌊(⌊L/k⌋ − 20) / longitud del motivo⌋`. Si para algún motivo el
    suelo no cabe en ese tope, la configuración **se rechaza antes de
    simular**, nombrando el motivo, la secuencia o región, el tamaño de la
    ventana más corta y la densidad. Es determinista: o cabe siempre o no cabe
    nunca; no hay fallo por espacio agotado durante la ejecución ni
    reintentos (REQ-IND-56 y REQ-IND-57 no se aplican al plantado).
  - **Orden y azar.** Los tractos al azar entran en la referencia como regiones
    con su secuencia exacta, junto a los de los loci declarados y **antes del
    relleno** (REQ-REF-19), en la etapa 1 de REQ-REF-38. El azar es propio de
    cada ventana, de modo que un cambio en una ventana no mueve las demás
    (DTC-108). **Sin la tabla no se planta nada** y los bytes publicados son
    los de antes de este requisito; con ella, el relleno cambia a propósito.
  - **Relación con la detección.** Un tracto plantado al azar es secuencia de
    la referencia, no un locus declarado: **no tiene que coincidir** con un
    tramo detectado (REQ-REF-40), entra en el catálogo, si la detección lo
    encuentra, con origen `detected` y las fronteras del detector, y no lleva
    identificador propio. Uno que la detección no encuentra —por ejemplo
    porque el relleno dejó una `N` pegada a él— **se publica y la ejecución
    sigue** (REQ-MAN-99).
  - **Fuera de este requisito**, con su ampliación futura: tractos al azar con
    interrupciones o con copia final parcial (DTF-072), densidades distintas por
    región (DTF-073), perfiles incorporados del tipo «como el tomate» (DTF-074),
    plantado al azar en una referencia suministrada (DTF-075), motivos de siete
    o más pares de base (DTF-064) y tractos por debajo del suelo de la
    detección (DTF-068). La tabla medida en el tomate reducido se ofrece **como
    ejemplo en la guía**, no como valor por omisión.
- **REQ-IND-66.** El abanico de alelos generado debe simular **tantos linajes
  independientes como copias haplotípicas** tenga la población: una copia, un
  linaje. Cada linaje parte del alelo de la referencia y recibe un número de
  pasos sorteado de una Poisson de la media declarada; cada paso añade o quita
  **una unidad completa** según el sesgo. **La frecuencia de cada alelo debe ser
  la proporción de linajes que terminan en él.** El alelo de la referencia entra
  en el abanico **si algún linaje termina en él**, y su presencia **no se
  fuerza**: que desaparezca depende de los parámetros, no del modelo. En un
  locus que **absorbe** filas de la matriz (REQ-IND-70), el abanico **pierde el
  alelo cuya secuencia coincide con la de un alelo absorbido** —en esa secuencia
  manda la matriz— y, en cada población, los alelos que le quedan **llenan lo
  que dejan los absorbidos**: en la población `P`, cada alelo absorbido conserva
  su frecuencia de la matriz y cada alelo `j` que queda en el abanico recibe su
  proporción del abanico restante multiplicada por uno menos la suma de las
  frecuencias absorbidas en `P`. Si los absorbidos suman 1 en una población, el
  abanico, incluida la referencia, tiene peso cero en ella. *Nota del 03/11/2026 (indels poblacionales): se añadieron las dos últimas frases y la siguiente.* Si el
  abanico se queda **sin ningún alelo** porque todos coinciden con alelos
  absorbidos y estos suman menos de 1 en una población, **lo que falta lo
  completa el alelo de la referencia** (decisión del responsable, 03/11/2026).
- **REQ-IND-67.** Un linaje que llegue a un **borde** —el mínimo de una unidad
  completa en la tirada más larga, o el tope de unidades del locus— debe
  **detenerse ahí**. Los eventos que le quedaban **no se aplican**, no consumen
  aleatoriedad y se **cuentan aparte**. El borde no puede empujar al linaje en el
  sentido que queda libre: eso haría que el borde decidiera la biología en lugar
  del sesgo declarado. No es un error: un microsatélite en su mínimo es un
  resultado biológico legítimo.
- **REQ-IND-68.** La generación es **una sola tirada de inicialización de la
  diversidad**, no una simulación de generaciones. El modelo escalonado aplicado
  generación tras generación pertenece a la fase de evolución.
- **REQ-MAN-95.** Se debe publicar, **por alelo y no por locus**, el
  **origen** de cada alelo de repetición: declarado por el usuario o generado
  por deslizamiento. Los alelos de un locus **declarado** se publican en la
  configuración efectiva y en el manifiesto general; los de un locus
  **detectado**, en la tabla de alelos de REQ-MAN-98, y no en esos dos
  documentos. El origen del alelo y el del locus deben concordar. Desde el
  03/11/2026 hay dos orígenes más: `population_snvs`, para un alelo absorbido
  de la matriz (REQ-IND-70), que publica además el identificador de variante de
  su fila, y uno propio para el alelo de la referencia con un SNP escrito a mano
  aplicado, cuyo nombre fija el paso F2.2.28 del plan de *indels*. Un locus
  detectado o declarado puede llevar alelos de esos orígenes sin cambiar el
  suyo. *Nota del 03/11/2026 (indels poblacionales): se añadieron las tres
  últimas frases; hasta esta fecha solo había dos orígenes, declarado por el
  usuario o generado por deslizamiento.*
  *Nota del 01/11/2026 (entrega 4 bis del plan de detección, decisión del
  responsable): hasta esta fecha decía «La configuración efectiva y el
  manifiesto general deben publicar, por alelo y no por locus, el origen de
  cada alelo de repetición», sin distinguir declarados y detectados.*
  *Nota del 03/11/2026 (entrega 3 del plan de indels), decidido por el
  responsable el 03/11/2026:* el origen del alelo de la referencia con un SNP
  escrito a mano se llama `direct_event` y publica el identificador del
  evento. En la tabla de alelos, el identificador de variante o de evento va en
  una columna `variant_id` que existe solo cuando la ejecución publica algún
  alelo de esos dos orígenes (`.` en las demás filas); en el JSON, en un campo
  `variant_id` presente solo en esos alelos, con `null` en sus frecuencias
  declarada y efectiva.
- **REQ-MAN-96.** Un locus generado debe publicar además sus **parámetros**, la
  **versión de su algoritmo**, las de los algoritmos de azar que consume, el
  **nombre de su ámbito de azar** y la **versión del catálogo de ámbitos**, las
  **tres limitaciones declaradas del modelo palabra por palabra**, y la
  contabilidad de la generación: linajes, pasos sorteados, pasos aplicados y
  **pasos no aplicados al detenerse en un borde**. Los aplicados más los no
  aplicados deben sumar exactamente los sorteados. Para los loci
  **detectados**, lo que es común a todos —los parámetros del deslizamiento
  común, las versiones, el ámbito y la versión de su catálogo, los linajes y
  las tres limitaciones palabra por palabra— se publica **una sola vez**, en
  la sección de microsatélites de la configuración efectiva, y la contabilidad
  de cada uno —pasos sorteados, aplicados y no aplicados— en la tabla de
  alelos de REQ-MAN-98. La suma se exige locus a locus. *Nota del 01/11/2026
  (entrega 4 bis): las dos últimas frases se añadieron ese día; antes cada
  locus detectado repetía en la configuración efectiva y en el manifiesto todo
  el bloque, limitaciones incluidas.*
- **REQ-MAN-97.** Cuando se declare el multiplicador de REQ-CONF-141, la
  configuración efectiva y el manifiesto de evento deben publicarlo junto a la
  tabla de probabilidades por ciclo del tartamudeo clonal, y la fila de los
  homopolímeros debe llevar como fracción con PCR la que resulta de él. Sin
  multiplicador declarado **no se publica ningún campo nuevo**.
- **REQ-MAN-98.** Con la sección de microsatélites, la ejecución debe publicar el
  **catálogo de loci** de la simulación —cada locus, con su secuencia, su
  intervalo en coordenadas de la referencia final, su motivo y su **origen**:
  detectado o declarado—, los **criterios** con que se detectó, la **versión del
  algoritmo de detección**, los **recuentos de lo descartado** por criterio y
  longitud de motivo, y los tramos retirados por una variante con su causa
  (REQ-CONF-143). Los recuentos de descarte deben sumar lo que el barrido
  encontró. El catálogo viaja **aparte**, en una tabla y su metadato enlazados
  con huella desde la configuración efectiva (DTC-104; decidido en la pausa de
  la entrega 1 y concretado el 01/11/2026). **Los alelos de los loci
  detectados** viajan también aparte, en una tabla con una fila por alelo,
  enlazada con huella desde la configuración efectiva y listada en el
  manifiesto general: su secuencia, su origen, sus frecuencias declarada y
  efectiva, sus copias y su frecuencia realizadas y, por locus, la
  contabilidad del deslizamiento y sus bases de tracto. La configuración
  efectiva y el manifiesto general no publican nada propio de cada locus
  detectado, de modo que no crecen con su número; los loci declarados siguen
  publicándose enteros en ellos (entrega 4 bis, decisión del responsable del
  01/11/2026). La verdad y el VCF no cambian de formato. **Las absorciones**
  (REQ-IND-70) se publican así: la fila absorbida sigue en el TSV de la matriz,
  tal como se suministró; su alelo es una fila más de la tabla de alelos (un
  detectado) o de `repeat_loci` de la configuración efectiva (un declarado),
  con origen `population_snvs` y el identificador de variante, y con `.` en las
  frecuencias declarada y efectiva, porque son por población; el metadato del
  catálogo lleva una lista de absorciones con el identificador de variante, el
  locus y la causa, como la de retirados. Las frecuencias por población **no se
  publican** como números nuevos: se derivan de la auditoría de normalización de
  la matriz y del abanico publicado con la fórmula de REQ-IND-66. En la verdad,
  la fila absorbida no tiene caso propio: sus copias aparecen en el caso del
  microsatélite, con su secuencia; en el VCF, la variante sale en el registro
  del microsatélite como un alelo más. Se publican también, como limitaciones
  del modelo, que el haplotipo que lleva una variante absorbida **no desliza**
  (tiene una sola longitud; DTF-069) y que, con una matriz sacada de un VCF
  real, el deslizamiento sigue añadiendo longitudes que el dato no trae. *Nota del 03/11/2026 (indels poblacionales): se añadieron las absorciones; los tramos retirados quedan solo para lo
  que no cabe (REQ-CONF-143). La segunda limitación, la del VCF real, es un
  añadido del implementador de la entrega 0, derivado de la discusión de
  DP-IND-18 en el plan (riesgo de la sección 7); ninguna decisión la pedía.*
  *Nota del 03/11/2026 (entrega 3 del plan de indels), decidido por el
  responsable el 03/11/2026:* sin absorciones, la tabla de alelos conserva sus
  trece columnas y el metadato no gana nada; con alguna, la tabla gana la
  columna `variant_id` y el metadato, la lista de absorciones y las dos
  limitaciones. Los absorbidos de un mismo microsatélite que suman más de 1 en
  una población, pasada la tolerancia de DTC-049, no caben (REQ-IND-70). El
  alelo de la referencia que completa un abanico vacío se publica con origen
  `generated` y frecuencias declarada y efectiva 0.
- **REQ-MAN-99.** Con la tabla de REQ-CONF-144, la ejecución debe publicar
  **qué tractos plantó al azar** y si la detección los encontró, de modo que se
  distinga un tracto plantado al azar, uno declarado (origen `declared` en el
  catálogo) y uno salido por casualidad (un locus del catálogo que no cubre
  ninguna fila). *Requisito nuevo del 06/11/2026 (DP-SSRA-10 del plan de
  microsatélites al azar; DTC-108).*
  - **La tabla `planted_repeats.tsv`**, una fila por tracto plantado al azar,
    en el orden de las secuencias en la referencia y por inicio, con
    `sequence_id`, `start` y `end` (base uno, cerrado), `motif` (tal como quedó
    en la referencia, ya con la hebra), `copies` y `locus_id`: el primer locus
    del catálogo publicado que solapa el tracto con un motivo que es rotación
    del plantado, o `.` si no hay ninguno. Las fronteras del locus pueden no ser
    las del tracto: el relleno puede prolongarlo. La configuración efectiva la
    enlaza con huella y el manifiesto general la lista con su tamaño y su
    huella.
  - **Un bloque `reference.random_repeats` en la configuración efectiva**, con
    la tabla declarada, el margen, la versión del algoritmo
    (`ssr-planting-v1`), el nombre del ámbito de azar y la versión del catálogo
    de ámbitos, dónde se planta (secuencias enteras o regiones de detección),
    los recuentos por secuencia —ventanas, saltadas por un declarado,
    plantados, con locus y sin locus— y, palabra por palabra, las
    **limitaciones del plantado**: los tractos son puros y de copias completas;
    las copias por encima del suelo siguen una geométrica, cuya cola es más
    corta que la real en los motivos de 2 y 3 pb; y dos tractos plantados nunca
    caen en la misma ventana, de modo que la distancia entre vecinos no es la
    de un reparto independiente.
  - **Sin la tabla, ni la clave existe en la configuración efectiva ni se
    escribe el fichero**: los bytes publicados son los de antes. **Sin
    individuos** no hay catálogo (REQ-MAN-98) y todas las filas llevan `.`; la
    tabla sigue diciendo dónde está cada tracto. El fichero se escribe junto al
    catálogo y forma parte de la misma unidad en un paquete fallido. **La
    verdad y el VCF no cambian**: describen las copias respecto de la
    referencia, y los loci salen del catálogo como siempre.
- **REQ-VAL-60.** Un juez independiente debe **rehacer el abanico publicado** —
  desde la referencia publicada, los parámetros publicados y la semilla
  publicada— y contrastarlo con el escrito, alelo a alelo. El de un locus
  detectado lo rehace desde su fila del catálogo y el deslizamiento común de la
  sección de microsatélites publicados, y lo contrasta fila a fila con la tabla
  de alelos, incluida en cada fila la contabilidad del locus (frase añadida el
  01/11/2026, entrega 4 bis). No basta con reconstruir la configuración
  llamando al productor: eso compara el abanico consigo mismo y no puede
  fallar. En un locus que absorbe filas de la matriz, el juez quita él mismo el
  alelo duplicado y rehace con aritmética propia el reparto por población de
  REQ-IND-66. *Nota del 03/11/2026 (indels poblacionales): se añadió la última frase.*
  *Nota del 03/11/2026 (entrega 3 del plan de indels), decidido por el
  responsable el 03/11/2026:* si al quitar los duplicados el abanico queda
  vacío, el juez añade él mismo el alelo de la referencia con origen
  `generated` y frecuencias 0, como el productor.
- **REQ-VAL-61.** Al publicar, el juez de los recursos publicados debe atar a la
  calibración y a lo declarado las fracciones de entrada del tartamudeo clonal,
  en los **dos** documentos que las publican. En la configuración efectiva, el
  bloque entero —fracciones, multiplicador y probabilidades— debe coincidir
  exactamente con el que resuelve el TOML copiado en el paquete, que fija la
  fracción sin PCR de las seis longitudes de motivo y la con PCR de las de dos
  a seis a la calibración, y la con PCR de los homopolímeros a la calibración o,
  si se declaró, al multiplicador. En el manifiesto de evento, el bloque debe
  ser **idéntico** al de la configuración efectiva. No basta con comprobar que
  la probabilidad publicada sale de las fracciones publicadas: eso deja pasar
  unas fracciones cambiadas junto con su probabilidad.
- **REQ-VAL-62.** Al publicar, el juez de los recursos publicados debe atar los
  loci de repetición publicados al TOML copiado en el paquete y a la verdad
  publicada. En la configuración efectiva, los loci declarados —con sus
  alelos, declarados o generados— y los mínimos de admisión, y en la tabla de
  alelos los alelos de los loci detectados, deben coincidir **exactamente** con
  los que resuelve el TOML copiado sobre la referencia publicada, salvo, en la
  tabla, las columnas medidas: copias y frecuencia realizadas y bases de tracto
  del VCF. En el manifiesto general, la sección de loci —la de los declarados—
  debe coincidir exactamente con la que resuelve el TOML **salvo lo medido**:
  lo que solo sale del sorteo —copias sorteadas, copias
  realizadas y frecuencia realizada— y las bases de tracto **medidas** en la
  verdad y en el VCF; la cota declarada de bases de tracto de la verdad debe
  coincidir con la del TOML, y las bases medidas deben ser las que llevan la
  verdad y el VCF publicados, **recontadas sobre los propios ficheros**. En la
  configuración efectiva, la cota de bases de tracto —la de la verdad, la de
  cada locus, el tope declarado y las copias de la verdad por copia de
  haplotipo— debe coincidir exactamente con la que resuelve el TOML copiado, y
  su parte VCF, en total y por locus —los declarados en la configuración
  efectiva y los detectados en la tabla de alelos—, debe ser la que lleva el
  VCF publicado, atribuyendo cada registro de repetición al primer locus del
  catálogo que lo contiene; sin loci, la cota entera es cero. Las copias
  realizadas de cada alelo —en el manifiesto las de los declarados y en la
  tabla las de los detectados— deben ser las que lleva la verdad publicada,
  sumadas sobre los alelos que la verdad no distingue (mismas bases y mismos
  bloques). Esta comparación va **después** del juez de REQ-VAL-60, que sigue
  rehaciendo el abanico desde lo publicado. *Nota del 01/11/2026 (entrega 4
  bis): hasta esta fecha el requisito ataba todos los loci, con sus alelos, en
  la configuración efectiva y en el manifiesto general; desde entonces los
  detectados se atan en la tabla de alelos.*
- **REQ-VAL-63.** Al publicar, el juez de los recursos publicados debe exigir
  que cada parámetro del bloque de amplificación de la configuración efectiva
  (`technical_event.artifacts.pcr`) aparezca **idéntico** en el manifiesto de
  evento. Los recuentos realizados —familias, parejas, parejas duplicadas,
  fracción realizada, histograma de tamaños de familia, familias truncadas,
  intentos de composición, cobertura de moléculas distintas, cota de recursos y
  recuentos de linaje— quedan fuera: la configuración efectiva no los publica y
  atarlos exige rehacer la amplificación (DT-043).
- **REQ-VAL-64.** Un juez independiente debe comprobar el catálogo de loci
  publicado (REQ-MAN-98) **contra el FASTA final publicado y con aritmética
  propia, sin llamar al detector ni a la medida de pureza del productor**:
  hacerlo compararía el catálogo consigo mismo y no podría fallar. Debe exigir,
  de cada locus, que está dentro de su secuencia con una base a cada lado, que
  su motivo es primitivo y sale de las bases del tramo, que alcanza el mínimo
  de copias de su longitud de motivo y la pureza exigida, que no se solapa con
  otro, que cada locus declarado coincide con un tramo de un motivo
  compatible (REQ-REF-40), que los recuentos de descarte suman lo que el
  metadato dice y que cada tramo retirado por una variante contiene de verdad
  esa variante. **Límite declarado: el juez no puede comprobar la
  exhaustividad** —que no falte ningún tramo que cumpla los criterios—,
  porque exige un detector; esa garantía la dan las pruebas del proyecto con
  verdad plantada, y la documentación del juez lo dice. Con los criterios ya
  fijados (DTC-103), el juez exige además de cada tramo detectado la tirada
  mínima, el tope de unidades, que cabe en una región si las hay, que su
  puntuación es la de sus propias comparaciones y que su identificador sale de
  sus coordenadas (`src/repeat_catalog_validation.rs`, 01/11/2026), y que las
  filas declaradas de la tabla son los loci de `repeat_loci` de la
  configuración efectiva y las detectadas, los loci de la tabla de alelos, en
  el mismo orden. De la tabla de alelos exige además su forma, que las copias
  realizadas de cada locus suman las copias haplotípicas publicadas, que cada
  frecuencia realizada sale de sus copias y que los pasos aplicados y no
  aplicados suman los sorteados. *Nota del 01/11/2026 (entrega 4 bis): hasta
  esta fecha exigía «que la tabla dice lo mismo que `repeat_loci` de la
  configuración efectiva», cuando esa lista llevaba todos los loci.* Desde el
  03/11/2026 exige además, con la regla de tocar de REQ-IND-70 reescrita en el
  juez, que **cada absorción toca de verdad su locus y cabe en él** y que cada
  tramo retirado por un locus de la matriz lo toca y no cabe, contra el FASTA
  final y sin llamar al productor. *(Frase añadida el 03/11/2026, indels
  poblacionales; antes exigía que cada tramo retirado contuviera la posición de
  la variante.)*
  *Nota del 03/11/2026 (entrega 3 del plan de indels), decidido por el
  responsable el 03/11/2026:* el juez acepta la tabla de alelos con trece o
  catorce columnas y exige que la columna `variant_id` aparezca exactamente
  cuando hay alelos absorbidos o del SNP escrito a mano.
- **REQ-VAL-65.** Con la tabla de REQ-CONF-144, los jueces que ya releen lo
  publicado deben juzgar los **tractos plantados al azar** (REQ-MAN-99) **sin
  llamar a la función que los planta**, con aritmética propia. *Requisito nuevo
  del 06/11/2026 (DP-SSRA-11 del plan de microsatélites al azar; DTC-108).*
  - El **juez de los recursos publicados**, que ya regenera la referencia
    simulada, debe exigir de la tabla de plantados: cada fila en una secuencia
    de la referencia y dentro de ella; su longitud, igual a sus copias por la
    longitud del motivo; su motivo, uno de la tabla declarada o su complemento
    inverso; sus copias, entre el suelo y el tope de REQ-CONF-144, recalculados;
    como mucho una fila por ventana, entera dentro de ella con el margen;
    ninguna en una ventana saltada; tantas filas como ventanas no saltadas; el
    orden; los recuentos del bloque de la configuración efectiva, iguales a lo
    que la tabla dice; y la huella de la tabla, igual a la enlazada. Después
    debe **regenerar el FASTA** con los declarados y los plantados construidos
    con su propio cálculo, y compararlo base a base con el publicado.
  - El **juez del catálogo** (REQ-VAL-64) debe exigir de la columna `locus_id`:
    que un identificador existe en el catálogo publicado, solapa la fila y
    tiene por motivo una rotación del plantado; y que una fila con `.` no
    tiene **ningún** locus del catálogo que la solape con motivo rotado.
  - **Límite declarado** en la documentación de los dos: no pueden comprobar
    que el sorteo siga la distribución declarada ni que la tabla venga de esa
    semilla; eso lo prueban los vectores congelados y las pruebas estadísticas
    del plantado.
- **REQ-UI-16.** La interfaz debe ofrecer un **control para elegir** entre
  declarar los alelos de un locus y generarlos, y **enseñar solo la tabla que
  corresponda**: con «declarar», las de alelos e interrupciones; con «generar»,
  la de los parámetros del generador. Enseñar las dos a la vez invitaría a
  escribir un documento que el lector rechaza.
- **REQ-UI-17.** La interfaz debe ofrecer un **panel para detectar
  microsatélites** que escriba la sección de REQ-CONF-142: el control que la
  activa, los seis mínimos de copias mostrando los valores por omisión, los
  demás ajustes de la sección y el deslizamiento común **sin ningún valor
  rellenado**, de modo que quien no lo escriba reciba el rechazo del lector y
  no un valor puesto por la interfaz. El editor de loci declarados solo escribe
  loci cuando la sección está presente y sirve para ajustar parámetros
  (REQ-REF-40). Todo campo del panel respeta la equivalencia entre interfaz,
  TOML y configuración efectiva de REQ-UI-01.
  **Desde el 06/11/2026 (microsatélites al azar, DP-SSRA-12):** con una
  referencia simulada y la casilla de microsatélites marcada, el panel ofrece
  además una casilla «Plantar microsatélites al azar» y una tabla editable de
  tres columnas —`motif`, `per_mb` y `mean_extra_copies`— que escribe la tabla
  de REQ-CONF-144. La tabla **nace vacía**: la interfaz no rellena ninguna fila
  ni ofrece cargar la tabla de ejemplo, que está en la guía, y una tabla vacía
  la rechaza el lector. Con una referencia suministrada ni la casilla ni la
  tabla aparecen. *Párrafo añadido el 06/11/2026; el anterior no cambia.*
- **REQ-CONF-96.** La configuración debe permitir definir o generar por regiones
  secuencias repetitivas, duplicadas o altamente homólogas destinadas a producir
  baja mapeabilidad. También debe poder aprovechar las repeticiones y variantes
  estructurales ya presentes en los genomas simulados.
- **REQ-CONF-97.** La configuración debe rechazar parámetros exclusivos de
  alineamientos sintéticos directos e indicar DTF-051 como destino.
- **REQ-CONF-98.** La configuración debe rechazar antes de generar datos toda
  solicitud de alineamientos directos e identificar el parámetro incompatible.
- **REQ-CONF-99.** La configuración debe permitir generar lecturas quiméricas,
  formadas por fragmentos que no eran contiguos en el genoma o haplotipo de
  origen, con una frecuencia configurable. Los perfiles tecnológicos que
  contemplen este mecanismo deben aportar valores predeterminados. El perfil
  inicial fija frecuencia cero. En F4, esa frecuencia es la fracción de parejas
  limpias que se transforman en quiméricas antes de contaminación y
  demultiplexado: no añade ni retira parejas. Cada quimera une exactamente dos
  segmentos, con punto de unión uniforme entre las bases internas del inserto;
  las fuentes se eligen entre posiciones válidas no contiguas. La primera fuente
  es el prefijo de la plantilla original; para un inserto de longitud `L`, el
  punto `b` se sortea uniformemente en `1..L-1` y la segunda fuente aporta
  exactamente `L-b` bases. Sus candidatas son todos los intervalos válidos de
  esa longitud en las copias del mismo individuo y biblioteca, ordenados por
  identificador de secuencia en orden de bytes de su nombre —no en el orden de
  declaración de la referencia—, después por índice de copia y después por
  inicio (DTC-084, corregida el 27/10/2026); se excluye una candidata de la misma copia que
  solape o toque el intervalo del prefijo. Se elige uniformemente una candidata
  restante. Las dos fuentes se leen en orientación directa de su copia y la
  disposición PE normal se aplica después al inserto compuesto. Pueden proceder
  de cromosomas, *scaffolds*, haplotipos o copias distintos, pero nunca de
  individuos o bibliotecas diferentes. Si una pareja seleccionada no tiene
  candidata válida, la ejecución falla antes de publicar salidas. Cada pareja
  limpia se selecciona de forma independiente con un sorteo Bernoulli de esa
  tasa; el recuento realizado se informa y no se fuerza al valor esperado.
- **REQ-CONF-100.** La configuración debe definir un umbral general para decidir
  qué *scaffolds* reciben un mínimo de un entrecruzamiento por bivalente y
  meiosis. Debe elegir una sola unidad para esa regla: longitud genética en cM o
  longitud física en bases. No debe mezclar ambas unidades dentro de la misma
  regla. Debe permitir sustituir el valor general para *scaffolds* concretos,
  conservando la unidad elegida.
- **REQ-CONF-101.** Una misma ejecución biológica debe poder definir cero, uno o
  varios eventos de observación o muestreo. Cada salida asociada a una
  observación, incluido un VCF, FASTQ, BAM o CRAM, debe pertenecer a un evento
  explícito con identificador único, selección de individuos, referencias
  aplicables, salidas y subsemilla. Cero eventos significa que no se genera
  ninguna salida asociada a eventos; no debe crearse un evento implícito.
- **REQ-CONF-102.** Un evento que genere FASTQ, BAM o CRAM debe seleccionar
  exactamente una tecnología, un perfil tecnológico y una tanda. Debe declarar
  exactamente una biblioteca por cada individuo seleccionado y tratar juntas
  todas las bibliotecas dentro de la única tanda. Cuando genere BAM o CRAM debe
  seleccionar además exactamente un mapeador conforme al modo configurado. Un
  evento que solo solicite verdad genotípica o VCF no constituye un experimento
  de secuenciación y no debe declarar tecnología, perfil, bibliotecas, tanda ni
  mapeador. Eventos distintos pueden usar valores distintos sin compartir
  lecturas ni resultados técnicos.
- **REQ-CONF-103.** La configuración debe permitir solicitar de forma
  independiente, para cada evento, su VCF de verdad, sus FASTQ y sus BAM o CRAM,
  respetando las dependencias entre el modo realista y las salidas solicitadas.
- **REQ-CONF-104.** La configuración evolutiva debe indicar si permite que una
  subpoblación se extinga cuando un resultado de la simulación produce N
  realizado igual a 0. El valor global predeterminado debe ser desactivado y
  debe poder sustituirse por subpoblación y fase evolutiva conforme a la
  dominancia de REQ-CONF-118. Esta opción es distinta de programar un evento
  explícito de extinción.
- **REQ-CONF-105.** Si una generación contiene varios eventos demográficos, la
  configuración debe indicar su orden total de forma explícita y sin
  ambigüedades. No debe inferirse un orden a partir de cómo aparezcan campos no
  ordenados en el fichero.
- **REQ-CONF-106.** Cuando un conjunto de frecuencias o probabilidades deba sumar
  1, el sistema debe comparar la suma con 1 mediante una tolerancia general
  configurable. Si la desviación está dentro de la tolerancia y la suma permite
  normalizar, debe dividir los valores por su suma, registrar los valores antes
  y después y continuar. Si la desviación supera la tolerancia o la suma no
  permite normalizar, debe rechazar la configuración. El valor predeterminado
  exacto de esta tolerancia se fijará durante la implementación.
- **REQ-CONF-107.** La tolerancia general de normalización solo debe corregir
  pequeñas desviaciones de suma. No debe sustituir tolerancias con otra finalidad
  ya acordadas, incluida `0,5/C` para aproximar frecuencias objetivo mediante
  recuentos enteros en el modo controlado.
- **REQ-CONF-108.** La división, la fundación, la migración y la selección de
  descendientes deben usar un único catálogo declarativo de reglas. El catálogo
  debe admitir identificadores concretos, selección aleatoria, pertenencia a una
  población o grupo configurado y presencia de un alelo, genotipo, dosis o
  haplotipo configurado en uno o varios loci. Las condiciones deben poder
  combinarse mediante Y, O y NO, y la cantidad debe expresarse como un número
  exacto o una proporción.
- **REQ-CONF-109.** Una proporción del catálogo común debe interpretarse como la
  probabilidad individual de seleccionar cada elegible y producir un recuento
  aleatorio reproducible. Un número exacto debe seleccionar sin reemplazo y
  fallar si no hay suficientes elegibles. Deben registrarse regla, cantidad o
  proporción solicitada, elegibles, seleccionados y cantidad o proporción
  realizada. Las reglas deben evaluarse sobre la verdad biológica, no sobre
  evidencia técnica posterior.
- **REQ-CONF-110.** Las reglas del catálogo común deben ser declarativas, es
  decir, describir condiciones que el programa conoce y puede validar. La
  primera versión no debe ejecutar scripts, fragmentos de código ni funciones
  personalizadas. Añadir una clase de regla distinta debe requerir ampliar el
  programa y su especificación, no introducir código desde la configuración.

- **REQ-CONF-111.** La reproducibilidad debe declararse y comprobarse en cuatro
  niveles separados: decisiones biológicas; lecturas y decisiones técnicas
  aleatorias; equivalencia semántica de las salidas; e identidad binaria de los
  ficheros. Alcanzar un nivel no debe implicar automáticamente los siguientes.
- **REQ-CONF-112.** El nivel biológico debe garantizar las mismas decisiones y
  la misma verdad biológica con la misma semilla, configuraciones efectivas,
  entradas, perfiles y versión del simulador. Las decisiones de muestreo y de
  cada evento deben usar flujos o subsemillas aislados para que añadir o retirar
  una observación técnica no altere la trayectoria biológica.
- **REQ-CONF-113.** El nivel de lecturas y decisiones técnicas aleatorias debe
  garantizar las mismas secuencias, calidades, procedencias y artefactos
  simulados cuando coincidan la subsemilla del evento, la versión del simulador,
  las configuraciones efectivas, las entradas, los perfiles y las dependencias
  que intervienen en esas decisiones.
- **REQ-CONF-114.** La equivalencia semántica debe evaluarse sobre el contenido
  lógico de cada salida y no sobre sus bytes. Para salidas producidas por una
  herramienta externa solo podrá declararse cuando coincidan su versión,
  parámetros y las demás condiciones que el simulador haya verificado como
  compatibles. El manifiesto debe declarar las condiciones comprobadas y si el
  nivel se alcanzó o no se garantiza.
- **REQ-CONF-115.** La identidad binaria no debe garantizarse de forma general.
  Solo podrá declararse para una clase de salida y unas condiciones concretas si
  se ha verificado expresamente. Las diferencias limitadas a compresión,
  ordenación equivalente o metadatos no biológicos no invalidan por sí mismas
  los niveles anteriores.

- **REQ-CONF-116.** Cada parámetro debe tener un valor general o predeterminado,
  o una regla base sin selectores, salvo que su familia exija expresamente otra
  forma. Una sustitución debe contener uno o más selectores admitidos para su
  familia y solo debe aplicarse cuando todos coincidan con el objeto y el estado
  evaluados.
- **REQ-CONF-117.** La especificidad dentro de cada eje debe ordenarse así:
  generación sobre fase sobre ausencia; subpoblación sobre población sobre
  ausencia; locus sobre región sobre secuencia sobre ausencia; evento técnico
  concreto sobre ausencia; e individuo concreto sobre ausencia. En un eje
  nominal ya admitido, como grupo o bloque, una coincidencia concreta debe ser
  más específica que su ausencia. No debe existir prioridad implícita entre
  ejes distintos. Esta ordenación solo se aplica después de que la fase
  propietaria haya validado el contexto con sus datos reales. F2 aportará loci
  y posiciones; F6, población y subpoblación; y F7, fases e intervalos de
  generaciones. F1 solo resolverá los valores y selectores que consuman
  realmente sus recorridos de configuración y referencias; no construirá
  dominios sintéticos ni inferirá relaciones de fases posteriores desde listas
  planas de identificadores.
- **REQ-CONF-118.** Una regla A debe dominar a otra B cuando sea igual o más
  específica en todos los ejes admitidos y aplicables y estrictamente más
  específica en al menos uno. Tras reunir las reglas aplicables se deben retirar
  las dominadas. Una única regla máxima determina el valor efectivo. Varias
  máximas incomparables deben causar un rechazo previo aunque sus valores
  coincidan; el diagnóstico debe identificar parámetro, objeto o ámbito y todas
  las reglas en conflicto. El conflicto solo se resuelve eliminando una regla o
  añadiendo una regla combinada que coincida en los ejes necesarios y domine a
  las anteriores.
- **REQ-CONF-119.** Dos reglas del mismo parámetro con exactamente los mismos
  selectores deben rechazarse antes de simular aunque expresen el mismo valor.
- **REQ-CONF-120.** Un selector no admitido por la familia del parámetro debe
  rechazarse antes de simular e identificar el campo y el ámbito no permitido.
  Una regla base continúa hasta que otra regla aplicable la sustituya; una regla
  de fase solo actúa dentro de esa fase y una de generación solo en esa
  generación. Una sustitución individual se limita a los individuos
  preexistentes de REQ-CONF-17 y REQ-CONF-18: no se hereda a descendientes
  futuros ni modifica retroactivamente su creación.
- **REQ-CONF-121.** Las familias de parámetros deben admitir únicamente los ejes
  de esta matriz normativa; cada celda se limita a los parámetros para los que
  los requisitos de esa familia ya declaran una sustitución:

  | Familia | Ejes de sustitución admitidos en v1 | Herencia o vigencia |
  | --- | --- | --- |
  | Estructura y ploidía | secuencia | toda la ejecución |
  | Creación, frecuencias y mutación | individuo preexistente; población o subpoblación; fase o generación; secuencia, región o locus; grupo o bloque cuando esté definido | base hasta sustitución; fase y generación en su intervalo; individuo sin herencia a descendientes |
  | Demografía, migración, reproducción y selección | población o subpoblación; fase o generación; locus solo para condiciones genéticas ya admitidas; grupo cuando esté definido | base hasta sustitución; fase y generación en su intervalo |
  | Recombinación | grupo y secuencia | toda la ejecución o el grupo declarado |
  | WGS, cobertura, perfiles y errores | evento técnico, individuo, secuencia y región | dentro del evento técnico; una regla sin evento conserva su vigencia declarada |
  | Contaminación y demultiplexado | evento técnico e individuo o muestra representada por su biblioteca | solo dentro de la tanda del evento técnico |
  | Salidas y eventos de observación | evento técnico; individuo como miembro seleccionado, no como modificación biológica | solo dentro del evento técnico |

- **REQ-CONF-122.** Los parámetros biológicos no deben admitir el evento
  técnico como selector. Un evento técnico materializa la verdad ya existente y
  ninguna sustitución técnica puede cambiar genotipo, genealogía, trayectoria
  biológica ni verdad. Los eventos demográficos o reproductivos conservan sus
  campos y ejes biológicos y no deben interpretarse como eventos técnicos.
- **REQ-CONF-123.** La configuración efectiva debe registrar, para cada
  parámetro y objeto evaluado, el valor efectivo, la regla ganadora y la
  procedencia y selectores de esa regla. Ante un rechazo por ambigüedad, el
  diagnóstico debe conservar todas las reglas máximas en conflicto.
  Cuando una fase resuelva una relación jerárquica real, debe conservar además
  la versión y procedencia de los datos que acreditan esa relación. La fase
  propietaria define y valida ese contrato junto con su primer consumidor; no
  se exige a F1 publicar una evidencia sintética independiente ni anticipar el
  orden de parámetros que aún no consume.

- **REQ-CONF-124.** La configuración general debe permitir declarar una
  referencia reducida con identificador propio a partir de un FASTA real
  suministrado, identificando el FASTA de origen y un `region_size_bases`
  entero positivo. La unidad normativa es la base; una interfaz puede mostrar
  el valor convertido a kb sin cambiar ni redondear el valor almacenado.
- **REQ-CONF-125.** Cada referencia reducida debe declarar exactamente uno de
  estos dos objetivos mutuamente excluyentes: `target_bases`, entero positivo,
  o `reduction_percent`, porcentaje finito en el intervalo `(0,100)`. Declarar
  ambos, ninguno o un valor fuera de su dominio debe rechazarse antes de copiar
  regiones. El objetivo retenido debe ser menor que el tamaño elegible; para
  conservar la referencia completa se usa directamente la referencia
  suministrada, no una referencia reducida idéntica.
- **REQ-CONF-126.** La selección de regiones de cada referencia reducida debe
  usar la semilla raíz de la ejecución y una subsemilla propia derivada del
  identificador estable de la referencia. No debe consumir un generador global
  mutable ni cambiar al añadir individuos, eventos técnicos o salidas.
- **REQ-CONF-127.** La configuración efectiva debe registrar el FASTA e ID de
  origen, el ID derivado, `region_size_bases`, la modalidad y valor del objetivo,
  el número exacto de bases derivadas, la semilla y subsemilla aplicables y la
  versión de la regla de selección. Debe conservar los valores declarados sin
  sustituirlos silenciosamente por el resultado realizado.
- **REQ-CONF-128.** La creación aleatoria de individuos desde una población de
  origen debe aceptar exactamente una matriz de frecuencias SNV canónica ya
  preparada o solicitar que el simulador la genere. La matriz debe pertenecer a
  una única referencia estructural y contener una o varias poblaciones. Cada
  individuo debe seleccionar exactamente una de ellas; sus IDs deben coincidir
  literalmente y no se admite mezcla de ancestrías en F2. Varias referencias
  exigen matrices independientes y una población no seleccionada puede
  conservarse como disponible sin intervenir en los cálculos realizados. La
  «matriz de frecuencias SNV» es, desde el 03/11/2026, la matriz de variantes
  pequeñas de REQ-IND-60, con SNV e *indels*; su nombre no cambia. *Nota del 03/11/2026 (indels poblacionales): se añadió la última frase.*
- **REQ-CONF-129.** La generación de una matriz de frecuencias SNV debe poder
  configurar exactamente uno de: número exacto de loci candidatos, media
  Poisson o densidad por Mb convertida a media sobre las bases elegibles; además
  debe configurar la distribución espacial, el espectro de sustituciones y un
  espectro de frecuencias `alt_af`. El número exacto se conserva como candidatos
  y la media/densidad registra media y sorteo; un candidato descartado después
  no se reemplaza. En el modo `exact`, las cuotas por fila se calculan primero
  mediante mayores restos. Después, cada población permuta reproduciblemente
  todos los `variant_id` canónicos mediante una subsemilla exclusiva de
  asignación y aplica las cuotas siguiendo esa permutación; está prohibido
  asociar las filas por coordenada u orden canónico de variante. El valor dentro
  de un intervalo se obtiene con otro flujo separado por población y
  `variant_id`; una fila `fixed` asignada no consume RNG para el valor y una fila
  con cuota cero no consume RNG. V1 debe incluir el ejemplo explícito y versionado
  `human_1000g_global_sfs_approx_v1`, aproximación GLOBAL a los recuentos
  publicados finales de 1000 Genomes, con fuente, receta, transformación y
  SHA-256. No constituye perfiles exactos por superpoblación. Es solo un ejemplo
  seleccionable: nunca se carga por defecto. La persona usuaria debe elegir
  expresamente ese perfil o suministrar un perfil válido, que puede ser distinto
  para cada población. La generación puede pedir además ***indels* pequeños**
  con la tabla opcional `[population_snvs.generate.indels]` (§4.3.1): su
  cantidad, con el mismo campo que el padre según su `count_mode` y **sin valor
  por omisión**; la proporción de inserciones (`insertion_fraction`, 0,34 por
  omisión); el parámetro de la longitud geométrica truncada
  (`length_geometric_p`, 0,30 por omisión) y la longitud máxima (`max_length`,
  umbral efectivo menos 1 por omisión, rechazada si lo iguala o lo supera). La
  distribución espacial y el espectro de frecuencias son los del padre. Los dos
  primeros valores por omisión salen de **Montgomery y col. (2013)** —razón
  deleción:inserción 1,96 y longitud media 3,3 pb— y se publican con la cita y
  con el aviso de que son de genomas humanos, de todos los contextos de
  secuencia, y de que la razón está polarizada respecto del estado ancestral
  mientras la matriz cuenta respecto de la referencia (decisión del
  responsable, 03/11/2026; DTC-106). Un campo
  desconocido dentro de la tabla se rechaza. Sin la tabla, la matriz generada es
  la de hoy. *Nota del 03/11/2026 (indels poblacionales): se añadió la tabla de indels.*
- **REQ-CONF-130.** Al convertir una matriz de frecuencias en genotipos, cada
  población de origen debe elegir entre Hardy-Weinberg, que es el modo
  predeterminado, y un coeficiente de endogamia `F`. El coeficiente `F` solo se
  admite en diploides y debe estar entre 0 y 1, inclusive; en haploides y
  poliploides se mantiene Hardy-Weinberg o una distribución genotípica explícita
  ya admitida, sin inferir una generalización de `F`.

- **REQ-TEC-01.** Cada evento que genere FASTQ, BAM o CRAM constituye también su
  único experimento de secuenciación, sin una identidad de experimento separada,
  y debe seleccionar exactamente una tecnología. No debe mezclar lecturas
  cortas tipo Illumina de perfiles distintos dentro del mismo evento. PacBio
  HiFi queda aplazado en DTF-049. Un evento que solo produzca verdad genotípica o VCF no constituye un
  experimento de secuenciación.
- **REQ-TEC-02.** Cada experimento debe contener exactamente una tanda y una o
  varias bibliotecas: exactamente una por cada individuo seleccionado. Todas las
  bibliotecas deben tratarse conjuntamente en la tanda y ser compatibles con la
  tecnología, el perfil de lecturas y el mapeo seleccionados para el evento. La
  primera versión no debe admitir carriles.
- **REQ-TEC-03.** La configuración debe permitir crear experimentos separados
  por tecnología a partir de la misma simulación biológica, incluidos eventos de
  muestreo distintos, con trazabilidad entre ellos y sin mezclar sus archivos ni
  reutilizar sus lecturas. Otra biblioteca del mismo individuo, otra tanda, otro
  perfil o tecnología y todo control independiente deben declararse mediante
  otro evento.
- **REQ-TEC-04.** El mapeador, el *preset* y sus parámetros deben ser
  compatibles con la única tecnología del experimento y aplicarse de forma
  coherente a todas sus bibliotecas, a su única tanda y a todas sus referencias.
- **REQ-TEC-05.** Dos perfiles que requieran modelos de error, calidades o
  parámetros de mapeo distintos deben considerarse tecnologías experimentales
  diferentes aunque pertenezcan al mismo fabricante. Cada tecnología admitida
  debe tener un identificador y una versión explícitos en la configuración.
- **REQ-TEC-06.** Todo experimento de la primera versión debe representar WGS de
  DNA genómico. La configuración debe rechazar paneles dirigidos, amplicones,
  GBS y otros protocolos de captura o reducción de representación.
- **REQ-TEC-07.** F4 registra la preparación de cada biblioteca, `pcr_free` o
  `pcr`. Con `pcr_free` rechaza todo parámetro de amplificación e indica DTF-056
  solo para lo que sigue aplazado.
- **REQ-TEC-08.** El perfil WGS amplificado `pcr` es un perfil de **preparación
  de biblioteca** WGS; F4 no lo representa como secuenciación dirigida por PCR,
  que sigue aplazada en DTF-002.
- **REQ-TEC-09.** F4 solo debe admitir lecturas cortas Illumina *paired-end*.
  Debe rechazar Illumina *single-end* e indicar DTF-057, y rechazar PacBio HiFi,
  Oxford Nanopore y PacBio CLR como tecnologías de simulación con destino
  DTF-049 y DTF-001.
- **REQ-TEC-10.** La configuración efectiva y el manifiesto deben registrar el
  tipo de preparación WGS, el perfil, sus valores predeterminados y todas las
  sustituciones aplicadas.

- **REQ-FMT-01.** La configuración debe permitir elegir CRAM o BAM como formato
  del alineamiento final por individuo. Si se omite la elección, debe usarse
  CRAM; BAM debe ser una alternativa configurable.
- **REQ-FMT-02.** Todos los BAM o CRAM finales deben entregarse ordenados por
  coordenadas de forma predeterminada y acompañados de un índice compatible,
  como CRAI, BAI o CSI según el formato, el tamaño y las necesidades efectivas.
- **REQ-FMT-03.** La configuración efectiva debe registrar el formato, el orden
  y el tipo de índice de los alineamientos finales.
- **REQ-FMT-04.** Antes de considerar completo un resultado, el sistema debe
  validar que cada alineamiento final, su índice y su referencia sean compatibles
  y detener la ejecución e impedir que el conjunto afectado se marque como
  completo si no lo son.
- **REQ-FMT-05.** El VCF multimuesta de verdad debe entregarse de forma
  predeterminada ordenado según el orden de los cromosomas o *scaffolds* de la
  referencia y por coordenada dentro de cada secuencia, comprimido con BGZF e
  indexado mediante TBI o CSI según corresponda.
- **REQ-FMT-06.** La configuración debe permitir solicitar como alternativa un
  VCF de texto sin comprimir. La configuración efectiva y el manifiesto deben
  registrar el orden, la compresión y el tipo de índice aplicables.
- **REQ-FMT-07.** Antes de completar la ejecución, el sistema debe validar la
  coherencia del VCF, su compresión e índice cuando correspondan, y su cabecera y
  referencia. Una salida que no supere esta validación debe detener la ejecución
  e impedir que el conjunto afectado se marque como completo.

### 4.2. Referencias, FASTA y cambios estructurales

- **REQ-REF-01.** La referencia inicial debe poder obtenerse de dos formas:
  simulada por el programa según la configuración o suministrada como un FASTA
  real de entrada.
- **REQ-REF-02.** Un genoma de referencia debe poder contener uno o varios
  cromosomas o *scaffolds*, cuyos tamaños y tamaño total pueden variar según la
  configuración cuando el genoma sea simulado.
- **REQ-REF-03.** Cada genoma de referencia, tanto inicial como derivado, debe
  guardar toda su secuencia en un único fichero FASTA.
- **REQ-REF-04.** El único FASTA de una referencia debe poder contener uno o
  varios cromosomas o *scaffolds*.
- **REQ-REF-05.** En v1, una referencia debe tener cero índices durante una
  ejecución normal y puede tener un único índice FAI cuando una operación lo
  necesite. Ese FAI debe crearse bajo demanda y no debe publicarse como salida
  normal. La coexistencia de varios índices de referencia queda aplazada a
  DTF-048.
- **REQ-REF-06.** El sistema debe generar para cada referencia todos los tipos de
  índice que necesiten las operaciones o los formatos utilizados.
- **REQ-REF-07.** El sistema debe conservar si la referencia inicial fue
  simulada o suministrada y, en el segundo caso, cuál fue el archivo FASTA de
  origen.
- **REQ-REF-08.** El sistema debe permitir crear una nueva referencia
  estructural a partir de otra referencia disponible previamente, incluida una
  referencia inicial simulada o suministrada. La referencia de partida se
  denomina referencia de origen.
- **REQ-REF-09.** La nueva referencia estructural debe diferenciarse de su
  referencia de origen únicamente por las duplicaciones, deleciones, inversiones
  y translocaciones solicitadas.
- **REQ-REF-10.** El sistema debe conservar la relación entre cada referencia
  estructural y su referencia de origen, junto con los cambios que las
  distinguen.
- **REQ-REF-11.** El sistema debe permitir que haya dos o más referencias
  estructurales disponibles.
- **REQ-REF-12.** Antes de iniciar la simulación, el sistema debe validar el
  FASTA real suministrado.
- **REQ-REF-13.** El FASTA suministrado debe ser legible, contener al menos una
  secuencia no vacía y tener identificadores de secuencia no vacíos y únicos.
  El identificador debe ser el primer elemento no vacío de la cabecera después
  de `>`, terminado por el primer espacio o carácter de separación. El resto de
  la cabecera debe conservarse por separado como descripción completa y no debe
  participar en la comprobación de unicidad.
- **REQ-REF-14.** Las secuencias del FASTA suministrado deben contener únicamente
  A, C, G, T y N. Se deben aceptar tanto mayúsculas como minúsculas. N es el
  único símbolo admitido para una base desconocida o no determinada. Debe
  conservarse exactamente, ocupar su coordenada y contar en la longitud de la
  secuencia; nunca debe resolverse al azar ni sustituirse silenciosamente por
  A, C, G o T.
- **REQ-REF-15.** El FASTA suministrado no debe contener símbolos que representen
  huecos (*gaps*), códigos IUPAC de ambigüedad distintos de N ni ningún otro
  símbolo diferente de los admitidos en REQ-REF-14.
- **REQ-REF-16.** Si el FASTA suministrado incumple cualquiera de estos
  requisitos, el sistema debe detener la ejecución antes de generar resultados
  y explicar claramente los errores detectados.
- **REQ-REF-17.** Una vez validado, el sistema debe copiar el FASTA suministrado
  al directorio de resultados, es decir, a la carpeta que reúne las salidas de
  la ejecución.
- **REQ-REF-18.** La ejecución debe usar la copia guardada en el directorio de
  resultados como referencia inicial y no debe modificar el archivo original.
- **REQ-REF-19.** Una referencia simulada debe poder incluir repeticiones en tándem
  definidas en loci concretos o generadas según la configuración aleatoria y
  regional, y su secuencia FASTA debe reflejar los motivos, copias e
  interrupciones realizados. Para ello, el generador de referencia simulada debe
  admitir **regiones declaradas con su secuencia exacta** además del relleno
  aleatorio, en el orden secuencias y tamaño → regiones declaradas → relleno.
  Con la lista de regiones vacía, el consumo aleatorio y los bytes publicados
  deben ser idénticos a los de una referencia sin esta capacidad (decisión
  S-03). En un locus declarado con **un solo motivo**, el tracto que la
  referencia simulada lleva ocupa exactamente el tramo declarado, de `start` a
  `end` inclusive, y es el motivo repetido desde su primera base; si la
  longitud del tramo no es múltiplo de la del motivo, la última copia queda
  parcial (decisión del responsable, 01/10/2026). En un locus **compuesto**,
  la configuración declara en `reference_units` cuántas unidades enteras lleva
  cada bloque en la referencia, en el orden de sus motivos; es obligatorio con
  referencia simulada, se rechaza en un locus de un solo motivo y con
  referencia suministrada —salvo en un locus que **inserta** su tracto en una
  referencia suministrada, donde es obligatorio también con un solo motivo
  (REQ-REF-37)—, y la suma de unidades por longitud de cada motivo
  tiene que ser exactamente la longitud del tramo, o la configuración se
  rechaza antes de simular nombrando el locus, la suma y el tramo. Cada bloque
  se coloca con su motivo repetido, en orden (decisión del responsable,
  01/10/2026).
  *Nota del 06/11/2026 (microsatélites al azar, DP-SSRA-01 y DP-SSRA-07):* las
  repeticiones «generadas según la configuración aleatoria y regional» son el
  **plantado de REQ-CONF-144**: tractos puros de copias completas, con los
  motivos y densidades de una tabla declarada, colocados como regiones con su
  secuencia exacta antes del relleno, junto a las de los loci declarados. La
  parte **regional** la cubren las regiones de detección de REQ-CONF-142 (con
  ellas se planta solo dentro); densidades distintas por región quedan en
  DTF-073, y las interrupciones de un tracto plantado al azar, en DTF-072.

- **REQ-REF-20.** Las referencias deben poder contener regiones repetitivas,
  duplicadas o altamente homólogas definidas o generadas para evaluar baja
  mapeabilidad, incluidas las originadas por repeticiones o variantes
  estructurales ya configuradas.
- **REQ-REF-21.** Cada CRAM debe estar asociado inequívocamente al FASTA exacto
  de la referencia contra la que se mapeó. Ese FASTA debe almacenarse entre los
  recursos comunes de la ejecución y enlazarse desde el evento; no debe
  sustituirse por otra referencia. Al exportar el evento debe copiarse al paquete
  autocontenido.
- **REQ-REF-22.** Cada secuencia debe clasificarse explícitamente como cromosoma
  o *scaffold* en la configuración efectiva y en la salida estructurada.
- **REQ-REF-23.** Toda secuencia de DNA suministrada mediante la configuración,
  un catálogo, un motivo, una inserción u otra entrada estructurada, y toda
  secuencia generada por el simulador, debe usar exclusivamente A, C, G, T y N,
  sin distinguir mayúsculas de minúsculas durante la validación. Cualquier otro
  símbolo debe rechazarse antes de usar la secuencia e identificarse en el
  diagnóstico. Las bases `N` de referencias, haplotipos, secuencias explícitas
  o copias deben conservarse con su posición. Una referencia nueva generada
  aleatoriamente puede declarar una fracción independiente de posiciones `N`;
  entre las posiciones restantes, las frecuencias A, C, G y T deben sumar 1.
- **REQ-REF-24.** El sistema debe poder crear una referencia reducida con ID
  propio a partir de las regiones de los cromosomas o *scaffolds* de un FASTA real
  suministrado. La referencia reducida es una referencia derivada de
  preparación y no debe modificar ni reemplazar la copia autoritativa del FASTA
  de origen.
- **REQ-REF-25.** El FASTA de origen de una reducción debe superar exactamente
  el mismo preflight, copia byte a byte, validación de cabeceras y alfabeto y
  cálculo de SHA-256 que cualquier FASTA suministrado en REQ-REF-12 a
  REQ-REF-18. La selección solo puede leer esa copia validada.
- **REQ-REF-26.** La selección debe ser aleatoria y reproducible, sin reemplazo
  y sin solapamiento entre intervalos de origen. No debe duplicar regiones,
  invertirlas, cambiar su orientación ni crear una correspondencia que no
  exista en el FASTA de origen.
- **REQ-REF-27.** La referencia reducida debe contener exactamente el número de
  bases objetivo. Para `target_bases`, ese número es el entero declarado. Para
  `reduction_percent=p`, `p` expresa el porcentaje eliminado y el tamaño
  retenido debe ser `floor(S × (100 − p) / 100)`, donde `S` es el tamaño total
  elegible. El cálculo debe usar el valor decimal declarado de forma exacta,
  redondear una sola vez hacia abajo y registrarse antes de seleccionar
  regiones. Un resultado menor que una base debe rechazarse.
- **REQ-REF-28.** La selección debe usar intervalos de longitud
  `region_size_bases`. Si el objetivo no es múltiplo de esa longitud, debe usar
  exactamente un intervalo residual más corto para alcanzar el tamaño exacto;
  no debe redondear el objetivo, completar con `N`, repetir bases ni producir
  más de un residual.
- **REQ-REF-29.** Antes de materializar, los intervalos elegidos deben ordenarse
  por el orden de cromosomas o *scaffolds* del FASTA de origen y por coordenada
  creciente dentro de cada secuencia. La secuencia derivada correspondiente debe
  concatenar sus intervalos en ese orden y conservar siempre orientación
  directa.
- **REQ-REF-30.** Un cromosoma o *scaffold* de origen sin intervalos elegidos debe omitirse de
  la referencia reducida. El sistema no debe crear secuencias FASTA vacías y la
  referencia reducida debe contener al menos una secuencia y una base.
- **REQ-REF-31.** Cada secuencia de la referencia reducida debe conservar de
  forma inequívoca la identidad y clase del cromosoma o *scaffold* fuente. La
  secuencia derivada debe reutilizar exactamente su `sequence_id` y su clase;
  el ID de referencia derivada, distinto del ID de origen, separa ambos espacios
  de coordenadas. No se mezclan regiones de secuencias fuente diferentes.
- **REQ-REF-32.** Toda `N` incluida en un intervalo seleccionado debe copiarse
  literalmente, conservar su posición relativa dentro del intervalo y contar
  como una base para el tamaño objetivo. La reducción nunca debe resolver,
  excluir o reemplazar `N` por su contenido.
- **REQ-REF-33.** Un objetivo igual o mayor que el total elegible, un objetivo calculado
  menor que una base, la falta de espacio para completar intervalos no
  solapados o cualquier combinación incompatible debe rechazarse antes de
  materializar la referencia derivada. El rechazo no puede reducir el objetivo
  ni aceptar una referencia parcial.
- **REQ-REF-34.** El resultado válido debe ser una nueva referencia con ID
  propio, un único FASTA canónico, tamaño exacto y SHA-256 sobre sus bytes. El
  FASTA de origen, su copia autoritativa y la referencia reducida deben
  conservar identidades propias y registrar por separado tamaño y suma. La
  igualdad de una suma solo es válida cuando los bytes comparados son realmente
  idénticos y nunca fusiona las identidades de origen y derivada.
- **REQ-REF-35.** La reducción debe producir un mapa estructurado completo con,
  al menos, referencia y cromosoma de origen, intervalo de origen, referencia y
  cromosoma derivados, intervalo derivado, orientación directa y orden de cada
  fragmento. Los intervalos usan coordenadas basadas en 1 y cerradas en el
  contrato de configuración y salida.
- **REQ-REF-36.** El FASTA reducido debe poder reconstruirse exactamente desde
  la copia autoritativa del FASTA de origen, el mapa, los parámetros efectivos,
  la semilla y la versión del algoritmo de selección. El mapa y el manifiesto
  no pueden depender de recordar el orden en que el generador sorteó candidatos.
- **REQ-REF-37.** Una referencia **real suministrada** debe poder recibir la
  inserción de tractos de repetición en las posiciones declaradas, y el
  resultado debe publicarse como **referencia derivada con identidad propia**,
  nunca atribuido al fichero suministrado. Las posiciones que el usuario declara
  se refieren al **genoma de partida**, y el sistema debe publicar la tabla de
  correspondencia entre las coordenadas del genoma de partida y las del final.
  Sin esa regla, declarar dos inserciones seguidas sería ambiguo (decisión
  S-03).
  **Forma y alcance, decididos por el responsable el 01/10/2026.** La inserción
  se declara en el propio locus con `insert_after = P`: el tracto entra justo
  después de la base `P` del genoma de partida, en base uno, como cualquier
  inserción configurada (REQ-IND-40); por eso `P` va de 1 a la longitud de la
  secuencia menos uno, y una inserción antes de la primera base o después de
  la última se rechaza. Un locus que inserta no declara `start` ni `end`, y
  declara obligatoriamente `reference_units`, también con un solo motivo: las
  copias enteras de cada bloque que se insertan. La referencia final la nombra
  el usuario con `inserted_reference_id`, distinto del de la suministrada. Dos
  inserciones en el mismo punto, una inserción dentro del tracto de otro locus
  y `insert_after` con referencia simulada se rechazan antes de simular. **La
  referencia final es la de toda la simulación**, en la misma ejecución: los
  demás loci, declarados en coordenadas de partida, y las regiones del
  generador de la matriz de SNV se traducen al genoma final, y la verdad, el
  VCF, la matriz, las lecturas y los intervalos publicados de los loci hablan
  en sus coordenadas. En esta primera versión se rechazan junto a una
  inserción los cambios directos, la matriz de SNV suministrada o reutilizada
  y la reducción de referencia; la matriz generada se admite.
  **Alcance con detección (decisión del responsable, 28/10/2026; REQ-REF-38 a
  REQ-REF-40).** La inserción solo existe junto a la detección de
  microsatélites, y el tracto insertado debe coincidir con uno detectado en la
  referencia final. Se admite con un genoma suministrado **sin matriz** o con
  matriz **generada**; no con matriz suministrada o reutilizada, ni con
  cambios escritos a mano, ni con reducción en la misma ejecución. El
  diagnóstico del rechazo por reducción debe **indicar el camino en dos
  ejecuciones**: reducir en una, publicar el FASTA reducido y suministrarlo
  como `fasta` de la otra, donde ya puede recibir la inserción. «Sin matriz»
  significa que la ejecución no tiene individuos: una población exige matriz.

- **REQ-REF-38.** La detección de microsatélites **se activa por la presencia de
  la sección de microsatélites** de REQ-CONF-142; sin ella **no hay
  microsatélites** en la simulación. Con ella, el sistema localiza los
  microsatélites de **la referencia final de la simulación** —el FASTA
  suministrado, con tractos insertados si los hay, o la secuencia simulada con
  los tractos plantados—, de 1 a 6 pb de motivo. Una simulación se construye en
  **tres etapas, siempre en este orden**: (1) construir la referencia
  (suministrada, reducida de antemano si se pidió, o al azar; a las dos se les
  pueden plantar o insertar tractos); (2) detectar los microsatélites sobre
  esa referencia final; (3) variar —SNV, *indels* y alelos de microsatélites se
  definen sobre esa referencia—. **No puede existir un microsatélite variable
  que no esté en la secuencia de referencia que usa la simulación.** La
  detección no alcanza a la población fundadora de F5, que no tiene
  microsatélites (REQ-EVO-74). Los microsatélites al azar de un genoma
  simulado **se plantan en la etapa 1**, como tractos de la referencia
  (REQ-CONF-144), y la detección los encuentra como a cualquier otro.
  *Nota del 06/11/2026 (microsatélites al azar, DP-SSRA-01): hasta esta fecha
  la última frase decía «Generar loci de repetición al azar en un genoma
  simulado queda para F6.4.6 y no se ve afectado», que daba por compatibles con
  las tres etapas los loci nuevos por individuo del texto viejo de F6.4.6; no
  lo son (contradicción C-1 del plan), y esa idea pasa a DTF-076.*
- **REQ-REF-39.** Un tramo de la referencia final cuenta como microsatélite
  detectado si tiene un motivo de 1 a 6 pb y alcanza un **número mínimo de
  copias que depende de la longitud del motivo**, configurable, con
  `[8, 6, 6, 6, 5, 4]` por omisión (motivos de 1 a 6 pb), y una **pureza**
  suficiente, juzgada con la puntuación del propio detector y con la medida de
  pureza que el simulador ya aplica a todo tracto. El sistema debe **contar**
  cuántos tramos descarta y por qué, por longitud de motivo y por criterio.
  Decidido en la pausa de la entrega 1 del plan de detección (29/10/2026),
  con las cifras medidas sobre el tomate reducido, y completado el 30/10/2026:
  - las copias que cuentan son las **copias completas** de la descomposición
    con la que el simulador anota el alelo, y la pureza y la tirada mínimas son
    las generales de `[reference.repeat_admission]` (0,8 y 3 por omisión), sin
    una segunda perilla;
  - el motivo es la lectura del tramo **en la fase de su inicio**, y las
    **fronteras** son las del detector, sin recortar (el tramo no empieza
    dentro de una tira previa de su misma base);
  - entre **tramos solapados** se recorre por una prioridad fija —mayor
    puntuación del detector, luego más bases, luego periodo menor, luego el de
    la izquierda— y de cada aspirante: si pisa a uno ya aceptado **una copia
    de su propio motivo o menos por cada lado** (solape ≤ periodo), **se
    recorta** a la parte que no solapa y ese tramo recortado **vuelve a pasar
    por todos los criterios**, entrando solo si los supera (decidido el
    01/11/2026: `(CA)×10 A×12` da los dos loci); si pisa más de una copia por
    algún lado, o un aceptado queda dentro de él o lo cubre entero, se
    descarta entero. Lo descartado se cuenta, y un recortado que cae también
    se cuenta como descartado por solape. Dos tramos que solo se tocan no se
    solapan;
  - la detección produce **solo loci de un motivo**: un compuesto se declara
    a mano (REQ-REF-40);
  - un tramo de más de un **tope de unidades** común, 200 por omisión y
    declarable en la sección, es un satélite y se descarta;
  - una **`N` suelta dentro de un tracto** cuenta como discrepancia de pureza,
    no lo corta; el tramo necesita **una base A, C, G o T a cada lado**, de
    modo que uno pegado al borde de la secuencia o a una `N` se descarta;
  - con la lista opcional de **regiones** (REQ-CONF-142), un tramo se detecta
    solo si cabe **entero** en una de ellas;
  - el identificador de un locus detectado es
    `SSR-<índice de la secuencia en base uno>-<inicio>-<fin>-<motivo>`, en base
    uno y en coordenadas de la referencia final (DTC-096).
  El algoritmo de detección es el del proyecto `pop_var_caller`, copiado con su
  atribución y sin depender de él (DTC-103). Sus pérdidas conocidas por el buscador
  (no por la regla de solapes, que desde el 01/11/2026 recorta) están en DT-061,
  parte (b).
- **REQ-REF-40.** Con la sección de microsatélites, **todo locus declarado a mano,
  todo tracto insertado y todo tracto plantado por un locus declarado debe
  coincidir con uno detectado**, o la configuración se rechaza antes de
  simular, nombrando el locus y el criterio que no alcanza. **Un tracto
  plantado al azar (REQ-CONF-144) no tiene que coincidir**: es secuencia de la
  referencia y no un locus declarado; manda la detección, como para los
  microsatélites que el relleno produce por casualidad, y uno que no se detecta
  se publica sin locus (REQ-MAN-99) y la ejecución sigue. *Nota del 06/11/2026
  (microsatélites al azar, decisión del responsable sobre DP-SSRA-09 y la
  contradicción C-2 del plan): hasta esta fecha decía «todo tracto plantado
  debe coincidir con uno detectado», escrito para los tractos que planta un
  locus declarado; leído sobre los plantados al azar obligaría a rechazar según
  la semilla.* Declarar un locus sirve **solo para
  ajustar parámetros** de uno concreto —su deslizamiento, su tope de unidades y
  sus mínimos, y, en el evento técnico, su tasa de tartamudeo—; un locus
  declarado **conserva los alelos que el usuario escribió a mano**. Un locus
  declarado con motivo de **siete o más pares de base** es una **excepción**
  (REQ-CONF-60): la detección solo ve de 1 a 6 y no podría coincidir nunca.
  La regla de coincidencia, decidida en la pausa de la entrega 1 del plan de
  detección (29/10/2026): el intervalo declarado, en coordenadas de la
  referencia final, **se solapa** con un tramo detectado de su secuencia
  —después de los criterios, las regiones y los solapes— cuyo motivo es **una
  rotación** de uno de los declarados. Mandan las **fronteras del declarado**,
  que **sustituye** a todos los detectados que solapa y conserva su
  identificador; un compuesto coincide así con los tramos de sus motivos
  aunque alguno no se detecte, y uno de siete o más pares de base sustituye
  también a lo que solapa. Sin coincidencia, el rechazo nombra el locus, el
  detectado más cercano de su secuencia y la etapa en la que cayó el tramo de
  su motivo que lo solapaba. Un declarado con el identificador de un detectado
  que queda en el catálogo se rechaza como identificador repetido.

**Decisión funcional cerrada el 14 de agosto de 2026.** `reduction_percent`
expresa el porcentaje eliminado, usa el cálculo decimal exacto y el redondeo de
REQ-REF-27 y no admite cero. Cromosomas y *scaffolds* forman el espacio elegible
y cada secuencia derivada conserva su ID y clase sin mezclarse con otra.

La copia permite reunir en el directorio de resultados todos los archivos
necesarios para utilizar la simulación. Así se podrán exportar juntos a otros
programas sin depender de la ubicación original del FASTA.

Estos requisitos no seleccionan las herramientas ni los tipos concretos de
índice. La necesidad de cada tipo dependerá de las operaciones y los formatos
que se utilicen durante la implementación.

### 4.3. Individuos, muestras y grupos

En este documento, una muestra es el grupo de datos generado para un individuo
simulado. La ploidía de un cromosoma o *scaffold* es el número de copias de esa
secuencia representadas en un individuo.

#### 4.3.1. Requisitos comunes

Una variante estructural es un cambio que afecta a la estructura de una región
del genoma. Un par de bases (pb) es una unidad de longitud de DNA. Para
inserciones y deleciones, una longitud menor de 50 pb se clasifica de forma
predeterminada como *indel* y una longitud igual o mayor que 50 pb como variante
estructural. Otros tipos estructurales, como las inversiones o duplicaciones,
conservan su clasificación y no dependen únicamente de este umbral.

Una duplicación segmentaria copia una secuencia y la inserta dentro de una
secuencia ya existente. En la primera versión, la fuente puede ser un intervalo
parcial o la secuencia completa de un cromosoma o *scaffold*. Incluso cuando la
fuente es completa, la copia no crea otro cromosoma o *scaffold* independiente
ni aumenta la ploidía.

Las coordenadas escritas directamente en la configuración empiezan en 1 y
describen intervalos con ambos extremos incluidos. Los formatos externos
conservan su convenio oficial; el sistema debe identificarlo y convertirlo de
forma explícita. Una inserción se ancla en la base de referencia inmediatamente
anterior al punto donde se incorpora la secuencia nueva, de forma coherente con
VCF. La secuencia insertada no forma parte del intervalo original de referencia.

Una repetición en tándem es una región en la que un motivo de DNA se repite
consecutivamente. Los motivos de 1–6 pb pueden describirse como microsatélites o
repeticiones cortas en tándem; los motivos mayores permiten representar otros
tipos de repetición en tándem. La unidad repetida es una copia del motivo y el
número de copias determina la longitud principal de la repetición.
La pureza es la proporción del tracto repetido que sigue exactamente el motivo;
la parte restante corresponde a interrupciones. La variabilidad describe las
diferencias entre haplotipos, individuos o poblaciones en el número de copias y
en el patrón de interrupciones.

El modelo escalonado simple de mutación cambia una repetición en tándem mediante
la ganancia o pérdida de exactamente una unidad completa del motivo por evento.
Es el único modelo de v1. Puede configurarse la probabilidad relativa de
expansión frente a contracción, pero no el tamaño del salto.

- **REQ-IND-01.** El sistema debe crear individuos que contengan SNP, *indels*,
  variantes estructurales y repeticiones en tándem respecto a una referencia.
- **REQ-IND-02.** La estructura de cada individuo debe poder corresponder a
  cualquiera de las referencias disponibles.
- **REQ-IND-03.** El sistema debe conservar qué referencia disponible describe
  la estructura de cada muestra.
- **REQ-IND-04.** Los cambios deben poder crearse al azar. Los SNV y los
  *indels* pequeños heredables de la población inicial **compartidos por la
  población** usan la matriz de variantes pequeñas de REQ-IND-60 a REQ-IND-65 y
  REQ-IND-69 a REQ-IND-71. Las demás clases —incluidos los *indels* **privados
  de un individuo**— y las mutaciones *de novo* posteriores pueden configurar,
  por clase, una cantidad media esperada de eventos o una densidad por base,
  kilobase o megabase. *Nota del 03/11/2026 (indels poblacionales): hasta esta fecha decía «Los SNV heredables de la población inicial
  usan la matriz de frecuencias de REQ-IND-60 a REQ-IND-65. Las demás clases y
  las mutaciones de novo posteriores pueden configurar…».*
- **REQ-IND-05.** Los cambios también deben poder definirse de forma concreta en
  el fichero general de configuración.
- **REQ-IND-06.** El sistema debe poder simular ploidías enteras de 1 a 10
  copias cromosómicas, inclusive.
- **REQ-IND-07.** En una misma ejecución, todos los individuos deben tener la
  misma ploidía efectiva para un cromosoma o *scaffold* dado.
- **REQ-IND-08.** En esta primera aproximación, no se deben permitir cambios de
  ploidía entre individuos de una misma ejecución.
- **REQ-IND-09.** La cantidad media esperada o densidad de *indels* privados de
  un individuo, variantes estructurales y mutaciones *de novo* debe poder tener
  un valor global y valores específicos para los individuos que se indiquen. Los
  SNV y los *indels* pequeños poblacionales iniciales usan una frecuencia por
  población y solo admiten restricciones genotípicas por individuo. *Nota del 03/11/2026 (indels poblacionales): decía «de indels, variantes estructurales y mutaciones de novo» y
  «Los SNV iniciales usan una frecuencia por población».*
- **REQ-IND-10.** Un valor específico de cantidad media esperada o densidad debe
  sustituir al valor global únicamente para el individuo correspondiente.
- **REQ-IND-11.** La frecuencia alélica debe representar la proporción de copias
  de un alelo en una población y no debe atribuirse literalmente a un solo
  individuo.
- **REQ-IND-12.** Para un individuo concreto, el sistema debe expresar el estado
  de un alelo mediante su presencia o ausencia, su genotipo o su dosis alélica,
  según la ploidía del individuo.
- **REQ-IND-13.** Para cada clase generada por cantidad o densidad, el sistema debe poder
  distribuir espacialmente los eventos de manera uniforme o aplicar regiones
  configuradas con una cantidad media esperada o densidad mayor o menor que el
  valor general.
- **REQ-IND-14.** El sistema debe admitir regiones configuradas con densidad
  cero, en las que no se generen al azar eventos de la clase de variante
  correspondiente.
- **REQ-IND-15.** Una distribución o región específica de un individuo debe
  sustituir a la configuración global correspondiente solo para ese individuo.
  Los demás individuos deben conservar la configuración global.
- **REQ-IND-16.** Para cada clase generada por cantidad o densidad, ámbito general o región e
  individuo al que se aplique la generación aleatoria, el sistema debe conservar
  la cantidad media esperada, el número realizado o sorteado, el número aceptado
  antes de un posible fallo y el número finalmente activo.
- **REQ-IND-17.** El número realizado debe ser entero y puede diferir de la
  cantidad media esperada y entre ejecuciones que no estén obligadas a repetir
  las mismas decisiones aleatorias.
- **REQ-IND-18.** El número realizado de variantes aleatorias generadas desde una
  cantidad media debe obtenerse exclusivamente con la distribución de Poisson.
  Esta regla no se aplica al muestreo de alelos desde una matriz de frecuencias.
  La misma semilla, configuración, entradas y versión deben reproducir el mismo
  recuento.
- **REQ-IND-19.** Las coordenadas de una región de generación deben interpretarse
  sobre la referencia estructural que corresponde al individuo o a la población
  a los que se aplica.
- **REQ-IND-20.** Si los datos de una muestra se mapean contra una referencia
  distinta de su referencia estructural, la región de generación no debe
  reinterpretarse en las coordenadas de la referencia de mapeo.
- **REQ-IND-21.** Al generar eventos, el sistema debe aplicar el valor espacial
  aplicable conforme a la jerarquía interna espacial de REQ-CONF-117 y resolver
  su coincidencia con una sustitución individual mediante REQ-CONF-118.
- **REQ-IND-22.** Cada locus con frecuencias objetivo debe usar exactamente un
  modo. El modo probabilístico, predeterminado, interpreta las frecuencias como
  probabilidades y muestrea la realización de forma estocástica después de
  respetar las restricciones individuales. El modo controlado solo debe
  aplicarse por solicitud explícita y elige recuentos enteros. Los dos modos son
  mutuamente excluyentes.
- **REQ-IND-23.** En el modo controlado y después de respetar las restricciones
  fijas, para un locus bialélico debe elegirse el recuento entero alcanzable más
  próximo al objetivo por C, donde C es el total de copias cromosómicas del
  ámbito. En un locus multialélico, los recuentos de todos los alelos deben
  optimizarse conjuntamente, sumar C y minimizar la desviación global respecto a
  sus objetivos. La tolerancia predeterminada, aplicable solo a este modo, debe
  ser 0,5/C y puede configurarse una más estricta para cada unidad efectiva
  locus o bloque×subpoblación. La configuración efectiva y el manifiesto deben
  conservar su valor declarado, efectivo y procedencia. No alcanzar la tolerancia debe
  ser un error. Todo empate entre soluciones óptimas debe resolverse al azar con
  la semilla, de forma reproducible, para evitar un sesgo sistemático. Una vez
  fijados los recuentos, las copias alélicas deben distribuirse aleatoriamente
  entre individuos, condicionadas al modelo elegido: Hardy-Weinberg binomial o
  multinomial para ploidías 1–10, F automático solo en diploides o una
  distribución explícita. Las restricciones incompatibles deben producir un
  error.
- **REQ-IND-24.** Para cada objetivo poblacional, el sistema debe registrar el
  modo efectivo. En el probabilístico debe conservar frecuencias esperadas y
  realizadas. En el controlado debe conservar C, objetivos, vector de recuentos,
  frecuencias realizadas, desviación global, tolerancia efectiva y restricciones.
  Si hubo empate, debe registrar las soluciones candidatas y la elección aleatoria.
- **REQ-IND-25.** Todo individuo debe tener un identificador único y estable
  dentro de la ejecución. El sistema debe asignarlo cuando el individuo no haya
  sido definido con uno y no debe reutilizarlo aunque el individuo deje de
  formar parte de la población. En la creación directa de F2, la omisión de
  `individual_id` exige un `founder_key` aportado, único y estable dentro de su
  población de origen; el sistema deriva el identificador desde esa clave y las
  causas DTC-039. Dos individuos sin ID ni claves fundadoras distintas se
  rechazan: el orden físico del documento nunca crea una identidad.
- **REQ-IND-26.** El mismo identificador de individuo debe usarse de forma
  coherente en su estado genotípico, sus observaciones, sus relaciones parentales
  o de linaje y todos los archivos y metadatos que le correspondan.
- **REQ-IND-27.** Para cada evento de recombinación, el sistema debe determinar
  el perfil efectivo del individuo: el perfil específico de su grupo cuando sea
  aplicable o, en caso contrario, el perfil general.
- **REQ-IND-28.** El estado genotípico interno de cada individuo debe representar
  por separado cada copia cromosómica o haplotipo según su ploidía y conservar la
  fase hasta el final de la simulación. Toda `N` heredada o incorporada mediante
  una secuencia explícita o copiada debe conservarse sin interpretarse como un
  alelo concreto.
- **REQ-IND-29.** Cada SNP, *indel* y variante estructural debe asignarse a uno o
  varios haplotipos concretos del individuo, según su genotipo.
- **REQ-IND-30.** Los haplotipos de un descendiente deben reconstruirse a partir
  de los haplotipos parentales y los eventos de recombinación, conservando el
  origen parental de sus segmentos. La recombinación debe transportar sin
  cambios las `N` incluidas en un segmento estructuralmente válido.
- **REQ-IND-31.** El sistema debe aplicar el umbral efectivo de longitud de forma
  coherente al generar y clasificar inserciones y deleciones y al calcular sus
  cantidades y estadísticas por clase. La coherencia que este requisito exige se
  conserva con la exención de REQ-CONF-55: el umbral se aplica igual en los tres
  momentos, y a los alelos de repetición en tándem declarados **no se aplica en
  ninguno**. Aplicarlo en unos sí y en otros no sería justo lo que este
  requisito prohíbe.
- **REQ-IND-32.** Los individuos deben poder diferir de su referencia y entre sí
  en el número de copias, la longitud total, la pureza y las interrupciones de
  las repeticiones en tándem configuradas.
- **REQ-IND-33.** El estado genotípico debe asignar cada alelo de repetición en tándem a
  un haplotipo concreto y conservar su fase, su secuencia realizada y el número
  de copias o longitud total.
- **REQ-IND-34.** La generación aleatoria o regional de repeticiones en tándem debe usar
  la semilla de la ejecución y conservar los parámetros y resultados realizados
  con el mismo nivel de trazabilidad que las demás clases de variación. Un motivo
  que contenga `N` o un locus cuyo motivo no pueda determinarse sin `N` debe
  excluirse de los candidatos aleatorios.
  *Nota del 06/11/2026 (microsatélites al azar, DP-SSRA-01):* esa generación
  es el **plantado en la referencia simulada** de REQ-CONF-144, no una clase de
  eventos sobre los individuos. Usa la semilla de la ejecución, con un ámbito
  de azar propio (DTC-108); su trazabilidad es la tabla de plantados y el
  bloque de la configuración efectiva (REQ-MAN-99); y sus motivos se declaran
  con A, C, G y T, de modo que ninguno contiene `N`.
- **REQ-IND-35.** Cada evento de mutación de una repetición en tándem debe usar la
  semilla de la ejecución, asignarse a un haplotipo concreto y actualizar su
  estado genotípico añadiendo exactamente una unidad completa del motivo o
  eliminando exactamente una, según el sesgo efectivo entre expansión y
  contracción.
- **REQ-IND-36.** Cuando estén activadas, las mutaciones internas de una
  repetición en tándem deben afectar a un haplotipo concreto y actualizar de
  forma trazable el patrón de interrupciones, la pureza o el motivo realizado.
- **REQ-IND-37.** Para cada cromosoma de un individuo, el estado interno debe
  representar y fasear exactamente el número de haplotipos que indique su
  ploidía efectiva, y conservar la dosis de cada alelo.
- **REQ-IND-38.** Las coordenadas introducidas directamente en la configuración
  deben ser de base 1 y usar intervalos cerrados, con ambos extremos incluidos.
  Esta regla debe aplicarse a regiones, variantes y mapas de recombinación.
- **REQ-IND-39.** Todo formato externo debe mantener su convenio oficial de
  coordenadas. La entrada, la configuración efectiva, la verdad y el manifiesto
  deben identificar el convenio y registrar toda conversión realizada.
- **REQ-IND-40.** Una inserción configurada debe anclarse en la base de
  referencia inmediatamente anterior al punto de inserción. Debe tener una base
  anterior válida y un punto interno; la primera versión debe rechazar
  inserciones antes de la primera base o después de la última.
- **REQ-IND-41.** Toda deleción de la primera versión debe ser interna y dejar al
  menos una base a cada lado. Deben rechazarse las deleciones que toquen el
  inicio o final de un cromosoma o *scaffold* y las que eliminen la secuencia
  completa, tanto si son explícitas como aleatorias.
- **REQ-IND-42.** Toda inversión de la primera versión debe ser interna y dejar
  al menos una base a cada lado. Deben rechazarse las inversiones terminales y
  las que abarquen la secuencia completa, tanto explícitas como aleatorias.
- **REQ-IND-43.** El intervalo fuente de una duplicación puede tocar uno de los
  extremos de la secuencia porque el original no se elimina. También puede
  abarcar la secuencia completa de un cromosoma o *scaffold*. El destino de la
  copia debe ser un punto interno válido de la secuencia receptora.
- **REQ-IND-44.** Una duplicación puede insertar la copia en el mismo cromosoma
  o *scaffold* o en otro del mismo haplotipo o genoma. Debe registrar origen,
  destino, orientación, identificador estable de copia y si es intra- o
  intersecuencia. Aunque la fuente abarque una secuencia completa, el evento
  debe seguir siendo una duplicación segmentaria insertada: no debe crear una
  secuencia independiente ni cambiar la ploidía.
- **REQ-IND-45.** Cuando una duplicación parcial tenga origen y destino en la
  misma secuencia, el destino no debe quedar dentro del intervalo fuente. Puede
  ser adyacente al intervalo, antes o después, o quedar en cualquier otra
  posición externa al intervalo, siempre que sea un punto de inserción interno
  válido. Como única excepción, si la fuente abarca la secuencia completa, la
  copia puede insertarse en un punto interno de esa misma secuencia y, por
  tanto, dentro del intervalo fuente.
- **REQ-IND-46.** La primera versión debe admitir translocaciones entre
  secuencias, tanto recíprocas, que intercambian segmentos, como no recíprocas,
  que trasladan un segmento. Cada translocación debe ser un evento estructural
  compuesto con identificador único y subeventos o puntos de ruptura relacionados.
- **REQ-IND-47.** Todos los puntos de ruptura de una translocación deben ser
  internos y ninguna secuencia puede quedar vacía. La orientación directa o
  invertida debe ser configurable por segmento y conservarse en la verdad, las
  coordenadas y la representación del evento.
- **REQ-IND-48.** Las translocaciones deben poder usarse al construir referencias
  o individuos y deben reflejarse en las lecturas generadas desde ellos. La
  verdad debe conservar sin pérdida el evento compuesto, sus segmentos,
  orientaciones, puntos de ruptura y relaciones.
- **REQ-IND-49.** Las duplicaciones locales deben aplicar un máximo total de
  copias distinto de la ploidía cromosómica y del número de unidades de una
  repetición en tándem. Si no se configura otro valor, el máximo provisional
  debe ser 10: una copia original y hasta nueve derivadas. Este valor debe poder
  aumentarse y revisarse mediante pruebas de rendimiento, porque todavía no se
  ha validado como límite práctico. No debe existir otro máximo absoluto fijo.
- **REQ-IND-50.** El máximo local debe aplicarse de forma acumulativa por
  intervalo fundador o familia de copias y por haplotipo, contando todos los
  eventos que compartan el mismo origen. Los identificadores de origen deben
  impedir que varios eventos eludan el límite. En un poliploide, cada copia
  haplotípica aplica su propio límite.
- **REQ-IND-51.** Antes de ejecutar, el sistema debe estimar el aumento de tamaño
  y recursos causado por las duplicaciones, incluidos memoria, almacenamiento y
  volumen de datos. Configurar un máximo local mayor que 10 debe generar una
  advertencia. Si la estimación supera el presupuesto de recursos configurado,
  el sistema debe rechazar la ejecución; en caso contrario, debe continuar.
  Superar el valor predeterminado no debe confundirse con superar la ploidía
  máxima de 10.
- **REQ-IND-52.** Cada evento de duplicación debe interpretar sus coordenadas de
  origen y destino en el estado de las secuencias inmediatamente anterior a su
  aplicación. Debe conservar la correspondencia entre ese estado, el intervalo
  fuente original, la copia insertada y las coordenadas posteriores cuando
  exista tal correspondencia. Esta regla no elimina las demás restricciones de
  composición y solapamiento de variantes estructurales.
- **REQ-IND-53.** En la primera versión, todos los individuos de una misma
  unidad reproductiva deben tener la misma referencia estructural. Una unidad
  reproductiva es el conjunto de individuos que pueden elegirse como parentales
  para producir una misma descendencia: el conjunto reproductor de una
  subpoblación en una generación o los parentales de un evento de cruce. Las
  subpoblaciones o ramas que no intercambien individuos ni se reproduzcan entre
  sí pueden usar referencias estructurales distintas. Antes de iniciar la
  simulación o ejecutar un evento demográfico que forme una unidad
  reproductiva, el sistema debe rechazar cualquier mezcla e identificar los
  individuos, las referencias y el evento afectados. Esta regla no limita las
  referencias de mapeo que puedan seleccionarse para observar esos individuos.
- **REQ-IND-54.** Al combinar cambios explícitos y aleatorios, el sistema debe
  aplicar primero todos los eventos explícitos en el orden en que se declararon.
  Cada evento explícito debe recibir el estado producido por el anterior.
- **REQ-IND-55.** Después de los eventos explícitos, el sistema debe sortear por
  separado el número realizado de eventos aleatorios de cada clase y procesar
  las clases en este orden fijo: duplicaciones, deleciones, inversiones,
  translocaciones, repeticiones en tándem, *indels* y SNP. Los elementos
  transponibles no forman una clase de v1.
  *Nota del 06/11/2026 (microsatélites al azar, decisión del responsable sobre
  DP-SSRA-01 y la contradicción C-1 del plan):* la clase «repeticiones en
  tándem» son eventos de **mutación de loci que ya están en el catálogo**
  (REQ-IND-35), nunca la **creación** de un locus nuevo en un individuo: un
  locus que no está en la referencia contradice las tres etapas de REQ-REF-38.
  Los microsatélites al azar se plantan en la referencia simulada
  (REQ-CONF-144); los loci nuevos por individuo quedan en DTF-076.
- **REQ-IND-56.** Cada evento aleatorio debe elegir su ubicación y, cuando
  proceda, su origen exclusivamente entre los candidatos válidos en el estado
  inmediatamente anterior. Tras aceptar un evento, el sistema debe actualizar
  el espacio válido antes de elegir el siguiente. No debe sortear candidatos
  inválidos para reintentarlos ni imponer un límite arbitrario de intentos.
- **REQ-IND-57.** Si el espacio válido actualizado no permite completar el
  número sorteado de una clase, la generación debe fallar sin reducir
  silenciosamente el resultado ni convertir la insuficiencia en advertencia. El
  diagnóstico y el manifiesto deben conservar por clase el número sorteado, el
  aceptado antes del fallo y el finalmente activo, sin publicar la generación
  fallida como verdad completa.
- **REQ-IND-58.** `N` no debe ser origen ni destino de un SNP. Un SNP explícito
  sobre `N` debe rechazarse y la generación aleatoria debe excluir esa posición;
  el modelo SNP solo puede producir A, C, G o T. Una deleción, duplicación,
  inversión, translocación, desplazamiento u otra operación puramente
  estructural puede contener `N` en el interior de su intervalo y debe
  conservarla al copiar o mover el segmento. Una `N` solo invalida un ancla,
  extremo o candidato cuando la operación necesita conocer allí una base
  concreta.
- **REQ-IND-59.** Una inserción aleatoria nueva debe contener solo A, C, G y T.
  Una inserción configurada explícitamente o copiada desde una secuencia
  existente puede contener `N` y debe conservarla exactamente.
- **REQ-IND-60.** Cada fila de la matriz de variantes pequeñas debe identificar
  un alelo `ALT` de un **SNV** o de un ***indel* pequeño anclado** respecto de la
  referencia exacta, con `contig`, `position`, `ref`, `alt`, `population_id` y
  `alt_af`. Un SNV tiene `REF` y `ALT` de una sola base A, C, G o T, distintas.
  Un *indel* usa la **forma VCF anclada**, en coordenadas de la referencia de la
  matriz: `position` es la base de anclaje; una deleción tiene `REF` = ancla
  seguida de las bases borradas y `ALT` = ancla, y una inserción `REF` = ancla y
  `ALT` = ancla seguida de las bases nuevas. Cualquier otra forma —alelo
  complejo, sustitución de varias bases, ancla a la derecha— se rechaza. `REF` y
  `ALT` solo admiten A, C, G y T, sin `N` ni otra letra, aunque REQ-IND-58
  tolere `N` dentro de una deleción directa: el ancla y la comparación de
  normalización necesitan bases concretas. `REF` debe coincidir literalmente con
  la referencia. Una fila *indel* debe llegar **normalizada** —alineada a la
  izquierda y mínima—: la deleción de las bases `D` tras el ancla `a` lo está
  si `a` es distinta de la última base de `D`, y la inserción de las bases `I`
  tras `a`, si la última base de `I` es distinta de `a`. Una fila sin normalizar
  se rechaza con un diagnóstico que **muestra su forma normalizada**; la matriz
  nunca se normaliza en silencio, porque podría fundir dos filas distintas de la
  entrada en una sola variante. La **secuencia nueva** —las bases borradas o
  insertadas— mide entre 1 y el umbral efectivo de REQ-CONF-55 menos 1 (49 con
  el umbral por omisión). Cada ejecución valida las filas contra su propio
  umbral efectivo y la matriz no guarda umbral: una fila igual o mayor se
  rechaza, no se reclasifica como estructural. La inserción no puede ir tras la
  última base y la deleción deja al menos una base a cada lado (REQ-IND-40/41).
  La única semántica aceptada es la frecuencia ALT; no se aceptan ni convierten
  MAF, DAF, `AC/AN` o valores ausentes. `position` usa base 1 cerrada y el
  nombre de secuencia debe coincidir literalmente con el FASTA. **Las filas
  cuyos intervalos `REF` —contando la base de anclaje— comparten alguna base
  forman, de forma transitiva, un locus compuesto**; dos filas solo adyacentes,
  sin base común, quedan separadas. Un locus de SNV de hoy es un locus compuesto
  de una sola posición. Un locus compuesto no puede repetir un alelo y exige una
  fila por combinación `ALT`×población. Cada `alt_af` debe ser un `f64` finito
  en `[0,1]` y puede usar notación decimal o científica. Para cada población, la
  suma de los ALT del locus compuesto no debe superar 1 fuera de la tolerancia
  general; el resto es la frecuencia de referencia. Un exceso dentro de la
  tolerancia se normaliza y registra; uno mayor se rechaza. *Nota del 03/11/2026 (indels poblacionales): hasta esta fecha cada fila identificaba «un alelo `ALT` A, C, G o T
  distinto del `REF` A, C, G o T de la referencia exacta», y «Un locus
  multialélico suministrado puede ocupar varias filas, pero no puede repetir un
  alelo ni discrepar en `REF`»; la suma se hacía por `(población, contig,
  posición, ref)`.*
- **REQ-IND-61.** Al generar la matriz, el sistema debe seleccionar loci válidos
  sin reemplazo conforme al número de candidatos y a la distribución espacial,
  obtener `REF` de la referencia, elegir un único `ALT` mediante el espectro de
  sustituciones y asignar frecuencias por población mediante el espectro
  alélico efectivo. Genera **SNV bialélicos** y, si se declara la tabla de
  *indels* de REQ-CONF-129, ***indels* pequeños normalizados por construcción**,
  bialélicos cada uno. Los SNV y los *indels* se eligen con selecciones
  independientes: cuando un *indel* y un SNV generados se solapan forman un locus
  compuesto (REQ-IND-60) cuyas frecuencias se reparten **por el resto** —
  recorriendo sus alelos en orden canónico, la frecuencia efectiva de cada uno
  es la sorteada multiplicada por uno menos la suma de las efectivas de los
  anteriores—, de modo que la suma nunca pasa de 1 y nada se reintenta ni falla;
  se publican la frecuencia sorteada y la efectiva. Un locus de SNV solo no se
  toca. **Ninguna fila generada toca un microsatélite del catálogo** con la regla
  de REQ-IND-70. `uniform` es el único perfil
  espacial incorporado; `weighted_regions` usa intervalos base 1 cerrados no
  solapados, pesos finitos no negativos y un `outside_weight` explícito. La
  probabilidad por base es proporcional a su peso, peso cero la excluye y debe
  quedar espacio positivo. En modo `exact`, cada población realiza una
  permutación independiente del conjunto completo de `variant_id` canónicos
  antes de asociar las cuotas del espectro. No debe situar SNV sobre `N` ni
  generar un *indel* cuyo `REF` o cuyo `ALT` contenga `N`. *Nota del 03/11/2026 (indels poblacionales): hasta esta fecha decía «F2 genera solo loci bialélicos» y no
  mencionaba los indels ni los microsatélites.*
- **REQ-IND-62.** Para crear individuos desde una matriz de frecuencias, el
  sistema debe muestrear en cada locus —el locus compuesto de REQ-IND-60— los
  alelos de sus copias conforme a la población de origen y al modelo genotípico
  efectivo. **Cada copia recibe uno solo de los alelos del locus o la
  referencia.** Los *indels* de la matriz se aplican a las copias como eventos
  por copia, **después** de los SNV de la matriz —que conservan su orden de
  hoy— y antes de los eventos directos, en **orden decreciente de posición de
  referencia**, de modo que cada uno encuentra sus coordenadas vigentes iguales
  a las de la referencia. Con Hardy-Weinberg, las
  copias se muestrean de forma independiente; en diploides con `F`, deben usarse
  las fórmulas bialélicas o multialélicas ya fijadas en REQ-EVO-47/48. La
  composición obtenida debe permutarse reproduciblemente entre copias y
  conservar fase aunque la matriz no defina asociación entre loci. Los loci se
  fasean independientemente y esta fase conocida no representa LD. Un genotipo
  explícito incompatible bloquea por defecto; la opción específica
  `--allow-incompatible-genotypes` puede conservarlo como restricción forzada y
  trazada sin modificar la matriz, pero nunca relaja referencia, coordenadas,
  alelos, ploidía, dosis, formato, sumas o publicación segura. *Nota del 03/11/2026 (indels poblacionales): se añadieron el locus compuesto, la regla de un alelo por copia y el
  orden de aplicación de los indels.*
- **REQ-IND-63.** La misma matriz o sus mismos parámetros generadores, la misma
  semilla, los mismos IDs de población e individuo y la misma versión deben
  reproducir matriz, genotipos y fase. Añadir individuos no debe cambiar la
  matriz ni los individuos ya identificados; añadir una población no debe
  cambiar posiciones, alelos ni frecuencias preexistentes y reordenar filas no
  debe cambiar ningún resultado. Deben existir subsemillas separadas para
  selección de loci, `ALT` por variante, frecuencia por población/variante,
  genotipo por población/individuo/variante y fase por individuo/variante, y,
  en el generador de *indels*, para su recuento, la selección de sus anclas, la
  clase y la longitud de cada uno y el contenido de cada inserción. Sus
  nombres, versión y algoritmo consumidor deben registrarse. El sorteo de ALT
  debe identificarse solo mediante datos ya conocidos antes de obtener ALT. El
  modo `exact` debe separar también el
  flujo que asigna filas a variantes del que sortea el valor dentro del
  intervalo por población y variante. No se promete estabilidad de prefijo al
  cambiar el número o la distribución espacial de loci. *Nota del 03/11/2026 (indels poblacionales): se añadieron las subsemillas del generador de indels.*
- **REQ-IND-64.** En una misma población inicial, el modo de matriz de frecuencias
  SNV y la generación inicial de SNP por cantidad o densidad individual son
  mutuamente excluyentes. Los SNV explícitos pueden actuar como restricciones
  individuales, pero una contradicción con la matriz o el modelo genotípico debe
  rechazarse antes de crear individuos. Las mutaciones *de novo* posteriores
  conservan sus propias tasas y no modifican retroactivamente la matriz inicial.
  La relación entre los *indels* de la matriz y los *indels* privados de un
  individuo generados por cantidad o densidad queda para la planificación de
  F6.5.a, donde nacen estos últimos. *Nota del 03/11/2026 (indels poblacionales): se añadió la última frase.*
- **REQ-IND-65.** Para cada población y locus —el locus compuesto de
  REQ-IND-60, con su tramo y sus alelos expresados como cadenas—, el sistema
  debe conservar las
  frecuencias objetivo de la matriz, el modelo Hardy-Weinberg o `F`, el número de
  copias observadas, los recuentos y frecuencias realizados y, cuando proceda,
  los genotipos esperados y realizados. La variación por tamaño finito debe
  informarse y no corregirse modificando genotipos ya sorteados.

  Si una deleción directa elimina el locus en una copia, esa copia debe figurar
  separadamente como ausente por deleción. Los recuentos y frecuencias REF/ALT
  realizadas usan solo las copias que conservan la coordenada; el resumen debe
  declarar tanto el denominador efectivo como el número total de copias.

  Las filas de la matriz que un microsatélite **absorbe** (REQ-IND-70) no
  figuran en estas estadísticas: sus copias se cuentan con las del
  microsatélite. *Nota del 03/11/2026 (indels poblacionales): se añadieron el locus compuesto y la exclusión de las filas absorbidas.*

- **REQ-IND-69.** En una secuencia en la que la matriz activa tenga **alguna
  fila *indel***, absorbida o no por un microsatélite, las **inserciones y
  deleciones escritas a mano** (`[[direct_events]]`) deben rechazarse antes de
  sortear, nombrando el evento y la fila. También debe rechazarse un **SNP
  escrito a mano dentro del intervalo `REF`** de un locus compuesto que contenga
  un *indel*, y un **SNP escrito a mano dentro de un microsatélite que haya
  absorbido un *indel* de la matriz** (REQ-IND-70): esta regla **manda** sobre
  la del alelo de la referencia con el SNP aplicado (decisión del responsable,
  03/11/2026). Los SNP escritos a mano fuera de esos loci se admiten, porque se
  anclan a la referencia. La regla se decide solo con lo que el usuario escribió
  y la matriz, sin semilla, de modo que el significado de un documento no
  depende del sorteo. En las secuencias sin filas *indel* sigue rigiendo
  DTC-080 (un SNV de la matriz borrado por una deleción directa). *Nuevo el
  03/11/2026 (decisión DP-IND-03 del responsable, 28/10/2026).*
- **REQ-IND-70.** Las variantes de la matriz y los **microsatélites del
  catálogo** (REQ-REF-38) se relacionan así:

  - **Qué es tocar un microsatélite.** Con el tracto en las bases `S` a `E`
    (base 1, cerrado) y una fila anclada en la base `p`: un SNV lo toca si
    `S ≤ p ≤ E`; una deleción de `k` bases, que borra de `p+1` a `p+k`, lo toca
    si ese tramo comparte alguna base con `S..E`; una inserción, que va entre
    `p` y `p+1`, lo toca si `S−1 ≤ p ≤ E`, es decir, si inserta dentro del tracto
    o en uno de sus bordes. Un locus compuesto toca un microsatélite si lo toca
    alguna de sus filas. Una variante en la base anterior que no cambia el
    tracto —un SNV en `S−1`— no lo toca. La regla se enuncia una sola vez y la
    usan todos: la absorción, la retirada, el rechazo frente a un declarado con
    alelos escritos y la exclusión del generador. Existe porque, al alinear a la
    izquierda, la deleción o la inserción de una unidad entera queda anclada
    **fuera** del tracto, en la base anterior, y la posición de la fila no la ve.
  - **Absorción.** Un locus compuesto que toca **exactamente un**
    microsatélite y cuyas filas **caben todas** en él —cada SNV cambia una base
    del tracto, cada inserción va dentro o en un borde y cada deleción borra solo
    bases del tracto— deja de ser un locus de la matriz y **pasa a ser parte del
    locus del microsatélite**: cada fila aporta un alelo más, cuya secuencia es
    el tracto de la referencia con la variante aplicada, y cada copia lleva uno
    solo de los alelos del locus —una longitud del abanico o un alelo
    absorbido—. Absorben los **detectados** y los **declarados que generan sus
    alelos por deslizamiento**, propio o heredado de la sección de
    microsatélites. Las frecuencias son las de REQ-IND-66; el sorteo es el del
    microsatélite (DTC-100), con el vector de la población del individuo; las
    filas absorbidas no se sortean además como loci de la matriz.
  - **Lo que no cabe.** Una deleción que borra bases a los dos lados de un
    borde, un locus compuesto con alguna fila que no toca el tracto o un locus
    compuesto que toca dos microsatélites **no se absorben**: los detectados
    tocados se **retiran** del catálogo con la regla y la publicación de
    REQ-CONF-143, y las filas siguen como variantes ordinarias de la matriz. Si
    uno de los tocados es un declarado, el escenario se rechaza como hoy
    (decisión S-32), nombrando el locus y la fila (decidido por el responsable
    el 03/11/2026).
  - **Declarado con alelos escritos a mano.** Una fila que lo toca rechaza el
    escenario como hoy (S-32), nombrando el locus y la fila: absorberla obligaría
    a rebajar frecuencias que el usuario escribió, y la vía para él es escribir la
    variante dentro de un alelo.
  - **SNP escrito a mano dentro de un microsatélite.** Dentro de un detectado o
    de un declarado con deslizamiento, el SNP no retira ni rechaza nada: la
    copia que lo lleva **toma el alelo de la referencia con los SNP escritos a
    mano en esa copia aplicados**. El sorteo de esa copia se hace igual —no mueve
    el azar de nadie más— y su resultado se sustituye; el alelo se publica con un
    origen propio (REQ-MAN-95) y se cuenta. Distorsiona la frecuencia realizada
    en tantas copias como SNP escritos haya, y eso se publica. Dentro de un
    declarado con alelos escritos a mano, el rechazo de hoy (S-32). **Esta regla
    vale solo para un microsatélite que no contenga ningún *indel* de la
    matriz:** dentro de uno que haya absorbido un *indel*, el SNP escrito a mano
    se rechaza, porque manda REQ-IND-69 (decisión del responsable, 03/11/2026).
  - **Lo que no cambia.** Las inserciones y deleciones escritas a mano dentro de
    un microsatélite se siguen rechazando en la cadena de segmentos (S-32), porque
    se declaran en coordenadas vigentes; REQ-IND-69 impide mezclarlas con
    *indels* de la matriz en la misma secuencia.

  La clasificación de las filas frente al catálogo recorre a la vez las dos
  listas ordenadas, en tiempo lineal, nunca cada fila contra cada locus. Como
  ninguna fila generada toca un microsatélite (REQ-IND-61), la absorción y la
  retirada solo las provocan filas suministradas o reutilizadas, y no dependen
  de la semilla. *Nuevo el 03/11/2026 (decisión del responsable del 28/10/2026
  que sustituyó DP-IND-13, tarea DTF-066 y decisiones DP-IND-15, 16, 17, 18 y
  19 del 03/11/2026). Las limitaciones que conlleva se publican con REQ-MAN-98.*
  *Nota del 04/11/2026, decidido por el responsable:* una deleción que borra
  el tracto **entero** no cabe, como estado intermedio (retira el detectado y
  rechaza el declarado, con un mensaje que lo dice), hasta que los registros
  de microsatélite del VCF lleven base de anclaje y se admita el alelo de cero
  repeticiones (entrega 3 bis del plan de *indels*). *Nota del 04/11/2026:*
  los registros ya llevan base de anclaje (REQ-VER-20, nota de esa fecha); el
  alelo de cero repeticiones sigue pendiente, y mientras tanto la deleción
  del tracto entero sigue sin caber. *Nota del 05/11/2026, decidido por el
  responsable:* deja de ser un estado intermedio y pasa a ser la regla: la
  deleción del tracto entero no cabe; el alelo de cero repeticiones queda
  como posible mejora futura (DTF-070). Un SNP escrito a mano
  tiene siempre su propia fila `direct_event`, aunque su secuencia coincida
  con la de otro alelo del locus. Una copia admite como mucho **un** SNP
  escrito a mano por microsatélite (dos o más se rechazan antes de simular),
  y en la verdad su alelo lleva la procedencia `explicit` de ese evento.
- **REQ-IND-71.** Antes de sortear, debe rechazarse un locus compuesto de la
  matriz cuya enumeración de genotipos —`C(n+P−1, P)` con `n` alelos, contando
  la referencia, y ploidía `P`— **supere 10 000**, con un diagnóstico que nombre
  el locus, su número de alelos, la ploidía y la cuenta. Debe rechazarse
  igualmente un locus con **más de 255 alelos alternativos**, porque el índice
  de alelo ocupa un byte (256 valores contando la referencia): sin este segundo
  límite, un haploide, en el que `n` alelos dan solo `n` genotipos, pasaría la
  cota y fallaría después. La cota es una
  **constante del programa**, no un parámetro, y alcanza solo a los loci que
  siguen en la matriz: uno absorbido por un microsatélite no enumera genotipos.
  Razón de la cifra: el mayor caso de hoy, un SNV de cuatro alelos con ploidía
  10, da 286; con 10 000, un diploide admite unos 140 alelos, un tetraploide unos
  20 y una ploidía 10, unos 7. Sin cota, una cadena de filas solapadas podría
  pedir millones de filas en la configuración efectiva. *Nuevo el 03/11/2026
  (decisión DP-IND-12 del responsable).*

El espectro de frecuencias alélicas es una tabla versionada de componentes no
solapados. Cada componente es un valor `fixed` de `[0,1]` o un intervalo
`[min_af,max_af)` con peso y muestreo `linear_uniform` o `log_uniform`; se
permite `max_af=1`, pero ningún intervalo continuo produce 1 y
`log_uniform` exige un mínimo positivo. Los extremos exactos `alt_af=0` y
`alt_af=1` solo proceden de componentes `fixed`. Los pesos son
finitos y no negativos, al menos uno es positivo y se normalizan en orden
canónico. El modo predeterminado `stochastic` sortea el componente de cada
candidato; el modo `exact` reparte candidatos por población mediante mayores
restos y resuelve empates por el orden estable de las filas. A continuación,
cada población permuta de forma reproducible e independiente todos los
`variant_id` canónicos con una subsemilla exclusiva de asignación y aplica las
cuotas siguiendo esa permutación. El orden genómico o canónico de variantes no
puede emplearse para esta asociación porque introduciría correlación espacial.
El valor de un intervalo se sortea después mediante otro flujo identificado por
población y `variant_id`; una fila `fixed` participa en la asignación sin
consumir RNG para el valor y una fila con recuento cero no consume RNG. Las
poblaciones pueden asignar a un mismo locus frecuencias distintas, cero o uno.
El perfil incorporado
`human_1000g_global_sfs_approx_v1` usa pesos 64:12:8 para
`[1/5008,0.005)`, `[0.005,0.05)` y `[0.05,1)`. Los dos primeros intervalos usan
muestreo logarítmico y el tercero, uniforme lineal; DTC-049 normaliza los pesos.
`1/5008` representa una copia entre las 5.008 copias autosómicas de las 2.504
muestras publicadas y solo es el mínimo de esta receta aproximada, no un límite
general. El perfil no incluye una masa fija en cero ni frecuencias positivas
inferiores; un perfil suministrado puede incluirlas conforme al contrato general.

El espectro de sustituciones canónico contiene los 12 cambios dirigidos. El
perfil predeterminado `uniform_snv12_v1` da el mismo peso a los tres `ALT` de
cada `REF`. El ejemplo seleccionable `human_harris2017_snv12_approx_v1` resume
de forma descriptiva Harris y Pritchard (2017): normaliza por separado las filas
AFR/AMR/EUR/EAS/SAS de sus 96 contextos, promedia las cinco con el mismo peso,
agrega a seis clases colapsadas por hebra y reparte cada clase por igual entre
la sustitución canónica y su complemento inverso antes de normalizar los 12
cambios. No se presenta como tasa universal de mutación. Una tabla propia
prevalece. El atajo `ti_tv_ratio=R`, finito y no
negativo, asigna peso `2R` a la transición y peso 1 a cada transversión; excluir
todas las transversiones exige una tabla explícita. La configuración efectiva
siempre conserva los 12 pesos resultantes.

Un `ALT` con `alt_af=0` en todas las poblaciones se elimina de la vista canónica
activa y se registra; en un locus multialélico se conservan los demás `ALT` y el
locus solo desaparece si ninguno queda. Un `ALT` fijado, incluso en todas las
poblaciones, se conserva. Los eliminados siguen contando entre los candidatos
generados y no se reemplazan. Una matriz activa vacía es válida, pero `run` debe
exigir la confirmación reproducible `--allow-empty-snv-matrix`; Marimo ofrece la
misma confirmación explícita.

Una matriz suministrada se prepara sin modificar el original. La entrada mínima
contiene las seis columnas de REQ-IND-60 y puede conservar `source_id`; la orden
auxiliar calcula IDs canónicos, valida contra el FASTA, ordena, filtra y publica
atómicamente `population_snvs.tsv` y `population_snvs.metadata.json`. El TSV
canónico tiene exactamente la cabecera `variant_id`, `contig`, `position`, `ref`,
`alt`, `population_id`, `alt_af`, `source_id`. `variant_id` se deriva de
`contig`, `position`, `ref` y `alt`, por lo que es común a todas las poblaciones;
`source_id` es opcional en la entrada y se publica vacío cuando no existe. Las
filas se ordenan por el orden de secuencias del FASTA, posición ascendente,
`ref`, `alt` y `population_id` léxico; `ref` y `alt` se comparan como cadenas,
byte a byte, de modo que con filas de una base el orden es el de siempre. El JSON declara versión, la identidad
preparada de referencia (`reference_id` y huella canónica de
ID+secuencias+bases) y, por separado, el SHA-256 físico observado del FASTA,
además de coordenadas y poblaciones,
procedencia y el SHA-256 del TSV; por población puede conservar descripción,
tamaño muestral o número de alelos, fuente, filtros y fecha o versión. En una
matriz empírica esos campos se proporcionan o se declaran explícitamente como
`unknown`, nunca se inventan. Configuración y manifiesto conservan a su vez el
SHA-256 del JSON. `run` solo consume este par canónico y vuelve a comprobar el
FASTA. Una orden independiente y la ruta integrada pueden generar el mismo par
con los mismos bytes; este es reutilizable sin volver a sortear la matriz.

Para F2.2.1, `population_snvs.metadata.json` usa la clase
`population_snvs_metadata` y `schema_version = "1"`. Contiene como campos
obligatorios
`coordinate_system = "base1_closed"`, `reference` (`reference_id`,
`canonical_fingerprint`), `reference_fasta` (`sha256`) y `matrix` (`path =
"population_snvs.tsv"`, `sha256`), además de una lista ordenada de
`populations`. Cada población declara `population_id` y puede declarar
`description`, `sample_size`, `allele_count`, `source`, `filters` y
`data_version`; cuando un dato empírico no se conoce se escribe `"unknown"`.
`provenance` declara si el recurso fue `supplied` o `generated`, sin duplicar
las filas TSV. Los campos adicionales se rechazan hasta que una fase posterior
los necesite.

*Nota del 03/11/2026 (indels poblacionales).* Con filas *indel*, el TSV
conserva sus ocho columnas y el JSON sigue declarando `schema_version = "1"`:
por la regla de la etapa alfa (nota del 28/10/2026 de DTC-036), lo que la
entrega 1 del plan de *indels* necesite añadirle se retoca en esa misma versión.
La gramática de una fila *indel* es la de REQ-IND-60; la agrupación en loci
compuestos se deriva de las filas y no se escribe en el TSV.

*Nota del 03/11/2026 (indels poblacionales, entrega 1).* Lo que la entrega 1
retocó en el JSON es la auditoría de normalización (`normalization_audit`), y
lo mismo vale para la copia que publican la configuración efectiva y el
manifiesto: cada grupo es **un locus compuesto en una población**; su
`position` es la primera base del tramo y su `ref`, la referencia del tramo
entero. Un valor cuya fila no empieza en esa base con ese `ref` —un SNV
dentro de una deleción, una inserción en su ancla, la segunda fila de una
cadena— lleva además su propio `position` y su `ref`, los dos juntos; los
demás no los llevan. Los valores de un grupo siguen el orden de suma: posición
de la fila, `ref`, `alt`, `variant_id` y `source_id`. Los loci se forman con
las filas **activas**: una fila nula en todas las poblaciones no une dos
loci; se audita en el primer locus activo con el que se solapa y, si no se
solapa con ninguno, con las nulas que tampoco se solapan con ninguno. Con
solo SNV, los grupos y los bytes son los de siempre.

La configuración general usa una única tabla `[population_snvs]` con
`mode = "supplied"`, `"reuse"` o `"generate"`. El modo `supplied` exige
`input_path`; `reuse` exige `metadata_path`; `generate` no admite rutas y sus
parámetros se incorporan con su primer consumidor en F2.2.5. Cualquier ruta no
pertinente al modo, ambos tipos de ruta o un modo desconocido se rechaza. La
validación de valores `alt_af`, sus sumas, tolerancias y normalización se
incorpora exclusivamente en F2.2.2, para que F2.2.1 no duplique esa autoridad.

En el modo `generate`, `[population_snvs.generate]` declara `count_mode` como
`exact` o `poisson`, `spatial_mode` como `uniform` o `weighted_regions`, y
`substitution_profile = "uniform_snv12_v1"`. Exige exactamente uno de
`locus_count` (solo `exact`), `mean_loci` (solo `poisson`) o
`mean_density_per_base` (solo `poisson`). Cada entrada de
`[[population_snvs.generate.populations]]` declara `population_id`,
`frequency_model = "uniform"`, `min_alt_af` y `max_alt_af`; genera valores en
el intervalo semiabierto `[min_alt_af,max_alt_af)`, sin producir 0 ni 1.
`weighted_regions` añade `outside_weight` y entradas con `contig`, `start`,
`end` y `weight`, en coordenadas base 1 cerradas. F2.2.5 no admite otros
perfiles de frecuencia o sustitución: los espectros fijo, lineal, logarítmico y
los perfiles humanos pertenecen a F2.2.6.

La tabla opcional `[population_snvs.generate.indels]` (REQ-CONF-129) pide
además *indels*; sin ella, el generador produce exactamente lo de hoy. Hereda
del padre el `count_mode` —y declara el mismo campo de cantidad que el padre
según ese modo: `locus_count` o `mean_loci` / `mean_density_per_base`—, la
distribución espacial con sus regiones y pesos, menos las bases que tocarían un
microsatélite (REQ-IND-70), y el espectro de frecuencias de cada población.
Declara `insertion_fraction` (probabilidad de que un *indel* sea inserción, 0,34
por omisión), `length_geometric_p` (parámetro de la geométrica truncada en
`[1, max_length]` de la longitud de la secuencia nueva, 0,30 por omisión) y
`max_length` (umbral efectivo menos 1 por omisión, y nunca mayor). **Los dos
primeros valores por omisión son los de Montgomery y col. (2013)** y se
publican con su cita y sus avisos (REQ-CONF-129, DTC-106). El contenido de una inserción son bases A, C, G y T
uniformes, salvo la última, que se elige entre las tres distintas del ancla para
que la fila salga normalizada.

El identificador de individuo distingue a una entidad biológica simulada. Es
distinto del identificador de un evento de muestreo, que distingue una
observación, y del identificador de un conjunto, que agrupa archivos referidos a
la misma referencia de mapeo. La sintaxis de estos identificadores todavía no se
ha definido.

Un haplotipo es la secuencia de variantes que se encuentran en una misma copia
cromosómica. La fase identifica qué alelos pertenecen juntos a cada copia. En
este documento, conservar la fase significa mantener esa asignación explícita en
el estado interno y a través de la herencia y la recombinación.

La cantidad media esperada es el promedio de eventos que se obtendría al repetir
muchas veces la generación aleatoria con los mismos parámetros. No exige que
cada ejecución produzca ese número exacto y puede no ser un número entero. El
número realizado o sorteado es el número entero de eventos obtenido de la
distribución en una ejecución concreta. Debe distinguirse del número aceptado,
que cuenta los eventos situados antes de un posible fallo, y del número
finalmente activo, que cuenta los que permanecen en la verdad después de aplicar
los eventos posteriores.

La densidad relaciona la cantidad media esperada con una longitud de secuencia y
puede expresarse por base, kilobase o megabase. Una kilobase equivale a mil bases
y una megabase, a un millón de bases. La longitud válida de un ámbito es la
longitud en la que se pueden situar eventos de la clase correspondiente después
de aplicar las restricciones pertinentes. La cantidad media esperada derivada
de una densidad se obtiene multiplicando esa densidad por la longitud válida del
ámbito. Cada clase de variante puede usar su propio modo y, si usa densidad, su
propia unidad.

Una distribución probabilística asigna probabilidades a los posibles números
realizados a partir de la cantidad media esperada. En v1, la distribución de
Poisson es la única admitida para el recuento de variantes aleatorias. Los
eventos explícitos y el modo controlado expresan resultados concretos y no son
distribuciones probabilísticas alternativas.

Una distribución espacial uniforme reparte los eventos sin favorecer unas
posiciones válidas sobre otras dentro del ámbito que se determine. Una región
configurable es una parte de la secuencia en la que la cantidad media esperada o
la densidad puede aumentar, disminuir o ser cero respecto al valor general. Cada
clase de variante puede tener su propia distribución espacial y sus propias
regiones. La distribución probabilística del número y la distribución espacial
de las posiciones son decisiones distintas.

La frecuencia alélica es la proporción de copias de un alelo en una población.
No debe confundirse con la cantidad media esperada ni con la densidad de
eventos. La dosis alélica es el número de copias de un alelo que contiene un
individuo y depende de su ploidía.

Una población de origen de la matriz es un perfil estadístico identificado, no
una población simulada con generaciones, miembros o demografía. En la vía
directa sirve para elegir una columna de frecuencias al crear cada individuo;
no crea por sí misma un escenario evolutivo ni hace que esos individuos formen
una unidad reproductiva.

El espectro de frecuencias alélicas describe qué proporción de los loci usa
cada frecuencia o intervalo de frecuencias. No determina las posiciones ni los
cambios `REF`→`ALT`, y tampoco contiene asociación entre loci. Un espectro
suministrado debe expresar valores o intervalos ordenados, no solapados y con
pesos finitos no negativos que, tras aplicar la política numérica general, sumen
1. V1 solo admite `alt_af`, la frecuencia del alelo alternativo; rechaza
frecuencia derivada, MAF y cualquier entrada que exija inferir o convertir su
semántica.

Los perfiles empíricos dependen de la población, el tamaño de muestra, la región
del genoma y los filtros. Como ejemplo documentado, 1000 Genomes fase 3 observó
aproximadamente 64 millones de variantes autosómicas con frecuencia menor de
0,5 %, 12 millones entre 0,5 % y 5 % y 8 millones por encima de 5 %. ExAC, sobre
exomas de 60.706 personas, informó que el 99 % de sus variantes de alta calidad
tenía frecuencia menor de 1 % y que el 54 % eran *singletons*. Estos datos
justifican perfiles con predominio de frecuencias bajas, pero no constituyen un
perfil humano universal ni autorizan a mezclar estudios. Todo ejemplo incorporado
debe conservar fuente, versión, población, muestra, región, filtros, definición
de frecuencia y transformación aplicada. El SFS incorporado usa solo los tres
recuentos agregados publicados y se etiqueta como aproximación GLOBAL; no
infiere perfiles de superpoblación. El SNV12 incorporado usa [Harris y Pritchard
2017](https://elifesciences.org/articles/24284) y sus [datos fuente
versionados](https://doi.org/10.7554/eLife.24284.004), atribuidos bajo CC BY. El
fichero fuente tiene 3.644 bytes y SHA-256
`970cc71578fc008ef4e0d75c7c460ab874073da7c5b5226c526b387627c97a7f`.
Fuentes primarias adicionales: [1000 Genomes fase
3](https://www.nature.com/articles/nature15393) y
[ExAC](https://www.nature.com/articles/nature19057). La documentación oficial
de IGSR describe las frecuencias de alelos de 1000 Genomes, pero F2 no procesa
su VCF ni deriva perfiles incorporados por superpoblación.

Todavía deben definirse el formato técnico de las regiones, el catálogo y los
parámetros de las distribuciones probabilísticas adicionales, y cómo se
comprobará estadísticamente que los números realizados concuerdan con las
cantidades medias esperadas.

La ploidía puede variar entre cromosomas o *scaffolds* de 1 a 10 copias, pero la
configuración efectiva de cada secuencia es idéntica para todos los individuos de
la ejecución.

#### 4.3.2. Vía 1: creación directa de individuos

- **REQ-DIR-01.** El sistema debe permitir crear directamente individuos con
  los cambios indicados en el fichero general de configuración.
- **REQ-DIR-02.** La creación directa debe admitir tanto cambios concretos como
  cambios al azar. Los SNV iniciales deben muestrearse desde la matriz y la
  población de origen elegidas; las demás clases admitidas usan una cantidad
  media esperada o una densidad por base, kilobase o megabase, con valores
  globales y valores específicos por individuo.

En F2.3.4, la forma mínima autorada para esos cambios concretos es
`[[direct_events]]`: todos los registros declaran `event_id`, `individual_id`,
`phase`, `kind` y `contig`; un SNP usa `position_1based`, `ref` y `alt`, una
inserción usa `point` y `bases`, y una deleción `start` y `end`. El registro se
resuelve contra una cohorte inicial y su ploidía, mantiene el orden declarado
por individuo y se valida contra matriz, genotipo y fase antes de publicar
artefactos. Esta fase no materializa ni publica individuos; los resultados y
estadísticas realizados siguen siendo F2.3.5.
- **REQ-DIR-03.** La creación directa debe admitir para cada clase generada por cantidad o densidad
  una distribución espacial uniforme o regiones con una cantidad media
  esperada o densidad mayor o menor que el valor general, incluidas regiones con
  densidad cero, tanto globales como específicas por individuo.
- **REQ-DIR-04.** En la creación directa o aleatoria de individuos, las
  diferencias de número de copias de las repeticiones en tándem deben poder
  generarse exclusivamente con el modelo escalonado simple. Cada mutación debe
  añadir o eliminar una unidad completa; la configuración solo puede cambiar el
  sesgo entre ambas direcciones.
- **REQ-DIR-05.** La creación directa debe aplicar mutaciones internas de
  repeticiones en tándem solo cuando se hayan activado expresamente.

#### 4.3.3. Vía 2: población inicial y evolución configurada

El desequilibrio de ligamiento (LD) es la asociación no aleatoria entre alelos
de loci diferentes. El equilibrio de Hardy-Weinberg es una expectativa
probabilística que relaciona las frecuencias alélicas y genotípicas bajo unos
supuestos determinados. Será un modo opcional de inicialización, no una condición
obligatoria. Una población también podrá inicializarse fuera del equilibrio con
distribuciones genotípicas explícitas. Estas condiciones iniciales son distintas
de las desviaciones que aparezcan después por autofecundación, endogamia,
selección, deriva u otros procesos evolutivos.

El equilibrio de Hardy-Weinberg y el coeficiente automático de endogamia F son
opciones distintas. Hardy-Weinberg se admite para ploidías 1–10. En un locus
bialélico con frecuencia alternativa `p` y ploidía `P`, la probabilidad de dosis
`k` es `C(P,k) p^k (1-p)^(P-k)`, donde `C(P,k)` es el coeficiente binomial que
cuenta las formas de distribuir `k` copias alternativas entre `P` copias; en un
locus multialélico se usa la distribución multinomial equivalente sobre las
composiciones válidas. El modelo automático F
solo se admite en diploides. Con dos alelos de frecuencias `p` y `q`, usa
`P(AA)=p²+Fpq`, `P(AB)=2pq(1-F)` y `P(BB)=q²+Fpq`. En un locus multialélico
diploide, para cada alelo `i` usa `P(ii)=p_i²+F p_i(1-p_i)` y para cada par
`i<j`, `P(ij)=2(1-F)p_i p_j`. F=0 coincide con Hardy-Weinberg y F=1 produce
homocigosis completa. En haploides y poliploides solo se admite Hardy-Weinberg
sin F o una distribución explícita. F realizado se calcula únicamente en
diploides; en las demás ploidías figura como «no aplicable».

La endogamia es el apareamiento entre individuos emparentados. La tasa de
mutación describe con qué frecuencia aparecen cambios genéticos nuevos. Los
cuatro conceptos anteriores son ejemplos, no una lista cerrada de propiedades
o parámetros poblacionales. Esta observación no añade modelos al alcance de v1;
cualquier propiedad nueva requerirá ampliar expresamente la especificación.

La selección es el proceso por el que las diferencias hereditarias pueden
cambiar la contribución de los individuos o genotipos a generaciones futuras.
La deriva genética es el cambio aleatorio de las frecuencias alélicas entre
generaciones debido al muestreo reproductivo, cuya intensidad se relaciona con
N y Ne.

La panmixia es un modelo en el que los apareamientos se producen al azar dentro
de la población. Un cuello de botella es una reducción marcada del tamaño de la
población durante una parte de su historia; en v1 reduce el N objetivo de la
generación siguiente. Una expansión lo aumenta. Ninguno de
los dos eventos elimina retrospectivamente individuos adultos de una generación
ya creada. Una fase evolutiva es un intervalo de una o más generaciones que
comparte el tamaño o cambio demográfico, el modelo de apareamiento y los demás
parámetros configurados para ese intervalo.

El tamaño N objetivo es el número de intentos reproductivos que deben efectuarse
para una población o subpoblación. Cada intento exitoso crea exactamente un
descendiente; N realizado es el número de descendientes creados. Ambos pueden
diferir si la migración, la selección o el propio sorteo reproductivo dejan sin
opciones válidas uno o más intentos. El tamaño efectivo, representado por Ne,
describe el efecto de la contribución reproductiva y puede diferir de N. V1 no
admite Ne objetivo. Ne realizado es el valor estimado después de la
reproducción y será exclusivamente un Ne
reproductivo: se estimará a partir de los progenitores que dejaron descendencia
y de la desigualdad o varianza de sus contribuciones. No se estimará a partir de
la pérdida de heterocigosidad, el incremento de endogamia ni el desequilibrio de
ligamiento; esos estimadores quedan para futuras ampliaciones. Una población puede
dividirse en subpoblaciones, que son grupos reproductivos internos con parámetros
demográficos o evolutivos propios y que pueden estar conectados por migración.
En este documento, «población» designa siempre el conjunto completo simulado. Si
solo existe un grupo reproductivo, la población contiene una única
subpoblación. La migración es el paso de un individuo de una subpoblación a otra.
N objetivo fija los intentos y N realizado registra sus éxitos. Ne realizado se
calcula siempre que sea evaluable; en caso contrario se registra como «no
evaluable» junto con la causa.
La migración se aplica mediante rutas dirigidas entre pares de subpoblaciones y
se resuelve una sola vez dentro de cada generación.

Una división de subpoblación reparte los individuos progenitores de una
subpoblación de origen entre dos o más subpoblaciones hijas. Estos individuos se
consideran fundadores de la hija asignada. Después del reparto, cada hija genera
su propia descendencia conforme a su N objetivo y a sus parámetros
reproductivos. El número de progenitores recibidos no determina ese objetivo.

Una fusión reúne todos los progenitores de dos o más subpoblaciones de origen en
una subpoblación nueva. Las subpoblaciones originales dejan de existir después
del evento. La nueva subpoblación conserva la procedencia de cada individuo y
haplotipo, usa sus propios parámetros y genera después su descendencia. Su N
objetivo es independiente del número de progenitores reunidos.

En una fusión, una contribución parental es la participación de un progenitor
de un origen en la creación de descendencia. La ascendencia genómica realizada
es la proporción del genoma descendiente que procede de cada origen, reconstruida
desde los haplotipos transmitidos. No son la misma medida: la recombinación y la
ascendencia previa de los progenitores pueden hacer que difieran.

Una fundación transfiere algunos progenitores de una subpoblación de origen a
una subpoblación nueva sin eliminar la original. Los individuos transferidos
solo pertenecen al conjunto reproductor nuevo durante esa generación. La nueva
subpoblación genera descendencia desde sus fundadores y la original lo hace
desde los individuos que no fueron transferidos. El N objetivo de la nueva
subpoblación es independiente de su número de fundadores.

Una extinción planificada es un evento configurado para una generación
concreta. Una extinción por resultado ocurre cuando la simulación genera N
realizado igual a 0 y la configuración permite esa posibilidad. Ambas terminan
la subpoblación y conservan su historia, pero deben registrarse como causas
distintas.

La recombinación es el intercambio de material entre copias de cromosomas
durante la formación de descendientes. Un mapa de recombinación describe cómo
varía su tasa a lo largo de una referencia estructural.

En los resultados de un muestreo, el ámbito estadístico es el conjunto de
individuos que describe una cifra. El ámbito poblacional comprende la población
completa o una subpoblación. El ámbito muestral comprende solo los individuos
seleccionados para exportar. Una subpoblación es relevante para un evento cuando
forma parte de su ámbito de selección o aporta al menos un individuo a la
muestra. Estos ámbitos deben identificarse siempre de forma explícita.

- **REQ-EVO-01.** A partir de una referencia, el sistema debe permitir crear una
  población inicial con cambios.
- **REQ-EVO-02.** A partir de la población inicial, el sistema debe generar una
  población final simulando explícitamente, generación a generación, las fases,
  propiedades y parámetros evolutivos indicados en el fichero de configuración
  poblacional del escenario. No debe sustituir este proceso por un muestreo
  directo de la población final. Las generaciones deben ser discretas y no
  solapadas: la nueva generación sustituye a la anterior como población activa.
- **REQ-EVO-03.** El fichero de configuración poblacional debe poder representar,
  entre otros ejemplos, LD, equilibrio o desviación de Hardy-Weinberg, endogamia
  y tasa de mutación.
- **REQ-EVO-04.** El sistema debe permitir que un escenario evolutivo incluya
  otras propiedades o parámetros poblacionales además de los ejemplos
  confirmados.
- **REQ-EVO-05.** En un escenario poblacional, las restricciones alélicas
  fijadas para individuos concretos deben conservarse al intentar alcanzar una
  frecuencia alélica poblacional objetivo. La configuración debe rechazarse si
  el objetivo y las restricciones no pueden conciliarse dentro de la tolerancia
  admitida.
- **REQ-EVO-06.** Las fases evolutivas deben ejecutarse en el orden definido. La
  población de salida de cada fase debe ser la población de entrada de la fase
  siguiente.
- **REQ-EVO-07.** Entre generaciones y fases, el sistema debe conservar la
  continuidad de la herencia y aplicar la mutación y los demás procesos
  configurados para cada intervalo.
- **REQ-EVO-08.** La configuración debe poder representar, entre otros
  escenarios, una fase de panmixia de duración configurable seguida de un cuello
  de botella de magnitud y duración configurables. Este ejemplo no limita los
  modelos, el número de fases ni sus valores.
- **REQ-EVO-09.** Cada evento de muestreo debe poder seleccionar individuos por
  identificadores estables, por selección aleatoria o mediante una combinación
  de ambos métodos. Toda selección aleatoria debe ser reproducible y realizarse
  sin reemplazo.
- **REQ-EVO-10.** La ejecución debe conservar la población final y los
  individuos elegidos en cada muestreo solicitado, junto con la generación y la
  población de origen. No debe ser obligatorio conservar poblaciones
  intermedias completas.
- **REQ-EVO-11.** Seleccionar un individuo en un muestreo no debe eliminarlo,
  modificarlo ni excluirlo de la reproducción o de cualquier proceso posterior
  que le corresponda según el modelo. La observación debe conservar su estado en
  la generación muestreada mientras la población continúa evolucionando.
- **REQ-EVO-12.** Las decisiones aleatorias del muestreo deben estar aisladas de
  las decisiones aleatorias que hacen evolucionar la población, de modo que
  solicitar, cambiar o retirar un muestreo no altere la trayectoria evolutiva.
- **REQ-EVO-13.** Por defecto, cada muestreo debe conservar el estado genotípico
  faseado de los individuos seleccionados y, como mínimo, la generación, la fase
  evolutiva o el escenario poblacional, la subpoblación de cada individuo cuando
  corresponda, los identificadores de evento e individuo y la referencia
  estructural que corresponde a cada uno.
- **REQ-EVO-14.** Un muestreo solo debe producir BAM o CRAM y VCF de verdad si el
  evento los solicita expresamente. Cada evento debe constituir una unidad de
  exportación y, cuando genere FASTQ, BAM o CRAM, su único experimento de
  secuenciación independiente.
- **REQ-EVO-15.** La creación, reproducción, muestreo y desaparición de
  individuos deben conservar sus identificadores estables y las relaciones con
  sus parentales cuando existan.
- **REQ-EVO-16.** N objetivo debe poder variar entre generaciones, fases o
  tramos para representar expansiones, reducciones y cuellos de botella. El
  sistema debe aplicar en cada intervalo el valor efectivo de intentos
  reproductivos que resulte de la configuración.
- **REQ-EVO-17.** Cada subpoblación debe poder tener su propio N objetivo,
  modelo de apareamiento y demás parámetros evolutivos, variables por
  generación, fase o tramo. También debe calcular su Ne realizado cuando sea
  evaluable o registrar la causa si no lo es.
- **REQ-EVO-18.** El sistema debe aplicar la migración direccional configurada
  por pares de origen y destino mediante proporciones o números exactos, según el
  único modo elegido para la fase. Cada migrante debe salir del conjunto
  reproductor de origen y entrar en el de destino antes de la selección y la
  reproducción, sin duplicarse ni migrar a dos destinos en el mismo paso.
- **REQ-EVO-19.** Un individuo migrante debe conservar su identificador y su
  linaje. El sistema debe conservar su ubicación inicial y final dentro de su
  única generación de existencia y en las observaciones registradas. No debe
  presentarlo como si persistiera en la generación posterior.
- **REQ-EVO-20.** El sistema debe ejecutar los eventos configurados de división,
  fusión, fundación y extinción en la generación y fase indicadas.
- **REQ-EVO-21.** Para cada evento que cambie la estructura de subpoblaciones, el sistema
  debe conservar las relaciones de origen y destino entre las subpoblaciones y la
  pertenencia de cada individuo antes y después del evento.
- **REQ-EVO-22.** La selección de fundadores y el reparto de individuos en
  una división deben usar el catálogo declarativo común de REQ-CONF-108. El
  reparto debe realizarse sin reemplazo, ser completo y asignar cada progenitor
  de la subpoblación origen a una sola hija. Los números exactos de las hijas
  deben sumar el número de progenitores del origen. Sus proporciones deben
  resolverse conjuntamente como probabilidades excluyentes y sumar 1 tras
  aplicar la política general de normalización.
  Ningún individuo puede pertenecer a dos hijas ni quedar sin asignar. Después
  del reparto, cada hija debe generar por separado su propia descendencia
  conforme a su N objetivo y sus parámetros efectivos. Cada hija debe poder
  configurar un N objetivo independiente del número de progenitores que recibió.
  La suma de los N objetivo de las hijas no tiene que coincidir con el N de la
  subpoblación origen; la división puede combinarse con una expansión o una
  contracción.
  Debe conservar para cada fundador su subpoblación de origen, la hija asignada,
  el modo o la regla que determinó el reparto y su linaje posterior.
  Antes de ejecutar una división, el sistema debe comprobar que
  existen al menos dos hijas, que los tamaños o proporciones y las reglas o
  identificadores permiten un reparto completo y exclusivo, y que cada hija
  dispone de progenitores compatibles y suficientes para su reproducción
  configurada. Un reparto incompleto, duplicado, ambiguo o no viable debe ser un
  error que detenga la simulación antes de crear descendientes.
- **REQ-EVO-23.** La simulación generación a generación debe aplicar
  explícitamente selección de viabilidad, migración y mutación cuando estén
  activadas. La deriva genética debe emerger del muestreo finito de parentales,
  gametos, copias y descendientes; no debe existir un segundo paso que modifique
  artificialmente las frecuencias alélicas bajo la etiqueta «deriva».
- **REQ-EVO-24.** La intensidad de la deriva debe resultar de N, de la
  contribución reproductiva realizada y de la estructura poblacional, sin un
  objetivo de Ne ni un paso adicional. El sistema debe registrar las
  frecuencias alélicas realizadas por generación para poder observarla.
- **REQ-EVO-25.** En la primera versión, la selección debe ser exclusivamente de
  viabilidad y usar un único SNP bialélico estable para toda la ejecución. Los
  valores genéticos por dosis del alelo alternativo y la función que transforma
  el valor del carácter en aptitud pueden variar por fase, intervalo y
  subpoblación sin cambiar la identidad del locus.
- **REQ-EVO-26.** En cada generación, el sistema debe aplicar exclusivamente el
  orden obligatorio de REQ-REP-24. Un proceso opcional desactivado o no
  aplicable debe omitirse en su etapa sin mover, adelantar ni reinterpretar las
  demás.
- **REQ-EVO-27.** La vía evolutiva debe simular explícitamente la recombinación al
  formar descendientes, usando la semilla de la ejecución y la tasa uniforme o
  el mapa completo y los parámetros efectivos generales o del grupo
  correspondiente.
- **REQ-EVO-28.** Un mapa de recombinación debe interpretarse en las coordenadas
  de su referencia estructural y no debe reinterpretarse sobre una referencia de
  mapeo distinta.
- **REQ-EVO-29.** La evolución debe conservar de generación en generación los
  haplotipos, su fase y el origen de los segmentos heredados o recombinados.
- **REQ-EVO-30.** Cuando la mutación de repeticiones en tándem esté activa, la
  evolución debe aplicar exclusivamente el modelo escalonado simple, con la tasa
  y el sesgo entre expansión y contracción efectivos de la fase, la
  subpoblación, la región y el locus.
- **REQ-EVO-31.** Las mutaciones internas de repeticiones en tándem solo deben
  aplicarse en la evolución cuando estén activadas, usando sus tipos, tasas y
  distribuciones efectivos.
- **REQ-EVO-32.** La población inicial debe contener al menos una subpoblación.
  Cada subpoblación debe poder elegir una distribución inicial distinta. La suma
  de sus tamaños debe coincidir con el N total de la población.
- **REQ-EVO-33.** El equilibrio de Hardy-Weinberg debe ser un modo opcional de
  inicialización por locus para ploidías 1–10. En un locus bialélico con
  frecuencia alternativa `p` y ploidía `P`, la dosis `k` debe seguir
  `C(P,k) p^k (1-p)^(P-k)`. En loci multialélicos debe usar la distribución
  multinomial equivalente sobre todas las composiciones de dosis válidas.
- **REQ-EVO-34.** Cuando se use Hardy-Weinberg, los genotipos deben muestrearse
  de forma reproducible. El modo probabilístico no debe forzar recuentos
  exactos. El modo controlado puede fijar recuentos alélicos, pero debe distribuir
  las copias entre individuos aleatoriamente condicionado a Hardy-Weinberg, sin
  forzar recuentos genotípicos exactos. El modelo no debe introducir doble
  reducción ni multivalentes.
- **REQ-EVO-35.** Para inicializar un locus fuera de Hardy-Weinberg, la
  configuración debe poder indicar explícitamente la frecuencia de cada genotipo
  o dosificación alélica válida para su ploidía. Las frecuencias deben someterse
  a la política general de suma, normalización y error de REQ-CONF-106.
- **REQ-EVO-36.** A partir de una distribución genotípica explícita, el sistema
  debe derivar las frecuencias alélicas. Si también se proporcionan frecuencias
  alélicas incompatibles, debe rechazar la configuración antes de simular.
- **REQ-EVO-37.** Para combinar LD inicial y desviación completa de
  Hardy-Weinberg, debe admitirse una distribución avanzada de genotipos
  multilocus con fase. Cada genotipo debe indicar las copias haplotípicas
  completas del individuo conforme a su ploidía y su frecuencia o recuento.
- **REQ-EVO-38.** Cada locus o bloque y subpoblación debe elegir entre el modo
  probabilístico predeterminado y el modo controlado explícito. No debe mezclar
  ambos modos dentro de la misma unidad, aunque loci, bloques o subpoblaciones
  distintos pueden elegir modos distintos. Debe registrarse lo solicitado y lo
  realizado. Un recuento exacto de genotipos, dosis o haplotipos debe ser
  explícito. En Hardy-Weinberg controlado solo se fijan los recuentos alélicos;
  la distribución genotípica sigue siendo aleatoria y condicionada al modelo.
- **REQ-EVO-39.** En el modo probabilístico, los recuentos realizados deben ser
  estocásticos. En el modo controlado, los recuentos genotípicos explícitos deben
  sumar el número de individuos aplicable, mientras que los recuentos alélicos o
  haplotípicos deben sumar C, el número de copias cromosómicas disponibles.
- **REQ-EVO-40.** Para representar el LD fundador de F5, el sistema debe generar
  internamente, por bloque y subpoblación, una distribución finita de haplotipos
  SNP a partir de frecuencias marginales y de un perfil objetivo `r²(d)`. No debe
  aceptar haplotipos, frecuencias conjuntas ni paneles externos como entrada de
  F5. La tabla generada y sus pesos normalizados son la fuente de verdad de los
  fundadores; las marginales realizadas y el LD deben poder reconstruirse desde
  ella. El modo probabilístico debe muestrear esos pesos y el modo controlado
  debe fijar recuentos enteros factibles que sumen el número de copias C sin
  modificar la tabla ni sus pesos. El número de haplotipos H de esa
  distribución debe poder variar entre bloques, para que la diversidad
  haplotípica cambie entre regiones genómicas como cambia en la realidad. La
  variación es opcional y se declara en el perfil, nunca en el escenario: sin
  declaración, H es el número de pesos declarados y es el mismo en todas las
  unidades. Cuando se declara, el perfil fija una distribución de Poisson
  truncada por `lambda`, `h_min` y `h_max`, cada bloque×subpoblación sortea su
  H con la semilla de la ejecución y el resultado se pinza en `[h_min, h_max]`.
  Los pesos de un bloque son los `H` primeros pesos declarados por rango,
  renormalizados; no existe un segundo objeto aleatorio. La contabilidad de
  recursos y las dos cotas de cardinalidad deben derivarse de `h_max`, de modo
  que la admisión de un escenario no pueda depender del sorteo. El H de cada
  bloque debe publicarse explícito y un validador independiente debe poder
  rederivarlo, no leerlo.
- **REQ-EVO-41.** Los bloques de LD de una misma subpoblación no deben
  solaparse. El sistema debe rechazar antes de simular dos bloques que compartan
  cualquier variante. F5 no genera variantes fuera de sus bloques ni absorbe
  los SNP independientes de fases anteriores: estos conservan su procedencia y
  no participan en H×S, q o LD F5.
- **REQ-EVO-42.** Los bloques F5 contienen SNP bialélicos y, si el perfil lo
  declara (`indel_sites`, DTC-107), ***indels* pequeños bialélicos no
  solapados** entre sí ni con los SNP del bloque. Esa limitación —ningún SNP
  dentro de una deleción en la población fundadora, y deleciones acortadas o
  convertidas en SNP cuando los sitios están muy juntos— **se avisa** en la
  documentación, en la configuración efectiva y en el manifiesto de toda
  ejecución F5 con *indels*, junto con el recuento de sitios que quedaron como
  SNP por no caber la deleción. F6 puede asociar microsatélites, otras
  repeticiones en tándem o variantes estructurales con esa verdad fundadora
  según su contrato propio,
  conservando reglas de solapamiento, puntos de ruptura y compatibilidad
  estructural. Esa extensión no modifica los haplotipos SNP, perfiles ni
  tolerancias de F5 y no introduce elementos transponibles como clase funcional.
  *Nota del 03/11/2026 (indels poblacionales): decía «Los bloques F5 contienen exclusivamente SNP bialélicos. F6
  puede asociar indels, microsatélites…» (decisión 3 del responsable,
  27/10/2026, y DP-IND-11, 28/10/2026).*
- **REQ-EVO-43.** Los bloques F5 definen exclusivamente la asociación
  haplotípica inicial intrabloque. F5 no impone continuidad de donante ni LD
  objetivo entre bloques y no rompe los haplotipos fundadores. F7.1 introduce la
  primera meiosis y puede crear mosaicos conforme a su contrato propio. El
  identificador estable del bloque fundador debe conservarse para poder seguir
  posteriormente sus loci sin convertir el bloque en una unidad indivisible.
- **REQ-EVO-44.** F5 debe calcular y conservar, desde su verdad faseada, las
  frecuencias haplotípicas, marginales SNP, D y `r²` realizados de cada bloque y
  subpoblación. En generaciones muestreadas posteriores deben conservarse las
  frecuencias haplotípicas del bloque fundador y volver a calcularse D y `r²`
  cuando exista al menos una pareja evaluable. Un denominador degenerado debe
  registrarse como no evaluable, nunca como `r²=0`.
- **REQ-EVO-45.** La observación de frecuencias haplotípicas debe servir para
  seguir el efecto de la recombinación y otros procesos biológicos. No debe
  presentarse como evaluación de programas externos ni de *SNP callers*.
- **REQ-EVO-46.** La inicialización debe admitir un coeficiente de endogamia F
  como opción automática exclusivamente en diploides. Debe poder definirse para
  la población completa y sustituirse por subpoblación; no debe poder definirse
  por locus, región o bloque.
- **REQ-EVO-47.** F debe estar entre 0 y 1, inclusive. F=0 debe corresponder al
  modelo de Hardy-Weinberg y F=1 debe producir homocigosis completa. En un locus
  bialélico diploide con frecuencias `p` y `q` deben usarse
  `P(AA)=p²+Fpq`, `P(AB)=2pq(1-F)` y `P(BB)=q²+Fpq`. Los valores de F fuera del
  intervalo deben ser un error.
- **REQ-EVO-48.** En un locus multialélico diploide, el modelo automático F debe
  usar `P(ii)=p_i²+F p_i(1-p_i)` para cada homocigoto y
  `P(ij)=2(1-F)p_i p_j` para cada heterocigoto con `i<j`. Configurar F para
  ploidía 1 o mayor que 2 debe rechazarse antes de simular, identificando ámbito
  y ploidía. V1 no debe inferir una adaptación poliploide. Las mismas fórmulas
  rigen los alelos de cada locus de repetición en tándem, con las frecuencias
  del locus como `p_i` (DTC-100).
- **REQ-EVO-49.** Una distribución genotípica explícita por locus o bloque debe
  sustituir localmente al modelo general de F. Ambos métodos solo son
  incompatibles si intentan aplicarse al mismo locus o bloque. F debe seguir
  aplicándose al resto de los loci diploides. En haploides y poliploides debe
  admitirse Hardy-Weinberg sin F o una distribución explícita de dosis o
  genotipos; la distribución explícita prevalece localmente.
- **REQ-EVO-50.** F debe ser un objetivo esperado de la población o
  subpoblación diploide, no un valor exacto por individuo. La homocigosis
  realizada debe poder variar estocásticamente. Para fijar un individuo concreto
  deben usarse genotipos completos con fase.
- **REQ-EVO-51.** El modo automático de F solo debe ajustar las probabilidades
  genotípicas y el exceso esperado de homocigosis. No debe generar por sí solo
  tramos realistas de homocigosis. Los ROH deben surgir de pedigrí, de
  autofecundación o de evolución con recombinación.
- **REQ-EVO-52.** El sistema debe registrar el F objetivo general o por
  subpoblación diploide, su procedencia, el valor efectivo y el F realizado por
  subpoblación y generación registrada. Debe estimar este último únicamente en
  diploides, comparando heterocigosidad observada y esperada según las
  frecuencias alélicas. Un valor negativo debe conservarse como posible exceso
  de heterocigotos. En ploidía 1 o mayor que 2 debe registrar F realizado como
  «no aplicable», nunca como cero ni como una estimación adaptada.
- **REQ-EVO-53.** Todos los individuos de la generación inicial deben
  considerarse fundadores. Cada fundador debe tener un identificador estable y
  copias haplotípicas propias con identificadores estables, aunque comparta
  genotipo o secuencia con otros fundadores.
- **REQ-EVO-54.** La verdad y la trazabilidad de los individuos muestreados
  deben llegar al fundador y a la copia haplotípica fundadora concreta, no solo
  a una secuencia equivalente de otro individuo.
- **REQ-EVO-55.** Un individuo no debe aparecer más de una vez dentro del mismo
  evento de muestreo. Puede volver a ser seleccionado por otro evento
  independiente de la misma generación. Las generaciones distintas no comparten
  individuos porque el modelo es discreto y no solapado.
- **REQ-EVO-56.** Si un evento solicita más individuos que los elegibles, debe
  fallar con un error claro antes de generar salidas costosas. No debe reducir el
  tamaño solicitado ni muestrear con reemplazo.
- **REQ-EVO-57.** Un evento puede definir estratos con cantidades propias por
  subpoblación o grupo y con filtros por genotipo u otras reglas configuradas.
  Dentro de cada estrato, la selección aleatoria debe ser sin reemplazo y
  reproducible.
- **REQ-EVO-58.** Los estratos de un mismo evento deben ser no solapados. Si un
  individuo resulta elegible para más de uno, la configuración debe rechazarse
  como ambigua antes del muestreo. También deben validarse los elegibles y el
  tamaño solicitado dentro de cada estrato.
- **REQ-EVO-59.** Para cada identificador explícito, el sistema debe validar que
  exista, pertenezca a la generación del evento y cumpla el filtro o estrato
  aplicable. Los identificadores explícitos son selecciones obligatorias.
- **REQ-EVO-60.** Cuando un evento combine identificadores explícitos y
  selección aleatoria, debe incluir primero los explícitos, retirarlos del
  conjunto elegible y sortear sin reemplazo hasta completar el tamaño. Debe
  fallar si hay más explícitos que el tamaño o no quedan elegibles suficientes.
- **REQ-EVO-61.** Si un individuo aparece en varios eventos de una misma
  generación, debe conservar exactamente el mismo genotipo, fase y ascendencia
  biológica. Cada evento debe materializar de forma independiente su copia de la
  verdad y sus salidas opcionales; no debe deduplicarlas mediante una única
  copia compartida.
- **REQ-EVO-62.** Cada evento debe usar una subsemilla propia para simular de
  forma independiente sus lecturas, degradaciones y alineamientos. Dos eventos
  que incluyan el mismo individuo representan secuenciaciones técnicas distintas
  y deben relacionar el identificador biológico, el evento y la subsemilla.
- **REQ-EVO-63.** Cada evento debe tener un directorio y un manifiesto propios.
  El manifiesto raíz debe enlazar todos los eventos, sus configuraciones
  resueltas, referencias y subsemillas.
- **REQ-EVO-64.** Cada evento de muestreo debe guardar por separado un resumen
  poblacional y un resumen muestral de la generación observada. El primero debe
  describir la población completa y cada subpoblación relevante. El segundo debe
  calcularse únicamente con los individuos seleccionados para el evento. Esta
  obligación se aplica aunque el evento no solicite BAM, CRAM ni VCF.
- **REQ-EVO-65.** Ambos resúmenes deben incluir, como mínimo, frecuencias
  alélicas, heterocigosidad, F, N y Ne cuando cada medida sea aplicable. Cada
  valor debe indicar su ámbito, generación, población o subpoblación y número de
  individuos usados. El resumen muestral debe denominar N muestral al número de
  individuos seleccionados, sin confundirlo con N objetivo ni N realizado de la
  población. F
  muestral debe estimarse con las frecuencias y la heterocigosidad de la muestra
  solo en diploides; en ploidía 1 o mayor que 2 debe figurar como «no
  aplicable».
  Ne muestral, cuando pueda calcularse, debe ser reproductivo y usar solo los
  progenitores que aportaron descendientes a la muestra y sus contribuciones
  observadas en ella. Toda medida no aplicable debe identificarse como tal y
  explicar el motivo; no debe copiarse un valor poblacional en el ámbito
  muestral.
- **REQ-EVO-66.** Una fusión debe reunir sin duplicación todos los progenitores
  de dos o más subpoblaciones de origen en una subpoblación nueva. Las
  subpoblaciones originales deben dejar de existir después del evento. El
  sistema debe conservar para cada individuo y haplotipo su subpoblación de
  procedencia y su linaje anterior y posterior a la fusión.
- **REQ-EVO-67.** La subpoblación fusionada debe poder configurar sus propios N objetivo,
  selección, tasa de autofecundación y modelo reproductivo. Por
  defecto, cualquier individuo elegible debe poder cruzarse con otro elegible
  de cualquier subpoblación de origen. Las restricciones de compatibilidad
  configuradas pueden limitar las parejas admisibles, pero no deben ponderar
  unas procedencias sobre otras. Por defecto, la contribución esperada de cada
  origen debe ser proporcional al número de progenitores elegibles que aportó.
  En este modo probabilístico, la configuración debe poder sustituir esa
  proporción mediante pesos por origen, interpretados como probabilidades. La
  contribución realizada puede diferir de la esperada. Como alternativa
  explícita, el modo controlado debe fijar recuentos exactos de contribuciones
  parentales por origen compatibles con la descendencia solicitada. Los modos
  no deben combinarse en una fusión.
  Su N objetivo debe ser independiente del número de progenitores reunidos y
  debe permitir expansión o contracción durante la primera generación.
  El sistema debe registrar el modo, los pesos o recuentos objetivo, las
  contribuciones parentales realizadas y la contribución genética realmente
  transmitida desde cada origen, conservando la trazabilidad hasta los
  haplotipos transmitidos. El modo controlado debe garantizar los recuentos
  parentales exactos, pero no un porcentaje exacto de bases ancestrales. El
  sistema debe calcular y registrar por separado la ascendencia genómica
  realizada por origen, que puede variar por la recombinación y por la
  ascendencia previa de los progenitores.
- **REQ-EVO-68.** Una fundación debe seleccionar progenitores de una
  subpoblación de origen mediante el catálogo declarativo común de
  REQ-CONF-108 y transferirlos sin reemplazo a una subpoblación nueva. En esa
  generación, cada fundador debe pertenecer y reproducirse solo en el conjunto
  reproductor nuevo y quedar excluido del conjunto de origen.
- **REQ-EVO-69.** Después de una fundación, la subpoblación nueva debe generar
  su descendencia desde los fundadores transferidos y la de origen debe generar
  la suya desde los individuos restantes. La subpoblación de origen debe
  continuar existiendo. El sistema debe conservar la procedencia, el modo o
  regla de selección y el linaje de cada fundador. El N objetivo de la nueva
  subpoblación debe ser independiente del número de fundadores y debe permitir
  expansión o contracción durante la primera generación.
- **REQ-EVO-70.** En una extinción programada, la subpoblación indicada no debe
  producir descendencia y debe dejar de existir desde esa generación. El
  sistema debe conservar su historial y todas las salidas creadas antes de la
  extinción. Cualquier referencia posterior que dependa de esa subpoblación y
  pueda detectarse de antemano debe ser un error de configuración; no debe
  tratarse como una operación vacía.
- **REQ-EVO-71.** Una recolonización posterior a una extinción debe crear una
  subpoblación nueva con un identificador distinto. Puede registrar que ocupa o
  recoloniza el ámbito de la subpoblación extinguida, pero no debe reutilizar su
  identificador ni reactivar su historial. Las dos trayectorias demográficas
  deben permanecer separadas y enlazadas solo mediante la relación explícita de
  recolonización.
- **REQ-EVO-72.** Si una extinción por resultado autorizada hace imposible un
  evento posterior que dependía de la subpoblación, el sistema debe omitir ese
  evento y registrarlo como «no ejecutado por extinción», con la subpoblación y
  la extinción causante. Esta regla se aplica a migraciones, cruces, fusiones,
  fundaciones y muestreos dependientes. La omisión no debe detener la simulación
  de los demás eventos y subpoblaciones. Los eventos deben ser atómicos frente a
  estas dependencias: si requieren varias subpoblaciones y falta al menos una,
  debe omitirse el evento completo, sin reinterpretarlo con las restantes. El
  registro debe conservar el evento, todas las subpoblaciones requeridas y
  cuáles faltaban. La omisión debe propagarse transitivamente a todo evento que
  dependa directa o indirectamente de la subpoblación extinguida o de un
  resultado que no llegó a crearse. Cada omisión debe conservar una cadena de
  causas auditable hasta la extinción original. Las ramas sin esa dependencia
  deben continuar.
- **REQ-EVO-73.** Los eventos demográficos de una misma generación deben
  ejecutarse en el orden explícito configurado. Cada evento debe operar sobre el
  estado completo producido por el anterior. Antes de simular, el sistema debe
  validar sus dependencias y rechazar un orden ausente, ambiguo o imposible,
  identificando los eventos y la dependencia incumplida.
- **REQ-EVO-74.** F5 genera internamente bloques haplotípicos sintéticos sobre la
  única referencia ya resuelta por el TOML general y exactamente un escenario
  poblacional enlazado. El general es dueño de semilla, ploidía y referencia/hash; el
  escenario se resuelve desde la ruta relativa al general y sus recursos desde
  la ruta relativa al escenario. La configuración efectiva y manifiesto repiten
  esos valores resueltos con igualdad obligatoria; en particular, la semilla
  aparece como `f5.seed` en ambos JSON, es una cadena de exactamente 64
  hexadecimales minúsculos y coincide con la semilla efectiva del general. F5 usa configuración general
  v3, escenario F5 v1, configuración efectiva v5 y manifiesto general v5; las
  versiones general v2, efectiva v4 y manifiesto v4 no se amplían para
  representar F5 y no pueden representarlo. El enlace ausente, repetido o expresado como lista se
  rechaza. Los bloques y
  posiciones son comunes a las subpoblaciones; cada bloque contiene al menos dos
  sitios bialélicos —SNP A/C/G/T o, si el perfil declara `indel_sites`,
  *indels* pequeños (REQ-EVO-42)— y cada subpoblación genera sus propios
  haplotipos y frecuencias. F5 no admite panel externo, SV, recombinación,
  mosaicos, genealogía ni continuidad de donante entre bloques. F6 incorpora SV y F7.1 la
  primera meiosis. Los bloques pueden ser adyacentes, pero no solapar ni cruzar
  N o exclusiones. Tamaño y gaps SNP proceden de perfiles versionados. La
  extensión exige exactamente uno de `block_count`, `covered_bases` o
  `coverage_fraction`. `eligible_bases` cuenta solo A/C/G/T fuera de máscara;
  `coverage_fraction` es un decimal finito en `(0,1]` y
  `target_bases=floor(eligible_bases×coverage_fraction)`. Si resulta cero, si el
  objetivo no es representable por bloques o falta espacio, falla. La suma de
  longitudes debe ser exactamente `target_bases` en los dos modos de bases; en
  `block_count`, el número de bloques debe ser exactamente el solicitado y la
  cobertura realizada se informa. Ningún objetivo se reduce. F5 no consume la
  matriz SNV independiente ni un panel o haplotipo suministrado. *Nota del 03/11/2026 (indels poblacionales): decía «las versiones general v2, efectiva v4 y manifiesto v4
  permanecen inmutables y no pueden representar F5», «al menos dos SNP
  bialélicos A/C/G/T» y «F5 no admite panel externo, SV, indels, …». La
  inmutabilidad se escribió para separar F5 de esas versiones; por la regla de
  la etapa alfa (nota del 28/10/2026 de DTC-036), la efectiva v4 y el
  manifiesto v4 sí se retocan in situ para la matriz con indels, que no es
  F5.*
- **REQ-EVO-75.** Por bloque y subpoblación, F5 obtiene marginales por sitio
  —SNP o *indel*, del mismo espectro— desde un espectro configurable y una distribución finita de haplotipos desde un perfil
  independiente. El perfil `r2(d)` usa intervalos físicos cerrados, disjuntos y
  sin huecos que cubren todas las distancias enteras de `1` a la longitud máxima
  admitida menos uno; cada fila fija media objetivo y tolerancia absoluta `0,05`.
  Se evalúan todas las parejas intrabloque cuya marginal realizada esté entre 0 y
  1; no se evalúan pares interbloque ni pares con SNP fijado. Un bin sin pareja
  evaluable se informa `not_applicable`, no es error ni se sustituye por otro
  bin; solo falla el bloque×subpoblación sin ninguna pareja evaluable. El primer
  SNP tiene polaridad `+`; cada posterior usa Bernoulli(0,5) reproducible en ese
  ámbito. En cada pareja evaluable, D debe ser positivo si las polaridades
  coinciden y negativo en otro caso; el equilibrio de signos es esperado, no una
  cuota. Las filas `weight` de los cuatro perfiles probabilísticos son
  probabilidades en orden canónico: suman 1 conforme a DTC-049 o se rechazan;
  no se interpretan como pesos relativos sin normalización trazada. Un sitio
  *indel* es bialélico como un SNP y entra igual en marginales, polaridades, D y
  `r²(d)`, con la distancia medida entre anclas; donde este requisito dice SNP
  se entiende sitio. *Nota del 03/11/2026 (indels poblacionales): decía «marginales SNP» y no mencionaba los sitios indel.*
- **REQ-EVO-76.** La búsqueda satisface marginales y LD con límites, tolerancia,
  orden de desempate y mejor intento definidos en DTC-089. Al agotar el límite
  configurable falla sin relajación y conserva diagnóstico completo. Fundadores
  usan solo haplotipos completos e intactos: F5 no crea segmentos ni productores
  recombinantes. El muestreo probabilístico es predeterminado. El controlado es
  explícito, fija recuentos de haplotipos que suman exactamente `C=N×P`, exige
  `|n_h/C-q_h|<=t` por haplotipo, donde `t` se resuelve por
  bloque×subpoblación, vale `0,5/C` por defecto y solo puede configurarse en
  `[0; 0,5/C]`; se rechaza antes del RNG propio de cuotas si esa cota es
  imposible o si `F>0`. F se rechaza en P=1 y P>2; para P=2 duplica la primera
  copia con probabilidad F y, de lo contrario, ambas se muestrean
  independientemente. El modo se resuelve y registra para cada
  bloque×subpoblación; F puede declararse para la población y sustituirse por
  subpoblación, solo en diploides. F5 consume una ploidía homogénea ya resuelta;
  el soporte completo de sustituciones por secuencia de REQ-CONF-06 se difiere.
  El TOML declara un modo predeterminado por subpoblación y puede sustituirlo,
  junto con `t`, para una pareja única `population_id`×`block_index`; efectivo
  y manifiesto expanden una fila por bloque×subpoblación con modo solicitado,
  modo efectivo, procedencia y tolerancias declarada/efectiva.
- **REQ-EVO-77.** Antes de generar, F5 ejecuta un preflight versionado y resuelve
  escenario, referencia, subpoblaciones, perfiles, IDs, RNG y todos los esquemas
  completos sin publicar destino. Un éxito publica exactamente layout, sitios,
  haplotipos, frecuencias objetivo/realizadas, evaluación LD, fundadores e
  intentos; un fallo posterior publica solo su diagnóstico. Todos los enlaces
  tienen ID, clase, versión, orden canónico, ruta, tamaño y SHA-256. Efectivo y manifiesto
  registran semilla, catálogo RNG, perfiles, algoritmo, límites, mejor intento y
  procedencia. El preflight calcula con overflow comprobado el coste global
  bloques×subpoblaciones×intentos×(`H×S²` más propuestas×S), memoria, C de
  fundadores, bases de referencia recorridas, tramos elegibles maximales
  materializados y las consultas del recorrido directo de todos los tramos por
  bloque e intento de layout, filas de perfil/normalización, bins máximos y bytes
  de salida antes de crear temporales. Emisión y consultas de tramos son costes
  distintos. La cota máxima de sitios por bloque se obtiene del
  perfil antes del primer sorteo; operaciones, memoria de trabajo y bytes
  publicados usan magnitudes y símbolos distintos. Los contratos físicos normativos —campos TOML, perfiles,
  artefactos, manifiestos, RNG e IDs— son DTC-089. El preflight compara sus
  cotas reproducibles con máximos efectivos no superiores a 2^32 unidades de
  operación, 2^33 bytes de memoria de trabajo y 2^31 bytes publicados; el total
  incluye las copias de configuración y toda salida obligatoria o activada no
  F5 de la misma ejecución. No usa
  perfiles externos, RAM detectada ni DTPD-115 para admitir. El éxito incluye,
  además de los siete TSV, la proyección fundadora obligatoria
  `outputs/truth.jsonl` v2 con enlace, tamaño, SHA-256 y versión de proyección.
  Con `indel_sites` (DTC-107) siguen siendo siete TSV y se **retocan in situ**,
  por la regla de la etapa alfa, los metadatos de perfil v1 y v2, el contrato
  de sitios `f5-02-sites-v1` (`ref` y `alt` como cadenas), la verdad F5 v2
  (`case_kind` `indel` además de `snp`) y el documento F5 v5. Las filas de azar
  nuevas entran en los catálogos `f5-rng-catalog-v1` y `v2`, lo que cambia la
  huella del catálogo que publica **toda** ejecución F5, con o sin *indels*
  (decisión DP-IND-10 (a) del responsable, 03/11/2026); la admisión de recursos
  sigue llamándose `f5-resource-accounting-v9` y gana un término que vale cero
  sin `indel_sites`. Sin `indel_sites`, los siete TSV y la verdad publican los
  bytes de hoy. *Nota del 03/11/2026 (indels poblacionales): se añadió el párrafo sobre `indel_sites`.*
  `truth.jsonl` v1 permanece histórico e inmutable y no puede publicarse como
  verdad F5. Todos los escalares del preflight conservados en configuración
  efectiva y manifiesto deben coincidir exactamente entre ambas copias.
  Marimo produce el mismo TOML
  y muestra respuesta Rust; no interpreta biología ni mantiene contrato paralelo.
- **REQ-EVO-78.** Cuando un evento produzca resultados biológicos o técnicos,
  su manifiesto propio y el manifiesto raíz deben enlazar todos esos resultados
  y conservar su relación con el evento, el conjunto, la referencia y el
  artefacto correspondientes. Un evento sin una salida activada no debe inventar
  un resultado vacío para satisfacer este requisito.
- **REQ-POB-01.** El sistema debe permitir crear poblaciones naturales mediante
  esta vía.

#### 4.3.4. Vía 3: familias y poblaciones segregantes

Una población segregante es una descendencia en la que los cambios genéticos de
los parentales se distribuyen entre los individuos. Un pedigrí describe las
relaciones de parentesco y descendencia. Una población F2 es la segunda
generación filial obtenida al cruzar individuos de la generación F1. Un
retrocruzamiento (*backcross*) cruza un descendiente con uno de sus parentales o
con un individuo genéticamente equivalente.

Las líneas de introgresión incorporan fragmentos de un parental donante en el
fondo genético de otro parental. Las poblaciones de cruce intergeneracional
avanzado con múltiples parentales (*Multiparent Advanced Generation Inter-Cross*,
MAGIC) combinan material genético de varios fundadores mediante cruces
sucesivos.

Estos tipos son ejemplos, no un catálogo cerrado. El sistema podrá ofrecer tipos
de cruce predefinidos y también deberá admitir cruces más complejos definidos por
la persona usuaria.

Un grafo dirigido representa relaciones que avanzan desde una fuente hacia un
resultado. Es acíclico cuando ninguna cadena de relaciones puede volver al punto
del que partió. En un grafo de cruces, cada evento recibe parentales o fuentes y
produce descendientes que pueden alimentar eventos posteriores.

En este contexto, un ciclo es una dependencia imposible: un evento o individuo
necesitaría como antecedente un resultado que depende directa o indirectamente
de él. Una autofecundación no crea una relación del individuo consigo mismo:
usa un parental existente y produce descendientes nuevos. Un retrocruzamiento
puede reutilizar un parental anterior junto con un descendiente posterior y
también produce descendientes nuevos. Ninguno de estos casos constituye un ciclo.

En esta vía, la verdad biológica es el estado genotípico y haplotípico simulado
de cada descendiente antes de generar lecturas o alineamientos. Las reglas para
elegir parentales posteriores se evalúan sobre esa verdad, no sobre evidencias
técnicas que puedan estar incompletas o degradadas.

- **REQ-CRU-01.** El sistema debe permitir crear familias o poblaciones
  segregantes mediante eventos con un parental para autofecundación o dos para
  cruzamiento sexual. Los diseños pueden incorporar más fundadores mediante una
  secuencia de eventos.
- **REQ-CRU-02.** Esta vía debe admitir, entre otros ejemplos, pedigríes,
  poblaciones F2, retrocruzamientos, líneas de introgresión y poblaciones MAGIC.
- **REQ-CRU-03.** La primera versión debe ofrecer plantillas predefinidas para
  F1, F2, retrocruce, autofecundación y pedigrí simple.
- **REQ-CRU-04.** Cuando el cruce solicitado no sea uno de los predefinidos, la
  persona usuaria debe poder definirlo en el fichero de configuración
  poblacional del escenario.
- **REQ-CRU-05.** El fichero de configuración poblacional debe indicar los
  parentales, los cruces, su orden o secuencia, las relaciones necesarias, las
  generaciones y los demás parámetros del escenario.
- **REQ-CRU-06.** La vía de familias y poblaciones segregantes debe simular la
  recombinación al formar cada descendencia mediante la tasa uniforme o los
  mapas generales o específicos de grupo configurados para las referencias
  estructurales correspondientes.
- **REQ-CRU-07.** Cada parental debe proceder de una de estas dos fuentes: la
  referencia mediante su identificador estable a un individuo ya generado y
  disponible en la simulación, o una definición expresa dentro del fichero de
  configuración poblacional.
- **REQ-CRU-08.** Un parental definido en el fichero poblacional debe seguir las
  reglas comunes de los individuos e indicar su referencia estructural, usar la
  ploidía efectiva por secuencia y definir sus cambios por copia haplotípica
  respecto a una referencia compatible. Los loci y regiones no mencionados deben
  conservar el alelo o la secuencia de esa referencia.
- **REQ-CRU-09.** Antes de simular, el sistema debe comprobar que los
  identificadores de parentales referenciados existen, que los parentales
  definidos tienen identificadores únicos y que todos son compatibles con el
  escenario. Si alguna comprobación falla, debe rechazar la configuración e
  identificar el parental y el problema.
- **REQ-CRU-10.** El sistema debe ejecutar los eventos del grafo de cruces en un
  orden compatible con sus generaciones y dependencias.
- **REQ-CRU-11.** La descendencia producida por un evento debe poder utilizarse
  como fuente o parental de uno o varios eventos posteriores, incluidas ramas
  distintas del grafo.
- **REQ-CRU-12.** Cada evento debe producir el número de descendientes indicado y
  asignarles identificadores estables de individuo, conservando su relación con
  el evento y los parentales de origen.
- **REQ-CRU-13.** Antes de ejecutar una selección de parentales posteriores, el
  sistema debe comprobar que existen la población candidata, los identificadores
  y los datos requeridos por la regla. Cuando se solicite un número exacto, si
  hay menos descendientes elegibles debe detener la ejecución e identificar la
  población, la regla, la cantidad solicitada y la cantidad disponible. No debe
  reducir la cantidad ni relajar los criterios de forma silenciosa.
- **REQ-CRU-14.** Una selección aleatoria de descendientes debe usar las
  decisiones aleatorias reproducibles de la simulación. Si una regla produce
  más descendientes elegibles que el número exacto solicitado, debe elegirlos al
  azar sin reemplazo usando la semilla y registrar los candidatos y
  seleccionados.
- **REQ-CRU-15.** El sistema debe conservar obligatoriamente el estado genotípico
  faseado y los metadatos de todos los individuos de todos los eventos y
  poblaciones intermedias, aunque no sean seleccionados ni vuelvan a utilizarse.
  Debe materializarlos como parte de la verdad de familias; el tamaño del
  escenario no puede reducir este alcance.
- **REQ-CRU-16.** Una población intermedia solo debe producir BAM o CRAM y VCF de
  verdad si su configuración los solicita expresamente. Cuando se soliciten,
  deben incluir a todos los individuos de esa población.
- **REQ-CRU-17.** Cada cruce debe construir los haplotipos de la descendencia a
  partir de los parentales y conservar la fase y el origen de cada segmento a
  través de los eventos posteriores del grafo.
- **REQ-CRU-18.** Cuando el escenario permita mutaciones durante la transmisión,
  la vía de familias debe aplicar a las repeticiones en tándem el modelo y los
  parámetros efectivos configurados.
- **REQ-CRU-19.** Durante la transmisión familiar, las mutaciones internas de
  repeticiones en tándem solo deben aplicarse cuando estén activadas.
- **REQ-CRU-20.** Las líneas endogámicas recombinantes (RIL), las líneas de
  introgresión y las poblaciones MAGIC no deben tener una plantilla predefinida
  en la primera versión, pero deben poder expresarse mediante el sistema general
  de cruces personalizados. Podrán añadirse como plantillas futuras sin cambiar
  ese modelo general.
- **REQ-CRU-21.** La plantilla F2 debe permitir elegir de forma excluyente entre
  autofecundar individuos F1 o cruzar dos individuos F1. El pedigrí y el
  manifiesto deben registrar el modo, los parentales efectivos y los
  descendientes.
- **REQ-CRU-22.** El sistema debe ser aplicable a especies o sistemas autógamos,
  que se reproducen por autofecundación, y alógamos, que cruzan individuos
  distintos, de forma coherente con los cruces personalizados y el modelo
  poblacional.
- **REQ-CRU-23.** SNP, *indels* menores que el umbral estructural y repeticiones
  en tándem pueden diferir entre copias haplotípicas y parentales compatibles.
  Deben heredarse como alelos según la segregación, la ploidía y la
  recombinación, conservando fase y linaje.
- **REQ-CRU-24.** Los cruces, la autofecundación y la evolución con reproducción
  sexual genérica solo deben admitir ploidía par 2, 4, 6, 8 o 10 en cada
  cromosoma o *scaffold* reproductivo. Los parentales de un evento deben tener
  la misma ploidía efectiva en cada secuencia. Una ploidía impar o desigual
  detectable en la configuración o en parentales explícitos debe rechazarse
  antes de simular, identificando secuencia, parentales y valores.
- **REQ-CRU-25.** Cada parental debe aportar la mitad de las copias de cada
  cromosoma o *scaffold* al descendiente, de modo que este conserve la misma
  ploidía par efectiva de sus parentales.
- **REQ-CRU-26.** Los parentales de un cruzamiento deben ser simétricos: cambiar
  su orden no debe cambiar el modelo biológico. La primera versión no debe asignar
  sexos ni modelar cruces recíprocos, herencia citoplasmática o efectos maternos
  o paternos.
- **REQ-CRU-27.** Cada evento reproductivo debe admitir como máximo dos
  parentales. Un parental debe representar autofecundación y dos parentales un
  cruzamiento sexual. Cualquier otra cardinalidad debe rechazarse.
- **REQ-CRU-28.** Un diseño con tres o más fundadores debe expresarse como una
  sucesión de eventos de uno o dos parentales en el grafo dirigido acíclico. Los
  individuos y poblaciones intermedios deben conservarse con la trazabilidad ya
  acordada.
- **REQ-CRU-29.** La primera versión solo debe admitir autofecundación y
  cruzamiento sexual. Debe rechazar reproducción clonal, apomixis y producción de
  dobles haploides como modos reproductivos.
- **REQ-CRU-30.** Antes de reproducir, todas las copias haplotípicas de cada
  cromosoma o *scaffold* reproductivo de ambos parentales deben tener exactamente
  el mismo estado estructural canónico: segmentos estructurales, orden,
  orientación, número de copias y puntos de ruptura. Esta regla se aplica a
  deleciones, duplicaciones, inversiones, inserciones clasificadas como
  estructurales y translocaciones. Un estado estructural puede ser compatible
  aunque sus copias procedan de eventos históricos con identificadores distintos,
  siempre que la equivalencia sea inequívoca y se conserve cada historia. Una
  diferencia o heterocigosis estructural dentro de un individuo o entre
  parentales impide usar el individuo o la pareja como opción reproductiva en
  v1; no debe intentarse una recombinación parcial.
- **REQ-CRU-31.** Las mutaciones de novo deben estar disponibles en familias y
  poblaciones segregantes mediante el mismo motor usado en evolución, pero
  desactivadas de forma predeterminada. Su activación debe ser explícita y debe
  registrar tasas, eventos realizados y trazabilidad con las mismas reglas. Una
  variante estructural de novo puede existir en un descendiente y en una
  generación observada. Su portador no debe usarse como parental posterior
  mientras el estado estructural no sea idéntico en todas sus copias y en los
  demás parentales requeridos. V1 no debe rechazar una tasa de SV de novo solo
  porque existan generaciones posteriores ni inventar un mecanismo de fijación;
  debe aplicar la compatibilidad al intento posterior y registrar la causa si
  excluye al portador.
- **REQ-CRU-32.** El catálogo funcional de selección de descendientes de la
  primera versión debe ser el catálogo declarativo común de REQ-CONF-108.
- **REQ-CRU-33.** Las condiciones de selección deben poder combinarse mediante
  Y, O y NO. La cantidad solicitada debe expresarse como un número exacto o como
  una proporción de los descendientes elegibles.
- **REQ-CRU-34.** Una proporción debe interpretarse como la probabilidad
  individual de seleccionar cada descendiente elegible. El recuento realizado
  debe ser aleatorio y reproducible mediante la semilla. Deben registrarse la
  proporción solicitada, los elegibles, los seleccionados y la proporción
  realizada. Cuando se necesite controlar estrictamente el recuento, la
  configuración debe exigir un número exacto.
- **REQ-CRU-35.** Todas las condiciones deben evaluarse sobre la verdad
  biológica de los descendientes. No deben usar BAM, cobertura, calidad de base
  o de mapeo ni ninguna otra evidencia técnica generada después.
- **REQ-CRU-36.** La insuficiencia de elegibles para un número exacto en un
  cruce planificado debe ser un error estricto. Esta regla no debe confundirse
  con la evolución poblacional, donde un N realizado menor que N objetivo puede
  conservarse con una advertencia cuando lo cause un resultado aleatorio
  admisible.
- **REQ-CRU-37.** Toda variante y todo cambio estructural de un parental definido
  expresamente deben asignarse a una o varias copias haplotípicas concretas. La
  asignación debe ser suficiente para reconstruir la secuencia completa y la
  fase de cada copia a partir de la referencia compatible.
- **REQ-CRU-38.** La primera versión no debe inventar ni sortear la fase de un
  parental definido expresamente. Si la entrada no permite reconstruir sin
  ambigüedad todas sus copias haplotípicas, el sistema debe rechazarla antes de
  simular e identificar el parental y la información que falta.
- **REQ-CRU-39.** La compatibilidad de la referencia de un parental expreso debe
  validarse antes de usarlo en un cruce, incluidas las secuencias necesarias y
  su ploidía efectiva. La omisión de un locus o una región no debe interpretarse
  como dato desconocido ni causar una imputación: debe conservar el estado de
  referencia.
- **REQ-CRU-40.** Reutilizar un parental o un descendiente intermedio en varios
  cruces no debe duplicar su identidad biológica ni alterar su genotipo faseado.
  Cada evento posterior debe formar gametos de manera independiente y producir
  descendientes nuevos con identificadores propios. El grafo debe conservar la
  relación de todos esos eventos con el mismo parental, permitiendo diseños
  ramificados como el uso de una misma F1 en varios retrocruzamientos.
- **REQ-CRU-41.** La validación de ciclos debe analizar dependencias entre
  fuentes, eventos y resultados, no la repetición de un identificador parental
  en eventos distintos. Debe admitir la autofecundación y el retrocruzamiento
  cuando todos sus parentales existen antes del evento y sus descendientes son
  individuos nuevos. Debe rechazar una dependencia en la que un evento o
  individuo requiera, directa o transitivamente, un resultado que depende de él.
- **REQ-CRU-42.** Antes de simular el grafo, el sistema debe comprobar que los
  identificadores de individuos, poblaciones y eventos son únicos dentro de su
  categoría. Toda referencia a uno de ellos debe existir y apuntar a un resultado
  creado antes según el orden de dependencias.
- **REQ-CRU-43.** Cada descendiente debe ser creado exactamente una vez por un
  único evento y recibir un identificador nuevo. Esta regla no impide que un
  individuo ya creado se use después como parental en uno o varios eventos.
- **REQ-CRU-44.** Cada autofecundación debe tener exactamente un parental y cada
  cruzamiento sexual exactamente dos. Antes de ejecutar el evento, el sistema
  debe comprobar que sus parentales usan la misma referencia estructural y que
  son compatibles en ploidía y estado estructural canónico conforme a
  REQ-CRU-24 y REQ-CRU-30. Un parental explícito incompatible debe rechazarse
  antes de simular; en evolución, cada intento debe considerar únicamente
  individuos o parejas compatibles y registrar la incompatibilidad estructural
  cuando no queden opciones válidas.
- **REQ-CRU-45.** Toda regla de selección y toda salida solicitada en el grafo
  debe referirse a resultados que puedan producirse según sus dependencias,
  cardinalidades y datos disponibles. Una regla o salida imposible debe
  rechazarse antes de ejecutar el evento e identificar la referencia, el
  requisito incumplido y los resultados afectados.
- **REQ-POB-02.** El sistema debe permitir crear poblaciones segregantes.
- **REQ-POB-03.** El sistema debe permitir crear familias.

#### 4.3.5. Reproducción y dinámica generacional

El estado estructural canónico de una copia haplotípica describe sus segmentos
estructurales, orden, orientación, número de copias y puntos de ruptura, sin
depender de los identificadores históricos de los eventos que lo produjeron.
En v1, una secuencia solo es reproductivamente compatible si tiene ploidía par
2, 4, 6, 8 o 10 y todas sus copias haplotípicas en todos los parentales
requeridos presentan exactamente el mismo estado estructural canónico. SNP,
*indels* menores que el umbral estructural y repeticiones en tándem pueden
diferir entre copias y se transmiten como alelos; no cambian esa equivalencia.

- **REQ-REP-01.** El sistema de apareamiento debe admitir reproducción mixta
  mediante una tasa de autofecundación entre 0 % y 100 %, inclusive.
- **REQ-REP-02.** La tasa de autofecundación debe poder definirse por población,
  subpoblación, fase o intervalo de generaciones. El valor efectivo debe
  resolverse conforme a REQ-CONF-116 a REQ-CONF-121.
- **REQ-REP-03.** La tasa de autofecundación debe interpretarse como la
  probabilidad aplicada a cada evento reproductivo, no como una cuota exacta de
  eventos por generación. Las decisiones deben ser aleatorias y reproducibles.
- **REQ-REP-04.** Los eventos que no resulten en autofecundación deben ser
  alógamos. En la primera versión deben elegir de forma aleatoria uniforme dos
  individuos distintos entre los supervivientes elegibles de la población o
  subpoblación y generación.
- **REQ-REP-05.** La elegibilidad puede depender de selección de viabilidad,
  pertenencia a la población, disponibilidad y compatibilidad reproductiva de
  REQ-CRU-24 y REQ-CRU-30. La exclusión por incompatibilidad estructural debe
  identificarse como tal y no presentarse como selección de viabilidad. La primera versión no debe
  ponderar la elección por parentesco, distancia genética, genotipo ni
  apareamiento selectivo. Se exceptúan los pesos por subpoblación de origen
  configurados para una fusión conforme a REQ-EVO-67.
- **REQ-REP-06.** Un individuo debe poder participar en varios eventos
  reproductivos y producir varios descendientes en una generación.
- **REQ-REP-07 (retirado).** Límites o distribuciones configurables del número de
  descendientes por parental; capacidad aplazada fuera de v1. En v1 los
  parentales pueden reutilizarse sin límite de descendientes.
- **REQ-REP-08.** N debe ser el objetivo configurado del tamaño de cada
  nueva generación y subpoblación. En una transición reproductiva, el N efectivo
  debe fijar exactamente cuántos intentos reproductivos se procesan. Cada intento
  debe seleccionar reproduciblemente el tipo de apareamiento y los parentales
  solo entre opciones válidas, incluida la compatibilidad de ploidía y
  estructura, y, si tiene éxito, crear exactamente un descendiente. Un resultado aleatorio puede impedir que todos tengan éxito
  conforme a REQ-REP-26.
- **REQ-REP-09.** N debe ser obligatorio al crear cada población o subpoblación inicial.
  Si se omite en una generación o fase posterior, debe heredarse el último valor
  efectivo.
- **REQ-REP-10.** N solo debe cambiar mediante un nuevo valor explícito o un
  evento demográfico configurado, como cuello de botella, expansión, fundación o
  fusión. Un cuello de botella debe reducir el N objetivo de la generación
  siguiente y una expansión debe aumentarlo. El historial debe
  distinguir valores heredados y cambios, así como la generación en la que cada
  valor determina la descendencia.
- **REQ-REP-11 (retirado).** Configuración de Ne objetivo absoluto; capacidad
  aplazada fuera de v1.
- **REQ-REP-12 (retirado).** Configuración de un cociente Ne/N objetivo;
  capacidad aplazada fuera de v1.
- **REQ-REP-13.** El sistema no debe intentar alcanzar un Ne objetivo ni emitir
  una desviación respecto a él. Debe calcular el Ne realizado que emerja de la
  reproducción cuando sea evaluable o registrar «no evaluable» y la causa.
- **REQ-REP-14.** El sistema debe calcular Ne realizado exclusivamente como Ne
  reproductivo, a partir de los
  progenitores que dejaron descendencia y de la desigualdad o varianza de sus
  contribuciones. No debe usar estimadores basados en pérdida de
  heterocigosidad, incremento de endogamia o desequilibrio de ligamiento. La
  fórmula concreta se elegirá durante la planificación sin cambiar este
  significado funcional.
- **REQ-REP-15 (retirado).** Desviación y advertencia entre Ne objetivo y Ne
  realizado; no existen en v1 porque Ne objetivo no se admite.
- **REQ-REP-16.** El historial y el manifiesto deben registrar por generación y
  subpoblación los parentales, descendientes, tasa de autofecundación objetivo,
  número esperado y realizado de autofecundaciones, N objetivo, número de
  intentos, éxitos y fallos por causa, N realizado, su desviación y aviso, y Ne
  realizado o su estado «no evaluable» con causa. Debe registrar por separado
  las exclusiones y los fallos debidos a ploidía o estructura reproductiva
  incompatible, sin etiquetarlos como selección de viabilidad.
- **REQ-REP-17.** Cada generación reproductiva debe crear la siguiente, que
  sustituye a la anterior como población activa. No deben modelarse edades,
  supervivencia individual entre generaciones ni reproducción entre cohortes.
  Un cambio de N no debe eliminar ni añadir retrospectivamente individuos en la
  generación parental ya creada. Sus individuos solo deben actuar como posibles
  progenitores hasta que la descendencia los sustituya.
- **REQ-REP-18.** Los individuos históricos deben conservar identificadores no
  reutilizables y la trazabilidad exigida aunque ya no pertenezcan a la población
  activa.
- **REQ-REP-19.** Deben conservarse por defecto los genotipos completos de la
  población inicial, la final y las generaciones o muestreos solicitados
  expresamente, no los de todas las generaciones intermedias.
- **REQ-REP-20.** Toda generación debe producir un historial estructurado
  resumido de demografía, procesos, N objetivo, intentos, éxitos, fallos por
  causa, N realizado, Ne realizado o su causa de no evaluación,
  reproducción, eventos, frecuencias alélicas y muestreos.
- **REQ-REP-21.** La configuración debe permitir marcar una generación adicional
  para conservar su estado genotípico completo y solicitar opcionalmente sus BAM
  o CRAM y VCF conforme a las reglas ya acordadas.
- **REQ-REP-22.** La regeneración exacta de decisiones debe requerir la misma
  semilla, configuraciones efectivas, entradas y sus comprobaciones, perfiles,
  versión del simulador y dependencias relevantes. El manifiesto debe conservar
  o identificar estos elementos.
- **REQ-REP-23.** No debe garantizarse reproducción idéntica entre versiones que
  cambien algoritmos o flujos aleatorios, salvo que una versión declare y cumpla
  expresamente una compatibilidad concreta.
- **REQ-REP-24.** El orden obligatorio y único de cada generación debe ser:
  (1) eventos demográficos y determinación de N objetivo; (2) migración;
  (3) selección de viabilidad; (4) elección de parentales y reproducción;
  (5) segregación y recombinación; (6) mutaciones de novo en los haplotipos
  descendientes; (7) cálculo y registro de N realizado, Ne realizado y
  frecuencias; y (8) muestreos y salidas solicitadas. La deriva debe emerger
  durante la reproducción. Una etapa opcional desactivada o no aplicable debe
  registrarse como omitida sin cambiar la posición de las demás.
  Cuando haya varios eventos demográficos, su orden interno no debe ser
  implícito: debe proceder de la secuencia explícita exigida por REQ-CONF-105.
  Este orden interno no altera las ocho etapas.
- **REQ-REP-25.** La configuración no debe admitir órdenes alternativos ni un
  grafo configurable de dependencias entre las ocho etapas. En particular, la
  mutación de novo debe ocurrir después de la segregación y recombinación y antes
  del cálculo y registro y de los muestreos y salidas.
- **REQ-REP-26.** Si la migración, la selección u otro resultado aleatorio de la
  ejecución o del propio apareamiento impiden completar N con éxito, el sistema
  debe conservar los descendientes creados. Debe procesar los N intentos o
  registrar inequívocamente que los restantes son imposibles por la misma
  ausencia de opciones válidas. Por intento o causa agregable inequívoca debe
  registrar éxito o fallo y su causa, además de N objetivo, total de intentos,
  N realizado, desviación y advertencia no invalidante. Una imposibilidad
  estructural detectable antes de ejecutar debe rechazarse entonces. Si la
  incompatibilidad solo aparece en el estado realizado de una generación, los
  parentales o parejas incompatibles no deben considerarse opciones válidas y
  la ausencia de alternativas debe registrarse como causa del fallo. Si N
  realizado es 0, debe aplicarse REQ-SEL-09.

#### 4.3.6. Selección de viabilidad

Un carácter cuantitativo es una característica expresada mediante un valor
numérico. En esta versión depende de la dosis alternativa de un único SNP
bialélico; no convierte el modelo en selección poligénica. Una función
direccional asigna mayor aptitud de forma sistemática
hacia uno de los dos sentidos del carácter: valores mayores o valores menores.

- **REQ-SEL-01.** La primera versión debe usar un único locus seleccionado para
  toda la ejecución. Configurar loci distintos entre fases, intervalos,
  poblaciones o subpoblaciones debe ser un error.
- **REQ-SEL-02.** El locus seleccionado debe ser exclusivamente un SNP
  bialélico. V1 debe rechazar como locus de selección un *indel*, una repetición,
  una inserción, una variante estructural, un locus multialélico o un locus con
  número variable de copias.
- **REQ-SEL-03.** La configuración debe identificar el locus mediante referencia
  estructural, cromosoma o *scaffold*, coordenada e identificador estable. Debe
  existir exactamente una vez en cada copia haplotípica aplicable, para ploidías
  de 1 a 10, y su base de referencia debe ser A, C, G o T, nunca `N`.
- **REQ-SEL-04.** El genotipo seleccionado debe expresarse como la dosis del
  alelo alternativo, desde 0 hasta la ploidía aplicable. La configuración debe
  asignar un valor genético numérico inequívoco a cada dosis posible de cada
  ámbito o ploidía que pueda aparecer.
- **REQ-SEL-05.** Debe rechazarse antes de simular cualquier ámbito con una dosis
  posible sin valor genético explícito. V1 no debe completar valores mediante
  una regla implícita ni extrapolar desde otras dosis.
- **REQ-SEL-06.** Los valores genéticos y la función de aptitud del mismo locus
  pueden variar por fase, intervalo y subpoblación. El valor más específico debe
  prevalecer y el locus no debe cambiar.
- **REQ-SEL-07.** La supervivencia debe decidirse de forma estocástica y
  reproducible para cada individuo. La reproducción posterior debe elegir
  uniformemente entre los supervivientes elegibles.
- **REQ-SEL-08.** Deben registrarse la dosis, los valores genético y del
  carácter, las aptitudes antes y después de normalizar, las decisiones de
  supervivencia y los supervivientes por dosis y generación.
- **REQ-SEL-09.** Si quedan cero individuos o menos parentales elegibles de los
  necesarios tras una selección válida, el sistema no debe declarar
  automáticamente una extinción. Debe aplicar REQ-REP-26 y, si N realizado es
  0, la política de extinción por resultado aplicable. Un fallo de identidad,
  dosis o aptitud del locus no debe interpretarse como extinción.
- **REQ-SEL-10.** Tras una extinción configurada explícitamente, N deja de ser
  aplicable. Tras una extinción por resultado autorizada, los eventos
  dependientes deben omitirse conforme a REQ-EVO-72. Una fundación o
  recolonización posterior válida debe crear otra subpoblación con un
  identificador nuevo; no debe reactivar la extinguida.
- **REQ-SEL-11.** El locus debe quedar protegido durante toda la ejecución.
  Ninguna mutación, *indel*, repetición, deleción, duplicación, inversión,
  translocación u otro cambio puede eliminarlo, copiarlo, moverlo, solaparlo o
  sustituir su identidad. La recombinación puede transmitirlo cuando conserva
  su identidad única.
- **REQ-SEL-12.** El sistema debe mantener por separado dosis, valor genético,
  valor del carácter y aptitud de cada individuo. Toda aptitud calculada debe
  ser finita y no negativa.
- **REQ-SEL-13.** Inmediatamente antes de decidir supervivencia, cada individuo
  elegible debe tener locus único, dosis, valor genético, carácter y aptitud
  inequívocos, y al menos uno debe tener aptitud estrictamente positiva. Si el
  máximo es 0 o cualquier locus, dosis o aptitud es ausente, múltiple, ambiguo,
  negativo o no finito, el sistema debe detenerse antes de seleccionar o
  reproducir. El diagnóstico debe identificar generación, población o
  subpoblación, locus y genotipos o dosis afectados. No debe sustituirse por
  supervivencia uniforme ni presentarse como extinción.
- **REQ-SEL-14.** En la primera versión, el valor del carácter debe coincidir
  exactamente con el valor genético asignado a la dosis. La configuración no
  debe admitir ruido ambiental, efectos ambientales ni heredabilidad.
- **REQ-SEL-15.** La función de aptitud debe ser direccional y la configuración
  debe elegir exactamente un sentido: favorecer valores mayores o favorecer
  valores menores del carácter. Al favorecer valores mayores, un valor mayor no
  debe recibir menor aptitud que uno inferior; en el sentido contrario debe
  cumplirse la relación inversa.
- **REQ-SEL-16.** La primera versión debe rechazar funciones estabilizadoras o
  disruptivas. No debe aproximarlas silenciosamente mediante una función
  direccional.
- **REQ-SEL-17.** Todo evento explícito que pueda afectar al locus protegido debe
  rechazarse antes de simular e identificar la operación incompatible. El locus
  y toda operación que pueda volverlo ambiguo deben quedar excluidos de los
  espacios válidos de eventos aleatorios conforme a REQ-IND-54 a REQ-IND-57 y
  REQ-MUT-13 a REQ-MUT-15.

#### 4.3.7. Migración

- **REQ-MIG-01.** La migración debe configurarse mediante pares dirigidos de
  subpoblación origen y destino. En cada fase o intervalo, todos los pares deben
  usar exclusivamente proporciones o exclusivamente números exactos de
  migrantes. Mezclar ambos modos debe ser un error.
- **REQ-MIG-02.** En el modo proporcional, los migrantes deben seleccionarse al
  azar y de forma reproducible. La proporción de cada par debe interpretarse
  como la probabilidad de que cada individuo elegible migre por esa ruta, no
  como una cuota que deba cumplirse exactamente. El número realizado puede
  variar entre ejecuciones con semillas distintas. Para exigir una cifra precisa
  debe usarse el modo exacto, que selecciona el número entero configurado. La
  selección aleatoria debe ser la predeterminada, pero cada ruta debe poder usar
  cualquier regla del catálogo declarativo común de REQ-CONF-108.
  Todas las rutas proporcionales salientes de un mismo origen deben resolverse
  conjuntamente como categorías excluyentes: cada tasa es la probabilidad de ir
  a su destino y la probabilidad de permanecer es 1 menos la suma de las tasas
  salientes. Las rutas exactas también deben asignarse conjuntamente y sin
  reemplazo. Un individuo no debe poder migrar a dos destinos en el mismo paso.
- **REQ-MIG-03.** Antes de simular deben validarse los identificadores de origen
  y destino, el modo de la fase, las proporciones o cantidades y la
  disponibilidad de individuos. La suma de las proporciones salientes de cada
  origen debe estar entre 0 y 1, inclusive; una suma superior a 1 debe invalidar
  la configuración. Las cantidades deben ser enteros no negativos y su suma
  saliente no debe superar los individuos disponibles. Las
  reglas e identificadores deben producir conjuntos compatibles y suficientes
  para la asignación conjunta. Si faltan individuos elegibles, el sistema debe
  detenerse con un error claro; no debe reducir cantidades, reutilizar
  individuos ni omitir una ruta.
- **REQ-MIG-04.** La migración debe transferir individuos completos: el migrante
  sale del conjunto reproductor de origen y entra en el de destino, conservando
  identidad y linaje. La transferencia debe completarse antes de aplicar la
  selección de viabilidad y la reproducción.
- **REQ-MIG-05.** Salvo un evento demográfico explícito, la migración debe
  conservar N total, aunque los tamaños de las subpoblaciones puedan desviarse
  temporalmente. Estos tamaños son los de los conjuntos reproductores de esa
  generación y no deben modificar automáticamente el N objetivo de la
  descendencia. Cada subpoblación debe crear la generación siguiente con su N
  configurado. Un cambio demográfico permanente debe exigir una modificación
  explícita de N.
- **REQ-MIG-06.** Deben registrarse los tamaños antes y después de la migración,
  el modo, los valores configurados y realizados por par, las rutas individuales
  y el N objetivo de la descendencia de cada subpoblación. En el modo
  proporcional deben registrarse la tasa solicitada, el número realizado y la
  proporción realizada. En el modo exacto deben registrarse el número solicitado
  y el realizado.
- **REQ-MIG-07.** Un destino extinguido solo puede recibir migrantes si existe un
  evento válido de fundación o recolonización. Una ruta incompatible con una
  extinción planificada debe rechazarse antes de simular. Si la extinción fue un
  resultado aleatorio autorizado, la ruta dependiente debe registrarse como no
  ejecutada y aplicarse REQ-EVO-72.
- **REQ-MIG-08.** Todas las migraciones de una generación deben calcularse
  simultáneamente desde la ubicación inicial de cada individuo. Un migrante solo
  puede completar una ruta en su única generación de existencia; no debe
  encadenar movimientos como A→B→C. En la generación siguiente ese individuo ya
  no existe como población activa. Solo sus descendientes pueden ser candidatos
  a las migraciones configuradas para la nueva generación.
- **REQ-MIG-09.** Después de aplicar conjuntamente las rutas migratorias y antes
  de reproducir, todos los individuos del conjunto reproductor de cada
  subpoblación deben usar la misma referencia estructural. Antes de simular, el
  sistema debe rechazar cualquier combinación de rutas que pueda incumplir esta
  regla e identificar las rutas, las subpoblaciones, los individuos o grupos y
  las referencias afectados. Las subpoblaciones basadas en referencias
  estructurales distintas pueden coexistir en la primera versión, pero deben
  permanecer reproductivamente aisladas y no intercambiar migrantes.

#### 4.3.8. Mutaciones evolutivas

- **REQ-MUT-01.** Las tasas evolutivas de SNP, inserciones, deleciones y de cada
  clase de variante estructural deben expresarse por oportunidad válida y
  generación, por separado, con valores globales y sustituciones por cromosoma
  o *scaffold* y región. Para cada clase y ámbito efectivo, después de
  segregación y recombinación y justo antes de procesar esa clase, el número de
  oportunidades debe contarse sobre todas las copias haplotípicas descendientes
  en su estado actual. La media de Poisson debe ser la tasa efectiva multiplicada
  por ese número.
- **REQ-MUT-02.** Cada mutación nueva debe aplicarse a una copia o haplotipo
  concreto ya segregado y recombinado de un individuo de la nueva generación.
  No debe modificar retrospectivamente al parental.
- **REQ-MUT-03.** Cada evento debe conservar generación, individuo, referencia,
  posición, haplotipo, tipo, origen de novo y transmisión posterior.
- **REQ-MUT-04.** El modelo de SNP debe permitir un espectro o matriz válida con
  las probabilidades de cada sustitución, incluida la relación entre
  transiciones y transversiones. El espectro solo debe usar A, C, G y T como
  bases de origen y destino y nunca debe producir `N`.
- **REQ-MUT-05.** Si no se proporciona un espectro, debe usarse un modelo
  simétrico documentado entre las tres bases alternativas posibles.
- **REQ-MUT-06.** Las probabilidades del espectro deben validarse, admitir
  sustituciones regionales y registrarse con los eventos esperados y realizados.
  Cada conjunto que deba sumar 1 debe aplicar la política general de
  normalización y error de REQ-CONF-106.
- **REQ-MUT-07.** La primera versión no debe modelar tasas de SNP dependientes de
  CpG, trinucleótidos u otros contextos de bases vecinas.
- **REQ-MUT-08.** Inserciones y deleciones deben tener tasas independientes y
  distribuciones configurables de longitud. El perfil predeterminado debe
  favorecer *indels* cortos; su distribución cuantitativa se decidirá y validará
  durante la planificación.
- **REQ-MUT-09.** Los eventos menores que el umbral efectivo deben clasificarse
  como *indels* y los que lo alcancen o superen como variantes estructurales,
  manteniendo la regla predeterminada de 50 pb.
- **REQ-MUT-10.** Una inserción puede usar una secuencia nueva generada según una
  composición configurada, una secuencia concreta, una copia de una región del
  mismo genoma o una secuencia repetida. Copiar una región preexistente debe
  clasificarse como duplicación segmentaria genérica; ninguna de estas
  operaciones debe atribuir semántica de elemento transponible. La secuencia
  nueva aleatoria solo debe contener A, C, G y T; una secuencia concreta o
  copiada puede conservar `N`.
- **REQ-MUT-11.** Las repeticiones en tándem deben formar una clase mutacional
  independiente, con tasa por locus y generación o reglas globales o regionales,
  junto con un sesgo configurable entre expansión y contracción. Cada evento
  debe cambiar exactamente una unidad completa. La pureza y las interrupciones
  opcionales se rigen por sus requisitos propios y no cambian el tamaño de este
  paso. Un locus cuyo motivo contenga `N` no es elegible ni cuenta como
  oportunidad.
- **REQ-MUT-12.** El historial, el manifiesto y la verdad deben conservar por
  clase y ámbito la tasa efectiva, el número de oportunidades válidas, la media
  de Poisson, el número sorteado, el número aceptado antes de un posible fallo,
  el número finalmente activo y sus transmisiones posteriores.
- **REQ-MUT-13.** Cada copia haplotípica actual debe aportar sus propias
  oportunidades: una región duplicada cuenta una vez por cada copia actual y una
  región eliminada no cuenta. SNP, inserciones, deleciones y cada clase
  estructural deben usar sus propios candidatos válidos. En una clase que
  necesite fuente y destino, varios extremos o un intervalo, solo el ancla, punto
  o intervalo inicial válido determina el número de oportunidades; los demás
  elementos se eligen condicionados entre destinos válidos y no multiplican el
  denominador. Cada locus de repetición actual y elegible de cada copia es una
  oportunidad.
- **REQ-MUT-14.** Las precedencias de ámbitos deben producir espacios efectivos
  disjuntos conforme a REQ-CONF-116 a REQ-CONF-121 para no contar dos veces una oportunidad situada en regiones
  solapadas. El recuento se sortea una sola vez al inicio de cada clase. Después,
  cada evento actualiza el espacio válido conforme a REQ-IND-54 a REQ-IND-57,
  sin volver a sortear el recuento por los cambios ocurridos dentro de esa clase.
- **REQ-MUT-15.** Una oportunidad solo debe contarse si es válida según todas
  las reglas de su clase. Una posición con `N` no cuenta para SNP ni para una
  operación cuyo ancla exija conocer una base concreta. Su presencia dentro de
  un intervalo no invalida una operación puramente estructural que pueda
  conservarla sin interpretarla.

#### 4.3.9. Requisitos de elementos transponibles retirados de v1

Los identificadores siguientes se conservan únicamente para mantener la
trazabilidad con revisiones anteriores. No expresan capacidades funcionales de
v1 y no deben aceptarse como campos de configuración ni producir metadatos o
salidas específicos.

- **REQ-TE-01 (retirado).** Catálogo de TE suministrado o simulado.
- **REQ-TE-02 (retirado).** FASTA externo o generado de TE.
- **REQ-TE-03 (retirado).** Inserción específica de TE en referencias o individuos.
- **REQ-TE-04 (retirado).** Propiedades específicas de una inserción TE.
- **REQ-TE-05 (retirado).** Selección de destino propia de TE.
- **REQ-TE-06 (retirado).** Validación y registro del destino TE.
- **REQ-TE-07 (retirado).** Orientación, truncamiento y sitio diana de TE.
- **REQ-TE-08 (retirado).** Secuencia fuente y final específica de TE.
- **REQ-TE-09 (retirado).** Mecanismos de copiar o cortar y pegar TE.
- **REQ-TE-10 (retirado).** Reglas entre copias donante y nueva de TE.
- **REQ-TE-11 (retirado).** Regiones y motivos diana por familia TE.
- **REQ-TE-12 (retirado).** Actualización y ausencia de destinos TE.
- **REQ-TE-13 (retirado).** Identidad y metadatos propios de copias TE.
- **REQ-TE-14 (retirado).** Representación específica de TE en verdad o VCF.

#### 4.3.10. Recombinación de la primera versión

- **REQ-REC-01.** Toda la ejecución debe usar exclusivamente una tasa uniforme
  para todo el genoma o mapas completos de recombinación, conforme a
  REQ-CONF-46 a REQ-CONF-50.
- **REQ-REC-02.** La primera versión no debe modelar interferencia entre
  entrecruzamientos. Sus posiciones deben generarse de forma independiente según
  la tasa uniforme o el mapa completo y la semilla.
- **REQ-REC-03.** La recombinación solo debe comenzar cuando todas las copias
  haplotípicas reproductivas de ambos parentales tengan el mismo estado
  estructural canónico conforme a REQ-CRU-30. V1 no debe recombinar intervalos
  colineales de copias estructuralmente diferentes ni tratar esa compatibilidad
  parcial como suficiente.
- **REQ-REC-04.** Una diferencia estructural debe invalidar al individuo o a la
  pareja como opción reproductiva completa, no solo excluir una región del
  espacio recombinante. V1 no debe generar gametos desequilibrados ni modelar
  emparejamientos complejos, fertilidad reducida o compatibilidad parcial.
- **REQ-REC-05.** Para cada cromosoma o *scaffold* compatible de ploidía par 2,
  4, 6, 8 o 10, cada meiosis debe formar la mitad de bivalentes que de copias.
  Cada bivalente debe recombinar conforme a la tasa o mapa cuando corresponda y
  aportar una copia reconstruida al gameto.
- **REQ-REC-06.** Como todas las copias de una secuencia reproductiva tienen la
  misma estructura, deben emparejarse al azar para formar bivalentes, de manera
  reproducible mediante la semilla. Los emparejamientos, los estados
  estructurales comparados y los haplotipos transmitidos deben quedar trazados.
- **REQ-REC-07.** La primera versión no debe aplicar preferencia de
  apareamiento por subgenoma, emparejamiento homeólogo preferente, multivalentes
  ni doble reducción.
- **REQ-REC-08.** Cada parental debe aportar la mitad de la ploidía al
  descendiente. Los *scaffolds* deben seguir la misma segregación. Cuando a un
  *scaffold* no le corresponda recombinación por su umbral efectivo, la copia
  elegida de cada bivalente debe transmitirse intacta. El método técnico para
  generar las posiciones se concretará por separado sin alterar estas reglas.
- **REQ-REC-09.** Sin interferencia, el número de entrecruzamientos por bivalente
  y cromosoma debe obtenerse mediante una distribución de Poisson cuya media se
  derive de su longitud genética en centimorgan o Morgan. Las posiciones deben
  seguir la tasa uniforme o el mapa completo elegido. Si la muestra es cero en
  una secuencia clasificada como cromosoma, debe aplicarse un mínimo de un
  entrecruzamiento por bivalente y meiosis.
- **REQ-REC-10.** En una secuencia clasificada como *scaffold*, el mínimo de un
  entrecruzamiento solo debe aplicarse cuando su longitud supere el umbral
  efectivo. La regla debe usar exclusivamente longitud genética en cM o longitud
  física en bases, conforme a REQ-CONF-100. Cada *scaffold* debe conservar la
  regla efectiva y si procede del valor general o de una sustitución específica.
- **REQ-REC-11.** La salida detallada de recombinación debe generarse solo para
  los individuos incluidos en muestreos o materializaciones adicionales
  solicitados expresamente. Para cada uno debe indicar los puntos de
  recombinación y el origen parental de cada segmento. Las demás generaciones
  deben conservar resúmenes, no una exportación individual de todos sus
  segmentos.
- **REQ-REC-12.** Para cada segmento de un individuo incluido en la salida de
  REQ-REC-11, el origen debe
  poder reconstruirse hasta el individuo fundador y su copia haplotípica
  concreta. El sistema debe conservar internamente durante la evolución el
  historial suficiente para producir esa salida cuando se solicite el muestreo.
- **REQ-REC-13.** Una mutación de novo sobre un segmento heredado no debe
  sustituir su origen fundador. Debe registrarse como una capa separada con su
  identidad estable, el individuo y la generación en que apareció y los demás
  datos de verdad ya exigidos.
- **REQ-REC-14.** Cuando un cambio estructural altere las coordenadas, la
  trazabilidad de un individuo muestreado debe conservar las coordenadas del
  segmento en el haplotipo actual y su correspondencia con las coordenadas de la
  copia haplotípica fundadora cuando exista. Para duplicaciones, inversiones y
  desplazamientos debe conservar también la orientación y la relación entre
  segmentos.
- **REQ-REC-15.** Cada copia producida por una duplicación debe recibir un
  identificador estable propio, aunque varias copias procedan del mismo intervalo
  fundador. Cada copia debe mantener el vínculo a ese intervalo y poder seguirse
  por separado durante la herencia, la recombinación y las mutaciones posteriores.
- **REQ-REC-16.** Una inserción sin correspondencia con un haplotipo fundador,
  sea su secuencia generada o aportada, debe recibir un identificador estable y
  vincularse al evento, individuo y generación en que apareció. Su secuencia y
  descendencia deben rastrearse desde ese origen nuevo y distinguirse
  expresamente de un origen fundador.
- **REQ-REC-17.** La trazabilidad de una deleción heredada debe conservar el
  intervalo fundador ausente y el evento, individuo y generación en que ocurrió
  la pérdida. Debe permitir distinguir una región eliminada de otra que nunca
  formó parte de ese linaje.
- **REQ-REC-18.** La primera versión no debe admitir variantes estructurales
  anidadas ni un evento estructural que modifique una estructura creada por un
  evento previo dentro de la misma copia haplotípica y su linaje. Antes de
  producir resultados, el sistema debe rechazar la configuración, identificar
  los eventos en conflicto y explicar el error; no debe simplificarla. Dos
  haplotipos distintos sí pueden contener variantes estructurales solapadas sobre
  la misma región de referencia.
- **REQ-REC-19.** Una misma copia haplotípica debe poder contener varias
  variantes estructurales no solapadas, incluidas variantes inmediatamente
  adyacentes. Cada evento debe mantener un identificador y una trazabilidad
  propios. La validación debe distinguir la adyacencia permitida del solapamiento
  o anidamiento prohibido.
- **REQ-REC-20.** Los SNP e *indels* pequeños deben poder aparecer dentro de
  segmentos duplicados, invertidos o insertados. Cada copia puede acumular
  cambios propios, asociados a su identificador estable y a sus coordenadas
  actuales, sin perder la procedencia estructural. Estos cambios no deben
  considerarse anidamiento de variantes estructurales. La primera versión debe
  rechazar todo SNP o *indel* que solape un punto de ruptura de una variante
  estructural; un *indel* que atraviese el punto también solapa. Las variantes
  pequeñas inmediatamente adyacentes deben permitirse.
- **REQ-REC-21.** La primera versión debe usar exclusivamente
  entrecruzamientos como mecanismo de recombinación. No debe modelar conversión
  génica ni interpretarla como una translocación no recíproca.
- **REQ-REC-22.** La segregación debe ser mendeliana. Dentro de cada bivalente,
  cada copia del mismo estado estructural canónico debe tener la misma probabilidad de
  transmisión, de forma reproducible mediante la semilla.
- **REQ-REC-23.** La primera versión no debe modelar distorsión de segregación ni
  impulso meiótico. Estas exclusiones no deben alterar ni confundirse con la
  selección de viabilidad aplicada antes de la reproducción.
- **REQ-REC-24.** Los SNP e *indels* pequeños deben poder solaparse dentro de una
  misma copia haplotípica. Cuando sean explícitos, la configuración debe indicar
  su orden y el sistema debe aplicarlos secuencialmente. Las coordenadas de cada
  evento deben interpretarse sobre el estado del haplotipo inmediatamente
  anterior a aplicarlo.
- **REQ-REC-25.** La verdad genotípica actual y las salidas deben derivarse de la
  secuencia haplotípica final. El historial debe marcar cada evento anterior
  como activo, modificado o eliminado según el efecto que conserve después de
  aplicar los eventos posteriores. Debe mantener la correspondencia con la
  referencia original cuando exista y usar identificadores de segmento para las
  secuencias introducidas por inserciones o duplicaciones.
- **REQ-REC-26.** Una variante anterior eliminada por completo no debe aparecer
  en la verdad actual ni en el VCF. En configuración directa, un SNP oculto por
  una deleción no debe emitirse como variante actual. La prohibición de
  REQ-REC-20 para SNP o *indels* que solapen o atraviesen un punto de ruptura
  estructural sigue vigente.
- **REQ-REC-27.** Antes de producir salidas, el sistema debe validar los eventos
  explícitos en su orden. Si uno apunta a una base o segmento eliminado por un
  evento anterior, la configuración es inválida y debe detenerse con un error
  que identifique el evento y el objetivo ausente. No debe ignorarlo ni
  recolocarlo.
- **REQ-REC-28.** Las variantes pequeñas situadas en haplotipos distintos deben
  resolverse de forma independiente. Sus alelos finales pueden coexistir como
  ALT distintos del mismo registro VCF multialélico, y `GT` debe conservar su
  fase y dosis.
- **REQ-REC-29.** Cuando varios eventos pequeños solapados de un mismo haplotipo
  produzcan un único alelo final, el VCF debe representarlo como una sola
  variante o ALT compleja normalizada. El historial estructurado debe conservar
  la cadena ordenada de eventos y el estado activo, modificado o eliminado de
  cada uno.

La validación funcional del grafo queda confirmada. Solo queda aplazada la
sintaxis con la que se representarán técnicamente el grafo de cruces, los
parentales expresos y las combinaciones de condiciones. Las plantillas iniciales
ya están delimitadas y no restringen los cruces personalizados.

### 4.4. Datos por muestra

La referencia de mapeo es la referencia respecto a la que se registran los
alineamientos de una muestra en su BAM o CRAM. Puede ser distinta de la
referencia cuya estructura corresponde a la muestra.

La cabecera es la parte del archivo que contiene metadatos, es decir,
información que describe el propio archivo y su contexto. En los requisitos
siguientes, la cabecera y los metadatos deben ajustarse al estándar del formato,
aunque los campos y las versiones concretas todavía no se han decidido.

Una lectura corta representa un fragmento relativamente breve de DNA. En modo
de extremo único (*single-end*) se observa un extremo; en pares de extremos
(*paired-end*) se observan ambos extremos del mismo fragmento. Illumina es el
ejemplo principal de lecturas cortas admitidas en la primera versión. Las
lecturas largas, incluido PacBio HiFi, quedan aplazadas en DTF-049.

F4 sigue este orden normativo: calcula las parejas de cobertura, **abre una
familia de amplificación cuando la preparación es amplificada y elige su
molécula original**, sortea el fragmento biológico —que con preparación sin PCR
es uno por pareja y con preparación amplificada es el mismo para toda la
familia—, forma una quimera cuando corresponda, **aplica el tartamudeo cuando
corresponda**, realiza calidad y errores de R1/R2, aplica contaminación
biológica y finalmente demultiplexa. Cuando una molécula sea
quimérica, el tartamudeo se aplica a la molécula quimérica **ya formada**:
antes de la quimera rompería su comparación byte a byte del prefijo contra la
copia haplotípica (decisión S-13).
El demultiplexado puede transferir una pareja ya contaminante. El manifiesto conserva solo estadísticas agregadas de
procedencia, nunca un registro por lectura ni pareja. El modo directo de
alineamientos sintéticos queda aplazado en DTF-051.
En este documento, la mención confirmada «minimap» se interpreta como minimap2.
Un *preset* es un grupo de opciones predeterminadas del mapeador ajustadas a un
tipo de lecturas.

La puntuación de calidad de una base expresa, en una escala probabilística, la
confianza en que la base observada sea correcta. Una puntuación menor corresponde
a una probabilidad mayor de error.

- **REQ-DAT-01.** Cuando la salida BAM o CRAM esté activa, el sistema debe
  generarla para las muestras incluidas. Debe usar CRAM de forma predeterminada,
  BAM cuando se seleccione esta alternativa y omitirla solo cuando se haya
  desactivado expresamente.
- **REQ-DAT-02.** Los BAM o CRAM de una muestra deben poder generarse mapeados
  contra cada referencia de mapeo seleccionada entre las disponibles.
- **REQ-DAT-03.** La referencia de mapeo debe poder ser una referencia
  estructural distinta de la que corresponde a la muestra.
- **REQ-DAT-04.** Cada BAM o CRAM debe incluir en su propia cabecera o metadatos
  estándar la información necesaria para identificar sin ambigüedad la
  referencia de mapeo, la muestra, el evento, la biblioteca, la tanda y
  cada grupo de lectura, directamente o mediante sus relaciones documentadas.
- **REQ-DAT-05.** El sistema debe permitir introducir errores, contaminación,
  cobertura baja o cero, mala calidad de mapeo y otras degradaciones en los
  datos de lectura o alineamiento según el modo utilizado.
- **REQ-DAT-06.** Cuando estén activos BAM o CRAM, el sistema debe generar un
  conjunto independiente para cada referencia de mapeo seleccionada.
- **REQ-DAT-07.** Si se seleccionan varias referencias de mapeo, todos los
  conjuntos deben contener las mismas muestras.
- **REQ-DAT-08.** Cuando un muestreo evolutivo solicite BAM o CRAM, sus
  individuos deben convertirse en muestras y seguir las mismas referencias de
  mapeo seleccionadas y las mismas reglas de conjuntos independientes que las
  demás muestras. Todos los conjuntos de ese muestreo deben contener los mismos
  individuos muestreados.
- **REQ-DAT-09.** Cada BAM o CRAM y sus metadatos deben usar el identificador
  estable del individuo del que procede la muestra.
- **REQ-DAT-10.** Cuando una población intermedia de cruces solicite BAM o CRAM,
  todos sus individuos deben convertirse en muestras y seguir las referencias
  de mapeo seleccionadas y las reglas de conjuntos independientes. Todos los
  conjuntos de esa población deben contener los mismos individuos.
- **REQ-DAT-11.** Los BAM o CRAM deben reflejar la secuencia realizada de las
  repeticiones en tándem de cada muestra, incluidas sus diferencias respecto a la
  referencia de mapeo.
- **REQ-DAT-12.** F4 debe simular exclusivamente lecturas cortas Illumina
  *paired-end*. Debe permitir configurar longitud, cobertura, errores y calidad,
  y usa orientación `FR`: R1 procede del extremo izquierdo en orientación directa
  y R2 del derecho como complemento inverso, ambas hacia el interior del inserto.
  La distribución de tamaños de inserto pertenece al perfil efectivo.
  Si los dos mates cubren una región común, ambos se emiten completos e
  independientes; F4 no los fusiona ni elimina su solapamiento.
- **REQ-DAT-13.** El sistema debe rechazar en esta versión una solicitud de
  lecturas largas PacBio HiFi e indicar DTF-049 como destino de la ampliación.
- **REQ-DAT-14.** F4 ofrece exclusivamente el perfil predeterminado validado
  Illumina *paired-end* y sus ajustes permitidos. Illumina *single-end* queda
  aplazado en DTF-057; no se selecciona ni se infiere un perfil SE alternativo.
- **REQ-DAT-15.** En el modo realista, las lecturas deben generarse desde los
  haplotipos faseados de cada individuo y usar las decisiones aleatorias
  reproducibles de la ejecución. Cada decisión se deriva de un ámbito RNG local
  identificado por el evento y las identidades estables pertinentes; no puede
  depender del orden físico, de un hilo ni de un flujo RNG compartido.
- **REQ-DAT-16.** Cada FASTQ, BAM o CRAM debe poder relacionarse con la
  tecnología, el perfil y los parámetros efectivos con los que se generaron sus
  lecturas o alineamientos.
- **REQ-DAT-17.** En el modo realista, el sistema debe guardar como salida los
  FASTQ finales después de formar el fragmento, la quimera opcional, **el
  tartamudeo opcional** y sus calidades/errores, y de aplicar después
  contaminación biológica y errores de demultiplexado. Una reasignación puede afectar a una pareja ya contaminante.
  F4 no genera BAM ni CRAM; fases posteriores podrán usar esas mismas lecturas.
  No debe reconstruir esos FASTQ a partir de los archivos de alineamiento.
  En F4, cada pareja final se publica como
  `outputs/fastq/<event_id>/<individual_id>_R1.fastq.gz` y
  `outputs/fastq/<event_id>/<individual_id>_R2.fastq.gz`: gzip en el perfil BGZF
  v1, con DEFLATE nivel 6, bloques fijos y `MTIME = 0`. Sus tamaños y SHA-256 se
  calculan sobre los bytes comprimidos finales; la comprobación de formato, IDs,
  secuencias y calidades relee por flujo ambos ficheros descomprimidos antes de
  la publicación atómica. Esta fijación solo hace repetibles los bytes bajo el
  mismo simulador, lock y plataforma admitida; no amplía la garantía general de
  identidad binaria de REQ-REP-23/DTC-038.
- **REQ-DAT-18.** Los FASTQ del modo realista deben conservar la secuencia, la
  calidad, el identificador de cada lectura y su emparejamiento cuando exista.
  El sistema debe conservar los mismos identificadores y pares al mapearlos y no
  debe descartar las lecturas no mapeadas que produzca el mapeador. Cada lectura
  *single-end* o larga, y cada pareja *paired-end* considerada como una unidad,
  debe tener una identidad técnica única dentro del evento.
- **REQ-DAT-19.** El sistema debe rechazar en esta versión el modo directo de
  BAM o CRAM sintéticos e indicar DTF-051 como destino de la ampliación.
- **REQ-DAT-20.** Los FASTQ, BAM y CRAM del modo realista deben cumplir los
  estándares de sus formatos y la versión oficial que se elija durante la
  planificación. Todo BAM o CRAM que se incorpore desde F6.6 debe proceder de
  un FASTQ final.
- **REQ-DAT-21.** Cada evento con alineamientos debe usar exactamente un mapeador. Si
  la configuración no elige otro compatible, debe usar minimap2.
- **REQ-DAT-22.** Si un evento selecciona varias referencias de mapeo, debe
  aplicar el mismo mapeador y los mismos FASTQ a cada referencia y producir
  conjuntos independientes. El mapeador puede ser distinto entre eventos, pero
  cada evento debe generar sus FASTQ propios y no reutilizarlos para comparar
  mapeadores.
- **REQ-DAT-23.** Cuando se use minimap2, el perfil de lecturas debe seleccionar
  automáticamente el *preset* y los parámetros predeterminados apropiados para
  lecturas cortas tipo Illumina. Las sustituciones
  de parámetros deben prevalecer, generar una advertencia y validarse para
  detectar opciones desconocidas o incompatibles cuando sea posible.
- **REQ-DAT-24.** En F4, la cobertura realizada debe ser estocástica y
  aproximarse a la única cobertura media objetivo del evento durante el muestreo
  WGS básico, antes de sesgos y artefactos. En el
  modo realista debe aplicarse al generar las lecturas. Las regiones se interpretan en la
  referencia estructural del individuo. No debe forzarse una profundidad exacta
  en cada base. La cobertura final del FASTQ y la cobertura alineada observada
  contra cada referencia deben medirse después y no constituyen nuevos objetivos.
  Cada fragmento PE se elige directamente entre los inicios que permiten alojar
  el inserto completo en el mismo cromosoma o *scaffold*; no se recorta ni se
  reintenta un extremo inválido.
- **REQ-DAT-25.** En el modo realista, las lecturas contaminantes de todas las
  fuentes biológicas configuradas deben sustituir lecturas propias de la muestra
  antes del demultiplexado. Para cada receptora, las parejas propias retiradas se
  eligen uniformemente y sin reemplazo. La pareja incorporada recibe un
  identificador técnico nuevo de la biblioteca receptora, pero conserva la
  secuencia y calidades ya realizadas para el donante; no vuelve a sortear error
  ni calidad. El mapeo queda aplazado
  en DTF-055; un mapeador posterior debe procesar el resultado completo contra
  cada referencia seleccionada.
- **REQ-DAT-26.** Durante la generación, el sistema puede usar la identidad de
  las parejas contaminantes y de origen para aplicar la sustitución correcta,
  pero no debe conservarla ni publicarla una vez obtenido el FASTQ final. El
  manifiesto informa solo los aportes agregados por donante y receptora conforme
  a REQ-DAT-34–36.
- **REQ-DAT-27.** Cuando se contabilice la contaminación realizada en datos
  *paired-end*, cada unidad debe incorporar juntos los dos
  *mates* de la misma fuente y conservar nombres, indicadores del formato,
  orientación y relación de pareja coherentes. Esta operación no debe crear
  pares huérfanos.
- **REQ-DAT-28.** F4 debe rechazar los FASTQ externos como fuente de
  contaminación e indicar DTF-052. La validación, copia y submuestreo de esas
  entradas pertenecen a la ampliación posterior y no deben crear artefactos ni
  directorios de resultados en este hito.
- **REQ-DAT-29.** El sistema debe aplicar y registrar por separado la
  contaminación biológica y la técnica. La contaminación técnica debe ocurrir
  entre las muestras y bibliotecas procesadas conjuntamente en la única tanda
  del evento.
- **REQ-DAT-30.** La contaminación técnica debe poder producir dos resultados:
  parejas completas transferidas de una muestra a otra, que desaparecen de la
  donante sin duplicarse, y parejas que quedan sin asignar o son filtradas. Los
  recuentos realizados deben ser reproducibles.
- **REQ-DAT-31.** El uso obligatorio de UDI debe permitir reconocer
  combinaciones de índices inesperadas y simular su filtrado defensivo durante
  el demultiplexado. No debe asumirse que los UDI impiden físicamente el *index
  hopping*.
- **REQ-DAT-32.** El sistema debe simular directamente el efecto final del
  demultiplexado sobre cada muestra: debe mover una pareja afectada a otra
  muestra, o descartarla o dejarla sin asignar según el esquema de índices. Solo
  conserva recuentos agregados por mecanismo, origen/destino cuando corresponda
  y causa.
- **REQ-DAT-33.** En el modo realista, el sistema debe conservar un único FASTQ
  final, o una pareja de FASTQ para datos *paired-end*, por individuo y evento.
  Este archivo corresponde a la única biblioteca de ese individuo y a la única
  tanda del evento. No debe guardar además una copia limpia anterior a la
  contaminación o a los errores de demultiplexado.
- **REQ-DAT-34.** Por cada FASTQ final, el manifiesto o resumen de evento debe
  conservar estadísticas agregadas de procedencia: semilla, perfil efectivo,
  cobertura objetivo/real, contaminación objetivo/real y aportes por donante,
  quimeras, duplicados y descartes por causa. El perfil efectivo incluye los
  desplazamientos de calidad y escalas de error de R1 y R2, incluso cuando usan
  sus valores neutros predeterminados.
- **REQ-DAT-35.** F4 no debe generar un fichero de procedencia ni identificar el
  origen de cada lectura o pareja. El resumen no duplica secuencias, calidades ni
  identificadores técnicos individuales.
- **REQ-DAT-36.** Las lecturas contaminantes, transferidas, descartadas o sin
  asignar se informan exclusivamente como recuentos agregados por receptora,
  donante cuando corresponda y causa; no se enumeran identificadores.
- **REQ-DAT-37.** El sistema debe aplicar el perfil de errores efectivo de la
  tecnología y su versión al generar las lecturas. Debe conservar el perfil
  predeterminado y los ajustes globales por mate realmente aplicados. En el
  perfil inicial, cuando ocurre un error, la base observada se
  elige uniformemente entre las otras tres bases A/C/G/T. Una matriz empírica de
  sustituciones queda aplazada en DTF-053. En v1, el modelo de error no debe
  resolver una `N` de la plantilla ni generar nuevas `N` como error o llamada
  ausente. Para longitudes inferiores a 150 pb usa el prefijo del recurso propio
  `resources/f4/gps-hiseqx-pcrfree-pe150-v1.json`, SHA-256
  `3d8878ab920237dae03705276a26dbb0823941830d531374d35aa1c540f6deea`; no
  extrapola ciclos por encima de 150 pb. Es una aproximación sintética explícita
  y ART `HSXn` solo una referencia comparativa externa, sin incorporar ni
  redistribuir sus tablas. Si se configura un
  desplazamiento de calidad o una escala de error, se aplica primero el
  desplazamiento a la calidad del perfil, se deriva su probabilidad de error y
  se aplica después la escala; una combinación que produzca una probabilidad
  fuera del intervalo válido se rechaza, sin recorte silencioso.
- **REQ-DAT-38.** Las puntuaciones de calidad por base del FASTQ deben generarse
  de forma coherente con el modelo de errores efectivo: una base de menor
  calidad debe tener mayor probabilidad de ser errónea conforme a la
  interpretación probabilística de la puntuación. R1 y R2 derivan la calidad
  de forma determinista de sus curvas respectivas y sortean el error de forma
  independiente, incluso en posiciones
  del inserto que ambas cubren. Tras cualquier ajuste configurado, la
  probabilidad final determina tanto el sorteo de error como la calidad FASTQ
  final; no se emite una calidad del perfil original incompatible con el error
  efectivamente simulado. F4 codifica FASTQ Sanger (`Phred+33`): redondea la
  calidad final al entero más próximo y exige que esté entre 0 y 93. Un ajuste
  que produzca una calidad fuera de ese intervalo se rechaza antes de generar,
  sin saturarla silenciosamente. La `N` de plantilla sigue la excepción de
  REQ-DAT-72 y usa Phred 0.
- **REQ-DAT-39.** Cuando el modelo de la tecnología contemple dependencias de la
  posición dentro de la lectura o del contexto de bases, los errores y las
  puntuaciones de calidad deben reflejar conjuntamente esos patrones.
- **REQ-DAT-40.** El mapeo, cuando se implemente fuera de F4 en DTF-055, debe
  propagar correctamente a BAM o CRAM las puntuaciones de calidad del FASTQ
  final. F4 no conserva diferencias ni procedencia por lectura o pareja: los
  errores, descartes y reasignaciones se describen únicamente mediante los
  recuentos agregados exigidos por REQ-DAT-34–36.
- **REQ-DAT-41 (retirado).** Estimación de perfiles WGS desde un FASTQ real y su
  referencia; capacidad aplazada fuera de v1.
- **REQ-DAT-42 (retirado).** Separación automática de errores de secuenciación,
  variantes reales, regiones ambiguas y errores de mapeo durante la calibración;
  capacidad aplazada fuera de v1.
- **REQ-DAT-43 (retirado).** Conversión de un perfil empírico estimado en perfil
  efectivo; capacidad aplazada fuera de v1.
- **REQ-DAT-44 (retirado).** Generación de un fichero estructurado de perfil
  empírico; artefacto excluido de v1.
- **REQ-DAT-45 (retirado).** Reutilización de un perfil empírico sin sus FASTQ
  originales; capacidad aplazada fuera de v1.
- **REQ-DAT-46.** Con `pcr_free`, F4 no genera duplicados. Con `pcr`, genera
  duplicados de PCR como parejas de una misma **familia de amplificación**,
  antes de calidad y errores. La tasa óptica es cero en los dos casos.
- **REQ-DAT-47.** Una pareja duplicada es una pareja **completa**, con identidad
  técnica propia, el mismo fragmento que su familia y errores, calidades,
  quimera y contaminación propios.
- **REQ-DAT-48.** La procedencia individual de duplicados queda aplazada en
  DTF-056.
- **REQ-DAT-49.** El marcado de duplicados en BAM o CRAM queda aplazado en
  DTF-055 y DTF-056.
- **REQ-DAT-50.** F4 no añade restos de adaptador: el perfil inicial no contiene
  insertos menores que la longitud de lectura y rechaza su activación. La
  generación derivada de fragmentos cortos queda en DTF-054.
- **REQ-DAT-51.** La identificación de intervalos de adaptador por lectura queda
  aplazada en DTF-054; F4 solo informa recuento cero en su resumen agregado.
- **REQ-DAT-52.** Con `pcr`, la probabilidad de que un fragmento llegue a
  originar una familia se multiplica por `((1 + e·g(GC)) / (1 + e))^c`, donde
  `g` es la eficiencia relativa de la curva en la fracción de GC del fragmento,
  `e` la eficiencia por ciclo y `c` los ciclos; con `pcr_free`, toda pareja
  elegible conserva la probabilidad del muestreo WGS básico.
- **REQ-DAT-53.** La cobertura objetivo **no se corrige** por composición. El
  manifiesto registra la cobertura básica, la de **moléculas distintas** y la
  final.
- **REQ-DAT-81.** Con `pcr`, las `N` parejas de una biblioteca se organizan en
  **familias de amplificación** consecutivas por ordinal de plantilla. Cada
  familia sortea una molécula original, un número de copias tras los ciclos
  explícitos **sesgado por tamaño** y un tamaño de familia de una Poisson
  condicionada a uno y **pinzada** en el máximo declarado. La molécula original
  se acepta con probabilidad igual a su factor de composición, con un número
  máximo de intentos; agotado el tope, se acepta el último intento y **se
  cuenta**. El muestreador conserva su contrato externo: sigue produciendo
  exactamente `N` parejas con ordinales `0..N-1`.
- **REQ-DAT-82.** Con `pcr` y loci de repetición declarados, el tartamudeo es
  además **heredable por linaje**: cada pareja de una familia de amplificación
  hereda de un progenitor de su familia los resbalones anteriores a su ciclo de
  divergencia y sortea los posteriores, según la genealogía mínima que DTC-092
  declara como aproximación y que rige a través de DTC-093. Vive solo en las
  moléculas que se secuencian: no cambia la verdad del individuo. Ver
  REQ-CONF-138.
- **REQ-DAT-83.** Ningún parámetro de amplificación altera el estado genotípico,
  la verdad publicada ni el VCF de verdad. Dos ejecuciones idénticas salvo en la
  preparación o en sus parámetros publican verdad, VCF y manifiestos de verdad
  byte a byte iguales.
- **REQ-DAT-84.** Con `pcr_free`, todos los artefactos publicados son byte a
  byte iguales a los de una ejecución equivalente anterior a la existencia de la
  preparación amplificada. Con `pcr` y todos sus parámetros neutros —**fracción
  de duplicados cero** y curva neutra—, los FASTQ finales son byte a byte
  iguales a los de `pcr_free` y solo difieren los campos declarativos del
  manifiesto y de la configuración efectiva.
- **REQ-DAT-85.** Toda decisión de amplificación se deriva de un ámbito propio
  del catálogo técnico, indexado por evento, biblioteca, **ordinal de familia**
  y, cuando corresponda, número de intento; nunca por posición, por orden físico
  ni por el número de bibliotecas de la tanda.
- **REQ-DAT-54.** En F4, las lecturas de regiones de baja mapeabilidad deben
  generarse desde sus posiciones y haplotipos verdaderos, sin publicar esa
  procedencia por lectura. El mapeo y sus alineamientos observados quedan
  aplazados en DTF-055.
- **REQ-DAT-55.** La MAPQ y cualquier evaluación de baja mapeabilidad quedan
  aplazadas en DTF-055; cuando exista mapeo, el sistema no debe sobrescribir la
  MAPQ producida por el mapeador.
- **REQ-DAT-56.** F4 no conserva posición ni haplotipo de origen por lectura.
  La futura evaluación de ambigüedad y mapeos en posiciones incorrectas se
  definirá en DTF-055 sin publicar una verdad técnica individual persistente.
- **REQ-DAT-57.** La clasificación sintética de lecturas para el modo directo
  queda aplazada en DTF-051.
- **REQ-DAT-58.** Los campos de registros sintéticos directos quedan aplazados
  en DTF-051.
- **REQ-DAT-59.** La procedencia específica de categorías de alineamiento
  directo queda aplazada en DTF-051.
- **REQ-DAT-60.** Durante la generación, una quimera debe conservar
  transitoriamente los dos fragmentos, sus coordenadas, orientaciones y punto
  de unión para construir la pareja. F4 no publica ni conserva procedencia por
  lectura; informa solo la tasa efectiva y el recuento agregado de quimeras.
- **REQ-DAT-61.** En F4, las parejas quiméricas se incluyen en el FASTQ final.
  BAM, CRAM y el mapeo de sus alineamientos quedan aplazados en DTF-055.
- **REQ-DAT-62.** Los alineamientos sintéticos y el mapeo real de quimeras quedan
  aplazados en DTF-051 y DTF-055, respectivamente.
- **REQ-DAT-63.** Todos los fragmentos de una lectura quimérica deben proceder
  del mismo individuo y de la misma biblioteca. Los intercambios entre muestras
  no deben representarse como quimeras, sino mediante los modelos de
  contaminación o errores de demultiplexado.
- **REQ-DAT-64.** Dentro del mismo individuo y biblioteca, una lectura quimérica
  une exactamente dos segmentos no contiguos. El primero es un prefijo de la
  plantilla y el segundo un intervalo elegido uniformemente entre los que no
  solapan ni tocan ese prefijo cuando comparten copia; sus longitudes suman el
  inserto y se unen en un único punto interno. Sus fuentes pueden pertenecer a
  cromosomas, *scaffolds*, haplotipos o copias diferentes; se leen en
  orientación directa antes de aplicar la disposición PE habitual. Sus datos de
  origen son transitorios y no forman una salida de F4.
- **REQ-DAT-65.** Las anomalías *paired-end* observables mediante alineamiento
  —orientación anómala, tamaño de inserto observado inesperado o mate no
  alineado— quedan aplazadas en DTF-055. F4 solo emite parejas normales según
  su orientación e inserto efectivos, salvo la quimera definida en REQ-DAT-60–64.
- **REQ-DAT-66.** La generación y validación de estados PE observados por un
  mapeador quedan aplazadas en DTF-055.
- **REQ-DAT-67.** Las parejas sintéticas directas quedan aplazadas en DTF-051;
  no sustituyen el modelo de anomalías PE reservado en DTF-055.
- **REQ-DAT-68.** Una instancia de lectura debe ser una observación concreta
  presente en una biblioteca. Su identificador técnico debe ser único dentro de
  su evento. La cabecera FASTQ es exactamente
  `@GPS:<event_id>:<library_id>:<technical_pair_id> <mate>:N:0:<index>`.
  Los dos miembros de una pareja comparten el prefijo hasta el espacio y usan
  `1` o `2` como `<mate>`. `GPS` declara datos simulados; no se simulan campos
  de instrumento, carril, *tile*, coordenadas, BCL ni control de calidad. En F4,
  `<index>` es siempre el UDI literal `i7+i5`, con ambos componentes de ocho
  bases `ACGT` en orientación de secuenciación; el marcador `0` no es válido.
  Ese nombre de pareja no debe identificar otra pareja del mismo evento.
- **REQ-DAT-69.** La contaminación biológica debe crear en la receptora una
  instancia nueva con identificador técnico nuevo de esa biblioteca y conservar
  la original en la donante. Una misma unidad de
  origen no debe copiarse dos veces dentro de una misma biblioteca receptora;
  la copia conserva secuencia y calidades realizadas y no consume sorteos de
  error o calidad adicionales. La misma unidad de origen puede originar una
  instancia en otra receptora compatible. Una duplicación
  adicional dentro de la receptora solo debe aparecer mediante un mecanismo de
  duplicación configurado. El manifiesto informa los recuentos agregados, no los
  identificadores ni vínculos individuales.
- **REQ-DAT-70.** Una reasignación técnica por demultiplexado debe transferir el
  contenido de la misma pareja: debe retirarla de la donante e incorporarla a la
  receptora sin duplicarla. En la biblioteca final recibe un identificador
  técnico local nuevo; no se publica el identificador previo. El manifiesto
  distingue ambos mecanismos mediante sus recuentos agregados.
- **REQ-DAT-71.** El sistema debe validar antes de combinar FASTQ o producir el
  BAM o CRAM final que no existan colisiones de identificadores técnicos dentro
  del evento. Una colisión debe ser un error; no debe resolverse renombrando una
  lectura sin actualizar de forma atómica FASTQ, BAM o CRAM cuando exista mapeo
  y manifiesto.
- **REQ-DAT-72.** Las regiones que contienen `N` deben seguir siendo elegibles
  para el muestreo WGS. Cada `N` de la plantilla incluida en una lectura debe
  aparecer como `N` en FASTQ con calidad Phred 0 y propagarse sin sustitución al
  BAM o CRAM correspondiente.
- **REQ-DAT-73.** La verdad de lecturas y los informes deben permitir comprobar
  que ninguna `N` de plantilla se resolvió silenciosamente y que el modelo de
  error no creó nuevas `N`. Deben registrar el número o la proporción de `N` en
  las lecturas por biblioteca y ámbito pertinente.

- **REQ-DAT-74.** F4 debe poder aplicar tartamudeo a las repeticiones en tándem
  **declaradas**. El tartamudeo cambia el número de unidades del tracto
  contenido en una molécula, en unidades completas del motivo, y no modifica en
  ningún caso el estado genotípico del individuo, la verdad publicada ni el VCF
  de verdad. F4 no detecta tractos no declarados: una región repetitiva que no
  corresponda a un locus de repetición en tándem configurado no produce
  tartamudeo.

- **REQ-DAT-75.** El tartamudeo es una **propiedad de la molécula, no de la
  lectura**. Para cada molécula y cada tracto declarado contenido en ella, el
  sistema debe tomar una única decisión y aplicarla a la molécula completa antes
  de volver a formar sus dos lecturas. Cuando las dos lecturas de una pareja
  cubran el mismo tracto, deben mostrar **el mismo** número de unidades. El
  sistema no debe aplicar decisiones independientes a R1 y a R2.

- **REQ-DAT-76.** El orden normativo de F4 pasa a ser: calcular las parejas de
  cobertura, **abrir una familia de amplificación y elegir su molécula original
  cuando la preparación sea amplificada**, sortear el fragmento biológico,
  formar una quimera cuando corresponda, **aplicar el tartamudeo cuando
  corresponda**, realizar calidad y errores de R1/R2, aplicar contaminación
  biológica y demultiplexar. Cuando una molécula sea quimérica, el tartamudeo se
  aplica a la molécula quimérica ya formada. La quimera se sigue decidiendo
  **por pareja** y sobre la molécula sin modificar, también dentro de una
  familia, de modo que su comparación byte a byte se conserva intacta.

- **REQ-DAT-77.** La decisión de tartamudeo debe ser reproducible y derivarse de
  un ámbito de semilla propio, identificado por el evento, la biblioteca, la
  plantilla y el **identificador del locus** —nunca por la posición del tracto
  dentro de la molécula—, y nunca del orden físico de generación ni de un flujo
  aleatorio compartido. Debe constar de dos decisiones: si la molécula
  tartamudea y, en caso afirmativo, cuántas unidades gana o pierde. La
  probabilidad de resbalón **por ciclo** debe depender linealmente de la
  **tirada ininterrumpida más larga** del motivo contenida en la molécula, con
  desempate por la izquierda, y de la **longitud del motivo**; no del número
  total de unidades del tracto (decisión S-07). La elección entre expansión y
  contracción debe ser configurable. Los pasos que no dejarían al menos una
  unidad completa en la tirada, o que dejarían la molécula más corta que la
  longitud de lectura, deben excluirse **antes** de sortear; el sistema no debe
  reintentar. Si ningún paso es viable, la molécula no tartamudea y no consume
  ninguna decisión aleatoria.

- **REQ-DAT-78.** Cuando una molécula gana o pierde unidades, **su longitud
  cambia** en el número de unidades multiplicado por la longitud del motivo, y
  con ella el tamaño de inserto observado de la pareja. El sistema no debe
  compensar ese cambio materializando secuencia flanqueante adicional ni
  recortando la molécula para conservar la longitud sorteada, ni descartar la
  molécula. Las dos lecturas conservan la longitud del perfil.

- **REQ-DAT-79.** Una molécula que contiene solo parte de un tracto puede
  tartamudear si contiene al menos una tirada ininterrumpida completa del
  motivo; sin ninguna copia completa no tartamudea y no consume ninguna decisión
  aleatoria. Una lectura que cubre parcialmente el tracto, o que lo toca por un
  extremo, muestra la parte del tracto ya modificado que le corresponda: no se
  aplica ninguna corrección por lectura.

- **REQ-DAT-80.** El tartamudeo **no altera la verdad**. Dos ejecuciones
  idénticas salvo en la tasa de tartamudeo deben publicar **la verdad y el VCF
  de verdad** iguales, salvo por el identificador de ejecución, que cambia por
  contrato al cambiar los bytes del documento de configuración. Lo que sí
  difiere legítimamente, y conviene enumerarlo en vez de decir «únicamente»:
  los **FASTQ finales**; los **recuentos técnicos agregados** del manifiesto de
  evento; la **configuración efectiva**, que publica la tasa declarada; y el
  **manifiesto general**, que resume las huellas de todo lo anterior. *(La
  primera redacción de este requisito hablaba de «los manifiestos de verdad»,
  que no nombra ningún artefacto que el sistema publique, y afirmaba un
  «únicamente» que es falso. Corregido el 24/09/2026.)* La identidad **byte a byte** con
  una ejecución anterior a la existencia del tartamudeo vale para los escenarios
  **que no declaran loci de repetición**: declarar un locus sube de versión el
  documento general y, con él, la configuración efectiva y el manifiesto
  general, de modo que exigir su identidad sería pedir lo imposible
  (contradicción C-1). La verdad y el VCF sí deben ser idénticos también con un
  locus declarado cuyo único alelo sea el de la referencia.

- **REQ-CONF-131.** La configuración del evento técnico debe permitir activar el
  tartamudeo y definir, **por longitud de motivo**, la probabilidad de resbalón;
  el coeficiente de la tirada; y los **pesos relativos** de los pasos admitidos,
  expresados en unidades enteras. Debe permitir **sustituciones por locus** de la
  tasa, y una sustitución que nombre un locus no declarado debe rechazarse. La
  **estructura** del paso no se configura: la fija el algoritmo. Los pesos son
  **obligatorios y sin valor por omisión** cuando el tartamudeo está activo,
  porque la fuente publica el método de ajuste pero no los valores; el
  coeficiente de la tirada arranca en cero y se registra como no calibrado.

- **REQ-CONF-132.** El tartamudeo de base debe estar **desactivado de forma
  predeterminada** mediante un **interruptor explícito** del evento técnico:
  declarar un microsatélite, o activar su detección, **no** lo activa. Quien
  quiera tartamudeo tiene que encenderlo y aportar sus parámetros. Encendido,
  alcanza también a los loci **detectados** (REQ-REF-38) con las tasas
  calibradas por longitud de motivo, sin necesidad de declararlos uno a uno. Una
  configuración que seleccione un modelo distinto del admitido, un paso
  expresado en bases en vez de unidades, un paso ajeno a la estructura o un
  parámetro fuera de su dominio debe rechazarse antes de simular, identificando
  el parámetro y el valor.

> **Decisión del responsable, 24/09/2026 — activación del tartamudeo de base.**
> «Si el usuario mete el microsatélite, tiene que encender el tartamudeo y
> aportar los parámetros.» Queda así fijado el **interruptor explícito**, y
> **descartada** la redacción que la sección 11 del plan de microsatélites y
> amplificación proponía, según la cual el tartamudeo de base se activaría al
> declarar loci.
>
> Se conserva el razonamiento que llevó a plantearla, porque es la
> justificación de la decisión:
>
> - Con la activación implícita **no habría forma de expresar «este locus, sin
>   tartamudeo»**, y el propio plan exige una prueba que lo compruebe: el paso
>   F4.8.1.1 pide que un locus con tirada mínima 1 **se admita cuando no hay
>   tartamudeo** y se rechace cuando lo hay. Sin ella desaparecería la única
>   comprobación que distingue una guarda que mira las dos configuraciones de
>   una que mira solo el locus.
> - Los pesos de los pasos son obligatorios con el tartamudeo activo. Con la
>   activación implícita, **todo escenario que declarara un microsatélite
>   quedaría obligado a declarar cuatro pesos que nadie ha calibrado**,
>   incluidos los de la entrega anterior, que hoy no los declaran.

- **REQ-CONF-133.** El tartamudeo de base no constituye una preparación de
  biblioteca amplificada: **no introduce duplicados de PCR ni sesgos de
  amplificación**, y **no cambia la preparación registrada**, que sigue siendo
  la que el evento declare. El deslizamiento que este requisito describe ocurre
  en la amplificación en puente sobre la celda de flujo y en la secuenciación
  por síntesis, que existen en los dos perfiles. La preparación amplificada
  existe desde F4.9 y se declara aparte (REQ-CONF-88 y REQ-CONF-134); su
  **tartamudeo heredable por linaje** existe desde el 26/09/2026 (REQ-DAT-82), y
  la combinación de preparación amplificada con loci de repetición declarados
  exige el tartamudeo de base activo (REQ-CONF-138).

- **REQ-WGS-01.** En F4, el evento debe declarar exactamente una cobertura media
  objetivo común. Un objetivo por número de lecturas o parejas, la ausencia de
  cobertura o más de un objetivo deben ser errores previos a la generación.
- **REQ-WGS-02.** Fuera de F4, si una fase posterior admite un objetivo por
  número, en datos *paired-end* debe expresarlo en parejas completas. En datos
  *single-end* o de lecturas largas debe expresarlo en lecturas individuales.
  F4 rechaza ese objetivo como entrada y solo registra el número de parejas
  derivado de su cobertura.
- **REQ-WGS-03.** El sistema debe derivar y registrar para cada biblioteca el
  número de parejas que corresponde a la cobertura objetivo común y la
  cobertura equivalente realizada.
  En PE, un objetivo de cobertura se convierte al número entero de parejas más
  próximo; un empate se redondea hacia arriba y se registra la cobertura
  equivalente realizada.
- **REQ-WGS-04.** La cobertura en «x» debe definirse como el número de bases de
  lecturas generado para la biblioteca dividido por la longitud haploide de la
  referencia estructural del individuo. Esta longitud es la suma de cada
  cromosoma o *scaffold* de la referencia una sola vez, sin multiplicarla por la
  ploidía. En PE, cada pareja aporta la suma de las longitudes emitidas por R1 y
  R2 —300 bases para PE150— incluso si los mates se solapan. Las posiciones `N`
  cuentan en esta longitud. Las diferencias de
  longitud realizadas en los haplotipos y las
  referencias seleccionadas para el mapeo no deben cambiar el denominador.
- **REQ-WGS-05.** Antes de sesgos y degradaciones, el modelo WGS predeterminado
  debe elegir de forma uniforme y reproducible las posiciones iniciales de los
  fragmentos o lecturas entre las copias cromosómicas accesibles. Una secuencia
  más corta que el inserto mínimo no es accesible para PE, recibe cobertura cero
  y se registra como tal, sin deformar la distribución ni detener la ejecución.
- **REQ-WGS-06.** Antes de aplicar sesgos, la cobertura local realizada debe ser
  estocástica y aproximadamente compatible con una distribución de Poisson
  alrededor de la media objetivo. No debe imponerse una profundidad exacta por
  base.
- **REQ-WGS-07.** Cuando las secuencias tengan ploidías distintas, el muestreo
  debe repartir las lecturas en proporción a la longitud de cada copia y al
  número de copias. En ausencia de excepciones, cada copia debe recibir
  aproximadamente la misma cobertura y la profundidad total de un cromosoma debe
  ser proporcional a su ploidía.
- **REQ-WGS-08.** El sesgo GC, los límites de secuencia y las demás degradaciones
  deben aplicarse después del muestreo WGS básico de forma documentada. F4 no
  admite regiones con cobertura especial.
- **REQ-WGS-09.** Antes de esos efectos, los haplotipos y alelos deben contribuir
  en proporción a su dosis y ploidía. Por ejemplo, 40× totales en un tetraploide
  uniforme deben producir aproximadamente 10× por copia.
- **REQ-WGS-10.** La primera versión no debe ofrecer parámetros para forzar un
  sesgo de biblioteca por alelo ni la pérdida completa de uno de los alelos.
  Las diferencias realizadas solo deben proceder del muestreo aleatorio, la
  cobertura y los errores, sesgos y resultados de mapeo admitidos.
- **REQ-WGS-11.** El manifiesto y el informe de validación deben registrar la
  referencia estructural y la longitud haploide usadas como denominador y
  distinguir, por biblioteca y ámbito aplicable: la cobertura objetivo; la
  cobertura WGS básica realizada antes de sesgos y artefactos; la cobertura
  final del FASTQ después de sesgos, duplicados, contaminación, demultiplexado y
  descartes, separando bases propias y contaminantes; y la cobertura alineada
  observada contra cada referencia de mapeo. Esta última no debe presentarse
  como otro objetivo. Cuando pueda medirse, también debe registrarse la cobertura
  realizada por cromosoma y copia o haplotipo. Deben registrar además el número
  o la proporción de `N` pertinente para interpretar cada medida.
- **REQ-WGS-12.** Solo debe conservarse el BAM o CRAM final que contiene las
  degradaciones configuradas. No debe guardarse simultáneamente una versión
  limpia del mismo experimento.
- **REQ-WGS-13.** F4 rechaza un control sin degradaciones porque exige otro
  evento. Cuando se admita cardinalidad multievento tras DTF-050, ese control
  reutilizará la misma verdad genotípica, referencias y muestras, tendrá su
  propia subsemilla y enlazará la relación experimental sin mezclar resultados.
- **REQ-WGS-14.** Las posiciones `N` deben ser elegibles para el muestreo y
  contar tanto como posiciones cubiertas como bases de lectura al calcular la
  cobertura. No deben excluirse del numerador ni del denominador; los resúmenes
  de `N` de REQ-WGS-11 permiten interpretar la medida.

- **REQ-CONT-01.** La contaminación biológica debe ser sustitutiva: por cada
  lectura o pareja contaminante incorporada a la receptora debe retirarse una
  lectura o pareja propia. La biblioteca donante no debe perder datos por este
  mecanismo. Toda selección de donantes usa las lecturas propias previas a la
  contaminación; no encadena contaminaciones ni depende del orden de receptoras.
- **REQ-CONT-02.** La configuración declara un intervalo de fracción total entre
  0 % y 100 %, inclusive, y opcionalmente un subconjunto de receptoras. Por
  omisión, ese subconjunto es toda la población seleccionada. Cada receptora
  seleccionada sortea de forma independiente y reproducible un valor uniforme
  dentro del intervalo; el 100 % representa sustitución completa.
- **REQ-CONT-03.** Las contribuciones de las fuentes sorteadas para una receptora
  deben sumar exactamente su objetivo realizado y no superar los datos
  disponibles. La conversión a lecturas o parejas completas se realiza antes de
  seleccionarlas; un objetivo imposible detiene la ejecución.
- **REQ-CONT-04.** Toda fuente debe ser compatible con la tecnología, el perfil
  y la disposición de lecturas de la biblioteca receptora. No deben mezclarse
  lecturas cortas y largas, perfiles tecnológicos incompatibles ni disposiciones
  *single-end* y *paired-end* incompatibles.
- **REQ-CONT-05.** Las fuentes son exclusivamente los otros individuos elegibles
  de la misma población de la receptora; la receptora nunca es su propia fuente.
  Un individuo receptor puede ser donante de otra receptora desde sus lecturas
  propias previas a contaminación.
- **REQ-CONT-06.** F4 no admite una matriz dirigida ni pesos declarados de
  donante→receptora. Esa ampliación queda fuera de este hito.
- **REQ-CONT-07.** Antes de generar deben validarse el rango, los receptores y
  que cada receptor con objetivo positivo tenga donantes elegibles con al menos
  tantas parejas limpias distintas en conjunto como su objetivo convertido. Si
  no hay capacidad suficiente, el evento se rechaza antes de escribir FASTQ; no
  se reutiliza una pareja de origen ni se reduce silenciosamente el objetivo.
- **REQ-CONT-08.** Para cada receptora, sus parejas contaminantes se eligen al
  azar y de forma reproducible, sin reemplazo, del conjunto de todas las parejas
  limpias elegibles de los demás individuos de su misma población. Las
  contribuciones emergen proporcionalmente a esa disponibilidad, no de un
  porcentaje ni de pesos configurados por donante.
- **REQ-CONT-09.** El manifiesto y el informe deben registrar por receptora el
  intervalo configurado, objetivo sorteado, número de parejas limpias, conversión
  redondeada a parejas, donantes elegidos y aportes realizados.
- **REQ-CONT-10.** En errores de índices o demultiplexado, cada lectura o pareja
  reasignada debe eliminarse de la donante e incorporarse a la receptora sin
  duplicarse. El total de la tanda debe conservarse salvo los descartes o datos
  sin asignar. En F4, *index hopping* selecciona esa fracción de parejas de la
  tanda y asigna cada una uniformemente a otra biblioteca; la transferencia se
  aplica después de la contaminación biológica sobre una instantánea inmutable y
  simultáneamente. Cada pareja pre-salto se evalúa una sola vez, por lo que no
  existen cadenas de saltos ni una reasignación dependiente del orden.
- **REQ-CONT-11.** Las lecturas o parejas descartadas o sin asignar durante el
  demultiplexado no deben reemplazarse. Deben reducir el número de lecturas y la
  cobertura final de la muestra; en *paired-end* debe descartarse la pareja
  completa conforme a las reglas acordadas.
- **REQ-CONT-12.** La representación de contaminación mediante alineamientos
  sintéticos directos queda aplazada en DTF-051.
- **REQ-CONT-13.** La comparación entre modo directo y realista queda aplazada
  en DTF-051. F4 solo admite contaminación sobre el FASTQ final realista.
- **REQ-CONT-14.** Por muestra, fuente y mecanismo, el manifiesto y el informe
  deben registrar objetivos, lecturas propias retiradas, contaminantes
  incorporadas, lecturas transferidas, descartadas o sin asignar, totales finales
  y cobertura final realizada.
- **REQ-CONT-15.** En F4, la única unidad de contaminación es el porcentaje total
  por receptora. Tras conocer sus parejas limpias, el número objetivo es el
  entero más próximo a `porcentaje × parejas_limpias`, con empate hacia arriba;
  no se admiten cobertura equivalente, número absoluto ni porcentajes por
  donante.
- **REQ-CONT-16.** Para cada receptora, el sistema selecciona exactamente su
  número objetivo de parejas de los donantes elegibles mediante sorteos
  reproducibles sin reemplazo. No resuelve una matriz ni una optimización global;
  el manifiesto informa los aportes realizados por donante.

Un grupo de lectura reúne las lecturas obtenidas para un individuo dentro de un
evento técnico. Como v1 asigna a ese individuo una sola biblioteca y al evento
una sola tanda, existe exactamente un grupo de lectura por individuo y evento.
En BAM o CRAM se describe mediante una entrada `@RG` de la cabecera y la etiqueta
`RG` de cada registro.

- **REQ-RG-01.** Los BAM o CRAM deben incluir grupos de lectura coherentes que
  identifiquen como mínimo el evento, la muestra o individuo, su única
  biblioteca, la única tanda y la plataforma o tecnología.
- **REQ-RG-02.** Cada individuo seleccionado por un evento técnico debe tener
  exactamente una biblioteca, un grupo de lectura y, en el modo realista, un
  FASTQ final o una pareja de FASTQ. Solicitar otra biblioteca del mismo
  individuo debe requerir otro evento.
- **REQ-RG-03.** Antes de generar lecturas, el sistema debe rechazar las
  colisiones de identificadores de grupos de lectura, bibliotecas o tandas e
  identificar los valores en conflicto. El identificador de grupo de lectura
  debe ser único en toda la ejecución.
- **REQ-RG-04.** Los identificadores de muestra, biblioteca, tanda y
  grupo de lectura deben ser consistentes entre FASTQ, BAM o CRAM cuando exista
  mapeo y manifiesto. El identificador de grupo debe distinguir evento,
  biblioteca y tanda. Los identificadores técnicos de lectura deben ser únicos
  dentro de su evento, sin publicar vínculos de origen.
- **REQ-RG-05.** Dentro de cada conjunto definido por una referencia de mapeo,
  el sistema debe generar un único BAM o CRAM final por individuo y preservar
  su único grupo de lectura del evento. No debe mezclar referencias ni requerir
  como producto principal archivos finales separados por biblioteca; los
  intermedios técnicos quedan fuera de las salidas principales.
- **REQ-RG-06.** Los FASTQ finales deben entregarse separados por individuo y
  evento, sin concatenarlos como producto principal. Cada archivo o pareja debe
  conservar su perfil y parámetros y corresponder al único grupo de lectura de
  ese individuo en el BAM o CRAM final.
- **REQ-RG-07.** El campo de muestra `SM` de BAM o CRAM y la columna de muestra
  del VCF deben usar el identificador biológico estable del individuo. El evento
  debe identificarse mediante el directorio, el manifiesto y el grupo de lectura,
  sin modificar `SM`.

La expresión «otras degradaciones» no amplía por sí sola el alcance de v1. Solo
son obligatorias las degradaciones descritas mediante requisitos concretos en
este documento. Añadir otra requerirá una decisión funcional explícita y una
ampliación de la especificación.

### 4.5. VCF de verdad y coherencia de las salidas

Un caso de verdad es una diferencia biológica individual o compuesta respecto a
la referencia de mapeo de un conjunto. Puede necesitar uno o varios registros
VCF para expresarse. Un punto de ruptura (*breakend*, BND) representa uno de los
extremos de una nueva adyacencia entre segmentos; por ello una nueva adyacencia
suele necesitar dos registros BND relacionados.

- **REQ-VER-01.** Cuando la configuración solicite VCF de verdad, el sistema debe
  generarlo con los genotipos reales simulados de los SNP, *indels*, variantes
  estructurales y repeticiones en tándem de los individuos incluidos.
- **REQ-VER-02.** Cada genotipo del VCF de verdad debe corresponder al individuo
  simulado identificado en el archivo.
- **REQ-VER-03.** Cada VCF de verdad debe estar referido exactamente a la
  referencia de mapeo seleccionada para su conjunto y, cuando existan BAM o CRAM
  correspondientes, al mismo genoma que esos archivos.
- **REQ-VER-04.** Cuando se solicite VCF, el sistema debe generar uno de verdad
  independiente para cada conjunto definido por el evento y una referencia de
  mapeo. No debe generar VCF separados por individuo, clase de variante ni caso
  complejo.
- **REQ-VER-05.** Cada conjunto debe usar exactamente una referencia de mapeo.
  Todos los BAM, CRAM o VCF que existan en él deben estar referidos a esa misma
  referencia. No se deben mezclar datos referidos a genomas distintos.
- **REQ-VER-06.** Cada VCF de verdad debe incluir en su propia cabecera o
  metadatos estándar la información necesaria para identificar sin ambigüedad la
  referencia usada y el conjunto al que pertenece. Debe cumplir estrictamente
  VCF 4.5 conforme a DTC-062 y comenzar por `##fileformat=VCFv4.5`.
- **REQ-VER-07.** Los genotipos de todas las clases de variante deben expresarse
  respecto a la referencia usada por el conjunto correspondiente.
- **REQ-VER-08.** Cuando se generen varios conjuntos, cada VCF de verdad debe
  contener las mismas muestras biológicas, identificadas de forma estable, pero
  sus registros de variante deben considerarse independientes de los registros
  de cualquier otra referencia.
- **REQ-VER-09.** Cada VCF debe construirse directamente contra la secuencia y
  las coordenadas de su referencia de mapeo. No debe obtenerse copiando,
  traduciendo ni transformando registros de un VCF generado contra otra
  referencia.
- **REQ-VER-10.** Cada conjunto por referencia debe tener su propio espacio de
  identificadores de variantes. Ni el VCF, ni su manifiesto ni su fichero
  complementario deben exponer un identificador global de variante o una tabla
  de correspondencias registro a registro entre referencias. El manifiesto
  general puede conservar el linaje entre referencias completas, sin convertir
  ese linaje en enlaces entre variantes.
- **REQ-VER-11.** Cuando un muestreo evolutivo solicite VCF de verdad, debe
  generarse uno independiente para cada referencia de mapeo seleccionada, con
  los genotipos de los mismos individuos muestreados y las reglas de coherencia
  establecidas en REQ-VER-03 a REQ-VER-10.
- **REQ-VER-12.** Los identificadores de muestra del VCF de verdad deben
  corresponder a los identificadores estables de los individuos simulados.
- **REQ-VER-13.** Los genotipos de los descendientes en el VCF de verdad deben
  reflejar los eventos de recombinación realizados y mantener la trazabilidad a
  los haplotipos o copias cromosómicas parentales de los que proceden.
- **REQ-VER-14.** Cuando una población intermedia de cruces solicite VCF de
  verdad, debe generarse uno independiente para cada referencia de mapeo
  seleccionada, con los genotipos de todos sus individuos y las mismas reglas de
  coherencia que los demás conjuntos.
- **REQ-VER-15.** Los VCF de verdad deben expresar genotipos faseados siempre que
  el formato permita representar el caso simulado. Si una limitación de
  representación impide conservar la fase completa dentro del propio registro
  VCF, el sistema debe identificar el caso y conservarla sin pérdida mediante
  el complemento estructurado. No debe convertirla silenciosamente en genotipos
  no faseados ni perderla de la verdad enlazada.
- **REQ-VER-16.** La clasificación de inserciones y deleciones en cada VCF de
  verdad debe usar el mismo umbral efectivo aplicado durante la generación y las
  estadísticas. La normalización técnica debe seguir el algoritmo interno
  determinista y versionado de DTC-064.
- **REQ-VER-17.** Los SNP y *indels* deben representarse mediante alelos
  explícitos REF y ALT, normalizados respecto a la referencia de mapeo del
  conjunto. REF es el alelo de referencia y ALT el alelo alternativo.
- **REQ-VER-18.** Las variantes estructurales deben usar alelos simbólicos cuando
  corresponda y los campos estándar SVTYPE, END y SVLEN para indicar el tipo, la
  posición final y la diferencia de longitud. Toda variante debe usar la
  representación estándar más completa que corresponda y cada campo estándar
  debe conservar su semántica oficial.
- **REQ-VER-19.** Una variante compleja debe conservar información suficiente
  para reconstruir el cambio real simulado. El VCF debe seguir siendo estándar,
  válido e interoperable por sí mismo. Cuando el estándar no pueda conservar
  todo el detalle, la reconstrucción completa debe usar el VCF junto con el
  complemento enlazado; ninguna limitación debe provocar una pérdida silenciosa
  de la verdad.
- **REQ-VER-20.** Los alelos de repeticiones en tándem deben usar REF y ALT
  **explícitos siempre**, sin umbral de tamaño y sin representación simbólica.
  El criterio del estándar para recurrir a un alelo simbólico es **no conocer la
  secuencia exacta**, y un simulador siempre la conoce: la ha construido él. Una
  representación simbólica aquí perdería información que el sistema tiene
  (decisión S-09). El tope de tamaño del tracto sigue existiendo como contrato
  de recursos, no como criterio de representación.
  *Nota del 04/11/2026, decidido por el responsable (entrega 3 bis del plan de
  indels):* todo registro de repetición lleva **base de anclaje**, la base de
  la referencia anterior al registro, en `REF` y en cada `ALT`, como hacen
  `freebayes` y GATK; los campos de repetición no la cuentan. Si la primera
  base del registro ya está fuera de todo tracto, porque se fundió con una
  variante anterior, esa base es el ancla. Dos microsatélites pegados salen en
  un mismo registro cuando alguna copia cambia el de la izquierda. Las reglas
  exactas están en DTC-064 (nota de esa fecha).
- **REQ-VER-21.** El VCF de verdad debe reflejar los cambios de copias y, cuando
  estén activadas, las mutaciones internas de interrupciones, pureza o motivo en
  el haplotipo afectado.
- **REQ-VER-22.** En ambas representaciones, el VCF debe exponer mediante campos
  estándar o adicionales válidos todo el motivo, número de copias, longitud,
  pureza, interrupciones y fase que permita expresar sin pérdida la versión
  oficial seleccionada. El detalle restante debe conservarse en la única entrada
  complementaria del caso, nunca únicamente en el manifiesto.
- **REQ-VER-23.** La cabecera del VCF debe documentar los campos estándar o
  adicionales empleados para representar las repeticiones en tándem y cualquier
  enlace con el complemento. Todo campo `INFO` adicional debe declararse en la
  cabecera conforme al estándar. Todo registro usa `GPS_CASE`, declarado con
  `Number=.` y `Type=String`; contiene los `case_id` originales únicos en orden
  canónico de todos los casos que aportan algún ALT al registro. Solo los casos
  con pérdida usan `GPS_LOSS` y `GPS_COMPLEMENT` conforme a DTC-065. Otros
  campos específicos de repeticiones en tándem se concretarán en su fase.
- **REQ-VER-24.** Si cualquier variante o genotipo complejo no puede
  representarse completamente y sin pérdida en VCF, el sistema debe generar una
  única entrada en un fichero estructurado complementario para ese caso. No debe
  crear una entrada para un caso plenamente representable ni generar el fichero
  cuando ningún caso lo necesite.
- **REQ-VER-25.** Un caso de verdad debe corresponder a uno o varios registros
  VCF y, solo cuando exista pérdida de detalle, a exactamente una entrada
  complementaria. Todos los registros del caso que necesiten ese detalle deben
  incluir en `INFO` el código breve y controlado `GPS_LOSS`, nunca texto libre,
  y el identificador local estable `GPS_COMPLEMENT` que enlace la misma entrada.
  Un registro puede enlazar uno o varios casos originales mediante `GPS_CASE`
  sin crear un caso compuesto; un mismo caso aparece una sola vez en la lista,
  aunque aporte varios ALT. `truth.jsonl` debe conservar para cada alelo final
  la relación explícita ALT↔lista canónica de casos fuente. La cardinalidad
  positiva entre varios casos y una entrada complementaria futura se concretará
  en F6.5 únicamente a partir de una pérdida real. F5 no genera VCF, BND, SV
  ni complemento de verdad.

  **Excepción, desde el 3 de octubre de 2026: un caso de efecto neto nulo no
  aporta ningún ALT propio.** Si cada copia portadora es igual a la
  referencia alrededor del locus del caso —una inserción y una deleción de la
  misma copia que se anulan, una inserción que una deleción posterior borra
  entera, o un alelo de repetición más una deleción del flanco que juntos
  reproducen la referencia—, el caso no aporta ningún ALT. Lo habitual es que
  entonces no aparezca en ningún registro. **Aparece**, en cambio, en el
  `GPS_CASE` de un registro cuando su copia lleva en él **otro** ALT cuyo tramo
  compuesto contiene el locus del caso: la asociación entre casos y ALT se
  hace por tramo, y un caso de efecto nulo dentro del tramo de un ALT
  compuesto o fundido de su copia queda listado con ese ALT. Es una
  diferencia **a propósito** entre las dos salidas: `truth.jsonl` registra
  **eventos**, y el caso sigue en él con sus portadores y su dosis, porque el
  evento ocurrió y sigue activo; el VCF registra **secuencia**, y en ese sitio
  la copia no difiere de la referencia. La excepción no admite un caso
  perdido: el productor y el oráculo independiente solo la aceptan después de
  comprobar que la copia portadora es la referencia alrededor del locus, de
  una de dos maneras: una ventana que el VCF compuso y en la que esa copia
  queda igual a la referencia contiene el locus entero, o ningún cambio de la
  copia —hueco, punto de inserción, cambio de base o tracto sustituido, leídos
  de sus piezas finales— toca el locus, extremos incluidos.

  **La asociación entre un caso y un registro se hace por el tramo compuesto
  antes de alinear** el registro. Por eso el locus de un caso nulo puede caer,
  una vez alineado el registro, dentro del `REF` de **otro** registro que no
  lo lista en `GPS_CASE`: el caso se asoció al tramo compuesto original, no al
  `REF` final.
- **REQ-VER-26.** El complemento debe conservar todo el detalle que se perdería
  en VCF y que sea necesario para reconstruir la secuencia o cambio real, el
  haplotipo y la fase, las coordenadas y el genotipo simulado. El manifiesto debe
  enlazar los artefactos, pero no sustituir ese detalle. El fichero estructurado
  obligatorio de verdad sigue siendo la fuente canónica completa.
- **REQ-VER-27.** El VCF o, cuando corresponda, el fichero de verdad obligatorio
  debe conservar la dosis alélica para la ploidía efectiva de 1 a 10 copias.
- **REQ-VER-28.** Por cada conjunto definido por una referencia de mapeo, el
  sistema debe generar, cuando se solicite, exactamente un VCF de verdad
  multimuesta con todos los individuos del conjunto como columnas. Sus
  identificadores deben coincidir exactamente con los usados en BAM o CRAM,
  grupos de lectura, genotipos completos y manifiesto.
- **REQ-VER-29.** Un VCF de verdad no debe incluir individuos alineados contra
  otra referencia ni mezclar conjuntos. No deben generarse VCF individuales.
- **REQ-VER-30.** El VCF multimuesta de verdad debe incluir únicamente loci en
  los que al menos una muestra tenga un alelo no de referencia respecto a la
  referencia de mapeo del conjunto. No debe incluir registros para posiciones
  invariantes ni bloques gVCF de forma predeterminada.
- **REQ-VER-31.** El fichero estructurado obligatorio de genotipos y haplotipos
  debe seguir siendo la fuente completa de verdad, con independencia de los loci
  omitidos del VCF.
- **REQ-VER-32.** El sistema debe construir cada VCF de verdad directamente a
  partir del estado genotípico faseado producido por la simulación. No debe
  llamar, imputar, fasear, corregir ni inferir genotipos a partir de FASTQ, BAM o
  CRAM para generar ese VCF.
- **REQ-VER-33.** En cada locus incluido, el VCF de verdad debe conservar el
  genotipo completo y la fase real de cada individuo siempre que el formato
  pueda representarlos. Una cobertura nula o baja, la contaminación, los
  errores de secuenciación, las calidades bajas, la ausencia de alineamientos o
  un mapeo incorrecto, múltiple o ambiguo no deben convertir un genotipo
  verdadero en ausente ni modificarlo.
- **REQ-VER-34.** Cuando una limitación del formato impida representar sin
  pérdida un genotipo o su fase, debe aplicarse el complemento estructurado de
  verdad definido en REQ-VER-24 a REQ-VER-26. Esta excepción de representación
  no debe confundirse con ausencia de evidencia en las lecturas o
  alineamientos.
- **REQ-VER-35.** Las degradaciones y anomalías configuradas deben afectar solo
  a las lecturas y los alineamientos que correspondan. No deben modificar el
  estado genotípico simulado, el VCF de verdad ni su complemento.
- **REQ-VER-36.** El campo `GT` del VCF de verdad debe contener el genotipo real
  simulado de cada individuo, con la fase y el número de copias que correspondan
  a su ploidía efectiva.
- **REQ-VER-37.** El VCF de verdad no debe incluir campos `FORMAT` derivados de
  observaciones o inferencias, incluidos `DP`, `AD`, `GQ` y `PL`. Estos campos
  describen, respectivamente, profundidad, soporte por alelo, calidad del
  genotipo y verosimilitudes genotípicas. El VCF solo debe añadir a `GT` los
  metadatos biológicos o estructurales necesarios para representar la variante y
  enlazarla con la verdad completa.
- **REQ-VER-38.** La cobertura, el soporte alélico, las calidades y las demás
  métricas observadas en FASTQ, BAM o CRAM deben conservarse en los resultados
  de validación correspondientes y no en el VCF de verdad.
- **REQ-VER-39.** Todos los registros válidos del VCF de verdad deben usar
  `QUAL=.` para indicar que el archivo no asigna una estimación probabilística de
  calidad a la variante verdadera.
- **REQ-VER-40.** Todos los registros válidos del VCF de verdad deben usar
  `FILTER=PASS`. Un registro que no pueda representarse correctamente mediante
  el VCF y, cuando proceda, su complemento enlazado, o que no pueda validarse, no
  debe emitirse como `PASS`: debe tratarse como un error estructural, detener la
  creación del conjunto e impedir que este se marque como completo.
- **REQ-VER-41.** La cabecera de cada VCF de verdad debe documentar que `QUAL=.`
  expresa la ausencia intencionada de una calidad probabilística y que
  `FILTER=PASS` identifica un registro verdadero que ha superado las
  comprobaciones estructurales aplicables.
- **REQ-VER-42.** Las translocaciones deben usar la representación estándar más
  completa que corresponda. Una nueva adyacencia representada mediante BND debe
  contener sus dos puntos de ruptura, normalmente como dos registros relacionados
  mediante `MATEID`, `EVENT` u otros campos estándar aplicables. Una translocación
  recíproca puede contener dos nuevas adyacencias y requerir cuatro BND; no debe
  imponerse una cardinalidad universal de dos registros por translocación.
  Cuando el VCF no conserve todo el evento compuesto, todos los registros que
  necesiten ese detalle deben enlazar su única entrada complementaria.
- **REQ-VER-43.** El VCF debe incluir toda diferencia respecto a la referencia
  del conjunto cuando al menos una muestra tenga un alelo alternativo, aunque
  ese alelo esté fijado en todas las muestras. Una variante respecto a la
  referencia no necesita ser polimórfica entre las muestras.
- **REQ-VER-44.** Cuando un mismo locus tenga varios alelos alternativos que el
  VCF pueda representar sin pérdida, deben reunirse en un único registro
  multialélico. `GT` debe conservar para cada muestra la ploidía, la dosis y la
  fase de esos alelos después de la normalización. Las variantes de copias
  distintas que se solapan en la referencia forman un mismo locus: se reúnen en
  un único registro cuyo `ALT` es el alelo final completo de cada copia sobre
  el tramo común, de modo que ninguna copia aparezca con un alelo que no tiene
  (DTC-064).
- **REQ-VER-45.** Si los alelos de un locus no pueden reunirse en un único
  registro normalizado sin pérdida, el sistema debe aplicar la representación
  VCF válida y el complemento de verdad exigido por REQ-VER-24 a REQ-VER-26. En
  variantes pequeñas solapadas, los registros deben derivarse de la secuencia
  haplotípica final y no incluir eventos cuyo efecto haya sido eliminado. Los
  alelos finales de haplotipos diferentes pueden coexistir como ALT distintos.
  Varios eventos solapados dentro del mismo haplotipo que formen un único alelo
  final deben representarse como una sola variante o ALT compleja normalizada.
  Si el VCF no basta, debe usarse el complemento sin pérdida.
- **REQ-VER-46.** Si dos eventos usan los mismos individuos biológicos, la misma
  referencia y la misma verdad genotípica, sus VCF deben contener los mismos
  identificadores locales de variante, coordenadas, REF, ALT y genotipos. Las
  diferencias de subsemilla, tecnología, FASTQ, BAM, CRAM o degradaciones
  técnicas no deben cambiar el VCF de verdad.
- **REQ-VER-47.** El VCF no debe emitir un SNP con `REF=N` ni inventar una base
  concreta para representarlo. Otros cambios deben conservar `N` en `REF` o
  `ALT` solo cuando la versión oficial seleccionada permita una representación
  estándar válida y sin pérdida. Cuando no sea posible, debe aplicarse la única
  entrada complementaria del caso conforme a REQ-VER-24 a REQ-VER-26. La verdad
  estructurada canónica debe conservar siempre cada `N` exactamente.

Cuando se genera, el VCF de verdad recoge los genotipos definidos por la
simulación, no una estimación basada en la evidencia observada. Su finalidad
dentro de este proyecto es conservar la descripción exacta de lo simulado y
mantener la coherencia entre las salidas. Si se seleccionan varias referencias,
todas las muestras forman parte de todos los conjuntos, pero los archivos de
esos conjuntos deben permanecer separados.

### 4.6. Validación interna de lecturas y alineamientos

En esta sección, el soporte alélico es la cantidad o proporción de lecturas que
contienen un alelo concreto. Una comprobación determinista evalúa una regla
exacta que siempre debe cumplirse, como la coherencia de una referencia, una
identidad o una procedencia. Un resultado estadístico describe una magnitud que
puede diferir de su objetivo por el muestreo aleatorio. En v1 estos dos tipos no
comparten una política de aceptación.

- **REQ-VAL-01.** Siempre que se generen FASTQ o BAM o CRAM, el sistema debe
  comprobar internamente sus invariantes deterministas y producir por separado
  informes estadísticos de las magnitudes aleatorias y los artefactos
  configurados. En cada ejecución, el FASTQ final se comprueba en formato,
  identidades, huellas y recuentos; su contenido pareja a pareja frente a la
  verdad biológica lo garantiza la prueba obligatoria de REQ-VAL-03.
- **REQ-VAL-02.** La validación debe usar el genoma, los haplotipos, la ploidía,
  los genotipos y la procedencia verdadera de las lecturas definidos por la
  simulación. No debe ejecutar un *SNP caller* ni llamar, imputar, fasear,
  corregir o inferir genotipos a partir de BAM o CRAM.
- **REQ-VAL-03.** Las lecturas deben proceder de los individuos y haplotipos
  correctos, salvo las procedencias diferentes que la configuración introduzca
  expresamente como contaminación u otro artefacto. Que cada pareja final
  coincide con la pareja esperada desde su clave técnica, la verdad biológica y
  la transformación autorizada se garantiza mediante una **prueba obligatoria
  del proyecto**, no en cada ejecución. La prueba recorre una batería de
  escenarios que combinan todas las transformaciones autorizadas —ploidías
  distintas, SNV, *indels*, microsatélites con alelos generados, errores de
  secuenciación activos y desactivados, quimeras, contaminación biológica,
  salto de índice entre varias bibliotecas, preparación sin PCR y amplificada,
  tartamudeo de base y clonal—, con al menos un escenario que las active todas
  a la vez y otros que las aíslen. Para cada pareja final publicada, un
  oráculo independiente del productor rehace la pareja esperada desde lo
  publicado y la compara literalmente: bases, calidades, mates y orientación,
  origen, donante de la contaminación y biblioteca tras el salto. El oráculo
  solo comparte con el productor las primitivas aleatorias normativas y la
  derivación de identidades; no llama a las funciones que producen las
  lecturas. La ejecución no repite esta comparación ni publica o conserva un
  vínculo individual por lectura. Lo que se acepta perder lo explica la
  sección 1 (27 de octubre de 2026).
- **REQ-VAL-04.** La validación debe comparar la cobertura objetivo común con la
  cobertura WGS básica realizada de cada biblioteca. Debe comprobar
  por separado la cobertura final del FASTQ y la cobertura alineada observada
  contra cada referencia, sin compararlas como objetivos equivalentes.
- **REQ-VAL-05.** La validación debe comprobar que el soporte alélico observado
  se informa junto con la dosis alélica, la ploidía simulada y los efectos
  configurados que puedan alterarlo. No debe exigir un balance exacto entre
  alelos o copias ni usar la desviación estadística para aceptar o rechazar el
  resultado.
- **REQ-VAL-06.** La validación debe comparar los valores objetivo y realizados
  de errores de secuenciación, contaminación biológica y técnica, duplicados y
  las demás degradaciones activadas. Estas diferencias se informan y no se
  someten a tolerancias de aceptación en v1.
- **REQ-VAL-07.** Para datos *paired-end*, la validación debe comprobar la
  coherencia entre ambos miembros de cada pareja, incluidos origen, orientación,
  distancia, estado de alineamiento y anomalías configuradas.
- **REQ-VAL-08.** La validación debe comprobar la coherencia de los
  alineamientos con su referencia, sus posiciones verdaderas cuando proceda,
  sus campos y banderas y los grupos de lectura declarados. Debe distinguir los
  resultados esperados del mapeador de las incoherencias internas del resultado.
- **REQ-VAL-09.** Toda desviación intencionada respecto a la verdad biológica o
  al comportamiento ordinario debe poder explicarse mediante un parámetro,
  perfil, artefacto o decisión aleatoria registrada de la simulación.
- **REQ-VAL-10.** La validación debe producir uno o varios resultados
  estructurados que indiquen las comprobaciones realizadas, los objetivos, los
  valores observados y las desviaciones detectadas. Para cada resultado
  estadístico debe registrar como mínimo el ámbito, el objetivo o valor esperado,
  el valor realizado, el tamaño de la muestra o número de unidades observadas,
  las desviaciones absoluta y relativa y los parámetros o la explicación
  pertinentes. El manifiesto debe enlazar estos resultados con los FASTQ, BAM o
  CRAM, muestras, grupos y conjuntos a los que se refieren.
- **REQ-VAL-11.** Toda inconsistencia estructural o lógica debe tratarse como un
  error que detiene la ejecución e impide marcar como completo el conjunto
  afectado. Esto incluye, como mínimo, archivos inválidos, referencias
  incorrectas, identificadores incompatibles, genotipos imposibles, cabeceras o
  índices incoherentes, lecturas o parejas con procedencia o haplotipo imposible
  y artefactos observados sin explicación en la configuración, la verdad o una
  decisión trazada. En el FASTQ final, la ejecución detecta lo que ve sin
  reconstruir las parejas —formato, identidades, huellas y recuentos—; una
  pareja cuyo contenido no corresponda a su procedencia la caza la prueba
  obligatoria de REQ-VAL-03, no la ejecución.
- **REQ-VAL-12.** Las diferencias atribuibles al muestreo aleatorio en cobertura,
  soporte alélico, tasas realizadas de errores, contaminación, duplicados y
  demás degradaciones deben registrarse como resultados estadísticos. En v1 no
  se comparan con tolerancias de aceptación, no se clasifican como error y no
  detienen la ejecución; la configuración no puede elevarlas a error. Las
  desviaciones entre N objetivo y N realizado conservan su advertencia explícita
  no invalidante. N realizado igual a 0 aplica además la política de
  REQ-CONF-104. Ne realizado no se compara con un objetivo en v1.
- **REQ-VAL-13.** Para cada comprobación estadística, el resultado estructurado y
  el manifiesto deben registrar los campos mínimos de REQ-VAL-10 sin asignar una
  categoría de aceptación por tolerancia. Si una medida no puede calcularse,
  debe registrarse como «no evaluable» junto con la causa, nunca como cero ni
  como éxito o error. Para N deben registrar la desviación cuantificada y la
  advertencia no invalidante; N realizado igual a 0 se resuelve además conforme
  a REQ-CONF-104. Ne realizado se registra sin objetivo ni advertencia de
  desviación, o como «no evaluable» con causa.
- **REQ-VAL-14.** La validación WGS debe comprobar el objetivo excluyente de cada
  biblioteca, el denominador obtenido al sumar una vez las secuencias de la
  referencia estructural, la distribución aproximadamente Poisson anterior a
  sesgos y el reparto realizado por cromosoma y copia o haplotipo. También debe
  comprobar que haplotipos y referencias de mapeo no alteraron el denominador y
  que las cuatro medidas de REQ-WGS-11 permanecen separadas.
- **REQ-VAL-15.** La validación debe distinguir una variación aleatoria admisible
  del soporte alélico de un modelo intencionado de desequilibrio o pérdida
  alélica, que no existe en la primera versión.
- **REQ-VAL-16.** En F4, la validación de contaminación debe comprobar límites,
  compatibilidad, selección reproducible sin reemplazo entre donantes elegibles
  de la misma población, sustituciones biológicas, transferencias técnicas,
  descartes, totales por tanda y cobertura final. No valida matriz, pesos ni
  optimización global, que quedan en DTF-052.
- **REQ-VAL-17.** La validación poblacional debe comprobar N objetivo, intentos,
  éxitos y fallos por causa, N realizado, su desviación y su aviso, además de Ne
  realizado o su estado «no evaluable» con causa en cada subpoblación y
  generación. Debe
  comprobar que Ne realizado procede solo de los progenitores con descendencia
  y de la desigualdad o varianza de sus contribuciones.
  También debe comprobar autofecundaciones esperadas y realizadas, contribución
  familiar, rutas de migración, supervivencia y extinciones con las políticas
  acordadas. Para el SNP bialélico seleccionado debe validar su identidad única,
  protección y dosis alternativa para ploidías 1–10, la presencia de todos los
  valores genéticos exigidos y la finitud y no negatividad de las aptitudes.
  Antes de seleccionar debe comprobar que existe al menos una aptitud positiva.
  También debe comprobar que el carácter coincide con el valor genético, que no
  se aplicaron ruido ambiental ni heredabilidad y que la función respeta el
  sentido direccional. Cualquier ausencia, duplicación, ambigüedad, valor no
  finito, aptitud negativa o máximo cero debe constar como error previo a la
  supervivencia, nunca como extinción.
- **REQ-VAL-18.** La validación de mutación y recombinación debe comprobar tasas
  efectivas, oportunidades válidas, medias Poisson y eventos sorteados,
  aceptados y activos por clase y ámbito. Debe comprobar que la ploidía y las
  copias actuales cuentan, que ámbitos solapados no duplican oportunidades, que
  destinos o extremos condicionados no multiplican el denominador y que el
  recuento solo se sorteó al inicio de la clase. Debe comprobar además el orden
  recombinación→mutación, mapas completos, ploidías pares iguales, equivalencia
  estructural canónica antes de formar bivalentes y emparejamientos
  reproducibles. Debe comprobar también el mínimo de un entrecruzamiento en cada
  cromosoma y en los *scaffolds* que superen su umbral efectivo, y que los
  *scaffolds* sin recombinación transmitieron intactas las copias elegidas. Para
  `N` debe comprobar las exclusiones de oportunidades específicas de cada clase
  sin excluir intervalos puramente estructurales que puedan conservarla.
- **REQ-VAL-19.** Para cada individuo muestreado, la validación debe comprobar
  que los segmentos reconstruyen sin interrupciones su genoma, que cada segmento
  alcanza una copia haplotípica fundadora y que las mutaciones de novo se
  conservan como capas separadas sin borrar ese origen. Cuando existan cambios
  estructurales, debe comprobar además la correspondencia de coordenadas y la
  orientación entre los segmentos actuales y fundadores que sean relacionables.
- **REQ-VAL-20.** Cuando la población inicial use el modelo de equilibrio de
  Hardy-Weinberg, la validación debe comparar las frecuencias y recuentos
  genotípicos y alélicos esperados y realizados según las fórmulas binomial o
  multinomial de REQ-EVO-33 para ploidías 1–10. Debe tratar la variación finita
  como estocástica y no exigir recuentos genotípicos exactos. En modo controlado
  debe comprobar por separado los recuentos alélicos fijados y la distribución
  genotípica aleatoria condicionada.
- **REQ-VAL-21.** La validación de la población inicial debe comprobar si se usó
  asignación independiente o bloques con LD y que los haplotipos resultantes
  conservan la fase. Cuando se configure LD, debe comparar las frecuencias
  conjuntas objetivo y realizadas con las tolerancias que se definan, derivar de
  ellas las frecuencias alélicas y rechazar cualquier frecuencia alélica aportada
  que discrepe fuera de tolerancia. En modo controlado debe comprobar además que
  los recuentos haplotípicos suman C y que su distribución entre individuos
  respeta el modelo genotípico o las plantillas explícitas.
- **REQ-VAL-22.** La validación inicial debe comprobar por subpoblación que no se
  mezclaron los modos probabilístico y controlado dentro del mismo locus o
  bloque, que las frecuencias suman 1, los recuentos genotípicos suman N y los
  recuentos alélicos o haplotípicos suman C. También debe comprobar que las
  frecuencias alélicas derivadas son compatibles con los genotipos, dosis o
  haplotipos aportados.
- **REQ-VAL-23.** La validación debe comprobar que F se aplicó solo en su ámbito
  global o de subpoblación diploide, que no se usó con ploidía 1 o mayor que 2
  ni en ámbitos locales y que toda distribución explícita prevaleció en su locus
  o bloque. Debe comprobar las fórmulas bialélica o multialélica de
  REQ-EVO-47/48, incluidos F=0, un valor intermedio y F=1. F realizado debe
  calcularse solo en diploides; para las demás ploidías debe figurar como «no
  aplicable». Un F realizado diploide negativo debe conservarse y no marcarse
  como error.
- **REQ-VAL-24.** Cada evento de muestreo debe validar antes de generar datos que
  sus individuos explícitos y aleatorios existen, pertenecen a la generación y
  estrato correctos, no están duplicados y son suficientes. Una solicitud mayor
  que el conjunto elegible debe detener el evento sin reemplazo ni reducción
  silenciosa del tamaño.
- **REQ-VAL-25.** La validación técnica debe comprobar que cada evento usa una
  sola tecnología y un perfil cuando genera FASTQ, BAM o CRAM, y un solo
  mapeador cuando genera alineamientos. Debe comprobar que contiene exactamente
  una tanda y una biblioteca por individuo, que todas sus bibliotecas se tratan
  conjuntamente y que sus FASTQ no proceden de otro evento. Dentro del evento,
  los mismos FASTQ y mapeador deben aplicarse a todas las referencias
  seleccionadas. Un evento que solo solicite verdad genotípica o VCF debe
  rechazarse si declara tecnología, perfil, biblioteca, tanda o mapeador.
- **REQ-VAL-26.** La validación debe comprobar la unicidad global y coherencia de
  cada grupo de lectura, que distingue evento, biblioteca y tanda, y que
  `SM` y las columnas del VCF conservan el identificador biológico estable.
  También debe comprobar la unicidad de cada instancia de lectura dentro del
  evento y la coherencia de sus vínculos de origen, copias biológicas,
  transferencias técnicas y duplicados configurados.
- **REQ-VAL-27.** La validación estructural debe comprobar el convenio de
  coordenadas, los límites terminales, los puntos de ruptura y orientaciones de
  cada variante estructural, y el límite acumulado de copias locales por copia
  haplotípica. En duplicaciones debe comprobar la excepción exclusiva para una
  fuente que abarque la secuencia completa, así como las coordenadas y
  correspondencias de cada estado anterior y posterior. También debe validar
  secuencialmente que el objetivo de cada evento explícito ordenado sigue
  existiendo antes de aplicarlo.
- **REQ-VAL-28.** Para cada VCF debe comprobarse que se incluyeron los ALT
  fijados, que los ALT representables de un locus se reunieron en un registro
  multialélico y que ploidía, dosis y fase se conservaron. También debe comprobar
  que los espacios de identificadores no crean enlaces entre referencias, que
  el archivo cumple la versión oficial seleccionada y que todos los campos
  estándar mantienen su semántica.
- **REQ-VAL-29.** Cuando varios eventos compartan individuos, referencia y verdad
  genotípica, la validación debe comprobar la identidad de identificadores
  locales de variante, coordenadas, REF, ALT y genotipos entre sus VCF, sin
  exigir identidad de FASTQ, BAM, CRAM o degradaciones.
- **REQ-VAL-30.** La validación de familias debe comprobar la cardinalidad y el
  tipo de cada evento, la simetría de los parentales de un cruzamiento, la
  ploidía par e igual por secuencia, la identidad del estado estructural canónico
  de todas las copias reproductivas y la trazabilidad de las mutaciones de novo
  cuando estén activadas. Debe aceptar diferencias en SNP, *indels* pequeños y
  repeticiones, y rechazar heterocigosis o diferencias en cada clase de variante
  estructural. Una SV fijada de forma estructuralmente idéntica debe ser
  compatible aunque conserve historias distintas. Una SV de novo debe quedar
  trazada y, si su portador alimenta otro evento, este debe aplicar de nuevo la
  regla de compatibilidad. Para seleccionar descendientes debe comprobar los
  criterios sobre la verdad biológica, las combinaciones lógicas, el ámbito
  elegible y la cantidad exacta o proporción solicitada. También debe comprobar
  el sorteo sin reemplazo, el uso reproducible de la semilla y la política de
  error cuando falten elegibles para un número exacto. Para parentales expresos
  debe comprobar la referencia, la asignación de cada cambio a copias concretas
  y la reconstrucción completa de la fase sin imputación ni sorteo. En grafos
  ramificados debe comprobar que la reutilización conserva una sola identidad y
  que cada evento produce gametos independientes y descendientes nuevos. Debe
  distinguir una dependencia cíclica imposible de la autofecundación, el
  retrocruzamiento y la reutilización válida de un parental anterior. También
  debe comprobar la unicidad de identificadores dentro de cada categoría, la
  existencia y precedencia de todas las referencias, la creación única de cada
  descendiente, la cardinalidad parental, la compatibilidad de referencia,
  ploidía y estructura y que todas las reglas y salidas solicitadas sean
  producibles.
- **REQ-VAL-31.** Para cada frecuencia alélica objetivo, la validación debe
  comprobar que se usó un solo modo. En el probabilístico debe comparar valores
  esperados y realizados sin aplicar una tolerancia de recuento controlado. En
  el controlado debe comprobar que el vector de recuentos suma C, minimiza la
  desviación global y cumple 0,5/C o la tolerancia más estricta configurada. Debe
  comprobar también que todo empate y la distribución condicionada entre
  individuos se resolvieron y registraron reproduciblemente.
- **REQ-VAL-32.** Para cada evento de muestreo, la validación debe comprobar que
  existen por separado el resumen poblacional y el muestral, que ambos proceden
  de la generación correcta y que cada estadística usa solo los individuos de
  su ámbito declarado. Debe comprobar frecuencias alélicas, heterocigosidad, F,
  N y Ne cuando correspondan, incluidas las reglas diferenciadas de F y Ne
  muestrales de REQ-EVO-65. Una medida muestral etiquetada o presentada como
  poblacional, un valor poblacional copiado como muestral o una omisión sin
  indicar que no es aplicable debe ser un error.
- **REQ-VAL-33.** Para cada cambio de N, la validación debe comprobar que el
  nuevo valor determinó el N objetivo de la generación siguiente y no modificó
  retrospectivamente la generación parental. Debe comprobar que un cuello de
  botella redujo ese objetivo y que una expansión lo aumentó respecto al valor
  anterior aplicable. También debe comprobar N realizado, desviación y aviso.
- **REQ-VAL-34.** Para cada división, la validación debe comprobar que todos los
  progenitores de la subpoblación origen se asignaron una sola vez, que ninguna
  hija comparte fundadores con otra y que cada hija pudo reproducirse conforme
  a sus parámetros. También debe comprobar la procedencia y el modo, regla o
  identificador que determinó cada asignación. Por hija debe comprobar los
  progenitores recibidos, N objetivo y N realizado, sin exigir que la suma de
  objetivos coincida con el N del origen.
- **REQ-VAL-35.** Para cada fusión, la validación debe comprobar que todos los
  progenitores de los orígenes pasaron una sola vez a la nueva subpoblación, que
  los orígenes dejaron de existir y que se conservaron las procedencias
  individuales y haplotípicas. Debe comprobar los parámetros propios de la
  población fusionada y que, sin restricciones explícitas, el origen no limitó
  los cruzamientos. Debe comprobar por separado el tamaño del conjunto
  reproductor reunido, N objetivo y N realizado. También debe comprobar la
  exclusión entre los modos probabilístico y controlado. En el primero debe
  comprobar la contribución esperada desde progenitores elegibles o pesos y la
  variación realizada. En el segundo debe comprobar los recuentos parentales
  exactos y su compatibilidad con la descendencia. En ambos debe comprobar la
  contribución genética realizada y su trazabilidad por haplotipos. Debe validar
  por separado la ascendencia genómica realizada, sin exigir que coincida
  exactamente con la proporción de contribuciones parentales.
- **REQ-VAL-36.** Para cada fundación, la validación debe comprobar que los
  fundadores se transfirieron sin reemplazo, se excluyeron del conjunto
  reproductor de origen y solo se reprodujeron en la nueva subpoblación durante
  esa generación. Debe comprobar que la nueva población descendió de ellos, que
  la original continuó con los individuos restantes y que se conservó la
  procedencia. Debe comprobar por separado el tamaño del conjunto fundador, N
  objetivo y N realizado de la nueva subpoblación.
- **REQ-VAL-37.** Para cada extinción, la validación debe comprobar que no se
  produjo descendencia desde la generación indicada, que se conservaron el
  historial y las salidas previas. Para una extinción planificada debe comprobar
  que no existieron dependencias posteriores inválidas. Toda recolonización debe
  usar un identificador nuevo y mantener separadas las historias de la
  subpoblación extinguida y la nueva. Para N realizado igual a 0 debe comprobar
  el valor global o sustituido de la política en la subpoblación y fase: si
  estaba habilitada debe existir una extinción por resultado; si estaba
  deshabilitada debe existir un error que detuvo inmediatamente toda la
  simulación, sin omisiones ni continuación de otras ramas. Nunca debe quedar una
  subpoblación activa vacía. También debe comprobar que todo evento dependiente
  de una extinción por resultado se omitió de forma atómica, sin usar solo las
  subpoblaciones restantes, y que se registraron todos sus requisitos y los que
  faltaban. Debe comprobar la propagación transitiva, la cadena auditable de
  causas y la continuidad exclusiva de las ramas independientes.
- **REQ-VAL-38.** Para cada fase con migración, la validación debe comprobar que
  se usó exclusivamente el modo proporcional o el de recuento exacto. Debe
  comprobar por origen que las rutas se asignaron conjuntamente, sin reemplazo
  y desde las ubicaciones iniciales de la generación,
  que ningún individuo tuvo dos destinos y que todos los migrantes salieron del
  origen y entraron en el destino antes de la selección y la reproducción. En
  modo proporcional debe comprobar la tasa solicitada, el número realizado y la
  proporción realizada; en modo exacto, la igualdad con el recuento solicitado.
  También debe validar reglas, identificadores y disponibilidad de elegibles.
  Debe rechazar cualquier ruta encadenada o registro que mantenga al mismo
  individuo como migrante en una generación posterior. Debe comprobar además
  los tamaños reproductores antes y después de migrar, el N objetivo aplicado a
  la descendencia y que la migración no modificó ese objetivo por sí sola.
- **REQ-VAL-39.** Para cada generación con varios eventos demográficos, la
  validación debe comprobar que existió un orden interno explícito único, que
  cada evento recibió el estado producido por el anterior y que se respetaron
  todas las dependencias. Para toda generación debe comprobar además que las
  ocho etapas siguieron REQ-REP-24, con cada etapa aplicada u omitida en su lugar.
  Un orden demográfico ausente, ambiguo o imposible o una solicitud de orden de
  procesos alternativo debe constar como rechazo previo a la simulación.
- **REQ-VAL-40.** Para cada conjunto de frecuencias o probabilidades que deba
  sumar 1, la validación debe comprobar la suma original, la tolerancia general
  efectiva y la decisión de normalizar o rechazar. Cuando se normalice, debe
  comprobar que los valores finales suman 1 dentro de la precisión aplicable y
  que se conservaron los valores anteriores y posteriores. Debe comprobar por
  separado las tolerancias específicas con otra finalidad, como `0,5/C` en el
  modo controlado.
- **REQ-VAL-41.** La validación debe comprobar que división, fundación,
  migración y selección de descendientes usan exclusivamente el catálogo
  declarativo común. Para cada evento debe comprobar identificadores, selección
  aleatoria, pertenencia, condiciones genéticas, combinaciones Y/O/NO, cantidad
  exacta o proporción, elegibles, seleccionados y resultado realizado según
  proceda. Debe rechazar scripts, código, funciones personalizadas y reglas no
  reconocidas, además de cualquier selección basada en evidencia técnica
  posterior.
- **REQ-VAL-42.** La validación del resultado mínimo debe comprobar por vía el
  alcance de los estados genotípicos completos de REQ-SAL-02 y distinguirlos de
  los historiales resumidos. La ausencia de un estado completo obligatorio, la
  presentación de un resumen como estado completo o cualquier reducción
  automática del detalle obligatorio por escala debe ser un error.
- **REQ-VAL-43.** La validación de estados debe comprobar la jerarquía de
  ejecución, evento, conjunto y artefacto de REQ-SAL-21 a REQ-SAL-26. Ninguna
  unidad debe marcarse como completa si una salida obligatoria subordinada está
  incompleta o fallida, ni debe publicarse o exportarse un artefacto parcial
  como válido.
- **REQ-VAL-44.** Toda afirmación de reproducibilidad debe validarse y registrarse
  en el nivel correspondiente de REQ-CONF-111 a REQ-CONF-115. No debe declararse
  identidad binaria a partir de una comprobación limitada a igualdad biológica
  o semántica.
- **REQ-VAL-45.** La validación de un FASTA debe interpretar como identificador
  el primer elemento de la cabecera, comprobar su unicidad y conservar la
  descripción completa. Debe rechazar cualquier símbolo de secuencia distinto
  de A, C, G, T y N, sin distinguir mayúsculas de minúsculas.
- **REQ-VAL-46.** Para toda generación aleatoria de cambios, la validación debe
  comprobar que los explícitos se aplicaron primero y en orden, que las clases
  aleatorias siguieron el orden fijo de REQ-IND-55 y que cada evento se eligió
  del espacio válido actualizado. Debe comprobar por clase los números sorteado,
  aceptado antes del fallo y finalmente activo. La insuficiencia de destinos
  debe constar como fallo, nunca como reducción silenciosa, advertencia ni
  agotamiento de un número de reintentos.
- **REQ-VAL-47.** La validación de verdad debe comprobar que cada conjunto
  solicitado contiene exactamente un VCF multimuesta y que referencias distintas
  producen VCF independientes. Para cada caso debe comprobar la cardinalidad
  entre caso, registros y complemento, las declaraciones de todo campo `INFO`
  adicional y la validez de los enlaces locales. Debe cubrir como mínimo un caso
  representable sin complemento, un caso complejo representable mediante un
  registro y una entrada complementaria, una nueva adyacencia con dos BND y una
  entrada, y una translocación recíproca con todos sus BND necesarios y una
  entrada. En cada caso complejo, el par VCF y complemento debe reconstruir todo
  el detalle conservado por la verdad canónica.
- **REQ-VAL-48.** La validación debe comprobar que todo recuento de variantes
  aleatorias se obtuvo mediante Poisson y fue reproducible con la misma semilla,
  configuración, entradas y versión. Para cada mutación de repetición en tándem
  debe comprobar que el cambio fue exactamente una unidad completa y que su
  dirección respetó el sesgo efectivo. Debe constar como rechazo previo a la
  simulación cualquier distribución distinta, modelo alternativo o salto de
  varias unidades, identificando parámetro y valor.
- **REQ-VAL-49.** La admisión debe comprobar que ninguna configuración solicita
  calibración empírica, aporta FASTQ o referencia para calibrarla ni selecciona
  un perfil empírico reutilizable. Cualquiera de esos campos debe rechazarse
  antes de simular con un diagnóstico que identifique el campo y la exclusión de
  v1. Una ejecución válida con un perfil tecnológico incorporado y
  sustituciones permitidas no debe producir ningún artefacto de perfil empírico
  ni enlace a él en sus manifiestos.
- **REQ-VAL-50.** La validación debe comprobar que ninguna `N` se resolvió,
  sustituyó ni creó silenciosamente. Debe cubrir como mínimo: rechazo de SNP y
  locus seleccionado sobre `N`; exclusión de un motivo de repetición con `N`;
  una SV cuyo intervalo contiene `N`; inserciones aleatoria y explícita;
  herencia y recombinación; una lectura con `N` y Phred 0 propagada a BAM o
  CRAM; una ventana compuesta solo por `N` sin sesgo GC; cobertura que la cuenta;
  y representación VCF o complemento sin inventar bases.
- **REQ-VAL-51.** La admisión debe comprobar la resolución de sustituciones de
  REQ-CONF-116 a REQ-CONF-123 antes de simular. Debe cubrir la herencia de la
  regla base, cada jerarquía interna, una regla combinada dominante, conflictos
  entre región y subpoblación y entre individuo y región, duplicados exactos,
  regiones solapadas aunque compartan valor, selectores no permitidos y la
  separación entre parámetros biológicos y técnicos. Cada rechazo debe incluir
  el parámetro, el objeto y las reglas o selectores causantes.
- **REQ-VAL-52.** Antes de derivar una referencia reducida, la validación debe
  comprobar la exclusión entre objetivos, dominios y unidades, tamaño elegible,
  posibilidad de completar los intervalos sin solapamiento, cardinalidad del
  residual y compatibilidad de IDs. Todo fallo debe ocurrir antes de publicar el
  FASTA derivado o su mapa.
- **REQ-VAL-53.** La validación de una referencia reducida debe comprobar con el
  FASTA de origen y el mapa que cada intervalo existe, no se solapa, conserva
  orientación y orden, que la concatenación reconstruye exactamente cada
  cromosoma derivado y que tamaño y SHA-256 coinciden. Debe comprobar por
  separado que toda `N` seleccionada se conservó.
- **REQ-VAL-54.** La aceptación de la aplicación Marimo debe comparar el conjunto
  TOML exportado por la interfaz con un conjunto equivalente escrito a mano y
  demostrar que ambos producen la misma `EffectiveConfig` o los mismos
  diagnósticos, incluidos IDs, orden, enlaces y resolución de rutas relativas
  entre el documento general y sus escenarios. También debe rechazar antes de
  validar o ejecutar cualquier incompatibilidad entre la versión de la
  aplicación y las versiones de esquema o catálogos del binario. En F5, el
  conjunto válido contiene exactamente el general v3 y un escenario F5 v1. El
  general debe declarar `reference_path` relativa a su propio directorio, sin
  `..`, y la validación debe comprobar el SHA-256 de esos bytes FASTA antes del
  preflight de recursos;
  ausencia, lista, multiplicidad o versiones general v2/efectivo-manifiesto v4
  se rechazan expresamente.
- **REQ-VAL-55.** La validación de la matriz de frecuencias SNV debe comprobar
  el par TSV+JSON y sus SHA-256, referencia y coordenadas, coincidencia literal
  de `REF`, columnas y semántica `alt_af`, combinaciones población×ALT,
  duplicados, sumas multialélicas, filtrado global de ceros, IDs y orden,
  poblaciones, espectros no solapados, regiones no solapadas, reparto exacto o
  estocástico, perfiles, modelo Hardy-Weinberg o `F`, confirmaciones limitadas y
  aislamiento de subsemillas. Para el modo `exact` debe demostrar cantidades
  exactas por fila, estabilidad al reordenar la entrada, ausencia de asociación
  con la coordenada, aislamiento entre poblaciones, consumo cero para filas
  `fixed` o con cuota cero y separación entre el flujo de asignación y el de
  valor. Debe rechazar VCF y semánticas de frecuencia
  alternativas. Sobre corpus y generador independientes debe comparar matriz,
  frecuencias y genotipos esperados y realizados sin exigir que una muestra
  finita reproduzca exactamente las frecuencias objetivo. Con *indels* debe
  comprobar además la forma anclada, las bases, la normalización, los bordes y
  el umbral de cada fila *indel*; la agrupación en loci compuestos —con
  transitividad y sin contar como solape la mera adyacencia—; la suma por locus
  compuesto; el reparto por el resto de la matriz generada; la cota de
  REQ-IND-71 y la regla de tocar de REQ-IND-70. *Nota del 03/11/2026 (indels poblacionales): se añadió la última frase.*
- **REQ-VAL-56.** La validación F5 debe usar un oráculo independiente del
  constructor. Debe releer los siete TSV y reconstruir layout, elegibilidad,
  objetivo racional exacto, H×S, q, marginales, polaridades, D y `r²`; comprobar
  `max(q)`, 0,05 inclusivo, pares fijados, bins `not_applicable`, propuestas,
  terminación y mejor intento. Debe verificar los campos, IDs, clases, versiones,
  claves, orden, rutas, tamaños y SHA-256 normativos; recalcular IDs BLAKE3 y
  vectores RNG; detectar corrupción; y comprobar cuotas, F, fundadores intactos,
  identidades persistentes de copia y asignaciones por bloque separadas, los
  resúmenes genotípicos esperado/realizado/recontado de REQ-MAN-70, manifiestos
  de fallo y paridad Marimo→TOML→Rust sin reutilizar cachés del productor. Debe
  leer `truth.jsonl` v2 desde su enlace y reconstruir por sí solo cada copia,
  fase, pertenencia a subpoblación, locus, alelo, dosis y recuento fundador por
  locus×subpoblación; el recuento no puede consultar los siete TSV ni el estado
  del productor. Mutar por separado ruta, versión de
  proyección, tamaño y SHA-256 debe invalidar la publicación. También debe
  recomputar las cuatro auditorías físicas DTC-049 y las tres cotas de recursos,
  incluidas sus fronteras exactas, sin ejecutar un perfil de rendimiento.

- **REQ-VAL-57.** La validación interna debe poder **reproducir las decisiones
  de tartamudeo desde la semilla de la ejecución, sin reutilizar el código
  productor**, y comprobar sobre los FASTQ finales que las dos lecturas de cada
  pareja que cubren un mismo tracto muestran el mismo número de unidades. La
  reproducción debe además **atarse a los bytes publicados**: no basta con
  rederivar el flujo de decisiones, hay que comprobar que cada paso rederivado
  aparece escrito en el número de lecturas que le corresponde. Esta validación
  vale para escenarios **sin contaminación biológica**: con ella, las parejas
  publicadas dejan de ser las moléculas muestreadas y la correspondencia de uno
  a uno se rompe.
- **REQ-VAL-58.** Con `pcr`, la validación de cierre debe **contar sobre los
  FASTQ finales**, con los errores de secuenciación desactivados y la quimera a
  cero, el número de parejas cuyas secuencias R1 y R2 coinciden con las de otra,
  y comprobar que ese recuento es el de parejas duplicadas que el manifiesto
  declara realizadas. Y debe **rederivar desde la semilla, sin reutilizar el
  código productor**, las familias, las copias de los primeros ciclos y los
  tamaños de familia, atando lo rederivado a los **grupos de parejas idénticas
  escritos**. Un oráculo que leyera el histograma publicado en vez de
  rederivarlo sería un espejo y no podría fallar nunca. Vale para escenarios sin
  contaminación biológica, con curva de composición neutra y una sola clase de
  eficiencia, y el validador debe **comprobar ese alcance en el documento
  publicado antes de empezar**.
- **REQ-VAL-59.** La reproducibilidad del recorrido técnico debe estar anclada a
  una **huella congelada** de artefactos publicados por un escenario sin
  amplificación, y no solo a la comparación de dos ejecuciones del mismo
  binario. Dos ejecuciones del mismo binario se mueven juntas ante cualquier
  cambio que afecte a las dos, de modo que una comparación entre ellas es una
  **simetría** y no una identidad; se midió que una edición de una sola línea
  del muestreador reescribía los FASTQ y los manifiestos de un escenario sin
  amplificación con la batería entera en verde.

### 4.7. Manifiestos de la ejecución y de sus eventos

Los manifiestos son ficheros estructurados de salida que registran lo que el
sistema utilizó y generó. La raíz contiene el manifiesto general de la ejecución
y cada evento explícito tiene además el suyo, aunque solo materialice verdad o
VCF y no constituya un experimento de secuenciación.

- **REQ-MAN-01.** El sistema debe generar un manifiesto general para cada
  ejecución y un manifiesto adicional para cada evento explícito.
- **REQ-MAN-02.** El manifiesto debe ser un fichero estructurado y legible por el
  programa.
- **REQ-MAN-03.** El manifiesto debe identificar cuál de las tres vías de
  creación se utilizó.
- **REQ-MAN-04.** El manifiesto debe registrar el nombre o la ruta del fichero
  general y de cada fichero de configuración poblacional utilizado, incluida la
  ruta de la copia guardada en el directorio de resultados.
- **REQ-MAN-05.** El manifiesto debe conservar los parámetros realmente
  aplicados, incluida la ploidía global y las sustituciones efectivas por
  cromosoma o *scaffold*, el modo de creación de los cambios y los
  parámetros propios de la vía utilizada. También debe registrar la semilla
  usada, si fue suministrada o generada automáticamente, y la versión del
  programa.
- **REQ-MAN-06.** El manifiesto debe indicar si la referencia inicial fue
  simulada o suministrada. Si fue suministrada, debe registrar la procedencia
  original del FASTA y el nombre o la ruta de la copia utilizada desde el
  directorio de resultados.
- **REQ-MAN-07.** El manifiesto debe registrar cada referencia, su referencia de
  origen cuando sea derivada y los cambios aplicados para obtenerla.
- **REQ-MAN-08.** El manifiesto debe registrar los nombres o las rutas de los
  archivos generados.
- **REQ-MAN-09.** El manifiesto debe registrar las referencias de mapeo
  seleccionadas e identificar el conjunto independiente generado para cada una.
- **REQ-MAN-10.** El manifiesto debe distinguir los valores globales de los
  parámetros de generación aleatoria, los valores específicos definidos para
  individuos declarados y existentes antes de la simulación y el valor efectivo
  aplicado a cada individuo afectado por una sustitución. También debe distinguir los valores definidos para el
  genoma, el cromosoma o *scaffold* y la región, y el valor efectivo resultante
  de aplicar REQ-CONF-116 a REQ-CONF-123. Para cada clase de
  variante debe registrar si se utilizó una cantidad media esperada o una
  densidad y, en el segundo caso, si la densidad se expresó por base, kilobase o
  megabase. También debe registrar si se aplicó una distribución espacial
  uniforme o se configuraron regiones, incluidas las regiones con densidad
  cero.
- **REQ-MAN-11.** Para cada clase de variante, ámbito general o región e
  individuo al que corresponda, el manifiesto debe registrar la cantidad media
  esperada, el número realizado o sorteado, el número aceptado antes de un
  posible fallo y el número finalmente activo, junto con la distribución
  Poisson y su media efectiva.
- **REQ-MAN-12.** Para cada región configurada, el manifiesto debe registrar la
  referencia estructural, el cromosoma o *scaffold* y el intervalo indicados.
  Esta procedencia no debe convertirse en una correspondencia entre registros
  de VCF generados contra referencias diferentes.
- **REQ-MAN-13.** Para cada objetivo de frecuencia alélica poblacional, el
  manifiesto debe registrar la frecuencia objetivo, las restricciones de
  presencia, ausencia, genotipo o dosis fijadas para individuos concretos y la
  frecuencia realizada. Debe identificar el modo probabilístico o controlado.
  En el primero debe distinguir valores esperados y realizados; en el segundo,
  C, vector de objetivos y recuentos, desviación global, tolerancia, modelo de
  distribución entre individuos y resultado. Si hubo empate, debe registrar las
  soluciones candidatas, la elección y la semilla o flujo utilizado.
- **REQ-MAN-14.** Para una ejecución evolutiva, el manifiesto debe registrar las
  fases en su orden de ejecución, su duración en generaciones y los parámetros
  efectivos aplicados en cada fase, incluidas sus sustituciones temporales.
- **REQ-MAN-15.** Para cada muestreo evolutivo, el manifiesto debe registrar el
  evento, la generación, el número o la proporción solicitados, los individuos
  seleccionados y la semilla o el flujo aleatorio que corresponda. También debe
  indicar el estado genotípico y los metadatos conservados, si se solicitaron
  salidas adicionales y cuáles fueron los BAM, CRAM o VCF generados.
- **REQ-MAN-16.** El manifiesto debe enumerar individualmente a cada individuo
  cuyo estado completo se materialice y a todos los individuos de familias y
  poblaciones segregantes. Para cada uno debe relacionar identificador estable,
  generación de origen, parentales cuando existan, observaciones y archivos.
  Las generaciones evolutivas no materializadas deben aparecer mediante sus
  resúmenes, no mediante listas individuales completas. Debe distinguir los
  identificadores de individuo, evento de muestreo y conjunto.
- **REQ-MAN-17.** En una ejecución evolutiva, el manifiesto debe registrar la
  trayectoria configurada de N objetivo y, por generación, fase o tramo, N
  objetivo, intentos, éxitos, fallos por causa, N realizado, desviación y aviso.
  Debe registrar Ne realizado o «no evaluable» con causa, sin Ne objetivo ni
  desviación asociada. Debe hacerlo para la población completa y para cada
  subpoblación cuando corresponda.
- **REQ-MAN-18.** El manifiesto debe registrar la estructura de subpoblaciones, sus
  identificadores y parámetros, la pertenencia de los individuos por generación
  u observación y las migraciones direccionales configuradas y realizadas. Para
  cada fase debe registrar el modo proporcional o exacto y, por ruta, el método
  de selección, los valores solicitados y realizados y los individuos migrantes.
  Por subpoblación debe registrar los tamaños reproductores antes y después de
  migrar y el N objetivo de su descendencia.
- **REQ-MAN-19.** Para cada división, fusión, fundación o extinción, el manifiesto
  debe registrar el evento configurado, la generación, las subpoblaciones e
  individuos implicados, las relaciones de origen y destino y el resultado
  realizado. Cuando coincidan varios eventos demográficos, debe registrar su
  orden explícito y el estado recibido y producido por cada uno. En una división
  debe conservar el reparto completo de fundadores y su modo o regla y, por
  hija, los progenitores recibidos, N objetivo y N
  realizado. En una fusión debe conservar la procedencia individual y
  haplotípica, el fin de los orígenes, el tamaño del conjunto reproductor, N
  objetivo y N realizado, el modo de contribución, los pesos o recuentos
  parentales objetivo y realizados por origen y la ascendencia genómica
  realizada. En una fundación debe conservar los transferidos, los
  individuos restantes en el origen, el tamaño del conjunto fundador, N objetivo
  y N realizado de la nueva subpoblación. En una extinción debe
  enlazar el historial y las salidas previas y distinguir si fue planificada o
  causada por N realizado igual a 0. En este último caso debe registrar el valor
  efectivo de la política de extinción, su ámbito y si procedía del valor global
  o de una sustitución. Cada evento no ejecutado por una extinción por resultado
  debe conservar su definición completa, todas las subpoblaciones requeridas,
  las ausentes y la cadena de causas hasta la extinción original, incluido
  cualquier resultado intermedio que no llegó a crearse. Una recolonización debe enlazar la
  subpoblación nueva con el ámbito recolonizado sin unir sus identificadores ni
  sus historias.
- **REQ-MAN-20.** El manifiesto debe registrar qué procesos evolutivos estuvieron
  activos, desactivados o no aplicables y los parámetros y valores efectivos
  aplicados por fase, generación y subpoblación cuando corresponda. Cada proceso
  omitido debe conservar su etapa fija y la causa de omisión.
- **REQ-MAN-21.** El manifiesto debe registrar el orden efectivo en que se
  aplicaron las ocho etapas de cada generación, que siempre debe ser el orden
  fijo de REQ-REP-24. Debe distinguir en cada etapa lo aplicado de lo omitido
  por estar desactivado o no ser aplicable, y registrar por separado el orden
  interno explícito de los eventos demográficos cuando haya varios.
- **REQ-MAN-22.** El manifiesto debe registrar si se usó una tasa uniforme o un
  mapa de recombinación, la referencia estructural, las tasas, el mapa y los
  parámetros efectivos y los resúmenes generacionales de recombinación. Para cada
  individuo y evento debe registrar el grupo aplicable, cuando exista, y el
  perfil general o específico que se utilizó efectivamente. El manifiesto debe
  conservar también la pertenencia única de cada individuo a su grupo de
  recombinación.
- **REQ-MAN-23.** Para cada parental de una familia o población segregante, el
  manifiesto debe distinguir si se referenció un individuo ya disponible o se
  definió en el fichero poblacional, y conservar su identificador, referencia,
  genotipo faseado por copia y linaje. Para un parental expreso debe conservar
  los cambios declarados, la copia o copias asignadas y que lo no declarado
  mantuvo el estado de referencia.
- **REQ-MAN-24.** Para cada grafo de cruces, el manifiesto debe registrar los
  eventos, su orden realizado, sus parentales o fuentes y sus descendientes,
  usando los identificadores estables de eventos e individuos. Si un individuo
  alimenta varias ramas, debe enlazar todos los eventos con la misma identidad y
  distinguir los gametos y descendientes nuevos producidos en cada uno.
- **REQ-MAN-25.** Para cada selección de descendientes como parentales
  posteriores, el manifiesto debe registrar la población candidata, los
  identificadores o las condiciones aplicadas, su combinación lógica, la
  semilla o flujo aleatorio cuando corresponda y los individuos elegibles y
  seleccionados. Debe distinguir número exacto de proporción. En el segundo
  caso debe registrar las proporciones solicitada y realizada.
- **REQ-MAN-26.** Para cada población intermedia de cruces, el manifiesto debe
  identificar el estado genotípico y los metadatos conservados de todos sus
  individuos y enumerarlos individualmente, si se solicitaron salidas
  adicionales y cuáles fueron los BAM, CRAM o VCF generados.
- **REQ-MAN-27.** El manifiesto o el estado genotípico trazable debe conservar la
  fase, los haplotipos y el origen de los segmentos heredados o recombinados. El
  manifiesto debe registrar cada limitación de representación en un VCF, su causa
  y el complemento que conserva sin pérdida la fase y la verdad afectadas.
- **REQ-MAN-28.** El manifiesto debe registrar el umbral efectivo que distinguió
  *indels* de variantes estructurales en inserciones y deleciones.
- **REQ-MAN-29.** Para las repeticiones en tándem, el manifiesto debe registrar los loci
  y parámetros configurados, su procedencia concreta o aleatoria, el motivo,
  unidad, copias o longitud y los objetivos de pureza y variabilidad. También
  debe conservar los valores realizados de pureza, interrupciones y variabilidad
  por haplotipo, individuo o población cuando corresponda. *Nota del
  01/11/2026:* con la sección de microsatélites, los loci **detectados** se
  registran en el catálogo y en la tabla de alelos, enlazados desde la
  configuración efectiva y listados con su huella en el manifiesto general
  (REQ-MAN-98), y no dentro del manifiesto (decisión del responsable del
  29/10/2026, concretada el 01/11/2026; DTC-035).
- **REQ-MAN-30.** Para cada mutación de repetición en tándem, el manifiesto debe
  registrar el modelo escalonado simple, la tasa y el sesgo efectivos, el locus
  y haplotipo afectados y si añadió o eliminó exactamente una unidad completa.
  Cuando estén activadas, debe registrar por separado las modificaciones internas
  de interrupciones, pureza o motivo.
- **REQ-MAN-31.** Cuando exista un fichero complementario de verdad, el
  manifiesto debe enlazarlo con el VCF, la referencia de mapeo y el conjunto
  correspondientes y conservar los identificadores locales de los casos y sus
  relaciones uno-a-varios con los registros VCF. Debe registrar exactamente una
  entrada por caso con pérdida de detalle, sin usar el manifiesto para almacenar
  el detalle que corresponde al complemento. Esos identificadores son locales
  al conjunto y no deben enlazar variantes entre referencias.
- **REQ-MAN-32.** El manifiesto debe distinguir las salidas mínimas, las
  activadas de forma predeterminada, las solicitadas expresamente y las
  desactivadas, y registrar todos los archivos generados para satisfacerlas.
- **REQ-MAN-33.** El manifiesto debe registrar las estimaciones previas de
  volumen, almacenamiento, memoria y tiempo, las advertencias emitidas y, cuando
  pueda medirse, el consumo real de la ejecución. Para duplicaciones debe incluir
  el máximo local efectivo, si se elevó sobre el valor predeterminado, el
  presupuesto de recursos configurado y el resultado de compararlo con la
  estimación previa. La estimación debe incluir el contrato obligatorio de
  trazabilidad y dejar constancia de cualquier rechazo previo por no poder
  producirlo, sin registrar un nivel reducido alternativo.
- **REQ-MAN-34.** Para cada conjunto y cada FASTQ, el manifiesto debe registrar
  el modo realista, la tecnología, el perfil, los parámetros efectivos y la
  semilla o el flujo aleatorio aplicable. El etiquetado del modo directo queda
  aplazado en DTF-051.
- **REQ-MAN-35.** Para cada FASTQ final generado, el manifiesto debe registrar
  sus hashes y tamaños, muestras, perfil y resumen agregado de procedencia. No
  incluye un fichero ni vínculos por lectura; relaciona cada conjunto con sus
  FASTQ y los recursos técnicos que se activen en fases posteriores.
- **REQ-MAN-36.** Para cada evento con alineamientos, el manifiesto debe registrar el
  nombre y la versión del único mapeador, el comando efectivo completo y sus
  parámetros, cada referencia y los FASTQ usados. Cuando se use minimap2, debe
  distinguir el *preset*, los valores predeterminados y las sustituciones de la
  configuración.
- **REQ-MAN-37.** En F4, el manifiesto debe registrar el objetivo de cobertura
  común, las coberturas WGS básica y final del FASTQ, por biblioteca y muestra,
  y el denominador utilizado. No admite sustituciones por individuo, cromosoma,
  *scaffold* o región. La cobertura alineada observada se añade cuando exista
  mapeo en DTF-055 y no se presenta como objetivo.
- **REQ-MAN-38.** Para cada fuente contaminante, el manifiesto debe registrar su
  identificador y origen, la fracción objetivo, la fracción realizada y los
  recuentos de lecturas o parejas propias retiradas y contaminantes incorporadas,
  además de la semilla o flujo aleatorio de selección. En datos *paired-end*,
  debe registrar las parejas completas como unidad.
- **REQ-MAN-39.** F4 rechaza una fuente contaminante externa y no crea su copia
  ni entrada de manifiesto. Cuando esa capacidad se incorpore desde DTF-052, el
  manifiesto identificará la fuente, ubicación original, copia utilizada,
  resultado de validación, integridad y relación con la selección y su semilla o
  flujo aleatorio.
- **REQ-MAN-40.** Para la contaminación técnica de F4, el manifiesto debe
  registrar la tanda, bibliotecas, muestras y sus UDI `i7+i5`, la tasa de
  *index hopping*, los errores simulados y las cantidades realizadas de parejas
  reasignadas, sin asignar o filtradas. No conserva procedencia individual ni
  declara estrategias de índice distintas de UDI.
- **REQ-MAN-41.** El manifiesto debe registrar para cada FASTQ final sus hashes,
  tamaños y ausencia de FASTQ limpio adicional o fichero de procedencia. Debe
  resumir las parejas contaminantes, reasignadas, descartadas o sin asignar por
  muestra, causa y origen/destino cuando corresponda.
- **REQ-MAN-42.** Para los errores de secuenciación de F4, el manifiesto debe
  registrar la tecnología, perfil y versión, sus tipos de error, y los ajustes
  globales efectivos por mate. No admite ni registra valores por individuo,
  cromosoma, *scaffold* o región.
- **REQ-MAN-43 (retirado).** Registro en el manifiesto de entradas y resultados
  de calibración empírica; capacidad aplazada fuera de v1.
- **REQ-MAN-44 (retirado).** Enlace desde el manifiesto a un fichero de perfil
  empírico; artefacto excluido de v1.
- **REQ-MAN-45.** En F4, el manifiesto declara la preparación y, con `pcr`, los
  parámetros efectivos y los recuentos agregados de familias, parejas, parejas
  duplicadas, fracción realizada de duplicados, histograma de tamaños de
  familia, familias truncadas al final e intentos de composición totales y
  agotados. Con `pcr_free` declara duplicados PCR no aplicables. Los ópticos son
  cero en los dos casos.
- **REQ-MAN-94.** Con `pcr`, el manifiesto de evento registra además la
  **cota** de operaciones y de memoria derivada de la configuración y de la
  geometría conocidas antes de abrir el primer ámbito aleatorio, marcada como
  valor **calculado sin ejecutar** y no como medida, junto con el número de
  pasadas que el recorrido hace sobre cada biblioteca. La cota se **publica, no
  se impone**: la fase de secuenciación nunca ha tenido control de recursos.
- **REQ-MAN-46.** El marcado de duplicados queda aplazado en DTF-055 y DTF-056.
- **REQ-MAN-47.** En F4, el manifiesto declara adaptadores desactivados y
  recuento cero; toda solicitud de activarlos se rechaza. El perfil de
  fragmentos cortos y sus parámetros o lecturas afectadas quedan en DTF-054.
- **REQ-MAN-48.** En F4, el manifiesto declara la relación de composición como
  `neutral` o `curve`, y con `curve` publica la curva efectiva. La intensidad,
  la combinación con cobertura y las métricas de corrección GC quedan aplazadas
  en DTF-056.
- **REQ-MAN-49.** La identificación de regiones para baja mapeabilidad, su
  relación con repeticiones o variantes estructurales y el mapeador, referencia
  y MAPQ observados quedan aplazados en DTF-055.
- **REQ-MAN-50.** El manifiesto de categorías y MAPQ de alineamientos directos
  queda aplazado en DTF-051.
- **REQ-MAN-51.** Para las lecturas quiméricas, el manifiesto debe registrar el
  perfil, la frecuencia predeterminada o sustituida y la cantidad realizada. No
  enlaza una verdad individual de fragmentos o puntos de unión en F4.
- **REQ-MAN-52.** El manifiesto de anomalías *paired-end* observables queda
  aplazado en DTF-055. F4 no publica tasas ni cantidades de esas anomalías.
- **REQ-MAN-53.** El manifiesto debe registrar cada grupo de lectura, su muestra
  o individuo, biblioteca, tanda, plataforma o tecnología, parámetros
  efectivos y archivos asociados mediante los mismos identificadores usados en
  FASTQ y, cuando exista mapeo, BAM o CRAM. Debe relacionar todos los grupos
  del individuo con su único BAM o CRAM final dentro de cada conjunto y
  referencia de mapeo. Debe enlazar cada FASTQ final separado con su grupo de
  lectura y con el BAM o CRAM final de destino cuando corresponda.
- **REQ-MAN-54.** El manifiesto debe identificar la única tecnología de cada
  evento técnico, su única tanda, su única biblioteca por individuo y su perfil
  y mapeo compatibles. Debe enlazar los eventos que usen las mismas muestras y verdad
  genotípica sin mezclar sus archivos. Debe registrar el identificador y la
  versión exactos del perfil, incluidos la química y el procesamiento cuando
  formen parte de la definición tecnológica.
- **REQ-MAN-55.** Para cada CRAM, el manifiesto debe registrar el identificador,
  la ubicación y las comprobaciones de integridad de la copia FASTA exacta usada
  para mapearlo. Las cabeceras y el manifiesto no deben permitir asociar el CRAM
  con otra referencia.
- **REQ-MAN-56.** Para cada BAM o CRAM final, el manifiesto debe registrar el
  formato, el orden efectivo, el tipo y la ubicación del índice y el resultado
  de la validación de compatibilidad entre alineamiento, índice y referencia.
- **REQ-MAN-57.** El manifiesto debe relacionar el único VCF multimuesta de cada
  conjunto con su referencia y con todos sus individuos, usando exactamente los
  mismos identificadores de muestra que las demás salidas.
- **REQ-MAN-58.** Para cada VCF de verdad, el manifiesto debe registrar el orden,
  si se entregó comprimido con BGZF o como texto, el tipo y la ubicación del
  índice cuando corresponda y el resultado de validar VCF, compresión, índice,
  cabecera y referencia.
- **REQ-MAN-59.** El manifiesto debe enlazar cada resultado estructurado de la
  validación interna con los FASTQ, BAM o CRAM, muestras, grupos de lectura y
  conjuntos comprobados, y resumir las desviaciones detectadas y sus
  explicaciones registradas. Para cada resultado estadístico debe conservar el
  ámbito, el objetivo o valor esperado, el valor realizado, el tamaño de muestra
  o número de unidades observadas, las desviaciones absoluta y relativa y la
  explicación o los parámetros pertinentes. Si no se pudo calcular, debe
  registrar «no evaluable» y la causa. También debe identificar los conjuntos
  que no se marcaron como completos por una incoherencia determinista.
- **REQ-MAN-60.** Para cada biblioteca WGS de F4, el manifiesto debe registrar
  **la preparación de la biblioteca**, el objetivo original de cobertura, el
  número de parejas derivado y realizado, la **cobertura de moléculas
  distintas** cuando la preparación sea amplificada, y el perfil y las
  sustituciones aplicados.
- **REQ-MAN-61.** El manifiesto debe registrar la definición de cobertura usada,
  la referencia estructural y la longitud haploide del denominador, la cobertura
  objetivo, la WGS básica anterior a sesgos y artefactos, la final del FASTQ con
  bases propias y contaminantes separadas y la alineada observada por cada
  referencia de mapeo. Cuando pueda medirse, debe desglosar también la cobertura
  por cromosoma y copia o haplotipo. La cobertura alineada no debe etiquetarse
  como objetivo.
- **REQ-MAN-62.** En F4, para la contaminación el manifiesto debe registrar el
  rango, el porcentaje sorteado, los donantes elegibles y los aportes realizados
  por donante, los límites comprobados y, por fuente y mecanismo, parejas propias
  retiradas, contaminantes incorporadas, transferidas, descartadas, totales
  finales y cobertura final. Matriz dirigida, pesos y reparto optimizado quedan
  aplazados en DTF-052.
- **REQ-MAN-63.** F4 no genera ni enlaza eventos de control porque solo admite
  un evento. Tras DTF-050, el manifiesto deberá enlazar un control sin
  degradaciones con su evento relacionado mediante verdad, referencias, muestras
  biológicas y relación experimental, manteniendo separados sus archivos y
  subsemillas.
- **REQ-MAN-64.** El manifiesto debe enlazar el historial resumido de cada
  generación y registrar N objetivo heredado o modificado, intentos, éxitos y
  fallos por causa, N realizado, desviación y aviso, y la transición en que el
  objetivo determinó la descendencia. Debe registrar Ne realizado o «no
  evaluable» con causa, apareamientos, progenitores con descendencia,
  descendientes y estados genotípicos completos conservados.
- **REQ-MAN-65.** Debe registrar la tasa de autofecundación, sus valores
  esperados y realizados, la referencia, secuencia, coordenada e identificador
  del único SNP seleccionado, sus dosis, valores genéticos, valores del carácter, función de
  aptitud, aptitudes antes y después de normalizar,
  supervivientes, extinciones, el modo y los valores de migración solicitados y
  realizados por ruta y las rutas individuales. Debe registrar que el valor del
  carácter coincidió con el valor genético y que no se usó componente ambiental
  ni heredabilidad.
  También debe registrar el sentido direccional elegido y los parámetros
  efectivos de la función.
- **REQ-MAN-66.** Debe registrar las tasas y espectros de mutación, eventos
  realizados, mutaciones de novo por haplotipo, transmisión y orden efectivo de
  procesos de cada generación. Por clase y ámbito debe incluir tasa efectiva,
  oportunidades válidas, media Poisson y recuentos sorteado, aceptado y activo.
  Para `N` debe incluir las oportunidades excluidas por necesitar una base
  concreta y distinguirlas de los intervalos estructurales que la conservaron.
- **REQ-MAN-67 (retirado).** La primera versión no genera ni enlaza catálogos,
  copias, familias, mecanismos ni metadatos específicos de TE.
- **REQ-MAN-68.** Debe registrar el modo y unidades de recombinación, los mapas
  completos o tasas efectivas, los estados estructurales canónicos comparados,
  los individuos o parejas excluidos por incompatibilidad, los bivalentes
  formados y los entrecruzamientos realizados en los resúmenes generacionales.
  Para cada secuencia debe registrar su clasificación
  como cromosoma o *scaffold*, si se aplicó el mínimo de un entrecruzamiento y,
  en los *scaffolds*, la unidad y el umbral efectivos y su procedencia general o
  específica. Para los individuos muestreados debe enlazar la salida detallada
  de puntos, segmentos, haplotipos transmitidos, copia haplotípica fundadora y
  capas de mutación de novo.
- **REQ-MAN-69.** Debe identificar las entradas, comprobaciones, perfiles,
  herramientas, versiones, parámetros efectivos y dependencias relevantes para
  regenerar decisiones, y declarar por separado los niveles de reproducibilidad
  biológica, técnica aleatoria, semántica y binaria de REQ-CONF-111 a
  REQ-CONF-115. Para cada nivel debe indicar si está garantizado, no garantizado
  o no es aplicable, las condiciones comprobadas y la compatibilidad entre
  versiones cuando exista sin presuponerla.
- **REQ-MAN-70.** Cuando se use el modelo de equilibrio de Hardy-Weinberg o F
  para inicializar una población, debe registrar la ploidía, las frecuencias
  alélicas de entrada y realizadas y las probabilidades, frecuencias y recuentos
  genotípicos esperados y realizados por locus y población o subpoblación, más
  un recuento independiente reconstruido desde la proyección fundadora publicada
  en `truth.jsonl`, sin reutilizar acumuladores ni recuentos del productor. Los
  vectores por dosis deben incluir probabilidades, frecuencias y recuentos
  esperados, frecuencias y recuentos realizados y frecuencias y recuentos
  recontados; los recuentos esperados pueden ser fraccionarios y los realizados
  y recontados deben ser enteros. Debe enlazar la fuente del recuento y exigir
  igualdad entre realizado y recontado. En F5, cada copia y cada genotipo
  publicados identifican estructuradamente `population_id`; el lector agrupa
  exclusivamente los registros de `truth.jsonl` por
  `site_id`×`population_id`, resuelve sus portadores y vuelve a calcular las
  dosis sin consultar TSV, manifiesto ni acumuladores del productor. Si se
  usa F en diploides, debe registrar su objetivo y el F realizado por
  subpoblación y generación, incluidas estimaciones negativas. Para ploidía 1 o
  mayor que 2 debe registrar F realizado como «no aplicable». Debe identificar
  HWE, F diploide o distribución explícita y, en el modo controlado, distinguir
  los recuentos alélicos fijados de la distribución genotípica aleatoria
  condicionada.
- **REQ-MAN-71.** Para cada población inicial, debe registrar si se usó
  asignación independiente o bloques con LD. Cuando se configure LD, debe
  registrar los bloques, su especificación objetivo, las frecuencias conjuntas
  realizadas, las frecuencias alélicas derivadas y la fase de los haplotipos
  generados. Si se aportaron frecuencias alélicas para validación, debe registrar
  sus discrepancias y la tolerancia aplicada. También debe identificar el modo
  probabilístico o controlado y, en el segundo, C, los recuentos haplotípicos y
  su distribución condicionada entre individuos.
- **REQ-MAN-72.** La raíz de una ejecución con eventos debe contener un
  manifiesto general que enlace la configuración resuelta, las referencias y
  recursos comunes, las subsemillas y el manifiesto propio de cada evento.
- **REQ-MAN-73.** Cada evento debe tener un directorio y un manifiesto propios.
  Este manifiesto debe registrar su identificador, selección de individuos,
  referencias, subsemilla y salidas solicitadas, generadas, omitidas o fallidas.
  Cuando el evento genere FASTQ, BAM o CRAM debe registrar que constituye su
  único experimento de secuenciación, su tecnología, perfil, tanda y la
  biblioteca única de cada individuo; cuando genere alineamientos debe registrar
  además su mapeador único. Un evento que solo materialice verdad o VCF no debe
  contener esos campos técnicos como si se hubieran aplicado.
- **REQ-MAN-74.** Dentro de un evento, el manifiesto debe separar los resultados
  por referencia de mapeo y relacionar cada BAM, CRAM o VCF exclusivamente con
  su conjunto. Debe conservar los identificadores biológicos de muestra, sin
  crear correspondencias entre las variantes de conjuntos diferentes.
- **REQ-MAN-75.** Las referencias y sus índices deben almacenarse una sola vez
  entre los recursos comunes de la ejecución. Los manifiestos de evento deben
  referenciarlos mediante su ruta y un identificador verificable, sin crear
  copias redundantes dentro de cada evento.
- **REQ-MAN-76.** El manifiesto general y cada manifiesto de evento deben incluir
  sumas de comprobación de todos los ficheros que enlazan, incluidas las copias
  utilizadas de configuraciones y entradas, y el algoritmo utilizado.
  El sistema debe comprobar esas sumas antes y después de exportar un evento.
  El algoritmo concreto se decidirá durante la planificación de la
  implementación.
- **REQ-MAN-77.** Los identificadores de grupo de lectura deben ser únicos en
  toda la ejecución y distinguir evento, biblioteca y tanda. El
  manifiesto debe relacionarlos de forma coherente con FASTQ, BAM o CRAM y
  procedencia, mientras `SM` conserva el identificador biológico del individuo.
- **REQ-MAN-78.** Si el mismo individuo participa en varios eventos, el
  manifiesto general debe enlazar cada observación con el mismo identificador
  biológico y la misma verdad genotípica, fase y ascendencia, y con las
  subsemillas y salidas técnicas independientes de cada evento.
- **REQ-MAN-79.** Para variantes pequeñas explícitas solapadas, el historial
  estructurado debe registrar el orden, el marco de coordenadas anterior a cada
  evento, las relaciones con la referencia o los segmentos identificados y el
  estado final activo, modificado o eliminado. El manifiesto debe enlazar este
  historial con la verdad final y, cuando exista, con el VCF y su complemento.
- **REQ-MAN-80.** El manifiesto de cada muestreo debe enlazar por separado su
  resumen poblacional y su resumen muestral. Para cada uno debe indicar el
  ámbito, la generación, la población o subpoblación, los individuos o el número
  de individuos usados y la procedencia de cada frecuencia alélica,
  heterocigosidad, F, N y Ne. No debe agrupar ambos ámbitos bajo una etiqueta
  común que permita confundirlos.
- **REQ-MAN-81.** Para cada conjunto de frecuencias o probabilidades que deba
  sumar 1, el manifiesto debe registrar la suma y los valores originales, la
  tolerancia general efectiva, la decisión aplicada y, cuando se normalice, la
  suma y los valores finales. Debe identificar por separado cualquier tolerancia
  específica que se haya aplicado con otra finalidad.
- **REQ-MAN-82.** Para cada división, fundación, migración o selección de
  descendientes, el manifiesto debe registrar la regla del catálogo común, sus
  condiciones y combinación lógica, la cantidad exacta o proporción solicitada,
  los elegibles, la semilla cuando corresponda, los seleccionados y la cantidad
  o proporción realizada.
- **REQ-MAN-83.** El manifiesto general y cada manifiesto de evento deben
  registrar los estados incompleto, completo o fallido que correspondan a la
  ejecución, el evento, cada conjunto y cada artefacto. Para todo fallo deben
  enlazar el diagnóstico y distinguir los resultados publicados y validados de
  los temporales, incompletos o fallidos.
- **REQ-MAN-84.** El manifiesto debe indicar qué estados genotípicos completos se
  materializaron conforme a REQ-SAL-02, qué generaciones conservaron solo un
  historial resumido y qué configuraciones o muestreos solicitaron
  materializaciones adicionales. No debe describir un resumen como si fuera un
  estado genotípico completo ni declarar un nivel configurable o una degradación
  automática de trazabilidad.
- **REQ-MAN-85.** Para cada receptora de F4, el manifiesto debe registrar el
  número de parejas limpias, porcentaje sorteado, objetivo entero derivado,
  donantes elegibles, aportes realizados y subsemillas aplicables, todo como
  recuentos agregados por receptora, donante y mecanismo. No conserva
  identificadores ni vínculos de origen de parejas individuales. La conversión
  conjunta, matriz y optimización de objetivos quedan en DTF-052.
- **REQ-MAN-86.** Para cada secuencia FASTA, el manifiesto o la salida
  estructurada de referencias debe conservar el identificador formado por el
  primer elemento de la cabecera y la descripción completa restante, además del
  resultado de validar el alfabeto A, C, G, T y N.
- **REQ-MAN-87.** El manifiesto debe registrar, por referencia, biblioteca y
  operación pertinente, el número o la proporción de `N`, sus exclusiones de
  oportunidades, los fragmentos sin bases conocidas y la comprobación de que
  no se resolvió ni se creó ninguna `N` de forma implícita. Debe enlazar los
  casos VCF que necesiten complemento para conservarla sin pérdida.
- **REQ-MAN-88.** El manifiesto y la configuración efectiva deben registrar,
  para cada valor sustituido, el parámetro y objeto, la regla ganadora, sus
  selectores y su procedencia. Una ejecución rechazada por máximas incomparables
  debe conservar esa misma información para todas las reglas máximas en el
  diagnóstico de admisión. Cuando una fase propietaria use relaciones
  jerárquicas, el manifiesto debe enlazar la procedencia real que esa fase haya
  definido; F1 no crea una evidencia de dominio sintética para relaciones que
  todavía no existen.
- **REQ-MAN-89.** Para cada referencia reducida, el manifiesto debe registrar
  los IDs de origen y derivado, rutas y SHA-256 de ambos FASTA, tamaño elegible,
  `region_size_bases`, modalidad y valor del objetivo, número exacto de bases
  derivadas, semilla raíz, subsemilla y versión de la selección.
- **REQ-MAN-90.** El manifiesto debe enlazar el mapa completo de coordenadas de
  cada referencia reducida, registrar su clase, versión, ruta, tamaño y SHA-256
  y permitir comprobar qué cromosomas de origen se incluyeron u omitieron y si
  se utilizó el único fragmento residual permitido.
- **REQ-MAN-91.** La creación desde frecuencias SNV debe registrar si la matriz
  fue suministrada, generada o reutilizada; rutas, clases, versiones, tamaños y
  SHA-256 del TSV, JSON y referencia; poblaciones disponibles y seleccionadas;
  parámetros declarados y efectivos de candidatos, Poisson/densidad, espacio,
  sustituciones y frecuencias; fuente, filtros y versión de perfiles; semilla,
  catálogo/versión de derivación, ámbitos, subsemillas y versiones de cada
  algoritmo consumidor; modelo Hardy-Weinberg o `F`; loci sorteados, descartes
  globales, loci activos y repartos antes/después; frecuencias y genotipos
  esperados y realizados; y toda autorización de genotipo incompatible o matriz
  vacía. Con *indels*, registra además el tramo de cada locus compuesto, la
  auditoría del reparto por el resto (frecuencias sorteada y efectiva de cada
  alelo), los parámetros declarados y efectivos de la tabla de *indels* con la
  **cita y los avisos** de la fuente de sus valores por omisión (REQ-CONF-129), las filas que
  absorbió un microsatélite (que salen de las estadísticas por locus) y las
  **limitaciones declaradas** del generador: no da preferencia a homopolímeros
  ni repeticiones porque esa variación pertenece al modelo de microsatélites; en
  un genoma simulado solo varían los tractos plantados; y los tramos repetidos
  por debajo del suelo de copias de la detección (REQ-REF-39) no varían por
  deslizamiento ni reciben preferencia, aunque en datos reales concentran buena
  parte de los *indels* de 1 pb (Montgomery y col., 2013). *Nota del 03/11/2026 (indels poblacionales): se añadió la frase sobre los indels.*
- **REQ-MAN-92.** F5 debe registrar escenario, referencia, subpoblaciones,
  la semilla como `f5.seed` hex64 idéntica a la raíz efectiva/general, los cinco
  perfiles, máscara, elegibles, objetivo racional/layout, marginales,
  distribución haplotípica, D/`r²`, signos, límites, intentos y mejor resultado,
  modo por bloque×subpoblación, cuotas, F realizado/ploidía, probabilidades,
  frecuencias y recuentos genotípicos esperado/realizado/recontado por
  locus×subpoblación, y catálogos RNG/ID. En éxito debe enlazar
  exactamente los siete TSV F5, en el orden normativo, por ID, clase, versión,
  ruta, tamaño y SHA-256, sin duplicar filas. En fallo controlado debe enlazar solo
  `f5-failure.json` y no presentar temporales como artefactos biológicos. No debe
  registrar panel, mapa, cruce, mosaico ni segmento recombinante. En éxito debe
  enlazar además, en el campo separado `truth`, la proyección fundadora
  `outputs/truth.jsonl` con clase `truth_jsonl`, esquema v2, versión de
  proyección `f5-founder-truth-projection-v2`, tamaño y SHA-256. La v2 exige
  identidad estructurada de escenario, subpoblación, copia fundadora, bloque y
  sitio; `truth.jsonl` v1 permanece histórico e inmutable. Configuración
  efectiva y manifiesto deben materializar las cuatro auditorías DTC-049 con
  tolerancia, orden/algoritmo, valores, suma y delta antes y después, y las tres
  cotas/límites del preflight de recursos junto con bases de referencia
  procesadas, número de tramos elegibles, `S_bound`, bins, filas de
  perfil/normalización/TSV/JSON y las tres aportaciones ajenas F5; no basta un
  nombre de algoritmo o un hash que impida auditar los valores.
Los manifiestos usan JSON y los esquemas versionados de DTC-035; DTC-089 fija
el objeto y los enlaces F5. Cambiar su formato o semántica exige una nueva
decisión y versión, no una elección durante la implementación.

- **REQ-MAN-93.** El manifiesto del evento debe registrar la activación del
  tartamudeo, los parámetros efectivos **por longitud de motivo y por locus**,
  la versión del algoritmo, la versión del catálogo de ámbitos aleatorios y,
  como **recuentos agregados**, los tractos evaluados, los que resbalaron y la
  distribución de los pasos aplicados por locus. No debe registrar procedencia
  por lectura ni por pareja, conforme a REQ-DAT-56. Los parámetros deben
  registrarse **con su procedencia** —fuente, especie y tecnología de la
  calibración— y el coeficiente de la tirada **marcado como no calibrado**, de
  modo que nadie lo confunda con una cifra medida. Debe registrar además el
  desajuste conocido de que la fuente del modelo distingue el *tipo* de motivo
  mientras la calibración adoptada va por **longitud** de motivo.

### 4.8. Resultado mínimo de una ejecución

- **REQ-SAL-01.** Toda ejecución válida debe producir un único FASTA por cada
  referencia inicial o derivada y los índices que requieran las operaciones que
  se hayan ejecutado.
- **REQ-SAL-02.** Toda ejecución válida debe producir un fichero de verdad con el
  estado genotípico completo, faseado y reconstruible exigido por cada vía. En
  creación directa debe materializar el estado completo de todos los individuos
  creados. En evolución debe materializar las poblaciones inicial y final y
  todos los individuos de las generaciones o muestreos solicitados, mientras el
  resto de generaciones conserva el historial resumido de REQ-REP-20. En
  familias y poblaciones segregantes debe materializar todos los individuos de
  todos los eventos y poblaciones intermedias conforme a REQ-CRU-15. Este es el
  único alcance obligatorio de v1: no debe admitir niveles configurables ni
  reducirlo automáticamente por el tamaño del escenario. En F5, el fichero es
  `outputs/truth.jsonl` v2 y proyecta todas las copias, fases, pertenencias,
  SNP, alelos y dosis de cada fundador mediante
  `f5-founder-truth-projection-v2`; los siete
  TSV no lo sustituyen.
- **REQ-SAL-03.** Toda ejecución válida debe guardar en el directorio de
  resultados una copia de todos los ficheros de configuración realmente usados.
- **REQ-SAL-04.** Toda ejecución válida debe producir el manifiesto general
  completo y todos los manifiestos de evento que correspondan.
- **REQ-SAL-05.** Una ejecución solo debe terminar con éxito cuando haya
  producido todas las salidas mínimas y todas las salidas activadas, ya sea de
  forma predeterminada o por solicitud expresa, y todos sus eventos y conjuntos
  obligatorios estén completos conforme a REQ-SAL-21 a REQ-SAL-26.
- **REQ-SAL-06.** Si no se solicita VCF, la verdad genotípica debe seguir siendo
  accesible y reconstruible mediante el fichero de verdad obligatorio. El
  recorrido general publica `truth.jsonl` v4, o v5 cuando publica algún alelo
  de repetición, conforme a DTC-061; F5 usa `truth.jsonl` v2 y la proyección
  cerrada por DTC-089. Una versión no se reinterpreta como la otra. Las
  versiones v1 y v3, que el recorrido general publicó hasta el 30 de septiembre
  de 2026 y que copiaban en cada alelo de inserción o deleción la secuencia
  final entera de la copia portadora, son históricas: **los paquetes que las
  contienen ya no pueden volver a validarse con el programa actual**, que no
  las lee ni las migra.
- **REQ-SAL-07.** Cuando se use un FASTQ externo como fuente de contaminación,
  su copia en el directorio de resultados debe formar parte de las salidas
  activadas necesarias para que el experimento sea autocontenido y exportable.
- **REQ-SAL-08.** En el modo realista, una ejecución solo debe terminar con
  éxito si existe por cada grupo de lectura su FASTQ final —o pareja de FASTQ—,
  enlazado desde el manifiesto junto con su resumen técnico agregado. Debe
  existir exactamente un grupo y un FASTQ o pareja por individuo y evento; no
  debe existir un fichero de procedencia individual.
- **REQ-SAL-09.** La simulación de lecturas no debe crear una verdad técnica
  individual de diferencias, duplicados o procedencia. El manifiesto conserva
  exclusivamente los parámetros efectivos y los recuentos agregados definidos
  para cada artefacto.
- **REQ-SAL-10 (retirado).** Fichero estructurado reutilizable de perfil
  empírico como salida activada; artefacto excluido de v1.
- **REQ-SAL-11.** Todo BAM o CRAM final debe incluir su índice compatible entre
  las salidas activadas. Una ejecución no debe terminar con éxito si falla la
  validación conjunta del alineamiento, el índice y la referencia.
- **REQ-SAL-12.** Cuando se solicite VCF, la salida activada debe incluir el VCF
  multimuesta comprimido con BGZF y su índice compatible, salvo que se solicite
  expresamente la alternativa de texto sin comprimir. Debe incluir también el
  único fichero complementario del conjunto cuando al menos un caso lo necesite.
  La ejecución no debe terminar con éxito si falta una entrada obligatoria o
  falla la validación correspondiente.
- **REQ-SAL-13.** Siempre que la ejecución genere FASTQ o BAM o CRAM, los
  resultados estructurados de su validación interna deben formar parte de las
  salidas activadas y estar enlazados desde el manifiesto.
- **REQ-SAL-14 (retirado).** La primera versión no admite un catálogo FASTA de
  TE como entrada ni como salida activada.
- **REQ-SAL-15.** Toda ejecución evolutiva debe producir el historial
  estructurado resumido de todas sus generaciones y los estados genotípicos
  completos exigidos por REQ-REP-19 y REQ-REP-21.
- **REQ-SAL-16.** Cada muestreo evolutivo debe producir para sus individuos la
  salida detallada de recombinación y origen por segmentos exigida en
  REQ-REC-11 a REQ-REC-13. La misma obligación se aplica a una materialización
  adicional solicitada expresamente. Esta salida no debe extenderse a todos los
  individuos históricos por el mero hecho de generar resúmenes de cada
  generación.
- **REQ-SAL-17.** Cada evento explícito debe producir su propio
  directorio y manifiesto, separado de los demás eventos y organizado por
  referencia de mapeo cuando haya varias.
- **REQ-SAL-18.** La raíz de la ejecución debe producir un manifiesto general y
  un área común de referencias e índices, enlazados desde los eventos mediante
  rutas e identificadores verificables.
- **REQ-SAL-19.** La exportación independiente de un evento debe crear un
  paquete autocontenido con su manifiesto, sus salidas, la configuración
  necesaria, los metadatos y comprobaciones requeridos y copias de las
  referencias e índices comunes que utilice. Debe validar las sumas de
  comprobación antes y después de crear el paquete.
- **REQ-SAL-20.** Cada evento de muestreo debe incluir entre sus salidas mínimas
  dos resúmenes estructurados y diferenciados: el de la población completa y
  sus subpoblaciones relevantes, y el de la muestra exportada. Ambos deben
  conservarse aunque no se generen salidas técnicas.
- **REQ-SAL-21.** La ejecución, cada evento, cada conjunto y cada artefacto
  generado deben tener un estado explícito. Como mínimo deben distinguirse los
  estados incompleto, completo y fallido. El manifiesto general debe conservar
  el estado de la ejecución y enlazar los estados y diagnósticos de sus unidades
  subordinadas.
- **REQ-SAL-22.** Todo artefacto debe construirse en un área temporal y
  publicarse de forma atómica en los resultados solo después de superar sus
  comprobaciones obligatorias. Un artefacto incompleto o fallido no debe
  presentarse como salida válida ni poder exportarse. Su diagnóstico sí debe
  conservarse cuando sea posible sin confundirlo con el artefacto solicitado.
- **REQ-SAL-23.** Un conjunto solo debe marcarse como completo cuando todos los
  artefactos activados para su referencia estén publicados y validados. El fallo
  de uno debe marcar el conjunto como fallido, sin publicar una versión
  parcial del artefacto afectado.
- **REQ-SAL-24.** Un evento solo debe marcarse como completo cuando sus salidas
  propias y todos sus conjuntos obligatorios estén completos. Un conjunto
  completo que no dependa del resultado fallido de otro debe conservar su estado
  y puede seguir siendo exportable, aunque el evento o la ejecución global
  terminen con estado fallido. La exportación debe declarar el fallo global y no
  presentar el paquete como una ejecución completa.
- **REQ-SAL-25.** La ejecución solo debe marcarse como completa y exitosa cuando
  todas las salidas mínimas y activadas, eventos y conjuntos obligatorios estén
  completos. Un fallo no debe borrar ni invalidar retroactivamente artefactos o
  conjuntos ya publicados y validados que sean independientes, pero el
  manifiesto general debe registrar la ejecución como fallida y la causa.
- **REQ-SAL-26.** Si la validación previa de la configuración o de una entrada
  impide iniciar la simulación, no debe publicarse ningún resultado. Las copias
  de trabajo creadas durante la validación deben permanecer en el área temporal
  o eliminarse de forma segura. El sistema debe emitir un diagnóstico que no se
  presente como manifiesto de una ejecución completa.
- **REQ-SAL-27.** Toda referencia reducida solicitada debe publicar como unidad
  coherente su FASTA canónico, su mapa estructurado derivada↔origen y sus
  metadatos de integridad y reconstrucción. Si falla cualquiera de ellos, la
  referencia derivada debe quedar fallida y ninguno puede presentarse como
  resultado completo.

### 4.9. Escala y prioridades de uso

- **REQ-NOF-01.** El sistema no debe imponer límites funcionales fijos al número
  o tamaño de cromosomas o *scaffolds*, al tamaño total del genoma, al número de
  individuos o generaciones ni a la complejidad del escenario.
- **REQ-NOF-02.** Los límites prácticos de una ejecución deben depender de la
  memoria, CPU, almacenamiento y tiempo disponibles. El sistema no debe prometer
  capacidad o rendimiento ilimitados.
- **REQ-NOF-03.** La primera versión debe priorizar la creación y comprobación de
  ejemplos pequeños, controlados y reproducibles para casos concretos.
- **REQ-NOF-04.** La arquitectura y los formatos elegidos no deben impedir por
  diseño escenarios mayores o más complejos, aunque su optimización se aplace
  frente a los casos pequeños.
- **REQ-NOF-05.** Antes de ejecutar, el sistema debe estimar de forma aproximada
  el volumen de las salidas y el almacenamiento, la memoria y el tiempo
  necesarios, usando la configuración y los recursos que pueda detectar. La
  estimación debe incluir el único contrato obligatorio de trazabilidad y todas
  las salidas activadas.
- **REQ-NOF-06.** Si el escenario parece grande para los recursos disponibles,
  el sistema debe mostrar advertencias claras. Una advertencia no debe bloquear
  por sí sola. Debe impedirse el inicio si la configuración es inválida, falta
  inevitablemente un requisito mínimo o una estimación supera un presupuesto de
  recursos configurado, explicando la causa. No debe continuar con menos detalle
  ni elegir otro nivel de trazabilidad. Para poder ejecutar, la persona usuaria
  deberá reducir materializaciones, muestreos, individuos, lecturas u otras
  salidas solicitadas hasta que la estimación permita cumplir el mínimo.
- **REQ-NOF-07.** Las estimaciones no deben presentarse como exactas. Los modelos
  y umbrales de advertencia se elegirán y validarán durante la implementación.
- **REQ-NOF-08.** Para reducir el almacenamiento, el sistema no debe conservar
  una segunda copia limpia de los FASTQ ni un fichero de procedencia individual.
  Las estimaciones de espacio deben reflejar esta política.

### 4.10. Aplicación Marimo de configuración y ejecución

- **REQ-UI-01.** Toda capacidad y opción configurable implementada en v1 debe
  poder configurarse y lanzarse desde una aplicación Marimo, además de poder
  expresarse mediante TOML y ejecutarse con el binario. Ninguna opción
  implementada puede quedar disponible únicamente en TOML o línea de órdenes.
- **REQ-UI-02.** La aplicación debe organizar como mínimo las pestañas
  `General/Ejecución`, `Genoma`, `Individuos`, `Poblaciones`, `Evolución`,
  `Familias`, `Eventos técnicos`, `Salidas` y `Revisar y ejecutar`. Puede ocultar
  o deshabilitar pestañas y controles que no correspondan a la vía elegida o a
  una capacidad aún no implementada, indicando la causa sin eliminar su destino
  previsto.
- **REQ-UI-03.** Los escalares, enumeraciones y booleanos deben modificarse con
  controles tipados que conserven su unidad, dominio y ausencia o valor por
  defecto. La aplicación no debe convertir silenciosamente unidades, truncar
  enteros ni redondear el valor normativo mostrado en otra unidad.
- **REQ-UI-04.** Toda lista ordenada, entidad repetible y regla debe usar tablas
  editables que permitan añadir, eliminar y reordenar filas. La identidad y el
  orden normativo deben ser visibles y no pueden depender del orden accidental
  en que Marimo vuelva a ejecutar una celda.
- **REQ-UI-05.** Los selectores y ámbitos de cada regla deben mostrarse de forma
  explícita, incluidos individuo, población o subpoblación, fase o generación,
  referencia, secuencia, región o locus, grupo, bloque y evento técnico cuando
  la familia los admita. La interfaz debe impedir o diagnosticar un selector no
  permitido, pero no resolver conflictos con precedencia propia.
- **REQ-UI-06.** La aplicación debe importar, editar, previsualizar y exportar
  la configuración de la capacidad vigente sin cambiar su significado. En F2
  la unidad visible es un único TOML general de la vía directa. Debe conservar
  IDs, orden y rutas relativas que ya formen parte de ese documento y producir
  una configuración que el binario pueda validar; no se promete conservar
  espacios ni comentarios. El conjunto multidocumento y los TOML de escenario
  se incorporarán en la primera fase que implemente una vía que los consuma, no
  como infraestructura anticipada de F2.
- **REQ-UI-07.** La validación debe invocar explícitamente `validate` del binario
  Rust y asociar cada diagnóstico disponible con su pestaña, tabla, fila y campo.
  El estado validado debe identificar los documentos, el contrato y el conjunto
  de autorizaciones limitadas usados. Cualquier modificación o
  confirmación/retirada posterior de una autorización invalida el resultado
  previo y obliga a validar otra vez antes de habilitar la ejecución.
- **REQ-UI-08.** La aplicación nunca debe ejecutar automáticamente al abrirse,
  importar o modificar un valor. `run` solo se lanza mediante una acción humana
  explícita después de una validación vigente y una revisión visible de la
  configuración y el destino.
- **REQ-UI-09.** La aplicación debe invocar `validate` y `run` como procesos con
  argumentos separados, sin construir ni ejecutar una orden de *shell*. El
  conjunto de autorizaciones de `run` debe ser idéntico al de la validación
  vigente y solo puede contener `--allow-empty-snv-matrix` y
  `--allow-incompatible-genotypes`; una opción general o no catalogada debe
  rechazarse. La aplicación solo debe mostrar o transmitir una de esas
  autorizaciones cuando el binario declare que está efectivamente disponible,
  no solo catalogada para una versión futura. El
  binario, sus esquemas, catálogos, diagnósticos, configuración efectiva y
  manifiestos conservan toda autoridad semántica; Marimo no reimplementa reglas
  biológicas ni decide valores efectivos.
- **REQ-UI-10.** La elección del destino debe impedir selecciones vacías o
  accidentales y mostrar la política no-clobber antes de lanzar. La aplicación
  no puede autorizar sobrescritura, reparación o reutilización de un resultado
  existente que el binario rechazaría.
- **REQ-UI-11.** Durante validación y ejecución, la aplicación debe mostrar
  estado, código de salida, logs y diagnósticos. Al terminar, debe mostrar un
  resumen y enlaces a manifiestos y artefactos; no debe cargar completos en
  memoria FASTA, FASTQ, BAM, CRAM, VCF u otros artefactos genómicos grandes para
  presentar ese resumen.
- **REQ-UI-12.** El contrato aplicación↔binario debe declarar y comprobar las
  versiones admitidas del esquema TOML y la interfaz de línea de órdenes que
  utiliza. La aplicación solo mostrará controles y autorizaciones realmente
  implementados por el binario de la misma versión. Una incompatibilidad debe
  bloquear validación o ejecución con un diagnóstico explícito; F2 no crea un
  protocolo paralelo de capacidades, digests o migraciones.
- **REQ-UI-13.** La aplicación debe ser utilizable localmente en Ubuntu 24.04 y
  en el entorno local de desarrollo sobre un sistema de ficheros Linux. Debe
  ofrecer etiquetas, ayuda, navegación por teclado y estados que no dependan
  solo del color. Cada fase que añada una opción configurable debe comprobar un
  recorrido representativo UI→TOML→binario, sin exigir una auditoría completa
  de navegador o plataforma en cada hito. F2 prueba instalación desde el
  repositorio y arranque local; la acreditación oficial de Ubuntu 24.04,
  accesibilidad de distribución y OCI pertenece a F9.
- **REQ-UI-14.** En F2, Marimo debe permitir elegir una matriz de frecuencias SNV
  suministrada, generada o reutilizada; preparar una entrada mediante la misma
  orden auxiliar del binario y la acción «Vincular y verificar referencia»;
  seleccionar o cargar el espectro alélico; configurar población, candidatos,
  espacio, sustituciones, Hardy-Weinberg o `F`; y previsualizar matriz, sumas,
  descartes y distribuciones sin crear individuos. Las confirmaciones de
  genotipos incompatibles y matriz vacía deben mostrar individuos/loci o el
  resumen afectado y traducirse a los argumentos específicos, nunca a un
  `--force` general. Con *indels*, Marimo debe ofrecer los controles de la tabla
  `[population_snvs.generate.indels]` y previsualizar una matriz suministrada
  con filas *indel* y sus sumas por locus compuesto; la versión del documento la
  sigue decidiendo solo la sección de microsatélites. *Nota del 03/11/2026 (indels poblacionales): se añadió la frase sobre los indels.*
- **REQ-UI-15.** En F5, Marimo debe editar todos los campos del escenario
  poblacional sintético: referencia, subpoblaciones, perfiles versionados y sus
  hashes, máscara, objetivo exclusivo de bloques, límites y presupuestos,
  ploidía, F y modo/tolerancia por bloque×subpoblación. Debe importar y exportar
  exactamente un TOML general v3 con exactamente un escenario F5 v1 enlazado;
  cero o varios escenarios F5 son errores, no variantes de autoría. Debe
  previsualizar el preflight y, tras ejecutar Rust, resumir layout,
  marginales, LD, intentos y fundadores mediante los artefactos validados. No
  debe ofrecer selección o preparación de panel, haplotipos suministrados,
  construcción recombinante ni mapas. Importar y exportar debe conservar
  exactamente el mismo TOML que valida y ejecuta Rust.
  F solo debe mostrarse cuando la ploidía sea 2 y `controlled` debe desactivarse
  cuando F sea mayor que cero. Una validación vigente es obligatoria antes de
  ejecutar; cualquier edición posterior la invalida.

## 5. Mapa conceptual del flujo

Esta sección es un resumen **derivado e informativo** para recorrer el sistema
de principio a fin. El contrato funcional reside exclusivamente en los
requisitos de la sección 4; ante cualquier diferencia, prevalece el requisito
identificado allí. Los criterios ACE citados en la tabla indican cómo se
observará el resultado, sin crear obligaciones adicionales.

| Etapa conceptual | Pregunta que permite seguir el flujo | Fuente normativa | Comprobación principal |
|---|---|---|---|
| Admisión | ¿La petición y sus ficheros forman una ejecución inequívoca? | REQ-CONF-01 a REQ-CONF-130, REQ-FMT-01 a REQ-FMT-07 y REQ-NOF-01 a REQ-NOF-08 | ACE-01, ACE-23, ACE-35, ACE-36, ACE-105, ACE-111, ACE-112 y ACE-116 |
| Referencias | ¿Qué secuencias y sistemas de coordenadas sostienen la verdad? | REQ-REF-01 a REQ-REF-40 | ACE-02 a ACE-08, ACE-95, ACE-110, ACE-112, ACE-113, ACE-121 y ACE-122 |
| Construcción de individuos | ¿Qué genomas faseados existen antes de observarlos? | REQ-IND-01 a REQ-IND-65, REQ-IND-69 a REQ-IND-71, REQ-DIR-01 a REQ-DIR-05 y REQ-MUT-01 a REQ-MUT-15 | ACE-09 a ACE-12, ACE-28 a ACE-32, ACE-79 a ACE-81, ACE-95, ACE-96, ACE-103, ACE-107, ACE-109 a ACE-111 y ACE-116/117 |
| Inicialización poblacional | ¿Qué población inicial se deriva de las frecuencias y restricciones declaradas? | REQ-EVO-01 a REQ-EVO-52 y REQ-POB-01 a REQ-POB-03 | ACE-11, ACE-13, ACE-26, ACE-88 a ACE-90, ACE-104 y ACE-105 |
| Evolución | ¿Cómo cambia el estado poblacional entre generaciones? | REQ-EVO-53 a REQ-EVO-78, REQ-REP-01 a REQ-REP-26, REQ-MIG-01 a REQ-MIG-09, REQ-SEL-01 a REQ-SEL-17 y REQ-REC-01 a REQ-REC-29 | ACE-13, ACE-24 a ACE-28, ACE-76 a ACE-87 y ACE-117 |
| Familias y cruces | ¿Qué individuos intermedios y descendientes forman cada familia? | REQ-CRU-01 a REQ-CRU-45, junto con las reglas aplicables de REQ-REP-01 a REQ-REP-26 y REQ-REC-01 a REQ-REC-29 | ACE-14, ACE-27, ACE-75, ACE-85, ACE-87, ACE-97, ACE-98 y ACE-106 |
| Observación técnica | ¿Qué evidencia se genera a partir de una verdad ya fijada? | REQ-TEC-01 a REQ-TEC-10, REQ-RG-01 a REQ-RG-07, REQ-DAT-01 a REQ-DAT-73, REQ-WGS-01 a REQ-WGS-14 y REQ-CONT-01 a REQ-CONT-16 | ACE-15 a ACE-17, ACE-37 a ACE-59, ACE-68 a ACE-74, ACE-93, ACE-94 y ACE-100 |
| Verdad interoperable | ¿Cómo se proyecta la verdad canónica a cada referencia y formato solicitado? | REQ-VER-01 a REQ-VER-47 | ACE-18 a ACE-21, ACE-24, ACE-25, ACE-30, ACE-31, ACE-60 a ACE-63, ACE-66, ACE-100, ACE-101 y ACE-108 |
| Interfaz de autoría | ¿Puede configurarse y lanzarse la misma semántica sin editar TOML? | REQ-UI-01 a REQ-UI-15 y REQ-VAL-54 a REQ-VAL-56 | ACE-114 a ACE-117 |
| Cierre | ¿Cómo se decide que los resultados están completos y trazables? | REQ-VAL-01 a REQ-VAL-56, REQ-MAN-01 a REQ-MAN-92 y REQ-SAL-01 a REQ-SAL-27 | ACE-22 a ACE-24, ACE-33, ACE-34, ACE-36, ACE-46 a ACE-49, ACE-60 a ACE-67, ACE-78, ACE-86, ACE-92 a ACE-117 |

La relación conceptual entre etapas es: primero se admite una petición, luego se
construye o recupera la verdad biológica, después se materializa la evidencia
técnica solicitada y, por último, se valida y publica el conjunto. Esta frase
solo facilita la lectura; los órdenes, condiciones, cardinalidades, errores y
excepciones aplicables son los que define la sección 4.

La correspondencia completa requisito por requisito con criterio, hito y prueba
planificada se mantiene en
[trazabilidad-requisitos-0.1.md](trazabilidad-requisitos-0.1.md).

## 6. Mapa de entradas y salidas

Esta sección también es **derivada e informativa**. Agrupa la interfaz por la
pregunta científica que resuelve, sin volver a definir campos, formatos,
valores, obligatoriedad ni relaciones entre objetos.

### 6.1. Entradas

| Grupo de entrada | Finalidad conceptual | Contrato aplicable |
|---|---|---|
| Petición y configuración | Identificar la ejecución y resolver los parámetros efectivos | REQ-CONF-01 a REQ-CONF-130, REQ-FMT-01 a REQ-FMT-07 y REQ-NOF-01 a REQ-NOF-08 |
| Secuencias y referencias | Establecer las bases y coordenadas sobre las que se construye y compara la verdad | REQ-REF-01 a REQ-REF-40 y las entradas de REQ-DAT-01 a REQ-DAT-73 |
| Individuos, poblaciones y familias | Declarar el material biológico inicial y las relaciones que deben simularse | REQ-IND-01 a REQ-IND-65, REQ-EVO-01 a REQ-EVO-78, REQ-POB-01 a REQ-POB-03 y REQ-CRU-01 a REQ-CRU-45 |
| Procesos biológicos | Especificar creación, mutación, migración, reproducción, selección y recombinación | REQ-DIR-01 a REQ-DIR-05, REQ-MUT-01 a REQ-MUT-15, REQ-MIG-01 a REQ-MIG-09, REQ-REP-01 a REQ-REP-26, REQ-SEL-01 a REQ-SEL-17 y REQ-REC-01 a REQ-REC-29 |
| Eventos y condiciones técnicas | Solicitar observaciones, perfiles, artefactos y tratamientos técnicos admitidos | REQ-TEC-01 a REQ-TEC-10, REQ-RG-01 a REQ-RG-07, REQ-WGS-01 a REQ-WGS-14 y REQ-CONT-01 a REQ-CONT-16 |
| Aplicación Marimo | Importar, editar, revisar, validar y lanzar la misma configuración mediante una interfaz local | REQ-UI-01 a REQ-UI-15 |

La asignación exacta de cada entrada a sus ACE se consulta en la matriz de
trazabilidad; esta agrupación no sustituye esa correspondencia individual.

### 6.2. Salidas

| Grupo de salida | Finalidad conceptual | Contrato aplicable |
|---|---|---|
| Verdad biológica y genealogía | Conservar el estado canónico y la procedencia necesarios para interpretar la simulación | REQ-VER-01 a REQ-VER-47 y los requisitos de procedencia de REQ-IND-01 a REQ-IND-65, REQ-CRU-01 a REQ-CRU-45 y REQ-REC-01 a REQ-REC-29 |
| Evidencia técnica | Entregar los artefactos solicitados sin convertirlos en fuente de verdad | REQ-TEC-01 a REQ-TEC-10, REQ-RG-01 a REQ-RG-07, REQ-DAT-01 a REQ-DAT-73, REQ-WGS-01 a REQ-WGS-14 y REQ-CONT-01 a REQ-CONT-16 |
| Validación e informes | Hacer observables las comprobaciones deterministas y los resultados estadísticos | REQ-VAL-01 a REQ-VAL-56 |
| Manifiestos y paquete publicado | Relacionar configuración efectiva, verdad, evidencia, procedencia y estado de cada artefacto | REQ-MAN-01 a REQ-MAN-92 y REQ-SAL-01 a REQ-SAL-27 |

La matriz de trazabilidad asigna a cada salida sus ACE concretos. Los requisitos
citados determinan qué salida existe en cada caso y qué contenido debe
conservar; esta clasificación no añade una salida ni permite omitir otra.

## 7. Criterios de aceptación preliminares

Un criterio de aceptación es una comprobación observable que permite decidir si
un requisito se ha cumplido. Los siguientes criterios pueden deducirse de los
requisitos confirmados. Sus casos de prueba y detalles concretos siguen
pendientes.

| Criterio | Evidencia preliminar | Aspectos pendientes |
|---|---|---|
| **ACE-01. Configuración sin cambiar el código** | El programa puede leer ficheros generales con distinto número, tamaño o composición de cromosomas o *scaffolds* y generar las referencias simuladas correspondientes sin modificar el código. Cuando se selecciona la vía evolutiva o la vía de familias y poblaciones segregantes, el fichero general referencia el fichero de configuración poblacional del escenario y el programa usa ambos | Formato, esquema y casos de prueba |
| **ACE-02. Tamaños del genoma simulado** | Cada cromosoma o *scaffold* tiene el tamaño configurado y el tamaño total corresponde a los tamaños de todas sus secuencias | Casos de prueba y comprobación exacta |
| **ACE-03. Modos de referencia inicial** | El sistema puede simular la referencia inicial desde la configuración o utilizar un FASTA real suministrado. Un FASTA legible, con al menos una secuencia no vacía y cuyo primer elemento no vacío de cada cabecera sea un identificador único supera la validación si sus secuencias contienen exclusivamente A, C, G, T y N en mayúsculas o minúsculas. `N` se conserva exactamente, ocupa coordenada y cuenta en la longitud; nunca se resuelve. La descripción restante de la cabecera se conserva por separado. El sistema copia el FASTA al directorio de resultados, usa esa copia y deja el original sin cambios. Un archivo ilegible, sin secuencias no vacías, con identificadores vacíos o repetidos, huecos, otros códigos IUPAC o cualquier otro símbolo hace que la ejecución se detenga antes de generar resultados y explique los errores | Casos de alfabeto, integridad y conservación de `N` |
| **ACE-04. Un FASTA por referencia** | Cada referencia inicial o derivada conserva toda su secuencia en un único FASTA, que contiene uno o varios cromosomas o *scaffolds* | Casos de prueba |
| **ACE-05. Índices de las referencias** | Una ejecución normal v1 conserva cero índices de referencia. Una operación indexada puede crear bajo demanda un único FAI, consumirlo y validarlo sin publicarlo como salida normal. Los índices múltiples quedan en DTF-048 | Caso sin índice, caso con FAI y validación independiente |
| **ACE-06. Creación de referencias estructurales** | Se pueden crear dos o más referencias estructurales a partir de referencias disponibles previamente, incluida una referencia inicial suministrada | Casos de prueba, tamaños y reglas exactas |
| **ACE-07. Diferencias entre referencias** | Cada nueva referencia estructural difiere de su referencia de origen solo por las duplicaciones, deleciones, inversiones y translocaciones solicitadas | Casos de prueba y comprobación de cada cambio |
| **ACE-08. Origen de las referencias** | Para cada referencia estructural se pueden conocer su referencia de origen y los cambios que las distinguen | Forma de representar y consultar la relación |
| **ACE-09. Clases de variante** | Se pueden crear individuos con SNP, *indels*, variantes estructurales y repeticiones en tándem respecto a cualquiera de las referencias disponibles | Casos de prueba por clase |
| **ACE-10. Creación de cambios** | Los SNV y los *indels* pequeños heredables iniciales compartidos por la población proceden de una matriz poblacional suministrada o generada; su aleatoriedad está en las frecuencias y genotipos, no en una densidad independiente por individuo. Los *indels* privados de un individuo, las variantes estructurales y las mutaciones *de novo* pueden indicar cantidad media o densidad; la densidad se convierte usando longitud válida y el recuento usa Poisson. Los valores espaciales e individuales se resuelven mediante ACE-111. Una sustitución individual solo admite entidades preexistentes, no se hereda ni se aplica retroactivamente, y un valor alélico fijado es una restricción obligatoria. *Nota del 03/11/2026 (indels poblacionales): decía «Los SNV heredables iniciales proceden de una matriz…; Indels, variantes estructurales y mutaciones de novo pueden indicar cantidad media o densidad».* | Matriz SNV y corpus poblacional; coordenadas; pruebas estadísticas de Poisson y de frecuencias; reproducibilidad |
| **ACE-11. Ploidía** | La configuración admite un valor global y sustituciones por cromosoma o *scaffold*, cada uno entero de 1 a 10. Toda secuencia tiene un valor efectivo idéntico en todos los individuos. Los valores no enteros, fuera de rango o ausentes se rechazan antes de simular. Estado genotípico y VCF representan exactamente sus haplotipos y dosis | Casos de prueba de límites y sustituciones |
| **ACE-12. Creación directa** | Se pueden crear directamente individuos con cambios concretos o aleatorios indicados en la configuración | Casos de prueba |
| **ACE-13. Vía evolutiva** | Cada escenario usa fases ordenadas y generaciones discretas no solapadas. N objetivo fija los intentos reproductivos y N realizado registra los descendientes creados; una desviación aleatoria advierte sin detener. Ne objetivo se rechaza y Ne realizado se calcula como Ne reproductivo cuando es evaluable. El orden único es demografía/N objetivo, migración, viabilidad, elección parental/reproducción, segregación/recombinación, mutación de novo, cálculo y registro de N/Ne/frecuencias, y muestreo/salidas. La deriva surge del muestreo finito | Casos de las ocho etapas, etapa opcional omitida y registro efectivo |
| **ACE-14. Familias y poblaciones segregantes** | Cada escenario representa los cruces como un grafo dirigido acíclico con fuentes, orden y número de descendientes. Un ciclo es una dependencia imposible de un resultado posterior, no reutilizar un parental: autofecundación, retrocruce y ramas múltiples son válidos cuando cada evento produce descendientes nuevos. Antes de simular se validan identificadores, existencia y precedencia de referencias, creación única de descendientes, cardinalidad parental, ploidía par e igual, identidad estructural canónica y producibilidad de reglas y salidas. Existen plantillas F1, F2, retrocruce, autofecundación y pedigrí simple; los demás diseños se expresan como cruces personalizados. Un parental expreso declara sus cambios por copia respecto a una referencia compatible; lo no declarado permanece como referencia y una fase incompleta se rechaza. La descendencia alimenta eventos posteriores por identificador, selección aleatoria, pertenencia o estado genético en uno o varios loci, combinables con Y, O y NO. Un número exacto usa sorteo sin reemplazo si sobran elegibles y falla si faltan; una proporción es una probabilidad individual y produce un recuento aleatorio reproducible. Todo se evalúa sobre la verdad biológica. Un individuo puede alimentar varias ramas con la misma identidad y genotipo, mientras cada evento forma gametos independientes y descendientes nuevos. Se materializan el estado faseado y los metadatos de todos los individuos y poblaciones intermedias, y el manifiesto los enumera para reconstruir eventos y linajes | Familia completa, sintaxis del grafo, parentales, condiciones y casos reproductivos |
| **ACE-15. Referencia de mapeo** | Cuando están activos BAM o CRAM, la configuración selecciona una o varias referencias de mapeo, incluida una distinta de la estructura de una muestra. Para cada referencia se generan los archivos de todas las muestras incluidas en un conjunto independiente | Cardinalidad de archivos dentro de cada conjunto y comprobaciones técnicas |
| **ACE-16. Cabecera de BAM y CRAM** | La cabecera y su grupo de lectura permiten identificar sin ambigüedad referencia, muestra, evento, biblioteca, tanda y grupo. `SM` conserva el identificador biológico estable y cada identificador `RG` es único en toda la ejecución. El archivo cumple la versión oficial elegida | Versiones exactas de SAM/BAM y CRAM, catálogo concreto de campos y casos de prueba |
| **ACE-17. Degradaciones** | En F4, un único objetivo de cobertura común puede ser bajo o cero; no admite sustituciones individuales, por secuencia ni regionales. Antes de sesgos, la WGS básica realizada es estocástica y aproximadamente Poisson, no exacta por base. `N` permanece elegible, cuenta en cobertura, aparece con Phred 0 y no la resuelve el modelo de error. El contenido GC excluye `N` y una ventana sin bases conocidas no recibe corrección. Se registran por separado objetivo, WGS básica y FASTQ final con bases propias y contaminantes | Intensidad, métricas y comprobación de las demás degradaciones; casos de `N` |
| **ACE-18. VCF de verdad** | Cuando se solicita VCF, existe uno independiente por referencia de mapeo con los genotipos y dosis de las mismas muestras biológicas, expresados contra esa referencia. Cada VCF se construye directamente, usa identificadores de variante locales y no expone correspondencias registro a registro con otros VCF | Casos por referencia y comprobación de espacios de identificadores independientes |
| **ACE-19. Cabecera del VCF** | La cabecera o los metadatos estándar de cada VCF permiten identificar sin ambigüedad la referencia, el conjunto y las muestras mediante sus identificadores biológicos estables, y cumplen la versión oficial elegida | Versión exacta de VCF, catálogo concreto de campos y casos de prueba |
| **ACE-20. Separación por referencia** | Cuando se generan BAM, CRAM o VCF, existe un conjunto independiente por cada referencia de mapeo seleccionada. Cada conjunto usa una sola referencia, todos contienen las mismas muestras solicitadas y ninguno mezcla archivos referidos a genomas distintos. En modo realista, dentro del evento todos usan los mismos FASTQ y el único mapeador del evento | Forma de organizar los conjuntos |
| **ACE-21. Coherencia de las salidas** | Las referencias, los individuos y cada conjunto de BAM o CRAM y VCF de verdad se pueden relacionar sin ambigüedad y describen la misma simulación | Identificadores y comprobaciones de consistencia |
| **ACE-22. Manifiestos** | Cada ejecución genera un manifiesto general y uno por evento explícito. Identifican vía, configuraciones, semillas y subsemillas, versión, parámetros efectivos, referencias y recursos comunes, individuos y todos los archivos. Cada evento registra sus salidas y, cuando proceda, modo, tecnología, perfil, contaminación, FASTQ, mapeador único, versión y comando. También conservan evolución, cruces, ploidía, validaciones, los niveles de reproducibilidad declarados y el estado y diagnóstico de cada unidad | Formatos, esquemas y casos de prueba |
| **ACE-23. Niveles de reproducibilidad** | Toda ejecución usa una semilla. Si la configuración no la proporciona, el programa la genera antes de simular y el manifiesto la identifica como generada. Con iguales semilla, configuración efectiva, entradas, perfiles y versión, se garantiza la misma simulación biológica y se aíslan sus flujos de los eventos técnicos. Las mismas lecturas, calidades, procedencias y artefactos se garantizan además cuando coinciden la subsemilla y las dependencias técnicas aplicables. La equivalencia semántica se declara solo bajo condiciones verificadas y la identidad binaria no se promete de forma general. El manifiesto separa los cuatro niveles y nunca infiere uno superior desde otro inferior | Estrategia técnica de subsemillas; condiciones verificables por herramienta, versión o plataforma; casos de prueba |
| **ACE-24. Muestreos evolutivos** | La configuración puede solicitar muestreos mediante generación y número o proporción. Se conservan por defecto el estado genotípico y los metadatos mínimos, sin BAM, CRAM ni VCF. Cada evento guarda por separado un resumen de la población completa y subpoblaciones relevantes y otro calculado solo desde la muestra. Ambos identifican ámbito e incluyen frecuencias alélicas, heterocigosidad, F calculado solo en diploides o «no aplicable», N y Ne cuando corresponden; ninguna medida muestral se presenta como poblacional. El muestreo no modifica individuos ni la trayectoria evolutiva | Formato de resúmenes; estrategia técnica de flujos aleatorios; casos de prueba |
| **ACE-25. Identidad individual** | Todo individuo tiene un identificador único, estable y no reutilizable dentro de la ejecución. Los duplicados aportados por la configuración se rechazan. El mismo identificador relaciona genotipo, generación y subpoblación de origen, parentales o linaje, muestreos, BAM o CRAM, VCF y manifiesto, y se distingue de los identificadores de evento y conjunto | Sintaxis técnica de los identificadores y casos de prueba |
| **ACE-26. Estructura poblacional dinámica** | División reparte progenitores entre hijas exclusivas; fusión reúne orígenes; fundación transfiere fundadores y deja continuar al origen. División y fundación usan el catálogo declarativo común. Cada nueva subpoblación tiene N objetivo independiente y registra conjunto fundador, N objetivo y realizado. En fusión, el modo probabilístico usa elegibles o pesos; el controlado garantiza recuentos parentales exactos. Ninguno garantiza porcentaje exacto de bases: se calcula ascendencia genómica realizada con traza haplotípica | Casos de prueba del catálogo común y de cada evento |
| **ACE-27. Recombinación** | La vía evolutiva y la de familias simulan recombinación al formar descendientes. Toda la ejecución usa una tasa uniforme o mapas completos, sin interferencia. Cada individuo pertenece a cero o a un grupo configurable y usa su perfil específico o el general. Solo se forman bivalentes entre copias con estado estructural canónico idéntico; una diferencia estructural invalida al individuo o pareja completos. En ploidías pares 2–10, las copias se emparejan al azar y cada parental aporta la mitad. Los mapas no válidos y las pertenencias múltiples se rechazan | Casos diploide/tetraploide idénticos; variantes pequeñas permitidas; SV heterocigota; ploidía impar/desigual |
| **ACE-28. Fase y haplotipos** | El estado interno separa todas las copias cromosómicas según la ploidía, asigna cada variante a haplotipos concretos y conserva fase y origen de segmentos durante evolución, recombinación, cruces, muestreos y poblaciones intermedias. Los VCF emiten genotipos faseados cuando el registro puede representarlos; cualquier limitación usa la única entrada complementaria del caso para conservar la fase sin pérdida | Estructura de datos, algoritmo y casos que requieren complemento |
| **ACE-29. Umbral entre *indels* y variantes estructurales** | Sin configuración se usan 50 pb: una inserción o deleción menor de 50 pb es *indel* y una igual o mayor es variante estructural. Otro umbral configurado se aplica de forma coherente a generación, estadísticas, VCF y manifiesto. Otros tipos estructurales conservan su clase | Casos límite y pruebas de coherencia |
| **ACE-30. Representación VCF** | SNP e *indels* usan REF/ALT explícitos y normalizados respecto a la referencia del conjunto. Nunca se emite un SNP con `REF=N`. Otros cambios conservan `N` en REF/ALT solo si el estándar elegido lo permite sin pérdida; en otro caso usan complemento sin inventar una base. Varios ALT representables del mismo locus forman un único registro multialélico cuyo `GT` conserva ploidía, dosis y fase. Los solapamientos pequeños se representan desde la secuencia haplotípica final. Las variantes estructurales usan la representación estándar más completa y campos estándar con su semántica oficial. El VCF cumple estrictamente la versión oficial seleccionada y sigue siendo válido e interoperable aunque un caso requiera complemento | Versión exacta VCF, normalización técnica y casos complejos con `N` |
| **ACE-31. Repeticiones en tándem** | La configuración admite loci concretos o generación aleatoria y regional con motivo no vacío de longitud libre, copias o longitud, pureza e interrupciones; un motivo con `N` se rechaza o excluye. Se mantienen fase y verdad en secuencias y BAM o CRAM. El VCF usa alelos explícitos cuando son manejables o simbólicos para tramos largos o complejos y expone cuanto admita sin pérdida el estándar; el resto se conserva en la única entrada complementaria del caso y nunca solo en el manifiesto | Campos VCF concretos, criterio técnico de tamaño manejable, límites de recursos y casos de prueba |
| **ACE-32. Mutación de repeticiones en tándem** | El único modelo de v1 es el escalonado simple: cada mutación añade exactamente una unidad completa o elimina exactamente una. La tasa y el sesgo o probabilidad entre expansión y contracción son configurables en los ámbitos acordados; el tamaño del salto no lo es. Las mutaciones internas de interrupciones, pureza o motivo están desactivadas por defecto y solo se aplican si se configuran. Cada evento es reproducible, faseado y trazable | Casos de expansión, contracción, sesgo, ámbitos y rechazo de saltos múltiples |
| **ACE-33. Verdad complementaria sin pérdida** | Si un caso complejo no puede representarse completamente en VCF, se genera exactamente una entrada complementaria con todo el detalle perdido. Uno o varios registros del caso la enlazan mediante un identificador local estable y una descripción breve en campos `INFO` declarados. Cada registro enlazado pertenece a una sola entrada y caso. A partir del VCF y el complemento se reconstruyen sin pérdida secuencia o cambio, coordenadas, haplotipo, fase y genotipo. Si todos los casos son representables, el complemento no se genera | Formato, esquema y casos de reconstrucción |
| **ACE-34. Resultado mínimo y salidas dependientes** | Toda ejecución exitosa produce FASTA e índices necesarios, la verdad completa obligatoria para su vía, los historiales o resúmenes exigidos, copias de configuraciones y manifiesto. Toda salida de observación requiere un evento explícito y cero eventos no crea ninguno implícito. Un evento puede solicitar solo verdad o VCF sin parámetros técnicos. Cuando solicita alineamientos, CRAM es predeterminado y BAM la alternativa; son obligatorios sus FASTQ finales y sus resúmenes técnicos agregados. El modo directo queda aplazado en DTF-051. V1 no produce perfiles empíricos. La ejecución falla si falta una salida mínima o activada | Formato del fichero de verdad, organización de copias y casos de fallo |
| **ACE-35. Escala y prioridad de la primera versión** | Se pueden configurar, sin límites funcionales codificados, distintos números y tamaños de secuencias, individuos y generaciones. La validación prioriza escenarios pequeños y reproducibles. Los escenarios mayores están limitados por los recursos disponibles y no se presupone rendimiento ilimitado | Casos pequeños prioritarios, mediciones de recursos y pruebas de escalabilidad sin umbrales fijados |
| **ACE-36. Estimación de recursos** | Antes de ejecutar se estiman volumen, almacenamiento, memoria y tiempo incluyendo la trazabilidad obligatoria y todas las salidas. Un escenario grande solo advierte, pero una configuración inválida, un mínimo imposible o un presupuesto configurado superado impiden iniciar y explican la causa. Nunca se degrada el detalle ni se elige otro nivel; la persona usuaria debe reducir materializaciones, muestreos, individuos, lecturas u otras salidas. El manifiesto conserva estimaciones, advertencias y consumo medible | Caso suficiente, preflight insuficiente y comprobación de ausencia de degradación |
| **ACE-37. Tecnologías de lectura** | F4 representa exclusivamente lecturas cortas Illumina *paired-end* con un perfil incorporado, identificado, versionado, validado y ajustable solo mediante las sustituciones permitidas. En modo realista las lecturas proceden de haplotipos faseados y resultado y manifiesto registran tecnología y perfil efectivos. Illumina *single-end* se rechaza hasta DTF-057; PacBio HiFi, Oxford Nanopore y PacBio CLR se rechazan hasta las ampliaciones indicadas | Perfil PE, casos de rechazo y datos de validación |
| **ACE-38. Alineamientos realistas** | Cuando se solicitan, los BAM o CRAM se obtienen exclusivamente al mapear los FASTQ finales después de aplicar errores, contaminación y demultiplexado. Conservan pares, identificadores y registros no mapeados producidos por el mapeador. El modo directo queda aplazado en DTF-051 | Organización y casos de prueba del recorrido realista |
| **ACE-39. Un mapeador por evento técnico** | Un evento con alineamientos usa exactamente un mapeador, minimap2 salvo selección compatible distinta, contra todas sus referencias. Para minimap2, el perfil elige automáticamente el *preset* y los valores predeterminados, y las sustituciones se advierten y validan. El manifiesto conserva herramienta, versión, comando completo y parámetros efectivos | Versión de minimap2, *presets* y valores exactos, catálogo inicial de alternativas, comprobaciones técnicas de compatibilidad y casos de opciones incompatibles |
| **ACE-40. Independencia de eventos técnicos** | Dos eventos pueden usar mapeadores o tecnologías distintos sobre las mismas muestras biológicas, pero cada uno genera sus propias lecturas y usa un solo mapeador. No se reutilizan FASTQ entre eventos ni se presentan como comparación de mapeadores | Organización, identificadores y casos con varios eventos |
| **ACE-41. Cobertura configurable** | F4 declara una única cobertura media objetivo en «x» por evento, incluidos valores altos, bajos o cero. Su denominador es la suma de cada secuencia de la referencia estructural una sola vez, sin ploidía; los haplotipos realizados no lo cambian. Las sustituciones por individuo, secuencia o región se rechazan. La WGS básica es aproximadamente Poisson antes de sesgos. La cobertura final del FASTQ separa bases propias y contaminantes | Métricas y casos estadísticos por las tres medidas F4 |
| **ACE-42. Contaminación trazable** | El rango predeterminado de contaminación es `0–0 %`; al sustituirlo, por defecto cada individuo de la población seleccionada es receptor, aunque la configuración puede restringirlo a un subconjunto. Cada receptora seleccionada sortea su fracción total dentro del rango configurable 0–100 % y la convierte a parejas como el entero más próximo de `fracción × parejas limpias`, con empate hacia arriba. Sus unidades contaminantes se sortean sin reemplazo sobre todas las parejas limpias elegibles de los otros individuos de su misma población; no existe matriz, porcentaje ni pesos por donante. Cada unidad contaminante sustituye una propia; la donante no pierde datos. El manifiesto conserva rango, receptoras, objetivo sorteado, conversión, donantes, realizado, retiradas y totales finales | Validaciones y casos de prueba |
| **ACE-43. Contaminación *paired-end*** | En datos *paired-end* se seleccionan y sustituyen parejas completas de una misma fuente. Ambos *mates* se incorporan juntos con nombres, indicadores, orientación y relación coherentes, sin crear huérfanos; el manifiesto registra parejas propias retiradas y contaminantes incorporadas | Casos de prueba de emparejamiento |
| **ACE-44. FASTQ contaminante externo** | F4 rechaza FASTQ externos como contaminación antes de generar y explica que la capacidad corresponde a DTF-052. No lee, valida, copia ni registra esas entradas | Rechazo previo y ausencia de artefactos |
| **ACE-45. Contaminación técnica por índices** | Tras la contaminación biológica, una tanda multiplexada usa UDI obligatorios y simula de forma reproducible *index hopping*: cada pareja de la instantánea post-contaminación se evalúa exactamente una vez y una fracción se reasigna uniformemente a otra biblioteca. Las transferencias son simultáneas; una pareja reasignada desaparece de la donante y entra en la receptora sin duplicarse, incluso si ya era contaminante, sin cadenas ni dependencia del orden. F4 no genera UDI inesperados; si uno alcanza el demultiplexado se descarta defensivamente. No se generan señales, BCL ni lecturas i5/i7 detalladas | Casos de transferencia simultánea, permutación de bibliotecas y resultado |
| **ACE-46. FASTQ final y resumen técnico** | Existe un FASTQ final, o pareja *paired-end*, por individuo y evento después de contaminación y demultiplexado. Corresponde a la única biblioteca del individuo y a la única tanda, sin concatenación ni copia limpia adicional. El manifiesto conserva semilla, perfil, cobertura, contaminación y aportes por donante, quimeras, duplicados, descartes, hashes y tamaños como recuentos agregados. No conserva origen, diferencias, secuencias, calidades ni identificadores por lectura o pareja | FASTQ final, resumen agregado y ausencia de fichero individual |
| **ACE-47. Perfiles de error y calidades** | F4 usa el perfil identificado y versionado `gps-hiseqx-pcrfree-pe150-v1`, homogéneo para el evento salvo desplazamiento de calidad y escala de error globales por mate. Las calidades FASTQ son probabilísticamente coherentes con los errores; selectores por individuo, secuencia o región se rechazan. La salida conserva perfil, ajustes efectivos y recuentos agregados, no diferencias por lectura | Perfil literal, coherencia calidad-error, rechazos de selectores y casos estadísticos |
| **ACE-48. Calibración empírica fuera de v1** | Una configuración que aporte FASTQ o referencia para calibración, solicite estimar o inferir un perfil o seleccione un perfil empírico reutilizable se rechaza antes de simular. El error identifica el campo y explica que la capacidad queda fuera de v1. Una ejecución válida con un perfil incorporado de Illumina y ajustes explícitos permitidos no genera un fichero de perfil empírico ni lo enlaza desde el manifiesto; PacBio HiFi permanece aplazado en DTF-049 | Casos por clase de campo rechazado y comprobación de ausencia del artefacto |
| **ACE-49. Duplicados de PCR y ópticos** | Con `pcr_free`, F4 declara PCR no aplicable y no genera duplicados. Con `pcr`, cada duplicado comparte fragmento con su familia y difiere en errores y calidades; la fracción realizada se publica y coincide con la que un oráculo cuenta sobre los FASTQ con los errores desactivados. Ópticos a cero en los dos casos; su modelo y el marcado quedan en DTF-056 y DTF-055 | Oráculo de duplicados sobre los FASTQ, recuentos agregados y marcado posterior |
| **ACE-50. Restos de adaptadores** | El perfil HiSeq X inicial no produce adaptadores: todos sus insertos son mayores que sus lecturas. F4 rechaza activarlos y conserva recuento cero. Un perfil futuro de fragmentos cortos podrá generarlos únicamente por sobrepasar el inserto, conforme a DTF-054 | Rechazo y recuento cero en F4; perfil futuro |
| **ACE-51. Sesgo de cobertura por GC** | Con `pcr_free`, F4 usa GC neutro y rechaza una curva o intensidad no nulas. Con `pcr`, una curva no neutra reduce las familias en las regiones de composición desfavorable en la proporción configurada, dentro del tope de intentos declarado. El perfil con sesgo GC calibrado con datos reales queda en DTF-056 | Fixture de dos mitades con composición distinta, recuento de intentos agotados y regla de combinación |
| **ACE-52. Baja mapeabilidad realista** | Las lecturas de regiones repetitivas, duplicadas u homólogas parten de posiciones y haplotipos verdaderos. En F4 se publican solo FASTQ y métricas agregadas; el mapeador, sus alineamientos y la evaluación de ambigüedad o posiciones incorrectas quedan para DTF-055, sin sobrescritura artificial de MAPQ | Casos de prueba por tipo de región y referencia cuando exista mapeo |
| **ACE-53. Alineamientos sintéticos coherentes** | Queda aplazado en DTF-051 el modo directo, incluidas sus categorías, MAPQ, campos y validación propios | Decisión posterior de modo directo |
| **ACE-54. Lecturas quiméricas** | Una tasa configurable transforma parejas limpias en quimeras sin cambiar su número. Para inserto `L`, el primer segmento es el prefijo de longitud `b`, con `b` uniforme en `1..L-1`; el segundo es un intervalo uniforme de longitud `L-b` de la lista canónica del mismo individuo y biblioteca. En la misma copia se excluyen intervalos que solapen o toquen el prefijo; ambos segmentos se leen en orientación directa antes de aplicar PE. Una falta de candidata detiene antes de publicar. F4 publica FASTQ y recuentos agregados, no procedencia individual ni alineamientos | Vector literal de fuentes, uniones, exclusiones y fallo sin candidata |
| **ACE-55. Anomalías *paired-end*** | Aplazadas en DTF-055: orientación anómala, inserto observado inesperado y mate no alineado requieren BAM/CRAM y mapeo. F4 solo publica pares FASTQ normales y las quimeras explícitas de ACE-54 | Modelo, métricas y casos de prueba cuando exista mapeo |
| **ACE-56. Grupo de lectura y archivo por individuo** | Cada individuo tiene exactamente una biblioteca, un grupo de lectura y, en modo realista, un FASTQ o pareja dentro del evento. Los identificadores de muestra, biblioteca, tanda, plataforma y grupo son consistentes entre FASTQ, manifiesto y, desde F6.6, `@RG`/`RG` de BAM o CRAM. F4 no publica procedencia individual; los vínculos transitorios solo permiten validar esas salidas. Cada conjunto futuro por referencia contiene un único BAM o CRAM final por individuo con ese grupo y nunca mezcla referencias | Cabeceras FASTQ, futuros campos `@RG`, validación por reproducción y casos de cardinalidad inválida |
| **ACE-57. Una tecnología y una tanda por experimento** | Cada evento que genere FASTQ, BAM o CRAM constituye su único experimento de secuenciación, sin identidad separada, y contiene una tecnología, un perfil, exactamente una tanda y una biblioteca por individuo. Todas las bibliotecas se procesan conjuntamente y, si existen alineamientos, comparten mapeador. Otra biblioteca del individuo, tanda, perfil, tecnología o control exige otro evento. Los carriles se rechazan en v1. Un evento que solo materializa verdad o VCF no es un experimento y no admite campos técnicos | Casos válidos y rechazos por cardinalidad, carril o campo técnico indebido |
| **ACE-58. CRAM predeterminado y referencia exacta** | Dentro de un evento que solicite alineamientos, cada individuo recibe un CRAM final salvo que se seleccione BAM como alternativa. Cada CRAM está ligado por cabecera y manifiesto a la copia FASTA exacta almacenada entre los recursos comunes, protegida por identificadores y comprobaciones de integridad; no puede asociarse a otra referencia. Una exportación del evento sí copia ese FASTA al paquete autocontenido | Campos, comprobaciones de integridad y casos de referencia incorrecta |
| **ACE-59. Orden, índice y validación** | Cada BAM o CRAM final se entrega ordenado por coordenadas de forma predeterminada y con un índice compatible elegido según formato, tamaño y necesidad. La configuración y el manifiesto registran formato, orden e índice, y el resultado no se considera completo si alineamiento, índice y referencia no superan la validación conjunta | Herramientas, tipos exactos de índice y casos límite de tamaño |
| **ACE-60. VCF multimuesta por referencia** | Cada conjunto solicitado contiene exactamente un VCF de verdad multimuesta con todos sus individuos y los mismos identificadores usados en BAM/CRAM, grupos de lectura, genotipos y manifiesto. No incluye individuos de otra referencia y no genera VCF individuales ni archivos separados por clase o complejidad | Casos de coherencia de identificadores y organización |
| **ACE-61. VCF ordenado, comprimido e indexado** | Por defecto, el VCF sigue el orden de secuencias de la referencia y las coordenadas dentro de cada una, está comprimido con BGZF y tiene un índice TBI o CSI compatible. Puede solicitarse texto sin comprimir. La ejecución falla si VCF, compresión, índice, cabecera y referencia no superan la validación correspondiente | Selección TBI/CSI, herramientas y casos límite |
| **ACE-62. Solo loci diferentes de la referencia en VCF** | El VCF contiene un registro cuando al menos una muestra del conjunto tiene un alelo no de referencia, aunque ese ALT esté fijado en todas las muestras. No emite posiciones idénticas a la referencia ni bloques gVCF por defecto; el fichero estructurado de genotipos y haplotipos conserva la verdad completa | Casos invariantes de referencia, ALT fijado, loci polimórficos, multialélicos y distintas ploidías |
| **ACE-63. VCF independiente de la evidencia observada** | El VCF se construye desde el estado genotípico faseado de la simulación, nunca mediante inferencia desde FASTQ, BAM o CRAM. En cada locus incluido conserva el genotipo completo y la fase real de todas las muestras aunque tengan cobertura cero, contaminación, errores, calidad baja o mapeo ausente, incorrecto, múltiple o ambiguo; esos casos no producen genotipos ausentes. Una limitación de representación se conserva mediante el complemento de verdad y no se confunde con falta de evidencia | Casos con cobertura cero y degradaciones combinadas; comprobación de independencia respecto a FASTQ y BAM/CRAM |
| **ACE-64. Validación interna contra la verdad** | Siempre que existen FASTQ o BAM/CRAM, existe un resultado estructurado enlazado desde el manifiesto. Sin ejecutar un *SNP caller*, comprueba contra la verdad las procedencias, parejas, alineamientos, referencias e identidades —la comparación pareja a pareja del FASTQ final con la verdad la garantiza la batería obligatoria de REQ-VAL-03, no cada ejecución—, e informa cobertura, soporte alélico, errores, contaminación, duplicados y demás magnitudes aleatorias. Cada resultado estadístico registra ámbito, esperado, realizado, tamaño observado, desviaciones absoluta y relativa y explicación; si no puede calcularse, figura como «no evaluable» con causa | Métodos estadísticos, formato, esquema y casos de medida no evaluable |
| **ACE-65. Consecuencias de la validación** | Un archivo, formato, índice o cabecera inválidos, una referencia o identificadores incompatibles, un genotipo imposible, una procedencia o haplotipo imposible o un artefacto sin explicación trazada detienen la ejecución e impiden completar el ámbito afectado. En el FASTQ final, la procedencia de cada pareja no se comprueba en la ejecución sino con la batería obligatoria de REQ-VAL-03. Una cobertura u otra magnitud aleatoria desviada se informa y permite completar, sin tolerancia de aceptación ni opción de elevarla a error. N desviado conserva un aviso no invalidante. Ne realizado no tiene objetivo; N realizado=0 aplica su política específica | Cobertura desviada que completa, procedencia imposible que falla, medida no evaluable y aviso de N |
| **ACE-66. Contenido genotípico del VCF verdadero** | En cada locus incluido, `GT` coincide con el genotipo real simulado y conserva fase y ploidía aunque la cobertura sea cero o las lecturas estén degradadas. El VCF no contiene `DP`, `AD`, `GQ`, `PL` ni ningún otro campo `FORMAT` derivado de observaciones o inferencias. La cobertura, el soporte alélico, las calidades y métricas equivalentes aparecen en los resultados de validación de FASTQ/BAM/CRAM, no en el VCF | Casos con distintas ploidías, cobertura cero y degradaciones; inspección de campos `FORMAT` |
| **ACE-67. QUAL y FILTER del VCF verdadero** | Todos los registros válidos usan `QUAL=.` y `FILTER=PASS`. La cabecera explica que no se estima una calidad probabilística y que `PASS` identifica un registro verdadero validado estructuralmente. Si un registro no puede representarse mediante el VCF y su complemento cuando corresponda, o no puede validarse, se produce un error estructural, se detiene la creación del conjunto, este no se marca como completo y el registro no se emite como `PASS` | Casos de cabecera válida, complemento enlazado, registro no representable y fallo de validación |
| **ACE-68. Alcance WGS y preparación** | F4 acepta exclusivamente WGS de DNA genómico con Illumina PE, en preparación `pcr_free` o `pcr`. Rechaza PacBio HiFi, Oxford Nanopore, PacBio CLR, paneles, amplicones, GBS y captura o reducción de representación. El perfil de sesgo GC calibrado, los duplicados ópticos y de agrupación y el marcado quedan en DTF-056 y DTF-055 | Casos de rechazo por tecnología y protocolo, y admisión de las dos preparaciones |
| **ACE-69. Objetivo y muestreo de bibliotecas WGS** | En F4, cada biblioteca declara exclusivamente cobertura; rechaza un número de lecturas o parejas como objetivo y deriva el número entero de parejas PE. La cobertura usa bases de lectura divididas por la longitud haploide de la referencia estructural, sumando cada secuencia una vez; `N` cuenta tanto en longitud como en bases y posiciones muestreadas y se resume por separado. Las posiciones se muestrean uniformemente y de forma reproducible y la profundidad previa a artefactos es aproximadamente Poisson, sin profundidad exacta por base. Mapeo y cobertura alineada se incorporan desde DTF-055 y no redefinen el objetivo | Prueba de conversión desde cobertura, rechazo numérico, casos con `N` y distribución de muestreo |
| **ACE-70. Ploidía, copias y soporte alélico WGS** | Sin excepciones, las lecturas se reparten por longitud y número de copias, cada copia recibe cobertura semejante y la profundidad cromosómica total es proporcional a su ploidía. Los alelos contribuyen según dosis; la validación admite variación aleatoria y no exige balance exacto. No existen parámetros de sesgo alélico o *allele dropout* forzados | Métricas y resúmenes por copia o haplotipo |
| **ACE-71. Un único alineamiento final** | F4 no genera BAM/CRAM ni un evento de control. Tras DTF-050 y DTF-055, cada evento conservará solo su BAM/CRAM final con las degradaciones configuradas; un control sin degradaciones será otro evento con misma verdad, referencias y muestras, pero subsemilla, lecturas y archivos propios, enlazado por manifiestos | Rechazo F4 y futuros identificadores técnicos de eventos relacionados |
| **ACE-72. Contaminación biológica sustitutiva** | Cada lectura o pareja contaminante sustituye una propia de la receptora sin reducir los datos de la donante. Cada receptora sortea su fracción total dentro del rango 0–100 %; el 100 % representa sustitución completa. Un rango inválido o un receptor sin donante elegible con objetivo positivo detiene antes de generar | Unidades exactas y casos límite |
| **ACE-73. Fuentes y reparto de contaminación** | Las fuentes son otros individuos de la misma población, compatibles por construcción. Para cada unidad, el donante se sortea reproduciblemente entre los elegibles; los aportes por donante son el resultado observado. F4 no admite matrices dirigidas, pesos manuales ni FASTQ externos | Casos de reparto, aislamiento poblacional y ausencia de donantes |
| **ACE-74. Transferencia y descarte por índices** | Una lectura o pareja reasignada por índices sale de la donante y entra en la receptora sin duplicarse. F4 la evalúa una sola vez con su origen pre-salto y materializa todas las transferencias simultáneamente. Las descartadas o sin asignar no se reemplazan y reducen cobertura. Informe y manifiesto conservan objetivos, transferencias, descartes, totales y cobertura final | Casos sin cadena, por permutación de bibliotecas y por descarte |
| **ACE-75. Plantillas y sistemas de cruce** | Existen plantillas F1, F2, retrocruce, autofecundación y pedigrí simple. F2 permite autofecundar F1 o cruzar F1. RIL, introgresión y MAGIC se expresan con cruces personalizados. El sistema admite especies autógamas y alógamas y registra modo, parentales y descendientes | Sintaxis del sistema general y casos por plantilla |
| **ACE-76. Apareamiento mixto y contribución parental** | La autofecundación es una probabilidad reproducible de 0–100 % por evento, sustituible por población, subpoblación y fase. Cada intento elige reproduciblemente el tipo y parentales solo entre opciones con ploidía y estructura reproductivas compatibles; fuera de la autofecundación usa dos supervivientes distintos, sin ponderación por parentesco, distancia o genotipo. La incompatibilidad se registra como causa reproductiva, no como selección de viabilidad. Un parental puede reutilizarse sin límite de descendientes en v1 | Tasas realizadas; opción estructural inválida; ausencia de pareja compatible |
| **ACE-77. N, Ne y descendencia** | N objetivo es obligatorio al iniciar y fija el número de intentos reproductivos; cada éxito crea un descendiente. Se procesan N intentos o se registra inequívocamente la imposibilidad común de los restantes. Se conservan éxitos, fallos y causas, N realizado, desviación y aviso. Una imposibilidad previa se rechaza y N=0 aplica su política. Ne objetivo, absoluto o Ne/N, se rechaza antes de simular; Ne realizado usa progenitores con descendencia y desigualdad de contribuciones, nunca heterocigosidad, endogamia o LD, y si no es evaluable conserva la causa | N alcanzado/parcial, imposibilidad previa, N=0, rechazo de Ne objetivo y Ne realizado/no evaluable |
| **ACE-78. Generaciones e historial reproducible** | Las generaciones son discretas y no solapadas. Los individuos parentales solo existen como población activa en su generación y los sustituye la descendencia; un cambio de N no los elimina retrospectivamente. Se materializan estados completos de población inicial, final y generaciones o muestreos solicitados, y solo resúmenes de las demás. La información interna permite reconstruir el linaje detallado solicitado sin exportar antepasados intermedios. No hay niveles de trazabilidad ni reducción por escala. La regeneración biológica exige misma semilla, configuración efectiva, entradas, perfiles y versión | Evolución materializada y no materializada; esquema del historial |
| **ACE-79. Mutaciones evolutivas** | SNP, inserciones, deleciones y cada SV usan tasas independientes por oportunidad válida y generación. Tras recombinación, cada clase cuenta en todas las copias actuales sus candidatos propios: la ploidía y cada duplicación aumentan oportunidades, una deleción las elimina y un ancla o intervalo inicial cuenta una vez aunque el evento necesite destinos o extremos condicionados. Los ámbitos efectivos no se solapan. La media es tasa×oportunidades y el recuento Poisson se sortea una vez antes de actualizar candidatos evento a evento. `N` se excluye de SNP, motivos de repetición y anclas que necesitan base concreta, pero no de intervalos estructurales que la conservan. Cada locus repetido elegible muta una unidad | Casos de ploidía, duplicación, deleción, región solapada, destino condicionado, locus repetido y exclusiones de `N` |
| **ACE-80. Sin semántica de elementos transponibles en v1** | La configuración rechaza catálogos, familias, actividad, movilización, mecanismos de copiar o cortar y pegar, reglas de destino y metadatos específicos de TE. Un FASTA real se trata como bases sin anotación TE | Casos de rechazo y comprobación de ausencia de campos y salidas TE |
| **ACE-81. Clasificación genérica de copias e inserciones** | Copiar una región preexistente, aunque biológicamente corresponda a un TE, se representa como duplicación segmentaria genérica. Añadir una secuencia nueva se representa como inserción genérica. Verdad, VCF y manifiesto no les atribuyen familia, mecanismo ni metadatos TE | Casos de duplicación e inserción sin anotación TE |
| **ACE-82. Selección de viabilidad** | Toda la ejecución usa exactamente un SNP bialélico seleccionado sobre A, C, G o T, nunca `N`, identificado por referencia estructural, secuencia, coordenada e ID, y presente una vez por copia aplicable. Para ploidías 1–10, cada dosis alternativa posible tiene valor genético explícito. El locus queda protegido: un evento explícito solapante se rechaza y uno aleatorio nunca lo elige; la recombinación puede transmitirlo sin perder identidad. Antes de seleccionar, cada elegible tiene dosis, carácter y aptitud inequívocos; las aptitudes son finitas, no negativas y alguna es positiva. Máximo cero, aptitud negativa/no finita o locus ausente/duplicado detienen antes de supervivencia y no son extinción. Se rechazan otras clases de locus y funciones no direccionales | SNP válido por varias ploidías; `N` rechazada; solapamiento explícito/aleatorio; máximo cero; aptitud inválida; locus ausente/duplicado; recombinación conservadora |
| **ACE-83. Extinción y migración** | La extinción planificada invalida dependencias posteriores detectables. Con N realizado=0, la política global desactivada puede sustituirse por fase y subpoblación: desactivada detiene toda la simulación; activada registra extinción por resultado y omite atómica y transitivamente eventos dependientes con cadenas de causas, mientras continúan ramas independientes. Recolonizar crea otro ID. La migración simultánea usa pares proporcionales o exactos, sin reemplazo ni A→B→C, cambia conjuntos reproductores pero no N objetivo. Antes de simular se rechaza cualquier combinación de rutas que pueda dejar individuos basados en referencias estructurales distintas dentro de una unidad reproductiva; las subpoblaciones basadas en referencias distintas solo pueden coexistir si permanecen reproductivamente aisladas | Reglas técnicas de asignación conjunta y casos con referencias iguales y distintas |
| **ACE-84. Deriva y orden generacional** | La deriva emerge del muestreo finito y no existe un paso artificial adicional. Las ocho etapas de REQ-REP-24 tienen un orden único y no configurable. Una etapa opcional desactivada se omite en su posición. Cualquier campo, lista o valor con otro orden se rechaza antes de simular e identifica lo solicitado y la regla v1. Varios eventos demográficos exigen un orden total explícito dentro de la primera etapa y cada uno recibe el estado del anterior. El historial conserva etapas aplicadas y omitidas y ambos órdenes | Todas las etapas; una opcional omitida; alternativa rechazada; varios eventos demográficos; registro efectivo |
| **ACE-85. Recombinación, bivalentes y estructura** | Toda la ejecución usa tasa uniforme en cM/Mb o mapa físico/genético completo. Sin interferencia, los entrecruzamientos por bivalente siguen Poisson según la longitud genética. Cada cromosoma recibe al menos uno. Un *scaffold* lo recibe si supera un umbral general, sustituible por secuencia, expresado exclusivamente en cM o bases; si no le corresponde recombinación, transmite intacta la copia elegida. Manifiesto y validación conservan regla, valor y procedencia. Las ploidías pares forman al azar bivalentes solo cuando todas las copias y parentales comparten la estructura canónica, sin preferencia de subgenoma, multivalentes, doble reducción ni compatibilidad parcial | Método exacto de posiciones; mapas; *scaffold* intacto; SV fijada idéntica y cada SV heterocigota |
| **ACE-86. Linaje detallado de individuos muestreados** | Solo los individuos incluidos en muestreos o materializaciones adicionales solicitados exportan puntos de recombinación y origen de cada segmento. Cada segmento alcanza al individuo y copia haplotípica fundadores y las mutaciones de novo forman capas separadas. La ejecución conserva internamente lo necesario aunque no exporte antepasados intermedios; los resúmenes no enumeran ese detalle | Evolución muestreada/no muestreada y reconstrucción a través de un antepasado no materializado |
| **ACE-87. Trazabilidad y límites estructurales** | Las coordenadas actuales se relacionan con las fundadoras cuando existe correspondencia, conservando orientación. Cada copia duplicada y cada inserción nueva tiene identificador estable; las deleciones conservan el intervalo fundador ausente. En una copia haplotípica se permiten eventos estructurales no solapados, incluso adyacentes, pero se rechaza solapamiento, anidamiento o modificación de una estructura previa. La única excepción entre fuente y destino de un mismo evento es la duplicación cuya fuente abarca la secuencia completa. Haplotipos distintos pueden solaparse. SNP e indels se permiten en segmentos modificados, salvo si solapan o atraviesan un punto de ruptura; la adyacencia se permite. Historias distintas pueden producir el mismo estado estructural canónico sin perder su trazabilidad | Formato de relaciones y equivalencia canónica; casos de historias distintas |
| **ACE-88. Modelos de población inicial** | Cada locus o bloque y subpoblación usa modo probabilístico predeterminado o controlado explícito sin mezclarlos dentro de la unidad. Admite Hardy-Weinberg en ploidías 1–10: binomial por dosis en loci bialélicos y multinomial por composición en multialélicos. También admite frecuencias explícitas de genotipo o dosis y genotipos multilocus faseados. En Hardy-Weinberg controlado se fijan recuentos alélicos, pero los genotipos se distribuyen aleatoriamente condicionados al modelo, sin exigir recuentos genotípicos exactos salvo configuración explícita. Frecuencias y recuentos suman, respectivamente, 1 y el total aplicable; los datos incompatibles se rechazan | Casos HWE haploide, diploide y poliploide, bialélico y multialélico, por modo |
| **ACE-119. Preparación amplificada por PCR** | Con `pcr`, las parejas de una biblioteca se organizan en familias de amplificación; los duplicados nacen antes de los errores y de las calidades; la composición actúa al elegir la molécula original y además en la media del tamaño de familia; la verdad del individuo, su VCF y el manifiesto de verdad quedan intactos; con todos los parámetros neutros los FASTQ son byte a byte los de `pcr_free`; y el manifiesto publica la cota de operaciones y memoria como valor calculado sin ejecutar. Con loci de repetición declarados, la combinación exige el tartamudeo de base activo y añade el tartamudeo heredable por linaje (REQ-CONF-138, REQ-DAT-82) | Huella congelada del FASTQ sin PCR, oráculo de duplicados sobre los bytes, par de ejecuciones que aísla la desigualdad de los primeros ciclos y validador independiente que rederiva desde la semilla |
| **ACE-120. Multiplicador de la PCR en homopolímeros** | Sin multiplicador, una ejecución amplificada con microsatélites publica los mismos bytes que antes de existir el campo. Con 2,5, la fracción de lecturas con tartamudeo que un oráculo cuenta sobre los FASTQ en un homopolímero a su longitud de referencia reproduce 0,0675 en vez de 0,17, y la de un dinucleótido sigue en 0,038; la probabilidad por ciclo se modula con la longitud del tracto igual que la derivada; un valor fuera de [1, 37] o junto a una sustitución directa del homopolímero se rechaza antes de simular | Huella congelada de un escenario amplificado con microsatélites medida antes del cambio; prueba de composición sobre los FASTQ con tamaño muestral calculado; vectores calculados a mano a la longitud de referencia y en un tracto corto; rechazos de admisión; manipulaciones rechazadas por el juez |
| **ACE-121. Detección de microsatélites sobre la referencia final** | Sin la sección de microsatélites no hay loci y los bytes publicados de los escenarios sin microsatélites son los de antes (huella congelada). Con ella, una referencia con tractos plantados en posiciones escritas en la prueba da exactamente esos loci, en las tres clases de referencia —suministrada, con tractos insertados, simulada— y siempre en coordenadas de la referencia final; el deslizamiento común es obligatorio y su ausencia se rechaza nombrando el campo; un locus declarado o insertado sin tracto detectado se rechaza nombrando el locus y el criterio que no alcanza, y uno de 7 o más pb queda exento; un SNV dentro de un tracto detectado retira el tracto y se publica la causa (*nota del 03/11/2026: desde la entrega 3 del plan de indels poblacionales ese SNV pasa a ser un alelo del locus, REQ-IND-70, y la retirada queda para lo que no cabe*), y la matriz generada no cae en ninguno con dos semillas distintas; la reducción en la misma ejecución se rechaza indicando el camino en dos ejecuciones; el catálogo y sus recuentos de descarte se publican y un juez que no llama al detector rechaza cada alteración hecha a mano; la batería de parejas finales ejercita al menos un locus detectado en cada escenario. **Los criterios finos y la forma de publicar son provisionales hasta la pausa de la entrega 1** | Verdad plantada con tractos escritos a mano en la prueba; buscador de tiradas exactas por fuerza bruta como segundo oráculo; fixtures saturados por criterio; huella congelada de escenarios sin microsatélites; juez con cada comprobación disparada y prueba de independencia mutando la medida de pureza; batería de DTC-101 con detectados; puerta externa del VCF | Criterios definitivos, forma del catálogo publicado, tope de unidades, regiones y regla exacta de coincidencia (pausa de la entrega 1) |
| **ACE-122. Microsatélites plantados al azar en una referencia simulada** | Sin la tabla `random_repeats` los bytes publicados son los de antes (huellas congeladas con el binario del commit base, incluida la de una referencia simulada con loci declarados y detección). Con ella, la misma semilla y la misma tabla dan el mismo FASTA; el número de tractos de cada secuencia es `⌊D × L / 10⁶ + ½⌋`; cada tracto queda entero dentro de su ventana con el margen, con un motivo de la tabla o su complemento inverso y unas copias entre el suelo y el tope; una ventana con un locus declarado no recibe tracto; añadir un declarado cambia solo la ventana que lo contiene; un suelo que no cabe en la ventana más corta se rechaza antes de simular; un tracto plantado que la detección no encuentra se publica con `.` y la ejecución termina; la tabla de plantados y el bloque de la configuración efectiva se publican y dos jueces que no llaman al plantador rechazan cada alteración hecha a mano. Se observa con un fixture saturado de ventanas de tamaño mínimo; vectores congelados del plantado; consumo del relleno contado con la fuente instrumentable; pruebas estadísticas de la hebra y de la geométrica truncada con el valor de la variante defectuosa calculado en la prueba; una mutación de lo publicado por regla de los jueces; medición con el producto sobre 10 Mb con la composición del tomate | Ninguno por decidir; los criterios de prueba están en los pasos F6.4.6.3 a F6.4.6.12 del plan |
| **ACE-89. LD y fase iniciales** | F5 genera por bloque×subpoblación una distribución haplotípica SNP-only desde marginales y un perfil de media `r²(d)`, sin panel ni haplotipos aportados. La tabla H×S y q son la fuente de verdad; desde ellas se reconstruyen marginales, D, `r²`, signos y frecuencias. El probabilístico muestrea q y el controlado usa únicamente cuotas enteras factibles que suman C. Los bloques conservan fase e identidad y permanecen intactos hasta la primera meiosis de F7.1 | Oráculo H×S/q/D/`r²`, fijos, bins, signos, cuotas y ausencia de panel/recombinación |
| **ACE-90. Endogamia inicial** | F automático se configura para la población completa o se sustituye por subpoblación exclusivamente diploide, siempre entre 0 y 1 y nunca por locus, región o bloque. Usa las fórmulas bialélica o multialélica de REQ-EVO-47/48: F=0 coincide con Hardy-Weinberg, un valor intermedio modifica las probabilidades según esas fórmulas y F=1 produce homocigosis completa. F en ploidía 1 o mayor que 2 se rechaza antes de simular con ámbito y ploidía. En poliploides se usa HWE sin F o una distribución explícita local, que prevalece. F realizado se calcula solo en diploides, puede ser negativo sin constituir error y figura como «no aplicable» en las demás ploidías | Casos F=0, intermedio y 1; rechazo P=1 y P>2; distribución explícita poliploide; F realizado no aplicable |
| **ACE-91. Fundadores trazables** | Todos los individuos de la población inicial son fundadores con identificadores estables propios. Cada copia haplotípica también tiene identificador propio aunque su secuencia coincida con otra, y toda traza posterior alcanza una copia fundadora concreta | Formato de identificadores y casos de reconstrucción |
| **ACE-92. Selección de muestreos** | Un evento admite identificadores explícitos, selección aleatoria sin reemplazo o ambas, además de estratos no solapados por subpoblación, grupos y filtros de genotipo. Los explícitos se incorporan primero y se excluyen del sorteo. Duplicados, individuos incompatibles, estratos ambiguos o tamaños mayores que los elegibles detienen el evento sin reemplazo ni reducción silenciosa | Sintaxis de filtros y estratos y casos de prueba |
| **ACE-93. Evento explícito inicial** | F4 admite inicialmente un único evento explícito con identificador, selección, una población, FASTQ y subsemilla. Generar FASTQ exige tecnología y perfil; BAM, CRAM y mapeador no forman parte de F4 y se incorporarán desde F6.6 sobre esos FASTQ finales. Un evento que solo materializa verdad o VCF carece de esos requisitos técnicos. Varios eventos o poblaciones se aplazan en DTF-050 | Rechazo de cardinalidad y caso de un evento |
| **ACE-94. Organización, atomicidad y exportación** | La raíz conserva una sola copia verificable de cada referencia e índice y un manifiesto general. Cada evento tiene directorio y manifiesto propios; la raíz enlaza su configuración resuelta, referencias y subsemilla incluso antes de que existan resultados. Cuando el evento produce resultados reales, ambos manifiestos los enlazan y los separan por referencia, sin crear resultados vacíos para salidas no activadas. Ejecución, evento, conjunto y artefacto distinguen estados incompleto, completo y fallido. Cada artefacto se publica atómicamente tras validarse; el éxito exige todas las unidades y la trazabilidad obligatoria completas. No se publica ni exporta una versión degradada por recursos. Los conjuntos completos independientes se conservan y el paquete autocontenido valida sus sumas antes y después | Preflight insuficiente, ausencia de degradación, esquema, sumas y formato |
| **ACE-95. Coordenadas y límites estructurales** | La configuración usa coordenadas basadas en 1 e intervalos cerrados; cada formato externo usa su convención oficial mediante conversión documentada. Cada duplicación usa el estado inmediatamente anterior para interpretar origen y destino y conserva las correspondencias posteriores. Una fuente completa puede insertar la copia dentro de la misma secuencia; una fuente parcial solo puede usar un destino adyacente o externo a su intervalo. Inserciones, deleciones, inversiones y puntos de ruptura respetan las reglas terminales, y toda translocación conserva subeventos, segmentos y orientaciones sin vaciar una secuencia | Representación técnica y casos límite |
| **ACE-96. Límite local de copias** | El máximo local predeterminado y provisional es 10 copias totales, incluida la original, por familia de copia e intervalo fundador dentro de cada copia haplotípica. Se contabiliza de forma acumulada y separada de ploidía y repeticiones en tándem. Un valor mayor requiere configuración explícita, genera una advertencia y activa una estimación previa de memoria, almacenamiento y volumen de datos. Si supera el presupuesto configurado se rechaza; si no, continúa. No existe otro máximo absoluto fijo y el valor predeterminado debe revisarse mediante pruebas de rendimiento | Pruebas de rendimiento y casos acumulativos y de presupuesto |
| **ACE-97. Reproducción de familias** | Cada evento tiene un parental para autofecundación o dos para cruzamiento sexual; otras cardinalidades se rechazan. Todos los parentales usan la misma referencia estructural, ploidía par e igual y estado estructural canónico idéntico en cada secuencia reproductiva. El orden de dos parentales no cambia el modelo y los diseños con tres o más fundadores forman un grafo. Clonación, apomixis, dobles haploides, referencias distintas y parentales estructuralmente heterocigotos se rechazan | Casos por tipo, diploide/tetraploide, ploidía impar/desigual, estructura y referencia |
| **ACE-98. Segregación y mutación familiar** | La transmisión elige con igual probabilidad una copia de cada bivalente estructuralmente idéntico, sin conversión génica, distorsión ni impulso meiótico. SNP, *indels* pequeños y repeticiones distintas se transmiten como alelos. Deleción, duplicación, inversión, inserción estructural o translocación heterocigotas impiden reproducir; el mismo estado estructural fijado en todas las copias y parentales sí se admite aunque tenga historias distintas. Una SV de novo puede existir en la descendencia, pero el portador queda fuera de intentos posteriores mientras sea incompatible; su exclusión y los fallos resultantes se registran conforme a N | Casos por clase SV, SV fijada, SV de novo con reproducción posterior y variantes pequeñas |
| **ACE-99. Independencia VCF entre referencias** | Cada referencia produce un VCF construido directamente en su secuencia y coordenadas, con un espacio propio de identificadores. Muestras biológicas pueden compartir identificador, pero VCF, complemento y manifiestos no contienen identificadores globales ni correspondencias registro a registro entre variantes de referencias diferentes | Casos con dos referencias y revisión de metadatos |
| **ACE-100. Identidad técnica y biológica** | `SM` de BAM/CRAM y las columnas del VCF usan el identificador biológico estable. Cada individuo tiene un grupo de lectura por evento, único en toda la ejecución, que distingue evento, biblioteca y tanda y coincide entre FASTQ, BAM/CRAM cuando existan y manifiesto. Cada instancia de lectura o pareja tiene identidad única dentro del evento. En F4, los vínculos de copia biológica, transferencia técnica o duplicación se conservan solo transitoriamente para generación y validación; el manifiesto no publica identificadores individuales de procedencia | Cabeceras, grupos de lectura, validación por reproducción y casos de colisión |
| **ACE-101. VCF estable entre eventos** | Dos eventos con los mismos individuos, referencia y verdad producen VCF con idénticos identificadores locales, coordenadas, REF, ALT y genotipos aunque cambien tecnología, subsemilla, FASTQ, BAM/CRAM o degradaciones | Casos con eventos técnicos diferentes |
| **ACE-102. ALT fijados y multialélicos** | Un ALT fijado en todas las muestras se incluye porque difiere de la referencia. Varios ALT representables en el mismo locus se reúnen en un registro multialélico normalizado y `GT` conserva ploidía, dosis y fase. Los casos no representables usan el complemento sin pérdida | Casos fijados, multialélicos, poliploides y solapados |
| **ACE-103. Variantes pequeñas solapadas** | SNP e *indels* pueden solaparse en una copia haplotípica. Los explícitos exigen un orden, se aplican secuencialmente y usan el estado inmediatamente anterior como marco de coordenadas. La verdad actual y el VCF derivan de la secuencia final; el historial marca cada evento como activo, modificado o eliminado. Un objetivo ya eliminado detiene la configuración; no se ignora ni recoloca. Un SNP eliminado por una deleción no se emite como variante actual. Haplotipos distintos se resuelven independientemente y sus alelos finales pueden coexistir como ALT con fase y dosis. Varios eventos de un haplotipo que formen un alelo final se emiten como una sola variante o ALT compleja normalizada y usan complemento si hace falta | Casos secuenciales, multialélicos, complejos, de eliminación y de error |
| **ACE-104. Modos de frecuencia alélica** | Cada locus o bloque×subpoblación usa exclusivamente modo probabilístico o controlado. El probabilístico es predeterminado, muestrea desde las probabilidades y registra esperado y realizado sin tolerancia controlada. El controlado, solo explícito, elige un vector de recuentos que suma C y minimiza conjuntamente la desviación; exige 0,5/C o una tolerancia más estricta resuelta para esa unidad. Después distribuye copias aleatoriamente entre individuos condicionado al modelo aplicable. En F5 el TOML admite un valor predeterminado por subpoblación y una sustitución única por `population_id`×`block_index`; efectivo y manifiesto expanden modo solicitado/efectivo, procedencia y tolerancia declarada/efectiva para todas las parejas. Controlado exige F=0; F>0 usa exclusivamente probabilístico. Restricciones incompatibles detienen y los empates siguen el orden o RNG normativo de su fase y se registran | Casos por ploidía, multialelismo, bloques, sustitución, modelo, tolerancia y restricciones |
| **ACE-105. Normalización de probabilidades y frecuencias** | Todo conjunto que deba sumar 1 se compara con una tolerancia general configurable. Una desviación dentro de ella se normaliza y registra con valores y suma antes y después; una desviación mayor o una suma no normalizable produce un error. El valor predeterminado se fija en implementación. Esta tolerancia no sustituye `0,5/C` ni otras tolerancias específicas con otra finalidad | Valor predeterminado, precisión numérica y casos dentro, fuera y no normalizables |
| **ACE-106. Catálogo declarativo común** | División, fundación, migración y selección de descendientes usan el mismo catálogo: identificadores, azar, población o grupo, alelo, genotipo, dosis o haplotipo en uno o varios loci, Y/O/NO y cantidad exacta o proporcional. Las proporciones son probabilidades individuales reproducibles y los números exactos seleccionan sin reemplazo o fallan por insuficiencia. Las reglas usan la verdad biológica. Scripts, código, funciones personalizadas y reglas desconocidas se rechazan; una regla nueva exige ampliar el programa y la especificación | Sintaxis técnica de las reglas y casos compartidos por los cuatro procesos |
| **ACE-107. Colisiones en la generación aleatoria** | Los eventos explícitos se aplican primero en su orden declarado. Después, cada clase cuenta su espacio inicial de oportunidades, sortea una vez su recuento Poisson y se procesa en el orden duplicaciones, deleciones, inversiones, translocaciones, repeticiones en tándem, *indels* y SNP. Cada evento se elige solo entre candidatos válidos en el estado anterior y actualiza el espacio para el siguiente, sin reintentar candidatos inválidos, volver a sortear ni aplicar un límite de intentos. Si faltan destinos para completar el recuento, la generación falla sin aceptar menos ni advertir; se registran oportunidades, media y números sorteado, aceptado antes del fallo y finalmente activo | Casos con colisiones, agotamiento progresivo, denominador inicial y diferencia entre los tres recuentos |
| **ACE-108. Cardinalidad entre verdad, VCF y complemento** | Cada conjunto solicitado contiene exactamente un VCF multimuesta estándar. Un registro F2 que agrupa ALT de varios casos usa `GPS_CASE` multivaluado con IDs originales únicos y canónicos; `truth.jsonl` conserva ALT↔casos y no se crea un caso compuesto. Un caso plenamente representable no crea una entrada complementaria. Un caso complejo puede usar un registro VCF y una entrada complementaria. Una nueva adyacencia usa normalmente dos BND relacionados y, si pierde detalle, ambos enlazan una entrada; una translocación recíproca usa los BND necesarios para sus dos adyacencias, que pueden ser cuatro, y una sola entrada si pierde detalle. Todos los campos `INFO` adicionales están declarados en la cabecera. Dos referencias producen VCF y espacios de identificadores separados | Dos ALT/dos casos; un ALT/dos casos; un caso/varios registros; orden/duplicado/ID inexistente; ausencia de complemento F2; caso complejo de un registro, par BND, translocación recíproca y dos referencias; validación con la versión oficial seleccionada |
| **ACE-109. Poisson y modelo escalonado simple** | Todo recuento de variantes aleatorias usa exclusivamente Poisson y se reproduce con la misma semilla, configuración, entradas y versión. Los cambios concretos se expresan mediante eventos explícitos o el modo controlado aplicable, no como otra distribución. Cada mutación de repetición en tándem añade una unidad completa o elimina una, conforme al sesgo configurado. Seleccionar otra distribución de recuentos, otro modelo de repetición o un salto de varias unidades se rechaza antes de simular e identifica parámetro y valor | Casos Poisson reproducibles, eventos explícitos, expansión y contracción unitarias, valores de sesgo y rechazos de alternativas |
| **ACE-110. Conservación de la base desconocida N** | `N` se conserva y nunca se resuelve. No puede ser SNP, locus seleccionado ni motivo de repetición; sí puede permanecer dentro de una SV o secuencia explícita/copiada. Las inserciones aleatorias y errores solo generan A/C/G/T. Se hereda y recombina sin cambios. WGS puede muestrearla, FASTQ la representa con Phred 0, BAM/CRAM la propaga, GC la excluye de su denominador y cobertura la cuenta. VCF nunca emite SNP con `REF=N` y usa complemento cuando el estándar no conserve otro caso sin pérdida. Validación y manifiesto prueban exclusiones, resúmenes y ausencia de resolución | SNP sobre `N`; SV con `N`; inserciones aleatoria y expresa; herencia; lectura Q0; ventana toda `N`; cobertura; VCF/complemento; ausencia de resolución |
| **ACE-111. Sustituciones y precedencia entre ejes** | Cada parámetro parte de su regla base y solo admite los selectores de su familia. Una regla aplica cuando coinciden todos sus selectores; se eliminan las dominadas y una única máxima fija el valor. Una regla combinada domina las reglas parciales. Sin esa regla combinada, región frente a subpoblación e individuo frente a región son máximas incomparables y se rechazan aunque compartan valor; también se rechazan reglas duplicadas, regiones solapadas con iguales selectores no espaciales y selectores no admitidos. Generación domina fase, subpoblación domina población, locus domina región y secuencia, y una coincidencia concreta domina la ausencia dentro de los demás ejes. Un evento técnico nunca sustituye biología. Configuración efectiva y manifiesto conservan valor, regla ganadora, selectores y procedencia | Herencia base; todas las jerarquías internas; regla combinada; los dos conflictos cruzados; duplicado igual; regiones solapadas; selector no permitido; separación biológica/técnica; procedencia |
| **ACE-112. Objetivo y selección de referencia reducida** | Un FASTA real validado origina otra referencia con ID propio. Exactamente uno de `target_bases` o `reduction_percent` fija un objetivo entero positivo y menor que el origen; `region_size_bases` es positivo. El porcentaje expresa bases eliminadas y retiene `floor(S × (100 − p) / 100)` con decimal exacto. El selector directo proporcional usa subsemilla propia, reparte bloques completos por longitud con capacidad comprobada y compone huecos sin enumerar bases; no reemplaza ni solapa, no duplica ni invierte y produce bloques completos más como máximo un residual para alcanzar exactamente el objetivo. Objetivo imposible, espacio insuficiente o parámetros incompatibles fallan antes de materializar | Casos con objetivo exacto/múltiplo/residual, porcentajes próximos a 0 y 100, rechazo de 0/100, objetivo igual/mayor que origen, semilla repetida, cromosomas/*scaffolds*, vector canónico, no solape y espacio insuficiente |
| **ACE-113. Procedencia y reconstrucción de referencia reducida** | Los intervalos se ordenan por secuencia y coordenada, se concatenan en orientación directa, omiten secuencias sin selección y no crean secuencias vacías. Cada cromosoma o *scaffold* conserva `sequence_id` y clase. `N` se copia y cuenta. FASTA canónico, mapa derivada↔origen, SHA-256, configuración efectiva y manifiesto permiten reconstruir exactamente cada base y explican secuencias omitidas y residual | Reconstrucción con lector independiente, mapa con bordes base 1 cerrados y vectores base 0 semiabiertos, `sha256sum`, FASTA mixto con `N` y corrupción deliberada de cada enlace |
| **ACE-114. Equivalencia de autoría Marimo** | Todas las opciones implementadas están en una de las nueve pestañas mínimas. Escalares usan controles tipados; listas y reglas, tablas con alta/baja/reordenación y selectores visibles. Importar, editar, previsualizar y exportar como unidad conserva significado, IDs, orden y enlaces/rutas relativas. F2–F4 mantienen su único TOML general; F5 usa exactamente un general v3 y un escenario F5 v1 enlazado. Cero o varios escenarios F5, un enlace duplicado o una versión v2/v4 presentada como F5 se rechazan. El binario Rust valida y resuelve, y cualquier cambio invalida la validación previa | Matriz opción→pestaña/control; F5 con una pareja general+escenario válida y casos ausente/duplicado/múltiple/versiones antiguas; comparación UI→conjunto TOML→`EffectiveConfig` o diagnóstico con conjunto manual equivalente |
| **ACE-115. Ejecución segura y accesible desde Marimo** | La aplicación nunca ejecuta automáticamente ni usa shell. Una acción explícita tras validación vigente lanza `run` con argumentos separados y destino no-clobber revisado. Muestra estado, código, logs, diagnósticos y enlaces/resúmenes sin cargar artefactos genómicos grandes. Funciona localmente en Ubuntu/WSL2 Linux y ofrece teclado, foco, etiquetas, ayuda y estados no basados solo en color. Cada capacidad F2–F9 añade controles antes de cerrar | Proceso falso y binario real; cambio posterior a validar; destino existente; logs grandes y artefacto grande; revisión de teclado/foco/color; puerta transversal por hito |
| **ACE-116. Población inicial desde frecuencias SNV** | La ejecución prepara, genera o reutiliza el par canónico TSV+JSON enlazado a una referencia exacta. Solo admite `alt_af`; genera loci bialélicos candidatos sin reemplazo mediante espacio, sustituciones y espectro explícitos y acepta multialelia suministrada. Desde el 03/11/2026 admite también *indels* pequeños anclados y normalizados, suministrados o generados: las filas solapadas forman un locus compuesto en el que cada copia lleva un solo alelo, la matriz generada reparte por el resto las frecuencias de sus solapes, un *indel* fijado se aplica en la copia exactamente donde dice su fila y ninguna fila generada toca un microsatélite; una matriz sin *indels* publica los bytes de antes (huella congelada). *Nota del 03/11/2026 (indels poblacionales): se añadió la frase que empieza «Desde el 03/11/2026»; el criterio anterior solo hablaba de loci SNV.* Las poblaciones asignan frecuencias independientemente, permiten 0/1 solo mediante `fixed`, usan siempre intervalos continuos `[min,max)` que no producen esos extremos, eliminan `ALT` globalmente ausentes sin reemplazo y conservan fijados. En modo `exact`, mayores restos fija las cuotas y una permutación reproducible independiente por población asocia las filas a todos los `variant_id`; el valor usa otro flujo, sin consumo para `fixed` ni cuotas cero, y nunca se asigna por coordenada. HWE es predeterminado y `F` solo diploide; cada individuo pertenece a una población y recibe genotipo/fase reproducibles sin LD ni corrección por muestra finita. Los dos perfiles humanos incorporados son aproximaciones descriptivas explícitas, nunca predeterminadas, exactas por superpoblación ni tasas universales; los perfiles suministrados pueden diferir por población. Las dos excepciones de ejecución son específicas, visibles y trazadas | Preparación y hashes; tabla y VCF rechazado; modos exacto con cuotas, permutación y flujo de valor separados, y estocástico; fronteras 0/1; ausencia de correlación espacial; aislamiento poblacional; consumo cero `fixed`/cuota cero; regiones/pesos; 12 sustituciones y Ti/Tv; perfiles uniforme/SFS 1000G aproximado/SNV12 Harris aproximado; receta compacta, fuente CC BY y SHA-256; ceros/fijados; matriz vacía; multialélico; HWE/F; subsemillas y reordenación; flags limitados; errores de suma, duplicado, referencia y `N` |
| **ACE-117. Haplotipos sintéticos y LD F5** | Un lector independiente valida el único general v3+escenario F5 v1, los cinco perfiles y sus hashes, el decimal racional de cobertura, elegibilidad A/C/G/T, factibilidad exacta y límites. Reconstruye los siete TSV y `truth.jsonl` v2: H×S, q, marginales, D/`r²`, bins, signos, propuestas, mejor intento, cuotas, F, copias, pertenencia, fase, genotipos y fundadores. Recuenta MAN-70 solo desde la verdad estructurada por locus×subpoblación, recalcula las auditorías DTC-049 y las cotas deterministas de operaciones/memoria/bytes 2^32/2^33/2^31, incluidas filas de perfil/normalización, bins y la cota de sitios previa al RNG; comprueba la igualdad de `f5.seed`, modo/tolerancia por bloque×subpoblación, coste acotado sin `2^H`, BLAKE3, RNG, enlaces/versiones/hashes y paridad Marimo→TOML→Rust. No acepta panel externo, SV, repeticiones, mosaicos ni recombinación F5 | Fixtures de cardinalidad/versiones, decimal extremo, objetivo no representable, perfiles/hash, H/S/celdas, D/`r²` degenerado, modos/tolerancias, fronteras de recursos, DTC-049, MAN-70 solo desde verdad v2, `f5.seed`, empate/agote, cuota imposible, F/P, cada artefacto/hashes, vectores ID/RNG y fallo sin artefactos biológicos |
| **ACE-118. Tartamudeo de repeticiones en tándem** | El tartamudeo se aplica **por molécula y tracto declarado, nunca por lectura**: las dos lecturas de una pareja que cubren el mismo tracto muestran el mismo número de unidades. Está desactivado de forma predeterminada y, desactivado, un escenario **sin loci declarados** publica los mismos bytes que antes de que la capacidad existiera. La probabilidad de resbalón por ciclo depende de la **tirada ininterrumpida más larga** del motivo contenida en la molécula y de la **longitud del motivo**, no del número total de unidades; las contracciones y la expansión se ponderan por configuración, con la estructura `{−3,−2,−1,+1}` fijada por el algoritmo y los pesos obligatorios. Los pasos inviables se excluyen **antes** de sortear y con un solo candidato no se consume aleatoriedad. La molécula cambia de longitud y con ella el inserto observado, sin compensar ni descartar. **La verdad, el VCF y sus manifiestos no cambian con la tasa.** Cada decisión se deriva de un ámbito propio indexado por identificador de locus, y el tartamudeo **no es una preparación amplificada**: no introduce duplicados y el perfil se sigue registrando como sin PCR | Vectores congelados de la etapa nueva y los heredados intactos; fixture impuro con el total de unidades igualado; mononucleótido contra tetranucleótido de igual longitud en pares de base; generador instrumentado sobre el candidato único; tracto impuro con la tirada corta a la derecha; quimera y tartamudeo a la vez sin descuadre de origen; dos loci del mismo motivo con sustituciones opuestas; identidad byte a byte con tasa cero y sin loci; comparación de verdad y VCF entre tasas; validador independiente que rederiva desde la semilla y ata cada paso a las unidades escritas |
