# Revisión funcional por casos de uso del simulador de poblaciones genómicas

- **Fecha:** 5 de noviembre de 2026.
- **Estado revisado:** commit `b189264` de la rama `desarrollo`, extraído con `git archive` a una copia aparte y compilado en `--release` con su propio directorio de compilación. No se ha tocado el árbol de trabajo.
- **Qué es este documento:** una revisión independiente de lo que el simulador puede hacer **hoy** para cinco usos concretos, con evidencia. No es una revisión de estilo ni de defectos menores.
- **Cómo leer las afirmaciones.** Cada una lleva una de estas marcas:
  - **[ejecutado]**: comprobado lanzando el programa en esta revisión;
  - **[código]**: comprobado leyendo el código, con fichero y línea;
  - **[documento]**: lo afirma un documento del proyecto y no lo he reproducido;
  - **[supuesto]** o **[extrapolación]**: lo que no he comprobado.

Las máquinas y límites de la medición: WSL2, 14 núcleos, 27 GB de RAM, con otro agente compilando y probando a la vez. Cada simulación se lanzó con un tope duro de 12 GB (`ulimit -v 12582912`), de una en una, con `/usr/bin/time -v`. El programa es **monohilo** [código: no hay `rayon` en `Cargo.toml` ni `thread::spawn` en `src/`], así que ningún tope de hilos hizo falta.

---

## 1. Resumen en una página

| Caso de uso | Veredicto | Lo que lo limita hoy | Cambio mínimo que más lo mejora |
|---|---|---|---|
| 1. Muchos individuos, genoma pequeño (< 1 Mb), llamadores de SNP y SSR | **Apto con límites** | Sin BAM (hay que alinear); lecturas solo Illumina pareadas ≤ 150 pb; los SNV no pueden caer dentro de un microsatélite; una referencia simulada al azar casi no tiene microsatélites | Ninguno imprescindible. Conviene un FASTA real o con tractos declarados; y para cientos de individuos a 30×, paciencia (el coste de las lecturas es lineal, ver §3) |
| 2. Muchos individuos, genoma grande (100–3000 Mb) | **No apto hoy** a densidad realista de variantes; apto con límites hasta ~100 Mb si hay pocas variantes (≤ 10 000) o pocos individuos | El coste crece con el **cuadrado** del número de variantes por copia (`src/segments.rs:609-660`), la verdad ocupa ~0,6 kB por locus e individuo y la memoria la sigue; monohilo | (1) Aplicar las variantes a cada copia en una sola pasada ordenada en vez de una a una; (2) no retener en memoria la verdad por genotipo mientras se escribe |
| 3. Población con LD y haplotipos para probar imputación | **No apto hoy** | La única vía con LD (fundadores F5) no publica VCF ni lecturas; su techo de salida la limita a unos 35 000 pares individuo × SNP (100 individuos × 340 SNP, medido por el proyecto); en doce intentos no conseguí que su búsqueda de haplotipos completara un bloque de más de un puñado de sitios; LD solo dentro de bloques fijos, cero entre bloques; sin recombinantes, sin mapa genético ni perfil de LD incorporado | Lo más barato y realista: aceptar haplotipos fundadores **suministrados** (p. ej. generados con msprime) y publicarlos por la vía directa (VCF y lecturas ya existen). Contradice la retirada del panel externo (DTC-053/055), hay que decidirlo |
| 4. Población con LD y haplotipos para probar faseado | **Apto con límites** para faseado por lecturas; **no apto hoy** para faseado poblacional | La vía directa da verdad faseada, VCF faseado y lecturas, pero sus loci son independientes (no hay LD); F5 tiene LD en teoría pero no da VCF ni lecturas y no la conseguí ejecutar a tamaño útil | Lo mismo que en el caso 3; para faseado por lecturas basta subir la densidad de SNV y alinear fuera |
| 5. Parentales para poblaciones segregantes (F2, retrocruces, RIL) | **Apto con límites** para generar los parentales; **no apto** para hacer los cruces | Con `F = 1` salen líneas totalmente homocigotas y distintas entre sí (comprobado); pero no hay meiosis, recombinación ni cruces (fases F7 y F8 sin código) | Un motor de cruce mínimo: meiosis con tasa uniforme de entrecruzamiento (Poisson) sobre las copias ya existentes; la representación por segmentos ya admite mosaicos |

**Las tres o cuatro mejoras que más casos desbloquean**, por relación beneficio/esfuerzo:

1. **Quitar el coste cuadrático de aplicar variantes a una copia** (`src/segments.rs:609-660`). Esfuerzo pequeño (construir la cadena de modificaciones ordenada de una vez). Desbloquea el caso 2 hasta decenas de miles de variantes y acelera todos los demás.
2. **Admitir haplotipos fundadores suministrados en la vía directa** (un VCF faseado o un TSV de haplotipos por individuo, generado fuera con msprime o tomado de datos reales), de modo que pasen por la matriz, la verdad, el VCF y las lecturas que ya funcionan. Es la forma más barata de tener LD realista con lecturas, SSR y PCR en el mismo paquete, y desbloquea los casos 3 y 4. Contradice una decisión vigente (el panel externo se retiró, DTC-053/DTC-055): hay que reabrirla a sabiendas. La alternativa de conectar F5 al VCF vale menos de lo que parece mientras F5 esté acotada a ~35 000 pares individuo × SNP y su búsqueda no complete bloques realistas (§3.3).
3. **Un cruce mínimo con recombinación uniforme** (F7.1 + F8.2 en su forma más corta). Desbloquea el caso 5 entero y es el primer paso de cualquier haplotipo recombinante.
4. **Reducir lo que la verdad retiene en memoria** (un registro de ~560 bytes por locus e individuo más ~250 bytes por SNP alternativo y copia). Desbloquea más individuos en todos los casos; en el 2 es condición necesaria junto con la mejora 1.

La propuesta de fundadores por coalescente (`design/propuesta-fundadores-coalescentes-0.1.md`) es la vía «buena» para LD realista con historia propia, pero es del tamaño de una fase; la mejora 2 da el mismo resultado para el usuario (haplotipos con LD de historia) a una fracción del coste, delegando la genealogía en msprime, que es además el juez que la propia propuesta elige. Las mejoras 1 y 3 son independientes de esa decisión.

---

## 2. Qué es el simulador hoy, en llano

Dos vías de uso, excluyentes por ejecución [código: `src/main.rs:55-88`, que separa `CliValidatedConfig::Legacy` de `CliValidatedConfig::F5`]:

**Vía directa** (configuración general v4, `schemas/config-general-v4.schema.json`). Es la que usa la guía `uso-con-agentes/GUIA.md` y la única que llega hasta el VCF y las lecturas. Comprende:

- Una referencia **suministrada** (FASTA, con reducción opcional) o **simulada** por composición de bases (`kind = "simulated"`, con `A/C/G/T/N` y lista de secuencias de la longitud que se quiera) [ejecutado: todas las series de §3 usan referencia simulada].
- Una **matriz de SNV poblacional**: suministrada (TSV con `contig, position, ref, alt, population_id, alt_af`), reutilizada, o **generada** con un número exacto o Poisson de loci, posiciones uniformes o por regiones ponderadas, perfil de sustituciones (uniforme o aproximación humana) y modelo de frecuencias (uniforme entre dos cotas, espectro por tramos o aproximación del espectro humano de 1000 Genomas) [código: `$defs.population_snvs_generate` del esquema v4]. Desde la entrega en curso del plan de *indels*, la matriz generada admite **indels pequeños** (`[population_snvs.generate.indels]`, 1–49 pb) [ejecutado: 200 pedidos, 199 publicados en el VCF; el que falta quedó todo-REF].
- **Individuos** en una o varias poblaciones [ejecutado: dos poblaciones con frecuencias propias], ploidía 1–10, genotipos en equilibrio de Hardy-Weinberg o con coeficiente de endogamia `F` (solo diploides). Cada locus se sortea **de forma independiente** de los demás [código: cabecera de `src/initial_genotypes.rs`: «ámbito independiente por locus»]: no hay ligamiento ni LD en esta vía.
- **Microsatélites**: con la sección `[reference.repeat_detection]` el programa barre la referencia final, detecta los tractos de motivo 1–6 pb que cumplen el mínimo de copias, les asigna alelos por deslizamiento (o alelos declarados a mano para un locus concreto) y los sortea por copia [código: cabecera de `src/repeat_genotypes.rs`]. Publica un catálogo (`repeat_catalog.tsv`) y en el VCF cada microsatélite es un registro multialélico con las unidades por alelo en `RUC` [ejecutado: §3, ejemplo `ssr-pcr`].
- **Cambios directos** por individuo y fase (`direct_events`: SNP, inserción o deleción escritos a mano) [código: `$defs.direct_event`].
- **Salidas**: la verdad (`outputs/truth.jsonl`, un registro por copia haplotípica con sus variantes y uno por genotipo, con coordenadas base cero), un **VCF 4.5 faseado** (`0|1`, texto o BGZF) [ejecutado: todos los genotipos llevan `|`; código: `src/vcf_contract.rs:542`], y, si se declara un evento técnico, **FASTQ pareados Illumina** por individuo, gzip, de hasta 150 pb, inserto 350 ± 20 pb, con perfil de calidad sintético, errores, quimeras, *index hopping*, contaminación entre individuos, PCR (duplicados, familias) y **tartamudeo** de microsatélites [ejecutado: ejemplo `ssr-pcr`; documento: DTPD-106 en `design/decisiones-tecnicas-0.1.md`]. Sin BAM ni CRAM (DTF-055, aplazado).
- La interfaz Marimo (`ui/gps_app.py`) escribe esta configuración; sus pestañas «Evolución» y «Familias» están marcadas como no disponibles (F7 y F8) [código: `ui/gps_app.py:2790-2792`].

**Vía de fundadores con LD** («F5»: configuración general **v3** más un escenario y un paquete de perfiles). Genera una población fundadora faseada por **bloques de LD sintéticos**: coloca bloques sobre la referencia, sortea sitios SNP dentro de cada bloque, construye por bloque y subpoblación un catálogo de `H` haplotipos (2 ≤ `H` ≤ 4096, [código: `src/f5_profile.rs:965`]) y ajusta sus alelos por búsqueda local hasta que la media de `r²` por tramo de distancia cae dentro de la tolerancia pedida; después cada copia de cada fundador recibe, **bloque a bloque y de forma independiente**, una fila entera del catálogo, y `F` decide por bloque si la segunda copia repite la fila de la primera [código: cabecera de `src/f5_founders.rs`, puntos 2 y 4]. Publica siete TSV (layout de bloques, sitios, haplotipos, frecuencias, evaluación del LD, fundadores, intentos) y la verdad fundadora `truth.jsonl` v2 [código: `src/f5_artifacts.rs:111,183-219`].

Lo que **no** existe en el código, en ninguna de las dos vías: recombinación, meiosis, cruces, generaciones, selección, migración [código: `grep -i 'meiosis\|recombin\|crossover\|backcross' src/*.rs` solo encuentra dos comentarios que dicen que no se hace]. Son las fases F7 y F8 de la hoja de ruta, sin plan de implementación todavía.

---

## 3. Lo que se ejecutó y lo que salió

Binario: `target/release/genome-population-simulator` compilado desde la copia del commit. Los TOML los escribió un guion (`tools/gen_general.py`, `tools/gen_f5.py` en el directorio de la revisión); todos con referencia **simulada** (una secuencia `chr1`, composición A 0,3 / C 0,2 / G 0,2 / T 0,3), matriz **generada** con frecuencias uniformes entre 0,05 y 0,5, semilla fija, diploides en Hardy-Weinberg salvo donde se indica, VCF de texto.

### 3.1. Serie de escala (vía directa, solo verdad y VCF)

| Ejecución | Genoma | Individuos | SNV | `validate` | `run` (pared) | Memoria máxima | Salida |
|---|---:|---:|---:|---:|---:|---:|---:|
| s1 | 1 Mb | 20 | 1 000 | 2,1 s | **15 s** | 157 MB | 28 MB |
| sep-a | 10 Mb | 20 | 1 000 | 2,5 s | **14 s** | 168 MB | 37 MB |
| s3 | 50 Mb | 20 | 1 000 | 5,0 s | **27 s** | 255 MB | 76 MB |
| sep-b | 1 Mb | 20 | 10 000 | 4 min 56 s | **20 min 44 s** | 1 392 MB | 269 MB |
| s2 | 10 Mb | 20 | 10 000 | 3 min 48 s | **13 min 5 s** | 1 420 MB | 277 MB |
| ind-200 | 1 Mb | 200 | 1 000 | 30 s | **2 min 5 s** | 858 MB | 215 MB |

(Las dos ejecuciones de 10 000 SNV difieren un 60 % entre sí con el mismo trabajo por copia; la máquina estaba compartida con otro agente, así que las cifras de tiempo tienen ese ruido. Las de memoria son estables.)

Lo que dicen estas cifras **[ejecutado]**:

- **La longitud del genoma apenas cuesta.** De 1 a 10 Mb con los mismos 1000 SNV, el tiempo y la memoria no cambian; a 50 Mb suben a 27 s y 255 MB (generar y volver a leer la referencia, y el juez del VCF, que relee el FASTA). La referencia se guarda entera en memoria (10 Mb son 10 MB) y las copias no la duplican: cada copia es una cadena de segmentos de la referencia con sus modificaciones [código: `src/haplotype.rs:87-91`, `HaplotypeCopy { segments: SegmentChain }`].
- **El número de variantes cuesta al cuadrado.** Diez veces más SNV (de 1000 a 10 000) multiplican el tiempo por 50–80 y `validate` por 100–140. La causa está localizada [código: `src/segments.rs:609-660`, función `with_snp`]: cada SNP que se aplica a una copia **copia entera la lista de modificaciones de esa copia** (`segment.modifications().to_vec()`) y la recorre dos veces (`any`) y una tercera para encontrar dónde insertarlo. Con `m` SNP alternativos por copia el coste es del orden de `m²`. En la serie, `m` medio es 275 por copia con 1000 loci (medido en la verdad) y 2750 con 10 000: `(2750/275)² = 100`, que es el factor observado. `validate` lo paga igual porque materializa los individuos como comprobación temporal [código: `src/execution.rs:134-153` y cabecera de `src/initial_individual_materialization.rs`].
- **Los individuos cuestan en línea recta.** Diez veces más individuos (de 20 a 200) multiplican el tiempo por 8 y la memoria por 5,5. La verdad publicada pesa lo mismo (210 MB) en 200 × 1000 que en 20 × 10 000: unos **560 bytes por locus e individuo** (registro `genotype`) más unos **250 bytes por SNP alternativo y copia** (registro `haplotype_copy`, que lleva la procedencia completa de cada SNP) [ejecutado: medido sobre `truth.jsonl` de s1].
- **La memoria sigue a loci × individuos**, no al genoma: 1,4 GB para 20 × 10 000, 0,86 GB para 200 × 1000.

El proyecto tiene medidas propias coherentes con esto sobre una referencia **real** (tomate reducido, 78 Mb, 13 secuencias) [documento: `design/plan-implementacion-deteccion-microsatelites-0.1.md`, apartados 11.10 y 12.3]: 10 individuos con los **56 736 microsatélites** detectados, 1000 SNV y lecturas a 0,1×: **9 min y 3,8 GiB**, con una verdad de 974 MB; 100 individuos con 16 000 loci: **14 min y 11 GB**. Las cifras de memoria de allí (11 GB con 100 × 16 000) son del mismo orden que las mías (0,86 GB con 200 × 1000, 1,4 GB con 20 × 10 000).

### 3.2. Lecturas

Ejecución `reads-10x` [ejecutado]: 1 Mb, 5 individuos, 1000 SNV, evento técnico a 10× sin PCR, lectura de 150 pb pareada. Salieron 33 333 parejas por individuo (166 665 en total, 50 Mb de bases), en **46 s** de pared (45,4 s de usuario) y 103 MB de memoria; 25 MB de FASTQ comprimido. Es decir, unas **3600 parejas por segundo, 1,1 Mb de bases por segundo**, monohilo, con memoria constante (las lecturas se generan una a una desde la vista haplotípica y se descartan [código: cabecera de `src/wgs_sampling.rs`]).

Con ese caudal, el coste de las lecturas es lineal en individuos × genoma × cobertura [extrapolación]:

| Escenario | Bases de lectura | Tiempo estimado |
|---|---:|---:|
| 1 Mb × 200 individuos × 30× | 6 Gb | ~1,5 h |
| 1 Mb × 1000 individuos × 30× | 30 Gb | ~8 h |
| 100 Mb × 100 individuos × 30× | 300 Gb | ~3 días |
| 1000 Mb × 100 individuos × 30× | 3 Tb | ~1 mes |

La ejecución `case1-reads` (§3.6) comprueba el mismo caudal con PCR, tartamudeo y microsatélites.

### 3.3. Fundadores con LD (vía F5): doce intentos, ninguno completó

Quise obtener una población fundadora de 1 Mb con LD por bloques para los casos 3, 4 y 5. Escribí el par general v3 + escenario v1 + paquete de cinco perfiles con el generador `tools/gen_f5.py` (FASTA simulado con su SHA-256, metadato de perfiles con huellas, bloques, huecos entre SNP, espectro, pesos de haplotipos y perfil `r²(d)` por tramos). **Ninguna de las doce configuraciones produjo un paquete completo** [ejecutado; registros en `runs/chain5.log` a `chain16.log` y `runs/f5-*/`]. Lo que me paró, en orden:

1. **Formato de los perfiles** (tres intentos): los pesos deben ser probabilidades (≤ 1; «intervalo o peso inválido»), los decimales deben ir en su forma canónica más corta (`0.0625` sí, `0.062500` no; `1` sí, `1.0` no), y la tolerancia `max_abs_error` del perfil de LD tiene que ser **exactamente 0,05** [código: `src/f5_profile.rs:999`, `error != 0.05`]. Nada de esto lo dice el diagnóstico ni la documentación de usuario; se descubre leyendo `src/f5_profile.rs`.
2. **Los techos duros de recursos** (dos intentos): 100 individuos (50 + 50) sobre 1 Mb con bloques de 5–20 kb y un SNP cada 200–1000 pb exceden el techo duro de operaciones (`operation_units = 1,04·10¹¹` frente a `2³²`) y el de bytes publicados (3,3 GB frente a `2³¹`). Con 40 individuos y menos propuestas de intercambio pasa el preflight. El propio plan de F5 lo deja escrito [documento: `design/plan-implementacion-f5-0.1.md`, §11.5]: sobre el tomate reducido, **100 individuos caben con 340 SNP** (170 bloques × 2 sitios, 98,7 % del techo de salida) y **no caben con 1000 SNP** («queda declarado, no resuelto»). Es decir: **el techo de 2 GiB de salida limita F5 a unos 35 000 pares individuo × SNP**, un orden de magnitud por debajo de lo que necesita una prueba de imputación o faseado.
3. **La búsqueda de haplotipos se agota** (siete intentos, con 4 a 32 haplotipos por bloque, 2 a 15 sitios por bloque y objetivos de `r²` de 0,02 a 1). Cada fallo tarda menos de un segundo —la búsqueda no está consumiendo su presupuesto, se **atasca**— y publica un paquete `failed` con el mejor intento: unas veces por `signs_failed` (3 de 55 parejas, 1 de 66, 8 de 21), otras por `bins_outside` (error de `r²` de 0,08 a 0,45 frente a la tolerancia de 0,05), una por filas duplicadas. El porqué está en la decisión técnica DTC-089 [documento: `design/decisiones-tecnicas-0.1.md`, líneas 1376-1400]: cada sitio recibe una **polaridad al azar** (Bernoulli 0,5), **toda** pareja evaluable debe tener `D > 0` si las polaridades coinciden y `D < 0` si no («no hay cuota de signos»), las propuestas son intercambios `10/01 ↔ 01/10` entre dos filas y dos sitios (conservan las frecuencias) y **solo se aceptan si mejoran estrictamente** la tupla de errores: un ascenso de colina estricto que, con restricciones de signo sobre todas las parejas y tolerancia fija, se queda en un mínimo local en cuanto el bloque tiene más de un puñado de sitios. Además `H` no puede superar `2^S` del bloque más pequeño (diagnóstico `GPS-DOMAIN-105`), lo que obliga a `H` pequeño si algún bloque tiene pocos sitios, y con `H` pequeño el `r²` es alto por fuerza (con `H = 4` la búsqueda no baja de 0,45 cuando se piden 0,2).

Es posible que exista un perfil que cumpla todo a la vez y yo no lo haya encontrado: lo declaro como **sospecha fundada**, no como defecto demostrado. Lo que sí está demostrado es que (a) las pruebas del proyecto usan bloques de 3 a 5 sitios [código: `tests/f5_search.rs:1025,1172`], (b) su única demostración grande usó **2 sitios por bloque** [documento: plan F5 §11.5], y (c) un usuario que quiera bloques de LD de tamaño realista (decenas de SNP) no tiene hoy ni un ejemplo, ni una guía, ni un diagnóstico que le diga qué cambiar. La única configuración de usuario documentada del proyecto (`uso-con-agentes/`) ni menciona esta vía.

### 3.4. Microsatélites sobre una referencia simulada

Ejecución `ssr-10mb` [ejecutado]: 10 Mb simulados al azar, 10 individuos, 1000 SNV, sección de microsatélites con los mínimos de copias por omisión `[8, 6, 6, 6, 5, 4]`: **981 loci detectados**, 1947 registros en el VCF (SNV + microsatélites), 15 s y 252 MB. Una secuencia al azar casi no tiene microsatélites (un locus cada 10 kb, frente a uno cada 1,4 kb en el tomate). Para probar un llamador de SSR hace falta un **FASTA real** o declarar los tractos (la referencia simulada admite `repeat_loci` con `reference_units`, [código: `$defs.simulated_reference.repeat_loci` del esquema v4]).

### 3.5. Parentales homocigotos y dos poblaciones

Ejecución `parents-f1` [ejecutado]: 1 Mb, dos poblaciones de 5 individuos con matrices de frecuencias propias, `genotype_model = "f_diploid"` con `inbreeding_coefficient = 1.0`, 1000 SNV. Resultado: **0 heterocigotos en 9490 genotipos**, 10 muestras en el VCF, y el primer individuo de cada población difiere del otro en 429 loci. 6 s, 191 MB. Como la endogamia se aplica locus a locus, cada individuo es homocigoto en todos los loci pero **su genotipo en cada locus es independiente del de los demás loci**: una «línea pura» por sorteo, no una línea con historia.

### 3.6. El caso 1 completo: lecturas a 30× con PCR, tartamudeo y microsatélites

Ejecución `case1-reads` [ejecutado]: 1 Mb simulado, 20 individuos, 1000 SNV, detección de microsatélites (107 loci), evento técnico a 30× con PCR (10 ciclos, eficiencia 0,9, 10 % de duplicados pedidos) y tartamudeo con los cuatro pasos: 2 000 000 de parejas (600 Mb de bases) en **14 min 21 s** y **364 MB** de memoria, 297 MB de FASTQ comprimido, 1105 registros en el VCF. El manifiesto del evento declara lo realizado: 208 761 parejas duplicadas en 1 791 239 familias (fracción realizada 0,104), 76 750 tractos evaluados para tartamudeo y 29 tartamudeados. Caudal: ~2300 parejas/s, algo menor que sin PCR (§3.2). Todo salió con `state = complete`.

### 3.7. Indels generados

Ejecución `indels-1mb` [ejecutado]: 1 Mb, 20 individuos, 1000 SNV y 200 indels pedidos: 1195 registros en el VCF, 199 con indel (inserciones `G>GAA` y deleciones `TAC>T`, faseados), 11 s y 177 MB. La matriz generada con indels funciona en este commit aunque el plan de *indels* la tenga como entrega 4 «siguiente» en el punto de reanudación [documento: memoria del proyecto]; no he comprobado la paridad Marimo de esa entrega.

---

## 4. Caso 1 — Muchos individuos, genoma pequeño (< 1 Mb), llamadores de SNP y SSR

### Qué ofrece hoy

- Todo el recorrido necesario para un llamador: referencia FASTA publicada (`resources/references/<id>.fa`), FASTQ pareados por individuo, verdad faseada por copia y VCF 4.5 faseado con la verdad [ejecutado: ejemplo `ssr-pcr` de la guía: 20 individuos, 2 kb, 30× con PCR y tartamudeo en 1,7 s y 17 MB].
- Para SNP: matriz generada con la densidad y el espectro que se quiera; **indels pequeños** también [ejecutado: §3.7].
- Para SSR: microsatélites detectados o declarados, alelos por deslizamiento con frecuencias efectivas publicadas, VCF multialélico con `RUC/RUS/RUL/RB`, **tartamudeo** de polimerasa por lectura y deslizamiento heredado por familia de PCR, y PCR con duplicados [ejecutado: ejemplo `ssr-pcr`; documento: calibración del tartamudeo en `design/calibracion-tartamudeo-0.1.md`]. Esto es lo que un llamador de SSR (HipSTR, GangSTR, ExpansionHunter…) necesita para ser puesto a prueba de verdad: no solo el alelo, sino el ruido que lo esconde.
- Endogamia `F` por locus, varias poblaciones, reproducibilidad bit a bit por semilla, manifiestos con lo realizado (fracción de duplicados, tartamudeos aplicados, cobertura).
- Escala: 200 individuos × 1000 SNV × 1 Mb cuestan 2 min y 0,86 GB sin lecturas [ejecutado]; con 1000 individuos serían del orden de **10 min y 4–5 GB** [extrapolación lineal]. Las lecturas se añaden según §3.2.

### Qué falta o bloquea

- **Sin BAM/CRAM** (DTF-055): el usuario tiene que alinear (BWA, minimap2). No es grave para probar llamadores, que parten de FASTQ o BAM, pero la verdad no incluye la posición de origen de cada lectura [documento: DTPD-108, procedencia agregada]: no se puede evaluar el alineador, solo el llamador.
- **Solo Illumina pareado ≤ 150 pb** con un único perfil de calidad sintético (Q36→Q28 por tramos de ciclo, no calibrado con datos reales) [documento: DTPD-106]. Nada de lecturas largas (DTF-001, DTF-049).
- **Un SNV no puede caer dentro de un microsatélite** (el tracto se retira del catálogo o rechaza la fila) [documento: DTF-066, parcialmente absorbido por la entrega 3 del plan de *indels*]. Un llamador de SSR no verá el caso «SNP dentro del tracto».
- **Un evento técnico por ejecución** (DTF-050): una sola cobertura, una sola preparación de biblioteca para todos. Dos profundidades exigen dos ejecuciones con la misma semilla (la verdad es idéntica, comprobado por la guía).
- Referencia simulada casi sin microsatélites (§3.4).
- Los alelos de SSR salen de una genealogía en estrella desde la referencia, sin estructura entre alelos [documento: guía, «Limitaciones»].
- Nombres de lectura propios (`@GPS:evento:LIB_…:TP_…`), no de instrumento Illumina: algún llamador que parsee nombres puede quejarse [supuesto].

### Pros y contras frente a herramientas establecidas

- Frente a **ART/wgsim/InSilicoSeq** (solo simulan lecturas a partir de un FASTA dado): aquí la verdad genotípica, el VCF faseado y las lecturas salen del mismo estado, con tartamudeo y PCR acoplados a los microsatélites; ART no sabe de SSR. En contra: el modelo de error es sintético y único; ART tiene perfiles empíricos por instrumento.
- Frente a **simuladores de STR específicos** (p. ej. el de HipSTR/`STRsim`): el tartamudeo aquí está calibrado por longitud de motivo con fuentes citadas [documento], y además hay PCR por familias, que esos simuladores no tienen.

### Veredicto

**Apto con límites.** Sirve ya para poner a prueba llamadores de SNP e indels pequeños y de SSR en genomas pequeños con cientos de individuos. Los límites: alinear fuera, un solo perfil de secuenciación, nada de SNP dentro de SSR, y usar FASTA real o tractos declarados.

Cambios mínimos, por beneficio/esfuerzo:

1. Nada bloqueante. Si se quiere comodidad: un ejemplo en `uso-con-agentes/ejemplos/` con referencia real y detección entera, para que no haga falta descubrir el límite de la referencia simulada.
2. Permitir un SNV dentro de un tracto como alelo compuesto (ya previsto, DTF-066).
3. Aplicar la mejora del coste cuadrático (§3.1) si se quieren miles de SNV por copia en genomas de 1 Mb (densidades de 1 SNV cada 100 pb).

---

## 5. Caso 2 — Muchos individuos, genoma grande (100–3000 Mb)

### Qué ofrece hoy

- Nada impide **cargar** un genoma grande: la referencia se guarda entera en memoria y su longitud no encarece el resto [ejecutado: 1 → 10 Mb → 50 Mb, §3.1]. El proyecto ha trabajado con 78 Mb reales [documento].
- La densidad de microsatélites detectados en un genoma real es alta (56 736 en 78 Mb) y el catálogo entero se publica [documento].

### Qué falta o bloquea

El problema no es el genoma, es la **cantidad de variantes por individuo**:

- Con el coste cuadrático de §3.1, 100 000 SNV (densidad de 1 por kb sobre 100 Mb) suponen ~27 500 SNP alternativos por copia; respecto de la ejecución de 10 000 SNV (2750 por copia, 13–21 min para 20 individuos) el factor es 100: **del orden de un día para 20 individuos** [extrapolación]; 1000 Mb a la misma densidad, cien veces más. Para 3000 Mb a densidad humana (3–4 millones de SNV), está fuera de toda cuenta.
- La memoria sigue a loci × individuos: 1,4 GB con 20 × 10 000; 100 000 loci × 100 individuos serían del orden de **70 GB** [extrapolación lineal], por encima de la máquina. Con el catálogo entero de microsatélites de un genoma real, el proyecto midió 11 GB para 100 × 16 000 [documento].
- La **verdad** publicada crece con loci × individuos: 0,56 kB por genotipo. 100 000 loci × 100 individuos → 5,6 GB solo de registros de genotipo [extrapolación]; a escala humana, terabytes. Es una decisión de diseño (la verdad lleva todos los casos, incluidos los todo-REF, con su procedencia completa).
- **Monohilo**: no hay paralelismo por individuo ni por secuencia.
- **Sin estimación previa de recursos** en la vía directa: la especificación (REQ-NOF-05 y REQ-NOF-06, §4.9) exige estimar volumen, memoria y tiempo antes de ejecutar y rechazar lo que supere un presupuesto; en el código no hay tal estimación en la vía directa [código: `grep -i estimat src/execution.rs src/application.rs` no devuelve nada]. F5 sí acota recursos antes de sortear. **Es una discrepancia entre documento normativo y código** que conviene anotar: la especificación lo reserva a F9, pero el requisito está escrito en presente.
- Las lecturas: a 30× sobre 100 Mb y 100 individuos son 300 Gb de bases; con el caudal medido en §3.2 (1,1 Mb/s, monohilo), **unos tres días** [extrapolación]; a 1000 Mb, un mes. Aquí el paralelismo por individuo (F9.3) sería la mejora decisiva, porque el generador de lecturas en sí ya es de memoria constante.

### Pros y contras frente a herramientas establecidas

- Para genomas grandes la combinación habitual es **msprime o SLiM** (genotipos con LD, millones de sitios en minutos, salida VCF) más **ART o un simulador de lecturas por individuo**. Esas herramientas no acoplan microsatélites con tartamudeo ni PCR; este simulador sí. Pero hoy no llega a la escala.

### Veredicto

**No apto hoy** para 100–3000 Mb con densidad realista de variantes. **Apto con límites** hasta ~100 Mb si la pregunta admite pocas variantes (≤ 10 000 SNV, más los SSR detectados) y decenas de individuos, como ya hizo el proyecto con el tomate reducido.

Cambios mínimos, por beneficio/esfuerzo:

1. **Aplicar las variantes a una copia en una sola pasada** (ordenar las modificaciones de la copia una vez y construir la cadena) en vez de `with_snp` una a una. Es un cambio local en `src/segments.rs` y `src/snp_application.rs`; convierte `m²` en `m·log m`. Desbloquea decenas o cientos de miles de variantes por individuo.
2. **No retener la verdad entera en memoria antes de escribirla**: escribir por flujo los registros de genotipo (el escritor F5 ya lo hace por flujo [código: cabecera de `src/f5_artifacts.rs`]). Baja la memoria de loci × individuos a loci.
3. **Paralelizar por individuo** la materialización y las lecturas (reproducible, porque cada individuo tiene subsemilla propia [código: cabecera de `src/repeat_genotypes.rs`]). Es F9.3 en la hoja de ruta.
4. Una verdad **más compacta** (sin procedencia repetida por SNP, o sin registros todo-REF) sería lo siguiente, pero cambia contratos y jueces: más caro.

Con 1 y 2, 100 Mb a 1 SNV/kb y 100 individuos quedan en el rango de la hora y de pocos GB [supuesto]; 3000 Mb sigue siendo otra liga y pediría además 3 y 4.

---

## 6. Caso 3 — Población con LD y haplotipos para probar imputación

Lo que una prueba de imputación necesita: un panel de referencia faseado, un conjunto objetivo con sitios ocultados, LD realista entre sitios cercanos (que es lo que la imputación explota) y la verdad de lo ocultado. Idealmente, varias subpoblaciones emparentadas para medir la caída de exactitud con la distancia genética.

### Qué ofrece hoy

- Solo la **vía F5**, y solo sobre el papel. Está diseñada para dar una población fundadora faseada con LD dentro de bloques, con `r²(d)` por tramos de distancia ajustado a un perfil declarado, frecuencias por sitio y subpoblación, varias subpoblaciones y `F` [código: `src/f5_founders.rs`; documento: DTC-089]. Publicaría los haplotipos de cada bloque y subpoblación en `outputs/f5-haplotypes.tsv` (una cadena `0/1` por fila), la asignación de cada copia en `outputs/f5-founders.tsv`, la verdad por copia en `outputs/truth.jsonl` y la evaluación del LD realizado por bloque y tramo en `outputs/f5-ld-evaluation.tsv` [código: `src/f5_artifacts.rs:183-219`]. **No conseguí ejecutarla a un tamaño útil** (§3.3): el techo de salida la deja en ~35 000 pares individuo × SNP y la búsqueda de haplotipos no completó ningún bloque con más de un puñado de sitios en siete intentos.
- La vía directa **no** sirve: sus loci son independientes [código: `src/initial_genotypes.rs`], de modo que un imputador no tiene nada que explotar.

### Qué falta o bloquea

- **F5 no se deja ejecutar a tamaño útil** (§3.3): techo duro de 2 GiB de salida (~35 000 pares individuo × SNP, «declarado, no resuelto» por el propio plan) y una búsqueda de haplotipos por ascenso de colina estricto con regla de signos sobre todas las parejas que, en mis doce intentos, no completó ningún bloque de más de un puñado de sitios. Además, el formato de los perfiles tiene reglas que solo están en el código (pesos ≤ 1, decimales canónicos, tolerancia exactamente 0,05, `H ≤ 2^S` del bloque más pequeño).
- **F5 no publica VCF ni lecturas.** Confirmado: la configuración general v3 que usa F5 solo tiene `seed`, `ploidy`, referencia y `f5_scenario` [código: `schemas/config-general-v3.schema.json`, propiedades de nivel superior]; el orquestador F5 va de layout a búsqueda, asignación, identidades y publicación de siete TSV más verdad [código: `src/application.rs:7984-8100`]; `src/f5_publication.rs` no menciona VCF ni FASTQ; y la vía general no consume nada de F5 [código: `grep -i f5 src/execution.rs` solo da un comentario]. **La hipótesis §3.5 de la propuesta de coalescente es cierta.** Para dar un VCF a Beagle, IMPUTE5 o Minimac hay que convertir `truth.jsonl` o los TSV fuera del programa (es un guion corto, pero no existe).
- **El LD es nulo entre bloques y los bloques son fijos e iguales en todas las subpoblaciones** [código: `src/f5_founders.rs`, punto 2: sorteo independiente por bloque; `src/f5_layout.rs`: un solo layout]. La caída de LD con la distancia solo existe dentro del bloque (≤ `Lmax`) y se corta a cero en su borde. La propuesta de coalescente lo describe bien (§2.2 de la propuesta) y lo he confirmado contra el código.
- **Solo `H` haplotipos distintos por bloque, copiados enteros**: ningún individuo lleva un haplotipo que no esté en el catálogo. Para un imputador esto es un caso **artificialmente fácil**: dentro del bloque, identificar la fila del catálogo basta para imputar todo lo oculto sin error. Las cifras de exactitud que salgan serán optimistas frente a datos reales.
- **Subpoblaciones sin ancestros comunes**: catálogos independientes por subpoblación. La diferenciación no sale de una historia sino de que cada subpoblación ajusta su catálogo a sus propias frecuencias y `r²`.
- **Sin mapa genético ni perfil de LD incorporado**: el perfil humano de LD se aplazó (DTF-058) porque la fuente da `r²` por centimorgans y el perfil exige pares de bases; el usuario tiene que escribir su propio `ld_profile.tsv` con tramos contiguos desde 1 hasta `Lmax − 1` [código: `src/f5_profile.rs:1032-1044`].
- **Sin lecturas**: la imputación desde secuenciación de baja cobertura (GLIMPSE, STITCH) no se puede probar.
- Trabajo de configuración alto: cinco TSV de perfil con huellas SHA-256 en un metadato, escenario aparte y general v3 con huella del FASTA. La interfaz Marimo tiene un panel para ello [código: `ui/gps_app.py:2423`].

### Pros y contras frente a msprime/SLiM

- **msprime** da en segundos haplotipos con LD de historia (coalescente con recombinación), demografía, mapa genético y VCF faseado; es el patrón de facto para probar imputación y faseado. Este simulador no compite ahí: su valor sería tener **control exacto** de `r²` por tramo y de frecuencias (lo que msprime no da) y, cuando se conecte, lecturas con SSR y PCR en el mismo paquete.
- **SLiM** añade selección y hacia delante; irrelevante para este caso.

### Veredicto

**No apto hoy.** Ni la vía directa (sin LD) ni la vía F5 (sin VCF, con techo de ~35 000 pares individuo × SNP y una búsqueda que no completó bloques realistas en mis intentos) dan hoy un conjunto de datos con el que probar un imputador. Si alguien encuentra un perfil F5 que complete, el resultado sería además un escenario **artificialmente fácil** (catálogo cerrado por bloque, LD nulo entre bloques).

Cambios mínimos, por beneficio/esfuerzo:

1. **Haplotipos fundadores suministrados por la vía directa.** Un fichero de haplotipos faseados por individuo (VCF faseado o TSV) que sustituya el sorteo independiente por locus de la matriz, de forma que todo lo demás —verdad, VCF, lecturas, SSR, PCR— siga igual. Los haplotipos se generan fuera (msprime, con demografía y mapa, en segundos) o se toman de datos reales. Es el cambio con mejor relación beneficio/esfuerzo para este caso, y el único que da LD de historia a corto plazo. **Contradice** la retirada del panel externo (DTC-053/DTC-055): reabrirla es una decisión del responsable, no técnica.
2. **Publicar VCF desde F5.** La proyección VCF (`src/vcf_projection.rs`, `src/vcf_publication.rs`) ya convierte copias con SNP en VCF faseado; la copia fundadora de F5 es «la referencia con los SNP de sus bloques aplicados» [código: `src/f5_artifacts.rs:49-52`]. Pero mientras F5 esté acotada a 2 GiB de salida y su búsqueda se atasque, el VCF sería pequeño y fácil; conviene arreglar antes lo de §3.3 (subir o repensar el techo de salida, que está «declarado, no resuelto», y dar a la búsqueda una regla de aceptación menos estricta o una cuota de signos).
3. **Fundadores recombinantes dentro del modelo de bloques**: cada copia como mosaico de filas del catálogo con puntos de corte sorteados. Diversidad sin historia; aproximado y hay que declararlo.
4. **Coalescente con recombinación** (la propuesta). Es lo correcto para LD con historia propia, pero del tamaño de una fase (ocho entregas); el cambio 1 da el mismo resultado práctico delegando la genealogía en msprime, que la propia propuesta ya elige como juez.

---

## 7. Caso 4 — Población con LD y haplotipos para probar faseado

Hay dos familias de faseadores: **poblacionales** (SHAPEIT, Beagle, Eagle: usan LD entre muchos individuos) y **por lecturas** (WhatsHap, HapCUT2: usan lecturas que cubren dos heterocigotos a la vez). Necesitan distinto del simulador.

### Qué ofrece hoy

- **Verdad de fase en las dos vías**: cada copia haplotípica está en `truth.jsonl` con sus alelos; el VCF lleva `0|1` siempre [ejecutado]. Esto es lo primero que se necesita para medir errores de cambio (*switch error*).
- **Para faseado por lecturas**: la vía directa da heterocigotos faseados y lecturas pareadas con inserto 350 ± 20 pb desde las copias verdaderas [código: `src/wgs_sampling.rs`, que lee de la vista haplotípica faseada]. Falta alinear fuera. La densidad de SNV se elige: con 1 SNV por kb casi ninguna pareja de heterocigotos cae en la misma lectura o inserto, así que para una prueba útil hay que subir la densidad (1 por 100–200 pb), que es donde el coste cuadrático de §3.1 empieza a pesar en genomas de más de 1 Mb.
- **Para faseado poblacional**: solo la vía F5 tiene LD, con los límites del caso 3.

### Qué falta o bloquea

- F5 sin VCF (y sin lecturas): el faseador poblacional no tiene qué leer sin conversión externa.
- Dentro de la vía F5, el faseado poblacional sería artificialmente fácil por las mismas razones del caso 3 (catálogo cerrado por bloque) y **sin dificultad entre bloques**, porque no hay LD que los una: un faseador no puede encadenar la fase de un bloque con el siguiente, ni la verdad lo exige.
- Sin BAM: WhatsHap y HapCUT2 piden BAM; hay que alinear. Y sin procedencia por lectura no se puede separar error de alineamiento de error de faseado.
- Sin lecturas largas (DTF-001/049), que son el caso de uso principal del faseado por lecturas.

### Veredicto

- **Faseado por lecturas: apto con límites** (vía directa, SNV densos, alinear fuera, solo Illumina corto).
- **Faseado poblacional: no apto hoy** (F5 sin VCF, sin ejecución a tamaño útil en mis intentos; y aun así, LD solo intrabloque).

Cambios mínimos: los mismos del caso 3 (haplotipos suministrados por la vía directa primero). Para el faseado por lecturas, una lectura larga sintética (aunque fuera sin modelo de error realista) multiplicaría la utilidad; es DTF-049 y no es pequeño.

---

## 8. Caso 5 — Parentales para poblaciones segregantes (F2, retrocruces, RIL…)

### Qué ofrece hoy

- **Parentales homocigotos y distintos**: con `f_diploid` y `F = 1` cada individuo es homocigoto en todos los loci [ejecutado: 0 heterocigotos en 9490 genotipos], y dos poblaciones con frecuencias distintas dan líneas que difieren en una fracción controlable de loci (429 de 1000 entre el primer individuo de cada población) [ejecutado]. Sirve para «líneas puras» sintéticas con SNV independientes.
- **Parentales con haplotipos**: en F5, `inbreeding_f = 1` hace que la segunda copia repita la fila de la primera en cada bloque [código: `src/f5_founders.rs`, punto 4], de modo que cada parental sería homocigoto para un haplotipo del catálogo por bloque. Sobre el papel da líneas puras con bloques haplotípicos (independientes entre bloques); en la práctica vale lo dicho en §3.3: no conseguí ejecutar F5 a tamaño útil.
- Las líneas pueden secuenciarse (vía directa) y tener microsatélites, lo que sirve para marcadores SSR en mapeo.
- Cambios directos por individuo y fase (`direct_events`) permiten escribir a mano parentales con alelos concretos.

### Qué falta o bloquea

- **No hay cruces.** Ni meiosis, ni recombinación, ni grafos de cruce, ni F2/BC/RIL: las fases F7 (evolución) y F8 (familias) no tienen código [código: búsqueda negativa en `src/`; `ui/gps_app.py:2790-2791` las marca no disponibles]. La especificación los describe con detalle (§4.3.4, §4.3.10, REQ-REC-01 a 09) y las decisiones de mapa y motor meiótico están pendientes (DTPD-111). Todo el cruce debe hacerse **fuera**.
- Los parentales de la vía directa no tienen estructura entre loci (cada locus es independiente), así que una «línea» no lleva bloques heredables; en F5 sí, pero sin VCF.
- **Sin mapa genético**: aun cuando llegue la meiosis, la primera versión será tasa uniforme (REQ-CONF-46).

### Pros y contras frente a herramientas establecidas

- **AlphaSimR, simuPOP, PedigreeSim, MoBPS** hacen cruces, RIL, retrocruces y selección con mapas genéticos, y aceptan fundadores dados. Lo que aquí hay (parentales con SSR, PCR y lecturas) puede alimentarlos si se convierte el VCF; lo que aquí no hay (los cruces) es precisamente lo que ellos hacen mejor.

### Veredicto

**Apto con límites para generar parentales** (homocigotos, distintos, con SNV, indels, SSR y lecturas); **no apto para producir la población segregante**, que hay que hacer con otra herramienta a partir del VCF.

Cambios mínimos, por beneficio/esfuerzo:

1. **Un cruce mínimo**: dos parentales diploides de la misma referencia, meiosis con número de entrecruzamientos Poisson por longitud a tasa uniforme en cM/Mb, posiciones uniformes, sin interferencia (lo que REQ-REC-01/02 ya fijan), descendencia con copias mosaico y procedencia por segmento. La representación por segmentos (`SegmentChain` con un intervalo de referencia por segmento, [código: `src/segments.rs:322-390`]) **ya puede expresar un mosaico** de intervalos de la referencia con distintas modificaciones; lo que falta es la procedencia «de qué copia parental viene cada tramo» y la operación de corte. Con eso, F2 y retrocruce son composiciones (autofecundar la F1; cruzar F1 con parental). Es la versión más corta de F7.1 + F8.2 y no exige mapas ni grafos declarativos.
2. **Haplotipos suministrados por la vía directa** (caso 3, cambio 1): permite parentales con bloques haplotípicos reales o de msprime, con lecturas y SSR, para cruzarlos en herramientas externas mientras no haya cruces propios.
3. Grafos de cruce declarativos, RIL con varias generaciones de autofecundación y MAGIC: después, sobre 1.

---

## 9. Discrepancias entre documentos y código que afectan a estos casos

| Dónde | Qué dice el documento | Qué hace el código | Efecto |
|---|---|---|---|
| Especificación §4.9, REQ-NOF-05/06 | Antes de ejecutar se estima volumen, memoria y tiempo y se rechaza lo que supere un presupuesto | En la vía directa no hay estimación alguna [código: sin coincidencias de `estimat` en `src/execution.rs` ni `src/application.rs`]; F5 sí acota recursos | Un escenario grande se descubre inviable a mitad de ejecución (o lo mata el sistema); la hoja de ruta lo asigna a F9.4, pero el requisito está redactado como vigente |
| Propuesta de coalescente §3.5 | «No he encontrado ningún camino por el que los fundadores F5 lleguen al VCF o a las lecturas» (sin confirmar) | Confirmado: no existe [código: general v3 sin `vcf_output` ni `technical_event`; `src/f5_publication.rs` sin VCF/FASTQ] | Decisión D9 de la propuesta puede darse por informada |
| Propuesta de coalescente §2.1–2.2 | Bloques fijos e iguales en todas las subpoblaciones, copia entera de filas del catálogo, independencia entre bloques, `F` por bloque | Confirmado [código: cabecera de `src/f5_founders.rs`; un solo layout en `src/f5_layout.rs`] | La descripción del modelo actual en la propuesta es fiel |
| Hoja de ruta, F5 («cerrada») y plan F5 §11.5 | F5 cerrada y con una demostración de 100 individuos | La demostración es de 340 SNP (2 sitios por bloque); el techo de salida de 2 GiB deja a 100 individuos con 1000 SNP fuera («declarado, no resuelto») y la búsqueda de haplotipos no completó en esta revisión ningún bloque con más de un puñado de sitios (§3.3) | Una fase cerrada que el usuario no puede ejecutar a tamaño útil |
| Lector de perfiles F5 (`src/f5_profile.rs`) frente a la documentación de usuario | Nada documenta las reglas de formato | Pesos ≤ 1, decimales canónicos más cortos, tolerancia de `r²` exactamente 0,05, `H ≤ 2^S` | Tres de mis doce intentos cayeron solo en formato |
| Interfaz Marimo | Pestaña «Eventos técnicos: no disponible (F3–F5)» | El evento técnico se configura en la pestaña «Salidas» [código: `ui/gps_app.py:2542-2552` y `2792`] | Solo confunde; no bloquea |
| Guía de uso | «escala para genomas grandes (no probada)» | Medida aquí: el límite no es el genoma sino las variantes por individuo (§3.1) | La guía podría decirlo así |
| Punto de reanudación (26/08/2026) | La aplicación de SNP de matriz «no clona el `Individual` completo por cada SNP» | Cierto, pero sigue copiando la lista de modificaciones de la copia por cada SNP [código: `src/segments.rs:636`] | Cuadrático en variantes por copia |

---

## 10. Cómo se ejecutó cada cosa (para reproducirlo)

Directorio de la revisión: `/tmp/claude-1000/-home-ximo-devel-genome-population-simulator/357b250b-7689-4160-b090-2f052d04f187/scratchpad/revision-casos-uso/`.

- Copia del commit: `git -C /home/ximo/devel/genome_population_simulator archive b189264 | tar -x -C src-copy/`.
- Compilación: `CARGO_TARGET_DIR=../target cargo build --release --locked --bin genome-population-simulator` (dentro de `src-copy/`).
- Generadores de configuración: `tools/gen_general.py` (vía directa) y `tools/gen_f5.py` (vía F5); lanzadores `tools/run.sh` y `tools/run_f5.sh`, que ejecutan `validate` y `run` dentro de `( ulimit -v 12582912; /usr/bin/time -v … )`.
- Ejecuciones y sus carpetas (`runs/<nombre>/`): `e1-ssr-pcr` (ejemplo de la guía), `s1-1mb-20`, `sep-a-10mb-1k`, `s3-50mb-20`, `sep-b-1mb-10k`, `s2-10mb-20`, `ind-200`, `reads-10x`, `case1-reads`, `parents-f1`, `indels-1mb`, `ssr-10mb`, y los doce intentos F5 `f5-1mb-100`, `f5-1mb-40`, `f5-1mb-40b`, `f5-1mb-40c`, `f5-1mb-40d`, `f5-e` a `f5-l`. Los registros de tiempo y memoria están en `validate.time` y `run.time` de cada carpeta y en `runs/chain1.log` a `chain16.log`.
- Ninguna ejecución alcanzó el tope de 12 GB ni los 60 min; la más larga fue `sep-b-1mb-10k` (20 min 44 s) y la que más memoria usó, `s2-10mb-20` (1,42 GB).
