# Propuesta de replanteamiento: función 1 — genomas pequeños, muchos individuos

- **Fecha:** 7 de noviembre de 2026.
- **Estado:** propuesta para que el responsable decida. **No es normativa**: no
  modifica la especificación, la hoja de ruta ni las decisiones técnicas, y no
  se ha escrito ni cambiado código. Las decisiones materiales están en la
  sección 9, numeradas, con opciones y una recomendación cada una.
- **Estado revisado:** commit `b3af12b` de la rama `desarrollo` (el último, con
  el plan de microsatélites al azar y su entrega 0), más los cambios a medias
  sin commit del trabajo parado el 07/11/2026 (el plantado de microsatélites al
  azar), que se han leído y no se han tocado.
- **Origen:** la petición del responsable del 07/11/2026 de replantear el
  proyecto «para hacerlo más viable», con una primera función acotada: genomas
  de menos de 1 Mb, muchos individuos, rápido, para generar miles de
  escenarios con los que probar llamadores de variantes.
- **Punto de partida:** la revisión por casos de uso del 05/11/2026
  (`design/revision-casos-uso-0.1.md`), que midió el simulador ejecutándolo.
  Lo que de ella se usa aquí se ha vuelto a comprobar en el código o se cita
  como medida suya.
- **Cómo leer las afirmaciones.** Cada una lleva una de estas marcas:
  - **[ejecutado]**: comprobado lanzando el programa en esta propuesta
    (sección 11 dice cómo);
  - **[ejecutado por la revisión]**: medido por la revisión del 05/11/2026, no
    repetido aquí;
  - **[código]**: comprobado leyendo el código, con fichero y línea;
  - **[documento]**: lo afirma un documento del proyecto y no se ha reproducido;
  - **[supuesto]** o **[extrapolación]**: lo que no se ha comprobado.

---

## 1. Lo esencial en una página

**Lo que pide la función 1 existe hoy en un 70 %, pero envuelto en un programa
que no es rápido y que cuesta mucho cambiar.** De las nueve capacidades
pedidas, siete están hechas y funcionan (genoma al azar; SNP e *indels* al azar
con frecuencias poblacionales; microsatélites detectados, con alelos por
deslizamiento; variación al azar sobre un FASTA suministrado; variantes escritas
a mano; tartamudeo de microsatélites con y sin PCR; endogamia por locus). Una
está a medias (microsatélites plantados al azar en un genoma simulado: la
función pura está escrita y sin conectar). Dos **no existen**: los cambios
estructurales por individuo (ni una línea de código, solo requisitos) y la
rapidez (el tiempo crece con el cuadrado del número de variantes por copia, el
programa usa un solo núcleo y genera 1,1 millones de bases de lectura por
segundo).

**La recomendación es reescribir el esqueleto y trasplantar la ciencia.** No
podar el programa actual. Las razones, con cifras en la sección 7:

- De las 148 000 líneas de `src/`, **el 27 % es la vía de fundadores con LD
  (F5)**, que la función 1 no usa; **el 17 % son jueces que releen lo
  publicado**; **el 19 % es infraestructura** de contratos (configuración
  efectiva, manifiestos, identidades, catálogos de azar, publicación atómica)
  que existe para sostener esos jueces. Lo que un probador de llamadores
  necesita —la verdad, el VCF, el FASTQ y los modelos biológicos y técnicos—
  son unas 25 000 líneas, y esas sí se salvan casi enteras.
- La lentitud no es un defecto local: nace de la representación central (cada
  copia es una cadena inmutable de segmentos con la procedencia de cada
  cambio, y cada cambio se aplica copiando la lista) y de que la verdad lleva
  esa procedencia entera (560 bytes por genotipo). Cambiarla obliga a cambiar
  los jueces que la rederivan, es decir, a reescribir igualmente.
- Cada cambio pequeño paga hoy un peaje de contratos: la última entrega de
  *indels* en la matriz necesitó un plan de 2260 líneas y seis entregas; el
  plantado de microsatélites al azar, 1081 líneas de plan para una función de
  700. Ese peaje es lo que hace el proyecto «poco viable», y podar no lo quita.

**Las cifras de rapidez que se proponen** (sección 6): el escenario tipo de la
función 1 —1 Mb, 100 individuos diploides, 5000 SNP, 500 *indels*, unos 700
microsatélites, 30× de lecturas pareadas— tarda hoy, extrapolando las medidas
(una de ellas hecha para esta propuesta: 1 Mb, 50 individuos, 3300 variantes,
sin lecturas, 2 min 34 s y 796 MB), **alrededor de una hora y unos 2,7 GB**; el
objetivo es **menos de 3 minutos en un núcleo y menos de 30 segundos con 8**,
con menos de 500 MB de memoria. Un
escenario pequeño para lotes (100 kb, 50 individuos, 30×) debe costar menos de
10 segundos, de modo que mil escenarios salgan en un cuarto de hora en esta
máquina. El suelo físico es comprimir el FASTQ: el objetivo está a un factor
de dos de ese suelo, no es una cifra optimista.

**Las entregas** (sección 8): ocho, pequeñas, y la primera ya es útil: un lote
de individuos con SNP e *indels*, verdad en VCF faseado, FASTQ pareado, lote
por semillas y paralelo por individuo. Después microsatélites y tartamudeo sin
PCR; PCR; variantes suministradas (incluido un VCF de entrada); lotes por
tabla; cambios estructurales por individuo; SNV privados y realismo técnico
opcional; cierre con documentación y banco de medidas.

**Las decisiones que más cambian el trabajo** (sección 9): si la verdad pasa a
ser el propio VCF faseado (recomendado: sí); qué significa «SNV» frente a «SNP»
en la petición; qué clases de cambio estructural entran primero; si la interfaz
Marimo sale de la función 1 (recomendado: sí); y qué parte del aparato de
verificación se conserva (recomendado: una puerta externa con `bcftools` que
cierre el círculo referencia → VCF → haplotipo → lecturas, y poco más).

---

## 2. Qué pide el responsable, y cómo se entiende aquí

Las palabras literales del responsable, con la lectura que hace esta propuesta.
Donde la lectura no es segura, es una decisión abierta (sección 9).

| Petición | Cómo se entiende | Decisión abierta |
|---|---|---|
| «genomas pequeños <1 Mb, muchos individuos» | Una o pocas secuencias que suman menos de 1 Mb; de decenas a miles de individuos diploides (ploidía configurable se conserva porque es barata) | — |
| «generar genomas, snps, indels, ssr y snv al azar» | Referencia simulada; SNP e *indels* compartidos con frecuencias poblacionales; microsatélites plantados en la referencia y variables entre individuos; **SNV**: aquí se lee como variantes de una sola base **privadas de un individuo** (no compartidas, sin frecuencia poblacional), que es lo único que distingue la palabra de «SNP» | D3 |
| «añadir variaciones al azar en un genoma suministrado» | Lo mismo sobre un FASTA que aporta el usuario | — |
| «añadir variaciones suministradas por el usuario» | Variantes escritas por el usuario: una lista de sitios con frecuencias, o genotipos por individuo (un VCF), o cambios concretos por individuo | D4 |
| «ssr con deslizamiento por PCR y sin PCR» | El tartamudeo en las lecturas con biblioteca amplificada y sin amplificar, como hoy | — |
| «endogamia» | Un coeficiente F que reduce heterocigotos; hoy por locus e independiente | D5 |
| «cambios estructurales en individuos» | Deleciones e inserciones grandes, duplicaciones, inversiones (y translocaciones) propias de un individuo, con su verdad en el VCF | D6 |
| «debe de ser rápido» | Objetivos medibles en la sección 6 | D7 |
| «miles de situaciones con variantes distintas para testear snpcallers» | Un lote de escenarios que barre parámetros y semillas, en paralelo, con un manifiesto de lote | D8 |
| «genomas grandes, LD, poblaciones, etc. […] para otras funcionalidades» | Se apartan sin borrarlas: sección 10 | D1, D13 |

Una lectura que no está en la petición y que la propuesta hace explícita: el
usuario de la función 1 es alguien que **prueba llamadores**. Lo que necesita
de cada escenario es (1) una referencia, (2) la verdad en una forma que las
herramientas de comparación lean directamente (un VCF faseado por individuo, que
es lo que consumen `hap.py`, `rtg vcfeval` o un guion propio), (3) lecturas, y
(4) saber con qué parámetros se hizo. No necesita la procedencia de cada SNP de
cada copia, ni un manifiesto con la huella de cada fichero, ni que el programa
releea lo que acaba de escribir para juzgarlo.

---

## 3. Inventario: lo que existe hoy frente a cada capacidad pedida

Tamaños contados el 07/11/2026 con `wc -l` sobre el commit `b3af12b` más el
fichero nuevo sin commit [ejecutado]: 148 375 líneas en 77 módulos de `src/`;
148 312 líneas en 170 ficheros de `tests/` con 2393 pruebas; 9137 líneas de
Python en `ui/` con 202 pruebas; 48 349 líneas de documentos en `design/`, con
898 identificadores de requisito, 108 decisiones técnicas, 76 ampliaciones
aplazadas y 67 deudas registradas. 260 commits entre el 05/08 y el 07/11/2026.

### 3.1. Tabla resumen

| Capacidad pedida | ¿Existe? | Dónde (fichero y qué hace) | Estado | ¿Reutilizable? |
|---|---|---|---|---|
| Genoma al azar | **Sí** | `src/reference_generation.rs:81` (`generate_reference_with_regions`, genera cada secuencia por composición de bases y respeta regiones con secuencia exacta) | Funciona [ejecutado por la revisión: todas sus series]; 405 líneas, función pura | **Sí, tal cual** |
| SNP al azar (compartidos, con frecuencias) | **Sí** | `src/population_snvs.rs`, el generador de la matriz: número exacto o Poisson, posiciones uniformes o por regiones, perfil de sustituciones, frecuencias uniformes, por tramos o con el espectro humano aproximado | Funciona [ejecutado por la revisión y aquí, sección 6.2]; 7872 líneas que mezclan generador y juez | **El generador sí** (unas 2000–3000 líneas), separándolo del juez |
| *Indels* al azar (compartidos) | **Sí** | La misma matriz, sección `indels` (1–49 pb, longitud geométrica, fracción de inserciones) [código: `$defs.population_snvs_generate_indels` del esquema v4] | Funciona [ejecutado por la revisión: 199 de 200 publicados; aquí 300 de 300 pedidos entraron en la verdad, sección 6.2] | **Sí**, con el generador |
| *Indels* al azar **privados de un individuo** | **A medias** | `src/indel_application.rs:226` (`apply_random_indels`, sorteo Poisson por copia) existe, pero **ninguna configuración llega a él** [código: no hay ningún uso desde `src/application.rs` ni `src/execution.rs`] | Código muerto desde el punto de vista del usuario | El modelo (enumerar oportunidades, sortear) es trivial de rehacer |
| SSR al azar | **A medias** | Detección sobre la referencia final: `src/repeat_detection.rs:1183` (`detect_repeat_candidates`, copiado de `pop_var_caller`, 3263 líneas); alelos por deslizamiento: `src/repeat_slippage.rs` (1226); sorteo por copia: `src/repeat_genotypes.rs` (849); plantado de tractos **declarados** en la referencia simulada: `src/execution.rs:3474`; plantado **al azar**: `src/repeat_planting.rs` (701 líneas, **sin commit, sin conectar**, función pura con sus pruebas) | Detección y alelos funcionan [ejecutado por la revisión: 981 loci en 10 Mb simulados, 107 en 1 Mb]; un genoma simulado tiene **un microsatélite cada 10 kb** frente a uno cada 1,4 kb en el tomate, y por eso se paró a plantar | **Sí**: detector, deslizamiento y plantado se trasplantan; el sorteo por copia se rehace (es pequeño) |
| SNV al azar (privados de un individuo) | **No** | No hay generador de cambios de base al azar por individuo alcanzable desde la configuración; `src/snp_application.rs` solo aplica SNP escritos. La hoja de ruta lo tiene como subpaso diferido «variación aleatoria directa» (`design/hoja-de-ruta-0.1.md:611`) | No existe | Nada que reutilizar; es un sorteo de posiciones por copia |
| Variación al azar sobre un FASTA suministrado | **Sí** | Referencia `kind = "supplied"` (lector y comprobador en `src/reference_fasta.rs`, 1631 líneas) más matriz generada; reducción opcional a regiones | Funciona; el proyecto lo usó con el tomate reducido de 78 Mb [documento: plan de detección §11.10] | El lector FASTA se rehace con `noodles-fasta` en pocas líneas; la lógica es la misma que con genoma simulado |
| Variantes suministradas por el usuario | **Sí, con límites** | (a) matriz suministrada como TSV con `contig, position, ref, alt, population_id, alt_af` (`population_snvs.mode = "supplied"`); (b) cambios por individuo y fase, `[[direct_events]]`: SNP, inserción, deleción [código: `$defs.direct_event` del esquema v4]; (c) microsatélites declarados con alelos a mano | Funciona [ejecutado por la revisión: ejemplos de la guía]. **Límites:** el TOML entero se corta a **64 KiB** antes de leerlo [código: `src/application.rs:59-61`], así que caben unos cientos de cambios directos; **no se acepta un VCF** de entrada (aplazado en la ampliación DTF-038); **no se aceptan haplotipos por individuo** (el «panel externo» se retiró, decisiones DTC-053 y DTC-055) | El formato de la matriz sí; el resto se rehace sin el tope |
| Tartamudeo de SSR sin PCR | **Sí** | `src/stutter.rs` (2404 líneas): tasa calibrada por longitud de motivo y por tirada más larga, pasos de −3 a +1 unidades, por molécula | Funciona [ejecutado por la revisión: 76 750 tractos evaluados, 29 tartamudeados en el caso 1 a 30×]; calibración con fuentes en `design/calibracion-tartamudeo-0.1.md` | **Sí**, es la pieza más valiosa del proyecto; depende de los tipos de pareja de lecturas y de locus, que hay que adaptar |
| Tartamudeo de SSR con PCR | **Sí** | `src/pcr_amplification.rs` (1582: familias de duplicados muestreadas hacia atrás, fracción de duplicados declarada e invertida numéricamente, sesgo por composición) y `src/clonal_stutter.rs` (1248: resbalón heredado por linaje dentro de la familia) | Funciona [ejecutado por la revisión: 208 761 parejas duplicadas en 1 791 239 familias] | **Sí**, con la misma adaptación |
| Endogamia | **Sí, por locus** | `src/initial_genotypes.rs` (673): Hardy-Weinberg multinomial para ploidía 1–10 y `f_diploid` con coeficiente F; también sobre microsatélites desde el 25/10/2026 | Funciona [ejecutado por la revisión: con F = 1, cero heterocigotos en 9490 genotipos]. **Límite:** F se aplica locus a locus, sin correlación entre loci ni tramos de homocigosis; todos los individuos tienen la misma F esperada | Las fórmulas, sí (son veinte líneas); el módulo, no hace falta |
| Cambios estructurales por individuo | **No** | La cadena de segmentos de una copia **no tiene orientación ni número de copias** [código: `grep -i 'orientation\|invert\|reverse' src/segments.rs` no devuelve nada]; los hitos F6.1 y F6.2 de la hoja de ruta no tienen código; el plan de F6 es un borrador bloqueado por decisiones sin cerrar (`design/plan-implementacion-f6-0.1.md:6`); la guía de uso y la interfaz lo dicen («no hace variantes estructurales»). La especificación los exige con detalle (duplicaciones, inversiones, translocaciones, requisitos REQ-IND-41 a 49) | No existe. **Matiz:** un cambio directo escrito a mano admite una deleción o inserción **de cualquier longitud** (el esquema no pone máximo y la deuda DT-065 anota que nadie compara con el umbral de 50 pb), así que una deleción de 500 pb en un individuo **quizá** funcione de punta a punta; no se ha probado [supuesto] | Nada que reutilizar |
| Rápido | **No** | Ver sección 6.1 | — | — |

Capacidades que la petición no nombra y que existen y son baratas de conservar:
varias poblaciones con frecuencias propias [ejecutado por la revisión], ploidía
1–10, reproducibilidad bit a bit por semilla, errores de secuenciación con curva
de calidad, quimeras, *index hopping* y contaminación entre individuos
(`src/chimera.rs`, `src/demultiplexing.rs`, `src/biological_contamination.rs`),
FASTQ comprimido por bloques.

### 3.2. Lo que la petición pide y hoy no se alcanza, en una frase cada uno

1. **Cambios estructurales por individuo:** nada escrito. Es la pieza nueva
   más grande de la función 1.
2. **SNV privados por individuo:** nada alcanzable desde la configuración.
   Pequeño.
3. **SSR al azar en genoma simulado:** la función de plantado está escrita y sin
   conectar; el trabajo parado iba por ahí.
4. **Variantes suministradas a escala:** un VCF de entrada no se acepta y los
   cambios a mano caben hasta 64 KiB de TOML.
5. **Rápido:** no.

---

## 4. El resto de las especificaciones, a evaluar

La especificación vigente tiene 898 requisitos repartidos en 25 familias. No
se clasifican uno a uno: se clasifican por grupo, con una línea de motivo. La
clasificación es una propuesta; cerrarla es la decisión D13.

### 4.1. Se queda en la función 1

| Grupo (familia de requisitos) | Motivo en una línea |
|---|---|
| Referencia simulada o suministrada, una o varias secuencias, clasificación cromosoma/*scaffold* (REQ-REF-01 a 07, 19) | Es la entrada de todo escenario |
| Matriz de variantes pequeñas compartidas: SNP e *indels* con frecuencias, generada o suministrada (REQ-IND-60 a 71) | Es «snps e indels al azar» |
| Individuos directos con HWE o F, varias poblaciones, ploidía por secuencia (REQ-DIR-01/02, REQ-IND-01/04/07/08, modelo F de DTC-028) | Es «muchos individuos» y «endogamia» |
| Microsatélites: detección sobre la referencia final, deslizamiento escalonado, alelos por copia, catálogo (REQ-REF-38 a 40, REQ-CONF-56 a 60, 132 a 144, DTC-103 a 108) | Es «ssr al azar» |
| Lecturas Illumina pareadas WGS con errores, PCR y tartamudeo (REQ-WGS, REQ-TEC, REQ-CONF-66, 101 a 103, DTC-081 a 093) | Es «ssr con deslizamiento por PCR y sin PCR» y lo que un llamador lee |
| VCF 4.5 faseado, normalizado, con alelos de repetición multialélicos (REQ-VER-01 a 47, DTC-062 a 066) | Es la verdad que compara un probador de llamadores |
| Reproducibilidad por semilla raíz y subsemillas por ámbito (DTC-037, DTC-038) | Sin ella no hay lotes reproducibles; se conserva simplificada (D12) |
| Cambios estructurales **por individuo** (REQ-IND-41 a 49 en su parte de individuos) | Pedido expresamente; hoy sin código |
| Variación aleatoria directa por individuo (REQ-DIR-02/03, subpaso F6.5.a) | Es «snv e indels al azar» privados |

### 4.2. Se aparta a funcionalidades posteriores

| Grupo | Motivo en una línea | Qué queda reutilizable |
|---|---|---|
| Fundadores con LD por bloques, F5 entera (REQ-EVO-40 a 77, DTC-089, siete TSV, verdad v2) | El responsable lo aparta («LD, poblaciones»); además la revisión no logró ejecutarla a tamaño útil | 39 508 líneas de `src/f5_*.rs` y 36 799 de pruebas, congeladas en un tag |
| Propuesta de fundadores por coalescente (`design/propuesta-fundadores-coalescentes-0.1.md`) | Depende de la anterior y es del tamaño de una fase | El documento |
| Evolución poblacional: generaciones, N, selección, migración, mutación de novo (REQ-EVO, REQ-REP, REQ-SEL, REQ-MIG, REQ-MUT, F7) | Sin código; el responsable lo aparta | Solo especificación |
| Familias, cruces, recombinación, meiosis (REQ-CRU, REQ-REC, F8) | Sin código | Solo especificación; la revisión propuso un cruce mínimo (su §8) |
| Referencias estructurales derivadas y varias referencias de mapeo por ejecución (REQ-REF-08 a 11, conjuntos por referencia, REQ-DAT-06) | Genomas grandes y comparaciones entre referencias; sin código | Solo especificación |
| Reducción de una referencia real a regiones (REQ-REF-… de F1.6, DTC-050/057) | Sirve para genomas grandes, no para <1 Mb | `src/reference_reduction.rs` (760 líneas) |
| Estimación previa de recursos (REQ-NOF-05 a 07) | En la vía directa no existe (discrepancia anotada por la revisión); con escenarios <1 Mb rápidos no hace falta | — |
| Varios eventos técnicos por ejecución, BAM/CRAM, mapeo real, lecturas largas, *single-end* (DTF-050, 055, 049, 057) | Fuera de la primera función; BAM es la ampliación más valiosa después (D9) | — |
| Interfaz Marimo con paridad obligatoria (REQ-UI-01 a 24, DTC-051) | Un probador de llamadores lanza lotes desde la línea de órdenes o con un agente; la paridad cuesta 9137 líneas de Python y una puerta por cada opción nueva | `ui/` entera, congelada (D10) |

### 4.3. Se elimina

| Grupo | Motivo en una línea |
|---|---|
| El contrato de la verdad `truth.jsonl` con procedencia por cambio y por copia (DTC-061, esquemas v1 a v5, validadores por flujo y en memoria) | Pesa 29 veces lo que el VCF con la misma información genotípica [ejecutado: 170 MB frente a 5,8 MB, sección 6.1], se retiene en memoria y es lo que los jueces rederivan; un VCF faseado contiene la misma verdad para un llamador (D2) |
| Manifiestos general y de evento con esquema propio, enlaces, huellas por fichero y jueces que los releen (REQ-MAN-01 a 119, DTC-035, `src/results.rs`, `src/event_manifest.rs`) | 16 000 líneas para garantizar que lo publicado coincide consigo mismo; un `scenario.json` de una pantalla con parámetros, semilla, versión y recuentos realizados basta |
| Identidades derivadas con BLAKE3, catálogo de clases de identificador, versiones del catálogo de subsemillas con vectores congelados (DTC-039, DTC-087, `catalogs/`) | Protegen la estabilidad de identificadores que nadie consume fuera del programa; las semillas por ámbito se conservan sin catálogo normativo |
| Configuración efectiva con esquema propio y juez (`effective-config` v1 a v6) | El `scenario.json` la sustituye |
| Publicación atómica con directorio provisional marcado, estados de artefacto, paquetes fallidos conservados (DTC-045) | Para un lote, un escenario fallido se repite; basta escribir en un directorio temporal y renombrar al final |
| Diagnósticos con catálogo de códigos versionado y esquema JSON (DTC-044, `diagnostics-v1..v4`) | Un error claro en `stderr` con código de salida basta |
| La puerta de cobertura de los jueces, los quince jueces vigilados, la línea base y la deuda DT-001 (`scripts/check-guard-coverage.sh`) | Mide si se disparan comprobaciones de un aparato que se elimina |
| Los validadores independientes con versiones fijadas de `samtools`, `tar`, `sha256sum` y Docker (`scripts/check-independent-validators.sh`, DTC-047) | Protegen la distribución, no la corrección de los datos; `bcftools` se conserva (4.4) |
| Dos autorizaciones de línea de órdenes para matriz vacía y genotipos incompatibles | Casos de borde de contratos que desaparecen |

### 4.4. El aparato de verificación: qué protege de verdad y qué no

Lo que un probador de llamadores necesita que sea correcto son tres cosas: que
**el VCF diga lo que llevan los haplotipos**, que **las lecturas salgan de esos
mismos haplotipos** y que **los microsatélites del VCF tengan las unidades que
tiene la secuencia**. Todo lo demás (que el manifiesto enlace bien, que la
huella coincida, que la configuración efectiva cumpla su esquema) es coherencia
interna del programa consigo mismo.

Lo que hoy protege de verdad esas tres cosas, y cómo se conserva:

| Protección actual | Dónde | Qué protege | Qué la sustituye en la función 1 |
|---|---|---|---|
| El validador de la verdad **reconstruye cada copia** desde `truth.jsonl` y la referencia y compara su huella SHA-256 con la que materializó el productor | `src/truth_validation.rs`, llamado desde `src/truth_projection.rs:334` | Que la verdad y la secuencia de la que salen las lecturas coinciden | **Desaparece por construcción**: la verdad (VCF) y las lecturas salen del **mismo** haplotipo materializado en memoria; y una puerta externa cierra el círculo (abajo) |
| El juez semántico del VCF contra la verdad | `src/vcf_semantic_validation.rs:92` (`validate_vcf_against_truth`) | Que cada registro VCF refleja un caso de la verdad | La puerta externa |
| La puerta externa con `bcftools norm` y `tabix` 1.24 (DTC-066) | Pruebas de `tests/` | Que el VCF es válido y está normalizado | **Se conserva** y se amplía con `bcftools consensus` |
| El juez del FASTQ final | `src/fastq_validation.rs` (1483 líneas) | Formato, recuentos y nombres de las lecturas | Una prueba unitaria: con tasa de error cero, cada lectura es un trozo exacto del haplotipo del que dice venir |
| El juez del catálogo de microsatélites | `src/repeat_catalog_validation.rs` (2141) | Que el catálogo describe tractos que están en el FASTA | Una prueba que cuenta copias del motivo en el haplotipo y las compara con `RUC` |

**La puerta externa propuesta, en una frase:** para cada individuo, aplicar el
VCF de verdad a la referencia con `bcftools consensus --haplotype 1` y `2` y
comparar el resultado, byte a byte, con los FASTA de haplotipo que el simulador
puede escribir opcionalmente y de los que salieron las lecturas. Es
independiente (la escribe otro programa), cubre SNP, *indels*, microsatélites y
cambios estructurales con secuencia explícita de una vez, y cuesta una prueba.
Para los alelos simbólicos de cambios estructurales grandes (sección 9, D6)
`consensus` no basta y hace falta una comprobación propia de longitud y bordes.

**Lo que se conserva de la disciplina de pruebas** (del `CLAUDE.md`, secciones
1 a 5): la regla de que una regresión se verifica fallando contra la variante
defectuosa, la mutación sobre copia, y la revisión adversarial por entrega. Es
la parte del aparato que protege del «defecto recurrente número uno» (pruebas
que no pueden fallar) y no cuesta líneas de código.

---

## 5. «Miles de situaciones»: cómo expresarlo

Lo más sencillo que sirve, en tres piezas:

1. **Una plantilla TOML** del escenario con huecos: `individuals = {{n}}`,
   `snp_count = {{snps}}`, `coverage = {{cov}}`, `inbreeding = {{f}}`…
2. **Una tabla TSV** con una fila por escenario y una columna por hueco, más
   una columna `scenario_id`. La tabla la escribe el usuario como quiera: a
   mano, con una hoja de cálculo o con un guion de diez líneas que barre
   rangos o sortea valores. El simulador no barre nada: **ejecuta filas**.
3. **Una orden `batch`** en el binario: `gps batch plantilla.toml tabla.tsv
   --output lote/ --seed <raíz> --jobs 12`. Para cada fila sustituye los huecos,
   deriva la semilla del escenario de la raíz del lote y del `scenario_id`
   (no del número de fila, para que añadir filas no cambie las anteriores),
   ejecuta el escenario en un proceso de trabajo y escribe el resultado en
   `lote/<scenario_id>/`. Al final deja `lote/batch.tsv`: `scenario_id`,
   semilla, estado, segundos, y la huella del VCF de verdad. Un lote
   interrumpido se reanuda saltando los escenarios con estado `complete`.

Por qué así y no de otra forma:

- **Filas y no rangos en el TOML:** un barrido cartesiano de rangos se queda
  corto en cuanto se quieren combinaciones no rectangulares o sorteadas; la
  tabla admite todo y se ve entera de un vistazo.
- **Semilla por identificador de escenario** y no una semilla por fila escrita
  a mano: reproduce el lote entero desde una raíz, y permite rehacer un solo
  escenario.
- **Procesos y no hilos para el lote:** cada escenario es independiente, los
  procesos aíslan los fallos y la memoria, y el paralelismo dentro de un
  escenario (por individuo) se suma sin conflicto (D7).
- **Sin orquestador externo:** no hace falta Snakemake ni Nextflow para mil
  directorios; si alguien lo quiere, la tabla y la orden por escenario (`gps
  run`) ya lo permiten.

**El disco manda en los lotes con lecturas.** Con el caudal objetivo, mil
escenarios caben en el tiempo de un café; lo que no cabe es el FASTQ si cada
escenario es grande [extrapolación desde las medidas de la revisión: 297 MB de
FASTQ comprimido para 1 Mb × 20 individuos × 30×]:

| Escenario | FASTQ comprimido por escenario | Mil escenarios |
|---|---:|---:|
| 100 kb × 50 individuos × 30× | ~75 MB | ~75 GB |
| 1 Mb × 20 individuos × 30× | ~300 MB | ~300 GB |
| 1 Mb × 100 individuos × 30× | ~1,5 GB | ~1,5 TB |

De ahí dos opciones de la orden `batch` que conviene prever desde el principio:
`--no-reads` (solo verdad y VCF; mil escenarios de 1 Mb × 100 ocupan unos pocos
GB) y `--after <orden>`: ejecutar una orden del usuario al terminar cada
escenario (por ejemplo, lanzar el llamador y borrar el FASTQ), que es como se
prueba un llamador sobre miles de escenarios sin un disco de varios terabytes.

---

## 6. «Rápido», en cifras

### 6.1. Dónde está hoy el tiempo

Lo medido por la revisión del 05/11/2026 sobre el commit `b189264`, un binario
optimizado y esta misma máquina [ejecutado por la revisión]:

| Escenario (1 Mb, diploides, matriz generada) | Tiempo | Memoria |
|---|---:|---:|
| 20 individuos, 1000 SNV, verdad y VCF | 15 s | 157 MB |
| 20 individuos, 10 000 SNV, verdad y VCF | 20 min 44 s | 1,4 GB |
| 200 individuos, 1000 SNV, verdad y VCF | 2 min 5 s | 858 MB |
| 5 individuos, 1000 SNV, lecturas a 10× sin PCR | 46 s (3600 parejas/s, 1,1 Mb/s) | 103 MB |
| 20 individuos, 1000 SNV, 107 microsatélites, 30× con PCR y tartamudeo | 14 min 21 s | 364 MB |

Y una medida propia, hecha para esta propuesta sobre el commit `b3af12b`, a la
densidad de variantes de la función 1 (sección 11 dice cómo) [ejecutado]:

| Escenario | `validate` | `run` | Memoria máxima | Salida |
|---|---:|---:|---:|---:|
| 1 Mb, 50 individuos, 3000 SNP + 300 *indels*, verdad y VCF, sin lecturas | 35 s | **2 min 34 s** | **796 MB** | 190 MB: `truth.jsonl` 170 MB, `truth.vcf` 5,8 MB |

Lo que dice esa medida: salieron los 3296 registros esperados en el VCF (3000
SNP y 300 *indels*, menos los que quedaron todo-REF), con una media de 834 SNP
alternativos por copia; la verdad ocupa **29 veces** lo que el VCF que contiene
la misma información genotípica; y la memoria, 16 MB por individuo con 3300
loci, sigue a loci × individuos (a 1000 individuos con 10 000 loci serían unos
48 GB [extrapolación lineal], más que la máquina). El coste por individuo fue
de 3,1 s, 4 veces el de la serie de 1000 SNV de la revisión (0,75 s), con 3
veces más SNP por copia: el crecimiento es más que lineal y menos que
cuadrático a esta escala, porque parte del tiempo es fijo (generar y releer la
referencia, los jueces).

Las tres causas, comprobadas en el código:

1. **Cuadrático en variantes por copia.** Cada SNP que se aplica a una copia
   copia entera la lista de cambios de esa copia y la recorre tres veces
   [código: `src/segments.rs:609-660`, función `with_snp`, en especial la línea
   636, `segment.modifications().to_vec()`]. La causa última es la
   representación: una cadena **inmutable** de segmentos compartida con `Arc`,
   en la que cada cambio produce una cadena nueva, para que cada evento tenga
   procedencia y para que un fallo a medias no deje nada aplicado. Con `m`
   variantes alternativas por copia el coste es `m²`; con 5000 SNP a
   frecuencia media 0,27, `m ≈ 1375` por copia.
2. **Todo se hace dos veces y se retiene.** `validate` materializa los
   individuos enteros como comprobación y los descarta; `run` los vuelve a
   crear [código: la validación previa llama a
   `materialize_initial_individuals` en `src/execution.rs:2586`, y la cabecera
   de `src/initial_individual_materialization.rs` dice que esa materialización
   «se usa únicamente como comprobación temporal y se libera inmediatamente»;
   medido aquí: 35 s de `validate` para 50 individuos]. La verdad se construye entera
   en memoria antes de escribirse (la memoria sigue a loci × individuos). El
   genoma se carga tres veces por ejecución [código: comentario en
   `src/execution.rs:268-279`].
3. **Un núcleo, y una lectura cada vez desde la cadena de segmentos.** No hay
   `rayon` ni hilos [código: `Cargo.toml`]. Cada lectura materializa su
   intervalo recorriendo **todas** las piezas vigentes de la copia desde el
   principio [código: `src/materialization.rs:147-190`, bucle `for piece in
   copy.segments().current_modifications()` sin búsqueda binaria], de ahí
   3600 parejas por segundo. Un haplotipo de 1 Mb materializado de una vez son
   1 MB; cortar lecturas de él es copiar 300 bytes.

### 6.2. Objetivos propuestos

Tres escenarios de referencia, que serían además el banco de medidas del
repositorio. Todos diploides, lecturas pareadas de 2 × 150 pb con inserto
350 ± 20 pb, sin PCR salvo que se diga.

| Escenario | Qué es | Hoy (extrapolación) | Objetivo, 1 núcleo | Objetivo, 8 núcleos | Memoria objetivo |
|---|---|---:|---:|---:|---:|
| **R0 — pequeño, para lotes** | 100 kb, 50 individuos, 500 SNP + 50 *indels* + ~70 SSR, 30× con PCR y tartamudeo | ~3 min | **≤ 10 s** | ≤ 3 s | ≤ 100 MB |
| **R1 — tipo** | 1 Mb, 100 individuos, 5000 SNP + 500 *indels* + ~700 SSR plantados, 30× | ~1 h (14 min genotipos + 45 min lecturas), ~2,7 GB | **≤ 3 min** | **≤ 30 s** | ≤ 500 MB |
| **R2 — muchos individuos** | 1 Mb, 1000 individuos, 10 000 variantes, verdad y VCF, sin lecturas | ~9 h y ~48 GB (no cabe en la máquina) | **≤ 1 min** | ≤ 15 s | ≤ 1 GB |

Las extrapolaciones de «hoy» parten de la medida propia de 6.1 (3,1 s y 16 MB
por individuo con 834 SNP alternativos por copia) aplicando el factor
cuadrático en SNP por copia (2,7 para R1, 11 para R2), la linealidad en
individuos y en bases de lectura (1,1 Mb/s), y la memoria lineal en loci ×
individuos; la de R2 es la menos fiable (nadie ha ejecutado 1000 individuos) y
la de R1 no incluye los microsatélites, que la revisión midió como un coste
añadido moderado (14 min a 30× con PCR para 20 individuos y 107 loci).

**Por qué estas cifras y no otras.** El suelo físico de R1 es escribir unos
6,6 GB de texto FASTQ (3 Gb de bases, más calidades y cabeceras) comprimidos a
nivel 6: a 40–60 MB/s por núcleo son **unos 2 minutos en un núcleo**; todo lo
demás (sortear 2 × 10⁷ posiciones de lectura, copiar 300 bytes cada una,
aplicar errores) es más barato. El objetivo de 3 minutos está, pues, a un
factor de 1,5 del suelo, y el de 8 núcleos supone que la compresión se reparte
por individuo. La parte genotípica (R2) es, con la representación propuesta,
`individuos × variantes` operaciones de unas decenas de nanosegundos: 10⁷ en
menos de un segundo; el minuto deja margen para escribir el VCF de 1000
muestras × 10 000 sitios (unos 40 MB de texto).

Los objetivos de complejidad, que son los que de verdad protegen el futuro:

- parte genotípica: **lineal** en individuos × variantes;
- lecturas: **lineal** en bases emitidas, y **constante** en memoria por
  trabajador (un haplotipo materializado por copia, no por lectura);
- lote: **lineal** en escenarios, con `jobs` escenarios a la vez;
- nada que dependa del cuadrado de nada, y ninguna estructura que crezca con
  individuos × variantes en memoria (la verdad se escribe por flujo).

### 6.3. Cómo se medirán

- Un guion `benchmarks/run.sh` que genera y ejecuta R0, R1 y R2 con semilla
  fija dentro de `( ulimit -v …; /usr/bin/time -v … )` y anota tiempo de pared,
  tiempo de usuario, memoria máxima y bytes de salida en
  `benchmarks/medidas.tsv`, una fila por commit y escenario. Se ejecuta a mano
  al cerrar cada entrega; la fila se adjunta al commit.
- Una prueba de integración continua sobre **R0 reducido** (10 individuos, 5×)
  con un umbral holgado (el doble del objetivo escalado), que falla si una
  entrega vuelve a meter un coste cuadrático. No mide rendimiento fino: caza
  regresiones de orden de magnitud, que es lo que ha ocurrido.
- La regla de la hoja de ruta («medir pronto, optimizar con evidencia») se
  conserva; lo que cambia es que ahora hay cifras objetivo escritas antes de
  implementar, que es lo que faltó.

---

## 7. Estrategia: podar y rehacer piezas, o reescribir

### 7.1. Qué pesa cada cosa

Reparto de las 148 375 líneas de `src/` por grupos [ejecutado: `wc -l` por
módulo, agrupado a mano; `src/repeat_planting.rs` sin commit incluido en B]:

| Grupo | Líneas | % | Módulos principales |
|---|---:|---:|---|
| A. Núcleo biológico: referencia, copias por segmentos, aplicación de SNP e *indels*, genotipos iniciales, materialización | 9 754 | 6,6 | `segments`, `haplotype`, `materialization`, `snp_application`, `indel_application`, `small_event_composition`, `initial_genotypes`, `initial_individual_*`, `reference_generation`, `reference_fasta`, `coordinates`, `reference` |
| B. Microsatélites: detección, deslizamiento, genotipos, inserción y plantado de tractos, juez del catálogo | 9 712 | 6,5 | `repeat_detection`, `repeat_slippage`, `repeat_genotypes`, `tandem_repeat`, `reference_tract_insertion`, `repeat_planting`, `repeat_catalog_validation` |
| C. Matriz poblacional: generador y juez | 7 872 | 5,3 | `population_snvs` |
| D. Lecturas y artefactos técnicos: muestreo WGS, errores y calidad, quimeras, demultiplexado, contaminación, PCR, tartamudeo, FASTQ, perfil técnico | 12 502 | 8,4 | `wgs_sampling`, `error_quality`, `pcr_amplification`, `stutter`, `clonal_stutter`, `fastq_output`, `technical_profile`, … |
| E. Verdad y VCF: proyección, esquema, contrato, agrupación, publicación | 12 834 | 8,6 | `truth_projection`, `truth_schema`, `vcf_*` |
| F. Jueces y oráculos que releen lo publicado | 25 734 | 17,3 | `results` (12 890), `truth_validation`, `vcf_semantic_validation`, `event_manifest`, `fastq_validation`, `integrity`, `guard_trace` |
| G. Infraestructura: configuración y su resolución, orquestación, adaptadores, identidades, azar con catálogos, decimal exacto, diagnósticos, publicación atómica | 27 907 | 18,8 | `application` (8228), `execution` (7288), `randomness` (3904), `adapters` (3038), `identity`, `configuration`, `diagnostics`, `publication`, `exact_decimal` |
| H. Fundadores con LD (F5) | 39 508 | 26,6 | `f5_*` (trece módulos; `f5_oracle` solo, 8563) |
| I. Reducción de referencia | 2 552 | 1,7 | `reference_reduction`, `reference_reduction_io` |

Lo que un probador de llamadores usa de verdad son A, B, C, D y parte de E:
unas 52 000 líneas, de las que la mitad es ciencia reutilizable (modelos) y la
otra mitad es contrato (tipos de procedencia, identidades, jueces embebidos).
El 65 % restante (F, G, H, I) o no es de la función 1 o existe para sostener
contratos que la función 1 no necesita.

El acoplamiento es la otra mitad del coste: la vía F5 aparece 259 veces en el
resolvedor de configuración (`src/application.rs`), 20 en `src/configuration.rs`,
9 en `src/main.rs` y 406 en el cuaderno Marimo [ejecutado: `grep -c`]. Podar
F5 no es borrar trece ficheros: es tocar el resolvedor, el binario, los
esquemas, la interfaz y 36 799 líneas de pruebas.

### 7.2. Las dos opciones, con su riesgo

**Opción A — podar y rehacer piezas sobre el código actual.** Quitar F5, la
reducción, los jueces y los manifiestos; arreglar el coste cuadrático en
`segments.rs`; paralelizar por individuo; escribir la verdad por flujo; añadir
lo que falta (estructurales, SNV privados, plantado, VCF de entrada, lote).

- A favor: se conserva todo lo probado, incluidas las 2393 pruebas, los
  contratos conocidos y la interfaz; cada paso es un diff revisable.
- En contra, con evidencia:
  - **La velocidad exige cambiar la representación central**, no un bucle. La
    cadena de segmentos inmutable con procedencia por evento es la causa del
    cuadrático y de los 560 bytes por genotipo; y esa representación la
    rederivan los jueces (el validador de la verdad «replica el historial
    insertando cada cambio en su sitio y compara», `schemas/truth-v4.md`; la
    proyección VCF «reconstruye los alelos finales desde sus piezas vigentes»,
    cabecera de `src/vcf_projection.rs`). Cambiarla es cambiar la verdad, su
    esquema, los jueces y las pruebas de los jueces: lo mismo que reescribir,
    pero arrastrando el resto.
  - **Quitar los jueces no quita el peaje**: cada módulo lleva embebido su
    contrato (constructoras de rechazo con `#[track_caller]`, procedencias,
    identidades tipadas, subsemillas de catálogo). Un módulo «podado» sigue
    teniendo el 50 % de líneas que no hacen ciencia.
  - **El historial lo demuestra.** Los planes de las últimas tres entregas
    (indels poblacionales, detección, plantado) suman 7414 líneas de plan para
    unas pocas miles de código útil; el registro de deudas tiene 67 entradas,
    y la mayoría son defectos **de los jueces**, no de la biología (DT-019 a
    DT-057: «sin VCF nadie juzga…», «el juez no ata…», «el juez acepta…»).
    Mantener ese aparato con la mitad de piezas no lo hace más barato por
    cambio.
  - Riesgo principal: **acabar con un programa a medias entre dos diseños**,
    que es exactamente lo que pasó en F1 (reimplementada tras una auditoría,
    `design/plan-reimplementacion-f1-0.2.md`).

**Opción B — reescribir el esqueleto y trasplantar la ciencia** (la
recomendada).

- Un **crate nuevo** (en el mismo repositorio, D11) con un modelo de datos
  simple: la referencia como bytes; cada copia haplotípica como una **lista
  ordenada de variantes** (posición, clase, alelo) más, cuando se piden
  lecturas, su **secuencia materializada** de una vez (1 MB por copia de 1 Mb);
  la verdad es el VCF faseado; la configuración, un TOML pequeño; la salida,
  un directorio con `reference.fa`, `truth.vcf.gz`, `reads/`, `scenario.json`
  y, opcionalmente, `haplotypes/`.
- **Se trasplantan** con adaptación mínima (cambiar los tipos de entrada y
  salida, conservar el algoritmo y sus pruebas unitarias): el generador de
  referencia (405 líneas), el detector de microsatélites (3263, ya copiado de
  otro proyecto), el deslizamiento (1226), el plantado (701), el tartamudeo de
  base y clonal y la PCR (5234), el modelo de errores y calidad y el perfil
  técnico (1780), quimeras, demultiplexado y contaminación (1851, opcional), la
  escritura FASTQ comprimida (parte de 1224), el generador de la matriz con
  sus perfiles de frecuencias (unas 2500 de 7872), la normalización de alelos
  para VCF (parte de `vcf_representation`, 471), el muestreador Poisson y las
  primitivas de azar con ChaCha12 (parte de `randomness`, 3904), y el decimal
  exacto si hace falta (550). **Unas 20 000–25 000 líneas reutilizadas**, con
  sus pruebas unitarias dentro.
- **Se escribe nuevo**: el modelo de copias, la aplicación de variantes en una
  pasada, los genotipos iniciales (HWE/F, veinte líneas de fórmulas), el
  escritor VCF (con `noodles-vcf`, que ya es dependencia), el muestreo de
  lecturas sobre bytes, el orquestador, la configuración, el lote, el
  paralelismo con `rayon`, los cambios estructurales y los SNV privados.
  Estimación: **8000–12 000 líneas** nuevas en total, de las que la primera
  entrega útil son unas 3000–4000.
- A favor: la velocidad sale del diseño, no de parches; cada entrega es
  pequeña porque no hay contratos que mantener; el código resultante lo puede
  leer entero una persona.
- En contra y riesgo:
  - **Se pierden lecciones enterradas en los jueces y en el registro de
    deudas** (por ejemplo: la deleción que come la última base; el SNV que cae
    dentro de un tracto; una inserción justo antes del ancla de una deleción
    sale fundida en el VCF, DT-066; dos microsatélites pegados, DT-067).
    Mitigación: antes de la entrega 1, extraer del registro de deudas y de los
    planes una **lista de casos límite** (una página) y convertirla en pruebas
    del crate nuevo; la puerta externa con `bcftools consensus` caza de golpe
    la mayoría de los errores de representación.
  - **Se pierde la interfaz Marimo** mientras no se rehaga (D10).
  - **Se pierden las garantías de publicación atómica, identidades estables y
    diagnósticos con código**; para un lote de escenarios no hacen falta.
  - Riesgo de **reescritura que no termina**: se mitiga con la entrega 1
    acotada a cuatro semanas de trabajo de agente y una medida de R1 como
    criterio de salida; si la entrega 1 no alcanza el objetivo de 6.2 con un
    factor 3 de margen, se para y se reconsidera.

### 7.3. Qué hacer con los formatos ya publicados

El proyecto está en alfa (`version-alfa-formatos-retocables`: los esquemas se
retocan en su versión, no se publica nada). La propuesta:

- **Los formatos de la función 1 son nuevos y no heredan versión**: un TOML
  general «v1 de la función 1» (pequeño), `truth.vcf.gz` como verdad,
  `scenario.json` como registro de lo hecho. Sin esquema JSON hasta que haya un
  consumidor que lo pida.
- **Los formatos antiguos no se migran ni se mantienen**: quedan en el tag del
  código viejo (D11) con sus esquemas y documentos. Un usuario de la vía F5
  usa ese tag.
- **Lo que se conserva del formato de la matriz**: el TSV `contig, position,
  ref, alt, population_id, alt_af`, porque es la forma natural de suministrar
  sitios con frecuencias y ya hay ficheros de ejemplo. El `metadata.json` con
  huella de la referencia, no.
- **El VCF conserva las etiquetas de los microsatélites** (`RUC`, `RUS`,
  `RUL`, `RB`, ya en VCF 4.5) y el `GT` faseado con `|`; se añade `END` y
  alelos simbólicos para los estructurales grandes (D6).

---

## 8. Plan por entregas

Cada entrega es pequeña, deja algo usable y tiene sus puertas. El orden está
pensado para que la primera sirva ya para probar un llamador de SNP e *indels*
y para que lo más incierto (estructurales) llegue cuando el esqueleto esté
firme. El ciclo por entrega es el del `CLAUDE.md` (implementador, revisión
adversarial que ejecuta, correcciones, verificación de la raíz, commit con
autorización), con modelos elegidos por la raíz según la tabla de
enrutamiento.

**Puertas comunes a todas las entregas:** `cargo fmt`, `clippy -D warnings`,
`cargo test` del crate nuevo, la puerta externa (`bcftools norm --check-ref e`
y `bcftools consensus` contra los FASTA de haplotipo con la misma semilla),
reproducibilidad (dos ejecuciones con la misma semilla dan bytes idénticos) y
la fila del banco de medidas para R0 (y R1 desde la entrega 1).

| # | Entrega | Qué contiene | Qué deja usable | Puertas y criterio propios |
|---|---|---|---|---|
| **0** | **Decisiones y arranque** | Cerrar las decisiones de la sección 9; tag del código viejo; crate nuevo vacío con `rayon` y `noodles-vcf`; especificación corta de la función 1 (≤ 300 líneas, en `design/`); la lista de casos límite extraída del registro de deudas (una página); el banco de medidas con R0/R1/R2 y la medida de «hoy» | Un punto de partida con cifras objetivo escritas | Especificación aprobada por el responsable; medida de hoy anotada |
| **1** | **Primer lote útil: SNP e *indels*** | Referencia simulada **o suministrada**; matriz generada (SNP + *indels*, trasplante del generador) **o suministrada** (TSV); N individuos en una o varias poblaciones, HWE y F por locus; aplicación de variantes en una pasada ordenada; **verdad = VCF faseado**; FASTA de haplotipos opcional; lecturas pareadas con el perfil de errores actual, sin PCR, **con el origen en el nombre de lectura** (D9); escritura por flujo; **paralelo por individuo**; `gps run` y `gps batch` **mínimo** (lista de semillas); `scenario.json` | Un probador de llamadores de SNP e *indels* ya puede generar lotes | R1 ≤ 3 min en 1 núcleo y ≤ 30 s en 8; R2 ≤ 1 min; puerta externa en verde; lista de casos límite de SNP/*indel* convertida en pruebas que fallan contra la variante defectuosa |
| **2** | **Microsatélites y tartamudeo sin PCR** | Plantado al azar en la referencia simulada (trasplante de `repeat_planting`, con la tabla de motivos y densidades del plan parado); detección sobre la referencia final (trasplante del detector); deslizamiento y alelos por copia; VCF multialélico con `RUC`; F sobre microsatélites; tartamudeo de base en las lecturas (trasplante de `stutter`) | Probar llamadores de SSR sin PCR | Prueba de unidades: copias del motivo en el haplotipo = `RUC`; tasa de tartamudeo realizada con semilla fija anotada como regresión; R0 sin PCR dentro de objetivo |
| **3** | **PCR** | Familias y duplicados (trasplante de `pcr_amplification`), tartamudeo clonal (trasplante de `clonal_stutter`), fracción de duplicados realizada en `scenario.json` | Probar llamadores de SSR con PCR; comparar con/sin PCR a misma semilla | R0 completo ≤ 10 s; fracción de duplicados realizada frente a pedida como regresión con semilla |
| **4** | **Variantes suministradas por el usuario** | VCF de entrada en dos modos: **sitios con frecuencias** (equivale a una matriz) y **genotipos faseados por individuo** (los haplotipos se toman del VCF; es lo que la revisión recomendó para LD de msprime, y aquí sale casi gratis); cambios concretos por individuo en un fichero aparte (sin el tope de 64 KiB); mezcla con lo generado al azar (lo suministrado fija, lo generado rellena lo demás) | Reproducir un escenario conocido; meter haplotipos reales o de msprime | Ida y vuelta: un VCF de verdad generado en la entrega 1 se vuelve a leer como entrada y da los mismos haplotipos |
| **5** | **Lote por tabla** | Plantilla con huecos, tabla TSV, semilla por `scenario_id`, `--jobs`, `batch.tsv`, reanudación, `--no-reads`, `--after` | Miles de escenarios distintos de una orden | Lote de 100 escenarios R0 reproducible y reanudable; disco por escenario anotado en `batch.tsv` |
| **6** | **Cambios estructurales por individuo** | Según D6: deleciones e inserciones ≥ 50 pb, duplicaciones en tándem e inversiones, por individuo y copia, con recuento Poisson o lista explícita; secuencia explícita en el VCF hasta una longitud y alelos simbólicos con `END` por encima; lecturas desde el haplotipo materializado (los puntos de ruptura salen solos) | Probar llamadores de SV pequeñas y medianas | `bcftools consensus` para los de secuencia explícita; para los simbólicos, comprobación propia de longitud del haplotipo y de bordes; casos límite nuevos (estructural que pisa un SNP, inversión que contiene un microsatélite) con pruebas que fallan contra la variante defectuosa |
| **6b** | **Duplicaciones divergentes, dispersas e invertidas** (añadida por el responsable el 10/11/2026) | Repeticiones añadidas con cambios de base e *indels* propios; duplicación dispersa (copia de otra región insertada en otro sitio); duplicación invertida en las dos clases | Probar llamadores frente a parálogos y copias casi idénticas | `bcftools consensus` para las explícitas; comprobación propia para las simbólicas; recuento de cambios frente a la tasa pedida con semilla fija |
| **7** | **Variantes privadas y endogamia por individuo** (partida por el responsable el 12/11/2026) | Variantes pequeñas privadas con uno o varios portadores, F por individuo y tramos de homocigosis | Escenarios con variantes raras y endogamia individual | Recuento realizado frente a media pedida con semilla; puerta externa; identidad con lo desactivado |
| **7b** | **Quimeras** | Fragmentos quiméricos por molécula, con el segundo origen en el nombre | Ruido técnico de biblioteca | Reconstrucción de cada quimera desde el FASTA de haplotipos y el nombre |
| **7c** | **Salto de índice y contaminación** | Parejas que cambian de fichero entre individuos, con un paso final de composición | Ruido técnico entre muestras | Bytes idénticos con 1 y 8 hilos; recuentos de enviadas y recibidas |
| **8** | **Cierre** | Guía de uso para agentes (reescrita, corta), ejemplos R0/R1/R2, banco de medidas con todas las filas, CI con la puerta de regresión de rendimiento, decisión sobre la interfaz (D10), borrado del código viejo de `main` si D11 lo decide | Función 1 publicable | Todas las puertas; revisión independiente de cierre |

Lo que **no** está en ninguna entrega, a propósito: BAM, lecturas largas,
varios eventos técnicos, estimación previa de recursos, referencias
estructurales derivadas, evolución, cruces, LD, Marimo. Están en la sección 10.

---

## 9. Decisiones abiertas para el responsable

Numeradas. Cada una con opciones y una recomendación; ninguna se cierra aquí.

**D1. Estrategia: ¿reescribir el esqueleto con trasplante, o podar?**
Opciones: (a) reescribir en un crate nuevo trasplantando la ciencia (sección
7.2, opción B); (b) podar el actual (opción A); (c) podar primero solo F5 y la
interfaz, medir, y decidir después. *Recomendación:* **(a)**. La (c) gasta
semanas en quitar cosas sin tocar la causa de la lentitud, y acaba en (a) o en
(b) con menos tiempo.

**D2. ¿Qué es la verdad?**
Opciones: (a) el VCF faseado por individuo es la única verdad, más FASTA de
haplotipos opcional; (b) un `truth.tsv` compacto por sitio e individuo además
del VCF; (c) mantener un `truth.jsonl` reducido sin procedencia. *Recomendación:*
**(a)**. Es lo que leen las herramientas de comparación; contiene fase, dosis
y alelos de repetición; el FASTA opcional cubre lo que un VCF no expresa bien
(estructurales simbólicos) y sirve de juez externo. La (b) solo si aparece un
consumidor que no lea VCF.

**D3. ¿Qué significa «SNV» frente a «SNP» en la petición?**
Opciones: (a) SNP = compartidos con frecuencia poblacional; SNV = privados de
un individuo (sin frecuencia, recuento Poisson por copia); (b) son sinónimos y
la lista es redundante; (c) SNV = sitios **multialélicos** o sustituciones en
general. *Recomendación:* **(a)**, porque es la única lectura que añade una
capacidad y es útil para llamadores (variantes raras, singletons). Si es (b),
la entrega 7 pierde la mitad.

**D4. «Variantes suministradas»: ¿qué forma de entrada se admite primero?**
Opciones: (a) VCF con genotipos faseados por individuo (haplotipos dados); (b)
VCF o TSV de sitios con frecuencia (matriz), como hoy; (c) cambios concretos
por individuo en un fichero; (d) todas, en el orden b → a → c.
*Recomendación:* **(d)**: (b) sale gratis de la entrega 1; (a) es barata en la
4 y desbloquea LD externo; (c) es lo que hoy hacen los cambios directos y se
conserva sin el tope de 64 KiB.

**D5. Endogamia: ¿F por locus, por individuo, o ambas?**
Opciones: (a) F por locus e independiente, como hoy (misma F esperada para
todos, sin tramos de homocigosis); (b) además, F por individuo: cada individuo
recibe su `F_i` (fijo o sorteado de una distribución) y sus genotipos se
sortean con él; (c) además, tramos de homocigosis (ROH) por individuo con
longitud configurable, que es lo que un llamador «ve». *Recomendación:* **(a)
en la entrega 1, (b) y (c) en la 7 si el responsable los quiere**. La (c) no
es una genealogía: es sortear tramos donde la segunda copia copia a la
primera, veinte líneas, y produce lo que un probador de llamadores de
genotipos espera de un individuo consanguíneo.

**D6. Cambios estructurales por individuo: ¿qué clases y qué representación?**
Opciones de clases: (a) deleciones e inserciones ≥ 50 pb; (b) + duplicaciones
en tándem e inversiones; (c) + translocaciones entre secuencias; (d) +
duplicaciones dispersas (copia insertada en otro sitio). Opciones de
representación en el VCF: (i) secuencia explícita siempre (REF y ALT
completos); (ii) explícita hasta una longitud (p. ej. 1000 pb) y simbólica
(`<DEL>`, `<INS>`, `<DUP>`, `<INV>` con `END` y `SVLEN`) por encima; (iii)
simbólica siempre. *Recomendación:* **(b) y (ii)**. Las translocaciones y las
duplicaciones dispersas cambian el modelo de copia (una copia deja de ser «la
referencia con cambios en orden») y cuestan como todas las demás juntas; en un
genoma de 1 Mb su interés para un llamador es menor. La (ii) deja que
`bcftools consensus` juzgue los pequeños y que los llamadores de SV lean los
grandes como esperan.

**D7. Paralelismo: ¿hilos dentro del escenario, procesos entre escenarios, o
ambos?** Opciones: (a) solo procesos en el lote (cada escenario monohilo); (b)
solo hilos por individuo (`rayon`); (c) ambos, con `--threads` por escenario y
`--jobs` en el lote. *Recomendación:* **(c)**: un escenario suelto de 1000
individuos aprovecha los 14 núcleos, y un lote de mil escenarios pequeños
también, con `--threads 1 --jobs 14`. La reproducibilidad no depende del
número de hilos porque cada individuo tiene su subsemilla.

**D8. Lote: ¿orden `batch` en el binario, o guion externo?** Opciones: (a)
`batch` en el binario con plantilla y tabla (sección 5); (b) guion Python de
apoyo y el binario solo ejecuta escenarios; (c) ambos. *Recomendación:* **(a)**,
porque la semilla por escenario, la reanudación y el `batch.tsv` son cosas que
conviene que estén en un solo sitio y probadas; un guion externo para generar
la tabla es trivial y lo escribe cada usuario.

**D9. ¿Lecturas con su origen en el nombre, y BAM «directo» después?**
Opciones: (a) nombres de lectura opacos, como hoy; (b) el nombre lleva
individuo, copia, posición y hebra verdaderas; (c) además, una entrega
posterior escribe un BAM **sin mapear con un mapeador**: cada lectura colocada
donde se generó, con su CIGAR derivado del haplotipo. *Recomendación:* **(b)
desde la entrega 1 y (c) como primera ampliación tras la función 1**. (b) no
cuesta nada y permite evaluar alineadores y depurar; (c) ahorra al probador el
paso de alineamiento y aísla el llamador del mapeador, que es lo que más se
agradece al probar un llamador; es la ampliación aplazada DTF-051 en su forma
más corta.

**D10. Interfaz Marimo: ¿fuera de la función 1?** Opciones: (a) fuera; se
conserva congelada con el código viejo; (b) rehacer una interfaz mínima (un
formulario que escribe el TOML y lanza `run`) al final; (c) mantener la
paridad obligatoria desde la entrega 1. *Recomendación:* **(a)**, y decidir
(b) en la entrega 8 si hay quien la use. La paridad obligatoria es el peaje
más caro por opción nueva, y el usuario de la función 1 trabaja con lotes y
agentes.

**D11. ¿Dónde vive el código nuevo y qué pasa con el viejo?** Opciones: (a)
crate nuevo en el mismo repositorio (`crates/gps/` o similar), el viejo se
congela con un tag (`v0.2.0-alfa-f5`) y se borra de `main` al cerrar la
función 1; (b) repositorio nuevo; (c) el viejo se queda compilando en el mismo
espacio de trabajo indefinidamente. *Recomendación:* **(a)**. El historial, las
calibraciones y los documentos siguen a mano; el tag permite usar la vía F5
cuando toque; y (c) obliga a mantener en verde 2393 pruebas de un código que
no evoluciona.

**D12. Semillas e identidades: ¿cuánto se conserva?** Opciones: (a) semilla
raíz de 256 bits y subsemillas por ámbito nombrado con ChaCha12, como hoy, pero
sin catálogo normativo versionado ni vectores congelados; (b) una semilla `u64`
y un generador por individuo derivado de ella; (c) todo como hoy, catálogos
incluidos. *Recomendación:* **(a)**. La derivación por ámbito es lo que hace
que añadir un individuo no cambie a los demás y que el paralelismo sea
reproducible; cuesta cien líneas. Los catálogos congelados protegen una
estabilidad entre versiones que en alfa no se promete.

**D13. La especificación: ¿una nueva corta o la actual recortada?** Opciones:
(a) una especificación nueva de la función 1, de unas 300 líneas, que cita la
actual solo para las piezas trasplantadas; la actual pasa a «archivo» para las
funcionalidades apartadas; (b) recortar la actual (6768 líneas) marcando lo
apartado; (c) sin especificación, solo la guía de uso. *Recomendación:* **(a)**.
Lo mismo para las decisiones técnicas (una lista nueva con las que se
conservan: VCF 4.5, normalización, modelos de tartamudeo y PCR, Poisson,
ChaCha12, `bcftools` 1.24 como juez) y para el registro de deudas (se cierra
con una nota; las que describen casos límite pasan a la lista de la entrega 0).

**D14. ¿Qué se hace con el trabajo parado del plantado?** Opciones: (a) se
deja sin commit y se trasplanta `repeat_planting.rs` en la entrega 2; (b) se
hace commit como «parcial, no conectado» en la rama vieja antes del tag; (c)
se descarta. *Recomendación:* **(b)**: es una función pura con pruebas y el
historial queda limpio; cuesta un commit.

**D15. El criterio de parada de la reescritura.** Opciones: (a) si la
entrega 1 no alcanza los objetivos de R1 y R2 con factor 3, se para y se
reconsidera; (b) sin criterio escrito. *Recomendación:* **(a)**, por la regla
de la casa de que un objetivo sin final natural se cierra con un criterio
escrito.

### Decisiones del responsable (7 de noviembre de 2026)

Todas cerradas. Donde el responsable se aparta de la recomendación, se dice.

| Decisión | Resolución |
|---|---|
| D1. Estrategia | (a) Reescribir el esqueleto y trasplantar la ciencia. |
| D2. Verdad | (a) El VCF faseado por individuo es la verdad; FASTA de haplotipos opcional. |
| D3. «SNV» frente a «SNP» | **Distinta de la recomendada**: «SNV» es el término que engloba SNP e indels pequeños; no designa variantes privadas. Las variantes privadas se piden aparte (ver la fila siguiente). |
| Variantes privadas por individuo | Sí, en la entrega 7 (singletons sin frecuencia poblacional). |
| D4. Variantes suministradas | (d) Las tres formas, en el orden sitios con frecuencia → VCF de genotipos faseados → cambios por individuo sin tope. |
| D5. Endogamia | F por locus en la entrega 1; F por individuo y tramos de homocigosis en la entrega 7. |
| D6. Estructurales | (b) deleciones e inserciones ≥ 50 pb, duplicaciones en tándem e inversiones; (ii) secuencia explícita hasta unas 1000 pb, simbólica por encima. |
| D7. Paralelismo | (c) Hilos por individuo (`--threads`) y procesos entre escenarios (`--jobs`). |
| D8. Lote | (a) Orden `batch` en el binario, con plantilla y tabla. |
| D9. Lecturas | (b) Origen verdadero en el nombre desde la entrega 1; (c) BAM colocado sin mapeador como primera ampliación tras la función 1. |
| D10. Marimo | (a) Fuera de la función 1, congelada. |
| D11. Dónde vive el código | **Distinta de la recomendada**: sin convivencia. El código viejo queda congelado en la etiqueta `v0.2.0-alfa-f5`; el nuevo ocupa su sitio en la rama `funcion-1`, que se fusiona con `desarrollo` si la entrega 1 cumple el criterio de parada. Lo trasplantado se recupera desde la etiqueta. *Enmienda del responsable del 13/11/2026:* el criterio se cumplió en la entrega 1, pero `desarrollo` queda congelada con el código viejo; al cerrar la función 1 se **avanza `main`** hasta `funcion-1`, sin commit de fusión (planteamiento de la entrega 8, E8-10). |
| D12. Semillas | (a) Semilla raíz y subsemillas por ámbito, sin catálogos congelados. |
| D13. Especificación | (a) Especificación nueva y corta; la actual, las decisiones técnicas y el registro de deudas pasan a archivo. |
| D14. Trabajo parado | (b) Hecho: commit `1dd3eaf`, parcial y no conectado, antes de la etiqueta. El plantado **no tiene pruebas propias**, al contrario de lo que decía esta propuesta. |
| D15. Criterio de parada | (a) Si la entrega 1 no alcanza los objetivos de R1 y R2 con factor 3, se para y se reconsidera. |

---

## 10. Qué se aparta, para otras funcionalidades

Lista para la hoja de ruta posterior, con lo que ya existe y sirve:

| Funcionalidad futura | Qué hay hoy que se reutilizará | Dónde queda |
|---|---|---|
| **Genomas grandes** (100 Mb–3 Gb) | El diseño lineal de la función 1 ya sirve; faltan la verdad por flujo a esa escala (ya prevista), la reducción a regiones (`src/reference_reduction.rs`, 760 líneas) y, quizá, lecturas sin materializar el haplotipo entero | Tag del código viejo; la propuesta de diseño del crate nuevo no lo impide |
| **LD y haplotipos poblacionales** | Vía F5 entera (39 508 líneas + 36 799 de pruebas + plan + decisión DTC-089), la propuesta de coalescente, y la entrada de haplotipos por VCF de la entrega 4 (que permite usar msprime ya) | Tag; `design/propuesta-fundadores-coalescentes-0.1.md` |
| **Poblaciones y evolución** (generaciones, selección, migración) | Especificación §4.3.3, 4.3.5 a 4.3.8; sin código | Especificación archivada |
| **Familias y cruces** (F2, retrocruces, RIL) | Especificación §4.3.4 y 4.3.10; la revisión propuso un cruce mínimo con recombinación uniforme (su §8); sin código | Especificación archivada; nota de la revisión |
| **Referencias estructurales derivadas y varias referencias de mapeo** | Especificación §4.2; sin código | Especificación archivada |
| **BAM directo sin mapeador** | Nada; D9 (c) | Primera ampliación recomendada tras la función 1. **Descartado por el responsable el 14/11/2026** (planteamiento de los pendientes, PP-12): lo sustituye un fichero chain haplotipo → referencia por individuo |
| **BAM/CRAM con mapeador, lecturas largas, *single-end*, varios eventos técnicos** | Ampliaciones DTF-055, 049, 057, 050 | Registro de ampliaciones |
| **Estimación previa de recursos** | Solo en F5 (`src/f5_preflight.rs`) | Tag |
| **Interfaz Marimo** | `ui/` (9137 líneas, 202 pruebas) | Tag, hasta D10 |
| **Distribución** (`.tar.gz`, OCI, validadores independientes) | `scripts/package-f1-distribution.sh`, `check-independent-validators.sh` | Tag |

---

## 11. Qué se ejecutó y cómo reproducirlo

Todo sobre una copia del commit, nunca sobre el árbol de trabajo:

- Directorio: `/tmp/claude-1000/-home-ximo-devel-genome-population-simulator/357b250b-7689-4160-b090-2f052d04f187/scratchpad/replanteamiento/`.
- Copia: `git -C /home/ximo/devel/genome_population_simulator archive b3af12b | tar -x -C src-copy/`.
- Compilación: `CARGO_TARGET_DIR=../target cargo build --release --locked -j 4 --bin genome-population-simulator` dentro de `src-copy/` (binario con SHA-256 `f4b940a5…`, el mismo que midió el plan de plantado, lo que confirma que el binario no cambió entre `7acd7e9` y `b3af12b`).
- Generador de configuración: `tools/gen_general.py` (copiado de la revisión del 05/11) y lanzador `tools/run.sh`, que ejecuta `validate` y `run` dentro de `( ulimit -v 12582912; /usr/bin/time -v … )`.
- Ejecución: `runs/f1-1mb-50-3k300/` (1 Mb simulado, 50 individuos, 3000 SNP y 300 *indels* generados, HWE, VCF de texto, sin lecturas); tiempos en `validate.time` y `run.time`.
- Recuentos de líneas: `wc -l` sobre `src/`, `tests/`, `ui/` y `design/` del árbol de trabajo, agrupados con un guion de Python de una pantalla (sección 7.1).
- Lo que **no** se ejecutó: ninguna medida con lecturas (se usan las de la revisión), ninguna de 1000 individuos, ningún prototipo del diseño nuevo. Las cifras «objetivo» de la sección 6 son objetivos razonados desde el suelo físico, no medidas de un prototipo.
