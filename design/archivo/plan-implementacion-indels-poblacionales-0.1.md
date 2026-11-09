# Plan de implementación — indels pequeños con frecuencia poblacional 0.1

## 1. Estado, autoridad y alcance

- **Fecha:** 27 de octubre de 2026. **Puesto al día el 2 de noviembre de
  2026**, después de ejecutar el plan de detección de microsatélites
  (`plan-implementacion-deteccion-microsatelites-0.1.md`), con el código del
  commit `869f6b0` y el árbol de trabajo de ese día. Las secciones 2, 3
  (desde DP-IND-09), 4, 5, 6, 7, 8 y 9 se reescribieron; la sección 3 conserva
  literal el registro de decisiones del 28/10/2026.
- **Estado:** **decisiones cerradas el 3 de noviembre de 2026; en ejecución
  desde la entrega 0.** Todas las decisiones de la sección 3 están tomadas.
  La entrega 0 aplica los cambios normativos de la sección 4 y congela la
  línea base (sección 5) sobre el commit `db96283`, que cerró la entrega 6 del
  plan de detección; ningún paso posterior se empieza antes.
- **Qué es.** Una **reapertura acotada de F2.2** —la matriz poblacional de
  variantes y su generador—, por decisión del responsable del 27/10/2026, con
  la misma forma que las reaperturas de F1 (sección 14 de
  `plan-implementacion-f1-0.1.md`) y de F4 (sección 16 de
  `plan-implementacion-f4-0.1.md`), y con el registro de bytes de la sección
  14 de `plan-implementacion-repeticiones-pcr-0.1.md`. Toca además, por
  decisión expresa, los contratos de la población fundadora sintética (F5),
  cerrada, y, desde la decisión del 28/10/2026 sobre DP-IND-13, el modelo de
  microsatélites que dejó el plan de detección.
- **Numeración.** Los pasos heredan la coordenada F2.2 y continúan después del
  último existente, F2.2.12 (`plan-implementacion-f2-0.1.md` §7). Las
  menciones a F2.2.13, F2.2.14 y F2.2.18 de
  `revision-adversarial-plan-implementacion-f2-0.2.md` son de una numeración
  anterior que ese informe declara histórica; no chocan. Los pasos se
  **renumeraron el 02/11/2026** (F2.2.13 a F2.2.40) al añadir la entrega de
  microsatélites; ninguno estaba ejecutado, así que no se rompe trazabilidad.
  Los pasos de la entrega que toca F5 también son F2.2.x, porque la decisión 4
  del responsable sitúa todo el trabajo en F2.2; cada uno cita además el hito
  F5 cuyo contrato modifica.
- **Prohibiciones heredadas.** Este plan no autoriza *commit* ni publicación.
  No revierte trabajo ajeno. No se etiqueta una puerta con un comando que no se
  haya ejecutado. Las copias de seguridad de cualquier mutación van fuera de
  git; nunca `git checkout --`. Nada de bucles de sondeo.

### 1.1. Qué pide el responsable

Hoy la matriz poblacional (`[population_snvs]`, recurso TSV+JSON de DTC-054)
solo admite cambios de una base. Los indels existen escritos a mano por
individuo (`[[direct_events]]`) o en un generador aleatorio privado por
individuo, sin exponer y aplazado al subpaso F6.5.a. ACE-10 dice que los SNV
iniciales salen de la matriz y los indels de una cantidad media o densidad.

El responsable quiere **indels pequeños con frecuencia en la población,
compartidos entre individuos como los SNV**. Sus decisiones del 27/10/2026,
que este plan toma como fijas:

1. **Matriz suministrada y generada** (y reutilizada, como hoy).
2. **Un indel puede solaparse con SNV en las mismas posiciones**; los solapes
   no se rechazan.
3. **Los indels entran también en la población fundadora de F5**, que hoy por
   contrato solo tiene SNP bialélicos (REQ-EVO-42, REQ-EVO-74, DTC-089).
4. **Es una ampliación de F2.2**, no un hito de F6.
5. **Tamaño máximo:** menos de 50 pb de secuencia nueva, con el umbral
   configurable de REQ-CONF-55; un indel de la matriz tiene como mucho
   umbral − 1 bases (49 por omisión).

Y las del 28/10/2026, registradas literalmente al principio de la sección 3:
DP-IND-01, 03, 07 y 11 aceptadas; DP-IND-13 sustituida (un indel que toca un
microsatélite forma un solo locus con él); la tarea obligatoria de que un SNV
dentro de un microsatélite también forme un solo locus con él (DTF-066); este
plan va **después** del de detección; y la regla de la etapa alfa para las
versiones (nota del 28/10/2026 de DTC-036).

### 1.2. Qué **no** hace este plan

| Fuera | Destino |
|---|---|
| Hacer configurable el umbral de REQ-CONF-55 | F6.2, donde lo sitúa `trazabilidad-requisitos-0.1.md` (fila REQ-CONF-55, «Planificada», comprobado el 02/11/2026). Aquí se lee de un único sitio que hoy vale 50 (`DEFAULT_STRUCTURAL_INDEL_THRESHOLD`, `src/indel_application.rs:23`) |
| Indels aleatorios privados por individuo (cantidad media o densidad) | F6.5.a, sin cambio |
| Alelos complejos en la matriz (`REF=ACG`, `ALT=T`, MNP) | Fuera; solo SNV, inserción pura anclada y deleción pura anclada |
| Preferencia por homopolímeros o repeticiones en el generador | Ampliación futura nueva, DTF-068 (DP-IND-07 aceptada) |
| Conversión de VCF poblacionales a la matriz | DTF-038, sin cambio |
| Solapes dentro de los bloques de F5 | DP-IND-11, aceptada: no hay |
| Indels de la matriz combinados con inserciones y deleciones directas en la misma secuencia | DP-IND-03, aceptada: rechazado; su levantamiento, sin destino propuesto |
| Indels de matriz junto a un tracto insertado en referencia suministrada | Ya rechazado hoy para matriz suministrada o reutilizada (`effective_tract_insertion`, `src/application.rs:3773-3790`); no cambia |
| Inserciones y deleciones **escritas a mano** dentro de un microsatélite | Sin cambio: se declaran en coordenadas vigentes y las rechaza la cadena de segmentos (decisión S-32, `intact_repeat_interval`, `src/segments.rs:890`) |
| Detectar microsatélites, publicar su catálogo y sus alelos | Hecho por el plan de detección; este plan **consume** su catálogo |
| Generar microsatélites al azar en un genoma simulado | F6.4.6, sin cambio |
| Microsatélites en F5 | Fuera: F5 no tiene microsatélites (REQ-EVO-74, DTC-103 «Alcance») |

## 2. Lo que el código hace hoy, comprobado

> **Nota del 02/11/2026.** Toda esta sección se volvió a comprobar contra el
> código del commit `869f6b0` (entrega 5 del plan de detección) y el árbol de
> trabajo de ese día. Lo material que cambió respecto del 27/10/2026: el
> catálogo de microsatélites detectados existe y decide qué pasa con las
> variantes que caen dentro (2.2); el generador de la matriz ya excluye los
> microsatélites, de modo que la antigua contradicción C-2 está resuelta; la
> admisión de recursos de F5 ya era v9 cuando se escribió el plan, que decía
> v8; y la regla de la etapa alfa cambia cómo se tratan las versiones (2.3).
> Se corrigieron además varias líneas citadas que se habían movido.

Cada afirmación cita el sitio leído. Lo que no se ha ejecutado se dice.

### 2.1. La matriz, los genotipos y las copias

- **La matriz solo admite una base en `ref` y `alt`.** `parse_snv_base`
  (`src/population_snvs.rs:1970`) rechaza cualquier otra cosa. La cabecera del
  TSV tiene ocho columnas fijas (`TSV_HEADER`, `src/population_snvs.rs:28`).
- **La multialelia suministrada ya existe.** Varias filas con la misma
  `contig`, `position` y `ref` forman un locus; la suma ALT por población se
  normaliza con DTC-049 (`prepare_population_snvs_from_reference`,
  `src/population_snvs.rs:654`; `normalize_alt_frequencies`, línea 2147).
- **El genotipo se sortea por locus `(contig, position, ref)`, con
  Hardy-Weinberg o `F`, y es multialélico de serie.**
  `sample_initial_genotype_compositions` y `canonical_loci`
  (`src/initial_genotypes.rs:448` y `592`) pasan un vector de frecuencias de
  longitud arbitraria a `hwe_composition` o `f_diploid_genotype`
  (`src/randomness.rs:3033` y `3068`). El ámbito de azar lleva `ref` y la
  lista de ALT unida por comas (`initial_genotype`, catálogo de ámbitos §3.1 de
  `decisiones-tecnicas-0.1.md`).
- **El identificador de variante ya admite cadenas.** `derive_matrix_variant_id`
  (`src/identity.rs:1388`) convierte `ref` y `alt` en texto y los codifica con
  longitud; un SNV conserva su identificador si `ref` y `alt` pasan a ser
  cadenas de una base.
- **Los SNV de la matriz se aplican antes que los eventos directos.**
  `integrate_initial_individual` (`src/initial_individual_integration.rs:215`)
  monta la lista «SNV de la matriz, después eventos directos» y llama al
  compositor. Cada alelo de la matriz es un evento **por copia**, con
  identificador derivado de individuo, población, variante y fase
  (`derive_matrix_event_id`, línea 583).
- **Los cambios de base se anclan a la referencia; las inserciones y
  deleciones directas, a las coordenadas vigentes.** Lo explica el comentario
  de `admit_repeat_loci_against_small_variants` (`src/execution.rs:2886-2914`)
  y lo confirma `with_snp` (`src/segments.rs:545`).
- **La verdad ya convive con una copia cuyo locus SNP borró una deleción.** El
  caso SNP omite esa copia (`src/truth_projection.rs:778` y `912`) y la
  deleción tiene su caso estructural propio.
- **La verdad exige un caso SNP por fila de la matriz**, aunque sea todo-REF
  (`schemas/truth-v4.md`, «El conjunto de casos», línea 200).
- **El VCF ya funde las variantes cuyo `REF` comparte una base, contando el
  ancla**, de forma transitiva (commit `6bef50e`, 02/10/2026). Leído en el
  historial; no reejecutado para esta puesta al día.

### 2.2. Microsatélites: lo que dejó el plan de detección

- **Un solo modo.** Con la sección `[reference.repeat_detection]` del
  documento general se detectan los microsatélites de la referencia final y
  los declarados solo ajustan uno detectado; sin ella no hay microsatélites
  (REQ-CONF-142, DTC-103). Se retiró el régimen de loci declarados sin
  detección.
- **El catálogo** es la lista `EffectiveConfig::repeat_loci()`
  (`src/application.rs:1899`): detectados y declarados juntos, sin solapes,
  ordenados por secuencia e inicio, en coordenadas de la referencia final y
  con su origen (`detected` o `declared`). Un declarado **sustituye** a los
  detectados que solapa. En el tomate reducido son del orden de 56 700 loci
  (plan de detección, §11).
- **El orden de las etapas** está en `resolve_repeat_catalog`
  (`src/execution.rs:168-216`), igual en `validate` y en `run`: detectar →
  admitir los declarados → preparar la matriz (la generada, excluyendo el
  catálogo) → **retirar** los detectados que una variante invade → generar los
  abanicos por deslizamiento → regla de la PCR y tartamudeo clonal.
- **Una variante suministrada o escrita a mano dentro de un detectado lo
  retira** (REQ-CONF-143, provisional hasta DTF-066):
  `EffectiveConfig::with_retired_repeat_loci` (`src/application.rs:2364`).
  Mira **solo la posición** de cada fila de la matriz —suministrada,
  reutilizada o generada— y de cada cambio de base directo; un locus queda
  retirado si una de esas posiciones cae en `[inicio, fin)`. Lo retirado se
  publica en `retired_tracts` y en `retired_by_variant` de
  `repeat_catalog.metadata.json` (`src/results.rs:532-597`).
- **Dentro de un declarado, la misma variante rechaza el escenario** (S-32):
  `admit_repeat_loci_against_small_variants` (`src/execution.rs:2915`),
  también **solo por la posición** de la fila. Las inserciones y deleciones las
  juzga la cadena de segmentos para **toda copia**, se aplique o no el alelo
  (`intact_repeat_interval`, `src/segments.rs:890`).
- **El generador de la matriz excluye todo el catálogo**, detectados y
  declarados: `repeat_catalog_exclusion` (`src/execution.rs:2365`) construye
  `ExcludedIntervals` y `excluded_offset` (`src/population_snvs.rs:2830-2841`)
  da peso cero a una posición dentro de un tramo; `select_generated_loci`
  (línea 3307) la salta sin consumir azar. Excluye `[inicio, fin)`, **no** la
  base anterior. Lo prueba `tests/repeat_detection_run.rs` (paso F6.4.a.12 del
  plan de detección: dos semillas, ninguna fila dentro de un locus).
- **No hay una función única de «qué loci tocan este intervalo»**, aunque la
  §5.1 del plan de detección la anunciaba: hay tres recorridos propios
  —`excluded_offset` en el generador, un `BTreeMap::range` en la retirada y
  `partition_point` en la coincidencia de declarados
  (`src/application.rs:2007` y `2039`)—. No es un defecto; este plan no debe
  añadir un cuarto (paso F2.2.18).
- **El alelo de un microsatélite se sortea por copia y por locus.**
  `draw_repeat_allele_index` (`src/repeat_genotypes.rs:155`), ámbito
  `initial_repeat_allele` con población, individuo, índice de copia e
  identificador del locus; Hardy-Weinberg o `F` diploide (DTC-100). **Las
  frecuencias del abanico son las mismas para todas las poblaciones**: la
  población entra en la semilla, no en el vector. La matriz, en cambio, tiene
  frecuencias por población.
- **El alelo se coloca sustituyendo el intervalo de referencia del tracto**
  (`with_current_repeat_allele`, `src/segments.rs:830`), **después** de la
  matriz y de los eventos directos, y exige que el intervalo llegue intacto y
  sin ningún SNP dentro.
- **Los alelos de los detectados se publican en `repeat_alleles.tsv`**, una
  fila por alelo con su origen (`declared` o generado por deslizamiento), sus
  frecuencias declarada y efectiva —una sola, no por población— y sus
  recuentos (DTC-104, REQ-MAN-95, REQ-MAN-98). Los declarados siguen en
  `repeat_loci` de la efectiva y del manifiesto.
- **El juez del catálogo** (`src/repeat_catalog_validation.rs`) relee lo
  publicado contra el FASTA final sin llamar al detector; está en la puerta de
  cobertura con su constructora `catalog_reject`.

### 2.3. Versiones y huellas

- **Regla de la etapa alfa** (nota del 28/10/2026 de DTC-036): mientras
  `v0.2.0-test` no sea una publicación, los esquemas y formatos se **retocan en
  su versión actual**, aunque se añadan campos. El plan de detección no creó
  ninguna versión de documento: retocó in situ el general v4, la efectiva v6
  y el manifiesto v6, y estrenó `repeat-catalog-metadata-v1.schema.json`.
- **Versiones vigentes, comprobadas:** documento general v2 → efectiva v4, v4
  → efectiva v6 (`DeclaredDocumentVersion`, `src/application.rs:105-128`);
  manifiesto general v4 o v6 (`src/results.rs:77` y `85`); verdad v4 o v5 por
  contenido (`src/truth_schema.rs:17` y `26`); manifiesto de evento v3; JSON
  de la matriz `schema_version` `"1"`, validado en código y sin fichero de
  esquema (`src/population_snvs.rs:1053` y `2436`); catálogo de ámbitos de azar
  v10 (`SUBSEED_CATALOG_VERSION`, `src/randomness.rs:16`). F5: documento v5
  (`src/f5_publication.rs:118`), verdad F5 v2 (`src/f5_artifacts.rs:112`),
  contrato de sitios `f5-02-sites-v1` (`src/f5_artifacts.rs:187`), metadatos de
  perfil v1 y v2 (v2 exige `haplotype_count_distribution`), catálogo de azar
  F5 v1 o v2 según el perfil declare la distribución de H
  (`f5_rng_catalog_for`, `src/f5_publication.rs:142-158`) y **admisión de
  recursos `f5-resource-accounting-v9`** (`src/f5_admission.rs:15`, desde el
  13/09/2026, commit `dd4c930`). *Hasta el 02/11/2026 este plan proponía «la
  admisión v9 porque las cotas de v8…»: la v9 ya existía.*
- **Las cadenas de una base están en estos esquemas** (enumerado A/C/G/T,
  comprobado recorriendo los JSON): efectiva v4 y v6 y manifiesto general v4 y
  v6, en `initial_population_statistics_locus.ref`,
  `initial_population_statistics_allele.allele`, `normalization_audit_group.ref`
  y `normalization_audit_value.alt` (en la efectiva v6, líneas 479 y 542);
  verdad v4 y v5, en los campos de SNP. La verdad F5 v2 tiene
  `genotype.case_kind` constante `snp` y `f5_locus.ref/alt` como bases
  (`schemas/truth-v2.schema.json`).
- **La versión del catálogo de ámbitos se publica:** `rng_scope_catalog_version`
  = `SUBSEED_CATALOG_VERSION` en `repeat_detection.slippage` (detectados,
  `src/results.rs:394`) y en el deslizamiento de cada declarado (línea 1451),
  y el esquema efectivo v6 lo exige (líneas 3066 y 3260). La huella del fichero
  v10 está fijada en `tests/subseed_derivation.rs:268-272`, que no es un byte
  publicado.
- **El catálogo de azar de F5 sí se publica por huella:** `catalog_json`
  (`src/f5_publication.rs:395`) escribe su SHA-256 y su tamaño en el documento
  de F5, y `FROZEN_V1_CATALOG` (`tests/f5_publication.rs:3244`) lo congela.
  Retocar ese fichero mueve los bytes de **toda** ejecución F5.
- **F5 coloca sitios y luego sortea su ALT.** Las posiciones salen de los gaps
  del perfil (`src/f5_layout.rs:1728-1790`) y el ALT, de un ámbito propio por
  sitio (línea 1918). F5 no publica VCF ni lecturas.
- **La interfaz escribe el documento general v4 solo si declara
  microsatélites; si no, v2** (`ui/config_editor.py:2823`, con
  `declares_repeats` en la línea 2796). Desde la entrega 5 del plan de
  detección tiene un panel de detección. El perfil de F5 no se edita en Marimo:
  se enlaza por ruta y huella (`tests_ui/test_f5_6_1_scenario_ui.py`).
- **Huellas congeladas que ya existen:**
  `tests/repeat_detection_frozen_identity.rs` (cuatro escenarios sin
  microsatélites —referencia simulada con matriz generada; suministrada con
  matriz suministrada y cambios directos; evento técnico sin y con PCR—, con
  literales del commit `d101f8f`); `tests/repeat_scale_frozen_identity.rs`
  (muchos microsatélites, con detección); `tests/pcr_frozen_identity.rs`; ocho
  huellas de F5 en `tests/f5_publication.rs:3205-3233` más `FROZEN_V1_CATALOG`;
  `tests/f3_technical_identity.rs` y `tests/f4_technical_identity.rs`. *Hasta
  el 02/11/2026 se citaba «un vector de dos SHA-256 en
  `tests/f5_cli_run.rs:242`»: ese vector son dos huellas inventadas (`"a"` y
  `"b"` repetidas) para fijar la identidad de ejecución, no una huella de
  ficheros publicados.* No he comprobado si alguna congela una matriz
  **suministrada multialélica con VCF** ni una matriz **generada en modo
  estocástico con `F`**.

## 3. Decisiones que el responsable no ha fijado

> **Decisiones del responsable, 28 de octubre de 2026.** Cerradas sobre las
> recomendaciones de este apartado:
>
> - **DP-IND-01 — aceptada.** Un SNV dentro de un *indel* es el mismo locus:
>   las filas solapadas forman un locus compuesto y cada copia lleva uno solo
>   de sus alelos.
> - **DP-IND-03 — aceptada.** En una misma secuencia, los *indels* escritos a
>   mano y los de la matriz son incompatibles: o unos u otros. Los SNP escritos
>   a mano se permiten fuera de los locus con *indel*.
> - **DP-IND-07 — aceptada, con su razón biológica.** El generador no da
>   preferencia a homopolímeros ni repeticiones porque **esa variación
>   pertenece al modelo de microsatélites** (alelos por deslizamiento,
>   DTC-094 a 097), no a los *indels* de la matriz; por eso DP-IND-13 rechaza
>   un *indel* que toque un tracto declarado. Limitación que se declara: solo
>   varían los microsatélites declarados; mientras no existan el
>   descubrimiento de microsatélites de un genoma suministrado (F6.4.a) ni su
>   generación al azar (F6.4.6), la variación en repeticiones de una
>   simulación queda por debajo de la real.
> - **DP-IND-11 — aceptada, con aviso obligatorio.** En F5 no hay solapes
>   dentro de un bloque; los solapes solo existen por la vía de la matriz. La
>   limitación —ningún SNP dentro de una deleción en la población fundadora, y
>   deleciones acortadas o convertidas en SNV cuando los sitios están muy
>   juntos— **debe avisarse**: en la documentación, en la configuración
>   efectiva y en el manifiesto de toda ejecución F5 con *indels*, junto con
>   el recuento de sitios que quedaron como SNV por no caber la deleción.
>
> - **DP-IND-13 — sustituida.** Un *indel* de la matriz que toque un
>   microsatélite **no se rechaza**: forma un solo locus con él y pasa a ser un
>   alelo más de ese locus; cada copia lleva uno solo de sus alelos (una
>   longitud del microsatélite o el *indel*). Es la misma regla que DP-IND-01.
>   El generador de la matriz **evita** los microsatélites, porque su
>   variación de longitud ya la produce el deslizamiento y se contaría dos
>   veces. Los pasos que dependían de la recomendación anterior deben
>   reescribirse.
> - **Orden de ejecución.** Este plan se ejecuta **después** del plan de
>   detección de microsatélites (`plan-implementacion-deteccion-microsatelites-0.1.md`):
>   los microsatélites de una simulación serán siempre los detectados sobre la
>   referencia final, y la regla anterior necesita ese catálogo.
>
> - **TAREA PENDIENTE heredada del plan de detección (28/10/2026), que no
>   puede perderse:** al construir los locus compuestos, **un SNV dentro de un
>   microsatélite forma también un solo locus con él**, como el *indel*. Esto
>   sustituye la regla provisional del plan de detección (DP-SSR-11), que
>   retira el tracto y publica la causa.
> - **DP-IND-09 y DP-IND-14 — simplificadas.** La etiqueta `v0.2.0-test` es
>   una versión alfa, no una publicación (decisión del responsable del
>   28/10/2026): los esquemas se retocan en su versión actual, sin versiones
>   nuevas. La huella contra el commit base queda solo como comprobación de
>   cambios involuntarios, no como obligación de compatibilidad.
>
> Siguen pendientes las demás DP-IND, sobre las que el agente raíz recomienda
> aceptar la recomendación de cada una.
>
> **Nota del 28/10/2026 sobre números y versiones, escrita al aplicar la
> entrega 0 del plan de detección.** (1) El plan de detección **ya tomó**
> DTC-103 y DTC-104 en `decisiones-tecnicas-0.1.md`, y REQ-REF-38 a 40,
> REQ-CONF-142/143, REQ-MAN-98, REQ-VAL-64, REQ-UI-17, ACE-121 y DTF-064 a
> DTF-067 en sus documentos: los DTC de este plan pasan a **DTC-105 a
> DTC-107** (no hay conflicto con los REQ-IND-69 a 71). (2) Por la regla de
> la etapa alfa (nota de DTC-036), el plan de detección **no reserva** ninguna
> versión de esquema: el general v5 y la efectiva y el manifiesto v7 que este
> plan propone quedan libres, y por la misma regla de la etapa
> alfa este plan puede retocar los esquemas en su versión actual. (3) La tarea obligatoria de los loci compuestos con
> SNV está registrada como DTF-066 y asignada a este plan. (4) Este plan
> hereda del de detección la exclusión de los tractos detectados en su
> generador y la consulta por intervalo del catálogo (REQ-CONF-143).

> **Nota del 02/11/2026, al poner el plan al día tras la detección.**
>
> - **Números, comprobados en los documentos ese día:** DTC-105, 106 y 107
>   siguen libres (el último ocupado es DTC-104); REQ-IND-69 a 71 siguen libres
>   (el último es REQ-IND-68); el siguiente ACE libre es ACE-122, el siguiente
>   DTF, DTF-068, y la siguiente deuda, DT-065.
> - **El registro de DTF-066** (`registro-ampliaciones-futuras-0.1.md`) añade
>   algo que la tarea de arriba no dice: por decisión del responsable del
>   28/10/2026, **también un SNP escrito a mano dentro de un microsatélite
>   declarado a mano**, que hoy se rechaza (S-32), se resuelve a la vez. Lo
>   recoge DP-IND-19.
> - **DP-IND-13 sustituida deja abiertas varias preguntas** que la decisión no
>   contesta y sin las que no se puede escribir el código: qué es exactamente
>   «tocar», qué pasa cuando el *indel* no cabe dentro del tracto, cómo se
>   reparten las frecuencias (la matriz las tiene por población y el abanico
>   del microsatélite no), qué hacer cuando la matriz trae un alelo idéntico a
>   uno del deslizamiento, qué loci absorben y cómo se publica. Son las
>   decisiones nuevas DP-IND-15 a DP-IND-20. **Ninguna contradice la
>   decisión**; la desarrollan.
> - **DP-IND-09 y DP-IND-14 se reescribieron** según la regla alfa, y
>   DP-IND-10 se rehízo con ella. La regla alfa no dice nada de los catálogos de
>   azar ni de los nombres de algoritmo, que no son esquemas; DP-IND-10 y
>   DP-IND-14 explican qué se propone en cada caso.

> **Decisiones del responsable, 3 de noviembre de 2026.** Sobre las
> recomendaciones de este apartado, tal como se le presentaron en llano:
>
> - **Aceptadas tal cual:** DP-IND-02 (eventos por copia, en orden
>   decreciente), DP-IND-04 (forma VCF anclada, matriz suministrada ya
>   normalizada), DP-IND-05 (cada ejecución valida contra su umbral efectivo),
>   DP-IND-08 (solapes permitidos con reparto por el resto), DP-IND-10 (a)
>   (todo in situ, con la reescritura de la huella del catálogo F5 decidida por
>   escrito), DP-IND-16 (absorber cuando cabe; retirar cuando no, y la retirada
>   como estado intermedio), DP-IND-17 (a) (la matriz manda en su frecuencia
>   por población; el abanico llena el resto), DP-IND-19 (absorben detectados
>   y declarados con deslizamiento; el SNP escrito a mano toma el alelo de la
>   referencia con el SNP aplicado) y DP-IND-20 (la columna de propuestas).
> - **DP-IND-06 — aceptada con el aviso.** La tabla de parámetros con sus
>   valores por omisión, que se publican como **convencionales, no medidos**,
>   hasta leer el texto completo de Montgomery 2013.
> - **DP-IND-12 — aceptada, con la cota fijada: 10 000 genotipos por locus
>   compuesto**, constante del programa, no parámetro. Razón: el mayor caso de
>   hoy (SNV de 4 alelos en P = 10) da 286; con 10 000 un diploide admite
>   hasta unos 140 alelos (`n(n+1)/2`), un tetraploide unos 20 y P = 10 unos 7.
> - **DP-IND-18 — (b): la matriz manda en esa secuencia.** El responsable
>   planteó la alternativa de tratar la frecuencia de la matriz como punto de
>   partida y dejar que el deslizamiento actúe también sobre ese alelo
>   (frecuencia de la matriz + la que llega por deslizamiento − la que se va);
>   se descartó porque haría que la frecuencia de la matriz significara cosas
>   distintas en un SNV y en un microsatélite, y con una matriz de un VCF real
>   contaría dos veces el deslizamiento ya contenido en el dato.
> - **DP-IND-15 — aceptada (a)**, después de la objeción del responsable y de
>   la comprobación con `bcftools norm` que recoge la nota en DP-IND-15.
>
> **Decisiones del responsable tras la revisión adversarial de la entrega 0,
> 3 de noviembre de 2026:**
>
> - **DP-IND-06 — valores por omisión de Montgomery 2013.** Fracción de
>   inserciones **0,34** y `length_geometric_p` **0,30**, publicados con la cita
>   literal y con el aviso de que son de humano, de todos los contextos, y de
>   que la razón está polarizada respecto del estado ancestral mientras la
>   matriz cuenta respecto de la referencia. **Dejan de llamarse
>   convencionales.** Sustituye el «aceptada con el aviso» de arriba.
> - **DP-IND-16 — un microsatélite declarado tocado por una fila que no cabe
>   en él rechaza el escenario** (era la lectura literal de la regla
>   provisional; queda decidida).
> - **DP-IND-18 — si el abanico se queda vacío** porque todos sus alelos
>   coinciden con alelos absorbidos que suman menos de 1, **lo completa el
>   alelo de la referencia**. Ya no es tarea del paso F2.2.25.
> - **DP-IND-03 frente a DP-IND-19 (b) — manda REQ-IND-69:** un SNP escrito a
>   mano dentro de un microsatélite que ha absorbido un *indel* de la matriz
>   **se rechaza**; la regla del alelo de la referencia con el SNP aplicado
>   queda para los microsatélites que no contienen ningún *indel* de la matriz.

**Estado de cada decisión el 03/11/2026:**

| Decisión | Pregunta | Estado |
|---|---|---|
| DP-IND-01 | Cómo se reparten los alelos cuando se solapan | Aceptada (28/10) |
| DP-IND-02 | Cómo se aplican a las copias los *indels* de la matriz | Aceptada (03/11) |
| DP-IND-03 | *Indels* de la matriz y eventos directos en la misma secuencia | Aceptada (28/10) |
| DP-IND-04 | Representación y normalización de una fila *indel* | Aceptada (03/11) |
| DP-IND-05 | Relación con el umbral configurable | Aceptada (03/11) |
| DP-IND-06 | Parámetros del generador | Aceptada (03/11); valores por omisión de Montgomery 2013, 0,34 y 0,30 (03/11, tras la revisión) |
| DP-IND-07 | Normalización en el generador, sin preferencia por repeticiones | Aceptada (28/10) |
| DP-IND-08 | Solapes en la matriz generada | Aceptada (03/11) |
| DP-IND-09 | Versiones de los documentos | Resuelta por la regla alfa (28/10); detalle aquí |
| DP-IND-10 | F5: dónde se declaran los *indels* y qué se versiona | Aceptada (a) (03/11) |
| DP-IND-11 | F5: cómo entran los *indels* en los bloques | Aceptada con aviso (28/10) |
| DP-IND-12 | Cota del locus compuesto | Aceptada, cota de 10 000 genotipos (03/11) |
| DP-IND-13 | *Indel* que toca un microsatélite | Sustituida (28/10): forma un solo locus; se desarrolla en DP-IND-15 a 20 |
| DP-IND-14 | Catálogo de ámbitos de azar | Resuelta por la regla alfa (28/10); detalle aquí |
| DP-IND-15 | Qué es «tocar» un microsatélite | Aceptada (a) (03/11) |
| DP-IND-16 | Variantes de la matriz frente a decenas de miles de microsatélites: qué pasa en cada caso | Aceptada (03/11); un declarado tocado que no cabe rechaza (03/11, tras la revisión) |
| DP-IND-17 | Frecuencias y sorteo del locus absorbido | Aceptada (a) (03/11) |
| DP-IND-18 | Alelo de la matriz idéntico a uno del deslizamiento | Aceptada (b) (03/11); abanico vacío, lo completa la referencia (03/11, tras la revisión) |
| DP-IND-19 | Qué loci absorben, y el SNP escrito a mano | Aceptada (03/11); dentro de un microsatélite con un *indel* absorbido, el SNP escrito a mano se rechaza (03/11, tras la revisión) |
| DP-IND-20 | Publicación y jueces del locus absorbido | Aceptada (03/11) |

Cada una con opciones, consecuencias y una recomendación. Se identifican como
DP-IND-nn (decisión pendiente). **Ninguna pendiente se da por tomada en los
pasos**: los pasos están escritos contra la recomendación y se marcan con
«(según DP-IND-nn)» donde dependen de ella.

### DP-IND-01. Cómo se reparten los alelos cuando se solapan

*Aceptada el 28/10/2026 (opción A1). Se conserva el análisis.*

**El problema.** Una deleción de `ACG` anclada en la base 100 y un SNV en la
101 no pueden estar en la misma copia: la base 101 ya no existe. En una
población real eso se resuelve porque los dos alelos van en haplotipos
distintos.

| Opción | Qué hace | Consecuencias |
|---|---|---|
| **A1. Locus compuesto por solape del `REF` con ancla** | Dos filas se solapan si sus intervalos `REF` —el del VCF, con la base de anclaje— comparten alguna base. Las filas que se solapan, de forma transitiva, forman **un locus compuesto multialélico**: cada copia lleva **uno solo** de sus alelos o la referencia | Reutiliza el sorteo multialélico que ya existe (HWE para P = 1–10 y `F` diploide con REQ-EVO-48). La frecuencia pedida es exactamente la esperada; HWE y `F` son exactos por construcción. Exige que la suma de alelos del locus no pase de 1 por población, la misma regla que hoy para un locus multialélico (REQ-IND-60). Coincide con la regla con que el VCF funde registros (commit `6bef50e`) y con la de DTC-064 de que ningún `REF` pise a otro. Un SNV en la base de anclaje de una deleción **no** puede ir en la misma copia que la deleción, aunque biológicamente podría |
| A2. Locus compuesto por solape de las bases **cambiadas** | Como A1, pero el ancla no cuenta: un SNV en la base 100 y la deleción anclada en 100 son independientes | Más realista en el ancla; las dos reglas —la de la matriz y la del VCF— dejan de coincidir y hay que explicar por qué. Casos de borde más finos (inserción en la junta de una deleción) |
| B. Sorteo independiente por fila y resolución por copia | Cada fila se sortea por su cuenta; si una copia recibe dos alelos incompatibles, uno gana (como DTC-080 hace con las deleciones directas) | La frecuencia realizada del perdedor queda por debajo de la pedida de forma sistemática, no por azar; HWE y `F` dejan de cumplirse en los loci afectados; dos inserciones en el mismo punto no tienen orden definido |

**Lo que hay que fijar con A1**, y que la recomendación propone:

- el **locus compuesto** se identifica por la primera base de su tramo; su
  `REF` es la referencia del tramo completo, y cada alelo se expresa sobre ese
  tramo para el ámbito de azar `initial_genotype` y para `initial_phase_locus`;
- el **orden de los alelos** es el orden canónico de las filas (posición,
  `ref`, `alt`), que para un locus de SNV coincide con el orden A/C/G/T de hoy;
- las **frecuencias**: la suma por población de los alelos del locus se valida
  y normaliza con DTC-049 igual que hoy; la diferencia es que el grupo pasa a
  ser el locus compuesto en vez de `(población, contig, posición, ref)`;
- un **límite de tamaño**, ver DP-IND-12.

Un locus compuesto que toca un microsatélite deja de ser un locus de la matriz
y pasa al del microsatélite: ver DP-IND-16.

### DP-IND-02. Cómo se aplican a las copias los indels de la matriz

| Opción | Consecuencias |
|---|---|
| **Como eventos por copia, igual que los SNV de la matriz, aplicados antes que los eventos directos y en orden decreciente de posición de referencia** | En orden decreciente, cada indel encuentra sus coordenadas vigentes iguales a las de la referencia, porque nada a su izquierda ha cambiado todavía de longitud. No hace falta una segunda aritmética de coordenadas, que S-32 descartó expresamente. La verdad ya sabe publicar inserciones y deleciones por evento (`schemas/truth-v4.md`) |
| Como un evento compartido por todas las copias portadoras del individuo | Un homocigoto tendría un caso con dosis 2 en vez de dos casos con dosis 1. El alelo estructural de la verdad enlaza `piece_links` de «la copia portadora», en singular; no he comprobado que admita varias portadoras de una inserción |
| *(Vista al poner el plan al día, 02/11/2026.)* Como **sustitución de su tramo `REF` en coordenadas de referencia**, con la operación que ya coloca los alelos de microsatélite (`with_current_repeat_allele`, `src/segments.rs:830`) | El orden dejaría de importar. Pero esa operación produce piezas que la verdad y el VCF leen como alelos de repetición; haría falta una clase de pieza nueva y su proyección en la verdad. Más código que la primera opción para el mismo resultado |

**Recomendación: eventos por copia, en orden decreciente.** Los SNV de la
matriz siguen aplicándose como hoy, en el mismo orden, para no mover bytes; los
indels de la matriz van después de ellos y antes de los eventos directos. Los
alelos de microsatélite siguen yendo los últimos, como hoy: se colocan por
coordenadas de referencia sobre el estado ya compuesto, así que un indel de la
matriz a la izquierda de un tracto no los desplaza. Consecuencia en la verdad:
un individuo homocigoto para una deleción de la matriz publica **dos casos
*indel***, uno por copia, cada uno con su evento. Es lo que ya ocurre con dos
deleciones directas iguales en dos fases.

**Lo que hay que comprobar antes de fijarlo** (paso F2.2.14): que el contrato
`truth.jsonl` v4 acepta esos eventos sin cambiar su forma —solo el juez del
conjunto de casos cambia, porque hoy exige un caso SNP por cada fila y una
fila *indel* no lo tiene—. Si la comprobación dice lo contrario, se para y se
informa: la verdad necesitaría un retoque de forma (in situ, por la regla
alfa) y la entrega 2 crece.

### DP-IND-03. Indels de la matriz y eventos directos en la misma secuencia

*Aceptada el 28/10/2026 (primera opción).*

**El problema, que ya costó una ronda entera.** Las inserciones y deleciones
directas se declaran en coordenadas **vigentes** de su copia. Si los indels
de la matriz se aplican antes, esas coordenadas pasan a depender de lo que el
sorteo puso en cada copia, que el usuario no conoce al escribir el TOML.

| Opción | Consecuencias |
|---|---|
| **Rechazar, antes de sortear, las inserciones y deleciones directas en una secuencia donde la matriz activa tenga alguna fila *indel*; y rechazar un SNP directo dentro del `REF` de un locus compuesto que contenga un *indel*** | Determinista: se decide con lo que el usuario escribió y la matriz, sin semilla. El significado de los TOML actuales no cambia. Se pierde la combinación de las dos fuentes en la misma secuencia |
| Aplicar los indels de la matriz **después** de los directos, traduciendo su coordenada de referencia a la vigente de cada copia | Mantiene la combinación, pero introduce la traducción referencia → vigente y una política para cada colisión (deleción directa que borra el locus, inserción directa dentro de una deleción de la matriz) que depende del sorteo |
| Redefinir las coordenadas de los eventos directos como «vigentes sin contar la matriz» | Segunda aritmética de coordenadas; la descartó S-32 |

Los SNP directos siguen permitidos fuera de esos loci porque se anclan a la
referencia. DTC-080 (SNV de la matriz borrado por una deleción directa) sigue
rigiendo en las secuencias sin indels de matriz. **Precisión del 02/11/2026:**
una fila *indel* que un microsatélite absorbe (DP-IND-16) **cuenta igual** para
esta regla. No haría falta —el alelo absorbido se coloca el último, por
coordenadas de referencia—, pero contar «toda fila *indel* de la matriz
activa» se decide mirando solo la matriz, sin depender del catálogo, y la
regla se enuncia en una frase.

### DP-IND-04. Representación y normalización de una fila *indel*

**Recomendación**, que no tiene alternativa razonable salvo en el segundo
punto:

- **Forma VCF anclada.** `position` es la base de anclaje, en base 1 y en
  coordenadas de la **referencia** de la matriz. Deleción: `ref` = ancla +
  bases borradas, `alt` = ancla. Inserción: `ref` = ancla, `alt` = ancla +
  bases nuevas. Cualquier otra forma (complejo, MNP, ancla a la derecha) se
  rechaza.
- **Matriz suministrada: se exige ya normalizada** —alineada a la izquierda y
  mínima—, y una fila que no lo esté se rechaza con un diagnóstico que
  **muestra su forma normalizada**. La alternativa, normalizar al preparar,
  podría fundir en silencio dos filas distintas de la entrada en la misma
  variante. Las herramientas habituales (`bcftools norm -f ref.fa`, que alinea
  a la izquierda contra la referencia; `-m-` solo separa alelos) ya producen
  esa forma.
- **Criterio de normalización, el mismo en todo el proyecto:** una deleción
  de `D` tras el ancla `a` está alineada si `a ≠ último(D)`; una inserción de
  `I` tras el ancla `a`, si `último(I) ≠ a`.
- **Bases.** `ref` y `alt` solo A/C/G/T; ni `N` ni otra letra, ni en la
  suministrada ni en la generada. Es más estricto que REQ-IND-58, que tolera
  `N` dentro de una deleción, y es deliberado: el ancla y la comparación de
  normalización necesitan bases concretas.
- **Bordes**, los de REQ-IND-40/41: la inserción necesita ancla y no puede ir
  tras la última base; la deleción deja al menos una base a cada lado.
- **Longitud**: secuencia nueva entre 1 y umbral − 1. Ver DP-IND-05.
- **Coordenadas.** Toda fila está en coordenadas de la referencia sobre la que
  se preparó la matriz —desde la detección, la **referencia final** (DTC-103)—.
  Las coordenadas vigentes solo aparecen al aplicar el evento a una copia, y
  por DP-IND-02 coinciden con las de referencia en ese instante.

**Consecuencia que conviene ver con la detección (02/11/2026).** Alinear a la
izquierda empuja todo *indel* de un microsatélite hasta su borde izquierdo: la
deleción de una unidad de `(CA)12` queda anclada en la base **anterior** al
tracto. Por eso «tocar» no puede definirse solo con las bases del tracto
(DP-IND-15).

### DP-IND-05. Relación con el umbral configurable

| Opción | Consecuencias |
|---|---|
| **Cada ejecución valida las filas contra su umbral efectivo; la matriz no guarda umbral** | Hoy el umbral es la constante 50. Cuando F6.2 lo haga configurable, una matriz reutilizada con un umbral menor se **rechaza** si tiene una fila igual o mayor —no se reclasifica como estructural—. No hay campo nuevo |
| Registrar en el JSON de la matriz el umbral con que se preparó y exigir igualdad | Una matriz válida dejaría de reutilizarse solo porque cambió un número que no la afecta |
| Fijar 49 como tope duro de la matriz | Contradice REQ-CONF-55, que pide coherencia con el umbral efectivo (REQ-IND-31) |

**Recomendación: la primera**, leyendo el umbral del mismo sitio que ya usa
`SmallIndelLengths` para no crear otra fuente. El parámetro de longitud
máxima del generador (DP-IND-06) se valida contra ese mismo umbral.

**Observación, no comprobada a fondo:** no encontré en `src/application.rs` ni
en `src/small_event_composition.rs` una comprobación del umbral para las
inserciones y deleciones **directas**. Si no la hay, REQ-IND-31 ya no se
cumple hoy para ellas. No es objeto de este plan; se propone como DT-065 en el
registro de deudas (sección 4.3).

### DP-IND-06. Parámetros del generador

**Principio:** lo mínimo útil, y que una configuración sin la tabla nueva
genere exactamente lo de hoy.

Propuesta de tabla opcional `[population_snvs.generate.indels]`:

| Parámetro | Propuesta | Por omisión | Fuente o justificación |
|---|---|---|---|
| Cantidad | El mismo campo que la matriz usa según su `count_mode`: `locus_count` (exacto) o `mean_loci` / `mean_density_per_base` (Poisson). Se hereda `count_mode` del padre | **Sin valor por omisión**: si la tabla existe, el usuario declara la cantidad, como para los SNV | Referencia documental, no valor por omisión: 1000 Genomas fase 3 publicó 84,7 millones de SNP y 3,6 millones de indels cortos ([Nature 2015](https://doi.org/10.1038/nature15393); comprobado en el resumen), unos 4 indels por cada 100 SNV, **infraestimado** porque la sensibilidad para indels de ese proyecto era menor |
| Distribución espacial | Se hereda la del padre (`uniform` o `weighted_regions`, con sus regiones y pesos), **menos los tramos de DP-IND-15** | — | Una sola declaración espacial; separar las dos es ampliación posterior |
| `insertion_fraction` | Probabilidad de que un indel sea inserción | **0,34** (decidido el 03/11; hasta entonces 0,5) | Montgomery 2013, tabla 3: razón deleción:inserción 1,96 → ≈ 0,34. Ver la nota de lectura, abajo |
| Longitud | Geométrica truncada en `[1, max_length]` con parámetro `length_geometric_p` | **`p = 0,30`** (decidido el 03/11; hasta entonces 0,5) | Montgomery 2013, tabla 3: longitud media 3,3 pb → p ≈ 0,30 (P(1)=0,30, P(2)=0,21). El texto no da la proporción de indels de 1 pb |
| `max_length` | Longitud máxima de secuencia nueva | umbral − 1 (49) | REQ-CONF-55 |
| Contenido de la inserción | A/C/G/T uniformes por base; la última, entre las tres distintas del ancla (DP-IND-07) | — | REQ-IND-59 ya exige solo A/C/G/T en inserciones aleatorias |
| Espectro de frecuencias | **El mismo de cada población que usan los SNV** | — | Separarlo no aporta nada que el usuario haya pedido |

**Nota sobre fuentes.** Montgomery y col. (2013) analizan 1,6 millones de
indels de 179 genomas humanos y afirman, en el resumen, que entre el 43 % y el
48 % caen en el 4,03 % del genoma y que el deslizamiento de la polimerasa
explica más de tres cuartas partes ([Genome Research 23:749](https://doi.org/10.1101/gr.148718.112)).
Las cifras de proporción de 1 pb y de inserciones frente a deleciones están en
el texto completo, que **no he leído**. Antes de aprobar el DTC hay que leerlo
y decidir si sustituye los dos valores por omisión anteriores. Mientras tanto,
el plan los marca como convencionales, igual que el plan de microsatélites
hizo con su fracción de duplicados (§2.3, «Por qué no se fija un valor por
defecto»).

**Recomendación:** la tabla anterior. Alternativa más estricta: sin valores
por omisión para `insertion_fraction` ni `length_geometric_p`, obligando a
declararlos. Es más honesta y menos cómoda; la decisión es del responsable.

> **Lectura del texto completo de Montgomery 2013 (03/11/2026, entrega 0).**
> Leído en PMC3638132 (acceso abierto; *Genome Research* 23(5):749–761). Lo que
> da: «Among polarized indels, deletions outnumber insertions by about 2:1
> (r_DI = 1.96 in CEU) (Table 3)» (apartado «Metastable evolutionary dynamics
> of variable homopolymers and tandem repeats»); la tabla 3, solo CEU, da la
> razón deleción:inserción por contexto —1,96 en total, 0,64 en homopolímeros,
> 1,25 en repeticiones en tándem, 2,06 en *hotspots*, 1,39 y 8,44 en las dos
> clases no repetitivas— y la longitud media —3,3 pb en total, 1,6 en
> homopolímeros, 2,2 y 4,5 en las no repetitivas—; y la discusión: «Among indels
> in NR regions, ∼90% are deletions». **Lo que no da: la proporción de indels
> de 1 pb**, que solo aparece como histograma en escala logarítmica (figura 1B),
> sin cifra legible. Las razones son de *indels* **polarizados** respecto del
> estado ancestral (el 49,7 % de los llamados), no respecto de la referencia.
> **Si se tomaran como guía cambiarían los dos valores por omisión:** 1,96
> equivale a una fracción de inserciones de ≈ 0,34, no 0,5, y una media de 3,3
> pb pediría `p ≈ 0,30`, no 0,5 (cuya media es de unas 2 bases). El responsable decidió el 03/11/2026, tras la revisión de la entrega 0,
> **adoptar 0,34 y 0,30** con esos avisos (bloque de decisiones de la sección
> 3); el detalle, con la cita literal, está en DTC-106.

### DP-IND-07. Normalización en el generador y preferencia por homopolímeros

*Aceptada el 28/10/2026 (primera opción), con la razón biológica del
registro.*

| Opción | Consecuencias |
|---|---|
| **Normalizado por construcción en su ancla.** Se eligen anclas sin reemplazo; la inserción sortea su última base entre las tres distintas del ancla; la deleción sortea su longitud **condicionada** a `ref[a] ≠ ref[a+k]`, renormalizando los pesos de las longitudes posibles. Si ninguna longitud lo cumple, el indel es inserción | Cada fila sale ya alineada; como hay un indel por ancla y la forma alineada es única, **no puede haber dos filas iguales** y el modo exacto sigue siendo exacto. Sin desplazamiento ni reintentos. **Sin preferencia por homopolímeros**: cada tramo repetido aporta un ancla, no una por base. Sesgo leve en la última base de la inserción, declarado |
| Sortear libremente y alinear a la izquierda después | Los homopolímeros largos atraen indels en proporción a su longitud, que se parece más a lo real. Pero dos sorteos pueden acabar en la misma variante: hay que fundirlos (el recuento exacto deja de serlo) o reintentar (REQ-IND-56 lo prohíbe) |
| Preferencia explícita por repeticiones | Modelo nuevo de mutación por contexto; sobreingeniería para este encargo |

La infrarrepresentación de los indels en repeticiones queda **declarada** en la
configuración efectiva como limitación, con la cita de Montgomery, y se abre
DTF-068 para la preferencia por contexto.

**Puesta al día de la limitación declarada (02/11/2026).** El registro dice
«mientras no exista el descubrimiento de microsatélites de un genoma
suministrado (F6.4.a)». Ya existe. El texto que se publica debe decir lo que
queda: (1) en un genoma simulado solo varían los tractos plantados, porque la
generación al azar (F6.4.6) no existe; (2) **los tramos repetidos por debajo
del suelo de copias de la detección** —por omisión, homopolímeros de menos de
8 bases y repeticiones de 2 a 4 pb de menos de 6 copias (REQ-REF-39)— no
varían por deslizamiento y el generador no les da preferencia, aunque en datos
reales concentran buena parte de los indels de 1 pb. Lo segundo no lo resuelve
ningún plan en curso; entra en DTF-068.

### DP-IND-08. Solapes en la matriz generada

DTF-039 aplaza la «generación aleatoria de loci multialélicos» porque exige
un espectro conjunto cuyas frecuencias no sumen más de 1. Si el generador
permite que un indel caiga sobre un SNV, crea justo eso.

| Opción | Consecuencias |
|---|---|
| **Permitir solapes.** SNV e indels se eligen con selecciones independientes; cuando caen solapados, el locus compuesto reparte sus frecuencias **por el resto**: recorriendo sus alelos en orden canónico, `af_efectiva_i = af_sorteada_i × (1 − Σ af_efectiva_j, j<i)` | Los solapes aparecen con la frecuencia natural de dos densidades independientes, como pidió el responsable. La suma nunca pasa de 1, no se reintenta ni falla. El primer alelo no se toca; los demás bajan en proporción a lo que ya ocupan los anteriores, que con espectros dominados por frecuencias bajas es casi nada. Se publican la frecuencia sorteada y la efectiva. **Reabre DTF-039 solo para este caso** |
| Excluir los solapes en la generación | DTF-039 intacta; los solapes solo llegan por matriz suministrada. Exige excluir del sorteo de indels los tramos tocados por SNV, que es más código que permitirlos |
| Permitir solapes y fallar si una suma pasa de 1 | Rechazo dependiente de la semilla |

**Recomendación: permitir solapes con reparto por el resto.** Un locus de SNV
solo no se toca, de modo que una matriz generada sin indels da los mismos
bytes. Hay que anotar en DTF-039 que esta parte sale de ella. Con la
detección, los solapes generados nunca alcanzan un microsatélite: los dos
generadores excluyen el catálogo (DP-IND-15).

### DP-IND-09. Versiones de los documentos

*Resuelta el 28/10/2026 por la regla de la etapa alfa (nota de DTC-036): no
hay versiones nuevas, se retoca la actual. Reescrita el 02/11/2026; hasta ese
día proponía la matriz v2, la efectiva y el manifiesto v7 y el general v5,
promovidos por contenido.*

Lo que se retoca in situ, comprobado qué versiones están vigentes (2.3):

- **JSON de la matriz**, `schema_version` `"1"`: el contrato vive en código
  (`src/population_snvs.rs`) y en la especificación (§4.3.1); admite filas
  *indel* sin cambiar de número.
- **Efectiva v4 y v6, y manifiesto general v4 y v6:** los enumerados A/C/G/T
  de las estadísticas por locus y de la auditoría de normalización pasan a
  cadenas de A/C/G/T; se añaden el tramo del locus compuesto, la auditoría del
  reparto por el resto (DP-IND-08) y las limitaciones declaradas del
  generador. Las dos versiones, porque un documento general v2 —sin
  microsatélites— también puede llevar una matriz con *indels* y publica la
  efectiva v4.
- **Documento general v2 y v4:** admiten `[population_snvs.generate.indels]`.
  Se propone **en los dos**, porque lo que distingue v2 de v4 es si se
  declaran microsatélites, no la matriz; así la interfaz no necesita una regla
  nueva para elegir versión.
- **La verdad** no cambia de forma si se confirma DP-IND-02 (paso F2.2.14).
- **Lo que publica el catálogo de microsatélites:** ver DP-IND-20.
- **F5:** ver DP-IND-10.

Consecuencia de la regla alfa que conviene decir: un documento retocado deja de
ser legible por el binario de `v0.2.0-test`. Es lo que la regla acepta.

### DP-IND-10. F5: dónde se declaran los indels y qué se versiona

*Rehecha el 02/11/2026 con la regla alfa. Lo que no cambia: los indels de F5
se declaran en el **perfil**, no en el escenario, porque el perfil ya contiene
la forma estadística (bloques, gaps, espectro, H) y no se edita en Marimo,
mientras que declararlos en el escenario exigiría control en Marimo y
paridad.*

Propuesta común a las dos opciones: un objeto cerrado **opcional**
`indel_sites` en los metadatos del perfil (fracción de sitios *indel*,
`insertion_fraction`, `length_geometric_p`, `max_length`); sin él, F5 hace
exactamente lo de hoy, salvo la huella publicada del catálogo de azar que
explica la tabla siguiente. Los metadatos v1 y v2, la verdad F5 v2, el contrato
`f5-02-sites-v1` (`ref`/`alt` como cadenas) y el documento F5 v5 se retocan
in situ; la verdad F5 admite `case_kind` `indel` además de `snp`.

Lo que la regla alfa no resuelve por sí sola son dos piezas que **no son
esquemas** y cuyo retoque mueve bytes de toda ejecución F5:

| Opción | Consecuencias |
|---|---|
| **(a) Todo in situ.** Las filas de azar nuevas entran en `f5-rng-catalog-v1` y `v2`; la admisión de recursos sigue llamándose `f5-resource-accounting-v9` y gana un término que vale cero sin `indel_sites` | Lo que pide la regla alfa. Cambia la huella del catálogo publicada en **toda** ejecución F5 (`catalog_json`), así que `FROZEN_V1_CATALOG` y las huellas de los dos catálogos en `tests/normative_catalogs.rs` se reescriben tras decidirlo por escrito; las ocho huellas de los TSV y la verdad no se mueven. Un mismo nombre de algoritmo, `v9`, designa dos fórmulas que coinciden sin *indels* |
| (b) Catálogo y admisión nuevos solo con `indel_sites` | Ningún byte F5 se mueve sin *indels*; es lo que se hizo con H. Contradice la letra de la regla alfa y añade una tercera rama a `f5_rng_catalog_for` y otra constante al oráculo |

**Recomendación: (a)**, porque la regla del responsable es retocar en vez de
abrir versiones y su coste es un literal de prueba que se reescribe con
decisión escrita. Si el responsable prefiere que ninguna ejecución F5 cambie de
huella, (b) es igual de viable.

### DP-IND-11. F5: cómo entran los indels en los bloques

*Aceptada el 28/10/2026, con aviso obligatorio.*

- **Sin solapes dentro de un bloque.** La matriz de haplotipos de F5 es
  binaria sitio a sitio; dos sitios solapados exigirían prohibir haplotipos
  con los dos alelos, y eso cambia la búsqueda de DTC-089.
- **Las posiciones no cambian.** El layout y los gaps se sortean exactamente
  como hoy; después, cada sitio decide su clase con un sorteo propio
  (`Bernoulli(fracción)`), en un ámbito nuevo, por sitio.
- **Deleción que cabe.** Su longitud se sortea truncada a lo que cabe sin tocar
  el `REF` del sitio siguiente ni salirse del bloque (`k ≤ s' − s − 1`; en el
  último sitio, `k ≤ fin − s`) y condicionada a la normalización de
  DP-IND-07. Si no cabe ninguna longitud, el sitio es SNV y se cuenta. Con un
  perfil de gaps de 1 no habrá deleciones, y se publica.
- **Inserción**: ancla en el sitio, contenido como en DP-IND-07.
- **Marginales**: el mismo `snp_spectrum.tsv` para los dos tipos de sitio.
- **`r²(d)`**: sin cambio; la distancia es entre anclas y un sitio *indel* es
  bialélico como un SNP.
- **Oráculo**: reimplementa la clase, la longitud y el contenido; una
  transcripción, con la misma salvedad de independencia que DTC-089 ya
  declara para H.
- **Aviso** en la documentación, la configuración efectiva y el manifiesto de
  toda ejecución F5 con *indels*, con el recuento de sitios que quedaron SNV.

F5 no tiene microsatélites (REQ-EVO-74), así que nada de DP-IND-15 a 20 le
alcanza.

### DP-IND-12. Cota del locus compuesto

**El riesgo.** Las estadísticas por locus enumeran todos los genotipos
esperados (`expected_genotypes`, `src/initial_individual_materialization.rs:509`)
y los publican en la configuración efectiva. Con `n` alelos y ploidía `P` son
`C(n+P−1, P)`: con 4 alelos y P = 10, 286; con 20 alelos y P = 10, unos 20
millones de filas en un JSON. Hoy no pasa porque un locus de SNV tiene como
mucho 4 alelos; un locus compuesto encadenado no tiene ese techo.

**Recomendación:** rechazar antes de sortear un locus compuesto cuya
enumeración supere una cota fija de genotipos, con un diagnóstico que nombre
el locus y la cuenta. El valor de la cota se fija en el DTC; el índice de
alelo es `u8`, así que 255 alelos es además un techo duro.

**Precisión del 02/11/2026.** La cota es solo de los loci que siguen en la
matriz. Un locus absorbido por un microsatélite (DP-IND-16) sale de las
estadísticas de la matriz y sus recuentos van con los del microsatélite, que
no enumeran genotipos.

### DP-IND-13. Indel dentro o junto a un microsatélite

**Sustituida por el responsable el 28/10/2026** (registro de arriba): no se
rechaza; forma un solo locus con el microsatélite. La recomendación original
—rechazar un *indel* cuyo `REF` tocara el tracto o la base anterior— queda
como historia. Su desarrollo está en DP-IND-15 a DP-IND-20.

*Lo que decía «Hoy» hasta el 02/11/2026 —«una fila de la matriz se rechaza si
su posición cae dentro del tracto»— ya no es cierto para los detectados: los
retira (2.2).*

### DP-IND-14. Catálogo de ámbitos de azar

*Resuelta el 28/10/2026 por la regla alfa. Reescrita el 02/11/2026; hasta ese
día proponía `subseed-scopes-v11` y fijar al literal `"10"` la versión que
publica el deslizamiento.*

Los ámbitos nuevos del generador (recuento, selección de anclas, clase y
longitud, contenido de inserción) se **añaden como filas a
`catalogs/subseed-scopes-v10.tsv`**, y `SUBSEED_CATALOG_VERSION` sigue en
`"10"`. Consecuencias, comprobadas en el código:

- **Ningún byte publicado se mueve**: la versión que publica el deslizamiento
  (`rng_scope_catalog_version`, 2.3) sigue siendo `"10"`, y la versión del
  catálogo no entra en la derivación de ninguna subsemilla. La contradicción
  C-1 deja de morder aquí; el texto inexacto de la §14.1 del plan de
  repeticiones sigue siendo una corrección aparte.
- **Cambia la huella del fichero** fijada en `tests/subseed_derivation.rs:268-272`,
  que no es un byte publicado: se reescribe con decisión escrita.
- `catalogs/README.md` dice que «cambiar un ámbito, nombre, orden, prefijo,
  causa, material o resultado requiere otra versión». Añadir filas no cambia
  ninguna existente, pero la costumbre hasta hoy fue una versión por
  ampliación: el README gana una nota fechada que remite a la regla alfa.

No hay alternativa que proponer: la decisión ya está tomada y no mueve bytes.

### DP-IND-15. Qué es «tocar» un microsatélite

**Por qué hace falta.** La decisión dice «un *indel* que toque un
microsatélite». El código de hoy mira **una posición** por fila (2.2), que
basta para un SNV y no para un *indel*: por DP-IND-04, la deleción de una
unidad de `(CA)12` queda anclada en la base anterior al tracto, y su posición
cae **fuera**.

Notación: tracto `[s, e)` en base cero y semiabierto; una fila con ancla `a`
cambia la base `a` (SNV), borra `[a+1, a+k]` (deleción de `k`) o inserta entre
`a` y `a+1` (inserción).

| Opción | Qué cuenta como tocar | Consecuencias |
|---|---|---|
| **(a) Cambia una base del tracto o inserta dentro o en uno de sus bordes** | SNV con `a ∈ [s, e)`; deleción con `[a+1, a+k] ∩ [s, e) ≠ ∅`; inserción con `a ∈ [s−1, e−1]` | Captura exactamente lo que altera el tracto, incluida la deleción alineada a la izquierda y la inserción en el borde izquierdo, que cambia el número aparente de unidades. Una variante en la base anterior que no cambia el tracto (un SNV en `s−1`) no toca, como hoy |
| (b) Su intervalo `REF` con ancla se solapa con `[s−1, e)` | Más simple de enunciar | Cuenta como tocar una deleción anclada en `s−2` que solo borra `s−1` y deja el tracto intacto; un SNV en `s−1` tocaría y cambiaría el comportamiento de hoy |
| (c) Solo la posición, como hoy | Ninguna regla nueva | La deleción alineada a la izquierda escapa: con la matriz se aplicaría a unas copias y no a otras, y la cadena de segmentos rechazaría **según el sorteo** (`intact_repeat_interval` se consulta en toda copia, pero solo las portadoras llevan la deleción). Es el defecto que S-32 quería evitar |

**Recomendación: (a)**, enunciada una sola vez y usada por todos: la
retirada provisional y la absorción (DP-IND-16), el rechazo frente a un
declarado con alelos escritos (DP-IND-19) y la exclusión del generador.

**Objeción del responsable y comprobación (03/11/2026).** El responsable
observó que quitar una unidad entera no se distingue de un cambio en el número
de repeticiones, y que solo una deleción que deja una unidad incompleta se ve
como deleción. Es cierto, y es justo lo que hace que la posición sola no baste:
lo que se desliza a lo largo del tracto queda anclado fuera. Comprobado con
`bcftools norm` 1.24 sobre `G(CA)×12T` (tracto en las bases 12–35, `G` en la
11):

| Variante escrita | Normalizada | ¿Posición dentro del tracto? |
|---|---|---|
| Quitar una `CA` entera (escrita en la 19) | `11 GCA→G` | No |
| Insertar una `CA` entera (escrita en la 25) | `11 G→GCA` | No |
| Quitar la primera `C` (base 12) | `11 GC→G` | No |
| Quitar una `C` en medio (base 20) | `19 AC→A` | Sí |

Los cambios de unidades enteras —los más frecuentes en datos reales— son
precisamente los que la regla de la posición no ve; con (a) se ven los cuatro.
La distinción del responsable se recoge en la absorción: una variante de
unidades enteras da un alelo de longitud que el abanico puede contener ya
(DP-IND-18, manda la matriz); una que deja una unidad incompleta da un alelo
impuro nuevo.

**El generador** (DP-IND-06/07) no produce nunca una fila que toque un locus
del catálogo con esta regla: el ancla no puede estar en `[s−1, e)`, y la
longitud de una deleción se condiciona, igual que a la normalización, a no
alcanzar `s`; si no queda ninguna longitud, el *indel* es inserción. El
generador de SNV ya excluye `[s, e)`, que es la misma regla para un SNV. Así
la absorción nunca depende de la semilla: solo la provocan filas
suministradas o reutilizadas.

**Escala.** Con decenas de miles de loci, la clasificación se hace recorriendo
a la vez las filas y el catálogo, los dos ordenados, en tiempo lineal; nunca
cada fila contra cada locus (la lección de las entregas 2 del plan de
detección).

### DP-IND-16. Variantes de la matriz frente a decenas de miles de microsatélites

**El problema.** La regla S-32 (22/09/2026) rechaza todo escenario con una
variante pequeña dentro de un microsatélite, porque el alelo de un
microsatélite describe el tracto de la referencia y su anotación sería falsa si
otra cosa lo tocara. Se pensó para unos pocos loci declarados a mano. Con la
detección hay del orden de 50 000 loci que cubren alrededor del 0,7 % del
genoma (plan de detección, DP-SSR-11). Una matriz suministrada desde un VCF
real tendrá **con seguridad** SNV e *indels* dentro de microsatélites; de los
*indels*, una fracción grande —Montgomery 2013 atribuye al deslizamiento más
de tres cuartas partes— serán precisamente variación de longitud de esos
microsatélites.

| Opción | Qué hace | Consecuencias |
|---|---|---|
| Rechazar (S-32 tal cual) | El escenario no se simula | Con una matriz real, nunca se podría simular. Descartada ya por DP-SSR-11 |
| Retirar el tracto (la regla provisional de hoy, REQ-CONF-143) | El microsatélite queda sin variación; la fila sigue en la matriz | Simple y ya hecho. Pierde precisamente los microsatélites con variación conocida, que son los más interesantes. La decisión del 28/10 la sustituye |
| Recortar el tracto | Se acorta el microsatélite hasta dejar la variante fuera, y el trozo vuelve a pasar los criterios | Conserva las dos cosas, pero parte un tracto real en dos por una variante, y un SNV en medio deja dos medios microsatélites que el modelo de deslizamiento trata como independientes. Código nuevo de recorte que no reutiliza el de solapes (aquel recorta como mucho una unidad) |
| Excluir esas posiciones del generador | Ninguna fila generada cae dentro | Ya hecho para los SNV y propuesto para los *indels* (DP-IND-15). Solo vale para la matriz **generada** |
| **Absorber: la variante pasa a ser un alelo del microsatélite** | El locus del microsatélite gana un alelo cuya secuencia es el tracto de la referencia con la variante aplicada; cada copia lleva uno solo de sus alelos | **Lo decidido** (DP-IND-13 sustituida y DTF-066). Resuelve la objeción de S-32 en vez de esquivarla: la anotación se deriva de la secuencia del alelo, que ya contiene la variante, así que es verdadera por construcción. Es la «consecuencia práctica» que la propia S-32 ofrecía al usuario —expresar la variante como parte de un alelo del locus—, hecha automáticamente |

Por tanto la pregunta abierta no es si absorber, sino **qué pasa en los casos
en que la absorción no cabe**, y qué se hace mientras no exista:

1. **Cuándo cabe.** Un locus compuesto de la matriz (DP-IND-01) es
   **absorbible** si toca exactamente un microsatélite (DP-IND-15) y **todas**
   sus filas cambian solo bases de ese tracto o insertan dentro o en sus
   bordes. Un SNV o una inserción que toca siempre cabe; una deleción cabe si
   lo que borra está entero dentro del tracto.
2. **Cuándo no cabe:** una deleción que borra bases a los dos lados del borde;
   un locus compuesto que además tiene una fila fuera del tracto (por ejemplo,
   un SNV en la base anterior que comparte ancla con una inserción en el
   borde, que DP-IND-01 ya une); un locus compuesto que toca **dos**
   microsatélites (la detección admite tractos que se tocan).

| Opción para los casos que no caben | Consecuencias |
|---|---|
| **(a) Retirar el o los microsatélites tocados**, con la regla y la publicación provisionales de hoy, y dejar la fila como variante ordinaria de la matriz | Determinista, ya existe, no inventa un modelo. Con datos reales afecta a pocos loci (los bordes). La retirada provisional de REQ-CONF-143 sobrevive solo para esto, para los SNP escritos a mano dentro de un detectado (DP-IND-19) y como estado intermedio |
| (b) Rechazar el escenario | Determinista (la matriz suministrada no tiene azar), pero una sola fila de borde en un VCF real bloquea la simulación entera |
| (c) Ampliar el locus del microsatélite para que cubra la fila | Cambia las fronteras que fijó la detección y el identificador, que sale de ellas (DTC-096); un abanico de deslizamiento sobre un tramo que ya no es el detectado |

**Recomendación: absorber cuando cabe; (a) cuando no.** Y como **estado
intermedio** mientras la absorción no esté hecha (entregas 1 y 2 de la sección
6): la retirada provisional de hoy, extendida a las filas *indel* con la regla
de DP-IND-15. Así cada entrega deja un programa coherente y ninguna depende de
la semilla.

**Lo que esto no cambia:** los *indels* **escritos a mano** dentro de un
microsatélite siguen rechazándose en la cadena de segmentos (S-32, segunda
mitad), porque se declaran en coordenadas vigentes; DP-IND-03 ya impide
mezclarlos con *indels* de la matriz en la misma secuencia.

### DP-IND-17. Frecuencias y sorteo del locus absorbido

**El problema.** Un microsatélite tiene un abanico de alelos con frecuencias
`p_j` que suman 1, **las mismas para todas las poblaciones** (2.2), y que
incluye el alelo de la referencia si algún linaje termina en él (REQ-IND-66).
Una fila de la matriz trae frecuencias `f_i,P` **por población**. Juntos tienen
que sumar 1 en cada población, y cada copia tiene que llevar uno solo.

| Opción | Qué hace | Consecuencias |
|---|---|---|
| **(a) La matriz manda en lo suyo; el abanico llena el resto, por población** | En la población `P`, cada alelo absorbido conserva `f_i,P` (ya normalizado por DTC-049) y cada alelo del abanico pasa a `p_j × (1 − Σ_i f_i,P)` | La frecuencia que el usuario suministró sale exacta; la forma del abanico se conserva. Es el «reparto por el resto» de DP-IND-08 con la matriz delante. El locus absorbido tiene frecuencias por población, cosa nueva para un microsatélite |
| (b) Mezcla por producto: cada longitud del abanico con y sin la variante, `f × p_j` | Una variante sobre cualquier fondo de longitud | Más realista para un SNV en un tracto largo, pero exige decidir en qué punto de un alelo más largo o más corto cae la base, multiplica los alelos y no tiene sentido para un *indel*. Sobreingeniería |
| (c) Las frecuencias de la matriz se reparten igual entre poblaciones | Una sola frecuencia por alelo, como el abanico | Tira información que el usuario suministró |

**Recomendación: (a).** Y para el **sorteo**: el del microsatélite
(`draw_repeat_allele_index`, ámbito `initial_repeat_allele` por identificador
del locus y copia, HWE o `F` diploide de DTC-100), con el vector de la
población del individuo. Razones: el identificador del locus sigue siendo la
identidad del sorteo, de modo que añadir un locus o una fila en otro sitio no
mueve a los demás (DTC-096); y el alelo se coloca con la operación que ya
sustituye el tracto por coordenadas de referencia (`with_current_repeat_allele`).
Las filas absorbidas **no** consumen el ámbito `initial_genotype` de la
matriz. Si `Σ_i f_i,P = 1`, el abanico tiene peso cero en esa población, y la
referencia también.

**Limitación que se declara:** el haplotipo que lleva la variante absorbida no
desliza; tiene una sola longitud. Propuesta de DTF-069 para el deslizamiento
sobre ese fondo.

**Nota del 03/11/2026 (entrega 3), decidido por el responsable el
03/11/2026.** (1) **Absorbidos que suman más de 1.** Dos loci compuestos
distintos que caben en el mismo microsatélite se absorben los dos, y sus
frecuencias, normalizadas cada una en su locus, pueden sumar más de 1 en una
población. Los absorbidos de un mismo microsatélite se suman por población con
la regla de DTC-049 (suma compensada y tolerancia efectiva): si la suma cabe en
la tolerancia, se normalizan a 1; si la pasa, el caso cuenta como **«no
cabe»** (DP-IND-16): se retira el detectado y, si el microsatélite es
declarado, se rechaza el escenario con un mensaje que nombra el locus y las
filas. (2) **Abanico vacío** (DP-IND-18): el alelo de la referencia que
completa lo que falta se publica con origen `generated` y frecuencias
declarada y efectiva 0, que es lo que le da el abanico (ningún linaje terminó
en él); el juez que rehace el abanico lo reproduce igual. (3) **Retirada
antes que absorción:** si a un detectado lo tocan a la vez un locus que cabe y
otro que no, se retira, y el que cabía queda como fila ordinaria de la
matriz; la causa publicada nombra la primera fila, por ancla, que no cabe.

### DP-IND-18. Alelo de la matriz idéntico a uno del deslizamiento

**El problema.** Con datos reales es lo normal: la deleción `CA` de un
`(CA)12`, una vez expresada sobre el tracto, es exactamente el alelo `(CA)11`
que el deslizamiento ya genera. La decisión de que el generador evite los
microsatélites se tomó precisamente para no «contar dos veces» la variación de
longitud; con una matriz suministrada, el doble recuento vuelve por esta
puerta. Ningún alelo absorbido puede ser igual al de la referencia (cambia al
menos una base o la longitud).

| Opción | Consecuencias |
|---|---|
| (a) Fundirlos y sumar frecuencias | Doble recuento: la longitud que el dato dice con `f` sale con `f` más un trozo del abanico |
| **(b) La matriz manda en esa secuencia** | El alelo del abanico con la misma secuencia se quita y los demás del abanico llenan el resto (DP-IND-17). La frecuencia de esa longitud es exactamente la suministrada; el deslizamiento sigue aportando las longitudes que el dato no menciona |
| (c) La matriz sustituye todo el abanico en un locus donde trae alguna variación de longitud | Ese locus tiene solo la referencia y los alelos suministrados. Lo más fiel a un VCF que haya genotipado bien el microsatélite; pero contradice «un alelo más» y deja sin deslizamiento a un locus que el usuario no pidió apagar |
| (d) Rechazar | Un VCF real casi siempre lo provocaría |

**Recomendación: (b).** Es la única que respeta la decisión («un alelo más»)
sin contar dos veces la misma longitud. Si el responsable piensa sobre todo en
matrices sacadas de un VCF con microsatélites bien genotipados, (c) es
defendible; podría ser un interruptor futuro, que aquí no se propone.

### DP-IND-19. Qué loci absorben, y el SNP escrito a mano

**Primera parte: qué microsatélites absorben una fila de la matriz.**

| Clase de locus | Opción recomendada | Por qué |
|---|---|---|
| Detectado | Absorbe | Es el caso de la decisión |
| Declarado que hereda o declara deslizamiento | Absorbe, igual que un detectado | Su abanico lo genera el programa como el de un detectado; la única diferencia es que el usuario ajustó parámetros |
| Declarado con **alelos escritos a mano** | **Sigue rechazándose** (S-32), con el diagnóstico de hoy | Absorber obligaría a rebajar frecuencias que el usuario escribió; la vía para él es escribir la variante dentro de un alelo |

La alternativa —absorber también en el de alelos escritos, reescalando sus
frecuencias— es más uniforme y menos respetuosa con lo que el usuario
escribió.

**Segunda parte: un SNP escrito a mano dentro de un microsatélite.** Hoy, dentro
de un detectado lo retira (REQ-CONF-143) y dentro de un declarado rechaza el
escenario (S-32). El registro de DTF-066 dice que el segundo caso **se resuelve
a la vez** que el SNV de la matriz. Pero un SNP escrito a mano no es un alelo
poblacional: va en una copia concreta de un individuo concreto y no tiene
frecuencia, de modo que «forma un solo locus con él» no se traduce
literalmente.

| Opción | Consecuencias |
|---|---|
| (a) Dejarlo como hoy (retirar el detectado; rechazar en el declarado) | Lo más sencillo; **contradice el registro de DTF-066**, así que necesita que el responsable lo confirme |
| **(b) La copia que lleva el SNP escrito toma el alelo de la referencia con el SNP aplicado** | El usuario escribió esa base en coordenadas de la referencia, y el único alelo con esas coordenadas es el de la referencia. El sorteo de esa copia se hace igual (no mueve el azar de nadie más) y se sustituye; el alelo resultante se publica con un origen propio y se cuenta. Distorsiona la frecuencia realizada en tantas copias como SNP escritos haya, publicado. Determinista |
| (c) El SNP se coloca en el alelo sorteado a la misma distancia del inicio del tracto; si el alelo es más corto, se pierde y se cuenta (como DTC-080) | Respeta el sorteo, pero inventa una regla de coordenadas dentro de un tracto de otra longitud, que es justo lo que S-32 quiso evitar |

**Recomendación: (b)**, aplicada a detectados y a declarados con deslizamiento;
en un declarado con alelos escritos, el rechazo de hoy. Es la decisión de este
plan con menos respaldo: por eso va en un paso propio y último de su entrega
(F2.2.28), que se puede dejar fuera sin tocar el resto si el responsable elige
(a).

### DP-IND-20. Publicación y jueces del locus absorbido

**Lo que hay que publicar**, por REQ-MAN-95 (origen por alelo), REQ-MAN-98
(catálogo y alelos de los detectados) y la verdad:

| Pieza | Propuesta | Alternativa |
|---|---|---|
| **La fila de la matriz** | Sigue en el TSV de la matriz, sin cambios: es lo que el usuario suministró | — |
| **El alelo absorbido** | Una fila más en `repeat_alleles.tsv` (detectados) o en `repeat_loci` de la efectiva (declarados), con origen nuevo `population_snvs` y una columna o campo con el identificador de variante de la fila | Una tabla aparte de alelos absorbidos: dos sitios para lo mismo |
| **Frecuencias por población** | **No se publican** como números nuevos: se derivan de la auditoría de normalización de la matriz (por población) y del abanico publicado, con la fórmula de DP-IND-17, que el juez rehace. En la fila del alelo, `declared_frequency` y `effective_frequency` llevan `.` | Una columna `population_id` en `repeat_alleles.tsv`, con una fila por alelo y población: cambia el formato de todas las filas y crece con las poblaciones |
| **La lista de absorciones** | Un apartado `absorbed_variants` en `repeat_catalog.metadata.json`, con el identificador de variante, el locus y la causa, como `retired_tracts` | — |
| **La verdad** | La fila absorbida no tiene caso SNP ni caso *indel*: sus copias aparecen en el caso del microsatélite, con su secuencia | — |
| **El VCF** | La variante sale en el registro del microsatélite, como un alelo más | — |
| **Las estadísticas de la matriz** | Las filas absorbidas salen de las estadísticas por locus de la efectiva | Publicarlas en los dos sitios: dos verdades sobre las mismas copias |

**Jueces que cambian:** el de la verdad (exención de caso SNP para la fila
absorbida), el que rehace el abanico de cada detectado (REQ-VAL-60), el del
catálogo (REQ-VAL-64: cada absorción toca de verdad su locus con la regla de
DP-IND-15 y cabe en él, comprobado contra el FASTA final sin llamar al
productor), y el de la efectiva. Los tres primeros están en la puerta de
cobertura.

**Recomendación:** la columna de propuestas. La regla alfa permite retocar
`repeat_alleles.tsv`, el metadato del catálogo y la efectiva in situ.

**Nota del 04/11/2026, decidido por el responsable el 04/11/2026:** ya no
hay fusión de varios SNP escritos de una copia en un alelo: una copia admite
uno por microsatélite (F2.2.28). El `variant_id` de una fila `direct_event`
nombra un evento por copia que la comparte.

**Nota del 03/11/2026 (entrega 3), decidido por el responsable el
03/11/2026.** (1) **El identificador de variante va en una columna
`variant_id` de `repeat_alleles.tsv` solo cuando la ejecución absorbe algo**
(o publica un alelo del SNP escrito a mano, DP-IND-19), con `.` en las filas
que no lo tienen; sin absorción la tabla conserva sus trece columnas y sus
bytes. El juez del catálogo acepta las dos formas y exige que la columna
aparezca exactamente cuando hay alelos de esos orígenes. (2) **En el JSON**
(`repeat_loci` de la efectiva y del manifiesto general), las frecuencias
declarada y efectiva de un alelo absorbido van como `null`, y en el TSV como
`.`; un campo `variant_id` aparece solo en los alelos absorbidos y en los del
SNP escrito a mano. (3) **El origen del alelo de la referencia con un SNP
escrito a mano** (F2.2.28) se llama `direct_event`, como la fuente de ese
cambio en los tramos retirados. *Consecuencia de la garantía de bytes, anotada
por el implementador:* `absorbed_variants` y las dos limitaciones de la
absorción aparecen en el metadato del catálogo solo cuando hay absorciones,
igual que la columna.

## 4. Cambios previos en los documentos normativos

Redactados como **propuesta**. Se aprueban antes de la entrega 1. El texto
definitivo lo escribe el paso F2.2.13. *Renumerado el 02/11/2026: los DTC
propuestos pasan de 103–105 a 105–107, porque el plan de detección tomó 103 y
104; los REQ-IND-69 a 71 siguen libres.*

### 4.1. Especificación (`especificaciones-0.1.md`)

| Elemento | Hoy | Propuesta |
|---|---|---|
| **ACE-10** | «Los SNV heredables iniciales proceden de una matriz…; *Indels*, variantes estructurales y mutaciones *de novo* pueden indicar cantidad media o densidad» | «Los SNV **y los indels pequeños** heredables iniciales **compartidos por la población** proceden de una matriz poblacional suministrada o generada; su aleatoriedad está en las frecuencias y genotipos. Los indels **privados de un individuo**, las variantes estructurales y las mutaciones *de novo* pueden indicar cantidad media o densidad…» (resto igual) |
| **REQ-IND-04, REQ-IND-09** | Matriz solo para SNV | Añadir «y los indels pequeños poblacionales»; la cantidad media o densidad sigue para los indels privados |
| **REQ-IND-60** | `ALT` A/C/G/T distinto de `REF` A/C/G/T | Una fila es un SNV o un indel pequeño anclado y normalizado (DP-IND-04); secuencia nueva entre 1 y umbral − 1; A/C/G/T; **las filas cuyos `REF` comparten una base forman un locus compuesto** y su suma ALT por población cumple la regla actual |
| **REQ-IND-61** | «F2 genera solo loci bialélicos» | Genera SNV bialélicos y, opcionalmente, indels; los solapes entre clases forman loci compuestos con reparto por el resto (DP-IND-08); ninguna fila generada toca un microsatélite (DP-IND-15) |
| **REQ-IND-62** | Muestreo por locus | Precisar que el locus es el compuesto y que cada copia recibe un único alelo suyo |
| **REQ-IND-63** | Subsemillas listadas | Añadir las del generador de indels |
| **REQ-IND-64** | Exclusión matriz SNV / SNP por cantidad | Añadir que los indels de matriz y los privados por individuo de F6.5.a se decidirán al planificar F6.5.a |
| **REQ-IND-65** | Estadísticas por locus | Por locus compuesto, con alelos como cadenas; sin los loci absorbidos |
| **REQ-IND-66** | El abanico de un microsatélite, con una frecuencia por alelo | En un locus que absorbe filas de la matriz, el abanico llena por población lo que dejan los alelos absorbidos (DP-IND-17) y pierde el alelo de igual secuencia (DP-IND-18) |
| **Nuevo REQ-IND-69** | — | Restricción con eventos directos (DP-IND-03) |
| **Nuevo REQ-IND-70** | — | Variantes de la matriz y microsatélites: qué es tocar (DP-IND-15), absorción cuando cabe y retirada cuando no (DP-IND-16), qué loci absorben (DP-IND-19) |
| **Nuevo REQ-IND-71** | — | Cota del locus compuesto (DP-IND-12) |
| **REQ-CONF-143** | Retirada provisional de un detectado por un SNV suministrado o escrito; tarea DTF-066 | La retirada queda solo para lo que no cabe (DP-IND-16) y, según DP-IND-19, para el SNP escrito a mano; el resto, a REQ-IND-70 |
| **REQ-CONF-128/129** | «matriz de frecuencias SNV» | «matriz de variantes pequeñas»; parámetros de `generate.indels` |
| **REQ-MAN-95** | Origen por alelo: declarado o generado por deslizamiento | Añadir `population_snvs` (y el origen del SNP escrito a mano, según DP-IND-19) |
| **REQ-MAN-98, REQ-VAL-60, REQ-VAL-64** | Catálogo, alelos de los detectados y sus jueces | Absorciones publicadas y juzgadas (DP-IND-20) |
| **REQ-VAL-55, REQ-MAN-91, REQ-UI-14, ACE-116** | SNV | Añadir los indels, el locus compuesto, la normalización y el reparto por el resto |
| **Nuevo ACE-122 (opcional)** | — | Aceptación de la ampliación, si el responsable quiere un criterio propio |
| **Texto de §4.3.1** sobre el TSV, el JSON v1 y `[population_snvs]` | Gramática SNV | Gramática de la fila *indel*, JSON `"1"` retocado, tabla `generate.indels` |
| **REQ-EVO-42** | «Los bloques F5 contienen exclusivamente SNP bialélicos» | «…SNP bialélicos y, si el perfil lo declara, indels pequeños bialélicos no solapados…» |
| **REQ-EVO-74** | «F5 no admite … indels» | Quitar «indels»; «cada bloque contiene al menos dos sitios bialélicos» |
| **REQ-EVO-75** | «marginales SNP» | «marginales por sitio» |
| **REQ-EVO-77** | Siete TSV, verdad v2 | Precisar los retoques in situ de DP-IND-10 |

El nombre `population_snvs` (tabla, ficheros, identificadores de artefacto) se
**conserva**: cambiarlo movería bytes de toda ejecución. El texto normativo
dirá una vez que «la matriz SNV» contiene también indels pequeños.

### 4.2. Decisiones técnicas (`decisiones-tecnicas-0.1.md`)

- **DTC-105 (nueva). Indels en la matriz poblacional:** representación,
  normalización, locus compuesto, reparto de genotipos, aplicación por copia en
  orden decreciente, restricción con eventos directos, cota, documentos
  retocados in situ. Enmienda DTC-052 y DTC-054.
- **DTC-106 (nueva). Generador de indels de la matriz:** parámetros, valores
  por omisión con su fuente (Montgomery 2013, decidido el 03/11/2026), normalización por
  construcción, exclusión de los microsatélites con la regla de tocar, reparto
  por el resto, ámbitos de azar (filas añadidas a v10), limitación declarada.
  Enmienda DTC-071 (filas en v10, nota del README) y DTC-072 (consumidores).
- **DTC-107 (nueva). Indels en F5:** `indel_sites` opcional en el perfil, clase
  por sitio, longitud que cabe, contratos retocados, catálogo y admisión
  según DP-IND-10, oráculo. Enmienda DTC-089, que hoy dice que F5 «rechaza …
  *indels*».
- **DTC-103 y DTC-104** (detección y publicación del catálogo): la retirada
  provisional se reduce a lo que no cabe; el catálogo publica las absorciones;
  la consulta por intervalo es la regla de tocar.
- **DTC-095, DTC-097 y DTC-100:** el abanico de un locus que absorbe filas (sin
  el alelo duplicado, por población), el origen `population_snvs` y el sorteo
  con `F` sobre frecuencias por población.
- **DTC-061**: el conjunto de casos de la verdad (filas *indel* sin caso SNP;
  filas absorbidas sin caso propio).
- **DTC-064/065**: ninguna regla cambia; se añaden al corpus de la puerta
  externa los *indels* de matriz y un locus absorbido.
- **DTC-101**: la batería de parejas finales gana escenarios (pasos F2.2.24 y
  F2.2.27).
- **Sin cambio en DTC-036**: la regla alfa ya cubre los retoques.

### 4.3. Otros documentos

- **Hoja de ruta:** nota de «reapertura acotada» en F2 y en F5, con la forma
  de las de F1 y F4, apuntando a la sección de registro de este plan.
- **Arquitectura:** en §16.4 («Frontera con las variantes pequeñas»), la
  absorción sustituye a la retirada provisional; en el componente de la
  matriz, el locus compuesto.
- **Registro de ampliaciones futuras:** DTF-039 (sale el caso del solape),
  DTF-040 (sale la parte de indels de F5), DTF-066 (se cierra con este plan),
  **DTF-068** nueva (preferencia por contexto repetido, incluidos los tramos
  por debajo del suelo de la detección) y **DTF-069** nueva (deslizamiento
  sobre el haplotipo que lleva una variante absorbida).
- **Trazabilidad:** filas de los REQ nuevos y modificados.
- **Registro de deudas:** **DT-065**, la sospecha de DP-IND-05 sobre el umbral
  de los indels directos. *La deuda que proponía hasta el 02/11/2026 por la
  contradicción C-2 ya no hace falta: la resolvió el plan de detección.*
- `schemas/truth-v4.md`, `schemas/f5-tsv-v1.md`: secciones de lo que cambia.
- `catalogs/README.md`: nota de que v10 se amplió in situ (DP-IND-14).
- Nota en la §14.1 del plan de repeticiones (contradicción C-1), como
  corrección de texto.

## 5. Comprobación de cambios involuntarios

*Reescrita el 02/11/2026. Hasta ese día era una «garantía de compatibilidad»
contra el commit `d101f8f`. Ese commit ya no sirve de base: la detección
cambió a propósito los bytes de todo escenario con microsatélites. Y por la
decisión del 28/10/2026 la huella es una comprobación de cambios
**involuntarios**, no una obligación.*

**Qué se comprueba:** una ejecución que no use *indels* de matriz —ni filas
*indel* en la matriz activa, ni `generate.indels`, ni `indel_sites` en el
perfil de F5— y en la que **ninguna fila suministrada caiga dentro de un
microsatélite** publica los mismos bytes que el **commit base**: el que cierre
la entrega 6 del plan de detección (pendiente de commit el 02/11/2026). Lo
que cambia a propósito se anota y se recongela solo tras decidirlo por
escrito. **Excepción ya decidida:** la huella publicada del catálogo de azar de
F5, que gana filas (DP-IND-10 (a), DTC-107; recongelada a propósito en
F2.2.34), cambia en **toda** ejecución F5, con o sin *indels*, y con ella el
documento F5, la configuración efectiva y el manifiesto de F5.

**Por qué no basta comparar dos ejecuciones del binario nuevo:** esa
comparación es circular. Las huellas nuevas se toman con el binario del commit
base, compilado en un árbol extraído con `git archive` y con su propio
directorio de compilación.

**Escenarios.** Se reutiliza lo que ya existe y se añade solo lo que falta:

1. *(existe)* Los cuatro de `tests/repeat_detection_frozen_identity.rs`:
   referencia simulada con matriz generada; suministrada con matriz
   suministrada y cambios directos; evento técnico sin y con PCR.
2. *(existe)* Los de `tests/repeat_scale_frozen_identity.rs`, con muchos
   microsatélites detectados.
3. *(existen)* F5 con perfil v1 y v2: las ocho huellas y `FROZEN_V1_CATALOG`
   de `tests/f5_publication.rs`. Con DP-IND-10 (a), `FROZEN_V1_CATALOG` y las
   huellas de los ficheros `f5-rng-catalog-v1.tsv` y `-v2.tsv` que fija
   `tests/normative_catalogs.rs` cambian a propósito en el paso F2.2.34.
4. *(existe)* `tests/pcr_frozen_identity.rs`.
5. **Nuevo:** matriz suministrada con un locus bialélico, uno multialélico y
   uno todo-REF, con VCF.
6. **Nuevo:** matriz generada en modo `stochastic`, con `F` diploide y
   regiones ponderadas.
7. **Nuevo:** detección con matriz **generada** (solo SNV): la exclusión del
   generador no puede moverse al añadir la de *indels*.
8. **Nuevo, y cambia a propósito:** detección con una fila **suministrada**
   (un SNV) dentro de un detectado. Hoy lo retira; desde la entrega 3 lo
   absorbe. Se congela para saber **exactamente** qué bytes se mueven en
   F2.2.25–F2.2.26 y por qué, y se recongela con la decisión escrita.

Cada huella cubre **todos** los ficheros publicados (TSV y JSON de la matriz,
configuración efectiva, manifiesto, verdad, VCF e índice, catálogo y alelos de
microsatélites). La prueba se verifica fallando: se muta el orden de las filas
de la matriz en una copia de trabajo y la huella del escenario 5 tiene que
morir.

9. **Nuevo, añadido tras la revisión de la entrega 0:** matriz **reutilizada**
   (`mode = "reuse"`), porque la entrega 1 toca su lector. Una primera
   ejecución prepara un par suministrado con un locus multialélico normalizado
   dentro de la tolerancia; la ejecución congelada lo reutiliza.

*Hecho el 03/11/2026 (entrega 0):* los escenarios 5 a 9 están en
`tests/indel_baseline_frozen_identity.rs`, con VCF comprimido e índice en los
cuatro; el 5 usa además el documento general v2 (efectiva y manifiesto v4) y
ploidía 4, y el 6, recuento Poisson y un espectro suministrado con componente
fijo e intervalos logarítmico y lineal. Literales obtenidos ejecutando el mismo
fichero en un árbol `git archive db96283` con su propio directorio de
compilación. Invertir el orden de las filas mata los cuatro; ignorar `F` mata
solo el 6; quitar la exclusión del catálogo en el generador mata solo el 7
(en su control positivo: se retiran tractos), y cambiar el texto de la causa de
una retirada mata solo el 8. En el 9, invertir el orden de las filas lo mata en
la comparación de huellas (hizo falta poner tres loci en la misma secuencia:
con uno por secuencia sobrevivía); publicar el modo `reused` en vez de `reuse`
lo mata porque la ejecución falla; y saltarse la restauración de las
frecuencias publicadas **no lo mata**, de modo que esa restauración queda sin
vigilar por esta huella. Las huellas SHA-256 de cada mutación están en la
cabecera de la prueba.

## 6. Entregas y pasos

**Orden y por qué.** Primero los contratos y la línea base. Después la ruta
suministrada —que no necesita azar nuevo y permite probar el reparto con
verdad conocida—, con la retirada provisional extendida como estado
intermedio coherente frente a los microsatélites. Después los genotipos, la
verdad, el VCF y las lecturas de los *indels* ordinarios, para que los jueces
ya sepan de *indels* cuando llegue la absorción. **Después la absorción en los
microsatélites** (nueva el 02/11/2026): reutiliza el locus compuesto y los
jueces de la entrega anterior, y es la tarea obligatoria de DTF-066. Después
el generador, que no depende de la absorción porque no toca nunca un
microsatélite. F5 al final porque no depende del resto y es lo más grande. Cada
entrega termina en pausa. *Hasta el 02/11/2026 había cinco entregas tras la 0 y
la regla de microsatélites era un rechazo dentro de la entrega 1.*

Las puertas de `CLAUDE.md` §7 se ejecutan al cerrar cada paso que toque
código; en cada paso solo se nombran las comprobaciones propias. **Toda
regresión se verifica fallando contra la variante defectuosa que se nombra,
mutando una copia fuera del árbol real**, con SHA antes y después.

### Entrega 0 — Documentos y línea base

- ☑ **F2.2.13.** Documentos normativos aprobados y huellas de la línea base
  congeladas. *Redactado y congelado el 03/11/2026; falta la aprobación del
  responsable.* Texto normativo escrito (REQ-IND-69 a 71 y DTC-105 a 107
  nuevos, enmiendas con nota fechada; ACE-122 **no** añadido, por opcional);
  Montgomery 2013 leído (nota en DP-IND-06); DT-065 confirmada ejecutando; las
  huellas de los escenarios 5 a 9 están en `tests/indel_baseline_frozen_identity.rs`,
  obtenidas con `db96283` en un árbol aparte y verificadas mutando (tabla de
  SHA en la cabecera de la prueba).
  - Depende de: cierre de las decisiones de la sección 3; commit de la entrega
    6 del plan de detección.
  - Procede de: decisiones 1–5 del responsable y las del 28/10/2026; sección 4.
  - Cambia: `design/especificaciones-0.1.md`, `design/decisiones-tecnicas-0.1.md`,
    `design/arquitectura-0.1.md`, `design/hoja-de-ruta-0.1.md`,
    `design/registro-ampliaciones-futuras-0.1.md`,
    `design/trazabilidad-requisitos-0.1.md`, `design/registro-deudas-tecnicas-0.1.md`;
    pruebas nuevas de huella (escenarios 5 a 9 de la sección 5; el 9, añadido tras la revisión) con su
    variante defectuosa. Incluye la lectura del texto completo de Montgomery
    2013 que pide DP-IND-06.
  - Se comprueba con: `cargo test --workspace --all-targets --locked` en verde
    con las huellas nuevas; la mutación del orden de filas las hace fallar
    (SHA del fichero mutado antes y después anotados); las huellas se
    obtuvieron con el binario del commit base en un árbol aparte.

> Revisión de la entrega 0: el responsable aprueba el texto normativo.
> **Aprobado el 03/11/2026**, tras una revisión adversarial con dos hallazgos
> medios de texto, ya corregidos, y la verificación del agente raíz.

### Entrega 1 — La matriz admite indels (suministrada y reutilizada)

- ☑ **F2.2.14.** Comprobación previa: la verdad v4 representa los indels de
  matriz sin cambiar de forma.
  - Depende de: F2.2.13.
  - Procede de: DP-IND-02.
  - Cambia: nada del producto; una prueba de exploración que construye a mano
    una copia con un evento *indel* de identificador derivado de la matriz y la
    pasa por el lector y el juez de la verdad.
  - Se comprueba con: la prueba pasa con el esquema actual. **Si no pasa, se
    para y se informa**: DP-IND-02 y la entrega 2 se replantean.
  - *Hecho el 03/11/2026.* **Pasa con el esquema actual: la forma de la
    verdad no cambia.** La prueba (`src/truth_validation/matrix_indel_shape_probe.rs`)
    escribe a mano la verdad de un diploide con un SNV, una deleción de la
    matriz en las dos copias (dos eventos y dos casos *indel*, uno por copia)
    y una inserción en una, todos con procedencia `matrix` y su bloque, y la
    pasa por el esquema externo v4, los dos lectores, el reconstructor —con las
    bases de cada copia calculadas a mano— y el juez del conjunto de casos con
    la matriz. Un control demuestra lo único que cambia: si las filas *indel*
    entraran como loci SNP, el juez pediría para ellas un caso SNP. Como el
    cambio de tipo de las filas obligaba a tocar `MatrixCaseLoci::from_matrix`
    y la proyección de los casos SNP, las dos **ya saltan las filas *indel***
    (la regla de DTC-105); una tercera prueba juzga el mismo documento con los
    loci que `from_matrix` construye desde la matriz preparada con esas tres
    filas. La proyección no la alcanza ninguna ejecución en esta entrega: con
    individuos, la matriz con *indels* se rechaza antes.
- ☑ **F2.2.15.** Analizador y preparación de filas *indel*.
  - Depende de: F2.2.13.
  - Procede de: REQ-IND-60 (enmendado), DTC-105, DP-IND-04/05.
  - Cambia: `src/population_snvs.rs` (gramática de alelo, normalización con
    diagnóstico que propone la forma correcta, bordes, umbral, `N`,
    identificador desde cadenas, orden canónico por bytes).
  - Se comprueba con: pruebas unitarias de cada rechazo; **una matriz solo SNV
    produce el mismo TSV y el mismo identificador de variante que antes**
    (huellas 1 y 5).
  - *Hecho el 03/11/2026.* La fila preparada guarda `ref` y `alt` como
    cadenas y su clase (`MatrixVariantKind`); el código que solo sabe de
    cambios de base pasa por `snv_bases()`, que devuelve `None` en un *indel*,
    de modo que ninguno puede tomarlo por un SNV. El umbral se lee de
    `SmallIndelLengths::default()`. El identificador sale de
    `derive_matrix_variant_id_from_alleles`, del que la versión de dos bytes es
    ahora un caso particular. **Cambio respecto de lo escrito:** los campos
    `expected` y `found` del rechazo por `ref` distinto y los de
    `DuplicateAltPopulation` e `IncompletePopulationCoverage` pasan a cadenas,
    así que su mensaje para un SNV cambia de `65` a `"A"`; no es un byte
    publicado. Las huellas de las cinco pruebas congeladas siguen intactas.
- ☑ **F2.2.16.** Locus compuesto, suma y normalización de frecuencias.
  - Depende de: F2.2.15.
  - Procede de: DP-IND-01 (A1), DP-IND-12, DTC-049.
  - Cambia: `src/population_snvs.rs` (agrupación transitiva por `REF` con
    ancla, auditoría de normalización por locus compuesto, cota del locus).
  - Se comprueba con: fixture **saturado** que contiene a la vez: SNV dentro de
    una deleción, inserción en el ancla de la deleción, una cadena de tres
    filas que solo se unen por transitividad, y dos filas **adyacentes sin
    base común**, que tienen que quedar separadas. Un agrupador sin
    transitividad, o que cuente la adyacencia como solape, falla en un caso
    distinto cada uno.
  - *Hecho el 03/11/2026.* Una sola función agrupa (`composite_locus_keys`),
    usada por la normalización, por `PreparedPopulationSnvs::composite_loci` y
    por el juez de la auditoría. **Decisión menor tomada aquí, que la norma no
    resolvía:** los loci se forman con las filas **activas**; una fila nula en
    todas las poblaciones no une dos loci (su ausencia no puede cambiar qué
    filas comparten copia, y una matriz reutilizada no la lleva), se audita en
    el primer locus activo con el que se solapa y, si no se solapa con
    ninguno, con las nulas que tampoco se solapan con ninguno. Con solo SNV es
    la clave `(posición, ref)` de siempre, con una salvedad que solo afecta a
    tablas que se rechazan igual: dos filas de una misma posición con `ref`
    distintos (una de ellas no coincide con la referencia) caen ahora en un
    mismo grupo, y la suma puede rechazarlas antes que el `ref`. La cota (10 000 genotipos y 255
    alternativos, en el mismo método) se juzga **antes de sortear**, con la
    ploidía de cada población inicial; sin individuos no hay nada que
    sortear.
- ☑ **F2.2.17.** JSON de la matriz retocado in situ, reutilización y su juez.
  - Depende de: F2.2.16.
  - Procede de: DP-IND-09 (regla alfa).
  - Cambia: `src/population_snvs.rs` (metadatos `"1"` con filas *indel*;
    `validate_reusable_population_snvs*` las acepta y juzga), la descripción
    de §4.3.1, `scripts/guard-coverage-baseline.tsv` (fila de
    `src/population_snvs.rs`, las dos columnas).
  - Se comprueba con: una matriz con *indels* preparada en una ejecución se
    reutiliza en otra con los mismos bytes; un metadato con una fila *indel*
    desalineada se rechaza al reutilizar; `./scripts/check-guard-coverage.sh
    <dir-nuevo>` sin regresión.
  - *Hecho el 03/11/2026.* En la auditoría, cada grupo es un locus
    compuesto por población: `position` es la primera base del tramo y `ref`
    la referencia del tramo entero; un valor cuya fila no empieza ahí con ese
    `ref` lleva además los suyos. Lo juzgan el lector de la reutilización
    (incluida la forma de las filas nulas, que el TSV no lleva, y que cada
    grupo sea el locus de sus filas) y, en su forma, `validate_serialized_normalization_audit`
    de `src/results.rs`. **Cambio respecto de lo escrito:** como una
    ejecución **sin individuos** con una matriz con *indels* publica esa
    auditoría en la configuración efectiva y en el manifiesto, los esquemas
    efectiva v4 y v6 y manifiesto v4 y v6 se retocan ya aquí (en
    `normalization_audit_group.ref` y `normalization_audit_value`), y no en la
    entrega 2; las estadísticas por locus siguen en A/C/G/T porque solo existen
    con individuos. Las dos pruebas que congelan los esquemas heredados
    (`tests/repeat_locus_contract.rs` y `tests/f5_0_1_config_admission.rs`)
    recongelan con nota las huellas de la efectiva v4 y el manifiesto v4, como
    DTC-105 decide.
- ☑ **F2.2.18.** Regla única de «tocar» y estado intermedio frente a los
  microsatélites.
  - Depende de: F2.2.16.
  - Procede de: DP-IND-15 (según), DP-IND-16 (estado intermedio), S-32,
    REQ-CONF-143.
  - Cambia: una sola función de clasificación (fila o locus compuesto frente
    al catálogo, recorriendo los dos ordenados) junto a `ExcludedIntervals` en
    `src/population_snvs.rs` o en el módulo que la arquitectura asigne;
    `EffectiveConfig::with_retired_repeat_loci` (`src/application.rs`) y
    `admit_repeat_loci_against_small_variants` (`src/execution.rs`) pasan a
    usarla en vez de la posición; la reconstrucción del juez físico en
    `src/results.rs`, en el mismo orden.
  - Se comprueba con: la deleción de una unidad de un `(CA)n` detectado,
    anclada en la base anterior, **retira** el locus (hoy escaparía); la misma
    fila dentro de un **declarado** se rechaza con **dos semillas** y el mismo
    diagnóstico; un SNV en la base anterior **sigue admitiéndose** y no retira
    nada (comportamiento conservado); una inserción anclada en esa base sí
    toca. **Debe fallar contra:** clasificar por la posición de la fila;
    contar como tocar la base anterior para un SNV. Huella 7 intacta.
  - *Hecho el 03/11/2026.* La regla es `CatalogVariant::touches` y la
    clasificación `variants_touching_tracts` (`src/population_snvs.rs`), que
    ordena las variantes por ancla una vez y mira para cada tracto solo la
    ventana de anclas que podría tocarlo. Sustituye los dos recorridos por
    posición de la retirada y de la admisión frente a los declarados; el
    generador conserva su exclusión de `[inicio, fin)`, que es la misma regla
    para un SNV. El juez del catálogo (`src/repeat_catalog_validation.rs`)
    juzga la variante de cada retirada con **su propia** transcripción de la
    regla, y una prueba cruza las dos en cada borde. La causa publicada de un
    SNV no cambia (huella 8 intacta); la de un *indel* dice «toca el tracto».
    **Lo que esta entrega no puede ejercitar de extremo a extremo:** ninguna
    ejecución publica una retirada por un *indel*, porque sin individuos los
    detectados se descartan por no tener copias y con individuos la matriz con
    *indels* se rechaza antes de sortear; la retirada se prueba recorriendo
    por la biblioteca las mismas etapas que `run`, y el rechazo del declarado,
    por `run`.
- ☑ **F2.2.19.** Eventos directos frente a la matriz con *indels*.
  - Depende de: F2.2.16.
  - Procede de: DP-IND-03, REQ-IND-69 nuevo.
  - Cambia: admisión de `[[direct_events]]` contra la matriz
    (`src/execution.rs` o `src/application.rs`).
  - Se comprueba con: una inserción directa en una secuencia con una fila
    *indel* se rechaza con dos semillas; en otra secuencia se admite; un SNP
    directo dentro del `REF` de un locus compuesto con *indel* se rechaza y
    fuera de él se admite.
  - *Hecho el 03/11/2026.* `admit_direct_events_against_matrix_indels`
    (`src/execution.rs`), en la frontera previa de `validate` y `run`. La
    tercera regla de REQ-IND-69 (un SNP dentro de un microsatélite que haya
    absorbido un *indel*) espera a la absorción. «Se admite» se comprueba
    como que el rechazo que llega después es el del estado intermedio, no el
    de esta regla.
  - **Estado intermedio de la entrega (03/11/2026).** Hasta la entrega 2, una
    ejecución con alguna fila *indel* en la matriz activa **y con
    individuos** se rechaza antes de sortear, después de las cotas, con un
    diagnóstico que dice que la aplicación llega en la entrega 2
    (`admit_matrix_indels_before_sampling`). Sin individuos, la matriz se
    prepara, se publica y se reutiliza. Las rutas de sorteo, estadísticas,
    verdad y aplicación de SNV rechazan además por su cuenta una fila *indel*
    si alguien las llama directamente.

> Revisión de la entrega 1: la matriz con indels se prepara, se reutiliza y
> se rechaza o retira donde debe, sin depender de la semilla; las huellas sin
> indels siguen en su sitio.

### Entrega 2 — Genotipos, copias, verdad, VCF y lecturas

> **Nota del 03/11/2026 (cierre de la entrega 1).** Dos caminos de la entrega
> 1 no los recorre ninguna ejecución hasta que haya individuos con indels, y
> esta entrega debe ejercitarlos y verificarlos mutándolos: (1) la
> reconstrucción de una retirada por *indel* dentro del juez de los recursos
> publicados (`src/results.rs`); con «reconstruir las filas como SNV», la
> batería entera sobrevivía; (2) la exclusión de las filas *indel* al
> proyectar los casos SNP de la verdad (`src/truth_projection.rs`). Las redes
> de seguridad que rechazan un *indel* en los consumidores de solo SNV
> (`IndelRowNotYetSampled`, `IndelMatrixRow`) dejan de tener sentido o se
> retiran aquí.
>
> *Cumplida el 03/11/2026:* los dos caminos los recorren ya ejecuciones con
> individuos y se verificaron mutándolos (tabla de mutaciones al final de
> `tests/population_indel_genotypes.rs`); `IndelRowNotYetSampled` y el
> rechazo del estado intermedio se retiraron, y `IndelMatrixRow` se conserva
> anotada como inalcanzable desde una ejecución.

- ☑ **F2.2.20.** Sorteo del locus compuesto y aplicación a las copias.
  - Depende de: F2.2.14, F2.2.18, F2.2.19.
  - Procede de: REQ-IND-62 (enmendado), DP-IND-01/02.
  - Cambia: `src/initial_genotypes.rs` (locus compuesto, componentes del
    ámbito con el tramo), `src/initial_individual_integration.rs` y
    `src/small_event_composition.rs` (eventos *indel* de matriz por copia,
    después de los SNV de matriz y en orden decreciente de posición).
  - Se comprueba con: (a) ninguna copia lleva dos alelos de un locus: fixture
    saturado con dos alelos de frecuencia 0,5 cada uno, ploidía 10 y muchos
    individuos, donde un sorteo independiente produciría copias dobles casi
    con certeza; (b) **orden de aplicación**: varias filas *indel* fijadas
    (`alt_af = 1`) en la misma secuencia, una inserción a la izquierda de una
    deleción, y la secuencia de cada copia comparada con una reconstrucción
    **escrita en la prueba** desde las filas; con orden creciente, la
    deleción cae desplazada y la prueba muere; (c) las probabilidades
    genotípicas esperadas publicadas se comparan con las fórmulas de
    REQ-EVO-47/48 calculadas en la prueba, no con el productor; (d) con
    detección, un *indel* fijado a la izquierda de un microsatélite no impide
    colocar sus alelos (los alelos se colocan por coordenadas de referencia).
  - *Hecho el 03/11/2026.* El sorteo recorre los loci compuestos de
    `composite_loci`: el ámbito lleva la primera base del tramo, su `REF` y
    los alelos **expresados sobre el tramo** (`allele_over_span`), y las filas
    van en un orden canónico único (`canonical_row_order`: posición, `ref`,
    `alt`, identificador), el mismo en el sorteo, las frecuencias, las
    estadísticas y la verdad; en un locus de SNV todo es lo de siempre, y las
    huellas sin *indels* no se mueven. `allele_frequencies_for_rows` busca el
    grupo de la auditoría por el tramo. La integración aplica los SNV de la
    matriz como siempre y los *indels* como inserción o deleción por copia con
    la procedencia nueva `ModificationOrigin::Matrix` (fila, población y
    fuente), ordenados por secuencia, copia y ancla decreciente; la verdad los
    publica con procedencia `matrix` y su bloque, la forma que fijó F2.2.14.
    Se retiran el rechazo del estado intermedio (`admit_matrix_indels_before_sampling`
    conserva solo las cotas) y la red `IndelRowNotYetSampled`; la de
    `SnpApplicationError::IndelMatrixRow` se conserva, anotada como
    inalcanzable desde una ejecución, porque `from_population_matrix` es
    pública y acepta cualquier fila. **Decisión menor:** un locus con algún
    *indel* no registra alelos esperados para las restricciones SNP escritas a
    mano, porque REQ-IND-69 ya rechaza antes un SNP escrito dentro de él.
    Pruebas en `tests/population_indel_genotypes.rs`; (a) con una deleción de
    tres bases y un SNV en su ancla, (b) con cinco filas fijadas de cuatro a
    ocho bases sin repeticiones, (c) con `F = 0,3` en un diploide y
    Hardy-Weinberg en un tetraploide, y una prueba más que reproduce cada copia
    desde las primitivas públicas de azar con el tramo en los ámbitos.
- ☑ **F2.2.21.** Estadísticas por locus compuesto y esquemas retocados.
  - Depende de: F2.2.20.
  - Procede de: REQ-IND-65, REQ-MAN-91, DP-IND-09.
  - Cambia: `src/initial_individual_materialization.rs` (observación del
    alelo sobre el tramo), `src/results.rs` (su juez),
    `schemas/effective-config-v4.schema.json`,
    `schemas/effective-config-v6.schema.json`,
    `schemas/manifest-general-v4.schema.json`,
    `schemas/manifest-general-v6.schema.json` (cadenas en lugar del enumerado
    de una base, tramo del locus compuesto), baseline de la puerta de
    cobertura para `src/results.rs`.
  - Se comprueba con: el validador externo de esquemas acepta una ejecución
    con *indels* en las cuatro combinaciones (general v2 y v4, efectiva y
    manifiesto) y rechaza una cadena con `N`; las huellas sin *indels* no se
    mueven; `check-guard-coverage.sh` sin regresión.
  - *Nota del 03/11/2026 (entrega 1):* la parte de estos cuatro esquemas que
    toca la auditoría de normalización (`normalization_audit_group.ref` y
    `normalization_audit_value`) ya se retocó en F2.2.17; aquí queda la de las
    estadísticas por locus.
  - *Hecho el 03/11/2026.* Cada locus de las estadísticas es un locus
    compuesto: `position_1based` es la primera base del tramo, `ref` su
    referencia entera y cada alelo se publica **sobre el tramo**; no se añade
    ningún campo (el tramo se lee de `position_1based` y `ref`), así que un
    locus de SNV publica los mismos bytes. Un locus de SNV se observa como
    siempre, por su base; uno con *indel*, por lo que la copia lleva en el
    tramo de la referencia (`observed_reference_span`, `src/materialization.rs`),
    comparado con el alelo de cada fila sobre el tramo. Los cuatro esquemas
    cambian `ref` y `allele` de las estadísticas del enumerado de una base a
    `^[ACGT]+$`, y el juez de su forma en `src/results.rs` igual; recongeladas
    con nota, por la regla alfa (DTC-105), las huellas de la efectiva v4 y del
    manifiesto v4 en `tests/repeat_locus_contract.rs` y
    `tests/f5_0_1_config_admission.rs`. Dos casos de
    `the_statistics_loci_are_judged` cambian con nota: un `ref` de dos letras
    ya no es inválido por su forma (lo rechaza la coherencia con el alelo de
    referencia) y el alelo de dos letras se sustituye por el vacío. **Lo que
    se ejercita también con el validador externo:**
    `the_four_schemas_accept_composite_statistics_and_reject_an_n` publica con
    un documento general v2 (efectiva y manifiesto v4) y con uno v4 con
    microsatélites (los dos v6, porque sin loci de repetición el manifiesto
    sigue en v4) y exige que el validador de Python acepte los cuatro y
    rechace una `N` en el `ref` del tramo y en un alelo. La puerta de cobertura
    no cambia: `src/results.rs` sigue en 743 comprobaciones y 154 sin
    disparar (las dos guardas tocadas son las mismas, con otra regla de
    forma), y la línea base no se toca.
  - *Corrección del 03/11/2026, tras la revisión adversarial de la entrega
    (hallazgo medio):* una deleción anclada en la **última base** de un
    microsatélite (`820 AGTC>A` tras un `(CA)10` en 801-820) no lo toca por la
    regla de REQ-IND-70, de modo que el microsatélite conserva sus alelos;
    pero la observación del tramo del locus veía el alelo de repetición
    pisando su ancla y rechazaba la ejecución entera. Ahora, si el ancla cae
    dentro de un alelo de repetición, el alelo del locus es lo que la copia
    lleva **tras el ancla** (forma VCF anclada, REQ-IND-60: el ancla no es
    parte del cambio), y las estadísticas publican lo mismo que en cualquier
    locus: `ref` del tramo y alelos sobre el tramo (`AGTC`, `A`), con los
    recuentos de lo que las copias llevan detrás. Es la única forma de fila
    con ese problema: un SNV o una inserción en la última base, o una
    deleción que borre una base del tracto, lo tocan. La regla de tocar no
    cambia. Lo prueba
    `a_deletion_anchored_on_the_last_base_of_a_microsatellite_is_counted_after_its_anchor`,
    con el tracto detectado y declarado. En la misma ronda, dos hallazgos
    menores: una prueba fija el orden canónico «posición, `ref`, `alt`» con una
    inserción y una deleción en la misma ancla, y la verdad comprueba la
    población del bloque `matrix` de cada deleción con dos poblaciones.
- ☑ **F2.2.22.** Juez de la verdad: filas *indel* y conjunto de casos.
  - Depende de: F2.2.20.
  - Procede de: DTC-061 (enmendado), `schemas/truth-v4.md`.
  - Cambia: `src/truth_validation.rs` (una fila *indel* no tiene caso SNP; un
    caso SNP en una posición que comparte con una fila *indel* toma solo los
    alternativos de las filas SNV), `schemas/truth-v4.md`, baseline de los
    módulos `src/truth_validation.rs` y `src/truth_schema.rs`.
  - Se comprueba con: mutación que quita la exención «fila *indel* sin caso
    SNP» → la prueba muere; mutación que deja entrar la fila *indel* en los
    alelos del caso SNP → otra prueba muere.
  - *Nota del 03/11/2026 (entrega 1):* la exención ya está en
    `MatrixCaseLoci::from_matrix` y en la proyección de los casos SNP, porque
    el cambio de tipo de las filas obligaba a tocarlas; la ejercita
    `the_case_loci_of_a_prepared_matrix_skip_its_indel_rows`
    (`src/truth_validation/matrix_indel_shape_probe.rs`). La de la proyección
    no la alcanza ninguna ejecución hasta que existan individuos con
    *indels*.
  - *Hecho el 03/11/2026.* El código ya estaba; ahora lo recorren las
    ejecuciones con individuos y se verificó mutándolo (tabla de mutaciones
    de `tests/population_indel_genotypes.rs`). `schemas/truth-v4.md` dice ya
    «un caso SNP por cada fila SNV» y la regla de las filas *indel*. Las
    cifras de cobertura de `src/truth_validation.rs` (121/32) y
    `src/truth_schema.rs` (70/8) no cambian.
- ☑ **F2.2.23.** VCF y juez externo.
  - Depende de: F2.2.22.
  - Procede de: DTC-064/065/066.
  - Cambia: corpus de `src/vcf_semantic_validation.rs` y de las pruebas con
    `bcftools` 1.24 y `tabix` 1.24.
  - Se comprueba con: (a) un *indel* de matriz aislado publica en el VCF
    exactamente su fila (`POS`, `REF`, `ALT`) —oráculo independiente, porque
    la matriz se escribe en la prueba—; (b) `bcftools norm` no altera el
    fichero; (c) el locus compuesto sale en un registro fundido y el juez
    reconstruye cada copia desde el `GT`. Comprobar antes que `bcftools` y
    `tabix` del camino de búsqueda son 1.24.
  - *Hecho el 03/11/2026*, con `bcftools` 1.24 y `tabix` 1.24 comprobados.
    **Cambio respecto de lo escrito:** el VCF no necesitó cambios (se proyecta
    desde la verdad), y las pruebas van en `tests/population_indel_genotypes.rs`
    y no en el corpus de `src/vcf_semantic_validation.rs`: cinco filas
    aisladas salen en cinco registros con su `POS`, `REF` y `ALT`; el locus
    compuesto sale en un registro fundido; las copias reconstruidas desde el
    `GT` son las de la verdad; `bcftools norm` no cambia ningún registro; y el
    juez semántico acepta el publicado y rechaza un `GT` alterado. El VCF
    comprimido con `tabix` no se probó con *indels* de la matriz: su
    compresión no depende de lo que contienen los registros.
- ☑ **F2.2.24.** Batería de parejas finales contra la verdad.
  - Depende de: F2.2.23.
  - Procede de: DTC-101.
  - Cambia: `tests/final_pairs_against_truth.rs` y, si hace falta,
    `tests/final_pairs_oracle/` (que el 02/11/2026 tienen cambios sin commit de
    la entrega 6 de la detección: se parte del commit de esa entrega).
  - Se comprueba con: dos escenarios nuevos —diploide con *indels* de matriz
    suministrada y errores de secuenciación; tetraploide con un locus
    compuesto saturado (SNV dentro de una deleción en copias distintas)—. Cada
    uno exige que el oráculo **haya visto** una pareja que cruza un *indel* de
    matriz; sin esa exigencia, un escenario cuyas lecturas no tocaran el
    *indel* pasaría sin probar nada.
  - *Hecho el 03/11/2026.* El oráculo cuenta las parejas con alguna lectura
    que lee bases insertadas por la matriz (`matrix_insertion_pairs`) o que
    cruza la junta de una deleción de la matriz (`matrix_deletion_pairs`),
    reconociéndolas por la procedencia `matrix` de la verdad. El diploide
    exige las dos; el tetraploide, con la deleción `1500 ATGCCAGTTAC>A` y el
    SNV `1504 C>G` a 0,5 cada uno, exige el cruce de la deleción y bases de
    SNV leídas.

> Revisión de la entrega 2: revisión adversarial única de la ruta
> suministrada (regla de corte de `CLAUDE.md` §4).

### Entrega 3 — Los microsatélites absorben las variantes de la matriz (DTF-066)

*Nueva el 02/11/2026. Sustituye, para lo que cabe, la retirada provisional
que la entrega 1 dejó como estado intermedio.*

- ☑ **F2.2.25.** Locus absorbido: alelos, frecuencias y sorteo.
  - Depende de: F2.2.18, F2.2.20.
  - Procede de: decisión del 28/10 sobre DP-IND-13; DTF-066; DP-IND-16, 17, 18
    y 19 (primera parte) (según).
  - Cambia: la clasificación de F2.2.18 distingue «cabe» de «no cabe» y va
    junto a la retirada, **antes** de generar los abanicos; un paso nuevo en
    `resolve_repeat_catalog` (`src/execution.rs`), **después** de generarlos
    —quitar el duplicado exige que el abanico exista—, que añade a cada locus
    absorbente sus alelos (tracto de la referencia con la variante aplicada),
    quita del abanico el de igual secuencia y fija las frecuencias por población,
    con la referencia completando lo que falte si el abanico queda vacío;
    `src/application.rs` (alelos con origen `population_snvs`),
    `src/repeat_genotypes.rs` (vector por población), la preparación de la
    matriz (las filas absorbidas no se sortean como loci de la matriz).
  - Se comprueba con: (a) fixture **saturado**: un detectado con un SNV
    absorbido de frecuencia 0,5 en una población y 0 en otra, y una deleción
    de una unidad idéntica a un alelo del abanico; la frecuencia realizada por
    población se compara con la fórmula de DP-IND-17 **calculada en la
    prueba**; ninguna copia lleva dos alelos del locus; **debe fallar
    contra:** sumar frecuencias en el alelo duplicado; repartir con el vector
    común de todas las poblaciones; sortear la fila absorbida además como
    locus de la matriz. (b) Una deleción que borra a los dos lados del borde y
    un locus compuesto que toca dos tractos **retiran**, con dos semillas.
    (c) La huella 8 cambia y la 7 no.
  - *Hecho el 03/11/2026.* La clasificación es `with_retired_repeat_loci`
    (`src/application.rs`), que ahora recibe la matriz entera y juzga por
    locus compuesto (`CatalogVariant::fits`, nuevo junto a `touches`); el
    reparto, `with_absorbed_repeat_alleles`, entre generar y la regla final de
    la PCR, en `resolve_repeat_catalog` y en la reconstrucción del juez de los
    recursos publicados. Los absorbidos van **detrás** del abanico, en el orden
    canónico de la matriz; el locus guarda un vector por población que usa el
    sorteo del microsatélite (`allele_weights`), y la matriz marca las filas
    absorbidas (`with_absorbed`), que no se sortean, no tienen caso propio en
    la verdad y no entran en las estadísticas; su TSV, su JSON y su huella
    canónica no cambian. Pruebas: `tests/population_indel_absorption.rs`.
    *Nota (implementador):* la cota de 10 000 genotipos (REQ-IND-71) se mira
    ya sin los loci absorbidos, como pide la norma; y lo que la entrega 1
    probaba como retirada por `800 GCA>G` (`tests/population_indel_matrix.rs`,
    `tests/population_indel_genotypes.rs`, `tests/repeat_detection_run.rs`,
    `tests/repeat_catalog_validation.rs`) pasa a absorberse, y las retiradas se
    prueban con lo que no cabe (una deleción que cruza el borde, o SNV que
    caben y suman más de 1).
- ☑ **F2.2.26.** Publicación y jueces del locus absorbido.
  - Depende de: F2.2.25, F2.2.22.
  - Procede de: DP-IND-20 (según), REQ-MAN-95, REQ-MAN-98, REQ-VAL-60,
    REQ-VAL-64, DTC-061.
  - Cambia: `src/results.rs` (`repeat_alleles.tsv` con el origen nuevo y el
    identificador de variante; `absorbed_variants` en el metadato del
    catálogo; estadísticas de la matriz sin las filas absorbidas),
    `schemas/repeat-catalog-metadata-v1.schema.json`, esquemas de la efectiva
    v6 y del manifiesto v6 (alelo declarado con origen nuevo),
    `src/repeat_catalog_validation.rs`, el juez que rehace el abanico,
    `src/truth_validation.rs` (fila absorbida sin caso propio); baseline de la
    puerta de cobertura de los módulos tocados.
  - Se comprueba con: el juez del catálogo rehace con aritmética propia,
    contra el FASTA final, que cada absorción toca y cabe; **debe fallar
    contra:** un productor que publique una absorción de una fila que no
    toca; un juez de la verdad que exija caso SNP a la fila absorbida (la
    batería lo rechaza); `check-guard-coverage.sh` sin regresión.
  - *Hecho el 03/11/2026.* `repeat_alleles.tsv` con la columna `variant_id`
    solo cuando hay alelos absorbidos o `direct_event`; `absorbed_variants` y
    `absorption_limitations` en el metadato solo con absorciones (nota del
    03/11 en DP-IND-20). El juez del catálogo
    (`check_matrix_against_catalog`) rehace con aritmética propia los loci
    compuestos, la regla de tocar y la de caber, la suma por población con
    Neumaier escrita allí y el alelo de cada absorción contra el FASTA final;
    exige además que toda fila que toca un locus publicado esté absorbida en
    él, y que una retirada por una fila que cabe solo pueda deberse a que lo
    que cabe pasa de 1. El juez del abanico (detectados y declarados) quita él
    mismo el duplicado (`fan_after_absorption`). *Nota (implementador):* el
    juez de la verdad no lee el metadato: el conjunto de filas absorbidas lo
    rehace la reconstrucción del juez de los recursos publicados con la
    clasificación del productor, como el resto del catálogo; el juez
    independiente del catálogo es el que no llama al productor.
- ☑ **F2.2.27.** VCF y parejas finales con un locus absorbido.
  - Depende de: F2.2.26, F2.2.24.
  - Procede de: DTC-064/065/066, DTC-101.
  - Cambia: corpus del juez semántico del VCF y de la puerta externa;
    `tests/final_pairs_against_truth.rs`.
  - Se comprueba con: el registro del microsatélite lleva el alelo absorbido
    y `bcftools` 1.24 lo da por bueno; un escenario de la batería exige que el
    oráculo haya visto una pareja sobre un tracto con un alelo absorbido.
  - *Hecho el 03/11/2026.* El VCF y su juez semántico no necesitaron código:
    el alelo absorbido es un alelo de repetición más. *Nota (implementador):*
    `bcftools norm` recorta lo común con la referencia, de modo que un
    registro bialélico del microsatélite con el SNV absorbido sale como el SNV
    de la 810; la prueba acepta las dos formas. El oráculo de la batería gana
    `repeat_bases_by_allele`, y el escenario
    `absorbed_and_direct_event_microsatellite_alleles_match_the_truth` exige
    haber leído un alelo absorbido y uno `direct_event`.
- ☑ **F2.2.28.** SNP escrito a mano dentro de un microsatélite.
  - Depende de: F2.2.26.
  - Procede de: DTF-066 (registro); DP-IND-19, segunda parte (según).
  - Cambia: con la opción (b), la colocación del alelo de esa copia y su
    publicación; con la opción (a), solo el texto normativo y este paso se
    cierra sin código.
  - Se comprueba con: un SNP escrito en un detectado y otro en un declarado
    con deslizamiento: la copia lleva el tracto de la referencia con la base
    cambiada en la verdad, el VCF y las lecturas; el escenario no se rechaza
    con ninguna de dos semillas; en un declarado con alelos escritos, el
    rechazo de hoy.
  - *Hecho el 03/11/2026 con la opción (b).* `with_direct_event_repeat_alleles`
    añade al locus un alelo `direct_event` por secuencia distinta, con peso
    cero en todos los vectores (el sorteo de todas las copias es el de antes;
    un peso cero al final no cambia el sorteo categórico), y la copia lo toma
    en vez del sorteado; el cambio de base no se aplica además suelto. Dentro
    de un microsatélite con un *indel* absorbido se rechaza (REQ-IND-69).
    **Decidido por el responsable el 04/11/2026:** una copia admite **como
    mucho un SNP escrito a mano por microsatélite**; dos o más en la misma
    copia y el mismo microsatélite se rechazan antes de simular, con un
    mensaje que nombra el locus, la copia y los eventos. La copia que lleva el
    alelo `direct_event` lo atribuye en la verdad a su evento: procedencia
    `explicit` con el `event_id` del SNP, en la pieza vigente y en el evento
    de historial `repeat_allele` (el alelo sorteado sigue con la procedencia
    `random` del locus, y el absorbido también); el juez de la verdad exige
    que evento y fuente sean coherentes con la procedencia, y el de los
    recursos publicados, que toda copia contada en una fila `direct_event`
    lleve `explicit` con su evento. *Hasta esa fecha, varios SNP de una copia
    y un tracto se fundían en un alelo con sus identificadores unidos por coma
    (`e1,e2`), y la pieza llevaba la procedencia del azar del locus.* Copias
    distintas con el mismo SNP siguen compartiendo una fila; su `variant_id`
    nombra un evento por copia, separados por coma (*nota del implementador:*
    es lo único que hace compatible compartir fila con nombrar cada evento). **Decidido por el
    responsable el 04/11/2026, tras la revisión adversarial:** el alelo escrito
    a mano lleva **siempre su propia fila `direct_event`**, con su
    identificador, aunque su secuencia coincida con la de un alelo absorbido o
    con la de cualquier otro alelo del locus, y su copia se cuenta en esa fila
    y no en la del alelo sorteado. El juez del catálogo admite dos filas de la
    misma secuencia y distinto origen; el VCF, que trabaja por secuencia, las
    publica como un solo `ALT`. *Hasta esa fecha, si coincidía con un alelo
    existente, la copia tomaba ese y no había fila propia.*

> Revisión de la entrega 3: revisión adversarial única de la absorción. Es
> la parte con más decisiones nuevas y la que mueve bytes a propósito
> (huella 8).
>
> **Decidido por el responsable el 04/11/2026, tras esa revisión:** una
> deleción de la matriz que **borra el tracto entero** de un microsatélite
> cuenta, como estado intermedio, como **«no cabe»**: retira el detectado y
> rechaza el declarado, con un mensaje que lo dice. La revisión encontró que
> «cabía» y la ejecución abortaba con un tracto vacío. El arreglo de fondo es
> la decisión **«anclaje siempre»**: todos los registros de microsatélite del
> VCF llevarán base de anclaje y se admitirá el alelo de cero repeticiones. Va
> en la entrega 3 bis, no en esta.

### Entrega 3 bis — Base de anclaje en los registros de microsatélite

*Nueva el 04/11/2026, decidido por el responsable el 04/11/2026. Alcance
reducido por el responsable el 05/11/2026 al anclaje solo; con su
implementador y su revisión, porque cambia todos los VCF con
microsatélites.*

- ☐ **F2.2.28 bis.** Anclaje siempre.
  - Depende de: F2.2.25 a F2.2.28.
  - Procede de: decisiones del responsable del 04/11/2026 y del 05/11/2026;
    DTC-064, DTC-065, DTC-066 y DTC-105 (se enmiendan con nota fechada).
  - Cambia:
    - **base de anclaje en todos los registros de microsatélite del VCF**: el
      productor del VCF, el oráculo semántico, la anotación de repetición
      (`RUC`, `RB`, que no cuentan la base de anclaje) y la puerta externa con
      `bcftools` 1.24;
    - **el recongelado de las huellas con microsatélites**, con la decisión
      escrita.
  - Se comprueba con: `bcftools` 1.24 aceptando todos los registros anclados;
    el registro fundido con una variante en la base de anclaje, que no lleva
    una segunda ancla; dos microsatélites pegados; un tracto en la primera
    base del cromosoma, que no llega al VCF.
  - **Decidido por el responsable el 05/11/2026, a la vista del coste:**
    - **la deleción que borra el tracto entero sigue sin caber**, ya no como
      estado intermedio sino como regla: retira el microsatélite detectado
      —y la deleción se publica como un *indel* corriente— y rechaza el
      declarado con un mensaje que lo dice. El alelo de cero repeticiones
      exigiría retocar la verdad, la configuración efectiva, el manifiesto, el
      tipo interno del tracto y el juez de la verdad, que hoy piden al menos
      una base, y definir la pureza de un alelo sin bases. La prueba
      `a_deletion_of_the_whole_tract_does_not_fit_yet` se queda. Anotado como
      posible mejora futura en el registro de ampliaciones;
    - **el alelo absorbido de una inserción en el borde se anota entero**:
      `T(CA)10` —la inserción `800 G>GT` absorbida en el `(CA)10` de
      801..820— se publica `RUC=10.5;RB=21`, como hasta ahora. VCF 4.5 admite
      unidades decimales y la secuencia del `ALT` es exacta. Se descartó
      `RUC=10;RB=20` (decidido el 04/11/2026 y revocado el 05/11/2026):
      exigía o bien que una inserción en el borde que no repite el motivo no
      tocara el microsatélite —regla de tocar con bases y motivo, y una copia
      con alelo sorteado y una inserción corriente pegada a él, combinación
      que nunca ha existido—, o bien bases fuera de bloque en la verdad, que
      cambia el contrato de todos los alelos de microsatélite. **Posible
      mejora futura**, anotada en el registro de ampliaciones.
  - *Estado del 04/11/2026 (implementador), pendiente de revisión:* **hecho el
    anclaje siempre** —productor y oráculo semántico por separado, con la base
    de anclaje dentro del intervalo del alelo con tracto antes de agrupar; la
    anotación no la cuenta; `bcftools` 1.24 acepta los registros anclados;
    huellas con microsatélites recongeladas con la decisión escrita en sus
    ficheros—, con las reglas de borde en la nota de esta fecha de DTC-064: la
    base ya fuera de todo tracto es el ancla; un microsatélite pegado que
    alguna copia cambia sale en el mismo registro; un tracto en la primera
    base no puede darse (etapa `edge` de la detección) y se rechaza.

### Entrega 4 — Generador de indels y Marimo

- ☐ **F2.2.29.** Ámbitos de azar en el catálogo v10.
  - Depende de: F2.2.13.
  - Procede de: DP-IND-14 (resuelta), DTC-106.
  - Cambia: `catalogs/subseed-scopes-v10.tsv` (filas nuevas),
    `catalogs/README.md` (nota fechada), `src/randomness.rs`,
    `tests/subseed_derivation.rs` (huella del fichero, con decisión escrita).
  - Se comprueba con: vectores de cada fila nueva con oráculo BLAKE3
    independiente, como las anteriores; `SUBSEED_CATALOG_VERSION` sigue en
    `"10"` y las huellas 1, 2 y 7 no se mueven. **Debe fallar contra:**
    alterar una fila existente del catálogo (la prueba de vectores la caza).
  - *Estado del 05/11/2026 (implementador), pendiente de revisión:* cuatro
    filas nuevas detrás de todas las de `subseed-scopes-v10.tsv`, con
    derivación 2: `matrix_indel_count` y `matrix_indel_anchor_selection`
    (escenario y referencia, como sus homólogos de SNV) y `matrix_indel_shape`
    y `matrix_insertion_content` (escenario, referencia, secuencia, posición
    del ancla y su base, que se conocen antes de sortear la forma). Vectores
    con el material escrito a mano y `blake3` 1.8.6 en un proyecto aparte; la
    prueba de vectores los rehace con su oráculo independiente y otra pide
    cada subsemilla a `derive_subseed`, la que usa el generador. Huella del
    fichero reescrita con la decisión en `tests/subseed_derivation.rs` (cambia
    también la línea `scope_derivation_versions`). `SUBSEED_CATALOG_VERSION`
    sigue en `"10"`; huellas 1, 2 y 7 intactas.
- ☐ **F2.2.30.** Generador normalizado por construcción, sin tocar
  microsatélites.
  - Depende de: F2.2.16, F2.2.18, F2.2.29.
  - Procede de: REQ-IND-61 (enmendado), DP-IND-06/07, DP-IND-15.
  - Cambia: `src/population_snvs.rs` (selección de anclas sin reemplazo con
    la distribución espacial heredada y la exclusión de DP-IND-15; clase,
    longitud condicionada a la normalización y a no alcanzar un tracto, y
    contenido).
  - Se comprueba con: una referencia **hecha de homopolímeros** (donde casi
    cualquier deleción libre estaría desalineada) y un normalizador escrito en
    la prueba que comprueba cada fila; quitar la condición `ref[a] ≠ ref[a+k]`
    → la prueba muere. Con detección y tractos que cubren una fracción alta de
    la referencia, ninguna fila toca un tracto con **dos semillas**, usando la
    regla de tocar **reescrita en la prueba**; **debe fallar contra:** excluir
    solo `[s, e)` para los *indels* (la deleción alineada en la base anterior
    se cuela). Recuento exacto conservado; sin *indels* declarados, huellas 1,
    6 y 7 intactas.
  - *Estado del 05/11/2026 (implementador), pendiente de revisión:* el
    generador está en `generate_indel_loci` y `generated_indel_alleles`
    (`src/population_snvs.rs`); la selección de anclas comparte con los SNV
    la misma selección estática (`select_weighted_positions`, extraída sin
    cambiar un byte: huellas 1, 2, 6 y 7 intactas). Pruebas en
    `tests/population_indels_generation.rs` (homopolímeros con un
    normalizador independiente; tractos que cubren el 40 % con la regla de
    tocar reescrita y dos semillas) y, con detección de verdad, en
    `tests/population_indels_generation_config.rs`. **Decisiones menores
    tomadas aquí:** (1) un ancla en `[s − 1, e)` queda excluida para toda
    clase, como dice DTC-106, aunque una deleción anclada en la última base
    del tracto no lo tocaría con la regla; (2) la longitud de la deleción se
    condiciona al tracto siguiente llamando a la regla única
    (`CatalogVariant::touches`); (3) si no cabe ninguna deleción, el *indel*
    es inserción **sin sortear la clase**; (4) la inserción toma su longitud
    de la geométrica entera y sus bases con `uniform-u64-below-v1`, en el
    ámbito de contenido; (5) la última base de la secuencia se excluye como
    ancla de todo *indel*, también de una inserción, aunque DTC-106 solo lo
    dice de la deleción: detrás de ella no cabe una inserción (REQ-IND-40/41).
    *Ronda 2 (05/11/2026):* con densidades altas, la cota del locus compuesto
    (REQ-IND-71) puede rechazar una matriz generada según la semilla; anotado
    en DTC-106, sin publicarlo entre las limitaciones.
- ☐ **F2.2.31.** Reparto por el resto y su auditoría.
  - Depende de: F2.2.30.
  - Procede de: DP-IND-08.
  - Cambia: `src/population_snvs.rs`, auditoría publicada en la efectiva.
  - Se comprueba con: fixture **saturado** con espectro uniforme en
    `[0,6; 0,99)` y densidades altas para forzar solapes; sin reparto, la suma
    pasa de 1 y la preparación rechaza → la prueba muere. Comprobar también
    que existe al menos un locus compuesto en la salida, o la prueba no prueba
    nada.
  - *Estado del 05/11/2026 (implementador), pendiente de revisión:*
    `split_overlapping_frequencies` agrupa con la misma función que la
    normalización (`composite_locus_keys`) y reparte en el orden de la matriz;
    la auditoría se publica en el bloque `generated_indels` del enlace de la
    matriz, en la efectiva y en el manifiesto (frecuencia sorteada y
    efectiva de cada alelo), y el juez de los recursos publicados comprueba
    que cada efectiva es la del TSV y cumple la fórmula. **Decisiones
    menores:** (1) en modo `exact`, la asignación de componentes del espectro
    es **una** para SNV e *indels* —la permutación existente sobre todos los
    `variant_id`—, porque el plan no añade un ámbito de asignación propio; en
    ese modo, declarar *indels* cambia qué componente recibe cada SNV, y en
    el estocástico no (**ratificado por el responsable el 05/11/2026**, nota
    de DTC-106); (2) caso límite declarado en el código: con un alelo
    anterior de frecuencia 1 (componente `fixed`) el resto es cero, y un alelo
    que quede a cero en todas las poblaciones deja de unir loci en la
    normalización posterior; la suma sigue sin pasar de 1.
- ☐ **F2.2.32.** Documento general y configuración efectiva.
  - Depende de: F2.2.30.
  - Procede de: DP-IND-09, REQ-CONF-129.
  - Cambia: `schemas/config-general-v2.schema.json`,
    `schemas/config-general-v4.schema.json`, `src/configuration.rs`,
    `src/application.rs`.
  - Se comprueba con: `generate.indels` se admite en v2 y en v4 y llega igual a
    la efectiva; un campo desconocido dentro de la tabla se rechaza; validador
    de esquemas externo en Python.
  - *Estado del 05/11/2026 (implementador), pendiente de revisión:* la tabla
    se lee en `parse_generated_indels` (`src/adapters.rs`) y llega a
    `PopulationSnvsGenerationConfig::indels`; los dominios los juzga
    `validate_generated_indels`. Esquemas retocados in situ: el general v2 y
    v4 (la tabla, con el mismo campo de cantidad que el padre), y la efectiva
    v4 y v6 y el manifiesto v4 y v6 (el bloque `generated_indels`, solo en una
    matriz generada); sus huellas en `tests/f5_0_1_config_admission.rs` y
    `tests/repeat_locus_contract.rs` se recongelaron con nota. El bloque
    publica el recuento declarado y su campo, lo declarado y lo efectivo de
    cada parámetro de forma, la cita y los tres avisos de los valores por
    omisión, las cuatro limitaciones declaradas, el recuento sorteado y el
    reparto por el resto; sin la tabla no aparece y los bytes no cambian.
    *Ronda 2 (05/11/2026), por la revisión:* el juez exige además que cada
    valor del reparto sea una fila del TSV de su población (variante,
    posición, `ref` y `alt`), que ninguna fila se reparta dos veces, que cada
    grupo sea el tramo de sus filas en orden canónico y que todo locus
    compuesto del TSV de más de una fila esté entero en el reparto de su
    población; y los esquemas cierran el bloque (recuento exacto entero,
    cuatro limitaciones, longitud máxima 49). *Verificación de la raíz
    (05/11/2026):* por decisión del responsable, el bloque publica una
    **quinta limitación**, la cota del locus compuesto (REQ-IND-71), que
    puede rechazar según la semilla una matriz generada con densidades
    altas; los esquemas pasan a cinco. Tres casos más en la prueba del juez
    (dos loci en un grupo, un grupo de dos filas quitado, dos valores de la
    misma posición fuera de orden), por tres mutaciones de la raíz que
    sobrevivían.
    **Decisión menor:** «el mismo campo que el padre» se lee literal: con
    `mean_loci` en el padre, la tabla declara `mean_loci`, no
    `mean_density_per_base`. **Lo que el juez no puede comprobar:** la
    frecuencia sorteada, que no viaja en ningún otro fichero.
- ☐ **F2.2.33.** Paridad Marimo.
  - Depende de: F2.2.32.
  - Procede de: hoja de ruta §2.9 y §7; REQ-UI-14.
  - Cambia: `ui/gps_app.py`, `ui/config_editor.py` (controles de
    `generate.indels`; vista previa de la matriz suministrada con filas
    *indel* y sumas por locus compuesto), `tests_ui/test_ui_contract.py`,
    `tests_ui/test_population_snvs_editor.py`.
  - Se comprueba con: `uv run --frozen python -m unittest discover -s tests_ui`;
    equivalencia UI→TOML→configuración efectiva; marimo `check --strict`; la
    versión del documento la sigue decidiendo solo la sección de
    microsatélites (`ui/config_editor.py:2823`).
  - *Estado del 05/11/2026 (implementador), pendiente de revisión:* controles
    de la tabla en `ui/gps_app.py` (la cantidad con el campo del padre; los
    tres parámetros de forma en blanco toman los valores por omisión), que
    forma `population_snvs_indels_from_controls` (`ui/config_editor.py`); y
    una vista previa de la matriz suministrada, `supplied_matrix_preview`, que
    agrupa sus filas en loci compuestos por población, con la regla de
    actividad de Rust, y da sus sumas, sin juzgar nada contra la referencia.
    Pruebas en `tests_ui/test_population_snvs_editor.py` y
    `tests_ui/test_ui_contract.py` (equivalencia UI→TOML→efectiva con
    *indels*, versión 2 del documento sin microsatélites).

> Revisión de la entrega 4.

### Entrega 5 — Indels en la población fundadora (F5)

Toca los contratos de F5.1, F5.2, F5.4 y F5.5, cerrados. Todo lo nuevo se
activa solo con `indel_sites` en el perfil.

- ☑ **F2.2.34.** Perfil con `indel_sites` y catálogo de azar F5.
  - Depende de: F2.2.13.
  - Procede de: DP-IND-10 (según), DTC-107.
  - Cambia: `src/f5_profile.rs`, `schemas/profile-metadata-f5-v1.schema.json`
    y `-v2.schema.json` (objeto opcional), `catalogs/f5-rng-catalog-v1.tsv` y
    `-v2.tsv` (filas nuevas; con DP-IND-10 (b), un catálogo nuevo),
    `src/randomness.rs`, `src/f5_publication.rs`.
  - Se comprueba con: un perfil con `indel_sites` mal formado se rechaza; las
    ocho huellas de los TSV y la verdad de `tests/f5_publication.rs` no se
    mueven; con (a), `FROZEN_V1_CATALOG` (`tests/f5_publication.rs`) y las
    huellas de los dos catálogos en `tests/normative_catalogs.rs` cambian
    **solo** en la huella y el tamaño del catálogo, comprobado comparando el documento antes y
    después.
  - *Hecho el 05/11/2026 (entrega 5, sin commit).* `indel_sites` cerrado y
    opcional en los metadatos v1 y v2, con **los cuatro campos obligatorios y
    sin valor por omisión** (propuesta para la revisión): `site_fraction` y
    `insertion_fraction` en `[0, 1]`, `length_geometric_p` en `(0, 1]` y
    `max_length` entre 1 y 49. Dos filas nuevas en los dos catálogos,
    `site_class` y `site_indel_shape`, delante de `block_haplotype_count` en
    v2; ninguna fila anterior cambia. `FROZEN_V1_CATALOG` y las huellas de los
    dos catálogos cambian solo en huella y tamaño (comparado contra el
    documento de `HEAD`); las ocho huellas de `tests/f5_publication.rs` no se
    mueven.
- ☑ **F2.2.35.** Clase de sitio y forma del *indel*.
  - Depende de: F2.2.34.
  - Procede de: DP-IND-11.
  - Cambia: `src/f5_layout.rs` (después de colocar los sitios),
    `src/f5_marginals.rs` si hace falta.
  - Se comprueba con: perfil saturado (fracción 1, gaps pequeños) donde la
    truncación «cabe antes del sitio siguiente» se ejerce; quitarla → dos
    sitios solapados y la prueba muere. Se publica cuántos sitios quedaron SNV
    por no caber.
  - *Hecho el 05/11/2026.* La clase y la forma se deciden dentro de la
    materialización del intento que ya colocó los sitios, sobre la misma pasada
    de la referencia: cada sitio pide además su ventana (lo que cabe antes del
    sitio siguiente o del final del bloque, acotado por `max_length`). Solo
    las deleciones dependen de la ventana; un sitio cuya deleción no cabe queda
    SNP con el alternativo de `site_alt` y se cuenta (`snp_fallbacks`).
    *Corregido el mismo día tras la revisión adversarial (hallazgo medio):*
    ningún indel toca la última base de su secuencia (REQ-IND-40/41); la
    ventana del último sitio se acota también por ella y una inserción en esa
    base queda como SNP. `snp_fallbacks` cuenta los sitios indel que quedaron
    como SNP por no caber, deleciones o inserciones. Prueba:
    `an_indel_never_touches_the_last_base_of_its_sequence`.
    Pruebas: `a_saturated_profile_truncates_every_deletion_before_the_next_site`
    y `sites_where_no_deletion_fits_stay_snp_and_are_counted`.
- ☑ **F2.2.36.** Fundadores, sitios y verdad F5.
  - Depende de: F2.2.35.
  - Procede de: REQ-EVO-77 (enmendado), DP-IND-10.
  - Cambia: `src/f5_founders.rs`, `src/f5_artifacts.rs`,
    `schemas/f5-tsv-v1.md`, `schemas/truth-v2.schema.json` (retocado in
    situ), `src/truth_schema.rs`.
  - Se comprueba con: reconstrucción independiente de cada copia fundadora
    desde los TSV publicados y la referencia.
  - *Hecho el 05/11/2026.* Un indel fundador es una modificación heredada
    del segmento (inserción en `point` = ancla; deleción `[start, end)` de las
    bases quitadas), parte los fragmentos vigentes y **no entra en el
    historial**, que sigue con los SNP: DTC-061 dice que un indel activo no
    duplica obligatoriamente una modificación heredada, y aquí no se duplica. El genotipo es
    `case_kind = "indel"` con alelo `insertion`/`deletion` de forma F5
    (`event_id` = `SITE_`), locus en coordenadas de la referencia y `case_id`
    con la clave `INS:`/`DEL:` de DTC-061. *No se tocó `src/truth_schema.rs`*:
    la verdad F5 no pasa por él. Prueba:
    `every_founder_copy_is_rebuilt_from_the_published_tsvs_and_the_reference`.
- ☑ **F2.2.37.** Admisión de recursos.
  - Depende de: F2.2.36.
  - Procede de: REQ-EVO-77, DTC-089 (admisión), DP-IND-10.
  - Cambia: `src/f5_admission.rs`, `src/f5_preflight.rs`.
  - Se comprueba con: la cota de bytes publicados no queda por debajo de lo
    realizado en el fixture saturado con `max_length` máximo; con la cota de
    hoy (`v9`, alelos de una base) sobre ese fixture, el juez encuentra lo
    realizado por encima de lo acotado y la prueba muere.
  - *Hecho el 05/11/2026, con una premisa del plan que no se sostiene.* El
    término indel de v9 (cero sin `indel_sites`) tiene dos partes: memoria de
    las ventanas y de las formas retenidas, y bytes publicados con la longitud
    máxima de alelo. **La cota de hoy no queda por debajo de lo realizado** en
    el fixture saturado: sus sobres (1024 B por fila, 2048 B por incidencia,
    4096 B por genotipo, 1 MiB fijo) ya cubren alelos de 50 bases, y un
    paquete con deleciones publica incluso menos que el de solo SNP. La prueba
    que muere con la cota de hoy es la de memoria (las ventanas se miden con el
    asignador) y la que fija el término de bytes por su fórmula; lo dice el
    docstring de `the_output_bound_covers_the_longest_indel_alleles`.
- ☑ **F2.2.38.** Oráculo F5, verificación del paquete y auditoría de cierre.
  - Depende de: F2.2.37.
  - Procede de: DTC-089 (oráculo), F5.4/F5.5.
  - Cambia: `src/f5_oracle.rs`, `src/f5_publication.rs`, `src/f5_closure.rs`,
    baseline de la puerta de cobertura de los tres módulos.
  - Se comprueba con: mutación en el productor de la longitud de la deleción →
    el oráculo la rechaza; `check-guard-coverage.sh` sin regresión.
  - *Hecho el 05/11/2026.* El oráculo relee el FASTA sellado con su propio
    lector (ruta y huella en la declaración), rederiva clase, forma, longitud y
    contenido de cada sitio y los tres recuentos, reconstruye los fragmentos
    vigentes desde las modificaciones y juzga los casos `indel`. La puerta del
    paquete exige `indel_sites` igual en los dos documentos, cerrado y con las
    cuatro limitaciones. La clausura no cambia (lee cuatro campos de cada
    copia); se comprueba con un paquete con indels.

> Revisión de la entrega 5: revisión adversarial única de F5.

### Entrega 6 — Cierre

- ☑ **F2.2.39.** Comparación de bytes y registro de la reapertura.
  - Depende de: F2.2.27, F2.2.28, F2.2.33, F2.2.38.
  - Procede de: sección 5; forma de §14 del plan de microsatélites.
  - Cambia: sección 13 nueva en `plan-implementacion-f2-0.1.md` y sección
    nueva en `plan-implementacion-f5-0.1.md` («qué no se reabre», «qué
    cambia y por decisión de quién», «qué bytes se mueven, medido», «dónde
    vive cada literal», «pruebas y su variante defectuosa»).
  - Se comprueba con: binario del commit base y binario final, en árboles
    separados, sobre los escenarios de la sección 5: **cero diferencias**
    salvo las anotadas a propósito (huella 8 y, con DP-IND-10 (a), el catálogo
    F5), cada una con su decisión escrita.
  - *Hecho el 05/11/2026 (implementador del cierre; verificado el mismo día
    por el agente raíz, que repitió la comparación de los ficheros de las dos
    salidas por su cuenta: mismos ficheros distintos y, en F5, solo la huella
    y el tamaño del catálogo).* Medido con el binario de `db96283` y el de
    `1765971`, cada uno en su árbol `git archive` y su directorio de
    compilación. Resultado completo en la sección 13 del plan de F2 y la
    sección 14 del plan de F5. En resumen: los cuatro escenarios de la
    detección, la publicación del recorrido técnico con PCR y los escenarios 5,
    6 y 9 son **idénticos byte a byte**; 20 entradas de F5 (14 con perfil v1, 2
    con v2 y 4 con fallo controlado) son idénticas salvo la huella y el tamaño
    del catálogo de azar en la efectiva y el manifiesto de las 16 que
    terminan (DP-IND-10 (a), DTC-107). **Con diferencias, todas con su
    decisión:** el escenario 8 (8 ficheros; absorción, DTF-066 y DTC-105, más
    anclaje), el escenario 7 (5 ficheros; solo anclaje) y 15 de los 23
    escenarios de muchos loci (3 ficheros cada uno: VCF, efectiva y manifiesto;
    solo anclaje y las fusiones que le acompañan, DTC-064 nota del
    04/11/2026). **Dos diferencias que el plan no anticipaba, ambas del mismo
    origen que la del anclaje y no una novedad:** (1) en el escenario 7 y en
    los de muchos loci no se mueven solo «los VCF con registros que empiezan en
    el primer tracto»: también se **funden** registros (de 40 a 38 en el 7; de
    18 a 16 en los dos grandes) por la regla de pegados y de variante en la
    base de anclaje, y la efectiva y el manifiesto cambian en la cifra medida
    de bases de tracto del VCF; (2) el escenario 8 cambia además **las copias
    que describe el VCF** (las que ahora llevan el alelo absorbido), que es lo
    que decidió DTF-066. Los haplotipos que reconstruye cada VCF de los demás
    escenarios con diferencias son idénticos a los del binario base. Ninguna
    diferencia quedó sin decisión escrita, y ningún escenario sin *indels* de
    F5 cambió más que el catálogo. Las entradas, las salidas y los listados
    (`diferencias.tsv`, `resumen-escenarios.tsv`) están en el directorio
    temporal `ind-e6/` de la sesión.
- ☑ **F2.2.40.** Puertas completas.
  - Depende de: F2.2.39.
  - Procede de: `CLAUDE.md` §7.
  - Se comprueba con: las nueve puertas, con `uv sync --frozen` hecho y
    `bcftools`/`tabix` 1.24 en el camino; las dos puertas de script en
    directorios nuevos.
  - *Hecho el 05/11/2026, después de escribir las secciones de los planes de F2
    y F5 (esta nota del plan de *indels* es posterior, y ninguna prueba lee
    este fichero), con `bcftools` y `tabix` 1.24 en el camino y el entorno
    virtual del proyecto.* Formato y `clippy -D warnings`: sin diferencias ni avisos.
    `cargo test --workspace --all-targets --locked`: **2369 pasan, 0 fallan,
    14 ignoradas.** Pruebas de documentación: 2 pasan. Compilación de release
    para `x86_64-unknown-linux-gnu`: bien. Validadores independientes: **5
    PASS**. Cobertura de los jueces: sin ningún juez por encima de su techo.
    `marimo check --strict`: sin avisos. `tests_ui`: 202 pruebas, **solo los
    dos fallos históricos** (`test_f2_5_vcf_ui` y `test_ui_contract` del evento
    técnico v2).

> Revisión de cierre: el agente raíz verifica las puertas y las regresiones
> mutando y restaurando por su cuenta. Commit solo con autorización.

## 7. Riesgos

| Paso | Forma del defecto recurrente que más amenaza | Cómo se evita |
|---|---|---|
| F2.2.13 | **Oráculo circular**: «sin *indels*, mismos bytes» comparando dos ejecuciones del binario nuevo | Huellas tomadas con el binario base, en árbol aparte |
| F2.2.16 | **Fixture degenerado**: filas que no se solapan no distinguen un agrupador correcto de uno sin transitividad | Fixture saturado con cadena transitiva y adyacencia sin base común |
| F2.2.18 | **Fixture degenerado**: una deleción anclada **dentro** del tracto no distingue la regla nueva de la posición de hoy | La deleción alineada a la izquierda, anclada en la base anterior |
| F2.2.18, F2.2.19 | **Aserción implicada**: un rechazo que se prueba con una sola semilla podría depender de ella | Dos semillas, mismo diagnóstico |
| F2.2.20 | **Fixture degenerado**: con frecuencias bajas, dos alelos de un locus casi nunca caen en la misma copia aunque el sorteo fuera independiente | Frecuencias 0,5/0,5, ploidía 10 |
| F2.2.20 | **Confusión de coordenadas** referencia/vigentes, que ya costó una ronda | Varias filas fijadas en la misma copia y reconstrucción escrita en la prueba |
| F2.2.21 | Esquema retocado que el juez nunca recorre | Validador externo sobre las cuatro combinaciones |
| F2.2.22 | **Guarda descubierta**: el juez acepta el conjunto porque otra comprobación caza antes | Una mutación por regla; si no puede ejercitarse, decirlo en el docstring |
| F2.2.23 | Normalización que el juez externo da por buena por ser la misma que la del productor | Registro esperado escrito a mano desde la fila |
| F2.2.24, F2.2.27 | **Escenario que no toca lo que dice cubrir** | Exigir que el oráculo vea la transformación |
| F2.2.25 | **Oráculo circular**: frecuencias por población comprobadas con la función del productor | Fórmula de DP-IND-17 escrita en la prueba; una población con frecuencia 0 para que el vector común se distinga |
| F2.2.25 | **Fixture degenerado**: un alelo absorbido que no coincide con ninguno del abanico no ejercita DP-IND-18 | Deleción de una unidad exacta, que el abanico también genera |
| F2.2.26 | **Juez espejo**: el juez del catálogo llama a la regla de tocar del productor | Aritmética propia contra el FASTA final (DTC-104) |
| F2.2.29 | Ampliación del catálogo que altera una fila existente | Vectores congelados de las filas anteriores |
| F2.2.30 | **Fixture degenerado**: en una referencia aleatoria casi todas las deleciones ya están alineadas, y casi ninguna cae junto a un tracto | Referencia de homopolímeros; tractos que cubren una fracción alta |
| F2.2.31 | La rama del reparto nunca se ejecuta con espectros realistas | Espectro alto y comprobación de que hay locus compuesto |
| F2.2.35 | Sitios solapados que la búsqueda acepta porque nada los mira | Fracción 1 con gaps pequeños |
| F2.2.37 | Cota de bytes calculada con alelos de una base | Fixture con `max_length` máximo |
| Todas | Puerta medida con el entorno equivocado (`python3`, `bcftools`) | Comprobar versiones antes de dar una cifra |

Dos riesgos más, que no son pruebas:

- **La expectativa del usuario sobre el realismo.** El generador no pone más
  indels en repeticiones (DP-IND-07), y los tramos por debajo del suelo de la
  detección no varían por ningún modelo; un conjunto usado para evaluar
  detectores de indels en homopolímeros cortos saldría optimista. Se publica
  como limitación en la configuración efectiva.
- **Matrices de VCF reales con microsatélites.** Con DP-IND-18 (b), el
  deslizamiento sigue añadiendo longitudes que el dato no trae; quien use la
  matriz para evaluar genotipado de microsatélites debe saberlo. Se publica.

## 8. Tamaño relativo

Escala: S pequeño, M mediano, L grande, XL muy grande. Comparado con las
entregas del plan de microsatélites, donde la entrega 1 sería L.

| Entrega | Tamaño | Por qué |
|---|---|---|
| 0 — documentos y línea base | M | Mucho texto normativo; cuatro escenarios nuevos, el resto ya congelado |
| 1 — matriz suministrada | M | Analizador, agrupación, juez y la regla de tocar; el sorteo ya es multialélico |
| 2 — genotipos, verdad, VCF, lecturas | L | Toca cinco módulos y cuatro esquemas; si F2.2.14 falla, XL |
| 3 — absorción en los microsatélites | L | Modelo nuevo de frecuencias por población en un locus de repetición, publicación y tres jueces |
| 4 — generador y Marimo | M | Generador nuevo pequeño; sin versiones nuevas que añadir |
| 5 — F5 | XL | Perfil, catálogo, sitios, verdad, admisión y un oráculo de 7 771 líneas |
| 6 — cierre | S | Medición y registro |

## 9. Contradicciones encontradas

- **C-1. El catálogo de ámbitos sí se publica.** La §14.1 de
  `plan-implementacion-repeticiones-pcr-0.1.md` dice que la versión del
  catálogo de ámbitos «no se publica en ningún documento». Pero la efectiva y
  el manifiesto de todo escenario con microsatélites la escriben
  (`src/results.rs:394` y `1451`). *Desde el 02/11/2026, con DP-IND-14
  resuelta por la regla alfa (filas en v10, versión sin cambio), ya no
  amenaza bytes en este plan; queda la corrección del texto.*
- **C-2. Rechazo dependiente de la semilla con matriz generada y
  microsatélites.** *Resuelta por el plan de detección:* el generador excluye
  los loci del catálogo (REQ-CONF-143, `repeat_catalog_exclusion`) y lo prueba
  `tests/repeat_detection_run.rs` con dos semillas. Ya no se propone deuda.
- **C-3. DTF-039 frente a la decisión 2.** Generar solapes es generar loci
  multialélicos, que DTF-039 aplaza. Resuelto como decisión pendiente
  (DP-IND-08), no por este plan.
- **C-4. REQ-EVO-42, REQ-EVO-74, DTC-089 y DTF-040 frente a la decisión 3.**
  Los cuatro dicen que F5 no tiene indels. Se resuelve con los cambios de la
  sección 4, que necesitan aprobación.
- **C-5. La regla de hoy frente a los microsatélites mira una posición, y un
  *indel* alineado a la izquierda cae fuera** (nueva, 02/11/2026).
  `with_retired_repeat_loci` y `admit_repeat_loci_against_small_variants`
  comparan solo la posición de la fila. Hoy es inofensivo porque la matriz no
  admite *indels*; con ellos, una deleción de una unidad anclada en la base
  anterior al tracto escaparía de los dos y la cadena de segmentos la
  rechazaría según el sorteo. Lo resuelve DP-IND-15 en el paso F2.2.18,
  **antes** de que exista ningún sorteo de *indels*.
- **C-6. El abanico de un microsatélite es común a todas las poblaciones y la
  matriz es por población** (nueva, 02/11/2026). La decisión «un alelo más del
  locus» no dice cómo casar las dos cosas. Propuesta en DP-IND-17.
- **C-7. DTF-066 incluye un SNP escrito a mano, que no es un alelo
  poblacional** (nueva, 02/11/2026). El registro dice que se resuelve «a la
  vez» que el SNV de la matriz, pero sin frecuencia no puede «formar un solo
  locus» en el mismo sentido. Propuesta en DP-IND-19, en un paso separable.
- **C-8. La consulta por intervalo que la §5.1 del plan de detección
  anunciaba como función reutilizable no existe como tal** (nueva,
  02/11/2026): hay tres recorridos propios (2.2). No es un defecto; el paso
  F2.2.18 escribe la regla de tocar **una vez** en vez de añadir un cuarto.
- **C-9. El plan decía que la admisión de recursos de F5 pasaría a v9**; ya
  era v9 desde el 13/09/2026 (corregido el 02/11/2026 en 2.3 y DP-IND-10).

## 10. Matriz de cierre

| Entrega | Resultado | Evidencia | Riesgo protegido |
|---|---|---|---|
| 0 | Normas aprobadas y línea base congelada | Huellas del binario base que mueren al mutar | Cambio silencioso de bytes |
| 1 | Matriz con indels suministrada y reutilizada; regla de tocar única | Fixture saturado de solapes; deleción alineada en el borde; rechazos con dos semillas | Agrupación errónea; rechazos o retiradas dependientes del azar |
| 2 | Individuos, verdad, VCF y lecturas con indels de matriz | Reconstrucción escrita en la prueba; `bcftools` 1.24; batería de parejas | Copias imposibles; coordenadas desplazadas; VCF o lecturas incoherentes con la verdad |
| 3 | Variantes de la matriz absorbidas como alelos de microsatélite | Frecuencias por población contra la fórmula escrita en la prueba; juez del catálogo sin productor; huella 8 movida con decisión escrita | Doble recuento de longitudes; anotación falsa de un tracto; frecuencias comunes a todas las poblaciones |
| 4 | Generador y Marimo | Referencia de homopolímeros; ninguna fila toca un tracto con dos semillas; reparto forzado; equivalencia UI→TOML | Filas sin normalizar; sumas mayores que 1; opción sin control |
| 5 | F5 con sitios *indel* | Huellas F5 intactas salvo lo decidido; oráculo; cota de bytes | Solapes en bloques; cotas falsas |
| 6 | Reapertura registrada | Diferencias medidas contra el commit base, todas anotadas: secciones 13 del plan de F2 y 14 del plan de F5; puertas completas el 05/11/2026 | Ampliación presentada como añadido silencioso |
