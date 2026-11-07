# Plan de implementación — microsatélites al azar en genomas simulados 0.1

## 1. Estado, autoridad y alcance

- **Fecha:** 6 de noviembre de 2026.
- **Estado:** **propuesta, no ejecutable todavía.** Antes de escribir código
  hay que cerrar las decisiones de la sección 3 y aprobar los cambios
  normativos de la sección 4. Ningún paso de la sección 6 está hecho.
  *Actualizado el 06/11/2026:* las decisiones de la sección 3 están cerradas
  (nota al principio de esa sección); la entrega 0 está hecha (F6.4.6.1
  redactado, F6.4.6.2 congelado) y el responsable **aprobó el texto normativo
  el 07/11/2026**: el plan es ejecutable desde la entrega 1.
- **Código de partida:** commit `7acd7e9` de la rama `desarrollo` (cierre del
  plan de *indels* poblacionales). Todo lo que la sección 2 afirma del código
  se leyó en ese árbol; lo que se midió, con un binario `--release` compilado
  de ese árbol en un directorio de compilación aparte (SHA-256 del binario
  `f4b940a5…`).
- **Qué es.** El desarrollo del paso **F6.4.6** de
  `plan-implementacion-f6-0.1.md` —«generar loci de repetición al azar»—, en
  la forma que le dio la sección 5.2 del plan de detección
  (`plan-implementacion-deteccion-microsatelites-0.1.md`): el generador de la
  referencia simulada **planta** tractos al azar antes del relleno, igual que
  ya planta los declarados, y la detección los encuentra después. Es el
  punto 3 del orden de trabajo que fijó el responsable el 28/10/2026, tras la
  detección (cerrada) y los *indels* poblacionales (cerrados en `7acd7e9`).
- **Numeración.** Los pasos heredan la coordenada del paso de la hoja de ruta
  que desarrollan: F6.4.6.1, F6.4.6.2… Las decisiones pendientes se llaman
  DP-SSRA-nn («SSR al azar»; SSR, del inglés *simple sequence repeat*,
  microsatélite). Son etiquetas de este plan: cerrarlas exige el texto
  normativo de la sección 4.
- **Fuentes:** `especificaciones-0.1.md` (REQ-REF-19, REQ-REF-38 a 40,
  REQ-CONF-56, REQ-CONF-142, REQ-IND-34, REQ-IND-55 a 57, REQ-UI-17),
  `decisiones-tecnicas-0.1.md` (DTC-036 con su nota del 28/10/2026, DTC-096,
  DTC-103, DTC-104, DTC-106), `hoja-de-ruta-0.1.md` (F6.4.a),
  `plan-implementacion-f6-0.1.md` (DP-F6-04, F6.4.2, F6.4.6, F6.5.a),
  `plan-implementacion-deteccion-microsatelites-0.1.md` (§5.2, §11.2, §12.3),
  `plan-implementacion-indels-poblacionales-0.1.md` (forma de este documento)
  y `revision-casos-uso-0.1.md` (caso 1 y ejecución `ssr-10mb`).
- **Prohibiciones heredadas.** Este plan no autoriza *commit* ni publicación.
  No revierte trabajo ajeno. No se etiqueta una puerta con un comando que no se
  haya ejecutado. Las copias de seguridad de cualquier mutación van fuera de
  git; nunca `git checkout --`. Nada de bucles de sondeo, tampoco con `sleep`.

### 1.1. Qué pide el responsable

Una referencia simulada al azar **casi no tiene microsatélites**. La revisión
por casos de uso del 05/11/2026 lo midió (ejecución `ssr-10mb`): unos 100 loci
detectados por megabase, frente a unos 725 en el tomate. Hoy la única forma de
tener más es declararlos uno a uno en `repeat_loci`, con tope práctico de unos
300 por el techo de 64 KiB del documento general. Para probar un llamador de
microsatélites sobre un genoma simulado hace falta que la referencia traiga
microsatélites **en cantidad y con un reparto de motivos parecido al real**,
sin escribirlos a mano.

Lo que ya está decidido y este plan toma como fijo:

1. **Tres etapas, siempre en este orden** (REQ-REF-38): construir la
   referencia → detectar sobre la referencia final → variar. No puede existir
   un microsatélite variable que no esté en la referencia final.
2. **Los tractos al azar se plantan en la referencia simulada**, como regiones
   con su secuencia exacta, antes del relleno (§5.2 del plan de detección,
   S-03). La detección no cambia: los encuentra como a cualquier otro.
3. **Etapa alfa** (DTC-036, nota del 28/10/2026): los esquemas y catálogos se
   retocan en su versión actual; las huellas se recongelan con nota.
4. **Paridad Marimo obligatoria** (REQ-UI-17).

### 1.2. Qué **no** hace este plan

| Fuera | Destino |
|---|---|
| Plantar en una referencia **suministrada** | Ya existe la inserción declarada (REQ-REF-37); al azar, DTF nueva si se pide (sección 4.3) |
| Tractos con interrupciones (impuros) o con copia final parcial | DTF nueva; depende de DP-F6-07, sin decidir (DP-SSRA-06) |
| Motivos de 7 pb o más | La detección no los ve (REQ-CONF-60); DTF-064 |
| Tramos por debajo del suelo de copias de la detección | No se detectarían; DTF-068 (DP-SSRA-05) |
| Loci de repetición nuevos **por individuo**, con recuento Poisson y selección sobre el estado de cada copia | Contradice las tres etapas; contradicción C-1, la decide el responsable (DP-SSRA-01) |
| Mutación escalonada de repeticiones entre generaciones | F6.4.4 y F7, sin cambio |
| Perfiles incorporados «como el tomate» | DTF nueva; aquí la tabla de ejemplo va en la guía (DP-SSRA-04) |

---

## 2. Lo que el código hace hoy, comprobado

Cada afirmación cita lo leído o lo ejecutado. Lo que no se comprobó se dice.

### 2.1. El generador de la referencia simulada

- **Ya admite regiones con su secuencia exacta.**
  `generate_reference_with_regions` (`src/reference_generation.rs:81`) deriva
  la subsemilla del ámbito `reference_generation` (solo el identificador de la
  referencia) y llama a `generate_reference_from_source` (línea 107), que hace,
  por secuencia: (1) copiar las bases de cada región declarada y marcarlas;
  (2) rellenar al azar **solo** las bases no marcadas, una palabra aleatoria
  por base. El docstring lo dice: el orden «regiones → relleno» se observa
  únicamente en ese consumo. **Consecuencia:** plantar tractos al azar cambia
  todo el relleno posterior al primer tracto de cada secuencia, porque deja de
  consumir palabras en esas bases. Es el comportamiento buscado, y sin tractos
  el consumo es el de siempre.
- **La validación de regiones es cuadrática en el genoma entero.**
  `plan_regions` (línea 190) compara cada región con **todas** las ya
  planificadas, también las de otras secuencias (el filtro por secuencia está
  dentro del bucle). Con unos pocos cientos de loci declarados no importa; con
  plantado al azar a densidad de tomate en 1 Gb serían unas 725 000 regiones y
  unos 2,6 × 10¹¹ comparaciones. Leído, no medido. Hay que cambiarlo (paso
  F6.4.6.6).
- **Así planta hoy los declarados.** `prepare_reference_without_repeat_admission`
  (`src/execution.rs`, rama `Simulated`, hacia la línea 3287) construye las
  regiones con `simulated_repeat_tracts` (`src/execution.rs:3474`): para un
  locus de un motivo, el motivo repetido desde su primera base sobre todo el
  tramo declarado (la última copia puede quedar parcial); para un compuesto,
  los bloques de `reference_units`. Lo plantado sale de
  `effective.repeat_loci()`, que en ese momento solo contiene los declarados,
  porque la detección corre después.
  **La §5.2 del plan de detección describe bien el código:** el generador
  planta los declarados antes del relleno.
- **La referencia simulada no se puede reducir:** la configuración rechaza
  `reduced_references` si la referencia no es suministrada
  (`src/application.rs:3975`). No hay interacción con la reducción.

### 2.2. La detección

- Corre en `resolve_repeat_catalog` (`src/execution.rs:171`), después de
  preparar la referencia final y antes de crear nada publicado, igual en
  `validate` y en `run`. `with_detected_repeat_loci`
  (`src/application.rs:2149`) barre cada secuencia, comprueba que cada
  declarado se solapa con un tramo detectado de motivo rotado (si no, rechaza),
  y añade los detectados con origen `detected`. Los que solapa un declarado se
  sustituyen por él.
- **Sin individuos, los detectados no entran en el catálogo** (decisión del
  30/10/2026; comentario «Sin copias haplotípicas» en la misma función). Una
  ejecución que solo construye la referencia publica un catálogo vacío.
- El origen de un locus es `declared` o `detected` (`RepeatLocusOrigin`,
  `src/application.rs:502`). No hay origen «plantado».
- Criterios por omisión: copias completas mínimas `[8, 6, 6, 6, 5, 4]`,
  pureza 0,8, tope 200 unidades, una base A/C/G/T a cada lado del tramo
  (REQ-REF-39).

### 2.3. Azar

- El catálogo vigente es `catalogs/subseed-scopes-v10.tsv` (versión `"10"`,
  `SUBSEED_CATALOG_VERSION`, `src/randomness.rs:16`). El plan de *indels* le
  añadió cuatro filas al final, con derivación 2, sin cambiar las anteriores; la
  prueba `tests/subseed_derivation.rs` fija la huella del fichero y verifica
  cada fila con un oráculo BLAKE3 independiente. **La efectiva publica solo el
  número de versión** del catálogo, no su huella
  (`rng_scope_catalog_version`, `src/results.rs:397`): añadir filas no mueve
  bytes publicados.
- Ámbitos: enumeración `RuntimeSubseedScope` (`src/randomness.rs:141`).
- Muestreadores ya existentes que este plan necesita: elección ponderada
  `categorical-f64-v1`, entero uniforme `uniform_u64_below`
  (`src/randomness.rs:2804`), `bernoulli-v1`, y los pesos de una geométrica
  truncada que usa el generador de *indels*
  (`truncated_geometric_weights`, `src/population_snvs.rs:4588`). No hace
  falta ningún muestreador nuevo.

### 2.4. Configuración

- `$defs.simulated_reference` del esquema general v4
  (`schemas/config-general-v4.schema.json:181`) admite `repeat_loci`,
  `repeat_admission`, `max_tract_output_bases` y `repeat_detection`; exige la
  sección de microsatélites si hay `repeat_loci`. La sección
  (`$defs.repeat_detection`, línea 2196) admite `min_copies`, `max_units`,
  `slippage` (obligatorio) y `regions`.
- En Rust, `DeclaredReference` (`src/configuration.rs:266`) y
  `DeclaredRepeatDetection` (línea 300).

### 2.5. Publicación y jueces

- Con la sección de microsatélites se escriben `repeat_catalog.tsv`
  (`locus_id`, `sequence_id`, `start`, `end`, `motif`, `score`, `origin`) y su
  metadato (`publish_repeat_catalog`, `src/execution.rs:2747`), y
  `repeat_alleles.tsv`. La efectiva los enlaza con huella en
  `repeat_detection`.
- **El juez de los recursos publicados regenera la referencia simulada**
  (`validate_generated_reference`, `src/results.rs:6870`): lee la geometría
  de cada locus **declarado** de la efectiva publicada
  (`published_simulated_tracts`, línea 6693, que salta los `detected`),
  construye sus bases con aritmética propia y vuelve a llamar al mismo
  generador para el relleno; compara base a base con el FASTA publicado. Su
  docstring declara lo que comparte: el relleno. **Consecuencia para este
  plan:** si los tractos al azar no se publican en ninguna parte, este juez no
  puede regenerar el FASTA salvo llamando al plantador del productor, lo que
  lo volvería circular para esa parte.

### 2.6. Marimo

- La sección de microsatélites tiene su formulario (`RepeatDetectionForm`,
  `ui/config_editor.py:196`) y su panel (casilla «Detectar microsatélites en
  la referencia final», `ui/gps_app.py:810`), con la regla de REQ-UI-17: nada
  rellenado por la interfaz. Pruebas en `tests_ui/test_repeat_detection_ui.py`.

### 2.7. Huellas congeladas que vigilan la referencia simulada

- `tests/repeat_detection_frozen_identity.rs`, escenario 1: referencia
  simulada **sin** microsatélites con matriz generada.
- `tests/indel_baseline_frozen_identity.rs`, escenario 6: referencia simulada
  con matriz generada estocástica, sin microsatélites.
- **Ninguna huella cubre una referencia simulada con tractos declarados y
  detección**, que es justo el camino que este plan toca (los escenarios con
  tractos plantados de `repeat_scale_frozen_identity.rs` y del escenario 7 de
  *indels* usan referencia suministrada; comprobado con `grep` del campo
  `kind`). La entrega 0 lo añade.

### 2.8. Texto publicado que este plan deja falso

`INDEL_GENERATOR_LIMITATIONS[1]` (`src/population_snvs.rs:3799`), que la
efectiva de toda ejecución con `generate.indels` publica, dice: «En un genoma
simulado solo varían los tractos plantados: la generación al azar de
microsatélites (F6.4.6) no existe.» Este plan lo hace falso. **Y ya es inexacto
hoy:** en un genoma simulado también varían los microsatélites que el relleno
produce por casualidad y la detección encuentra (medido en 2.9: de 50 a 182 por
Mb). DTC-106 lleva el mismo texto. Ver C-3.

### 2.9. Mediciones hechas al planificar

Entorno: WSL2; binario `--release` del árbol `7acd7e9` en
`$SCRATCH/plan-ssr-azar/target`; salidas en ese mismo directorio. Todas las
ejecuciones con la sección de microsatélites por omisión
(`[8, 6, 6, 6, 5, 4]`, pureza 0,8, tope 200), un individuo diploide (sin
individuos no hay catálogo) y matriz vacía. Una pasada cada una.

**1. Fondo de una secuencia al azar** (10 Mb, una secuencia):

| Composición | Loci/Mb | Uno cada | Reparto |
|---|---:|---:|---|
| Uniforme (0,25 cada base) | 50,1 | 20,0 kb | 98,4 % homopolímeros (`A`/`T` 242, `C`/`G` 251); 8 dinucleótidos |
| Como el tomate (A 0,3284, C 0,1716, G 0,172, T 0,328, medida en el FASTA reducido) | 182,4 | 5,5 kb | 99,1 % homopolímeros, casi todos `A`/`T`; 16 `AT` |

La revisión del 05/11 midió unos 100/Mb con A 0,3, C 0,2, G 0,2, T 0,3. El
fondo depende mucho de la composición: con más A/T hay más homopolímeros
largos por azar.

**2. Tomate reducido** (`results/tomato-sl4-retain-10pct-canonical/…/tomato-sl4-retain-10pct.fa`,
78 252 003 bases, 13 secuencias; 33,8 s y 557 MB): **56 736 loci, 725/Mb,
uno cada 1,38 kb**, cifra a cifra la del apartado 12.3 del plan de detección.

| Motivo | Loci | % | Por Mb | Copias: mediana / p90 / p99 / máx. | Clases de motivo (rotación y complemento) |
|---:|---:|---:|---:|---|---|
| 1 | 48 629 | 85,7 | 621,4 | 8 / 11 / 17 / 36 | `A` 96,3 %, `C` 3,7 % |
| 2 | 5 986 | 10,6 | 76,5 | 9 / 25 / 48 / 134 | `AT` 69,1 %, `AG` 17,6 %, `AC` 13,1 %, `CG` 0,2 % |
| 3 | 1 807 | 3,2 | 23,1 | 8 / 23 / 91 / 189 | `AAT` 61,6 %, `AAC` 16,2 %, `AAG` 10,8 %, `ATC` 5,9 % |
| 4 | 157 | 0,3 | 2,0 | 7 / 12 / 47 / 172 | `AGAT` 32,5 %, `ACAT` 24,8 %, `AAAT` 19,7 % |
| 5 | 25 | 0,0 | 0,3 | 5 / 7 / 11 / 11 | — |
| 6 | 132 | 0,2 | 1,7 | 4 / 6 / 11 / 24 | — |

Copias de los homopolímeros: 8 → 25 331, 9 → 11 821, 10 → 5 814, 11 →
2 315: cada escalón es algo menos de la mitad del anterior, lo que encaja con
una geométrica por encima del suelo de media 1,04 copias extra. Los motivos de
2 y 3 pb tienen colas más largas (media extra 7,0 y 7,5 con medianas de 9 y
8). 4 244 loci (7,5 %) acaban en una copia parcial. La pureza media de los
aceptados es 0,9955 (apartado 11.2 del plan de detección).

**3. Prototipo del plantado que se recomienda** (guion Python escrito para
esta medición, `$SCRATCH/plan-ssr-azar/proto.py`; no es código del producto).
Genera una secuencia al azar de 10 Mb con la composición del tomate, planta
tractos según la propuesta de la sección 3 (una ventana por tracto, margen de
10 bases, motivo de una tabla con densidades, hebra al 50 %, copias = suelo +
geométrica de la media de la tabla), la suministra como FASTA y ejecuta la
detección del producto. Tabla: la del apéndice A (540,7 tractos/Mb).

| Caso | Plantados | Sin locus detectado que los cubra | Dos plantados en un mismo locus | Locus con fronteras distintas de las plantadas | Loci casuales | Loci/Mb |
|---|---:|---:|---:|---:|---:|---:|
| Densidad del apéndice (538/Mb) | 5 384 | **0** | 0 | 2 876 (53 %) | 1 837 | **722** |
| Cuatro veces esa densidad (2 154/Mb) | 21 536 | **0** | 0 | 11 573 (54 %) | 1 775 | 2 331 |
| Densidad del apéndice, relleno con 1 % de `N` | 5 384 | **158 (2,9 %)** | 0 | 2 773 | 1 646 | — |

Con la densidad del apéndice, el reparto por longitud de motivo de lo
detectado es 86,0 / 10,6 / 3,1 / 0,2 % frente a 85,7 / 10,6 / 3,2 / 0,3 % del
tomate. Las fronteras distintas son casi siempre el relleno que prolonga el
tracto (una `A` vecina alarga un `(A)n`). Las 158 pérdidas con `N` son todas
por la regla del borde: el tracto queda pegado a una `N` del relleno
(`edge` en el metadato del catálogo: 180, 20, 6 y 2 por longitud de motivo).

---

## 3. Decisiones que el responsable no ha fijado

Cada una tiene opciones, consecuencias y una recomendación. **Ninguna se da por
tomada en los pasos**: donde un paso depende de una, lo dice «(según
DP-SSRA-nn)». Bloquean la entrega 0 todas salvo DP-SSRA-12 (Marimo).

> **Decididas por el responsable el 06/11/2026: las trece, en su opción
> recomendada.** Preguntó expresamente por cuatro y eligió la recomendada en
> todas:
> - DP-SSRA-01 y contradicción C-1: los microsatélites al azar **solo se
>   plantan en la referencia simulada**. Los requisitos que piden repeticiones
>   nuevas «por individuo» se enmiendan, y la idea pasa a ampliaciones futuras.
> - DP-SSRA-03 y 04: **lista explícita de motivos**, cada uno con su densidad
>   por Mb y su media de copias de más, y recuento determinista por secuencia.
>   La tabla del tomate va como ejemplo en la guía, no como valor por omisión.
> - DP-SSRA-09 y contradicción C-2: un tracto plantado al azar que la
>   detección no encuentra **se publica y la ejecución sigue**. La regla de
>   coincidencia de los plantados (REQ-REF-40, DTC-103) se enmienda para los
>   plantados al azar.
> - DP-SSRA-13: la limitación que publica el generador de *indels* **se
>   corrige en este plan**, y mueve a propósito los bytes de las ejecuciones
>   con *indels* generados, con nota.
>
> Las demás (02, 05 a 08 y 10 a 12) se aceptaron en bloque, en su opción
> recomendada.

### DP-SSRA-01. Qué es F6.4.6, y qué se hace con su texto viejo

Hay **dos cosas distintas** con el mismo nombre:

| | Texto viejo de F6.4.6 (`plan-implementacion-f6-0.1.md`, hacia la línea 581) | §5.2 del plan de detección |
|---|---|---|
| Qué genera | Loci de repetición como **eventos aleatorios sobre individuos**: «las mismas reglas globales, regionales, individuales […] que las demás clases» | **Tractos en la referencia simulada**, antes del relleno |
| Recuento | Un sorteo `poisson-count-v1` por clase | Lo fija este plan |
| Ubicación | «Selección dinámica sobre el estado vigente» de cada copia; candidato inválido sin reintento; **fallo si el espacio se agota** (REQ-IND-56, 57) | Sobre la secuencia simulada, antes de que exista ningún individuo |
| Requisitos | REQ-CONF-56, REQ-IND-34, REQ-IND-55 a 57, DTC-067, ACE-107 | REQ-REF-19 («una referencia simulada debe poder incluir repeticiones […] generadas según la configuración aleatoria y regional») |
| Cambia | `src/indel_application.rs`, `src/randomness.rs` | El generador de la referencia simulada |
| Bloqueo | DP-F6-04 (catálogos de azar de F6) | Ninguno: la regla alfa añade filas al catálogo v10, como hizo el plan de *indels* |

El texto viejo es **anterior a la detección** y escrito para la vía directa de
variación aleatoria (F6.5.a). Generar un locus nuevo en un individuo y no en la
referencia **contradice las tres etapas** («no puede existir un microsatélite
variable que no esté en la referencia»): es la contradicción C-1, que este plan
registra y no resuelve.

| Opción | Consecuencia |
|---|---|
| **(a) F6.4.6 pasa a ser el plantado en la referencia** (este plan). El texto viejo se reescribe en el plan de F6 con una nota fechada; la parte «por individuo» queda retirada por las tres etapas o va a una DTF, según decida el responsable en C-1 | Un solo significado; REQ-REF-19 cubierto en su parte aleatoria |
| (b) Dos pasos: F6.4.6 conserva el texto viejo y este plan es un paso nuevo | Deja vivo un paso que la norma vigente hace imposible |

**Recomendación: (a).** Lo que el texto viejo tenía de reutilizable para la
referencia se conserva: misma semilla, motivo sin `N` (REQ-IND-34, trivial
porque los motivos se declaran con A/C/G/T) y trazabilidad de lo sorteado. Lo
que no se trae: el recuento Poisson (DP-SSRA-03) y el fallo por espacio agotado
(DP-SSRA-07).

### DP-SSRA-02. Dónde se declara y cuándo se admite

| Opción | Consecuencia |
|---|---|
| **(a) Tabla `[reference.random_repeats]` dentro de la referencia simulada**, que exige la sección de microsatélites | Junto a lo que ya planta (`repeat_loci`); la regla de REQ-CONF-142 («un tracto plantado en un documento sin la sección se rechaza») se aplica igual |
| (b) Dentro de `[reference.repeat_detection]` | Mezcla construir la referencia con detectar sobre ella, dos etapas distintas |

**Recomendación: (a).** Con referencia suministrada la clave se rechaza por el
esquema (no existe en `$defs.supplied_reference`). Sin la sección de
microsatélites se rechaza con el mismo diagnóstico que hoy recibe un locus
declarado. Nombres en inglés en el TOML, como el resto:

```toml
[reference.random_repeats]

[[reference.random_repeats.motifs]]
motif = "A"
per_mb = 419.13
mean_extra_copies = 0.94

[[reference.random_repeats.motifs]]
motif = "AT"
per_mb = 51.28
mean_extra_copies = 8.8
```

### DP-SSRA-03. Cómo se pide la cantidad

Lo que el usuario quiere fijar es cuántos microsatélites tiene su referencia.
El fondo casual depende de la composición (de 50 a 182/Mb, sección 2.9) y se
suma a lo plantado.

| Opción | Consecuencia |
|---|---|
| **(a) Densidad por megabase, declarada por motivo (`per_mb`) y recuento determinista por secuencia**: `k = ⌊(Σ per_mb) × longitud / 10⁶ + ½⌋` | Predecible: la misma configuración da siempre el mismo número; sin ámbito de recuento ni sorteo Poisson. Una secuencia corta puede quedarse en 0 (redondeo): se publica |
| (b) Densidad con recuento Poisson | Variabilidad del recuento que en una referencia no aporta nada; un ámbito más y un caso de recuento cero por azar |
| (c) Número total para todo el genoma | Hay que repartirlo entre secuencias: una regla más |
| (d) Perfil «como un genoma de referencia» incorporado | Un catálogo con cifras y fuente que mantener; ver DP-SSRA-04 |

**Recomendación: (a), global para todas las secuencias** (cromosomas y
*scaffolds*). La densidad que se pide es la de **tractos plantados**, no la de
loci detectados: el resultado es aproximadamente plantados + fondo. Cifra que
lo apoya: con 538/Mb plantados sobre composición de tomate salen 722/Mb
detectados, frente a 725/Mb del tomate (sección 2.9). Por regiones: ver
DP-SSRA-07.

### DP-SSRA-04. Qué motivos

| Opción | Consecuencia | Contra el tomate (sección 2.9) |
|---|---|---|
| (a) Pesos por longitud de motivo y motivo **uniforme** entre los primitivos de esa longitud | Seis números; ignora que los reales son ricos en A/T | La clase `AT` sería el 16,7 % de los dinucleótidos (`AT` y `TA` de los 12 primitivos) frente al 69,1 % |
| (b) Pesos por longitud y motivo **proporcional a la composición** de la referencia (producto de las frecuencias de sus bases) | Sin campos nuevos de composición | Homopolímeros `A`/`T` 65,6 % frente a 96,3 %; dinucleótidos `AT` 29,6 %, `AG` 31,1 %, `AC` 31,1 %, `CG` 8,1 % frente a 69,1 / 17,6 / 13,1 / 0,2 %. **No se parece** |
| **(c) Tabla explícita de motivos**, cada uno con su densidad (`per_mb`); la hebra se sortea al 50 % (`A` planta `(A)n` o `(T)n`) | Lo que se declara es lo que sale; reproduce cualquier genoma si se mide su tabla | Con la tabla del apéndice A, 86,0 / 10,6 / 3,1 % por longitud frente a 85,7 / 10,6 / 3,2 % |
| (d) Perfil incorporado con nombre (`profile = "tomato-sl4"`) | Cómodo; obliga a mantener un catálogo con fuente y versión | — |

**Recomendación: (c).** Reglas: motivo de 1 a 6 bases A/C/G/T, **primitivo**
(`AA` o `ATAT` se rechazan: la detección los leería como `A` o `AT`, con otro
suelo); dos filas cuyos motivos sean rotación o complemento inverso uno del otro
se rechazan (con la hebra sorteada serían el mismo motivo); al menos una fila;
`per_mb` finito y mayor que 0. La **fase** del motivo es la que se escribe
(`AT` planta `ATAT…`), porque la detección lee el motivo en la fase del inicio
del tramo y cualquier rotación coincide. La tabla del apéndice A se publica
como **ejemplo medido** en la guía (`uso-con-agentes/`), no como valor por
omisión; un perfil incorporado (d) queda en una DTF.

### DP-SSRA-05. Cuántas copias, y relación con el suelo de la detección

Un tracto plantado por debajo del suelo de su longitud de motivo no se
detecta: no variaría y solo cambiaría la referencia.

| Opción | Consecuencia |
|---|---|
| **(a) Copias = suelo de su longitud de motivo + extra**, extra con una **geométrica truncada** de media `mean_extra_copies` (por fila), truncada en el tope de DP-SSRA-07 | Una cifra por motivo; para homopolímeros encaja con el tomate (escalones de algo menos de la mitad, media extra 1,04); para 2 y 3 pb la cola real es más larga que la geométrica, y se declara como limitación |
| (b) Uniforme entre un mínimo y un máximo por fila | Dos cifras, fácil de entender; poco realista |
| (c) Distribución empírica por fila (histograma) | Realista; mucho más que declarar y que juzgar |

**Recomendación: (a), con el suelo obligatorio**: no se plantan tractos por
debajo del suelo (no hay campo para pedirlo). Si el usuario cambia
`min_copies` de la sección de microsatélites, el suelo del plantado cambia con
él: un solo número para lo mismo. La geométrica truncada usa los pesos que ya
calcula el generador de *indels* y la elección ponderada `categorical-f64-v1`;
truncar (repartir la masa por debajo del tope) y no pinzar (acumularla en el
tope) evita un pico artificial. `mean_extra_copies = 0` planta siempre el
suelo. Tramos por debajo del suelo: DTF-068 ya registra su ausencia.

### DP-SSRA-06. Pureza

| Opción | Consecuencia |
|---|---|
| **(a) Solo tractos puros de copias completas** | Cero decisiones nuevas; la detección los acepta siempre (pureza 1) |
| (b) Interrupciones o copia final parcial | Exige decidir DP-F6-07 (dónde van las interrupciones y qué bases toman), sin decidir desde el 14/09/2026 |

**Recomendación: (a).** Cifras: la pureza media de los aceptados en el tomate es
0,9955 y solo el 7,5 % acaba en copia parcial (sección 2.9). Se publica como
limitación. Interrupciones y copia parcial, DTF nueva.

### DP-SSRA-07. Dónde se plantan

Hay que colocar `k` tractos de longitud variable en una secuencia, sin
solaparse entre sí ni con los declarados, sin tocar el borde, sin reintentos y,
a ser posible, sin rechazos que dependan de la semilla.

| Opción | Consecuencia |
|---|---|
| **(a) Ventanas**: la secuencia se parte en `k` ventanas consecutivas `[⌊j·L/k⌋, ⌊(j+1)·L/k⌋)`, **un tracto por ventana**, con inicio uniforme entre los que lo dejan entero dentro de la ventana con un margen fijo `g` a cada lado | Sin solapes por construcción; margen al borde de la secuencia garantizado; coste lineal; **viabilidad comprobable antes de simular** (abajo). La posición de cada tracto es uniforme en el genoma; lo que no es independiente es la de dos vecinos (nunca dos en la misma ventana), que en una referencia no tiene efecto que importe y se declara |
| (b) Uniforme conjunta (repartir el espacio libre entre los `k` tractos al azar, «estrellas y barras») | Uniforme también en la distancia entre vecinos; con declarados en medio deja de ser sencillo, y la cabida depende de las longitudes sorteadas: rechazo según la semilla |
| (c) Selección dinámica entre candidatos válidos y fallo si se agota (texto viejo) | Coste cuadrático con longitudes variables; fallo según la semilla |

**Recomendación: (a)**, con estas reglas:

1. **Margen fijo `g = 10` bases**, publicado en la efectiva, no declarable: dos
   plantados quedan separados por al menos 20 bases de relleno, y cada uno a 10
   del borde de la secuencia. Medido con `g = 10`: ningún par de plantados se
   fundió en un locus, ni a cuatro veces la densidad del tomate (sección 2.9).
   Con `g = 1` bastaría para el borde (REQ-REF-39 pide una base), pero dos
   `(A)n` separados por una `A` se funden.
2. **Tope de copias** por motivo: el menor entre el tope de unidades de la
   sección de microsatélites (200 por omisión: por encima, la detección lo
   descarta como satélite) y lo que cabe en la ventana más corta,
   `⌊(⌊L/k⌋ − 2g) / longitud del motivo⌋`.
3. **Viabilidad, antes de simular**: si para algún motivo el suelo no cabe en
   ese tope, la configuración se rechaza nombrando el motivo, la secuencia, la
   ventana y la densidad. Es determinista: o cabe siempre o no cabe nunca. No
   hay fallo por espacio agotado a mitad de ejecución.
4. **Declarados**: una ventana que se solapa con un locus declarado ampliado en
   `g` por cada lado **no recibe tracto**, y se cuenta como saltada. Es lo más
   simple y la pérdida es de una ventana por declarado.
5. **Regiones.** REQ-REF-19 habla de generación «aleatoria y regional».

   | Subopción | Consecuencia |
   |---|---|
   | (i) Sin regiones; DTF nueva | Lo mínimo; REQ-REF-19 se enmienda para su parte regional |
   | **(ii) Si la sección de microsatélites declara `regions`, se planta solo dentro de ellas** (las ventanas se calculan por región, con la densidad aplicada a la longitud de cada región) | Sin campos nuevos; evita plantar donde no se va a detectar, que sería plantar para nada |
   | (iii) Regiones propias del plantado, con densidad por región | Campos y reglas nuevas |

   **Recomendación: (ii).** Sin ella, con regiones de detección declaradas, cada
   tracto plantado fuera de ellas no se detectaría y quedaría como «no
   detectado» en la publicación. Densidades distintas por región: DTF.
6. **`N` del relleno.** El relleno se hace después de plantar, así que una `N`
   puede caer pegada a un tracto, y entonces la detección lo descarta por borde.
   Medido: con un 1 % de `N`, el 2,9 % de los plantados (sección 2.9). Opciones:
   **aceptarlo y publicarlo** (DP-SSRA-09), o plantar también una base A/C/G/T
   a cada lado, que obliga a publicar y juzgar esas dos bases. **Recomendación:
   aceptarlo**; la fracción de `N` es 0 si no se declara.

### DP-SSRA-08. Azar

| Opción | Consecuencia |
|---|---|
| **(a) Un ámbito nuevo por ventana**, `reference_repeat_planting`, con la referencia, la secuencia y el inicio de la ventana en base uno; dentro, en orden fijo: motivo (`categorical-f64-v1` con las densidades como pesos), hebra (`bernoulli-v1` con 0,5), copias (`categorical-f64-v1` sobre la geométrica truncada) e inicio (`uniform_u64_below`) | Un cambio en una ventana (un declarado nuevo que la salta, otro tope) no desplaza el azar de las demás; una derivación por ventana (unas 725 000 en 1 Gb a densidad de tomate: despreciable) |
| (b) Un ámbito por secuencia, consumido en orden | Un solo flujo: saltar una ventana cambia todas las siguientes |
| (c) Cuatro ámbitos por secuencia, uno por decisión (como el generador de *indels*) | Más filas, y sigue teniendo el problema de (b) |

**Recomendación: (a).** Fila nueva al final de `subseed-scopes-v10.tsv` con
derivación 2, como las cuatro del plan de *indels*; `SUBSEED_CATALOG_VERSION`
sigue en `"10"` y la huella publicada no se mueve (sección 2.3). **Sin la
tabla `random_repeats` no se deriva el ámbito ni se toca la lista de
regiones**, y el relleno consume exactamente lo de antes. Con ella, el relleno
cambia a propósito (sección 2.1).

### DP-SSRA-09. Relación con la detección

REQ-REF-40 y DTC-103 dicen hoy que **«todo tracto plantado debe coincidir con
uno detectado»**, o la configuración se rechaza. Se escribieron pensando en los
tractos plantados por un locus declarado. Aplicado a los plantados al azar:

| Opción | Consecuencia |
|---|---|
| (a) Lectura literal: un plantado al azar sin locus detectado rechaza la ejecución | Rechazo **según la semilla**, que el proyecto evita (C-2 del plan de *indels*); con 1 % de `N` fallaría casi siempre (158 de 5 384) |
| **(b) No se exige**: el plantado al azar es secuencia de la referencia, no un locus declarado. La detección manda, como para el fondo casual. Se publica, por tracto, qué locus lo cubre o que ninguno | Sin rechazos por azar; el usuario ve cuántos se perdieron y por qué |
| (c) Se reintenta el tracto que no se detecta | Reintentos que la norma prohíbe (REQ-IND-56) y un plantador que depende del detector |

**Recomendación: (b)**, con la enmienda de REQ-REF-40 y DTC-103 («todo tracto
plantado **por un locus declarado**»). Cifras: sin `N`, cero perdidos a la
densidad del tomate y a cuatro veces ella; con 1 % de `N`, 2,9 %. Las otras
formas de perderlo —que un tramo casual de puntuación mayor lo pise más de una
copia, o que el relleno lo prolongue más allá del tope de 200— son posibles en
teoría y no aparecieron en 26 920 plantados.

**Lo que no cambia:** la detección. Los plantados al azar entran en el catálogo
con origen `detected` y las fronteras del detector; no sustituyen a nada ni
llevan identificador propio. Un locus declarado sigue siendo lo único que
ajusta parámetros.

### DP-SSRA-10. Publicación

Qué hay que poder distinguir: un tracto plantado al azar, uno declarado y uno
que salió por casualidad.

| Opción | Consecuencia |
|---|---|
| **(a) Tabla `planted_repeats.tsv`**, una fila por tracto plantado al azar en orden de secuencia e inicio, con `sequence_id`, `start`, `end` (base uno, cerrada), `motif` (tal como quedó en la referencia, ya con la hebra), `copies` y `locus_id` (el primer locus del catálogo publicado que lo solapa con motivo rotado, o `.`). La efectiva la enlaza con huella; el manifiesto general la lista | El juez puede regenerar el FASTA sin llamar al plantador (2.5); el usuario sabe qué es plantado (fila con `locus_id`), qué es casual (locus del catálogo que no aparece en ninguna fila), qué es declarado (origen `declared`) y qué se perdió (`.`). Unos 40 bytes por fila: 28 MB en 1 Gb a densidad de tomate |
| (b) La lista dentro de la efectiva (JSON) | La entrega 4 bis del plan de detección sacó los detectados de la efectiva justo por peso; volvería a crecer con el genoma |
| (c) No publicar la lista; el juez rehace el plantado con la función del productor | Juez circular en el plantado; el usuario no distingue plantado de casual |
| (d) Origen nuevo `planted` en el catálogo | Un plantado prolongado por el relleno ya no tiene las fronteras plantadas (53 % medido); habría que decidir qué es «plantado» en el catálogo, y los perdidos no aparecerían |

**Recomendación: (a).** Además, la efectiva publica un bloque
`reference.random_repeats` con: la tabla declarada; el margen `g`; la versión
del algoritmo (`ssr-planting-v1`); el ámbito y la versión del catálogo de azar;
dónde se planta (secuencias enteras o regiones de detección); y los recuentos
por secuencia (ventanas, saltadas por un declarado, plantados, con locus y sin
locus). **Sin la tabla `random_repeats`, ni la clave existe en la efectiva ni se
escribe el fichero**, para no mover bytes. **Sin individuos** no hay catálogo
(2.2), y todas las filas llevan `.`: la tabla sigue diciendo dónde está cada
tracto, que es lo que necesita quien solo quiere el FASTA para usarlo después.
**La verdad y el VCF no necesitan nada**: describen las copias respecto de la
referencia, y los loci salen del catálogo como siempre. El fichero se escribe
junto al catálogo (`publish_repeat_catalog`) y forma parte de la misma unidad
en un paquete fallido.

### DP-SSRA-11. Jueces

| Opción | Consecuencia |
|---|---|
| **(a) Ampliar los dos jueces que ya existen**: el de los recursos publicados (`src/results.rs`, que ya regenera la referencia) lee la tabla y comprueba sus reglas con aritmética propia; el del catálogo (`src/repeat_catalog_validation.rs`) juzga la columna `locus_id` contra el catálogo y el FASTA | Sin módulo nuevo en la puerta de cobertura; los dos ya están en ella y solo cambian sus filas de la línea base |
| (b) Módulo juez propio | Hay que registrarlo en los cuatro sitios que exige `CLAUDE.md` §7 |

**Recomendación: (a).** Qué comprueba el de recursos, sin llamar al plantador:
cada fila en su secuencia y dentro de ella; longitud = copias × motivo; motivo
de la tabla o su complemento inverso; copias entre el suelo y el tope (2 de
DP-SSRA-07, recalculado); una fila como mucho por ventana, entera dentro de ella
con el margen; ninguna en una ventana saltada; tantas filas como ventanas no
saltadas; orden; y después la **regeneración del FASTA** con los declarados y
los plantados construidos con su propio cálculo. El del catálogo: un `locus_id`
existe, solapa la fila y su motivo es una rotación del plantado; un `.` no tiene
ningún locus del catálogo que lo solape con motivo rotado. **Lo que no pueden
comprobar, dicho en su documentación:** que el sorteo siga la distribución
declarada (eso lo prueban los vectores congelados y las pruebas estadísticas del
paso F6.4.6.5) ni que la tabla venga de esa semilla.

### DP-SSRA-12. Marimo

**Recomendación:** en el panel de la referencia, visible solo con
`kind = "simulated"` y con la casilla de microsatélites marcada: una casilla
«Plantar microsatélites al azar» y una tabla editable de tres columnas
(`motif`, `per_mb`, `mean_extra_copies`), **vacía de partida**: la interfaz no
rellena nada, como manda REQ-UI-17 para el deslizamiento común, y una tabla vacía
la rechaza el lector. Sin botón de «cargar la tabla del tomate»: el ejemplo
está en la guía. Equivalencia interfaz → TOML → efectiva (REQ-UI-01).

### DP-SSRA-13. Textos publicados que este plan deja falsos

`INDEL_GENERATOR_LIMITATIONS[1]` y su copia en DTC-106 (sección 2.8).

| Opción | Consecuencia |
|---|---|
| **(a) Reescribirlo una vez**: «En un genoma simulado solo varían los tractos plantados —declarados o al azar— y los microsatélites que el relleno produce por casualidad y la detección encuentra.» | Cambia a propósito los bytes de la efectiva de toda ejecución con `generate.indels`, con nota fechada; ninguna huella congelada lo cubre (comprobado: ninguna prueba congela un escenario con `generate.indels`) |
| (b) Texto distinto según haya o no `random_repeats` | Dos textos para una sola limitación |

**Recomendación: (a).**

---

## 4. Cambios normativos previos (propuesta)

Nada de esto se ha aplicado. Se escriben en la entrega 0, tras cerrar la
sección 3, con nota fechada en cada texto enmendado.

### 4.1. Especificación (`especificaciones-0.1.md`)

- **REQ-REF-19**: precisar que la generación aleatoria es el plantado de
  REQ-CONF-144 (tractos puros, motivos de una tabla, antes del relleno); su
  parte «regional» queda cubierta por las regiones de detección
  (DP-SSRA-07 (ii)) o va a la DTF de regiones.
- **REQ-REF-38**: sustituir «Generar loci de repetición al azar en un genoma
  simulado queda para F6.4.6 y no se ve afectado» por la remisión a REQ-CONF-144.
- **REQ-REF-40**: «todo tracto plantado **por un locus declarado**»; los
  plantados al azar no tienen que coincidir (DP-SSRA-09).
- **REQ-CONF-56**: según lo que decida el responsable en C-1.
- **REQ-CONF-144 (nuevo)**: la tabla `[reference.random_repeats]`, solo con
  referencia simulada y con la sección de microsatélites; las reglas de
  DP-SSRA-03 a 08; los rechazos previos (motivo no primitivo, de 7 o más pb,
  repetido por rotación o complemento, densidad no positiva, viabilidad).
- **REQ-MAN-99 (nuevo)**: `planted_repeats.tsv` y el bloque de la efectiva
  (DP-SSRA-10).
- **REQ-VAL-65 (nuevo)**: lo que comprueban los dos jueces (DP-SSRA-11).
- **REQ-UI-17**: ampliar con el control y la tabla de DP-SSRA-12.
- **ACE nuevo** (el siguiente libre): misma semilla y misma tabla dan el mismo
  FASTA; un cambio en una ventana no mueve las demás; sin la tabla, los bytes
  son los de antes.

### 4.2. Decisiones técnicas (`decisiones-tecnicas-0.1.md`)

- **DTC-108 (nueva)**: el algoritmo `ssr-planting-v1` (ventanas, margen,
  tope, viabilidad, ámbito por ventana, orden de los sorteos, redondeo del
  recuento), la publicación y los jueces.
- **DTC-103**, apartado «Coincidencia de los declarados»: la misma enmienda que
  REQ-REF-40.
- **DTC-106**: nota fechada con el texto nuevo de la limitación (DP-SSRA-13).
- **DTC-096**: nota de que el ámbito nuevo cumple su propiedad (añadir o mover
  un declarado solo cambia la ventana que lo contiene).

### 4.3. Registro de ampliaciones futuras

DTF nuevas: (1) plantado al azar con interrupciones y copia final parcial
(depende de DP-F6-07); (2) densidades distintas por región; (3) perfiles
incorporados («como el tomate»); (4) plantado al azar en referencia
suministrada; (5) según C-1, loci de repetición nuevos por individuo. DTF-068
gana la remisión: el plantado no cubre los tramos por debajo del suelo.

### 4.4. Hoja de ruta y plan de F6

- `hoja-de-ruta-0.1.md`, F6.4.a: la frase «Generar microsatélites al azar en
  genomas simulados es posterior (F6.4.6)» pasa a remitir a este plan.
- `plan-implementacion-f6-0.1.md`: F6.4.6 reescrito con nota fechada
  (DP-SSRA-01); la parte aleatoria de F6.4.2 remite a F6.4.6; el bloqueo por
  DP-F6-04 se retira para este paso (la regla alfa añade la fila al catálogo
  v10).

### 4.5. Esquemas y catálogos (retocados en su versión, regla alfa)

- `schemas/config-general-v4.schema.json`: `random_repeats` en
  `$defs.simulated_reference` y su definición; exige `repeat_detection`.
- `schemas/effective-config-v6.schema.json`: `reference.random_repeats`,
  opcional.
- `schemas/manifest-general-v6.schema.json`: el artefacto
  `planted-repeats-tsv` si el esquema enumera los artefactos.
- `catalogs/subseed-scopes-v10.tsv`: fila `reference_repeat_planting`;
  `catalogs/README.md`: nota fechada.

### 4.6. Arquitectura

`arquitectura-0.1.md` describe hoy los microsatélites (sección añadida por el
plan de detección). Párrafo nuevo: el plantado es parte de la construcción de
la referencia (etapa 1), en `src/reference_generation.rs` o en un módulo
hermano que solo produce regiones.

---

## 5. Comprobación de cambios involuntarios

**Qué se comprueba:** una ejecución **sin** la tabla `random_repeats` publica
los mismos bytes que el commit base `7acd7e9`. **Lo único que cambia a
propósito** es el texto de la limitación de DP-SSRA-13, en la efectiva de las
ejecuciones con `generate.indels`. Las huellas se toman con el binario del
commit base, compilado en un árbol extraído con `git archive` y su propio
directorio de compilación; comparar dos ejecuciones del binario nuevo sería
circular.

Escenarios:

1. *(existe)* `tests/repeat_detection_frozen_identity.rs`, escenario 1:
   referencia simulada sin microsatélites. Vigila el relleno.
2. *(existe)* `tests/indel_baseline_frozen_identity.rs`, escenario 6:
   referencia simulada con matriz generada estocástica.
3. *(existen)* el resto de huellas de esos dos ficheros, de
   `tests/repeat_scale_frozen_identity.rs` y de `tests/pcr_frozen_identity.rs`:
   no tocan la referencia simulada, pero sí la publicación del catálogo, donde se
   escribe el fichero nuevo.
4. **Nuevo (escenario 10):** referencia simulada con la sección de
   microsatélites, **dos loci declarados** —uno de un motivo y uno compuesto
   con `reference_units`— en dos secuencias, matriz generada y VCF. Es el
   camino que plantan los declarados (2.1) y que ninguna huella cubre (2.7). Se
   verifica fallando: desplazar en una base el tracto plantado en una copia del
   árbol tiene que matarlo; el SHA del fichero mutado se anota antes y después.

Cada huella cubre todos los ficheros publicados.

---

## 6. Entregas y pasos

**Orden y por qué.** Primero normas y línea base. Después el plantado como
función pura, probada aislada con verdad conocida, antes de conectarla a la
ejecución. Después la publicación y los jueces, que necesitan la tabla. Marimo
y la guía al final, sobre el contrato ya fijo. Cada entrega termina en pausa.

Las puertas de `CLAUDE.md` §7 se ejecutan al cerrar cada paso que toque
código; en cada paso se nombran solo las comprobaciones propias. **Toda
regresión se verifica fallando contra la variante defectuosa que se nombra,
mutando una copia fuera del árbol real**, con SHA antes y después.

### Entrega 0 — Normas y línea base

- ☑ **F6.4.6.1.** Textos normativos de la sección 4 escritos y aprobados.
  *Redactados el 06/11/2026; aprobados por el responsable el 07/11/2026.*
  Especificación: REQ-CONF-144, REQ-MAN-99, REQ-VAL-65 y ACE-122 nuevos;
  REQ-REF-19, REQ-REF-38, REQ-REF-40, REQ-CONF-56, REQ-IND-34, REQ-IND-55 y
  REQ-UI-17 enmendados con nota fechada, y un párrafo de estado en la
  sección 1. Decisiones técnicas: DTC-108 nueva y notas fechadas en DTC-096,
  DTC-103, DTC-104 y DTC-106. Ampliaciones futuras: DTF-072 (interrupciones y
  copia parcial), DTF-073 (densidades por región), DTF-074 (perfiles
  incorporados), DTF-075 (referencia suministrada) y DTF-076 (loci nuevos por
  individuo), cada una con su fila; nota en DTF-068. Hoja de ruta (F6.4.a),
  plan de F6 (F6.4.6 reescrito con el texto viejo conservado, F6.4.2 remitido,
  DP-F6-04 sin F6.4.6), arquitectura (apartado 16.7) y trazabilidad (tres filas
  nuevas, siete notas). `grep "todo tracto plantado"` en `design/` solo
  devuelve el texto enmendado de REQ-REF-40, su nota y este plan. **No** se
  tocaron esquemas ni catálogos (sección 4.5): son de las entregas 1 y 2.
  - Depende de: cierre de DP-SSRA-01 a 11 y 13, y de C-1.
  - Procede de: sección 3; sección 4.
  - Cambia: `design/especificaciones-0.1.md`,
    `design/decisiones-tecnicas-0.1.md`,
    `design/registro-ampliaciones-futuras-0.1.md`, `design/hoja-de-ruta-0.1.md`,
    `design/plan-implementacion-f6-0.1.md`, `design/arquitectura-0.1.md`,
    `design/trazabilidad-requisitos-0.1.md`.
  - Se comprueba con: lectura del responsable; `grep` de «todo tracto
    plantado» devuelve solo textos con la enmienda; cada DTF nueva tiene fila.
- ✅ **F6.4.6.2.** Huella del escenario 10 congelada con el commit base.
  *Hecho el 06/11/2026* en un fichero hermano,
  `tests/random_repeats_baseline_frozen_identity.rs`: `chr1` de 2000 bases con
  un `(AC)12` declarado en 701–724 sin alelos propios (deslizamiento común) y
  `chr2` de 1500 con un `(CAG)4(CA)9` declarado en 301–330 con
  `reference_units`, composición A/T 0,4 para que el relleno deje además
  homopolímeros detectados, matriz generada de 30 SNV y VCF comprimido; trece
  huellas, todos los ficheros publicados. Literales obtenidos ejecutando el
  mismo fichero en un árbol `git archive 7acd7e9` con su propio directorio de
  compilación; en verde en el árbol real. Verificada fallando en esa copia
  (detalle y SHA en la cabecera de la prueba): desplazar el tracto en
  `simulated_repeat_tracts` mata la ejecución en el juez de los recursos; el
  mismo desplazamiento también en el juez mata el control; consumir una
  palabra por base declarada en el relleno mata la huella (y confirma C-7).
  - Depende de: F6.4.6.1.
  - Procede de: sección 5.
  - Cambia: `tests/indel_baseline_frozen_identity.rs` o un fichero hermano
    `tests/random_repeats_baseline_frozen_identity.rs`.
  - Se comprueba con: literales obtenidos ejecutando el mismo fichero en un
    árbol `git archive 7acd7e9` con su propio directorio de compilación;
    `cargo test --locked --test <fichero>` en verde en el árbol real. **Debe
    fallar contra:** desplazar una base el tracto plantado en
    `simulated_repeat_tracts` (copia aparte, SHA antes y después).

> Revisión de la entrega 0: el responsable aprueba el texto normativo. No
> continuar hasta confirmarlo.

### Entrega 1 — El plantado en la referencia

- ☐ **F6.4.6.3.** Lectura y resolución de `[reference.random_repeats]`, con
  sus rechazos previos.
  - Depende de: F6.4.6.1.
  - Procede de: REQ-CONF-144; DP-SSRA-02 a 05 y 07.
  - Cambia: `schemas/config-general-v4.schema.json`, `src/configuration.rs`,
    `src/adapters.rs` (lector TOML), `src/application.rs` (resolución
    efectiva, sin publicar todavía).
  - Se comprueba con: pruebas de rechazo, cada una nombrando campo y valor:
    tabla sin la sección de microsatélites; tabla con referencia suministrada
    (esquema y lector); motivo vacío, con `N`, de 7 pb, no primitivo (`AA`,
    `ATAT`); dos filas `AT` y `TA`; dos filas `AC` y `GT` (complemento
    inverso); `per_mb` 0, negativo o no finito; `mean_extra_copies` negativa;
    tabla sin filas; viabilidad: suelo que no cabe en la ventana más corta.
    **Debe fallar contra:** un lector que compare solo rotaciones y no el
    complemento inverso (`AC`/`GT` pasa); una viabilidad calculada con la
    ventana media `L/k` en vez de la más corta `⌊L/k⌋` (fixture con `L` y `k`
    elegidos para que el suelo quepa en `L/k` y no en `⌊L/k⌋`).
- ☐ **F6.4.6.4.** Ámbito `reference_repeat_planting` en el catálogo v10.
  - Depende de: F6.4.6.1.
  - Procede de: DP-SSRA-08; DTC-108.
  - Cambia: `catalogs/subseed-scopes-v10.tsv` (fila al final, derivación 2),
    `catalogs/README.md`, `src/randomness.rs`, `tests/subseed_derivation.rs`
    (huella del fichero, con la decisión escrita).
  - Se comprueba con: vector de la fila nueva con material escrito a mano y
    BLAKE3 en un proyecto aparte, como las filas de *indels*; prueba que pide
    la subsemilla a `derive_subseed` y la compara con la fila; cambiar cualquier
    componente cambia la subsemilla. `SUBSEED_CATALOG_VERSION` sigue en `"10"`.
    **Debe fallar contra:** alterar una fila anterior (la caza el prefijo
    congelado); intercambiar secuencia e inicio de ventana en el material.
- ☐ **F6.4.6.5.** Plantador como función pura: de la tabla efectiva, las
  secuencias, los declarados y la semilla, devuelve la lista de tractos y los
  recuentos.
  - Depende de: F6.4.6.3, F6.4.6.4.
  - Procede de: DP-SSRA-03 a 08; DTC-108.
  - Cambia: `src/reference_generation.rs` o módulo hermano
    (`src/repeat_planting.rs`), sin conectar a la ejecución.
  - Se comprueba con:
    1. **Ventanas y margen, con fixture saturado**: ventanas del tamaño
       mínimo viable (suelo × motivo + 2g), de modo que casi todo inicio esté
       pegado a un margen; en todas las ventanas de varias semillas, cada tracto
       entero dentro de su ventana con `g` bases a cada lado. **Debe fallar
       contra:** el límite superior del inicio desplazado en una base.
    2. **Declarados**: una ventana con un declarado no recibe tracto, y ninguno
       queda a menos de `g` de él. **Debe fallar contra:** no saltar la
       ventana (con la ventana mínima, el tracto pisa el margen del declarado).
    3. **Hebra**: en 10 000 tractos de una tabla con solo `A`, la fracción de
       `(T)n` está entre 0,48 y 0,52 con semilla fija. **Debe fallar contra:**
       una hebra que nunca invierta.
    4. **Copias truncadas, no pinzadas**: tope pequeño (ventana corta) y media
       alta; la frecuencia en el tope coincide con la de la geométrica
       truncada calculada **en la prueba**. **Debe fallar contra:** pinzar en el
       tope (acumula ahí toda la cola).
    5. **Recuento** `⌊D·L/10⁶ + ½⌋` con un caso en el ½ exacto escrito en la
       prueba. **Debe fallar contra:** truncar en vez de redondear.
    6. **Vectores congelados**: para una semilla y una tabla, la lista entera y
       las palabras consumidas por ventana. **Debe fallar contra:** sortear el
       inicio antes que las copias.
    7. **Localidad**: añadir un declarado cambia solo la ventana que lo
       contiene. **Debe fallar contra:** un solo flujo por secuencia (opción
       (b) de DP-SSRA-08).
- ☐ **F6.4.6.6.** El plantado entra en la construcción de la referencia, y la
  validación de regiones deja de ser cuadrática.
  - Depende de: F6.4.6.5, F6.4.6.2.
  - Procede de: DP-SSRA-07, 08; REQ-REF-19.
  - Cambia: `src/execution.rs` (rama `Simulated` de la preparación),
    `src/reference_generation.rs` (`plan_regions` ordenando por secuencia e
    inicio y comparando vecinos).
  - Se comprueba con: con la fuente instrumentable de
    `generate_reference_from_source`, el relleno consume exactamente
    `L − bases plantadas − bases declaradas` palabras; el FASTA contiene cada
    tracto en su sitio (búsqueda escrita en la prueba); misma semilla, mismo
    FASTA; huellas de la sección 5 intactas. Regiones solapadas declaradas en
    orden no contiguo (la primera y la tercera) siguen rechazándose. **Debe
    fallar contra:** comparar solo regiones consecutivas **en el orden de
    declaración** (la pareja primera–tercera se cuela); plantar aunque falte la
    tabla (el escenario 1 de la huella muere).

> Revisión de la entrega 1: plantado y referencia, con las cifras de la
> sección 2.9 repetidas con el producto (densidad detectada con la tabla del
> apéndice A sobre 10 Mb de composición de tomate: unos 720/Mb). No continuar
> hasta confirmar.

### Entrega 2 — Publicación y jueces

- ☐ **F6.4.6.7.** `planted_repeats.tsv`, el bloque `reference.random_repeats`
  de la efectiva y el artefacto del manifiesto.
  - Depende de: F6.4.6.6.
  - Procede de: REQ-MAN-99; DP-SSRA-10.
  - Cambia: `src/execution.rs` (`publish_repeat_catalog`), `src/results.rs`
    (bytes de la tabla y bloque de la efectiva),
    `schemas/effective-config-v6.schema.json`,
    `schemas/manifest-general-v6.schema.json`.
  - Se comprueba con: validador externo de esquemas sobre una ejecución con y
    sin tabla; sin tabla, la clave no existe y el fichero no se escribe
    (huellas intactas); sin individuos, todas las filas con `.`; con
    individuos, `locus_id` coincide con un cálculo escrito en la prueba sobre el
    catálogo publicado. **Debe fallar contra:** casar plantado y locus por
    inicio igual en vez de por solape con motivo rotado (el 53 % de los
    plantados tiene fronteras distintas, sección 2.9, así que el fixture de
    homopolímeros lo caza); escribir la clave con `null` cuando no hay tabla.
- ☐ **F6.4.6.8.** El juez de los recursos publicados juzga la tabla y regenera
  el FASTA con los plantados.
  - Depende de: F6.4.6.7.
  - Procede de: REQ-VAL-65; DP-SSRA-11.
  - Cambia: `src/results.rs` (`validate_generated_reference` y una lectora de
    la tabla con aritmética propia),
    `scripts/guard-coverage-baseline.tsv` (fila del juez de recursos).
  - Se comprueba con: una mutación de lo publicado por regla de DP-SSRA-11
    (fila desplazada una base; fila movida a la ventana vecina sin solapar
    nada; fila en ventana saltada; copias bajo el suelo; motivo fuera de la
    tabla; una fila menos; tabla con huella distinta de la enlazada), cada una
    rechazada nombrando la regla; si una no puede ejercitarse porque otra
    comprobación la caza antes, se dice en su docstring. **Debe fallar contra:**
    un juez que llame al plantador del productor (prueba que cambia el
    plantador en una copia y comprueba que el juez lo rechaza); un juez que
    salte las filas plantadas al regenerar (la comparación base a base muere).
- ☐ **F6.4.6.9.** El juez del catálogo juzga la columna `locus_id`.
  - Depende de: F6.4.6.7.
  - Procede de: REQ-VAL-65; DP-SSRA-09, 11.
  - Cambia: `src/repeat_catalog_validation.rs`,
    `scripts/guard-coverage-baseline.tsv`.
  - Se comprueba con: `locus_id` inexistente, que no solapa o de motivo no
    rotado, rechazados; un `.` con un locus que lo cubre, rechazado; un
    plantado de verdad perdido (relleno con un 20 % de `N`, fixture saturado
    que garantiza pérdidas) aceptado con `.` y la ejecución en `complete`.
    **Debe fallar contra:** la lectura literal de REQ-REF-40 (rechazar el
    plantado perdido); un juez que acepte `.` sin mirar el catálogo.

> Revisión de la entrega 2: revisión adversarial independiente de las
> entregas 1 y 2 (Opus, sobre copia extraída con `git archive`). No continuar
> hasta confirmar.

### Entrega 3 — Marimo, guía y texto de la limitación

- ☐ **F6.4.6.10.** Marimo: casilla y tabla de DP-SSRA-12.
  - Depende de: F6.4.6.3.
  - Procede de: REQ-UI-17 enmendado; DP-SSRA-12.
  - Cambia: `ui/config_editor.py`, `ui/gps_app.py`,
    `tests_ui/test_repeat_detection_ui.py` o un fichero hermano.
  - Se comprueba con: la tabla escribe el mismo TOML que uno escrito a mano;
    el TOML importado vuelve a la misma tabla; con tabla vacía el documento sale
    sin filas y el lector lo rechaza; con referencia suministrada el control no
    aparece. `marimo check --strict` y `unittest` de `tests_ui`. **Debe fallar
    contra:** una tabla que nazca con una fila de ejemplo.
- ☐ **F6.4.6.11.** Texto de la limitación de *indels* y ejemplo en la guía.
  - Depende de: F6.4.6.7.
  - Procede de: DP-SSRA-13; DP-SSRA-04 (tabla de ejemplo).
  - Cambia: `src/population_snvs.rs` (`INDEL_GENERATOR_LIMITATIONS[1]`),
    `uso-con-agentes/CLAUDE.md` (sección de microsatélites y trampas),
    `uso-con-agentes/ejemplos/ssr-azar/` (TOML con la tabla del apéndice A y
    su README con las cifras comprobadas al ejecutarlo).
  - Se comprueba con: la prueba que fija el texto publicado; el ejemplo pasa
    `validate` y `run`, y el README da las cifras de esa ejecución. **Debe
    fallar contra:** dejar el texto viejo (la prueba del texto muere).

> Revisión de la entrega 3: comprobar paridad y ejemplo. No continuar hasta
> confirmar.

### Entrega 4 — Cierre

- ☐ **F6.4.6.12.** Medición con el producto y registro de la reapertura.
  - Depende de: F6.4.6.11.
  - Procede de: sección 5; sección 2.9.
  - Cambia: este plan (sección de cierre), `design/plan-implementacion-f6-0.1.md`
    (estado de F6.4.6), `design/hoja-de-ruta-0.1.md`.
  - Se comprueba con: la tabla de la sección 2.9 repetida con el producto en
    lugar del prototipo (densidad y reparto detectados; plantados perdidos sin
    y con `N`); tiempo y memoria del plantado a densidad de tomate sobre 78 Mb;
    comparación de bytes de todos los escenarios congelados contra el commit
    base, con cada diferencia atribuida a su decisión (solo DP-SSRA-13);
    puertas completas de `CLAUDE.md` §7 con el entorno comprobado.

> Revisión de cierre: verificación del agente raíz. Commit solo con
> autorización expresa.

---

## 7. Riesgos

| Paso | Forma del defecto recurrente que más amenaza | Cómo se evita |
|---|---|---|
| F6.4.6.2 | **Oráculo circular**: huella tomada con el binario nuevo | Binario del commit base en árbol aparte |
| F6.4.6.2 | **Mutación que no muta** | Mutación de control que desplaza el tracto; SHA antes y después |
| F6.4.6.3 | **Fixture degenerado**: una viabilidad con la ventana media pasa si `L` es múltiplo de `k` | `L` y `k` elegidos para que `L/k` y `⌊L/k⌋` den distinto |
| F6.4.6.5 | **Fixture degenerado**: con ventanas grandes, un error de una base en el inicio casi nunca toca el margen | Ventanas del tamaño mínimo viable |
| F6.4.6.5 | **Aserción implicada**: una prueba estadística con tolerancia tan ancha que la variante defectuosa también pasa | Calcular en la prueba el valor de la variante defectuosa y comprobar que cae fuera |
| F6.4.6.6 | Validación de regiones que sigue cuadrática sin que ninguna prueba lo note | Medición en F6.4.6.12 sobre 78 Mb; la prueba de corrección cubre el orden no contiguo |
| F6.4.6.7 | **Identidad escrita a mano**: `locus_id` casado por inicio igual | Fixture de homopolímeros, que el relleno prolonga |
| F6.4.6.8 | **Juez espejo**: llamar al plantador del productor | Aritmética propia; prueba que cambia el plantador |
| F6.4.6.8, 9 | **Guarda descubierta**: otra comprobación caza antes | Una mutación por regla; si no puede ejercitarse, el docstring lo dice |
| Todas | Puerta medida con el entorno equivocado (`python3`, `bcftools`) | Comprobar versiones antes de dar una cifra |

Dos riesgos más, que no son pruebas:

- **La expectativa del usuario.** Pedir 540/Mb no da 540/Mb detectados: da
  plantados + fondo casual, y el fondo depende de la composición (50 a 182/Mb).
  La guía lo explica con las cifras medidas, y la efectiva publica los
  plantados y el catálogo los detectados.
- **Realismo de la forma.** Tractos puros, copias geométricas sobre el suelo,
  vecinos nunca en la misma ventana: suficiente para probar un llamador; no es
  un modelo de la evolución de los microsatélites. Se publica como limitación.

## 8. Tamaño relativo

Escala: S pequeño, M mediano, L grande. Comparado con el plan de *indels*,
donde su entrega 4 (generador y Marimo) fue M.

| Entrega | Tamaño | Por qué |
|---|---|---|
| 0 — normas y línea base | M | Varios textos normativos; una huella nueva |
| 1 — plantado | M | Función pura pequeña con muchos casos; un cambio de una función en la ejecución |
| 2 — publicación y jueces | M | Una tabla, un bloque y dos jueces que ya existen |
| 3 — Marimo y guía | S | Un control y una tabla; un ejemplo |
| 4 — cierre | S | Medición y registro |

## 9. Contradicciones encontradas

- **C-1. Loci de repetición al azar «por individuo» frente a las tres etapas.**
  REQ-CONF-56 pide generar loci de repetición «al azar mediante las mismas
  reglas globales, regionales, **individuales** y reproducibles de la
  generación de variantes»; REQ-IND-55 incluye las «repeticiones en tándem»
  entre las clases de eventos aleatorios que se sortean y colocan sobre el
  estado de cada individuo después de los eventos explícitos; el texto viejo
  de F6.4.6 lo desarrolla así. Pero REQ-REF-38 dice: «**No puede existir un
  microsatélite variable que no esté en la secuencia de referencia que usa la
  simulación.**» Un locus nuevo creado en un individuo no está en la referencia.
  REQ-REF-38 añade además que «Generar loci de repetición al azar en un genoma
  simulado queda para F6.4.6 y no se ve afectado», lo que da por compatibles
  dos cosas que no lo son. **No la resuelvo.** Si «eventos de repeticiones en
  tándem» de REQ-IND-55 significa **mutar** loci que ya existen (REQ-IND-35), no
  hay contradicción y es trabajo de F6.4.4 y F6.5.a; si significa **crear**
  loci, sí la hay. Lo decide el responsable (DP-SSRA-01).
- **C-2. «Todo tracto plantado debe coincidir con uno detectado»** (REQ-REF-40,
  DTC-103) leído sobre los plantados al azar obliga a rechazar según la
  semilla. Se escribió para los plantados por un locus declarado. Propuesta en
  DP-SSRA-09; necesita la enmienda.
- **C-3. Una limitación publicada ya es inexacta.**
  `INDEL_GENERATOR_LIMITATIONS[1]` y DTC-106 dicen que en un genoma simulado
  «solo varían los tractos plantados». Hoy también varían los microsatélites
  casuales que la detección encuentra (50 a 182/Mb medidos, sección 2.9). Este
  plan lo hará más falso. Propuesta en DP-SSRA-13.
- **C-4. REQ-REF-19 pide generación «aleatoria y regional»**; lo mínimo que
  este plan propone cubre la parte regional solo a través de las regiones de
  detección (DP-SSRA-07 (ii)). Si el responsable elige (i), REQ-REF-19 se
  enmienda.
- **C-5. Dos pasos F6.4.2 distintos.** La hoja de ruta (F6.4.a, línea 548)
  llama «paso F6.4.2, hecho» a la guarda de admisión, que es el F6.4.2 de
  `plan-implementacion-repeticiones-pcr-0.1.md`. El F6.4.2 de
  `plan-implementacion-f6-0.1.md` (sin hacer, ☐) es otra cosa: «incluir
  repeticiones en una referencia simulada, en loci concretos o generados por
  configuración aleatoria y regional», y se solapa con F6.4.6. No cambia el
  alcance; la sección 4.4 propone la remisión.
- **C-6. El plan de F6 bloquea F6.4.6 por DP-F6-04** (catálogos de azar de F6
  sin decidir). Con la regla alfa, el plan de *indels* añadió sus ámbitos al
  catálogo v10 sin esa decisión; este plan propone lo mismo (DP-SSRA-08). Si el
  responsable quiere mantener el bloqueo, este plan espera a DP-F6-04.
- **C-7 (menor, de texto). Un docstring del generador afirma algo que el
  código no hace.** `generate_reference_with_regions`
  (`src/reference_generation.rs`, hacia la línea 72) dice que un generador que
  rellenase todo y sobrescribiese después «produciría el mismo FASTA y solo se
  distingue por ese consumo». Leyendo `generate_reference_from_source`, cada
  base no declarada toma la palabra siguiente del flujo; si se consumiera una
  palabra también por cada base declarada, las bases **posteriores** a la
  primera región tomarían otras palabras y el FASTA cambiaría. Leído, no
  ejecutado. No afecta al alcance; importa porque el paso F6.4.6.6 se apoya en
  ese consumo, y conviene corregir el texto al tocar el fichero.

## 10. Matriz de cierre

| Entrega | Resultado | Evidencia | Riesgo protegido |
|---|---|---|---|
| 0 | Normas aprobadas; huella de la referencia simulada con declarados | Huella del binario base que muere al desplazar un tracto | Cambio silencioso en lo que ya planta |
| 1 | Plantado al azar en la referencia simulada, sin rechazos por azar | Fixture saturado de ventanas; vectores congelados; consumo del relleno contado; huellas intactas sin la tabla | Tractos solapados o pegados al borde; azar no local; bytes movidos sin la opción |
| 2 | Tabla de plantados publicada y juzgada | Una mutación por regla del juez; juez sin el plantador; `locus_id` con plantados prolongados y perdidos | FASTA que no corresponde a lo publicado; plantados perdidos sin aviso |
| 3 | Paridad Marimo, guía y limitación al día | Equivalencia interfaz–TOML; ejemplo ejecutado | Opción sin control; usuario que espera otra densidad |
| 4 | Reapertura registrada | Densidad medida con el producto; bytes comparados con `7acd7e9`, cada diferencia atribuida | Ampliación presentada como añadido silencioso |

---

## Apéndice A. Tabla de ejemplo medida en el tomate reducido

Para cada clase de motivo (rotación y complemento inverso), la densidad en el
tomate reducido **menos** la de una secuencia al azar de 10 Mb con la misma
composición (lo que el relleno ya da por casualidad), con al menos 0,1 por Mb.
`mean_extra_copies` es la media de copias por encima del suelo **de lo
detectado** en el tomate, orientativa: en `A` incluye el fondo. Total: 540,7
tractos/Mb en 22 clases. Es la tabla que usó el prototipo de la sección 2.9
(con algunas filas de menos de 0,2/Mb omitidas allí: 538,4/Mb).

| `motif` | `per_mb` | `mean_extra_copies` |
|---|---:|---:|
| A | 419,13 | 0,94 |
| C | 21,51 | 3,78 |
| AT | 51,28 | 8,80 |
| AG | 13,44 | 2,41 |
| AC | 10,04 | 3,96 |
| CG | 0,13 | 0,40 |
| AAT | 14,24 | 9,88 |
| AAC | 3,73 | 3,68 |
| AAG | 2,50 | 2,18 |
| ATC | 1,35 | 8,41 |
| AGG | 0,33 | 1,62 |
| ACC | 0,32 | 0,72 |
| ACT | 0,28 | 1,73 |
| ACG | 0,22 | 2,59 |
| AGAT | 0,65 | 6,14 |
| ACAT | 0,50 | 2,36 |
| AAAT | 0,40 | 0,32 |
| AATT | 0,18 | 0,86 |
| AACCCT | 0,13 | 0,40 |
| AAAAAT | 0,12 | 0,00 |
| AACAAT | 0,12 | 1,00 |
| ACATAT | 0,12 | 3,78 |

**Cómo se obtuvo:** detección del producto (`7acd7e9`) sobre
`results/tomato-sl4-retain-10pct-canonical/resources/references/tomato-sl4-retain-10pct.fa`
y sobre una referencia simulada de 10 Mb con A 0,3284, C 0,1716, G 0,172,
T 0,328 (composición medida en ese FASTA), con un individuo diploide y matriz
vacía; recuento por clase con un guion Python sobre los dos
`repeat_catalog.tsv`. Es una cifra de **un** genoma reducido al 10 %, no una
referencia bibliográfica: si se quiere un perfil «como el tomate» con nombre,
hace falta medir el genoma entero y citarlo (DTF de perfiles).

Nota: `AATT` es su propio complemento inverso; sortear la hebra no lo cambia.
