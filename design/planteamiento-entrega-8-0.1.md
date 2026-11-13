# Planteamiento de la entrega 8 de la función 1 (cierre)

- **Fecha:** 12 de noviembre de 2026.
- **Estado:** **revisado por el responsable el 13/11/2026**, que acepta
  todas las recomendaciones (E8-1 b, E8-2 a, E8-3 a, E8-4 b, E8-5 b, E8-6 b,
  E8-7, E8-8 b en los dos asuntos, E8-9 a, E8-10 b) con un cambio en E8-6:
  los revisores de las cuatro áreas son **Fable 5.1** en esfuerzo alto, no
  Opus. El resto de agentes de la entrega (implementador, redactor de la
  guía y agente que solo lee la guía) son **Opus en esfuerzo alto**
  (responsable, 13/11/2026). Enmendados en consecuencia F1-RAP-06 en la especificación y D11
  en la propuesta.
- **Autoridad:** manda `design/especificaciones-funcion-1-0.1.md` (la
  especificación). El plan por entregas y la tabla de decisiones del
  responsable están en `design/propuesta-replanteamiento-funcion-1-0.1.md`
  (la propuesta), sección 8 y tabla «Decisiones del responsable». Lo
  archivado y `old_config/` son fuente, no autoridad.
- **Cómo se ha hecho.** Lectura de la especificación, la propuesta, los casos
  límite, `TO_DO.md`, el banco de medidas, la integración continua,
  `old_config/` y el código de `src/`. Se ha ejecutado, sobre el commit
  `1192cd7` (entrega 7c, la última):
  - la compilación optimizada (ya estaba al día) y `gps --help`,
    `gps run --help`, `gps batch --help`, `gps --version`;
  - R0 entero con 1 y con 8 hilos, y un R0 reducido (10 individuos, 5×),
    fuera del repositorio y sin anotar fila en el banco;
  - la consulta del estado de la integración continua con `gh`.

  **No** se han ejecutado las pruebas (`cargo test`) ni R1 ni R2: la
  ejecución de R1 y R2 la denegó el control de permisos de la sesión, y sus
  cifras se toman del banco (filas del 12/11/2026).

## 0. Resumen

**La función 1 está completa en lo funcional y cumple con holgura todas sus
cifras de rapidez.** Lo que falta para cerrarla es lo que no es programa:
una guía de uso, unos ejemplos, la puerta de rendimiento en la integración
continua (el único requisito marcado para esta entrega), las filas finales
del banco, la revisión independiente de cierre y tres asuntos de ramas y
versión.

No se ha encontrado ninguna contradicción entre la especificación y lo
implementado que impida cerrar. Sí hay cuatro defectos menores de
documentación del programa (la ayuda no describe el campo de quimera del
nombre de lectura, `gps run --help` falla, la tabla de casos límite de la
entrega 1 no existe y una cita de prueba ha caducado) y una contradicción de
política: la decisión D11 manda fusionar `funcion-1` con `desarrollo`, y el
`CLAUDE.md` dice que `desarrollo` no se toca (sección 3, E8-10).

Las recomendaciones, en una línea cada una:

| # | Decisión | Recomendación |
|---|---|---|
| E8-1 | Forma y lugar de la guía | `README.md` corto que remite a una guía única `uso/GUIA.md`, escrita para agentes; nada en `docs/` |
| E8-2 | Ayuda del programa | Arreglar `gps run --help` y `gps batch --help` y añadir el campo de quimera; la referencia completa de claves, en la guía |
| E8-3 | Ejemplos | R0, R1 y R2 son los TOML del banco (una sola copia); más un `uso/referencia.toml` con todas las claves y un ejemplo de lote; una prueba los lee todos |
| E8-4 | Puerta de rendimiento | R0 y R2 **enteros**, 1 hilo, con tiempo de CPU ≤ doble del objetivo y memoria ≤ objetivo; paso de la CI sobre el binario ya compilado |
| E8-5 | Filas del banco | R0, R1 y R2 con 1 y 8 hilos sobre el commit de cierre; más un R1 con todo activado |
| E8-6 | Revisión de cierre | Cuatro áreas, de dos en dos sobre copias extraídas; jueces: la puerta externa, una prueba de uso real con un llamador y un agente nuevo que solo lee la guía |
| E8-7 | Criterio de cierre | Seis condiciones escritas y una sola ronda por área (sección 3) |
| E8-8 | `TO_DO.md` | Los dos asuntos, publicados como limitación o como ampliación posterior; ninguno se corrige en E8 |
| E8-9 | Versión y etiqueta | Etiqueta `v0.3.0` sobre el commit de cierre, sin cambiar la versión |
| E8-10 | Ramas | Avanzar `main` hasta `funcion-1` (sin commit de fusión) y dejar `desarrollo` congelada; corregir el texto de D11 |

---

## 1. Alcance

### 1.1. Qué trae la entrega 8

La fila 8 de la tabla de entregas (propuesta, línea 592) dice: «Guía de uso
para agentes (reescrita, corta), ejemplos R0/R1/R2, banco de medidas con
todas las filas, CI con la puerta de regresión de rendimiento, decisión sobre
la interfaz (D10), borrado del código viejo de `main` si D11 lo decide». Su
criterio: «Todas las puertas; revisión independiente de cierre». Deja
«Función 1 publicable».

En la especificación, un solo requisito lleva la marca de la entrega 8:
**F1-RAP-06** (línea 969), la prueba de rendimiento en la integración
continua: «sobre un R0 reducido, falla si el tiempo pasa del doble del
objetivo escalado». La guía y los ejemplos no son requisitos de la
especificación; salen de la fila 8 de la propuesta.

Separado por piezas:

1. **Guía de uso**, reescrita, corta y pensada para agentes que usen `gps`
   (E8-1, E8-2).
2. **Ejemplos R0, R1 y R2**, los tres escenarios de referencia de la sección
   11 de la especificación (E8-3).
3. **Banco de medidas con todas las filas** (E8-5).
4. **Puerta de regresión de rendimiento** en la integración continua,
   F1-RAP-06 (E8-4).
5. **Revisión independiente de cierre**, con su criterio escrito (E8-6,
   E8-7).
6. Tareas mecánicas que no piden decisión: la tabla «dónde está la prueba»
   de los casos límite de la entrega 1, la cita caducada de la línea 238 de
   los casos límite, el comentario de cabecera de `benchmarks/funcion-1/run.sh`
   (líneas 8 y 9, solo nombra `r0, r1, r2` en `nuevo/`) y el `README.md`, que
   aún dice «está en reescritura».

### 1.2. Lo que ya está decidido

- **La interfaz Marimo** (el cuaderno de Python del programa viejo) queda
  **fuera** de la función 1, congelada con el código viejo: decisión D10,
  resuelta por el responsable el 7/11/2026 (propuesta, línea 751). La fila 8
  pedía «decidir»; ya no hay nada que decidir.
- **El código viejo no convive con el nuevo**: decisión D11, resuelta el
  7/11/2026 de forma distinta a la recomendada (propuesta, línea 752). Está
  congelado en la etiqueta `v0.2.0-alfa-f5` (commit `1dd3eaf`) y en la rama
  `funcion-1` no queda nada suyo. «Borrar el código viejo de `main`» no hace
  falta en `funcion-1`; en la rama `main` sí sigue el programa viejo (E8-10).
- **El criterio de parada de D11.** D11 dice que `funcion-1` «se fusiona con
  `desarrollo` si la entrega 1 cumple el criterio de parada». Ese criterio es
  F1-RAP-04 (especificación, línea 963), que concreta la decisión D15: la
  reescritura se para si, al cerrar la entrega 1, R1 pasa de 9 min con 1
  núcleo o de 90 s con 8, R2 de 3 min con 1 núcleo, o la memoria de 1,5 GB
  (R1) o 3 GB (R2). Las filas de la entrega 1 (commit `5a09dd9+cambios`,
  9/11/2026) dieron R1 en 53,1 s y 14,1 s con 9 y 28 MiB, y R2 en 2,1 s con
  11 MiB. **El criterio se cumplió con margen de 10 a 100 veces**, y la
  fusión con `desarrollo` debió hacerse entonces. No se hizo: `desarrollo`
  sigue en `1dd3eaf`, la etiqueta.
- **El modelo de trabajo:** toda implementación, también la de la puerta y
  la de la ayuda, con Opus en esfuerzo alto (`CLAUDE.md`, sección 1); la
  documentación técnica, con Sonnet en esfuerzo medio.

### 1.3. Qué no trae

- Nada funcional nuevo. Las ampliaciones aplazadas (sección 2.5) siguen
  aplazadas.
- La interfaz Marimo (D10).
- Una página de publicación en GitHub con binarios: el repositorio es
  privado (comprobado con `gh repo view`) y nadie la ha pedido.

---

## 2. Estado real del que se parte

### 2.1. Documentación de uso que existe hoy

| Dónde | Qué hay | Estado |
|---|---|---|
| `README.md` | 9 líneas: qué es el simulador, «está en reescritura», dónde está lo viejo | Desfasado: no dice cómo compilar ni cómo usarlo |
| `gps --help` (`src/lib.rs`, constante `USAGE`, desde la línea 31) | Uso de `run` y `batch`, opciones, lote, salida de un escenario, nombre de lectura, tartamudeo | Bueno y largo (unas 60 líneas). **Defecto:** dice «8 campos sin PCR; con `[reads.pcr]`, 9» (línea 82) y calla el campo de quimera que F1-LEC-08 añade al final del nombre desde la entrega 7b. Un agente que parta los nombres por `:` con esta ayuda se equivoca con quimeras activas. No nombra `[private]`, `[roh]`, `[structural]` (salvo en la verdad), ni el salto de índice o la contaminación |
| `gps run --help`, `gps batch --help` | Imprimen `gps: opción desconocida: --help` y la ayuda general, con código de salida 2 | **Defecto menor:** `src/main.rs:84` solo acepta `--help` como único argumento. Un agente suele probar `gps run --help` primero y lo toma como error |
| `gps --version` | `gps 0.3.0` | Bien |
| Cabecera de `src/config.rs` (líneas 1 a 102) | Un TOML comentado con casi todas las secciones | La referencia más completa que hay, pero **incompleta**: faltan en `[snvs]` `length_geometric_p`, `max_indel_length`, `substitution_profile`, `outside_weight` y `[[snvs.regions]]`; en `[[populations]]`, `individual_ids` y los modelos de frecuencias `human_1000g_approx` y `spectrum` (con `components` y `exact`); en `[reads]`, `read_length`, `insert_mean`, `insert_sd`, `insert_min`, `insert_max` y `errors`. Es comentario de código: no lo ve quien solo tiene el binario |
| `old_config/uso-con-agentes/` | `GUIA.md` (189 líneas), una plantilla `CLAUDE.md` para el directorio de trabajo del agente (376 líneas) y tres ejemplos | Del programa viejo: claves, órdenes (`validate`) y salidas (`truth.jsonl`) que ya no existen. **Su estructura sí sirve**: qué hace y qué no, instalación, trabajar fuera del repositorio, qué hay en la salida, limitaciones, ejemplos |
| `docs/` | Skills de otro proyecto (en inglés, rutas `doc/devel/ng/…`) y tres conversaciones viejas | **Ignorado por git** (`.gitignore`, línea 27). No es del proyecto; no se debe usar sin limpiarlo |

Ventaja que conviene aprovechar: las estructuras de la configuración
rechazan claves desconocidas (`deny_unknown_fields` en `src/config.rs`), así
que un ejemplo con una clave caducada **falla al leerse**. Una prueba que lea
los ejemplos basta para que no se desfasen (E8-3).

### 2.2. Banco de medidas

`benchmarks/funcion-1/run.sh` ejecuta **un** escenario dentro de
`ulimit -v 12582912` y `timeout 70m`, mide con `/usr/bin/time -v` y añade una
fila a `resultados.tsv` (fecha, commit con «+cambios» si el árbol no está
limpio, escenario, programa, tiempo, memoria en MiB, núcleos usados y notas
con la huella del binario y los bytes de salida).

Configuraciones del programa nuevo, en `nuevo/`: `r0.toml`, `r1.toml`,
`r2.toml` y dos variantes, `r1-salto-contaminacion.toml` (entrega 7c) y
`r2-privadas.toml` (entrega 7). **No hay ninguna con estructurales ni con
quimeras**, y ninguna con todo activado a la vez.

Filas que hay y que faltan:

- **Último juego completo** (R0, R1 y R2 con 1 y 8 hilos): entrega 7, sobre
  `247dc48+cambios`.
- **Entregas 7b y 7c:** R0 con 1 y 8 hilos, R1 con 1 y 8, R2 **solo con 8**.
  Falta R2 con 1 hilo desde la entrega 7.
- **Ninguna fila sobre un commit limpio de la última versión** (`1192cd7`):
  las de la 7c son `a3e26ca+cambios`, el árbol a medias antes del commit.
- **Medido para este planteamiento, sin anotar** (binario de `1192cd7`): R0
  entero en 3,46 s y 6 MiB con 1 hilo, 0,77 s y 12,6 MiB con 8, con salidas
  idénticas byte a byte entre los dos (67 255 531 bytes, los mismos que en
  la fila de la entrega 7). R0 reducido a 10 individuos y 5×: 0,12 s con 1
  hilo, repetido tres veces.

### 2.3. Integración continua

`.github/workflows/ci.yml`: un trabajo en `ubuntu-24.04` en cada push y cada
petición de fusión. Compila `bcftools` y `tabix` 1.24 desde las fuentes con
la huella fijada y ejecuta las cinco puertas de `CLAUDE.md` sección 7:
formato, Clippy, pruebas (sin información de depuración, por el disco),
pruebas de documentación y compilación optimizada. Las puertas «puerta
externa del VCF» y «reproducibilidad con 1 y 8 hilos» van dentro de
`cargo test` (`tests/external_gate.rs`, `tests/reproducibility.rs` y las de
cada entrega), así que la CI ya las ejecuta.

**No hay puerta de rendimiento** (F1-RAP-06) **ni se ejecuta el binario
compilado.** Las cinco últimas ejecuciones acabaron en verde (entre 3 y 5
minutos cada una), también la del commit `1192cd7`, que terminó mientras se
redactaba esto.

Dato que importa para E8-4: el repositorio es **privado**, así que la CI
corre en las máquinas estándar de GitHub para repositorios privados (2
núcleos, compartidas) y consume minutos de la cuota.

### 2.4. Rapidez: objetivos frente a lo medido

Objetivos de la especificación (sección 11, línea 951) y la última fila de
cada caso:

| Escenario | Objetivo, 1 núcleo | Medido, 1 hilo | Objetivo, 8 núcleos | Medido, 8 hilos | Memoria objetivo | Memoria medida |
|---|---:|---:|---:|---:|---:|---:|
| R0: 100 kb, 50 individuos, 500 SNP + 50 *indels*, ~62 microsatélites, 30× con PCR y tartamudeo | ≤ 10 s | 3,46 s (este planteamiento) | ≤ 3 s | 0,77 s | ≤ 100 MB | 6–13 MiB |
| R1: 1 Mb, 100 individuos, 5000 SNP + 500 *indels*, ~620 microsatélites, 30× sin PCR | ≤ 3 min | 60,1 s (`a3e26ca+cambios`) | ≤ 30 s | 14,8 s | ≤ 500 MB | 11–30 MiB |
| R2: 1 Mb, 1000 individuos, 9000 SNP + 1000 *indels*, sin lecturas | ≤ 1 min | 2,0 s (`247dc48+cambios`) | ≤ 15 s | 1,9 s | ≤ 1 GB | 12–14 MiB |

**Todas se cumplen, la mayoría con mucho margen.** Las variantes también: R1
con salto y contaminación, 55,9 s y 13,7 s con 29 y 50 MiB; R2 con privadas,
3,5 s y 3,0 s con 43 y 49 MiB. Un lote de 100 escenarios R0 con 8 trabajos
tardó 94 s (fila del 10/11/2026), lo que pone mil escenarios en unos 16
minutos con 8 trabajos [extrapolación lineal], cerca de la cifra de la
propuesta («un cuarto de hora», sección 6.2), que no es requisito.

El requisito de coste lineal (F1-RAP-01) no tiene medida propia: lo
sostienen las cifras de R2 (1000 individuos en 2 s).

### 2.5. Pendientes

`TO_DO.md` tiene dos asuntos, los dos aplazados por el responsable:

1. **Recuentos de `scenario.json` con cambios que se anulan en registros
   distintos** (entrega 4). Con genotipos suministrados sin normalizar, una
   inserción y una deleción de una copia en loci distintos que juntas dan la
   referencia dejan la verdad bien, pero dos recuentos salen mal. La verdad
   es correcta; arreglarlo cambia los recuentos de todos los escenarios.
2. **Contaminación con un donante indicado por receptor** (entrega 7c). Es
   una capacidad nueva, no un defecto.

Además, la especificación deja abiertas, como «para más adelante», estas
ampliaciones, que conviene reunir en un solo sitio al cerrar:

- el BAM colocado sin mapeador, primera ampliación tras la función 1 (D9,
  especificación sección 14);
- releer como entrada una verdad con estructurales (F1-EST-06, último punto);
- la lista explícita de tramos de homocigosis (F1-IND-06, «sin lista
  explícita de tramos por ahora»);
- un campo que marque la orientación de una duplicación simbólica (F1-EST-08,
  alternativa descartada «por ahora»);
- las translocaciones (F1-EST-07, último punto; sección 14).

Nada de esto impide dar la función 1 por publicable.

### 2.6. Repaso crítico de la especificación frente al código

**No hay ningún requisito de la función 1 sin implementar, salvo F1-RAP-06**,
que es de esta entrega. Lo que se ha comprobado y cómo:

- Cada sección de la configuración que pide la especificación existe en
  `src/config.rs` (estructuras `Raw*`, líneas 110 a 340), incluidas las que
  la cabecera no documenta (regiones con peso, perfil de sustituciones,
  modelos de frecuencias de `resources/f2_2_6/`, longitud de lectura e
  inserto, errores desactivables).
- 32 de los 66 identificadores de requisito no aparecen citados en ningún
  fichero de `src/` ni de `tests/` (por ejemplo F1-REF-01, F1-VER-08 o
  F1-LOT-05). No es un defecto: tienen pruebas por comportamiento (el índice
  `.tbi` se comprueba en seis ficheros de `tests/`; la reproducibilidad, en
  `tests/reproducibility.rs`). Pero **no existe una matriz de trazabilidad**
  requisito → prueba, y la revisión de cierre debe hacerla (E8-6).
- No se ha juzgado si cada prueba discrimina: eso es trabajo de la revisión
  de cierre, ejecutando.

Discrepancias encontradas, todas menores y ninguna de las que impiden cerrar:

| Dónde | Qué dice | Qué hace | Gravedad |
|---|---|---|---|
| `src/lib.rs:82` (ayuda) frente a F1-LEC-08 (especificación, línea 683) | «8 campos sin PCR; con PCR, 9» | Con quimeras activas, el nombre lleva un campo más al final | Menor en el programa; para un agente que lea solo la ayuda, puede llevar a un análisis equivocado |
| `src/main.rs:84` | — | `gps run --help` sale con código 2 y «opción desconocida» | Menor |
| Especificación, línea 849 (F1-LOT-03) | `gps batch plantilla.toml tabla.tsv --seed <raíz> --jobs N` | Exige además `--output <lote>` (lo dice la ayuda) | Menor: el texto del requisito omite una opción obligatoria |
| `design/casos-limite-funcion-1-0.1.md:238` | Cita `tests/cli.rs::batch_runs_one_scenario_per_seed` | Esa prueba ya no existe (se quitó `--seeds` en la entrega 5); la reproducibilidad entre `gps run` y `gps batch` la cubre ahora `tests/batch.rs::a_batch_is_reproducible_and_matches_gps_run` | Menor |
| `benchmarks/funcion-1/run.sh:8-9` | «de `nuevo/` (r0, r1, r2)» | Hay cinco configuraciones | Menor |
| `README.md` | «Está en reescritura» | La función 1 está completa | Menor; se rehace en E8-1 |

### 2.7. Casos límite sin tabla de pruebas

`design/casos-limite-funcion-1-0.1.md` tiene una tabla «dónde está la prueba
de cada caso» para las entregas 2, 3, 4, 6, 6b, 7, 7b y 7c, pero **no para la
entrega 1**: los casos 1 a 10, 13 a 18, 20, 21 y 39 a 42 (referencia,
SNP e *indels*, VCF de verdad y lecturas) no tienen prueba citada en el
documento.

Sí tienen prueba en el código: todas las pruebas de esos casos llevan en su
comentario «Caso límite N» (`grep -rn 'Caso límite'` sobre `src/` y `tests/`
encuentra los 1 a 10, 13 a 18, 20, 21 y 39 a 42). Por su nombre, por
ejemplo: caso 1, `reference::messy_fasta_reads_like_the_clean_one`; caso 2,
`matrix::the_last_base_is_never_an_indel_anchor`; caso 17,
`vcf::records_reconstruct_every_copy_exactly`; caso 40,
`reads::a_template_shorter_than_the_minimum_insert_gives_no_pairs` y, de
punta a punta, `tests/reads_origin.rs` (que comprueba
`zero_coverage_sequences` de `scenario.json`).

Lo que falta es **la tabla en el documento** y la confirmación, ejecutando,
de que cada una falla contra la variante defectuosa. Que el informe de la
entrega 1 lo hiciera no consta en el repositorio (su mensaje de commit no lo
dice). Tarea mecánica para la tabla; la confirmación, a la revisión de cierre.

Los casos marcados para otras entregas (11, 12 y 19 en la 4; 22 a 38b en la
2; 43 a 48c en la 2, 3, 7 y 7b; 49 a 95 en la 6, 6b, 7, 7b y 7c) tienen todos
su prueba citada en las tablas del documento. La entrega 5 (lote por tabla)
no tenía casos asignados.

---

## 3. Decisiones que debe tomar el responsable

### E8-1. ¿Dónde vive la guía, qué forma tiene y qué cuenta?

**Pregunta.** La propuesta pide una guía «para agentes, reescrita, corta».
¿En qué fichero, y qué entra en ella?

**Opciones de lugar.**

- **(a) Todo en `README.md`.** Una sola página, la que GitHub muestra al
  entrar en el repositorio.
- **(b) `README.md` corto y una guía aparte, `uso/GUIA.md`**, con sus
  ejemplos al lado. Repite la forma de `old_config/uso-con-agentes/`, que el
  responsable ya usó.
- **(c) En `docs/`.** Hoy está ignorado por git y lleno de ficheros de otro
  proyecto: habría que limpiarlo y cambiar `.gitignore`.
- **(d) Solo la ayuda del programa** (`gps --help`), ampliada.

**Recomendación: (b).** Un `README.md` de unas 40 líneas (qué es, cómo se
compila, las dos órdenes, dónde está la guía) y una guía única de 250 a 350
líneas. Motivos:

- Un agente que trabaje **dentro** del repositorio lee el `CLAUDE.md`, que
  es política de desarrollo, y se confunde; la guía vieja ya lo advertía
  (`old_config/uso-con-agentes/GUIA.md`, sección «Trabajar con el agente»).
  Con la guía en un fichero propio, el agente trabaja en otro directorio y
  basta con decirle «lee `<repositorio>/uso/GUIA.md`».
- (a) mezcla la portada del repositorio con una referencia larga.
- (c) cuesta una limpieza y un cambio de `.gitignore` sin ganar nada.
- (d) solo llega a quien tiene el binario y no admite ejemplos largos.

**Qué cuenta la guía,** en este orden (cada punto, corto):

1. Qué hace y qué **no** hace (sección 14 de la especificación y las
   ampliaciones de 2.5).
2. Instalación: Rust fijado por `rust-toolchain.toml`, compilación
   optimizada, ruta del binario; `bcftools` solo para comprobar, nunca para
   ejecutar.
3. El ciclo de un agente: escribir el TOML, `gps run`, leer `scenario.json`,
   y cómo pasar a `gps batch` con plantilla y tabla.
4. La referencia de la configuración: remite a `uso/referencia.toml` (E8-3)
   y explica en una línea cada sección.
5. La salida: cada fichero, el VCF (microsatélites con ancla, estructurales,
   alelo `*`), el **nombre de lectura con todos sus campos** (también PCR y
   quimera), `scenario.json` y `batch.tsv`.
6. Cuánto tarda y cuánto ocupa (cifras del banco; R0 son 67 MB por escenario
   y R1 1,4 GB, así que mil escenarios llenan un disco sin `--no-reads` o
   `--after`).
7. Las limitaciones publicadas, reunidas: las que `scenario.json` ya anota
   (`limitations`) y las de la especificación (privadas fuera de los
   microsatélites; la contaminante no pasa por la PCR del receptor; el GC de
   una quimera se calcula sobre la molécula original; la divergencia y la
   orientación de una duplicación simbólica no están en el VCF; dos
   microsatélites a menos de 15 pb no se agrupan; la entrada de recuentos de
   `TO_DO.md`).
8. Errores frecuentes, comprobados ejecutando.

**Qué no cuenta:** el diseño interno, las decisiones y su historia (están en
`design/`), el programa viejo, ni una plantilla larga de `CLAUDE.md` para el
agente (la vieja tenía 376 líneas; aquí basta una línea que el usuario copia
en su `CLAUDE.md`: «para simular, lee `<ruta>/uso/GUIA.md`»).

**Castellano**, como todos los documentos; las claves del TOML y los nombres
de fichero, tal cual.

**Coste.** Unas 300 líneas de guía y 40 de `README.md`: documentación técnica,
Sonnet en esfuerzo medio, media jornada de agente, más la comprobación con un
agente nuevo (E8-6).

### E8-2. ¿Qué se hace con la ayuda del programa?

**Pregunta.** La ayuda es buena pero tiene un defecto (no describe el campo
de quimera) y `gps run --help` falla. ¿Se amplía para que sea la referencia,
o se deja corta?

**Opciones.**

- **(a) Corregir lo mínimo:** `gps run --help` y `gps batch --help` muestran
  la ayuda con código 0; la descripción del nombre de lectura añade el campo
  de quimera; una línea final dice dónde está la guía.
- **(b) Ampliarla** con todas las secciones de la configuración.
- **(c) Una orden nueva**, por ejemplo `gps config-reference`, que imprima el
  TOML de referencia comentado.

**Recomendación: (a).** Es un cambio de unas diez líneas con su prueba en
`tests/cli.rs`. (b) duplica la referencia en un tercer sitio (ya están la
cabecera de `src/config.rs` y la guía) y la ayuda pasaría de 60 a 150 líneas.
(c) es útil para quien solo tiene el binario, pero es una orden más que
probar y mantener; si algún día se reparte el binario suelto, se decide
entonces.

**Coste.** Pequeño. Es código: Opus en esfuerzo alto (`CLAUDE.md`, sección
1), en el mismo encargo que E8-3 y E8-4.

### E8-3. ¿Cómo se escriben los ejemplos y dónde viven?

**Pregunta.** La fila 8 pide «ejemplos R0/R1/R2». Las configuraciones del
banco ya son R0, R1 y R2. ¿Se reutilizan, se copian o se escriben otros?

**Opciones.**

- **(a) Los ejemplos son las configuraciones del banco**, en su sitio
  (`benchmarks/funcion-1/nuevo/`), con los comentarios reescritos para un
  usuario; la guía las enlaza.
- **(b) Copias en `uso/ejemplos/`**, comentadas para el usuario, y el banco
  sigue con las suyas.
- **(c) Mover** las del banco a `uso/ejemplos/` y que `run.sh` las lea de
  allí.

**Recomendación: (a), más dos ficheros nuevos y una prueba.**

- R0, R1 y R2 **una sola vez**, en el banco: dos copias del mismo escenario
  acaban siendo distintas, y entonces el ejemplo ya no es lo que se mide.
  Mover (c) obliga a tocar `run.sh` y las notas de filas antiguas sin
  ganar nada.
- **`uso/referencia.toml`**: todas las claves de la configuración, con su
  valor por omisión, su dominio y una línea de explicación; las alternativas
  excluyentes (por ejemplo `snps` frente a `snp_mean`, `fasta` frente a
  `composition`), comentadas. Sustituye a la cabecera de `src/config.rs` como
  referencia (la cabecera puede quedar como está o remitir al fichero; lo que
  importa es que haya una sola referencia completa).
- **Un ejemplo de lote**, `uso/ejemplos/lote/plantilla.toml` y `tabla.tsv`,
  porque el lote es el uso principal y hoy no hay ninguno escrito (la fila
  `lote-r0x100` del banco se hizo con una plantilla que no se guardó).
- **Una prueba** que lea con el lector de configuración de `src/config.rs`
  `uso/referencia.toml`, los TOML del banco y la plantilla rellenada con cada
  fila de la tabla. Como la configuración rechaza claves desconocidas, una
  clave caducada hace fallar la prueba. Se verifica, como pide `CLAUDE.md`,
  fallando contra un ejemplo con una clave mal escrita.

No se recomiendan ejemplos aparte para cada capacidad (estructurales,
suministradas, privadas): la referencia ya muestra su sintaxis, y R1 con todo
activado (E8-5) sirve de ejemplo completo.

**Coste.** `referencia.toml` de unas 200 líneas, el lote de unas 40 y la
prueba de unas 40. Opus en esfuerzo alto para la prueba; la redacción de los
comentarios, Sonnet.

### E8-4. La puerta de rendimiento en la integración continua

**Pregunta.** F1-RAP-06 pide «una prueba de integración continua sobre un R0
reducido» que falle «si el tiempo pasa del doble del objetivo escalado». La
propuesta (sección 6.3, línea 417) fija el R0 reducido en 10 individuos y 5×
y dice su propósito: «No mide rendimiento fino: caza regresiones de orden de
magnitud». ¿Qué escenario, qué umbral, cómo evitar falsas alarmas y qué se
mide?

**Lo que muestran las medidas de este planteamiento:**

- El R0 reducido tarda **0,12 s**. Escalar el objetivo por individuos ×
  cobertura da 10 s × (10 × 5) / (50 × 30) = 0,33 s, y su doble, 0,67 s. A
  ese tamaño manda el arranque del proceso y la escritura de ficheros, que es
  justo lo que más varía en una máquina compartida. Además, «escalado» no
  está definido en la especificación: por individuos, por cobertura o por
  bases emitidas da cifras distintas.
- Un R0 reducido **no ejercita el coste que motivó la puerta**: el programa
  viejo era cuadrático en variantes por copia, y R0 tiene 500 SNP en 100 kb.
  El escenario que lo ejercita es R2 (1000 individuos, 10 000 variantes), y
  R2 entero tarda 2 s.
- **R0 entero tarda 3,5 s.** Ya no hace falta reducirlo: la reducción se
  pensó cuando el programa tardaba minutos.

**Opciones de escenario y umbral.**

- **(a) La letra de la especificación:** R0 reducido (10 individuos, 5×),
  tiempo ≤ 0,67 s.
- **(b) R0 y R2 enteros**, 1 hilo, con umbral el doble del objetivo de 1
  núcleo (R0 ≤ 20 s; R2 ≤ 120 s) y la memoria máxima por debajo del objetivo
  (R0 ≤ 100 MB; R2 ≤ 1 GB).
- **(c) Prueba de escala:** ejecutar el mismo escenario a dos tamaños (por
  ejemplo R2 con 250 y con 1000 individuos) y exigir que el cociente de
  tiempos quede cerca del lineal (4) y lejos del cuadrático (16). No depende
  de la velocidad de la máquina.
- **(d) Contar instrucciones** en lugar de tiempo, con `valgrind`
  (`callgrind`) o `perf stat`. El recuento casi no varía entre ejecuciones y
  admite umbrales estrechos.

**Recomendación: (b).**

- Usa las cifras objetivo ya decididas, sin inventar un escalado.
- Cubre las dos vías del programa: lecturas (R0) y genotipos con muchos
  individuos (R2).
- Mide la **memoria** casi gratis y la memoria apenas tiene ruido; vigila la
  otra mitad de F1-RAP-01 («nada en memoria que crezca con individuos ×
  variantes»).
- Mide **tiempo de CPU** (usuario más sistema) con 1 hilo, en vez de tiempo
  de reloj: no cuenta las esperas por otras máquinas virtuales ni por el
  disco, que son la fuente principal de ruido en las máquinas de GitHub.
- Margen frente a falsas alarmas: en esta máquina R0 gasta 3,2 s de CPU y R2
  1,9 s; aunque la máquina de GitHub sea el doble de lenta [supuesto], R0
  queda a un factor 3 de su umbral y R2 a un factor 30. La memoria, a un
  factor 15 (R0, 6 MiB frente a 100 MB) y 70 (R2, 14 MiB frente a 1 GB).
  Una falsa alarma exigiría que la máquina fuera
  más de tres veces más lenta que esta.
- El precio de esos márgenes: la puerta solo caza regresiones de un factor 3
  o más en R0 y de un factor 30 o más en R2. Es lo que la propuesta pedía; un
  coste cuadrático como el del programa viejo multiplica R2 por mucho más.

(c) es la más robusta frente al ruido, pero mide algo que nadie ha fijado (qué
cociente es «cerca del lineal», cuando el arranque pesa) y es más difícil de
explicar al ver un fallo. (d) es precisa pero cara de mantener: un cambio
legítimo mueve el recuento y obliga a actualizar el umbral en cada entrega,
`valgrind` multiplica el tiempo por 20 a 50 y `perf` necesita permisos que la
máquina de GitHub no da por omisión. Ninguna de las dos está instalada en
este puesto (`perf`, `valgrind` y `hyperfine` no aparecen en el camino de
búsqueda).

**Forma recomendada.** Un guion corto, `benchmarks/funcion-1/puerta-ci.sh`
(unas 30 líneas), que ejecuta el binario ya compilado por el paso «Build
portable release» con `/usr/bin/time`, compara con los cuatro umbrales y
escribe en el registro las cifras medidas y los umbrales. Un paso nuevo de
`ci.yml` lo llama; el paquete `time` se añade a la instalación de `apt` que
ya existe, por si la imagen no lo trae. El mismo guion se ejecuta en local.
No va en `cargo test`: compilar las pruebas en modo optimizado costaría más
minutos de CI que todo lo demás.

**Cómo se verifica que puede fallar** (`CLAUDE.md`, «el defecto recurrente
número uno»): los umbrales se leen de variables con valor por omisión; la
raíz ejecuta el guion con un umbral por debajo de lo medido y comprueba que
sale con error, y comprueba con la huella SHA del guion que no cambió.

**Consecuencia en la especificación:** con (b), F1-RAP-06 cambia de texto
(«R0 y R2 enteros, 1 hilo; tiempo de CPU ≤ doble del objetivo de 1 núcleo;
memoria máxima ≤ objetivo»). Con (a), no cambia nada.

**Coste.** Unas 30 líneas de guion y 5 de `ci.yml`; unos 10 s más por
ejecución de CI. Código: Opus en esfuerzo alto.

### E8-5. ¿Qué filas del banco se miden al cerrar?

**Pregunta.** «Banco de medidas con todas las filas». ¿Cuáles?

**Opciones.**

- **(a) Mínimo:** R0, R1 y R2 con 1 y 8 hilos sobre el commit de cierre:
  seis filas.
- **(b) (a) más un R1 con todo activado:** microsatélites, PCR, estructurales
  de las cinco clases con divergencia e invertidas, privadas con portadores
  extra, F por individuo, tramos de homocigosis, quimeras, salto de índice y
  contaminación. Dos filas más (1 y 8 hilos).
- **(c) (b) más repetir las variantes** `r1-salto-contaminacion` y
  `r2-privadas`.

**Recomendación: (b).** Las seis filas de (a) son las que pide F1-RAP-05.
Nadie ha medido todavía el coste de todo junto, que es lo que hará un usuario
que quiera escenarios realistas; con R1 cuesta dos ejecuciones (alrededor de
un minuto con 1 hilo [extrapolación]) y su configuración sirve además de
ejemplo completo (E8-3). (c) no aporta: las variantes se midieron en las
entregas 7 y 7c y la entrega 8 no toca ese código, salvo que la revisión lo
corrija.

**Cuándo.** Después de las correcciones de la revisión de cierre, sobre un
commit limpio, para que la columna `commit` no lleve «+cambios»: primero el
commit del código; después las filas; después el commit de `resultados.tsv`
junto con la etiqueta. Si la revisión cambia código de la vía caliente
(lecturas, verdad), se miden después de ese cambio. Una ejecución cada vez,
con `ulimit -v 12582912` y sin otro trabajo pesado en paralelo (`CLAUDE.md`,
sección 7).

**Coste.** Unos 5 minutos de máquina y un fichero `nuevo/r1-completo.toml`.
Lo ejecuta la raíz: no hace falta un agente.

### E8-6. La revisión independiente de cierre: alcance, jueces y partición

**Pregunta.** La fila 8 exige una «revisión independiente de cierre». ¿Qué se
revisa, con qué jueces y de una vez o por partes?

**Tamaño.** `src/` tiene 22 707 líneas en 21 módulos y `tests/` 116 pruebas
de integración en 13 ficheros, más 211 pruebas unitarias en `src/`
(recuento de `#[test]`). Cada entrega ya tuvo su revisión adversarial; la de
cierre mira lo que ninguna miró: el conjunto, la trazabilidad y el uso real.

**Opciones de partición.**

- **(a) Una revisión del conjunto,** un solo agente.
- **(b) Por áreas,** un agente por área, de dos en dos.
- **(c) Solo lo nuevo de la entrega 8** (guía, puerta, ayuda).

**Recomendación: (b), en cuatro áreas**, Opus en esfuerzo alto cada una, sin
modificar el repositorio y sobre una copia extraída con `git archive` con su
propio directorio de compilación (`CLAUDE.md`, sección 2), como mucho dos a
la vez:

| Área | Módulos | Líneas | Jueces propios |
|---|---|---:|---|
| A1. Variantes pequeñas y microsatélites | `matrix`, `supplied`, `private`, `microsatellite`, `detection`, `planting`, `individual`, `inbreeding` | 7 883 | Puerta externa (`bcftools consensus` y `norm`); ida y vuelta de la verdad como genotipos suministrados |
| A2. Estructurales y VCF | `structural`, `vcf` | 4 483 | Puerta externa y la reconstrucción propia de los simbólicos; el alelo `*` frente a `consensus` |
| B. Lecturas y ruido técnico | `reads`, `pcr`, `stutter`, `exchange` | 4 720 | Reconstrucción de cada pareja desde el nombre y el FASTA de haplotipos; **prueba de uso real** (abajo) |
| C. Orquestación, configuración, lote y documentación | `run`, `config`, `batch`, `main`, `lib`, `rng`, `reference`, más la guía, la ayuda, los ejemplos y la puerta de rendimiento | 5 621 | **Un agente nuevo que solo lee la guía** (abajo); la puerta de rendimiento fallando con un umbral bajo |

(a) obliga a un solo agente a leer 22 700 líneas, y lo previsible es una
lectura superficial de las áreas difíciles (estructurales y VCF dieron los
graves de las entregas 6, 6b y 7). (c) no es una revisión de cierre.

**Lo que hace cada revisor en su área,** además de buscar defectos:

1. **Trazabilidad:** para cada requisito F1 de su área, la prueba o la
   medida que lo sostiene (o «sin prueba», con el motivo); y la tabla de
   casos límite de la entrega 1 que le toque (2.7).
2. **Discriminación:** una muestra de las pruebas citadas, verificadas
   fallando contra la variante defectuosa, con la huella SHA antes y después
   de cada mutación y la copia de seguridad fuera de git (`CLAUDE.md`,
   sección 4).

**Dos jueces nuevos**, porque son los únicos que pueden ver errores que la
puerta externa no ve (la puerta compara el programa consigo mismo a través
de `bcftools`):

- **Prueba de uso real** (área B). Un escenario tipo R0 sin errores de
  secuenciación, a 30×: `minimap2` alinea las lecturas de dos individuos,
  `bcftools call` (o `freebayes`, los dos instalados en `/usr/local/bin`)
  llama variantes y `bcftools isec` compara con la verdad. No se fija un
  porcentaje: el revisor explica cada discordancia de una muestra de 20 (en
  un microsatélite, junto a un *indel*, en un estructural…). Un error
  sistemático (coordenadas corridas, fase cambiada, calidades mal
  codificadas) sale aquí en minutos. El programa viejo encontró defectos así
  en su primera simulación de uso real (29/09/2026). Comprobar de paso que
  las herramientas de duplicados aceptan los nombres de lectura [sospecha:
  los nombres con varios campos separados por `:` pueden confundir al
  analizador de nombres de Picard, que busca ahí la posición en la celda].
- **Un agente nuevo que solo lee la guía** (área C). Haiku o Sonnet, en un
  directorio fuera del repositorio, con una petición de usuario real (por
  ejemplo: «20 escenarios de 1 Mb con 50 individuos, microsatélites con y sin
  PCR, deleciones de 1 a 5 kb y cobertura de 10 a 40×; dime cuántos
  microsatélites tartamudean en el individuo 3»). Pasa si lo consigue sin
  abrir `src/`; cada vez que tenga que adivinar algo es un defecto de la
  guía.

**Los hallazgos** no pueden volver «al mismo implementador» (`CLAUDE.md`,
sección 4, paso 3), porque los implementadores de cada entrega ya no están
activos y reutilizarlos para otra tarea está prohibido (sección 2). Cada área
con hallazgos medios o graves recibe **un implementador nuevo**, Opus en
esfuerzo alto, con el informe de su área.

**Coste.** Cuatro revisiones Opus de una a dos horas de agente cada una, de
dos en dos; más las correcciones que salgan. Es la partida más cara de la
entrega.

### E8-7. El criterio de cierre, escrito

**Pregunta.** Una revisión de cierre no tiene final natural: siempre queda
algo por mirar. `CLAUDE.md` (sección 4, «Regla de corte») exige un criterio
escrito. ¿Cuál?

**Propuesta.** La función 1 se da por cerrada cuando se cumplen las seis
condiciones, **en una sola ronda de revisión por área**:

1. **Puertas.** Las de `CLAUDE.md` sección 7 en verde sobre el commit de
   cierre, en local y en la integración continua, con la puerta de
   rendimiento nueva incluida.
2. **Banco.** Las ocho filas de E8-5 sobre el commit de cierre, todas dentro
   de objetivo.
3. **Hallazgos.** Ningún hallazgo medio o grave abierto: cada uno, corregido
   con su regresión verificada fallando, o aceptado por el responsable como
   limitación y publicado en la guía.
4. **Trazabilidad.** Cada requisito F1 y cada caso límite con su prueba o su
   medida citada, o declarado «sin prueba» con el motivo.
5. **Guía.** El agente nuevo de E8-6 completa su petición sin leer el código.
6. **Uso real.** Cada discordancia de la muestra de E8-6 está explicada por
   el modelo o es un hallazgo tratado según la condición 3.

**Regla de corte** (la de `CLAUDE.md`, aplicada al cierre): los hallazgos
menores no reabren ronda; se aplican al hacer el commit o se anotan en
`TO_DO.md`. Si la verificación de la raíz encuentra un grave después de las
correcciones de un área, se corrige y lo verifica la raíz, **sin una segunda
revisión completa**. Lo que no se pueda corregir así se publica como
limitación en la guía y se anota en `TO_DO.md`. No hay tercera ronda.

**Coste.** Ninguno propio; ordena el de E8-6.

### E8-8. ¿Qué se hace con `TO_DO.md`?

**Pregunta.** Sus dos asuntos (2.5): ¿se cierran, se publican como deuda o
pasan a una función posterior?

**Opciones, asunto por asunto.**

- **Recuentos con cambios que se anulan.** (a) Corregirlos: contar sobre los
  registros escritos. Cambia los recuentos de todos los escenarios y, con
  ellos, las huellas de `scenario.json` que congelan las pruebas de
  identidad de las entregas 6b, 7, 7b y 7c, que habría que rehacer. (b)
  Publicarlos como limitación en la guía y dejarlos en `TO_DO.md`.
- **Donante indicado.** (a) Implementarlo. (b) Pasarlo a una ampliación
  posterior a la función 1.

**Recomendación: (b) en los dos.** El primero solo aparece con genotipos
suministrados sin normalizar, la verdad es correcta y lo afectado son dos
recuentos; corregirlo cuesta más que lo que arregla. El segundo es una
capacidad nueva, y la entrega 8 no trae ninguna.

Además, `TO_DO.md` gana una sección «Después de la función 1» con las
ampliaciones de 2.5, una línea cada una, para que no queden dispersas por la
especificación.

**Coste.** Trivial: unas 20 líneas de documento.

### E8-9. ¿Versión y etiqueta?

**Pregunta.** El crate está en 0.3.0 desde la entrega 0 (commit `5a09dd9`) y
no hay etiqueta del programa nuevo. Las que existen son `v0.2.0-test`
(commit `866bd67`, donde está hoy `main`) y `v0.2.0-alfa-f5` (el código
viejo).

**Opciones.**

- **(a) Etiqueta anotada `v0.3.0`** sobre el commit de cierre, sin cambiar la
  versión.
- **(b) Subir a 1.0.0** y etiquetar `v1.0.0`.
- **(c) Sin etiqueta.**

**Recomendación: (a).** `scenario.json` anota la versión del programa
(F1-VER-07), y es lo único que dice a un usuario con qué programa se hizo un
escenario. La etiqueta fija qué código es «0.3.0»; desde ese momento,
cualquier cambio que altere la salida debe subir la versión (0.3.1 o 0.4.0)
para que dos escenarios con la misma versión salgan del mismo código. (b)
promete una estabilidad de formatos que en alfa no se ofrece (los formatos se
retocan en su versión, decisión del 28/10/2026). (c) deja «0.3.0» sin
significado.

**Coste.** Una orden, con autorización expresa (`CLAUDE.md`, sección 4).

### E8-10. Ramas: `desarrollo`, `main` y `funcion-1`

**Pregunta.** D11 manda fusionar `funcion-1` con `desarrollo` si la entrega 1
cumplía el criterio de parada, y lo cumplió (1.2). Pero `CLAUDE.md` (sección
6) dice que el programa viejo está congelado «en la etiqueta
`v0.2.0-alfa-f5` y en la rama `desarrollo`, que no se tocan». Las dos cosas
no pueden cumplirse a la vez.

**Hechos comprobados con `git`:**

- `main` (la rama que GitHub muestra por omisión) está en `866bd67`, del
  25/10/2026: el programa viejo, con el `README` viejo. Quien clone el
  repositorio hoy recibe el programa viejo.
- `desarrollo` está en `1dd3eaf`, la etiqueta `v0.2.0-alfa-f5`.
- Las dos son antecesoras de `funcion-1` (`git merge-base --is-ancestor`):
  cualquiera de las dos puede **avanzar** hasta `funcion-1` sin commit de
  fusión ni conflictos. A `main` le faltan 39 commits.

**Opciones.**

- **(a) La letra de D11:** avanzar `desarrollo` hasta `funcion-1`.
  Contradice `CLAUDE.md`, y `main` sigue mostrando el programa viejo.
- **(b) Avanzar `main` hasta `funcion-1`** y dejar `desarrollo` congelada,
  como dice `CLAUDE.md`. La etiqueta `v0.2.0-alfa-f5` ya guarda el código
  viejo; `desarrollo` es redundante con ella, pero no estorba.
- **(c) Las dos.**
- **(d) Ninguna:** `funcion-1` sigue siendo la rama de trabajo.

**Recomendación: (b).** Es la que hace que el repositorio muestre el programa
que funciona, y respeta la regla posterior de `CLAUDE.md`. El texto de D11
en la tabla de decisiones (propuesta, línea 752) se corrige para que diga lo
que pasó: el criterio se cumplió en la entrega 1, y al cierre se avanza
`main`, no `desarrollo`. Después, la rama de trabajo de la función 2 la
decide el responsable cuando la plantee; `funcion-1` puede quedarse como
está.

**Coste.** Un push con autorización expresa; la integración continua correrá
sobre `main` y hay que comprobarla (`CLAUDE.md`, sección 7). Si `main` tiene
reglas de protección en GitHub, el avance puede necesitar una petición de
fusión [no comprobado].

---

## 4. Orden de trabajo propuesto

1. **Decisiones** del responsable sobre este planteamiento. Si acepta E8-4
   (b), la enmienda de F1-RAP-06 en la especificación; con E8-10 (b), la de
   D11 en la propuesta.
2. **Implementador** (Opus, esfuerzo alto): la ayuda (E8-2), la puerta de
   rendimiento (E8-4), `uso/referencia.toml`, el ejemplo de lote,
   `nuevo/r1-completo.toml` y la prueba que los lee (E8-3).
3. **Redactor** (Sonnet, esfuerzo medio): `uso/GUIA.md` y `README.md`
   (E8-1), sobre lo que dejó el paso 2.
4. **Raíz** (sin agente): las tareas mecánicas de 1.1 (tabla de casos límite
   de la entrega 1, cita caducada, cabecera de `run.sh`) y `TO_DO.md` (E8-8).
5. **Revisión de cierre** (E8-6): áreas A1 y A2 a la vez; después B y C. El
   área C revisa también lo de los pasos 2 a 4.
6. **Correcciones**, un implementador nuevo por área con hallazgos medios o
   graves (Opus, esfuerzo alto); verificación de la raíz mutando y
   restaurando.
7. **Commit** del código, con autorización; **filas del banco** (E8-5);
   commit de `resultados.tsv`, etiqueta (E8-9) y avance de `main` (E8-10),
   con autorización; comprobación de la integración continua.

---

## 5. Riesgos y dudas que la lectura no resuelve

1. **La velocidad de la máquina de GitHub es desconocida.** Los márgenes de
   E8-4 suponen que no es más de dos veces más lenta que esta. La primera
   ejecución de la puerta lo dirá; conviene anotar sus cifras en el informe
   de la entrega, no en el banco (el banco es de esta máquina).
2. **Tres sitios describen la configuración**: la ayuda, la cabecera de
   `src/config.rs` y la guía (más `uso/referencia.toml` con E8-3). La prueba
   de E8-3 vigila los ejemplos, no el texto de la guía ni de la ayuda. Si se
   quiere un solo sitio, la cabecera de `src/config.rs` puede reducirse a una
   línea que remita a `uso/referencia.toml`.
3. **La revisión de cierre puede encontrar un grave tarde.** Si cambia la
   salida, obliga a rehacer las huellas de las pruebas de identidad (6b, 7,
   7b y 7c guardan huellas de `scenario.json` y de los ficheros) y a medir de
   nuevo el banco. Es la razón de medir las filas al final.
4. **R1 y R2 no se han ejecutado en este planteamiento** (el control de
   permisos lo denegó); sus cifras son las del banco del 12/11/2026, sobre
   árboles con cambios sin commit. No hay razón para pensar que hayan
   cambiado (la entrega 7c no toca la verdad, y R0 midió los mismos bytes),
   pero no está comprobado sobre `1192cd7`.
5. **Nombres de lectura y herramientas de duplicados** [sospecha, sin
   ejecutar]: el analizador de nombres de Picard y de `gatk MarkDuplicates`
   espera la celda y las coordenadas en los últimos campos separados por
   `:`; con los nombres de `gps`, o no los entiende (y lo avisa) o los
   entiende mal. Afecta solo a la detección de duplicados ópticos; la prueba
   de uso real de E8-6 lo comprueba.
6. **El disco de un lote.** 67 MB por escenario R0 y 1,4 GB por R1: mil
   escenarios R1 son 1,4 TB. La guía debe decirlo y enseñar `--no-reads` y
   `--after`; no es un defecto del programa.
7. **Ramas protegidas en GitHub** (E8-10): no comprobado.

### Contradicciones encontradas

Ninguna entre la especificación y lo implementado que impida cerrar la
función 1. Las que hay:

- **D11 frente a `CLAUDE.md`** sobre la rama `desarrollo` (E8-10). Es de
  política de ramas, no de programa; la resuelve el responsable.
- **F1-RAP-06 tal como está escrito** (R0 reducido) es cumplible, pero
  apenas puede detectar el coste que motivó la puerta, y su «objetivo
  escalado» no está definido (E8-4). No es una contradicción con el código;
  es un requisito que conviene reescribir antes de implementarlo.
- Las discrepancias menores de 2.6 (ayuda, `--help`, `--output` en
  F1-LOT-03, cita caducada, cabecera de `run.sh`, `README.md`).
