# Plan de implementación de F2 0.2

## 1. Cabecera y estado

- **Título:** implementación simplificada de F2, verdad genómica mínima.
- **Versión:** 0.2.
- **Fecha:** 21 de agosto de 2026.
- **Estado:** simplificado, revisado y aprobado para ejecución.
- **Base:** F1 cerrada en `e14705a` y documentada en `efca265`.
- **Alcance:** F2.0–F2.5.
- **Autoridad:** especificación 0.2, arquitectura 0.2, DTC-079, hoja de ruta y
  trazabilidad vigentes.

Este plan sustituye los 130 pasos de la versión 0.1. Conserva las decisiones
biológicas, estadísticas y de formato ya aprobadas, pero elimina infraestructura
anticipada, expedientes por paso y defensas frente a manipulación local activa.
Los cambios F2.0.1 aún no comprometidos del plan anterior no se consideran
implementación aprobada y deben retirarse o adaptarse al ejecutar el primer paso.

## 2. Resultado de F2

F2 termina con un recorrido directo local que:

- parte de una referencia cerrada en F1;
- crea individuos con ploidía uniforme entre 1 y 10;
- mantiene copias haplotípicas separadas y reconstruibles;
- admite o genera una matriz poblacional de frecuencias SNV;
- aplica SNP e indels pequeños explícitos o aleatorios;
- publica `truth.jsonl` y exactamente un VCF de verdad multimuestra por
  conjunto;
- permite configurar, validar, ejecutar y consultar resultados desde Marimo en
  `127.0.0.1`.

La verdad, la fase, la dosis, la procedencia y las coordenadas se derivan del
estado genómico, nunca del VCF ni de lecturas.

## 3. Límites de simplificación

### 3.1. Incluido

- Un único TOML general para la vía directa. El identificador interno reservado
  `scenario_id = "direct"` se usa para identidad y RNG, no como entidad
  biológica ni documento configurable.
- Marimo como interfaz local de configuración y resultados: controles de las
  capacidades implementadas, importación/exportación del TOML, `validate`,
  `run`, diagnósticos, progreso y enlaces o resúmenes.
- Estado haplotípico compacto, matriz SNV, perfiles aproximados aprobados,
  individuos HWE o `F` diploide, verdad estructurada y VCF 4.5.
- Validación de entradas externas, errores explícitos, reproducibilidad,
  publicación no-clobber y pruebas de invariantes biológicas y de formatos.

### 3.2. Excluido

- Escenarios, configuración multidocumento y preservación opaca de capacidades
  futuras; se incorporan con su primer consumidor real.
- Ejecutores o registros generales de evidencia, un `result.json` por paso,
  protocolos paralelos de capacidades y almacenes persistentes de sesión UI.
- Defensa frente a una persona con escritura simultánea en el repositorio o el
  provisional, symlinks hostiles, funciones de entorno inyectadas y carreras
  adversarias.
- Auditoría completa de navegador, plataforma oficial, `.tar.gz`, OCI y
  endurecimiento de despliegue; pertenecen a F9.
- Lecturas, alineamientos, variantes estructurales, dinámica poblacional,
  familias, cruces, recombinación y paneles haplotípicos; pertenecen a fases
  posteriores.
- Distribuciones probabilísticas de longitud de indel; F2 usa una longitud
  exacta por clase.

## 4. Forma de trabajo y evidencia

Cada paso produce código o documentación que utiliza el siguiente paso. No se
crea un sistema adicional para demostrarlo. La evidencia es:

1. prueba focal del comportamiento;
2. puertas Cargo/Python aplicables;
3. validadores externos solo para interoperabilidad real;
4. revisión del diff y una nota breve de cierre por hito.

Puertas comunes:

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --all-features --locked -- -D warnings
cargo test --workspace --all-targets --all-features --locked
cargo test --workspace --doc --all-features --locked
cargo doc --workspace --no-deps --all-features --locked
git diff --check
```

Marimo añade las pruebas declaradas en `pyproject.toml` mediante `uv run`.
Los validadores VCF se ejecutan en F2.5. No se exige que cada paso cree un
artefacto de evidencia independiente.

## 5. F2.0 — Marimo local y configuración directa

**Resultado:** la interfaz local arranca, edita el TOML general vigente, invoca
el binario y presenta sus diagnósticos y resultados.

- ✅ F2.0.1. Exponer a Marimo la configuración F1 ya implementada.
  - Depende de: F1 cerrada.
  - Procede de: REQ-UI-01 a REQ-UI-03, DTC-051 y DTC-079.
  - Cambia: una frontera de lectura del esquema y los diagnósticos F1 existentes
    para que Marimo pueda representarlos; no añade ploidía, población, vía ni
    escenarios.
  - Se comprueba con: los TOML válidos e inválidos F1 producen mediante la UI
    el mismo documento o diagnóstico que por CLI, y los campos F2 siguen
    rechazados hasta su hito propietario.

- ✅ F2.0.2. Incorporar el entorno Marimo bloqueado y un lanzador local pequeño.
  - Depende de: F2.0.1.
  - Procede de: REQ-UI-01, REQ-UI-13, DTC-051 y DTC-079.
  - Cambia: `pyproject.toml`, `uv.lock`, aplicación y lanzador que enlaza
    `127.0.0.1`, muestra la URL y admite puerto local y `--no-open`.
  - Se comprueba con: aprovisionamiento inicial mediante `uv sync --frozen`,
    que puede descargar únicamente las dependencias resueltas por `uv.lock`;
    arranque posterior sin red, puerto ocupado y confirmación de que abrir no
    ejecuta. La instalación distribuible sin descarga previa se valida en F9.

- ✅ F2.0.3. Implementar edición e importación/exportación del TOML general.
  - Depende de: F2.0.1–F2.0.2.
  - Procede de: REQ-UI-02 a REQ-UI-06, DTC-051 y DTC-079.
  - Cambia: pestañas previstas, controles solo para capacidades implementadas,
    tablas necesarias y previsualización TOML; no crea escenarios.
  - Se comprueba con: ciclo TOML→UI→TOML→Rust equivalente, orden estable,
    nombres con espacios y errores del esquema visibles.

- ✅ F2.0.4. Conectar `validate` y `run` con argumentos separados.
  - Depende de: F2.0.3.
  - Procede de: REQ-UI-07 a REQ-UI-12 y DTC-079.
  - Cambia: comprobación simple de versión mediante `--version`, acción
    explícita, invalidación tras editar, destino visible, diagnósticos, progreso
    y enlaces/resúmenes finales; no crea un protocolo de capacidades ni hashes
    entre componentes del mismo árbol.
  - Se comprueba con: proceso falso y binario real; edición posterior a validar,
    versión incompatible, destino existente, fallo y artefacto grande no
    cargado.

- ✅ F2.0.5. Cerrar la paridad y usabilidad local de F2.0.
  - Depende de: F2.0.2–F2.0.4.
  - Procede de: REQ-UI-01 a REQ-UI-13, REQ-VAL-54 y ACE-114/115.
  - Cambia: pruebas de recorrido, etiquetas, teclado, foco y estados no basados
    solo en color; nota de cierre sin afirmar distribución oficial.
  - Se comprueba con: configuración F1/F2 representativa produce el mismo
    `EffectiveConfig` por UI y TOML manual; arranque local y puertas comunes.

> **PAUSA-F2.0.** Revisar que Marimo siga siendo una interfaz local del binario,
> que no existan escenarios anticipados ni infraestructura de seguridad o
> evidencia general. No iniciar F2.1 sin aprobar esta pausa.

## 6. F2.1 — Estado haplotípico mínimo

**Resultado:** cada copia haplotípica conserva fase, procedencia y ediciones y
puede materializarse exactamente desde la referencia.

- ✅ F2.1.1. Extender el servicio común de coordenadas a variantes pequeñas.
  - Depende de: PAUSA-F2.0 y coordenadas F1.6.
  - Procede de: DTC-010, DTC-013, DTC-056; REQ-IND-38/39.
  - Cambia: posición, intervalo, ancla de inserción y deleción interna, todos
    etiquetados por referencia y secuencia.
  - Se comprueba con: vectores base 1 cerrada↔base 0 semiabierta, extremos,
    cero, desbordamiento y secuencia incorrecta.

- ✅ F2.1.2. Modelar referencia, individuo y copias con ploidía uniforme.
  - Depende de: F2.1.1.
  - Procede de: DTC-003, DTC-032, DTC-039, DTC-061;
    REQ-IND-28/29 y REQ-VER-27.
  - Cambia: configuración y tipos de base, individuo, copia y fase para ploidía
    1..=10, preservando `N`; es el primer consumidor real de ploidía F2.
  - Se comprueba con: ploidías 1/2/10, cardinalidad, IDs únicos, rechazo 0/11 y
    referencia con `N` en bordes e interior.

- ✅ F2.1.3. Representar segmentos, modificaciones y procedencia sin copiar la referencia.
  - Depende de: F2.1.1–F2.1.2.
  - Procede de: DTC-031 y DTC-061; REQ-IND-28/29.
  - Cambia: segmentos que referencian fuentes y modificaciones tipadas SNP,
    inserción y deleción; solo contenido nuevo de inserción posee bytes.
  - Se comprueba con: copia intacta y cada tipo de edición, origen, coordenadas,
    compartición de segmentos y composición corta conocida.

- ✅ F2.1.4. Materializar copias y derivar fase y dosis.
  - Depende de: F2.1.3.
  - Procede de: DTC-003, DTC-031 y DTC-061; REQ-VER-27.
  - Cambia: materializador determinista y consultas genotípicas desde el estado
    canónico.
  - Se comprueba con: cadenas manuales haploides, diploides y poliploides; dosis
    igual al número de copias portadoras.

- ✅ F2.1.5. Integrar y cerrar el estado haplotípico.
  - Depende de: F2.1.1–F2.1.4.
  - Procede de: REQ-REF-14, REQ-IND-28/29, REQ-VER-27 y ACE-03/10/11/28/66.
  - Cambia: pruebas de integración y documentación del límite frente a F5.3.
  - Se comprueba con: reconstrucción exacta, conservación de `N`, consumo de
    memoria razonable y puertas comunes.
  - Límite: F2.1 conserva una ploidía uniforme provisional y solo segmentos
    ordinarios con SNP e *indels* pequeños. F5.3 incorporará la ploidía efectiva
    por cromosoma o *scaffold*; no se anticipan aquí sustituciones de
    configuración ni estado adicional por secuencia.

> **PAUSA-F2.1.** No continuar si una copia no puede reconstruirse exactamente,
> si fase/dosis proceden de una salida o si existen dos convenios internos de
> coordenadas.

## 7. F2.2 — Matriz SNV y variantes pequeñas

**Resultado:** F2 admite o genera una matriz común reproducible y aplica SNP e
indels pequeños sin confundir frecuencias, alelos, genotipos o recuentos.

- ✅ F2.2.1. Definir la configuración y los formatos mínimos de la matriz.
  - Depende de: PAUSA-F2.1.
  - Procede de: DTC-052, DTC-054, DTC-060; REQ-CONF-128/129 y REQ-IND-60.
  - Cambia: `population_snvs.tsv`, metadatos JSON y TOML excluyente para
    matriz suministrada, reutilizada o generada.
  - Se comprueba con: fixtures válidos/inválidos, SHA-256, referencia,
    poblaciones, `alt_af` única y rechazo de VCF como entrada.

- ✅ F2.2.2. Incorporar normalización y parámetros efectivos usados por F2.
  - Depende de: F2.2.1.
  - Procede de: DTC-049 y DTC-079; REQ-CONF-106/107, REQ-VAL-40 y REQ-MAN-81.
  - Cambia: normalización canónica de sumas alélicas, tolerancia, procedencia y
    registro en configuración efectiva/manifiesto.
  - Se comprueba con: sumas dentro/fuera del borde, no finitos, cero y oráculo
    numérico independiente.

- ✅ F2.2.3. Añadir los ámbitos y utilidades RNG realmente consumidos por F2.
  - Depende de: F2.2.1–F2.2.2 y RNG F1.
  - Procede de: DTC-037/038, DTC-067, DTC-070 a DTC-072, DTC-075/079.
  - Cambia: catálogo v4 y su extensión v5, y módulos agrupados para Poisson, selección de loci,
    espectros e indels; introduce aquí el `scenario_id = "direct"` interno. Las
    utilidades de genotipo y fase esperan a F2.3.
  - Se comprueba con: vectores de subsemilla, semillas fijas, bordes, consumo
    cero, aislamiento entre población/individuo/clase y propiedades estadísticas.

- ✅ F2.2.4. Validar y preparar matrices suministradas.
  - Depende de: F2.2.1–F2.2.3.
  - Procede de: DTC-054 y DTC-060; REQ-IND-60/61 y REQ-VAL-55.
  - Cambia: orden, IDs, filas multialélicas, REF/ALT, poblaciones y eliminación
    de ALT globalmente ausentes sin modificar el original.
  - Se comprueba con: duplicados, reordenación, referencia errónea, sumas,
    matriz activa vacía y autorización específica.

- ✅ F2.2.5. Generar loci y frecuencias de una matriz nueva.
  - Depende de: F2.2.1–F2.2.3.
  - Procede de: DTC-052, DTC-054, DTC-067/070/072;
    REQ-CONF-24/25/129 y REQ-IND-17 a REQ-IND-19/61.
  - Cambia: bases elegibles, regiones ponderadas, recuento exacto o Poisson,
    selección sin reemplazo, ALT y frecuencias por población.
  - Se comprueba con: `N` excluida, espacio vacío/insuficiente, tasa cero,
    mayores restos, independencia poblacional y semilla repetible.

- ✅ F2.2.6. Incorporar espectros y perfiles aproximados aprobados.
  - Depende de: F2.2.2–F2.2.5.
  - Procede de: DTC-068 y DTC-070/072; REQ-CONF-129 y ACE-116.
  - Cambia: espectros suministrados, `uniform_snv12_v1`,
    `human_1000g_global_sfs_approx_v1` y
    `human_harris2017_snv12_approx_v1`.
  - Se comprueba con: intervalos semiabiertos/fijos, 12 sustituciones, recursos
    pequeños versionados y reproducción independiente de sus literales.

- ✅ F2.2.7. Publicar y reutilizar la matriz canónica.
  - Depende de: F2.2.4–F2.2.6.
  - Procede de: DTC-054; REQ-MAN-91 y REQ-VAL-55.
  - Cambia: generación y preparación producen el mismo par TSV+JSON y la
    ejecución puede reutilizarlo sin reescribirlo.
  - Se comprueba con: round-trip semántico, SHA-256, orden canónico y ejecución
    repetida con iguales bytes/resultados.

- ✅ F2.2.8. Aplicar SNP explícitos y derivados de la matriz.
  - Depende de: F2.1.3–F2.1.4 y F2.2.4–F2.2.7.
  - Procede de: REQ-CONF-08/21/28, REQ-IND-05/06/10/11/13/14.
  - Cambia: constructores y aplicación trazable de SNP sobre posiciones
    elegibles, sin `REF=N` ni otra fuente aleatoria por individuo.
  - Límite confirmado: entrega un núcleo interno transaccional que recibe la
    copia/fase ya seleccionada, hace *preflight* del lote y conserva la
    procedencia explícita o canónica de matriz. No añade todavía campos
    TOML/esquema/Marimo para seleccionar individuo, copia o fase; esa frontera
    observable pertenece a F2.3, que crea dichas identidades.
  - Se comprueba con: REF/ALT, regiones, conflictos, procedencia y matriz común.

- ✅ F2.2.9. Aplicar inserciones y deleciones pequeñas.
  - Depende de: F2.1.3–F2.1.4 y F2.2.3.
  - Procede de: DTC-059 y DTC-075; REQ-IND-38/40/41 y REQ-REC-24.
  - Cambia: longitudes exactas, oportunidades sobre estado vigente, contenido
    A/C/G/T y aplicación con anclas/bases flanqueantes.
  - Se comprueba con: longitudes 1, 2 y umbral−1; terminales rechazados,
    reenumeración dinámica, `N`, agotamiento y tasa cero.
  - Decisión local aprobada: el núcleo aplica primero inserciones y después
    deleciones, ambas en orden canónico dinámico sobre el estado vigente. Amplía
    la cadena persistente con fragmentos de fuente e inserción para conservar
    anclas dentro de contenido insertado, deleciones posteriores y procedencia.
    La composición con SNP y los conflictos globales siguen siendo F2.2.10;
    no se expone aún TOML/esquema/Marimo porque F2.2.11 es su primer consumidor
    observable.

- ✅ F2.2.10. Componer eventos pequeños y cerrar diagnósticos.
  - Depende de: F2.2.8–F2.2.9.
  - Procede de: DTC-031/032/044; REQ-DIR-03 y ACE-01/09/21/22/28.
  - Cambia: orden declarado, conflictos explícitos, preflight y ausencia de
    publicación parcial.
  - Se comprueba con: SNP eliminado por deleción, inserciones vecinas,
    solapamientos, entrada incompatible y cadenas cortas con verdad manual.

- ✅ F2.2.11. Exponer matriz y variantes pequeñas en Marimo.
  - Depende de: F2.2.7–F2.2.10.
  - Procede de: REQ-UI-14, DTC-051/079 y ACE-114/116.
  - Cambia: controles de fuente, generación, perfiles, regiones, SNP/indels,
    previsualización y autorización de matriz vacía.
  - Se comprueba con: UI→TOML→Rust equivalente y previsualización coherente.
  - Frontera: F2.2.8–F2.2.10 aún no publican en TOML identidades de
    individuo/copia/fase; Marimo expone la matriz común y su autorización
    ejecutable, no controles de SNP/indels sin destino.

- ✅ F2.2.12. Cerrar integración, oráculos y trazabilidad F2.2.
  - Depende de: F2.2.1–F2.2.11.
  - Procede de: requisitos y ACE asignados a F2.2.
  - Cambia: pruebas integradas y nota de cierre; no añade otro ejecutor.
  - Se comprueba con: `tests/f2_2_integration.rs`, matriz suministrada,
    generada y reutilizada, auditoría de normalización conservada y validada
    en metadata/configuración efectiva/manifiesto, cambios
    explícitos/aleatorios, semillas, oráculos FASTA/materialización
    independientes (incluidos bytes finales congelados), validación física
    publicada y puertas comunes. La nota y los límites están en
    `evidence/f2.2/cierre.md`.

> **PAUSA-F2.2.** Revisar especialmente coordenadas, `N`, sumas, aislamiento
> RNG, matriz común y composición de indels. No iniciar individuos si la matriz
> no es reproducible y validable de forma independiente.

## 8. F2.3 — Individuos directos

**Resultado:** la población de origen produce individuos faseados con HWE o
`F` diploide, manteniendo objetivos y realizaciones separados.

- ✅ F2.3.1. Extender configuración e identidades de población e individuo.
  - Depende de: PAUSA-F2.2.
  - Procede de: DTC-003/039/052; REQ-CONF-38 y REQ-IND-25.
  - Cambia: población de origen, número de individuos, ploidía, HWE/`F`, IDs
    aportados o derivados desde `founder_keys` explícitas; no crea estructura
    poblacional evolutiva.
  - Se comprueba con: exclusividad IDs/claves, cardinalidad, unicidad de claves
    dentro de cada población,
    reordenación por clave, P=1..10 y `F` solo P=2.

- ✅ F2.3.2. Muestrear composición genotípica HWE o `F`.
  - Depende de: F2.2.3–F2.2.7 y F2.3.1.
  - Procede de: DTC-052/071/072; REQ-IND-62/63.
  - Cambia: utilidad RNG y composición por locus e individuo desde `alt_af`,
    sin Poisson.
  - Se comprueba con: casos degenerados, fórmulas independientes, ploidías
    1/2/10 y estadísticas prefijadas.

- ✅ F2.3.3. Asignar fase con un ámbito independiente.
  - Depende de: F2.3.2.
  - Procede de: DTC-037/071/072; REQ-IND-63.
  - Cambia: utilidad RNG y permutación de copias posterior a la composición.
  - Se comprueba con: dosis conservada, aislamiento genotipo/fase y semilla fija.

- ✅ F2.3.4. Integrar SNP explícitos e indels en las copias individuales.
  - Depende de: F2.2.8–F2.2.10 y F2.3.2–F2.3.3.
  - Procede de: REQ-DIR-01, REQ-IND-65 y evidencia parcial de REQ-DIR-02/REQ-IND-64.
  - Cambia: sintaxis TOML `[[direct_events]]` dirigida por
    `event_id`/`individual_id`/`phase`; `kind="snp"` exige
    `position_1based`/`ref`/`alt`, `insertion` exige `point`/`bases` y
    `deletion` exige `start`/`end`. La ejecución prepara la matriz, muestrea,
    fasea, liga su huella y preflighta cada copia mediante materialización
    temporal antes de abrir el workspace; `validate` la descarta y `run`
    publica solo estadísticas, no individuos ni secuencias.
  - Se comprueba con: incompatibilidad de probabilidad cero rechazada o
    confirmada y trazada, HWE multialélico y `F=1`, vistas por individuo y
    huella matriz–fase, indels transaccionales, ninguna corrección silenciosa y
    ausencia de `--force`.

- ✅ F2.3.5. Materializar temporalmente individuos y calcular estadísticas solicitadas/realizadas.
  - Depende de: F2.3.4.
  - Procede de: REQ-IND-62 a REQ-IND-65 y REQ-MAN-91.
  - Cambia: materialización temporal, procedencia, frecuencias realizadas y
    resumen estadístico publicado; no crea artefactos de copias o secuencias.
  - Se comprueba con: reconstructor manual, varios individuos, adición/reordenación
    aislada y frecuencias finitas sin autocorrección.

- ✅ F2.3.6. Añadir los controles de individuos a Marimo.
  - Depende de: F2.3.1–F2.3.5.
  - Procede de: REQ-UI-14 y DTC-051/079.
  - Cambia: población, N, ploidía, HWE/`F`, IDs aportados o `founder_keys`,
    autorización y resúmenes.
  - Se comprueba con: paridad UI→TOML→Rust y diagnósticos localizados.

- ✅ F2.3.7. Cerrar integración y trazabilidad F2.3.
  - Depende de: F2.3.1–F2.3.6.
  - Procede de: requisitos y ACE implementados en F2.3; no cierra los
    subpasos diferidos F6.5.a (variación aleatoria directa), F6.6.a (matrices
    por referencia) ni F7.2.a (mutación *de novo*).
  - Cambia: pruebas y nota de cierre; no añade otro ejecutor ni formato de
    verdad.
  - Se comprueba con: HWE/`F`, fase, dosis, múltiples individuos, estadísticas
    y puertas comunes. `tests/initial_populations_config.rs`,
    `tests/initial_genotypes.rs`, `tests/initial_individual_materialization.rs`,
    `tests/cli_smoke.rs`, `tests/{effective_config_schema,manifest_minimal,
    published_resource_validation}.rs` y
    `tests_ui/test_f2_3_individuals_ui.py` cubren respectivamente contrato,
    oráculos biológicos, materialización, recorrido CLI, esquema/revalidación
    y paridad UI→TOML→Rust. La nota y límites vigentes están en
    `evidence/f2.3/cierre.md`.

> **PAUSA-F2.3.** No continuar si la fase o dosis no se reconstruyen desde las
> copias, si `F` se aplica fuera de diploides o si Marimo obtiene resultados
> distintos del TOML manual.

## 9. F2.4 — Verdad estructurada

**Resultado:** `truth.jsonl` permite reconstruir cada copia sin consultar VCF.

- ✅ F2.4.1. Definir y adaptar el esquema externo de `truth.jsonl`.
  - Depende de: PAUSA-F2.3.
  - Procede de: DTC-061; REQ-VER-31 y REQ-SAL-06.
  - Cambia: cabecera y registros de copias/genotipos con versión, orden,
    identidad, fase, dosis, procedencia, fragmentos vigentes e historial de
    modificaciones en coordenadas vigentes; los casos estructurales tipan REF,
    inserción y deleción, enlazan evento fuente y fragmentos vigentes y llevan
    los bytes finales materializados de la copia, sin codificar una deleción
    como alelo SNP.
  - Se comprueba con: fixtures manuales válidos, campos ausentes/duplicados,
    orden, versiones y relaciones rotas.

- ✅ F2.4.2. Proyectar y escribir la verdad por flujo.
  - Depende de: F2.4.1 y estado F2.3.
  - Procede de: DTC-004/031/061.
  - Cambia: proyección pura desde el catálogo de matriz obligatorio (incluido
    REF) y el estado vigente F2.3; escritor JSONL mediante publicación F1.
  - Se comprueba con: fichero determinista, recuentos, dosis por copia,
    SHA-256, truncado, fallo atómico y composiciones de indels.

- ✅ F2.4.3. Reconstruir y validar la verdad independientemente.
  - Depende de: F2.4.2.
  - Procede de: DTC-047/061 y ACE-34/62.
  - Cambia: validador de esquema y reconstructor semántico separado de la
    proyección.
  - Se comprueba con: secuencias y genotipos conocidos, mutaciones aisladas y
    funcionamiento con VCF desactivado.

- ✅ F2.4.4. Integrar verdad, manifiesto y presentación Marimo.
  - Depende de: F2.4.2–F2.4.3.
  - Procede de: REQ-SAL-02, REQ-IND-26 y DTC-051/079.
  - Cambia: enlace de artefacto, resumen y acceso desde la UI sin carga completa.
  - Se comprueba con: identidad/ruta/tamaño/SHA, enlace roto y resumen pequeño.

- ✅ F2.4.5. Cerrar integración y trazabilidad F2.4.
  - Depende de: F2.4.1–F2.4.4.
  - Procede de: requisitos y ACE asignados a F2.4.
  - Cambia: pruebas y nota de cierre.
  - Se comprueba con: reconstrucción sin VCF, corrupción y puertas comunes.

> **PAUSA-F2.4.** No iniciar VCF si `truth.jsonl` no es independiente,
> reconstruible y derivado únicamente del estado canónico.

## 10. F2.5 — VCF de verdad mínimo

**Resultado:** exactamente un VCF 4.5 multimuestra representa la verdad F2 con
GT faseado, dosis y procedencia correctos.

- ✅ F2.5.1. Incorporar el contrato VCF y sus validadores locales.
  - Depende de: PAUSA-F2.4.
  - Procede de: DTC-062/063/066; REQ-FMT-05/06/07.
  - Cambia: dependencia/escritor aprobados, cabecera tipada con
    `reference_id` efectivo y `execution_id` derivado (el conjunto directo F2),
    y declaraciones fijas `QUAL=.`/`FILTER=PASS`/`FORMAT=GT`; validación
    externa `bcftools`/HTSlib solo en pruebas.
  - Se comprueba localmente con: evaluación de dependencia, texto, BGZF+TBI y
    BGZF+CSI. DTC-066 externo con `bcftools`/`tabix` 1.24 queda pendiente.

- ✅ F2.5.2. Proyectar y normalizar alelos desde la verdad.
  - Depende de: F2.4 y F2.5.1.
  - Procede de: DTC-064; REQ-VER-15/16/17/30/44.
  - Cambia: intervalo REF común, recorte, alineamiento izquierdo y orden
    determinista.
  - Se comprueba localmente con: SNP, inserción, deleción y solapamiento. La
    comparación DTC-066 con normalizador externo 1.24 queda pendiente y no
    repara ni sustituye la normalización local.

- ✅ F2.5.3. Agrupar alelos y calcular GT faseado.
  - Depende de: F2.5.2.
  - Procede de: DTC-064/065; REQ-VER-02/06/12/32 a REQ-VER-41/47.
  - Cambia: un registro multialélico por posición F2, ALT y GT de todas las
    muestras, dosis y `GPS_CASE`.
  - Se comprueba con: varios ALT/casos/copias, ploidías 1/2/10, orden, duplicados
    y dosis manual.

- ✅ F2.5.4. Aplicar `N` y el complemento condicional.
  - Depende de: F2.5.2–F2.5.3.
  - Procede de: DTC-032/065; REQ-VER-23 a REQ-VER-26.
  - Cambia: omisión o representación válida y ausencia del complemento cuando
    F2 no pierde detalle.
  - Se comprueba con: `N` en REF/ALT, casos representables y campos/fichero
    complementario ausentes.

- ✅ F2.5.5. Escribir, indexar y publicar el VCF.
  - Depende de: F2.5.3–F2.5.4.
  - Procede de: DTC-063/066; REQ-MAN-27/57/58 y REQ-SAL-12/21.
  - Cambia: VCF opcional y desactivado por defecto; cuando se activa, exactamente
    un VCF BGZF+TBI/CSI o texto explícito, manifiesto y unidad de publicación.
  - Se comprueba localmente con: lectura completa, consulta regional, índice
    único, destino existente, fallo de índice y SHA-256. La aceptación externa
    DTC-066 con `bcftools`/`tabix` 1.24 permanece pendiente y no se acredita aquí.

- ✅ F2.5.6. Validar semánticamente VCF contra verdad y referencia.
  - Depende de: F2.5.5.
  - Procede de: DTC-066; REQ-VAL-28.
  - Cambia: comparador independiente de FASTA+`truth.jsonl`+VCF.
  - Se comprueba con: REF/ALT/GT/fase/dosis/muestras/`GPS_CASE`, mutaciones
    aisladas y prueba de que VCF nunca alimenta la verdad.
    DTC-066 externo con `bcftools`/`tabix` 1.24 sigue pendiente y no sustituye
    este comparador independiente local.

- ✅ F2.5.7. Integrar VCF en Marimo y cerrar F2 localmente.
  - Depende de: F2.5.1–F2.5.6.
  - Procede de: DTC-051/079, requisitos y ACE asignados a F2.5.
  - Cambia: controles de salida, resumen/enlace, recorrido completo y nota de
    cierre.
  - Se comprueba con: UI/TOML equivalentes, configuración→verdad→VCF y puertas
    comunes. DTC-066 externo con `bcftools`/`tabix` 1.24 sigue pendiente hasta
    disponer de esas versiones; no se acredita por los validadores locales.

> **PAUSA-F2.5 / CIERRE F2.** Revisar de forma independiente las invariantes
> genómicas, la trazabilidad y el recorrido local completo. No convertir la
> revisión en una auditoría frente a atacante local ni reintroducir
> infraestructura retirada por DTC-079.

## 11. Trazabilidad de cierre

La asignación por hito permanece sin cambiar el significado biológico:

| Hito | REQ de cierre exclusivo | Evidencia principal |
|---|---:|---|
| F2.0 | 13 | Arranque local, TOML directo, paridad UI→Rust y ejecución explícita |
| F2.1 | 3 | Copias, fase, dosis, procedencia y reconstrucción |
| F2.2 | 22 | Matriz SNV, perfiles, SNP/indels y reproducibilidad |
| F2.3 | 13 | Individuos HWE/`F`, fase y estadísticas |
| F2.4 | 2 | `truth.jsonl` independiente y reconstruible |
| F2.5 | 25 | VCF 4.5 multimuestra validado contra la verdad |
| **Total** | **78** | |

Los catorce REQ compartidos conservan sus destinos: REQ-CONF-08,
REQ-CONF-21, REQ-CONF-106, REQ-CONF-107, REQ-VAL-40, REQ-MAN-81, REQ-IND-02,
REQ-IND-03, REQ-CONF-130, REQ-IND-25, REQ-IND-26, REQ-MAN-10, REQ-MAN-83 y
REQ-UI-13. F2 aporta solo la parte observable de su alcance.

Los nueve REQ con cierre posterior conservan evidencia parcial: REQ-SAL-02,
REQ-SAL-12, REQ-FMT-07, REQ-VER-23, REQ-VER-24, REQ-VER-25, REQ-VER-26,
REQ-MAN-31 y REQ-MAN-58. Su prueba en F2 no autoriza marcarlos como cerrados.

La matriz maestra mantiene la autoridad sobre los identificadores concretos y
los destinos finales. La simplificación reduce tareas y expedientes, no rebaja
ningún requisito biológico ni de interoperabilidad.

## 12. Criterio de salida del plan

El plan puede aprobarse cuando:

- especificación, arquitectura, decisiones y hoja de ruta expresan el mismo
  modelo local confiable;
- no queda ninguna referencia operativa al ejecutor `verify-f2-step`;
- los pasos no anticipan escenarios ni componentes de fases posteriores;
- cada paso tiene dependencia, origen, cambio y prueba;
- existen seis pausas, una por hito;
- la trazabilidad conserva 78 cierres exclusivos, 14 compartidos y 9 parciales;
- una revisión comprueba proporcionalidad y contratos científicos, sin ampliar
  otra vez el modelo de amenaza.

## 13. Cambio de contrato posterior al cierre — indels poblacionales y microsatélites absorbidos (05/11/2026)

Esta sección existe porque F2 estaba cerrada y publicada cuando el plan de los
*indels* poblacionales (`design/plan-implementacion-indels-poblacionales-0.1.md`,
pasos F2.2.13 a F2.2.40) tocó la matriz de variantes, los genotipos, la verdad,
el VCF y la frontera con los microsatélites. Esa ampliación **mueve bytes** en
escenarios que F2 ya publicaba, y no debe presentarse como un añadido
silencioso. Tiene la forma de la sección 14 del plan de repeticiones y PCR. Lo
que ocurre en F5 (población fundadora) está en la sección 14 del plan de F5.

**Cómo se midió.** Se compiló el binario del commit `db96283` (el que cerró el
plan de detección de microsatélites y es la base de esta ampliación) y el del
commit `1765971` (el último de la ampliación), cada uno en un árbol extraído
con `git archive` y con su propio directorio de compilación, nunca en el árbol
de trabajo. Ambos se ejecutaron sobre las mismas entradas y se compararon **todos**
los ficheros publicados, byte a byte. Las entradas de los escenarios salen de
las propias pruebas congeladas (las mismas configuraciones, referencias y
matrices), con el nombre de los directorios temporales fijado para que las rutas
publicadas coincidan entre los dos binarios; los dos binarios no se comparan
con literales de prueba sino entre sí. Las sumas SHA-256 de los dos
ejecutables fueron `ce4e9a55…a8dd` (base) y `f4b940a5…6515` (final).

### 13.1. Qué **no** se reabre

- **Estos escenarios sin *indels* no cambian un solo byte**, y varios tienen
  microsatélites detectados: los cuatro de la detección (referencia simulada con matriz
  generada, referencia suministrada con cambios directos, evento técnico sin
  PCR y con PCR), la publicación del recorrido técnico con las huellas
  congeladas de `tests/pcr_frozen_identity.rs`, y los escenarios 5, 6 y 9 de la
  línea base de *indels* (matriz suministrada multialélica, matriz generada
  estocástica con coeficiente de consanguinidad `F`, matriz reutilizada)
  publican exactamente lo que publicaban.
- **Ninguna subsemilla ni vector de azar existente se mueve.** Los ámbitos
  nuevos son filas añadidas detrás de las existentes; ninguna fila anterior
  cambia.
- **La verdad (`truth.jsonl`), la matriz, el catálogo, la referencia y los
  FASTQ no cambian** en ninguno de los quince escenarios con microsatélites
  cuyo VCF se mueve. Y en los quince, los haplotipos que reconstruye el VCF
  nuevo (aplicando sus registros a la referencia) son **idénticos** a los que
  reconstruía el VCF anterior: lo que cambia es la forma de escribirlos, no
  qué copia lleva qué.
- **Ninguna decisión de F2 se revoca.** Las que se enmiendan lo hacen con nota
  fechada en su propia decisión.

### 13.2. Qué cambia, y por decisión de quién

| Qué | Por qué no contradice lo cerrado | Decisión |
|---|---|---|
| Una fila suministrada de la matriz que cae **dentro de un microsatélite detectado** deja de retirar el tracto y pasa a ser **un alelo más** del locus: el catálogo conserva el tracto, `repeat_alleles.tsv` gana una columna `variant_id` y una fila de origen `population_snvs`, la verdad y el VCF llevan el alelo absorbido | La regla anterior (retirar) era provisional por escrito: REQ-CONF-143 la declaraba así y DTF-066 era la tarea obligatoria que la sustituía | DTF-066 (registrada el 28/10/2026 por el responsable) y DTC-105 (indels pequeños en la matriz, con DP-IND-16 a 20 del 03/11/2026); entrega 3, commit `98c66e5` |
| **Anclaje siempre:** todo registro VCF de microsatélite lleva delante la base de la referencia anterior al tracto, en `REF` y en cada `ALT`; si esa base es de otro microsatélite pegado el registro abarca los dos, y una variante de otra copia en esa base se funde con él | El estándar VCF pide la base de anclaje cuando un alelo quedaría vacío; así ningún alelo lo queda, tampoco el de cero repeticiones. Las anotaciones de repetición no cuentan esa base y `bcftools` 1.24 acepta los registros | Decisión del responsable del 04/11/2026, con el alcance reducido el 05/11/2026; nota fechada de DTC-064 (y de DTC-065, DTC-066 y DTC-105); entrega 3 bis, commit `16bf226` |
| La **cifra medida de bases de tracto del VCF** crece en una base por alelo anclado (y por lo que se funde) | Es consecuencia directa del anclaje: la medida cuenta lo que el VCF lleva | DTC-097 (cota de bases de tracto), por la decisión de la fila anterior |
| Cuatro ámbitos de azar nuevos del generador de *indels* entran en `catalogs/subseed-scopes-v10.tsv`, y `SUBSEED_CATALOG_VERSION` sigue en `"10"` | **Ningún byte publicado se mueve**: la versión que se publica es la misma, y esa versión no entra en la derivación de ninguna subsemilla. Solo cambia la huella del fichero del catálogo | DP-IND-14 y DTC-106, por la regla de la etapa alfa (DTC-036, nota del 28/10/2026); entrega 4, commit `b189264` |
| Esquemas retocados **in situ** (configuración general v2 y v4; configuración efectiva v4, v5 y v6; manifiesto general v4, v5 y v6; verdad v2; metadatos de perfil F5 v1 y v2) y un esquema nuevo para los metadatos del catálogo de repeticiones | Regla alfa: `v0.2.0-test` no es una publicación y los esquemas se retocan en su versión. Los retoques admiten campos nuevos opcionales; ningún documento de los escenarios sin *indels* los publica | Regla de la etapa alfa (DTC-036, nota del 28/10/2026), con la decisión de cada campo en DTC-105 a DTC-107 |

### 13.3. Qué bytes se mueven exactamente, medido

Todo lo que no figura en esta tabla es idéntico, fichero a fichero.

| Escenario | Resultado |
|---|---|
| Los **cuatro de la detección** (8, 10, 15 y 15 ficheros publicados) | **Idénticos, todos los ficheros** |
| **Publicación del recorrido técnico** de `tests/pcr_frozen_identity.rs` (13 ficheros, FASTQ incluidos) | **Idéntica.** Además la prueba entera, con sus huellas congeladas, da lo mismo en los dos árboles |
| **Escenario 5** (matriz suministrada multialélica, 12 ficheros), **6** (estocástica con `F`, 10) y **9** (reutilizada, 20) de la línea base de *indels* | **Idénticos** |
| **Escenario 7** (detección con matriz generada, solo SNV; 14 ficheros) | Difieren **5**: `truth.vcf.gz` (`d1bfc81f…` a `7f95265e…`, 40 a 38 registros), su índice, `repeat_alleles.tsv` (la columna de cifra de bases de tracto del VCF) y la efectiva y el manifiesto. La verdad, la matriz, el catálogo y la referencia son idénticos. Los dos SNV generados que caen justo en la base anterior a un tracto (posiciones 300 y 1800) dejan de tener registro y se funden en el del microsatélite. Causa: anclaje siempre |
| **Escenario 8** (SNV suministrado dentro de un tracto detectado; 15 ficheros) | Difieren **8**: `repeat_catalog.tsv` (`891e1699…` a `117d997f…`; recupera el `(CA)10` de 801 a 820), `repeat_catalog.metadata.json` (sin tractos retirados, con el alelo absorbido y sus dos limitaciones), `repeat_alleles.tsv` (la fila absorbida), `truth.jsonl` (el SNP de la 810 deja de ser un caso aparte), `truth.vcf.gz` y su índice (un registro de microsatélite anclado en la 800 que lleva el alelo absorbido; antes no había registro en esa zona porque el sorteo de la matriz no daba portadoras), la efectiva y el manifiesto. Causa: absorción (DTF-066) más anclaje. Es la única diferencia en la que **cambian las copias** que describe el VCF, y es lo que decidió DTF-066 |
| **Muchos loci** de `tests/repeat_scale_frozen_identity.rs` (23 escenarios) | **8 idénticos** (`v-136`, `w-flankdel-5`, `w-min-a`, `w-plain-cross`, `x-11063`, `x3338`, `y-1699`, `y-2813`: su registro de repetición ya empezaba antes del tracto, o no tienen ninguno) y **15 con tres ficheros distintos cada uno**: `truth.vcf`, la efectiva y el manifiesto. Los FASTQ, la verdad, la matriz, el catálogo y la referencia son idénticos |

De los 15 escenarios de muchos loci, 8 conservan el número de registros y solo
ganan la base de anclaje (`40045`, `impure-tract`, `r03`, `rb-over-alt-1831`,
`v-163`, `v-175`, `w-bound-0`, `w-cap-2090`), y 7 pierden registros porque
se funden: los dos de muchos loci (18 a 16 registros, por las dos parejas de
loci pegados), `20248` (6 a 5), `w-atreg-4` (3 a 2), `x-1392` (5 a 4),
`x-12168` y `x-14771` (5 a 3). En esos 15 escenarios la efectiva cambia solo en
`repeat_output_budget` (la cifra de bases de tracto del VCF por locus y las
dos totales); el manifiesto, solo en las mismas cifras (`repeat_loci.tract_output`)
y en la huella y el tamaño de los ficheros que cambian. Las huellas del VCF de cada escenario antes y después:

| Escenario de muchos loci | `truth.vcf` antes | después |
|---|---|---|
| tartamudeo de base | `20d1e14d…` | `b658bf22…` |
| PCR con tartamudeo clonal | `d1a6e725…` | `34e5d087…` |
| `20248` | `ee483a14…` | `e57c95a5…` |
| `40045` | `75554a40…` | `7131de71…` |
| `impure-tract` | `b9f1cd5d…` | `ba27a998…` |
| `r03` | `dea94d49…` | `929dbb56…` |
| `rb-over-alt-1831` | `9760c9f1…` | `b113e2c9…` |
| `v-163` | `8a0a4bb3…` | `9456f26c…` |
| `v-175` | `53e767b6…` | `fc299fc3…` |
| `w-atreg-4` | `d052d0fa…` | `c7dde7cb…` |
| `w-bound-0` | `b035a6dc…` | `a4cded59…` |
| `w-cap-2090` | `17c49b11…` | `a6869268…` |
| `x-12168` | `ca984bed…` | `bcb9dbef…` |
| `x-1392` | `201b236a…` | `16782835…` |
| `x-14771` | `653d90de…` | `f0ebcddc…` |

**Cómo se comprobó que el VCF dice lo mismo.** Para cada uno de los quince
escenarios y para el 7 se aplicaron los registros de cada VCF, copia por copia,
a la referencia publicada y se compararon las secuencias resultantes entre el
binario base y el final: **son idénticas** (16, 6, 4 o 2 haplotipos por
secuencia según el escenario). En el escenario 8 son distintas y lo esperado:
las copias que antes no llevaban nada en la 810 llevan ahora el alelo
absorbido, que es el efecto de DTF-066. La atribución de cada fusión a su
regla (pisar la base de anclaje, o ser el microsatélite pegado) es la de la
nota de DTC-064 y la de la cabecera de `tests/repeat_scale_frozen_identity.rs`;
no se repitió fusión por fusión, y esa es la parte de esta medición que
descansa en el texto de la decisión y no en un experimento propio.

### 13.4. Dónde vive cada literal

| Sitio | Qué congela | Qué dice hoy |
|---|---|---|
| `tests/repeat_detection_frozen_identity.rs` | Los cuatro escenarios de la detección | Sin cambios desde su congelación contra `d101f8f`; la medición de arriba confirma que siguen valiendo |
| `tests/repeat_scale_frozen_identity.rs` | Los 23 escenarios de muchos loci (resumen de cada tabla normalizada y de los documentos) | Quince recongelados el 04/11/2026 por el anclaje, con la decisión escrita en la cabecera; ocho sin tocar |
| `tests/indel_baseline_frozen_identity.rs` | Escenarios 5 a 9 de la sección 5 del plan de *indels* | 5, 6 y 9 sin tocar; 8 recongelado el 03/11/2026 (absorción) y 7 y 8 el 04/11/2026 (anclaje), con ambas decisiones en la cabecera |
| `tests/pcr_frozen_identity.rs` | La publicación sin amplificación y la primera pareja del muestreador | Sin cambios |
| `tests/subseed_derivation.rs` | La huella del fichero `subseed-scopes-v10.tsv` | De `9509f693…` a `dcb5ef63…` el 05/11/2026 (DP-IND-14, DTC-106); no es un byte publicado |

### 13.5. Pruebas y su variante defectuosa

Las mutaciones que se citan son las que dejaron anotadas las entregas
respectivas en los docstrings de sus pruebas; no se repitieron para esta
sección.

| Cambio | Prueba | Contra qué muere |
|---|---|---|
| Absorción | `a_saturated_absorbing_locus_follows_the_per_population_formula` (`tests/population_indel_absorption.rs`) y el control del escenario 8 | sumar frecuencias en el alelo duplicado; repartir con el vector común en vez del de cada población; sortear la fila absorbida además como locus de la matriz |
| Anclaje | `a_record_fused_with_a_snv_on_the_anchor_base_takes_no_second_anchor` | anteponer la ancla al registro ya construido en vez de al intervalo de cada alelo con tracto (el registro fundido empezaría en la 799), en el productor y en el oráculo; y no anclar |
| Anclaje y pegados | `a_pasted_tract_that_no_copy_changes_lends_its_last_base_as_anchor` | no anclar; anteponer la base al registro ya construido, en el productor y en el oráculo |
| Pegados no anotables | `a_pasted_compound_that_a_copy_keeps_is_rejected_naming_the_shared_anchor` y `two_pasted_tracts_with_equal_bases_and_different_annotations_are_rejected_naming_the_shared_anchor` (`tests/vcf_overlap_fusion.rs`) | el mensaje anterior, que atribuía el rechazo a una inserción o deleción directa que no existe; derivar la anotación de las bases en vez de por posición |
| Todo escenario sin *indels* | Las huellas de los ficheros de la tabla 13.4 | cualquier cambio que mueva bytes de una ejecución sin *indels* ni tractos tocados |

### 13.6. Evidencia que hay que repetir

Esta comparación entre el binario del commit base y el final **debe repetirse
si alguna vez se toca de nuevo el VCF de microsatélite, la absorción o el
catálogo de ámbitos de azar**, porque es la única comprobación que distingue
una ampliación acotada de una reescritura silenciosa. Los árboles extraídos,
las entradas, las salidas de los dos binarios, el listado de diferencias con
sus huellas (`diferencias.tsv`) y el resumen por escenario
(`resumen-escenarios.tsv`) se dejaron el 05/11/2026 en un directorio temporal
de la sesión (`ind-e6/`), que no es duradero: lo duradero es este
procedimiento.
