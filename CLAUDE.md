# Guía para Claude Code

Autoridad única sobre política de agentes y forma de trabajo en este
repositorio. **Sustituye a `AGENTS.md`**, que queda como histórico de la etapa
de Codex y no debe consultarse para decidir nada.

Las secciones 1 a 5 son genéricas y **exportables a otros proyectos** tal cual.
De la 6 en adelante es específico de este repositorio.

---

## 1. Enrutamiento de modelos

El agente raíz elige **explícitamente** modelo y esfuerzo de cada subagente. No
se hereda el modelo por inercia.

Antes de crear un subagente:

1. comprobar si basta con una búsqueda, un comando o una edición pequeña; en ese
   caso **no** crear el subagente;
2. acotar una responsabilidad independiente y verificable;
3. elegir el nivel **mínimo** que preserve la calidad necesaria;
4. enviar un contexto autocontenido y reducido;
5. decir al usuario qué nivel se eligió cuando la elección sea material.

| Tipo de trabajo | Modelo | Esfuerzo |
|---|---|---|
| Estado, inventario, búsquedas acotadas, ejecución de comandos, formato, documentación mecánica | Haiku 5.5 | bajo o medio |
| Exploración concreta del código | Haiku 5.5, o Sonnet 5.5 si hay que razonar sobre lo hallado | medio |
| Planificación, documentación técnica | Sonnet 5.5 | medio |
| **Toda implementación**, también la ordinaria, sus correcciones y sus pruebas (decidido por el responsable el 10/11/2026, tras dos graves en un lote implementado con Sonnet) | Opus 5.5 | alto |
| Implementación compleja entre módulos, corrección de un defecto grave | Opus 5.5 | alto |
| Arquitectura material, decisiones biológicas o estadísticas difíciles | Opus 5.5 | alto |
| **Revisión adversarial** y revisión independiente de cierre (decidido por el responsable el 04/12/2026) | Fable 5.2 | alto |
| Solo cuando Opus 5.5 en alto se ha quedado corto **de forma demostrada** | Fable 5.2 | alto |

**Sobre Fable 5.2.** Es el modelo más capaz, para el razonamiento más
exigente y el trabajo agéntico de horizonte largo. **Cuesta bastante más que
Opus 5.5**, así que se reserva para la revisión adversarial y la de cierre
(responsable, 04/12/2026). En implementación solo se usa tras un fracaso
concreto de Opus, no por precaución. **Excepción decidida por el responsable
el 13/11/2026** (entonces con Fable 5.1): los revisores de la revisión de
cierre de la función 1 (entrega 8) fueron Fable en esfuerzo alto.

Modelos actualizados a la familia 5.5 y a Fable 5.2 por el responsable el
04/12/2026; ese mismo día la revisión adversarial y la de cierre pasaron
de Opus a Fable.

`xhigh`, `max` o equivalentes solo si el usuario lo pide o si una evaluación
reproducible demuestra que hacen falta. No se eleva por precaución genérica.

**Escalado.** Subir de Sonnet a Opus solo si se cumple alguna condición:
contradicción entre especificación, arquitectura y código; invariante científica,
corrupción o pérdida de datos en juego; una corrección grave ha fallado o
reaparecido tras una revisión; el plan exige revisión independiente de cierre; o
el usuario prioriza expresamente la calidad sobre la cuota.

Resuelto el punto crítico, **volver a bajar** para correcciones mecánicas,
documentación, puertas y seguimiento.

## 2. Contexto y concurrencia

- No heredar el chat entero. Enviar una tarea autocontenida con ficheros,
  contratos, límites y resultado esperado.
- Historial completo solo si la tarea depende de decisiones conversacionales que
  no estén registradas en el repositorio.
- **No más de dos subagentes Opus activos a la vez.** Confirmado por el
  responsable el 22 de septiembre de 2026; hasta entonces el documento decía
  uno, heredado literalmente de la política de Codex.
  **Excepción para el desarrollo de la versión 2** (decidida por el
  responsable el 24/12/2026): no hay número máximo. Se lanza un agente por
  cada pieza que sea **independiente** (no necesita el resultado de otra en
  curso), cuyo encargo diga **qué ficheros son suyos y cuáles no puede
  tocar**, y que trabaje en **su propia copia** del repositorio (un árbol de
  trabajo de git aparte, con su propio directorio de compilación), sin
  commit. El agente raíz junta las piezas una a una, resuelve los conflictos
  y pasa las puertas. No cambian la revisión adversarial única por hito,
  sobre el hito ya juntado, ni la puerta completa del agente raíz. Si dos
  piezas comparten un formato o una interfaz, uno lo fija por escrito
  primero y los demás parten de ese texto.
- **Y nunca dos sobre el mismo estado mutable.** No es lo mismo que el límite
  anterior y protege de otra cosa: dos agentes que trabajen a la vez sobre el
  árbol de trabajo se pisan. El 21 de septiembre un revisor y un implementador
  compartieron el directorio temporal y **por poco cruzan sus arneses de
  mutación**, lo que habría hecho perseguir un fantasma. La forma de evitarlo
  que funcionó: el que solo lee trabaja sobre una copia extraída de un commit
  con `git archive`, con su propio directorio de compilación, y el encargo se
  lo dice explícitamente.
- No lanzar dos agentes para la misma pregunta. Las revisiones independientes se
  ejecutan en secuencia y sobre el estado ya corregido.
- No crear un agente solo para esperar, consultar estado o ejecutar un comando.
- **No reutilizar un implementador para una tarea ajena**: su contexto acumulado
  se cobra entero en cada reanudación. Para un asunto nuevo, agente nuevo.

## 3. Registro mínimo de cada encargo

Todo encargo a un subagente debe llevar:

- objetivo y propiedad exactos;
- modelo y esfuerzo elegidos, y por qué;
- contexto heredado mínimo;
- ficheros o módulos en alcance;
- prohibición de revertir cambios ajenos;
- puertas, pausas y acciones externas permitidas;
- condición de escalado o de **detención** —qué debe hacer que se pare e informe
  en vez de improvisar.

## 4. Ciclo de trabajo por hito

Un **hito** es una entrega del plan (por ejemplo, la entrega 15); sus **pasos**
son las líneas numeradas dentro de ella (E15.1, E15.2…).

El ciclo completo se hace **una vez por hito, no por paso**. Los pasos de un
hito se implementan seguidos, cada uno con la puerta rápida (sección 7); la
revisión adversarial, las correcciones y la puerta completa llegan al final,
sobre todos los pasos juntos. **Un paso no lleva revisión propia**, por grande
que sea. Decidido por el responsable el 21/12/2026, siguiendo lo que el
estudio `simulator_evaluation` decidió el 09/12/2026 al medir que el 70 % del
tiempo de sus agentes se iba en verificar, sobre todo en repetir la batería
completa. Aquí había pasado lo mismo: la skill de ejecutar planes pedía
revisión en cada paso y se aplicaba así.

1. **Implementador** (Opus 5.5, esfuerzo alto), con la puerta rápida en cada
   paso. Verifica él mismo que sus pruebas de regresión fallan con la variante
   defectuosa y entrega la lista (qué mutó, con qué huella antes y después, qué
   prueba falló).
2. **Revisor adversarial** independiente (Fable 5.2, alto), sobre el diff del
   hito entero. No modifica el repositorio y **reproduce cada hallazgo
   ejecutando**; si no puede reproducir algo, lo declara como sospecha; si no
   puede ejecutar una puerta, lo dice en vez de darla por buena. Pasa la
   puerta rápida y las pruebas de integración de lo que revisa, no la puerta
   completa. **No repite las mutaciones del implementador**: muta solo donde
   sospecha que una prueba no puede fallar.
3. Los hallazgos vuelven **al mismo implementador**, que los aplica él con la
   puerta rápida y las pruebas afectadas.
4. El agente raíz pasa **por su cuenta** la puerta completa, **una sola vez**,
   sobre el estado final ya corregido, y comprueba **por muestra** que las
   regresiones discriminan: tres o cuatro mutaciones de las que más importan,
   no la lista entera del implementador. Si la entrega mide filas del banco,
   las compara con las últimas del mismo escenario y explica en su informe
   cualquier subida de más de un 20 % en tiempo o memoria (decidido por el
   responsable el 14/11/2026: la puerta de rendimiento de la integración
   continua solo caza regresiones de orden de magnitud).
5. Commit y push **solo con autorización explícita**.

Un hito que sea solo texto (guía, especificación, `TO_DO.md`) no lleva
implementador ni revisor adversarial: lo escribe y lo relee el agente raíz
contra el código que cita.

El implementador puede rechazar un arreglo propuesto por el revisor si demuestra
que no basta; ha ocurrido y tenía razón. Lo que no puede es rechazarlo sin
demostrarlo.

### Regla de corte: qué reabre una ronda

Decidida por el responsable el 12 de octubre de 2026, tras varias tandas de
cobertura que se alargaron a dos y tres rondas por hallazgos menores.

- **Solo un hallazgo medio o grave reabre ronda**: un defecto real del
  programa, o una prueba que consagra algo contrario al contrato o que no puede
  fallar por lo que dice cubrir.
- **Los menores no reabren ronda**: comentarios o textos del registro
  inexactos, límites que otra comprobación ya caza, equivalentes sin anotar.
  El agente raíz los aplica al hacer el commit si son triviales, o se anotan
  como deuda.
- **Una sola revisión adversarial por tanda o hito.** Si la ronda siguiente solo
  corrige hallazgos menores, basta la verificación del agente raíz.
- **Un objetivo sin final natural se cierra con un criterio escrito**, no cuando
  ya no queda nada que encontrar. Para DT-001: se da por cerrada al terminar la
  tanda 9 del juez de los recursos publicados, con lo que quede anotado como
  inalcanzable.

### El defecto recurrente número uno

**Pruebas que no pueden fallar por el defecto que dicen cubrir.** Apareció diez
veces durante F5, y después dos guardas del oráculo resultaron estar
descubiertas por la batería entera. Sus formas: aserción implicada por una
condición anterior; fixture degenerado; oráculo circular; identidad escrita a
mano junto al bucle en vez de contabilizada dentro; mutación que no muta.

De ahí la disciplina, exigida en cada encargo y verificada de nuevo por el
agente raíz:

1. Toda regresión se verifica **fallando** contra la variante defectuosa. Lo
   hace quien la escribe; el revisor y el agente raíz, por muestra (pasos 2 y
   4 del ciclo).
2. Se comprueba **que la mutación mutó** (SHA antes y después).
3. La copia de seguridad va **fuera de git**. Nunca `git checkout --`: ya
   descartó una corrección sin commitear.
4. Si una aserción no puede ejercitarse, se dice **en su docstring**, sin
   adornos, en vez de fingir que discrimina.

Un fixture ordinario a menudo **no** ejercita la guarda, porque otra
comprobación caza antes la discrepancia. Cuando pase, hace falta un fixture
**saturado**, que haga indistinguible todo lo demás.

### Prohibiciones permanentes

- **Bucles de sondeo** (`until ...; do :; done`). Consumen un núcleo, falsean
  cualquier medida de tiempo o CPU y rebotan notificaciones obsoletas. Ha
  ocurrido dos veces; una falseó un rendimiento en un 66 %. **También con
  `sleep` dentro** (`until <condición>; do sleep 30; done`): no consume CPU,
  pero si la condición nunca se cumple espera para siempre. El 12 de octubre de
  2026 uno esperó 13 horas a un fichero que se quedó en 38 de 40 líneas y dejó
  parado al agente que lo esperaba. Para esperar, se ejecuta el trabajo y se
  aguarda su notificación.
- **Commits o push sin autorización explícita.** No hay permiso permanente.
- **Etiquetar una puerta con un comando que no se ejecutó.**

---

## 5. Cómo escribir en el chat

El usuario ha pedido expresamente el lenguaje **más claro posible**. A veces le
resulta difícil seguir lo que se le cuenta, y casi siempre la causa es la misma:
nombrar las cosas por su código.

- **No nombrar nada solo por su código, su número o su identificador.** Ni
  «DTC-089», ni «F5.3», ni «GPS-RES-101», ni un hash de commit a secas, ni el
  nombre de una función o una prueba sin más.
- Si el código hace falta —y a veces hace falta, porque es lo que permite
  buscarlo—, **va siempre acompañado de qué es**: «DTC-089, el contrato que fija
  cuántos recursos puede consumir una ejecución».
- Lo mismo con ficheros y funciones: decir **qué hacen**, no solo cómo se
  llaman.
- Al recuperar un asunto de antes, recordar en una frase de qué iba, sin dar por
  supuesto que el código lo evoca.
- Si el usuario pide que algo se explique más claro, reexplicarlo entero en
  llano, sin hacerle sentir que está repitiendo la pregunta.

Esto vale para el chat. En los documentos y en el código, los identificadores
normativos se usan como siempre: allí son la referencia exacta.

---

## 6. Este proyecto

Simulador de poblaciones genómicas en Rust 2024. La **función 1** (genomas
de menos de 1 Mb, muchos individuos y miles de escenarios para probar
llamadores de variantes, rápido) está cerrada en la versión 1.0.0. La
**versión 2** (individuos generados con msprime a partir de una historia
demográfica) está cerrada en la 2.0.0 desde el 28/12/2026. `#![forbid(unsafe_code)]` en los dos raíces de crate
(`src/lib.rs` y `src/main.rs`). Binario `gps`.

- **Rama `version-2`**, creada el 23/12/2026 desde el planteamiento de la
  versión 2; la 2.0.0 está en la etiqueta `v2.0.0`, que es también `main`
  desde el 28/12/2026. La versión 1 está congelada en la etiqueta `v1.0.0` y
  en la rama `funcion-1`; no se tocan salvo para una corrección de la 1.x
  que el responsable pida. El programa anterior a la
  función 1 está congelado en la etiqueta `v0.2.0-alfa-f5` y en la rama
  `desarrollo`, que tampoco se tocan; lo que se trasplante de él se recupera
  con `git show v0.2.0-alfa-f5:<ruta>`, junto con sus pruebas unitarias.
- **Castellano** en documentos, planes, informes, comentarios y conversación.
  **Inglés** en el código y en los nombres de las pruebas.
- **Contra la sobreingeniería.** «¿No sería más fácil...?» es una corrección,
  no una duda. Una dependencia entra con el primer código que la usa.

### Dónde está la autoridad

| Qué | Dónde |
|---|---|
| Planteamiento de la versión 3 (poblaciones segregantes) y sus decisiones | `design/planteamiento-version-3-segregantes-0.1.md` |
| Requisitos de la versión 3 | `design/especificaciones-version-3-0.1.md` |
| Planteamiento de la versión 2 (msprime) y sus decisiones | `design/planteamiento-version-2-msprime-0.1.md` |
| Requisitos de la versión 2 | `design/especificaciones-version-2-0.1.md` |
| Requisitos de la función 1 | `design/especificaciones-funcion-1-0.1.md` |
| Plan por entregas y decisiones del responsable | `design/propuesta-replanteamiento-funcion-1-0.1.md`, sección 8 y tabla de la sección 9 |
| Casos límite que deben ser pruebas | `design/casos-limite-funcion-1-0.1.md` |
| Cifras objetivo y medidas | `benchmarks/funcion-1/` (`run.sh`, `resultados.tsv`) |
| Asuntos aplazados para más adelante | `TO_DO.md` |
| Mediciones del programa viejo | `design/revision-casos-uso-0.1.md` |
| Documentos del programa viejo (no normativos) | `design/archivo/` |
| Otros restos del programa viejo (evidencias, guía de uso, validación externa, Dockerfile) | `old_config/` |
| Skills del proyecto | `.claude/skills/*/SKILL.md` |

Ante un conflicto entre el código y un documento normativo, **manda el
documento**, y la contradicción se resuelve antes de seguir. Una cifra o una
propiedad afirmada en un documento **se comprueba**. Los documentos archivados
son fuente para trasplantar, no autoridad.

### Skills disponibles

`implementar-funcionalidad-rust`, `revisar-codigo-rust`,
`revisar-rendimiento-rust`, `aplicar-correcciones-rust`,
`auditar-clonaciones-rust`, `ejecutar-plan-rust`, `planificar-implementaciones`,
`redactar-arquitectura`, `redactar-especificaciones`, `redactar-texto-tecnico`.

Viven en `.claude/skills/`, que es donde Claude Code las descubre: se ofrecen
solas y se invocan por su nombre. Hasta el 19 de septiembre de 2026 estuvieron
en `.agents/skills/`, la ruta de Codex, donde **no se cargaban**; había que
abrirlas a mano como ficheros y citar su ruta en cada encargo. Si alguna vez
dejan de aparecer en la lista de skills, ese es el primer sitio donde mirar.


## 7. Puertas

Dos niveles (responsable, 21/12/2026).

**Puerta rápida**: en cada paso de un hito, en la revisión y tras las
correcciones.

```bash
cargo fmt --all -- --check
cargo clippy --all-targets --locked -- -D warnings
cargo test --lib --locked
cargo test --locked --test <fichero de tests/ de lo tocado>   # uno por fichero
```

**Puerta completa**: **una vez por hito**, la pasa el agente raíz sobre el
estado final ya corregido, en el árbol donde se hará el commit:

```bash
cargo fmt --all -- --check
cargo clippy --all-targets --locked -- -D warnings
cargo test --all-targets --locked
cargo test --doc --locked
cargo build --release --locked --target x86_64-unknown-linux-gnu
```

Desde la entrega 1, además:

- **puerta externa del VCF**: `bcftools norm --check-ref e`, y `bcftools
  consensus` de cada copia, que debe coincidir byte a byte con el FASTA de
  haplotipo (con la excepción de los microsatélites que fija la
  especificación);
- **reproducibilidad**: dos ejecuciones con la misma semilla dan bytes
  idénticos, con distinto número de hilos, salvo los `.trees` de la
  genealogía de la versión 2 (tskit anota fecha e identificador), que se
  comparan por sus tablas;
- **fila del banco** para R0, R1 y R2 con `benchmarks/funcion-1/run.sh`. Una
  ejecución cada vez, con `ulimit -v 12582912`, como mucho 70 minutos y sin
  otro trabajo pesado en paralelo. Una cifra no medida se marca como
  extrapolación en su fila.

**Dependencias externas de las puertas.** Las pruebas lanzan `bcftools` y
`tabix`, y el resultado depende de lo que encuentre el camino de búsqueda.
Antes de dar por buena una cifra de pruebas, comprobar con qué entorno se midió.

- **`bcftools` y `tabix` deben ser exactamente 1.24.** Están compiladas en
  `/usr/local` desde el 20/09/2026, por delante de `/usr/bin`. Las del sistema
  siguen instaladas porque `vcftools` depende de ellas.
- **La integración continua** (`.github/workflows/ci.yml`) compila esas dos
  herramientas desde las fuentes oficiales con la huella fijada, y compila las
  pruebas sin información de depuración por el disco del runner. Estuvo en
  rojo del 12/09 al 25/10/2026 sin que nadie lo viera: **comprobar la CI
  después de cada push**.
- **uv (0.9.30 o posterior) y Python son dependencias de las puertas**
  desde la entrega 19 de la versión 2 (24/12/2026). Las pruebas de los
  fundadores (`tests/founders_*.rs` y las de `[founders]` en `examples.rs`,
  `reproducibility.rs` y `external_gate.rs`) ejecutan el ayudante de
  msprime con uv, que prepara el entorno fijado por
  `helper/environment.py.lock` (Python 3.13.12, msprime 1.4.5, tskit
  1.0.4, demes 0.2.3, numpy 2.5.5 y sus dependencias, con huella) y lo
  guarda en `~/.cache/gps` y en su caché. La primera vez necesita red. Si
  falta uv o es anterior, esas pruebas **fallan**, no se saltan. En este
  puesto, uv 0.14.0 está en `~/.local/bin`, por delante en el PATH (el
  0.4.19 de `/usr/local/bin` es viejo y no sirve). La integración continua
  instala uv 0.14.0 con huella fijada. El generador de entradas del banco
  del programa viejo sigue usando solo la biblioteca estándar.
- **Desde esta sesión no hay clave SSH**: el push se hace por HTTPS con la
  credencial de `gh` (`git -c credential.helper='!gh auth git-credential' push
  https://github.com/ximocanizares/genome_population_simulator.git ...`).

Fallos preexistentes: ninguno.

## 8. Entorno

Disco WSL: el 7 de noviembre de 2026 medía 1007 GB, con 750 GB libres (22 %
usado); conviene volver a medirlo antes de citarlo. El volumen **no crece
solo** más allá de su techo, y liberar espacio dentro no lo devuelve a Windows
sin compactar el `.vhdx`. La máquina tiene 14 núcleos y 27 GB de RAM.
`target/` todavía guarda los artefactos del programa viejo; con el crate nuevo,
`cargo clean` los libera sin coste.
