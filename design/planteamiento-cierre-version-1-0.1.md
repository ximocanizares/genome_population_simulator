# Planteamiento del cierre de gps hasta la versión 1.0

- **Fecha:** 21 de diciembre de 2026.
- **Estado:** **decidido por el responsable el 21/12/2026**, las cinco
  decisiones de la sección 3 en su recomendación. La entrega 15 empieza ese
  mismo día.
- **Punto de partida:** `gps 0.7.0` más dos commits sin versión nueva
  (`9d44f71`, pruebas de la regla de anulación y guía), cabeza de
  `funcion-1` y de `main`, subida y con la integración continua en verde
  (20/12/2026).
- **Qué cubre:** la deuda abierta de `TO_DO.md`, la petición del estudio
  `simulator_evaluation` que sigue pendiente (F por individuo no uniforme,
  09/12/2026) y dos de las tres que anotó sin pedir (los textos de la
  cobertura), según sus informes de la población (11/12/2026), las lecturas
  y el rendimiento (19 y 20/12/2026).
- **Autoridad:** manda `design/especificaciones-funcion-1-0.1.md` (la
  especificación). Casos límite: `design/casos-limite-funcion-1-0.1.md`.
  Uso: `uso/GUIA.md` (la guía) y `uso/referencia.toml`. Forma de trabajo:
  `CLAUDE.md`, con el ciclo **por hito** del 21/12/2026: cada entrega es un
  hito, sus pasos se validan con la puerta rápida y la revisión adversarial,
  las correcciones y la puerta completa se hacen una vez, al final.

## 0. Resumen

Los informes del estudio no encuentran ningún error de cálculo en gps: cumple
sus doce objetivos de rendimiento, lo configurable se ajusta al dato real, y
lo que no se parece son límites del diseño (ligamiento, estructura entre
poblaciones, perfil de errores fijo). Lo que falta para dar el programa por
terminado es poco y está acotado:

| Entrega | Qué trae | Cambia la salida | Versión |
|---|---|---|---|
| **15. Deuda y textos** | Un solo destino para la deleción que acaba en el ancla con una inserción en el ancla; aviso de cero parejas; las dos pruebas que faltan de la regla de anulación; los huecos de esa regla, aceptados y dichos en la guía; la cobertura con muchas secuencias cortas y su dispersión, en la guía | Solo en ese caso raro con variantes suministradas, y un aviso nuevo en `stderr` | 0.8.0 |
| **16. F por individuo con dispersión** | `individual_inbreeding` con una beta dada por media y desviación, además de la uniforme | Solo si se usa la beta | 0.9.0 |
| **17. Cierre** | Revisión adversarial de cierre del programa entero, correcciones, banco, guía final | Lo que salga de la revisión | **1.0.0** |

**Fuera de la 1.0**, como versión 2 con especificación propia: generar los
individuos con msprime dentro de gps (historia, ligamiento, estructura y
migración; `TO_DO.md`). Siguen en `TO_DO.md`, sin fecha: el perfil de
errores configurable, las translocaciones, releer una verdad con
estructurales y `SVTYPE` y `END` obsoletos en VCF 4.5.

## 1. Qué queda y de dónde sale

### 1.1. Deuda abierta (`TO_DO.md`, «Deuda abierta»)

1. **Deleción que acaba en el ancla e inserción en el ancla, en una copia.**
   Con genotipos (forma 2) el tracto queda como locus, no absorbe la
   inserción y sigue deslizando; con frecuencias (TSV) los dos sitios forman
   un locus compuesto que toca el tracto sin caber y lo retiran. Caso: tracto
   `AG` en 2808-2831 de `s1`, sitios `s1:2801 GTCTGTC>G` y `s1:2807 C>CAG`,
   los dos en la copia 1 de `P1_3`. Se desconoce qué hace la forma 3.
2. **Cero parejas sin aviso.** Si ninguna longitud de inserto con peso
   representable cabe en ninguna secuencia (260 pb con `insert_mean = 450` e
   `insert_sd = 1`), no sale ninguna pareja y el aviso del inserto no salta.
3. **Registros que se anulan fuera de la regla del 05/12/2026**: grupos no
   contiguos, tiras de tres o más registros, la guarda junto a un
   estructural y el caso con cambios como lo generado junto a un
   microsatélite. La verdad rehace bien cada copia; solo no es la escritura
   más corta.
4. **Matices de la regla de anulación** (fusión por un estado intermedio,
   efecto en las demás copias, cancelación parcial en dos registros):
   menores, ya aceptados en la revisión de cierre de la entrega 13.
5. **Dos pruebas que faltan**: sobreviven la igualdad de longitudes escrita
   como `>=` (caso sobre `TTGCATT`) y el prefijo mirando solo la primera
   base (caso sobre `GGATCTCAGG`). Las dos cambian la verdad; los casos
   están en `TO_DO.md`.

### 1.2. Peticiones del estudio (`simulator_evaluation/TO_DO.md`, «Peticiones para gps»)

| Petición | Estado en el estudio | Destino |
|---|---|---|
| F por individuo no uniforme (beta o lista) | Pedida, 09/12/2026 | Entrega 16, beta |
| Cobertura de más con muchas secuencias cortas (+5,4 % y +10,3 % en 1000 regiones de HG002) | Anotada sin pedir, 20/12/2026 | Entrega 15, guía |
| Cobertura más dispersa que la de Poisson, o decir que es casi de Poisson | Anotada sin pedir | Entrega 15, guía |
| Perfil de errores configurable | Anotada sin pedir | Fuera de la 1.0: puede deberse al secuenciador (HiSeq 2500 frente a HiSeq X) |

**La cobertura de más está comprobada en el código.** El número de parejas
es `cobertura × L / (2 × longitud de lectura)`, con `L` la suma de las
secuencias de la referencia que alcanzan el inserto mínimo (F1-LEC-01,
`src/run.rs`, cálculo de `haploid_length`), y cada fragmento se coloca entre
las posiciones donde cabe. Una secuencia de `S` bases recibe fragmentos en
proporción a `S − F + 1`, no a `S`, y no recibe ninguno de longitud mayor
que `S`; el interior de las largas queda por encima de lo pedido, en torno a
`Σ S / Σ máx(0, S − F + 1)`, y los extremos de cada secuencia, por debajo.
La explicación del estudio es esa; su cuenta región por región no encaja en
las más cortas, así que la guía debe dar el mecanismo y una cifra medida, no
una fórmula que prometa más.

## 2. Alcance

### 2.1. Qué entra

Lo de la sección 1, con el destino de la tabla del resumen.

### 2.2. Qué no entra

- **msprime dentro de gps**: versión 2 (decisión 1).
- **Ampliar la regla de anulación** (decisión 3).
- **El perfil de errores configurable** y una cobertura más dispersa que la
  de Poisson como modelo nuevo (decisión 5).
- **Cambios en el estudio** cuando salgan estas versiones: fijar el commit
  nuevo, usar `microsatellites.tsv`, la beta. Es trabajo de ese proyecto.

## 3. Decisiones del responsable (21/12/2026)

| # | Decisión | Elegido |
|---|---|---|
| PC-1 | Alcance de la 1.0 | Sin msprime; msprime será la versión 2 |
| PC-2 | Deleción que acaba en el ancla con inserción en el ancla | Retirar el tracto en las tres formas: es la regla general («lo que no cabe retira el tracto», F1-SSR-05 y F1-SNV-09) |
| PC-3 | Huecos de la regla de anulación | Aceptarlos, decirlo en la guía y pasarlos a «Aceptado» en `TO_DO.md`; ampliar la regla tocaría el escritor de la verdad para ganar solo una escritura más corta |
| PC-4 | Cero parejas | Aviso en `stderr`, como el del inserto |
| PC-5 | F por individuo | Beta con media y desviación |
| PC-6 | Peticiones anotadas sin pedir | Solo los dos textos de la cobertura |

## 4. Entregas

### 4.1. Criterios

- Cada cambio de la especificación va antes que el código que lo implementa,
  dentro de la misma entrega. Las decisiones ya están tomadas, así que no
  hay pausa entre la especificación y el código, salvo una condición de
  detención.
- Lo que solo cambia la salida en casos raros con lo suministrado (entrega
  15) va aparte de lo que añade una opción (16).
- La revisión de cierre (17) va sobre el estado final de todo lo demás.

### 4.2. Pasos de la entrega 15

- ✅ E15.1. La especificación y los casos límite recogen las decisiones PC-2,
  PC-3 y PC-4 y el reparto de la cobertura.
  - Cambia: F1-SNV-09 o F1-SSR-05 (un tracto que una copia toca con una
    deleción que acaba en su ancla y una inserción en el ancla no cabe y se
    retira, en las tres formas); F1-LEC-01 (el aviso de cero parejas
    sustituye a «Tampoco lo hay si ninguna longitud…»; y una precisión, con
    fecha y «documenta lo que el código hace», de cómo se reparten las
    parejas entre secuencias de distinta longitud); F1-VER-02 (lo que la
    regla de los registros que se anulan no cubre, aceptado); casos límite
    nuevos tras el último de la entrega 14, con la tabla de dónde está la
    prueba de cada uno.
  - Se comprueba con: relectura del revisor contra el código.
  - Hecho: F1-SNV-09, F1-SSR-05, F1-LEC-01 (aviso y reparto, con cifras
    medidas), F1-VER-02 y la cabecera de la especificación; casos límite
    147 a 149 con su tabla de pruebas.
- ✅ E15.2. Un solo destino, retirado, para la deleción que acaba en el ancla
  con una inserción en el ancla.
  - Cambia: lo que decide el destino de un tracto con lo suministrado
    (`src/microsatellite.rs`, `src/supplied.rs` o donde esté la diferencia
    entre formas).
  - Se comprueba con: el caso de `TO_DO.md` en las formas 2, 3 (si admite
    los dos cambios) y TSV da `retired` en `microsatellites.tsv` y en
    `counts.microsatellites`, y la verdad rehace cada copia (puerta externa);
    la prueba muere si se repone la conducta vieja; sin lo suministrado,
    bytes idénticos a los de 0.7.0 salvo `version`.
  - **Detención:** si retirar en la forma 2 cambia los haplotipos, o choca
    con otra regla de F1-SNV-09, parar e informar.
  - Hecho: `classify` (`src/microsatellite.rs`) juzga un locus de las
    formas 2 y 3 también por cada cambio tal como se escribió, que le pasa
    `gps run` (`src/run.rs`). Antes, formas 2 y 3: `locus 0`; TSV:
    `retired 0`. Ahora, `retired 0` en las tres. Con `mean_steps = 0` los
    haplotipos no cambian; con deslizamiento solo deja de deslizar el
    tracto retirado. Igual con un SNP en el ancla y una inserción en el
    ancla; un solo registro de la forma 2 con los dos cambios sigue como
    locus (no se puede descomponer).
- ✅ E15.3. Aviso de cero parejas.
  - Cambia: donde se emiten los avisos de lecturas (`src/run.rs` o
    `src/reads.rs`), la guía (sección 6 y la tabla de la sección 8).
  - Se comprueba con: el caso de 260 pb avisa, con la causa (ninguna
    longitud del inserto cabe en ninguna secuencia) y las cifras; con
    cobertura 0 o sin `[reads]`, no; con una secuencia en la que cabe, no;
    ningún byte de la salida cambia; en el lote sale con el id del
    escenario.
  - Hecho: `zero_pairs_warning` en `src/run.rs` y `shortest_insert` en
    `src/reads.rs`. También avisa con todas las secuencias más cortas que
    `insert_min`, así que la prueba del aviso por volumen (200 pb) lo
    descuenta.
- ✅ E15.4. Las dos pruebas de la regla de anulación que faltan.
  - Cambia: `src/vcf.rs` (pruebas), con los dos casos de `TO_DO.md`.
  - Se comprueba con: cada una muere con su variante debilitada (`>=` en la
    igualdad de longitudes; el prefijo mirando solo la primera base) y pasa
    con el código actual.
- ✅ E15.5. Textos.
  - Cambia: la guía (5.1, los huecos de la regla de anulación; 5.3 y la fila
    de `[reads]`, el reparto de la cobertura entre secuencias y que la
    profundidad es casi de Poisson salvo por la curva de GC y los duplicados
    de la PCR), `uso/referencia.toml` si hace falta, y `TO_DO.md` (lo
    cerrado sale de «Deuda abierta»; los huecos y matices pasan a «Aceptado,
    no se corrige» con su motivo).
  - Se comprueba con: cada cifra nueva de la guía, medida en esta entrega
    con el binario y anotada en el informe (por ejemplo, la profundidad del
    interior y de los extremos en una referencia de muchas secuencias
    cortas, contada desde el origen que llevan los nombres de las lecturas,
    y la razón varianza/media de la profundidad sin PCR y con curva de GC).
- ✅ E15.6. Versión 0.8.0, puerta completa.
  - Cambia: `Cargo.toml`, `Cargo.lock`.
  - Se comprueba con: la puerta completa de `CLAUDE.md`, sección 7, con la
    externa del VCF y la de reproducibilidad. Filas del banco de R0 y R1 con
    un hilo, comparadas con las de 0.7.0: no cambia el camino caliente.
  - Hecho por el implementador: versión y puerta completa (486 pruebas
    pasadas, 0 falladas, 2 ignoradas), puerta externa a mano sobre R0 y
    reproducibilidad con 1 y 8 hilos. Las filas del banco quedan para el
    agente raíz.

> Revisión de la entrega 15: una revisión adversarial (Fable 5.2, alto) del
> diff entero. No continuar hasta confirmar el resultado.
>
> **Resultado (21/12/2026):** ningún hallazgo grave ni medio; ocho menores.
> Siete los aplicó el agente raíz: tres pruebas nuevas (cambios justo
> detrás del tracto, cambios en otra secuencia, la secuencia que cita el
> aviso de cero parejas), el aviso de cero parejas precisado (solo cuenta
> la secuencia que alcanza `insert_min` en la referencia) y textos de la
> guía, la especificación y el código. El octavo, los cambios de una copia
> que se anulan entre sí, el responsable decidió documentarlo como límite
> (F1-SSR-05). La guarda estructural de la regla de anulación pasó a
> «Protecciones sin prueba» de `TO_DO.md`. Verificación del agente raíz:
> cuatro mutaciones por muestra, todas cazadas; puerta completa (487
> pasadas, 0 falladas, 2 ignoradas); R0 con 1 y 8 hilos idéntico;
> `bcftools norm --check-ref e` sin errores y `bcftools consensus` igual
> al FASTA en las 100 copias; banco R0 4,8 s y R1 80,8 s con un hilo, sin
> regresión. **Entrega 15 cerrada.**

### 4.3. Pasos de la entrega 16

- ✅ E16.1. La especificación define la beta: `individual_inbreeding = { model
  = "beta", mean, sd }`, con sus límites (`0 < mean < 1`,
  `0 < sd² < mean (1 − mean)`; qué hacen `sd = 0` y los extremos), cómo se
  pasa a los parámetros de la beta, el algoritmo de muestreo con nombre y
  versión (reproducible entre plataformas, con `rand_chacha` y sin
  dependencias nuevas salvo que no haya otra) y el flujo por individuo
  (el mismo ámbito `inbreeding` que la uniforme). F1-IND-07.
  - **Pausa**: el responsable aprueba el texto antes de implementar.
  - Hecho por el agente raíz: F1-IND-06 y F1-IND-07, casos límite 150 a
    154; **aprobado por el responsable el 21/12/2026**.
- ✅ E16.2. `gps run` sortea la F de cada individuo de la beta.
  - Se comprueba con: media y desviación de muchas F sorteadas dentro de su
    error frente a lo pedido (prueba estadística con cota escrita, no a
    ojo); la F anotada en `scenario.json` es la usada; con la uniforme,
    bytes idénticos a los de 0.8.0 salvo `version`; mismos bytes con 1 y 8
    hilos; los límites inválidos dan error de configuración con la causa.
  - Hecho por el implementador: `individual_inbreeding` pasa a ser un tipo
    con las dos formas (`src/inbreeding.rs`), validado en
    `src/config.rs` con mensajes que nombran la población y la clave o la
    condición; sorteo de Cheng BB y BC en `src/rng.rs`, con `W` acotado al
    desbordar y la fórmula de BB reescrita para que `2ab` no desborde.
    Casos límite 150 a 154 con pruebas (tabla «Dónde está la prueba de
    cada caso de la entrega 16» de los casos límite).
- ✅ E16.3. Guía, `uso/referencia.toml`, versión 0.9.0 y puerta completa.
  - Hecho por el implementador: la guía explica las dos formas de la F por
    individuo (tras la tabla de claves) y el error de la beta;
    `uso/referencia.toml` lleva una beta activa en la población P3;
    versión 0.9.0; puerta completa y reproducibilidad con 1 y 8 hilos.

> Revisión de la entrega 16.
>
> **Resultado (21/12/2026):** ningún hallazgo grave ni medio; cuatro
> menores, aplicados por el agente raíz: el límite de precisión con
> desviaciones diminutas (por debajo de 10⁻⁸ la desviación realizada puede
> pasar hasta un 28 % de la pedida) y la F fija con `sd` por debajo de
> 10⁻¹⁵⁴, dichos en la especificación, la guía y el código; `sd = -0.0`
> se anota como `0.0`, con su prueba; y tres mutaciones del sorteo que
> sobreviven (dos equivalentes), anotadas en los casos límite. El juez
> independiente del revisor: 41 juegos de parámetros con hasta 2·10⁶
> sorteos, peor |z| = 3,1; ningún par admitido con α o β no positivos en
> 279 178; identidad con la 0.8.0 salvo la versión. Verificación del agente
> raíz: cuatro mutaciones por muestra, todas cazadas; puerta completa (496
> pasadas, 0 falladas, 2 ignoradas); R0 con la beta, 1 y 8 hilos idéntico,
> `bcftools norm --check-ref e` sin errores y `bcftools consensus` igual al
> FASTA en las 100 copias; la configuración de referencia, 1 y 8 hilos
> idéntica. Banco con un hilo y la máquina libre (22/12/2026): R0 4,9 s y R1
> 84,8 s (4,8 y 80,8 en la 0.8.0), misma memoria y mismos bytes de salida:
> sin regresión. **Entrega 16 cerrada.**

### 4.4. Pasos de la entrega 17

- ✅ E17.1. Revisión adversarial de cierre del programa entero, con Fable 5.2
  en esfuerzo alto, por áreas y de dos en dos como la del 15/11/2026:
  variantes pequeñas y microsatélites; estructurales, verdad y chain;
  lecturas; orquestación, configuración, lotes y guía. Cada revisor sobre
  una copia extraída con `git archive` y su propio directorio de
  compilación.
  - Resultado (22/12/2026): ningún grave, dos medios y once menores, más
    seis observaciones. Medio del área de variantes pequeñas: con
    genotipos por copia (formas 2 y 3), una inserción delante de una
    tirada de bases iguales que sigue en el tracto retiraba un tracto que
    ningún cambio toca, y con frecuencias no. Medio del área de
    orquestación: un lote cortado mientras borraba los escenarios
    obsoletos podía dejar uno a medio borrar que `batch.tsv` seguía dando
    por terminado. El menor que rozaba lo medio, en estructurales: un
    microsatélite entero cuyo ancla o tracto toca la huella o el origen
    de un estructural de su copia no tartamudea en esa copia.
  - Decisiones del responsable (22/12/2026): la inserción en la frontera,
    corregida en el código; el tartamudeo junto a un estructural, solo
    texto (límite aceptado en F1-EST-05, la guía y `TO_DO.md`).
- ✅ E17.2. Correcciones por un implementador Opus, con la regla de corte.
  - La inserción en la frontera de un tracto no decide: deciden los demás
    cambios del locus (F1-SSR-05). El arreglo que proponía el revisor
    (medir todo alineado a la izquierda) se descartó porque hacía abortar
    al programa con un registro de la forma 2 sin normalizar y separaba
    las formas en otro caso; búsqueda diferencial de 120 000 escenarios en
    las tres formas sin ninguna caída. Los escenarios obsoletos de un lote
    se apartan a `.work` con un renombrado antes de borrarlos (F1-LOT-03).
    Mensaje del tracto con más de 256 alelos que dice cuántos vienen de
    los sitios absorbidos; aserciones nuevas del `CN` con `*` y de la
    pareja sustituida que no salta; comentarios y textos de los menores;
    casos límite 74, 155 y 156.
  - Verificación del agente raíz: cuatro mutaciones por muestra, todas
    cazadas (sin la excepción de la frontera; la frontera una base más
    allá; el borrado en su sitio; la sustituida que salta); puerta
    completa (502 pasadas, 0 falladas, 2 ignoradas); la configuración de
    referencia sin estructurales simbólicos, 1 y 8 hilos idéntica,
    `bcftools norm --check-ref e` sin errores y `bcftools consensus` igual
    al FASTA en las 14 copias. Sin segunda revisión (regla de corte).
- ✅ E17.3. Filas del banco de R0, R1 y R2 con 1 y 8 hilos, comparadas con las
  últimas; la guía (sección 6) con las cifras nuevas; `TO_DO.md` repasado;
  versión 1.0.0; la especificación marcada como cerrada para la versión 1.
  - Banco (22/12/2026, tarde, sin otro trabajo): R0 5,7 s y 2,6 s; R1
    98,3 s y 39,9 s; R2 2,4 s y 2,1 s (1 y 8 hilos); misma memoria y
    mismos bytes de salida que las filas anteriores. R0 y R1 con un hilo
    pasan más de un 15 % de los de la mañana (4,9 y 84,8 s con la 0.9.0) y
    con 8 hilos casi el doble de los del 15/11: medido el binario de la
    0.9.0 a la vez (el mismo de la mañana, huella 5cd0091ab251), tarda lo
    mismo que el de la 1.0.0 (R0 con un hilo, 4,9–6,0 s frente a 6,1–6,8
    s; con 8, 2,1 frente a 2,0; R1 con un hilo, 106 frente a 97 s): es la
    máquina, no el código. La guía da rangos y lo dice.
  - Versión 1.0.0; la huella del índice de la verdad del escenario de
    duplicaciones rehecha (solo cambia por la versión); la guía (versión y
    errores frecuentes) y la especificación (cerrada para la versión 1.0)
    al día; `TO_DO.md` sin deuda abierta.
- E17.4. Con autorización: commit, `main` llevada a él, etiqueta `v1.0.0`,
  subida y comprobación de la integración continua.

## 5. Criterio de terminado de la versión 1.0

La 1.0 está terminada cuando:

1. `TO_DO.md` no tiene nada en «Deuda abierta»: cada asunto está arreglado o
   en «Aceptado, no se corrige» con su motivo;
2. la petición pendiente del estudio (F no uniforme) está atendida y las
   anotadas sin pedir tienen su destino escrito;
3. la revisión de cierre no deja ningún hallazgo medio o grave sin corregir;
4. la puerta completa pasa sobre el commit de la 1.0, y las filas del banco
   no suben más de un 20 % sobre las anteriores sin explicación;
5. `main` y la etiqueta `v1.0.0` están subidas y la integración continua en
   verde.

Lo que aparezca después va a la versión 2 o a `TO_DO.md`; no reabre la 1.0.

## 6. Riesgos

- **Error silencioso con lo suministrado** (E15.2). Lo protegen la puerta
  externa (`bcftools consensus` frente a los haplotipos), la condición de
  detención y la identidad de bytes sin lo suministrado.
- **Una guía que promete más de lo que el código cumple** (E15.5). Cada
  cifra nueva se mide en la entrega; las frases que solo describen, las
  relee el revisor contra el código.
- **La beta, mal parametrizada o no reproducible** (E16). La prueba
  estadística, la identidad de bytes con la uniforme y la reproducibilidad
  con distinto número de hilos.
