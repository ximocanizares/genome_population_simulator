# Casos límite que debe superar la función 1

- **Fecha:** 7 de noviembre de 2026; corregida el 9 de noviembre tras la
  revisión adversarial; ampliada el 14 de noviembre con los casos 102 a 105
  y 111 (entrega 9), y con los 114 a 117 tras su revisión; ampliada el
  mismo día con los 112, 113 y 118 a 123 (paso E10.0 de la entrega 10,
  aprobado por el responsable el 14/11/2026).
- **Qué es:** las lecciones del programa viejo que el código nuevo no puede
  perder. Cada caso se convierte en una prueba en la entrega indicada, y la
  prueba se verifica **fallando** contra la variante defectuosa (CLAUDE.md,
  «el defecto recurrente número uno»).
- **Cómo se obtuvo:** recorriendo el registro de deudas, los planes, las
  revisiones y las decisiones archivados. Se han descartado los casos que solo
  afectan a contratos que desaparecen (manifiestos, huellas, identidades,
  configuración efectiva, fundadores con LD, Marimo).
- **Fuentes**, todas en `design/archivo/`, con línea aproximada: **D** =
  `registro-deudas-tecnicas-0.1.md`; **T** = `decisiones-tecnicas-0.1.md`;
  **E** = `especificaciones-0.1.md`; **I** =
  `plan-implementacion-indels-poblacionales-0.1.md`; **M** =
  `plan-implementacion-deteccion-microsatelites-0.1.md`; **A** =
  `plan-implementacion-microsatelites-azar-0.1.md`; **P** =
  `plan-implementacion-repeticiones-pcr-0.1.md`.

## Referencia, SNP e *indels* (pruebas en la entrega 1, salvo donde se diga)

| # | Caso | Fuente |
|---|---|---|
| 1 | FASTA con minúsculas, N, fin de línea CRLF y líneas de ancho desigual: se lee igual que el limpio, la N se conserva | E:1871 (REQ-REF-14); D:3558 (DT-027) |
| 2 | **Última base de una secuencia**: ningún *indel* generado la usa como ancla ni la toca, tampoco una inserción (DTC-106 solo lo decía de la deleción) | E:2351 (REQ-IND-40/41); I:1891 (decisión menor 5) |
| 3 | Ancla de *indel* generado sin ninguna longitud de deleción válida (se quedaría sin base detrás, borraría una N o no quedaría alineada): el *indel* es una inserción. (La regla vieja «lo que no cabe queda como SNP» era de la vía de fundadores, fuera de la función 1.) | T:3283 (DTC-106); `src/population_snvs.rs:4564,4610` de la etiqueta |
| 4 | **Normalización a la izquierda**: deleción alineada si su ancla difiere de la última base borrada; una fila suministrada sin normalizar se rechaza mostrando su forma normal | E:2463 (REQ-IND-60); I:519 |
| 5 | Generar *indels* ya normalizados (longitud condicionada a `ref[a] ≠ ref[a+k]`; si ninguna sirve, inserción) | I:626 (DTC-106) |
| 6 | SNV en una base borrada, o en el ancla, de una deleción de la misma copia: forman un locus compuesto y la copia lleva un solo alelo | I:440; T:3114 (DTC-105) |
| 7 | Agrupación en locus compuesto: filas solo adyacentes quedan separadas; A-B-C se une aunque A y C no se toquen (transitividad) | E:2495; I:1334 |
| 8 | Suma de frecuencias de un locus compuesto mayor que 1 al solaparse sitios generados: reparto «por el resto» | I:652 (DP-IND-08) |
| 9 | Cota del locus compuesto: más de 255 alelos alternativos se rechaza antes de sortear (el tope de genotipos del programa viejo se quitó el 9/11/2026: cada copia se sortea por separado y nada recorre los genotipos posibles) | E:2678 (REQ-IND-71); T:3152 |
| 10 | Cambios de base aplicados fuera de orden de posición en la misma copia (abortaba la ejecución) | D:2624 (DT-018) |
| 11 | **(E4)** Una inserción de 60 pb o una deleción de 80 escritas a mano pasaban como *indel* pequeño: la frontera es 49/50 | D:5813 (DT-065) |
| 12 | **(E4)** Coordenadas de cambios escritos a mano tras una inserción previa: deben juzgarse sobre la secuencia resultante | P:781 (S-32) |
| 13 | N en el alelo de referencia: nunca un SNP con `REF=N`; un ancla de *indel* necesita base concreta. **Excepción decidida por el responsable el 15/11/2026** (caso 129): al leer genotipos (forma 2), una N en la primera base de `REF` que todos los `ALT` conservan, como la que escribe la verdad al alinear un *indel* hasta una N | E:5265 (REQ-VER-47); E:2452 |

## VCF de verdad (pruebas en la entrega 1, salvo la 19)

| # | Caso | Fuente |
|---|---|---|
| 14 | **VCF en sitios borrados**: el VCF daba `0` a una copia cuyo sitio había borrado su deleción; se funden en un registro las variantes que se solapan entre copias, sin alelo `*` | E:4301 (REQ-REC-26); T:141 (DTC-064); revisión adversarial del 30/09/2026 (no archivada) |
| 15 | **Deleciones que se pisan** entre copias distintas: fusión transitiva (A pisa B, B pisa C → un registro); lo solo adyacente no se funde | T:141 (DTC-064); E:5253 (REQ-VER-45) |
| 16 | El registro fundido se normaliza entero y puede pisar a un vecino: se repite hasta que ninguno pise a otro | T:141 |
| 17 | Una inserción salía dos veces al anclar un *indel* vecino (la ventana ganaba una base) | T:141 (nota del 02/10/2026) |
| 18 | **Inserción justo antes del ancla de una deleción** (o de cualquier sitio) en la misma copia (`399 G>GCCA` y `400 TACGGA>T`, dos sitios adyacentes de la matriz): el programa viejo los publicaba fundidos en `400 TACGGA>CCAT`, y así salieron hasta la versión 0.5.3 (conducta vieja ratificada por el responsable el 9/11/2026). **Desde la 0.6.0** (*decidido por el responsable el 04/12/2026*, PE-2 (b) del planteamiento de las peticiones del estudio de evaluación) salen en **dos registros**, `399 G>GCCA` y `400 TACGGA>T`, como cualquier par solo adyacente (F1-VER-02). Motivo: fundidos, `bcftools norm -a -m-` los atomiza mal (`100 G>GCC` y `101 T>TA` en una copia salían en `101 T>CCT,CCTA,TA` con `1|0` y `2|3`, y atomizado daba en la 101 un `T>C` que ninguna copia lleva y tres alelos alternativos en un diploide); separados, la atomización no los cambia. Lo que era la **excepción con microsatélite** (aceptada el 9/11/2026: una inserción pegada antes del ancla de un registro de microsatélite sale en dos registros contiguos; `bcftools consensus` reconstruye bien cada copia) es ahora la norma. Si al normalizarlos se pisan, se funden por el solape (caso 16). **Excepción** (*decidida por el responsable el 05/12/2026*): siguen en un registro cuando el registro del cambio de la derecha acaba fundido con un registro de microsatélite, y así hacia atrás; es el caso 117, donde separados darían en una copia dos registros contiguos que se anulan (contra los casos 19 y 117), y el registro de microsatélite no se normaliza ni lo atomiza bien `bcftools norm -a` de todos modos. **Regla de los registros que se anulan** (*decidida por el responsable el 05/12/2026*, tras la revisión adversarial de la entrega 13; *ampliada el mismo día*, opción A′): se funden dos registros contiguos, el segundo empezando en la base siguiente al final del grupo del primero (los dos grupos antes de normalizar), solo cuando alguna copia que lleva alelo en los dos queda, en el fundido, como la referencia, **sea el primero una inserción o no**; vale también si el segundo es de microsatélite. La copia queda como copia nula (casos 19, 102 y 117). Motivo: separados, la copia llevaría dos alelos que se anulan; con lo suministrado la 0.5.3 los fundía (los genotipos `11 A>ATG` y `12 TGT>T,TGA`, o los cambios `11 A>ATG`, `12 TGTG>T` y `12 T>TG` de una copia), y delante de un registro de microsatélite ya los separaba con lo generado y lo privado (la inserción `7 A>AT` y el alelo con una T menos del tracto de la 8). Motivo de la ampliación: al principio la regla exigía que el primero acabara en una inserción anclada en su última base y dejaba la **anulación al revés**, una deleción y la inserción que la deshace en el registro siguiente (caso `sup3-1995` del estudio: una copia lleva `28 ATC>A` y `31 T>TCT`, y otra un SNP en la 31 que impide alinear la inserción), que la 0.5.3 escondía en registros compuestos defectuosos (la deleción, fundida con otro cambio de la copia, en un alelo que con el registro siguiente daba un solo SNP). Un registro pendiente no se escribe mientras pueda llegar un grupo que empiece donde acaba el suyo. El caso del informe (`100 G>GCC` y `101 T>TA`) sigue en dos registros. **Guarda** (*decidida por el responsable el 05/12/2026*, opción 1): no se funden si el registro fundido pisaría la huella de un estructural de una copia que lleva alelo en él, porque el envoltorio de F1-EST-06 no une la inserción con el microsatélite pegado detrás (el estructural no anula la inserción y la escritura se detendría con «defecto interno») y cambiarlo cambiaría los haplotipos. Deuda: grupos no contiguos, tres o más registros que se anulan sin que lo hagan dos contiguos y el rincón de la guarda (`TO_DO.md`). El envoltorio de un estructural sigue uniendo esos dos loci siempre (F1-EST-06), para que lo anulado no cambie | D:5850 (DT-066) |
| 19 | **(E4 y E7)** Efecto neto nulo: inserción y deleción de la misma copia que se anulan (solo con cambios a mano o privados); la copia es la referencia y no lleva alelo alternativo | E:5141 (REQ-VER-25); D:2835 (DT-021) |
| 20 | Alelos de haplotipos distintos en un mismo registro multialélico: `GT` conserva fase y dosis | E:4311 (REQ-REC-28); D:2702 (DT-019) |
| 21 | Orden canónico de alelos con una inserción y una deleción en la misma ancla | T:3114; I:1552 |

## Microsatélites (pruebas en la entrega 2)

| # | Caso | Fuente |
|---|---|---|
| 22 | Tracto pegado a una N o al principio de la secuencia: sin base de anclaje; `bcftools norm` ancla en la N sin quejarse, así que la puerta externa no lo ve | M:527 (DP-SSR-08); M:3980 |
| 22b | **N dentro de una repetición** (`(CA)×9 C N (CA)×9`, en un FASTA propio): salía un solo microsatélite con la N en `REF` y en cada `ALT`, y la verdad no se podía releer como genotipos. Desde el 13/11/2026 la N corta la repetición y cada lado se juzga por su cuenta (decisión del responsable) | Revisión de cierre, hallazgo M1 |
| 23 | **Indel que toca un microsatélite**: alinear a la izquierda saca el *indel* del tracto (`G(CA)12T`: quitar una `CA` da `11 GCA>G`); «tocar» se define por bases, no por posición | I:836 (DP-IND-15); E:2601 (REQ-IND-70) |
| 24 | Deleción anclada en la última base de un tracto: no lo toca, pero se rechazaba el escenario entero | I:1551 |
| 25 | Deleción que borra el tracto entero: abortaba con un tracto vacío; ahora «no cabe» | I:1774; T:3254 |
| 26 | **SNV dentro de un tracto**: se absorbe como alelo del microsatélite; antes retiraba el tracto (con 1000 SNV, casi seguro alguno) | E:2601; M:597 |
| 27 | Inserción absorbida en el borde (`800 G>GT` junto a `(CA)10`): `RUC=10.5; RB=21` | T:3270 (DTC-105) |
| 28 | Alelo de la matriz idéntico a uno del deslizamiento: manda la matriz; si el abanico queda vacío, completa el alelo de referencia | E:1205 (REQ-IND-66) |
| 29 | **Dos microsatélites pegados** con ancla compartida: si una copia cambia el izquierdo, salen en un registro que no se sabía anotar | D:5876 (DT-067) |
| 30 | Microsatélites que comparten una base de frontera (`(CA)10 A12`): se perdía uno; se recorta y se vuelve a juzgar | D:5639 (DT-061 a); M:427 |
| 31 | Tramo corto entre dos tiras largas e interrupción que desplaza la fase. **Desde la entrega 2b** (detector de `pvc`) ya no es un límite: un tramo corto de otro motivo dentro de una repetición se absorbe si el conjunto llega a la pureza 0,8 (`(AT)×4 A (CA)×2 (TA)×4 T` es un `AT`); si no, salen las tiras por separado; una sustitución queda dentro del tracto; una inserción desplaza la fase, baja la pureza en fase fija y el tramo deja de ser microsatélite, como en el llamador de `pvc` | D:5700 (DT-061 b) |
| 32 | Fase del motivo al inicio (`A6 (GA)10 C` salía con motivo `AG` desde la A) | M:3034; M:398 |
| 33 | Tractos plantados que se funden con un vecino o caen junto a una N del relleno | A:427; A:491; T:3649 (DTC-108) |
| 34 | El tracto plantado debe estar en la referencia antes de detectar (salía relleno al azar con pureza 0,27) | D:2319 (DT-013); D:2526 (DT-016) |
| 35 | Borde del deslizamiento (una unidad o el tope): el linaje se detiene, no rebota; la prueba exige un sesgo intermedio | T:2225 (DTC-094); E:1224 |
| 36 | F en microsatélites: con F = 0,8, Ho/He salía 1,015 en vez de 0,20 | D:5451 (DT-058); T:2686 |
| 37 | Poisson con candidato fuera de dominio: se repite, no es error | D:2158 (DT-010) |
| 38 | El azar de un locus no depende de los demás: añadir uno antes no cambia el resto | T:2376 (DTC-096) |
| 38b | **Registro de microsatélite con ancla y tracto entero**: `bcftools norm` 1.24 lo recorta (`3 GCACACACACACACACA>GCACACACACACACA,GCACACACACACACACACA` sale `3 GCA>G,GCACA`, reproducido el 09/11/2026); el productor no debe recortarlo y la puerta usa la comprobación sustituta (lo acepta, lo recorta, no cambia ningún alelo) | T:141 (DTC-064, excepción y nota del 04/11/2026); `tests/repeat_vcf_projection.rs:1026` de la etiqueta |

## Lecturas, tartamudeo y PCR

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 39 | Lecturas que cruzan la junta de una deleción o leen bases insertadas: la prueba debe ver al menos una de cada | E1 | I:1618 |
| 40 | Secuencia más corta que el inserto mínimo: cobertura cero anotada, sin detener la ejecución | E1 | E:4858 (REQ-WGS-05) |
| 41 | N de la plantilla: sale `N` con calidad 0; el modelo de error no crea N | E1 | E:4700 (REQ-DAT-72/73) |
| 42 | Inserto truncado por rechazo cerca del mínimo: millones de sorteos por pareja; usar un método sin rechazo | E1 | D:1863 (DT-006) |
| 43 | Molécula con parte de un tracto; R1 y R2 ven las mismas unidades; pasos inviables excluidos sin gastar azar | E2 | E:4717 (REQ-DAT-75 a 79) |
| 44 | La tasa usa la tirada ininterrumpida más larga y no se extrapola fuera de lo medido | E2 | T:179 (DTC-093) |
| 45 | Orden entre el paso heredado de la PCR y la decisión de base: no conmutan en tractos cortos | E3 | D:1984 (DT-008) |
| 46 | Multiplicador de homopolímeros con PCR entre 1 y 37; con 1 no se gasta azar | E3 | D:2090 (DT-009); T:2610 |
| 47 | PCR sin ningún microsatélite (todos retirados): no debe fallar | E3 | M:1514 |
| 48 | Quimera: cada tracto se busca en el tramo que lo contiene | E7b | D:5560 (DT-060) |
| 48b | Referencia corta (1200 pb o menos) con muchas quimeras: abortaba como defecto interno por falta de segundo origen | E7b | D:3804 (DT-031) |
| 48c | Variantes privadas frente a sitios de la matriz y tractos: la relación quedó sin decidir en la especificación vieja (allí eran excluyentes con la matriz) | E7 | E:2561 (REQ-IND-64) |

## Estructurales (pruebas en la entrega 6; deducidos, sin fuente archivada)

| # | Caso |
|---|---|
| 49 | Deleción o inversión que toca el borde de la secuencia: se rechaza (E:2355, REQ-IND-41/42) |
| 50 | Frontera de 1000 pb entre alelo explícito y simbólico; `END` nunca pasa de la longitud |
| 51 | Estructural que pisa un SNP o un microsatélite en la misma copia (decisión abierta DA-2 de la especificación) |
| 52 | Inversión que contiene un microsatélite: el motivo sale invertido y complementado |
| 53 | Duplicación en tándem que copia un sitio polimórfico: dosis y tope de copias |
| 54 | Dos estructurales de copias distintas que se solapan |

## Duplicaciones divergentes, dispersas e invertidas (pruebas en la entrega 6b; deducidos)

| # | Caso |
|---|---|
| 55 | Duplicación dispersa a otra secuencia, con un SNP de su copia dentro del origen (se copia) y otro en la última base del origen (se anula) |
| 56 | Duplicación en tándem invertida con tres copias: las dos añadidas invertidas; el SNP de su copia en la primera base del cuerpo se anula y el de la última se copia |
| 57 | Dispersa invertida tras un SNP de su copia en el ancla (dos registros en la misma posición, el pequeño primero) |
| 58 | La divergencia cae en la última base insertada: el registro sigue normalizado |
| 59 | Duplicación simbólica con divergencia: solo la recoge el FASTA de haplotipos; `scenario.json` la cuenta |
| 60 | Tracto de microsatélite de una repetición añadida con un cambio dentro: no tartamudea |
| 61 | Tracto de una duplicación invertida: tartamudea con el motivo complementado |
| 62 | Origen de una dispersa que pasa del final de su secuencia, destino dentro del origen, origen que pisa otro estructural de la copia |
| 63 | Duplicación en tándem invertida y simbólica con el ancla igual a la última base del cuerpo: `bcftools norm` alinea el `<DUP:TANDEM>` (hallado al implementar la entrega 6b) |
| 64 | Inserción pequeña de la copia anclada justo antes del origen de una dispersa invertida: no se copia (si se copiara, lo insertado podría acabar en una base igual al ancla; hallado al revisar la entrega 6b) |
| 65 | `*` o 0 en el registro de un estructural según la deleción pequeña de otra copia: se decide con el registro escrito (fundido, recortado o desde un sitio sin normalizar de la forma 2), no con el sitio de la matriz; en una tirada, solo cuenta lo que se borra con seguridad (hallazgo grave de la revisión de la entrega 6b; venía de la entrega 6) |

## Variantes privadas y endogamia por individuo (pruebas en la entrega 7; del planteamiento)

Numerados en la sección 5 de `design/planteamiento-entrega-7-0.1.md`. El 48c
está arriba, con los del programa viejo. Los del ruido técnico (85 a 95) son
de las entregas 7b y 7c.

| # | Caso |
|---|---|
| 66 | Una privada lleva exactamente una copia: en el VCF, su registro tiene un solo alelo alterno en una sola columna (sin portadores extra) |
| 67 | Una privada bajo una deleción estructural de **su** copia se anula y se cuenta; bajo la de **otra** copia, su registro sale y la copia que perdió la base lleva `*` |
| 68 | Una privada dentro del cuerpo de una duplicación de su copia se copia con él; en la última base del cuerpo (o la primera, si es invertida), se anula |
| 69 | Dos privadas de copias distintas que comparten bases: un solo registro multialélico con la fase de cada copia |
| 70 | Dos privadas de la misma copia nunca comparten bases, de modo que el efecto neto nulo (caso 19) no puede darse con privadas; en una referencia diminuta, las que no caben se cuentan |
| 71 | Una inserción privada anclada justo antes del ancla de un sitio compartido de la misma copia sale en su propio registro, y el del sitio compartido no cambia (caso 18, desde la versión 0.6.0). Vale también en la dirección contraria: una inserción compartida anclada justo antes de una privada de su copia. Hasta la 0.5.3 salían fundidas, y el registro compartido cambiaba de forma, no de contenido (hallazgo menor de la revisión de la entrega 7) |
| 72 | Las reglas de los *indels* generados valen para las privadas: la última base de una secuencia y una N nunca son ancla, una deleción nunca borra una N ni alcanza un tracto, y sin longitud posible el *indel* es inserción |
| 73 | Un locus de privadas con más de 255 alelos alternativos se rechaza con un mensaje, antes de escribir nada |
| 74 | Añadir un individuo no cambia ninguna privada de los demás ni ningún alelo compartido, **salvo en los microsatélites que deslizan**: su abanico tiene tantos linajes como copias el escenario (F1-SSR-03), así que añadir un individuo cambia los alelos de los demás en esos loci (revisión de cierre de la 1.0, menor m2 del área A1: con un plantado `CA` y `mean_steps = 2`, 49 de 59 registros de microsatélite cambian; ningún otro); activar las privadas no cambia ningún alelo compartido ni estructural. Hasta la versión 0.5.3, salvo la forma del registro cuando una privada se fundía con uno compartido por la regla del caso 18 (caso 71), que no cambiaba ningún alelo; desde la 0.6.0 esa regla ya no existe. Una privada pegada al ancla de un estructural no le quita a su copia el SNP del ancla (hallazgo medio de la revisión de la entrega 7: el envoltorio unía todo lo adyacente; ya ocurría en la entrega 6 con lo suministrado) |
| 75 | Ploidía 1 y 3: las privadas valen en cualquier ploidía; F por individuo y tramos de homocigosis se rechazan fuera de ploidía 2 |
| 76 | Escenario sin ninguna privada colocable: termina, con 0 colocadas |
| 77 | F por individuo igual a 0 y ausente dan los mismos bytes; F = 1, todos los loci sorteados homocigotos |
| 78 | F sorteada de un rango: cada individuo usa la suya y su heterocigosis sigue la de Hardy-Weinberg con esa F |
| 79 | Tramos de un individuo que se solapan se funden; la fracción se calcula sobre la unión y no pasa de 1 |
| 80 | Un tramo sobre un locus o un microsatélite a medias: ese locus queda como salió del sorteo; los que quedan enteros dentro tienen la copia 2 igual a la 1 |
| 81 | Un tramo sobre lo fijado por la persona no lo toca |
| 82 | Un tramo con un estructural de la copia 2 dentro: verdad y haplotipo coinciden, y los alelos anulados se cuentan |
| 83 | Tramo en el borde de una secuencia o secuencia más corta que `min_length`: no falla; lo que no cabe se cuenta |
| 84 | Activar los tramos no cambia los loci de fuera (se sortea y luego se sobrescribe) |

## Quimeras (pruebas en la entrega 7b; del planteamiento)

Numerados en la sección 5.4 de `design/planteamiento-entrega-7-0.1.md`. Los
48 y 48b están arriba, con los del programa viejo.

| # | Caso |
|---|---|
| 85 | Quimera con PCR: todos los duplicados de una familia quimérica llevan el mismo inserto compuesto y el mismo campo de segundo trozo |
| 86 | Sin errores de secuenciación, cada pareja quimérica es el prefijo de su primer origen más el trozo de su segundo origen, reconstruido desde el FASTA de haplotipos y el nombre |
| 87 | Tasa de quimeras 1: todas las moléculas son quimeras (salvo las que no tienen sitio, contadas); tasa 0: bytes idénticos a los de sin quimeras y ningún azar gastado |
| 88 | El segundo trozo sale de otra copia y de otra secuencia, y nunca solapa ni toca el primero en la misma copia |
| 89 | Una copia con una deleción grande: el segundo trozo no se elige dentro de lo borrado ni lee fuera de la copia |

## Salto de índice y contaminación (pruebas en la entrega 7c; del planteamiento)

Numerados en la sección 5.4 de `design/planteamiento-entrega-7-0.1.md`.

| # | Caso |
|---|---|
| 90 | Salto de índice con un solo individuo: error de configuración; con tasa 1, ninguna pareja se queda en su fichero y no hay cadenas (ninguna salta dos veces) |
| 91 | La suma de parejas de todos los ficheros con salto es la de sin salto; una pareja saltada conserva el nombre de su donante |
| 92 | Salto de índice con PCR: los duplicados de una familia pueden acabar en ficheros distintos y el campo de familia no cambia |
| 93 | Contaminación con un individuo único en su población (sin donante indicado; con él, caso 138): error de configuración claro; con fracción 1, todas las parejas del receptor son de otros |
| 94 | Bytes idénticos de salto y contaminación con 1 y con 8 hilos y entre `gps run` y `gps batch` |
| 95 | Quimera y salto juntos: una pareja quimérica que salta lleva en el nombre sus dos orígenes |

## Calidades variables (pruebas en la entrega 8b; deducidos)

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 96 | Una curva cuyo error queda fuera del alcance de los niveles (calidad 2 o menos, 41 o más): la corrección del error medio se queda en un extremo, sin pánico ni bucle | E8b | F1-LEC-02 |
| 97 | Con las dos desviaciones en 0, la salida es la de antes de E8b byte a byte: sin niveles, sin corrección, sin azar y sin claves nuevas | E8b | F1-LEC-02 |
| 98 | Con `quality_base_sd = 0` y `quality_read_sd > 0`, el desplazamiento de la base es de dos valores y el error medio sigue siendo el de la curva | E8b | F1-LEC-02 |
| 99 | La base que sustituye un error sale por igual entre las otras tres, con las calidades variables (de la misma palabra que decide el error) y con la curva fija (*añadido en la revisión de cierre, 13/11/2026*) | Cierre | F1-LEC-02, punto 9 |

## Tamaño del escenario (pruebas en la revisión de cierre; decisiones del responsable del 13/11/2026)

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 100 | Una referencia de más de 10 Mb (sumadas sus secuencias) o más de 1000 individuos (sumadas las poblaciones) avisan en `stderr` con el valor y el umbral y se simula igual, sin cambiar ningún fichero; exactamente en el umbral (R2) no hay aviso; en el lote, el aviso sale por el `stderr` del lote con el id del escenario, una vez, sin hacer fallar la fila ni repetirse al reanudar | Cierre | F1-REF-01; F1-IND-01 |
| 101 | El inserto máximo de las lecturas es 1000 pb, el límite de la tecnología que simula el perfil: 1000 se acepta y 1001 se rechaza con un error de configuración | Cierre | F1-LEC-01 |

## Deuda y verdad (pruebas en la entrega 9; del planteamiento de los pendientes)

Numerados en `design/planteamiento-pendientes-funcion-1-0.1.md` (secciones
2.1, 2.2, 2.3, 2.5 y 2.10), con las decisiones del responsable del
14/11/2026. Los números 106 a 110 son de la entrega 11 (donante indicado
y lista de tramos de homocigosis, más abajo) y el 112 y el 113 de la 10
(tartamudeo lectura a lectura).

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 102 | Dos registros de la forma 2 de una copia en loci distintos que juntos dan la referencia (`11 A>ATG` y `13 GTG>G` sobre `…ATGTG…`): la copia no lleva alelo, `alternate_alleles_per_copy` no le cuenta esos loci y cuenta una vez en `counts.supplied.net_null_copies`. Vale tanto si el registro fundido se descarta (ninguna copia lleva nada en él) como si se escribe porque otra copia lleva algo en él | E9 | F1-VER-07; caso 19; planteamiento 2.1 (PP-1) |
| 103 | Identificadores largos: con identificadores calculados para que el nombre de lectura más largo posible mida 254 caracteres, se escribe; con 255, error que nombra al individuo, sin salida. Con y sin quimeras (con PCR y quimeras, el nombre más largo) | E9 | F1-LEC-03; planteamiento 2.2 (PP-3) |
| 104 | `--threads` y `--jobs` de 1024 se aceptan y de 1025 dan error de argumentos sin crear nada; el aviso por volumen de lecturas sale por encima de 3·10^10 bases estimadas y no exactamente en el umbral, sin cambiar ningún fichero | E9 | F1-LOT-06; F1-LEC-01; planteamiento 2.3 (PP-4) |
| 105 | Dos cambios sin normalizar de una copia en loci distintos cuya combinación se alinea a la izquierda de los dos, con un registro de otra copia delante: la verdad se escribe (antes, «defecto interno») y pasa la puerta externa. Las dos reproducciones: referencia `GACCTG…`, otra copia con `1 G>T` y la copia con `2 A>C` y `3 CC>C` (juntas, `1 GA>G`); referencia `CAATTG…`, otra copia con `2 A>G` y la copia con `4 T>A` y `5 T>TT` (juntas, una `A` más en la tirada, `1 C>CA`; los dos cambios solo son adyacentes una vez alineados) | E9 | F1-SNV-07; F1-SNV-09; F1-VER-02; planteamiento 2.5 (PP-2) |
| 114 | **(Revisión de la entrega 9)** Un cambio suministrado cuyo tramo en bruto empieza a la izquierda de su registro normalizado, fundido con un microsatélite que no se normaliza: el genotipo de la forma 2 `24 TCT>TCC` (su `REF` entra en el tracto `(TC)n`, su cambio está en su última base) entre `(TC)n` y `(TA)n` que deslizan; o el locus compuesto de la forma 3 `8 CCGGG>C` y `7 TC>T` entre `(AT)n` y `(GA)n` (semillas 2, 4 y 5). El fundido empezaba en el inicio en bruto y pisaba el registro ya escrito del primer microsatélite («defecto interno», también en 0.3.0); ahora sale un solo registro que pasa la puerta externa | E9 | F1-SNV-07; F1-VER-02; hallazgo medio de la revisión de la entrega 9 |
| 115 | **(Revisión de la entrega 9; decidido el 14/11/2026)** Cambios **normalizados** de la forma 3 que se combinan sin normalizar: `S2` lleva `10 G>GGC` y `10 GGGC>G` (una inserción y una deleción en la misma ancla, que dan la deleción de una `G` de la tirada) y `5 A>G`, que alarga la tirada; juntos son `4 GA>G`, sobre el `4 G>A` de `S1` ya escrito («defecto interno», también en 0.3.0). La forma 3 se retiene como la 2: la verdad se escribe y pasa la puerta externa | E9 | F1-SNV-07; búsqueda larga de la revisión |
| 116 | **(Revisión de la entrega 9; decidido el 14/11/2026)** Cambios suministrados de una copia que se anulan dentro de un microsatélite que los absorbe (`8 A>ACA` y `16 ACA>A` en `(CA)n`): la copia lleva el alelo 0 del microsatélite y cuenta una vez en `counts.supplied.net_null_copies` (antes, 0), no en los microsatélites; sin `[microsatellites]` sale lo mismo | E9 | F1-VER-07 |
| 117 | **(Revisión de la entrega 9; decidido el 14/11/2026)** Sin nada suministrado, un alelo de microsatélite y variantes generadas o privadas pegadas a su tracto que juntas dan la referencia en el registro fundido: se restan sus loci de `alternate_alleles_per_copy` y la copia cuenta en `counts.microsatellites.net_null_copies`, que sale siempre con `[microsatellites]`. *Desde la versión 0.6.0* el registro fundido lo dan la excepción del caso 18 (la inserción justo antes del ancla se funde con el sitio del ancla porque este acaba en el registro del microsatélite) y la regla de los registros que se anulan (las dos, decididas el 05/12/2026; la regla, ampliada el mismo día a los registros que no empiezan por una inserción): sin las dos saldrían dos registros que se anulan en la copia. Por otro camino, una inserción justo delante del ancla del propio registro de microsatélite sin cambio de la copia en el ancla (hallazgo M-2 de la revisión de la entrega 13, con lo generado, lo privado y lo suministrado), la 0.5.3 daba dos registros que se anulan; desde la regla, uno, y la copia cuenta aquí, salvo si el registro fundido pisaría la huella de un estructural de una copia que lleva alelo en él (la guarda de la regla, caso 18) | E9 | F1-VER-07; búsqueda del revisor (1 de cada 15 000 escenarios) |
| 111 | Una duplicación simbólica invertida sin divergencia (en tándem y dispersa) lleva la marca `INVDUP`, y su hueco en el haplotipo es el complementario inverso del cuerpo (o del origen) de su copia; una no invertida no la lleva; la cabecera declara `INVDUP` solo si hay alguna. Una invertida y una no invertida de copias distintas que por lo demás serían el mismo registro salen en dos | E9 | F1-EST-08; planteamiento 2.10 (PP-9) |

## Verdad lectura a lectura (pruebas en la entrega 10; del planteamiento de los pendientes)

Numerados en `design/planteamiento-pendientes-funcion-1-0.1.md`
(secciones 2.12 y 2.14), con las decisiones del responsable del
14/11/2026 (PP-11 y PP-15). El 112 y el 113 son los del planteamiento,
precisados al especificar (F1-LEC-11); del 118 en adelante, los del fichero
chain (F1-VER-09).

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 112 | **Recuentos del TSV de tartamudeo.** En el TSV de cada individuo, las filas con `steps` distinto de 0 son su `stutter_events` y, con PCR, las filas con `clonal_steps` distinto de 0 son su `clonal_net_steps_written`. Con PCR, quimeras, salto de índice y contaminación a la vez: una pareja que salta, que se copia a otro individuo o que la contaminación sustituye tiene sus filas una sola vez, en el TSV del individuo de su nombre. *Corregido al especificar:* el planteamiento hablaba de «la suma de los pasos»; las dos claves cuentan sucesos, no unidades | E10 | F1-LEC-11; F1-LEC-02, punto 10; planteamiento 2.12 (PP-11) |
| 113 | **Sin errores, cada lectura es su haplotipo con los pasos publicados.** Con `errors = false`, R1 y R2 son los extremos de la molécula que se rehace desde el FASTA de haplotipos, el nombre de la pareja y sus filas del TSV (en cada tracto, el paso clonal y después el sin PCR, cada uno en la tirada más larga del motivo dentro de la molécula tal como va quedando). Con moléculas que tienen dos tractos que tartamudean, con PCR, con un tracto dentro de una inversión y con quimeras. *Ampliado al especificar:* el planteamiento pedía solo las parejas sin quimera; las quiméricas también se rehacen, desde el nombre (F1-LEC-08), para que la prueba cubra el segundo trozo | E10 | F1-LEC-11; F1-LEC-04; F1-LEC-08; planteamiento 2.12 |
| 118 | **Juez de las cadenas con todas las clases de estructural.** Escenario con deleción, inserción, duplicación en tándem de tres copias, en tándem invertida, inversión, dispersa a otra secuencia y dispersa invertida, explícitas y simbólicas, con variantes pequeñas, microsatélites y un SNP de la copia en el ancla de un estructural: cada fichero cumple el formato, cada base de cada haplotipo está como mucho en un bloque, y cada haplotipo se rehace desde la referencia y sus cadenas con solo las diferencias que explica la verdad. Una copia sin cambios en una secuencia da una sola cadena de un solo bloque; una con solo SNP, también (los SNP no cortan bloques) | E10 | F1-VER-09; planteamiento 2.14 (PP-15) |
| 119 | **Hebra contraria.** Una inversión y una duplicación invertida dan cadenas `-` cuyas coordenadas de la referencia cuentan sobre la complementaria inversa (`qStart = qSize − fin`): la primera base del tramo invertido en el haplotipo es la complementaria de la última de su cuerpo en la referencia | E10 | F1-VER-09 |
| 120 | **Las copias de una duplicación apuntan al mismo origen.** Una en tándem de tres copias da dos cadenas añadidas y deja el cuerpo original en la principal, las tres sobre el mismo tramo de la referencia; una dispersa a otra secuencia, una cadena sobre su `ORIGIN` con el `qName` de esa secuencia, y si es invertida, con hebra `-`; un SNP de la copia dentro del cuerpo sale como la misma diferencia en cada copia | E10 | F1-VER-09; F1-EST-05; F1-EST-07 |
| 121 | **Alineamiento a la izquierda, como `bcftools norm`.** Un genotipo de la forma 2 sin normalizar dentro de una tirada (`4 AA>A` en `GAAAAT`: hueco en la segunda base), una inserción al final de una tira de 6 C (por debajo del umbral de la detección: una inserción corriente, no el alelo de un microsatélite; *corregido tras la revisión de la entrega 10*, con 8 C caía en un microsatélite), y microsatélites con unidades de menos y de más: el hueco de cada copia va donde `bcftools norm -m -any` pone su registro. **Compuestos** (*añadido tras la revisión de la entrega 10, hallazgo medio*): en `(AAG)×6 G×10`, una copia que lleva el `(AAG)` como la referencia y una `G` menos tiene el hueco en la última `G` del `(AAG)`, la base de anclaje del segundo tracto; el alelo de referencia de un microsatélite no frena el hueco. Un cambio anterior de la misma copia (un SNP justo antes de la tirada) sí lo frena | E10 | F1-VER-09; F1-VER-02 |
| 122 | **Activar las salidas no cambia nada más.** Sin `write_events` ni la clave del chain, ningún byte cambia (las pruebas de identidad pasan sin tocarlas). Con `write_events`, los FASTQ son idénticos byte a byte a los de sin ella; con el chain, todos los demás ficheros. Los dos ficheros nuevos son idénticos con 1 y con 8 hilos. Con `--no-reads` se escribe el chain y no hay TSV | E10 | F1-LEC-11; F1-VER-09; F1-LOT-05 |
| 123 | **Divergencia y bordes de una cadena.** En repeticiones añadidas con divergencia (también en una duplicación simbólica, cuya divergencia no expresa la verdad), los cambios de base quedan dentro de los bloques, lo insertado fuera de todo bloque y lo borrado como hueco en la referencia; una inserción de divergencia delante de la primera base de una repetición, o una deleción que se lleva su última, no dejan ninguna cadena que empiece o acabe en hueco | E10 | F1-VER-09; F1-EST-07; F1-EST-08 |

## Donante indicado y lista de tramos (pruebas en la entrega 11; del planteamiento de los pendientes)

Numerados en `design/planteamiento-pendientes-funcion-1-0.1.md` (secciones
2.6 y 2.9), con las decisiones del responsable del 14/11/2026 (PP-7 y
PP-8).

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 106 | **Donante indicado con fracción 1:** todas las parejas del fichero del receptor son de su donante, con el nombre del donante, y ninguna suya ni de los otros individuos de su población (que tiene tres o más); con una fracción menor, la fracción realizada queda cerca de la pedida aunque la población del donante tenga tres individuos o más (el donante no la divide entre ellos) | E11 | F1-LEC-10; planteamiento 2.6 (PP-7) |
| 107 | **Un donante que da más de 1:** la suma de las fracciones de sus receptores indicados (más, con contaminación al azar, lo que puede dar al azar) pasa de 1: error de configuración que nombra al donante, sin salida. Exactamente 1 se acepta | E11 | F1-LEC-10 |
| 108 | **Sin la lista, bytes idénticos** (las pruebas de identidad pasan sin tocar sus huellas; `donors = []` es como no ponerla); **con ella, bytes idénticos con 1 y con 8 hilos** | E11 | F1-LEC-10; F1-LEC-09 |
| 109 | **Un tramo de la lista que se solapa o se toca con uno sorteado se funde** con él en `individuals[].roh`; los sorteados son los mismos que sin la lista | E11 | F1-IND-07; planteamiento 2.9 (PP-8) |
| 110 | **Un tramo fuera de su secuencia** (fin mayor que la longitud, inicio 0 o inicio mayor que el fin), **una secuencia o un individuo que no existe:** error con el fichero y la línea, sin salida. Un tramo que acaba justo en la última base de la secuencia vale, y uno que acaba en el locus justo en su borde lo cubre (el fin en base 1 cerrado pasa a semiabierto sin restar uno) | E11 | F1-IND-07; planteamiento 2.9 (PP-8) |

## Dónde está la prueba de cada caso de la entrega 11

Añadido por el implementador de la entrega 11 (14 de noviembre de 2026).
Cada mutación se hizo sobre una copia del árbol fuera de git, con su propio
directorio de compilación, la huella SHA-256 del fichero antes, mutado y
restaurado, y las pruebas recompiladas en cada una: las 24 mueren, y las
dos de la revisión de la entrega 11 (abajo, en 107 y 109), también.

| # | Prueba | Mutaciones que mata |
|---|---|---|
| 106 | `tests/hopping_contamination.rs::a_designated_donor_with_fraction_one_fills_the_whole_receptor_file` (donante de otra población; el fichero del receptor es exactamente el del donante sin contaminación, con contaminación al azar en su población de cuatro), `::a_designated_donor_gives_each_receptor_its_whole_fraction` (un donante de una población de cuatro con dos receptores de 0,5: cada pareja suya va exactamente a uno, y la fracción realizada de cada uno a menos de cuatro desviaciones de 0,5) y `exchange::tests::a_designated_receptor_receives_only_from_its_donor_with_its_whole_fraction` | El donante indicado con `c / k` (las tres); el receptor indicado sigue entre los al azar de su población (la primera y la unitaria); su fracción sorteada en vez de la indicada (la primera y la unitaria); `k` sin contar al receptor indicado (la unitaria); `donor` publicado como `null` en los demás (las dos de integración); la media de las sorteadas con las indicadas (la primera) |
| 107 | `config::tests::designated_donors_are_validated` (también exactamente 1, con y sin contaminación al azar) y `tests/hopping_contamination.rs::a_donor_giving_more_than_one_is_a_configuration_error` | Sin la comprobación de la suma (las dos); la suma sin lo que puede dar al azar; `m` contando también a los receptores indicados; un receptor en dos entradas aceptado; un nombre que no existe aceptado (todas, la unitaria); *tras la revisión:* la holgura del redondeo subida a 0,05 (la unitaria, con 0,5 + 0,500001) |
| 108 | `tests/hopping_contamination.rs::designated_donors_give_identical_bytes_with_one_and_eight_threads` y las pruebas de identidad, que pasan sin tocar sus huellas | Publicar `donors` siempre (esta y la unitaria de 107; las de identidad no tienen contaminación activa y no lo verían). Un resultado que dependa del hilo no se puede construir: el reparto ya era independiente de los hilos y la lista no cambia el mecanismo |
| 109 | `tests/private.rs::listed_runs_merge_with_the_drawn_ones_and_leave_the_draw_alone` (un tramo que pisa uno sorteado y otro que toca uno de otro individuo; juez de la fusión escrito aparte) e `inbreeding::tests::listed_runs_merge_with_the_drawn_ones` | Sin fundir (las dos); la lista que sustituye a lo sorteado (las dos); no sortear cuando hay lista; `listed` publicado siempre; `parameters.roh.list` como `null` sin lista (también `config::tests::the_entrega_7_sections_are_validated`); *tras la revisión:* `listed` contando los tramos de la lista ya fundidos en vez de sus filas (la unitaria, con filas repetidas y contiguas, y `listed_runs_copy_inherited_alleles_exactly_within_their_borders`, con dos filas más que se funden con otra) |
| 110 | `tests/private.rs::listed_runs_copy_inherited_alleles_exactly_within_their_borders` (cuatro tramos con un SNP heterocigoto en su borde, dentro o justo fuera, y uno hasta la última base de una secuencia; el juez son los tramos escritos en la lista, no los publicados), `::a_wrong_listed_run_stops_the_run_with_file_and_line`, `inbreeding::tests::a_listed_run_goes_from_base_one_closed_to_base_zero_half_open` e `inbreeding::tests::a_wrong_listed_run_is_an_error_with_its_line` | El fin con un uno restado y con un uno sumado; el inicio sin restar uno y restando dos (las de integración y la unitaria de coordenadas); aceptar un fin mayor que la longitud, un inicio mayor que el fin o un inicio 0 (la unitaria de errores) |

## Dónde está la prueba de cada caso de la entrega 10

Añadido por el implementador de la entrega 10 (14 de noviembre de 2026).
Cada mutación se hizo sobre una copia del árbol fuera de git, con su propio
directorio de compilación, la huella SHA-256 del fichero antes, mutado y
restaurado, y la prueba recompilada en cada una: todas las de la tabla
mueren. Fixtures saturados: cada prueba exige, contados dentro, los
fenómenos que la hacen discriminar.

| # | Prueba | Mutaciones que mata |
|---|---|---|
| 112 | `tests/stutter_events.rs::the_stutter_rows_count_the_published_stutter_events` (tasas 0,3; PCR, quimeras a 0,3, salto y contaminación; exige 50 filas del segundo trozo, 50 solo clonales, 10 con los dos pasos y 50 de parejas que no están en el fichero de su individuo; medido: 107, 98, 22 y 116) | Sin las filas del segundo trozo; las filas de la molécula descartada de una quimera en vez de las de la quimérica; sin las filas que solo tienen paso clonal; sin filas cuando hay salto o contaminación (la forma realizable de «solo las parejas que se quedan en su fichero»: quien escribe la tabla no sabe adónde va cada pareja) |
| 113 | `tests/stutter_events.rs::without_errors_every_read_is_its_haplotype_with_the_published_steps` (tractos puros a menos de un inserto en las dos secuencias, una inversión, una duplicación en tándem y una dispersa de chr1 a chr2 con tractos, PCR y quimeras a 0,4; exige 500 parejas con dos tractos con filas, 500 filas del segundo trozo, 300 clonales, 100 con el motivo invertido, 40 de tractos en otra secuencia que su microsatélite y 500 de microsatélites de chr2; medido: 1848, 1324, 806, 224, 86 y 1680, sobre 4800 parejas). Comprueba también `repeat_sequence` y `repeat_position` contra la referencia (*añadido tras la revisión de la entrega 10*: nada las comprobaba) | Los pasos del tracto equivocado cuando la molécula tiene dos; sin las filas del segundo trozo; las de la molécula descartada; el signo de `steps` cambiado; `tract_start` en base 0; el motivo del registro en vez del leído en un tracto invertido; `repeat_position` una base corrida; `repeat_sequence` la del haplotipo; `repeat_sequence` la primera de la referencia |
| 118 | `tests/chain.rs::every_haplotype_is_rebuilt_from_the_reference_and_its_chains` (dos semillas de un escenario con todo y el escrito a mano; exige, entre otros, 15 cadenas `-`, 1000 diferencias en la principal, 15 copiadas, 100 de divergencia y cinco de cada clase de estructural que da cadenas; medido: 25, 1977, 36, 288 y 11, 10 y 10) | Un bloque corrido una base; la principal a través de una inversión (sin el hueco doble); coordenadas en base 1; `tSize` de la referencia; un SNP que corta el bloque; también mueren con ella las de 119, 120 y 123 que se marcan abajo |
| 119 | `tests/chain.rs::minus_strand_chains_count_on_the_reverse_complement` | Coordenadas de la hebra directa en las cadenas `-`; `qSize − fin − 1`; la inversión en hebra `+` (también 118); la principal a través de una inversión |
| 120 | `tests/chain.rs::the_copies_of_a_duplication_point_to_the_same_origin` | La repetición de una dispersa apuntando a su destino (también 118); las repeticiones corridas una base; la hebra olvidada en la dispersa invertida; el `qName` del destino en la dispersa |
| 121 | `tests/chain.rs::indels_in_runs_align_left_like_bcftools_norm` (con `bcftools` 1.24; exige los cinco *indels* suministrados y 100 de microsatélite comprobados), `tests/chain.rs::a_repeat_carried_as_the_reference_does_not_stop_the_gap` (compuestos de cuatro clases cada 300 bases, 40 individuos haploides; exige 300 huecos que salen de su tracto hacia el anterior; medido: 750 de 1894 comprobados) y, en `src/chain.rs`, `chain::tests::an_indel_in_a_run_goes_to_its_leftmost_place`, `a_repeat_unit_goes_to_the_start_of_its_run_and_into_the_anchor`, `a_complex_change_puts_its_gap_first`, `the_previous_change_of_the_copy_stops_the_gap`, `a_repeat_allele_aligns_into_its_anchor` y `a_copied_body_does_not_stop_the_gap_at_an_unchanged_repeat` (lo copiado por una duplicación; *añadida en la verificación de la entrega 10*) | Sin correr el hueco (la primera de integración y las unitarias); sin correr las inserciones puras (la primera de integración; *añadida tras la revisión de la entrega 10*, antes sobrevivía); el hueco que cruza el cambio anterior de la copia (las unitarias, 118 y la primera de integración); el alelo de referencia de un microsatélite que frena el hueco (la de compuestos; *añadida tras la revisión*, antes sobrevivía a todas) y lo mismo en lo copiado por una duplicación (la unitaria de lo copiado; *añadida en la verificación*, sobrevivía a todas); el alineamiento de un microsatélite encerrado en su tracto (las unitarias y, desde la revisión, también la de compuestos: en un compuesto la base de anclaje del segundo tracto sigue su tirada) |
| 122 | `tests/stutter_events.rs::the_stutter_table_changes_no_other_byte`, `tests/chain.rs::the_chain_changes_no_other_byte_and_needs_no_reads` y las cuatro pruebas de identidad, que pasan sin tocar sus huellas | Anotar el tartamudeo gastando una palabra de su flujo; publicar siempre `write_events`; no escribir el chain con `--no-reads` y sin `haplotypes`. Un orden de filas que dependa del hilo no se puede construir: cada individuo escribe su tabla y su chain entero en un solo hilo; las pruebas comparan igualmente 1 y 8 hilos |
| 123 | `tests/chain.rs::divergence_stays_inside_the_chain_of_its_repeat` (exige 30 diferencias de divergencia y cinco huecos de cada lado en cadenas añadidas; medido: 78, 11 y 10) | Sin desplazar los bloques tras un *indel* de divergencia (también 118); una cadena que empieza en hueco; sin la cadena de una duplicación simbólica (también 118) |

Además, `stutter::tests::the_recorded_events_are_the_applied_steps_of_each_tract`
(lo anotado es lo aplicado y anotar no cambia nada; mata quitar las filas
solo clonales) y `chain::tests::mapped_bases_make_blocks_in_both_strands` y
`a_reverse_chain_counts_the_query_on_the_reverse_complement` (la escritura
de una cadena `-`).

## Dónde está la prueba de cada caso de la entrega 2

Añadido por el implementador de la entrega 2 (9 de noviembre de 2026). Las
pruebas unitarias van por módulo (`src/<módulo>.rs`, `tests::<nombre>`) y las
de integración por fichero de `tests/`. Cada una se verificó fallando contra
la variante defectuosa en una copia aislada (informe de la entrega).

| # | Prueba |
|---|---|
| 22 | `detection::a_tract_without_an_acgt_base_on_each_side_is_not_detected`; de punta a punta, `tests/external_gate.rs::hand_written_microsatellite_cases_pass_the_external_gate` (el `A×12` tras la N no es locus) |
| 22b | `detection::an_n_inside_a_repeat_cuts_it_and_each_side_is_judged_alone` y, para la posición de los tractos que quedan detrás de una N, `detection::tracts_after_an_n_keep_their_position_in_the_sequence`; de punta a punta, la ida y vuelta, `tests/supplied.rs::an_n_inside_a_repeat_keeps_the_truth_readable_as_genotypes` (revisión de cierre) |
| 23 | `microsatellite::a_deletion_anchored_before_the_tract_touches_it_by_its_bases` |
| 24 | `microsatellite::a_deletion_anchored_on_the_last_tract_base_does_not_touch_it`; de punta a punta, `hand_written_microsatellite_cases_pass_the_external_gate` (sale fundida con el tracto) |
| 25 | `microsatellite::deleting_the_whole_tract_or_crossing_a_border_retires_it` (borde derecho); `microsatellite::a_composite_locus_with_a_site_outside_or_a_deletion_crossing_the_left_border_retires` (borde izquierdo y locus con un sitio fuera) |
| 26 | `microsatellite::a_snv_inside_a_tract_is_absorbed_as_one_more_allele`; `hand_written_microsatellite_cases_pass_the_external_gate` |
| 27 | `microsatellite::an_insertion_on_the_border_is_absorbed`; `hand_written_microsatellite_cases_pass_the_external_gate` (`RUC=10.5`, `RB=21`) |
| 28 | `microsatellite::a_matrix_allele_equal_to_a_fan_allele_wins_and_the_reference_fills_an_empty_fan` |
| 29 | `hand_written_microsatellite_cases_pass_the_external_gate` (un registro con `RN=2`, aceptado por `bcftools`) |
| 30 | `detection::microsatellites_sharing_a_boundary_base_are_both_kept` (con la regla de solapes del 9/11/2026, `(CA)×10 A×7` da `(CA)×9` y `A×8`, y `(CA)×6 A×7` sigue dando solo el `(CA)×6`); `detection::an_overlap_trims_the_stronger_tract_when_the_weaker_would_fall` (`A×8` + `(AT)×7` da los dos); `detection::the_stronger_tract_loses_at_most_one_copy`; `hand_written_microsatellite_cases_pass_the_external_gate` |
| 31 | **Desde la entrega 2b ya no es un límite** (detector de `pvc`): `detection::a_substitution_stays_inside_and_an_insertion_ends_the_tract` (la sustitución queda dentro; la inserción desplaza la fase y el tramo no es microsatélite; un tramo corto entre dos tiras de otro motivo no las une); `detection::a_short_run_of_another_motif_inside_a_repeat_is_absorbed`; `detection::a_joined_tract_below_the_purity_floor_leaves_its_pieces`; `tests/detection_pvc.rs::interruption_cases_match_the_loci_pvc_calls` (diez casos frente a `pvc`) |
| 32 | **Cambia de significado en la entrega 2b**: la fase es la que lee `pvc` en la primera base del segmento, `detection::the_motif_phase_is_the_one_pvc_reads` (`A×6 (GA)×10 C` sale `(AG)×10` desde la última `A`, como en `pvc`). **Ratificado por el responsable el 9/11/2026.** Con `A×8` delante los dos tramos se pisan en esa `A`; con la regla de solapes del mismo día se recorta una copia del dinucleótido y salen `A×8` y `(GA)×9` |
| 33 | `planting::fused_planted_tracts_are_covered_and_undetected_ones_are_listed` |
| 34 | `planting::planted_tracts_are_in_the_reference_and_are_detected` |
| 35 | `microsatellite::a_lineage_stops_at_the_border_and_does_not_bounce`; con interrupciones (entrega 2b), `microsatellite::the_slippage_border_is_the_run_below_and_the_tract_above` (el suelo es la tirada pura más larga con una unidad; el tope, el tracto) |
| 36 | `microsatellite::inbreeding_lowers_microsatellite_heterozygosity`; de punta a punta, por población, `tests/microsatellites.rs::microsatellite_parameters_reach_the_alleles_by_population` |
| 37 | `rng::ptrs_negative_candidate_is_rejected_and_retried_instead_of_failing` (de la entrega 1; el deslizamiento usa ese mismo Poisson) |
| 38 | `microsatellite::adding_a_microsatellite_before_does_not_change_the_others`; de punta a punta, `tests/microsatellites.rs::adding_a_microsatellite_before_does_not_change_the_others`; el plantado, `planting::planting_randomness_is_per_window`. La otra mitad, que el azar dependa de la identidad del locus (revisión de cierre): `microsatellite::two_identical_tracts_draw_their_own_fan` (abanico) y `microsatellite::two_microsatellites_with_the_same_weights_draw_independent_genotypes` (genotipos) |
| 38b | `tests/external_gate.rs`: en `gate`, la comprobación sustituta y la de cada registro de microsatélite (`check_repeat_records`: ancla y tracto entero, `RB` y `RUC`); `the_gate_rejects_trimmed_microsatellite_records` comprueba que la puerta rechaza una verdad recortada; `planted_microsatellites_pass_the_external_gate` y `hand_written_microsatellite_cases_pass_the_external_gate` exigen que `norm` recorte de verdad |
| 43 | `reads::both_mates_show_the_same_stuttered_units`; `stutter::a_molecule_with_part_of_a_tract_stutters_on_the_part_it_holds`; `stutter::unviable_steps_are_excluded_without_spending_randomness`; `stutter::unviable_steps_are_excluded_inside_a_molecule` |
| 44 | `stutter::the_rate_uses_the_longest_run_and_does_not_extrapolate`; `stutter::the_molecule_stutters_with_its_longest_run` |

Puertas propias de la entrega 2 (sección 8 de la propuesta): unidades del
motivo en el haplotipo = `RUC`, `tests/microsatellites.rs::motif_copies_in_the_haplotype_equal_ruc`
(desde la entrega 2b, `RUC` es la longitud del alelo entre la del motivo y
la prueba comprueba también los alelos impuros);
tasa de tartamudeo realizada con semilla fija, `reads::realized_stutter_rate_with_a_fixed_seed`.

Entrega 2b (9 de noviembre de 2026, detector de `pvc` y deslizamiento en la
tirada pura más larga), además: `microsatellite::slippage_acts_on_the_longest_pure_run`,
`microsatellite::slippage_breaks_a_tie_between_runs_to_the_left`,
`detection::abutting_repeats_of_different_motifs_are_split`,
`detection::a_period_multiple_reading_of_the_same_tract_is_dropped` y
`tests/detection_pvc.rs::a_tomato_stretch_matches_the_loci_pvc_calls`
(filtro de puntuación no negativa).
Tope de 256 alelos por microsatélite: `microsatellite::a_microsatellite_with_more_than_256_alleles_is_rejected`.

## Dónde está la prueba de cada caso de la entrega 3

Añadido por el implementador de la entrega 3 (9 de noviembre de 2026, PCR).
Cada prueba se verificó fallando contra la variante defectuosa en una copia
aislada (informe de la entrega).

| # | Prueba |
|---|---|
| 45 | `stutter::the_inherited_step_goes_before_the_base_decision` (`(CAG)×4`, paso heredado −3, base con tasa 1 y pesos `−3 → 0,9`, `+1 → 0,1`: las 300 moléculas muestran 2 unidades; con el orden invertido casi todas mostrarían 1); `stutter::an_inherited_step_that_does_not_fit_is_not_written` (el paso heredado se vuelve a comprobar contra la molécula que se lee); `stutter::an_inherited_step_shifts_the_tracts_to_its_right` y `stutter::an_inherited_step_lands_on_the_longest_run` (desplaza los tractos de su derecha y cae donde empieza la tirada más larga; añadidas en la ronda de correcciones) |
| 46 | `pcr::the_homopolymer_fold_spans_one_to_thirty_seven` (con 1, probabilidad por ciclo cero exacta a cualquier tirada; 0,99 y 37,01 rechazados; las otras longitudes de motivo no cambian); `reads::a_homopolymer_fold_of_one_spends_no_pcr_randomness` (con 1 el homopolímero no entra en la genealogía y la PCR no pide azar; con 2,5 sí); `config::the_pcr_section_is_validated` (dominio en el TOML, y el multiplicador exige `[reads.stutter]`) |
| 47 | `tests/pcr.rs::pcr_without_any_microsatellite_runs_and_spends_no_lineage_randomness` (sección de microsatélites sin ningún tracto, con tartamudeo y PCR: termina, sin tartamudeo clonal, y las lecturas son las mismas que sin la sección); `pcr::a_family_without_tracts_has_no_lineage_and_spends_nothing` |

Puertas propias de la entrega 3 (sección 8 de la propuesta): fracción de
duplicados realizada frente a la pedida con semilla fija,
`reads::realized_duplicate_fraction_with_a_fixed_seed`; con y sin PCR a la
misma semilla, `tests/pcr.rs::with_and_without_pcr_the_truth_is_byte_identical`;
duplicados honestos y nombre de lectura con la familia,
`tests/pcr.rs::duplicates_are_exact_slices_of_their_haplotype_and_name_their_family`
y `reads::duplicates_share_their_molecule_and_name_their_family`;
reproducibilidad con PCR, `tests/reproducibility.rs` (1 y 8 hilos) y
`tests/batch.rs::a_batch_is_reproducible_and_matches_gps_run` (`gps batch`
frente a `gps run`; hasta la entrega 5 era
`tests/cli.rs::batch_runs_one_scenario_per_seed`, que desapareció con
`--seeds`).

## Dónde está la prueba de cada caso de la entrega 4

Añadido por el implementador de la entrega 4 (9 de noviembre de 2026,
variantes suministradas). Cada prueba se verificó fallando contra la
variante defectuosa en una copia aislada (informe de la entrega).

| # | Prueba |
|---|---|
| 4 | Lo suministrado sin normalizar se rechaza con su forma normal: `supplied::a_frequency_vcf_is_rejected_with_a_clear_message` (forma 1 bis) y `supplied::hand_written_changes_are_rejected_with_a_clear_message` (forma 3). La forma 2 no lo exige (F1-SNV-07): `supplied::a_genotype_vcf_gives_each_copy_its_phased_allele` acepta `10 TT>T` |
| 9 | Con lo suministrado por copia: `supplied::a_fixed_locus_with_more_than_255_alternates_is_rejected` (255 pasan, 256 no); en un microsatélite fijado, más de 256 alelos retiran el tracto y cada copia conserva su alelo (D3 del responsable), `microsatellite::a_fixed_tract_with_more_than_256_alleles_is_retired` |
| 11 | `supplied::hand_written_changes_stop_at_the_small_indel_boundary` (inserción y deleción de 49 aceptadas; de 50, una inserción de 60 y una deleción de 80, rechazadas) |
| 12 | `tests/supplied.rs::changes_after_an_insertion_use_reference_coordinates` (tras una inserción de 40 pb de la misma copia, el SNP `155 C>T` cae en el `(CA)×10` de 151..170, se absorbe en su registro de microsatélite y en el haplotipo aparece 40 bases más allá; el SNP de la otra copia, fuera del tracto, no se absorbe) |
| 13 | `REF` con N rechazada en la forma 2: `supplied::a_genotype_vcf_is_rejected_with_a_clear_message`; desde el 15/11/2026, la N de ancla admitida y lo demás rechazado, `supplied::tests::a_genotype_vcf_admits_an_n_only_as_the_shared_anchor` (caso 129) |
| 14, 15 | Registros de la forma 2 que se pisan en copias distintas (una deleción y un SNP dentro): un registro, `tests/external_gate.rs::supplied_variants_pass_the_external_gate`; un locus con un alelo por copia, `supplied::touching_changes_of_one_copy_make_one_allele_and_overlapping_ones_are_rejected` |
| 18 | Desde la versión 0.6.0 (todas mueren si se repone la regla de la 0.5.3): en el escritor, `vcf::tests::an_insertion_just_before_a_deletion_anchor_is_written_apart` (dos registros); con cambios por copia, `supplied_variants_pass_the_external_gate` (`3399 G>GCCA` y `3400 TACGGA>T` en la misma copia salen en dos registros); con el alelo de una copia más ancho que su inserción, `vcf::tests::an_insertion_at_the_end_of_a_wider_allele_is_written_apart_from_the_next_record`; el caso del informe del estudio de evaluación, `tests/external_gate.rs::the_atomized_truth_gives_no_sample_more_alternates_than_its_ploidy` (`100 G>GCC` y `101 T>TA`; la verdad atomizada con `bcftools norm -a -m-` no da a ninguna muestra más alelos alternativos que su ploidía en ninguna posición); de punta a punta con frecuencia 1, `tests/external_gate.rs::insertion_before_a_deletion_anchor_passes_the_external_gate`; y la del caso 71, `a_private_insertion_before_a_shared_site_is_written_apart`. La excepción del microsatélite (05/12/2026): `vcf::tests::the_exception_fuses_an_insertion_before_a_repeat_anchor_site` (un registro sin copias que se anulen; con la inserción y el SNP del ancla en copias distintas, dos), `vcf::tests::the_exception_needs_the_insertion_at_the_end_of_the_left_group`, `vcf::tests::the_exception_reaches_an_insertion_already_fused_with_a_repeat`, la prueba del caso 117 y la búsqueda con microsatélites (0 copias del camino del caso 117 sin la regla y con la excepción). La regla de los registros que se anulan (05/12/2026): `tests/external_gate.rs::contiguous_records_that_cancel_in_a_copy_are_fused` (casos `c1`, `c2` y `tiny-42569` de la revisión y, desde la opción A′, la anulación al revés del caso `sup3-1995`, reducido), `vcf::tests::an_insertion_and_a_repeat_allele_that_cancel_are_fused`, la anulación al revés en el escritor, `vcf::tests::a_deletion_and_the_insertion_that_undoes_it_are_fused`, la búsqueda `vcf::tests::the_writer_fuses_contiguous_records_that_cancel_in_a_search` (0 con la regla, más de 0 sin ella; desde la opción A′ genera también la anulación al revés y exige más de 0 al revés sin la regla) y la búsqueda con microsatélites (0 con la regla; sin ella, más de 0 por los caminos M-1 y M-2; desde la opción A′ cuenta aparte la anulación al revés sin la regla: 0 en la búsqueda corta y 14 en la pasada larga del 05/12/2026, como el caso 830053: una deleción suministrada y, en el registro del microsatélite siguiente, una inserción suya que la deshace). Su guarda junto a un estructural: `vcf::tests::the_rule_does_not_fuse_into_a_structural_footprint` y, de punta a punta, `tests/external_gate.rs::the_cancelling_rule_does_not_fuse_into_a_structural_footprint`. La retención de `flush` de un pendiente que no acaba en una inserción, por el suelo y encadenado con el siguiente: `vcf::tests::a_record_ending_in_a_deletion_waits_for_a_contiguous_repeat` y `vcf::tests::a_pending_record_waits_chained_to_the_next_while_they_can_fuse`, construidas en el escritor con el tracto elegido a mano (no se ha visto que `gps run` llegue a esos rincones: con la condición repuesta en la retención ninguna otra prueba falla, las pasadas largas siguen sin copias que se anulen con la regla y `fuzz.py` del estudio da los mismos bytes en 88 000 escenarios). Mutaciones (05/12/2026), todas muertas salvo una: quitar la regla, quitar la condición de que la copia se anule, quitar la guarda, que la regla funda grupos no contiguos, la retención por el suelo en `flush`, el encadenamiento, quitar la excepción, que `inserts_before` acepte cualquier copia o una inserción en cualquier base del grupo, que la búsqueda no genere la anulación al revés o cuente como contiguos los grupos que no lo son y, desde la opción A′, reponer la condición de que el pendiente acabe en una inserción en la regla, en la retención por el suelo o en el encadenamiento. Sobrevive el atajo de `inserts_before` (misma secuencia, contiguos, sin microsatélite), que repiten otras condiciones |
| 19 | `supplied::cancelling_changes_leave_the_copy_as_the_reference` (`25 A>ATG` y `25 ATG>A` en una copia: sin alelo; la otra copia, con la inserción); de punta a punta, `supplied_variants_pass_the_external_gate` |
| 20 | Fase y dosis de la forma 2: `supplied::a_genotype_vcf_gives_each_copy_its_phased_allele` y la ida y vuelta |

Ronda de correcciones (9 de noviembre de 2026, decisiones D1 a D4 del
responsable): muestras sobrantes de la forma 2 ignoradas y anotadas, y la
que falta, error, `supplied::a_genotype_vcf_gives_each_copy_its_phased_allele`,
`supplied::a_genotype_vcf_is_rejected_with_a_clear_message` y
`tests/supplied.rs::supplied_sites_are_fixed_and_generated_ones_fill_the_rest`
(D1); cambios de una copia con `REF` solapados y posición ambigua
rechazados, `supplied::an_ambiguous_change_overlapping_another_of_the_same_copy_is_rejected`
(D2), sin perder los casos legítimos de la forma 3,
`supplied::a_deletion_anchored_on_a_base_already_deleted_fuses_with_it`,
`supplied::cancelling_changes_leave_the_copy_as_the_reference` y
`supplied::touching_changes_of_one_copy_make_one_allele_and_overlapping_ones_are_rejected`;
recorte con el sufijo primero en la forma 1 bis,
`supplied::a_frequency_vcf_trims_the_suffix_first`; loci fijados sin gastar
azar, `individual::fixed_loci_spend_no_randomness`; mensajes con fichero y
población, `tests/supplied.rs::supplied_errors_name_the_file_and_leave_no_output`.

Puertas propias de la entrega 4 (sección 8 de la propuesta): **la ida y
vuelta**, `tests/supplied.rs::a_truth_read_back_as_phased_genotypes_gives_the_same_haplotypes`
(diploides con endogamia y triploides, con y sin microsatélites: los FASTA
de haplotipos idénticos byte a byte) y, frente a `bcftools`,
`tests/external_gate.rs::a_truth_read_back_as_genotypes_passes_the_external_gate`;
la mezcla, `tests/supplied.rs::supplied_sites_are_fixed_and_generated_ones_fill_the_rest`,
`tests/supplied.rs::generated_sites_stay_out_of_a_tract_touched_by_supplied_genotypes`
y `matrix::generated_sites_never_share_a_base_with_supplied_ones`; lo
suministrado de todas las formas frente a `bcftools`,
`supplied_variants_pass_the_external_gate`; reproducibilidad con 1 y 8 hilos,
`tests/supplied.rs::supplied_scenarios_are_identical_with_one_and_eight_threads`;
errores con el fichero y la línea, `tests/supplied.rs::supplied_errors_name_the_file_and_leave_no_output`.

## Dónde está la prueba de cada caso de la entrega 6

Añadido por el implementador de la entrega 6 (10 de noviembre de 2026,
estructurales). Cada prueba se verificó fallando contra la variante
defectuosa en una copia aislada (informe de la entrega). El escenario
escrito a mano de los casos 51 a 54 está en
`tests/common/mod.rs::write_structural_cases`.

| # | Prueba |
|---|---|
| 49 | `structural::a_structural_touching_the_sequence_border_is_rejected` (deleción, inversión e inserción que no dejan una base a cada lado); en la lista, `structural::the_list_is_parsed_and_checked` |
| 50 | `structural::the_explicit_and_symbolic_boundary_is_1000_bases` (deleción de 1000 explícita y de 1001 simbólica, duplicación de 500 × 2 explícita y de 501 × 2 simbólica, `END` dentro de la secuencia); de punta a punta, `tests/external_gate.rs::symbolic_structurals_pass_the_own_check` (ningún `END` pasa de su secuencia) |
| 51 | `structural::a_deletion_cancels_its_copy_variants_but_the_anchor_snp` y `structural::the_anchor_snp_is_cancelled_when_its_record_can_reach_the_body`; de punta a punta, `tests/structural.rs::hand_written_structural_cases_reach_haplotypes_and_truth` (deleción que cubre un SNP y un `(CA)×10` de su copia: `*` en los dos registros, SNP del ancla conservado y en su registro delante del estructural) y `tests/external_gate.rs::hand_written_structural_cases_pass_the_external_gate` |
| 52 | `structural::a_duplication_keeps_what_is_inside_and_an_inversion_cancels_its_tract`; de punta a punta, `hand_written_structural_cases_reach_haplotypes_and_truth` (el `(AC)×8` sale `(GT)×8` en la copia invertida, con el SNP de esa copia anulado) |
| 53 | `structural::a_duplication_keeps_what_is_inside_and_an_inversion_cancels_its_tract`; de punta a punta, `hand_written_structural_cases_reach_haplotypes_and_truth` (tres copias del cuerpo con el SNP de su copia; el de la última base, anulado; `CN=3`); tope de copias, `structural::a_structural_that_is_not_normalized_is_rejected`, `config::tests::the_structural_section_is_validated` y `tests/structural.rs::list_errors_name_the_file_and_line_and_leave_no_output` |
| 54 | `hand_written_structural_cases_reach_haplotypes_and_truth` (0 en el registro que empieza antes, `*` en el que empieza dentro); frente a `bcftools`, `hand_written_structural_cases_pass_the_external_gate`; el convenio literal rechazado, `tests/external_gate.rs::the_gate_rejects_a_star_before_the_copy_change` |

Puertas propias de la entrega 6 (sección 8 de la propuesta): `consensus`
con estructurales explícitos entre variación densa (SNP, *indels* y
microsatélites plantados), diploides y triploides,
`tests/external_gate.rs::explicit_structurals_among_dense_variation_pass_the_external_gate`;
comprobación propia de longitud y bordes con simbólicos,
`symbolic_structurals_pass_the_own_check` (y en todas las salidas de la
puerta, `rebuild_copy`); puntos de ruptura en las lecturas,
`tests/structural.rs::reads_cross_the_breakpoints`; azar por identidad,
`tests/structural.rs::removing_a_structural_changes_nothing_else` y
`structural::drawing_is_poisson_per_copy_and_class_and_independent`;
reproducibilidad con 1 y 8 hilos, `tests/reproducibility.rs`.

Ronda de correcciones tras la revisión (10 de noviembre de 2026): dos
inserciones simbólicas de longitud distinta en la misma ancla, dos
registros, `structural::symbolic_insertions_of_different_length_are_not_fused`
y, frente a la reconstrucción propia, `symbolic_structurals_pass_the_own_check`;
lo suministrado sin normalizar junto a estructurales de su copia,
`tests/external_gate.rs::unnormalized_supplied_genotypes_next_to_structurals_pass_the_gate`;
longitudes absurdas rechazadas con la línea o la clave,
`structural::the_list_is_parsed_and_checked` y
`config::tests::the_structural_section_is_validated`; la guarda de la
reconstrucción propia, `tests/external_gate.rs::the_own_check_rejects_overlapping_applied_changes`;
el contenido de una inserción con la composición de la referencia,
`structural::insertion_content_follows_the_reference_composition`.

Tartamudeo de los tractos que añaden los estructurales (decidido por el
responsable el 10/11/2026): `tests/structural.rs::tracts_added_by_structurals_stutter_in_the_reads`
(la copia añadida de un `(CAG)×8` duplicado y el `(AC)×12` invertido, leído
como `(GT)×12`, tartamudean en las lecturas).

## Dónde está la prueba de cada caso de la entrega 6b

Añadido por el implementador de la entrega 6b (10 de noviembre de 2026,
duplicaciones divergentes, dispersas e invertidas, F1-EST-07 y F1-EST-08).
El escenario escrito a mano de los casos 55 a 57 está en
`tests/common/mod.rs::write_duplication_cases`, y su versión con
divergencia y dos simbólicas, en `tests/common/mod.rs::with_divergence`.

| # | Prueba |
|---|---|
| 55 | `tests/structural.rs::dispersed_and_inverted_duplications_reach_haplotypes_and_truth` (haplotipos y registros con `ORIGIN`); lo que anula, `structural::an_inverted_and_a_dispersed_duplication_cancel_what_their_insertion_end_touches`; frente a `bcftools`, `tests/external_gate.rs::hand_written_duplication_cases_pass_the_external_gate` |
| 56 | Las mismas tres pruebas; la orientación de lo añadido y sus tractos, `structural::added_repeats_follow_the_orientation_and_keep_their_tracts` |
| 57 | `dispersed_and_inverted_duplications_reach_haplotypes_and_truth` y `hand_written_duplication_cases_pass_the_external_gate` |
| 58 | `structural::the_last_inserted_base_never_repeats_the_anchor`; de punta a punta, con divergencia 0,5 y duplicaciones cortas, `tests/external_gate.rs::heavily_diverged_short_duplications_pass_the_external_gate` |
| 59 | `tests/structural.rs::divergence_reaches_the_inserted_sequence_and_is_counted`; la comprobación propia con huecos, `tests/external_gate.rs::hand_written_diverged_duplications_pass_the_own_check`, `symbolic_dispersed_inverted_and_diverged_duplications_pass_the_own_check` y su guarda, `the_own_check_with_gaps_still_judges_the_borders` |
| 60 | `structural::a_tract_with_a_change_inside_is_dropped_and_the_others_shift`; de punta a punta, `tests/structural.rs::a_diverged_tract_of_an_added_repeat_does_not_stutter` (un solo cambio en el tracto, que conserva una tirada de 5 unidades; rehecha tras la revisión, que la vio sin poder fallar con divergencia 1) |
| 61 | `tests/structural.rs::an_inverted_duplication_tract_stutters_with_the_complemented_motif`; el tracto copiado por una dispersa también tartamudea, `tests/structural.rs::a_dispersed_duplication_tract_stutters_in_the_reads` |
| 62 | `structural::dispersed_and_inverted_duplications_fit_only_where_they_can` y `structural::the_list_reads_the_origin_and_the_orientation`; con el fichero y la línea, `tests/structural.rs::new_list_column_errors_name_the_file_and_line_and_leave_no_output` |
| 63 | `structural::dispersed_and_inverted_duplications_fit_only_where_they_can`; de punta a punta, `symbolic_dispersed_inverted_and_diverged_duplications_pass_the_own_check` (lo encontró) |
| 64 | `tests/external_gate.rs::an_insertion_before_an_inverted_origin_is_not_copied`; la otra mitad de la regla (una inserción anclada en la última base del cuerpo tampoco se copia), `tests/external_gate.rs::an_insertion_on_the_last_body_base_is_not_copied` (revisión de cierre) |
| 65 | `vcf::tests::a_fused_record_trimmed_past_a_structural_anchor_gives_no_star`, `vcf::tests::a_star_where_the_written_record_deletes_the_position` y `vcf::tests::surely_lost_bases_are_those_every_placement_deletes`; un microsatélite contraído sigue sin dar `*`, `vcf::tests::a_contracted_microsatellite_gives_no_star`; de punta a punta, la reproducción de la revisión, `tests/external_gate.rs::a_star_follows_the_written_record_not_the_supplied_site`; la regla en la comprobación propia, `tests/external_gate.rs::the_own_check_judges_stars_against_small_deletions` |

Requisitos propios de la entrega 6b: identidad byte a byte con la entrega 6
sin las tres cosas, `tests/structural.rs::without_the_new_duplications_the_output_is_that_of_entrega_6`
(huellas tomadas con el programa de la entrega 6); recuento de la
divergencia, `structural::divergence_counts_follow_the_rate_and_the_indel_fraction`
(con jueces que no son los contadores) y, de punta a punta,
`explicit_dispersed_inverted_and_diverged_duplications_pass_the_external_gate`;
activar cada cosa no cambia lo demás,
`tests/structural.rs::activating_the_new_duplications_changes_nothing_else`
y `structural::dispersed_duplications_and_orientation_are_drawn_independently`;
un flujo de divergencia por duplicación,
`structural::each_duplication_has_its_own_divergence_stream`;
configuración, `config::tests::the_divergence_and_orientation_keys_are_validated`;
la dispersa como inserción con su origen,
`structural::a_dispersed_duplication_is_an_insertion_with_its_origin`;
reproducibilidad con 1 y 8 hilos, `tests/reproducibility.rs`.

## Dónde está la prueba de cada caso de la entrega 7

Añadido por el implementador de la entrega 7 (12 de noviembre de 2026,
variantes privadas, F por individuo y tramos de homocigosis, F1-PRIV-01 a 03
y F1-IND-04 a 07). Las pruebas de punta a punta están en `tests/private.rs`
y, las que pasan la puerta externa, en `tests/external_gate.rs`.

| # | Prueba |
|---|---|
| 48c | `private::tests::private_variants_never_touch_matrix_sites_or_microsatellites` (sitios de la matriz cada 7 bases y en cada base de tres cuartos de la referencia, microsatélites densos: el juez recorre base a base cada locus de privadas frente a lo prohibido escrito aparte; las que no caben se cuentan); de punta a punta, `tests/external_gate.rs::private_variants_and_inbreeding_pass_the_external_gate` |
| 66 | `tests/private.rs::a_private_variant_is_carried_by_exactly_one_copy` (cada registro, un solo alelo alterno en una sola copia; lo que lleva cada copia en la verdad es lo que publica `scenario.json`) |
| 67 | `tests/external_gate.rs::private_variants_under_structurals_follow_the_entrega_6_rules` (en dos pasos: dónde caen las privadas, y estructurales en lista sobre ellas; deleción de su copia: anulada y contada; de otra: `*`) |
| 68 | La misma prueba (dentro del cuerpo de una duplicación: sigue en su registro y lo insertado lleva su alelo; en la última base: anulada); en la primera base de una invertida no hay prueba propia con privadas: vale la regla de la entrega 6b, que no distingue de dónde viene el locus, y la puerta con duplicaciones invertidas y privadas densas |
| 69 | `tests/external_gate.rs::private_variants_of_different_copies_sharing_bases_make_one_record` (300 pb y 24 copias: registros multialélicos, uno por posición, y `consensus` reconstruye cada copia) |
| 70 | `private::tests::private_variants_of_one_copy_never_share_bases_and_are_normalized` (huellas de una copia disjuntas; en 20 pb, las que no caben se cuentan) |
| 71 | `tests/external_gate.rs::a_private_insertion_before_a_shared_site_is_written_apart` (sitios suministrados con frecuencia 1 en las posiciones pares: todo *indel* privado es una inserción pegada al sitio siguiente; desde la versión 0.6.0, los 200 registros de los sitios no cambian y cada inserción sale en el suyo, en su ancla impar; los únicos fundidos que cuenta `scenario.json` son los de varias inserciones en la misma ancla) |
| 72 | `private::tests::indels_respect_the_anchor_and_n_rules` (`NNNNA`: ningún *indel*; `AN` repetido: todos inserciones) y `private::tests::private_variants_of_one_copy_never_share_bases_and_are_normalized` (cada privada pasa el juez de las filas suministradas); la deleción que no alcanza un tracto, el caso 48c |
| 73 | `tests/private.rs::a_locus_of_privates_with_more_than_255_alternates_is_rejected` (2 pb y 400 haploides: mensaje y ninguna salida) |
| 74 | El SNP del ancla junto a una privada o a un SNP suministrado de otra copia, `tests/external_gate.rs::a_private_next_to_a_structural_anchor_keeps_the_anchor_snp` y `tests/external_gate.rs::an_adjacent_snp_of_another_copy_keeps_the_anchor_snp`; lo que sí se une, `tests/external_gate.rs::an_insertion_joined_with_the_anchor_site_is_cancelled` y `structural::tests::adjacent_loci_join_only_if_some_copy_can_carry_both`; `tests/private.rs::activating_private_variants_changes_no_shared_genotype` (con y sin portadores extra, cada registro compartido, de microsatélite y de deleción estructural sale igual) y `tests/private.rs::adding_an_individual_changes_nothing_of_the_others` (haplotipos de los demás idénticos byte a byte, con privadas, F por individuo, tramos y deleciones) |
| 75 | `config::tests::the_entrega_7_sections_are_validated`; privadas en triploides frente a `bcftools`, `private_variants_and_inbreeding_pass_the_external_gate`; en haploides, `a_reference_without_room_places_no_private_variant` y la del caso 73 |
| 76 | `tests/private.rs::a_reference_without_room_places_no_private_variant` |
| 77 | `tests/private.rs::an_individual_inbreeding_of_zero_changes_nothing`, `tests/private.rs::an_individual_inbreeding_of_one_makes_every_locus_homozygous` (también los microsatélites) e `inbreeding::tests::an_individual_takes_its_own_inbreeding_or_its_population_one` |
| 78 | `tests/private.rs::each_individual_follows_its_published_inbreeding` (6000 SNP a frecuencia 0,5: la F estimada de cada individuo, a menos de cuatro desviaciones de la publicada) |
| 79 | `inbreeding::tests::touching_and_overlapping_runs_merge` (los que solo se tocan también) e `inbreeding::tests::overlapping_runs_merge_and_the_fraction_stays_below_one` (50 tramos en 100 pb: la unión no pasa de la secuencia) |
| 80 | `tests/private.rs::runs_copy_inherited_alleles_and_change_nothing_outside` (el juez son los tramos publicados y la salida sin `[roh]`; hay microsatélites a medias de un borde), `inbreeding::tests::a_span_is_covered_only_if_it_lies_whole_inside_a_run` e `inbreeding::tests::a_record_is_covered_with_its_anchor_base` (el registro se mide con su base de anclaje) |
| 81 | `tests/private.rs::inside_a_run_supplied_private_and_structural_variants_are_untouched` (un tramo que cubre la secuencia: la verdad y los haplotipos, idénticos a los de sin tramo) |
| 82 | `tests/external_gate.rs::hand_written_structural_cases_with_privates_and_a_run_pass_the_external_gate` y `private_variants_and_inbreeding_pass_the_external_gate` (alelos anulados contados) |
| 83 | `inbreeding::tests::a_run_longer_than_every_sequence_is_counted_not_placed` |
| 84 | `tests/private.rs::runs_copy_inherited_alleles_and_change_nothing_outside` |

Requisitos propios de la entrega 7: identidad byte a byte con la entrega 6b
sin lo nuevo, `scenario.json` incluido,
`tests/private.rs::without_the_new_options_the_output_is_that_of_entrega_6b`
(huellas tomadas con el programa de la entrega 6b); recuento realizado
frente a la media pedida, `private::tests::realized_counts_follow_the_requested_means`
(privadas, fracción de inserciones y portadores extra, con la primera
semilla congelada) e `inbreeding::tests::realized_runs_follow_the_requested_mean`;
el choque de un portador extra con una privada suya,
`private::tests::an_extra_carrier_that_clashes_tries_its_other_copy`;
memoria, `private::tests::a_locus_of_carriers_stores_only_its_carriers`;
portadores extra de la población del de origen y nunca el propio de origen,
`tests/private.rs::extra_carriers_are_other_individuals_of_the_origin_population`;
lo prohibido desde donde la verdad escribe lo suministrado sin normalizar,
`private::tests::private_variants_avoid_the_normalized_span_of_an_unnormalized_site`;
reproducibilidad con 1 y 8 hilos,
`tests/private.rs::the_new_options_give_identical_bytes_with_one_and_eight_threads`.

## Dónde está la prueba de cada caso de la entrega 7b

Añadido por el implementador de la entrega 7b (12 de noviembre de 2026,
quimeras, F1-LEC-08). Las pruebas de punta a punta están en
`tests/chimeras.rs`; las del muestreador, en `src/reads.rs`.

| # | Prueba |
|---|---|
| 48 | `reads::tests::each_tract_stutters_in_the_piece_that_contains_it` (dos plantillas de copia y secuencia distintas, cada una con su tracto; tartamudeo de tasa 1 y quimeras de tasa 1: cada pareja es la molécula que dice el nombre con un paso distinto de cero en cada ventana de tracto de su trozo y nada más cambiado; el oráculo rehace la molécula y sus ventanas con su propio código) |
| 48b | `tests/chimeras.rs::a_short_reference_with_rate_one_finishes_and_counts_the_unformed` (600 pb, una copia, tasa 1 e insertos de 590 a 600: termina, las no formadas salen con `-` y se cuentan; con el inserto por omisión casi todas encuentran sitio y el caso no se ejercita); en pequeño, la misma prueba del caso 88 (un inserto igual a su única plantilla: sin quimera y contada) |
| 85 | `reads::tests::a_chimeric_family_shares_its_chimera_and_inherits_only_on_the_first_piece` (un solo campo de quimera y una sola molécula por familia; los pasos heredados, solo en las ventanas del primer trozo, y presentes) |
| 86 | `tests/chimeras.rs::chimeric_pairs_are_rebuilt_from_the_haplotypes_and_the_name` |
| 87 | Tasa 1: la del caso 48 (todas formadas) y la del 48b (formadas más no formadas son todas); tasa 0: `tests/chimeras.rs::without_chimeras_or_with_rate_zero_the_output_is_that_of_entrega_7` y `config::tests::the_chimera_section_is_validated` (la tasa 0 no activa nada, así que el muestreador no recibe flujo que gastar) |
| 88 | `tests/chimeras.rs::chimeric_pairs_are_rebuilt_from_the_haplotypes_and_the_name` (más de 20 segundos trozos de la misma plantilla, sin solapar ni tocar el primero, de otra copia y de otra secuencia) y, con un fixture saturado en el que los inicios que tocan el primer trozo son la mitad de los prohibidos, `reads::tests::the_second_piece_is_drawn_uniformly_among_the_valid_starts` (los 51 inicios válidos contados a mano, también en otra secuencia de la misma copia, cada uno unas 1000 veces de 51 000, y ninguno prohibido) |
| 89 | La misma prueba: la copia 1 de un individuo pierde 2500 pb, y los segundos trozos que salen de ella se leen en su haplotipo, sin salirse |

Requisitos propios de la entrega 7b: identidad byte a byte con la entrega 7
sin quimeras y con tasa 0, `scenario.json` incluido,
`tests/chimeras.rs::without_chimeras_or_with_rate_zero_the_output_is_that_of_entrega_7`
(huellas tomadas con el programa de la entrega 7; con microsatélites,
tartamudeo, PCR con tartamudeo clonal, errores, deleciones, privadas, F por
individuo y tramos); activar las quimeras no cambia las parejas no
quiméricas ni lo que no son lecturas,
`tests/chimeras.rs::activating_chimeras_changes_no_plain_pair`; fracción
realizada frente a la pedida, `reads::tests::realized_chimera_fraction_with_a_fixed_seed`
(sin PCR y con ella, con los recuentos de la semilla congelados);
reproducibilidad con 1 y 8 hilos,
`tests/chimeras.rs::chimeras_give_identical_bytes_with_one_and_eight_threads`;
configuración, `config::tests::the_chimera_section_is_validated`.

## Dónde está la prueba de cada caso de la entrega 7c

Añadido por el implementador de la entrega 7c (12 de noviembre de 2026,
salto de índice y contaminación, F1-LEC-09). Las pruebas de punta a punta
están en `tests/hopping_contamination.rs`; las del reparto, en
`src/exchange.rs`. El juez de las de punta a punta es la salida sin los
fenómenos con la misma semilla, leída aparte.

| # | Prueba |
|---|---|
| 90 | `tests/hopping_contamination.rs::with_rate_one_no_pair_stays_and_none_hops_twice` (tasa 1: ningún fichero tiene parejas propias, cada pareja está una sola vez y es la que el donante escribe sin salto; con un individuo, error y ninguna salida) y `config::tests::the_exchange_sections_are_validated` (solo con la sección activa); que el destino nunca es el propio individuo y es uniforme entre los demás, `exchange::tests::a_hop_never_goes_to_its_own_individual_and_is_uniform_among_the_others` |
| 91 | `tests/hopping_contamination.rs::hopping_conserves_every_pair_and_moves_it_unchanged` (el multiconjunto de todas las parejas, con nombre, bases y calidades, es el de sin salto; las que se quedan, en su orden; las recibidas, en orden de donante y de pareja) |
| 92 | La misma prueba: hay familias (mismo donante y mismo campo de familia) en ficheros distintos, con el campo intacto porque cada pareja es idéntica a la de sin salto |
| 93 | `tests/hopping_contamination.rs::with_fraction_one_every_pair_comes_from_others_of_the_population` (fracción 1: ninguna pareja propia y todas de la misma población; una población de un individuo, error que la nombra y ninguna salida), `config::tests::the_exchange_sections_are_validated` y `exchange::tests::a_fixed_fraction_of_one_replaces_every_own_pair` |
| 94 | `tests/hopping_contamination.rs::hopping_and_contamination_give_identical_bytes_with_one_and_eight_threads` (con PCR y quimeras); entre `gps run` y `gps batch`, `tests/batch.rs::a_batch_is_reproducible_and_matches_gps_run`, cuya plantilla lleva los dos fenómenos desde esta entrega (también la reanudación y el directorio por intento, con todas las pruebas del lote) |
| 95 | `tests/hopping_contamination.rs::hopping_conserves_every_pair_and_moves_it_unchanged` (una pareja recibida con el campo de segundo trozo, idéntica a la del donante sin salto) |

Requisitos propios de la entrega 7c: identidad byte a byte con la entrega 7b
sin los fenómenos, con tasa 0 y con `max = 0`, `scenario.json` incluido,
`tests/hopping_contamination.rs::without_hopping_or_contamination_or_at_zero_the_output_is_that_of_entrega_7b`
(huellas tomadas con el programa de la entrega 7b; con PCR, tartamudeo y
quimeras); la contaminación, solo de la misma población y llegada
terminada, con sus recuentos frente a los ficheros y la fracción realizada
frente a la sorteada,
`tests/hopping_contamination.rs::contamination_comes_only_from_the_same_population_and_arrives_finished`;
los dos a la vez, con las cuentas de `scenario.json` cerradas,
`tests/hopping_contamination.rs::hopping_and_contamination_together_add_up`,
que exige además que ningún nombre se repita dentro de un fichero y
recalcula las fracciones y la media de `scenario.json` (tras la revisión);
el salto y la copia de una pareja nunca al mismo receptor,
`exchange::tests::a_hop_and_a_copy_never_go_to_the_same_receptor` (grave de
la revisión); un error del temporal nombra el temporal,
`exchange::tests::a_failing_temporary_is_named_in_the_error`;
cada pareja en el fichero (o los ficheros) que dice la decisión de su
donante, rehecha aparte desde la semilla, el donante y el número de pareja,
`tests/hopping_contamination.rs::every_pair_lands_where_its_donor_decides`
(añadida tras la verificación de mutaciones: un reparto que entregaba cada
pareja una vez, pero a otro receptor, pasaba todas las demás);
fracción realizada del salto frente a la pedida,
`exchange::tests::realized_hop_fraction_with_a_fixed_seed` (con el recuento
de la semilla congelado) y la de punta a punta del caso 91; la
contaminación, a cada receptor de la población con probabilidad `c / k`,
`exchange::tests::contamination_copies_only_to_the_same_population_with_probability_c_over_k`;
activar la contaminación no cambia qué parejas saltan,
`exchange::tests::activating_contamination_changes_no_hop_decision`;
ficheros BGZF válidos (un solo bloque de final, el último; `gzip -dc` y el
lector de las pruebas dan lo mismo), la prueba del caso 94.

## Dónde está la prueba de cada caso de la entrega 8b

| # | Prueba |
|---|---|
| 96 | `reads::a_curve_beyond_the_reach_of_the_levels_stays_at_the_end_of_the_correction` (curvas 0 y 45: corrección en −60 y 60, solo nivel 2 y solo nivel 41) |
| 97 | Las cuatro pruebas de identidad con huellas de entregas anteriores, ejecutadas con las dos desviaciones en 0: `tests/chimeras.rs::without_chimeras_or_with_rate_zero_the_output_is_that_of_entrega_7`, `tests/hopping_contamination.rs::without_hopping_or_contamination_or_at_zero_the_output_is_that_of_entrega_7b`, `tests/private.rs::without_the_new_options_the_output_is_that_of_entrega_6b` y `tests/structural.rs::without_the_new_duplications_the_output_is_that_of_entrega_6`; y `tests/qualities.rs::zero_spreads_give_the_fixed_curve_and_errors_off_keeps_the_variation` (una sola cadena por compañera, la curva, y sin clave en `scenario.json`) |
| 98 | `reads::the_expected_error_of_each_curve_value_is_that_of_the_curve` (dispersión 2 por lectura y 0 por base, entre otras) |
| 99 | `reads::a_substituted_base_is_uniform_among_the_other_three` (curva de calidad 3, unos 40 000 errores por base original en cada camino; cada sustituta a menos de 5 desviaciones de 1/3). Mata que el error ponga siempre la misma base (en los dos caminos), que use solo dos (`h mod 2`) y que reparta 1/4, 1/4 y 1/2 |

## Dónde está la prueba de cada caso del tamaño del escenario

| # | Prueba |
|---|---|
| 100 | `tests/cli.rs::a_reference_over_ten_megabases_warns_and_runs_anyway` (6 Mb y 4 Mb más una base), `tests/cli.rs::more_than_a_thousand_individuals_warn_and_run_anyway` (600 y 401), `tests/cli.rs::exactly_at_both_thresholds_there_is_no_warning` (10 Mb y 1000 individuos exactos, `stderr` vacío) y `tests/cli.rs::a_size_warning_does_not_fail_a_batch_row` (filas de 1001 y 3 individuos; relanzado, sin aviso). Matan: sin aviso, ≥ en vez de > en cada umbral, umbral de la referencia en 10^6, 10^8 o 10^7 + 1, de individuos en 100 o 10 000, contar solo la primera secuencia o población, el aviso como error, por `stdout` o en un fichero, y en el lote sin reenvío, sin id, duplicado o con aviso de la fila pequeña |
| 101 | `config::tests::the_reads_section_is_validated` (`insert_max = 1001` rechazado, `insert_max = 1000` aceptado). Mata el tope en 999, 1001 y 10 000 |

## Dónde está la prueba de cada caso de la entrega 9

| # | Prueba |
|---|---|
| 102 | `tests/supplied.rs::a_copy_whose_changes_cancel_across_loci_carries_nothing_when_the_record_is_dropped` (el registro fundido se descarta) y `tests/supplied.rs::a_copy_whose_changes_cancel_across_loci_carries_nothing_in_a_written_record` (se escribe porque otra copia lleva un SNP en él). Matan: no contar en la rama del descartado, no contar en la del escrito, no restar en `run.rs`, contar también la copia que sigue llevando alelo y saltarse siempre la cuenta |
| 103 | `tests/cli.rs::a_read_name_of_254_characters_is_written_and_one_of_255_is_refused` (con PCR y quimeras) y `tests/cli.rs::without_chimeras_the_read_name_limit_is_exact_too` (con PCR), las dos con el nombre más largo escrito igual a 254 (fixture saturado), y `tests/cli.rs::the_read_name_bound_takes_each_sequence_with_its_own_length` (cota por haplotipo, hallazgo de la revisión: secuencia de identificador largo y 600 bases junto a otra corta de 99 999, y una de 200 bases sin parejas; saturada desde el 15/11/2026, con cobertura 10, también con el más largo escrito igual a 254). Matan: `>=` en la comparación, sin el término de la quimera, sin la familia de PCR, la unión con una cifra de menos, la suma por separado del identificador más largo y las cifras del haplotipo más largo, y contar los haplotipos que no dan parejas |
| 104 | `tests/cli.rs::threads_and_jobs_go_up_to_1024` (`gps run --threads`, `gps batch --threads` y `--jobs`), `run::tests::the_read_volume_warning_starts_just_above_the_threshold` (el borde exacto) y `tests/cli.rs::a_read_volume_over_the_threshold_warns_and_runs_anyway` (justo en el umbral, por encima y con `--no-reads`). Matan: tope en 1023 o 1025, `--jobs` sin tope, umbral una base más o menos, `>=` y el aviso sin emitir |
| 105 | `tests/external_gate.rs::unnormalized_changes_of_one_copy_that_align_left_of_a_written_record_pass_the_gate` (las dos reproducciones, con la puerta externa) y la búsqueda adversarial `vcf::tests::the_writer_holds_unnormalized_supplied_changes_in_a_search` (20 000 casos; exige, contados dentro, al menos 8000 aceptados, 20 000 cambios sin normalizar, 5000 copias con dos o más en loci distintos y 80 casos que sin retención se detenían; medido: 9994, 25 219, 6072 y 114). Pasada larga a mano, `vcf::tests::long_writer_search` con `GPS_WRITER_SEARCH_CASES=1000000`: ningún contraejemplo, 5033 casos que sin retención se detenían (14/11/2026). Matan: quitar la retención, no pasarla desde `run.rs` y retener solo hasta el primer cambio de la forma 2. *Desde la revisión de la versión 0.5.0* el tramo de cada locus empieza también donde empieza la combinación de los cambios de una copia (caso 124), y el suelo sin retención ya ve casi todo: la búsqueda exige ahora 1 caso que sin retención se detiene y 1000 en que la combinación mueve un tramo (medido: 1 y 2036; en la pasada larga de un millón, 15/11/2026: ningún contraejemplo, 60 y 101 875). Las dos reproducciones salen bien sin retención; quitarla solo lo mata la búsqueda, por su caso 10800 (un locus que llega y se funde con un registro pendiente) |
| 114 | `tests/external_gate.rs::a_supplied_genotype_fused_with_a_repeat_does_not_overwrite_a_written_record` (forma 2) y `tests/external_gate.rs::compound_supplied_changes_fused_with_a_repeat_do_not_overwrite_a_written_record` (forma 3, tres semillas), con la puerta externa; y la búsqueda con microsatélites `vcf::tests::the_writer_never_overwrites_a_record_when_a_repeat_fuses_a_site` (20 000 casos; exige, contados dentro, 11 000 aceptados, 7500 con microsatélites, 4000 registros de microsatélite fundidos, 300 de ellos antes del ancla, y 15 casos que sin el alcance de los pendientes se detenían; medido con la forma 3 retenida: 12 932, 8790, 4658, 406 y 22). Matan: quitar el alcance de los pendientes (las tres pruebas). No mata nada quitar el inicio en bruto del locus que llega: queda como cota de seguridad, sin un caso que lo necesite |
| 115 | `tests/external_gate.rs::normalized_changes_that_combine_unnormalized_pass_the_gate`, con la puerta externa; además, las dos búsquedas del escritor retienen la forma 3 como `run.rs`. Mata: no retener la forma 3 |
| 116 | `tests/supplied.rs::supplied_changes_that_cancel_inside_an_absorbing_repeat_count_as_a_null_copy` (con y sin `[microsatellites]`). Matan: que la absorción no detecte la copia nula y que `run.rs` no la sume |
| 117 | `tests/microsatellites.rs::a_repeat_allele_and_adjacent_variants_that_cancel_count_as_a_null_copy` (el escenario de la búsqueda del revisor, caso 9776 de su generador). Matan: no contar la copia en los microsatélites, no restarle los loci si no hay nada suministrado y, desde la versión 0.6.0, quitar la excepción del microsatélite del caso 18, la condición de la regla de los registros que se anulan, la retención por el suelo o el encadenamiento en `flush` (05/12/2026). La retención y el encadenamiento de un pendiente que no acaba en una inserción, junto a un microsatélite (opción A′): `vcf::tests::a_record_ending_in_a_deletion_waits_for_a_contiguous_repeat` y `vcf::tests::a_pending_record_waits_chained_to_the_next_while_they_can_fuse`, en el escritor. Las copias nulas por el camino del hallazgo M-2 (la inserción justo delante del registro del microsatélite): `vcf::tests::an_insertion_and_a_repeat_allele_that_cancel_are_fused` y el caso `tiny-42569` de `tests/external_gate.rs::contiguous_records_that_cancel_in_a_copy_are_fused` (la copia cuenta en `counts.microsatellites.net_null_copies`). La búsqueda con microsatélites `vcf::tests::the_writer_never_overwrites_a_record_when_a_repeat_fuses_a_site` cuenta dentro las copias, todas, que se anulan en dos registros por cada camino: 0 con la regla y la excepción; sin la regla, 0 por el del caso 117 y más de 0 por los de M-1 y M-2; sin las dos, más de 0 por el del caso 117. No mata nada tratar como no suministrado un microsatélite que tomó sus alelos de lo suministrado: ninguna prueba llega a una copia nula con él y sin un sitio suministrado en el mismo registro |
| 111 | `tests/structural.rs::only_inverted_symbolic_duplications_carry_the_invdup_flag`. Matan: la marca en todas las simbólicas, también en las explícitas, la cabecera siempre y la orientación fuera de la clave de fusión |

## Revisión de cierre: estructurales y verdad

Correcciones tras la revisión de cierre de la función 1 (13 de noviembre de
2026), área de estructurales y verdad:

- **Caso 16, fusión repetida**: un registro que al normalizarse pisa al
  anterior se funde con él, y se repite hacia atrás hasta que ninguno pise a
  otro; un registro no se escribe hasta que ninguno de los que faltan puede
  llegar a él. `vcf::tests::a_record_merged_onto_its_neighbour_merges_again_with_the_one_before`
  (la reproducción de la revisión, dos fusiones),
  `vcf::tests::a_chain_of_records_merges_backwards_until_none_overlaps`
  (cinco registros, cuatro fusiones) y, frente a `bcftools`, con las dos y
  el escenario del juez adversario reducido,
  `tests/external_gate.rs::unnormalized_supplied_chains_merge_backwards_and_pass_the_gate`.
- **F1-EST-06, `CN` en la clave de fusión**: dos duplicaciones simbólicas
  iguales salvo en el número de copias no se funden,
  `structural::symbolic_duplications_of_different_copy_number_are_not_fused`.

## Revisión de cierre: variantes pequeñas y microsatélites

Correcciones tras la revisión de cierre de la función 1 (13 de noviembre de
2026), área de variantes pequeñas y microsatélites:

- **Caso 22b, N dentro de una repetición** (decisión del responsable del
  13/11/2026): ver su fila en la tabla de la entrega 2.
- **F1-SNV-09 con genotipos sin normalizar**: lo generado evita el tramo de
  un genotipo suministrado desde donde lo empieza la verdad (alineado a la
  izquierda), no solo sus bases tal como vienen escritas; si no, el registro
  del usuario salía fundido con lo generado.
  `tests/supplied.rs::generated_sites_stay_out_of_the_normalized_span_of_unnormalized_genotypes`.
- **Caso 38, la identidad del locus**: ver su fila en la tabla de la
  entrega 2.
- **Caso 7, transitividad**: el fin del locus compuesto es el máximo de los
  de sus sitios; `matrix::composite_loci_are_transitive_and_adjacency_does_not_join`
  lleva ahora el trío `ACGTACG>A`, `C>T` dentro y `C>G` que solo toca al
  primero.
- **Caso 9, el mensaje**: en la matriz generada, el rechazo por más de 255
  alelos alternativos dice qué bajar;
  `matrix::composite_locus_bounds_are_enforced`.

## Revisión de la versión 0.5.0: estructurales, verdad y chain

Casos deducidos de la revisión adversarial del programa completo (15 de
noviembre de 2026), área de estructurales, VCF de la verdad y fichero chain.

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 124 | **Cambios suministrados de una copia que se combinan a través de un estructural suyo.** Una `T` y diez `A` seguidas de `CCGT`; la copia lleva el SNP en la última `A` y una `C` menos en el locus de al lado (en la forma 3, una deleción y una inserción en la misma ancla; en la forma 2, un genotipo sin normalizar), que juntos son una `A` menos, escrita en el ancla de la tirada; y un estructural de la lista en el tramo que cruza la combinación (inserción en mitad de la tirada o en la base que borra la combinación, duplicación con el ancla en la tirada, deleción que acaba dentro). El estructural anula en su copia los dos cambios; otra copia con los mismos cambios y sin estructural conserva su registro combinado; la verdad pasa la puerta externa. Si alguna vez un registro pequeño de una copia pisa la huella de un estructural suyo fuera de lo que admite F1-EST-06, `gps run` se detiene con un error que lo dice, en vez de escribir una verdad que `consensus` no rehace | Revisión 0.5.0 | F1-EST-06; F1-VER-06; casos 105 y 115 |
| 125 | **Inserción sin normalizar al final del cuerpo de una duplicación invertida que la verdad ancla dentro.** El genotipo `1699 GG>GGG` sobre un cuerpo que acaba en `TGG`: la verdad lo escribe `1698 T>TG` y la repetición añadida lo lleva (en la simbólica, su hueco es el complementario inverso del cuerpo de la copia, como pide el caso 111; en la explícita, el `ALT`) | Revisión 0.5.0 | F1-EST-08; caso 111 |
| 126 | **Bordes del origen de una dispersa.** El destino en la primera o en la última base de su origen cae dentro y se rechaza; justo detrás, cabe. Otro estructural de la copia anclado en la última base del origen lo toca; anclado justo detrás, no | Revisión 0.5.0 | F1-EST-08 |
| 127 | **Ningún bloque de longitud 0 en el chain.** Una inserción seguida, sin ninguna base entre medias, de una deleción de la misma copia (los genotipos `30 T>TCC` y `31 TA>A`) da un solo hueco con las dos cosas (`30 2 1`) | Revisión 0.5.0 | F1-VER-09 |

## Dónde está la prueba de cada caso de la revisión de la versión 0.5.0

Cada mutación se hizo sobre una copia del árbol fuera de git, con su propio
directorio de compilación, y la huella SHA-256 (12 primeros caracteres) del
fichero antes, mutado y restaurado.

| # | Prueba | Mutaciones |
|---|---|---|
| 124 | `tests/external_gate.rs::supplied_changes_combining_across_a_structural_of_their_copy_pass_the_gate` (cuatro estructurales por las dos formas, con la puerta externa; exige el registro combinado en la otra copia y dos alelos anulados), `vcf::tests::the_writer_stops_when_a_copy_record_touches_its_own_structural` (la red del escritor, con un plan que no anuló nada), `vcf::tests::the_writer_guard_sees_structurals_that_start_before_the_record` (deleción y duplicación cuya huella empieza antes del registro; *añadida en la verificación de la raíz*), `run::tests::a_tract_is_reached_by_any_fixed_span_not_only_the_first` (el tracto que alcanza lo suministrado mira todos los tramos que acaban después, no solo el primero: con los tramos que se corren a la izquierda ya no son disjuntos; con un tracto puesto a mano) y el recuento `combined` de `vcf::tests::the_writer_holds_unnormalized_supplied_changes_in_a_search` | Mueren: sin la combinación en el tramo de cada locus (la de integración, que `gps run` detiene con la red, y la búsqueda; `src/structural.rs` 5ed467159031 → 56fe172c7cfd → 5ed467159031); sin la red (`src/vcf.rs` fa713a9e5d71 → e5efd98cc312 → fa713a9e5d71); la red admite en el ancla cualquier alelo y no solo un SNP (→ 8156a150621f); la red no admite lo de dentro del cuerpo de una duplicación (24 pruebas de la puerta externa y de estructurales; `src/structural.rs` → 0ab845da8441); la red no admite el SNP del ancla (11 pruebas; → f6821f779084). Sobrevive, equivalente: la tanda que no crece cuando el cambio de delante acaba justo donde empieza el registro (`<` por `<=`; → 1db6dfa17699), explicado en `combined_starts`. *Verificación de la raíz:* mueren la red que busca zonas solo desde el inicio del registro (`src/structural.rs` 263da5ad4515 → f81bcbc7c04c → 263da5ad4515) y el tracto que mira solo el primer tramo (`src/run.rs` ec925e4847de → 0046cf99c82d → ec925e4847de); sobrevive, equivalente y explicado en `combined_starts`, llevar el inicio de la combinación solo al último locus de la tanda (→ 8245780fd3cb): su tramo cubre los de los demás y todos los usos toman la unión o el mínimo |
| 125 | `tests/external_gate.rs::an_unnormalized_insertion_aligned_inside_an_inverted_body_is_copied` (simbólica y explícita; el haplotipo entero y el `ALT`) | Muere: decidir sobre el cambio en bruto (`src/run.rs` 62a3e2df34ed → 337390d1f98c → 62a3e2df34ed). Sobrevive, sin poder ejercitarse: quitar la cota de abajo del corrimiento (→ 77483fbcfb01; lo que se corre hasta el principio del cuerpo ya lo anula el plan), dicho en su comentario |
| 126 | `structural::tests::dispersed_and_inverted_duplications_fit_only_where_they_can` (destino en la primera y la última base del origen, y justo detrás; deleción anclada en la última base del origen) | Mueren: el destino en la primera base del origen (`src/structural.rs` → 297ad6dfe37e), en la última (→ 65f293c84a8a) y la huella del origen sin su última base (→ 35f5b97c664c) |
| 127 | `tests/chain.rs::an_insertion_right_before_a_deletion_gives_no_empty_block` (el fichero entero y la verdad) | Muere: sin la guarda del bloque de longitud 0 (`src/chain.rs` 13ae01fc975d → 9b2364fa2224 → 13ae01fc975d) |

La guarda que deja a la copia portadora de un estructural sin `*` en él ya
no calla la incoherencia: detiene la escritura. No puede ejercitarse (la
red del caso 124 detiene antes el registro pequeño que la provocaría), y
quitarla no hace fallar ninguna prueba (`src/vcf.rs` fa713a9e5d71 →
99b77ca8505e → fa713a9e5d71); lo dice su comentario.

## Revisión de la versión 0.5.0: variantes pequeñas y microsatélites

Casos deducidos de la revisión adversarial del área de variantes pequeñas y
microsatélites (15 de noviembre de 2026).

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 128 | **Un *indel* en la primera tirada de una secuencia.** Sobre `AAAAC…`, `1 AA>A` y `1 A>AA` están normalizados (delante de la base 1 no hay adonde ir; así los deja `bcftools norm` y los escribe la verdad) y se aceptan en el TSV de sitios, el VCF de frecuencias y los cambios por copia; `3 AA>A` se rechaza mostrando `1 AA>A`, también con motivos de dos bases (`5 C>CAC` → `1 C>CAC`). Si la primera base es una N, sigue sin haber ancla | Revisión 0.5.0 | F1-SNV-05; caso 4 |
| 129 | **La verdad anclada en una N se relee como genotipos.** Con `GNAATCG…`, el genotipo `3 AA>A` (y `3 A>AA` en otra copia) sale en la verdad `2 NA>N,NAA`; dos cambios normalizados de una copia que juntos quitan una `A` de la tirada tras una N (`3 A>G` y `3 AG>A` sobre `NAAG…`) salen `1 NA>N`. Esa verdad, releída con `[snvs] genotypes`, da los mismos haplotipos y la misma verdad. Una N que algún `ALT` cambia, en otra base de `REF` o sin `ALT` se rechaza (decisión del responsable del 15/11/2026) | Revisión 0.5.0 | F1-SNV-07; caso 13; F1-SSR-02 |
| 130 | **El tramo de homocigosis mide un locus compuesto con todos sus sitios.** El locus de `12 A>G` y `12 ATG>A` ocupa las bases 12 a 14: un tramo de 1 a 12 o de 1 a 13 no lo iguala; uno de 1 a 14, sí | Revisión 0.5.0 | F1-IND-07 |
| 131 | **Un genotipo con `ALT` igual a `REF` se rechaza**, como en el TSV de sitios y el de cambios (antes entraba y contaba como copia nula) | Revisión 0.5.0 | F1-SNV-07 |

## Dónde está la prueba de cada caso de esta revisión

Cada mutación se hizo sobre una copia del árbol fuera de git, con su propio
directorio de compilación, y la huella SHA-256 (12 primeros caracteres) del
fichero antes, mutado y restaurado; se pasaron las pruebas de la biblioteca
y las de integración `supplied`, `cli` y `microsatellites`.

| # | Prueba | Mutaciones |
|---|---|---|
| 128 | `matrix::tests::an_indel_aligned_to_the_first_base_of_a_sequence_is_normalized` (TSV de sitios, con la N en la primera base) y `supplied::tests::indels_at_the_first_base_are_normalized_in_the_frequency_vcf_and_the_changes` | Mueren las dos: la deleción como en 0.5.0 (`src/matrix.rs` 54e207b3c56a → bb637e4ed168 → 54e207b3c56a) y la inserción como en 0.5.0 (→ 80097d32e6fe). Muere la del TSV de sitios: la primera base vale de ancla aunque sea una N (→ 8321fcb78028) |
| 129 | `tests/supplied.rs::a_truth_anchored_on_an_n_is_read_back_as_genotypes` (los dos registros escritos a mano, por la forma 2 y la 3; ida y vuelta) y `supplied::tests::a_genotype_vcf_admits_an_n_only_as_the_shared_anchor` | Mueren: la forma 2 sin la N de ancla, como en 0.5.0 (las dos; `src/supplied.rs` 60483b7d255e → 64e3da4c4dee → 60483b7d255e); un `ALT` puede cambiar la N (→ e2ae4c6f32e0); una N sin `ALT` (→ 42446882a82b); la N de ancla también en el VCF de frecuencias (→ c4cd3ffca003) |
| 130 | `inbreeding::tests::a_composite_locus_is_covered_with_all_its_sites` | Muere: el locus medido solo con su primer sitio, la mutación que sobrevivía en la revisión (`src/inbreeding.rs` 09065f515693 → 35e05b5fc79b → 09065f515693) |
| 131 | `supplied::tests::a_genotype_vcf_is_rejected_with_a_clear_message` (`C>C` y `CG>C,cg`) | Muere: sin el rechazo (`src/supplied.rs` 60483b7d255e → a84d4e0e83ce → 60483b7d255e) |

Además, sin caso límite propio:

- **Sin nada que generar no hace falta espectro** (`snps = 0`, `[snvs]`
  vacía o solo con `insertion_fraction`): `config::tests::the_frequency_spectrum_is_required_only_when_sites_are_drawn`
  y `tests/cli.rs::nothing_to_generate_needs_no_frequency_spectrum`. Mueren
  las dos con el espectro siempre obligatorio (`src/config.rs`
  f1dbc7035415 → e4f1c6374b46 → f1dbc7035415) y nunca obligatorio
  (→ e49964470e78).
- **`RUC` de los alelos de la referencia**: en
  `tests/microsatellites.rs::motif_copies_in_the_haplotype_equal_ruc`, la
  comparación de las copias con `GT = 0` era una identidad y se ha quitado
  (lo dice su comentario); la prueba cuenta ya solo alelos alternativos
  (675, 119 impuros) y sigue matando un `RUC` que cuenta solo las unidades
  puras (`src/vcf.rs` 38856b7aa574 → 782c31139858 → 38856b7aa574).

## Revisión de la versión 0.5.0: lecturas, orquestación y configuración

Casos deducidos de la revisión adversarial de las áreas de lecturas y ruido
técnico y de orquestación, configuración, lote y guía (15 de noviembre de
2026).

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 132 | **El segundo trozo de una quimera cuenta para la cobertura.** Con secuencias de 250, 249 y 251 pb, cobertura 200 y quimeras a tasa 1, de la de 249 no sale ningún primer trozo pero sí segundos trozos, que son el final de la molécula y salen en una lectura: no está en `zero_coverage_sequences` (antes sí). Decisión del responsable del 15/11/2026, opción (a) | Revisión 0.5.0 | F1-LEC-01 |
| 133 | **El final del tracto en la tabla de tartamudeo.** Un tracto impuro (`A×13 CC A×40`) cuyo microsatélite no tiene registro propio en la verdad: con `tract_end` la lectura se rehace (el paso cae en la tirada más larga dentro de `[tract_start, tract_end]`); con el final de la primera tirada, no. En tractos puros, `tract_end` es el final de la tirada. Decisión del responsable del 15/11/2026, opción (a) | Revisión 0.5.0 | F1-LEC-11 |
| 134 | **`gps run` con la salida estándar o la de errores cerradas.** Con cualquiera de las dos, o las dos, un escenario que avisa (1001 individuos) termina con código 0, completo y sin temporal; uno que falla, con código 1. Antes, pánico (código 101) y, con `stderr` cerrada, el temporal se quedaba | Revisión 0.5.0 | F1-LOT-01 |
| 135 | **Un enlace simbólico colgante como `--output`** es una salida que existe: error antes de simular, que dice que es un enlace, sin tocar el enlace ni su destino | Revisión 0.5.0 | F1-LOT-01 |
| 136 | **Un FASTA con marca de orden de bytes o con finales de línea solo CR** se rechaza con un mensaje que nombra el problema; una secuencia vacía de verdad, con LF o CRLF, no da la pista de los CR | Revisión 0.5.0 | F1-REF-02 |
| 137 | **Las comprobaciones de la configuración, del lote y de la línea de órdenes que ninguna prueba vigilaba** (29): identificadores de población y de individuo (`../x`, `a:b`), repeticiones, listas vacías, regiones, dominios de `[snvs]`, endogamia, ploidía 0, `[microsatellites]`, `[roh]`, la media de `[structural]`, una región que pasa del final de su secuencia, `--jobs` en `gps run`, `--config-base` en `gps batch`, un `batch.tsv` con otra cabecera y un directorio de escenario que aparece durante el lote | Revisión 0.5.0 | F1-LOT-01, F1-LOT-03 y la validación de cada sección |

## Dónde está la prueba de cada caso de esta revisión

Cada mutación se hizo sobre una copia del árbol fuera de git, con su propio
directorio de compilación, y la huella SHA-256 (12 primeros caracteres) del
fichero antes, mutado y restaurado; se pasaron las pruebas que dice cada
fila.

| # | Prueba | Mutaciones |
|---|---|---|
| 132 | `tests/reads_origin.rs::a_sequence_read_only_as_a_second_chimeric_piece_has_coverage` (exige una secuencia que solo sale como segundo trozo; medido: 276 parejas) | Muere: el segundo trozo no cuenta (`src/reads.rs` ccf77f060a47 → f6df1a544f7f → ccf77f060a47) |
| 133 | `tests/stutter_events.rs::the_tract_end_rebuilds_the_reads_of_impure_tracts_without_a_record` (la referencia de estrés del revisor, con su generador portado; la verdad sin registros; exige 50 parejas que no se rehacen con el final de la primera tirada; medido: 95 de 6248 con filas) y `tests/stutter_events.rs::without_errors_every_read_is_its_haplotype_with_the_published_steps` (`tract_end` igual al final de la tirada pura) | Mueren: `tract_end` con el final de la primera tirada (ccf77f060a47 → 4c6f70e34dac → ccf77f060a47), una base de más (→ 2ac37ef1b27f) y una de menos (→ f8447b7f1383), todas en `src/reads.rs` |
| 134 | `tests/cli.rs::a_closed_stdout_or_stderr_does_not_abort_a_run` | Mueren: la línea final con `print!` (`src/main.rs` 1a5ab93e9e58 → 81a1d120c17e → 1a5ab93e9e58), el aviso con `eprintln!` (`src/run.rs` 19ab9a14f3d7 → ca46e90bc2f8 → 19ab9a14f3d7) y el error con `eprint!` (`src/main.rs` → 26e2045cdac6) |
| 135 | `tests/cli.rs::a_dangling_symlink_as_output_is_refused_before_simulating` | Muere: la comprobación inicial siguiendo los enlaces (`src/run.rs` 19ab9a14f3d7 → c67a5e0cccfd → 19ab9a14f3d7) |
| 136 | `reference::tests::a_byte_order_mark_and_cr_only_line_ends_are_named` | Mueren: sin el mensaje de la marca (`src/reference.rs` 895fc76c111d → 460aa66390fe → 895fc76c111d), sin la pista de los CR (→ 28d4ba782891) y con la pista siempre (→ 27b7c59e760a) |
| 137 | `config::tests::every_remaining_guard_rejects_with_its_message` (24 filas), `tests/cli.rs::a_region_past_the_end_of_its_sequence_is_refused`, `tests/batch.rs::batch_arguments_are_checked`, `tests/batch.rs::a_summary_with_another_header_is_refused` y `tests/batch.rs::a_scenario_directory_that_appears_during_the_batch_is_left_alone` | Mueren las 29, una a una, con las mismas ediciones que la mutación conjunta del revisor: las 24 de `src/config.rs` (f73b75c1c870 → … → f73b75c1c870), la de `src/run.rs` (19ab9a14f3d7 → 5b36c101123f), las dos de `src/main.rs` (1a5ab93e9e58 → 91c9e7575165 y → 55459680f980) y las dos de `src/batch.rs` (a15c91228f0c → ecc222e20078 y → 52a549922d13) |

Además, sin caso límite propio:

- **Una N de la plantilla no gasta azar**, por los dos caminos de las
  calidades: una aserción más en
  `reads::tests::template_n_is_emitted_with_quality_zero_and_errors_never_create_n`.
  Mueren las dos mutaciones que sobrevivían en la revisión (`src/reads.rs`
  ccf77f060a47 → 4c1d70425eb6 y → d78be2d4841c).
- **El inserto sin masa representable va a la cota más cercana a la
  media**, por debajo y por encima del intervalo:
  `reads::tests::a_truncated_insert_far_in_the_tail_is_sampled_without_rejection`.
  Muere la cota más lejana (→ 4273000bc01a).
- **La cota del nombre de lectura con el inserto máximo en 1000 y
  quimeras**: `tests/cli.rs::with_the_maximum_insert_of_1000_the_junction_has_three_digits`.
  Muere la unión contada con las cifras del inserto máximo (→ 353b0d128b69).
- **El número de parejas solo cuenta las secuencias que alcanzan el inserto
  mínimo**: una aserción más en
  `tests/reads_origin.rs::zero_coverage_follows_the_pairs_that_came_out_and_not_the_reference_length`.
  Muere sumando todas (`src/run.rs` 19ab9a14f3d7 → d513c6006987).
- **`--output` repetida es un error de argumentos**:
  `tests/cli.rs::a_repeated_output_is_refused`. Muere con la última valiendo
  (`src/main.rs` 1a5ab93e9e58 → 6f6b10f531eb).
- **El sorteo de la longitud de inserto no pasa de la última con peso**
  (sospecha de la revisión). No se puede ejercitar: `open_unit` nunca da un
  sorteo igual al peso total, como explica el comentario de
  `draw_molecule`. `reads::tests::the_highest_word_draws_the_last_insert_length_that_fits`
  vigila el extremo, pero también pasa sin el tope (`src/reads.rs`
  ccf77f060a47 → 2ab475a2be59, sobrevive), y lo dice su comentario.

## Deuda menor de las entregas 9 y 11

Casos deducidos al saldar la deuda menor anotada al cerrar las entregas 9 y
11 (15 de noviembre de 2026).

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 138 | **Contaminación al azar con una población de un individuo que tiene donante indicado:** se acepta y se simula; el individuo recibe solo de su donante y, como donante, no da nada al azar (no tiene a nadie en su población). Si el individuo solo no tiene donante indicado, sigue siendo un error que nombra la población. Lo que da al azar un donante solo en su población es 0 (no `0 / 0`, que daría NaN y aceptaría cualquier suma). Ser donante indicado de otro no cuenta como tener donante indicado | Deuda E11 | F1-LEC-09, F1-LEC-10 |

## Dónde está la prueba de cada caso de esta tanda

Cada mutación se hizo sobre una copia del árbol fuera de git, con su propio
directorio de compilación, y la huella SHA-256 (12 primeros caracteres) del
fichero antes, mutado y restaurado.

| # | Prueba | Mutaciones |
|---|---|---|
| 138 | `config::tests::the_exchange_sections_are_validated` y `tests/hopping_contamination.rs::a_lone_individual_with_a_designated_donor_is_accepted_with_random_contamination` | Mueren: la regla anterior, dos por población siempre (las dos; `src/config.rs` a844d7531674 → 0ba4032aba4d → a844d7531674), mirar si hay algún donante indicado en vez del de los individuos de la población (la unitaria; → c62468025ff3) y sumar lo que da al azar sin receptores al azar, que da NaN (la unitaria; → 9080b9f059b6) |

Además, sin caso límite propio:

- **El retorno de carro de la lista de tramos no es redundante**: la
  lectura por líneas quita el de `\r\n`, pero no el de una última línea
  que acaba en `\r` sin `\n`. Lo vigila ahora
  `inbreeding::tests::a_listed_run_goes_from_base_one_closed_to_base_zero_half_open`.
  Mueren sin el recorte de los datos (`src/inbreeding.rs` 574fd1a5c079 →
  cdb36a66d38b → 574fd1a5c079) y sin el de la cabecera (→ 83c7c9db345f).
- **La búsqueda adversarial y el programa calculan la retención con la
  misma función**, `supplied::held_positions`. Muere sin retención
  (`src/supplied.rs` a692fd158996 → 3557c4b5c0dd → a692fd158996) y con el
  mínimo en vez del máximo (→ 614d49653341), en
  `vcf::tests::the_writer_holds_unnormalized_supplied_changes_in_a_search`
  y en la prueba nueva de punta a punta (abajo). Antes, quitar la retención
  del cálculo de `src/run.rs` no lo cazaba ninguna (447 pasan; `src/run.rs`
  19ab9a14f3d7 → 76d0c9c30349 → 19ab9a14f3d7).
- **La retención, de punta a punta** (caso 105):
  `tests/external_gate.rs::the_case_that_still_needs_the_hold_is_written_and_passes_the_gate`
  ejecuta `gps run` sobre el caso 10800 de la búsqueda, el único que sigue
  necesitando la retención desde la revisión de la versión 0.5.0, y exige
  sus siete registros y la puerta externa. Mueren, con «defecto interno:
  un registro normalizado en chr1:20 pisa uno ya escrito»: `src/run.rs`
  sin llamar a `supplied::held_positions` (1eb82b4c8eed → 86893fbcfe0c →
  1eb82b4c8eed), `src/run.rs` sin retener (→ aaa2b7578b62), la función sin
  retención (`src/supplied.rs` a692fd158996 → 3557c4b5c0dd →
  a692fd158996) y con el mínimo (→ 614d49653341). Antes de esta prueba, las
  dos de `src/run.rs` sobrevivían a la batería entera.
- **La cota del nombre por haplotipo, saturada**:
  `tests/cli.rs::the_read_name_bound_takes_each_sequence_with_its_own_length`
  exige ya que el más largo escrito mida 254. Mueren el fixture anterior,
  cobertura 3, que llegaba a 252 (`tests/cli.rs` d1eb8f4f9abb →
  86c52c84af76 → d1eb8f4f9abb), la cota en 253 (`src/reads.rs`
  ccf77f060a47 → c2e224e0f64a → ccf77f060a47) y la cota calculada con uno
  menos (→ 97bc9ba8f85f).

## Peticiones del estudio de evaluación (entrega 12)

Casos deducidos de las peticiones del estudio que evalúa llamadores con
poblaciones de `gps` (`design/planteamiento-peticiones-evaluacion-0.1.md`,
entrega 12, 4 de diciembre de 2026). Ninguno cambia la salida: fijan un
aviso nuevo y dos promesas de la guía.

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 139 | **El aviso del inserto compara la media esperada, no la pedida con los límites.** Con `insert_mean = 570`, `insert_sd = 100` y los límites por omisión, la media esperada (402,7) se aleja más de un 1 % y `gps run` avisa con las dos cifras; con 430 ± 20, dentro de los límites pero recortada por el borde (unos 424, un 1,3 %), también; con 420 ± 20 (un 0,6 %), no; con 40 secuencias de 500 pb y el inserto por omisión, la esperada es 347,35 (un 0,76 %) y no avisa, aunque la media de los nombres de lectura sí se aleja de 350; con 40 de 450 pb, 346,0 (un 1,1 %), y avisa: cada secuencia pesa con su longitud. El umbral es un 1 % de la media pedida, no de otra cifra. Sin lecturas, o si ninguna longitud con peso representable cabe, no hay aviso; con cobertura 0, sí | E12 | Peticiones 4 y 5; PE-4 (a); F1-LEC-01 |
| 140 | **El deslizamiento cuenta las unidades de una tirada en cualquier rotación del motivo.** En `(AC)×20 GC (AC)×20 AT (AC)×5` los alelos ganan o pierden `CA` al principio de la tirada central, `C(AC)×20A` (21 unidades), no de la primera (20 contadas en fase) | E12 | Petición 8; F1-SSR-03 |
| 141 | **La suma de SNP.** Sin variantes suministradas y sin sitios descartados por frecuencia 0 en todas las poblaciones (`counts.sites_dropped_all_zero = 0`), `counts.snps + counts.microsatellites.absorbed_sites` es lo pedido con `snps`, también con un tracto retirado (sus SNP siguen en `snps`). Un SNP suministrado que cae en un tracto entra en `absorbed_sites` | E12 | Petición 12; PE-12 (a) |

## Dónde está la prueba de cada caso de la entrega 12

Cada mutación se hizo sobre el árbol de trabajo, con la copia de seguridad
fuera de git (en el directorio temporal del estudio de evaluación,
`tmp/gps-e12/mut/`) y restaurada desde ella, con la huella SHA-256 (12
primeros caracteres) del fichero antes, mutado y restaurado.

| # | Prueba | Mutaciones |
|---|---|---|
| 139 | `run::tests::the_insert_warning_compares_the_expected_mean_not_the_limits`, `reads::tests::the_expected_insert_mean_weighs_each_length_like_the_sampler_table` y, de punta a punta con la verdad independiente de los insertos de los nombres de lectura, `tests/cli.rs::the_insert_warning_follows_the_expected_mean_of_the_read_names` (cinco escenarios: avisa con 570 y con 430, no con 420, con el inserto por omisión en 100 kb ni con 40 secuencias de 500 pb) | Mueren: comparar la pedida con los límites (la unitaria y la de punta a punta, que no avisa en 430; `src/run.rs` d22cdab0c20d → dff6b43fe67b → d22cdab0c20d), la media esperada sin el peso de las posiciones (las tres; la de punta a punta, porque la esperada del caso corto sale 350,0 frente a 347,4 ± 0,14 de los nombres; `src/reads.rs` a39bc92ca020 → 289c8fd1a63a → a39bc92ca020), las posiciones con una de menos (→ 7a4a4d819daa) y una de más (→ 191f34d85f5d) en la de la tabla, y el umbral del 2 % (la de punta a punta no avisa en 430; `src/run.rs` → 8bda4181d6ca) y del 0,5 % (avisa en el caso corto; → 759df9d121ea). *Tras la revisión de la entrega 12* (el fichero ya era otro, cbb5b8bb2af2): la de punta a punta gana un caso de 40 secuencias de 450 pb que avisa (346,0), y muere el aviso calculado con la suma de las longitudes como una sola secuencia, que antes sobrevivía a la batería entera (hallazgo M-1; `src/run.rs` cbb5b8bb2af2 → f4ebf9c06a99 → cbb5b8bb2af2); la unitaria gana dos casos con otros límites, y muere el umbral sobre el centro de los límites en vez de sobre la media pedida (→ 8a43bc1da7bf) |
| 140 | `tests/microsatellites.rs::slippage_counts_the_units_of_a_run_in_any_rotation_of_the_motif` (exige `RUS=AC`, alelos de los dos signos y cada `ALT` igual al tracto con `CA` añadidas o quitadas tras la `G`) | Muere: `stutter::longest_run` contando solo en fase (`src/stutter.rs` 773aa211167b → 4a4e6d81d6f1 → 773aa211167b; el alelo de +3 sale de la primera tirada) |
| 141 | `tests/microsatellites.rs::generated_snps_plus_absorbed_sites_are_exactly_the_requested_snps` (cinco semillas del caso del informe; exige que alguna retire un tracto y que todas absorban) y `tests/microsatellites.rs::a_supplied_snp_absorbed_by_a_tract_counts_in_absorbed_sites` | Mueren: contar cada sitio absorbido dos veces (las dos; `src/microsatellite.rs` 85f72fbf74ea → 2bedd738d559 → 85f72fbf74ea), contar un sitio absorbido de más por tracto retirado (la primera, por la semilla 2, la única que retira; → c91f36b3b256) y dejar lo absorbido en la matriz (las dos, pero **por un pánico** del escritor de la verdad, no por la suma: `src/vcf.rs`, «slice index starts at … but ends at …»; → 526bff52fe2b) |

## Peticiones del estudio de evaluación (entrega 14)

Casos de la lista de microsatélites (F1-VER-10), deducidos de las peticiones
9 y 10 del estudio que evalúa llamadores con poblaciones de `gps`
(`design/planteamiento-peticiones-evaluacion-0.1.md`, paso E14.1, 5 de
diciembre de 2026), **aprobados por el responsable el 05/12/2026** junto con
F1-VER-10; el 146, de la corrección de los linajes por locus que decidió
ese mismo día. Las filas se escriben con sus ocho columnas (`sequence
anchor start end motif reference_units fate absorbed_sites`) separadas por
blancos.

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 142 | **Tracto retirado.** El caso de la petición 9: un `(AC)×25` en 703-752 de una referencia suministrada y la deleción `701 GTA>G` al 30 %, que cruza su borde: una sola fila, `chr1 702 703 752 AC 25 retired 0` (`detected` 1, `loci` 0, `retired` 1); la verdad solo tiene la deleción. Sin la deleción, la misma fila con `locus`; con el SNP `713 A>G` al 30 % en su lugar, que cabe en el tracto, `locus` con `absorbed_sites` 1 (`absorbed_sites` 1 en `scenario.json`) | E14 | Petición 9; F1-SSR-05 |
| 143 | **Microsatélite fundido con una deleción que acaba en su ancla.** El caso de la petición 10: un `A×12` en 505-516 tras `TCCG` y la deleción `501 TCCG>T` al 100 %, que borra el ancla sin tocar el tracto (no lo retira ni se absorbe, caso 24): la fila `chr1 504 505 516 A 12 locus 0`, y el registro `501 TCCGAAAAAAAAAAAA`, cuya `POS` no es el `anchor` (es un fundido) y en cuyo `REF` el tracto ocupa las bases 5 a 16. La regla de la guía para un registro que solo lleva el microsatélite daría 15 unidades; `reference_units` dice 12 | E14 | Petición 10; F1-VER-02 |
| 144 | **Dos tractos pegados.** Un `(CA)×10` en 300-319 seguido de `A×12` en 320-331 (la `A` de la 319 es del primero): dos filas, `chr1 299 300 319 CA 10 locus 0` y `chr1 319 320 331 A 12 locus 0`. El `anchor` del segundo es la última base del primero y no es la `POS` de ningún registro: si una copia cambia alguno, los dos salen en un registro en la 299 con `RN=2` y `RUS=CA,A`, en el orden de las filas, con el segundo tracto en las bases 22 a 33 de su `REF` | E14 | Petición 10; casos 29 y 30 |
| 145 | **Secuencia sin tractos.** Con dos secuencias y tractos solo en una, ninguna fila de la otra; con `[microsatellites]` y ningún tracto detectado (`detected` 0), el fichero existe y solo tiene la cabecera | E14 | F1-VER-10 |
| 146 | **Linajes por locus con un tracto fijado por lo suministrado.** Dos individuos diploides (4 copias) y dos tractos; con un SNP de la forma 2 dentro del primero, que le fija los alelos, `slippage_lineages_per_locus` es 4 (los linajes del abanico del otro); hasta la 0.6.0 salía 2 (los 4 linajes entre los dos loci). Sin nada suministrado, 4; con los dos fijados, 0 | E14 | Decisión del responsable del 05/12/2026; F1-SSR-03 |

## Dónde está la prueba de cada caso de la entrega 14

Todas en `tests/tract_list.rs`, salvo la de `pvc`. Cada mutación se hizo
sobre el árbol de trabajo con la copia de seguridad fuera de git (en el
directorio temporal del estudio de evaluación, `tmp/gps-e14/mut/`),
ejecutando las pruebas de `tests/tract_list.rs` y `tests/detection_pvc.rs`,
y se restauró desde ella, con la huella SHA-256 (12 primeras cifras) antes,
mutada y restaurada; `src/run.rs` 19c8ba6dcc8a, `src/microsatellite.rs`
8b969837126b, `src/config.rs` 8179af68d827, `src/vcf.rs` 673b66d3b13d.
Tras restaurar, el fichero recibe hora nueva para que la compilación
siguiente no reutilice la mutada. Las mutaciones se repitieron todas tras la
revisión adversarial de la entrega 14, con las pruebas ya corregidas.

| # | Prueba | Discriminación |
|---|---|---|
| 142 | `the_list_names_the_retired_tract_of_request_9` (intacto, con la deleción y con el SNP absorbido; un segundo tracto intacto, `A×12` en 1454-1465, con su fila exacta en las tres variantes; el registro del SNP absorbido no es fundido) | Mueren: `start` en base 0 (→ 03d41c99c6f0), el ancla una base antes (→ ab7c7da1b3bf), `end` una de más (→ e30adf131370), todo `locus` (→ 7d7b63f2cc6a), el tracto retirado escrito como `locus` en `classify` (`src/microsatellite.rs` → e0ef21ef2c8f), el destino cambiado entre el primer tracto retirado y el primero que queda (→ 158fde92aceb) y los absorbidos de la fila siguiente (→ 88ef4e7f800d) |
| 143 | `the_list_locates_the_tract_of_a_record_fused_with_a_deletion_ending_at_its_anchor` (el tracto de la fila, en las bases 5 a 16 de `REF`, todas `A`; y la variante de un SNP en el ancla, `504 G>T`: `POS` en el ancla y `REF` sin alargar, fundido por la regla de F1-VER-10 y con `vcf_fused_records` 1) | Mueren las tres de coordenadas y el fundido contado solo con tres elementos (`src/vcf.rs` → d00504dcb601) |
| 144 | `two_glued_tracts_have_a_row_each_and_share_a_record` (`RN=2`, `RUS=CA,A`, el segundo en las bases 22 a 33, fundido por la regla y con `vcf_fused_records` 1; y la variante de la inserción `319 A>AG` justo entre los dos, que cabe en los dos y los retira: las dos filas `retired 0`) | Mueren las tres de coordenadas, las filas en orden inverso (→ 92b8ebdc8325), el retirado como `locus`, el fundido contado solo con tres elementos y la inserción entre los dos absorbida por el primero (`src/microsatellite.rs` → bffa94c1a657) |
| 145 | `a_sequence_without_tracts_gives_no_rows_and_no_tract_only_the_header` (tres secuencias, una sin tractos y otra con un tracto de 48,5 unidades; una referencia sin tractos; sin la clave y con `false`) | Mueren las de coordenadas, las unidades con división entera (→ a6e3e5f7800a; la única que la mata, por el 48,5), el orden inverso y `write_tracts` siempre publicado en `scenario.json` (`src/config.rs` → bb54d1bb3d48) |
| 146 | `slippage_lineages_per_locus_counts_only_the_loci_that_slip` | Mueren: el divisor de la 0.6.0, todos los loci (→ 1a6ff06e9307), y los absorbidos acumulados en vez de por tracto (`src/microsatellite.rs` → c5aa5cfb6f95) |
| F1-VER-10, recuentos y regla | `the_list_follows_the_detection_rule_and_the_counts` (juez propio de F1-SSR-01 y F1-SSR-02 sobre `reference.fa`; tres semillas; exige tractos retirados, absorbidos, cinco periodos y 300 tiradas puras juzgadas; y el juez del destino frente a la verdad, `judge_fates`: el `RN` de cada registro con `RUS` es el número de filas `locus` que contiene su `REF`, ningún registro sin `RUS` toca una fila `locus`, hay al menos 100 registros con `RUS` y algún tracto retirado tocado, y los fundidos con `RUS` según la regla no pasan de `vcf_fused_records`) | Mueren las de coordenadas, todo `locus`, el retirado como `locus`, los absorbidos acumulados, el orden inverso, el destino cambiado, los absorbidos de la fila siguiente y el fundido contado solo con tres elementos |
| F1-VER-10, más de 256 alelos | `a_tract_with_more_than_256_supplied_alleles_is_retired_in_the_list` (150 diploides en un `(AC)×60`, con 9 SNP por copia: `retired 0`; con 7, `locus 7`) | Mueren las de coordenadas, todo `locus`, los absorbidos de la fila siguiente y el tracto de más de 256 alelos no retirado (`src/microsatellite.rs` → 10eecf3deba8) |
| F1-VER-10, locus compuesto | `a_compound_locus_counts_its_sites_in_the_list` (`311 A>G` y `311 A>T`, un locus compuesto, y `321 A>G`: `locus 3`) | Mueren las de coordenadas, los absorbidos de la fila siguiente y los loci contados en vez de los sitios (`src/microsatellite.rs` → 6a85883c3305) |
| F1-VER-10, juez externo | `tests/detection_pvc.rs::the_tract_list_gives_the_loci_pvc_calls` (las listas de `pvc` frente al fichero, en los diez casos de interrupciones y el trozo de tomate) | Mueren las de coordenadas y el orden inverso |
| F1-VER-10, identidad | `the_list_changes_nothing_else_and_does_not_depend_on_the_threads` (con lecturas y haplotipos; 1 y 8 hilos; con y sin la clave) | Mueren `write_tracts` siempre publicado y la clave que cambia el abanico (una copia más de linajes con la clave, `src/run.rs` → c9f948b226d6, que mata también la 146) |

## Deuda del cierre de la versión 1.0 (entrega 15)

Casos de la entrega 15 del planteamiento del cierre
(`design/planteamiento-cierre-version-1-0.1.md`, 21 de diciembre de 2026),
con las decisiones PC-2 y PC-4 del responsable de ese día y las dos pruebas
que faltaban de la regla de los registros que se anulan.

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 147 | **Deleción que acaba en el ancla e inserción en el ancla, en una copia.** Delante de un `(AG)×12` en 208-231 (ancla `C` en la 207), una copia lleva `201 GTCTGTC>G`, que borra el ancla, y `207 C>CAG`. Con frecuencias (forma 1), con genotipos faseados (forma 2) y con cambios por copia (forma 3), la fila es `s1 207 208 231 AG 12 retired 0`, `counts.microsatellites.retired` es 1, la verdad no tiene registro de microsatélite y `bcftools consensus` rehace cada copia; hasta la 0.7.0 las formas 2 y 3 daban `locus 0` y el tracto deslizaba. Igual con un SNP en el ancla en lugar de la deleción; la inserción sola en el ancla se absorbe | E15 | PC-2; F1-SSR-05 |
| 148 | **Cero parejas.** Una secuencia de 260 pb con `insert_mean = 450` e `insert_sd = 1` (la longitud más corta con peso mide 412): ninguna pareja, y un aviso en `stderr` con la causa y las cifras; ningún fichero lo lleva. Con cobertura 0, con `--no-reads` o con una secuencia en la que cabe (500 pb, o una de 412 entre otras cortas), no hay aviso. En el lote, `gps: aviso en el escenario <id>: …`, solo del escenario corto | E15 | PC-4; F1-LEC-01 |
| 149 | **La regla de los registros que se anulan, mirada entera.** No se funden: sobre `TTGCATT`, ploidía 1, la copia 0 con `4 C>A` y la 1 con `3 G>GC` y `4 C>GC` (sus alelos miden más que el tramo); sobre `GGATCTCAGG`, las copias con `6 T>C`; `3 ATC>AG` y `6 T>CT`; y `3 ATC>G` (el alelo de la izquierda empieza por la base del tramo, pero no es su principio). Salen `3 G>GC` y `4 C>A,GC`, y `3 ATC>AG,G` y `6 T>C,CT` | E15 | Revisión adversarial del 20/12/2026; F1-VER-02, caso 18 |

## Dónde está la prueba de cada caso de la entrega 15

Cada mutación se hizo sobre el árbol de trabajo con la copia de seguridad
fuera de git (en el directorio temporal del implementador) y se restauró
desde ella, con la huella SHA-256 (12 primeras cifras) antes, mutada y
restaurada; tras restaurar, el fichero recibe hora nueva. Todas se
repitieron sobre el estado final de la entrega, antes de su revisión.

| # | Prueba | Mutaciones |
|---|---|---|
| 147 | `microsatellite::tests::a_copy_changing_the_anchor_and_inserting_on_it_retires_the_tract` (deleción y SNP en el ancla con la inserción: retirado; la inserción sola: absorbida) y, de punta a punta, `tests/external_gate.rs::a_deletion_ending_at_the_anchor_and_an_insertion_on_it_retire_the_tract_in_every_form` (las tres formas, con la puerta externa) | Mueren las dos: `classify` mirando solo el alelo de cada copia (`src/microsatellite.rs` 39c22bd53e5a → b4a7fe84218a → 39c22bd53e5a). Muere la de punta a punta: `gps run` sin pasar los cambios a `classify` (`src/run.rs` d2fcd9f78bda → dea598f41bf1 → d2fcd9f78bda) |
| 148 | `run::tests::the_zero_pairs_warning_fires_only_when_no_weighted_insert_fits` y, de punta a punta, `tests/cli.rs::the_zero_pairs_warning_goes_to_stderr_with_its_figures` (con el lote) | Mueren: el aviso con cobertura 0 (las dos; `src/run.rs` d2fcd9f78bda → a16538e5e525 → d2fcd9f78bda), el aviso mirando solo la primera secuencia (la unitaria; → 99327b9af492) y el aviso olvidado (la de punta a punta; → 713383de04d2) |
| 149 | `vcf::tests::contiguous_records_whose_alleles_are_longer_than_the_span_are_not_fused` y `vcf::tests::contiguous_records_whose_left_allele_only_shares_the_first_base_are_not_fused` | Muere cada una con su variante: la igualdad de longitudes escrita `>=` (`src/vcf.rs` 6a0ab2740caf → 7040d09d649f → 6a0ab2740caf; sale `4 C>A,CGC`) y el prefijo mirando solo la primera base (→ cffdff3776a2; sale `3 ATCT>AGCT,ATCC,GT`) |

## F por individuo con una beta (entrega 16)

Casos de la entrega 16 del planteamiento del cierre
(`design/planteamiento-cierre-version-1-0.1.md`), con la decisión PC-5 del
responsable del 21 de diciembre de 2026 (F1-IND-07, «F por individuo con
una beta»).

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 150 | **La beta sorteada es la pedida.** 20 000 F del sorteo, en tres juegos de parámetros con función de distribución exacta: `α = 2, β = 6` (`mean = 0.25`, `sd² = 0.1875 / 9`; variante BB), `α = 1, β = 4` (`mean = 0.2`, `sd² = 0.16 / 6`; BC, `P(F ≤ x) = 1 − (1 − x)⁴`) y `α = β = 0.5` (`mean = 0.5`, `sd² = 0.125`; BC, `P(F ≤ x) = (2/π) arcsin √x`). La media muestral, dentro de 5 errores típicos (`sd / √n`) de `mean`; la fracción de F por debajo de 0.1, 0.25, 0.5 y 0.75, dentro de 5 errores típicos binomiales de la función de distribución exacta (para `α = 2, β = 6`, `P(F ≤ x) = P(Binomial(7, x) ≥ 2)`). Cotas escritas en la prueba, no a ojo | E16 | F1-IND-07 |
| 151 | **Desviación nula.** `mean = 0.3, sd = 0`: todos los individuos con F = 0.3 exacta, sin gastar azar; haplotipos, verdad y lecturas idénticos a los de `uniform` con `min = max = 0.3` | E16 | F1-IND-07 |
| 152 | **Límites.** `mean` 0, 1 o negativa; `sd` negativa o no finita; `sd² = mean × (1 − mean)` exacto (`mean = 0.5, sd = 0.5`); `min` con `beta`; `mean` con `uniform`; falta `sd`: cada uno, error de configuración que nombra la población y la condición o la clave | E16 | F1-IND-07 |
| 153 | **Desviación cerca de su máximo.** `mean = 0.5, sd = 0.4999` (`α = β ≈ 0.0002`): todas las F en `[0, 1]`, ninguna `NaN`, y `gps run` termina | E16 | F1-IND-07 |
| 154 | **Identidad y reproducibilidad.** Con la uniforme, la salida de la 0.8.0 byte a byte salvo la versión (huella ya fijada en las pruebas); con la beta, mismos bytes con 1 y 8 hilos; la F de `individuals[].inbreeding` es la que usa el sorteo de genotipos; añadir un individuo no cambia la F de los demás | E16 | F1-IND-07 |


## Dónde está la prueba de cada caso de la entrega 16

Cada mutación se hizo sobre una copia del árbol de trabajo (fuera de git,
en el directorio temporal del implementador, con su propio directorio de
compilación), con la huella SHA-256 (12 primeras cifras) antes, mutada y
restaurada.

| # | Prueba | Mutaciones |
|---|---|---|
| 150 | `inbreeding::tests::the_drawn_beta_is_the_requested_one` (20 000 F por el camino de `gps run`, tres juegos, media y función de distribución a menos de 5 errores típicos, cotas calculadas en la prueba), `inbreeding::tests::mean_and_sd_become_the_beta_parameters` (el paso a `α` y `β`, con el ejemplo de la especificación) y `inbreeding::tests::cheng_variant_and_orientation_follow_the_paper` (la variante y la orientación, con dos uniformes fijas y el valor calculado con las fórmulas del artículo) | Mueren las dos primeras: `ν` sin el `− 1` (`src/inbreeding.rs` 7cc0f758e0ef → 63441a41c89e → 7cc0f758e0ef) y `α` y `β` intercambiados (→ 6f1ff480da1e). Mueren la primera y la tercera: BB también con los dos parámetros por debajo de 1 (`src/rng.rs` 656bbc0eecf0 → 6fe106b08e94 → 656bbc0eecf0), siempre BC (→ ce7f69915606) y la salida de BB orientada al revés (→ 12cc7625e8e7). BB con un parámetro por encima de 1 (`(1, 4)` pasa a BB, → 19d5d4608412) solo lo caza la tercera: con 20 000 F, BB en la frontera no se distingue de BC |
| 151 | `inbreeding::tests::a_zero_sd_gives_the_mean_without_drawing` (sin leer ninguna palabra) y, de punta a punta, `tests/private.rs::a_beta_with_zero_sd_is_the_fixed_uniform` (haplotipos, verdad y lecturas iguales a los de la uniforme con `min = max = 0.3`) | Mueren las dos: `sd = 0` sorteando una uniforme (`src/inbreeding.rs` 7cc0f758e0ef → 330d8bd9ba28 → 7cc0f758e0ef). `sd = 0` gastando una palabra y devolviendo `mean` (→ a0e1c8b94425) solo lo caza la unitaria: el flujo `inbreeding` solo sirve para la F, así que de punta a punta no se ve (dicho en la prueba) |
| 152 | `config::tests::the_beta_individual_inbreeding_is_validated` (cada límite y cada clave, con la población nombrada) y, de punta a punta, `tests/private.rs::a_beta_out_of_its_limits_stops_the_run` | Muere la unitaria sin el límite de `mean` (`src/config.rs` 79464b0c1c4e → 4a704d9dd911 → 79464b0c1c4e), sin el de `sd` (→ 54568e131f52), con las claves del otro modelo admitidas (→ 674dcbb8fbb3), con la falta de una clave admitida (→ d96dfdf2fcd7) y con los parámetros de la beta cruzados en `scenario.json` (→ 35f17e54ee21, que mata también la de punta a punta del caso 151). Mueren las dos sin `sd² < mean × (1 − mean)` (→ bf4fc98595ca) |
| 153 | `inbreeding::tests::a_sd_near_its_maximum_gives_valid_inbreeding` (4000 F con `sd = 0.4999` y el sorteo con parámetros de 10⁻³⁰⁰ a 10³⁰⁰) y, de punta a punta, `tests/private.rs::a_beta_with_sd_near_its_maximum_runs_and_gives_valid_inbreeding` | Mueren las dos con `W` sin acotar al desbordar (`src/rng.rs` 656bbc0eecf0 → e482581c7324 → 656bbc0eecf0). La fórmula de BB sin reescribir (`2ab` desborda con parámetros enormes) deja colgada la unitaria (`src/rng.rs` 656bbc0eecf0 → 1e2c771667a9 → 656bbc0eecf0; parada a los 240 s): la prueba no termina en vez de fallar, pero no pasa |
| 154 | Identidad con la uniforme: `tests/chimeras.rs::without_chimeras_or_with_rate_zero_the_output_is_that_of_entrega_7` (huellas congeladas de un escenario con la F uniforme) y `tests/private.rs::without_the_new_options_the_output_is_that_of_entrega_6b`. La F anotada es la usada: `tests/private.rs::each_individual_follows_its_published_inbreeding` (uniforme y beta). Añadir un individuo: `tests/private.rs::adding_an_individual_changes_nothing_of_the_others` (uniforme y beta). 1 y 8 hilos: `tests/private.rs::the_new_options_give_identical_bytes_with_one_and_eight_threads` (la población B, con la beta) | Muere la de las huellas con la uniforme de otro flujo (`src/inbreeding.rs` 7cc0f758e0ef → ab10368b569c → 7cc0f758e0ef). Muere la de la F anotada si `scenario.json` anota la F de otro individuo (`src/run.rs` 99081655f7bf → 59007afd36cf → 99081655f7bf) y si, con la beta, anota `mean` (→ fafaed398e78). Muere la de añadir un individuo si el flujo depende del tamaño de la población (`src/inbreeding.rs` 7cc0f758e0ef → 29d35c666a23 → 7cc0f758e0ef) |

**Mutaciones del sorteo que sobreviven** (revisión adversarial de la
entrega 16, 21/12/2026), sobre `src/rng.rs` de una copia: quitar el
rechazo rápido `≥ k1` de la variante BC y el atajo `s > t` de la BB son
**equivalentes** (300 000 sorteos en siete juegos de parámetros dan la
salida idéntica: son atajos de la prueba exacta); `delta = 1 + a` en la BC
solo cambia la salida en (0.9, 0.9), dentro del ruido. Las otras siete del
revisor mueren. `sd = -0.0` se anota como `0.0`: lo comprueba
`config::tests::the_beta_individual_inbreeding_is_validated`.

## Correcciones de la revisión de cierre de la 1.0 (entrega 17)

Casos de los dos hallazgos medios de la revisión de cierre de la 1.0
(22 de diciembre de 2026): el de los microsatélites (área A1) y el del
lote (área C).

| # | Caso | Entrega | Fuente |
|---|---|---|---|
| 155 | **Inserción pegada al ancla de un tracto, sin tocarlo.** Un `(CT)×9` en 31-48 (ancla `C` en la 30) con `26 TCACC>T` en una copia (acaba en el ancla) y `28 A>ACCC` en otra (delante de la tirada `C29 C30 C31`); y un `(AC)×13` en 28-53 (ancla `A` en la 27) con `26 CA>C` y `26 C>CAAA` en la misma copia. Ningún cambio toca el tracto: en las tres formas queda como `locus 0` y desliza igual; la verdad de la forma 3 releída como genotipos deja el mismo destino. Hasta la 0.9.0 las formas 2 y 3 lo retiraban: el alelo de la copia, recortado empezando por el principio, dejaba la inserción pegada al tracto. Y lo que no es esa inserción se sigue juzgando como se aplica: con `6 CCA>C` y `6 C>CA` en una copia delante de un `(CA)×8` con ancla `C`, el alelo `CCA>CA` borra una `C` dentro del tracto y se absorbe (alineado a la izquierda borraría el ancla); un registro de la forma 2 sin normalizar `30 CCT>CT` delante del `(CT)×9`, igual. Y la inserción ambigua no decide: con `5 ATT>A` y `5 A>AATT` en una copia delante de un `T×9` con ancla `A`, los dos cambios caben y el alelo `ATT>AATT` (una `A` insertada, dentro o delante del ancla según se alinee) se absorbe | E17 | Revisión de cierre, M1 del área A1; F1-SSR-05, F1-SNV-09, caso 23 |
| 156 | **Lote cortado mientras borra los escenarios que hay que rehacer.** El directorio de un escenario cambiado no puede quedar a medio borrar con su nombre mientras `batch.tsv` lo sigue dando por `complete`: se aparta a `lote/.work` con un renombrado y se borra allí. Con un subdirectorio sin permiso de escritura dentro del escenario (el borrado falla a medias, de forma determinista), el lote termina bien y rehace el escenario; al deshacer el cambio, lo rehace otra vez idéntico al primero | E17 | Revisión de cierre, M1 del área C; F1-LOT-03 |

## Dónde está la prueba de cada caso de la entrega 17

Cada mutación se hizo sobre una copia del árbol de trabajo (fuera de git,
en el directorio temporal del implementador, con su propio directorio de
compilación), con la huella SHA-256 (12 primeras cifras) antes y mutada, y
restaurada desde la copia de seguridad.

| # | Prueba | Mutaciones |
|---|---|---|
| 155 | `microsatellite::tests::an_insertion_next_to_the_anchor_in_a_fixed_locus_does_not_touch_the_tract` (los dos casos: el alelo recortado por el principio cae en el tracto, alineado a la izquierda no; el tracto queda, sin absorber, y desliza), `microsatellite::tests::an_ambiguous_allele_defers_to_its_written_changes`, `microsatellite::tests::a_deletion_in_a_run_reaching_the_tract_is_judged_as_applied` y, de punta a punta, `tests/external_gate.rs::an_insertion_next_to_the_anchor_leaves_the_tract_sliding_in_every_form` (las tres formas, con la puerta externa, recuentos iguales, la ida y vuelta y la deleción sin normalizar de la forma 2) | Sobre `src/microsatellite.rs` (95b2e567b3c8): sin el caso de la inserción ambigua, como hasta la 0.9.0 (→ 216e1e6aeb9a), mueren la primera y la de punta a punta; la inserción ambigua contada como fuera (→ 791faa1b5111), muere la segunda; contada como dentro (→ 04b9d1c961a6), la primera y la de punta a punta; todo cambio medido alineado a la izquierda (→ bc6c6f38136d), que fue el primer arreglo del implementador y lo descartó la búsqueda diferencial, mueren la segunda, la tercera y la de punta a punta (con «defecto interno: dos cambios de la misma copia se pisan») |
| 156 | `tests/batch.rs::a_stale_scenario_that_cannot_be_fully_deleted_is_moved_aside_and_redone` | Muere: borrar el obsoleto en su sitio, como hasta la 0.9.0 (`src/batch.rs` c55fe893220b → 65b91b40616b; el lote sale con «no se puede borrar … Permission denied»). Con privilegios de administrador el permiso no impide borrar y la prueba no puede fallar por esto (lo avisa) |
