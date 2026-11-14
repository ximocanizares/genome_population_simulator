# Pendientes para más adelante

Asuntos decididos como aplazados por el responsable. Las decisiones vigentes
están en `design/especificaciones-funcion-1-0.1.md`.

## Deuda menor anotada en la revisión de cierre

Hallazgos menores de la revisión de cierre (13/11/2026) que no se
corrigieron; ninguno escribe nada falso. Reunidos aquí por el responsable el
14 de noviembre de 2026. Los demás se corrigieron en la entrega 9.

- **La puerta de rendimiento de la integración continua es muy holgada**
  (observación C-15): R0 gasta unos 5 s de CPU de un umbral de 20 y 6 MB de
  100; R2, unos 2 s de 120. Caza una regresión grosera, no una del 50 %. Se
  queda así: la compensa la comparación de las filas del banco en cada
  entrega, con tolerancia del 20 % (`CLAUDE.md`, sección 4; responsable,
  14/11/2026).

## Deuda menor de la entrega 9

Anotada por el agente raíz al cerrar la entrega 9 (14/11/2026). Ninguna
escribe nada falso.

- **La huella de la verdad ya no cubre la compresión.** Para neutralizar la
  versión, las pruebas de identidad toman la huella de la verdad
  descomprimida. Un cambio involuntario en cómo se comprime `truth.vcf.gz`
  no lo caza ninguna huella; sí lo cazan la puerta externa (`bcftools` y
  `tabix` leen el fichero) y la reproducibilidad byte a byte.
- **La búsqueda adversarial corta repite el cálculo de la retención.** La
  búsqueda que corre con las pruebas calcula por su cuenta hasta dónde se
  retiene la escritura, igual que `src/run.rs`. Si uno cambia y el otro no,
  la búsqueda deja de probar lo que hace el programa.
- **Protecciones que ninguna prueba ejercita.** Dos, dichas en sus
  comentarios: el tope por el inicio en bruto del locus que llega, en el
  escritor de la verdad, y la cuenta como suministrada de un microsatélite
  que tomó sus alelos de lo suministrado sin ningún sitio suministrado en
  el registro. Quitar cualquiera de las dos no hace fallar nada.
- **Copia nula solo con variantes generadas o privadas.** Si una copia
  quedara como la referencia en un registro sin microsatélite y sin nada
  suministrado, se le restarían sus loci de `alternate_alleles_per_copy`,
  pero no se contaría en ningún campo de `scenario.json`. Ninguna búsqueda
  lo ha encontrado.
- **La prueba de la cota del nombre de lectura no llega al borde.** El
  nombre más largo que escribe mide 252 caracteres frente a una cota de
  254.

## Después de la función 1

Ampliaciones que la especificación deja «para más adelante», reunidas aquí
al cerrar la función 1 (responsable, 13/11/2026, E8-8). Ninguna impide dar la
función 1 por publicable.

- **Releer como entrada una verdad con estructurales** (F1-EST-06): hoy la
  lectura de genotipos suministrados rechaza el alelo `*` y los alelos
  simbólicos.
- **Translocaciones** (F1-EST-07; especificación, sección 14).
- **`SVTYPE` y `END`, obsoletos en VCF 4.5.** La verdad los escribe en los
  estructurales; el estándar los declara obsoletos. No impide nada hoy.
  Anotado el 14 de noviembre de 2026 al comprobar `INVDUP` contra el
  estándar.

## Deuda menor de la entrega 10

Anotada por el agente raíz al cerrar la entrega 10 (14/11/2026). Ninguna
escribe nada falso.

- **El chain alinea por separado los cambios de una copia que se
  combinan.** Cuando varios cambios de una misma copia se combinan (por
  ejemplo, con la forma 2, `58 TTT>T` y `62 T>TT`, que la verdad funde en
  `54 GT>G`), la verdad escribe su combinación normalizada y el chain los
  muestra uno a uno. Los dos describen el mismo haplotipo; solo cambia
  dónde caen los huecos. Está dicho en F1-VER-09 y en la guía. Alinearlos
  juntos es una alternativa no hecha; si se quiere, decide el responsable.
- **Tractos impuros copiados invertidos por una duplicación dispersa.** En
  11 de 275 000 parejas, el juez propio del revisor no pudo deducir dónde
  acaba el tracto; no se reprodujo como defecto.

## Deuda menor de la entrega 11

Anotada por el agente raíz al cerrar la entrega 11 (15/11/2026). Ninguna
escribe nada falso.

- **Que el reparto al azar siga contando al receptor indicado solo lo
  vigila una prueba unitaria.** De punta a punta, con las parejas de las
  pruebas de integración, contar o no contarlo queda dentro del ruido; el
  revisor lo comprobó a mano con 3000 parejas por individuo y está bien.
- **Con contaminación al azar se siguen exigiendo dos individuos por
  población** aunque todos los de una población tengan donante indicado.
  Es la regla menor aprobada; más estricta de lo necesario en ese caso.
- **Quitar el retorno de carro en la lista de tramos es redundante**: la
  lectura por líneas ya lo quita. Quitarlo no cambia nada (mutación
  equivalente de la raíz).
