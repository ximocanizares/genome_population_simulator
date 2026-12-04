# Pendientes para más adelante

Asuntos decididos como aplazados por el responsable. Las decisiones vigentes
están en `design/especificaciones-funcion-1-0.1.md`.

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

## Deuda abierta

- **Cero parejas sin aviso** (revisión de la entrega 12, 04/12/2026). Si
  ninguna longitud de inserto con peso representable cabe en ninguna
  secuencia (por ejemplo, una secuencia de 260 pb con `insert_mean = 450` e
  `insert_sd = 1`), no sale ninguna pareja y el aviso del inserto no salta,
  porque no hay media esperada que comparar. Solo lo dice
  `counts.zero_coverage_sequences`. Pendiente de decidir si merece un aviso
  propio; no se ha arreglado.

## Aceptado, no se corrige

Deuda menor de la revisión de cierre, de las entregas 9 a 11 y de la
revisión adversarial de la versión 0.5.0 que se queda como está (decidido
por el responsable el 15/11/2026, al repasar la deuda menor). Ninguna escribe
nada falso. Cada una lleva su motivo; si el motivo deja de valer, se reabre.

### Decisiones ya tomadas o coherentes así

- **La puerta de rendimiento de la integración continua es muy holgada**
  (revisión de cierre, observación C-15): R0 gasta unos 5 s de CPU de un
  umbral de 20 y 6 MB de 100; R2, unos 2 s de 120. Caza una regresión
  grosera, no una del 50 %. La compensa la comparación de las filas del
  banco en cada entrega, con tolerancia del 20 % (`CLAUDE.md`, sección 4;
  responsable, 14/11/2026).
- **Los números con signo `+` se aceptan** en todas las listas (estructurales,
  tramos de homocigosis y las tres formas de lo suministrado), porque se leen
  igual. Rechazarlo en una sola sería incoherente (revisión de la 0.5.0).
- **Un FASTA con marca de orden de bytes se rechaza** con un mensaje propio.
  Aceptarlo sería una decisión nueva (revisión de la 0.5.0).
- **Que el reparto al azar siga contando al receptor indicado solo lo
  vigila una prueba unitaria** (entrega 11). De punta a punta, con las
  parejas de las pruebas de integración, contar o no contarlo queda dentro
  del ruido; el revisor lo comprobó a mano con 3000 parejas por individuo y
  está bien.

### Arreglarlo cuesta más de lo que aporta

- **Se anula de más con lo suministrado combinado** (revisión de la 0.5.0).
  El tramo que extiende una combinación de cambios de una copia es del
  locus, no de la copia: otra copia sin esa combinación, con un estructural
  en ese tramo, también pierde su cambio. Es coherente con «el mayor
  registro posible» (F1-EST-06), y lo anulado tampoco entra en el haplotipo,
  así que la salida es coherente. Arreglarlo exige tocar el escritor de la
  verdad donde estaba el grave de esa revisión.
- **La matriz generada nunca sortea una deleción anclada en la base 1 de una
  tirada inicial** (revisión de la 0.5.0). Sesgo diminuto; corregirlo
  cambiaría los bytes de lo generado con la misma semilla.
- **El chain alinea por separado los cambios de una copia que se
  combinan** (entrega 10). Cuando varios cambios de una misma copia se
  combinan (por ejemplo, con la forma 2, `58 TTT>T` y `62 T>TT`, que la
  verdad funde en `54 GT>G`), la verdad escribe su combinación normalizada y
  el chain los muestra uno a uno. Los dos describen el mismo haplotipo;
  solo cambia dónde caen los huecos. Está dicho en F1-VER-09 y en la guía.
- **La huella de la verdad no cubre la compresión** (entrega 9). Para
  neutralizar la versión, las pruebas de identidad toman la huella de la
  verdad descomprimida. Un cambio involuntario en cómo se comprime
  `truth.vcf.gz` lo cazan la puerta externa (`bcftools` y `tabix` leen el
  fichero) y la reproducibilidad byte a byte.
- **Sin tope de memoria para los estructurales** (revisión de la 0.5.0): la
  guía avisa del consumo con medias y longitudes muy grandes, pero no hay un
  error claro antes de agotar la memoria. Ponerlo exige elegir un límite,
  que sería una decisión de diseño nueva.

### Protecciones sin prueba y casos no observados

- **Protecciones que ninguna prueba ejercita,** dichas en sus comentarios;
  quitarlas no hace fallar nada:
  - el tope por el inicio en bruto del locus que llega, en el escritor de
    la verdad (entrega 9);
  - la cuenta como suministrada de un microsatélite que tomó sus alelos de
    lo suministrado sin ningún sitio suministrado en el registro
    (entrega 9);
  - el tope del sorteo del inserto en la última longitud con peso (revisión
    de la 0.5.0);
  - la comprobación de la copia portadora de un estructural con `*`: la
    comprobación final del escritor para antes el registro que la provocaría
    (revisión de la 0.5.0).
- **La retención de la escritura por los cambios por copia (forma 3) no la
  sostiene ninguna prueba propia** (tanda de deuda menor, 15/11/2026). El
  único caso conocido que necesita la retención se arregla reteniendo por
  cualquiera de las dos formas, así que retener solo por los genotipos
  (forma 2) pasa la batería entera. La sostiene la decisión del 14/11/2026
  (caso límite 115); no se ha buscado un caso que solo la forma 3 resuelva.
- **Copia nula solo con variantes generadas o privadas** (entrega 9). Si una
  copia quedara como la referencia en un registro sin microsatélite y sin
  nada suministrado, se le restarían sus loci de
  `alternate_alleles_per_copy`, pero no se contaría en ningún campo de
  `scenario.json`. Ninguna búsqueda lo ha encontrado.
