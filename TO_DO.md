# Pendientes para más adelante

Asuntos decididos como aplazados por el responsable. Las decisiones vigentes
están en `design/especificaciones-funcion-1-0.1.md`.

## Deuda publicada de la función 1

- **Recuentos de `scenario.json` con cambios que se anulan en registros
  distintos** (entrega 4). Con la forma 2 sin normalizar, una inserción y una
  deleción de una copia en loci distintos que juntas dan la referencia (por
  ejemplo `11 A>ATG` y `13 GTG>G`) dejan la verdad bien (`0|0`), pero
  `net_null_copies` no cuenta esa copia y `alternate_alleles_per_copy` le
  cuenta dos alelos. Arreglarlo exige contar sobre los registros escritos y no
  sobre los loci, lo que cambia el recuento en todos los escenarios y las
  huellas congeladas de las pruebas de identidad de las entregas 6b, 7, 7b y
  7c. Anotado el 9 de noviembre de 2026. **Se publica como limitación en la
  guía de uso y no se corrige en la función 1** (responsable, 13/11/2026,
  planteamiento de la entrega 8, E8-8).

## Deuda menor anotada en la revisión de cierre

Hallazgos menores de la revisión de cierre (13/11/2026) que no se
corrigieron; ninguno escribe nada falso. Reunidos aquí por el responsable el
14 de noviembre de 2026.

- **Nombres de lectura de más de 254 caracteres** (hallazgo B-6). Con
  identificadores de individuo o de secuencia muy largos, el nombre de
  lectura pasa del límite de SAM y `samtools` lo rechaza. La guía lo avisa
  (sección 5.3), pero `gps` no da un error previo: acotarlo exactamente
  exige conocer antes de simular las cifras de posición y de número de
  pareja, que crecen con los estructurales. La parte segura sería rechazar
  cuando los identificadores, por sí solos, ya superan el límite.
- **`coverage` y `--threads` sin tope.** No reservan memoria en proporción a
  su valor; solo cuestan tiempo y disco.
- **La puerta de rendimiento de la integración continua es muy holgada**
  (observación C-15): R0 gasta unos 5 s de CPU de un umbral de 20 y 6 MB de
  100; R2, unos 2 s de 120. Caza una regresión grosera, no una del 50 %.
- **Un supuesto del escritor de la verdad sin demostración formal**
  (corrección de la revisión de cierre, área de estructurales y VCF): que un
  registro fundido nunca llega más a la izquierda que el sitio más alineado
  de sus partes. Una búsqueda al azar de 200 000 matrices no encontró
  contraejemplo. Si fallara, `gps` se detiene con «defecto interno» sin
  escribir nada falso.

## Después de la función 1

Ampliaciones que la especificación deja «para más adelante», reunidas aquí
al cerrar la función 1 (responsable, 13/11/2026, E8-8). Ninguna impide dar la
función 1 por publicable.

- **Contaminación con un donante indicado por receptor** (entrega 7c,
  F1-LEC-09). Hoy cada receptor recibe parejas de todos los demás individuos
  de su población; un donante fijo con una fracción conocida es el caso que
  prueba las herramientas de identidad entre muestras. Aplazado por el
  responsable el 12 de noviembre de 2026.
- **BAM colocado sin mapeador**, la primera ampliación tras la función 1
  (decisión D9; especificación, sección 14).
- **Releer como entrada una verdad con estructurales** (F1-EST-06): hoy la
  lectura de genotipos suministrados rechaza el alelo `*` y los alelos
  simbólicos.
- **Lista explícita de tramos de homocigosis** (F1-IND-06).
- **Un campo que marque la orientación de una duplicación simbólica**
  (F1-EST-08): hoy solo la recoge el FASTA de haplotipos.
- **Translocaciones** (F1-EST-07; especificación, sección 14).
- **Publicar el tartamudeo lectura a lectura** (F1-LEC-02, punto 10; opción
  (c) del hallazgo C-3 de la revisión de cierre): un campo más en el nombre
  de lectura o un TSV por individuo con la pareja, el locus y los pasos, para
  saber qué lecturas tartamudean también en un escenario con errores. Hoy
  hay que repetirlo con `errors = false` (vale con las calidades variables)
  o alinear cada lectura con su haplotipo. Aplazado por el responsable el
  13 de noviembre de 2026.
