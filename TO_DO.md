# Pendientes para más adelante

Asuntos decididos como aplazados por el responsable. Las decisiones vigentes
están en `design/especificaciones-funcion-1-0.1.md`.

- **Recuentos de `scenario.json` con cambios que se anulan en registros
  distintos** (entrega 4). Con la forma 2 sin normalizar, una inserción y una
  deleción de una copia en loci distintos que juntas dan la referencia (por
  ejemplo `11 A>ATG` y `13 GTG>G`) dejan la verdad bien (`0|0`), pero
  `net_null_copies` no cuenta esa copia y `alternate_alleles_per_copy` le
  cuenta dos alelos. Arreglarlo exige contar sobre los registros escritos y no
  sobre los loci, lo que cambia el recuento en todos los escenarios. Anotado
  el 9 de noviembre de 2026.

- **Copias de una duplicación en tándem que difieren entre sí** (entrega
  6b, entre la 6 y la 7, decidido por el responsable el 10/11/2026). En
  la entrega 6 la duplicación copia la región con las variantes de esa
  copia, y las dos copias salen idénticas. El responsable
  quiere que puedan divergir (mutaciones propias en la copia añadida), como
  una ampliación de los estructurales. Solo es representable en el VCF en las
  duplicaciones con secuencia explícita (hasta 1000 pb), metiendo la base
  distinta en el alelo insertado; en las simbólicas solo lo vería el FASTA
  de haplotipos. Anotado el 10 de noviembre de 2026.

- **`*` o 0 dentro de una repetición** (entrega 6, hallazgo menor de la
  revisión). El programa decide si una copia lleva `*` con las coordenadas
  internas del sitio de la matriz, no con las del registro ya normalizado.
  Dentro de una tirada, una copia cuya deleción pequeña el escritor alinea a
  la izquierda puede salir con 0 en un registro cuya `POS` ya no tiene (por
  ejemplo `2317 ATT>T` y una inserción anclada en 2318). La secuencia es la
  misma y `bcftools consensus` reconstruye bien la copia; lo que no cumple
  es la letra de la regla «`*` si perdió la base de `POS`». Arreglarlo
  exige decidir el `*` sobre los registros escritos. Anotado el 10 de
  noviembre de 2026.
