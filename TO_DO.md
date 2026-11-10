# Pendientes para más adelante

Asuntos decididos como aplazados por el responsable. Las decisiones vigentes
están en `design/especificaciones-funcion-1-0.1.md`.

- **Estructurales que se solapan con variantes pequeñas** (decisión abierta
  DA-2 de la especificación). Una deleción u otro cambio estructural en una
  copia puede cubrir sitios con SNP, *indels* o microsatélites de esa misma
  copia o, sobre todo, de otras copias e individuos. Hay que decidir cómo se
  representa en la verdad (opciones y recomendación en la especificación; la
  recomendada es el alelo `*` de VCF 4.5 entre copias). Decidir antes de la
  entrega 6. Aplazado el 9 de noviembre de 2026.

- **Recuentos de `scenario.json` con cambios que se anulan en registros
  distintos** (entrega 4). Con la forma 2 sin normalizar, una inserción y una
  deleción de una copia en loci distintos que juntas dan la referencia (por
  ejemplo `11 A>ATG` y `13 GTG>G`) dejan la verdad bien (`0|0`), pero
  `net_null_copies` no cuenta esa copia y `alternate_alleles_per_copy` le
  cuenta dos alelos. Arreglarlo exige contar sobre los registros escritos y no
  sobre los loci, lo que cambia el recuento en todos los escenarios. Anotado
  el 9 de noviembre de 2026.
