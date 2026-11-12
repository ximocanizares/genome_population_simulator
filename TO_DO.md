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
- **Contaminación con un donante indicado por receptor** (entrega 7c,
  F1-LEC-09). Hoy cada receptor recibe parejas de todos los demás individuos
  de su población; un donante fijo con una fracción conocida es el caso que
  prueba las herramientas de identidad entre muestras. Aplazado por el
  responsable el 12 de noviembre de 2026.
