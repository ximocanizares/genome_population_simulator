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

- **Detector de microsatélites como el de `pvc`** (entrega pequeña tras la 2).
  Adaptar el detector de `~/devel/join_per_sample_vcfs/src/tandem_repeat.rs`
  (comparación con desfase de un motivo, segmentos de puntuación máxima,
  corte por cambio de motivo y pureza mínima 0,8), para que la verdad coincida
  con los loci que llama `pvc` en referencias reales. Hay que decidir qué
  parte de un tracto con interrupción crece o mengua al deslizar y cómo se
  cuentan sus unidades en el VCF. Medida de partida en 960 kb de tomate: 316
  loci coinciden uno a uno, 8 que `pvc` ve como uno salen partidos en el
  simulador. Decidido el 9 de noviembre de 2026.
