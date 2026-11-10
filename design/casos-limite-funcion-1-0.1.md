# Casos límite que debe superar la función 1

- **Fecha:** 7 de noviembre de 2026; corregida el 9 de noviembre tras la
  revisión adversarial.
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
| 13 | N en el alelo de referencia: nunca un SNP con `REF=N`; un ancla de *indel* necesita base concreta | E:5265 (REQ-VER-47); E:2452 |

## VCF de verdad (pruebas en la entrega 1, salvo la 19)

| # | Caso | Fuente |
|---|---|---|
| 14 | **VCF en sitios borrados**: el VCF daba `0` a una copia cuyo sitio había borrado su deleción; se funden en un registro las variantes que se solapan entre copias, sin alelo `*` | E:4301 (REQ-REC-26); T:141 (DTC-064); revisión adversarial del 30/09/2026 (no archivada) |
| 15 | **Deleciones que se pisan** entre copias distintas: fusión transitiva (A pisa B, B pisa C → un registro); lo solo adyacente no se funde | T:141 (DTC-064); E:5253 (REQ-VER-45) |
| 16 | El registro fundido se normaliza entero y puede pisar a un vecino: se repite hasta que ninguno pise a otro | T:141 |
| 17 | Una inserción salía dos veces al anclar un *indel* vecino (la ventana ganaba una base) | T:141 (nota del 02/10/2026) |
| 18 | **Inserción justo antes del ancla de una deleción** en la misma copia (`399 G>GCCA` y `400 TACGGA>T`, dos sitios adyacentes de la matriz): el programa viejo los publicaba fundidos en `400 TACGGA>CCAT`. Puede darse ya en la entrega 1: se conserva la conducta vieja (un registro), ratificado por el responsable el 9/11/2026. **Excepción con microsatélite** (aceptada el 9/11/2026): una inserción pegada antes del ancla de un registro de microsatélite sale en dos registros contiguos, porque el de microsatélite no se normaliza; `bcftools consensus` reconstruye bien cada copia | D:5850 (DT-066) |
| 19 | **(E4 y E7)** Efecto neto nulo: inserción y deleción de la misma copia que se anulan (solo con cambios a mano o privados); la copia es la referencia y no lleva alelo alternativo | E:5141 (REQ-VER-25); D:2835 (DT-021) |
| 20 | Alelos de haplotipos distintos en un mismo registro multialélico: `GT` conserva fase y dosis | E:4311 (REQ-REC-28); D:2702 (DT-019) |
| 21 | Orden canónico de alelos con una inserción y una deleción en la misma ancla | T:3114; I:1552 |

## Microsatélites (pruebas en la entrega 2)

| # | Caso | Fuente |
|---|---|---|
| 22 | Tracto pegado a una N o al principio de la secuencia: sin base de anclaje; `bcftools norm` ancla en la N sin quejarse, así que la puerta externa no lo ve | M:527 (DP-SSR-08); M:3980 |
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
| 48 | Quimera: cada tracto se busca en el tramo que lo contiene | E7 | D:5560 (DT-060) |
| 48b | Referencia corta (1200 pb o menos) con muchas quimeras: abortaba como defecto interno por falta de segundo origen | E7 | D:3804 (DT-031) |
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

## Dónde está la prueba de cada caso de la entrega 2

Añadido por el implementador de la entrega 2 (9 de noviembre de 2026). Las
pruebas unitarias van por módulo (`src/<módulo>.rs`, `tests::<nombre>`) y las
de integración por fichero de `tests/`. Cada una se verificó fallando contra
la variante defectuosa en una copia aislada (informe de la entrega).

| # | Prueba |
|---|---|
| 22 | `detection::a_tract_without_an_acgt_base_on_each_side_is_not_detected`; de punta a punta, `tests/external_gate.rs::hand_written_microsatellite_cases_pass_the_external_gate` (el `A×12` tras la N no es locus) |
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
| 38 | `microsatellite::adding_a_microsatellite_before_does_not_change_the_others`; de punta a punta, `tests/microsatellites.rs::adding_a_microsatellite_before_does_not_change_the_others`; el plantado, `planting::planting_randomness_is_per_window` |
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
`tests/cli.rs::batch_runs_one_scenario_per_seed` (`gps batch` frente a
`gps run`).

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
| 13 | `REF` con N rechazada en la forma 2: `supplied::a_genotype_vcf_is_rejected_with_a_clear_message` |
| 14, 15 | Registros de la forma 2 que se pisan en copias distintas (una deleción y un SNP dentro): un registro, `tests/external_gate.rs::supplied_variants_pass_the_external_gate`; un locus con un alelo por copia, `supplied::touching_changes_of_one_copy_make_one_allele_and_overlapping_ones_are_rejected` |
| 18 | Con cambios por copia: `supplied_variants_pass_the_external_gate` (`3399 G>GCCA` y `3400 TACGGA>T` en la misma copia salen en `3400 TACGGA>CCAT`); con el alelo de una copia más ancho que su inserción, `vcf::an_insertion_at_the_end_of_a_wider_allele_joins_the_next_record` |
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
| 64 | `tests/external_gate.rs::an_insertion_before_an_inverted_origin_is_not_copied` |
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
