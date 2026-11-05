# Contratos TSV F5 v1

Todos los TSV F5 v1 son UTF-8 sin BOM, separador TAB, LF final obligatorio,
cabecera única, sin comillas, comentarios, líneas vacías ni columnas extra. Los
enteros son decimales canónicos sin signo y los `f64` usan el literal decimal
canónico F5: el mínimo de ida y vuelta **de anchura acotada a 24 bytes**, que es
la forma posicional mientras quepa y la exponencial en cuanto no quepa. La cota
de anchura es normativa y no estética: `f64::to_string` es posicional y llega a
326 bytes, con lo que una sola columna desbordaría la cota de bytes publicados
que `f5-resource-accounting-v9` reserva por fila. Cada fichero se ordena por la clave indicada.

Cada enlace de manifiesto es un objeto cerrado `artifact_id`, `artifact_kind`,
`schema_version="1"`, `path`, `size_bytes:u64` y `sha256` hexadecimal en
minúsculas. La ruta es literalmente `outputs/<fichero>` y no admite `..`.
Cada fila contiene exactamente las columnas de su cabecera —ni una menos ni una
más—; el layout tiene al menos un bloque, sitios/haplotipos/frecuencias y
fundadores tienen una fila por entidad materializada, y `attempts` una fila por
intento ejecutado. Un éxito contiene exactamente los siete enlaces, una vez y
en el orden de la tabla; un fallo no contiene ninguno de ellos.

| Fichero | artifact_id / kind | Ruta literal | Cabecera exacta | Clave/orden |
|---|---|---|---|
| `f5-block-layout.tsv` | `f5-01-block-layout-v1` / `f5_block_layout` | `outputs/f5-block-layout.tsv` | `block_id\tsequence_id\tstart_1based\tend_1based\tlength_bp` | FASTA, inicio, fin, ID |
| `f5-sites.tsv` | `f5-02-sites-v1` / `f5_sites` | `outputs/f5-sites.tsv` | `block_id\tsite_index\tsite_id\tsequence_id\tposition_1based\tref\talt` | bloque, índice |
| `f5-haplotypes.tsv` | `f5-03-haplotypes-v1` / `f5_haplotypes` | `outputs/f5-haplotypes.tsv` | `population_id\tblock_id\thaplotype_id\thaplotype_rank\tq\talleles` | población, bloque, rango |
| `f5-frequencies.tsv` | `f5-04-frequencies-v1` / `f5_frequencies` | `outputs/f5-frequencies.tsv` | `population_id\tblock_id\tsite_id\tpolarity\ttarget_alt_af\trealized_alt_af\tabs_error` | población, bloque, sitio |
| `f5-ld-evaluation.tsv` | `f5-05-ld-evaluation-v1` / `f5_ld_evaluation` | `outputs/f5-ld-evaluation.tsv` | `population_id\tblock_id\tdistance_start_bp\tdistance_end_bp\tstatus\tpair_count\tmean_r2\ttarget_mean_r2\tmax_abs_error\tabs_error` | población, bloque, inicio de bin |
| `f5-founders.tsv` | `f5-06-founders-v1` / `f5_founders` | `outputs/f5-founders.tsv` | `population_id\tindividual_id\tsequence_id\tcopy_index\tblock_id\tfounder_copy_id\tblock_assignment_id\thaplotype_id` | población, individuo, secuencia, copia, bloque |
| `f5-attempts.tsv` | `f5-07-attempts-v1` / `f5_attempts` | `outputs/f5-attempts.tsv` | `population_id\tblock_id\tattempt_index\tproposals\taccepted\tduplicate_rows\tbins_outside\tsigns_failed\tmax_r2_error\tsum_r2_error\tmax_marginal_error\tselected_best` | población, bloque, intento |

`alleles` tiene exactamente S caracteres `0`/`1`; `polarity` es `positive` o
`negative`; `status` es `evaluated` o `not_applicable`, único caso en que
`mean_r2` y `abs_error` son `NA`; `selected_best` es `true`/`false` y hay uno
solo `true` por bloque×población.

## Sitios *indel* (implementado el 05/11/2026)

Por la decisión 3 del responsable (27/10/2026), DTC-107 y la entrega 5 del
plan de *indels* poblacionales (pasos F2.2.34 a F2.2.38), un perfil puede
declarar `indel_sites` y entonces una fracción de los sitios de cada bloque son
*indels* pequeños bialélicos no solapados. Estos contratos **se retocaron en
esta misma versión**, por la regla de la etapa alfa (nota del 28/10/2026 de
DTC-036). Sin `indel_sites`, los siete TSV y la verdad no cambian en un solo
byte.

**El objeto del perfil.** `indel_sites` es opcional en los metadatos v1 y v2,
cerrado y con cuatro campos obligatorios, sin valor por omisión:
`site_fraction` (probabilidad de que un sitio sea *indel*, en `[0, 1]`),
`insertion_fraction` (de que un sitio *indel* sea inserción, en `[0, 1]`),
`length_geometric_p` (geométrica truncada de la longitud de la secuencia nueva,
en `(0, 1]`) y `max_length` (entre 1 y 49, el umbral estructural menos uno).

**Qué cambia en `f5-sites.tsv`.** `ref` y `alt` son cadenas de A/C/G/T en la
forma VCF anclada en `position_1based`: un SNP sigue publicando una base en
cada una; una inserción publica `ref` = el ancla y `alt` = el ancla seguida de
las bases insertadas; una deleción, `ref` = el ancla seguida de las bases
quitadas y `alt` = el ancla. Ningún `ref` llega al sitio siguiente del bloque
ni sale de él. Los otros seis TSV no cambian de forma: la matriz de
haplotipos sigue siendo binaria sitio a sitio.

**Cómo se decide cada sitio.** Las posiciones no cambian. Después de
colocarlas, cada sitio sortea su clase (ámbito `site_class`) y, si es *indel*,
su forma en un solo flujo (ámbito `site_indel_shape`): inserción o deleción,
longitud y contenido. Ningún indel toca la última base de su secuencia. Una
deleción solo puede tener las longitudes que caben antes del sitio siguiente,
del final del bloque y de la última base de la secuencia y que la dejan
alineada a la izquierda (la última base quitada distinta del ancla); la
geométrica se renormaliza entre ellas. Una inserción no se ancla en la última
base de la secuencia; toma su longitud de la geométrica entera y su última
base entre las tres distintas del ancla. Un indel sorteado que no cabe deja el
sitio como SNP —con el alternativo de `site_alt`— y se cuenta.

**La verdad v2.** Un sitio *indel* publica en cada copia portadora una
modificación heredada `insertion` (`point` = ancla) o `deletion`
(`[start, end)` = las bases quitadas, en 0-based semiabierto), con el `SITE_`
como `event_id`; sus fragmentos vigentes se cortan detrás del ancla, con un
fragmento `inserted` para la inserción. El historial sigue llevando solo los
SNP. El genotipo es `case_kind = "indel"`, con el locus en coordenadas de la
referencia (el punto vacío detrás del ancla, o las bases quitadas), el alelo
`insertion` (`event_id`, `bases`) o `deletion` (`event_id`, `start`, `end`) y
`f5_locus.ref`/`alt` anclados como en `f5-sites.tsv`.

**El aviso obligatorio (DP-IND-11).** La configuración efectiva y el
manifiesto de toda ejecución con `indel_sites` publican el objeto
`indel_sites`, igual en los dos: los cuatro parámetros, cuántos sitios
salieron inserción, deleción o SNP por no caber el indel sorteado
(`snp_fallbacks`, deleciones o inserciones), y estas limitaciones: ningún SNP
cae dentro de una deleción en la población fundadora; un indel que no cabe
—por los sitios muy juntos, el final del bloque o la última base de la
secuencia— se acorta o se convierte en SNP; con un perfil de gaps de 1 no hay
deleciones; la última base de una inserción tiene un sesgo leve.
