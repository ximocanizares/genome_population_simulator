//! Simulador de poblaciones genómicas, función 1: genomas pequeños, muchos
//! individuos y miles de escenarios para probar llamadores de variantes.
//!
//! La especificación vigente es `design/especificaciones-funcion-1-0.1.md`.
#![forbid(unsafe_code)]

pub mod batch;
pub mod chain;
pub mod config;
pub mod cross;
pub mod detection;
pub mod exchange;
pub mod founders;
pub mod helper;
pub mod inbreeding;
pub mod individual;
pub mod matrix;
pub mod microsatellite;
pub mod pcr;
pub mod planting;
pub mod private;
pub mod reads;
pub mod reference;
pub mod rng;
pub mod run;
pub mod structural;
pub mod stutter;
pub mod supplied;
pub mod vcf;

/// Version of the crate, as declared in `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Usage text printed by `gps --help`.
pub const USAGE: &str = "\
gps: simulador de poblaciones genómicas para probar llamadores de variantes;
con [founders], los individuos salen de una historia demográfica simulada
con msprime (hace falta uv o la clave python)

Uso:
  gps run <config.toml> --output <dir> [--threads N] [--seed <64 hex>]
          [--no-reads] [--config-base <dir>]
      ejecuta un escenario; <dir> no debe existir
  gps batch <plantilla.toml> <tabla.tsv> --output <lote> --seed <64 hex>
          [--jobs N] [--threads N] [--no-reads] [--after <orden>]
      un escenario por fila de la tabla, en <lote>/<scenario_id>, y el
      resumen en <lote>/batch.tsv; se reanuda volviendo a lanzarlo
  gps [run | batch] -h, --help   muestra esta ayuda
  gps -V, --version              muestra la versión

--threads: hilos por escenario (en `run`, por omisión los núcleos
disponibles; en `batch`, 1). El resultado es idéntico byte a byte con
cualquier número de hilos, salvo los .trees de [founders] (tskit anota la
fecha y un identificador; se comparan por sus tablas). --jobs: escenarios a la vez, cada uno en su
proceso (por omisión, los núcleos disponibles). Los dos, de 1 a 1024.
--no-reads: ignora [reads].
--config-base: directorio desde el que se resuelven las rutas del TOML (por
omisión, el del propio TOML).

Lote: la plantilla es un TOML con huecos {{nombre}} (sin escape: toda «{{»
es un hueco); la tabla, un TSV con la columna scenario_id y una columna por
hueco, y cada fila rellena la plantilla (el valor se inserta tal cual, con
sus comillas si es una cadena). La semilla de cada escenario sale de --seed
y de su scenario_id, no del número de fila. batch.tsv: scenario_id, seed,
status (complete o failed), seconds, bytes (tamaño de los ficheros del
escenario, tras --after), vcf_blake3 (BLAKE3 de truth.vcf.gz, antes de
--after), config_hash y error. --after <orden>: se ejecuta con `sh -c` al
terminar cada escenario, desde el directorio actual, con GPS_SCENARIO_ID,
GPS_SCENARIO_DIR (ruta absoluta de un directorio de trabajo que pasa a
<lote>/<scenario_id> al terminar) y GPS_SEED en el entorno; si sale con
error, el escenario queda failed. Un escenario complete se salta al
reanudar si no han cambiado su semilla, su texto, --no-reads, el ejecutable
de gps ni sus ficheros de entrada; recompilar gps rehace el lote.

Salida de un escenario:
  reference.fa                 la referencia, en mayúsculas
  truth.vcf.gz, .tbi           la verdad: VCF 4.5 faseado y normalizado; con
                               [microsatellites], cada microsatélite con su base
                               de anclaje y el tracto entero, sin recortar, y
                               RN, RUS, RUL, RUC y RB por alelo; con
                               [structural], cada estructural en su registro
                               (SVTYPE, SVLEN; CN en las duplicaciones; ORIGIN,
                               la región copiada, en las dispersas), con
                               la secuencia hasta 1000 pb y simbólico (<DEL>,
                               <INS>, <DUP:TANDEM>, <INV>, con END) por encima,
                               y el alelo * en la copia cuya deleción borró la
                               posición del registro
  scenario.json                parámetros efectivos, semilla, versión,
                               recuentos; con [founders], el bloque founders
                               (modelo, ayudante, semillas de msprime,
                               recuentos y autofecundación)
  trees/<secuencia>.trees      con [founders] y [output] trees = true; la
                               genealogía de cada secuencia (tskit), con las
                               mutaciones de msprime; no recoge las bases, la
                               conversión ni el retoque de la autofecundación
  haplotypes/<individuo>.fa    con [output] haplotypes = true; un registro por
                               copia y secuencia, «individuo#copia#secuencia»
  haplotypes/<individuo>.chain con [output] chain = true; formato chain de
                               UCSC (base 0), de cada haplotipo
                               («individuo#copia#secuencia») a la referencia,
                               para llevar a ella el origen de cada lectura
  reads/<individuo>_R1.fastq.gz, _R2.fastq.gz   con [reads]; cada nombre es
      individuo:copia:secuencia:inicio_R1:hebra_R1:inicio_R2:hebra_R2:pareja,
      8 campos separados por «:», con los inicios en base 1 sobre el
      haplotipo, y detrás, en este orden:
      - con [reads.pcr], la familia de duplicados: el número de la primera
        pareja de la familia (el de la propia pareja si no es un duplicado);
      - con [reads.chimeras], el último campo: «-» si la pareja no es una
        quimera, o «copia,secuencia,inicio,unión» del segundo trozo, con el
        inicio en base 1 sobre su haplotipo y la unión, las bases del primer
        trozo (separados por comas: es un solo campo).
      Sin PCR ni quimeras, 8 campos; con una de las dos, 9; con las dos, 10.
      Con salto de índice o contaminación, la pareja que llega a otro
      individuo conserva el nombre del individuo del que salió.
  reads/<individuo>_stutter.tsv   con write_events = true en [reads.stutter];
      una fila por pareja y tracto que tartamudeó: pair, family, piece, copy,
      sequence, tract_start, tract_end, repeat_sequence, repeat_position,
      motif, steps, clonal_steps. Van en la tabla del individuo del nombre,
      salte o no.

Tartamudeo: sin [reads.stutter] no hay tartamudeo de ninguna clase, tampoco
con [reads.pcr]; con los dos, el de base y el clonal heredado en la familia.
En scenario.json, counts.pcr.clonal_lineage_slips cuenta los resbalones de la
genealogía (por copia, ciclo y tracto, se escriban o no) y
clonal_net_steps_written los pasos netos escritos (por pareja y tracto; el de
cada individuo, en individuals): no son comparables.

Guía de uso, con la referencia de todas las claves de la configuración:
uso/GUIA.md en el repositorio.
";
