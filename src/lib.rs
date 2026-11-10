//! Simulador de poblaciones genómicas, función 1: genomas pequeños, muchos
//! individuos y miles de escenarios para probar llamadores de variantes.
//!
//! La especificación vigente es `design/especificaciones-funcion-1-0.1.md`.
#![forbid(unsafe_code)]

pub mod config;
pub mod detection;
pub mod individual;
pub mod matrix;
pub mod microsatellite;
pub mod pcr;
pub mod planting;
pub mod reads;
pub mod reference;
pub mod rng;
pub mod run;
pub mod stutter;
pub mod supplied;
pub mod vcf;

/// Version of the crate, as declared in `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Usage text printed by `gps --help`.
pub const USAGE: &str = "\
gps: simulador de poblaciones genómicas para probar llamadores de variantes

Uso:
  gps run <config.toml> --output <dir> [--threads N] [--seed <64 hex>]
      ejecuta un escenario; <dir> no debe existir
  gps batch <config.toml> --seeds <fichero> --output <dir> [--threads N]
      un escenario por semilla del fichero (una por línea), en <dir>/<semilla>
  gps -h, --help       muestra esta ayuda
  gps -V, --version    muestra la versión

--threads: hilos por escenario (por omisión, los núcleos disponibles). El
resultado es idéntico byte a byte con cualquier número de hilos.

Salida de un escenario:
  reference.fa                 la referencia, en mayúsculas
  truth.vcf.gz, .tbi           la verdad: VCF 4.5 faseado y normalizado; con
                               [microsatellites], cada microsatélite con su base
                               de anclaje y el tracto entero, sin recortar, y
                               RN, RUS, RUL, RUC y RB por alelo
  scenario.json                parámetros efectivos, semilla, versión, recuentos
  haplotypes/<individuo>.fa    con [output] haplotypes = true; un registro por
                               copia y secuencia, «individuo#copia#secuencia»
  reads/<individuo>_R1.fastq.gz, _R2.fastq.gz   con [reads]; cada nombre es
      individuo:copia:secuencia:inicio_R1:hebra_R1:inicio_R2:hebra_R2:pareja,
      con los inicios en base 1 sobre el haplotipo: 8 campos sin PCR; con
      [reads.pcr], 9: el noveno es la familia de duplicados (el número de su
      primera pareja)

Tartamudeo: sin [reads.stutter] no hay tartamudeo de ninguna clase, tampoco
con [reads.pcr]; con los dos, el de base y el clonal heredado en la familia.
En scenario.json, counts.pcr.clonal_lineage_slips cuenta los resbalones de la
genealogía (por copia, ciclo y tracto, se escriban o no) y
clonal_net_steps_written los pasos netos escritos (por pareja y tracto): no
son comparables.
";
