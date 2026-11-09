//! Simulador de poblaciones genómicas, función 1: genomas pequeños, muchos
//! individuos y miles de escenarios para probar llamadores de variantes.
//!
//! La especificación vigente es `design/especificaciones-funcion-1-0.1.md`.
#![forbid(unsafe_code)]

/// Version of the crate, as declared in `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Usage text printed by `gps --help`.
pub const USAGE: &str = "\
gps: simulador de poblaciones genómicas para probar llamadores de variantes

Uso:
  gps -h, --help       muestra esta ayuda
  gps -V, --version    muestra la versión

Las órdenes `run` y `batch` llegarán en la entrega 1.
";
