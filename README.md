# genome-population-simulator (`gps`)

> **Estado: en desarrollo.** Software experimental, ofrecido «tal cual», sin
> garantía de ningún tipo (véase [LICENSE](LICENSE)). Su interfaz, su
> configuración y sus salidas pueden cambiar sin aviso entre versiones. Antes
> de usarlo en un análisis que vaya a publicarse, valida por tu cuenta que
> simula lo que necesitas.

Simulador de poblaciones de genomas pequeños (hasta 1 Mb) con muchos
individuos, para generar cientos o miles de escenarios con variantes
conocidas con los que probar llamadores de variantes.

Cada escenario da una referencia, la verdad en un VCF 4.5 faseado (SNP e
*indels*, microsatélites, estructurales y variantes privadas, por individuo y
copia), opcionalmente el FASTA de cada haplotipo y lecturas Illumina
pareadas en FASTQ, con errores, tartamudeo, PCR, quimeras, salto de índice y
contaminación a elección. El nombre de cada lectura dice su origen
verdadero. Con la misma semilla, la salida es idéntica byte a byte con
cualquier número de hilos.

## Compilación

Linux (o WSL) con Rust (`rustup`, que instala solo la versión fijada en
`rust-toolchain.toml`) y un enlazador de C:

```bash
cargo build --release --locked --target x86_64-unknown-linux-gnu
```

El binario queda en `target/x86_64-unknown-linux-gnu/release/gps`.

## Uso

Dos órdenes:

```bash
# Un escenario descrito en un TOML; la salida no debe existir.
gps run escenario.toml --output salida

# Un lote: una plantilla TOML con huecos {{nombre}} y una tabla TSV con una
# fila por escenario; se reanuda volviendo a lanzarlo.
gps batch plantilla.toml tabla.tsv --output lote --seed <64 cifras hexadecimales> --jobs 8
```

`gps --help` resume las opciones, la salida y el nombre de lectura.

## Documentación

- **[`uso/GUIA.md`](uso/GUIA.md)**: la guía de uso (configuración, salida,
  rendimiento, limitaciones y errores frecuentes). Es lo único que hace falta
  leer para usar el programa.
- `uso/referencia.toml`: todas las claves de la configuración, comentadas; es
  además un escenario válido. `uso/lote/`: un ejemplo de lote.
- `benchmarks/funcion-1/`: los escenarios de referencia R0, R1 y R2 y sus
  medidas de tiempo y memoria.
- `design/`: especificación y diseño (para desarrollar, no para usar).

Licencia MIT.
