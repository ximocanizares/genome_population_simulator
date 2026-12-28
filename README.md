# genome-population-simulator (`gps`)

> **Estado: versión 2.0.** Software experimental, ofrecido «tal cual», sin
> garantía de ningún tipo (véase [LICENSE](LICENSE)). Su interfaz, su
> configuración y sus salidas pueden cambiar sin aviso entre versiones. Antes
> de usarlo en un análisis que vaya a publicarse, valida por tu cuenta que
> simula lo que necesitas.

Simulador de poblaciones de genomas pequeños con muchos individuos, para
generar cientos o miles de escenarios con variantes conocidas con los que
probar llamadores de variantes.

Los individuos se generan de dos maneras. Sin más, cada variante se sortea
por su cuenta (genomas de hasta 1 Mb). Con la sección `[founders]` (versión
2), salen de una **historia demográfica** (un fichero demes: tamaños,
divisiones, migración) simulada con msprime, con ligamiento, una o varias
poblaciones emparentadas, mapa de recombinación, autofecundación e *indels*,
estructurales y microsatélites que heredan la genealogía (decenas de Mb).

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

Con `[founders]` hace falta además [uv](https://docs.astral.sh/uv/) 0.9.30 o
posterior: gps lo usa para preparar un Python con msprime y sus paquetes en
versiones fijadas (la primera vez necesita red). Sin `[founders]`, gps no
necesita Python.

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
  además un escenario válido. `uso/fundadores.toml`: lo mismo con
  `[founders]`. `uso/lote/`: un ejemplo de lote.
- `uso/CAMBIOS.md`: las novedades desde la versión 0.7.0.
- `benchmarks/funcion-1/`: los escenarios de referencia R0, R1 y R2 y sus
  medidas de tiempo y memoria; `benchmarks/version-2/`: las medidas con
  fundadores.
- `design/`: especificación y diseño (para desarrollar, no para usar).

Licencia MIT.
