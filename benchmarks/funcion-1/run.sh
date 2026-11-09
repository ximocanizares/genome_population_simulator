#!/usr/bin/env bash
# Banco de medidas de la función 1: ejecuta UN escenario y añade su fila a
# resultados.tsv.
#
#   run.sh viejo <escenario> <binario> <directorio-de-trabajo> [notas]
#
# <escenario> es el nombre de una configuración de viejo/ (r0, r1, r1-n20,
# r2, r2-n5, r2-n10, r2-n20). <binario> es el ejecutable del programa viejo
# compilado en --release desde una copia de la etiqueta v0.2.0-alfa-f5; la
# columna commit anota el de la etiqueta (o «desconocido» fuera de git) y las
# notas, la huella del binario, para poder comprobar de dónde salió. El
# directorio de trabajo no debe existir. Memoria en MiB.
#
# Cada ejecución va con un tope de 12 GiB de memoria virtual y 70 minutos de
# pared, una cada vez. Lo que tarde más se anota como «no terminó» y se
# extrapola desde una versión reducida (fila marcada como extrapolación, a
# mano). El programa nuevo se añadirá aquí en la entrega 1, cuando exista.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
results="$here/resultados.tsv"

if (( $# < 4 )) || [[ $1 != viejo ]]; then
  sed -n '2,15p' "$0" >&2
  exit 64
fi
program=$1 scenario=$2 binary=$3 work=$4 notes=${5:-}
config="$here/viejo/$scenario.toml"
[[ -f $config ]] || { echo "no existe $config" >&2; exit 64; }
[[ -x $binary ]] || { echo "no es ejecutable: $binary" >&2; exit 64; }
[[ ! -e $work ]] || { echo "ya existe $work" >&2; exit 64; }

# Antes de ejecutar: fuera de un checkout de git no debe perderse la fila.
commit=$(git -C "$here" rev-parse --short 'v0.2.0-alfa-f5^{commit}' 2>/dev/null || echo desconocido)
binary_sha=$(sha256sum "$binary" | cut -c1-12)

mkdir -p "$work"
cp "$config" "$work/config.toml"
if grep -q '^kind = "supplied"' "$config"; then
  length=$(sed -n 's/^length = //p' "$config")
  python3 -I "$here/viejo/generar.py" fasta "$length" 20261107 "$work/reference.fa"
fi

set +e
(
  ulimit -v 12582912
  cd "$work"
  /usr/bin/time -v -o time.txt timeout 70m "$binary" run config.toml --output out > run.log 2>&1
)
status=$?
set -e

field() { sed -n "s/^[[:space:]]*$1: //p" "$work/time.txt"; }
wall=$(field 'Elapsed (wall clock) time (h:mm:ss or m:ss)')
user=$(field 'User time (seconds)')
sys=$(field 'System time (seconds)')
rss_kb=$(field 'Maximum resident set size (kbytes)')
seconds=$(awk -v w="$wall" 'BEGIN { n = split(w, p, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + p[i]; printf "%.1f", s }')
cores=$(awk -v u="$user" -v s="$sys" -v w="$seconds" 'BEGIN { printf "%.2f", (w > 0 ? (u + s) / w : 0) }')
memory=$(awk -v k="$rss_kb" 'BEGIN { printf "%.0f", k / 1024 }')
state=complete
(( status == 0 )) || state="no terminó (salida $status)"

[[ -f $results ]] || printf 'fecha\tcommit\tescenario\tprograma\ttiempo_s\tmemoria_mib\tnucleos\tnotas\n' > "$results"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
  "$(date +%F)" "$commit" "$scenario" "$program" "$seconds" "$memory" "$cores" \
  "$state; medido; usuario ${user} s; binario $binary_sha; $notes" >> "$results"
tail -n 1 "$results"
