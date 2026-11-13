#!/usr/bin/env bash
# Puerta de rendimiento de la integración continua (F1-RAP-06): ejecuta el
# binario ya compilado sobre R0 y R2 enteros con 1 hilo y falla si el tiempo
# de CPU (usuario + sistema) o la memoria máxima pasan de su umbral.
#
#   puerta-ci.sh <binario>
#
# Umbrales por omisión (el doble del objetivo de 1 núcleo en tiempo y el
# objetivo en memoria, en MB de 10^6 bytes), cambiables por el entorno:
#   GPS_PUERTA_R0_CPU_S=20  GPS_PUERTA_R0_MEM_MB=100
#   GPS_PUERTA_R2_CPU_S=120 GPS_PUERTA_R2_MEM_MB=1000
# Necesita /usr/bin/time (GNU time). La salida va a un directorio temporal
# que se borra al terminar.
set -euo pipefail

binary=$(realpath "${1:?uso: puerta-ci.sh <binario>}")
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
failed=0

check() { # escenario umbral_cpu_s umbral_mem_mb
  local name=$1 max_cpu=$2 max_mb=$3
  if ! /usr/bin/time -f '%U %S %M' -o "$work/$name.time" \
      "$binary" run "$here/nuevo/$name.toml" --output "$work/$name" --threads 1 > "$work/$name.log" 2>&1; then
    echo "puerta: $name: gps falló"; cat "$work/$name.log"; failed=1; return
  fi
  read -r user sys rss_kb < "$work/$name.time"
  local verdict
  verdict=$(awk -v u="$user" -v s="$sys" -v k="$rss_kb" -v c="$max_cpu" -v m="$max_mb" \
    'BEGIN { cpu = u + s; mb = k * 1024 / 1e6;
             printf "CPU %.2f s (umbral %s s), memoria %.1f MB (umbral %s MB): %s",
               cpu, c, mb, m, (cpu <= c && mb <= m) ? "bien" : "PASA DEL UMBRAL" }')
  echo "puerta: $name: $verdict"
  [[ $verdict == *": bien" ]] || failed=1
  rm -rf "${work:?}/$name"
}

check r0 "${GPS_PUERTA_R0_CPU_S:-20}" "${GPS_PUERTA_R0_MEM_MB:-100}"
check r2 "${GPS_PUERTA_R2_CPU_S:-120}" "${GPS_PUERTA_R2_MEM_MB:-1000}"
exit "$failed"
