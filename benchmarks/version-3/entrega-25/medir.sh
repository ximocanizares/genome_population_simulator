#!/bin/bash
# Medidas de la entrega 25 (versión 3). Uso: medir.sh <binario gps, ruta absoluta> <directorio de trabajo>
# Una medida cada vez, con el reloj crudo (CLOCK_MONOTONIC_RAW) y el límite de 12 GB; 8 hilos.
# Las salidas se borran al acabar.
gps=$1; work=$2
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$work"
ulimit -v 12582912
for c in f2-verdad f2-lecturas; do
  s=$(python3 -I -c 'import time;print(time.clock_gettime(time.CLOCK_MONOTONIC_RAW))')
  timeout 4200 /usr/bin/time -v "$gps" run "$here/$c.toml" --output "$work/out-$c" --threads 8 > "$work/$c.log" 2> "$work/$c.err"
  code=$?
  e=$(python3 -I -c 'import time;print(time.clock_gettime(time.CLOCK_MONOTONIC_RAW))')
  rss=$(grep "Maximum resident" "$work/$c.err" | awk '{print $NF}')
  bytes=$(du -sb "$work/out-$c" 2>/dev/null | awk '{print $1}')
  python3 -I -c "print('$c', 'codigo', $code, 'segundos', round($e-$s,1), 'maxrss_MB', round(int('${rss:-0}')/1024), 'bytes', '${bytes:-0}')"
  tail -1 "$work/$c.log"
  rm -rf "$work/out-$c"
done
