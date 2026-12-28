#!/bin/bash
# Banco con fundadores de la entrega 24 (cierre de la versión 2).
# Uso: medir.sh <binario gps, ruta absoluta> <directorio de trabajo>
# Una medida cada vez, con el reloj crudo (CLOCK_MONOTONIC_RAW) y el límite
# de 12 GB; tope de 70 minutos por caso. Las salidas se borran al acabar.
gps=$1; work=$2
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$work"
ulimit -v 12582912
for c in tomate100 humano50 tomate10 tomate10-todo tomate1-lecturas; do
  reads=--no-reads; [ "$c" = tomate1-lecturas ] && reads=
  s=$(python3 -I -c 'import time;print(time.clock_gettime(time.CLOCK_MONOTONIC_RAW))')
  timeout 4200 /usr/bin/time -v "$gps" run "$here/$c.toml" --output "$work/out-$c" $reads > "$work/$c.log" 2> "$work/$c.err"
  code=$?
  e=$(python3 -I -c 'import time;print(time.clock_gettime(time.CLOCK_MONOTONIC_RAW))')
  rss=$(grep "Maximum resident" "$work/$c.err" | awk '{print $NF}')
  sites=$(python3 -I -c "import json;d=json.load(open('$work/out-$c/scenario.json'));print(d['founders']['counts']['sites'])" 2>/dev/null)
  python3 -I -c "print('$c', 'codigo', $code, 'segundos', round($e-$s,1), 'maxrss_MB', round(int('${rss:-0}')/1024), 'sitios', '$sites')"
  du -sb "$work/out-$c" 2>/dev/null | awk '{print "bytes", $1}'
  rm -rf "$work/out-$c"
done
