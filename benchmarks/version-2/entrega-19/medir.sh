#!/bin/bash
# Una medida cada vez, con el reloj crudo y el límite de 12 GB.
cd "$(dirname "$0")"
ulimit -v 12582912
for c in tomate100 humano50 tomate10; do
  s=$(python3 -c 'import time;print(time.clock_gettime(time.CLOCK_MONOTONIC_RAW))')
  timeout 4200 /usr/bin/time -v ./gps run $c.toml --output out-$c --no-reads > $c.log 2> $c.err
  code=$?
  e=$(python3 -c 'import time;print(time.clock_gettime(time.CLOCK_MONOTONIC_RAW))')
  rss=$(grep "Maximum resident" $c.err | awk '{print $NF}')
  sites=$(python3 -c "import json;d=json.load(open('out-$c/scenario.json'));print(d['founders']['counts']['sites'])" 2>/dev/null)
  python3 -c "print('$c', 'codigo', $code, 'segundos', round($e-$s,1), 'maxrss_MB', round(int('${rss:-0}')/1024), 'sitios', '$sites')"
done
