#!/usr/bin/env bash
# Medidas de la entrega 18 (planteamiento de la versión 2, V2-10).
# Uso: medir.sh <python con msprime> <directorio de trabajo> <fase> [gps] [modelos]
# Fase «msprime»: msprime solo, salida binaria, rejilla de V2-10.
# Fase «gps»: msprime, VCF de la forma 2 y gps 1.0 sin lecturas.
# Una ejecución cada vez, con ulimit -v 12 GB (CLAUDE.md, sección 7), y un
# tope de 30 minutos por caso: el que lo pasa se anota como TOPE.
# Con <modelos> (por omisión «humano tomate») se mide solo esos modelos.
# Escribe una línea TSV por caso en <directorio>/<fase>.tsv.
set -euo pipefail
py=$1; work=$2; phase=$3; gps=${4:-}; models=${5:-humano tomate}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$work"
out="$work/$phase.tsv"
header="model\tlength\tsequences\tindividuals\tsites\tskipped\ttrees\tt_ancestry\tt_mutations\tt_emit\tpy_maxrss_mb\tbytes\tgps_wall\tgps_maxrss_mb"
[ -f "$out" ] || printf "%b\n" "$header" > "$out"

run() { # model length sequences individuals
    local dir="$work/$phase-$1-$2x$3-$4"
    rm -rf "$dir"
    local extra=(--emit binary)
    [ "$phase" = gps ] && extra=(--emit vcf --gps "$gps")
    local status=0
    ( ulimit -v 12582912; timeout 1800 "$py" -I "$here/prototipo_fundadores.py" --model "$1" \
          --length "$2" --sequences "$3" --individuals "$4" --out "$dir" "${extra[@]}" ) >> "$out" 2> "$dir.err" || status=$?
    if [ "$status" = 0 ]; then
        rm -rf "$dir"
    elif [ "$status" = 124 ]; then
        printf "%s\t%s\t%s\t%s\tTOPE\n" "$1" "$2" "$3" "$4" >> "$out"
    else
        printf "%s\t%s\t%s\t%s\tFALLO\n" "$1" "$2" "$3" "$4" >> "$out"
    fi
}

# El tomate recombina unas 40 veces más por base que el humano (Ne 150 000 en
# sp) y el coste de msprime crece algo más que con el cuadrado de la longitud:
# 10 Mb en una secuencia tardaron 17 minutos y 50 Mb no acabaron en 2 horas.
# Por eso su rejilla tiene puntos intermedios y no llega a 50 Mb.
for model in $models; do
    case $model in
        humano) lengths="1000000 10000000 50000000" ;;
        *) lengths="1000000 2000000 5000000 10000000" ;;
    esac
    for ind in 100 1000 5000; do
        # Una secuencia de cada longitud; y 10 Mb como 100 secuencias de 100 kb.
        for len in $lengths; do run "$model" "$len" 1 "$ind"; done
        run "$model" 100000 100 "$ind"
    done
done
