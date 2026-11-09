#!/usr/bin/env python3
"""Generates the inputs of the R0/R1/R2 benchmarks for the OLD program
(tag v0.2.0-alfa-f5).

The old program cannot plant microsatellites at random in a simulated
reference (the planting function was never connected), so R0 and R1 use a
*supplied* FASTA generated here: random sequence with composition
A 0.3 / C 0.2 / G 0.2 / T 0.3 and tracts planted with the motif table of
appendix A of the archived plan for random microsatellites (tomato, 540.7
tracts/Mb). The old detector then finds them on the final reference.

Only the standard library; deterministic for a given seed.

    generar.py fasta <length> <seed> <out.fa>   # reference with planted tracts
    generar.py tomls <out_dir>                  # writes every r*.toml
"""

import random
import sys
from pathlib import Path

# (motif, per_mb, mean_extra_copies), appendix A of
# design/archivo/plan-implementacion-microsatelites-azar-0.1.md
MOTIFS = [
    ("A", 419.13, 0.94), ("C", 21.51, 3.78), ("AT", 51.28, 8.80),
    ("AG", 13.44, 2.41), ("AC", 10.04, 3.96), ("CG", 0.13, 0.40),
    ("AAT", 14.24, 9.88), ("AAC", 3.73, 3.68), ("AAG", 2.50, 2.18),
    ("ATC", 1.35, 8.41), ("AGG", 0.33, 1.62), ("ACC", 0.32, 0.72),
    ("ACT", 0.28, 1.73), ("ACG", 0.22, 2.59), ("AGAT", 0.65, 6.14),
    ("ACAT", 0.50, 2.36), ("AAAT", 0.40, 0.32), ("AATT", 0.18, 0.86),
    ("AACCCT", 0.13, 0.40), ("AAAAAT", 0.12, 0.00), ("AACAAT", 0.12, 1.00),
    ("ACATAT", 0.12, 3.78),
]
# Detection floor of the old program by motif length (1..6 bp).
MIN_COPIES = [8, 6, 6, 6, 5, 4]
MAX_COPIES = 60
MARGIN = 10
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def geometric_extra(rng, mean):
    if mean <= 0:
        return 0
    p = 1.0 / (1.0 + mean)
    extra = 0
    while rng.random() > p:
        extra += 1
    return extra


def make_fasta(length, seed, out):
    rng = random.Random(seed)
    seq = rng.choices("ACGT", weights=[0.3, 0.2, 0.2, 0.3], k=length)
    occupied = bytearray(length)
    planted = 0
    for motif, per_mb, mean_extra in MOTIFS:
        count = int(per_mb * length / 1e6 + 0.5)
        for _ in range(count):
            unit = motif if rng.random() < 0.5 else motif.translate(COMPLEMENT)[::-1]
            copies = min(MIN_COPIES[len(motif) - 1] + geometric_extra(rng, mean_extra), MAX_COPIES)
            tract = unit * copies
            for _attempt in range(1000):
                start = rng.randrange(MARGIN, length - len(tract) - MARGIN)
                lo, hi = start - MARGIN, start + len(tract) + MARGIN
                if not any(occupied[lo:hi]):
                    seq[start:start + len(tract)] = tract
                    occupied[lo:hi] = b"\x01" * (hi - lo)
                    planted += 1
                    break
    with open(out, "w", encoding="ascii") as handle:
        handle.write(">chr1\n")
        text = "".join(seq)
        for i in range(0, length, 60):
            handle.write(text[i:i + 60] + "\n")
    print(f"{out}: {length} pb, {planted} tractos plantados", file=sys.stderr)


def ids(n):
    return [f"I{i:04d}" for i in range(1, n + 1)]


def library_indices(n, seed):
    rng = random.Random(seed)
    seen = set()
    out = []
    while len(out) < n:
        i7 = "".join(rng.choices("ACGT", k=8))
        i5 = "".join(rng.choices("ACGT", k=8))
        if i7 not in seen and i5 not in seen:
            seen.update((i7, i5))
            out.append((i7, i5))
    return out


def toml(name, *, length, individuals, snps, indels, ssr, coverage, pcr, stutter):
    individual_ids = ids(individuals)
    quoted = ", ".join(f'"{x}"' for x in individual_ids)
    lines = [
        f"# Banco de medidas de la función 1, escenario {name}, programa viejo",
        "# (etiqueta v0.2.0-alfa-f5). Generado por generar.py; no editar a mano.",
        'config_kind = "general"',
        'schema_version = "4"',
        'seed = "5eed00000000000000000000000000000000000000000000000000000000f001"',
        "",
        "[population_snvs]",
        'mode = "generate"',
        "",
        "[population_snvs.generate]",
        'count_mode = "exact"',
        f"locus_count = {snps}",
        'spatial_mode = "uniform"',
        'substitution_profile = "uniform_snv12_v1"',
        "",
        "[[population_snvs.generate.populations]]",
        'population_id = "P1"',
        'frequency_model = "uniform"',
        "min_alt_af = 0.05",
        "max_alt_af = 0.5",
        "",
        "[population_snvs.generate.indels]",
        f"locus_count = {indels}",
        "",
    ]
    if ssr:
        lines += [
            "[reference]",
            'kind = "supplied"',
            'id = "ref-bench"',
            'fasta = "reference.fa"',
            "",
            "[[reference.sequences]]",
            'id = "chr1"',
            'class = "chromosome"',
            f"length = {length}",
            "",
            "[reference.repeat_detection]",
            "",
            "[reference.repeat_detection.slippage]",
            'model = "stepwise"',
            "mean_events = 1.0",
            "",
        ]
    else:
        lines += [
            "[reference]",
            'kind = "simulated"',
            'id = "ref-bench"',
            "",
            "[reference.composition]",
            "A = 0.3",
            "C = 0.2",
            "G = 0.2",
            "T = 0.3",
            "",
            "[[reference.sequences]]",
            'id = "chr1"',
            'class = "chromosome"',
            f"length = {length}",
            "",
        ]
    lines += [
        "[[initial_populations]]",
        'population_id = "P1"',
        f"individual_count = {individuals}",
        f"individual_ids = [{quoted}]",
        "ploidy = 2",
        'genotype_model = "hwe"',
        "",
        "[vcf_output]",
        'mode = "text"',
        "",
    ]
    if coverage:
        lines += [
            "[technical_event]",
            'event_id = "reads"',
            f"individual_ids = [{quoted}]",
            f"target_coverage_wgs = {coverage}",
        ]
        if pcr:
            lines += [
                'library_preparation = "pcr"',
                "",
                "[technical_event.pcr]",
                "duplicate_fraction = 0.1",
                "cycles = 10",
                "efficiency = 0.9",
            ]
        lines.append("")
        if stutter:
            lines += ["[technical_event.stutter]", "enabled = true", ""]
            for units, weight in ((-3, 0.05), (-2, 0.15), (-1, 0.6), (1, 0.2)):
                lines += ["[[technical_event.stutter.steps]]", f"units = {units}", f"weight = {weight}", ""]
        for individual, (i7, i5) in zip(individual_ids, library_indices(individuals, 7)):
            lines += [
                "[[technical_event.libraries]]",
                f'individual_id = "{individual}"',
                f'i7 = "{i7}"',
                f'i5 = "{i5}"',
                "",
            ]
    return "\n".join(lines)


SCENARIOS = {
    # R0: 100 kb, 50 individuals, 500 SNP + 50 indels, planted SSR, 30x PCR + stutter.
    "r0": dict(length=100_000, individuals=50, snps=500, indels=50, ssr=True, coverage=30, pcr=True, stutter=True),
    # R1: 1 Mb, 100 individuals, 5000 SNP + 500 indels, planted SSR, 30x without PCR.
    "r1": dict(length=1_000_000, individuals=100, snps=5000, indels=500, ssr=True, coverage=30, pcr=False, stutter=True),
    # R1 reduced to 20 individuals, to extrapolate if R1 does not fit in 70 min.
    "r1-n20": dict(length=1_000_000, individuals=20, snps=5000, indels=500, ssr=True, coverage=30, pcr=False, stutter=True),
    # R2: 1 Mb, 1000 individuals, 9000 SNP + 1000 indels, truth and VCF, no reads.
    "r2": dict(length=1_000_000, individuals=1000, snps=9000, indels=1000, ssr=False, coverage=0, pcr=False, stutter=False),
    # R2 reduced (the old program does not fit R2: ~9 h, ~48 GB).
    "r2-n5": dict(length=1_000_000, individuals=5, snps=9000, indels=1000, ssr=False, coverage=0, pcr=False, stutter=False),
    "r2-n10": dict(length=1_000_000, individuals=10, snps=9000, indels=1000, ssr=False, coverage=0, pcr=False, stutter=False),
    "r2-n20": dict(length=1_000_000, individuals=20, snps=9000, indels=1000, ssr=False, coverage=0, pcr=False, stutter=False),
}


def main(argv):
    if len(argv) == 5 and argv[1] == "fasta":
        make_fasta(int(argv[2]), int(argv[3]), argv[4])
    elif len(argv) == 3 and argv[1] == "tomls":
        out = Path(argv[2])
        for name, params in SCENARIOS.items():
            text = toml(name, **params)
            if len(text.encode()) > 65536:
                sys.exit(f"{name}: el TOML pasa de 64 KiB, el tope del programa viejo")
            (out / f"{name}.toml").write_text(text, encoding="utf-8")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
