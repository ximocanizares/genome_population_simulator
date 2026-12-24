"""Prototype of the founders helper for gps version 2 (delivery 18).

Not the helper itself: a measuring tool. It simulates founders with msprime
(infinite-alleles mutations, as decided in V2-5), emits what the helper would
hand to gps (positions and a genotype matrix per sequence, int8), and can
also write a reference FASTA plus a phased VCF of form 2 and run gps 1.0 on
it, to measure gps's side of the path.

Wall times use CLOCK_MONOTONIC_RAW (on 24/12/2026 the slewed clocks of WSL ran
6 % fast; see the planteamiento, entrega 18). Peak memory is the maximum
resident set of this process (msprime) or of the gps child.

Run with the study's Python (msprime 1.4.5, tskit 1.0.4, demes 0.2.3) and -I.
Prints one TSV line per run on stdout.
"""

import argparse
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import demes
import msprime
import numpy as np

HERE = Path(__file__).resolve().parent

# Human-like: one population, Ne 10 000, mu 1.25e-8, r 1e-8.
# Tomato: the study's model (tomate-50), mu 7e-9, r 1e-7 times (1 - F)
# with s = 0.85, F = s / (2 - s); samples split as 43 : 136 : 154.
MODELS = {
    "humano": dict(mu=1.25e-8, r=1e-8, selfing=None),
    "tomate": dict(mu=7e-9, r=1e-7, selfing=0.85),
}
TOMATO_SPLIT = {"sp": 43, "slc": 136, "sl": 154}


def now() -> float:
    return time.clock_gettime(time.CLOCK_MONOTONIC_RAW)


def demography(model: str) -> msprime.Demography:
    if model == "humano":
        return msprime.Demography.isolated_model([10_000])
    graph = demes.load(HERE / "tomate-50.yaml")
    return msprime.Demography.from_demes(graph)


def samples(model: str, individuals: int) -> dict | int:
    if model == "humano":
        return individuals
    total = sum(TOMATO_SPLIT.values())
    out, left = {}, individuals
    names = list(TOMATO_SPLIT)
    for name in names[:-1]:
        out[name] = round(individuals * TOMATO_SPLIT[name] / total)
        left -= out[name]
    out[names[-1]] = left
    return out


def recombination(model: str) -> float:
    p = MODELS[model]
    s = p["selfing"]
    f = 0.0 if s is None else s / (2 - s)
    return p["r"] * (1 - f)


def simulate(model, length, individuals, seed):
    t0 = now()
    ts = msprime.sim_ancestry(
        samples=samples(model, individuals),
        demography=demography(model),
        ploidy=2,
        sequence_length=length,
        recombination_rate=recombination(model),
        random_seed=seed,
    )
    t1 = now()
    ts = msprime.sim_mutations(
        ts,
        rate=MODELS[model]["mu"],
        model=msprime.InfiniteAlleles(),
        discrete_genome=True,
        random_seed=seed + 1,
    )
    t2 = now()
    return ts, t1 - t0, t2 - t1


def emit_binary(ts, path: Path) -> int:
    """Positions (u32) and one int8 row per site: what the helper sends gps."""
    n = 0
    with open(path, "wb") as out:
        for var in ts.variants():
            g = var.genotypes
            out.write(np.uint32(int(var.site.position)).tobytes())
            out.write(g.astype(np.int8).tobytes())
            n += 1
    return n


BASES = np.frombuffer(b"ACGT", dtype=np.uint8)


def write_fasta(path: Path, names, length, rng) -> list[np.ndarray]:
    seqs = []
    with open(path, "wb") as out:
        for name in names:
            seq = BASES[rng.integers(0, 4, size=length)]
            seqs.append(seq)
            out.write(f">{name}\n".encode())
            for i in range(0, length, 80):
                out.write(seq[i : i + 80].tobytes() + b"\n")
    return seqs


def write_vcf_records(out, ts, name, seq, rng, n_ind) -> tuple[int, int]:
    """Form-2 records: REF is the reference base (ancestral, V2-7), each derived
    allele gets another base; sites with more than three derived alleles are
    skipped and counted."""
    digits = np.frombuffer(b"0123", dtype=np.uint8)
    written = skipped = 0
    cell = np.empty((n_ind, 4), dtype=np.uint8)
    cell[:, 1] = ord("|")
    cell[:, 3] = ord("\t")
    for var in ts.variants():
        k = len(var.alleles) - 1
        g = var.genotypes
        used = np.unique(g)
        derived = [a for a in used if a != 0]
        if not derived:
            continue
        if len(derived) > 3:
            skipped += 1
            continue
        pos = int(var.site.position)
        ref = seq[pos]
        others = [b for b in BASES if b != ref]
        rng.shuffle(others)
        remap = np.zeros(k + 1, dtype=np.int64)
        for i, a in enumerate(derived):
            remap[a] = i + 1
        h = remap[g].reshape(n_ind, 2)
        cell[:, 0] = digits[h[:, 0]]
        cell[:, 2] = digits[h[:, 1]]
        line = cell.tobytes()[:-1]
        alt = ",".join(chr(others[i]) for i in range(len(derived)))
        out.write(f"{name}\t{pos + 1}\t.\t{chr(ref)}\t{alt}\t.\t.\t.\tGT\t".encode())
        out.write(line + b"\n")
        written += 1
    return written, skipped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=MODELS, required=True)
    ap.add_argument("--length", type=int, required=True, help="bases per sequence")
    ap.add_argument("--sequences", type=int, default=1)
    ap.add_argument("--individuals", type=int, required=True)
    ap.add_argument("--seed", type=int, default=20261224)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--emit", choices=["none", "binary", "vcf"], default="binary")
    ap.add_argument("--gps", type=Path, help="gps binary: run it on the VCF")
    ap.add_argument("--threads", type=int, default=1)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    t_anc = t_mut = t_emit = 0.0
    sites = trees = skipped = nbytes = 0
    names = [f"chr{i + 1}" for i in range(a.sequences)]
    seqs = None
    vcf = None
    if a.emit == "vcf":
        seqs = write_fasta(a.out / "ref.fa", names, a.length, rng)
        vcf = open(a.out / "founders.vcf", "wb")
        head = ["##fileformat=VCFv4.3"]
        head += [f"##contig=<ID={n},length={a.length}>" for n in names]
        head.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
        ids = [f"I{i + 1}" for i in range(a.individuals)]
        head.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + ids))
        vcf.write(("\n".join(head) + "\n").encode())
    for i, name in enumerate(names):
        ts, ta, tm = simulate(a.model, a.length, a.individuals, a.seed + 2 * i + 1)
        t_anc += ta
        t_mut += tm
        trees += ts.num_trees
        t0 = now()
        if a.emit == "binary":
            path = a.out / f"{name}.bin"
            sites += emit_binary(ts, path)
            nbytes += path.stat().st_size
        elif a.emit == "vcf":
            w, s = write_vcf_records(vcf, ts, name, seqs[i], rng, a.individuals)
            sites += w
            skipped += s
        else:
            sites += ts.num_sites
        t_emit += now() - t0
    if vcf:
        vcf.close()
        nbytes = (a.out / "founders.vcf").stat().st_size
    rss_py = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024

    gps_wall = gps_rss = ""
    if a.gps:
        cfg = a.out / "config.toml"
        ids = ", ".join(f'"I{i + 1}"' for i in range(a.individuals))
        cfg.write_text(
            f'seed = "{"20261224" * 8}"\n'
            '[reference]\nfasta = "ref.fa"\n'
            '[snvs]\ngenotypes = "founders.vcf"\n'
            f'[[populations]]\nid = "P"\nindividual_ids = [{ids}]\n'
            "[reads]\ncoverage = 1\n"
        )
        t0 = now()
        # /usr/bin/time gives gps's own peak: RUSAGE_CHILDREN would count the
        # pages of this Python process copied by the fork before the exec.
        peak = a.out / "gps.maxrss"
        r = subprocess.run(
            ["/usr/bin/time", "-f", "%M", "-o", str(peak),
             str(a.gps), "run", str(cfg), "--output", str(a.out / "gps"),
             "--threads", str(a.threads), "--no-reads"],
            capture_output=True, text=True,
        )
        gps_wall = f"{now() - t0:.2f}"
        if r.returncode != 0:
            sys.exit(f"gps failed:\n{r.stderr[-3000:]}")
        gps_rss = int(peak.read_text().split()[-1]) // 1024

    print("\t".join(str(x) for x in [
        a.model, a.length, a.sequences, a.individuals, sites, skipped, trees,
        f"{t_anc:.2f}", f"{t_mut:.2f}", f"{t_emit:.2f}", rss_py, nbytes,
        gps_wall, gps_rss,
    ]))


if __name__ == "__main__":
    main()
