"""Cost of microsatellite mutations with msprime: one call per tract vs one per group."""
import importlib.util, sys, time
import numpy as np
import msprime

spec = importlib.util.spec_from_file_location(
    "proto", "/home/ximo/devel/genome_population_simulator/benchmarks/version-2/prototipo_fundadores.py")
proto = importlib.util.module_from_spec(spec); spec.loader.exec_module(proto)
now = proto.now
RATE_PER_UNIT, BIAS, MAX_UNITS = 5e-5, 0.5, 200

def model_for(units):
    n = MAX_UNITS  # states 1..MAX_UNITS
    root = np.zeros(n); root[units - 1] = 1.0
    return msprime.MicrosatMutationModel(s=0, u=BIAS, v=0, p=1, m=1, lo=1, hi=MAX_UNITS,
                                         root_distribution=root)

def ratemap(L, tracts):
    pos, rate = [0.0], []
    for p, u in sorted(tracts):
        if p > pos[-1]:
            rate.append(0.0); pos.append(float(p))
        rate.append(RATE_PER_UNIT * u); pos.append(float(p + 1))
    if pos[-1] < L:
        rate.append(0.0); pos.append(float(L))
    return msprime.RateMap(position=pos, rate=rate)

model, length, inds, ntr = sys.argv[1], int(float(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4])
t0 = now()
ts = msprime.sim_ancestry(samples=proto.samples(model, inds), demography=proto.demography(model),
                          ploidy=2, sequence_length=length,
                          recombination_rate=proto.recombination(model), random_seed=7)
t_anc = now() - t0
rng = np.random.default_rng(3)
pos = rng.choice(length - 2, size=ntr, replace=False) + 1
units = rng.integers(3, 21, size=ntr)
# one call per tract
t0 = now(); muts = 0; alleles = []
for i, (p, u) in enumerate(zip(pos, units)):
    m = msprime.sim_mutations(ts, rate=ratemap(length, [(p, u)]), model=model_for(int(u)),
                              discrete_genome=True, random_seed=100 + i)
    muts += m.num_mutations
    for v in m.variants():
        alleles.append(len(set(v.genotypes.tolist())))
t_each = now() - t0
# one call per group of equal units
t0 = now(); groups = 0
for u in np.unique(units):
    sel = [(p, int(u)) for p, uu in zip(pos, units) if uu == u]
    m = msprime.sim_mutations(ts, rate=ratemap(length, sel), model=model_for(int(u)),
                              discrete_genome=True, random_seed=1000 + int(u))
    for v in m.variants():
        v.genotypes
    groups += 1
t_group = now() - t0
print(f"{model}\t{length}\t{inds}\ttrees={ts.num_trees}\tedges={ts.num_edges}\tt_anc={t_anc:.1f}"
      f"\ttracts={ntr}\tper_tract_total={t_each:.2f}\tper_call={t_each/ntr*1000:.1f}ms"
      f"\tgroups={groups}\tgrouped_total={t_group:.2f}"
      f"\tmean_mut_per_tract={muts/ntr:.1f}\tmean_distinct_alleles={np.mean(alleles):.1f}"
      f"\tmax_alleles={max(alleles)}")
