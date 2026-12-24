# /// script
# requires-python = "==3.13.*"
# dependencies = ["msprime==1.4.5", "tskit==1.0.4", "demes==0.2.3"]
# ///
"""Startup probe: import the stack and run a tiny simulation."""
import time
t0 = time.clock_gettime(time.CLOCK_MONOTONIC_RAW)
import msprime, demes, numpy  # noqa: E401
t1 = time.clock_gettime(time.CLOCK_MONOTONIC_RAW)
ts = msprime.sim_ancestry(10, population_size=10_000, sequence_length=100_000,
                          recombination_rate=1e-8, random_seed=1)
ts = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=2)
t2 = time.clock_gettime(time.CLOCK_MONOTONIC_RAW)
print(f"import {t1-t0:.3f} tiny_sim {t2-t1:.3f} sites {ts.num_sites}")
