"""Summarize the four measured chains and their raw split variance diagnostic."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean, variance

source = Path(__file__).with_name("ch39-regge-lattice-samples.csv")
chains = defaultdict(list)
with source.open() as handle:
    for row in csv.DictReader(handle):
        if int(row["sweep"]) > 1024:
            chains[row["seed"]].append(row)
assert len(chains) == 4 and all(len(rows) == 128 for rows in chains.values())
for order in (1, 3):
    halves = []
    for seed, rows in chains.items():
        values = [float(row["T"])**order for row in rows]
        assert max(float(row["T"]) for row in rows) < -27
        print(order, seed, "mean", mean(values))
        halves.extend([values[:64], values[64:]])
    within = mean(variance(half) for half in halves)
    half_means = [mean(half) for half in halves]
    rhat = (63/64 + variance(half_means)/within)**0.5
    print(order, "pooled mean", mean(half_means), "split Rhat", rhat)
