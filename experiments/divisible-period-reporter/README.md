# Divisible-period binary pattern reporter: exact replay

This is a finite combinatorial check of the fixed-suite total input length benchmark, extending the model and noiseless prefix/splitter reduction in [Research #482](https://github.com/the-omega-institute/trureturing-research/issues/482). It is separate from the transient and feedback problem in [Research #483](https://github.com/the-omega-institute/trureturing-research/issues/483). It does not settle the (d=q/4) regime and is not a formal proof.

The model is the suffix reporter for the unbordered word `01^(d-1)`, a primitive binary table of period (q), with (q divides d). A single shared output Hamming allowance of (e) substitutions and (s) erasures corresponds to distance (k=2e+s+1). With minimum splitter cardinality (b) and minimum cyclic support span (W) among size-(b) splitters, the written theorem gives exactly (k(d-1)+db+W) on (k) copies, or (k(d-1)+db+max(0,W-1)) allowing arbitrary copies.

From the repository root run:

```sh
node experiments/divisible-period-reporter/replay.js
```

Expected exact output:

```json
{"placement":5472,"tablePanels":150,"historyPairs":549756}
```

The placement calculation uses literal subset DP for earliest aligned ordered occurrences and partitions across prefix-bearing and ordinary words. The second check searches minimum splitter multisets and replays literal reporter traces for every primitive binary table with 2 ≤ q ≤ 5, (d=q), 1 ≤ k ≤ 3, over long histories including all possible suffixes of length (d-1). The finite check corroborates the general proof but does not replace it.
