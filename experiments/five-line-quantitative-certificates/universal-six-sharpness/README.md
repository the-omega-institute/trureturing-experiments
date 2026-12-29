# Sharpness of the universal degree-six group-observer bound

Exact exhaustive certificate excluding lower-degree true holes in C9 and C3². The explicit degree-six signed-lattice true holes of [source #1541](https://github.com/the-omega-institute/trureturing-source-theories/pull/1541) and [experiment #4141](https://github.com/the-omega-institute/trureturing-experiments/pull/4141), together with this proof, give h(C9)=h(C3²)=6, so the universal bound is sharp.

The code enumerates all independent-translation-orbit representatives of the two abelian input multisets, with unordered pairs by exchange. All signed positive-absent integer candidates use the actual generated tripod lattice group moment. Exact support and coordinate-range filters, followed by rational linearly independent simplex membership, cover every real feasible point, including lower-dimensional cases.

```sh
python sharpness-six-replay.py
```

Python standard library only. Independent author and reviewer executions match: 24,125 input pairs; 1,378,700 signed positive-absent; 118,569 support-compatible; 252 coordinate-box candidates; 3,168 independent simplex checks; zero feasible through degree five. The optional `--include-C11` extension is not required for the independently certified C9/C3² exact minima or claimed as part of this theorem.

This is a computer-assisted exact finite proof, not a sampled exclusion or a native Lean proof; it asserts neither all odd-group minima nor world-priority.
