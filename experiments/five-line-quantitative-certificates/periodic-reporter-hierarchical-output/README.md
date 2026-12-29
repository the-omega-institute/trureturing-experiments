# Exact hierarchical output corruption for a periodic pattern reporter

Run from this directory:

```sh
node replay.js
```

The program tests the fixed-length observation model with tagged entire-transcript and slot erasures, whole-transcript substitutions, local per-copy slot budgets, and global slot budgets. The exact independent operation enumerator works separately from the pair-distance criterion. It also constructs reachable residuals and verifies literal pattern-reporting traces, distinguishing-copy lower-bound pairs, and robust test suites.

Reference: [research #478](https://github.com/the-omega-institute/trureturing-research/issues/478) (noiseless forced-prefix characterization); [protected PeriodicReport supplier](https://github.com/the-omega-institute/trureturing/blob/dev/D5/S0/Automata/PeriodicReport.lean) (blob 9f14c6eecc085bbd63e4ebd4b44cfa0a6a4d9ec8, desiredNat and desiredTraceNat). The new written proof is the hierarchical ball criterion and exact robust copy complexity, not the noiseless implementation task [#47928](https://github.com/the-omega-institute/trureturing/issues/47928).

Expected exact output: 464 channel panels, 43776 suite pairs, 1057408 observation membership tests, 768 literal staged ball comparisons; 1395 reporter panels, 10969362 history trace comparisons, 2112 forced pairs, 257088 continuation tests, 10091 feasible constructions, 248882 robust residual pairs, 2464 impossible local-noise panels and 1134 phase-only constructions. A separate independently written literal operation enumeration confirmed 11648 pair comparisons. No external dependencies, floating evaluations, or experimental claim about adaptive inputs or state-transition noise.

