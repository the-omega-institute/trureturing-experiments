# RT: exact pair-only optimality test and forced higher-support contacts

For any given feasible actual allocation at 0<t<1, the companion written theorem characterizes pair-only maximizing product laws by a finite SOCP with shared prices as variables (linear program if all diagonals unsaturated). In an all-unsaturated fixed-price row, exact capacitated edge-degree feasibility is equivalent to finite signed cuts. Mixed saturated/unsaturated priced labels or bidirectionally active priced triangles force some nonpair contact. This is not a solver for unrestricted RT.

Run standard-library Python:

```sh
python3 author_replay.py
python3 independent_replay.py
```

Author Fraction exact: 500 degree-box profiles via vertex enumeration versus all sign cuts, 275 feasible,2,000 threshold integrations; 200 actual pair-only positive-cap network optima containing 2,128 unsaturated pair rows. For sharp ternary #1460's fixed prices, exact cut violation 14951/49009950 detects no pair-only law (the separate sharp theorem excludes all alternative price patterns). Independent exact Fourier–Motzkin elimination versus exhaustive cuts on 160 arbitrary small graphs, 60 feasible,14,400 ternary cuts and1,000 threshold identities. Independent proof PASS; finite controls corroborate, not substitute for universal argument.