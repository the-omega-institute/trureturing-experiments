# Exact physical common Kramers-clock signatures

Run with Python 3 (standard library only):
```sh
python3 finite_family_criterion.py
python3 exceptional_fourier_fiber.py
```

The first replay checks all actual ray pairings and common normalized determinant-phase row signatures. For F6 and D F6 each has 11 H2-compatible pairings and 6 determinant-rank-one pairings across 4 shared row matchings, with disjoint family signatures. A shared diagonal clock still exists. 128 exact synthetic physically paired packet families (384 Gram controls) recover the constructive quaternion block and clock conditions after arbitrary allowed ray rephases/permutations.

The second replay uses exact arithmetic in Q(zeta12,d) with d²−(1−sqrt3)d+1=0. Published completeness of the 48 biunimodular F6 lines is an input (Grassl, arXiv:quant-ph/0406175); the program verifies all 48 line controls and exhaustive 300-edge orthogonality graph, 16 six-cliques, 72 possible projective pair antiunitaries, all six square-minus-one candidates, and every compatible clock on every designated fixed basis. Triple distribution is 12 nonGaussian (12 antiunitaries,3 Kramers,2 clocks),2 Gaussian (36,6,4),2 Gaussian (0,0,0). Among 120 unordered pairs of distinct known third bases, 36 have 2 common antiunitaries but no Kramers,48 have 6 anti and 3 Kramers,29 have none,6 have 12 anti and 3 Kramers,1 has 36 anti and 6 Kramers. Exactly 55 of the 120 have a common physical J-clock signature. These pairs are not assumed mutually unbiased; no newly proven Fourier nonextendibility or unrestricted MUB6 assertion.

Both replays completed author EXIT0 and independent nonauthor full replay EXIT0, matching exact reported counts; independent mathematical review passed the constructive criteria and finite classification. Written-level proof plus exact finite checks, not kernel verification.
