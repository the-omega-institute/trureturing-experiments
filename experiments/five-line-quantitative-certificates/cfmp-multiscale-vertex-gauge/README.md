# Exact multiscale global vertex-gauge controls

The companion manuscript proves necessity and sufficiency of a global vertex-decoration gauge for arbitrary ordinary hyperideal shared-length sequences with strictly positive limiting local angles. It gives an exact mixed decorated Gram limit, explicit arbitrary-rate realization, and a literal two-rate 18-cell example. The classical mixed angle/decoration characterization and global curvature rigidity of Feng–Ge (arXiv:2502.06497v1) are credited.

Run standard-library Python:

```sh
python3 author_replay.py
```

Expected PASS: 48,000 cofactor/factor, 18,000 Jacobi, 55,374 trigonometric and positivity checks (3,573 accepted panels including 1,000 ideal), 64,480 mixed inverse minor checks, 9,000 face gauge and 9,000 decoration checks, 108 literal face-owner identities, four connected vertex occurrence components of size 18, 4,000 target deficit identities, and 100 exact ray controls. Independent full replay passed. The analytic compactification theorem is not inferred from finite tests; no flat-limit or full-turn existence claim.
