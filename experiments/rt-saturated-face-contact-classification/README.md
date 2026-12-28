# RT: exact contact classification on saturated-diagonal priced faces

For a feasible actual incidence optimum at positive loss below one with saturated own-route diagonals on positively priced sources, every priced-pair effective matrix entry equals the clipped square-root source price ratio. Exact classes reduce to a complete ordered factor-width-two contact cone; its comparison matrix is PSD iff the exact product-law moments admit the required pair-contact decomposition. For three or more classes, the minimum contact count of the fixed-price row is exactly the binomial class-pair count, attained by an exact monotone Hamilton-cycle fill. The source theorem includes the converse global optimality criterion under cap slack and zero-price route conditions. It does not cover arbitrary unsaturated diagonals or claim unrestricted RT.

Run standard-library Python:

```sh
python3 author_replay.py
python3 independent_replay.py
```

Exact author controls: 4,800 clipped profiles, 1,123 PSD moment matrices and 1,028 comparison PSD (strict distinction). 400 actual rational-cap optimum instances, heterogeneous ranks/full-rank clusters, 36,741 route-price comparisons, 3,487 caps, 1,909 Hamilton boxes; also 48 single clusters and 13 singular comparison boundaries. Separate independent Fraction replay EXIT0: 142 rational profiles, 14,073 reciprocal/clipped moment identities, 622 cluster identities, 602 weighted comparison inequalities, 103 Hamilton compositions, 564 invariant box rows, 206 exact root endpoint signs and 142 dual equalities. Includes singular and nonuniform witnesses. The general mathematical proof is separate from finite replay.