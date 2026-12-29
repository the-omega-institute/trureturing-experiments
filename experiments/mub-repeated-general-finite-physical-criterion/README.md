# Full-support repeated-row finite physical feasibility criterion replay

Run `python experiments/mub-repeated-general-finite-physical-criterion/repeated_general_finite_physical_criterion.py`. Exact standard-library Fraction, multiquadratic and symbolic polynomial arithmetic. No floating point.

Expected output:
```
2 intrinsic spectral,2 in-plane,3 transverse symbolic identities including all signs
16 exact repeated abstract panels,240 plus/minus overlap identities
200 exact repeated pair physical identity panels,800 component-mass/cross identities
4 exact equilateral conic roots,2 mixed candidates,6 nonzero fixed physical gates
729 exact binary quadratic determinant/discriminant checks
108 exact raw complex Gram and108 relative norm controls, normalized physical entries 1/6
```

Author and independent replay passed. The companion analytic theorem gives a complete finite physical feasibility iff in the full-support repeated-row chart: balanced-anchor locus directly feasible, otherwise at most four conic intersections and two signs per root, with finite fixed-subspace rank/quadratic tests. It covers every orientation degeneracy and genuine-ray reconstruction, and excludes an exact second all-three-imbalance point (mu=(1/16)^3) with a relative open neighborhood. It does not assert general all-three-unbalanced exclusion or arbitrary MUB6 quartet resolution.
