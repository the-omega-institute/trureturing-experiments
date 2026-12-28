# RT: sharp two-contact bound for distinct positive gauges

The companion source-theories manuscript proves an exact arbitrary finite-incidence structural theorem conditional on an optimal symmetric PSD diagonal-gauge allocation with pairwise distinct positive gauges. Every maximizing product-law certificate has local moment rank at most two, and can be compressed to at most two product contacts per row without changing its moments, normalization, or shared prices. The earlier literal rational-cap construction in [source #1437](https://github.com/the-omega-institute/trureturing-source-theories/pull/1437) shows sharpness. The stronger restrictions are at most four distinct positive-price groups, or at most three positively priced labels when all Schmidt ranks are deficient.

Run both independent exact Python standard-library checks:

```sh
python3 author_replay.py
python3 independent_replay.py
```

The author checks 600 grouped profiles and 300 generated singular positive-offdiagonal PSD tridiagonals; the independent checker uses 324 distinct algebra panels, 350 planar Gram panels, and the literal #1437 contact matrix. These exact arithmetic checks corroborate the written proofs, not replace their universal algebraic arguments. This is not a claim about tied gauges, non-gauge optimums, unrestricted RT, or a native Lean proof of the full finite-law compression.
