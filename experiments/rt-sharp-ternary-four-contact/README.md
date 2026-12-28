# RT: sharp universal ternary four-contact compression

The companion proof gives at most four tight product contacts preserving full L,N for every optimal row with at most three positively priced labels, with a stronger affine-line/fixed denominator ratio argument forcing ternary symmetrizability and two-contact compression when an interior line occurs. A new explicit rational single-row incidence optimum n=(1,2,3), k=1 requires exactly four; it uses a known generalized Choi-positive boundary row, not a new positivity result. A self-contained exact cyclic cleared-polynomial identity directly proves its gate and classifies all four zero rays. Unique optimizing contact weights and all price/cap identities are exact.

Run Python (independent quadrature replay uses SymPy exact rational polynomials):

```sh
python3 author_quadrature_replay.py
python3 independent_quadrature_replay.py
python3 author_sharp_witness.py
python3 independent_sharp_witness.py
python3 author_choi_polynomial.py
python3 independent_choi_polynomial.py
```

Author quadrature: 120 actual gauge-line rows,28,080 full moment values,480 orthogonality identities,480 root signs,2,160 exact divisions. Independent:24 rational measures,96 orthogonality,192 integration remainders,24 exact Sturm root controls;35 arbitrary positive ray panels,630 degree-six numerators,1,890 literal L,N values (ray algebra, not sampled physical optima). Sharp witness both exact separate implementations: actual Choi gauge moments, cap vector, route-price equalities/inequalities, full dual energy, unique positive nullspace ray. Positivity follows the exact elementary polynomial certificate, with Cho–Kye–Lee prior theorem credited. Author symbolic expansion + 4,800 rational controls/160 zero rays, independent formal expansion +2,912 rational controls/192 zero rays. Scope effective finite incidence, not unrestricted RT.