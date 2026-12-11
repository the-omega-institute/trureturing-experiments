# An off-ray PPT upper witness for the fixed four-port mask

Use the real trace-one state on R^5 tensor R^5 with the fixed 48 wide and 352 narrow four-port tests. The width is the maximum centered projective deviation weighted by one on a wide port and by two on a narrow port. An exact witness has purity 49/625 and width strictly below 176400000001/50000000000000. The same witness is available on the purity-floor domain.

The neighboring JSON data encode two rational matrices that define the secant line. Subtract the mean diagonal of the seed to obtain a traceless matrix B. The reference matrix P has squared Frobenius norm 24. With D = B − P, the second sphere intersection A = P − 2⟨P,D⟩D/⟨D,D⟩ is rational and traceless and has squared Frobenius norm 24. The candidate state is (I + A)/25.

The verifier checks 25 leading determinants in each of the two shifted pencils for the original state and its Bob partial transpose. The resulting strict lower bound on both spectra is 9/2500000000000. It performs all 400 strict interval tests in each normalization. The unique binding projective port has zero-based ordinal 126 and positive deviation. An exact even-part minor also separates the witness from the specified two-dimensional anchor span.

Run the standalone verifier.

```sh
python3 -IB experiments/quantum-geometry/replay/flat-product-ppt-off-ray.py
```

This upper witness leaves the optimal width and feasibility at 1/10200 open.
