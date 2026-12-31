# Exact uniform selected-outcome SOS certificate for k=3

Single rational-parameter Gram family covers every integer n>=5 at all t>=4. This is the entire n>=2 slice with earlier n=3, credited Ganz n=4, and elementary n=2. It is not a claim for k>=4,n>2. Where actual 3-UMs exist, the universal physical optimum equals the selected-sum bound. No existence statement at unresolved orders.

Reproduce (Python 3.12, SymPy 1.14, NumPy/SciPy only for rejection prescreen):

```sh
sha256sum -c SHA256SUMS
python verify-coefficients.py
python verify-positivity.py
```

Exact checks reconstruct 1121 original formal summed-word rows (958 upper Gram entries, 28325 coefficients) and 650 positive-definite Bernstein coefficient matrices with 650 positive denominator coefficients over the complete rational interval [0,49/50]. No numerical value accepts a positivity result; finite coefficient tests certify every real point by Bernstein positivity. `gram.json.gz` contains raw JSON SHA256 394db3a8d6ee5ebf8892fea9e59fdf28a2a6a8adc71f61da96bd80d708e03a43. The companion source proof describes actual projector reduction and fixed-outcome covariance, parameter mapping and prior result credit.
