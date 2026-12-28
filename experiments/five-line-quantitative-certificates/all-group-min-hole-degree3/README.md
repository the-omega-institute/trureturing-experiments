# Exact all-group minimum observation-hole degree through three

Companion to the source-theories all finite-group minimum-hole theorem and actual protected-dev signed criterion [trureturing #47903](https://github.com/the-omega-institute/trureturing/pull/47903). Prior degree-two and odd-order degree-three proofs are [source #1507](https://github.com/the-omega-institute/trureturing-source-theories/pull/1507) and [#1512](https://github.com/the-omega-institute/trureturing-source-theories/pull/1512).

For the four literal observation slots `(x,y,xy,yx)`, a true hole is a point in the real nonnegative cone and actual signed integer lattice but not the nonnegative integer image. The theorem proves minimum degree 2 iff an eligible involution exists; otherwise minimum degree 3 iff a nonidentity odd-order element is conjugate to its inverse or 3 divides the order of the third lower-central subgroup. No hole through degree three does not imply normality. The general theorem is written proof, independently mathematically audited, not an entire native Lean theorem or numerical extrapolation.

Run with Python 3, NumPy and SymPy:

```sh
python min3-all-replay.py
```

The program computes exact matching convex-hull integer points and independently tests actual signed compatibility using integer Hermite normal form of the paired literal four-slot rectangle residual. The full 26 group sweeps normalize inputs by x→xa⁻¹, y→ay, preserving the forward word and conjugating the reverse word. Three larger groups use deterministic 20,000-panel samples, with an explicit Jordan81 order-three third-lower-central-subgroup witness. In all:

- 1,148,784 input panels
- 38,498 ambient mass-three holes, of which 9,310 belong to the actual signed lattice
- One additional explicit signed Jordan81 witness
- Four exact rational support witnesses: V4 central commuting six-cycle rejected by signed lattice; Q8 central commuting six-cycle accepted; Q8 central crossed reverse six-cycle rejected; C4 order-four seven-cell support rejected.

Both author and independent full replay completed with exit code zero and matching totals. These controls test all cases in the proof but do not replace its universal argument or assert a full enumeration in the three sampled groups.
