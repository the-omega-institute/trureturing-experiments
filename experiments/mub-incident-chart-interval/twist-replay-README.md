# Exact common-normal and arbitrary-twist harmonic controls

Companion to [MUB_RELATIVE_MEAN_ELLIPSE §20, source PR #1436](https://github.com/the-omega-institute/trureturing-source-theories/pull/1436) and the merged [literal Incident interval certificate #4034](https://github.com/the-omega-institute/trureturing-experiments/pull/4034). These are exact algebra controls of the upstream normal-direction rephasing and the remaining arbitrary-twist linear criterion, **not** an all-twist shape-exclusion certificate. The theorem and proof are in the source-theories manuscript.

Run from the repository root with Python 3 standard library only and assertions enabled (no -O):

```sh
python3 experiments/mub-incident-chart-interval/twist-replay.py
python3 experiments/mub-incident-chart-interval/twist-independent-replay.py
```

Author checker: exact field Q(sqrt(3),i) and exact rational unit modes reconstruct cyclic length-three real Fourier rows. Among 900 panels are 400 literal scaled physical Incident pairs (including zero and real covariance endpoints); all 400 satisfy their own literal row norm and incident flatPair gates. Arbitrary additional panels test the polynomial identities without assuming row norm. The checker compares the four literal quaternion pointwise products after arbitrary twist with their normalized zero/nonzero Fourier formulas; the common first-mode phase is removed only from nonzero coefficients. Also checks exact quaternion relative rephasing. Expected output:

```
PASS 900 exact panels 400 actual Incident pair panels 10800 Fourier product coefficient identities 10800 twisted direct Fourier and norm identities 2700 quaternion relative rephasing identities
```

Independent checker: separately implemented rational complex coefficient convolution, no raw DFT rounding or shared implementation of the author's row reconstruction, 1,000 rational unit-mode panels and 18,000 exact normalized harmonic and affine mass equalities.

The six physical twist masses are affine in the two real coordinates of a unit complex twist; rank/Cramer and unit-circle conditions give an exact finite test for fixed actual ordered shapes. Shared-normal endpoint twists are ruled out by the previously merged Incident interval certificate. The residual all-three-independent-normal shape existence problem and unrestricted dimension-six MUB quartet classification are not asserted settled.
