# Waist readouts under the calibrated models

These replays support Appendix G of *OMEGA Unification*. They use the assumptions of the corresponding book passages. The calculations verify the model's bounds and conditional consequences.

## Six projection means

Assume the endpoint-aligned equal-time routes have a common oriented normal and repeatable calibrated spins. A simulator uses words of norm-two and norm-five letters that fix that normal, repeats one word per lap and can take inverse laps. The cost is the number of norm-five letters per lap across both arms. The observation consists of six labeled mean energies after erasing the individual lap, ordinate and word labels.

The finite-window calculation uses the two certified simple ordinates below 23. It checks the projection energies with Gaussian integers. The six-mode lower bound is between 2.24815631 and 2.24815632 at zero error and exceeds 1.95303631 at reporting radius 0.014 for each preparation. The lower bounds allow mixtures of words.

The limiting calculation uses the Haar-phase law obtained from the fixed-frequency Landau estimate under RH. It checks a 16,384-panel lower bound above 1.94923991 and a selector with cost below 1.94924106. The limiting calculation uses bounded error on grid cosines and the three indicated selector strips for the upper bound.

From the repository root, with Python 3.9 or later:

```sh
python3 -B experiments/ch39-omega-research/replay/waist-readout-bounds/waist-projection-finite.py
python3 -B experiments/ch39-omega-research/replay/waist-readout-bounds/waist-projection-limit.py
```

[Original derivation and replay](https://github.com/the-omega-institute/trureturing-books/issues/6171#issuecomment-7357928184) · [Context and two-ordinate certificate](https://github.com/the-omega-institute/trureturing-books/blob/901e8de351c20207a1dfee04399fc5e66c25627b/books/omega-unification/en/appendix-a-window-cutoffs-and-path-memory.md#ou-app-two-axis-weight-recovery)

## Six clicks with a contiguous hidden schedule

Assume RH and the stated catalogue enclosure. The first 21 catalogue entries are simple, exhaust the positive ordinates below 80 and lie within $3\cdot 10^{-9}$ of their listed centers. The two positive quadrature rules match moments through degree four. On each route, a shared schedule divides six conditionally independent clicks into contiguous blocks. Each block draws its height independently from that route's rule. Registration flips have probabilities 0.0001 and 0.01. The affine score at shot 3 is constant and the other five scores use the full allowed slope.

The replay checks 128 setting and schedule pairs. The route contrast for that setting is proportional to the probability of a full hold. Its coefficient is between $2.37129\cdot10^{-6}$ and $2.37146\cdot10^{-6}$, including the catalogue errors and the first Li tail. It also reproduces the noncontiguous split that yields the full-hold law. The contiguity condition is necessary for the claimed identification.

Pass the [fixed catalogue](https://github.com/the-omega-institute/trureturing-books/blob/a3fd5f45de0398f501a1c7c5796bbade72aeb663/books/omega-unification/films/two-quaternion-clocks/data/zeros.json) to the program on standard input. Its SHA-256 is `b5410a264153f7cbbde595bf1d40090a85c0370fb51d86b62458b5828d6c2127`. From the experiments root with a local books checkout:

```sh
git -C "$BOOKS" show a3fd5f45de0398f501a1c7c5796bbade72aeb663:books/omega-unification/films/two-quaternion-clocks/data/zeros.json |
  python3 -B experiments/ch39-omega-research/replay/waist-readout-bounds/waist-six-click-reuse.py
```

[Original derivation and replay](https://github.com/the-omega-institute/trureturing-books/issues/6171#issuecomment-7385406263) · [Frozen first Li bound](https://github.com/the-omega-institute/trureturing/blob/daf7d48d1b627026afa5c1d9389eb877020dd425/D5/S3/Weil/ZeroData/ActualReciprocalSquareBounds.lean#L332)
