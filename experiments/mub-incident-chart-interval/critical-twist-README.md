# Both-zero covariance arbitrary-twist determinant replay

Companion to the arbitrary-twist chart of source §20 and its new §21 both-zero covariance proof. This excludes **all unit twists when both actual covariance real coordinates vanish**, including both handedness orientations and arbitrary literal incident cubic phases. It gives a qualitative open neighborhood by compactness, not a numerical radius, full small-nonzero covariance exclusion or unrestricted MUB6 result.

The proof reduces the two critical mean gates to the exact real identities

    4*v^2+v-2=0, 4*u^2=v+2, w^2=20*v-11.

Three actual nonconstant Fourier squared magnitudes yield affine equations in the real and imaginary parts of the unit incident cubic. Their original three-column augmented determinant is exactly the negative or positive sign of

    32*u*(v-1)*(4*v^2*w^2-16*v^2-15*v*w^2+44*v+2*w^2-28).

The determinant of the displayed transformed T,D,c rows themselves is negative one half of the original determinant. Substitution of the mean identities reduces the bracket to 384*v-240, and none of the factors can vanish. The argument does not require division by a determinant, solving a numerical shape problem, or a black-box Gröbner solver.

## Reproduce

Python 3 and SymPy are required. Run from repository root with assertions enabled (no -O):

```sh
python3 experiments/mub-incident-chart-interval/critical-twist-replay.py
python3 experiments/mub-incident-chart-interval/critical-twist-independent-replay.py
```

Author checker: exact rational expansion and polynomial remainder division of the mean and coefficient identities, both handedness augmented determinants and final scalar factor. Expected output:

```
PASS 33 explicit critical mean/coefficient/determinant polynomial identities; both handedness cases
```

Independent checker: separately derived the literal critical harmonic profiles and affine coefficient rows and verified both determinant factors and reductions; expected output ends `PASS independent direct harmonic-to-determinant symbolic proof`. The nonauthor mathematical audit also passed the physical sign normalizations, zero covariance handling, literal Fourier phases, mean equations, determinant contradiction and compactness scope.

The native scalar mean/determinant obstruction candidate and the full written physical attachment are separate. This replay checks exact identities, not a full Lean kernelization or a whole arbitrary-twist interval certificate.
