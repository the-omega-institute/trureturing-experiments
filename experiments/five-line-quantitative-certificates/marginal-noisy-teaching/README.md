# Noisy teaching decisions with known marginals

Run `node independent-replay.js` and `python four-bit-exact.py` (no nonstandard packages). The independent code compares literal finite encoder/decoder strategies with exact skew-prior risk, sharp-regime construction, marginal erasure and exchangeable grouped MAP. The four-bit certificate verifies exact rational lower/upper bounds and all 16 fixed-mask coefficients, not a numerical linear-program solver. See the source-theories mathematical proof. Distinct from intelligence #106/#108 address studies. No native certificate is implied by execution of these scripts.

Additional arbitrary-q controls: `python qary-replay.py` exercises cyclic alphabet sizes 2–5 with heterogeneous marginal masks and independently maximizes finite lesson decisions using exact fractions. Run after the other two scripts. Finite controls do not substitute for the general finite-group proof.
