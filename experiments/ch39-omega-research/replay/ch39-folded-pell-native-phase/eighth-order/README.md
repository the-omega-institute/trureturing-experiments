# Eighth-order Pell deficit near full retention

For the fixed Pell seed, laboratory reader, 64 native gates and single shared retention \(c=1-\eta\), the signed and absolute infima over finite words are
\[
 P_7(\eta)+\frac{1436639}{4194304}\eta^8+O(\eta^9)
 \qquad(\eta\downarrow0).
\]
The lower estimate holds at every depth. For every sufficiently small real \(\eta>0\), a positive-reader word of length \(O(1/\eta)\) gives the upper estimate. Both errors are uniform in fractional phase. The exact \(P_7\) budget is infeasible near full retention. Feasibility at the exact eighth-order budget, fixed-retention attainment, least passing lengths and the global crossing remain open. [Derivation](PROOF.md) · [Seventh-order replay](../seventh-order/README.md)

Run from this directory with Python 3.11 or newer. Keep this directory beside the Chapter 39 archive's `phase-envelope` and `seventh-order` directories.

~~~sh
python3 -IBS check_exact.py
python3 -IBS replay_samples.py
~~~

The first command uses exact rational arithmetic for the projective and homogeneous suffix expansions, native prefix products and the two reserve increments. It checks all twelve seven-row cases and 36 eight-row extensions. It binds to the original phase-envelope model by SHA-256 and uses the maintained seventh-order checkers. [Model input](../phase-envelope/model.json)

The second command repeats the twelve 108-digit Decimal samples from the independent upper audit, including the phase reset and both sides of a center-count switch at each of the three scales. It checks the native address words and the laboratory square fold. The analytic estimates in the derivation apply over the continuum of sufficiently small retentions.
