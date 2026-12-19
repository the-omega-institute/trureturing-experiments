# Ninth-order Pell deficit near full retention

For the fixed Pell seed, laboratory reader, 64 native gates and one shared retention \(c=1-\eta\), the infimum of either signed or absolute loss over finite native words is
\[
P_8(\eta)+\frac{19062249}{33554432}\eta^9+O(\eta^{10})
\qquad(\eta\downarrow0).
\]
The lower estimate is uniform in depth, including the empty word. Every finite word exceeds the exact \(P_8\) budget for sufficiently small positive \(\eta\). Positive-reader words of length \(O(\eta^{-1})\) attain the matching estimate with error uniform in fractional phase. The exact ninth-order budget, an explicit interval of validity, fixed-retention attainment and the global crossing remain open in this derivation. [Derivation](PROOF.md)

From this directory, use Python 3.11 or newer.

~~~sh
python3 -IBS check_exact.py
python3 -IBS ../eighth-order/replay_samples.py
~~~

The exact checker compares the terminal-matched projective recurrence and the homogeneous square through degree nine for all 36 candidate suffixes. It checks both signs of the terminal native reader for each suffix. The matched mixed inlet gives a degree-nine loss defect of \(1/20480\) after seven rows and vanishes through degree nine after eight rows. Replacing the eighth-last side by a center adds \(3/262144\) at degree nine. The calculation uses the existing eighth- and seventh-order checkers and their pinned model. [Exact stdout](exact.stdout.json) · [Stderr](exact.stderr) · [Exit](exact.exit) · [Model](../phase-envelope/model.json)

The existing sample replay folds the same twelve native words at 108-digit precision. At each of \(Q=64,129,256\) it checks a phase reset, a phase near the next reset and both sides of a center-count switch. The uniform result follows from the estimates in the derivation, which apply to real \(\eta\) across the switches. [Eighth-order construction](../eighth-order/PROOF.md#uniform-native-witness)

R590 independently approved the all-depth lower comparison and the finite upper construction. The lower audit checked all 36 polynomials and reconstructed the twelve witness address streams. The upper audit checked the tail, the two reserve increments and uniform phase bracketing. [Lower receipt](reviews/lower.json) · [Lower exact output](reviews/lower-exact.stdout.json) · [Witness hashes](reviews/witnesses.stdout.json) · [Upper receipt](reviews/upper.json) · [Upper exact output](reviews/upper-exact.stdout.json)
