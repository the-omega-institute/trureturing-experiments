# Tenth-order Pell deficit near full retention

Fix the Pell seed, laboratory reader, 64 native gates and common retention
\(c=1-\eta\). As \(\eta\downarrow0\), the infimum of either signed or
absolute loss over finite native words is
\[
P_9(\eta)+\frac{131665715}{134217728}\eta^{10}+O(\eta^{11}).
\]
The lower estimate is uniform in finite depth. Every finite word exceeds the
exact \(P_9\) budget for sufficiently small positive \(\eta\). For each such
\(\eta\), a positive-reader word of length \(O(\eta^{-1})\) gives the matching
upper estimate, uniformly across fractional-phase and reserve-count switches.
The eleventh-order bound excludes the exact tenth-order budget for
sufficiently small positive \(\eta\). An explicit retention cutoff,
fixed-retention attainment, shortest passing lengths and the global
crossing remain open. [Eleventh-order proof and replay](../eleventh-order/README.md)
[Proof](PROOF.md) · [Independent lower review](REVIEW-lower.md) · [Independent upper review](REVIEW-upper.md)

## Replay

Run these commands from this directory. The full byte comparison uses Python
3.11.2 with SymPy 1.14.0 and Python 3.13 for the independent upper audit. Supply
the latter interpreter's absolute path if it is installed elsewhere. The
replay uses `sha256sum` to check the original input and output manifests.

~~~sh
python3 -IBS replay.py archive-check --archive-only
python3.11 -B replay.py replay-output --upper-python /usr/bin/python3.13
~~~

The archive check validates the exact member list, metadata and SHA-256 of
each original file. The full replay also runs the inherited seventh-, eighth-
and ninth-order checkers, the R591 coefficient, tail and finite-word checks,
and the two R592 independent checks. It compares raw stdout, stderr, exit
records and binary words. Every fresh command records its working directory,
arguments, environment, raw outputs and exit status. The R591 tail and finite
checks load the existing portable model through the seventh-order checker.
The independent reviews retain the Lean model blobs they originally used.
[Earlier replay](../ninth-order/README.md) · [Shared model](../phase-envelope/model.json)

The output directory contains the extracted `originals` tree with the report
links' original relative layout, all historical command receipts, and the
retained failure or interrupted runs. The proof and both reviews above match
their originals byte for byte. [Original ZIP](originals.zip) · [Source and SHA-256 index](inputs.json)
