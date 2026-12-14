# Eleventh-order Pell deficit near full retention

Fix the seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the
laboratory reader \(E_{02}+E_{21}+E_{20}-E_{12}\), the 64 native gates and
one shared retention \(c=1-\eta\) per word. The infimum of either signed
or absolute loss over finite native words is
\[
P_{10}(\eta)+\frac{908470699}{536870912}\eta^{11}+O(\eta^{12})
\qquad(\eta\downarrow0).
\]
For sufficiently small positive \(\eta\), every finite word, including the
empty word, exceeds the exact \(P_{10}\) budget by at least
\((908470699/1073741824)\eta^{11}\). For every such real \(\eta\), a
positive-reader word of length \(O(\eta^{-1})\) attains the matching upper
estimate with uniform error across phase and count switches. Fixed-retention
attainment, a certified numerical cutoff, shortest passing lengths and the
global crossing remain open.
[Proof](PROOF.md) · [Independent lower review](REVIEW-lower.md) · [Independent upper review](REVIEW-upper.md)

## Replay

Run from this directory with Python 3.11.2. The full replay uses SymPy 1.14.0
for the original and independent upper symbolic checks. The lower audit
uses the Python standard library.

~~~sh
python3 -IBS replay.py archive-check --archive-only
python3 -B replay.py replay-output
~~~

The archive check verifies the shared model hash and the list, metadata and
SHA-256 of the original files. The full replay compares the shared model's
seed, reader, frames and gates with the pinned Lean sources through the
existing native model loader. It runs the existing R593 exact and 110-digit
native checks, the R594 rational lower audit, and the R594 exact and 85-digit
native upper checks. The seven R593 words are among the 23 independently
replayed by the upper audit. The numerical replays cover finite samples. The
uniform lower and upper estimates follow from the analytic proofs.
[Shared model](../phase-envelope/model.json) · [Tenth-order proof and replay](../tenth-order/README.md)

The output directory retains each fresh command, working directory,
environment, stdout, stderr and exit. The two R593 outputs embed input
paths. The comparison checks these paths at their extracted locations and
requires all remaining bytes to match the historical stdout. The other
three stdout streams and all five stderr and exit records match byte for
byte. The original reports, commands, streams and binary address words are
under `originals/` in the replay output. Open the reports there to follow
their historical relative evidence links.
[Original evidence ZIP](originals.zip) · [Member and SHA-256 index](inputs.json)
