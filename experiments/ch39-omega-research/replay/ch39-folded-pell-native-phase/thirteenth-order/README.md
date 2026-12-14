# Thirteenth-order deficit near full retention

In the fixed Pell laboratory of the [twelfth-order experiment](../twelfth-order/README.md),
let \(\eta=1-c\) for shared retention \(c\). The seed is
\(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\), the laboratory reader is
\(B=E_{02}+E_{21}+E_{20}-E_{12}\), and the 64 chronological native gates
are pinned at `33b070763fe518b562f133e8d4abe9b2ea54f734`. Words start
at native root 0. For score \(S\), both \(D=1-S/(2\sqrt2)\) and
\(D=1-|S|/(2\sqrt2)\) satisfy
\[
 \inf_{w\ \mathrm{finite}}D(w,\eta)
 =P_{12}(\eta)+\frac{173804898101}{34359738368}\eta^{13}
 +O(\eta^{40/3})\qquad (\eta\downarrow0).
\]
Here \(P_{12}=P_{11}+(50102424777/17179869184)\eta^{12}\).

The lower bound holds uniformly over every finite word, including the
empty word, with lower error bounded by \(C\eta^{14}\). Terminal phase
matching reduces the near-minimal region to twelve suffix jets. The four
minimizing twelve-row suffixes are `001010101021`, `010101010120`,
`101010101021` and `110101010120`. The gap to the next degree-thirteen
coefficient is \(3/67108864\). The two R597 reviews independently approve
the uniform lower estimate and the positive finite upper construction.
[Original proof](THIRTEENTH-PROOF.md) · [R597 lower review](R597-LOWER.md) · [R597 upper review](R597-UPPER.md)

The upper witness has length \(O(\eta^{-1})\) and positive reader score
for every sufficiently small positive real \(\eta\), including count
switches and phase resets. Identity-product prefix blocks feed the
chronological attachment `(0,0,0,8,8,8,8,8,8,8,8,1,37)` with rows
`0001010101021`. The two reserved groups give phase error
\(O(\eta^{20/3})\), contributing \(O(\eta^{40/3})\) to the quadratic
loss. The fixed-strength global crossing and finite attainment remain open.

## Replay

Use Python 3.11 from this directory in the checkout or the extracted
Chapter 39 download. Keep the download directory layout and choose a fresh
output directory for each invocation.

~~~sh
python3 -B replay.py "exact and sampled receipts"
python3 -B replay.py "original evidence" --archive-only
python3 -B replay.py "full receipts" --root-jet
~~~

The default standard-library replay verifies the archive and published
model, regenerates the twelve exact lower jets, and runs the lower
provenance verifier and the upper native audit. The three 80-digit
chronological samples exercise the coarse, medium and whole-bank fine
brackets at two rational defects and a phase reset. The analytic upper
review proves the full unscaled two-group bracket and the all-real
coverage. The optional root jet also regenerates the original formal
calculation with SymPy 1.14.0 and mpmath 1.3.0 installed in the selected
Python environment.

The replay compares fresh stdout, stderr and exits byte for byte and
retains the exact fresh invocations and input hashes. The extracted
`originals` tree holds the historical source files and snapshots,
commands, failed and successful terminal receipts, and the two completed
review receipts. Open the proof and review files inside that tree to follow
their original relative links.
[Original archive](originals.zip) · [Member hashes and source paths](inputs.json)
