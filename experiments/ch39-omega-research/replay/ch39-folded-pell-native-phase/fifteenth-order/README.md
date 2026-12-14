# Fifteenth-order deficit near full retention

Use the fixed Pell seed \(ww^{\mathsf T}/10\) with
\(w=(2,1,1,-2)^{\mathsf T}\), reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\),
and the chronological 64-gate alphabet at
`33b070763fe518b562f133e8d4abe9b2ea54f734`, starting from root 0.
Every gate uses the same retention \(c=1-\eta\).
[Model and dynamics](../phase-envelope/README.md)

For score \(S\), let \(D\) denote either \(1-S/(2\sqrt2)\) or
\(1-|S|/(2\sqrt2)\). As \(\eta\downarrow0\), the infimum over finite
words is
\[
\inf D=P_{14}(\eta)+\frac{1085256269027}{68719476736}\eta^{15}
       +O(\eta^{241/16}).
\]
Here \(P_{14}=P_{13}+(4882184322501/549755813888)\eta^{14}\).
[Fourteenth-order proof dependencies](../fourteenth-order/README.md)

The R600 lower review gives
\(D\ge P_{14}+(1085256269027/68719476736)\eta^{15}-K\eta^{16}\)
uniformly over all finite words, including the empty word, for all
sufficiently small \(\eta>0\). It uses the R598 all-word localization
and mass invariant. The two exact rational recurrences agree on twelve
terminal-matched jets. The minimizing fourteen-row suffixes are
`00101010101021`, `01010101010120`, `10101010101021` and
`11010101010120`. The next centered coefficient is larger by
\(3/1073741824\).

The R600 upper review gives a positive-reader word of length
\(O(\eta^{-1})\) for every sufficiently small real \(\eta>0\), including
count switches, phase resets, and exact ties. It uses the reviewed
compact-box estimates, initial bracket and matched expansion. The
terminal phase is within \(O(\eta^{241/32})\) of
\[
y_{\mathrm c}=\frac{3}{16}\eta^3+\frac{15}{64}\eta^4+
\frac{301}{2048}\eta^5+\frac{253}{2048}\eta^6+
\frac{12055}{65536}\eta^7 .
\]
The squared phase error gives the \(O(\eta^{241/16})\) upper remainder.

The exact attachment after the identity-product phase prefix uses
chronological addresses
`(0,0,1,0,8,8,8,8,8,8,8,8,8,8,1,8)`.
Its rows are `0011010101010120`, ending in `11010101010120`.
It has 15 side rows, one center row, lag \(-8\) including incoming row
0, native product \(I\), and reader pullback \(P^{\mathsf T}BP=+B\).
The fixed-retention global crossing and finite attainment of the infimum
remain open.

## Replay

Keep the Chapter 39 download directory layout. Run from this directory
with Python 3.11 or later and a fresh output directory.

~~~sh
python3 -B replay.py "order-15 receipts"
python3 -B replay.py "order-15 full receipts" --full
~~~

The default replay verifies archive and input hashes, checks the two
completed approvals, and compares the shared model with the pinned Lean
tables. It regenerates the R600 rational lower and phase/attachment
checks and the R599 phase arithmetic. The full replay also reruns the
R599 matched jets and attachment searches with SymPy 1.14.0 and mpmath
1.3.0. Each command compares its stdout, stderr and exit with the
historical receipt.

The extracted `originals` tree retains the exact original scripts,
input snapshots, commands, stdout, stderr and exits, including the
initial unsuccessful attempts. The `sources` entries in the manifest
locate the R599 `PROOF.md` files and both R600 `REVIEW.md` files.
The analytic arguments in those reviews establish the uniform lower
bound and the all-real upper construction.
[Original evidence](originals.zip) · [Manifest](inputs.json)
