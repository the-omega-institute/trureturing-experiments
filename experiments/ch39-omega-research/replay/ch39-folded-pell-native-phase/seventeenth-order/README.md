# Seventeenth-order deficit near full retention

Use the fixed Pell seed \(Z_0=ww^{\mathsf T}/10\) with
\(w=(2,1,1,-2)^{\mathsf T}\), native root 0, and the 64 chronological
gate addresses pinned at `33b070763fe518b562f133e8d4abe9b2ea54f734`.
A word uses the same retention \(c=1-\eta\) at every beat. For address \(g\),
set \(Y=G_g ZG_g^{\mathsf T}\), \(M=cY+\eta\operatorname{diag}(Y)\), and
\(Z'=M^2/\operatorname{tr}(M^2)\). The fixed laboratory reader is
\(B=E_{02}+E_{21}+E_{20}-E_{12}\). With terminal score
\(S=\operatorname{tr}(ZB)\), the losses are
\(D_{\rm s}=1-S/(2\sqrt{2})\) and \(D_{\rm a}=1-|S|/(2\sqrt{2})\).
[Model and dynamics](../phase-envelope/README.md)

For each loss, the infimum over all finite native words, including the
empty word, satisfies
\[
\inf D=P_{16}(\eta)+\frac{28779052168727927}{562949953421312}\eta^{17}
     +O(\eta^{18})\qquad(\eta\downarrow0).
\]
Here \(P_{16}=P_{15}+(3989643753390221/140737488355328)\eta^{16}\).
[Degree-16 proof and replay](../sixteenth-order/README.md)

The R603 lower approval gives the matching lower bound with a single
remainder constant for all word lengths and both losses. Its exact
rational jets compare twelve sixteen-row endings. The minimizing endings
are `0010101010101021`, `0101010101010120`, `1010101010101021`, and
`1101010101010120`. The next coefficient exceeds the minimum by
\(3/2^{34}\).

R604 approves the R603 upper construction. For every sufficiently small
positive real \(\eta\), including coincident count and reserve switches,
it produces a positive-reader finite native word of length
\(O(\eta^{-1})\) with a one-sided phase miss of \(O(\eta^9)\).
The squared phase miss contributes \(O(\eta^{18})\) to the loss.
One identity-product attachment uses chronological addresses
`(0,0,1,0,8,8,8,8,8,8,8,8,8,8,8,8,1,8)` and has rows
`001101010101010120`, ending in `1101010101010120`. It has reader
pullback \(+B\), seventeen side rows, one center, and signed lag \(-10\)
with entering row 0.

The fixed-retention global crossing, finite attainment of the infimum,
an explicit validity window for these estimates, and shortest passing
lengths remain open within the scope of this packet.

## Replay

Use Python 3.11 or later with the Chapter 39 download layout and a fresh
output directory.

~~~sh
python3 -B replay.py "degree 17 receipts"
~~~

The replay regenerates the R603 rational lower calculation, the R603
native upper calculation and the completed R604 independent check. It
compares stdout, stderr and exits byte for byte and checks the shared
model against the original native alphabet. R604's source inventory uses
historical absolute paths. The replay redirects those reads to the fresh
extraction while executing the original checker bytes. The archive
preserves the historical failure receipts and the three exact worker
envelopes. The extracted R603 and R604 proof documents give the analytic
all-word bounds and the uniform phase construction, including their
predecessor references. [Exact evidence](originals.zip) · [Manifest](inputs.json)
