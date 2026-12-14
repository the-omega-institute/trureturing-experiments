# Twelfth-order deficit near full retention

Use the definite-sheet seed \(ww^{\mathsf T}/10\), \(w=(2,1,1,-2)^{\mathsf T}\),
the reader \(B=E_{02}+E_{21}+E_{20}-E_{12}\), and the 64 native gates pinned
at commit `33b070763fe518b562f133e8d4abe9b2ea54f734`. Start at native root 0.
Every chronological step pinches with the same retention \(1-\eta\), squares
and normalizes the trace. For reader score \(S\), take \(D=1-S/(2\sqrt2)\)
or \(D=1-|S|/(2\sqrt2)\). For both conventions,

\[
 \inf_{w\ \mathrm{finite}}D(w,\eta)
 =P_{11}(\eta)+\frac{50102424777}{17179869184}\eta^{12}+O(\eta^{13})
 \qquad(\eta\downarrow0).
\]

The coefficients of \(P_{11}\) in degrees 2 through 11 are
`7/32`, `19/64`, `621/2048`, `2269/8192`, `15985/65536`, `8147/32768`,
`1436639/4194304`, `19062249/33554432`, `131665715/134217728` and
`908470699/536870912`. Degrees 0 and 1 vanish.

The R595 lower bound has a uniform \(O(\eta^{13})\) error over every finite
word and both loss conventions. The nine- and ten-row gaps localize any
near-minimizer to bounded scaled terminal phase and to twelve candidate
eleven-row suffixes. Matching the terminal phase contracts inlet mass
differences to \(O(\eta^{13})\) in eleven rows. The four minimizing suffixes
are `00101010120`, `01010101021`, `10101010120` and `11010101021`. The exact
positive-reader upper construction uses the twelve-address tail
`(0, 0, 0, 8, 8, 8, 8, 8, 8, 8, 1, 37)` ending in `00101010120` after
identity-product prefix blocks. [R595 proof](R595-PROOF.md) · [R596 lower review](R596-LOWER.md) · [R596 upper review](R596-UPPER.md)

The two-group refinement reaches the optimal phase
\[
 y_{\rm opt}=\frac3{16}\eta^3+\frac{15}{64}\eta^4+
              \frac{301}{2048}\eta^5+\frac{253}{2048}\eta^6
\]
within \(O(\eta^{20/3})\). The reserved groups use
\(\lfloor\eta^{-3/4}\rfloor\) and \(\lfloor\eta^{-1/3}\rfloor\) existing
fine slots. Pairing packed choices on the fixed grid bounds the variation
of the next-order gain, giving a positive packed span for both groups.
The phase error contributes \(O(\eta^{40/3})\) through the quadratic loss
term, so the matched Taylor bound gives the sharpened \(O(\eta^{13})\)
upper error. For every sufficiently small positive real \(\eta\), the
witness has positive reader score and \(O(\eta^{-1})\) addresses. The
fixed-strength global crossing remains open. [Two-group proof](TWO-GROUP-PROOF.md) · [Independent review](TWO-GROUP-REVIEW.md)

## Replay

Use Python 3.11 and SymPy 1.14.0. Run from this directory in the checkout
or the extracted Chapter 39 download, keeping its relative directory layout.
Each command takes a fresh output directory.

~~~sh
python3 -B replay.py "exact receipts"
python3 -B replay.py "archive receipts" --archive-only
python3 -B replay.py "chronological receipts" --samples
~~~

The default run verifies the archive, checks the shared model against the
pinned native matrices, and reruns the R595 exact checker and the R596 lower,
upper, count-edge and archived-word verifiers. It compares fresh output with
the historical stdout, stderr and exit and retains the original and fresh
streams. Path strings in the R595 input hash map and the R596 lower Python
version field are the only allowed stdout differences.

The optional chronological run also regenerates all 21 R596 scaled samples
and compares their streams and word bytes. Those samples exercise the
single-group construction with a scaled reserve. The all-real result and
the two-group remainder rely on the analytic proofs. The archive-only run
requires only the Python standard library.

The extracted `originals` directory preserves relative report links,
source input manifests, checkers, historical commands, output streams
and exit records. The proof copies above preserve the original text.
[Original archive](originals.zip) · [Member hashes and source paths](inputs.json)
