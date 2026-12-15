# Eighteenth-order deficit near full retention

Use the fixed Pell seed \(Z_0=ww^{\mathsf T}/10\) with
\(w=(2,1,1,-2)^{\mathsf T}\), native root 0, and the 64 chronological
gate addresses pinned at `33b070763fe518b562f133e8d4abe9b2ea54f734`.
Each beat uses the same retention \(c=1-\eta\). For gate \(g\), form
\(Y=G_g ZG_g^{\mathsf T}\), \(M=cY+\eta\operatorname{diag}(Y)\), and
\(Z'=M^2/\operatorname{tr}(M^2)\). For the fixed laboratory reader
\(B=E_{02}+E_{21}+E_{20}-E_{12}\) and terminal score
\(S=\operatorname{tr}(ZB)\), the losses are
\(D_{\rm s}=1-S/(2\sqrt 2)\) and \(D_{\rm a}=1-|S|/(2\sqrt 2)\).
[Shared model](../phase-envelope/README.md)

For each loss, the infimum over all finite native words, including the
empty word, satisfies
\[
\inf D=P_{17}(\eta)+
\frac{415450938806449365}{4503599627370496}\eta^{18}
+O(\eta^{19})\qquad(\eta\downarrow0).
\]
Here \(P_{17}=P_{16}+(28779052168727927/562949953421312)\eta^{17}\).
The R605 lower review checks twelve seventeen-row endings using exact
rational jets and proves a uniform error over all prefix lengths. The
minimizing endings are `00101010101010120`, `01010101010101021`,
`10101010101010120`, and `11010101010101021`. Their gap to the next
group is \(3/2^{36}\).
[Degree-17 packet](../seventeenth-order/README.md) · [Original degree-17 public reference](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7715695257)

The R605 upper review keeps the native addresses and resizes the
interior bank to \(\lfloor H\eta^{-1/2}\rfloor\) with one fixed
sufficiently large \(H\). For every sufficiently small positive real
\(\eta\), including coincident switches, it gives a positive-readout
word of length \(O(\eta^{-1})\) for each minimizing ending. With \(Y_9\)
the recorded ninth-order phase center, the one-sided miss is
\(0\le Y_9-y_{\rm end}=O(\eta^{19/2})\). Its square and the
equal-phase mass-transfer error contribute at order 19. The original
R604 mesh has phase miss \(O(\eta^{37/4})\) and loss remainder
\(O(\eta^{37/2})\). The fixed-retention global crossing, finite
attainment, an explicit validity window and shortest passing lengths
remain open.
[Public degree-18 result](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7716126193)

## Replay

Keep the Chapter 39 download layout and use a fresh output directory.
The complete replay uses CPython 3.11 and the historical SymPy 1.14.0
and mpmath 1.3.0 versions for the R604 candidate jets.

~~~sh
python3 -m pip install --target "degree 18 dependencies" sympy==1.14.0 mpmath==1.3.0
python3 -B replay.py "degree 18 receipts" --dependency-dir "degree 18 dependencies"
~~~

The replay verifies the pinned degree-17 packet and shared model,
extracts the original proof files, and executes the archived checkers.
It compares stdout, stderr and exits byte for byte. It also checks the
four approved attachments' native rows, reader pullbacks and degree-18
coefficients. The extraction preserves the R604 proposals and R605
approvals with their exact envelopes, status files and carrier records.
Historical nonzero receipt files retain their original streams. The
arithmetic checks exercise coefficients, addresses and finite floor
probes. The extracted proofs give the uniform estimates in real
\(\eta\). Book verification uses hosted CI.
[Original evidence](originals.zip) · [Input manifest](inputs.json)
