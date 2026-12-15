# Nineteenth-order deficit near full retention

The fixed Pell laboratory uses seed \(ww^{\mathsf T}/10\) with
\(w=(2,1,1,-2)^{\mathsf T}\), native root 0, the chronological 64-gate
alphabet at commit `33b070763fe518b562f133e8d4abe9b2ea54f734`, and reader
\(B=E_{02}+E_{21}+E_{20}-E_{12}\). Each beat conjugates by its gate,
pinches in laboratory frame 0 at the common retention \(1-\eta\),
then squares and normalizes by trace. With \(S=\operatorname{tr}(ZB)\),
the losses are \(1-S/(2\sqrt 2)\) and \(1-|S|/(2\sqrt 2)\).
[Shared model](../phase-envelope/README.md)

For each loss, the infimum over finite native words, including the empty
word, satisfies
\[
\inf D=P_{18}(\eta)+\frac{748194148681583201}{4503599627370496}\eta^{19}
+O(\eta^{20})\qquad(\eta\downarrow0).
\]
The R606 matched-phase proof bounds the contribution of an arbitrary
prefix by \(O(\eta^{20})\) on the 18-row comparison suffix. R607
independently recomputes the coefficients, the matched-mass estimates and
the gap \(3/2^{38}\) above the four minimizing endings
`001010101010101021`, `010101010101010120`, `101010101010101021` and
`110101010101010120`. The lower error is uniform over word lengths.
[Degree-18 packet](../eighteenth-order/README.md) · [Public degree-19 result](https://github.com/the-omega-institute/trureturing-books/issues/8453#issuecomment-7716944238)

R606 constructs two native banks giving phase miss \(O(\eta^{29/3})\)
at \(Y_9\). R607 verifies both banks and twelve native attachments,
then reserves additional disjoint banks with successive sizes
\(B'=\lfloor B/2\rfloor\) down to a fixed cutoff \(D_0\).
At the recentered target \(Y_{10}=Y_9+(2198109/1048576)\eta^{10}\),
each smaller bank covers the preceding deficit and the last leaves
one-sided phase miss \(O(\eta^{10})\). For all sufficiently small
positive real \(\eta\), including coincident switches and exact hits,
each minimizing ending has a positive-reader witness of length
\(O(\eta^{-1})\). The squared phase error gives the upper remainder
\(O(\eta^{20})\).

The degree-20 coefficient, the fixed-retention global crossing, finite
equality or strict exceedance at the crossing, finite attainment of the
infimum, exact optimizer switches, an explicit validity window, and
shortest passing lengths remain open within this packet.

## Replay

Keep the Chapter 39 download layout and use a fresh output directory.
The bytewise replay uses CPython 3.11.2, SymPy 1.14.0 and mpmath 1.3.0.

~~~sh
python3 -m pip install --target "degree 19 dependencies" sympy==1.14.0 mpmath==1.3.0
python3 -B replay.py "degree 19 receipts" --dependency-dir "degree 19 dependencies"
~~~

Replay verifies each archived input hash, original carrier completion,
the shared model, the degree-18 polynomial prefix and the twelve
attachments. It runs the exact archived Python sources and compares
stdout, stderr and exit bytes with the original receipts. Reads from
historical absolute paths are routed to the extraction while the paths
in the evidence keep their original spelling. The archive also preserves
historical nonzero exits with their original streams. The proofs supply
the uniform real-\(\eta\) estimates, and the scripts exercise rational
jets, native addresses, floor probes and the halving margin.
Book verification uses hosted CI.
[Original evidence](originals.zip) · [Input manifest](inputs.json)

The four original proof documents are extracted under the following paths
relative to the output directory. Absolute links inside the original
documents retain the historical evidence root listed in the input manifest.

- `originals/sshx-r606-c19-next-certificates.zkdIcOXV/degree19-matched-lower/PROOF.md`
- `originals/sshx-r606-c19-next-certificates.zkdIcOXV/degree19-physical-mesh/PROOF.md`
- `originals/sshx-r607-c19-review-and-depth.fjyxeshY/degree19-exact-review/REVIEW.md`
- `originals/sshx-r607-c19-review-and-depth.fjyxeshY/degree19-phase-review/REVIEW.md`
