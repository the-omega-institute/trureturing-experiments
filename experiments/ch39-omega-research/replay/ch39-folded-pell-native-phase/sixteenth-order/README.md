# Sixteenth-order deficit near full retention

Use the fixed Pell seed \(ww^{\mathsf T}/10\) with
\(w=(2,1,1,-2)^{\mathsf T}\), the laboratory reader
\(B=E_{02}+E_{21}+E_{20}-E_{12}\), native root 0, and the chronological
64-gate alphabet pinned at `33b070763fe518b562f133e8d4abe9b2ea54f734`.
Each gate uses the same retention \(c=1-\eta\).
[Model and dynamics](../phase-envelope/README.md)

For score \(S\), the infimum over finite words for each of
\(D=1-S/(2\sqrt2)\) and \(D=1-|S|/(2\sqrt2)\) satisfies
\[
\inf D=P_{15}(\eta)+\frac{3989643753390221}{140737488355328}\eta^{16}
       + O(\eta^{17})\qquad(\eta\downarrow0).
\]
Here \(P_{15}=P_{14}+(1085256269027/68719476736)\eta^{15}\).
[Degree-15 proof dependencies](../fifteenth-order/README.md)

The R602 matched-loss review establishes a uniform lower bound
\(D\ge P_{15}+(3989643753390221/140737488355328)\eta^{16}-K\eta^{17}\)
for every finite word, including the empty word, at sufficiently small
positive defect. The exact calculations cover twelve terminal-matched
suffixes. Four minimize the phase-optimized coefficient
(`001010101010120`, `010101010101021`, `101010101010120`, and
`110101010101021`). The next coefficient is larger by
\(3/4294967296\). The argument uses the reviewed degree-15 localization
and compact-box mass estimates.

The R602 phase review gives a positive-reader word of length
\(O(\eta^{-1})\) at every sufficiently small positive real defect,
including count resets and coincident switches. The one-sided phase
miss from \(y_{\mathrm c}+(87001/262144)\eta^8\) is \(O(\eta^9)\),
with \(y_{\mathrm c}\) from the degree-15 analysis. The squared phase
miss costs \(O(\eta^{18})\). The fifteen-row equal-phase transfer gives
the \(O(\eta^{17})\) loss remainder.

The matching attachment has chronological addresses
`(0,0,0,8,8,8,8,8,8,8,8,8,8,8,4,32)`, rows `0001010101010120`, and
minimizing suffix `001010101010120`. It has 15 side rows, one center,
signed lag \(-8\) with entering row 0, identity native product, and
reader pullback \(+B\).

The coefficient excludes the exact \(P_{15}\) loss budget for
sufficiently small positive defect. The fixed-retention global crossing,
finite attainment of the infimum, a certified numerical window for the
asymptotic, and shortest passing lengths remain open.

## Replay

Keep the Chapter 39 download layout and use a fresh output directory.
The replay uses Python 3.11 and its standard library. The historical
R602 phase checker starts its child replays with `/usr/bin/python3`.
The reference run uses CPython 3.11.2. On another compatible build the
comparison allows the interpreter build string in the R602 phase output
to differ. Original receipts retain the historical string and fresh
receipts record the interpreter actually used.

~~~sh
python3 -B replay.py "order-16 receipts"
~~~

The replay verifies the input snapshots and the two completed independent
approvals, regenerates the R601 matched jets and native attachment search,
and reruns the R602 rational lower and phase checks, including the three
nested phase replays. It checks the pinned native model and compares the
replay streams with their historical counterparts. The archived commands
and results include the first unsuccessful native search. The proof and
review documents in the extracted `originals` tree supply the analytic
all-word bounds and physical phase construction.
[Exact evidence](originals.zip) · [Manifest](inputs.json)
