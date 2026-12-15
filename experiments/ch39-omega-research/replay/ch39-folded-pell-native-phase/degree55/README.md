# Chapter 39 · Degree 55

Fix the definite-sheet seed \(ww^\mathsf T/10\), \(w=(2,1,1,-2)^\mathsf T\), the
sheet-blind reader \(B=ZZ+ZX+XZ-XX\), the 64 chronological zero-based native
addresses at revision \(\texttt{33b070763fe518b562f133e8d4abe9b2ea54f734}\),
and the common retention \(1-\eta\).

For every sufficiently small prescribed real \(\eta>0\), a finite native
word has \(S>0,\ n\eta<92/3\) and
\[
D_+=D_{\mathrm{abs}}=P_{55}(\eta)+O(\eta^{56}),
\qquad P_{55}(\eta)=P_{54}(\eta)
-\frac{12553456028712077678405932091340748437985510745644169394160720723}{2^{157}}\eta^{55}.
\]
For every finite native word, including the empty word, and for either
\(D_+=1-S/(2\sqrt{2})\) or \(D_{\mathrm{abs}}=1-|S|/(2\sqrt{2})\),
\[
D\ge P_{55}(\eta)-(9\cdot3^{54}+6\cdot2^{896})\eta^{56},
\qquad 0\le\eta\le(2^{30}53^2\,124^{53})^{-1}.
\]
The two infima over finite words therefore have the same degree-55
expansion as \(\eta\to0^+\).

## Coefficient audit

The proof-recovery certificate's `exact.P55_low_to_high` and the collision
certificate's `all_word.P55_low_to_high` agree as exact rationals at all 56
indices. Both degree-54 prefixes agree with the two portable C54 outputs.
The positive certificate propagates the normalized unit-trace block square.
The collision certificate propagates the projective \(U=1\) block square and
checks its jets against the structural recurrence. Both share byte-identical
series and differentiation source (`u1_chart.py` and `exact_c46.py`), the
pinned native table, and earlier proof inputs. The comparison tests the row
formulas in distinct coordinates with common arithmetic and inherited
analytic estimates.

The depth-53 parents share \(P_{54}\) and split by \(83886077/2^{106}\) at
degree 55. Each side prepend adds \(2^{-110}\) to that parent's degree-55
coefficient, and a center adds \(4\cdot2^{-110}\). The physical attachment
ends in \(00(10)^{25}21\). The strict pure minimizer is
\((10)^{26}21\), with its reflection. Their loss jets first split at degree
56, where the witness's coefficient exceeds the strict one's by
\(134217725/2^{108}\).

## Increment from the C54 proofs

The same 57-address attachment \((0,10)[0]^3[8]^{50}[1,37]\) has positive
reader pullback and the same phase selector through bank 22. Its actual last
54 rows now determine the reference loss. Their stationary phase jet is the
same \(Y_{27}\), including the corrected coefficient
\(9883341900212854715607706715/(3\cdot 2^{75})\). The C54 positive proof
selects \(|y_{\rm end}-Y_{27}|=O(\eta^{28})\) for sufficiently small prescribed
defects. Stationarity and bounded curvature then give an \(O(\eta^{56})\)
loss contribution.

The C54 selector keeps the same number \(n=Q-4+3m\) of addresses. With its
notations \(H=\log(4/3)\), \(c=1-\eta\), \(\ell=\log((1-\eta/2)/c)\),
\(\Delta=\log(1+\eta^2/(4c))\), \(\theta=H/\ell-Q\) and
\(X=(4+\theta)\ell/\Delta\), its floors give \(|m-X|\le 1\). The log
inequalities \(\ell\ge\eta/2\), \(\ell\le\eta/(2c)\) and
\(\log(1+t)\ge t/(1+t)\) give \(\ell/\Delta\le2/\eta+\eta/(2c)\).
Substituting \(Q\eta\le2H-\theta\eta\) and \(0\le\theta<1\) gives
\[
n\eta\le30+2H-\eta+\frac{15\eta^2}{2c}
\le30+2H-\frac{\eta}{2}<\frac{153}{5}<\frac{92}{3}.
\]
This holds for admissible counts with \(0<\eta\le1/16\). The C54 proof
establishes count admissibility and the bank selector at sufficiently small
defect. Its sufficient selector cutoff is implicit.

For the uniform bound, keep the earlier pruning gaps and include the
restore error for the extra prepend. At depth 54 the exact six-child
ranking and the C54 analytic majorants give a largest error-to-gap ratio
of \(8192/261237\) at the smaller cutoff above. The depth-54 complex and
physical boxes and the native lifts are checked again. The C54 physical
comparison at a matched terminal gives \(Z_i\le108\eta^2M_i\) and
\(M_{i+1}\le3\eta M_i\) using \(M_0\le3\). The terminal mass weights
then give the bound \(9\cdot3^{54}\eta^{56}\). On the disk of radius
\(2^{-16}\), the critical value bound \(|G_s|<3\) gives the Taylor error
\(6\cdot2^{896}\eta^{56}\). These estimates apply to the witness as well.
The positive remainder also uses the phase-selection error above.

## Replay

Use Python 3.11. From the directory that contains both the `degree54` and
`degree55` directories, run the commands below. The verifier checks the
degree-54 manifest, repeats both degree-54 checks and reads their outputs.
It extends the two exact recurrences and checks the native reduction.

~~~sh
run_dir=$(mktemp -d)
python3 -B degree55/verify_c55.py > "$run_dir/degree55.json"
cmp degree55/expected.json "$run_dir/degree55.json"
~~~

The output contains all 56 coefficients and the SHA-256 over their reduced
rational strings in a compact JSON array. It also records the signed phase
jet, the physical length bounds and the margins used by the uniform bound.
[Degree-54 proof and replay](../degree54/README.md)
