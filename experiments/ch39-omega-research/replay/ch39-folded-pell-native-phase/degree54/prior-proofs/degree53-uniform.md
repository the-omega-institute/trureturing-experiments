# Degree-53 uniform lower bound for the finite Pell model

Fix the definite-sheet seed \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\), the sheet-blind reader \(B=ZZ+ZX+XZ-XX\), the 64 chronological addresses at revision 33b070763fe518b562f133e8d4abe9b2ea54f734, and the common retention \(1-\eta\). The model uses the pinned sheet swap, pullback of the frame pinch, and squaring with trace normalization. For every finite addressed word, including the empty word, both \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\) satisfy
\[
D\ge P_{53}(\eta)-K_{53}\eta^{54},\qquad
0\le\eta\le \eta_*=\frac{1}{2^{30}52^2\,124^{52}},
\qquad K_{53}=9\cdot3^{52}+6\cdot2^{864}.
\]
The exact rational polynomial is
\[
P_{53}=P_{52}+C_{53}\eta^{53},\qquad
C_{53}=-\frac{28084286621780397499035815512965555072156035835819386004971721}{2^{155}}.
\]
The array begins at degree zero and ends at degree 53. The R648 positive phase selector also realizes \(P_{53}+O(\eta^{54})\), with its inherited implicit smallness threshold. The fixed-strength global crossing remains open. [Exact array and certificate](coefficients.json)

## R648 degree-52 audit

All six R648 mathematical replays reproduced the archived output byte for byte with exit zero and empty input and error streams. These cover the unit-trace critical values, all rank tables, the projective cross-check, the uniform analytic and native bounds, the independent positive coefficient calculation, and the positive phase replay. The low-to-high \(P_{52}\) arrays agree in all four runs that emit them. The rank flags, ordered degree-52 gaps, and \(Y_{26}\) controls recompute. The inherited cutoff is \(1/(2^{30}51^2\,124^{51})\), the remainder constant is \(9\cdot3^{51}+6\cdot2^{848}\), and the largest ranking error divided by the leading gap at that cutoff is \(2048/7498683\). [Audit data](audit-c52.json) [R648 uniform proof](../../sshx-r648-sharp-coherent-and-pell.tWNxh1TJ/pell-c52-uniform/PROOF.md)

The analytic check uses the Cayley variable \(z=\tanh(y/2)\) for \(y=\log(V/U)\). The R648 proof correctly applies the \(|z|=1/32\) derivative threshold and curvature bound to \(z\) and records the mislabeled derivative in R647. Indeed \(F_0''(0)=1\) in \(z\) and the phase curvature in \(y\) is \(1/4\). In the orthonormal plus block the diagonal is \((p\pm V/\sqrt2)/2\) and the off-diagonal is \(U/(2\sqrt2)\). These are the actual normalizations in the R648 replay. The analytic bounds below use the same coordinates. [R648 derivative audit](../../sshx-r648-sharp-coherent-and-pell.tWNxh1TJ/pell-c52-uniform/PROOF.md#derivative-and-ranking-audit)

## Exact degree-53 coefficients and signed ordering

In the pullback frame, let \(p=1-q\) and \(q\) be the plus and minus traces, \(b\) the smaller plus eigenvalue, and \(T\) the minus imbalance in the same scaling as \(V\). Write \(r_0=1-2b-q\). Then
\[
(U,V)=r_0(1-z,1+z)/\sqrt{1+z^2},\qquad
D=1-(U+V)/2
\]
at an effectively compatible terminal. Reflection swaps rows \(0,1\) and changes the sign of \(T\), leaving \(U,V\) and the loss invariant. At matched \(z\), let \(F_s(\eta,z)\) be the loss of the pure inlet followed by the suffix \(s\). Its critical value near \(z=0\) is \(G_s\).

The pure unit-trace inlet has \(p=1,\ q=T=0\) and
\[
U=(1-u^2-2u)/(1+u^2),\qquad V=(1-u^2+2u)/(1+u^2).
\]
Pinching updates the input by \(\eta(dp,-dp,dU,dV,dT)\), with
\[
(dp,dU,dV,dT)
=\left((q-p)/2,-U,(eT-V)/2,(eV-T)/2\right),\qquad e=(-1)^{\text{row}}
\]
on sides, and \((0,0,-V,-T)\) at the center. For the pinched variables the square updates the row coordinates by dividing
\[
\left(\tfrac12(p^2+(U^2+V^2)/2),\
      \tfrac12(q^2+T^2/2),\ pU,\ pV,\ qT\right)
\]
by the sum of its first two entries. The inlet loss Hessian at zero is \(4\), and the derivative of the terminal ratio \(V/U\) is \(4\). Exact Newton iteration finds an inlet with vanishing derivative modulo \(\eta^{28}\). The simple analytic stationary inlet and this jet differ by \(O(\eta^{28})\), so stationarity makes the loss error \(O(\eta^{56})\). The projective \(U=1\) chart, with zero-defect inlet ratio \(1\) and loss Hessian \(1/4\), independently gives the same jets through degree 54. The two charts agree for both parents ending in row \(1\), all six children ending in \(1\), and the strict child ending in \(0\). Reflection accounts for the other five children. [Exact arithmetic and signed pairs](coefficients.json)

Let \(s=0(10)^{24}21\) be the strict depth-51 parent ending in \(1\), and let \(t=1(10)^{24}21\) be its degree-52 tie. Their analytic critical-value difference \(G_t-G_s\) starts in degree 53 with coefficient \(a=41943037/2^{102}>0\). A side prepend at depth 52 adds \(v=2^{-106}\) to degree 53 of the parent, and a center prepend adds \(4v\). Every child retains the full \(P_{52}\). The degree-53 gaps measured from \(s_* = 1s=(10)^{25}21\) are as follows.

| Last row \(1\) | Gap from \(G_{s_*}\) in degree 53 | Multiplicity with reflection |
| --- | ---: | ---: |
| \(1s,0s\) | \(0\) | \(4\) |
| \(2s\) | \(3v\) | \(2\) |
| \(0t,1t\) | \(a\) | \(4\) |
| \(2t\) | \(a+3v\) | \(2\) |

The first difference for \(G_{0s}-G_{1s}\) is \(+(67108861/2^{104})\eta^{54}\), and for \(G_{1t}-G_{0t}\) it is \(+(234881009/2^{104})\eta^{54}\). This gives the strict order \(1s,0s,2s,0t,1t,2t\) among the ending-\(1\) children in increasing critical loss. The signed leading terms for every pair and the analytic bounds certify this order throughout \(0<\eta\le\eta_*\). At depth 52 the strict minimizers are \(s_*\) and its reflection. [Signed differences and exact rank margins](coefficients.json)

## Uniform analytic ranking

For complex \(\eta\) write \(h=|\eta|\), \(x=(b,q,T)/\eta^2\), and \(J=\eta x\). With the pinch increments above put \(\Delta=U\,dU+V\,dV+\eta((dU)^2+(dV)^2)/2\). Take the unit branch of \(\tilde r_0=\sqrt{r_0^2+\eta\Delta}\) and let \(N\) be the trace of the pinched square. The exact recurrence below continues across \(\eta=0\) in the scaled coordinates.
\[
\begin{aligned}
B_p&=J_b+\big(dp-\Delta/(\tilde r_0+r_0)\big)/2,\quad Q_p=J_q-dp,\quad L_p=J_T+dT,\\
x'&=\Phi(J,z)=\big(B_p^2,\ Q_p^2/2+L_p^2/4,\ Q_p L_p\big)/N,\\
z'&=z+\eta\Psi(J,z),\quad
\Psi(J,z)=\frac{(1-z)dV-(1+z)dU}{U+V+\eta(dU+dV)} .
\end{aligned}
\]
The checked R648 rational inequalities use \(h\le 10^{-4}\), \(\|J\|_\infty\le1\), \(|z|\le1/4\). On this box \(|U|,|V|<13/10\), \(|dp|<51/100\), \(|dT|<7/10\), \(|\Delta|<34/10\), \(|\tilde r_0+r_0|>199/100\), and \(|N-1|<1/1000\). The phase denominator exceeds \(19/10\) in modulus. These bounds give \(\|\Phi\|_\infty<5\) and \(|\Psi|<2\). Coordinate Cauchy estimates on the smaller box \(\|J\|_\infty\le1/2,\ |z|\le1/8\) give the operator norm bounds \(30,40,12,16\) for \(D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi\), respectively. The \(J\) norms sum the three partial derivative bounds. [Rational inequalities](check_c53.py)

Use the complex defect radius \(R=2^{-16}\). For a target \(|z|\le1/16\) the pure inlet circle at distance \(1/32\) from that target and every path of length at most 52 stay within the smaller box. Indeed \(3/32+104R<1/8\) and \(5R<1/2\), and terminal drift is at most \(104R<1/32\). Rouché on that inlet circle gives a unique simple pure inlet matching the target. This gives a holomorphic \(F_s\) in both variables. Uniformly on the target disk,
\[
|F_s(\eta,z)-F_0(z)|\le16h^2,\qquad F_0(z)=1-(1+z^2)^{-1/2},
\]
by \(\|x\|_\infty<5\) and the weights \(2,1\) on \(b,q\). The bound also applies to convex interpolations between any two \(F_s\). On \(|z|=1/32\), \(|F_0'|>1/64\), and the derivative perturbation is at most \(512h^2\). A second Rouché application gives a unique simple critical point there, analytically in \(\eta\). For real \(\eta\), the critical point is real and minimizes over \(|z|\le1/32\). Indeed \(F_0''>3/4\) on that interval and the second-derivative error is at most \(32768h^2\), giving curvature \(>1/2\). The corresponding \(G_s\) satisfies \(|G_s|<3\) on \(|\eta|\le R\).

For a prepend \(as\) of \(s\) with \(j=|s|\), use their pure paths along \(s\) at equal terminal \(z\). The differences \(m_i=\|\delta x_i\|_\infty\), \(v_i=|\delta z_i|\) satisfy
\[
 m_{i+1}\le30h m_i+40v_i,\qquad (1-16h)v_i\le v_{i+1}+12h^2m_i,\qquad v_j=0.
\]
For \(h>0\), divide the sequences by \((31h)^i\) and let \(M,W\) be their maxima. Then \(W\le12h^2M/(1-47h)\). The scaled noninitial mass differences are at most \(M(30+480h/(1-47h))/31\), so \(M=m_0\le5\). The terminal loss gap is bounded by \(16h^2(31h)^j\). The derivative of the interpolated critical value in the interpolation parameter is the matched loss gap at its critical point. Integrating gives
\[
 |G_{as}-G_s|\le16\cdot31^j h^{j+2}.
\]
The estimates extend to \(h=0\) and show that a prepend preserves all coefficients through degree \(j+1\).

For each final side, prune by smallest first differing coefficient at successive lengths \(r=2,\ldots,52\), using degree \(r+1\). The audited R648 table gives all expansions through length 51, and the six ending-\(1\) expansions above give the last step. The strict reference at length \(r\) extends the strict reference at length \(r-1\). The table verifies that each first loser at \(r\) shares at least \(r-2\) trailing rows with its strict reference at \(r\). By the prepend bound their difference is bounded on the defect disk by \(64\cdot31^{r-2}h^r\). It vanishes through degree \(r\) and its quotient by \(\eta^{r+1}\) equals the positive tabulated gap \(g_r\) at zero. Cauchy bounds the real variation of this quotient by \(128\cdot31^{r-2}R^{-2}\eta\) on \(0\le\eta\le R/2\). Restoring both paths from depth \(r\) to depth 52 adds at most \(64\cdot31^r\eta\) to this error for \(r<52\), by summing the prepend bounds with \(31\eta<1/2\).

Any remaining tie at depth 52 for the minimum has 51 common trailing rows with its strict reference and a degree-54 first difference. For this comparison the disk bound is \(32\cdot31^{51}h^{53}\) and the quotient error is at most \(64\cdot31^{51}R^{-2}\eta\). The same calculation orders every pair in the table. Pairs with degree-53 difference use at least 50 shared rows, and pairs with degree-54 difference use 51. At \(\eta_*\) the largest quotient error over the relevant leading gap in the pruning proof is \(128/487227<1/2\), at a first loser at length 52 in degree 53. Since every error estimate scales linearly with \(\eta\), all the signs persist on the claimed interval. [Rank margins](coefficients.json)

## Transfer to every physical word

The native replay checks 576 products and 36,864 addressed transitions, their row projections, and both effective signs of the pulled-back reader. For \(D_+\) take sign \(+1\). For \(D_{\rm abs}\) take the sign of the score, with loss one at score zero. Compatible signed terminals end in a side and read \((U+V)/2\) after division by \(2\sqrt2\). An incompatible effective pullback has plus score at most \(2(1-q)\) on \(U,V>0\) by the graph check. Its minus score is at most \(2\sqrt2 q\) by the operator norm of \(B\). [Native graph and lifts](coefficients.json)

The physical row path from the seed, or from any positive pure inlet, has \(b+q\le2\eta^2,\ |T|\le3\eta^2,\ U>0,\ V>|T|\). For the mass invariant, the pinched largest plus eigenvalue is at least \((1-\eta)(1-2\eta^2)\), by the positive mixture with a diagonal projection. The other eigenvalues have sum at most \(\eta+2\eta^2\). Squaring and normalizing give \(b+q\le2\eta^2\) on the real box \(0\le\eta\le2^{-19}\), with \(|T|\le\sqrt2q<3\eta^2\) for \(\eta>0\). On a side the pinch scales \(V+T,V-T\) by \(1,1-\eta\) in the appropriate order. A center scales both by \(1-\eta\). The pinched plus trace stays above the minus trace, so the square preserves \(V>|T|\). The pinch and square preserve \(U>0\). The ratio \(V/U\) gains a factor in \([1-\eta,(1-\eta)^{-1}]\) per row, giving \(|\Delta y|\le2\eta\).

Incompatible terminals have loss \(>1/5\). Compatible words shorter than 52 have \(V/U\le(3/4)/(1-51\eta)<6/7\), hence \(z<-1/13\) and loss \(\ge 1-13/\sqrt{170}>1/1000\). For \(\epsilon=2^{-12}\), compatible terminals with \(|y|\ge\epsilon\) have loss \(\ge\epsilon^2/64\), since \(\tanh(\epsilon/2)\ge\epsilon/4\) and \(F_0(z)\ge z^2/4\) for real \(|z|\le1\). The rational sum \(\sum_{k=0}^{53}|C_k|2^{-29k}\) is below all three floors, and \(\eta_*<2^{-29}\).

For a remaining word at positive defect take its last 52 rows \(s'\). Match a real pure inlet to the word's terminal Cayley coordinate as above. The inlet is positive because its Cayley coordinate lies within \(1/32\) of the target. Along the suffix, both paths have \(|z|\le\epsilon/2+52\eta<\epsilon\) by the real phase step backward from the common terminal. Also \(\|J\|_\infty\le3\eta<\epsilon\). Exact interval differentiation on this box gives \(2,1,1,2\) as real caps for \(D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi\). Define \(M_i=\max_{k\ge i}\|\delta x_k\|_\infty\) and \(Z_i=\max_{k\ge i}|\delta z_k|\) on the suffix starting at cut \(i\). Summing the phase differences backward gives
\[
 Z_i\le52\eta^2 M_i+104\eta Z_i,\qquad Z_i\le104\eta^2M_i .
\]
Every later mass difference is at most \((2\eta+104\eta^2)M_i\le3\eta M_i\). Thus \(M_i\) equals the mass difference at the cut, and \(M_{i+1}\le3\eta M_i\). Initially \(M_0\le3\) and the terminal loss weights sum to at most three, so
\[
 |D-F_{s'}(\eta,z_{\rm end})|\le9\cdot3^{52}\eta^{54}.
\]
Since \(F_{s'}\ge G_{s'}\ge G_{s_*}\), the lower bound follows on applying Cauchy to \(G_{s_*}\), which gives \(|G_{s_*}-P_{53}|\le6R^{-54}\eta^{54}\) on \(0\le\eta\le R/2\). At zero defect \(P_{53}(0)=0\) and the symmetric reader satisfies \(B^3=8B\), so both losses are nonnegative.

## Sharpness from the R648 phase selector

The R648 positive selector gives a finite word with \(n\eta<92/3\), positive score, and phase \(y_{\rm end}=Y_{26}+O(\eta^{27})\) for each sufficiently small positive real \(\eta\), with uniform error over its floor and parity carries. Its original attachment has row trace \(00000(10)^{24}21\), hence its last 52 rows are \(0s\). The exact critical phase of \(0s\) agrees with \(Y_{26}\) through degree 26. Its critical value agrees with \(P_{53}\) through degree 53, including the degree-53 tie found above. Bounded curvature gives a phase loss error \(O(\eta^{54})\). The same physical transfer over 52 rows has error \(O(\eta^{54})\). Thus the existing selector gives \(D_+=D_{\rm abs}=P_{53}+O(\eta^{54})\). Its phase threshold and error constants are inherited. [R648 positive selector](../../sshx-r648-sharp-coherent-and-pell.tWNxh1TJ/pell-c52-positive/PROOF.md) [Attachment and matched suffix](coefficients.json)

## Replay

The six C52 replay captures and the C53 captures retain their original input, output, error stream, exit status, and invocation. The certificate records source hashes, exact coefficients, gap signs, interval caps, and the signed graph checks. The first C53 replay compared the archived attachment congruence directly against the normalized reader. The archived product matrix is doubled, so the final check divides that congruence by four. The commands require the archived evidence tree at the relative paths checked by the entry points. Run the audit from a fresh target without an existing replay/c52-audit capture.

~~~sh
python3 -B audit_c52.py > audit-c52.json
python3 -B capture.py fresh-c53 "$PWD" -B check_c53.py
cmp replay/fresh-c53/stdout coefficients.json
~~~

[Audit entry point](audit_c52.py) [Degree-53 entry point](check_c53.py) [Evidence hashes](evidence.sha256)
