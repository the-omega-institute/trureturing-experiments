# Degree-54 uniform lower bound for the finite Pell model

Fix the native model at revision \(\mathtt{33b070763fe518b562f133e8d4abe9b2ea54f734}\), with the 64 chronological addresses, definite-sheet seed \(ww^{\mathsf T}/10\) for \(w=(2,1,1,-2)^{\mathsf T}\), sheet-blind reader \(B=ZZ+ZX+XZ-XX\), and common retention \(1-\eta\). For every finite addressed word, including the empty word, both losses \(D_+=1-S/(2\sqrt2)\) and \(D_{\rm abs}=1-|S|/(2\sqrt2)\) satisfy
\[
 D\ \ge\ P_{54}(\eta)-K_{54}\eta^{55},\qquad
 0\le\eta\le\eta_*=\frac{1}{2^{30}52^2\,124^{52}},\qquad
 K_{54}=9\cdot3^{53}+6\cdot2^{880}.
\]
The polynomial \(P_{54}=P_{53}+C_{54}\eta^{54}\) comes from the minimizing pure-inlet depth-53 suffix. Its new coefficient is
\[
 C_{54}=-\frac{6632496616707949123941008999780209100116370008619074818278174021}{2^{158}} .
\]
The finite physical witnesses from R649 give accuracy through degree 53. Degree-54 sharpness for the physical infimum and the global fixed-strength crossing are outside this lower-bound result. [Exact polynomial and certificate](coefficients.json)

## R649 verification

Both R649 source manifests pass. Fresh runs of the uniform certificate, the positive exact coefficient calculation, and the native phase certificate reproduce the archived outputs byte for byte with exit zero and empty input and error streams. Their invocation checks cover the entry points and the input hashes recorded in the archives. The two degree-53 polynomials, gap classes, and phase through degree 26 agree. The native phase replay matches the signed attachment, derivative enclosures, and 576-state graph of 36,864 addressed transitions. The initial positive replays used a different ordering of the two system paths. The final replays match the original environments and give the same outputs. [Audit receipt](audit-c53.json) [R649 uniform proof](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-uniform/PROOF.md) [R649 positive proof](../../sshx-r649-coherent-order-and-depth805.Rmx069aY/pell-c53-positive/PROOF.md)

The R649 positive proof prints \(2^{76}\) as the denominator of its degree-27 critical phase coefficient. The archived exact calculation and both current recurrences give the coefficient \(9883341900212854715607706715/(3\cdot2^{75})\). The degree-53 witness argument only uses equality through degree 26 and an \(O(\eta^{27})\) phase discrepancy. Its estimate is valid with the corrected coefficient. [Exact phase correction](audit-c53.json)

## Pure critical values and the depth-53 ranks

In the moving frame let \(b,q,T\) denote the smaller plus eigenvalue, the minus trace, and its scaled imbalance. Put \(p=1-q,\ r_0=1-2b-q,\ z=(V-U)/(V+U)\). Then
\[
 (U,V)=r_0(1-z,1+z)/\sqrt{1+z^2},\qquad
 D=1-\frac{r_0}{\sqrt{1+z^2}}
\]
at a compatible signed terminal. For a row suffix \(s\), \(F_s(\eta,z)\) is the loss from a pure inlet matched to terminal \(z\), and \(G_s(\eta)\) is its critical value near \(z=0\). The reflection exchanging \(0,1\) fixes \(b,q,U,V\) and reverses \(T\), so loss and phase apply to either ending side.

Compute the two depth-52 parents ending in \(1\), \(s=(10)^{25}21\) and \(t=0s_{51}\) with \(s_{51}=0(10)^{24}21\). Use the unit-trace chart with pure inlet \(U=(1-u^2-2u)/(1+u^2)\), \(V=(1-u^2+2u)/(1+u^2)\). Independently use the projective chart with \(U=1\) and inlet ratio \(V/U\). The loss Hessians in the two inlet coordinates at \(\eta=0\) are \(4\) and \(1/4\), respectively. The exact Newton jets solve the inlet derivative equation modulo \(\eta^{28}\). The simple analytic stationary inlet differs from its jet by \(O(\eta^{28})\), so stationarity makes the loss error \(O(\eta^{56})\). Both recurrences agree through degree 55 for the parents, all six children ending in \(1\), and the reflection of the strict winner. Their terminal critical phases \(y=\log(V/U)\) agree through degree 27 on all six children.

The parents share \(P_{53}\), and \(G_t-G_s\) first differs by \(a\eta^{54}\) with \(a=67108861/2^{104}\). A side prepend at length 52 adds \(v=2^{-108}\) to the degree-54 coefficient of its parent. A center prepend adds \(4v\). Taking \(s_*=0s\) gives the degree-54 ranking below.

| Rows ending in \(1\) | Degree-54 gap from \(s_*\) | Multiplicity with reflection |
| --- | ---: | ---: |
| \(0s,1s\) | \(0\) | \(4\) |
| \(2s\) | \(3v\) | \(2\) |
| \(0t,1t\) | \(a\) | \(4\) |
| \(2t\) | \(a+3v\) | \(2\) |

The first difference \(G_{1s}-G_{0s}\) is \(+(83886077/2^{106})\eta^{55}\). The strict order of the ending-\(1\) candidates is \(0s,1s,2s,1t,0t,2t\). Once the inequalities below are applied, the strict minimum at depth 53 is \(s_*=0(10)^{25}21\) and its reflection for every \(0<\eta\le\eta_*\). The native check also gives compatible address lifts for both suffixes. [Critical jets, rank gaps and lifts](coefficients.json)

## Analytic estimates at depth 53

The proof uses the R649 analytic row map on the same complex disk \(h=|\eta|\le R=2^{-16}\). In scaled mass coordinates \(x=(b,q,T)/\eta^2\) and \(J=\eta x\), a row is \(x'=\Phi(J,z)\), \(z'=z+\eta\Psi(J,z)\). For completeness, if \((dp,-dp,dU,dV,dT)\) is the pinch increment before multiplication by \(\eta\), put
\[
 \Delta=U\,dU+V\,dV+\frac{\eta}{2}\big((dU)^2+(dV)^2\big),\quad
 \tilde r_0=\sqrt{r_0^2+\eta\Delta},\quad
 (B_p,Q_p,L_p)=\left(J_b+\frac{dp-\Delta/(\tilde r_0+r_0)}2,\ J_q-dp,\ J_T+dT\right).
\]
With \(N\) the trace of the pinched square, \(\Phi=(B_p^2,Q_p^2/2+L_p^2/4,Q_p L_p)/N\) and
\[
 \Psi=\frac{(1-z)dV-(1+z)dU}{U+V+\eta(dU+dV)} .
\]
The increments \((dp,dU,dV,dT)\) are \(((q-p)/2,-U,(eT-V)/2,(eV-T)/2)\) on a side with \(e=(-1)^{\rm row}\), and \((0,0,-V,-T)\) at the center. These functions are analytic across \(\eta=0\). On \(h\le10^{-4},\ \|J\|_\infty\le1,\ |z|\le1/4\), the rational bounds give \(\|\Phi\|_\infty<5,\ |\Psi|<2\). On the smaller box \(\|J\|_\infty\le1/2,\ |z|\le1/8\), Cauchy estimates give the derivative caps \(30,40,12,16\) for \(D_J\Phi,D_z\Phi,D_J\Psi,D_z\Psi\) in the induced infinity norms. [Row-map bounds](check_c54.py)

For target \(|z|\le1/16\), use the pure inlet circle of radius \(1/32\) about that target. Every path of at most 53 rows stays in the smaller box since \(3/32+106R<1/8\) and \(5R<1/2\). The terminal drift \(106R<1/32\) gives one simple inlet root by Rouché. Thus the matched losses are holomorphic with
\[
 |F_s(\eta,z)-F_0(z)|\le16h^2,\qquad F_0(z)=1-(1+z^2)^{-1/2}.
\]
The same holds for convex interpolations. On \(|z|=1/32\) the derivative perturbation is at most \(512h^2<1/64<|F_0'(z)|\). Thus there is one simple critical point on the interior, holomorphic in \(\eta\). It is the minimum on the real interval \(|z|\le1/32\), where \(F_0''>3/4\) and the second derivative perturbation is at most \(32768h^2\). In particular \(|G_s|<3\) on the defect disk. These inequalities also hold on the boundary by the strict rational margins.

To compare \(as\) to \(s\), match their terminal phases and compare their pure paths along \(s\), of length \(j\). If \(m_i=\|\delta x_i\|_\infty\) and \(v_i=|\delta z_i|\), then
\[
 m_{i+1}\le30h\,m_i+40v_i,\qquad
 (1-16h)v_i\le v_{i+1}+12h^2m_i,\qquad v_j=0.
\]
For \(h>0\), let \(M,W\) be the maxima after dividing each sequence by \((31h)^i\). Then \(W\le12h^2M/(1-47h)\), and the noninitial scaled mass differences are less than \(M\) when \(M>0\), since \(30+480R/(1-47R)<31\). Hence \(M=m_0\le5\). With the same terminal \(z\), the loss formula gives \(|F_{as}-F_s|\le16h^2(31h)^j\). Evaluate along the critical point of each convex interpolation and integrate in its interpolation parameter. The derivative through the critical point vanishes, giving
\[
 |G_{as}-G_s|\le16\cdot31^j h^{j+2}.
\]
Analytic continuation through \(h=0\) gives agreement through degree \(j+1\).

For a final side, prune the row paths by their smallest coefficient of degree \(r+1\) at lengths \(r=2,\ldots,53\), keeping all ties at each step. The inherited rank table through 52 and the new six-child calculation verify that the strict reference at each \(r\) extends its predecessor, and any first loser shares at least \(r-2\) trailing rows with that reference. By telescoping at most two prepends per path, their critical-value difference is bounded by \(64\cdot31^{r-2}h^r\). This difference vanishes through degree \(r\), and its quotient by \(\eta^{r+1}\) equals the tabulated leading gap \(g_r>0\) at zero. Cauchy bounds the variation of the quotient by \(128\cdot31^{r-2}R^{-2}\eta\) for \(0\le\eta\le R/2\). The arbitrary extension of the losing path and the extension of the strict reference from \(r\) to 53 add at most \(64\cdot31^r\eta\) to the quotient error for \(r<53\), using \(31\eta<1/2\).

At the inherited cutoff \(\eta_*\), the largest error divided by the leading pruning gap is \(512/15717<1/2\), occurring at length 53 in degree 54. The depth-53 degree-55 ties share all 52 trailing rows, giving disk bound \(32\cdot31^{52}h^{54}\) and quotient error \(64\cdot31^{52}R^{-2}\eta\). The exact pairwise check bounds this error by half the corresponding gap at \(\eta_*\). Every comparison therefore holds throughout \(0<\eta\le\eta_*\). [All pruning and pairwise margins](coefficients.json)

## Transfer to every physical word

The signed enumeration verifies that a compatible terminal ends in a side. For an incompatible terminal the plus score is at most \(2(1-q)\) at \(U,V>0\), and the minus score is at most \(2\sqrt2 q\) by the reader norm. Use effective sign \(+1\) for \(D_+\), and the sign of the score for \(D_{\rm abs}\), with loss one at zero score.

For \(0<\eta\le2^{-19}\), the physical trajectories from the seed or any positive pure inlet satisfy \(b+q\le2\eta^2,\ |T|\le3\eta^2,\ U>0,\ V>|T|\). The initial conditions satisfy these bounds. Pinching is a positive mixture with the diagonal projection, so the largest plus eigenvalue after the pinch is at least \((1-\eta)(1-2\eta^2)>189/200\) and the other eigenvalues sum to at most \(\eta+2\eta^2\). The next normalized square gives \(b+q\le((\eta+2\eta^2)/(189/200))^2\le2\eta^2\). Positivity gives \(|T|\le\sqrt2 q\). Before the square the plus trace exceeds the minus trace. The pinch scales \(V+T,V-T\) by \(1,1-\eta\) on a side and by \(1-\eta,1-\eta\) at the center, preserving \(V>|T|\). The square multiplies \(V,T\) by the plus and minus pinched traces, respectively, over a common positive factor. Both steps preserve \(U>0\). The ratio \(V/U\) changes by a factor in \([1-\eta,(1-\eta)^{-1}]\) per row, so \(|\Delta y|\le2\eta\).

The incompatible loss exceeds \(1/5\). For a compatible word shorter than 53 the ratio \(V/U\le(3/4)/(1-52\eta)<6/7\), so \(z<-1/13\) and the loss exceeds \(1/1000\). For \(\epsilon=2^{-12}\), compatible terminals with \(|y|\ge\epsilon\) have loss at least \(\epsilon^2/64\), since \(|z|\ge\epsilon/4\) and \(1-(1+z^2)^{-1/2}\ge z^2/4\) for \(|z|\le1\). The rational sum \(\sum_{k=0}^{54}|C_k|2^{-29k}\) is below all three floors, and \(\eta_*<2^{-29}\).

For any remaining word, match a pure inlet along its last 53 rows \(s'\) at the actual terminal \(z\). Both paths are real and physical. The matched pure inlet has positive \(U,V\) by the inlet-circle bound. By backward phase drift from their common terminal, \(|z|\le\epsilon/2+53\eta<\epsilon\) on both paths. Also \(\|J\|_\infty\le3\eta<\epsilon\). Rational interval differentiation gives real caps \(2,1,1,2\) for the same four derivatives. For the suprema of the mass and phase differences after cut \(i\), denoted \(M_i,Z_i\), the phase equation and common terminal give
\[
 Z_i\le53\eta^2M_i+106\eta Z_i,\qquad Z_i\le106\eta^2M_i.
\]
Every mass difference after that cut is at most \((2\eta+106\eta^2)M_i\le3\eta M_i\). Since \(3\eta<1\), \(M_i\) is attained at the cut and \(M_{i+1}\le3\eta M_i\). At the first cut \(M_0\le3\) because the matched path starts pure. At the terminal the loss weights on \(b,q\) sum to at most three. Consequently
\[
 |D-F_{s'}(\eta,z_{\rm end})|\le9\cdot3^{53}\eta^{55}.
\]
Here \(F_{s'}\ge G_{s'}\ge G_{s_*}\) by the real convexity and ranking. Cauchy on \(|G_{s_*}|<3\) gives the Taylor remainder \(|G_{s_*}-P_{54}|\le6R^{-55}\eta^{55}\). This proves the uniform inequality for positive defect. At \(\eta=0\) it follows from \(P_{54}(0)=0\) and the symmetric reader identity \(B^3=8B\).

## Replay

The replay directories preserve the invocation, input and output streams, error stream, and exit status. The archived R649 and R648 evidence must remain available at the paths used by the certificate. Replay the new certificate from this directory with a fresh capture name.

~~~sh
/usr/bin/python3 -B capture.py c54-fresh "$PWD" -B check_c54.py
cmp replay/c54-fresh/stdout coefficients.json
sha256sum -c evidence.sha256
~~~

[Replay manifest](evidence.sha256)
