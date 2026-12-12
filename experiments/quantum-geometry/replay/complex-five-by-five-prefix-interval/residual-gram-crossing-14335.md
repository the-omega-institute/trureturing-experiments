# Strict complex raw Gram bound at 14.335

Let \(M_{\mathbb C}\) be the maximum sum of the five largest eigenvalues of a Hermitian PSD operator \(G\) on \(\mathbb C^5\otimes\mathbb C^5\) subject to \(\langle x\otimes y,G(x\otimes y)\rangle\le1\) for every pair of unit complex vectors \(x,y\). The crossing argument gives \(M_{\mathbb C}<2867/200=14.335\). The rational replay gives a uniform lower bound of \(372/10^{12}\) on the final latitude excess, which would have to be nonpositive at an admissible crossing. The trace bound of 25 from an orthonormal product basis gives compactness, so the maximum is attained. [Chapter 39 issue #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453)

## Crossing and exterior

Apply rank-five truncation and fix the same least-spread orientation of the pencil for reference crossings \(3349/10000,\ 53/250\) and the final crossing \(s=5427/20000\). The constants are \(A=133/1000,\ B=17689/60000,\ h=11913/20000,\ \gamma=25/24\). Each reference requires
\[
\gamma y^2+\sigma\left(2+\frac1{9(3+9/20)}\right)(1-A-\sigma-y)-B\le0.
\]
The decreasing part at the first reference excludes \(y\le121/1000\), and the increasing part at the second excludes \(y\ge221/500\). The replay uses the closed interval \(Y=[121/1000,221/500]\). At the final crossing the four squared singular values after removing one occurrence of \(s\) are \(r_1\ge r_2\ge r_3\ge f\). Set \(R=r_1+r_2+r_3+f-2\), \(\delta=2-r_1-r_2\), and \(z=R-h+y\). The crossing and budget guards give \(0\le\delta<1/20,\ 0\le\Delta<6/125,\ z\ge0,\ R<13/25\), where \(\Delta\) is the side spread. The excess in the replay is the latitude expression \(\mathcal E\) in the public proof. [Landed #3437 proof and analytic foundations](https://github.com/the-omega-institute/trureturing-experiments/blob/5d026e0cd788388b4a101a2229cf5d1024ff18d8/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/residual-gram-crossing.md)

On the three low-\(f\) exterior rectangles the verifier uses the three-plane estimate on \(\ker\ell\) with restriction factor \(3/5\), choosing any three-plane if \(\ell=0\). For \(301/10000\le f\le9/100\), the scalar floor is concave in \(f\) at fixed \(y\). Its branch quadratic coefficients are at most \(-2+\rho(y)/2<0\), with downward derivative jumps at \(h-y-f=s\) and \(9f/4=\eta\). The two endpoint checks therefore include the whole closed scalar band. The high-\(f\) estimate uses \(f\le r_3\) and applies from \(9/100\) through \(1\). [Public scalar, three-plane and cap estimates](https://github.com/the-omega-institute/trureturing-experiments/blob/5d026e0cd788388b4a101a2229cf5d1024ff18d8/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/residual-cofactor-crossing.md)

## Shifted Gram deficit in the residual rectangle

At the final crossing put \(w=h-y-f\). In singular coordinates the retained block of the pencil is \(x_0D+M(v)\), the off-diagonal entries are \(U(v),V(v)\), and the bottom scalar entry is \(\sqrt f\,x_0+\ell(v)\) with \(\ell(v)=\sqrt q\,e^*v\). Here \(e\) is unit, arbitrary at \(q=0\), and \(E=ee^*\). The common entry cap gives \(f+q\le1\). For either off-diagonal coefficient Gram \(G_i\), the Schur complement of the corresponding row or column norm defect, with scalar pivot \(1-f\), gives \(0\preceq G_i\preceq I-bE\) for \(b=q/(1-f)\). Write
\[
A_i'=I-G_i-bE,\quad d_f=b-q,\quad A_i=A_i'+d_fE,\quad
S_f=e^*(A_U'+A_V')e,\quad D_f=\operatorname{tr}(A_U'A_V').
\]
Then \(0\le S_f\le2(1-b)\) and \(D_f\ge0\). On a closed tile, write \(x=3-A-y_u-f_u\), \(\xi=x-q-2\Delta/(5y_l)\), \(r=4-\xi-q\), and \(S=S_f+2d_f\). The side marginals give \(\operatorname{tr}G_i\ge\xi\).

Let \(H=\mathbb E[\|U(v)\|^2\|V(v)\|^2]\) and \(C=\mathbb E[(1-\|U(v)\|^2)(1-\|V(v)\|^2)]\), with unit complex Haar measure in dimension four. Expanding the shifted Gram product gives
\[
\operatorname{tr}(G_UG_V)=\operatorname{tr}(G_U+G_V)-4+b^2+bS_f+D_f .
\]
If \(S_f\ge L\), the second Haar moments give
\[
H_b=\frac{\xi^2+2(\xi-2)+b^2+bL}{20},\qquad
C_b=\frac{(4-\xi)^2+b^2+bL}{20},\qquad
H-H_b\ge D_f/20,\qquad C\le C_b+H-H_b.
\]

Compressing the pencil on the off-diagonal directions gives the contraction disk used in #3437. Its cancellation moment is \(Z=\mathbb E[|\ell(v)|^2(v^*A_Uv)(v^*A_Vv)]\). Write \(a_i=e^*A_i e\), \(r_i=\operatorname{tr} A_i\le r\) and \(D_0=\operatorname{tr}(A_UA_V)=D_f+d_fS_f+d_f^2\). The third Haar moment gives
\[
120Z=q\big[r_Ur_V+D_0+a_Ur_V+a_Vr_U+2\operatorname{Re}(e^*A_U A_Ve)\big].
\]
Cauchy–Schwarz bounds the last term in the bracket by \(S\sqrt{D_0}\le\lambda D_0+S^2/(4\lambda)\). For \(q<1\), put \(E=ee^*\). Since \((I-qE)^{-1}=I+qE/(1-q)\), the inequality \(A_i(I-qE)^{-1}A_i\preceq A_i\) gives \(\|A_i e\|^2+qa_i^2/(1-q)\le a_i\). Summing over the row and column matrices, and using \(2\operatorname{Re}(e^*A_UA_Ve)\le\|A_U e\|^2+\|A_V e\|^2\) and \(a_U^2+a_V^2\ge S^2/2\), bounds the cross term by \(S-qS^2/[2(1-q)]\). The two trace terms separately contribute at most \(rS\). Consequently \(Z\le qB_Z/120+[q\lambda_+/6](H-H_b)\), using either pair below.
\[
\begin{aligned}
B_Z&=r^2+rS+S^2/(4\lambda)+(1+\lambda)(d_fS_f+d_f^2),
&\lambda_+&=1+\lambda,\qquad \lambda\in\{1/2,1,3/2\},\\
B_Z&=r^2+(r+1)S-qS^2/[2(1-q)]+d_fS_f+d_f^2,
&\lambda_+&=1 .
\end{aligned}
\]
The earlier calculation used \((r+1-q)S\) for the second branch. That coefficient requires a separate complement identity. Take \(y=17/50\), \(f=0\), \(q=1/2\), and both local deficit matrices diagonal with entries \((2/5,1073/3000,1073/3000,1073/3000)\), with the mark on the first coordinate. The displayed moment formula then exceeds the earlier ceiling by \(6/25\) in units of \(120Z/q\). [Review of the earlier calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/3441#issuecomment-7644355435)

The verifier uses \(r+1\ge2q_u\) so the quadratic correction in the second bound is nonnegative for \(0\le S\le2(1-q)\). For its upper enclosure the correction decreases in \(q\) at fixed \(S\), so the code takes \(q_l\) there and encloses the quadratic on the deficit interval. At \(q=0\) the formulas after multiplication by \(q\) give zero cancellation.

Use the public disk multiplier \(\mu(q)=1-q/3+q^2/21\) and trace estimate for \(t=\operatorname{tr}(D^{-1}M)\). The amplitude whose squared positive part enters the latitude inequality is bounded below by
\[
\sqrt H-\sqrt Z-\sqrt f\big(\|D^{-1}\|+\|t\|_{\rm coeff}/\sqrt2\big)\sqrt C
-\sqrt{fq/10}\,\|t\|_{\rm coeff}.
\]
The tile's lower weight is \(5\rho(y_l)s(h-y_u-f_u)/\mu(q_l)\). With \(Z_b=qB_Z/120,\ \alpha=q\lambda_+/6\) and \(\Theta\) the upper complement coefficient at the zero-slack trace intercept, the substitution \(H=H_b\) uses the derivative guard
\[
\max(\sqrt\alpha,\alpha\sqrt{H_b/Z_b})+\Theta\sqrt{\max(1,H_b/C_b)}\le1 .
\]
For each affine radicand the derivative ratio reaches its supremum at \(H_b\) or in the limit at infinity. The cancellation term in the guard is zero at \(q=0\), as also given by canceling \(q\) in \(\alpha^2H_b/Z_b\). The zero-spread test persists as \(H_b\) decreases and \(C_b,B_Z\) increase with spread.

For \(\Delta\le1/50\) the verifier partitions \([0,2(1-q_l/(1-f_l))]\) into eight closed \(S_f\) intervals and checks the applicable root slopes. At \(\xi\ge\xi_{\min}\ge3/2\), the signal root loss per unit trace drop is at most \((\xi_{\min}+1)/\sqrt{20((\xi_{\min}+1)^2-5)}\). The complement and cancellation slopes are bounded by \(1/4\) and \(\sqrt{q_u/120}(1+S_u/(2r_0))\), respectively, where \(S_u\) is the tile upper enclosure and \(r_0=4-x\). For the variable trace debit, the independent complement ceiling is \(((4-\xi_{\min})^2+1+(3-\xi_{\min})^2)/20\). It follows from the second Haar moment and Frobenius Cauchy–Schwarz for the contractions \(I-G_i\) with trace at most \(4-\xi_{\min}\le5/2\). At fixed trace, their squared norm is maximized by filling eigenvalues to one, with at most one fractional eigenvalue. The public supporting line charges the \(\delta,z,\Delta\) losses. For \(\Delta\ge1/50\) the scalar and first-order surplus bounds retain a positive spread credit before evaluating the tile. [Public disk multiplier, trace estimate and slack charges](https://github.com/the-omega-institute/trureturing-experiments/blob/5d026e0cd788388b4a101a2229cf5d1024ff18d8/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/residual-gram-crossing.md)

## Closed cover and replay

Every exterior row covers \(q\in[0,1]\), and every residual row uses \(y\in[1/4,2/5]\), \(f\in[0,1/100]\). The coupled estimate is used only on tiles with \(q_u\le7/10\) and \(f_u+q_u<1\). The restricted estimate includes the \(q=1\) boundary. A cap discard requires \(f_l+q_l>1\), so the full physical face \(f+q=1\) and the faces \(f=0\), \(q=0\) stay covered. The bisections retain both closed children and check exact root measures.

| Closed range or endpoint | Checks | Floor times \(10^{12}\), rounded down |
| --- | ---: | ---: |
| \(y\in[121/1000,1/4],\ f\in[0,301/10000]\) | 9 | 86204 |
| \(y\in[2/5,221/500],\ f\in[0,301/10000]\) | 14 | 218054189 |
| \(y\in[1/4,2/5],\ f\in[1/100,301/10000]\) | 27 | 17463832 |
| \(y\in Y,\ f=301/10000\) | 5 | 57948436 |
| \(y\in Y,\ f=9/100\) | 1 | 3341062655 |
| \(y\in Y,\ f\in[9/100,1]\) | 6 | 125903882 |
| Residual \(q\in[0,9/25]\) | 241 | 3938628 |
| Residual \(q\in[9/25,9/20]\) | 314 | 1803103 |
| Residual \(q\in[9/20,7/10]\) | 3966 | 372 |
| Residual \(q\in[7/10,1]\) | 158 | 1525940 |

Across the ten checked roots, the replay verifies **4,741** leaves and endpoint checks, with **2,187** leaves certified by the coupled cofactor. The least directed tile bound is recorded as a rational number in the fixture. Rounding down on the \(10^{-12}\) grid gives \(93/250000000000=372/10^{12}\).

The seam audit assigns \(f\ge9/100\) to the cap and \(301/10000\le f<9/100\) to the scalar band. Below that band it assigns \(y<1/4\) and \(y>2/5\) to the left and right exterior rectangles. In the central \(y\)-range it assigns \(f>1/100\) to the third exterior rectangle and \(f\le1/100\) to the residual region. A residual \(q\)-cut belongs to the band that starts there, with \(q=1\) assigned to the last band. The verifier checks all 567 Cartesian strata of singleton cuts and open intervals. Ownership and membership in each closed root are constant within each stratum. These structural checks are additional to the 4,741 inequalities checked on leaves and endpoints.

Run from the directory containing both replay files. The verifier uses only the Python standard library, with assertions enabled and directed rational roots at spacing \(10^{-10}\).

    set -o pipefail
    python3 -IBS verify_residual_gram_crossing_14335.py | cmp - residual-gram-crossing-14335.replay.json

The JSON records the public formula source, both reference checks, closed roots, exact minima and canonical leaf digests. The rank-one Gram method from #3437 retains its original digest label, “R249 full-space”. The verifier runs from its own source alone. [Verifier](verify_residual_gram_crossing_14335.py) · [Expected output](residual-gram-crossing-14335.replay.json) · [Pinned public verifier](https://github.com/the-omega-institute/trureturing-experiments/blob/5d026e0cd788388b4a101a2229cf5d1024ff18d8/experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/verify_residual_gram_crossing.py)
