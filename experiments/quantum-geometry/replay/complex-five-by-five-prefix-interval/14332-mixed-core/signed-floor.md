# Signed first-minor and cofactor floor

The scope is the raw Hermitian PSD Gram on \(\mathbb C^5\otimes\mathbb C^5\) with unit product cap, rank-five truncation, and the fixed least-spread pencil. At trial \(3583/250\), the marked square is \(s=5427/20000\) and a crossing requires
\[
\mathcal E=\gamma y^2-B+5\Delta/6+F_4+2sR+
\rho(y)(e_4/5+J_1+5J_2)\le0 .
\]
The quantity in this display is the latitude excess \(\mathcal E\) used by the fixture. The quadratic cofactor coefficient is \(5\rho(y)\).

Use \(A=167/1250,\ B=27889/93750,\ \gamma=25/24,\ h=11901/20000\) and \(\rho(y)=5/[9(3+7/40+(B-\gamma y^2)/(21/20))]\). The arithmetic is restricted to the closed core box defined in the [regional certificate](README.md). It uses the interior cap $f+q<1$, the positive shifted deficit cap $1-q/(1-f)>0$, and the original crossing guards.

## Shared axial mass

Put \(w=h-y-f,\ W=w+z,\ r_3=W+\delta,\ p=sr_1r_2r_3,\ M_*=r_1r_2\min(s,r_3)\). Write \(U,V\) for the bottom column and row maps and \(\ell(v)=\sqrt q\,e^*v\). Let \(K=e^\perp\) within the four-dimensional perpendicular input. Put \(b=q/(1-f)\), \(\kappa=1-b>0\). For \(i=U,V\), use \(0\preceq G_i\preceq I-b ee^*\), the shifted deficit \(a_i\in[0,\kappa]\) and the normalized deficit \(\alpha_i=a_i/\kappa\). The axis mass is \(g_i=\kappa(1-\alpha_i)\). Let \(x_i\) be the kernel trace in the \(s,r_3\) output modes and \(\lambda_i\) the fraction of that axis mass in the same modes. Set \(\lambda_i=0\) if \(g_i=0\). The kernel trace lower bound is
\[
\tau_i=2-A-y-f-2\Delta/(5y)+fb+a_i.
\]
The top-output Gram, conjugated by \((I-b ee^*)^{-1/2}\), is a positive contraction of rank at most two. Its normalized trace is \(\operatorname{tr}G_{i,H}+(b/\kappa)g_i(1-\lambda_i)\le2\). Subtracting the top normalized trace from the full normalized trace also gives
\[
x_i+(1-\alpha_i)\lambda_i \ge
(\tau_i+1-\alpha_i-2)_+
=(1-A-y-f-2\Delta/(5y)+fb-b\alpha_i)_+.
\]
Denote a directed lower bound on the right by \(\eta_i\).

Define \(Q_H=(\operatorname{tr}G_{U,H}+\operatorname{tr}G_{V,H})/4\) and \(T_\Sigma=(\operatorname{tr}G_U+\operatorname{tr}G_V)/4\). The eight off-diagonal first minors have weights at least \(p\) on the top modes and \(M_*\) on the two low modes of each side. Their contribution is at least
\[
 p+M_*(T_\Sigma-1)+(M_*-p)(1-Q_H),\qquad
 1-Q_H\ge\frac{b}{4}\sum_i(1-\alpha_i)(1-\lambda_i).
\]
The first two terms enter the baseline. The displayed top-trace bound pays the entire extra first-minor gain.

For the second minors, put \(c=1-\sqrt{\max(s,r_{3u})}\) rounded down and \(W_*=\rho(y_l)s w_l\). In the weighted Frobenius extraction the reciprocal factor exceeds one by at least \(c(\lambda_U(v)+\lambda_V(v))\). The degree-two restrictions \(K\) and \(e^2\) are orthogonal and have Haar weights \(3/5\) and \(1/10\). The increment in latitude is at least
\[
W_*c\sum_{i=U,V}\left[3(\sqrt{x_i\tau_j^-/12}-d_K)_+^2+B_*^2\lambda_i/2\right],
\qquad j\ne i .
\]
The pre-cancellation kernel signal squared is at least \(x_i\tau_j^-/12\) by the Haar product formula and nonnegative product trace. Here \(d_K\) is the upper kernel cancellation and \(B_*\) is the lower axis signal after the disk and trace debits. The surplus is the part beyond the coefficient-one projected signals in the signed bound.

The replay minimizes the sum of the two increments per side over \(0\le\lambda\le1,\ x\ge0,\ x+C\lambda\ge\eta\) in the form
\[
 A_*(1-\lambda)+D_*\lambda+J(\sqrt{Tx}-d_K)_+^2 .
\]
The constants are \(C=1-\alpha_i^-\), \(A_*=[\rho(y_l)(M_*-p)^-]b^-(1-\alpha_i^+)/4\), \(D_*=W_*cB_*^2/2,\ J=3W_*c,\ T=\tau_j^-/12\).
When \(C=0\) the physical disk signal vanishes. When \(D_*\le A_*\) the relaxed optimum takes \(\lambda=1\). Otherwise it takes \(\lambda=(\eta-x)_+/C\) and reduces to a convex function on \([(\eta-C)_+,\eta]\). With \(m=(D_*-A_*)/C\), use the right endpoint if \(m\ge JT\). Otherwise clip \(J^2Td_K^2/(JT-m)^2\) to the interval. Evaluating the exact optimizer with a directed lower square root gives a lower floor.

## Signed latitude baseline

On \(K\), for lower traces \(u,v\) in \([1,3]\), reverse pairing of extreme contraction spectra gives overlap \((u-2)_++(v-2)_++\min(1,u-1)\min(1,v-1)\). The signal threshold \(H_0\) is the trace product plus that overlap divided by \(12\). The correlated complement is bounded above by \(1-(u+v)/3+H\), where \(H\) is the actual signal. The overlap has partial slopes in \([0,1]\), including one-sided slopes at the internal joins. This gives directed bounds on both root changes as spread decreases the traces. The independent complement bound uses squared Frobenius norm at most \(\min(1,3-u)^2+(2-u)_+^2\) on the first side and the corresponding expression on the second. The replay checks the moment monotonicity guard with the full kernel trace multiplier. On the axis, the accepted disk signal and modulus use the same two normalized deficits.

The scalar part uses \(p\ge s[w+z+(1-r_3)\delta]\), \(F_4\ge2fW+2(1-r_3)\delta\), \(e_4\ge sR+[1+(2-1/20)s]fW\), and \(M_*\ge\min(s,w)-s\delta\). The \(q\) gain from the paired principal squares and the off-diagonal trace debit are bounded together. The point \(h-y-f_u=s\) separates the two quadratic branches. The checker minimizes each branch on its closed part of the \(y\) interval, testing endpoints and the vertex if it is inside that part. For the normalized sum \(N\) of principal minors and coefficient-one projected cofactor terms, \(N\ge0\) implies \(\rho(y)pN\ge W_*N\). Thus a signed lower bound for \(N\) can use \(W_*\) even when the bound is negative.

The principal cross terms and cofactor losses share the same trace vector. Subtract the centered Frobenius pairing divided by \(s\), then use the top entry caps, the other retained diagonal coefficient, the centered \(\sqrt z\) bound and the fixed bottom shift. The axis and kernel coefficients combine by Euclidean support. The code tries two tangents to the principal trace square. With \(L=\delta+z/2+4\Delta/5\) on a closed interval with positive lower endpoint \(L_l\), it subtracts rate \(1/2\) or \(3/4\) times \(L\) from the linear credits and adds that rate times \(L_l\). It checks positivity of all remaining credits and minimizes rational quadratics over the bounded \(\sqrt\delta,\sqrt z\) intervals.

The mixed fourth-minor bound occupies the orthogonal monomials with one axis factor and one kernel factor. It adds to the two restrictions here. [Mixed fourth-minor derivation](README.md#mixed-cofactor-inequality) · [Rational implementation](core_floor.py)
