# Gaussian recovery of a staggered Ward residual

For independent Gaussian errors on the calibrated Ward edge means, generalized least squares attains the minimum worst-case mean-square error for an unrestricted residual at any vertex of a nonbipartite component. That error equals twice the effective resistance between the vertex's two lifts, with each lifted resistance set to the corresponding observation variance. [Research issue #1490](https://github.com/the-omega-institute/trureturing-experiments/issues/1490) · [Pinned deterministic inverse Ward experiment #1484](https://github.com/the-omega-institute/trureturing-experiments/blob/380231888f2d2c48b5c0a670c6f954b3924b50ec/experiments/quantum-geometry/staggered-ward-inverse/README.md)

## Calibrated Gaussian model

Let the measured graph be finite and use the connected component of the target vertex \(v\). On each measured edge \(e=\{u,w\}\), the corrected staggered Ward flux divided by its known nonzero oriented scalar difference gives the mean \(m_e=(E_u+E_w)/2\). The noisy observation is \(y_e=m_e+\epsilon_e\), with independent \(\epsilon_e\sim N(0,\sigma_e^2)\) and known \(0<\sigma_e^2<\infty\). When the noise is specified on the raw flux, its variance is divided by the square of the calibration. The statistical parameter \(E\) ranges over all real residual vectors.

Write \(B\) for the signless incidence matrix with \(1/2\) at each endpoint of an edge row. Put \(W=\operatorname{diag}(\sigma_e^{-2})\) and \(Q=B^{\mathsf T}WB\). If \(Bx=0\), then \(x_u=-x_w\) on each edge. An odd closed walk forces \(x\) to vanish at its start, and connectivity forces it to vanish throughout the component. Thus \(Q\) is positive definite on a nonbipartite component.

The generalized least-squares estimator \(\widehat E=Q^{-1}B^{\mathsf T}Wy\) has mean \(E\) and covariance \(Q^{-1}\), since the observation covariance is \(W^{-1}\). In particular its mean-square error at \(v\) is \((Q^{-1})_{vv}\) for every \(E\).

For the lower bound against arbitrary measurable estimators of \(E_v\), put the centered prior \(N(0,tI)\) on \(E\). Completing the square in the Gaussian likelihood and prior gives posterior covariance \((Q+t^{-1}I)^{-1}\). The posterior mean minimizes squared loss, so every estimator has integrated risk at least \(((Q+t^{-1}I)^{-1})_{vv}\). Its supremum risk is at least its integrated risk. Sending \(t\to\infty\) gives \((Q^{-1})_{vv}\) and proves minimax equality. Other connected components have independent observations, and their parameters can be held fixed for the lower bound.

If the component is bipartite, choose \(x_v=1\) and alternate \(+1,-1\) across its edges. Then \(Bx=0\), so \(E=tx\) and \(E=-tx\) have the same observation law, while their target values are \(\pm t\). The average of the two squared errors under that law is at least \(t^2\) for every estimator, and the minimax risk is infinite. This also covers an isolated vertex.

## Effective resistance of the two lifts

The bipartite double cover has lifts \(u^+,u^-\) and two undirected edges \(u^+w^-\) and \(u^-w^+\) for each observed edge, each with conductance \(g_e=\sigma_e^{-2}\). Count each undirected edge once in the Dirichlet energy \(\mathcal D(f)=\sum_{\widetilde e}g_{\widetilde e}(f(a)-f(b))^2\). For a connected nonbipartite base component the cover is connected. Its conductance between \(v^+\) and \(v^-\) is the minimum energy among voltages with \(f(v^+)-f(v^-)=1\). Its effective resistance is the reciprocal of that minimum. [Dörfler, Simpson-Porco and Bullo, electrical network conventions](https://www.control.utoronto.ca/~jwsimpson/papers/2017k/)

Let \(J\) exchange the sheets. For any admissible \(f\), the antisymmetric voltage \((f-f\circ J)/2\) retains the unit voltage difference and has energy at most \(\mathcal D(f)\) by convexity and sheet symmetry. Hence the Dirichlet minimum can be taken over \(f(u^\pm)=\pm x_u\) with \(x_v=1/2\). The energy is
\[
 \mathcal D(f)=2\sum_{e=\{u,w\}}g_e(x_u+x_w)^2=8x^{\mathsf T}Qx.
\]
Writing \(e_v\) for the unit vertex vector, Cauchy–Schwarz in the \(Q\) inner product gives \(x_v^2\le (Q^{-1})_{vv}(x^{\mathsf T}Qx)\). Equality is attained by \(x=Q^{-1}e_v/(2(Q^{-1})_{vv})\). Thus the unit-voltage minimum is \(2/(Q^{-1})_{vv}\), and
\[
 \inf_{\widehat e}\sup_{E}
 \mathbb E_E[(\widehat e(y)-E_v)^2]
 = (Q^{-1})_{vv}
 = 2R_{\rm eff}(v^+,v^-).
\]
For a bipartite component the two lifts are disconnected, in agreement with infinite effective resistance and infinite risk.

## Exact replay

On triangle \(01,12,20\), choose standard deviations \(1,1/2,1/3\). The one-triangle inverse row at vertex \(0\) is \(y_{01}-y_{12}+y_{20}\). Its variance is \(49/36\). The cover is a six-cycle with two paths of equal series resistance \(49/36\) between the two lifts of \(0\), giving effective resistance \(49/72\).

Add a second identical triangle meeting the first only at \(0\), with independent errors on all six readings. The two triangle estimators use disjoint error sets, so their average has variance \(49/72\). Their covers meet only at the two root lifts and put the resistances in parallel, giving \(49/144\). For the deterministic model of #1484, the choice of error bounds \(w_e=\sigma_e\) gives shortest odd-walk cost \(11/6\) on both graphs. The identical extra triangle halves the Gaussian risk and leaves that bounded-error minimax value unchanged.

With a stem \(30\) of standard deviation \(1/5\) and target \(3\), the Gaussian risk increases by \(4/25\) to \(1369/900\). The two lifted stem resistances add \(2/25\) in series, giving \(1369/1800\). The replay computes the generalized least-squares covariance and independently solves the cover's grounded unit-current equations in rational arithmetic. It also checks the diffuse-prior covariance limit along an increasing sequence, deterministic distances, and bipartite ambiguity.

~~~sh
python3 experiments/quantum-geometry/staggered-ward-gaussian/ch39-ward-gaussian.py
~~~
