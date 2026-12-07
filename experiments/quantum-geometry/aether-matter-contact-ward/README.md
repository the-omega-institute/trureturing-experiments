# Covariant contact completion of the Euclidean matter Ward identity

The free scalar doublet admits a joint metric and vector Ward identity for the renormalized Euclidean determinant, including the terms supported where two source insertions coincide. The construction uses the compact, closed Euclidean model and a covariant heat regulator. [Separated Lorentzian matter cut](https://github.com/the-omega-institute/trureturing-experiments/pull/1630) · [Research issue #1631](https://github.com/the-omega-institute/trureturing-experiments/issues/1631)

## A positive matrix differential operator

Let \(X\) be a smooth compact four-manifold without boundary, \(g\) a smooth Riemannian metric and \(u\) a smooth nowhere-zero vector field. Write \(w=u/|u|_g\) and let \(C,M^2\) be constant real symmetric positive \(2\times 2\) matrices. Their commutator can be nonzero. The Euclidean quadratic operator on the scalar pair is
\[
 P_{g,u}=-\nabla_\mu\!\left(\big[g^{\mu\nu}C+
                       w^\mu w^\nu(I-C)\big]\nabla_\nu\right)+M^2.
\]
For a real cotangent vector \(\zeta\), its principal symbol is
\[
 C\big(|\zeta|_g^2-w(\zeta)^2\big)+I\,w(\zeta)^2
 \ \succeq\ \min(1,\lambda_{\min}(C))|\zeta|_g^2 I .
\]
Integration by parts gives \(P_{g,u}\ge\lambda_{\min}(M^2)I>0\) as an operator on \(L^2(dV_g)\). The positive self-adjoint elliptic realization has compact resolvent. The heat trace is finite for each positive heat time and decays at large heat time.

## Covariant regulator and subtraction

Pullback by a diffeomorphism is unitary from \(L^2(dV_g)\) to \(L^2(dV_{\psi^*g})\). It conjugates \(P_{g,u}\) to \(P_{\psi^*g,\psi^*u}\), since \(w\) and the coefficient in the quadratic action are defined tensorially. For source differentiation one may move to a fixed Hilbert space of half densities, by identifying a scalar \(\phi\) with \(\phi(dV_g)^{1/2}\). The induced diffeomorphism on half densities is then independent of \((g,u)\).

The proper-time functional
\[
 W_\epsilon[P]=-\tfrac12\int_\epsilon^\infty \operatorname{Tr}(e^{-tP})\,\frac{dt}{t}
\]
is invariant for each \(\epsilon>0\). The heat expansion of a strongly elliptic second-order matrix differential operator on a closed manifold gives integrated local coefficients \(A_j\) of \(t^{(j-4)/2}\). Unitary conjugation leaves the trace invariant at every \(t\), so uniqueness of asymptotic coefficients gives joint invariance of each \(A_j\). A finite invariant choice is
\[
 W_{\rm ren}[P]=-\tfrac12\int_0^\infty
 \left(\operatorname{Tr}(e^{-tP})-\mathbf 1_{(0,1]}(t)
                      \sum_{j=0}^4 A_j t^{(j-4)/2}\right)\frac{dt}{t}.
\]
The subtractions involve only local source densities. In each smooth finite-parameter family used for source variations, the symbol bounds and positive gap hold in an open parameter neighborhood. The parameter-dependent local resolvent parametrix gives the same heat remainder order after the first two parameter derivatives. Thus the subtracted small-\(t\) integrand, including both variations, is \(O(t^{-1/2})\) or better. The gap bounds the large-\(t\) tails, also after differentiation. The identity follows for the renormalized functional as well as for the regulated one. [General heat expansion](https://doi.org/10.1007/BF00276190) · [Fegan and Gilkey, positive matrix leading symbol, pp. 233–234](https://msp.org/pjm/1985/117-2/pjm-v117-n2-p03-s.pdf)

## Differentiating the source identity

Use the unnormalized \(u\) as the independent vector source and write \(B=(g,u)\), \(H=(h,v)\). In the affine space of symmetric metric and vector fields the admissible sources form an open set. Joint diffeomorphism invariance gives
\[
 D W_B[\mathcal L_\xi B]=0,\qquad
 D^2W_B[H,\mathcal L_\xi B]+D W_B[\mathcal L_\xi H]=0 .
\]
In a fixed half-density space the second derivative of \(W[P_B]\) has a term quadratic in the first variations of \(P_B\) and another term linear in the second variation of \(P_B\). The latter is local in the two source positions because \(P_B\) depends differentially on its sources. The term \(D W_B[\mathcal L_\xi H]\) comes from differentiating the source orbit itself. For example the regulated Hessian in directions \(H,K\) has the Duhamel form
\[
 \tfrac12\int_\epsilon^\infty\operatorname{Tr}(P_{HK}e^{-tP})\,dt
 -\tfrac12\int_\epsilon^\infty\int_0^t
 \operatorname{Tr}(P_H e^{-(t-s)P}P_K e^{-sP})\,ds\,dt .
\]
Here \(P_H,P_K,P_{HK}\) are derivatives in the fixed half-density space. The derivatives of the local heat subtractions are included in the renormalized Hessian. The second source variation and the derivative along the source orbit supply the coincidence contributions in the Ward identity. On a compact flat background the first variation need not vanish. For example the invariant functional \(W_B=\Lambda\int dV_g\) on a flat four-torus gives \(D W_B[\mathcal L_\xi H]=(\Lambda/2)\int(f')^2d^4x\) for \(\xi=f(t)\partial_t\) and \(h_{00}=f'(t)\), with all other entries zero. The first variation is required unless the background is stationary for the chosen functional.

The replay isolates the cancellation in the unregulated finite determinant. It uses the same noncommuting \(C,M^2\) as the spectral fixture in two momentum blocks of a positive real matrix \(P\). For a skew generator \(B_0\) and an arbitrary symmetric perturbation \(V\), the family \(P_{s,\lambda}=e^{sB_0}(P+\lambda V)e^{-sB_0}\) has a determinant independent of \(s\). At \(s=\lambda=0\) the mixed derivative splits into
\[
 -\tfrac12\operatorname{Tr}\!\left(P^{-1}[B_0,P] P^{-1} V\right)
 +\tfrac12\operatorname{Tr}\!\left(P^{-1}[B_0,V]\right)=0.
\]
The example verifies this relation for every independent symmetric \(V\) of the chosen block matrix and exhibits one \(V\) for which both terms are nonzero. The finite matrix check tests the differentiation and signs. The continuum completion uses the covariant differential operator and its heat trace.

The construction gives the coincident identity for external sources in the Gaussian Euclidean matter determinant. A Lorentzian causal construction, a comparison with the Lorentzian contact extension and dynamical metric or vector loops remain open here.

~~~sh
python3 ch39-aether-matter-contact-ward.py
~~~
