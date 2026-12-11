# Curvature coupling in one-event comoving energy reconstruction

Consider a massless scalar on the four-dimensional flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\), with \(A>0\), equation \((-\Box_g+\xi R_g)\phi=0\), and curvature convention \(R_g=6a^{-3}P_0a\) for \(g=a^2\eta_{\mathrm M}\). Here \(P_0=\partial_t^2-\Delta\) and \(\eta_{\mathrm M}\) is the Minkowski metric of signature \((-+++)\). Compare two centered quasifree Hadamard states of the same scalar. Their smooth symmetric conformal covariance difference \(C(Y,Z)\) solves \(P_0\) in both slots on the background. Fix \(X=(T,0)\) and \(0<s_*<T\), and write \(\mathcal D=\{(s,y):s_*<s\le T,\ |y|\le T-s\}\). Use prescribed conformal pulses \(a=At(1+\lambda u+\mu w)>0\), with smooth compact \(u,w\) supported in \((s_*,T)\times\mathbb R^3\). Read the comoving energy density difference at \(X\) after transport from the common early background. Define \(\beta=1-6\xi\), so the conformal field obeys \((P_0-Q)\chi=0\) with \(Q=\beta P_0a/a\). [Conformal covariance for massless fields](https://arxiv.org/abs/1205.5616)

If \(\xi\notin\{0,1/6\}\), the first and mixed second energy derivatives for this family determine \(C\) on \(\mathcal D^2\) without the zero-pulse energy. At minimal coupling the derivative kernel is exactly the set of differences whose physical covariance on \(\mathcal D^2\) is \(h(Y)+h(Z)\) for a smooth physical free solution \(h\). At conformal coupling every positive-order energy derivative is zero. In each case the derivative kernel coincides with that of all sufficiently small finite pulse readings after subtraction of the zero-pulse energy difference. [Minimal energy kernel and its finite meaning](https://github.com/the-omega-institute/trureturing-experiments/blob/d393a5ebb39027ebd2295d4d84f17d9f1bf8d06d/experiments/quantum-geometry/radiation-constant-cross-stress/README.md) · [Curvature-coupling classification for the Wick detector](https://github.com/the-omega-institute/trureturing-experiments/blob/6fd4497c7b12c9e510df7ad8598dd769eca71a1d/experiments/quantum-geometry/radiation-curvature-coupling-wick/README.md)

## The energy improvement at the event

Every fixed pulse vanishes near \(X\). In that neighborhood let \(W_Q(Y,Z)=C_Q(Y,Z)/(a_0(t)a_0(t'))\) be the evolved physical covariance difference and let \(J_Q(t,x)=W_Q((t,x),(t,x))\). The field-dependent difference in the renormalized energy there is the minimal bilinear derivative term plus the curvature improvement:
\[
 \Delta\rho_Q(t,x)=
  \left.\frac{\partial_t\partial_{t'}+\nabla_x\cdot\nabla_{x'}}{2a_0(t)^2} W_Q\right|_{\rm diag}
 +\frac{\xi}{a_0(t)^2}
    \left[\frac{3}{t^2}J_Q+\frac3t\partial_t J_Q-\Delta J_Q\right].
 \tag{1}
\]
The improvement in the covariant stress is \(\xi[G_{\alpha\gamma}+g_{\alpha\gamma}\Box_g-\nabla_\alpha\nabla_\gamma](\phi^2)\). Indeed \(G_{tt}=3/t^2\) and \(g_{tt}\Box_g-\nabla_t\nabla_t=3t^{-1}\partial_t-\Delta\) on the flat radiation metric. The physical comoving energy contracts with \(a_0^{-1}\partial_t\) twice. The smooth covariance difference permits this point-split calculation directly and the common geometric subtractions cancel.

## Separated collars determine the mixed differences

On the cone write \(Y=(s,r\omega)\), \(r=T-s\), and use \(v=T-s-|y|\) in a collar. Let \(u=v^2b\). For \(V_u=s^{-1}P_0(su)\), the cone value is zero and the first normal jet is \(-4(sr)^{-1}\partial_s(sr\,b|_\Gamma)\). The actual potential derivative is \(\beta V_u\). For a pair of distinct directions choose compact spacelike separated collars about the two target events. These collars exist since their squared spatial separation minus squared time separation is \(2rr'(1-\omega\cdot\omega')>0\). Their supports are disjoint, so the mixed variation of \(Q\) vanishes. The retarded background kernel cannot connect the two supports, so the terms with both insertions in one slot also vanish. [Separated supports in the minimal energy inverse](https://github.com/the-omega-institute/trureturing-experiments/blob/d393a5ebb39027ebd2295d4d84f17d9f1bf8d06d/experiments/quantum-geometry/radiation-constant-cross-stress/README.md)

For the surviving cross-slot terms, any undifferentiated cone delta in either variable kills the zero cone value of its potential. The first term of (1) gives the angular factor \(1+\omega\cdot\omega'\). In its normalization \(1/(2a_0^4)\) in conformal variables, the improvement gives \(-4\xi\,\omega\cdot\omega'\) because the cross-slot term of the diagonal spatial Laplacian is twice the mixed gradient. Other second spatial derivatives act twice in only one Green slot and then leave an undifferentiated delta in the other. The exact mixed normal coefficient therefore has the same prefactor as the minimal coefficient with the substitutions \(\beta^2\) and
\[
 1+(1-4\xi)\,\omega\cdot\omega' .
 \tag{2}
\]
For \(\beta\ne0\) this factor is nonzero on a dense set of angular pairs. Inserting the two first normal jets and integrating by parts in the independent generator times gives \(\partial_s\partial_{s'}[C(Y,Z)/(ss')]=0\) there, since arbitrary compact collar traces are available. Smoothness supplies all remaining angular pairs including coincident angles. Integrating over a time rectangle and sending the upper anchors to the vertex yields
\[
 \frac{C(Y,Z)}{ss'}=\frac{C(Y,X)}{sT}+\frac{C(X,Z)}{Ts'}-\frac{C(X,X)}{T^2}.
 \tag{3}
\]

## A second normal jet reads the anchor

Suppose \(\xi\beta\ne0\). In a compact collar take \(u=v^3b\). Its potential \(V_u\) and first normal derivative both vanish on the cone. The second normal derivative is
\[
 k_u(s,\omega)=\partial_v^2 V_u|_\Gamma=-\frac{12}{sr}\partial_s(sr\,b|_\Gamma).
\]
This follows from the part of \(s^{-1}P_0(s\,\cdot\,)\) with a normal derivative, namely \(-2\partial_s\partial_v+(2/r-2/s)\partial_v\) in the collar. In (1) all first-variation terms with at most one derivative of the retarded delta vanish. Only the diagonal \(-\xi\Delta J_Q/a_0^2\) term differentiating the first-order Green factor twice survives. The coefficient of \(\delta''(T-s-|x-y|)\) in the Laplacian of the cone delta is \(|\nabla_x(T-s-|x-y|)|^2=1\). Two equal first-order covariance slots give
\[
 \partial_\lambda\Delta\rho_X|_0
  =-\frac{\xi\beta}{2\pi a_0(T)^4}
     \int_{\Gamma} r\, k_u(s,\omega)C(X,Y)\,ds\,d\omega .
 \tag{4}
\]
In the \(\delta''\) pairing only the second normal jet of \(V_u\) survives. Every compact smooth \(k_u\) with \(\int sr k_u\,ds=0\) at each angle is realized by its weighted primitive and a transverse extension. Normalize \(srk_u\,ds\) as a unit shell near \(Y\) minus a unit shell approaching \(X\), with any shared angular localization of unit mass. Vanishing of (4) gives \(C(X,Y)/s=C(X,X)/T\) along the cone. Hence (3) reduces to \(C(Y,Z)=kss'\) with \(k=C(X,X)/T^2\). The characteristic energy identity for smooth free waves extends this equality in both slots from the cone surface to \(\mathcal D^2\). [Two-slot characteristic uniqueness](https://github.com/the-omega-institute/trureturing-experiments/blob/1b4fb295159dd0a2c4f617f60a6465a1405433fd/experiments/quantum-geometry/radiation-general-cone-wick/README.md)

## A time pulse reads the remaining coefficient

Choose a nonzero smooth \(p\) compactly supported in \((s_*,T)\). Choose \(u=p(s)\) on a spatial ball of radius greater than \(T-s_*\), using a compact spatial cutoff. For incoming conformal solution \(t\), the relevant solution on the observation cone is the homogeneous \(f_\lambda\) that obeys
\[
 f_\lambda''=\beta\,\frac{\lambda(tp)''}{t(1+\lambda p)}f_\lambda.
\]
Its expansion has first coefficient \(\beta tp\) and second coefficient \(f_2\) with \(f_2''=\beta(\beta-1)p(tp)''\), with zero incoming data for both coefficients. Compact support gives
\[
 f_2'(T)=-\beta(\beta-1)\int_{s_*}^T s(p')^2\,ds .
 \tag{5}
\]
Indeed \(p(sp)''=s(pp')'+2pp'-s(p')^2\), whose first two terms have zero integral.

For \(C=kss'\) on \(\mathcal D^2\), transport and coincidence derivatives at \(X\) may be evaluated using the rank-one kernel from \(f_\lambda\). The smooth remainder is zero on the product of cone interiors by retarded support, so its derivatives at the vertex vanish by continuity. Near the event, the rank-one physical wave \(f_\lambda/a_0\) has zero background derivatives at \(\lambda=0\), and its first amplitude coefficient vanishes there. Thus the minimal kinetic term in (1) has zero second derivative. In the improvement, the contribution of \(f_2\) without its derivative cancels:
\[
 \big[\lambda^2\big]\left[\frac3{T^2}k(f_\lambda/a_0)^2+
                  \frac3T\partial_t\big(k(f_\lambda/a_0)^2\big)\right]_{t=T}
   = \frac{6k}{A^2T^2} f_2'(T).
\]
The second energy derivative is \(12\xi k f_2'(T)/(a_0(T)^2A^2T^2)\). When \(\xi\ne0\) and \(\beta\ne0\), one also has \(\beta\ne1\), and (5) is nonzero. Taking equal directions in the mixed data therefore fixes \(k=0\).

If \(C=0\) on \(\mathcal D^2\), the exact retarded solution map gives zero on the product of the interiors for any finite admissible pulse, and smoothness gives zero energy difference at the vertex. At minimal coupling, the constant physical solution transports to itself, which gives precisely the finite ambiguity of the cited minimal result. At conformal coupling \(Q=0\) for each trial. Both the scaled two-point evolution and the metric near \(X\) then give the background reading at every amplitude.

## Replay

The standard-library companion evaluates the two cone jets, the angular improvement, and the exact rational pulse integral that makes the generic residual energy visible. Supply the pinned general-cone Wick, minimal energy, and curvature-coupling Wick READMEs in that order if the neighboring copies differ from the cited versions.

`python3 ch39-radiation-curvature-coupling-energy.py wick.md minimal.md coupling.md`
