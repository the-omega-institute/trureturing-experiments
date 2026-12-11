# Lapse perturbations recover covariance at conformal coupling

On the spatially flat radiation background \(g_0=(At)^2(-dt^2+dx^2)\), \(A>0\), compare two centered quasifree Hadamard states of a massless scalar with equation \((-\Box_g+\xi R_g)\phi=0\). Use signature \((-+++)\) and the curvature convention \(R_{a^2\eta_{\mathrm M}}=6a^{-3}(\partial_t^2-\Delta)a\) on conformal Minkowski metrics. The smooth symmetric covariance difference \(C\) of the scaled field \(\chi=At\phi\) is a free wave bisolution on \(g_0\) for every \(\xi\). Fix \(X=(T,0)\) and \(0<s_*<T\), and let \(\mathcal D=\{(s,y):s_*<s\le T,\ |y|\le T-s\}\). At \(X\), read the renormalized Wick-square difference multiplied by \((AT)^2\). Each metric pulse equals the background near \(X\) and before onset. Both incoming states use the same retarded transport through each prescribed pulse. [Conformal scalar and Wick products](https://arxiv.org/abs/0806.0803)

Allow smooth compact perturbations of the lapse below, keeping the common temporal Cauchy time \(t\). For every \(\xi\ne0\), the first and mixed second derivatives of that single Wick detector determine \(C\) on \(\mathcal D^2\). The zero-pulse value is redundant. Equality of all derivatives at the background allows a nonzero response at small finite amplitudes. At \(\xi=1/6\) a compact example reaches beyond the background cone and has a nonzero finite response whose full Taylor jet at zero is zero.

## A compact lapse collar

Write \(a_0=At\) and \(g=a_0^2\widehat g\), where
\[
 \widehat g=\eta_{\mathrm M}+(\lambda u+\mu w)\,dt^2,
 \qquad u,w\in C^\infty_c((s_*,T)\times\mathbb R^3).
\]
At small amplitudes the positive lapse and flat spatial metric of \(\widehat g\) give bounded coordinate speed and temporal Cauchy slices. In the field \(\chi=a_0\phi\) the equation can be written
\[
 \left[-\Box_{\widehat g}+\xi R_{\widehat g}
     +(1-6\xi)a_0^{-1}\Box_{\widehat g}a_0\right]\chi=0.
\]
This follows by applying the four-dimensional conformal transformation laws to the wave and curvature terms. At the background the operator is \(P_0=\partial_t^2-\Delta\). The variation of the kinetic term has coefficients linear in \(u,\partial u\). The variation of \(a_0^{-1}\Box_{\widehat g}a_0\) also uses at most those coefficients. For the covariant perturbation \(h=u\,dt^2\) of flat space,
\[
 \delta R_{\widehat g}=\partial_\alpha\partial_\gamma h^{\alpha\gamma}
       -\Box_{\eta_{\mathrm M}}\operatorname{tr}_{\eta_{\mathrm M}} h
       =\Delta u .
\]
Here \(h^{tt}=u\) and \(\operatorname{tr}h=-u\). [Scalar-curvature variation](https://www.cds.caltech.edu/~marsden/bib/1975/02-FiMa1975/FiMa1975.pdf)

Near a compact patch of the background cone surface \(\Gamma\) away from the vertex put \(v=T-s-|y|\). Choose \(u=v^2b\), with \(b\) smooth and compact in a collar of that patch. Then \(u=\partial_\alpha u=0\) on \(\Gamma\), and \(\delta R_{\widehat g}=2b\) there because \(|\nabla_y v|=1\). The linearized equation is the free retarded wave equation with source equal to minus the linear operator variation acting on the free solution. The flat retarded Green function at \(X\) only uses the source restriction to \(\Gamma\). Thus this linearized transport uses just the multiplier \(-2\xi b\) in the cone measure \(d\mu_X=(T-s)ds\,d\omega/(4\pi)\). The trace of \(b\) can be any smooth compact function on the patch.

## Recovery in two slots

The first normalized Wick derivative is \(-4\xi\int_\Gamma b(Y)C(X,Y)d\mu_X(Y)\), since the covariance evolves in both slots. Vanishing for all collars gives \(C(X,Y)=0\) on \(\Gamma\). For \(Y,Z\in\Gamma\) on distinct rays their separation is spacelike. The squared spatial separation minus squared time separation is \(2(T-s)(T-s')(1-\omega\cdot\omega')>0\). Choose the two collar supports within spacelike separated compact neighborhoods. The mixed operator derivative vanishes by locality and disjointness. The background retarded kernel cannot connect the supports, so both ordered terms with two insertions in one slot vanish. The two cross-slot terms remain and give
\[
 8\xi^2\int_{\Gamma^2} b(Y)d(Z)\,C(Y,Z)\,d\mu_X(Y)d\mu_X(Z),
\]
where \(w=v^2d\). Vanishing of these data gives \(C(Y,Z)=0\) at all distinct directions by localization and at coincident directions by continuity. The characteristic energy identity for the backwards cone implies that a smooth free solution vanishing on \(\Gamma\) vanishes on \(\mathcal D\). Applying it in the second and then the first slot extends zero from \(\Gamma^2\) to \(\mathcal D^2\). Linearity of the readings in the incoming covariance gives determination. In fact the separated mixed data alone already yield this conclusion, and then the first and zero-pulse data are also fixed. [Characteristic energy on the truncated cone](https://github.com/the-omega-institute/trureturing-experiments/blob/1b4fb295159dd0a2c4f617f60a6465a1405433fd/experiments/quantum-geometry/radiation-general-cone-wick/README.md)

Conversely, if the smooth covariance difference vanishes on \(\mathcal D^2\), then all its derivatives vanish there by continuity from the product of the cone interiors. Every fixed finite-order Taylor coefficient of perturbed transport is a sum of causal chains of background retarded operations with local differential insertions in the pulse support. This follows by repeatedly differentiating the common wave equation with incoming data fixed, and applying the free retarded solution in each order. Evaluating at \(X\) confines these chains in each slot to the background cone after onset. Their final evaluations against the free covariance and its derivatives therefore vanish. Equivalently, solve this recursive transport first for observation arguments in the cone interior and use smoothness up to the vertex. Hence the full Taylor-jet kernel is exactly the kernel given by the separated mixed data.

## A finite widening of the past cone

At \(\xi=1/6\), choose two times \(s_*<t_1<t_2<T\) and two translates \(\psi_1,\psi_2\) of the same smooth nonnegative even bump of integral one, centered at \(t_1,t_2\) with supports in \((s_*,T)\). Put \(p=t_2\psi_1-t_1\psi_2\). Then \(\int p=t_2-t_1>0\) and \(\int t\,p(t)dt=0\). Choose a smooth compact spatial cutoff \(\zeta\) equal to one on a ball of radius greater than \(T-s_*\). Use a trial with
\[
 \widehat g_\lambda=-[1+\lambda p(t)\zeta(x)]^2dt^2+dx^2 .
\]
For all sufficiently small \(|\lambda|\), the causal portion of the observation cone after onset lies in the region \(\zeta=1\). In fact the coordinate speed is at most \(1+|\lambda|\|p\|_\infty\|\zeta\|_\infty\), and the fixed excess radius gives the claim. In this region \(\widehat g_\lambda\) is the Minkowski metric in the time \(\tau(t)=t+\lambda\int_{s_*}^t p(s)ds\), which agrees with \(t\) before onset. The conformally coupled field \(\chi\) there solves the free Minkowski equation in \((\tau,x)\). The worldline \(x=0\) is a timelike geodesic, because the lapse is spatially homogeneous near it and the metric has zero shift. Since the accumulated physical proper time since onset is \(\int_{s_*}^T At(1+\lambda p(t))dt\), the weighted zero moment of \(p\) leaves that clock reading exactly equal to the background value. Each lapse is positive at sufficiently small amplitudes, so \(X\) is the unique event on the central geodesic with this reading. Meanwhile the flat time at the event shifts by \(\lambda(t_2-t_1)\). The metric agrees with \(g_0\) near \(X\).

Choose a smooth real \(H\) that is zero for \(q\le T\) and has \(H'(q)>0\) immediately to the right of \(T\). The radial free wave
\[
 f(t,y)=\frac{H(t+|y|)-H(t-|y|)}{|y|},\qquad f(t,0)=2H'(t),
\]
is smooth through the axis. The extension follows by writing the quotient as \(\int_{-1}^1 H'(t+\theta |y|)d\theta\), or by evenness of the smooth radial profile. Away from the axis \(|y|f\) satisfies the one-dimensional wave equation, which gives \(P_0 f=0\) across the axis by smoothness. For \(t+|y|\le T\), the wave is zero. A positive smooth rank-one addition \(C=f\otimes f\) to one reference covariance preserves the centered quasifree Hadamard property and vanishes on \(\mathcal D^2\). For the finite trial the corresponding normalized Wick difference is
\[
  f(\tau(T),0)^2=4H'\!\left(T+\lambda\int_{s_*}^Tp\right)^2.
\]
Cauchy uniqueness on the local past corridor identifies this value from the unchanged data on the slice \(s_*\). It is positive for every sufficiently small \(\lambda>0\). It is flat at \(\lambda=0\) by smoothness of \(H\) and its vanishing on the left half-line. Thus a condition on the background cone suffices for all derivatives there. Finite responses can read the additional region reached by a changed causal cone.

## Replay

The standard-library replay checks the curvature coefficient of a lapse direction, the separated cross-slot response the shift of flat time and the equality of the accumulated physical proper time. Its finite counterexample uses algebraic samples of a radial wave with one-sided data. The smooth continuum construction in the proof supplies the full vanishing Taylor jet. Supply the pinned general-cone Wick README if the neighboring copy has changed.

`python3 ch39-radiation-lapse-wick.py wick.md`
