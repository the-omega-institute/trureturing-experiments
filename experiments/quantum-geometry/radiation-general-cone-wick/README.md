# One Wick detector recovers general Hadamard covariance in a radiation cone

Use the spatially flat radiation background \(a_0(t)=At\), \(A>0\), and a massless minimally coupled scalar. Take any two centered quasifree Hadamard states of this field on the background. The difference \(C(Y,Z)\) of their symmetric covariances in the conformal field \(\chi=a_0\phi\) is a smooth symmetric bisolution of \(P_0=\partial_t^2-\Delta\). No spatial symmetries or spectral hypotheses enter. Fix an onset \(s_*>0\), an observation event \(X=(T,0)\) with \(T>s_*\), and define
\[
 \mathcal D=\{(s,y):s_*<s\le T,\quad |y|\le T-s\},\qquad
 \Gamma=\{(s,(T-s)\omega):s_*<s<T,\quad\omega\in\mathbb S^2\}.
\]
On a prescribed compact conformal metric \(a=At(1+\lambda u+\mu w)>0\), with real directions in \(C_c^\infty((s_*,T)\times\mathbb R^3)\), transport both states from a common early slice before the pulse. Read the normalized difference \(J_{\lambda,\mu}=a_0(T)^2\Delta\langle\phi^2(X)\rangle_{\rm ren}\). Common local subtractions cancel. Write \(J_0=C(X,X)\). The constant normalization uses the same metric at \(X\) for every pulse. [Compact conformal directions](https://github.com/the-omega-institute/trureturing-experiments/blob/b1fd93518f5da0a23b67a363ee1b0eaa243aa8af/experiments/quantum-geometry/radiation-compact-metric-wick/README.md)

The zeroth, first and mixed second data determine \(C\) throughout \(\mathcal D\times\mathcal D\). Equal finite readouts for every sufficiently small compact conformal pulse are equivalent to \(C=0\) on that product and to equality of the Weyl expectations smeared in its open interior. If only the first and mixed second data are available, the exact ambiguity on this product is \(k\,s\,s'\), where \(s,s'\) are the conformal times in the two slots and \(k\) is a real constant. This ambiguity is attained by adding a smooth positive covariance in one state.

## The invisible term of the derivative data

The conformal field \(\chi=a\phi\) on the perturbed metric satisfies \((P_0-Q)\chi=0\) with \(Q=P_0a/a\). Incoming data of the free solution \(t\) evolve to \(a/A\), since \((P_0-Q)a=0\) and \(a/A=t\) before the pulse. Thus the kernel \(k\,s\,s'\) evolves to \(k\,a(Y)a(Z)/A^2\). Its normalized measurement at \(X\) is always \(kT^2\), so every positive-order amplitude derivative vanishes. Equivalently the corresponding physical covariance is the constant kernel \(k/A^2\) on every trial, since a constant scalar field solves the minimally coupled massless wave equation for each metric.

For the difference \(C\) under study put \(k=J_0/T^2\) and \(\widetilde C(Y,Z)=C(Y,Z)-k\,s\,s'\). This is a smooth symmetric free bisolution with \(\widetilde C(X,X)=0\), and its first and second data equal those of \(C\). Even if \(J_0\) is omitted, this subtraction is valid in the proof of uniqueness modulo the displayed kernel. For \(k>0\), start with any centered quasifree Hadamard state and add the smooth positive rank-one covariance \(k\,s\,s'\) in the conformal field. This preserves positivity of the covariance with the common commutator, and its smoothness preserves the Hadamard singularity. Interchange the pair to realize negative \(k\).

## From first and mixed second readings to the cone product

On a collar of \(\Gamma\), put \(r=|y|\) and \(v=T-s-r\). Use the directions \(u=v b\) and \(w=v d\) with smooth compact collars away from the vertex and onset. The first potential \(V_u=s^{-1}P_0(su)\) has trace
\[
 V_u(s,\omega)=-\frac{2}{s(T-s)}\,\frac{d}{ds}\big[s(T-s)b(s,(T-s)\omega)\big].
\]
All smooth compact traces with \(\int_{s_*}^T s(T-s)V_u(s,\omega)ds=0\) at each angle arise from the compact weighted primitive and transverse extension. The retarded cone measure is \((T-s)ds\,d\omega/(4\pi)\). Choose the weighted trace as the difference of smooth unit shells approaching a target \(Y=(s,(T-s)\omega)\) and the vertex, with a common angular bump of unit spherical average concentrated about \(\omega\). Then \(V_u\) times the cone measure converges to \(s^{-1}\delta_Y-T^{-1}\delta_X\). The measures have uniformly bounded total variation since the times are bounded below by \(s_*>0\). Each pulse is smooth and compact before the localization limit.

The first normalized Wick derivative is \(2\int_\Gamma V_u(Y)\widetilde C(X,Y)\,d\mu_X(Y)\), where \(d\mu_X\) is the retarded cone measure. In the limit it yields \(2\widetilde C(X,Y)/s\). Thus equality of the first data forces \(\widetilde C(X,\cdot)=0\) on \(\Gamma\). The characteristic uniqueness argument below gives the same vanishing on all \(\mathcal D\).

If the first derivative data agree, the mixed second derivative terms with both insertions in one slot are zero for \(\widetilde C\), since the final free argument in that slot lies in \(\mathcal D\) and the other argument stays at \(X\). The additional term induced by \(Q_{\lambda\mu}|_0=-uV_w-wV_u\) has zero cone trace. The mixed derivative for \(\widetilde C\) then reduces to
\[
 2\iint_{\Gamma\times\Gamma}
    V_u(Y)V_w(Z)\widetilde C(Y,Z)\,d\mu_X(Y)d\mu_X(Z).
\]
Use the two compensated localizations independently. Each term with a vertex factor vanishes by the first-data conclusion. The product limit is \(2\widetilde C(Y,Z)/(ss')\), so equality of the mixed data gives \(\widetilde C=0\) on \(\Gamma\times\Gamma\). Hold one slot on \(\Gamma\) and use characteristic uniqueness in the other, then hold the interior slot fixed and apply uniqueness in the first. This yields \(\widetilde C=0\) on \(\mathcal D\times\mathcal D\). Linearity of the covariance evolution and of the response data in the kernel gives uniqueness from equality of readings, hence determination. The zero-pulse reading fixes \(k\).

## Characteristic uniqueness on the truncated cone

Let a free smooth solution \(f\) vanish on \(\Gamma\), and use backwards time \(\tau=T-t\). For \(0<\tau<T-s_*\), define \(E(\tau)=\tfrac12\int_{|y|\le\tau}[(\partial_\tau f)^2+|\nabla_y f|^2]dy\). Differentiating the moving integral and using the free equation gives
\[
 E'(\tau)=\tfrac12\int_{|y|=\tau}
    [(\partial_\tau f+\partial_r f)^2+|\nabla_{\rm tan} f|^2]\,dS.
\]
Here \(\partial_\tau+\partial_r\) and the spatial tangential derivatives differentiate the trace along the cone. The boundary integral is zero because that trace vanishes. Smoothness at the vertex gives \(E(\tau)\to0\) as \(\tau\to0\). The derivatives then vanish in the interior, and the zero trace fixes the remaining constant. The argument applies to the smooth difference and does not require an existence result for prescribed characteristic data. [Bär and Tagne Wafo on characteristic uniqueness](https://arxiv.org/abs/1408.4995)

Conversely, if \(C=k\,s\,s'\) on \(\mathcal D\times\mathcal D\), retarded propagation on the cone shows that the finite readouts all equal \(kT^2\): the difference after subtracting this kernel starts at zero throughout the product of truncated cones that enter the retarded integrals. More explicitly, the compact pulse begins strictly later than \(s_*\), and the finite retarded series in each slot reads only \(\mathcal D\) for observation at \(X\). Each iterate is bounded by the spherical mean time convolution on the finite prefix, giving the bound \(\|Q\|_\infty^n(T-s_*)^{2n}/(2n)!\). Zero unperturbed kernel there gives zero deformed kernel at \((X,X)\). For \(k=0\) this proves the finite-pulse equivalence. Equality on the local Weyl algebra of the open cone follows from the common commutator and the zero smooth covariance difference. Conversely equal Weyl expectations determine the real symmetric covariance on test functions by real polarization, and smoothness supplies its value on the cone boundary and vertex.

## Replay

The standard-library replay checks the compensated constant-mode subtraction and the cone energy identity on free polynomial fixtures with angular dependence. Supply the pinned compact metric README if the neighboring copy has changed.

`python3 ch39-radiation-general-cone-wick.py compact.md`
