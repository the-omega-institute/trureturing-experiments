# Null-infinity asymptotics of the linear radiation Wick response

Use the incoming conformal vacuum of the massless minimally coupled scalar on the prescribed spatially flat radiation geometry \(g_0=(At)^2\eta_{\rm M}\). Write \(V\) for a real smooth compact conformal potential variation, supported in \(t>0\). Let \(F\) be the first variation of the normalized Wick square \(a^2\langle\phi^2\rangle_{\rm ren}\). We use the retarded vacuum response of the spatial conformal pulse. Its local contact term vanishes at sufficiently large radius outside the spatial support. [Spatial retarded Wick response](https://github.com/the-omega-institute/trureturing-experiments/blob/e652d76e7ae783eb45db4a7e7ca7ca4c3b5db351/experiments/quantum-geometry/radiation-spatial-conformal-wick/README.md)

Put \(P=\partial_t^2-\Delta\) and \({\cal D}=C_c^\infty(\mathbb R^{1+3})\). At future null infinity, with \(v=t-r\), \(\omega=x/r\), the first nonzero coefficient of \(F(r+v,r\omega)\) occurs at \(r^{-m-2}\) exactly when \(V\in P^m{\cal D}\setminus P^{m+1}{\cal D}\). Every nonzero source has finite \(m\). For a compact conformal metric perturbation the possible leading exponents are \(2,4,5,\ldots\). These are exponents for the normalized Wick response in conformal coordinates.

## Exact far-field formula

Write \(c_\hbar=\hbar/(32\pi^3)\). The off-vertex kernel is \(-4c_\hbar\mathbf1_{\tau>0}\delta'(|y|^2-\tau^2)\), with prime denoting the derivative in the scalar argument. For \(x\) outside the source's spatial support, set \(\rho=|x-y|>0\). Integrating the unprimed delta in \(\tau\) gives \(V(t-\rho,y)/(2\rho)\). Differentiating with respect to \(\rho^2\) gives the primed integral. Hence
\[
 F(t,x)=c_\hbar\int_{\mathbb R^3}
 \left[\frac{\partial_t V(t-\rho,y)}{\rho^2}
       +\frac{V(t-\rho,y)}{\rho^3}\right]dy . \tag{1}
\]
At \(X=(r+v,r\omega)\), both \(\rho/r\) and \(r-\rho\) extend smoothly in \(1/r\) near zero, uniformly for compact spatial source support. Indeed
\[
 \rho/r=\sqrt{1-2r^{-1}\omega\cdot y+r^{-2}|y|^2},\qquad
 r-\rho=\frac{2\omega\cdot y-r^{-1}|y|^2}{1+\rho/r}.
\]
Taylor expansion of (1), including derivatives in \(v,\omega\) and \(1/r\), gives a complete expansion starting at \(r^{-2}\). It is uniform for \(v\) in compact sets. The coefficient of \(r^{-2}\) is \(c_\hbar\partial_v{\cal T}V\), where
\[
 {\cal T}V(v,\omega)=\int_{\mathbb R^3}V(v+\omega\cdot y,y)\,dy .
\]
This profile has compact support in \(v\) at each \(\omega\).

## The kernel of the leading coefficient

Use the full Fourier transform \(\widehat V(\tau,k)=\int e^{-i(\tau t+k\cdot y)}V(t,y)\,dt\,dy\). Fourier transformation in \(v\) yields \(\widehat{{\cal T}V}(\tau,\omega)=\widehat V(\tau,-\tau\omega)\). Thus \({\cal T}V=0\) exactly when the full Fourier transform vanishes on both real null sheets. The same condition follows from \(\partial_v{\cal T}V=0\) by compact temporal support.

If \(V=P h\) with \(h\in{\cal D}\), the Fourier symbol vanishes there. Conversely let \(h\) be the retarded solution of \(P h=V\), with zero data before the source. For every nonzero spatial frequency \(k\) its spatial Fourier transform at late times satisfies
\[
 \widehat h(t,k)=\int_{\mathbb R}
 \frac{\sin(|k|(t-s))}{|k|}\widehat V_x(s,k)\,ds .
\]
The coefficients of the two exponentials are proportional to \(\widehat V(\pm |k|,k)\). Both therefore vanish, and at \(k=0\) continuity gives the same conclusion. The smooth retarded solution vanishes after the source. Finite propagation gives a common compact spatial bound until that time and shows \(h\in{\cal D}\). It also gives \(h=0\) before the source starts, so the argument applies without leaving the positive-time test space. [Finite propagation for the wave equation](https://arxiv.org/pdf/0806.1036#page=91)

## Higher coefficients and the missing metric exponent

Outside the spatial source support the first-order response for \(P h\) is \(P\) applied to the response for \(h\). The translation-invariant retarded kernel commutes with \(P\), and the additional local term and its derivatives vanish there. In the \((v,r,\omega)\) coordinates,
\[
 P=2\partial_r\partial_v+\frac2r\partial_v-\partial_r^2
      -\frac2r\partial_r-\frac1{r^2}\Delta_{\mathbb S^2},
\]
where \(\partial_r\) fixes \(v\). Acting on \(r^{-d}B(v,\omega)\), its coefficient at \(r^{-d-1}\) is \(-2(d-1)\partial_v B\). Therefore if \(V=P^m h\), the coefficient at \(r^{-m-2}\) is
\[
 c_\hbar(-2)^m m!\,\partial_v^{m+1}{\cal T}h(v,\omega). \tag{2}
\]
It vanishes identically exactly when \(h\in P{\cal D}\), since the null profile is compactly supported in \(v\). Starting with \(m=0\) proves the claimed characterization at all orders. For an infinitely divisible source, fix real \(k\ne0\). Its Fourier transform as a function of complex \(\tau\) is entire and has a zero of every order at \(\tau=|k|\), by division by all powers of \(|k|^2-\tau^2\). It therefore vanishes identically. Continuity at \(k=0\) and Fourier uniqueness give \(V=0\).

For a genuine compact conformal metric pulse \(a_\lambda=At(1+\lambda u)\) with \(u\in{\cal D}\) supported in \(t>0\), one has \(tV=P(tu)\). If \(V=P h\) for a compact \(h\), the commutator \(P(th)=tPh+2\partial_t h\) implies \(2\partial_t h=P(th-tu)\). Thus \(\widehat h\) vanishes on the nonzero real null sheets. It follows that \(V\in P^2{\cal D}\), ruling out \(m=1\). To realize \(m=0\), take \(u=b(t)c(x)\) with nonzero nonnegative smooth compact factors. Since \(V=Pu+2\partial_tu/t\), its spacetime integral is \(2\int b(t)t^{-2}dt\int c(x)dx>0\). The whole null profile cannot vanish.

For any \(m\ge2\), choose a nonnegative nonzero smooth compact \(h\) with positive-time support and set
\[
 t u=P^{m-1}(th)-2m P^{m-2}\partial_t h.
\]
This is smooth and compact after division by \(t\) because the support stays away from zero. The commutator gives \(P(tu)=tP^m h\), hence \(V=P^m h\). The positive spacetime integral of \(h\) gives \({\cal T}h\ne0\). This realizes exactly \(m\) in (2). Finally \(V=0\) for a compact pulse forces \(tu=0\) by the homogeneous wave equation and zero incoming data. Thus a nonzero compact conformal pulse always has a detectable coefficient at some finite order of this expansion.

## Replay

Run `python3 -B ch39-radiation-wick-null-infinity.py`. The Python companion checks the wave recursion and the metric realization against low-degree polynomials. It also compares the far-field integral to its null transform for a spatially localized smoothness fixture, including a source in the image of \(P\). Supply the pinned spatial Wick response README path when the adjacent copy has changed.
