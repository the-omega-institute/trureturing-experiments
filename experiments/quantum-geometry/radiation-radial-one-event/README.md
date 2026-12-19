# Radial metric pulses recover both covariance windows from one event

On the spatially flat radiation background \(a_0(t)=At\), \(A>0\), compare two centered homogeneous isotropic quasifree Hadamard states of the massless minimally coupled scalar in the radial covariance reconstruction class. Their late free Wick profile is common for \(t\ge\eta_0>0\). Let \(F\) be their smooth even stationary profile difference, \(G\) their smooth pairing profile difference, and \(C(Y,Z)\) their conformally scaled free covariance difference. For \(Y=(s,y), Z=(s',z)\) and \(d=|y-z|>0\), this covariance is the sum of the averages of \(F,G\) on intervals of length \(d\) centered at \((s-s')/2\) and \((s+s')/2\). The common late Wick profile gives \(F(0)=0\) and \(G=0\) on \([\eta_0,\infty)\). [Angular covariance](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

Fix \(X=(T,0)\) and \(\eta_0<s_*<T\). Allow only prescribed compact conformal metric pulses \(a_\lambda=At(1+\lambda u)\), with \(u\in C_c^\infty((s_*,T)\times\mathbb R^3)\) spatially radial about the origin, and take \(\lambda\) small enough that \(a_\lambda>0\). The renormalized Wick-square difference at \(X\) vanishes for every such finite pulse if and only if
\[
 F|_{[-(T-s_*),\,T-s_*]}=0,\qquad
 G|_{[2s_*-T,\,T]}=0 .
 \tag{1}
\]
The first and second derivatives at \(\lambda=0\) of the Wick-square difference along each of these single directions give the same equivalence. A pairing readout comes from two radial shells in the same pulse, one at a chosen cone time and the other near the observation event. [Compact metric probes without the radial restriction](https://github.com/the-omega-institute/trureturing-experiments/blob/b1fd93518f5da0a23b67a363ee1b0eaa243aa8af/experiments/quantum-geometry/radiation-compact-metric-wick/README.md)

## Radial cone control and the lag profile

Put \(r=T-s\) on the past cone of \(X\), let \(v=T-t-|x|\) near the cone, and use \(u=vb\) with a smooth compact radial \(b\) supported in a collar away from onset and the vertex. For \(P_0=\partial_t^2-\Delta\), the conformal field potential is \(Q_\lambda=\lambda V/(1+\lambda u)\) with \(V=t^{-1}P_0(tu)\). Write \(V_\Gamma\) for its first derivative trace on the cone. In the variable \(s\),
\[
 V_\Gamma(s)=-\frac{2}{sr}\frac{d}{ds}\big[sr\,b(s,r)\big].
 \tag{2}
\]
Every smooth compact radial time trace \(V_\Gamma\) with \(\int_{s_*}^T sr V_\Gamma(s)\,ds=0\) is attainable. Its weighted primitive defines \(b(s,r)\) on the cone via (2). The primitive is compact in the open time interval. Extend it in the normal coordinate with a compact radial cutoff away from \(|x|=0\).

Use the normalized Wick difference \(a_0(T)^2\Delta\langle\phi^2(X)\rangle_{\rm ren}\), which equals the evolved conformal covariance at \((X,X)\). Let \(d\sigma=d\omega/(4\pi)\) be probability measure on the unit sphere. The retarded kernel at \(X\) has measure \(r\,ds\,d\sigma\) on the cone. Take \(sr V_\Gamma(s)\,ds\) to be the difference of two smooth probability shells, one approaching \(s\in(s_*,T)\) and one approaching \(T\) from below. Its cone measure \(rV_\Gamma\,ds\,d\sigma\) then converges to \(s^{-1}\) times uniform probability on \(\{(s,r\omega)\}\), minus \(T^{-1}\delta_X\). Each amplitude derivative uses a fixed smooth pulse before the shell limit.

The first derivative of the normalized Wick difference is twice the integral of \(C(X,Y)\) against that cone measure. By homogeneity and isotropy \(C(X,(s,r\omega))=r^{-1}\int_0^r F(q)dq\), since the pairing interval is \([s,T]\). At the vertex \(C(X,X)=0\). The first readings thus determine \(F\) on the lag window by differentiating \(r C(X,(T-r,r\omega))\), then using evenness and continuity.

## Pairing inverse from one radius at a time

With the lag window zero, \(C(X,Z)=0\) whenever \(Z\) is after onset and in the background causal past of \(X\). This follows from the bounds on both intervals in the free angular covariance. The second-order time-ordered terms with two insertions in the same covariance slot therefore vanish. The contribution with \(\partial_\lambda^2 Q_\lambda|_0=-2uV\) is zero because \(u\) has zero cone trace. The remaining normalized second derivative is twice the integral of \(C(Y,Z)\) against the product of the first cone measure with itself. In the shell limit all terms with a vertex factor vanish. The cone measures have bounded total variation throughout this limit, so continuity justifies the two-slot limit. It yields \(2s^{-2}\mathcal A(s)\), where
\[
 \mathcal A(s)=\int_{\mathbb S^2\times\mathbb S^2}
    C((s,r\omega),(s,r\omega'))\,d\sigma(\omega)d\sigma(\omega'),\qquad r=T-s.
 \tag{3}
\]
For general difference data, the first readings determine the lag profile needed to subtract the same-slot and stationary cross-slot contributions. In the same-slot terms the unchanged argument is \(X\), so all background covariances used there lie on the recovered lag window and the common late pairing range.

Define \(I(q)=\int_q^\infty G(p)\,dp\), finite at each \(q\) by its upper support. At equal times \(s\), two sphere points at distance \(d\) have pairing interval \([s-d/2,s+d/2]\). Its upper endpoint is above \(\eta_0\), so their pairing covariance is \(I(s-d/2)/d\) when \(d>0\). With \(\omega\) fixed and \(\omega'\) uniform, \(z=\omega\cdot\omega'\) is uniform on \([-1,1]\). Thus \(d=r\sqrt{2(1-z)}\) has density \(d/(2r^2)\) on \([0,2r]\), canceling the divisor \(d\) in the covariance. Equations (2)–(3) therefore yield
\[
 r^2\mathcal A(s)
 =\int_{2s-T}^{s} I(q)\,dq
 =\int_{2s-T}^{\infty} I(q)\,dq,\qquad
 G(2s-T)=\frac14\,\frac{d^2}{ds^2}\big[(T-s)^2\mathcal A(s)\big].
 \tag{4}
\]
The last equality uses \(I'=-G\). As \(s\) runs through \((s_*,T)\), this recovers the pairing window, including endpoints by continuity. Even though the extreme distance \(2r\) occurs on an angular set of measure zero, the two derivatives recover the pairing profile at that endpoint of the integration interval. This inversion uses no angular localization or directional data.

When both windows vanish, the compact metric argument gives zero evolved covariance at \((X,X)\) for every finite pulse of positive conformal factor, by retarded propagation through the truncated cone in each slot. Agreement for small finite pulses implies the derivative conditions by smooth variation.

## Replay

The standard-library replay checks the exact cone trace, the returned lag coefficient, the shell-pair averaging formula and its inversion for a nonzero pairing profile. Supply the pinned compact-metric and angular-covariance READMEs in that order if their neighboring copies differ from the cited revisions.

`python3 ch39-radiation-radial-one-event.py compact.md weyl.md`
