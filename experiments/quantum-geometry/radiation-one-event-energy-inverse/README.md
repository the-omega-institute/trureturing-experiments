# Reconstructing radiation covariances from energy density at one event

Consider the spatially flat radiation background \(a_0(t)=At\), \(A>0\), with a massless minimally coupled scalar. Compare two centered homogeneous isotropic quasifree Hadamard states with the radial moment assumptions of the finite covariance reconstruction and a common late Wick profile for \(t\ge\eta_0>0\). Write \(C(Y,Z)\) for their smooth real conformal covariance difference. Its stationary profile \(F\) is even, with \(F(0)=0\), and its pairing profile \(G\) vanishes for time arguments at least \(\eta_0\). The two-point difference is the sum of the averages of \(F,G\) over intervals of length \(R=|y-z|\) centered at \((s-s')/2\) and \((s+s')/2\) for \(Y=(s,y)\), \(Z=(s',z)\). The formula extends continuously at \(R=0\). [Angular covariance and the two observation windows](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

Fix a single observation event \(X=(T,0)\) and onset \(s_*\) with \(\eta_0<s_*<T\). The two states give equal comoving renormalized energy density at \(X\) for every sufficiently small prescribed compact conformal metric pulse if and only if
\[
 F|_{[-(T-s_*),T-s_*]}=0,\qquad G|_{[2s_*-T,T]}=0.
\]
Vanishing of the first and mixed second amplitude derivatives for all such directions is equivalent to the same condition. The energy refers to the background comoving observer because the pulse is supported away from \(X\). [Compact one-event Wick probes](https://github.com/the-omega-institute/trureturing-experiments/blob/b1fd93518f5da0a23b67a363ee1b0eaa243aa8af/experiments/quantum-geometry/radiation-compact-metric-wick/README.md)

## Energy and the potential traces

Use the prescribed metrics \(a_{\lambda,\mu}=At(1+\lambda u+\mu w)\) with real \(u,w\in C_c^\infty((s_*,T)\times\mathbb R^3)\). The conformal field \(\chi=a_{\lambda,\mu}\phi\) obeys \((P_0-Q)\chi=0\), where \(P_0=\partial_t^2-\Delta\) and \(Q=(\lambda V_u+\mu V_w)/(1+\lambda u+\mu w)\), \(V_u=t^{-1}P_0(tu)\). Let \(C_Q\) denote the evolved conformal two-point difference. At \(X\) the physical metric and point-splitting geometry are common. The comoving energy difference is
\[
 \Delta\rho(X)=\frac1{2a_0(T)^4}
 \left[\big(\partial_t-t^{-1}\big)\big(\partial_{t'}-(t')^{-1}\big)
       +\nabla_x\cdot\nabla_{x'}\right]C_Q(X_1,X_2)
 \bigg|_{X_1=X_2=X}.
 \tag{1}
\]
This follows by applying the classical minimal stress energy \(\frac12[(n\phi)^2+|\nabla_{\rm spatial}\phi|^2]\) to the smooth two-point difference, with \(n=a_0^{-1}\partial_t\) and \(\phi=a_0^{-1}\chi\). The common local counterterms cancel. [Conformal energy normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

Use the truncated past cone \(\Gamma\) of \(X\), parametrized by \(s_*<s<T\), \(r=T-s\), \(y=r\omega\). In a collar of this cone put \(v=T-s-|y|\). Choose \(u=v^2 b\), supported away from the vertex and onset. The potential vanishes on \(\Gamma\) and has normal jet
\[
 j_u(s,\omega)=\partial_v V_u|_{\Gamma}
 =-\frac4{sr}\frac{d}{ds}\big[sr\, b(s,r,\omega)|_{r=T-s}\big].
 \tag{2}
\]
Indeed in collar coordinates the \(P_0+2s^{-1}\partial_s\) operator has terms \(-2\partial_s\partial_v+(2/r-2/s)\partial_v\) with exactly one normal derivative, with \(\partial_s\) taken at fixed \(v\). Applying them to \(v^2b\) gives (2). The terms with zero normal derivatives do not contribute to the first normal jet. Thus every smooth compact \(j\) with \(\int_{s_*}^T sr j(s,\omega)\,ds=0\) at each \(\omega\) is attainable. Integrate \(-srj/4\) from \(s_*\) at fixed angle, divide by \(sr\), and extend the resulting compact trace in a smooth collar with a cutoff.

## First derivative recovers the lag window

The first covariance variation is the sum of the two terms obtained by applying \(G_0V_u\) in one slot, with \(G_0(X,Y)=\delta(v)/(4\pi r)\). After applying (1), symmetry gives two identical terms at coincidence. For the differentiated Green factor, a derivative in observation time yields the normal factor \(+1\), and a spatial derivative yields \(-n\) with \(n=(x-y)/|x-y|\). Derivatives of the amplitude and the subtraction by \(1/T\) in the Green slot multiply \(\delta(v)\), which vanishes against \(V_u|_\Gamma=0\). Therefore the coefficient of \(\delta'(v)\), including the factor from (1) and the two slots, is
\[
 \frac{1}{4\pi a_0(T)^4r}
 \big(\partial_t-n\cdot\nabla_x-T^{-1}\big)C(X,Y) .
\]
The derivatives act on the observation argument of the free covariance, with \(Y\) fixed. Set \(c(r)=r^{-1}\int_0^r F(q)dq\). The pairing average is zero in a neighborhood of each \((X,Y)\) here, since its lower endpoint on the cone is \(s>\eta_0\). Along the cone \(C(X,Y)=c(r)\), and differentiating the endpoints before setting \(t-s=r\) gives \(\partial_t C=F(r)/(2r)\), \(\partial_r C=F(r)/(2r)-c(r)/r\). These formulas use \(F(0)=0\). Since \(n\cdot\nabla_x=\partial_r\) for the radial covariance, the indicated coefficient uses \(c(r)(1/r-1/T)\).

In collar coordinates the measure is \(r^2\,ds\,dv\,d\omega\). The derivative delta and (2) give
\[
 \delta\Delta\rho_X[u]=-\frac1{4\pi a_0(T)^4}
   \int_\Gamma r\,c(r)(1/r-1/T)\,j_u(s,\omega)\,ds\,d\omega .
 \tag{3}
\]
For each probe keep its support fixed when taking the amplitude derivative. To recover the value at a chosen cone time, take a shell normalized to mass one against \(sr\,ds\) and subtract a shell with the same mass concentrating near the vertex. Multiply by a smooth angular test of mass one. The two shells give in the limit the difference of the sampled values of \(c(r)/(Tr)\). Evenness and \(F(0)=0\) give \(c(r)=O(r^2)\), so the compensating value tends to zero. Thus vanishing first data give \(c=0\), and \((rc)'=F\) with evenness gives the entire lag window.

## Mixed derivative recovers the pairing window

Assume that the lag window vanishes. In a product neighborhood of the two observation slots, the contributions with both insertions in one slot vanish. To justify the neighborhood, fix the two supports and take \(s_0>s_*\) below their earliest time. If the causal chain in the first slot ends at source \(Z=(s',z)\) with \(|x_1-z|\le t_1-s'\), then \(|x_2-z|\le t_1-s'+|x_2-x_1|\). The lag interval of \(C(Z,X_2)\) thus lies within the recovered window for both observation arguments sufficiently close to \(X\), by the strict margin \(s_0-s_*\). Its pairing interval lies above \(\eta_0\) by the same bound. This applies with the slots interchanged and also to the linear contribution of the mixed potential \(-uV_w-wV_u\).

The two remaining terms put one insertion in each slot. Terms from (1) with an undifferentiated Green factor at coincidence vanish by the zero cone values of both potentials. The double derivative delta coefficient contains the Euclidean sum \(1+n_Y\cdot n_Z=1+\omega\cdot\omega'\) from (1). The two delta derivatives each supply a minus sign in pairing, so
\[
 \delta^2\Delta\rho_X[u,w]=\frac1{16\pi^2 a_0(T)^4}
 \iint_{\Gamma^2}rr'(1+\omega\cdot\omega')\,C(Y,Z)\,j_u(s,\omega)j_w(s',\omega')\,
 ds\,d\omega\,ds'\,d\omega' .
 \tag{4}
\]
The delta distributions act in separate source variables. Choose two compensated shells independently, now localizing both angles as well. Every vertex term tends to zero because \(C(X,Z)=C(Y,X)=0\) on the cone after the lag reconstruction, and \(1+\omega\cdot\omega'\) is bounded. The remaining term samples \((1+\omega\cdot\omega')C(Y,Z)/(ss')\). It determines \(C\) at all nonopposite directions, and its continuity supplies the antipodal value. For equal-time antipodes this gives the pairing primitive \(\int_{2s-T}^T G(q)dq\) by multiplication by \(2(T-s)\). Differentiating in \(s\) gives the sum profile throughout the window.

## Finite pulses

If both windows vanish, the free covariance vanishes on the product of the truncated causal pasts of all observation points in a neighborhood of \(X\), using the fixed pulse's strictly later onset \(s_0>s_*\). For two such points in those causal pasts, the separation is at most \(2T-s-s'\) plus a quantity tending to zero with the observation neighborhood. The lag and the lower pairing bounds therefore remain inside the recovered windows for small enough neighborhoods. Pairing arguments above \(T\) have the common late profile. The finite retarded expansion in each slot only reads those free arguments because \(Q=0\) before \(s_0\). Its uniform convergence on the finite cone follows from the iterated spherical mean bound \(\|Q\|_\infty^n (T+\delta-s_0)^{2n}/(2n)!\) on a sufficiently small neighborhood of time width \(\delta\). Hence the full \(C_Q\) vanishes on an open product neighborhood of \((X,X)\), which supplies the derivatives in (1). Equality for finite pulses implies equality of the amplitude derivatives by smooth Cauchy variation. [Finite retarded two-slot comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/110c50157c3b7e6e597fe875743d1ed53d47c1d9/experiments/quantum-geometry/radiation-one-point-wick-inverse/README.md)

## Replay

The companion checks the rational cone coefficients, the compensated vertex limit and the recovery of the antipodes. Supply the pinned compact Wick, one-event Wick, and causal Weyl READMEs in that order if the neighboring copies have changed.

`python3 ch39-radiation-one-event-energy-inverse.py compact.md point.md weyl.md`
