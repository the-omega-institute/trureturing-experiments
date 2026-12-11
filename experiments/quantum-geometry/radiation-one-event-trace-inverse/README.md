# Covariance reconstruction from the stress trace at one radiation event

Fix the flat radiation geometry \(a_0(t)=At\), with \(A>0\) and conformal time \(t>0\). Let \(X=(T,0)\) and \(\eta_0<s_*<T\). Compare two centered homogeneous isotropic quasifree Hadamard states in the radial covariance reconstruction class. Their incoming conformal covariance difference \(C\) is smooth, and their late free Wick profiles agree for \(t\ge\eta_0\). In the following formulas \(F\) and \(G\) denote the differences of the stationary lag and pairing profiles. For \(Y=(s,y)\), \(Z=(s',z)\) and \(R=|y-z|>0\), one has
\[
 C(Y,Z)=\frac1R\int_{(s-s'-R)/2}^{(s-s'+R)/2}F(q)\,dq
        +\frac1R\int_{(s+s'-R)/2}^{(s+s'+R)/2}G(q)\,dq .
 \tag{1}
\]
At \(R=0\) use the continuous limit. The profiles are smooth, \(F\) is even, \(F(0)=0\), and \(G(q)=0\) for \(q\ge\eta_0\). The scalar is massless and minimally coupled. Both states use the same local renormalization. [Radial covariance and sign conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

Use compact metric directions \(u,w\in C_c^\infty((s_*,T)\times\mathbb R^3)\), with prescribed \(a_{\lambda,\mu}=At(1+\lambda u+\mu w)>0\) at small amplitudes. Compare the two resulting renormalized stress traces at \(X\). The following three conditions are equivalent.

1. The traces agree for every sufficiently small finite compact conformal metric pulse.
2. The first and mixed second amplitude derivatives of the trace difference vanish for all compact directions.
3. \(F=0\) on \([-(T-s_*),T-s_*]\) and \(G=0\) on \([2s_*-T,T]\).

The windows coincide with those recovered by a Wick-square observation at the same event. The compact metric directions here prescribe the geometry. [One-event Wick-square reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/110c50157c3b7e6e597fe875743d1ed53d47c1d9/experiments/quantum-geometry/radiation-one-point-wick-inverse/README.md)

## Trace operator at the observation point

In a neighborhood of \(X\) the metric equals \(a_0^2\eta_{\mathrm M}\) for each fixed pulse. The trace difference of the two states is \(-\tfrac12\Box_{g_0}\) of their Wick-square difference. Indeed the difference of the two-point functions is a smooth bisolution, the common local stress terms cancel, and the massless scalar equation gives the trace identity directly by differentiation of the square. If \(J=C_Q(X',X')\) is the diagonal of the conformal covariance difference in the perturbed evolution, the physical square difference is \(J/a_0^2\) there. With \(P_0=\partial_t^2-\Delta\) this gives
\[
 \Delta\langle T^a{}_a\rangle(X')
  =\frac{1}{2a_0(t)^4}L_{X'}J(X'),\qquad
 L=P_0-\frac2t\,\partial_t+\frac2{t^2}.
 \tag{2}
\]
Here \(\Box_{g_0}=-a_0^{-2}(P_0+2t^{-1}\partial_t)\). The first and second variation formulas may be differentiated in the event coordinate because the covariance difference and its retarded evolutions are smooth. [Massless trace and homogeneous sign convention](https://github.com/the-omega-institute/trureturing-experiments/blob/66f05bcf7900d985eb0c9df8571d292d00e9f2a6/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md)

The conformal field obeys \((P_0-Q)\chi=0\), where
\[
 Q=\frac{\lambda V_u+\mu V_w}{1+\lambda u+\mu w},\qquad
 V_u=t^{-1}P_0(tu).
 \tag{3}
\]
In the retarded expansion the linear term in one slot is \(G_0 V_u\), where \(G_0(X',Y)=\delta(t-s-|x'-y|)/(4\pi|x'-y|)\) for \(t>s\). The full first diagonal variation uses both slots. The mixed variation has two terms with one insertion in each slot, two chronological orders in each same-slot term, and the linear contribution of \(Q_{\lambda\mu}|_0=-uV_w-wV_u\). These follow by differentiating the retarded equation in each slot at \(Q=0\). [Mixed retarded Cauchy variation](https://github.com/the-omega-institute/trureturing-experiments/blob/3eb0c174808cd12d560067d122edfdc9eabf237f/experiments/quantum-geometry/radiation-timelike-wick-variation/README.md)

## Compact directions with zero cone value

Let \(\Gamma\) be the open truncated past null cone of \(X\), parametrized by \((s,\omega)\) with \(s_*<s<T\), \(r=T-s\), \(y=r\omega\). Use the collar coordinate \(v=T-s-r\) with \(s,\omega\) fixed. Choose \(u=v^2 b\) with \(b\) smooth and compact in a collar away from the vertex. Then \(V_u|_\Gamma=0\), and its normal derivative is
\[
 j_u(s,\omega)=\partial_v V_u|_\Gamma
   =-\frac4{sr}\frac{d}{ds}\big[sr\,b|_\Gamma(s,\omega)\big].
 \tag{4}
\]
In \((s,v,\omega)\) the operator on \(u\) is
\[
 V_u=\left[\partial_s^2-2\partial_s\partial_v+\frac2s\partial_s+
          \left(\frac2r-\frac2s\right)\partial_v-r^{-2}\Delta_{\mathbb S^2}\right]u .
\]
Applying it to \(v^2b\) proves (4), with the total \(s\)-derivative following \(r=T-s\) on the cone.

Every smooth compact \(j\) on \(\Gamma\) with \(\int_{s_*}^T s(T-s)j(s,\omega)\,ds=0\) at each \(\omega\) is attainable. Define the trace of \(b\) by integrating \(-srj/4\) from \(s_*\) to \(s\) at fixed \(\omega\), then dividing by \(sr\). The moment condition makes this trace compact in the open interval. Extend it constantly along the normal near the cone and cut it off within a compact collar. Each probe used below has support bounded away from \(s=s_*\), \(s=T\), and \(r=0\).

## First trace derivative determines the lag profile

Write \(r_X=|x'-y|\), \(v_X=t-s-r_X\) and \(n_X=(x'-y)/r_X\) temporarily with \(X'=(t,x')\) varying. If \(B(X',Y)=C(X',Y)/(4\pi r_X)\), the coefficient of \(\delta'(v_X)\) in \(L_{X'}(B\delta(v_X))\) is
\[
 2(\partial_t+n_X\cdot\nabla_{x'}) B+(2/r_X-2/t)B
   =\frac{2}{4\pi r_X}(\partial_t+n_X\cdot\nabla_{x'}-1/t)C(X',Y).
 \tag{5}
\]
The \(\delta''(v_X)\) term vanishes because the covector \(dv_X\) is null. The other term is proportional to \(\delta(v_X)\). Formula (5) uses \(P_0 v_X=2/r_X\) and differentiates \(1/r_X\) as well as the covariance.

On \(\Gamma\) set \(c(r)=r^{-1}\int_0^r F(q)\,dq\). In (1) the pairing interval for \(C(X,Y)\) is \([s,T]\), where \(G=0\). At fixed \(Y\) the derivative \(\partial_t+n_X\cdot\nabla_{x'}\) follows the future null ray away from \(Y\). Along this ray the pairing average stays zero and the stationary interval remains \([0,r_X]\). Thus (5) on the cone equals \(2d(r)/(4\pi r)\), with \(d(r)=c'(r)-c(r)/T\).

For the probes (4), the \(\delta\) term makes no contribution. In the collar \(dY=r^2\,ds\,dv\,d\omega\) as a positive measure. The sign of the \(\delta'\) pairing is minus, and derivatives off the cone of any other coefficient multiply \(V_u|_\Gamma=0\). Including the two first variation slots and the trace factor from (2) yields
\[
 \delta\Delta\langle T^a{}_a\rangle_X[u]
   =-\frac{1}{2\pi a_0(T)^4}
      \int_\Gamma r\,d(r)\,j_u(s,\omega)\,ds\,d\omega .
 \tag{6}
\]
To sample \(d(r)/s\) at an arbitrary \(s\in(s_*,T)\), choose a time shell concentrated at \(s\), normalized to have integral one against \(sr\,ds\). Subtract another unit shell supported near \(T\) and multiply by a smooth angular test. Equation (4) realizes this \(j_u\). The compensation near the vertex tends to zero since \(F\) even and \(F(0)=0\) imply \(c(0)=c'(0)=0\), hence \(d(0)=0\). With vanishing data this gives \(d=0\) everywhere in the open lag interval. Solving \(c'-c/T=0\) with \(c(0)=0\) gives \(c=0\), so \(F=(rc)'=0\). Evenness and continuity give the whole closed lag window. Each derivative tests a fixed compact pulse before taking any limits of shells.

## Mixed trace derivative determines the pairing profile

Assume the lag window has been recovered as zero. For \(Z\) in the support of one of the potentials and causally preceding an event \(X'=(t,x')\) near \(X\), one has \(C(X',Z)=0\). To see the needed neighborhood, choose \(s_0>s_*\) smaller than all source times in the two fixed supports. If \(Z=(s',z)\) and \(R=|x'-z|\le t-s'\), the lag interval in (1) is contained in \([0,t-s']\subset[0,T-s_*]\) for \(t\) close enough to \(T\). The pairing interval starts at or above \(s'\ge s_0\). This argument applies to the last insertion in a causal chain with both insertions in the same covariance slot. Therefore the same-slot terms vanish identically in a neighborhood of \(X\), so all their \(L\) derivatives vanish there. It also applies to the linear response to the mixed potential of (3), whose support is in the union of the two fixed supports.

The remaining mixed variation of \(J(X')\) is
\[
 2\iint G_0(X',Y)G_0(X',Z)\,V_u(Y)V_w(Z)\,C(Y,Z)\,dY\,dZ .
\]
Apply \(L_{X'}\) to the two kernel factors. The pure \(\delta''\) terms in either factor vanish by nullness. Terms with an undifferentiated delta in either variable vanish when paired against the zero cone values from (4). The double normal term comes only from the \(P_0\) product rule. It has coefficient \(2(1-\omega\cdot\omega')/( (4\pi)^2 rr')\) before the factors \(2C(Y,Z)\) from the mixed Wick term. Here \(Y=(s,r\omega)\), \(Z=(s',r'\omega')\) and \(r'=T-s'\). Both \(\delta'\) pairings contribute a minus sign, so (2) gives
\[
 \delta^2\Delta\langle T^a{}_a\rangle_X[u,w]
  =\frac{1}{8\pi^2 a_0(T)^4}\iint_{\Gamma\times\Gamma}
   rr'(1-\omega\cdot\omega')\,C(Y,Z)j_u(s,\omega)j_w(s',\omega')\,
          ds\,ds'\,d\omega\,d\omega' .
 \tag{7}
\]
The two normal distributions act in separate source variables. No product of distributions on the same source cone is needed.

Take separately compensated shells in each time variable, and localize the angles by smooth tests. Since \(C(X,Z)=C(Y,X)=0\) when either vertex limit is taken along \(\Gamma\), every term with a compensating shell tends to zero. This convergence is uniform in the angles on the compact closed cone by smoothness of \(C\). The angular factor is bounded even along the compensators. The remaining limit is proportional to \((1-\omega\cdot\omega')C(Y,Z)/(ss')\). Thus zero mixed data force \(C(Y,Z)=0\) for all distinct directions. In particular take \(s'=s\) and \(\omega'=-\omega\). Then \(R=2(T-s)\), and (1) reduces to
\[
 2(T-s) C(Y,Z)=\int_{2s-T}^{T}G(q)\,dq .
\]
Differentiating the right-hand primitive and taking endpoints by continuity gives the whole pairing window.

## Both windows suffice for finite trace agreement

Fix a small finite pulse with support at times above \(s_0>s_*\). For all \(X'=(t,x')\) in a sufficiently small neighborhood of \(X\), the product of its closed past cone truncated at \(s_0\) lies in the free covariance zero region. Indeed for two points of times \(s,s'\ge s_0\) in that cone, \(R\le2t-s-s'\), so the lag arguments in (1) belong to \([-(t-s_0),t-s_0]\), and the pairing arguments belong to \([2s_0-t,t]\). Near \(X\) the lag interval lies within the recovered lag window and \(2s_0-t>2s_*-T\). Pairing arguments on the upper side of \(T\) are already known to vanish by the common late Wick profile.

Deform one covariance slot at a time with the common retarded operator \((I-G_0Q)^{-1}\). It preserves zero on the truncated observation cone as long as the other argument remains there. The retarded series on the finite cone converges in the uniform norm, using the spherical mean bound \(\|G_0 Q\|\) iterated with time kernel \(\|Q\|_\infty \tau\), so the \(n\)-th iterate has bound \(\|Q\|_\infty^n (t-s_0)^{2n}/(2n)!\). Both slots therefore give zero on the product of the truncated cone with itself. In particular the perturbed diagonal \(J\) vanishes on an open neighborhood of \(X\). Equation (2) gives finite trace agreement there. The neighborhood may depend on the support of the pulse. Finite trace agreement for all small directions gives the derivative agreement by smooth retarded variation. [One-event finite potential comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/110c50157c3b7e6e597fe875743d1ed53d47c1d9/experiments/quantum-geometry/radiation-one-point-wick-inverse/README.md)

## Replay

Run `python3 -B ch39-radiation-one-event-trace-inverse.py`. The replay checks the normal potential jet, the first and mixed distribution coefficients, compensated shell limits, and the observation-neighborhood margin. The optional input paths are the pinned covariance and one-event Wick READMEs, in that order.
