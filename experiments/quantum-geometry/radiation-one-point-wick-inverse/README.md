# Finite-window covariance reconstruction from one Wick observation event

Use the spatially flat exact radiation background \(a_0(t)=At\) on \(t\ge\eta_0\) for the massless minimally coupled scalar. Compare two centered homogeneous isotropic quasifree Hadamard states in the radial covariance reconstruction class, with the same late free Wick profile and incoming normalization. Let \(X=(T,0)\), with \(\eta_0<i<s_*<T\). On the finite slab use common prescribed spatially varying conformal metrics, obtained by solving
\[
 P_0 a=Qa,\qquad P_0=\partial_t^2-\Delta,
\]
with the incoming radiation data at \(i\). The real potential \(Q\) is smooth, compactly supported, and zero until \(s_*\). For sufficiently small amplitudes, the conformal factor remains positive, and \(\chi=a\phi\) satisfies \((P_0-Q)\chi=0\). The observation is the difference of normalized Wick expectations \(J=a^2\langle\phi^2\rangle_{\rm ren}\) at \(X\). Use of the same metric makes its local subtraction common. [Covariance assumptions and two observation windows](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

The following conditions are equivalent.

1. The observation at \(X\) is equal for all sufficiently small prescribed potentials in the above class.
2. The difference has vanishing first and mixed second amplitude derivatives for all smooth compact potential directions.
3. The stationary profile difference \(F\) vanishes on \([-(T-s_*),T-s_*]\), and the pairing profile difference \(G\) vanishes on \([2s_*-T,T]\).

Thus a single event with varied incident probes recovers the same covariance windows as all the local Weyl observations on the corresponding open cone. Both spatially localized and spatially extended probe profiles are allowed within the prescribed class. The measurement uses the Wick expectation in a prescribed conformal metric. [Covariance windows in local Weyl observations](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

## First derivative identifies the lag window

Write \(C(Y,Z)\) for the smooth real symmetric difference of incoming free conformal two-point functions propagated on the background. With \(Y=(s,y)\), \(Z=(u,z)\), \(R=|y-z|\), it is the sum of normalized averages of \(F\) and \(G\) over the intervals centered at \((s-u)/2\) and \((s+u)/2\), each of length \(R\). At \(R=0\) use the continuous extension. The stationary profile is even. The pairing profile is the free Wick difference and therefore vanishes for arguments \(q\ge\eta_0\).

Let \(\Gamma\) be the part of the past null cone of \(X\) with \(s_*<s<T\). By the first retarded Cauchy variation in the two slots,
\[
 \delta J_X[V]=2\int G_0(X,Y)V(Y)C(X,Y)\,dY,
 \qquad
 G_0(X,Y)=\frac{\delta(T-s-|y|)}{4\pi|y|}.
\]
As a measure on \(\Gamma\), \(G_0(X,\cdot)dY\) is \((T-s)\,ds\,d\omega/(4\pi)\). The restrictions of the compact spacetime directions include all smooth compact functions on this portion of the cone. This follows by extending each smooth test a short distance in the normal variable, cutting off inside \(s_*<s<T\), and using a finite partition of unity on the compact support. Thus the first data identify \(C(X,Y)\) on \(\Gamma\). The two intervals for \((X,Y)\) on the null relation are \([0,T-s]\) and \([s,T]\). The latter sees only zero \(G\), so
\[
 (T-s)C(X,Y)=\int_0^{T-s} F(q)\,dq.
\]
Vary \(s\), differentiate the primitive, and use evenness and continuity. This proves the first part of condition 3 when the first data vanish.

## Mixed second derivative identifies the sum window

With the lag window already zero, \(C(X,Z)=0\) for every \(Z\in J^-(X)\) with \(s(Z)\ge s_*\). This follows from the same two averages. If \(|z|\le T-s(Z)\), the lag interval is contained in \([0,T-s_*]\), and the sum interval lies above \(s_*\). Therefore both terms in the mixed derivative that put two potential insertions in the same slot vanish. The chain in each such term ends at a point causally preceding \(X\) after onset. The two cross-slot terms yield
\[
 \delta^2 J_X[V,W]=
 2\iint G_0(X,Y)G_0(X,Z)V(Y)W(Z)C(Y,Z)\,dY\,dZ.
\]
Here the factor two uses symmetry of \(C\). Every integral acts on a smooth covariance difference. Iteration of the zero-incoming retarded equation justifies the variations and pointwise diagonal by ordinary smooth Cauchy evolution. The product of cone measures is taken in two separate variables. Independent tests \(V,W\) on \(\Gamma\), positive cone density and continuity identify \(C(Y,Z)\) on \(\Gamma\times\Gamma\). [Chronological second-order Cauchy variation](https://github.com/the-omega-institute/trureturing-experiments/blob/3eb0c174808cd12d560067d122edfdc9eabf237f/experiments/quantum-geometry/radiation-timelike-wick-variation/README.md)

For equal-time antipodes \(Y=(s,(T-s)\omega)\), \(Z=(s,-(T-s)\omega)\), the lag window is already zero, and \(2(T-s)C(Y,Z)=\int_{2s-T}^TG(q)\,dq\). Differentiate in \(s\) to recover \(G(2s-T)\). The open interval \(s_*<s<T\) fills the open sum window, and continuity gives its endpoints. The reconstruction also works with nonzero first-order data. The recovered \(F\) suffices to evaluate all same-slot contributions and subtract them. For the remaining bilinear response one then subtracts the recovered lag contributions before differentiating the sum primitive.

## Sufficiency for finite trial potentials

If both windows vanish, the free smooth difference \(C(Y,Z)\) vanishes for all pairs of events in the closed observation cone \(J^-(X)\cap\{s_*\le s\le T\}\). Indeed \(R\le 2T-s-u\) there, so the lag interval lies in \([-(T-s_*),T-s_*]\) and the sum interval in \([2s_*-T,T]\). For a fixed smooth \(Q\), first deform the free covariance in one slot. In that slot the perturbed solution obeys
\[
 C_Q^{(1)}=C+G_0 Q C_Q^{(1)}
\]
with zero-incoming change. For every second argument in the cone, the right-hand inputs in the iteration stay in the first-slot cone, because \(Q=0\) before onset and the propagator is retarded. The free profile is zero there. The retarded series converges in the uniform norm on the cone, by the bound of the sine wave kernel as a positive spherical mean integrated in time. For example each iteration is bounded by \(\|Q\|_\infty\) times convolution with the causal time kernel \(\tau\), whose \(n\)-fold integral on a length-\(L\) slab is \(L^{2n}/(2n)!\). Thus \(C_Q^{(1)}\) vanishes on the product cone. The same argument in the other slot gives the full perturbed difference zero there, in particular at \(X\). Since \(\operatorname{supp}Q\) is compact and the time slab is finite, the retarded equation for \(a\) has bounded perturbation with that same estimate. For small amplitudes \(a>0\) on the slab and the conformal observables are defined. This proves condition 1. Smooth differentiation gives condition 2 from condition 1.

## Replay

Run `python3 -B ch39-radiation-one-point-wick-inverse.py`. The companion checks the first-order cone measure, the antipodal primitive and the full causal range of the intervals in exact finite fixtures. It consumes the pinned covariance reconstruction, local Weyl and chronological mixed response READMEs.
