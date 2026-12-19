# Critical-arrival support and longitudinal uncertainty in four-standing radiation

On the two positive-cubic ray orientations, every compact cubic-scale limit of the four-standing quantum endpoint kernel orthogonal to the outer wells is supported on the leading trajectories that reach infinity exactly at the critical reading. On their eventual outward branches the normalized remaining flight time and energy are local canonical coordinates. A longitudinal concentration strip in these coordinates has a quantitative quantum width bound, also after the actual finite-order transverse normal form.

Use the actual four-standing Weyl family \(A(t)\) in the increasing analytic drift clock, with first critical reading \(c\). At a strictly precritical source \(t=c-h\) let \(K_h\) be the orthogonal projection onto the kernel of its coisometric forward endpoint, and let \(P_h^{\rm out}\le K_h\) be the projection onto the two moving-well ranges. Strict unitary propagation transports these projections. Write \(R_h=K_h-P_h^{\rm out}\). In a fixed ray chart use \(X=h^{2/3}x,\ P=h^{1/3}\eta,\ Q=h^{1/3}U\), with longitudinal Weyl parameter \(h\) and transverse parameter \(h^{2/3}\). The corresponding leading scalar Hamiltonian at fixed transverse action \(j=B(Q)\) is
\[
 H_*(X,P,j)=CX^3-a X^2P^2-j X^2,\qquad a>0,\quad j\ge0.
\]
The symplectic axes and actual coefficients are those of the pinned cubic-scale proof. The cubic-scale regular, zero-line, outward and transverse-normal-form sources are pinned to SHA-256 \(\mathtt{9fa93e89570c1e217894659e5c70834c2febc60d97468981fe85aded55aedd19}\), \(\mathtt{f628f2a2e91cb3dda52af8cfa60996d8b17a2a9669f0e08f43254d3087abdd8d}\), \(\mathtt{ccb21a6ac06a4461fcbcb2d7dbc68882961c186bf2e1590350855282be79ee4a}\), and \(\mathtt{1748519be96441f105700fcaf50873fddb8aba37630ebf5ca7b7dd7e3081f22f}\), respectively. [Cubic-scale compact transport](https://github.com/the-omega-institute/trureturing-experiments/pull/2715) · [Outer completeness](https://github.com/the-omega-institute/trureturing-experiments/pull/2735) · [Quantum outward capture](https://github.com/the-omega-institute/trureturing-experiments/pull/2751) · [Transverse frequencies and finite normal form](https://github.com/the-omega-institute/trureturing-experiments/pull/2724)

## Support at fixed cubic scale

On the negative-cubic orientations, bounded initial data with \(X>0\) stay in a compact subset of \(X>0\) for each finite leading time by conservation of energy and the equation for \(\log X\). Their compact tests have vanishing norm on \(R_h\) by the regular compact transport estimate. On the positive-cubic orientations a leading trajectory that stays finite through the unit interval has the same exclusion. The zero-line proof gives it also on compact neighborhoods of \(X=0\). A trajectory that escapes before the end of the interval eventually moves outward on the unbounded part of its energy curve. Its compact tests have vanishing norm on \(1-P_h^{\rm out}\) by the outward capture estimate, hence on \(R_h\).

For completeness the scalar phase portrait has no other finite-time divergence. On an energy curve of value \(E\),
\[
 a(XP)^2=CX^3-jX^2-E,\qquad d(\log X)/d\tau=-2aXP .
\]
On bounded \(X\) the product \(XP\) is bounded. On any finite time interval this keeps \(X>0\) separated from zero and \(P\) bounded. Every trajectory that diverges at finite time has \(X\to+\infty\), and beyond every sufficiently large fixed \(X\) it eventually has \(XP<0\). Indeed at large \(X\) neither branch can change the sign of \(XP\), since the right side is positive there, and the incoming branch points towards smaller \(X\). On that outward portion the flight time is the positive integral below. It is smooth in all its arguments in a neighborhood of the outward portion, including for \(E,j\) in small real enlargements that keep the radicand positive. Dependence on a compact interior initial tube until this outward section is smooth by ordinary ODE dependence.

For any family of unit vectors in \(\operatorname{ran}R_h\) with a locally weak limit of its positive coherent-state measures in a fixed cubic-scale chart, the support statements follow by testing on compact neighborhoods with the estimates just described. A compactly supported Weyl cutoff equal to one near each such neighborhood has expectation tending to zero there by the operator norm estimates. Coherent-state comparison costs \(O(h^{2/3})\) for fixed smooth cutoffs. The surviving support lies on leading trajectories with first escape at exactly time one. This assertion is local in bounded \((X,P,Q)\). It supplies neither tightness of the measures on the growing phase space nor a concentration rate in shrinking neighborhoods.

## The exact coordinates on the outward branch

Stay on the outward branch \(P<0\), on a component where \(C\xi^3-j\xi^2-E>0\) for \(\xi\ge X\). Define
\[
 E=H_*(X,P,j),\qquad
 T(X,E,j)=\frac1{2\sqrt a}
            \int_X^\infty\frac{d\xi}{\xi\sqrt{C\xi^3-j\xi^2-E}},
 \qquad \delta=T-1 .
 \tag{1}
\]
The integral and all fixed derivatives are smooth on compact subsets of this open domain, since the positive radicand has order \(\xi^3\) at infinity. At fixed \(E,j\),
\[
 T_X=-\frac1{2\sqrt a\,X\sqrt{CX^3-jX^2-E}},\qquad
 \partial_P E=2\sqrt a\,X\sqrt{CX^3-jX^2-E}.
\]
The compositions therefore satisfy \(\{T,E\}_{X,P}=-1\) at fixed \(j\). For independent transverse actions \(J_j=(u_j^2+v_j^2)/2\) in Williamson coordinates, \(j=2\sum_j\omega_j J_j\). Both \(T,E\) depend on the transverse variables only through these commuting actions. The outward critical-arrival surface is \(\delta=0\).

In instantaneous cubic-scale coordinates, let \(\sigma=-\log h\), increasing towards the critical reading. The limiting material derivative on functions independent of the transverse angles is
\[
 \mathcal V_0=-\tfrac23 X\partial_X-\tfrac13 P\partial_P
             -\tfrac23\sum_j J_j\partial_{J_j}
             +\{\cdot,E\}_{X,P}.
\]
The weights follow by differentiating \(X=h^{2/3}x,\ P=h^{1/3}\eta,\ Q=h^{1/3}U\) along a physical leading trajectory. Under \(X\mapsto u^{2/3} X,\ P,Q\mapsto u^{1/3}(P,Q)\), the value \(E\) scales by \(u^2\) and \(T\) by \(u^{-1}\), the latter by changing integration variable in (1). Thus
\[
        \mathcal V_0\delta=\delta,\qquad
        \mathcal V_0 E=-2E,\qquad
        \mathcal V_0 J_j=-\tfrac23J_j.
 \tag{2}
\]
In particular on a leading critical-arrival orbit, \(E,J\) tend to zero in increasing \(\sigma\). Approaching that reading along its eventual outward branch,
\[
 X\longrightarrow X_*=(9aC)^{-1/3},
 \qquad XP\longrightarrow-\frac1{3a},\qquad Q\longrightarrow0.
 \tag{3}
\]
To verify the limits, the unscaled scalar characteristic has fixed energy and action and \(X\to\infty\) in the original fixed-source chart. Its remaining flight time is \(X^{-3/2}/(3\sqrt{aC})(1+o(1))\) from (1), by the change \(\xi=Xu\) and dominated convergence. Rescaling by that remaining time gives (3). Equivalently \((T,E,j)=(1,0,0)\) determines the stated point. Thus invariance under discrete forward logarithmic transport on bounded cubic-scale tubes would drive tight critical-arrival measures to (3). The operator estimate in the first section alone gives only support on \(\delta=0\).

## Perturbative detuning for the actual scalar blocks

The finite mixed Weyl normal form can be carried out on a fixed small longitudinal neighborhood of (3) and a larger fixed normalized transverse action guard. In the instantaneous coordinates use the differential expression \(ih\partial_\sigma\), with every observable in the fixed physical Hilbert representation. The exact time derivative of a fixed symbol in \(X,P,Q\) contains \(-\tfrac23 X\partial_X-\tfrac13 P\partial_P-\tfrac13 Q\partial_Q\). Write \(\lambda=h^{1/3}\). Each of the three conjugations of the pinned compact normal form retains its stated time-connection power. For the first, \(h\partial_\sigma(\lambda^{-1}G_1^w)\) is of order \(\lambda^2\), using the explicit derivative of \(\lambda^{-1}\) and the coordinate dilations. Its first conjugation bracket costs a further \(\lambda\). The second connection starts at \(\lambda^3\), and the third starts beyond the retained orders. All these rows have the same normal degree bounds as in the fixed-source argument. For the transverse compression use the fixed physical oscillator basis and the smooth diagonal factor \(C_\lambda=\chi(\lambda^2 N_\perp)\) on each side of each real generator, with \(N_\perp=\sum_j n_j\). Its generator \(C_\lambda G_i^w C_\lambda\) is self-adjoint and finite rank in the transverse variables at each strict reading. Its \(\sigma\)-derivative differentiates only the entries in that fixed basis. In particular \(\partial_\sigma\chi(\lambda^2 |n|)=-\tfrac23\lambda^2|n|\chi'(\lambda^2 |n|)\). The differentiated entries have the same bandwidth and the same uniform coefficient bounds as before differentiation. There is no differentiated sharp projection as the number of occupied indices grows. A cutoff derivative has support separated from the smaller normalized action window by a fixed action gap, hence by at least \(d\lambda^{-2}\) oscillator indices. In the derivative of an exponential the Duhamel integral inserts a differentiated banded factor between two exponential factors. Expanding both exponentials, reaching the outer transition still requires at least \(d'\lambda^{-2}\) steps in total, since the inserted factor has fixed bandwidth. For step counts \(k+\ell=m\), \(1/(k!\ell!)\) sums to \(2^m/m!\). Thus the same factorial tail bound holds for the differentiated connection, with changed constants and fixed polynomial prefactors. On the smaller plateau one may use the uncompressed differentiated polynomial, and its contribution has the stated power of \(\lambda\). Longitudinal cutoffs are fixed on the scaled tube and have bounded derivatives under the explicit dilation. Consequently the retained scalar block symbols can be written as
\[
 E_\lambda(X,P,J)=E+\lambda E_1+\lambda^2E_2+\lambda^3E_3 ,
\]
with smooth coefficients and uniform derivatives on that neighborhood. The errors of the scalarized generator in \(ih\partial_\sigma\) are \(O(\lambda^4)\) between matched local guards. Here each normalized action operator has eigenvalue \(h^{2/3}(n_j+\tfrac12)\) in a fixed physical Williamson oscillator block.

At the level of these retained scalar block symbols let
\[
 \mathcal V_\lambda=-\tfrac{\lambda}{3}\partial_\lambda+
 \mathcal V_0+\sum_{m=1}^3\lambda^m\{\cdot,E_m\}_{X,P}.
\]
There are smooth real coefficients \(u_m,a_m\) on a smaller fixed saddle neighborhood such that
\[
 \delta_\lambda=\delta+\sum_{m=1}^3\lambda^m u_m,\qquad
 \mathcal V_\lambda\delta_\lambda=
       \Big(1+\sum_{m=1}^3\lambda^m a_m\Big)\delta_\lambda
                         +O_{C^k}(\lambda^4)                         \tag{4}
\]
for any fixed derivative order \(k\). Use the local coordinates \((\delta,E,J)\) from (1). Suppose the rows of degree less than \(m\) have been cancelled, and let \(F_m\) denote the coefficient of the difference in (4) before choosing \(u_m,a_m\). On \(\delta=0\), the equation at degree \(m\) is
\[
 (\mathcal V_0-1-m/3)u_m=-F_m .
\]
The bounded solution on a small stable neighborhood is
\[
 u_m(0,E,J)=\int_0^\infty e^{-(1+m/3)v}
              F_m(0,e^{-2v}E,e^{-2v/3}J)\,dv .
 \tag{5}
\]
The future flow stays in the chosen coordinate neighborhood, and every fixed derivative of this integral is bounded by integration, since differentiation in each stable coordinate produces an additional nonincreasing exponential factor. Extend \(u_m\) smoothly off the surface, for instance constant in \(\delta\) near zero. The discrepancy now vanishes on \(\delta=0\), so the integral form of Taylor's formula factors it by \(\delta\) and defines \(a_m\). This proves (4). Uniform estimates use the actual finite transverse gap bound in the scalar normal form. No quantitative spectral width of an evolving state enters the symbol calculation.

## A longitudinal width bound in each transverse block

For fixed \(J\) in the smaller guard, the area element of \((X,P)\mapsto(\delta,E)\) has absolute determinant one by (1). The map is one-to-one on the retained outward chart, since at fixed \(E,j\) the flight time is strictly decreasing in \(X\), and the negative \(P\) is then fixed. The corresponding Jacobian for \((\delta_\lambda,E)\) differs from one by \(O(\lambda)\) by (4) and bounded derivatives. Shrink the chart so that these perturbed coordinates are uniformly one-to-one as well, using their fixed-\(E,J\) strict derivative. Therefore for each smooth function \(0\le b\le1\) supported in
\[
                 |\delta_\lambda|\le w_T,\qquad |E-E_0|\le w_E
\]
inside the outward chart, its one-dimensional longitudinal Weyl quantization satisfies
\[
             \|b^w\|\le\|b^w\|_{\rm HS}
                         \le C\sqrt{w_T w_E/h}.                       \tag{6}
\]
The constant is independent of the transverse oscillator index in the normalized guard. The Hilbert–Schmidt identity follows by Fourier Plancherel in the exact Weyl kernel, yielding \(\|b^w\|_{\rm HS}^2=(2\pi h)^{-1}\int|b|^2dX\,dP\). Taking the direct sum over the retained transverse blocks uses the supremum of their operator norms and adds no transverse dimension factor. The same norm bound holds after unitary conjugation by the transverse normal form. The strip widths and even the energy center may vary blockwise if the upper bounds in (6) are uniform.

In particular a quantum packet cannot have norm bounded below under such a block-localized readout if \(w_Tw_E=o(h)\). If an independent estimate gave energy width \(O(h^{1/3})\) in these coordinates, the relevant sufficient detuning width would be \(o(h^{2/3})\). Weak limit support on a codimension-one surface does not imply this width: standard product coherent states centered at a point of (3) already have a point-mass weak limit and longitudinal width of order \(\sqrt h\) in both coordinates. Here (4) supplies the unstable detuning equation on guarded scalar symbols and (6) supplies the sharp area scale needed for an uncertainty argument. An exclusion of all residual trajectories would still require dynamical control of the cutoffs, shrinking widths or a quantum positive-current estimate, and a bound on possible mass at unbounded cubic scales.

## Replay

The companion checks the pinned sources and exact leading weights, the rational identities for the logarithmic clock, and the finite stable homological signs. The support and norm estimates follow from the proof.

~~~sh
python ch39-radiation-four-standing-critical-arrival.py \
  --cubic ../radiation-four-standing-cubic-scale/README.md \
  --zero ../radiation-four-standing-cubic-zero-line/README.md \
  --outward ../radiation-four-standing-quantum-outward-capture/README.md \
  --normal ../radiation-four-standing-cubic-normal-form/README.md
~~~
