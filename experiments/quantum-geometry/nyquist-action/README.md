# Second-order Ward action obstruction at the staggered Nyquist mode

On a period-four staggered spacetime lattice, a free massless scalar and a free transverse trace-free metric give a nonzero contribution to the second-order Noether condition. The scalar stress has zero projection onto the metric's Nyquist mode, so no linear metric response can supply the cancelling term in an identity that holds for all lattice translates. [Research issue #1416](https://github.com/the-omega-institute/trureturing-experiments/issues/1416) · [Landed staggered Ward coupling #1405](https://github.com/the-omega-institute/trureturing-experiments/pull/1405)

## The coefficient required by the action

Use the lowered metric \(h_{\mu\nu}\), the vertex scalar \(\phi\), and the symmetric midpoint difference \(\Delta_\mu\). Each metric and stress component lies on the half-grid with offset \((e_\mu\oplus e_\nu)/2\) in step units. Pairing two tensors means summing their contraction, with the second tensor's indices raised, on each component's grid. Take unit cell weight for the numbers below. A physical cell weight multiplies the entire action by the same factor. [Staggered Ward construction](../offshell-staggered-ward/README.md)

Write \(S=S_0+\kappa S_1+\kappa^2 S_2\) through second order, and use the corresponding variations \(\delta^{(0)},\delta^{(1)},\delta^{(2)}\). The free action \(S_0\) is the sum of the quadratic spin-two action and the quadratic massless scalar action. Take the Ward cubic \(S_{\mathrm W}(h,\phi)=\langle h,T'[\phi]\rangle/2\) for \(S_1\), allowing a pure metric cubic. Here \(T'\) is the point-split stress with the off-shell trace improvement of #1405. This fixes the mixed cubic and assumes the field content and bidegree just stated.

For a constant contravariant time label \(c\) of unit size, \(\delta_c^{(0)}h=Kc=0\) and \(\delta_c^{(0)}\phi=0\). The first-order scalar generator at flat metric has linear matter part \(R_c\phi=D_t^c\phi\), with \(D_t^c\) the centered full-step difference on vertices. Let \(A_c h\) denote the part of \(\delta_c^{(1)}h\) linear in \(h\) at the vacuum. Retain the part of the order-\(\kappa^2\) identity of degree one in \(h\) and two in \(\phi\). For \(h,\phi\) on their joint free shells, \(\delta_c^{(2)}S_0=0\) by the free Euler equations, and \(\delta_c^{(0)}S_2=0\). In \(\delta_c^{(1)}S_1\), the pure metric cubic can contribute \(h^3\) and \(h^2\phi\) from the linear response. The \(h\phi^2\) coefficient of the Ward cubic therefore requires
\[
 0=\tfrac12\langle A_c h,T'[\phi]\rangle+
   \tfrac12\langle h,\mathrm dT'[\phi](D_t^c\phi)\rangle .
\]
Taking a field coefficient here uses the linearization of the first-order variation at the vacuum. The argument allows arbitrary \(A_c\), including field mixing at other bidegrees.

Let \(U_s\) translate the fields by \(s\) on the periodic lattice. The necessary identity holds also at \((U_s h,U_s\phi)\), as the free equations and Ward stress are translation covariant and \(D_t^c\) commutes with translations. Moving \(U_s\) across the pairing and averaging all translations replaces \(A_c\) by
\[
 \overline A_c=\frac1{|G|}\sum_{s\in G}U_s^{-1}A_cU_s,\qquad
 G=(\mathbb Z/4\mathbb Z)^4 .
\]
The scalar term in the coefficient is the same for every translate. The averaged metric response is equivariant and therefore preserves the real Nyquist character of \(h\).

## The joint free-shell fixture

Use period four in each direction and spacings \((a_t,a_x,a_y,a_z)=(1,3,3/2,3/2)\). The staggered CFL sum is \(1/9+4/9+4/9=1\). In step coordinates \(n\), take
\[
 p=\tfrac{\pi}{2}(1,1,0,2),\qquad
 q=\tfrac{\pi}{2}(1,1,2,0),\qquad
 r=p+q=(\pi,\pi,\pi,\pi),\qquad
 \phi(n)=\cos(p\cdot n)+\sin(q\cdot n).
\]
Both scalar frequencies satisfy the massless dispersion relation, as \( \sin^2(p_t/2)=\sin^2(q_t/2)=1/2\) and each corresponding spatial sum is \(1/18+4/9\). The time derivative on vertices gives \(D_t^c\phi=-\sin(p\cdot n)+\cos(q\cdot n)\), which also solves the scalar equation.

For the metric use \(h_{ij}(n)=Q_{ij}\cos(r\cdot n)\) on each staggered component grid and \(h_{0\mu}=0\), with spatial polarization
\[
 Q=\tfrac12(0,1,-1)^{\otimes 2}-\tfrac1{18}(4,-1,-1)^{\otimes 2}.
\]
The staggered covector of \(r\) is \(R=(2,2/3,4/3,4/3)\). The two defining polarization vectors are orthogonal to its spatial part and each rank-one tensor has trace one. Hence the metric is transverse and trace-free. The covector \(R\) is null, so the metric satisfies the free spin-two equation.

For the mixed pair \((p,q)\), the bilocal symbol is \(B_\mu=\sin((p_\mu-q_\mu)/2)/a_\mu\), giving \(B=(0,0,-2/3,2/3)\). In the unfolded Fourier convention the kernel is \(K_{\mu\nu}=B_\mu B_\nu-R_\mu R_\nu/4\) since \(R\) is null. The \(p+q\) and \(-p-q\) terms of the real scalar stress combine to \(K_{\mu\nu}\sin(r\cdot n)\). Every metric component has zero or two half-step offsets. Thus \(r\cdot n\) is an integer multiple of \(\pi\) on its grid, and this stress term vanishes there. The other frequencies \(0,\pm2p,\pm2q,\pm(p-q)\) represent different characters modulo the period and give zero Nyquist projection. It follows that \(\langle \overline A_c h,T'[\phi]\rangle=0\).

The scalar generator advances both input phases at unit rate. It changes the mixed stress term to first order by \(+2K_{\mu\nu}\cos(r\cdot n)\). The trace improvement and its differentiated term vanish by the two scalar shell equations. Since \(Q:R_{\rm spatial}^{\otimes 2}=0\) and \(Q:B_{\rm spatial}^{\otimes 2}=8/9\), the remaining action coefficient is
\[
 \tfrac12\langle h,\mathrm dT'[\phi](D_t^c\phi)\rangle=4^4\,\tfrac89=\tfrac{2048}{9}.
\]
This contradicts the necessary second-order identity on the stipulated field content and cubic action.

## Exact replay

The standard-library replay uses rational values on doubled integer coordinates. It checks both free scalar equations and every metric divergence, trace and wave equation used above. It evaluates the improved tensor stress and its polarized variation with the actual midpoint stencils on every component grid. All stress projections at \(r\) vanish. The sign and sum of the differentiated action are verified exactly.

~~~sh
python3 experiments/quantum-geometry/nyquist-action/ch39-nyquist-action.py
~~~
