# A transported mixed Wick density on the horizontal spacetime projection

On the marked LRS reference, average the two linear fields over the distinguished spatial axis. The exact material shear then holds on every nonzero horizontal Fourier mode. A second spatial derivative and a vorticity correction transport the differentiated strain to one fixed relational epoch. In the resulting common Gaussian, the mixed density smeared against nonnegative compact spacetime tests is self-adjoint. Its spectral projections commute for metric-spacelike cylindrical supports. [Research issue #1917](https://github.com/the-omega-institute/trureturing-experiments/issues/1917) · [One-epoch spatial construction](https://github.com/the-omega-institute/trureturing-experiments/tree/c77a52449433cb9cce23b1b75d3b7ec8d0ea751a/experiments/quantum-geometry/three-dimensional-marked-wick)

## The exact horizontal shear

Keep the aligned expanding positive-density marked reference with spatial metric \(\operatorname{diag}(a^2,a^2,b^2)\) in material coordinates \((x,y,z)\). Use \(c_{13}=0\) and vanishing background mediator. Take the scalar fields \({\cal A}=(\bar\gamma^{11})^{-1}A_3\) and \({\cal V}=-\Delta_\perp V\) where \(A_3\) is the differentiated three-dimensional marked strain and \(V=\delta\Omega_{12}\). Average these linear fields over \(z\) with normalized Haar measure. This discards the modes with nonzero \(k_z\).

For each horizontal wave vector \(k\ne0\), let \(r=|k|\), \(e=k/r\), and \(\zeta=Je\), where \(J(x,y)=(-y,x)\). This change of basis acts only on the Fourier component equations. The fixed material lattice and its wave vectors are unchanged. The time-independent orthonormal coordinate frame \((e,\zeta,e_z)\) keeps the background diagonal and sends the derivative symbol to \(ir\) in its first direction. All quadratic contractions are parity even and use the same transverse coefficients as in the axial calculation. The transverse component \(\zeta\) is separated from the vertical component. In the gauge \(h_{e\zeta}=0\), its fluid term is \(D_0\mathfrak h a^2(\dot q-B)^2/2\), and the Einstein term containing its shift is \(m v r^2B^2/4\). The æther uses covariant tilt, and the mediator has zero background. Their transverse quadratic terms carry no shift dependence in this gauge. Eliminating \(B\) gives the exact evolution
\[
 \dot p=0,\qquad
 \dot q=\left(S_0+\frac{S_1}{r^2}\right)p,\qquad
 S_0=\frac{1}{D_0\mathfrak h a^2},\quad S_1=\frac{2}{mv}.
\]
Choose one oriented representative from each pair \(\{k,-k\}\). The cosine displacement gives a sine strain amplitude \(-r^3 q\) and sine vorticity amplitude \(+r^3p/D_0\). Both signs reverse for the other phase. Thus \([{\cal A},{\cal V}]=-ir^6/D_0\) mode by mode. If \(F'=S_0,G'=S_1\) and the primitives vanish at the fixed epoch, then
\[
 {\cal A}(t)={\cal A}_* -D_0(F(t)+G(t)/r^2){\cal V}
\]
on each mode. [Axial calculation on the full gravitating constraint surface](https://github.com/the-omega-institute/trureturing-experiments/tree/75af448cee6c79ef9d7a2a3fb2f865ab0d9db03f/experiments/quantum-geometry/two-clock-wick)

## Differential transport and the common pair

Write \(P=-\Delta_\perp\) on the horizontal torus and omit its constant mode. Define the local differential reading
\[
 B(t)=P{\cal A}(t)+D_0\bigl(F(t)P+G(t)\bigr){\cal V}.
\]
It equals \(P{\cal A}_*\) on every horizontal mode and therefore on all smooth projected tests. The vorticity is also constant in material coordinates. The bracket magnitude of \(B,{\cal V}\) is \(r^8/D_0\) in each real phase. The Gaussian with equal diagonal variances \(r^8/(2D_0)\) exists on these nondegenerate canonical planes and extends to their smooth symplectic complement by polynomial mode bounds. It gives one common regular state of the transported fields.

For two distinct epochs \(G(t_1)\ne G(t_2)\), since \(S_1>0\). Among constant-coefficient differential matches of the form \(P_i{\cal A}(t_i)+R_i{\cal V}\) with nonzero strain multiplier, order two is minimal. The common nonzero bracket with \({\cal V}\) forces \(P_1=P_2\) on the horizontal lattice. Clearing the inverse \(r^2\) in the coefficient identity forces \(k_x^2+k_y^2\) to divide the common polynomial. These identities extend off the lattice by applying the one-variable polynomial root bound in each coordinate. The displayed \(P\) has the required order. [Differential transport along one axial ray](https://github.com/the-omega-institute/trureturing-experiments/tree/d7640494bd5e8ce6c07a2e98f0c5b0f91af03925/experiments/quantum-geometry/clock-differential-dressing)

## Spacetime tests of the static transported density

Let \(h(t,x,y)\) be smooth and compactly supported within the proper-time slab. The cylindrical test is independent of \(z\). Set \(f_h(x,y)=\int h(t,x,y)\,dt\). At finite cutoff the equal-weight centered squares of \(B,{\cal V}\) have cancelling pair creation and annihilation terms, and both linear fields are independent of \(t\). With \(P_N\) the projection onto retained nonzero horizontal modes, the exact mixed density is
\[
 {\cal Q}_N(h)=\frac{2}{D_0}\,d\Gamma(P_N P^2 M_{f_h}P^2 P_N).
\]
For smooth real \(h\), this expression converges on smooth finite-particle vectors. If \(h\ge0\), close the quadratic form of \(\sqrt{f_h}P^2\) on smooth functions. Its squared norm yields the Friedrichs realization on full \(L^2(\mathbb T^2)\), with constants in the kernel. The weighted derivative is closable because the adjoint includes smooth tests in \(f_h>0\) and all \(L^2\) functions supported on \(f_h=0\). The closed graph gives the weak Mosco lower bound for the Fourier cutoff forms. Approximation from the smooth graph core and Fourier convergence in \(H^4\) give recovery. Restriction to the common mean-zero subspace and second quantization give strong resolvent convergence to the self-adjoint mixed density.

If the closed spatial supports of two such weights are disjoint, disjoint open neighborhoods reduce the full-space forms. A smooth multiplier equal to one near a weight's support preserves its weighted derivative on the core and in the closed form. The difference between the multiplier and the neighborhood indicator vanishes near that support, and mollification places its range in the form kernel. Thus the full operators have independent support blocks. The common constant kernel, restriction to the mean-zero space and second quantization preserve strong commutation.

On the homogeneous aligned spacetime every line of fixed material position is timelike. If two cylindrical spacetime supports are spacelike separated at every pair of events, their horizontal projections are disjoint. Otherwise points at a shared horizontal location can be chosen with the same \(z\), giving a timelike pair or the same event. Thus the cylindrical spacelike separation implies the spectral commutation just proved for nonnegative tests. For signed real tests the commutator vanishes on the smooth finite-particle domain because the central operator \(P^4\) in the product formula is differential. The construction applies to the transported horizontal linear projection with one fixed epoch. The spacetime algebra of fields with nonzero momentum along the distinguished axis remains open.

## Replay

The standard-library replay checks the horizontal symbol for nonaxial lattice directions, exact transport and the local support product of the higher-order differential factor.

~~~sh
python3 -B ch39-horizontal-spacetime-transport.py
~~~
