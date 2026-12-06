# Unequal-mass staggered cubic resonances

For two positive masses with common spatial weights and a nonzero massless transverse-traceless (TT) output at strict CFL, the heavier scalar phase can match the lighter scalar phase plus the TT phase. This is the only possible signed resonance up to overall sign. On a period-four lattice a prescribed mixed vertex has a nonzero TT coefficient at that resonance. The Ward divergence of the corresponding bare mixed full tensor is nonzero. [Research issue #1506](https://github.com/the-omega-institute/trureturing-experiments/issues/1506)

## Phase classification

Use time-step units, spatial step angles \(p,q,k\) with \(p+q=k\) on the torus, and weights \(w_i=(\tau/a_i)^2\). Write
\[
 S(p)=\sum_i w_i\sin^2(p_i/2),\qquad
 E_M(p)=2\arcsin\sqrt{M+S(p)},\qquad G(k)=E_0(k).
\]
Suppose \(0<M_l<M_h\), \(M_h+\sum_i w_i<1\), and \(S(k)>0\). Write \(A=E_{M_h}(p)\), \(B=E_{M_l}(q)\) and \(C=G(k)\).

The equal-mass phase triangle with mass square \(M_h\) has perimeter less than \(2\pi\). Increasing the mass increases the phase at fixed momentum, so \(A+B+C<2\pi\). Each phase is positive. A signed combination can therefore be a multiple of \(2\pi\) only by equating one phase with the sum of the other two. The equal-mass triangle with \(M_l\) gives \(C<E_{M_l}(p)+B<A+B\) and \(B<E_{M_l}(p)+C<A+C\). The remaining equality is \(A=B+C\). [Equal-mass phase triangle and strict CFL proof](https://github.com/the-omega-institute/trureturing-experiments/blob/d1218af50d08f9f8f3703f92dbedde99353e3e3d/experiments/quantum-geometry/staggered-massive-cubic/README.md#spherical-distances-and-strict-exclusion)

## Exact mixed vertex

Set \(\tau=1\), use \(w=(1/16,1/8,1/8)\), and take \(M_h=105/256\) and \(M_l=7/64\). Their common strict bound holds since \(M_h+\sum_i w_i=185/256\). On the period-four box choose
\[
 p=(0,\pi/2,0),\qquad q=(\pi,-\pi/2,0),\qquad k=(\pi,0,0).
\]
The signed angle \(q\) is the creation placement for a light scalar of physical spatial angle \(-q\). With \(c=\cos C=7/8\), the other cosines are \(2c^2-1=17/32\) and \(4c^3-3c=7/128\) for \(B\) and \(A\) respectively. Since \(0<C<\pi/3\), injectivity of cosine on \((0,\pi)\) gives \(B=2C\) and \(A=3C\).

For the bilocal point-split spatial tensor, the contracted Fourier coefficient before the overall vertex coupling and oscillator normalization is \(e^{ij}B_i^{\mathrm{split}}B_j^{\mathrm{split}}\) with
\[
 B_i^{\mathrm{split}}=\frac{\sin((p_i-q_i)/2)}{a_i}.
\]
The output covector points along \(x\). Here \(B_y^{\mathrm{split}}=1/\sqrt{8}\) and \(B_z^{\mathrm{split}}=0\). The unit plus polarization \(\operatorname{diag}(0,1,-1)/\sqrt{2}\) gives \(1/(8\sqrt{2})\), while the cross polarization gives zero. The exact replay computes the pairing from the half-grid shifts. Either ordering of the scalar waves gives the same tensor coefficient. If the mixed vertex is specified with a nonzero coefficient and the Fock cutoff retains the transition, its multiplier is one and the first-order transition amplitude grows linearly with the number of steps. [Point-split cubic Fourier rule](https://github.com/the-omega-institute/trureturing-experiments/blob/d1218af50d08f9f8f3703f92dbedde99353e3e3d/experiments/quantum-geometry/staggered-massive-cubic/README.md)

## Ward constraint on the mixed tensor

For a scalar quadratic kinetic stress \(T\), take the bare polarization
\[
 T_{\mathrm{mix}}(h,l)=\tfrac12\bigl(T[h+l]-T[h]-T[l]\bigr).
\]
On an edge with endpoints \(L,R\) and spacing \(a\), polarization of the original staggered divergence gives
\[
 (\operatorname{div} T_{\mathrm{mix}})_{LR}
   = \frac{(m_h^2-m_l^2)(h_Ll_R-h_Rl_L)}{4a}
\]
on the two free scalar shells. Insert \(\Box h=m_h^2h\) and \(\Box l=m_l^2l\) into the polarized antisymmetric pairing. On the chosen \(x\) edge at \(t=y=z=0\), the waves take values \((h_L,h_R)=(1,1)\) and \((l_L,l_R)=(1,-1)\). Since \(a_x=4\) and \(m^2=4M\) in the chosen units, the divergence is \(-77/512\). The real parts of the plane waves give the same values on this edge. An addition proportional to either free Euler residual vanishes on these waves. [Original off-shell staggered pairing](https://github.com/the-omega-institute/trureturing-experiments/blob/15dbf1e9609fabdd9fcc9fd644a589b96a6d8ddc/experiments/quantum-geometry/offshell-staggered-ward/README.md)

For ordinary minimal metric coupling of a quadratic two-scalar system with a common constant positive-definite kinetic matrix \(K\) and a real symmetric mass matrix \(L\), choose a constant real change of fields \(S=K^{-1/2}O\), where \(O\) orthogonally diagonalizes \(K^{-1/2}LK^{-1/2}\). Then \(S^\top K S=I\) and \(S^\top L S\) is diagonal. The same change of fields applies to the metric-dependent quadratic action at every background metric, so its metric derivative is species diagonal. This gives zero coefficient for the mixed transition in that action. A gauge-complete mixed vertex beyond this quadratic minimal action remains open.

## Replay

The script checks all 4,032 ordered heavy-momentum and nonzero-output pairs on the period-four box. It finds 20 exact zeros of the phase Gram determinant, each with the heavy leg as the largest angle. The half-grid sums use integer coefficients of eighth roots of unity. All reported rational quantities use exact arithmetic.

~~~sh
python3 ch39-staggered-unequal-mass.py
~~~
