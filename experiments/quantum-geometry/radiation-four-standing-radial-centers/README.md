# Outer-scale concentration at the four-standing well centers

For the actual four-standing radiation Hamiltonian, the precritical evolution of each fixed Hilbert input has a restricted set of accumulation points in its outer-scale, logarithmic-time averaged phase-space distribution. Apart from the origin, the only possible points are the two moving-well centers used to construct the incoming oscillator channels.

Write \(c\) for the first critical reading in the positive analytic drift clock, \(h=c-t\), and \(\sigma=-\log h\). Let \(\psi(t)=U(t,t_0)f\) be the exact precritical unitary evolution. Denote the coherent-state probability measure of \(\psi(t)\) in the original physical oscillator coordinates \(z\) by \(\mu_{\psi(t)}\), of total mass \(\|f\|^2\). Its pushforward by \(z\mapsto hz\) is denoted by \(\widetilde\mu_{\sigma}\). Let \(r_j\) be the two physical ray representatives oriented so that their critical cubic values \(C_j\) are positive. Let \(\kappa_j>0\) be the opening derivative of the quartic there, and \(K_j=3C_j/(4\kappa_j)\). Then for every open neighborhood \(O\) of
\[
                     \{0,K_1r_1,K_2r_2\}
\]
one has
\[
        \lim_{S\to\infty}\int_S^{S+1}
                       \widetilde\mu_\sigma(O^{\mathrm c})\,d\sigma=0. \tag{1}
\]
The products \(K_jr_j\) are invariant under positive rescaling of the chosen ray representatives. The origin represents radii below the outer \(h^{-1}\) spatial scale.

The proof uses the actual four-standing critical quartic and cubic, the positive fixed-quadrature drift, and the two physical estimates already established for this model. The outer localization gives tightness of \(hz\) and, for graph data, bounded \(h^3\langle\operatorname{AW}(p_c)\rangle\). Here \(p_c\) is the nonnegative principal quartic of \(-A(c)\) and vanishes on the two projective null rays. The normal integral gives
\[
        \int_{\sigma_0}^{\infty}
                     h^3 \langle\operatorname{AW}(p_c)\rangle\,d\sigma<\infty
                                                               \tag{2}
\]
for the same graph data. The normal integral manuscript is pinned by SHA-256 db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd. [Four-standing critical ray and cubic certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/ba984e518a7933e2f796dbdcb5178b16e52adfd8/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

## Observable for the longitudinal force

Work first with \(f\) in the common strictly precritical graph domain \(D(W^2)\), with \(W=1+\sum N_j\). Choose any one of the four oriented null half-lines. In a fixed real canonical chart put the half-line at \(x>0,\eta=U=0\), with \(\zeta=(\eta,U)\). Use its fixed representative \(r\), so \(z=xr\) on this axis. In its small cone the critical quartic obeys
\[
 p_c\asymp x^2|\zeta|^2,\qquad
 |\partial_xp_c|\le C|x||\zeta|^2,\qquad
 |\partial_\eta p_c|\le Cx^2|\zeta|.
\]
These follow from the definite normal Hessian and the finite quartic expansion with at least two normal letters in every monomial. The generator \(A(t)\) is the actual forward polynomial in the fixed physical time chart, including its cubic, lower terms, and scalar addition. On the chosen half-line its values satisfy
\[
 A(c-h;x,0,0)=(-\kappa h+O(h^2))x^4+
                            (C+O(h))x^3+O(1+x^2),
\]
where \(C\) is signed according to orientation. The full physical derivative along the fixed longitudinal axis is consequently determined by
\[
   h^2\partial_x A(c-h;x,0,0)
       =F'(v)+O(h),\qquad v=h x,\qquad
                         F(v)=-\kappa v^4+C v^3,               \tag{3}
\]
uniformly on every fixed compact positive \(v\)-slab. For example the quartic term gives \(-4\kappa h^3x^3=-4\kappa v^3\) and the cubic gives \(3C h^2x^2=3C v^2\). Smooth coefficient Taylor remainders and the lower rows are \(O(h)\). These derivatives are taken at fixed physical normal coordinates.

Let \(0\le q(v)\le1\) be a compact smooth cutoff in such a slab. Put \(\phi(v)=q(v)F'(v)\). Let \(\chi\) be a nonnegative smooth conical angular cutoff, equal to one near the chosen oriented ray and supported within its fixed small cone. As a degree-zero homogeneous symbol away from the origin it satisfies \(|\partial_z^\alpha\chi|\le C_\alpha |z|^{-|\alpha|}\). Take the transition to be disjoint from every critical ray. Define
\[
                          b_h=h\phi(hx)\eta\,\chi(z).
\]
The slab excludes a neighborhood of the phase origin and the entire support has \(|z|\asymp h^{-1}\). Thus \(b_h\) extends smoothly by zero, with all derivatives of order \(k\) bounded by \(C_k h^k\). This follows also by writing it as a fixed compact function of \(hz\). In particular \(b_h^w\) is bounded uniformly in \(h\), with a Schwartz kernel for each positive \(h\). Use the same cutoffs at every time.

Use \(\{x,\eta\}=1\). The principal symbol \(G_h\) of the log-time derivative of the \(b_h^w\) expectation includes its explicit \(h\)-derivative and the Hamilton term
\[
 \begin{split}
 G_h={}&-h\partial_h b_h+h\{b_h,A\},\\
 h\{b_h,A\}={}&h^3\phi'(hx)\eta\chi\,\partial_\eta A
             -h^2\phi(hx)\chi\,\partial_x A
             +h^2\phi(hx)\eta\{\chi,A\}.                        \tag{4}
 \end{split}
\]
On the support of the first two terms the critical \(p_c\) bounds above imply
\[
 \left|h^3\eta\,\partial_\eta p_c\right|
               +\left|h^2\partial_x p_c\right|\le C h^3p_c .
\]
Indeed \(hx\) is bounded above and below away from zero. For the quartic difference \(A_4(t)+p_c\), its off-axis terms have coefficients \(O(h)\), so their change to \(h^2\partial_x A\) relative to its axial value is \(O(h^3 x^2|\zeta|)\). The cubic off-axis terms contribute \(O(h^2|x||\zeta|)\). Higher normal degree brings factors bounded by \(|\zeta|/|x|\). The normal momentum derivative, after the \(h^3\eta\) multiplier in (4), has the same bound \(O(h|\zeta|)\) for these two rows. Lower degrees contribute \(O(h)\) or \(O(h|\zeta|)\). Since \(h^3p_c\ge c h|\zeta|^2\) on the slab in the cone, \(C h|\zeta|\le C' h^3p_c+C'h\) by Young's inequality. The explicit term \(-h\partial_h b_h\) satisfies the same bound since it is \(O(h|\eta|)\). Finally, where \(\{\chi,A\}\) contributes, an angular gap gives \(p_c\ge c|z|^4\). The last term of (4) is \(O(h^2|z|^3)\), which there is bounded by \(C h^3p_c\). Combining the bounds and (3) proves
\[
          G_h \le -q(hx)\chi(z)|F'(hx)|^2+C h^3 p_c+C h .       \tag{5}
\]
This inequality extends globally by zero for the left-hand contributions outside their support. The last two terms on the right are nonnegative.

## Quantization, integration, and concentration

The exact polynomial Weyl commutator \(ih[A^w,b_h^w]\) differs from the principal bracket in (4) by third-order terms only. These symbols vanish outside the differentiated compact slab-cone support. On it the degree-four third derivatives of \(A\) are \(O(h^{-1})\), and the third derivatives of \(b_h\) are \(O(h^3)\). With the prefactor \(h\), the difference is \(O(h^3)\), including all fixed derivatives needed for the bounded-symbol Weyl norm. At any order \(k\ge0\), \(G_h\) has a global derivative bound \(C_k h^{k-1}\). For the bracket each Weyl symbol derivative falling on the polynomial gains \(h\) on this same support, and one falling on \(b_h\) gains \(h\) by the compact rescaling. The explicit term has the smaller bound \(C_kh^k\). Thus the Weyl minus anti-Wick error for \(G_h\) is \(O(h)\) in norm by the centered Gaussian comparison with second derivatives. The comparison is on the whole phase space. Its Taylor integral uses the global derivative bounds, including where Gaussian convolution crosses the slab boundary. No polynomial growth from the complement enters either the Moyal remainder or this comparison.

The expectation of \(b_h^w\) tends to zero for graph data. On its support, \(|b_h|\le C\sqrt h (h^3p_c)^{1/2}\), by the normal bound in the cone. The Weyl minus anti-Wick error is \(O(h^2)\) from the same Gaussian comparison. Taking expectations and using the uniform outer estimate for \(h^3\operatorname{AW}(p_c)\) gives \(|\langle b_h^w\rangle|\le C_f\sqrt h\). The graph-continuous actual unitary orbit is strongly differentiable on each strict compact interval. The product rule for this smoothing observable follows from the Schwartz-core commutator identity by graph density. In particular the exact derivative is bounded by the anti-Wick expectation of (5) plus \(O(h)\|f\|^2\).

Integrate this inequality from \(\sigma=S\) to \(S+1\). The two endpoint expectations tend to zero. The normal term has vanishing integral by (2), and the explicit \(h\) error is integrable. It follows that
\[
 \lim_{S\to\infty}\int_S^{S+1}
     \int q(hx)\chi(z)|F'(hx)|^2\,d\mu_{\psi(c-e^{-\sigma})}(z)\,d\sigma=0 . \tag{6}
\]
For an arbitrary fixed Hilbert input, approximate it by graph data. The nonnegative test in (6) is bounded uniformly in time. Its anti-Wick expectation is the square norm of the coherent-state transform followed by multiplication by the square root of that bounded test. Contractivity of the multiplier and unitarity of strict evolution give uniform convergence under the data approximation. Thus (6) holds for every \(f\).

On the positive axis, \(F'(v)=v^2(3C-4\kappa v)\). The only zero there is \(v=K\) when \(C>0\). The opposite orientation has \(C<0\), so its positive coordinate \(v\) has no force zero. Apply (6) in each of the four oriented cones. For each fixed compact annulus in \(hz\), use cutoffs equal to one on the radial slabs away from the allowed center points and on slightly smaller cones. The force there is bounded away from zero on the projected radial compact sets. A finite number of slabs suffices. At a fixed small angular width, every part of the annulus outside the smaller cones has a fixed gap in \(p_c(z)/|z|^4\), so its probability tends to zero by the previously established outer estimate. Within a cone the projected coordinate is \(hx\), and restricting the angular width makes the distance from \(hz\) to \((hx)r\) arbitrarily small on the chosen annulus. Thus the union of the excluded slabs covers its complement of any prescribed neighborhoods of the two centers. The neighborhood of zero removes the inner radii. The outer tightness estimate gives a vanishing bound, in the limit of an increasing outer radius, for the remaining complement. This proves (1).

Every weakly convergent sequence of the averaged measures therefore has the form \(m_0\delta_0+m_1\delta_{K_1r_1}+m_2\delta_{K_2r_2}\) at its limit, with nonnegative weights of total mass \(\|f\|^2\). The integrated estimates do not determine the weights or their limits without taking subsequences. They give no longitudinal oscillator resolution at a center.

## Replay

The replay reconstructs the full physical polynomial in a fixed canonical ray chart, using the midpoint of the certified critical root box. It checks the force on eight signed scaled radii, including the well center, at four precritical offsets. The largest force discrepancy decays linearly with the time offset and is about \(1.35\cdot10^{-14}\) at \(h=10^{-12}\) in the displayed conformal normalization. The polynomial time change to the normalized drift clock leaves the leading force unchanged. Exact half-period coefficient symmetry gives the same test on the second ray. The phase-space concentration statement uses the written proof.

Run using Python and mpmath. Default paths use the published sibling directories.

```sh
python ch39-radiation-four-standing-radial-centers.py \
  --incoming ../radiation-four-standing-incoming-loss/ch39-radiation-four-standing-incoming-loss.py \
  --frozen ../radiation-four-standing-frozen-channels/ch39-radiation-four-standing-frozen-channels.py \
  --threshold ../radiation-four-standing-threshold/ch39-radiation-four-standing-threshold.py \
  --root-seed ../radiation-four-standing-threshold/root-seed.json \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py
```
