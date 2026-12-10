# Precritical capture at the four-standing classical well centers

After the positive-cubic outward passage through the slab in the four-standing model, each exact classical trajectory continues to the critical reading in the same oriented ray cone. Its outer position converges to the moving-well center \(h x\to K=3C/(4\kappa)\). The normalized normal energy \(h^3p_c\) tends to zero. This holds uniformly for the launch conditions of the slab result up to the pointwise convergence assertions, which are for every such trajectory.

Use the actual full Hamiltonian \(A(t,z)\) in the positive analytic drift clock, and let \(c\) be its first critical reading. Write \(h=c-t\), \(\sigma=-\log h\), \(Z=hz\), and \(p_c(z)=-A_4(c,z)\). The exact homogeneous \(p_c\) is nonnegative with two projective null lines and definite normal Hessian at each. The four oriented cones around those lines are chosen disjoint. We use the slab passage at SHA-256 29298b49974937821c76396c09d4ddab616bf3fd28784641786acad7c33d877f, the classical symbol estimate of the normal integral at SHA-256 db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd, and the classical radial derivative bound at SHA-256 7cea4ab2b29151b4760b798161c139b128526b96e461611b043bafe9ed70f593. [Outward slab passage](https://github.com/the-omega-institute/trureturing-experiments/blob/a6855f545ee2a0f0e44d5903de681b5b10a78441/experiments/quantum-geometry/radiation-four-standing-classical-capture/README.md) · [Exact critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

## Trapping in the same cone

On the trajectory set \(e=h^3 A(t,z(t))\), and let \(\sigma_1\) be the slab exit. If \(h_0\) was the launch distance, then \(h_1=h(\sigma_1)\asymp h_0\) and
\[
                   d_1\sqrt{h_0}\le e(\sigma_1)\le D_1\sqrt{h_0}.
\]
The constants are uniform for the bounded launch data. The exact derivative is \(e'=-3e+h^4A_t\), with prime denoting increasing \(\sigma\). The positive physical drift gives \(A_t\ge d|z|^4-D\), so \(e'\ge -3e-Dh^4\). Integration on any subsequent interval of existence yields \(e\ge -C h_0^4\). The fixed-phase quartic drift and Young's inequality for the lower symbols give
\[
            -e+C\ge h^3 p_c(z)+d' |Z|^4                             \tag{1}
\]
for all sufficiently small \(h\), with \(d'>0\). Indeed \(-A_4(t)\ge p_c+d h|z|^4\) by integration of the positive quartic derivative, and the lower terms in \(-h^3A\) are bounded by \(C h^3(1+|z|^3)\). Absorb \(C|Z|^3\) into a small fraction of \(|Z|^4\) plus a constant. Thus \(|Z|\) and \(R=h^3p_c(z)\) are bounded uniformly up to the critical reading. At each strictly positive \(h\) this bounds the physical phase radius on a neighborhood of that reading. The smooth exact ODE therefore continues to all \(t<c\).

Let \(m(z)\) be the real dilation symbol of the normal integral calculation. It equals \(x\eta\) in sufficiently small cones at large radius, and satisfies \(|m|\le C\sqrt{p_c}\) globally. Choose these cones before taking \(h_0\) small. At slab exit \(v=h x=V_2>0\) and \((\eta,U)/\sqrt{x}\) is bounded. Hence the phase direction is in the region where \(m=x\eta\). Because \(\eta/\sqrt{x}<0\) there, the adapted forward energy \(Y=e-h^2m(z)\) satisfies \(Y(\sigma_1)\ge d_1\sqrt{h_0}\).

The classical normal integral bound gives
\[
 Y'\ge d_2 R-C\bigl(h^5\langle z\rangle^4+h^3\langle z\rangle^2+h\bigr)
       \ge d_2 R-C' h .                                           \tag{2}
\]
For the sign, \(Y'=-3h^3A+h^4 A_t+2h^2 m-h^3\{m,A\}\), exactly the negative of the earlier log derivative for \(-h^3 A+h^2m\). The inequality uses its physical classical Poisson symbol and needs no Weyl remainder. Its opposite pure axial opening and cubic terms cancel identically in the smaller cones. The second inequality uses (1) to bound \(h^5\langle z\rangle^4+h^3\langle z\rangle^2\) by \(C h\). Since \(h'=-h\), \(Y-Ch\) is nondecreasing for sufficiently large fixed \(C\) and is bounded above by (1) and the polynomial expansion. It has a finite limit \(Y_\infty\), and \(\int_{\sigma_1}^\infty R\,d\sigma\) is finite. Also \(Y(\sigma)\ge d_1\sqrt{h_0}-C h_1\) for all later \(\sigma\).

This strictly positive lower bound prevents \(Z\) from approaching zero. More precisely,
\[
 Y\le -R-d |Z|^4+C|Z|^3+C h(1+|Z|^2)
                         +C\sqrt h \sqrt R
       \le C_4 |Z|^3+C_5 h
\]
on the bounded \(|Z|\) support of (1). The first inequality uses the same integrated drift lower bound on \(-A_4\), the bounded cubic and lower rows, and \(h^2|m|\le C\sqrt h\sqrt R\). For the second absorb the last term by Young's inequality. Thus \(|Z|\ge d_3 h_0^{1/6}\) at every later reading, for small \(h_0\). On the complement of any fixed small cones about the four oriented lines, the strict critical angular gap gives \(R=p_c(Z)/h\ge d_4 |Z|^4/h\). The lower bound on \(|Z|\) makes this at least \(d_5 h_0^{-1/3}\) for \(h\le h_0\), contradicting its uniform upper bound in (1) when \(h_0\) is sufficiently small. By continuity in \(\sigma\) the trajectory remains in the initial connected oriented cone, since the four cones are disjoint and \(Z\) is nonzero. In that cone the fixed local chart has \(v=h x>0\) in a compact interval separated from zero for each fixed \(h_0\). The normal coordinates obey \(h^3p_c(z)\ge d_6 h|\zeta|^2\) there, \(\zeta=(\eta,U)\).

## From the radial estimate to a pointwise limit

In the retained oriented cone set \(F(v)=C v^3-\kappa v^4\). It has its unique global maximum for \(v>0\) at \(K=3C/(4\kappa)\). On the compact \(v\)-interval just obtained, choose a smooth real cutoff \(q_0(v)\) equal to one there and supported away from zero, and put \(b_h=h q_0(hx)F'(hx)\eta\) with a conical factor equal to one on the retained cone. The classical radial bound gives
\[
                       b_h'\le -|F'(v)|^2+C(R+h).
\]
Indeed the longitudinal \(\eta\) derivative of \(b_h\) is \(h q_0(hx)F'(hx)\), and \(h^2\partial_x A\) on the ray is \(F'(v)+O(h)\). Off-axis variations and the explicit derivative of \(b_h\) cost \(C(R+h)\), from the critical Hessian and Young's inequality in the fixed compact \(v\)-interval. Any angular cutoff terms vanish on this trajectory. Also \(|b_h|\le C\sqrt h\sqrt R\to0\). Thus integration of this derivative bound proves \(\int_{\sigma_1}^\infty |F'(v)|^2d\sigma<\infty\). Together with (2), it gives a sequence \(\sigma_k\to\infty\) such that \(|F'(v(\sigma_k))|+R(\sigma_k)\to0\). Since the compact interval is separated from zero, \(v(\sigma_k)\to K\).

The full polynomial gives, pointwise along the trajectory,
\[
                         Y=F(v)-R+O_{h_0}(\sqrt h).
\]
For this estimate first expand \(e=h^3A=-R-A_4'(c,Z)+A_3(c,Z)+O(h\langle Z\rangle^4)\) in the fixed physical coordinates. The same-cone estimate gives \(|h\zeta|\le C_{h_0}\sqrt h\) by (1), so the polynomial \(-A_4'(c,Z)+A_3(c,Z)\) differs from its axial value \(F(v)\) by \(O_{h_0}(\sqrt h)\). The term \(h^2m\) has the same bound. Evaluating along \(\sigma_k\) yields \(Y_\infty=F(K)\). Therefore \(F(K)-F(v(\sigma))+R(\sigma)\to0\) along the full trajectory. Both terms are nonnegative. The strict maximum and compactness yield \(v(\sigma)\to K\) and \(R(\sigma)\to0\). In particular \(\sqrt h\,\zeta\to0\) in this chart, and \(Z\) converges to the well center on the original oriented ray. This argument concerns the exact classical precritical Hamiltonian.

## Replay

The standard-library script verifies the pinned slab, normal and radial arguments. Its rational fixtures check the two bounds that prevent a transition between oriented cones and the exact factorization of the axial energy defect that forces pointwise convergence. The written proof applies those inequalities to the actual continued trajectory.

```sh
python ch39-radiation-four-standing-classical-continuation.py \
  --slab ../radiation-four-standing-classical-capture/README.md \
  --normal ../radiation-four-standing-normal-integral/README.md \
  --radial ../radiation-four-standing-radial-centers/README.md
```
