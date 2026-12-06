# Cancellation of additive soft TT profiles

A finite signed sum of strict-CFL lattice profiles vanishes exactly when its weights cancel at each distinct nonzero velocity. For continuum massless profiles, the corresponding criterion is cancellation of signed energies at each distinct direction. These statements use supplied additive leading profiles in common spatial transverse-trace-free (TT) coordinates. [Research issue #1463](https://github.com/the-omega-institute/trureturing-experiments/issues/1463) · [Relative recoil profiles #1457](https://github.com/the-omega-institute/trureturing-experiments/issues/1457)

## Lattice velocity groups

Use \(P_n=I-nn^{\mathsf T}\) and \(\operatorname{TT}_n(v\otimes v)=(P_nv)\otimes(P_nv)-|P_nv|^2P_n/2\) for \(n\in S^2\). For each retained hard momentum \(p_i\), let \(\nu_{p_i}^2=\tau/(2\sin\theta_{p_i})\) be the oscillator coefficient squared, and let \(v_i=2\nu_{p_i}^2 b_{p_i}\) be its group velocity. At strict CFL, \(|v_i|<1\). In the unit kick convention of #1455 the leading signed profile is
\[
 \mathcal A(n)=\sum_i \eta_i w_i
 \frac{\operatorname{TT}_n(v_i\otimes v_i)}{1-v_i\cdot n},
 \qquad w_i=\frac{1}{4\sqrt{2}\tau\nu_{p_i}^2}.
\]
Here \(\eta_i\) is the sign of a contribution. The argument also allows arbitrary signed weights. Stationary terms vanish. For a finite sum of primitives with the soft expansions of #1455, the coefficient of the logarithm in the squared norm is \((2\pi)^{-3}\int_{S^2}\|\mathcal A\|_{\rm F}^2\,d\Omega\). Continuity makes its vanishing equivalent to pointwise cancellation. [Recoil normalization and expansion #1455](https://github.com/the-omega-institute/trureturing-experiments/issues/1455)

Group the weights into one coefficient \(c_v\) for each distinct nonzero velocity \(v\) and clear the denominators. Each entry of the resulting tensor is a polynomial vanishing on the real unit sphere. Divide an entry by \(z^2+x^2+y^2-1\), viewed as monic in \(z\). The remainder has form \(f(x,y)+zg(x,y)\). At both real values of \(z\) above the open unit disk, the remainder is zero. Thus \(f\) and \(g\) vanish on the open disk and are zero polynomials. The cleared identity therefore holds on the complex quadric \(n\cdot n=1\), with the complex bilinear dot product.

For a fixed \(v\), rotate it to \(t e_z\), where \(0<t<1\). Its denominator vanishes on the conic
\[
 z=1/t,\qquad (x+iy)(x-iy)=1-t^{-2}.
\]
The right side is nonzero. The conic is parametrized by \(x+iy\in\mathbb C^\times\) and spans its plane. A distinct pole plane cuts this conic in at most finitely many points. Indeed, its restriction to the plane is either a nonzero constant or a nonzero affine-linear equation, and a line cannot contain this irreducible conic. Choose a point away from all those other planes. Evaluating the cleared identity there isolates \(c_v\operatorname{TT}_n(v\otimes v)\) times nonzero factors. The complex bilinear contraction of this tensor with itself is \((|v|^2-1)^2/2\), since \(n\cdot v=1\). It follows that \(c_v=0\). When all \(c_v\) vanish, the grouped sum is zero directly.

In the period-six four-wave fixture, take \(A_p+A_q-A_u-A_v\). The velocities are \((1,1,1),(-1,-1,-1),(1,1,-1),(-1,-1,1)\) divided by three, with \(\tau=1\) and \(\nu_{p_i}^2=1/\sqrt3\). They are distinct. At \(n=e_x\), the only nonzero entries of the signed profile are \(yz\) and \(zy\), each \(\sqrt3/(8\sqrt2)\). The squared directional norm is \(3/64\), so the angular coefficient is positive. [Four-wave fixture #1438](https://github.com/the-omega-institute/trureturing-experiments/issues/1438)

## Continuum direction groups

In the continuum normalization from #1457, the leading physical-kick profile for energy \(E_i>0\) and unit direction \(a_i\) is
\[
 \frac{E_i}{2\sqrt 2}\,
 \frac{\operatorname{TT}_n(a_i\otimes a_i)}{1-a_i\cdot n}.
\]
Group the signed energies \(d_a=\sum_{i:a_i=a}\eta_i E_i\). A term at direction \(a\) has bounded angular tensor. In fact, away from \(n=\pm a\),
\[
 \frac{\operatorname{TT}_n(a\otimes a)}{1-a\cdot n}
 =(1+a\cdot n)(u\otimes u-P_n/2),\qquad
 u=P_na/|P_na|.
\]
If the signed sum vanishes almost everywhere, continuity gives zero away from the finitely many forward directions. Approach \(a\) along \(n=a\cos\chi+t\sin\chi\) with unit tangent \(t\perp a\) and \(\chi\downarrow0\). The \(a\) group's limit is \(d_a(t\otimes t-P_a/2)/\sqrt 2\). Every other group is continuous at \(a\). Comparing two orthogonal tangents forces \(d_a=0\). The converse follows by grouping equal directions. [Continuum angular profile #1457](https://github.com/the-omega-institute/trureturing-experiments/issues/1457)

## Conserved angular coefficient

The cross integral of two profiles with angular measure \(d\Omega/(2\pi)^3\) is \(E_iE_j f(a_i\cdot a_j)/(16\pi^2)\), where
\[
 f(t)=\tfrac12+\tfrac{t}{6}+(1-t)\log\big((1-t)/2\big).
\]
Use the continuous value \(f(1)=2/3\). Suppose \(\sum_i\eta_i E_i=0\) and \(\sum_i\eta_i E_i a_i=0\). Then the constant and dot-product parts of \(f\) vanish in the summed squared norm \(W\). With signature \((-+++)\), let \(p_i=E_i(1,a_i)\) and \(s_{ij}=-p_i\cdot p_j=E_iE_j(1-a_i\cdot a_j)\). For each \(i\), \(\sum_j\eta_js_{ij}=0\). Consequently the separable terms \(\log(2E_iE_j)\) and any common log scale cancel, giving
\[
 W=\frac{1}{16\pi^2}\sum_{i,j}\eta_i\eta_j s_{ij}
                  \log(s_{ij}/\mu^2)
\]
with ordered pairs, \(0\log 0=0\), and any \(\mu>0\). This expression is invariant under a simultaneous Lorentz transformation of the momenta. The same conservation makes the covariant source \(\sum_i\eta_i p_i^\mu p_i^\nu/(-p_i\cdot\ell)\) transverse in \(\ell\) away from the forward directions. Its spatial TT projection with \(\ell=(1,n)\) yields the angular tensor above up to the common normalization. [Angular integral derivation #1457](https://github.com/the-omega-institute/trureturing-experiments/issues/1457) · [Continuum gravitational soft factor](https://arxiv.org/abs/2005.13433)

For equal-energy opposing beams \(\pm a\to\pm b\), let \(\theta\in[0,\pi]\) be the angle from \(a\) to \(b\) and set \(x=\sin^2(\theta/2)\). The crossed pairs occur four times each at \(a\cdot b\) and \(-a\cdot b\) in the ordered signed sum. The within-pair logarithms vanish because their dot products are \(\pm1\). Therefore
\[
 W=\frac{E^2}{2\pi^2}H_2(x),\qquad
 H_2(x)=-x\log x-(1-x)\log(1-x)
\]
with natural logarithms. It vanishes at \(\theta=0,\pi\) and reaches \(E^2\log 2/(2\pi^2)\) at a right angle.

## Replay

The rational part checks the exact four-wave mismatch and cancellation at repeated velocity vectors. It also checks the pair invariants of an elastic continuum event under a rational boost. The finite midpoint quadrature compares the full TT angular integral against the entropy formula at a right angle and at \(a\cdot b=3/5\), on a \(192\times384\) grid with absolute tolerance \(10^{-6}\).

~~~sh
python3 experiments/quantum-geometry/staggered-additive-soft/ch39-staggered-additive-soft.py
~~~
