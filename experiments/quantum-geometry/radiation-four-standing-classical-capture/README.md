# Finite-time energy gain on the outward four-standing cubic rays

A compact family of outward rays on the positive-cubic orientation of either four-standing critical line reaches a fixed outer-radius slab before the critical reading. For a launch at a sufficiently large fixed cubic-scale position, the exact full classical Hamiltonian gains positive scaled energy of order \(\sqrt h\) across that slab. The conclusion includes bounded transverse actions and all actual lower Weyl coefficients. It concerns classical trajectories.

Use the positive analytic drift clock and let \(c\) be the first critical reading. Write \(h=c-t\) and \(A(t)\) for the real full symbol of the actual Weyl generator. Its quartic and cubic on either positive-cubic orientation of the exact critical line have the coefficients \((- \kappa h+O(h^2))x^4\) and \((C+O(h))x^3\), with \(C,\kappa>0\). In a fixed canonical ray chart the critical quartic has \(x^2\)-row \(-x^2(a\eta^2+B(U))\), where \(a>0\) and \(B\) is a positive quadratic on the six transverse variables. Its \(x^3\)-linear normal row and \(x^2\eta U\) row vanish at the critical reading. These statements use the exact stationary null ray, its Hessian and the fixed symplectic shear that removes the last mixed row. The discounted physical derivative satisfies
\[
                    A_t(t,z)\ge d |z|^4-D
\]
on the neighborhood under consideration for fixed \(d>0,D<\infty\), by the positive quartic drift and absorption of bounded lower rows. The four-standing cubic-scale compact transport establishes the scalar incoming data used below. [Exact four-standing critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

## Exact equations across the intermediate radii

For \(x>0\), set
\[
 v=h x,\qquad y=\eta/\sqrt{x},\qquad Z=U/\sqrt{x},
       \qquad A(t,x,\eta,U)=x^3 f(h,v,y,Z).
\]
Let \(V_2\in(0,C/(2\kappa))\) be fixed. On a bounded angular box \((y,Z)\), for \(0<v\le V_2\) and \(x=v/h\) sufficiently large, the full polynomial gives
\[
 f=C-\kappa v-a y^2-B(Z)+e,\qquad
 |e|\le C_1\bigl(x^{-1/2}+\sqrt{hv}+hv\bigr).                     \tag{1}
\]
The bound also holds after every fixed combination of derivatives in \(y,Z\), \(v\partial_v\) and \(h\partial_h\). The last two differentiate the independently displayed \(h,v\). Indeed the critical quartic rows \(x\) times a normal cubic and a pure normal quartic cost \(x^{-1/2}\) and \(x^{-1}\), respectively. The \(O(h)\) variations of the previously vanishing \(x^3\)-normal row cost \(h\sqrt x=\sqrt{hv}\). The next pure quartic correction costs \(h^2x=hv\). The \(x^2\) normal quadratic off-axis variations cost \(O(h)\), absorbed into (1). The cubic rows with at least one normal letter cost at most \(x^{-1/2}\), and lower rows are smaller. The finite monomials and smooth coefficient Taylor remainders give the stated derivative bounds, including the fixed free and Weyl terms.

Let \(\omega\) increase by \(d\omega/dt=x^{3/2}\) and write a prime for its derivative. At fixed angular variables put
\(\delta=(h x^{3/2})^{-1}=\sqrt h/v^{3/2}\).
Hamilton's equations in this clock are
\[
 \begin{split}
 h'&=-h\delta,\qquad v'=v(f_y-\delta),\\
 y'&=-3f-v f_v+\tfrac12 Z\cdot f_Z,\\
 Z'&=\sqrt{x}\,\mathbb J f_Z-\tfrac12 f_y Z .
 \end{split}                                                     \tag{2}
\]
For example \(\partial_\eta A=x^{5/2}f_y\), and in \(\partial_x A\) at fixed physical \(\eta,U\) the \(x\)-derivatives of \(y,Z\) are \(-y/(2x),-Z/(2x)\). The chain rule in \(y'\) cancels the resulting \(y f_y/2\). Here \(\mathbb J\) is the ordinary symplectic matrix on the three transverse pairs. The derivative of the full value of \(f\) has the exact simpler expression
\[
             f'=-3 f_y f+x^{-9/2}A_t .
\]
This follows from \(dA/dt=A_t\) along the Hamiltonian trajectory. In the same angular box the last term has size \(O(x^{-1/2})\) from the degree-four polynomial and is positive for large \(x\).

Define the transverse energy readout
\[
                 j(h,v,y,Z)=f(h,v,y,0)-f(h,v,y,Z).
\]
It equals \(B(Z)+O(e_*)\) on the angular box, where \(e_*=x^{-1/2}+\sqrt{hv}+hv\) is the bound in (1) without its constant. Its fast transverse term vanishes exactly since \(j_Z=-f_Z\). Also \(Z\cdot j_Z=2j+O(e_*)\). The remaining terms in its derivative use \(h\partial_hj,v\partial_vj,\partial_y j=O(e_*)\), and (2). On the bounded angular box this yields
\[
                   j'=-f_y j+O(e_*(1+\delta)).                 \tag{3}
\]
The angular cancellation uses the full actual polynomial and does not require separate transverse sign symmetries.

## Uniform passage across a fixed outer slab

Fix \(V_1\in(0,V_2)\). Let \(h_0\) be the precritical time distance at the launch. Fix a large constant \(L\) and launch at \(x=h_0^{-2/3}L\), so \(v=h_0^{1/3}L\) and \(\delta=L^{-3/2}\) initially. The launch conditions are
\[
 |h_0^{1/3}U|\le M,\qquad
       \eta/\sqrt{x}<0,\qquad |h_0^2 A(t,z)|\le M ,
                                                               \tag{4}
\]
within a fixed bounded angular box containing the negative \(y\) branch near \(-\sqrt{C/a}\). The angular-box condition can equivalently be imposed by taking the launch from a compact family of leading outward cubic-scale rays at \(X=L\). Its limiting transverse and energy bounds give (4) with a fixed enlargement of \(M\) for small \(h_0\). The initial estimates are \(j=O(M^2/L)+O(e_*)\), \(|f|\le M/L^3\), and \(y<0\). Take \(L\) large depending on these bounded data.

There is one uniform bootstrap on the interval ending at \(v=V_2\). On \(v\le V_2\), the leading scalar \(C-\kappa v\) is bounded away from zero. If \(j,f\) are small and \(e_*\) is small on the retained angular box, the identity
\(f=f(h,v,y,0)-j\)
bounds \(y^2\) both above and below away from zero. By the initial sign and continuity this places \(y\) in a fixed strictly negative compact interval. The same estimate \(j=B(Z)+O(e_*)\) bounds \(|Z|\) by a fixed small constant. Hence \(f_y=-2a y+O(e_*)\) is bounded above and below by positive constants. Take \(\delta\) initially smaller than half the lower one. Then \(v'/v\) is bounded above and below by positive constants, and \(\delta=\sqrt h/v^{3/2}\) decreases, since \(h\) decreases. In particular
\[
 \int\delta\,d\omega\le C L^{-3/2}.
\]
This keeps \(h/h_0\) between two fixed positive constants throughout, with the lower one arbitrarily close to one at large \(L\). At the same time \(x\) increases because \(d\log x/d\omega=f_y>0\). Therefore \(e_*\) is uniformly small for small \(h_0\), from the launch radius, \(h\le h_0\) and \(v\le V_2\). Equations (3) and the equation for \(f'\) have uniformly damped leading coefficients on this region. Variation of constants keeps \(|j|,|f|\) small, with bounds by their initial sizes plus the uniform small forcing. Choose the bootstrap margins larger than those bounds and use an angular box containing the resulting compact set strictly in its interior. By continuity the inequalities remain strict up to \(v=V_2\). The upper time bound for this passage in \(\omega\) is \(C\log(V_2/(h_0^{1/3}L))\), finite. The actual generator has smooth coefficients and bounded physical phase radius at each fixed \(h_0>0\) throughout this passage. Ordinary local continuation thus suffices.

Let \(\sigma=-\log h\) and define the physical scaled energy \(\mathfrak e=h^3A(t,z)\). On the fixed slab \(v\in[V_1,V_2]\) the positive lower and upper bounds on \(v'/v\) give angular duration bounded above and below by positive constants. Throughout the slab \(\delta=\sqrt h/v^{3/2}\) is comparable to \(\sqrt{h_0}\). Since \(d\sigma/d\omega=\delta\), the duration in \(\sigma\) is comparable to \(\sqrt{h_0}\). The exact energy identity is
\[
                  \frac{d\mathfrak e}{d\sigma}
                                 =-3\mathfrak e+h^4 A_t .
\]
On the entire passage \(h^4 A_t\ge -D h^4\). On the slab \(x=v/h\) with fixed \(v\ge V_1\), the drift inequality gives \(h^4 A_t\ge c>0\) for small \(h_0\). The total log-time duration before the slab is bounded by \(CL^{-3/2}\), as above, and the initial energy satisfies \(|\mathfrak e|\le M h_0\). Integrate the identity with the factor \(e^{3\sigma}\). The positive slab contribution dominates the \(O(h_0)\) initial term and the \(O(h_0^4)\) possible negative drift before the slab. In particular at its exit,
\[
                       \mathfrak e\ge c'\sqrt{h_0}.
\]
The gain across this slab also has an upper bound on the same scale. On the retained angular box, \(|z|\le Cx\) for \(x\ge1\), so bounded polynomial coefficients give \(|h^4A_t|\le C v^4\). Since \(d\sigma/d\omega=\sqrt h/v^{3/2}\) and \(dv/d\omega\ge c v\), the integral of \(v^4\) in log time from the launch through the slab is at most \(C\sqrt{h_0}\int_{v_{\rm launch}}^{V_2} v^{3/2}\,dv\). The energy identity therefore gives \(\sup|\mathfrak e|\le C\sqrt{h_0}\) on the whole passage. On the slab, \(\partial_\sigma\mathfrak e\) is consequently bounded above and below by positive constants for small \(h_0\). Its net gain from \(V_1\) to \(V_2\) is between two positive constants times \(\sqrt{h_0}\).

All constants are uniform in the stated bounded launch data and independent of sufficiently small \(h_0\). A scalar addition making \(A_t\) nonnegative after the optional drift normalization does not affect the Hamiltonian rays. The proof needs only its displayed lower bound. No identification of the long-time trapped trajectory or the quantum image of these rays is required for this passage estimate.

## Replay

The mpmath replay reconstructs the full physical quartic and lower Weyl rows from the pinned cubic-scale sources. It applies the normalized analytic drift clock with discount \(10^6\). Eighteen high-precision coefficient evaluations check the angular chain rule, fast transverse bracket cancellation, and actual outward drift at a representative cubic launch radius and at two fixed slab radii. The minimum sampled \(h^4 A_t/v^4\) on the slab is about \(2.78935\cdot10^{-6}\). The uniform passage and gain follow from the written differential estimates.

```sh
python ch39-radiation-four-standing-classical-capture.py \
  --cubic-scale ../radiation-four-standing-cubic-scale/ch39-radiation-four-standing-cubic-scale.py \
  --incoming ../radiation-four-standing-incoming-loss/ch39-radiation-four-standing-incoming-loss.py \
  --frozen ../radiation-four-standing-frozen-channels/ch39-radiation-four-standing-frozen-channels.py \
  --threshold ../radiation-four-standing-threshold/ch39-radiation-four-standing-threshold.py \
  --root-seed ../radiation-four-standing-threshold/root-seed.json \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py
```
