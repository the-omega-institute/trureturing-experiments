# The logarithmic correction required at an isotropic semiclassical endpoint

Consider the flat spatially compact FLRW metric with
\[
 a(t)=a_0t^{1/2}L_t^\gamma A(t^\nu),\qquad L_t=\log(t_0/t),\qquad \nu>0.
\]
Here \(A\) is smooth and positive at zero with \(A(0)=1\), and \(t>0\) is the proper time from the endpoint. The quantum source is a free minimally coupled real scalar of fixed mass in a fixed Hadamard state. Use the conserved Hadamard stress at a fixed mass scale and allow fixed finite curvature-squared couplings. The classical radiation and stiff scalar charge may both be present.

The trace equation forces \(\gamma=-1/720\) in this class. At this value the complete order-\(t^{-4}\) coefficient of the quantum stress vanishes. The criterion concerns the leading asymptotic equation.

## The rescaled local state

At \(t=\varepsilon\sigma\), use spatial coordinates \(x=(\varepsilon/a(\varepsilon))X\) and rescale the metric by \(\varepsilon^{-2}\). The expanded coordinate torus has side lengths proportional to \(a(\varepsilon)/\varepsilon\), which tends to infinity. The rescaled spatial scale is
\[
 a_\varepsilon(\sigma)=\frac{a(\varepsilon\sigma)}{a(\varepsilon)}
 =\sqrt{\sigma}\left(1-\frac{\log\sigma}{L_\varepsilon}\right)^\gamma
       \frac{A(\varepsilon^\nu\sigma^\nu)}{A(\varepsilon^\nu)}.
\]
On a fixed compact regular window it is smooth in the independent parameters \(L_\varepsilon^{-1}\) and \(\varepsilon^\nu\). The mass parameter becomes \(\varepsilon^2\mu^2\) in the equation. For the comparison state use the homogeneous pure Hadamard reference prepared by propagating from an auxiliary static past to a fixed regular slice. A massless homogeneous mode can be given independent normalized data.

The logarithmic-time normal form and the fourth-order WKB estimate for the diagonal power models apply when \(a(t)\) has this logarithmic factor. Indeed \(\partial_{\log t}\log(t/a)=1/2+O(L_t^{-1})\) is uniformly positive near zero, and the relative derivatives of the normal-form frequency obey the same bounds. On each scaled compact annulus of momentum \(P=|k|\varepsilon/a(\varepsilon)\), the limiting equation is the massless radiation oscillator. One can match the reference to the positive WKB branch at a large fixed scaled frequency, transfer on a compact interval in scaled time, and then increase the matching frequency. The integrated WKB error beyond the matching frequency tends to zero uniformly on the annulus. The limit is the normalized radiation mode \(e^{-2iP\sqrt{\sigma}}/\sqrt{2P\sigma}\), up to a constant phase for each mode. It is the conformal Minkowski vacuum on the limiting rescaled geometry.

For high \(P\), compare this exact rescaled preparation to a regular rescaled auxiliary preparation, made static with positive mass in its past and matching the physical rescaled equation before the window. The fourth-order WKB normalized mode coefficients differ by \(O(P^{-5})\) there after constant phase alignment. Hence the difference of their squared amplitudes after \(j\le 2\) scaled time derivatives is \(O(P^{j-6})\). For the stress comparison the corresponding bound is \(O(P^{-4})\). The auxiliary fixed-scale local Wick square, its first two derivatives, and the stress depend smoothly on the small parameters. This follows by localizing the common-past comparison to a fixed causal footprint in the regular spatial chart. Equal-time nonzero torus images tend to zero by the uniform momentum-symbol estimates on that slab. These are the local parametrix and image estimates used in the charged and diagonal calculations. [Parameter-dependent Hadamard propagation](https://arxiv.org/html/2508.00487v4)

The low-frequency comparison needs a weighted energy bound because the lattice is becoming dense at the same time. With \(U=a_0^{3/2}\chi\) for a single normalized coordinate mode, let \(\mathcal E=|\dot U|^2+(|k|^2/a^2+\mu^2)|U|^2\). On a small expanding interval,
\[
 \mathcal E'\ge -6H\mathcal E,\qquad H=\dot a/a.
\]
This follows from the exact oscillator identity for the derivative of \(\mathcal E\), since the negative derivative of the spatial frequency squared is bounded below by \(-2H\) times the total frequency squared. For large \(|k|\), set \(|k|h/a(h)=1\). Logarithmic-time WKB matching and transfer down to \(t=h\) give \(\mathcal E(h)\le C h^{-5/2}L_h^{-3\gamma}\). Therefore, for \(t\le h\),
\[
 \mathcal E(t)\le C h^{1/2}L_h^{3\gamma}t^{-3}L_t^{-6\gamma},\qquad
 |U(t)|\le C h^{1/4}L_h^{3\gamma/2}t^{-1/2}L_t^{-3\gamma}.
\]
For the second bound integrate the first derivative from \(h\) and use \(\int_t^h s^{-3/2}L_s^{-3\gamma}\,ds\le C t^{-1/2}L_t^{-3\gamma}\). The finitely many modes with matching time beyond the matching interval obey the energy and integrated-amplitude bounds individually, with fixed constants.

The multiplier converting \(U\) to the unit-normalized scaled mode is \(\varepsilon^{1/4} L_\varepsilon^{3\gamma/2} A(\varepsilon^\nu)^{3/2}\). Its squared amplitude and the terms in its first two scaled derivatives of the square are bounded by \(C (h/\varepsilon)^{1/2}(L_h/L_\varepsilon)^{3\gamma}\) in a fixed positive time window at small \(P\). The same estimate holds for the rescaled mode stress there. The mode equation and bounded scaled frequency justify the derivative bounds. For every small \(\eta>0\), adjusting the regular near-endpoint interval ensures that ratios of the fixed powers of the logarithms and the smooth factors are bounded by \(C_\eta(h/\varepsilon)^\eta\) when \(\varepsilon\le h\). Since \(P=(\varepsilon/h)^{1/2}(L_h/L_\varepsilon)^\gamma A(h^\nu)/A(\varepsilon^\nu)\), the small-momentum majorant can be taken as \(C P^{-(1/2+\eta)/(1/2-\eta)}\), whose power is less than three for small \(\eta\). The scaled ball count is bounded by a constant times its Euclidean volume for radii at least a fixed multiple of the lattice spacing. Shell summation and the individual finitely many low modes then give uniform integrability. The bounded region where \(h\) and \(\varepsilon\) are comparable follows by transfer on a bounded logarithmic-time interval.

These estimates justify convergence at fixed scaled renormalization mass. The scaled Wick square converges in \(C^2\) on each positive window to zero. Its limiting conformal-vacuum Wick square is proportional to scalar curvature and the radiation model has \(R=0\). The fixed-scale rescaled spatial stress has a rotation-invariant limit because its continuum covariance, curvature and momentum measure have this invariance. For a different fixed Hadamard state the difference of the differentiated two-point functions is propagated from jointly rapidly decaying fixed-slice Fourier data. The same energy bound applied at a fixed small slice gives a physical stress difference \(O(t^{-3}L_t^{-6\gamma})\) uniformly in space. It also gives a rescaled Wick-square difference \(O(\varepsilon L_\varepsilon^{-6\gamma})\) in \(C^2\) on the window, using the integrated-amplitude bound. [Conformal Wick square, Lemma 2.5](https://arxiv.org/abs/0806.0803)

## Stress at the physical renormalization scale

At fixed scaled mass scale the limiting scaled trace equals \(\hbar/(3840\pi^2)\) at \(\sigma=1\). The trace contribution \(-\frac12\Box\langle\phi^2\rangle\) vanishes in the limit by the \(C^2\) control. The mass term also tends to zero. The curvature term uses \(R_{abcd}R^{abcd}-R_{ab}R^{ab}=3/(4\sigma^4)\) at radiation powers. To return to the original physical mass scale \(M\), evaluate the rescaled stress at the Hadamard scale \(\varepsilon M\). This applies the full stress scale change, including its derivative terms. In the inverse-metric curvature convention used in the diagonal calculation its trace contribution in physical variables is
\[
 \frac{\hbar}{96\pi^2}\log(1/t)\,\Box R
\]
at \(t=\varepsilon\), up to subleading terms involving the mass. This follows from the trace \(\Box R/12\) of \(E_{R^2}/120+E_{R_{ab}R^{ab}}/60\). A change of the reference time inside the logarithm only changes a term proportional to \(\Box R\). [Hadamard trace and scale coefficients, equations (80), (82), (109) and (143)](https://arxiv.org/html/gr-qc/0512118)

For the logarithmic scale factor, differentiating gives
\[
 H=\frac1t\left(\frac12-\frac{\gamma}{L_t}+O(t^\nu)\right),\qquad
 R=\frac{1}{t^2}
      \left(-\frac{6\gamma}{L_t}
                +\frac{6(2\gamma^2-\gamma)}{L_t^2}+O(t^\nu)\right).
\]
With \(\Box R=-\ddot R-3H\dot R\), this gives \(t^4 L_t\Box R\to18\gamma\). Thus the physical quantum trace satisfies
\[
 t^4\langle T^\mu{}_\mu\rangle \longrightarrow
 \tau_0=\frac{\hbar}{3840\pi^2}(1+720\gamma).
\]
Fixed finite local curvature-squared traces are \(O(t^{-4}/L_t)\). The Einstein trace and the classical matter also vanish upon multiplication by \(t^4\), including the stiff density \(O(t^{-3}L_t^{-6\gamma})\). Hence the semiclassical trace equation requires \(\tau_0=0\).

For the homogeneous reference write its physical energy density as \(\rho\) and the mean of its three principal pressures as \(P_{\rm av}\). By conservation,
\[
 (a^4\rho)'=-Ha^4\langle T^\mu{}_\mu\rangle,\qquad
 3P_{\rm av}=\langle T^\mu{}_\mu\rangle+\rho .
\]
Integrating from a fixed regular slice toward zero and using \(\int_t^{t_*}s^{-3}L_s^{4\gamma}\,ds\sim t^{-2}L_t^{4\gamma}/2\) gives \(t^4\rho\to\tau_0/4\) and \(t^4P_{\rm av}\to5\tau_0/12\). The integrated \(o(t^{-4})\) error in the trace contributes \(o(t^{-4})\) to the energy by the same integral estimate. The fixed-scale limiting pressures agree in all directions, and the geometric scale-change tensor is isotropic. Thus the principal pressures have the same leading coefficient even for unequal spatial periods. The smooth state-difference estimate gives the same limits in an arbitrary fixed Hadamard state.

The full fixed finite curvature-squared tensors are \(O(t^{-4}/L_t)\) here. In flat FLRW the Ricci-squared variation is one third of the scalar-curvature-squared variation, by conformal flatness and the four-dimensional Gauss–Bonnet variation. The scalar-curvature-squared variation is linear in either \(R\), \(R^2\), or two derivatives of \(R\). At \(\gamma=-1/720\) all order-\(t^{-4}\) terms vanish. The next order is needed to decide whether the fixed-coupling equations admit a self-consistent solution with this endpoint.

## Replay

Run the companion in a checkout containing the neighboring diagonal endpoint experiment. It verifies the pinned source and checks the asymptotic curvature and conservation coefficients. [Diagonal endpoint proof](https://github.com/the-omega-institute/trureturing-experiments/blob/58a3ba63cd08f3d717126cf875cff2cf8a8d4f35/experiments/quantum-geometry/radiation-diagonal-power-law-obstruction/README.md)

~~~sh
python3 -B ch39-radiation-log-corrected-endpoint.py
~~~
