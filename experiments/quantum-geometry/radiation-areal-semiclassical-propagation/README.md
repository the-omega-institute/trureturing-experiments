# Physical-time semiclassical packets for the reciprocal areal Hamiltonian

The reciprocal coherent quantization of the finite-mode exact material areal Hamiltonian has localized packet dynamics on the physical semiclassical time scale. Along each compact classical trajectory, a displaced metaplectic packet with an explicit ordering-dependent scalar phase approximates the quantum propagator in norm with error \(O(\sqrt{\hbar})\) on a fixed time interval. The construction places the comparison packet in the actual reciprocal operator domain by applying the bounded inverse resolvent to an explicit Hilbert vector.

## Setting and statement

Use the smooth fixed-rest-law homogeneous material area prescription in the global Darboux chart \(q=\log(R/R_*)\), \(P=Ru\), where \(R=-W>0\). Take both profiles in one fixed nonzero finite-dimensional real space of trigonometric polynomials, using an orthonormal real basis for the spatial integral. The resulting canonical coefficient vector is \(z=(q_1,\ldots,q_m,P_1,\ldots,P_m)\). The exact positive Hamiltonian is
\[
 H(t,z)=\mathcal H(t)\int\left[R+
                 \frac{3M^2 V}{R}\mathcal E(j)\right]dx ,
 \qquad V=a^3e^{3u/2},\quad u=P/R,\quad
 j=\frac{R}{ae^{3u/2}}\left(\tfrac23q_x-u_x\right).
\]
Here the marked rest-energy law is fixed. Its normal energy \(\mathcal E\) is smooth in \(j\) and in the positive rest energy on each finite phase point, by the strictly monotone constitutive relation. On every compact strictly expanding reference interval \(I\), assume the reference coefficients are smooth with \(a,\mathcal H>0\). The identities for \(j/m_0\) and \(Vm_0\) give
\[
 H(t,z)=\mathcal H(t)[F_1(z)+a(t)^2F_2(z)],\qquad F_1,F_2>0 .
\]
Consequently \(|\partial_t^j H|\le C_j H\) on \(I\) for \(j=1,2\), uniformly in phase space. Define
\[
 b(t,z)=(1+H(t,z))^{-1},\quad
 B_\hbar(t)=\operatorname{AW}_\hbar(b(t)),\quad
 K_\hbar(t)=B_\hbar(t)^{-1}-1 .
\]
The reciprocal construction gives a nonnegative self-adjoint operator with a dense common form domain for fixed \(\hbar>0\), the time-Lipschitz relative form estimates, and its unitary frozen-product evolution. Use \(U_\hbar(t,s)\) for that evolution with generator \(K_\hbar(t)/\hbar\). [Reciprocal quantization](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

Take the standard oscillator coherent metric on the coefficient coordinates, so the Weyl symbol of \(\operatorname{AW}_\hbar(f)\) for a polynomial \(f\) is \(e^{\hbar\Delta_z/4}f\). The symplectic matrix governing the coefficient Hamiltonian equations is
\[
 J=\begin{pmatrix}0&1_m\\-1_m&0\end{pmatrix},
 \qquad \dot z_t=J\nabla H(t,z_t).
\]
Assume a classical trajectory \(z_t\) exists throughout \(I\) with compact image. Set \(H_0(t)=H(t,z_t)\), \(g(t)=\nabla_z H(t,z_t)\), \(G(t)=D_z^2 H(t,z_t)\), \(b_0(t)=(1+H_0(t))^{-1}\), and
\[
 c(t)=\frac14\operatorname{tr}G(t)
                    -\frac{b_0(t)}2|g(t)|^2 .                    \tag{1}
\]
A fixed linear canonical coherent-state normalization gives the same result with all these coordinate derivatives taken in its normalized canonical chart.

Let \(\mathsf Z_\hbar=(x,-i\hbar\partial_x)\) on \(L^2(\mathbb R^m)\), and let \(\mathcal T_{\hbar,z_t}\) be the unitary displacement and scaling
\[
 (\mathcal T_{\hbar,z_t}f)(x)=
  \hbar^{-m/4}e^{iP_t\cdot(x-q_t/2)/\hbar}
                    f((x-q_t)/\sqrt{\hbar}).
\]
For any fixed Schwartz profile \(f_s\), define \(f_{t,s}\) by the unit-scale quadratic Weyl evolution
\[
 i\partial_t f_{t,s}
        =[\tfrac12\mathsf Z_1^{\mathsf T}G(t)\mathsf Z_1+c(t)]^w f_{t,s},
 \qquad f_{s,s}=f_s .
\]
The quadratic operator is Weyl ordered. Its metaplectic part is the quantization of the linearized classical flow \(\dot L_t=JG(t)L_t\). It maps the Schwartz space to itself, with bounded Schwartz seminorms on \(I\), since the symplectic path and its continuous metaplectic lift lie in compact sets. Set
\[
 S(t,s)=\int_s^t
       \left[\tfrac12(P_r\cdot\dot q_r-q_r\cdot\dot P_r)-H_0(r)\right]dr,
 \qquad
 \chi_\hbar(t)=e^{iS(t,s)/\hbar}\mathcal T_{\hbar,z_t}f_{t,s}.
\]
Then, uniformly for \(t\in I\),
\[
 \left\|U_\hbar(t,s)\mathcal T_{\hbar,z_s} f_s
                      -\chi_\hbar(t)\right\|
                         \le C_{I,z,f_s}\sqrt{\hbar}.             \tag{2}
\]
The conclusion uses the exact reciprocal operator evolution. It applies to any Schwartz input envelope, including the oscillator vacuum, finite Hermite envelopes and fixed squeezed envelopes.

## Global classical trajectories for mean-zero modes

If the profile space is mean-zero, the compact-trajectory hypothesis holds for every classical solution on every compact expanding reference interval. The exact energy lower bounds supply \(H(t,z)\ge c_I\int e^qdx\) and \(H(t,z)\ge c'_I\int \exp(Pe^{-q}/R_*-q)dx\). For a divergent sequence of mean-zero \(q\)-coefficients, normalize \(q\) to unit norm and pass to a uniformly convergent subsequence. Its nonzero mean-zero limit is strictly positive on a spatial interval of positive length, so the first integral diverges. Therefore each energy sublevel has bounded \(q\). Once \(q\) is bounded, the same normalization of unbounded mean-zero \(P\) gives a fixed interval of positive normalized \(P\), and \(e^{-q}\) has a positive uniform lower bound there. The second integral then diverges. This proves uniform compactness of energy sublevels on \(I\).

Along a classical solution, symplectic cancellation gives \(\frac{d}{dt}H(t,z_t)=\partial_tH(t,z_t)\). The uniform relative time derivative bound therefore controls \(H\) both forward and backward by Gronwall. The smooth finite-dimensional vector field extends the solution across any finite endpoint within \(I\), because the phase points stay in one compact sublevel. Thus (2) holds throughout \(I\) in this mean-zero case. Spaces with constants are covered by the original compact-trajectory statement.

## Local Taylor expansion of the bounded inverse resolvent

For \(\mathcal T_t=\mathcal T_{\hbar,z_t}\) and \(f\) a unit-scale Schwartz function, coherent covariance gives
\[
 \mathcal T_t^*B_\hbar(t)\mathcal T_t
       =\operatorname{AW}_1\big(b(t,z_t+\sqrt{\hbar}\,z)\big).
\]
Let \(b_1(t,z)=\nabla_z b(t,z_t)\cdot z\) and \(b_2(t,z)=\tfrac12 z^{\mathsf T}D_z^2 b(t,z_t)z\). The exact norm expansion on uniformly Schwartz families is
\[
 \mathcal T_t^*B_\hbar(t)\mathcal T_t f
    =\big[b_0+\sqrt{\hbar}\, b_1^w
                         +\hbar\,\operatorname{AW}_1(b_2)\big]f
                   +O(\hbar^{3/2}).                               \tag{3}
\]
Indeed the coherent-state isometry and its adjoint imply
\[
 \|\operatorname{AW}_1(r)f\|
       \le \|r\,\mathcal C_1 f\|_{L^2(d\mu)} .
\]
On \(|z|\le r_0/\sqrt{\hbar}\) a local Taylor remainder around the compact trajectory is bounded by \(C\hbar^{3/2}|z|^3\), because the third spatial derivatives of \(b\) are bounded on a fixed compact tube. The coherent transform of a uniformly Schwartz family decays faster than every inverse power of \(|z|\), uniformly in \(t\). On the complementary region the bounded symbol \(b\) and its Taylor polynomial grow at most quadratically in the scaled phase point, so that region contributes \(O(\hbar^N)\) for any fixed \(N\). This proves (3) without any global bound on spatial derivatives of \(H\) or \(b\).

The relative time derivative bounds on \(H\) show that \(\partial_t b=-b^2\partial_t H\) and \(\partial_t^2 b\) are bounded uniformly on the whole phase space. In particular \(B_\hbar(t)\) is norm differentiable with derivative \(\operatorname{AW}_\hbar(\partial_t b)\). The constant-term Taylor expansion for this derivative is
\[
 \mathcal T_t^*\partial_t B_\hbar(t)\mathcal T_t f
             =(\partial_t b)(t,z_t) f+O(\sqrt{\hbar}),             \tag{4}
\]
where the derivative is at fixed phase point. The same coherent-transform argument proves (4), using the bounded first spatial derivatives of \(\partial_t b\) on the compact tube. Equation (4) does not differentiate the moving displacement.

## The ordering correction

Write \(h_1(t,z)=g(t)\cdot z\), \(h_2(t,z)=\tfrac12 z^{\mathsf T}G(t)z\). Differentiating the scalar reciprocal gives
\[
 b_1=-b_0^2 h_1,\qquad b_2=b_0^3h_1^2-b_0^2 h_2.
\]
For the unit-scale oscillator, \(\operatorname{AW}_1(h_1^2)=(h_1^w)^2+|g|^2/2\), and \(\operatorname{AW}_1(h_2)=h_2^w+\operatorname{tr}G/4\). These identities follow by convolving the quadratic Weyl symbol with the coherent Gaussian of covariance \(1/2\) in each canonical phase coordinate. The square of the Weyl operator of a real linear form has Weyl symbol \(h_1^2\), since the self Poisson bracket vanishes. Thus
\[
 \frac{(b_1^w)^2}{b_0^3}
   -\frac{\operatorname{AW}_1(b_2)}{b_0^2}
           =h_2^w+\frac14\operatorname{tr}G-\frac{b_0}2|g|^2
           =h_2^w+c.
\]
In particular multiplying the polynomial operators in (3) by
\[
 b_0^{-1}+\sqrt{\hbar}\,h_1^w+\hbar(h_2^w+c)
\]
cancels the entire order \(\sqrt{\hbar}\) and order \(\hbar\) terms. This derivation of (1) uses the bounded resolvent symbol and exact coherent ordering. It requires no calculation with an unbounded inverse on an asymptotic remainder.

## A packet with a small physical-time residual

In original coordinates define the full Taylor operator about the moving classical center by
\[
 Q_\hbar(t)=\left[H_0(t)+g(t)\cdot (z-z_t)
                  +\tfrac12 (z-z_t)^{\mathsf T}G(t)(z-z_t)\right]^w_\hbar
                       +\hbar c(t).
\]
The explicit displacement derivative is
\[
 i\hbar\, \mathcal T_t^*\dot{\mathcal T}_t
  =-\sqrt{\hbar}\,\dot P_t\cdot x
       +\sqrt{\hbar}\,\dot q_t\cdot(-i\partial_x)
       +\tfrac12(P_t\cdot\dot q_t-q_t\cdot\dot P_t).
\]
Hamilton's equations cancel the linear term in the displaced Schrödinger equation, and the action derivative cancels the constant term. The remaining equation is the unit-scale quadratic equation defining \(f_{t,s}\). Therefore
\[
 i\hbar\dot\chi_\hbar=Q_\hbar(t)\chi_\hbar .
\]
Here \(\chi_\hbar(t)\) belongs to the Schwartz space, with fixed scaled-envelope bounds. Define the actual graph-domain packet
\[
 \phi_\hbar=(1+Q_\hbar)\chi_\hbar,\qquad
 \psi_\hbar=B_\hbar\phi_\hbar,\qquad
 e_\hbar=\psi_\hbar-\chi_\hbar .
\]
By spectral inversion, \(B_\hbar\) maps every Hilbert input into \(D(K_\hbar(t))\), and
\[
 K_\hbar(t)\psi_\hbar=(1-B_\hbar)\phi_\hbar
                      =Q_\hbar\chi_\hbar-e_\hbar.                \tag{5}
\]
On the moving scaled envelope, \(1+Q_\hbar\) is precisely the polynomial factor tested above, hence (3) gives \(\|e_\hbar\|\le C\hbar^{3/2}\).

For clarity, the derivative estimate uses operators at fixed original coordinates before they are applied to the displaced packets. The derivative is
\[
 \dot e_\hbar=
   \dot B_\hbar(1+Q_\hbar)\chi_\hbar+B_\hbar\dot Q_\hbar\chi_\hbar
       +[B_\hbar(1+Q_\hbar)-1]\dot\chi_\hbar.                     \tag{6}
\]
The scaled envelope of \((1+Q_\hbar)\chi_\hbar\), after dropping the unimodular global phase, is \((1+H_0)f_{t,s}+O(\sqrt{\hbar})\) in each Schwartz seminorm. Similarly the constant symbol of the fixed-coordinate derivative \(\dot Q_\hbar\) evaluated at \(z_t\) is
\[
 \dot H_0-g\cdot\dot z_t+\hbar\dot c
                       =\partial_t H(t,z_t)+\hbar\dot c .
\]
The other Taylor coefficients of \(\dot Q_\hbar\) are bounded and their scaled contributions have an explicit factor \(\sqrt{\hbar}\) or \(\hbar\). Thus \(\dot Q_\hbar\chi_\hbar\) has leading scaled envelope \((\partial_t H)(t,z_t)f_{t,s}\), with Schwartz remainder \(O(\sqrt{\hbar})\). Using (3) and (4), the leading terms of the first two summands in (6) cancel by
\[
       (\partial_t b)(t,z_t)(1+H_0)
                                 +b_0\,(\partial_tH)(t,z_t)=0.
\]
Their sum is \(O(\sqrt{\hbar})\) in norm.

The last summand of (6) requires the full degree-two cancellation. By the exact quadratic evolution, \(\hbar\dot\chi_\hbar=-iQ_\hbar\chi_\hbar\) is itself a displaced uniformly Schwartz family. Applying the product estimate following (3) to this family gives norm \(O(\hbar^{3/2})\) before division by \(\hbar\). Hence \(\|\dot e_\hbar\|\le C\sqrt{\hbar}\). Equations (5) and (6) now show
\[
 \|(i\hbar\partial_t-K_\hbar(t))\psi_\hbar(t)\|
       =\|i\hbar\dot e_\hbar+e_\hbar\|\le C\hbar^{3/2}.            \tag{7}
\]

The packets \(\psi_\hbar\) are Hilbert \(C^1\), and their instantaneous operator images (5) are Hilbert-continuous on \(I\) for each fixed \(\hbar\). The comparison is compatible with the common form-domain construction of \(U_\hbar\). To justify integrated residual control, pair \(\psi_\hbar\) with a backward trajectory of the frozen-product approximation with terminal input from the common form domain. On each frozen subinterval, the pairing derivative follows by spectral truncation in the frozen operator and the form identity for \(\psi_\hbar\), whose instantaneous form norm is bounded by its bounded Hilbert and graph norms. The discrepancy between the frozen and instantaneous forms is bounded by \(C\operatorname{mesh}(\pi)\) times these form norms and the uniform frozen-product form-energy bound. After integration and passage to the limit for fixed \(\hbar\) it vanishes. This proves the Duhamel residual estimate
\[
 \|\psi_\hbar(t)-U_\hbar(t,s)\psi_\hbar(s)\|
       \le \hbar^{-1}\int_{\min(t,s)}^{\max(t,s)}
                          \|(i\hbar\partial_r-K_\hbar(r))\psi_\hbar(r)\|\,dr .
\]
Density of terminal form-domain inputs gives the norm bound on the full Hilbert space. Unitarity and the estimates for \(\|e_\hbar(t)\|\) at both endpoints, together with (7), prove (2).

In particular the evolved normalized packet has weak semiclassical readouts concentrated at \(z_t\): for a bounded continuous phase-space test \(a(z)\), coherent covariance gives the limit \(a(z_t)\) for its anti-Wick expectation, by dominated convergence for the scaled packet. For a bounded smooth test with locally bounded first derivatives, the concentration error on the compact trajectory is \(O(\sqrt{\hbar})\) by the same local Taylor estimate and the norm error (2). The quadratic metaplectic envelope and the scalar phase (1) retain the physical-time information beyond that leading classical readout.

## Replay

The standard-library companion verifies the pinned reciprocal construction, the normalized first and second derivatives of the actual homogeneous areal energy, inverse-resolvent Taylor cancellation including the Gaussian trace correction, and a numerical coherent-integral diagnostic of the order-\(\hbar\) phase coefficient in the constant-mode model. The norm propagation estimate follows from the analytic graph-domain residual proof above.

For the constant-mode choice \(H=2e^q+3e^{P e^{-q}-q}\) at \((q,P)=(0,0)\), equation (1) gives \(c=7/6\). The replay integrates the coherent operator on the Taylor-operator action of the vacuum and reads its first six occupation coordinates. Across \(\hbar=2^{-5},2^{-6},2^{-7},2^{-8}\), the corrected projected errors divided by \(\hbar^{3/2}\) are approximately \(1.1213,1.1614,1.1828,1.1939\). Omitting the scalar correction gives a vacuum error divided by \(\hbar\) tending to \(-7/36\). The replay checks convergence under a refinement of the numerical integration mesh. These are finite projected diagnostics of the bounded-resolvent product, with the full Hilbert norm bound supplied by (3).

~~~sh
python3 -B ch39-radiation-areal-semiclassical-propagation.py
~~~

Use the optional `--source` argument to specify the pinned reciprocal experiment manuscript when it is outside the sibling layout.
