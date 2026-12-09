# Retarded exchange and the longevity of a collective excitation

Three point quadrupole transitions with matched moments at \(z=-D,0,D\) exhibit two different radiative scales. The optimal initial single-excitation rate is asymptotic to \(20(kD)^4/1323\). Including the real part of the gravitational interaction gives an untuned array whose slowest exponential decay mode has a rate asymptotic to \(22(kD)^2/21\). A specific shift of the middle transition restores the quartic modal decay. [Initial emission rate](README.md#a-single-shared-rotor-excitation-and-collective-graviton-emission)

## One retarded coupling fixes exchange and radiation

Keep the preceding effective rotor transition, common final record and axial geometry. The prepared excitation remains in the aligned \(m=+2\) sector under the assumed axial symmetry. Write \(y=\omega D/c\) and let \(\Gamma_0=2G_N\omega^5\|Q_{ge}\|^2/(5\hbar c^5)\) be the isolated quadrupole population-decay linewidth in angular-frequency units. The transverse STF curvature kernel is the same for the circular transition as for the real transverse quadrupole under conjugate contraction. Axial rotations and reflections make its restriction to the two-dimensional transverse STF space a scalar. The dimensionless retarded coupling for that contraction is

\[
Z(y)=\frac{5}{4y}e^{iy}\left(1+\frac{2i}{y}-\frac{3}{y^2}
-\frac{3i}{y^3}+\frac{3}{y^4}\right),
\qquad J(y)=-\operatorname{Re}Z(y),\qquad A(y)=2\operatorname{Im}Z(y).
\]

The tidal interaction energy is \(c^2 Q^{ij}R_{0i0j}/2\) in the curvature convention of the retarded-source calculation. Combining that transfer with the isolated decay normalization gives the off-diagonal frequency coupling \(-\Gamma_0 Z(y)\). The imaginary part agrees with the independent on-shell integral \(A(y)=\int_{-1}^1p(\mu)\cos(y\mu)\,d\mu\), where \(p(\mu)=5(1+6\mu^2+\mu^4)/32\). The near-zone real part includes the conservative \(D^{-5}\) resonance interaction, with \(y^5 J(y)\to-15/4\). [Retarded curvature and on-shell relation](../interior-clock-mass/tt-retarded-tidal.md) · [Resonance interaction in linearized quantum gravity, Eqs. 31–34](https://doi.org/10.1140/epjc/s10052-020-8375-y)

In the common-carrier rotating-wave, weak-coupling Markov model at zero temperature, the single-excitation amplitudes obey

\[
\dot{\mathbf c}=-i\Gamma_0 K\mathbf c,\quad
K=H-\frac{i}{2}G,\quad
H=\begin{pmatrix}0&j&j_2\\j&\delta&j\\j_2&j&0\end{pmatrix},\quad
G=\begin{pmatrix}1&a&b\\a&1&a\\b&a&1\end{pmatrix},
\]

where \(a=A(y)\), \(b=A(2y)\), \(j=J(y)\), \(j_2=J(2y)\). Both endpoints share a loaded diagonal frequency removed in the rotating frame. The middle frequency differs by \(\Gamma_0\delta\). The damping Gram is positive definite at distinct sites for positive \(y\). Since the radiative jumps take the system to the common ground state, the unnormalized excited-state amplitudes also describe its unconditional surviving population \(\|\mathbf c(t)\|^2\). For any right eigenvector \(Kv=\lambda v\), its dimensionless exponential population-decay rate is

\[
-2\operatorname{Im}\lambda=\frac{v^\dagger Gv}{v^\dagger v}.
\]

The instantaneous rate from a general state is the same Rayleigh quotient, with its amplitude vector changing over time under \(K\). The slowest eigenmode therefore depends on the real exchange as well as on the damping Gram. [Weak-field open-system framework](https://arxiv.org/abs/1701.04122)

## Untuned and tuned modes

Reflection leaves the odd excitation \((1,0,-1)/\sqrt2\) invariant, with exact normalized rate \(1-b\sim(22/21)y^2\). On the even subspace use the ordered basis \(((1,0,1)/\sqrt2,(0,1,0))\). Then

\[
H_e=\begin{pmatrix}j_2&\sqrt2j\\\sqrt2j&\delta\end{pmatrix},
\qquad
G_e=\begin{pmatrix}1+b&\sqrt2a\\\sqrt2a&1\end{pmatrix}.
\]

For \(\delta=0\), as \(y\to0^+\), \(j_2/j\to1/32\), \(|j|\to\infty\), and \((H_e-iG_e/2)/j\) tends to

\[
L=\begin{pmatrix}1/32&\sqrt2\\\sqrt2&0\end{pmatrix}.
\]

The two eigenvalues of \(L\) are simple. The normalized right eigenvectors of the scaled complex matrix converge, up to phase, to the corresponding real eigenvectors of \(L\). The limiting damping matrix is \(G_{e,0}=(\sqrt2,1)^{\mathsf T}(\sqrt2,1)\). Write \(t=1/32\) and \(M=2L-tI\). The two rank-one spectral projectors of \(L\) are \((I\pm M/\sqrt{t^2+8})/2\). Taking their trace against \(G_{e,0}\) gives the limiting decay rates

\[
r_\pm\to\frac12\left(3\pm\frac{t+8}{\sqrt{t^2+8}}\right)
=\frac12\left(3\pm\frac{257}{\sqrt{8193}}\right).
\]

The lower even-mode limit is approximately \(0.0803488>0\). Thus for sufficiently small positive \(y\) the slowest untuned modal rate is the odd rate. It exceeds the quartic initial-emission minimum by a factor that grows in proportion to \(y^{-2}\).

Direct multiplication shows that the even matrices commute precisely when \(a(j_2-\delta)=bj\). For \(a\ne0\), choosing

\[
\delta_* =j_2-\frac{b}{a}j
\]

makes \(H_e\) a scalar shift of \((j/a) G_e\). The complex generator now has the same even eigenvectors as the damping Gram and the lower even rate is

\[
g_d=\frac{2(1+b-2a^2)}{2+b+\sqrt{b^2+8a^2}}
\sim\frac{20}{1323}y^4.
\]

It is the slowest mode for sufficiently small positive \(y\). The required relative frequency shift obeys \(\delta_*/j\to-31/32\). This requires a large shift compared with the isolated radiative linewidth and a small shift compared with the carrier for the rotating-wave model to apply.

## Accuracy of the central frequency

Let \(r=(\delta-\delta_*)/j\) be the error in units of the signed nearest-neighbor exchange. Denote the upper and lower even Gram rates by \(g_b,g_d\), and the corresponding normalized real eigenvectors by \(u_b,u_d\). Their limits are \(u_b\to(\sqrt2,1)/\sqrt3\) and \(u_d\to(1,-\sqrt2)/\sqrt3\), with \(g_b\to3\) and \(g_d\to0\). In this basis the tuned scaled generator is diagonal. The offset adds \(rP\) to \(K_e/j\), where \(P=U^{\mathsf T}mm^{\mathsf T}U\), \(U=(u_b,u_d)\), and \(m=(0,1)^{\mathsf T}\) is the unit middle-site coordinate. In particular \(P_{bd}\to-\sqrt2/3\).

Let \(\lambda/j\) denote the shifted eigenvalue tending to the tuned dark eigenvalue of \(K_e/j\). As \(y\to0^+\), \(r\to0\), the gap between its limiting value and the bright diagonal entry tends in magnitude to \(3\). In the bright and dark basis let \(\xi=v_b/v_d\) denote the component ratio of this shifted right eigenvector. The first row of its eigenvalue equation gives the exact ratio

\[
\xi=\frac{-rP_{bd}}{(h_b-ig_b/2)/j +rP_{bb}-\lambda/j},
\]

where \(h_b\) is the tuned bright exchange eigenvalue. The denominator tends to \(3\). The Rayleigh identity gives the shifted lower even rate \(g_d^{\rm shift}\), with

\[
g_d^{\rm shift}-g_d=(g_b-g_d)\frac{|\xi|^2}{1+|\xi|^2},
\qquad
\lim_{y\to0^+,\ r\to0,\ r\ne0}
\frac{g_d^{\rm shift}-g_d}{r^2}=\frac{2}{27}.
\]

The same excess has an exact algebraic expression. Put \(x=j_2-\delta\), \(p=x^2+8j^2\) and \(q=b^2/4+2a^2\) for the following scalar calculation. Write a square root of the even complex discriminant as \(u+iv\). Its square is \(p-q-i(bx+8aj)\), so \(u^2=p-q+v^2\) and \(2uv=-(bx+8aj)\). Substituting these identities gives

\[
(q-v^2)(p+v^2)=pq-\frac{(bx+8aj)^2}{4}=2(ax-bj)^2.
\]

The lower even Gram rate is \((2+b)/2-\sqrt q\), while the smaller of the two modal rates is \((2+b)/2-|v|\). For \(p,q>0\) the identity therefore rationalizes their difference as

\[
g_d^{\rm shift}-g_d=\frac{2(ax-bj)^2}{(p+v^2)(\sqrt q+|v|)}.
\]

This expression also shows that the lower even modal rate attains the damping minimum precisely when the commutator vanishes. In the detuning regime \(r=(\delta-\delta_*)/j\to0\), \(x/j\to1\) and the defect is \(-ajr\). Consequently \(p/j^2\to9\), \(q\to9/4\) and \(|v|\to3/2\), yielding the same leakage coefficient \(2/27\).

In particular if \(r=C y^2\) with fixed \(C\), the limiting quartic coefficient becomes \(20/1323+2C^2/27\), which still lies below the odd rate at sufficiently small \(y\). An error \(r=o(y^2)\) preserves the original coefficient. These statements concern the exponential modes. An initial superposition of modes can exhibit transient interference.

## Numerical replay and model range

At seven spacings between \(y=10^{-1}\) and \(10^{-5}\), the replay solves the complex even characteristic equation using 100-digit decimal arithmetic. It verifies the eigenvector residuals, the discriminant identity and rationalized linewidth excess, and independently evaluates each decay rate through the damping Rayleigh quotient. The overlap uses the exact angular moments from the preceding emission experiment. Computing it by the imaginary part of the retarded transfer provides a separate comparison. For both signs of the tuning error \(r=\pm3y^2\), and for the paths \(r=y^3,y\), it evaluates the relative-detuning leakage against the stated limiting coefficient.

| \(y\) | Untuned modal minimum/\(y^2\) | Tuned modal minimum/\(y^4\) | \((g_d^{\rm shift}-g_d)/r^2\), \(r=3y^2\) |
|---:|---:|---:|---:|
| 0.1 | 1.04518768493 | 0.0151449059571 | 0.0745615086143 |
| 0.01 | 1.04759470924 | 0.0151174354495 | 0.0740790117179 |
| 0.001 | 1.04761880423 | 0.0151171607491 | 0.0740741234567 |
| 0.00001 | 1.04761904759 | 0.0151171579746 | 0.0740740740790 |

Run **python3 ch39-collective-graviton-exchange.py** from this directory.

The asymptotics are within the stated common-carrier point model. Distinct source sizes must remain small relative to \(D\) and \(c/\omega\). A physical small-\(y\) family must keep \(\Gamma_0|j|,\Gamma_0|\delta|\ll\omega\) and keep the loaded evolution slow compared with propagation and reservoir correlation times. In particular \(\Gamma_0/\omega=o(y^5)\) gives the required separation from the carrier in the point-model limit. Frequency-dependent coupling, finite source size, background static frequency shifts, environmental records and other linewidths require independent calibration if one seeks accuracy at the quartic scale. A distinguishable recoil record or material loss can add a floor. The model predicts a measurable splitting, required shift and modal linewidth under these conditions, while the derivation of this dynamical law from the world operator remains open.
