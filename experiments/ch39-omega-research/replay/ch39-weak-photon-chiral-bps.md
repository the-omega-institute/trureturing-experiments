# The light vector, the standard photon and the chiral kernels at fixed weak flux

Fix the unit-volume \(1:3\) product metric, the weak determinant connection of degree three on \(X=T^2_{13}\), and the three-section theta flavor vortex on \(T^4\). Use the published additive Yang–Mills–Higgs and flavor action with minimally coupled Dirac probes. For fixed \(\beta=\lambda_H-g^2/4>0\), every sufficiently small positive \(\delta=2\lambda_Hv^2-3\pi\) has the five continuum chiral kernel pairs \((18,0),(6,0),(9,0),(9,0),(3,0)\). The lightest color-singlet electroweak vector is massive at every such \(\delta\). Its squared mass is first order in \(\int |H|^2\). The three traceless weak directions remain at the internal magnetic-holonomy scale as \(\delta\) tends to zero. At the critical quartic coupling there is a different branch with an exactly massless standard photon and the same probe kernels. Its charged vectors have an internal-scale gap. [Fixed determinant and weak action](ch39-central-weak-vortex.md) · [Chiral gap on the same minima](ch39-broken-weak-higgs-five-kernels.md) · [Phase diagram](ch39-weak-phase-diagram.md)

## A lower bound on the condensate required by a photon

Write \(b=3\pi\), \(n=|H|^2\), \(N=\int n\), \(T_H=HH^\dagger-nI/2\), and \(R_{13}=F^W_{13}-bI+g^2T_H\). Use \(D=d-ia\) and a physical orthonormal frame. The known square completion reads
\[
E-E_0=\frac{\|R\|_2^2}{2g^2}+\|(D_1+iD_3)H\|_2^2+\|D_2H\|_2^2+\|D_4H\|_2^2-\delta N+\beta\int n^2 ,
\]
where \(R\) has the other curvature components of the fixed determinant model. In the local two-derivative reduction an external transverse zero mode must be parallel and annihilate \(H\), since its internal gradient and scalar terms are positive squares. In the color-singlet sector of \(S(U(3)\times U(2))\) a nonzero Hermitian generator \(T\) acts on \(W\), and its color block is \(-\operatorname{tr}(T)I_3/3\). With \(H\ne0\) one eigenvalue of \(T\) must vanish, and the two parallel spectral projections give \(W=K\oplus L\), \(H\in\Gamma(K)\). Conversely such a parallel splitting supplies the standard generator \(T=P_L\), with color action \(-I_3/3\). This is \(T_3+Y\) with the charged weak line placed first. The broken, independent flavor circle contributes no generator since the selected charge-three condensate is nowhere zero. [Parallel photon criterion and flux window](ch39-photon-flux-window.md)

Let \(f=2\pi d=\int_X F^K_{13}\) on each unit-area slice, \(d\in\mathbb Z\). For a parallel \(K\), \(R_{13}\) is diagonal on this splitting with opposite entries. Its entry along \(K\) has average \(f-b+g^2N/2\). If \(E\le E_0\) and \(\beta\ge0\), Jensen's inequality and the completed square give
\[
\frac{(f-b+g^2N/2)^2}{g^2}\le\delta N-\beta N^2.
\]
Because \(|f-b|=\pi|2d-3|\ge\pi\), this implies
\[
\pi\le g^2N/2+g\sqrt{\delta N-\beta N^2},
\qquad
g^2 N\ \ge\ (\sqrt{\delta+2\pi}-\sqrt\delta)^2 .
\]
In particular the dimensionless condensate \(g^2N\) has lower limit at least \(2\pi\) for any sequence of photon-bearing minima with \(\delta\downarrow0\). At fixed \(\beta>0\) the same completion gives \(N\le\|n\|_2\le\delta/\beta\). Put \(\delta_{\rm Q2}=1/102400000\) from the published Dirac estimate. Throughout
\[
0<\delta\le\min(\delta_{\rm Q2},\ \pi\beta/g^2)
\]
the right hand side of the first photon inequality is at most \(\pi/2+\sqrt{\pi\delta}<3\pi/4\). Thus every minimum in this explicit nonempty interval has the five stated probe kernels and lacks a massless standard photon. The proof uses the actual magnetic energy of the minimum and permits zeros of \(H\) on \(K\). The necessary window in the earlier photon analysis can further restrict the finite-condensate region.

## The mass of the light vector

Use canonical separation on the product background with the ordinary local two-derivative kinetic terms. Write a color-singlet electroweak generator as \(X=xI+Y\), with \(Y\) traceless Hermitian. Its kinetic norm is \(\|X\|_{\rm kin}^2=c_0\|x\|_2^2+c_1\|Y\|_{2,\rm HS}^2\), where \(c_0,c_1>0\) are the fixed central and traceless kinetic weights and \(c_0\) includes the color trace constraint. The mass form is
\[
\mathcal M(X)=c_0\|dx\|_2^2+c_1\|D_A Y\|_{2,\rm HS}^2+\|XH\|_2^2 .
\]
In these conventions the fixed weak action gives \(c_1=1/(2g^2)\). This is a reduction of the transverse quadratic form, whose gauge terms arise from \(F_{\mu i}\) and scalar term from \(D_\mu H\). The ordinary color generators and the independent flavor vector are outside this sector.

Every four-dimensional weak minimum has vanishing mixed and spectator curvature and \(D_2H=D_4H=0\), by the slice minimization. For \(\delta>0\) it has \(H\ne0\). Spectator holonomies are conjugate along \(X\) by the mixed curvature equation and are in \(SU(2)\) by the fixed determinant. At any point with \(H\ne0\) they fix a nonzero vector. Its stabilizer in \(SU(2)\) is the identity. Thus the spectator holonomies are trivial and parallel transport supplies a product gauge. At fixed \(g,\beta>0\) the completed square gives \(\|F^W_{13}-bI\|_2=O(\delta)\). The two-dimensional compactness used for existence gives convergence in \(L^4\), modulo determinant-preserving gauges and subsequences, to a connection of central curvature. Its two special-unitary transition matrices after removing the prescribed central potential anticommute. Each is a unit imaginary quaternion and their axes are orthogonal. Simultaneous conjugation makes the pair \(i\sigma_1,i\sigma_3\). This identifies the same adjoint limit for every sequence. [Compactness and product reduction](ch39-broken-weak-higgs-five-kernels.md) · [Center limit up to conjugation](ch39-weak-quartic-selection.md)

For \(s=1/\sqrt3\), the adjoint limiting spectrum consists of the three twisted Fourier towers whose bottoms are \(\pi^2s,\pi^2(s+s^{-1}),\pi^2/s\). Each traceless component has a negative boundary sign along one or both of axes \(1,3\). The nonconstant trace modes start at \(4\pi^2s\). Let \(m_0^2=\pi^2s\). Against the limiting covariant \(H^1\) norm, the difference of covariant derivatives has norm bounded by \(C\|A-A_0\|_4\), using Hölder and \(H^1(T^4)\hookrightarrow L^4(T^4)\) after pullback. The Higgs term also tends to zero as a form, by the same Sobolev bound and \(\|n\|_2\to0\). The min–max principle gives convergence of the eigenvalues at each fixed level and a uniform gradient-form lower bound \(m_0^2/2\) on the kinetic orthogonal complement of the constant identity for all sufficiently small positive \(\delta\). The bound holds for all minima because a violating sequence would have the just-described convergent subsequence. [Adjoint Fourier towers](ch39-weak-adjoint-holonomy.md)

For the normalized constant identity \(e_0=I/\sqrt{c_0}\), the diagonal mass entry is \(h=N/c_0\). Put \(X=a e_0+Z\) with \(Z\perp_{\rm kin}e_0\). The absolute value of the off-diagonal Higgs matrix element is bounded by \(C\|n\|_2\|Z\|_{\rm kin}\), for \(C=1/\sqrt{c_0}\,(c_0^{-1/2}+c_1^{-1/2})\), by pointwise operator norms and Cauchy–Schwarz. The nonnegative Higgs term on \(Z\) can be dropped. Completing the quadratic inequality gives
\[
\mathcal M(X)\ge\left(h-\frac{4C^2\|n\|_2^2}{m_0^2}\right)|a|^2
                 +\frac{m_0^2}{4}\|Z\|_{\rm kin}^2 .
\]
Testing \(e_0\) bounds the lowest eigenvalue above by \(h\), and the complement gives the second eigenvalue at least \(m_0^2/2\). A normalized lowest-band section \(\phi\) of the central doublet furnishes the trial \(H=t\phi\) with exact energy shift \(-\delta t^2+\lambda_Ht^4\int|\phi|^4\). Minimizing over \(t\) and using \(E-E_0\ge-\delta N\) gives \(N\ge\delta/(4\lambda_H\int|\phi|^4)\). Consequently the unique eigenvalue tending to zero is
\[
m_{\rm light}^2=N/c_0+O(\delta^2)>0
\]
along the fixed-coupling weak branch. Its normalized eigensection tends to the constant center direction by the complement bound. It is the central gauge direction becoming light, with its mass of order \(\delta\), while the weak adjoint bands stay gapped. There is no unbroken electric charge with respect to which to label a charged weak pair on this branch. This asymptotic gives no explicit convergence rate for the excited towers. [Central scalar Landau band](ch39-central-weak-vortex.md)

## What the BPS equations allow

At \(\delta=\beta=0\) equality in the actual square completion gives
\[
(D_1+iD_3)H=0,\qquad F^W_{13}=bI-g^2T_H,\qquad
D_2H=D_4H=0,\qquad F^W_{ij}=0\quad ((i,j)\ne(1,3)).
\]
For a photon-bearing solution with \(H\ne0\), the neutral holomorphic section requires \(d\ge0\), and integrating the curvature equation gives \(g^2N=2(b-2\pi d)>0\). The only degrees are \(d=0,1\). Degree zero is represented by the parallel split solution \(K=\mathbf1\), \(L=A^3\), \(n=6\pi/g^2\). Degree one occurs as well, with \(g^2N=2\pi\). Choose a degree-one Hermitian line \(K\) on \(X\) with constant reference curvature \(2\pi\) and a nonzero reference holomorphic section \(H_0\), which exists by Riemann–Roch and has one zero counted with multiplicity. Set \(H=e^uH_0\), change the line connection by \(-d^cu\), and use the determinant connection to define the complementary line connection. This is the fixed smooth bundle because the sum has degree three on \(X\), and both bundles pull back from \(X\). With \(\Delta=\partial_1^2+\partial_3^2\), \(d^cu=-u_3\,\theta^1+u_1\,\theta^3\), and \(h_0=|H_0|^2\), the reduced equation is
\[
-\Delta u+(g^2/2)h_0 e^{2u}=\pi.
\]
A sufficiently negative constant is a subsolution. Solve the mean-zero Poisson equation \(-\Delta v=\pi(1-h_0/\bar h_0)\), where \(\bar h_0>0\) is the mean. For sufficiently large constant \(C\), \(v+C\) is a supersolution, since \((g^2/2)e^{2(v+C)}\ge\pi/\bar h_0\) at every point. Ordered sub- and supersolutions give a smooth solution by elliptic monotone iteration on the compact surface. Multiplying the difference equation by the difference of solutions gives uniqueness for the chosen reference section. The resulting BPS minimum has a photon and the five kernel pairs by the source's estimate at \(\delta=0\), which is uniform over all minima there. [Critical equality and Dirac control](ch39-broken-weak-higgs-five-kernels.md)

The charged root is \(\operatorname{Hom}(K,L)\) with degree \(3-2d\). Its unwarped external vector at the wall has scalar internal operator
\[
-D_{\rm root}^2+g^2n
=(-D_2^2-D_4^2)+(D_1-iD_3)^\dagger(D_1-iD_3).
\]
Indeed \(F^{\rm root}_{13}=g^2n\), and for \(D=d-ia\) the last first-order square is \(-D_1^2-D_3^2+F^{\rm root}_{13}\). A zero of the original nonnegative quadratic form would give a parallel root section, which the nonzero degree forbids. On the open critical ray \(\beta=0,\ \delta>0\), the exact weak minimum is the parallel split solution of degree zero and the probe gap persists on the entire ray. The charged external bottom is then \(6\pi+g^2v^2>12\pi\) with the prescribed spectator holonomies. The standard photon and the five probe kernels coexist throughout this open ray at fixed quartic coupling. Its condensate stays finite in magnetic units as \(\delta\downarrow0\). The same coexistence holds in the high parallel phase \(v^2>2b/g^2\) with \(\beta>0\), since it has the same split connection as the critical ray and the probes depend on the connections. [Charged split spectrum](ch39-vortex-charged-weak-vector.md) · [High phase](ch39-weak-phase-diagram.md)

## A test for finite-condensate photon candidates

A finite-condensate candidate in the middle phase must solve the diagonal Euler–Lagrange system with \(D_A P_K=0\) and \(P_KH=H\). For the degree-one or degree-two line from the flux window, order the two lines so the off-diagonal root from the second to the first has degree \(k=|3-2d|=1\). Let \(F_+\) be the physical \(13\) curvature on this root in that ordering. Take \(f\) in the corresponding lowest holomorphic space, \((D_1+iD_3)f=0\) for the root connection. It has complex dimension \(k\) by Riemann–Roch and vanishing of sections of the negative-degree dual on the elliptic curve. With spectator holonomies trivial at a minimum, extend \(f\) along them. Perturb the off-diagonal entries of \(a_1,a_3\) by \(t f,t i f\) and keep \(H\) fixed. The linearized \(13\) curvature vanishes and the quadratic term is \(t^2\operatorname{diag}(-2|f|^2,2|f|^2)\). The exact energy change is
\[
 E(t)-E(0)
 =2t^2\int\big(n-F_+/g^2\big)|f|^2+\frac{4t^4}{g^2}\int|f|^4 .
\]
A negative value of the quadratic integral rules out that candidate as a minimum. Along the photon-bearing BPS wall \(F_+=g^2 n\), so the quadratic test is exactly marginal. Conversely, enforcing both exact BPS squares for a nonconstant \(H\) at noncritical parameters cannot give a stationary solution with \(\beta>0\). Variation of \(H\) in the completed energy would force \(2\beta n=\delta\) wherever \(H\ne0\). A nonzero holomorphic section of positive degree has isolated zeros, so by continuity \(n\) cannot be positive constant there. The middle phase at finite condensate therefore requires an actual solution of the second-order equations, its off-diagonal stability check, and comparison to the unrestricted minimum. One can check the standard photon directly by looking for a common invariant line of the full based holonomy group, including contractible loops, and testing that the transported Higgs lies in that line. Its parallel complementary projector is the zero mode.

## Evidence and range in Chapter 39

This is a continuum derivation with an exact finite arithmetic replay. Run the included Python program with assertions enabled and compare stdout to the adjacent JSON. [Arithmetic replay](ch39-weak-photon-chiral-bps.py) · [Exact output](ch39-weak-photon-chiral-bps.json)

The arithmetic verifies the flux and mass coefficients, the strict interval inequality and the pinned probe-kernel record. The continuum spectral convergence, elliptic solution and lowest-mode factorization follow from the written argument.

- **Q1.** The light transverse eigenvalue and charged-root gap are computed in the given internal units. A microscopic length and a lattice-to-continuum normalization, threshold matching, and a Higgs pole remain to be derived.
- **Q2.** The low-end obstruction and critical coexistence concern minimally coupled continuum probe kernels at the prescribed three-family flux. Dynamical selection of this flux, the four-dimensional lattice Weyl realization, and its quantum measure remain to be derived.
- **Q3.** A standard electromagnetic generator exists on the split branch. The analysis gives no projected charged current, Yukawa singular values, neutrino operator or baryon process.
- **Q4.** The geometry and its scale are set in advance. Lorentzian helicity-two propagation, \(G_N\) and the signed vacuum scale remain open.

The action, selected theta sections and kinetic weights are fixed continuum inputs. A derivation from an actual Riemann zero, the nineteen-point Behrend shell and OmegaMath has yet to identify these data or a replacement that passes the same photon and chiral tests. [Original four questions](https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
