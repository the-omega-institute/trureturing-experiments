# One corrected transverse vacuum for smooth spacetime tests

For the homogeneous expanding æther–mediator flow, one implementable correction of the initial Gaussian makes the normal-ordered vacuum columns converge for every smooth interior spacetime test in the transverse quadratic block. In the instantaneous initial vacuum, a nonzero derivative of the homogeneous squeeze produces linear growth of the squared vacuum column for every test with a nonzero spatial harmonic. The coefficient records the time Fourier transforms at the two conformal speeds. [Research issue #2089](https://github.com/the-omega-institute/trureturing-experiments/issues/2089) · [Coupled transverse pair](https://github.com/the-omega-institute/trureturing-experiments/pull/2083) · [Time transport](https://github.com/the-omega-institute/trureturing-experiments/pull/2086) · [Homogeneous time averaging](https://github.com/the-omega-institute/trureturing-experiments/pull/2092)

## Framework

Use the homogeneous two-vector transverse canonical subspace on the coordinate \(2\pi\)-torus and a compact conformal-time interval \([\eta_0,\eta_1]\). The model has conformal speeds \(c_i=\widetilde c_i>0\), which are fixed on the interval. The time-independent spatial Fourier decomposition retains modes above one fixed radius chosen large enough for homogeneous positivity throughout the interval. Let \(F(\eta,x)\) be a real smooth spacetime test with compact time support inside the interval. Denote its spatial Fourier coefficients by \(f_t(\eta)\), using normalized Fourier series. The normalized marked row has time factor \(\lambda(\eta)=1/(2h\ell)>0\) relative to the conformal action density. Absorb this factor in
\[
 H_t(y)=\int_{\eta_0}^{\eta_1}\lambda(\eta)f_t(\eta)
                e^{iy(\eta-\eta_0)}\,d\eta .
\]

Use the instantaneous homogeneous symplectic frames \(S_\eta(r)\) of the conformal Hamiltonian with the original covector momenta. Their upper-right blocks have leading term \(\zeta(\eta)/r\). Write \(\mathsf C=\operatorname{diag}(c_i)\) in species space and use the same frame for both transverse polarizations. In each mode the exact frame propagator has the expansion
\[
 V_r(\eta,\eta_0)
  =U_r(\eta,\eta_0)+U_r(\eta,\eta_0)K_r(\eta_0)
     -K_r(\eta)U_r(\eta,\eta_0)+O(r^{-3}).
\]
Here \(U_r\) is the block-diagonal unitary propagator, \(K_r\) is the off-diagonal solution of its Sylvester commutator equation, and
\( (K_r)_{+-,im}(\eta)=-i\zeta'_{im}(\eta)/[(c_i+c_m)r^2]+O(r^{-3})\).
The remainders are uniform on the compact interval. This follows from the two integrations of the Sylvester identity for the homogeneous test, which concern the evolution and hence are independent of the tested spatial profile.

Now use incoming and outgoing number labels \(k,j\), with physical pair momentum transfer \(t=k-j\). Set \(r=|k|\), \(s=|j|\), \(u=k/r\), and \(d_t=u\cdot t\). In the instantaneous frame the local Nambu matrix, after factoring out \(\lambda f_t\), has number blocks of order \(r\) and pair blocks of order \(r^{-1}\) when \(|t|\le r/2\). These estimates allow polynomial factors in \(|t|\). They are also valid for the first time derivative. The number block at fixed \(t\) has leading symbol \(r I_\perp\otimes\mathsf C\), where \(I_\perp\) is the identity on the common asymptotic transverse screen. The conjugate number block has the same leading symbol in the reflected momentum convention. These statements follow from the coupled spatial symbol at each time. The time-dependent symmetric affine shift used to express that symbol leaves the instantaneous matched matrix unchanged by congruence at the time of evaluation. It is the original action frame that supplies the propagator above.

## Convergent vacuum columns in the corrected state

For \(|t|\le r/2\), the positive and negative number generators in the two modes have matched positive energies bounded below by a constant times \(r\). Under \(U_r^*\) on the left and \(U_s\) on the right, the time integral of an instantaneous off-diagonal matrix of order \(r^{-1}\) with the same derivative bound is of order \(r^{-2}\). To see this, solve the family of Sylvester equations for the two different momenta against the sum of their positive spectral matrices. Its inverse has norm \(O(r^{-1})\). The coefficient and its derivative are \(O(r^{-2})\). Integrating the derivative of the resulting matrix conjugated by the two propagators gives no endpoint term because the test is supported in the interior. The derivative of \(f_t\) enters with the same rapid spatial Fourier decay as \(f_t\).

Choose the initial frame \(S_{\eta_0}(r)\exp[-K_r(\eta_0)]\), independently of \(F\). Its additional pairing block is \(O(r^{-2})\), hence implementable in the original instantaneous representation. The evolved frame then has propagator \(U_r-K_r(\eta)U_r+O(r^{-3})\), using the expansion above. The off-diagonal part of the transported quadratic expression consists at leading order of the intrinsic \(r^{-1}\) pair and one terminal \(K_r(\eta)\) multiplied by an order-\(r\) number block. Each has order \(r^{-1}\), with the same derivative bound, and the preceding Sylvester integration improves each to \(r^{-2}\). All other pair contributions have order at most \(r^{-2}\) already. The estimate is uniform for comparable radii, with polynomial factors in \(|t|\) absorbed by the test coefficients.

For \(|t|>r/2\), both radii are \(O(1+|t|)\), and the exact local quadratic coefficients obey a polynomial bound there. The homogeneous modes and their original and corrected inter-frame propagators are uniformly bounded in the reference frequency-scaled norm. Thus rapid spatial decay supplies the same global estimate \(C_N\langle t\rangle^{-N}\langle k\rangle^{-2}\) for every \(N\) after absorbing powers of \(|t|\) in this region. The squared matrix is summable over the lattice since \(\sum_k\langle k\rangle^{-4}<\infty\) in dimension three. In the corrected state's normal ordering, only the pair part survives on the vacuum. The radial cutoff columns therefore converge in the Fock norm for every such test.

## The uncorrected leading term

Without the initial correction, the two initial \(K(\eta_0)\) terms stay in the Heisenberg pair matrix after averaging. Only the leading transported number block is needed to compute them. At fixed momentum transfer, that block in each species has leading entry \(r c_i e^{ic_i d_t(\eta-\eta_0)}\) in the positive block, and \(r c_i e^{-ic_i d_t(\eta-\eta_0)}\) in the negative block, before multiplying by the test.

To justify these phases, the positive generator has Hermitian frequency \(r\mathsf C+D^{(0)}(\eta)+O(r^{-1})\) with smooth \(D^{(0)}\). Split \(D^{(0)}\) into same-speed blocks and the entries between distinct speeds. In the interaction frame of the constant \(r\mathsf C\), the latter entries have phases whose rates are \(r(c_i-c_m)\). Integrate once by parts, with bounded smooth amplitudes, in the bounded interaction propagator. This gives an \(O(r^{-1})\) difference from the propagator containing only the same-speed blocks. Those remaining bounded propagators are the same for \(k\) and \(j\), up to \(O(r^{-1})\). The principal number matrix commutes with them, so they cancel in \(U_r^*(r\mathsf C)U_s\), leaving the displayed phase. For equal speeds the between-block part is empty and the same cancellation applies. The signs reverse in the conjugate block. The shifted screen projectors approach the same screen with an \(O_t(r^{-1})\) error.

The leading pair coefficient is therefore \(r^{-1} b_t(u)+O_t(r^{-2})\) with screen identity factor and species entries
\[
 (b_t)_{im}(u)
   =-i\zeta'_{im}(\eta_0)
       \frac{c_i H_t(c_i d_t)+c_m H_t(-c_m d_t)}{c_i+c_m}.
\]
At \(t=0\) this reduces to the homogeneous time-window result. For a fixed transfer, the radial lattice limit of the squared pair sum is the integral of its directional value on the unit two-sphere. The extra radial cutoff removes a shell of bounded thickness, whose contribution divided by radius vanishes. Uniform domination over the Fourier transfers follows from the same comparable and noncomparable estimates used above, with \(r^{-1}\) now allowed for the initial terms. With \(\hbar\) restored, the vacuum coefficient in the uncorrected state is
\[
 \lim_{R\to\infty}\frac{\|\widehat F_R\Omega_0\|^2}{R}
  =\hbar^2\sum_{t\in\mathbb Z^3}\int_{S^2}
       \sum_{i,m}|(b_t)_{im}(u)|^2\,d\Omega(u).
\]
The two equal leading polarizations cancel the factor \(1/2\) in the squared norm of the ordered \(B/2\) creation convention.

Suppose \(\zeta'(\eta_0)\ne0\) and some \(f_t\) with \(t\ne0\) is nonzero. Choose an \(i,m\) with \(\zeta'_{im}\ne0\). If its angular contribution vanished, the entire function \(c_iH_t(c_i d)+c_mH_t(-c_m d)\) would vanish on the interval \([-|t|,|t|]\), hence identically. For distinct speeds the coefficient multiplying each Taylor coefficient of \(H_t\) is nonzero, so \(H_t\) would vanish. For equal speeds it requires \(H_t\) to be odd. But \(H_t\) is a Fourier transform of a function supported at strictly positive elapsed times. Oddness would also put the same function at strictly negative times, so Fourier uniqueness again gives zero. Both contradict the chosen nonzero harmonic. Thus a test with any nonzero spatial harmonic has positive growth coefficient under this initial-state hypothesis. For a spatially constant test the only condition is the time integral in the homogeneous result. When \(\zeta'(\eta_0)=0\), all columns converge without the additional correction.

This conclusion concerns vacuum vectors and their normal ordering on the transverse linearized flow. The other canonical fields and the full nonlinear marked operator family remain open.

## Replay

The NumPy replay uses an equal-speed and an unequal-speed two-vector model, follows two distinct Fourier momenta, and checks the complex coefficient for one nonzero harmonic. It compares the corrected and uncorrected initial normal frames and checks numerical refinement.

    python3 -B ch39-transverse-spacetime-vacuum.py
