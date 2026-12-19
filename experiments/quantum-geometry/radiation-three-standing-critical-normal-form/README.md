# Two-transverse-mode normal form at the mixed critical ray

The quadratic Hamiltonian on the four-dimensional transverse symplectic quotient of the actual three-standing critical ray has frequency ratio strictly between \(8/5\) and \(5/3\). This certifies every transverse denominator needed through order \(h\) on the critical scale \(x=h^{-3/4}X\). On compact longitudinal regions with \(X\ne0\), an operator normal form reduces the three-standing polynomial to scalar longitudinal rows at bounded normalized transverse actions, with remainder \(O(h^{5/4})\). The same construction works in logarithmic time on the compact saddle charts.

[Exact mixed critical geometry](https://github.com/the-omega-institute/trureturing-experiments/blob/dab1edcd24c9244edcf59c6c8d5d2a1feecf3411/experiments/quantum-geometry/radiation-three-standing-critical-geometry/README.md)

## Exact frequency enclosure

Use the proved first critical root in the six real amplitude coordinates
\((a_1,w_1,a_2,w_2,a_3,w_3)\) from the positive scaling \(X_{\rm phys}=s^4\), \(A_j=a_j/s\). At each frozen time all three pairs have the same positive Poisson factor because the common factor \(s\) multiplies the position amplitude in every pair. The critical ray lift is
\(r=(1,w_1,0,0,a_3,w_3)\).
Its symplectic complement modulo \(r\) has symplectic basis
\[
 e_{a_3}+w_3e_{w_1},\qquad e_{w_3}-a_3e_{w_1},
                   \qquad e_{a_2},\qquad e_{w_2}.
\]
Each pair has the ordinary unit skew pairing before applying the common factor. The Hessian of the positive sign of the critical quartic annihilates \(r\), so it descends to this quotient. Changing the conjugate vector of \(r\) or the null-line lift leaves this quotient form defined up to symplectic congruence and a common positive factor. In particular the frequency ratio is the ratio in the fixed critical canonical shear. The odd/even parity gives exactly two definite two-dimensional blocks. Their frequency ratio squared is the ratio of their determinants, since for a real symmetric positive two-by-two matrix the linear Hamilton eigenvalues are \(\pm i\sqrt{\det}\) up to the common factor.

The verifier replays the rational interval contraction box of the exact critical root and applies the quartic Hessian to the four basis vectors above. Outward rational interval arithmetic certifies the squared odd/even ratio in \(((8/5)^2,(5/3)^2)\), with displayed approximate value \(2.6188345176947565\). It follows that
\[
 \min_{k\in\mathbb Z^2,\ 0<|k_1|+|k_2|\le5}
                          |\omega_1 k_1+\omega_2 k_2|>0 .
 \tag{1}
\]
Indeed possible positive resonance ratios are reduced fractions with numerator plus denominator at most five, which do not intersect the certified interval. Here \(\omega_1,\omega_2\) may be taken as the occupation energy gaps of the two physical Weyl oscillators. The proof uses finite-order nonresonance only.

## Critical scaling and the transverse affine displacement

Put \(h=t-c>0\) in the analytic drift clock and \(\epsilon=\sqrt h\). For a rescaled time \(\tau\) in a bounded interval, use physical time \(c+h\tau\). In the fixed critical canonical shear of the mixed projective flow, write
\[
 x=h^{-3/4}X,\qquad \eta=h^{-1/4}P,\qquad
 Q=\sqrt\epsilon\,U .
\]
The longitudinal Weyl parameter is \(h=\epsilon^2\), and the transverse parameter for \(Q\) is \(\epsilon\). The real scaled generator is \(h^2\) times the physical generator, with equation \(ih\partial_\tau\). Use the actual critical mixed block \(B_0(U)<0\) and the linear term \(L_c^T U\) of the physical \(x^2\) cubic coefficient at \(t=c\). First make the fixed physical Weyl displacement
\(U=U_{\rm new}-B_0^{-1}L_c/2\).
It cancels the linear term in \(x^2[B_0(U)+L_c^T U]\) at \(c\). All other terms produced by this displacement are included in the scaled expansion. Its displacement is in the even pair and does not alter the actual homogeneous quartic. In the fixed critical shear the \(x^2\eta U\) quartic term at \(c\) is absent by completion of the definite transverse Hessian. The pure degree-three longitudinal polynomial is zero before translation because the ray and its chosen canonical partner are odd. Consequently a pure \(x^3\) after this translation can only arise from an \(x^3U\) quartic term, whose coefficient vanishes at \(c\). In particular it is \(O(h)\) at time \(c+h\tau\). The large \(x^2U\) coupling after translation is also \(O(h)\) in physical coefficients. This removes a term of order \(\epsilon^{1/2}\) on growing transverse windows.

Use a fixed blockwise linear normalization of \(B_0\) in the two transverse canonical pairs. In the resulting fixed Hermite basis its operator is a real linear combination of the two occupation weights. Write the real scaled forward polynomial as
\[
 P_h=p_0(X,P;\tau)+X^2 J_\epsilon+
            \epsilon P_1+\epsilon^{3/2}P_{3/2}+\epsilon^2 P_2
                       +O(\epsilon^{5/2}),
 \qquad p_0=\kappa\tau X^4-aX^2P^2 ,
 \tag{2}
\]
where in symbol notation \(J_\epsilon=B_0(Q)\) is a fixed definite quadratic and all \(P_j\) are polynomials in the normalized transverse letters. Their respective transverse degrees are at most \(3,2,4\). Here and in the estimates below either sign of the generator can be used. In the reversed sign \(J_\epsilon\) is positive, and the leading scalar row is \(a X^2P^2-\kappa(1-\tau)X^4\).

The expansion follows by exact monomial scaling. A quartic or lower monomial of position degree \(i\), longitudinal momentum degree \(j\), and transverse degree \(k\), whose physical coefficient vanishes to order \(m\) at \(c\), has factor \(\epsilon^{4-3i/2-j/2-k/2+2m}\). For degree four, the highest position powers are \(x^4\) with its order-\(h\) opening, \(x^3\eta,x^3U\) with coefficients \(O(h)\), and \(x^2\) times a fixed definite normal quadratic. Its longitudinal-transverse mixed part vanishes at \(c\). Terms with \(x\) times a normal cubic are \(O(\epsilon)\) and a purely normal quartic is \(O(\epsilon^2)\). For degree three, the \(x^2\)-linear normal term vanishes at \(c\) by the fixed displacement and the critical shear. The \(x^3\) term is \(O(h)\). Terms with \(x\) times a normal quadratic are \(O(\epsilon^{3/2})\). Purely normal cubics are \(O(\epsilon^{5/2})\). For lower degrees the \(x^2\) scalar has order \(\epsilon\), its mixed \(x\)-normal terms order \(\epsilon^2\), and the other coefficients have size at most \(O(\epsilon^{5/2})\). These statements include all Wick to Weyl terms and the scalar phase addition. They verify (2) with uniform differentiated symbol bounds on compact longitudinal sets. On a bounded normalized-action window \(n_1+n_2\le C/\epsilon\), each fixed normalized transverse letter \(\sqrt\epsilon\,U_j\) and its fixed polynomial powers have uniformly bounded finite-band matrix norms on that window enlarged by a fixed number of levels. This follows from Hermite ladder entries.

In the logarithmic critical chart with \(h=e^{-\sigma}\), use \(q=\log|X|-q_*\) and \(\pi=XP\) on an end. The unitary half-density adds the leading scalar connection \(-3\pi/4\) to the forward Hamiltonian, with \(\partial_\sigma\pi^w=-\pi^w\). The fixed change to \(q,\pi\) on compact \((X,P)\) subsets separated from zero has the local Weyl expansion, whose coefficients after the half-density vary smoothly. Terms due to this coordinate change through order \(h\) are kept in \(P_2\). They have transverse degree at most two at this order. The time derivative of a symbol in the changing Weyl parameter is represented by \(\partial_\sigma-\pi\partial_\pi\), since its Fourier integration variable is the unscaled momentum. The following operator construction applies to this equation as well.

## Finite normal form

Fix compact nested longitudinal symbol neighborhoods with \(X\ne0\), and two separated bounded normalized-action margins. Quantize on a retained finite transverse window, larger than the input and intermediate windows by margins proportional to \(\epsilon^{-1}\). Extend longitudinal coefficients by compact cutoffs agreeing on a neighborhood of the inner tube. For logarithmic time starting at a reference \(\sigma_0\), use fixed physical index windows with margins proportional to \(\epsilon_0^{-1}\), \(\epsilon_0=e^{-\sigma_0/2}\), for all \(\sigma\ge\sigma_0\).

Denote by \(\langle G\rangle\) the torus average of a transverse polynomial in the two oscillator phase angles. The remaining finite angular Fourier components each have shift \(k\) with \(|k|_1\) bounded by the polynomial degree. The transverse homological operator \(\{\,\cdot\,,X^2 J_\epsilon\}_Q\) divides on that component by the nonzero scalar \(iX^2(\omega\cdot k)\), up to its sign from the Poisson convention. Its inverse on the nonzero components is uniform by (1) and the position cutoff, for degrees at most five. Quadratic Weyl commutation in \(Q\) is exact. The torus average quantizes to a diagonal function of the two fixed number operators. The real solution of each homological equation can be chosen with zero torus average.

Conjugate the scaled equation consecutively by
\[
            \exp(iG_1^w),\qquad
            \exp(i\epsilon^{1/2}G_{3/2}^w),\qquad
            \exp(i\epsilon G_2^w),
 \tag{3}
\]
where each generator is the real homological solution on the local tube to cancel the nonzero shifts at the respective order. The signs are fixed by
\(e^{-iG^w}P^we^{iG^w}=P^w+i[P^w,G^w]+\cdots\).
For the first conjugation the order-\(\epsilon\) equation is
\(P_1+\{G_1,X^2J_\epsilon\}_Q=\langle P_1\rangle\).
The new order-\(\epsilon^{3/2}\) row is unchanged by this first step, and is canceled in the same way by the second transformation. The order-\(\epsilon^2\) row after the first two operations includes all of the following terms:
- the original \(P_2\),
- the first longitudinal bracket of \(G_1\) with \(p_0+X^2J_\epsilon\),
- the first transverse bracket of \(G_1\) with \(P_1\) and its nested transverse bracket with the leading quadratic,
- the real time connection of the first exponential, whose leading term is the symbol derivative of \(G_1\) in that chart.

In this last term, additional commutators in the exponential derivative have at least one transverse or longitudinal Weyl parameter. The second and third exponentials have smaller time terms because their scalar prefactors have positive powers of \(\epsilon\). The order-\(\epsilon^2\) row has degree at most five in the transverse letters. In particular its longitudinal bracket with \(X^2J_\epsilon\) can have degree five, while the transverse brackets in this row have degree at most four. Therefore (1) suffices for the last step.

Here are the uniform operator details for these expansions. On the larger windows all coefficients, their derivatives and powers of bounded degree are bounded semiclassical matrix symbols, uniformly in the size of the windows. The finite-band bounds follow by row and column sums using \(n_1+n_2\le C/\epsilon\), and longitudinal compact symbols have the usual bounded \(L^2\) quantization with these same operator-norm derivative bounds. On a smaller index window, the product of any fixed number of these compressed finite-band operators agrees with their full polynomial products, because each step reaches at most a fixed number of adjacent occupation indices. Their products have mixed Weyl expansions with transverse parameter \(\epsilon\) (finite for polynomials) and longitudinal parameter \(\epsilon^2\). Hence a commutator of two bounded polynomial-symbol operators on such a window gains a factor \(\epsilon\), and first longitudinal brackets gain \(\epsilon^2\). To estimate each exponential remainder, use the exact commutator integral in its parameter and retain as many nested terms as needed. The exponential of each bounded cutoff generator reaches the outer window edge from the inner window only through at least \(C/\epsilon\) fixed-band steps, giving an arbitrarily high power of \(\epsilon\) by its factorial expansion. The same leak bound holds after any fixed graph weights and differentiated symbols. For a fixed logarithmic reference \(\sigma_0\), the count of steps is instead at least \(C/\epsilon_0\). Each generator with zero torus average has only terms of strictly positive transverse degree. On that fixed larger window its norm is bounded by \(C(\epsilon/\epsilon_0)^{1/2}\) as \(\sigma\) increases. This factor raised to the number of steps, together with the factorial bound, again gives arbitrarily high powers of the current \(\epsilon\), uniformly in the reference. The finite-band higher graph factors are absorbed by choosing a larger power. The longitudinal cutoff errors are treated by inserting nested position-momentum guards in the finite Weyl expansions. Each expansion term where the inner and outer cutoff supports are disjoint vanishes. The smooth compact symbol estimates give arbitrarily high-order weighted remainders there. In the exponential integral the same argument, or the induced cutoff differential equation and its repeated iteration, preserves the inner support margin to that accuracy. These operator estimates justify the finite expansions without an infinite transverse generator.

Let \(J_h\) denote the product of the three unitary cut-off transformations (3), and let \(E_h\) be the diagonal comparison operator. With an interior longitudinal guard and a safe transverse action input window, the preceding estimates give
\[
          (P_h^w J_h-J_hE_h^w-ih\partial J_h)\,\Lambda
                                      =O(\epsilon^{5/2})=O(h^{5/4}).
 \tag{4}
\]
Here \(\Lambda\) includes both guards. For the reflected time equation the sign choices in the homological equations and in the real time derivative are the ones of that equation. The constants include fixed graph estimates after localization. The diagonal real rows satisfy
\[
 E_{h,n}=p_0+X^2j_n+\epsilon e_1(X,P,j_{n,1},j_{n,2})
                         +O(\epsilon^{3/2})
\]
in compact longitudinal symbol seminorms. The \(j_{n,i}\) are the two normalized occupations and \(j_n\) is their weighted sum including its fixed oscillator zero-point terms, with the sign of the chosen flow. The real \(e_1\) is a polynomial in the normalized occupations because it is the transverse torus average. Its derivatives are bounded on the fixed safe action windows. This expansion, with its time and longitudinal derivatives, is uniform in the normalized indices. The time variation of the normalized actions in the logarithmic chart is explicit, \(j_{n,i}'=-j_{n,i}/2\). At a fixed physical reading two critical scalings related by a finite logarithmic time step have the same leading operator in physical coordinates. Their first generator in (3) also agrees after the canonical dilation, at its retained order. Indeed the leading and order-\(\epsilon\) physical coefficients in the homological equation undergo the same overall time scale. The normalizations of \(Q\) and of the conjugated transverse Poisson bracket give the inverse rescaling factors for \(G_1\). Equivalently its formula is obtained directly by dividing the first physical polynomial perturbation by the fixed Hermite gap of the \(x^2 B_0^w\) row. The scalar time-coordinate connection has zero transverse bracket with the fixed quadratic. The higher exponentials have norm distance \(O(\sqrt\epsilon)\) from the identity on bounded action windows. Thus the dressed rows in the two charts have the same fixed support behavior under finite-time propagation, with \(O(\sqrt\epsilon)\) local operator errors.

This certifies the compact operator reduction. Its longitudinal divided residual is \(O(h^{1/4})\), small enough for the logarithmic uncertainty multiplier of norm \(O(1+|\log h|)\). Exclusion of the entire critical complement also needs regular/outgoing flow localization, the stable-surface estimate, and global anisotropic tail estimates.
