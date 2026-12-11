# No normal incoming Fock state has Hadamard regularity on the positive-area radiation branch

The fixed-longitudinal high-transverse Bogoliubov limit of the exact homogeneous radiation model gives an obstruction for every normal state of the incoming Fock representation. The result uses bounded two-mode vacuum projections and therefore applies even to normal states without finite total particle or energy expectations. If such a state is realized as a distributional free scalar state on the smooth positive side, it cannot be Hadamard.

## Scalar modes and the two representations

Use the smooth positive side of the homogeneous radiation geometry
\[
  g=b_x^2(-d\eta^2+dx^2)+a^2(dy^2+dz^2),
\]
on a spatial torus with coordinate periods \(L_x,L_y,L_z>0\). Fix a regular conformal time \(\eta_0\). The positive-area horizon is at \(\eta=-\infty\). The canonically normalized real test scalar is \(\chi=a\Psi\), with conjugate momentum \(\Pi=\partial_\eta\chi\) after dropping the scalar time-derivative boundary term in the transformed action. Its spatial Fourier modes obey
\[
 \chi_{\mathbf j}''+\omega_{\mathbf j}^2\chi_{\mathbf j}=0,\qquad
 \omega_{\mathbf j}^2=k^2+|\mathbf k_\perp|^2(b_x/a)^2+
                        \mu^2b_x^2-a''/a ,
 \qquad \mathbf j=(k,\mathbf k_\perp).
\]
Wave numbers range over the corresponding reciprocal lattices. Work in units where \(\hbar=1\) for the scalar commutator. For \(\mathbf j\) with \(k\ne0\), the incoming complex structure is specified by the normalized solution asymptotic to \(e^{-i|k|\eta}/\sqrt{2|k|}\) at the horizon. The longitudinal zero modes may be given any fixed regular representation and play no role in what follows.

For \(\omega_{\mathbf j}(\eta_0)>0\), the instantaneous oscillator annihilation coordinates at the slice are those with Cauchy modes \((1/\sqrt{2\omega_{\mathbf j}},-i\sqrt{\omega_{\mathbf j}/2})\). With fixed nonzero \(k\), the exact high-transverse limit is
\[
  |\beta_{\mathbf j}|^2\longrightarrow
  b_*=\frac1{\exp(2\pi |k|/\nu)-1}>0
                \qquad (|\mathbf k_\perp|\longrightarrow\infty),
                                                                    \tag{1}
\]
where \(\nu>0\) is the horizon scale of the homogeneous solution. The Wronskian gives \(|\alpha_{\mathbf j}|^2-|\beta_{\mathbf j}|^2=1\). [Exact high-transverse mixing](https://github.com/the-omega-institute/trureturing-experiments/blob/edeff6120614ea576f97b967ed5f6464a3dba5b8/experiments/quantum-geometry/radiation-null-horizon-transverse-mixing/README.md)

For a real scalar the Bogoliubov map on a pair of opposite spatial labels \(\mathbf j,-\mathbf j\) has the two-mode form
\[
 \begin{aligned}
 c_{\mathbf j}&=\alpha_{\mathbf j} a_{\mathbf j}
                         +\bar\beta_{\mathbf j}a_{-\mathbf j}^\dagger,\\
 c_{-\mathbf j}&=\alpha_{\mathbf j} a_{-\mathbf j}
                         +\bar\beta_{\mathbf j}a_{\mathbf j}^\dagger .
 \end{aligned}
\]
Here the \(a\)'s and \(c\)'s refer to incoming and instantaneous coordinates, respectively. Phase conventions for the two modes may change these coefficients without affecting their absolute values. Each such finite pair is an ordinary two-oscillator system and the map is implemented by a unitary on it. These finite-pair observables can be defined directly in the incoming Fock space, regardless of existence of an infinite-mode implementation.

## Bounded pair projections in a normal incoming state

Fix a signed longitudinal wave number \(k_0<0\), and choose distinct transverse labels escaping to infinity. Each pair \(\{\mathbf j,-\mathbf j\}\) with first label \(\mathbf j=(k_0,\mathbf k_\perp)\) is disjoint from the other pairs. On its first label the incoming scalar phase is the continuous chiral phase in the null chart. Both incoming directions occur in the full incoming complex structure considered here.

Let \(\rho\) be any positive trace-class operator of trace one on the incoming Fock space. Write \(\rho_{\mathbf j}\) for its reduced density on the pair \(\{\mathbf j,-\mathbf j\}\), in incoming occupation coordinates. Then
\[
              \|\rho_{\mathbf j}-|0,0\rangle\langle0,0|\|_1
                      \longrightarrow0
                       \qquad(|\mathbf k_\perp|\to\infty).      \tag{2}
\]
Indeed finite linear combinations of occupation vectors are dense in the Fock space. Compressing \(\rho\) to increasing finite spans of these vectors and normalizing gives trace-one finite-rank approximations in trace norm. This follows from the trace-class ideal property and strong convergence of the finite-span projections to the identity, or from finite-rank approximation of the trace-class operator followed by strong convergence on its finitely many vectors. Every such approximation has only finitely many active mode labels. Beyond these labels its pair reduction is exactly vacuum. Contractivity of partial trace for differences of density matrices bounds (2) by the trace-norm approximation error, which is arbitrarily small. The argument also works for a joint reduction on any finite block of pairs beyond the active labels, with the same bound independent of the block size.

Let \(P^{\rm out}_{0,\mathbf j}\) be the rank-one projection onto the two-mode instantaneous vacuum, expressed on the incoming two-mode space and tensored with the identity elsewhere. Its norm is one. The incoming vacuum has expectation \(1/(1+|\beta_{\mathbf j}|^2)\) in this projection. In detail, the annihilation equations for the instantaneous vacuum in incoming coordinates give the normalized vector, up to phase,
\[
    (1-|\lambda|^2)^{1/2}\sum_{n\ge0}\lambda^n|n,n\rangle,
            \qquad |\lambda|=|\beta_{\mathbf j}/\alpha_{\mathbf j}|.
\]
The recurrence follows by applying either annihilation equation to neighboring occupation levels, and normalization is the geometric sum. Its squared overlap with the incoming vacuum is \(1-|\lambda|^2=1/|\alpha_{\mathbf j}|^2\). Equation (2) transfers this bounded projection expectation to every normal incoming state. Thus (1) gives
\[
  \lim_{|\mathbf k_\perp|\to\infty}
        \operatorname{Tr}\rho(1-P^{\rm out}_{0,\mathbf j})
   =\frac{b_*}{1+b_*}=\exp(-2\pi |k_0|/\nu)=p_*>0.              \tag{3}
\]
The instantaneous two-mode occupation \(N^{\rm out}_{\mathbf j}\) is a nonnegative self-adjoint operator in that finite pair. Its spectral calculus gives \(N^{\rm out}_{\mathbf j}\ge1-P^{\rm out}_{0,\mathbf j}\). In particular its expectation in \(\rho\), interpreted as an extended positive expectation, has lower limit at least \(p_*\). This conclusion does not require any moment bound on the incoming particle number.

There is also a block version of (3). Given a finite block \(I\) of distinct escaping pairs outside the active labels of a finite occupation approximation, the projection onto the simultaneous instantaneous vacuum has expectation within the trace-norm approximation error of
\(\prod_{\mathbf j\in I}(1+|\beta_{\mathbf j}|^2)^{-1}\). Beyond a fixed transverse threshold all these factors are at most some \(r<1\). For every fixed \(\rho\) and \(\epsilon>0\) there is therefore an active-label cutoff above which this block expectation is at most \(\epsilon+r^{|I|}\). This rules out simultaneous bulk vacuum concentration for arbitrary normal incoming states on large disjoint transverse blocks.

The fraction of excited pairs in such a block converges in probability to \(p_*\) as all the pair labels escape and the number of pairs tends to infinity. Under the incoming vacuum, the commuting instantaneous pair excitation indicators are independent Bernoulli variables. Their parameters converge uniformly to \(p_*\) over blocks of escaping labels by (1), and the variance of their average is at most \(1/(4|I|)\). Chebyshev's inequality gives convergence in probability for their average. For a fixed normal incoming state, the expectation of any spectral projection of this average differs from its incoming-vacuum value by at most the trace-norm error of a finite active-label approximation. This bound is uniform in the block size, and eventually every block avoids all labels of that approximation. Taking the approximation error to zero proves the claimed probability convergence.

At the fixed slice, the number of transverse lattice labels in an annulus \(K\le|\mathbf k_\perp|\le2K\) is bounded below by a positive multiple of \(K^2\) for large \(K\), since both periods are positive and fixed. Each pair has frequency bounded below there by \(cK\). Equation (3) therefore gives a lower bound of order \(K^2\) on the sum of the expected pair occupations in the annulus, and of order \(K^3\) on the corresponding sum weighted by instantaneous oscillator frequency. Moreover, the block probability result proves that both lower bounds hold with probability tending to one, for suitably small positive constants independent of \(K\). The occupation and the excitation indicators commute in each pair and between distinct pairs. These sums are finite-cutoff positive particle and excitation-energy readouts in the slice oscillator prescription, with extended expectations allowed for general normal states.

## Hadamard Cauchy covariances at a regular slice

We compare (3) with a property of every distributional Hadamard state on the same smooth positive-side scalar model. In this section a state has a two-point distribution for the field and satisfies the usual Hadamard microlocal spectrum condition. By realizing a normal incoming state as such a state we mean that its finite-mode bounded Weyl observables agree with the chosen incoming Fock density. This formulation does not assume in advance that all normal incoming states have distributional field moments.

Use a smooth proper-time slab about the slice, with
\[
             g=-d\tau^2+h_\tau,\qquad
 h_\tau=\operatorname{diag}(b_x(\tau)^2,a(\tau)^2,a(\tau)^2),
 \qquad \rho_{\rm vol}=b_xa^2>0 .
\]
Here \(d\tau=b_x\,d\eta\). Restrict to a sufficiently short slab with closure in the smooth positive side. All metric coefficients and inverses and all their fixed-order derivatives are then bounded on the slab. The spatial torus is compact and has bounded geometry. The proper-time Klein-Gordon equation has the standard form \(\partial_\tau^2+(\partial_\tau\log\rho_{\rm vol})\partial_\tau+A(\tau)\), with \(A\) spatially self-adjoint and elliptic, principal symbol
\[
                 \epsilon_{\rm pr}^2(\mathbf j)
                         =k^2/b_x^2+K^2/a^2 .
\]
Any low eigenvalues are harmless for the principal symbol, since the microlocal construction modifies only smoothing terms in obtaining a strictly positive elliptic square root.

We use the reference pure Hadamard state furnished by Gérard, Oulghazi and Wrochna, *Hadamard states for the Klein-Gordon equation on Lorentzian manifolds of bounded geometry*, arXiv:1602.00930, Theorems 6.1 and 7.8, with their Cauchy transformation (6.15). In our spatially constant setting its construction can be performed with Fourier multipliers. Indeed the square-root principal symbols and every recursive symbol coefficient in the Riccati equation depend only on time and the dual spatial variable. Their asymptotic summation can use scalar frequency cutoffs. The finitely many low-mode corrections needed for positivity may also be Fourier multipliers, and the reality symmetry is preserved by using even spatial frequencies. This yields a translation-invariant reference. Equivalently the stated principal-symbol estimates below can be derived for a nontranslation-invariant reference by taking Fourier diagonal matrix entries of its pseudodifferential covariances. [Primary Hadamard construction](https://arxiv.org/abs/1602.00930)

For precision, take a normalized real cosine or sine mode on the coordinate-volume torus, with the \(\sqrt{2/\operatorname{vol}(\mathbb T^3)}\) convention. The covariance of its scalar Cauchy amplitude \(\Psi_f\) in the reference state \(\rho_H\) satisfies
\[
 \begin{aligned}
 \langle\Psi_f^2\rangle_H
         &=\frac{1}{2\rho_{\rm vol}\epsilon_{\rm pr}}+O(K^{-2}),\\
 \langle(\partial_\tau\Psi)_f^2\rangle_H
         &=\frac{\epsilon_{\rm pr}}{2\rho_{\rm vol}}+O(1),\\
 \operatorname{Re}\langle\Psi_f(\partial_\tau\Psi)_f\rangle_H
         &=O(1)
 \end{aligned}                                                     \tag{4}
\]
as \(K\to\infty\) with fixed \(k\ne0\). These are the principal symbols of the Cauchy two-point kernels in real field variables. To see the normalization, in the construction the leading positive square root is \(\epsilon_{\rm pr}\), and the Cauchy transform from a normalized oscillator coordinate has leading components \((2\epsilon_{\rm pr})^{-1/2}\) and of absolute size \((\epsilon_{\rm pr}/2)^{1/2}\), respectively, using the spatial Hilbert measure \(\rho_{\rm vol}\,dx\,dy\,dz\). Replacing a spatial-volume-normalized Fourier function by the coordinate-normalized one introduces the factor \(1/\rho_{\rm vol}\) in each variance. The order-zero correction to the Riccati generator gives an order \(-2\) correction to the field covariance and an order-zero correction to the normal-derivative covariance. The mixed covariance is of order zero. These orders give the stated Fourier bounds. The field covariance concerns the configuration variable itself, and the second derivative in (4) denotes the first proper-time derivative of the field.

Every other Hadamard two-point distribution for the same real scalar equation differs from the reference by a smooth kernel on this slab. This fact also follows directly from the two hypotheses involved. The antisymmetric part of the two-point function is the state-independent commutator. Hence the difference is symmetric under interchange of its spacetime arguments. Each Hadamard wavefront set lies in the prescribed positive null relation with future covector in the first slot and past in the second. The wavefront of the difference is contained in this set. Symmetry places it also in the transposed negative relation. These two relations are disjoint, so the difference has empty wavefront set and is smooth. Restricting that difference and its first derivatives in each time argument to the compact slice gives smooth spatial kernels. Their Fourier matrix entries decay faster than any inverse power of the sum of the frequencies by repeated integration by parts. Thus (4) holds with the same leading terms and remainders for every Hadamard state, including states that are not invariant under translations or quasifree.

Convert (4) to the canonically normalized conformal variables \(\chi=a\Psi\), \(\Pi=\partial_\eta\chi=a'\Psi+a b_x\partial_\tau\Psi\). At the fixed regular slice let \(\omega_{\rm pr}=b_x\epsilon_{\rm pr}\), which is strictly positive and of order \(K\). For every one of the real modes above, with Cauchy operators \(Q_f=\chi_f\) and \(P_f=\Pi_f\), equation (4) gives
\[
 \langle Q_f^2\rangle_H=\frac1{2\omega_{\rm pr}}+O(K^{-2}),\qquad
 \langle P_f^2\rangle_H=\frac{\omega_{\rm pr}}2+O(1).             \tag{5}
\]
For the second formula the normal derivative term contributes
\(a^2 b_x^2\epsilon_{\rm pr}/(2b_xa^2)=\omega_{\rm pr}/2\).
The mixed term is \(O(1)\) and the remaining field-square term is \(O(K^{-1})\). In particular the covariance normalization uses the same canonical scalar as the incoming mode comparison.

For large \(K\) the instantaneous frequency \(\omega\) at \(\eta_0\) is positive and satisfies \(\omega^2=\omega_{\rm pr}^2+O(1)\), so \(\omega/\omega_{\rm pr}=1+O(K^{-2})\). The corresponding normalized real oscillator has occupation operator
\[
                         n_f=\frac12(\omega Q_f^2+
                                      \omega^{-1}P_f^2-1).
\]
Its expectation in a Hadamard state is finite for every fixed real mode and, by (5), tends to zero as \(K\to\infty\). The two opposite complex Fourier labels give exactly the two real sine and cosine oscillators of the same frequency: their annihilation coordinates differ by a unitary two-dimensional change of basis. Hence their total occupation is the sum of these two real occupation operators. The expected total occupation of the pair must therefore satisfy
\[
                         \langle N^{\rm out}_{\mathbf j}\rangle
                                      \longrightarrow0 .         \tag{6}
\]
The equality of these mode expectations follows from the finite-dimensional regular CCR representation of the bounded Weyl observables, since the field Cauchy second moments of a distributional Hadamard state are the corresponding quadratic moments. One can also obtain these moments by differentiation of the single-mode Weyl characteristic functions at zero, with finite second moments supplied by their distributional two-point function.

Equations (3) and (6) are incompatible for \(p_*>0\). Thus no normal incoming Fock state can have a Hadamard realization on the smooth positive side with these scalar mode observables. The obstruction holds already on the sequence of opposite pairs selected by one fixed nonzero signed longitudinal wave number. It concerns the full incoming Fock representation containing those pairs. It uses the exact homogeneous test-field equation, the fixed regular-slice canonical frequency and the bounded normal-state approximation argument.

The conclusion also distinguishes the positive excitation-energy lower bounds from covariant stress subtraction. It uses the Hadamard two-point regularity criterion and finite-mode number readouts. A value for a covariantly renormalized stress tensor is not assigned to these incoming normal states by this argument.

## Replay

The NumPy companion pins the high-transverse mixing replay, checks the two-mode squeezed projection formula and finite-mode trace-norm perturbation bound, and computes the annular excitation-probability and weighted energy lower readouts from its exact mode integrator. With \(|k_0|=0.25\), \(\nu=1\), and transverse lattice spacing 16 in wave-number units, the annuli of integer radii 8, 16 and 32 have 604, 2416 and 9648 pairs. The mean excitation-indicator probabilities are approximately 0.20837, 0.20832 and 0.20816. Their independent-vacuum average variances are approximately \(2.73\times10^{-4},6.83\times10^{-5},1.71\times10^{-5}\). The distributional Hadamard obstruction follows from the analytic Cauchy covariance comparison above.

~~~sh
python3 -B ch39-radiation-horizon-normal-hadamard.py
~~~

The companion requires NumPy, SciPy and mpmath through the pinned mode integrator. Use `--mixing` to specify that replay when it is outside the sibling layout.
