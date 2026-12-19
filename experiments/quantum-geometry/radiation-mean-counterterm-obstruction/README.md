# A log-trace mean counterterm cannot remove longitudinal cutoff escape

The exact homogeneous material-area Hamiltonian combines the positive configuration term, positive radiation rest term, and a total-variation term. Whenever the canonical momentum is nonnegative somewhere, these three bounds control the oscillation of the logarithmic trace by the energy and the logarithm of the Fourier cutoff. If the momentum is strictly negative everywhere, its nonconstant Fourier coefficients obey a distinct bound in terms of its mean. Together with the coherent quadrature estimates, these bounds show that any deterministic cutoff-dependent shift of the logarithmic trace mean leaves the reciprocal spectrum escaping to infinity in both reference coherent polarizations. The operator norm estimate is uniform in the shift for arbitrary fixed momentum mean. Dynamically quantized mean modes give strong escape.

## Oscillation bound for finite classical energy

At a fixed smooth expanding reference reading, let q and P be real trigonometric polynomials on a circle of period 2π and degree at most N≥1. The logarithmic canonical chart has R=R_* exp(q), u=P/R and R_*>0 constant. Fix the same exact positive material rest coefficient, reference scale factor, and conformal Hubble rate at every cutoff. The exact areal Hamiltonian H obeys

\[
 H\ge c\int e^q\,dx,\qquad H\ge c\int e^{u-q}\,dx,
 \qquad H\ge c\operatorname{TV}(u-2q/3)
 \tag{1}
\]

with a positive constant c independent of N. These estimates include the exact signed radiation momentum. They follow from the rest and momentum lower bounds of the positive matter energy.

[Exact reciprocal energy](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

Suppose P(x₀)≥0 at a point x₀, as is automatic if the mean of P is nonnegative. Then u(x₀)≥0 because R is positive everywhere. Put M=max q, m=min q, D=M−m, and E=1+H≥1. The total-variation inequality gives at every x

\[
 u(x)-q(x)
 \ge -q(x)/3-2M/3-c^{-1}H.                              \tag{2}
\]

To see this, compare the value of u−2q/3 at x with the value at x₀, which is at least −2M/3. Subtract q(x)/3.

For any nonzero Fourier coefficient of q, subtracting the constant m shows that the absolute value of the complex coefficient is at most D. The elementary derivative estimate from summing the frequencies is

\[
 \|q'\|_\infty\le N(N+1)D .
\]

The length of an interval on which q is within 1 of its maximum is at least a fixed positive multiple of [N²(1+D)]⁻¹. The same holds around its minimum. This follows by integrating the derivative estimate from the extremizing point. When D=0 the estimates still hold because the function is constant.

Use the maximum neighborhood in the first integral in (1), and the minimum neighborhood in (2) and the second integral in (1). With a uniform positive constant C large enough, let A=log(C E N²(1+D)). The resulting inequalities are

\[
 M\le A,\qquad (D-M)/3\le A+c^{-1}H .
\]

The harmless factor e or e^{1/3} coming from a one-unit neighborhood has been included in C. Adding yields D≤4A+3c⁻¹H. Since log E≤H and 4 log(1+D)≤D/2+C₁ for some numerical C₁, this proves

\[
                D\le C_2(H+1+\log N).                         \tag{3}
\]

All constants are independent of the means of q and P on the specified event. In particular (3) still holds when the symbol is evaluated at q+κ_N for an arbitrary deterministic constant κ_N depending on N. In this statement the rest coefficient, reference area, Hamiltonian normalization and the canonical momentum P are held fixed. The actual fields in the energy are q+κ_N and P.

## A block of high-frequency coherent coordinates

Use the cutoff containing longitudinal cosines and sines up to N. First prescribe the constant q and P modes, and quantize the common nonconstant profile coefficients. Let e_k=cos(kx)/√π be an orthonormal cosine basis for the coordinate pairing dx. Put I_N={ceil(N/2),...,N} and m_N=|I_N|. For any symbol argument q, the block vector q_I consisting of these coefficients satisfies

\[
    |q_I|_{\mathbb R^{m_N}}\le \|q-\min q\|_{L^2(dx)}
                                       \le \sqrt{2\pi}\,D.     \tag{4}
\]

The block is unchanged by a constant shift. Equations (3) and (4) give |q_I|≤C₃(H+1+log N).

At either fixed reference sound or frozen areal coherent metric, the joint reading of the distinct mode quadratures is the convolution of their joint sharp probability measure with independent Gaussian noises. The noise variances for q_k are at least d²k, where d>0 is fixed at a fixed positive Planck parameter. The reference momentum normalization and mode metric are independent of the cutoff. This formula applies to arbitrary normalized input states, including correlations among the modes. [Reference covariance and quadrature law](https://github.com/the-omega-institute/trureturing-experiments/blob/1d92d233dfdf31fc516046c41cf82790641cdecb/experiments/quantum-geometry/radiation-reciprocal-continuum-obstruction/README.md)

The Gaussian block therefore has a density bounded by (2π d² N/2)^{-m_N/2}. The convolution with a normalized probability measure has the same upper bound. For a Euclidean ball of radius r in dimension m, its volume is at most (2π e/m)^{m/2}r^m. An elementary proof bounds the indicator of the ball by exp(m/2) exp(−m|x|²/(2r²)), then integrates each coordinate. Combining the estimates and m_N≥N/2 gives a uniform bound

\[
 \mathbb P_\rho(|q_I|\le r)\le (C_4 r/N)^{m_N}.                 \tag{5}
\]

The constants in (5) depend on the fixed Planck parameter and reference reading. Choose ε>0 sufficiently small that C₃C₄ε<1/4. For all sufficiently large N, equations (3)–(5) yield

\[
 \sup_{\rho:\operatorname{Tr}\rho=1}
 \mathbb P_\rho(H(q+\kappa_N,P)\le\epsilon N,\;\max P\ge0)
       \le 2^{-m_N}.
\]

This is uniform in the shift κ_N and the momentum mean. The probability concerns the classical symbol evaluated on coherent readings.

## The negative-momentum alternative

On the event P<0 everywhere, the cosine coefficients satisfy

\[
 |P_k|=\left|\int Pe_k\,dx\right|
       \le \frac1{\sqrt\pi}\int |P|\,dx
       =2\sqrt\pi |\bar P|.
\]

Thus the high-frequency P block has Euclidean norm at most 2√π |P̄| √m_N. The coherent noise of each such P coefficient also grows in both reference metrics. Indeed at the background the canonical differential is P=R_* u. The sound representation gives u=(P_c−2ℋq_c)/C_*, and the frozen variable gives u=√(2A_f)q_f. In their respective normalized oscillator coordinates the variances are

\[
  \sigma_{P,k,s}^2=
    \frac{\hbar R_*^2}{2C_*^2}
       (\omega_k+4\mathcal H^2/\omega_k),
  \qquad
  \sigma_{P,k,f}^2=\frac{\hbar R_*^2 A_f}{\Omega_f}.
\]

Both grow proportionally to k with strictly positive limiting proportionality constants. The Gaussian block density argument in (5) therefore also applies to P. For any fixed M₀≥0,

\[
 \mathbb P_\rho(P<0\text{ everywhere},\;|\bar P|\le M_0)
     \le (C_6 M_0/\sqrt N)^{m_N}.                       \tag{6}
\]

The event on the left implies the stated P block ball, so the estimate requires no probabilistic independence from the mean or from q. It holds also if the mean is quantized.

For a prescribed mean P̄ of arbitrary sign, set M₀=|P̄|. Combining the two alternatives and the complement of the low-energy event, the reciprocal symbol b_N=(1+H(q+κ_N,P))⁻¹ has coherent operator bounded by

\[
    \|B_N\|\le 2^{-m_N}+(C_6 M_0/\sqrt N)^{m_N}
                   +\frac{1}{1+\epsilon N}\le C_5/N.     \tag{7}
\]

The last inequality holds for all sufficiently large cutoff at fixed M₀. Hence the nonnegative self-adjoint spectral inverse K_N=B_N⁻¹−1 has bottom at least N/C₅−1. A deterministic mean shift of the logarithmic trace, including one chosen to cancel the exponential's vacuum variance, cannot yield a finite unrenormalized reciprocal energy in this model.

If the mean is quantized, first restrict the same probability estimate to |P̄|≤M₀. The complement has probability given by the mean-mode coherent marginal, which is tight for every fixed vector with consistent Fock embedding and a fixed mean-mode metric. Its probability tends to zero as M₀→∞. Taking N→∞ first, the expectation of B_N tends to zero, uniformly in the deterministic shift κ_N. The inequality 0≤B_N≤1 upgrades this to strong convergence on each such vector, hence on the full Fock space by density. Bounded-energy spectral projections of K_N converge strongly to zero by their positive form bound (1+E)B_N.

The result keeps the reference scale, rest-law coefficient, coherent metric, canonical momentum and energy normalization fixed while permitting any cutoff-dependent shift of the actual logarithmic trace mean. For the prescribed mean estimate the threshold in (7) may depend on the fixed momentum mean. For the quantized mean estimate the reference marginal must be the same at every cutoff.

## Replay

The standard-library companion checks the pinned sources, the derivative and oscillation estimates on explicit trigonometric fields, the negative-momentum Fourier bound and the two types of high-dimensional Gaussian small-ball estimates. The analytic derivation supplies the uniform cutoff result.

~~~sh
python3 -B ch39-radiation-mean-counterterm-obstruction.py
~~~
