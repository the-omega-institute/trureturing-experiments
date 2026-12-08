# Shape time in the homogeneous marked radiation sector

The shape coordinate is monotone on either nonzero momentum branch in the exact homogeneous model. With a specified logarithmic-scale ordering, its quantum evolution requires a boundary phase at infinite scale. The positive magnitudes of shape momentum in this prescription have no Hardy cutoff. [Research issue #2020](https://github.com/the-omega-institute/trureturing-experiments/issues/2020) · [The fixed-density Hardy band](https://github.com/the-omega-institute/trureturing-experiments/pull/2010)

## Classical clock interval

Use the marked radiation scalar in the diagonal homogeneous ansatz with scale \(\ell>0\), unit trace-free shape coordinate \(\beta\), and \(A=2/3+c_2>0\). Write \(x=\log\ell\), \(p_x=\ell p_\ell\), and \(K=18A M_P^2 C V^2\) in the conventions of the fixed-density shell. For a prescribed \(D_0>0\) the classical constraint is equivalent to
\[
p_x^2-9A p_\beta^2=K D_0^{4/3}e^{2x}.
\]
Let \(k_0=\sqrt K D_0^{2/3}/\hbar\). The homogeneous Hamilton equations give \(\dot\beta=N p_\beta/(M_P^2 V \ell^3)\) and \(\dot x=-N p_x/(9A M_P^2 V\ell^3)\), so \(p_\beta\ne0\) gives a monotone shape clock. On either branch of \(p_x\), take \(\omega=3\sqrt A |p_\beta|/\hbar\). The magnitude of the shape-time interval between \(x\) and infinity is
\[
3\sqrt A\int_x^\infty\frac{du}{\sqrt{1+(k_0 e^u/\omega)^2}}
=3\sqrt A\,\operatorname{arsinh}\!\left(\frac{\omega}{k_0 e^x}\right).
\]
It is finite. The clock interval towards \(x\to-\infty\) is infinite. [The marked homogeneous constraint and its normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/2010) · [Fixed-density wave number](https://github.com/the-omega-institute/trureturing-experiments/pull/2012)

## A family of self-adjoint shape-time generators

Quantize \(p_x^2-\hbar^2 k_0^2 e^{2x}\) in \(L^2(\mathbb R,dx)\) by the differential expression
\[
L=-\hbar^2\partial_x^2-\hbar^2 k_0^2 e^{2x}.
\]
The spectral equation \(L f=\hbar^2\omega^2 f\) becomes Bessel's equation of order \(i\omega\) in \(t=k_0e^x\). At \(x\to-\infty\) a nonreal spectral value has one square-integrable solution. At \(x\to\infty\) both independent solutions have amplitude \(O(t^{-1/2})\) and are square-integrable in \(dx=dt/t\). Thus there is one limit-circle endpoint. Its boundary data can be read in the two asymptotic waves \(t^{-1/2}e^{\pm i(t-\pi/4)}\), or defined by boundary Wronskians against \(J_0(t)\) and \(Y_0(t)\). The real boundary form vanishes on the self-adjoint one-dimensional boundary condition
\[
C_+=e^{i\chi} C_-,\qquad \chi\in\mathbb R/(2\pi\mathbb Z),
\]
where \(C_\pm\) are the two wave amplitudes. The same parameter is used for the whole domain. The inverse-square scale ordering used in the fixed-density construction is a different choice of constraint representative and ordering. [Attractive quantum Liouville operator](https://arxiv.org/abs/hep-th/9601111) · [Liouville minisuperspace extensions, section 2](https://doi.org/10.1140/epjc/s10052-018-6255-5)

Every such extension \(L_\chi\) has all of \((0,\infty)\) in its spectrum. Long truncated plane waves moving towards \(x\to-\infty\) give Weyl sequences for each positive energy, since the exponential potential vanishes there. The spectral operator \(H_\chi=\sqrt{L_\chi/(9A)}\) on the nonnegative spectral subspace is a self-adjoint generator. The convention \(i\hbar\partial_\beta\psi=H_\chi\psi\) chooses \(p_\beta=-H_\chi\). The generator is unbounded on this subspace. A unitary identification with the direct-order fixed-density Hilbert space that intertwines the shape momentum would preserve its spectrum. The fixed-density shape momentum is bounded by \(\hbar/(6\sqrt A)\). This gives a concrete inequivalence once the physical shape-momentum observable is specified. [Direct-order fixed-density space](https://github.com/the-omega-institute/trureturing-experiments/pull/2012)

## The reflection phase

For \(\omega>0\), write a mode as \(aJ_{i\omega}(t)+bJ_{-i\omega}(t)\), and let \(s=\pi\omega/2\). The large-\(t\) Bessel expansion gives amplitudes proportional to \(a e^s+b e^{-s}\) and \(a e^{-s}+b e^s\) in the two boundary waves. Imposing the boundary condition yields
\[
\frac{b}{a}=\frac{e^s-e^{i\chi}e^{-s}}{e^{i\chi}e^s-e^{-s}} .
\]
At \(x\to-\infty\), the positive momentum wave is incident towards the large-scale endpoint. The negative momentum wave is the reflected wave. Their ratio, from the small-\(t\) normalization of the Bessel modes, is
\[
\mathcal R_\chi(\omega)=
\frac{e^s-e^{i\chi}e^{-s}}{e^{i\chi}e^s-e^{-s}}
\left(\frac{k_0}{2}\right)^{-2i\omega}
\frac{\Gamma(1+i\omega)}{\Gamma(1-i\omega)} .
\]
It has unit modulus. The phase depends on the endpoint choice. For example, the first ratio is \(1\) at \(\chi=0\) and \(-1\) at \(\chi=\pi\). This is a reflection prediction of the specified shape-time evolution with its chosen boundary data. Selecting a boundary condition from the full coupled model and extending relational time to inhomogeneous quantum constraints remain open. [Large-argument Bessel asymptotics](https://dlmf.nist.gov/10.17) · [Small-argument Bessel normalization](https://dlmf.nist.gov/10.7)

## Replay

With Python and mpmath installed, run the command from this directory.

    python3 -B ch39-shape-clock.py

The replay checks the classical interval by quadrature, then constructs complex-order Bessel solutions and extracts their amplitudes independently at large and small scale. It checks two radii for convergence, unit reflection modulus, and the dependence on the endpoint phase.
