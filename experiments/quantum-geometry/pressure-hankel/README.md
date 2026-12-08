# The fixed marked density shell in the homogeneous radiation model

Choose the direct scale ordering and Friedrichs boundary condition for the exact homogeneous marked radiation sector. On the shape-momentum band where the ordered radicand is nonnegative, the positive-density constraint has a physical Hilbert space obtained by group averaging on one explicit spectral shell. Its large-scale waves in each shape fiber have a fixed reflection phase between the two signs of scale momentum. [Research issue #2011](https://github.com/the-omega-institute/trureturing-experiments/issues/2011) · [Exact homogeneous radicand and the Hardy threshold](https://github.com/the-omega-institute/trureturing-experiments/pull/2010)

## Spectral coordinates

Let \(\ell>0\) be the scale and let \(\sigma=p_\beta\) be the Fourier momentum of the real trace-free shape coordinate. Use \(A=2/3+c_2>0\), standard constant \(\hbar>0\), and \(K=18A M_P^2 C V^2\) from the classical marked radiation constraint. Restrict the kinematic Hilbert space to the closed band \(I=[-\hbar/(6\sqrt A),\hbar/(6\sqrt A)]\) of shape momenta. With its Lebesgue measure the endpoints have zero weight. Their individual radial fibers still have a Friedrichs realization. Set
\[
\nu(\sigma)=\sqrt{\frac14-\frac{9A\sigma^2}{\hbar^2}}\in[0,1/2].
\]
The scale operator \(B_\sigma\) of the chosen ordering is the Friedrichs realization of
\[
\hbar^2\left(-\partial_\ell^2+
        \frac{\nu(\sigma)^2-1/4}{\ell^2}\right).
\]
For \(\nu>0\) this boundary condition selects the regular \(\ell^{1/2+\nu}\) branch. At \(\nu=0\) it selects the \(\ell^{1/2}\) branch without a logarithmic term.

The order-\(\nu(\sigma)\) Hankel transform with kernel \(\sqrt{k\ell}\,J_{\nu(\sigma)}(k\ell)\) is unitary from \(L^2(d\ell)\) to \(L^2(dk)\) and diagonalizes \(B_\sigma\) as \(\hbar^2 k^2\). The fiber transforms form a measurable family because the kernel varies continuously in \(\sigma\) against compactly supported smooth functions. Such functions give a dense subset, and the individual transforms have unit norm. Taking their direct integral gives \(L^2(I\times\mathbb R_+,d\sigma\,dk)\). The signed fixed-density constraint is multiplication by \(d(k)-D_0\), with
\[
d(k)=\left(\frac{\hbar^2 k^2}{K}\right)^{3/4},\qquad D_0>0 .
\]
It is self-adjoint on its multiplication domain. [Dereziński and Richard, Friedrichs realization and Theorem 4.7](https://arxiv.org/pdf/1604.03340#page=19) · [Hankel kernel normalization](https://dlmf.nist.gov/10.22.E76)

## The physical shell

Use smooth compactly supported spectral seeds in the interior of \(I\times\mathbb R_+\). Averaging the unitary constraint group with measure \(dt/(2\pi)\) gives the distribution \(\delta(d(k)-D_0)\). For example, multiplying the time integrand by \(\exp(-\epsilon t^2/2)\) gives a Gaussian approximate identity in \(d-D_0\). The unique positive shell and its weight are
\[
k_0=\frac{\sqrt K}{\hbar}D_0^{2/3},
\qquad
\frac{1}{d'(k_0)}=\frac{2k_0}{3D_0}.
\]
Indeed \(d'(k)=(3/2)d(k)/k\). Changing variables from \(k\) to \(d(k)-D_0\) makes the Gaussian limit the usual point evaluation with this Jacobian. Hence for seeds \(\psi,\phi\) the physical pairing is
\[
\frac{2k_0}{3D_0}\int_I
   \overline{\psi(\sigma,k_0)}\phi(\sigma,k_0)\,d\sigma .
\]
Every smooth compactly supported shape amplitude is realized as a shell value by multiplying by a smooth compactly supported radial seed equal to one at \(k_0\). After quotienting by zero shell values, completion gives \(L^2(I,d\sigma)\), with the shell amplitude multiplied by \(\sqrt{2k_0/(3D_0)}\). This is the physical Hilbert space for the specified ordered homogeneous constraint and boundary condition. [Marolf, single-constraint group averaging](https://arxiv.org/abs/gr-qc/9508015)

## Scale-momentum reflection

The regular radial solution at \(k_0>0\) has large-\(\ell\) asymptotic
\[
\sqrt{k_0\ell}\,J_\nu(k_0\ell)
=\sqrt{\frac{2}{\pi}}\cos(k_0\ell-\theta_\nu)+O(\ell^{-1}),
\qquad \theta_\nu=\frac{\pi\nu}{2}+\frac{\pi}{4}.
\]
The classical magnitude of the asymptotic scale momentum on the shell is \(\hbar k_0\). The wave \(e^{-ik_0\ell}\) has negative scale momentum and corresponds to expansion in the convention \(p_\ell=-9A M_P^2 V\ell\dot\ell/N\). In that wave basis the amplitude of \(e^{ik_0\ell}\) divided by the amplitude of \(e^{-ik_0\ell}\) is \(\exp[-i(\pi\nu+\pi/2)]\), of unit modulus. In each momentum fiber a nonzero physical solution therefore has both large-scale signs with this phase relation. Equivalently the two wave amplitudes of a packet are tied by multiplication by that nonvanishing phase in the shape-momentum representation. These are asymptotic scale-momentum labels for the specified constrained wave function. A relational time prescription, other orderings and the inhomogeneous constraint remain open. [Bessel asymptotics](https://dlmf.nist.gov/10.17.E3)

## Replay

    python3 -B ch39-pressure-hankel.py

The rational replay checks the dispersion, spectral shell, Jacobian and regular Frobenius coefficients at the isotropic and critical fibers and an intermediate momentum. The analytic Hankel theorem supplies unitarity and the continuum spectral resolution.
