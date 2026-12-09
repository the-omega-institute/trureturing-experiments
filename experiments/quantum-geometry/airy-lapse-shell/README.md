# The original lapse and fixed-density shells at zero shape momentum

In the isotropic shape-momentum fiber, two classically equivalent forms of the homogeneous radiation constraint have different spectral behavior. The symmetric original-lapse operator has infinitely many negative eigenvalues accumulating at zero. Its Gaussian time average still gives a finite zero-shell pairing. The sharp symmetric time integral has persistent oscillations. [Research issue #2013](https://github.com/the-omega-institute/trureturing-experiments/issues/2013) · [Fixed-density spectral shell](https://github.com/the-omega-institute/trureturing-experiments/pull/2012)

## The symmetric original-lapse operator

Let \(k_0>0\) be the fixed-density wave number and fix the zero shape-momentum fiber. Use the representative
\[
S=\ell^{-1/2}(-\partial_\ell^2-k_0^2)\ell^{-1/2}
\]
on the scale half-line. The original scalar row motivates the factor \(\ell^{-1}\). Its overall constant and sign are absorbed into the group parameter here. The unitary change \(f=\sqrt{\ell}\,u\) takes \(L^2(d\ell)\) to the weighted realization on \(L^2(\ell\,d\ell)\), with eigenvalue equation
\[
-u''-k_0^2u=\lambda\ell u.
\]

We use the Friedrichs realization from compactly supported smooth \(u\). Its form is \(\int (|u'|^2-k_0^2|u|^2)d\ell\). For every \(r>0\), Cauchy–Schwarz at the Dirichlet endpoint and the weighted tail give
\[
\int_0^\infty |u|^2d\ell\le\frac{r^2}{2}\int_0^\infty |u'|^2d\ell
+\frac1r\int_0^\infty \ell|u|^2d\ell .
\]
Taking small \(r\) proves the lower bound and equivalence of the shifted form norm to the derivative and weighted norms. The form closure has \(u(0)=0\). Both independent local solutions are in \(L^2(\ell\,d\ell)\) near zero. At infinity the nonreal Airy equation has a unique square-integrable solution up to a factor. We use the Weyl spectral measure \(\rho\) with the regular solution \(u_\lambda(0)=0,\ u_\lambda'(0)=1\). [Weighted Sturm–Liouville spectral transform](https://arxiv.org/abs/1208.4677)

## Negative Airy levels and the positive continuum

For \(z\) in the upper half-plane, let \(\kappa=(-z)^{1/3}\) with \(\arg(-z)\in(-\pi,0)\). The decaying Airy solution yields the boundary logarithmic derivative
\[
m(z)=\kappa\,\frac{\operatorname{Ai}'(-k_0^2/\kappa^2)}
                      {\operatorname{Ai}(-k_0^2/\kappa^2)}.
\]
For negative \(\lambda\), the eigenvalues are \(-\mu_j\), where the positive numbers \(a_j\) satisfy \(\operatorname{Ai}(-a_j)=0\) and
\[
\mu_j=k_0^3a_j^{-3/2}.
\]
These are simple poles. Differentiating the Airy argument in \(m(z)\) at \(z=-\mu_j\) gives the exact spectral weight
\[
\rho(\{-\mu_j\})=-\operatorname{Res}_{z=-\mu_j}m(z)
=\frac{3\mu_j^2}{2k_0^2}.
\]
Airy zero asymptotics give \(\mu_j\sim b/j\), with \(b=2k_0^3/(3\pi)\). The first index with \(\mu_j<\epsilon\) is asymptotic to \(b/\epsilon\), and the sum of \(j^{-2}\) from that index is asymptotic to \(\epsilon/b\). Hence \(\rho((-\epsilon,0))=(k_0/\pi)\epsilon+o(\epsilon)\). [Airy zeros and their asymptotic expansion](https://dlmf.nist.gov/9.9.iv)

At \(\lambda>0\) put \(a=-k_0^2\lambda^{-2/3}\). The Airy connection formula gives the boundary logarithmic derivative of \(\operatorname{Bi}(a-\lambda^{1/3}\ell)+i\operatorname{Ai}(a-\lambda^{1/3}\ell)\). Its positive imaginary part, using the Airy Wronskian and Stieltjes inversion, gives the density
\[
\frac{d\rho}{d\lambda}=
\frac{\lambda^{1/3}}{\pi^2(\operatorname{Ai}(a)^2+\operatorname{Bi}(a)^2)}
\longrightarrow \frac{k_0}{\pi}\quad(\lambda\downarrow0).
\]
The last limit uses the leading sine and cosine asymptotics of the two Airy functions. At zero, the Dirichlet solution is \(\sin(k_0\ell)/k_0\), which is outside the weighted Hilbert space. There is no zero eigenvalue. [Airy connections and Wronskian](https://dlmf.nist.gov/9.2) · [Oscillatory Airy asymptotics](https://dlmf.nist.gov/9.7)

## The two time averages

For a compactly supported coordinate seed \(\psi\in L^2(d\ell)\), its regular spectral value is \(\int \sqrt{\ell}\,\overline{u_\lambda(\ell)}\psi(\ell)\,d\ell\). It is continuous at zero by parameter dependence of the ODE on the compact support. Its spectral measure \(\nu_\psi\) has one-sided cumulative slopes equal to \(k_0/\pi\) times the squared modulus of this value at zero. The normalized Gaussian average of \(e^{itS}\) corresponds to the spectral kernel \(T(2\pi)^{-1/2}\exp(-T^2\lambda^2/2)\). Rescaling the local cumulative measures gives the same constant limit from both halves together, namely
\[
Q_S(\psi)=\frac1{\pi k_0}\left|
     \int_0^\infty \sqrt{\ell}\sin(k_0\ell)\psi(\ell)\,d\ell
     \right|^2 .
\]
For instance, integration by parts against the sum of the two radial cumulative measures converts the local slope into the Gaussian integral. Finiteness of \(\nu_\psi\) makes the contribution away from zero tend to zero. Polarization gives the pairing of two seeds.

The sharp symmetric time integral over \([-T,T]\) with the same factor \(1/(2\pi)\) gives \(F_\psi(T)=\int \sin(T\lambda)/(\pi\lambda)\,d\nu_\psi(\lambda)\). For a frequency \(\mu_j\) whose negative eigenvalue is seen by the seed, this function has the nonzero Fourier–Cesàro coefficient \(\nu_\psi(\{-\mu_j\})/(2\pi i\mu_j)\). To see this, integrate \(e^{-i\mu_j t}\sin(t\lambda)/\lambda\) against \(dt/T\) on \([0,T]\). Integration by parts bounds the average by \(2/\mu_j\) uniformly in \(\lambda\), and the pointwise limit vanishes outside the two frequencies \(\pm\mu_j\), apart from a possible contribution at zero. The measure has no atom at zero or at \(+\mu_j\). Dominated convergence therefore gives the stated coefficient. An ordinary finite limit of \(F_\psi(T)\) would give zero coefficient. Every nonzero compactly supported coordinate seed sees at least one negative eigenvalue, since its regular spectral transform is entire in \(\lambda\) and the negative eigenvalues accumulate at zero. A vanishing transform would imply a zero seed by spectral unitarity.

The fixed-density average from the sine transform on this fiber has quadratic form
\[
Q_D(\psi)=\frac{4k_0}{3\pi D_0}
\left|\int_0^\infty\sin(k_0\ell)\psi(\ell)\,d\ell\right|^2 .
\]
The Gaussian original-lapse and fixed-density pairings are proportional after the compact seed map \(\psi\mapsto\sqrt{\ell}\psi\). On identical coordinate seeds they are in general different. The resulting single-fiber spaces each have one nonzero shell amplitude. The comparison concerns a specified boundary condition, ordering, and averaging prescription, in the exactly isotropic homogeneous fiber. [Constraint rescaling in refined algebraic quantization](https://arxiv.org/abs/1107.1092)

## Replay

With Python and SciPy installed, run the command from this directory.

    python3 -B ch39-airy-lapse-shell.py

The replay checks the negative atom weights against direct Airy eigenfunction quadrature, the positive continuum through its near-zero density, and the cumulative negative-side slope with an asymptotically estimated series tail. The formulas above give independent analytic limits.
