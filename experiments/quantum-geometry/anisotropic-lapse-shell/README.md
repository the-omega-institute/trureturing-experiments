# The anisotropic original-lapse shell near zero

On each fixed Hardy-admissible shape-momentum fiber of the homogeneous marked radiation model, the symmetric original-lapse operator has a Gaussian zero-shell form. The two one-sided spectral measures have the same linear coefficient at zero, including at the critical inverse-square coupling. The coefficient is controlled by the outgoing Hankel solution of the unweighted equation at zero. [Research issue #2017](https://github.com/the-omega-institute/trureturing-experiments/issues/2017) · [Isotropic Airy calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2014)

## The weighted operator and regular endpoint

Fix \(k_0>0\), \(0\le\nu\le1/2\), and \(g=\nu^2-1/4\). The physical shape momentum has \(\nu^2=1/4-9A p_\beta^2/\hbar^2\) in the direct ordering. Use the symmetric original-lapse operator
\[
S_\nu=\ell^{-1/2}(-\partial_\ell^2+g/\ell^2-k_0^2)\ell^{-1/2}.
\]
The change \(f=\sqrt{\ell}\,u\) leads to \(L^2(\ell\,d\ell)\) and the weighted equation \(-u''+(g/\ell^2-k_0^2)u=z\ell u\).

For its Friedrichs realization on the weighted space write \(u=\ell^\alpha v\), where \(\alpha=1/2+\nu\). The unshifted inverse-square form on compactly supported functions is \(\int\ell^{2\alpha}|v'|^2\,d\ell\) by the ground-state identity. An arbitrary \(\epsilon>0\) admits
\[
\int |u|^2\,d\ell
\le\epsilon\int\ell^{2\alpha}|v'|^2\,d\ell
 +C_\epsilon\int\ell |u|^2\,d\ell .
\]
For this estimate choose \(y\in[r,2r]\) with \(|v(y)|^2\le C r^{-2-2\alpha}\int_r^{2r}\ell |u|^2d\ell\). On \(0<x<r\), bound \(v(x)-v(y)\) by Cauchy–Schwarz with weights \(s^{2\alpha}\), \(s^{-2\alpha}\) on \([x,y]\). Integrating in \(x\) gives a coefficient at most \(Cr^2\) on the derivative form, since
\[
\int_0^r x^{2\alpha}\int_x^{2r}s^{-2\alpha}\,ds\,dx
\le\frac{2r^2}{2\alpha+1}.
\]
The part \(x\ge r\) costs \(r^{-1}\) in the weighted norm. Taking \(r\) small proves the estimate and gives semiboundedness. The regular solution \(\phi_z(x)=x^\alpha v_z(x)\) has \(v_z(0)=1\). It obeys
\[
v_z(x)=1-\int_0^x\int_0^s (t/s)^{2\alpha}(k_0^2+zt)v_z(t)\,dt\,ds.
\]
This converges by Volterra iteration and gives continuous dependence on \(z\) on compact intervals, including for the derivative away from zero. The second local branch has infinite derivative form. At the critical \(\nu=0\) it contains a logarithm. The regular branch is locally in the Friedrichs form closure, using a logarithmic cutoff at zero when \(\nu=0\). [The unweighted regular inverse-square realization](https://arxiv.org/pdf/1604.03340#page=5)

## The outgoing solution as \(z\to0\)

Fix a sector \(0<\arg z\le\pi-\delta\) of the upper half-plane. Write \(Q_z(x)=k_0^2+zx\), \(p_z=\sqrt{Q_z}\) with positive real part, and \(\theta_z(x)=\int_R^x p_z(s)\,ds\). For \(x\ge R>0\), the WKB basis \(h_\pm=Q_z^{-1/4}\exp(\pm i\theta_z)\) has Wronskian \(-2i\) and satisfies \(h_\pm''+(Q_z-r_z)h_\pm=0\), with residual
\[
r_z=\frac{5z^2}{16Q_z^2}.
\]
The outgoing solution \(u_z=h_+v\) obeys the terminal Volterra equation
\[
v(x)=1+\int_x^\infty
  \frac{\exp(2i\int_x^y p_z(s)\,ds)-1}{2i p_z(y)}
  \left(\frac{g}{y^2}-r_z(y)\right)v(y)\,dy.
\]
The exponential has modulus at most one. Also \(|Q_z(y)|\ge c_\delta(k_0^2+|z|y)\), so the integral of an absolute kernel bound from \(R\) to infinity is at most \(C_\delta(|g|/(k_0R)+|z|/k_0^3)\). The successive approximations give a bounded solution for which \(v(x)\to1\) at infinity. It gives the weighted square-integrable outgoing solution for nonreal \(z\). The other independent solution grows in this sector, so the infinity endpoint is limit-point.

For fixed \(x\) the inverse-square part of the kernel converges under its integrable bound and the residual part tends to zero in integral norm. The series for \(v\) then converges to its \(z=0\) outgoing counterpart. Differentiating the kernel in \(x\) again has an integrable bound at fixed \(x\), because it contributes \(p_z(x)\exp(2i\int_x^y p_z)/p_z(y)\) up to sign. Thus \(u_z,u_z'\) converge at \(R\), and ordinary differential-equation propagation extends this convergence on each compact interval in \(0<x<\infty\). The limit is proportional to \(\sqrt{x}\,H_\nu^{(1)}(k_0x)\), since it is outgoing with constant wave number \(k_0\). [Liouville–Green approximation](https://dlmf.nist.gov/2.7.iii) · [Large-argument Hankel asymptotics](https://dlmf.nist.gov/10.17)

## Rescaled spectral measure and the shell form

In the weighted representation, the resolvent kernel is
\[
-\frac{\phi_z(x_<)u_z(x_>)}{\phi_z u_z'-\phi_z' u_z}.
\]
At zero the regular solution is \(C_\nu\sqrt{x}\,J_\nu(k_0x)\) for \(C_\nu=\Gamma(1+\nu)(2/k_0)^\nu\). The Bessel Wronskian makes the limiting denominator nonzero. On transforming to the coordinate Hilbert space, the imaginary part of the limiting kernel is \((\pi/2)xy J_\nu(k_0x)J_\nu(k_0y)\). For a compactly supported coordinate seed \(\psi\), with vector spectral measure \(\mu_\psi\), this gives along each nonreal upper ray
\[
\lim_{\epsilon\downarrow0}\operatorname{Im}\langle\psi,(S_\nu-\epsilon z)^{-1}\psi\rangle
=\pi d_\psi,\qquad
d_\psi=\frac12\left|\int_0^\infty x J_\nu(k_0x)\psi(x)\,dx\right|^2.
\]
The formula holds first for support in a compact interval inside the half-line. [Weyl spectral and Green functions](https://arxiv.org/abs/1208.4677) · [Bessel Wronskians](https://dlmf.nist.gov/10.5)

Set \(\mu_\epsilon(E)=\epsilon^{-1}\mu_\psi(\epsilon E)\). The finite measures \((1+t^2)^{-1}d\mu_\epsilon(t)\) have bounded mass by the resolvent estimate at \(z=i\). On the one-point compactification of the real line take a subsequential weak limit. Its mass \(b\) at infinity contributes \(b\operatorname{Im}z\) to the limiting Poisson integral, because \((1+t^2)\operatorname{Im}z/|t-z|^2\) tends to \(\operatorname{Im}z\) as \(|t|\to\infty\). The constant limit \(\pi d_\psi\) forces \(b=0\) by testing \(z=iy\) as \(y\to\infty\). Uniqueness of the Poisson integral then identifies every limit as \(d_\psi\,dt/(1+t^2)\). Thus \(\mu_\psi((-\epsilon,0))/\epsilon\) and \(\mu_\psi((0,\epsilon))/\epsilon\) both tend to \(d_\psi\). There is no atom at zero. The normalized Gaussian shell average from the isotropic calculation converges to \(d_\psi\), by applying the weak limit with its decaying test kernel.

The fixed-density Hankel shell on the same fiber gives
\[
Q_D(\psi)=\frac{2k_0^2}{3D_0}
       \left|\int_0^\infty \sqrt{x}\,J_\nu(k_0x)\psi(x)\,dx\right|^2.
\]
Consequently the Gaussian lapse and fixed-density forms agree up to a constant after the local seed map \(\psi\mapsto\sqrt{x}\psi\). The calculation treats each fixed anisotropy fiber and the specified ordering. The inhomogeneous constraint remains open. [Fixed-density Hankel shell](https://github.com/the-omega-institute/trureturing-experiments/pull/2012)

## Replay

With Python and SciPy installed, run the command from this directory.

    python3 -B ch39-anisotropic-lapse-shell.py

The replay solves the complex Riccati equation backward from outgoing data at a finite radius. It compares two terminal radii and checks the Weyl slope and diagonal Green factor against the exact Hankel values along a sequence approaching zero. The Volterra argument supplies the infinite-tail and spectral limits.
