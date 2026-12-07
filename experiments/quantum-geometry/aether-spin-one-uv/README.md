# High-momentum spin-one matter cut

On the free spin-one ray \(\Omega=K/\sqrt2\) of the original flat matter doublet, the light–light density grows as \(3K^4/(1280\pi)\) in the canonical wave-source convention. The heavy–light density converges to a finite positive value, and the heavy–heavy channel is closed. [Spin-one cut and normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/1641) · [Leading probability width](https://github.com/the-omega-institute/trureturing-experiments/pull/1642) · [Research issue #1647](https://github.com/the-omega-institute/trureturing-experiments/issues/1647)

## Scaled radial phase space

Use the original \(C=\operatorname{diag}(1/4,3/4)\) and noncommuting mass matrix. Let \(\alpha=1/2,\ \beta=\sqrt3/2\) be the light and heavy limiting speeds and \(s_1=1/\sqrt2\). For a daughter pair with magnitudes \(r=Kx\), \(s=Ky\), the triangle condition is \(|x-y|\le1\le x+y\). The transverse momentum squared is \(K^2 P^2\), with
\[
 P^2=\frac{[(x+y)^2-1][1-(x-y)^2]}{4}.
\]
In cylindrical coordinates about \(\mathbf K\), the unconstrained measure is \(d^3\mathbf p=rs\,dr\,ds\,d\varphi/K\). Denote \(E_a(Kx)/K=e_a(x;K)\) and \(\Gamma_{ab}=v_a(Kx)^{\mathsf T}(I-C)v_b(Ky)\). The canonical wave source is \(O_A=e\cdot J/\sqrt{c_{14}}\) with \(c_{14}=1/2\) and unit transverse \(e\). The azimuthal integral of \((e\cdot\mathbf p)^2\) is \(\pi K^2P^2\). With \(\nu=1\) for distinguishable daughters and \(1/2\) for identical daughters, the contribution is therefore
\[
 \rho_{ab}=
 \frac{\nu K^4}{16\pi c_{14}}
 \int_{\triangle}
 \frac{xy\,P^2(e_b-e_a)^2|\Gamma_{ab}|^2}{e_a e_b}
 \delta(s_1-e_a-e_b)\,dx\,dy .
\]

The scaled shells stay in a fixed compact set by the positive lower bound on speed. The radii remain uniformly away from zero at large \(K\). A scaled zero radius in a subsequential limit would make the other radius one by the triangle condition and would force \(s_1=\alpha\) or \(\beta\). Both alternatives are excluded. On this positive-radius region the energies, projectors and energy derivatives converge uniformly to their principal-symbol values. The delta integration in \(y\) uses \(E_b'(Ky)\), which stays bounded away from zero. At the limiting intersections each active triangle edge crosses the straight energy line transversely, so the endpoints and remaining integrands have regular expansions in \(K^{-2}\). These facts justify the following coefficient limits. They also bound the correction by \(O(K^{-2})\) for each fixed scaled integral after factoring its leading power.

## The light–light coefficient and mixed limit

For the two light daughters \(e_a\to\alpha x,\ e_b\to\alpha y,\ \Gamma_{LL}\to3/4\). The limiting shell has \(x+y=\sqrt2\). Its two endpoints obey \(x-y=\pm1\). Substituting \(u=x-y\), the transverse and energy-difference integral becomes
\[
 \int P^2(x-y)^2\,dx
 =\frac18\int_{-1}^{1}u^2(1-u^2)\,du
 =\frac1{30}.
\]
The remaining factor is \((3/4)^2/(32\pi c_{14}\alpha)\). At \(c_{14}=\alpha=1/2\), this gives \(\rho_{LL}=3K^4/(1280\pi)+O(K^2)\).

For the heavy–light pair write \(y=\sqrt2-\sqrt3 x\). The admissible limiting interval is
\[
 x_-=\frac{\sqrt2-1}{\sqrt3+1}
 \ \le x\le\
 x_+=\frac{\sqrt2-1}{\sqrt3-1}.
\]
For \(t=r^2-13/16\), the heavy and light eigenvectors are proportional to \((1,u(r))\) and \((-u(r),1)\), where \(u(r)=(\sqrt{t^2+36}+t)/6\). Thus \(K^2/u(Kx)\to 3/x^2\) and
\[
 K^2\Gamma_{HL}\longrightarrow
 \frac34\left(y^{-2}-3x^{-2}\right).
\]
The mixed limit is
\[
 \rho_{HL}^{\infty}=
 \frac{1}{16\pi c_{14}\beta\alpha^2}
 \int_{x_-}^{x_+} P^2(\alpha y-\beta x)^2
 \left[\frac34(y^{-2}-3x^{-2})\right]^2\,dx .
\]
The integrand is nonzero at the interior point \(x=y=\sqrt2/(1+\sqrt3)\), so the limit is strictly positive. The heavy–heavy energy sum is at least \(\beta K>s_1K\) at every \(K>0\).

The first-order coefficient of the probability width divided by the free frequency is \(\rho_{AA}/(2\Omega^2)=\rho_{AA}/K^2\) on this ray. It grows as \(3K^2/(1280\pi)\). The result controls the perturbative coefficient, with the weak-coupling expansion defined at fixed momentum. The momentum dependence of the full pole in a simultaneous high-momentum and weak-coupling limit is open.

The replay checks the light–light integral and its coefficient in exact rational arithmetic. It also computes both scaled integrals at finite momenta and reproduces the limiting mixed density of approximately \(0.256396\).

~~~sh
python3 ch39-aether-spin-one-uv.py
~~~
