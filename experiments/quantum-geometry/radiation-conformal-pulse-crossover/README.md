# Small-amplitude transition from the linear trace to the outgoing trace

In the continuum radiation geometry with the fixed incoming vacuum of the post-pulse calculation, use fixed conformal units for time. For a compact radiation pulse \(a_\lambda=A\eta(1+\lambda u)\) let \(V=u''+2u'/s\), \(\mu_j=\int s^jV(s)ds\), and \(n\) be the first index with \(\mu_n\ne0\). Let \(F_\lambda=a_\lambda^2\Delta\langle\phi^2\rangle\), \(D_\lambda=A^2\int[(As)^{-2}-a_\lambda^{-2}]ds\). Outgoing continuum frequency integral for \(F_\lambda\) uses \(k(|w_\lambda|^2-1)\) in units \(\hbar/(4\pi^2)\). Decompose the exact free propagation after the pulse as
\[
 F_\lambda(\eta)=\frac{\hbar}{4\pi^2}\left[
  D_\lambda^2 J_\chi(\eta-b)+C_\lambda+
  \int_0^\infty\{A_\lambda(k)\cos(2k(\eta-b))+
                       B_\lambda(k)\sin(2k(\eta-b))\}\,dk\right].
\]
Here \(J_\chi(\tau)=\int\chi(k)\sin^2(k\tau)dk/k\). In the Fourier coefficients use \(U=w_\lambda(k,b)\), \(Z=w'_\lambda(k,b)\), with \(A_\lambda=(k|U|^2-(|Z|^2-D_\lambda^2\chi)/k)/2\), \(B_\lambda=\Re(U\overline Z)\). These vanish for \(\lambda=0\), extend smoothly to \(k=0\), and along with their first two \(\lambda\) derivatives have uniformly bounded weighted frequency derivatives of any fixed order. Analyticity of \(U,Z\) at zero with real symmetry and smooth compact potential scattering at infinity give the bounds. The constant is \(C_\lambda=\int[2k|\beta_\lambda(k)|^2-D_\lambda^2\chi(k)/(2k)]dk\). At zero the two singularities cancel, since \(2ik\beta_\lambda=e^{-ikb}(Z+ikU)\) and its squared modulus is even. Thus \(C_\lambda=O(\lambda^2)\). The first-order oscillatory part is the post-pulse Stieltjes expression of the previous experiment. The remainder from the second and higher amplitude derivatives is \(O(\lambda^2/\eta)\), with its \(j\)-th time derivative \(O(\lambda^2\eta^{-j-1})\) for fixed \(j\). For this bound expand jointly in \(\lambda\), multiply each oscillatory coefficient by \(k^j\) and integrate \(j+1\) times. The lower endpoint terms through order \(j-1\) vanish.

## Nonzero zeroth moment

If \(\mu_0\ne0\), then \(D_\lambda=\lambda\mu_0+O(\lambda^2)\). Put \(e=|\lambda\mu_0|\), \(L=\log(1/e)\), \(\eta=y/(eL)\). Formula \(\eta^6\Delta T=(\eta^2F''-2\eta F'+2F)/(2A^4)\) yields in these variables, uniformly with one derivative on each closed positive \(y\)-interval,
\[
 \frac{\eta^6\Delta T}{(\hbar/(8\pi^2A^4))e^2L}
     =1+\frac{3\operatorname{sgn}(\lambda\mu_0)}{y}+o(1).
\]
The coefficient for the Stieltjes tail \(F=(\hbar/8\pi^2)\lambda\mu_0/\eta\) is three in the scaled trace. The logarithm satisfies \(\log\eta/L\to1\). A negative product \(\lambda\mu_0\) gives a unique zero near \(y=3\) by \(C^1\) convergence, with opposite signs on the two sides. The same estimates give positivity for all later time by using their absolute form and taking a fixed \(y>3\) as the lower bound. Uniform estimates are on regular outgoing times away from pulse end. To make this global on the outgoing tail, fix any large \(R>b\) so the signed leading Stieltjes term controls its own error there. On \(R\le\eta\le y_-/[eL]\), with \(y_-<3\), the ratio of the log contribution to \(3e/\eta\) has upper limit at most \(y_-/3\), as \(\eta\log\eta\) is increasing for large \(\eta\). The constant \(O(e^2)\) error has vanishing ratio and the first-order remainder has ratio \(O(R^{-1})\). On \(\eta\ge y_+/[eL]\), with \(y_+>3\), the ratio of the negative linear term to the positive log term is bounded by its value at the lower endpoint, with limit \(3/y_+\). The other terms have smaller ratios. Together with the \(C^1\) limit on \([y_-,y_+]\), this gives precisely one zero for \(\eta\ge R\) when \(R\) is large enough and \(\lambda\) is small. For a positive product both leading terms have the same sign and the same estimates give positivity throughout that tail.

The unique late zero also has a second-order location in the inverse time variable. In the fixed conformal units,
\[
 \frac{3}{e\eta_*}
 =L-\log L+\log 3-\frac32
  -\frac{1}{\mu_0^2}\int\!\!\int V(s)V(r)\log|s-r|\,ds\,dr+o(1).
 \tag{1}
\]
Indeed \(C_\lambda/\lambda^2\) converges to \(\frac12\int_0^\infty (|\widehat V(2k)|^2-\mu_0^2\chi(k))\,dk/k\). From the same Taylor bound on the subtracted coefficients this expansion can be used at \(\eta_*\asymp1/(eL)\), where the nonconstant second-order remainder vanishes after division by \(e^2\). To evaluate the constant in combination with \(J_\chi\), replace \(\chi\) by \(e^{-k}\) in these two integrals. The change in \(C_\lambda\) cancels the change in the constant term of \(D_\lambda^2 J_\chi\), since the integral of \((\chi-e^{-k})\cos(2k\tau)/k\) tends to zero. One has \(J_{e^{-k}}=\tfrac14\log(1+4\tau^2)\). The other constant is given by
\[
 \int_0^\infty
   \frac{|\widehat V(2k)|^2-\mu_0^2e^{-k}}{k}\,dk
 =-\int\!\!\int V(s)V(r)\log(2|s-r|)\,ds\,dr .
\]
For justification, insert an Abel factor \(e^{-\delta k}\), interchange the regularized integrals, and use the logarithm of \((1+\delta)/|\delta-2i(s-r)|\). The bound by an integrable logarithmic singularity on the compact square gives the limit. The \(\log 2\) from \(J_{e^{-k}}\) cancels the one in this integral. Applying \(\eta^2\partial_\eta^2-2\eta\partial_\eta+2\) to \(\log\eta\) gives \(2\log\eta-3\). The root thus satisfies \(3/(e\eta_*)=\log\eta_*-\tfrac32-\mu_0^{-2}\int\int V(s)V(r)\log|s-r|+o(1)\). The leading location gives \(\log\eta_*=L-\log L+\log3+o(1)\), proving (1).

## Cancelled zeroth moment

If \(\mu_0=0\), then \(n\ge3\), \(D_\lambda=-3\lambda^2\int s^{-2}u^2ds+O(\lambda^3)\), and \(C_\lambda/\lambda^2\to C_2=2\int k|\partial_\lambda\beta_\lambda|_0|^2dk>0\) by smooth division at zero. In fact the Taylor coefficient of \(D_\lambda^2\) of order two is zero, and the first Born coefficient is \(O(k^2)\) since the moments at 0,1,2 vanish. Put \(p=n+1\) and \(\eta=y|\lambda|^{-1/p}\). Then
\[
 \frac{\eta^6\Delta T}{(\hbar/(4\pi^2A^4))\lambda^2}
   \longrightarrow C_2+\frac{(n+2)(n+3)}4\frac{\operatorname{sgn}(\lambda)\mu_n}{y^p}.
\]
For the same bound in \(C^1\) use the expansion with \(j\le3\), and \(D_\lambda^2\log\eta=o(\lambda^2)\) on the matched scale. The correction from the logarithm is positive at sufficiently late times. For each small \(\lambda\), the exact scaled trace is the sum of this log contribution, the constant \(C_\lambda\), the signed linear power tail and a remainder. Beyond a large fixed time \(R\) the remainder is \(O(\lambda^2/\eta+|\lambda|\eta^{-p-1})\). Below the transition interval the log term is \(o(\lambda^2)\) uniformly, since \(\log\eta=O(\log(1/|\lambda|))\) there. The ratio of the positive constant to the negative linear power is increasing up to the left endpoint, while the ratio of the negative power to the positive constant is decreasing past the right endpoint. Choosing endpoints on the two sides of the limiting zero and then \(R\) large gives opposite signs before and after this interval. The \(C^1\) limit gives exactly one zero in the interval. A positive linear coefficient instead gives positive trace throughout the sufficiently late tail by the same estimates. On the later scale \(\eta=\exp(x/\lambda^2)\) with \(x>0\) fixed, the normalized trace instead limits to \(C_2+\frac92x(\int u^2/s^2)^2\), since \(D_\lambda^2/\lambda^4\to9(\int u^2/s^2)^2\) and \(J_\chi\sim \frac12\log\eta\).

## Replay

The companion compares a spectrally integrated logarithmic constant with its spatial value and checks the two reduced crossover equations. The exact mode estimates above control the remainders of those equations. The box used to check the spectral identity is a quadrature fixture. The signed-pulse conclusions use smooth compact metric profiles.

~~~sh
python3 -B ch39-radiation-conformal-pulse-crossover.py
~~~

[Outgoing Born and finite-amplitude traces](https://github.com/the-omega-institute/trureturing-experiments/blob/2bb94baf20eaada6910290eee620568961dcf267/experiments/quantum-geometry/radiation-conformal-pulse-memory/README.md)
