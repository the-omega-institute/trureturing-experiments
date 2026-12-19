# Pure radiation covariances with arbitrary finite observation delays

Fix \(\eta_0<i<s_*<T<\infty\) in the spatially flat continuum semiclassical radiation model. There are distinct centered homogeneous and isotropic pure Hadamard states of the minimally coupled massless scalar with the same radial energy spectrum and the same exact radiation scale factor \(a(t)=At\) for \(t\ge\eta_0\). Their local Weyl restrictions agree on the truncated cone \(s_*<t<T,\ |x|<T-t\), and their nearby homogeneous metric histories through \(T\) agree under the hypotheses of the finite-horizon reconstruction. The construction uses a frequency-dependent phase and an exact correction on the late time half-line. The metric and classical radiation normalization are chosen together for the two states. [Earlier pure pairs and covariance conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/a434dfeddfe098501553fa0138d287d04d0fd595/experiments/quantum-geometry/radiation-pure-covariance-delay/README.md) · [Covariance reconstruction](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md) · [Local Weyl observations](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

## Correct the common profile on the late half-line

Use the Fourier transform \(\widehat b(\xi)=\int_{\mathbb R}e^{-i\xi t}b(t)\,dt\), with inverse having factor \(1/(2\pi)\). Write \(\xi=2k\), \(\mathfrak h=\hbar/(4\pi^2)\), \(A_0=\mathfrak h k\), and \(\gamma=\mathfrak h/360\). Fix \(0<\eta_b<d<\eta_0\). Start with the unrotated real spectra \(f_\mu\) in the earlier pure infrared construction with late start \(\eta_b\). Select a compact parameter interval \(I=[\mu_-,\mu_+]\) on opposite sides of its normalization root, within its nonnegative parameter range. The intercepts of the unrotated pure Wick profiles have strict opposite signs at these endpoints. The even functions
\[
 b_\mu(t)=2\int_0^\infty f_\mu(k)\cos(2kt)\,dk,
 \qquad \widehat b_\mu(\xi)=\pi f_\mu(|\xi|/2)
\]
are affine in \(\mu\) and equal \(-6\gamma/t^4\) on \(t\ge\eta_b\). Each \(b_\mu\) belongs to \(L^2(\langle t\rangle^6dt)\) and to \(H^j(\mathbb R)\) for every nonnegative integer \(j\). The weight follows from the two even tails, and the Sobolev bounds follow from the finite moments of the bounded spectra with the stated ultraviolet decay. Also \(f_\mu(0)>0\) is independent of \(\mu\). [Unrotated pure normalization and spectrum](https://github.com/the-omega-institute/trureturing-experiments/blob/4524362b2971de8ba6f0ac5e77aae3be58abdd20/experiments/quantum-geometry/radiation-pure-infrared-anomaly/README.md)

Choose \(b>0\) and \(M>0\) such that \(b-M<\min(\eta_0,2s_*-T)\). For integers \(n\ge1\), set \(\ell=M/(2n)\) and use the Fourier multiplier \(\mathcal U_n\) with symbol
\[
 u_n(\xi)=e^{iM\xi}m_\ell(\xi)^n,
 \qquad m_\ell(\xi)=\frac{1-i\ell\xi}{1+i\ell\xi}.
\]
The multiplier preserves real functions and is unitary on \(L^2\). For reflection \(Rh(t)=h(-t)\) it obeys \(R\mathcal U_nR=\mathcal U_n^{-1}\). Its real phase is \(M\xi-2n\arctan(\ell\xi)\), so \(u_n-1=O(\xi^3)\) and \(\operatorname{Re}u_n-1=O(\xi^6)\) at zero. The first derivative of the phase is \(M(\ell\xi)^2/(1+(\ell\xi)^2)\). The first three phase derivatives and the first three symbol derivatives are uniformly bounded on \(\mathbb R\) for fixed \(M\). The symbol converges pointwise to one and its derivatives of orders one through three converge pointwise to zero. The inverses have the same bounds. Dominated convergence and Plancherel therefore give strong convergence of both multipliers to the identity on \(L^2(\langle t\rangle^6dt)\) and separately on each \(H^j\).

Let \(\chi\) be real and smooth, equal to zero for \(t\le d\) and to one for \(t\ge\eta_0\), with bounded derivatives of all orders. On functions supported in \([d,\infty)\) define
\[
 H_n h=\chi\,\mathcal U_n^2Rh.
\]
For each fixed nonnegative integer \(j\) the norm of \(H_n\) from \(L^2([d,\infty))\) to \(H^j\) tends to zero exponentially in \(n\), up to polynomial factors. It also has this estimate to \(L^2(\langle t\rangle^6dt)\). To prove the estimate, let \(K_n\) be the inverse Fourier transform of \(m_\ell^{2n}\). Expanding \(m_\ell=-1+2/(1+i\ell\xi)\) shows that \(K_n\) consists of a Dirac mass at zero and a finite sum of one-sided gamma densities. The kernel of \(\mathcal U_n^2 R\) at positive \(t,s\) is \(K_n(t+s+2M)\). Fix \(0<c<1/2\) such that
\[
 M\left[\log\left(\frac{1+c}{1-c}\right)-2c\right]<cd,
 \qquad v=c/\ell.
\]
Such a \(c\) exists because the bracket is \(O(c^3)\). For \(x>0\), the representation of \(\partial_x^j K_n(x)\) is the inverse transform of \((i\xi)^j m_\ell(\xi)^{2n}\). Integrate by parts \(j+2\) times before shifting the contour to \(\operatorname{Im}\xi=v\). In distribution form multiplication by \(x^{j+2}\) gives the same operation up to a constant of modulus one. This removes polynomial terms supported at \(x=0\). On the shifted line, \(|m_\ell|\le(1+c)/(1-c)\). For fixed \(r\ge1\),
\[
 |m_\ell^{(r)}(z)|\le C_{r,c}\ell^r(1+\ell|\operatorname{Re}z|)^{-r-1}.
\]
Every term in the differentiated product has at least two derivatives on the power of \(m_\ell\). Leibniz's rule and the derivative bound give
\[
 \int_{\mathbb R}\left|\partial_z^{j+2}[(iz)^j m_\ell(z)^{2n}]\big|_{z=y+iv}\right|dy
 \le C_{j,M,c}(1+n)^{p_j}
       \left(\frac{1+c}{1-c}\right)^{2n}
\]
for an integer \(p_j\) depending only on \(j\). In detail, if \(a\le j\) derivatives land on the polynomial, its degree is \(j-a\). At least one factor of the remaining power of \(m_\ell\) is differentiated, so those derivatives decay in \(1+\ell|y|\) with power at least \((j+2-a)+1\). The resulting total power is at most \(-3\), with the factors of \(n\) and \(\ell^{-1}\) polynomial for fixed \(j,M\). This also justifies shifting the contour below the pole at \(i/\ell\). Consequently for \(t,s\ge d\),
\[
 |K_n^{(j)}(t+s+2M)|
 \le \frac{C_{j,M,c}(1+n)^{p_j}}{(t+s+2M)^{j+2}}
       \exp[-v(t+s-d)].
\]
Here the exponential follows from \(-2Mv+2n\log((1+c)/(1-c))\le vd\). For \(t,s\ge d\), \(t+s-d\ge d\). Its exponential also controls any fixed output polynomial weight. The square integral of the kernel with the output weight and any fixed number of output derivatives proves the stated operator estimates, including differentiation of \(\chi\).

For all sufficiently large \(n\) solve on the weighted space with support \([d,\infty)\)
\[
 h_{n,\mu}+H_n h_{n,\mu}=\chi(1-\mathcal U_n)b_\mu.
\]
The operator norm there tends to zero by the preceding kernel bound, so the Neumann series gives a unique real solution. The right side tends to zero in the weighted space and in every fixed Sobolev norm, uniformly over \(\mu\in I\) since \(b_\mu\) is affine. The kernel estimates and the equation show \(h_{n,\mu}\) tends to zero in those same norms and has all fixed Sobolev orders for each sufficiently large \(n\). Set
\[
 q_{n,\mu}=\mathcal U_n b_\mu+h_{n,\mu}+\mathcal U_n^2 R h_{n,\mu},
 \qquad p_{n,\mu}=\mathcal U_n^{-1}q_{n,\mu}.
\]
For \(t\ge\eta_0\), the equation gives \(q_{n,\mu}(t)=b_\mu(t)=-6\gamma/t^4\). The relation \(R\mathcal U_n R=\mathcal U_n^{-1}\) shows \(p_{n,\mu}=b_\mu+\mathcal U_n^{-1}h_{n,\mu}+R\mathcal U_n^{-1}h_{n,\mu}\) is real and even. It tends uniformly in \(\mu\) to \(b_\mu\) in the weighted space and separately in every fixed Sobolev norm. These equalities hold pointwise by smoothness.

Define \(f_{n,\mu}(k)=\widehat p_{n,\mu}(2k)/\pi\). It is real and has a \(C^2\) even extension. Indeed the time weight gives \(\int (1+t^2)|p_{n,\mu}|dt<\infty\) by Cauchy–Schwarz. The same estimate for the difference gives uniform \(C^2\) convergence of \(f_{n,\mu}\) to \(f_\mu\). The Sobolev norms give convergence in every fixed polynomial-weighted \(L^1\) norm in \(k\) by Plancherel and Cauchy–Schwarz. In particular \(f_{n,\mu}>0\) on a common neighborhood of zero for sufficiently large \(n\). The continuum construction below allows either sign at other momenta.

## Pure phases and exact normalization

Choose a nonzero real odd \(w\in C_c^\infty((-b,b))\). For positive \(k\) let \(z(k)\) be the real odd radial coefficient determined by \(\widehat w(2k)=i\pi z(k)/2\). With this convention \(w(t)=\int_0^\infty \operatorname{Re}[i z(k)e^{2ikt}]dk\). The coefficient is \(O(k)\) at zero and has rapid decay. Fix a large \(n\) as above, write \(f=f_{n,\mu}\) and \(Z=(1+4\ell^2 k^2)^n z(k)\), and set
\[
 C_\pm(k)=u_n(2k)\left[-\frac{f(k)}{2k^2}\pm i\varepsilon Z(k)\right],
 \qquad S(k)=\sqrt{A_0^2+\frac{f(k)^2}{4k^4}+\varepsilon^2 Z(k)^2}.
\]
Define \(A_\pm=S+\operatorname{Re}C_\pm\), \(B_\pm=S-\operatorname{Re}C_\pm\), and \(U_\pm=-\operatorname{Im}C_\pm\). Here \(C=(A-B)/2-iU\), so the pairing term has real part \(\operatorname{Re}(C e^{2ikt})\). The diagonal variances are strictly positive for \(k>0\) because \(S>|C_\pm|\). The determinant is \(A_0^2\), and the two energy spectra both equal \(k^2(2S-2A_0)\). The common Wick profile is
\[
 J(t)=\int_0^\infty \left[S(k)-A_0(k)-\frac{f(k)}{2k^2}\operatorname{Re}(u_n(2k)e^{2ikt})\right]dk.
\]
Near zero the bracket is grouped as \(S-A_0-f/(2k^2)\) plus \(f[1-\operatorname{Re}(u_n e^{2ikt})]/(2k^2)\), both locally integrable. Differentiation twice with the finite moments gives \(J''=q_{n,\mu}\) with the stated Fourier normalization. The half-difference of the full Wick profiles is
\[
 \varepsilon\,[(1-\ell\partial_t)^{2n}w](t+M),
\]
because \(u_n(\xi)(1+\ell^2\xi^2)^n=e^{iM\xi}(1-i\ell\xi)^{2n}\). Its support is contained in \((-M-b,-M+b)\) and the profile is nonzero for \(\varepsilon\ne0\), since the polynomial symbol has no real zeros.

The common affine intercept on the late half-line is
\[
 C_{n,\varepsilon}(\mu)=\int_0^\infty
  \left[S(k)-A_0(k)-\frac{f(0)}{2k^2}\right]dk .
\]
To see this, subtract \(f(0)\sin^2(kt)/k^2\) inside the integral for \(J\), whose contribution for positive \(t\) is \(\pi f(0)t/2\). The remaining oscillatory coefficient is \([f(0)-u_n(2k) f(k)]/(2k^2)\). It belongs to \(L^1\) by even \(C^2\) regularity and the third-order zero of \(u_n-1\) at low momentum, and by the integrable denominator and the high-momentum bounds at infinity. Its transform tends to zero. Combining this limit with the exact second derivative gives \(J(t)=\pi f(0)t/2+C_{n,\varepsilon}(\mu)-\gamma/t^2\) for \(t\ge\eta_0\).

For \(\varepsilon=0\), these intercepts converge uniformly on \(I\) to those of the unrotated comparison family. Near zero subtract \(f(k)/(2k^2)\) from the square root and use \(0\le\sqrt{A_0^2+f^2/(4k^4)}-f/(2k^2)\le A_0\), valid on the common positive neighborhood. The remaining integrand uses \([f(k)-f(0)]/(2k^2)\) and is uniformly bounded there by the \(C^2\) estimate. On any positive-frequency complement the square root is Lipschitz in \(f/(2k^2)\), and the weighted \(L^1\) convergence applies. This proves uniform intercept convergence by splitting first at a small positive frequency. Fix \(n\) so large that the strict bracket signs at \(\mu_\pm\) persist. Then
\[
 |C_{n,\varepsilon}(\mu)-C_{n,0}(\mu)|\le |\varepsilon|\int_0^\infty |Z(k)|dk
\]
by the square-root inequality. Choose a sufficiently small nonzero \(\varepsilon\) to keep both signs. Since the family is affine in \(\mu\) before taking the square root, the same integrability bounds and the square-root inequality give continuity. Some \(\mu\in I\) makes the intercept zero. Both states now have the exact late Wick profile required for radiation trace cancellation. Their common conformal energy is finite and nonnegative. As in the unrotated construction, choose one \(A\) and a common nonnegative classical radiation constant so the Friedmann energy equation holds, absorbing the fixed reference radiation constant in the same convention. Stress conservation and the vanishing trace then give the full homogeneous equations. [Exact radiation energy and trace normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## Continuum admissibility and finite observation

At low momentum \(f(0)>0\) gives \(S\asymp k^{-2}\), while \(u_n-1=O(k^3)\), \(\operatorname{Re}u_n-1=O(k^6)\), and \(Z=O(k)\). Therefore \(A_\pm=O(k^4)\) by separating \(S-f/(2k^2)\) and the real phase terms, and \(A_\pm\ge A_0^2/(S+|C_\pm|)\asymp k^4\). Also \(B_\pm\asymp k^{-2}\) and \(U_\pm=O(k)\). At high momentum all vacuum-subtracted entries have every polynomial moment, since \(|C_\pm|\le |f|/(2k^2)+|\varepsilon Z|\) and \(0\le S-A_0\le |C_\pm|\). These are radial densities in three spatial dimensions. A spatial derivative of the plane wave introduces a factor of \(k\) uniformly over angles. For time derivatives the conformal sine and cosine evolutions are bounded by a finite time interval at low momentum after pairing the velocity division by \(k\) with its sine factor. Thus the differences from the vacuum have jointly smooth spacetime kernels, giving the Hadamard condition. The radial energy and position integrability assumptions of the reconstruction follow directly from these estimates.

For purity, use the three-dimensional spectral weights \(a_k=A_\pm/(4\pi k^2)\), \(b_k=B_\pm/(4\pi)\), and \(u_k=U_\pm/(4\pi k)\). The constant \(c_{\rm vac}=\sqrt{a_kb_k-u_k^2}=\mathfrak h/(4\pi)\) has the vacuum normalization. The real one-particle map sends compact real Cauchy tests \((q,p)\) to \(v\widehat q+(u_k/v+iw_k)\widehat p\), where \(v=\sqrt{a_k}\) and \(w_k=c_{\rm vac}/v\). Its real covariance is the specified one and its imaginary part is the vacuum symplectic form. Near zero \(v\asymp k\) and \(u_k/v,w_k=O(k^{-1})\), which are locally square integrable in three dimensions. At infinity the weights have polynomial bounds. For this last statement use the lower bound \(A_\pm\ge A_0^2/(S+|C_\pm|)\) and boundedness of \(C_\pm\) there. Boundedness follows from the weighted time norm for \(f\) and rapid decay for \(Z\). If a one-particle vector is real-orthogonal to every test image, varying \(q\) kills its fixed component under Fourier conjugate reflection. The product with \(v\) defines a tempered distribution, and uniqueness of the Fourier transform and positivity of \(v\) force this component to vanish. Varying \(p\) now kills the anti-fixed component by the same argument for \(w_k>0\). The real range is dense, hence the resulting Gaussian Fock state is pure. [One-particle normalization and density proof](https://github.com/the-omega-institute/trureturing-experiments/blob/a434dfeddfe098501553fa0138d287d04d0fd595/experiments/quantum-geometry/radiation-pure-covariance-delay/README.md)

The equal energy spectra make the difference of the stationary profiles vanish. The shifted compact Wick difference vanishes throughout \([2s_*-T,T]\) and on the entire exact late half-line by the choice of \(M\). The finite-horizon reconstruction therefore gives the claimed equality of causal metric histories and local Weyl restrictions. Fourier injectivity of the compact difference proves that the two states are distinct. Since \(T\) was arbitrary, there is no finite uniform observation deadline in this pure-state class.

## Replay

Run `python3 -B ch39-radiation-pure-arbitrary-horizon.py`. The companion checks the phase and Dirac normalization, the signed Hankel correction and its norm bound, the compact displacement, and the determinant and infrared normalization in finite fixtures. The half-line estimates and the continuity argument above give the continuum existence assertion. To replay against pinned sources, pass the pure covariances, unrotated pure normalization, covariance reconstruction, and local Weyl README paths in that order.
