# Curvature coupling and compact-return rigidity on exact radiation

Let \(g_0=(At)^2(-dt^2+dx^2)\), and take a real massless scalar with curvature coupling \(\xi\). Put \(\beta=1-6\xi\) and \(\mathfrak h=\hbar/(4\pi^2)\). For each \(\beta\ne0\), the mixed and pure Gaussian constructions support exact late radiation after replacing \(\gamma\) by \(\mathfrak h/(360\beta)\). Fix either constructed state. For a positive conformal factor \(a=At(1+u)\) with real \(u\) smooth and compactly supported in \((a_1,b)\times U\), \(\eta_0<a_1<b\), consider the same state and stress prescription on the two metrics. Zeros of either integrated late comoving energy difference or integrated late trace difference on a sequence tending to infinity force \(u=0\). At \(\beta=0\) any compact conformal pulse is invisible to the late stress at common geometry and fixed incoming state. At that coupling the fixed geometric scalar trace also excludes \(At\) as a source-free trace solution with only traceless classical radiation and zero cosmological constant.

## Background and stress identities

In the rescaled field \(\chi=a\phi\) the potential is \(Q=\beta(\partial_t^2-\Delta)a/a\). On \(a_0=At\), the local scalar curvature and its derivatives vanish. The massless trace identity gives the state-dependent term \(-\beta\Box_{g_0}\langle\phi^2\rangle/2\). The surviving local geometric term is \(\mathfrak h/(60A^4t^8)\), independent of \(\xi\) on this metric. These are the derivative and curvature terms in equation (17) of the cited stress formula. Therefore the homogeneous \(J=Dt-\gamma/t^2\) gives zero trace if \(\beta\gamma=\mathfrak h/360\). The mixed spectrum in the infrared construction remains nonnegative by the same domination of its signed correction by the positive envelope, for either sign of \(\gamma\). Likewise the pure construction only uses \(f\ge0\) to tune the constant part of \(J\). The homogeneous conservation equation makes the trace-free conformal energy constant. It supplies the other radiation equation by the usual choice of \(A\) and the conserved classical radiation normalization. [Trace formula, Eq. (17)](https://link.springer.com/article/10.1007/s00023-021-01067-8) · [Mixed state construction](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Pure state construction](https://github.com/the-omega-institute/trureturing-experiments/blob/4524362b2971de8ba6f0ac5e77aae3be58abdd20/experiments/quantum-geometry/radiation-pure-infrared-anomaly/README.md)

Off the pulse set \(Z=\int\Delta\langle\chi^2\rangle\,dx\), \(E=\int(At)^4\Delta\rho\,dx\), and \(K=t^2\int(At)^4\Delta\Theta\,dx\). Fixed-time spatial integrals of divergence terms vanish by finite propagation for the stress differences with the common incoming state. The trace formula and conservation on the common late metric give \(K=\beta(t^2Z''-2tZ'+2Z)/2\) and \(E'=-K/t^3\). Hence
\[
 E=C+\frac{\beta}{2t^2}(Z-tZ'),\qquad
 K=\frac{\beta}{2}(t^2Z''-2tZ'+2Z).
\]
These identities follow from the smooth state difference of two Wick tensors on the same late metric, including the improvement term. They do not require the perturbed metric to solve a semiclassical equation during the pulse.

If \(\beta=0\), \(Q=0\) on both metrics. The common incoming data give the same conformally rescaled covariance, hence the same renormalized stress after the two metrics agree. Already on the background, the nonzero local trace term remains irrespective of the state.

## The zero-radius terms at \(\beta\ne0\)

For the velocity addition, let \(a_1(r,\omega),a_2(r,\omega)\) be the real parts of the matching Fourier coefficients of the disturbance Cauchy data at \(b\), as in the minimal-coupling proof. They extend as even entire functions and have polynomial bounds for each fixed real radial derivative. They can now have nonzero values at zero. Use \(M_j(r)=f(r)\int a_j(r,\omega)\,d\omega/(4\pi)\) for \(r>0\). Its signed analytic continuation uses \(f_{\rm ent}(z)=f_{\rm even}(z)-8\gamma z^3\). In particular \(M_j'(0)=0\). The complete cross term, including the nonoscillatory parts, is
\[
 \int_0^\infty\!\left[
     M_1(r)\frac{\sin(r(2t-b))+\sin(rb)}{r}
   + M_2(r)\frac{\cos(rb)-\cos(r(2t-b))}{r^2}
 \right]dr .
\]
Choose a real even \(k\in C_c^\infty([-R,R])\) with integral one and put \(\kappa(r)=\int k(y)e^{iry}\,dy\). Subtract \(M_j(0)\kappa(r)\) from each numerator. The remaining quotients extend real analytically across zero since the numerator value and first derivative there vanish. Their fixed derivatives are integrable and decrease rapidly on the positive half-line. For the mixed state they are entire and of finite exponential type, since \(f_{\rm ent}\), the Cauchy data and \(\kappa\) have this property and division by \(r\) or \(r^2\) has a removable singularity. The removed terms can be computed with the real primitives
\[
 S(y)=\int_0^\infty\kappa(r)\frac{\sin(ry)}r\,dr,\qquad
 C(y)=\int_0^\infty\kappa(r)\frac{1-\cos(ry)}{r^2}\,dr .
\]
With the specified Fourier convention \(S'=C''=\pi k\). It follows that the terms \(S(2t-b)+S(b)\) and \(C(2t-b)-C(b)\) are respectively constant and affine in \(t\) for \(2t-b>R\). They describe the complete contribution of the removed infrared terms. The corresponding subtraction in the signed oscillatory amplitude is
\[
 e^{ibr}\kappa(r)\left(\frac{iM_1(0)}r-\frac{M_2(0)}{r^2}\right).
\]
On the real line away from zero it has the Hermitian parity \(S_{\rm sub}(-r)=\overline{S_{\rm sub}(r)}\).

The velocity square has compact inverse Fourier support for its full-line oscillatory part as before. Its polynomial real incoming bounds do not use zero-mode transparency. It adds a constant to the sufficiently late Wick difference. The vacuum's angle-averaged quadratic pair distribution is real as before, independently of \(\beta\). For the pure state, add the same stationary covariance term \(i c(r)H_+(r)\) to the oscillatory amplitude. Its square contribution is handled by the same compact-data Plancherel argument. The signed continuation \(c(r)=2\mathfrak h^2r^3/(\sqrt{f_{\rm ent}^2+4\mathfrak h^2r^6}+f_{\rm ent})-\mathfrak h\) has a positive denominator for every real \(r\). At nonzero \(r\) an equivalent expression is \(\operatorname{sgn}(r)\sqrt{\mathfrak h^2+v^2}-v-\mathfrak h\) for \(v=f_{\rm ent}(r)/(2r^3)\). Since \(f_{\rm ent}(-r)=f(r)+16\gamma r^3\) for \(r>0\), this proves boundedness at both ends also for \(\gamma<0\). [Mixed amplitude proof](https://github.com/the-omega-institute/trureturing-experiments/blob/c68e9d30c65fa2992e68cb69faf4c38bd71ee858/experiments/quantum-geometry/radiation-reciprocal-integrated-tail/README.md) · [Pure amplitude proof](https://github.com/the-omega-institute/trureturing-experiments/blob/a66a3199d13b6c5fd26ec2a7dd4f98aba0b292ec/experiments/quantum-geometry/pure-radiation-compact-return/README.md)

## Rigidity

The full reciprocal-time asymptotic expansion is the one obtained by integrating the regularized positive-radius amplitude by parts, together with the affine terms above. Its first two differentiated expansions follow by inserting the corresponding powers of \(-2ir\). For the mixed state, the regularized amplitude also has a compact inverse Fourier support. The half-line Cauchy transform therefore gives a convergent expansion after removal of the linear term. Both stress operators kill the linear term in \(t\). For the constant and every inverse power \(t^{-m}\), \(m\ge0\), their multipliers after removal of the common time powers are \(\beta(m+1)/2\) and \(\beta(m+1)(m+2)/2\). If one stress reading vanishes on a sequence tending to infinity, there cannot be a first nonzero asymptotic coefficient. Thus the regularized amplitude has Hermitian jets at zero and, by its real analyticity, Hermitian parity on the full signed real line. The discarded meromorphic term has the same parity, so the original signed amplitude satisfies it away from zero.

Since \(\psi_r=(P_+-P_-)/(2ir)\), the algebra \(ir^3 A(r)=-(H_+-H_-)/2\) uses only the common wave equation and still holds for the velocity amplitude before subtraction. The parity-odd part therefore gives
\[
 (\mathfrak h-4\gamma)H_+(r)+4\gamma H_-(r)=0
\]
for the mixed state, and adds \([c(r)+c(-r)]H_+(r)/2\) for the pure state. Both coefficients multiplying \(H_+\) are bounded at high frequency. As \(\gamma\ne0\) and \(H_+=O(r^{-2})\), \(H_-=O(r^{-2})\). The forward first transport coefficient is \(-1/4\) times the squared \(L^2\) norm of the real light-ray transform of \(Q\). It is zero. Fourier slicing and compact time support give \(Q=0\). Since \(\beta\ne0\) and \(a=At\) before the pulse, free Cauchy uniqueness restores \(a=At\) everywhere.

## Replay

The companion checks the compact Fourier primitive formulas for an even polynomial profile on a bounded interval. It verifies the affine tail and its cancellation under both late stress operators for positive, negative and zero \(\beta\). The analytic proof uses a smooth compact profile to retain arbitrary-order decay and includes the signed covariance criterion.

    python3 ch39-radiation-curvature-coupling-return.py
