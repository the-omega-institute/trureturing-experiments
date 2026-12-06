# A fractional-moment obstruction for staggered gauge corrections

At spacings \((1,2,4,4)\), the prescribed massless staggered scalar–coframe action cannot satisfy the first- and second-order Noether identities on a sequence of growing periodic boxes with uniformly finite \(3/2\)-moment bounds on the relevant gauge Taylor kernels. This rules out a uniform fifth-moment bound and uniform exponential tails. The argument uses real Fourier modes and applies with arbitrary range for the second-order action. [Research issue #1475](https://github.com/the-omega-institute/trureturing-experiments/issues/1475) · [Bounded-range predecessor #1422](https://github.com/the-omega-institute/trureturing-experiments/issues/1422)

## Finite boxes and limiting multipliers

Use the quadratic free action \(S_0\), the prescribed mixed cubic \(S_1=\langle \pi e,T'[\phi]\rangle/2\), and the constant unit time label \(c\). Its flat shift \(X_c\) is zero. The relevant Noether identities are
\[
 dS_0[Y_c]=0,\qquad dS_1[Y_c]+dS_0[Z_c]=0 .
\]
The prescribed linear scalar component of \(Y_c\) multiplies a vertex wave of half-angle \(p\) by \(i\sin(2p_0)\). Only the linear coframe-to-coframe kernel \(A\) of \(Y_c\) and the quadratic kernels of \(Z_c\) enter the polarized pure-coframe and \(e\phi^2\) identities. The two free Hessian blocks are the scalar wave operator and Pauli–Fierz pulled back through the onto symmetric coframe projection \(\pi\). The coefficients of \(S_2\) drop out because \(X_c=0\). [Off-shell Ward rule](https://github.com/the-omega-institute/trureturing-experiments/blob/3649bccef0a6364fef4189f5c6cb8d32c4d74819/experiments/quantum-geometry/offshell-staggered-ward/README.md) · [Finite-period Noether construction #1417](https://github.com/the-omega-institute/trureturing-experiments/issues/1417)

Assume every period tends to infinity and these Taylor kernels have a common weighted \(\ell^1\) bound. In integer cell offsets the quadratic weight is \((1+|r|+|t|)^{3/2}\), with the single-offset version for \(A\). Average both kernels by full-cell translations. The relevant identities are linear in the correction kernels, so translation invariance of the actions preserves the identities and the prescribed scalar rule. Take centered representatives for the offsets on each torus. The weighted bound survives averaging by the triangle inequality. Extend each coefficient array by zero beyond those representatives.

Extract a subsequence along which all coefficients converge. Fatou's lemma gives the same weighted bound for the limits. The unweighted tails beyond radius \(R\) are uniformly bounded by \(C(1+R)^{-3/2}\), so the kernels converge in unweighted \(\ell^1\) and their Fourier multipliers converge uniformly on the real angle tori. The identities for real fields extend to complex field amplitudes by polarization. Divide each finite-box Fourier identity by its counting volume and take approximating roots of unity for the independent angles. Momentum matching fixes the remaining angle. The two polarized identities thus hold at every real angle with the limiting kernels. Use fixed half-offset phases when moving from integer cell coordinates to the physical staggered component coordinates.

The first identity says \(G(k)A(k)+A(-k)^{\mathsf T}G(k)=0\), with \(G\) the free coframe Hessian in the bilinear counting pairing. Hence \(A(k)\) sends each free coframe to a free coframe at the same \(k\). Since \(\pi\) is onto, \(\ker G=\pi^{-1}(\ker G_{\rm PF})\). Thus the corresponding projected metric variation is free.

## Real pairs with a fixed null output

Take \(\alpha=0\) or \(1/2\), put \(f(s)=\arcsin(\sin s/2)\) and \(\rho=f(s)\), and choose the two scalar half-angles
\[
 p=\big((\rho+f(\alpha s))/2,\ (1+\alpha)s/2,\ \beta,\ 0\big),
 \qquad
 q=\big((\rho-f(\alpha s))/2,\ (1-\alpha)s/2,\ -\beta,\ 0\big).
\]
Their sum gives the common covector \(R=(\sin s,\sin s,0,0)\). Use an opposite-momentum free coframe with metric \(h_{yy}=1,\ h_{zz}=-1\) and all other entries zero. Write \(m=\pi A(k)e\) for the projected variation of this single coframe mode, where \(k=-(p+q)\) denotes its half-angle.

The two scalar Euler symbols agree for every real \(\beta\). Their difference cancels because \(\sin\rho\sin f(\alpha s)=\sin s\sin(\alpha s)/4\). Denote the common residual by
\[
 E_\alpha(s,\beta)
 =4\left(\sin^2 p_0-\tfrac14\sin^2 p_x-\tfrac1{16}\sin^2\beta\right)
 =E_\alpha(s,0)-\tfrac14\sin^2\beta .
\]
At the same output, the bilocal covector has form \(B=bR+d e_y\), with \(d=\sin(2\beta)/4\). At nonzero null \(R\), a free metric \(g\) satisfies \(R^\mu(g_{\mu\nu}-\eta_{\mu\nu}\operatorname{tr}_{\eta}g/2)=0\), by the null Pauli–Fierz equation. Thus the \(RR\) and \(R e_y+e_y R\) terms pair to zero against \(g\). The trace-corrected off-shell stress kernel is \(B\otimes B-R\otimes R/4+\eta E_\alpha/2\). Its pairing against \(g\) is \(d^2 g_{yy}+E_\alpha\operatorname{tr}_{\eta}g/2\). [Point-split Fourier symbol](https://github.com/the-omega-institute/trureturing-experiments/blob/25d088ca587936f51255ac4becb7dc9bdbe4af52/experiments/quantum-geometry/staggered-point-split-source/README.md#null-response-and-the-total-energy) · [Null metric polarization and trace reversal](https://github.com/the-omega-institute/trureturing-experiments/blob/bd76dd767599ca6082403f298efeeb95477844a7/experiments/quantum-geometry/strict-locality/README.md#incompatible-metric-responses)

The time translation multiplier on the scalar pair is \(\lambda_\alpha(s)=i\sin s\cos f(\alpha s)\), independent of \(\beta\). Thus \(dS_1[Y_c]\) contributes \(d^2(m_{yy}+\lambda_\alpha)\) and a term proportional to \(E_\alpha\), since \(\operatorname{tr}_{\eta}h=0\). The free coframe Euler residual makes the metric contribution to \(dS_0[Z_c]\) vanish. Its scalar contribution uses the two equal scalar residuals, each times the corresponding scalar quadratic output. Absorbing the common polarization normalization and the trace term into \(U_\alpha\), the mixed identity is
\[
 d(\beta)^2\big(m_{yy}+\lambda_\alpha(s)\big)
       +E_\alpha(s,\beta)\,U_\alpha(s,\beta)=0 .
\]
In \(U_\alpha\), the trace term is independent of \(\beta\), and the scalar quadratic outputs depend on it through factors \(e^{\pm2i\beta r_y}\) multiplying Fourier factors of modulus one in the other real angles. Indeed, only one scalar and the fixed coframe are inputs to each output. The coframe half-offset phases stay fixed when \(\beta\) varies.

## Symmetric difference and contradiction

The exact series begin with
\[
 E_\alpha(s,0)=-\frac{3(1-\alpha^2)^2}{64}s^4+O(s^6),
 \qquad \lambda_{1/2}(s)-\lambda_0(s)=-\frac{i}{32}s^3+O(s^5).
\]
At \(\beta=0\), \(d=0\) and \(E_\alpha(s,0)\ne0\) for small nonzero \(s\). Therefore \(U_\alpha(s,0)=0\).

For any coefficient of the limiting scalar quadratic kernels, the symmetric difference in \(\beta\) multiplies its Fourier term by \(\cos(2\beta r_y)-1\). Dividing by \(|\beta|^{3/2}\) gives a quantity tending to zero at each fixed offset and bounded by a constant times \(|r_y|^{3/2}\). Dominated convergence gives
\[
 \tfrac12\big(U_\alpha(s,\beta)+U_\alpha(s,-\beta)\big)-U_\alpha(s,0)
   =o(|\beta|^{3/2}),
\]
uniformly in the remaining real angles. Uniformity follows by bounding the absolute sum of coefficients times the cosine differences. The other Fourier factors have modulus one.

Use \(\beta=s^2\) and average the two mixed identities at \(\beta,-\beta\). The residuals and \(d^2\) are even in \(\beta\). Here \(d(s^2)^2=s^4/4+O(s^8)\), and \(E_\alpha(s,s^2)=O(s^4)\). Dividing by \(d^2\) yields \(m_{yy}+\lambda_\alpha(s)=o(s^3)\). The same exact \(m_{yy}\) occurs for both \(\alpha\), contradicting the nonzero cubic difference of the two multipliers.

The \(3/2\) moment is a sufficient decay hypothesis for this obstruction. Sharpness below that exponent remains open. The argument uses a constant temporal label, the fixed free actions, and the specified Ward cubic and scalar generator.

## Exact replay

The standard-library script uses rational truncated series through degree seven. It checks the common null direction, the equal real scalar residuals, the leading residuals at \(\beta=0\) and \(\beta=s^2\), both limiting ratios \(E_\alpha/d^2\), and the multiplier difference. Taking the first test's response \(m_{yy}=-\lambda_0\) leaves coefficient \(-i/128\) at degree seven in the second screen term \(d(s^2)^2(m_{yy}+\lambda_{1/2})\).

~~~sh
python3 ch39-staggered-locality-moment.py
~~~
