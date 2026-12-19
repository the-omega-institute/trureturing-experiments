# Negative connected trace noise on the coupled radiation branch

The finite signed massive source of the repaired stencil construction admits a real compact spacetime test with negative connected trace covariance on its smooth coupled radiation branch. The same test gives negative total trace covariance when the list is combined with the positive massless conformal vacuum and the massive covariance carries the same positive coefficient as the massive mean stress in the Friedmann equation. The conformal trace anomaly is a local multiple of the identity, so its centered trace vanishes. This result tests the specified signed covariance of the model. Other matter realizations with the same mean stress remain open. [Repaired list](../anomaly-stencil-midpoints/README.md#finite-construction-with-additional-stencils) · [Smooth coupled branch](../massive-friedmann-hadamard/README.md) · [Conformal trace fluctuation](https://arxiv.org/abs/gr-qc/0010019)

## Trace row and the lightest threshold

Use signature \((-+++)\), conformal time \(t\), \(\mathcal H=a'/a\), and \(\alpha=6\xi-1\). The on-shell classical trace is \((\alpha/2)\Box(\phi^2)-m^2\phi^2\). In the centered quantum trace one uses the corresponding Wick quadratic and its derivatives. The identity follows by tracing the improved stress, using the field equation and expanding \(\Box(\phi^2)=2\phi\Box\phi+2\nabla^\mu\phi\nabla_\mu\phi\). State-independent local renormalization terms drop out of the centered trace. For a zero-total-momentum pair, \(F=v_k^2\) is formed from the rescaled out mode, so the pair coefficient is
\[
 L_{\xi,k}(t)=-a^{-4}
 \left[m^2a^2F+\frac{\alpha}{2}(F''-2\mathcal H F'-2\mathcal H'F)\right].
 \tag{1}
\]
Indeed \(\Box(a^{-2}F)=-a^{-4}(F''-2\mathcal H F'-2\mathcal H'F)\) in that channel. For a real homogeneous time smear \(h\), Wick contraction gives the variance per unit comoving volume as
\[
 {\mathcal V}(h)=\frac{\epsilon\hbar^2}{\pi^2}
       \sum_i c_i\int_0^\infty k^2\left|\int h(t)L_{\xi_i,k}(t)\,dt\right|^2dk .
 \tag{2}
\]
The coefficient follows from the two contractions and the angular integral of the scalar radial mode. The positive classical radiation term supplies a prescribed mean. The independent massless conformal sector contributes zero variance for this trace, so (2) also gives the combined covariance.

Choose the finite repair with sufficiently small original stencil width and sufficiently small extra grid strengths, as in the construction of the isolated tensor witness. The smallest original threshold lies below the base threshold \(1\), and the bottom endpoint of its stencil remains separated from the new grid and all other masses. At that endpoint there is one opposite-weight pair, of mass \(m\). The original midpoint stays at \(\xi=1/4\). For the positive left stencil strength \(D_0\) write \(r=D_0/4>0\). Then \(\alpha_++\alpha_-=1\), \(\alpha_+-\alpha_-=r\), and the normalized leading rest coefficients satisfy
\[
 r_+=1-2\alpha_+=-r,\qquad r_-=1-2\alpha_-=r,\qquad
 r_+\alpha_+-r_-\alpha_-=-r .
\]
All higher masses have a fixed positive gap from \(m\). [Lowest paired threshold and mass filtering](https://github.com/the-omega-institute/trureturing-experiments/pull/3590)

## The first surviving variance

Set \(\mu=mA\), \(x=\log(t/T)\), \(\lambda=k^2/\mu\), and \(\widehat f(\lambda)=\int f(x)e^{-i\lambda x}dx\). For any fixed complex \(f\in C_c^\infty((0,\ell))\) with finite \(\ell\) use the real physical smear
\[
 h_T(t)=-\frac{(2ma)a^4}{m^2a^2t}\,2\operatorname{Re}[f(x)e^{i\mu t^2}] .
\]
The overall minus absorbs the sign in (1). On the exact smooth branch, \(a=At+O(t^{-3})\), \(X=a''/a=O(t^{-6})\), and every fixed finite derivative of the remainders has the corresponding symbol bound. For the trial squared mode \(F=e^{-2i\theta}/(2W)\), \(\theta'=W\), one has
\[
 \frac{F''}{F}=-4W^2+2iW'-W''/W+2(W'/W)^2.
\]
Thus at mass \(m\), for \(k\le T^{1/10}\) and \(t\) on the support,
\[
 \frac{F''-2\mathcal H F'-2\mathcal H'F}{2m^2a^2F}
 =-2+\frac{-2k^2+3i\mu}{\mu^2t^2}+O(T^{-4}(1+k^4)).
 \tag{3}
\]
In detail \(W^2-m^2a^2=k^2+O(t^{-2})\), \(W'=\mu+O(t^{-2}(1+k^2))\), and \(\mathcal H W=\mu+O(t^{-2}(1+k^2))\). The imaginary numerator therefore has the coefficient \(2i\mu+4i\mu\) before division by \(2m^2a^2\). The remaining real derivatives are \(O(t^{-2}(1+k^2))\) or smaller before the same division. The \(m^2a^2\) contribution cancels against the exact leading \(-2\), including the common scale correction \(a-At\).

Use the common outgoing rest and logarithmic phase at fixed mass. Then the two squared modes differ only at relative order \(O(t^{-6}(1+k^2))\) on the same band, since their frequency-squared difference is \(6(\xi_+-\xi_-)X\). The common trial standing amplitude after multiplying by \(2ma\) tends to one, and the common residual squared phase after demodulation and removal of \(\lambda\log(\sqrt\mu T)\) tends to \(\lambda x\). Their errors are \(O(T^{-2}(1+k^4))\). Consequently there is a common leading branch integral \(U_T\) after removal of that irrelevant radial phase, and normalized trace amplitudes
\[
 J_{\pm,T}=r_\pm U_T
   + T^{-2}\frac{\alpha_\pm}{\mu}(-2\lambda+3i)\widehat{wf}(\lambda)
   +o_{L^2(k^2dk)}(T^{-2}),
 \qquad
 U_T\longrightarrow\widehat f,\quad w(x)=e^{-2x}.
 \tag{4}
\]
Here \(U_T\) can be taken from either squared mode at mass \(m\) with the leading rest coefficient removed. The order-\(T^{-2}\) common phase and amplitude remain inside \(U_T\). They cancel from the signed squared norms because \(r_+^2=r_-^2\). The band \(k\le T^{1/10}\) controls the scaled error by the stated \(T^{-2}(1+k^4)\) bound in the radial norm. On the opposite carrier, and on the whole range of every higher mass, the trial phase derivative in \(x\) has size at least \(c_\ell T(T+k)\). On the resonant carrier with \(k\ge T^{1/10}\) it has size at least \(c_\ell Tk^2/(T+k)\). Its higher derivatives obey the corresponding upper bounds. These estimates use the rationalized frequency difference and the fixed mass gap. The normalized trace amplitude and its fixed finite \(x\)-derivatives are \(O((T+k)/T)\). Repeated time integration by parts thus gives arbitrarily high inverse powers of \(T\) in the weighted radial norm of the tails, including after multiplication by \(T^2\).

For the exact error in (3) and (4), use \(F''=2(v_k')^2-2(k^2+U)v_k^2\) and the uniform first-jet outgoing trial bounds. If \(M\) denotes the relative comparison order, the normalized trace amplitude error after the time smear is bounded by \(C(T+k)T^{-1}[T(T+k)]^{-M}\). The trial oscillator defect itself is of higher comparison order. The squared \(k^2dk\) norm of this bound has order \(T^{3-4M}\), so sufficiently high comparison order makes it \(o(T^{-4})\). These bounds justify the full radial limit in (4).

Subtract the two pair norms in (4), using \(k^2dk=(\mu^{3/2}/2)\lambda^{1/2}d\lambda\). Higher masses give zero in the limit. The result is
\[
 \lim_{T\to\infty}T^2{\mathcal V}(h_T)
   =-\frac{\epsilon\hbar^2 r\sqrt\mu}{\pi^2}\mathcal Q(f),\qquad
 \mathcal Q(f)=\operatorname{Re}\int_0^\infty
 \lambda^{1/2}\overline{\widehat f(\lambda)}
        (-2\lambda+3i)\widehat{wf}(\lambda)\,d\lambda .
 \tag{5}
\]

## Negative direction and compact spatial tests

Take a nonzero nonnegative smooth bump \(g\) supported in \((0,1)\), and \(g_d(x)=g(x-d)\) for \(d>1\). The Hermitian matrix of \(\mathcal Q\) on this pair has second diagonal \(e^{-2d}\) times the first. On the separated supports the off-diagonal kernel at \(x<y\), obtained by the gamma integral with positive Abel damping, is
\[
 -(w(y)+w(x))K_{3/2}(x-y)
     +\frac{3i}{2}(w(y)-w(x))K_{1/2}(x-y),
 \quad
 K_\nu(z)=\Gamma(\nu+1)e^{i\operatorname{sgn}(z)\pi(\nu+1)/2}|z|^{-\nu-1}.
\]
Multiplying the corresponding off-diagonal integral by \(d^{3/2}\) gives the nonzero limit
\[
 -\frac{3i}{2}\Gamma(3/2)e^{-3\pi i/4}\left(\int wg\right)\left(\int g\right).
\]
The kernel from the \(-2\lambda\) term decays one power faster. The exponential diagonal product and polynomial squared off-diagonal give a strictly negative determinant for sufficiently large fixed \(d\). Choose \(f\) in the positive eigendirection and fix \(\ell>d+1\). The coefficient in (5) is strictly negative for all sufficiently late \(T\).

At such a fixed \(T\), multiply \(h_T\) by a real compact smooth spatial smear \(\chi_R(x)=R^{-3/2}\chi(x/R)\), with \(\|\chi\|_2=1\). The time-smeared external-momentum covariance is continuous near zero and bounded by a polynomial in external momentum. The proof splits internal momenta at \(2|p|+C\). The bounded internal region has polynomial vertex and mode bounds. On the complementary region both internal frequencies are large and comparable, and their phase sum permits arbitrarily many time integrations by parts with high-order trial estimates. The trace vertex adds \(-|p|^2F\) inside the improvement bracket at external momentum \(p\), which obeys the same polynomial bounds. In the unitary spatial Fourier convention, the variance of the compact spacetime smear integrates against \(|\widehat\chi_R(p)|^2\). Schwartz decay and continuity show that it tends to the strictly negative value at \(p=0\). Hence some finite \(R\) gives negative covariance on the real spacetime test.

## Replay

Run `python3 ch39-curved-signed-trace-noise.py`. The replay evaluates the diagonal by Fourier quadrature and the off-diagonal by the disjoint-support kernel, each at two resolutions. The displayed radial and temporal estimates give the exact continuum limit.
