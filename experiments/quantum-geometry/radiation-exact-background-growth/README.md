# Linear retarded growth about the exact infrared radiation solution

Use the exact homogeneous continuum solution \(a_0(\eta)=A\eta\) on \(\eta\ge\eta_0>0\) with the incoming minimally coupled massless scalar. Its state is the conformal vacuum plus the centered Gaussian velocity covariance with radial spectrum \(f(k)\ge0\). The conserved classical radiation normalization and the gravitational couplings have their exact background values. Set \(\mathfrak h=\hbar/(4\pi^2)\), \(\gamma=\mathfrak h/360\), and fix the finite curvature coupling \(\alpha_{\rm eff}\) in the convention of the retarded counterterm calculation. The unperturbed stress satisfies both semiclassical Einstein equations. Carry the same incoming scalar state through the perturbed metric. [Exact infrared solution](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Vacuum response and curvature couplings](https://github.com/the-omega-institute/trureturing-experiments/blob/02d40e15f9bd59b05178895d47d23e9f033c52eb/experiments/quantum-geometry/radiation-retarded-counterterms/README.md)

At a regular starting time \(\eta_i\ge\eta_0\) impose zero incoming metric variation. Let \(S\) be a smooth prescribed variation of the conformal matter energy \(a_0^4\rho\), supported after \(\eta_i\), with its pressure fixed by conservation. Write \(u=\delta a/a_0\), \(V=u''+2u'/\eta\) and \(I(\tau)=\int_0^\tau J_f(x)\,dx\) for the unperturbed conformal Wick square of the added covariance. In particular
\[
 J_f(\eta)=D\eta-\gamma/\eta^2\quad(\eta\ge\eta_0),
 \qquad
 F_0=\int_0^\infty f(k)\,dk.
\]

## The causal equation

The conformal physical energy of the added covariance is
\(\mathcal E_f-\mathcal H J_f'/2+\mathcal H^2J_f/2\), where \(\mathcal H=a'/a\), and \(\mathcal E_f\) is the quadratic conformal wave energy. Varying it on any finite interval gives
\[
 \delta E_f(\eta)=
 \int_{\eta_i}^\eta (D/2+\gamma/s^3)V(s)\,ds
 -\tfrac12(\delta J_f/\eta)'
 +(D/2-2\gamma/\eta^3)u'.
 \tag{1}
\]
The free energy variation follows from the exact wave identity \(\mathcal E_f'=QJ_f'/2\), where \(Q=a''/a\). The last term comes from varying \(\mathcal H\). In (1),
\[
 \delta J_f(\eta)=2\int_{\eta_i}^\eta
          [I(\eta)-I(s)-I(\eta-s)]V(s)\,ds .
\]
The same Duhamel calculation for a compact metric variation yields this formula. Causality extends it to any smooth \(V\) on the observation interval, by a compact extension past the observation time. [Velocity covariance response](https://github.com/the-omega-institute/trureturing-experiments/blob/479ce08d05e27295abb1eccd683c1a1d9f38190a/experiments/quantum-geometry/radiation-infrared-pulse-memory/README.md)

Integrate (1) from \(\eta_i\) and multiply by \(4\eta/\mathfrak h\). With \(\tau=\eta-s\) and \(u'(\eta)=\eta^{-2}\int_{\eta_i}^\eta s^2 V(s)\,ds\), the resulting Volterra kernel is
\[
 \frac{4}{\mathfrak h}\left[I(\tau)+\gamma G(\eta,s)\right],\qquad
 G(\eta,s)=\frac{\eta\tau}{s^3}
              +\frac{\tau}{\eta s}-\frac{\eta}{2s^2}
              +\frac{s^2}{2\eta^3}.
 \tag{2}
\]
Indeed the direct \(D\)-terms in the integral of (1) give \(D\tau(\eta+s)/2\), canceling the \(D(\eta^2-s^2)/2\) in \(I(\eta)-I(s)\). Formula (2) retains the full \(I(\tau)\) at short lags. Writing \(x=\eta/s\), the dimensionless factor \(sG=x^2-\tfrac32x+1-x^{-1}+\tfrac12x^{-3}\) and its first derivative vanish at one. Its second derivative is \(2-2x^{-3}+6x^{-5}>0\) and is bounded above by \(8\) for \(x\ge1\). Thus \(0\le G(\eta,s)\le4\tau^2/s^3\).

Move the added energy to the left of the vacuum-reference integrated constraint. With \(C=24A^2/(\kappa\mathfrak h)\), the equation is
\[
 (\mathcal K_T+c+\mathcal B_f)V
    =\frac{4\eta}{\mathfrak h}\int_{\eta_i}^\eta S(s)\,ds,\qquad
 c(\eta)=\log(\sqrt2 M A\eta T)+\frac{19}{30}
                        +\frac{144\alpha_{\rm eff}}{\kappa\mathfrak h}.
\]
The ordinary Volterra operator \(\mathcal B_f\) has kernel
\[
 C\eta s\,\tau-\frac{\eta s^2}{15}\int_s^\eta t^{-5}\,dt
             -\frac{4}{\mathfrak h}[I(\tau)+\gamma G(\eta,s)] .
 \tag{3}
\]
The sign of the last term follows from moving it from the matter side. The full residual vanishes at zeroth order, so homogeneous conservation and the expanding background imply that vanishing of the first-order energy residual also gives vanishing of the first-order spatial equation.

On every finite regular interval, \(c\) and the kernel of \(\mathcal B_f\) are smooth and bounded. Apply the causal inverse \(J_T*\) of \(-\mathcal K_T\). Its norm in an exponentially weighted continuous norm is bounded by \(1/(\gamma_{\rm E}+\log(Tp))\) for sufficiently large positive weight \(p\). The smooth Volterra term has norm \(O(p^{-1})\) on that interval. The resulting fixed point gives a unique continuous retarded solution, and the same contraction in each finite derivative norm with vanishing incoming jets gives smoothness. This uses the inverse of the vacuum constraint without any change of its singular part. Solutions agree on overlapping finite intervals by uniqueness. [Retarded finite-part inverse](https://github.com/the-omega-institute/trureturing-experiments/blob/413098de83b548d05cbf1065d9f2193e69859dca/experiments/quantum-geometry/radiation-linear-retarded-constraint/README.md)

## Growth at a sufficiently late starting time

Assume \(S\le0\) is nonzero and compactly supported. Choose \(\eta_i\ge\eta_0\) satisfying
\[
 C\eta_i\ \ge\ \frac{\pi\|f\|_\infty}{\mathfrak h}
                 +\frac{1/15+16\gamma/\mathfrak h}{\eta_i^3}.
 \tag{4}
\]
Then the kernel (3) is nonnegative on \(\eta\ge s\ge\eta_i\). Indeed \(J_f(\tau)\le\pi\|f\|_\infty\tau/2\) by the sine-square integral, so \(I(\tau)\le\pi\|f\|_\infty\tau^2/4\). Use \(\tau\le\eta\) and the bound on \(G\) in (3). The resulting lower bound is \(\eta\tau\big[Cs-\pi\|f\|_\infty/\mathfrak h-(1/15+16\gamma/\mathfrak h)/s^3\big]\). A subtraction length \(T\) with \(c\ge0\) and the positive kernel \(J_T\) now give a positive Neumann series and eventual strict positivity of \(V\) and \(u\).

For an eventual exponential comparison with wave number \(k>0\), the new term in (3) is subleading. For the sharper comparisons \(v_q=\chi(\eta)\eta^{1/2}e^{k\eta^2/2+q/\eta^2}\), with a smooth cutoff \(\chi\) equal to one at late times, it contributes
\[
 -\frac{8F_0}{\mathfrak h k^4}\eta^{-4}+o(\eta^{-4})
\]
to \((\mathcal B_fv_q)/v_q\) relative to the vacuum kernel. To compute this, put \(x=\eta(\eta-s)\) and use \(I(\tau)=F_0\tau^3/3+O(\tau^5)\), from the second momentum moment of \(f\). The rescaled comparison ratio tends to \(e^{-kx}\), and \(\int_0^\infty x^3e^{-kx}dx=6/k^4\). The \(G\) term contributes \(O(\eta^{-6})\) on \(s\ge\eta/2\). For \(s<\eta/2\), both kernels grow at most polynomially and the comparison ratio is exponentially small. These estimates justify the expansion with the same dominated bounds as in the vacuum calculation. [Vacuum comparison expansion](https://github.com/the-omega-institute/trureturing-experiments/blob/69f8ea1409ca2d2061b4fcce3cd88080b741bd6a/experiments/quantum-geometry/radiation-retarded-growth/README.md)

Let \(k_*\) be the unique positive root of
\[
 \log(A\mu/k_*)+C/k_*^2=0,\qquad
 \mu=\sqrt2 M\exp(19/30-\gamma_{\rm E}
                          +144\alpha_{\rm eff}/(\kappa\mathfrak h)).
\]
At \(k=k_*\) the coefficient of \(\eta^{-4}\) in the sharp comparison becomes
\[
 \frac1{8k_*^2}-\frac{3C}{4k_*^4}-\frac1{15k_*^2}
 -\frac{8F_0}{\mathfrak h k_*^4}
 +2q\Big(\frac1{k_*}+\frac{2C}{k_*^3}\Big).
\]
This is strictly increasing in \(q\). Choose negative and positive coefficients for upper and lower comparisons. At any first contact of a nonnegative history the local terms vanish and the remaining causal finite-part integral is strictly positive, as is the contribution of a nonnegative ordinary kernel. This is the same comparison criterion as for the vacuum-derived kernel. Scaling on the preceding compact interval orders the upper and lower comparisons. Both \(V\) and \(u\) therefore have the sharp two-sided orders
\[
 V\asymp \eta^{1/2}e^{k_*\eta^2/2},
 \qquad u\asymp\eta^{-3/2}e^{k_*\eta^2/2}.
\]
In background proper time \(t=A\eta^2/2\), this is \(u\asymp t^{-3/4}e^{p_*t}\), with \(p_*=k_*/A\) and \(p_*^2\log(p_*/\mu)=24/(\kappa\mathfrak h)\). The infrared covariance changes the first sharp barrier coefficient while preserving the proper-time rate. The estimates concern the linear response around the exact semiclassical solution.

## Replay

The replay verifies the algebraic cancellation in (2), the positivity bound in (4) and the first ordinary-kernel correction by direct quadrature. It uses the pinned infrared state, causal inverse and retarded comparison as inputs.

~~~sh
python3 -B ch39-radiation-exact-background-growth.py
~~~
