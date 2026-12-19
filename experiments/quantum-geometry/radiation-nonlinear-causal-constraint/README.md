# Nonlinear causal constraint near exact infrared radiation

Consider the spatially flat continuum model with a massless minimally coupled scalar, vanishing renormalized cosmological constant and fixed local gravitational and stress renormalization constants. On the background \(a_0(\eta)=A\eta\), use the conformal vacuum and the positive Gaussian velocity covariance of the exact infrared solution. Fix its conserved classical radiation constant. Choose a regular initial time \(i>\eta_0\) and an observation endpoint \(b>i\). A smooth prescribed isotropic source has conformal energy \(\lambda S(\eta)=a(\eta)^4\rho_S(\eta)\), with \(S=0\) on an incoming neighborhood of \(i\). Its pressure is fixed by conservation on the varied metric. Use the same incoming scalar covariance and require the metric to agree with the background on the incoming interval.

For sufficiently small \(|\lambda|\) there is a unique smooth retarded homogeneous solution near the exact background on this finite interval. Uniqueness is local in the Hölder norm of \(Q=a''/a\). The linearization at \(\lambda=0\) is the existing exact-background constraint. The analytic steps below adapt the causal finite-part inversion to this infrared state and this integrated nonlinear energy equation. [Exact infrared background](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Local semiclassical existence methods](https://arxiv.org/abs/2007.14665)

## Wick square as a nonlinear function of \(Q\)

Write \(\mathcal H=a'/a\) and \(\mathfrak h=\hbar/(4\pi^2)\). For a trial \(Q\), solve \(a''=Qa\) with \(a(i)=Ai\), \(a'(i)=A\). A sufficiently small Hölder ball around zero keeps \(a,a'>0\) on the interval. In conformal variables the scalar modes obey \(w''+k^2w=Qw\). For the normalized vacuum modes expand \(w=\sum_{n\ge0}w_n\), with \(w_0=e^{-ik\eta}\) and \(w_n\) obtained by applying the causal sine propagator \(\sin(k(\eta-s))/k\) to \(Qw_{n-1}\). Write \(J=a^2\langle\phi^2\rangle_{\rm ren}\). With the same point-splitting scale \(M\) and finite-part length \(T\) as in the vacuum calculation,
\[
 J=\frac{\mathfrak h}{2}\,[\mathcal K_T Q+c_J(a)Q]+N_2(Q)+N_{\ge3}(Q)+J_f(Q),\qquad
 c_J(a)=\log(\sqrt2 MaT)+5/6 .
 \tag{1}
\]
Here \(J_f(Q)\) is the Wick square from propagating the smooth Gaussian covariance. Its incoming velocity propagator is \(\sin(k\eta)/k\). Equation (1) holds exactly on smooth incoming-flat potentials. The equal-time spatial splitting of the order-one mode integral gives the same finite part as at \(a_0\). In the local subtraction \(a^2 U/\sigma\) the finite term is \(Q/6\), and the logarithmic coefficient of the subtraction is \(-Q\log(Mar/\sqrt2)\) at coordinate separation \(r\). Those identities are pointwise for the varied scale factor and give the \(a\)-dependent coefficient in (1). [Point splitting and finite part](https://github.com/the-omega-institute/trureturing-experiments/blob/c0c868b40cd273e81cd23cb9b042592e9efd4c56/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md)

At degree two, combine \(2\operatorname{Re}(\overline{w_0}w_2)\) with \(|w_1|^2\) over the ordered triangle \(i<r<s<\eta\). The radial integrand reduces to \(Q(s)Q(r)[\cos(2k(s-r))-\cos(2k(\eta-r))]/k\), with overall factor \(\mathfrak h\). Abel integration yields
\[
 N_2(Q)(\eta)=\mathfrak h\int_{i<r<s<\eta}Q(s)Q(r)\log\frac{\eta-r}{s-r}\,dr\,ds .
 \tag{2}
\]
For positive Abel parameter the integrated kernel is the corresponding half-log quotient of the sums of squares. It lies between zero and the displayed logarithm. The same limit is obtained by equal-time spatial splitting, since \(\sin(kr)/(kr)=\int_0^1\cos(krv)dv\). The shifted logarithms of the differences of the cosine arguments converge in \(L^1\) over the compact time triangle by local integrability and continuity of log translations in \(L^1\). Formula (2) is \(C^1\) and locally Lipschitz in that norm as a function of \(Q\) in the uniform norm. The upper boundary contributes zero upon differentiation, and integrating \(1/(\eta-r)\) over \(r<s<\eta\) gives a finite row integral.

On a bounded interval and a bounded ball of \(Q\), the Dyson series is absolutely convergent at each \(k\). For \(k\ge1\), its degree-\(n\) contributions to \(w\) are bounded by \(k^{-n}(\|Q\|_\infty(b-i))^n/n!\). The first time derivative costs at most one factor \(k\), since one can differentiate the last sine propagator and \(w_0\). Interpolating the sup and Lipschitz bounds costs at most \(k^\alpha\) in a \(C^\alpha\) norm for \(0<\alpha<1\). The terms of total degree at least three in \(|w|^2\) thus have integrable radial bounds in \(C^\alpha\), since the slowest high-frequency bound is \(k^{-2+\alpha}\). At \(0<k\le1\) the finite-interval sine propagator is bounded by its lag. The radial weight \(k\,dk\) gives an integrable bound there. These estimates apply to the homogeneous multilinear coefficients with factorial bounds, and give a smooth map \(N_{\ge3}\) in the \(C^\alpha\) norm. They also justify removing the spatial splitting by domination. For \(J_f(Q)\) the smooth covariance and its finite momentum moments give a smooth map into \(C^\alpha\) by the same finite-interval mode estimates, using one time derivative in the norms. The same estimates apply to any finite number of derivatives in a parameter translating the incoming Gaussian data, since each derivative supplies only a fixed momentum power. For a smooth solution, the prescribed incoming Hadamard covariance propagates by the smooth Klein–Gordon equation. [Hadamard propagation](https://doi.org/10.1007/BF02199503)

## Integrated energy constraint

Let \(E=a^4\rho\) be conformal proper energy density. Separate the trace \(-\Box(J/a^2)/2\) from the geometric terms. Conservation gives a primitive for its energy with derivative \(QJ'/2\) after adding \(\mathcal H J'/2-\mathcal H^2J/2\) to \(E\). Specifically the Wick contribution to \(E\) is
\[
 -\tfrac12\mathcal H J'+\tfrac12\mathcal H^2J
                  +\tfrac12\int_i^\eta Q(s)\,dJ(s)+E_{\rm in}^{J}.
\]
The constant is fixed by the incoming reference. This identity follows by differentiating and using \(\mathcal H'=Q-\mathcal H^2\). Its integral from \(i\) is, up to that incoming affine term and the lower boundary term,
\[
 -\tfrac12\mathcal H J+\tfrac12\int_i^\eta QJ\,ds
       +\tfrac12\int_i^\eta(\eta-s)Q(s)\,dJ(s).
 \tag{3}
\]
The \(\operatorname{tr}E_{R^2}=6\Box R\) identity absorbs the geometric \(\mathfrak h\,\Box R/120\) term into \(\widetilde\alpha=\alpha_{\rm eff}-\kappa\mathfrak h/720\) on the Einstein side. In conformal units \(a^4 E_{R^2,00}=36(\mathcal H Q)'-54Q^2\), where the subscript is the proper comoving component. This follows from \(R=6Q/a^2\) and \(R_{00}=-3(Q-\mathcal H^2)/a^2\) in that frame. The remaining geometric quantum trace multiplied by \(a^4\) is
\(\mathfrak h[-\mathcal H^2(Q-\mathcal H^2)/60+Q^2/8]\).
Conservation integrates its contribution to \(E\) as
\(\mathfrak h[\mathcal H^4/240-\tfrac18\int_i^\eta\mathcal H Q^2]+E_{\rm in}^{\rm geom}\).
All early constants are fixed by the actual unperturbed state.

Integrate the exact Friedmann energy equation from \(i\), substitute (3), and subtract its background version. The geometric left-hand side before background subtraction is \(3\int_i^\eta a'^2\,ds+\widetilde\alpha[36\mathcal H Q-54\int_i^\eta Q^2\,ds]\). The right-hand side includes \(\kappa\) times (3), the integrated geometric quantum energy and the integrated classical and prescribed source energies. The classical radiation term subtracts out. In (3) the local term \(-\mathcal H J/2\) contains \(-\mathfrak h\mathcal H\mathcal K_T Q/4\). Since \(\mathcal H>0\), the integrated equation solves for this singular term and takes the form
\[
 \mathcal K_T Q=\mathcal F(Q,\lambda S),\qquad \mathcal F(0,0)=0 .
 \tag{4}
\]
All the constants subtracted at the early end agree with those of the fixed incoming solution.

## Local inversion and smoothness

Fix \(1/2<\beta<\alpha<1\) and work in the \(C^\alpha\) space of potentials vanishing on a fixed incoming gap. For the zero extension of \(Q\) on the left, the finite-part integral maps \(C^\alpha\) to \(C^\beta\) continuously. Indeed in a time increment \(\delta\), the lag integral below \(\delta\) is bounded by \(C\|Q\|_\alpha\delta^\alpha\). Above \(\delta\) the double difference is at most \(2\|Q\|_\alpha\delta^\alpha\); integrating the lag to a fixed upper bound adds the logarithmic factor. Larger lags vanish once both the past support and the subtraction length have been passed. Thus (1) maps to \(C^\beta\). In (3), the term \(\int_i^\eta(\eta-s)Q(s)\,dJ(s)\) is the ordinary integral of the Young primitive \(\int_i^\eta Q(s)\,dJ(s)\). The primitive is \(C^\beta\) and bounded bilinearly in the \(C^\alpha\) and \(C^\beta\) norms, since \(\alpha+\beta>1\). Its ordinary integral is \(C^1\) with \(C^\beta\) derivative. In (4) the only unintegrated \(\mathcal K_TQ\) has already been isolated. Each remaining term is a smooth map into \(C^\alpha\), including products, the integral of \(QJ\), and division by the positive \(\mathcal H\). All subtracted expressions vanish on the gap.

Write \(\mathcal J_T\) for the positive locally integrable causal convolution inverse of \(-\mathcal K_T\). Equation (4) is equivalent to \(Q=-\mathcal J_T*\mathcal F(Q,\lambda S)\). In a \(C^\alpha\) norm of the zero extension to the left, convolution on a short interval has norm at most the mass of \(\mathcal J_T\) there. This follows from translation invariance of the Hölder norm. On a fixed finite observation interval one can instead use the Banach implicit function theorem at \((Q,\lambda)=(0,0)\). The derivative of the preconditioned equation in \(Q\) is the identity plus the causal inverse composed with a smooth multiplication and a smooth ordinary Volterra kernel, by direct variation of (1)–(3). The linearization is exactly the potential equation for \(V\) on the original infrared background, since \(\delta Q=u''+2u'/\eta\) and the incoming data agree. In the equivalent norm \(\|e^{-p(\eta-i)}Q(\eta)\|_\alpha\), the convolution norm is at most \((\gamma_{\rm E}+\log(Tp))^{-1}\). The weighted ordinary kernel is \(e^{-p\ell}B(\eta,\eta-\ell)\) under the lag integral; the smooth dependence at fixed \(\ell\) and the zero incoming extension bound its Hölder operator norm by \(O(p^{-1})\). The weighted multiplication bound is independent of \(p\). Choosing \(p\) large gives an invertible derivative in \(Q\). This proves existence, uniqueness in a neighborhood, and smooth dependence on the source amplitude in the selected Hölder norm. [Causal inverse](https://github.com/the-omega-institute/trureturing-experiments/blob/413098de83b548d05cbf1065d9f2193e69859dca/experiments/quantum-geometry/radiation-linear-retarded-constraint/README.md) · [Linearization on the infrared background](https://github.com/the-omega-institute/trureturing-experiments/blob/68cc6682a36d19ec61d467cbeffccf4e5d171720/experiments/quantum-geometry/radiation-exact-background-growth/README.md)

To recover smoothness in time, solve first on a slightly larger finite interval. Make a small conformal-time translation \(\theta\) while keeping a common strictly positive incoming gap before the support of the translated source. In the translated problem the background is \(A(\eta+\theta)\), the incoming Gaussian velocity propagator becomes \(\sin(k(\eta+\theta))/k\), and the prescribed energy is \(\lambda S(\eta+\theta)\). The vacuum plane-wave phase cancels from its Wick square. In the preconditioned equation the background, stress constants evaluated on the incoming slice, source, and smooth Gaussian covariance depend smoothly on \(\theta\). The same implicit function theorem in \(C^\alpha\) gives a smooth dependence on this parameter. By causality the translated original solution is a solution of the translated equation on the smaller interval with the proper fixed incoming data. The translated potential stays in the local uniqueness neighborhood because translation preserves the small Hölder bounds on the enlarged interval. It therefore coincides with the parameter-dependent solution on the smaller interval. Evaluating at any interior time proves smoothness of the original time dependence. Smoothness of the metric and standard propagation put (1) in its usual point-split Hadamard setting.

Finally differentiation of the integrated equation restores the energy constraint with the chosen incoming constants. For smooth perturbations the quantum, classical, geometric and prescribed source tensors are conserved, and homogeneity gives \(E'=-a^4\mathcal H T\) for each residual. Since \(\mathcal H>0\), the vanishing energy residual implies the vanishing spatial residual as well. This establishes the full homogeneous equations on the finite interval for sufficiently small sources.

## Replay

The companion compares the second-order sine kernel with its cosine difference and exact Abel integral. It also checks the nonlinear geometric energy identity and the two Wick integrations. The fixed-point estimates in the proof control the infinite series and the full nonlinear solution.

~~~sh
python3 -B ch39-radiation-nonlinear-causal-constraint.py
~~~
