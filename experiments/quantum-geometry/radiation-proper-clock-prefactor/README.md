# Signed curvature asymptotic at a fixed proper deadline

Use the two equal-energy Gaussian radiation states and the fixed smooth proper-time probe of the logarithmic-rate experiment. In its notation, the probe has first potential \(V=-e^{-a/(t-s_*)}\) after onset. The free Wick difference has positive right edge \(G(q)=c e^{-g/(b-q)}\) with \(a,g,c>0\), \(b=2s_*-T\), and vanishes for \(q\ge b\). Let \(A_0=a_0(T)\) be the background scale factor at the conformal cutoff. The two perturbed conformal endpoints at the fixed background proper deadline have the common expansion \(T+\beta\lambda+\beta_2\lambda^2+o(\lambda^2)\). Here \(\beta>0\). Set \(L=2\sqrt a+\sqrt g\). With the same labeling \(\Delta R=R_2-R_1\) as for \(G=J_2-J_1\), the actual proper-time curvature difference satisfies
\[
 \Delta R(\tau_0(T))\sim
 \frac{6\pi c\sqrt a\,g^{1/4}\beta^7}
 {\mathfrak h A_0^2 L^{15/2}}\,
 e^{L^2\beta_2/\beta^2}\,
 \frac{\lambda^9}{\log(1/\lambda)}e^{-L^2/(\beta\lambda)}
 \qquad(\lambda\downarrow0).
\]
In particular the curvature difference at the deadline itself is positive. [Logarithmic rate for the full histories](https://github.com/the-omega-institute/trureturing-experiments/blob/c5718f5713bbbbdecae16b13f5bd47ca777870a1/experiments/quantum-geometry/radiation-fixed-clock-exponential-rate/README.md) · [Fixed-source construction](https://github.com/the-omega-institute/trureturing-experiments/blob/e3650bef0eeb4b44804e9792e2560aee0ed81bf4/experiments/quantum-geometry/radiation-fixed-clock-probe-endpoint/README.md)

## The Wick edge coefficient

Write \(\delta=t-T>0\), and \(P_a(x)=\int_0^x e^{-a/u}du\). The uniform prefix estimate gives \(Q_1/(\lambda V)=1+O(\lambda)\) at all post-onset times in the chosen interval. The first Dyson density, multiplied by \(dr=2dx\), is \(-\lambda P_a(x)(1+O(\lambda))dx\). The higher Dyson densities contribute a relative \(O(\lambda)\) by the same estimate relative to the first term. The Dirac terms vanish in the Wick difference, so on the first state's actual metric
\[
 F(T+\delta)=J_2[Q_1](T+\delta)-J_1[Q_1](T+\delta)
 =c\lambda^2\mathcal I(\delta)(1+O(\lambda)),
\quad
 \mathcal I(\delta)=\iint_{x,y>0,\,x+y<\delta}
 P_a(x)P_a(y)e^{-g/(\delta-x-y)}dx\,dy.
\]
The error is uniform for \(0<\delta\le B\lambda\) and fixed \(B>0\). Substituting \(z=a/u-a/x\) gives \(P_a(x)=(x^2/a)e^{-a/x}(1+O(x))\) uniformly as \(x\downarrow0\). In the scaled triangle \(x=\delta X,\ y=\delta Y\), the phase is \(\Phi=a/X+a/Y+g/(1-X-Y)\) with unique minimizer \(X=Y=\sqrt a/L\), \(1-X-Y=\sqrt g/L\). Its minimum is \(L^2\) and its two-dimensional Hessian determinant there is \(4 L^7/(a\sqrt g)\). The limiting scaled amplitude at the minimizer is \(X^2Y^2/a^2=1/L^4\). The Jacobian and primitive factors give \(\delta^6\), and the two-dimensional Gaussian integral gives an additional \(2\pi\delta/\sqrt{\det \nabla^2\Phi}\). Outside any fixed interior neighborhood of the minimum the phase has a strict gap and the scaled amplitude is bounded. Thus
\[
 \mathcal I(\delta)\sim K\,\delta^7 e^{-L^2/\delta},
 \qquad K=\pi\sqrt a\,g^{1/4}/L^{15/2}.
\]

## The logarithmic inverse on the actual smooth solutions

Write \(\mathcal H=a'/a\) and normalize the physical integrated residual of each state by \(4/(\kappa\mathfrak h\mathcal H_Q)\). The normalized residual is \(\mathcal K Q+N_j(Q,\lambda)\), with the causal finite part \(\mathcal K\) and its inverse satisfying \(\mathcal J*\mathcal K=-\mathrm{id}\). At \(Q_1\) the normalized residual of state 2 is
\[
 d(t)=\frac{2}{\mathfrak h}F(t)
 -\frac{4}{\mathfrak h\mathcal H_1(t)}
 \int_T^t[Q_1(s)-(t-s)Q_1'(s)/2]F(s)ds .
\]
The sign follows from geometry minus \(\kappa\) times matter. The history term is \(O(\delta)\lambda^2\mathcal I(\delta)\), since \(\mathcal I\) is increasing. Thus \(d(T+\delta)=(2c/\mathfrak h)\lambda^2\mathcal I(\delta)(1+O(\lambda+\delta))\). [Integrated Friedmann residual](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

Along the two smooth potentials, \(\|N_2(Q_2,\lambda)-N_2(Q_1,\lambda)\|_\infty\le C\|\Delta Q\|_\infty\) on every prefix ending in the enlarged observation interval, with \(\Delta Q=Q_2-Q_1\). The regular Wick terms have this bound by the Dyson and integrable logarithm estimates, and the ordinary geometric and source terms have it by the scale-factor and clock ODEs. For the Wick history term with a derivative, split \(Q_2(J_2[Q_2])'-Q_1(J_2[Q_1])'\) as \(\Delta Q(J_2[Q_1])'+Q_2(J_2[Q_2]-J_2[Q_1])'\). The first factor \( (J_2[Q_1])'\) is uniformly bounded by joint smoothness. Integrate the second term by parts. The only part still requiring an estimate is an ordinary integral \(\int_T^t B(t,s)\mathcal K\Delta Q(s)ds\) with bounded \(B,\partial_s B\). This also covers the undifferentiated Wick history term. The causal function \(k(x)=\mathbf 1_{x>0}\log(x/T_{\rm sub})\) is locally integrable and its distributional derivative is \(\mathcal K\). Indeed integration by parts gives the finite-part subtraction at \(T_{\rm sub}\). Integrate \((k*\Delta Q)'\) against \(B\). The lower boundary vanishes and the entire expression is bounded by \(C\|\Delta Q\|_\infty\) on the prefix using the finite \(L^1\) norm of \(k\). The smooth uniform bounds used here are for the two solutions and their Wick squares, including \(Q_2'\) and \(Q_2''\).

The equation for the difference is \(\Delta Q=\mathcal J*d+\mathcal J*[N_2(Q_2,\lambda)-N_2(Q_1,\lambda)]\). Both differences vanish before \(T\). On \([T,T+\delta]\), the causal kernel has mass \(M(\delta)=\int_0^\delta\mathcal J(s)ds\to0\). By positivity of \(\mathcal J\) and monotonicity of \(\mathcal I\), the prefix supremum of the leading convolution \((\mathcal J*\mathcal I)(\delta)\) is its endpoint. Absorbing \(C M(\delta)\|\Delta Q\|_\infty\) in the prefix estimate also bounds the correction pointwise relative to that endpoint. Consequently
\[
 \Delta Q(T+\delta)\sim (2c/\mathfrak h)\lambda^2(\mathcal J*\mathcal I)(\delta)
\]
uniformly for \(0<\delta\le B\lambda\) as \(\lambda\downarrow0\).

The positive Gamma integral for \(\mathcal J\) gives
\[
 M(d)=\int_0^\infty
 \frac{\exp[-v\log(T_{\rm sub}e^{\gamma_{\rm E}}/d)]}{\Gamma(1+v)}\,dv
 \sim \frac1{\log(1/d)}.
\]
The asymptotic follows by scaling \(v\) by the logarithm and using continuity at \(v=0\) and boundedness of \(1/\Gamma(1+v)\) for \(v\ge0\). For a fixed \(0<\epsilon<1\), on \(0\le s\le\delta^{2+\epsilon}\) the ratio \(\mathcal I(\delta-s)/\mathcal I(\delta)\) tends uniformly to one. On \(s\ge\delta^{2-\epsilon}\) the ratio is at most \(C\exp(-L^2\delta^{-\epsilon})\), by the prefactor estimate and the phase difference. Monotonicity bounds the remaining part by one. The corresponding masses give, after multiplying the normalized convolution by \(\log(1/\delta)\), lower and upper limits bounded by \(1/(2+\epsilon)\) and \(1/(2-\epsilon)\). Letting \(\epsilon\) tend to zero gives \((\mathcal J*\mathcal I)(\delta)\sim\mathcal I(\delta)/(2\log(1/\delta))\). [Positive causal Gamma kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/413098de83b548d05cbf1065d9f2193e69859dca/experiments/quantum-geometry/radiation-linear-retarded-constraint/README.md)

## Evaluate at the two moving endpoints

Let \(\eta_j(\lambda)\) be the conformal time of the fixed proper deadline in each state. The common first two endpoint coefficients are fixed by the clock expansion on the common conformal history,
\[
 \beta=-\tau_1(T)/A_0,\qquad
 \beta_2= -[\tau_2(T)+\beta a_1(T)+\beta^2 a_0'(T)/2]/A_0 .
\]
Here subscripts on \(\tau_1,\tau_2,a_1\) in these two coefficient formulas denote amplitude coefficients, with the quadratic coefficient equal to half the second derivative. Write \(\eta_{\max}=\max(\eta_1,\eta_2)\). Integrating the difference of the scale-factor ODEs with zero data at \(T\) gives \(\|a_2-a_1\|_\infty\le C(\eta_{\max}-T)^2\|\Delta Q\|_\infty\) on this prefix. A further integration gives \(\|\tau_{Q_2}-\tau_{Q_1}\|_\infty\le C(\eta_{\max}-T)^3\|\Delta Q\|_\infty\), which also controls \(|\eta_2-\eta_1|\) by the positive clock slope. Since the clock endpoints differ by \(o(\lambda^2)\), the leading expression \(\delta^7 e^{-L^2/\delta}/\log(1/\delta)\) has asymptotically equal values at \(\delta=\eta_{\max}-T\) and at \(\eta_1-T\). The prefix response bound therefore shows that these timing and scale corrections are \(o(\Delta Q(\eta_1))\). Uniform conformal derivatives of \(R=6Q/a^2\) justify the estimate for evaluation at the two different times. In particular \(\Delta R(\tau_0(T))\sim6\Delta Q(\eta_1)/A_0^2\). Finally \(1/(\eta_1-T)=1/(\beta\lambda)-\beta_2/\beta^2+o(1)\) supplies the stated coefficient. [Proper-time endpoint comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/b66d6add2a6b8c89925b86cc7559d71962cf6ca3/experiments/quantum-geometry/radiation-proper-clock-reconstruction/README.md)

## Replay

Run the Python 3 companion. It checks the Hessian coefficient, the residual sign and the leading conformal-to-proper endpoint factor. Pass the pinned logarithmic-rate, fixed-source, nonlinear-constraint and linear-inverse READMEs in that order when replaying against immutable versions.
