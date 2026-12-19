# Growth projection and delayed memory on the exact radiation background

Work in the exact homogeneous continuum radiation model \(a=A\eta\), with an incoming conformal vacuum plus the positive Gaussian velocity covariance of radial density \(f(k)\). The total unperturbed matter stress obeys the semiclassical Einstein equations with conserved classical radiation. Fix a regular sufficiently late initial time and the geometric couplings, and use the same incoming state when varying the metric. Let \(t=A\eta^2/2\), \(W(t)=\eta^{-1/2}V(\eta)\), \(V=u''+2u'/\eta\). The relative variation of the scale factor is \(u\). [Exact radiation state](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Exact-background retarded constraint](https://github.com/the-omega-institute/trureturing-experiments/blob/68cc6682a36d19ec61d467cbeffccf4e5d171720/experiments/quantum-geometry/radiation-exact-background-growth/README.md)

## Proper-time growth projection

The integrated equation conjugated to proper time has the frozen symbol \(-D(p)/p^2\), where \(D(p)=p^2\operatorname{Log}(p/\mu)-C\), \(C=24/(\kappa\mathfrak h)\) and \(\mathfrak h=\hbar/(4\pi^2)\). The invariant scale \(\mu\) is fixed by the local couplings. Denote the positive pole by \(p_*\) and put \(a_*=-p_*^2/D'(p_*)\). The causal inverse has kernel \(a_*e^{p_*t}+k_{\rm s}(t)\), with \(k_{\rm s}\in L^1(0,\infty)\). The ordinary remainder of the vacuum-reference operator is \(E(t,q)\). The added state yields an additional kernel
\[
 E_f(t,q)=-\frac4{A\mathfrak h\sqrt{\eta s}}
           [I_f(\eta-s)+\gamma G(\eta,s)],\qquad
 \eta=\sqrt{2t/A},\quad s=\sqrt{2q/A},\quad
 \gamma=\mathfrak h/360 ,
\]
where \(I_f\) and \(G\) are from the integrated infrared constraint. Indeed \(ds=dq/(As)\) and the conjugation contributes \(\sqrt{s/\eta}\). Write \(E^{(f)}=E+E_f\). For \(q\ge t/2\), using \(\eta-s=2(t-q)/(A(\eta+s))\), \(I_f(l)\le F_0l^3/3\), and \(G\le4l^2/s^3\), where \(F_0=\int f\), gives
\[
 |E_f(t,q)|\le C_f[(t-q)^3/t^2+(t-q)^2/t^3] .
\]
For \(q<t/2\) and \(q\ge t_i>0\) the kernel grows at most polynomially in \(t\). Thus every positively exponentially weighted row and column satisfies the corresponding \(O(t^{-2})\) or \(O(q^{-2})\) estimate used in the growing-pole and adjoint constructions. In particular the exact solution has a linear source functional
\[
 \mathcal P_f(S)=\lim_{t\to\infty}e^{-p_*t}W(t),
\]
with a nonzero value on every compact nonzero nonpositive source from the stated sufficiently late initial time. The late weighted fixed point of the frozen causal inverse on \(e^{-p_*t}W\) has contraction constant \(O(T^{-1})\). The same estimate with the pole integrated toward the future gives the subexponential response precisely on \(\ker\mathcal P_f\), of codimension one, using weights \(e^{-at}\) for \(0<a<p_*\). The early finite history is subtracted as in the frozen-pole argument. [Vacuum-reference projection proof](https://github.com/the-omega-institute/trureturing-experiments/blob/856ecb890b88af461ce5e5f093369d31f7371c59/experiments/quantum-geometry/radiation-retarded-symbol/README.md)

At fixed proper-time lag \(x=t-q\), since \(I_f(l)=F_0l^3/3+O(l^5)\),
\[
 \lim_{t\to\infty}t^2 E_f(t,t-x)
       =-\frac{F_0 x^3}{3\mathfrak h A^2}.
\]
The exponential row estimates justify its weighted integral. The corresponding column expansion has error \(O(q^{-3})\) after integrating against \(e^{-p_*x}\), by Taylor expansion for \(x\le q/2\) with polynomial bounds in \(x\), and exponential control beyond it. Consequently the projection and the source weight of the earlier calculation have their first correction with
\[
 \Lambda_f=\frac7{480p_*^2}-\frac{3C}{16p_*^4}
                            -\frac{2F_0}{\mathfrak h A^2p_*^4}.
\]
More explicitly \(e^{-p_*t}W=\mathcal P_f(S)(1+a_*\Lambda_f/t)+o(t^{-1})\). For \(\sigma(t)=(t^{-1/4}\widehat G(t))'\), where \(\widehat G\) is the conjugated forcing, the representation by the bounded adjoint weight gives
\[
 \omega_f(s)=\frac{a_*}{p_*}e^{-p_*s}s^{1/4}
       \left[1+\frac{1/(4p_*)-a_*\Lambda_f}{s}+O(s^{-2})\right].
\]
The adjoint inverse is the same blockwise \(L^1,L^\infty\) argument with \(E^{(f)}\) in place of \(E\), since its weighted column bounds still hold. [Adjoint source weight](https://github.com/the-omega-institute/trureturing-experiments/blob/3641abac6f212d9e36f1007f02b77b9a61c3a5c9/experiments/quantum-geometry/radiation-retarded-source-weight/README.md)

## Matching growth amplitudes in two distinct states

Use the positive spectral perturbation \(f_\varepsilon=f+\varepsilon g\) with the same exact late stress and even moments, where its lag difference is \(I_{f_\varepsilon}-I_f=\varepsilon H\) on positive lags. Assume \(H\ge0\) is smooth compactly supported with \(a=\inf\operatorname{supp}H>0\), and \(b=\sup\operatorname{supp}H<\eta_0\). Take compact nonpositive sources in the two backgrounds scaled so that their projections agree at \(P>0\). The sources can differ; the common normalization exists by the positive comparison result. Put \(w_j=e^{-p_*t}W_j\), with \(j=0,1\) for the baseline and modified spectrum, and \(d=w_1-w_0\). Then \(d\to0\) and the change of operator is
\[
 \delta E(t,q)=-\frac{4\varepsilon}{A\mathfrak h\sqrt{\eta s}}H(\eta-s).
\]
Introduce the positive function
\[
 \Phi(t)=\int_a^b H(l)\exp[-p_*\sqrt{2At}\,l+p_*Al^2/2]\,dl,
 \qquad \beta=p_*a\sqrt{2A}.
\]
The matched trajectories satisfy the sharp asymptotic
\[
 d(t)\sim -\frac{8a_*\varepsilon P}{\mathfrak h\beta}
                 \sqrt t\,\Phi(t).
 \tag{1}
\]

To prove it, write \(\overline E(t,q)=e^{-p_*(t-q)}E^{(f)}(t,q)\) and similarly \(\delta\overline E\). The normalized effective source difference is \(Y=F-\overline E d\) with \(F=e^{-p_*t}\Delta\widehat G-\delta\overline E w_1\). On the support of \(H\) use the exact variable \(l=\eta-s\). The Jacobian changes the prefactor of \(\delta E\) to \(-4\varepsilon\sqrt{s/\eta}/\mathfrak h\); this square-root factor tends uniformly to one on \([a,b]\). Also \(w_1(q)\to P\) uniformly over these lags, and the external difference grows at most polynomially before the exponential normalization. This gives \(F(t)\sim(4\varepsilon P/\mathfrak h)\Phi(t)\). The logarithmic derivative of \(\Phi\) in \(\sqrt t\) is \(-p_*\sqrt{2A}\) times its positive weighted mean lag, which tends to \(a\) by concentration near the lower endpoint. Hence \(\log\Phi/\sqrt t\to-\beta\) and \(\int_t^\infty\Phi(q)dq\sim2\sqrt t\,\Phi(t)/\beta\).

Put \(k(t)=e^{-p_*t}k_{\rm s}(t)\). The exact matched projection and integrable effective source give \(\int_{t_i}^\infty Y=0\), and the causal representation becomes
\[
 d(t)=\int_{t_i}^t k(t-q)Y(q)dq-a_*\int_t^\infty Y(q)dq.
 \tag{2}
\]
Let \(m(t)=\sqrt t\,\Phi(t)\). In the tail \([T,\infty)\), solve (2) in the norm \(\sup |d|/m\), retaining the early history in the known forcing. The ratios \(m(q)/m(t)\) for \(q\le t\) are bounded by \(C_\zeta e^{\zeta(t-q)}\) for any \(\zeta>0\), by the bounded logarithmic derivative in \(\sqrt t\). For \(q\ge t\) they are at most \(\sqrt{q/t}\exp[-\beta(\sqrt q-\sqrt t)]\). The row bound gives \(|\overline E_T d(t)|\le Ct^{-2}m(t)\|d/m\|_\infty\). Stable convolution of this term has norm \(O(T^{-2})\), and integrating it toward the future has norm \(O(T^{-3/2})\), as follows from the change of variables \(v=\sqrt q\). The known early history terms have an exponential bound after normalization at late times. The known forcing belongs to this weighted space after applying (2), since its stable convolution is \(O(\Phi)\) and its future integral is \(O(m)\). For large \(T\), contraction constructs a weighted solution. The same tail operator is contractive in the unweighted bounded norm, with bound \(O(T^{-1})\). The actual bounded difference therefore equals this weighted solution. This argument establishes \(d=O(m)\) before using that bound to extract its leading coefficient.

In (2), the stable convolution of \(F\) is \(O(\Phi)\), while the stable convolution and future integral of \(\overline E_T d\) are \(O(t^{-3/2}m(t))\) in total. Early history contributions are exponentially small. Thus the leading term is \(-a_*\int_t^\infty F(q)dq\), which proves (1). In particular \(\log|d|/\sqrt t\to-\beta\). Since \(H\) vanishes to every order at the first support point, Laplace integration of this smooth envelope gives \(d(t)=O_N(t^{-N}e^{-\beta\sqrt t})\) for every fixed \(N\). Equal late stress, even moments and matched growing amplitudes leave a distinguishable trajectory whose rate is set by the first conformal lag of the difference. [Equal-stress spectral perturbation](https://github.com/the-omega-institute/trureturing-experiments/blob/e7fd95aa1f5564bf1703f6fbc5f78c76dc5e660f/experiments/quantum-geometry/radiation-equal-stress-distinct-response/README.md)

## Replay

The companion checks the change of variables and cubic coefficient from the added state kernel. A separate positive polynomial lag fixture checks the endpoint integral and future-tail asymptotic. This finite fixture tests the coefficient and logarithmic rate; the proof above applies to the smooth compact spectra.

~~~sh
python3 -B ch39-radiation-matched-growth.py
~~~
