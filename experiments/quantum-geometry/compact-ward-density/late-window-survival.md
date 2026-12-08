# Survival tests on a post-transient time window

Three hold times in a validated Markov window suffice for a survival-probability test with an unknown constant affine readout. All three times may be positive. The new certificate compares adjacent increments in the probability loss, extending the zero-hold contrast of the [rate-independent survival replay](rate-free-survival.md).

## Increment order for a finite spectrum

Let \(y=2B\tau\), where \(\tau\) is the physical hold time and \(B>0\) bounds half the diameter of the supported excitation frequencies. Use a calibrated normalized band \(|v_i|\le1\) and nonnegative weights \(w_i\) summing to one. The probability loss is
\[
L(y)=1-\left|\sum_i w_i e^{-iv_i y/2}\right|^2
=\sum_{i,j}w_iw_j D(\beta_{ij}y),\qquad
D(y)=1-\cos y,\quad \beta_{ij}=|v_i-v_j|/2.
\]
For every triple \(0\le u<s<t\le\pi\), put
\[
c=\frac{D(s)-D(u)}{D(t)-D(s)},\qquad r=\frac{s-u}{t-s}.
\]
Both denominators are positive. The following inequality holds for the entire class of finite spectra:
\[
0\le L(s)-L(u)\le c[L(t)-L(s)] .
\]

For a single difference frequency \(0\le\beta\le1\), the derivative ratio of \(D(\beta y)\) to \(D(y)\) is \(\beta\sin(\beta y)/\sin y\) on \(0<y<\pi\). To show it is nondecreasing, write
\[
W(y)=\beta\cos(\beta y)\sin y-\sin(\beta y)\cos y,\qquad
W'(y)=(1-\beta^2)\sin(\beta y)\sin y\ge0 .
\]
Since \(W(0)=0\), the derivative of \(\sin(\beta y)/\sin y\) is \(W(y)/\sin^2y\ge0\). Cauchy's mean value theorem expresses the two ratios of increments on \([u,s]\) and \([s,t]\) as derivative ratios at interior points of their respective intervals. The early ratio is at most the late ratio by monotonicity. This argument includes the endpoints \(u=0\) and \(t=\pi\), since the interior points have nonzero sine. Each single-frequency increment is nonnegative on the short window. Multiplication by the denominators and averaging with the nonnegative product weights give the stated inequality. A two-frequency spectrum at the band edges with suitable weights realizes \(kD\) for every \(k\in[0,1/2]\), so the constant \(c\) is attained with positive increments.

## Exponential shape and affine contrast

Suppose the reference survival probability after the earliest hold is
\[
P_M(y)=P_u e^{-\alpha(y-u)},\qquad y\in[u,t],\quad
0<P_u\le1,\quad \alpha=a/B>0 .
\]
Here \(a\) is the amplitude decay rate. This form specifies the decay between the sampled holds and permits a separately calibrated survival probability \(P_u\) at the first hold. Write \(A=1-P_M\), \(\ell=s-u\) and \(m=t-s\). The two increments are
\[
A(s)-A(u)=P_u(1-e^{-\alpha\ell}),\qquad
A(t)-A(s)=P_u e^{-\alpha\ell}(1-e^{-\alpha m}).
\]
Their ratio is
\[
R(\alpha)=
\frac{e^{\alpha\ell}-1}{1-e^{-\alpha m}}
=\frac{\int_0^\ell e^{\alpha z}\,dz}{\int_0^m e^{-\alpha z}\,dz}.
\]
The numerator integral increases strictly with \(\alpha\), and the denominator decreases strictly. Thus \(R\) is strictly increasing from \(r=\ell/m\) to infinity. There are three regimes.

| Hold geometry | Exponential separation |
| --- | --- |
| \(c<r\) | Every positive rate has a positive contrast, with a gap linear in weak rate. |
| \(c=r\) | Every positive rate has a positive contrast, with a gap quadratic in weak rate. |
| \(c>r\) | A unique \(\alpha_{\rm crit}>0\) satisfies \(R(\alpha_{\rm crit})=c\). The positive contrast certificate applies for \(\alpha>\alpha_{\rm crit}\). |

Assume each model has an observed binary failure mean \(Q(y)=b+v\,p(y)\), where \(p=L\) or \(p=A\). Within a given model the offset and gain are the same at the three holds. The model classes may have different readout parameters. Use the legal Bernoulli ranges \(b\ge0\), \(v\ge v_{\min}>0\) and \(b+v\le1\). Define the observed contrast
\[
C(Q)=[Q(s)-Q(u)]-c[Q(t)-Q(s)] .
\]
By the increment inequality \(C(Q_C)\le0\) for every finite closed spectrum. In the exponential model its value is
\[
G=v_M P_u H(\alpha),\qquad
H(\alpha)=1-(1+c)e^{-\alpha\ell}+c\,e^{-\alpha(\ell+m)} .
\]
This equals \(v_M[A(t)-A(s)](R(\alpha)-c)\), so \(G>0\) in the separating regimes above. The weak-rate expansions are
\[
H(\alpha)=(\ell-cm)\alpha+O(\alpha^2)\quad(c<r),\qquad
H(\alpha)=\frac{\ell(\ell+m)}2\alpha^2+O(\alpha^3)\quad(c=r).
\]
The derivative is \(H'(\alpha)=e^{-\alpha\ell}[(1+c)\ell-c(\ell+m)e^{-\alpha m}]\). The bracket increases strictly with \(\alpha\). For \(c\le r\), \(H\) increases for every positive rate. For \(c>r\), \(H\) decreases initially and then increases, crossing zero at \(\alpha_{\rm crit}\). It follows that a calibration \(P_u\ge P_{\min}>0\) and rate bound \(\alpha\ge\alpha_{\min}>0\) with \(R(\alpha_{\min})>c\) give the uniform separation
\[
G\ge v_{\min}P_{\min}H(\alpha_{\min}) .
\]
This bound uses a positive lower bound on the survival remaining at the first measured hold. It permits rates above \(\alpha_{\min}\) without a finite upper cutoff.

## Sharp distance and exact overlap at the three holds

The coefficients of \(C\) on \((u,s,t)\) are \((-1,1+c,-c)\), with absolute sum \(2(1+c)\). When the reference contrast \(G\) is positive, every finite closed model has observed distance
\[
\max_{y\in\{u,s,t\}}|Q_M(y)-Q_C(y)|\ge e_*,\qquad
e_*=\frac{G}{2(1+c)} .
\]
This is exact when the following physical construction is feasible. Choose an allowed closed gain \(v_C>0\) and put
\[
k=\frac{v_M[A(t)-A(u)]}{v_C[D(t)-D(u)]},\qquad
b_C=Q_M(u)+e_*-v_C kD(u).
\]
If \(k\le1/2\), \(b_C\ge0\), and \(b_C+v_C\le1\), take the closed loss \(kD\) realized by the two band-edge frequencies with weights \(q=(1-\sqrt{1-2k})/2\) and \(1-q\). Its observed change from \(u\) to \(t\) matches the reference change, and its contrast is zero. The construction gives the residuals
\[
(Q_C-Q_M)(u)=e_*,\quad
(Q_C-Q_M)(s)=-e_*,\quad
(Q_C-Q_M)(t)=e_* .
\]
All measured probabilities are legal under the displayed conditions.

For \(c>r\), take any rate with \(r<R(\alpha)\le c\). The increment ratio for frequencies \(-\beta,\beta\) is
\[
c_\beta=\frac{D(\beta s)-D(\beta u)}{D(\beta t)-D(\beta s)},\qquad 0<\beta\le1 .
\]
It is continuous, equals \(c\) at \(\beta=1\), and tends to \(r(s+u)/(t+s)<r\) at \(\beta=0\) by the quadratic expansion of \(D\). Some \(\beta\in(0,1]\) therefore realizes \(R(\alpha)\). Define
\[
k=\frac{v_M[A(t)-A(s)]}{v_C[D(\beta t)-D(\beta s)]},\qquad
b_C=Q_M(u)-v_C kD(\beta u).
\]
If \(k\le1/2\) and the offset and gain are legal, the two-frequency closed loss \(kD(\beta y)\) exactly matches the observed exponential mean at all three holds. This realizes equal Bernoulli laws for those observations. For sufficiently small \(\alpha\), feasibility follows if the two models share a fixed interior gain and the reference mean \(Q_M(u)\) stays strictly inside the admissible range of closed offsets for that gain. This holds for an interior reference offset and the global exponential, since \(Q_M(u)\) then tends to \(b_M\). The roots can be chosen uniformly away from \(\beta=0\) because the limiting ratio there is strictly below \(r\). Thus \(k=O(\alpha)\), the fitted offset approaches \(Q_M(u)\), and a fixed interior offset accommodates the fit. The threshold \(R=c\) allows \(\beta=1\) with the same feasibility requirements.

## Independent measurements at the three holds

Let \(G_{\min}>0\) be a guaranteed reference contrast, for example \(v_{\min}P_{\min}H(\alpha_{\min})\). On each independent preparation choose \(s,u,t\) with probabilities
\[
\frac12,\qquad\frac1{2(1+c)},\qquad\frac c{2(1+c)} .
\]
For a binary failure \(X\), use score \(Z=2X-1\) at \(s\) and \(Z=1-2X\) at \(u,t\). This score has range \([-1,1]\) and mean \(C(Q)/(1+c)\). The signs balance their total probabilities, cancelling the constant term in the score. Declaring the exponential model when the empirical score exceeds \(G_{\min}/[2(1+c)]\) gives each class error at most \(\eta\) by Hoeffding's inequality when
\[
N\ \ge\ \frac{8(1+c)^2}{G_{\min}^2}\log\frac1\eta .
\]

For a finite set of these three allowed holds and fixed \(0<\eta<1/4\), these weak-rate powers are optimal when readout parameters admit a fixed interior floor and gain and \(P_u\) stays uniformly positive. For the lower bound, use a reference rate \(\alpha_{\min}\) and a fixed legal reference readout for which \(Q_M(u)\) stays bounded away from the allowed offset boundaries. Choose the same interior gain for the sharp two-frequency closed construction. Its required weight tends to zero and its fitted offset tends to \(Q_M(u)\), so it is feasible for sufficiently small \(\alpha_{\min}\). All observed means stay in a compact subinterval of \((0,1)\). The three probabilities differ from the reference by \(e_*\) at every hold. The one-trial Bernoulli relative entropy is therefore \(O(e_*^2)\), using the quadratic upper bound by the squared probability difference divided by \(q(1-q)\) at the reference mean \(q\). The chain rule bounds the full relative entropy by \(O(Ne_*^2)\), including for adaptive choices among the same three holds up to a fixed \(N\). Data processing to the final decision gives a lower bound \((1-\eta)\log(1/\eta)-\log2\) under both error requirements. Together these estimates give the orders
\[
\Theta(\alpha_{\min}^{-2}\log(1/\eta))\quad(c<r),\qquad
\Theta(\alpha_{\min}^{-4}\log(1/\eta))\quad(c=r).
\]
The critical lower bound applies to these fixed three holds. Changing the hold geometry can produce a first-order gap. One critical example has \(s=\pi/2\), \(t=\pi-u\) and \(0<u<\pi/2\), so \(c=r=1\).

## Calibration and the large-rate limit

A global exponential has \(P_u=e^{-\alpha u}\). For \(u>0\), the positive three-point contrast of that model tends to zero as \(\alpha\to\infty\), because all permitted positive holds approach the same probability plateau. A finite upper rate bound keeps \(P_u\) uniformly positive. Alternatively a local positive \(P_{\min}\) may follow from an independent calibration at the first hold.

Actual indistinguishability of the saturated models requires a legal common plateau. For example, if \(0<v_{\min}\le1/2\), the reference with \(b_M=0,v_M=v_{\min}\) approaches the static closed mean \(b_C=v_{\min}\), which permits gain \(v_C=v_{\min}\). At every \(y\ge u>0\) their means differ by at most \(v_{\min}e^{-\alpha u}\). Even adaptively sampled outcomes can then be coupled to agree with probability at least \((1-v_{\min}e^{-\alpha u})^N\) over \(N\) trials, ruling out a finite uniform budget for arbitrary large global rates in this overlapping class. If the allowed gains have \(v_{\min}>1/2\), the static closed and saturated exponential plateaus are separated. Indeed, with \(c_0=D(s)/D(t)<1\), the statistic \([Q(s)-c_0Q(t)]/(1-c_0)\) is bounded above by the closed offset \(1-v_{\min}\) by the zero-based loss-ratio inequality, while its exponential limit is at least \(v_{\min}\). The distinct plateau ranges therefore allow high-rate discrimination using this statistic.

For application to the calibrated radiation modes, choose positive holds \(u/(2B),s/(2B),t/(2B)\) at which the same prepared mode has the modeled exponential survival and stable affine readout. Preparation and reservoir transients may precede the first hold. The modeled decay and preparation need to remain consistent with the physical common-carrier Markov conditions. The yes/no observable projects onto the original complete prepared state, or onto an equivalent original system mode in the single-excitation sector. See the [radiation-mode application](survival-probability-minimax.md#radiation-mode-application).

## Replay

Run **`python3 ch39-late-window-survival.py`** from this directory. It checks four hold triples covering the three geometries and both window endpoints, 101 difference frequencies per triple, and 360 arbitrary finite spectra. Eleven feasible two-frequency constructions realize the sharp affine distance, spanning all three geometries in their separating rate regimes. Four rates at the late triple reproduce exact affine overlap. Four weak rates check the linear and quadratic coefficients, and three positive-start triples compare uniform local contrast with global saturation.
