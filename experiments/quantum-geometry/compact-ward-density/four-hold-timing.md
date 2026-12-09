# Timing uncertainty in the four-hold survival test

A common timing shift preserves the late four-hold spectral certificate when its coefficients are tuned at the latest allowed start. Setting-specific timing errors can instead give the closed model a positive contrast. For sufficiently small setting errors, the exact worst closed contrast is attained by a spectrum with equal weight at the two band edges. [Sharp late four-hold certificate](sharp-four-hold.md)

## Common shift and start jitter

Use phase time \(y=2B\tau\), where \(B>0\) is the calibrated half-width of the supported angular-frequency band and \(\tau\) is the physical hold. The closed-model loss is
\[
L(y)=\mathbb E D(\beta y),\qquad
D(t)=1-\cos t,\qquad \beta=|X-X'|,
\]
with independent \(X,X'\) drawn from the same finite probability distribution on \([0,1]\). The observed mean is \(Q(y)=b+vL(y)\) under a fixed affine readout with offset \(b\) and gain \(v\ge0\). The contrast cancels the offset.

Let the four realized phase times be \(u+jd\), \(j=0,1,2,3\), with fixed \(d>0\). Suppose the uncertain start ranges over \([u_-,U]\), where \(u_-\ge\pi/2\) and \(U+3d\le\pi\). At start \(u\) write \(a_0=u+d/2\) and
\[
r(u)=d/a_0,\qquad
J(u)=\frac{\sin(a_0+d)}{\sin a_0},\qquad
q(u)=2D(d)J(u).
\]
For the contrast \(T=\Delta^3-\kappa\Delta^2+\varepsilon\Delta\) with \(\kappa,\varepsilon\ge0\), the earlier endpoint comparison gives nonpositivity on all closed spectra exactly when
\[
\varepsilon\le \kappa r(u),\qquad
\varepsilon+\kappa[1-J(u)]\le q(u).
\]
Necessity can be tested with equal masses at any pair separation \(\beta\in(0,1]\), including the limit \(\beta\downarrow0\). The function \(r(u)\) decreases with \(u\). Also \(J(u)=\cos d+\cot(a_0)\sin d\) decreases. Both constraints are most restrictive at \(U\). Thus the optimal normalized weak-rate slope for the whole common-shift range in this contrast family uses
\[
\kappa=\frac{q(U)}{r(U)+1-J(U)},\qquad \varepsilon=\kappa r(U).
\]
The coefficient vector on the four samples is
\[
a=(-1-\kappa-\varepsilon,\ 3+2\kappa+\varepsilon,\ -3-\kappa,\ 1),\qquad
S=\sum_j |a_j|=8+4\kappa+2\varepsilon .
\]
Its weak-rate slope for a unit local exponential amplitude is \(\varepsilon d/S\). The same upper limit on the normalized slope follows from the allowed start \(U\) alone. At \(d=0.45\) and \(u_-=1.6,U=1.7\), tuning at \(U\) gives \(\varepsilon d/S\approx0.003359357177\). Tuning only at \(u_-\) gives \(0.003973966697\) and violates the closed-spectrum sign at \(U\).

If the actual start varies across trials, the same sign follows by averaging when each setting has the same start marginal supported on \([u_-,U]\), with fixed spectrum and readout. The four settings may be sampled separately. A single common draw per group and a shared start distribution across settings give the same expected contrast. Setting-dependent start marginals require their own bounds.

For the exponential reference, the survival at start \(u\) is \(P(u)>0\), and subsequent survival at time \(y\) is \(P(u)e^{-\alpha(y-u)}\) on that window. The nominal contrast in the observed failure probability is
\[
G(u)=v_M P(u)\,p(p^2+\kappa p+\varepsilon),\qquad p=1-e^{-\alpha d}.
\]
A lower bound on \(v_M P(u)\) throughout the allowed starts and a positive lower bound on \(\alpha\) give a uniform lower bound on \(G(u)\). This carries over to the expected contrast under common start jitter.

## Exact closed bound for small setting-specific errors

Use a calibrated nominal start \(U\), the nominal samples \(y_j=U+jd\), and the sharp coefficients just defined at \(U\). Suppose the realized sample of setting \(j\) lies in an interval \([\ell_j,h_j]\subset[0,\pi]\) containing \(y_j\). The closed probability loss is nondecreasing on \([0,\pi]\), since each summand \(D(\beta y)\) has derivative \(\beta\sin(\beta y)\ge0\). The worst closed contrast therefore uses the upper endpoint \(z_j=h_j\) when \(a_j>0\) and the lower endpoint \(z_j=\ell_j\) when \(a_j<0\). These endpoints are assumed jointly allowed when claiming exact attainment. This covers a rectangular uncertainty set and any setting marginals supported in it, including deterministic realizations.

Write \(c_j=|a_j|\), \(A_j=\min(y_j,z_j)\), \(B_j=\max(y_j,z_j)\), and let
\[
W=\sum_j c_j(B_j-A_j),\qquad
H(\beta)=\sum_j c_j\int_{A_j}^{B_j}\sin(\beta t)\,dt .
\]
Only intervals of positive width matter in \(H\). Suppose their minimum sine is at least \(s>0\), so \(H(1)\ge sW\). Denote the nominal closed kernel by \(F(\beta)=\sum_j a_jD(\beta y_j)\). The kernel at the adverse endpoints is
\[
K(\beta)=F(\beta)+\beta H(\beta),\qquad K(1)=H(1).
\]
Here \(F(1)=0\) by the band-edge constraint at \(U\).

The nominal kernel satisfies the stronger quantitative bound
\[
F(\beta)\le-C\beta^4(1-\beta^2),\qquad
C=\frac{d^5\sin(U+3d/2)}{3\pi^2}.
\]
To see this, use \(a_0=U+d/2\), \(J_\beta=\sin(\beta(a_0+d))/\sin(\beta a_0)\), and \(p_\beta=2\sin(\beta d/2)\sin(\beta a_0)\). The Wronskian comparison implies that \([(1+r)/J_\beta-1]/\beta^2\) is nondecreasing. At the sharp coefficients \(\varepsilon=\kappa r\), \(\kappa[(1+r)/J_1-1]=2D(d)\). Substituting the two expressions into the nominal contrast gives
\[
-F(\beta)\ge 2p_\beta J_\beta[D(\beta d)-\beta^2 D(d)].
\]
Since \(D(z)=z^2\int_0^1(1-t)\cos(zt)\,dt\), and \(\sin z\ge 2z/\pi\) on \([0,\pi/2]\), the last bracket obeys
\[
\begin{aligned}
D(\beta d)-\beta^2D(d)
&=\beta^2d^2\int_0^1(1-t)
  \int_{\beta dt}^{dt}\sin z\,dz\,dt\\
&\ge \frac{\beta^2(1-\beta^2)d^4}{12\pi}.
\end{aligned}
\]
The integral estimate uses \(d\le\pi/3\). Also \(\sin(\beta d/2)\ge\beta d/\pi\) and \(\sin(\beta(U+3d/2))\ge\beta\sin(U+3d/2)\) by concavity of sine. Multiplication gives the stated \(C\), with \(\beta=0\) handled by \(F(0)=0\). [Wronskian comparison in the sharp certificate](sharp-four-hold.md#reduction-to-the-two-frequency-endpoints)

Assume the calibrated weighted width satisfies
\[
\pi W\le C(s/\pi)^3.
\]
Then \(K(\beta)\le \beta K(1)\) for the entire band. For \(0\le\beta\le s/\pi\), the estimate \(\sin(\beta t)\le\beta t\) gives \(H(\beta)\le\beta\pi W\le H(1)\). For \(s/\pi\le\beta\le1\), the sine Lipschitz bound gives \(H(\beta)-H(1)\le\pi W(1-\beta)\). Since \(C\beta^3(1+\beta)\ge \pi W\), the term \(\beta[H(\beta)-H(1)]\) is at most \(C\beta^4(1-\beta^2)\), which is absorbed by the nominal penalty.

For any \(x,z\in[0,1]\), \(|x-z|\le x+z-2xz\). Hence independence gives
\[
\mathbb E|X-X'|\le 2m(1-m)\le 1/2,\qquad m=\mathbb E X.
\]
With \(G_{\max}\) the largest allowed closed gain, the exact worst physical closed contrast is therefore \(G_{\max}K(1)/2\) if that gain and the adverse endpoints are attainable. Equal masses at \(X=0,1\) produce \(\beta=1\) half the time and \(\beta=0\) otherwise, attaining the bound. With only a gain upper bound and a rectangular superset of timings, the same expression is an upper bound. Averaging over timing marginals supported in each setting interval preserves it.

Outside the small-width condition, \(\beta H(\beta)\le\beta W\) and \(F(\beta)\le0\) still give the conservative bound \(G_{\max}W/2\). A distinct two-frequency pair can give a larger contrast than equal band-edge masses. For instance, with \(U=1.7,d=0.45\), delaying only the last hold from \(3.05\) to \(\pi\) gives a unit-gain contrast of \(0.0222893009\) for equal weights with separation \(0.6\), compared with \(0.00209583773\) at separation one.

## Single-setting advance and statistical test

Advancing just the first hold by a fixed \(\delta>0\) already invalidates the nominal zero threshold for the closed model. For the equal band-edge spectrum, the unit-gain contrast is
\[
\frac{1+\kappa+\varepsilon}{2}\,[D(U)-D(U-\delta)]>0 .
\]
For a one-sided interval allowing any advance up to \(\delta\), advancing by \(\delta\) is the adverse closed setting. The exponential contrast increases when its first hold is advanced, provided the exponential model is valid on the interval. Its unshifted reference lower bound therefore remains valid for this particular uncertainty.

For a general uncertainty rectangle, the exponential failure mean increases with time, so opposite endpoints give its minimum contrast for fixed reference parameters. If using a Lipschitz bound instead, suppose the model is valid over the whole timing range and \(Q_M'\le L_M\) there. With
\[
W_{\rm all}=\sum_j|a_j|\max(y_j-\ell_j,h_j-y_j),
\]
the reference contrast decreases by at most \(L_M W_{\rm all}\). In the local exponential model beginning at the earliest permitted phase time \(y_{\min}\), one may use \(L_M=v_M P(y_{\min})\alpha\). Other rate ranges require a bound on this product. The width \(W\) for the closed bound measures only the adverse displacement and can be smaller than \(W_{\rm all}\).

Let \(G_C\) be the applicable closed upper bound and \(G_M\) a calibrated reference lower bound. If \(G_M>G_C\), sample setting \(j\) with probability \(|a_j|/S\), observe a binary failure \(X\in\{0,1\}\), and record \(Z=\operatorname{sgn}(a_j)(2X-1)\). The mean score is \(2T(Q)/S\) for the observed setting means. Thresholding the empirical score at \((G_M+G_C)/S\) gives each class error at most \(\eta\) with
\[
N\ge \frac{2S^2}{(G_M-G_C)^2}\log\frac1\eta
\]
independent trials by Hoeffding's inequality. Fixed setting means can arise from a common shift marginal or from setting-specific jitter inside the allowed intervals. This bound assumes independent score trials. Calibrated offsets and the underlying spectral or exponential model are fixed across settings.

At \(U=1.7,d=0.45\), choose a one-sided first advance up to \(10^{-6}\) phase units, \(G_{\max}=0.4\), and the reference with \(v_M P(U)=0.3\), \(\alpha=10^{-4}\). The weighted width is \(1.36765140\times10^{-6}\) versus the certified radius \(4.32811816\times10^{-6}\). The exact closed maximum is \(2.71250371\times10^{-7}\), and the reference minimum is \(9.40573474\times10^{-7}\). The bound gives about \(1.434\times10^{15}\) sufficient trials at per-class error \(0.025\). These are model probabilities and a sufficient count from the stated test.

## Replay

Run **`python3 ch39-four-hold-timing.py`** from this directory. It checks 2,222 start-frequency pairs and 202 common-jitter averages. For a one-sided advance and an asymmetric uncertainty rectangle, it checks the quantitative kernel and 120 finite spectra per timing case at sampled settings. It verifies analytic attainment by the band-edge spectrum, the reference margins, and the failed band-edge envelope under a larger one-setting delay.
