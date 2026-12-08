# Four-hold survival certificate with a linear weak-rate gap

Four equally spaced holds distinguish a local exponential survival law from every finite spectrum of calibrated bandwidth, with an unknown constant affine readout. The certificate applies to any fixed positive-width window within the short phase range. It extends the adjacent-increment comparison from the previous three-hold experiment. [Three-hold survival certificate](late-window-survival.md)

## Setup and coefficients

Let \(y=2B\tau\), where \(\tau\) is physical hold time and \(B>0\) bounds half the diameter of the supported excitation frequencies. Consider four equally spaced normalized times
\[
y_j=u+jd,\quad j=0,1,2,3,\qquad 0\le u,\quad 0<d,\quad u+3d\le\pi .
\]
Write \(\Delta_d f(y)=f(y+d)-f(y)\), with repeated differences \(\Delta_d^2,\Delta_d^3\). Set
\[
\begin{gathered}
M=u+3d/2,\qquad m=2\sin(d/8)\min\{\sin(M/4),\sin M\},\\
\kappa=m/2,\qquad C=\frac{\pi(u+d/2)}{2d},\qquad
\varepsilon=\frac{\kappa}{4C}.
\end{gathered}
\]
Since \(0<M<\pi\) and \(d\le\pi/3\), both \(\kappa\) and \(\varepsilon\) are positive. The contrast is
\[
T(f)=\Delta_d^3 f(u)-\kappa\Delta_d^2 f(u)+\varepsilon\Delta_d f(u).
\]
Its coefficients on \((y_0,y_1,y_2,y_3)\) are
\[
a=(-1-\kappa-\varepsilon,\ 3+2\kappa+\varepsilon,\ -3-\kappa,\ 1).
\]
Their sum is zero and their absolute sum is \(S=8+4\kappa+2\varepsilon\).

## Sign for finite spectra

The closed-model probability loss can be written as a sum of pair-frequency defects,
\[
L(y)=1-\left|\sum_i w_i e^{-iv_i y/2}\right|^2
=\sum_{i,j}w_iw_j[1-\cos(\beta_{ij}y)],
\quad
\beta_{ij}=|v_i-v_j|/2 .
\]
Here \(w_i\ge0\), \(\sum_iw_i=1\), and \(|v_i|\le1\), so \(\beta_{ij}\in[0,1]\). It suffices to show \(T(1-\cos(\beta y))\le0\) throughout this frequency interval.

At \(\beta=0\) the defect vanishes. For \(0<\beta\le1\) let \(z=\beta d/2\), so \(0<z\le\pi/6\). Successive application of the trigonometric addition formulas gives the three differences of \(D_\beta(y)=1-\cos(\beta y)\) at \(u\):
\[
\begin{aligned}
\Delta_d D_\beta(u)&=2\sin z\,\sin(\beta(u+d/2)),\\
\Delta_d^2 D_\beta(u)&=4\sin^2 z\,\cos(\beta(u+d)),\\
\Delta_d^3 D_\beta(u)&=-8\sin^3 z\,\sin(\beta M).
\end{aligned}
\]
Dividing the contrast by the positive factor \(4\sin^2 z\) gives
\[
-2\sin z\,\sin(\beta M)-\kappa\cos(\beta(u+d))
+\varepsilon\frac{\sin(\beta(u+d/2))}{2\sin z}.
\]
The ratio in the last term is at most \(C\). Indeed \(\sin x\le x\) for \(x\ge0\), and the chord bound \(\sin z\ge 2z/\pi\) applies on \(0\le z\le\pi/2\). Thus the final term is at most \(\varepsilon C=\kappa/4\).

For \(0<\beta\le1/4\), the first term is nonpositive and \(\cos(\beta(u+d))\ge1/2\), since \(0\le\beta(u+d)\le\pi/4\). The bracket is at most \(-\kappa/4\). For \(1/4\le\beta\le1\), we have \(\sin z\ge\sin(d/8)\). Concavity of sine on \([0,\pi]\) gives \(\sin(\beta M)\ge\min\{\sin(M/4),\sin M\}\). The first term is at most \(-m=-2\kappa\), and the second is at most \(\kappa\). The bracket is at most \(-3\kappa/4\). The two estimates apply at the shared boundary. Summing the nonpositive component contrasts with weights \(w_iw_j\) proves \(T(L)\le0\). The constant loss of a static spectrum gives equality.

## Exponential contrast and calibration

Suppose the reference survival probability on the observed window is \(P_u e^{-\alpha(y-u)}\), where \(\alpha=a_{\rm amp}/B>0\) and \(a_{\rm amp}\) is the amplitude decay rate. The loss is \(A(y)=1-P_u e^{-\alpha(y-u)}\). With \(p=1-e^{-\alpha d}\in(0,1)\), its successive differences at \(u\) are \(P_u p,-P_u p^2,P_u p^3\). Let \(Q_M=b_M+v_M A\) and \(Q_C=b_C+v_C L\) denote the observed Bernoulli failure means, where \(b\ge0\), \(v\ge v_{\min}>0\) and \(b+v\le1\) hold for each model. The offset and gain are constant across all four holds for each model. The contrast cancels the offsets and obeys
\[
T(Q_C)\le0,\qquad
G=T(Q_M)=v_M P_u p(p^2+\kappa p+\varepsilon)>0.
\]
The positive polynomial is strictly increasing in \(p\), which increases with \(\alpha\). Calibration bounds \(P_u\ge P_{\min}>0\) and \(\alpha\ge\alpha_{\min}>0\) therefore give
\[
G_{\min}=v_{\min}P_{\min}p_{\min}(p_{\min}^2+\kappa p_{\min}+\varepsilon),\qquad
p_{\min}=1-e^{-\alpha_{\min}d}.
\]
For fixed \(u,d\) its weak-rate leading term is \(v_{\min}P_{\min}\varepsilon d\,\alpha_{\min}\). This coefficient is positive even when the entire window lies after \(\pi/2\). It depends on the window and can become small in narrow windows or when a window approaches the upper phase boundary. For a global exponential \(P_u=e^{-\alpha u}\), a finite upper rate bound gives \(P_{\min}=e^{-\alpha_{\max}u}\). A separately calibrated lower bound on the remaining survival permits arbitrarily large local rates. The two cases share the same certificate.

All four holds must lie in the validated local Markov window for the prepared mode and read out its return probability. This can be implemented by projection onto the complete prepared state or an equivalent original mode in the single-excitation sector. The width calibration involves the spectral support, and common frequency shifts leave the probability unchanged. A fixed affine error is canceled in the offset and retained as a positive gain. Hold-dependent systematic errors in the means bounded by \(e_j\) can shift the contrast by at most \(E_{\rm sys}=\sum_j |a_j|e_j\) per model. A positive statistical separation remains if \(G_{\min}>2E_{\rm sys}\).

## A fourth hold after an exact three-hold fit

Take \(u=1.7\) and \(d=0.45\), giving the times \(1.7,2.15,2.60,3.05\). At the first three times the adjacent increments of \(D(y)=1-\cos y\) have ratio \(c>1\), whereas the elapsed-time ratio is \(r=1\). A weak exponential has adjacent loss ratio just above one and below \(c\). The previous three-hold construction chooses an interior frequency \(\beta\) so that \(D(\beta y)\) has exactly that increment ratio. Scaling its loss with a two-frequency weight and adjusting the affine offset matches all three observed means. The construction is feasible at sufficiently weak rates when the observed mean at \(u\) lies in the interior of the allowed closed offset range. [Three-hold exact overlap](late-window-survival.md#sharp-distance-and-exact-overlap-at-the-three-holds)

If the fit is exact at the first three holds, the difference \(T(Q_M)-T(Q_C)\) equals \(Q_M(y_3)-Q_C(y_3)\) because the fourth contrast coefficient is one. The sign bounds give \(Q_M(y_3)-Q_C(y_3)\ge G\). More generally, the maximum absolute difference of the means at the four holds is at least \(G/S\), by the definition of \(S\) and the contrast gap. The replay gives three physical fits with \(P_u=0.8\), \(b_M=0.1\) and \(v_M=v_C=0.6\). At \(\alpha=0.01\) the fourth residual is about \(2.34\times 10^{-4}\) and the guaranteed gap there is \(2.87\times10^{-6}\).

## Number of independent measurements

Use fresh independent preparations. At each trial choose hold \(y_j\) with probability \(|a_j|/S\). Given a binary failure \(X\) at that hold, record \(Z=\operatorname{sgn}(a_j)(2X-1)\in\{-1,1\}\). Because the coefficients sum to zero, \(\mathbb E Z=2T(Q)/S\). Declare the reference model if the empirical mean exceeds \(G_{\min}/S\). The closed expectation is at most zero and the reference expectation at least \(2G_{\min}/S\). Hoeffding's inequality makes each class error at most \(\eta\) for
\[
N\ge \frac{2S^2}{G_{\min}^2}\log\frac1\eta .
\]
With the stated systematic errors the same threshold works with \(G_{\min}-2E_{\rm sys}\) in place of \(G_{\min}\) in the trial bound.

For a fixed window and fixed calibration constants, the sufficient trial count is \(O(\alpha_{\min}^{-2}\log(1/\eta))\). To obtain a matching lower bound for noisy affine readout, suppose the nuisance parameters permit a common interior weak-rate baseline. For example choose \(P_u=1\) if available in the reference class and use the same allowed interior offset \(b\in(0,1)\) and gain \(v>0\) for both models. The static closed loss is identically zero. For a general permitted \(P_u\), a static closed offset \(b_C=b_M+v_M(1-P_u)\) works whenever it lies in \((0,1)\) and admits a legal closed gain. For the reference at rate \(\alpha_{\min}\), the two Bernoulli means differ by at most \(3d\,v_M P_u\alpha_{\min}\) at every hold in the entire window \([u,u+3d]\). The per-trial relative entropy from reference to static closed is at most
\[
\frac{(3d\,v_M P_u\alpha_{\min})^2}{b_C(1-b_C)} .
\]
The conditional relative-entropy chain rule gives this bound times the trial cap \(N\), including adaptive sampling at any times in the window. Data processing to the final accept/reject decision lower bounds that divergence by \((1-\eta)\log(1/\eta)-\log 2\) when both error probabilities are at most \(0<\eta<1/4\). Thus the lower bound has the same order \(\Omega(\alpha_{\min}^{-2}\log(1/\eta))\) under the common interior baseline assumption. This bound uses the persistent readout noise of that baseline.

## Replay

Run **`python3 ch39-four-hold-survival.py`** from this directory. It checks the normalized factored formula at 2,430 positive frequencies across six windows, including extreme small frequencies, the \(\beta=1/4\) boundary and narrow windows near both endpoints. It cross-checks the direct four-point sum and the stable pair-frequency sum for 360 finite spectra. It verifies positive monotone exponential gaps and the linear weak-rate coefficient, reconstructs three exact three-hold fits with separated fourth values, and computes two finite binomial tail probabilities for the randomized score at the stated sample count.
