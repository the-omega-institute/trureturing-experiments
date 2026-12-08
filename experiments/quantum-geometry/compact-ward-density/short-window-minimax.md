# Exact finite-band approximation on a short time window

The [two-hold finite-band bound](survival-bandwidth.md) gives the minimum complex survival-amplitude error at two specified holds. For an entire initial time window of length at most half a period at the bandwidth, a similar edge spectrum minimizes the error exactly. The two holds which certify the optimum can vary with the decay rate and window.

## Short-window minimax law

Let \(B>0\) bound the angular-frequency detunings relative to a calibrated excitation phase, and let \(a>0\) be the desired amplitude decay rate. With dimensionless time \(x=Bt\), rate \(\alpha=a/B\) and horizon \(h=BT\), consider
\[
F(x)=\sum_j w_j e^{-iv_jx},\qquad
w_j\ge0,\quad \sum_jw_j=1,\quad |v_j|\le1,
\qquad A(x)=1-e^{-\alpha x},\quad D(x)=1-\cos x.
\]
The sum is finite. The desired amplitude on \(0\le x\le h\) is \(1-A(x)\).

For every \(\alpha>0\) and \(0<h\le\pi\), there is an exact formula
\[
\boxed{
\begin{aligned}
e_*&=\min_F\sup_{0\le x\le h}|F(x)-e^{-\alpha x}|\\
&=\min_{0\le p\le1}\max_{0\le x\le h}|A(x)-pD(x)|\\
&=\max\left\{
  \max_{0\le x\le h}[A(x)-D(x)],
  \sup_{0<s<t\le h}
  \frac{A(s)D(t)-A(t)D(s)}{D(s)+D(t)}
  \right\}.
\end{aligned}}
\]
The minimizing spectrum has frequencies \((-1,0,1)\) and weights \((p_*/2,1-p_*,p_*/2)\). Define \(E_p(x)=A(x)-pD(x)\) and its maximum and negative minimum
\[
P(p)=\max_{0\le x\le h} E_p(x),\qquad
N(p)=\max_{0\le x\le h}[-E_p(x)].
\]
Then
\[
p_*=\begin{cases}
1 & P(1)\ge N(1),\\
\text{the unique }p\in(0,1)\text{ with }P(p)=N(p)& P(1)<N(1).
\end{cases}
\]
These scalar extrema are computable from the endpoints and at most two interior stationary points. In the balanced case a pair of ordered times achieving \(E_{p_*}(s)=e_*\), \(E_{p_*}(t)=-e_*\) certifies the entire continuum minimax value. In the saturated case a single positive maximum suffices.

## Monotonicity for arbitrary finite spectra

Write the real-part loss as \(L(x)=1-\operatorname{Re} F(x)\). On \(0<x\le\pi\) it satisfies \(0\le L(x)\le D(x)\) and
\[
\frac{L(x)}{D(x)}
=\sum_j w_j\left[\frac{\sin(|v_j|x/2)}{\sin(x/2)}\right]^2
\quad\text{is nondecreasing in }x.
\]
The pointwise bound follows from cosine monotonicity on \([0,\pi]\). For the ratio, let \(z=x/2\), \(k=|v_j|\in[0,1]\). For \(0<k\le1\) the logarithmic derivative of \(\sin(kz)/\sin z\) is
\[
k\cot(kz)-\cot z
=\frac{(kz)\cot(kz)-z\cot z}{z}\ge0 .
\]
Indeed the derivative of \(z\cot z\) equals \((\sin z\cos z-z)/\sin^2z<0\) for \(0<z\le\pi/2\), using \(\sin(2z)<2z\). The \(k=0\) ratio is identically zero. Squaring the nonnegative ratios and averaging with the nonnegative weights preserves monotonicity.

If a candidate spectrum has complex error at most \(e\) on the window, its real-part errors satisfy \(|A(x)-L(x)|\le e\). The cap \(L(x)\le D(x)\) implies \(e\ge A(x)-D(x)\) at each \(x\). For \(0<s<t\le h\),
\[
\frac{A(s)-e}{D(s)}\le\frac{L(s)}{D(s)}
\le\frac{L(t)}{D(t)}\le\frac{A(t)+e}{D(t)} .
\]
Multiplying by the positive denominators gives the ordered-pair lower bound
\[
e\ge\frac{A(s)D(t)-A(t)D(s)}{D(s)+D(t)} .
\]
This derives the two variational lower bounds for every finite spectrum, including asymmetric ones.

## Exact attainment for every rate and short horizon

The real symmetric edge spectrum has loss \(pD(x)\), so its complex error is \(|E_p(x)|\). The functions \(P,N\) are continuous in \(p\), as follows from the uniform change \(|E_p(x)-E_q(x)|\le 2|p-q|\). Also \(P>0\) on \([0,1]\), since \(E_p(0)=0\) and \(E_p'(0)=\alpha>0\). Its positive maximum occurs at some \(x>0\), where \(D(x)>0\). For \(p<q\) evaluating \(E_p\) at a maximum of \(E_q\) proves \(P(p)>P(q)\). The function \(N\ge0\) is nondecreasing. It is strictly increasing once positive, by evaluating \(-E_q\) at a negative minimum of \(E_p\).

When \(P(1)\ge N(1)\) the choice \(p_*=1\) has error \(P(1)=\max(A-D)\). The cap part of the universal lower bound therefore gives exact attainment. Otherwise \(P(0)>N(0)=0\), so \(P-N\) has a unique root in \((0,1)\). At that root \(P=N>0\). For exact attainment by an ordered-pair certificate it remains to prove the required ordering of its extrema.

Set \(p_0=A(h)/D(h)\), which is positive. For each \(x\in[0,h]\) the concavity of \(A\), with \(A(0)=0\), gives
\[
A(x)+A(h-x)\ge A(h),
\]
with strict inequality for \(0<x<h\). The cosine addition identity gives
\[
D(x)+D(h-x)=2-2\cos(h/2)\cos(x-h/2)\le D(h).
\]
Here \(\cos(h/2)\ge0\) and \(\cos(x-h/2)\ge\cos(h/2)\) use \(h\le\pi\). If \(0\le p\le p_0\), combining these bounds yields \(E_p(x)+E_p(h-x)\ge0\), strictly in the interior. Also \(E_p(h)\ge0\). When \(N(p)>0\) its attaining time must be interior, and the positive error at the reflected time is strictly larger than \(N(p)\). When \(N(p)=0\) the positivity of \(P(p)\) gives the same conclusion \(P(p)>N(p)\). Hence the balanced solution satisfies \(p_*>p_0\) and \(E_{p_*}(h)<0\).

For \(p>0\), the derivative
\[
E_p'(x)=\alpha e^{-\alpha x}-p\sin x
=e^{-\alpha x}[\alpha-p e^{\alpha x}\sin x]
\]
has at most two roots on \((0,h]\). The function \(e^{\alpha x}\sin x\) strictly increases up to \(\pi/2+\arctan\alpha\) and then strictly decreases on \([0,\pi]\), as its derivative has the sign of \(\alpha\sin x+\cos x\). Since \(E_{p_*}'(0)>0\) and \(E_{p_*}(h)<0\), the derivative must be negative somewhere after zero. Thus there is a first interior root \(s\) marking an initial positive maximum. After that time the error decreases until either the endpoint or a second root \(t>s\). In the latter case the error increases from \(t\) to the endpoint. Since the endpoint error is already negative, \(s\) is a global positive maximum and the subsequent minimum occurs at \(t\) or at the endpoint. In each case we have \(0<s<t\le h\) and
\[
A(s)-p_*D(s)=e_*,\qquad
A(t)-p_*D(t)=-e_*,
\]
where \(e_*=P(p_*)=N(p_*)\). Inserting these values into the universal ordered-pair lower bound gives exactly \(e_*\). This proves the minimax formula, the scalar optimizer rule and the certificate in both branches.

## Exact weak-rate coefficient at the half-period horizon

For \(h=\pi\), the target loss has the uniform estimate
\[
|A(x)-\alpha x|\le\frac{\pi^2\alpha^2}{2}.
\]
Consider first the linear loss \(\alpha x\). The edge weight \(p_{\rm lin}=\alpha\pi/2\) lies in \([0,1]\) for small positive \(\alpha\). The signed normalized error
\[
f(x)=x-\frac{\pi}{2}(1-\cos x)
\]
obeys \(f(\pi-x)=-f(x)\), with both endpoint values zero. Its derivative is \(1-(\pi/2)\sin x\) and the stationary points are
\[
s_0=\arcsin(2/\pi)=0.690107091375\ldots,\qquad
t_0=\pi-s_0=2.451485562215\ldots .
\]
The positive maximum at \(s_0\) and negative minimum at \(t_0\) have opposite equal magnitudes. The ordered-pair certificate, which was derived using only the loss cap and ratio monotonicity, applies also to the linear loss at these times. Its exact optimum is \(\alpha C\), where
\[
C=\arcsin(2/\pi)-\frac{\pi}{2}\left(1-\sqrt{1-4/\pi^2}\right)
=0.330674087564\ldots .
\]
Uniform approximation errors for two targets differ by at most their uniform distance, using the triangle inequality and taking the infimum over spectra. Therefore
\[
|e_*(\alpha,\pi)-\alpha C|\le\frac{\pi^2\alpha^2}{2}.
\]
The same two stationary times give \(p_*(\alpha,\pi)=\alpha\pi/2+O(\alpha^2)\). To see this, write \(p_*=p_{\rm lin}+\Delta p\) and evaluate the true errors at the two linear stationary times. With \(\epsilon=\pi^2\alpha^2/2\), both errors are at most \(\alpha C+\epsilon\) in magnitude. At \(s_0\) this requires \(-\Delta p D(s_0)\le2\epsilon\), and at \(t_0\) it requires \(\Delta p D(t_0)\le2\epsilon\).

Because \(E_{p_*}/\alpha\) converges uniformly to \(f\), whose maximum and minimum are unique, the corresponding extremal times converge to \(s_0,t_0\). The limiting optimal hold ratio is \(s_0/t_0=0.281505672320\ldots\), for the optimization over arbitrary pairs of times within this window. The coefficient \(C\) is larger than the previous optimal half-time coefficient \(0.265531280845\ldots\) by about 24.5 percent.

## A full-period counterexample

The restriction \(h\le\pi\) guarantees the ratio monotonicity and the reflected-time inequality needed above. For \(h=2\pi\) all edge mixtures return to amplitude one at the last hold. Their best uniform error is therefore \(A(2\pi)\), attained by the constant amplitude one.

A different three-slot spectrum uses frequencies \((-1/2,0,1/2)\) and weights \((p/2,1-p,p/2)\) with \(p=A(2\pi)/4\). Its loss is \(p(1-\cos(x/2))\). For \(0\le x\le\pi\) the positive error is at most \(A(\pi)\), and for \(\pi\le x\le2\pi\) it is at most \(A(2\pi)-p\) because the defect is at least one. Negative errors have magnitude at most \(2p\) throughout. Each term in
\[
\max\{A(\pi),A(2\pi)-p,2p\}
\]
is strictly below \(A(2\pi)\) for every \(\alpha>0\). Thus the edge-family extremizer fails at this longer horizon.

## Radiation interpretation

In the calibrated collective radiation model, a prepared right eigenmode has phase-corrected amplitude \(e^{-at}\) with \(a=\Gamma_0g/2\), where \(\Gamma_0\) is the isolated population linewidth and \(g\) the modal rate. The preceding [finite-band radiation replay](survival-bandwidth.md#radiation-mode-application-and-phase-readout) uses \(g_o\sim(22/21)y^2\) and \(g_d\sim(20/1323)y^4\). Substituting these modal rates into the minimax law on the full half-period horizon \(T=\pi/B\) gives the sharper asymptotic coefficients
\[
\begin{aligned}
e_{*,o}&\sim C\frac{\Gamma_0}{B}\frac{11}{21}y^2=0.173210236343\ldots\,\frac{\Gamma_0}{B}y^2,\\
e_{*,d}&\sim C\frac{\Gamma_0}{B}\frac{10}{1323}y^4=0.002499426210\ldots\,\frac{\Gamma_0}{B}y^4
\end{aligned}
\]
for the odd and tuned dark modes at fixed \(\Gamma_0/B\), small wavelength-normalized spacing \(y\), and within the physical scope in the [retarded exchange model](collective-graviton-exchange.md#numerical-replay-and-model-range). A spectrum with frequencies \((-B,0,B)\) in the calibrated rotating frame saturates the mathematical bound for the specified scalar target.

For a radiation experiment, \(B\) must bound the actual supported detuning from the mode reference frequency. The certificate hold or holds can be selected using the measured rate and bandwidth. Comparing complex amplitude quadratures requires the coherent preparation and phase calibration described in the [two-hold experiment](survival-bandwidth.md#radiation-mode-application-and-phase-readout). Each certificate hold must lie in a validated regime of the Markov approximation to use the certificate lower bound as a physical discrepancy from the exponential model. The full-window approximation is a mathematically specified target from the prepared state, including times near zero. Reservoir memory or preparation transients can invalidate a physical exponential reference over that part of the window.

## Replay

Run **`python3 ch39-short-window-minimax.py`** from this directory. The program bisects the scalar balance equation and calculates the real extrema using derivative roots and endpoints for 56 windows, including 30 balanced and 26 saturated cases. It independently evaluates the variational lower bound on a grid augmented with the extrema and compares it with the complex error of the symmetric edge spectrum. It checks 2,688 arbitrary finite spectra for monotonic normalized losses and the certified minimum at the candidate witness times. Five weak rates at \(h=\pi\) verify the uniform remainder bound and convergence of the weight coefficient. Four full-period cases replay the explicit interior-spectrum counterexample. The analytic proof establishes the continuum result.
