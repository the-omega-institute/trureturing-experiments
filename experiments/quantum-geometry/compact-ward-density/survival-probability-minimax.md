# Survival-probability minimax and independent measurement cost

A survival-probability measurement on the original excitation does not require a coherent vacuum reference. This experiment derives the exact finite-band minimax discrepancy for this observable and bounds the number of independent trials needed to distinguish a calibrated exponential probability law from any finite spectrum. It uses the ordered-loss certificate of the [short-window amplitude replay](short-window-minimax.md).

## Probability loss from a finite excitation spectrum

Let \(a>0\) be the Markov amplitude decay rate. If \(\omega_i\) are the supported excitation frequencies, a common shift of all \(\omega_i\) multiplies the amplitude by a common phase and leaves its squared modulus unchanged. Choose \(B>0\) at least half the diameter of the supported spectrum and center it at the midpoint of the extreme supported frequencies. The support width requires calibration, while phase-independent probability measurements dispense with a calibrated carrier phase. Use \(y=2Bt\), \(\alpha=a/B\), and a horizon \(h=2BT\) with \(0<h\le\pi\). The finite closed model has survival amplitude and probability
\[
F(y)=\sum_i w_i e^{-iv_i y/2},\qquad
P(y)=|F(y)|^2,\qquad
w_i\ge0,\quad \sum_iw_i=1,\quad |v_i|\le1.
\]
The reference probability is \(e^{-2at}=e^{-\alpha y}\). Write
\[
A(y)=1-e^{-\alpha y},\qquad D(y)=1-\cos y,\qquad L(y)=1-P(y).
\]
Multiplying \(F\) by its complex conjugate gives
\[
L(y)=\sum_{i,j}w_iw_j
       \left[1-\cos\left(\frac{v_i-v_j}{2}y\right)\right].
\]
The imaginary terms cancel upon interchanging \(i,j\). This difference-frequency spectrum has nonnegative weights summing to one, and its normalized frequencies lie in \([-1,1]\). The previous ordered-loss argument applies, so \(L(y)/D(y)\) is nondecreasing on \(0<y\le\pi\).

The product structure of the weights also strengthens the cap. On the specified window, each cosine \(\cos(v_i y/2)\) is at least \(\cos(y/2)\ge0\). Thus \(\operatorname{Re} F(y)\ge\cos(y/2)\ge0\), and
\[
0\le L(y)\le 1-\cos^2(y/2)=\frac{D(y)}2 .
\]
Every constant fraction of this cap is attained by a physical two-frequency spectrum. Use \(v_1=-1,v_2=1\), with weights \(q,1-q\). Then
\[
P(y)=q^2+(1-q)^2+2q(1-q)\cos y,\qquad
L(y)=kD(y),\quad k=2q(1-q).
\]
For each \(0\le k\le1/2\) choose \(q=(1-\sqrt{1-2k})/2\). This determines a normalized excitation with components \(\sqrt q,\sqrt{1-q}\) in a two-dimensional diagonal Hamiltonian.

## Exact probability minimax

For every \(\alpha>0\) and \(0<h\le\pi\), the minimum over all such finite spectra is
\[
\boxed{
\begin{aligned}
e&=\min_F\sup_{0\le y\le h}\big||F(y)|^2-e^{-\alpha y}\big|\\
&=\min_{0\le k\le1/2}\max_{0\le y\le h}|A(y)-kD(y)|\\
&=\max\left\{
  \max_{0\le y\le h}\left[A(y)-\frac{D(y)}2\right],
  \sup_{0<s<t\le h}
  \frac{A(s)D(t)-A(t)D(s)}{D(s)+D(t)}
  \right\}.
\end{aligned}}
\]
The first variational lower bound follows from the stronger cap. The second follows from the ordered ratio \(L(s)/D(s)\le L(t)/D(t)\). In particular, if \(|A-L|\le e'\) at both times, then
\[
\frac{A(s)-e'}{D(s)}
\le \frac{L(s)}{D(s)}
\le\frac{L(t)}{D(t)}
\le\frac{A(t)+e'}{D(t)}.
\]
The scalar problem attains both branches of the certificate as follows. Let \(E_k(y)=A(y)-kD(y)\), \(U(k)=\max_{[0,h]} E_k\), and \(V(k)=\max_{[0,h]}(-E_k)\). The proof of continuity, strict decrease of \(U>0\), and nondecrease of \(V\) in the [short-window minimax law](short-window-minimax.md#exact-attainment-for-every-rate-and-short-horizon) applies to \(0\le k\le1/2\). If \(U(1/2)\ge V(1/2)\), then \(k_*=1/2\) and the cap certificate is attained at a positive maximum. Otherwise the unique balance root \(U(k_*)=V(k_*)\) lies in \((0,1/2)\).

For a balanced root, if \(k\le A(h)/D(h)\), the reflected-time inequality \(E_k(y)+E_k(h-y)>0\) for \(0<y<h\) and the nonnegative endpoint error imply \(U(k)>V(k)\). This uses strict concavity of \(A\) and \(D(y)+D(h-y)\le D(h)\) for \(h\le\pi\). Hence the balanced root has \(E_{k_*}(h)<0\). Its derivative is \(\alpha e^{-\alpha y}-k_*\sin y\), with at most two roots because \(e^{\alpha y}\sin y\) increases and then decreases on \([0,\pi]\). It starts positive at zero. The positive maximum therefore occurs at a time \(s\) before the negative minimum at a time \(t\le h\). At these times \(A(s)-k_*D(s)=e\) and \(A(t)-k_*D(t)=-e\). The ordered-pair lower bound equals the candidate's full-window maximum. The actual two-frequency probabilities constructed above attain that candidate.

At \(h=\pi\) and weak rate \(\alpha\to0\), the linear-target optimizer \(k_{\rm lin}=\pi\alpha/2\) is feasible once \(\alpha\le1/\pi\). The same stationary points \(s_0=\arcsin(2/\pi)\) and \(t_0=\pi-s_0\) and uniform Taylor remainder as in the amplitude proof give
\[
e=C\alpha+O(\alpha^2),\quad
|e-C\alpha|\le\pi^2\alpha^2/2,\quad
C=\arcsin(2/\pi)-\frac{\pi}{2}\left(1-\sqrt{1-4/\pi^2}\right)
=0.330674087564\ldots .
\]
Here \(h=\pi\) means the physical probability horizon \(T=\pi/(2B)\). The limiting two certificate holds are \(s_0/(2B)\) and \(t_0/(2B)\).

## Independent Bernoulli measurement complexity

Assume repeated independent preparations of the same initial mode, and a measurement of whether that original mode survives after a chosen hold \(y\in[0,h]\). Record a loss as one and a survival as zero. Under the exponential reference the record at time \(y\) is Bernoulli with mean \(A(y)\). The alternative class has means \(L(y)\) for finite spectra under the same calibrated bandwidth. The true spectrum in the alternative is fixed across trials. The rate \(\alpha\), the bandwidth and the loss observable are known. Set a desired bound \(0<\eta<1/4\) on each of the two error probabilities of a test which accepts or rejects the exponential reference.

The exact minimax certificate supplies at most two times at which every alternative differs from the reference by at least \(e>0\) at one of them. Take \(n\) independent Bernoulli measurements at each of these times. Reject the reference if any sample loss mean differs from \(A(y)\) by more than \(e/2\). Write \(M=A(h)\). A sufficient per-time sample number is
\[
n=\left\lceil
   \frac{8(M+7e/6)}{e^2}\log\frac4\eta
  \right\rceil .
\]
Indeed, for a Bernoulli mean \(\mu\), Bernstein's inequality bounds the probability of an empirical deviation at least \(\delta\) by
\[
2\exp\left[-\frac{n\delta^2}{2(\mu+\delta/3)}\right].
\]
Under the reference, \(\mu\le M\), and the two-time union bound with \(\delta=e/2\) gives a false rejection probability at most \(\eta\). Under any alternative, at least one witness mean differs by \(e\) or more. For a mean above \(A(y)+e\), acceptance at that time implies that its empirical mean is below or equal to \(A(y)+e/2\). A common-uniform coupling of Bernoulli draws bounds this lower-tail probability by its value at the boundary mean \(A(y)+e\). The analogous upper-tail argument applies to means below \(A(y)-e\). Each feasible boundary mean is at most \(M+e\), and the sample mean at acceptance is at least \(e/2\) from it. Bernstein with the larger variance bound \(M+e\) therefore gives the claimed sufficient \(n\). The total trial count is at most \(2n\).

An adaptive lower bound follows from the exact minimizing two-frequency alternative \(k_*\). Its loss mean differs from the reference by at most \(e\) at every permitted hold. Couple the two experiments using the same random seed for any randomized decision rule and the same independent uniform random number for each corresponding Bernoulli trial. While the past observations agree, the adaptive rule chooses the same hold in both experiments. The next outcomes then agree with probability at least \(1-e\), since the two Bernoulli means differ by at most \(e\). Any rule using at most \(N\) trials has identical coupled transcripts, including its output, with probability at least \((1-e)^N\). Whenever the outputs agree, at least one is wrong, so the sum of the two error probabilities is at least \((1-e)^N\). Thus
\[
N\ge\frac{\log(1/(2\eta))}{-\log(1-e)}.
\]
The denominator is positive because \(e>0\) and \(e\le M<1\) by the constant survival spectrum.

For \(h=\pi\) and \(\alpha\to0\), \(M=O(\alpha)\) and \(e\sim C\alpha\). Together the two bounds establish an optimal order
\[
\boxed{\;N=\Theta\left(\frac1\alpha\log\frac1\eta\right)\;}
\]
for fixed \(0<\eta<1/4\) or uniformly as this error target decreases. The rare losses have variance of order \(\alpha\), and the certificate gap has the same order. The sample budget measures independent preparations and hold measurements, with a deterministic cap on the total number even for the adaptive lower bound.

## A fixed calibrated readout error

Suppose the observed binary failure mean is \(r+\lambda p\) when the true loss probability is \(p\). Here \(0<r<1\), \(0<\lambda\le1-r\) are fixed calibrated constants, and measurement noise is independent across trials conditional on the prepared model and hold. A false-failure probability \(r\) survives even in the zero-loss limit. The observed certificate gap is \(\lambda e\).

For the same two-time empirical test, Hoeffding's inequality \(2\exp(-2n\delta^2)\) with threshold \(\delta=\lambda e/2\) gives the sufficient per-time sample count
\[
n=\left\lceil \frac{2}{\lambda^2 e^2}\log\frac4\eta\right\rceil.
\]
For a matching lower bound use the minimizing alternative again. At each hold its observed mean \(q_1\) differs from the reference mean \(q_0=r+\lambda A(y)\) by at most \(\lambda e\). For sufficiently small \(\alpha\), \(q_0\in[r,(1+r)/2]\) for the whole window. The Bernoulli relative entropy obeys
\[
D_{\rm KL}(\operatorname{Ber}(q_1)\Vert\operatorname{Ber}(q_0))
\le\frac{(q_1-q_0)^2}{q_0(1-q_0)}
\le\frac{2\lambda^2e^2}{r(1-r)}.
\]
The first inequality follows from \(\log z\le z-1\) in the two Bernoulli terms. The chain rule for relative entropy adds these conditional divergences at each adaptive trial under the same randomized history-dependent decision procedure. For a capped \(N\)-trial test, the entire transcript divergence is at most \(2N\lambda^2e^2/[r(1-r)]\). Applying data processing to the final accept/reject decision, if both errors are at most \(\eta\), the divergence is at least \((1-\eta)\log(1/\eta)-\log2\). This follows by writing the binary relative entropy of the rejection probabilities, at least \(1-\eta\) under the alternative and at most \(\eta\) under the reference, and bounding the binary entropy by \(\log2\). Thus
\[
N\ge
\frac{r(1-r)}{2\lambda^2 e^2}
\left[(1-\eta)\log\frac1\eta-\log2\right].
\]
For \(h=\pi\) these two bounds establish \(\Theta(\alpha^{-2}\log(1/\eta))\) when \(r,\lambda\) are fixed in the stated ranges. The persistent observation noise prevents the rare-loss variance from vanishing as the true decay becomes weak.

## Radiation-mode application

For the common-carrier radiation model the calibrated amplitude rate of a prepared right eigenmode is \(a=\Gamma_0g/2\). The original-mode survival probability then decays as \(e^{-\Gamma_0g t}\). Within the scope of the [retarded exchange model](collective-graviton-exchange.md#numerical-replay-and-model-range), the odd mode has \(g_o\sim(22/21)y_{\rm spacing}^2\), and the calibrated tuned dark mode has \(g_d\sim(20/1323)y_{\rm spacing}^4\). Here \(y_{\rm spacing}\) denotes the wavelength-normalized source spacing used in that model. At fixed \(\Gamma_0/B\) the ideal phase-independent probability discrepancy at \(T=\pi/(2B)\) has leading values
\[
\begin{aligned}
e_o&\sim0.173210236343\ldots\,(\Gamma_0/B)y_{\rm spacing}^2,\\
e_d&\sim0.002499426210\ldots\,(\Gamma_0/B)y_{\rm spacing}^4 .
\end{aligned}
\]
At fixed confidence the ideal independent trial counts therefore scale as \((B/\Gamma_0)y_{\rm spacing}^{-2}\) and \((B/\Gamma_0)y_{\rm spacing}^{-4}\), respectively. With fixed nonzero calibrated readout floor the corresponding orders are \((B/\Gamma_0)^2y_{\rm spacing}^{-4}\) and \((B/\Gamma_0)^2y_{\rm spacing}^{-8}\).

The survival measurement projects onto the complete initially prepared state, including its environmental vacuum and any apparatus records. Projection onto the original mode of the source system alone has the same probability when the total evolution remains in the single-excitation sector and that source mode necessarily occurs with the original environmental vacuum or record state. Projection onto the whole source excitation subspace can include other source modes and therefore measure a different observable. The initial state and bandwidth must be calibrated independently, the Markov probability reference must be valid at every witness hold, and systematic uncertainties in the reference probabilities and readout must be small relative to the predicted gap. Near-field exchange splittings can change the bandwidth calibration as the spacing changes.

## Replay

Run **`python3 ch39-survival-probability-minimax.py`** from this directory. The replay uses the preceding short-window scalar solver with cap \(1/2\), checks 56 windows (24 balanced and 32 saturated), and independently reconstructs 2,016 product-weight difference spectra. It verifies the normalized ratio, strengthened cap, probability identity, minimizing two-frequency construction and variational bound. Four weak rates at \(h=\pi\) reproduce the coefficient and evaluate the explicit sample bounds. For a five-percent error target, finite binomial acceptance-interval sums check the null false-rejection union bound and the nearest feasible alternative means at both witnesses. Every accepted count has binomial mass decreasing with the mean above the upper witness threshold and increasing with the mean below the lower threshold, so the nearest alternative means bound the acceptance probability of all farther alternatives. Four weak rates with calibrated readout floor \(r=0.05,\lambda=0.9\) verify the relative-entropy estimate at 101 sample times and compute the stated trial-count bounds. The mathematical proofs establish the continuum and adaptive claims.
