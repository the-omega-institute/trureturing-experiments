# Fixed-time survival tests with unknown decay rate and affine readout

The preceding [survival-probability minimax](survival-probability-minimax.md) derives optimal discrepancy witnesses when the decay rate is known. Here two prescribed positive holds distinguish the finite-band closed model from every exponential decay rate above a positive lower bound. With unknown but time-independent affine readout, a third observation at zero hold cancels the background and preserves a signed contrast.

## Rate-independent ordering

Use the normalized probability time \(y=2B\tau\) for physical hold duration \(\tau\), and write the ideal loss of a finite spectrum as \(L(y)\). The reference model is \(A_\alpha(y)=1-e^{-\alpha y}\), with \(\alpha=a/B>0\). Let \(D(y)=1-\cos y\). Choose fixed \(s,t\) satisfying
\[
0<s<t\le h\le\pi,\qquad
c=\frac{D(s)}{D(t)}<r=\frac{s}{t}.
\]
For every finite normalized spectrum in the calibrated band, the ordered-loss theorem gives \(L(s)\le cL(t)\), including the case \(L(t)=0\), when \(L(s)=0\). Concavity of the exponential loss with \(A_\alpha(0)=0\) gives \(A_\alpha(s)\ge rA_\alpha(t)\) for every positive rate. The resulting gap in the ratio of losses holds without estimating the actual rate.

The weak-rate witness times from the preceding full-window calculation give one convenient pair
\[
s=\arcsin(2/\pi)\simeq0.6901071,\qquad
t=\pi-s\simeq2.4514856.
\]
For these holds \(r\simeq0.28150567\) and \(c\simeq0.12919208\). Their physical times are \(s/(2B)\) and \(t/(2B)\).

## Conditional failure labels with ideal readout

Prepare independent copies of the excitation. For each trial choose the early time \(s\) with probability \(\lambda\), the late time \(t\) with probability \(1-\lambda\), and measure the binary loss. Let \(p_s,p_t\) denote the ideal loss probabilities. Conditional on a loss and \(p_t>0\), the probability of the early label is
\[
f_\lambda(z)=\frac{\lambda z}{\lambda z+1-\lambda},\qquad z=p_s/p_t.
\]
The closed model has conditional early probability at most \(f_\lambda(c)\). The Markov model has probability at least \(f_\lambda(r)\). This gap is maximized over the randomized early fraction by
\[
\lambda_*=\frac1{1+\sqrt{rc}},\qquad
\Delta=\frac{\sqrt r-\sqrt c}{\sqrt r+\sqrt c}.
\]
Indeed, write \(z_\lambda=\lambda/(1-\lambda)>0\). The conditional gap is \(z_\lambda(r-c)/[(1+z_\lambda r)(1+z_\lambda c)]\). Its derivative in \(z_\lambda\) has the sign of \(1-z_\lambda^2rc\) and the gap tends to zero at both extremes. At this unique maximizer the bounds are symmetric about \(1/2\),
\[
f_{\lambda_*}(c)=\frac{1-\Delta}2,\qquad
f_{\lambda_*}(r)=\frac{1+\Delta}2.
\]
This optimization concerns the conditional-label separation. The total number of trials also depends on the probability of observing a loss and the time pair selected. For the example above, \(\lambda_*\simeq0.83983875\) and \(\Delta\simeq0.19228909\).

Suppose the exponential class satisfies the known lower bound \(\alpha\ge\alpha_{\min}>0\). Fix a per-class error goal \(0<\eta<1/4\). Choose
\[
\begin{aligned}
m&=\left\lceil \frac{2}{\Delta^2}\log\frac2\eta\right\rceil,\\
q_{\min}&=(1-\lambda_*)A_{\alpha_{\min}}(t),\\
N&=\left\lceil\frac{\max\{2m,\ 8\log(2/\eta)\}}{q_{\min}}\right\rceil .
\end{aligned}
\]
Run \(N\) independent trials, retaining the early or late labels of the first \(m\) losses if that many occur. Declare the exponential model only when there are at least \(m\) losses and the fraction of early labels among them is strictly greater than \(1/2\).

Under a fixed model, conditional on the positions of the losses, their time labels are independent with the same conditional early probability. The event of at least \(m\) losses therefore preserves this distribution for the first \(m\) labels. Under a closed model with \(p_t=0\) every loss probability vanishes and the rule declares the closed model. In all other closed cases, the probability of declaring the exponential model is at most \(\exp(-m\Delta^2/2)\le\eta/2\) by Hoeffding's inequality.

Under the exponential model the unconditional loss probability is at least \(q_{\min}\). The expected loss count is at least \(Nq_{\min}\ge2m\). The multiplicative Chernoff bound gives a probability at most \(\exp(-Nq_{\min}/8)\le\eta/2\) of fewer than \(m\) losses. Conditional on at least \(m\), the chance of a fraction of early labels at most \(1/2\) is at most \(\eta/2\) by the same conditional-label bound. Both error goals are thus met. For fixed \(s,t\) and \(\alpha_{\min}\to0\), this trial count is \(O(\alpha_{\min}^{-1}\log(1/\eta))\).

For a lower bound allowing adaptive hold choices anywhere in \([0,h]\), compare a static closed spectrum, whose ideal loss is zero at every hold, with the exponential model of rate \(\alpha_{\min}\). Condition on the randomized test's seed. Under the reference model, along the all-survival history each observed survival has probability \(e^{-\alpha_{\min} y}\ge e^{-\alpha_{\min}h}\). Under the static model this history occurs with certainty. A rule capped at \(N\) trials therefore produces the same output on this coupled history with probability at least \(e^{-N\alpha_{\min}h}\). Agreement is an error in one of the two models. Integrating over the seed, the sum of their errors is at least \(e^{-N\alpha_{\min}h}\). Hence both errors at most \(\eta\) require
\[
N\ge\frac{\log(1/(2\eta))}{\alpha_{\min}h}.
\]
For fixed nondegenerate allowed holds the upper and lower bounds give \(\Theta(\alpha_{\min}^{-1}\log(1/\eta))\). They also demonstrate why a positive lower decay rate is necessary. If the alternative exponential rates extend arbitrarily close to zero, for any finite trial cap \(N\) this lower bound on the sum of errors can approach one.

## Unknown affine readout and a three-time contrast

Now suppose the observed loss mean at every hold is \(Q(y)=b+v p(y)\), where \(p(y)\) is the true loss of either model. The offset and sensitivity obey \(b\ge0\), \(v\ge v_{\min}>0\), \(b+v\le1\). These constants may be unknown and may differ between the two model classes. Within each model they are common to the three holds \(0,s,t\), and the binary measurements are independent. Both true losses vanish at zero.

For \(c\le\rho<r\), consider
\[
C=Q(s)-\rho Q(t)-(1-\rho)Q(0)
=v[p(s)-\rho p(t)].
\]
The closed class satisfies \(C\le0\), and the exponential class satisfies \(C\ge v_{\min}(r-\rho)A_{\alpha_{\min}}(t)\). Taking \(\rho=c\) maximizes this guaranteed gap,
\[
\delta=v_{\min}(r-c)A_{\alpha_{\min}}(t)>0.
\]
The same contrast cancels any fixed additive offset without estimating either readout parameter.

A direct randomized measurement design chooses \(s,t,0\) with probabilities \(1/2,\rho/2,(1-\rho)/2\). Assign a sign \(\sigma=1\) for the early hold and \(\sigma=-1\) otherwise. For the observed binary failure \(X\in\{0,1\}\), record \(Z=\sigma(2X-1)\). By expanding the expectation,
\[
\mathbb E Z=Q(s)-\rho Q(t)-(1-\rho)Q(0)=C .
\]
Each score lies in \(\{-1,1\}\). A test declares the exponential model if the empirical mean of the scores is strictly greater than \(\delta/2\). Hoeffding's inequality gives both class error probabilities at most \(\exp(-N\delta^2/8)\). Thus
\[
N=\left\lceil\frac8{\delta^2}\log\frac1\eta\right\rceil
\]
suffices. The constant in this range-based bound also follows from a fixed allocation optimizing the sum of squared ranges of the three weighted sample means. With positive trial counts \(n_s,n_t,n_0\) summing to \(N\),
\[
\frac1{n_s}+\frac{\rho^2}{n_t}+\frac{(1-\rho)^2}{n_0}
\ge\frac{(1+\rho+1-\rho)^2}{N}=\frac4N.
\]
Cauchy-Schwarz gives equality at the proportions \(n_s:n_t:n_0=1:\rho:1-\rho\). The randomized design makes these proportions exact in expectation and uses the centered binary sign score, giving the same Hoeffding constant with an integer total trial budget.

For a matching lower order, suppose \(0<v_{\min}<1\), so that the model class admits a fixed interior offset \(b_0\in(0,1)\) and sensitivity \(v_0\ge v_{\min}\) with \(b_0+v_0\le1\). For instance, take \(v_0=v_{\min}\), \(b_0=(1-v_{\min})/2\). Compare the static closed model and exponential model with the same \(b_0,v_0\), rate \(\alpha_{\min}\). For every allowed hold, their Bernoulli means are \(q_0=b_0\) and \(q_1=b_0+v_0 A_{\alpha_{\min}}(y)\). The relative entropy per trial obeys
\[
D_{\rm KL}(\operatorname{Ber}(q_1)\Vert\operatorname{Ber}(q_0))
\le\frac{(q_1-q_0)^2}{b_0(1-b_0)}
\le\frac{v_0^2\alpha_{\min}^2h^2}{b_0(1-b_0)}.
\]
The first inequality follows from \(\log z\le z-1\) applied to both Bernoulli terms. As in the preceding probability experiment, the conditional relative-entropy chain rule applies under adaptive choices and a finite cap \(N\). Data processing to the final decision yields
\[
N\ge
\frac{b_0(1-b_0)}{v_0^2\alpha_{\min}^2h^2}
\left[(1-\eta)\log\frac1\eta-\log2\right].
\]
The bracket is positive for \(\eta<1/4\). For fixed \(v_{\min}\in(0,1)\) and fixed holds, the bounds prove \(\Theta(\alpha_{\min}^{-2}\log(1/\eta))\) as \(\alpha_{\min}\to0\). If \(v_{\min}=1\), the allowed affine readout reduces to the ideal readout \(v=1,b=0\), and the conditional-label test has the better rare-event order. If the sensitivity may be arbitrarily small, a finite uniform sample cap cannot distinguish the classes even at a fixed positive rate. Fix an interior offset and couple the static closed and reference models trial by trial. Their same-history observation probabilities differ by at most \(v\), so the sum of the two error probabilities is at least \((1-v)^N\), which approaches one as \(v\to0\).

## Sharp separation at three sampled times

For a particular exponential observed mean \(Q_M(y)=b_M+v_M A_\alpha(y)\), define \(G=v_M[A_\alpha(s)-cA_\alpha(t)]>0\). The contrast with \(\rho=c\) evaluates to \(G\) in this model and to at most zero in every closed affine model. Its coefficients on \((s,t,0)\) have absolute sum two. Thus the greatest absolute difference between the model means at the three times is at least \(G/2\).

A physical two-frequency closed model attains \(G/2\) when there is an allowed sensitivity \(v_C>0\) for which
\[
k=\frac{v_M A_\alpha(t)}{v_C D(t)}\le\frac12,\qquad
b_C=b_M+G/2,\qquad b_C+v_C\le1.
\]
Indeed choose the closed loss \(kD\) using the two edge frequencies and weights of the preceding probability theorem, and set \(Q_C(y)=b_C+v_C kD(y)\). At \((0,s,t)\), its differences from the particular \(Q_M\) are \((G/2,-G/2,G/2)\). All probabilities and both readout parameters satisfy the allowed ranges under the displayed conditions and the prescribed sensitivity bounds. This proves sharpness for that three-point problem when the shifted floor and edge weight are feasible.

## Hold geometries with exact overlap

The strict condition \(c<r\) gives a fixed rate-independent margin. Other hold pairs can have exact overlap between the two models at the observed times. Suppose \(c>r\), and choose a sufficiently small positive \(\alpha\) so that
\[
r<\frac{A_\alpha(s)}{A_\alpha(t)}<c .
\]
The ratio approaches \(r\) as \(\alpha\to0\) and is strictly above \(r\) by strict concavity. For \(0<\beta\le1\), the function \(D(\beta s)/D(\beta t)\) is continuous, approaches \(r^2\) as \(\beta\to0\), and equals \(c\) at \(\beta=1\). Thus some \(\beta\in(0,1)\) makes the ratio exactly \(A_\alpha(s)/A_\alpha(t)\). These roots may be chosen bounded away from zero as \(\alpha\to0\), since the limit \(r^2<r\) ensures a fixed positive \(\beta_0\) with its ratio below \(r\).

Set \(k=A_\alpha(t)/D(\beta t)\), which lies in \([0,1/2]\) for sufficiently small \(\alpha\). The closed spectrum with frequencies \(-\beta,\beta\) and weights \(q,1-q\) chosen so that \(2q(1-q)=k\) has loss \(kD(\beta y)\). It agrees exactly with the exponential losses at \(0,s,t\). Even noiseless repeated observations at just these times have identical laws. For instance, \(s=2,t=\pi\) satisfies \(c>r\). When \(c=r\) the uniform ratio margin in the conditional-label design vanishes in the weak-rate limit.

## Physical interpretation

The holds use the support bandwidth of the finite excitation spectrum. A common spectral shift has no effect on survival probabilities. The calibrated \(B\) must bound half the supported frequency diameter, and the measurement must project onto the original complete prepared state, or an original system mode whose projection is equivalent within the single-excitation sector. These are the conditions of the [probability minimax experiment](survival-probability-minimax.md#radiation-mode-application).

In the three-emitter Markov model, the weak odd and tuned dark rates satisfy \(a=\Gamma_0g/2\), with \(g_o\sim(22/21)u^2\) and \(g_d\sim(20/1323)u^4\) for wavelength-normalized spacing \(u\). A calibrated positive lower bound on \(a/B\) allows the same fixed normalized holds in both cases. The two statistical orders therefore retain the corresponding inverse-rate and inverse-rate-squared scaling when that lower bound is of the order of the actual mode rate. The actual weak-coupling, common-carrier and Markov validity conditions must hold at both positive witness times. The zero-hold measurement estimates the same affine offset, requiring a reproducible preparation and a common readout at every hold. Changes in the offset, sensitivity or preparation across the holds require additional calibration, and the statistical guarantees assume each trial prepares a fresh independent state.

## Replay

Run **`python3 ch39-rate-free-survival.py`** from this directory. It verifies three distinct admissible time pairs, 999 early-fraction grid points per pair, 360 finite spectra, and 60 exponential examples with different readout parameters. Four rate lower bounds check the exact conditional-label binomial probabilities, insufficient-loss count tails and adaptive trial bounds. Five affine examples check the relative-entropy estimate, including two direct finite-binomial tail sums for the randomized sign score. Three rates at one inadmissible hold pair reconstruct exact overlapping two-frequency spectra, and three examples verify the sharp shifted-offset construction at the three observed times. The continuum and adaptive results follow from the mathematical arguments.
