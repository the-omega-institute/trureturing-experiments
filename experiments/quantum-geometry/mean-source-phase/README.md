# A calibrated clock driven by a mean scalar source

In a finite comparison, a prescribed linear tidal signal depends on a two-level source expectation. A target clock rule turns that expectation into a deterministic phase. A fixed calibrated quantum channel has nonzero worst error with one source register. Independent preparations give the sharp leading error \(a^2/(4N)\), where \(a\) is the calibrated endpoint phase and \(N\) is the register count. Correlations limit this improvement even when all local means agree. [Research issue #1307](https://github.com/the-omega-institute/trureturing-experiments/issues/1307)

## A supplied tidal readout and clock calibration

Use the scalar stress of the centered free-field model on a period-eight grid with \(\tau=1\) and spatial steps \(2\). In angular units of \(\pi/4\), the modes \(p=(1,2,2,0)\) and \(q=(1,2,0,2)\) are massless. Their sum has squared centered covector \(R^2=-1/2\). Take the two qutrit involutions from the earlier source comparison, so their symmetrized product is \(S=\operatorname{diag}(0,0,1)\). The two cosine modes give, at their summed frequency, a screen stress difference \(S/16\). Dividing by \(R^2\) and applying the electric Riemann screen readout gives \(-S/16\) in the convention \(R_{0A0B}=-D_0^2h_{AB}/2\) on the screen. This uses the indicated Fourier coefficient and the periodic response for the source projected off its centered-zero modes. [Point-split scalar stress](../scalar-spin2-source/README.md) · [Periodic source under strict CFL](../scalar-spin2-cfl/README.md)

In the two-dimensional source space spanned by \(e_0,e_2\), rescale and center the supplied calibration to make the two source outcomes \(Z=-1,+1\). Write \(x=\langle Z\rangle\), with \(x\in[-1,1]\). A clock starts in the equal superposition and its target reduced state is the pure equatorial state \(\psi_x\) with normalized coherence \(e^{iax}\), for \(0<a\le\pi\). Require one completely positive trace-preserving channel for all inputs and exact calibration at the all-minus and all-plus inputs. The scale \(a\) and the coupling used to define the target are supplied. [Classically mediated gravitational clock and force comparisons](https://arxiv.org/abs/1401.0946)

## One source register

On the diagonal mixture with mean \(x\), linearity and the endpoint calibrations force the coherence \(\cos a+i x\sin a\). A measurement of \(Z\) followed by the corresponding calibrated phase realizes that coherence for all source states. The trace distance to \(\psi_x\) is half the Euclidean distance from \(e^{iax}\) to this affine prediction.

The squared Euclidean distance is even. With \(c=\cos a\) and \(s=\sin a\), half of its derivative for \(0\le x\le1\) is
\[
 x s(s-a\cos(ax))+(ac-s)\sin(ax)
 \ \le\ (s-ac)(xs-\sin(ax))\ \le\ 0 .
\]
The inequalities use \(\cos(ax)\ge c\), \(s-ac\ge0\), and concavity of sine on \([0,\pi]\). Thus the exact worst trace error is \((1-\cos a)/2\), reached by the fair mixture. The same value is minimax even when coherent inputs are allowed, since the diagonal subfamily supplies the lower bound and the measurement construction attains it.

## Independent registers and a covariance bound

With \(N\) registers, measure the commuting \(Z_j\) values and apply phase \(aM_N\) for their empirical mean \(M_N\). Controlled phase rotations followed by tracing the registers realize the same reduced clock. The zero mean of \(M_N-x\) and the Taylor remainder bound \(|e^{iy}-1-iy|\le y^2/2\) give the trace error bound \(a^2\operatorname{Var}(M_N)/4\). Independent registers give \(\operatorname{Var}(M_N)=(1-x^2)/N\).

For the lower bound, use the two diagonal product laws with plus probabilities \(1/2\pm1/(4\sqrt N)\). Their common probability mass, \(\sum_s\min(P_+(s),P_-(s))\), is at least \(1/2\). The squared Hellinger affinity is \((1-1/(4N))^N\ge3/4\), so their total variation distance is at most \(1/2\). For a fixed bit string \(s\), any output has sum of infidelities to the two pure targets at least \(1-\cos(a/(2\sqrt N))\), since the sum of the two target projections has largest eigenvalue \(1+\cos(a/(2\sqrt N))\). Averaging over the common probability mass gives one target infidelity of at least \([1-\cos(a/(2\sqrt N))]/4\). Trace distance is at least the infidelity against a pure target. These arguments cover arbitrary joint processing of the \(N\) registers and a fixed independent ancilla. Sample-based Hamiltonian simulation gives related bounds in more general access models. [Sample-based Hamiltonian simulation](https://arxiv.org/abs/1608.00281) · [Non-asymptotic sample bounds](https://arxiv.org/abs/2412.02134)

The optimal leading error for independent preparations is \(a^2/(4N)\) for fixed \(a\). To see this, write \(u_s\) for the output Bloch vector conditional on bit string \(s\), and \(m(x)=\mathbf E_x u_s\) for the output of an arbitrary processor on the diagonal product law. Let \(t(x)\) be the target unit Bloch vector and \(t_\perp=t'/a\). A worst trace error \(\epsilon\) gives \(\|m-t\|\le2\epsilon\). Since \(\|u_s\|\le1\),
\[
 1-u_s\cdot t\ \ge\ (u_s\cdot t_\perp)^2/2,\qquad
 \mathbf E_x[(u_s\cdot t_\perp)^2]\le4\epsilon.
\]
The derivative of a Bernoulli product expectation is its expectation multiplied by the log-probability derivative, whose variance is \(N/(1-x^2)\). Cauchy–Schwarz gives
\[
 |m'(x)\cdot t_\perp|\le 2\sqrt{N\epsilon/(1-x^2)}.
\]
Write \(y=m\cdot t_\perp\). Then \(m'\cdot t_\perp=y'+a\,m\cdot t\), \(|y|\le2\epsilon\), and \(m\cdot t\ge1-2\epsilon\). Integrating for \(|x|\le h<1\) yields
\[
 2ha(1-2\epsilon)-4\epsilon\ \le\ 4\arcsin(h)\sqrt{N\epsilon}.
\]
The attainable \(O(1/N)\) bound permits taking \(N\to\infty\) for nearly optimal processors. Sending \(h\) to zero gives \(\liminf N\epsilon\ge a^2/4\), matching the sample-mean channel. The lower argument uses only joint processing of independent preparations and their reduced output.

Now allow any joint preparation with equal \(Z_j\) means and pairwise covariances at most \(\lambda\in[0,1]\). The empirical variance is at most \([1+(N-1)\lambda]/N\). The upper bound can also use the one-register channel. For a lower bound, take the fair independent input with weight \(1-\lambda\) and a shared fair bit replicated across all registers with weight \(\lambda\). The marginals remain fair and the pair covariance is \(\lambda\). Exact endpoint calibration forces the shared-bit component's real coherence to be \(\cos a\). The rest of the output has real coherence at most one, so the worst trace error is at least \(\lambda(1-\cos a)/2\). The independent lower bound remains available in this class. The combined bounds are
\[
 \max\!\left\{
 \frac{1-\cos(a/(2\sqrt N))}{4},\
 \frac{\lambda(1-\cos a)}2
 \right\}
 \ \le\ E_N(a,\lambda)\ \le\
 \min\!\left\{
 \frac{1-\cos a}2,\
 \frac{a^2[1+(N-1)\lambda]}{4N}
 \right\}.
\]
They give order \(a^2(N^{-1}+\lambda)\) uniformly in \(0<a\le\pi\). For \(\lambda=1\), they give the exact single-register optimum for any register count. The model uses the covariance of the commuting source measurements and allows coherence in the underlying quantum state.

## Exact optimum for two registers

For \(N=2\) and \(0<a\le\pi/2\), the minimax error is \((1+\lambda)(1-\cos a)/4\). At the fair input with covariance \(\lambda\), the two equal-bit strings have total probability \((1+\lambda)/2\), shared equally. Their calibrated output coherence has real part \(\cos a\). The remaining real coherence is bounded by one, giving the lower bound.

To see attainment, let \(k=a/2\), \(c_k=\cos k\) and \(s_k=\sin k\). On independent inputs the empirical-phase coherence is \((c_k+i x s_k)^2\). The squared Euclidean error is
\[
 s_k^4(1-x^2)^2+4[xs_k\cos(kx)-c_k\sin(kx)]^2.
\]
For \(x\in[0,1]\), convexity of tangent makes the bracket nonnegative, while concavity of sine bounds it by \(xs_k(1-c_k)\). Since \(2(1-c_k)\le s_k\) for \(k\le\pi/4\), the error is at most \(s_k^4[(1-x^2)^2+x^2]\le s_k^4\). The expression is even, so this holds for negative \(x\) as well.

At an arbitrary joint input with equal means, the empirical-phase coherence has imaginary part \(x\sin a\). Its real part is \(\cos a+(1-\cos a)P_{\rm diff}\), where \(P_{\rm diff}\le1-|x|\) is the probability of unequal bits. Concavity of cosine on \([0,a]\) makes this real part at most \(\cos(ax)\). Raising the covariance lowers \(P_{\rm diff}\) and can only increase the error. The largest feasible covariance is \(\min\{\lambda,1-x^2\}\). Relative to the independent case this shifts the real part by at most \(\lambda s_k^2\), so the Euclidean error is at most \((1+\lambda)s_k^2\). This bound is attained at the fair input above. At \(a=\pi/2\), the exact replay gives \(1/4,1/3,1/2\) for \(\lambda=0,1/3,1\).

~~~sh
python3 experiments/quantum-geometry/mean-source-phase/ch39-mean-source-phase.py
~~~
