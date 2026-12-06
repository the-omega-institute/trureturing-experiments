# The leading clock error from independent sampling and weak correlations

For the calibrated mean-source clock, let \(E_N(a,\lambda)\) be the best worst trace error with \(N\) source registers of equal local mean and pair covariance at most \(\lambda\). Set \(B=1/N+\lambda\). As \(B\to0\),
\[
 E_N(a,\lambda)=\frac{a^2}{4}B\,\bigl[1+O(B^{2/3})\bigr],
 \qquad 0<a\le\pi.
\]
The relative remainder is uniform over the listed phase range. The two contributions add at leading order whether \(\lambda\) is smaller than, comparable to, or larger than \(1/N\). [Research issue #1312](https://github.com/the-omega-institute/trureturing-experiments/issues/1312) · [Calibrated source model](../mean-source-phase/README.md)

## A worst-case lower bound with shifted inputs

The target clock has unit Bloch vector \(t(x)=(\cos(ax),\sin(ax),0)\) at source mean \(x\), with \(t_\perp=t'/a\). For any fixed channel let \(m(x)\) be the output Bloch vector for independent source bits of mean \(x\). A worst trace error \(\epsilon\) gives radial deficit \(r(x)=1-m(x)\cdot t(x)\in[0,2\epsilon]\) and tangent \(y(x)=m(x)\cdot t_\perp(x)\) with \(|y(x)|\le2\epsilon\). In the Bernoulli derivative calculation, the conditional output vector for each bit string lies in the unit ball. Its squared component along \(t_\perp\) is at most twice its radial deficit. Using the variance \(N/(1-x^2)\) of the product log-probability derivative gives
\[
 |y'(x)+a(1-r(x))|\le\sqrt{\frac{2N r(x)}{1-x^2}}.
\]

Write \(h=\sqrt{\lambda}\). At each mean \(x\) with \(|x|\le d\) and \(d+h<1\), take an equal mixture of independent inputs at means \(x+h\) and \(x-h\). The local means are \(x\), and each distinct pair has covariance \(h^2=\lambda\). The channel output averages the two shifted product outputs. Define
\(\bar r(x)=[r(x+h)+r(x-h)]/2\) and define \(\bar y\) in the same way. Averaging the two product score bounds and applying concavity of the square root gives
\[
 |\bar y'(x)+a(1-\bar r(x))|
 \le\sqrt{\frac{2N\bar r(x)}{1-(d+h)^2}} .
\]
Integrate over \([-d,d]\), using the endpoint bound on \(\bar y\) and Cauchy–Schwarz. If \(\operatorname{avg}_d\) denotes the uniform average on that interval, the result is
\[
 \operatorname{avg}_d\bar r\ge
 \frac{1-(d+h)^2}{2N}
 [a(1-2\epsilon)-2\epsilon/d]_+^2,\qquad [z]_+=\max(z,0).
\]

The correlated output has radial deficit relative to \(t(x)\) equal to
\[
 1-\cos(ah)+\cos(ah)\bar r(x)
 +\sin(ah)[y(x+h)-y(x-h)]/2 .
\]
Its trace error bounds the deficit by \(2\epsilon\). In the interval average, the two shifted tangent integrals cancel where their intervals overlap. Their remaining difference has magnitude at most \(4\epsilon\min(1,h/d)\) before the factor of one half. When \(\cos(ah)\ge0\), these estimates give the finite inequality
\[
 2\epsilon\,[1+\min(1,h/d)|\sin(ah)|]\ \ge\
 1-\cos(ah)
 +\frac{\cos(ah)[1-(d+h)^2]}{2N}
  [a(1-2\epsilon)-2\epsilon/d]_+^2.
\]
The admissible lower examples are diagonal source states. The bound therefore applies to any fixed joint quantum processor through linearity.

## Matching upper bound and rational replay

The empirical phase channel gives \(E_N\le U=a^2[1+(N-1)\lambda]/(4N)\le a^2B/4\) under the covariance cap. To use the lower bound at the minimax value, substitute this \(U\) into the decreasing square-bracket term on its right. Choose \(d=B^{1/3}\), so \(h\le\sqrt B\) and \(d+h<1\) for small \(B\). Then \(1-(d+h)^2=1-O(B^{2/3})\), the squared score bracket is \(a^2[1-O(B^{2/3})]\), and the factor from the remaining tangent integrals is \(1+O(B^{2/3})\). The term \(1-\cos(ah)\) is \(a^2\lambda[1+O(B)]/2\). These estimates are uniform for \(0<a\le\pi\), giving the stated leading sum.

The replay substitutes rational elementary bounds for sine and cosine into the finite inequality. It verifies increasing lower-to-leading ratios above \(999/1000\) at the last sample in all three relative-rate regimes.

~~~sh
python3 experiments/quantum-geometry/mean-source-asymptotic/ch39-mean-source-asymptotic.py
~~~
