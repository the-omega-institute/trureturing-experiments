# An exact three-code controlled sign at unequal gaps

An integer cube of square energies can implement an exact controlled-controlled sign in one interval of quadratic volume time on a fixed energy fiber. A concrete unequal-gap cube removes the equal-gap arithmetic obstruction. Its three tensor codes each have zero total spatial momentum. A normalizable common shape packet approaches the gate at the same fixed clock interval with a controlled error. [Equal-gap result](https://github.com/the-omega-institute/trureturing-experiments/pull/1745) · [Physical volume-clock Hilbert space](https://github.com/the-omega-institute/trureturing-experiments/pull/1742) · [Research issue #1752](https://github.com/the-omega-institute/trureturing-experiments/issues/1752)

## The integer phase criterion

In a fixed shape-energy fiber with integer square total energies \(E_z=r_z^2>0\), the expanding branch gives phase \(\exp(-it r_z)\) for \(t=s/\sqrt b\), where \(s\) is the change in logarithmic volume and \(b\) its constraint coefficient. For \(z\in\{0,1\}^3\), write the roots as their unique multilinear polynomial on the three bits. Let \(A_{12},A_{13},A_{23}\) be its coefficients of degree two and \(B\) its coefficient of degree three. A common phase and independently chosen one-code phases remove the degree zero and one coefficients.

Let \(g=\gcd(|A_{12}|,|A_{13}|,|A_{23}|)>0\). All pair phases cancel exactly if and only if \(t=2\pi n/g\) for an integer \(n\), by Bézout's identity. At those times the cubic gate is the controlled-controlled sign precisely when \(nB/g\) is a half-integer of odd numerator. With \(h=\gcd(g,|B|)\), the reduced denominator of \(B/g\) is \(g/h\). The gate exists exactly when \(g/h\) is even, and its earliest positive time is \(\pi/h\). Square energies supply commensurate root phases. Their two-adic divisibility determines whether the required sign can be isolated.

## A tensor-mode implementation

Use the published square cube
\[
(E_0,d_1,d_2,d_3)=(14400,106704,426496,482625).
\]
Each energy is \(E_z=E_0+\sum_i d_i z_i\). In the order of the bit mask \(z_1+2z_2+4z_3\), their positive roots are
\[
(120,348,664,740,705,777,961,1015).
\]
The three pair coefficients are \((-152,-156,-288)\), and the cubic coefficient is \(134\). Thus \(g=4,\ h=2\) and \(t=\pi/2\) gives the desired gate. The calibration removes the constant \(120\) and the one-code coefficients \(228,544,585\). For a control with square energies \((E_0,d_1,d_2,d_3)=(1,528,840,840)\), the pair gcd is \(2\) and \(B=12\), so its reduced denominator is \(1\) and the same gate is impossible by a single hold. [Bremner, Elsholtz and Ulas, Table 4](https://arxiv.org/html/2604.05459v1)

For a cubic torus of side \(4\pi\), tensor frequency is the momentum magnitude, and a pair \(\pm(n/2)e_i\) with one excitation in each mode has energy \(n\) and zero total momentum. Use a fixed pair with \(n=14400\) as the baseline. Use three further pairs with mode indices \(d_1,d_2,d_3\) for the logical codes. Their distinct momenta give distinct oscillator pairs. Every logical basis state is in the exact quadratic momentum kernel. The smaller square-cube control can use different axes for its repeated gap and all the pairs can still be independent. [Physical fixed-volume readouts](https://github.com/the-omega-institute/trureturing-experiments/pull/1742)

## Normalizable shape packets

For a common normalized shape packet supported at \(0\le e\le e_*\), use the same one-code calibrations found at \(e=0\). Subtract an \(e\)-dependent common phase. The residual changes of all relative root phases lie in an interval of length at most
\[
\frac{t e_*}{2}\left(\frac1{120}-\frac1{1015}\right).
\]
Indeed the difference between the root shifts at \(E_0\) and any \(E_z\ge E_0\) is monotone in \(E_z\). Its derivative in \(e\) is at most \((1/120-1/1015)/2\), which follows by differentiating the two square roots and using that the difference decreases with \(e\). Centering the residual phase interval gives half diamond distance at most
\[
\frac{\pi e_*}{8}\left(\frac1{120}-\frac1{1015}\right)<\frac{\pi e_*}{960}
\]
after tracing out shape. The bound holds for arbitrarily small positive \(e_*\) and the clock interval stays fixed. Taking a three-code \(|+\rangle^{\otimes3}\) input gives the corresponding preparation of the unpinched signed world-operator seed to this error. The target has squared Schmidt coefficients \(3/4,1/4\) across each one-code cut, so every biseparable mixture has overlap with its rank-one projector at most \(3/4\). For \(e_*\le 1\), the trace-distance bound gives projector expectation at least \(1-179\pi/194880>3/4\). It therefore certifies genuine three-code entanglement in the physical shape-averaged output.

For a normalizable common shape packet, a nonzero clock interval cannot give an exact traced gate. The second finite difference of \(\sqrt{E_0+e+\sum_i d_i z_i}\) in any two nonzero gaps is strictly increasing as a function of \(e\) because the third derivative of the square root is strictly positive. The values of \(e\) with an exactly canceled pair phase form at most a countable set. The shape measure from an \(L^2(\mathbb R^5)\) wavefunction assigns this set zero probability, since each fixed energy is a sphere or a point. Positivity of Choi matrices implies that if a mixture of unitary channels equaled a single unitary channel, those channels would have to coincide almost surely. The ideal gate therefore holds on the exact fiber and is an approximation at fixed clock interval on normalizable common packets. The calculation uses the normally ordered quadratic constraint and the chosen expanding branch. The control of nonlinear corrections and spacetime-local tensor code readouts remains open.

## Replay

The rational fixture verifies every square energy, the multilinear phase conditions, the sharp earliest positive hold, the control cube, and the centered phase bound on a unit shape-energy window.

~~~text
python3 ch39-unequal-volume-code.py
~~~
