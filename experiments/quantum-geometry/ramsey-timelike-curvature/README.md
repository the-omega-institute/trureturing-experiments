# Ramsey clock precision for timelike curvature probes

The two-scale interval reconstruction can use finite-energy quantum clocks to supply its proper-time readings. In a model with prescribed classical geodesics and clock phase evolution, independent Ramsey clocks give a curvature estimate with error of order \(h^2+1/(\omega h^3\sqrt n)\) at fixed confidence. A constant-curvature family shows the fixed-scale statistical obstruction behind the second term. [Research issue #1190](https://github.com/the-omega-institute/trureturing-experiments/issues/1190) · [Timelike interval reconstruction](../timelike-riemann-fan/README.md)

## Proper time from a qubit

Use units \(\hbar=1\). For each pair in the 20-direction reconstruction, let \(s\) be its scale, \(s=h\) or \(s=h/2\). The endpoint positions are \(\exp_p(sv)\) and \(\exp_p(sw)\). The calibrated reference is \(\tau_0=s\sqrt{-\eta(w-v,w-v)}\). The actual proper time \(\tau\) is at most \(Cs\) for a common constant \(C\) and sufficiently small \(h\). The interval expansion gives \(\tau-\tau_0=O(s^3)\), uniformly over the finite design.

Take a qubit with Hamiltonian \(H=\omega |1\rangle\langle1|\), gap \(\omega>0\), and initial state \((|0\rangle+|1\rangle)/\sqrt2\). Its evolution along the geodesic is stipulated to be \(e^{-iH\tau}\). A calibrated phase reference subtracts \(\omega\tau_0\). With the sign of Pauli \(Y\) chosen accordingly, its readout is in \(\{-1,1\}\) and has mean
\[
m=\sin(\omega(\tau-\tau_0)).
\]
Use scales small enough that \(|\omega(\tau-\tau_0)|\le\pi/6\). The phase reference, the gap, and the geodesic endpoints are inputs. [Proper-time quantum phase](https://arxiv.org/abs/1105.4531)

Measure \(n\) independent clocks at each of the 40 pair-and-scale settings. With probability at least \(1-\delta\), every sample mean differs from its own \(m\) by at most \(b=\sqrt{2\log(80/\delta)/n}\), by the bounded-variable Hoeffding inequality and the union bound. Clip the sample mean to \([-1/2,1/2]\), use the principal arcsine, divide by \(\omega\), and add \(\tau_0\). Clip the resulting proper time to \([0,Cs]\). Both clippings contract error because the true quantities are in those intervals. On \([-1/2,1/2]\) the arcsine has Lipschitz constant \(2/\sqrt3\), so the estimates satisfy
\[
|\widehat\tau-\tau|\le \frac{2b}{\sqrt3\,\omega},
\qquad
|\widehat\tau^2-\tau^2|\le\frac{4Cs b}{\sqrt3\,\omega}.
\]

Use the interval quantity \(q(s)=3(\widehat\tau^2+s^2\eta(w-v,w-v))/s^4\). Then \(2q(h/2)-q(h)\) estimates one sectional curvature coefficient. The first-order bias cancels as in the exact interval reconstruction. The statistical error in the combination is at most
\[
\frac{12C}{\sqrt3}\frac{17b}{\omega h^3},
\]
because \(2/(h/2)^3+1/h^3=17/h^3\). The directional inverse has infinity norm \(27/32\), so the component error is bounded by
\[
\frac{27}{32}\left(C' h^2+\frac{204C}{\sqrt3\,\omega h^3}\sqrt{\frac{2\log(80/\delta)}n}\right)
\]
for a constant \(C'\) from the smooth geometric remainder. For fixed \(\omega\) and confidence, choosing \(h\) of order \(n^{-1/10}\) gives the upper rate \(O(n^{-1/5})\) for this estimator. It uses \(40n\) clocks and calibrated shrinking probe positions.

## Statistical limit at a prescribed scale

Consider the same fixed fan in the constant-curvature family with \(0\le\kappa\le1\), where \(\kappa=0\) is flat. Relative to the marked normal coordinates, the exact timelike intervals are analytic in \(\kappa s^2\) after factoring out the scale \(s\). For example, for pair \((0,7)\) of the design,
\[
\cosh(\sqrt\kappa\,\tau)=\frac{3\cosh(3\sqrt\kappa\,s)-\cosh(5\sqrt\kappa\,s)}2.
\]
To see the analyticity, divide the series on both sides after subtracting one by \(\kappa s^2\), and solve for \(\tau^2/s^2\) near its positive flat value. The derivative in this unknown at zero is \(1/2\). The same argument applies to each pair from its ambient hyperboloid inner product. The finite fan therefore has
\[
|\tau(\kappa_1)-\tau(\kappa_0)|\le C_0 h^3|\kappa_1-\kappa_0|
\]
for \(s=h\) and \(h/2\), uniformly on this curvature interval for small \(h\).

Allow any independent input quantum clocks with calibrated Hamiltonians of spectral diameter at most \(\omega\). Choose the product inputs, Hamiltonians and the full fan-and-scale schedule before any readout, identically under the two hypotheses. The marked coordinate labels are supplied identically and the model conveys curvature information through the proper-time channels. The final measurement may be collective. Use the same purification of each mixed input for both hypotheses. For one purified clock, a scalar shift of the Hamiltonian leaves observable probabilities invariant and makes its operator norm at most \(\omega/2\). The norm of the state difference is at most \((\omega/2)|\tau(\kappa_1)-\tau(\kappa_0)|\) under that phase convention. One minus the squared overlap is at most the squared norm difference. For independent purified inputs, the squared overlaps multiply, and one minus that product is at most the sum of the separate losses. Purification, the pure-state trace-distance formula, and data processing give
\[
D\bigl(\rho_{\kappa_0},\rho_{\kappa_1}\bigr)
\le \frac{\omega}{2}\sqrt{\sum_{j=1}^{N}|\tau_j(\kappa_1)-\tau_j(\kappa_0)|^2}
\le \frac{C_0\omega h^3\sqrt N}{2}|\kappa_1-\kappa_0|,
\]
where \(N\) is the total number of clocks at these prescribed scales and \(D\) is half the trace norm. [Quantum statistical distance](https://doi.org/10.1103/PhysRevLett.72.3439)

Choose a curvature separation of order \(\min(1,1/(\omega h^3\sqrt N))\) with a sufficiently small multiplier. The trace distance can then be at most \(1/4\), so every collective test between the two equiprobable curvatures has mean error at least \(3/8\). For any estimator, nearest-curvature decoding can err only if its absolute error is at least half the separation. Hence on at least one curvature that event has probability at least \(3/8\). This gives a fixed-scale statistical lower bound even with collective measurement of the independent clocks. The lower bound concerns the statistical term at prescribed scales. The estimator's quadratic geometric bias was bounded separately.

## Exact example

For the unit-curvature example at \(h=1/64\) and gap one, the replay evaluates the de Sitter cosh identity with a rational Taylor enclosure. It bounds the change in proper time relative to flat between \(7s^3\) and \(9s^3\), including both scales. The curved-minus-flat Ramsey mean is negative because the curved proper time is shorter than its flat reference. Its magnitude lies within the same bounds. The quartic coefficient tends to the signed value \(-48\) for this pair. Even \(2^{28}\) independent unit-gap clocks at the larger scale have a total trace-distance upper bound below \(\sqrt{1/8}\) for the flat and unit-curvature inputs. The polynomial identities in the replay verify the linear-bias cancellation and the coefficient \(17\) in the statistical error amplification.

Run from the repository root.

~~~sh
python3 experiments/quantum-geometry/ramsey-timelike-curvature/ch39-ramsey-timelike-curvature.py
~~~
