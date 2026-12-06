# Coherent Ramsey blocks for timelike curvature

In the calibrated timelike interval model, coherent single-pass clocks give a fixed-confidence curvature error of order \(h^2+1/(\omega h^3 N)\) for \(N\) total clock passages. The same model gives a matching fixed-scale lower bound for the statistical term with arbitrary coherent preparation and readout. The paths, phase reference, gap bound and proper-time phase evolution are model inputs. [Research issue #1213](https://github.com/the-omega-institute/trureturing-experiments/issues/1213) · [Independent-clock model](../ramsey-timelike-curvature/README.md)

## Coherent phase readout with a finite clock count

For one of the twenty direction pairs at scale \(s=h\) or \(s=h/2\), let \(\tau\) be the proper time and \(\tau_0\) its flat reference. Write \(\theta=\omega(\tau-\tau_0)\). The uniform short-interval expansion gives \(|\theta|\le\pi/6\) for all forty settings at sufficiently small \(h\) and fixed gap \(\omega>0\).

Prepare \(m\) clocks in \((|0\rangle^{\otimes m}+|1\rangle^{\otimes m})/\sqrt2\) and send each clock once along that setting's geodesic. Subtract the calibrated phase \(m\omega\tau_0\). The remaining relative phase is \(-m\theta\). Within the two-dimensional subspace spanned by the all-zero and all-one vectors, measure the logical Pauli \(X\) and signed \(Y\) on independent blocks. Their means are \(\cos(m\theta)\) and \(\sin(m\theta)\). This requires a phase reference and coherent preparation and readout across the block. The use of powers of two with both quadratures follows the phase estimation methods of Higgins et al. and Kimmel, Low and Yoder. [Higgins et al.](https://arxiv.org/abs/0709.2996) · [Kimmel, Low and Yoder](https://arxiv.org/abs/1502.02677)

At each setting use block sizes \(m_j=2^j\), \(0\le j\le J\), with \(32(B+J-j)\) independent blocks per quadrature. Choose a positive integer \(B\) such that \(160e^{-B}/(1-e^{-1})\le\delta\), where \(\delta\) is the desired total failure probability. Hoeffding gives a chance at most \(2e^{-(B+J-j)}\) that either specified quadrature differs from its mean by more than \(1/4\). Union over both quadratures, forty settings and all stages bounds total failure by \(\delta\). On the good event each estimated planar vector lies within \(\sqrt2/4\) of its true unit vector. It has positive dot product with the true vector, and the distance from that vector to the estimated ray is at most \(\sqrt2/4\). Its circular angle is therefore accurate within \(\pi/6\).

Use the principal angle at \(j=0\). At each later stage, take the phase lift of the measured circular angle closest to twice the preceding unwrapped angle. If the preceding angle is accurate within \(\pi/6\), the lift within \(\pi/6\) of \(2^j\theta\) is within \(\pi/2\) of the prediction. Distinct lifts are separated by \(2\pi\), so the closest lift is unique on the good event. Induction bounds the final error after division by \(2^J\) by \(\pi/(6\cdot2^J)\). The exact clock count at one setting is
\[
  64\sum_{j=0}^J (B+J-j)2^j
    =64\left[(2B+2)2^J-(B+J+2)\right].
\]
For fixed confidence this is proportional to the largest block size. The counts are integers and include both quadrature measurements. At a fixed common confidence and total budget \(N\), choosing the largest affordable \(J\) across forty settings gives \(2^J\) proportional to \(N\) for all sufficiently large \(N\).

## Curvature bound and fixed-scale comparison

Recover proper time as \(\tau_0+\widehat\theta/\omega\) and clip to \([0,Cs]\), where \(Cs\) bounds the actual proper time. The absolute error in the squared proper time is at most \(2Cs\pi/(6\omega2^J)\). Define \(q(s)=3(\widehat\tau^2+s^2\eta(w-v,w-v))/s^4\) as in the finite fan. Each statistical error is at most \(C\pi/(\omega2^J s^3)\). The combination \(2q(h/2)-q(h)\) has statistical error at most \(17C\pi/(\omega2^Jh^3)\) and geometric bias \(O(h^2)\). Multiply the sum of these two bounds by \(27/32\), the infinity norm of the inverse design, for the component bound. At fixed gap and confidence, \(h\) of order \(N^{-1/5}\) gives \(O(N^{-2/5})\) for this two-scale estimator.

For a lower bound, compare two curvatures in the marked constant-curvature family used for independent clocks. Each of the same forty settings has \(|\tau(\kappa_1)-\tau(\kappa_0)|\le C_0 h^3|\kappa_1-\kappa_0|\). Allow arbitrary input entanglement, ancillas and final joint readout. Parameter-independent operations may also be interleaved with the single-pass phase queries. The possible settings and their Hamiltonians are supplied identically under both hypotheses. The transcript may select a classical setting, and the stipulated clock phase channel is the sole curvature-dependent output of a query. For a Hamiltonian with spectral diameter at most \(\omega\), subtract its spectral midpoint. The difference of the two proper-time unitaries in operator norm is at most \(\omega|\tau(\kappa_1)-\tau(\kappa_0)|/2\). The same holds after extension by the identity on the ancillas. The triangle inequality for \(U\rho U^*-V\rho V^*\) shows that this norm bounds the trace distance of the two query outputs on any shared input.

Replace the queries one at a time from one curvature to the other. Contractivity after each replacement and the triangle inequality give a final trace distance at most \(C_0\omega h^3N|\kappa_1-\kappa_0|/2\). The argument also permits classical setting selection within the prescribed fan based on earlier readings because the single-query bound is uniform across settings. A separation of order \(\min(1,1/(\omega h^3N))\) with a sufficiently small constant gives trace distance at most \(1/4\). The two-point test then forces at least one curvature to have estimation error at least half that separation with probability at least \(3/8\). The lower bound isolates statistical resolution at the prescribed scales. The quadratic geometric bias enters the upper bound.

## Exact replay

Use the de Sitter pair from the independent-clock example at \(h=1/64\), gap one. At scale \(s\) the curved phase lies between \(-9s^3\) and \(-7s^3\). A block of size \(2^{16}\) at \(h\), or \(2^{19}\) at \(h/2\), separates flat and unit-curvature outputs by trace distance above \(3/4\). The single-block phase magnitude is then between \(7/4\) and \(9/4\), and its trace distance from the flat pure output is the sine of half that magnitude.

The replay independently runs the exact proper-time enclosure at both scales. It verifies the clock count and runs the nearest-lift decoder on rational circular angles within the accepted error envelope. The principal angle of the largest block is aliased at both scales, and on the smaller scale its sign is reversed. The decoded phase encloses the correct negative sign at both scales. The replay uses synthetic angle perturbations within the proof's good event. The clock measurement statistics enter through the analytic Hoeffding bound.

Run from the repository root.

~~~sh
python3 experiments/quantum-geometry/ramsey-coherent-curvature/ch39-ramsey-coherent-curvature.py
~~~
