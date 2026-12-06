# Soft TT recoil at strict staggered CFL

The one-scalar, one-TT part of the first-order cubic response has a logarithmic infrared divergence for a moving scalar. Strict CFL excludes exact resonance. The number-transfer detuning still vanishes linearly as the emitted TT momentum tends to zero. The finite-duration response is infrared finite and its squared norm grows with twice the logarithmic coefficient of the first-order primitive. [Research issue #1455](https://github.com/the-omega-institute/trureturing-experiments/issues/1455) · [Cubic Fock coupling #1447](https://github.com/the-omega-institute/trureturing-experiments/issues/1447) · [Staggered TT mode](../staggered-tt-quantum/README.md)

## Normalization and transfer

Use the massless scalar and TT oscillators at fixed \(\tau,a_i>0\), with \(\sum_i(\tau/a_i)^2<1\). Let \(p\) be physical momentum, and write
\[
 \theta_p=2\arcsin\sqrt{\sum_i(\tau/a_i)^2\sin^2(a_i p_i/2)},\qquad
 \nu_p^2=\frac{\tau}{2\sin\theta_p}.
\]
In a box of physical volume \(\mathcal V\), the oscillator coefficient in each field is \(\nu_p/\sqrt{\mathcal V}\). Use the cell-weighted spatial sum for the interaction \(V\). Equivalently, multiply a spatial average by \(\mathcal V\) when using these same fields. All coefficients below are per unit kick coupling in \(U_\kappa=U_0 e^{-i\kappa V}\). With a kick \(e^{-i\kappa\tau V}\), the norms squared per unit \(\kappa^2\) acquire a factor \(\tau^2\).

Take one scalar at \(p\ne0\) and no TT quanta. Project the output onto one scalar at \(q=p-k\) and one TT quantum at \(k\), with unit tensor polarization \(\epsilon_\lambda(k)\). The two Wick placements cancel the overall \(1/2\) in \(V\). The spatial matrix element is
\[
 \frac{M_\lambda(p,k)}{\sqrt{\mathcal V}},\qquad
 M_\lambda=\nu_p\nu_q\nu_k\,\epsilon_\lambda(k)^*:(B\otimes B),\qquad
 B_i=\frac{\sin(a_i(p_i+q_i)/2)}{a_i}.
\]
The improvement in the source has zero TT projection. Physical-position Fourier phases account for staggered components. Momenta on the torus can be locally unwrapped to evaluate this formula. Write
\(\delta(p,k)=\theta_k+\theta_q-\theta_p\). The first-order primitive divides the vertex by \(e^{i\delta}-1\). The first-order \(N\)-step vector multiplies that primitive by \(e^{iN\delta}-1\). [Staggered source and half-grid phases](../staggered-point-split-source/README.md)

## Infrared coefficient

At \(k=r n\) with \(r>0\) and \(n\in S^2\), put \(b_i=\sin(a_i p_i)/a_i\) and \(v=\nabla_p\theta_p/\tau=\tau b/\sin\theta_p\). The strict-shell inequality gives \(|v|<1\) at fixed nonzero \(p\). Thus
\[
 \delta(p,rn)=\tau r(1-v\cdot n)+O(r^2)>0
\]
for sufficiently small \(r\) in every direction. In three spatial dimensions the torus minus \(k=0,p\) is connected. The strict triad exclusion in #1447 implies that \(\delta\) cannot cross zero there, so \(0<\delta<2\pi\) away from these endpoints. Near zero, \(\nu_k^2=1/(2r)+O(r)\) and \(B=b+O(r)\). Summing over both orthonormal TT polarizations gives the squared screen norm \(|b-(b\cdot n)n|^4/2\) at leading order. [Strict mean stress and velocity](../strict-mean-stress/README.md)

In the infinite-volume measure \(d^3k/(2\pi)^3\), the contribution to the primitive norm squared from \(|k|>\varepsilon\) is \(L(p)\log(1/\varepsilon)+O(1)\), where
\[
 L(p)=\frac{\nu_p^4}{4\tau^2(2\pi)^3}
 \int_{S^2}\frac{|b-(b\cdot n)n|^4}{(1-v\cdot n)^2}\,d\Omega .
\]
The radial density is its leading angular function times \(dr/r\), with an integrable \(O(1)\,dr\) remainder uniform in angle. A soft-energy weight proportional to \(\theta_k/\tau\) makes the infrared part integrable. The coefficient is positive whenever \(b\ne0\). At the stationary characters with every \(a_i p_i\) equal to \(0\) or \(\pi\) modulo \(2\pi\), \(b=0\) and \(B=O(r)\). The primitive amplitude is then \(O(r^{1/2})\), and its squared norm is finite at this endpoint.

The outgoing-scalar endpoint \(q\to0\) also has positive detuning of order \(|q|\) by the same expansion about \(p\). There \(B\) tends to \(s(p)/2\), where \(s_i(p)=2\sin(a_i p_i/2)/a_i\) is the staggered spatial covector. This is longitudinal relative to the limiting TT momentum \(k=p\). Consequently the transverse part of \(B\) is \(O(|q|)\). The TT coupling starts at \(O(|q|^2)\), yielding a primitive amplitude \(O(|q|^{1/2})\) even with the soft scalar oscillator factor and the detuning. The remaining compact region contributes a bounded term.

## Duration and normalized input states

For every finite \(N\), the factor \(e^{iN\delta}-1\) vanishes at \(k=0\), making the projected vector infrared finite. In the soft region the radial leading term is multiplied by \(2(1-\cos N\delta)\). The change of variable \(u=\delta(p,rn)\) gives \(dr/r=du/u+O(1)\,du\), uniformly in angle, since \(\partial_r\delta\) is bounded below there. The integral of \((1-\cos Nu)/u\) up to a positive fixed upper limit is \(\log N+O(1)\). The squared norm of the projected \(N\)-step vector is therefore \(2L(p)\log N+O(1)\).

With normalized input wavefunction \(\psi(p)\) supported in a compact subset of the nonzero momenta, the outgoing pair has total momentum \(p\). Distinct total momenta are orthogonal in the norm integral. Both coefficients then average against \(|\psi(p)|^2d^3p/(2\pi)^3\), and the remainders are uniform on the support. Alternatively, normalized momentum eigenstates on nearest grids in fixed-aspect periodic boxes have squared primitive norm \(L(p)\log L_{\rm box}+O(1)\) for fixed \(p\), where \(L_{\rm box}\) is the common length scale. After rescaling to fixed momentum cells, the leading integrand is homogeneous of degree \(-3\) with a smooth angular coefficient. Replacing its value at each grid point by the integral over its cell incurs an error of order \(|k|^{-4}\) in the rescaled coordinates, summable away from the origin. This gives the same logarithmic coefficient as the radial integral. The denominator vanishes only in the growing-box limit. The fixed-box bound in #1447 holds for every time.

This calculation uses the projected first-order vector with scalar recoil. The finite soft-energy weight also occurs in a prescribed scalar-source dressing. A nonperturbative dressed state for mobile quantum matter remains open. [Prescribed-source dressing](../centered-quantized-source/README.md)

## Quantitative replay

For \(\tau=1,a_i=2\) and \(p=(\pi/4,0,0)\) in physical units, \(\sin^2\theta_p=7/16\), \(|v|^2=4/7\), and \(L(p)=J(2/\sqrt7)/(448\pi^2)\). The angular factor has the stable representation
\[
 J(u)=\int_{-1}^1\frac{(1-t^2)^2}{(1-ut)^2}\,dt
 =16\sum_{m\ge0}\frac{u^{2m}}{(2m+3)(2m+5)} .
\]
For \(0<u<1\) its closed form is
\[
 J(u)=\frac{8u-16u^3/3+4(u^2-1)\log((1+u)/(1-u))}{u^5}.
\]
This follows by substituting \(1-ut\) in the integral. The series follows by expanding the denominator and integrating each even power. It also gives \(J(0)=16/15\) and \(J(1)=8/3\). The replay brackets the series by rational numbers at \(u^2=4/7\), checks the closed form and angular quadrature, and integrates the actual lattice transfer over shrinking radial octaves. It compares late-time radial slopes to \(2L(p)\) and checks the stationary mode \(p=(\pi/2,0,0)\) and the soft outgoing-scalar endpoint. The radial diagnostics use midpoint quadrature with the stated tolerances in the script.

~~~sh
python3 experiments/quantum-geometry/staggered-soft-tt/ch39-staggered-soft-tt.py
~~~
