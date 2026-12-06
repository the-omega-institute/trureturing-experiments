# Infrared dressing of quantized centered scalar sources

Quantizing the scalar wave against a fixed compact source yields finite Poisson energy. A vacuum-Fock ground vector exists exactly when the source sum vanishes separately on every spatial parity. Two static sources have a square-integrable relative displacement exactly when those eight sums agree. Unequal parity sums also cause a long-time loss of coherence in the vacuum evolution of a superposition of two pinned source alternatives. [Research issue #1366](https://github.com/the-omega-institute/trureturing-experiments/issues/1366) · [Classical scalar wave model](../centered-schrodinger-wave/README.md) · [Static parity flux](../open-static-parity/README.md)

## Quantization and Poisson energy

Use fine spacing \(a>0\), put \(\alpha=(2a)^{-2}\), and work in the coarse Fourier coordinates of each of the eight spatial parities. The one-boson Hilbert space is the direct sum of eight \(L^2(\mathbb T^3,dk/(2\pi)^3)\) spaces. Use the positive Laplacian and frequency
\[
 \lambda(k)=4\alpha\sum_i\sin^2(k_i/2),\qquad
 \omega_c(k)=c\sqrt{\lambda(k)}
\]
for \(c>0\). Let \(f\) be a real, compactly supported source, \(Q_\sigma=\sum_z f_\sigma(z)\) its parity sums, and \(\widehat f_\sigma\) its coarse Fourier transforms. In these conventions the oscillator Hamiltonian is the van Hove Hamiltonian
\[
 H_f=d\Gamma(\omega_c)-a^\dagger(v_f)-a(v_f),
 \qquad v_{f,\sigma}(k)=\sqrt{\frac{gc}{2}}\,\lambda(k)^{-1/4}\widehat f_\sigma(k)
\]
with \(g>0\). This normalization corresponds to the static force \(-\sqrt g\,\langle f,U\rangle\) on a wave field \(U\) with potential energy \(\langle U,LU\rangle/2\) and the kinetic term of wave speed \(c\). The form of the linear creation and annihilation terms is infinitesimally bounded relative to the nonnegative free energy, using \(v_f/\sqrt{\omega_c}\in L^2\) and the annihilation bound. Thus it defines a self-adjoint semibounded form Hamiltonian. [Dereziński, van Hove Hamiltonians](https://doi.org/10.1007/s00023-003-0145-5)

Writing \(\beta_f=v_f/\omega_c=\sqrt{g/(2c)}\,\lambda^{-3/4}\widehat f\), completing the oscillator square gives the infimum
\[
 \inf\sigma(H_f)
  =-\|v_f/\sqrt{\omega_c}\|_2^2
  =-\frac g2\sum_\sigma\int_{\mathbb T^3}
                   \frac{|\widehat f_\sigma(k)|^2}{\lambda(k)}\frac{dk}{(2\pi)^3}
  =-\frac g2\langle f,L^{-1}f\rangle .
\]
The lower bound follows by completing the form square and is approached by infrared-cutoff coherent vectors, with the complementary soft modes in vacuum. The integral is finite since \(\lambda^{-1}\) has only a quadratic pole in three dimensions. A coherent vector displaced by \(\beta_f\) attains the bound when \(\beta_f\in L^2\).

For necessity, split bosonic Fock space at any nonzero momentum cutoff into a hard and a soft tensor factor. The energy infimum is the sum of the corresponding infima. An attaining vector would have to lie in the hard ground subspace, since both shifted Hamiltonians are nonnegative and their sum has expectation zero there. The hard factor is the unique coherent vector with the hard displacement. If \(\|\beta_f\|_2=\infty\), its hard boson number has a Poisson law whose mean tends to infinity as the cutoff goes to zero. The probability of total occupation at most any fixed integer is then zero, since the hard occupation is at most the total. This contradicts normalization in Fock space. The argument uses finite-occupation projections and does not assume finite mean occupation for a putative ground vector.

## Eight infrared charges

At \(k=0\) on parity \(\sigma\), \(\widehat f_\sigma(k)=Q_\sigma+O(|k|)\). Since \(\lambda(k)=\alpha|k|^2+O(|k|^4)\), the squared norm of the displacement is locally integrable if \(Q_\sigma=0\), and has a logarithmic divergence otherwise. A Fock ground vector therefore exists exactly when every \(Q_\sigma=0\). The relative Weyl displacement between two sources \(f_1,f_2\) exists in Fock exactly when every difference \(\Delta Q_\sigma\) vanishes. This relative criterion can hold even for two charged sources whose individual ground fields lie outside vacuum Fock space.

For a cutoff \(|k|\ge\epsilon\) on every coarse torus, define the constant
\[
 A=\frac{g\alpha^{-3/2}}{4\pi^2}\sum_\sigma(\Delta Q_\sigma)^2.
\]
Radial integration about zero on each torus gives
\[
 \|\beta_{f_1}^\epsilon-\beta_{f_2}^\epsilon\|_2^2
 =\frac{A}{c}\log(1/\epsilon)+O(c^{-1}) .
\]
The normalized sphere factor is \(4\pi/(2\pi)^3=1/(2\pi^2)\). The logarithm for the modulus of the overlap of the two cutoff ground vectors has half this coefficient, since the coherent overlap modulus is \(e^{-\|\Delta\beta^\epsilon\|^2/2}\).

The fine-lattice corner amplitudes at momenta \(k=\pi s\), \(s\in\{0,1\}^3\), are the unnormalized Walsh transform \(\sum_\sigma(-1)^{s\cdot\sigma}Q_\sigma\). Its squared norm is eight times the squared norm of the parity sums. Thus the eight charges can also be read as the eight low-energy corners of the fine-grid symbol. Moving one unit source to a different fine parity leaves the total source unchanged and gives \(\sum_\sigma(\Delta Q_\sigma)^2=2\). Moving it by two steps along an axis gives zero in all eight differences.

## Coherence from a common vacuum

Pin a two-level source label and let branch \(j\) drive \(H_{f_j}\), starting the field in the common free Fock vacuum. At each finite time the branch evolves to a coherent field with amplitude \((1-e^{-it\omega_c})\beta_{f_j}\), up to a scalar phase. The factor \(1-e^{-it\omega_c}\) makes the amplitude square integrable at zero even for charged data. This follows by evolving the displaced oscillators after an infrared cutoff and then passing to the limit. The field-dependent phase also converges, since its integrand contains \(|\beta|^2(\omega_c t-\sin(\omega_c t))\).

The modulus \(V_c(t)\) of the multiplier of the source off-diagonal entry is the field overlap,
\[
 -\log V_c(t)=\frac{g}{2c}
   \sum_\sigma\int_{\mathbb T^3}
   \lambda(k)^{-3/2}|\widehat f_{1,\sigma}(k)-\widehat f_{2,\sigma}(k)|^2
   [1-\cos(ct\sqrt{\lambda(k)})]\frac{dk}{(2\pi)^3}.
\]
For \(c|t|\ge2\), this is \((A/c)\log(c|t|)+O(c^{-1})\) when the parity charges differ. To see the logarithm, change to \(q_i=2\sin(k_i/2)\) near zero, where \(\sqrt\lambda=\sqrt\alpha |q|\). The leading integral in each parity is proportional to \(\int_0^{r_0}(1-\cos(c t\sqrt\alpha r))\,dr/r\). After rescaling, the part below radial argument one is bounded, and the integral of \(\cos u/u\) from one to any larger endpoint is bounded by integration by parts. The source and Jacobian remainder is absolutely integrable uniformly in \(t\).

For matching charges, the squared relative displacement is already integrable. The cosine term then tends to zero as \(|t|\to\infty\), by changing to the frequency on the two monotone halves of the first Fourier coordinate and applying the one-dimensional Riemann–Lebesgue lemma. In that case \(V_c(t)\) tends to \(e^{-\|\Delta\beta\|_2^2}>0\). For differing charges, the long-time limit is zero at each fixed \(c\), while the fast-wave limit at each fixed \(t\) is one. More quantitatively, for \(\gamma>0\), taking \(t=e^{\gamma c}/c\) gives \(V_c(t)\to e^{-A\gamma}\). These statements concern the coherence magnitude of the pinned source and the indicated order of limits.

## Reproducible replay

The script verifies the parity and Walsh coefficients exactly. It also compares the infrared norm and finite-time coherence exponent by direct midpoint quadrature on coarse Fourier tori. The fixtures put equal total unit sources either on different parities or at two sites of one parity. The analytic criterion and logarithmic coefficient are given by the estimates above.

The field here is a quantized scalar wave with a fixed external source. Transport of the source and dynamics of relativistic metric degrees of freedom remain open.

~~~sh
python3 experiments/quantum-geometry/centered-quantized-source/ch39-centered-quantized-source.py
~~~
