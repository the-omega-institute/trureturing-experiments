# The free quadratic reference dressing and its spacelike term

For the retuned flat Gaussian state, the first quadratic term of the material-coordinate matter smear defines a normally ordered free composite field after spacetime smearing. As an isolated term in the spatial-shear gauge, it has a spacelike commutator contribution. Its origin is the inverse kinetic matrix after solving the gravitational shift. [Quadratic reference dressing](https://github.com/the-omega-institute/trureturing-experiments/pull/1575) · [Free state](https://github.com/the-omega-institute/trureturing-experiments/pull/1587) · [Research issue #1588](https://github.com/the-omega-institute/trureturing-experiments/issues/1588)

## Spacetime smearing in the free representation

Write \(\zeta^A=(\theta,\pi^1,\pi^2,\pi^3)\) for the bare reference displacements in the gauges used to eliminate lapse and shift. Use one real component \(\Phi\) of the matter doublet. The isolated quadratic term of \(O_f\) is \(-\int f(x)D(x)\,d^4x\), where \(D=:\zeta^A\partial_A\Phi:\). The two free sectors are independent at the zero-matter reference state.

For a smooth compact spacetime test \(f\), the vacuum two-particle kernel contains \(\widehat f(\omega_i(\mathbf k)+\Omega_j(\mathbf q),\mathbf k+\mathbf q)\), multiplied by reference and differentiated matter mode coefficients. The reference covariance is bounded by \(O(|\mathbf k|^{-2})\) near zero and polynomially at infinity. The differentiated matter covariance is bounded near zero and polynomial at infinity. At sufficiently large momenta the positive frequencies of both sectors are bounded below by \(c|\mathbf k|\) or \(c|\mathbf q|\) for some common \(c>0\), from their positive high-frequency kinetic and potential limits. Therefore the Schwartz decay in the sum of the two positive energies controls the integral when either momentum is large, including cancellation of the spatial momenta. The small-momentum covariance is integrable in three dimensions. This gives a finite squared norm for the vacuum two-particle vector.

The normally ordered terms also act on the dense finite-particle core with smooth compact momentum wavefunctions supported away from zero. In mixed creation and annihilation terms, the annihilated momenta are bounded on each such input, so the Fourier test controls the created large momenta by the same positive-frequency bounds. The infrared estimates control the created small momenta. Real smearing gives a symmetric operator on this core. This constructs a smeared free composite field.

## The inverse rod kinetic matrix

Use \(M_P^2=1/(8\pi G)\). At \(k=|\mathbf k|>0\), the two transverse rod coefficients are \(r_k=\eta x/(1+x)\), where \(x=M_P^2k^2/(2\eta)\). Their inverse coefficient is \(1/\eta+2/(M_P^2k^2)\). In the scalar longitudinal metric–rod block, put \(y=M_P^2 k^2/\eta\). The curvature entry and the determinant are
\[
 K_{\zeta\zeta}=\frac{M_P^2(12+8y)}{1+2y},\qquad
 \det K_{\zeta,\chi}=\frac{8\eta M_P^2y}{1+2y}.
\]
The longitudinal rod inverse coefficient is \(1/\eta+3/(2M_P^2k^2)\). The canonical relation \([q,p]=iI\) gives \([q,\dot q]=iK^{-1}\) at equal time. Terms linear in velocity leave this relation unchanged because \([q,q]=0\).

Writing the transverse and longitudinal projectors in Cartesian rod coordinates, the multiplier of \([\pi_i(t,x),\partial_t\pi_j(t,y)]/i\) is
\[
 \frac{\delta_{ij}}{\eta}
 +\frac{1}{M_P^2}\left(\frac{2\delta_{ij}}{k^2}
                           -\frac{k_i k_j}{2k^4}\right).
\]
The first term is a contact distribution. With \(r=|x-y|>0,\ \hat r=(x-y)/r\), the rest gives
\[
 \frac{7\delta_{ij}+\hat r_i\hat r_j}{16\pi M_P^2r}.
\]
This follows from the kernels \(1/(4\pi r)\) for \((-\Delta)^{-1}\) and \(-r/(8\pi)\) for \((-\Delta)^{-2}\), using two derivatives in the second term. In the same gauge the clock inverse multiplier is \(1/\eta+1/(M_P^2k^2)\).

## A separated matrix element

Take disjoint compact spatial test supports with strictly positive separation on one time slice. Let the independent matter sector be in a coherent state whose classical Klein–Gordon doublet data have zero time derivative and a common nonzero spatial gradient of the observed component on both supports. Such data can be made smooth and compact by a cutoff equal to one near the supports. The free matter Weyl displacement conjugates each spacetime-smeared dressing to itself plus a linear reference field smeared against the classical matter gradient. Use weak commutators, paired as differences of inner products of the separately smeared vectors. For example, first apply smooth momentum cutoffs to the two independent fields. After conjugation, the two-particle vacuum terms converge by the integral bound above. The linear terms converge by free smearing with the smooth limit of the classical profile. The one- and two-particle terms are orthogonal. Subtract the vacuum matrix element of \([D(t,x),D(t',y)]\) from its coherent-state matrix element. In the spacelike product region the difference is
\[
 \partial_A\Phi_{\rm cl}(t,x)\,\partial_B\Phi_{\rm cl}(t',y)
       [\zeta^A(t,x),\zeta^B(t',y)] .
\]
The other coherent terms have a single matter field and their vacuum expectation is zero. Only the linear reference commutator remains, so this step never restricts a composite field to an equal-time product. At equal times the differentiated expression in \(t'\) retains the rod inverse kernel because \([\zeta^A,\zeta^B]=0\) on the slice and the classical time derivative is zero there. For a gradient along the first rod direction, the kernel is strictly positive after division by \(i\) on the separated supports. Positive spatial smears give a nonzero derivative. With those spatial smears, the differentiated reference commutator is continuous in the time variables by the polynomial Fourier bounds. Small spacetime neighborhoods of the two supports remain spacelike. The isolated quadratic dressing therefore has a nonzero spacelike matrix element as a smeared distribution.

This result uses the bare displacements of one fixed reduction and a single quadratic term. The full nonlinear relational functional has the classical covariant source condition, and constructing its interacting quantum commutator remains open. [Classical relational Peierls pairing](https://github.com/the-omega-institute/trureturing-experiments/pull/1585)

~~~sh
python3 ch39-aether-wick-dressing.py
~~~
