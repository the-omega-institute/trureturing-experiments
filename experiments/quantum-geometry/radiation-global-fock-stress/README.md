# Global stress reconstruction in the conformal vacuum representation

Consider the massless minimally coupled scalar on the four-dimensional flat radiation background \(g_0=(At)^2(-dt^2+dx^2)\), with \(A>0\) and \(t>0\). Compare two centered quasifree Hadamard states normal in the Fock representation of the conformal vacuum. Fix an onset \(s_*>0\) and observe comoving energy at \(X_n=(T_n,0)\), where \(T_n\) increases to infinity. For each \(n\), use all smooth compact conformal metric directions supported in \((s_*,T_n)\times\mathbb R^3\) with common incoming state transport for each trial. Equality of their mixed second amplitude derivatives at every \(X_n\) implies equality of the full background states. Equality of comoving energy under all sufficiently small finite pulses implies the same conclusion. The proof uses normality with no energy moment bound. [Single-event energy and its exact kernel](https://github.com/the-omega-institute/trureturing-experiments/blob/d109f6726af673cf29879dda5a8ee315de873ba7/experiments/quantum-geometry/radiation-constant-cross-stress/README.md)

## Nesting the finite cones

Let \(W\) be the smooth symmetric physical covariance difference. The one-event result gives \(W(Y,Z)=h_n(Y)+h_n(Z)\) on the product of the truncated past cone of \(X_n\) with itself. On an overlap the diagonal identity \(2h_n(Y)=W(Y,Y)\) fixes the same \(h_n\) for both deadlines. The cones are nested and their union is the whole region \(t>s_*\). Every pair of points there lies in a common cone. Thus
\[
 W(Y,Z)=h(Y)+h(Z),\qquad h(Y)=\tfrac12 W(Y,Y).
\]
The function \(h\) solves the physical wave equation after onset, as follows by fixing the other covariance argument. The scaled covariance difference \(C(Y,Z)=a_0(t)a_0(u)W(Y,Z)\) is smooth and free in both slots.

## Expanding spatial averages

Fix a time \(s>s_*\) and a real smooth compact test \(\psi\) on \(\mathbb R^3\) with integral one. Let \(\psi_R(x)=R^{-3}\psi(x/R)\), and write \(B_R=\chi(s,\psi_R)\) for the averaged conformal field. The vacuum one-particle vector for this observable has momentum wave function \(f_R(k)=(2|k|)^{-1/2}e^{is|k|}\widehat\psi(Rk)\), with a unitary Fourier convention. In particular
\[
 \|f_R\|_2^2=\frac{1}{2R^2}\int_{\mathbb R^3}
               \frac{|\widehat\psi(k)|^2}{|k|}\,dk .
\]
These slice smearings define Weyl operators in the ordinary free-field representation by the Cauchy-data isomorphism. The standard Fock Weyl representation is strongly continuous in the one-particle norm. For example, on exponential vectors its matrix elements and translated vectors converge as \(f_R\to0\), and unitarity extends this to all vectors. Therefore \(e^{iB_R}\to I\) strongly. Every normal state in this representation gives expectations tending to one, by convergence against trace-class densities and the uniform operator bound. For each centered quasifree state the expectation is \(\exp(-\langle B_R^2\rangle/2)\), hence \(\langle B_R^2\rangle\to0\). [Weyl representations and quasifree states](https://arxiv.org/abs/1904.04051)

At this slice abbreviate \(H(x)=h(s,x)\), \(a=a_0(s)\), and let \(H_R=\int H\psi_R\). The difference of the equal-time variances of \(B_R\) is \(2a^2H_R\), so \(H_R\to0\). For any fixed real compact smooth \(g\), the difference of the symmetric covariances of \(B_R\) and \(\chi(s,g)\) is
\[
 a^2\left[\int H g+H_R\int g\right].
\]
In each state its absolute covariance is bounded by the product of the standard deviations of the two smeared fields. The fixed-field variance is finite and the variance of \(B_R\) tends to zero. The difference therefore tends to zero. It follows that \(\int H g=0\) for every such \(g\), and smoothness gives \(h(s,\cdot)=0\). This works on every slice after onset, so \(C=0\) there. Its two separate free Cauchy evolutions, in either time direction on the background \(t>0\), extend the equality to the whole spacetime. The commutator is the same for both states. Their common covariance determines the centered quasifree state on the Weyl algebra.

## A rate with a finite conformal Hamiltonian expectation

For a density matrix \(\rho\) in the vacuum Fock space set \(E=\operatorname{Tr}[\rho\,d\Gamma(|k|)]\). If \(E<\infty\), sectorwise Cauchy–Schwarz in the annihilated momentum gives
\[
 \|a(f_R)\sqrt\rho\|_{\mathrm{HS}}
 \le \|f_R/|k|^{1/2}\|_2\,E^{1/2}.
\]
The creation estimate follows by the canonical commutator. Thus \(\sqrt{\langle B_R^2\rangle}\le 2\|f_R/|k|^{1/2}\|_2\,E^{1/2}+\|f_R\|_2\). The integral for \(\|f_R/|k|^{1/2}\|_2^2\) has weight \(|k|^{-2}\), so its value is a constant times \(R^{-1}\) in three dimensions. Hence \(\sqrt{\langle B_R^2\rangle}\le c_\psi(R^{-1/2}E^{1/2}+R^{-1})\). This rate concerns only the expanding average used to eliminate the constant slot. The result uses the vacuum Fock representation and centered quasifree states, independently of a homogeneous infinite-volume matter background.

## Replay

The replay checks the volume and multiplier scaling and both average cancellation identities in exact rational fixtures. The proof above supplies the normal-state strong limit and its use for the full free field.

`python3 ch39-radiation-global-fock-stress.py stress.md`
