# Pure radiation pairs on one fixed background and at one Wick slope

Fix a late start \(\eta_0>0\) and the minimally coupled massless scalar with the same flat continuum radiation prescription as in the pure infrared experiment. A single choice of \(A\), a classical conformal radiation constant and a positive Wick slope \(D_*\) works for all finite observation deadlines. For every \(\eta_0<i<s_*<T\), one can choose distinct centered homogeneous isotropic pure Hadamard states with equal modewise energy spectra within the pair. Both states have the prescribed geometry \(a(t)=At\) and the same Wick profile \(D_*t-\gamma/t^2\) for \(t\ge\eta_0\). Their causal metric and local Weyl observations agree through \(T\). They can be chosen arbitrarily close to the unrotated reference that fixes \(A\) and \(D_*\), in weighted radial covariance moments. [Unrotated reference and energy convention](https://github.com/the-omega-institute/trureturing-experiments/blob/4524362b2971de8ba6f0ac5e77aae3be58abdd20/experiments/quantum-geometry/radiation-pure-infrared-anomaly/README.md)

## Three parameters on the unrotated family

Choose an earlier cutoff \(0<\eta_b<\eta_0\). Let \(f_*\) be the strictly positive unrotated pure reference tuned at this cutoff. In the notation of its construction \(f_*=\lambda f_0+f_F+\mu_* k^2 f_0\), with \(\lambda f_0+f_F\ge0\), \(\mu_*>0\), and \(f_*(0)>0\). The even function \(f_0\) is strictly positive and its inverse Fourier transform has compact support in \((-\eta_b,\eta_b)\). Set
\[
 f_x(k)=f_*(k)+(x_0+x_1 k^2+x_2 k^4)f_0(k),\qquad x\in\mathbb R^3.
\]
All three directions in \(t\mapsto 2\int f_x(k)\cos(2kt)\,dk\) have compact support before the common late start. Multiplying \(f_0\) by \(k^2\) or \(k^4\) differentiates the compactly supported inverse transform and preserves its support. Thus the full affine family has \(J_x''(t)=-6\gamma/t^4\) for \(t\ge \eta_b\). All its members have finite spectral moments and, on a parameter neighborhood of zero, are uniformly positive on a fixed neighborhood of \(k=0\). The formulas below allow signed \(f_x\) at larger \(k\).

Write \(A_0=\mathfrak h k\), \(d_x=f_x/k^2\), and \(S_x=\sqrt{A_0^2+d_x^2/4}\). Use the unrotated normalization map \(F_0(x)=(D_0(x),C_0(x),E_0(x))\) given by
\[
 \begin{split}
 D_0(x)&=\pi f_x(0)/2,\\
 C_0(x)&=\int_0^\infty\left[S_x-A_0-\frac{f_x(0)}{2k^2}\right]\,dk,\\
 E_0(x)&=\int_0^\infty k^2(S_x-A_0)\,dk .
 \end{split}
\]
Here \(C_0\) is the affine intercept of the late Wick profile, while \(E_0\) is the integrated conformal quantum energy relative to vacuum. To justify \(C^1\) regularity in all three parameters, write the low-frequency intercept integrand as \(S_x-d_x/2-A_0+(f_x(k)-f_x(0))/(2k^2)\). For positive \(d_x\asymp k^{-2}\), \(S_x-d_x/2=O(k^4)\) and \(\partial_d(\sqrt{A_0^2+d^2/4}-d/2)=O(k^6)\) uniformly near the reference. The latter follows directly by rationalizing \(1-d/(2S_x)\). Multiplication by \(\partial_{x_j}d_x= k^{2j-2} f_0(k)\) is then integrable at zero. The other summand is bounded using even \(C^2\) regularity. At positive momentum the square root has derivative in \(d_x\) of modulus at most \(1/2\), and the directions have the required high-frequency moments. These estimates justify differentiating the intercept and energy under the integral and give continuous derivatives.

The first row of \(DF_0(0)\) is \((\pi f_0(0)/2,0,0)\). The submatrix of the last two rows and last two columns is
\[
 \begin{pmatrix}m_0&m_2\\m_2&m_4\end{pmatrix},
 \qquad
 m_j=\int_0^\infty k^j w(k)\,dk,\qquad
 w(k)=\frac{d_*(k) f_0(k)}{4\sqrt{A_0(k)^2+d_*(k)^2/4}},\quad d_*=f_*/k^2.
\]
Its determinant is \(\frac12\iint(k^2-\ell^2)^2 w(k)w(\ell)\,dk\,d\ell>0\) since \(w\) is strictly positive. Thus \(F_0\) is a local diffeomorphism at zero, where \(F_0(0)=(D_*,0,E_*)\). The directions \(k^2f_0\) and \(k^4f_0\) separate intercept from energy because energy has an extra factor \(k^2\) in its integral. [Compact autocorrelation envelope](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## Keep the three targets after phase correction

Fix \(T\) and choose the displacement \(M\) and nonzero compact odd test \(w_{\rm time}\) as in the all-pass construction, so the paired Wick difference is supported strictly below \(\min(\eta_0,2s_*-T)\). Use that construction with the family \(f_x\). Its Hankel correction is linear in the affine family of second-derivative profiles. With \(n\to\infty\) at fixed \(M\), it therefore gives \(f_{n,x}\to f_x\) in \(C^2\) and in each polynomially weighted radial \(L^1\) norm uniformly over a compact parameter neighborhood of zero. Indeed the construction gives strong convergence on each of the four fixed inputs, and the three parameter coordinates are bounded. [Half-line phase construction](https://github.com/the-omega-institute/trureturing-experiments/blob/b947d73ca183cf81aa787f52f8a4d381c2da6797/experiments/quantum-geometry/radiation-pure-arbitrary-horizon/README.md)

For phase order \(n\) and paired amplitude \(\epsilon\), let \(F_{n,\epsilon}(x)=(D_{n,\epsilon},C_{n,\epsilon},E_{n,\epsilon})(x)\). Use the same three formulas as above with \(f_{n,x}\) and the new half-trace
\[
 S_{n,\epsilon}(k)=
 \sqrt{A_0^2+\frac{f_{n,x}(k)^2}{4k^4}+\epsilon^2 Z_n(k)^2},
\]
where \(Z_n\) is the rapidly decreasing all-pass difference coefficient. The third-order zero of the phase at \(k=0\) ensures the late slope and intercept formulas from the half-line construction. At \(\epsilon=0\) the maps converge uniformly to \(F_0\) on the compact set. For the intercept, the low-frequency neighborhood is uniformly positive and the integrand is bounded there by the sum of \(A_0\) and a fixed \(C^2\) bound. The integral over a sufficiently short initial interval is uniformly small. On its complement the square root is Lipschitz in \(f/(2k^2)\), so the convergence follows from the uniform spectral estimates. For the energy use \(|E_{n,0}(x)-E_0(x)|\le\|f_{n,x}-f_x\|_1/2\). At each fixed \(n\), the changes in intercept and energy due to \(\epsilon\) are bounded respectively by \(|\epsilon|\int|Z_n|\) and \(|\epsilon|\int k^2|Z_n|\). All perturbed maps are continuous by the same bounds.

Let \(y_*=(D_*,0,E_*)\). Choose a closed Euclidean ball \(B\) of radius \(r>0\) about \(y_*\) inside the local image of \(F_0\). Fix \(n\) large and then \(\epsilon\ne0\) small enough that
\[
 \sup_{y\in B}\|F_{n,\epsilon}(F_0^{-1}(y))-y\|<r.
\]
Apply the frozen theorem `D5/S3/Topology/EqualWeightDesign/NearIdentityZero.exists_zero_of_boundary_close` to \(y\mapsto F_{n,\epsilon}(F_0^{-1}(y_*+y))-y_*\) on the ball centered at zero. Equivalently, the continuous map \(y\mapsto y_*+y-F_{n,\epsilon}(F_0^{-1}(y))\) carries \(B\) into itself. Brouwer's theorem gives a fixed point, which yields \(F_{n,\epsilon}(x)=y_*\). [Frozen declaration](https://github.com/the-omega-institute/trureturing/blob/8b1b968f8fa8ee19c756bb3b1ac3acf982f07423/Golden/Frozen/state/D5/S3/Topology/EqualWeightDesign/NearIdentityZero.lean.json)

This fixes the late intercept at zero, the late slope at \(D_*\), and the energy at \(E_*\). The two states share the same energy spectrum by the pointwise equal-radius construction. Matching the *integrated* energy to the single unrotated reference fixes the same \(A\) and the same classical radiation constant for every choice of \(T\). In conformal units the Wick contribution is \(-J'(t)/(2t)+J(t)/(2t^2)=-3\gamma/(2t^4)\). This cancels the geometric vacuum term, leaving the reference constant plus \(E_*\). The pure reference fixes those two constants before a deadline is chosen.

## Approximation and observations

Take successively smaller target balls around \(y_*\), larger \(n\), and positive \(|\epsilon|\) small enough that \(\epsilon Z_n\) tends to zero in weighted \(L^1\) with arbitrarily many moments. This is possible because each fixed \(Z_n\) is rapidly decreasing. The resulting parameters tend to zero by continuity of \(F_0^{-1}\). For the phase correction use \(u_n\to1\) pointwise, \(|u_n|=1\), and uniform bounds \(|u_n(2k)-1|\le C_M k^3\), \(|\operatorname{Re}u_n(2k)-1|\le C_M k^6\) for \(k\le1\). These follow by integrating \(\varphi_n'(\xi)=M(\ell\xi)^2/(1+(\ell\xi)^2)\). The low-frequency pairing estimates and the square-root inequality show \(A_\pm-A_*\) and \(k U_\pm\) converge to zero in every fixed polynomially weighted \(L^1\) norm. For the first convergence, separate the \(S_{n,\epsilon}-f_{n,x}/(2k^2)\) term on the common positive neighborhood. Its pure part is bounded by \(A_0\), and the contribution of \(\epsilon\) there is bounded in \(L^1\) by \(|\epsilon|\int|Z_n|\). The residual real phase is controlled by \(k^6\). For the second convergence the phase contributes \(|f_{n,x}|O(k^2)\) near zero. The differences of energy densities converge by the square-root inequality, so \(k^2(B_\pm-B_*)\) also converges in the same norms. At large momentum the weighted \(L^1\) convergence and the bound \(|u_n|\le1\) apply throughout. These weighted moments are those of the position and energy profiles and of the conformal cross covariance with its regularizing factor of \(k\).

The exact late radiation, purity and Hadamard conditions follow from the positive infrared branch and finite moments, with the same one-particle density and stress normalization as in the phase construction. The signed compact time difference remains nonzero, and it vanishes throughout the sum window and on the exact late half-line. Together with equal energy spectra within the pair, this proves equality of finite causal metric histories and local Weyl restrictions. The observation claims compare the two members of each pair. The exact fixed-reference rigidity at \(T=2s_*\) concerns equality with the unrotated reference itself under the competitor's modewise energy constraint. [Fixed-reference rigidity](https://github.com/the-omega-institute/trureturing-experiments/blob/a434dfeddfe098501553fa0138d287d04d0fd595/experiments/quantum-geometry/radiation-pure-covariance-delay/README.md)

## Replay

Run `python3 -B ch39-radiation-pure-fixed-normalization.py`. The Python companion checks the Jacobian with an exact positive weighted moment fixture and verifies an independent normalization perturbation on a rational target box. The written proof uses Brouwer's theorem for the full three-dimensional map. Supply the pinned phase construction, pure reference and compact-envelope READMEs in that order if the neighboring files have changed.
