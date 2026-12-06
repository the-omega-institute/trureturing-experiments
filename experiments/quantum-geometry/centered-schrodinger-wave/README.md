# The Poisson limit of a centered Schrödinger–wave model

At fixed spatial lattice spacing, a supplied dynamical scalar potential approaches the centered Schrödinger–Poisson model on every finite time interval as its wave parameter \(c\) tends to infinity. Matched potential data and the parity-wise matter current give a sharp potential error of order \(c^{-2}\), in spatial supremum norm for the potential and square norm for the matter amplitude. [Research issue #1361](https://github.com/the-omega-institute/trureturing-experiments/issues/1361) · [Centered Schrödinger–Poisson model](../centered-schrodinger-poisson/README.md)

## Equations and matched data

Use continuous time, uniform fine spatial spacing \(a>0\) on the open three-dimensional lattice, \(L=-\sum_iD_i^2\) for the centered spatial Laplacian, and coupling \(g>0\). For \(c\ge1\) solve
\[
 i\dot\psi_c=L\psi_c-gU_c\psi_c,\qquad
 c^{-2}\ddot U_c+L U_c=\rho_c=|\psi_c|^2 .
\]
On each spatial parity the operator is nearest-neighbor on coarse integer coordinates, with coefficient \(\alpha=(2a)^{-2}\). Denote its bounded decaying Green convolution by \(G=L^{-1}\), used here from \(\ell^1\) to \(\ell^\infty\). The initial matter amplitude \(\psi_0\in\ell^2\) is fixed. Take \(U_c(0)=G|\psi_0|^2\) and \(\dot U_c(0)=G\dot\rho_c(0)\). The second datum is independent of \(c\) and can be computed from \(\psi_0\) by the continuity equation below. Let \(\psi\) solve the instantaneous model with the same \(\psi_0\) and \(U=G|\psi|^2\).

For each fixed \(c\), the equations are a locally Lipschitz system on \(\ell^2\times\ell^\infty\times\ell^\infty\) for the matter, real potential and its real time derivative. The matter norm is preserved because its generator has a real potential and a self-adjoint kinetic term. The potential solves a linear equation with bounded operators on \(\ell^\infty\) and forcing bounded by that fixed matter norm. These bounds extend the solution to all finite times. The two models preserve the separate matter norms of the eight spatial parities.

## The matter current controls the lower frequencies

On one coarse parity grid label a bond by \(z,i\), from \(z\) to \(z+e_i\). Its matter current and continuity equation are
\[
 J_i(z)=2\alpha\,\mathrm{Im}\!\left(\overline{\psi_c(z)}\,\psi_c(z+e_i)\right),\qquad
 \dot\rho_c(z)=-\sum_i[J_i(z)-J_i(z-e_i)] .
\]
The real potential cancels in differentiating \(|\psi_c|^2\). Each \(J_i\) is in \(\ell^1\) by Cauchy–Schwarz. Its first time derivative is bounded there by a constant times \(\|\psi_c\|_2\|\dot\psi_c\|_2\). The second derivative is bounded by a constant times \(\|\dot\psi_c\|_2^2+\|\psi_c\|_2\|\ddot\psi_c\|_2\).

The coarse Fourier symbol is \(\lambda(k)=4\alpha\sum_i\sin^2(k_i/2)\), comparable to \(|k|^2\) near its unique zero. The Fourier transform of \(\ddot\rho_c\) is a sum of \(-(1-e^{-ik_i})\widehat{\dot J_i}\). Hence it vanishes to first order uniformly with a coefficient bounded by the sum of the \(\ell^1\) current derivative norms. The same estimate for \(\rho_c^{(3)}\) uses the second current derivative.

Write \(E_c=U_c-G\rho_c\) for the deviation from the Poisson field of the actual matter density. It solves \(\ddot E_c+c^2L E_c=-G\ddot\rho_c\) with zero initial field and velocity. Fourier inversion gives
\[
 \widehat E_c(t,k)=-\frac1c\int_0^t
   \frac{\sin(c(t-s)\sqrt{\lambda(k)})}{\lambda(k)^{3/2}}
   \widehat{\ddot\rho_c}(s,k)\,ds .
\]
This integral defines the bounded solution by inversion, since \(\lambda^{-3/2}(1-e^{-ik_i})\) is integrable in dimension three. It has growth \(O(|k|^{-2})\) near zero. The formula yields
\[
 \|E_c(t)\|_\infty
 \le \frac{C}{c}\int_0^t(1+\|U_c(s)\|_\infty)\,ds ,
\]
using the Schrödinger equation to bound \(\|\dot\psi_c\|_2\). The instantaneous term \(G\rho_c\) is bounded uniformly because \(\|\rho_c\|_1=\|\psi_0\|_2^2\). Gronwall thus gives a uniform bound for \(U_c\) and then \(\dot\psi_c\) on every \([0,T]\). Differentiating the formula once removes \(1/(c\sqrt\lambda)\) and leaves a cosine times \(\lambda^{-1}\widehat{\ddot\rho_c}\). This bounds \(\dot U_c\) uniformly, using integrability of \(\lambda^{-1}\), the already bounded currents and \(\dot U_c=G\dot\rho_c+\dot E_c\). The differentiated Schrödinger equation now bounds \(\ddot\psi_c\) uniformly. In particular both time derivatives of the bond current used above are bounded in \(\ell^1\), independently of \(c\).

## A rate for the coupled limit

For \(k\ne0\), integrate by parts once in the time integral:
\[
 \widehat E_c(t,k)=-\frac{1}{c^2\lambda(k)^2}
 \left[
 \widehat{\ddot\rho_c}(t,k)-
 \cos(ct\sqrt{\lambda(k)})\widehat{\ddot\rho_c}(0,k)
 -\int_0^t\cos(c(t-s)\sqrt{\lambda(k)})\widehat{\rho_c^{(3)}}(s,k)\,ds
 \right].
\]
Both density derivatives are divergences of uniformly \(\ell^1\)-bounded bond currents. To convert this identity into a supremum estimate, the convolution kernel with multiplier
\[
 \cos(u\sqrt{\lambda(k)})\lambda(k)^{-2}(1-e^{-ik_i})
\]
has to stay bounded uniformly in \(u\), position, and a cutoff deleting a small neighborhood of \(k=0\). Away from zero the multiplier is absolutely integrable. Near zero its even part, from \(1-\cos k_i\), is also absolutely integrable. For the odd part \(i\sin k_i\), use the local coordinates \(q_j=2\sin(k_j/2)\) and \(q=r\omega\), where \(\omega\) lies on the unit sphere. Then \(\lambda=\alpha r^2\), \(k=k(r\omega)=r\omega+O(r^3)\) with smooth derivatives in \(\omega\), and the Jacobian in \(q\) is even. With a cutoff radial in \(q\), the odd kernel takes the form of an integral in \(dr/r\), times the bounded radial cosine, of
\[
 \int_{\mathbb S^2} e^{ix\cdot k(r\omega)} A_i(r,\omega)\,d\omega .
\]
Here \(x\) is the coarse spatial index and \(A_i\) is odd and uniformly smooth on the sphere.

By oddness this angular integral is \(O(r|x|)\) when \(r|x|\le1\). For \(R=r|x|>1\), its angular phase divided by \(R\) is a \(C^2\)-small perturbation of the height \((x/|x|)\cdot\omega\). For a sufficiently small fixed radial neighborhood it has two nondegenerate critical points, one near each pole. In polar charts the Hessian stays definite near each pole, giving one critical point there, while the gradient stays bounded below outside the charts. Off caps of radius \(\delta\) around the two points the phase gradient has size at least a constant times \(\delta\). Smoothly cut out the caps, whose area contributes \(O(\delta^2)\). One integration by parts along the normalized phase gradient bounds the remaining integral by \(O(R^{-1}\delta^{-2})\). Indeed the gradient divided by its squared norm has magnitude \(O(\delta^{-1})\) and derivative \(O(\delta^{-2})\), and the cutoff has derivative \(O(\delta^{-1})\). With \(\delta\) a fixed small multiple of \(R^{-1/4}\), this gives \(O(R^{-1/2})\) uniformly in the direction of \(x\). Both angular bounds are integrable against \(dr/r\) with a uniform integral, including \(x=0\), where oddness gives zero.

The resulting bound on the kernels controls convolution with the \(\ell^1\) currents above. Apply the time identity with the radial cutoff, then let the deleted ball shrink. The representation before integration by parts has an absolutely integrable multiplier against \(\widehat{\ddot\rho_c}\), so it converges to \(E_c\). This proves \(\sup_{0\le t\le T}\|E_c(t)\|_\infty\le C_Tc^{-2}\) on each parity.
On a fixed norm ball, the map \(\psi\mapsto(G|\psi|^2)\psi\) is Lipschitz in \(\ell^2\). This follows from
\(\||u|^2-|v|^2\|_1\le(\|u\|_2+\|v\|_2)\|u-v\|_2\) and the Green bound. The Schrödinger equations then give by Gronwall
\[
 \sup_{0\le t\le T}\bigl(\|\psi_c(t)-\psi(t)\|_2+
                        \|U_c(t)-U(t)\|_\infty\bigr)
 \le C_T c^{-2}.
\]
All constants may depend on the fixed lattice spacing, coupling, time horizon and initial matter norm. The matched data are used in the zero initial field and velocity of \(E_c\).

## Exact short-time replay

On a single coarse parity take \(\psi_0=\delta_0\). Then \(\dot\rho_c(0)=0\), so the matched potential has zero velocity. The initial second derivative of the density is \(2\alpha^2\) at each of the six neighbors and \(-12\alpha^2\) at the center. It equals \(-2\alpha L\delta_0\). This follows by applying the initial Schrödinger operator twice. Its arbitrary real diagonal potential cancels in the second derivative of the density, so the calculation requires no approximate Green values.

At the initial time the instantaneous Poisson field has \(\ddot U(0)=-2\alpha\delta_0\), while the wave field has \(\ddot U_c(0)=0\) and \(U_c^{(4)}(0)=-2c^2\alpha L\delta_0\). Thus the matched fields differ at second order in time for every finite \(c\). They also saturate the order of the potential estimate. At fast time \(t=\xi/c\) for fixed \(\xi>0\), rescale the original Duhamel time integral and freeze \(\ddot\rho_c\) at zero. The uniform derivative bound on \(\dot J_i\) gives an \(O_\xi(c^{-3})\) remainder by the first integrable Fourier estimate. Therefore
\[
 E_c(\xi/c)=2\alpha c^{-2}G[1-\cos(\xi\sqrt L)]\delta_0+O_\xi(c^{-3})
\]
in supremum norm. The origin coefficient is strictly positive for \(\xi>0\) by Fourier inversion, since the integrand \((1-\cos(\xi\sqrt\lambda))/\lambda\) is nonnegative and nonzero on a set of positive measure. During the shorter interval \([0,\xi/c]\), the comparison of the two matter equations gives \(\|\psi_c-\psi\|_2=O_\xi(c^{-3})\), so replacing the instantaneous field of \(\rho_c\) by \(U\) preserves the leading coefficient. At \(a=1,\xi=1\), the bound \((1-\cos\sqrt\lambda)/\lambda\ge1/2-\lambda/24\), with normalized mean symbol \(6\alpha\), gives an origin coefficient at least \(7/32\). The replay checks these rational identities on the open grid. The scalar wave and matter coupling are supplied model equations. The nonlinear relativistic tensor dynamics and a simultaneous spatial continuum limit remain open.

~~~sh
python3 experiments/quantum-geometry/centered-schrodinger-wave/ch39-centered-schrodinger-wave.py
~~~
