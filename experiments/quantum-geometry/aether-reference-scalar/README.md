# A longitudinal instability of the stress-free reference fields

The flat clock-and-rod configuration of the reference-field experiment has a physical longitudinal mode with negative kinetic energy. Its squared frequency is also negative for an explicit nonzero wave number. The reference wave speeds at principal order and the transverse vector stability test from that experiment hold for the same parameters. [Reference-field experiment #1575](https://github.com/the-omega-institute/trureturing-experiments/pull/1575)

## Scalar gauge and auxiliary variables

Use signature `(-+++)` and define \(M_P^2=1/(8\pi G)\) and \(\Delta=c_{14}\). Take \(c_{13}=0\) and retain the clock and rod kinetic weight \(\eta\), clock squared speed \(s^2\), and rod strain coefficient \(a\). The matter doublet has zero background and decouples from this quadratic calculation. [Einstein–æther action, Eqs. (1)–(2)](https://arxiv.org/pdf/1902.05130)

Rotate a fixed wave vector to \(k\hat z\) with \(k>0\). Use a longitudinal spatial diffeomorphism to remove the scalar spatial shear, so the spatial metric is \(e^{2\zeta}\delta_{ij}\). Use the time diffeomorphism to set the longitudinal component of the covariant æther perturbation to zero. Its variation under a time diffeomorphism is \(-\partial_z\xi^0\), and the spatial shear variation under a longitudinal spatial diffeomorphism is proportional to \(k^2\). These gauge conditions fix both scalar diffeomorphisms at \(k>0\). Every linear variation is a sum of a variation in the gauge and a gauge variation. The gauge variations annihilate the quadratic action because the background solves the equations and the action is diffeomorphism invariant. Thus stationary variation of the gauge-fixed action, including the lapse and shift, yields the physical linear equations. In this gauge \(\zeta\), the clock displacement \(\theta=T-t\), and the longitudinal rod displacement \(\chi=X^z-z\) are coordinates on the scalar gauge quotient.

Write \(N=1+n\) for the lapse and \(S\) for the longitudinal shift. Use a real Fourier mode with \(n,\zeta,\theta\) multiplying \(\cos kz\) and \(S,\chi\) multiplying \(\sin kz\), and divide out the common spatial norm. The linear æther is the unit slice normal. Its twist vanishes, and the æther contribution to the gravitational ADM density is \(-c_2 K^2+\Delta |\nabla n|^2\) in units \(M_P^2/2\). The linear trace of the extrinsic curvature is \(K=3\dot\zeta-kS\). In the Einstein part, \(K_{ij}K^{ij}-K^2=-6\dot\zeta^2+4kS\dot\zeta\). The conformal metric gives the integrated curvature density \(2k^2\zeta^2+4k^2 n\zeta\) at second order. For the reference fields the first-order time residuals are \(\dot\theta-n\) and \(\dot\chi-S\). The clock gradient square is \(k^2\theta^2\). The strain entries are \(-2\zeta,-2\zeta,2(k\chi-\zeta)\) on the diagonal. The resulting quadratic Lagrangian is

\[
\begin{aligned}
L={}&\frac{M_P^2}{2}\bigl[
 -(6+9c_2)\dot\zeta^2+(4+6c_2)kS\dot\zeta-c_2 k^2 S^2
 +2k^2\zeta^2+4k^2n\zeta+\Delta k^2 n^2\bigr] \\
 &+\frac{\eta}{2}(\dot\theta-n)^2
   -\frac{\eta s^2}{2}k^2\theta^2
   +\frac{\eta}{2}(\dot\chi-S)^2
   -\frac{\eta a}{2}\bigl[2\zeta^2+(k\chi-\zeta)^2\bigr].
\end{aligned}
\]

## Reduced kinetic and potential matrices

Let \(H=\eta-M_P^2c_2 k^2\), \(J=\eta+M_P^2\Delta k^2\), and \(Z=M_P^2(2+3c_2)k\). The stationary lapse and shift, for \(H\ne0\), are

\[
n=\frac{\eta\dot\theta-2M_P^2k^2\zeta}{J},
\qquad
S=\frac{\eta\dot\chi-Z\dot\zeta}{H}.
\]

With \(q=(\zeta,\chi,\theta)\), the reduced Lagrangian is \(\dot q^{\mathsf T}K\dot q/2+g\zeta\dot\theta-q^{\mathsf T}Vq/2\). In the \((\zeta,\chi)\) block and the clock entry the kinetic coefficients are

\[
K_{(\zeta,\chi)}=
\begin{pmatrix}-M_P^2(6+9c_2)&0\\0&\eta\end{pmatrix}
-H^{-1}\begin{pmatrix}Z\\-\eta\end{pmatrix}
               \begin{pmatrix}Z&-\eta\end{pmatrix},
\qquad K_{\theta\theta}=\frac{\eta M_P^2\Delta k^2}{J}.
\]

The velocity coupling is \(g=2\eta M_P^2 k^2/J\). The nonzero potential entries, up to symmetry, are

\[
V_{\zeta\zeta}=-2M_P^2k^2+\frac{4M_P^4k^4}{J}+3\eta a,
\quad V_{\zeta\chi}=-\eta a k,
\quad V_{\chi\chi}=\eta a k^2,
\quad V_{\theta\theta}=\eta s^2 k^2.
\]

If \(M_P^2,\eta,c_2,\Delta,a,s^2>0\), the determinant

\[
\det K_{(\zeta,\chi)}=-\frac{\eta M_P^4(4+6c_2)k^2}{H}
\]

is negative at every \(0<k^2<\eta/(M_P^2c_2)\). The positive clock coefficient leaves one negative kinetic direction. Since \(K\) is nonsingular in this band, this direction gives negative quadratic energy on physical initial velocities at fixed \(q\). A nonsingular change of coordinates on the gauge quotient acts by congruence on the velocity Hessian and preserves its inertia.

The potential matrix is positive definite at sufficiently small nonzero \(k\). Its only nontrivial Schur complement is

\[
V_{\zeta\zeta}-\frac{V_{\zeta\chi}^2}{V_{\chi\chi}}
=-2M_P^2k^2+\frac{4M_P^4k^4}{J}+2\eta a.
\]

Use the Fourier time convention \(e^{-i\omega t}\), and let \(\lambda=\omega^2\) and \(A=V-\lambda K\). The antisymmetric velocity coupling enters only the \((\zeta,\theta)\) pair. The resulting determinant is the real cubic

\[
p(\lambda)=A_{\theta\theta}(A_{\zeta\zeta}A_{\chi\chi}-A_{\zeta\chi}^2)
             -\lambda g^2 A_{\chi\chi}.
\]

Where \(V\) is positive definite and \(\det K<0\), \(p(0)=\det V>0\) and \(p(\lambda)\to-\infty\) as \(\lambda\to-\infty\). A negative real root therefore gives an exponentially growing physical scalar perturbation.

## Exact fixture

Use the reference experiment's \(\eta\kappa^2=72/25\), \(a=1/2\), \(s^2=1/8\), \(c_2=1/4\) and \(\Delta=1/2\). In units \(M_P^2=1\), \(\kappa^2=4/M_P^2\) gives \(\eta=18/25\). For these values the potential Schur complement divided by \(\eta\) is
\[
\frac{1-3x/2+3x^2}{1+x/2},\qquad x=\frac{M_P^2 k^2}{\eta}.
\]
The numerator has negative discriminant and positive leading coefficient. The potential is positive definite throughout the nonzero wave number range. Every \(0<k^2<72/25\) in the chosen units has a negative kinetic direction and a growing longitudinal mode.

At \(k=1\), the kinetic block determinant is \(-396/47\) and the clock kinetic coefficient is \(18/61\). The replay gives \(p(-1/4)=-106025031/716750000\) and \(p(-1/8)=34046163/1433500000\), which place an unstable squared frequency in \((-1/4,-1/8)\). This is a linear result around the flat reference configuration and uses nonzero wave numbers with invertible lapse and shift equations.

~~~sh
python3 ch39-aether-reference-scalar.py
~~~
