# Infrared state cancellation of the radiation trace anomaly

Consider the flat spatial continuum with \(a(\eta)=A\eta\), \(A>0\), \(\eta>0\), a massless minimally coupled scalar, and conserved classical radiation. Use the stress renormalization of the retarded radiation calculation, with \(\mathfrak h=\hbar/(4\pi^2)\). Set the renormalized cosmological constant to zero and keep the Einstein coupling \(\kappa>0\) fixed. The local curvature-squared tensors vanish on this metric: \(R=0\) and the metric is conformally flat, so the Ricci-squared variation reduces to one third of the \(R^2\) variation. The question is whether the semiclassical field equations can hold with this exact scale factor by choosing the scalar state. [Curvature and point-splitting conventions](https://github.com/the-omega-institute/trureturing-experiments/blob/c0c868b40cd273e81cd23cb9b042592e9efd4c56/experiments/quantum-geometry/radiation-conformal-retarded-kernel/README.md) · [Curvature-squared terms](https://github.com/the-omega-institute/trureturing-experiments/blob/02d40e15f9bd59b05178895d47d23e9f033c52eb/experiments/quantum-geometry/radiation-retarded-counterterms/README.md)

## All-time obstruction and the condition at late times

Set \(J(\eta)=a^2\langle\phi^2\rangle_{\rm ren}\) for a spatially homogeneous Hadamard state. The reference conformal plane-wave vacuum has \(J=0\). The state difference of the stress trace is \(-\Box(J/a^2)/2\), and the reference trace is \(\mathfrak h/(60 A^4\eta^8)\). Therefore the vanishing trace required by Einstein's equation with classical radiation is equivalent to
\[
 J''-\frac{2}{\eta}J'+\frac{2}{\eta^2}J
       =-\frac{\mathfrak h}{30\eta^4}.
\]
On any interval where this equation holds the necessary and sufficient trace profile is
\[
 J(\eta)=C\eta^2+D\eta-\frac{\gamma}{\eta^2},
 \qquad \gamma=\frac{\mathfrak h}{360}>0 .
 \tag{1}
\]
Here \(C,D\) are real. The conformal field \(\chi=a\phi\) satisfies the ordinary massless wave equation on Minkowski space. Its Hadamard two-point difference from the conformal vacuum is a smooth bisolution. Smooth Cauchy data in both variables at any fixed \(\eta>0\) extend through zero by the flat-wave Cauchy problem, using finite propagation on compact coordinate regions. The extended diagonal is smooth at zero. Because \(J\) is this diagonal in the conformal variables, it cannot equal (1) throughout \((0,\infty)\).

There is also a future obstruction in the class with no zero-momentum contribution and integrable occupation and squeezing terms for the conformal Wick square. In the homogeneous isotropic quasifree mode representation the difference has the form
\[
 J(\eta)=2\mathfrak h\!\int_0^\infty k\big[n(k)+\operatorname{Re}(m(k)e^{-2ik\eta})\big]\,dk,
 \qquad n\ge0,\quad |m|^2\le n(n+1).
\]
For \(\int k(n+|m|)\,dk<\infty\), the Riemann–Lebesgue lemma gives \(J(\eta)\to2\mathfrak h\int kn\,dk\). Boundedness in (1) forces \(C=D=0\), so the limit forces \(n=0\) almost everywhere and positivity gives \(m=0\) there. The plane-wave vacuum has the reference anomaly. This rules out a future exact radiation solution within the stated mode class. [Hadamard two-point structure](https://arxiv.org/abs/math-ph/0203010)

## A positive infrared spectrum

Fix any \(\eta_0>0\). Superpose a centered classical Gaussian wave with zero conformal displacement at \(\eta=0\) and a random conformal velocity on the plane-wave covariance. For a radial velocity spectrum \(f(k)\,dk\ge0\), including the angular measure in \(f\), the additional conformal two-point function is
\[
 B_f(\eta,\mathbf x;\eta',\mathbf y)
 =\int_0^\infty f(k)\frac{\sin(k\eta)\sin(k\eta')}{k^2}
      \frac{\sin(k|\mathbf x-\mathbf y|)}{k|\mathbf x-\mathbf y|}\,dk .
\]
At coincident spatial points the last factor is one. If \(f\) is bounded at zero and every nonnegative moment \(\int k^n f(k)\,dk\) is finite, the sine factors give smoothness even through zero conformal time. The angular factor averages plane waves, so the kernel is positive as a covariance and is a symmetric bisolution. Adding it to the vacuum preserves the commutator and adds a smooth kernel. It defines a centered quasifree Hadamard state. Its conformal Wick square is
\[
 J[f](\eta)=\int_0^\infty f(k)\,\frac{\sin^2(k\eta)}{k^2}\,dk,
 \qquad J[f]''(\eta)=2\int_0^\infty f(k)\cos(2k\eta)\,dk .
 \tag{2}
\]

Construct an even real Gevrey order-two function \(F(\eta)\) equal to zero near zero and to \(-\gamma/\eta^2\) for \(|\eta|\ge\eta_0\). A cutoff on \(\eta_0/2<|\eta|<\eta_0\) can be made from the function equal to \(e^{-1/x}\) for \(x>0\) and zero for \(x\le0\). On the transition interval the derivatives satisfy \(C R^n(n!)^2\) bounds, by the Cauchy derivative estimate on disks of radius proportional to \(x>0\) for the basic cutoff, and the product and quotient rules for the cutoff interpolation. On the tails \(F''\) is an inverse fourth power. Consequently \(\|(F'')^{(n)}\|_{L^1(\mathbb R)}\le C R^n(n!)^2\), including the tails and cutoff. Define the signed spectral correction
\[
 f_F(k)=\frac2\pi\int_0^\infty F''(t)\cos(2kt)\,dt .
\]
Integrating by parts \(n\) times and choosing \(n\) proportional to \(\sqrt{k}\) gives \(|f_F(k)|\le C_1 e^{-c_1\sqrt{k}}\) at large \(k\). The even smooth extension removes boundary terms. Fourier inversion in (2), with zero initial values of \(J[f_F]\) and its derivative, gives \(J[f_F]=F\) on the real line.

To dominate the signed correction, choose a real nonnegative smooth nonzero function \(\psi\) supported in \([-a_*,a_*]\) with \(0<a_*<\min(1,\eta_0/2)\). Choose the support small enough that \(|\widehat\psi(k)|\) has a positive lower bound for \(|k|\le1\). With \(\widehat\psi(k)=\int e^{-ikt}\psi(t)\,dt\), put
\[
 f_0(k)=\sum_{n\ge0}e^{-2^{n/4}}\big|\widehat\psi(k/2^n)\big|^2 .
\]
Every nonnegative moment of \(f_0\) is finite, by scaling each term and summing \(e^{-2^{n/4}}2^{n(j+1)}\) for moment \(j\). The series converges smoothly. For \(k\ge1\) take \(2^n\) between \(k\) and \(2k\) in one term to obtain \(f_0(k)\ge c_2 e^{-C_2 k^{1/4}}\). It is strictly positive for every \(k\), including zero. Its inverse Fourier transform is supported in \([-2a_*,2a_*]\) by autocorrelation of the rescaled \(\psi\). The entirety of the sum has the same support by \(L^1\) convergence. Thus \(J[f_0]\) is affine for \(\eta\ge\eta_0\), since the cosine transform in (2) vanishes there. Its coefficients are
\[
 J[f_0](\eta)=D_0\eta-B_0,\quad
 D_0=\frac{\pi f_0(0)}{2},\quad
 B_0=\frac12\int_0^\infty\frac{f_0(0)-f_0(k)}{k^2}\,dk>0 .
\]
Indeed the constant spectrum gives \(D_0\eta\) by the sine-square integral. The difference is integrable after division by \(k^2\) since \(f_0\) is smooth and even, and the cosine term tends to zero. The strict inequality \(f_0(k)<f_0(0)\) for \(k>0\) follows term by term from the nonnegative bump with support containing an open interval. Likewise \(J[k^2 f_0](\eta)=S_0=\tfrac12\int_0^\infty f_0\) for \(\eta\ge\eta_0\). Choose \(\lambda>0\) large enough that \(\lambda f_0+f_F\ge0\) everywhere. This is possible by the two bounds at infinity and positivity of \(f_0\) on compact intervals. The final spectrum
\[
 f=\lambda f_0+f_F+\frac{\lambda B_0}{S_0}k^2 f_0
\]
is nonnegative and satisfies all the smoothness and moment requirements. Equation (2) gives \(J[f](\eta)=\lambda D_0\eta-\gamma/\eta^2\) exactly on \(\eta\ge\eta_0\). In particular the unbounded linear Wick-square term comes from a continuous infrared density with \(f(0)>0\), with no zero-mode atom. The signed Fourier correction satisfies \(f_F(0)=0\) by \(F'(0)=F'(\infty)=0\). The condition \(f(0)>0\) yields a \(k^{-2}\) occupation singularity in the plane-wave basis, outside the integrable occupation class. At finite time the difference (2) is regular since the occupation and squeezing pieces occur together.

## The unforced semiclassical energy equation

The added classical wave has conserved conformal Minkowski energy density \(\mathcal E_f=\frac12\int_0^\infty f(k)\,dk\). The physical proper density difference on the radiation metric satisfies
\[
 a^4\Delta\rho=\mathcal E_f-\frac{J'}{2\eta}+\frac{J}{2\eta^2}.
 \tag{3}
\]
This follows by writing the nonnegative local scalar energy as \(\tfrac12[(\chi'-\chi/\eta)^2+|\nabla\chi|^2]\) in conformal units and taking the Gaussian covariance. Conservation of the reference stress with its trace \(\mathfrak h/(60A^4\eta^8)\) gives \(a^4\rho_{\rm vac}=C_{\rm vac}+\mathfrak h/(240\eta^4)\). In (3), \(J=D\eta-\gamma/\eta^2\) contributes \(-3\gamma/(2\eta^4)=-\mathfrak h/(240\eta^4)\) in addition to \(\mathcal E_f\). Thus the total quantum contribution is exactly trace-free with \(a^4\rho_{\rm q}=C_{\rm vac}+\mathcal E_f\) on the prescribed half-line. Absorb the fixed reference radiation constant in the normalization of the classical radiation term. Then choose \(A\) and the nonnegative classical radiation constant so that \(3A^2/\kappa=\rho_{\rm cl}a^4+\mathcal E_f\). This is possible by taking \(A\) large enough, including the option with no classical radiation after the reference normalization is fixed. The energy constraint and vanishing trace give both independent semiclassical Einstein equations of the homogeneous isotropic model on \(\eta\ge\eta_0\).

## Replay

The companion checks the exact trace and energy coefficients and compares the cosine-moment construction with an independent integral for a compact autocorrelation. The frequency integrals use finite cutoffs in the replay, and the analytical estimates above establish the existence and global positivity of the full spectrum.

~~~sh
python3 -B ch39-radiation-infrared-anomaly-cancellation.py
~~~
