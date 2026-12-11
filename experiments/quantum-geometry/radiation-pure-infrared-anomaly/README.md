# A pure Hadamard state for the late radiation solution

Use the flat continuum radiation metric \(a=A\eta\), the minimally coupled massless scalar, vanishing renormalized cosmological constant, and the fixed local stress prescription of the infrared state construction. Fix any \(\eta_0>0\). The trace vanishes on \(\eta\ge\eta_0\) if the conformal Wick square is \(J(\eta)=D\eta-\gamma/\eta^2\), with \(\gamma=\hbar/(1440\pi^2)\). The conserved energy equation then gives the exact radiation metric after choosing its constant \(A\) and the constant of classical radiation. This experiment constructs a pure quasifree Hadamard state with that Wick square. [Mixed Gaussian construction and geometric normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/d45b8533c2d4410edc9fe54a7bcf8af01b9a731b/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## A pure mode covariance with prescribed oscillatory part

For \(\chi=a\phi\) the conformal Cauchy data \(Q=\chi(0,\cdot)\) and \(P=\partial_\eta\chi(0,\cdot)\) evolve by the flat wave equation. In radial units the vacuum has both the \(Q\) and the \(P/k\) variances equal to \(A_0(k)=\mathfrak h k\), where \(\mathfrak h=\hbar/(4\pi^2)\). Let \(f\) be a bounded nonnegative smooth even velocity spectrum with all nonnegative moments finite, with \(f(0)>0\). Set
\[
 d(k)=\frac{f(k)}{k^2},\qquad
 A_f(k)=\frac{2A_0(k)^2}{\sqrt{d(k)^2+4A_0(k)^2}+d(k)},\qquad
 B_f(k)=A_f(k)+d(k).
\]
Use \(A_f,B_f\) as the radial variances of \(Q,P/k\), with zero symmetrized cross covariance. They are positive on \(k>0\), and \(A_f B_f=A_0^2\). In three momentum dimensions their spectral densities are \(A_f(k)/(4\pi k^2)\) for \(Q\) and \(B_f(k)/(4\pi)\) for \(P\). Their product is the square of the vacuum value fixed by the canonical commutator. In particular this covariance defines a centered quasifree state. Under evolution its renormalized Wick square is
\[
 J_{\rm pure}[f](\eta)=I(f)+\int_0^\infty
             f(k)\frac{\sin^2(k\eta)}{k^2}\,dk,\qquad
 I(f)=\int_0^\infty [A_f(k)-A_0(k)]\,dk .
 \tag{1}
\]
The identity uses \(A_f\cos^2(k\eta)+B_f\sin^2(k\eta)-A_0=A_f-A_0+d\sin^2(k\eta)\). The estimate
\[
 0\le A_0-A_f\le\min(A_0,d/2)
 \tag{2}
\]
ensures that \(I(f)\) is finite. It also makes the \(Q\) and \(P\) Cauchy covariance differences have all nonnegative moments finite, since at infinity they are bounded in radial units by \(d/2\) and \(k^2 d\), respectively. Their flat-wave propagation is smooth as a two-point difference by local boundedness of \(\sin(k\eta)/k\) near zero and the moment estimates at infinity. The state is therefore Hadamard on \(\eta>0\).

To see purity, use the one-particle map on real compactly supported Cauchy test pairs on \(\mathbb R^3\). In Fourier variables its form is \(v\widehat q+i w\widehat p\), where \(v=\sqrt{A_f/(4\pi k^2)}\), \(w=\sqrt{B_f/(4\pi)}\), and the symmetric Cauchy covariances use Lebesgue momentum measure. The imaginary part gives the vacuum canonical symplectic form, since \(vw\) is the vacuum constant. The weights are positive even functions. At zero, \(A_f=O(k^4)\), \(B_f=O(k^{-2})\), so the weights are locally square integrable in three dimensions. At infinity they have polynomial bounds. Thus multiplying an \(L^2\) vector by either weight defines a tempered distribution. Decompose any real-orthogonal vector to the image into the two real subspaces fixed by Fourier conjugate reflection and its negative. Varying \(q\) and \(p\) separately and using distributional Fourier uniqueness makes the respective weighted components vanish. Positivity of the weights gives zero for both components. The real one-particle image is therefore dense. This makes the Weyl representation on its bosonic Fock space irreducible and the quasifree state pure. This argument works directly in the state representation on the spatial continuum. [Quasifree covariance and the Hadamard condition](https://arxiv.org/abs/math-ph/0203010)

## Choice of the pure state

Reuse the positive envelope \(f_0\), the signed inverse cosine correction \(f_F\), and the constants \(D_0,B_0,S_0>0\) from the continuum construction. They obey
\[
 J[f_0](\eta)=D_0\eta-B_0,\qquad
 J[k^2 f_0](\eta)=S_0,\qquad J[f_F](\eta)=-\gamma/\eta^2
 \quad(\eta\ge\eta_0),
 \qquad S_0=\tfrac12\int f_0 .
\]
Fix a sufficiently large \(\lambda>0\) so that \(f_{\rm base}=\lambda f_0+f_F\ge0\) everywhere. For \(\mu\ge0\) use \(f_\mu=f_{\rm base}+\mu k^2 f_0\). This retains \(f_\mu(0)=\lambda f_0(0)>0\) and contains no atom at zero. Equations (1) and (2) give
\[
 J_{\rm pure}[f_\mu](\eta)=\lambda D_0\eta-\frac{\gamma}{\eta^2}+g(\mu),
 \qquad g(\mu)=\mu S_0-\lambda B_0+I(f_\mu).
\]
At \(\mu_0=\lambda B_0/S_0\) we have \(g(\mu_0)<0\), because \(I(f_{\mu_0})<0\). As \(\mu\to\infty\), \(I(f_\mu)/\mu\to0\). For this, bound \(|A_f-A_0|/\mu\) by \(A_0\) on \(k\le1\) and by \((f_{\rm base}/k^2+f_0)/2\) on \(k\ge1\) for \(\mu\ge1\), and use dominated convergence. Thus \(g(\mu)/\mu\to S_0>0\). Differentiating under the integral, permissible by the bound \(f_0/2\) on the derivative of \(A_f\), gives
\[
 g'(\mu)=\frac12\int_0^\infty
          \frac{d_\mu(k)}{\sqrt{d_\mu(k)^2+4A_0(k)^2}}\,f_0(k)\,dk>0 .
\]
There is a unique \(\mu>\mu_0\) giving the required state within this one-parameter family.

Its conformal Minkowski energy density relative to the vacuum is
\[
 \mathcal E_\mu
 =\frac12\int_0^\infty k^2(A_f+B_f-2A_0)\,dk
 =\frac12\int_0^\infty k^2
       \big[\sqrt{d^2+4A_0^2}-2A_0\big]\,dk .
\]
It is finite and positive by \(0\le\sqrt{d^2+4A_0^2}-2A_0\le d\). The density of the state on the radiation metric obeys the same stress difference
\(\mathcal E_\mu-J'/(2\eta)+J/(2\eta^2)\) in conformal units, by the local energy formula. Its inverse-fourth-power term cancels the geometric vacuum contribution exactly. The remaining conformal quantum energy is the fixed vacuum radiation constant plus \(\mathcal E_\mu\). Together with a nonnegative classical radiation constant and a matching choice of \(A\), this gives the unforced semiclassical Einstein equations for \(\eta\ge\eta_0\).

## Replay

The companion checks mode positivity, the exact uncertainty product, and the stress cancellation. Positive smooth test envelopes give a bracketed scalar tuning problem for which the analytic slope is compared with an independent difference quotient. These finite integrals illustrate the tuning and the bounds. The exact time profile follows from the pinned continuum construction and the argument above.

~~~sh
python3 -B ch39-radiation-pure-infrared-anomaly.py
~~~
