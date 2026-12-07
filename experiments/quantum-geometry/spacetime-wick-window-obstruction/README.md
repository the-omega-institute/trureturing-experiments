# A two-window obstruction for spacetime-smeared marked Wick squares

Consider the ordinary equal-weight marked quadratic density at each time, with a differentiated strain and vorticity on the full curved LRS torus. Integrating this density against two strictly separated positive clock windows produces a joint variance that diverges in every common positive regular quasifree state. The axial contribution alone has a positive lower bound of order \(N^{13}\) at a cubical Fourier cutoff. Each test here is a spacetime smearing of the instantaneous quadratic. [Research issue #1915](https://github.com/the-omega-institute/trureturing-experiments/issues/1915) · [Three-dimensional pair at one epoch](https://github.com/the-omega-institute/trureturing-experiments/pull/1914)

## Two positive quadratic forms on a canonical pair

Let \(R=(R_1,R_2)\) be a canonical real pair with commutator magnitude \(c>0\). For real symmetric positive-definite matrices \(G_i\), write \(Q_i=R^{\mathsf T}G_iR\), with the mixed entries interpreted symmetrically. Let \(g_i=\det G_i\) and \(d=\operatorname{tr}(\operatorname{adj}G_1\,G_2)\). The minimum, over all positive quasifree covariances and means of the pair, of \(\operatorname{Var}Q_1+\operatorname{Var}Q_2\) is
\[
 c^2\left(\sqrt{(g_1-g_2)^2+d^2}-g_1-g_2\right).
\]
It is attained at a centered pure state. It is strictly positive whenever \(G_1,G_2\) are not proportional.

For a centered pair covariance \(\Gamma\), Wick contraction yields
\[
 \operatorname{Var} Q_i=2\operatorname{tr}((G_i\Gamma)^2)-c^2 g_i.
\]
The imaginary antisymmetric part of the two-point matrix gives the determinant term. A nonzero mean \(m\) adds \(4m^{\mathsf T}G_i\Gamma G_i m\). It suffices to minimize with zero mean, and rescaling the covariance down to \(\det\Gamma=c^2/4\) strictly reduces the trace terms whenever the determinant uncertainty is not already saturated. Put \(\Gamma=(c/2)M\), \(\det M=1\).

A determinant-one real congruence and rotation take the two matrices to \(\sqrt{g_1}I\) and \(\sqrt{g_2}\operatorname{diag}(e^s,e^{-s})\) with \(s\ge0\). The congruence preserves the canonical bracket and covariance determinant. For \(M=\bigl(\begin{smallmatrix}x&z\\z&y\end{smallmatrix}\bigr)>0\),
\[
 2\operatorname{tr}((G_i\Gamma)^2)-c^2g_i
     =\tfrac{c^2}{2}\bigl((\operatorname{tr}(G_iM))^2-4g_i\bigr).
\]
If \(z\ne0\), replacing \(M\) by \(\operatorname{diag}(x,y)/\sqrt{1+z^2}\) preserves determinant one and reduces both traces. Thus take \(M=\operatorname{diag}(e^{-t},e^t)\). The resulting joint variance is
\[
 c^2\bigl[g_1\cosh(2t)+g_2\cosh(2s-2t)-g_1-g_2\bigr].
\]
The first two summands have minimum \(\sqrt{(g_1+g_2e^{2s})(g_1+g_2e^{-2s})}\), attained by balancing the \(e^{2t}\) and \(e^{-2t}\) terms. Since \(d=2\sqrt{g_1g_2}\cosh s\), this is the claimed expression after subtracting \(g_1+g_2\). The minimum vanishes exactly when \(s=0\), which is proportionality of the original matrices. For the two equal-determinant opposite shears of a single covariance, this reduces to the sharp two-clock covariance cost. [Finite centered opposite-shear calculation](https://github.com/the-omega-institute/trureturing/pull/41485)

## The instantaneous quadratic on the marked background

Use the LRS strain \(A_{3}=-(J\partial)_i\partial_j\delta B^{ij}\) and planar vorticity \(V=\delta\Omega_{12}\) of the full-spatial construction. Put
\[
 {\cal A}(t)=\bigl(\bar\gamma^{11}(t)\bigr)^{-1}A_3(t),\qquad
 {\cal V}(t)=-\Delta_\perp V(t).
\]
The scalar time weight is read on the chosen monotone clock chart. Both linear fields are spatial differential readouts of the marked theory at every epoch. On the ray \(k=n\,dx^1\), work in the axial transverse gauge of the exact two-window calculation. Then \(A_3=-\partial_x^2\delta B^{21}\) and \(\delta B^{21}=\bar\gamma^{11}\partial_x q\). In each real phase \({\cal A}\) has amplitude of magnitude \(n^3q\), and \({\cal V}\) has the corresponding magnitude \(n^3p/D_0\) with opposite phase sign. Consequently their bracket magnitude is \(c_n=n^6/D_0\). With one fixed time used to anchor the canonical pair, the conserved momentum equation gives
\[
 {\cal A}(t)={\cal A}_0+\lambda_n(t){\cal V},\qquad
 \lambda_n(t)=-D_0\left(F(t)+\frac{G(t)}{n^2}\right),
\]
where \(F'=S_0>0\), \(G'=S_1>0\), and the primitives vanish at the anchor time. [Exact axial shear from the constrained Einstein and fluid terms](https://github.com/the-omega-institute/trureturing-experiments/tree/75af448cee6c79ef9d7a2a3fb2f865ab0d9db03f/experiments/quantum-geometry/two-clock-wick)

Let \(H_i\) be two smooth nonnegative unit-integral proper-time densities with strictly ordered separated compact supports. For each, take a cubical spatial cutoff and integrate \({\cal A}(t,x)^2+{\cal V}(t,x)^2\) over time against \(H_i\) and over space against normalized Haar measure. At each real axial phase the integral is the quadratic matrix on \(({\cal A}_0,{\cal V})\)
\[
 G_{i,n}=
 \begin{pmatrix}
  1 & \int H_i\lambda_n\\
  \int H_i\lambda_n & 1+\int H_i\lambda_n^2
 \end{pmatrix}.
\]
It is positive definite with determinant \(1+\operatorname{Var}_{H_i}\lambda_n\). The limit as \(n\to\infty\) replaces \(\lambda_n\) by \(-D_0F\). The limiting matrices have the same top-left entry and different off-diagonal entries because \(F\) increases strictly and the clock supports are separated. They therefore give a strictly positive limiting coefficient \(L_\infty\) in the sharp finite bound above, after dividing the bound by \(c_n^2\).

Spatial integration pairs only opposite Fourier wave vectors. The CCR therefore split into real mode blocks. A general positive quasifree state can have cross-block covariance. In the centered variance the contributions from those covariance blocks are nonnegative because each time-integrated quadratic matrix is positive semidefinite. Explicitly, the two real cross-block contributions for blocks \(r,s\) are multiples of \(\|G_r^{1/2}\Gamma_{rs}G_s^{1/2}\|_{\mathrm F}^2\). The imaginary CCR contribution is block-diagonal, and the full mean quadratic form is nonnegative. Within the axial block the displayed pair is separated from other variables, and the two real phases have independent CCR. Keeping their lower bounds gives
\[
 \liminf_{N\to\infty}N^{-13}
   \bigl(\operatorname{Var} Q_{1,N}+\operatorname{Var} Q_{2,N}\bigr)
 \ \ge\ \frac{2L_\infty}{13D_0^2}>0.
\]
This is a lower bound for the full three-dimensional cutoff from one axial ray. Scalar subtractions leave it unchanged. Thus the two ordinary spacetime-smeared squared sums cannot both converge on the cyclic vector of a common positive regular quasifree state. Operator-valued renormalization by mixing local observables and the nonlinear spacetime algebra remain open.

## Replay

The standard-library replay checks the sharp two-matrix minimum, its positive coefficient for separated clock fixtures, and the axial mode count.

~~~sh
python3 -B ch39-spacetime-wick-window-obstruction.py
~~~
