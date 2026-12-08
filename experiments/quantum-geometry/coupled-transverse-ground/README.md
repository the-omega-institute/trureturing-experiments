# The ground subtraction for coupled transverse vectors

In the homogeneously matched Fock representation of the coupled transverse æther and mediator, each smooth strictly positive spatial weight has a logarithmic ground subtraction. Its coefficient contains both a trace-free Hessian term and a gradient term. Use \(\hbar=1\), the coordinate \(2\pi\)-torus of volume \(V\), background expansion \(h>0\), coordinate speeds \(c_A,c_Y>0\), and acceleration coupling \(\beta\). On a sufficiently high transverse Fourier sector the vacuum-normal-ordered ground energy satisfies
\[
 \begin{split}
 E_R(f)={}&-\frac{\pi}{hV}\left[
       \frac{c_A+c_Y}{20}
          \int_{\mathbb T^3}\frac{|(\nabla^2 f)_{\rm tf}|^2}{f}\,dx
       +\frac{\beta^2 c_Ac_Y}{3(c_A+c_Y)^3}
          \int_{\mathbb T^3}\frac{|\nabla f|^2}{f}\,dx
       \right]\log R
       +E_{\rm fin}(f)+o(1).
 \end{split}
\]
The finite constant depends on the fixed low-mode exclusion and the radial convention. [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2082) · [Unequal-speed coupled pair](https://github.com/the-omega-institute/trureturing-experiments/pull/2083) · [Single-species determinant method](https://github.com/the-omega-institute/trureturing-experiments/pull/2068)

## Positive weight and the coupled representation

The actual fixed-slice transverse block, after the constant canonical affine shift, is
\[
 \frac1{4h}\int f\left[
 |p|^2+c_A^2|\operatorname{curl}A|^2+c_Y^2|\operatorname{curl}Y|^2
 +q^{\mathsf T}M_0q+\beta p^{\mathsf T}Jq\right]dx,\quad
 q=(A,Y)^{\mathsf T},\quad J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]
Here \(M_0\) is a constant symmetric potential. The weight is fixed, smooth and bounded above and away from zero. The conclusion uses a fixed high-mode subspace where the weighted form is coercive. Such a subspace exists for any such weight. Apply Cauchy–Schwarz and the small-constant inequality to the gyroscopic term to absorb part of the \(p\) square. On transverse Fourier modes above \(K_0\), \(\int |q|^2\le K_0^{-2}\int |\operatorname{curl}q|^2\). The positive lower and upper bounds of \(f\) convert this into a weighted estimate. Increasing \(K_0\) absorbs the remaining mass term and the \(|q|^2\) contribution of the gyroscopic bound. A finite list of weights can use the largest of their thresholds. [Regular transverse and lapse chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027)

Match the homogeneous coupled covariance before quantizing. The canonical substitution is translation invariant, uniformly invertible and preserves the high-mode subspace. In the reference frequency-scaled coordinates it is the identity plus an order-\(-1\) off-diagonal term at unequal speeds. Uniform positivity and the form-domain comparability thus hold in the matched variables with a common comparison frequency \(W\) of order one, for example \(\sqrt{1-\Delta}\). This argument uses the coupled coordinates as the Fock reference. The unequal-speed match can be inequivalent to a separate-species Fock space.

Let \(A_f,B_f\) be the number and pairing blocks, with \(B_f/2\) the coefficient of ordered creation pairs. In real standing-wave coordinates the number block can be complex Hermitian and the pairing block is complex symmetric. The doubled form is
\(\mathcal A_f=\left(\begin{smallmatrix}A_f&B_f\\\bar B_f&\bar A_f\end{smallmatrix}\right)\)
and is comparable in form to \(W\oplus\bar W\). The principal number symbol is, at \(r=|k|\), \(u=k/r\),
\[
 r\,a_1(x,u),\qquad
 a_1=\frac{f(x)}{2h}\, I_\perp\otimes \operatorname{diag}(c_A,c_Y).
\]
The identity is on the transverse screen. The pair symbol of order \(-1\) follows from the homogeneous cancellation and the remaining small-separation coefficient. If \(S_u(H)=\Pi_uH\Pi_u-\tfrac12\operatorname{tr}(\Pi_uH\Pi_u)\Pi_u\) is the trace-free screen projection of a symmetric spatial matrix and \(\eta=\sqrt{c_Ac_Y}/(c_A+c_Y)\), the leading symbol is
\[
 r^{-1}b_{-1}(x,u),\qquad
 b_{-1}=\frac1{4h}\left[
       -S_u(\nabla^2 f)\otimes \operatorname{diag}(c_A,c_Y)
       +\beta\eta(u\cdot\nabla f)\, I_\perp\otimes J\right].
\]
This uses the momentum reflection identifying the conjugate argument with the second displayed Fourier mode. The first term comes from \(t\otimes t\) in the pair. The factor \(i u\cdot t\) in the second becomes the spatial directional derivative. [Matched pair calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2083)

These symbols have rapidly decreasing Fourier coefficients in the momentum transfer, with one lower order in the remainder. This follows by expanding the explicit overlap, frequencies and analytic homogeneous match for \(|k-j|\le |k|/2\), and by rapid test Fourier decay outside that region. In particular \(B_f\) is bounded, and \(W^{-1/2}B_f\bar W^{-1/2}\) is Hilbert–Schmidt, since it has order \(-2\) on the three-dimensional lattice. The normalized pairing \(A_f^{-1/2}B_f\bar A_f^{-1/2}\) is Hilbert–Schmidt and has norm strictly below one by the positive doubled form. These are also the bounds used in the ground-shifted strong resolvent proof. They carry over with conjugate blocks and the finite species extension. [Ground-shifted strong resolvent construction](https://github.com/the-omega-institute/trureturing-experiments/pull/2054)

## The species denominator in the Sylvester trace

At each finite radius \(R\), write \(X_R\) for the solution of \(A_R X_R+X_R\bar A_R=B_R\). The finite diagonalized positive frequencies and a Schur complement give the determinant expansion of the ground energy,
\[
 E_R=-\tfrac12\operatorname{Tr}(B_R^*X_R)+E_{{\rm det},R}.
\]
In the complex case the two resolvents in the pair determinant are \((A_R+i\tau)^{-1}\) and \((\bar A_R-i\tau)^{-1}\); the second pair matrix is \(B_R^*\) since \(B_R\) is symmetric. In the first trace, integrating \([(a_i+i\tau)(a_m-i\tau)]^{-1}\) gives \(2\pi/(a_i+a_m)\), the same Sylvester denominator. The remaining integrated powers are bounded by the squared Hilbert–Schmidt norm of the product of the two relative pair factors, times the geometric powers of the uniform relative norm. Each relative factor has uniformly bounded Hilbert–Schmidt norm and has operator norm \(O((1+|\tau|)^{-1})\). The resulting summable majorant is uniform in \(R\). The weighted pair and inverse-operator convergence after free exterior padding gives convergence of \(E_{{\rm det},R}\) by dominated convergence. [Determinant expansion and finite remainder](https://github.com/the-omega-institute/trureturing-experiments/pull/2068)

Define an explicit order-\(-2\) Fourier matrix \(X^{(0)}\) using the principal symbol
\[
 x_{im}(x,u)=\frac{2h}{f(x)(c_i+c_m)}(b_{-1})_{im}(x,u).
\]
Here \(i,m\) index the two species and each entry acts on the corresponding screen. For instance use the Fourier coefficients of \(r^{-2}x(x,u)\) on the left at \(u=k/r\) and project both screen arguments. The leading product in \(A_fX^{(0)}+X^{(0)}\bar A_f\) is exactly \(B_f\), since the two principal number terms multiply that entry by \(f(c_i+c_m)/(2h)\). The product and adjoint estimates for rapidly decaying Fourier matrices give an order-\(-2\) Hilbert–Schmidt residual in the infinite matrix. At radial compression the two cross-boundary residuals have order \(-1\) with an additional arbitrarily fast tail in \(R-|k|\), because their intermediate momenta leave the cutoff. Their Hilbert–Schmidt norms are uniformly bounded and each fixed entry tends to zero. These are the boundary estimates of the single-species calculation, applied entrywise to the finite species matrices.

The exact \(X_R\), extended by zero, converges in Hilbert–Schmidt norm. The normalized pair is Hilbert–Schmidt and its Sylvester multiplier in the two spectral variables is \(\sqrt{a_i a_m}/(a_i+a_m)\). The weighted relative pair and positive number inverse converge with the same padded comparison used for one species. Thus the error of using \(P_R X^{(0)}P_R\) in the pair trace converges by pairing \(X_R\) with the residual. The compressed infinite residual converges strongly in Hilbert–Schmidt norm and the boundary residuals converge weakly there. The remaining trace is obtained from the leading diagonal product \(r^{-3}b_{-1}^*x\). Intermediate modes omitted from this trace have a diagonal of order \(-3\) and are localized at the boundary, with sum \(O(R^{-1})\). The order-\(-4\) error is absolutely summable. Integrating the homogeneous diagonal and comparing it with unit lattice cubes yields its angular coefficient times \(\log R\) and a convergent finite remainder.

The diagonal species contribution for \(i=m\) is weighted by \(1/(2c_i)\). The angular screen integral is \(8\pi|(\nabla^2 f)_{\rm tf}|^2/5\), so summing the two diagonal species gives the coefficient \((c_A+c_Y)/20\) above. For the two off-diagonal species entries, \(J_{im}\) has magnitude one and the screen identity has squared norm two. Integrating \((u\cdot\nabla f)^2\) gives \(4\pi|\nabla f|^2/3\), and the Sylvester denominator is \(c_A+c_Y\). This gives the second coefficient after inserting \(\eta^2=c_Ac_Y/(c_A+c_Y)^2\). The result is a subtraction for this coupled transverse quadratic block in its own homogeneous representation. The full nonlinear marked constraints remain open.

## Replay

The NumPy replay uses the actual unequal-speed doubled matrices for \(f=1+\epsilon\cos x\) and applies homogeneous matching in each momentum fiber. Its logarithmic prediction uses
\(\langle |(\nabla^2 f)_{\rm tf}|^2/f\rangle=\tfrac23[(1-\epsilon^2)^{-1/2}-1]\)
and \(\langle|\nabla f|^2/f\rangle=1-\sqrt{1-\epsilon^2}\).
It compares actual finite symplectic ground energies to that expression.

    python3 -B ch39-coupled-transverse-ground.py
