# Separate material and gravitational shift fluctuations

On the marked axial linear reference, calibrated clock windows can vary their material and gravitational shift moments independently. At axial cutoff \(N\), the critical changes of these two moments are of respective orders \(N^{-5/2}\) and \(N^{-1/2}\). Their spatial Wick contrasts have a joint Gaussian limit with a positive-definite two-by-two covariance matrix. [Research issue #1911](https://github.com/the-omega-institute/trureturing-experiments/issues/1911) · [Spatial Gaussian law for a translated window](https://github.com/the-omega-institute/trureturing-experiments/pull/1910)

## Physical clock windows with prescribed moments

In the axial two-clock shear, let \(F,G\) be proper-time primitives of \(S_0,S_1\), respectively. On the small positive-density expanding homogeneous fixed-shear branch, \(F'>0\) and \(G\circ F^{-1}\) is strictly concave, because \(S_1/S_0\) decreases. Choose three smooth calibrated probability bumps on ordered narrow time windows. Their expectation pairs \((\mathbb E F,\mathbb E G)\) are noncollinear by continuity from the three center times. Take their equal mixture as the reference clock. Perturbing its three mixture weights with sum fixed to one gives a linear isomorphism from the sum-zero weight space to the two moment differences. For fixed \(a,b\in\mathbb R\), the unique weight perturbations giving
\[
 C_N=aN^{-5/2},\qquad K_N=bN^{-1/2}
\]
tend to zero. The perturbed weights are therefore positive for all sufficiently large \(N\). Dividing the calibrated densities by \(\gamma^{11}\) gives the actual proper-time clock densities up to normalization. This realizes every fixed finite list of pairs \((a,b)\) against one reference state. [Exact axial two-clock shear](https://github.com/the-omega-institute/trureturing-experiments/tree/75af448cee6c79ef9d7a2a3fb2f865ab0d9db03f/experiments/quantum-geometry/two-clock-wick) · [Physical matched-material clock construction](https://github.com/the-omega-institute/trureturing-experiments/tree/20ce5eb0175537de73608fa4af8928bcb8b17ede/experiments/quantum-geometry/two-clock-domain)

## A real dilation with two scales

Use the balanced Fock representation at the reference window and normalized Haar measure \(dx/(2\pi)\). On the nonzero real Fourier modes up to cutoff \(N\), the centered quadratic contrast against a real smooth \(f\) has the form
\[
 X_N(a,b;f)=q^{\mathsf T}B_Np+p^{\mathsf T}B_N^{\mathsf T}q+R_N,
 \qquad
 B_N=C_N |D|F_f|D|+K_N |D|F_f|D|^{-1}.
\]
Here \(F_f=P_NM_fP_N\), \(D=-i\partial_x\), and \(|D|^{-1}\) acts on the retained nonzero modes. The formula follows from the clock shear \(\lambda_n=-D_0(C_N+K_N/n^2)\). The remainder is the centered \(p,p\) term with matrix \(\Lambda W F_f W\Lambda\), where \(\Lambda\) has entries \(\lambda_n\) and \(W\) has entries \(n/\sqrt{D_0}\).

The inverse-derivative matrix has operator norm bounded uniformly in \(N\). For \(v=|D|^{-1}P_Nu\),
\[
 \bigl\||D|P_N(fv)\bigr\|_2
 \le \|(fv)'\|_2
 \le(\|f'\|_\infty+\|f\|_\infty)\|u\|_2.
\]
The first term of \(B_N\) has operator norm \(O(|C_N|N^2)\). Therefore \(\|B_N\|_{\rm op}=O(N^{-1/2})\) and \(\|B_N\|_{\rm HS}=O(1)\), using its \(2N\) modes. Since \(\|\Lambda\|_{\rm op}=O(N^{-1/2})\), the Hilbert–Schmidt norm of the centered remainder matrix is \(O(N^{-1/2})\).

The leading quadratic implements the real dilation with matrix \(e^{2tB_N^{\mathsf T}}\) in oscillator position coordinates. The factors preserve Lebesgue \(L^2\) with the positive determinant normalization. For a fixed product, the logarithm of its positive singular-value matrix equals \(2\sum_i t_i\,\mathrm{Sym}(B_{i,N})+o_{\rm HS}(1)\), where \(\mathrm{Sym}(B)=(B+B^{\mathsf T})/2\). This follows by expanding the exponentials and the matrix logarithm about the identity, using their small operator norms and bounded Hilbert–Schmidt norms. The real dilation vacuum overlap is the inverse square root of the determinant of the hyperbolic cosine of that logarithm. Thus the antisymmetric part contributes only to higher-order errors in the ordered characteristic limit. The centered remainder has vanishing norm relative to the particle-number graph norm. The argument with Duhamel and fixed finite-mode tests applies to these real dilations because their matrices and inverses are uniformly bounded, and their differences from the identity have bounded Hilbert–Schmidt norm. The characteristic products therefore converge in the weak operator topology on Fock space to scalar Gaussian characteristic values.

## The covariance matrix

For complex Fourier modes \(n,m\ne0\), the entry of \(\mathrm{Sym}(B_N)\) is
\[
 \widehat f(n-m)N^{-1/2}
 \left(a\frac{|n m|}{N^2}
       +\frac b2\left(\frac{|n|}{|m|}+\frac{|m|}{|n|}\right)\right).
\]
For a fixed lag \(p=n-m\), the normalized sum of products of the weights for \((a,b)\) and \((a',b')\) tends to
\[
 \int_{-1}^1(a x^2+b)(a' x^2+b')\,dx
 =2\left(\frac{aa'}{5}+\frac{ab'+a'b}{3}+bb'\right).
\]
Indeed the ratio terms tend to one when \(n/N\) tends to a nonzero value. The finitely many endpoints and any shrinking neighborhood of \(n/N=0\) make a vanishing Riemann contribution at fixed lag. Both ratios are bounded by \(1+|p|\), uniformly in the retained modes. Smoothness yields summability against the resulting polynomial bound, giving dominated convergence over lags. The leading vacuum two-point function has the extra factor two from two-particle contraction, and the centered remainders vanish on the vacuum. Thus the joint covariance is
\[
 4\left(\frac{aa'}5+\frac{ab'+a'b}3+bb'\right)\langle f,g\rangle.
\]
The same covariance occurs in the ordered characteristic products by the dilation determinant. In the two moment directions its matrix is \(4\bigl(\begin{smallmatrix}1/5&1/3\\1/3&1\end{smallmatrix}\bigr)\), with determinant \(64/45>0\). One can express the limit through independent spatial white noises \(W_0,W_2\) of unit intensity as
\[
 X(a,b;f)=2(b+a/3)\,W_0(f)+\frac{4a}{\sqrt{45}}\,W_2(f).
\]
With equal leading material moments, a pure gravitational shift change gives a nondegenerate limit at \(N^{-1/2}\). The two changes give linearly independent fluctuation directions in the projected model.

## Replay

The standard-library replay checks exact moment tuning, Fourier trace normalization and the covariance determinant.

~~~sh
python3 -B ch39-two-moment-clock-fluctuations.py
~~~
