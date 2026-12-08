# The exact ground-energy logarithm of a positive transverse mediator row

For any strictly positive smooth spatial weight on the coordinate \(2\pi\)-torus, the vacuum-normal-ordered ground energy of the radial transverse cutoff has a local leading logarithm. With \(\hbar=1\), its coefficient is
\[
 E_R
    =-\frac{\pi c}{20hV}
       \left(\int_{\mathbb T^3}\frac{\lvert(\nabla^2 f)_{\mathrm{tf}}\rvert^2}{f}\,dx\right)\log R+O(1) .
\]
Here \(c=c_X/\ell\), \(h>0\) is the background expansion, \(V=(2\pi)^3\), and the subscript denotes the trace-free part in three spatial dimensions. This is the projected transverse quadratic generator on the aligned expanding marked-radiation slice. [Research issue #2065](https://github.com/the-omega-institute/trureturing-experiments/issues/2065) · [Ground-energy bounds](https://github.com/the-omega-institute/trureturing-experiments/pull/2049) · [Ground-shifted strong resolvent limit](https://github.com/the-omega-institute/trureturing-experiments/pull/2054)

## Reduction to a weighted pair trace

Use the number and pair matrices \(A_R,B_R\) in the matched harmonic oscillator variables, with pairing coefficient \(B_R/2\) in the ordered creation sum. In real standing waves both matrices are real symmetric. The positive doubled form has \(m W_R\le A_R\le M_1 W_R\) and a uniform relative pairing bound \(\|A_R^{-1/2}B_R A_R^{-1/2}\|\le q<1\). The latter matrix is uniformly Hilbert–Schmidt, and \(B_R\) is uniformly bounded. Here \(W_R\) has frequencies \(w_k=(c^2|k|^2+\mu^2)^{1/2}\), \(\mu>0\). These follow from the positive spatial weight and the pair kernel of the marked density. [Uniform operator bounds](https://github.com/the-omega-institute/trureturing-experiments/pull/2049)

The real doubled Hamiltonian matrix
\[
 D_R=\begin{pmatrix}A_R&B_R\\-B_R&-A_R\end{pmatrix}
\]
has eigenvalues in pairs \(\pm\xi_i\), where \(\xi_i>0\) are its diagonalized oscillator frequencies. The normal-ordered ground energy is \(\tfrac12\sum_i (\xi_i-a_i)\), with \(a_i\) the eigenvalues of \(A_R\). Schur complementation at imaginary frequency gives
\[
 E_R=\frac1{4\pi}\int_{\mathbb R}\log\det(I-T_R(\tau))\,d\tau,\qquad
 T_R(\tau)=(A_R+i\tau)^{-1}B_R(A_R-i\tau)^{-1}B_R .
\]
Indeed the determinant is the ratio of \(\prod_i(\xi_i^2+\tau^2)\) to \(\prod_i(a_i^2+\tau^2)\), and integrating the logarithm of each ratio gives \(2\pi(\xi_i-a_i)\). [Finite quadratic diagonalization and ground energy](https://arxiv.org/pdf/1608.03289#page=10)

Take the complex square roots of \(A_R\pm i\tau\) using the principal branch. The determinant and traces of powers of \(T_R\) are unchanged if it is conjugated to a product \(C_+C_-\), where
\[
 C_\pm=(A_R\pm i\tau)^{-1/2}B_R(A_R\mp i\tau)^{-1/2}.
\]
Each factor has operator norm at most \(q\) and Hilbert–Schmidt norm uniformly bounded by the relative pairing bound in that norm. It also has operator norm at most \(C(1+|\tau|)^{-1}\) using the uniform gap and bounded \(B_R\). Thus the product has norm at most \(q^2\) and Hilbert–Schmidt norm \(O((1+|\tau|)^{-1})\) uniformly in \(R\). The trace of any power of order \(j\ge2\) is bounded by \(q^{2(j-2)}\|C_+C_-\|_{\rm HS}^2\). The integral of the logarithmic series after its first term is consequently \(O(1)\), uniformly in \(R\).

In an eigenbasis of \(A_R\), the integral in the first term uses
\(\int_{\mathbb R}[(a_i+i\tau)(a_j-i\tau)]^{-1}d\tau=2\pi/(a_i+a_j)\).
If \(X_R\) solves \(A_R X_R+X_R A_R=B_R\), this yields
\[
  E_R=-\tfrac12 \operatorname{Tr}(B_R^*X_R)+O(1).
\]

## Fourier coefficients and the radial boundary

Use the complex Fourier basis with the real conjugation identified by momentum reversal. The pair matrix above is then represented by the actual two-creation coefficient with its second momentum reversed, with a factor of two to match the definition of \(B_R\). Work with \(3\times3\) blocks in the ambient vector space and put zero outside the transverse projections. Let \(r=|k|\) and \(u=k/r\), and denote orthogonal projection onto \(u^\perp\) by \(\Pi_u\).

The principal matrix symbols in the infinite Fourier lattice are \(r\,a_1(x,u)\) and \(r^{-1}b_{-1}(x,u)\), with
\[
  a_1=\frac{cf(x)}{2h}\Pi_u,\qquad
  b_{-1}=\frac{c}{4h}\left[-\Pi_u\nabla^2f(x)\Pi_u+
           \tfrac12\operatorname{tr}(\Pi_u\nabla^2f(x)\Pi_u)\Pi_u\right].
\]
The second identity is the transverse pair numerator of the marked model at the fixed total momentum \(t=k-j\), divided by the matched frequencies and multiplied by \(1/(4h)\). The Fourier Hessian supplies the tensor \(-t\otimes t\) and its screen trace. The first identity follows from the same quadratic form in the number channel, where the kinetic contribution has positive sign and the curl contraction has the same sign as the gradient energy. Their leading terms both contribute \(c r f/(4h)\). The mass terms and polarization changes are lower order. [Explicit pair numerator](https://github.com/the-omega-institute/trureturing-experiments/pull/2042)

Here are the estimates that allow use of these symbols at the sharp radial boundary. Say that a Fourier matrix has order \(j\) in the estimates below if, for every \(N\), its \(k,l\) entry has norm at most \(C_N\langle k-l\rangle^{-N}\langle k\rangle^j\). If its leading symbol is \(r^j z(x,u)\), its leading entry is \(r^j\widehat z(k-l,u)\) up to a matrix of order \(j-1\). For \(A\) and \(B\) these estimates follow from the smooth \(f\) Fourier coefficients. For \(|k-l|\le |k|/2\), expand \(w_l\) and \(\Pi_l\) about the direction of \(k\). In the number channel this leaves an order-zero remainder. In the pairing channel use the exact numerator
\[
 \Pi_k\left[-\tfrac12\left(c^2|k-l|^2-(w_k-w_l)^2\right)I+
               c^2(k-l)\otimes(k-l)\right]\Pi_l .
\]
Its leading symbol has the displayed trace-free screen form, with remainders of order \(-2\) after division by \(\sqrt{w_k w_l}\). In both channels the expansion errors have at most polynomial growth in \(|k-l|\), absorbed by the decay of \(\widehat f(k-l)\). The region \(|k-l|>|k|/2\) permits arbitrary extra powers of \(\langle k\rangle^{-1}\) by that same decay.

Products have summed orders and multiplied leading symbols. To see this directly, write the product entry as a sum over its intermediate mode \(m\). For \(|m-k|\le|k|/2\), replacing its leading symbol factors \(|m|^j z(x,m/|m|)\) by their values at \(k\) has an error at most \(C |m-k|\,|k|^{j-1}\), with the same rapid Fourier decay. Use convolution of those decays and the polynomial weight comparison \(\langle m\rangle^\alpha\le C_\alpha\langle k\rangle^\alpha\langle k-m\rangle^{|\alpha|}\). The region \(|m-k|>|k|/2\) has arbitrarily high extra decay. Adjoints have adjoint leading symbols by the same expansion. These estimates also apply to \(T_g=\Pi g\Pi\) for smooth \(g\), of order zero with leading symbol \(g\Pi_u\).

Define
\[
 X^{(0)}=h\, T_{1/f} W^{-1}B .
\]
It has order \(-2\) and leading symbol \((h/(cf))r^{-2} b_{-1}\). The product rule gives \(AX^{(0)}+X^{(0)}A-B\) of order \(-2\), since each of the two leading products is \(B/2\). Every matrix of order \(-2\) is Hilbert–Schmidt in dimension three. At radial compression \(P_R\), there are two additional products with an intermediate mode outside the ball. The product of orders \(1\) and \(-2\) across this boundary has an entry bounded, for arbitrary \(N\), by
\[
 C_N \langle k\rangle^{-1}\langle k-l\rangle^{-N}
       (1+R-|k|)^{-N},\qquad |k|,|l|\le R .
\]
Indeed the first step across the boundary has \(|k-m|\ge R-|k|\), and its rapid decay can be split between that factor and convolution. Squaring and summing first over columns and then over unit radial shells inside the ball gives \(O(1)\), since each shell has \(O((1+|k|)^2)\) sites. Thus
\[
 A_R(P_R X^{(0)}P_R)+(P_R X^{(0)}P_R)A_R-B_R
\]
is uniformly Hilbert–Schmidt.

Use the positive Sylvester operator \(\mathcal L_R(Y)=A_RY+YA_R\) on Hilbert–Schmidt matrices and let \(\mathcal R_R=\mathcal L_R(P_RX^{(0)}P_R)-B_R\). In the eigenbasis of \(A_R\), each entry of \(X_R=\mathcal L_R^{-1}B_R\) is the corresponding entry of \(A_R^{-1/2} B_R A_R^{-1/2}\) multiplied by \(\sqrt{a_i a_j}/(a_i+a_j)\), at most \(1/2\). Thus \(X_R\) is uniformly Hilbert–Schmidt. By self-adjointness of \(\mathcal L_R\) in that inner product, the trace error is \(-\operatorname{Tr}(X_R^*\mathcal R_R)\). Both factors have uniform Hilbert–Schmidt bounds, so
\[
 \operatorname{Tr}(B_R^*X_R)
   =\operatorname{Tr}\bigl(B_R^* P_R X^{(0)}P_R\bigr)+O(1).
\]
In the latter trace the missing intermediate modes from \(B^*X^{(0)}\) give \(O(1)\) by the same boundary estimate, now of product order \(-3\) on the diagonal. Consequently it suffices to sum the leading diagonal from the product symbol
\[
  r^{-3}\,\frac{h}{cf(x)}\, b_{-1}^* b_{-1}.
\]
The order-\(-4\) error is summable. Summing the degree-\(-3\) diagonal over the radial lattice gives \(\log R\) times the spherical integral of its coefficient and a bounded error, by comparing with the integral over unit lattice cubes. The angular coefficient is smooth, so the resulting per-cell gradient error is \(O(r^{-4})\).

For a real symmetric Hessian \(S\), the angular integral of the squared norm of its trace-free transverse screen part is \(8\pi\|S_{\mathrm{tf}}\|^2/5\). This integral is an orthogonally invariant quadratic form on symmetric matrices and vanishes on scalar matrices. Evaluate it at \(S=t\otimes t\): the screen norm squared is \(|\Pi_u t|^4/2\), its angular integral is \(16\pi|t|^4/15\), and \(\|S_{\mathrm{tf}}\|^2=2|t|^4/3\). Substitution gives the coefficient in the opening formula. On the torus a smooth nonconstant \(f\) has nonzero trace-free Hessian, as can be checked harmonic by harmonic.

## The finite remainder at a fixed radial convention

The remainder after subtracting the displayed logarithm converges to a finite number for this radial cutoff. The weighted number and pairing matrices and their finite-radius compressions have the inverse-operator and Hilbert–Schmidt convergence established in #2054, with a free exterior used for comparison. The normalized Sylvester solutions \(X_R\), extended by zero, therefore converge in Hilbert–Schmidt norm. The residual \(\mathcal R_R\) is the compression of the fixed order-\(-2\) Hilbert–Schmidt remainder plus the two boundary products. The boundary products are uniformly Hilbert–Schmidt and every fixed matrix entry tends to zero, so they tend weakly to zero in that space. Their inner product with \(X_R\) converges. The missing order-\(-3\) product diagonal at the boundary sums to \(O(R^{-1})\). The order-\(-4\) terms are absolutely summable. The leading homogeneous diagonal sum minus its integral logarithm has a limit because the unit-cube errors are absolutely summable and the terminal unit-thickness shell contributes \(O(R^{-1})\).

For each \(\tau\), the two determinant factors \(C_{\pm,R}\) also converge in Hilbert–Schmidt norm after extension and padding. To see this, express them by their normalized pair matrix and the bounded functions \((1\pm i\tau A_R^{-1})^{-1/2}\) on both sides. Norm convergence of the inverse gives norm convergence of these outside factors. The logarithmic series terms of degree two and higher converge by the uniform integrable bound already used above. All contributions to the subtracted energy thus have finite limits. This specifies the subtraction up to a convention-dependent finite constant at this radial cutoff. [Convergence of the weighted pair and Sylvester matrices](https://github.com/the-omega-institute/trureturing-experiments/pull/2054)

## Replay

The script uses NumPy for real symmetric matrix eigendecomposition. The replay was checked with NumPy 2.5.5.

    python3 -B ch39-transverse-ground-log.py

For \(f=1+\epsilon\cos x\) the coefficient reduces to
\(-\pi c\,((1-\epsilon^2)^{-1/2}-1)/(30h)\).
The code diagonalizes the finite matrix in each perpendicular momentum and polarization block. It compares the exact finite-matrix ground energy increments with the projected Hessian formula. The analytic proof uses arbitrary smooth positive \(f\).
