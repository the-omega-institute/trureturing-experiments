# A phase-square inequality for two marked singular slots

## Hypotheses

Let \(P:\mathcal V\to\mathbb C^{n\times n}\) be a complex-linear pencil on a finite-dimensional complex Hilbert space, with \(\|P(w)\|_{\mathrm{op}}\le\|w\|\) for every \(w\). Fix a unit mark \(w_0\), and choose matching left and right singular bases so that \(P(w_0)=D=\operatorname{diag}(d_i)\), with \(0\le d_i\le1\). Choose distinct singular indices \(a,b\), a complex subspace \(W\subset w_0^\perp\) of dimension \(m\ge1\), and an orthonormal basis \(u_1,\ldots,u_m\) of \(W\). Write \(A_j=P(u_j)\). The result holds for every \(s>1\), integer \(k\ge0\), and unit complex \(\omega\), including zero and repeated singular values.

## Inequality

Put \(r=s^2-1\), \(G=s^2I-D^2\), \(R_j=A_jG^{-1}A_j^*\), and \(S_j=A_j^*G^{-1}A_j\). Define
\[
 H=\frac{rs}{2(m+k)}\left(\sum_{j=1}^m(R_j+S_j)+k(R_1+S_1)\right),\qquad
 J=\frac{rs}{2(m+k)}\left(\sum_{j=1}^m(R_j-S_j)+k(R_1-S_1)\right),
\]
\[
 T=\frac{r(k+1)}{2(m+k)}\,\omega A_1DG^{-1}A_1,\qquad
 L_a=s-d_a-H_{aa}-2\operatorname{Re}T_{aa},\qquad
 U_b=s+d_b-H_{bb}+2\operatorname{Re}T_{bb}.
\]
Then \(L_a,U_b\ge0\), and
\[
 \boxed{\displaystyle L_a U_b\ \ge\
    \left|-J_{ab}+T_{ab}-\overline{T_{ba}}\right|^2.}
\]
The same formula holds after interchanging \(a,b\). When \((A_1DG^{-1}A_1)_{aa}\ne0\), its conjugate phase for \(\omega\) minimizes the first diagonal reserve. The modulus keeps both the difference of the two directed energies and the antisymmetric part of the shared second harmonic. Using two minus vectors retains the sum of the directed energies. The separating example satisfies the corresponding same-sign estimates on the full perpendicular space.

## Derivation

For a unit \(v\in W\) let \(A=P(v)\). Set
\[
 K=\begin{pmatrix}sI&D\\D&sI\end{pmatrix},\qquad
 L=\sqrt r\begin{pmatrix}0&A\\0&0\end{pmatrix}.
\]
The eigenvalues of \(K\) are \(s\pm d_i>0\). The cap on \((w_0+z\sqrt r\,v)/s\) gives \(K+zL+\bar z L^*\succeq0\) for every unit \(z\). Apply the frozen evaluated phase-square theorem to an arbitrary \(x\). With \(B=LK^{-1}L^*+L^*K^{-1}L\) and \(C=LK^{-1}L\), its conclusion is \(x^*Bx+2|x^*Cx|\le x^*Kx\). This gives \(K-B-\eta C-\bar\eta C^*\succeq0\) for every unit \(\eta\), since \(2\operatorname{Re}(\eta x^*Cx)\le2|x^*Cx|\) for all \(x\). [Frozen OptimizedPhaseSquare.evaluated_phase_square_bound](https://github.com/the-omega-institute/trureturing/blob/87b2261d77626075da005b7f5192674660d6fc3b/D5/S3/Quantum/BlockNorm/OptimizedPhaseSquare.lean#L121)

The diagonal blocks of \(K^{-1}\) are \(sG^{-1}\), and its off-diagonal blocks are \(-DG^{-1}\). Accordingly the defect matrix has diagonal blocks \(sI-rs\,AG^{-1}A^*\), \(sI-rs\,A^*G^{-1}A\), and upper-right block \(D+r\eta ADG^{-1}A\). Compress it to the orthonormal pair \((e_a,-e_a)/\sqrt2,(e_b,e_b)/\sqrt2\). Its diagonal and off-diagonal entries are the expressions in the inequality before averaging, with
\[
 H(v)=\frac{rs}{2}(AG^{-1}A^*+A^*G^{-1}A),\qquad
 J(v)=\frac{rs}{2}(AG^{-1}A^*-A^*G^{-1}A),\qquad
 T(v)=\frac r2\eta ADG^{-1}A .
\]

Use a finite average with weights \(p_j=(1+k\delta_{j1})/(m+k)\). For each \(j\), average equally over \(u_j\) and \(iu_j\). For \(j=1\) use phases \(\omega,-\omega\) on the two terms. For \(j>1\) use the same phase on both terms, so their second harmonics cancel. The directed terms do not depend on each direction's phase. The two surviving weighted terms give \(H,J\), and the surviving harmonic gives \(T\). Averages of positive semidefinite matrices are positive semidefinite. Their two diagonal inequalities and determinant give the claim. The same derivation applies to any probability weights \(p_j\), by replacing the normalized factors in \(H,J\) with \(p_j\) and that of \(T\) with \(p_1\).

## Lower and upper pencils

For the lower pencil, let the Hermitian PSD Gram on \(\mathbb C^5\otimes\mathbb C^5\) have expectation at most one on every unit product and leading-five sum at least \(1429/100\). Its positive leading-five truncation preserves the cap. Vectorizing its square-root weighted eigenvectors bounds the Euclidean norm of the vector of product pairings by one. Dualizing gives the homogeneous complex pencil cap in the coefficient slot, and permuting the three factors preserves the trilinear cap. Fix the least-spread slot before choosing the mark, resolving ties once. At the lower crossing \(u=65441/200000\) take \(W=w_0^\perp\), \(m=4\), with both marked singular indices taken in the same slice. The proof covers \(R\ge u\) and \(R\le u\), including the equality seam and zero fifth singular value.

For the upper exchange, keep the fixed least-spread slot and its crossing \(u=26137/100000\). On each actual paired rank-drop compression \(G_{\rm w}=\operatorname{diag}(\beta_1,\beta_2)\), \(E\), the proven cap is \(\|\xi G_{\rm w}+\lambda E\|_{\rm op}\le\sqrt{|\xi|^2+|\lambda|^2}\) for complex \(\xi,\lambda\). Apply the result with \(D=G_{\rm w}\), \(A_1=E\), \(m=1\), \(a=1,b=2\), also testing the reversed pair. The weight cancels for \(m=1\). Using the actual common compression supplies the directed entries and phase products on both upper branches. The off-diagonal expressions use entries of \(E\) beyond its erased-norm floor. An improved certified spread interval remains open for this inequality.

## Exact separating control

Set \(d=4/5,\ e=799/1000,\ p=17/20,\ q=7/25,\ \zeta=(3+4i)/5\). On two matrix modes let
\[
 D=\operatorname{diag}(d,e),\qquad
 A=\frac1{200}\begin{pmatrix}113&57\\-57&-113\end{pmatrix},
 \qquad A_1=\zeta A .
\]
Pad \(D,A_1\) by zero in dimension five and put \(A_2=A_3=A_4=0\) for the four-dimensional perpendicular test. On the line version use just the displayed matrices. Both \(D\) and the perpendicular pencil are contractions, with \(\|D\|=d,\ \|A_1\|=p\). In fact a real orthogonal similarity turns \(A\) into the off-diagonal matrix with entries \(p,q\), and \(A^2=pqI_2\).

At \(a=1,b=2,\ s=13/10,\ k=256,\ \omega=\bar\zeta^2=(-7-24i)/25\), the weighted four-dimensional compression is
\[
 \frac{1}{1091480000000}
 \begin{pmatrix}
 41650552477 & 296853239547\\
 296853239547 & 2056867310317
 \end{pmatrix}.
\]
Its determinant is \(-29206598177281/14189240000000000\). Uniform averaging over the cap phase in the same weighted compression deletes \(T\) and gives positive determinant \(20748497917704747/98149240000000000\), with positive diagonals. The \(m=1\) compression of the same control has determinant \(-58926770261/4198000000000\). A literal product-cap failure is also exact. At \(s=5/4\) use \(z=\bar\zeta\), so the unnormalized candidate is \(N=D+(3/4)A\). The determinant of \((25/16)I-N^*N\) is \(-4102575759/640000000000\). Halving \(A_1\) gives a capped comparison pencil by \(\|D\|^2+\|A_1/2\|^2<1\).

The control passes the following earlier constraints.

- **Same-sign phase-square family at every radius and direction.** Put \(\delta=d-e=1/1000\). On the active block the norm of \(AG^{-1}A^*+A^*G^{-1}A\) is at most \((p^2+q^2)/(s^2-d^2)\), using \(G^{-1}\preceq I/(s^2-d^2)\) and \(AA^*+A^*A=(p^2+q^2)I_2\). The derivative of \(x/(s^2-x^2)\) is \((s^2+x^2)/(s^2-x^2)^2\). Comparing the weights at \(d,e\) gives
\[
 \|ADG^{-1}A\|\le\frac{dpq+\delta p^2(1+d^2)/(1-d^2)}{s^2-d^2}
 <\frac{dpq+1/250}{s^2-d^2}.
\]
Thus the entire minus block passes if \(2(s-d)(s^2-d^2)-(s^2-1)\{s(p^2+q^2)+2dpq+1/125\}>0\). In \(s-1\) the cubic coefficient is \(11991/10000>0\) and its remaining quadratic has positive constant and leading coefficients and discriminant \(-4698191/25000000\). The plus block at any phase is the minus block at the opposite phase plus \(2D\). The padding is decoupled. Multiplication of \(A_1\) by \(v_1\) decreases its quadratic charge by \(|v_1|^2\) and only changes the phase of the harmonic, already covered. This verifies all separate-coordinate tests and the joint same-sign tests.
- **Directed estimates of the pencil and its adjoint at every radius.** On the active block, replace \(G^{-1}\) by \(I/(s^2-d^2)\) in the two positive terms of the directed inequality. The error in replacing \(D AA^*D\) by \(d^2 AA^*\) is bounded in operator norm by \(2d\delta p^2\), with the same bound after adjoint. The largest eigenvalue of \(d^2 AA^*+s^2A^*A\) is \(s^2p^2+d^2q^2\), as seen in the off-diagonal frame. Thus it suffices to show \((s^2-d^2)^2-r(s^2p^2+d^2q^2+2d\delta p^2)>0\). In \(r\) this quadratic has positive constant and leading coefficients and discriminant \(-2202470559/15625000000\).
- **Actual caps at four fixed phases at every radius.** As \(v\) can rotate by a common phase, this specific cap claim is for the listed canonical direction \(u_1\) and its attenuations by real factors in \([0,1]\). At \(z\in\{1,-1,i,-i\}\) one has \(|\operatorname{Re}(z\zeta)|\le4/5\). First take base \(dI\) on the two active modes. In the off-diagonal frame test the stronger operator norm bound \((1-\delta)s\). With \(\kappa=(1-\delta)^2\) and \(g=\kappa-d^2+\kappa r\), the two defect diagonals are \(g-rp^2,g-rq^2>0\). The determinant is at least \((g-rp^2)(g-rq^2)-rd^2((p-q)^2+4pq(4/5)^2)\). Its quadratic in \(r\) has positive constant and leading coefficients and discriminant \(-10097328636180211599/100000000000000000000\). Changing the base to \(D\) costs at most \(\delta\), so the bound \(s\) follows. Convexity gives the stated attenuations.
- **Actual full-phase caps at the inherited ratios \(13,14,15\).** For \(0\le t\le1/\sqrt{13}\), \(\|D+tzA_1\|\le d+pt<\sqrt{1+t^2}\) for all unit \(z\). The difference \(\sqrt{1+t^2}-d-pt\) is decreasing on this interval because \(p>1/\sqrt{14}\). Its right endpoint is positive by \(18/5<\sqrt{13}\) and \(d+5p/18<83/80<\sqrt{14/13}\). Set \(t=1/\sqrt n\) for the ratios \(n=13,14,15\). This tests the actual phase cap at those ratios on the control. The separation concerns cap inequalities on a coefficient pencil. A separating point in the scalar trial-\(1429/100\) frontier remains open.

## Exact replay

The phase-square input is the frozen evaluated estimate from trureturing. The same marked dilation supplies the two opposite-sign directions used here. [Evaluated phase-square theorem](https://github.com/the-omega-institute/trureturing/pull/43829) · [Marked phase-square experiment](../perpendicular-phase-square/README.md)

Run from the repository root.

    python3 -IBS experiments/quantum-geometry/replay/complex-five-by-five-prefix-interval/mixed-sign-phase-gram/replay.py

The script reconstructs both separating minors and the all-radius polynomial certificates with exact fractions. The separating matrices test the strength of the inequalities under the stated comparisons. The full-spread exclusion at trial \(1429/100\) remains open.
