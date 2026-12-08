# A self-adjointness transition in the one-standing-mode radiation quartic

Fix a positive conformal reading of the regular marked ADM radiation model on the coordinate \(2\pi\)-torus. Keep the inversion-even local zero-circulation section and restrict to one scalar standing Fourier mode along the first axis. Let \(a\) denote the scale factor, \(h>0\) the reference proper-time expansion, \(\Pi_*=M^2a^3h\), and \(\mathcal V=(2\pi)^3\). Use a fixed nonzero quartic coupling \(\lambda^2\) and the pure degree-four Wick ordering in the linear canonical scalar oscillator at this reading. The autonomous operator in this experiment also includes the positive free oscillator Hamiltonian. [Classical quartic constraint](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md) · [One-mode question](https://github.com/the-omega-institute/trureturing-experiments/issues/2277)

There are three values of \(X=(N/(ah))^2>0\) where the quartic principal symbol has a repeated projective root. They lie in \((0.109,0.111)\), \((0.112,0.113)\), and \((9.324,9.325)\). Below the first value the symbol is negative definite and the oscillator Hamiltonian is essentially self-adjoint. On the successive open intervals above that value its deficiency indices are \((2,2),(4,4),(2,2)\). The three transition values are left open for the deficiency indices.

## Planar quartic

Set \(Q=\operatorname{diag}(2,-1,-1)\), \(u=A\cos(Nx^1)\), \(p=B\cos(Nx^1)\), \(S=uQ\) and \(P=\Pi_*pQ/6\). The common formal amplitude may be inserted in both \(u,p\) to read off homogeneous degrees. At every finite order all momenta are on one axis. The gravitational momentum row is longitudinal with a zero mean by parity. The vector solve gives zero, and the scalar trace solve retains its mean and all intermediate harmonics. The exact planar row follows from \(\gamma=a^2\operatorname{diag}(e^{2u},e^{-u},e^{-u})\) and the commuting \(S,P\). Put \(D=(ah)^{-1}\partial_1\) and \(\widehat T=T/\Pi_*\). The dimensionless curvature and gravitational momentum expressions in the scalar row are
\[
 \mathcal R=e^{-2u}\bigl(2D^2u-\tfrac72(Du)^2\bigr),\qquad
 C=pDu-\tfrac23D(p+\widehat T).
\]
The degree-four constraint uses
\[
 0=\frac{p^2-\widehat T^2}{3}-\frac{\mathcal R}{2}
       +3+\frac{e^{-2u}C^2}{8}
           -\frac{e^{-4u}C^4}{768}
       +O(\text{amplitude}^6).
\]
The final error concerns the fluid energy expansion in the squared momentum. The trace coefficients are computed on the branch \(\widehat T_0=-3\) by dividing the negative residual at each degree by \(2\). In particular \(\widehat T_1=-(XA/2)\cos(Nx^1)\). Let \(W=B-XA/2\) so the linear momentum source is proportional to \(W\). The cubic integrated Hamiltonian vanishes because three nonzero standing signs cannot sum to zero.

Write the quartic conformal Hamiltonian per \(ah\Pi_*\mathcal V\) as \(F_X(A,W)=-2\langle\widehat T_4\rangle\). Collecting powers of \(A,W\) in the residual and integrating the Fourier mean gives

| Monomial | Coefficient in \(F_X\) |
|---|---|
| \(A^4\) | \(-X/16-307X^2/1536+55X^3/1152\) |
| \(A^3W\) | \(-77X^2/576-77X^3/3456\) |
| \(A^2W^2\) | \(29X/288+5X^2/1152+5X^3/1728\) |
| \(AW^3\) | \(X/108+X^2/432-X^3/15552\) |
| \(W^4\) | \(-1/288+X/2592-X^2/5184-X^3/46656\) |

For example, \(A=0\) gives \(-(X^3+9X^2-18X+162)/46656\) at \(W=1\), the pure standing momentum ray. The whole table can be computed using the first-harmonic input \(\cos(Nx^1)\), the rules \(D e^{imNx^1}=im\sqrt X e^{imNx^1}\), and the trace residual above with degree at most four. Each product uses the full Fourier convolution. At fixed \(X\), the change to normalized scalar quadratures is an invertible real linear substitution. It preserves the projective zeros and signs of this homogeneous quartic. [Negative pure momentum direction](https://github.com/the-omega-institute/trureturing-experiments/blob/1879582951ad41c181ab686f4e009acc3037d844/experiments/quantum-geometry/radiation-collinear-negative-quartic/README.md)

## Root counts and signs

For \(p_X(y)=-746496 F_X(1,y)\), the coefficient of \(y^4\) is strictly positive for \(X\ge0\), so the \(A=0\) direction contributes no projective zero. If the coefficient vector of \(p_X\) in descending order is \((a_4,a_3,a_2,a_1,a_0)\), use
\[
 I_4=12a_4a_0-3a_3a_1+a_2^2,\qquad
 J_4=72a_4a_2a_0+9a_3a_2a_1-27a_4a_1^2-27a_3^2a_0-2a_2^3.
\]
The quartic discriminant has the sign and zeros of \(4I_4^3-J_4^2=914039610015744\, X^3\,D(X)\). The ascending coefficients of \(D\) are
\[
\begin{split}
(&13374150672384,-188584812085248,179568579649536,3602784624581376,\\
 &2508310183041792,2036554793150976,755143527579264,305760993362928,\\
 &67586286378384,14363183103720,1769387333832,48744245316,\\
 &-25441433064,-2770951721,-68618388,-1046628).
\end{split}
\]
Exact rational Sturm remainders have consecutive degrees down to zero. Their sign variations at \(0,+\infty\) are \(8,5\), with a drop of one across each of the three isolating intervals stated above. The three positive roots are simple. At representative values \(X=1/10,111/1000,1,10\), the Sturm counts of real roots of \(p_X\) are respectively \(0,2,4,2\). These counts persist on each of the four open intervals because the leading coefficient stays positive and the discriminant stays nonzero. At a simple zero of the discriminant exactly one double root occurs. Multiple repeated roots or a root of multiplicity at least three would give two independent kernel directions in the resultant matrix and hence a vanishing first derivative of its determinant. The double root is real because a nonreal one would have a repeated conjugate. At the first value the other two roots are nonreal, so \(F_X\le0\) with a single zero direction. At the last two values two simple real roots remain, so \(F_X\) is indefinite. The latter also holds on all open intervals after the first transition. At the first transition the quadratic free term yields arbitrarily large positive coherent expectations along the quartic zero direction. This case has a form unbounded on both sides.

## Operator domains away from the repeated roots

The pure Wick Hamiltonian is a real Weyl polynomial of the form \(P_4(q,\xi)+P_2(q,\xi)+P_0\). The leading \(P_4\) is the given quartic, including the nonzero square of the coupling and a positive normalization factor. The real quadratic and constant include the ordering terms. The finite Hermite span and \(C_c^\infty(\mathbb R)\) have the same closure in the graph of this differential expression. Each Hermite function is approximated in the Schwartz class by smooth compact cutoffs, while the Hermite series of a Schwartz function converges in the Schwartz topology. Polynomial-coefficient differential expressions act continuously from Schwartz to \(L^2\). Choose canonical quadratures with configuration proportional to \(A\) and momentum proportional to \(W\) after the linear momentum shear. This makes the coefficient of \(\xi^4\) nonzero, so the fourth-order differential equation has nonsingular constant leading coefficient on the whole real line. A square-integrable distributional solution of the adjoint equation is smooth by local regularity of this ordinary differential equation, and each square-integrable solution belongs to the maximal adjoint domain.

In the negative-definite region, take the negative of the Hamiltonian. Its quartic principal symbol is positive and elliptic. Express the polynomial in anti-Wick order by commuting the finitely many oscillator letters. Quartic commutations change only terms of degree at most two. The anti-Wick symbol of the negative Hamiltonian has a positive definite quartic and a real lower-degree polynomial, so it is bounded below. Integration against coherent state projectors gives the same lower bound on the finite Hermite span. Let \(A\ge1\) be the shifted negative operator there. It has fixed occupation bandwidth and matrix entries \(O((1+n)^2)\). If \(A^*u=\pm i u\), multiply \(u\) by a smooth occupation cutoff \(\chi_K(n)=\chi(n/K)\) equal to one near zero. Taking the real part of the adjoint equation paired with \(\chi_K^2u\) and using the matrix identity for the double commutator gives
\[
 \langle\chi_K u,A\chi_Ku\rangle
 =-\tfrac12\langle u,[\chi_K,[\chi_K,A]]u\rangle .
\]
The squared cutoff difference on the fixed band is \(O(K^{-2})\) and is supported at \(n\) of order \(K\). Thus the right side is bounded by a constant times a vanishing occupation tail of \(u\). The left side is at least \(\|\chi_Ku\|^2\), proving essential self-adjointness.

For a simple-root indefinite quartic, choose quadratures with nonzero coefficient of \(\xi^4\), and write \(p(y)=P_4(1,y)\), \(p_2(y)=P_2(1,y)\). At \(q\to+\infty\) put \(s=q^2/2\) and \(Y_j=q^{-j}(-i\partial_q)^j u\), \(0\le j\le3\), for a solution of \((H-z)u=0\). The transformed system has constant companion part with eigenvalues \(iy\), for roots \(y\) of \(p\), plus a correction of size \(s^{-1}\) and an \(O(s^{-2})\) remainder. For \(j<3\) the derivative of \(Y_j\) is \(iY_{j+1}-jY_j/(2s)\); the last row follows by solving for \(Y_4\) after division by \(q^4\). The \(s^{-1}\) terms come from Weyl commutations and the quadratic part. The spectral parameter \(z\) occurs only in \(O(s^{-2})\).

The distinct roots diagonalize the constant part. A change of basis of the form \(I+s^{-1}K\) removes off-diagonal entries of order \(s^{-1}\), by division by distinct eigenvalue differences. The resulting diagonal plus integrable remainder satisfies the Levinson dichotomy condition, since the differences of real diagonal parts have eventually fixed signs and are constant plus a multiple of \(1/s\). The fundamental solutions and their scaled derivatives therefore have the asymptotic ratios given by the companion eigenvectors. For a root \(y\), the leading exponent in \(q\) can be found by substituting \(q^\gamma e^{iyq^2/2}\) and comparing the terms of order \(q^2\) relative to that factor. The \(j\)th power of \(-i\partial_q\) supplies the correction \(-iy^{j-1}(j\gamma+j(j-1)/2)\). The first Weyl ordering correction to \(q^{4-j}\xi^j\) adds \(-iy^{j-1}j(4-j)/2\). The combined equation is
\[
 p_2(y)-i p'(y)(\gamma+3/2)=0,\qquad
 \gamma=-3/2-i\,p_2(y)/p'(y).
\]
Equivalently its half gives the diagonal correction in the \(s\)-system after removing the exponential. In particular every simple real root yields an \(L^2\) solution with magnitude \(q^{-3/2}(1+o(1))\). A nonreal conjugate pair yields one exponentially decaying and one exponentially growing branch. Reflection \(q\mapsto-q\) preserves the Weyl expression and gives the corresponding counts at the other end. [Levinson asymptotic integration](https://doi.org/10.1215/S0012-7094-48-01514-2)

With four real roots both ends have four square-integrable branches. All four global solutions are then square integrable, giving deficiency indices \((4,4)\). With two real roots the square-integrable subspaces at each end have dimension three in the four-dimensional solution space. Their intersection has dimension at least two.

For the upper bound in this last case, use Green's formula for the fourth-order expression on finite intervals and pass to the endpoints on the square-integrable branches. The boundary form multiplied by \(i\) is Hermitian. At each end its nonzero part on the \(L^2\) branches is diagonal in the two simple real roots and is proportional, up to a common orientation sign, to \(p'(y)\). To see this, the \(j\)-derivative leading term \(a_j q^{4-j}(-i\partial_q)^j\) gives the asymptotic boundary coefficient \(a_j\sum_{\ell=0}^{j-1}y^\ell(y')^{j-1-\ell}\) between real branches \(y,y'\). A derivative on the coefficient or a lower Weyl term gives a vanishing contribution because it loses two powers of \(q\). The sum over \(j\) is \((p(y)-p(y'))/(y-y')\) for distinct roots and \(p'(y)\) on the same branch. Decaying branches give zero flux. The two derivatives have opposite signs because there are exactly two simple real roots. Taking the difference between the two endpoint forms gives total positive and negative indices two each on the four real-branch coefficients. Green's identity evaluated on any nonreal defect solution gives a definite flux proportional to \(\operatorname{Im}(z)\|u\|^2\). Consequently the map to the four real-branch coefficients is injective on that space, and its dimension is at most two. This gives \((2,2)\) on both two-root open intervals. At the repeated roots the asymptotic system needs a separate analysis.


## Replay

    python3 -B ch39-radiation-single-standing-quartic.py

The standard-library script derives the discriminant from the quartic table and computes the rational Sturm signs. It narrows the three discriminant roots to \((0.109821495,0.109821498)\), \((0.112300853,0.112300857)\), and \((9.324965481,9.324965484)\). It also checks the quartic formula against 35 exact Fourier inputs at five backgrounds using the adjacent [pinned quartic-jet script](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/ch39-marked-radiation-quartic-jet.py). For a standalone copy, pass that script's path as the sole argument. The domain and deficiency statements follow from the analytic proof.
