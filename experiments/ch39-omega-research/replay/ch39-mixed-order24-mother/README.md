# Mixed order-24 mother model

This finite gate model gives a quaternionic point family of feature rank five. The points span the full complex commutant and equal the full trace candidate set. A common tensor identification gives a two-dimensional private factor. The gates forbid a simultaneous realization as products of three two-level unitaries.

## Replay

Verified with Python 3.11.2, SymPy 1.14.0 and mpmath 1.3.0. The experiment reads the landed #3796 source at commit 7d2e7c1aafd31ef435ab4659e364d598f7115eca and checks SHA-256 25ea2d28f47edb54951f9bd44ac53266df9d0b311098ed5c093e9a7a4b7ba54b. It reuses the diagonal, multiply, tensor, projective and restriction operations. It builds gate sets from explicit normal forms and calculates the commutant by exact cyclotomic linear algebra. [Landed matrix tools](https://github.com/the-omega-institute/trureturing-experiments/blob/7d2e7c1aafd31ef435ab4659e364d598f7115eca/experiments/ch39-omega-research/replay/ch39-nondiagonal-order24.py)

From the experiments repository root, use the adjacent matrix operations by default.

~~~bash
python3 -B experiments/ch39-omega-research/replay/ch39-mixed-order24-mother.py > mother-order24.json
sha256sum mother-order24.json
~~~

The report SHA-256 is `6f4bb2434c53905fb47f3e6aa3bfbf0a3f746b5d3a74f89025df444320974d5f`.
The `--matrix-tools` option also accepts a path to the pinned supplier or `-` for its contents on standard input.

The receipt gives exact rank 59 for the \(192\times64\) system over \(\mathbb Q(\zeta_{24})\), with a \(59\times59\) minor of determinant \(-223154201664\). Its rows stack \(C\mapsto gCg^{-1}-C\) for \(g=k,r,s\) in the row-major matrix-unit basis. The five explicit commuting directions have Gram matrix \(I_5/2\). [Exact replay](../ch39-mixed-order24-mother.py)

## Assumptions and gates

Take one complex block \(M_8(\mathbb C)\) on \(H=A\otimes B\), where \(A,F,E\cong\mathbb C^2\), \(B=F\oplus E\) is orthogonal, and \(E\) has ordered orthogonal lines \(E_+,E_-\). Use \(h(U,V)=\operatorname{Tr}(U^\dagger V)/8\) and faithful real trace \(\operatorname{Re}\operatorname{Tr}/8\). The common gates constitute the full finite projective image of the chosen lift. Points are unitaries in the gate commutant and transport is \(UV^\dagger W\). Test *every* \(C\) in the complex commutant for unit \(h\)-norm, real nonnegative \(h(P,C)\) for every old point, and a zero against some old point.

Let \(\zeta=e^{2\pi i/24}\), \(\eta=\zeta^3\), \(\omega=\zeta^8\), \(Z=\operatorname{diag}(1,-1)\), \(X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\), and \(J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\). Each generator is \(A_g\otimes(F_g\oplus E_g)\).

| Generator | \(A_g\) | \(F_g\) | \(E_g\) |
| --- | --- | --- | --- |
| \(k\) | \(I_2\) | \(\operatorname{diag}(\omega,\omega^{-1})\) | \(I_2\) |
| \(r\) | \(\operatorname{diag}(\eta,\eta^{-1})\) | \(J\) | \(I_2\) |
| \(s\) | \(X\) | \(Z\) | \(Z\) |

Put \(r_u=i^u r,\ s_v=i^v s\) with \(u,v\in\{0,1\}\). The relations \(k^3=I,\ r_u^4=-I,\ s_v^2=(-1)^v I,\ r_u k=k^{-1}r_u,\ s_v k=ks_v,\ s_v r_u=(-1)^u r_u^{-1}s_v\) reduce all words to \(\pm k^a r_u^b s_v^c\), where \(0\le a<3,\ 0\le b<4,\ 0\le c<2\). Their checked distinctness gives ordinary order 48 with scalars \(\{\pm I\}\) in each lift and projective group \(C_3\rtimes D_8\), with \(D_8\) of order eight. The projected images on \(A,B\) have orders \(8,24\) and kernels of orders \(3,1\).

## Rank five and both closures

The unitary involution \(T=I_A\otimes(\Pi_F+\Pi_+)+Z_A\otimes\Pi_-\) conjugates each generator to \(A_g\otimes(F_g\oplus I_E)\), absorbing lift phases into \(A_g\). Here \(\Pi_F,\Pi_+,\Pi_-\) are the orthogonal projections in \(B\). The sector commutant dimensions on \(A\otimes F,\ A\otimes E,\ A\otimes E_+\) are \(1,4,1\), and \(T\) identifies the two irreducible \(E\) doublets. The full commutant consists of \(T[I_A\otimes(\alpha I_F\oplus M)]T\) with \(\alpha\in\mathbb C,\ M\in M_2(\mathbb C)\). Scalar phases preserve this description in every lift.

For real \(x=(x_0,x_1,x_2,x_3)\), define
\[
R(x)=\begin{pmatrix}x_0+i x_1&x_2+i x_3\\-x_2+i x_3&x_0-i x_1\end{pmatrix},
\qquad P(x)=T[I_A\otimes(I_F\oplus R(x))]T,\quad \|x\|=1 .
\]
The quaternion table gives the faithful action \(P(x)P(y)=P(xy)\) and, by unitarity, \(P(x)P(y)^\dagger P(z)=P(x\bar y z)\). The full trace reading \(h(P(x),P(y))=(1+x\cdot y)/2\) has feature map \((1,x)/\sqrt2\). The kernel is symmetric, normalized, separating, nonnegative, positive semidefinite and bi-invariant with unique zero partner \(-x\). The reading distance is \(\|x-y\|/\sqrt2\), giving chain connectedness and reading completeness on \(S^3\). The quaternion table gives noncommutativity. The feature map and Gram determinant \(1/8\) at \(1,-1,\mathbf i,\mathbf j,\mathbf k\) give rank five. Global minimality in the noncommutative chain-connected Laws (I)–(II) class uses the cited lower bound. [Pinned §39.1 rank bound](/tmp/ch39-8453-evidence/8493-m1a-input-table.2HbHgRXQ/delivery/books/quantum-geometry/en/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md:62)

Sums of opposite axis points isolate the \(F\) direction, and four axis differences span the \(R(e_j)\) directions. This proves transformation closure over the full complex commutant. For \(M=\sum_j\beta_jR(e_j)\) the replay gives
\[
h(P(x),C)=(\alpha+x\cdot\beta)/2,\qquad
h(C,C)=(|\alpha|^2+\sum_j|\beta_j|^2)/2 .
\]
Reality at the signed axes forces \(\alpha,\beta_j\) real. The minimum over all unit \(x\) is \((\alpha-\|\beta\|)/2\), so nonnegativity and a zero give \(\alpha=\|\beta\|\). Unit norm then gives \(\alpha=\|\beta\|=1\), so \(C=P(\beta)\). Each old point passes the test using its antipode. This proves point closure for the whole continuum and derives candidate unitarity.

## Tensor locality and trace obstruction

In \(A\otimes B\), \(P(x)=I_A\otimes D_x+Z_A\otimes O_x\), where \(D_x=I_F\oplus\operatorname{diag}R(x)\) and \(O_x\) is the off-diagonal part of \(R(x)\) extended by zero on \(F\). The realigned minor \(-2(x_2+i x_3)\) gives operator Schmidt rank two when \((x_2,x_3)\ne(0,0)\). The circle \(x_2=x_3=0\) acts on \(B\) alone. Only \(P(1)\) acts on \(A\) alone since all points fix \(A\otimes F\) pointwise.

Apply \(T\) and swap the factors. The points become \((I_F\oplus R(x))\otimes I_A\) and the gates are products in that same split. The dimension of a private factor \(K\) must divide every irreducible multiplicity of the point action. The defining doublet occurs twice, so \(\dim K=2\) is the sole possibility with \(\dim K>1\). [Pinned Appendix E definition](/tmp/ch39-8453-evidence/book-10006-rank-five-root.Q7AMGqFv/en.md:440)

If a common unitary identification made all gates products of three two-level unitaries, equality of proportional simple tensors would give projective equality in each factor. Some local \(k_j\) would have projective order three because \(k^3=I\) and \(k\) is projectively nontrivial. Its eigenvalue ratio is a primitive cube root. The relation \(r_u k r_u^{-1}=k^{-1}\) would force the corresponding \(r_j\) to swap the eigenlines, since fixing them preserves the eigenvalue ratio and inversion changes it. This makes \(\operatorname{Tr}(r_j)=0\) and forces the product trace to vanish. In the model \(\operatorname{Tr}(r_u)=i^u2\sqrt{2}\), which is nonzero for all four lifts and all phase representatives.

## Scope in Book #8453 through 2027

The block and finite gates are model premises. The model gives the W old-pair identity and both Input 2 closures. It uses the §30.11.3 repeated-doublet formula up to Pauli-axis convention. It supplies the comparison clauses of Input 1. The additional premise of a continuous coherent lift of all mother left translations with exactly these gate phases fails because a continuous map from connected \(\operatorname{Sp}(1)\) to the finite phase group is constant and left translations act faithfully. The finite analog of Input 3 with three identical equivariant real four-dimensional layers fails on the full self-adjoint space. The conjugation trace there at \(k\) is \(|\operatorname{Tr}k|^2=4\) by complexification to \(M_8(\mathbb C)\). An order-dividing-three action on a real four-dimensional layer has trace \(4,1\), or \(-2\) by conjugate eigenvalue pairs, so the tensor-cube trace would be \(64,1\), or \(-8\). [Pinned §39.1 input table](/tmp/ch39-8453-evidence/8493-m1a-input-table.2HbHgRXQ/full-m1a-draft-0258.patch:28), [§30.11.3 point formula](/tmp/ch39-8453-evidence/8493-m1a-input-table.2HbHgRXQ/delivery/books/quantum-geometry/en/ch30-s11-lmax-three-halting-prime-gap-and-klein-throat-renormalization.md:253)

## Bounded open point

Does some \(Q\le PU(2)\times PU(4)\) of order at most 48, with both coordinate projections faithful and a finite ordinary lift of irreducible type \(W_4\oplus V_2^{\oplus2}\), give this mother construction without a two-dimensional private factor? The present model has \(A\)-projection kernel \(C_3\). For the bounded search the relevant private-factor criterion is \(W_4\simeq L_2\otimes V_2\) for some two-dimensional ordinary representation \(L_2\) of the lift. In a private split the active gate action commutes with the active point action and is scalar on its defining doublet. Normalize that scalar to one by absorbing it into the private action. The resulting actions are ordinary representations because the scalar-normalized active block is identity on the doublet. The private action is \(V_2\), and the active gate action on the two trivial point lines is \(L_2\). Conversely the equivalence on \(W_4\) assembles a private split with the repeated doublets.

[Book #9441](https://github.com/the-omega-institute/trureturing-books/issues/9441) · [Landed gate classification #3796](https://github.com/the-omega-institute/trureturing-experiments/pull/3796)
