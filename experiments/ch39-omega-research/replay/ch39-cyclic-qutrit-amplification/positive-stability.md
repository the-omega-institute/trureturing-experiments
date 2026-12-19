# Stability of the positive cyclic rank-three minimizers

Run from this directory with Python 3.10 or later.

    python3 -IBS positive-stability.py | cmp positive-stability.json -

The replay needs only the Python standard library. It uses rational coordinates in
\(\mathbb Q(\sqrt{33},\sqrt3,i)\) and exact signs from rational intervals. For a
nonzero raw matrix \(V\), it represents a unit test by \(V/\sqrt{\|V\|_F^2}\).
The normalization cancels in the scores, Gram ratios and normalized squared
overlaps. The singlet's optimized distance retains an explicit radical.

The script adapts the field and matrix helpers from the landed negative rank-two
replay and rebuilds the cyclic Pauli Choi slope. It verifies all 256 entries of
the transported slope, checks scalar and coefficient identities, and computes
both the sector and physical right support for seven exact fixtures.
[Negative rank-two replay, PR #3708](https://github.com/the-omega-institute/trureturing-experiments/pull/3708)

## General estimate

Let \(U=\mathrm{unitFrame}(\mathrm{true})\), \(B=U^*AU\), and
\(S(B)=\operatorname{Re}\operatorname{pairing}(\mathrm{sector2},B)/2\).
Set
\[
x=(7+\sqrt{33})/8,\quad d=(1+\sqrt{33})/2,\quad N=33+\sqrt{33},
\qquad \delta=x-S(B).
\]
The scope is complex \(4\times4\) physical matrices \(A\) of rank at most three
and Frobenius norm one. The left and right Gram matrices are arbitrary.
The orbit in sector coordinates consists of phases of \(M(n)/\sqrt N\),
with \(n\) any real unit vector and
\[
M(n)=\begin{pmatrix}-1&i\sqrt3\,n^{\mathsf T}\\
i\sqrt3\,n&dI_3+(3-d)nn^{\mathsf T}\end{pmatrix}.
\]
Conjugating this orbit by \(U\) gives the physical orbit \(\mathcal O\).
For \(u\ge0\), the canonical positive floor is
\(m_+(u)=(1-4ux)/16\). With the signed parameter \(u\) in the canonical
\(\mathrm{normalizedChoi}(\mathrm{true},u)\),
\[
Q_u(A)=1/16-uS(B)/4,\qquad Q_u(A)-m_+(u)=u\delta/4.
\]
The replay checks the common constant and signed slope coefficient separately. Unitarity preserves the orbit distance. The positive-ray proof gives the same floor and attainer. [Positive rank-three floor](positive-ray.md)

Let \(P\) project onto the orthogonal complement of \(\ker B\), and set
\(r=\operatorname{rank}P\), \(\tau=P_{00}\), \(h=\tau-1/4\),
\(\alpha=x-1+3\tau\), \(\beta=x-\tau\) and \(k=x-1/4\).
With \(F=E_{00}\), \(T=I-F\), let
\[
Z=-FP/\alpha+TP/x+TPFP/(x\beta),\qquad
D_r=(r-1)/x+\tau/\alpha+(1-\tau)/\beta.
\]
For the weighted Frobenius norm squared \(W\), the weights on the \(00\),
mixed and triplet blocks are \(x+2,x-1,x\). Compressing the row weights to
\(P\) and using \((PFP)^2=\tau PFP\) gives \(Z\) as the representer of the
signed trace. In particular, \(W(Z)=D_r\). Set
\(c=\operatorname{tr}(\operatorname{diag}(-1,1,1,1)B)/2\),
\(E=B-cZ\), and \(K=\|B-B^{\mathsf T}\|_F\).
The canonical square completion and the representer identity give
\[
\delta=W(E)+(2-D_r)|c|^2+K^2/4,\qquad
2-D_r=(3-r)/x+\frac{16(x-1)h^2}{(4x-1)\alpha\beta}.
\]
The replay verifies the latitude identity after clearing denominators. Its degree
in \(\tau\) is two and the rank term cancels. Since \(3/2<x<8/5\),
\(W(B)>1/2\). The identity \(\alpha+3\beta=4x-1\) gives
\(\alpha\beta<(27/5)^2/12<5/2\), so the coefficient of \(h^2\) exceeds
\(1/2\). Weighted Cauchy–Schwarz gives
\(\delta\ge (2-D_r)W(B)/2\). Thus \(\delta\le1/512\) forces rank three
and \(1/8<\tau<3/8\), including the seam. Also
\[
\delta\ge\|E\|_F^2/2+K^2/4+|c|^2h^2/2.
\]

In this range write \(P=I-qq^*\) with \(q=(a,w)\),
\(a=\sqrt{1-\tau}>0\) and \(\|w\|^2=\tau\). The blocks of \(Z\)
are \(-\tau/\alpha\), \(a\bar w^{\mathsf T}/\alpha\), \(-aw/\beta\)
and \(I_3/x-gww^*\) with \(g=(x-1)/(x\beta)\).
The real mixed transpose defect, counting both mixed blocks, gives
\(|c|\|\operatorname{Re}w\|\le K+2\|E\|_F\) because
\(\sqrt2 a(\alpha^{-1}+\beta^{-1})\ge1\).
Take \(n\) opposite to \(\operatorname{Im}w\) when that part is nonzero,
and any real unit \(n\) when it vanishes. For \(w_*=-in/2\),
\[
\|w-w_*\|\le\sqrt2\,\|\operatorname{Re}w\|+\tfrac32|h|.
\]
Indeed, matching the direction at the original length \(\sqrt\tau\) costs
at most \(\sqrt2\|\operatorname{Re}w\|\), and changing its length to \(1/2\)
costs at most \(3|h|/2\). At fixed \(\tau,a\), replacing \(w\) in the block
formula costs at most \(2\|w-w_*\|\), from the mixed and triplet coefficients
\(8/7,8/9,9/16\). At fixed \(w_*\), changing \(\tau,a\) to \(1/4,\sqrt3/2\)
costs at most \(3|h|\), from the four block bounds \(1,2,1,1\) checked
in the replay. These use \(\alpha\ge7/8\), \(\beta\ge9/8\), \(k\ge5/4\),
\(g\le1/2\) and \(\|w\|\le5/8\). The resulting representer is
\(Z_*=M(n)/(4k)\). This gives
\[
\|B-cZ_*\|_F\le7\|E\|_F+3K+6|c||h|,
\qquad \|B-cZ_*\|_F^2\le206\delta .
\]

For a unit orbit representative \(e\), let \(z=\langle e,B\rangle_F\)
with conjugate-linearity in \(e\). Its best phase is \(z/|z|\) if \(z\ne0\).
Every phase minimizes when \(z=0\). The squared distance after optimizing
the phase is \(2(1-|z|)\le 2(1-|z|^2)\), where \(1-|z|^2\) is the squared
distance to the complex line. The chosen \(Z_*\) therefore gives the local
bound \(412\delta\). For \(\delta>1/512\) the phase-optimized distance squared
is at most \(2\), which is strictly below \(1024\delta\). Together,
\[
u\,\operatorname{dist}_F(A,\mathcal O)^2
\ \le\ 4096\,[Q_u(A)-m_+(u)] .
\]
At \(\delta=0\), the square completion forces \(r=3,\tau=1/4,E=0,K=0\).
The mixed transpose defect makes \(w\) purely imaginary, so unit normalization
places \(B\) on the orbit. Conversely, \(M(n)\) is unitarily conjugate to
\(M(e_1)\) by a real triplet rotation. The sector score is invariant under
these rotations, and \(M(e_1)\) attains \(x\) after normalization. For
\(u>0\), equality in the \(4096\) bound holds exactly on the orbit.
At \(u=0\), both sides vanish for every admissible test.

## Exact orbit minimization in the rotation family

For \(C\) the real rotation in coordinates \(0,2\) with cosine \(\gamma\)
and sine \(\sigma=C_{02}\), take
\(B=\omega M(e_1)C/\sqrt N\) with \(\omega=(3+4i)/5\).
The left Gram matrix is fixed. The right Gram \(00\) entry changes by
\((d^2-4)\sigma^2/N\), and \(\tau=1-3\gamma^2/4\).
In particular, the perturbed tests exercise varying complex right support.

The script verifies the following overlap identities by evaluating a basis
of nodes for polynomials of degree at most two in \(n\) and affine in
\((\gamma,\sigma)\). For real unit \(n\), put \(z(n)=\langle M(n),M(e_1)C\rangle_F\)
and \(m=(4+d^2)(1+\gamma)+8\). Then
\[
\begin{aligned}
m-\Re z(n)
 &=3(1+\gamma)(1-n_1)+(d-3)((d\gamma-3)n_2^2+(d-3)n_3^2),\\
\Im z(n)&=\sqrt3\,\sigma n_2(1+d+(3-d)n_1).
\end{aligned}
\]
For \(\gamma\ge9/10\), the bound \(10/3<d<7/2\) gives
\(0\le d\gamma-3\le d-3<1/2\). Thus the real gap lies between
\(3(1-n_1)\) and \(12+1/4\), and \(m>21\) gives \(\Re z(n)>0\).
It follows that \(m^2-(\Re z(n))^2\ge63(1-n_1)\).
The imaginary part squared is at most
\(150\sigma^2(1-n_1)\le(57/2)(1-n_1)\), using
\(n_2^2\le2(1-n_1)\) and \(1+d+(3-d)n_1\le5\).
The modulus therefore attains its unique maximum at \(n=e_1\), where
\(z(e_1)=m>0\). This gives the unique closest phase \(\omega\) and
\[
\delta=\frac{(1-\gamma)(d^2+4d+7+\gamma)}{N},
\qquad \operatorname{dist}_F(A,\mathcal O)^2
=\frac{2(4+d^2)(1-\gamma)}{N}.
\]
The receipt covers equality, small positive deficit and the coarse branch.
The skew rank-two fixture is orthogonal to every symmetric orbit matrix,
so its squared distance is \(2\) with all phases and directions tied.
The unit singlet \(E_{00}\) has all directions tied at phase \(-1\) and
squared distance \(2-2/\sqrt N\). Its excess is \(u(x+3/2)/4\), so as
\(u\) decreases to zero this test keeps positive distance with vanishing excess.

The written argument gives the estimate for arbitrary admissible matrices.
Executable verification covers the indicated identities and fixtures.

The [sharp-rate supplement](positive-stability-sharp.md) gives a uniform
physical constant of \(1792\) and proves the optimal square-root exponent
with exact complex right-kernel witnesses.
