# Exact negative cyclic qutrit pairings on a prescribed complex right kernel

Run the replay with Python 3.10 or later and the standard library.

    python3 -I -S -B negative-phase.py

The output matches [negative-phase.json](negative-phase.json). The replay uses
rational and multiquadratic arithmetic with rational sign enclosures.
The script rebuilds the sector and both physical Choi orientations
from their defining matrices. It checks the symbolic resolvent entry by entry in
a chart covering all nonzero complex kernel rays, checks its determinant directly
in the chart, and verifies the cleared characteristic polynomial and its
threshold and floor identities. Sixteen concrete compressions use the
characteristic polynomial of the projected matrix itself. Finite fixtures provide
additional checks of the general argument below.

## Sharp prescribed-support formula

Fix \(u\geq0\) and either model orientation \(c\). These are the identity axis
matching (\(c=\mathrm{false}\)) and the calibrated \(XY,YZ,ZX\) cycle
(\(c=\mathrm{true}\)). Write \(A=U_c B U_c^*\) for
the sector-to-physical unitary conjugation. For a unit complex vector \(q=(a,v)\)
with \(v\in\mathbb C^3\), the sector constraint is \(Bq=0\) and the corresponding
physical constraint is \(A(U_cq)=0\). The Frobenius-unit minimum is
\[
  \min_{Bq=0,\ \|B\|_F=1}
    \operatorname{pairing}(\operatorname{normalizedChoi}(c,-u),U_c B U_c^*)
     =\frac{1-4u L(q)}{16}.
\]
Here \(L(q)\) maximizes \(-\operatorname{Re}\operatorname{pairing}
(\mathrm{sector2},B)/2\) on the indicated unit sphere. A nonzero input ray can
be normalized. At the zero vector the constraint is vacuous and the ambient
score is \(\sqrt3\) in dimension 16.

Put
\[
 \tau=v^*v,\qquad w=v^{\mathsf T}v,\qquad
 \sigma=|w|^2,\qquad \rho=\operatorname{Re}(\overline a^{\,2} w).
\]
The admissible invariant region is \(0\le\tau\le1\),
\(0\le\sigma\le\tau^2\) and
\(|\rho|\le(1-\tau)\sqrt{\sigma}\). Define
\[
\begin{aligned}
 N(x)&=2x^2+(2\tau-1)x-1,\\
 C(x)&=x^3+2(1-\tau)x^2+
   \left(\tau^2-4\tau+\tfrac34+\tfrac{\tau(1-\tau)+\rho}{2}\right)x-\tau^2,\\
 J(x)&=2x^3+(5-6\tau)x^2-(1+4\tau)x+2-4\tau,\\
 F(x)&=4N(x)C(x)+(\tau^2-\sigma)J(x),\\
 P(x)&=\frac{x^4(x-1)N(x)F(x)}{16}.
\end{aligned}
\]
Then \(P\) is the monic degree-12 characteristic polynomial on \(Bq=0\).
For \(\tau=0\) the score is \(1\) and
\(P=x^5(x-1)^3(2x+1)^3(2x+3)/16\). For \(\tau>0\),
\[
 F(1)=2(7\sigma\tau-4\sigma+2\rho\tau-9\tau^3-18\tau^2+15\tau).
\]
If \(F(1)\ge0\), the score is \(1\). If \(F(1)<0\), the score is the unique root
of \(F\) above \(1\). Consequently, every pairing on the prescribed support
is nonnegative exactly when \(u\le1/(4L(q))\). At \(u=0\) the pairing is
\(1/16\). For \(0<u<1/4\) the test is \(F(1/(4u))\ge0\).
At \(u=1/4\) it is \(L(q)=1\). For \(u>1/4\) the minimum is negative.

## Compression and threshold

Use column-major matrix vectorization, as in the canonical source. Put
\(H=-\mathrm{sector2}/2\), \(R(B)=Bq\), and \(Q(B)=B(I-qq^*)\).
The Frobenius adjoint is \(R^*(y)=yq^*\), and \(RR^*=I_4\). Thus \(Q\) is the
orthogonal projector onto the 12-dimensional kernel of \(R\).
Rayleigh's principle gives an attained maximum at the top eigenvalue of
\(QH|_{\ker R}\). The canonical outer products give the form
\[
 \tfrac32|B_{00}|^2+\operatorname{Re}(\overline{B_{00}}\operatorname{tr}D)
 -\tfrac12|\operatorname{tr}D|^2-\tfrac12\sum_j |B_{0j}+B_{j0}|^2
 +\tfrac12\sum_{j<k}|D_{jk}-D_{kj}|^2,
\]
where \(D\) is the triplet block and \(j,k\) range over its three indices.

This form is invariant under conjugation by \(\operatorname{diag}(1,O)\)
for real orthogonal \(O\). Multiplying \(q\) by a common phase also preserves
its kernel constraint and invariants. First fix the common phase to make
\(a\) real. A triplet rephasing that makes \(v^{\mathsf T}v\) real makes
the real and imaginary parts orthogonal. Align these two parts with the first
two real triplet axes, then undo the triplet phase in the representation.
This gives \(q=(a,zb,izd,0)\) with \(a,b,d\) real and \(|z|=1\), also when
one or both triplet parts vanish. The unnormalized chart in the replay is
divided by \(a^2+b^2+d^2\) in the resolvent calculation. Conversely, the
triplet entries \(\sqrt{(\tau+\sqrt{\sigma})/2}\) and
\(i\sqrt{(\tau-\sqrt{\sigma})/2}\), multiplied by a common triplet phase, and
\(a=\sqrt{1-\tau}\) realize the entire invariant region.

In the splitting \(\ker R\oplus\operatorname{im} R^*\), the complementary
minor identity gives
\[
 \det(xI-QH|_{\ker R})=\det(xI-H)\det(R(xI-H)^{-1}R^*).
\]
The Schur complement gives this identity off the spectra. The canonical
outer products give
\(\det(xI-H)=x^8(x-1)^3(x+1)^3(x^2-3)\).
The replay multiplies the resolvent by \(x(x^2-1)(x^2-3)\), verifies the
resulting inverse numerator, and computes the determinant after applying
\(R\) and \(R^*\). Clearing denominators yields \(P\). Polynomial identity
extends the equality through all excluded spectral points. The direct
chart determinant uses no division by \(v^{\mathsf T}v\) or by the determinant
of the Gram matrix of \(v,\bar v\), so it also covers dependent triplet parts.
The 16-dimensional matrix \(QHQ\) has the additional factor \(x^4\).

The triplet cross-product matrix for \(v\) is skew under transpose and kills
\(v\), so it is an eigenvector at \(1\) when \(v\ne0\). If \(v=0\), any
nonzero triplet skew matrix works. The ambient spectrum has only the
\(+\sqrt3\) eigenline above \(1\). A two-dimensional subspace of compressed
eigenvectors above \(1\) would meet that line's orthogonal complement, where
the Rayleigh quotient is at most \(1\). Hence at most one compressed
eigenvalue exceeds \(1\), counting multiplicity. For \(x>1\), all
characteristic factors after removing one top eigenvalue are positive.
Also \(N(x)=(x-1)(2x+1)+2\tau x>0\) there, so
\(\operatorname{sign}F(x)=\operatorname{sign}(x-L(q))\).
At \(\tau>0\), the equality case \(F(1)=0\) follows from
\[
 2\tau F'(1)-(3+4\tau)F(1)
 =8[(\tau^2-\sigma)(5\tau^2+\tau+5)+\sigma(2(\tau-1)^2+6)]>0.
\]
Thus \(F\) is positive immediately to the right of \(1\). The other two
signs of \(F(1)\) follow from continuity and the sign formula above.

For a fixed \((\tau,\sigma)\),
\(\partial_\rho P=x^5(x-1)N(x)^2/8>0\) when \(x>1\).
The score is nonincreasing as \(\rho\) increases and strictly decreases
under a strict phase increase from \(L>1\). Once it reaches \(1\), it stays
there. The sharp pairing is nondecreasing in phase, with strict increase
under the same conditions when \(u>0\). When \(\sigma=0\) or \(\tau=1\),
the phase interval is a point.

If the exact equality \(\ker B=\mathbb C q\) is imposed, the same score is
the supremum and the same pairing is the infimum. In the \(4\times3\)
restriction to \(q^\perp\), full column rank is dense, and Frobenius
normalization is continuous on nonzero matrices. For a pure singlet kernel,
the top eigenspace consists of triplet skew matrices of rank two. At \(u>0\)
the exact-rank-three infimum there is unattained. An explicit limiting
family adds a real \(\epsilon\ne0\) in triplet entry \((3,3)\) to
\(E_{12}-E_{21}\). Its normalized score is
\((2-\epsilon^2/2)/(2+\epsilon^2)\).

## Exact phase crossing at coupling \(-4/21\)

For \(q(\theta)=(1,2e^{i\theta},0,0)/\sqrt5\) with
\(0\le\theta\le\pi/2\), the invariants are
\[
 \tau=4/5,\qquad \sigma=16/25,\qquad \rho=(4/25)\cos(2\theta).
\]
Right multiplication by \(\operatorname{diag}(1,e^{-i\theta},1,1)\)
identifies the Frobenius-unit test set at \(q(0)\) with the test set at
\(q(\theta)\). The score is continuous on the compact fixed test set
times the angle interval. The difference of two maxima is bounded in
absolute value by the largest pointwise score difference. Thus the
attained maximum \(L(q(\theta))\) is continuous.

Since \(\sigma=\tau^2\), \(F(X)=4N(X)C_\rho(X)\) with
\[
 C_\rho(X)=X^3+\frac25 X^2+\left(-\frac{173}{100}+\frac\rho2\right)X-\frac{16}{25}.
\]
A unit test supported in row \(0\) with entries
\((-2,e^{-i\theta},0,0)/\sqrt5\) has score \(11/10\). Hence \(L>1\) all
along the arc and the strict monotonicity above applies throughout.
For more detail about attainment with exact kernel, let \(w=e^{i\theta}\).
In Frobenius-orthonormal row coordinates, write
\(B_{i0}=-2w x_i/\sqrt5\) and \(B_{i1}=x_i/\sqrt5\).
The score splits over the block with \(a=wx_0,\ b=x_1,\
g=(B_{22}+B_{33})/\sqrt2\), the independent zero coordinate
\((B_{22}-B_{33})/\sqrt2\), the two blocks
\((B_{0j},B_{1j},x_j)\) for \(j=2,3\), and the block
\((B_{23},B_{32})\). The last three blocks each have score at most
their squared norm. For the \(j\)-th block the score is
\(-|B_{0j}-2wx_j/\sqrt5|^2/2+|B_{1j}-x_j/\sqrt5|^2/2\).
The \((a,b,g)\) block is
\[
 \begin{pmatrix}
  11/10 & (w^2-1)/5 & -2/\sqrt{10}\\
  (\bar w^2-1)/5 & -1/2 & -1/\sqrt{10}\\
  -2/\sqrt{10} & -1/\sqrt{10} & -1
 \end{pmatrix}.
\]
Its restriction to \(a=0\) is negative definite, so a maximizing
eigenvector has \(a\ne0\). If \(g=0\), its third eigenvector equation gives
\(b=-2a\) and the second gives \(2(L+1/2)|a|\le(2/5)|a|\), a
contradiction. Hence \(B_{22}=B_{33}=g/\sqrt2\ne0\), and the maximizing
matrix has rank three. Both physical orientations preserve the kernel
dimension and the normalized score.

At \(u=4/21\) the physical minimum is \((21/16-L(q))/21\), whose sign is
the sign of \(C_\rho(21/16)\). Direct evaluation gives
\[
 C_\rho(21/16)=\frac{21}{32}\left(\rho+\frac{4037}{67200}\right).
\]
The minimum decreases strictly from positive to negative as
\(\theta\) increases. Its unique zero has
\(\rho=-4037/67200\), \(\cos(2\theta)=-4037/10752\), and
\(\tan^2\theta=14789/6715\). The replay verifies the polynomial
specialization and compresses the canonical score at four exact phase
points. It also transports a rank-three negative witness at
\(\theta=\pi/2\), with score \(236/179\) and normalized Choi pairing
\(-17/60144\) in both physical orientations.

## Quantitative response across the phase crossing

For two phases \(\rho_1>\rho_2\), let \(x=L(\rho_1)\) and \(y=L(\rho_2)\).
The cubic has positive roots \(x<y\), and writing the phase as a function of
the root gives
\[
 \frac{\rho_1-\rho_2}{y-x}=2(x+y)+\frac45+\frac{32}{25xy}.
\]
This divisor increases in each variable for \(x,y\ge1\). For example,
increasing \(x\) to \(x+h\) changes it by
\(h[2-32/(25x(x+h)y)]>0\) for \(h>0\).
The real endpoint score lies in \((12798/10000,12799/10000)\) and the
imaginary endpoint score lies in \((13271/10000,13272/10000)\) by the
exact determinant sign rule. Strict phase ordering places every intermediate
score between those two outer endpoints.

For the attained physical minimum \(m(\rho)=(21/16-L(\rho))/21\) in
either orientation, the resulting exact uniform bounds are
\[
 \frac{6966}{10^6}(\rho_1-\rho_2)
 < m(\rho_1)-m(\rho_2)
 < \frac{7107}{10^6}(\rho_1-\rho_2).
\]
Substituting \(x=y=21/16\) gives the derivative at the zero,
\(2100/299573\), by continuity. Substituting this endpoint only once
gives separate bounds on each side of the crossing. The replay records
those coefficients and the rational determinant sign evaluations.

## Equal nonaxial sharp values with different attaining ranks

Set \(r=\sqrt{46}\), \(s=\sqrt{41}\), \(h=rs\), and \(z=(2r+is)/15\).
Compare \(q_\star=(5,6z,3iz,0)/\sqrt{70}\) with
\(q_1=(5,6,3i,0)/\sqrt{70}\). Both have \(\tau=9/14\) and
\(\sigma=729/4900<\tau^2\). Their relative phase invariants are
\(\rho_\star=429/4900\) and \(\rho_1=27/196\).

At these fixed \(\tau,\sigma\), the prescribed-kernel factorization gives
\(F(1)=(18/7)(\rho-\rho_\star)\). The replay reconstructs the two
compressed characteristic polynomials and checks that every nonconstant
coefficient of \(F(1+y)\) is positive for each ray. The constant terms
are zero at \(q_\star\) and \(1107/8575\) at \(q_1\). Since \(N(1+y)>0\)
for \(y\geq0\), the top score is \(1\) in both cases, with multiplicities
two and one, respectively.

At \(q_\star\) the replay verifies the top eigenmatrix
\[
 B_\star=\begin{pmatrix}
 4377+6ih & -400r+170is & 85s+200ir & 0\\
 72r-54is & 311+8ih & 4h+1112i & 0\\
 -27s-36ir & 4h-448i & 1141-2ih & 0\\
 0&0&0&975
 \end{pmatrix}.
\]
It annihilates \(q_\star\), has squared Frobenius norm \(34329750\), and
has principal minor \(975^3(1459+2ih)/625\) on indices \((0,1,3)\).
Thus its Frobenius normalization attains the infimum at exact rank three.

At \(q_1\) the top eigenline is spanned by the rank-two matrix
\(K=-iE_{13}/2+E_{23}+iE_{31}/2-E_{32}\), with zero-based indices.
For real \(\epsilon\ne0\), \(K+\epsilon(E_{00}-5E_{01}/6)\) annihilates
\(q_1\) and its \((0,2,3)\) principal minor is \(\epsilon\), so it has
exact rank three. Its score after Frobenius normalization is
\[
 \frac{5/2+83\epsilon^2/72}{5/2+61\epsilon^2/36}\longrightarrow 1.
\]
The minimizing line therefore supplies a limit, with strict inequality
for each member of the approximating family at \(u>0\).

For each ray and either physical orientation at \(t=-u<0\), the sharp
normalized Choi infimum at exact rank three is \((1-4u)/16\).
In particular the two values are \(1/40\) at \(u=3/20\) and \(0\) at
\(u=1/4\). The pairing is nonnegative on each prescribed kernel
exactly when \(u\le 1/4\). At \(u=0\) every unit test attains \(1/16\).
This comparison concerns the calibrated model on two prescribed right
kernels. [Chapter 39 dependency #8449](https://github.com/the-omega-institute/trureturing-books/issues/8449)
[Prescribed-kernel factorization #3717](https://github.com/the-omega-institute/trureturing-experiments/pull/3717)

## Exact witnesses and canonical floor

- The threshold ray \((\sqrt3,i\sqrt5,0,0)\) gives
  \((\tau,\sigma,\rho)=(5/8,25/64,-15/64)\). Here \(F(1)=0\),
  \(F'(1)=1005/64\), and \(1\) is a double top eigenvalue. At \(u=1/4\)
  its sharp pairing is zero.
- The rays \((1,1,0,0)\) and \((1,i,0,0)\) have opposite endpoint phases
  and both have score \(1\). Pure axial and circular triplet kernels have
  scores \((1+\sqrt{33})/4\) and \(1+\sqrt2/2\), respectively.
- The unit rays \((1/\sqrt3,1/\sqrt2,i/\sqrt6,0)\) and
  \((1/\sqrt3,i/\sqrt2,-1/\sqrt6,0)\) have the same \((\tau,\sigma)=(2/3,1/9)\)
  and opposite phases \(\rho=\pm1/9\). At \(u=4/17\), the exact evaluations
  \(P(17/16)=79019323754065/22799473113563136\) and
  \(-60253336208047/22799473113563136\) give positive and negative sharp
  pairings, respectively. The replay also transports the explicit
  rank-three negative-phase witness from the earlier exact audit.
- A Gaussian-integer matrix with rows \((4,2i,0,0),(0,0,0,0),(0,0,1,0),(0,0,0,1)\)
  has rank three and right kernel \(\mathbb C(1,2i,0,0)\). Its squared
  Frobenius norm is \(22\) and its unnormalized score is \(28\). After
  Frobenius normalization it pairs to \(-1/880\) at scale \(-1/5\) in
  both physical orientations.

The unrestricted rank-at-most-three floor is
\((1-4u(1+\sqrt2/2))/16\), with cutoff magnitude \((2-\sqrt2)/4\).
For an independent bound from \(F\), set \(d=1-\tau\), \(w_0=\sqrt{\sigma}\)
and evaluate at \(x=1+\sqrt2/2\), using the worst phase \(\rho=-d w_0\).
The checked polynomial expansion gives the lower bound
\[
 (55/2+30\sqrt2)d+(7/2)w_0^2
\]
with remainder
\[
 (249/2+74\sqrt2)d(1-d)+(19+8\sqrt2)d^3
 +(17+8\sqrt2)d(1-w_0^2)+(11+8\sqrt2)d(1-w_0)
 +(6+4\sqrt2)d^2w_0.
\]
Each term is nonnegative on the domain. Therefore \(L(q)\le1+\sqrt2/2\)
with equality exactly at \((\tau,\sigma,\rho)=(1,0,0)\).
Every rank-at-most-three test has a nonzero right-kernel vector. The
canonical rank-three witness, writing \(b=(2-\sqrt2)/2\), has rows
\((1+\sqrt2,0,0,0),(0,b,-ib,0),(0,ib,b,0),(0,0,0,\sqrt2-1)\).
It kills \((0,1,-i,0)\) and has squared norm \(12-4\sqrt2\) and
unnormalized score \(8+2\sqrt2\). The replay checks its physical rank, kernel,
norm, and slope in both orientations. Its physical pairing attains the
floor for all \(u\ge0\) by the affine pairing identity and equals zero at the
cutoff. [Written negative-ray floor and attainers](https://github.com/the-omega-institute/trureturing-experiments/blob/7007d4b13ff916915eeec6df4e16c6b1b74d9a71/experiments/ch39-omega-research/replay/ch39-cyclic-qutrit-amplification/negative-ray.md#exact-witnesses-and-transport)

## Source and Lean scope

The replay follows the landed Pauli double commutators, sector outer products,
Bell frame, column-major pairing, and calibrated unitary conjugation in
`CyclicChoiModel.lean`. The conjugation and signed normalization follow from
`normalizedChoi_sector` and `pairing_transport`.
[Pauli operators and sector](https://github.com/the-omega-institute/trureturing/blob/81bb20ab84c94d8e65c469f0ed50b587105288c8/D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicChoiModel.lean#L52-L98)
[All-real Choi identity](https://github.com/the-omega-institute/trureturing/blob/81bb20ab84c94d8e65c469f0ed50b587105288c8/D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicChoiModel.lean#L328-L343)
[Pairing and transport](https://github.com/the-omega-institute/trureturing/blob/81bb20ab84c94d8e65c469f0ed50b587105288c8/D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicChoiModel.lean#L443-L473)

A standalone Lean check covers the scalar criterion under `HasScoreSign`,
the threshold under `HasScoreSign` and the invariant bounds, and transported
nonnegativity under `HasKernelScore` and \(u\ge0\). The universal statement
that every unit complex \(q\) admits an \(L\) with `HasKernelScore q L` remains
open in Lean. The written compression argument and exact replay establish the
matrix-to-scalar identity used here.
[Qutrit formalization #43916](https://github.com/the-omega-institute/trureturing/issues/43916)

The signed qubit comparison has a separate formalization issue and a landed
exact replay.
[Signed qubit formalization #43911](https://github.com/the-omega-institute/trureturing/issues/43911)
[Signed rank-two replay #3708](https://github.com/the-omega-institute/trureturing-experiments/pull/3708)
