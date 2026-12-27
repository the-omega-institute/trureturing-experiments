# Quantum memory for one arithmetic answer about complementary slots

Supports two paragraphs of §30.12.1 of *Geometric Intuition for Quantum Computing*:

1. Deciding whether the true two-frame address exceeds $5040$ needs four-dimensional quantum memory; with $85$ frames the endpoint index is decided by the first row, so one stored qubit suffices; for every $r\ge1$ an explicit frame count (for $r=2$, $6246$) makes the index $r$ or $r+1$ according as the first $r$ true rows are lexicographically below $(2,\dots,2)$ or not, and answering correctly needs $r$ stored qubits.
2. For a general threshold word $w$ the number of qubits is $k(w)$, the number of positions of $w$ in $1,\dots,6$, less one if the last nonzero position is $1$; with only classical records and abstention the optimal worst-case success $p_r$ for $(2,\dots,2)$ satisfies $rp_r\to1$; with independently prepared copies and only classical records, the last position needs exactly two copies and every earlier one exactly three; in the $6246$-frame example two copies of the first marker still need four-dimensional memory and three copies need one qubit.

## Model

Each slot is one of the complementary pairs $A=\{0,7\}$, $B=\{1,6\}$, $C=\{2,5\}$, $D=\{3,4\}$, with either orientation. True row $i$ writes the digit $8i+(7-i)=7(i+1)$. Each frame supplies the cube marker $P_i$ of its true row (Bloch vector $((-1)^{i_1},(-1)^{i_2},(-1)^{i_3})/\sqrt3$), so $P_i+P_{7-i}=I$ and $\operatorname{tr}P_xP_y=1-d_H(x,y)/3$. The reader may act jointly on the markers and keep any classical record and some quantum memory; then the axes are revealed, and it must answer correctly for every input. Any such procedure refines into Kraus operators $K$ (one per classical outcome after refinement into finitely many decision tables); the memory dimension is at least $\operatorname{rank}K$.

**Lemma 0 (commutation).** Fix an axis order $\sigma$; the true-row strings form an orthonormal product basis, and let $F_\sigma$ be the projection onto the strings with answer "yes". For each Kraus operator, $M=K^*K$ commutes with every $F_\sigma$. Conversely, Kraus operators whose $K^*K$ commute with all $F_\sigma$ give a correct reader.

*Proof.* After the axes are revealed, the images of "yes" and "no" strings under one $K$ must be perfectly distinguishable, so $\langle Kx,Ky\rangle=0$ for $x\in\operatorname{ran}F_\sigma$ and $y\in\operatorname{ran}(I-F_\sigma)$, that is $F_\sigma M(I-F_\sigma)=0$; taking adjoints, $M$ commutes with $F_\sigma$. Conversely, if $M$ commutes with $F_\sigma$ then $\langle Kx,Ky\rangle=\langle x,M(I-F_\sigma)y\rangle=\langle x,(I-F_\sigma)My\rangle=0$, so the projection onto $K\operatorname{ran}F_\sigma$ decides. This is the condition of Ballester, Wehner and Winter for state discrimination with post-measurement information ([arXiv:quant-ph/0608014](https://arxiv.org/abs/quant-ph/0608014), §5). $\square$

If the commutant of a family of such projections, compressed to a subspace $W$ that reduces all of them, consists of scalars, then for each $K$ the compression of $M$ to $W$ is $c_KI_W$. Since $\sum K^*K=I$, some $c_K>0$, and that $K$ is injective on $W$, so the memory has dimension at least $\dim W$.

Two non-commuting rank-one projections on $\mathbb C^2$ (for instance $P_x,P_y$ with $x\ne y$ and $y\ne7-x$) generate all $2\times2$ matrices, so their commutant is scalar.

## 1. The domain question for two frames

The reader must decide whether the true two-frame address exceeds $5040$. The two-frame address is $h=4096+64\cdot7(i_1+1)+7(i_2+1)$. Four axis orders suffice:

| axis order | true addresses $h\le5040$ | $F$ (out of domain) |
| --- | --- | --- |
| $A,A$ | $4551,4600$ | $P_0\otimes I$ |
| $B,C$ | $5013,5034$ | $P_1\otimes I$ |
| $B,A$ | $4999$ | $P_1\otimes P_0$ |
| $B,B$ | $5006$ | $P_1\otimes P_1$ |

The first two rows force $M=I\otimes N$; the last two force $[N,P_0]=[N,P_1]=0$, so $N$ is scalar and every nonzero branch has rank $4$. Keeping both markers and measuring them along the revealed axes attains $4$. In particular, for $\{1,6\},\{0,7\}$ only $4999$ is out of domain, and for $\{1,6\},\{1,6\}$ only $5006$.

## 2. Eighty-five frames: one qubit

Let the first slot be complementary and the other $84$ arbitrary. Rows $0$–$3$ give digits at most $28$, so $u=q/64^{85}<93/64$; rows $4$–$7$ give $u\ge99/64$. Here $s=510$ and $j=1$ ($64<510\le4096$). With the leading term $A=\frac{21}{256\cdot64}u(s+\log_2u)$ of [lcm-endpoint-prefix-reader.md](../ch22-s04-notes/lcm-endpoint-prefix-reader.md), §1, the low branch has $A<21\cdot93\cdot511/2^{20}<0.952$ and the high branch $A\ge21\cdot99\cdot510/2^{20}>1.011$, while $|Q_1-A|<60\cdot511^2/8^{85}<0.001$. So $J(L_q)=1$ for true first rows $0$–$3$ and $J(L_q)=2$ for rows $4$–$7$. These estimates rest on explicit prime bounds under the Riemann hypothesis, which the book takes from the frozen theorem `D5.S3.Zeros.GRH.riemannHypothesis`. Storing the first marker suffices; axes $A$ and $B$ give $F=P_0\otimes I$ and $P_1\otimes I$, so $M=I\otimes N$ has rank at least $2$.

## 3. Threshold words and their frame counts

Let $N=64^r$, $w=(w_1,\dots,w_r)$, $u_w=1+\sum_k7(w_k+1)64^{-k}$, $v_w=u_w-3/N$ and $t_w=\lceil aN/v_w\rceil$ with $a=128/63$. Then $N<t_w<2N$, so $N<6t_w<64N$ and the two candidates are $r$ and $r+1$.

**Lemma 1.** For every input, $J(L_{q_{t_w}})=r+\mathbf 1\{x\ge_{\rm lex}w\}$, where $x$ is the string of the first $r$ true rows.

*Proof.* If $x\ge_{\rm lex}w$ then $u\ge u_w=v_w+3/N$. If $x<_{\rm lex}w$, the two prefixes differ by a positive multiple of $7/N$ and the later digits add less than $1/N$, so $u\le v_w-3/N$. On $[1,2]$, $|T_r'|\ge32N/63$ for $T_r(u)=aN/u-\log_{64}u$, and $0\le t_w-T_r(v_w)<7/6$. So on the high side $t_w-T_r(u)\ge32/21$ and on the low side $T_r(u)-t_w>32/21-7/6=15/42$. Both exceed the error $1/200$ of the crossing window ([crossing-clock-decoder.md](crossing-clock-decoder.md), proof of Lemma 1), so the index at depth $t_w$ is $r+1$ and $r$ respectively. $\square$

For $w=(2,\dots,2)$, $v_w=4/3-10/(3N)$ and $t_w=102,6246,399462$ for $r=1,2,3$.

**Theorem 2.** The least memory dimension of a correct reader is $2^{k(w)}$, with $k(w)$ as in the book.

*Upper bound.* Delete trailing zeros of $w$; they do not affect "$x<w$". Let $\ell$ be the last position. At an interior position with $w_i\in\{0,7\}$ only axis $A$ contains the row $w_i$, and on the other axes both rows compare the same way. At the last position with $w_\ell\in\{1,7\}$ likewise only axis $A$ separates the answers. So measure those positions along $A$ in advance and keep the classical outcome; store the other $k(w)$ markers (interior positions with $w_i\in\{1,\dots,6\}$, and the last if $w_\ell\in\{2,\dots,6\}$) and measure them along their revealed axes.

*Lower bound.* Freeze each non-stored position: an interior $w_e\in\{0,7\}$ at the marker of row $w_e$, the last position at $P_0$ if $w_\ell=1$ and at $P_7$ if $w_\ell=7$, trailing positions at any marker. Let $W$ be the resulting $2^{k}$-dimensional subspace. Each $F_\sigma$ is a sum of products of local projections that are $0$, $I$, or diagonal in the $A$ basis at frozen positions, so $W$ reduces every $F_\sigma$. On axis $A$ a frozen interior position passes the comparison on; the frozen last position contributes the value $1$ on one axis and $0$ on another.

Now argue from the last stored position backwards. If the last stored position is $\ell$ with $w_\ell=d\in\{2,\dots,6\}$, its local "less" projections are $P_a$ for every axis $\{a,7-a\}$ with $a<d\le7-a$; these include $P_0$ and $P_1$, so the commutant is scalar. Suppose a stored position with $w_i=d\in\{1,\dots,6\}$ is followed by a tail family $\mathcal G$ of compressed tail projections with scalar commutant, containing an element $\ne0$ and an element $\ne I$. Axis $A$ gives $P_0\otimes I$, so $M=P_0\otimes B_0+P_7\otimes B_1$. The axis containing $d$ gives $P_d\otimes G$ if $d\le3$ and $I-P_d\otimes(I-G)$ if $d\ge4$, for $G\in\mathcal G$. In the $A$ basis $P_d$ has diagonal entries $p,1-p$ with $p=\operatorname{tr}P_0P_d\in\{1/3,2/3\}$ and a nonzero off-diagonal entry, so commuting gives $[B_0,G]=[B_1,G]=0$ and $B_0G=GB_1$. Hence $B_0,B_1$ are scalars, and choosing $G\ne0$ (or $G\ne I$) shows that they are equal. When the tail consists of frozen positions only, $\mathcal G=\{0,1\}$ and the same computation with $P_0$ and $P_d$ or $P_{7-d}$ applies. So the compressed commutant is scalar, and the memory has dimension at least $2^{k(w)}$. $\square$

For example $w=(1,1)$ has $k=1$: the last position is measured along $A$ in advance, since only row $0$ is below $1$. For $w=(2,\dots,2)$, $k=r$.

## 4. Classical records with abstention

Take the threshold $w=(2,\dots,2)$. Now all markers are measured before the axes are revealed; the reader may abstain but every answer must be correct. Let $p_r$ be the best worst-case success. If every axis is $C$, or the first non-$C$ axis is $D$, then $x\ge w$. Otherwise the first non-$C$ axis is at position $k$ and is $A$ or $B$ with low row $a\in\{0,1\}$, and $x<w$ iff the first $k$ rows are $2,\dots,2,a$. Put $F_{k,a}=P_2^{\otimes(k-1)}\otimes P_a\otimes I$.

*Upper bound $p_r\le1/r$.* Refine the measurement into effects with deterministic answer tables. An effect that issues "index $r$" in the context $(k,a)$ (axes $C$ except an $A$ or $B$ at position $k$) must vanish on the strings with index $r+1$ there, so it lives in $\operatorname{ran}F_{k,a}$. These ranges intersect trivially for different $(k,a)$, so each effect serves at most one such context, and the corresponding sums satisfy $\sum_{k,a}E_{k,a}\le I$. For the input $2^{k-1}a2^{r-k}$, $\operatorname{tr}(E_{k,a}\rho)\ge p_r$. Compressing the reference state $P_2^{\otimes r}$ by $F_{k,a}$ gives $\operatorname{tr}(E_{k,a}P_2^{\otimes r})=\operatorname{tr}(P_aP_2)\operatorname{tr}(E_{k,a}\rho)$. With $\operatorname{tr}P_0P_2=2/3$ and $\operatorname{tr}P_1P_2=1/3$, summing over $(k,a)$ gives $rp_r\le1$.

*Lower bound $p_r\ge1/(s_r+3)$*, with $s_0=0$ and $s_{n+1}=1+s_n/2+\sqrt{s_n^2/4+2/3}$. The operator $S_r=\sum_{k,a}F_{k,a}=(P_0+P_1)\otimes I+P_2\otimes S_{r-1}$ has norm $s_r$: in the $C$ basis $P_0+P_1$ has diagonal $(1,1)$ and eigenvalues $1\pm\sqrt{2/3}$, so on each eigenvector of $S_{r-1}$ with eigenvalue $\lambda$ the operator acts as $\begin{pmatrix}1+\lambda&c\\\bar c&1\end{pmatrix}$ with $|c|^2=2/3$, whose top eigenvalue increases with $\lambda$. Measure $\{F_{k,a}/s_r\}$ together with the remainder, and issue $r$ when the revealed context matches the outcome. This is error-free because $P_2P_5=P_aP_{7-a}=0$, and it succeeds with probability $1/s_r$ on every input with index $r$. Alternatively, measure each position along a uniformly chosen axis among $A,B,C$, and issue $r+1$ when some position before $k$ was measured along $C$ with outcome $5$, or position $k$ along its true axis with the high row; every input with index $r+1$ succeeds with probability at least $1/3$. Mixing the two with probabilities $s_r/(s_r+3)$ and $3/(s_r+3)$ gives at least $1/(s_r+3)$ on every input.

Since $s_n\ge n$ and $s_{n+1}-s_n-1=\frac{2/3}{\sqrt{s_n^2/4+2/3}+s_n/2}\le\frac2{3s_n}$, we get $s_r=r+O(\log r)$, and $r/(s_r+3)\le rp_r\le1$ gives $rp_r\to1$.

## 5. Independent copies

Take the threshold $w=(2,\dots,2)$. Now position $i$ supplies $k_i$ independent copies of its true marker, all copies are measured before the axes are revealed, only classical outcomes are kept, and every answer must be correct.

*Sufficiency of $(3,\dots,3,2)$.* With the earlier rows equal to $2$, position $i<r$ separates the answers on axes $A$ and $B$ (a row below $2$ against a row above) and on $C$ (row $2$ passes to the tail, row $5$ is above); $D$ never separates. At the last position only $A$ and $B$ separate. Measuring one copy along each separating axis and reading the true row on the revealed axis decides.

*Necessity.* Fix position $i$. Let the other positions carry known rows and axes chosen so that all its $m_i$ separating axes separate simultaneously (prefix $2,\dots,2$ on axes $C$, and if $i<r$ a tail below the threshold tail), and absorb their markers into the measurement. A deterministic answer table must, on each separating axis, annihilate the $k_i$-fold copy state of the row with the other answer. Rows on different axes are different, so the effect annihilates $m_i$ distinct states $\psi^{\otimes k_i}$. Any $k_i+1$ distinct pure qubit states have linearly independent $k_i$-th tensor powers, which span the symmetric space of dimension $k_i+1$: in a coordinate where all ratios $z$ are finite, the powers have coordinates $1,z,\dots,z^{k_i}$ up to fixed binomial factors, and the Vandermonde determinant is nonzero. If $k_i<m_i$, every effect vanishes on the input space, which is impossible since the effects sum to $I$. So each position $i<r$ needs $3$ copies and the last needs $2$.

## 6. The $6246$-frame example with extra copies of the first marker

Let $r=2$, with $k$ copies at the first position and one at the second.

*Three copies:* measure them along $A$, $B$, $C$ in advance and store the second marker. On $D$ the first row is always above $2$. One qubit suffices, and it is needed: restricting to the first row $2$ on axis $C$ leaves the one-position problem with threshold $2$, which needs dimension $2$ by Theorem 2.

*Two copies still need dimension $4$.* For a Kraus operator $K$ write $K(\xi)v=K(\xi^{\otimes2}\otimes v)$ for a first-position vector $\xi$ and $v\in\mathbb C^2$. Axis $A$ decides by the first row, so $K(\psi_7)^*K(\psi_0)=0$; likewise $K(\psi_6)^*K(\psi_1)=0$. On axis $C$, row $5$ is always above, while row $2$ passes the comparison to the second position, whose "less" projections $F$ (one per second axis) have scalar commutant. So $K(\psi_2)^*K(\psi_2)=cI$ and $K(\psi_5)^*K(\psi_2)F=0$ for every such $F$; since the ranges of these $F$ span $\mathbb C^2$, $K(\psi_5)^*K(\psi_2)=0$. With the antiunitary map $J(s,t)=(-\bar t,\bar s)$, which sends each marker to its antipode, every entry of $K(J\xi)^*K(\xi)$ is a homogeneous holomorphic polynomial of degree $4$ in $\xi=(s,t)$. It vanishes at the six distinct projective points of the rows $0,7,1,6,2,5$, so it vanishes identically. For a branch with $c>0$, $K(\xi)$ has rank $2$ at $\psi_2$, hence at all but finitely many projective points; choose $\xi$ with both $\xi$ and $J\xi$ outside them. The ranges of $K(\xi)$ and $K(J\xi)$ are orthogonal and two-dimensional, so the memory has dimension at least $4$. With one copy the same bound is Theorem 2. $\square$

## What the program checks

`endpoint-index-memory.py` (python-flint 0.9.0, about a minute) works in the field $\mathbb Q(\sqrt3,i)$ with exact arithmetic. It lists the out-of-domain addresses of all sixteen axis orders and computes the commutant of the four projections (dimension $1$); checks the $85$-frame bounds; computes $t_w=102,6246,399462$ and verifies Lemma 1 with its margins for all words of length at most $2$ and for $(2,2,2)$; checks the formula for $k(w)$ and the explicit reader for all words of length at most $3$; computes the compressed commutant of Theorem 2 for all $64$ words of length $2$ and the nonzero words of length $1$ (dimension $1$ each); checks the overlaps, the characterization of index $r$ for $r\le4$, $\|S_r\|=s_r$ for $r\le4$ by power iteration, and $r/(s_r+3)>0.99$ at $r=10^4$; and checks the separating axes, the copy counts $(3,3,2)$, the independence of the squares of three markers, the six distinct points and the $(3,1)$ reader. It prints `PASS 26 checks`.
