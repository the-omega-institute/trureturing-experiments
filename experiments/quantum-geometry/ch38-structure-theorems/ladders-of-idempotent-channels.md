# Ladders of idempotent channels

A unitary evolution loses nothing of a density matrix, a complete measurement whose result is discarded keeps only the diagonal entries, and complete depolarisation keeps only the trace. How finely can this loss be subdivided if every stage is a unital trace-preserving channel that changes nothing when it is applied twice? On $d\times d$ matrices at most $2d-2$ steps are possible. This note determines all ladders of that length. Each step either splits a full matrix block into two or merges two scalar blocks into one, and all stages of one ladder are block diagonal in one common basis, which the ladder determines. The complete measurement in that basis is itself a stage exactly when all splits come before all merges. From $d=4$ on this can fail. The note also gives the exact length of the longest chain between any two stages, and shows that the ladders into which nothing can be inserted have exactly the lengths $2m$ with $\ell(d)\le m\le d-1$, where $\ell(d)$ is the length of a shortest addition chain for $d$.

## 1. The question

[Section 38.36.2](https://github.com/the-omega-institute/trureturing-books/blob/ec72a4a047a49091ab19355df70b8590e7c31570/books/quantum-geometry/en/ch38-s36-rank-collapse-at-4096-sedenion-zero-divisors-and-nullspace-mass.md#sec-ch38-36-2) of *Geometric Intuition for Quantum Computing* follows the rank of a $64\times64$ transfer matrix through three stages, $64\to8\to1$. The first is a unitary evolution of $8\times8$ matrices. The second is the pinching $\mathcal P_{\mathrm{GR}}$, which deletes the off-diagonal entries. The third is the depolarising channel $\mathcal W_8(X)=\frac{\mathrm{tr}X}8I$. The section then asks how many stages such a staircase can have if every stage is a unital, trace-preserving, completely positive idempotent, consecutive stages are distinct and $\Phi_{t+1}\circ\Phi_t=\Phi_{t+1}$. From the literature it takes the bound of $2d-2$ steps on $d\times d$ matrices. It shows that the bound is attained by cutting one diagonal entry after the other off the large block and then averaging the diagonal entries one after the other into a single group. For $d=8$ this gives 14 steps. The first lowers the rank from 64 to 50, and the seventh reaches $\mathcal P_{\mathrm{GR}}$.

Three questions remain.

- Which other ladders have $2d-2$ steps?
- Does such a ladder have to pass through a complete pinching such as $\mathcal P_{\mathrm{GR}}$?
- How short can a ladder be if nothing can be inserted between two of its stages?

The answer to the second question is no, and the smallest example has $d=4$. The table lists the ranges of the stages. $M_a$ is the algebra of $a\times a$ matrices, $\mathbb C$ the $1\times1$ block, and $\mathbb CI_b$ the multiples of the identity on a block of size $b$.

| step | range | move | rank | $p$ |
| ---: | --- | --- | ---: | ---: |
| 0 | $M_4$ | | 16 | 3 |
| 1 | $M_3\oplus\mathbb C$ | split | 10 | 2 |
| 2 | $M_2\oplus\mathbb C\oplus\mathbb C$ | split | 6 | 1 |
| 3 | $M_2\oplus\mathbb CI_2$ | merge | 5 | 0 |
| 4 | $\mathbb C\oplus\mathbb C\oplus\mathbb CI_2$ | split | 3 | -1 |
| 5 | $\mathbb CI_2\oplus\mathbb CI_2$ | merge | 2 | -2 |
| 6 | $\mathbb CI_4$ | merge | 1 | -3 |

None of the ranges is the algebra $\mathbb C\oplus\mathbb C\oplus\mathbb C\oplus\mathbb C$ of all diagonal matrices in some basis. The number $p$ in the last column is defined in section 2. It falls by exactly 1 in every step, and this explains the bound $2d-2$.

## 2. Definitions and results

**Channels.** $M_d$ is the algebra of complex $d\times d$ matrices acting on $H=\mathbb C^d$, with the inner product $\langle X,Y\rangle=\mathrm{tr}(X^\dagger Y)$, where $\dagger$ is the conjugate transpose. A linear map $\Phi\colon M_d\to M_d$ is completely positive exactly when it has a *Kraus form* $\Phi(X)=\sum_iK_i^\dagger XK_i$ (Choi's theorem). It is unital if $\Phi(I)=I$ and trace preserving if $\mathrm{tr}\thinspace\Phi(X)=\mathrm{tr}X$. The rank of $\Phi$ as a linear map is its *Liouville rank*. Its *Choi rank* is the rank of the matrix $\sum_{ij}e_{ij}\otimes\Phi(e_{ij})$, where $e_{ij}$ are the matrix units. It equals the dimension of the span of the $K_i$ in any Kraus form. In this note an *idempotent channel* is a completely positive, unital, trace-preserving $\Phi$ with $\Phi\circ\Phi=\Phi$. The *depolarising channel* is $\mathcal W_d(X)=\frac{\mathrm{tr}X}dI$.

A *pinching* is a map $X\mapsto\sum_iQ_iXQ_i$, where the $Q_i$ are nonzero orthogonal projections with sum $I$. It is *complete* if all $Q_i$ have rank 1. The channel $\mathcal P_{\mathrm{GR}}$ of the book is the complete pinching in the standard basis.

**Ladders.** A *ladder* of length $L$ is a sequence $\mathrm{id}=\Phi_0,\Phi_1,\dots,\Phi_L=\mathcal W_d$ of idempotent channels with $\Phi_{t+1}\ne\Phi_t$ and $\Phi_{t+1}\circ\Phi_t=\Phi_{t+1}$. It is *unrefinable* if no idempotent channel can be inserted between two neighbours so that the result is again a ladder.

**Subalgebras.** In this note a *subalgebra* of $M_d$ is a subalgebra that contains $I$ and is closed under $\dagger$. The following structure theorem is standard, see for example Section III.1 of K. R. Davidson, *C\*-Algebras by Example*, Fields Institute Monographs 6, American Mathematical Society 1996. Apart from the Kraus form and basic linear algebra it is the only fact that the proofs quote.

> For a subalgebra $A$ there are pairwise inequivalent simple $A$-modules $V_1,\dots,V_k$, which are Hilbert spaces, and an orthogonal decomposition
>
> $$H=\bigoplus_{i=1}^kV_i\otimes\mathbb C^{b_i},\qquad A=\bigoplus_iB(V_i)\otimes I_{b_i},\qquad A'=\bigoplus_iI_{V_i}\otimes M_{b_i},\qquad A''=A.$$

Here $B(V)$ is the algebra of all linear maps of $V$ and $A'$ is the *commutant*, the set of all matrices that commute with $A$. Let $a_i=\dim V_i$. The summand $B(V_i)\otimes I_{b_i}$ is the *block* $(a_i,b_i)$ with size $a_i$ and multiplicity $b_i$. The multiset of the $(a_i,b_i)$ is the *type* of $A$. We have $\sum a_ib_i=d$. The number of blocks is $k(A)=k$, and $z_i$ is the projection of $H$ onto $V_i\otimes\mathbb C^{b_i}$. A block is *full* if $b_i=1$ and *scalar* if $a_i=1$. A *maximal abelian* subalgebra consists of all matrices that are diagonal in some orthonormal basis. It has $d$ blocks $(1,1)$.

**Lemma 1.** (a) $\Phi\mapsto\Phi(M_d)$ is a bijection from the idempotent channels onto the subalgebras of $M_d$. The inverse sends $A$ to the orthogonal projection $E_A$ of $M_d$ onto $A$, and

$$
E_A(X)=\sum_i\frac1{b_i}\sum_{s,t=1}^{b_i}F^{(i)}_{st}XF^{(i)\dagger}_{st},\qquad F^{(i)}_{st}=I_{V_i}\otimes e_{st}. \tag{1}
$$

Here $F^{(i)}_{st}$ acts on $V_i\otimes\mathbb C^{b_i}$ and is $0$ on the other summands of $H$.

(b) $E_B\circ E_A=E_B$ exactly when $B\subseteq A$.

(c) If $A$ has the type $\lbrace(a_i,b_i)\rbrace$, then $E_A$ has Liouville rank $\sum a_i^2$ and Choi rank $\sum b_i^2$. The nonzero eigenvalues of its Choi matrix are the numbers $a_i/b_i$, each with multiplicity $b_i^2$. If some of these numbers coincide, their multiplicities add up.

So ladders of length $L$ are the strictly decreasing chains $M_d=A_0\supsetneq A_1\supsetneq\dots\supsetneq A_L=\mathbb CI$ of subalgebras, with $\Phi_t=E_{A_t}$. The $A_t$ are the *rungs*. Unrefinable ladders are the chains into which no further subalgebra can be inserted.

**Inclusion matrices.** Let $B\subseteq A$ be subalgebras, $B$ with simple modules $W_j$ and blocks $(c_j,n_j)$. Let $\Lambda_{ij}$ be the multiplicity of $W_j$ in $V_i$, regarded as a $B$-module. This is the *inclusion matrix* $\Lambda=\Lambda(A{:}B)$. Counting dimensions in $V_i$ and copies of $W_j$ in $H$ gives

$$
a_i=\sum_j\Lambda_{ij}c_j,\qquad n_j=\sum_i\Lambda_{ij}b_i. \tag{2}
$$

Let $r_i=\sum_j\Lambda_{ij}$ and $s_j=\sum_i\Lambda_{ij}$ be the row and column sums. They are at least 1, because $V_i\ne0$ and $n_j\ge1$. Let $\lvert\Lambda\rvert$ be the sum of all entries and

$$
e(A{:}B)=2\lvert\Lambda\rvert-k(A)-k(B)=\sum_i(r_i-1)+\sum_j(s_j-1)\ge0. \tag{3}
$$

**Splits and merges.** $B$ is a *split* of $A$ if one block $B(V)\otimes I_b$ of $A$ is replaced by $(B(V')\oplus B(V''))\otimes I_b$ for an orthogonal decomposition $V=V'\oplus V''$ into nonzero subspaces. On types this is $(a,b)\to(a',b),(a'',b)$ with $a'+a''=a$. $B$ is a *merge* of $A$ if two blocks of the same size, on $V_i\otimes\mathbb C^{b_i}$ and $V_{i'}\otimes\mathbb C^{b_{i'}}$, are replaced by $\lbrace(x\otimes I_{b_i})\oplus(uxu^\dagger\otimes I_{b_{i'}}):x\in B(V_i)\rbrace$ for a unitary map $u\colon V_i\to V_{i'}$. On types this is $(a,b_i),(a,b_{i'})\to(a,b_i+b_{i'})$. A split is *simple* if it acts on a full block, $b=1$. A merge is *simple* if it acts on two scalar blocks, $a=1$.

**Theorem 1 (length of an interval).** Let $B\subseteq A$ be subalgebras of $M_d$ with inclusion matrix $\Lambda$.

(a) The longest strictly decreasing chain of subalgebras from $A$ to $B$ has exactly $e(A{:}B)$ steps.

(b) For $A\supseteq C\supseteq B$ the longest chain from $A$ to $B$ through $C$ has exactly $e(A{:}B)-2\sum_j(s_j-1)(t_j-1)$ steps, where $s_j$ are the column sums of $\Lambda(A{:}C)$ and $t_j$ the row sums of $\Lambda(C{:}B)$.

(c) No subalgebra lies strictly between $A\supsetneq B$ exactly when $e(A{:}B)=1$, and exactly when $B$ is a split or a merge of $A$.

(d) All unrefinable chains from $A$ to $B$ have lengths of the same parity as $e(A{:}B)$.

**Corollary 1.** (a) A ladder has at most $2d-2$ steps, and this is attained.

(b) The longest ladder through a subalgebra $A$ of type $\lbrace(a_i,b_i)\rbrace$ has exactly $2d-2-2\sum_i(a_i-1)(b_i-1)$ steps. So $A$ lies on a ladder of length $2d-2$ exactly when every block has $a_i=1$ or $b_i=1$.

(c) The longest chain from $A$ to $\mathbb CI$ has $2\sum a_i-k-1$ steps.

For $d\le3$ every subalgebra lies on a ladder of length $2d-2$. For $d=4$ the only type that does not is $M_2\otimes I_2$. The longest ladder through it has 4 steps instead of 6.

**The potential.** For $A$ of type $\lbrace(a_i,b_i)\rbrace$ let $p(A)=\sum a_i-\sum b_i$. Then $p(M_d)=d-1$ and $p(\mathbb CI)=1-d$, and a maximal abelian subalgebra has $p=0$.

**Theorem 2.** Let $B\subseteq A$.

(a) $p(A)-p(B)=\sum_ib_i(r_i-1)+\sum_jc_j(s_j-1)\ge e(A{:}B)$. In particular $p(B)\le p(A)-1$ if $B\ne A$.

(b) $p(A)-p(B)=1$ exactly when $B$ is a simple split or a simple merge of $A$.

(c) The ladders of length $2d-2$ are exactly the sequences of $2d-2$ simple splits and simple merges that start at $M_d$. Every such sequence ends at $\mathbb CI$ and consists of $d-1$ splits and $d-1$ merges.

**Frames.** Let $d\ge2$. A *frame* is a set $F$ of $d$ pairwise orthogonal lines in $H$. $D_F$ is the maximal abelian subalgebra of the matrices that are diagonal with respect to $F$, and $\mathcal P_F=E_{D_F}$ is the complete pinching of the frame. A *marked partition* of $F$ is a partition of the set $F$ in which some of the parts with at least two elements are marked as full. The other parts are called scalar. With $H_S=\bigoplus_{\ell\in S}\ell$ it defines the subalgebra

$$
\bigoplus_{S\text{ full}}B(H_S)\ \oplus\bigoplus_{S\text{ scalar}}\mathbb CI_{H_S}.
$$

A simple move on marked partitions either divides a full part into two nonempty parts, each marked full if it has at least two elements, or replaces two scalar parts by their union, again a scalar part. A *coordinate ladder* on $F$ is a sequence of $2d-2$ simple moves that starts at the partition with the single full part $F$.

**Theorem 3 (frame of a longest ladder).** Let $d\ge2$ and let $A_0\supset\dots\supset A_{2d-2}$ be a ladder of length $2d-2$.

(a) There is exactly one frame $F$ such that every rung is given by a marked partition of $F$. $D_F$ is the algebra generated by the centres of all rungs.

(b) This gives a bijection from the ladders of length $2d-2$ onto the pairs of a frame $F$ and a coordinate ladder on $F$.

(c) Two such ladders are conjugate by a unitary matrix exactly when some bijection of their frames carries one coordinate ladder to the other. So the classes are the orbits of the symmetric group $S_d$ on the finite set of coordinate ladders on $\lbrace1,\dots,d\rbrace$.

(d) $\mathcal P_F$ commutes with every channel of the ladder, whether or not it is one of them.

**Words.** The *word* of a ladder of length $2d-2$ has the letter $S$ at place $t$ if the step from $A_{t-1}$ to $A_t$ is a split and $M$ if it is a merge. Let $h_t$ be the number of $S$ minus the number of $M$ among the first $t$ letters. The table in section 1 has the word $SSMSMM$.

**Theorem 4.** Let $d\ge2$ and consider ladders of length $2d-2$.

(a) A word with $d-1$ letters $S$ and $d-1$ letters $M$ occurs exactly when $h_t\ge1$ for $0<t<2d-2$. There are $\frac1{d-1}\binom{2d-4}{d-2}$ such words, the Catalan number $C_{d-2}$.

(b) The channel $\Phi_t$ is a pinching exactly when $A_t$ contains a maximal abelian subalgebra, and exactly when there is no merge among the first $t$ steps. The algebra $A_t$ is abelian exactly when there is no split after step $t$.

(c) Some rung is a maximal abelian subalgebra exactly when the word is $S^{d-1}M^{d-1}$, that is, when all splits come before all merges. Then this rung is $A_{d-1}=D_F$ and no other rung is maximal abelian.

(d) The first step always leads to a pinching with two projections. For $d=2$ and $d=3$ every ladder of length $2d-2$ has a maximal abelian rung. For every $d\ge4$ some ladder of length $2d-2$ has none.

(e) $(A_t)\mapsto(A'_{2d-2-t})$ is an involution on the set of these ladders. It reverses the word, exchanges $S$ and $M$, and exchanges Liouville and Choi rank.

**Corollary 2 (ranks).** On a ladder of length $2d-2$ a merge lowers the Liouville rank by 1 and a split of a block of size $a=a'+a''$ lowers it by $2a'a''\ge2$. All merges together lower it by $d-1$, all splits by $d(d-1)$. The possible ranks after the first step are $a^2+(d-a)^2$ with $1\le a\le\lfloor d/2\rfloor$. For $d=8$ they are $50$, $40$, $34$ and $32$.

So the step $64\to50$ of the book is one of four possible first steps, and the stage $\mathcal P_{\mathrm{GR}}$ is reached at step 7 or not at all. A ladder of 14 steps that merges before it has finished splitting has no complete pinching as a stage. It still starts with a pinching, and by Theorem 3(d) it still determines one complete pinching that commutes with all its stages.

**Addition chains.** An *addition chain* for $d$ of length $\ell$ is a sequence $1=x_0,x_1,\dots,x_\ell=d$ in which every $x_u$ with $u\ge1$ is a sum $x_v+x_w$ with $v,w<u$, where $v=w$ is allowed. Let $\ell(d)$ be the smallest length. For $d=2,\dots,10$ it is $1,2,2,3,3,4,3,4,4$.

**Theorem 5.** Let $d\ge2$.

(a) The set of lengths of unrefinable ladders is $\lbrace2m:\ell(d)\le m\le d-1\rbrace$.

(b) A step of an unrefinable ladder lowers the Liouville rank by at most a factor of 2. So an unrefinable ladder has at least $2\log_2d$ steps. This number is attained exactly when $d=2^q$, and then the ladder of length $2q$ is unique up to conjugation by a unitary matrix. For $0\le i<q$ it runs through

$$
M_{2^{q-i}}\otimes I_{2^i}\ \supset\ (M_{2^{q-i-1}}\oplus M_{2^{q-i-1}})\otimes I_{2^i}\ \supset\ M_{2^{q-i-1}}\otimes I_{2^{i+1}} .
$$

Its Liouville ranks are $4^q,\frac{4^q}2,\frac{4^q}4,\dots,2,1$, and at every rung the product of Liouville rank and Choi rank is $d^2$.

For $d=8$ the lengths are $6,8,10,12,14$. The shortest ladder is

$$
M_8\supset M_4\oplus M_4\supset M_4\otimes I_2\supset(M_2\oplus M_2)\otimes I_2\supset M_2\otimes I_4\supset(\mathbb C\oplus\mathbb C)\otimes I_4\supset\mathbb CI_8
$$

with ranks $64,32,16,8,4,2,1$. Its stage of rank 8 is not abelian, so rank 8 alone does not identify a complete pinching. The section of the book shows that the two ranks of a unital channel have a product of at least $d^2$. This ladder attains the bound at every rung.

**Proposition 6 (counting).** Let $N(d)$ be the number of coordinate ladders on $\lbrace1,\dots,d\rbrace$, which is the number of ladders of length $2d-2$ with a prescribed frame.

(a) For a multiset $\mu$ of integers $\ge2$ and $c\ge0$ let $N(\mu;c)$ be the number of ways to continue by simple moves to the partition with a single scalar part from a marked partition with full parts of sizes $\mu$ and $c$ scalar parts. Then $N(d)=N(\lbrace d\rbrace;0)$, $N(\varnothing;1)=1$, and in all other cases

$$
N(\mu;c)=\binom{c}{2}N(\mu;c-1)+\frac12\sum_{m\in\mu}\sum_{x=1}^{m-1}\binom{m}{x}N\bigl(\mu_{m,x};c+\epsilon(x)+\epsilon(m-x)\bigr).
$$

Here $m$ runs over $\mu$ with multiplicity, $\mu_{m,x}$ is $\mu$ with $m$ replaced by those of the numbers $x$, $m-x$ that are at least 2, $\epsilon(1)=1$, $\epsilon(x)=0$ for $x\ge2$, and the first term is $0$ for $c\le1$.

(b) Exactly $\bigl(d!(d-1)!/2^{d-1}\bigr)^2$ coordinate ladders pass through $D_F$.

(c) A permutation of $\lbrace1,\dots,d\rbrace$ that fixes a coordinate ladder is a product of disjoint transpositions. If $N_u(d)$ is the number of coordinate ladders fixed by $(1\ 2)(3\ 4)\cdots(2u-1\ 2u)$, then the number of unitary classes of ladders of length $2d-2$ is

$$
\sum_{0\le2u\le d}\frac{N_u(d)}{2^uu!(d-2u)!},\qquad N_0(d)=N(d).
$$

The numbers in the following table are computed. The last column counts the classes whose ladders have a maximal abelian rung.

| $d$ | words | $N(d)$ | through $D_F$ | unitary classes | with a maximal abelian rung |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 1 | 1 | 1 | 1 |
| 3 | 1 | 9 | 9 | 2 | 2 |
| 4 | 2 | 378 | 324 | 22 | 18 |
| 5 | 5 | 45630 | 32400 | 522 | 353 |
| 6 | 14 | 12683790 | 7290000 | 24175 | 13126 |
| 7 | 42 | 7014220920 | 3214890000 | 1905441 | 821904 |
| 8 | 132 | 6970628553840 | 2520473760000 | 236346826 | 80196348 |

## 3. Channels and subalgebras

*Proof of Lemma 1.* (a) Let $\Phi(X)=\sum_iK_i^\dagger XK_i$ be an idempotent channel. Then $\sum_iK_i^\dagger K_i=I$. Suppose $\Phi(X)=X$. Then $\Phi(X^\dagger)=X^\dagger$, and expanding the products gives

$$
\sum_i(XK_i-K_iX)^\dagger(XK_i-K_iX)=\Phi(X^\dagger X)-\Phi(X^\dagger)X-X^\dagger\Phi(X)+X^\dagger X=\Phi(X^\dagger X)-X^\dagger X .
$$

The right side has trace $0$ because $\Phi$ preserves the trace. The left side is a sum of positive semidefinite matrices, so every summand vanishes and $XK_i=K_iX$ for all $i$. The same argument for $X^\dagger$ shows that $X$ also commutes with all $K_i^\dagger$. Conversely, if $X$ commutes with all $K_i$, then $\Phi(X)=\sum K_i^\dagger K_iX=X$. So the set of fixed points of $\Phi$ is $A=\lbrace K_i,K_i^\dagger\rbrace'$, which is a subalgebra. As $\Phi$ is idempotent, this set is $\Phi(M_d)$.

For $Y\in A$ and any $X$ we have $\Phi(Y^\dagger X)=\sum K_i^\dagger Y^\dagger XK_i=Y^\dagger\Phi(X)$. Hence $\langle Y,X-\Phi(X)\rangle=\mathrm{tr}(Y^\dagger X)-\mathrm{tr}\thinspace\Phi(Y^\dagger X)=0$. So $\Phi(X)\in A$ and $X-\Phi(X)$ is orthogonal to $A$. This means $\Phi=E_A$, and $\Phi$ is determined by its range.

Now let $A$ be a subalgebra and let $\Phi_A$ be the map on the right of (1). It is completely positive. Since $\sum_{s,t}F^{(i)}_{st}F^{(i)\dagger}_{st}=\sum_{s,t}F^{(i)\dagger}_{st}F^{(i)}_{st}=b_iz_i$, it is unital and trace preserving. Write $z_iXz_i=\sum_{u,v}x_{uv}\otimes e_{uv}$. Then the $i$-th term of (1) is $b_i^{-1}\bigl(\sum_tx_{tt}\bigr)\otimes I_{b_i}$, which lies in $A$. If $X=\bigoplus x_i\otimes I_{b_i}$ is in $A$, this term is $x_i\otimes I_{b_i}$. So $\Phi_A$ maps into $A$ and fixes $A$. It is an idempotent channel with range $A$, and $\Phi_A=E_A$ by the first part.

(b) $E_A$ and $E_B$ are self-adjoint for the inner product. So $E_BE_A=E_B$ is equivalent to $E_AE_B=E_B$, and this says $B\subseteq A$.

(c) The rank of $E_A$ is $\dim A=\sum a_i^2$. For a matrix $F$ let $v(F)=\sum_je_j\otimes Fe_j\in\mathbb C^d\otimes\mathbb C^d$, where $e_j$ are the standard basis vectors. Then $\langle v(F),v(G)\rangle=\mathrm{tr}(F^\dagger G)$, and the Choi matrix of $X\mapsto FXF^\dagger$ is $v(F)v(F)^\dagger$. So by (1) the Choi matrix of $E_A$ is $\sum_i\frac1{b_i}\sum_{s,t}v(F^{(i)}_{st})v(F^{(i)}_{st})^\dagger$. The matrices $F^{(i)}_{st}$ are pairwise orthogonal, and $\mathrm{tr}\bigl(F^{(i)\dagger}_{st}F^{(i)}_{st}\bigr)=a_i$. This gives the eigenvalues, and their number is $\sum b_i^2$. ∎

## 4. Inclusion matrices and the length of an interval

For $A\supseteq C\supseteq B$, restricting modules in two stages gives $\Lambda(A{:}B)=\Lambda(A{:}C)\Lambda(C{:}B)$.

**Lemma 2.** $e(A{:}B)=0$ exactly when $A=B$.

*Proof.* If $e=0$, then all row and column sums are $1$, so $\Lambda$ is a permutation matrix. By (2), $\dim B=\sum c_j^2=\sum a_i^2=\dim A$, so $B=A$. The converse is clear. ∎

**Lemma 3.** Let $A\supseteq C\supseteq B$, let $s_j$ be the column sums of $\Lambda(A{:}C)$ and $t_j$ the row sums of $\Lambda(C{:}B)$, where $j$ runs over the blocks of $C$. Then

$$
e(A{:}B)=e(A{:}C)+e(C{:}B)+2\sum_j(s_j-1)(t_j-1).
$$

*Proof.* The entry sums of $\Lambda(A{:}C)\Lambda(C{:}B)$, $\Lambda(A{:}C)$ and $\Lambda(C{:}B)$ are $\sum s_jt_j$, $\sum s_j$ and $\sum t_j$. So $e(A{:}B)-e(A{:}C)-e(C{:}B)=2\sum s_jt_j-2\sum s_j-2\sum t_j+2k(C)$. ∎

**Lemma 4.** Let $B\subseteq A$. Then $e(A{:}B)=1$ exactly when $B$ is a split or a merge of $A$.

*Proof.* Let $e(A{:}B)=1$. By (3) exactly one of the numbers $r_i-1$, $s_j-1$ is $1$ and all others are $0$. An entry $\Lambda_{ij}\ge2$ would make both $r_i$ and $s_j$ at least 2. So all entries are $0$ or $1$.

*Unchanged blocks.* Suppose row $i$ has its only $1$ in column $j$ and column $j$ has its only $1$ in row $i$. Then $z_iH$ contains no simple $B$-module other than $W_j$, and $W_j$ occurs nowhere else in $H$. So $z_i$ is the central projection of $B$ that belongs to $W_j$, and $z_i\in B$. The algebras $Bz_i\subseteq Az_i$ have the same dimension $c_j^2=a_i^2$, so they are equal.

*Case $r_i=2$.* All other sums are $1$, so all blocks of $A$ except the $i$-th are unchanged, and $z_i\in B$ as the difference of $I$ and the other central projections. As a $B$-module, $V_i=V'\oplus V''$ with two inequivalent simple summands, which are therefore orthogonal. So $Bz_i\subseteq(B(V')\oplus B(V''))\otimes I_{b_i}$, and both sides have the dimension $(\dim V')^2+(\dim V'')^2$. Hence $B$ is a split of $A$.

*Case $s_j=2$.* All row sums are $1$, and column $j$ has its two $1$s in rows $i\ne i'$. All other blocks are unchanged and $z_i+z_{i'}\in B$. The $B$-modules $V_i$ and $V_{i'}$ are both equivalent to $W_j$. Equivalent representations of a subalgebra on Hilbert spaces are unitarily equivalent, so there is a unitary $B$-isomorphism $u\colon V_i\to V_{i'}$. Then $B(z_i+z_{i'})\subseteq\lbrace(x\otimes I)\oplus(uxu^\dagger\otimes I)\rbrace$, and both sides have the dimension $c_j^2=a_i^2$. Hence $B$ is a merge of $A$.

Conversely, let $B$ be a split of $A$. As $V'$ and $V''$ are inequivalent $B$-modules, every column of $\Lambda(A{:}B)$ has a single $1$, and so has every row except one, which has two. For a merge rows and columns exchange their roles. In both cases $e=1$. ∎

**Lemma 5.** For $B\subseteq A$ there is a chain from $A$ to $B$ that consists of $\sum_i(r_i-1)$ splits followed by $\sum_j(s_j-1)$ merges, together $e(A{:}B)$ steps.

*Proof.* Decompose every $V_i$ orthogonally into simple $B$-modules, $V_i=\bigoplus_j\bigoplus_{\sigma\le\Lambda_{ij}}V_{ij\sigma}$ with $V_{ij\sigma}$ equivalent to $W_j$. Let $C=\bigoplus_i\bigoplus_{j,\sigma}B(V_{ij\sigma})\otimes I_{b_i}$. Then $B\subseteq C\subseteq A$. Cutting off one summand at a time leads from $A$ to $C$ by $r_i-1$ splits in each block $i$. For fixed $j$ there are $s_j$ spaces $V_{ij\sigma}$. Choose unitary $B$-isomorphisms from one of them to the others. The elements of $C$ whose components on these $s_j$ spaces correspond under the isomorphisms, for every $j$, form an algebra of dimension $\sum c_j^2=\dim B$ that contains $B$. So it is $B$. Requiring the correspondences one after the other is a sequence of $s_j-1$ merges for every $j$. ∎

*Proof of Theorem 1.* Let $A=A_0\supsetneq\dots\supsetneq A_L=B$. Lemma 3, applied repeatedly, gives

$$
e(A{:}B)=\sum_{t=1}^Le(A_{t-1}{:}A_t)+2\sum_{t=1}^{L-1}\delta_t \tag{4}
$$

with integers $\delta_t\ge0$. By Lemma 2 every term $e(A_{t-1}{:}A_t)$ is at least $1$, so $L\le e(A{:}B)$. Lemma 5 gives a chain of this length. This proves (a). By (a) the longest chain through $C$ has $e(A{:}C)+e(C{:}B)$ steps, and Lemma 3 gives (b). For (c) let $A\ne B$. If $e(A{:}B)\ge2$, the chain of Lemma 5 contains an algebra strictly between $A$ and $B$. If $e(A{:}B)=1$, there is none by (a). The rest of (c) is Lemma 4. In an unrefinable chain all terms $e(A_{t-1}{:}A_t)$ are $1$ by (c), so (4) reads $e(A{:}B)=L+2\sum\delta_t$, which is (d). ∎

*Proof of Corollary 1.* $M_d$ has the single block $(d,1)$ and $\mathbb CI$ the single block $(1,d)$. So $\Lambda(M_d{:}\mathbb CI)=(d)$ and $e(M_d{:}\mathbb CI)=2d-2$. For $A$ of type $\lbrace(a_i,b_i)\rbrace$ the matrix $\Lambda(M_d{:}A)$ is the row $(b_1,\dots,b_k)$ and $\Lambda(A{:}\mathbb CI)$ is the column with entries $a_1,\dots,a_k$. So $s_i=b_i$ and $t_i=a_i$, and Theorem 1 gives (a), (b) and (c). For $d\le3$ the condition $a_ib_i\le3$ forces $a_i=1$ or $b_i=1$, and for $d=4$ the only other block is $(2,2)$, with the correction $2\cdot1\cdot1=2$. ∎

**Lemma 6.** Let $B\subseteq A$. Then $A'\subseteq B'$, and with blocks in corresponding order $\Lambda(B'{:}A')$ is the transpose of $\Lambda(A{:}B)$. In particular $e(B'{:}A')=e(A{:}B)$.

*Proof.* The simple modules of $B'$ are the spaces $\mathbb C^{n_j}$ in $H=\bigoplus_jW_j\otimes\mathbb C^{n_j}$, that is, the spaces $\mathrm{Hom}_B(W_j,H)$ on which $B'$ acts by composition. From $H=\bigoplus_iV_i\otimes\mathbb C^{b_i}$ we get $\mathrm{Hom}_B(W_j,H)=\bigoplus_i\mathrm{Hom}_B(W_j,V_i)\otimes\mathbb C^{b_i}$, where $A'$ acts on the second factors. The dimension of $\mathrm{Hom}_B(W_j,V_i)$ is $\Lambda_{ij}$. So the simple $A'$-module $\mathbb C^{b_i}$ occurs $\Lambda_{ij}$ times in the simple $B'$-module $\mathbb C^{n_j}$. ∎

## 5. The potential

*Proof of Theorem 2.* (a) By (2), $\sum_ia_i=\sum_js_jc_j$ and $\sum_jn_j=\sum_ir_ib_i$. Subtracting $\sum c_j$ from the first and $\sum b_i$ from the second and adding gives the identity. The inequality holds because all $b_i$ and $c_j$ are at least $1$. If $B\ne A$, then $e(A{:}B)\ge1$ by Lemma 2.

(b) If $p(A)-p(B)=1$, then $B\ne A$ and $1\le e(A{:}B)\le1$, so $B$ is a split or a merge by Lemma 4. For a split of the block $(a_i,b_i)$ the sum in (a) is $b_i$, and for a merge of two blocks of size $a$ it is $a$. It equals $1$ exactly for simple moves.

(c) Along a ladder $p$ falls from $d-1$ to $1-d$, together by $2d-2$, and in every step by at least $1$. If the ladder has $2d-2$ steps, every step lowers $p$ by exactly $1$ and is a simple move by (b). Conversely, after $2d-2$ simple moves from $M_d$ we arrive at an algebra $A$ with $p(A)=1-d=p(\mathbb CI)$. Since $\mathbb CI\subseteq A$, part (a) gives $A=\mathbb CI$. A split raises the number of blocks by one and a merge lowers it by one. This number is $1$ at both ends, so there are as many splits as merges. ∎

By Corollary 1(b) every rung of a ladder of length $2d-2$ has only blocks with $a_i=1$ or $b_i=1$. This also follows directly, since it holds for $M_d$ and simple moves preserve it.

## 6. The frame of a longest ladder

*Proof of Theorem 3.* (a) Every block of $A_t$ is either $B(V)$ for a subspace $V$ of $H$ with $\dim V\ge2$, or $\mathbb CI_V$ for a subspace $V\ne0$. Call $V$ a *full* subspace of $A_t$ in the first case and a *scalar* subspace in the second. $H$ is the orthogonal sum of all these subspaces. A simple split replaces a full subspace $V$ by $V'$ and $V''$ with $V=V'\oplus V''$, each of them full if its dimension is at least $2$ and scalar if it is a line. A simple merge replaces two scalar subspaces by their sum. Consider the lines that are created by splits up to step $t$. We claim:

> $H$ is the orthogonal sum of the full subspaces of $A_t$ and of the lines created up to step $t$, and every scalar subspace of $A_t$ is a sum of lines created up to step $t$.

For $t=0$ this holds because $H$ is full. A split replaces $V$ by $V'\oplus V''$, whose one-dimensional members are new lines and new scalar subspaces. A merge changes neither the full subspaces nor the lines. So the claim holds for all $t$.

At the end there is no full subspace, so all lines created along the ladder form a frame $F$. A line created after step $t$ comes from dividing a full subspace of $A_t$, so it lies in that subspace. Together with the claim this shows that every full subspace of $A_t$ is the sum of the lines created later inside it. So every $A_t$ is given by a marked partition of $F$.

The centre of $A_t$ is spanned by the projections onto its full and scalar subspaces and is contained in $D_F$. When the line $\ell$ is created, it is a scalar subspace of that rung, so the projection onto $\ell$ lies in the centre of that rung. So the centres generate $D_F$. If all rungs are given by marked partitions of a frame $F_1$, then $D_{F_1}$ contains the centres, hence $D_F\subseteq D_{F_1}$. Both are maximal abelian, so they are equal and $F_1=F$.

(b) By (a) the ladder determines $F$, and a rung together with $F$ determines its marked partition. The simple moves on algebras of this form are the simple moves on marked partitions. Conversely, a coordinate ladder on a frame gives a sequence of $2d-2$ simple moves from $M_d$, which is a ladder by Theorem 2(c). Its rungs are given by marked partitions of that frame, so by (a) this is the frame of the ladder.

(c) A unitary matrix $g$ carries the ladder with frame $F$ and coordinate ladder $\lambda$ to the ladder with frame $gF$ and coordinate ladder $g\lambda$. Every bijection between two frames is induced by a unitary matrix.

(d) Deleting the entries of $X\in A_t$ that are off-diagonal with respect to $F$ gives an element of $A_t$, by the form of $A_t$. So $\mathcal P_F\Phi_t=\Phi_t\mathcal P_F\Phi_t$. The right side is self-adjoint for the inner product. So the left side is self-adjoint, and its adjoint is $\Phi_t\mathcal P_F$. ∎

## 7. Words and complete pinchings

*Proof of Theorem 4.* The number of blocks of $A_t$ is $1+h_t$.

(a) *Necessity.* Since $1+h_t\ge1$, we have $h_t\ge0$. If $h_t=0$, then $A_t$ has a single block $(a,b)$ with $ab=d$, and $a=1$ or $b=1$. So $A_t$ is $\mathbb CI$ or $M_d$, and $t$ is $2d-2$ or $0$.

*Sufficiency.* Let the word satisfy the condition. Its last letter is $M$. Work with marked partitions of $\lbrace1,\dots,d\rbrace$. After $\sigma$ letters $S$ and $\rho$ letters $M$ let the state be the following. If $\sigma<d-1$, there is the full part $\lbrace\sigma+1,\dots,d\rbrace$, and $\lbrace1,\dots,\sigma\rbrace$ is divided into $\sigma-\rho$ scalar parts. If $\sigma=d-1$, then $\lbrace1,\dots,d\rbrace$ is divided into $d-\rho$ scalar parts. This holds at the start.

- A letter $S$ occurs only if $\sigma<d-1$ before it. Split $\lbrace\sigma+1\rbrace$ off the full part. If $\sigma=d-2$, both parts are single points, and the number of scalar parts becomes $d-2-\rho+2=d-\rho$.
- A letter $M$ with $\sigma<d-1$ is not the last letter of the word. So $h\ge1$ after it and $\sigma-\rho=h\ge2$ before it, and there are two scalar parts to merge.
- Before a letter $M$ with $\sigma=d-1$ we have $h\ge1$, so there are $d-\rho=h+1\ge2$ scalar parts.

So the whole word can be carried out, and the result is a ladder by Theorem 2(c).

*Number.* Deleting the first letter $S$ and the last letter $M$ is a bijection onto the words with $d-2$ letters of each kind in which no prefix has more $M$ than $S$. Their number is the Catalan number $C_{d-2}$.

(b) If all $b_i=1$, then (1) reads $E_A(X)=\sum z_iXz_i$, a pinching. The range of a pinching is $\bigoplus B(Q_iH)$, because projections with sum $I$ are pairwise orthogonal, and it contains a maximal abelian subalgebra. If $A$ contains a maximal abelian subalgebra $D$, then $A'\subseteq D'=D$ is abelian, so all $b_i=1$. So the first two properties of $A_t$ are both equivalent to $b_i=1$ for all $i$. This holds before the first merge. A simple merge produces a block with $a=1$ and $b\ge2$. Later simple splits do not act on it, and later merges only increase $b$. So after the first merge there is always a block with $b\ge2$.

$A_t$ is abelian exactly when all $a_i=1$. Then no later algebra can be split. If some $a_i\ge2$, this block has to disappear before the end. Simple merges act only on blocks with $a=1$, so there is a later split.

(c) $A_t$ is maximal abelian exactly when it is abelian and contains a maximal abelian subalgebra. By (b) this means that the first $t$ letters are $S$ and all others are $M$. As there are $d-1$ letters of each kind, $t=d-1$. In this case $A_{d-1}$ is given by a marked partition of $F$. It is abelian, so all parts are scalar and $A_{d-1}\subseteq D_F$. It is maximal abelian, so $A_{d-1}=D_F$.

(d) $M_d$ has a single block, so the first step is a split of $M_d$, and by (b) $\Phi_1$ is a pinching with two projections. Since $C_0=C_1=1$, the only word for $d=2$ and $d=3$ is $S^{d-1}M^{d-1}$. For $d\ge4$ the word $SSMS^{d-3}M^{d-2}$ satisfies the condition of (a) and is different from $S^{d-1}M^{d-1}$.

(e) $B\subsetneq A$ is equivalent to $A'\subsetneq B'$, $M_d'=\mathbb CI$ and $A''=A$. So the new sequence is again a ladder of length $2d-2$. Since $k(A')=k(A)$, a step that raises the number of blocks becomes a step that lowers it. So splits turn into merges and conversely. The type of $A'$ is $\lbrace(b_i,a_i)\rbrace$, so Lemma 1(c) gives the statement about ranks. ∎

*Proof of Corollary 2.* A merge replaces two blocks of dimension $1$ by one. A split changes the dimension by $a^2-a'^2-a''^2=2a'a''$. The rank falls from $d^2$ to $1$, and $d^2-1-(d-1)=d(d-1)$. The first step leads to $M_a\oplus M_{d-a}$, and by Corollary 1(b) every $a$ with $1\le a\le d-1$ occurs. ∎

**Example $d=4$.** The two words are $SSSMMM$ and $SSMSMM$. By (c) the ladders with the first word are those with a maximal abelian rung. In a ladder with the second word the first two splits lead to $M_2\oplus\mathbb C\oplus\mathbb C$ in either order, and the merge that follows leads to $M_2\oplus\mathbb CI_2$. So every ladder of length 6 without a maximal abelian rung passes through this type.

## 8. Unrefinable ladders and addition chains

By Theorem 1(c) the steps of an unrefinable ladder are splits and merges, not necessarily simple, and every sequence of splits and merges from $M_d$ to $\mathbb CI$ is an unrefinable ladder. The number of blocks is $1$ at both ends, so there are as many splits as merges. A ladder with $m$ splits has length $2m$.

*Proof of Theorem 5(a), bounds.* The upper bound $m\le d-1$ is Corollary 1(a). For the lower bound follow the multiplicities of the blocks. At the start the only one is $1$. A split gives the old multiplicity to both new blocks. The $u$-th merge produces a block whose multiplicity $x_u$ is the sum of two multiplicities that are present at that time, and each of these is $1$ or some $x_v$ with $v<u$. The last algebra has the multiplicity $d\ge2$, so $d=x_u$ for some $u\le m$, and $1,x_1,\dots,x_u$ is an addition chain for $d$. So $\ell(d)\le m$.

*Proof of Theorem 5(a), a ladder with $m=\ell(d)$.* Take an addition chain for $d$ of the smallest length $\ell$. It has no repeated terms. It has no term larger than $d$, because such terms, and all sums formed with them, are larger than $d$ and could be deleted. Summands are smaller than their sum, so the chain stays an addition chain when it is sorted. So let $1=x_0<x_1<\dots<x_\ell=d$ with $x_u=x_{v(u)}+x_{w(u)}$ and $v(u),w(u)<u$.

Consider algebras whose blocks have pairwise different sizes, all of them in $\lbrace x_0,\dots,x_\ell\rbrace$. $M_d$ is one. Given such an algebra with largest block size $x_u$, $u\ge1$, split that block into blocks of sizes $x_{v(u)}$ and $x_{w(u)}$. Then merge blocks of equal size as long as there are any. The result is again such an algebra, and its largest block size is smaller than $x_u$. So after at most $\ell$ splits the only block size is $x_0=1$, there is a single block, and the algebra is $\mathbb CI$. This gives an unrefinable ladder $R$ with at most $\ell$ splits, hence with exactly $\ell$ splits by the lower bound.

*Proof of Theorem 5(a), all values between.* Let $\ell(d)\le m\le d-1$. For the rungs $A_t$ of $R$ let $\sigma_t$ be the number of splits among the first $t$ steps and

$$
g_t=\sigma_t+\sum_{\text{blocks of }A_t}(a_i-1).
$$

At the start $g_0=d-1$ and at the end $g_{2\ell}=\ell$. A split does not change $g$, since $\sigma$ grows by 1 and $a-1$ is replaced by $(a'-1)+(a''-1)=a-2$. A merge of two blocks of size $a$ lowers $g$ by $a-1$. Let $t$ be the largest index with $g_t\ge m$.

If $g_t=m$, follow $R$ up to $A_t$, split all blocks down to size $1$, and merge everything. This takes $\sigma_t+\sum(a_i-1)=m$ splits.

If $g_t>m$, then $t<2\ell$ and $g_{t+1}<m<g_t$. So the step from $A_t$ to $A_{t+1}$ merges two blocks $P$ and $Q$ of some size $a$, and $g_{t+1}=g_t-(a-1)$. Let $r=1+g_t-m$. Then $2\le r\le a-1$. Follow $R$ up to $A_t$. Split $a-r$ blocks of size $1$ off $P$ and $a-r$ blocks of size $1$ off $Q$. Merge the two remaining blocks of size $r$. Then split all blocks down to size $1$ and merge everything. The number of splits is

$$
\sigma_t+\sum_{i\ne P,Q}(a_i-1)+2(a-r)+(r-1)=g_t-2(a-1)+2a-r-1=g_t+1-r=m .
$$

*Proof of Theorem 5(b).* A split of a block of size $a$ lowers the rank by $2a'a''\le\frac{a^2}2$. This is at most half of the rank $\sum a_i^2$, with equality exactly when $a'=a''$ and there is no other block. A merge of two blocks of size $a$ lowers the rank by $a^2$, and the rank is at least $2a^2$, with equality exactly when there is no other block. The rank goes from $d^2$ to $1$, so $2^L\ge d^2$ for a ladder of length $L$.

Let $L=2\log_2d$. Then every step halves the rank. The first step is a split of $M_d$ into two equal halves. Now there are two blocks, so the next step is not a split and merges the two. Now there is a single block $(\frac d2,2)$, and the argument repeats until the size is $1$. So $d=2^q$ and the types are as stated. Conversely, the stated ladder has $2q$ steps.

*Uniqueness.* Let two such ladders agree up to the rung $A_t$ and have the next rungs $C$ and $\tilde C$. If $A_t$ has the single block $B(V)\otimes I$, then $C$ and $\tilde C$ are given by decompositions $V=V'\oplus V''$ and $V=\tilde V'\oplus\tilde V''$ into halves. They are conjugate by $g\otimes I$ for a unitary map $g$ of $V$. If $A_t$ has two blocks, on $V_1\otimes\mathbb C^b$ and $V_2\otimes\mathbb C^b$, then $C$ and $\tilde C$ are given by unitary maps $u,\tilde u\colon V_1\to V_2$. They are conjugate by $I\oplus(\tilde uu^\dagger\otimes I)$. In both cases the conjugating unitary matrix lies in $A_t$ and therefore in all earlier rungs, so conjugation by it maps each of them to itself. By induction the two ladders are conjugate.

*Ranks.* The single block $(2^{q-i},2^i)$ has the product of ranks $4^{q-i}\cdot4^i=4^q$, and the two blocks $(2^{q-i-1},2^i)$ have $2\cdot4^{q-i-1}\cdot2\cdot4^i=4^q$. ∎

*Remark.* Doubling and adding 1 along the binary digits of $d$ gives an addition chain of at most $2\log_2d$ terms after the first. So the shortest unrefinable ladder has between $2\log_2d$ and $4\log_2d$ steps. A. Brauer proved in 1939 that $\ell(d)/\log_2d$ tends to $1$. So its length is $(2+o(1))\log_2d$, while the longest ladder has $2d-2$ steps.

## 9. Counting

*Proof of Proposition 6.* (a) The number of continuations depends only on the sizes of the full parts and on the number of scalar parts. Indeed, the sizes of scalar parts play no role in the moves, and a bijection of the lines carries continuations to continuations. The next move is one of $\binom{c}{2}$ merges, or it divides a full part of size $m$ into an unordered pair of nonempty parts. There are $\binom{m}{x}$ ordered pairs whose first part has $x$ elements, which explains the factor $\frac12$.

(b) By Theorem 4(c) these ladders consist of $d-1$ splits from the full part $F$ to the partition into points and of $d-1$ merges back to one part. The merges can be chosen in $\binom{d}{2}\binom{d-1}{2}\cdots\binom{2}{2}=\frac{d!(d-1)!}{2^{d-1}}$ ways. The sequences of splits are the same sequences read backwards.

(c) Let the permutation $g$ fix a coordinate ladder, that is, map every rung to itself. We show by induction that $g$ maps every full part of every rung to itself. This holds for the first rung. Merges do not change the full parts. Let a step divide the full part $S$ into $S'$ and $S''$. Since $gS=S$ and $g$ permutes the parts of the new rung, $g$ either preserves $S'$ and $S''$ or exchanges them. Suppose it exchanges them and they have at least two elements. Both are full. Consider the first later step that divides one of them, say $S'$. In the rung after this step $S''$ is still a full part and $S'$ is not. But $g$ maps this rung to itself, so $g^{-1}S''=S'$ is a full part, a contradiction. So $g$ preserves $S'$ and $S''$, or it exchanges two points that arise in the same split. Every point arises in some split. So $g$ is a product of disjoint transpositions.

By Theorem 3(c) the number of classes is the number of orbits of $S_d$ on coordinate ladders. By the Burnside lemma it is $\frac1{d!}$ times the sum over all $g$ of the number of ladders fixed by $g$. Only products of $u$ disjoint transpositions contribute, there are $\frac{d!}{2^uu!(d-2u)!}$ of them for each $u$, and conjugate permutations fix equally many ladders. ∎

This note gives no closed formula for $N(d)$ or for the number of classes.

## 10. Literature and what is new

- The correspondence of Lemma 1 between idempotent channels and subalgebras is standard. The book quotes it from M. M. Wolf, *Quantum Channels & Operations: Guided Tour*, lecture notes, 2012, Theorem 6.12 and Proposition 1.5. The proof in section 3 is included to make the note complete.
- Inclusion matrices were introduced by O. Bratteli, *Inductive limits of finite dimensional C\*-algebras*, Transactions of the American Mathematical Society 171 (1972), 195–234, [doi:10.1090/S0002-9947-1972-0312282-2](https://doi.org/10.1090/S0002-9947-1972-0312282-2). See also F. M. Goodman, P. de la Harpe and V. F. R. Jones, *Coxeter Graphs and Towers of Algebras*, Springer 1989, [doi:10.1007/978-1-4613-9641-3](https://doi.org/10.1007/978-1-4613-9641-3).
- S. Jaques and M. Rahaman, *Spectral properties of tensor products of channels*, Journal of Mathematical Analysis and Applications 465 (2018), 1134–1158, [doi:10.1016/j.jmaa.2018.05.052](https://doi.org/10.1016/j.jmaa.2018.05.052), [arXiv:1710.00427](https://arxiv.org/abs/1710.00427). The numbers here refer to version 3 on arXiv. Their Theorem 3.3 classifies the maximal proper subalgebras of a subalgebra. This is the last equivalence of Theorem 1(c). Their Lemma 3.5 bounds the number of algebras in a chain from $A$ to $\mathbb CI$ by $\sum(2a_i-1)$, which gives the bound $2d-2$ and the upper bound in Corollary 1(c). So these statements are not new. Their Figure 1 shows the subalgebras of $M_4$ up to conjugation, with ten types. There are eleven, and $M_2\oplus\mathbb CI_2$ is missing. By the example in section 7 every ladder of length 6 in $M_4$ without a maximal abelian rung contains this type. So in the figure as printed every longest chain passes through the diagonal algebra. The journal version was not compared.
- The two upper bounds also follow from T. C. Burness, M. W. Liebeck and A. Shalev, *The length and depth of compact Lie groups*, Mathematische Zeitschrift 294 (2020), 1457–1476, [doi:10.1007/s00209-019-02324-7](https://doi.org/10.1007/s00209-019-02324-7), [arXiv:1805.09893](https://arxiv.org/abs/1805.09893). Let $U(A)$ be the group of unitary matrices in $A$. It is connected and spans $A$, so $A\mapsto U(A)/U(1)$ turns strict chains of subalgebras into strict chains of closed connected subgroups. The group $U(A)/U(1)$ has a centre of dimension $k-1$ and the simple factors $SU(a_i)$ with $a_i\ge2$. By Theorems 1 and 2 of that paper, with the length $2n-2$ of $SU_n$, its longest chain has $k-1+\sum(2a_i-2)=2\sum a_i-k-1$ steps. The formula $e(A{:}B)$ for a general lower end is not a difference of such lengths. For $A=M_4$ and $B=M_2\otimes I_2$ we have $e(A{:}B)=2$, while the difference is $6-2=4$.
- D. Sercombe and A. Shalev, *The length and depth of associative algebras*, Pacific Journal of Mathematics 311 (2021), 197–220, [doi:10.2140/pjm.2021.311.197](https://doi.org/10.2140/pjm.2021.311.197), [arXiv:2004.06920](https://arxiv.org/abs/2004.06920), study the longest and shortest unrefinable chains of all subalgebras, which need not contain $I$ or be closed under $\dagger$ and end at $0$. By their Theorem 1.6 the shortest such chain for $n\times n$ matrices over an algebraically closed field has between $3\log_2n+1$ and $6\log_2n+1$ steps. Theorem 5 is a counterpart for the subalgebras of this note, with an exact value.
- Addition chains are treated in D. E. Knuth, *The Art of Computer Programming*, volume 2, Section 4.6.3. The numbers $\ell(d)$ are sequence [A003313](https://oeis.org/A003313). The asymptotic statement in section 8 is from A. Brauer, *On addition chains*, Bulletin of the American Mathematical Society 45 (1939), 736–739, [doi:10.1090/S0002-9904-1939-07068-7](https://doi.org/10.1090/S0002-9904-1939-07068-7).
- That $\frac{d!(d-1)!}{2^{d-1}}$ counts the maximal chains of the partition lattice is classical, and so is the count of the words in Theorem 4(a) by Catalan numbers.
- The book derives a ladder with $2d-2$ steps and the inequality for the product of the two ranks. For $d\ge2$ it also quotes that an idempotent channel other than the identity has rank at most $(d-1)^2+1$, from Theorem 2 of D. Amato and P. Facchi, *Number of steady states of quantum evolutions*, Scientific Reports 14 (2024), 14366, [doi:10.1038/s41598-024-64040-5](https://doi.org/10.1038/s41598-024-64040-5). For the channels of this note the bound also follows from Corollary 2, where $a=1$ gives the largest value, since every proper subalgebra of $M_d$ lies in a maximal one and these are the $M_a\oplus M_{d-a}$.

New relative to these sources are the following: the exact length of every interval with the correction term in Theorem 1(b), hence the exact length of the longest ladder through a given algebra; the description of the longest ladders by the potential $p$; the frame of a longest ladder; the criterion for a complete pinching; and the determination of all lengths of unrefinable ladders by addition chains. The proofs are elementary. A short search found no source for these statements. No claim of priority is made.

*What is checked in Lean.* The Lean kernel has checked three statements about the channels of section 1. A pinching is idempotent, [`finite_record_pinching_idempotent`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/Observer/Conditioning/FiniteRecordPinchingIdempotence.lean#L30). It is an orthogonal projection whose range is the set of block-diagonal matrices, [`unread_state_orthogonal_projection`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/Observer/Conditioning/UnreadStateOrthogonalProjection.lean#L148). The channel $\mathcal W_8$ has Choi rank 64, [`walsh_eight_channel_and_choi`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/Quantum/Measurement/Dephasing/UnreadProjectiveComposition.lean#L646). Theorems 1 to 5 and Proposition 6 are written proofs and have not been checked by a proof assistant.

## 11. Finite checks

The program [ladders-of-idempotent-channels.py](ladders-of-idempotent-channels.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/ladders-of-idempotent-channels.py
```

It prints one line per check and ends with `40 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 15 seconds of processor time. All computations are exact. Matrices have entries in $\mathbb Q(\mathrm i)$. Random samples use a fixed seed. A *coordinate algebra* in the table is an algebra spanned by matrices with entries $0$ and $1$ whose blocks are given by disjoint tables of coordinates. For $d=2,3,4,5$ there are 3, 9, 41 and 183 of them.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | one algebra of each of the 20 types with $d\le4$, moved by a random unitary matrix: formula (1), the properties of $E_A$, the Liouville rank and all eigenvalues of the Choi matrix |
| Theorem 1, Lemmas 3, 4 and 6 | all 5306 strict inclusions and all 46060 chains $A\supsetneq C\supsetneq B$ of coordinate algebras for $2\le d\le5$. Inclusions are found by testing $E_BE_A=E_B$, inclusion matrices are computed from traces, and longest chains are found by search |
| Corollary 1 | all types with $d\le8$, with the steps of Theorem 1(c) |
| Theorem 2(a), (b) | all 5997 triples of two types and an inclusion matrix for $d\le6$ |
| Theorem 2(c), Theorem 4(a) | all sequences of $2d-2$ simple moves on types for $2\le d\le9$ |
| Theorem 3, Theorem 4(b), (c) | 54 random ladders of length $2d-2$ for $d=4,5$, built from random subspaces: the frame is computed from the centres alone and compared with every rung |
| Theorem 4, Corollary 2 | each of the 46018 coordinate ladders for $2\le d\le5$ |
| Theorem 5(a) | all unrefinable ladders on types for $2\le d\le16$; the construction of the proof for all admissible $m$ with $2\le d\le40$ |
| Theorem 5(b) | all splits and merges of types for $d\le16$; the number of shortest sequences of types |
| Proposition 6 | the table; the recursion against a walk through all marked partitions for $2\le d\le8$; the numbers of classes from the Burnside lemma over all of $S_d$ |
| Sections 1, 2, 7 and 10 | the ladder for $d=4$, the 14 steps of the book for $d=8$ with $\mathcal P_{\mathrm{GR}}$ at step 7 and $\mathcal W_8$ at step 14, the shortest ladder for $d=8$, the eleven types for $d=4$ |

The checks on coordinate algebras include every inclusion matrix with $\lvert\Lambda\rvert\le5$, because $a_i=r_i$, $b_i=1$, $c_j=1$, $n_j=s_j$ is a solution of (2) with $d=\lvert\Lambda\rvert$. The checks on types use the splits and merges of Theorem 1(c) and rely on its proof. The program does not test that every subalgebra has the form of the structure theorem, it does not test uniqueness up to conjugation in Theorem 5(b) beyond the types, and it does not test the literature statements. The table in Proposition 6 rests on computation. The theorems for all $d$ rest on the proofs above.
