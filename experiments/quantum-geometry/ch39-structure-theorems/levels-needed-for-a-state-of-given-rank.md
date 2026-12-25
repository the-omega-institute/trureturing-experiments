# How many levels a state of given rank needs

Two yes/no measurements are made one after the other on a quantum system, and only the probability of equal answers is recorded. Section 39.2 of the book prescribes these probabilities for thirty pairs among fifteen settings, namely five independent directions and their ten pairwise sums. It finds that a fixed pure state in three levels reproduces the table and that a state of full rank needs a number of levels divisible by four. This note settles every rank in between. A state of rank $k$ that reproduces the table exists in $d$ levels exactly when $d\ge k+(0,2,2,1)[k\bmod4]$, where the bracket selects the entry of the tuple at position $k\bmod4$, counted from $0$. The least numbers of levels for $k=1,2,3,\dots$ are $3,4,4,4,7,8,8,8,11,12,12,12,\dots$ The spectrum of the state does not matter, and the individual pair products enter only through the number $g$ of independent directions. The note gives the complete answer for $g\le7$. For $g\ge8$ it is partly open: the cases of least excess, the ranks one and two and general lower bounds are proved, and for $g=8,9$ the table in Section 9 shows what is missing.

## 1. The question

[Section 39.2](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s25-axiom-omega-five-tier-deduction-cascade.md) of *Geometric Intuition for Quantum Computing* contains a remark titled "Fifteen comparison settings for compositions of three-dimensional fields". It starts from five linearly independent unit vectors $u_1,\dots,u_5$ with inner products $H_{ij}$ and adds the ten normalised sums $u_{ij}=(u_i+u_j)/\sqrt{2+2H_{ij}}$. A detector is asked for the probability $\frac12(1+\langle x,y\rangle)$ of equal answers on the thirty pairs $(u_i,u_j)$, $(u_i,u_{ij})$, $(u_j,u_{ij})$. No classical mixture of assignments by unit vectors in $\mathbb R^4$ gives the orthonormal table.

Quantum measurements do. The remark realises the table on two qubits with the matrices

$$
\Gamma=(X\otimes I,\ Y\otimes I,\ Z\otimes X,\ Z\otimes Y,\ Z\otimes Z) \tag{1}
$$

and the state $I_4/4$. It then notes that the required dimension depends on the initial state. A state of full rank forces the dimension to be a multiple of four, and a suitable pure state needs only three levels. The derivation linked there treats these two cases. The following questions remain.

1. How many levels does a state of rank $k$ need, for every $k$?
2. Does the answer depend on the spectrum of the state or on the numbers $H_{ij}$?
3. Why do the two extreme cases differ, and what happens with more than five directions?

## 2. Definitions

All vector spaces have finite dimension. $\langle x,y\rangle$ on $\mathbb C^n$ is linear in $y$ and conjugate linear in $x$. $T^\ast$ is the adjoint of a linear map $T$, $1_k$ is the identity of $\mathbb C^k$, and $\lbrace A,B\rbrace=AB+BA$. A *level* is one complex dimension. For a tuple $(a_0,\dots,a_q)$ the symbol $(a_0,\dots,a_q)[j]$ denotes the entry $a_j$, so $(0,2,2,1)[k\bmod4]$ is $0,2,2,1$ for $k\equiv0,1,2,3\pmod4$. A *Hermitian involution* is a matrix with $A=A^\ast$ and $A^2=1$, and $A=\pm1$ is allowed. A *state* is a positive semidefinite matrix $\rho$ of trace $1$. Its *support* is its image, whose dimension is the rank of $\rho$.

**Directions and table.** Let $n\ge2$ and let $u_1,\dots,u_n$ be unit vectors in a real inner product space, no two of them opposite. Let $H=(\langle u_i,u_j\rangle)$ be their Gram matrix, $U$ their span and $g=\dim U=\operatorname{rank}H$. The *settings* are the $n$ vectors $u_i$ and the $\binom n2$ vectors

$$
u_{ij}=\frac{u_i+u_j}{c_{ij}},\qquad c_{ij}=\lvert u_i+u_j\rvert=\sqrt{2+2H_{ij}}>0\qquad(i<j).
$$

The *compared pairs* are $(i,j)$, $(i,ij)$ and $(j,ij)$ for $i<j$. For $n=5$ there are $15$ settings and $30$ compared pairs.

**Realisation.** A realisation of the table in $d$ levels is a state $\rho$ on $\mathbb C^d$ and one Hermitian involution $A_x$ on $\mathbb C^d$ for each setting $x$ with the following property. For every compared pair $(x,y)$, start in $\rho$, measure $A_x$ and then $A_y$ with the projection rule of Lüders. The two answers are equal with probability $\frac12(1+\langle u_x,u_y\rangle)$.

In detail, the projections of $A$ for the answers $a=\pm1$ are $P_a=(1+aA)/2$, and those of $B$ are $Q_a=(1+aB)/2$. After answer $a$ to $A$ the state is $P_a\rho P_a$ divided by its trace, so the probability of equal answers is $\sum_{a=\pm1}\operatorname{Tr}(Q_aP_a\rho P_aQ_a)$.

**Least number of levels.** $D(g,k)$ denotes the least $d$ for which a table with $\operatorname{rank}H=g$ has a realisation in $d$ levels with $\operatorname{rank}\rho=k$. Theorem 1 shows that this number depends on nothing else. The *excess* is $D(g,k)-k\ge0$.

## 3. Results

For $m,k,d\ge1$, an *$(m,k,d)$-system* is a real-linear map $S:\mathbb R^m\to\operatorname{Hom}_{\mathbb C}(\mathbb C^k,\mathbb C^d)$ with

$$
S(t)^\ast S(t)=\lvert t\rvert^2\thinspace 1_k\qquad\text{for all }t\in\mathbb R^m .
$$

So every $S(t)$ with $\lvert t\rvert=1$ is an isometry.

**Theorem 1 (what the table forces).** Let a table with $\operatorname{rank}H=g$ be given, and let $k,d\ge1$.

1. A realisation with $\operatorname{rank}\rho=k$ in $d$ levels exists if and only if a $(g+1,k,d)$-system exists.
2. In this case the following holds for every $k$-dimensional subspace $V\subseteq\mathbb C^d$. There are Hermitian involutions $A(u)$, one for each unit vector $u\in U$, such that for all unit vectors $u,w\in U$ and all states supported in $V$ the sequential measurement of $A(u)$ and $A(w)$ gives equal answers with probability $\frac12(1+\langle u,w\rangle)$.
3. If a realisation of rank $k$ exists in $d$ levels, then one exists in $d'$ levels for every $d'\ge d$, and one of every rank $k'\le k$ exists in $d$ levels.

So for given $g$, realisability depends only on $k$ and $d$. The spectrum of $\rho$, the position of its support and the numbers $H_{ij}$ do not matter. Passing from the prescribed pairs to all pairs of directions costs nothing.

**Theorem 2 (up to five independent directions).** For all $k\ge1$

$$
D(1,k)=k,\qquad D(2,k)=D(3,k)=2\lceil k/2\rceil,\qquad D(4,k)=D(5,k)=k+(0,2,2,1)[k\bmod4].
$$

Equivalently, for $g\in\lbrace4,5\rbrace$ the largest rank that $d$ levels allow is $4\lfloor d/4\rfloor$, plus $1$ if $d\equiv3\pmod4$. The value $0$ means that no state works.

This settles all tables with $n=5$, in particular the table of the book, which has $g=5$. The entry $D(5,1)=3$ is the pure state of the book. The equation $D(5,k)=k$ holds exactly for $4\mid k$, which is the statement about full rank.

| rank $k$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| levels for $g=1$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| levels for $g=2,3$ | 2 | 2 | 4 | 4 | 6 | 6 | 8 | 8 | 10 | 10 |
| levels for $g=4,5$ | 3 | 4 | 4 | 4 | 7 | 8 | 8 | 8 | 11 | 12 |
| levels for $g=6,7$ | 4 | 4 | 7 | 7 | 8 | 8 | 8 | 8 | 12 | 12 |

**Theorem 3 (six and more independent directions).** Let $g\ge6$, $r=\lfloor g/2\rfloor$, and suppose that $2^r$ divides neither $k$ nor $k+1$. Then

$$
D(g,k)-k\ \ge\ (3,3,2,4)[k\bmod4].
$$

For $g\in\lbrace6,7\rbrace$ and all $k\ge1$

$$
D(g,k)=k+(0,3,2,4,3,3,2,1)[k\bmod8].
$$

**Theorem 4 (every number of directions).** Let $g,k\ge1$ and $r=\lfloor g/2\rfloor$.

1. $D(g,k)=k$ if and only if $2^r\mid k$. For $g\ge2$, $D(g,k)=k+1$ if and only if $2^r\mid k+1$.
2. $D(g,k)-k\ge j$ for every $j$ with $1\le j\le r$ for which $2^{r-j+1}$ does not divide $\binom{k+j-1}j$. In particular this holds if $j\le r$ and $\binom{k+j-1}j$ is odd.
3. $D(g,1)=\lceil(g+1)/2\rceil$ and $D(g,2)=2\lceil(g+1)/4\rceil$.

**Corollary 5 (no approximation).** Fix the table, that is, $H$. Let $d<D(g,k)$ and $\mu>0$. There is $\varepsilon>0$ such that for every state on $\mathbb C^d$ with at least $k$ eigenvalues $\ge\mu$ and for all involutions $A_x$, some compared pair misses its probability by at least $\varepsilon$.

The number $\varepsilon$ depends on $H$, $d$, $k$ and $\mu$. It cannot be chosen for all $H$ of the same rank at once. Take $g=5$, $k=1$, $d=2$, a matrix $H_0$ of rank 3 and $H_s=(1-s)H_0+s\thinspace 1_5$ with small $s>0$. Then $H_s$ is positive definite, so two levels do not suffice. But $D(3,1)=2$, so $H_0$ has an exact realisation there, and this realisation misses the table of $H_s$ only by an amount that tends to $0$ with $s$.

**Example (three levels).** Let $e_1$ be the first basis vector of $\mathbb C^3$ and $\rho=e_1e_1^\ast$. For a unit vector $u\in\mathbb R^5$ put $a(u)=(u_1,\ u_2+iu_3,\ u_4+iu_5)\in\mathbb C^3$ and

$$
A(u)=1-\frac{(e_1-a(u))(e_1-a(u))^\ast}{1-u_1}\quad(u_1\ne1),\qquad A(e_1)=1 .
$$

This is the reflection that exchanges $e_1$ and $a(u)$. Since $\operatorname{Re}\langle a(u),a(w)\rangle=\langle u,w\rangle$, it gives the right probability for every pair $u,w$, by Lemma 1 below. This is the pure-state construction of the derivation linked in the book.

**Example (seven levels).** On $\mathbb C^7=\mathbb C^4\oplus\mathbb C^3$ use the block matrices $\sum_iu_i\Gamma_i\oplus A(u)$ with (1). Every state supported in $\mathbb C^4\oplus\mathbb Ce_1$ gives the table, and its rank can be $5$. Theorem 2 says that six levels do not allow rank five.

**What decides.** The prescribed probabilities force the operators $A_i$ to act on the support of $\rho$ like vectors of one real Euclidean space with inner products $H_{ij}$. The requirement that $A_i$ be Hermitian adds one more direction, $i\cdot1$. So the table of the book amounts to a six-dimensional real space of complex linear maps $\mathbb C^k\to\mathbb C^d$ in which every unit vector is an isometry. For $d=k$ this is the classical Clifford situation and needs $4\mid k$. For $d>k$ part of the operators may leave the support. The proofs measure how much must leave.

## 4. From probabilities to systems

**Lemma 1.** Let $A,B$ be Hermitian involutions and $\rho$ a state. The probability of equal answers in the measurement of $A$ and then $B$ is $\frac12+\frac14\operatorname{Tr}(\rho\lbrace A,B\rbrace)$.

*Proof.* By cyclicity of the trace the probability is $\operatorname{Tr}\big(\rho\sum_aP_aQ_aP_a\big)$. Since $(1+aA)^2=2(1+aA)$ and $a^2=1$,

$$
8P_aQ_aP_a=(1+aA)^2+a(1+aA)B(1+aA)=2(1+aA)+aB+AB+BA+aABA .
$$

The sum over $a=\pm1$ is $4+2\lbrace A,B\rbrace$. $\square$

So a realisation is the same as $\operatorname{Tr}(\rho\lbrace A_x,A_y\rbrace)=2\langle u_x,u_y\rangle$ for all compared pairs. The order of the two measurements does not matter.

Expanding $S(s+t)^\ast S(s+t)$ shows that every system satisfies

$$
S(s)^\ast S(t)+S(t)^\ast S(s)=2\langle s,t\rangle1_k\qquad(s,t\in\mathbb R^m). \tag{2}
$$

**Lemma 2 (support).** Let $(\rho,A_x)$ be a realisation, $V$ the support of $\rho$ and $\iota:V\to\mathbb C^d$ the inclusion. There is a real-linear map $T:U\to\operatorname{Hom}_{\mathbb C}(V,\mathbb C^d)$ with $T(u_i)=A_i\iota$ such that $T(u)^\ast T(u)=\lvert u\rvert^21_V$ and $\iota^\ast T(u)$ is Hermitian for all $u\in U$. The map $S(t_0,u)=t_0\thinspace i\iota+T(u)$ on $\mathbb R\oplus U$ is a $(g+1,k,d)$-system, where $k=\dim V$.

*Proof.* Put $c=c_{ij}$ and $C=A_i+A_j-cA_{ij}$. Since $\langle u_i,u_{ij}\rangle=(1+H_{ij})/c=c/2$, and the same for $j$, the three prescribed values give

$$
\operatorname{Tr}(\rho C^2)=2+c^2+2H_{ij}-c\cdot c-c\cdot c=2+2H_{ij}-c^2=0 .
$$

As $C$ is Hermitian, this is the squared norm of $C\rho^{1/2}$, so $C$ vanishes on $V$. For $v\in V$ it follows that

$$
c^2\lvert v\rvert^2=\lvert cA_{ij}v\rvert^2=\lvert A_iv+A_jv\rvert^2=2\lvert v\rvert^2+\langle v,\lbrace A_i,A_j\rbrace v\rangle .
$$

Hence $\langle v,\lbrace A_i,A_j\rbrace v\rangle=2H_{ij}\lvert v\rvert^2$. For real $t_i$ this gives $\lvert\sum t_iA_iv\rvert^2=\sum_{i,j}t_it_jH_{ij}\lvert v\rvert^2=\lvert\sum t_iu_i\rvert^2\lvert v\rvert^2$. So $\sum t_iu_i=0$ implies $\sum t_iA_i\iota=0$. Therefore $T(\sum t_iu_i)=\sum t_iA_i\iota$ is well defined, and it satisfies the norm identity. The maps $\iota^\ast A_i\iota$ are Hermitian, hence so is $\iota^\ast T(u)$. Finally

$$
\lvert t_0\thinspace iv+T(u)v\rvert^2=(t_0^2+\lvert u\rvert^2)\lvert v\rvert^2+2t_0\operatorname{Re}\langle iv,T(u)v\rangle ,
$$

and $\langle iv,T(u)v\rangle=-i\langle v,\iota^\ast T(u)v\rangle$ is purely imaginary. $\square$

**Lemma 3 (extension).** Let $J,T:\mathbb C^k\to\mathbb C^d$ be isometries such that $J^\ast T$ is Hermitian. Let $P$ be the orthogonal projection onto the image of $J-T$. Then $A=1-2P$ is a Hermitian involution with $AJ=T$.

*Proof.* $(J+T)^\ast(J-T)=1-J^\ast T+T^\ast J-1=0$. So the image of $J+T$ is orthogonal to that of $J-T$, and $A(J+T)=J+T$, $A(J-T)=-(J-T)$. Add the two equations. $\square$

*Proof of Theorem 1.* "Only if" in part 1 is Lemma 2. Conversely let $S:\mathbb R\oplus U\to\operatorname{Hom}(\mathbb C^k,\mathbb C^d)$ be a system and $V\subseteq\mathbb C^d$ a subspace of dimension $k$. The map $J=-iS(1,0)$ is an isometry. After composing $S$ with a unitary of $\mathbb C^d$ its image is $V$. Put $T(u)=S(0,u)$. By (2) for the orthogonal vectors $(1,0)$ and $(0,u)$ we get $-iJ^\ast T(u)+iT(u)^\ast J=0$, so $J^\ast T(u)$ is Hermitian. For a unit vector $u\in U$ let $A(u)$ be the involution of Lemma 3 with $A(u)J=T(u)$. For $v\in\mathbb C^k$ and unit vectors $u,w$

$$
\langle Jv,\lbrace A(u),A(w)\rbrace Jv\rangle=2\operatorname{Re}\langle T(u)v,T(w)v\rangle=2\langle u,w\rangle\lvert v\rvert^2 .
$$

A state supported in $V$ is a sum of positive multiples of projections onto lines $\mathbb CJv$. So $\operatorname{Tr}(\rho\lbrace A(u),A(w)\rbrace)=2\langle u,w\rangle$, and Lemma 1 gives part 2. With $u=u_x$, $w=u_y$ and a state of support $V$ this is a realisation of rank $k$. For part 3 compose a system with an isometry $\mathbb C^d\to\mathbb C^{d'}$ or restrict it to a subspace $\mathbb C^{k'}\subseteq\mathbb C^k$. $\square$

From now on $D(g,k)$ is the least $d$ for which a $(g+1,k,d)$-system exists. Always $d\ge k$, because $S(t)$ is injective for $t\ne0$. Restricting $t$ to a subspace shows that $D(g,k)$ is also nondecreasing in $g$.

## 5. Explicit systems

New systems arise from old ones by restricting $t$ to a subspace of $\mathbb R^m$, by restricting the maps to a subspace of $\mathbb C^k$, by enlarging $d$, and by block sums, which combine an $(m,k_1,d_1)$- and an $(m,k_2,d_2)$-system to an $(m,k_1+k_2,d_1+d_2)$-system. We use four kinds of blocks.

- **Clifford blocks.** On $\mathbb C^{2^r}$ there are $2r+1$ pairwise anticommuting Hermitian involutions. Start with $(1)$ on $\mathbb C^1$ and pass from $\Gamma_1,\dots,\Gamma_q$ to $X\otimes\Gamma_1,\dots,X\otimes\Gamma_q,\ Y\otimes1,\ Z\otimes1$ with the Pauli matrices. Then $S(t_0,t)=t_0i+\sum_jt_j\Gamma_j$ is a $(2r+2,2^r,2^r)$-system, because $S^\ast S=t_0^2+(\sum t_j\Gamma_j)^2$. For $r=2$ one may take (1).
- **Pure blocks.** $\mathbb R^{2q}=\mathbb C^q=\operatorname{Hom}(\mathbb C,\mathbb C^q)$ is a $(2q,1,q)$-system.
- **Quaternion blocks.** For quaternions $h_1,\dots,h_q$ the map $x\mapsto(h_1x,\dots,h_qx)$ from $\mathbb H$ to $\mathbb H^q$ multiplies the norm by $\lvert(h_1,\dots,h_q)\rvert$ and commutes with right multiplication by $i$. With $\mathbb H=\mathbb C^2$ this is a $(4q,2,2q)$-system.
- **Exterior block.** For $z,v\in\mathbb C^4$ put $S(z)v=(z\wedge v,\ \langle z,v\rangle)\in\Lambda^2\mathbb C^4\oplus\mathbb C=\mathbb C^7$. This is real-linear in $z$ and complex linear in $v$. By Lagrange's identity $\lvert z\wedge v\rvert^2+\lvert\langle z,v\rangle\rvert^2=\lvert z\rvert^2\lvert v\rvert^2$. So it is an $(8,4,7)$-system.

They give the upper bounds in Theorems 2 and 3.

- $g=1$: $S(t_0,t_1)=(it_0+t_1)1_k$ has $d=k$.
- $g\le3$: Clifford blocks $(4,2,2)$, the last one restricted to $\mathbb C^1$ if $k$ is odd. This gives $d=2\lceil k/2\rceil$.
- $g\le5$: for $k=4q+s$ with $0\le s\le3$ take $q$ Clifford blocks $(6,4,4)$. Add the pure block $(6,1,3)$ if $s=1$ and a block $(6,4,4)$ restricted to $\mathbb C^s$ if $s=2,3$. This gives $d=4q+(0,3,4,4)[s]=k+(0,2,2,1)[s]$.
- $g\le7$: for $k=8q+s$ with $0\le s\le7$ take $q$ Clifford blocks $(8,8,8)$. Add the pure block $(8,1,4)$ if $s=1$, the quaternion block $(8,2,4)$ if $s=2$, the exterior block $(8,4,7)$, restricted to $\mathbb C^3$ if $s=3$, for $s=3,4$, and a block $(8,8,8)$ restricted to $\mathbb C^s$ if $s=5,6,7$. This gives $d=8q+(0,4,4,7,7,8,8,8)[s]=k+(0,3,2,4,3,3,2,1)[s]$.

## 6. The part that leaves the support

**Normal form.** Let $S$ be a $(g+1,k,d)$-system and $c=d-k$. After a unitary of $\mathbb C^d$ the map $S(1,0)$ is $i$ times the inclusion of the first $k$ coordinates. Write

$$
S(0,t)=\binom{M(t)}{N(t)},\qquad M(t)=\sum_{j=1}^gt_jM_j\in\mathbb C^{k\times k},\quad N(t)=\sum_{j=1}^gt_jN_j\in\mathbb C^{c\times k}.
$$

By (2) the matrices $M_j$ are Hermitian, and $S(0,t)^\ast S(0,t)=\lvert t\rvert^2$ reads

$$
M(t)^2+N(t)^\ast N(t)=p\thinspace 1_k,\qquad p=t_1^2+\dots+t_g^2. \tag{3}
$$

$N(t)$ is the *leakage*, the part of the setting that leads out of the support. If $N=0$, then $M_1,\dots,M_g$ are pairwise anticommuting Hermitian involutions of $\mathbb C^k$.

**Lemma 4 (classical).** If $\mathbb C^n$ with $n\ge0$ carries $g$ pairwise anticommuting Hermitian involutions, then $2^{\lfloor g/2\rfloor}$ divides $n$.

*Proof.* We use induction on $g$. The cases $g\le1$ are trivial. Let $g\ge2$ and let $E_\pm$ be the eigenspaces of $A_1$. $A_2$ exchanges them, so $n=2\dim E_+$. For $j\ge3$ put $A_j'=iA_1A_2A_j$. Reversing the order of three anticommuting factors gives the sign $-1$, so $A_j'^\ast=-iA_jA_2A_1=A_j'$. Since $(A_1A_2)^2=-1$ and $A_1A_2$ commutes with $A_j$, we get $A_i'A_j'=A_iA_j$ for all $i,j\ge3$. So the $A_j'$ are again pairwise anticommuting involutions. Each commutes with $A_1$ and therefore acts on $E_+$. By induction $2^{\lfloor g/2\rfloor-1}$ divides $\dim E_+$. $\square$

**The function field.** Let $F=\mathbb R(t_1,\dots,t_g)$ and $K=F(i)=\mathbb C(t_1,\dots,t_g)$, with the conjugation of $K$ over $F$, which fixes every $t_j$. In $F$ a sum of squares vanishes only if all squares vanish. So the form $h(x,y)=\sum\bar x_iy_i$ on $K^n$ is *anisotropic*, that is, $h(x,x)=0$ only for $x=0$, and $K^n=W\oplus W^\perp$ for every subspace $W$. We regard $M=M(t)$ and $N=N(t)$ as matrices over $K$. Equation (3) holds for all real $t$, hence as an identity of polynomials and over $K$. There $M^\ast=M$.

For $g\ge2$ the element $p$ is not a square in $K$. Otherwise it would be the square of a polynomial, which would be a linear form, but the square of a linear form has rank 1 as a quadratic form, and $p$ has rank $g$.

**Lemma 5 (kernel of the leakage).** Let $g\ge2$. Let $W\subseteq K^k$ be the kernel of $N$, $W'=W^\perp$ and $\delta=\operatorname{rank}_KN=\dim W'$. Then $M$ maps $W$ to $W$ and $W'$ to $W'$, and $M^2=p$ on $W$. The space $W$ is an orthogonal sum of planes, each with a basis of the form $w,Mw$. On each of them $M$ has trace $0$, and the Gram determinant of $w,Mw$ is $p\alpha^2-\beta^2$ with $\alpha,\beta\in F$. In particular $\dim W$ is even, $\delta\equiv k\pmod2$ and $\delta\le c$.

*Proof.* By (3) $M$ commutes with $N^\ast N$. By anisotropy $\ker N^\ast N=\ker N$. So $M$ preserves $W$, and $W'$ as well because $M^\ast=M$, and $M^2=p$ on $W$. Let $0\ne w\in W$. If $Mw=\lambda w$ with $\lambda\in K$, then $\lambda^2=p$, which is impossible. So $w$ and $Mw$ span a plane. $M$ sends $w$ to $Mw$ and $Mw$ to $pw$, so it preserves the plane and has trace $0$ there. Put $\alpha=h(w,w)\in F$ and $\beta=h(w,Mw)$. Since $\beta=h(Mw,w)=\bar\beta$, also $\beta\in F$. As $h(Mw,Mw)=h(w,M^2w)=p\alpha$, the Gram determinant is $p\alpha^2-\beta^2$. The orthogonal complement of the plane in $W$ is preserved by $M$, and we repeat the argument there. Finally $\delta=k-\dim W$, and $N$ has $c$ rows. $\square$

**Lemma 6 (excess at most one).** Let $g\ge2$ and $r=\lfloor g/2\rfloor$.

- (a) A $(g+1,k,k)$-system exists if and only if $2^r\mid k$.
- (b) If a $(g+1,k,k+1)$-system exists, then $2^r\mid k$ or $2^r\mid k+1$. The first holds if $k$ is even and the second if $k$ is odd.

*Proof.* (a) If $2^r\mid k$, take a block sum of Clifford blocks. If a system exists, then $c=0$ and Lemma 4 applies to $M_1,\dots,M_g$.

(b) Now $c=1$, so $\delta\in\lbrace0,1\rbrace$ and $\delta\equiv k$. If $k$ is even, then $\delta=0$, $N=0$, and Lemma 4 gives $2^r\mid k$.

Let $k$ be odd. Then $\delta=1$. Write $N(t)=w(t)^\ast$ with $w(t)=\sum t_jw_j$ and constant vectors $w_j\in\mathbb C^k$. The space $W'$ is $Kw$, so $Mw=\ell w$ for some $\ell\in K$. By Lemma 5 $M$ has trace $0$ on $W$, so $\ell=\operatorname{tr}M(t)=\sum t_j\operatorname{tr}M_j$. This is a linear form with real coefficients. Applying (3) to $w$ gives $\ell^2w+(w^\ast w)w=pw$, hence $w^\ast w+\ell^2=p$. These are identities of polynomials. So for all real $t$ the Hermitian matrix

$$
\widetilde M(t)=\begin{pmatrix}M(t)&w(t)\\ w(t)^\ast&-\ell(t)\end{pmatrix}
\quad\text{satisfies}\quad
\widetilde M(t)^2=\begin{pmatrix}M^2+ww^\ast&Mw-\ell w\\ (Mw-\ell w)^\ast&w^\ast w+\ell^2\end{pmatrix}=\lvert t\rvert^2\thinspace 1_{k+1}.
$$

It is linear in $t$. So its coefficients are $g$ pairwise anticommuting Hermitian involutions of $\mathbb C^{k+1}$, and Lemma 4 gives $2^r\mid k+1$. $\square$

*Proof of Theorem 2.* The upper bounds are in Section 5, and $d\ge k$ settles $g=1$. For $g\in\lbrace2,3\rbrace$ we have $r=1$, and $d=k$ requires that $k$ is even. For $g\in\lbrace4,5\rbrace$ we have $r=2$. If $4\nmid k$, then $d\ge k+1$, and $d=k+1$ requires $4\mid k+1$. So $d\ge k+2$ for $k\equiv1,2\pmod4$. These are the upper bounds.

Now let $g\in\lbrace4,5\rbrace$ and $q=\lfloor d/4\rfloor$. Rank $4q$ is allowed if $q\ge1$, since $D(g,4q)=4q\le d$. Rank $4q+1$ needs $4q+3$ levels, so it is allowed exactly for $d\equiv3\pmod4$. Rank $4q+2$ needs $4q+4>d$ levels, and by Theorem 1.3 larger ranks are not allowed either. $\square$

*Proof of Theorem 4.1.* The first claim is Lemma 6(a), and for $g=1$ it is $D(1,k)=k$. Let $g\ge2$, so $r\ge1$. If $2^r\mid k+1$, restrict the Clifford block sum on $\mathbb C^{k+1}$ to $\mathbb C^k$. This gives $D(g,k)\le k+1$, and $D(g,k)\ne k$ because $2^r$ does not divide $k$. Conversely let $D(g,k)=k+1$. Then $2^r\nmid k$, and Lemma 6(b) gives $2^r\mid k+1$. $\square$

*Proof of Corollary 5.* The pairs of a state on $\mathbb C^d$ with at least $k$ eigenvalues $\ge\mu$ and a family of involutions $A_x$ form a compact set, and the largest error over the compared pairs is a continuous function on it. If the set is empty, there is nothing to prove. If the function vanished somewhere, the state there would have rank $k'\ge k$, and $D(g,k)\le D(g,k')\le d$ by Theorem 1.3. This contradicts $d<D(g,k)$. So the minimum is positive. $\square$

## 7. Six and more directions

**Lemma 7 (Cassels).** For $g\ge4$ the element $p=t_1^2+\dots+t_g^2$ is not a sum of three squares in $F=\mathbb R(t_1,\dots,t_g)$.

*Proof.* *Step 1.* Let $E$ be a field in which a sum of squares vanishes only trivially, and let $f\in E[x]$ be a sum of $e$ squares in $E(x)$. We show that $f$ is a sum of $e$ squares in $E[x]$. For vectors over $E(x)$ put $(y,z)=\sum_{i\le e}y_iz_i$. Comparing leading coefficients shows that $(y,y)=0$ only for $y=0$. Among all $v\in E(x)^e$ with $(v,v)=f$ choose one of the form $v=u/h$ with $u\in E[x]^e$, $h\in E[x]$ and $\deg h$ as small as possible. Suppose $\deg h>0$. Divide with remainder, $u=ha+b$, with $a,b\in E[x]^e$ and $\deg b_i<\deg h$. Then $b\ne0$, as otherwise $v=a$ would have the denominator $1$. Since $(u,u)=h^2f$, the element

$$
h'=\frac{(b,b)}h=hf-2(a,u)+h(a,a)
$$

is a polynomial. It is not $0$, and $\deg h'\le2(\deg h-1)-\deg h<\deg h$. Put $A=(a,a)-f$ and $v'=a+\frac A{h'}b$. With $(b,b)=hh'$ and $(a,b)=(a,u)-h(a,a)$ we find

$$
(v',v')-f=A+\frac{2A(a,b)}{h'}+\frac{A^2h}{h'}=\frac A{h'}\big(h'+2(a,b)+Ah\big)=0 .
$$

So $v'$ is a solution with a denominator of smaller degree, a contradiction. Hence $\deg h=0$.

*Step 2.* Let $g\ge2$ and let $p_g=t_1^2+\dots+t_g^2$ be a sum of $e\ge2$ squares in $\mathbb R(t_1,\dots,t_g)$. We show that $p_{g-1}$ is a sum of $e-1$ squares in $E=\mathbb R(t_1,\dots,t_{g-1})$. By Step 1 for $x=t_g$ we have $p_{g-1}+t_g^2=\sum_{i\le e}f_i^2$ with $f_i\in E[t_g]$. Leading coefficients of squares cannot cancel, so $f_i=a_it_g+b_i$ with $a_i,b_i\in E$. Substitute $t_g=b_1/(1-a_1)$ if $a_1\ne1$ and $t_g=-b_1/2$ if $a_1=1$. Then $f_1^2=t_g^2$, and $p_{g-1}=\sum_{i\ge2}f_i^2$ at this value.

*Step 3.* If $p_g$ were a sum of three squares with $g\ge4$, two applications of Step 2 would make $p_{g-2}$ a square. But $p_{g-2}$ has $g-2\ge2$ variables and is not a square, as shown before Lemma 5. $\square$

**Lemma 8.** Let $\mathcal N$ be a real vector space of complex $c\times k$ matrices of rank at most $1$. Then all images are contained in one line of $\mathbb C^c$, or all kernels contain one common hyperplane of $\mathbb C^k$.

*Proof.* Suppose the images are not in one line. Then there are $ab^\ast,a'b'^\ast\in\mathcal N$ with independent $a,a'$. Their sum has rank at most $1$, so $b'$ is a multiple of $b$. Let $a''b''^\ast\in\mathcal N$ be nonzero. Then $a''$ is independent of $a$ or of $a'$, and in the same way $b''$ is a multiple of $b$. So all kernels contain $b^\perp$. $\square$

**Lemma 9 (leakage of full rank).** Let $S$ be a $(g+1,k,d)$-system with $g\ge4$ and $\operatorname{rank}_KN=c=d-k$. Then $4\mid d$.

*Proof.* Let $\mathcal S\subset F^\times$ be the set of nonzero sums of two squares. These are the norms $x\bar x$ of elements $x\in K^\times$, so $\mathcal S$ is a group, and it contains all nonzero squares of $F$. For a subspace $E\subseteq K^n$ with a basis given by the columns of $B$ put $\operatorname{disc}E=\det(B^\ast B)$. This lies in $F^\times$ by anisotropy. A change of basis multiplies it by an element of $\mathcal S$. The zero space has $\operatorname{disc}=1$. If $B$ and $B'$ are bases of $E$ and $E^\perp$, then $\operatorname{disc}E\cdot\operatorname{disc}E^\perp=\lvert\det(B\mid B')\rvert^2\in\mathcal S$, where $\lvert x\rvert^2$ means $x\bar x$. Finally let $L=F(\sqrt p)$ with the norm $\nu(x+y\sqrt p)=x^2-py^2$ for $x,y\in F$, which is multiplicative.

*The space $W=\ker N$.* By Lemma 5 it is an orthogonal sum of $a=\frac12\dim W$ planes, and

$$
\operatorname{disc}W\equiv\prod_{i=1}^a(p\alpha_i^2-\beta_i^2)=(-1)^a\thinspace \nu(\theta)\pmod{\mathcal S}\qquad\text{with }\theta=\prod_i(\beta_i+\alpha_i\sqrt p)\in L^\times .
$$

*The space $W'=W^\perp$.* Its dimension is $c$. Let $B$ be a basis matrix, and let $M'$ be the $c\times c$ matrix with $MB=BM'$. The matrix $NB$ is square and invertible, since $N$ is injective on $W'$. By (3) $N^\ast NB=(p-M^2)B=B(p-M'^2)$. Therefore

$$
\lvert\det(NB)\rvert^2=\det(B^\ast N^\ast NB)=\det(B^\ast B)\det(p-M'^2),
$$

so $\operatorname{disc}W'\equiv\det(p-M'^2)\pmod{\mathcal S}$. Let $f(x)=\det(x-M')$. The matrix $B^\ast BM'=B^\ast MB$ is Hermitian, so $M'^\ast=(B^\ast B)M'(B^\ast B)^{-1}$. Hence $f$ equals its conjugate, that is, $f\in F[x]$. With $\sqrt p\in L$,

$$
\det(p-M'^2)=\det(\sqrt p-M')\det(\sqrt p+M')=(-1)^cf(\sqrt p)f(-\sqrt p)=(-1)^c\thinspace \nu\big(f(\sqrt p)\big).
$$

*Conclusion.* As $\operatorname{disc}W\cdot\operatorname{disc}W'\in\mathcal S$, there is $\eta=x+y\sqrt p\in L^\times$ with $(-1)^{a+c}\nu(\eta)\in\mathcal S$. Suppose $a+c$ is odd. Then $py^2-x^2$ is a nonzero sum of two squares, so $py^2$ is a sum of three squares in $F$ that are not all $0$. Hence $y\ne0$, and $p$ is a sum of three squares, against Lemma 7. So $a+c$ is even, and $d=k+c=(2a+c)+c=2(a+c)$ is divisible by $4$. $\square$

*Remark (integer points).* If all matrices $M_j,N_j$ have entries in $\mathbb Q(i)$, the function field can be replaced by one point. Take $t=(2,1,1,1,0,\dots,0)$ with $\lvert t\rvert^2=7$. The proof works word for word over $\mathbb Q$ and $\mathbb Q(i)$ with $p=7$ if $N(t)$ has rank $c$, because $7$ is not a square in $\mathbb Q(i)$ and not a sum of three rational squares. This shows the role of the number four: $7$ is a sum of four squares but not of three.

*Remark (both hypotheses are needed).* The pure block $(4,1,2)$ has $g=3$, leakage of full rank $c=1$, and $d=2$. The pure block $(6,1,3)$ has $g=5$, leakage of rank $1<c=2$, and $d=3$.

**Lemma 10 (leakage of rank one).** Let $g\ge2$, $r=\lfloor g/2\rfloor$ and $\operatorname{rank}_KN=1$. Then $2^r\mid k$, or $2^r\mid k+1$, or both $2^r\mid k-1$ and $g\le2c+1$.

*Proof.* All $2\times2$ minors of $N$ vanish, so $N(t)$ has rank at most $1$ for every real $t$. Apply Lemma 8 to the space of all $N(t)$.

If all images lie in one line, then, after a unitary of $\mathbb C^c$, $S$ has its values in $\mathbb C^k\oplus\mathbb C=\mathbb C^{k+1}$, and Lemma 6(b) gives one of the first two cases.

Otherwise $N(t)=n(t)\varphi^\ast$ with a fixed unit vector $\varphi\in\mathbb C^k$ and a real-linear map $n:\mathbb R^g\to\mathbb C^c$, $n\ne0$. By (3) $M(t)$ commutes with $\lvert n(t)\rvert^2\varphi\varphi^\ast$. So $M(t)$ preserves the line $\mathbb C\varphi$ and its complement whenever $n(t)\ne0$. Such $t$ are dense, so it does so for all $t$. On $\varphi^\perp=\mathbb C^{k-1}$ we have $M(t)^2=\lvert t\rvert^2$, and Lemma 4 gives $2^r\mid k-1$. On $\varphi$ we have $M(t)\varphi=\ell(t)\varphi$ with $\ell(t)=\varphi^\ast M(t)\varphi$ real-linear and $\ell(t)^2+\lvert n(t)\rvert^2=\lvert t\rvert^2$. So $t\mapsto(\ell(t),n(t))\in\mathbb R\oplus\mathbb C^c$ is injective, and $g\le2c+1$. $\square$

*Proof of Theorem 3.* Let $g\ge6$, so $r\ge3$, and let a $(g+1,k,k+c)$-system be given, where $2^r$ divides neither $k$ nor $k+1$. By Lemma 6 $c\ge2$. By Lemma 5 $\delta\le c$ and $\delta\equiv k\pmod2$. We have $\delta\ne0$, since $N=0$ would give $2^r\mid k$ by Lemma 4.

- *$k$ odd, $c=2$.* Then $\delta=1$. Lemma 10 leaves only $2^r\mid k-1$ with $g\le5$, which is impossible. So $c\ge3$.
- *$k\equiv3\pmod4$, $c=3$.* If $\delta=1$, Lemma 10 leaves only $2^r\mid k-1$, which is impossible as $k-1\equiv2\pmod4$. If $\delta=3=c$, Lemma 9 gives $4\mid k+3$, which is false. So $c\ge4$.
- *$k\equiv0\pmod4$, $c=2$.* Then $\delta=2=c$, and Lemma 9 gives $4\mid k+2$, which is false. So $c\ge3$.

This is the first claim. Let $g\in\lbrace6,7\rbrace$, so $2^r=8$. For $k\equiv1,\dots,6\pmod8$ the first claim gives the excesses $3,2,4,3,3,2$. For $k\equiv0$ and $k\equiv7$ Theorem 4.1 gives $0$ and $1$. The systems of Section 5 have exactly these excesses. $\square$

## 8. The topological bound

*Proof of Theorem 4.2.* Let $S$ be a $(g+1,k,d)$-system and $c=d-k$. Let $\lambda$ be the tautological real line bundle on the real projective space $\mathbb{RP}^g$ and $L=\lambda\otimes\mathbb C$. The map $t\otimes v\mapsto S(t)v$ is an injective map from the complex bundle $\lambda\otimes_{\mathbb R}\mathbb C^k=kL$ to the trivial bundle $\mathbb C^d$. Its cokernel $\eta$ has complex rank $c$, and $kL+\eta=d$ in $K(\mathbb{RP}^g)$. By Adams (1962, Section 7) the reduced group $\widetilde K(\mathbb{RP}^g)$ is cyclic of order $2^r$, generated by $x=L-1$, and $x^2=-2x$. So

$$
\eta-c=-kx .
$$

We use the operations $\gamma^j$ of Grothendieck, as in Atiyah (1962). They are defined by $\sum_j\gamma^j(y)t^j=\sum_i\lambda^i(y)\big(\frac t{1-t}\big)^i$, where $\lambda^i$ are the exterior powers. The series $\gamma_t(y)=\sum_j\gamma^j(y)t^j$ satisfies $\gamma_t(y+y')=\gamma_t(y)\gamma_t(y')$ and $\gamma_t(L-1)=1+xt$. For a bundle $\eta$ of rank $c$, $\gamma_t(\eta-c)=\sum_{i\le c}\lambda^i(\eta)t^i(1-t)^{c-i}$ is a polynomial of degree at most $c$ in $t$. Here

$$
\gamma_t(\eta-c)=(1+xt)^{-k}=\sum_{j\ge0}(-1)^j\binom{k+j-1}jx^jt^j=1-\sum_{j\ge1}2^{j-1}\binom{k+j-1}j\thinspace x\thinspace t^j .
$$

So $2^r$ divides $2^{j-1}\binom{k+j-1}j$ for all $j>c$. For $c<j\le r$ this means that $2^{r-j+1}$ divides $\binom{k+j-1}j$. If $j\le r$ and $2^{r-j+1}\nmid\binom{k+j-1}j$, then $j\le c$. $\square$

*Proof of Theorem 4.3.* A $(g+1,1,d)$-system is a real isometry $\mathbb R^{g+1}\to\mathbb C^d$. It exists if and only if $g+1\le2d$. For $k=2$ the quaternion block with $q=\lceil(g+1)/4\rceil$ gives $D(g,2)\le2q$. For the lower bound note that $\binom{k+j-1}j=j+1$ for $k=2$.

- $r=2e$ with $e\ge1$: here $g+1\in\lbrace4e+1,4e+2\rbrace$ and $2q=2e+2$. For $j=r$ the number $j+1$ is odd, so $D(g,2)\ge2+r=2q$.
- $r=2e+1$ with $e\ge1$: here $g+1\in\lbrace4e+3,4e+4\rbrace$ and $2q=2e+2$. For $j=r-1$ the number $j+1=r$ is odd, so $D(g,2)\ge2+r-1=2q$.
- $r\le1$: here $2q=2$, and $D(g,2)\ge2$ is trivial. $\square$

**Comparison with the condition of Hopf.** A system is a real bilinear map $\mathbb R^{g+1}\times\mathbb R^{2k}\to\mathbb R^{2d}$ with $\lvert S(t)v\rvert=\lvert t\rvert\lvert v\rvert$. Hopf (1940) proved that such a map requires that $\binom{2d}j$ is even for $2(d-k)<j<g+1$. This also gives the lower bound of Theorem 2. For $g\ge2$, $d=k$ and odd $k$ the number $\binom{2k}2$ is odd. For $g\ge4$, $d=k$ and $k\equiv2\pmod4$ the number $\binom{2k}4$ is odd. For $g\ge4$, $d=k+1$ and $k\equiv1,2\pmod4$ the number $\binom{2k+2}4$ is odd. Theorem 4.2 with $r\le2$ gives the same. So once Theorem 1 is available, the lower bound of Theorem 2 has two classical proofs besides the elementary one in Section 6.

For $g=6,7$ and $k\equiv3,4\pmod8$ these bounds are too weak. For $k=3$ Hopf's condition allows $d=4$ and Theorem 4.2 allows $d=5$. For $k=4$ they allow $d=4$ and $d=6$. The truth is $7$ in all these cases. An argument that uses only real bilinearity and norms cannot exclude $d=4$. The multiplication of octonions $\mathbb R^8\times\mathbb R^8\to\mathbb R^8$ preserves norms, and so do its restrictions to $\mathbb R^{g+1}\times\mathbb R^{2k}$ for $g=6,7$ and $k=3,4$. They need only $8$ real dimensions, whereas maps that are complex linear in the second factor need $14$. Complex linearity together with topology is not enough either, as the next statement shows.

**Proposition 11 (limit of the topological method).** There is a continuous map $\Phi$ from $S^7$ to the injective complex linear maps $\mathbb C^4\to\mathbb C^6$ with $\Phi(-x)=-\Phi(x)$. So continuity, oddness and injectivity alone do not exclude $d=6$ for $k=4$ or $k=3$ and $g\in\lbrace6,7\rbrace$, while $D(g,k)=7$.

*Proof.* Let $E_1$ be the tautological quaternionic line bundle on $\mathbb{HP}^1=S^4$, regarded as a complex bundle of rank 2. The group $\widetilde K(S^4)$ is infinite cyclic with generator $E_1-2$. Every element of it has the form $E-2$ with a bundle $E$ of rank 2, because these bundles are classified by $\pi_3(U(2))$, and $\pi_3(U(2))\to\pi_3(U)=\widetilde K(S^4)$ is an isomorphism. Choose $E$ with $E-2=2(E_1-2)$. Let $\pi:\mathbb{RP}^7\to S^4$ send $\pm x$ to the quaternionic line $x\mathbb H$. The map $x\otimes h\mapsto xh$ identifies $\lambda\otimes_{\mathbb R}\mathbb H$ with $\pi^\ast E_1$, so $\pi^\ast E_1=2L$ and $\pi^\ast E-2=2(2L-2)=4x$ in $\widetilde K(\mathbb{RP}^7)=\mathbb Z/8$. Hence $4L+\pi^\ast E-6=8x=0$, and the bundle $4L\oplus\pi^\ast E$ is stably trivial. Its complex rank is $6$, and $7\le2\cdot6$, so it is trivial. A trivialisation, restricted to $4L=\lambda\otimes\mathbb C^4$, gives $\Phi$. Restrict $\Phi$ to $S^6$ for $g=6$ and to $\mathbb C^3$ for $k=3$. $\square$

## 9. What remains open

- For $g\ge8$ the numbers $D(g,k)$ are determined here only in the cases of Theorems 4.1 and 4.3 and where the lower bounds meet a known system. For $g=8$ and $g=9$ the following table lists what the note proves for $k\le16$. The lower bounds come from Theorems 3 and 4 and from monotonicity in $g$ and $k$. The upper bounds come from block sums and restrictions of the pure block $(10,1,5)$, the quaternion block $(12,2,6)$ and the blocks described below.

| $k$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12–16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $D(8,k)$, $D(9,k)$ | 5 | 6 | 7–11 | 8–11 | 8–11 | 8–14 | 11–15 | 11–15 | 13–15 | 14–15 | 15 | 16 |

- The number $\varepsilon$ in Corollary 5 is not computed.
- The theorems concern the probabilities of equal answers for two successive projective measurements with two outcomes. More general measurements, or records of more than two steps, are not treated.

**Degree blocks.** On the exterior algebra $\Lambda\mathbb C^n$ let $c(z)v=z\wedge v+z\mathbin{\lrcorner}v$ for $z\in\mathbb C^n$, where contraction with $z$ is the adjoint of $z\wedge\cdot$, and let $\epsilon$ be $+1$ on even and $-1$ on odd degrees. Then $c(z)$ is Hermitian, $c(z)^2=\lvert z\rvert^2$ and $\epsilon c(z)=-c(z)\epsilon$. So $S(t_0,t_1,z)=it_0+t_1\epsilon+c(z)$ is a $(2n+2,2^n,2^n)$-system. Restricted to the sum of the degrees in a set $Q$ it has values in the degrees that differ by at most $1$ from an element of $Q$. For $n=4$ the sets $Q=\lbrace0,1\rbrace$, $\lbrace2\rbrace$ and $\lbrace0,1,2\rbrace$ give the blocks $(10,5,11)$, $(10,6,14)$ and $(10,11,15)$. For $n=3$ the set $\lbrace0,1\rbrace$ gives an $(8,4,7)$-system, the size of the exterior block.

## 10. Literature and what is new

- **The book.** The two-qubit realisation, the statement that a state of full rank needs a dimension divisible by four, and the pure state in three levels are in Section 39.2 and in the derivation linked there. That derivation contains the argument of Lemma 2 for a state of full rank, where $C=0$, and the reflection of the example in Section 3. The gap between the orthonormal table and assignments of unit vectors in $\mathbb R^4$ is checked by the Lean kernel. In [this module](https://github.com/the-omega-institute/trureturing/blob/826561a5fdcfbe689556bb1fef8c15c1dd3418da/D5/S3/Quantum/Rotors/FifteenSettingGap.lean) the theorem `fifteen_setting_gap` treats one assignment and `fixed_mixture_probability_gap` finite mixtures.
- **Anticommuting observables.** Correlation tables given by inner products of unit vectors were realised with anticommuting involutions by B. S. Cirel'son, *Quantum generalizations of Bell's inequality*, Lett. Math. Phys. 4 (1980), 93–100, [doi:10.1007/BF00417500](https://doi.org/10.1007/BF00417500). The projection rule is due to G. Lüders, *Über die Zustandsänderung durch den Meßprozeß*, Ann. Phys. 443 (1950), 322–328, [doi:10.1002/andp.19504430510](https://doi.org/10.1002/andp.19504430510).
- **The square case.** Lemma 4 and Lemma 6(a) are the classical count of Hurwitz and Radon: A. Hurwitz, *Über die Komposition der quadratischen Formen*, Math. Ann. 88 (1922), 1–25, [doi:10.1007/BF01448439](https://doi.org/10.1007/BF01448439); J. Radon, *Lineare Scharen orthogonaler Matrizen*, Abh. Math. Sem. Univ. Hamburg 1 (1922), 1–14, [doi:10.1007/BF02940576](https://doi.org/10.1007/BF02940576). For square matrices whose real combinations are only required to be nonsingular see J. F. Adams, P. D. Lax, R. S. Phillips, *On matrices whose real linear combinations are nonsingular*, Proc. Amer. Math. Soc. 16 (1965), 318–322, [doi:10.2307/2033871](https://doi.org/10.2307/2033871).
- **Rectangular systems.** The condition for real bilinear maps is due to H. Hopf, *Ein topologischer Beitrag zur reellen Algebra*, Comment. Math. Helv. 13 (1940), 219–239, [doi:10.1007/BF01378062](https://doi.org/10.1007/BF01378062), and E. Stiefel, *Über Richtungsfelder in den projektiven Räumen und einen Satz aus der reellen Algebra*, the same volume, 201–218, [doi:10.1007/BF01378061](https://doi.org/10.1007/BF01378061). The real problem is treated in D. B. Shapiro, *Compositions of Quadratic Forms*, de Gruyter, 2000, [doi:10.1515/9783110824834](https://doi.org/10.1515/9783110824834). For even $m$ an $(m,k,d)$-system is the same as a generalised complex orthogonal design with linear processing in the sense of V. Tarokh, H. Jafarkhani, A. R. Calderbank, *Space-time block codes from orthogonal designs*, IEEE Trans. Inform. Theory 45 (1999), 1456–1467, [doi:10.1109/18.771146](https://doi.org/10.1109/18.771146), with $k$ antennas, block length $d$ and $m/2$ complex symbols. Work on the least block length there mostly fixes the largest possible rate, for example H. Kan, H. Shen, *Lower bounds on the minimal delay of complex orthogonal designs with maximal rates*, IEEE Trans. Commun. 54 (2006), 383–388, [doi:10.1109/TCOMM.2006.869880](https://doi.org/10.1109/TCOMM.2006.869880). Here $m$ and $k$ are fixed.
- **Tools.** Lemma 7 is the special case of three squares of J. W. S. Cassels, *On the representation of rational functions as sums of squares*, Acta Arith. 9 (1964), 79–82, [doi:10.4064/aa-9-1-79-82](https://doi.org/10.4064/aa-9-1-79-82), and the proof above follows his method. Section 8 uses J. F. Adams, *Vector fields on spheres*, Ann. of Math. 75 (1962), 603–632, [doi:10.2307/1970213](https://doi.org/10.2307/1970213), and the method of M. F. Atiyah, *Immersions and embeddings of manifolds*, Topology 1 (1962), 125–132, [doi:10.1016/0040-9383(65)90020-0](https://doi.org/10.1016/0040-9383(65)90020-0).
- **Neighbouring note.** [Repeatable yes/no settings](repeatable-binary-settings-rank.md) asks a different question about the same kind of table. There the measurements need not be projections, the condition concerns the state after an earlier answer, and every positive semidefinite $H$ with unit diagonal and rank at most five fits into three levels. Here the measurements are projections, the state before the first measurement is given, and its rank is the variable.

**New relative to the book** are Theorem 1, that is, the passage from thirty averaged probabilities to a system on the whole support together with the converse for every support and all directions at once, and the resulting Theorem 2 for every rank. The lower bound of Theorem 2 follows from Hopf's theorem once Theorem 1 is known, and the blocks used in Section 5 are standard. For Theorem 3, including the table for six and seven directions, and for Lemmas 9 and 10 no earlier source was found. The search was short, especially in the literature on orthogonal designs and on compositions of quadratic forms, and no claim of priority is made. The theorems rest on the written proofs above and on the cited results of Adams and Atiyah for Theorem 4.2, for the case $k=2$ of Theorem 4.3 and for Proposition 11. They are not checked by the Lean kernel.

## 11. Finite checks

The program [levels-needed-for-a-state-of-given-rank.py](levels-needed-for-a-state-of-given-rank.py) uses only the Python standard library, reads no files and is deterministic. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/levels-needed-for-a-state-of-given-rank.py
```

It prints one line per check, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`, and ends with `114 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 4 seconds of processor time.

All arithmetic is exact in $\mathbb Q(i,\sqrt2)$. The sequential measurements are computed from the projections as in Section 2, without Lemma 1. The supports, states and coordinate changes are pseudorandom matrices with entries in $\mathbb Q(i)$ from a fixed generator. For the tables with $H\ne1$ the vectors $u_i$ are chosen so that all $c_{ij}$ are rational.

| Part | What is checked | Range |
| --- | --- | --- |
| A | the blocks of Section 5 and the matrices (1) are systems | Clifford blocks up to $16$ levels, pure blocks $q\le7$, quaternion blocks $q\le5$ |
| B | explicit systems with the values of Theorems 2 and 3 | $g\le7$, $k\le24$ |
| C | all compared pairs in both orders, for the maximally mixed state and a second state on the same support | orthonormal table for $k\le9$; one Gram matrix for each rank $g\le5$ with $n=5$ and $k\le6$; $g=6,7$ with $n=6,7$ and $k\le8$; for $k=2$ with one level more than necessary |
| D | normal form, Lemma 5, Lemma 6(b), the determinants in Lemma 9, divisibility by $4$ | $17$ systems after pseudorandom changes of coordinates, at four integer points $t$ each with $\lvert t\rvert^2=7$ ($6$ for the system with $g=3$) |
| E | bounds from Lemmas 4, 5, 6, 9 and 10, Theorem 4.2 and Hopf's condition against the tables; the classes in Proposition 11 | $g\le7$, $k\le1024$; Theorems 3 and 4.1 for $g\le13$, $k\le512$; ranks 1 and 2 for $g\le200$; largest rank for $d\le400$ |
| F | degree blocks for $n=4$, both rows of bounds in Section 9 | all $31$ sets of degrees, $k\le16$ |
| G | the realisation of the book, the example in three levels, three controls that must fail | $30$ readings; $441$ ordered pairs of $21$ directions |

The program constructs realisations and verifies the arithmetic of the bounds. It does not search for realisations with fewer levels, and no finite computation here excludes them. That the numbers $D(g,k)$ cannot be lowered, and that the constructions work for all $k$ and all tables, rests on the proofs.
