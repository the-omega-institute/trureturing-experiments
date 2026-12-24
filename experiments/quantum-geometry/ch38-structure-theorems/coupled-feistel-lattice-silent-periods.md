# Periods, rest states and light cones of a coupled Feistel lattice with silent private words

A reversible 12-bit cell whose private word stays at rest can run through 15 different public states before it returns. Eight such cells are now coupled at the corners of a cube. This note shows that the 15-tick motion does not survive the coupling. If all private words are at rest, every state of the eight-cell world returns within 8 ticks. On a three-dimensional torus with side $N=2^k$ every such world returns after $4N$ ticks, and exactly $2^{2N^2}$ worlds do not move at all. The same method settles all 216 couplings of this kind, and it bounds how far one cell can ever influence the others.

## 1. The question

[Section 38.53](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s53-pure-binary-12bit-feistel-dynamics-3plus3plus6-dof-and-observer-gauge-bills.md) of *Geometric Intuition for Quantum Computing* defines a reversible cell with a public pair $(p,n)$ of 3-bit words and a private 6-bit word $u$. [Section 38.54](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s54-multi-observer-96bit-reversible-simulation-firewalls-and-throat-drivers.md) places eight cells at the corners of a cube. Each cell reads the public words of its three neighbours, permuted by $\sigma_{XY}$, $\sigma_{YZ}$ and $\rho_L$ (equations (38.54.1) and (38.54.2)). The section follows one pulse for five ticks. Its second open problem includes the recurrence scaling of large lattices.

The private word 42 is the only one that does not change by itself. [Section 39.20](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s50-let-there-be-light-chiral-wave-time-observer-and-indras-net-omnipresence.md) describes the motion of one isolated cell with this word. From a single lit bit it runs through 15 states and returns (equation (39.20.2)). What happens to this motion when cells with word 42 are coupled as in Section 38.54? How long does the coupled world take to return, which worlds are at rest, what is conserved, and which cells can one active cell influence?

Short answers. The first three concern worlds in which all private words are 42 and all controls are 0:

- On the cube every state returns within 8 ticks. No period is divisible by 3 or 5. Of the $2^{48}$ public states $2^8$ are at rest.
- On the torus with side $N=2^k$ the least common return time is $4N$, and there are $2^{2N^2}$ rest worlds. The exponent is proportional to the area of a layer, not to the volume $N^3$.
- The period 15 is the product of a period 3, carried by the word 111, and a period 5, carried by the words with an even number of ones. Parity removes the first for every choice of the three permutations. The next word of a cell contains four permuted words, its own and those of three neighbours. Every permutation of coordinates fixes the word 111, and four copies of it add up to 0. For the permutations of Section 38.54 the second period disappears as well, because the sum of the four permutations is nilpotent.
- If one cell is active and all others keep the word 42, it never influences a cell at directed distance $2N$ or more, whatever it does and however long one waits. The directed distance is the least number of steps by which the influence can get there, each step leading from a cell to one of the three cells that read it. It is at most $3N-3$.

## 2. Definitions and results

### 2.1 The lattice

All additions of bits are modulo 2. A *word* $b=(b_0,b_1,b_2)\in\mathbb F_2^3$ is also written as the number $b_0+2b_1+4b_2$. A permutation $\pi$ of $\lbrace0,1,2\rbrace$ acts on words by $(Pb)_k=b_{\pi(k)}$, and permutation matrices are identified with these maps. The following are used:

$$
S(b)=(b_1,b_2,b_0),\quad \sigma_{XY}(b)=(b_1,b_0,b_2),\quad \sigma_{YZ}(b)=(b_0,b_2,b_1),\quad \rho_L(b)=(b_2,b_0,b_1)=S^{-1}(b).
$$

A bit is *lit* if it is 1. The *even* permutations are $1,S,S^{-1}$. The other three are *transpositions*.

**One cell.** A private word $u=m_0+4m_1+16m_2$ consists of three codes $m_k\in\lbrace0,1,2,3\rbrace$. Bit $k$ of $F_3(n,u)$ is $0$, $1$, $n_{k+1}$ or $1+n_{k+1}n_{k+2}$ if $m_k=0,1,2,3$, with indices modulo 3. The map $R_{42}$ moves every code by $0\to1\to3\to0$ and fixes the code 2. So 42, which has the codes $(2,2,2)$, is its only fixed point, and $F_3(n,42)=Sn$.

**The world.** Let $N=2^k$ with $k\ge0$. The *cells* are the elements $c$ of $G=(\mathbb Z/N)^3$, with unit vectors $e_x,e_y,e_z$. A *coupling* is a triple $(P_x,P_y,P_z)$ of permutations. There are $6^3=216$. A *world* is the state of all cells, and it is *at rest* if a tick does not change it. One *tick* with the *controls* $\Delta_c\in\lbrace0,\dots,63\rbrace$ replaces the state $(p_c,n_c,u_c)$ of every cell by

$$
\begin{aligned}
p_c'&=n_c,\qquad u_c'=R_{42}(u_c\oplus\Delta_c),\\
n_c'&=p_c+F_3(n_c,u_c)+P_x n_{c+e_x}+P_y n_{c+e_y}+P_z n_{c+e_z}.
\end{aligned}\tag{1}
$$

The *printed coupling* is $(\sigma_{XY},\sigma_{YZ},\rho_L)$. For $N=2$ this is the cube of Section 38.54, because $c+e_d$ is then the neighbour of $c$ along axis $d$.

**Silence.** A world is *silent* if every private word is 42 and every control is 0 at every tick. Since $R_{42}$ is a bijection with the only fixed point 42,

$$
R_{42}(42\oplus\Delta)=42\iff\Delta=0. \tag{2}
$$

So the words stay 42, and the public state moves by the linear map

$$
T(p,n)=(n,\;p+An),\qquad A=S+P_x\,x+P_y\,y+P_z\,z, \tag{3}
$$

where $x,y,z$ are the shifts $(xn)_c=n_{c+e_x}$, and so on.

**Notation.** Let $j=(1,1,1)$, and let $V_0=\lbrace0,3,5,6\rbrace$ be the space of words with an even number of ones. Let $M_0=S+P_x+P_y+P_z$ and let $M_0'$ be the restriction of $M_0$ to $V_0$. The *averaged cell* is $T_0(p,n)=(n,p+M_0n)$ on $\mathbb F_2^6$. For $m\ge1$ let $m_2$ be the largest power of 2 that divides $m$. $J_b$ is a nilpotent Jordan block of size $b$, and $J_b(1)=1+J_b$. The *order* $\operatorname{ord}T$ is the least $m\ge1$ with $T^m=1$. A *period* always means the least period.

### 2.2 The theorems

**Theorem A (printed coupling).** Let $N=2^k\ge1$.

1. $A$ is nilpotent with $N^2$ Jordan blocks $J_N$ and $N^2$ blocks $J_{2N}$. $T$ has $N^2$ blocks $J_{2N}(1)$ and $N^2$ blocks $J_{4N}(1)$. So $\operatorname{ord}T=4N$, and exactly $2^{N^2(\min(m_2,2N)+\min(m_2,4N))}$ states satisfy $T^mv=v$.
2. The worlds at rest are the $2^{2N^2}$ states $(n,n)$ with $An=0$. Each is determined by any single coordinate layer of $n$. Let $L$ map a layer $z=\text{const}$ to the next one according to $An=0$. Then $L^N$ is idempotent of rank $2N^2$, and the layers of rest worlds are exactly the elements of its image.
3. The linear functions $\varphi$ of $(p,n)$ with $\varphi\circ T=\varphi$ are exactly $\varphi(p,n)=f(p)+f(n)$ with $f\circ A=0$. They form a space of dimension $2N^2$.
4. A state $(p,n)$ has period 1 if $p=n$ and $An=0$. Otherwise its period is the least $2^i$, $i\ge1$, with $A^{2^{i-1}}p=A^{2^{i-1}}n=0$. It is $4N$ if and only if $A^Np\ne0$ or $A^Nn\ne0$.
5. Let $N\ge2$. If $\sum_cp_c$ or $\sum_cn_c$ is not in $\lbrace0,j\rbrace$, the period is $4N$. This includes every state with a single lit public bit.

For the cube the ranks of $A^0,\dots,A^4$ are $24,16,8,4,0$. So $T^8=1\ne T^4$, and $T^m$ fixes $2^8,2^{16},2^{32},2^{48}$ states for $m=1,2,4,8$.

**Theorem B (general law for 2-groups).** Let $G$ be any finite group whose order is a power of 2, not necessarily abelian. Let $m\ge1$ and $B_g\in M_m(\mathbb F_2)$ for $g\in G$. Put $(An)_i=\sum_gB_gn_{ig}$ and $M_0=\sum_gB_g$, and define $T(p,n)=(n,p+An)$ on pairs of configurations of words in $\mathbb F_2^m$ and $T_0(p,n)=(n,p+M_0n)$ on $\mathbb F_2^{2m}$. Let $\mathfrak d$ be the augmentation ideal of $\mathbb F_2[G]$, that is, the set of $\sum a_gg$ with $\sum a_g=0$. If $\mathfrak d^{2^c}=0$, then

$$
\operatorname{ord}T_0\;\mid\;\operatorname{ord}T\;\mid\;2^c\operatorname{ord}T_0 .
$$

The condition holds whenever $2^c\ge\lvert G\rvert$. So the two orders have the same odd part. The same is true for every $C\in GL_r(\mathbb F_2[G])$ and its image in $GL_r(\mathbb F_2)$. If $m=3$ and $M_0j=0$, the odd part of $\operatorname{ord}T$ is 1, 3 or 5.

The hypothesis on $G$ cannot be dropped. For $G=\mathbb Z/3$, $B_0=S$, $B_2=0$, and $B_1$ the matrix that sends $b$ to $(0,0,b_0)$, one has $\operatorname{ord}T=504$ and $\operatorname{ord}T_0=8$.

**Theorem C (all 216 couplings).** Let $N\ge2$. The coupling belongs to exactly one of the following types. The last column is $\dim\ker A$. It is also the dimension of the space of rest states and of the space of invariant linear functions. For every coupling a rest world is determined by any single coordinate layer.

| Type | Definition | Number | $\operatorname{ord}T$ | $\dim\ker A$ |
| --- | --- | ---: | ---: | ---: |
| Zero-even | $M_0'=0$, three even permutations | 7 | $2N$ | $3N^2$ |
| Zero-mixed | $M_0'=0$; $S$ on one axis, the same transposition on the two others | 9 | $4N$ | $3N^2$ |
| Nil | $M_0'\ne0$, $M_0'^2=0$ (printed coupling) | 36 | $4N$ | $2N^2$ |
| Id | $M_0'=1$ | 16 | $6N$ | $N^2$ |
| Inv | $M_0'^2=1\ne M_0'$ | 36 | $6N$ | $N^2$ |
| Split | $M_0'$ has the characteristic polynomial $t(t+1)$, and the coupling is not of the next type | 72 | $6N$ | $2N^2$ |
| Split-0 | $S$ on two axes and a transposition on the third, or the same transposition on all axes | 12 | $6N$ | $3N^2$ |
| Ord3 | $M_0'$ has the characteristic polynomial $t^2+t+1$ | 28 | $10N$ | $N^2$ |

$A$ is nilpotent for the first three types only. The least $\nu$ with $A^\nu=0$ is $N$, $3N/2$ and $2N$. All Nil couplings have the Jordan types of Theorem A(1). On the cube the orders 4, 8, 12, 20 occur 7, 45, 136 and 28 times. No period of any coupling at any $N=2^k\ge1$ is divisible by 15.

**Directed distance.** Cell $c$ reads the cells $c+e_d$, so an influence travels from $s$ to $s-e_d$. For cells $s,c$ let $\delta_x,\delta_y,\delta_z\in\lbrace0,\dots,N-1\rbrace$ be the coordinates of $s-c$, and let $d(s\to c)=\delta_x+\delta_y+\delta_z$. For an operator $B$ on configurations, $(B)_{c,s}$ is the $3\times3$ block that sends the word at $s$ to its contribution at $c$. Let

$$
K(s)=\lbrace c: (A^e)_{c,s}\ne0\text{ for some }e\ge0\rbrace .
$$

**Theorem D (light cone).** Take any of the 216 couplings and a set $\Sigma$ of cells, the *sources*. Every other cell has the word 42 at tick 0 and the control 0 at every tick. By (2) this is the only way to keep the word 42 for ever. Compare two runs whose public states agree outside $\Sigma$ at tick 0. The public states, private words and controls of the sources are arbitrary and may differ between the runs.

1. If the public states of a cell $c$ differ at tick $t$, then $(A^e)_{c,s}\ne0$ for some $s\in\Sigma$ and some $e\le t$. In particular $c\in K(s)$ and $d(s\to c)\le t$.
2. If $c\in K(s)$, then $(A^e)_{c,s}\ne0$ for some $e < 2N$, and $d(s\to c)\le2N-1$. So the runs agree for ever at every cell that has directed distance at least $2N$ from all sources.
3. The bound in part 2 improves to $d(s\to c)\le N-1$ for the type Zero-even, and to $d(s\to c)\le3N/2-1$ for the type Zero-mixed if $N\ge2$. For every coupling $K(s)$ contains the $N^2$ cells $c$ for which $\delta_x,\delta_y,\delta_z$ have pairwise disjoint binary digits. If all three permutations are even, or all three are the same transposition, then $K(s)$ contains no other cells, and $d(s\to c)\le N-1$.
4. For the printed coupling and $N\ge2$ the bound of part 2 is attained. The block of $A^{2N-1}$ from $s$ to $c=s-(N-1,N-1,1)$ is $S(1+J)\ne0$, where $J$ is the matrix with all entries 1.
5. Let $s$ be the only source. The cells at which two such runs can differ at some tick are exactly the cells of $K(s)$.

**Theorem E (matrix couplings).** Let $D\ge1$, $m\ge1$, $N=2^k$, let $B_0,\dots,B_D\in M_m(\mathbb F_2)$ be arbitrary, and let $A=B_0+\sum_dB_dx_d$ act on configurations of words in $\mathbb F_2^m$ on $(\mathbb Z/N)^D$. Let $\chi$ be the characteristic polynomial of $M_0=B_0+\dots+B_D$. Then $\chi(A^N)=0$. If a block $(A^e)_{c,s}$ is not 0 for some $e\ge0$, it is not 0 for some $e < mN$, and $d(s\to c)\le mN-1$.

### 2.3 Remarks and examples

*Uniform worlds.* If $n_c=w$ for all cells, then $(An)_c=M_0w$. For the printed coupling $M_0b=(b_0+b_2,0,b_0+b_2)$. So the uniform worlds $p_c=n_c=w$ with $w=0,2,5,7$ are at rest for every $N$, and those with $w=1,3,4,6$ are not.

*A conserved parity.* Let $f(n)$ be the parity of the number of ones in all words $n_c$. Each of the four permutations in $A$ keeps this parity, so $f(An)=4f(n)=0$. By Lemma 4(1) the parity of the number of all lit public bits never changes in a silent world, for any of the 216 couplings. For the isolated cell this fails: $(0,1)\to(1,4)$ goes from one lit bit to two.

*The isolated cell* has $A=S$. This map is invertible, so there is no invariant linear function except 0. On $\lbrace0,j\rbrace$ the map $T$ has order 3, on $V_0$ it has order 5, and together order 15 (Section 5). In the coupled world $j$ is multiplied by $4=0$ and the order 3 disappears. Which odd part remains depends on $M_0'$ alone.

*The order of the third permutation matters.* With $\rho_L=S$ in place of $S^{-1}$ the coupling $(\sigma_{XY},\sigma_{YZ},S)$ has the type Inv. The order is $6N$ and there are $2^{N^2}$ rest states. On the cube these numbers are 12 and $2^4$.

*What Theorem D says for small $N$.* On the cube the greatest directed distance is 3, so part 2 excludes nothing. For $N=4$ it excludes 4 of the 64 cells. The set $K(s)$ itself is much smaller than the ball of radius $2N-1$ when $N$ is large. Its size for the printed coupling is 8, 44, 228, 1168, 5936 for $N=2,4,8,16,32$ (computed, Section 10).

## 3. The group ring

Let $D\ge1$ and $N=2^k$. The shifts $x_1,\dots,x_D$ of $(\mathbb Z/N)^D$ generate the ring

$$
R=\mathbb F_2[x_1,\dots,x_D]/(x_d^N-1)=\mathbb F_2[X_1,\dots,X_D]/(X_d^N),\qquad X_d=x_d+1,
$$

because $x_d^N-1=(x_d+1)^N$. It is a local ring with the maximal ideal $\mathfrak m=(X_1,\dots,X_D)$. Let $\varepsilon:R\to\mathbb F_2$ be the ring homomorphism with $\varepsilon(x_d)=1$. Then $\ker\varepsilon=\mathfrak m$. Let $\delta_0$ be the function on the cells that is 1 at the cell 0 and 0 elsewhere. The functions from the cells to $\mathbb F_2$ form a free $R$-module with the basis $\delta_0$, since $x^a\delta_0=\delta_{-a}$. So configurations of words in $\mathbb F_2^m$ form the module $R^m$, translation-invariant linear maps with nearest-neighbour or any other range are matrices in $M_m(R)$, and $\varepsilon$ applied to a configuration $n$ gives $\sum_cn_c$.

**Lemma 1.** (a) $r^N=\varepsilon(r)$ for all $r\in R$. If $F$ is a field of characteristic 2, then $r^N=0$ for every $r$ in the ideal of $F[X_1,\dots,X_D]/(X_d^N)$ generated by the $X_d$. (b) Let $C\in M_q(R)$ and let $\chi$ be the characteristic polynomial of $\varepsilon(C)$. Then $\chi(C^N)=0$.

*Proof.* (a) Taking $N$-th powers is additive in commutative rings of characteristic 2. For $r=\sum_dX_dr_d$ this gives $r^N=\sum_dX_d^Nr_d^N=0$. Every element of $R$ is $\varepsilon(r)$ plus an element of $\mathfrak m$.

(b) Let $\sum_ic_it^i\in R[t]$ be the characteristic polynomial of $C$. By the theorem of Cayley and Hamilton $\sum_ic_iC^i=0$. This is an equation in the commutative ring generated by $R$ and $C$. Its $N$-th power is $\sum_i\varepsilon(c_i)C^{iN}=0$ by (a), and $\chi=\sum_i\varepsilon(c_i)t^i$. ∎

**Lemma 2.** Let $F$ be a field of characteristic 2 and $C=F[X_1,\dots,X_D]/(X_d^N)$. Let $\delta\in C$ be given by a polynomial with constant term 0 and a linear part that is not 0. Then multiplication by $\delta$ on $C$ has exactly $N^{D-1}$ Jordan blocks, all of size $N$. So $\dim_F\ker\delta^r=N^{D-1}\min(r,N)$.

*Proof.* Let $U_1,\dots,U_D$ be linearly independent linear forms. By Lemma 1(a) $U_d^N=0$, so $X_d\mapsto U_d$ defines an endomorphism of $C$, and the inverse linear substitution gives its inverse. After such a change of variables $\delta=X_D+q$, where every monomial of $q$ has degree at least 2. Modulo $\delta C$ a monomial that contains $X_D$ is a combination of monomials of larger degree: replace one factor $X_D$ by $q$. There are only finitely many degrees. So by descending induction on the degree $C/\delta C$ is spanned by the monomials in $X_1,\dots,X_{D-1}$, and $\dim C/\delta C\le N^{D-1}$. Hence there are at most $N^{D-1}$ Jordan blocks. By Lemma 1(a) $\delta^N=0$, so their sizes are at most $N$. The sizes add up to $N^D$. Therefore equality holds everywhere. ∎

**Lemma 3.** Let $A'\in M_2(R)$ have an entry that is a unit. Then $\ker A'$ is isomorphic to $\ker(\det A')\subseteq R$ as an $R$-module.

*Proof.* After exchanging rows and columns the entry $u$ in the position $(1,1)$ is a unit. Row and column operations transform $A'$ into the diagonal matrix with the entries $u$ and $u^{-1}\det A'$. ∎

**Splitting.** Every permutation of coordinates fixes $j$ and preserves $V_0$, and $\mathbb F_2^3=\langle j\rangle\oplus V_0$. So the configurations of 3-bit words split as $Rj\oplus(R\otimes V_0)$, and

$$
A=W\oplus A',\qquad W=1+x+y+z=X+Y+Z,\qquad A'=M_0'+P_x'X+P_y'Y+P_z'Z. \tag{4}
$$

Here $X=x+1$, $Y=y+1$, $Z=z+1$, and a prime denotes the restriction to $V_0$. By Lemma 2, $W$ has $N^2$ Jordan blocks of size $N$. $T$ splits accordingly into $T_j$ and $T'$.

## 4. Second-order maps in characteristic 2

Let $V$ be a finite-dimensional vector space over $\mathbb F_2$, $A$ a linear map of $V$, and $T(p,n)=(n,p+An)$ on $V\oplus V$. Then $T^{-1}(p,n)=(n+Ap,p)$. Let $\hat A(p,n)=(Ap,An)$. It commutes with $T$, and $T+T^{-1}=\hat A$. So $(T+1)^2=T^2+1=\hat AT$, and by repeated squaring

$$
(T+1)^{2^i}=\hat A^{2^{i-1}}\,T^{2^{i-1}}\qquad(i\ge1). \tag{5}
$$

**Lemma 4.**

1. $Tv=v$ if and only if $v=(n,n)$ with $An=0$. The linear functions with $\varphi\circ T=\varphi$ are $\varphi(p,n)=f(p)+f(n)$ with $f\circ A=0$. Both spaces have the dimension of $\ker A$.
2. Let $A$ be nilpotent. Then all periods are powers of 2. A state $(p,n)$ that is not fixed has as its period the least $2^i$, $i\ge1$, with $A^{2^{i-1}}p=A^{2^{i-1}}n=0$. If $V\ne0$ and $a\ge0$ is the least number with $A^{2^a}=0$, then $\operatorname{ord}T=2^{a+1}$.
3. Let $A$ be nilpotent with Jordan blocks of sizes $b_1,\dots,b_r$. Then $T$ has the Jordan blocks $J_{2b_1}(1),\dots,J_{2b_r}(1)$. For $m\ge1$, $\ker(T^m-1)=\ker(T+1)^{m_2}$, and its dimension is $\sum_i\min(m_2,2b_i)$.

*Proof.* 1. The first claim is clear. Write $\varphi(p,n)=g(p)+f(n)$. Then $\varphi(T(p,n))=f(p)+g(n)+f(An)$. This equals $\varphi(p,n)$ for all $p,n$ if and only if $f=g$ and $f\circ A=0$. The maps $A$ and its transpose have kernels of the same dimension.

2. By (5), $T+1$ is nilpotent, so $T^{2^i}=1+(T+1)^{2^i}=1$ for large $i$. For $i\ge1$, $T^{2^i}v=v$ means $(T+1)^{2^i}v=0$, and by (5) this means $\hat A^{2^{i-1}}v=0$, because $T$ is invertible. This gives the periods. For all $v$ at once it gives the order. Note that $T\ne1$ if $V\ne0$.

3. $V$ is a direct sum of $A$-invariant subspaces $V_i$ on which $A$ is one Jordan block of size $b_i$. $T$ preserves $V_i\oplus V_i$. By part 1, $\ker(T+1)$ has dimension 1 there. So $T+1$ is a single nilpotent block of size $2b_i$. For the last claim write $m=m_2o$ with $o$ odd and $U=T^{m_2}$. Then $T^m-1=(U-1)(1+U+\dots+U^{o-1})$. The second factor is $o\cdot1=1$ plus a nilpotent map, so it is invertible. And $U-1=(T+1)^{m_2}$. ∎

**Lemma 5.** Let $Q\in\mathbb F_2[\lambda]$ be the characteristic polynomial of an invertible matrix $\varepsilon(C)$ with $C\in GL_r(R)$, and let $o$ be the least number with $\lambda^o\equiv1$ modulo $Q$. Then $C^{No}=1$. For $C=T'$ as in Section 3, $Q(\lambda)=\lambda^2\chi(\lambda+\lambda^{-1})$, where $\chi$ is the characteristic polynomial of $M_0'$, and

| $\chi(t)$ | $Q(\lambda)$ | $o$ |
| --- | --- | ---: |
| $t^2$ | $(\lambda+1)^4$ | 4 |
| $(t+1)^2$ | $(\lambda^2+\lambda+1)^2$ | 6 |
| $t(t+1)$ | $(\lambda+1)^2(\lambda^2+\lambda+1)$ | 6 |
| $t^2+t+1$ | $\lambda^4+\lambda^3+\lambda^2+\lambda+1$ | 5 |

*Proof.* By Lemma 1(b), $Q(C^N)=0$. So $\lambda\mapsto C^N$ defines a homomorphism from $\mathbb F_2[\lambda]/(Q)$, and $\lambda^o=1$ gives $C^{No}=1$. The determinant of $\lambda+T_0'$ with $T_0'(p,n)=(n,p+M_0'n)$ is $\det(\lambda^2+\lambda M_0'+1)=\lambda^2\det(\lambda+\lambda^{-1}+M_0')$. In the table, $(\lambda+1)^4=\lambda^4+1$. The polynomial $\lambda^2+\lambda+1$ divides $\lambda^3+1$, so its square divides $\lambda^6+1$, and so does the third polynomial. In both cases 2 and 3 are not enough. The last polynomial divides $\lambda^5+1$. ∎

## 5. The general law: proof of Theorem B

**Nilpotence of the augmentation ideal.** This is classical. A short proof by induction on $\lvert G\rvert$ shows $\mathfrak d^{\lvert G\rvert}=0$. For the trivial group $\mathfrak d=0$. Otherwise let $z$ be a central element of order 2 and $L=\lvert G\rvert/2$. The image of $\mathfrak d^L$ in $\mathbb F_2[G/\langle z\rangle]$ is 0 by induction. So $\mathfrak d^L$ lies in the kernel $(z+1)\mathbb F_2[G]$ of the map between the group rings. Since $z+1$ is central and $(z+1)^2=z^2+1=0$, the square of this kernel is 0. Hence $\mathfrak d^{2L}=0$.

**The orders.** Let $C\in GL_r(\mathbb F_2[G])$, let $C_0\in GL_r(\mathbb F_2)$ be its image under $\sum a_gg\mapsto\sum a_g$, and let $q=\operatorname{ord}C_0$. Since $C\mapsto C_0$ is a homomorphism, $q\mid\operatorname{ord}C$. Moreover $C^q=1+E$ with all entries of $E$ in $\mathfrak d$. If $\mathfrak d^{2^c}=0$, then $E^{2^c}=0$ and $C^{q2^c}=(1+E)^{2^c}=1+E^{2^c}=1$.

For $g\in G$ let $(\varrho_gn)_i=n_{ig}$. Then $\varrho_g\varrho_h=\varrho_{gh}$. So $M_{2m}(\mathbb F_2[G])$ acts on pairs $(p,n)$ of configurations, and $T$ is the action of

$$
C=\begin{pmatrix}0&1\\1&\sum_gB_gg\end{pmatrix}.
$$

The action is faithful: $\sum_gC_g\varrho_g$ applied to the configuration with the word $v$ at the unit element and 0 elsewhere has the word $C_gv$ at $g^{-1}$. The image of $C$ is $C_0=T_0$. This proves the divisibilities.

**The case $M_0j=0$.** Over the algebraic closure of $\mathbb F_2$ write $T_0$ as the product of a semisimple and a unipotent matrix that commute. The order of the unipotent factor is a power of 2. The order of the semisimple factor is odd, and it is the least common multiple of the orders of the eigenvalues. As in Lemma 5 the characteristic polynomial of $T_0$ is $\lambda^3\chi_{M_0}(\lambda+\lambda^{-1})$. So its eigenvalues are the $\lambda$ with $\lambda+\lambda^{-1}=\mu$ for eigenvalues $\mu$ of $M_0$. If $\mu=0$, then $\lambda=1$. If $\mu=1$, then $\lambda^2+\lambda+1=0$ and $\lambda$ has order 3. If $\mu^2+\mu+1=0$, then

$$
0=(\lambda+\lambda^{-1})^2+(\lambda+\lambda^{-1})+1=\lambda^{-2}(\lambda^4+\lambda^3+\lambda^2+\lambda+1),
$$

and $\lambda$ has order 5. Since $M_0j=0$, the characteristic polynomial of $M_0$ is $tc(t)$ with $c$ of degree 2 over $\mathbb F_2$. So $c$ is one of $t^2$, $t(t+1)$, $(t+1)^2$, $t^2+t+1$, and the odd part is 1, 3, 3 or 5.

The isolated cell has $M_0=S$ with the eigenvalues 1 (on $j$) and the two roots of $t^2+t+1$ (on $V_0$). $S$ is diagonalisable over $\mathbb F_4$ and no eigenvalue is 0, so $T$ has six different eigenvalues and the order $\operatorname{lcm}(3,5)=15$.

**The example for $\mathbb Z/3$.** Let $(xn)_i=n_{i+1}$. Then $An=(n^{(1)},n^{(2)},(1+x)n^{(0)})$, where $n^{(k)}$ is the $k$-th coordinate, and $A^3=1+x$. The ring $\mathbb F_2[x]/(x^3-1)$ is $\mathbb F_2\times\mathbb F_4$, with $x\mapsto1$ and $x\mapsto\omega$, where $\omega^2+\omega+1=0$. For $x=1$ the map $A=M_0$ is one nilpotent block of size 3, so $T_0$ has order 8 by Lemma 4(2).

For $x=\omega$ the eigenvalues $\mu$ of $A$ satisfy $\mu^3=1+\omega=\omega^2$. They are three different elements of order 9. The equation $\lambda+\lambda^{-1}=\mu$ has two different solutions for each, because $\mu\ne0$. So $T$ is diagonalisable on this part, and its order is the least common multiple of the orders of the $\lambda$. These are all 63:

- *$\lambda^{63}=1$.* Put $\lambda=\mu\kappa$. Then $\kappa^2+\kappa+\mu^{-2}=0$. This has solutions in $\mathbb F_{64}$ if and only if the trace of $\mu^{-2}$ from $\mathbb F_{64}$ to $\mathbb F_2$ is 0. The element $\mu^{-2}$ has order 9 and is a root of $t^6+t^3+1$, which is irreducible because 2 has order 6 modulo 9. The coefficient of $t^5$ is 0, so the trace is 0.
- *$\lambda^9\ne1$.* Otherwise $\lambda^8=\lambda^{-1}$ and $\mu^8=\lambda^8+\lambda^{-8}=\mu$. So $\mu^7=1$, which contradicts the order 9.
- *$\lambda^{21}\ne1$.* Otherwise $\lambda=\zeta\eta$ with $\zeta^3=\eta^7=1$. If $\zeta=1$, then $\mu\in\mathbb F_8$ and $\mu^7=1$, a contradiction. If $\zeta\ne1$, exchange $\lambda$ and $\lambda^{-1}$ if necessary, so that $\zeta=\omega$. Then $\mu=\omega(\eta+\eta^{-1})+\eta^{-1}$ and $\mu^3=\lambda^3+\lambda^{-3}+\mu$, that is, $\mu=\mu^3+\eta^3+\eta^{-3}$. Here $\mu^3$ is $\omega$ or $\omega+1$, and $1,\omega$ are linearly independent over $\mathbb F_8$. Comparing the coefficients of $\omega$ gives $\eta+\eta^{-1}=1$. So $\eta$ has order 3, a contradiction.

Hence $\operatorname{ord}T=\operatorname{lcm}(8,63)=504$. ∎

## 6. The printed coupling: proof of Theorem A

**Lemma 6.** Let $M_0'\ne0$, $M_0'^2=0$, and let the linear part of $\det A'$ be different from 0. Then $A'$ has exactly $N^2$ Jordan blocks, all of size $2N$. If $N\ge2$ and $\sum_cn'_c\ne0$ for a configuration $n'$ of words in $V_0$, then $A'^Nn'\ne0$.

*Proof.* The characteristic polynomial of $M_0'$ is $t^2$. By Lemma 1(b) $A'^{2N}=0$, so the blocks have sizes at most $2N$. As $M_0'\ne0$, some entry of $A'$ is a unit. The constant term of $\det A'$ is $\det M_0'=0$. By Lemmas 3 and 2 with $D=3$, $\dim\ker A'=\dim\ker(\det A')=N^2$. So there are $N^2$ blocks. Their sizes add up to $2N^3$, so all of them are $2N$.

It follows that $\ker A'^N$ is the image of $A'^N$. If $N\ge2$, then $\varepsilon(A'^N)=M_0'^N=0$. So all entries of $A'^N$ lie in $\mathfrak m$, and $\varepsilon(n')=0$ for every $n'$ in the image. Since $\varepsilon(n')=\sum_cn'_c$, this is the second claim. ∎

In the basis $3,6$ of $V_0$ the matrices of $S,\sigma_{XY},\sigma_{YZ},\rho_L$ are

$$
\begin{pmatrix}1&1\\1&0\end{pmatrix},\quad\begin{pmatrix}1&1\\0&1\end{pmatrix},\quad\begin{pmatrix}1&0\\1&1\end{pmatrix},\quad\begin{pmatrix}0&1\\1&1\end{pmatrix}.
$$

So for the printed coupling

$$
A'=\begin{pmatrix}1+X+Y&1+X+Z\\1+Y+Z&1+X+Y+Z\end{pmatrix},\qquad \det A'=X+Y+Z+X^2+Y^2+Z^2+XY,\qquad M_0'=\begin{pmatrix}1&1\\1&1\end{pmatrix}.
$$

Lemma 6 applies.

*Part 1.* $W$ has $N^2$ blocks $J_N$ and $A'$ has $N^2$ blocks $J_{2N}$. Lemma 4(3) gives the blocks of $T$ and the number of solutions of $T^mv=v$, and hence $\operatorname{ord}T=4N$.

*Parts 3 and 4* and the description of the rest worlds in part 2 follow from Lemma 4 with $\dim\ker A=2N^2$. By (5), $(T+1)^{2N}=\hat A^NT^N$. All periods divide $4N$, so a state has period $4N$ if and only if $\hat A^N(p,n)\ne0$.

*Part 5.* Write $n=n_jj+n'$ with $n'$ in $R\otimes V_0$. Since $W^N=0$, $A^Nn=A'^Nn'$. The word $\sum_cn_c$ is $\sum_cn'_c$ or $j+\sum_cn'_c$. So it lies outside $\lbrace0,j\rbrace$ if and only if $\sum_cn'_c\ne0$, and then $A^Nn\ne0$ by Lemma 6. The same holds for $p$. For a single lit bit the sum is $1$, $2$ or $4$.

*Layers.* The equation $(An)_c=0$ determines $n_{c+e_d}$ from the layer through $c$ orthogonal to $e_d$, because $P_d$ is invertible. So a rest world is determined by any one layer. This argument holds for every coupling. For $d=z$ and the printed coupling, $P_z^{-1}=S$ and

$$
n_{c+e_z}=S\bigl(Sn_c+\sigma_{XY}n_{c+e_x}+\sigma_{YZ}n_{c+e_y}\bigr).
$$

This defines $L$ on configurations of 3-bit words on $(\mathbb Z/N)^2$, that is, on $R_2^3$ with $R_2=\mathbb F_2[X,Y]/(X^N,Y^N)$. Rest worlds correspond to the layers with $L^N\ell=\ell$. On $j$ the map $L$ is multiplication by $1+x+y=1+X+Y$, and its $N$-th power is 1 by Lemma 1(a). On $V_0$ it is

$$
L'=\begin{pmatrix}1+X&Y\\1+X+Y&X\end{pmatrix},\qquad\varepsilon(L')=\begin{pmatrix}1&0\\1&0\end{pmatrix}.
$$

The characteristic polynomial of $\varepsilon(L')$ is $t^2+t$. So $L'^{2N}=L'^N$ by Lemma 1(b), and $L^N$ is idempotent. The image of an idempotent is the set of its fixed points, so its rank is $\dim\ker(L^N-1)=\dim\ker A=2N^2$. ∎

For the cube, $A$ has four blocks $J_2$ and four blocks $J_4$, which gives the ranks and the numbers of fixed states stated after the theorem.

## 7. All couplings: proof of Theorem C

### 7.1 $V_0$ as the field with four elements

On $V_0$ the map $S$ satisfies $S^2+S+1=0$. So $V_0$ is a one-dimensional vector space over $\mathbb F_4=\lbrace0,1,\omega,\omega^2\rbrace$, where $S$ acts as $\omega$. Fix a transposition and a nonzero word $v_0\in V_0$ that it fixes, for example $\sigma_{XY}$ and $v_0=3$. Identify $V_0$ with $\mathbb F_4$ by $c\mapsto cv_0$. Since transpositions $\tau$ satisfy $\tau S=S^{-1}\tau$, the chosen one becomes the conjugation $\psi(c)=\bar c=c^2$. The other two are $\omega\psi$ and $\omega^2\psi$. So on $V_0$:

- the even permutations are the multiplications by $c\in\mathbb F_4^\times=\lbrace1,\omega,\omega^2\rbrace$;
- the transpositions are $b\psi$ with $b\in\mathbb F_4^\times$.

Every $\mathbb F_2$-linear map of $V_0$ is $\alpha+\beta\psi$ with unique $\alpha,\beta\in\mathbb F_4$, because $c\mapsto\alpha c+\beta\bar c$ is 0 only for $\alpha=\beta=0$ and there are 16 such maps. From $\psi\alpha=\bar\alpha\psi$ one gets $(\alpha+\beta\psi)(\bar\alpha+\beta\psi)=\alpha\bar\alpha+\beta\bar\beta$. Therefore

$$
\operatorname{tr}(\alpha+\beta\psi)=\alpha+\bar\alpha,\qquad\det(\alpha+\beta\psi)=\alpha\bar\alpha+\beta\bar\beta,\qquad\operatorname{adj}(\alpha+\beta\psi)=\bar\alpha+\beta\psi. \tag{6}
$$

(For $\beta\ne0$ the map $\beta\psi$ is an involution different from 1. So its trace is 0, and the trace formula follows. The adjugate is the trace plus the map.)

For a coupling let the even permutations be $c_d$ and the transpositions $b_d\psi$. Then $M_0'=\alpha+\beta\psi$ with $\alpha=\omega+\sum_{\text{even}}c_d$ and $\beta=\sum_{\text{odd}}b_d$. By (6) the characteristic polynomial of $M_0'$ is $t^2$ or $(t+1)^2$ or has the linear term $t$ according to $\alpha$ and $\beta$:

| | $\beta=0$ | $\beta\ne0$ |
| --- | --- | --- |
| $\alpha=0$ | Zero ($M_0'=0$) | Inv |
| $\alpha=1$ | Id | Nil |
| $\alpha\in\lbrace\omega,\omega^2\rbrace$ | Ord3 | $t(t+1)$ |

### 7.2 The numbers

Let $f_i(v)$ be the number of ways to write $v$ as an ordered sum of $i$ elements of $\mathbb F_4^\times$. Then $(f_i(0),f_i(v))$ for $v\ne0$ is $(1,0)$, $(0,1)$, $(3,2)$, $(6,7)$ for $i=0,1,2,3$. With $k$ transpositions the pair $(\alpha,\beta)$ occurs for $\binom3kf_{3-k}(\alpha+\omega)f_k(\beta)$ couplings. Summing over the pairs of each type gives

| Type | $k=0$ | $k=1$ | $k=2$ | $k=3$ | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Zero | 7 | 0 | 9 | 0 | 16 |
| Id | 7 | 0 | 9 | 0 | 16 |
| Inv | 0 | 18 | 18 | 0 | 36 |
| Nil | 0 | 18 | 18 | 0 | 36 |
| Ord3 | 13 | 0 | 9 | 6 | 28 |
| $t(t+1)$ | 0 | 45 | 18 | 21 | 84 |

For Zero with $k=2$, $\alpha=0$ means that the even permutation is $\omega=S$, and $\beta=0$ means that the two transpositions are equal. So these 9 couplings are Zero-mixed as described in the theorem, and the 7 others are Zero-even.

### 7.3 The linear part of the determinant

For $2\times2$ matrices $\det(M_0'+B)=\det M_0'+\operatorname{tr}(\operatorname{adj}(M_0')B)+\det B$. So the linear part of $\det A'$ is

$$
\ell=\sum_d\operatorname{tr}\bigl(\operatorname{adj}(M_0')P_d'\bigr)X_d,\qquad
\operatorname{tr}\bigl(\operatorname{adj}(M_0')P_d'\bigr)=\begin{cases}\bar\alpha c_d+\alpha\bar c_d&P_d\text{ even},\\ \beta\bar b_d+\bar\beta b_d&P_d\text{ odd}.\end{cases} \tag{7}
$$

*Nil.* Here $\alpha=1$, so $\operatorname{adj}(M_0')=M_0'$ by (6). The coefficients of $\ell$ add up to $\operatorname{tr}(M_0'(M_0'+S'))=\operatorname{tr}(M_0'^2)+\operatorname{tr}(M_0'S')=0+(\omega+\bar\omega)=1$. So $\ell\ne0$.

*Characteristic polynomial $t(t+1)$.* Here $\alpha\in\lbrace\omega,\omega^2\rbrace$ and $\beta\ne0$. An element $r\in\mathbb F_4^\times$ satisfies $r+\bar r=0$ only for $r=1$. So $\ell=0$ if and only if $c_d=\alpha$ for all even and $b_d=\beta$ for all odd permutations. Let $k$ be the number of transpositions. Then $\beta=k\beta$, so $k$ is odd, and $\alpha=\omega+(3-k)\alpha=\omega$. For $k=1$ this is $S$ on two axes and any transposition on the third, 9 couplings. For $k=3$ it is the same transposition on all axes, 3 couplings. Conversely these couplings satisfy the conditions. So Split-0 consists of the 12 couplings with $\ell=0$, and Split of the 72 with $\ell\ne0$.

For Split-0 the constant and the linear term of $\det A'$ are 0. The rest is $\det(\sum_dP_d'X_d)=\sum_dX_d^2+\sum_{d < e}\operatorname{tr}(\operatorname{adj}(P_d')P_e')X_dX_e$. If $P_d=P_e$, the trace is $2\det P_d'=0$. If one of them is $S$ and the other a transposition, $\operatorname{adj}(P_d')P_e'$ has the form $r\psi$ and the trace is 0. So $\det A'=X^2+Y^2+Z^2=W^2$.

### 7.4 Orders and kernels

$\operatorname{ord}T=\operatorname{lcm}(\operatorname{ord}T_j,\operatorname{ord}T')$ and $\dim\ker A=N^2+\dim\ker A'$. By Lemma 4(2), $\operatorname{ord}T_j=2N$, since all blocks of $W$ have size $N$. By Lemma 4(1), $\dim\ker A$ is the dimension of the other two spaces.

*Id, Inv, Split, Split-0, Ord3.* $M_0'$ has the eigenvalue 1, or for Ord3 the eigenvalue $\omega$. By Section 5, 3 or 5 divides $\operatorname{ord}T_0'$, which divides $\operatorname{ord}T'$. By Lemma 5, $\operatorname{ord}T'$ divides $6N$ or $5N$. With $\operatorname{ord}T_j=2N$ this gives $\operatorname{ord}T=6N$ or $10N$.

For Id, Inv and Ord3, $\det A'$ is a unit and $\ker A'=0$. For the other two $\ker A'\cong\ker(\det A')$ by Lemma 3. If $\ell\ne0$, its dimension is $N^2$ by Lemma 2. For Split-0 it is $\dim\ker W^2=2N^2$, again by Lemma 2, because $N\ge2$.

*Nil.* Since $\ell\ne0$, Lemma 6 applies. $A'$ has $N^2$ blocks $J_{2N}$, the least $\nu$ is $2N$, and $\operatorname{ord}T=4N$. Theorem A(4) and A(5) hold for all these couplings with the same proof.

*Zero-even.* On $R\otimes\mathbb F_4$ the map $A'$ is multiplication by $c_xX+c_yY+c_zZ$ with coefficients in $\mathbb F_4^\times$. By Lemma 2 over $F=\mathbb F_4$ it has $N^2$ blocks $J_N$ over $\mathbb F_4$, which are $2N^2$ blocks $J_N$ over $\mathbb F_2$. So $A$ has $3N^2$ blocks $J_N$, the least $\nu$ is $N$, and $\operatorname{ord}T=2N$.

*Zero-mixed.* Let $X$ belong to the axis with $S$, and let $Y'$ be the sum of the two other variables. Choose the identification of Section 7.1 with the transposition of the coupling. Then $A'=\omega X+\psi Y'$. Put $U=X+Y'$.

*Kernel.* Write an element of $R\otimes\mathbb F_4$ as $a+\omega b$ with $a,b\in R$. As $\omega(a+\omega b)=b+\omega(a+b)$ and $\psi(a+\omega b)=(a+b)+\omega b$,

$$
A'(a+\omega b)=(Y'a+Ub)+\omega(Xa+Ub).
$$

So $A'(a+\omega b)=0$ means $Ua=0$ and $Xa=Ub$. After a linear change of variables $U$ is a variable. So $Ua=0$ means $a=U^{N-1}a'$, and these $a$ form a space of dimension $N^2$. Since $N\ge2$, $Xa=U\cdot XU^{N-2}a'$. So for every such $a$ there are solutions $b$, and they form a coset of $\ker U$, which has dimension $N^2$. Hence $\dim\ker A'=2N^2$.

*Nilpotence index.* By (6) $\operatorname{tr}A'=X$, and $\det A'=X^2+Y'^2=U^2$, because the mixed term is $\operatorname{tr}(\omega^{2}\psi)=0$. So $A'^2=XA'+U^2$. By induction on $i$

$$
A'^{2^i}=X^{2^i-1}A'+\sum_{h=1}^{i}X^{2^i-2^h}U^{2^h}. \tag{8}
$$

*$A'^{3N/2}=0$.* For $N=2$, $U^2=X^2=0$, so $A'^2=XA'$ and $A'^3=X^2A'+XU^2=0$. Let $N=2^k\ge4$. Multiply (8) for $i=k$, where the term with $h=k$ vanishes, by (8) for $i=k-1$. The product of the first terms contains $X^{3N/2-2}=0$. A product of a first term and a term of the sum is 0 unless $h=k-1$. In this case both mixed products are $X^{N-1}U^{N/2}A'$, and they cancel. In the product of the two sums the term with the exponents $h,h'$ is $X^{3N/2-2^h-2^{h'}}U^{2^h+2^{h'}}$. It is 0 unless $N/2 < 2^h+2^{h'} < N$, that is, unless exactly one of $h,h'$ is $k-1$. These terms cancel in pairs under $h\leftrightarrow h'$.

*$A'^{3N/2-1}\ne0$.* For $N=2$, $A'^2=XA'=\psi XY'\ne0$. Let $N\ge4$. Write $A'^r=p_r+q_rA'$ with $p_r,q_r\in R$. From $A'^2=XA'+U^2$ we get $p_{r+1}=U^2q_r$ and $q_{r+1}=p_r+Xq_r$, with $q_1=1$ and $q_2=X$. By induction $q_r=\sum_h\binom{r-1-h}hX^{r-1-2h}U^{2h}$. So

$$
p_r=\sum_h\binom{r-2-h}hX^{r-2-2h}U^{2h+2}.
$$

For $r=3N/2-1$ and $h=N/2-2$ the coefficient is $\binom{N-1}{N/2-2}$. It is odd, because all binary digits of $N-1$ are 1. The monomial is $X^{N/2+1}U^{N-2}$. It is not 0, since $N/2+1\le N-1$. So $p_r\ne0$. If $A'^r=0$, then $p_r+q_r(\omega X+\psi Y')=0$. Since $1,\omega,\psi,\omega\psi$ are a basis of the linear maps of $V_0$, this would imply $p_r=0$, a contradiction.

So the least $\nu$ for $A$ is $\max(N,3N/2)=3N/2$. The least power of 2 that is at least $3N/2$ is $2N$, and $\operatorname{ord}T=4N$ by Lemma 4(2).

*The cube and 15.* For $N=2$ the orders are 4 (7 couplings), 8 ($9+36$), 12 ($16+36+72+12$) and 20 (28). For $N\ge2$ no order in the table is divisible by 15. For $N=1$, and in general, this is also contained in Theorem B, because $M_0j=4j=0$. ∎

## 8. The light cone: proof of Theorems D and E

**Blocks and distance.** Let $A=B_0+\sum_dB_dx_d$ as in Theorem E. Expand $A^e$. A product with $a_d$ factors $B_dx_d$ and $e-\sum a_d$ factors $B_0$ sends the word at $s$ to the cell $c$ with $s-c\equiv(a_1,\dots,a_D)$ modulo $N$. Then $a_d\ge\delta_d$ and

$$
(A^e)_{c,s}\ne0\implies d(s\to c)\le\sum_da_d\le e. \tag{9}
$$

**Theorem E.** $\chi(A^N)=0$ is Lemma 1(b). $\chi$ has degree $m$, so $A^{mN}$ is a linear combination over $\mathbb F_2$ of $A^{iN}$ with $0\le i < m$. By induction every power of $A$ is a combination of the $A^e$ with $e < mN$. If a block is 0 for all $e < mN$, it is therefore 0 for all $e$. The bound for the distance follows from (9).

**Theorem D(1).** Consider one run. Outside $\Sigma$ all private words are 42 at all ticks. For $s\in\Sigma$ let $f_s(t)=F_3(n_s(t),u_s(t))+Sn_s(t)$. By (1) and (3) the public state $w(t)=(p(t),n(t))$ satisfies

$$
w(t+1)=Tw(t)+\Bigl(0,\sum_{s\in\Sigma}f_s(t)\delta_s\Bigr),
$$

where $\delta_s$ is 1 at $s$ and 0 elsewhere. So the difference $w^\ast$ of two runs is

$$
w^\ast(t)=T^tw^\ast(0)+\sum_{r=0}^{t-1}T^{t-1-r}F(r),
$$

where $w^\ast(0)$ and all $F(r)$ are 0 outside $\Sigma$. The four blocks of $T^i$ with respect to $(p,n)$ are polynomials in $A$ of degree at most $i$. If $w^\ast(t)$ is not 0 at $c$, some $(A^e)_{c,s}$ with $e\le t$ and $s\in\Sigma$ is not 0, and (9) gives $d(s\to c)\le t$.

**Theorem D(2).** By (4), $(A^e)_{c,s}$ is the direct sum of the corresponding blocks of $W^e$ and $A'^e$. Theorem E applies to $W$ with $m=1$ and to $A'$ with $m=2$. If $(A^e)_{c,s}\ne0$ for some $e$, one of the two summands is not 0 for some $e < 2N$.

**Theorem D(3).** If $A^\nu=0$, only $e < \nu$ can occur, and (9) gives $d(s\to c)\le\nu-1$. Theorem C gives $\nu$ for $N\ge2$. For Zero-even and $N=1$ there is only one cell.

*The bit-disjoint cells.* Let $e < N$. The coefficient of $x^ay^bz^c$ in $W^e=(1+x+y+z)^e$ is the multinomial coefficient $\frac{e!}{a!b!c!(e-a-b-c)!}$. No exponent reaches $N$, so different triples belong to different cells. By Lucas' theorem the coefficient is odd if and only if the binary digits of $a$, $b$, $c$ and $e-a-b-c$ are pairwise disjoint. If $a,b,c < N$ have pairwise disjoint digits, take $e=a+b+c$. This is less than $N$, because $N$ is a power of 2. So the cell $s-(a,b,c)$ belongs to $K(s)$ for every coupling. There are $4^k=N^2$ such triples, since each binary place belongs to $a$, to $b$, to $c$ or to none.

*Three even permutations.* As $W^N=0$, $W^e$ reaches only such cells. $A'$ is multiplication by $\omega+c_xx+c_yy+c_zz$ in the commutative ring $R\otimes\mathbb F_4$. For $e < N$ the coefficients of $A'^e$ are the multinomial coefficients times elements of $\mathbb F_4^\times$, so they are not 0 only for triples with pairwise disjoint digits. Since $x^N=y^N=z^N=1$, $A'^N=\omega^N+c_x^N+c_y^N+c_z^N$ is an element $\gamma$ of $\mathbb F_4$. So $A'^{N+e}=\gamma A'^e$ reaches no further cells.

*One transposition $P$ on all axes.* $A=S+P(x+y+z)$. So $A^e$ is a sum of terms $C_i(x+y+z)^i$ with matrices $C_i$. Since $(x+y+z)^N=1+1+1=1$, one may take $i < N$. The coefficient of $x^ay^bz^c$ in $(x+y+z)^i$, where $a+b+c=i$, is odd if and only if $a,b,c$ have pairwise disjoint digits.

In all these cases $d(s\to c)=a+b+c\le N-1$.

**Theorem D(4).** Let $N\ge2$ and $s-c=(N-1,N-1,1)$, so $d(s\to c)=2N-1$. By (9) only products of $2N-1$ shift factors contribute to $(A^{2N-1})_{c,s}$, with the exponents exactly $N-1$, $N-1$, $1$. So the block is the coefficient of $x^{N-1}y^{N-1}z$ in $H^{2N-1}$, where $H=\sigma_{XY}x+\sigma_{YZ}y+\rho_Lz$ is a matrix over the polynomial ring $\mathbb F_2[x,y,z]$.

*On $j$* it is $\frac{(2N-1)!}{(N-1)!^2}=(2N-1)\binom{2N-2}{N-1}$, which is even, because $\binom{2i}i=2\binom{2i-1}{i}$ for $i\ge1$.

*On $V_0$* the matrix of $H$ is

$$
H'=\begin{pmatrix}x+y&x+z\\y+z&x+y+z\end{pmatrix}.
$$

It has the trace $z$ and the determinant $q_0+z^2$ with $q_0=x^2+xy+y^2$. Write $H'=H_0+z\rho'$, where $H_0$ is the value at $z=0$ and $\rho'$ is the matrix of $\rho_L$. Then $H_0^2=q_0$ and $H'^2=zH'+q_0+z^2$. Since $N-1$ is odd, modulo $z^2$

$$
H'^{2N-1}\equiv(q_0+zH')^{N-1}H'\equiv(q_0^{N-1}+zq_0^{N-2}H_0)(H_0+z\rho')\equiv q_0^{N-1}H_0+z\,q_0^{N-1}(1+\rho').
$$

The coefficient of $x^{N-1}y^{N-1}$ in $q_0^{N-1}=\prod_{i=0}^{k-1}(x^{2\cdot2^i}+x^{2^i}y^{2^i}+y^{2\cdot2^i})$ is 1. Indeed the exponent of $x$ in a product of chosen terms is $\sum_ih_i2^i$ with $h_i\in\lbrace0,1,2\rbrace$. If it is $2^k-1$, then $h_0$ is odd, so $h_0=1$. Subtract 1, divide by 2 and repeat. All $h_i$ are 1. So the block on $V_0$ is $1+\rho'$, which is the matrix of $S$, because $1+S+S^{-1}=0$ on $V_0$.

The map $S(1+J)$ is 0 on $j$, as $Jj=3j=j$, and equals $S$ on $V_0$, as $J$ is 0 there. So it is the block.

**Theorem D(5).** By part 1 only cells of $K(s)$ can be influenced. Conversely let both runs be silent and equal except that $n_s(0)$ differs by a word $v$. The difference at tick $t$ has the second component $U_t(A)v\delta_s$, where $U_0=1$, $U_1=A$ and $U_{t+1}=AU_t+U_{t-1}$. $U_t$ is a polynomial of degree $t$ with leading coefficient 1. So $U_0(A),\dots,U_e(A)$ and $1,A,\dots,A^e$ span the same space. If $(A^e)_{c,s}\ne0$, some $U_t(A)$ with $t\le e$ has a nonzero block from $s$ to $c$, and a suitable $v$ gives a difference at $c$ at tick $t$. ∎

In the situation of part 4 the lower powers of $A$ have the block 0 by (9). So if two silent worlds differ only in the word $n_s$, by $v\notin\lbrace0,j\rbrace$, then they differ at the cell $s-(N-1,N-1,1)$ for the first time at tick $2N-1$. For $v=j$ they never differ there, because the block of $W^e$ is 0 for every $e$.

## 9. Literature and what is new

The tools are standard.

- O. Martin, A. M. Odlyzko and S. Wolfram, *Algebraic properties of cellular automata*, Comm. Math. Phys. 93 (1984), 219–258, [doi:10.1007/BF01223745](https://doi.org/10.1007/BF01223745). Additive automata on a cycle as multiplication in $\mathbb F_2[x]/(x^N-1)$, with special results for $N=2^k$.
- P. Guan and Y. He, *Exact results for deterministic cellular automata with additive rules*, J. Stat. Phys. 43 (1986), 463–478, [doi:10.1007/BF01020648](https://doi.org/10.1007/BF01020648). Exact results for additive automata by algebraic methods.
- E. Fredkin, *An informational process based on reversible universal cellular automata*, Physica D 45 (1990), 254–270, [doi:10.1016/0167-2789(90)90186-S](https://doi.org/10.1016/0167-2789(90)90186-S); T. Toffoli and N. Margolus, *Invertible cellular automata: a review*, Physica D 45 (1990), 229–253, [doi:10.1016/0167-2789(90)90185-R](https://doi.org/10.1016/0167-2789(90)90185-R). Second-order rules $(p,n)\mapsto(n,p+f(n))$ are reversible for every $f$.
- J. Kari, *Linear cellular automata with multiple state variables*, STACS 2000, Lecture Notes in Computer Science 1770, 110–121, [doi:10.1007/3-540-46541-3_9](https://doi.org/10.1007/3-540-46541-3_9); A. Dennunzio, E. Formenti, D. Grinberg and L. Margara, *Dynamical behavior of additive cellular automata over finite abelian groups*, Theoret. Comput. Sci. 843 (2020), 45–56, [doi:10.1016/j.tcs.2020.06.021](https://doi.org/10.1016/j.tcs.2020.06.021). Automata with vector-valued or group-valued states on infinite lattices, described by matrices of Laurent polynomials.
- K. Sutner, *σ-Automata and Chebyshev-polynomials*, Theoret. Comput. Sci. 230 (2000), 49–73, [doi:10.1016/S0304-3975(97)00242-9](https://doi.org/10.1016/S0304-3975(97)00242-9). Reversibility and periodicity of additive binary automata on product graphs such as grids, by a binary version of the Chebyshev polynomials. The polynomials $U_t$ in Section 8 are of this kind.
- A. Bojić, *Semisimple–unipotent decomposition and the exact order of a linear cellular automaton over F₂*, 2026, [arXiv:2611.33216](https://arxiv.org/abs/2611.33216). The exact order of the first-order rule $1+x+x^{-1}$ on a cycle of any length not divisible by 3, including cycles of length $2^k$.
- S. A. Jennings, *The structure of the group ring of a p-group over a modular field*, Trans. Amer. Math. Soc. 50 (1941), 175–185, [doi:10.1090/S0002-9947-1941-0004626-6](https://doi.org/10.1090/S0002-9947-1941-0004626-6). The powers of the augmentation ideal. Its nilpotence for $p$-groups is classical.
- É. Lucas, *Théorie des fonctions numériques simplement périodiques*, Amer. J. Math. 1 (1878), 184–240 and 289–321. Binomial coefficients modulo a prime.

Theorem B is a form of the well-known fact that the kernel of $GL_r(\mathbb F_2[G])\to GL_r(\mathbb F_2)$ is a 2-group whose exponent is bounded by the nilpotence of the augmentation ideal. Theorem E combines the theorem of Cayley and Hamilton with the Frobenius map. Neither is claimed to be new.

The following statements concern the lattice of Section 38.54 and were not found in the literature: the Jordan types and the period of every single state in Theorem A, the number of rest worlds and the invariant functions, the classification of the 216 couplings in Theorem C, and the light cone with its sharp radius in Theorem D. They give the recurrence times asked for in the second open problem of Section 38.54 only in the special case of silent worlds with $N=2^k$. For moving private words that question stays open. The search was limited, and no priority is claimed.

The theorems of this note are written proofs. Two ingredients also exist as theorems checked by the Lean kernel in the repository [trureturing](https://github.com/the-omega-institute/trureturing). [`augmentation_ideal_pow_pred_card`](https://github.com/the-omega-institute/trureturing/blob/c4b73cc19cb6901e90445fc71e381814ec37bba8/D5/S3/FiniteGroups/GroupAlgebra/PGroupAugmentationPrimePower.lean#L141) contains the nilpotence $\mathfrak d^{\lvert G\rvert}=0$ used in Section 5. [`transition_pow_eq_one`](https://github.com/the-omega-institute/trureturing/blob/c4b73cc19cb6901e90445fc71e381814ec37bba8/D5/S1/Recurrence/Periodic/SecondOrderCharTwoPeriod.lean#L129) bounds the order of a second-order map in characteristic 2. For $A^4=0$ it gives $T^{24}=1$, while (5) gives $T^8=1$.

## 10. Finite checks

The proofs above do not use a computer. The program tests the statements directly on rule (1). It needs only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/coupled-feistel-lattice-silent-periods.py
```

It prints one line per check and ends with `163 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 9 seconds of processor time. All arithmetic is exact, and random samples use fixed seeds.

| Statement | Range checked |
| --- | --- |
| Rule (1) and equations (2), (3) | The pulse of (38.54.4) and (38.54.5) and the 15-tick orbit of (39.20.2) are reproduced. The full rule agrees with $T$ on random silent worlds for all 216 couplings with $N=1,2$ and three couplings with $N=4$ |
| Theorem A(1) | Block sizes of $A$ and $T$ and the number of solutions of $T^mv=v$ for $m\le8N$, $N\le4$. $\operatorname{ord}T$ for $N\le16$. Least $\nu$ for $N\le32$ |
| Theorem A(2), (3) | Rest worlds and all invariant functions for $N\le4$. $L^N$ for $N\le8$ |
| Theorem A(4), (5) | All single lit bits of the cube, and random states for $N=2,4$, also for couplings of the types Zero-even and Zero-mixed |
| Theorem B | Random matrices of sizes 1 to 4 on $\mathbb Z/2$, $\mathbb Z/8$, $\mathbb Z/16$, $\mathbb Z/4\times\mathbb Z/2$, $(\mathbb Z/2)^3$, the dihedral group of order 8 and the quaternion group. The example on $\mathbb Z/3$ |
| Theorem C | Types and numbers. $\operatorname{ord}T$ of all 216 couplings for $N\le16$ and $\dim\ker A$ for $N=2,4,8$. Least $\nu$ of the 52 nilpotent couplings for $N\le16$. Jordan types of the Nil and Zero-even couplings for $N=2,4$. The rest worlds are determined by each of the three layers with a coordinate 0, for all couplings with $N=2$ and four couplings with $N=4$ |
| Theorem D | $K(s)$ of all 216 couplings for $N\le16$, compared for $N\le8$ with the cells that a changed word reaches during a full period. The block of part 4 for $2\le N\le32$. For $N=1$ part 4 is false, the block is then $M_0$. For $N=4$, 42 pairs of runs of the full rule (1) with random words and controls at one to three sources |
| Theorem E | Random matrix couplings with $(m,D,N)=(1,2,8),(1,3,4),(2,3,4),(2,3,8),(3,2,4),(3,4,4)$, and all 216 couplings for $N=2,4,8$ |

The checks do not cover larger $N$ or larger groups. The random samples support the statements and do not prove them.

**Sizes of the light cones.** The following numbers are computed only. In all cases $N\le16$ the size of $K(s)$ and the greatest directed distance in it depend only on the pattern of the coupling. The program prints the short names of the first column.

| Name | Pattern | Couplings | $\lvert K(s)\rvert$ for $N=2,4,8,16$ | Greatest $d(s\to c)$ |
| --- | --- | ---: | --- | --- |
| `0` | three even permutations | 27 | 4, 16, 64, 256 | $N-1$ |
| `3=` | the same transposition three times | 3 | 4, 16, 64, 256 | $N-1$ |
| `2=` | one even, two equal transpositions | 27 | 6, 28, 128, 584 | $3N/2-1$ |
| `1=` | two equal even, one transposition | 27 | 6, 30, 144, 684 | $3N/2-1$ |
| `3~` | exactly two of three transpositions equal | 18 | 6, 30, 144, 672 | $2N-2$ |
| `3!` | three different transpositions | 6 | 7, 41, 231, 1271 | $2N-2$ |
| `1!` | two different even, one transposition | 54 | 7, 41, 231, 1283 | $2N-1$ |
| `2!` | one even, two different transpositions (printed coupling) | 54 | 8, 44, 228, 1168 | $2N-1$ |

The first two rows are proved in Theorem D(3) for all $N$. For the printed coupling and $N=32$ the size is 5936. For this coupling and $N\le8$ the cells reached by $W$ are among those reached by $A'$. For $N=16$ and $N=32$ this fails for 8 and 72 cells, so $A'$ alone reaches 1160 and 5864 cells.

## 11. Open questions

- Is there a closed formula for $\lvert K(s)\rvert$ for the printed coupling, and why do the sizes depend only on the pattern?
- What are the periods if $N$ is not a power of 2? Then $R$ is not a local ring, and Theorem B fails already for $\mathbb Z/3$.
- What happens if the permutations differ from edge to edge?
- How do the periods change if the private words move? Theorem D allows arbitrary private words at the sources, but all other cells must keep the word 42.
