# How much of a net one node can see

A net is a finite set of nodes with symmetric real weights between them. Start with a signal at one node and apply the weight matrix again and again. The vectors obtained span a space, and its dimension is what this node can see of the net. If all nodes are equivalent under the symmetries of the net, every node sees the same number of dimensions, namely one for each distinct eigenvalue. For $N=2^rm$ nodes with $m$ odd that number is at most $2^{r-1}(m+1)$. The bound is attained for every $N$, and the symmetry groups of the nets that attain it are listed below. A node sees all $N$ dimensions only when $N=2^r$ and the symmetry group is $(\mathbb Z/2)^r$.

This note gives complete written proofs. The program next to it checks finite cases exactly.

## Where the question arises

Section 38.5 of *Geometric Intuition for Quantum Computing* models Indra's net by 13 jewels, one centre joined to the 12 vertices of an icosahedron, with signals passed on by a random walk. Its figure caption states that repeated mixing spans at most 4 of 13 dimensions from an outer jewel and 2 from the centre. Section 39.20 has a net of 64 nodes labelled by $\mathbb F_2^6$, in which every node can be made the centre by a translation $w\mapsto w\oplus c$. [Section 38.5](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s13-single-cosmic-field-and-indra-net.md) · [Section 39.20](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s50-let-there-be-light-chiral-wave-time-observer-and-indras-net-omnipresence.md)

Both sections suggest the same question. When can a single node see the whole net? The answers for these two nets are as follows.

- In the 64-node net the equivalence of all nodes makes every node see equally much. It does not decide how much. Depending on the weights the common value can be any number from 1 to 64. Six equal bit flips give 7. The same six flips with weights 1, 2, 4, 8, 16, 32 give 64. If the net also respects all 64 three-phase rotations of §39.20, the value is at most 22.
- In the 13-jewel net the value 4 is a coincidence of two eigenvalues at the chosen bond strength. Its symmetry allows 5, and every positive central bond weight except 1 and $\sqrt5$ gives 5.

## Definitions

$X$ is a finite nonempty set with $N=\lvert X\rvert=2^rm$, $m$ odd. The space $\mathbb R^X$ has the standard inner product and the basis $(\delta_x)_{x\in X}$. $K$ is a real symmetric matrix indexed by $X$. $E_\lambda$ is the orthogonal projector onto its $\lambda$-eigenspace and $\operatorname{mult}(\lambda)=\operatorname{tr}E_\lambda$. An eigenvalue is *simple* if its multiplicity is 1 and *double* if it is 2.

The **visible dimension** from $x$ is

$$
v_x(K)=\dim\operatorname{span}\lbrace K^j\delta_x : j\ge 0\rbrace .
$$

$\operatorname{Aut}(K)$ is the group of permutations $g$ of $X$ with $K(gx,gy)=K(x,y)$ for all $x,y$. A permutation acts on $\mathbb R^X$ by $(P_gf)(x)=f(g^{-1}x)$, so $P_g\delta_x=\delta_{gx}$, and $g\in\operatorname{Aut}(K)$ means $P_gK=KP_g$. Throughout, $G$ is a subgroup of $\operatorname{Aut}(K)$, which is the same as saying that $K$ is *$G$-invariant*, and $G_x$ is the stabiliser of $x$ in $G$. $G$ is *transitive* if any node can be moved to any other, and *regular* if in addition only the identity fixes a node.

For a function $w$ on $\mathbb F_2^r$ and $\xi$ in the dual space, the Walsh transform is $\hat w(\xi)=\sum_t w(t)(-1)^{\xi(t)}$. It is called *injective* if its $2^r$ values are different.

Let $M$ be an abelian group of odd order $m$, written additively, and $E=(\mathbb Z/2)^r$. Two transitive permutation groups of degree $2^rm$ are needed.

- **Type A.** $(M\times E)\rtimes\langle\iota\rangle$ acting on the set $M\times E$. Here $M\times E$ acts by translations and $\iota(u,e)=(-u,e)$. Its order is $2N$ if $m\ge3$. If $m=1$ then $\iota$ is the identity, and the group is $E$ acting on itself.
- **Type B**, for $r\ge1$. $\operatorname{Dih}(M)\times(\mathbb Z/2)^{r-1}$ acting on itself by left multiplication, where $\operatorname{Dih}(M)=M\rtimes\langle\tau\rangle$ with $\tau^2=1$ and $\tau u\tau=-u$. Its order is $N$. If $m=1$ it is again $(\mathbb Z/2)^r$ acting on itself.

## Results

**Theorem 1 (visibility is spectrum).** For every real symmetric $K$, $v_x(K)$ is the number of eigenvalues $\lambda$ with $E_\lambda\delta_x\ne0$. If $\operatorname{Aut}(K)$ is transitive, then $\lVert E_\lambda\delta_x\rVert^2=\operatorname{mult}(\lambda)/N$ for all $x$ and $\lambda$. So $v_x(K)$ is the same for all $x$ and equals the number of distinct eigenvalues of $K$. In this case write $v(K)$.

**Theorem 2 (range for a given group).** Let $G$ be a permutation group on $X$.

(a) If $G$ is transitive, then $v(K)$ takes exactly the values $1,2,\dots,\ell(G,X)$ as $K$ runs through the $G$-invariant real symmetric matrices. Here $\ell(G,X)$ is the number of summands when $\mathbb R^X$ is decomposed into irreducible real representations of $G$.

(b) Let $m_\chi$ be the multiplicity of the complex irreducible character $\chi$ in $\mathbb C^X$. Then

$$
\ell(G,X)=\sum_{\chi\text{ real type}}m_\chi+\sum_{\lbrace\chi,\bar\chi\rbrace,\ \chi\ne\bar\chi}m_\chi+\sum_{\chi\text{ quaternionic type}}\frac{m_\chi}{2},
$$
and $m_\chi=\chi(1)$ if $G$ is regular.

(c) For any $G$, transitive or not, $v_x(K)$ is at most the number of orbits of $G_x$ on $X$.

**Theorem 3 (bound).** Let $G\le\operatorname{Aut}(K)$ be transitive, and let $a$ be the number of homomorphisms $G\to\lbrace1,-1\rbrace$ that are trivial on the point stabilisers. Then $a=2^k$ divides $N$, $K$ has at most $2^k$ simple eigenvalues, and

$$
v(K)\le\frac{N+2^k}{2}\le\frac{N+2^r}{2}=2^{r-1}(m+1).
$$
For every $N$ the last bound is attained by an integer matrix. On $X=\mathbb F_2^r\times\mathbb Z/m$ take $K(x,y)=w(y-x)$ with $w(e_i,0)=3\cdot2^{i-1}$ for the standard basis $e_1,\dots,e_r$ of $\mathbb F_2^r$, with $w(0,1)=w(0,-1)=1$ if $m\ge3$, and $w=0$ elsewhere. All values $1,\dots,2^{r-1}(m+1)$ occur for matrices with this translation symmetry.

**Theorem 4 (nets that attain the bound).** Let $\operatorname{Aut}(K)$ be transitive.

(a) $v(K)=2^{r-1}(m+1)$ if and only if $K$ has exactly $2^r$ simple eigenvalues and all its other eigenvalues are double.

(b) In that case $\operatorname{Aut}(K)$ is isomorphic, as a permutation group, to a group of type A or of type B for some abelian group $M$ of order $m$. For $m=1$ and $r\ge1$ the two types coincide. For $m\ge3$ they have orders $2N$ and $N$ and exclude each other. $M$ consists of the elements of odd order in $\operatorname{Aut}(K)$.

(c) Every group of type A or B equals $\operatorname{Aut}(K)$ for some $K$ attaining the bound.

(d) A transitive group $G$ leaves some $K$ attaining the bound invariant if and only if $G$ is isomorphic, as a permutation group, to a subgroup of a group of type A or B.

**Corollary 5 (full visibility).** Let $G\le\operatorname{Aut}(K)$ be transitive. The following are equivalent.

1. $v(K)=N$.
2. All eigenvalues of $K$ are simple.
3. $N=2^r$, and after a bijection $X\cong\mathbb F_2^r$ one has $K(x,y)=w(x+y)$ with $\hat w$ injective.

Then $\operatorname{Aut}(K)=G\cong(\mathbb Z/2)^r$, acting by the translations of $\mathbb F_2^r$.

**Theorem 6 (nets on $\mathbb F_2^r$).** Let $K(x,y)=w(x+y)$ on $\mathbb F_2^r$.

(a) $v(K)$ is the number of values of $\hat w$, so $v(K)=2^r$ if and only if $\hat w$ is injective.

(b) If $\hat w$ is injective, then $\lbrace t\ne0:w(t)\ne0\rbrace$ spans $\mathbb F_2^r$ and has at least $r$ elements.

(c) Suppose $\lbrace t\ne0:w(t)\ne0\rbrace$ lies in a basis $b_1,\dots,b_r$, and put $a_i=w(b_i)$. Then $\hat w$ is injective if and only if $\sum_i\varepsilon_ia_i\ne0$ for every nonzero $\varepsilon\in\lbrace-1,0,1\rbrace^r$. The weights $1,2,4,\dots,2^{r-1}$ satisfy this. Equal nonzero weights give $v(K)=r+1$.

(d) Let $H$ be a subgroup of $GL_r(\mathbb F_2)$. For $w$ invariant under $H$ the values of $v(K)$ are exactly $1,\dots,o$, where $o$ is the number of $H$-orbits on $\mathbb F_2^r$. On $\mathbb F_2^6=\mathbb F_4^3$ this gives $o=22$ for multiplication by $\omega\in\mathbb F_4$, $o=20$ for the permutations of the three coordinates, and $o=8$ for both together.

**Theorem 7 (cheapest integral weights).** Let $\hat w$ be injective and let $w(t)$ be an integer for every $t\ne0$. Then:

(a) $\sum_{t\ne0}\lvert w(t)\rvert\ge2^r-1$.

(b) Equality holds in (a) if and only if $\lbrace t\ne0:w(t)\ne0\rbrace$ is a basis of $\mathbb F_2^r$ carrying the weights $\pm1,\pm2,\pm4,\dots,\pm2^{r-1}$ in some order, with any signs.

(c) $\sum_{t\ne0}w(t)^2\ge(4^r-1)/3$, with equality for the weights in (b).

Consequently a net with transitive symmetry and off-diagonal entries in $\lbrace-1,0,1\rbrace$ has full visibility only for $N\le2$.

**Theorem 8 (simple graphs).** For $r\ge0$ and odd $m$ the following are equivalent.

1. Some vertex-transitive simple graph on $2^rm$ vertices has $2^r$ simple eigenvalues, the largest number Theorem 3 allows.
2. Some connected simple Cayley graph of $\mathbb F_2^r\times\mathbb Z/m$ has exactly $2^r$ simple eigenvalues.
3. Some function $d:\mathbb F_2^r\setminus\lbrace0\rbrace\to\lbrace0,1,\dots,m\rbrace$ has an injective transform $D(\xi)=\sum_{t\ne0}d(t)(-1)^{\xi(t)}$.

For $r\ge1$ they imply $3m^2\ge2^{r+2}-8$.

**Corollary 9 (threshold).** For each $r$ there is a least odd number $m_r$ such that the graphs of Theorem 8 exist exactly for the odd $m\ge m_r$.

(a) They exist for every odd $m\ge2^{r-1}$.

(b) For $r\le3$ they exist for no other odd $m$. So $m_0=m_1=1$, $m_2=3$, $m_3=5$.

(c) For every $r\ge4$ they exist for some odd $m\lt2^{r-1}$, for example for $m=7$ if $r=4$ and for $m=7\cdot2^{r-4}+1$ if $r\ge5$.

(d) The Cayley graph of $\mathbb F_2^4\times\mathbb Z/7$ described in the proof has 112 vertices and degree 21, is connected, and has exactly 16 simple eigenvalues, the numbers $\pm3\pm5\pm6\pm7$.

**Proposition 10 (nets without transitive symmetry).**

(a) The matrix with rows $(0,1,0)$, $(1,0,1)$, $(0,1,1)$ has $v_x(K)=3=N$ for all three nodes, although 3 is not a power of 2 and $\operatorname{Aut}(K)$ is trivial.

(b) In the 13-jewel net give the 12 central bonds the weight $c>0$ and the 30 icosahedral edges the weight 1, and let the signal mix by $(1-\varepsilon)I+\varepsilon W$, where $W$ is the random walk matrix and $\varepsilon\ne0$. The centre has visible dimension 2. An outer jewel has visible dimension 5, except for $c=1$ and $c=\sqrt5$, where it has 4. The orbit bound of Theorem 2(c) for an outer jewel is 5.

Part (a) shows that transitivity is needed in Corollary 5. The assumption that $K$ is real and symmetric is needed as well. For the cyclic shift $P$ of three nodes the Hermitian matrix $i(P-P^{-1})$ is invariant under the shifts, has the three eigenvalues $0,\pm\sqrt3$, and gives full visibility with $N=3$.

## Proof of Theorem 1

By Lagrange interpolation on the spectrum $E_\lambda$ is a polynomial in $K$, and $K^j=\sum_\lambda\lambda^jE_\lambda$. So the span of the $K^j\delta_x$ is the span of the $E_\lambda\delta_x$. These vectors are orthogonal for different $\lambda$, and the dimension is the number of nonzero ones.

Let $\operatorname{Aut}(K)$ be transitive. As a polynomial in $K$, $E_\lambda$ commutes with every $P_g$, so $(E_\lambda)_{gx,gx}=(E_\lambda)_{x,x}$. By transitivity the diagonal of $E_\lambda$ is constant and equals $\operatorname{tr}(E_\lambda)/N=\operatorname{mult}(\lambda)/N\gt0$. Finally $\lVert E_\lambda\delta_x\rVert^2=\langle\delta_x,E_\lambda\delta_x\rangle=(E_\lambda)_{x,x}$. ∎

## Proof of Theorem 2

(a) The eigenspaces of a $G$-invariant $K$ are nonzero $G$-submodules, and $\mathbb R^X$ is their direct sum. By the Jordan–Hölder theorem there are at most $\ell=\ell(G,X)$ of them, and by Theorem 1 their number is $v(K)$. Conversely, the $P_g$ are orthogonal, so orthogonal complements of submodules are submodules, and $\mathbb R^X=U_1\oplus\dots\oplus U_\ell$ with irreducible, mutually orthogonal $U_i$. For real $c_1,\dots,c_\ell$ the matrix $\sum_ic_i\cdot(\text{projector onto }U_i)$ is symmetric and commutes with every $P_g$. Its number of distinct eigenvalues is the number of distinct $c_i$, which can be anything from 1 to $\ell$.

(b) Let $V$ be an irreducible real representation. Its complexification is $\chi$, or $\chi\oplus\bar\chi$ with $\chi\ne\bar\chi$, or $2\chi$, according to whether the commuting algebra $\operatorname{End}_G(V)$ is $\mathbb R$, $\mathbb C$ or $\mathbb H$, and every complex irreducible character arises from exactly one $V$ (Serre, *Linear Representations of Finite Groups*, §13.2). If $V$ occurs $n_V$ times in $\mathbb R^X$, then $m_\chi$ is $n_V$, $n_V$ or $2n_V$ in the three cases, and $\ell=\sum_Vn_V$. For a regular action $\mathbb C^X$ is the regular representation, which contains $\chi$ exactly $\chi(1)$ times.

(c) For $g\in G_x$ the vector $\delta_x$ is fixed by $P_g$, and $K$ commutes with $P_g$. So all $K^j\delta_x$ are fixed by $G_x$, that is, constant on the orbits of $G_x$. ∎

For example, $(\mathbb Z/4)^3$ acting on itself has 8 real characters and 28 complex-conjugate pairs, so $\ell=36$. The quaternion group of order 8 gives $4+2/2=5$, the symmetric group $S_4$ gives $1+1+2+3+3=10$, and the alternating group $A_5$ gives $1+3+3+4+5=16$.

## Proof of Theorem 3

**Lemma 11.** Let $G$ be transitive on $X$, let $x_0\in X$, and let $A$ be the group of homomorphisms $\chi:G\to\lbrace1,-1\rbrace$ that are trivial on $G_{x_0}$. Then $\lvert A\rvert=2^k$ divides $N$. Let $\hat A$ be the group of homomorphisms $A\to\lbrace1,-1\rbrace$ and define $\theta:G\to\hat A$ by $\theta(g)(\chi)=\chi(g)$. Then $\theta$ is onto, the map $\pi:X\to\hat A$, $\pi(gx_0)=\theta(g)$, is well defined and onto, and each of its fibres has $N/2^k$ elements.

*Proof.* All stabilisers are conjugate to $G_{x_0}$, and $\chi$ is constant on conjugacy classes, so every $\chi\in A$ is trivial on every $G_x$. Every element of $A$ has order at most 2, so $A\cong(\mathbb Z/2)^k$. If $\theta(G)$ were a proper subgroup of $\hat A$, some nontrivial character of $\hat A$ would be trivial on it. The characters of $\hat A$ are the evaluations at elements $\chi\in A$. So some $\chi\ne1$ would satisfy $\chi(g)=1$ for all $g$, a contradiction. Hence $\theta$ is onto. The map $\pi$ is well defined because $\theta$ is trivial on $G_{x_0}$, and it is onto because $\theta$ is. As $\pi(gx)=\theta(g)\pi(x)$, the group $G$ permutes the fibres of $\pi$ transitively, so they have equal size $N/2^k$. ∎

**The bound.** Let $\lambda$ be a simple eigenvalue with real eigenvector $f$. Since $P_g$ commutes with $K$ and is orthogonal, $P_gf=\chi(g)f$ with $\chi(g)=\pm1$, and $\chi$ is a homomorphism. The function $\lvert f\rvert$ is $G$-invariant, hence constant, and it is not zero, so $f$ vanishes nowhere. For $g\in G_x$ we get $f(x)=f(g^{-1}x)=\chi(g)f(x)$, so $\chi(g)=1$. Hence $\chi\in A$. Moreover $f(gx_0)=(P_{g^{-1}}f)(x_0)=\chi(g)f(x_0)$, so $\chi$ determines the line $\mathbb Rf$. Different simple eigenvalues have different eigenlines and so give different elements of $A$. The number $s$ of simple eigenvalues is therefore at most $2^k$.

The other $v(K)-s$ distinct eigenvalues have multiplicity at least 2. So

$$
N\ge s+2(v(K)-s),\qquad v(K)\le\frac{N+s}{2}\le\frac{N+2^k}{2}\le\frac{N+2^r}{2}. \tag{1}
$$

**The bound is attained.** The matrix $K$ of the theorem is symmetric because $w(-z)=w(z)$. The characters $(t,a)\mapsto(-1)^{\xi(t)}e^{2\pi ija/m}$ diagonalise it, with eigenvalues

$$
\lambda(\xi,j)=c_j+3S(\xi),\qquad S(\xi)=\sum_{i=1}^r(-1)^{\xi(e_i)}2^{i-1},
$$
where $c_j=2\cos(2\pi j/m)$ for $m\ge3$ and $c_0=0$ for $m=1$. By uniqueness of binary expansions $S$ takes each of the values $-(2^r-1),-(2^r-3),\dots,2^r-1$ exactly once, so different values of $3S$ differ by at least 6. All $c_j$ lie in $[-2,2]$. If $\lambda(\xi,j)=\lambda(\xi',j')$, then $\lvert3S(\xi)-3S(\xi')\rvert\le4$, hence $\xi=\xi'$ and $c_j=c_{j'}$. The cosine is strictly decreasing on $[0,\pi]$, so $c_j$ takes exactly $(m+1)/2$ values. Altogether $K$ has $2^r(m+1)/2$ distinct eigenvalues, and Theorem 1 applies.

By (1) and this example the number $\ell$ of Theorem 2 for the translation group is $2^{r-1}(m+1)$, so all smaller positive values occur as well. ∎

## Proof of Theorem 4

**(a)** By (1), equality $v(K)=(N+2^r)/2$ means $s=2^r$ and $N=s+2(v(K)-s)$. The second equation says that the remaining eigenvalues have multiplicity exactly 2.

**(b)** Let $K$ attain the bound and put $\Gamma=\operatorname{Aut}(K)$. Apply Lemma 11 and the proof of Theorem 3 to $\Gamma$. The $2^r$ simple eigenvalues give $2^r$ different elements of $A$, while $\lvert A\rvert$ divides $N$ and is a power of 2. So $\lvert A\rvert=2^r$, and each $\chi\in A$ comes from a simple eigenvector $f_\chi$.

*Step 1, blocks.* Let $P=\bigcap_{\chi\in A}\ker\chi$. This is the kernel of $\theta$, so $\Gamma/P\cong(\mathbb Z/2)^r$, and $\Gamma_x\le P$ for all $x$. Since $P$ is normal, $\Gamma$ permutes the $P$-orbits transitively. The stabiliser of the orbit $Px$ is $P\Gamma_x=P$. So there are exactly $2^r$ orbits of $P$, each with $m$ elements. Call them blocks.

*Step 2, the subgroup $M$.* For a double eigenspace $W$ let $\rho_W:\Gamma\to O(W)$ be the action. Let $M$ be the set of all $g\in\Gamma$ with $\chi(g)=1$ for all $\chi\in A$ and $\det\rho_W(g)=1$ for all $W$. It is the kernel of a homomorphism from $\Gamma$ into a power of $\lbrace1,-1\rbrace$. So $M$ is normal in $\Gamma$, $M\le P$, and $\Gamma/M$ is an elementary abelian 2-group. An element of $M$ fixes every $f_\chi$ and acts on every $W$ as a rotation. Rotations of a plane commute, $\mathbb R^X$ is the sum of the lines $\mathbb Rf_\chi$ and the planes $W$, and $\Gamma$ acts faithfully on $\mathbb R^X$. Hence $M$ is abelian.

*Step 3, $M$ is transitive on each block.* Let $X_b$ be a block. $P$ is transitive on it and $M$ is normal in $P$, so the 2-group $P/M$ permutes the $M$-orbits in $X_b$ transitively. Their number is a power of 2. They have equal size, so their number also divides $m$, which is odd. There is one orbit.

*Step 4, $M$ is regular on each block, and $\lvert M\rvert=m$.* The $M$-fixed vectors in $\mathbb R^X$ are the functions that are constant on blocks. They form a space of dimension $2^r$. The $2^r$ independent vectors $f_\chi$ are among them, because $M\le P$, so they span this space. A double eigenspace $W$ is orthogonal to all $f_\chi$ and so contains no nonzero $M$-fixed vector.

Let $N_b$ be the subgroup of $M$ fixing $X_b$ pointwise. $M$ is abelian and transitive on $X_b$, so $N_b$ is the stabiliser in $M$ of each point of $X_b$, and $M/N_b$ is regular on $X_b$ and has order $m$. Since $M$ acts faithfully on $X$, the intersection of all $N_b$ is trivial, and $M$ embeds into the product of the groups $M/N_b$. So $\lvert M\rvert$ is odd, and $M$ is trivial if $m=1$. Let $m\ge3$. The image of $M$ in the rotations of $W$ is nontrivial, because $W$ has no fixed vectors, and has odd order. So it contains a rotation by an angle that is not a multiple of $\pi$. Such a rotation preserves no line, and $W$ is an irreducible $M$-module. The restriction $W\to\mathbb R^{X_b}$ commutes with $M$. It is not zero. Otherwise all functions in $W$ vanish on $X_b$, and since $W$ is $\Gamma$-invariant and $\Gamma$ permutes the blocks transitively, they vanish everywhere. Its kernel is a proper submodule of the irreducible $W$, so the restriction is injective. For $n\in N_b$ and $f\in W$ the function $P_nf-f\in W$ vanishes on $X_b$, so it is 0. Thus $N_b$ acts trivially on every $W$ and on every $f_\chi$, and $N_b=1$.

*Step 5, every $g\in\Gamma$ centralises or inverts $M$.* Let $m\ge3$. Orient each $W$. Then $u\in M$ acts on $W$ as the rotation with some character value $\psi_W(u)\in U(1)$, and $W\otimes\mathbb C=\psi_W\oplus\bar\psi_W$. Conjugating a rotation by an element of $O(W)$ of determinant $\pm1$ raises it to the power $\pm1$, so

$$
\psi_W(gug^{-1})=\psi_W(u)^{\det\rho_W(g)}.
$$
Every nontrivial character $\psi$ of $M$ is $\psi_W$ or $\bar\psi_W$ for some $W$. To see this, note that $\mathbb C^{X_b}$ is the regular representation of $M$ by Step 4, and that the restriction $\mathbb C^X\to\mathbb C^{X_b}$ is onto and commutes with $M$. So $\psi$ occurs in $\mathbb C^X$, and nontrivial characters occur only in the spaces $W\otimes\mathbb C$. Fix $g$ and let $\hat M_\pm$ be the set of characters $\psi$ of $M$ with $\psi(gug^{-1})=\psi(u)^{\pm1}$ for all $u$. These two subgroups cover the character group $\hat M$. A group is not the union of two proper subgroups, so one of them is $\hat M$. Characters separate the elements of $M$, so $gug^{-1}=u$ for all $u$, or $gug^{-1}=u^{-1}$ for all $u$. For $m=1$ there is nothing to prove.

*Step 6, the centraliser $C$ of $M$ in $\Gamma$.* By Step 5, $[\Gamma:C]\le2$. The group $M$ is central in $C$ and has odd order, and $C/M$ is an elementary abelian 2-group. By the Schur–Zassenhaus theorem $M$ has a complement $S$ in $C$, and since $M$ is central, $C=M\times S$ with $S\cong C/M$ elementary abelian. In particular $C$ is abelian.

No element of $C$ except 1 fixes a point. Let $c=us\in C$ fix $x$, with $u\in M$ and $s\in S$. Then $c\in\Gamma_x\le P$, and $M\le P$ gives $s\in P$, so $s$ preserves every block. On a block $s$ commutes with the regular abelian group $M$. If $sy=u'y$ for one point $y$ of the block and $u'\in M$, then $s(u''y)=u''sy=u'(u''y)$ for all $u''\in M$. So $s$ acts on the block as $u'$. From $s^2=1$ and the odd order of $M$ we get $u'=1$. So $s$ is trivial on every block, $s=1$, and $c=u\in M$ fixes $x$, hence $c=1$ by Step 4.

Consequently $\Gamma_x\cap C=1$, so $\lvert\Gamma_x\rvert\le[\Gamma:C]\le2$ and $\lvert\Gamma\rvert\le2N$.

*Step 7, conclusion.* If $m=1$, then $M=1$ and $\Gamma=C=S$ is elementary abelian, transitive, and has trivial stabilisers. So $\Gamma\cong(\mathbb Z/2)^r$ acts regularly. Let $m\ge3$.

*Case 1, $C$ is transitive.* Then $C$ is regular and $\lvert S\rvert=2^r$. Identify $X$ with $C$ by $cx_0\leftrightarrow c$. Then $K(c,c')=k(c^{-1}c')$ with $k(z)=K(x_0,zx_0)$, and the symmetry of $K$ gives $k(z)=k(z^{-1})$. The map $\iota:c\mapsto c^{-1}$ satisfies $K(\iota c,\iota c')=k(cc'^{-1})=k(c^{-1}c')=K(c,c')$, because $C$ is abelian. So $\iota\in\Gamma$. It fixes the point 1 and is not the identity because $m\ge3$. Hence $\iota\notin C$, $[\Gamma:C]=2$, and $\Gamma=C\rtimes\langle\iota\rangle$. This is type A.

*Case 2, $C$ is not transitive.* Then $[\Gamma:C]=2$. Since $C$ has trivial stabilisers, $\lvert C\rvert$ divides $N$, and it is not $N$, so $\lvert C\rvert\le N/2$. From $N\le\lvert\Gamma\rvert=2\lvert C\rvert\le N$ we see that $\Gamma$ is regular, $\lvert C\rvert=N/2$, and $r\ge1$. By Schur–Zassenhaus $\Gamma=M\rtimes S'$ with $S'\cong\Gamma/M$ elementary abelian of order $2^r$. Since $M\le C$ we have $C=M(C\cap S')$, so $S_1=C\cap S'$ has index 2 in $S'$. Choose $\tau\in S'\setminus S_1$. Then $S'=S_1\times\langle\tau\rangle$, $\tau$ inverts $M$ by Step 5, and $S_1$ commutes with $M$ and with $\tau$. So $\Gamma=(M\rtimes\langle\tau\rangle)\times S_1\cong\operatorname{Dih}(M)\times(\mathbb Z/2)^{r-1}$, acting regularly. This is type B.

For $m\ge3$ the orders are $2N$ and $N$. In both types the quotient by $M$ is a 2-group, and $\lvert M\rvert$ is odd, so $M$ is the set of elements of odd order.

**(c), type A.** On the abelian group $C=M\times E$ choose a real function $\hat k$ on the character group with $\hat k(\varphi)=\hat k(\varphi^{-1})$ and with different values on different classes $\lbrace\varphi,\varphi^{-1}\rbrace$. Let $k$ be its inverse Fourier transform, which is real and even, and put $K(x,y)=k(y-x)$. The eigenvalues are the numbers $\hat k(\varphi)$. A character satisfies $\varphi^2=1$ if and only if it is trivial on $M$, so there are $2^r$ classes with one element and $(N-2^r)/2$ classes with two. Thus $K$ attains the bound. $\operatorname{Aut}(K)$ contains the translations and $\iota$, which is $z\mapsto-z$ on $C$. If $m=1$, then $\operatorname{Aut}(K)$ is regular by part (b), so it is $E$. If $m\ge3$, it has at least $2N$ elements, and at most $2N$ by Step 6. So it is the group of type A.

**(c), type B.** Let $r\ge1$ and $m\ge3$. For $m=1$ the type coincides with type A. Let $B=\operatorname{Dih}(M)\times E'$ with $E'=(\mathbb Z/2)^{r-1}$ act on itself by left multiplication. Let $V_B$ be the real vector space of all $B$-invariant symmetric matrices. They are the matrices $K(x,y)=f(x^{-1}y)$ with $f(z)=f(z^{-1})$.

*$V_B$ contains a matrix attaining the bound.* In the group of type A write $E=E'\times\langle e_0\rangle$. The element $\tau=\iota e_0$ has order 2, inverts $M$ and commutes with $E'$. So $B'=\langle M,E',\tau\rangle$ is isomorphic to $B$ and has order $N$. Its elements send 0 to $u+e'$ or to $u+e'+e_0$, so only the identity fixes 0, and $B'$ is regular. The matrix constructed for type A is $B'$-invariant and attains the bound. Identify its index set with $B'\cong B$.

*Generic choice.* Let $L=2^{r-1}(m+1)$. The number of distinct eigenvalues of a symmetric $N\times N$ matrix $K$ is the rank of the matrix $(\operatorname{tr}K^{i+j})_{0\le i,j\lt N}$. Indeed this matrix is $V^{\mathsf T}\Delta V$, where $V=(\lambda^i)_{\lambda,i}$ has independent rows by Vandermonde and $\Delta$ is the positive diagonal matrix of the multiplicities. So the matrices in $V_B$ with at least $L$ distinct eigenvalues form a set defined by the non-vanishing of some $L\times L$ minor. This set is not empty by the previous paragraph, and by Theorem 3 its members have exactly $L$ distinct eigenvalues. The condition that $f(z)\ne f(z')$ whenever $z'\notin\lbrace z,z^{-1}\rbrace$ excludes finitely many proper subspaces of $V_B$. A product of nonzero polynomials on a real vector space is a nonzero polynomial and does not vanish identically. So some $K\in V_B$ satisfies both conditions.

*For this $K$, $\operatorname{Aut}(K)=B$.* Let $\sigma\in\operatorname{Aut}(K)$ with $\sigma(1)=1$. Then $f(\sigma z)=K(1,\sigma z)=K(1,z)=f(z)$, so $\sigma z\in\lbrace z,z^{-1}\rbrace$. The elements of $B$ outside $M\times E'$ are involutions, because $(u\tau e')^2=u(\tau u\tau)=1$. So $\sigma$ fixes them, in particular $\tau$. Let $c\in M\times E'$ and $t=\tau^{-1}c$. This $t$ lies outside $M\times E'$, so $t=t^{-1}$. Now $f(\tau^{-1}\sigma c)=K(\sigma\tau,\sigma c)=K(\tau,c)=f(t)$, so $\tau^{-1}\sigma c=t$ and $\sigma c=c$. Thus $\sigma=1$. $\operatorname{Aut}(K)$ is transitive with trivial stabilisers and contains $B$, so it equals $B$.

**(d)** If $G$ leaves a matrix $K$ attaining the bound invariant, then $G\le\operatorname{Aut}(K)$, which is of type A or B by (b). Conversely, a group of type A or B is $\operatorname{Aut}(K_0)$ for some $K_0$ attaining the bound by (c), and $K_0$ is invariant under each of its subgroups. ∎

Type B is not abelian for $m\ge3$. The smallest case is the symmetric group $S_3$ acting on its own six elements, with $v(K)=4$.

## Proof of Corollary 5

(1) and (2) are equivalent by Theorem 1. Assume (2). Then $N\le2^r$ by Theorem 3, so $m=1$ and $K$ attains the bound $2^{r-1}\cdot2=N$. By Theorem 4(b), $\operatorname{Aut}(K)\cong(\mathbb Z/2)^r$ is regular. A transitive subgroup of a regular group is the whole group, so $G=\operatorname{Aut}(K)$. Identify $X$ with $\operatorname{Aut}(K)=\mathbb F_2^r$. Invariance under translations gives $K(x,y)=w(x+y)$ with $w(t)=K(0,t)$. The functions $x\mapsto(-1)^{\xi(x)}$ form a basis of eigenvectors with eigenvalues $\hat w(\xi)$, so (2) says that $\hat w$ is injective. The same computation shows that (3) implies (2). ∎

The case $m=1$ of Theorem 4 has a direct proof. If all eigenvalues are simple, every automorphism acts on each eigenline by $\pm1$. So $\operatorname{Aut}(K)$ is an elementary abelian 2-group, and a transitive abelian permutation group is regular.

## Proof of Theorem 6

(a) The eigenvalues are the numbers $\hat w(\xi)$, as in the previous proof.

(b) If the set does not span, some $\xi\ne0$ vanishes on it, and then $\hat w(\xi)=\sum_tw(t)=\hat w(0)$.

(c) Here $\hat w(\xi)=w(0)+\sum_i\sigma_ia_i$ with $\sigma_i=(-1)^{\xi(b_i)}$, and $\xi\mapsto(\sigma_i)$ is a bijection onto $\lbrace1,-1\rbrace^r$. Two sign vectors $\sigma\ne\sigma'$ give the same value if and only if $\sum_i\varepsilon_ia_i=0$ for $\varepsilon_i=(\sigma_i-\sigma_i')/2$, and every nonzero $\varepsilon\in\lbrace-1,0,1\rbrace^r$ arises in this way. For $a_i=2^{i-1}$ let $j$ be the largest index with $\varepsilon_j\ne0$. Then $\lvert\sum_{i\lt j}\varepsilon_i2^{i-1}\rvert\le2^{j-1}-1\lt2^{j-1}$, so the sum is not 0. For equal weights $a\ne0$ the values are $w(0)+a(r-2q)$ with $0\le q\le r$.

(d) $H$ acts on the dual space by $(h\xi)(t)=\xi(h^{-1}t)$. If $w$ is $H$-invariant, so is $\hat w$. Conversely, the inverse transform of any $H$-invariant real function on the dual is an $H$-invariant $w$. So the values of $v(K)$ are $1,\dots,o'$, where $o'$ is the number of $H$-orbits on the dual. The element $h$ has $2^{\dim\ker(h-1)}$ fixed points on $\mathbb F_2^r$. On the dual it acts by the matrix $h^{-\mathsf T}$, and $h^{-\mathsf T}-1=-h^{-\mathsf T}(h-1)^{\mathsf T}$ has the same rank as $h-1$. So the numbers of fixed points agree, and $o=o'$ by Burnside's orbit count.

On $\mathbb F_4^3$, multiplication by $\omega$ fixes 0 and has $63/3=21$ further orbits. The permutations of the coordinates have one orbit for each multiset of 3 elements from $\mathbb F_4$, which gives $\binom63=20$. Together they generate a group of order 18. The three scalars fix $64,1,1$ points. A transposition times a scalar fixes $16,1,1$ points for the three scalars, and there are 3 transpositions. A 3-cycle times any of the three scalars fixes 4 points, and there are 2 such cycles. Burnside's count is $(66+3\cdot18+2\cdot12)/18=8$. ∎

**The rotations of §39.20.** For $a\in\mathbb F_4^3$ the section uses the three-phase rotation $R_a(w)=\omega(w+a)+a$, written there as $\mathcal R_{\omega,a}$. Since $R_aR_0^{-1}$ is the translation by $(1+\omega)a$ and $1+\omega\ne0$, the 64 rotations generate all translations and the multiplication by $\omega$. So a net that commutes with all of them has the form $w(x+y)$ with $w$ invariant under $\omega$. By (d) a node sees at most 22 of its 64 dimensions, and 22 is attained.

## Proof of Theorem 7

Put $W=\sum_{t\ne0}\lvert w(t)\rvert$ and $x_\xi=\hat w(\xi)-w(0)=\sum_{t\ne0}w(t)(-1)^{\xi(t)}$.

**(a)** Each $x_\xi$ is an integer in $[-W,W]$ congruent to $W$ modulo 2. There are $W+1$ such integers, and the $2^r$ numbers $x_\xi$ are different.

**(b)** If the weights are as described, then $W=2^r-1$. Conversely let $W=2^r-1$. Then $x$ takes each of the $W+1$ possible values exactly once. In particular $x_{\xi_0}=W$ for some $\xi_0$, which forces $(-1)^{\xi_0(t)}w(t)=\lvert w(t)\rvert$ for all $t\ne0$. Put $u(t)=\lvert w(t)\rvert$ and $n(\xi)=\sum_{t\ne0,\ \xi(t)=1}u(t)$. Then $x_{\xi+\xi_0}=\sum_{t\ne0}u(t)(-1)^{\xi(t)}=W-2n(\xi)$. So $n$ is a bijection from the dual space onto $\lbrace0,1,\dots,2^r-1\rbrace$, and the following claim with $q=1$ finishes the proof.

*Claim.* Let $V$ be an $\mathbb F_2$-space of dimension $r$, let $q\ge1$ be an integer, and let $u:V\setminus\lbrace0\rbrace\to\mathbb Z_{\ge0}$. Suppose that $n(\xi)=\sum_{\xi(t)=1}u(t)$ is a bijection from the dual space onto $\lbrace0,q,2q,\dots,(2^r-1)q\rbrace$. Then the support of $u$ is a basis of $V$ on which $u$ takes the values $q,2q,4q,\dots,2^{r-1}q$.

*Proof of the claim by induction on $r$.* For $r=0$ both sides are empty. Let $r\ge1$, choose $\xi$ with $n(\xi)=q$, and let $T$ be the set of $t$ with $u(t)\gt0$ and $\xi(t)=1$. Then $T\ne\varnothing$ and $\sum_Tu=q$. For $\eta$ in the dual let $c(\eta)$ be the sum of $u(t)$ over $t\in T$ with $\eta(t)=1$. The functionals $\eta$ and $\eta+\xi$ differ exactly at the points with $\xi(t)=1$, so

$$
n(\eta+\xi)=n(\eta)-c(\eta)+(q-c(\eta))=n(\eta)+q-2c(\eta).
$$
The numbers $n(\eta+\xi)$ and $n(\eta)$ are different multiples of $q$. So $\lvert q-2c(\eta)\rvert\ge q$, and $0\le c(\eta)\le q$ leaves $c(\eta)\in\lbrace0,q\rbrace$. If $T$ had two elements $t_1\ne t_2$, some $\eta$ would satisfy $\eta(t_1)=1$ and $\eta(t_2)=0$, and then $0\lt c(\eta)\lt q$. So $T=\lbrace t_1\rbrace$ and $u(t_1)=q$. It follows that $n(\eta+\xi)=n(\eta)+q$ if $\eta(t_1)=0$, and $n(\eta+\xi)=n(\eta)-q$ if $\eta(t_1)=1$.

The pairs $\lbrace\eta,\eta+\xi\rbrace$ thus split $\lbrace0,q,\dots,(2^r-1)q\rbrace$ into pairs of consecutive multiples of $q$. The partner of 0 must be $q$, then the partner of $2q$ must be $3q$, and so on. The smaller members are $0,2q,4q,\dots,(2^r-2)q$. Let $V'=\ker\xi$, of dimension $r-1$, and let $u'$ be the restriction of $u$ to $V'\setminus\lbrace0\rbrace$. The support of $u$ is the support of $u'$ together with $t_1$. Each functional on $V'$ has two extensions to $V$, which differ by $\xi$, and exactly one of them, $\eta$, satisfies $\eta(t_1)=0$. For it $n'(\eta|_{V'})=n(\eta)$, and this is the smaller member of its pair. So $n'$ is a bijection onto $\lbrace0,2q,\dots,(2^{r-1}-1)2q\rbrace$. By induction the support of $u'$ is a basis of $V'$ with values $2q,4q,\dots,2^{r-1}q$. Since $t_1\notin V'$, adding $t_1$ with value $q$ proves the claim. ∎

**(c)** Write $n=2^r$. By Parseval $\sum_\xi x_\xi^2=n\sum_{t\ne0}w(t)^2$. Also $\sum_\xi x_\xi=0$, so $\sum_\xi x_\xi^2$ is $1/n$ times the sum of $(x_\xi-x_\eta)^2$ over unordered pairs. The $x_\xi$ are different integers of the same parity. In increasing order the $i$-th and $j$-th of them differ by at least $2\lvert i-j\rvert$. Since $\sum_{1\le i\lt j\le n}(j-i)^2=n^2(n^2-1)/12$,

$$
\sum_\xi x_\xi^2\ge\frac{n(n^2-1)}{3}, \tag{2}
$$
which gives the inequality. For the weights in (b) the sum of squares is $1+4+\dots+4^{r-1}=(4^r-1)/3$.

**The consequence.** By Corollary 5 such a net has the form $w(x+y)$ on $\mathbb F_2^r$ with $\hat w$ injective. Its off-diagonal weights satisfy $W\le2^r-1$, so $W=2^r-1$ by (a). By (b) all of $1,2,\dots,2^{r-1}$ occur as absolute values, so $r\le1$. ∎

## Proof of Theorem 8

(2) implies (1), because a Cayley graph is vertex-transitive.

**(1) implies (3).** Let $\Gamma$ be the automorphism group of the graph, $K$ its adjacency matrix, and use the notation of Lemma 11 for $\Gamma$. The $2^r$ simple eigenvalues give $\lvert A\rvert=2^r$, so $\hat A\cong\mathbb F_2^r$ and the fibres of $\pi:X\to\hat A$ have $m$ elements. Write $\hat A$ additively. For $b\in\hat A$ the number

$$
d(b)=\bigl\lvert\lbrace y: y\text{ adjacent to }x\text{ and }\pi(y)=\pi(x)+b\rbrace\bigr\rvert
$$
does not depend on $x$, because $\pi(gx)=\theta(g)+\pi(x)$ and $\Gamma$ is transitive. It is at most $m$. The simple eigenvector of $\chi\in A$, scaled to the value 1 at $x_0$, is $x\mapsto\chi(\pi(x))$, where $\chi$ is read as a character of $\hat A$. Its eigenvalue is $\sum_bd(b)\chi(b)$. These $2^r$ numbers are different, and omitting the constant term $d(0)$ gives (3).

**(3) implies (2).** If $m=1$, take the Cayley graph of $\mathbb F_2^r$ with connection set $\lbrace t:d(t)=1\rbrace$. Its $2^r$ eigenvalues $D(\xi)$ are different. In particular the degree $D(0)$ is a simple eigenvalue, so the graph is connected. Let $m\ge3$.

For $t\ne0$ choose a set $S_t=-S_t\subset\mathbb Z/m$ with $d(t)$ elements. This is possible. The nonzero residues form $(m-1)/2$ pairs $\lbrace a,-a\rbrace$, and 0 is put into $S_t$ exactly when $d(t)$ is odd. Let $u(a)$ be the number of $t\ne0$ with $a\in S_t$, so $u(-a)=u(a)$. Define

$$
S_0=\lbrace a\ne0:\ u(a)+[a=1\text{ or }a=-1]\text{ is odd}\rbrace .
$$
Then $S_0=-S_0$ and $0\notin S_0$. The Cayley graph with connection set $\bigcup_t\lbrace t\rbrace\times S_t$ is simple and undirected. Let $\zeta$ be a primitive $m$-th root of unity and $R=\mathbb Z[\zeta]$. The eigenvalues are

$$
L(\xi,j)=\sum_t(-1)^{\xi(t)}\sum_{a\in S_t}\zeta^{ja}.
$$
Modulo $2R$ the signs disappear, and by the choice of $S_0$

$$
L(\xi,j)\equiv\sum_a\bigl(u(a)+[a\in S_0]\bigr)\zeta^{ja}\equiv u(0)+\zeta^j+\zeta^{-j}\pmod{2R}.
$$
In particular $L(\xi',0)\equiv u(0)$. Suppose $L(\xi,j)=L(\xi',0)$ with $j\ne0$. Then $\zeta^j+\zeta^{-j}=\zeta^{-j}(1+y)$ with $y=\zeta^{2j}$ lies in $2R$. As $m$ is odd, $y\ne1$ and $y$ has odd order $q$. We have $1+y=(1-y^2)/(1-y)$, and $1-y=1-(y^2)^{(q+1)/2}$ is a multiple of $1-y^2$ in $R$. So $1+y$ is a unit of $R$. But a unit in $2R$ would make $1/2$ an algebraic integer, a contradiction.

So the $2^r$ integers $L(\xi,0)=\lvert S_0\rvert+D(\xi)$ differ from every $L(\xi',j)$ with $j\ne0$, and by (3) they differ from each other. They are simple eigenvalues, and by Theorem 3 there are no others. The degree $L(0,0)$ is one of them. In a regular graph the multiplicity of the degree is the number of components, so the graph is connected.

**The inequality.** Let $n=2^r\ge2$, $h(t)=d(t)-m/2$ for $t\ne0$, $h(0)=0$, and $H(\xi)=\sum_th(t)(-1)^{\xi(t)}$. For $\xi\ne0$ we have $\sum_{t\ne0}(-1)^{\xi(t)}=-1$, so $H(\xi)=D(\xi)+m/2$. The $n-1$ numbers $H(\xi)$ with $\xi\ne0$ are therefore different, and their differences are even integers. The argument for (2), applied to $n-1$ numbers and their mean, shows that the sum of their squares is at least $(n-1)((n-1)^2-1)/3=n(n-1)(n-2)/3$. By Parseval

$$
\frac{n(n-1)(n-2)}{3}\le\sum_\xi H(\xi)^2=n\sum_{t\ne0}\Bigl(d(t)-\frac m2\Bigr)^2\le\frac{n(n-1)m^2}{4}. \tag{3}
$$
So $3m^2\ge4(n-2)=2^{r+2}-8$. ∎

## Proof of Corollary 9

The set $\lbrace0,\dots,m\rbrace$ grows with $m$, so condition (3) of Theorem 8 passes from $m$ to every larger odd number. This gives $m_r$, once (a) is known.

(a) By Theorem 6(c) the function $d$ with values $1,2,\dots,2^{r-1}$ on a basis and 0 elsewhere has an injective transform.

(b) For $r\le1$ every odd $m$ satisfies $m\ge2^{r-1}$. For $r=2$ the inequality gives $3m^2\ge8$, so $m\ge3$. For $r=3$ it gives $3m^2\ge24$, so $m\ge3$, and $m=3$ is excluded as follows. By (3) with $n=8$, $\sum_{t\ne0}(d(t)-3/2)^2\ge14$. Each of the seven terms is $9/4$ or $1/4$, and with at least one term $1/4$ the sum is at most $6\cdot9/4+1/4=13.75$. So all values of $d$ are 0 or 3, and $d/3$ is a function with values 0 and 1 whose transform is injective on $\mathbb F_2^3$. Its total weight is at most 7, so by Theorem 7 it takes the values 1, 2, 4, a contradiction. So $m_3\ge5$, and $m_3=5$ by (a).

(c) A function supported on a basis with positive integer values $a_1,\dots,a_r$ has an injective transform if and only if the $2^r$ subset sums of $a_1,\dots,a_r$ are different. Let $A_4=\lbrace3,5,6,7\rbrace$, with subset sums $0,3,5,6,7,8,9,10,11,12,13,14,15,16,18,21$, and $A_{r+1}=\lbrace1\rbrace\cup2A_r$. The parity of a subset sum of $A_{r+1}$ tells whether 1 was used, so by induction the subset sums of every $A_r$ are different. The largest element of $A_r$ is $7\cdot2^{r-4}$. For $r=4$ take $m=7\lt8$. For $r\ge5$ take $m=7\cdot2^{r-4}+1$, which is odd and less than $2^{r-1}$.

(d) Take $d=3,5,6,7$ on the basis $e_1,\dots,e_4$ and the sets

$$
S_{e_1}=\lbrace0,\pm1\rbrace,\quad S_{e_2}=\lbrace0,\pm1,\pm2\rbrace,\quad S_{e_3}=\lbrace\pm1,\pm2,\pm3\rbrace,\quad S_{e_4}=\mathbb Z/7,
$$
with all other $S_t$ empty, including $S_0$. The graph is simple and its degree is $3+5+6+7=21$. The eigenvalues with $j=0$ are $\pm3\pm5\pm6\pm7$, which are 16 different numbers by (c). For $j\ne0$ let $c_\xi(a)=\sum_t(-1)^{\xi(t)}[a\in S_t]$, so that $L(\xi,j)=\sum_ac_\xi(a)\zeta^{ja}$ with a primitive seventh root of unity $\zeta$. If this were a rational number $q$, the polynomial $\sum_{a=0}^6c_\xi(a)T^a-q$ would be a rational multiple of $1+T+\dots+T^6$, and $c_\xi(1)=c_\xi(2)$. But only $S_{e_1}$ separates 1 from 2, so $c_\xi(1)-c_\xi(2)=\pm1$. Hence all eigenvalues with $j\ne0$ are irrational and the 16 integers are simple. There are no further simple eigenvalues by Theorem 3, and the graph is connected because its degree is a simple eigenvalue. ∎

## Proof of Proposition 10

(a) The characteristic polynomial is $x^3-x^2-2x+1$. Its values at $1$ and $-1$ are $-1$ and $1$, so it has no rational root and is irreducible over $\mathbb Q$. The three eigenvalues are simple. If an eigenvector vanished at a node $x$, then $v_x(K)\lt3$ by Theorem 1, and the span of the $K^j\delta_x$ would be a proper nonzero invariant subspace defined over $\mathbb Q$, which contradicts irreducibility. So $v_x(K)=3$ for all $x$. The only nonzero diagonal entry belongs to the third node, so an automorphism fixes it, then its only neighbour, then the first node.

(b) Let $B$ be the weight matrix and $D$ the diagonal matrix of its row sums, so $W=D^{-1}B$. The matrix $Q=D^{-1/2}BD^{-1/2}$ is symmetric, and $W^j\delta_x$ is a multiple of $D^{-1/2}Q^j\delta_x$ with the same factor for all $j$. So the visible dimensions of $W$ are those of $Q$, and they can be read from eigenvectors of $W$ by Theorem 1. The transposed matrix $W^{\mathsf T}$ gives the same dimensions, because $(W^{\mathsf T})^j\delta_x$ is a multiple of $D^{1/2}Q^j\delta_x$. Replacing $W$ by $(1-\varepsilon)I+\varepsilon W$ with $\varepsilon\ne0$ does not change the spans.

The row sums are $12c$ at the centre and $5+c$ at the outer jewels. The adjacency matrix of the icosahedron has the eigenvalues $5,\sqrt5,-1,-\sqrt5$ with multiplicities $1,3,5,3$. Functions that vanish at the centre and have sum zero on the 12 vertices give the eigenvalues

$$
\frac{\sqrt5}{5+c},\qquad\frac{-1}{5+c},\qquad\frac{-\sqrt5}{5+c}
$$
of $W$. Functions that are constant on the 12 vertices give the eigenvalues $1$ and $-c/(5+c)$ of the matrix with rows $(0,1)$ and $(c,5)/(5+c)$.

An outer jewel sees each of these eigenspaces. For the first three this is Theorem 1 applied to the icosahedron, whose symmetry is transitive. A radial eigenvector that vanished on the outer shell would vanish at the centre as well, by the eigenvalue equation at an outer jewel. The centre sees only the two radial eigenvalues, which are different, and it does see them, because an eigenvector that vanished at the centre would vanish on the shell by the eigenvalue equation at the centre. So the centre has visible dimension 2. The outer jewel has 5 unless $-c/(5+c)$ equals $-1/(5+c)$ or $-\sqrt5/(5+c)$, that is, $c=1$ or $c=\sqrt5$. In these two cases two of the five eigenvalues coincide and it has 4.

The stabiliser of an outer jewel in the icosahedral group has five orbits on the 13 nodes: the jewel, its 5 neighbours, the 5 neighbours of the opposite jewel, the opposite jewel, and the centre. Theorem 2(c) gives the bound 5. ∎

## Earlier work and what is added here

The original papers marked † were not consulted. Their results are quoted from the survey by Liu and Zhou, *Eigenvalues of Cayley graphs*, whose theorem numbers are given.

- M. Petersdorf and H. Sachs, *Spektrum und Automorphismengruppe eines Graphen*, Combinatorial Theory and its Applications III (Balatonfüred 1969), North-Holland, 1970, 891–907.† The sign argument for simple eigenvalues of vertex-transitive graphs.
- H. Sachs and M. Stiebitz, *Simple eigenvalues of transitive graphs*, Studia Sci. Math. Hungar. 17 (1982), 77–90.† For graphs with loops and parallel edges on $2^em$ vertices there are at most $2^e$ simple eigenvalues, and connected examples attain this for every order (survey, Theorem 8). If all eigenvalues are simple, then $n=2^e$, the degree is at least $2^e-1$, parallel edges occur for $n\gt2$, and the automorphism group is an elementary abelian 2-group for $n\gt1$ (survey, Theorem 12).
- H. Sachs and M. Stiebitz, *Konstruktion schlichter transitiver Graphen mit maximaler Anzahl einfacher Eigenwerte*, Math. Nachr. 100 (1981), 145–150. [doi:10.1002/mana.19811000107](https://doi.org/10.1002/mana.19811000107) The title announces simple transitive graphs with the largest number of simple eigenvalues, the subject of Theorem 8. The text was not available to us. We also had no access to the monograph by D. Cvetković, M. Doob, I. Gutman and A. Torgašev, *Recent Results in the Theory of Graph Spectra*, North-Holland, 1988, which reports on work of Sachs and Stiebitz.
- G. Criscuolo, C. M. Kwok, A. Mowshowitz and R. Tortora, *The group and the minimal polynomial of a graph*, J. Combin. Theory Ser. B 29 (1980), 293–302.† [doi:10.1016/0095-8956(80)90086-6](https://doi.org/10.1016/0095-8956(80)90086-6) A vertex-transitive graph has at most as many distinct eigenvalues as its group has orbits on ordered pairs (survey, Theorem 13).
- A. Mowshowitz, *The group of a graph whose adjacency matrix has all distinct eigenvalues*, in F. Harary (ed.), Proof Techniques in Graph Theory, Academic Press, 1969, 109–110. Known to us only through later citations. If all eigenvalues are distinct, every automorphism is an involution.
- X. Liu and S. Zhou, *Eigenvalues of Cayley graphs*, [arXiv:1809.09829](https://arxiv.org/abs/1809.09829). Theorems 7–13 on simple eigenvalues and Problem 1 in Section 14.
- M. Shi, H. Zhu, P. Solé and G. D. Cohen, *How many weights can a linear code have?*, Des. Codes Cryptogr. 87 (2019), 87–95, [arXiv:1802.00148](https://arxiv.org/abs/1802.00148). For nonnegative integral $w$ the numbers $n(\xi)$ in the proof of Theorem 7 are the weights of the binary linear code whose generator matrix has the column $t$ repeated $w(t)$ times. The second proof of their Theorem 1 uses the repetitions $1,2,\dots,2^{k-1}$ to get $2^k-1$ different nonzero weights.
- T. L. Alderson, *A note on full weight spectrum codes*, Trans. Comb. 8 (2019), no. 3, 15–22, [arXiv:1807.11798](https://arxiv.org/abs/1807.11798). A $k$-dimensional code of length $n$ in which every weight $1,\dots,n$ occurs exists if and only if $n\lt2^k$ (Corollary 3.12).
- A. Haily and D. Harzalla, *On the automorphism group of distinct weight codes*, Intelligent Information Management 7 (2015), 80–92. [doi:10.4236/iim.2015.72008](https://doi.org/10.4236/iim.2015.72008) Up to a permutation of the coordinates there is only one binary linear code of length $2^k-1$ and dimension $k$ whose codewords have different weights (Theorem 4). In the language above this is Theorem 7(b) for nonnegative $w$, with a different proof.
- S. Steinerberger, *Some remarks on the Erdős distinct subset sums problem*, Int. J. Number Theory 19 (2023), 1783–1800, [arXiv:2208.12182](https://arxiv.org/abs/2208.12182). For weights $a_1,\dots,a_r$ on a basis, Theorem 6(c) says that $\hat w$ is injective exactly when the subset sums of $\lvert a_1\rvert,\dots,\lvert a_r\rvert$ are different. The introduction of the paper gives $\sum a_i\ge2^r-1$ and, as a well-known argument, $\sum a_i^2\ge(4^r-1)/3$ for positive integers with this property. The set $\lbrace3,5,6,7\rbrace$ of Corollary 9 is the standard solution with four elements and least maximum, see [A276661](https://oeis.org/A276661).

Known in content before this note are Theorem 1, the character-theoretic part of Theorem 2 and its orbit bound for transitive groups, the bound on simple eigenvalues in Theorem 3, the implication from a simple spectrum to $N=2^r$ and an elementary abelian group in Corollary 5, Theorem 7(a) and (b) and the consequence for ordinary graphs when the weights are nonnegative, and Theorem 7(c) for weights on a basis. The step from nonnegative to signed weights in Theorem 7(b) is the short reduction at the start of its proof.

We found no source for the following statements: the list of symmetry groups in Theorem 4, the exact range of values in Theorems 2(a) and 6(d), Theorem 7(c) for arbitrary supports, Theorem 8, and Corollary 9. The search was short and two of the closest papers were not available, so no claim of priority is made.

Problem 1 of the survey quotes a conjecture of Sachs and Stiebitz (1982): a vertex-transitive graph of order $n=2^em$ with $2^e$ simple eigenvalues exists if and only if $m\ge2^{e-1}$. The survey attaches the remark that loops and parallel edges are allowed. With parallel edges the "only if" half fails already for $n=4$, because the weights 1 and 2 on a basis of $\mathbb F_2^2$ give the four simple eigenvalues $\pm1\pm2$. This agrees with Theorem 8 of the survey, which provides examples with parallel edges for every order. For simple graphs Corollary 9 answers the question. The "if" half is true for every $e$, and the "only if" half is true exactly for $e\le3$. The survey reports proofs of the "if" half by Sachs and Stiebitz for $e=2$ and for $m$ a product of $e$ odd factors, each at least 3.

## Finite checks

The program [visible-dimension-transitive-nets.py](visible-dimension-transitive-nets.py) uses exact arithmetic only. It runs 111 checks.

- *Theorems 1 to 3.* For 36 transitive actions, among them all groups named above, one test net each has the visible dimension predicted from the character table. All nodes are tested up to $N=16$ and three nodes beyond. For $N\le13$ the number of distinct eigenvalues of the same matrix is computed separately from traces of powers.
- *Theorems 3 and 4.* For $N\le6$ all transitive groups generated by two permutations are listed, up to relabelling the nodes, which gives 98 different invariance patterns. For one test net in each pattern the bound holds, and it is attained exactly when the full automorphism group, found by exhaustive search, is of type A or B. The explicit matrix of Theorem 3 is checked for every $N\le48$. Fifteen groups with $m\ge3$ on up to 24 nodes, and $(\mathbb Z/2)^r$ for $r\le4$, are checked to be the full automorphism groups of nets attaining the bound.
- *Theorem 6.* The counts 7, 64, 22, 20 and 8 on $\mathbb F_2^6$, every value from 1 to 22, 20 and 8, and the statement about the rotations of §39.20.
- *Theorem 7.* All signed integer weights of total absolute value at most $2^r-1$ for $r\le3$. For $r=3$ there are 48639 of them, and the 1344 injective ones are exactly those of Theorem 7(b).
- *Theorem 8 and Corollary 9.* The construction in the proof for 230 choices of $(r,m,d)$, with eigenvalues compared in $\mathbb Z[\zeta_m]$. The 112-vertex graph as an explicit matrix.
- *Proposition 10.* Both examples, with bond weights $1$, $2$, $1/2$ and $\sqrt5$.

Two results are computed and not proved by hand.

- For $r=4$ no function $d$ with values in $\lbrace0,\dots,5\rbrace$ has an injective transform. Inequality (3) leaves 1,395,392,512 functions, and most of the values of such a function are 0 or 5. The positions of the other values are taken up to $GL_4(\mathbb F_2)$, which leaves 3,014,656 functions to test. So $m_4=7$. A function with largest value 6 exists, so 6 is the smallest possible largest weight for $r=4$.
- For $r=5$ a function with largest value 8 exists, and for $r=6$ one with largest value 21. With (3) this gives $m_5\in\lbrace7,9\rbrace$ and $11\le m_6\le21$. Whether $m_5$ is 7 or 9 is open here.

The checks test one net per symmetry pattern and finitely many sizes. They do not prove the statements for all $N$, all $r$ or all weights. The proofs above do that. The checks do not test the literature statements or the physical reading of the nets in the book.

## Running the program

Run from the repository root. Python 3.10 or later is needed, and the program was run with Python 3.13. Only the standard library is used and no files are read. The run takes about 8 seconds of processor time.

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/visible-dimension-transitive-nets.py
```

Each check prints one line, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`. The last line is `111 checks, 0 failures`. The exit status is 1 if any check fails.
