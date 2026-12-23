# Three disjoint Fano planes over the field with four elements

A state of the 64-state cell in Chapter 38 of *Geometric Intuition for Quantum Computing* is a vector with three coordinates in the field with four elements. The book splits the 63 nonzero vectors into three channels of 21. This note shows that each channel consists of the multiples of the seven nonzero vectors of a binary subspace, so it is a Fano plane inside the projective plane with 21 points. The rule for the 27 states without a zero coordinate, which the book introduces as a symmetry-breaking choice, is then forced up to the names of the axes. The three planes determine a field with 64 elements, and this field accounts for the symmetry of the splitting. The same kind of splitting exists exactly in odd dimensions, so it returns at depth 3 of the recursion and not at depth 2.

## 1. The question

[Section 38.50](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s50-punctured-bare-binary-3x21-plus-1-wormhole-42-polar-duality.md) of *Geometric Intuition for Quantum Computing* writes a state $w\in\lbrace0,\dots,63\rbrace$ as $w=q_0+4q_1+16q_2$ with digits $q_i\in\lbrace0,1,2,3\rbrace$. It takes $42=(2,2,2)$ as origin and uses the offsets $\delta_i=q_i\oplus2$, where $\oplus$ is the bitwise sum without carry. The 63 states with $\delta\ne0$ are put into channels $k=0,1,2$ of 21 states each:

- if only $\delta_i\ne0$, the channel is $i$ (3 states per channel);
- if only $\delta_i=0$, the channel is $i$ (9 states per channel);
- if all three offsets are nonzero, the channel is $(\delta_0+\delta_1+\delta_2)\bmod3$ (9 states per channel).

The first two rules treat the three axes alike. The third one does not, and the section calls it an explicit symmetry-breaking indexing. It also groups nine seven-element pieces into three channels of three by the identity $2^3+1=3^2$, and it repeats the split of a cell at every depth $K$ of a recursion with $64^K$ states.

Four questions follow. Is the third rule arbitrary? What symmetry is left? Is there a group behind the arrangement of nine as 3 × 3? Does the splitting recur at depth $K$? Theorems 1 to 4 answer the first two questions, Theorems 5 to 9 the third, and Theorems 10 and 11 with Corollary 13 the fourth.

## 2. Definitions

**Fields.** $q$ is a prime power and $E/F$ is an extension of finite fields of degree $m$ with $\lvert F\rvert=q$. For $m=2$ write $\bar x=x^q$, the automorphism of $E$ of order 2. The field with four elements is $\mathbb F_4=\lbrace0,1,\omega,\omega^2\rbrace$ with $\omega^2=\omega+1$ and $\bar x=x^2$. Every $\lambda\in\mathbb F_4^\times$ satisfies $\lambda^3=1$ and $\bar\lambda=\lambda^{-1}$. $X^\times$ denotes the set of nonzero elements of $X$.

**Projective spaces.** Let $V$ be an $E$-space of dimension $n\ge1$. $PG(V)$, also written $PG(n-1,q^m)$, is the set of one-dimensional $E$-subspaces $[v]=Ev$. For $S\subset V$ put $[S]=\lbrace[v]:0\ne v\in S\rbrace$. *Lines* of $PG(V)$ are the sets $[P]$ with $\dim_EP=2$.

**Forms and copies.** A *form* of $V$ is an $F$-subspace $W$ with $\dim_FW=n$ that spans $V$ over $E$. A *copy* of $PG(n-1,q)$ in $PG(V)$ is a set $[W]$ with $W$ a form. For $m=2$, $n=3$ copies are called *Baer subplanes*. For $q=2$, $m=2$, $n=3$ a copy has 7 points and is a *Fano subplane*. If $m=2$ and $W$ is a form with basis $w_1,\dots,w_n$, let $s_W(\sum a_iw_i)=\sum\bar a_iw_i$. This is the *Baer involution* of $W$. It is additive, satisfies $s_W(av)=\bar a\,s_W(v)$, and fixes exactly the vectors of $W$. It is the only map with these three properties, because a form contains a basis of $V$. So it depends on $W$ and not on the choice of the basis.

**Partitions from a field.** Let $\gcd(m,n)=1$. Let $K$ be a field with $E\subset K\subset\mathrm{End}_E(V)$ and $\lvert K\rvert=q^{mn}$, where $E$ acts by scalars. Let $K_0$ be its subfield with $q^n$ elements and let $0\ne v\in V$. Put

$$
\Pi(K)=\lbrace[xK_0v]:x\in K^\times\rbrace. \tag{1}
$$

Lemma 2 shows that $\Pi(K)$ is a partition of $PG(V)$ into copies of $PG(n-1,q)$ and does not depend on $v$. A partition *comes from a field* if it equals $\Pi(K)$ for some $K$. In the literature these partitions are called classical or Singer partitions, because $K^\times/E^\times$ is a cyclic group that acts regularly on the points, a Singer cycle.

**The channels.** From here to the end of Section 8, $V=\mathbb F_4^3$ with coordinates $x_0,x_1,x_2$, unit vectors $e_0,e_1,e_2$ and indices mod 3, unless another $V$ is named. $PG(V)=PG(2,4)$ has 21 points. The label 0, 1, 2, 3 of an offset stands for $0,1,\omega,\omega^2$, so $\oplus$ is addition in $\mathbb F_4$. Put

$$
A_k=\lbrace x:\text{only }x_k\ne0\rbrace\cup\lbrace x:\text{only }x_k=0\rbrace,\qquad T_c=\lbrace x:x_0x_1x_2=c\rbrace\quad(c\in\mathbb F_4^\times).
$$

If all offsets are nonzero, the label $a$ is the element $\omega^{a-1}$, so $x_0x_1x_2=\omega^{\delta_0+\delta_1+\delta_2-3}=\omega^{\delta_0+\delta_1+\delta_2}$. Hence the channels of the book are

$$
Ch_k=A_k\cup T_{\omega^k},\qquad k=0,1,2. \tag{2}
$$

$\lvert A_k\rvert=3+9=12$ and $\lvert T_c\rvert=9$. All these sets are stable under multiplication by $\omega$, which the book calls the phase rotation. So each $[Ch_k]$ has $21/3=7$ points.

**Monomial maps.** For a permutation $\sigma$ of $\lbrace0,1,2\rbrace$ let $P_\sigma$ be the linear map with $P_\sigma e_k=e_{\sigma(k)}$. Let $\kappa(x)=(\bar x_0,\bar x_1,\bar x_2)$. For a diagonal matrix $d$ the map $dP_\sigma\kappa$ applies $\kappa$ first.

## 3. Results

**Theorem 1 (the channels are Fano planes).** For $\lbrace i,j,k\rbrace=\lbrace0,1,2\rbrace$ and $c\in\mathbb F_4^\times$ the set

$$
W(k,c)=\lbrace a\,e_k+u\,e_i+c\bar u\,e_j:a\in\mathbb F_2,\ u\in\mathbb F_4\rbrace \tag{3}
$$

is a binary form of $V$, it does not change if $i$ and $j$ are exchanged, and $\mathbb F_4^\times\cdot W(k,c)^\times=A_k\cup T_c$. So each $[Ch_k]$ is a Fano subplane, $PG(2,4)$ is the disjoint union of the three, and the 63 nonzero vectors are the disjoint union of nine sets $W_i^\times$ with $W_i$ a binary subspace of dimension 3, namely the $\omega^jW(k,\omega^k)^\times$.

**Theorem 2 (the third rule is forced).** Let $S$ be a set of three points of $PG(2,4)$ with all coordinates nonzero. Then $[A_k]\cup S$ is a Fano subplane if and only if $S=[T_c]$ for some $c$. The nine points with nonzero coordinates can be split into three labelled triples $S_0,S_1,S_2$ in $9!/(3!)^3=1680$ ways. Exactly 6 of these make all three sets $[A_k]\cup S_k$ Fano subplanes, namely the level sets of $x_0x_1x_2$ in any order. If two of the three sets are Fano subplanes, so is the third. The group $S_3$ of axis permutations acts simply transitively on the six solutions.

**Theorem 3 (invariance under one phase).** Let $D=\mathrm{diag}(1,\omega,\omega^2)$. The Fano subplanes $\Phi$ with $D\Phi=\Phi$ are exactly the nine sets $[A_k\cup T_c]$. The partitions of $PG(2,4)$ into three Fano subplanes that are invariant under $D$ are exactly the six of Theorem 2.

**Theorem 4 (the axis symmetry is twisted).** Let $d$ be an invertible diagonal matrix, $\sigma\in S_3$ and $t\in\mathbb Z/3$.

- (a) $dP_\sigma$ maps $Ch_k$ onto $Ch_{\sigma(k)}$ for all $k$ if and only if $\sigma(k)=k+t$ and $\det d=\omega^t$ for some $t$.
- (b) $dP_\sigma\kappa$ maps $Ch_k$ onto $Ch_{\sigma(k)}$ for all $k$ if and only if $\sigma(k)=-k+t$ and $\det d=\omega^t$ for some $t$.
- (c) A map $dP_\sigma$ or $dP_\sigma\kappa$ that permutes the channels is of type (a) or (b). These maps form a group of order 54. It maps onto the axis group $S_3$, and the kernel $\lbrace d:\det d=1\rbrace$ has order 9.

So channel labels can move exactly as the axes do. A rotation of the axes by $t\ne0$ needs a phase factor. A transposition needs the exchange of $\omega$ and $\omega^2$. For the transposition that fixes axis 0 this is enough, and the other two need a phase factor as well.

**Theorem 5 (two disjoint Baer subplanes).** Let $q$ be a prime power, $E=\mathbb F_{q^2}$, $V=E^3$, let $[W_0],[W_1]$ be disjoint Baer subplanes with Baer involutions $s_0,s_1$, and $g=s_1s_0\in GL_3(E)$. Then $K=E[g]$ is a field with $q^6$ elements, and $\Pi(K)$ is the only partition from a field that contains both $[W_0]$ and $[W_1]$. It has $q^2-q+1$ members.

The restriction to partitions from a field is needed. For $q=3$ an exhaustive computation finds 27 partitions into Baer subplanes through every disjoint pair, and only one of them comes from a field.

**Theorem 6 (all partitions of $PG(2,4)$).**

- (a) The complement of two disjoint Fano subplanes of $PG(2,4)$ is a Fano subplane.
- (b) $K\mapsto\Pi(K)$ is a bijection from the fields $K$ with $\mathbb F_4\subset K\subset\mathrm{End}_{\mathbb F_4}(V)$, $\lvert K\rvert=64$, to the partitions of $PG(2,4)$ into three Fano subplanes.
- (c) There are exactly 960 such partitions, and $PGL_3(4)$ permutes them transitively. The stabiliser of $\Pi(K)$ in $GL_3(4)$ is $K^\times\rtimes\mathrm{Gal}(K/\mathbb F_4)$, of order 189. In $PGL_3(4)$ it is the normaliser $C_{21}\rtimes C_3$ of the Singer cycle $K^\times/\mathbb F_4^\times$, of order 63. If conjugations are allowed as well, in $P\Gamma L_3(4)$, it has order 126.
- (d) $K^\times$ acts regularly on the 63 nonzero vectors and permutes the three planes cyclically.
- (e) There are 360 Fano subplanes. Each is disjoint from exactly 16 others and lies in exactly 8 partitions.
- (f) For the book's partition $K=\mathbb F_4[g]$ with $g(x,y,z)=(\omega y,z,\omega x)$, and $g^3=\omega^2$.

**Corollary 7 (the number of disjoint partners).** In $PG(2,q^2)$ every Baer subplane is disjoint from exactly $q^4(q-1)^3(q+1)/3$ others. This is 16 for $q=2$ and 864 for $q=3$.

**Theorem 8 (the field with eight elements).** Let $W_1,\dots,W_9$ be the nine subspaces of Theorem 1, or more generally all binary forms $W$ with $[W]\in\Pi(K)$ for a fixed $K$ as in Theorem 6. Let $K_0\subset K$ be the subfield with 8 elements.

- (a) The $\mathbb F_2$-linear maps $A$ of $V$ with $AW_i\subset W_i$ for all nine $i$ are the multiplications by elements of $K_0$.
- (b) Any four of the nine conditions imply all of them.
- (c) For any three of the nine subspaces, the algebra of maps preserving them is isomorphic to the algebra $M_3(\mathbb F_2)$ of $3\times3$ matrices.

**Theorem 9 (nine is not 3 × 3 as a group).** The $\mathbb F_2$-linear bijections of $V$ that permute the nine subspaces form the group $\Gamma L_2(8)$ of $K_0$-semilinear bijections, of order 10584. It induces a group of order 1512 on the nine subspaces. A generator of the group $\mu_9$ of ninth roots of unity in $K$ permutes them in one 9-cycle, and its cube is a phase rotation. No subgroup acts regularly on the nine subspaces and is isomorphic to $\mathbb Z/3\times\mathbb Z/3$.

**Theorem 10 (all dimensions).** Let $m,n\ge1$. $PG(n-1,q^m)$ is a disjoint union of copies of $PG(n-1,q)$ if and only if $\gcd(m,n)=1$. The number of copies is then

$$
\frac{(q^{mn}-1)(q-1)}{(q^m-1)(q^n-1)}. \tag{4}
$$

**Theorem 11 (largest disjoint families for $m=2$).**

- (a) The largest number of pairwise disjoint copies of $PG(n-1,q)$ in $PG(n-1,q^2)$ is $\lfloor(q^n+1)/(q+1)\rfloor$. For odd $n$ this is $(q^n+1)/(q+1)$ and the copies cover everything. For even $n$ it is $(q^n-1)/(q+1)$.
- (b) Let $n$ be even, $L=\mathbb F_{q^n}$ and $V=L^2$, an $\mathbb F_{q^2}$-space of dimension $n$. The sets $W_c=\lbrace(x,cx^q):x\in L\rbrace$ with $c\in L^\times$ are forms. $[W_c]=[W_{c'}]$ if $c'/c$ lies in the subgroup of order $q+1$ of $L^\times$, and otherwise the two are disjoint. This gives $(q^n-1)/(q+1)$ copies. The points not covered are those of $L\times0$ and $0\times L$.
- (c) For even $n$, every family of $(q^n-1)/(q+1)$ pairwise disjoint copies leaves a set of points that is the union of two disjoint subspaces $PG(n/2-1,q^2)$.

**Theorem 12 (a partition that does not come from a field).** Let $\mathbb F_{1024}=\mathbb F_2[\theta]$ with $\theta^{10}=\theta^3+1$, regarded as a space of dimension 5 over $\mathbb F_4=\lbrace0,1,\theta^{341},\theta^{682}\rbrace$. Let $W$ be the $\mathbb F_2$-span of $1,\theta^4,\theta^{202},\theta^{212},\theta^{280}$, and let $\mu_{33}$ be generated by $\theta^{31}$. The sets $[\zeta W]$, $\zeta\in\mu_{33}$, are 11 pairwise disjoint copies of $PG(4,2)$ that cover the 341 points of $PG(4,4)$. This partition does not come from a field.

**Corollary 13 (the recursion).** A state of depth $K$ is an address, a sequence of $K$ states of the cell, one for each layer. The three offsets of every layer together identify the $64^K$ addresses with $\mathbb F_4^{3K}$, and $(42,\dots,42)$ is the origin.

- (a) The nonzero states are a disjoint union of sets $\mathbb F_4^\times\cdot W^\times$ with binary forms $W$ if and only if $K$ is odd. There are then $(8^K+1)/3$ channels, and this number is 3 only for $K=1$.
- (b) For $K=2$ at most 21 disjoint channels of this kind exist, each with 189 states. Every family of 21 leaves 126 states, the nonzero vectors of two complementary subspaces of dimension 3 over $\mathbb F_4$. For the family of Theorem 11(b) these are the addresses in which exactly one of the two layers is 42. By Theorem 1 each of the two subspaces splits into three Fano channels, so $4095=21\cdot189+6\cdot21$.

## 4. What this says about §38.50

- **The third rule.** The section states that no labelling of the 27 states with three nonzero offsets by axes is equivariant under bare axis permutations. This is correct, because $(1,1,1)$ is fixed by all of them. Theorem 2 adds that the rule is nevertheless the only one, up to the names of the axes, for which the channels are Fano planes. Theorem 4 adds that equivariance returns when phases and conjugation are allowed.
- **Nine as 3 × 3.** Theorem 1 gives nine pieces, three phases times three channels. This is a product of sets. The phases form the subgroup $\mu_3$ of $\mu_9$, the channels correspond to the quotient $\mu_9/\mu_3$, and $\mu_9$ is cyclic.
- **The nine chairs are a different object.** The section also divides the 64 voxels $(x,y,z)$, $0\le x,y,z\le3$, of a $4\times4\times4$ board. The voxel $(x,y,z)$ has the number $x+4y+16z$. Without the voxel 42 at $(2,2,2)$ they form nine chairs of seven voxels. These are the centre $\lbrace1,2\rbrace^3$ and the collar $\lbrace2,3\rbrace^3$, each without $(2,2,2)$, and seven arms. An arm is an octant $\lbrace2e_x,2e_x+1\rbrace\times\lbrace2e_y,2e_y+1\rbrace\times\lbrace2e_z,2e_z+1\rbrace$ with $e\in\lbrace0,1\rbrace^3$, $e\ne(1,1,1)$, without its voxel $(1+e_x,1+e_y,1+e_z)$ nearest the middle of the board. Use the offsets of Section 1 as coordinates. The collar is $\mathbb F_2^3$ without 0 and the centre is $\omega^2\mathbb F_2^3$ without 0. Both lie over the Fano subplane $[\mathbb F_2^3]$. It contains $[e_0]$ and $[e_1]$, so it is not a channel. The arms are not of the form $U^\times$ with a binary subspace $U$: some digit of an arm takes only the values 0 and 1, so its offset has the labels 2 and 3, and the sum of two different vectors of the arm has label 0 or 1 there and lies outside the arm. Equation (38.50.2) of the section bundles the chairs in threes. Each bundle consists of an arm $e$ with a single 1, the arm $(1,1,1)-e$, and one more chair. This is the arm $(0,0,0)$ for $e=(1,0,0)$, the centre for $e=(0,1,0)$ and the collar for $e=(0,0,1)$. These bundles are not stable under the phase rotation. It sends voxel 0, with offset $(\omega,\omega,\omega)$ and in the first bundle, to voxel 21, with offset $(\omega^2,\omega^2,\omega^2)$ and in the second. So the theorems concern the 64 states and give no reading of the grouping of the chairs.
- **Depth.** The identity $4096=3\cdot1365+1$ of the section is arithmetic and is not affected. A set of 1365 states is not a copy of the binary geometry, which has 189 states at depth 2. By Corollary 13 the projective splitting fails at every even depth.

The section's interpretation of the punctured cell as a polar chart is a model assumption. This note neither supports nor refutes it.

## 5. Two lemmas

**Lemma 1.** Let $W$ be a form of $V$ (any $E/F$ of degree $m$, $\dim_EV=n$).

- (a) An $F$-basis of $W$ is an $E$-basis of $V$. If $0\ne v\in W$, $\lambda\in E$ and $\lambda v\in W$, then $\lambda\in F$. Hence $\lvert[W]\rvert=(q^n-1)/(q-1)$.
- (b) If $W'$ is a form with $[W']=[W]$, then $W'=\lambda W$ for some $\lambda\in E^\times$.

*Proof.* (a) A basis of $W$ consists of $n$ vectors that span the $n$-dimensional space $V$. The coordinates of $v$ and $\lambda v$ in this basis lie in $F$. Compare a nonzero coordinate. So each point of $[W]$ has exactly $q-1$ representatives in $W$.

(b) Let $w_1,\dots,w_n$ be a basis of $W$. For each $i$ there is $\lambda_i\ne0$ with $\lambda_iw_i\in W'$. These $n$ vectors are independent over $E$, so they are a basis of $W'$. For $i\ge2$ there is $\mu\ne0$ with $\mu(w_1+w_i)\in W'$. Its coordinates $\mu/\lambda_1$ and $\mu/\lambda_i$ lie in $F^\times$, so $\lambda_i/\lambda_1\in F$. Hence $W'=\lambda_1W$. ∎

**Lemma 2.** Let $\gcd(m,n)=1$ and let $K,K_0,v$ be as in definition (1).

- (a) $\Pi(K)$ is a partition of $PG(V)$ into copies of $PG(n-1,q)$, and (4) is the number of its members. It does not depend on $v$, and $K^\times$ permutes its members transitively as a cyclic group.
- (b) The forms $W$ with $[W]\in\Pi(K)$ are exactly the one-dimensional $K_0$-subspaces of $V$.
- (c) If $m\ge2$, every $F$-linear map $A$ of $V$ that maps each one-dimensional $K_0$-subspace into itself is multiplication by an element of $K_0$.

*Proof.* (a) $V$ is a $K$-space with $\lvert V\rvert=\lvert K\rvert$, so $V=Kv$ for every $v\ne0$. The subfield generated by $K_0$ and $E$ has a degree over $F$ divisible by $m$ and $n$, so it is $K$. It is the $E$-span of $K_0$, so $K_0v$ spans $V$ over $E$. Its $F$-dimension is $n$, so it is a form, and so is $xK_0v$ for $x\in K^\times$. Moreover $K_0\cap E=F$. The map $x\mapsto[xv]$ identifies the cyclic group $K^\times/E^\times$ with $PG(V)$, and $[xK_0v]$ with the coset of $x$ modulo the image of $K_0^\times$. That image has order $(q^n-1)/(q-1)$, and $K^\times/E^\times$ has order $(q^{mn}-1)/(q^m-1)$. This gives the partition and the number (4). Replacing $v$ by $yv$, $y\in K^\times$, permutes the cosets.

(b) By Lemma 1(b) the forms over $[xK_0v]$ are $\lambda xK_0v=K_0(\lambda xv)$, $\lambda\in E^\times$. Conversely a one-dimensional $K_0$-subspace is $K_0(xv)=xK_0v$ for some $x\in K^\times$.

(c) $V$ has dimension $m\ge2$ over $K_0$. Let $a,b$ be independent over $K_0$ and write $A(xa)=B(x)a$, $A(xb)=C(x)b$ with $F$-linear maps $B,C$ of $K_0$. For $c\in K_0^\times$ the vector $A(x(a+cb))=B(x)a+C(cx)b$ lies in $K_0(a+cb)$, so $C(cx)=cB(x)$ for all $x$. With $c=1$ we get $B=C$, and with $x=1$ we get $B(c)=cB(1)$. So $A$ is multiplication by $B(1)$ on $K_0a$ and by the same element on $K_0b$. Since $b$ was any vector independent of $a$, $A$ is multiplication by $B(1)$ on $V$. ∎

## 6. The channels: proofs of Theorems 1 to 4

*Proof of Theorem 1.* The map $u\mapsto\bar u$ is additive, so $W(k,c)$ is an $\mathbb F_2$-space of dimension 3. If $v=c\bar u$, then $u=c\bar v$, because $c\bar c=1$. So $i$ and $j$ can be exchanged. $W(k,c)$ contains $e_k$, $e_i+ce_j$ and $\omega e_i+c\omega^2e_j$. The last two have determinant $c\omega^2-c\omega=c\ne0$ in the coordinates $i,j$, so $W(k,c)$ spans $V$ and is a form.

Its nonzero elements are $e_k$, the vectors $ue_i+c\bar ue_j$ with $u\ne0$, and the vectors $e_k+ue_i+c\bar ue_j$ with $u\ne0$. The last ones have coordinate product $cu\bar u=c$. So $W(k,c)^\times\subset A_k\cup T_c$, and the right side is stable under $\mathbb F_4^\times$. By Lemma 1(a) the multiples of $W(k,c)^\times$ form a set of $7\cdot3=21=\lvert A_k\cup T_c\rvert$ vectors, so the two sets are equal. For fixed $W=W(k,\omega^k)$ the three sets $\omega^jW^\times$ are disjoint by Lemma 1(a). The three $Ch_k$ partition the nonzero vectors, because the $A_k$ exhaust the vectors with one or two nonzero coordinates and the $T_c$ the remaining ones. ∎

*Proof of Theorem 2.* "If" is Theorem 1. For "only if" let $[W]=[A_k]\cup S$ with a form $W$, and $\lbrace i,j,k\rbrace=\lbrace0,1,2\rbrace$. After multiplying $W$ by a scalar we may assume $e_k\in W$. Let $\Lambda=\lbrace w\in W:w_k=0\rbrace$. The points of $[W]$ with $x_k=0$ are the three points $[e_i+te_j]$, $t\in\mathbb F_4^\times$, and each has exactly one representative in $W$. So $\Lambda$ has 4 elements. All its nonzero elements have a nonzero $i$-coordinate, so $w\mapsto w_i$ is an additive bijection $\Lambda\to\mathbb F_4$. Hence $\Lambda=\lbrace ue_i+\varphi(u)e_j:u\in\mathbb F_4\rbrace$ with $\varphi$ additive and injective, and $\varphi(1)$, $\varphi(\omega)/\omega$, $\varphi(\omega^2)/\omega^2$ are the three different elements $t$. Put $c=\varphi(1)$. Then $\varphi(\omega)$ is not 0, not $c$ and not $c\omega$. So $\varphi(\omega)=c\omega^2=c\bar\omega$, and $\varphi(\omega^2)=\varphi(1)+\varphi(\omega)=c(1+\omega^2)=c\omega=c\overline{\omega^2}$. So $\varphi(u)=c\bar u$ and $W=\mathbb F_2e_k\oplus\Lambda=W(k,c)$. By Theorem 1, $S=[T_c]$.

A splitting $(S_0,S_1,S_2)$ therefore works if and only if every $S_k$ is one of the three level sets. The $S_k$ are disjoint, so this leaves the $3!=6$ orders. If two channels are Fano subplanes, two of the triples are different level sets and the third triple is the remaining one. The permutation $P_\sigma$ maps $A_k$ to $A_{\sigma(k)}$ and preserves every $T_c$. So it maps the solution $S_k=[T_{\tau(k)}]$, $\tau$ a bijection onto $\mathbb F_4^\times$, to the solution with $\tau\sigma^{-1}$. This action on the six bijections is simply transitive. ∎

It follows that no axis permutation except the identity preserves the book's partition.

*Proof of Theorem 3.* $D$ preserves all $A_k$, and $T_c$ because $\det D=1$. Conversely let $\Phi=[W]$ with $D\Phi=\Phi$. Then $DW$ is a form over the same points, so $DW=\lambda W$ by Lemma 1(b). Put $D'=\lambda^{-1}D$. Then $D'W=W$, and $D'$ is diagonal with the eigenvalues $1,\omega,\omega^2$ in some order, say on $e_k,e_i,e_j$. For $w\in W$ we have $(1+D'+D'^2)w=w_ke_k\in W$, because $1+1+1=1$ and $1+\omega+\omega^2=0$. As $W$ spans $V$, some $w_k$ is not 0. Multiplying $W$ by a scalar, we may assume $e_k\in W$. By Lemma 1(a), $w_k\in\mathbb F_2$ for all $w\in W$. So $W=\mathbb F_2e_k\oplus\Lambda$ with $\Lambda=\lbrace w\in W:w_k=0\rbrace$ of dimension 2, and $D'\Lambda=\Lambda$. Take $0\ne l=re_i+te_j\in\Lambda$. If $t=0$ or $r=0$, then $D'l$ is $\omega l$ or $\omega^2l$, which contradicts Lemma 1(a). So $rt\ne0$, and

$$
\Lambda=\lbrace0,l,D'l,D'^2l\rbrace=\lbrace rue_i+t\bar ue_j:u\in\mathbb F_4\rbrace=\lbrace u'e_i+c\bar u'e_j:u'\in\mathbb F_4\rbrace,\qquad c=t/\bar r.
$$

Hence $W=W(k,c)$ and $\Phi=[A_k\cup T_c]$.

If a partition into three Fano subplanes is invariant under $D$, then $D$ fixes the member that contains the fixed point $[e_0]$. A permutation of three objects with a fixed object and trivial cube is the identity. So all members are invariant, and they are three disjoint sets $[A_k\cup T_c]$. These have different $k$ and different $c$, which gives the six partitions of Theorem 2. All six are invariant. ∎

*Remark.* The cyclic axis rotation has the eigenvalues $1,\omega,\omega^2$ as well, so it is conjugate to $D$ in $GL_3(4)$ and also leaves exactly six partitions invariant. The book's partition is not one of them.

*Proof of Theorem 4.* Every $\sigma\in S_3$ has a unique form $\sigma(k)=\varepsilon k+t$ on $\mathbb Z/3$ with $\varepsilon=\pm1$, where $\varepsilon=1$ for rotations and $\varepsilon=-1$ for transpositions. We have $dP_\sigma A_k=A_{\sigma(k)}$, $\kappa A_k=A_k$, $dP_\sigma T_c=T_{c\det d}$ and $\kappa T_c=T_{\bar c}=T_{c^{-1}}$. So the image of $Ch_k$ is $A_{\sigma(k)}\cup T_{c}$ with $c=\omega^{k}\det d$ for $dP_\sigma$ and $c=\omega^{-k}\det d$ for $dP_\sigma\kappa$. It contains $A_{\sigma(k)}$. So if it is a channel, it is $Ch_{\sigma(k)}$, and this holds if and only if $\omega^{\sigma(k)}=c$. For all $k$ together this is the condition in (a), respectively (b). For each $\sigma$ exactly one of the two types occurs, with one value $t$ and $27/3=9$ matrices $d$. The maps of both types are closed under composition, so they form a group of order $6\cdot9=54$. The map to $\sigma$ is a homomorphism onto $S_3$, and its kernel is the case $\sigma=1$, $\det d=1$. ∎

*Remark.* If conjugation is applied last, as $\kappa dP_\sigma$, the condition becomes $\det d=\omega^{-t}$. A lift $M=dP_\sigma$ of a nontrivial rotation $\sigma(k)=k+t$ satisfies $M^3=\det d=\omega^t\ne1$. So the rotation of the channels has order 3 and each of its linear lifts of this type has order 9. An example is $g(x,y,z)=(\omega y,z,\omega x)$, with $\sigma(k)=k-1$ and $\det d=\omega^2$.

## 7. Partitions into Baer subplanes: proofs of Theorems 5 and 6

*Proof of Theorem 5.* The composition $g=s_1s_0$ of two semilinear maps with the same automorphism is $E$-linear, and $s_0gs_0=s_0s_1=g^{-1}$.

*$g$ has no eigenvalue in $E$.* For $\alpha\in E^\times$ let $m_\alpha=\dim_E\ker(g-\alpha)^3$, the multiplicity of $\alpha$ in the characteristic polynomial $f$ of $g$. From

$$
s_0(g-\alpha)s_0=g^{-1}-\bar\alpha=-\bar\alpha g^{-1}(g-\bar\alpha^{-1})
$$

we see that $s_0$ maps $\ker(g-\alpha)^j$ onto $\ker(g-\alpha^\ast)^j$ for all $j$, where $\alpha^\ast=\bar\alpha^{-1}$. So $m_\alpha=m_{\alpha^\ast}$. Suppose $f$ has a root in $E$. The remaining quadratic factor is irreducible or splits, so $\sum_\alpha m_\alpha$ is 1 or 3. Since the involution $\alpha\mapsto\alpha^\ast$ preserves $m_\alpha$ and the sum is odd, some eigenvalue satisfies $\alpha=\alpha^\ast$, that is, $\alpha\bar\alpha=1$. Then $U=\ker(g-\alpha)\ne0$ is mapped onto itself by $s_0$.

There is a nonzero $w\in U\cap W_0$. To see this take $0\ne v\in U$ and $\epsilon\in E\setminus F$. The vectors $v+s_0v$ and $\epsilon v+\bar\epsilon s_0v$ lie in $U$ and are fixed by $s_0$. If both were 0, then $(\epsilon-\bar\epsilon)v=0$, a contradiction. Now $s_1w=s_1s_0w=\alpha w$. In the cyclic group $E^\times$ of order $(q-1)(q+1)$ the elements $\mu^{1-q}$ form the subgroup of order $q+1$, which contains $\alpha$. Choose $\mu$ with $\mu^{1-q}=\alpha$. Then $s_1(\mu w)=\mu^q\alpha w=\mu w$, so $\mu w\in W_1$ and $[w]\in[W_0]\cap[W_1]$. This contradicts disjointness.

So the cubic $f$ is irreducible over $E$, and $K=E[g]\cong E[X]/(f)$ is a field with $q^6$ elements.

*Both planes belong to $\Pi(K)$.* Let $K_0\subset K$ be the subfield with $q^3$ elements and $0\ne v\in W_0$. Then $V=Kv$. Conjugation by $s_0$ maps the scalar $a\in E$ to $\bar a$ and $g$ to $g^{-1}$. So it induces an automorphism $\vartheta$ of the field $K$ with $\vartheta^2=1$ and $\vartheta\ne1$, which is the identity on $F$. The Galois group of $K/F$ is cyclic of order 6, generated by $x\mapsto x^q$. Its only element of order 2 is $x\mapsto x^{q^3}$, with fixed field $K_0$. So $\vartheta(x)=x^{q^3}$. From $s_0v=v$ we get $s_0(xv)=\vartheta(x)v$, hence $W_0=K_0v$. Since $s_1=gs_0$, we have $s_1(xv)=g\vartheta(x)v$. Choose $h\in K^\times$ with $hv\in W_1$, that is, $g\vartheta(h)=h$. For $x=hy$ we have $xv\in W_1$ if and only if $g\vartheta(h)\vartheta(y)=hy$, that is, $\vartheta(y)=y$. So $W_1=hK_0v$.

*Uniqueness.* Let $K'$ be a field with $[W_0],[W_1]\in\Pi(K')$, with $K_0'$ and $v'$ as in (1), and $\vartheta'(x)=x^{q^3}$ on $K'$. By Lemma 1(b) we can write $W_i=h_iK_0'v'$ with $h_i\in K'^\times$. The map $xv'\mapsto h_i\vartheta'(h_i^{-1}x)v'$ is additive, multiplies by $\bar a$ where $x$ is multiplied by $a\in E$, and fixes $W_i$ pointwise. So it is $s_i$. Hence $g=s_1s_0$ is multiplication by the element $h_1\vartheta'(h_1)^{-1}\vartheta'(h_0)h_0^{-1}$ of $K'$. So $K=E[g]\subset K'$, and $K=K'$ because both have $q^6$ elements. The number of members is (4) with $m=2$, $n=3$, that is, $(q^4+q^2+1)/(q^2+q+1)=q^2-q+1$. ∎

*Remark (a test).* Let $\Pi$ be a partition into Baer subplanes with involutions $s_0,s_1,\dots$. It comes from a field if and only if the maps $s_is_0$ commute with each other. If it comes from $K'$, all $s_is_0$ lie in $K'$ by the computation above. Conversely let them commute. Then all of them commute with $K=E[s_1s_0]$. As $V$ is one-dimensional over $K$, they lie in $K$. So $s_i(xv)=s_is_0\vartheta(x)v$, and as in the proof $W_i=h_iK_0v$. The program uses this test for $q=3$. It compares collineations, that is, maps up to scalars. This is enough, since $AB=\lambda BA$ for $3\times3$ matrices implies $\lambda^3=1$, and $\mathbb F_9^\times$ has no element of order 3.

*Proof of Theorem 6.* (a) For $q=2$ the partition of Theorem 5 has $q^2-q+1=3$ members. The third one is the complement of the first two.

(b) $\Pi(K)$ is a partition into three Fano subplanes by Lemma 2. A given partition $\lbrace\Phi_0,\Phi_1,\Phi_2\rbrace$ determines by Theorem 5 a field $K$ with $\Phi_0,\Phi_1\in\Pi(K)$, and $\Phi_2$ is the complement. So the map is surjective. By the uniqueness in Theorem 5 it is injective.

(c) $GL_3(4)$ acts on the fields $K$ by conjugation, and $A\Pi(K)=\Pi(AKA^{-1})$. Such fields exist, since $V\cong\mathbb F_{64}$ as an $\mathbb F_4$-space. Let $K,K'$ be two of them and $\iota:K\to K'$ an isomorphism. It maps the scalars $\mathbb F_4$ onto the scalars $\mathbb F_4$. After composing it with $x\mapsto x^2$ if necessary, it is the identity there. Then $A:xv\mapsto\iota(x)v$ is an $\mathbb F_4$-linear bijection with $AxA^{-1}=\iota(x)$ for $x\in K$, so $AKA^{-1}=K'$. This proves transitivity.

By (b), $A$ stabilises $\Pi(K)$ if and only if $AKA^{-1}=K$. Conjugation by $A$ is then an element of $\mathrm{Gal}(K/\mathbb F_4)$, a group of order 3. Every element occurs, realised by $\phi:xv\mapsto x^4v$ and its powers. The kernel consists of the invertible $K$-linear maps of the one-dimensional $K$-space $V$, that is, of $K^\times$. So the stabiliser is $K^\times\rtimes\langle\phi\rangle$, of order 189. As $\lvert GL_3(4)\rvert=63\cdot60\cdot48=181440$, there are $181440/189=960$ partitions. Scalars act trivially on points, so the stabiliser in $PGL_3(4)$ has order 63. It is the normaliser of $K^\times/\mathbb F_4^\times$, because $K^\times$ is the full preimage of this group and $K=K^\times\cup\lbrace0\rbrace$. For semilinear maps the same argument gives all of $\mathrm{Aut}(K)$, of order 6, hence order $63\cdot6=378$ and $378/3=126$ in $P\Gamma L_3(4)$.

(d) $V=Kv$ gives regularity. By Lemma 2(a) the group $K^\times$ permutes the three planes transitively as a cyclic group.

(e) $GL_3(4)$ is transitive on forms, since it is transitive on bases. By Lemma 1(b) the stabiliser of $[W]$ is $\mathbb F_4^\times\cdot GL(W)$, of order $3\cdot168=504$. So there are $181440/504=360$ Fano subplanes. Counting pairs of a partition and a member, each subplane lies in $960\cdot3/360=8$ partitions. By (a) and (b) each subplane disjoint from $\Phi$ lies with $\Phi$ in exactly one partition, and each partition through $\Phi$ contains two such subplanes. This gives 16.

(f) The maps $s_0(x,y,z)=(\bar x,\bar z,\bar y)$ and $s_1(x,y,z)=(\omega\bar z,\bar y,\omega\bar x)$ are semilinear and fix $W(0,1)=\lbrace(a,u,\bar u)\rbrace$ and $W(1,\omega)=\lbrace(\omega\bar u,a,u)\rbrace$ pointwise. So they are the Baer involutions of the channels 0 and 1. Their product $s_1s_0$ is $(x,y,z)\mapsto(\omega y,z,\omega x)$. By the remark after Theorem 4 its cube is $\omega^2$. ∎

*Proof of Corollary 7.* The arguments in (c) and (e) hold for every $q$, with $E=\mathbb F_{q^2}$, $\lvert K\rvert=q^6$ and the powers of $x\mapsto x^p$ in place of $x\mapsto x^2$, where $p$ is the characteristic. So there are $\lvert GL_3(q^2)\rvert/(3(q^6-1))=q^6(q^4-1)(q^2-1)/3$ partitions from a field. There are $\lvert PGL_3(q^2)\rvert/\lvert PGL_3(q)\rvert=q^3(q^3+1)(q^2+1)$ Baer subplanes, and $GL_3(q^2)$ permutes them transitively. By Theorem 5 every subplane disjoint from a given one lies with it in exactly one partition from a field, and each such partition has $q^2-q+1$ members. Counting ordered pairs of disjoint subplanes gives

$$
\frac{(q^2-q+1)(q^2-q)\cdot q^6(q^4-1)(q^2-1)/3}{q^3(q^3+1)(q^2+1)}=\frac{q^4(q-1)^3(q+1)}3
$$

partners for each subplane. ∎

## 8. The nine subspaces: proofs of Theorems 8 and 9

By Lemma 2(b) with $q=2$, $m=2$, $n=3$, the nine subspaces are the $63/7=9$ one-dimensional $K_0$-subspaces of $V$, a space of dimension 2 over $K_0\cong\mathbb F_8$.

*Proof of Theorem 8.* (a) is Lemma 2(c). For (b) and (c) let four of the subspaces be given. Name two of them $K_0a$ and $K_0b$. The third is spanned by some $ra+tb$ with $r,t\in K_0^\times$. Replacing $a,b$ by $ra,tb$, we may take it to be $K_0(a+b)$. The fourth is then $K_0(a+cb)$ with $c\in K_0\setminus\lbrace0,1\rbrace$. A map $A$ that preserves the first two has the form $A(xa+yb)=B(x)a+C(y)b$ with $\mathbb F_2$-linear maps $B,C$ of $K_0$. It preserves the third if and only if $B=C$. So the algebra for three subspaces is $\lbrace(B,B)\rbrace\cong\mathrm{End}_{\mathbb F_2}(K_0)\cong M_3(\mathbb F_2)$. This proves (c). Such a map preserves the fourth subspace if and only if $B(cx)=cB(x)$ for all $x$. The degree of $K_0$ over $\mathbb F_2$ is the prime 3 and $c\notin\mathbb F_2$, so $\mathbb F_2[c]=K_0$. Hence $B$ is $K_0$-linear, $B(x)=xB(1)$, and $A$ is multiplication by $B(1)$. It preserves all nine subspaces. This proves (b). ∎

*Proof of Theorem 9.* Let $G$ be the group of bijections in question. If $A\in G$, then $AK_0A^{-1}=K_0$ by Theorem 8(a), so $A$ is $K_0$-semilinear. Conversely semilinear bijections permute the one-dimensional $K_0$-subspaces. So $G=\Gamma L_2(8)$ has order $3\cdot63\cdot56=10584$. By Theorem 8(a) the kernel of its action on the nine subspaces is $K_0^\times$. The induced group has order $10584/7=1512=2^3\cdot3^3\cdot7$.

$K^\times$ is the direct product of $K_0^\times$ and $\mu_9$, so $\mu_9$ acts regularly on the nine cosets of $K_0^\times$ in $K^\times$, and the cubes of its elements form $\mu_3=\mathbb F_4^\times$.

Let $S$ be the set of maps $xv\mapsto ax^{4^j}v$ with $a\in\mu_9$ and $j\in\lbrace0,1,2\rbrace$. This is a subgroup of $G$ of order 27. It meets $K_0^\times$ trivially, so it acts faithfully on the nine subspaces, and its image is a Sylow 3-subgroup of the induced group. Suppose that a group isomorphic to $\mathbb Z/3\times\mathbb Z/3$ acts regularly. A conjugate $R$ of it lies in the image of $S$. The cube of $xv\mapsto ax^{4^j}v$ is multiplication by $a^3$, $a^{1+4+16}=a^{21}$ or $a^{1+16+256}=a^{273}$ for $j=0,1,2$. All three are equal to $a^3$, since $a^9=1$. So the elements of $S$ whose cube is 1 are those with $a\in\mu_3$. There are nine of them, so $R$ is the image of this set. But the set contains $xv\mapsto x^4v$, which is not the identity on the nine subspaces and fixes the subspace $K_0v$. A regular group has no such element. ∎

## 9. All dimensions: proofs of Theorems 10 and 11

*Proof of Theorem 10.* Put $T=(q^{mn}-1)/(q^m-1)=\sum_{i=0}^{n-1}q^{mi}$, the number of points of $PG(n-1,q^m)$, and $d=\gcd(m,n)$. By Lemma 1(a) a partition into copies requires that $(q^n-1)/(q-1)$ divides $T$, that is, $q^n-1$ divides $(q-1)T$. Now $q^n\equiv1$ modulo $q^n-1$. When $i$ runs through $0,\dots,n-1$, the residue $mi\bmod n$ takes each multiple of $d$ in $[0,n)$ exactly $d$ times. So

$$
T\equiv d\sum_{j=0}^{n/d-1}q^{dj}=d\,\frac{q^n-1}{q^d-1}\pmod{q^n-1},
$$

and the divisibility holds if and only if $d(q-1)/(q^d-1)$ is an integer. For $d\ge2$ we have $(q^d-1)/(q-1)=1+q+\dots+q^{d-1}\ge1+2(d-1)>d$, so this number lies strictly between 0 and 1. Hence $d=1$.

Conversely let $d=1$ and take $V=K=\mathbb F_{q^{mn}}$, a space of dimension $n$ over its subfield $E=\mathbb F_{q^m}$. Lemma 2(a) gives the partition and its number of members. ∎

*Proof of Theorem 11(a) and (b).* There are $(q^{2n}-1)/(q^2-1)$ points, and a copy has $(q^n-1)/(q-1)$ points. So at most $(q^n+1)/(q+1)$ copies are pairwise disjoint. For odd $n$ this number is attained by Theorem 10. For even $n$ we have $q^n+1\equiv2$ modulo $q+1$, and $2<q+1$, so the integer part is $(q^n-1)/(q+1)$. It is attained by the construction in (b), which we now check.

Since $n$ is even, $E=\mathbb F_{q^2}\subset L$ and $\dim_EL^2=n$. $W_c$ is an $F$-space of dimension $n$. Let $\epsilon\in E\setminus F$. If $(x,cx^q)=\epsilon(y,cy^q)$ with $y\ne0$, then $x=\epsilon y$ and $\epsilon^qy^q=\epsilon y^q$, so $\epsilon\in F$, a contradiction. So $W_c\cap\epsilon W_c=0$, and $W_c\oplus\epsilon W_c=V$ by the number of elements. Hence $W_c$ spans $V$ over $E$ and is a form. A pair $(x,y)$ with $xy\ne0$ lies in $W_c$ for exactly one $c$, namely $y/x^q$. Then $\lambda(x,y)$ with $\lambda\in E^\times$ lies in $W_{c'}$ with $c'=\lambda^{1-q}c$. The elements $\lambda^{1-q}$ run through the subgroup of order $q+1$. This proves the statement on $[W_c]$ and $[W_{c'}]$. There are $(q^n-1)/(q+1)$ classes of $c$, and together they cover all $[(x,y)]$ with $xy\ne0$. ∎

*Proof of Theorem 11(c).* Put $N=q^n$ and $Q=\lvert E\rvert=q^2\ge4$. Let $[W_i]$, $1\le i\le(N-1)/(q+1)$, be pairwise disjoint copies. If $\lambda$ runs through representatives of the $q+1$ classes of $E^\times/F^\times$, the $F$-subspaces $\lambda W_i$ meet pairwise in 0, by Lemma 1(a) and because the copies are disjoint. This gives $N-1$ subspaces $U_1,\dots,U_{N-1}$ with $N$ elements each. As $\lvert V\rvert=N^2$, we have $V=U_i\oplus U_j$ for $i\ne j$. Let $\Omega$ be the union of the $U_i^\times$, and $D$ the set of nonzero vectors outside $\Omega$. Then $\lvert\Omega\rvert=(N-1)^2$ and $\lvert D\rvert=2(N-1)$. Both sets are stable under $E^\times$. $X=[D]$ is the set of uncovered points, and $\lvert X\rvert=2(N-1)/(Q-1)$.

*Step 1: sums of two elements of $D$.* For $0\ne u\in V$ let $r(u)$ be the number of pairs $(a,b)\in D^2$ with $a+b=u$. We claim

$$
r(u)=N-2\ \text{ for }u\in D,\qquad r(u)=2\ \text{ for }u\in\Omega. \tag{5}
$$

First count the pairs $(a,b)\in\Omega^2$ with $a+b=u$. For $i\ne j$ the vector $u$ has exactly one decomposition $u=a+b$ with $a\in U_i$, $b\in U_j$, and both parts are nonzero if and only if $u\notin U_i\cup U_j$. For $u\in D$ this gives $(N-1)(N-2)$ pairs, and there are no pairs with $a,b$ in the same $U_i$. For $u\in U_k^\times$ it gives $(N-2)(N-3)$ pairs, and there are $N-2$ further pairs with $a,b\in U_k$. Together these are $(N-2)^2$.

Next count the pairs $(a,b)$ with $a\in\Omega$, $b\in D$. There are $(N-1)^2$ elements $a\in\Omega$, and $b=u-a$ is nonzero except for $a=u$. For $u\in D$ this leaves $(N-1)^2-(N-1)(N-2)=N-1$ pairs. For $u\in\Omega$ it leaves $(N-1)^2-1-(N-2)^2=2(N-2)$ pairs. Finally there are $2(N-1)$ elements $b\in D$, and $a=u-b$ is nonzero except for $b=u$. So $r(u)=2(N-1)-1-(N-1)=N-2$ for $u\in D$, and $r(u)=2(N-1)-2(N-2)=2$ for $u\in\Omega$.

*Step 2: a line that contains three points of $X$ lies in $X$.* Let the line $[P]$ contain $k\ge2$ points of $X$ and a point $[u]$ outside $X$. For every ordered pair of different points $[a],[b]$ of $X$ on the line, $u$ has a unique decomposition $u=a'+b'$ with $a'\in Ea$, $b'\in Eb$. Both parts are nonzero because $[u]$ is different from $[a]$ and $[b]$, so $a',b'\in D$. Different ordered pairs of points give different pairs $(a',b')$. So $k(k-1)\le r(u)=2$ and $k=2$.

For $A,B\in X$ write $A\approx B$ if $A=B$ or if the line through $A$ and $B$ lies in $X$.

*Step 3: for every $A\in X$ exactly half of the points $B\in X$ satisfy $A\approx B$.* Let $A=[x]$. By (5) there are $N-2$ pairs $(a,b)\in D^2$ with $a+b=x$. In $Q-2$ of them $a$ is a multiple of $x$. In each of the other $N-Q$ pairs $[a],[b],[x]$ are three different points of $X$ on one line, so $A\approx[a]$ by step 2. Conversely, if $A\approx[a]$ and $[a]\ne A$, then $x-a'\in D$ for each of the $Q-1$ nonzero multiples $a'$ of $a$. So there are $(N-Q)/(Q-1)$ points $B\ne A$ with $A\approx B$. Together with $A$ these are $(N-1)/(Q-1)=\lvert X\rvert/2$ points.

*Step 4: if $A\not\approx B$, no $C\in X$ satisfies $A\approx C\approx B$.* The line through $A$ and $B$ contains a point $[u]$ outside $X$. We can choose $x,y$ with $A=[x]$, $B=[y]$ and $x+y=u$. Suppose $C=[z]$ satisfies $A\approx C\approx B$. Then $C\ne A$ and $C\ne B$. For each of the $Q-1\ge3$ nonzero multiples $z'$ of $z$ the vectors $x-z'$ and $y+z'$ are nonzero and lie over the lines $AC$ and $BC$, so they belong to $D$. Their sum is $u$. So $r(u)\ge3$, which contradicts (5).

*Step 5: conclusion.* Let $S(A)=\lbrace C\in X:C\approx A\rbrace$. Fix $A\in X$. By step 3 there is $B\in X$ with $A\not\approx B$. By step 4, $S(A)$ and $S(B)$ are disjoint, and by step 3 each has $\lvert X\rvert/2$ elements. So $X$ is the disjoint union of $S(A)$ and $S(B)$. If $C,C'\in S(A)$, then $C\approx C'$, since otherwise $A$ would contradict step 4 for the pair $C,C'$. Let $C\ne C'$ and let $G$ be a point on the line $CC'$. This line lies in $X$, so $G\in X$ and $G\approx C\approx A$. By step 4, $G\approx A$. So $S(A)$ contains with two points the whole line through them. Hence it is a projective subspace, and its number of points $(Q^{n/2}-1)/(Q-1)$ shows that it is a $PG(n/2-1,q^2)$. The same holds for $S(B)$. ∎

The proof does not use that the $U_i$ come from forms. It uses only that there are $N-1$ of them with $N$ elements each, that they meet pairwise in 0 and that their union is stable under $E^\times$.

## 10. Theorem 12 and the recursion

*Proof of Theorem 12.* The element $\theta$ has order 1023, and $\mu_{33}$ contains $\theta^{341}$. The 31 nonzero elements of $W$ are $\theta^e$ with

```text
e = 0, 4, 135, 136, 169, 180, 182, 188, 202, 205, 212, 268, 280, 308, 334, 369,
    433, 442, 483, 499, 532, 565, 580, 598, 692, 697, 730, 757, 796, 829, 936.
```

These exponents are different modulo 31. The list and this property are a finite computation in $\mathbb F_{1024}$. It is the only step that uses the particular choice of $W$, apart from $W\ne\mathbb F_{32}$ below. So $W^\times$ contains exactly one element of each of the 31 cosets of $\mu_{33}$, and the 33 sets $\zeta W^\times$ partition $\mathbb F_{1024}^\times$. In particular $W\cap\theta^{341}W=0$, so $W+\theta^{341}W$ has 1024 elements, $W$ spans $V$ over $\mathbb F_4$, and all $\zeta W$ are forms. $[\zeta W]$ and $[\zeta'W]$ are equal if $\zeta'/\zeta\in\mathbb F_4^\times$ and disjoint otherwise. This gives $33/3=11$ disjoint copies with 31 points each.

Suppose that this partition is $\Pi(K)$ for a field $K\subset\mathrm{End}_{\mathbb F_4}(V)$ with 1024 elements, and let $K_0\subset K$ be the subfield with 32 elements. By Lemma 1(b) the forms over the members of the partition are the 33 sets $\zeta W$. By Lemma 2(b) they are the one-dimensional $K_0$-subspaces of $V$. Let $M$ be multiplication by $\theta^{31}$ in $\mathbb F_{1024}$. It permutes the sets $\zeta W$. By Lemma 2(c), $K_0$ is the set of all $\mathbb F_2$-linear maps that map every $\zeta W$ into itself, so $MK_0M^{-1}=K_0$. Conjugation by $M$ is an automorphism of $K_0\cong\mathbb F_{32}$. The automorphism group has order 5 and $M^{33}=1$, so this automorphism is trivial and $M$ commutes with $K_0$. The proper subfields of $\mathbb F_{1024}$ have 2, 4 and 32 elements, and none of them contains an element of order 33. So the powers of $M$ span the algebra of all multiplications by elements of $\mathbb F_{1024}$, and $K_0$ commutes with this algebra. Since $V=\mathbb F_{1024}$, the maps with this property are themselves multiplications by elements of $\mathbb F_{1024}$. So $K_0$ consists of the multiplications by the elements of the subfield $\mathbb F_{32}$. Now $W$ is a one-dimensional $K_0$-subspace that contains 1, so $W=\mathbb F_{32}$. But $\theta^4\in W$ is not in $\mathbb F_{32}$, whose nonzero elements are the powers of $\theta^{33}$. This is a contradiction. ∎

The proof shows more. Let $W\ne\mathbb F_{32}$ be a binary subspace of dimension 5 that contains 1 and on which $x\mapsto x^{33}$ takes 31 different nonzero values. Then its multiples by $\mu_{33}$ give a partition that does not come from a field. The program finds 63 subspaces with these two properties, one of which is $\mathbb F_{32}$. For $n=3$, $q=2$ no such example exists, by Theorem 6(b).

*Proof of Corollary 13.* The map $W\mapsto\mathbb F_4^\times\cdot W^\times$ turns copies into sets of vectors, so (a) is Theorem 10 with $q=m=2$ and $n=3K$. The number (4) is $(4^n-1)/(3(2^n-1))=(2^n+1)/3=(8^K+1)/3$. It equals 3 if and only if $8^K=8$. (b) is Theorem 11 with $q=2$, $n=6$: there are at most $63/3=21$ copies, each with 63 points and 189 vectors, and $4095-21\cdot189=126$. For the family of Theorem 11(b) identify each layer $\mathbb F_4^3$ with $L=\mathbb F_{64}$ by an $\mathbb F_4$-linear bijection. The vectors of $L\times0$ and $0\times L$ other than 0 are the addresses with exactly one layer at offset 0. ∎

Theorem 11(b) can be applied again to the two subspaces it leaves, until their dimension is odd and Theorem 10 applies. So for every $n=2^sr$ with $r$ odd the nonzero vectors of $\mathbb F_4^n$ are a disjoint union of sets $\mathbb F_4^\times\cdot W^\times$ in which $W$ is a binary form of some $\mathbb F_4$-subspace of dimension $n,n/2,\dots$ or $r$.

## 11. Literature and what is new

Sources marked † were not consulted. Their results are quoted from the source named with them, or only their bibliographic data and abstract were seen.

- J. W. P. Hirschfeld, *Projective Geometries over Finite Fields*, 2nd ed., Oxford University Press, 1998.† Theorem 4.29 is the criterion in our Theorem 10, quoted in P. Santonastaso and F. Zullo, *On subspace designs*, [arXiv:2204.13069v2](https://arxiv.org/abs/2204.13069v2), Theorem 4.19.
- J. Eisfeld, *Some big sets of mutually disjoint subgeometries of $PG(d,q^t)$*, Geom. Dedicata 61 (1996), 87–102, [doi:10.1007/BF00149421](https://doi.org/10.1007/BF00149421).† Theorem 2.2.6, quoted in arXiv:2204.13069v2 as Theorem 4.20, gives for $\gcd(n,m)=2$ disjoint copies that cover everything except two disjoint subspaces of projective dimension $(n-2)/2$. Its case $m=2$ gives the existence part of Theorem 11(b).
- J. Ueberberg, *Projective planes and dihedral groups*, Discrete Math. 174 (1997), 337–345, [doi:10.1016/S0012-365X(97)80336-6](https://doi.org/10.1016/S0012-365X(97)80336-6).† Two disjoint Baer subplanes of $PG(2,q^2)$ lie in exactly one Singer partition. This is the main part of our Theorem 5, and the proof above uses the same dihedral group generated by the two involutions. It is quoted in J. Ueberberg, *Frobenius collineations in finite projective planes*, Bull. Belg. Math. Soc. Simon Stevin 4 (1997), 473–492, [doi:10.36045/bbms/1105736868](https://doi.org/10.36045/bbms/1105736868), p. 475. Theorem 1.1 of the latter paper describes the geometry of the subplanes invariant under a map such as $D$. For order 2 it is a $3\times3$ grid, which agrees with the nine subplanes and six partitions of Theorem 3.
- R. D. Baker, J. M. Dover, G. L. Ebert and K. L. Wantz, *Baer subgeometry partitions*, J. Geom. 67 (2000), 23–34, [doi:10.1007/BF01220294](https://doi.org/10.1007/BF01220294).† The abstract announces partitions of $PG(n-1,q^2)$, $n$ odd, that do not arise in the classical manner. R. Mathon and N. Hamilton, *Baer partitions of small order projective planes*, J. Combin. Math. Combin. Comput. 29 (1999), 87–94,† treat planes of small order. So partitions that do not come from a field are known. Theorem 12 is an explicit small example with a short proof.
- S. S. Shrikhande, *The uniqueness of the $L_2$ association scheme*, Ann. Math. Statist. 30 (1959), 781–798, [doi:10.1214/aoms/1177706207](https://doi.org/10.1214/aoms/1177706207), and *A note on mutually orthogonal Latin squares*, Sankhyā Ser. A 23 (1961), 115–116; R. H. Bruck, *Finite nets II: Uniqueness and imbedding*, Pacific J. Math. 13 (1963), 421–457, [doi:10.2140/pjm.1963.13.421](https://doi.org/10.2140/pjm.1963.13.421).† The cosets of the subspaces $U_i$ in the proof of Theorem 11(c) form a net of order $N$ with $N-1$ parallel classes, two fewer than an affine plane has. These papers are the usual references for the fact that for $N\ne4$ the two missing classes exist and are unique, from which Theorem 11(c) can be derived. We have not checked their exact statements, and no proof here uses them. The proof above is direct and includes $N=4$.
- Theorem 8(a) is the standard fact that the kernel of a regular spread is the field that defines it.

We found no source for the identification of the channels of §38.50 with a partition from a field, for the forcing statement in Theorem 2, for the twisted axis symmetry in Theorem 4, for the sharp number four in Theorem 8(b), or for the reading of the recursion in Corollary 13. Theorem 11(c) and Corollary 7 were not found in this form and are probably known. The arguments are elementary and the search was short, so no claim of priority is made. All theorems are written proofs and are not machine-checked. This note does not determine for which odd $n\ge5$ and which $q$ there are partitions of $PG(n-1,q^2)$ into copies of $PG(n-1,q)$ that do not come from a field. It settles only $n=5$, $q=2$.

## 12. Finite checks

The program [fano-plane-partitions-over-f4.py](fano-plane-partitions-over-f4.py) uses only the Python standard library and exact arithmetic, contains no random choices and reads no files. Python 3.10 or later is needed. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/fano-plane-partitions-over-f4.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `95 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 7 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| formula (2), Theorem 1 | all 64 states, all 18 choices of $(i,j,k,c)$ |
| Theorem 2 | all 84 triples for each axis, all 1680 splittings |
| Theorem 3 | all 360 Fano subplanes, all 960 partitions |
| Theorem 4 | all 324 maps $dP_\sigma$ and $dP_\sigma\kappa$, and the 162 maps with $\kappa$ applied last |
| Theorem 6 | all pairs of disjoint Fano subplanes; stabiliser and normaliser by enumeration in $GL_3(4)$, also with conjugation; one orbit of 960 |
| Theorem 8 | all choices of 1, 2, 3, 4 and 9 subspaces, as dimensions over $\mathbb F_2$; ranks in $M_3(\mathbb F_2)$ for three triples |
| Theorem 9 | all 10584 bijections by exhaustive search, all pairs of commuting elements of order 3 without a fixed subspace |
| Theorem 5 and Corollary 7 for $q=3$ | all 7560 Baer subplanes of $PG(2,9)$ against a fixed one; for $q=2$ the count 16 |
| partitions of $PG(2,9)$ through a disjoint pair | complete search for one pair in each of the two orbits of pairs |
| Theorem 10 | divisibility for prime powers $q\le32$ and $m,n\le12$; explicit partitions for $q=2$ and ten pairs $(m,n)$ |
| Theorem 11(b) | $q=2$, $n=2,4,6,8$ |
| Theorem 11(c) | formula (5) for the family (b) with $q=2$, $n=2,4$; all families of five copies in $PG(3,4)$ |
| Theorem 12 | the example; all 63 subspaces with the two properties; the maps that preserve all $\zeta W$ form a space of dimension 1, against 5 for $\mathbb F_{32}$ |
| Section 4 | the nine chairs and the three masks of (38.50.2) |

The searches fix one subplane or one pair and use the transitivity of the group, which the program confirms by computing the orbits. For $PG(3,4)$ it finds that each pair of disjoint copies of $PG(3,2)$ lies in exactly one family of five.

Three results rest on computation alone: the 27 partitions of $PG(2,9)$ through a disjoint pair, the 63 subspaces in Section 10, and the uniqueness of the family of five in $PG(3,4)$. No proof uses them. The proof of Theorem 12 uses one finite computation, the list of the 31 exponents of $W$. That they are different modulo 31 can be read off from the list. The checks test the other theorems in the ranges given. They do not prove the statements for all $q$, $m$ and $n$, which rest on the proofs above. They do not test the literature statements or the interpretation of the cell in the book.
