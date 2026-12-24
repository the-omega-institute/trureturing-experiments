# Compatible complements on the subspaces of four axes $\mathbb F_4^4$

The [note on compatible complements of one cell](f4-cell-compatible-complements.md) classifies the complements of subspace families of $\mathbb F_4^3$ that extend the coordinate complement of $\mathcal B_8$. On four axes the two orthogonality relations of the [note on orthocomplements of one cell](f4-cell-orthocomplement.md) leave no two-valued state. This note asks how large a compatible family on $\mathbb F_4^4$ can be while it keeps one, and how far the three-axis criteria carry over.

- Compatible families on $\mathbb F_4^4$ are again the cliques of an explicit graph. It has 21879 vertices: 828 pairs of a point and a hyperplane and 21051 pairs of two lines. Two pairs of lines are adjacent exactly when they share no line, and the graph has 231380847 edges (Theorem 1 and Proposition 1; derivation, except the edge counts, which are exhaustive computations).
- A compatible family need no longer be a lattice. It is one exactly when no two of its points that span a line outside the family have two common conjugate points. It is orthomodular exactly when moreover every point on a line of the family has its conjugate partner on that line in the family, and every two conjugate points span a line of the family or have a common conjugate point. Its two-valued states are the values on points and line pairs that satisfy $s(p)+s(q)=s(p+q)$ for conjugate points whose sum is a line of the family. Frames with no split line in the family are unconstrained, and a line whose complement carries no conjugate pair adds a condition that no frame expresses (Theorems 2 to 4 and Corollary 1; derivation).
- Up to diagonal rescaling there are two polarities extending the coordinate complement, of the forms $H(x,y)=\sum x_i\bar y_i$ and $S(x,y)=\sum x_iy_i$. Their lattices $\mathcal N(\perp)$ have 322 and 402 elements, 40 and 64 non-isotropic points, and 40 and 160 frames. The 40 Hermitian frames form a generalized quadrangle of order $(3,3)$ (Proposition 2 and Theorem 5; derivation and exhaustive computation).
- Neither frame system has a parity proof. Every assignment with exactly one 1 on the coordinate frame leaves at least 4 Hermitian frames, and at least 15 bilinear frames, without exactly one 1. The least number of frames in a set that contains the coordinate frame and has no assignment with exactly one 1 on every frame is 22 or 23 for $H$ and lies between 6 and 24 for $S$ (Theorems 5 and 6; exhaustive computation and an exact fractional certificate).
- The largest subfamily of $\mathcal N(\perp)$ that contains $\mathcal B_{16}$, is closed under $\perp$ and has a two-valued state has 314 elements for $H$. For $S$ it has between 374 and 390 elements. The examples are not lattices (Theorem 7; exhaustive computation).
- Among the orthomodular ones the largest has 178 elements for $H$, and it is unique. For $S$ the largest has between 202 and 256 elements (Theorem 8; derivation, with exhaustive computation for the $S$ bound).
- There is a 258-element orthomodular compatible family with $4\cdot2^{121}$ two-valued states that is not the restriction of any polarity. It is larger than every orthomodular family of Theorem 8 but smaller than the families of Theorem 7 (Theorem 9; derivation and exhaustive check).
- On five or more axes a two-valued state restricts to one on four axes when the family is closed under relative complements in a four-axis coordinate subspace through the axis that carries the value 1. The lattices $\mathcal N(\perp)$ of all 28 polarities have this property, so none of them has a two-valued state on $n\ge4$ axes. Subfamilies closed under $\perp$ need not have it (Theorem 10; derivation).

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exhaustive computation* means a finite search or count done by the replay. The only result used from literature is the fundamental theorem of projective geometry, in Section 1, to list the polarities.

## Replay

From the repository root, run the [standard-library replay](replay/f4-four-axis-compatible-complements-certificate.py) with Python 3.10 or later.

~~~sh
python3 -B experiments/quantum-geometry/replay/f4-four-axis-compatible-complements-certificate.py
python3 -B experiments/quantum-geometry/replay/f4-four-axis-compatible-complements-certificate.py --full
~~~

The first command takes about two minutes and prints one line `[ok] ...` per check, 51 in all. It ends with `RESULT: as stated` and exit status 0. The option `--full` adds the longer searches marked FULL below, enlarges several others, and takes about ten minutes.

## 1. Setting

$\mathbb F_4=\{0,1,\omega,\omega^2\}$ with $\omega^2=\omega+1$ and $\bar x=x^2$. Let $V=\mathbb F_4^4$ and let $L(V)$ be the lattice of its linear subspaces: $0$, 85 points, 357 lines, 85 hyperplanes and $V$, 529 elements. Points, lines and hyperplanes are the subspaces of dimension 1, 2 and 3. Every hyperplane is $\{x:a\cdot x=0\}$ for a non-zero *normal vector* $a$, unique up to a factor, where $a\cdot x=\sum a_ix_i$. The *support* of a vector is the set of its non-zero coordinates.

$e_1,\dots,e_4$ are the coordinate points and $H_i=\{x_i=0\}$ the coordinate hyperplanes. $\mathcal B_{16}$ is the set of the sixteen coordinate subspaces $U_T=\operatorname{span}\{e_i:i\in T\}$, $T\subseteq\{1,2,3,4\}$, and the *coordinate complement* is $U_T\mapsto U_{\{1,2,3,4\}\setminus T}$. The *coordinate frame* is $\{e_1,e_2,e_3,e_4\}$.

A *compatible family* is a pair $(\mathcal S,{}')$ such that

1. $\mathcal B_{16}\subseteq\mathcal S\subseteq L(V)$;
2. $'$ is a map from $\mathcal S$ to itself with $U''=U$ and $U\le W\Rightarrow W'\le U'$;
3. $'$ equals the coordinate complement on $\mathcal B_{16}$;
4. $U\cap U'=0$ and $U+U'=V$ for every $U\in\mathcal S$.

Its points form its *point set* $P$. Two distinct points $p,q\in P$ are *conjugate* when $p\le q'$; this relation is symmetric by condition 2. A *frame* is a set of four pairwise conjugate points of $P$. A *split* of a frame $\{a,b,c,d\}$ is one of its three partitions into two pairs, with *split lines* $a+b$ and $c+d$. A *two-valued state* is a map $s:\mathcal S\to\{0,1\}$ with $s(V)=1$ and $s(U+W)=s(U)+s(W)$, the sum taken in the integers, whenever $U\le W'$ and $U,W,U+W\in\mathcal S$. Taking $U=0$ and $W=V$ gives $s(0)=0$, and taking $W=U'$ gives $s(U')=1-s(U)$. An assignment of 0 or 1 to points is *exact-one* on a frame when exactly one of its four points gets 1; a frame that is not exact-one is *bad*.

A *polarity* is an inclusion-reversing involution $\perp$ of $L(V)$, and $\mathcal N(\perp)=\{U\in L(V):U\cap U^\perp=0\}$. A compatible family is the *restriction* of $\perp$ when $\mathcal S\subseteq\mathcal N(\perp)$ and $U'=U^\perp$ for every $U\in\mathcal S$. By the fundamental theorem of projective geometry a polarity is induced by a reflexive non-degenerate sesquilinear form, and it extends the coordinate complement exactly when $e_i^\perp=H_i$ for all $i$, that is, when the Gram matrix in the coordinate basis is diagonal. *(derivation, with the replay checking reflexivity)* This leaves 28 polarities: those of the 27 forms $S_c(x,y)=\sum c_ix_iy_i$, $c\in(\mathbb F_4^\times)^4$ up to a common factor, and that of $H(x,y)=\sum x_i\bar y_i$; a diagonal Frobenius-sesquilinear form is reflexive only when all $c_i$ are equal. The diagonal map $x\mapsto(d_ix_i)$ with $d_i^2c_i=1$ carries $S_c$ to $S=S_{(1,1,1,1)}$ and fixes every member of $\mathcal B_{16}$, so every statement below about $S$ holds for all 27 bilinear polarities. A point $p=\langle x\rangle$ is *non-isotropic* when $p\not\le p^\perp$. For $H$ this means that $x$ has an odd number of non-zero coordinates, which gives $4+36=40$ points. For $S$ it means $\sum x_i\ne0$, because $S(x,x)=(\sum x_i)^2$, which gives $85-21=64$ points. A frame of $(\mathcal N(\perp),\perp)$ is a set of four pairwise orthogonal non-isotropic points.

**Notation in the tables.** The digits 0, 1, 2, 3 stand for $0,1,\omega,\omega^2$. A point is written as its vector with first non-zero entry 1. For example `1031` is the point $(1,0,\omega^2,1)$. A frame is written as its four points joined by hyphens.

## 2. Reduction to cliques

Let $E(l)=\{i:e_i\le l\}$ and $Z(l)=\{i:l\le H_i\}$ for a line $l$. For a line outside $\mathcal B_{16}$ both sets have at most one element, because two coordinate points span a coordinate line and two coordinate hyperplanes meet in one.

An *admissible pair* is a pair outside $\mathcal B_{16}$ of one of two kinds:

- a point $p$ and a hyperplane $h$ with normal vector $a$, where $p$ and $a$ have the same support and $a\cdot p\ne0$;
- two lines $l,m$ with $l\cap m=0$, $E(l)=Z(m)$ and $E(m)=Z(l)$.

Let $\Gamma$ be the graph on the admissible pairs in which

- $\{p,h\}$ and $\{q,k\}$ are adjacent when $p\ne q$, $h\ne k$ and $\bigl(p\le k\iff q\le h\bigr)$;
- $\{p,h\}$ and $\{l,m\}$ are adjacent when $\bigl(p\le l\iff m\le h\bigr)$ and $\bigl(p\le m\iff l\le h\bigr)$;
- $\{l,m\}$ and $\{l_2,m_2\}$ are adjacent when the two pairs share no line.

**Theorem 1 (derivation).** For a clique $X$ of $\Gamma$, the empty set included, let $\mathcal S_X$ be $\mathcal B_{16}$ together with the members of the pairs in $X$, and let $'$ be the coordinate complement on $\mathcal B_{16}$ and exchange the two members of each pair. Then $X\mapsto(\mathcal S_X,{}')$ is a bijection from the cliques of $\Gamma$ onto the compatible families, and $|\mathcal S_X|=16+2|X|$.

*Proof.* Let $(\mathcal S,{}')$ be compatible. By condition 4, $\dim U+\dim U'=4$. By condition 3, $'$ maps $\mathcal B_{16}$ onto itself, so it permutes $\mathcal S\setminus\mathcal B_{16}$, which therefore falls into pairs $\{U,U'\}$ of a point and a hyperplane or of two lines, with $U\cap U'=0$. Conversely, a union of $\mathcal B_{16}$ and pairwise disjoint pairs of this kind, each pair exchanged, satisfies conditions 1, 3 and 4 when each pair does, and condition 2 involves two elements and their images, so it holds when it holds for $\mathcal B_{16}$ with every single pair and with every two pairs. It remains to show that these conditions are the ones defining $\Gamma$.

*A point and a hyperplane.* Let $p$ have support $\sigma$ and let $h$ have normal vector $a$ with support $\tau$. For a coordinate subspace, $p\le U_T$ means $\sigma\subseteq T$, and $U_T\le h$ means $T\cap\tau=\emptyset$. Condition 2 against $\mathcal B_{16}$ requires $p\le U_T\Rightarrow U_{T^c}\le h$, that is, $\sigma\subseteq T\Rightarrow\tau\subseteq T$ for all $T$, which says $\tau\subseteq\sigma$. It also requires $U_T\le h\Rightarrow p\le U_{T^c}$, that is, $T\cap\tau=\emptyset\Rightarrow T\cap\sigma=\emptyset$, which says $\sigma\subseteq\tau$. The other instances concern $U_T=0$ or $U_T=V$, or would put $p$ or $h$ into $\mathcal B_{16}$. Condition 4 is $p\not\le h$, that is, $a\cdot p\ne0$.

*Two lines.* For $l$ outside $\mathcal B_{16}$, $U_T\le l$ with $U_T\ne0$ means $T=\{i\}$ with $i\in E(l)$, and $l\le U_T$ with $U_T\ne V$ means $T^c=\{i\}$ with $i\in Z(l)$. Condition 2 against $\mathcal B_{16}$ then reads $E(l)\subseteq Z(m)$ and $Z(l)\subseteq E(m)$, and the same with $l$ and $m$ exchanged. Condition 4 is $l\cap m=0$.

*Two pairs.* Distinct pairs must have distinct members, or $'$ is not well defined. Between $\{p,h\}$ and $\{q,k\}$ the inclusions that can occur are $p\le k$ and $q\le h$, and condition 2 turns each into the other. Between $\{p,h\}$ and $\{l,m\}$ they are $p\le l$, $p\le m$, $l\le h$ and $m\le h$, and condition 2 turns $p\le l$ into $m\le h$ and $p\le m$ into $l\le h$, and back. Two different lines are incomparable, so two pairs of lines only need to share no line. $\square$

**Proposition 1.** $\Gamma$ has 828 vertices of the first kind and 21051 of the second, 21879 in all *(derivation)*. It has 204714 edges between pairs of the first kind, 13143348 between the two kinds and 218032785 between pairs of the second kind, 231380847 in all *(exhaustive computation)*.

*Proof of the vertex counts.* Fix a support $\sigma$ with $k=|\sigma|\ge2$; for $k=1$ the pair would lie in $\mathcal B_{16}$. There are $3^{k-1}$ points and $3^{k-1}$ hyperplanes with support $\sigma$. For a fixed point, the map $a\mapsto(a_ip_i)_{i\in\sigma}$ is a bijection onto the vectors with support $\sigma$, so the number of admissible hyperplanes is the number of normalized vectors $u$ with support $\sigma$ and $\sum u_i\ne0$. For $k=2$ these are $(1,u_2)$ with $u_2\ne1$, two of them. For $k=3$ they are the nine vectors $(1,u_2,u_3)$ minus the two with $u_3=1+u_2$ and $u_2\ne1$, seven of them. For $k=4$ they are 27 vectors minus the seven with $u_4=1+u_2+u_3\ne0$, twenty of them. So there are $6\cdot3\cdot2+4\cdot9\cdot7+27\cdot20=36+252+540=828$ point-hyperplane pairs.

For lines, count the 351 lines outside $\mathcal B_{16}$ by $(|Z(l)|,|E(l)|)$. A line with $E=\{i\}$ and $Z=\{j\}$ passes through $e_i$ inside $H_j$. There are five lines through $e_i$ in the plane $H_j$, and two of them are coordinate lines, so there are $12\cdot3=36$ such lines. Through $e_i$ pass 21 lines: 3 coordinate lines, 9 that lie in some $H_j$ and 9 others, which gives 36 lines with $E=\{i\}$, $Z=\emptyset$. Dually there are 36 lines with $Z=\{j\}$, $E=\emptyset$, and $351-108=243$ lines with $E=Z=\emptyset$. For the pairs, take first $l$ with $(E,Z)=(\{i\},\{j\})$, $l=\langle e_i,(0,0,1,c)\rangle$ when $\{i,j\}=\{1,2\}$, and $m=\langle e_j,(0,0,1,d)\rangle$ with $(E,Z)=(\{j\},\{i\})$. They meet exactly when $c=d$, so each of the six sets $\{i,j\}$ gives 6 pairs, 36 in all. Next take $l$ with $(E,Z)=(\{i\},\emptyset)$ and $m$ with $(E,Z)=(\emptyset,\{i\})$. They meet exactly when $m$ passes through the point $x=l\cap H_i$, whose coordinates other than the $i$-th are all non-zero, and each such $x$ lies on two of the nine lines $m$. This gives $4\cdot9\cdot7=252$ pairs. The 20763 pairs of two lines with $E=Z=\emptyset$ are an exhaustive count. $\square$

The replay builds the admissible pairs from the definition, by testing conditions 1 to 4 for $\mathcal B_{16}$ together with one pair, and compares them with the criteria above. It counts the edges between pairs of the first kind from the definition and from the criterion. It counts the edges between the two kinds with the criterion by bit operations, compares the criterion with the definition on 4000 random pairs of the two kinds, and with `--full` also counts these edges by testing every pair directly. It counts the edges between pairs of the second kind twice from the degrees of the lines. Table 1 lists the counts.

## 3. Lattices, orthomodularity and states

Let $(\mathcal S,{}')$ be compatible, with point set $P$ and with $\Lambda$ the set of its lines. For $U,W\in\mathcal S$, $U\le W'$ holds exactly when $W\le U'$. For points $p,r\in P$ we have $p\le r'$ exactly when $r\le p'$.

**Theorem 2 (derivation).** $\mathcal S$ is a lattice under inclusion if and only if

> (L) for every two distinct $p,q\in P$ with $p+q\notin\mathcal S$, at most one $r\in P$ satisfies $r\le p'\cap q'$.

*Proof.* By duality under $'$ it suffices to treat joins. If $U\le W$, the join is $W$. Two distinct points have the upper bounds $p+q$ if it lies in $\mathcal S$, the hyperplanes of $\mathcal S$ that contain both, and $V$. If $p+q\in\mathcal S$ it lies below all of them and is the join. Otherwise the join exists exactly when at most one hyperplane $r'$ of $\mathcal S$ contains $p$ and $q$, and $p,q\le r'$ means $r\le p'\cap q'$. A point $p\not\le l$ and a line $l$ have the upper bounds $p+l$, if it lies in $\mathcal S$, and $V$. Two distinct lines that meet have the upper bounds $l+m$, if it lies in $\mathcal S$, and $V$, and two lines with $l\cap m=0$ span $V$. A point or a line not below a hyperplane spans $V$ with it, and so do two hyperplanes. In each of these cases the join exists. $\square$

**Theorem 3 (derivation).** $\mathcal S$ is an orthomodular lattice if and only if (L) holds and

> (O1) for every $p\in P$ and every line $l\in\mathcal S$ with $p\le l$, the point $l\cap p'$ lies in $P$;
>
> (O2) for every two conjugate $p,q\in P$, either $p+q\in\mathcal S$ or some $r\in P$ satisfies $r\le p'\cap q'$.

*Proof.* Assume (L). Condition 4 makes $'$ an orthocomplement, because the only element of $\mathcal S$ below $U$ and $U'$ is $0$ and the only one above both is $V$. An orthocomplemented lattice is orthomodular exactly when $a<b$ and $b\wedge a'=0$ never happen together. The cases with $a=0$ or $b=V$ are harmless.

- $a=p$, $b=l$ a line through $p$. The line $l$ does not lie in the hyperplane $p'$, so $l\cap p'$ is a point, and $l\wedge p'$ is this point when it lies in $P$ and $0$ otherwise. This is (O1).
- $a=p$, $b=r'$ a hyperplane with $p\le r'$, so $p$ and $r$ are conjugate. Here $r'\wedge p'=(r\vee p)'$. If $p+r\in\mathcal S$ this is a line. Otherwise $r\vee p$ is the hyperplane $k'$ for the unique $k\in P$ with $k\le p'\cap r'$, if there is one, and $V$ if not, and then $(r\vee p)'$ is $k$ or $0$. This is (O2).
- $a=l$ a line, $b=r'$ with $l\le r'$. Then $r\le l'$, and $r'\wedge l'$ is the point $l'\cap r'$ when it lies in $P$ and $0$ otherwise. This is (O1) for the line $l'$ and the point $r$.

$\square$

The condition $p+q\in\mathcal S$ in (O2) is equivalent to $p'\cap q'\in\mathcal S$: if $l=p+q\in\mathcal S$, then $l'\le p'\cap q'$ and both are lines; if $p'\cap q'\in\mathcal S$, its complement contains $p$ and $q$ and is a line.

**Theorem 4 (derivation).** The two-valued states of $(\mathcal S,{}')$ correspond bijectively to the pairs $(t,x)$ of maps $t:P\to\{0,1\}$ and $x:\Lambda\to\{0,1\}$ with $x(l')=1-x(l)$ and

> (S1) $t(p)+t(q)=x(p+q)$ for every two conjugate $p,q\in P$ with $p+q\in\Lambda$.

The correspondence is $t=s|_P$ and $x=s|_\Lambda$, with $s(p')=1-t(p)$, $s(0)=0$ and $s(V)=1$.

*Proof.* Every element of $\mathcal S$ other than $0$ and $V$ is a point, a hyperplane $p'$ or a line, so $s$ is determined by $t$ and $x$. The instances of additivity with $U,W\ne0$ are these. If $\dim U+\dim W=4$, then $U\le W'$ forces $U=W'$, and the instance is $s(W')+s(W)=1$. Two conjugate points with $p+q\in\mathcal S$ give (S1). A point $p$ and a line $l$ with $p\le l'$ and $p+l=r'\in\mathcal S$ give $s(p)+s(l)=1-t(r)$. In that case $l\le r'$ gives $r\le l'$, so $p$ and $r$ are distinct points of the line $l'$, conjugate because $p\le r'$, and (S1) for them gives $t(p)+t(r)=x(l')=1-x(l)$, which is the same equation. $\square$

**Corollary 1 (derivation).** Let $s$ be a two-valued state and $\{a,b,c,d\}$ a frame. If one of its split lines, say $a+b$, lies in $\mathcal S$, then $(a+b)'=c+d$ and $t(a)+t(b)+t(c)+t(d)=1$. A frame none of whose split lines lies in $\mathcal S$ imposes nothing. If a line $l\in\mathcal S$ carries several conjugate pairs of $P$, (S1) makes all their sums equal and at most 1. This follows from frames when $l'$ also carries a conjugate pair of $P$, and is an extra condition when it carries none. In particular:

- for $(\mathcal N(H),\perp)$ every nondegenerate line has exactly two non-isotropic points, which are orthogonal, so the two-valued states correspond bijectively to the assignments that are exact-one on all 40 frames;
- for $(\mathcal N(S),\perp)$ they correspond to the assignments that are exact-one on all 160 frames and that give the two orthogonal pairs on each of the 16 lines of profile $(2,0)$ (Proposition 2) one common sum at most 1; these 32 pairs lie in no frame.

*Proof.* $(a+b)'$ is a line of $\mathcal S$ below $a'\cap b'$, which is the line $c+d$. Then (S1) gives $t(a)+t(b)=x(a+b)$ and $t(c)+t(d)=x(c+d)=1-x(a+b)$. The rest is Theorem 4 and Proposition 2. $\square$

On three axes every compatible family is a lattice and the frames determine the states (Theorem 3 of the note on one cell). On four axes both statements fail. $\mathcal N(H)$ is not a lattice: two non-orthogonal non-isotropic points span a tangent line $T$, which is not in $\mathcal N(H)$, and $T^\perp$ carries four non-isotropic points. The replay checks Theorems 2 to 4 against the definitions on random compatible families, and on the two families formed by the points and split lines of the frame sets of Table 3, which have no two-valued state.

## 4. The two polarities

**Proposition 2.** For $\perp=H$ and $\perp=S$ the following holds *(exhaustive computation; the point counts are derived in Section 1)*.

- $\mathcal N(H)$ has $1+40+240+40+1=322$ elements. Its 240 lines form 120 pairs $\{l,l^\perp\}$, and each line carries exactly two non-isotropic points, which are orthogonal. There are 40 frames, four through each point. Two orthogonal points lie in exactly one frame, two frames share at most one point, and a point outside a frame is orthogonal to exactly one of its points. So the points and frames form a generalized quadrangle of order $(3,3)$. Each pair $\{l,l^\perp\}$ is a split of exactly one frame.
- $\mathcal N(S)$ has $1+64+272+64+1=402$ elements. Its 272 lines form 136 pairs. 120 pairs have *profile* $(2,2)$: each line carries four non-isotropic points forming two orthogonal pairs. 16 have profile $(2,0)$: one line carries two orthogonal pairs, and the other carries no non-isotropic point. There are 160 frames, ten through each point. Of the 512 orthogonal pairs of points, 480 lie in two frames and the 32 on the lines of profile $(2,0)$ lie in none. Each pair of profile $(2,2)$ is a split of exactly four frames. The 64 points with orthogonality form a 16-regular graph with eigenvalues 16, 4, 0 and $-4$. There are 40 pairs $\{T,T^\perp\}$ of tangent lines; each tangent line carries four non-isotropic points, and each non-isotropic point lies on five tangent lines.

The stabilisers of $\mathcal B_{16}$ in the groups of the two forms are generated by the permutations of the axes, the diagonal maps that preserve the form up to a factor, and the Frobenius map. Acting on points they have orders 1296 and 48; for $S$ the only such diagonal maps are scalars. The first acts on the 39 frames other than the coordinate frame with two orbits: the 12 frames that meet it and the 27 that do not.

## 5. Frames without an exact-one assignment

**Theorem 5 (exhaustive computation).** For both forms there is a set of points that meets every frame in an odd number of points. Hence no set of frames of odd size covers every point an even number of times, and no parity argument shows that the frames have no exact-one assignment. Every assignment that is exact-one on the coordinate frame has at least 4 bad frames for $H$ and at least 15 for $S$. For $H$ the assignments with exactly 4 bad frames give 36 different sets of bad frames, and there is no assignment with 5. For $S$ there is such an assignment with 32 bad frames. The default replay shows more than 10 bad frames for $S$, and `--full` more than 14.

*Proof.* The point-frame incidence matrices have ranks 25 and 51 over $\mathbb F_2$, and in both cases the all-one vector on frames is a sum of rows. If $Q$ is the point set for those rows and $Y$ a set of frames covering every point an even number of times, then $|Y|\equiv\sum_{f\in Y}|Q\cap f|=\sum_{p\in Q}|\{f\in Y:p\in f\}|\equiv0$. The bad frames are counted by a depth-first search over the points in which every frame is decided when its last point is assigned. $\square$

Let $m_H$ and $m_S$ be the least number of frames in a set that contains the coordinate frame and has no exact-one assignment.

**Theorem 6.** $22\le m_H\le 23$ and $6\le m_S\le24$ *(exhaustive computation)*.

*Proof.* The upper bounds are the sets listed in Table 3; two searches in different orders find no exact-one assignment for either. For the lower bounds, a set $F$ of frames containing the coordinate frame $f_0$ has no exact-one assignment exactly when it meets the set $B(t)$ of bad frames of every assignment $t$ that is exact-one on $f_0$. So $|F|-1$ is at least the size of a smallest set meeting every member of any family $\mathcal C$ of such sets $B(t)$, and at least $\sum_t y_t$ for any weights $y_t\ge0$ such that every frame lies in sets $B(t)$ of total weight at most 1.

For $H$, $\mathcal C$ consists of all 3246 sets $B(t)$ with at most 8 frames and of the images under the stabiliser of $\mathcal B_{16}$ of the sets $B(t)$ of 25 further assignments, which are stored in the replay; $\mathcal C$ has 21390 members. The stabiliser maps uncolourable sets through $f_0$ to uncolourable sets through $f_0$. So an uncolourable set may be moved to contain the representative of the first orbit of frames that it meets and to avoid the earlier orbits, and the same can be done four more times with the stabilisers of the chosen frames; this leaves 2463 cases. A branch and bound search in each case, branching on a smallest unmet member of $\mathcal C$ and bounding by greedy packings of disjoint unmet members, shows that every set through $f_0$ meeting all members of $\mathcal C$ has at least 21 frames besides $f_0$. *(FULL)*

For $S$ the replay stores 10 assignments with rational weights, one weight for each orbit of the stabiliser. The total weight is $227/50>4$, and the load on every frame is checked exactly to be at most 1, so every uncolourable set through $f_0$ has at least 5 frames besides $f_0$. $\square$

The sizes of the sets $B(t)$ limit the weight bound. If every $B(t)$ has at least $b$ frames, giving every frame other than $f_0$ the value $1/b$ shows that no choice of weights exceeds $159/b$. For $S$ the method therefore cannot give more than $1+\lceil159/b\rceil$, where $b$ is the least number of bad frames, between 15 and 32.

## 6. Perp-closed families with a state

Let $\perp\in\{H,S\}$. A family with $\mathcal B_{16}\subseteq\mathcal S\subseteq\mathcal N(\perp)$ and $U^\perp\in\mathcal S$ for $U\in\mathcal S$, with $'=\perp$, is compatible. It is given by its point set $P$, which contains the coordinate points, and the set $\Lambda$ of its line pairs, which contains the three coordinate pairs; $|\mathcal S|=2+2|P|+2|\Lambda|$. Call such a family *perp-closed*. Its *deficit* is the number of non-isotropic points outside $P$ plus the number of pairs of nondegenerate lines outside $\Lambda$, so that $|\mathcal S|=|\mathcal N(\perp)|-2\cdot\text{deficit}$.

By Theorem 4 a perp-closed family has a two-valued state exactly when some $t:P\to\{0,1\}$ makes every pair $\{l,l^\perp\}\in\Lambda$ *solvable*: the orthogonal pairs of points of $P$ on $l$ have one common sum $\sigma\le1$, those on $l^\perp$ one common sum $\sigma'\le1$, and $\sigma+\sigma'=1$ when both occur. For given $P$ and $t$, the largest $\Lambda$ consists of all solvable pairs. It must contain the three coordinate pairs, so these must be solvable; in particular $t$ is exact-one on the coordinate frame, and by the permutations of the axes one may take $t(e_1)=1$.

**Theorem 7 (exhaustive computation).**

- For $H$ the least deficit of a perp-closed family with a two-valued state is 4. So the largest such family has $322-8=314$ elements. An example is obtained by removing the four points `1031 1103 1203 1303` and their hyperplanes; no two of these points are orthogonal, every frame avoiding them is exact-one under the assignment with value 1 at `1000 1021 1022 1032 1110 1210 1310`, and all 120 line pairs stay.
- For $S$ the least deficit is at least 6 and at most 14, so the largest such family has between 374 and 390 elements. The example of Table 3 removes 14 points and no line pair. The default replay shows that the deficit is at least 5, and `--full` shows at least 6.
- None of these examples is a lattice.

*Proof.* A search over the values $0,1$ and *left out* for the non-isotropic points, which counts the left-out points and the pairs that become unsolvable, finds no assignment with deficit at most 3 for $H$ and at most 5 for $S$. The examples are checked from the definitions. $\square$

## 7. Orthomodular perp-closed families

**Theorem 8.**

1. *(derivation, with the replay checking the example)* For $H$ the largest orthomodular perp-closed family has 178 elements, and it is unique. It consists of $0$, $V$, the coordinate points and hyperplanes, and the split lines of the coordinate frame and of the 27 frames disjoint from it. It has a two-valued state.
2. *(derivation and exhaustive computation)* For $S$ the largest orthomodular perp-closed family has at least 202 and at most 256 elements. The family on the coordinate points with all line pairs that carry no orthogonal pair with exactly one coordinate point has 202 elements, is orthomodular and has a two-valued state.

*Proof of 1.* Let $\mathcal S$ be orthomodular and perp-closed, and let $F=|P|+|\Lambda|$, so $|\mathcal S|=2+2F$. For a frame $f$ let $k_f=|P\cap f|$ and let $a_f$ be the number of its splits in $\Lambda$. Each point lies in four frames and each line pair is a split of exactly one frame, so $F=\sum_f(k_f/4+a_f)$. A split $\{a+b,c+d\}$ in $\Lambda$ requires $a\in P\Leftrightarrow b\in P$ and $c\in P\Leftrightarrow d\in P$ by (O1), because $b$ is the only non-isotropic point of $a+b$ other than $a$. Hence $k_f/4+a_f\le g(k_f)$ with $g(0)=3$, $g(1)=\tfrac14$, $g(2)=\tfrac32$, $g(3)=\tfrac34$ and $g(4)=4$.

Two disjoint frames $f_1,f_2\subseteq P$ violate (L). Take $p\in f_1$ and $q\in f_2$ that are not orthogonal; they exist because $q$ is orthogonal to only one point of $f_1$. Then $p+q$ is a tangent line, not in $\mathcal S$. The point $x\in f_1$ orthogonal to $q$ and the point $y\in f_2$ orthogonal to $p$ both lie on $p^\perp\cap q^\perp$, and $x\ne y$. Since $f_0\subseteq P$, every frame inside $P$ meets $f_0$.

Through each point of $f_0$ pass three more frames, and two points of $f_0$ lie only in $f_0$, so 12 frames $M$ meet $f_0$ and 27 frames $N$ do not. Let $X=P\setminus f_0$. A point $x\in X$ is orthogonal to exactly one point $e$ of $f_0$, so it lies in exactly one frame of $M$, the frame through $x$ and $e$, and in three frames of $N$. A frame of $M$ with $j$ points of $X$ contributes at most $g(1+j)\le\tfrac14+\tfrac54j$. A frame of $N$ has $k_f\le3$ by the previous paragraph and contributes at most $g(k_f)\le3-\tfrac34k_f$. Hence

$$
F\le g(4)+\sum_{f\in M}\Bigl(\tfrac14+\tfrac54j_f\Bigr)+\sum_{f\in N}\Bigl(3-\tfrac34k_f\Bigr)=4+3+\tfrac54|X|+81-\tfrac94|X|=88-|X| .
$$

So $F\le88$, with equality only if $X=\emptyset$ and every frame attains its bound: $f_0$ with its three splits, and every frame of $N$ with its three splits. These are the 84 line pairs of the family in the statement, which gives $|\mathcal S|=2+2\cdot88=178$. $\square$

*Proof of 2.* Call an orthogonal pair of non-isotropic points *cut* when exactly one of its points lies in $P$. Each orthogonal pair lies on exactly one nondegenerate line, and by (O1) no line of $\Lambda$ carries a cut pair. A line pair carries at most four orthogonal pairs, so $|\Lambda|\le136-\lceil c/4\rceil$, where $c$ is the number of cut pairs. The orthogonality graph of Proposition 2 is 16-regular on 64 vertices with second eigenvalue 4. Writing the indicator vector of $P$ as $\tfrac{n}{64}\mathbf 1+y$ with $y\perp\mathbf 1$ and $n=|P|$, one gets $c=y^{\mathsf T}(16I-A)y\ge12|y|^2=12n(64-n)/64$.

For a pair $\{T,T^\perp\}$ of tangent lines, $T$ and $T^\perp$ do not both carry two points of $P$. Indeed, for $p,q\in P\cap T$ the line $p+q=T$ is not in $\mathcal S$ and $p^\perp\cap q^\perp=T^\perp$, so (L) allows at most one point of $P$ on $T^\perp$. Two searches show that no set of non-isotropic points containing the coordinate points and satisfying this for all 40 tangent pairs has more than 37 points. *(exhaustive computation; with `--full` the bound is 35)*

If $n=4$, then $P$ is the coordinate frame and $F\le4+96=100$, the count of line pairs without cut pairs. If $5\le n\le37$, then $F\le n+136-\lceil\lceil12n(64-n)/64\rceil/4\rceil\le127$. So $|\mathcal S|\le2+2\cdot127=256$. $\square$

## 8. A larger orthomodular family that is not a restriction

**Theorem 9.** Let $\mathcal F$ be the set of the 243 lines with $E(l)=Z(l)=\emptyset$, and let $\mathcal M$ be a set of 121 pairwise disjoint pairs of lines of $\mathcal F$ with $l\cap m=0$ for each pair. Then $\mathcal B_{16}$ together with the lines of $\mathcal M$, each exchanged with its partner, is a compatible family with 258 elements. It is an orthomodular lattice, it has $4\cdot2^{121}$ two-valued states, and it is not the restriction of any of the 28 polarities. *(derivation; the replay constructs one such $\mathcal M$ greedily and checks everything from the definitions)*

*Proof.* Every pair is admissible and the pairs share no line, so Theorem 1 gives a compatible family with $16+2\cdot121$ elements. Its points are the coordinate points, and the sum of any two of them is a coordinate line, so (L) and (O2) hold. A line of $\mathcal M$ contains no coordinate point, so (O1) only concerns coordinate lines, where it holds. Every instance of additivity involving a line of $\mathcal M$ is a complement relation $s(l)+s(l')=1$, because a line of $\mathcal M$ contains no point of $P$ and lies in no hyperplane of the family. So a state is a state of $\mathcal B_{16}$, four choices, together with an independent value on each pair. For each of the 28 polarities the replay finds a pair $\{l,m\}\in\mathcal M$ with $m\ne l^\perp$. $\square$

So orthomodular compatible families that keep a two-valued state can be larger than every orthomodular perp-closed family of Theorem 8, and they need not come from a polarity. They are smaller than the perp-closed families of Theorem 7, which are not lattices.

## 9. Five or more axes

Let $n\ge5$, let $(\mathcal S,{}')$ be a compatible family on $\mathbb F_4^n$ containing the coordinate algebra $\mathcal B_{2^n}$, and let $s$ be a two-valued state. Additivity on $\mathcal B_{2^n}$ gives $\sum_is(e_i)=s(V)=1$, so exactly one axis $i$ has $s(e_i)=1$. For a set $T$ of four axes with $i\in T$ let $W=U_T$; then $s(W)=1$.

**Theorem 10 (derivation).** Assume

> $(C_T)$ $U'\cap W\in\mathcal S$ for every $U\in\mathcal S$ with $U\le W$.

Then $\mathcal S_W=\{U\in\mathcal S:U\le W\}$ with $U\mapsto U'\cap W$ is a compatible family on $W\cong\mathbb F_4^4$ containing its coordinate algebra, and $s$ restricts to a two-valued state on it. Hence if every four-axis family $\mathcal S_W$ obtained in this way has no two-valued state, $\mathcal S$ has none. For each of the 28 polarities $\perp$ extending the coordinate complement, $(\mathcal N(\perp),\perp)$ on $\mathbb F_4^n$ satisfies $(C_T)$ for every $T$, its restriction is the four-axis $(\mathcal N(\perp_W),\perp_W)$, and it has no two-valued state for any $n\ge4$.

*Proof.* Let $U\le W$. Then $W'\le U'$, with $W'=U_{T^c}$, so by the modular law $U'=(U'\cap W)+W'$, and $(U'\cap W)\cap W'=0$. Hence $\dim(U'\cap W)=\dim U'-\dim W'=4-\dim U$. Also $U\cap(U'\cap W)=0$, so $U+(U'\cap W)=W$. Inclusion is reversed because $'$ reverses it. For $X=U'\cap W$, which lies in $\mathcal S$ by $(C_T)$, we have $U\le X'\cap W$ and both have dimension $\dim U$, so the map is an involution. On coordinate subspaces it is $U_R\mapsto U_{T\setminus R}$. For $U,X\le W$ in $\mathcal S$, $U\le X'\cap W$ is equivalent to $U\le X'$, so the additivity conditions of $\mathcal S_W$ are among those of $\mathcal S$, and $s(W)=1$.

For a polarity of a diagonal form, $W$ is nondegenerate, and for $U\le W$ with $U\cap U^\perp=0$ the space $U^\perp\cap W$ is the orthogonal complement of $U$ in $W$, again with trivial radical. Conversely a subspace of $W$ lies in $\mathcal N(\perp)$ exactly when it lies in $\mathcal N(\perp_W)$, because $U\cap U^\perp=U\cap U^{\perp}\cap W$. The restricted form is $H$ or a form $S_c$ on four axes. Its lattice has no two-valued state by Corollary 1, because already the frame sets of Table 3 have no exact-one assignment. $\square$

Without $(C_T)$ the restriction is not a compatible family, and nothing about four axes applies to it directly. This happens already for perp-closed subfamilies. For $n=5$ and $H$, take $\mathcal B_{32}$ together with a nondegenerate line $l\le W$ outside $\mathcal B_{32}$ and its complement $l^\perp$, of dimension 3. The family is perp-closed, but $l^\perp\cap W$ is the orthogonal complement of $l$ in $W$, a line that is neither $l$ nor a coordinate line, so it is not in the family.

## 10. Tables

Table 1. The admissible pairs and the graph $\Gamma$ (Theorem 1 and Proposition 1).

| kind | types | vertices | edges inside the kind |
|---|---|---|---|
| point, hyperplane | support of size 2, 3, 4 | 36 + 252 + 540 = 828 | 204714 |
| two lines | $(\lvert Z\rvert,\lvert E\rvert)$: $(1,1)$ with $(1,1)$; $(0,1)$ with $(1,0)$; $(0,0)$ with $(0,0)$ | 36 + 252 + 20763 = 21051 | 218032785 |
| between the kinds | | | 13143348 |

The lines outside $\mathcal B_{16}$ by $(|Z|,|E|)$ are $(1,1)$: 36, $(1,0)$: 36, $(0,1)$: 36 and $(0,0)$: 243. In $\Gamma$ a vertex of the second kind is adjacent to the vertices of that kind that share no line with it; the lines of type $(1,1)$ lie in 2 such vertices, those of types $(1,0)$ and $(0,1)$ in 7, and those of type $(0,0)$ in 170, 171 or 172.

Table 2. The two polarities (Proposition 2 and Theorems 5 to 8).

| | $H$ | $S$ |
|---|---|---|
| elements of $\mathcal N(\perp)$ | 322 | 402 |
| non-isotropic points, frames, frames per point | 40, 40, 4 | 64, 160, 10 |
| line pairs (profiles) | 120 $(1,1)$ | 120 $(2,2)$ + 16 $(2,0)$ |
| fewest bad frames when the coordinate frame is exact-one | 4 | 15 to 32 |
| least uncolourable frame set containing the coordinate frame | 22 or 23 | 6 to 24 |
| largest perp-closed family with a two-valued state | 314 | 374 to 390 |
| largest orthomodular perp-closed family | 178 | 202 to 256 |

Here the profile of a line pair counts the orthogonal pairs of non-isotropic points on its two lines.

Table 3. Explicit sets.

| object | data |
|---|---|
| 23 Hermitian frames without an exact-one assignment | `0001-0010-0100-1000 0001-1130-1220-1310 0010-1101-1203-1302 0010-1103-1202-1301 0100-1012-1021-1033 0100-1013-1022-1031 0111-1033-1303-1330 0112-1012-1102-1110 0112-1023-1203-1220 0113-0122-0131-1000 0113-1032-1302-1330 0121-1013-1303-1310 0121-1021-1101-1120 0122-1011-1301-1310 0122-1022-1102-1120 0122-1033-1203-1230 0123-1023-1103-1120 0123-1031-1201-1230 0131-1012-1202-1210 0132-1013-1203-1210 0132-1032-1102-1130 0133-1011-1201-1210 0133-1022-1302-1320` |
| 24 bilinear frames without an exact-one assignment | `0001-0010-0100-1000 0001-0100-1020-1030 0001-1030-1120-1220 0010-1002-1103-1303 0012-0013-1200-1300 0012-1213-1232-1300 0102-0113-0133-1000 0102-0133-1113-1332 0102-1113-1123-1201 0113-1121-1211-1220 0120-0131-0133-1000 0120-0133-1131-1323 0120-1130-1211-1213 0131-0133-1120-1310 0131-1112-1202-1211 1002-1103-1323-1333 1020-1130-1332-1333 1030-1121-1123-1220 1102-1120-1222-1311 1112-1121-1211-1333 1113-1131-1222-1311 1200-1310-1332-1333 1201-1222-1232-1300 1211-1213-1220-1300` |
| Hermitian perp-closed family with 314 elements | points left out `1031 1103 1203 1303`; value 1 at `1000 1021 1022 1032 1110 1210 1310` |
| bilinear perp-closed family with 374 elements | points left out `0012 0111 1012 1013 1021 1101 1103 1110 1200 1201 1220 1222 1300 1303`; value 1 at `0010 0112 0130 0133 1020 1112 1210 1213 1321 1322` |

In the last two rows the family consists of the points not left out, their hyperplanes, and all solvable line pairs; the values define one two-valued state.

## 11. Scope

- Only the linear subspaces of $\mathbb F_4^4$ and the coordinate algebra $\mathcal B_{16}$ are treated, and only two-valued states as defined in Section 1.
- The exact values of $m_H$ and $m_S$, of the largest bilinear perp-closed family with a state, and of the largest bilinear orthomodular perp-closed family are not determined; the bounds above are what is proved.
- The largest compatible family with a two-valued state, without further conditions, and the largest orthomodular one are not determined. Theorem 9 gives a lower bound of 258 for the latter.
- Section 9 treats one restriction argument; families on five or more axes without the closure $(C_T)$ are not classified.
- Which compatible family a model should use is not decided by these results.

## 12. Review

A second reader read the proofs of Theorems 1 to 4, 8, 9 and 10 and reran the replay in both modes. Separately written programs, which share no code with the replay, rebuilt the subspaces of $\mathbb F_4^4$ and the two polarities and checked the following from the definitions of Section 1.

- The counts 322 and 402 of $\mathcal N(\perp)$, 40 and 64 non-isotropic points, 40 and 160 frames.
- The two families of Table 3 with 314 and 374 elements: closed under $\perp$, containing $\mathcal B_{16}$, with every additivity instance of the stated two-valued state tested directly; neither is a lattice.
- For $H$: no family with deficit at most 3, by a search over all 7807 sets of at most three left-out points, after the frame formula for the deficit was compared with the definition on 300 random samples. For $S$: no family with deficit at most 5, by a depth-first search over the values 0, 1 and *left out* with 7653854 nodes.
- The families with 178, 202 and 258 elements: joins and meets computed by brute force, orthomodular law tested for all comparable pairs, a two-valued state exhibited; for the 258-element family, built from a separately found matching of 121 pairs, no additivity instance other than complement relations involves a matched line, and each of the 28 diagonal polarities differs from it on some pair.
- The spectrum identity $A(A-16)(A-4)(A+4)=0$ of the orthogonality graph of $S$ in integer arithmetic, and the final arithmetic of the bound 256.

Not rechecked independently: the edge counts of $\Gamma$, Theorems 5 and 6 on frame sets, and the bound of 37 points under the tangent condition in the proof of Theorem 8; for these the replay is the evidence. The statement in Section 1 that the 28 diagonal forms give all polarities extending the coordinate complement rests on the fundamental theorem of projective geometry, which was not checked against a source.
