# Orthocomplements on the subspaces of one cell $\mathbb F_4^3$

Section 38.59 of *Geometric Intuition of Quantum Computing* finds an eight-element Boolean algebra $\mathcal B_8$ inside the monoid $\mathcal M_{4096}$ of coordinatewise $\mathbb F_4$-affine maps of $\mathbb F_4^3$: its elements are the projections onto the eight coordinate subspaces, and the complement of a coordinate subspace is the complementary coordinate subspace. The section leaves open how to extend this to the subspaces that are not parallel to the axes, so as to obtain a complete modular lattice or an orthomodular lattice. This note settles the finite part of that question.

- The lattice of all linear subspaces of $\mathbb F_4^n$ has no orthocomplement, for every $n\ge2$ (Theorem 1; derivation, and for $n=3$ an exhaustive search that does not use the derivation).
- For $n=3$ there are exactly ten inclusion-reversing involutions of that lattice that extend the complement of $\mathcal B_8$. Up to rescaling the three axes they are two: the one defined by the Hermitian form $\sum x_i\bar y_i$ and the one defined by $\sum x_iy_i$ (Theorem 2; derivation and exhaustive search).
- For each of them the subspaces $U$ with $U\cap U^\perp=0$ form an orthomodular lattice. In the Hermitian case it has 26 elements, four blocks $2^3$ that share only $0$ and the whole space, and 81 two-valued states. In the other case it has 34 elements, ten blocks $2^3$ arranged as the Petersen graph together with one block $2^2$, and 12 two-valued states (Theorem 3; derivation for the lattice properties, exhaustive computation for the counts).
- These subspaces correspond one to one to the matrices with $P^2=P=P^\dagger$. Two such projections commute exactly when they lie in one Boolean block, and then their product is their meet (Theorem 5; derivation, and exhaustive computation for the counts).
- The orthomodular lattice is not modular and is not a sublattice of the lattice of all subspaces. The families closed under sum, intersection and $\perp$ are small: in the Hermitian case the maximal ones are the four Boolean blocks, so $\mathcal B_8$ cannot be enlarged; in the other case the maximal ones have twelve elements, and $\mathcal B_8$ lies in three of them (Theorem 6; derivation for the characterisation, exhaustive computation for the lists).
- Complements on families of subspaces that are not restrictions of an inclusion-reversing involution of the whole lattice exist; a twelve-element example is given in Section 7. They are not classified.
- With four or more axes neither form admits a two-valued state (Theorem 4; exhaustive computation for $n=4$, derivation for $n\ge5$).
- The affine maps of $\mathbb F_4^3$ number $4096^2$; 6785 of them are idempotent and their images are all 485 non-empty affine subspaces (Section 6; exhaustive computation).

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exhaustive computation* means a finite search or count done by the replay. *Literature, from memory* means a published result recalled without consulting the original; nothing below depends on such a result. The derivations have not yet been reread by a second reader.

## Replay

From the repository root, run the [standard-library replay](replay/f4-cell-orthocomplement-certificate.py) with Python 3.10 or later.

~~~sh
python3 -B experiments/quantum-geometry/replay/f4-cell-orthocomplement-certificate.py
~~~

It takes a few seconds, prints 73 checks and ends with `RESULT: as stated` and exit status 0. The two search routines used for Theorem 4 are first run on $n=3$, where they return the non-zero counts 81 and 12 that a brute-force enumeration of all $2^{12}$ and $2^{16}$ assignments also gives.

## 1. Setting

$\mathbb F_4=\{0,1,\omega,\omega^2\}$ with $\omega^2=\omega+1$, and $\bar x=x^2$. Let $V=\mathbb F_4^n$ and let $L(V)$ be the set of linear subspaces of $V$, ordered by inclusion. A *point* is a one-dimensional subspace and a *hyperplane* is a subspace of dimension $n-1$. There are $N=(4^n-1)/3$ points.

A *polarity* is a map $U\mapsto U^\perp$ of $L(V)$ to itself with

1. $U\le W\Rightarrow W^\perp\le U^\perp$,
2. $U^{\perp\perp}=U$.

An *orthocomplement* is a polarity with $U\cap U^\perp=0$ for every $U$. A point $p$ with $p\le p^\perp$ is called *absolute*; an orthocomplement is a polarity without absolute points.

Two consequences of 1 and 2 are used throughout. First, a polarity is a bijection and $U\le W\iff W^\perp\le U^\perp$: applying 1 to $W^\perp\le U^\perp$ gives $U\le W$. It therefore reverses every chain, sends a subspace of dimension $k$ to one of dimension $n-k$, sends points to hyperplanes, and turns sums into intersections. Second, for points $p,q$,

$$
p\le q^\perp\iff q\le p^\perp ,
$$

again by applying the polarity. Two points with $p\le q^\perp$ are called *conjugate*.

A nondegenerate form $B$ on $V$ that is bilinear and symmetric, or Hermitian, defines the polarity $U^\perp=\{y:B(x,y)=0\text{ for all }x\in U\}$. A point is absolute exactly when its vectors are isotropic, $B(x,x)=0$.

The coordinate subspaces are $U_S=\operatorname{span}\{e_i:i\in S\}$ for $S\subseteq\{1,\dots,n\}$. A polarity *extends the coordinate complement* when $U_S^\perp=U_{S^c}$ for all $S$. Since a polarity turns sums into intersections, this holds as soon as $e_i^\perp=\{x_i=0\}$ for each $i$.

## 2. No orthocomplement

**Theorem 1 (derivation).** For every $n\ge2$, every polarity of $L(\mathbb F_4^n)$ has an absolute point. Hence $L(\mathbb F_4^n)$ has no orthocomplement.

*Proof.* Let $\perp$ be a polarity and let $A$ be the $N\times N$ matrix indexed by points with $A_{pq}=1$ when $p\le q^\perp$ and $0$ otherwise. It is symmetric, and its trace is the number of absolute points.

Put $h=(4^{n-1}-1)/3$, the number of points of a hyperplane, and $c=(4^{n-2}-1)/3$, the number of points of the intersection of two distinct hyperplanes ($c=0$ when $n=2$). For points $p,q$,

$$
(A^2)_{pq}=\#\{r:\ r\le p^\perp\text{ and }r\le q^\perp\},
$$

because $A_{pr}=1$ means $p\le r^\perp$, that is $r\le p^\perp$. This number is $h$ when $p=q$ and $c$ when $p\ne q$, since $p^\perp\ne q^\perp$. So

$$
A^2=(h-c)I+cJ=4^{\,n-2}I+cJ ,
$$

where $J$ is the all-ones matrix. Every row of $A$ has $h$ ones, so the all-ones vector $\mathbf 1$ is an eigenvector with eigenvalue $h$. The symmetric matrix $A$ preserves the orthogonal complement of $\mathbf 1$, where $J=0$ and therefore $A^2=4^{n-2}$. On that complement the eigenvalues of $A$ are $\pm2^{n-2}$, with multiplicities $a$ and $b$, $a+b=N-1$. Hence

$$
\operatorname{tr}A=h+2^{\,n-2}(a-b).
$$

For $n\ge3$ the number $h=1+4+\dots+4^{n-2}$ is odd and $2^{n-2}(a-b)$ is even. For $n=2$, $h=1$ and $a+b=4$, so $a-b$ is even. In both cases $\operatorname{tr}A$ is odd, so it is not zero. $\square$

For $n=3$ the trace is $5+2(a-b)$.

**Exhaustive search for $n=3$.** The replay lists every bijection from the 21 points to the 21 lines with $p\le q^\perp\iff q\le p^\perp$, by backtracking over the points, without using forms or the proof above. There are 1288. Of these, 1008 have five absolute points, which are collinear, and 280 have nine. None has zero. The replay also checks that the 1288 are exactly the polarities defined by the 3024 invertible symmetric $3\times3$ matrices (three proportional matrices give one polarity, 1008 in all) and by the 280 invertible Hermitian matrices.

*Literature, from memory.* That every polarity of a finite projective plane has an absolute point is a theorem of Baer; the trace argument above is the standard proof.

## 3. The polarities that extend the coordinate complement

**Theorem 2 (derivation and exhaustive search).** For $n=3$ exactly ten polarities extend the coordinate complement:

- the polarity of the Hermitian form $H(x,y)=x_1\bar y_1+x_2\bar y_2+x_3\bar y_3$, which has nine absolute points;
- the polarities of the nine forms $S_c(x,y)=c_1x_1y_1+c_2x_2y_2+c_3x_3y_3$, $c\in(\mathbb F_4^\times)^3$ up to a common factor, each with five absolute points.

The substitution $x_i\mapsto d_ix_i$ with $d_i^2=c_i$ carries $S_c$ to $S_{(1,1,1)}(x,y)=\sum x_iy_i$ and maps every coordinate subspace to itself.

*Proof.* Each of the ten forms is nondegenerate and gives $e_i^\perp=\{x_i=0\}$. They define ten different polarities: the hyperplane $(1,1,1)^\perp$ under $S_c$ is $\{\sum c_ix_i=0\}$, which determines $c$ up to a factor, and the Hermitian polarity has a different number of absolute points. The exhaustive search finds exactly ten polarities with $e_i^\perp=\{x_i=0\}$ for $i=1,2,3$, nine with five absolute points and one with nine. Squaring is a bijection of $\mathbb F_4^\times$, so $d_i$ exists and is unique, and $S_c(x,y)=\sum (d_ix_i)(d_iy_i)$. $\square$

The rescalings $x\mapsto(d_1x_1,d_2x_2,d_3x_3)$ are the 27 linear units of $\mathcal M_{4096}$. Up to them there are two polarities to consider: $H$ and $S=S_{(1,1,1)}$.

## 4. The part on which a polarity is an orthocomplement

For a polarity $\perp$ of $L(\mathbb F_4^3)$ let

$$
\mathcal N(\perp)=\{U\in L(\mathbb F_4^3):\ U\cap U^\perp=0\}.
$$

It is the largest family of subspaces on which $\perp$ satisfies the axioms of an orthocomplement. A *frame* is a set of three pairwise conjugate non-absolute points. A *two-valued state* on $\mathcal N(\perp)$ is a map $s$ to $\{0,1\}$ with $s(\mathbb F_4^3)=1$ and $s(U+W)=s(U)+s(W)$, the sum taken in the integers, whenever $U\le W^\perp$ and $U,W,U+W\in\mathcal N(\perp)$.

**Theorem 3.** Let $\perp$ be a polarity of $L(\mathbb F_4^3)$.

1. *(derivation)* $\mathcal N(\perp)$ consists of $0$, the whole space, the non-absolute points $p$ and their lines $p^\perp$. Under inclusion and $\perp$ it is an orthomodular lattice. Two conjugate non-absolute points lie in exactly one frame, and the maximal Boolean subalgebras with eight elements are the frames. A two-valued state is the same thing as an assignment of $0$ or $1$ to the non-absolute points with exactly one $1$ in every frame, with $s(p^\perp)=1-s(p)$ and $s(0)=0$.
2. *(exhaustive computation)* If $\perp$ has nine absolute points, the twelve non-absolute points fall into four pairwise disjoint frames. $\mathcal N(\perp)$ has 26 elements, any two points of different frames have join the whole space, and there are $3^4=81$ two-valued states. For $H$ the frames are $\{e_1,e_2,e_3\}$ and $\{(1,a,b):ab=t\}$ for $t=1,\omega,\omega^2$.
3. *(exhaustive computation)* If $\perp$ has five absolute points, one of the sixteen non-absolute points is conjugate to no other non-absolute point; for $S$ it is $(1,1,1)$, whose line $x_1+x_2+x_3=0$ carries the five absolute points. The other fifteen lie in exactly two frames each and there are ten frames. Taking the frames as vertices and joining two frames that share a point gives a graph with ten vertices that is 3-regular, has no triangle or 4-cycle and has diameter 2. The replay finds an explicit isomorphism of this graph with the Petersen graph in its usual form: the vertices are the 2-element subsets of a 5-element set, and two of them are joined when they are disjoint. $\mathcal N(\perp)$ has 34 elements and $6\cdot2=12$ two-valued states.

*Proof of 1.* A line $l$ equals $p^\perp$ for the point $p=l^\perp$, and $l\cap l^\perp=0$ exactly when $p\not\le p^\perp$. So the elements are as stated, and $\perp$ maps $\mathcal N(\perp)$ to itself.

Lattice. Two distinct points lie on one line, so two distinct atoms $p,q$ have at most one common upper bound among the lines $r^\perp$; their join is that line if it exists and the whole space otherwise. Meets are obtained by applying $\perp$.

Frames. Let $p,q$ be conjugate non-absolute points and let $k=p^\perp\cap q^\perp$, a point, conjugate to both. Suppose $k$ is absolute, $k\le k^\perp$. Then $k^\perp$ contains $k$ and, by conjugacy, $p$ and $q$. The line $q^\perp$ contains $p$ and $k$, and $p\ne k$ because $p\not\le p^\perp$. So $q^\perp=k^\perp$ and $q=k$, which contradicts $q\not\le q^\perp$. Hence $k$ is non-absolute and $\{p,q,k\}$ is the only frame through $p$ and $q$.

Orthomodular law. The only case with content is an atom $p$ below a line $q^\perp$, that is, $p$ and $q$ conjugate. Then $q^\perp\wedge p^\perp=k$ with $k$ as above, and $p\vee k=q^\perp$ because $p,k\le q^\perp$ are distinct. So $q^\perp=p\vee(q^\perp\wedge p^\perp)$.

States. Additivity on $p\le(p^\perp)^\perp$ gives $s(p)+s(p^\perp)=1$. For a frame $\{p,q,k\}$, additivity on $p\le q^\perp$ gives $s(k^\perp)=s(p)+s(q)$, so $s(p)+s(q)+s(k)=1$. Additivity with $U=W=0$ gives $s(0)=0$. These are all the instances of additivity: when $U$ and $W$ are both non-zero and $U\le W^\perp$, either $W=U^\perp$ or $U,W$ are conjugate points. $\square$

For parts 2 and 3 the replay computes, for each of the 1288 polarities, the number of non-absolute points, the frames, the number of frames through each point and the number of two-valued states. The result is the same for all 280 polarities of the first kind and the same for all 1008 of the second. For each of the 280 it checks that two points of different frames span a line whose pole lies on that line, so that this line is not in $\mathcal N(\perp)$ and the join is the whole space. For each of the 1008 it finds the isomorphism with the Petersen graph. For $H$ and $S$ it also builds $\mathcal N(\perp)$ as sets of vectors, compares it with the subspaces that satisfy $U\cap U^\perp=0$ among all 44, and checks the lattice property, the orthomodular law, the element counts and the listed frames directly.

A short derivation of the frames of $H$, for the reader who wants one. For $x\ne0$, $x\bar x=x^3=1$, so $H(x,x)$ is the number of non-zero coordinates modulo 2: the non-isotropic points are the three $e_i$ and the nine $(1,a,b)$ with $a,b\ne0$. And $H((1,a,b),(1,c,d))=1+a\bar c+b\bar d$ vanishes exactly when $a\bar c$ and $b\bar d$ are $\omega$ and $\omega^2$ in some order, that is, when $(c,d)=(a\omega,b\omega^2)$ or $(a\omega^2,b\omega)$. Both keep the product $ab$.

**What this means for $\mathcal B_8$.** The block of the coordinate frame is $\mathcal B_8$. In the Hermitian case the other three blocks meet it only in $0$ and the whole space, so nothing constrains the values of a state across blocks. In the other case blocks overlap, but states still exist. Neither case shows the obstruction that appears with four axes.

### 4.1 The same lattice as self-adjoint projections

For a nondegenerate symmetric bilinear or Hermitian form $B$ on $V=\mathbb F_4^n$, the adjoint $P^\dagger$ of a matrix $P$ is defined by $B(Px,y)=B(x,P^\dagger y)$. For $S$ it is the transpose and for $H$ the conjugate transpose.

**Theorem 5.**

1. *(derivation)* $P\mapsto\operatorname{im}P$ is a bijection from the matrices with $P^2=P=P^\dagger$ onto the subspaces $U$ with $U\cap U^\perp=0$, and $\ker P=(\operatorname{im}P)^\perp$.
2. *(derivation)* If two such matrices commute, $PQ$ is again one, with image $\operatorname{im}P\cap\operatorname{im}Q$. If they do not commute, $PQ$ is not self-adjoint.
3. *(exhaustive computation, $n=3$)* For $H$ there are 26 such matrices and for $S$ there are 34. The eight diagonal ones are the projections of $\mathcal B_8$. Two of them commute exactly when they lie in one Boolean block of $\mathcal N(\perp)$: the eight-element block of a frame, or the four-element block $\{0,P,I-P,I\}$ of a point that lies in no frame. For $H$, 244 ordered pairs commute and 432 do not; for $S$, 436 and 720.

*Proof.* 1. Let $P^2=P=P^\dagger$. For $u=Px$ and $k\in\ker P$, $B(u,k)=B(Px,k)=B(x,Pk)=0$, so $\ker P\le(\operatorname{im}P)^\perp$, and both have dimension $n-\operatorname{rank}P$. Hence $\ker P=(\operatorname{im}P)^\perp$ and $\operatorname{im}P\cap(\operatorname{im}P)^\perp=\operatorname{im}P\cap\ker P=0$. Conversely let $U\cap U^\perp=0$. Then $V=U\oplus U^\perp$ by dimension, and for the projection $P$ onto $U$ along $U^\perp$ one has $B(Px,y)=B(Px,Py)=B(x,Py)$, because $Px\in U$, $(I-P)y\in U^\perp$ and likewise with $x$ and $y$ exchanged. A projection is determined by its image and kernel, so the map is injective.

2. If $PQ=QP$ then $(PQ)^2=P^2Q^2=PQ$ and $(PQ)^\dagger=Q^\dagger P^\dagger=QP=PQ$. Its image lies in $\operatorname{im}P\cap\operatorname{im}Q$, and it fixes every vector of that intersection. If $PQ\ne QP$ then $(PQ)^\dagger=QP\ne PQ$. $\square$

So on one Boolean block the meet is the product of projections, exactly as $P\wedge Q=P\star Q$ on $\mathcal B_8$; across blocks the product leaves the lattice.

### 4.2 Modular law and orthocomplement together

**Theorem 6.** Let $\perp$ be the polarity of $H$ or of $S$ on $\mathbb F_4^3$.

1. *(exhaustive computation)* $\mathcal N(\perp)$ is not modular, and it is not a sublattice of $L(\mathbb F_4^3)$: when the line through two atoms $p,q$ is not in $\mathcal N(\perp)$, their join in $\mathcal N(\perp)$ is the whole space. This happens for 54 of the 66 pairs of atoms for $H$ and for 30 of the 120 pairs for $S$.
2. *(derivation for the characterisation, exhaustive computation for the lists)* A family $\mathcal S\subseteq\mathcal N(\perp)$ that contains $0$ and the whole space is closed under sum, intersection and $\perp$ exactly when its set $A$ of atoms satisfies $(p+q)^\perp\in A$ for all distinct $p,q\in A$ and $\mathcal S=\{0,V\}\cup A\cup\{p^\perp:p\in A\}$. Such a family is a sublattice of $L(\mathbb F_4^3)$, hence modular, and $\perp$ is an orthocomplement on it.
   - For $H$ these families have 0, 1 or 3 atoms: 1, 12 and 4 of them. The maximal ones are the four Boolean blocks. In particular no family of this kind properly contains $\mathcal B_8$.
   - For $S$ they have 0, 1, 3 or 5 atoms: 1, 16, 10 and 15 of them. The maximal ones are the 15 families with five atoms, each consisting of a point $r$ and the four non-isotropic points of the line $r^\perp$ and having twelve elements, and the four-element family of the point $(1,1,1)$. $\mathcal B_8$ lies in three of the twelve-element families, one for each coordinate axis.

*Proof of the characterisation.* Let $\mathcal S$ be closed. For distinct atoms $p,q$ of $\mathcal S$ the line $p+q$ is in $\mathcal S$, so its pole $(p+q)^\perp$ is an atom of $\mathcal S$. Every line of $\mathcal S$ is $p^\perp$ for the atom $p=l^\perp$. Conversely let $A$ satisfy the condition. The sum of two distinct atoms is the line $r^\perp$ with $r=(p+q)^\perp\in A$. The intersection of two distinct lines $p^\perp,q^\perp$ is $(p+q)^\perp\in A$. An atom and a line have sum the line or the whole space and intersection the atom or $0$. $\square$

The argument for $H$ can also be read off Theorem 3: atoms of different frames span a line outside $\mathcal N(\perp)$, so a closed family has all its atoms in one frame.

Taken together: the full lattice of subspaces is modular and has no orthocomplement (Theorem 1); the largest family on which a compatible polarity is an orthocomplement is orthomodular and not modular; and the families on which both hold are the small ones just listed.

## 5. Four or more axes

For $V=\mathbb F_4^n$ with the form $H(x,y)=\sum x_i\bar y_i$ or $S(x,y)=\sum x_iy_i$, a *frame* is a set of $n$ pairwise orthogonal non-isotropic points.

**Theorem 4.** For $n\ge4$ and either form, no assignment of $0$ or $1$ to the non-isotropic points of $\mathbb F_4^n$ has exactly one $1$ in every frame. For $n\le3$ such assignments exist.

*Proof.* $n=4$ *(exhaustive computation).* For $H$ there are 40 non-isotropic points and 40 frames, four through each point. For $S$ there are 64 non-isotropic points and 160 frames, ten through each point. Two independent searches, one branching on frames and one branching on points with unit propagation, find no assignment in either case.

$n\ge5$ *(derivation).* Suppose $s$ is such an assignment. The standard basis is a frame, so $s(e_i)=1$ for one $i$; both forms are invariant under permutations of the coordinates, so let $i=1$. Let $W=\operatorname{span}(e_1,\dots,e_4)$. The form restricted to $W$ is the standard form on $\mathbb F_4^4$, and for every frame $F$ of $W$ the set $F\cup\{e_5,\dots,e_n\}$ is a frame of $\mathbb F_4^n$. Taking $F=\{e_1,\dots,e_4\}$ shows $s(e_5)=\dots=s(e_n)=0$. Then every frame of $W$ carries exactly one $1$, which contradicts the case $n=4$.

$n\le3$: the counts are 81 and 12 for $n=3$ by Theorem 3, 2 and 4 for $n=2$, and 1 for $n=1$. $\square$

In particular the subspaces $U$ of $\mathbb F_4^n$ with $U\cap U^\perp=0$ carry no two-valued state when $n\ge4$, because such a state restricts to an assignment of this kind: for a frame $\{p_1,\dots,p_n\}$ the form is nondegenerate on each partial sum $p_1+\dots+p_k$, so these sums belong to the family, and additivity along them gives $s(p_1)+\dots+s(p_n)=s(\mathbb F_4^n)=1$.

**The forty points of the Hermitian form on $\mathbb F_4^4$ *(exhaustive computation).*** In $\mathbb Z[\omega]^4\subset\mathbb C^4$, with $\omega$ a primitive cube root of unity, take the four standard basis vectors and, for $a,b\in\{0,1,2\}$,

$$
(0,1,-\omega^a,\omega^b),\qquad(1,0,-\omega^a,-\omega^b),\qquad(1,-\omega^a,0,\omega^b),\qquad(1,\omega^a,\omega^b,0).
$$

Reduction modulo 2 maps these forty vectors bijectively onto the forty non-isotropic points of $(\mathbb F_4^4,H)$, and two of the vectors are orthogonal in $\mathbb C^4$ exactly when their reductions are orthogonal over $\mathbb F_4$; there are 240 orthogonal pairs. So the case $n=4$ of Theorem 4 for $H$ is also a statement about forty rays of $\mathbb C^4$.

*Literature, from memory.* These forty rays are known as the Witting configuration, and the absence of an assignment with one $1$ in each of its forty orthogonal tetrads is due to Zimba and Penrose.

## 6. Affine maps of $\mathbb F_4^3$

The monoid $\mathcal M_{4096}$ consists of the affine maps $x\mapsto Ax+b$ with $A$ diagonal. Its 125 idempotents have as images the 125 non-empty affine subspaces parallel to coordinate subspaces. Dropping the condition on $A$ *(exhaustive computation)*:

- there are $4^9\cdot4^3=4^{12}=4096^2$ affine maps;
- $x\mapsto Ax+b$ is idempotent exactly when $A^2=A$ and $Ab=0$; the idempotent matrices number $1,336,336,1$ in ranks $0,1,2,3$, and the idempotent affine maps number $64+336\cdot16+336\cdot4+1=6785$;
- their images are all $64+336+84+1=485$ non-empty affine subspaces of $\mathbb F_4^3$;
- those with $A$ diagonal are the 125 of $\mathcal M_{4096}$.

The affine subspaces together with the empty set form a lattice that is not modular *(derivation)*: two parallel lines $l,l'$ have rank 2 each, their join is a plane of rank 3 and their meet is empty of rank 0, and in a modular lattice of finite length $r(l)+r(l')=r(l\vee l')+r(l\wedge l')$. The modular lattice attached to the cell is $L(\mathbb F_4^3)$, with 44 elements, to which Theorems 1 to 3 apply.

## 7. Scope

- Theorem 1 excludes an orthocomplement on all linear subspaces for any number of axes. Theorems 2 and 3 describe every orthogonality on one cell that comes from an inclusion-reversing involution of the full lattice and agrees with $\mathcal B_8$. Orthogonality relations that are not restrictions of such an involution are not classified here.
- Such relations exist *(exhaustive computation)*. Let $p_1=(1,1,1)$ with the line $l_1:\ x_1+x_2+x_3=0$, and $p_2=(1,\omega^2,\omega^2)$ with the line $l_2:\ x_1+\omega x_2+x_3=0$. The twelve subspaces $\mathcal B_8\cup\{p_1,l_1,p_2,l_2\}$, ordered by inclusion, with the coordinate complement on $\mathcal B_8$ and $p_k\leftrightarrow l_k$, form an orthomodular lattice in which every element $U$ satisfies $U\cap U'=0$ and $U+U'=\mathbb F_4^3$. Of the ten polarities of Theorem 2, two map $p_1$ to $l_1$, one maps $p_2$ to $l_2$, and none does both. So this complement is not the restriction of any polarity.
- Which of the two forms a model should use is not decided by these results.
- Theorem 4 treats the two standard forms. Other nondegenerate forms in dimension four or more are not treated.
- The other parts of the open question in §38.59 (a paraconsistent consequence relation, power objects in a realizability setting) are not touched.
