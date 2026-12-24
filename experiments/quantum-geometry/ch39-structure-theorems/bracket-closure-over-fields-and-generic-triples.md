# Lie algebras over any field in which X, Y, [X,Y] close, and three points that generate a whole comparison structure

On the three-sphere any two independent tangent directions and their commutator span the whole three-dimensional tangent space. This note asks how much this property says when nothing else is known. It lists all Lie algebras, over every field of characteristic different from 3 and in every dimension, in which $X$, $Y$ and $[X,Y]$ always span a subalgebra. If the span must also have dimension three, the algebra is given by a quadratic form in three variables without nontrivial zeros. Over the real numbers there is one such algebra, $\mathfrak{su}(2)$. Over the rational numbers there are infinitely many, and over finite fields there is none. Characteristic 3 is a true exception, because of the octonions. For the Lie algebra of a compact group the failure to close is all or nothing: the largest error is either 0 or exactly half the square of the largest operator norm. Finally the property has a version without tangent vectors. In a connected, complete comparison structure of finite feature rank almost every three points generate a dense part of the structure. So "any three points lie in a closed part of dimension at most three" singles out the groups $SU(2)$ and $SO(3)$ among the noncommutative structures.

## 1. The question

Chapter 39 of *Geometric Intuition for Quantum Computing* uses the property in two places.

- [Section 39.5](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s28-dyad-relation-future-and-second-order-field.md), in its first subsection, states that two non-collinear directions together with their commutator make the three-dimensional tangent space of $S^3$ ("$2+1=3$").
- [Section 39.1](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md) selects the group $S^3=SU(2)$ among all structures that compare points. The selection is made by Law (III), which asks for noncommutativity and then for the least possible feature rank. The section discusses other laws that lead to the same Lie algebra.

The note on the [handed second-order law](handed-second-order-law-and-bracket-closure.md) treats the property for real Lie algebras. Its Theorem 6 says that in dimension at least 2 only $\mathfrak{su}(2)$ has it, and its Theorem 7 lists the real algebras in which the span closes but may be smaller. Three questions remain.

1. Is this a fact about the real numbers? Section 39.1 also considers the points of $S^3$ with rational coordinates. Which algebras close over the rational numbers and over other fields?
2. If a compact group is not $SU(2)$ or $SO(3)$, how far is the span from closing? Can the property hold approximately?
3. Can the property be stated for points of the structure, without tangent vectors?

Theorems 1 to 3 answer the first question, Theorem 4 the second, Theorems 5 and 6 the third.

## 2. Definitions

**Closure.** $K$ is a field and $\mathfrak g$ is a Lie algebra over $K$ of any dimension, finite or infinite. In particular $[X,X]=0$ for all $X$. Consider the conditions

- (C) for all $X,Y\in\mathfrak g$ the span of $X,Y,[X,Y]$ is a subalgebra;
- (C₃) for all linearly independent $X,Y\in\mathfrak g$ the span of $X,Y,[X,Y]$ is a subalgebra of dimension 3.

Write $\operatorname{ad}_XY=[X,Y]$. For $X\ne0$ let $D_X$ be the operator induced by $\operatorname{ad}_X$ on the quotient space $\mathfrak g/KX$. It is defined because $\operatorname{ad}_XX=0$. The class of $Y$ in this quotient is written $\bar Y$.

**Brackets in dimension three.** For a $3\times3$ matrix $S$ over $K$ let $\mathfrak g(S)$ be $K^3$ with $[x,y]=S(x\times y)$, where $\times$ is the usual cross product. A matrix $S$ is called *anisotropic* if $z^TSz\ne0$ for all $z\ne0$ in $K^3$. An anisotropic matrix is invertible.

**Quaternion algebras.** Let $\operatorname{char}K\ne2$ and $a,b\in K$ be nonzero. The quaternion algebra $Q=(a,b)_K$ has the basis $1,i,j,k$ with $i^2=a$, $j^2=b$, $ij=-ji=k$. Let $Q_0=\operatorname{span}(i,j,k)$ be the space of trace-zero elements, with $[x,y]=xy-yx$. The norm $n$ satisfies $x^2=-n(x)$ for $x\in Q_0$, so $n(xi+yj+zk)=-ax^2-by^2+abz^2$. We use the standard fact that $Q$ is either a division algebra, and then $n(x)\ne0$ for $x\ne0$, or isomorphic to the matrix algebra $M_2(K)$.

**Invariant inner product.** A real Lie algebra $\mathfrak g$ has an invariant positive definite inner product if $\langle[X,Y],Z\rangle=-\langle Y,[X,Z]\rangle$ for all $X,Y,Z$. Then every $\operatorname{ad}_X$ is skew. The Lie algebra of a compact Lie group has such an inner product.

**Comparison structure.** This is a nonempty set $M$ with a map $[\cdot,\cdot,\cdot]:M^3\to M$, the *transfer*, and a symmetric function $\kappa:M^2\to\mathbb R$, the *reading*, such that

- $[x,x,z]=z$, $[x,z,z]=x$ and $[[x,y,z],u,v]=[x,y,[z,u,v]]$;
- $\kappa(x,y)=1$ if and only if $x=y$;
- $\kappa([x,u,v],[y,u,v])=\kappa(x,y)=\kappa([u,v,x],[u,v,y])$.

The structure has *finite feature rank* if there are a number $r$ and a map $\varphi:M\to\mathbb R^r$ with $\kappa(x,y)=\langle\varphi(x),\varphi(y)\rangle$ for the Euclidean inner product. The least such $r$ is written $\operatorname{rk}\kappa$. The structure is

- *noncommutative* if $[x,y,z]\ne[z,y,x]$ for some $x,y,z$;
- *chain connected* if for every $\varepsilon>0$ any two points are joined by a finite chain in which consecutive readings exceed $1-\varepsilon$;
- *reading complete* if $\kappa(x_m,x_n)\to1$ $(m,n\to\infty)$ implies $\kappa(x_n,a)\to1$ for some $a\in M$.

These are the notions of Section 39.1 and of the note on [ranks of ternary comparison](ternary-comparison-rank-spectrum.md). The book also asks for $\kappa\ge0$. This is not used below. A *substructure* is a nonempty subset that is closed under the transfer. The distance of two points is $\sqrt{2-2\kappa(x,y)}=\lvert\varphi(x)-\varphi(y)\rvert$.

The standard example is $S^3$ with $[x,y,z]=xy^{-1}z$ and $\kappa(x,y)=\frac{1+\langle x,y\rangle}2$.

## 3. Results

**Theorem 1 (all algebras that close).** Let $\operatorname{char}K\ne3$. A Lie algebra $\mathfrak g$ over $K$, of finite or infinite dimension, satisfies (C) if and only if it is of one of the following types.

1. $[\mathfrak g,[\mathfrak g,\mathfrak g]]=0$.
2. $\mathfrak g=KX\oplus V$ with an abelian ideal $V$ on which $D=\operatorname{ad}_X$ satisfies $D^2=pD+q$ for some $p,q\in K$.
3. $\mathfrak g=KX\oplus V\oplus W$ with $\operatorname{ad}_X=1$ on $V$, $\operatorname{ad}_X=2$ on $W$, $[V,V]\subseteq W$ and $[V,W]=[W,W]=0$.
4. $\dim\mathfrak g=3$ and $[\mathfrak g,\mathfrak g]=\mathfrak g$.

If $\operatorname{char}K\ne2$, type 4 consists exactly of the algebras $Q_0$ of the quaternion algebras $Q$ over $K$. For $K=\mathbb R$ these are $\mathfrak{su}(2)$ and $\mathfrak{sl}(2,\mathbb R)$. If $K=\mathbb R$, $\dim\mathfrak g<\infty$ and (C) fails, then the pairs $(X,Y)$ whose span closes form a set of Lebesgue measure zero in $\mathfrak g^2$.

All finite fields and all fields of characteristic 2 are included, also the field with two elements. In characteristic 2 the number 2 in type 3 is 0.

**Theorem 2 (three-dimensional closure).** Let $\operatorname{char}K\ne3$ and $\dim\mathfrak g\ge2$, possibly infinite. Then (C₃) holds if and only if $\mathfrak g\cong\mathfrak g(S)$ with a symmetric anisotropic matrix $S$.

1. If $\operatorname{char}K\ne2$, this means $\mathfrak g\cong Q_0$ for a quaternion **division** algebra $Q$ over $K$. Over $\mathbb R$ only $\mathfrak{su}(2)$ remains.
2. Over $\mathbb Q$ there are infinitely many. For $p=1$ and for every prime $p\equiv3\pmod4$ let $\mathfrak g_p$ have the basis $e_1,e_2,e_3$ with $[e_1,e_2]=e_3$, $[e_3,e_1]=e_2$, $[e_2,e_3]=p\thinspace e_1$. All $\mathfrak g_p$ satisfy (C₃) and become $\mathfrak{su}(2)$ over $\mathbb R$. No two of them are isomorphic over $\mathbb Q$. The algebra $\mathfrak g_1$ is the space of rational trace-zero quaternions, the tangent algebra of the rational points of $S^3$.
3. If $\operatorname{char}K=2$, a symmetric $S$ is anisotropic if and only if $S_{11},S_{22},S_{33}$ are linearly independent over the subfield $K^2$ of squares. So algebras with (C₃) exist if and only if $[K:K^2]>2$. An example is $S=\operatorname{diag}(1,s,t)$ over $\mathbb F_2(s,t)$. Over perfect fields there is none.
4. Over an algebraically closed field and over a finite field, of any characteristic including 3, no Lie algebra of dimension at least 2 satisfies (C₃).

**Theorem 3 (characteristic 3).** Let $\operatorname{char}K=3$, let $O$ be an octonion algebra over $K$ and let $O_0$ be its trace-zero part with $[x,y]=xy-yx$. Then $O_0$ is a Lie algebra of dimension 7 with $[O_0,O_0]=O_0$. It satisfies (C) and is of none of the types 1 to 4. If the norm of $O$ has no nontrivial zero, $O_0$ satisfies (C₃). Such $O$ exist, for example over $\mathbb F_3(r,s,t)$.

So the assumption $\operatorname{char}K\ne3$ cannot be dropped in Theorems 1 and 2. In every characteristic other than 2 and 3 the space $O_0$ closes in the same way, and only the Jacobi identity fails. So over $\mathbb R$ the Jacobi identity cannot be dropped in Theorem 2.

**Theorem 4 (invariant inner product).** Let $\mathfrak g$ be a real Lie algebra with an invariant positive definite inner product.

1. *One direction suffices.* Let $\dim\mathfrak g$ be arbitrary, possibly infinite. If there is one non-central $X$ with $[X,[X,Y]]\in\operatorname{span}(X,Y,[X,Y])$ for all $Y$, then $\mathfrak g\cong\mathfrak{su}(2)$. So $\mathfrak g$ satisfies (C) if and only if it is abelian or isomorphic to $\mathfrak{su}(2)$.

Now let $\dim\mathfrak g$ be finite. For orthonormal $X,Y$ let the *defect* $\delta(X,Y)$ be the distance of $[X,[X,Y]]$ from $\operatorname{span}(X,Y,[X,Y])$, and let $L=\max_{\lvert X\rvert=1}\lVert\operatorname{ad}_X\rVert$.

2. *Variance.* $\delta(X,Y)^2=\lvert\operatorname{ad}_X^2Y\rvert^2-\lvert\operatorname{ad}_XY\rvert^4$. For a fixed unit vector $X$ and $\dim\mathfrak g\ge2$ the maximum of $\delta(X,Y)$ over $Y$ is $\frac{\Lambda_{\max}-\Lambda_{\min}}2$, where $\Lambda_{\max}\ge\Lambda_{\min}\ge0$ are the extreme eigenvalues of $-\operatorname{ad}_X^2$ on $X^\perp$.
3. *Zero or maximal.* If $\mathfrak g$ is not abelian, then

$$
\max_{X,Y}\delta(X,Y)=\begin{cases}0&\text{if }\mathfrak g\cong\mathfrak{su}(2),\\ \tfrac12L^2&\text{otherwise.}\end{cases}
$$

4. *Angle.* If $\mathfrak g$ is not abelian, the supremum of $\delta(X,Y)/\lvert[X,[X,Y]]\rvert$ over the orthonormal pairs with $[X,Y]\ne0$ is 0 for $\mathfrak{su}(2)$ and 1 for every other $\mathfrak g$. The value 1 is never attained.

So if $\mathfrak g$ is not abelian and $\delta<\frac12L^2$ for all orthonormal pairs, then $\delta=0$ and $\mathfrak g\cong\mathfrak{su}(2)$.

**Theorem 5 (what two elements generate).** Let $\mathfrak g$ be a nonabelian real Lie algebra of finite dimension with an invariant positive definite inner product, $\mathfrak z$ its centre and $\mathfrak s=[\mathfrak g,\mathfrak g]$. The largest dimension of a subalgebra generated by two elements is $\dim\mathfrak s+\min(2,\dim\mathfrak z)$. Almost every pair generates a subalgebra of this dimension. So all subalgebras generated by two elements have dimension

- at most 3 if and only if $\mathfrak g\cong\mathfrak{su}(2)$;
- at most 4 if and only if $\mathfrak g\cong\mathfrak{su}(2)$ or $\mathfrak g\cong\mathfrak{su}(2)\oplus\mathbb R$;
- at most 5 if and only if $\mathfrak g\cong\mathfrak{su}(2)\oplus\mathbb R^k$ for some $k\ge0$.

**Theorem 6 (three points).** Let $M$ be a comparison structure of finite feature rank that is chain connected and reading complete. Then for every base point $o$ the product $xy=[x,o,y]$ makes $M$ a compact connected Lie group. Up to isomorphism it does not depend on $o$, and $M$ has a unique probability measure that is invariant under all translations.

(a) For almost every triple $(x,y,z)\in M^3$ the substructure generated by $x,y,z$ is dense in $M$. If $M$ is noncommutative, two points never generate a dense substructure.

(b) For almost every triple the substructure $S$ generated by it has $\operatorname{rk}(\kappa|_S)=\operatorname{rk}\kappa$, and $S$ is commutative if and only if $M$ is.

(c) If $M$ is noncommutative, the following are equivalent.

1. The group $M$ is isomorphic to $SU(2)$ or $SO(3)$.
2. Any two tangent vectors at a point and their bracket span a subalgebra.
3. There is one non-central tangent vector $X$ with $[X,[X,Y]]\in\operatorname{span}(X,Y,[X,Y])$ for all $Y$.
4. For some invariant inner product on the tangent algebra $\delta(X,Y)<\frac12L^2$ for all orthonormal $X,Y$.
5. Any three points of $M$ lie in a closed substructure of dimension at most 3.
6. The set of triples that lie in a closed substructure of dimension at most 3 does not have measure zero.

Both groups occur, $S^3$ with $\kappa=\frac{1+\langle x,y\rangle}2$ and $SO(3)$ with $\kappa=\frac{1+\operatorname{tr}(xy^{-1})}4$.

(d) If $M$ is commutative, it is a torus. Then item 2 always holds, and item 5 holds if and only if $\dim M\le3$.

A closed substructure is a translate of a closed subgroup, hence a submanifold, and its dimension is meant.

## 4. Closure as a quadratic equation

**Lemma 1.** Let $T$ be a linear operator on a vector space $U$ over $K$, of any dimension, with $T^2v\in\operatorname{span}(v,Tv)$ for all $v$. Then $f(T)=0$ for some monic $f\in K[x]$ of degree 2.

*Proof.* Suppose first that every nonzero vector is an eigenvector. If $v,w$ are independent and $Tv=cv$, $Tw=c'w$, $T(v+w)=c''(v+w)$, then $c=c''=c'$. So $T$ is a scalar $c$, and $f=(x-c)^2$ works. Otherwise fix $v$ with $v,Tv$ independent, write $T^2v=pTv+qv$ and put $f=x^2-px-q$. This is the minimal polynomial of $v$. Let $u\in U$. The space $U'=\operatorname{span}(v,Tv,u,Tu)$ is $T$-invariant and finite-dimensional. By the rational canonical form it contains a vector $w$ whose minimal polynomial is the minimal polynomial $m$ of $T$ on $U'$. Since $T^2w\in\operatorname{span}(w,Tw)$, the degree of $m$ is at most 2. Since $f$ divides $m$, $m=f$ and $f(T)u=0$. ∎

**Lemma 2.** For a Lie algebra over any field the following are equivalent.

- (C).
- Any two elements generate a subalgebra of dimension at most 3.
- $[X,[X,Y]]\in\operatorname{span}(X,Y,[X,Y])$ for all $X,Y$.
- (Q) For every $X\ne0$ there is a monic polynomial of degree 2 over $K$ that annihilates $D_X$.
- $X\wedge Y\wedge[X,Y]\wedge[X,[X,Y]]=0$ for all $X,Y$.

If $\operatorname{span}(X,Y,[X,Y])$ is a subalgebra, the last expression vanishes for this pair.

*Proof.* The span of $X,Y,[X,Y]$ is a subalgebra if and only if it contains $[X,[X,Y]]$ and $[Y,[X,Y]]$. The second condition is the first one for the pair $(Y,X)$. So (C) is equivalent to the third statement. If the span is a subalgebra, it is the one generated by $X,Y$ and has dimension at most 3. Conversely let $X,Y$ generate a subalgebra $\mathfrak h$ with $\dim\mathfrak h\le3$. If $X,Y,[X,Y]$ are independent, they span $\mathfrak h$. If they are dependent, then $[X,Y]=0$, or $X,Y$ are independent and $[X,Y]\in\operatorname{span}(X,Y)$. In both cases the span is a subalgebra.

For fixed $X\ne0$ the third statement says $D_X^2\bar Y\in\operatorname{span}(\bar Y,D_X\bar Y)$ for all $\bar Y$. By Lemma 1 this implies (Q), and (Q) implies it at once.

Suppose that the wedge product vanishes. If $X,Y,[X,Y]$ are independent, then $[X,[X,Y]]$ is in their span. If they are dependent, the span is a subalgebra, as just seen. The remaining claim is clear. ∎

**Lemma 3 (dimension three).** Let $K$ be any field.

(a) Every alternating bilinear map $K^3\times K^3\to K^3$ has the form $S(x\times y)$ for exactly one matrix $S$. Its columns are $[e_2,e_3],[e_3,e_1],[e_1,e_2]$, and its image spans $SK^3$.

(b) $[x,y]=S(x\times y)$ satisfies the Jacobi identity if and only if $Sa=0$ for $a=(S_{32}-S_{23},\thinspace S_{13}-S_{31},\thinspace S_{21}-S_{12})$. So an invertible $S$ gives a Lie algebra if and only if it is symmetric.

(c) $\det(x,y,[x,y])=z^TSz$ with $z=x\times y$. As $(x,y)$ runs over all independent pairs, $z$ takes every nonzero value.

(d) In the basis $Pe_1,Pe_2,Pe_3$ with invertible $P$ the matrix of the bracket is $(\det P)\thinspace P^{-1}SP^{-T}$. In particular $P=t$ replaces $S$ by $tS$.

(e) Let $\operatorname{char}K\ne2$ and $Q=(a,b)_K$. In the basis $i,j,k$ the bracket of $Q_0$ has $S=\operatorname{diag}(-2b,-2a,2)$, and $n(Sz)=2ab\cdot z^TSz$.

*Proof.* (a) is the fact that $e_2\times e_3=e_1$, $e_3\times e_1=e_2$, $e_1\times e_2=e_3$.

(b) The Jacobi sum is linear in each argument and vanishes when two arguments are equal. So it is enough to evaluate it at $e_1,e_2,e_3$. There it is $\sum_i[e_i,Se_i]=S\sum_ie_i\times Se_i$. The three products are $(0,-S_{31},S_{21})$, $(S_{32},0,-S_{12})$ and $(-S_{23},S_{13},0)$, with sum $a$.

(c) $\det(x,y,w)=(x\times y)\cdot w$ gives the formula. If $z\ne0$, let $u,v$ be a basis of the plane $\lbrace w:z\cdot w=0\rbrace$. Then $u\times v\ne0$ is orthogonal to this plane, so it is a multiple of $z$, and rescaling $u$ gives $z$ itself.

(d) follows from $(Px)\times(Py)=(\det P)P^{-T}(x\times y)$.

(e) $[j,k]=jk-kj=-2bi$, $[k,i]=-2aj$ and $[i,j]=2k$. And $n(Sz)=-a(2bz_1)^2-b(2az_2)^2+ab(2z_3)^2=2ab(-2bz_1^2-2az_2^2+2z_3^2)$. ∎

## 5. Proof of Theorem 1

**The measure statement.** The wedge product in Lemma 2 is a polynomial map from $\mathfrak g^2$ to $\Lambda^4\mathfrak g$. If (C) fails, it is not the zero map. So its zero set has measure zero, and this set contains all pairs whose span closes.

**Type 4 in characteristic other than 2.** Let $\dim\mathfrak g=3$ and $[\mathfrak g,\mathfrak g]=\mathfrak g$. By Lemma 3 $\mathfrak g=\mathfrak g(S)$ with $S$ invertible and symmetric. A symmetric matrix over $K$ becomes diagonal under a suitable congruence $S\mapsto ASA^T$. So by Lemma 3(d) we may assume that $S=\operatorname{diag}(d_1,d_2,d_3)$ with nonzero entries, and after rescaling the basis that $d_3=2$. With $b=-\frac{d_1}2$ and $a=-\frac{d_2}2$ this is the matrix of $Q_0$ for $Q=(a,b)_K$. Conversely the matrix in Lemma 3(e) is invertible, so $[Q_0,Q_0]=Q_0$. Over $\mathbb R$ the quaternion algebras are Hamilton's quaternions $\mathbb H$ and $M_2(\mathbb R)$, with $\mathbb H_0\cong\mathfrak{su}(2)$ and $M_2(\mathbb R)_0=\mathfrak{sl}(2,\mathbb R)$.

**The four types satisfy (C).** This holds over every field. Type 1 has $[X,[X,Y]]=0$. In type 4 any two elements generate a subalgebra of dimension at most 3. For types 2 and 3 we verify (Q) for an element $Z\ne0$.

*Type 2.* Let $Z=cX+v$ with $v\in V$. If $c\ne0$, the map $V\to\mathfrak g/KZ$ is an isomorphism and $D_Z$ becomes $cD$, because $[Z,w]=cDw$ for $w\in V$. This operator satisfies a quadratic equation. If $c=0$, $\operatorname{ad}_v$ maps $\mathfrak g$ to $V$ and $V$ to 0, so $\operatorname{ad}_v^2=0$.

*Type 3.* Let $N=V\oplus W$ and $Z=cX+m$ with $m=v+w\in N$. If $c\ne0$, we may take $c=1$. Then $N\cong\mathfrak g/KZ$ and $D_Z$ becomes $T=\operatorname{ad}_X+\operatorname{ad}_m$ on $N$. On $W$ it is 2. For $v'\in V$ we have $(T-1)v'=[m,v']\in W$. So $(T-2)(T-1)=0$. If $c=0$, $\operatorname{ad}_m$ maps $N$ to $W$ and $W$ to 0, and $\operatorname{ad}_m^2X=-[m,v+2w]=-[v,v]=0$. So $\operatorname{ad}_m^2=0$.

**Conversely** let (C) hold, hence (Q).

**Step 0. Suppose that all $D_X$ are nilpotent.** Then $D_X^2=0$, because $D_X$ satisfies an equation of degree 2. So $[X,[X,Y]]=cX$ with $c\in K$ depending on $X,Y$. Suppose that $c\ne0$ and put $Z=[X,Y]$. Then $[X,Z]=cX\ne0$, so $X\notin KZ$, and $\operatorname{ad}_ZX=-cX$. So $D_Z$ has the eigenvalue $-c\ne0$ and is not nilpotent, a contradiction. Hence $[X,[X,Y]]=0$ for all $X,Y$. The trilinear map $t(X,Y,Z)=[X,[Y,Z]]$ is therefore alternating in $(X,Y)$ and in $(Y,Z)$, so it does not change under cyclic permutations. The Jacobi identity becomes $3t=0$. As $3\ne0$ in $K$, this is type 1.

**From now on fix $X$ such that $D_X$ is not nilpotent.** Let $\overline K$ be an algebraic closure of $K$. If the minimal polynomial of $D_X$ has degree 2, call it $f$. If it is $x-\alpha$, put $f=(x-\alpha)^2$. So $f=(x-\alpha)(x-\beta)\in K[x]$, where $\alpha,\beta\in\overline K$ are not both 0 and $\lbrace\alpha,\beta\rbrace$ is the set of eigenvalues of $D_X$. Since $f(\operatorname{ad}_X)\mathfrak g\subseteq KX$,

$$
\operatorname{ad}_X\,f(\operatorname{ad}_X)=0. \tag{1}
$$

We use the following several times. $\operatorname{ad}_X$ is a derivation. So if $u$ and $w$, with coefficients in $\overline K$, are annihilated by powers of $\operatorname{ad}_X-\gamma$ and $\operatorname{ad}_X-\gamma'$, then $[u,w]$ is annihilated by a power of $\operatorname{ad}_X-(\gamma+\gamma')$. By (1) this implies $[u,w]=0$ unless $\gamma+\gamma'\in\lbrace0,\alpha,\beta\rbrace$.

**Step 1. The case $\alpha,\beta\ne0$.** Now $D_X$ is invertible, so $\ker\operatorname{ad}_X=KX$. The polynomials $x$ and $f$ are coprime, and (1) gives $\mathfrak g=KX\oplus V$ with $V=\ker f(\operatorname{ad}_X)$. Put $D=\operatorname{ad}_X|_V$, an injective operator with $f(D)=0$. If $[V,V]=0$, this is type 2.

*(1a) $\alpha=\beta$.* If $\operatorname{char}K\ne2$, then $2\alpha\notin\lbrace0,\alpha\rbrace$ and $[V,V]=0$. If $\operatorname{char}K=2$, then $2\alpha=0$ and $[V,V]\subseteq KX$, say $[u,w]=b(u,w)X$ with $b$ alternating. The Jacobi identity for $u,w,y\in V$ reads $b(u,w)Dy+b(w,y)Du+b(y,u)Dw=0$. Suppose that $b(u,w)\ne0$. Then $u,w$ are independent. If $\dim V\ge3$, choose $y$ independent of them. Then $Du,Dw,Dy$ are independent, a contradiction. So $\dim V=2$, $\dim\mathfrak g=3$, and $[\mathfrak g,\mathfrak g]$ contains $X$ and $DV=V$. This is type 4. If $b=0$, it is type 2.

*(1b) $\alpha\ne\beta$ and $\alpha+\beta=0$.* Then $\operatorname{char}K\ne2$. Over $\overline K$ we have $V=V_\alpha\oplus V_{-\alpha}$ with eigenspaces. As $\operatorname{char}K\ne2,3$, neither $2\alpha$ nor $-2\alpha$ is in $\lbrace0,\alpha,-\alpha\rbrace$. So $[V_\alpha,V_\alpha]=[V_{-\alpha},V_{-\alpha}]=0$. For $u\in V_\alpha$, $w\in V_{-\alpha}$ we get $[u,w]=b(u,w)X$, and for $u,u'\in V_\alpha$

$$
0=[[u,u'],w]=[u,[u',w]]-[u',[u,w]]=-\alpha\,b(u',w)\,u+\alpha\,b(u,w)\,u'. \tag{2}
$$

If $b=0$, this is type 2. If $b(u,w)\ne0$ for some $u,w$, then (2) gives $V_\alpha=\overline Ku$, and by symmetry $V_{-\alpha}=\overline Kw$. So $\dim\mathfrak g=3$, and $[\mathfrak g,\mathfrak g]$ contains $X$, $u$ and $w$. This is type 4.

*(1c) $\alpha\ne\beta$ and $\alpha+\beta\ne0$.* Then $\alpha+\beta\notin\lbrace0,\alpha,\beta\rbrace$, so $[V_\alpha,V_\beta]=0$ over $\overline K$.

- Let $\operatorname{char}K\ne2$. If $[V_\alpha,V_\alpha]=[V_\beta,V_\beta]=0$, this is type 2. Otherwise we may assume $[V_\alpha,V_\alpha]\ne0$. Then $2\alpha\in\lbrace0,\alpha,\beta\rbrace$, so $\beta=2\alpha$. As $\operatorname{char}K\ne3$, $4\alpha\notin\lbrace0,\alpha,2\alpha\rbrace$ and $[V_\beta,V_\beta]=0$. The coefficient $\alpha+\beta=3\alpha$ of $f$ is in $K$. So $\alpha\in K$, and the eigenspaces are defined over $K$. With $X/\alpha$ in place of $X$ this is type 3 with $V_\alpha$ and $V_\beta$ in the roles of $V$ and $W$.
- Let $\operatorname{char}K=2$. Then $[V_\alpha,V_\alpha]\subseteq\overline KX$, say $[u,u']=b(u,u')X$. For $0\ne w\in V_\beta$ we get $0=[[u,u'],w]=b(u,u')\beta w$ from the Jacobi identity, because $u$ and $u'$ commute with $w$. So $b=0$. In the same way $[V_\beta,V_\beta]=0$, and this is type 2.

**Step 2. One of the eigenvalues is 0.** Then $f=x(x-\beta)$ with $0\ne\beta\in K$. Replace $X$ by $X/\beta$, so that $\beta=1$ and $D_X^2=D_X\ne0$. By (1)

$$
\mathfrak g=\mathfrak g_0\oplus\mathfrak g_1,\qquad\mathfrak g_0=\ker\operatorname{ad}_X^2,\qquad\mathfrak g_1=\ker(\operatorname{ad}_X-1)\ne0.
$$

For $v\in\mathfrak g_0$ we have $D_X\bar v=D_X^2\bar v=0$, so $[X,v]=cX$ with $c\in K$. For $w\in\mathfrak g_1$ this gives $(\operatorname{ad}_X-1)[v,w]=cw$ and $(\operatorname{ad}_X-1)^2[v,w]=0$. By (1) the kernel of $(\operatorname{ad}_X-1)^2$ is $\mathfrak g_1$, so $cw=0$. Hence $c=0$ and

$$
[X,\mathfrak g_0]=0,\quad[\mathfrak g_0,\mathfrak g_0]\subseteq\mathfrak g_0,\quad[\mathfrak g_0,\mathfrak g_1]\subseteq\mathfrak g_1,\quad\operatorname{ad}_X[w,w']=2[w,w']\quad(w,w'\in\mathfrak g_1).
$$

So $[\mathfrak g_1,\mathfrak g_1]=0$ if $\operatorname{char}K\ne2$, and $[\mathfrak g_1,\mathfrak g_1]\subseteq\mathfrak g_0$ if $\operatorname{char}K=2$. For $v\in\mathfrak g_0$ let $B_v$ be the operator $\operatorname{ad}_v$ on $\mathfrak g_1$. Then $B_X=1$ and $B_{[v,v']}=B_vB_{v'}-B_{v'}B_v$.

> **Claim.** Every $B_v$ is a scalar $\lambda(v)\in K$, and $\mathfrak g_0$ is abelian.

As $\operatorname{char}K\ne3$, either $K$ has at least four elements or $K=\mathbb F_2$.

*Proof of the claim if $K$ has at least four elements.* Let $v\in\mathfrak g_0$ with $v\notin KX$, let $0\ne s\in K$ and $Z=X+sv$. Then $[Z,X]=0$ and $X\notin KZ$, so $D_Z$ has the eigenvalue 0. The polynomial in (Q) for $Z$ is therefore $x(x-\gamma_s)$ with $\gamma_s\in K$. Both $\mathfrak g_1$ and $\mathfrak g_0/KZ$ embed in $\mathfrak g/KZ$. On $\mathfrak g_1$ we get, with $B=B_v$,

$$
(1+sB)(1+sB-\gamma_s)=0. \tag{3}
$$

So $B$ satisfies a quadratic equation over $K$ and has at most two eigenvalues in $K$. There are at least three nonzero $s$, so for one of them $-1/s$ is not an eigenvalue. The minimal polynomial of $B$ is not 0 at $-1/s$, hence $1+sB$ is invertible, and (3) gives $1+sB=\gamma_s$. So $B$ is a scalar $\mu$. By (3) $\gamma_s=1+s\mu$ for every $s\ne0$ with $1+s\mu\ne0$.

Let $w\in\mathfrak g_0$, $P=[v,w]$ and $R=[v,P]-\mu P$. On $\mathfrak g_0$ the operator $\operatorname{ad}_Z$ is $s\operatorname{ad}_v$. If $1+s\mu\ne0$, then (Q) for $Z$ says $s\operatorname{ad}_v(s\operatorname{ad}_v-1-s\mu)w\in KZ$, that is, $sR-P\in K(X+sv)$. At least two values $s_1\ne s_2$ are allowed. Modulo $\operatorname{span}(X,v)$ we have $s_1R\equiv P\equiv s_2R$, so $R\equiv P\equiv0$. Hence $P=cX+c'v$, $[v,P]=0$ and $R=-\mu P$. So $(1+s\mu)P\in K(X+sv)$ for $s=s_1,s_2$. As $X,v$ are independent, $P=0$. So $[v,\mathfrak g_0]=0$. For $v\in KX$ both assertions are clear.

*Proof of the claim if $K=\mathbb F_2$.* Signs do not matter now. Let $v\in\mathfrak g_0$ with $v\notin KX$, that is, $v\ne0,X$.

(i) *$B_v^2=B_v$.* The operator $D_v$ has the eigenvalue 0, on $\bar X$. So $B(B-\gamma)=0$ with $\gamma\in\lbrace0,1\rbrace$. If $\gamma=1$, this is the claim. If $\gamma=0$, then $B^2=0$ and $1+B$ is invertible, and (3) with $s=1$ gives $1+B=\gamma_1$. So $B$ is 0 or 1. For $v=0$ and $v=X$ the statement holds too, so it holds for all $v\in\mathfrak g_0$.

(ii) *$B_v$ is 0 or 1.* Otherwise, by (i), there are nonzero $p,q\in\mathfrak g_1$ with $[v,p]=0$ and $[v,q]=q$. Put $m=[p,q]\in\mathfrak g_0$ and $r=[q,m]\in\mathfrak g_1$. Then $[X,m]=0$ and $[v,m]=[[v,p],q]+[p,[v,q]]=m$. Let $Z=X+v+q$ and $y=p+v$. We compute $[Z,p]=p+m$, $[Z,v]=q$, $[Z,q]=0$ and $[Z,m]=m+r$. So $[Z,y]=p+m+q$ and $[Z,[Z,y]]=(p+m)+(m+r)=p+r$. By (C) there are $a,b,c\in\mathbb F_2$ with

$$
p+r=c(X+v+q)+a(p+v)+b(p+m+q).
$$

The component in $\mathfrak g_0$ is $cX+(a+c)v+bm=0$. If $m=0$, then $r=0$ and $a=c=0$, so $p=b(p+q)$. This is impossible because $p,q$ are independent. So $m\ne0$. As $\operatorname{ad}_v$ vanishes at $X,v$ and fixes $m$, the vectors $X,v,m$ are independent. So $a=b=c=0$ and $r=p$, that is, $[m,q]=p$. The same argument for $X+v$ in place of $v$, which annihilates $q$ and fixes $p$, gives $[m,p]=q$. So $B_m^2p=p$ and $B_mp=q\ne p$. This contradicts (i) for $m$.

(iii) *$\mathfrak g_0$ is abelian.* By (ii) $B_v=\lambda(v)\in\mathbb F_2$. As $X$ commutes with $\mathfrak g_0$ and $\lambda(X)=1$, it is enough to show $m=[v,w]=0$ for nonzero $v,w\in\ker\lambda$ with $v\ne w$. For $Z=X+v$ the operator $\operatorname{ad}_Z$ is 1 on $\mathfrak g_1$, and $D_Z$ has the eigenvalue 0 on $\bar X$. So its polynomial is $x(x-1)$, and on $w$ this gives $[v,m]+m=\varepsilon(X+v)$ with $\varepsilon\in\mathbb F_2$. Now apply $\lambda$. It vanishes on brackets, because $B_{[v,w]}=B_vB_w-B_wB_v=0$. So $\varepsilon=0$ and $[v,m]=m$. The same for the pair $(w,v)$ gives $[w,m]=m$, and for the pair $(v+w,w)$, whose bracket is also $m$, it gives $[v+w,m]=m$. But $[v+w,m]=m+m=0$. So $m=0$, and the claim is proved.

*End of Step 2.* Let $N_0=\ker\lambda\subseteq\mathfrak g_0$. Then $\mathfrak g_0=KX\oplus N_0$, and $N_0$ commutes with $\mathfrak g_0$ and with $\mathfrak g_1$. So $N_0$ is central.

If $\operatorname{char}K\ne2$, then $N_0\oplus\mathfrak g_1$ is an abelian ideal on which $\operatorname{ad}_X$ satisfies $x^2-x=0$. This is type 2.

If $\operatorname{char}K=2$, let $b(u,w)=\lambda([u,w])$ for $u,w\in\mathfrak g_1$. The Jacobi identity gives $b(u,w)y+b(w,y)u+b(y,u)w=0$, so as in (1a) $b=0$ or $\dim\mathfrak g_1=2$. If $b=0$, then $[\mathfrak g_1,\mathfrak g_1]\subseteq N_0$. Since $\operatorname{ad}_X$ is 1 on $V=\mathfrak g_1$ and $0=2$ on $W=N_0$, this is type 3. If $b\ne0$, there is a basis $u,w$ of $\mathfrak g_1$ such that $Z_0=[u,w]$ has $\lambda(Z_0)=1$. Suppose that there is $0\ne k\in N_0$, and let $A=u+k$. Since $k$ is central, $[A,w]=Z_0$ and $[A,Z_0]=[u,Z_0]=-u=k-A$. The vectors $A,w,Z_0,k$ are independent. So $D_A^2\bar w=\bar k$ is not in the span of $\bar w$ and $D_A\bar w=\bar Z_0$, against (C). So $N_0=0$ and $\dim\mathfrak g=3$, and $[\mathfrak g,\mathfrak g]$ contains $Z_0,u,w$. This is type 4. ∎

## 6. Proof of Theorem 2

**The criterion.** Let $S$ be symmetric and anisotropic. By Lemma 3(b) $\mathfrak g(S)$ is a Lie algebra. If $x,y$ are independent, $z=x\times y\ne0$ and $\det(x,y,[x,y])=z^TSz\ne0$ by Lemma 3(c). So $x,y,[x,y]$ is a basis and (C₃) holds. This is true over every field.

Conversely let (C₃) hold with $\dim\mathfrak g\ge2$ and $\operatorname{char}K\ne3$. If $X,Y$ are dependent, their span is a subalgebra. So (C) holds, and Theorem 1 applies. Moreover $\dim\mathfrak g\ge3$, and two independent elements never commute. This excludes types 1 to 3.

- Type 1: choose $X,Y$ with $T=[X,Y]\ne0$. Then $T$ is central and $X$ is not. So $X$ and $T$ are independent, and they commute.
- Type 2: $V$ is abelian and has dimension at least 2.
- Type 3: $V\oplus W$ has dimension at least 2. If $W=0$, it is abelian. If $W\ne0$, a nonzero element of $W$ commutes with all of $V\oplus W$.

So $\dim\mathfrak g=3$ and $\mathfrak g=[\mathfrak g,\mathfrak g]$. By Lemma 3 $\mathfrak g=\mathfrak g(S)$ with $S$ invertible, hence symmetric, and (C₃) says that $z^TSz\ne0$ for all $z\ne0$.

**Part 1.** Let $\operatorname{char}K\ne2$. By Theorem 1, type 4, $\mathfrak g\cong Q_0$ with $Q=(a,b)_K$. As $S$ is invertible, Lemma 3(e) shows that $S$ is anisotropic if and only if $n(x)\ne0$ for all nonzero $x\in Q_0$. This holds if $Q$ is a division algebra. If it is not, then $Q\cong M_2(K)$ contains the matrix unit $e=E_{12}\ne0$ with trace 0 and $n(e)=-e^2=0$. Over $\mathbb R$ the only quaternion division algebra is $\mathbb H$.

**Part 2.** The algebra $\mathfrak g_p$ is $\mathfrak g(S)$ with $S=\operatorname{diag}(p,1,1)$. The form $pz_1^2+z_2^2+z_3^2$ is positive definite. So $\mathfrak g_p$ satisfies (C₃), also after extension to $\mathbb R$, and there it is $\mathfrak{su}(2)$ by Part 1. In $\mathbb H$ the vectors $\frac i2,\frac j2,\frac k2$ satisfy the relations of $\mathfrak g_1$.

Let $p\equiv3\pmod4$ be a prime. Over the field $\mathbb Q_p$ of $p$-adic numbers the form $pz_1^2+z_2^2+z_3^2$ has no nontrivial zero. Indeed we may take $z$ with integral coordinates that are not all divisible by $p$. Then $p$ divides $z_2^2+z_3^2$, hence $z_2$ and $z_3$, because $-1$ is not a square modulo $p$. So $p^2$ divides $pz_1^2$ and $p$ divides $z_1$, a contradiction. Now let $q=1$ or let $q\ne p$ be another prime with $q\equiv3\pmod4$. The coefficients of $qz_1^2+z_2^2+z_3^2$ are units at the odd prime $p$. So this form has a nontrivial zero modulo $p$ by Chevalley's theorem, and by Hensel's lemma it has one in $\mathbb Q_p$. By the criterion $\mathfrak g_p\otimes\mathbb Q_p$ satisfies (C₃) and $\mathfrak g_q\otimes\mathbb Q_p$ does not. So $\mathfrak g_p\not\cong\mathfrak g_q$. Of any two different members of the family at least one belongs to a prime $p\equiv3\pmod4$, so all pairs are covered.

**Part 3.** If $\operatorname{char}K=2$ and $S$ is symmetric, then $z^TSz=S_{11}z_1^2+S_{22}z_2^2+S_{33}z_3^2$, because the off-diagonal terms occur twice. This has no nontrivial zero if and only if the three diagonal entries are independent over $K^2$. The degree $[K:K^2]$ is infinite or a power of 2. So three independent elements exist if and only if it exceeds 2. In $\mathbb F_2(s,t)$ the elements $1,s,t$ are independent over the squares. In a perfect field $K^2=K$.

**Part 4.** Suppose that an algebra of dimension at least 2 satisfies (C₃). Take independent $X,Y$. The subalgebra spanned by $X,Y,[X,Y]$ has dimension 3 and satisfies (C₃) too. By Lemma 3(a) and (c) its matrix $S$, which need not be symmetric here, has $z^TSz\ne0$ for all $z\ne0$. But over an algebraically closed field, and by Chevalley's theorem over a finite field, every quadratic form in three variables has a nontrivial zero. ∎

## 7. Proof of Theorem 3

$O$ is alternative, that is, the associator $(x,y,z)=(xy)z-x(yz)$ is alternating.

**The Jacobi identity.** In every algebra the sum of $[[x,y],z]$ over the cyclic permutations of $x,y,z$ is $\sum_\sigma\operatorname{sgn}(\sigma)(x_{\sigma1},x_{\sigma2},x_{\sigma3})$ over the six permutations of $(x_1,x_2,x_3)=(x,y,z)$. Expanding shows that both sides are the same signed sum of the twelve products. In an alternative algebra this is $6(x,y,z)$, which is 0 in characteristic 3. Commutators have trace 0. So $O_0$ is a Lie algebra. In characteristic other than 2 and 3 the Jacobi identity fails, because $O$ is not associative.

**Closure if $\operatorname{char}K\ne2$.** Let $x,y\in O_0$. Then $x^2=-n(x)$ with the norm $n$, and $xy+yx=-b(x,y)\in K$ with $b(x,x)=2n(x)$. By Artin's theorem $x,y$ generate an associative subalgebra. So $xyx=x(-b(x,y)-xy)=-b(x,y)x+n(x)y$ and

$$
[x,[x,y]]=x^2y-2xyx+yx^2=-4n(x)y+2b(x,y)x\in\operatorname{span}(x,y). \tag{4}
$$

So the span of $x,y,[x,y]$ is closed. In characteristic 3 this is (C).

**None of the four types.** The Cayley–Dickson construction gives a basis $1,e_1,\dots,e_7$ in which $e_ie_j=-e_je_i$ is a nonzero multiple of some $e_k$ for $i\ne j$, and each $e_k$ occurs. So $[e_i,e_j]=2e_ie_j$ and $[O_0,O_0]=O_0$. In types 1 to 3 $[\mathfrak g,\mathfrak g]\ne\mathfrak g$, and type 4 has dimension 3.

**Dimension three if $n$ has no nontrivial zero.** Let $x,y\in O_0$ be independent and $t=[x,y]$. As $x^2\in K$, $-b(x,t)=xt+tx=x^2y-yx^2=0$, and likewise $b(y,t)=0$. If $t\in\operatorname{span}(x,y)$, then $2n(t)=b(t,t)=0$, so $t=0$. Then $xy=yx=-\frac12b(x,y)$ and $-n(x)y=x(xy)=-\frac12b(x,y)x$, so $x,y$ are dependent, a contradiction.

**Existence.** Let $K=\mathbb F_3(r,s,t)$ and let $O$ be obtained by three doublings with the parameters $r,s,t$. In the basis above the norm is $\sum_{i=0}^7\pm m_iz_i^2$, where $m_i$ runs over the eight monomials $r^{\epsilon_1}s^{\epsilon_2}t^{\epsilon_3}$ with exponents 0 or 1. Suppose that it has a nontrivial zero. We may take the $z_i$ to be polynomials. In the lexicographic order the leading monomial of $m_iz_i^2$ has exponents congruent to those of $m_i$ modulo 2. So the leading monomials of the nonzero terms are different and cannot cancel, a contradiction. ∎

## 8. Proof of Theorem 4

**Part 1.** Let $T=\operatorname{ad}_X$. It is skew and $\langle TY,X\rangle=-\langle Y,[X,X]\rangle=0$. So $T$ maps $\mathfrak g$ into $U=X^\perp$, and $\mathfrak g=\mathbb RX\oplus U$.

*$T^2$ is a scalar on $U$.* Let $Y\in U$ and $T^2Y=aY+bTY+cX$. As $T^2Y,Y,TY\in U$, $c=0$. We have $\langle Y,TY\rangle=\langle T^2Y,TY\rangle=0$, so the inner product with $TY$ gives $bTY=0$. So every $Y\in U$ is an eigenvector of $T^2$, and $T^2$ is a scalar $-\mu^2$ on $U$ with $\mu^2\lvert Y\rvert^2=\lvert TY\rvert^2$. As $X$ is not central, we may take $\mu>0$.

*$[U,U]\subseteq\mathbb RX$.* Let $u,w\in U$, and let $A$ and $B$ be the components in $U$ of $[u,w]$ and $[Tu,Tw]$. $T$ is a derivation with $TX=0$, so

$$
-\mu^2A=T^2[u,w]=[T^2u,w]+2[Tu,Tw]+[u,T^2w]=-2\mu^2[u,w]+2[Tu,Tw].
$$

The component in $U$ is $\mu^2A=2B$. The same formula for $Tu,Tw$ reads $\mu^2B=2\mu^4A$. So $\mu^2A=4\mu^2A$ and $A=0$.

*$\dim U=2$.* By invariance $[u,w]=\beta(u,w)X$ with $\lvert X\rvert^2\beta(u,w)=\langle[u,w],X\rangle=\langle w,Tu\rangle$. Let $0\ne u\in U$ and let $w\in U$ be orthogonal to $u$ and $Tu$. Then $\beta(u,w)=0$, and $\beta(Tu,w)=0$ because $T^2u$ is a multiple of $u$. So the Jacobi identity for $u,Tu,w$ becomes $\beta(u,Tu)Tw=0$. As $\lvert X\rvert^2\beta(u,Tu)=\lvert Tu\rvert^2>0$, $Tw=0$ and $w=-\mu^{-2}T^2w=0$. So $U=\operatorname{span}(u,Tu)$.

Scale $X$ and $u$ to length 1 and put $v=Tu/\mu$, a unit vector orthogonal to $u$. Then $[X,u]=\mu v$, $[X,v]=-\mu u$ and $[u,v]=\langle v,Tu\rangle X=\mu X$. This is $\mathfrak{su}(2)$.

*Condition (C).* Abelian algebras satisfy (C). So does $\mathfrak{su}(2)\cong(\mathbb R^3,\times)$, which has dimension 3. If $\mathfrak g$ satisfies (C) and is not abelian, any non-central $X$ satisfies the assumption.

**Part 2.** Let $X,Y$ be orthonormal and $T=\operatorname{ad}_X$. The vector $T^2Y$ is orthogonal to $X$ and to $TY$, the vector $TY$ is orthogonal to $X$ and $Y$, and $\langle T^2Y,Y\rangle=-\lvert TY\rvert^2$. So the nearest point of the span is $-\lvert TY\rvert^2Y$, and $\delta^2=\lvert T^2Y\rvert^2-\lvert TY\rvert^4$. Let $\Lambda=-T^2$ on $X^\perp$. It is symmetric with eigenvalues in $[\Lambda_{\min},\Lambda_{\max}]$ and $\Lambda_{\min}\ge0$. Write $Y$ as a sum of eigenvectors for eigenvalues $\Lambda_i$ with squared lengths $p_i$, $\sum p_i=1$. With $\bar\Lambda=\sum p_i\Lambda_i$,

$$
\delta^2=\sum p_i\Lambda_i^2-\bar\Lambda^2=(\Lambda_{\max}-\bar\Lambda)(\bar\Lambda-\Lambda_{\min})-\sum p_i(\Lambda_{\max}-\Lambda_i)(\Lambda_i-\Lambda_{\min})\le\left(\frac{\Lambda_{\max}-\Lambda_{\min}}2\right)^2.
$$

Equality holds for $Y=\frac1{\sqrt2}(y_1+y_2)$ with orthogonal unit eigenvectors for $\Lambda_{\max}$ and $\Lambda_{\min}$. If $\Lambda_{\max}=\Lambda_{\min}$, both sides are 0.

**Part 3.** For $\mathfrak{su}(2)$ Part 1 gives $\delta=0$. Let $\mathfrak g$ be nonabelian. As $\Lambda_{\min}\ge0$ and $\Lambda_{\max}\le L^2$, Part 2 gives $\delta\le\frac12L^2$. If $\mathfrak g\not\cong\mathfrak{su}(2)$, we have to find $X$ with $\Lambda_{\max}=L^2$ and $\Lambda_{\min}=0$.

Choose a unit vector $X$ with $\lVert\operatorname{ad}_X\rVert=L$. It exists by compactness, and $L>0$. Put $T=\operatorname{ad}_X$ and let $u$ be a unit eigenvector of $-T^2$ for its largest eigenvalue $L^2$. It is orthogonal to $X\in\ker T$. So $\Lambda_{\max}=L^2$. Let $v=Tu/L$, a unit vector orthogonal to $X$ and $u$. Then $[X,u]=Lv$ and $[X,v]=-Lu$. Moreover $\langle[u,v],X\rangle=\langle v,[X,u]\rangle=L$, while $\lvert[u,v]\rvert\le\lVert\operatorname{ad}_u\rVert\le L$. By the case of equality in the Cauchy–Schwarz inequality $[u,v]=LX$. So $\mathfrak a=\operatorname{span}(X,u,v)$ is a subalgebra, and $e_1=X/L$, $e_2=u/L$, $e_3=v/L$ satisfy $[e_1,e_2]=e_3$, $[e_2,e_3]=e_1$, $[e_3,e_1]=e_2$.

If some unit vector in $X^\perp$ commutes with $X$, then $\Lambda_{\min}=0$ and we are done. So it remains to prove the following.

> **Claim.** If the centraliser of this $X$ is $\mathbb RX$, then $\mathfrak g=\mathfrak a\cong\mathfrak{su}(2)$.

We use the representations of $\mathfrak{su}(2)$ of finite dimension. The complexification of a real module is a sum of irreducible summands. On a summand of spin $j\in\lbrace0,\frac12,1,\dots\rbrace$ the element $e_1$ has the simple eigenvalues $-ij,-i(j-1),\dots,ij$. So a summand contains a nonzero vector annihilated by $e_1$ if and only if $j$ is an integer. If one summand of the complexification does, so does the real module, because the kernel of the complexified operator is the complexified kernel.

By invariance $\mathfrak a^\perp$ is a module over $\mathfrak a$. There $\lVert\operatorname{ad}_{e_1}\rVert\le1$, so only the spins $0,\frac12,1$ occur. Spins 0 and 1 would give a nonzero element of $\mathfrak a^\perp$ that commutes with $X$. So all spins are $\frac12$, and $T^2=-\frac{L^2}4$ on $\mathfrak a^\perp$. Suppose that $\mathfrak a^\perp\ne0$. Take a unit vector $p\in\mathfrak a^\perp$ and $q=\frac2LTp\in\mathfrak a^\perp$, a unit vector orthogonal to $p$. Then $Tp=\frac L2q$, $Tq=-\frac L2p$ and $T[p,q]=\frac L2([q,q]-[p,p])=0$. So $[p,q]\in\mathbb RX$, and $\langle[p,q],X\rangle=\langle q,Tp\rangle=\frac L2$ gives $[p,q]=\frac L2X$. So $e_1'=\frac2LX$, $e_2'=\frac2Lp$, $e_3'=\frac2Lq$ satisfy the same relations as $e_1,e_2,e_3$ and span a subalgebra $\mathfrak a'$. The vectors $u,v$ lie in the module $\mathfrak a'^\perp$, and $[e_1',u]=2v$, $[e_1',v]=-2u$. So $e_1'$ has the eigenvalue $2i$ there, and a summand of integral spin at least 2 occurs. It contains a nonzero vector annihilated by $e_1'$, that is, an element of $X^\perp$ that commutes with $X$. This contradicts the assumption.

**Part 4.** For $\mathfrak{su}(2)$ the quotient is 0. Let $T=\operatorname{ad}_X$. If $TY\ne0$, then $T^2Y\ne0$ because $\langle T^2Y,Y\rangle=-\lvert TY\rvert^2$. By Part 2 the square of the quotient is $1-\lvert TY\rvert^4/\lvert T^2Y\rvert^2<1$. If $\mathfrak g\not\cong\mathfrak{su}(2)$, take $X,u$ as in Part 3 and a unit vector $z\in X^\perp$ with $[X,z]=0$. For $Y=\sqrt\varepsilon\thinspace u+\sqrt{1-\varepsilon}\thinspace z$ the square is $1-\frac{\varepsilon^2L^4}{\varepsilon L^4}=1-\varepsilon$. ∎

**Example.** In $\mathfrak{su}(2)\oplus\mathbb R$ let $[e_1,e_2]=e_3$ and cyclic, and let $z$ be a central unit vector. Then $L=1$. For $X=e_1$ and $Y=\frac{e_2+z}{\sqrt2}$ the span contains $e_1$, $e_2+z$ and $e_3$. The vector $[X,[X,Y]]=-\frac{e_2}{\sqrt2}$ has distance $\frac12$ from it.

## 9. Proof of Theorem 5

The orthogonal complement of an ideal is an ideal, and by invariance $[\mathfrak g,\mathfrak g]^\perp=\mathfrak z$. So $\mathfrak g=\mathfrak z\oplus\mathfrak s$ and $[\mathfrak s,\mathfrak s]=[\mathfrak g,\mathfrak g]=\mathfrak s$. An abelian ideal of $\mathfrak s$ commutes with itself and with its complement. So it is central in $\mathfrak g$, hence 0. So $\mathfrak s$ is semisimple, and $\mathfrak s\ne0$.

**Almost every pair in $\mathfrak s$ generates $\mathfrak s$.** Let $\mathfrak t$ be a Cartan subalgebra of the complexification $\mathfrak s_{\mathbb C}$ with the set $\Phi$ of roots and root vectors $e_\alpha$. Choose $h\in\mathfrak t$ such that the numbers $\alpha(h)$, $\alpha\in\Phi$, are nonzero and pairwise different, and put $e=\sum_\alpha e_\alpha$. The vectors $\operatorname{ad}_h^ke=\sum_\alpha\alpha(h)^ke_\alpha$, $1\le k\le\lvert\Phi\rvert$, have an invertible Vandermonde matrix. So $h$ and $e$ generate all $e_\alpha$, and these generate $\mathfrak s_{\mathbb C}$. So there are $\dim\mathfrak s$ iterated brackets in two letters whose determinant in a real basis of $\mathfrak s$ is not zero at $(h,e)$. This determinant is a polynomial with real coefficients. It is not the zero polynomial, so its zero set in $\mathfrak s^2$ has measure zero.

**In $\mathfrak g$.** Let $X=X_z+X_s$ and $Y=Y_z+Y_s$ with components in $\mathfrak z$ and $\mathfrak s$, and let $\mathfrak h$ be the subalgebra generated by $X,Y$. It is contained in $\mathfrak s\oplus\operatorname{span}(X_z,Y_z)$, so $\dim\mathfrak h\le\dim\mathfrak s+\min(2,\dim\mathfrak z)$. If $X_s,Y_s$ generate $\mathfrak s$, then the projection of $\mathfrak h$ to $\mathfrak s$ is onto. So $[\mathfrak h,\mathfrak h]=[\mathfrak s,\mathfrak s]=\mathfrak s$ and $\mathfrak h=\mathfrak s\oplus\operatorname{span}(X_z,Y_z)$. For almost every pair the last space has dimension $\min(2,\dim\mathfrak z)$.

**The list.** Let $r$ be the largest dimension of an abelian subalgebra of $\mathfrak s$, that is, the rank of $\mathfrak s_{\mathbb C}$. If $r=1$, the centraliser of every nonzero $X\in\mathfrak s$ is $\mathbb RX$, and the claim in Section 8 gives $\mathfrak s\cong\mathfrak{su}(2)$. If $r\ge2$, there are $2m$ roots with $m\ge r$, because the roots span the dual of $\mathfrak t$. So $\dim\mathfrak s=r+2m\ge3r\ge6$. Hence $\dim\mathfrak s\le5$ holds only for $\mathfrak{su}(2)$, and the bounds 3, 4, 5 for $\dim\mathfrak s+\min(2,\dim\mathfrak z)$ give the three cases. ∎

## 10. Proof of Theorem 6

**The group.** Fix $o\in M$. The identities for the transfer show that $xy=[x,o,y]$ is a group with unit $o$ and inverse $x^{-1}=[o,x,o]$, and that $[x,y,z]=xy^{-1}z$. The reading is invariant under left and right translations. From $\kappa(x,x)=1$ we get $\lvert\varphi(x)\rvert=1$. The distance $d(x,y)=\lvert\varphi(x)-\varphi(y)\rvert$ is a metric, because $\kappa(x,y)=1$ only for $x=y$. By reading completeness $\varphi(M)$ is complete, hence a closed subset of the unit sphere of $\mathbb R^r$. So $M$ is compact. Invariance gives $d(xy,x'y')\le d(x,x')+d(y,y')$ and $d(x^{-1},y^{-1})=d(x,y)$, so $M$ is a topological group. If $M$ were the union of two disjoint nonempty closed sets, these compact sets would have a positive distance, and no chain with small steps could lead from one to the other. So $M$ is connected.

Let $E=\operatorname{span}\varphi(M)$. The rule $\rho(g)\varphi(x)=\varphi(gx)$ preserves the inner products of vectors that span $E$, so it defines an orthogonal map of $E$. The homomorphism $\rho:M\to O(E)$ is continuous. It is injective, because $\varphi(g)=\varphi(o)$ implies $\kappa(g,o)=1$. So $M$ is isomorphic to a compact subgroup of $O(E)$ and is a Lie group.

For another base point $o'$ the map $x\mapsto[x,o,o']$ is an isomorphism of the two groups. The normalized Haar measure is the only probability measure that is invariant under translations. Averaging gives an invariant inner product on the Lie algebra $\mathfrak g$ of $M$, so $\mathfrak g=\mathfrak z\oplus\mathfrak s$ as in Section 9. As $M$ is connected, it is noncommutative if and only if $\mathfrak s\ne0$.

**Two elements of the group.** *For almost every $(x,y)\in M^2$ the subgroup generated by $x,y$ is dense in $M$.*

Call a set null if it has measure zero. A smooth map between manifolds of the same dimension maps null sets to null sets. We use standard facts on maximal tori.

Let $\mathcal T$ be a maximal torus. An element $t\in\mathcal T$ generates a dense subgroup of $\mathcal T$ unless $\chi(t)=1$ for some nontrivial character $\chi$. So the exceptional elements form a countable union of proper closed subgroups, which is null in $\mathcal T$. The map $M/\mathcal T\times\mathcal T\to M$, $(g\mathcal T,t)\mapsto gtg^{-1}$, is smooth and surjective, and both sides have the same dimension. So there is a null set $N\subset M$ such that each $x\notin N$ generates a dense subgroup of a maximal torus $\mathcal T_x$.

Let $\mathcal U\subseteq\mathfrak g^2$ be the set of pairs that generate a subalgebra containing $\mathfrak s$. By Section 9 its complement is null. For $\mathfrak s=0$ the complement is empty. The map $\exp\times\exp:\mathfrak g^2\to M^2$ is smooth and surjective. Now let $(x,y)$ be outside the null set

$$
(N\times M)\cup(M\times N)\cup(\exp\times\exp)(\mathfrak g^2\setminus\mathcal U)
$$

and choose $X,Y$ with $x=\exp X$ and $y=\exp Y$. Then $(X,Y)\in\mathcal U$. From $\operatorname{Ad}(x)X=X$ we get $\operatorname{Ad}(t)X=X$ for all $t\in\mathcal T_x$. So $X$ commutes with the Lie algebra of $\mathcal T_x$. This Lie algebra is maximal abelian, so it contains $X$. In the same way $Y$ is in the Lie algebra of $\mathcal T_y$. Let $H$ be the closure of the subgroup generated by $x,y$. It contains $\mathcal T_x$ and $\mathcal T_y$. So its Lie algebra contains $X$ and $Y$, hence $\mathfrak s$. It also contains $\mathfrak z$, which lies in every maximal abelian subalgebra. So it is $\mathfrak g$, and $H=M$ because $M$ is connected.

**(a)** For a subset $S$ that contains $y$, $S$ is a substructure if and only if $Sy^{-1}$ is a subgroup. So the substructure generated by $x,y,z$ is $Hy$, where $H$ is the subgroup generated by $xy^{-1}$ and $zy^{-1}$. The map $(x,y,z)\mapsto(xy^{-1},zy^{-1})$ carries the measure of $M^3$ to that of $M^2$. So the first claim follows from the statement on two elements. Two points $x,y$ generate $Hy$ with $H$ generated by $xy^{-1}$ alone. The closure of $H$ is commutative. So it is not $M$ if $M$ is noncommutative.

**(b)** For a realization $\varphi$ of $\kappa$ in any finite-dimensional space, $\operatorname{rk}\kappa=\dim\operatorname{span}\varphi(M)$. Indeed the span realizes $\kappa$, and a basis chosen from $\varphi(M)$ has a Gram matrix of this rank, which cannot exceed the dimension of another realization. If $S$ is dense in $M$, then $\varphi(S)$ is dense in $\varphi(M)$ and spans the same space, because subspaces of finite dimension are closed. If $[x,y,z]=[z,y,x]$ holds on a dense $S$, it holds on $M$ by continuity.

**(c)** Let $M$ be noncommutative, so that $\mathfrak g$ is not abelian.

- 1 ⇒ 2 because $\dim\mathfrak g=3$. 2 ⇒ 3 because a non-central $X$ exists.
- 3 ⇒ 1: Theorem 4, Part 1 gives $\mathfrak g\cong\mathfrak{su}(2)$. The connected Lie groups with this algebra are the quotients of $SU(2)$ by the subgroups of its centre $\lbrace\pm1\rbrace$.
- 1 ⇒ 4 because $\delta=0$ and $L>0$. 4 ⇒ 1 by Theorem 4, Part 3 and the previous argument.
- 1 ⇒ 5 because $\dim M=3$. 5 ⇒ 6 is clear.
- 6 ⇒ 1: by (a) there is a triple that generates a dense substructure and lies in a closed substructure $F$ with $\dim F\le3$. So $F=M$ and $\dim\mathfrak z+\dim\mathfrak s\le3$ with $\mathfrak s\ne0$ semisimple. By the last step of Section 9 $\mathfrak s\cong\mathfrak{su}(2)$, so $\mathfrak z=0$ and $\mathfrak g\cong\mathfrak{su}(2)$.

In the two examples $\kappa$ is the inner product of the features $\frac1{\sqrt2}(1,x)\in\mathbb R^5$ and $\frac12(1,x)\in\mathbb R\oplus\mathbb R^{3\times3}$. It is invariant under translations and equal to 1 only for $x=y$. Both groups are compact and connected, so the structures are reading complete and chain connected.

**(d)** A compact connected commutative Lie group is a torus, and its Lie algebra is abelian. By (a), item 5 implies $\dim M\le3$ as in 6 ⇒ 1. The converse is clear. ∎

## 11. Remarks and scope

**What this means for Section 39.1.** Assume Laws (I) and (II), noncommutativity, finite feature rank, chain connectedness and reading completeness. Then "any three points lie in a closed substructure of dimension at most 3" selects the groups $SU(2)$ and $SO(3)$, without Lie algebras or tangent vectors in its wording. It does not replace the least feature rank completely. It leaves the choice between the two groups open, and it says nothing about the reading. The last part of Theorem 9 in the note on the [handed second-order law](handed-second-order-law-and-bracket-closure.md) shows how a condition on zero partners separates the two groups.

**Tangent vectors and points.** For noncommutative structures the two forms of the closure agree. For a torus of dimension 4 the tangent form holds and the form with three points fails.

**What this means for the rational sphere.** Over $\mathbb R$ the three-dimensional closure determines the algebra. Over $\mathbb Q$ it does not, even if the form $z^TSz$ is also required to be positive definite. All $\mathfrak g_p$ satisfy both. That the rational points of $S^3$ belong to $p=1$ is an additional fact.

**An isolated value.** The defect of Theorem 4 cannot be made small by a clever choice of the compact group or of the inner product. Relative to $L^2$ its maximum is 0 or $\frac12$.

**Not covered.** A list of the algebras with (C) or (C₃) in characteristic 3. Parts 2 to 4 of Theorem 4 and Theorem 5 in infinite dimension.

## 12. Literature and what is new

**Machine-checked parts.** Theorems 1 to 6 are written proofs. They are not machine-checked. Two ingredients are checked by the Lean kernel in the trureturing repository.

- The algebraic first step in Section 10. For a base point $o$ the transfer is $xy^{-1}z$ in the group with the product $[x,o,y]$ ([`tri_eq_mul_inv_mul`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonGroup.lean#L83)), the change of the base point is a bijection ([`baseChange_bijective`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonGroup.lean#L89)), and the structure is noncommutative if and only if the group is ([`noncommutative_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonGroup.lean#L100)).
- The dimension in the claim of Section 8. If a real Lie algebra of finite dimension with an invariant positive definite inner product has a nonzero element whose centraliser is a line, its dimension is 1 or 3 ([`finrank_eq_one_or_three`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Algebra/RankOneInvariantMetric.lean#L444)). Section 8 does not use this and gives its own argument.

**Results of the earlier note.** For $K=\mathbb R$ Theorem 1 without the statement on measure, and the statement on $\mathbb R$ in Theorem 2, are Theorems 7 and 6 of the note on the [handed second-order law](handed-second-order-law-and-bracket-closure.md). Its proof of the list uses the theorems of Lie, Engel and Levi and is restricted to $\mathbb R$. Theorem 4, Part 1 is Part 1 of its Theorem 8. The equivalence of items 1 and 2 in Theorem 6(c) and the two examples are in its Theorem 9. They are proved again here so that this note can be read alone.

**Known results.**

- *Three-dimensional algebras.* That the algebras of dimension 3 with $[\mathfrak g,\mathfrak g]=\mathfrak g$ correspond to symmetric matrices, and in characteristic other than 2 to quaternion algebras, is classical. See N. Jacobson, *Lie Algebras*, Interscience 1962, Section I.4, and P. Malcolmson, *Enveloping algebras of simple three-dimensional Lie algebras*, J. Algebra 146 (1992), 210–218, [doi:10.1016/0021-8693(92)90064-S](https://doi.org/10.1016/0021-8693%2892%2990064-S). For quaternion algebras over $\mathbb Q$ and $\mathbb Q_p$ see M.-F. Vignéras, *Arithmétique des algèbres de quaternions*, Lecture Notes in Mathematics 800, Springer 1980, [doi:10.1007/BFb0091027](https://doi.org/10.1007/BFb0091027).
- *Theorem 2 in dimension 3.* There (C₃) says that the algebra has no subalgebra of dimension 2. A. Cedilnik and M. Jerman, *Classification of three-dimensional zeropotent algebras*, Int. Electron. J. Algebra 27 (2020), 127–146, [doi:10.24330/ieja.662996](https://doi.org/10.24330/ieja.662996), determine the three-dimensional Lie algebras without two-dimensional subalgebras over arbitrary fields. Their family has $[e_1,e_2]=e_3$, $[e_3,e_1]=\lambda e_2$, $[e_2,e_3]=\mu e_1$ with an anisotropic form $\mu x^2+\lambda y^2+z^2$. They also note, with the argument of Part 4, that such algebras do not exist over algebraically closed and over finite fields. So the three-dimensional case of Theorem 2, characteristic 2 included, is theirs. The use of the matrix $S$ for three-dimensional algebras with $x^2=0$ is systematic in Y. Kobayashi, K. Shirayanagi, S.-E. Takahasi and M. Tsukada, *Classification of three-dimensional zeropotent algebras over an algebraically closed field*, Comm. Algebra 45 (2017), 5037–5052, [doi:10.1080/00927872.2017.1313426](https://doi.org/10.1080/00927872.2017.1313426).
- *(C₃) in finite dimension.* K. Bowman, D. A. Towers and V. R. Varea, *Two generator subalgebras of Lie algebras*, Linear Multilinear Algebra 55 (2007), 429–438, [doi:10.1080/03081080500472996](https://doi.org/10.1080/03081080500472996), [arXiv:0704.2723](https://arxiv.org/abs/0704.2723), quote as Theorem 0(2) a result of Varea that implies, for finite dimension and characteristic other than 2 and 3, that an algebra with (C₃) is simple of dimension 3.
- *(C₃) in dimension greater than 3.* D. A. Towers, *On semi-modular subalgebras of Lie algebras over fields of arbitrary characteristic*, Asian-Eur. J. Math. 1 (2008), 283–294, [doi:10.1142/S1793557108000254](https://doi.org/10.1142/S1793557108000254), [arXiv:0804.1468](https://arxiv.org/abs/0804.1468), quotes as Proposition 2.2 a result of A. A. Lashi, *On Lie algebras with modular lattices of subalgebras*, J. Algebra 99 (1986), 80–88, [doi:10.1016/0021-8693(86)90055-4](https://doi.org/10.1016/0021-8693%2886%2990055-4). It concerns algebras of dimension greater than 3 over an arbitrary field in which every two independent elements generate a three-dimensional non-split simple algebra, and it finds two maximal subalgebras with intersection 0. Such algebras satisfy (C₃). By Theorem 2 they exist only in characteristic 3.
- *Characteristic 3.* The content of Theorem 3 is known in essence. That $O_0$ is a simple Lie algebra in characteristic 3, and that these algebras are exactly the forms of $\mathfrak{psl}_3$, is recalled in Section 3 of A. Castillo-Ramirez and A. Elduque, *Some special features of Cayley algebras, and $G_2$, in low characteristics*, J. Pure Appl. Algebra 220 (2016), 1188–1205, [doi:10.1016/j.jpaa.2015.08.015](https://doi.org/10.1016/j.jpaa.2015.08.015), [arXiv:1503.05529](https://arxiv.org/abs/1503.05529). That any two elements of $\mathfrak{psl}_3$ generate at most three dimensions in characteristic 3 is Proposition 6.2 in O. Cantor, U. Jezernik and A. Zozaya, *Two-generation of traceless matrices over finite fields*, [arXiv:2404.11240](https://arxiv.org/abs/2404.11240). A seven-dimensional algebra of A. G. Gein in characteristic 3 in which every two independent elements generate a simple algebra of dimension 3 is described after Proposition 2.2 in the paper of Towers on semi-modular subalgebras cited above. For alternative algebras see R. D. Schafer, *An Introduction to Nonassociative Algebras*, Academic Press 1966.
- *A part of type 2.* The algebras in which $[X,Y]$ always lies in the span of $X,Y$ are the case $D=0$ or $D=1$ of type 2. They are the special example in J. Milnor, *Curvatures of left invariant metrics on Lie groups*, Adv. Math. 21 (1976), 293–329, [doi:10.1016/S0001-8708(76)80002-3](https://doi.org/10.1016/S0001-8708%2876%2980002-3).
- *The variance bound.* The bound by the square of half the range in Section 8, Part 2, is known as Popoviciu's inequality. The sharper intermediate bound is in R. Bhatia and C. Davis, *A better bound on the variance*, Amer. Math. Monthly 107 (2000), 353–357, [doi:10.1080/00029890.2000.12005203](https://doi.org/10.1080/00029890.2000.12005203). In finite dimension Theorem 4, Part 1 is close to the textbook fact that a compact nonabelian Lie algebra of rank one is $\mathfrak{su}(2)$.
- *Two generators.* That a real or complex semisimple Lie algebra is generated by two elements is due to M. Kuranishi, *On everywhere dense imbedding of free groups in Lie groups*, Nagoya Math. J. 2 (1951), 63–71, [doi:10.1017/S0027763000010059](https://doi.org/10.1017/S0027763000010059). That almost every pair in a compact connected metrizable group generates a dense subgroup is due to J. Schreier and S. Ulam, *Sur le nombre des générateurs d'un groupe topologique compact et connexe*, Fund. Math. 24 (1935), 302–304, [doi:10.4064/fm-24-1-302-304](https://doi.org/10.4064/fm-24-1-302-304). Theorem 6(a) is this theorem in the language of comparison structures. For maximal tori see T. Bröcker and T. tom Dieck, *Representations of Compact Lie Groups*, Springer 1985, [doi:10.1007/978-3-662-12918-0](https://doi.org/10.1007/978-3-662-12918-0), Chapter IV.

Jacobson, Malcolmson, Vignéras, Schafer, Kuranishi, Schreier–Ulam and Bröcker–tom Dieck are cited as standard sources. Varea, Lashi and Gein are cited as reported in the papers named above.

**What the note adds.** The following were not found in these sources.

- The list of Theorem 1 over fields other than $\mathbb R$, characteristic 2 included, with a proof that uses no structure theorem and holds in every dimension.
- The reduction of (C₃) to dimension 3 over these fields when the dimension may be infinite or the characteristic is 2.
- The use of the octonions in characteristic 3 to show that the list needs its assumption.
- The alternative "0 or $\frac12L^2$" and the angle in Theorem 4.
- The formula and the three cases of Theorem 5.
- The equivalence of the closure for tangent vectors with the condition on three points in Theorem 6(c).

The search was short, and no claim of priority is made.

## 13. Finite checks

The program [bracket-closure-over-fields-and-generic-triples.py](bracket-closure-over-fields-and-generic-triples.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/bracket-closure-over-fields-and-generic-triples.py
```

It prints one line per check and ends with `104 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 5 seconds of processor time.

All arithmetic is exact: integers, fractions, finite fields and polynomials with integer coefficients. Random samples come from a generator with a fixed seed.

| Statement | Range checked |
| --- | --- |
| Theorem 1 over $\mathbb F_2$, dimension 4 | all $2^{24}$ alternating bracket tables. 34336 of them are Lie algebras, in 23 isomorphism classes. (C) holds for 1696 tables in 7 classes, and these are exactly the algebras of type 1 (2 classes), type 2 (4 classes) and type 3 (1 class) |
| Theorem 1 over $\mathbb F_2$, dimension 5 | all 72512 extensions of one representative of each of the 23 classes by one derivation. Up to isomorphism these are all algebras of dimension 5 with $[\mathfrak g,\mathfrak g]\ne\mathfrak g$. (C) holds for 1624, and all of these are of types 1 to 3 |
| Theorem 1 over $\mathbb F_4$, $\mathbb F_5$, $\mathbb F_7$ | all 4096, 15625 and 117649 extensions of the Heisenberg algebra by a derivation. (Q) is tested for each of the 85, 156 and 400 lines $KX$. It holds exactly for the 64, 125 and 343 derivations that are scalar modulo the centre |
| Theorem 1 over $\mathbb Q$ | 36 algebras of dimension 4 to 8. For 13 members of the list the wedge product of Lemma 2 is computed as a polynomial and is zero. For the other 23 it is not zero, and an integer pair that does not close is found |
| Lemma 3, (b), (c) and (e) | polynomial identities with symbolic $S$, $x$, $y$, $a$, $b$ |
| Theorem 2, Part 2 | $p=1,3,7,11,19$: all independent pairs with coordinates in $\lbrace-2,\dots,2\rbrace$. The statements on zeros modulo $p$ for the 13 primes below 100 |
| Theorem 2, Part 3 | $\operatorname{diag}(1,s,t)$: 4095 triples of polynomials over $\mathbb F_2$. Over $\mathbb F_2(t)$, where $[K:K^2]=2$, an explicit zero for all 3375 diagonal forms with nonzero polynomials of degree at most 3 |
| Theorem 2, Part 4 | all matrices $S$ over $\mathbb F_2$ and $\mathbb F_3$, all symmetric $S$ over $\mathbb F_4$ and $\mathbb F_5$ |
| Theorem 3 | octonions with symbolic parameters. The Jacobi sum is 6 times the associator on all 343 basis triples. Over $\mathbb Z$ it is not zero for 168 of them, modulo 3 it is always zero. Formula (4) as a polynomial identity. The products of basis elements and the exponents of the norm form |
| Theorem 4 | $\mathfrak{su}(2)$, $\mathfrak{su}(2)\oplus\mathbb R$, $\mathfrak{su}(2)\oplus\mathbb R^3$, $\mathfrak{su}(2)\oplus\mathfrak{su}(2)$ with two scales, $\mathfrak{su}(3)$, $\mathfrak{so}(5)$, $\mathfrak{so}(6)\oplus\mathbb R$. The extremal pair has defect $\frac12L^2$ and the quotient is $\sqrt{1-\varepsilon}$. At most 60 random pairs for each algebra satisfy the variance formula and the bounds. No tested non-central $X$ satisfies the assumption of Part 1, except in $\mathfrak{su}(2)$ |
| Theorem 5 | eleven algebras. The best of three random integer pairs generates the stated dimension modulo the prime 1000003 |
| Theorem 6(a) and (b) | $SU(2)$, $SO(3)$, $SU(2)\times S^1$, $SU(2)\times SU(2)$ and a torus of dimension 3 with rational points. The readings on 14 points generated by three random points have the full rank 5, 10, 7, 9, 7. For two points the ranks are 3, 3, 5, 5, 7 |

A pair that does not close proves that (C) fails, and a wedge product that vanishes as a polynomial proves (C). The other rows on random pairs only illustrate the proofs.

The checks do not cover the following. Algebras of dimension 5 over $\mathbb F_2$ with $[\mathfrak g,\mathfrak g]=\mathfrak g$ are not searched, and neither are general algebras over other fields, in higher or in infinite dimension. That the list of Theorem 1 is complete there rests on Section 5. The number $L$ is taken from the known structure of the algebras, and the program only confirms that a unit vector attains it and that no sampled pair exceeds it. The program does not test that a substructure is dense or that the exceptional triples have measure zero. These statements rest on Section 10.
