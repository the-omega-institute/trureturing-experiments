# Ternary comparison structures: which feature ranks occur, and which structures contain a round sphere

A set can carry a "compare and transfer" operation $[x,y,z]$ (apply to $z$ the step that leads from $y$ to $x$) together with a similarity reading $\kappa(x,y)\in[0,1]$. The unit quaternions with $xy^{-1}z$ and $\frac{1+\langle x,y\rangle}2$ are the standard example. The feature rank is the number of real coordinates needed to write $\kappa$ as an inner product. This note determines all finite ranks of connected structures: the commutative ones have exactly the odd ranks, the noncommutative ones exactly the ranks 5, 7 and all $n\ge9$. It lists all complete noncommutative ones up to rank 10. It then proves a rigidity theorem without any connectedness or continuity: if a structure of rank at most 8 contains a set of points whose readings are those of a round 2-sphere, then the whole structure is the unit-quaternion model.

## 1. The question

Chapter 39 of *Geometric Intuition for Quantum Computing* starts from one axiom on such structures. [Section 39.1](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s24-axiom-omega-origin-free-ternary-comparison-closure.md) asks for the smallest feature rank among the noncommutative, chain connected structures. It is 5, and the only such structure of rank 5 that is also complete and has readings down to 0 is the unit-quaternion model. [Section 39.4](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s27-self-contained-ternion-particle-and-no-exterior.md) argues that this model has "no exterior". The mathematical part of that claim is a maximality theorem: in rank at most 8, a copy of the model that preserves transfer and reading is everything, and 8 cannot be replaced by 9.

Three questions remain.

1. What happens above rank 5? Which ranks occur, and what are the structures?
2. Does the maximality theorem need a copy that preserves the transfer, or do the readings alone suffice?
3. Does it need a copy of the whole model, or is a smaller sphere enough?

Theorems 1 and 2 answer the first question. Theorem 4 answers the other two: the readings alone suffice, and a 2-sphere is enough.

## 2. Definitions

**Ternary comparison structure.** A set $M$ with maps $[\cdot,\cdot,\cdot]:M^3\to M$ (the *transfer*) and $\kappa:M^2\to\mathbb R$ (the *reading*) such that

- $[x,x,z]=z$, $[x,z,z]=x$ and $[[x,y,z],u,v]=[x,y,[z,u,v]]$;
- $\kappa(x,y)=\kappa(y,x)\ge0$, and $\kappa(x,y)=1$ if and only if $x=y$;
- $\kappa([x,u,v],[y,u,v])=\kappa(x,y)=\kappa([u,v,x],[u,v,y])$;
- every matrix $(\kappa(x_i,x_j))_{i,j}$ with finitely many $x_i\in M$ is positive semidefinite.

**Feature rank.** The structure has feature rank at most $r$ if there is $\varphi:M\to\mathbb R^r$ with $\kappa(x,y)=\langle\varphi(x),\varphi(y)\rangle$. The *exact* rank is the least such $r$. For a realization $\varphi$ in any finite-dimensional space it equals $\dim\operatorname{span}\varphi(M)$. That span realizes $\kappa$, and its dimension is the largest rank of a finite matrix $(\kappa(x_i,x_j))$, hence a lower bound.

**Properties.** The structure is

- *commutative* if $[x,y,z]=[z,y,x]$ for all $x,y,z$, and noncommutative otherwise;
- *chain connected* if for every $\varepsilon>0$ any two points are joined by a finite chain in which consecutive readings exceed $1-\varepsilon$;
- *reading complete* if for every sequence with $\kappa(x_m,x_n)\to1$ $(m,n\to\infty)$ there is $a\in M$ with $\kappa(x_n,a)\to1$;
- *touching zero* if $\inf\kappa=0$.

An *isomorphism* is a bijection that preserves transfer and reading.

**Groups.** Fix $e\in M$ and put $xy=[x,e,y]$. Then $M$ is a group with unit $e$ and inverse $x^{-1}=[e,x,e]$, and $[x,y,z]=xy^{-1}z$. Indeed $(xy)z=[[x,e,y],e,z]=[x,e,[y,e,z]]=x(yz)$ and $x\,[e,x,e]=[x,e,[e,x,e]]=[[x,e,e],x,e]=[x,x,e]=e$, similarly on the other side, and $xy^{-1}z=[[x,e,[e,y,e]],e,z]=[[x,y,e],e,z]=[x,y,[e,e,z]]=[x,y,z]$. The group is abelian if and only if the structure is commutative. Conversely, a group $G$ with a function $f:G\to\mathbb R$ is read as the pair $[x,y,z]=xy^{-1}z$, $\kappa(x,y)=f(y^{-1}x)$.

**Quaternions.** $\mathbb H=\operatorname{span}(1,\mathbf i,\mathbf j,\mathbf k)$, $\operatorname{Sp}(1)=S^3$ is the group of unit quaternions, also written $SU(2)$, and $\langle x,y\rangle=\operatorname{Re}(\bar xy)$ is the Euclidean product. $S^d$ is the unit sphere of $\mathbb R^{d+1}$. The *unit-quaternion model* is $\operatorname{Sp}(1)$ with $\kappa(x,y)=\frac{1+\langle x,y\rangle}2$.

## 3. Results

**Theorem 1 (ranks).** Let $M\ne\varnothing$ be a chain connected ternary comparison structure of exact finite rank $n$.

- (i) If it is commutative, $n$ is odd.
- (ii) If it is noncommutative, $n\in\lbrace5,7\rbrace$ or $n\ge9$.
- (iii) Every value allowed by (i) and (ii) is the exact rank of a chain connected, reading complete structure of that kind. It can be chosen to touch zero, except for $n=1$, where $M$ is one point.

**Theorem 2 (all structures up to rank 10).** Every noncommutative, chain connected, reading complete structure that touches zero and has exact rank $n\le10$ is isomorphic to exactly one entry of this table. Every entry has these properties and the stated rank.

| $n$ | group | reading | parameters |
| --- | --- | --- | --- |
| 5 | $SU(2)$ | $\frac{1+\langle q,q'\rangle}2$ | none |
| 7 | $SU(2)\times S^1$ | $\frac12+w_1\langle q,q'\rangle+w_2\cos(t-t')$ | $w_1,w_2>0$, $w_1+w_2=\frac12$ |
| 9α | $U(2)$ | $\frac12+\frac14\operatorname{Re}\operatorname{tr}(y^\ast x)$ | none |
| 9β | $SU(2)\times SU(2)$ | $\frac12+w_1\langle q_1,q_1'\rangle+w_2\langle q_2,q_2'\rangle$ | $w_1\ge w_2>0$, $w_1+w_2=\frac12$ |
| 9γ | $SU(2)\times S^1\times S^1$ | $\frac12+w_1\langle q,q'\rangle+v_1\cos(s-s')+v_2\cos(t-t')$ | $w_1>0$, $v_1\ge v_2>0$, $w_1+v_1+v_2=\frac12$ |
| 9δ | $SU(2)\times S^1$ | $w_0+w_1\langle q,q'\rangle+v_1\cos a(t-t')+v_2\cos b(t-t')$ | see below |
| 10 | $SO(3)=\operatorname{Sp}(1)/\lbrace\pm1\rbrace$ | $\langle x,y\rangle^2$ | none |

In 9δ, $1\le a<b$ are coprime integers, $w_1,v_1,v_2>0$, $w_0=w_1-\min_t(v_1\cos at+v_2\cos bt)$ and $w_0+w_1+v_1+v_2=1$.

**Corollary 3 (without touching zero).** The noncommutative, chain connected, reading complete structures of exact rank $n\le10$ are exactly the readings $c+(1-c)\kappa_0$, where $\kappa_0$ is an entry of the table and $0\le c<1$. Here $c=\min\kappa$, and $\kappa_0$ and $c$ are determined by $\kappa$.

**Theorem 4 (copies of spheres).** Let $M$ be any ternary comparison structure of feature rank at most 8, let $d\ge2$, and let $j:S^d\to M$ be any map with $\kappa(j(x),j(y))=\frac{1+\langle x,y\rangle}2$ for all $x,y$. Then:

1. $M$ is isomorphic to the unit-quaternion model. In particular its exact rank is 5, and $d\in\lbrace2,3\rbrace$.
2. If $d=2$ and $S^2$ is placed as a great sphere in $S^3=\operatorname{Sp}(1)$, then $j$ has exactly two reading-preserving extensions $\operatorname{Sp}(1)\to M$. Both are bijective. One preserves the transfer and the other reverses it.
3. If $d=3$, then $j$ is bijective, and exactly one of the following holds: $j(x\bar yz)=[j(x),j(y),j(z)]$ for all $x,y,z\in\operatorname{Sp}(1)$, or $j(x\bar yz)=[j(z),j(y),j(x)]$ for all $x,y,z\in\operatorname{Sp}(1)$.

Nothing else is assumed. The map $j$ need not respect the transfer or be continuous, and $M$ need not be connected, complete or noncommutative.

**Proposition 5 (nothing can be dropped in Theorem 4).**

- (a) Let $r\in\mathbb N$. The statement "every reading-preserving map from $\operatorname{Sp}(1)$ into a structure of feature rank at most $r$ is onto" holds if and only if $r\le8$. The same is true for "… preserves or reverses the transfer".
- (b) For $d=1$ the conclusion fails, in ranks 3 and 7.
- (c) Without the axiom $\kappa\ge0$ the conclusion fails for $d=2$ in rank 4 and for $d=3$ in rank 5. These are the smallest ranks in which such copies exist at all.

The proof of Theorem 4 in Section 4 uses linear algebra only. Theorems 1 and 2 use standard facts on compact groups.

## 4. Proof of Theorem 4

A sphere $S^d$ with $d\ge2$ contains a great 2-sphere. So first let $j:S^2\to M$ with $S^2\subset\mathbb R^3$. Fix $p\in S^2$, put $e=j(p)$ and use the group structure of $M$ with unit $e$. Let $\varphi$ realize $\kappa$ and let $V=\operatorname{span}\varphi(M)$, so $\dim V\le8$. The vectors $\varphi(x)$ have length 1, and $\varphi$ is injective because $\kappa=1$ only on the diagonal.

**Translations.** For $g\in M$ the bijections $x\mapsto gx=[g,e,x]$ and $x\mapsto xg=[x,e,g]$ preserve $\kappa$. A map between spanning families with equal Gram matrices extends to a linear isometry. So there are unique $L_g,R_g\in O(V)$ with $L_g\varphi(x)=\varphi(gx)$ and $R_g\varphi(x)=\varphi(xg)$. Clearly $L_gL_h=L_{gh}$, $R_gR_h=R_{hg}$, $L_gR_h=R_hL_g$ and $L_e=R_e=1$.

**Step 0 (a common fixed vector).** *There is $m_0\ne0$ in $V$ with $L_gm_0=R_gm_0=m_0$ for all $g\in M$.*

Let $D$ be the closure of $\varphi(M)$, a compact set of unit vectors with pairwise inner products $\ge0$. A convex combination $\sum c_iv_i$ of points of $D$ has squared length at least $\sum c_i^2>0$. So the convex hull $K$ of $D$, which is compact, does not contain 0. Let $m_0$ be its point nearest to 0. Every $L_g$ and $R_g$ maps $\varphi(M)$, hence $D$ and $K$, onto itself. So it fixes $m_0$.

**Step 1 (the copy is an affine sphere).** *There are $m\in V$ and a linear map $A:\mathbb R^3\to V$ with $\varphi(j(x))=m+Ax$ for $x\in S^2$, $\lvert m\rvert^2=\frac12$, $\langle Ax,Ay\rangle=\frac12\langle x,y\rangle$ and $m\perp A(\mathbb R^3)$. The same holds for every $S^d$.*

Put $m=\frac12(\varphi(j(p))+\varphi(j(-p)))$. Since $\kappa(j(p),j(-p))=0$, $\lvert m\rvert^2=\frac12$. Also

$$
\langle m,\varphi(j(x))\rangle=\tfrac12\Big(\tfrac{1+\langle x,p\rangle}2+\tfrac{1-\langle x,p\rangle}2\Big)=\tfrac12 .
$$

So $a(x)=\varphi(j(x))-m$ satisfies $\langle a(x),a(y)\rangle=\frac{1+\langle x,y\rangle}2-\frac12=\frac12\langle x,y\rangle$ and $\langle m,a(x)\rangle=0$. For an orthonormal basis $(e_i)$ and $x=\sum x_ie_i$ in the sphere,

$$
\Big\lvert a(x)-\sum_ix_ia(e_i)\Big\rvert^2=\tfrac12-\sum_ix_i\langle x,e_i\rangle+\tfrac12\sum_ix_i^2=0 .
$$

So $a$ is the restriction of the linear map $A$ with $Ae_i=a(e_i)$.

**Step 2 (left translations are affine in the point).** *There are $M_0\in\operatorname{End}V$ and a linear map $\Lambda:\mathbb R^3\to\operatorname{End}V$ with $L_{j(x)}=M_0+\Lambda(x)$ for all $x\in S^2$.*

Choose $y_1,\dots,y_s\in M$ such that $(\varphi(y_i))$ is a basis of $V$. Then

$$
L_{j(x)}\varphi(y_i)=\varphi(j(x)y_i)=R_{y_i}\varphi(j(x))=R_{y_i}m+R_{y_i}Ax ,
$$

which is affine in $x$. Define $M_0$ and $\Lambda(x)$ on the basis by the two terms. For $x\in S^2$ it follows that $M_0=\frac12(L_{j(x)}+L_{j(-x)})$ and $\Lambda(x)=\frac12(L_{j(x)}-L_{j(-x)})$. Applied to $\varphi(e)$ this gives

$$
M_0\varphi(e)=m,\qquad\Lambda(x)\varphi(e)=Ax. \tag{1}
$$

**Step 3 (orthogonality).** For $x\in S^2$ the maps $M_0\pm\Lambda(x)$ are orthogonal. Sum and difference of the two equations give

$$
\Lambda(x)^T\Lambda(x)=\lvert x\rvert^2N,\quad N=1-M_0^TM_0,\qquad M_0^T\Lambda(x)+\Lambda(x)^TM_0=0, \tag{2}
$$

first on $S^2$ and then for all $x\in\mathbb R^3$ by homogeneity. $N$ is positive semidefinite. For $x\ne0$ we have $\Lambda(x)v=0$ if and only if $\langle Nv,v\rangle=0$, that is, $Nv=0$. Put $U=\ker N$ and $W=U^\perp$.

- For $v\in U$, $L_{j(x)}v=M_0v$ does not depend on $x$, and $L_{j(p)}=1$. So every $L_{j(x)}$ is the identity on $U$. Being orthogonal it preserves $W$. Hence $M_0$ and all $\Lambda(x)$ preserve $U$ and $W$, and $M_0=1$ on $U$.
- For $0\ne v\in W$ the linear map $x\mapsto\Lambda(x)v$ is injective on $\mathbb R^3$.
- $m_0\in U$, because $L_{j(x)}m_0=m_0$ for all $x\in S^2$ gives $\Lambda(x)m_0=0$. So $\dim W\le7$. And $W\ne0$, because $\Lambda(x)\varphi(e)=Ax\ne0$ for $x\ne0$.

**Step 4 ($\dim W=4$).** On $W$ let $P=(N\vert_W)^{-1/2}$ and $O(x)=\Lambda(x)P\in\operatorname{End}W$. By (2) and polarization, $O(x)^TO(y)+O(y)^TO(x)=2\langle x,y\rangle$. Let $x_0,x_1,x_2$ be orthonormal and $J_i=O(x_0)^TO(x_i)$ for $i=1,2$. These maps are orthogonal and skew, so $J_i^2=-1$. Using $O(x_0)O(x_0)^T=1$,

$$
J_1J_2+J_2J_1=-(J_1^TJ_2+J_2^TJ_1)=-\big(O(x_1)^TO(x_2)+O(x_2)^TO(x_1)\big)=0 .
$$

So $W$ is a module over $\mathbb H$, and $4$ divides $\dim W$. With $0<\dim W\le7$ we get $\dim W=4$. This is the first use of rank at most 8.

**Step 5 (irreducibility; left and right agree).**

(a) *A nonzero subspace $Q\subseteq W$ invariant under all $L_{j(x)}$, $x\in S^2$, equals $W$.* It is invariant under $\Lambda(\mathbb R^3)$, so $\dim Q\ge3$ by injectivity. Its orthogonal complement in $W$ is invariant too. If that were nonzero, $\dim W\ge6$.

(b) Everything so far holds for right translations as well: $R_{j(x)}=M_0'+\Lambda'(x)$, with $U'$ and $W'=U'^\perp$, $\dim W'=4$, $R_{j(x)}=1$ on $U'$, and (a) for $W'$ and the $R_{j(x)}$.

(c) *$W=W'$ and $U=U'$.* Let $H$ be the subgroup of $M$ generated by $j(S^2)$. For $h\in H$, $L_h$ is the identity on $U$ and preserves $W$, and $R_h$ does the same with $U',W'$. Let $W_1=\operatorname{span}\lbrace\varphi(h)-\varphi(e):h\in H\rbrace\ne0$. As $\varphi(h)=L_h\varphi(e)=R_h\varphi(e)$, $W_1\subseteq W\cap W'$. For $g\in H$,

$$
L_g(\varphi(h)-\varphi(e))=(\varphi(gh)-\varphi(e))-(\varphi(g)-\varphi(e))\in W_1 ,
$$

and similarly $R_gW_1\subseteq W_1$. By (a) and (b), $W_1=W$ and $W_1=W'$.

Write $\varphi(e)=p_0+w$ with $p_0\in U$, $w\in W$, and put $w_0=\lvert p_0\rvert^2$, $w_1=\lvert w\rvert^2=1-w_0$. Then $w\ne0$, because $\Lambda(x)w=\Lambda(x)\varphi(e)\ne0$. For $h\in H$, $\varphi(h)=p_0+L_hw$.

**Step 6 (the constant is one half).** *$w_0=w_1=\frac12$, and $M_0=0$ on $W$.*

Let $h\in H$. On $W$ the symmetric operator $L_h+L_h^{-1}$ commutes with all $R_{j(x)}$. Its eigenspaces are invariant under them, so by Step 5 it is a scalar $2c_h$ with $c_h\in[-1,1]$. Hence

$$
\kappa(h,e)=\langle L_h\varphi(e),\varphi(e)\rangle=w_0+w_1c_h. \tag{3}
$$

From $L_h^{n+1}+L_h^{-n-1}=(L_h^n+L_h^{-n})(L_h+L_h^{-1})-(L_h^{n-1}+L_h^{-(n-1)})$ we get $c_{h^n}=\cos n\theta$ if $c_h=\cos\theta$.

For $h=j(x)$, $x\in S^2$, the left side of (3) is $\frac{1+\langle x,p\rangle}2$ and takes every value in $[0,1]$. So $c_{j(x)}$ takes every value in the interval $[-w_0/w_1,1]$, in particular a value $\cos\theta$ with $\theta/\pi$ irrational. For this $h$ the numbers $\cos n\theta$ come arbitrarily close to $-1$. Since $\kappa(h^n,e)=w_0+w_1\cos n\theta\ge0$, we get $w_0\ge w_1$, that is, $w_0\ge\frac12$.

On the other hand $m=M_0\varphi(e)=p_0+M_0w$ with $M_0w\in W\perp p_0$. So $\frac12=\lvert m\rvert^2=w_0+\lvert M_0w\rvert^2\ge\frac12$. Hence $w_0=w_1=\frac12$ and $M_0w=0$, so $M_0\varphi(e)=p_0$. Finally $M_0$ commutes with $R_h$ for $h\in H$, and $R_hp_0=p_0$ since $p_0\in U=U'$. So

$$
M_0(\varphi(h)-\varphi(e))=R_hM_0\varphi(e)-M_0\varphi(e)=R_hp_0-p_0=0 .
$$

These vectors span $W$ by Step 5(c).

**Step 7 ($H$ is a copy of $\operatorname{Sp}(1)$).** By Step 6, on $W$ we have $N=1$, $L_{j(x)}=\Lambda(x)$ and $\Lambda(p)=L_e=1$. Choose $x_1,x_2$ such that $(p,x_1,x_2)$ is orthonormal, and put $J_i=\Lambda(x_i)\vert_W$. As in Step 4, with $P=1$ and $x_0=p$, $J_1$ and $J_2$ are orthogonal, skew and anticommute. So

$$
\Theta(a+b\mathbf i+c\mathbf j+d\mathbf k)=a+bJ_1+cJ_2+dJ_1J_2
$$

is an injective unital homomorphism $\mathbb H\to\operatorname{End}W$ with $\Theta(\bar q)=\Theta(q)^T$. With $\iota(ap+bx_1+cx_2)=a+b\mathbf i+c\mathbf j$ we have $L_{j(x)}\vert_W=\Theta(\iota(x))$, and $\iota(S^2)$ is the set $\Sigma$ of all unit quaternions without $\mathbf k$-component.

*Every $g\in\operatorname{Sp}(1)$ is a product of two elements of $\Sigma$.* The conditions that $x$ and $\bar xg$ have no $\mathbf k$-component are two linear equations for $x\in\mathbb R^4$. So there is a unit solution $x$, and $g=x\cdot(\bar xg)$.

The homomorphism $H\to O(W)$, $h\mapsto L_h\vert_W$, is injective, because $\varphi(h)=p_0+L_hw$ and $\varphi$ is injective. Its image is the group generated by $\Theta(\Sigma)$, which is $\Theta(\operatorname{Sp}(1))$. So there is a group isomorphism $\hat\jmath:\operatorname{Sp}(1)\to H$ with $L_{\hat\jmath(q)}\vert_W=\Theta(q)$ and $\hat\jmath\circ\iota=j$ on $S^2$. The symmetric part of $\Theta(s)$ is $\operatorname{Re}s$. Hence

$$
\kappa(\hat\jmath(q),\hat\jmath(r))=w_0+\langle\Theta(q)w,\Theta(r)w\rangle=\tfrac12+\langle\Theta(\bar rq)w,w\rangle=\tfrac12+\tfrac12\operatorname{Re}(\bar rq)=\tfrac{1+\langle q,r\rangle}2 .
$$

Since $[x,y,z]=xy^{-1}z$ in both structures, $\hat\jmath$ preserves transfer and reading.

**Step 8 ($H=M$).** Let $g\in M$. Step 1 applies to $\hat\jmath$: $\varphi(\hat\jmath(y))=\hat m+\hat Ay$ for $y\in S^3$. So there are $a\in\mathbb R$ and $b\in\mathbb H$ with $\kappa(\hat\jmath(y),g)=a+\langle b,y\rangle$ for all $y\in\operatorname{Sp}(1)$. If $b\ne0$, then $0\le\kappa\le1$ at $y=\pm b/\lvert b\rvert$ gives $\lvert b\rvert\le a\le1-\lvert b\rvert$. So $\lvert b\rvert\le\frac12$ in all cases.

For $x,y\in\mathbb R^4$ put $\psi(y)=2\hat Ay$ and $\psi'(x)=2L_g\hat Ax$. For unit vectors these are $\varphi(\hat\jmath(y))-\varphi(\hat\jmath(-y))$ and $\varphi(g\hat\jmath(x))-\varphi(g\hat\jmath(-x))$. Because $\kappa(\hat\jmath(y),g\hat\jmath(x))=\kappa(\hat\jmath(y\bar x),g)=a+\langle b,y\bar x\rangle=a+\langle bx,y\rangle$,

$$
\langle\psi(y),\psi(y')\rangle=2\langle y,y'\rangle,\quad\langle\psi'(x),\psi'(x')\rangle=2\langle x,x'\rangle,\quad\langle\psi(y),\psi'(x)\rangle=4\langle bx,y\rangle .
$$

Moreover $\hat m\perp\psi(y)$. And $\hat m\perp\psi'(x)$, since $2\hat m=\varphi(\hat\jmath(y))+\varphi(\hat\jmath(-y))$ gives $\langle2\hat m,\psi'(x)\rangle=2a-2a=0$. Hence for $c\in\mathbb R$

$$
\lvert c\hat m+\psi(y)+\psi'(x)\rvert^2=\tfrac12c^2+2\lvert y\rvert^2+2\lvert x\rvert^2+8\langle bx,y\rangle\ge\tfrac12c^2+2(1-2\lvert b\rvert)(\lvert x\rvert^2+\lvert y\rvert^2).
$$

If $\lvert b\rvert<\frac12$, the map $(c,y,x)\mapsto c\hat m+\psi(y)+\psi'(x)$ is injective on $\mathbb R^9$. This contradicts $\dim V\le8$, and it is the second and last use of rank at most 8. So $\lvert b\rvert=\frac12$, hence $a=\frac12$, and $\kappa(\hat\jmath(b/\lvert b\rvert),g)=1$. So $g=\hat\jmath(b/\lvert b\rvert)\in H$, and $\hat\jmath:\operatorname{Sp}(1)\to M$ is an isomorphism.

**Part 1.** The isomorphism is proved for $d=2$ and, by restriction to a great 2-sphere, for all $d\ge2$. If $j:S^d\to M\cong\operatorname{Sp}(1)$ preserves the reading, it preserves inner products, and orthonormal vectors $x_0,\dots,x_d$ go to orthonormal vectors of $\mathbb R^4$. So $d\le3$. The span of the features of the model is $\mathbb R\hat m\oplus\hat A\mathbb R^4$, of dimension 5.

**Part 3.** Let $j:\operatorname{Sp}(1)\to M$ preserve the reading. Apply the above to $j\vert_\Sigma$ with $p=1$, $x_1=\mathbf i$, $x_2=\mathbf j$, so that $\iota$ is the identity. This gives an isomorphism $\hat\jmath:\operatorname{Sp}(1)\to M$ with $\hat\jmath=j$ on $\Sigma$. The map $T=\hat\jmath^{-1}\circ j$ of $S^3$ preserves inner products, so it is the restriction of a linear isometry of $\mathbb R^4$, as in Step 1. It fixes $1,\mathbf i,\mathbf j$. Hence $T$ is the identity or the reflection $\rho$ with $\mathbf k\mapsto-\mathbf k$. Now $\rho(q)=\mathbf k\bar q\mathbf k^{-1}$, as one checks on $1,\mathbf i,\mathbf j,\mathbf k$. So $\rho$ reverses products. Hence either $j=\hat\jmath$, which preserves the transfer, or $j=\hat\jmath\circ\rho$ and

$$
j(x\bar yz)=\hat\jmath\big(\rho(z)\rho(y)^{-1}\rho(x)\big)=[j(z),j(y),j(x)] .
$$

In both cases $j$ is bijective. Both identities together would make $M$ commutative, which it is not.

**Part 2.** By Part 1 we may take $M=\operatorname{Sp}(1)$. By Step 1, $j$ is the restriction of a linear isometry from the hyperplane $\operatorname{span}S^2$ of $\mathbb R^4$ into $\mathbb R^4$. The reading-preserving extensions to $\operatorname{Sp}(1)$ are the restrictions of its extensions to linear isometries of $\mathbb R^4$. There are exactly two, $F_1$ and $F_1\circ s$, where $s$ is the reflection in the hyperplane. By Part 3 each is bijective and preserves or reverses the transfer. Let $u\perp S^2$ be a unit quaternion. Then $s(q)=-u\bar qu$: for $q=u$ this is $-u$, and for $q\perp u$ the relation $\bar uq+\bar qu=2\langle u,q\rangle=0$ gives $-u\bar qu=u\bar uq=q$. So

$$
s(x\bar yz)=-u\bar zy\bar xu=(-u\bar zu)\,\overline{(-u\bar yu)}\,(-u\bar xu)=s(z)\overline{s(y)}s(x),
$$

and $s$ reverses the transfer. So exactly one of $F_1$, $F_1\circ s$ preserves it. ∎

**Remark (substructures).** Steps 0 to 7 use only the structure on $H$. So in a structure of any rank, if the substructure generated by a copy of $S^2$ has feature rank at most 8, that substructure is the unit-quaternion model.

## 5. Proof of Proposition 5

**(a)** For $r\le8$ both statements hold by Theorem 4. Let $r\ge9$. On $\operatorname{Sp}(1)^2$ take $\kappa=\frac12+w_1\langle x_1,y_1\rangle+w_2\langle x_2,y_2\rangle$ with $w_1,w_2>0$ and $w_1+w_2=\frac12$. The features $(\frac1{\sqrt2},\sqrt{w_1}\,x_1,\sqrt{w_2}\,x_2)$ span $\mathbb R^9$, so this is a ternary comparison structure of exact rank 9, hence of feature rank at most $r$.

- $j(x)=(x,\bar x)$ satisfies $\kappa(j(x),j(y))=\frac{1+\langle x,y\rangle}2$. For $(x,y,z)=(\mathbf i,1,\mathbf j)$ we get $j(x\bar yz)=(\mathbf k,-\mathbf k)$, while $[j(x),j(y),j(z)]=(\mathbf k,\mathbf k)$ and $[j(z),j(y),j(x)]=(-\mathbf k,-\mathbf k)$. So $j$ neither preserves nor reverses the transfer. It is not onto either.
- $j(x)=(x,x)$ preserves transfer and reading and is not onto.

A second structure of rank 9 with a proper copy is $\operatorname{Sp}(1)\times\mathbb Z/2$ with $\kappa((x,s),(y,t))=\frac{1+\langle x,y\rangle}2$ for $s=t$ and $\frac12$ for $s\ne t$, and $j(x)=(x,0)$. It is not chain connected. The library of Section 9 uses this one.

**(b)** The circle $S^1$ with $\frac{1+\cos(t-t')}2$ has rank 3. In $SU(2)\times S^1$ with the reading of rank 7 in Theorem 2, the map $t\mapsto(\cos t+\mathbf i\sin t,t)$ has the reading $\frac{1+\cos(t-t')}2$.

**(c)** $\operatorname{Sp}(1)$ with $\kappa(x,y)=\langle x,y\rangle$ has rank 4 and satisfies all axioms except $\kappa\ge0$. The map $x\mapsto\frac{1+x}{\sqrt2}$ on the sphere $S^2$ of imaginary unit quaternions has the reading $\frac{1+\langle x,y\rangle}2$. For $d=3$ take $\operatorname{Sp}(1)\times\lbrace\pm1\rbrace$ with $\kappa((q,s),(q',s'))=\frac{ss'+\langle q,q'\rangle}2$. It has rank 5 and satisfies all axioms except $\kappa\ge0$, and $x\mapsto(x,1)$ is a copy of $S^3$ that is not onto. By Step 1, whose proof does not use $\kappa\ge0$, a copy of $S^d$ needs rank at least $d+2$. ∎

## 6. Compact groups

**Proposition 6.** Let $M\ne\varnothing$ be a chain connected ternary comparison structure of exact finite rank $n$.

- (i) $M$ embeds with dense image, preserving transfer and reading, in a chain connected, reading complete structure $\hat M$ of the same rank. $\hat M$ is commutative if and only if $M$ is, and touches zero if and only if $M$ does. If $M$ is reading complete, $\hat M=M$.
- (ii) If $M$ is reading complete, then for any base point $M$ is a compact connected Lie group $G$ with the metric $\lvert\varphi(x)-\varphi(y)\rvert$, and $\kappa(x,y)=f(y^{-1}x)$ with

$$
f=\sum_{\sigma\in S}w_\sigma\frac{\chi_\sigma}{d_\sigma},\qquad w_\sigma=w_{\bar\sigma}>0,\quad\sum_\sigma w_\sigma=1,\quad f\ge0,\qquad n=\sum_{\sigma\in S}d_\sigma^2. \tag{4}
$$

  Here $S$ is a finite set of classes of irreducible unitary representations, with characters $\chi_\sigma$ and dimensions $d_\sigma$. It is closed under conjugation, contains the trivial class $\mathbf1$ and is jointly faithful. $M$ touches zero if and only if $\min f=0$.
- (iii) Conversely, every compact connected $G$ with such $S$ and $w$ defines by (4) a chain connected, reading complete structure of exact rank $\sum_Sd_\sigma^2$. Two of these are isomorphic if and only if a group isomorphism carries $(S,w)$ to $(S',w')$.

*Proof.* The map $\varphi$ is injective into the unit sphere of $V=\operatorname{span}\varphi(M)$, and $\rho(x,y)=\lvert\varphi(x)-\varphi(y)\rvert=\sqrt{2-2\kappa(x,y)}$ is a metric.

(i) The transfer is 1-Lipschitz in each variable. For the first and third this is invariance of $\kappa$. For the second, $\kappa(xy^{-1}z,xy'^{-1}z)=\kappa(y^{-1},y'^{-1})=\kappa(e,yy'^{-1})=\kappa(y',y)$. So the transfer carried to $\varphi(M)$ extends continuously to $\hat M=\overline{\varphi(M)}$. Put $\hat\kappa(u,v)=\langle u,v\rangle$. All identities, $\hat\kappa\ge0$ and positivity pass to the limit, and $\hat\kappa(u,v)=1$ if and only if $u=v$, since these are unit vectors. $\hat M$ is compact, hence reading complete, and spans $V$. Density gives the statements on chains, commutativity and $\inf\kappa$. If $M$ is reading complete, $\varphi(M)$ is complete and therefore closed.

(ii) $\varphi(M)$ is compact by (i). Multiplication is continuous since $\rho(xy,x'y')\le\rho(x,x')+\rho(y,y')$, and inversion is an isometry. The map $g\mapsto L_g\in O(V)$ of Section 4 is a continuous injective homomorphism of a compact group. So $G$ is isomorphic to a closed subgroup of $O(V)$ and is a compact Lie group. If $G=A\sqcup B$ with $A,B$ nonempty and closed, their distance $\delta$ is positive, and no chain with steps $\rho<\delta$ leads from $A$ to $B$. So $G$ is connected.

Let $f(g)=\kappa(g,e)$. By invariance $\kappa(x,y)=f(y^{-1}x)$, $f(hgh^{-1})=f(g)$ and $f(g^{-1})=f(g)$. Let $\mathcal F\subset C(G)$ be the complex span of the functions $\kappa(\cdot,y)$. Since $\kappa(\cdot,y)=\langle\varphi(\cdot),\varphi(y)\rangle$ and $\varphi(G)$ spans $V$, $\mathcal F$ is the complexification of $\lbrace\langle\varphi(\cdot),v\rangle:v\in V\rbrace$, so $\dim_{\mathbb C}\mathcal F=n$. It is invariant under left and right translations and under complex conjugation. For an irreducible $\sigma$ let $E_\sigma$ be the span of its matrix coefficients. Under the right translations $(r_xh)(t)=h(tx)$ of functions $\mathcal F$ is a direct sum of irreducibles. If $\mathcal F_0\subseteq\mathcal F$ is irreducible of type $\sigma$, every $h\in\mathcal F_0$ is $h(x)=(r_xh)(e)$, a matrix coefficient of $\sigma$. So $\mathcal F=\bigoplus_\sigma(\mathcal F\cap E_\sigma)$. As a $G\times G$-module, $E_\sigma\cong\sigma\otimes\sigma^\ast$ is irreducible of dimension $d_\sigma^2$. Hence $\mathcal F=\bigoplus_{\sigma\in S}E_\sigma$ for a finite set $S$, and $n=\sum_Sd_\sigma^2$. $S$ is closed under conjugation because $\mathcal F$ is.

The class functions in $E_\sigma$ are the multiples of $\chi_\sigma$, so $f=\sum_Sa_\sigma\chi_\sigma$. No $a_\sigma$ with $\sigma\in S$ vanishes, because the translates of $f$ span $\mathcal F$. Positive semidefiniteness, integrated against $\chi_\sigma$, and Schur orthogonality give

$$
0\le\iint f(y^{-1}x)\overline{\chi_\sigma(x)}\chi_\sigma(y)\,dx\,dy=a_\sigma/d_\sigma .
$$

So $a_\sigma>0$, and $a_{\bar\sigma}=a_\sigma$ since $f$ is real. Put $w_\sigma=a_\sigma d_\sigma$. Then $\sum w_\sigma=f(e)=1$. As $f\ge0$ is continuous with $f(e)=1$, $\int f>0$, so $\mathbf1\in S$. If $\sigma(g)=1$ for all $\sigma\in S$, then $f(g)=f(e)=1$ and $g=e$. Compactness gives the claim on $\min f$.

(iii) $f$ is a real class function with $f(g^{-1})=f(g)$, and it is positive definite. This gives symmetry, invariance and positivity. $f(g)=1$ holds if and only if $\operatorname{Re}\chi_\sigma(g)=d_\sigma$ for all $\sigma\in S$, that is, all $\sigma(g)=1$, that is, $g=e$. The translates of $f$ span a $G\times G$-invariant subspace of $\bigoplus_SE_\sigma$ with nonzero component in every $E_\sigma$. The $E_\sigma$ are irreducible and pairwise inequivalent, so this is the whole sum, and the rank is $\sum_Sd_\sigma^2$. The metric $\sqrt{2-2f(y^{-1}x)}$ is continuous on $G$, so it induces the compact topology. The structure is reading complete, and chain connected because $G$ is connected. An isomorphism, composed with a translation, maps unit to unit. It is then a group isomorphism and an isometry, hence a homeomorphism, and carries $f$ to $f'$. By linear independence of characters it carries $(S,w)$ to $(S',w')$. The converse is clear. ∎

**Lemma 7.** Let $G$ be compact connected and $\sigma$ an irreducible representation of dimension $d$. In suitable bases:

- (a) if $d=1$ and $\sigma\ne\mathbf1$, then $\sigma\ne\bar\sigma$ and $\sigma(G)=U(1)$;
- (b) if $d=2$ and $\sigma\cong\bar\sigma$, then $\sigma(G)=SU(2)$;
- (c) if $d=3$ and $\sigma\cong\bar\sigma$, then $\sigma(G)=SO(3)$;
- (d) if $d=2$ and $\sigma\not\cong\bar\sigma$, then $\sigma(G)=U(2)$.

*Proof.* (a) $\sigma(G)$ is a nontrivial compact connected subgroup of $U(1)$, so it is $U(1)$, and $\sigma$ is not real-valued. For the rest let $K=\sigma(G)$. It is closed, connected and irreducible, hence nonabelian.

(b) $\det\sigma=\overline{\det\sigma}$ takes values in $\lbrace\pm1\rbrace$, so it is 1 and $K\subseteq SU(2)$. The Lie subalgebras of $\mathfrak{su}(2)\cong(\mathbb R^3,\times)$ have dimension 0, 1 or 3, because the cross product of a basis of a plane leaves the plane. $K$ is nonabelian and connected, so $\dim K=3$ and $K=SU(2)$.

(c) A self-conjugate irreducible representation is real or quaternionic, and quaternionic ones have even dimension. So $K\subseteq O(3)$ in a suitable basis, and $K\subseteq SO(3)$ by connectedness. As in (b), $\dim K=3$ and $K=SO(3)$.

(d) The Lie algebra $\mathfrak k\subseteq\mathfrak u(2)=\mathbb Ri\oplus\mathfrak{su}(2)$ is nonabelian. Its projection to $\mathfrak{su}(2)$ is a nonabelian subalgebra, hence $\mathfrak{su}(2)$, and $[\mathfrak k,\mathfrak k]=[\mathfrak{su}(2),\mathfrak{su}(2)]=\mathfrak{su}(2)$. So $SU(2)\subseteq K$. The group $\det K\subseteq U(1)$ is compact and connected. If it is trivial, $K=SU(2)$, whose standard representation is self-conjugate, against the assumption. So $\det K=U(1)$. Given $u\in U(2)$ choose $k\in K$ with $\det k=\det u$. Then $k^{-1}u\in SU(2)\subseteq K$, so $u\in K$. ∎

## 7. Proof of Theorem 1

By Proposition 6(i) we may assume that $M$ is reading complete, so it comes from $(G,S,w)$. By Lemma 7(a) the nontrivial one-dimensional members of $S$ come in pairs $\lbrace\lambda,\bar\lambda\rbrace$, and each pair contributes 2 to $n-1=\sum_{\sigma\ne\mathbf1}d_\sigma^2$. A self-conjugate member with $d\ge2$ contributes $d^2\ge4$, and a pair $\lbrace\tau,\bar\tau\rbrace$ with $d\ge2$ contributes $2d^2\ge8$. As $S$ is jointly faithful, $G$ is abelian if and only if all $d_\sigma=1$.

(i) If $M$ is commutative, $n-1$ is a sum of 2's.

(ii) If $M$ is noncommutative, some $d_\sigma\ge2$ occurs, so $n\ge5$. If $n\le8$, then $n-1\le7$ allows exactly one member with $d\ge2$, and it is self-conjugate of dimension 2. Two of them would give at least 8, and so would a pair, and $d\ge3$ gives at least 9. The rest $n-5\le3$ is a sum of 2's. So $n\in\lbrace5,7\rbrace$.

(iii) Use Proposition 6(iii) with $t=(t_1,\dots,t_k)$ in the torus $T^k$.

- *Odd $n=2k+1$, commutative.* For $k=0$ take one point. For $k\ge1$ take $T^k$ with $f=\frac12+\frac1{2k}\sum_l\cos t_l$. Then $f\ge0$ and $f(\pi,\dots,\pi)=0$.
- *$n=5+2k$, noncommutative.* Take $SU(2)\times T^k$ with $f=\frac12+w_1\operatorname{Re}q+\sum_lv_l\cos t_l$, all weights positive and $w_1+\sum v_l=\frac12$. The rank is $1+4+2k$, and $f(-1,\pi,\dots,\pi)=0$.
- *$n=10+2k$, noncommutative.* Take $SO(3)\times T^k$ with $f=w_0+\frac{w_1}3\chi_3+\sum_lv_l\cos t_l$, where $\chi_3=1+2\cos\theta\in[-1,3]$. For $k=0$ take $w_0=\frac14$, $w_1=\frac34$. For $k\ge1$ take $w_0=w_1=\frac38$ and $v_l=\frac1{4k}$. Then $\min f=w_0-\frac{w_1}3-\sum v_l=0$, and the rank is $1+9+2k$.

These are the ranks $5,7,9,\dots$ and $10,12,14,\dots$, that is, 5, 7 and all $n\ge9$. If $n=1$, then $S=\lbrace\mathbf1\rbrace$ is faithful, so $G$ is trivial. ∎

**Hypotheses.** The empty set satisfies all axioms, is commutative and has rank 0, so $M\ne\varnothing$ is needed in (i). Chain connectedness is needed in (ii). On the symmetric group $S_3$, with sign character $\operatorname{sgn}$ and two-dimensional character $\chi_2$, the function $f=\frac12+\frac14\operatorname{sgn}+\frac18\chi_2$ gives rank $1+1+4=6$. On $S_3\times\mathbb Z/3$ the function $f=\frac12+\frac18\operatorname{sgn}(g)+\frac18\chi_2(g)+\frac18\cos\frac{2\pi z}3$ gives rank $1+1+4+2=8$. Both structures are finite and noncommutative. Theorem 1 says nothing about which ranks occur without chain connectedness.

## 8. Proofs of Theorem 2 and Corollary 3

Let $M$ correspond to $(G,S,w)$. Then $n-1\le9$ is a sum of parts 2 (pairs of characters), $d^2$ and $2d^2$ with $d\ge2$, not all equal to 2. Every part is even except $d^2$ for odd $d$. So the possibilities are

$$
4=4,\qquad6=4+2,\qquad8=8=4+4=4+2+2,\qquad9=9 .
$$

Write $q\in SU(2)=\operatorname{Sp}(1)$. Its two-dimensional representation has $\chi/2=\operatorname{Re}q$, and $\operatorname{Re}(\overline{q'}q)=\langle q,q'\rangle$. We use the following remark.

(∗) *Let $K\subseteq SU(2)\times A$ be a subgroup with $A$ abelian and first projection onto $SU(2)$. Then $K=SU(2)\times\operatorname{pr}_2(K)$.* The commutator subgroup of $K$ lies in $SU(2)\times1$ and projects onto $[SU(2),SU(2)]=SU(2)$. So $K\supseteq SU(2)\times1$.

- **$n=5$.** $S=\lbrace\mathbf1,\sigma\rbrace$ with $\sigma\cong\bar\sigma$ faithful of dimension 2. So $G\cong SU(2)$ by Lemma 7(b), $f=w_0+w_1\operatorname{Re}q$, and $\min f=w_0-w_1=0$ gives $w_0=w_1=\frac12$.
- **$n=7$.** $S=\lbrace\mathbf1,\sigma,\lambda,\bar\lambda\rbrace$. The pair $(\sigma,\lambda)$ embeds $G$ in $SU(2)\times U(1)$ with both projections onto, so $G=SU(2)\times U(1)$ by (∗). $f=w_0+w_1\operatorname{Re}q+w_2\cos t$ with $\min f=w_0-w_1-w_2=0$, so $w_0=\frac12$. The weight $w_1$ belongs to the only two-dimensional member of $S$, so it is an invariant.
- **$n=10$.** $S=\lbrace\mathbf1,\sigma\rbrace$ with $\sigma\cong\bar\sigma$ of dimension 3, since a pair would contribute 18. So $G\cong SO(3)$ by Lemma 7(c), $f=w_0+\frac{w_1}3(1+2\cos\theta)$ and $\min f=w_0-\frac{w_1}3=0$. Hence $w_0=\frac14$, $w_1=\frac34$ and $f=\frac{1+\cos\theta}2=\cos^2\frac\theta2$. The rotation by $\theta$ is the image of $\pm q$ with $\lvert\operatorname{Re}q\rvert=\lvert\cos\frac\theta2\rvert$. So $\kappa=\langle x,y\rangle^2$.
- **$n=9$ with one pair $\lbrace\tau,\bar\tau\rbrace$, $d_\tau=2$.** $\tau$ alone is faithful, so $G\cong U(2)$ by Lemma 7(d). $f=w_0+\frac w2\operatorname{Re}\operatorname{tr}u$ has the minimum $w_0-w$ at $u=-1$. So $w_0=w=\frac12$, which is α.
- **$n=9$ with two inequivalent self-conjugate $\sigma_1,\sigma_2$ of dimension 2.** $(\sigma_1,\sigma_2)$ embeds $G$ as a closed connected $K\subseteq SU(2)^2$ with both projections onto. Let $\mathfrak k$ be its Lie algebra. The set $\lbrace Z:(0,Z)\in\mathfrak k\rbrace$ is an ideal of the simple algebra $\mathfrak{su}(2)$. If it is $\mathfrak{su}(2)$, then $K=SU(2)^2$. If it is 0, then $\operatorname{pr}_1:K\to SU(2)$ is a covering homomorphism of connected groups, hence an isomorphism, since $SU(2)$ is simply connected. Then $\sigma_1,\sigma_2$ are two irreducible two-dimensional representations of $SU(2)$. There is only one class of these, a contradiction. So $G=SU(2)^2$ and $\min f=w_0-w_1-w_2=0$, which is β. The unordered pair $\lbrace w_1,w_2\rbrace$ is an invariant, and exchanging the factors exchanges the weights.
- **$n=9$ with $\sigma$ and two pairs $\lbrace\lambda,\bar\lambda\rbrace\ne\lbrace\mu,\bar\mu\rbrace$.** By (∗), $G=SU(2)\times T$, where $T\subseteq U(1)^2$ is the nontrivial closed connected image of $(\lambda,\mu)$. If $T=U(1)^2$, then $\min f=w_0-w_1-v_1-v_2=0$ gives γ, with $v_1\ge v_2$ after exchanging $\lambda$ and $\mu$. Otherwise $T=\lbrace(z^a,z^b)\rbrace$ with $\gcd(a,b)=1$. Here $a,b\ne0$ since $\lambda,\mu\ne\mathbf1$. Replacing $\lambda$ or $\mu$ by its conjugate we get $a,b\ge1$. Since $\lambda\ne\mu$ we have $a\ne b$, and after an exchange $a<b$. The minimum of $f$ is $w_0-w_1+\min_t(v_1\cos at+v_2\cos bt)$ and must be 0. This is δ.

*Exactly one entry.* The four families for $n=9$ have non-isomorphic groups. The centre of $SU(2)^2$ is finite, and the centres of $U(2)$, $SU(2)\times S^1$ and $SU(2)\times S^1\times S^1$ are $U(1)$, $\lbrace\pm1\rbrace\times S^1$ and $\lbrace\pm1\rbrace\times S^1\times S^1$. In γ, $w_1$ and $\lbrace v_1,v_2\rbrace$ are weights of members of $S$, hence invariants. In δ an isomorphism induces an automorphism $t\mapsto\pm t$ of the quotient $S^1$ of $G$ by its commutator subgroup. So $a<b$ and $v_1,v_2,w_1$ are invariants.

Conversely, each entry satisfies the hypotheses by Proposition 6(iii), because $S$ is jointly faithful and $\min f=0$ by the computations above. In δ any positive $(w_1,v_1,v_2)$ can be rescaled to satisfy the normalization. ∎

*Proof of Corollary 3.* Let $\kappa(x,y)=f(y^{-1}x)$ with $f$ as in (4) and $n\ge5$. The integral of $f$ over $G$ is $w_{\mathbf1}$. Since $f$ is continuous and not constant, $w_{\mathbf1}>\min f=:c\ge0$. So $f_0=\frac{f-c}{1-c}$ has the same set $S$ with positive weights $\frac{w_{\mathbf1}-c}{1-c}$ and $\frac{w_\sigma}{1-c}$, $f_0(e)=1$ and $\min f_0=0$. By Proposition 6(iii) it defines a structure of the same rank that touches zero, and Theorem 2 applies. Conversely $c+(1-c)\kappa_0$ has the same $S$ and positive weights for each $c\in[0,1)$. As $\min\kappa_0=0$, $c=\min\kappa$, and $\kappa_0$ is determined. ∎

**Remark (incomplete structures).** By Proposition 6(i), if reading completeness is dropped in Theorem 2, the structure is a dense substructure of exactly one entry. The rational unit quaternions are an example for $n=5$.

## 9. Relation to machine-checked results

The library [trureturing](https://github.com/the-omega-institute/trureturing/tree/5529badad6e3d832099e228b824b3e9f517ae448) contains Lean proofs of the following parts.

- The group structure of Section 2: [`tri_eq_mul_inv_mul`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonGroup.lean#L83) and [`noncommutative_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonGroup.lean#L100).
- The algebraic core of formula (4), for an arbitrary group: a positive semidefinite class function of finite rank is a positive combination of characters of finitely many inequivalent irreducible unitary representations, and the rank is $\sum d_\sigma^2$. See [`exists_sum_character_of_finiteDimensional`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/FiniteGroups/GroupAlgebra/PositiveDefiniteClassFunction.lean#L408) and [`finrank_span_sum_character_kernel`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/FiniteGroups/GroupAlgebra/CharacterKernelRank.lean#L173).
- The bound $n\ge5$ in Theorem 1(ii): [`five_le_of_hasFeatureRank`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonRankFive.lean#L576).
- The case $n=5$ of Theorem 2: [`exists_unitQuaternion_equiv`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/TernaryComparisonIsomorphism.lean#L111).
- The rank 10 of the model $SO(3)$ with $\langle x,y\rangle^2$: [`projectiveModel_featureRank_ten`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/ProjectiveQuaternionModel.lean#L340).
- The maximality theorem for copies of $\operatorname{Sp}(1)$ that preserve transfer and reading, with the sharp bound 8: [`forall_bijective_iff_le_eight`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/QuaternionModelMaximality.lean#L521).
- The case of rank at most 5 for copies of $\operatorname{Sp}(1)$ that preserve the reading only, with the conclusion that the copy is everything: [`bijective_of_hasFeatureRank_five_of_kappa`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/QuaternionModelMaximality.lean#L342).

The rest of this note is not machine-checked: the gap at ranks 6 and 8 and the full spectrum, the lists for $n=7$ and $n=9$, the uniqueness for $n=10$, Corollary 3, and Theorem 4 and Proposition 5 beyond the cases just listed. These are written proofs.

## 10. Literature and what is new

- Transfers $[x,y,z]$ with the three identities of Section 2 are heaps. They go back to H. Prüfer, *Theorie der Abelschen Gruppen I*, Math. Z. 20 (1924), 165–187, [doi:10.1007/BF01188079](https://doi.org/10.1007/BF01188079), and to R. Baer, *Zur Einführung des Scharbegriffs*, J. reine angew. Math. 160 (1929), 199–207, [doi:10.1515/crll.1929.160.199](https://doi.org/10.1515/crll.1929.160.199).
- Formula (4) is the theorem of Peter and Weyl for finite-dimensional spaces of functions that are invariant on both sides. All facts on compact groups used in Sections 6 to 8 are in T. Bröcker and T. tom Dieck, *Representations of Compact Lie Groups*, Springer 1985, [doi:10.1007/978-3-662-12918-0](https://doi.org/10.1007/978-3-662-12918-0). Given (4), Theorem 1 is short arithmetic, and Theorem 2 is a routine classification of groups with small irreducible representations.
- Section 39.1 of the book contains a related minimization, in the remark "How many three-dimensional cells do independent central flips determine?". It prescribes $k$ independent central elements of order 2 in the closure of the commutator subgroup. The least rank is then $4k+1$, and equality forces $SU(2)^k$ with a weighted sum of the readings of the factors. For $k=2$ this is the family 9β. The remark also gives readings on $SU(2)\times(S^1)^{k-1}$ of rank $2k+3$, among them ranks 7 and 9. Theorems 1 and 2 make no assumption on central elements.
- Step 4 is the classical link between linear families of orthogonal matrices and Clifford modules: A. Hurwitz, *Über die Komposition der quadratischen Formen von beliebig vielen Variablen*, Nachr. Ges. Wiss. Göttingen (1898), 309–316, reprinted in *Mathematische Werke*, [doi:10.1007/978-3-0348-4160-3_39](https://doi.org/10.1007/978-3-0348-4160-3_39), and J. Radon, *Lineare Scharen orthogonaler Matrizen*, Abh. Math. Sem. Univ. Hamburg 1 (1922), 1–14, [doi:10.1007/BF02940576](https://doi.org/10.1007/BF02940576).

Apart from these overlaps, no source was found that states Theorem 1, 2 or 4 in this form. The search was short, and no claim of priority is made. Theorem 4 is the least routine of the three, because it starts from distances alone and assumes neither a group homomorphism nor a topology.

**Not covered.** Structures of infinite rank, structures that are not chain connected (apart from Theorem 4), and lists above rank 10. The physical reading of "no exterior" in Section 39.4 rests on further postulates of the book, and this note does not address them.

## 11. Finite checks

The program [ternary-comparison-rank-spectrum.py](ternary-comparison-rank-spectrum.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/ternary-comparison-rank-spectrum.py
```

It prints one line per check and ends with `80 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about one second of processor time.

All arithmetic is exact, with integers and fractions. Sample points are rational points of the circle and of $S^2$ and $S^3$, from a generator with a fixed seed.

| Statement | Range checked |
| --- | --- |
| Theorem 1, sums of the parts 2, $d^2$, $2d^2$ | all $n\le400$ |
| Theorem 2, decompositions of $n-1$ | $n=4,\dots,10$ |
| rank, symmetry, invariance and range of the readings in Theorem 1(iii) | $SU(2)\times T^k$ and $SO(3)\times T^k$ for $k\le4$, $T^k$ for $1\le k\le5$; rank from $n+6$ sample points |
| the entries of Theorem 2 with an explicit zero | $n=5$, 7 and 10; 9α; 9β with weights $\frac13,\frac16$; 9γ; 9δ with $(a,b)=(1,3)$ and $(1,2)$ |
| rank as a sum of squares with several representations | $SU(2)$ with dimensions $(1,2,3)$, $(1,2,4)$, $(1,2,3,4)$ |
| Corollary 3 | rank for $c=\frac15$ and $\frac9{10}$ over $SU(2)$ |
| the examples $S_3$ and $S_3\times\mathbb Z/3$ | all pairs and all translations |
| Theorem 4, Step 7, factorization $g=xy$ | 200 rational points |
| Theorem 4, Step 8 | the Gram determinant of $\hat m$, $\psi$, $\psi'$ equals $\frac12(4-16\lvert b\rvert^2)^4$ for 40 rational $b$ |
| Theorem 4, Parts 2 and 3 | reflections $q\mapsto-u\bar qu$, 100 samples; isometries of $S^3$ with determinant $1$ and $-1$, 100 samples each |
| the space $W_1$ of Step 5 in $\operatorname{Sp}(1)^2$ | dimension 4 for the copies $(x,x)$ and $(x,\bar x)$ of a 2-sphere, dimension 8 for the copy $(x,\bar x)$ of the 3-sphere |
| Proposition 5 | all examples, on samples |

The computed ranks are lower bounds for the exact rank. They agree with the upper bounds, which come from the explicit features. The samples test the formulas and do not prove them. In particular, no computation shows that the list in Theorem 2 is complete or that Theorem 4 holds for all structures of rank at most 8. These statements rest on the proofs above.
