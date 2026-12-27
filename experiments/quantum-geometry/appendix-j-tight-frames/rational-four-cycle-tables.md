# Rational tables that extend a four-cycle

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-rational-table`:

- Section 2: the two missing signed entries are rational (first paragraph of the proof);
- Section 3: recovery of a completing line from its four anchor readings, for all four scales and every anchor order;
- Section 4: at most one zero reading, and the genus-seven curve of a zero reading;
- Section 5: one sign orbit, $64$ Gram preimages and their common field;
- Section 6: the parity lemma at an odd prime and the genus-five covers that make the set of anchors finite.

## 1. Setting

The four anchors have squared length $7884$ in the metric $\operatorname{diag}(1,7,7)$ and are listed in [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md). $G_{ij}$ denotes their signed normalized inner products. A *branch* is a triple $(j,r,s)$: the missing edges are $1j$ and its opposite $kl$ with $k<l$, $r\in\{1,772/675,4/3,773/507\}$ is the spectral ratio, and $s=\pm1$ is the sign placed on $G_{jl}$. Put
$$a=G_{1k},\quad b=G_{1l},\quad c=G_{jk},\quad d=sG_{jl}.$$
We look for seven unit vectors $a_1,\dots,a_4,u_5,u_6,u_7$ of $\mathbb R^3$ with $\sum aa^{\mathsf T}+\sum uu^{\mathsf T}=\frac73I$ whose anchors have cross block $\sqrt r\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ and missing entries $x=\langle a_1,a_j\rangle$, $y=\langle a_k,a_l\rangle$. Every sign choice of the four cross entries can be brought to one of the two values of $s$ by reversing columns. The *table* consists of the squares of all pairwise inner products. It is *rational* if all of them are rational.

Dividing $a_k,a_l$ by $\sqrt r$ gives vectors $b_1,b_2,b_3,b_4$ in the order $1,j,k,l$ with Gram matrix
$$M=\begin{pmatrix}1&x&a&b\\x&1&c&d\\a&c&1/r&y/r\\b&d&y/r&1/r\end{pmatrix},\qquad W=\operatorname{diag}(1,1,r,r),\qquad \sum_i a_ia_i^{\mathsf T}=\sum_i W_{ii}b_ib_i^{\mathsf T}.$$
Put $N=a^2+b^2+c^2+d^2$, $A=ac+bd$, $B=ab+cd$, $C=ad+bc$. Since the vectors lie in $\mathbb R^3$, $\det M=0$, that is
$$F=(1-x^2)(1-y^2)-rN+2r(Ax+By-Cxy)+r^2(ad-bc)^2=0.$$
Its discriminant in $y$ is $4D_1D_2$ with $D_1=1-x^2-r(a^2+c^2)+2racx$ and $D_2=1-x^2-r(b^2+d^2)+2rbdx$; $D_1/r$ and $D_2/r$ are the Gram determinants of $b_1,b_2,b_3$ and $b_1,b_2,b_4$. The quartic $D_1D_2$ is squarefree on every branch, so $F=0$ is birational to the genus-one curve $E:w^2=D_1D_2$. Exchanging the two missing edges exchanges $x$ with $y$ and $b$ with $c$.

Let $T=\frac73I-\sum a_ia_i^{\mathsf T}=\sum uu^{\mathsf T}$. The nonzero eigenvalues of $\sum a_ia_i^{\mathsf T}$ have characteristic polynomial
$$h(z)=z^3-4z^2+(6-n)z-(4-2n+2t),\qquad n=x^2+y^2+rN,\quad t=r(Ax+By),$$
because $n$ is the sum of the squared off-diagonal entries of the unit Gram matrix and $t$ is the sum of its four triangle products. So $\operatorname{tr}T=3$, $\det T=h(\frac73)$ and $\det(T-I)=h(\frac43)$.

No two anchors are parallel: $x=\pm1$ would give $a^2=c^2$, and $y=\pm1$ would give $a^2=b^2$, which is false for the given entries. So $|x|,|y|<1$, and in particular $1-x^2\ne0$.

**Regularity.** For every branch the program checks that at a rational point $(x,y)$ of $F=0$ with $x\neq\pm1$ the following are nonzero: the four principal minors of order three of $M$; the three cross minors $ad-bc$, $xy-rbc$, $xy-rad$; and $h(\frac73)$, $h(\frac43)$, $\operatorname{disc}h$. Each quantity is a function on $E$; its norm to $\mathbb Q(x)$, cleared of factors $1-x^2$, is a nonzero polynomial without a rational root (the two order-three minors in $y$ and $ad-bc$ are tested directly). For the last three the norms have degrees $8,8,24$. The norm of $h(\frac73)$ is squarefree and prime to the norm of $\operatorname{disc}h$, to $1-x^2$ and to $D_1D_2$.

**Four readings determine a unit vector up to sign.** Assume all anchor triples are independent and all three cross minors are nonzero. If unit vectors $u,v$ have equal squared inner products with the four anchors, split the anchors into those with $\langle a,u\rangle=\langle a,v\rangle$ and those with $\langle a,u\rangle=-\langle a,v\rangle$. Then $u-v$ is orthogonal to the first group and $u+v$ to the second. A group containing three anchors spans, so $u=\pm v$. Otherwise the groups are pairs $\{a_1',a_2'\},\{a_3',a_4'\}$, and if $u\ne\pm v$ then $u-v$ and $u+v$ are nonzero multiples of $a_1'\times a_2'$ and $a_3'\times a_4'$. They are orthogonal since $|u|=|v|$, so $(a_1'\times a_2')\cdot(a_3'\times a_4')=0$, which is a cross minor. Contradiction. The argument is algebraic and holds over any field of characteristic other than two, for vectors of a common norm.

**Consequence.** Let $k_0$ be a field containing the Gram entries of the $b_i$ and the squared anchor readings of a unit vector $u$. In the coordinates $(\langle b_i,u\rangle)_{i\le3}$ the vector $u$ satisfies equations over $k_0$ (three squares, the norm, and the square of the fourth reading, up to the constant $r$). Its conjugates satisfy the same equations, so each conjugate is $\pm u$, and the line $[u]$ has coordinates in $k_0$ with respect to the basis $b_1,b_2,b_3$.

## 2. The missing entries are rational

**Proposition 1.** In a rational table $x,y\in\mathbb Q$.

*Proof.* $x^2,y^2$ are entries of the table. The program checks $ABC\ne0$ on every branch.

*Independent classes.* If $x$, $y$ and $xy$ are all irrational, then $1,x,y,xy$ are linearly independent over $\mathbb Q$, and $F=0$ gives $C=0$, a contradiction.

*Same class.* If $x,y$ are irrational and $xy$ is rational, write $y=\kappa x$ with $\kappa\in\mathbb Q$. The part of $F$ in $\mathbb Q\cdot x$ is $2r(A+B\kappa)x$, so $\kappa=-A/B$. Then $F$ is a quadratic polynomial in $x^2$, which has no rational root on any branch.

*Only $x$ irrational.* The part in $\mathbb Q\cdot x$ gives $y=A/C$, and then $F=0$ determines $x^2$. On no branch do $|y|\le1$ and $0<x^2\le1$ both hold.

*Only $y$ irrational.* Likewise $x=B/C$. The bounds hold exactly on the eight branches with $j=4$. There neither $y^2$ nor $ry^2$ is a rational square, so $L=\mathbb Q(\sqrt r,y)$ has an automorphism that fixes $\sqrt r$ and sends $y$ to $-y$. Take a completing vector $u$. Its line is defined over $L$ in the basis $a_1,a_2,a_3$ of unit anchors, by the consequence above (applied with $r$ absorbed in $\sqrt r\in L$; the hypotheses on triples and cross minors hold because they hold modulo $p$, see below). For a direction $\ell$ put
$$\Phi(\ell)=(\langle\ell,\ell\rangle:\langle\ell,a_1\rangle^2:\dots:\langle\ell,a_4\rangle^2)\in\mathbf P^4 .$$
Then $\Phi([u])$ is a rational point. The line $[u]$ lies on the cone $\ell^{\mathsf T}(q-D^{-1})\ell=0$, where $q$ is the Gram matrix of the basis and $D=\frac73q^{-1}-\sum a_ia_i^{\mathsf T}$, since the three completing columns $Z$ satisfy $ZZ^{\mathsf T}=D$ and hence $Z^{\mathsf T}D^{-1}Z=I$. Applying the automorphism, $\Phi([u])$ also lies on the image of the conjugate cone.

Let $p$ be a prime that splits completely in $L$ and at which $q$ and $D$ are invertible, all anchor triples are independent and the cross minors are nonzero. The five forms in $\Phi$ have no common zero modulo $p$, so $\Phi$ commutes with reduction, and the images over $\mathbb F_p$ of the two cones share a point. The program enumerates both cones and finds disjoint images, at $p=41,41,13,37$ for $s=+1$ and $p=31,29,37,37$ for $s=-1$, with $r$ in the order $1,772/675,4/3,773/507$. $\square$

So in a rational table the metric in the basis $b_1,b_2,b_3$ is rational, and by the consequence in Section 1 all seven lines are rational. Conversely, seven rational lines in a rational metric give a rational table, because a squared normalized inner product is a rational function of representatives.

## 3. Recovering a line from four readings

Fix real $x,y$ on a branch, not necessarily rational. Order the anchors as $p_1,p_2\mid p_3,p_4$ where $\{p_1,p_2\}$ and $\{p_3,p_4\}$ are the two pairs, and take $b_1,b_2,b_3$ as a basis; this requires $D_1\neq0$. The program checks that $D_1$ and $D_2$ are coprime, so $D_1\ne0$ or $D_2\neq0$, and in the second case one exchanges $p_3$ and $p_4$. All $24$ orders are tested, so either pair may come first.

Let $q$ be the Gram matrix of the basis, $v$ the fourth vector, $D=\frac73q^{-1}-\operatorname{diag}(1,1,r)-rvv^{\mathsf T}$. For a unit completing vector $u$ put $\mathsf T=quu^{\mathsf T}q$. This symmetric matrix satisfies the five linear equations given by $\mathsf T_{11},\mathsf T_{22},r\mathsf T_{33},r\,v^{\mathsf T}\mathsf Tv$ (the four readings) and $\operatorname{tr}(q^{-1}\mathsf T)=1$.

The homogeneous system forces zero diagonal, and its off-diagonal part $(\mathsf T_{12},\mathsf T_{13},\mathsf T_{23})$ is orthogonal to the off-diagonal parts of $q^{-1}$ and of $vv^{\mathsf T}$. With $\delta=\det q$, $\mathcal C=\operatorname{adj}q$ and $z=\mathcal C(b,d,y/r)^{\mathsf T}=\delta v$ these are proportional to $(\mathcal C_{12},\mathcal C_{13},\mathcal C_{23})$ and $(z_1z_2,z_1z_3,z_2z_3)$. Let $h=(h_1,h_2,h_3)$ be their cross product.

*All $h_i\ne0$.* The kernel is spanned by the matrix with off-diagonal part $h$, whose determinant is $2h_1h_2h_3\neq0$. Two rank-one solutions would differ by a multiple of it, but their difference has rank at most two. So the rank-one solution is unique, and it is fixed by every automorphism over the field of $x,y$ and the four readings. Concretely, if $\mathsf T_0$ is a particular solution and $\mathsf K$ spans the kernel, the solution is $\mathsf T_0+\lambda\mathsf K$, where $\lambda$ is a root of multiplicity at least two of the cubic $\det(\mathsf T_0+\lambda\mathsf K)$; a multiple root of a cubic lies in its field of coefficients in characteristic zero.

*Some $h_i=0$.* If $D$ is invertible, the completing columns satisfy $Z^{\mathsf T}D^{-1}Z=I$, which adds the linear equation $\operatorname{tr}(q^{-1}D^{-1}q^{-1}\mathsf T)=1$. On the matrix with off-diagonal part $h$ this form takes the value $2\bigl(h_1J_{12}+h_2J_{13}+h_3J_{23}\bigr)$ up to a nonzero factor, with $J=\mathcal C\operatorname{adj}(\delta^2D)\mathcal C$. Write $\ell_0$ for the bracket. If $\det D\neq0$ and $\ell_0\ne0$, then $h\neq0$, the kernel of the five equations is a line, and the sixth equation cuts it out. The six equations then determine $\mathsf T$ by linear algebra. The program verifies the premise for all $24\cdot4\cdot2=192$ choices of order, scale and sign: for each $i$, the norm of $h_i$ and the product of the norms of $\ell_0$ and $\det(\delta^2D)$ have no common root other than roots of $D_1$ and $x=\pm1$.

In both cases any nonzero column of $q^{-1}\mathsf T$ represents $[u]$, so $[u]$ is defined over the field generated by $x,y$ and its four readings.

**Eight readings.** Each row of the $7\times7$ table of squared unit inner products sums to $\frac73$. Given the readings of two completing lines against the anchors, the four anchor rows give those of the third. The rows of the completing lines then give the three pairwise sums of their mutual squared inner products, hence these numbers. So $\mathbb Q(x,y)$ and the eight readings generate the field of the whole table, which equals the field of the projective coordinates of the three lines.

## 4. Zero readings

**Proposition 2.** In a rational table no two anchors and no two completing lines are orthogonal, and at most one anchor–completion pair is orthogonal.

*Proof.* The given cross entries are nonzero. The program checks that no rational point with $|x|,|y|<1$ has $x=0$ or $y=0$. For completing lines, $Z^{\mathsf T}Z-I$ has zero diagonal, so its determinant is twice the product of the three mutual inner products; it equals $\det(T-I)=h(\frac43)\ne0$.

Suppose two anchor–completion pairs are orthogonal. Write $U=\frac73M-MWM$, so $U_{ik}=\langle b_i,Tb_k\rangle$.

1. *Same anchor $b_i$.* Then $Tb_i=\langle u,b_i\rangle u$ for the third completing vector $u$, so $b_i^{\mathsf T}(T^2-T)b_i=0$. This number is the diagonal entry of $\frac43U-MWU$.
2. *Same completing vector $u$, anchors $b_i,b_k$.* From $Z^{\mathsf T}T^{-1}Z=I$, $u^{\mathsf T}T^{-1}u=1=u^{\mathsf T}u$. With $u\parallel b_i\times b_k$ and $S=[b_i,b_k]$ the adjugate identity gives $\det(S^{\mathsf T}TS)=\det T\,\det(S^{\mathsf T}S)$, that is $U_{ii}U_{kk}-U_{ik}^2=h(\frac73)(M_{ii}M_{kk}-M_{ik}^2)$.
3. *Neither in common: $u\perp b_i$, $u'\perp b_k$.* Take a third anchor $b_m$ and describe a vector by its readings $(\langle b_i,\cdot\rangle,\langle b_k,\cdot\rangle,\langle b_m,\cdot\rangle)$. Let $Q'$ and $D'$ be the $3\times3$ blocks of $M$ and $U$ on $i,k,m$. In reading coordinates the metric is $Q'^{-1}$ and the form $T^{-1}$ is $D'^{-1}$. Put $H=\operatorname{adj}D'$ and $K=\det(D')\operatorname{adj}Q'-\det(Q')\operatorname{adj}D'$; both $u$ and $u'$ are zeros of $K$ and they are $H$-orthogonal. Write $u=(0,m_1,m_2)$. Then $u'=(p,0,s)$ satisfies $p(H_{12}m_1+H_{13}m_2)+s(H_{23}m_1+H_{33}m_2)=0$, so $(p,s)$ is proportional to $\bigl(H_{23}m_1+H_{33}m_2,\,-H_{12}m_1-H_{13}m_2\bigr)=\mathcal B(m_1,m_2)^{\mathsf T}$ (if this vector vanishes, the next form vanishes as well). So the binary quadratic forms $K_{\{2,3\}}$ and $\mathcal B^{\mathsf T}K_{\{1,3\}}\mathcal B$ have a common zero, and their resultant vanishes.

For every branch and every choice of anchors ($4$, $6$ and $6$ choices) the program computes the norm of the corresponding function on $E$ and finds no rational root in $|x|<1$. $\square$

So the $49$ directed entries on the seven slots contain $47$ or $49$ positive ones.

**The curve of one zero reading.** Let $x$ be the missing entry of the first pair and let the marked anchor $b_i$ lie in the second pair (exchange the pairs if necessary). Ask for a rational line $\ell\perp b_i$ on the cone $K=q-D^{-1}$. As operators $K=q(I-T^{-1})$, and the discriminant of $K$ on the plane $b_i^{\perp}$ has the class of $-\,b_i^{\mathsf T}q\operatorname{adj}(I-T^{-1})b_i\,\det q$. For eigenvalues $t_1,t_2,t_3$ of $T$ with sum $3$,
$$(1-t_2^{-1})(1-t_3^{-1})=\frac{t_1(t_2t_3-t_2-t_3+1)}{t_1t_2t_3}=\frac{t_1^2-2t_1+\det T}{\det T},$$
so $\operatorname{adj}(I-T^{-1})=(T^2-2T+(\det T)I)/\det T$, and $\ell$ exists over a given extension exactly when
$$\delta_i=-\frac{f_i}{\det q\,\det T},\qquad f_i=b_i^{\mathsf T}\bigl(T^2-2T+(\det T)I\bigr)b_i$$
is a square there. The projective model of the double cover of $E$ defined by $\sqrt{\delta_i}$ has genus seven. Indeed choose $q$ to be the Gram matrix of $b_1,b_2,b_i$, so $\det q$ is $D_1/r$ or $D_2/r$. On $E$ its zeros are the branch points of $x$, hence double, and its poles over $x=\infty$ are double. The function $\det T=h(\frac73)$ has eight simple zeros (its norm is squarefree of degree $8$ and prime to $D_1D_2$ and $1-x^2$) and double poles at the four points where $x$ or $y$ is infinite: there $F=0$ gives $(x,y)=(\infty,\pm1),(\pm1,\infty)$, the infinite coordinate has a simple pole, and $h(\frac73)=-\frac13(x^2+y^2)+\dots$ with all other terms linear in $x,y$. The program finds that $f_i$ is a polynomial in $x$ alone, of degree two, with distinct roots, prime to $D_1D_2$, to $1-x^2$ and to the norm of $\det T$. So $f_i$ has four simple zeros on $E$ and double poles over $x=\infty$. The cover has $4+8=12$ branch points, and $2g-2=12$ gives $g=7$. This is checked for the $24\cdot2\cdot2=96$ choices of branch and marked anchor. By Faltings' theorem (G. Faltings, *Endlichkeitssätze für abelsche Varietäten über Zahlkörpern*, Invent. Math. 73 (1983), 349–366) each such curve has finitely many rational points.

## 5. One sign orbit and the common field

**Proposition 3.** A rational table with labelled slots and fixed $r$ determines its seven real lines up to one orthogonal transformation. It has exactly $64$ unit Gram matrices, which differ by column signs.

*Proof.* Reverse columns so that three edges of the four-cycle, a spanning tree, have their fixed signs. The remaining freedom is the sign $s$ and the signs of $x$ and $y$. If two choices occur for one table, there are $(t,\epsilon,\eta)\ne(1,1,1)$ in $\{\pm1\}^3$ with $F_s(x,y)=F_{ts}(\epsilon x,\eta y)=0$, where $x,y\in\mathbb Q$ are nonzero and $|x|,|y|<1$. For the $24\cdot7$ comparisons the program computes the norm of $F_{ts}(\epsilon x,\eta y)$ on the curve $F_s=0$, substitutes each of its rational roots with $0<|x|<1$, and finds no common rational $y\ne0$. So the anchor Gram matrix is unique up to column signs. Each completing line is then determined by its four readings (Section 1). The graph of nonzero inner products on the seven slots is connected: a component of $m<7$ slots would span an invariant subspace on which the frame operator is $\frac73I$, of dimension $\frac{3m}7\notin\mathbb Z$. So only the reversal of all seven columns fixes the Gram matrix, and the orbit has $2^7/2=64$ elements. $\square$

Choose rational representatives $v_5,v_6,v_7$ of the completing lines and put $d_m=v_m^{\mathsf T}qv_m$. Every unit Gram entry lies in $\mathbb Q(\sqrt r,\sqrt{d_5},\sqrt{d_6},\sqrt{d_7})$. Conversely this field is generated by the entries: a known cross edge is a nonzero rational multiple of $\sqrt r$, and each completing line has a nonzero inner product with $b_1$ or $b_2$ (otherwise there are two zero readings), which is a rational multiple of $1/\sqrt{d_m}$. So the degree is at most $8$ for $r=1$ and at most $16$ for the other ratios.

## 6. Finitely many anchors

**Lemma 4.** Let $O$ be a discrete valuation ring with residue characteristic not two. Let $q$ be a unimodular symmetric $3\times3$ matrix and $D$ a symmetric integral one with $\det D\neq0$, whose reduction has rank two. Suppose there are three nonzero vectors, pairwise orthogonal for $H=D^{-1}$, with $q(\ell)=H(\ell)$. If $v(\det D)$ is odd, then the reduction of $Dq$ has characteristic polynomial $z(z-\lambda)^2$ for some $\lambda$.

*Proof.* An integral congruence brings $D$ to $D_2\perp[e]$ with $D_2$ unimodular and $v(e)=2m+1$; $q$ changes accordingly and $Dq$ is replaced by a similar matrix. Scale each vector to be primitive, $\ell=(w,z)$. From $q(\ell)=w^{\mathsf T}D_2^{-1}w+z^2/e$ we get $z^2/e\in O$, so $v(z)\ge m+1$. Hence $z$, $z^2/e$ and all products $zz'/e$ reduce to zero. The reductions $\bar w$ are three nonzero vectors in a plane, pairwise orthogonal for the nondegenerate form $H_2=\bar D_2^{-1}$, with $q_2(\bar w)=H_2(\bar w)$ where $q_2$ is the upper block of $\bar q$. If one of them is not isotropic, the other two lie in its orthogonal line, which is not isotropic, so they are not orthogonal to each other. So all are isotropic. Then both covectors $H_2\bar w$ and $q_2\bar w$ vanish on $\bar w$, and $H_2\bar w\ne0$, so $q_2\bar w=\lambda H_2\bar w$, that is $\bar D_2q_2\bar w=\lambda\bar w$. The operator $\bar D_2q_2$ is self-adjoint for $H_2$. Choose $w'$ with $H_2(\bar w,w')=1$; then $H_2(\bar D_2q_2w',\bar w)=\lambda$, so $\bar D_2q_2w'\in\lambda w'+\langle\bar w\rangle$ and $\lambda$ is a double eigenvalue. Finally $\bar D\bar q$ is block triangular with blocks $\bar D_2q_2$ and $0$. $\square$

**Proposition 5.** On each branch only finitely many rational $(x,y)$ admit three completing lines over every completion of $\mathbb Q$. In particular only finitely many rational anchors extend to a rational table.

*Proof.* Let $g=\det T=h(\frac73)$ on $E$. It has eight simple zeros and four double poles (Section 4). At its zeros $\det q\neq0$ and $\operatorname{disc}h\ne0$ by the coprimality checks of Section 1. Outside a finite set $\Sigma$ of primes these properties persist modulo $p$: $E$ has good reduction, the zeros stay simple, disjoint from the poles, from $\det q=0$ and from $\operatorname{disc}h=0$, and $p\nmid 6$ and $r$ is a unit. Let $P\in E(\mathbb Q)$ admit three completing lines over $\mathbb Q_p$, $p\notin\Sigma$. If $P$ reduces to neither a zero nor a pole, $v_p(g(P))=0$. If it reduces to a pole, $v_p(g(P))$ is $-2$ times an intersection number. If it reduces to a zero, take the basis $b_1,b_2,b_3$ or $b_1,b_2,b_4$: $q$ is unimodular, $D=Tq^{-1}$ is integral, and the reduction of $Dq=T$ has a simple eigenvalue zero and two further distinct eigenvalues. By Lemma 4 $v_p(\det D)=v_p(g(P))-v_p(\det q)$ is even. So $g(P)$ lies in one of finitely many square classes $d$, and $P$ lifts to a rational point of $z^2=g/d$. This double cover of $E$ branches at the eight zeros of $g$, so it has genus five, and Faltings' theorem applies. $\square$

The same proof shows more: if $v_p(g(P))$ is odd at some $p\notin\Sigma$, the three lines do not exist over $\mathbb Q_p$, whatever their real normalizations.

This note does not cover the finite-height search and the original anchor's direction obstruction that are mentioned in the same paragraph of the book.

## Program

[rational-four-cycle-tables.py](rational-four-cycle-tables.py) needs python-flint 0.9.0 for polynomial arithmetic over $\mathbb Q$ and uses [four_cycle.py](four_cycle.py) (functions on the curve $F=0$ as $(P+Q(1-x^2)y)/(1-x^2)^k$) and [seven_slot.py](seven_slot.py). Rational roots are read from the complete factorization over $\mathbb Q$.

```sh
python experiments/quantum-geometry/appendix-j-tight-frames/rational-four-cycle-tables.py
```

It takes a few seconds and ends with `PASS 396 checks`.

First posted as discussion comments on the book repository.
