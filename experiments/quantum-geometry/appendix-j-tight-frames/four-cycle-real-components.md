# Real components and rational anchors on the twenty-four four-cycle bases

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-rational-table`, the paragraph on the real component of the anchor, and the sentences of the statement: of the $24$ choices of four-cycle, scale and sign, two admit no feasible real anchor, nine have feasible real arcs without rational anchors, rational anchors are dense on the feasible arcs of ten, and each of the remaining three has a rational anchor on its feasible arc exactly when its elliptic base has rank four.

## 1. Setting

The notation is that of [rational-four-cycle-tables.md](rational-four-cycle-tables.md). For the missing edges $1j$ and its opposite ($j=2,3,4$), scale $r\in\{1,\tfrac{772}{675},\tfrac43,\tfrac{773}{507}\}$ and sign $s$, the unit Gram matrix of the four anchors has cross block $\sqrt r\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ with $d$ multiplied by $s$, and its entries $x,y$ on the missing edges satisfy $F(x,y)=0$, where $F$ is the rank condition. Its discriminant in $y$ is $4D_1D_2$ with
$$D_1=1-x^2-r(a^2+c^2)+2racx,\qquad D_2=1-x^2-r(b^2+d^2)+2rbdx,$$
and $D_1/r$, $D_2/r$ are the Gram determinants of anchors $1,j$ with one anchor of the other pair. The quartic $D_1D_2$ is squarefree, so $F=0$ is birational to the genus-one curve $C:w^2=D_1D_2$.

A real anchor is *feasible* when the metric $Q$ of the first three scaled anchors and the residual $D=\tfrac73Q^{-1}-\operatorname{diag}(1,1,r)-r\,vv^{\mathsf T}$, $v=Q^{-1}(b,d,y/r)^{\mathsf T}$, are positive definite. Positivity of $Q$ means $|x|<1$ and $D_1>0$, and then $D_2\ge0$ because $D_1D_2=w^2$. Each $D_i$ is positive on an open interval $I_i$ and negative outside its closure, so the quartic is nonnegative exactly on the closure of $I_1\cap I_2$ and outside $I_1\cup I_2$, where both factors are negative. On a branch with feasible anchors $I_1\cap I_2$ is nonempty, the quartic has four real roots $e_1<e_2<e_3<e_4$, the feasible anchors lie over $[e_2,e_3]$, the closure of $I_1\cap I_2$, and the part of $C(\mathbb R)$ over $[e_2,e_3]$ is a bounded oval. The quartic has leading coefficient $1$, and the unbounded component of $C(\mathbb R)$ contains the two points over $x=\infty$. The set of feasible anchors is an open subset of the oval, the *feasible arc*.

## 2. The two branches without feasible anchors

For $j=2$, $r=\tfrac{773}{507}$ and either sign, the third anchor has squared readings $1$, $ra^2$ and $rc^2$ with itself and with anchors $1$ and $2$. Their sum exceeds $\tfrac73$, the sum of every row of the squared unit Gram table. So no real table exists.

## 3. Feasible arcs

On each of the other $22$ branches the program finds a rational $x_0\in(e_2,e_3)$ with $|x_0|<1$ and a root $y_0\in\mathbb Q(\sqrt{D_1D_2(x_0)})$ of $F(x_0,y)=0$ at which $Q$ and $D$ are positive definite. The leading principal minors are elements $u+v\sqrt\Delta$ of a real quadratic field, and their signs are decided exactly by comparing $u^2$ with $v^2\Delta$. So each of these branches has a nonempty feasible arc.

## 4. Components and the Kummer map

Let $E$ be the minimal model of the Jacobian of $C$, computed by `ellfromeqn`. The curve $C$ has six rational points, two over each of $x=1$, $x=-1$ and $x=\infty$, because $D_1D_2(\pm1)=r^2(a\mp c)^2(b\mp d)^2$ is a nonzero square and the leading coefficient is $1$. So $C\cong E$ over $\mathbb Q$, and on every branch $E(\mathbb Q)_{\rm tors}$ has order $2$, so $E$ has positive rank.

$E(\mathbb R)$ has two components, the identity component and a bounded one, the *egg*. Choose an isomorphism $\psi:C\to E$. If $\psi$ maps the unbounded component of $C$ to the identity component, then the oval goes to the egg, and $C(\mathbb Q)$ meets the oval exactly when $E(\mathbb Q)$ meets the egg. Otherwise the image of a rational point at infinity lies on the egg, and both statements hold. In either case:

> $C(\mathbb Q)$ meets the oval if and only if $E(\mathbb Q)$ meets the egg.

If $P\in C(\mathbb Q)$ lies on the oval and $R\in E(\mathbb Q)$ has infinite order, the points $P+2nR$ lie on the oval and are dense in it, because $2R$ generates a dense subgroup of the identity component. They then meet the open feasible arc in a dense set.

Write $E:y^2=f(X)$ after completing the square, with real roots $\epsilon_1<\epsilon_2<\epsilon_3$ of $f$. A point lies on the egg exactly when $X<\epsilon_3$, and the program decides this with a Sturm count. The Kummer map $E(\mathbb R)/2E(\mathbb R)\to(\mathbb R^\times/\mathbb R^{\times2})^3$, $P\mapsto(\operatorname{sign}(X-\epsilon_i))_i$, is $(+,+,+)$ on the identity component and has two negative signs on the egg. Since $E(\mathbb R)/2E(\mathbb R)$ has order two, $E(\mathbb Q)$ meets the egg if and only if the image of $E(\mathbb Q)/2E(\mathbb Q)$ in $E(\mathbb R)/2E(\mathbb R)$ is nonzero. This image lies in the image $V$ of the $2$-Selmer group of $4$-coverings, $E(\mathbb Q)/2E(\mathbb Q)\subseteq V\subseteq\operatorname{Sel}_2(E)$. Here $V$ is the kernel of the Cassels–Tate pairing on $\operatorname{Sel}_2(E)$.

PARI/GP `ellrank` returns $[r_1,r_2,s,L]$. It computes the dimension $C$ of $\operatorname{Sel}_2(E)$, the dimension $T$ of $E(\mathbb Q)[2]$ and the rank $s$ of the Cassels–Tate pairing on $\operatorname{Sel}_2(E)$, and $r_2=C-T-s$. The documentation of version 2.15.4 says that these three quantities are computed exactly, and that of version 2.19.1 says unconditionally. So $\dim V=C-s=T+r_2$ and $\operatorname{rank}E(\mathbb Q)\le r_2$. Here $T=1$. The lower bound $r_1$ is not used: the source of `ellrank` adds one to the number of points found when the parity of $C-T$ requires it, which presupposes that the $2$-primary part of the Tate–Shafarevich group is finite.

## 5. The four types

The program checks each branch against the following table, where each cell lists the sign $+$ first.

| missing edge $1j$ | $r=1$ | $r=\tfrac{772}{675}$ | $r=\tfrac43$ | $r=\tfrac{773}{507}$ |
|---|---|---|---|---|
| $12$ | A, A | A, A | A, A | N, N |
| $13$ | A, A | R, R | C, R | C, R |
| $14$ | A, A | R, R | R, C | R, R |

- **N** (two branches): no feasible real anchor, Section 2.
- **A** (ten branches): the program checks an explicit rational point of $E$ on the egg. For $j=2$ it is the rational point of order two. So rational anchors are dense on the feasible arc.
- **R** (nine branches): $E(\mathbb Q)$ lies in the identity component, so no rational anchor is feasible. For six of them, $(3,\tfrac{772}{675},-)$, $(3,\tfrac43,-)$, $(4,\tfrac{772}{675},\pm)$ and $(4,\tfrac{773}{507},\pm)$, the program takes the basis of $\operatorname{Sel}_2(E)$ returned by `ell2cover`, of size $C$, maps a real point of each $2$-covering $y^2=R(x)$ to $E$ by the returned map $X=A(x)/y^2$ and finds it on the identity component, so the real image of $\operatorname{Sel}_2(E)$ is zero. For the other three, $(3,\tfrac{772}{675},+)$, $(3,\tfrac{773}{507},-)$ and $(4,\tfrac43,+)$, $r_2=3$, so $\dim E(\mathbb Q)/2E(\mathbb Q)\le4$. The program checks four explicit rational points, the point of order two and three others, all on the identity component. At good primes $p\le400$ no nonempty sum of them reduces into $2E(\mathbb F_p)$, so they are independent modulo $2E(\mathbb Q)$ and span $E(\mathbb Q)/2E(\mathbb Q)$.
- **C** (three branches): $(3,\tfrac43,+)$, $(3,\tfrac{773}{507},+)$ and $(4,\tfrac43,-)$ have $r_2=4$ and four explicit independent classes on the identity component, as for the last three R branches, so the rank is $3$ or $4$. If it is $3$, these classes span $E(\mathbb Q)/2E(\mathbb Q)$ and no rational point lies on the egg. If it is $4$, then $E(\mathbb Q)/2E(\mathbb Q)$ has dimension $5=\dim V$, so it equals $V$. The real image of $V$ is nonzero on all three branches: for $(3,\tfrac43,+)$, $s=0$ and $V=\operatorname{Sel}_2(E)$ has a covering whose real points map to the egg, and for the other two Section 6 computes the real signs of a basis of $V$. So on each C branch a rational anchor is feasible exactly when the rank is four, and then the rational anchors are dense on the feasible arc.

## 6. Real signs of the Cassels–Tate kernel

`ellrank` computes a basis of $V$ as the kernel of its matrix of Cassels–Tate pairings, and it computes the signs of the Selmer elements at the real places of the cubic algebra $\mathbb Q[X]/f$, but it returns neither. The patch [four-cycle-cassels-signs.patch](four-cycle-cassels-signs.patch) to `src/basemath/ellrank.c` of PARI 2.15.4 keeps the product of these two matrices and adds a function `ellcasselssigns(E)` returning $[\texttt{ellrank}(E),S]$. Here $S$ has one row per real place and one column per basis element of $V$, with entry $1$ for a negative sign. When every Selmer class comes from a point found by the search, the patch keeps the signs of the whole Selmer basis instead. The patch does not change the descent. The program checks that $S$ has $1+r_2=\dim V$ columns, each with zero or two negative signs, and that $S\ne0$ exactly on the A and C branches. This also confirms the R branches independently of Section 5.

## Programs

[four-cycle-real-components.gp](four-cycle-real-components.gp) (PARI/GP 2.15.4) checks Sections 2 to 5 and ends with `PASS 292 checks`. It runs in about ten seconds:
```sh
gp -q four-cycle-real-components.gp
```

[four-cycle-cassels-signs.sh](four-cycle-cassels-signs.sh) checks the SHA-256 digest of the PARI 2.15.4 source tarball (`c3545bfee0c6dfb40b77fb4bbabaf999d82e60069b9f6d28bcb6cf004c8c5c0f`, as listed in the Ubuntu source package `pari_2.15.4-2.1build1.dsc`), extracts `ellrank.c`, applies the patch, compiles a shared object against the installed headers and runs [four-cycle-cassels-signs.gp](four-cycle-cassels-signs.gp), which ends with `PASS 217 checks`:
```sh
sh four-cycle-cassels-signs.sh /path/to/pari_2.15.4.orig.tar.gz
```
Both were run with the Ubuntu 24.04 packages `pari-gp` and `libpari-dev` 2.15.4-2.1build1. The results rest on the exactness of $C$, $T$ and $s$ stated in the `ellrank` documentation (Section 4); nothing else is assumed.

First posted as a discussion comment on the book repository.
