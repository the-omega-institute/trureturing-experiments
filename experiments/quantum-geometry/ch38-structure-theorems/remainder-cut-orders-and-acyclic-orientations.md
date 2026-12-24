# Which orders of remainder cuts can be told apart

A cut along a direction removes from a vector its component in that direction and keeps the remainder. Chapter 38 of *Geometric Intuition for Quantum Computing* makes several such cuts one after the other. It notes that two cuts along orthogonal directions can be exchanged and that two oblique cuts cannot, and it reads oblique cuts as a queue in time. This note asks how much of the order can be recovered from the result. Let $n$ cuts be made along linearly independent directions. Then the operator "vector in, final remainder out" records, for every pair of non-orthogonal directions, which of the two came first, and it records nothing else. So the queue is in general only a partial order. Draw a graph in which two directions are joined if they are not orthogonal. The $n!$ orders give as many different operators as this graph has orientations without directed cycles. This number is 1 if all directions are orthogonal and $n!$ if no two are, and every graph occurs. A single pass through independent cuts reaches the common remainder, the part of the vector orthogonal to all directions, only if all directions are orthogonal.

Independence matters. The three directions $x$, $y$ and diagonal that the book uses in this section lie in one plane. Their graph has four acyclic orientations, but the six orders give only three operators, and four of the six orders do reach the common remainder in one pass. For dependent directions the note gives an exact criterion, a complete answer in the plane, and examples showing that neither the graph, nor the dimension of the span, nor the list of dependent subfamilies decides how many orders can be told apart.

The results for independent cuts and the exact criterion for dependent ones hold for cuts along subspaces, not only along lines. The complete answer in the plane is for lines. The note contains complete written proofs. A program checks finite cases in exact arithmetic.

## 1. The question

For a nonzero vector $d$ the book defines $P_d(v)=\frac{\langle v,d\rangle}{\langle d,d\rangle}d$ and the remainder $Q_d(v)=v-P_d(v)$. [Section 38.22.1](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s22-spacetime-as-quotient-remainder-crt-and-euclidean-clock.md#sec-ch38-22-1) uses the orthogonal directions $d_x=(1,0,0)$ and $d_y=(0,1,0)$, whose cuts commute. [Section 38.22.2](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch38-s22-spacetime-as-quotient-remainder-crt-and-euclidean-clock.md#sec-ch38-22-2) replaces $d_y$ by the diagonal $d_{\mathrm{diag}}=(1,1,0)$. On the vector $(2,2,3)$ the order "first $x$, then diagonal" gives $(-1,1,3)$, and the other order gives $(0,0,3)$. The section cites a theorem on the commutator of two projections onto lines. It then says, marked as a modelling choice, that cuts which do not commute line up in a causal queue.

This is a statement about two cuts. For $n$ cuts four questions follow.

1. Which orders give the same operator?
2. How many different operators do the $n!$ orders give?
3. Which orders reach the common remainder, the projection onto the vectors orthogonal to all directions, in a single pass?
4. Does it matter whether the directions are linearly independent?

## 2. Definitions

**Cuts.** Let $H$ be a real inner product space and $W_1,\dots,W_n$ nonzero subspaces of $H$. One of two standing assumptions holds:

- (F) every $W_i$ has finite dimension and $H$ is arbitrary, or
- (H) $H$ is a Hilbert space and every $W_i$ is closed.

The case of the book is $W_i=\mathbb Rd_i$ with $d_i\ne0$. In both cases $W_i$ is complete, so the orthogonal projection $P_i$ onto $W_i$ exists. It is linear, bounded and self-adjoint, $P_i^2=P_i$, its range is $W_i$ and its kernel is $W_i^\perp$. The *cut* along $W_i$ is $Q_i=I-P_i$. By Pythagoras $\lVert x\rVert^2=\lVert P_ix\rVert^2+\lVert Q_ix\rVert^2$.

**Orders.** An order is a permutation $s$ of $1,\dots,n$. The cut $s(1)$ is made first, and

$$
E_s=Q_{s(n)}\cdots Q_{s(2)}Q_{s(1)}.
$$

Say that $i$ is *before* $j$ in $s$ if $s^{-1}(i)\lt s^{-1}(j)$. The *reversed order* is $\bar s(k)=s(n+1-k)$.

**Graph and orientation.** $G$ is the graph with vertices $1,\dots,n$ in which $i\ne j$ are joined if $W_i$ is not orthogonal to $W_j$. For lines this means $\langle d_i,d_j\rangle\ne0$. The orientation $o(s)$ directs each edge $\lbrace i,j\rbrace$ from the earlier to the later cut: $i\to j$ if $i$ is before $j$ in $s$. A *source* is a vertex without incoming arrows and a *sink* is a vertex without outgoing arrows. An orientation is *acyclic* if it has no directed cycle. $a(G)$ is the number of acyclic orientations of $G$, and $\chi_G$ is its chromatic polynomial.

**Independence.** The $W_i$ are *independent* if $w_i\in W_i$ and $\sum_iw_i=0$ imply that all $w_i=0$. For lines this is linear independence of $d_1,\dots,d_n$.

**Common remainder.** $F=\bigcap_iW_i^\perp=(\sum_iW_i)^\perp$ and $P_F$ is the orthogonal projection onto $F$. It exists: under (H) $F$ is closed, and under (F) $P_F=I-P_S$ with the space $S=\sum_iW_i$ of finite dimension.

**The Gram operator and its triangular parts.** Let $\mathcal W=W_1\times\dots\times W_n$ with $\langle w,w'\rangle=\sum_i\langle w_i,w_i'\rangle$. It is a Hilbert space, since every $W_i$ is complete. Define

$$
V:\mathcal W\to H,\quad Vw=\sum_iw_i,\qquad V^\ast:H\to\mathcal W,\quad V^\ast x=(P_1x,\dots,P_nx).
$$

Both are bounded, and $V^\ast$ is the adjoint of $V$, because $\langle Vw,x\rangle=\sum_i\langle w_i,x\rangle=\sum_i\langle w_i,P_ix\rangle$. The operator $A=V^\ast V$ on $\mathcal W$ has the blocks $A_{kj}=P_k\vert_{W_j}:W_j\to W_k$. So $A_{kk}=I$, and for $k\ne j$ the block $A_{kj}$ is nonzero exactly if $k$ and $j$ are joined in $G$. For an order $s$ let $M_s:\mathcal W\to\mathcal W$ be the part of $A$ with the blocks

$$
(M_s)_{kj}=\begin{cases}A_{kj},&j=k\ \text{ or }\ j\text{ is before }k\text{ in }s,\\0,&\text{otherwise.}\end{cases}
$$

Blocks of $A$ at pairs that are not joined are 0. Hence $M_s$ depends only on the orientation $o(s)$: for $j\ne k$ its block at $(k,j)$ is $A_{kj}$ if $j\to k$ in $o(s)$, and 0 otherwise.

**Matrix form.** For computations choose a basis of each $W_i$ (under (F)), let $B_i$ be the matrix with these vectors as columns, and use coordinates with $V=[B_1\cdots B_n]$, the Gram matrix $A=V^{\mathsf T}V$, and $M_s$ the part of $A$ with the blocks $B_k^{\mathsf T}B_j$ for $j=k$ or $j$ before $k$. For lines $A=(\langle d_k,d_j\rangle)$. The formulas in Theorems 1, 2(a) and 4 hold in this form with $V^{\mathsf T}$ in place of $V^\ast$ (see the end of Section 4).

## 3. Results

**Theorem 1 (every configuration).** (a) $M_s$ is invertible and

$$
E_s=I-VM_s^{-1}V^\ast. \tag{1}
$$

(b) If $o(s)=o(t)$, then $E_s=E_t$. So the $n!$ orders give at most $a(G)$ different operators.

(c) If $i$ is a source of $o(s)$, then $E_s$ vanishes on $W_i$. If $i$ is a sink, the range of $E_s$ is orthogonal to $W_i$.

**Theorem 2 (independent cuts).** Let the $W_i$ be independent.

(a) $E_s$ determines $M_s$. Under (F), $A$ is invertible and $M_s^{-1}=A^{-1}V^\ast(I-E_s)VA^{-1}$. For an edge $\lbrace i,j\rbrace$ of $G$, $i$ was cut before $j$ if and only if $(M_s)_{ji}\ne0$.

(b) $E_s=E_t$ if and only if $o(s)=o(t)$. In words: two orders give different operators exactly if they cut some non-orthogonal pair in opposite orders.

(c) The $n!$ orders give exactly $a(G)=(-1)^n\chi_G(-1)$ operators. The orders that give the operator $E_s$ are the linear extensions of the partial order generated by $o(s)$, and any two of them are connected by exchanges of consecutive orthogonal cuts. The number of operators is 1 if the cuts are pairwise orthogonal, and $n!$ if no two of them are orthogonal.

(d) Every graph $G$ occurs. For a graph on $1,\dots,n$ with edge set $\mathcal E$ the vectors $d_i=e_i+\sum_{e\ni i}f_e$ in $\mathbb Q^{n+\lvert\mathcal E\rvert}$, with standard basis $e_1,\dots,e_n$, $(f_e)_{e\in\mathcal E}$, are linearly independent, and for $i\ne j$ the product $\langle d_i,d_j\rangle$ is 1 if $\lbrace i,j\rbrace\in\mathcal E$ and 0 otherwise.

(e) $E_s$ vanishes on $W_i$ if and only if $i$ is a source of $o(s)$. The range of $E_s$ is orthogonal to $W_i$ if and only if $i$ is a sink. So the operator shows which cuts could have been made first and which could have been made last.

**Theorem 3 (the common remainder in one pass).** (a) For every configuration, $E_s$ is idempotent if and only if $E_s=P_F$. If the $W_i$ are pairwise orthogonal, then $E_s=P_F$ for all $s$.

(b) For independent $W_i$ the following are equivalent: $E_s=P_F$; $E_s$ is self-adjoint; $E_s$ is idempotent; the $W_i$ are pairwise orthogonal. So either all $n!$ orders give $P_F$, or none does.

**Theorem 4 (dependent cuts, exact criterion).** Under (F), for every configuration, $E_s=E_t$ if and only if $AM_s^{-1}A=AM_t^{-1}A$. So the Gram matrix alone decides which orders give the same operator.

**Theorem 5 (lines in a plane).** Let $d_1,\dots,d_n$ be nonzero vectors whose span $S$ has dimension 2. Let $J$ be a rotation of $S$ by 90°, and let $h$ be the number of orders in which no two consecutive cuts are orthogonal, that is, the number of directed Hamiltonian paths of $G$.

(a) $E_s$ is the identity on $S^\perp$, and for $y\in S$

$$
E_sy=\kappa_s\langle u_{s(1)},y\rangle u_{s(n)},\qquad u_i=\frac{Jd_i}{\lVert d_i\rVert},\qquad
\kappa_s=\frac{\prod_{k=1}^{n-1}\langle d_{s(k+1)},d_{s(k)}\rangle}{\lVert d_{s(1)}\rVert\,\lVert d_{s(n)}\rVert\prod_{k=2}^{n-1}\lVert d_{s(k)}\rVert^2}. \tag{2}
$$

(b) $E_s=P_F$ if and only if two consecutive cuts are orthogonal. This happens for $n!-h$ orders.

(c) If no two of the $d_i$ are parallel and $n\le4$, the number of different operators is $h$ if $h=n!$ and $h+1$ if $h\lt n!$.

**Example (the three directions of the book).** For $d_x,d_y,d_{\mathrm{diag}}$ the graph is the path $x-\mathrm{diag}-y$, with $a(G)=4$. The six orders give exactly three operators:

| Orders | Operator |
| --- | --- |
| diagonal first or last (4 orders) | $(a,b,c)\mapsto(0,0,c)$, the common remainder |
| $x$, diagonal, $y$ | $(a,b,c)\mapsto(-\frac b2,0,c)$ |
| $y$, diagonal, $x$ | $(a,b,c)\mapsto(0,-\frac a2,c)$ |

So Theorem 2(b) and Theorem 3(b) both fail without independence. The two directions that the book compares, $d_x$ and $d_{\mathrm{diag}}$, are independent. They give two operators, $Q_{\mathrm{diag}}Q_x(a,b,c)=(-\frac b2,\frac b2,c)$ and $Q_xQ_{\mathrm{diag}}(a,b,c)=(0,\frac{b-a}2,c)$, and by Theorem 3 neither is the common remainder. The value $(0,0,3)$ that the book finds for "first diagonal, then $x$" agrees with the common remainder only because its test vector $(2,2,3)$ has $a=b$.

**Proposition 6 (what does not decide the number for dependent cuts).** The number of different operators is not a function of

(a) the graph $G$: the path on three vertices gives 4 for independent directions and 3 for the directions of the book;

(b) the graph and the dimension of the span: in the plane, with the complete graph on three vertices, $(1,0),(1,1),(1,2)$ give 6 and $(1,0),(2,0),(1,1)$ give 3;

(c) the graph and the list of all linearly dependent subfamilies: in the plane, with the complete graph on five vertices and no two directions parallel, $(3,-2),(3,-1),(5,-4),(3,-4),(1,-1)$ give $120=5!$, and $(0,1),(1,-4),(1,1),(1,-2),(4,-1)$ give at most 119.

The first families in (b) and (c) are dependent and still give $a(G)$ operators. So independence is sufficient for Theorem 2(b) and not necessary. The second family in (c) also shows that Theorem 5(c) does not extend to $n=5$. A computation finds exactly 112 operators for it.

**Proposition 7 (relaxed cuts and reflections).** Let $c_1,\dots,c_n$ be nonzero real numbers. Replace each $Q_i$ by $I-c_iP_i$ and call the products $E_s$ again. For $c_i=2$ these maps are orthogonal reflections.

(a) Formula (1) holds if the diagonal blocks $I$ of $M_s$ are replaced by $c_i^{-1}I$. Theorem 1(b) holds for every configuration. For independent $W_i$, $E_s$ determines $M_s$, Theorem 2(b) and (c) hold, and $E_s$ is self-adjoint if and only if the $W_i$ are pairwise orthogonal.

(b) If all $c_i\notin\lbrace0,1\rbrace$, every $E_s$ is invertible. So $E_s$ vanishes on no $W_i$, its range is orthogonal to no $W_i$, and $E_s\ne P_F$, whatever the graph is. The statements of Theorems 1(c), 2(e) and 3 on sources, sinks, idempotents and $P_F$ are therefore made only for $c_i=1$.

(c) Let $U$ be a real vector space with basis $d_1,\dots,d_n$, let $\beta$ be a symmetric bilinear form on $U$ with $\beta(d_i,d_i)\ne0$ for all $i$, and let $T_ix=x-c_i\frac{\beta(d_i,x)}{\beta(d_i,d_i)}d_i$. Join $i$ and $j$ if $\beta(d_i,d_j)\ne0$. If $\beta$ is nondegenerate, the products of $T_1,\dots,T_n$, each used once, agree for two orders exactly if the orders induce the same orientation, and there are $a(G)$ of them. The form need not be positive. Nondegeneracy cannot be dropped: if $n=3$ and $\beta(d_i,d_j)=1$ for all $i,j$, there are only 3 products for $c_i=2$ and only 3 for $c_i=1$, while $a(G)=6$.

## 4. Proof of Theorem 1

**(a)** Write $M_s=I+N$ on $\mathcal W$. The $k$-th component of $Nw$ is $\sum_jP_kw_j$, summed over the $j$ before $k$. We claim: if $s^{-1}(k)\le m$, then the $k$-th component of $N^mw$ is 0. For $m=1$ the sum is empty, because $k$ is cut first. For $m\gt1$ the $k$-th component of $N^mw$ is a sum of terms $P_k(N^{m-1}w)_j$ with $s^{-1}(j)\le m-1$, and these vanish by induction. With $m=n$ we get $N^n=0$. So $M_s$ has the bounded inverse $\sum_{m\lt n}(-N)^m$.

Fix $x\in H$ and put $x_0=x$, $x_k=Q_{s(k)}x_{k-1}$. Then $x_n=E_sx$. Let $w\in\mathcal W$ be the vector of all removed components, $w_{s(k)}=P_{s(k)}x_{k-1}$. Since $x_k=x_{k-1}-w_{s(k)}$, we have $x_{k-1}=x-\sum_{m\lt k}w_{s(m)}$ and $E_sx=x-Vw$. Apply $P_{s(k)}$ to the first equation and write $i=s(k)$:

$$
w_i+\sum_{j\text{ before }i}P_iw_j=P_ix .
$$

This is the $i$-th component of $M_sw=V^\ast x$. So $w=M_s^{-1}V^\ast x$ and $E_sx=x-VM_s^{-1}V^\ast x$. ∎

**(b)** $M_s$ depends only on $o(s)$, so (1) gives $E_s=E_t$ if $o(s)=o(t)$. Every $o(s)$ is acyclic, because along a directed cycle the position in $s$ would increase all the way round. ∎

**(c)** Let $i$ be a source of $o(s)$. Let $t$ be the order that puts $i$ first and leaves the other cuts in the order of $s$. In both orders the edges at $i$ point away from $i$, and all other edges keep their direction. So $o(t)=o(s)$ and $E_s=E_t=(\cdots)Q_i$, which vanishes on $W_i$. If $i$ is a sink, let $t$ put $i$ last. Then $E_s=E_t=Q_i(\cdots)$ has its range in $W_i^\perp$. ∎

**Matrix form.** Let $B_i$ be matrices of arbitrary bases as in Section 2, and write $w_i=B_i\gamma_i$. The vector $P_ix_{k-1}$ is characterised by $B_i^{\mathsf T}B_i\gamma_i=B_i^{\mathsf T}x_{k-1}$. So $\sum_{j\text{ before or equal to }i}B_i^{\mathsf T}B_j\gamma_j=B_i^{\mathsf T}x$. The coefficient matrix is block triangular in the order $s$, with the invertible diagonal blocks $B_i^{\mathsf T}B_i$. This is (1) in matrix form. The other two formulas follow from it by the same steps as in Sections 5 and 7. ∎

Solving a triangular system step by step is the Gauss–Seidel method. Formula (1) says that one pass of cuts is one Gauss–Seidel step for the Gram matrix. This is classical (Section 10).

## 5. Proof of Theorem 2

**(a)** Let $E_s=E_t$ and put $D=M_s^{-1}-M_t^{-1}$, a bounded operator on $\mathcal W$. By (1), $VDV^\ast=0$. Independence says that $V$ is injective, so $DV^\ast=0$. The range of $V^\ast$ is dense in $\mathcal W$: if $w$ is orthogonal to it, then $\langle Vw,x\rangle=\langle w,V^\ast x\rangle=0$ for all $x\in H$, so $Vw=0$ and $w=0$, and in a Hilbert space a subspace whose orthogonal complement is 0 is dense. Hence $D=0$ and $M_s=M_t$. So $E_s$ determines $M_s$.

Under (F) the space $\mathcal W$ has finite dimension, and $\langle Aw,w\rangle=\lVert Vw\rVert^2$ shows that $A$ is injective, hence invertible. Multiplying $I-E_s=VM_s^{-1}V^\ast$ by $V^\ast$ from the left and $V$ from the right gives $V^\ast(I-E_s)V=AM_s^{-1}A$, which is the stated formula.

For an edge $\lbrace i,j\rbrace$ the block $A_{ji}$ is nonzero. So $(M_s)_{ji}\ne0$ if and only if $i$ is before $j$ in $s$. ∎

**(b)** If $E_s=E_t$, then $M_s=M_t$ by (a), and the last statement of (a) gives $o(s)=o(t)$. The converse is Theorem 1(b). ∎

**(c)** Three facts about orientations are needed.

*Every acyclic orientation $O$ is some $o(s)$, and $o(t)=O$ exactly for the linear extensions $t$ of the partial order generated by $O$.* A finite acyclic orientation has a source, since otherwise one could follow arrows backwards for ever and some vertex would repeat, which gives a directed cycle. Cut a source first, delete it, and continue. In the resulting order every arrow points from the earlier to the later cut. The second statement holds because $o(t)=O$ means that $t$ respects every arrow of $O$, and then it respects their transitive closure.

*If $o(s)=o(t)$, then $s$ can be changed into $t$ by exchanges of consecutive cuts that are not joined in $G$.* Let $i=t(1)$. A cut $j$ that is before $i$ in $s$ is not joined to $i$, since the edge would point to $i$ in $o(s)$ and away from $i$ in $o(t)$. So $i$ can be moved to the front of $s$ by exchanges with such cuts, and these do not change the orientation. Now both orders begin with $i$. Continue with the remaining cuts.

*Stanley's theorem: $a(G)=(-1)^n\chi_G(-1)$.* Here is a short proof. Put $b(G)=(-1)^n\chi_G(-1)$. For a graph without edges $\chi_G(k)=k^n$ and $a(G)=b(G)=1$. Let $e=\lbrace u,v\rbrace$ be an edge, $G\setminus e$ the graph without $e$, and $G/e$ the graph in which $u$ and $v$ are merged to one vertex $z$ and double edges are replaced by single ones. The known recursion $\chi_G=\chi_{G\setminus e}-\chi_{G/e}$ (a colouring of $G\setminus e$ gives $u$ and $v$ either different colours or the same colour) yields $b(G)=b(G\setminus e)+b(G/e)$, since $G/e$ has $n-1$ vertices. We show the same recursion for $a$. Let $O$ be an acyclic orientation of $G\setminus e$. Adding $u\to v$ creates a directed cycle exactly if $O$ has a directed path from $v$ to $u$, and similarly for $v\to u$. Both paths cannot exist, since together they would contain a directed cycle. So $O$ extends to $e$ in two ways if $O$ has no directed path between $u$ and $v$ in either direction, and in one way otherwise. Every acyclic orientation of $G$ arises in this way, so $a(G)$ is $a(G\setminus e)$ plus the number of $O$ of the first kind. It remains to see that these $O$ correspond to the acyclic orientations $O'$ of $G/e$.

- Let $O$ be of the first kind. If a vertex $w$ is joined to both $u$ and $v$, both edges have the same direction with respect to $w$, because otherwise $u\to w\to v$ or $v\to w\to u$ would be a path. So $O$ induces an orientation $O'$ of $G/e$. A directed cycle of $O'$ that avoids $z$ is a directed cycle of $O$. One through $z$ comes from a directed path of $O$ that starts at $u$ or $v$ and ends at $u$ or $v$. That is a directed cycle or a path between $u$ and $v$. Neither exists, so $O'$ is acyclic.
- Conversely $O'$ determines $O$ by giving the edges $\lbrace u,w\rbrace$ and $\lbrace v,w\rbrace$ the direction of $\lbrace z,w\rbrace$. A directed cycle of $O$, or a directed path between $u$ and $v$, becomes a closed directed walk of positive length in $O'$, which contains a directed cycle. So if $O'$ is acyclic, $O$ is acyclic and of the first kind.

So $a(G)=a(G\setminus e)+a(G/e)$. Both graphs have fewer edges than $G$, and by induction on the number of edges $a(G)=b(G)$.

Now (b) and the first fact show that the operators correspond to the acyclic orientations and that the orders giving $E_s$ are the stated linear extensions. The second fact connects them. If $G$ has no edges, there is one orientation. If $G$ is complete, an order is determined by the directions of all pairs, so the $n!$ orders have different orientations. ∎

**(d)** The coordinate of $\sum_ic_id_i$ at $e_i$ is $c_i$, so the $d_i$ are independent. For $i\ne j$ the product $\langle d_i,d_j\rangle$ counts the edges that contain both $i$ and $j$. ∎

**(e)** One direction is Theorem 1(c). Let $E_s$ vanish on $W_i$. For $u\in W_i$ let $\iota u\in\mathcal W$ have $i$-th component $u$ and all others 0. Then $u=V\iota u$ and $V^\ast u=A\iota u$, so (1) gives $0=E_su=V(\iota u-M_s^{-1}A\iota u)$. Since $V$ is injective, $M_s\iota u=A\iota u$. So for each $k\ne i$ the blocks $(M_s)_{ki}$ and $A_{ki}$ agree. For a neighbour $k$ of $i$ this block is nonzero, hence $i$ is before $k$. So $i$ is a source.

The range of $E_s$ is orthogonal to $W_i$ if and only if the adjoint of $E_s$ vanishes on $W_i$. The adjoint is $Q_{s(1)}\cdots Q_{s(n)}=E_{\bar s}$, and the sinks of $o(s)$ are the sources of $o(\bar s)$. ∎

## 6. Proof of Theorem 3

**Lemma 1.** For every configuration $E_s^\ast=E_{\bar s}$, $\lVert E_sx\rVert\le\lVert x\rVert$, and the fixed vectors of $E_s$ are the elements of $F$.

*Proof.* The first two statements hold because each $Q_i$ is self-adjoint and does not increase norms. Elements of $F$ are fixed by every $Q_i$. Let $E_sx=x$ with $x_k$ as in Section 4. Then $\lVert x\rVert=\lVert x_n\rVert\le\dots\le\lVert x_0\rVert=\lVert x\rVert$, so all these norms are equal. By Pythagoras $P_{s(k)}x_{k-1}=0$ and $x_k=x_{k-1}$ for every $k$. So all $x_k$ equal $x$ and all $P_ix=0$. ∎

**Lemma 2.** Let $T$ be linear with $T^2=T$ and $\lVert Tx\rVert\le\lVert x\rVert$ for all $x$. Then $T$ is the orthogonal projection onto the set of its fixed vectors.

*Proof.* Let $u=Tu$ and $Tv=0$. For real $\lambda$ we have $T(u+\lambda v)=u$, so $\lVert u\rVert^2\le\lVert u+\lambda v\rVert^2$, that is, $2\lambda\langle u,v\rangle+\lambda^2\lVert v\rVert^2\ge0$ for all $\lambda$. This forces $\langle u,v\rangle=0$. Every $x$ is $Tx+(x-Tx)$ with $Tx$ fixed and $T(x-Tx)=0$, and these two parts are orthogonal. ∎

**(a)** If $E_s$ is idempotent, Lemmas 1 and 2 show that it is the orthogonal projection onto $F$. The converse is clear. Let the $W_i$ be pairwise orthogonal. Then $P_iP_j=0$ for $i\ne j$, so $E_s=I-\sum_iP_i$ by multiplying out, and $\sum_iP_i$ is idempotent. So $E_s$ is idempotent and equals $P_F$. ∎

**(b)** $P_F$ is self-adjoint. Let $E_s$ be self-adjoint. Then $E_s=E_{\bar s}$ by Lemma 1, so $o(s)=o(\bar s)$ by Theorem 2(b). But $\bar s$ reverses every edge, so there are no edges, and the $W_i$ are pairwise orthogonal. By (a) this implies $E_s=P_F$, and $E_s=P_F$ is equivalent to idempotence. ∎

For independent $W_i$ "pairwise orthogonal" is the same as "pairwise commuting": if $P_iP_j=P_jP_i$, this product is the projection onto $W_i\cap W_j=0$. For dependent cuts self-adjointness is weaker than idempotence. If $d_1=d_3$ and $d_2$ is neither parallel nor orthogonal to $d_1$, then $Q_1Q_2Q_1$ is self-adjoint and not idempotent.

## 7. Proof of Theorem 4

If $E_s=E_t$, multiply $VM_s^{-1}V^\ast=VM_t^{-1}V^\ast$ by $V^\ast$ from the left and $V$ from the right.

Conversely let $T=E_t-E_s=V(M_s^{-1}-M_t^{-1})V^\ast$ and assume $V^\ast TV=0$. The range $S=\sum_iW_i$ of $V$ has finite dimension, so $H=S\oplus S^\perp$. For $x\in S^\perp$ we have $V^\ast x=0$ and $Tx=0$. For $x=Vw\in S$ and every $y=Vw'\in S$ we have $\langle y,Tx\rangle=\langle w',V^\ast TVw\rangle=0$. Since $Tx\in S$, we may take $y=Tx$ and get $Tx=0$. So $T=0$. ∎

## 8. Proofs for the plane and of Proposition 6

**Theorem 5(a).** Every $Q_i$ is the identity on $S^\perp$ and maps $S$ to itself. In the plane $S$ the vectors $d_i/\lVert d_i\rVert$ and $u_i$ form an orthonormal basis, so $Q_iy=\langle u_i,y\rangle u_i$ for $y\in S$. Composing these maps gives

$$
E_sy=\prod_{k=1}^{n-1}\langle u_{s(k+1)},u_{s(k)}\rangle\cdot\langle u_{s(1)},y\rangle u_{s(n)} .
$$

Since $J$ preserves inner products, $\langle u_i,u_j\rangle=\langle d_i,d_j\rangle/(\lVert d_i\rVert\lVert d_j\rVert)$, and (2) follows. ∎

**Theorem 5(b).** $F=S^\perp$, so $E_s=P_F$ if and only if $E_s$ vanishes on $S$, that is, $\kappa_s=0$. This holds exactly if one of the factors $\langle d_{s(k+1)},d_{s(k)}\rangle$ is 0. ∎

**Theorem 5(c).** By (b) all orders with $\kappa_s=0$ give the one operator $P_F$, and orders with $\kappa_s\ne0$ do not give it. We show that two different orders $s,t$ with $\kappa_s,\kappa_t\ne0$ give different operators. On $S$ the kernel of $E_s$ is $\mathbb Rd_{s(1)}$ and the range is $\mathbb Ru_{s(n)}$. Since no two $d_i$ are parallel, the operators differ if $s(1)\ne t(1)$ or $s(n)\ne t(n)$. Let both ends agree. For $n\le3$ this gives $s=t$. For $n=4$ let $s=(a,b,c,e)$ and $t=(a,c,b,e)$ and assume $\kappa_s=\kappa_t$. The denominators in (2) agree, and so does the factor $\langle d_b,d_c\rangle\ne0$. Write $d_i=\lVert d_i\rVert(\cos\psi_i,\sin\psi_i)$ in an orthonormal basis of $S$. After cancelling the norms,

$$
\cos(\psi_b-\psi_a)\cos(\psi_e-\psi_c)=\cos(\psi_c-\psi_a)\cos(\psi_e-\psi_b).
$$

Use $2\cos X\cos Y=\cos(X+Y)+\cos(X-Y)$ on both sides. The terms $\cos(X-Y)$ both equal $\cos(\psi_b+\psi_c-\psi_a-\psi_e)$. So $\cos X'=\cos Y'$ with $X'=\psi_b+\psi_e-\psi_a-\psi_c$ and $Y'=\psi_c+\psi_e-\psi_a-\psi_b$. This means that $X'-Y'=2(\psi_b-\psi_c)$ or $X'+Y'=2(\psi_e-\psi_a)$ is a multiple of $2\pi$, so $d_b$ is parallel to $d_c$ or $d_a$ is parallel to $d_e$. Both are excluded. ∎

**The three directions of the book.** We have $\langle d_x,d_y\rangle=0$ and $\langle d_x,d_{\mathrm{diag}}\rangle=\langle d_y,d_{\mathrm{diag}}\rangle=1$. The span is the plane $c=0$ and $F$ is the third axis. By Theorem 5(b) the common remainder is reached exactly if $x$ and $y$ are consecutive, that is, if the diagonal is cut first or last. The other two rows of the table follow by applying the three cuts, for instance $(a,b,c)\mapsto(0,b,c)\mapsto(-\frac b2,\frac b2,c)\mapsto(-\frac b2,0,c)$. A tree with two edges has $2^2=4$ acyclic orientations. The two orientations "diagonal is a source" and "diagonal is a sink" give the same operator.

**Proposition 6(a).** This is Theorem 2(c),(d) for the path and the example above.

**Proposition 6(b).** The vectors $(1,0),(1,1),(1,2)$ are pairwise not parallel, with inner products $1,1,3$. So $h=6$ and Theorem 5(c) gives 6 operators. For $(1,0),(2,0),(1,1)$ no inner product is 0 and $Q_1=Q_2$. So the six products are $Q_3Q_1$, $Q_1Q_3$ and $Q_1Q_3Q_1$, each obtained twice. By (2) the pairs (kernel, range) on the plane are $(\mathbb Rd_1,\mathbb Ru_3)$, $(\mathbb Rd_3,\mathbb Ru_1)$ and $(\mathbb Rd_1,\mathbb Ru_1)$, and these are different.

**Proposition 6(c).** For the first family the absolute values of the ten inner products are $11,23,17,5,19,13,4,31,9,7$ (pairs $12,13,14,15,23,24,25,34,35,45$). They are larger than 1 and pairwise coprime. Let $E_s=E_t$. By (2) the first cuts agree and the last cuts agree, because no two vectors are parallel. So the denominators of $\kappa_s$ and $\kappa_t$ agree, and so do the numerators. The numerator of $\kappa_s$ is, up to sign, the product of four of the ten numbers, one for each pair of consecutive cuts. A pair is consecutive in $s$ exactly if its number has a common factor with this product. So $s$ and $t$ have the same consecutive pairs and the same first cut, hence $s=t$. This gives $120$ operators.

For the second family no inner product is 0 and no two vectors are parallel. The orders $1,2,3,4,5$ and $1,3,4,2,5$ have the same ends and hence the same denominator. Their numerators are $\langle d_1,d_2\rangle\langle d_2,d_3\rangle\langle d_3,d_4\rangle\langle d_4,d_5\rangle=(-4)(-3)(-1)(6)=-72$ and $\langle d_1,d_3\rangle\langle d_3,d_4\rangle\langle d_4,d_2\rangle\langle d_2,d_5\rangle=(1)(-1)(9)(8)=-72$. So these two orders give the same operator.

In a plane, if no two vectors are parallel, the dependent subfamilies are those with at least three members. So the two families have the same dependent subfamilies and the same graph. ∎

## 9. Proof of Proposition 7

**(a)** Repeat Section 4 with $w_{s(k)}=c_{s(k)}P_{s(k)}x_{k-1}$. The equations become $c_i^{-1}w_i+\sum_{j\text{ before }i}P_iw_j=P_ix$. The operator on the left is $C^{-1}+N=C^{-1}(I+CN)$, where $C$ multiplies the $i$-th component by $c_i$. The induction of Section 4 applies to $CN$, so $(CN)^n=0$ and the operator is invertible. It depends only on $o(s)$ and the $c_i$. The proofs of Theorem 2(a), (b), (c) use only that $V$ is injective, that the range of $V^\ast$ is dense, and that the blocks of $M_s$ off the diagonal are those of $A$ or 0. So they apply without change. The adjoint of $E_s$ is $E_{\bar s}$, because $I-c_iP_i$ is self-adjoint. So if $E_s$ is self-adjoint, then $o(s)=o(\bar s)$ and there are no edges. If there are no edges, all orders give one operator and $E_s=E_{\bar s}$.

**(b)** If $c\notin\lbrace0,1\rbrace$, then $(I-cP)(I-c'P)=I-(c+c'-cc')P=I$ for $c'=\frac{c}{c-1}$. So every factor is invertible, and so is $E_s$. An invertible map does not vanish on $W_i\ne0$, and its range $H$ is not orthogonal to $W_i$. $P_F$ is not invertible, because it vanishes on every $W_i$. For example, one reflection $I-2P_1$ acts as $-1$ on $W_1$ and does not vanish there, although its only vertex is a source.

**(c)** Put $g_{ij}=\beta(d_i,d_j)$ and $b(x)=(\beta(d_i,x))_i\in\mathbb R^n$. If $\gamma_id_i$ is the vector subtracted at step $i$, the computation of Section 4 gives

$$
\frac{g_{ii}}{c_i}\gamma_i+\sum_{j\text{ before }i}g_{ij}\gamma_j=b_i(x),\qquad E_sx=x-\sum_i\gamma_id_i .
$$

Write this system as $M_s\gamma=b(x)$. $M_s$ is triangular in the order $s$ with nonzero diagonal, and it depends only on $o(s)$. Since the $d_i$ are a basis, $E_s$ determines $\gamma=M_s^{-1}b(x)$ for every $x$. If $\beta$ is nondegenerate, $b$ maps $U$ onto $\mathbb R^n$. So $E_s$ determines $M_s$, and for $g_{ij}\ne0$ the entries of $M_s$ show the direction of the edge. The count follows as in Theorem 2(c).

If all $g_{ij}=1$, then $\beta(d_i,x)=f(x)$ is the sum of the coordinates of $x$, for every $i$. For $c_i=2$ we have $T_ix=x-2f(x)d_i$ and $f(T_ix)=-f(x)$, so $E_sx=x-2f(x)(d_{s(1)}-d_{s(2)}+d_{s(3)})$ depends only on $s(2)$. For $c_i=1$ we have $f(T_ix)=0$, so $E_sx=x-f(x)d_{s(1)}$ depends only on $s(1)$. ∎

## 10. Literature and what is new

- **One pass as a triangular solve.** Successive projections onto hyperplanes are the method of S. Kaczmarz, *Angenäherte Auflösung von Systemen linearer Gleichungen*, Bulletin International de l'Académie Polonaise des Sciences et des Lettres, Série A 35 (1937), 355–357. That a pass is a step of the Gauss–Seidel or SOR iteration for the Gram matrix is well known: Å. Björck and T. Elfving, *Accelerated projection methods for computing pseudoinverse solutions of systems of linear equations*, BIT 19 (1979), 145–163, [doi:10.1007/BF01930845](https://doi.org/10.1007/BF01930845), and P. Oswald and W. Zhou, *Convergence analysis for Kaczmarz-type methods in a Hilbert space framework*, Linear Algebra and its Applications 478 (2015), 131–161, [doi:10.1016/j.laa.2015.03.028](https://doi.org/10.1016/j.laa.2015.03.028). Formula (1) is proved above and not claimed as new.
- **Repeated passes.** The powers $E_s^m$ converge strongly to $P_F$: I. Halperin, *The product of projection operators*, Acta Scientiarum Mathematicarum (Szeged) 23 (1962), 96–99. Theorem 3 says when the first power is already the limit.
- **Orders and orientations.** Words up to exchange of commuting neighbours: P. Cartier and D. Foata, *Problèmes combinatoires de commutation et réarrangements*, Lecture Notes in Mathematics 85, Springer, 1969, [doi:10.1007/BFb0079468](https://doi.org/10.1007/BFb0079468). The count: R. P. Stanley, *Acyclic orientations of graphs*, Discrete Mathematics 5 (1973), 171–178, [doi:10.1016/0012-365X(73)90108-8](https://doi.org/10.1016/0012-365X%2873%2990108-8).
- **Sequential updates on a graph.** If the vertices of a graph are updated one after the other by functions that look only at neighbours, the resulting map depends only on the acyclic orientation given by the order. So $a(G)$ is an upper bound for the number of maps, and it is attained for suitable functions, for instance NOR: H. S. Mortveit and C. M. Reidys, *Discrete, sequential dynamical systems*, Discrete Mathematics 226 (2001), 281–295, [doi:10.1016/S0012-365X(00)00115-1](https://doi.org/10.1016/S0012-365X%2800%2900115-1), C. M. Reidys, *On acyclic orientations and sequential dynamical systems*, Advances in Applied Mathematics 27 (2001), 790–804, [doi:10.1006/aama.2001.0761](https://doi.org/10.1006/aama.2001.0761), and the account in M. Macauley and H. S. Mortveit, *Cycle equivalence of graph dynamical systems*, [arXiv:0802.4412](https://arxiv.org/abs/0802.4412), Section 2.1. Theorem 1(b) is the analogue for projections. Theorem 2 says that for projections the bound is attained by every independent family.
- **Reflections.** For the simple reflections of a Coxeter group, products that use each reflection once are Coxeter elements, and they correspond to the acyclic orientations of the Coxeter graph: J.-Y. Shi, *The enumeration of Coxeter elements*, Journal of Algebraic Combinatorics 6 (1997), 161–171, [doi:10.1023/A:1008695121783](https://doi.org/10.1023/A:1008695121783). Proposition 7(c) recovers this when the bilinear form of the group is nondegenerate, and Shi's theorem has no such restriction. For $c_i=2$ formula (1) reads $E_s=-M_s^{-1}M_s^{\mathsf T}$ in the basis $d_i$. This matrix form of a Coxeter element is used in R. B. Howlett, *Coxeter groups and M-matrices*, Bulletin of the London Mathematical Society 14 (1982), 137–141, [doi:10.1112/blms/14.2.137](https://doi.org/10.1112/blms/14.2.137).

The ingredients are therefore known. No source was found for the statements about projections: that the operator of one pass determines the orientation for independent subspaces (Theorem 2), the equivalences in Theorem 3, the criterion and the plane formula with its count for dependent cuts (Theorems 4 and 5), and the examples in Proposition 6. They follow quickly from (1). The search was limited, and no claim of priority is made.

## 11. What this says about Section 38.22, and what remains open

The book's two-cut example is an instance of Theorem 2 with one edge. For more cuts the picture of a queue has to be refined. For independent directions the remainder operator fixes the order of the cuts only up to exchanges of orthogonal ones. A particular order can be read off completely exactly if no two consecutive cuts in it are orthogonal: then the arrows between consecutive cuts fix it, and otherwise exchanging an orthogonal consecutive pair gives another order with the same operator. All orders can be read off completely only if no two directions are orthogonal. If the directions are dependent, even the order of non-orthogonal cuts can be invisible: in the example with the diagonal, cutting it first or last gives the same operator, although it is orthogonal to neither of the other two directions. These are statements about the operators. Reading an order of cuts as time remains the modelling choice that the book marks as such.

Open points:

- *Repeated cuts.* If cuts may be used several times, an order becomes a word. The relations $Q_iQ_i=Q_i$, and $Q_iQ_j=Q_jQ_i$ for orthogonal pairs, always hold. For two independent, non-orthogonal lines there are no others: on their plane an alternating word of length $m$ with first cut $i$ and last cut $j$ is $y\mapsto\langle u_1,u_2\rangle^{m-1}\langle u_i,y\rangle u_j$, and $0\lt\lvert\langle u_1,u_2\rangle\rvert\lt1$. Whether this persists for more independent cuts, at least for general angles, is not decided here. The program finds no further coincidence among words of length at most 7 in three examples with three cuts.
- *Dependent cuts.* Theorem 4 decides each case by a computation with the Gram matrix. For a span of dimension at least three a description like Theorem 5 is missing. In the plane the count of Theorem 5(c) is not extended here to five or more directions or to families with parallel directions.
- *The number 112* in Proposition 6(c) is computed and not derived.

## 12. Finite checks

The program [remainder-cut-orders-and-acyclic-orientations.py](remainder-cut-orders-and-acyclic-orientations.py) uses only the Python standard library, computes with integers and fractions, and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/remainder-cut-orders-and-acyclic-orientations.py
```

It prints one line per check and ends with `89 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about half a minute of processor time.

| Part | Statement | Range checked |
| --- | --- | --- |
| A | example of the book | the numbers of Section 38.22, both operators of the pair, all six orders of the three directions |
| B | Stanley's theorem, linear extensions and exchanges | all 1099 labelled graphs with at most 5 vertices, by listing all orientations |
| C | Theorems 1, 2(b)–(e) and 3 for lines | all 1099 labelled graphs with at most 5 vertices and all 124469 orders, for the vectors of Theorem 2(d) and for sampled Gram matrices; 8 sampled graphs with 6 vertices |
| D | Theorems 1(a), 2(a)–(c), 2(e) and "$E_s=P_F$ only without edges" for subspaces, as matrices on the whole space | all 75 labelled graphs with at most 4 vertices and all 1589 orders, for lines, for planes, and for a mixture; the formula of Theorem 2(a) for at most 3 cuts |
| E | Proposition 7 | all 75 graphs with at most 4 vertices: sampled factors $c_i$, reflections, sampled nondegenerate forms, and the degenerate example |
| F | Theorems 1, 3(a), 4 | 300 sampled configurations of 2 to 4 lines or planes in dimension 2 to 4, most of them dependent |
| G | Theorem 5, Proposition 6, the remark after Theorem 3 | 200 sampled configurations of 2 to 4 lines in the plane; the named examples, with the counts 6, 3, 120 and 112 |
| H | repeated cuts | three examples with three cuts, all words of length at most 7 |

The checks cover finite dimensions, small numbers of cuts and particular inner products. They do not cover the case of infinite-dimensional closed subspaces, and they do not replace the proofs, which hold for all configurations of the stated kind. Part H is evidence for an open question and proves nothing beyond its three examples. The only number in this note that rests on computation alone is 112.
