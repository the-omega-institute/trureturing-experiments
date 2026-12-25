# The bound $15/8$ is not attained on a finite chordal graph ($\ell_1^5$)

This note belongs to the remark on direct insertion in $\ell_p^d$ in appendix E.8.1.15 of *The Geometric Intuition of Quantum Computation* and continues the [note on the lower bounds $35/23$ and $23/15$](chordal-strand-lower-bound.md). It uses the conventions of that page. Evidence labels: **[derived]** every step is written out here; **[exact]** rational or integer computation by the program named in the last section; **[float]** floating-point evidence only.

## 1. Statement

Let $G$ be a simple chordal graph on a finite set $V$ and $E$ a real normed space. A map $g:V\times V\to E$ is an admissible gain if $g(y,x)=-g(x,y)$ and $\lVert g(x,y)+g(y,z)-g(x,z)\rVert\le1$ for every triangle of $G$. For a potential $u:V\to E$ the residual is $R_u(x,y)=g(x,y)+u(x)-u(y)$. Put

$$
\kappa(G,g)=\min_u\max_{xy\in G}\lVert R_u(x,y)\rVert,\qquad \kappa(G;E)=\sup_g\kappa(G,g),\qquad \kappa(E)=\sup_G\kappa(G;E),
$$

where $g$ runs over the admissible gains and $G$ over the finite chordal graphs. The constant $\kappa_5$ of the page is $\kappa(\ell_1^5)$, and the page proves $35/23\le\kappa_5\le A_5=15/8$, where $A_5=\mathbb E\lvert\varepsilon_1+\dots+\varepsilon_5\rvert$ for uniform signs.

**Theorem A.** **[derived]** Every finite chordal graph $G$ satisfies $\kappa(G;\ell_1^5)<15/8$.

**Corollary.** **[derived]** For every $n$ the largest value of $\kappa(G;\ell_1^5)$ over the chordal graphs with at most $n$ vertices is smaller than $15/8$. If $\kappa_5=15/8$, then chordal graphs $G_m$ with $\kappa(G_m;\ell_1^5)\to15/8$ have an unbounded number of vertices. By the bound $72537/50000<3/2$ of appendix E.8.1.6 for chordal graphs whose cliques have at most four vertices, all but finitely many of them contain a clique of five vertices.

Theorem A does not decide whether $\kappa_5<15/8$. The proof gives no gap that is uniform in the graph and no explicit bound in terms of the number of vertices.

## 2. Strong duality

A chain $\varphi$ assigns to every directed edge a vector $\varphi(x,y)\in E^*$ with $\varphi(y,x)=-\varphi(x,y)$. Its divergence is $\operatorname{div}\varphi(x)=\sum_{y\sim x}\varphi(x,y)$, and it is a cycle if the divergence vanishes at every vertex. The pairing $\langle\varphi,g\rangle=\sum_e\langle\varphi_e,g_e\rangle$ counts every undirected edge once, in either direction, and the mass is $M(\varphi)=\sum_e\lVert\varphi_e\rVert_{E^*}$. For a potential, $\sum_e\langle\varphi(x,y),u(x)-u(y)\rangle=\sum_x\langle\operatorname{div}\varphi(x),u(x)\rangle$.

A two-chain $\psi$ assigns a vector of $E^*$ to every triangle. With $\partial[x,y,z]=[x,y]+[y,z]-[x,z]$ and the defect $(dg)_{xyz}=g(x,y)+g(y,z)-g(x,z)$ one has $\langle\partial\psi,g\rangle=\langle\psi,dg\rangle$. The filling cost of a cycle is $\operatorname{Fill}(\varphi)=\min\{\sum_t\lVert\psi_t\rVert_{E^*}:\partial\psi=\varphi\}$.

**Theorem 2.1.** **[derived]** Let $G$ be a finite chordal graph and $E$ a finite-dimensional normed space.

1. For every gain $g$, $\kappa(G,g)=\max\{\langle\varphi,g\rangle:\varphi\text{ a cycle},\ M(\varphi)\le1\}$.
2. $\kappa(G;E)=\sup\{\operatorname{Fill}(\varphi)/M(\varphi):\varphi\ne0\text{ a cycle}\}$.

*Proof.* (1) On the space of antisymmetric edge functions with values in $E$ take the norm $\max_e\lVert r_e\rVert$. Its dual norm is $M$. The number $\kappa(G,g)$ is the distance from $g$ to the subspace of the functions $u(y)-u(x)$, and the distance from a point to a subspace is the largest value at that point of a functional of norm at most $1$ that vanishes on the subspace. A chain vanishes on the subspace exactly when its divergence is zero.

(2) Every cycle on a chordal graph is a boundary. Take a simplicial vertex $v$; its neighbourhood $K$ is a clique with $k$ vertices. Put $a_x=\varphi(x,v)$, so that $\sum_xa_x=0$. Give the triangle $[x,y,v]$, for $x<y$ in some order of $K$, the coefficient $(a_y-a_x)/k$. The boundary of this two-chain has the coefficient $\sum_{y\in K\setminus x}(a_x-a_y)/k=a_x$ on the edge $[x,v]$. After subtracting it no flow is left at $v$, the rest is a cycle on $G-v$, which is chordal, and induction finishes the argument.

Choose $\psi_0$ with $\partial\psi_0=\varphi$. For an admissible $g$, $\langle\varphi,g\rangle=\langle\psi_0,dg\rangle$, so

$$
\sup_g\langle\varphi,g\rangle=\sup\{\langle\psi_0,\delta\rangle:\delta\in\operatorname{Im}d,\ \max_t\lVert\delta_t\rVert\le1\}.
$$

The right side is the norm of $\psi_0$ as a functional on the subspace $\operatorname{Im}d$. It equals the smallest norm $\sum_t\lVert\psi_t\rVert_{E^*}$ of a functional $\psi$ that agrees with $\psi_0$ on $\operatorname{Im}d$, that is, with $\partial(\psi-\psi_0)=0$. This is $\operatorname{Fill}(\varphi)$. Taking the supremum over $g$ in (1) and exchanging the two suprema gives (2). $\square$

The weak half of (1) is Lemma 1 of the earlier note. For real-valued gains the ratio in (2) is at most $1$, in agreement with the real constant $1$ of the page.

## 3. The sign-averaging strategy

This is the strategy that gives the upper bound on the page. For every $\varepsilon\in\{\pm1\}^5$ the real gain $\langle\varepsilon,g\rangle$ has defects of absolute value at most $1$, so there is a real potential $u_\varepsilon$ with scalar residuals

$$
r_\varepsilon(x,y)=\langle\varepsilon,g(x,y)\rangle+u_\varepsilon(x)-u_\varepsilon(y)\in[-1,1].
$$

The potential $u=\mathbb E_\varepsilon[\varepsilon\,u_\varepsilon]$ has the residual $R(x,y)=\mathbb E_\varepsilon[\varepsilon\,r_\varepsilon(x,y)]$, because $\mathbb E[\varepsilon\langle\varepsilon,w\rangle]=w$. For $\varphi\in\mathbb R^5$,

$$
\langle\varphi,R(x,y)\rangle=\mathbb E_\varepsilon\bigl[\langle\varphi,\varepsilon\rangle\,r_\varepsilon(x,y)\bigr]\le\mathbb E_\varepsilon\lvert\langle\varphi,\varepsilon\rangle\rvert\le\tfrac{15}{8}\lVert\varphi\rVert_\infty. \tag{3.1}
$$

Around a triangle the potential terms cancel, so for a triangle $(x,x',v)$ with defect $D=g(x,x')+g(x',v)-g(x,v)$

$$
r_\varepsilon(x,x')=\langle\varepsilon,D\rangle+r_\varepsilon(x,v)-r_\varepsilon(x',v). \tag{3.2}
$$

## 4. Three lemmas

**Lemma 4.1 (direction loss).** **[derived]** + **[exact]** For $\varphi\in\mathbb R^5$,

$$
\mathbb E_\varepsilon\lvert\langle\varphi,\varepsilon\rangle\rvert\le\tfrac{15}{8}\lVert\varphi\rVert_\infty-\tfrac38\bigl(\lVert\varphi\rVert_\infty-\min_i\lvert\varphi_i\rvert\bigr),
$$

with equality for $\varphi=(1,1,1,1,t)$, $0\le t\le1$.

*Proof.* Let $\lVert\varphi\rVert_\infty=1$, $\varphi_i\ge0$, and let the smallest coordinate be $t$. The left side is convex in each of the other four coordinates, so on the box $[t,1]^4$ it is largest at a corner. It therefore suffices to compare $F_k(t)=\mathbb E\lvert t(\varepsilon_1+\dots+\varepsilon_k)+\varepsilon_{k+1}+\dots+\varepsilon_5\rvert$, for $k=1,\dots,5$, with the right side $\tfrac32+\tfrac38t$. Now $F_1(t)=\tfrac32+\tfrac38t$ on $[0,1]$: the sum of four signs is $0$ with probability $6/16$, and otherwise has absolute value at least $2$. Each $F_k$ is convex, so $F_k-F_1$ is convex and only the two ends matter. At $t=1$ all are $15/8$. At $t=0$ the values $F_k(0)=\mathbb E\lvert\varepsilon_{k+1}+\dots+\varepsilon_5\rvert$ are $3/2,3/2,1,1,0$. $\square$

*Consequence.* Equality $\langle\varphi,R(x,y)\rangle=\tfrac{15}8\lVert\varphi\rVert_\infty$ in (3.1) with $\varphi\ne0$ holds exactly when $\varphi=m\,s$ with $m>0$ and a sign vector $s$, and $r_\varepsilon(x,y)=\operatorname{sgn}\langle s,\varepsilon\rangle$ for all $\varepsilon$. The sign is defined because $\langle s,\varepsilon\rangle$ is odd. Such an edge is called tight with direction $s$.

**Lemma 4.2 (two edges into one vertex).** **[derived]** + **[exact]** Let $(x,x',v)$ be a triangle, $s,s'$ sign vectors at Hamming distance $h$, and put

$$
\tau=\mathbb E_\varepsilon\bigl[1-\operatorname{sgn}\langle s,\varepsilon\rangle\,r_\varepsilon(x,v)\bigr],\qquad \tau'=\mathbb E_\varepsilon\bigl[1-\operatorname{sgn}\langle s',\varepsilon\rangle\,r_\varepsilon(x',v)\bigr].
$$

Then $\tau+\tau'\ge c_h$ with $(c_0,\dots,c_5)=(0,0,0,\tfrac14,\tfrac14,\tfrac58)$, for every choice of scalar residuals in $[-1,1]$ and every admissible defect, and the constants cannot be improved. In particular two tight edges $x\to v$ and $x'\to v$ of a common triangle have directions that differ in at most two coordinates.

*Proof.* Let $X$ be the set of all $\varepsilon$ with $\langle s,\varepsilon\rangle>0>\langle s',\varepsilon\rangle$. By (3.2), $r_\varepsilon(x,v)-r_\varepsilon(x',v)\le1-\langle\varepsilon,D\rangle$. For $\varepsilon\in X$ the two terms of $\tau+\tau'$ add up to $2-\bigl(r_\varepsilon(x,v)-r_\varepsilon(x',v)\bigr)\ge1+\langle\varepsilon,D\rangle$, and they are nonnegative. The map $\varepsilon\mapsto-\varepsilon$ carries $X$ to the set with the two signs exchanged and gives the same bound there with $-\varepsilon$ in place of $\varepsilon$. Hence

$$
\tau+\tau'\ge f(D)=\tfrac1{16}\sum_{\varepsilon\in X}\max\bigl(0,1+\langle\varepsilon,D\rangle\bigr)\ge\tfrac1{16}\Bigl(\lvert X\rvert-\Bigl\lVert\sum_{\varepsilon\in X}\varepsilon\Bigr\rVert_\infty\Bigr),
$$

by $\lVert D\rVert_1\le1$. Let $j$ be a coordinate at which $\sum_{\varepsilon\in X}\varepsilon$ is largest in absolute value. The defect $D=\mp e_j$, with the sign opposite to that of this coordinate of the sum, attains the last bound. The first is attained by $r_\varepsilon(x,v)=1$, $r_\varepsilon(x',v)=\langle\varepsilon,D\rangle$ on $X$, the negatives of these at $-\varepsilon$, and $r_\varepsilon(x,v)=r_\varepsilon(x',v)=\operatorname{sgn}\langle s,\varepsilon\rangle$ elsewhere. Evaluating the right side for the six distances gives $c_h$; for $h=3$, $\lvert X\rvert=10$ and $\sum_X\varepsilon$ is $(6,6,6,0,0)$ up to symmetry.

For the last sentence directly: two tight edges give $r_\varepsilon(x,x')=\langle\varepsilon,D\rangle+2\le1$ on $X$, so $\langle\varepsilon,D\rangle=-1=-\lVert D\rVert_1$ there, and all elements of $X$ agree on the support of $D$. Let $s,s'$ differ on a set $\Delta$ of $h\ge3$ coordinates; after changing signs of coordinates, $s$ is the all-ones vector. Then $\varepsilon\in X$ means that the sum over $\Delta$ exceeds the absolute value of the sum over the other $5-h\le2$ coordinates. Taking all signs on $\Delta$ positive leaves the other coordinates free. Turning one sign on $\Delta$ negative leaves the sum $h-2\ge1$, and the other coordinates can be chosen with sum $0$ for $h=3$ and are a single sign for $h=4$; for $h=5$ there are none. In each case the element stays in $X$. So no coordinate is constant on $X$. $\square$

**Lemma 4.3.** **[derived]** If the sign vectors $s_1,\dots,s_k$ pairwise differ in at most two coordinates and $m_j>0$, then $\lVert\sum_jm_js_j\rVert_2^2\ge(\sum_jm_j)^2+4\sum_jm_j^2>0$.

*Proof.* $\langle s,s'\rangle=5-2h\ge1$ for $h\le2$ and $\langle s,s\rangle=5$. $\square$

## 5. Proof of Theorem A

*Attainment.* Two admissible gains with the same defects differ by a function $u(y)-u(x)$: their difference has zero defects, and the insertion argument of the page with defect budget $0$ gives it a potential with zero residual. So $\kappa(G,g)$ depends only on $\delta=dg$. As a distance to a subspace it is continuous, and $\delta$ runs over the compact set $\operatorname{Im}d\cap\{\max_t\lVert\delta_t\rVert_1\le1\}$. Hence $\kappa(G;\ell_1^5)=\kappa(G,g^*)$ for some admissible $g^*$.

*Contradiction.* Suppose $\kappa(G,g^*)=15/8$. By Theorem 2.1 there is a cycle $\varphi$ with $M(\varphi)=1$ and $\langle\varphi,g^*\rangle=15/8$. Let $R$ be the residual of the sign-averaging strategy for $g^*$. Since $\varphi$ is a cycle, $\langle\varphi,g^*\rangle=\langle\varphi,R\rangle$, and by (3.1) every edge contributes at most $\tfrac{15}8\lVert\varphi_e\rVert_\infty$. So every edge with $\varphi_e\ne0$ is tight.

Take a perfect elimination order, in which the later neighbours of every vertex are pairwise adjacent, and let $v$ be the first vertex that meets an edge with nonzero flow. The other ends $x_1,\dots,x_k$ of these edges also carry flow, so they come later and are pairwise adjacent. Write $\varphi(x_j,v)=m_js_j$ with $m_j>0$. Zero divergence at $v$ gives $\sum_jm_js_j=0$. For $j\ne l$ the edges $x_j\to v$ and $x_l\to v$ are tight edges of the triangle $(x_j,x_l,v)$, so $s_j$ and $s_l$ differ in at most two coordinates by Lemma 4.2. Lemma 4.3 then gives $\sum_jm_js_j\ne0$, a contradiction. $\square$

The three properties used at $v$ are section 9 of the earlier note, which observed that they exclude exact tightness. The step added here is that the optimum is attained on both sides, so that exact tightness is what equality on a single finite graph would require.

The argument uses that $\langle s,\varepsilon\rangle$ never vanishes and that directions at distance at most two have inner product at least $1$. For $d=3$ the second property fails: the four directions $(1,1,1)$, $(1,-1,-1)$, $(-1,1,-1)$, $(-1,-1,1)$ pairwise differ in two coordinates and sum to zero. Other dimensions were not examined.

## 6. What a one-vertex argument cannot give

Let $v$ be a simplicial vertex with neighbourhood $K$, let $a_x=\varphi(x,v)$ with $\sum_xa_x=0$, and put $A=\sum_x\lVert a_x\rVert_{E^*}$. Let $T(a)$ be the least cost $\sum_{x<y}\lVert c_{xy}\rVert_{E^*}$ of antisymmetric coefficients on the triangles $[x,y,v]$ with $\sum_{y\in K\setminus x}c_{xy}=a_x$ for every $x$.

**Lemma 6.1.** **[derived]** $T(a)=\max\{\sum_x\langle a_x,w_x\rangle:w_x\in E,\ \lVert w_x-w_y\rVert\le1\}$, and $\sup_aT(a)/A(a)$ is the Jung constant $J(E)$, the largest ratio of the Chebyshev radius of a finite set to its diameter.

*Proof.* The first statement is linear-programming duality: the multipliers of the constraints are the $w_x$, and dual feasibility is $\lVert w_x-w_y\rVert\le1$. For fixed $w$ and any $z$, $\sum_x\langle a_x,w_x\rangle=\sum_x\langle a_x,w_x-z\rangle\le A\max_x\lVert w_x-z\rVert$; the minimum over $z$ is the Chebyshev radius. The reverse inequality is the duality of the Chebyshev radius problem. $\square$

Removing $v$ and filling its star replaces the flow $f$ on the edges of $K$ by $f+c$. An induction on the hypothesis $\operatorname{Fill}\le C\,M$ closes if

$$
\min_c\Bigl[\sum\lVert c\rVert+C\sum\bigl(\lVert f+c\rVert-\lVert f\rVert\bigr)\Bigr]\le C\,A. \tag{6.1}
$$

**Proposition 6.2.** **[derived]** + **[exact]** With $f=0$, (6.1) reads $(1+C)\,T(a)\le C\,A$, which gives $C=J/(1-J)$; for $\ell_1^5$, where $J=3/4$ by the page, this is $3$. Since $\lVert f+c\rVert-\lVert f\rVert\le\lVert c\rVert$, the case $f=0$ is the worst, so this $C$ closes the induction for every $f$. Conversely, if (6.1) is to hold for all stars and all $f$, then $C\ge3$: let $h_x$ be the rows of the Hadamard matrix of order $4$, $w_x=(h_x,0)/4$ and $a_x=(0,h_{x2},h_{x3},h_{x4},0)/4$. Then $A=1$, the points $w_x$ are pairwise at distance $1$, $\sum_x\langle a_x,w_x\rangle=3/4$, and $c_{xy}=(a_x-a_y)/4$ is feasible with cost $3/4$, so $T(a)=3/4$.

So a proof that removes one vertex at a time and carries only the hypothesis $\operatorname{Fill}\le C\,M$ gives at best the constant $3$ of the point-cloud insertion, and cannot reach $15/8$. An argument below $15/8$ has to carry more information across steps, as the invariant polygon does for cliques of at most four vertices.

**Proposition 6.3.** **[derived]** If every clique of the chordal graph $G$ has at most three vertices, then $\kappa(G;E)\le1$ for every normed space $E$.

*Proof.* Insert the vertices in reverse perfect elimination order. A new vertex $v$ has at most two earlier neighbours, and two such neighbours $x,y$ are adjacent. With one neighbour take $u(v)=u(x)-g(v,x)$, which makes the residual zero. With two, take the midpoint of the candidates $p_x=u(x)-g(v,x)$ and $p_y=u(y)-g(v,y)$. Their difference is an old residual minus a defect, of norm at most $2$, so both new residuals have norm at most $1$. $\square$

## 7. Pinning a clique

A pinned template $(G,S,g)$ consists of a finite chordal graph $G$, a clique $S$, and a gain $g$ that is admissible on all triangles of $G$ and satisfies $\lVert g(s,s')\rVert\le1$ on $S$. A relative cycle vanishes on the edges inside $S$ and has zero divergence at the vertices outside $S$.

**Lemma 7.1 (lexicographic extension).** **[derived]** + **[exact]** Let $c=g|_S$. On the complete graph with vertex set $W=S^L$ put $g_W(w,w')=c(w_i,w'_i)$, where $i$ is the first coordinate at which $w$ and $w'$ differ. Then $g_W$ is admissible, $\lVert g_W\rVert\le1$, and on every coordinate line $\{w(i\leftarrow s):s\in S\}$ it restricts to $c$.

*Proof.* For a triangle $w,w',w''$ let $i$ and $j$ be the first coordinates at which $(w,w')$ and $(w',w'')$ differ. If $i<j$ the defect is $c(w'_j,w''_j)$. If $j<i$ it is $c(w_i,w'_i)$. If $i=j$ and $w_i=w''_i$ it is $-g_W(w,w'')$. If $i=j$ and $w_i\ne w''_i$ it is a defect of $c$ on a triangle of $S$. All four have norm at most $1$; the first three use $\lVert c\rVert\le1$. $\square$

**Lemma 7.2 (pinning).** **[derived]** Let $E$ be finite-dimensional. For every pinned template and every relative cycle $\varphi\ne0$, $\kappa(E)\ge\langle\varphi,g\rangle/M(\varphi)$.

*Proof.* Glue a copy of $G$ to every coordinate line of $W$, identifying $S$ with the line. There are $LQ^{L-1}$ lines, $Q=\lvert S\rvert$. Gluing along cliques keeps the graph chordal, and every triangle lies in $W$ or in one copy, so the glued gain $\hat g$ is admissible. Let $D=\operatorname{div}\varphi|_S$, so $\sum_sD(s)=0$. The sum of the copies of $\varphi$ has divergence $\Delta(w)=\sum_{i\le L}D(w_i)$ at $w\in W$ and zero elsewhere. Let $U$ be a potential with largest residual $\rho$, and fix $w_0\in W$. Since $W$ is complete and $\lVert g_W\rVert\le1$, $\lVert U(w)-U(w_0)\rVert\le1+\rho$, and

$$
LQ^{L-1}\langle\varphi,g\rangle=\sum_{\text{lines }\ell}\langle\varphi_\ell,R_U\rangle-\sum_w\langle\Delta(w),U(w)-U(w_0)\rangle.
$$

The first sum is at most $\rho\,LQ^{L-1}M(\varphi)$. Fix a Euclidean norm $\lVert\cdot\rVert_2$ on $E^*$ that dominates its norm; for $E^*=\ell_\infty^d$ the standard one does. Put $\sigma^2=\tfrac1Q\sum_s\lVert D(s)\rVert_2^2$. Because $\sum_sD(s)=0$, the cross terms vanish and $\sum_w\lVert\Delta(w)\rVert_2^2=Q^LL\sigma^2$, so the Cauchy–Schwarz inequality gives $\sum_w\lVert\Delta(w)\rVert_2\le Q^L\sqrt L\,\sigma$, and the second sum is at most $(1+\rho)\,Q^L\sqrt L\,\sigma$ in absolute value. Dividing by $LQ^{L-1}M(\varphi)$,

$$
\frac{\langle\varphi,g\rangle}{M(\varphi)}\le\rho+\frac{(1+\rho)\,Q\,\sigma}{\sqrt L\,M(\varphi)}.
$$

Take $\rho=\kappa(\hat G,\hat g)\le\kappa(E)$ and let $L\to\infty$. $\square$

So lower bounds for $\kappa(E)$ may be sought on templates in which a clique is pinned and the gain inside it is arbitrary of norm at most $1$. A single pinned vertex is the unpinned problem.

## 8. Not done

- $\kappa_5<15/8$, or equality. A proof of the strict inequality needs a deficit that is uniform in the graph. Lemma 4.2 constrains only pairs of edges into a common later clique, and a long cycle needs only one vertex at which this applies; a quantitative statement along the monotone part of a cycle is missing.
- An explicit lower bound for $15/8-\max\{\kappa(G;\ell_1^5):\lvert V\rvert\le n\}$.
- Lower bounds above $35/23$. **[float]** Alternating linear programmes on pinned trees, a universal path, a three-way splitting of sign flows and pinned strand graphs all stopped at ratios of at most $3/2$. These searches were not converted to exact certificates and prove nothing.
- Dimensions other than five.

## 9. Program

`l1-five-bound-not-attained-check.py` uses the standard library and exact fractions only and runs in a few seconds. It checks Lemma 4.1 at all breakpoints of the piecewise linear functions $F_k$ and on 3000 random rational vectors; for all $32\times32$ pairs of sign vectors that $X$ lies in a proper subcube exactly when $1\le h\le2$, and that the upper and lower values of the pair constant agree and equal $c_h$; the inner products and the 192 maximal families of Lemma 4.3; the Hadamard star of Proposition 6.2 on the primal and the dual side; Lemma 7.1 for $Q=3$, $L=3$; and Proposition 6.3 on random graphs. Seven deliberately broken variants must each be detected. It prints 15 lines beginning with `PASS` and ends with `RESULT: as stated`; with `--tamper` it replaces $c_3$ by $1/2$ and must end with `RESULT: FAILED`.

Run from the repository root:

~~~sh
python3 -B experiments/quantum-geometry/replay/l1-five-bound-not-attained-check.py
~~~

The derivations of sections 2 to 7 were read step by step by a second reader, who also reran the program. The lower bound $35/23$ of the earlier note was not rechecked here.
