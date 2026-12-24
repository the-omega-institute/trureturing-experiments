# Lower bounds 35/23 and 23/15 for the reconstruction constant of $\ell_1^5$ and $\ell_1^6$

This note belongs to the remark on direct insertion in $\ell_p^d$ in appendix E.8.1.15 of *The Geometric Intuition of Quantum Computation*. It uses the conventions of that page. Evidence labels: **[derived]** every step is written out here; **[exact]** rational or integer computation by the programs named in the last section; **[float]** floating-point evidence only.

## 1. Statement

Let $G$ be a simple chordal graph on a finite set $V$ and $E$ a real normed space. A map $g:V\times V\to E$ is an admissible gain if $g(y,x)=-g(x,y)$ and $\lVert g(x,y)+g(y,z)-g(x,z)\rVert\le1$ for every triangle of $G$. For a potential $u:V\to E$ the residual is $R_u(x,y)=g(x,y)+u(x)-u(y)$. The constant $\kappa_d$ is the infimum of the numbers $C$ such that every admissible gain with values in $\ell_1^d$ on every finite chordal graph has a potential whose residual has norm at most $C$ on every edge.

The page proves $3/2\le\kappa_d\le A_d=15/8$ for $d=5,6$, and shows that the path construction behind the lower bound cannot give more than $3/2$ there.

**Theorem.** $\kappa_5\ge35/23$ and $\kappa_6\ge23/15$. **[derived]** + **[exact]**

Both values exceed $3/2$ and lie below $15/8$. Whether $\kappa_5<15/8$ remains open.

## 2. Weak duality

**Lemma 1.** **[derived]** Let $g$ be an admissible gain with values in $\ell_1^d$ on a finite chordal graph. Give every directed edge $e=(x\to y)$ of some orientation a vector $\varphi_e\in\mathbb R^d$ such that at every vertex the incoming vectors and the outgoing vectors have the same sum. Put

$$
N=\sum_e\langle\varphi_e,g(x,y)\rangle,\qquad M=\sum_e\lVert\varphi_e\rVert_\infty>0 .
$$

Then every potential has an edge with $\lVert R_u\rVert_1\ge N/M$.

*Proof.* The conservation law gives $\sum_e\langle\varphi_e,u(x)-u(y)\rangle=\sum_v\langle u(v),\mathrm{out}(v)-\mathrm{in}(v)\rangle=0$. Hence $\sum_e\langle\varphi_e,R_u(x,y)\rangle=N$, and each term is at most $\lVert\varphi_e\rVert_\infty\lVert R_u(x,y)\rVert_1$. $\square$

No vertex is pinned, and the argument does not use chordality.

## 3. The graph

The data are points $x_0,\dots,x_{m-1}\in\mathbb Z^d$, positive integers $r_a$, vectors $F_a\in\mathbb Z^d$, a finite sequence of strand labels in which the label $a$ occurs exactly $r_a$ times (one period), and antisymmetric initial gains $C^0_{ab}\in\mathbb Q^d$. They are required to satisfy

- (A) $\lVert x_a-x_b\rVert_1\le r_a+r_b$ for all $a,b$;
- (B) $\sum_aF_a=0$.

The graph $G_T$ is built in three stages.

1. A clique on start vertices $s_0,\dots,s_{m-1}$. The current end of strand $a$ is $t_a=s_a$.
2. $T$ periods. For each label $a$ of the period, in order, add a new vertex $w$, join it to all $m$ current ends, and then set $t_a=w$.
3. A final vertex $z$ joined to the $m$ last ends.

The current ends are pairwise adjacent at every moment: this holds at the start, and a new vertex is adjacent to the other $m-1$ ends when it replaces one of them. So the earlier neighbors of every vertex form a clique, the order of creation is a perfect elimination order, and $G_T$ is chordal. **[derived]** In every triangle the latest vertex is a start vertex, a strand vertex $w$, or $z$, and in the last two cases the other two vertices were ends when it was added.

## 4. The gain

Put $u_{ab}=(x_b-x_a)/(r_a+r_b)$, so that $u_{ba}=-u_{ab}$ and $\lVert u_{ab}\rVert_1\le1$ by (A). Write $G_{ab}=g(t_a,t_b)$ for the gains between the current ends.

- Start: $g(s_a,s_b)=C^0_{ab}$.
- A step of strand $a$ with new vertex $w$: $g(t_a,w)=0$ and $g(w,t_b)=G_{ab}+u_{ab}$ for $b\ne a$. Afterwards $t_a=w$, so $G_{ab}$ has increased by $u_{ab}$.
- End: $g(t_a,z)=-T\,x_a$.

A step of strand $b$ also increases $G_{ab}=-G_{ba}$ by $-u_{ba}=u_{ab}$. One period contains $r_a+r_b$ steps of the strands $a$ and $b$, so it increases $G_{ab}$ by $x_b-x_a$. **[derived]**

The triangle defects are as follows. **[derived]**

1. $\{t_a^{\mathrm{old}},t_b,w\}$ at a step of strand $a$: $G_{ab}-(G_{ab}+u_{ab})-0=-u_{ab}$, of norm at most $1$.
2. $\{t_b,t_c,w\}$ at a step of strand $a$ with $b,c\ne a$: $G_{bc}+G'_{ca}+G'_{ab}$, the cyclic sum of the state after the step.
3. $\{s_a,s_b,s_c\}$: the cyclic sum of $C^0$.
4. $\{t_a,t_b,z\}$: $G_{ab}-T(x_b-x_a)=C^0_{ab}$, because the state after $T$ periods is $C^0_{ab}+T(x_b-x_a)$.

The state after step $k$ of period $t$ is the state after step $k$ of the first period plus $t(x_b-x_a)$, and this increment has cyclic sum zero. So the defects of type 2 repeat from period to period. The gain is therefore admissible as soon as

- (C) $\lVert C^0_{ab}\rVert_1\le1$, the cyclic sums of $C^0$ have norm at most $1$, and after every step of the first period the cyclic sums over the triples that contain the stepping strand have norm at most $1$.

Condition (C) is a finite check. It does not follow from (A) and (B).

## 5. The flow and the bound

Put $F_a$ on the edges $s_0\to s_a$ for $a\ge1$, on every edge of strand $a$ (from the old end to the new vertex), and on $t_a\to z$. The vertex $s_0$ sends out $\sum_aF_a=0$, every other start vertex and every strand vertex passes $F_a$ on, and $z$ receives $\sum_aF_a=0$. Strand edges have gain zero, hence **[derived]**

$$
N=-T\sum_a\langle F_a,x_a\rangle+\sum_{a\ge1}\langle F_a,C^0_{0a}\rangle,\qquad
M=T\sum_ar_a\lVert F_a\rVert_\infty+\sum_{a\ge1}\lVert F_a\rVert_\infty+\sum_a\lVert F_a\rVert_\infty .
$$

By Lemma 1, $\kappa_d\ge N/M$ for every $T\ge1$, and $T\to\infty$ gives

$$
\kappa_d\ \ge\ \frac{-\sum_a\langle F_a,x_a\rangle}{\sum_ar_a\lVert F_a\rVert_\infty}.
$$

## 6. Dimension five

Six strands, $C^0=0$, period $1,0,2,3,4,5,1,0,2,3,4,5,1$.

| $a$ | $x_a$ | $r_a$ | $F_a$ |
|---|---|---|---|
| 0 | $(0,0,0,0,0)$ | 2 | $2(1,-1,1,-1,1)$ |
| 1 | $(2,-1,1,0,1)$ | 3 | $3(-1,1,-1,-1,-1)$ |
| 2 | $(0,-1,1,-2,0)$ | 2 | $(1,1,-1,1,1)$ |
| 3 | $(0,0,1,-2,1)$ | 2 | $(1,-1,-1,1,-1)$ |
| 4 | $(0,-1,0,-2,1)$ | 2 | $(1,1,1,1,-1)$ |
| 5 | $(2,0,0,-2,0)$ | 2 | $2(-1,-1,1,1,1)$ |

(A) and (B) can be checked by hand; the distances from $x_1$ to the other five points all equal $5=r_1+r_a$. Further $-\sum_a\langle F_a,x_a\rangle=0+15+4+4+4+8=35$ and $\sum_ar_a\lVert F_a\rVert_\infty=4+9+2+2+2+4=23$. Condition (C) holds, with largest norm exactly $1$. **[exact]** Hence

$$
N=35T,\qquad M=23T+18,\qquad \kappa_5\ge\frac{35T}{23T+18}.
$$

At $T=55$ the graph has $722$ vertices and $10760$ triangles and the ratio is $1925/1283>3/2$. The limit is $35/23$.

## 7. Dimension six

Seven strands with $r=(3,4,5,4,4,4,3)$, a period of $27$ steps and initial gains $C^0$ whose entries are multiples of $1/24$. The points, flows, period and initial gains are written out in the certificate program. Here $-\sum_a\langle F_a,x_a\rangle=115$, $\sum_ar_a\lVert F_a\rVert_\infty=75$, condition (C) holds, and **[exact]**

$$
N=115T+1,\qquad M=75T+35,\qquad \kappa_6\ge\frac{115T+1}{75T+35}.
$$

At $T=22$ the ratio is $2531/1685>3/2$. The limit is $23/15$. Since $\ell_1^5$ is the range of a norm-one projection of $\ell_1^6$, $\kappa_6\ge\kappa_5$ holds in any case; $23/15$ is larger than $35/23$.

## 8. Where the numbers come from

For pairwise intersecting balls $B(x_a,r_a)$, that is, under (A), let $\mu$ be the least factor such that the balls $B(x_a,\mu r_a)$ have a common point $c$. If $\sum_aF_a=0$ then **[derived]**

$$
-\sum_a\langle F_a,x_a\rangle=\sum_a\langle F_a,c-x_a\rangle\le\mu\sum_ar_a\lVert F_a\rVert_\infty ,
$$

so the limit ratio of section 5 is a lower bound for $\mu$. With equal radii the strands advance at equal speed, the graph is a path power, and the bound is twice the Jung constant, as on the page. Unequal radii give more: the supremum $e(E)$ of $\mu$ over all such families satisfies $e(\ell_1^5)\ge35/23$ and $e(\ell_1^6)\ge23/15$, while the Jung constant of both spaces is $3/4$.

The supremum satisfies $e(E)\le\lambda(E)$: embed $E$ isometrically in some $\ell_\infty(K)$, where pairwise intersecting balls have a common point $c$, and apply a projection $P$ onto $E$; then $\lVert Pc-x_a\rVert\le\lVert P\rVert\,r_a$. **[derived]**

The passage from a family of balls to a gain is not automatic, because of condition (C). The statement $\kappa(E)\ge e(E)$ is not proved here.

**[float]** A search over the dual configurations in dimension five (six sign vectors, and the types with fewer atoms) found no ratio above $35/23$. This suggests that templates with a constant flow along each strand cannot reach $15/8$ in dimension five. The search programs are not part of this archive and no exact certificate was produced.

## 9. Why $15/8$ is hard to reach: exact tightness fails

This section does not prove $\kappa_5<15/8$. It records what equality would require for the strategy that gives the upper bound.

For every sign vector $\varepsilon\in\{\pm1\}^5$ the real gain $\langle\varepsilon,g\rangle$ has triangle defects at most $1$, so there is a real potential $\phi_\varepsilon$ with $r_\varepsilon(e)=\langle\varepsilon,g_e\rangle+\phi_\varepsilon(x)-\phi_\varepsilon(y)\in[-1,1]$. The potential $u=\mathbb E_\varepsilon[\varepsilon\,\phi_\varepsilon]$ has residual $R_e=\mathbb E_\varepsilon[\varepsilon\,r_\varepsilon(e)]$, and for a closed flow $\varphi$

$$
A_5M-N=\sum_e\bigl(A_5\lVert\varphi_e\rVert_\infty-\langle\varphi_e,R_e\rangle\bigr),
$$

with every term nonnegative, since $\langle\varphi,R\rangle\le\mathbb E\lvert\langle\varphi,\varepsilon\rangle\rvert\le A_5\lVert\varphi\rVert_\infty$. **[derived]**

- *Shape of a tight edge.* $\langle\varphi_e,R_e\rangle=A_5\lVert\varphi_e\rVert_\infty$ holds exactly when $\varphi_e=m\,s$ with $m>0$ and a sign vector $s$, and $r_\varepsilon(e)=\operatorname{sgn}\langle s,\varepsilon\rangle$ for all $\varepsilon$. Indeed $\mathbb E\lvert\langle\varphi,\varepsilon\rangle\rvert$ is convex and even in each coordinate, and with four coordinates $\pm1$ and one equal to $t$ it is $(24+6\lvert t\rvert)/16$, which reaches $15/8$ only at $\lvert t\rvert=1$. **[derived]**
- *Adjacent tight edges.* Let $x,x'$ be adjacent and earlier than $v$, with tight edges $x\to v$ and $x'\to v$ of directions $s,s'$. Then $s$ and $s'$ differ in at most two coordinates. For the defect $D$ of the triangle, $r_\varepsilon(x,x')=\langle\varepsilon,D\rangle+\operatorname{sgn}\langle s,\varepsilon\rangle-\operatorname{sgn}\langle s',\varepsilon\rangle\in[-1,1]$. On the set $A$ of all $\varepsilon$ with $\langle s,\varepsilon\rangle>0>\langle s',\varepsilon\rangle$ this forces $\langle\varepsilon,D\rangle=-1$, so $\lVert D\rVert_1=1$ and all elements of $A$ agree on the support of $D$. If $s$ and $s'$ differ in three, four or five coordinates, no coordinate is constant on $A$. **[derived]**
- *The last vertex.* The neighbors of the last vertex of a perfect elimination order are pairwise adjacent. If all its flow edges were tight, with directions $s_e$ and masses $m_e$, conservation would give $\sum_em_es_e=0$; but $\langle s_e,s_{e'}\rangle\ge1$ for all pairs, so $\lVert\sum_em_es_e\rVert_2^2\ge5\sum_em_e^2>0$. **[derived]**

These statements exclude exact tightness only. They give no quantitative deficit that is independent of the template.

## 10. Programs and second reading

- `chordal-strand-lower-bound-certificate.py` (standard library, exact fractions). For $d=5$ with $T=1,2,13,55,120$ and $d=6$ with $T=1,2,22,60$ it builds $G_T$, checks the perfect elimination order, enumerates every triangle from the adjacency alone and checks its defect, checks that the flow is closed, compares the defects period by period, and confirms the closed forms of $N$ and $M$. It prints 59 lines beginning with `PASS` and ends with `RESULT: as stated`.
- `chordal-strand-lower-bound-second-reader.py` (standard library, numpy and scipy) was written from sections 3 to 7 alone by a second reader, who also checked sections 2 to 5 and 9 and the data of section 6 by hand. It builds the graphs by a separate routine, tests chordality by maximum cardinality search without using the order of creation, lists the triangles of the smaller graphs by brute force over all triples of vertices, and uses the values $T=77$ and $T=31$ that the first program does not. As an end-to-end control it also minimizes the largest edge residual over all potentials by a linear programme for $d=5$, $T=1,2,3$ and $d=6$, $T=1$: the optima $0.945946$, $1.173913$, $1.289855$ and $1.184466$ are above the values $35/41$, $35/32$, $35/29$ and $58/55$ of $N/M$, as Lemma 1 requires. **[float]** for the optima; everything else is exact.

The second reader did not recompute the data of section 7 independently of the certificate program: the points, flows, period and initial gains of dimension six were copied from it and then checked.

Run from the repository root:

~~~sh
python3 -B experiments/quantum-geometry/replay/chordal-strand-lower-bound-certificate.py
python3 -I experiments/quantum-geometry/replay/chordal-strand-lower-bound-second-reader.py
~~~

## 11. Open

- $\kappa_5<15/8$, or equality.
- An exact upper bound for $e(\ell_1^5)$, and the general inequality $\kappa(E)\ge e(E)$.
- The same question for $7\le d\le22$; the construction has not been tried there.
