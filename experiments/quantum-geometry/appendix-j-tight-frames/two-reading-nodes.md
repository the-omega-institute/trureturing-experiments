# The image of the completion curve under two readings

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-rational-table`, the paragraph on singularities of the image of two readings, and the sentences of the statement: at the generic point of each of the $24$ signed anchor curves the image has bidegree $(8,8)$, an ordinary quadruple point at the infinite corner and exactly $42$ ordinary nodes with both readings finite and nonzero; for the original four anchors of the $7884$ example all rational readings between anchors and completing lines lie in one anchor row or one completing-line column.

## 1. The implicit equation

The notation is that of [two-address-fibres.md](two-address-fibres.md). In the basis of three anchors (the two measured anchors first) write $Q,H$ and $U=Q-H$. The first completing line runs over the smooth conic $U(\ell)=0$. Parametrise it through one of its points by a quadratic vector $L(t)$, and put
$$B(t,s)=L(t)^{\mathsf T}HL(s),\quad N(t)=L(t)^{\mathsf T}QL(t),\quad N_i(t)=\bigl(L(t)^{\mathsf T}Qe_i\bigr)^2.$$
The ordered direction curve $W$ is $B(t,s)=0$, and the readings are $u=N_i(t)/N(t)$ for the first measured anchor against the first line and $v=N_j(s)/N(s)$ for the second measured anchor against the second line. Eliminating $t$ and then $s$ from $B$, $N_i-uN$ and $N_j-vN$ by two resultants gives a polynomial $M(u,v)$ of bidegree at most $(8,8)$. The program checks that both degrees are exactly $8$ and that $\operatorname{disc}_vM\neq0$, so $\Gamma:M=0$ is a reduced curve in $\mathbf P^1\times\mathbf P^1$ of arithmetic genus $49$.

By construction $M$ is the characteristic polynomial of $v$ over $\mathbb Q(u)$ in the function field of $W$, times factors in $u$ alone or in $v$ alone that come from common roots of the eliminated polynomials. Such factors are lines, of geometric genus zero, and the image of $W$ has geometric genus at most one. For a reduced curve with $c$ components of geometric genera $g_i$ the $\delta$-invariants add up to $p_a-1+c-\sum g_i$. So if the singular points of $\Gamma$ have total $\delta=48$, then $\sum g_i=c$, hence $c=1$: $M$ has no extra factor, its characteristic polynomial part is irreducible, and $(u,v)$ maps $W$ birationally onto $\Gamma$, which has geometric genus one. Sections 2 and 3 establish total $\delta=48$ at one point of each branch and, for the original anchors, at one prime. Birationality then also holds at the generic point of each branch and for the original anchors over $\mathbb Q$: if $(u,v)$ had degree $e>1$ there, the image would have bidegree $(8/e,8/e)$, and its reduction could not contain the image of the reduced curve $W$, of bidegree $(8,8)$.

## 2. The generic point of each branch

For each of the $24$ branches the program chooses a point of the anchor curve over $\mathbb F_{2003}$ at which $U$ is nondegenerate and the direction curve is smooth, computes $M$ there and checks:

- at the corner $(\infty,\infty)$ all terms of total degree below four vanish and the tangent cone is a binary quartic with four distinct linear factors, an ordinary quadruple point with $\delta=6$;
- each line $u=\infty$, $v=\infty$ meets $\Gamma$ in four further distinct points away from $0$, so these points are smooth;
- each line $u=0$, $v=0$ meets $\Gamma$ in four distinct points away from $\infty$, each with intersection multiplicity two;
- over every irreducible factor of $\operatorname{disc}_vM$, the common zeros of $M,M_u,M_v$ with $v$ finite have $uv\ne0$, and they are simple with nonzero Hessian, so they are ordinary nodes; there are $42$ of them.

So the special fibre $\Gamma_s$ has the quadruple point and $42$ ordinary nodes, with total $\delta=48$, and its other points on the four boundary lines are smooth.

The program also checks, at the same point, that $\det(H\operatorname{adj}(U)H-zU)$ has distinct roots, so the conics $U=0$ and $H=0$ meet in four distinct points, and that the lines $\langle\ell,Qe_1\rangle=0$ and $\langle\ell,Qe_2\rangle=0$ miss these four points (a resultant of two binary quadratics). These are open conditions, so they hold at the generic point of the branch as well.

Now take a discrete valuation ring of the function field of the branch centred at the chosen point, and let $\Gamma_\eta$ be the image over the generic point. Its bidegree is $(8,8)$, because the construction gives at most $8$ and the reduction has exactly $8$, and it is the birational image of $W_\eta$ (Section 1).

*The corner.* At a common point $\ell$ of $U=0$ and $H=0$ also $N=\ell^{\mathsf T}(U+H)\ell=0$, while the numerators $N_i,N_j$ do not vanish. So the four points $(\ell,\ell)$ of $W_\eta$ map to $(\infty,\infty)$, and $\Gamma_\eta$ has at least four branches there. Its multiplicity at this fixed point is at most the multiplicity $4$ of $\Gamma_s$, hence equal to $4$, and its tangent cone reduces to the four distinct lines of $\Gamma_s$. So $\Gamma_\eta$ has an ordinary quadruple point at $(\infty,\infty)$, with $\delta=6$. Since the multiplicity does not drop, blowing up the corner commutes with reduction. The strict transform of $\Gamma_s$ is smooth over the corner, so no other singular point of $\Gamma_\eta$ reduces to the corner.

*The nodes.* A singular point of $\Gamma_\eta$ reduces to a singular point of $\Gamma_s$, so to the corner or to one of the $42$ nodes. At a node $P$ the Hessian of $M$ is a unit, so by Hensel's lemma the system $M_u=M_v=0$ has exactly one solution in the residue class of $P$. Hence at most one singular point of $\Gamma_\eta$ reduces to $P$, and such a point has nonzero Hessian, so it is an ordinary node. The normalization $W_\eta$ has genus one, so the $\delta$-invariants of $\Gamma_\eta$ add up to $48$. The corner gives $6$, so every one of the $42$ nodes of $\Gamma_s$ is the reduction of a node of $\Gamma_\eta$. Their coordinates are finite and nonzero because those of their reductions are.

So at the generic point of each branch, in characteristic zero, $\Gamma$ has exactly an ordinary quadruple point at $(\infty,\infty)$ and $42$ ordinary nodes in $\mathbf G_m^2$.

## 3. The original anchors

For the original four anchors (scale $1$, original signs) and each of the six pairs of measured anchors, in both orders, the program repeats the checks of Section 2 at a prime $p\ge2003$ for the reduction of the actual anchor, and also checks that the $42$ nodes have distinct abscissas. Over $\mathbb Q$ it then computes $M$ from a rational point of the conic $U=0$ and
$$S=\operatorname{sqfree}\gcd\bigl(\operatorname{disc}_vM,\operatorname{Res}_v(M,M_u)\bigr),$$
and checks that $\deg S=42$ and that $S$ is a product of irreducible factors of degrees $6,6,30$. It also checks that the leading coefficient $[v^8]M$, of degree four in $u$, has no rational root.

Let $(u_0,v_0)$ be a finite rational point of $\Gamma$ that is singular. If $[v^8]M(u_0)\ne0$, then $u_0$ is a common root of $\operatorname{disc}_vM$ and $\operatorname{Res}_v(M,M_u)$, hence a rational root of $S$, which has none. The other case is excluded by the last check. So every finite rational point of $\Gamma$ is smooth and has exactly one preimage on the smooth model of $W$, which is then rational. But the direction curve of the original anchors has no rational point ([direction-quartic-reciprocity.md](direction-quartic-reciprocity.md)). Hence no real completion of the original anchors has rational readings at two pairs (anchor, completing line) that differ in both the anchor and the line. A set of edges of the bipartite graph between four anchors and three lines in which every two edges share an endpoint is a star, so the rational readings lie in one anchor row or one completing-line column.

## 4. Real nodes

For the original anchors the program isolates the real roots of $S$, computes the ordinate of each node as the rational function $v=A(u)/D(u)$ obtained from resultants of $M_v$ with $M+ev$ and $M+e$, and decides the sign of $M_{uv}^2-M_{uu}M_{vv}$ with interval arithmetic. A positive sign gives two real branches, hence two real completions with the same readings, and a negative sign an isolated real node. The counts of real crossing, isolated real and nonreal nodes are:

| anchor pair | real crossing | isolated real | nonreal |
|---|---:|---:|---:|
| 12 | 18 | 2 | 22 |
| 13 | 10 | 2 | 30 |
| 14 | 20 | 4 | 18 |
| 23 | 9 | 1 | 32 |
| 24 | 20 | 2 | 20 |
| 34 | 11 | 1 | 30 |

## Program

[two-reading-nodes.gp](two-reading-nodes.gp) (PARI/GP 2.15.4) prints the $24$ generic certificates, the $12$ certificates for the original anchors and the six rows of real counts, and ends with `PASS 48 checks`:
```sh
gp -q -s 100000000 two-reading-nodes.gp
```

First posted as a discussion comment on the book repository.
