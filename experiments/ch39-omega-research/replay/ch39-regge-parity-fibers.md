# Integrating 512 squared edges in the physical Regge shape law

Take the $4^4$ periodic Freudenthal triangulation with positive Euclidean simplex Gram matrices, $\det G_\sigma\ge Q_\sigma^4/16$, squared-edge Lebesgue measure and $V\le1$. Here $Q_\sigma$ is the largest squared edge of the simplex. Select each forward edge advancing by one unit on exactly three axes whose starting vertex has even coordinate sum. A four-simplex is a chain of four ordered steps. The two eligible three-step edges start at the first and second chain vertices, which have opposite parity even across the periodic seam. Thus every simplex contains exactly one selected edge. There are $128\cdot4=512$ selected edges, each in twelve simplices. All counts use unoriented physical edges.

Write the $3328$ remaining squared edges as $y$ and the selected ones as $t_e$. Separate a common positive scale by the section $\sum_i y_i=1$. At each feasible $y$ the fiber is a product of intervals $I_e(y)$, since each simplex constraint uses just one selected coordinate and its feasible set is convex. Convexity follows from concavity of $\det(G)^{1/4}$ on positive semidefinite Gram matrices and convexity of the largest squared edge. Each interval is bounded by its incident simplex constraints. The common scale integrates to a weight proportional to $V(y,t)^{-1920}$ on the section. The section's linear Jacobian is constant. [Physical cutoff and local curvature integrals](ch39-regge-local-moment-integral.py)

Write $v_e(t_e)$ for the sum of the volumes of its twelve simplices at the fixed $y$. In each simplex split the curvature into hinge terms $A_h(2\pi/n_h-\theta_{\sigma h})$, where $n_h$ is the full incidence count. Their sum over the same twelve simplices defines $s_e(t_e)$. Then $V=\sum_e v_e$ and $S_R=\sum_e s_e$, even for a hinge shared by simplices belonging to different groups. For $k=0,1,3$ put $p_k=1920+k/2$ and
$$
 A_{ej}(u)=\int_{I_e(y)} s_e(t)^j e^{-u v_e(t)}\,dt,\qquad
 J_k(y)=\frac{k!}{\Gamma(p_k)}\int_0^\infty u^{p_k-1}[z^k]\prod_e
 \left(\sum_{j=0}^k\frac{z^j}{j!}A_{ej}(u)\right)\,du .
$$
For $T=S_R/\sqrt V$, the desired physical moment is $\int J_k(y)\,dy/\int J_0(y)\,dy$, integrating over the feasible $3327$-dimensional section of retained coordinates. This follows from the gamma integral for $V^{-p_k}$ and the multinomial expansion of $S_R^k$. The global bound on $|T|$ and finite cutoff volume give absolute integrability; alternatively each of the finitely many local score monomials is bounded after division by $V^{k/2}$ by the fatness area bound. The formula leaves one-dimensional conditional integrals and a signed outer integral. It does not give the signs of the first and third moments.

## Uniform control of a secant approximation

In one simplex let $B$ be the largest fixed squared edge, $t$ the free squared edge, and $A$ the area of the triangle opposite the free edge. Fix its three vertices in a plane. The squared normal heights $h_1^2,h_2^2$ and tangential projections of the two other vertices are fixed by their distances to this triangle. If $c-t/2$ denotes the inner product of their two normal projections, then
$$
 d(t)=\det G=K-4A^2(c-t/2)^2,\qquad K=4A^2h_1^2h_2^2 .
$$
Indeed the Gram block of two edges spanning the opposite triangle has determinant $4A^2$. If $s$ is the sum of that triangle's three squared edges, the mean squared distance to its vertices gives $h_j^2\le B-s/9$. Heron's identity gives $4A^2\le s^2/12$. As $0<s\le3B$, these inequalities give $K\le B^4/3$ and $A^2\le3B^2/16$. Fatness now yields $t^4/16\le d(t)\le B^4/3$, hence $t<(49/32)B$. For a lower bound, omit one endpoint of the free edge. The remaining tetrahedron has six fixed squared edges at most $B$. Its Gram matrix relative to the equilateral tetrahedron has trace equal to half their sum, at most $3B$, so its Gram determinant is at most $B^3/2$. The missing endpoint has squared normal height at most $t$, its distance squared from the other endpoint. Thus $B^4/16\le d(t)\le t B^3/2$, giving $t\ge B/8$.

For a single simplex $v=\sqrt d/24\ge B^2/96$, and direct differentiation gives $0\le-v''=A^2K/(24d^{3/2})\le1/6$. Partition $I_e(y)$ into $m$ equal subintervals and linearly interpolate $v_e$ at their endpoints. Call the sum of all the interpolants $L$. In a single simplex each subinterval has length at most $(45/32)B/m$, so its secant error is at most the squared length divided by 48. The secant itself is at least $B^2/96$. Since $2(45/32)^2<4$, summing yields
$$
 L\le V\le(1+4/m^2)L .
$$
The normalizer computed with $L^{-1920}$ therefore lies between the physical normalizer and $M=(1+4/m^2)^{1920}$ times that value, using the same section measure in both. The raw density ratio lies in $[M^{-1},1]$. Normalization gives a total variation bound $(\sqrt M-1)/(\sqrt M+1)$ by the bounded-tilt inequality. This also bounds the change in the law of the actual $T$ under the two weights. With $m=4096$ the normalizer ratio is below $1.000458$ and the total variation bound is below $0.000115$. The outer integrals and the numerical value of either normalizer remain to be evaluated. [Exact incidences and constants](ch39-regge-parity-fibers.py) · [Bounded-tilt inequality](ch39-proton-hidden-cycle.md)
