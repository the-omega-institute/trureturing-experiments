# Uniformly negative curvature with 512 freely varying squared edges

Select the 512 even-start three-step edges on the periodic $4^4$ Freudenthal triangulation. Normalize all 3328 retained squared lengths to one. Each of the 6144 four-simplices has one variable squared edge $t$ in position $(0,3)$ or its reverse $(1,4)$. The 512 variables may take different values. The common interval is cut out by $t(8-3t)\ge\max(1,t)^4$. Indeed $\det G=t(8-3t)/16$, and the Euclidean simplex is nondegenerate on the resulting interval. Its lower endpoint is $(4-\sqrt{13})/3$ and its upper endpoint solves $t^3+3t=8$. [Lattice incidences and physical conditional measure](ch39-regge-parity-fibers.md)

Denote the area of a triangle through the variable edge by $A(t)=\sqrt{t(4-t)}/4$. Each of the other seven triangles has area $A_0=\sqrt3/4$. Let $\theta_0,\theta_1,\theta_2$ be the dihedral angles at triangles containing zero, one, or two endpoints of the variable edge. Their cosines, in that order, are
$$
  1-3t/4,\qquad \sqrt{t/(8(3-t))},\qquad (2-t)/(2(3-t)).
$$
For example, take vertex zero as origin, let the rows of $P$ be $(-1,-1,-1,-1)$ followed by the four coordinate rows, and form $(\det G)PG^{-1}P^\top$. Its diagonal entries are $1/2$ at the variable endpoints and $t(3-t)/4$ at the other vertices. The three off-diagonal entries by pair type (both endpoints, one endpoint, neither endpoint) are $(3t-4)/8,-t/8,t(t-2)/8$. Negate each off-diagonal entry and divide by the geometric mean of the two diagonal entries to obtain the cosines opposite those pairs.

Of the three triangles through the variable edge, two have valence four and one has valence six. The other seven have reciprocal valences summing to $17/12$. Splitting the global $2\pi$ at each hinge among its incident simplices gives the local contribution
$$
 F(t)=A_0(17\pi/6-\theta_0-6\theta_1)+A(t)(4\pi/3-3\theta_2).
$$
The Euclidean Schläfli identity cancels the sum of the angle derivatives weighted by area. Thus $F'=A'(4\pi/3-3\theta_2)$. The full interval lies in $[1/8,13/8]$, on which $A$ and $\theta_2$ increase. The maximum occurs at $t=(2-6c)/(1-2c)$ with $c=\cos(4\pi/9)$ and lies between $-0.032577$ and $-0.032576$. An independent interval subdivision of the displayed score on the enclosing interval also yields $F(t)<-0.0325$. The simplex volume is $v(t)=\sqrt{t(8-3t)}/96\le1/(24\sqrt3)$.

Summing over all 6144 simplices gives the uniform bound
$$
 T=\frac{S_R}{\sqrt V}
 < -0.0325\sqrt{6144\cdot24\sqrt3}<-16.42 .
$$
Every positive normalized weighting on this entire fiber therefore has negative first and third curvature moments, including the physical weight proportional to $V^{-1920}$. Fixing the retained ratios to these exact values selects a single point of the 3327-dimensional outer section. Integrating over the outer measure is still needed to determine the signs of the full moments. [Interval verification](ch39-regge-equilateral-fiber.py)
