# A sharp local edge ratio and the cost of global half-normal rejection

The physical canonical law has density proportional to $e^{-V}$ with respect to Lebesgue measure in the 3840 positive squared lengths, restricted to fat Euclidean configurations. Its shape marginal is the prescribed Regge law. Write $n_e$ for the number of simplices incident on edge $e$ and $Q_\sigma$ for the largest squared length in a simplex. Fatness gives $V_\sigma\ge Q_\sigma^2/96$. The maximum squared dominates the average of the ten squared coordinates squared, so
$$
 V\ge H(q)=\frac1{960}\sum_e n_e q_e^2.
$$
Draw each $q_e$ independently as the absolute value of a centered Gaussian of variance $480/n_e$. Reject inadmissible configurations. On admissible input accept with probability $\exp(H-V)$. The resulting density in exact arithmetic is proportional to $e^{-V}$ on the cone, with positive acceptance since the regular configuration has a strictly feasible neighborhood. Successive accepted configurations are independent. [Radial law and sign tests](ch39-regge-lattice-sampler.md)

## Sharp geometry of one simplex

Normalize its largest squared edge to one and call the smallest $m$. At fixed $m$, mark its two endpoints. Average the squared distances over the permutations of the other three vertices and the exchange of the marked endpoints. The Gram matrix anchored at one vertex is linear in the squared distances. Relabeling leaves the determinant unchanged since it preserves the squared simplex volume. Concavity of $\det^{1/4}$ on positive definite matrices shows that averaging can only increase the determinant. In the averaged simplex write $a\le1$ for a squared distance from a marked to an unmarked vertex and $b\le1$ for the squared distances between unmarked vertices. From the midpoint of the marked segment, the three vectors to the other vertices lie perpendicular to that segment. Their Gram matrix has diagonal $a-m/4$ and off-diagonal $a-m/4-b/2$. Including the edge vector gives
$$
 \det G_{\rm avg}=\frac{mb^2}{4}(3a-3m/4-b).
$$
Maximize first in $a$ by taking $a=1$. The derivative of $b^2(3-3m/4-b)$ is $b(6-3m/2-3b)>0$ for $0<b\le1$. The determinant of the original simplex is thus at most $m(8-3m)/16$. Fatness requires at least $1/16$, so $m\ge(4-\sqrt{13})/3$. The bound is attained with the other nine squared edges equal to one, where the displayed Gram matrix is positive definite. The largest-to-smallest squared-edge ratio in any one simplex is therefore at most $R=4+\sqrt{13}$. [One varying edge at the equilateral exterior](ch39-regge-equilateral-fiber.md)

## Independent pair constraints on the full lattice

At every start vertex $x$, label the 15 outgoing edges by their nonempty axis masks. If $x_1$ is even, pair each nonempty mask lacking axis 1 with the same mask augmented by axis 1. The masks are nested and both edges occur in a simplex whose ordered steps first traverse the smaller mask. This gives seven pairs and leaves the one-step edge along axis 1. At odd $x_1$ use axis 2 instead. For each even $x_1$, pair its remaining edge with the remaining axis-2 edge at $x+e_1$. They are consecutive edges in an ordered simplex. The periodic shift maps the 128 even starts bijectively to the 128 odd starts. This uses every edge exactly once, in $7\cdot256+128=1920$ disjoint pairs.

For any such pair, the ratio of independent half-normals with positive scale ratio $s$ has distribution $s|C|$ for standard Cauchy $C$. The probability that its value lies in $[1/R,R]$ is
$$
 \frac2\pi\{\arctan(R/s)-\arctan(1/(Rs))\}.
$$
It is largest at $s=1$: the difference of the two angles lies in $(0,\pi/2)$ and its tangent is $(R-1/R)/(s+1/s)$. Thus each pair passes with probability at most $p=4\arctan(R)/\pi-1$. The proposal coordinates are independent across pairs. Every successful proposal passes all the pair tests, giving
$$
 \Pr(\text{accept})\le p^{1920}<1.54\times10^{-152}.
$$
The replay verifies all pairs against the actual 6144 simplex incidence lists and certifies the last inequality with rational alternating arctangent bounds. This upper bound applies to arbitrary choices of positive scales for independent centered half-normal proposals on squared lengths. Correlated proposals and other distribution families require their own bounds. [Arithmetic, incidence check and one-trial rejection rule](ch39-regge-independent-proposal.py)

If all $K$ independent accepted samples satisfy $T=S_R/\sqrt V\le-27$, the one-sided 95% binomial lower confidence limit for that event probability is $0.05^{1/K}$. Using the global bound $T<98$, the existing sufficient sign threshold for an odd moment of order $j$ is $98^j/(98^j+27^j)$. The all-event test passes that threshold for $K=13$ at order one and $K=145$ at order three. These are conditional sample counts, not empirical sign determinations. The rejection ceiling quantifies the cost of obtaining even one such independent sample from this proposal.
