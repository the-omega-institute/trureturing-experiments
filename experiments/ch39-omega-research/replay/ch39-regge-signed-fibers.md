# Open sets of retained shapes with opposite conditional curvature signs

In the periodic $4^4$ Regge model take the same 512 free three-step edges with even starting parity. Each selected edge occurs in six chains starting at its first endpoint and six chains whose first step is the missing coordinate axis. The six orders of its three axes enumerate both groups. Thus the incident simplices can be paired by opposite starting parity at the same free squared length $t$. The signed hinge contributions of a pair can be bounded jointly even if either simplex by itself has the other sign. [Selected edges and physical conditional weight](ch39-regge-parity-fibers.md)

Use either of two choices of centers for the retained squared lengths. The negative choice has every center equal to one. For the positive choice a forward edge of step count $j$ starting at parity $\epsilon=(-1)^{\sum x_i}$ has center
$$
 q_0(x,j)=L_j[1+(11/100)\epsilon(1+(-1)^j)],\qquad
 (L_1,L_2,L_3,L_4)=(1,13/10,59/40,6/5).
$$
In both cases allow **each retained coordinate** to differ from its center by at most $10^{-8}$ after fixing the common scale. The free coordinates remain subject only to physical admissibility. The centered shapes satisfy the fatness inequality strictly even on the smaller box in which the free edges are also within $10^{-8}$ of their centers. On a linear scale section fixing one retained one-step edge to unity, both exterior boxes therefore have positive measure under the physical shape law.

For a pair at the same $t$ write $f$ for its combined hinge action and $w$ for its summed volume. The following are rigorous simultaneous bounds wherever both simplices are admissible.

| Retained centers | Pair score | Pair volume | Total $T$ |
| --- | --- | --- | --- |
| Equal lengths | $f<-0.064$ | $w<0.049$ | $T<-16$ |
| Parity-dependent lengths above | $f>0.005$ | $w<0.075$ | $T>1$ |

To verify them, all fixed squared lengths are represented by intervals covering the stated box. For a simplex let $G$ be its Gram matrix and $Q$ its maximum squared length. If the upper endpoint of $16\det G$ is strictly below a lower bound for $Q^4$, discard the interval in $t$. In any other interval compute the ten contributions $A_h(2\pi/n_h-\theta_{\sigma h})$ using positive-volume Gram normals and the full incidences $n_h=4,6$. Bisect until the joint score and volume obey the tabulated bounds or one member of the pair is excluded. The initial $[0,4]$ contains every admissible $t$ since the largest fixed edge coordinate is below two and fatness requires $t<(49/32)\max_{\rm fixed}q$. Summing the one-sided scores over 3072 pairs and dividing by the square root of their total volume yields the last column. [Interval replay and interior-volume checks](ch39-regge-signed-fibers.py)

For every exterior in these open boxes the conditional support has nonempty interior. The conditional first and third moments under $V^{-1920}$ have the same strict sign as the whole fiber in their respective boxes. The outer integral thus receives contributions of both signs, even after the entire 512-variable inner integral is done exactly. The signs of the full moments depend on their magnitudes and the joint distribution of the retained coordinates.
