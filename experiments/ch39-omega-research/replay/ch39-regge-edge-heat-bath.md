# Full conditional updates for the periodic Regge lattice

In the full squared-edge model, use the canonical radial representation with density proportional to $e^{-V(q)}$ on the cone of fat Euclidean configurations. Its shape marginal equals that of squared-edge Lebesgue measure with $V\le1$. Fix every edge except one squared length $t$. For an exterior with a nondegenerate feasible interval $[a,b]$, the conditional density in $dt$ is proportional to $e^{-v(t)}$, with $v(t)$ the sum of the incident simplex volumes. The remaining simplices contribute a common constant. Among the 256 edges advancing along a given subset of axes no two occur in one simplex, so all their conditional draws are independent given the other 14 groups. This factorization uses the canonical representation. [Radial reduction and lattice incidence](ch39-regge-lattice-sampler.md)

In one incident simplex take two base vectors along the fixed triangle opposite the free edge. Write $B$ for their $2\times2$ Gram matrix and $p_1,p_2$ for the tangential projections of the other two vertex vectors from the same origin. Their squared normal heights $h_1^2,h_2^2$ are fixed. If $s_1,s_2$ are their squared lengths and $c=s_1+s_2-2p_1\cdot p_2$, the Schur complement gives
$$
 d(t)=\det B\,[h_1^2h_2^2-(t-c)^2/4].
$$
Intersect $t>0$ and $d(t)\ge\max(t,Q)^4/16$ over the incident simplices, where $Q$ is the largest of the other nine squared lengths in each simplex. These are intervals by concavity of the left side and convexity of the right side. The strict positive heights, the positive definite base and the fatness inequality ensure the Gram matrix is positive definite throughout. An interior feasible point brackets each endpoint against the first zero of an incident determinant (or zero squared length). A fiber of zero width does not carry a conditional Lebesgue density.

Let $n$ be the number of incident simplices. Their volumes are $\sqrt{d(t)}/24$. The all-fat-simplex derivative estimate gives $0\le-v''(t)\le n/6$ throughout the interval. With $m$ equal pieces and $L$ the linear interpolant of $v$, the secant error is bounded by
$$
 0\le v(t)-L(t)\le D=\frac{n(b-a)^2}{48m^2}.
$$
For a piece of width $h$ and endpoint values $l_0,l_1$, put $s=|l_1-l_0|$. Its mass under $e^{-L}$ is $he^{-\min(l_0,l_1)}(1-e^{-s})/s$, taking the last ratio as one at $s=0$. Select a piece by these masses. Starting at its lower-energy end, take the fraction $-\log[1-u(1-e^{-s})]/s$ for uniform $u$, using $u$ itself on a flat piece. Accept $t$ with probability $e^{L(t)-v(t)}$ and repeat on rejection. The accepted density is proportional to $e^{-v(t)}$. Acceptance per proposal is at least $e^{-D}$, hence at most $e^D$ proposals are needed in expectation. Choosing $m\ge(b-a)\sqrt{n/(48\log 2)}$ gives at most two proposals in expectation per edge. This bounds the local cost conditional on the exterior. It gives no mixing rate for successive sweeps. [Secant estimate](ch39-regge-parity-fibers.md)

The floating-point replay independently forms the unreduced $4\times4$ Gram determinants and integrates the resulting density by 64-point Gauss–Legendre quadrature. Each row below uses 8 secants and 8,192 independent conditional draws for a single edge, after setting the total volume to 1,920. A separate update refreshes a complete 256-edge group using the adaptive two-proposal bound and rechecks all 6,144 simplex constraints. The positive and negative labels refer to starting curvature.

| Exterior and edge mask | Incident simplices | Acceptance by quadrature | Observed acceptance | Mean by quadrature | Sample mean | Proposals for the full group |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Equilateral, 7 | 12 | 0.9815881 | 0.9801388 | 2.0799286 | 2.0786675 | 269 |
| Positive, 1 | 24 | 0.9976845 | 0.9970789 | 4.1494273 | 4.1462907 | 267 |
| Negative, 15 | 24 | 1.0000000 | 1.0000000 | 5.4772197 | 5.4772197 | 256 |

The negative profile's conditional interval is about $1.19\times10^{-5}$ wide. Even an independent draw on that interval can move the edge only that far at the specified exterior. The written conditional identity uses exact arithmetic. The numerical endpoints and quadrature are approximations, and the signs of the physical first and third curvature moments remain open. [Sampler and numerical checks](ch39-regge-edge-heat-bath.py)
