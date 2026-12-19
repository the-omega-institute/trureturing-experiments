# Sharp affine endpoints for two native resets

Take the Hopf ray \(r=q i\bar q\) of a unit quaternion lift \(q\). Use the native shortest-arc loop on the rational representatives \((3,0,0,0),(-1,2,-2,0),(1,0,2,-2)\), followed by its reverse. Their transports are conjugations by \(H=(1+i+j+k)/2\) and \(\bar H\). In particular \(H\) cycles \(i,j,k\) to \(j,k,i\).

The first phase is one of \(p_b,p_b i\) with \(p_0=1\) and \(p_1=(4+3i)/5\). The second phase is one of \(P,Pi\) with \(P=(3+4i)/5\). Write \(b\) for the first block and \(\sigma,\tau\in\{1,-1\}\) for the two choices within each phase pair. The joint law can depend on the initial lift. At every lift the first sign is balanced inside each block and the second sign is fair after averaging over the first choice. These marginals make both standalone, reset-input pure-ray maps fully depolarizing. The second sign can be biased conditionally on the first history.

Let \(c=7/25\), \(d=24/25\), \(x_0=j\) and \(x_1=cj+dk\). The branch terminal ray in the initial lift frame is
\[
  \tau(-ci+d\sigma x_b).
\]
In fact the second phase acts on \(H i\bar H=j\), taking it to \(\tau(-cj+dk)\). The reverse transport takes this vector to \(\tau(-ci+dj)\), and conjugation by the first phase gives the branch formula. The two choices within each first block give opposite midpoint rays. The two choices on a standalone second input also give opposite rays.

## Affine targets and their attainable amplitudes

Fairness of \(\tau\) implies that the mean endpoint is tangent to the initial ray. If an endpoint descends to the ray and has a Bloch-affine extension \(r\mapsto Mr+t\), then \(r\cdot(Mr+t)=0\) for every unit \(r\). Applying the identity at \(r\) and \(-r\) gives \(t=0\). Evaluating the remaining quadratic form on the coordinate axes and pairwise sums of axes gives \(M+M^T=0\). Thus the endpoint has the form \(r\mapsto a\times r\) for a fixed \(a\in\mathbb R^3\).

Write the desired endpoint in the initial lift frame as \(yj+zk\). Its two block moments \(m_b=\sum_{\sigma,\tau}\sigma\tau\Pr(b,\sigma,\tau)\) are uniquely specified by the branch formula,
\[
 m_0=\frac{y}{d}-\frac{cz}{d^2},\qquad m_1=\frac{z}{d^2}.
\]
If \(w_b\) is the first block probability, then \(|m_b|\le w_b\). Conversely, every \(w_b\) with \(w_0+w_1=1\) and those two bounds supports the required coupling
\[
 \Pr(b,\sigma,\tau)=\frac{w_b+\sigma\tau m_b}{4}.
\]
This coupling has each first sign conditionally fair inside a nonzero block and each second sign fair.

For equal fixed block weights, the feasible tangent vectors obey \(\max(|m_0|,|m_1|)\le1/2\). Both coefficient rows of the moment map have length \(1/d^2\). The largest centered disk inside this parallelogram therefore has radius \(d^2/2=288/625\). If the block weights may vary with the full lift, the condition is \(|m_0|+|m_1|\le1\). Its four linear inequalities use the signed sums of the coefficient rows. The longest of those normals has squared length
\[
 d^{-2}+(1+c)^2 d^{-4}=(125/72)^2,
\]
so this larger polygon contains a maximal centered disk of radius \(72/125\). The choice \(w_b=|m_b|+(1-|m_0|-|m_1|)/2\) attains that disk including its boundary.

For the target \(a\times r\), each endpoint has length at most \(\|a\|\), with equality for any ray perpendicular to \(a\). The representative change \(q\mapsto q e^{i\theta}\) rotates its initial-frame coordinates through every angle in the tangent plane. Consequently each largest disk gives the sharp bound for a realization at **every** representative. The equal-weight bound is also sharp if the first block weights may depend on the ray alone. At a perpendicular ray, every lift shares the same weights, so the separate maxima of \(|m_0|\) and \(|m_1|\) over that fiber both impose \(w_b\ge \|a\|/d^2\). Their sum gives \(\|a\|\le d^2/2\), and equal weights achieve equality.

## Complete positivity

For \(\eta=\|a\|\), the Bloch linear part is equivalent by unitary frame rotations to \(\operatorname{diag}(\eta,\eta,0)\). Its normalized Choi eigenvalues are \((1+2\eta)/4,1/4,1/4,(1-2\eta)/4\), as obtained by diagonalizing in the Bell basis. The native model with full-lift-dependent block weights therefore realizes every allowed affine endpoint through \(\eta=72/125\), including positive Bloch-ball maps that fail complete positivity when \(\eta>1/2\). This uses access to the initial lift when assigning the joint law. The fixed-probability midpoint simulator with CPTP branches is a separate model. [Planar midpoint simulator](ch39-planar-midpoint-memory.md)

At the native boundary take \(q=1\) and \(a=\eta(4j+3k)/5\) with \(\eta=72/125\). The moments are \((1/2,-1/2)\), and the minimum normalized Choi eigenvalue is \(-19/500\). The replay computes this rational law, checks both standalone calibrations at sampled representatives, and tests rational witnesses outside the two sharp radii. The full-fiber bounds follow from the disk argument above. [Two-step phase memory](ch39-two-step-phase-memory.md)

Run from the repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-native-affine-endpoints.py
