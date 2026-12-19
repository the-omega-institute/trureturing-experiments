# Cycle dynamics for the finite comparison graph

Fix a finite graph with positive definite trace-one densities \(\rho_v\), one link per oriented edge, and the inverse link on the reverse edge. Put \(P_v=\rho_v/\sqrt{\det\rho_v}\) and \(S_v=P_v^{1/2}\). The compatible links are \(g_{vw}=S_w k_{vw}S_v^{-1}\) with independent \(k_{vw}\in SU(2)\), subject to any explicitly prescribed edges. Their trace factors are \(\sqrt{\det\rho_v/\det\rho_w}\) and telescope to one around a loop. This is the single-transport assumption. [Experiment #3395](https://github.com/the-omega-institute/trureturing-experiments/tree/f8d007e50ed1573754a74e9cc62d5231b8ff1cfc/experiments/quantum-geometry/lorentz-spin-link-identifiability) · [Normal form and trace factor, #43529](https://github.com/the-omega-institute/trureturing/issues/43529)

## Action and gauge symmetry

Choose simple cycles \(f\) as faces and weights \(w_f>0\). Write \(K_f\) for the ordered rest-frame loop, multiplying later edges on the left. Its spin loop is \(H_f=S_vK_fS_v^{-1}\) at base vertex \(v\). If \(\Lambda\) denotes the four-dimensional Lorentz action, define
\[
\mathcal E=\sum_f w_f V(K_f),\qquad
V(K)=1-\left(\frac{\operatorname{tr}K}{2}\right)^2
=\frac{4-\operatorname{tr}\Lambda(H)}{4}
=\frac{1-\cos\theta}{2}.
\]
Here \(\theta\in[0,\pi]\) is the principal rotation angle. In the rest frame the Lorentz action is \(\operatorname{diag}(1,R)\) with \(R\in SO(3)\), which proves the last two equalities. A triangle with one free edge is a minimal example on a simple graph. For dynamics in auxiliary time, use negative gradient flow of \(\mathcal E\) with a product of bi-invariant \(SO(3)\) metrics on the free edges. Its equilibria are the stationary configurations and its energy derivative is \(-\|\nabla\mathcal E\|^2\). The ordered-loop trace is the standard lattice gauge action construction. [Wilson, 1974](https://doi.org/10.1103/PhysRevD.10.2445)

Independent vertex changes \(h_v\in SL(2,\mathbb C)\) act on \(P_v\) by congruence and send \(g_{vw}\) to \(h_wg_{vw}h_v^{-1}\). Then \(q_v=(S'_v)^{-1}h_vS_v\in SU(2)\) and \(k_{vw}\mapsto q_w k_{vw}q_v^{-1}\). With numerical densities fixed, \(h_v=S_vq_vS_v^{-1}\) gives the full rest-frame gauge group. Conjugation at the base, reversing the cycle, and independent edge-lift sign changes leave \(V\) invariant. The flow is equivariant under time-independent frame changes because the product metric is invariant under left and right multiplication. Pinned edges transform as boundary data. The subgroup preserving the pinned values acts within a fixed boundary problem.

## One face and free face variations

With one free edge occurring once, its variation can produce every tangent to \(K_f\). Write \(K=aI+B\) with \(a=\operatorname{tr}K/2\) and \(B\in\mathfrak{su}(2)\). Along \(e^{tY}K\) the derivative is \(-a\operatorname{tr}(YB)\). Nondegeneracy of the trace pairing implies stationarity exactly when \(B=0\) or \(a=0\). Thus \(K=\pm I\) is physically flat and minimizes \(V\), while \(a=0\) gives a physically nonflat half-turn at the global maximum. On \(\theta<\pi\), stationarity implies physical flatness. A smooth conjugacy-class potential on \(SO(3)\) always has a half-turn stationary class. Its lift has an even trace-coordinate profile near \(a=0\), by conjugation and sign invariance.

The same differentiation gives a sum of face derivatives at each free edge. When a face has a free edge occurring once and exclusive to it, that face must be stationary individually. Two distinct simple unoriented cycles each have an exclusive edge when all the edges are free. More generally, individual stationarity follows when the face-holonomy differential is surjective. For any all-free graph with the chosen positive-weight action, zero energy is attainable by assigning identity rest rotations. All global minima therefore have flat designated faces. Flat designated faces imply flatness on all graph cycles whenever their relators normally generate the graph fundamental group.

## Exact competing faces

Reuse \(S_0=I\), \(S_1=\operatorname{diag}(2,1/2)\), \(S_2=\frac14\begin{pmatrix}5&3\\3&5\end{pmatrix}\), and \(K=\frac15\begin{pmatrix}3&4\\-4&3\end{pmatrix}\) from #3395. Take \(J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}\) and add \(S_3=\operatorname{diag}(1/2,2)\) with \(\rho_3=S_3^2/\operatorname{tr}S_3^2\). The original triangle loop \(K\) costs \(16/25\) and has derivative \(24/25\) along the left generator \(J\) on the closing edge. Replacing \(K\) by \(J\) gives a stationary loop of Lorentz trace zero with the original endpoint densities and trace factors.

Use three paths from \(0\) to \(1\), namely \(p_0=(0,1)\), \(p_1=(0,2,1)\), and \(p_2=(0,3,1)\). Assign their ordered rotations \(U,K,K^{-1}\), putting \(I\) on the first edges of \(p_1,p_2\). Let \(f_{ij}\) traverse \(p_i\) followed by the reverse of \(p_j\).

- Fix \(p_1,p_2\) and include \(f_{01},f_{02}\) with unit weights. Write \(s\) for the scalar coordinate of \(U\) and \(j\) for its coefficient on \(J\). The cost is \(2-2[(3s/5)^2+(4j/5)^2]\) and \(s^2+j^2\le 1\). The unique physical minimizer is \(U=\pm J\), with cost \(18/25\). Both faces have Lorentz trace \(64/25\) and their axial derivatives at the lift \(J\) are \(24/25,-24/25\).
- Free every edge, add \(f_{12}\), and take weights \((14,14,25)\). At \(U=I\), the loops are \(K^{-1},K,K^2\) and their Lorentz traces are \(36/25,36/25,196/625\). In edge order \((01,02,21,03,31)\), the three weighted axial derivative rows are \((336/25)\) times \((-1,1,1,0,0),(1,0,0,-1,-1),(0,-1,-1,1,1)\). These rows sum to zero and each transverse derivative vanishes. This stationary point is a saddle. Along \(U=\exp(tJ)\) the second derivative is \(56[(3/5)^2-(4/5)^2]<0\). Along either transverse unit generator at \(U=I\) it is \(56(3/5)^2>0\). The third face is constant along those variations.

The face list, weights, metric, boundary pins, and choice of physical flatness are inputs to this graph model. Densities supply the rest frames and edge trace factors through the compatibility formula. Extra edge probes can restrict the allowable variations. A spacetime interpretation would require a coframe, a relation between graph and spacetime transport, and a matter coupling law.

Run the companion replay from this directory. It uses rational matrix arithmetic and the triangle primitives in this experiment.

    python3 -IBS replay-cycle-dynamics.py

[Exact output](replay-cycle-dynamics.json)
