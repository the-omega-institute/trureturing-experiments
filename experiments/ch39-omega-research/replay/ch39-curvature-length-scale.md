# A length-scale pair with shared three-cell readings

Fix the same three-cell state \(D_{1/3}(\rho)\) in both models, with seed \(|000\rangle+|110\rangle\). Its purity is \(13/18\). The specified local rational Bell settings give CHSH \(7/3\), and the two-purification beat has success probability \(13/144\) when its resources are available.

For the spacetime model, supply the round unit three-sphere metric \(h\) and take the ultrastatic product
\[
g_a=a^2(-dt^2+h),\qquad a\in\{L,2L\}.
\]
The two choices share the marked events, causal order, and Levi-Civita connection. In matched unit frames, all parallel transport matrices agree. The triangular spatial path through \(1,(3+4i)/5,(3+4j)/5\) sends the initial tangent \(i\) to \((15i+8j)/17\) for either value of \(a\). Each arc has unit-metric length less than two, so traversing the three arcs at successive intervals of coordinate duration two gives a timelike comparison with the static reference path.

On the static unit-coordinate-time segment, Synge's world function is \(-a^2/2\). Dividing by the squared length calibration \(a^2\) gives \(-1/2\) in both cases. The Ramsey gap \(\omega_a=\pi/(3a)\) gives phase \(\pi/3\) on the same segment. With a fixed gap \(\pi/(3L)\), the two plus-outcome probabilities are \(3/4\) and \(1/4\).

The spacetime scalar curvature is \(6/a^2\), and in unit frames its Einstein tensor is \(a^{-2}\operatorname{diag}(3,-1,-1,-1)\). With a supplied stress tensor equal to this tensor divided by \(8\pi G_N\), each metric solves the same Einstein equation at fixed \(G_N\) and zero cosmological constant. The sources have different dimensional energy densities. The finite quantum state and the shared dimensionless readings do not choose the length calibration or the source. At \(a=L,2L\) the scalar curvatures in a common fixed unit differ by a factor of four.

A local vacuum check uses \(g_a=a^2(-2du\,dv+dx^2+dy^2+(3/7)(x^2-y^2)du^2)\) at the transverse origin. The Ricci tensor vanishes and the same ratio of scales divides the marked unit-frame tidal component by four. This check uses a supplied vacuum profile and demonstrates the role of an absolute calibration even within that local model.

Run `python3 -IBS experiments/ch39-omega-research/replay/ch39-curvature-length-scale.py` from the repository root. It evaluates the three-cell matrices, quaternion transport, and the round product's exact curvature contractions at a stereographic origin. Section 39.13 continues to treat the map from the three-cell state to spacetime geometry and stress as open.
