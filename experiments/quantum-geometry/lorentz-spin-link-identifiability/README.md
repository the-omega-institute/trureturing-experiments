# Identifying Lorentz spin links from normalized qubit outputs

A finite comparison graph carries a full-rank qubit density at each vertex. Every oriented edge carries a determinant-one complex spin link. The reverse edge carries its inverse. Each link is required to transport the source density to the target density by normalized congruence. The graph and the densities are model inputs. This experiment asks which cycle holonomies these inputs determine. [Chapter 39 filter model](https://github.com/the-omega-institute/trureturing-books/issues/8477) · [Frozen Bloch filter](https://github.com/the-omega-institute/trureturing/blob/346c924d089163e0c0f5437cbf04deea86eccd4d/Golden/Frozen/state/D5/S3/Geometry/Hyperbolic/BlochBallKleinModel.lean.json) · [Frozen spin cover](https://github.com/the-omega-institute/trureturing/blob/346c924d089163e0c0f5437cbf04deea86eccd4d/Golden/Frozen/state/D5/S3/Geometry/Lorentz/SL2CLorentzCover4D.lean.json)

## One input leaves a rotation on each edge

For a positive definite density \(\rho_v\) of trace one, put
\[
P_v=\frac{\rho_v}{\sqrt{\det\rho_v}},\qquad S_v=P_v^{1/2}.
\]
The positive square root gives \(P_v=S_vS_v^\dagger\) and \(\det S_v=1\). If a link \(g\) from \(v\) to \(w\) has determinant one and \(g\rho_vg^\dagger=t\rho_w\), taking determinants gives
\[
t=\sqrt{\det\rho_v/\det\rho_w},\qquad gP_vg^\dagger=P_w.
\]
The positive value of \(t\) equals the trace of the unnormalized output. The element \(k=S_w^{-1}gS_v\) has determinant one and satisfies \(kk^\dagger=I\). Hence every compatible link has a unique expression \(g=S_w kS_v^{-1}\) with \(k\in SU(2)\), and every such expression gives a compatible link.

An independent frame change \(h_v\in SL(2,\mathbb C)\) at a vertex takes \(P_v\) to \(h_vP_vh_v^\dagger\). For the new positive root \(S'_v\), the matrix \(q_v=(S'_v)^{-1}h_vS_v\) lies in \(SU(2)\) by the same calculation. The edge rotation changes to \(q_wkq_v^{-1}\). All such local rotations are attainable even with the designated states fixed, by taking \(h_v=S_vq_vS_v^{-1}\).

The physical links use \(SU(2)/\{\pm I\}=SO(3)\) in these local rest frames. On a finite connected graph, use a spanning tree to set its edge rotations to the identity. The action remaining at all vertices is the same rotation. Each of the \(b_1=|E|-|V|+1\) other edges contributes one freely chosen \(SO(3)\) element, up to a single simultaneous conjugation. Here \(|E|\) counts each pair of inverse orientations once. A face relation would impose an additional constraint on the corresponding ordered product.

A selector from endpoint densities alone cannot commute with independent changes of the endpoint frames. Fix a source frame and apply a nontrivial rest rotation at the target that fixes its density. Equivariance would equate the selected invertible physical link with its left product by that rotation. Right multiplication by the inverse link then forces the rotation to be the identity.

## Three independent input densities determine the physical link

Fix the endpoint frames of one edge and use full-rank probes \(\rho_1,\ldots,\rho_k\) with their corresponding exact normalized outputs. If two determinant-one candidate links produce the same outputs, their ratio \(u=g^{-1}h\) satisfies \(uP_iu^\dagger=P_i\) for each determinant-normalized input \(P_i\). The normalization factors are already fixed by the determinants of each input and output. Conversely, any such stabilizer element yields a link with all the same normalized outputs.

Write \(S=P_1^{1/2}\). In the frame obtained by conjugating the action by \(S\), the first input is \(I\). The remaining inputs become \(Q_i=S^{-1}P_iS^{-1}\), and \(S^{-1}uS\) lies in \(SU(2)\). Its induced rotation in \(SO(3)\) fixes the traceless part of each \(Q_i\). With two probes there is at most one nonzero traceless vector, which permits every rotation about its axis. With three real-linearly independent probes the two traceless vectors are independent. Indeed, a dependence would make a linear combination of \(Q_2,Q_3\) a scalar multiple of \(I\), which would give a dependence of the original density matrices. A rotation fixing both independent vectors fixes their cross product and is the identity. Therefore three independent full-rank probes determine the physical link, with a two-fold spin sign above it.

## An exact triangle

Take \(S_0=I\), \(S_1=\operatorname{diag}(2,1/2)\) and \(S_2=\frac14\begin{pmatrix}5&3\\3&5\end{pmatrix}\). Use the states \(S_v^2/\operatorname{tr}(S_v^2)\). In both cases start with the links \(S_1\) and \(S_2S_1^{-1}\). The closing link is \(KS_2^{-1}\), where \(K\) is either \(I\) or \(\frac15\begin{pmatrix}3&4\\-4&3\end{pmatrix}\). The forward unnormalized traces are \(17/8,1,8/17\) in both cases. Both loops return the starting density to itself. The four-dimensional Lorentz transformations have traces \(4\) and \(36/25\), respectively. Conjugation preserves trace, so the two physical holonomies are distinct also up to a change of the base frame.

Run the rational replay from this directory with Python 3.10 or later.

    python3 -IBS replay.py

The replay checks determinant-one links, both edge directions, the common normalization factors, and the traces of the induced action on the four Hermitian Pauli coordinates. Its stdout matches [the recorded rational witness](replay.json). The inference concerns spin transport on the specified graph. A spacetime model would also need a relation between the graph transport and a coframe, with a law tying the connection to the model's matter variables.

A separate finite graph experiment chooses a loop-trace action. It checks the
one-face stationary classes and exact nonflat stationary points created by
competing faces. [Cycle action and replay](cycle-dynamics.md)

Releasing the two outer links under equal positive comparison penalties gives a unique nonflat physical global minimum and an exact stability exchange of a secondary stationary point. [Two released faces and exact replay](two-face-release-and-bifurcation.md)
