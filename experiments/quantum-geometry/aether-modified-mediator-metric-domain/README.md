# Metric finite propagation for finite modified mediators

In the finite modified exterior and divergence model, the two tensor modes retain the metric cone and the remaining physical modes have a strict submetric margin at small background amplitudes. This allows both auxiliary harmonic speeds to lie below the tensor speed. In that gauge the full local Cauchy system has the physical metric as its propagation cone. The result uses smooth data for comparison between geometrically specified developments. [Physical principal reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1702) · [First-order Cauchy reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1707) · [Research issue #1706](https://github.com/the-omega-institute/trureturing-experiments/issues/1706)

## Put the auxiliaries between the non-tensor and tensor modes

Fix a compact parameter range with all bare non-tensor speeds strictly between zero and one. By shrinking the background mediator amplitudes, choose a number \(c_{\rm phys}<1\) that bounds the absolute speeds of all the non-tensor physical modes uniformly. This is the strict gap from the physical principal calculation. Fix constants
\[
c_{\rm phys}<\tilde c<\hat c<1.
\]
Use the same separated harmonic construction with inverse metrics \(g^{\mu\nu}+(1-c^{-2})u^\mu u^\nu\) for these speeds. The identities \(C R=\tilde q I\) and \(R^\dagger A\,b=\hat q\,g(b,\cdot)\) are unchanged. Each auxiliary cone lies away from every physical root. The temporal symbol is invertible by the same kernel argument because both auxiliary forms remain strictly negative on the pure æther-time covector. [Separated harmonic calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1705) · [Kovács and Reall, Secs. 2 and 5](https://arxiv.org/abs/2003.08398)

The physical spectral projector is the sum of the low-speed physical cluster projector and the two metric tensor cluster projectors. These three parts are isolated from the auxiliary roots uniformly in direction. On their sum, spatial gauge reduction and its velocity map still identify the full physical eigenspaces with the reduced positive companion. In particular the map is independent of the temporal frequency. Pull back the complete physical energy, and take a Euclidean form on each isolated auxiliary eigenspace. This gives a smooth positive symmetrizer, including crossings inside the low-speed cluster. The derivative prolongation adds only the æther advection roots, as in the local Cauchy calculation.

The future timelike covector cone of the full first-order symbol is exactly \(u\cdot\xi>|\xi_\perp|\). All branches with \(u\cdot\xi\ne0\) come from the original companion symbol. None is characteristic strictly inside that cone, and every boundary covector is characteristic by the tensor block. This identifies the component containing the positive æther-time direction. Its closed dual cone in tangent space is the future causal cone of \(g\). Smooth time-direction invariance then gives the local Sobolev result on any strictly metric-spacelike initial slice in the small-field patch. The \(\hat g\) gauge wave is also hyperbolic relative to the slice, so the same initial gauge compatibility propagates. [Métivier, smooth change of time](https://arxiv.org/abs/1310.4760)

## Uniqueness inside the metric domain

Use a common coordinate chart and the same reference connection. Write the prolonged equations for \(Y=(U,W)\) as
\[
A^\mu(x,Y)\partial_\mu Y=f(x,Y).
\]
If \(Y_1,Y_2\) are two smooth solutions, \(Z=Y_1-Y_2\) satisfies a linear homogeneous system with principal coefficient \(A^\mu(x,Y_1)\). The terms
\((A^\mu(x,Y_1)-A^\mu(x,Y_2))\partial_\mu Y_2\) and \(f(x,Y_1)-f(x,Y_2)\) are zeroth order in \(Z\). This follows in a local convex chart by integration along the segment of field values. The translated principal symbols remain smoothly symmetrizable on every metric-spacelike patch of the first solution. The local energy estimate gives uniqueness on each such slice. Precise finite speed applied to the difference now uses the dual of the full hyperbolicity cone, which is the \(g_1\) causal cone. Thus the two solutions agree at each point whose truncated backward \(g_1\)-causal set is compactly contained in the common patch up to the initial slice, with its initial foot in the interior of the agreement region. In particular the comparison region has no lateral inflow through the boundary of the patch. The argument also applies with the solutions interchanged. This is a local domain statement. It assumes the backward region is inside the part of the chart where both solutions and the strict speed margin hold. [Rauch, precise finite speed, Theorem 1](https://sites.lsa.umich.edu/jbrauch/wp-content/uploads/sites/1356/2024/09/speed2.pdf)

## Matching smooth geometric Cauchy data

To compare smooth original solutions, choose a common reference connection \(\bar\Gamma\) on the target coordinate patch. On each solution solve for a coordinate map \(x^\mu=\Phi^\mu(y)\) from
\[
\tilde g^{\alpha\beta}\bigl(\partial_\alpha\partial_\beta\Phi^\mu
-\Gamma[g]^\gamma_{\alpha\beta}\partial_\gamma\Phi^\mu
+\bar\Gamma^\mu_{\rho\sigma}(\Phi)\partial_\alpha\Phi^\rho
\partial_\beta\Phi^\sigma\bigr)=0.
\]
The given source metric and æther make \(\tilde g\) a known Lorentzian principal metric. This is a semilinear wave system with smooth coefficients. The common initial spatial chart specifies \(\Phi^i\), and \(\Phi^0=0\) on the slice. For its future unit metric normal \(N\) prescribe \(N\Phi^0=1\), \(N\Phi^i=0\). These data give a nonsingular Jacobian, so on a sufficiently small common patch the new coordinates satisfy precisely \(H=0\). [Kovács and Reall, coordinate condition](https://arxiv.org/abs/2003.08398)

In these coordinates the initial lapse and shift are one and zero. The geometric Cauchy data are the induced metric, extrinsic curvature, the tangential covariant æther and mediator values, and the tangential parts of their normal covariant derivatives. The unit and orthogonality constraints determine the remaining covariant components on the slice. In the convention \(K_{ij}=\frac12\mathcal L_N g_{ij}\), the metric velocities \(\partial_tg_{ij}\) equal \(2K_{ij}\). In \(\partial_t u_i=(\nabla_Nu)_i+\Gamma^\lambda_{0i}u_\lambda\) and in the same equation for \(X_{j,i}\), the connection coefficients are fixed by the geometric data because \(\Gamma^0_{0i}=0\) and \(\Gamma^j_{0i}=K_i{}^j\) on the slice. The four remaining metric velocities are fixed by \(H=0\). At \(n=dt\) the principal map \(R(n)\) has only metric time-slot components and spans their four-dimensional space, and \(C(n)R(n)=\tilde q(n)I\) with \(\tilde q(n)\ne0\). Thus equality of the stated geometric data implies equality of the entire common-gauge coordinate data.

The coordinate comparison therefore induces a local isometry of the smooth developments that identifies the æther and mediator fields and the initial identification wherever the preceding backward-region condition holds. In particular local geometric observables agree there after this identification. The corresponding comparison at lower Sobolev regularity, a maximal geometric development theorem, and the interacting quantum relational observable remain open.

## Replay

An exact rational check orders the non-tensor and auxiliary sheets strictly inside the metric sheet, tests temporal invertibility on an oblique metric-spacelike slice, and checks the outer tensor root and the auxiliary time-slot gauge matrix. It uses a principal fixture to check the cone calculation.

```text
python3 ch39-modified-mediator-metric-domain.py
```
