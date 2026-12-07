# A mixed acoustic triangle with two time derivatives

Three independent acoustic spectators give a logarithmically divergent triangle with one line differentiated once at each endpoint. In the massless tangent graph, the Euclidean and Lorentzian logarithmic residues both equal
\[
\frac{1}{4\pi^2(c+d)(d+e)(e+c)} .
\]
It is a coefficient at the total coincidence diagonal, after fixing the differentiated two-point distribution by differentiating the ordinary line. [Two-vertex mixed residue](https://github.com/the-omega-institute/trureturing-experiments/pull/1751) · [Research issue #1760](https://github.com/the-omega-institute/trureturing-experiments/issues/1760)

## The triangle at separated clusters

Take three uncoupled massless tangent modes of the stable flat finite mediator with positive acoustic speeds \(c,d,e\). With relative coordinates \(u=x-y,\ v=y-z\), the triangle is
\[
T(u,v)=(-\partial_{u_0}^2 F_c)(u)\,F_d(v)\,F_e(u+v).
\]
Here \(F_j\) is a time-ordered line with no extra propagator factor. The differentiated line is the derivative of this distribution. This fixes the contact normalization at its own two-point coincidence.

The Lorentzian product is defined off the total coincidence set, including proper pair coincidences. At a point in that domain, collect coincident vertices into spacetime clusters. A singular intercluster line joins events with strictly ordered times, and at its later endpoint its temporal wavefront component has one strict sign common to all speeds. In a putative zero sum of wavefront covectors, choose the latest cluster incident to a singular intercluster edge. The intracluster edge conormal covectors cancel after summing over the cluster, and all active intercluster temporal contributions to this cluster have the same strict sign. A zero sum is impossible. If only the one possible intracluster edge is active, its covector at either endpoint is nonzero. Differentiation does not enlarge the wavefront set. Thus Hörmander's multiplication criterion holds on the complement of the total coincidence. The same argument applies in a local flat part of the periodic chart. [Distribution extension and scaling degree](https://arxiv.org/abs/math-ph/9903028)

The massless graph is homogeneous of degree \(-8\) in the eight relative coordinates. Its scaling degree is exactly eight, since the distribution is nonzero on some separated configurations even with one differentiated edge. Hence extensions of the tangent graph with the same scaling degree differ by a constant multiple of the relative eight-dimensional delta. The Euler operator plus eight annihilates that delta. Finite masses or smooth changes in the states contribute terms of lower tangent scaling order.

## Euclidean residue in position space

For Euclidean time \(\tau\), use the heat kernel \(K_j(a;u)\) whose Fourier multiplier is \(\exp[-a(p_0^2+j^2|\mathbf k|^2)]\). Each Euclidean line is its integral over \(a>0\). Denote the three heat parameters by \(a,b,f\), with sum \(s\), and let \(\boldsymbol\alpha=(a,b,f)/s\) vary over the unit two-simplex. Define \(D(\boldsymbol\alpha)=\alpha_1c^2+\alpha_2d^2+\alpha_3e^2>0\). For fixed parameters the integral over the eight relative position coordinates is the Gaussian convolution at zero. With the derivative at the two endpoints of the \(c\)-line, it is
\[
\int\frac{dp_0\,d^3\mathbf k}{(2\pi)^4}p_0^2
   e^{-s p_0^2-sD(\boldsymbol\alpha)|\mathbf k|^2}
=\frac{s^{-3}D(\boldsymbol\alpha)^{-3/2}}{32\pi^2}.
\]

To identify the local residue, test against a smooth function of \(u,v\) and rescale both relative positions by \(\sqrt s\). Replacing the test by its value at zero makes an error of relative order \(O(\sqrt s)\), after the convolution in the distributional derivative sense. This estimate is uniform over the simplex. At least one heat parameter is at least \(s/3\). If it is \(a\), keep the time derivatives on the \(c\)-line. If it is \(b\), integrate by parts twice with \(\partial_{u_0}-\partial_{v_0}\), which annihilates the third heat factor and transfers the derivatives to the \(d\)-line and test. If it is \(f\), integrate by parts with \(\partial_{u_0}\), which leaves the \(d\)-line unchanged and transfers the derivatives to the \(e\)-line and test. In each case the two smaller heat kernels impose two independent linear maps of \(u,v\) and have unit integrals in those variables. The differentiated largest heat kernel has uniform derivative bounds in unit-scale variables, and the normalized Gaussian moments of the two smaller kernels are uniformly bounded. These facts bound the Taylor error and the test-derivative terms by \(O(\sqrt s)\) at unit scale. Contributions with \(s\) bounded away from zero do not contribute to the relative Euler anomaly.

The parameter measure is \(s^2\,ds\,d\alpha_1\,d\alpha_2\). A lower heat-parameter cutoff \(s=\varepsilon^2\) corresponds to position scale \(\varepsilon\). Since \(\log(1/\varepsilon^2)=2\log(1/\varepsilon)\), the logarithmic coefficient in position scale is
\[
\frac{1}{16\pi^2}\int_{\Delta_2}D(\boldsymbol\alpha)^{-3/2}\,
 d\alpha_1\,d\alpha_2 .
\]
The same coefficient gives the relative Euler anomaly by scaling the lower Schwinger cutoff and subtracting its logarithm. To evaluate it, one may use the same heat-parameter integration for
\[
\int_{\mathbb R}\frac{u_0^2\,du_0}
{(u_0^2+c^2)(u_0^2+d^2)(u_0^2+e^2)}
=\frac{\pi}{(c+d)(d+e)(e+c)} .
\]
For distinct speeds this follows from partial fractions. Equal-speed limits follow by dominated convergence. Equivalently the simplex integral is \(4/[(c+d)(d+e)(e+c)]\). An undifferentiated triangle has scaling degree six and a unique extension of that degree, so both time derivatives are necessary for this logarithmic example.

## Lorentzian normalization

Let \(\operatorname{Im}a<0\) and set
\[
F_j^a(t,\mathbf x)=\frac1{4\pi^2j}\frac1{|\mathbf x|^2-j^2a^2t^2},
\qquad D_c^a=-\partial_t^2 F_c^a .
\]
At \(a=-i\) these are the Euclidean lines. At \(a\to1\) from the lower half-plane they tend to the prescribed time-ordered lines. For interior \(a\) the undifferentiated lines are locally integrable at their own diagonals and holomorphic as distributions. Differentiation defines the corresponding family there. Off the total diagonal there is at most one proper pair coincidence, and in its neighborhood the other two interior lines are smooth.

Choose a smooth compact function \(\chi\) of the six relative spatial variables, equal to one near their origin. Pair the triangle \(T_a\) with \(E_{\rm sp}\chi\) and integrate both relative times over the real plane. The spatial support stays away from the total spatial coincidence. The resulting pairing is holomorphic in the lower half-plane. Its time integrals converge locally uniformly. On bounded spatial support and large relative times, at least two of the three line times are comparable to the relative time radius. Their factors, including any derivative on them, give at least fourth-power decay in that radius. If the third time difference stays bounded, use it as one time coordinate and pair the corresponding \(F_j^a\) or \(D_j^a\) distribution against the other factors. This has uniform finite-order estimates as \(a\to1\). If the third time difference also exceeds a sufficiently large fixed threshold, all three denominators are separated from zero. Hence tails and all cutoff error terms are summable.

For \(\lambda>0\), \(T_{\lambda a}\) is the pullback of \(T_a\) under scaling both relative times by \(\lambda\), multiplied by \(\lambda^2\) from the two derivatives. The two time integrals cancel this factor. Thus the pairing is constant on each radial ray in \(a\). Holomorphy makes it constant throughout the lower half-plane. On compact time regions, distributional convergence to the Lorentzian product can be checked in cones of wavefront covectors compatible with multiplication: a noncoincident null factor is a smooth conormal coordinate boundary value approached on the same side, and near a proper pair coincidence the one coincident line can be allowed its full conormal. The cluster sign argument excludes cancellation on these fixed compact regions, including neighborhoods of proper pair coincidences. The tails above then give the boundary value of the two-time pairing. [Continuity of wavefront-compatible operations](https://arxiv.org/abs/1409.7662)

For any punctured homogeneous graph in this family, its total Euler residue evaluated on a test \(\chi(\mathbf u,\mathbf v)\gamma(u_0,v_0)\) equal to one near zero is minus the pairing with the Euler derivative of that test. The term \(E[\chi(\gamma-1)]\) integrates to zero by homogeneity on the complement of the total diagonal. Truncating it at large time and using the same tail estimates justifies removing the truncation. The remaining pairing is minus the spatial Euler test with both times integrated. It is the holomorphic constant just computed. Consequently the Lorentzian residue has the positive Euclidean coefficient. The two time Jacobians and the two endpoint derivatives account for this equality.

The differentiated line includes a contact term. Its spatial Fourier transform is
\[
D_c(t,\mathbf k)=i\delta(t)+\frac{c|\mathbf k|}{2}e^{-ic|\mathbf k||t|}.
\]
Adding \(\lambda\delta^{(4)}\) to \(D_c\) would add a proper-pair contact times the mixed \(d,e\) contraction. It shifts the total Lorentzian residue by \(-i\lambda/[4\pi^2de(d+e)]\). A finite contact supported only at total coincidence leaves the residue fixed. This calculation concerns the specified numerical triangle. Consistency of gauge normalization across interacting observables remains open.

## Replay

The rational replay checks the loop-frequency integral by partial fractions and its equal-speed limit. The local scaling statement uses the heat-kernel argument.

~~~text
python3 ch39-mixed-triangle.py
~~~
