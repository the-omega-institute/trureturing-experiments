# Wick contractions on the curved LRS torus

The free state of the aligned LRS Einstein–æther mediator model admits ordinary Wick contractions of compact polynomial kernels defined by a common cotangent cone. Its slowest branch supplies that cone. Gauge-invariant local Wick observables commute at metric-spacelike separation on slabs covered by the Peierls construction. A distributional smear of the actual mediator \(X_z\) along a slow acoustic null graph has metric-spacelike conormal and logarithmically divergent vacuum variance under smooth approximation. [Curved state at the landed revision](https://github.com/the-omega-institute/trureturing-experiments/blob/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state/README.md) · [Research issue #1793](https://github.com/the-omega-institute/trureturing-experiments/issues/1793)

## The common cotangent cone

Use proper time \(t\) and \(s=1+\varepsilon t>0\) on a compact interior slab, with \(\varepsilon>0\). The spatial metric is \(\gamma=\operatorname{diag}(s^{-1},s^{-1},s^4)\). The tensor, scalar, and combined æther–mediator speeds are \(1,\sqrt7/5,1/2\), with multiplicities \(2,1,5\). Write \(|\xi|_\gamma^2=s(\xi_x^2+\xi_y^2)+s^{-4}\xi_z^2\) for spatial covectors. With the positive frequency convention \(e^{ik\cdot x-i\int\omega\,dt}\), define the closed fiber cones including their zero covectors by
\[
C_+=\{(\tau,\xi):\tau\le-\tfrac12|\xi|_\gamma\},
\qquad C_-=-C_+.
\]
Each cone is convex and \(C_+\cap C_-=\{0\}\). The shell \(\tau=-|\xi|_\gamma/2\) generates the entire \(C_+\) by convexity. Indeed a covector in \(C_+\) has spatial norm bounded by the radius \(2|\tau|\), and its spatial part is a convex combination of two opposite radius vectors. Thus \(C_+\) is the smallest closed convex cone containing all the future branches at that point.

Let \(D\) be any chosen finite tuple of smooth local linear differential readouts with \(DR=0\), where \(R\) is the linearized diffeomorphism generator. Examples are the mediator components, since \(\bar X=0\), and the horizontal curls. The two-point distribution \(W\) of this tuple is positive and Hermitian. The curved state proof gives exact homogeneous Fourier evolution and a classical symbol amplitude of order \(-1\) for its nonzero-mode configuration covariance. For momenta, time derivatives, and reconstructed lapse and shift, the same modes are multiplied by smooth classical Fourier symbols of finite order. This follows from the Legendre map and the exact auxiliary Schur inverse. These operations and local differentiation preserve the signed phase relations. In particular
\[
\operatorname{WF}(W)\subset
\{(x,\eta;y,\eta'):\eta\in C_+\setminus0,\ \eta'\in C_-\setminus0\}.
\]
The smooth finite-mode contribution permits the zero mode in the algebra. The statement about wavefront sets only uses the high modes. [Local curl sector](https://github.com/the-omega-institute/trureturing-experiments/pull/1788)

## Polynomial Wick product

Use compactly supported distributional kernels \(F_n\) for finite polynomials on smooth readout sections, with \(F_n\) symmetric in its slots. For \(n\ge1\) require
\[
\operatorname{WF}(F_n)\cap(C_+^n\cup C_-^n)=\varnothing .
\]
The product cones include zero in each slot. A compactly smeared local polynomial has a diagonal conormal kernel, possibly with smooth coefficients and derivatives. Its conormal momenta sum to zero at the base point. A tuple entirely in either proper cone can sum to zero only when each slot is zero, so such local polynomials satisfy the kernel condition.

For two polynomials the Wick product contracts distinct slots from the first and second with \(W\), with the usual finite contraction coefficients
\[
F\star_W G
 =\sum_{r\ge0}\frac{1}{r!}
      \big\langle F^{(r)},W^{\otimes r}G^{(r)}\big\rangle .
\]
Set the quantum normalization by \(W-W^{\mathsf T}=iE\), with \(E\) the exact linear commutator form in this convention. A fully canceling covector in the product rule would require the first kernel to have all uncontracted momenta zero and all contracted momenta in \(C_-\). Any singular contraction leg makes that a nonzero excluded covector. The same argument works if some of the factors are smooth, treating an inactive factor as zero in the covector sum. Pushforward in the contracted variables is proper here because the polynomial kernels are compactly supported. For an output entirely in \(C_+\), the second kernel has its free slots in \(C_+\) and its contracted slots in \(C_+\), the opposites of the second ends of the \(W\)-edges. Hence all its covectors and all active contraction edges must be zero. The first kernel would then also be entirely in \(C_+\), so the output covector must be zero. For an output in \(C_-\) use the first kernel instead. This proves closure of the polynomial kernel condition. For multiple ordered factors, the finite Wick expansion uses edges from earlier factors to later ones. A first factor incident to a singular edge in a proposed cancellation has all such edges outgoing, giving the same exclusion. The resulting contractions can be grouped in either order, proving associativity.

Complex conjugation gives the involution. Evaluation at the zero configuration is positive in the \(W\)-ordering. In \((\bar F\star_W F)(0)\) each summand is a nonnegative constant times the quadratic form of \(W^{\otimes r}\) on \(F^{(r)}(0)\). For smooth kernels this follows from two-point positivity by finite sums of separable smooth kernels. For compact distributional kernels, take a slightly enlarged closed wavefront cone still avoiding the forbidden product cones on a fixed compact base and regularize in charts with a partition of unity. Smooth compact regularizations converge in the corresponding Hörmander topology. The product and pushforward estimates apply on both slots to the enlarged cones by the same sign argument, so the nonnegative pairings converge. Equivalently the fixed finite kernels provide the uniform microlocal control required for these contractions. [Brunetti, Fredenhagen and Köhler on free Wick polynomials](https://arxiv.org/abs/gr-qc/9510056) · [Hawkins, Rejzner and Visser on polynomial and general functional domains](https://arxiv.org/abs/2312.15203)

On the admissible smooth slabs of the covariant Peierls theorem, \(D^\dagger f\) is a compact invariant source for smooth compact test \(f\). The reduced canonical symplectic form agrees there with the covariant response. Thus \(E\) vanishes on pairs of metric-spacelike separated open supports of these readouts. On this product of supports the two orders of contraction agree, since \(W=W^{\mathsf T}\) there. This gives metric commutativity for the polynomial observables with those supports, including the local Wick polynomials. The cotangent test controls the existence of products. The tangent metric cone controls commutator support through the sourced, gauge-invariant equations. The test source can be projected to Fourier gauge to compute the state; locality refers to its original support. [Metric-local Peierls form](https://github.com/the-omega-institute/trureturing-experiments/pull/1726)

This is a state-ordered polynomial algebra for a fixed free theory and background. Time-ordered extensions at coincident points, configuration-dependent nonpolynomial functionals and nonlinear gauge invariance require additional input. The earlier mixed triangle computes a time-ordered diagonal residue. [Mixed acoustic triangle](https://github.com/the-omega-institute/trureturing-experiments/pull/1761)

## A metric-spacelike conormal with infinite variance

Let the horizontal period be \(L_\perp\), set \(\kappa=2\pi/L_\perp\), and use normalized spatial Haar measure in the Fourier series. Test the covariant component \(X_z\) by integrating with a real smooth time weight \(f\) of compact interior support, evaluating \(x=a(t)\), and averaging over \(y,z\) with normalized Haar measures. Choose
\[
a(t)=a_0+\tfrac12\int_{t_0}^t\sqrt{s(u)}\,du .
\]
The linear readout is invariant since a linear diffeomorphism changes \(X\) by the Lie derivative of its zero background. On its support the graph conormal is generated by \(\nu=dx-a'(t)dt\), with
\[
g^{-1}(\nu,\nu)=s(1-\tfrac14)>0,\qquad
g_{1/2}^{-1}(\nu,\nu)=0 .
\]
The graph test therefore satisfies the physical-metric one-slot wavefront criterion, which excludes metric-causal covectors. Its conormal meets the common cone. It also satisfies the criterion based on any homogeneous acoustic cone strictly faster than \(1/2\) along the support.

To regularize the graph, replace evaluation in \(x\) by the translated periodization of \(\delta^{-1}j(x/\delta)\) integrated against \(dx\), where \(j\) is real, smooth, compactly supported and has integral one. The Fourier factor is \(\widehat j(\delta k_x)\) up to conjugation according to the transform convention. Smooth support remains in a fixed compact interior set. These smooth smearings \(f_\delta\) converge to the graph smear \(f_0\) in the normal Hörmander topology with closed conic set \(\Gamma=N^*\{x=a(t)\}\setminus0\) over the time interval in use. To see this, straighten the graph by \(r=x-a(t)\) on local charts. The distributions then have density \(f(t)j_\delta(r)\) times the transverse Haar density in the corresponding pairing. Strong distributional convergence follows from the uniform normal first-derivative bound on bounded sets of smooth tests. After a smooth compact cutoff, integration by parts in tangential variables gives rapid Fourier decay uniformly in \(\delta\) in every closed frequency cone separated from the normal axis. For each prescribed decay seminorm use extra tangential integrations to make the large-frequency tail arbitrarily small. On bounded frequencies, convergence is uniform by the same first-derivative estimate. Coordinate invariance of the conormal topology gives the claimed convergence on the slab. The conormal over the fixed compact time support is contained in the physical-metric spacelike covectors.

Only momenta \(k=(\kappa n,0,0)\) contribute because of the transverse averages. The curved state is the sum of positive covariances from the exact past positive-frequency clusters. For \(K=|k_x|\) the row of the mode solution for the \(X_z\) component in cluster \(j\), normalized by its past vacuum covariance, has the form
\[
K^{-1/2}e^{-ic_j K\int_{t_0}^t\sqrt{s(u)}\,du}
          \big[b_j^\pm(t)+O(K^{-1})\big].
\]
The sign is that of \(k_x\). The error is a symbol with uniform time derivatives on the compact support. A change of the phase origin is absorbed into the past vacuum columns, which leaves the positive quadratic form unchanged. The row \(b_j^\pm(t)\) includes the coordinate normalization of the covector \(X_z\), the unit-Haar Fourier convention, and the invertible order-zero transport of the whole cluster. For the slow cluster and \(k_x>0\), write this row as \(b(t)\in\mathbb C^{1\times5}\). It is nonzero at every time. The frozen positive configuration space of the five-dimensional cluster contains the \(X_z\) direction, and the cluster transport and its initial covariance factor are invertible. The squared norm of any row integral is independent of a constant unitary choice of the vacuum columns.

For \(n>0\) the slow time phase cancels on the graph, leaving the constant phase \(e^{iKa_0}\). Choose \(f\) with short support around a time where \(b\ne0\), real nonnegative and of unit integral there. Continuity gives \(\|\int f b\,dt\|>0\). For \(n<0\) both phases have the same sign of temporal slope after graph substitution. For the faster branches on \(n>0\), the difference of the speeds is strictly positive. Thus these terms have a nonstationary phase on the support and integration by parts makes their smeared amplitudes rapidly decreasing. The resonance gives the variance contribution
\[
\left|\widehat j(\delta\kappa n)\right|^2
\left[
  \frac{\left\|\int f(t)b(t)\,dt\right\|^2}{\kappa n}
  + O(n^{-2})
\right]
\qquad(n>0).
\]
Smooth finite-mode terms are bounded as \(\delta\downarrow0\). The exact normalized coefficient is therefore
\[
W(\bar f_\delta,f_\delta)=
\frac{\left\|\int f(t)b(t)\,dt\right\|^2}{\kappa}
       \log(1/\delta)+O(1).
\]
Indeed \(|\widehat j(v)|^2=1+O(|v|)\) at the origin and decreases rapidly at infinity. For \(\kappa n\le\delta^{-1}\) its difference from one contributes \(O(1)\) to the harmonic sum. Beyond that range the decreasing tail contributes \(O(1)\) by comparison to an integral. The coefficient is fixed by the curved state and \(f\) and has no dependence on the unit-integral mollifier. The smooth compact tests converge in the metric-admissible conormal topology while their two-point values diverge. This rules out a continuous Wick contraction on that larger kernel domain with these smooth values.

## Replay

The rational replay checks the graph conormal and both momentum signs, the exact phase cancellation at an LRS volume with rational \(\sqrt s\), and the normalization of a finite harmonic sum for a sample fixed row. The curved transport, conormal convergence and continuum logarithm use the proof above.

~~~sh
python3 -B ch39-multicone-wick.py
~~~
