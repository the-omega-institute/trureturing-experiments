# A mixed acoustic logarithm in exact material coordinates

Two zero-background spectators on the exact scalar-label solution give a local two-vertex contraction with a state-independent logarithmic residue. Its coefficient at the label seed point scales as the twelfth power of the background amplitude. [Exact reference fields](https://github.com/the-omega-institute/trureturing-experiments/pull/1734) · [Acoustic state normalization](https://github.com/the-omega-institute/trureturing-experiments/pull/1736) · [Flat mixed residue](https://github.com/the-omega-institute/trureturing-experiments/pull/1751) · [Research issue #1758](https://github.com/the-omega-institute/trureturing-experiments/issues/1758)

## The two relational fields

Use the four independent scalar labels \(S^A=g^{-1}(X_A,X_A)\) of the exact small periodic solution. Take a label patch where \(S\) is a diffeomorphism. Add two spectator species \(Y_c,Y_d\) with distinct speeds \(0<c,d<1\), no acceleration coupling, positive mass and zero background. The additional fields preserve the exact solution since both actions are quadratic in the added species and the species have no linear source.

The linear variations of \(g^{-1}(X_0,Y_c)\) and \(g^{-1}(X_0,Y_d)\), evaluated at fixed labels, are the contractions \(f_j=h(X_0,\delta Y_j)\), \(j=c,d\), with \(h=g^{-1}|_{\operatorname{Ann}(u)}\). Their background values and gradients vanish, so variation of the inverse label map contributes zero at this order. Take the acoustic Hadamard state on each spectator and their product. The two-vertex numerical contraction of the Wick product \({:}\!f_cf_d\!{:}\) is the product of the two time-ordered scalar contractions in the product state. Time ordering uses the physical time function transported to the label coordinates.

## The tangent distribution at the diagonal

Fix a point \(p\) in the patch and take relative tangent coordinates \(z=(t,\mathbf x)\) in an orthonormal physical æther frame. Put
\[
\sigma_p=h(X_0(p),X_0(p)).
\]
The normally hyperbolic description of spectator \(j\) uses \(g_j=g+(1-j^2)u^\flat\otimes u^\flat\), operator \(P_j/j^2\), and fiber metric \(j h\). The \(j h\)-dual of the physical evaluator \(h(X_0,\cdot)\) is \(X_0/j\), giving the coincident factor \(\sigma_p/j\). The leading vector Hadamard coefficient is the identity at coincidence, with the standard scalar normalization. Thus the tangent distribution of each time-ordered line is
\[
F_{j,p}^{(0)}(z)=\frac{\sigma_p}{4\pi^2j}\frac{1}{|\mathbf x|^2-j^2t^2+i0}.
\]
This normalization uses the physical signed commutator. The sign of the boundary value is the same for both species.

Choose a small common convex neighborhood for the two acoustic metrics. In relative coordinates, the squared acoustic intervals have smooth rescalings \(Q_{j,\lambda}(z)=\lambda^{-2}Q_j(p,p+\lambda z)\) on each fixed compact annulus around zero. They converge with all derivatives to \(Q_{j,0}=|\mathbf x|^2-j^2t^2\). The ordinary Hadamard amplitudes converge there to their coincidence values. Away from the origin the two limiting cone hypersurfaces have no common point: equality of their defining quadratics would force \(t=0\) and \(\mathbf x=0\). On a compact annulus their sufficiently small smooth perturbations therefore stay disjoint. Near each cone only one leading factor is singular, with a nonzero gradient of its defining function. Use that function as a local transverse coordinate to pass to the limit of the boundary distributions. Off both cones the convergence is smooth. Rescaled logarithmic and smooth Hadamard terms vanish as distributions on the annuli at the leading orders, with \(\lambda^2\log\lambda\) tending to zero. Consequently multiplying the two contractions and rescaling by \(\lambda^4\) gives \(F_{c,p}^{(0)}F_{d,p}^{(0)}\) on every annulus. The construction is smooth in the basepoint on smaller patches. [Vector Hadamard coefficient](https://arxiv.org/abs/math-ph/0008029)

The homogeneous tangent product has Euler scaling residue
\[
-\frac{i\,\sigma_p^2}{4\pi^2cd(c+d)}\,\delta_0^{(4)}(z)
\]
by the flat mixed-line calculation. This is a residue of the degree-four tangent term. Curvature, masses and smooth state choices can affect other terms. A finite local delta normalization of the extension leaves the tangent residue invariant.

## The label Jacobian

Let \(A_p=DS_p\) as a matrix from the physical orthonormal frame to the four label coordinates on their image. The construction treats the relational kernels as scalar distributions in those label coordinates, with ordinary label densities as tests. The leading relative displacement is \(A_p^{-1}\Delta S\). Pullback by this invertible linear map commutes with the tangent Euler operator, and
\[
\delta^{(4)}(A_p^{-1}\Delta S)=|\det A_p|\,\delta^{(4)}(\Delta S).
\]
The residue multiplying the relative label-coordinate delta is therefore
\[
-\frac{i\,\sigma_p^2|\det DS_p|}{4\pi^2cd(c+d)},
\]
where the determinant in this expression uses the incoming orthonormal frame. This is a relative-coordinate residue for each fixed basepoint. A basepoint test density transforms with its own usual change of coordinates.

At the prescribed initial point \(p\) with \(x_i=\pi/4\), the lapse is one, shift zero and spatial metric is \(e^{2\phi}I\). The coordinate determinant of the labels is \(-2\epsilon^8e^{-8\phi}(1+\sum_i\partial_i\phi)\). Passing to the physical orthonormal frame introduces \(e^{-3\phi}\). At this point \(X_0=\epsilon e_1\) as a spatial covector in the flat coordinate basis, so \(\sigma_p=\epsilon^2e^{-2\phi}\). The coefficient is
\[
-\frac{i\,\epsilon^{12}e^{-15\phi}|1+\sum_i\partial_i\phi|}
       {2\pi^2cd(c+d)}.
\]
Since \(\phi=O(\epsilon^2)\) in \(C^1\), at \(c=1/2,d=2/3\) this equals \(-9i\epsilon^{12}/(7\pi^2)\) times \(1+O(\epsilon^2)\). This controls a numerical contraction of relational linear fields on the exact curved solution. The full interacting gauge-invariant algebra and its normalization identities remain open.

## Replay

The rational fixture checks the label determinant, conversion to the orthonormal frame, contraction factors and the leading coefficient for the two chosen speeds. The wavefront and residue statements use the analytic scaling argument above.

~~~text
python3 ch39-relational-residue.py
~~~
