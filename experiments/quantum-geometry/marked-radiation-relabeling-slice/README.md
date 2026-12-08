# A local volume-preserving slice for the irrotational marked Hamiltonian

Take the pure ADM radiation model in material spatial gauge on the coordinate \(2\pi\)-periodic three-torus, with constant positive material density \(D_0\) and a prescribed homogeneous log-volume \(Q\). Work near the expanding homogeneous comoving solution where the trace graph exists. Write the spatial metric as \(\gamma=a^2e^S\), with symmetric trace-free logarithmic shape \(S\), and use its exact canonical momentum \(P\). Restrict both to tensors even under the coordinate inversion \(I(x)=-x\). The relabeling equivalence used below is the germ at the identity of volume-preserving diffeomorphisms commuting with \(I\). [Research issue #2250](https://github.com/the-omega-institute/trureturing-experiments/issues/2250) · [Marked canonical chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2137) · [Prescribed-volume Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/pull/2143)

## Coordinates for the relabeling germ

Fix an integer \(s\ge 5\). A sufficiently small degree-one diffeomorphism commuting with \(I\) has a periodic odd displacement in its lift near the identity. Seek the lift in the form
\[
 \phi_w(x)=x+w(x)+\nabla\psi(w)(x),\qquad
 w\in H^{s+1},\quad w(-x)=-w(x),\quad \operatorname{div}w=0 .
\]
Use even, mean-zero \(\psi\in H^{s+2}\). The map
\[
 (w,\psi)\longmapsto \det(I+Dw+D^2\psi)-1
\]
is smooth into even mean-zero \(H^s\). Evenness follows by differentiating odd displacements. The mean vanishes for every such sufficiently small displacement, since the integral of the determinant is the coordinate volume times the degree of the periodic map. Smallness in these Sobolev spaces gives \(C^1\)-smallness, and the lift is a degree-one diffeomorphism near the identity. At \((0,0)\), the derivative in \(\psi\) is \(\Delta\), an isomorphism between the indicated even mean-zero spaces. The Banach implicit function theorem gives a unique smooth \(\psi(w)\), with \(\psi(0)=0\) and \(D\psi(0)=0\). Conversely, decomposing any sufficiently small odd displacement into its divergence-free and gradient parts gives these coordinates. The gradient potential is even, as seen by solving its mean-zero Poisson equation.

## The configuration slice

For a real trace-free symmetric tensor at a nonzero Fourier momentum \(k\), the vector block consists of \(k\otimes v+v\otimes k\) with \(v\perp k\). Write \(\mathbb P_{\rm vec}\) for the Euclidean Fourier orthogonal projection onto these blocks, with value zero on constant tensors. Its orthogonal complement consists of the scalar and transverse trace-free tensor blocks at nonzero \(k\), and all the homogeneous trace-free shapes. The projection preserves evenness and is bounded on all the Sobolev spaces used here.

For small even \(S\in H^{s+1}\), set
\[
 {\cal F}(S,w)=
 \mathbb P_{\rm vec}\log\!\left(D\phi_w^{\mathsf T}(e^S\circ\phi_w)D\phi_w\right).
\]
The matrix inside the logarithm is positive definite and has determinant one by volume preservation. It is even and the logarithm is trace-free. The composition \(S\circ\phi_w\) is \(C^1\) with values in \(H^s\), using the extra spatial derivative of \(S\). The maps \(w\mapsto D\phi_w\) have values in \(H^s\), which is a multiplication algebra. The smooth pointwise exponential and matrix logarithm therefore make \({\cal F}\) a \(C^1\) map into the even \(H^s\) vector block. This argument uses one spatial derivative between the input shape and the output shape. [Sobolev composition on closed manifolds, Theorem 1.2](https://arxiv.org/abs/1107.0488)

At \(S=w=0\), the derivative in the relabeling direction is \(\partial_i w_j+\partial_j w_i\), already in the vector block. The positive Fourier radii are bounded below by one. For a target tensor \(A\) at \(k\ne0\) in that block, the inverse is
\[
 \widehat w(k)=\frac{(I-kk^\mathsf{T}/|k|^2)\widehat A(k)k}
                         {i|k|^2}.
\]
This defines a bounded isomorphism from the even vector tensor block in \(H^s\) to the odd solenoidal \(H^{s+1}\) space. The Banach implicit function theorem now gives the unique small \(w(S)\) satisfying \({\cal F}(S,w(S))=0\). The pulled-back shape is a \(C^1\) \(H^s\)-valued choice of representative for small \(H^{s+1}\) shapes.

The slice also has local orbit uniqueness for two small \(H^s\) representatives related by a small \(H^{s+1}\) relabeling in this germ. The same proof applies at index four, so apply the configuration theorem at the scale \(s-1\) to the first representative. The identity and the given relabeling both solve the slice equation at that scale, where uniqueness applies. This specifies the local group neighborhood in the result. An odd displacement has no constant mode. A translation commuting with inversion has \(2b=0\) on the torus, so the nonidentity half-period translations lie outside the small lift chart. Dropping the inversion restriction would require treating the translational stabilizer of the homogeneous metric separately.

For a smooth solution curve the argument can be used with a fixed high Sobolev index on any subinterval where the shape and the data stay small in the needed norms. An application at one higher index retains an \(H^{s+1}\) slice shape when needed. The choices agree wherever two index ranges apply, by the local uniqueness argument. The slice construction and all Hamiltonian comparisons below use only finite regularity at a time.

## Zero moment map and the remaining phase variables

For the pullback action of an odd divergence-free vector \(\zeta\) on the material chart, take the canonical moment map with sign
\[
 J[\zeta]=\int_{\mathbb T^3}\pi^{ij}({\cal L}_\zeta\gamma)_{ij}\,d^3x
         =\int_{\mathbb T^3}(C_{\rm grav})_i\zeta^i\,d^3x .
\]
The first equality uses the cotangent lift and the second integrates the gravitational momentum row by parts. Since \(Q\) is homogeneous and \(\operatorname{div}\zeta=0\), its trace canonical pair makes no contribution. The material relabeling Noether charge before restoring \(Z=x\) has the opposite sign, because restoring \(Z=x\) uses the inverse spatial pullback. Both conventions give the same zero set. [Relabeling charge of the material action](https://github.com/the-omega-institute/trureturing-experiments/pull/1844) · [Exact spatial reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/2003)

The canonical material circulation on the marked slice is \(C_{\rm grav}/D_0\). For even \(S,P\), the momentum covector is odd after the even trace graph is chosen. The graph is even by its uniqueness. The mean covector thus vanishes, and pairing the momentum covector with all odd divergence-free vectors tests exactly its transverse nonzero Fourier projection. Therefore \(J=0\) for the odd group is the exact-circulation condition in this class. It includes zero harmonic periods. Kelvin conservation preserves this zero set on smooth coupled developments. [Material circulation and the transverse row](https://github.com/the-omega-institute/trureturing-experiments/blob/eaed6dceeb3d4d9836155d38581c45fa3dba7039/experiments/quantum-geometry/marked-radiation-irrotational/README.md) · [Global velocity potential on the material zero-charge quotient](https://github.com/the-omega-institute/trureturing-experiments/pull/1854)

On the configuration slice prescribe the scalar, transverse trace-free, and homogeneous components of \(P\). Write the vector component as
\[
 (P_{\rm vec})_{ij}=\partial_i U_j+\partial_j U_i,\qquad
 \operatorname{div}U=0,\qquad U(-x)=-U(x).
\]
The trace contribution to \(C_{\rm grav}\) is exactly \(-\tfrac23 dT\), since the prescribed volume is spatially constant. The transverse row is independent of \(T\). For fixed \(S\), the other terms in this row depend linearly on \(P\). At \(S=0\) the transverse map of \(U\) is \(-2\Delta U\). For a small \(S\in H^s\) it is a bounded perturbation from odd solenoidal \(H^{s+1}\) to odd solenoidal \(H^{s-1}\), with norm difference from \(-2\Delta\) tending to zero with \(S\). This follows from the exact logarithmic momentum map, multiplication by its \(H^s\) coefficient matrices, and one coordinate derivative in the momentum row. Neumann inversion solves \(J=0\) uniquely for \(P_{\rm vec}\), with the transverse feedback described by the nonlinear momentum row. The local trace graph then fixes \(T\) on this section for sufficiently regular small data. The canonical one-form at prescribed \(Q\) is \(\int P:\delta S\). Its pullback to this section has only the prescribed complementary shape and momentum pairs because \(P_{\rm vec}\) pairs to zero with variations in the configuration slice. [Logarithmic momentum map](https://github.com/the-omega-institute/trureturing-experiments/pull/2199) · [Local trace solve](https://github.com/the-omega-institute/trureturing-experiments/pull/2131)

## Hamiltonian comparison on the quotient

The diffeomorphisms in the germ act by pullback on the metric and by the cotangent lift on its momenta. They preserve the constant \(D_0\), the homogeneous clock, and the exact reduced trace equation. The uniqueness of the trace graph therefore makes
\[
 H(t)=-\int_{\mathbb T^3}\dot Q(t)\,T\,d^3x
\]
invariant. In particular it restricts to the local slice by inserting the solved vector momentum and trace. The restriction uses the canonical complementary shape and momentum pairs identified above. [Exact prescribed-volume energy](https://github.com/the-omega-institute/trureturing-experiments/pull/2143)

For a smooth time-dependent relabeling, the change in the canonical kinetic term equals the moment map paired with the infinitesimal relabeling velocity. It vanishes on \(J=0\). To compare solution curves, take a smooth marked development in this zero set and choose the slice representative at each time using the configuration theorem. Smooth variations of the slice canonical variables lift to variations within \(J=0\) by the vector solve. Pull those variations back through the fixed time-dependent relabeling of the development. The canonical actions agree on these paths, so stationarity of the marked solution gives the canonical equations of the restricted Hamiltonian on the local quotient. Equivalently, where smooth Hamiltonian vector fields exist, their representatives differ by an infinitesimal relabeling. The comparison is conditional on staying within the regular marked chart and the local slice neighborhood.

In the marked description, Kelvin conservation and the transverse and harmonic momentum restrictions are statements about the original fields. Taking representatives modulo volume-preserving relabelings requires the relational choice to identify configurations that differ by these relabelings. The slice Hamiltonian applies with that choice and describes observables invariant under the stipulated local action.

## Replay

    python3 -B ch39-marked-radiation-relabeling-slice.py

The standard-library script composes two perpendicular odd volume-preserving shears. Exact Fourier coefficients check the determinant and the vector component of the pulled logarithmic metric through degree two. The inverse composition cancels the displacement through the same order. Nine finite pullbacks recover a nonzero even scalar slice to (10^{-14}). The configuration fixture exercises the local relabeling. The phase-space restriction and conditional action comparison are the analytic results above.
