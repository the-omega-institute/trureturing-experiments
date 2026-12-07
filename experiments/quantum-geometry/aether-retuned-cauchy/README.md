# Local causal Cauchy evolution for the retuned reference branch

Consider the Einstein–æther, clock-and-rod and matter system with \(c_{13}=0\), \(c_{14}=1\), \(c_1=3/5\) and \(c_2=-2\). Smooth compatible initial data whose frame and material gradients lie near the flat reference state admit local constrained evolution in fixed coordinate and triad gauges. The evolution has metric domain of dependence within a common local smooth chart. The proof uses the original tetrad principal symbol and a positive first-order material energy form. [Flat nonzero-mode energy](https://github.com/the-omega-institute/trureturing-experiments/pull/1579) · [Research issue #1582](https://github.com/the-omega-institute/trureturing-experiments/issues/1582)

## Smooth coordinate symmetrizer of the original tetrad equations

Use Sarbach, Barausse and Preciado-López's original Eqs. (50)–(52) with a fixed smooth angular gauge. With \(c_{13}=0\), the inverse trace operator is well defined because \(2+3c_2=-4\). In the adapted frame the twelve tetrad coefficient components have transport principal part. The connection block \(P(\xi)\) is linear in spatial \(\xi\); its size is 21. The exact rational replay checks at each coordinate axis that
\[
 P(P^2-I)(P^2-3I/5)(P^2-I/2)=0 .
\]
Rotational covariance and homogeneity extend the identity with the appropriate powers of \(|\xi|\) to every direction. For nonzero \(\xi\), the annihilator has simple real roots, so the symbol is diagonalizable. Its speed sheets are the transport sheet and the two sheets at each speed \(1,\sqrt{3/5},1/\sqrt2\). The squared-speed multiplicities for the connection block are \(3,12,4,2\) at \(0,1,3/5,1/2\), respectively. The equal positive and negative halves of each nonzero multiplicity follow by reversing the sign on one side of the \(K\) versus \((N,a)\) block splitting. The dimensions are constant on direction spheres by covariance. This formulation keeps the curvature constraint branches at metric speed. [Original tetrad equations and speed calculation](https://arxiv.org/abs/1902.05130)

Let \(A(\tau,\xi)=\tau I-P(\xi)\) in the frame, including the transport block, and let \(n\) be a positive metric-timelike time conormal. For each coordinate spatial covector \(\lambda\) independent of \(n\), the line \(\lambda+\sigma n\) intersects every active scalar characteristic sheet once. Along that line the function \(\tau\mp s|\xi|\) increases strictly because \(n_0>s|n_{\rm sp}|\). Distinct sheets cannot meet on the line, and at an intersection \(\xi\ne0\). The roots are smooth in \(\lambda\ne0\), the frame and \(n\), by the nonzero derivative. The kernel at each root is the corresponding eigenspace of the æther frame symbol at the intersection covector. Its dimension is unchanged by tilting, including the repeated unit-speed roots. The dimensions sum to the full size, so the coordinate evolution matrix remains diagonalizable.

For that coordinate evolution matrix let \(\Pi_j\) denote the polynomial spectral projector associated to each distinct root. The sum \(\sum_j\Pi_j^{\mathsf T}\Pi_j\) is a positive symmetrizer, smooth and homogeneous of degree zero in the coordinate spatial covector. It is uniformly coercive on compact sets of fields and strictly timelike conormals. This gives a microlocal energy estimate in common coordinates without picking polarization vectors. [Smooth symmetrizers and the change of time direction](https://arxiv.org/abs/1310.4760)

## First-order material variables

Use first-order variables \(Z_\alpha^A=e_\alpha Y^A\), with \(Y\) covering the four references and the two matter scalars. The stress and æther currents are algebraic in these variables and the frame. In the material equations the frame connection enters via the covariant divergence and temporal curl. The principal divergence coefficient is the Hessian of the corresponding scalar Lagrangian in the frame gradients. The temporal curl principal part is \(D_0 Z_i^A=D_i Z_0^A\). The scalar values themselves are transported with velocity \(Z_0^A\).

At the reference state the pure clock and doublet spatial Hessians are negative definite as gradient forms, and all material time Hessians are positive. Write \(G_{iI}\) for the rod spatial variation in the background identification between frame and rod labels. Its strain energy is \((a/8)\|G+G^\mathsf{T}\|^2\). Add the null gradient form
\[
 \tfrac a4\bigl[(\operatorname{tr}G)^2-\operatorname{tr}(G^2)\bigr]
\]
to the spatial energy matrix, giving \((a/4)(\|G\|^2+(\operatorname{tr}G)^2)\). In the first-order equations implement this addition by a contraction of the spatial covariant curl of \(Z\), using the evolved metric-compatible connection and the fixed frame and rod index identification. The added coefficient is antisymmetric in spatial derivative indices. At the second-order principal level it does not change the rod wave equation. At nonzero torsion, and once \(Z=dY\), the added term is algebraic in torsion. This keeps derivatives of the tetrad coefficients out of the principal material blocks.

After using the temporal curl in the divergence equation, the mixed time–space coefficient is the sum of the two transposed mixed Hessian blocks, so it is symmetric. Pair the curl equation with minus the modified spatial Hessian. The time form is then positive and the material principal symbol symmetric in that form. The positive time and spatial forms persist for gradient states near the flat reference state. At the reference state the propagating material speeds are at most \(\sqrt{3/4}\), with other speeds zero. The added spatial curl leaves the nonzero characteristic speeds of this gradient system unchanged there, since a mode at nonzero speed has its spatial gradient variables proportional to the frequency direction. The symmetrized time matrix evaluated at metric-null conormals is strictly positive. By uniform continuity on the direction sphere, it stays positive in a neighborhood. The resulting material cone lies inside the metric cone. The full principal matrix is block diagonal between material and tetrad variables.

## Constraints and the local result

Use the temporal torsion equations of the original tetrad system and the coordinate one-form equation \(\iota_u dZ=0\) for each material gradient. Equivalently the temporal curl uses the evolved connection since temporal torsion is zero. The scalar transport equation gives \(\iota_u(Z-dY)=0\). Initial compatibility is \(\iota_\Sigma^*Z=d_\Sigma Y\). Cartan's formula then gives \(\mathcal L_u(Z-dY)=0\) and propagates the equality. The modified material residual differs from the physical one by a term proportional to spatial torsion.

The non-differentiated reference and matter sources can be inserted in the sourced curvature constraints of the tetrad equations. The subsidiary calculation reduces to the original evolution choice with zero Hamiltonian and momentum additions. The principal equations for the Hamiltonian, momentum, connection and rotation residuals \(m,p,q,z\) are
\[
 D_0m=-\operatorname{div}p,\quad
 D_0p=\operatorname{curl}q-\operatorname{grad}m,\quad
 D_0q=-\operatorname{curl}p+\operatorname{grad}z,\quad
 D_0z=\operatorname{div}q .
\]
They have the identity symmetrizer. Spatial torsion evolves by transport, and the lower-order terms are homogeneous in the residuals. In the Noether identity the material Euler terms are homogeneous in torsion after gradient compatibility. The remaining lower-order argument uses the antisymmetric stress superpotential and the two Cartan identities. These identities apply to the present algebraic material stress and current as well, because their divergences introduce only the first derivatives of \(Z\) that are matched in the torsion-free comparison jet. [Sourced torsion and curvature subsidiary argument](../aether-cauchy/constraint-proof.md)

The block evolution has a smooth positive microlocal symmetrizer as a function of the state and spatial direction. The smooth quasilinear first-order energy theorem gives local evolution for sufficiently regular initial data in the stated state neighborhood. The homogeneous subsidiary energy estimate gives the full Euler–Lagrange equations for compatible data. For two smooth solutions in common gauges, differences in the frame coefficients enter the difference of the equations at zeroth order in the difference fields. Hence the local metric domain-of-dependence theorem applies to that linear difference system. This statement is local to a patch containing the relevant backward causal region and presumes supplied initial constraints. [Métivier, nonlinear first-order hyperbolic systems, Theorem 7.3.3](https://www.math.u-bordeaux.fr/~gmetivie/CoursPiseMars08.pdf) · [Joly, Métivier and Rauch, metric-cone support through spacelike uniqueness](https://www.numdam.org/item/SEDP_2004-2005____A5_0.pdf)

The replay checks the rational principal equations and the null gradient form. The result covers local smooth evolution near the reference state. Global stability, the homogeneous pure æther cosmology, and interacting quantization remain open for this model.

~~~sh
python3 ch39-aether-retuned-cauchy.py
~~~
