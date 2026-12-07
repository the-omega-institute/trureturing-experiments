# The translation Taub criterion on the curved LRS torus

A smooth linear physical Cauchy jet of the aligned curved LRS Einstein–æther mediator vacuum is tangent to exact periodic constraint data if and only if its three quadratic translation charges vanish. The nonzero background expansion makes the mean lapse equation regular. The remaining momentum equations are solved by a finite-dimensional implicit function argument on the complement of the tangent's translation stabilizer. This extends the inversion-invariant construction to charge cancellations with no inversion center. [Curved constraint chart](https://github.com/the-omega-institute/trureturing-experiments/issues/1804) · [Research issue #1805](https://github.com/the-omega-institute/trureturing-experiments/issues/1805)

## Fixed-density constraints in canonical data

Fix a proper-time slice of the aligned solution with constant spatial metric \(\bar\gamma=\operatorname{diag}(s^{-1},s^{-1},s^4)\), \(s=1+\varepsilon t>0\), and nonzero trace \(K=\varepsilon/s\) of its extrinsic curvature. In its orthonormal coframe \(\bar K=K\operatorname{diag}(-1/2,-1/2,2)\). The background spatial æther tilt and mediator vanish. Use the finite modified mediator action of the curved reduction with \(c_{13}=0\), \(c_2=7/2\), \(c_{14}=1\), \(c_1=-c_3=1/4\), positive mediator mass, squared mediator speed \(1/4\), and the acceleration coupling. Work with Gaussian initial values \(N=1,B=0\) and the normalized chart of the curved constraint construction. [Curved linear physical reduction at the landed revision](https://github.com/the-omega-institute/trureturing-experiments/blob/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state/README.md)

Let \(q=(\gamma,w,X)\) denote the retained spatial fields and \(p\) their momenta as coordinate densities. At fixed \(q\), the initial extrinsic curvature \(U\) determines \(\dot\gamma=2U\). The retained velocity Hessian before the linear constraints and gauges is invertible at the aligned slice. The gravitational form is \(U:U-(1+c_2)(\operatorname{tr}U)^2\), with positive trace-free block and nonzero negative trace block. At \(w=X=0\) the æther and mediator velocity squares contribute positive separate blocks. The acceleration mixing is linear in velocity, and terms from differentiating the normalization factors with respect to velocities vanish at \(w=X=0\). Thus for nearby jets the pointwise Legendre inverse is analytic. It depends on configurations and their first spatial derivatives. With configuration regularity \(H^r\) and velocity or momentum regularity \(H^{r-1}\), for fixed integer \(r\ge5\), this is an analytic change of charts. In particular its derivative identifies linear constrained jets and canonical variations. Invertibility here precedes the homogeneous volume gauge.

The exact shift Euler derivative defines the momentum one-form density. Rescale it only by the fixed constant \(M_P^2\sqrt{\det\bar\gamma}\) to define \(\mathsf M\), and take coordinate Haar means. For a smooth spatial vector field \(b\), use a spacetime diffeomorphism parameter \(\xi\) whose value on the slice is zero and whose time derivative is \(b\) there. With the active Lie convention, \(\delta B=b\), \(\delta q=0\) and \(\delta\dot q=\mathcal L_b q\). The normalized ADM chart has no time derivative of the lapse or shift. Invariance of the density and spatial integration by parts therefore give
\[
 -M_P^2\sqrt{\det\bar\gamma}\int b^i\mathsf M_i\,d^3x
   =\int p\cdot\mathcal L_b q\,d^3x .
\]
When \(b\) is constant this is the translation generator
\[
 J_b(q,p)=\int p\cdot\partial_b q\,d^3x
          =\int (p-\bar p)\cdot\partial_b(q-\bar q)\,d^3x.
\]
The last equality holds exactly because \(\bar q,\bar p\) are constant in space and the slice is periodic. Once the mean-zero momentum rows have been solved, these three generators measure all the remaining momentum rows. Division by the variable volume element would change that identification.

Use the projected implicit function map of the curved constraint construction with unrestricted seeds. For a small linear constrained jet \(u\), it adds the conformal, longitudinal and homogeneous trace correction so that the full lapse and mean-zero momentum rows vanish. In canonical coordinates, center at \((\bar q,\bar p)\), and call the resulting map \(F\). The argument applies on an open neighborhood of seeds. Its restriction to linear constrained canonical seeds satisfies \(F(0)=0\) and \(D F(0)u=u\) because the correction has zero first derivative on the linear constraint kernel. The inverse transform of this derivative gives the corresponding raw jet variation. This map commutes with translations, by uniqueness of the projected correction and preservation of the background and mean projection. The conformal and longitudinal Fourier inverse on nonzero modes, together with the coefficient \(25K/3\) in the mean lapse row, supplies the Banach implicit function theorem used here. [Curved constraint chart](https://github.com/the-omega-institute/trureturing-experiments/issues/1804)

## Necessity and independence of the representative

Write \(\Omega(v,w)=\int (q_v\cdot p_w-q_w\cdot p_v)\,d^3x\). For a canonical linear variation \(v=(q_v,p_v)\) and constant \(b\), define
\[
 J_{2,b}(v)=\int p_v\cdot\partial_b q_v\,d^3x
           =\tfrac12\Omega(\partial_b v,v),
 \qquad
 dJ_{2,b}(v)[w]=\Omega(\partial_b v,w).
\]
Both equalities use spatial integration by parts. On the linear constraint kernel the canonical two-form pulls back from the physical quotient. Its radical consists of the linearized diffeomorphism directions in the spatial fields and momenta. Spatial translations preserve the constraint kernel and the radical, so the quadratic expression and its derivative descend to the physical space. In particular pure gauge directions have zero quadratic charge, and adding such a direction to a linear constrained representative preserves the charge.

If a \(C^1\) curve of exact constraint jets has canonical derivative \(v\), its centered canonical values are \(a v+o(a)\). The exact quadratic translation formula gives \(0=a^2 J_{2,b}(v)+o(a^2)\). This proves the necessity for \(C^1\) curves in the jet Sobolev topology, including curves defined only on one side. Any exact spacetime solution supplies such constraint data on the chosen slice.

## Sufficiency for every Fourier stabilizer

Suppose \(v\) is a smooth physical tangent with \(J_{2,b}(v)=0\) for all \(b\). Use a translation-equivariant linear lift to the raw linear constraint kernel. It can be chosen using the curved Fourier reduction: remove the longitudinal æther tilt and the metric slots with one leg along the physical momentum on nonzero modes, impose their differentiated gauge conditions for the velocities, and use the exact linear auxiliary solution, then put the raw jet into the Gaussian initial chart. Every step at nonzero momentum is linear and within that Fourier mode. At the homogeneous mode use the volume gauge \(\delta a_{\rm vol}=0\) and solve the linear lapse constraint for its conjugate momentum. These algebraic choices are smooth on smooth Fourier data. They respect conjugacy of the modes at opposite wave vectors. Consequently the lift commutes with spatial translations, including those that stabilize \(v\). [Curved linear gauge and symplectic reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state/README.md)

Let \(S=\{b\in\mathbb R^3:\partial_b v=0\}\). Its annihilator \(S^\perp\) is the real span of the nonzero coordinate Fourier covectors carrying physical coefficients of \(v\), using the marked Euclidean coordinate pairing to identify vectors and covectors. Its dimension \(d\) is \(0,1,2\) or \(3\). Restrict the physical directions and the lifted seeds to modes with wave covectors in \(S^\perp\), including the zero mode. This is the fixed subspace of the translations generated by \(S\). The symplectic form on this subspace is nondegenerate. Each allowed Fourier pair \(k,-k\) carries the two real sine and cosine copies of the nondegenerate reduced form. The homogeneous reduced shape and covector pairs carry the remaining homogeneous symplectic form. Exact corrected data from the restricted seeds stay invariant under these translations because \(F\) is equivariant. Their exact \(J_b\) therefore vanishes for \(b\in S\).

For \(d=0\), the projected corrected family \(F(av)\) is homogeneous, which solves every remaining row. For \(d>0\), choose a basis \(b_1,\ldots,b_d\) for \(S^\perp\). The \(d\) vectors \(\partial_{b_i}v\) are independent in the restricted physical space by definition of \(S\). The linear forms \(w\mapsto\Omega(\partial_{b_i}v,w)\) on this space are independent by nondegeneracy. One may use finite Fourier support for their test directions because finite mode truncations preserve the restricted physical space and are dense among smooth data. Choose smooth restricted physical directions \(w_1,\ldots,w_d\) whose pairing matrix with these linear forms is invertible, and lift them with the same gauge. In the formulas below \(v,w_j\) now also denote the lifted canonical variations. Define
\[
 u(z)=v+\sum_{j=1}^d z_j w_j,\qquad
 V(a,z)=\int_0^1 D F(\theta a u(z))\,u(z)\,d\theta .
\]
Then \(F(a u(z))=a V(a,z)\) and \(V(0,z)=u(z)\). For each basis vector consider \(\mathcal R_i(a,z)=J_{2,b_i}(V(a,z))\). This is the smooth extension to \(a=0\) of \(a^{-2}J_{b_i}\) on the projected family. It vanishes at \((0,0)\), and
\[
 \partial_{z_j}\mathcal R_i(0,0)
       =\Omega(\partial_{b_i}v,w_j).
\]
The finite-dimensional implicit function theorem gives \(z(a)=O(a)\) solving all \(d\) charge equations on a common interval about zero. The exact constraints follow, with first variation \(v\), since \(F(a u(z(a)))=a v+O(a^2)\). This is a criterion for integrability of an individual smooth tangent, with a correction chosen in its stabilizer. [Arms, Marsden and Moncrief on momentum-map bifurcation](https://doi.org/10.1007/BF02046759)

The construction gives the required physical tangent modulo diffeomorphisms. A prescribed smooth pure gauge representative itself is tangent to pullbacks of the background by the local flow of its periodic generating vector field. For a representative differing from the chosen lift by a linearized diffeomorphism, compose the exact development with the corresponding small-amplitude pullbacks. If needed, restore the Gaussian initial lapse and shift by adjusting the first normal coordinate derivatives while fixing the slice identification. The resulting geometric jet represents the same tangent class, and the quadratic translation test is independent of these representative choices. For a pure gauge class with inhomogeneous raw representatives the stabilizer in the proof is the stabilizer of the physical class. It has \(d=0\).

The translation argument for the projected implicit function map gives smoothness in all spatial Sobolev orders on the same amplitude interval for smooth input directions. In the admissible finite-mediator Cauchy regime, choose the initial lapse and shift velocities for the separated gauge and apply the local solution theorem on a common short interval. For example, fix a sufficiently high Sobolev order, take the exact data curve on a small compact amplitude interval there, and use its uniform local bounds. In a common wave chart the linear energy estimate applied to the nonlinear difference quotient gives the linear approximation in a lower norm. Smooth data at higher order give an \(O(a^2)\) remainder there by subtracting the linear equation and estimating its quadratic source. [Finite mediator Cauchy theorem](https://github.com/the-omega-institute/trureturing-experiments/pull/1709)

## Examples on the marked torus

Use coordinate periods \(2\pi\), \(s=1\) at the slice and normalized Haar measure for the following charge values. In the transverse mediator sector take initial geometric metric and æther positions unperturbed, extrinsic curvature variation zero, and choose the mediator \(q_X,p_X\) transverse in each mode with all other canonical variations zero. These seed jets satisfy the linear normal rows. The acceleration and mixing contributions to the linear lapse row combine into the divergence of the canonical æther momentum. The background mediator is zero, its kinetic, spatial and mass energies are quadratic, and the projected mediator derivatives introduce no linear shift source at the background. In raw velocities the zero æther momentum condition at this slice amounts to \(\dot w_1=-\beta X_1/(M_P\sqrt{c_{14}})\). Each mode in the example has \(\operatorname{div}X_1=0\).

Consider the rank-one seed
\[
 q_X=e_x(\sin z+\cos 2z),\qquad
 p_X=e_x(2\cos z+\sin 2z).
\]
Its two harmonics contribute \(+1\) and \(-1\) to the \(z\)-charge. Their sum vanishes. A translated inversion would require both harmonics to be odd about the same center \(z_0\). The first requires \(\sin z_0=0\), which gives \(\cos 2z_0=1\), whereas the second requires \(\cos 2z_0=0\). Add \(e_y\sin x\), then \(e_z\sin y\), to \(q_X\) with zero associated momenta to obtain rank two and rank three without changing the charge. In each example the pairing matrix can be read from directions \(w_j\) with zero position and momentum \(\partial_{b_j}q_X\). With the axes ordered \(x,y,z\), the rank-three matrix is \(\operatorname{diag}(1/2,1/2,5/2)\). For a nonintegrable traveling-phase seed, take \(q_X=e_x\cos z\), \(p_X=e_x\sin z\). Its normalized \(z\)-charge is \(-1/2\), so it cannot be the first variation of a \(C^1\) exact constraint family.

The rational replay checks those cancellations, all four Fourier ranks, the charge Jacobian, and an inhomogeneous pure gauge family from a spatial shear of the background. It uses exact sine and cosine coefficient pairings. The analytic implicit function argument supplies the exact nonlinear geometry.

~~~sh
python3 -B ch39-curved-translation-taub.py
~~~
