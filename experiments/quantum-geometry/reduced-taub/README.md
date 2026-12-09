# Translation Taub criterion with a fixed-number acoustic reference

On the homogeneous gravitating reference with zero material relabeling charge and fixed total particle number, a smooth linear physical Cauchy tangent extends to exact periodic data precisely when all three quadratic translation charges vanish. The charge is the sum over the geometric, mediator and acoustic canonical pairs. A pressure wave can carry a nonzero charge even after its linear geometric constraints have been solved. A transverse mediator mode can cancel that charge. [Research issue #1858](https://github.com/the-omega-institute/trureturing-experiments/issues/1858)

## The projected constraint inverse with pressure

Use the expanding aligned homogeneous background of the fixed-number scalar pressure model. The spatial metric and its canonical background data are constant in periodic coordinates. Take a Gaussian initial slice with mean curvature \(K>0\), write \(m=M_P^2\), \(v=\sqrt{\det\gamma}\), and let \(\bar\Sigma=\bar K-KI/3\) in the background orthonormal coframe. The lapse constraint has background value \(Q(\bar K)=-2\bar\rho_{\rm f}/m\), where \(Q(U)=|U|^2-(1+c_2)(\operatorname{tr}U)^2\), \(c_2=7/2\), and \(\bar\rho_{\rm f}>0\). The background scalar potential has zero spatial gradient. [Scalar pressure reduction](https://github.com/the-omega-institute/trureturing-experiments/tree/038f70d23b3fecb802e598dbcd40e5028853c691/experiments/quantum-geometry/zero-material-charge) · [Reduced background and Fourier analysis](https://github.com/the-omega-institute/trureturing-experiments/tree/741ed346dcb4b08779be9af32dbf53d39ca593ac/experiments/quantum-geometry/reduced-gravitating-state)

Take the raw geometric jets of the projected vacuum chart, with \((\phi,P_\phi)\) as the independent scalar initial variables. Here \(P_\phi=-v n\Gamma\) is the negative coordinate number density. The mean of \(P_\phi\) is fixed, so the total number is exact throughout this chart. At fixed spatial gradient and metric, \(-P_\phi/v\) as a function of the specific enthalpy \(H\) is
\[
 [(1+w)C]^{-1/w}H^{1/w-1}\sqrt{H^2+|d_\Sigma\phi|_\gamma^2}.
\]
It is strictly increasing for \(H>0\) and \(0<w<1\). Its analytic local inverse at the positive background gives the scalar velocity in the Gaussian chart. Initial configurations have regularity \(H^r\) and velocities or coordinate momenta \(H^{r-1}\), for integer \(r\ge5\). As in the vacuum chart, the geometric Legendre map is invertible before imposing the linear constraints. The scalar Legendre map uses one spatial derivative of \(\phi\). Its stress tensor is algebraic in the recovered fluid data and metric. The nonlinear normal rows are therefore analytic into \(H^{r-2}\). This argument works at a given positive density.

Use the same geometric conformal, trace-free longitudinal curvature, and mean trace corrections as in the vacuum chart, holding scalar position and scalar momentum fixed along the correction columns. In particular the conformal column scales the metric by \(e^{2\psi}\) while leaving the mixed background curvature fixed. Normalize the lapse row by \(2/(mv)\) and the shift row by the fixed \(m\bar v\). The shared geometric derivative is the vacuum chart formula with the current \(\bar\Sigma,K\). At \(\nabla\bar\phi=0\) the scalar contribution to the normalized lapse is \(-2\rho_{\rm f}/m\), with \(n=-P_\phi/v\). The conformal variation at fixed \(P_\phi\) is
\[
 \delta\rho_{\rm f}=-3(1+w)\bar\rho_{\rm f}\psi,\qquad
 \delta(-2\rho_{\rm f}/m)=6(1+w)\bar\rho_{\rm f}\psi/m.
\]
The coordinate energy density instead has variation \(-3w\bar v\bar\rho_{\rm f}\psi\). The scalar contribution to the fixed-density shift row is \(-P_\phi\,d_\Sigma\phi/(m\bar v)\), which has zero derivative along the geometric correction columns.

For a nonzero physical Fourier covector \(\xi=\rho_k e\), the longitudinal row still has shift block \(-\rho_k^2(I+ee^\mathsf{T}/3)\). With the conformal coefficient above, the scalar Schur denominator is
\[
 4\rho_k^2+\frac{6(1+w)\bar\rho_{\rm f}}{m}
 +12\left(|\bar\Sigma e|^2-\tfrac14(e\cdot\bar\Sigma e)^2\right)
 \ \ge\ 4\rho_k^2.
\]
The same \(O(\rho_k^{-2})\) large-mode bounds on the diagonal inverse blocks hold. The metric conformal correction \(\psi\) is required to have zero mean. At zero momentum the mean curvature correction solves the lapse row with coefficient \(2(2/3+c_2)K>0\). Thus the projected Banach implicit function theorem still solves all lapse and mean-zero momentum rows on a neighborhood in the fixed-number chart. The projection and correction commute with all coordinate translations. Transforming back to canonical coordinates gives a centered map \(F\) with \(F(0)=0\) and \(DF(0)v=v\) for every linear constrained seed \(v\). The scalar is held fixed along the projected correction at each seed. The later finite-dimensional charge correction may change its mean-zero data. [Vacuum projected constraint inverse](https://github.com/the-omega-institute/trureturing-experiments/tree/71c11fc53dd9966cd1eee15572de78302ad3644d/experiments/quantum-geometry/curved-inversion-ift)

## Exact translation generator and all stabilizer ranks

For a constant coordinate vector \(b\), canonical covariance identifies the remaining integrated normal row, up to its fixed normalization and sign, with \(J_b(q,p)=\int p\cdot\partial_b q\,d^3x\). The scalar adds \(P_\phi\partial_b\phi\) to the integrand. The backgrounds are constant in space, so periodicity gives the exact identity
\[
 J_b(q,p)=\int(p-\bar p)\cdot\partial_b(q-\bar q)\,d^3x .
\]
Consequently exact curves through the background can have tangent \(v\) only if \(J_{2,b}(v)=\int p_v\cdot\partial_b q_v=0\) for all three translations. In the canonical sign convention \(\Omega(v,w)=\int(q_v\cdot p_w-q_w\cdot p_v)\), one has \(J_{2,b}(v)=\Omega(\partial_bv,v)/2\) and \(dJ_{2,b}(v)[w]=\Omega(\partial_bv,w)\). Since translations preserve the linearized constraints and their gauge radical, the charge descends to the physical quotient. Fixing total number and identifying constant potential shifts commute with translations. A moving canonical frame that is translation-equivariant on each slice preserves \(J_{2,b}\) by this same symplectic formula.

For sufficiency, use the translation-equivariant per-mode Fourier gauge and linear auxiliary solution of the reduced system. This supplies a smooth linear representative in the raw linear constraint space after putting initial lapse and shift in Gaussian form. The homogeneous volume gauge and fixed-number constant-shift reduction give the homogeneous representative. For a physical tangent \(v\), let \(S=\{b:\partial_b v=0\}\). Restrict admissible seed directions to the \(S\)-fixed Fourier subspace. Its symplectic form is nondegenerate, since each allowed opposite pair of nonzero modes has its full reduced canonical form and the reduced homogeneous form is nondegenerate. The projected exact data remain \(S\)-fixed, so their exact \(J_b\) vanish for \(b\in S\).

Write \(d=\dim S^\perp\). If \(d=0\), the homogeneous projected data already solve all normal rows. Otherwise a basis \(b_i\) of \(S^\perp\) gives independent vectors \(\partial_{b_i}v\). Pick smooth \(S\)-fixed directions \(w_j\) for which \(\Omega(\partial_{b_i}v,w_j)\) is invertible, using finite Fourier truncations if desired. Put \(u(z)=v+\sum_j z_jw_j\). By the exact quadratic generator, \(a^{-2}J_{b_i}(F(a u(z)))\) extends smoothly at \(a=0\), with limiting value \(J_{2,b_i}(u(z))\). At \((a,z)=(0,0)\) it vanishes for a zero-charge tangent, and its \(z\)-Jacobian is the pairing matrix. The finite-dimensional implicit function theorem gives \(z(a)=O(a)\). Hence \(F(a u(z(a)))\) solves all exact constraints at fixed number and differs from \(a v\) by \(O(a^2)\) in centered variables. This covers stabilizer ranks zero through three. The translation argument for the projected inverse gives smooth spatial data on the same amplitude interval. The pressure-supported local Cauchy theorem gives exact developments on a common small slab. [Vacuum translation Taub criterion](https://github.com/the-omega-institute/trureturing-experiments/tree/e8184f987e48f6d0d80c40b71b7c70778028a68a/experiments/quantum-geometry/curved-translation-taub) · [Positive-pressure local evolution](https://github.com/the-omega-institute/trureturing-experiments/tree/4d85ed0de57fc81dbe33f2492a5cf15106edd6db/experiments/quantum-geometry/pressure-reference)

## A scalar charge canceled by a mediator

Here is an exact algebraic fixture for the constraint rows and the stabilizer correction. Use normalized Haar measure on a \(2\pi\)-periodic coordinate torus. In a slice with \(\bar\gamma=I\), take \(m=1/4\), \(\bar n=\bar H=1\), \(C=3/4\), \(w=1/3\), \(\bar P_\phi=-1\), and \(\bar K=\operatorname{diag}(-1/4,-1/4,2)\). These data obey \(Q(\bar K)=-6=-2\bar\rho_{\rm f}/m\). Set
\[
 \phi_1=\cos z,\quad P_{\phi,1}=\sin z,\qquad
 h_1=0,\quad \delta K=\operatorname{diag}(A,A,B),
\]
where \(A=(-56\sin z-76\cos z)/25\) and \(B=(144\sin z+224\cos z)/25\). The linear lapse row reduces to \(-14A-19 B/4=4\sin z\). The shift condition along the varying axis reduces to \(-9A-7B/2=-4\cos z\), after the zero integration constant is chosen. These are satisfied exactly. The scalar contribution to the \(z\)-charge is \(-1/2\). The curvature variation contributes no quadratic translation charge because \(h_1=0\).

Include the transverse mediator canonical data \(q_X=e_x\cos z,\ p_X=-e_x\sin z\), keeping the æther's position and canonical momentum variations zero. In raw velocities the æther velocity is chosen to cancel the acceleration coupling in its canonical momentum. The transverse fields leave the two displayed linear conditions intact. Their \(z\)-charge is \(+1/2\), so the combined tangent extends. Position-only transverse mediator harmonics \(e_y\cos x\) and \(e_z\cos y\) can be included to obtain stabilizer complements of ranks two and three with the same zero total. Directions whose only canonical data are mediator momenta \(\partial_{b_j}q_X\) yield the pairing matrix \(\frac12 I\) on the chosen active axes. Removing the original mediator pair leaves the nonzero acoustic translation charge and a nonintegrable tangent.

The criterion concerns classical tangents to exact data and their local developments. Imposing these quadratic charges as operators, and solving higher-order quantum constraints in the interacting theory, are separate problems.

## Replay

Run the exact standard-library checks.

~~~sh
python3 -B ch39-reduced-taub.py
~~~
