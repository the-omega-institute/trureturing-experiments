# A regular free state on the full aligned curved LRS torus

The exact aligned periodic LRS solution has a regular pure quasifree state on its full reduced linear physical algebra. The nonzero Fourier modes have eight canonical pairs at every angle, and the homogeneous volume constraint leaves eleven pairs. The ultraviolet two-point wavefront relation follows the tensor, scalar, and common æther–mediator characteristic cones. The common æther–mediator speed group is transported as a rank-five block. [Exact curved axial tensor sector](https://github.com/the-omega-institute/trureturing-experiments/pull/1749) · [Local curl sector](https://github.com/the-omega-institute/trureturing-experiments/pull/1788) · [Research issue #1785](https://github.com/the-omega-institute/trureturing-experiments/issues/1785)

## Background, constraints and gauge

Use the exact metric and aligned æther of the curved axial tensor sector,
\[
\bar\gamma=\operatorname{diag}(s^{-1},s^{-1},s^4),\qquad
s=1+\varepsilon t>0,\qquad \bar v=\sqrt{\det\bar\gamma}=s,\qquad
\bar u=\partial_t,\qquad \bar X=0.
\]
In the background orthonormal coframe let \(K=\varepsilon/s\), \(\bar K=K\operatorname{diag}(-1/2,-1/2,2)\), and use
\[
c_{13}=0,\quad c_2=7/2,\quad \alpha=c_{14}=1,\quad
c_1/\alpha=c_X^2=1/4,\quad M>0,\quad \beta\ne0.
\]
Take a nonzero expansion parameter \(arepsilon>0\) and restrict to \(s>0\). The gravitational ADM quadratic form on symmetric matrices is \(Q(U)=|U|^2-(1+c_2)|\operatorname{tr}U|^2\). The background satisfies \(Q(\bar K)=0\) and \(\bar v\bar K=\mathrm{constant}\), giving the aligned vacuum constraint and evolution. The æther acceleration, twist and mediator vanish, and the expansion has no spatial gradient. [Aligned Bianchi I equations, Carruthers and Jacobson](https://arxiv.org/abs/1011.6466)

Take covariant tilt \(w_i=u_i\), mediator components \(X_i\), lapse \(N\) and contravariant shift \(B^i\). The exact algebraic normalization chart is
\[
\Gamma=\sqrt{1+\gamma^{ij}w_iw_j},\qquad
u^0=\Gamma/N,\qquad u^i=w^i-\Gamma B^i/N,\qquad
u_0=-N\Gamma+B^iw_i,\qquad X_0=-u^iX_i/u^0.
\]
The normalized identity \(a_\mu=u^\nu(du)_{\nu\mu}\) gives \(\delta a_i=\dot w_i+\partial_i n\), with \(n=N-1\). The linear curl is \((du)_{ij}=\partial_i w_j-\partial_j w_i\). The expression
\[
\nabla_\mu u^\mu
 =\frac{\partial_t(\sqrt\gamma\,\Gamma)
        +\partial_i(N\sqrt\gamma\,w^i-\sqrt\gamma\,\Gamma B^i)}
        {N\sqrt\gamma}
\]
contains no lapse or shift time derivative. The \(c_1,c_3\) derivative terms combine to the exterior square \(-c_1(du)_{\mu\nu}(du)^{\mu\nu}/2\) and \(c_4a_\mu a^\mu\) supplies the remaining acceleration coefficient \(\alpha\) in the bracket with gravitational prefactor \(M_P^2/2\). At \(\bar X=0\) the mediator Hessian uses the linear exterior electric and curl terms and \(\delta\Theta_X=\bar\gamma^{ij}\partial_i X_j\). Its acceleration coupling is \(\beta M_P\sqrt{\alpha}\, X^i(\dot w_i+\partial_i n)\) at quadratic order. Hence \(n,B^i\) have no time derivatives in the quadratic action.

Let \(\kappa\) be the nonzero physical Fourier covector in the orthonormal coframe, \(\rho=|\kappa|\), \(e=\kappa/\rho\), and \(P_\perp=I-ee^{\mathsf T}\). A time gauge parameter changes \(w_\parallel=e^iw_i\) by \(-i\rho\xi^0\). Fix \(w_\parallel=0\) first. The metric variation also has \(2\bar K_{ij}\xi^0\), which is included before the spatial gauge fixing. At fixed time gauge, the spatial gauge changes the components \(h(e,\cdot)\) through the map \(\xi\mapsto i\rho(e\otimes \xi+\xi\otimes e)\). Its longitudinal and transverse parts have coefficients \(2i\rho\) and \(i\rho\). Thus \(h(e,\cdot)=0\) fixes the remaining gauge uniquely. These operations respect the reality relation of opposite Fourier modes. Conversely the linear Noether identity in this chart recovers the eliminated \(w_\parallel,h(e,\cdot)\) equations from the auxiliary and retained equations. Once those hold, the omitted Euler derivatives pair against this same invertible triangular map on arbitrary gauge parameters. The retained metric, tilt and mediator fields have dimensions \(3,2,3\) at each nonzero momentum.

## Exact auxiliary block and velocity Hessian

Suppress the positive common factor \(M_P^2\bar v/2\). Use complex modes with Hermitian pairings and pair each with its conjugate mode. Denote by \(D=\rho\operatorname{sym}(e\otimes b)\) the spatial shift derivative, incorporating the factor \(i\) in \(b\). This shift matrix spans the symmetric matrices whose restriction to \(e^\perp\times e^\perp\) is zero. With the physical fields zero the æther is the slice normal and the ADM terms reduce exactly to \(Q(\bar K-D)/(1+n)\) plus the lapse gradient term. The curvature and mediator terms vanish in this auxiliary block. The lapse and shift quadratic form is
\[
\alpha\rho^2|n|^2+\tfrac12\rho^2|b_\perp|^2-c_2\rho^2|b_\parallel|^2
+2\rho\operatorname{Re}\!\left[\overline n\,
     \big(\bar K-(1+c_2)K I\big)e\cdot b\right].
\]
There is no contribution to \(|n|^2\) from the background ADM kinetic term because \(Q(\bar K)=0\).

For the velocity Hessian additionally keep \(F=\dot h/2\) with restriction to \(e^\perp\), evaluating the quadratic form at zero configuration fields while retaining their velocities. The whole metric part together with the lapse gradient term is
\[
Q(F-D-n\bar K)+\alpha\rho^2|n|^2.
\]
This follows from \(Q(\bar K)=0\) and the expansion of \(Q(\bar K+F-D)/(1+n)\) to quadratic degree. A term involving the time derivative of the moving coframe is linear in a configuration field and drops in this evaluation. At zero \(w\), differentiating the moving gauge \(e\cdot w=0\) gives \(e\cdot\dot w=0\). Therefore \(\alpha|\dot w+\partial n|^2=\alpha|\dot w|^2+\alpha\rho^2|n|^2\) in the velocity Hessian. The projected mediator electric square gives \(|\dot X|^2\) with its positive canonical prefactor. The acceleration coupling has only one time derivative. Terms quadratic in the small-field contribution to \(\Gamma\) can contain \(w\cdot\dot w\) with a factor of the background expansion and hence vanish at zero configuration. The background acceleration and exterior curl are zero, so the first variations suffice for their squares.

Absorb the longitudinal part of \(n\bar K\) in \(D\), and set \(\bar K_\perp=P_\perp\bar K P_\perp\). Eliminating the shift in \(Q(F-D-n\bar K)\) is stationary elimination of two positive transverse directions and one negative longitudinal direction. For \(T\) supported in \(e^\perp\), the resulting form is
\[
G_0(T)=|T|^2+\frac{1+c_2}{c_2}|\operatorname{tr}T|^2,
\qquad T=F-n\bar K_\perp.
\]
In fact the transverse parts of the redefined \(D\) attain zero. If \(d=D(e,e)\), its part of \(Q(T-D)\) is \(-c_2|d|^2+2(1+c_2)\operatorname{Re}(\overline{\operatorname{tr}T}d)\). Its stationary value adds \((1+c_2)^2|\operatorname{tr}T|^2/c_2\) to \(|T|^2-(1+c_2)|\operatorname{tr}T|^2\).

The lapse Schur complement is therefore
\[
S=\alpha\rho^2+G_0(\bar K_\perp).
\]
Writing \(y=e_z^2\), the transverse eigenvalues of \(\bar K_\perp\) are \(-K/2\) and \(K(2-5y/2)\), counting both at the axis. Thus
\[
G_0(\bar K_\perp)=\frac{25K^2}{14}(4-11y+8y^2)
                 \ \ge\ \frac{25K^2}{64}.
\]
This proves that the full auxiliary block is invertible for every nonzero momentum with no small-curvature condition. Adding back the lower-order physical terms changes the right-hand side of the auxiliary equation. They leave this block itself unchanged because it is the Hessian at zero physical fields.

Lapse elimination gives the exact metric velocity form
\[
G_{\rm red}(F)=G_0(F)
 -\frac{|\langle\bar K_\perp,F\rangle_{G_0}|^2}
        {\alpha\rho^2+G_0(\bar K_\perp)}
\ \ge\
 \frac{\alpha\rho^2}{\alpha\rho^2+G_0(\bar K_\perp)}\,G_0(F).
\]
The two transverse tilt and three mediator velocity squares remain positive and independent in this Hessian. On a compact interior time interval the torus gives \(\rho\) a uniform positive lower bound over nonzero modes, so the inequality is uniform in direction and momentum there.

The resulting Legendre map is invertible. On the gauge slice the canonical one-form has no lapse or shift momentum terms, so substituting their exact stationary solutions pulls it back to the canonical one-form of the reduced Lagrangian. This remains true for the time-dependent orthonormal splitting because its derivative enters the reduced Lagrangian before taking its canonical momenta. The symplectic form is nondegenerate on the eight retained canonical pairs. For real fields the nonzero Fourier modes have the usual conjugacy relation, or equivalently separate real sine and cosine amplitudes.

## Principal frequencies

At order two in temporal and spatial frequency the covariant tilt contributes \(\alpha|\dot w_\perp|^2-c_1\rho^2|w_\perp|^2\). The mediator curl and divergence squares together give \(c_X^2\rho^2|X|^2\), including the longitudinal mediator. Background connection terms introduce at most one derivative at this order of perturbation. The leading shift cancellation above gives \(G_0(F)\). For the metric trace write \(h=2\psi P_\perp+h_{\mathrm{TT}}\), with \(h_{\mathrm{TT}}\) transverse and trace-free. Then \(\delta R=4\rho^2\psi\) and the integrated curvature quadratic form in the common gravitational factor gives \(2\rho^2|\psi|^2-\rho^2|h_{\mathrm{TT}}|^2/4\). One may compute the trace term in the conformal representative \(h=2\psi I+h_{\mathrm{TT}}\) since their difference is a principal spatial gauge variation. The lapse contributes \(\alpha\rho^2|n|^2+4\rho^2\operatorname{Re}(\overline n\psi)\), leaving trace gradient coefficient \(2-4/\alpha\). The trace kinetic coefficient from \(G_0\) is \(2(2+3c_2)/c_2\). The frequency branches \(\pm c_\ell\rho\) have squared speeds and positive-branch multiplicities
\[
(1,2),\qquad (7/25,1),\qquad (1/4,5).
\]
The rank-five group is the transverse æther and the three mediator components. Transport of its modes can use the entire group, since the principal operator has the same eigenvalue across it. Positivity here is a statement about the velocity Hessian and the principal energy.

## Homogeneous canonical reduction

At \(k=0\), homogeneous shifts generate time-dependent torus translations. The normalized covectors \(w_i,X_i\) and the homogeneous spatial metric are invariant under these shifts, and the homogeneous spatial momentum constraints vanish on the homogeneous ansatz. The marked torus allows the spatial metric to have all six independent homogeneous components.

Write \(\gamma=e^{2a}\widehat\gamma\), with \(\det\widehat\gamma=1\), and let \(\Sigma\) be the trace-free part of the ADM extrinsic curvature. The aligned homogeneous gravitational bracket is
\[
Q=\operatorname{tr}\Sigma^2-3(2+3c_2)(\dot a/N)^2.
\]
The Legendre transform before reduction is nondegenerate in the metric, tilt and mediator velocities. At the background tilt and mediator values zero, the homogeneous Hamiltonian constraint has
\[
\frac{\partial C}{\partial p_a}=\frac{\dot a}{N}
=\frac{\varepsilon}{3s}\ne0.
\]
This is the Hamilton equation for \(a\), or follows by writing \(p_a=-M_P^2 v V_{\rm torus}\,3(2+3c_2)\dot a/N\). The homogeneous time gauge \(\delta a=0\) is therefore admissible. The linearized constraint solves uniquely for \(\delta p_a\), and the volume pair drops out of the canonical symplectic form on this slice. Five homogeneous shape pairs, three tilt pairs and three mediator pairs remain. The constraint reduces the phase space in canonical variables. A configuration-only Legendre map taken after imposing the volume gauge can have a radial degeneracy from the square-root shape Hamiltonian.

The homogeneous and nonzero Fourier counts describe the linear reduced phase space. The nonzero velocity and principal estimates here supply the algebraic reduction for a separate microlocal state construction.

## High-frequency splitting and constant-past state

Choose \(c_{14}=1\), \(c_2=7/2\), \(c_1=-c_3=1/4\), \(c_4=3/4\), and one mediator of positive mass and nonzero acceleration coupling. Its squared exterior and divergence speeds are both \(1/4\). Freeze the orthonormal spatial coframe at any point of the aligned homogeneous background. The leading, degree-two part of the action contains no derivative of the background coefficients and equals the flat physical principal action in that coframe. The lower order contributions involve the homogeneous extrinsic curvature, its derivatives, the acceleration mixing, or the mass. In the nonzero-mode gauge, the transverse spatial metric gauge differs from the flat trace gauge by a spatial gauge transformation. The transverse trace, tensor and covector polarizations have the same principal dynamics in both gauges. Taking the leading part of the auxiliary Schur complement commutes with this freezing, since the auxiliary principal block is uniformly invertible. The speeds and multiplicities are
\[
(c_T^2,m_T)=(1,2),\qquad
(c_S^2,m_S)=(7/25,1),\qquad
(c_{A,X}^{\,2},m_{A,X})=(1/4,5).
\]
For the spatial comoving covector \(k\), the physical length is
\(\kappa(t,k)=(s|k_\perp|^2+s^{-4}k_z^2)^{1/2}\). The curvature and acceleration mixing vary with time in the exact reduced system. The leading signed frequencies are \(\pm c_j\kappa(t,k)\). [Flat reduced principal action](https://github.com/the-omega-institute/trureturing-experiments/issues/1700) · [Flat multicone state](https://github.com/the-omega-institute/trureturing-experiments/pull/1747)

In a local smooth frame for the physical polarization bundle, scale the chosen nonzero-mode canonical data by \(q\mapsto |k|^{1/2}q\), \(p\mapsto |k|^{-1/2}p\). The frame may depend on time and direction. Its time connection is of order zero in the generator. The reduced Hamilton matrix in the scaled variables is of order \(|k|\), with a smooth classical expansion in \(|k|^{-1}\) on compact time intervals. This follows from Fourier transformation of the quadratic action, the homogeneous background, exact auxiliary inversion, and the regular velocity Hessian. In particular all inverses used in the high-mode expansion have an invertible leading coefficient uniformly in direction. The leading Hamiltonian Hessian \(H_0(t,\widehat k)\) is positive by the frozen principal action. Thus \(iH_0^{1/2}JH_0^{1/2}\) is Hermitian, where \(J\) is the real canonical Hamilton matrix. Its eigenvalues in each band are the single scalar \(\pm c_j\kappa(t,\widehat k)\). The lower bound on \(\kappa(t,\widehat k)\) on compact intervals gives uniform gaps between all distinct signed bands.

Choose a compact physical time slab and extend its Hamilton matrices to an auxiliary past by a smooth evaluation of the time parameter, constant on an earlier half-line and identical to the original time around the slab. Do this in the original canonical variables on a fixed, smoothly trivialized time interval, with the real Fourier pairing preserved. For example the constrained metric and tilt planes are identified at different times by smooth orthogonal projector transport, with their cotangent lifts on momenta. The resulting evolution is symplectic. On the constant past and at large \(|k|\), the exact Hamiltonian is positive. Give it the pure Gaussian ground covariance in every high mode. In each of the remaining finitely many modes, including all homogeneous canonical pairs, choose a pure Gaussian covariance. These are choices of state on the given slab. The rotation of the polarization frame and our extension in time only supply coordinates and initial data.

For the high modes, conjugate the generator by \(H_0^{1/2}\), which puts its principal part in skew-Hermitian form. The resulting extra time connection is of order zero too. For each direction the orthogonal band projectors \(P_j(t,\widehat k)\) are smooth by the gap. For a chosen reference time their ranges can be identified through the unitary generated by \(\sum_j(\partial_t P_j)P_j\). Its commutator with \(P_j\) equals \(\partial_t P_j\), and the generator is skew Hermitian since \(\sum_jP_j=I\). This lets us work with fixed block bundles through the interval. All constructions use the projectors or local frames and admit a global symbol interpretation on the direction sphere.

In these blocks the principal generator is scalar on each band. Remove lower-order off-diagonal terms by the Sylvester recursion. At each order its off-block coefficient is determined by dividing the previous residual by the difference of the leading eigenvalues, and its diagonal coefficient is kept as within-band transport. Cutoffs in \(|k|\) yield an asymptotic sum agreeing with the identity to leading order. This gives smoothing off-band errors and smooth, order-zero transport inside each block after removal of its scalar phase. At the stationary past slice, the exact spectral projector of the full positive Hamiltonian differs from the transported block projector by a rapidly decreasing symbol. This follows from the resolvent identity applied after block diagonalization. The contours have radius proportional to \(|k|\), on them both resolvents are \(O(|k|^{-1})\), and the off-block error is rapidly decreasing. Therefore the exact stationary vacuum selects the positive blocks modulo smoothing. At finite times Duhamel keeps those errors smoothing, since the principal generator is skew Hermitian and the remaining coefficients of the conjugated evolution are uniformly bounded. Each time derivative costs at most one power of \(|k|\), which preserves rapid decay. [Time-dependent Cauchy diagonalization](https://arxiv.org/abs/1602.00930)

The spectral calculation describes the exact covariance obtained by symplectic transport from the past. Positivity, purity and the exact CCR come from that transport and the pure Gaussian Cauchy data. Both the exact propagation and its inverse preserve rapidly decreasing Fourier data because the scaled high-frequency evolution is uniformly bounded on compact intervals, with polynomial frequency factors for differentiation and for changing coordinates. Consequently the mode covariance is a distribution and the real smooth-data flow carries a pure regular quasifree state to the physical slab. The low and homogeneous contributions are smooth kernels.

## The physical wavefront relations

Locally in direction, the two-point covariance on the gauge-fixed physical configuration components is a sum of Fourier integral kernels with phases
\[
k\cdot(x-x')-c_j\int_{t'}^t\kappa(u,k)\,du .
\]
On the full spatial torus the kernels are periodized in \(x-x'\). The stationary phase relations are the future null propagation relations for
\[
g_{c_j}=-dt^2+c_j^{-2}
        \big[s^{-1}(dx^2+dy^2)+s^4 dz^2\big] .
\]
In particular the temporal first covector is \(-c_j\kappa(t,k)\). Gauge-fixed configurations can be represented as spatial metric and covector arrays using their smooth Fourier projections. This avoids a global choice of polarization vectors. At high frequency the configuration projection of a positive eigenvector in any cluster is injective, since in the frozen principal canonical system the velocity relation determines its momentum from its configuration. The leading covariance on the cluster is strictly positive on the past configuration subspace. The transport matrix in a fixed signed band is invertible. The leading two-time matrix amplitude consequently has full band rank on its two endpoint subspaces, with order \(-1\) under the canonical scaling. Its nonzero elliptic part on each band gives the reverse wavefront inclusion. Distinct speed relations have distinct time covectors at fixed nonzero \(k\). Taking the union over directions and all configuration components gives exactly the three future relations. Periodization preserves the local relation, with the spatial displacement understood modulo the periods.

For gauge-invariant compactly supported sources on the small-background slabs of the previously established Peierls construction, the symplectic quotient and its Green response give the same commutator. The unique signed causal solution from the reduced canonical action implements the generator associated with each such source. The metric-domain support theorem for the covariant source response therefore applies to the commutator of this state on those observables. The explicit Fourier gauge for the state need not be used as a locality prescription. This construction is for the full linear physical algebra. Nonlinear Taub integrability, an interacting relational algebra, and nonlinear continuum evolution remain open. [Signed physical Peierls form](https://github.com/the-omega-institute/trureturing-experiments/pull/1726)

## Replay

The exact rational script checks the Fourier gauge map, the direct auxiliary and reduced velocity Schur complements, the lapse bound, all principal squared speeds and multiplicities, and the homogeneous volume bracket and reduced pair count. The constant-past covariance, smoothing conjugation, and wavefront equality use the analytic proof.

~~~sh
python3 -B ch39-curved-full-state.py
~~~
