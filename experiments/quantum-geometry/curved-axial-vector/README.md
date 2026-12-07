# A coupled axial vector Hadamard sector on a curved æther vacuum

The aligned periodic LRS vacuum supports a coupled vector sector with two equal submetric principal speeds. The vector shift decouples at fixed covariant æther tilt. On the time–axis cylinder the reduced action has a skew time connection, a symmetric matrix potential and a positive kinetic form. A quasifree acoustic Hadamard state exists with the signed Peierls commutator, including the homogeneous tilt and mediator modes. The fixed tilt and mediator fields have a nonzero mixed short-distance coefficient along the acoustic null relation. [Curved axial tensor sector](https://github.com/the-omega-institute/trureturing-experiments/pull/1749) · [Covariant exterior mediator](https://github.com/the-omega-institute/trureturing-experiments/pull/1699) · [Flat acceleration coupling](https://github.com/the-omega-institute/trureturing-experiments/pull/1677)

## Background and vector constraints

Use signature \((-+++)\), gravitational prefactor \(M_P^2/2>0\), and a periodic spatial torus with equal transverse periods, of coordinate area \(V_\perp\). On an open proper-time interval with \(s=1+\varepsilon t>0\), \(\varepsilon>0\), put
\[
g=-dt^2+a^2(dx^2+dy^2)+b^2dz^2,\quad
 a=s^{-1/2},\quad b=s^2,\quad v=a^2 b=s,\quad u=\partial_t,\quad X_\mu=0.
\]
Write \(K=\dot v/v=\varepsilon/s\). The exponents have sum one and sum of squares \(9/2=1+c_2\) for \(c_2=7/2\). This gives the homogeneous lapse constraint. Both \(v K^i{}_j\) and \(vK\) are constant, giving the aligned metric evolution equation. The æther acceleration and twist vanish, the expansion is spatially constant, and the vanishing mediator solves its field equation. The spacetime curvature component \(R_{\hat x\hat y\hat x\hat y}=\varepsilon^2/(4s^2)\) shows that the spacetime is curved. Choose \(c_{13}=0\), \(\alpha=c_{14}=1\), and \(c_1/\alpha=c_X^2=c^2=1/4\). The mediator has \(M>0\) and acceleration coupling \(+\beta M_P\sqrt{\alpha}\,X^\mu u^\nu\nabla_\nu u_\mu\), with real \(\beta\ne0\). Its other terms are the exterior electric and curl squares, the projected divergence square and the mass square. [Aligned Bianchi I equations](https://arxiv.org/abs/1011.6466) · [Mediator action](https://github.com/the-omega-institute/trureturing-experiments/pull/1699)

Average over the transverse torus. The real quarter-turn vector block has complex eigenvalues \(\pm i\) and consists of the two transverse components of \(h_{zA}\), shift, tilt and mediator, with \(A=x,y\). Scalars and the transverse trace-free tensor have quarter-turn eigenvalues \(+1\) and \(-1\), respectively. Transverse reflections and the quarter-turn give two identical independent real polarizations in the vector block. The covariant perturbations \(w_A=\delta u_A\) and \(X_A=\delta X_A\) are invariant under the averaged infinitesimal diffeomorphisms. For the former, the variation of the background covector \(-dt\) is a transverse derivative of the time gauge parameter, which averages to zero. The background mediator is zero.

At \(k_z\ne0\), a transverse periodic diffeomorphism can set \(h_{zA}=0\) because its linear gauge variation is \(a^2\partial_z\xi^A\), up to the overall convention for \(\xi^A\). At \(k_z=0\), reflection \(z\mapsto-z\) puts the homogeneous \(h_{zA}\) in an odd block and the homogeneous \(w_A,X_A\) in the even block. A time-dependent homogeneous transverse translation gauges away the homogeneous shift. These operations retain the even homogeneous \(w_A,X_A\) in the reduced phase space.

In the gauge \(h_{zA}=0\), use contravariant transverse shift \(B^A\) and the exact lapse-one chart
\[
g=-dt^2+a^2|dx^A+B^A\,dt|^2+b^2dz^2,\qquad
u^t=\Gamma,\quad u^A=a^{-2}w_A-\Gamma B^A,\quad u^z=0,\quad
\Gamma=\sqrt{1+a^{-2}|w|^2}.
\]
Then \(u_A=w_A\), \(u_t=-\Gamma+B^Aw_A\), and \(\sqrt{-g}=v\). This chart enforces \(g(u,u)=-1\) for arbitrary \(B,w\). The normalized æther acceleration obeys \(a^{(u)}_\mu=u^\nu(du)_{\nu\mu}\). Hence \(\delta a^{(u)}_A=\dot w_A\) and the linear spatial curl is \((du)_{zA}=\partial_z w_A\), both independent of the shift. The \(c_1,c_3\) terms combine to \(-c_1(du)_{\mu\nu}(du)^{\mu\nu}/2\) in the gravitational density because \(c_3=-c_1\). Together with \(+c_4 a^{(u)}_\mu a^{(u)\mu}\) they give the kinetic coefficient \(\alpha=c_1+c_4\).

The full expansion in this chart is
\[
\nabla_\mu u^\mu=v^{-1}\partial_t(v\Gamma)
   =K+\frac{\partial_t(v a^{-2}|w|^2)}{2v}+O(|w|^4)
\]
in perturbative degree. Transverse derivatives vanish, which removes the shift contribution even before expanding. The quadratic term in \(-M_P^2c_2 v(\nabla\cdot u)^2/2\) gives \(+M_P^2 c_2 \dot K\,v a^{-2}|w|^2/2\) after a time integration by parts. For the mediator, \(X_t^{(1)}=0\), its linear electric and curl amplitudes are \(\dot X_A\) and \(\partial_z X_A\), and its projected divergence has zero first variation in this sector. The acceleration coupling gives \(+\beta M_P\sqrt{\alpha}\,v a^{-2}X_A\dot w_A\). Every term in this part of the quadratic form is independent of \(B\) at fixed \(w\).

The Einstein kinetic term contributes \(+M_P^2 v a^2|\partial_z B|^2/(4b^2)\) in \(dt\,d^3x\). In fact \(K_{zA}^{(1)}=-a^2\partial_z B^A/2\), its trace is zero, and the trace and diagonal terms are independent of \(B\) in the chart. The intrinsic spatial metric is fixed there. The shift constraint is homogeneous and sets \(B^A=0\) at \(k_z\ne0\). Gauge invariance then yields the eliminated \(h_{zA}\) equation from the shift equation, or one can obtain the same reduced form by using the shift–metric gauge invariant before fixing \(h_{zA}\).

## Reduced wave operator and symplectic form

Introduce conformal time \(\eta=-1/(\varepsilon s)<0\), with \(d\eta=dt/b\). For either polarization write \(A=M_P\sqrt{\alpha V_\perp}\,w\), \(Y=\sqrt{V_\perp}\,X\), \(q=(A,Y)^{\mathsf T}\), and use a prime for \(\partial_\eta\). Since \(va^{-2}=b\) and \(b^2\dot K=-1/\eta^2\), the single-polarization density in \(d\eta\,dz\) is exactly
\[
\mathcal L=\frac12\left(|q'|^2-c^2|\partial_zq|^2
                  -m_A^2 A^2-m_Y^2 Y^2\right)+g_1 Y A',
\qquad
m_A^2=\frac{c_2}{\alpha\eta^2},\quad
m_Y^2=M^2 b^2,\quad g_1=\beta b,\quad b=\frac1{\varepsilon^2\eta^2}.
\]
Here \(A\) and \(Y\) are coordinate covector amplitudes with constant normalization factors. The canonical momenta are \(p_A=A'+g_1Y\), \(p_Y=Y'\), so the instantaneous Hamiltonian density is
\[
\tfrac12\left[(p_A-g_1Y)^2+p_Y^2+c^2|\partial_zq|^2+
                         m_A^2 A^2+m_Y^2Y^2\right].
\]

Define
\[
J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
H=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
D_\eta=\partial_\eta+\tfrac12g_1 J,\qquad
U=\operatorname{diag}(m_A^2,m_Y^2)+\tfrac12g_1'H+\tfrac14 g_1^2 I.
\]
The density is \((|D_\eta q|^2-c^2|\partial_zq|^2-q^{\mathsf T}Uq)/2+\partial_\eta(g_1AY/2)\). The Hessian operator is
\[
P=-\big(D_\eta^2-c^2\partial_z^2+U\big).
\]
Its equations have \(+g_1Y'+g_1'Y\) in the \(A\) equation and \(-g_1 A'\) in the \(Y\) equation. The canonical symplectic form on two real solutions is
\[
\sigma(q,r)=\int_{S^1}\!\left(q^{\mathsf T}D_\eta r-(D_\eta q)^{\mathsf T}r\right)dz .
\]
Indeed \(p_q-D_\eta q=(g_1/2)Hq\) is a symmetric shift of the momentum. For complex solutions the Hermitian Wronskian replaces the first transpose of each pairing by the conjugate transpose. It is conserved because \(U\) is symmetric, \(D_\eta\) is metric-compatible, and spatial integration has periodic boundary conditions.

For \(\Delta=G_{\mathrm{ret}}(P)-G_{\mathrm{adv}}(P)\), the equal-time value is zero and its first-time derivative is \(-I\delta(z-z')\), with a periodic delta in the coordinate measure. This follows by integrating the Hessian across the source time. All lower-order terms vanish in the jump, and the coefficient of \(\partial_\eta^2\) is \(-I\). A positive-frequency matrix \(F_k\) normalized with \(F_k^\dagger D_\eta F_k-(D_\eta F_k)^\dagger F_k=-iI\) and vanishing bilinear Wronskian has covariance \(F_k(\eta)F_k(\eta')^\dagger\). Choose the same mode basis at \(k\) and \(-k\), since the coefficients depend on \(k^2\). Its antisymmetric part is \(i\Delta_k\) with this sign. These identities include \(k_z=0\).

## Hadamard state and the mixed coefficient

On \((\eta,z)\) use the acoustic metric \(-d\eta^2+c^{-2}dz^2\). Its causal speed is \(c=1/2\), inside the projected spacetime metric cone of speed one. The real rank-two bundle has positive fiber metric \(c I\), which combines with the acoustic volume \(c^{-1}d\eta\,dz\) to give the canonical pairing \(d\eta\,dz\). Its connection has time part \(D_\eta\) and spatial part \(\partial_z\). The real, formally self-adjoint operator \(P\) is normally hyperbolic on this globally hyperbolic cylinder. Corollary 5 of Fewster and Strohmaier gives a quasifree Hadamard state for the real field, with no time-translation hypothesis. Their operator and metric conventions use \((+,-)\) and their causal difference is advanced minus retarded. Apply the result to \((-g_{\rm ac},-P)\) with the same time orientation. The Green operators change sign, so their causal difference becomes exactly \(\Delta\). The product over the two transverse polarizations supplies the state on the full reduced vector block. [Fewster and Strohmaier, Theorem 4 and Corollary 5](https://arxiv.org/html/2510.11492v1)

One may also select a state on any relatively compact interior slab by extending the coefficients smoothly to a stationary past with \(g_1=0\), \(U=\mu^2 I\), \(\mu>0\). Start each Fourier mode in \(F_k=(2\omega_k)^{-1/2}I\), \(D_\eta F_k=-i\omega_k F_k\) at one common past time, where \(\omega_k=\sqrt{c^2k^2+\mu^2}\). The two Wronskian conditions follow there and are conserved by the exact matrix wave equation. Positive covariance is transported by the linear evolution, and propagation of the Hadamard condition gives a state for the original coefficients on the slab. The strictly positive past \(\mu\) makes this prescription regular at \(k=0\). Its interpolation and past mass are choices of state. [Bundle wave operators and Hadamard transport](https://arxiv.org/abs/0806.1036)

The leading local Hadamard logarithm in the fixed pair \((A,Y)\) has coefficient \(-\mathcal P(\eta,\eta')/(4\pi c)\) in the canonical coordinate pairing, with the positive-frequency boundary value and
\[
\mathcal P(\eta,\eta')=
\exp\!\left[-\tfrac12J\int_{\eta'}^\eta g_1(\lambda)\,d\lambda\right].
\]
The local transport equation gives connection parallel transport times the flat acoustic Van Vleck factor one. The constant follows from the local scalar positive-frequency integral with amplitude \(1/(2c|k|)\) in \(dk/(2\pi)\). For \(\beta\ne0\) the integral has a fixed nonzero sign on sufficiently short nonzero time intervals. The off-diagonal sine is then nonzero on nearby distinct acoustic null pairs. Consequently the mixed covariance of the two fixed field components carries this singularity in every Hadamard state. [Hadamard transport equations, Bär, Ginoux and Pfäffle, §2.3](https://arxiv.org/abs/0806.1036)

A time-dependent orthogonal rotation \(R'=-g_1JR/2\) removes the connection in \(q=R\widetilde q\) and leaves the potential \(R^{\mathsf T}UR\). It still couples the rotated components. To see why the entire family cannot be diagonalized by a constant choice of parallel frame, write \(U=d_0 I+d_3 Z+u_1 H\), where \(Z=\operatorname{diag}(1,-1)\), \(d_3=(m_A^2-m_Y^2)/2\), and \(u_1=g_1'/2\). Then
\[
[U,U'+[g_1J/2,U]]
 =2\big[d_3 u_1'-u_1 d_3'-g_1(d_3^2+u_1^2)\big]J .
\]
The right side is analytic for \(\eta<0\) and has a nonvanishing order \(\eta^{-10}\) leading term as \(\eta\to0^-\) when \(M>0\) and \(\beta\ne0\). Its other terms are \(O(|\eta|^{-8})\) there. Thus it cannot vanish throughout any open interval. A parallel frame in which the potential were diagonal throughout an interval would make this commutator zero throughout. For the replay's \(\varepsilon=M=1\), \(\beta=1/2\), at \(\eta=-1\) the commutator is \(7J/16\).

The state and causal support refer to the axially averaged linear vector algebra on the exact periodic solution. In the original spacetime these observables are smeared over the full transverse torus. Their cylinder sound cone controls the reduced commutator. The construction fixes the speed degeneracy \(c_1/\alpha=c_X^2=1/4\).

## Replay

The standard-library replay checks the rational background and conformal scalings, shift cancellation in the normalized covector chart, positive shift coefficient, expansion potential, bundle connection, Hamiltonian matrix, conserved symplectic form, jump normalization and the obstruction to diagonalizing the rotated potential. Existence and the local singularity follow from the analytic argument.

~~~text
python3 ch39-curved-axial-vector.py
~~~
