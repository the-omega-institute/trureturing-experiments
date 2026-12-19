# Relative reflection phases and weak norm loss in two-channel transport

The first postcritical standing-wave radiation quartic has two simple real characteristic directions with opposite boundary flux. Their formal time-dependent logarithmic exponents differ from their frozen exponents by a connection term. An exactly solvable two-channel transport model shows how the relative part of that term affects reflected waves. [Moving characteristic directions](https://github.com/the-omega-institute/trureturing-experiments/issues/2444) · [Single-channel transport comparison](https://github.com/the-omega-institute/trureturing-experiments/issues/2451) · [Formal radiation logarithmic shifts](https://github.com/the-omega-institute/trureturing-experiments/issues/2453) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2456)

Keep a fixed prescribed pair of frozen reflection phases at the two ends of the transport interval. The coordinate cutoffs converge in strong resolvent sense for every fixed time. When the logarithmic shifts of the two channels are constant in time, their equality gives a unique strong unitary limit of the dynamical propagators. A nonzero difference gives a circle of distinct unitary subsequential limits. With a varying difference, an explicit compact incoming packet instead converges weakly to zero after reflection, while retaining its full norm at each cutoff. These results concern a first-order transport model with opposite velocities and coordinate cutoffs. The full radiation quartic is a different differential expression with additional branches.

## Reflected self-adjoint transport

Take the Hilbert space
\[
 {\cal H}=L^2((0,1),dx;\mathbb C^2)
\]
with components indexed by \(+\) and \(-\). Let \(v_+>0\), \(v_-<0\) be fixed velocities. Write \(D=-i\partial_x\) and \(A_j=\sqrt{|v_j|}\,u_j\) for the flux-normalized amplitudes of a vector \(u\). For prescribed phases \(\theta_0,\theta_1\in\mathbb R/(2\pi\mathbb Z)\), define the self-adjoint reflected derivative \(B(\theta_0,\theta_1)\) by the expression \(\operatorname{diag}(v_+,v_-)D\) and the domain of two-component \(H^1\) functions satisfying
\[
 A_+(0)=e^{i\theta_0} A_-(0),\qquad
 A_-(1)=e^{i\theta_1} A_+(1).
\]
The reflections conserve flux, since the squared amplitudes \(A_j\) are the absolute values of the corresponding derivative probability currents at the boundary.

The derivative and its boundary conditions can be unfolded to a scalar derivative on the travel-time interval of length
\[
 \ell_0=v_+^{-1}+|v_-|^{-1}.
\]
For \(s\in(0,v_+^{-1})\), take \(g(s)=A_+(v_+s)\). For \(s\in(v_+^{-1},\ell_0)\), take
\[
 g(s)=e^{-i\theta_1} A_-\big(1-|v_-|(s-v_+^{-1})\big).
\]
This map is unitary, because \(dx=|v_j|ds\) in each channel. The join is continuous at \(s=v_+^{-1}\) exactly when the reflection at \(x=1\) holds. The remaining boundary condition is
\[
 g(\ell_0)=e^{-i(\theta_0+\theta_1)}g(0).
\]
The generator is the twisted scalar derivative \(D_s=-i\partial_s\). It is self-adjoint, for example by multiplication by a linear phase that takes the periodic derivative domain to the twisted domain. The unfolding proves self-adjointness of \(B(\theta_0,\theta_1)\) with precisely the stated domain.

Let the real smooth functions \(y_\pm(t)\) specify the moving phases, and define the diagonal unitary multiplication
\[
 U_t(x)=\operatorname{diag}\left(e^{iy_+(t)/(2x)},e^{iy_-(t)/(2x)}\right).
\]
It depends strongly continuously on \(t\), by dominated convergence. The frozen operators
\[
 H(t)=U_t B(\theta_0,\theta_1) U_t^*
\]
are self-adjoint. On smooth compactly supported interior tests their common differential expression is
\[
 (H(t)u)_j=v_j D u_j+\frac{v_j y_j(t)}{2x^2}u_j,\qquad j\in\{+,-\}.
\]
Indeed differentiating \(e^{-iy_j(t)/(2x)}\) gives the added term \(y_j(t)/(2x^2)\) under \(D\). The large phase gradient near \(x=0\) moves with time.

For \(0<\epsilon<1\), restrict each channel to \((\epsilon,1)\). Define \(B_\epsilon(\theta_0,\theta_1)\) with the corresponding reflections at \(\epsilon\) and \(1\), using the same prescribed angles. Define the frozen cutoff \(H_\epsilon(t)\) by conjugating \(B_\epsilon\) by the retained \(U_t\). Regard all cutoffs as operators on \({\cal H}\), extending their Hamiltonians by zero on the omitted \((0,\epsilon)\) subspace and their propagators by the identity there.

Let \(J_\epsilon\) be the common affine isometry, applied separately to the two components,
\[
 (J_\epsilon f)(x)=(1-\epsilon)^{-1/2}
             f\big((x-\epsilon)/(1-\epsilon)\big)\quad(\epsilon<x<1),
 \qquad
 (J_\epsilon f)(x)=0\quad(0<x<\epsilon).
\]
Its range projection \(Q_\epsilon=J_\epsilon J_\epsilon^*\) is multiplication by the retained interval indicator. Both \(J_\epsilon\) and \(J_\epsilon^*\) converge strongly to the identity. For \(J_\epsilon\), first test continuous functions and then use density. For its adjoint use \(J_\epsilon^*J_\epsilon=1\) and \(\|J_\epsilon^*f-f\|\le\|f-J_\epsilon f\|\). The affine map preserves both reflection angles and conjugates the retained derivative to \((1-\epsilon)^{-1}B(\theta_0,\theta_1)\).

For nonreal \(z\) the self-adjoint zero-padded resolvent is therefore
\[
 (H_\epsilon(t)-z)^{-1}
 =
 U_tJ_\epsilon\big((1-\epsilon)^{-1}B(\theta_0,\theta_1)-z\big)^{-1}
 J_\epsilon^* U_t^*
 +(-z)^{-1}(1-Q_\epsilon).
\]
The derivative resolvents converge strongly by the spectral theorem and have uniform norm bound \(1/|\operatorname{Im}z|\). The omitted projection tends strongly to zero. It follows that \(H_\epsilon(t)\) converges in strong resolvent sense to \(H(t)\) along the full cutoff sequence for every time \(t\). This convergence holds on each fixed test vector uniformly for \(t\) in compact time intervals, because the strongly continuous families \(U_t f\) and \(U_t^* f\) have compact images there and all factors have uniform operator bounds.

## The exact moving-frame connection

Use the equation \(i\partial_t u=H_\epsilon(t)u\) on the retained channels. Set \(u=U_t b\). Since \(iU_t^*\partial_t U_t\) has components \(-\dot y_j(t)/(2x)\), one obtains
\[
 i\partial_t b_j=v_jDb_j+\frac{\dot y_j(t)}{2x}b_j.
\]
The \(b\) boundary conditions are precisely the prescribed frozen reflection conditions. Define
\[
 \gamma_j(t)=\frac{\dot y_j(t)}{2v_j},\qquad
 G_t(x)=\operatorname{diag}\big(x^{-i\gamma_+(t)},x^{-i\gamma_-(t)}\big).
\]
Direct differentiation gives \(G_{t,j}D G_{t,j}^*=D+\gamma_j(t)/x\) and
\(iG_{t,j}^*\partial_tG_{t,j}=\dot\gamma_j(t)\log x\). Putting \(b=G_t w\) removes the \(1/x\) connection term:
\[
 i\partial_t w_j=v_jD w_j-\dot\gamma_j(t)\log x\,w_j .
\]
At a time \(\tau\), the reflection at the retained inner endpoint becomes
\[
 \sqrt{v_+}\,w_+(\epsilon)
   =e^{i\Theta_\epsilon(\tau)}\sqrt{|v_-|}\,w_-(\epsilon),\qquad
 \Theta_\epsilon(\tau)=\theta_0+
             \big(\gamma_+(\tau)-\gamma_-(\tau)\big)\log\epsilon .
\]
This follows by taking the ratio of the two \(G_\tau\) multipliers at \(\epsilon\). The reflection at \(x=1\) stays at \(\theta_1\), since \(G_\tau(1)=1\).

For every fixed positive cutoff, the transformed equation has an exact unitary evolution by characteristics. In flux-normalized components the amplitude on each directed characteristic \(x_j(r)\) acquires the phase
\[
 \exp\!\left(i\int_{r_0}^{r_1}\dot\gamma_j(r)\log x_j(r)\,dr\right)
\]
between reflections. The velocity is \(v_j\). At each encounter with \(\epsilon\) multiply the incoming normalized amplitude by \(e^{i\Theta_\epsilon(r)}\), and at \(1\) by \(e^{i\theta_1}\). Reverse paths use the inverse phases. Over a bounded time interval each characteristic has finitely many reflections for fixed \(\epsilon<1\). The norm is preserved by this construction, as the unfolded travel-time coordinate is translated and every multiplier has modulus one. Reversing the paths gives a unitary inverse.

One can also justify this evolution on the full frozen domains for each positive cutoff. The multipliers \(U_t,G_t\) and their spatial derivatives and required time derivatives are bounded on the retained interval for each fixed \(\epsilon\) and compact time interval. The remaining moving reflection condition is straightened by multiplying the plus channel by
\(\exp(i(\gamma_+(t)-\gamma_-(t))\log\epsilon\,\chi_\epsilon(x))\), where \(\chi_\epsilon\) is smooth and real with \(\chi_\epsilon(\epsilon)=1,\chi_\epsilon(1)=0\). In these fixed-domain coordinates all additional multiplication potentials are bounded and smooth in time for fixed \(\epsilon\). The fixed reflected derivative with this time-dependent bounded perturbation has its usual domain-preserving strong propagator, and the characteristic formula supplies that same evolution by uniqueness. Alternatively the formula gives domain preservation and the strong equation directly for smooth compatible data, and then for the reflected \(H^1\) domain by density. Thus the phases above describe true finite-cutoff dynamics.

## Constant logarithmic shifts

Suppose that each \(\gamma_j\) is constant in time, or equivalently that \(y_j(t)\) is affine in time. Then \(G_t=G\) is time independent and the remaining logarithmic potential vanishes. Write \(\Gamma=\gamma_+-\gamma_-\). The exact zero-padded propagator on \({\cal H}\) is
\[
 V_\epsilon(t,s)=
 U_tG J_\epsilon
 \exp\!\left(-i(t-s)(1-\epsilon)^{-1}
          B(\theta_0+\Gamma\log\epsilon,\theta_1)\right)
 J_\epsilon^*G^*U_s^*
 +(1-Q_\epsilon).
\]
The finite \(\epsilon\) admissible boundary phases have changed by the connection even though the original frozen extension phases are prescribed constants.

Let \(\epsilon_k\downarrow0\) be a sequence with \(\theta_0+\Gamma\log\epsilon_k\to\vartheta\) modulo \(2\pi\). The unfolding of \(B\) uses the fixed far-end phase \(\theta_1\), so the unfolding map on the full interval is independent of the near-end angle. It takes the central unitary in the displayed formula to the corresponding twisted scalar translation on the interval of fixed length \(\ell_0\), with twist \(-(\theta_0+\Gamma\log\epsilon_k+\theta_1)\) and translation time \((t-s)/(1-\epsilon_k)\).

For a twist angle \(\beta\) at length \(\ell_0\), the derivative is conjugate to the periodic derivative plus \(\beta/\ell_0\) by multiplication by \(\exp(i\beta s/\ell_0)\). Convergent real representatives of the twist phases make these multiplication maps converge in operator norm. The periodic translation group is strongly continuous, uniformly on compact time intervals for each vector. The derivative groups therefore converge strongly, uniformly on compact two-time squares. Reinserting the affine maps gives the same uniform convergence, since their norms are bounded, their strong limits are the identity, and all moving input vectors range over compact images of strongly continuous maps. The omitted projection converges strongly to zero. Hence for every \(f\in{\cal H}\) and compact time interval \(I\),
\[
 \sup_{t,s\in I}\|V_{\epsilon_k}(t,s)f-V_\vartheta(t,s)f\|
 \longrightarrow0,\qquad
 V_\vartheta(t,s)=U_tG e^{-i(t-s)B(\vartheta,\theta_1)}G^*U_s^*.
\]
Each \(V_\vartheta\) is a strongly continuous unitary propagator and satisfies the exact composition law. It solves the weak equation for \(H(t)\) on smooth compactly supported interior tests. Indeed a fixed such test and its differential image are supported on the retained interval for sufficiently small cutoff, with the differential image smooth in time. Passing to the limit in the finite weak integral equation proves the limiting weak equation, for all input vectors.

If \(\Gamma=0\), the near-end angle in the central derivative equals \(\theta_0\) at every cutoff. The displayed convergence gives a unique unitary limit along the full sequence. Both \(\gamma_j\) can be nonzero in this case. For example with \(v_\pm=\pm1\), \(y_+(t)=2t\) and \(y_-(t)=-2t\), both shifts equal one and their difference is zero. If \(\Gamma\ne0\), every \(\vartheta\) occurs by choosing an appropriate sequence of logarithms tending to minus infinity. Every cutoff sequence has a subsequence with convergent angles by compactness of the circle. Thus the set of unitary propagators displayed above is precisely the cluster set in strong convergence on individual vectors uniformly on compact time squares. Different values of \(\vartheta\) yield distinct propagators: for a sufficiently short positive time a packet reflecting once at the inner endpoint acquires the angle-dependent factor while a packet away from the endpoints acquires no such factor. The choice \(v_\pm=\pm1,\ y_+(t)=2t,\ y_-(t)=-4t\), for instance, gives \(\gamma_+=1,\gamma_-=2\) and the full circle of phases.

The limiting weak states need not belong to their prescribed frozen domains. A smooth eigenfunction of the central reflected derivative in the constant-shift case has nonzero boundary values. If \(\gamma_j\ne0\) its \(j\)-th component after multiplication by \(G\) has derivative containing \(-i\gamma_j x^{-1-i\gamma_j}\) times the nonzero boundary amplitude. This derivative is outside \(L^2(0,1)\). After undoing \(U_t\), the state is therefore outside the frozen \(H^1\) domain in this channel. The weak unitary statement concerns the common interior expression.

## Time-varying relative phase and complete weak loss for a packet

Now take the explicit smooth example
\[
 v_+=1,\quad v_-=-1,\quad
 y_+(t)=2t+t^2,\quad y_-(t)=-2t,\qquad 0\le t\le T<1/2 .
\]
Then
\[
 \gamma_+(t)=1+t,\quad\gamma_-(t)=1,\quad
 \Gamma(t)=t .
\]
The \(w\) equations from the exact transformation are
\[
 i\partial_t w_+=-i\partial_x w_+-\log(x)\,w_+,\qquad
 i\partial_t w_-= i\partial_x w_- ,
\]
and the boundary conditions are
\[
 w_+(\epsilon)=e^{i\theta_0+i t\log\epsilon}w_-(\epsilon),\qquad
 w_-(1)=e^{i\theta_1}w_+(1).
\]
Choose \(0<a<b<T\) and a nonzero smooth packet \(f\in C_c^\infty((a,b))\). Use central initial data \(w(0)=(0,f)\), which correspond at time zero to the physical vector
\[
 u_0(x)=(0,x^{-i}f(x)).
\]
This initial vector is independent of the cutoff and lies entirely on the retained interval for \(\epsilon<a\). It also belongs to each such frozen initial domain since it vanishes near both boundaries.

Each point \(r\) in the initial packet travels inward on the minus channel at speed one, encounters the reflecting boundary \(x=\epsilon\) once at \(\tau=r-\epsilon\), and travels outward on the plus channel. At final time \(T\) its position is \(x_{\rm out}=T-r+2\epsilon\). For all sufficiently small \(\epsilon\) these paths stay below \(x=1\), by the choice \(T<1/2\). There are no further reflections. The incoming channel has zero logarithmic potential. The outgoing channel accumulates its single logarithmic phase integral. The exact central final amplitude, which occupies only the plus channel, is
\[
 w_+(T,T-r+2\epsilon)
  =\exp\!\left(
       i\theta_0+i(r-\epsilon)\log\epsilon+iJ_\epsilon(r)
       \right) f(r),
 \qquad
 J_\epsilon(r)=\int_\epsilon^{T-r+2\epsilon}\log z\,dz .
\]
This is the characteristic formula above with the reflection phase evaluated at the hit time, rather than the final time. The integral converges uniformly on \(r\in[a,b]\) to
\[
 J_0(r)=(T-r)\log(T-r)-(T-r).
\]
The physical final packet is obtained by multiplying the plus channel by \(U_{T,+}(x)G_{T,+}(x)\). Both this multiplier and the convergent integral have uniformly convergent values along the final coordinates \(x=T-r+2\epsilon\), because these coordinates lie in a fixed compact interior subinterval for small \(\epsilon\).

For any test vector \(\phi\in{\cal H}\), evaluate its scalar product against the final packet and use the change of variable \(x=T-r+2\epsilon\). The pulled-back test \(\phi_+(T-r+2\epsilon)\) converges in \(L^2([a,b],dr)\) by continuity of translations on \(L^2\), using zero extension outside the original interval. All nonoscillatory multipliers converge uniformly there, including \(\exp(-i\epsilon\log\epsilon)\). Thus the scalar product has the form
\[
 \int_a^b F_\epsilon(r)e^{ir\log\epsilon}\,dr,
 \qquad \|F_\epsilon-F_0\|_{L^1(a,b)}\longrightarrow0 .
\]
The \(L^1\) convergence follows from the \(L^2\) test convergence, the fixed \(L^2\) packet, and bounded uniformly convergent phase multipliers. The Riemann-Lebesgue lemma applied to \(F_0\) shows that the integral tends to zero. This holds along the full cutoff sequence. At every positive cutoff the original evolution is unitary, so
\[
 V_\epsilon(T,0)u_0\rightharpoonup0,\qquad
 \|V_\epsilon(T,0)u_0\|=\|u_0\|=\|f\|>0 .
\]
The packet has its entire norm as weak norm deficit. There is no strongly convergent subsequence for this fixed input and pair of times, and no unitary weak-operator subsequential limit at those times. The same prescribed frozen operators nevertheless have the full strong-resolvent limit established above. This exhibits complete weak norm loss caused by the variation of the relative reflection phase.

In general for a single reflection at the inner endpoint with constant velocities, the time-dependent factor is \(\exp(i\Gamma(\tau_\epsilon(r))\log\epsilon)\) up to the fixed original angle. On a compact initial packet, \(\tau_\epsilon(r)\) converges uniformly with an \(O(\epsilon)\) error to an affine function of its position, and the accumulated logarithmic potentials converge by integrability of \(|\log x|\) along the two straight segments. For smooth \(\Gamma\), replacing the hit time by its limit changes the oscillatory phase by \(O(\epsilon|\log\epsilon|)\). If the magnitude of \(\dot\Gamma\) is bounded below on the limiting hit-time range, the same weak loss proof uses the change of integration variable from position to \(\Gamma\) of the hit time. Its Jacobian is bounded away from zero, and Riemann-Lebesgue applies to the resulting \(L^1\) amplitude. The explicit packet calculation requires only the affine choice \(\Gamma(t)=t\).

## Relation to the quartic characteristic powers

The change \(x=q^{-2}\) is unitary from each channel of \(L^2((0,1),dx)\) to \(L^2((1,\infty),dq)\) with amplitude \(\sqrt2 q^{-3/2}\):
\[
 (Tf)_j(q)=\sqrt2\,q^{-3/2} f_j(q^{-2}).
\]
Writing \(D_q=-i\partial_q\), differentiation gives
\[
 T D T^*=i\left(\frac{q^3}{2}\partial_q+\frac{3q^2}{4}\right)
           =\operatorname{Op}^{\rm W}(-q^3\xi/2).
\]
The corresponding polynomial Weyl expression in channel \(j\) has principal homogeneous quartic
\[
 P_{4,j}(t;q,\xi)=\frac{v_j}{2}
          \big(y_j(t)q^4-q^3\xi\big).
\]
At \(q=1\) its finite real characteristic slope is \(\xi=y_j(t)\), with derivative \(p'_{4,j}(y_j)=-v_j/2\). These derivatives have opposite signs. The frozen normalized boundary waves have amplitude \(q^{-3/2}\) and phase \(\exp(iy_j(t)q^2/2)\). The multiplier \(G_t\) contributes the factor \(q^{2i\gamma_j(t)}\), corresponding to a logarithmic exponent shift
\[
 2\gamma_j(t)=\frac{\dot y_j(t)}{v_j}
             =-\frac{\dot y_j(t)}{2p'_{4,j}(y_j)} .
\]
This is precisely the formal shift formula of the fourth-order radiation characteristic calculation, realized exactly here for a first-order transport symbol.

A cutoff \(q\le{\cal L}\) corresponds to \(\epsilon={\cal L}^{-2}\). The inner reflection phase in the central equation changes by \(-2(\gamma_+-\gamma_-)\log{\cal L}\). A common logarithmic shift cancels from that reflected phase. A constant nonzero relative shift causes the unitary phase winding, and the varying relative shift example shows the possible failure of norm preservation in a weak dynamical limit.

The two-channel model has exact local first-order propagation and scalar phase multiplication at its boundaries. The radiation quartic has a fourth-order operator in the oscillator configuration and its own hard occupation cutoff. Applying the present mechanisms to that problem would require controlling its other solution branches and its cutoff boundary transport. The current result establishes the distinct dynamical behaviors in the reflected comparison model.
