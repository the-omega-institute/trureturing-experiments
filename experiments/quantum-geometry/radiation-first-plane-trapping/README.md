# Elliptic mixed periodic rays and noncompact radiation propagation

The actual two-standing homogeneous quartic has a hyperbolic periodic ray in its invariant first-oscillator plane. A separate mixed periodic ray at \(X=0.02746\) is elliptic with a quantitative nonresonance margin. It persists for the nearby full scaled Hamiltonian, including cubic and lower ordering terms. We construct a finite-order time-dependent Gaussian beam about this mixed orbit. Its residual in the physical Schrödinger equation tends to zero, while its normalized initial vector tends weakly to zero. On a sufficiently small fixed strict postcritical interval this gives essential norm one for the actual forward contraction.

## The projective return map

Use the physical amplitude pairs \(U=(A_1,W_1)\), \(V=(A_2,W_2)\) with their common positive Poisson scale. Homogeneous quartic coefficients are exactly those of the coupled trace recurrence. Write the quartic, omitting its common positive factor, as
\[
 F(U,V)=f_1(U)+M(U,V)+f_2(V),
\]
where \(M\) has degree two in each pair. Write \(U=r e(\theta)\), \(e=(\cos\theta,\sin\theta)\), \(r>0\), and \(V=r z\). Define \(f=f_1(e)\), \(G=f+M(e,z)+f_2(z)\), \(D=-4f-2M(e,z)\). On \(G<0,D>0\) the first angle increases and its reduced equation is
\[
 \frac{dz}{d\theta}=\frac{\mathsf J\nabla_z G-G_\theta z}{D},
 \qquad \mathsf J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}. \tag{1}
\]
Indeed the angular derivative in Hamilton time is \(r^2 D\) times the common positive scale and \(\dot r/r=r^2G_\theta\) times that scale. Computing \(\dot V/r-z\dot r/r\) gives (1).

At \(z=0\), (1) gives the invariant first-plane orbit. Its transverse derivative in Hamilton time is \(2r^2\mathsf J M_2(e)\), where \(M(e,z)=z^TM_2(e)z\), and its first-angle speed is \(-4r^2 f\). The exact transverse linearization of (1) at \(z=0\) includes the radial division term \(-f_\theta z/D\). This extra scalar integrates to zero over \([0,\pi]\), since \(f\) is nonzero and \(\pi\)-periodic. Thus its half-turn monodromy equals that of
\[
 \frac{dZ}{d\theta}=-\frac{\mathsf J M_2(e)}{2f}Z. \tag{2}
\]
The validated half-turn trace is strictly between \(-27.82\) and \(-27.79\) at the actual \(X=0.02746\). The determinant is one. Hence this invariant ray is hyperbolic even though its pure first-plane Hamiltonian is negative elliptic.

There is a different orbit with \(z(\pi)=-z(0)\). The principal quartic is invariant under global antipodal reflection, so this anti-periodic solution gives a full closed negative-energy orbit. The half-return map followed by antipodal identification is \(P(z_0)=-z(\pi;z_0)\). The validated initial box is centered at
\[
 z_*=(0.62377897703618979,-0.20142110957685871)
\]
with infinity radius \(10^{-9}\). The interval certificate proves a unique root of \(P(z)-z\) in this box, with \(G<0,D>0\) throughout the half orbit. The trace of \(DP\) lies in \((-1.4,-1.38)\).

For clarity, \(\det DP=1\) at its fixed point by the ordinary Hamilton Poincaré area law. At fixed negative energy, for instance \(-1\), the section coordinates are \(V=r z\), \(r=(-G)^{-1/4}\). Their transverse area Jacobian is
\[
 \det\partial_z(rz)=r^2\left(1-\frac{z\cdot G_z}{4G}\right)
 =r^2\frac{-D}{4G}>0 .
\]
This holds because \(4G-z\cdot G_z=4f+2M=-D\). The return map preserves this nondegenerate area form, including the antipodal identification, which is canonical. Thus the derivative at the fixed point has determinant one and trace in \((-1.4,-1.38)\), with distinct eigenvalues \(e^{\pm i\alpha}\) away from \(1,-1\). The full-return monodromy has eigenvalues \(e^{\pm 2i\alpha}\). For every integer \(1\le j\le6\), the interval \((-1.4,-1.38)\) excludes \(2\cos(\pi k/j)\) for all integers \(k\). This can be checked directly from the finitely many values. The closest negative fourth-order value is \(-\sqrt2<-1.4\). Consequently \(e^{\pm2i\alpha j}\ne1\) for these orders. The finite nonresonance margin also persists under smooth small perturbations of the orbit.

[Exact coupled quartic coefficient recurrence](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Critical projective Hessian and transition](https://github.com/the-omega-institute/trureturing-experiments/issues/2506)

## Exact interval validation

The certificate uses two rational angle charts. On the first quadrant set \(\theta=2\arctan t\), \(0\le t\le1\), so \(e=((1-t^2)/(1+t^2),2t/(1+t^2))\) and \(\theta'=2/(1+t^2)\). On the second rotate this vector by \(\pi/2\) and use the same parameter. The resulting vector fields in (1) and their variational equations \(\dot A=F_z(t,z)A\) are rational functions with exact rational coefficients. Integrate them from \(t=0\) to 1 in each chart, carrying the variational matrix with its initial identity through both.

The interval arithmetic is exact integer arithmetic on outward-rounded dyadic intervals, of denominator \(2^{384}\). A step begins with an enclosing box of both the central initial-value solution and its variations in the specified initial box. A Picard tube is accepted only when the rational vector field is defined there, \(G<0,D>0\) hold on the tube, and the interval image of the integral enclosure lies strictly inside the state tube. The independent time coordinate has its exact interval. Continuation then keeps all exact solutions with those initial states in the tube for the step length.

Formal Taylor coefficients are recursively generated by the rational differential equation. Addition and multiplication use finite coefficient convolution, and reciprocals use the inverse-series recurrence. The \((n+1)\)-st coefficient evaluated on the entire accepted tube bounds the Taylor remainder of degree \(n\) by the usual integral or mean-value remainder. Each step evaluates the degree-\(n\) polynomial at the central dyadic midpoint and propagates the uncertainty of that midpoint separately. This prevents overestimation from wrapping interval expressions repeatedly around the closed orbit.

For precision, let \(L\) be an interval row-sum bound for the base Jacobian \(F_z\) on the tube, and \(H\) a row sum of absolute derivatives of \(F_z\) in the two state variables. For two base solutions their infinity-distance is at most \(e_z e^{Lh_{\rm step}}\) from their initial distance \(e_z\). For the tangent matrices their entrywise distance is bounded by
\[
 e_A e^{Lh_{\rm step}}+
 h_{\rm step}e^{2Lh_{\rm step}}\,K e_z,\qquad
 K=H\max_{\rm tube,\,ij}|A_{ij}|.
\]
This follows from the difference of their tangent equations, the mean value estimate for the Jacobian, and Gronwall. The algorithm requires \(Lh_{\rm step}\le1/5\) and bounds each exponential \(e^{Lh_{\rm step}}\) by the exact rational \(1/(1-Lh_{\rm step})\). It propagates central rounding/truncation errors and the initial-box variation separately with these bounds. Exact adaptive bisection shortens a step when the tube or the central Taylor error estimate is insufficient.

At the final angle define \(F_{\rm anti}(z)=z(\pi;z)+z\). An exact rational approximate inverse \(C\) of \(DF_{\rm anti}\) at the center is computed from the central derivative midpoint. The interval verification checks
\[
 \|1-C\,DF_{\rm anti}\|_\infty<1/20,\qquad
 \|C F_{\rm anti}(z_*)\|_\infty<10^{-10}
\]
on the initial box, with the second bound only at its center. Therefore \(z\mapsto z-CF_{\rm anti}(z)\) maps the box into itself and is a contraction. Banach's theorem gives the unique anti-periodic root in the box. The trace conclusion for \(-D_z z(\pi;z_0)\) uses its full-box derivative interval, rather than the central derivative alone. For the pure first-plane trace the same interval integration starts at \(z=0\) with no initial variation.

## Mixed Gaussian beams for the full time-dependent Hamiltonian

We now turn this verified elliptic orbit into weak-null high-occupation states for the actual quantum contraction. The construction uses only a finite jet of the smooth elliptic periodic orbit, because the error needed is of finite order.

Let \(h=R^{-2}\), with \(R\to\infty\). The unitary physical dilation \(q_{\rm phys}=R q\) makes the physical momentum \(R(hD_q)\). The full physical generator in these scaled coordinates equals \(h^{-2} P_h(t)^w\), with
\[
 P_h=p_4(t,z)+\sqrt h\,p_3(t,z)+h p_2(t,z)
                       +h^{3/2}p_1(t,z)+h^2p_0(t,z)
\]
in semiclassical Weyl quantization with parameter \(h\). All lower Wick and scalar terms are included. Its real coefficients are smooth in \(t,\varepsilon=\sqrt h\). The previous elliptic periodic ray corresponds to the physical negative-energy orbit at the reading \(X=0.02746\) after the invertible canonical amplitude transformation and the positive time scale. The full-return monodromy has no eigenvalue 1. The implicit function theorem for the return map therefore continues this orbit to a nearby periodic orbit of \(P_\varepsilon\) with smooth dependence on energy, \(t,\varepsilon\). All times below lie in a sufficiently small fixed open strict postcritical neighborhood of that reading, so these statements and the finite nonresonance inequalities hold uniformly.

It is useful to choose the orbit family with constant signed action \(S=\oint \xi\,dq\). At the original homogeneous quartic orbit \(S=2 E T\ne0\), from Euler homogeneity and the integrated derivative of \(q\cdot\xi\) around a period \(T\). The action derivative in a regular energy family is \(dS/dE=T\), obtained by differentiating the closed line integral and using Hamilton's equations. Thus one adjusts the energy smoothly to maintain \(S=S_0\) under the small time and \(\varepsilon\) changes. Use the sequence \(h_N=|S_0|/(2\pi N)\), so the microlocal longitudinal action twist is constant along the entire family, including its fixed Maslov index.

We spell out the microlocal normal-coordinate facts used here. A smooth symplectic tubular chart around a regular periodic Hamiltonian orbit gives coordinates \((\theta,\tau,y,\eta)\) with \(\theta\) of period \(2\pi\), the orbit at \(\tau=y=\eta=0\), leading symbol \(E+\omega\tau+Q_\theta(y,\eta)\), \(\omega=2\pi/T>0\), and no transverse linear term. The transverse linearized symplectic flow has elliptic monodromy. Its real Floquet reduction is obtained by a periodic symplectic matrix \(C(\theta)=\Phi(\theta)C_0 R(-\vartheta\theta/(2\pi))\), where \(\Phi\) is the linearized flow, \(C_0\) brings the monodromy to rotation \(R(\vartheta)\), and \(\vartheta\) is a smooth signed rotation angle. This change of the transverse variables extends symplectically to the tubular chart by the quadratic change of \(\tau\) supplied by the \(\theta\)-dependent matrix. It makes the transverse quadratic \(\beta(y^2+\eta^2)/2\), \(\beta/\omega=\vartheta/(2\pi)\). Remaining principal terms have weighted order at least three when \(\tau\) has weight two and the transverse letters have weight one. The chart and matrices may be chosen smoothly on the parameter neighborhood, since the monodromy remains strictly elliptic with a fixed angle branch.

Microlocal Fourier integral quantization of the chart gives a microlocally unitary operator \(J_h(t,\varepsilon)\) from the twisted cylinder model to a compact phase-space neighborhood of the orbit. The longitudinal twist is the action period divided by \(h\), with the Maslov phase. Its constancy above gives a common twisted model space. One can quantize in finitely many phase charts with smooth parameter-dependent amplitudes and normalize microlocally by the square root of \(J_h^*J_h\). These standard local canonical-coordinate and Fourier integral constructions are also used in semiclassical normal forms near a periodic orbit. [Nonnenmacher and Eswarathasan, local periodic-orbit normal form](https://numdam.org/articles/10.5802/aif.3137/) The elementary Floquet reduction here only uses the transverse quadratic, not an infinite Birkhoff normal form.

The family \(J_h^* P_h^w J_h\) has a full local Weyl expansion, with real symbols and principal symbol the pullback. The time connection \(-i h^2 J_h^*\partial_t J_h\) has an expansion beginning at order \(h\), again real modulo arbitrarily small microlocal errors. One way to see the order and the ordinary symbol type is to differentiate each local phase chart of \(J_h\); the derivative of its oscillatory phase gives \(h^{-1}\) times a smooth amplitude, and the differentiated map has the same canonical relation. Composing with \(J_h^*\) gives pseudodifferential symbols, since the graph and its inverse cancel. Microlocal unitarity makes the connection self-adjoint to all retained orders. The fixed action twist ensures that the differentiated periodic phase charts have the same model space, with no changing longitudinal boundary condition. This gives the effective time-dependent equation on the cylinder including its order-\(h\) connection; using frozen eigenfunctions without this connection would not suffice.

Rescale transverse position to \(y=\sqrt h\,Y\) by its unitary factor and take \(\tau=hD_\theta\) in the twisted cylinder model. The effective operator on functions smooth in \(\theta\) and in any fixed finite transverse Hermite span has the expansion
\[
 E+h L_0+h^{3/2}L_1+h^2L_2+O(h^{5/2}),
 \qquad
 L_0=\omega D_\theta+\beta(N_\perp+1/2)+c(t,\varepsilon,\theta).
 \tag{3}
\]
The remainder is in Hilbert norm on those smooth finite-mode vectors, uniformly in the compact parameter interval. This follows by Taylor expanding the effective real symbols in weighted degrees, with \(\tau\) of weight two and the normal letters of weight one. The leading \(h\) symbol from the quantum correction and the time connection contributes its scalar value \(c\) on the orbit. \(L_1,L_2\) have transverse polynomial degrees at most three and four, respectively, with smooth periodic longitudinal coefficients and finite longitudinal differential order. Weyl ordering preserves those degree bounds. Higher weighted terms have the stated norm loss on smooth longitudinal functions and Schwartz normal functions. Taking the microlocal cutoffs identically one on a smaller orbit tube creates errors of arbitrary order on these cylinder states: their longitudinal scaled momentum is \(O(h)\) on smooth longitudinal factors and their transverse tails are Gaussian. This also permits taking the reconstructed physical states Schwartz.

Remove the scalar \(c(t,\varepsilon,\theta)\) from \(L_0\) except its mean using a smooth periodic unitary phase in \(\theta\). Equivalently keep this phase in the eigenvectors of \(L_0\). Its spectrum on the twisted model is
\[
 \omega(k+\mu)+\beta(n+1/2)+\overline c,\qquad
 k\in\mathbb Z,\quad n\ge0 ,
\]
where the fixed \(\mu\) encodes the twist. Select the normalized smooth leading vector \(\phi_0\) with longitudinal label \(k=0\) and transverse ground \(n=0\), of eigenvalue \(\ell_0\). The finite nonresonance just proved shows that the inverse of \(L_0-\ell_0\) on its orthogonal complement restricted to normal levels \(n\le6\) has uniform bounded denominators \(\omega k+\beta n\). Its action on smooth longitudinal factors preserves smoothness by the Fourier series, and parameter derivatives preserve this property and uniform bounds for each fixed derivative on the small interval. No claim about denominators in arbitrarily high transverse levels is required.

We construct a time-dependent beam to the order needed for a fixed physical interval. Set
\[
 \Psi_h=\phi_0+\sqrt h\,\phi_1+h\phi_2,\qquad
 E_h=E+h\ell_0+h^{3/2}\ell_1+h^2\ell_2 .
\]
Choose \(\phi_1,\phi_2\) orthogonal to \(\phi_0\). Match the effective equation after factoring \(\exp(-i h^{-2}\int E_h(t)\,dt)\) as follows:
\[
 \begin{split}
 (L_0-\ell_0)\phi_1&=-(L_1-\ell_1)\phi_0,\\
 (L_0-\ell_0)\phi_2&=-(L_1-\ell_1)\phi_1
                      -(L_2-\ell_2)\phi_0+i\partial_t\phi_0 .
 \end{split} \tag{4}
\]
The first source has normal levels at most three. Its projection condition sets the real \(\ell_1=\langle\phi_0,L_1\phi_0\rangle\). The second source has levels at most six. Set
\(\ell_2=\langle\phi_0,L_1\phi_1+L_2\phi_0-i\partial_t\phi_0\rangle\) to cancel its component in the leading vector. This is real: \(L_1,L_2\) are self-adjoint to the retained order, the first reduced inverse gives \(\langle\phi_0,L_1\phi_1\rangle\) real, and norm differentiation gives \(\langle\phi_0,-i\partial_t\phi_0\rangle\) real. Solve (4) with the indicated reduced inverse. Both corrections are smooth with bounded time derivatives and occupy the finite normal levels used above. Factoring the scalar phase and expanding gives an effective residual \(O(h^{5/2})\), including the \(i h^2\partial_t\phi_0\) term in (4). The \(i h^2\) derivatives of the higher corrections are of the required remainder order.

Applying the tube quantization and the physical dilation to this beam gives a smooth Schwartz vector \(u_h(t)\), whose norm tends uniformly to one and whose physical combined residual obeys
\[
 \sup_{t\in I}\|(A(t)-i\partial_t)u_h(t)\|
        \le C h^{1/2}\longrightarrow0 . \tag{5}
\]
Here passing from (3) to the physical generator multiplies the semiclassical remainder by \(h^{-2}\). All statements are local on the fixed small time interval \(I\) and use the complete polynomial \(P_h\) in the orbit continuation and effective coefficients. There is no approximation asserting global confinement of all nearby classical or quantum states.

## Noncompactness of the real contraction

Fix \(s<t\) in a sufficiently small closed interval \(I\) as above. At fixed \(h\), the real combined residual identity for the constructed Schwartz path passes from positive shifts by Duhamel. Specifically the shifted residual \((A(t-i\delta)-i\partial_t)u_h\) converges uniformly in Hilbert norm to the physical residual as \(\delta\downarrow0\) for that fixed \(h\). The positive-shift variation formula, its contraction bound and the established strong real boundary therefore give
\[
 \|V(t,s)u_h(s)-u_h(t)\|
 \le\int_s^t\|(A(v)-i\partial_v)u_h(v)\|\,dv
 \le C_I\sqrt h .
\]
Thus with \(\psi_h=u_h(s)/\|u_h(s)\|\) we get
\[
 \|\psi_h\|=1,\qquad \|V(t,s)\psi_h\|\longrightarrow1.
\]
The normalized initial vectors converge weakly to zero. Indeed their semiclassical support in the scaled chart lies in a fixed compact neighborhood of a negative-energy periodic orbit separated from the origin. Under the same dilation any fixed finite physical Hermite vector has scaled position and momentum concentration at the origin; cutoffs separating this phase point from the orbit give pairings tending to zero by semiclassical localization. Finite Hermite vectors are dense and the norms are bounded. Therefore the asserted weak convergence holds for every Hilbert test.

Every compact operator maps a weak-null normalized sequence to a norm-null sequence. Since \(V(t,s)\) is a contraction, we conclude
\[
 \boxed{\|V(t,s)\|_{\rm ess}=1\quad\text{for }s<t\text{ in the chosen strict interval}.}
\]
In particular the full coupled contraction is not compact there. The mixed elliptic orbit, rather than the hyperbolic first-plane orbit, furnishes the semiclassical states. Only a finite nonresonance jet through the sixth transverse level and its small time continuation enter this conclusion. It gives no global classification of invariant tori or surviving states on other drift intervals.

## Replay

Run the companion standard-library script with the pinned two-standing coefficient producer. In a separate scratch layout pass its path using --two. The default mixed-orbit run uses 451 accepted adaptive interval Taylor steps. It encloses the anti-return trace in approximately \([-1.3940854172,-1.3901942804]\), bounds the fixed-point contraction by \(0.001442\), and bounds its central displacement by \(2.87\cdot10^{-15}\). The exact interval assertions use the wider rational trace bounds and contraction/displacement tests in the proof. The central flow endpoint error radius is below \(2.54\cdot10^{-18}\), and the maximum full-box derivative variation radius is below \(0.000973\). The separate --plane argument verifies the pure first-plane half-turn trace with 281 accepted steps. On the author's machine the mixed and pure runs took approximately 231 and 67 seconds respectively. Both runs use the same exact rational coefficient and dyadic Taylor machinery.

The orbit certificate and its nonresonance test are exact interval conclusions for the actual quartic. The Gaussian-beam proof uses the finite-order semiclassical normal-coordinate construction and the actual real evolution established earlier. It does not depend on an extrapolation of long-time numerical classical trajectories.
