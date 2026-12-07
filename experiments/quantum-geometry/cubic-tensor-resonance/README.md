# Pure tensor dressing and a mixed mediator resonance

On the marked flat periodic vacuum, the pure cubic coupling of three nonzero tensor modes can be removed to first order at finite cutoff. A slower massive mediator in the same action gives an exact resonant coupling with a tensor, which obstructs first-order dressing of a particular bare pair code. These statements use the logarithmic metric chart and expanding volume-clock branch of the cubic tensor calculation. [Bare tensor coupling](https://github.com/the-omega-institute/trureturing-experiments/issues/1765) · [Quadratic volume clock](https://github.com/the-omega-institute/trureturing-experiments/pull/1742)

## Pure cubic tensor term

Use \(c_{13}=0\) and evaluate at reference volume in the spatial chart \(\gamma=e^{2Q}\), with \(Q\) flat transverse and trace-free. In the pure tensor restriction the linear nonzero lapse and shift corrections vanish. Eliminating their quadratic corrections leaves the cubic coefficient unchanged because the linear auxiliary Euler rows vanish there. Set the remaining dynamical fields to zero to extract the pure tensor vertex. The æther is the slice normal on the evaluated chart. A homogeneous lapse makes its acceleration and twist vanish, and its expansion is independent of \(Q\). The pure tensor kinetic cubic vanishes because \(\operatorname{tr}(\dot Q[\dot Q,Q])=0\). The remaining cubic is \(-M_P^2\int R_3(e^{2Q})/2\) in the Hamiltonian. [Modified finite mediator action](https://github.com/the-omega-institute/trureturing-experiments/pull/1699) · [Finite gauge reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/1702)

A normally ordered tensor cubic monomial built from three positive-frequency nonzero modes can conserve energy only in a \(1\leftrightarrow2\) transition. Momentum conservation and the equality \(|p+q|=|p|+|q|\) force the wave vectors to be collinear. In an orthonormal spatial frame along this axis every tensor polarization acts in the transverse \(2\times2\) block. A collinear tensor profile has spatial metric \(d\ell^2+G_{AB}(\ell)dx^A dx^B\), where \(G=e^{2Q}\) has determinant one. This frame can be used for the local curvature computation along any torus wave direction. The curvature is
\[
R=-\frac14 \operatorname{tr}\!\left[(G^{-1}G')^2\right].
\]
Its cubic term vanishes by the trace identity \(\operatorname{tr}(Q'[Q',Q])=0\). This identity holds for arbitrary transverse polarizations. [Axial tensor curvature reduction](https://github.com/the-omega-institute/trureturing-experiments/issues/1748)

In a finite spatial and occupation cutoff of the \(P=0\) Fock sector, let \(H_2\) have eigenvalues \(E_i>0\) on the comparison space. In this oscillator basis the pure nonzero tensor cubic \(V_3\) has no matrix elements within an equal-energy block. The anti-Hermitian matrix
\[
 S_{fi}=\begin{cases}
   (V_3)_{fi}/(E_i-E_f)&E_i\ne E_f,\\
   0&E_i=E_f
 \end{cases}
\]
commutes with spatial translations. It cancels the pure cubic in the first derivative of
\(e^{-\lambda S}(H_2+\lambda V_3)e^{\lambda S}\).
For the expanding clock Hamiltonian \(G=\sqrt{H/b}\), the first-order element is
\((V_3)_{fi}/[\sqrt b(\sqrt{E_i}+\sqrt{E_f})]\), and the clock energy difference introduces the same divisor \(E_i-E_f\). An unperturbed code projector \(P_0\) commuting with \(H_2\) has a dressed fixed-volume projector \(e^{\lambda S}P_0e^{-\lambda S}\) commuting with the pure tensor clock generator through first order. This statement uses only the cubic with three nonzero tensor legs. Shape or volume legs and time-dependent transport of the code are separate contributions.

## A resonant vertex in the mediator action

Add one polar covector mediator with zero acceleration coupling, squared speed \(c^2=1/4\), and squared mass \(M^2=1/2\). Other mediators can be kept at zero at this vertex. The usual positive æther scalar and vector speeds can be chosen as in the periodic example with \(c_{14}=1\), \(c_2=13/12\), and \(c_A^2=3/4\). A torus of period \(4\pi\) includes the parent and daughter momenta
\[
 K=(0,0,2),\quad p=(1,0,1),\quad q=(-1,0,1).
\]
The tensor frequency is two, the two mediator frequencies are one, and \(K=p+q\). Choose the plus tensor \(\gamma=\operatorname{diag}(e^{2Q},e^{-2Q},1)\) with \(Q(t,z)\), and choose both daughter covectors in the \(dy\) polarization. Write their field as \(Y(t,x,z)\,dy\). At the evaluated fields take lapse one, shift zero, and \(u=\partial_t\). The algebraic orthogonality holds identically, and the projected divergence vanishes since the metric and \(Y\) are independent of \(y\). The electric square is \(e^{2Q}\dot Y^2\), and the spatial curl square is \(Y_x^2+e^{2Q}Y_z^2\). Hence the exact mediator Lagrangian on this evaluation is
\[
 \tfrac12\left[e^{2Q}\dot Y^2
         -c^2(Y_x^2+e^{2Q}Y_z^2)-M^2e^{2Q}Y^2\right].
\]
The vacuum lapse and shift rows have no linear sources from the tensor or this zero-background mediator. Thus their quadratic corrections again make no change to this cubic. Legendre transformation gives \(H_3=\int Q[-\Pi_Y^2+c^2Y_z^2+M^2Y^2]\,d^3x\). With outgoing daughter Fourier factors the coefficient of the three amplitudes is \(2(\omega_p\omega_q-c^2p_zq_z+M^2)=5/2\). The tensor polarization in this metric has norm \(\sqrt2\). The canonical tensor and mediator oscillator normalizations therefore give the coefficient \(5/(8\sqrt2 M_P\sqrt{V_0})\) multiplying \(b_p^\dagger b_q^\dagger a_K\). Here \(a\) annihilates a tensor quantum and \(b^\dagger\) creates a mediator quantum.

Keep an untouched tensor quantum at \(-K\). The bare tensor pair and the final state with that quantum plus the two mediator quanta both have \(P=0\) and the same positive radiative energy. The mixed matrix element of the square-root clock Hamiltonian is the positive coefficient above divided by \(2\sqrt{bE}\) at their common unperturbed energy \(E\). A bare projector containing the pair and excluding the mediator state cannot have a differentiable first-order invariant continuation at that fixed volume. In a fixed shape-energy fiber the resonant entry of \([G_0,P_1]\) vanishes for every first-order projector correction \(P_1\), while \([G_1,P_0]\) has the nonzero entry. Adding a common shape momentum shifts the two unperturbed energies equally. This calculation concerns an instantaneous projector at reference volume in the stated cutoff. Transporting a projector with a time-dependent unitary is a different condition.

The obstruction also applies to a bounded first-order projector correction that mixes shape momenta. Assume the differentiated commutator identity in matrix elements on compact shape-energy windows. On the two resonant Fock channels the unperturbed clock generator is multiplication by the same \(f(e)=\sqrt{(E_*+e)/b}\), with \(E_*>0\), and the first-order selected coupling is multiplication by a continuous \(v(e)\ne0\). For the block \(A\) of the projector derivative the required identity is \([M_f,A]=\pm M_v\). It may be read as a form with \(M_f\) acting on external vectors in those windows. For any interior \(e_0>0\) and window \(J\) around it, compress by the shape-energy projection \(Q_J\). The norm of the compressed left side is bounded by \(2\sup_{e\in J}|f(e)-f(e_0)|\,\|A\|\), since \(Q_J\) commutes with \(M_f\). This bound tends to zero as \(J\) shrinks. The norm on the right stays at least \(|v(e_0)|/2\) in every sufficiently small window of positive measure. In particular the differentiated identity is impossible for an operator-norm differentiable projector with that zeroth-order code. This block calculation assumes the fixed-volume first variation on compact energy windows.

## Infinitely many resonances at fixed mass

Fix one integer \(D>0\) and choose the mediator mass squared to be \(D^2/2\), with \(c^2=1/4\) and zero acceleration coupling throughout. The positive integers \(x,y\) defined by
\[
x+y\sqrt3=(1+\sqrt3)(2+\sqrt3)^j,\qquad j=0,1,2,\ldots
\]
satisfy \(x^2-3y^2=-2\) by multiplicativity of the quadratic norm. Equivalently, iterate \((x,y)\mapsto(2x+3y,x+2y)\) starting at \((1,1)\). Both coordinates increase strictly. Put
\[
K=(0,0,2Dy),\quad p=(Dx,0,Dy),\quad q=(-Dx,0,Dy),\qquad w=Dy .
\]
These are lattice modes of the same marked torus of period \(4\pi\). The squared daughter frequency is \(D^2(x^2+y^2)/4+D^2/2=w^2\). The parent frequency is \(2w\), and the exact resonance and polarization identities hold for each \(j\).

The classical cubic coefficient becomes \(\tfrac32 w^2+D^2\), and the oscillator normalization gives
\[
(H_3)_{fi}=\frac{\tfrac32 w^2+D^2}{4\sqrt2\,M_P\sqrt{V_0}\,w^{3/2}} .
\]
Including the fixed opposite tensor and any fixed common extra quadratic energy \(E_{\rm rest}\ge0\), the two states have energy \(4w+E_{\rm rest}\). Their clock entry at reference volume is
\[
(G_1)_{fi}
=\frac{\tfrac32+y^{-2}}{16\sqrt{2b}\,M_P\sqrt{V_0}}\,
 \left(1+\frac{E_{\rm rest}}{4Dy}\right)^{-1/2}
\ \longrightarrow\ \frac{9\sqrt{\,2/3+c_2\,}}{32}.
\]
At \(c_2=13/12\), the limit is \(9\sqrt7/64\). The remainder is \(O(y^{-1})\) for a fixed \(E_{\rm rest}\), and \(O(y^{-2})\) when \(E_{\rm rest}=0\). These are individual first-order matrix elements, each evaluated in a finite cutoff that includes its triad. The sequence requires cutoffs of increasing wave number.

Choose \(D=26676\) and rotate axes by sending \(z,x,y\) to \(x,y,z\). The first member then uses the first tensor pair of the unequal-gap code at wave number \(106704/2\). The higher members keep the same speed and positive mass, and the quadratic vacuum remains stable. [Unequal-gap tensor pair code](https://github.com/the-omega-institute/trureturing-experiments/pull/1756)

The exact replay verifies the tensor and mediator polarizations, the two kinetic derivatives of the cubic vertex, energy and momentum conservation, the Pell recurrence, the large-frequency normalization, and the first-order finite matrix dressing test.

~~~sh
python3 -B ch39-cubic-tensor-resonance.py
~~~
