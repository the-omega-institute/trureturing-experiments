# Future volume-clock readout and the scalar-clock endpoint measurement

In the exact homogeneous square-root volume model, removing a common phase at large volume leaves a unitary limit for all states. The joint shape and scalar measurement then has a limiting law. In the fixed positive-charge sector, a canonical compressed scalar-position measurement constructed from the scalar-clock reflection phase can be compared with this limiting law. The two endpoint probability laws converge in total variation at high energy, uniformly in the self-adjoint reflection phase.

## Exact future volume-clock limit

Use the canonical pairs \((u,p),(\varphi,J)\), on the homogeneous volume clock \(Q=(2/3)\log(V/V_*)\). The reduced quantum generator is multiplication by \(H_Q=(E^2+D e^Q)^{1/2}\), where \(E=(p^2+C_sJ^2)^{1/2}\), \(D,C_s>0\). The Hilbert space of joint amplitudes is \(L^2(dp\,dJ)\). Fix \(\hbar>0\) and put \(b(Q)=\sqrt D\,e^{Q/2}\). For \(E>0\) define
\[
 F(Q,E)=2H_Q+E\log\frac{H_Q-E}{H_Q+E},
 \qquad L(E)=2E-2E\log\frac{2E}{\sqrt D}.
\]
Set \(F(Q,0)=2b(Q)\) and \(L(0)=0\) by continuity. Direct differentiation gives \(\partial_Q F=H_Q\). The past limit \(F-EQ\to L(E)\) follows by rationalizing \(H_Q-E=b(Q)^2/(H_Q+E)\). The future limit \(F-2b(Q)\to0\) follows by the large-\(b(Q)\) expansion, or by integrating its derivative. In fact
\[
 0\le 2b(Q)-F(Q,E)=\int_Q^\infty (H_s-b(s))\,ds
                   \le \frac{E^2}{b(Q)} .
\]
The bound uses \(H_s-b(s)=E^2/(H_s+b(s))\le E^2/(2b(s))\).

Label an exact solution by \(f\in L^2(dp\,dJ)\) with past phase \(e^{-iEQ/\hbar}f\). The solution is
\[
   \psi_Q=e^{-i(F(Q,E)-L(E))/\hbar}f .
\]
This incoming identification is unitary. After removing the common phase \(e^{-2ib(Q)/\hbar}\), the exact forward strong limit is
\[
                   e^{2ib(Q)/\hbar}\psi_Q\longrightarrow S f,
           \qquad S(E)=e^{iL(E)/\hbar}.
 \tag{1}
\]
Dominated convergence proves the limit for all states. For \(E^2 f\in L^2\) the error has the bound \(\|E^2 f\|/(\hbar b(Q))\). Since \(S\) is unitary, every limiting amplitude occurs. [Exact past volume-clock comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/ef8b10576db5824b10c855a90082093d27fb1dd7/experiments/quantum-geometry/radiation-charged-volume-clock/README.md)

For the incoming amplitude \(f\), the future limit of the equal-reading joint \((u,\varphi)\) distribution is the joint position law of \(Sf\). Equation (1) gives convergence in total variation of these probabilities, since the common scalar phase cancels. Equivalently the limiting joint projections are conjugated by \(S\). They commute, and their represented position operators, on smooth compactly supported amplitudes away from \(E=0\), are
\[
 S^*(i\hbar\partial_p,i\hbar\partial_J)S
  =(i\hbar\partial_p,i\hbar\partial_J)
               +2\log(2E/\sqrt D)\frac{(p,C_sJ)}{E}.
\]
The full operator domains are obtained by this unitary conjugation. The classical endpoint scalar shift agrees with the corresponding term here. Indeed \(d\varphi/dQ=C_sJ/H_Q\) and its exact future integral give the intercept shift \((C_sJ/E)\,2\log(2E/\sqrt D)\) relative to \(\varphi(Q)-(C_sJ/E)Q\) at past infinity.

## Scalar-clock reflection and the charge Jacobian

Fix \(p\), restrict to \(J>0\), and let \(E>|p|\), \(J(E)=\sqrt{(E^2-p^2)/C_s}\) and \(v(E)=J'(E)>0\). Let \(B_-\) and \(B_+\) denote the two free \(Q\)-intercept expressions at scalar reading zero, pulled back to the incoming amplitude space \(L^2(dE)\). On smooth compactly supported amplitudes in \(E>|p|\) they are
\[
 B_-=-i\hbar\partial_E,\qquad
 B_+=r_\theta^*(i\hbar\partial_E)r_\theta,\qquad
 B_-+B_+=F_\theta(E)=-\hbar\operatorname{Im}(r_\theta'/r_\theta).
\]
Here \(r_\theta\) is the unit-modulus reflection amplitude of the scalar-clock self-adjoint boundary phase \(\theta\). [Exact reflection intercept](https://github.com/the-omega-institute/trureturing-experiments/blob/a14e148a037ec386542c5de6bea6eb00cc89589c/experiments/quantum-geometry/radiation-scalar-clock-reflection-intercept/README.md) The respective classical free trajectories have slopes \(v\) and \(-v\) in scalar reading. Their intersection reading would be \((B_+-B_-)/(2v)\) at the level of commuting classical intercepts. Use the symmetrized first-moment expression
\[
  \Phi_\theta=\frac14\{v^{-1},B_+-B_-\}
       =-\frac12\{v^{-1},B_-\}+\frac{F_\theta}{2v},
 \tag{2}
\]
where \(\{A,B\}=AB+BA\). This uses both channel intercept expressions on the common smooth core. They have the commutator \([B_-,B_+]=-i\hbar F_\theta'\) there. Formula (2) is a choice of first moment for the endpoint measurement below.

Identifying the two charge representations requires the half-density unitary \(U:L^2(dJ)\to L^2(dE)\), \((Uf)(E)=\sqrt{v(E)}f(J(E))\). Direct differentiation gives
\[
 U(i\hbar\partial_J)U^*=\tfrac12\{v^{-1},i\hbar\partial_E\}.
\]
In particular the volume-clock future scalar position is represented in the \(E\) variable by
\[
 \Phi_{\rm vol}=-\tfrac12\{v^{-1},B_-\}
                         +\frac{2\log(2E/\sqrt D)}{v}.
\]
Thus the exact first-moment difference in this common core is
\[
 \Phi_\theta-\Phi_{\rm vol}
               =\frac{F_\theta/2-2\log(2E/\sqrt D)}{v}.
 \tag{3}
\]
The reflected scalar-clock intercepts use the stated ordinary Wheeler–DeWitt realization. The volume-clock observable uses its reduced square-root evolution.

## Probability comparison of the two endpoint prescriptions

Let \(I_+\) denote the isometry that extends a positive-charge amplitude by zero to all of \(\mathbb R_J\). Write \(P_\varphi\) for the spectral measure of \(i\hbar\partial_J\) on the full line. For a unitary phase multiplication \(M\) on positive charges use the normalized positive operator-valued measure
\[
     \mathsf P_M(A)=M^*I_+^*P_\varphi(A)I_+M
\]
for Borel subsets \(A\subset\mathbb R\). For \(M=S(E(J))\) this is the scalar marginal of the actual future volume-clock position law restricted to positive charges at the given shear. For the scalar-clock extrapolation, choose \(M_\theta(E)\) to be a continuous square root of \(r_\theta(E)\). It exists on the open energy interval. Changing its constant sign leaves the measure unchanged. Since \(M_\theta^*(i\hbar\partial_J)M_\theta=i\hbar\partial_J+F_\theta/(2v)\) on the smooth core, \(\mathsf P_{M_\theta}\) has first moment (2) on that core. This explicitly constructs the compressed position readout. The normalized measure is defined directly by compressing the full-line scalar position projections.

The relative phase admits a particularly simple high-energy estimate. Write \(M_\theta/S=e^{i\Delta_\theta(E)}\) with continuous phase. By the reflection intercept expansion and the derivative of \(L\),
\[
 \Delta_\theta'(E)
  =-\frac{F_\theta/2-2\log(2E/\sqrt D)}{\hbar}
  =-\frac{\hbar}{24E^2}
        +O(\hbar^3/E^4)+O(e^{-2\pi E/\hbar}/\hbar).
\]
The bounds are uniform in \(\theta\) at \(E/\hbar\) large. This derivative is integrable at infinity. A constant phase of \(M_\theta\) is immaterial to the measurement, so normalize the relative phase to tend to zero there. Integration yields
\[
 \Delta_\theta(E)=\frac{\hbar}{24E}
           +O((\hbar/E)^3)+O(e^{-2\pi E/\hbar}).
\]
For every normalized \(f\) supported on \(E\ge E_0>|p|\), the total variation distance between its two endpoint laws is at most
\[
  \|(M_\theta-S)f\|\le
       \sup_{E\ge E_0}|e^{i\Delta_\theta(E)}-1|
                  =O(\hbar/E_0)+O(e^{-2\pi E_0/\hbar}) .
\]
Here total variation is the supremum over Borel events. The first inequality follows by the pure-state trace distance bound after zero extension and by applying the same full-line position measurement. The operator norm estimate also holds after tensoring with an identity, and hence bounds these measurement laws on arbitrary states correlated with an ancilla, via purification. The normalization works at fixed \(p\), and its bound on the large-energy half-line is independent of \(p\).

This establishes a high-energy comparison of specified endpoint measurements. Other relational observables and a change-of-clock map for the full dynamics remain open.

## Replay

The standard-library companion verifies the pinned volume-clock and scalar-clock intercept sources, the exact primitive and its future estimate, the charge half-density expression, and the high-energy relative phase.

~~~sh
python3 -B ch39-radiation-volume-scalar-endpoint-readout.py
~~~
